"""
Ashlar direct stitch from pre-computed TileConfiguration.registered.txt.

This skips EdgeAligner and reuses DAPI-derived coordinates and tile transforms
for each round's channels. Render bounds can follow the joint or per-round layout.
"""

import argparse
import importlib.util
import json
import os
import sys


def build_parser():
    parser = argparse.ArgumentParser(
        description="Direct Ashlar mosaic from TileConfiguration.registered.txt"
    )
    parser.add_argument("--input_dir", required=True)
    parser.add_argument(
        "--config_file", required=True, help="Path to TileConfiguration.registered.txt"
    )
    parser.add_argument(
        "--output_image_prefix",
        required=True,
        help="Output prefix, e.g. /path/to/stitched_488-CD144",
    )
    parser.add_argument("--channel_from", type=str, default=None)
    parser.add_argument("--channel_to", type=str, default=None)
    parser.add_argument("--make_3d", type=str, default="false")
    parser.add_argument(
        "--rotate90",
        action="store_true",
        default=False,
        help="Rotate each FOV clockwise by 90 degrees before stitching.",
    )
    parser.add_argument(
        "--pixel_size_um",
        type=float,
        default=1.0,
        help="Physical pixel size in um/pixel for OME output metadata.",
    )
    parser.add_argument(
        "--slice_indices",
        default="",
        help="Comma-separated 1-based z-slice indices to write as extra 2D mosaics, e.g. '1,10,20'.",
    )
    parser.add_argument(
        "--output_format",
        choices=["preserve", "uint8", "uint16"],
        default="preserve",
        help="Output dtype policy before handing tiles to Ashlar.",
    )
    parser.add_argument(
        "--tile_transform_json",
        default=None,
        help=(
            "Joint-stitching summary JSON. Three-round summaries supply the round's "
            "tile transform, shared canvas and actual rotate90 setting."
        ),
    )
    parser.add_argument(
        "--round_name",
        choices=["ref", "IF", "seqE"],
        default="IF",
        help="Round whose coordinates and tile transform are being rendered.",
    )
    parser.add_argument(
        "--flat_field",
        default="none",
        help="none, auto (estimate from this sample), or a sensor-YX profile TIFF.",
    )
    parser.add_argument(
        "--slice_flat_field",
        default="same",
        help=(
            "Flat field for the z-slice and 3D mosaics: same (the --flat_field profile), none, "
            "auto (estimate from each selected FOV's mean over z), or a sensor-YX profile TIFF. "
            "The MIP mosaic always uses --flat_field."
        ),
    )
    parser.add_argument(
        "--flat_field_border",
        type=int,
        default=0,
        metavar="PIXELS",
        help=(
            "Width of the bleached tile border in the flat field (border_pixels of step 33's "
            "profiles.csv). On tile sides without a neighbour, which are not bleached, the "
            "profile keeps the level just inside this border. 0 uses the profile as it is."
        ),
    )
    parser.add_argument(
        "--blend_rounding",
        action="store_true",
        help="Round Ashlar's blended values before writing an integer mosaic.",
    )
    parser.add_argument(
        "--zero_safe_blend",
        action="store_true",
        help=(
            "Blend with a record of the pixels earlier tiles covered instead of Ashlar's "
            "rule that 0 means no data, so measured zeros stay data; the blend is rounded "
            "and the rotated tile border is filled from the nearest pixel."
        ),
    )
    parser.add_argument(
        "--canvas_mode",
        choices=["joint", "ref", "round"],
        default="joint",
        help="Render on the joint, reference-round, or current-round bounding canvas.",
    )
    parser.add_argument(
        "--ref_canvas_config",
        help="Override the reference TileConfiguration path from the joint summary.",
    )
    return parser


if any(arg in {"-h", "--help"} for arg in sys.argv[1:]):
    build_parser().parse_args()

import numpy as np
import scipy.ndimage
import tifffile
from ashlar import reg, utils
from ashlar.reg import Mosaic, PyramidWriter


def parse_slice_indices(spec):
    if not spec:
        return []
    indices = []
    for item in str(spec).replace(";", ",").split(","):
        item = item.strip()
        if not item:
            continue
        value = int(item)
        if value < 1:
            raise ValueError("slice indices are 1-based and must be >= 1")
        indices.append(value)
    return indices


def build_tile_transform(tf, fill="zero"):
    """Build the same per-tile resampling operation used by the joint solver.

    fill is p31.resample_tile's choice for the border the rotation leaves without data.
    """
    if tf is None:
        return None
    spec = importlib.util.spec_from_file_location(
        "joint_rounds",
        os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "p31_ashlar_stitch_joint.py"
        ),
    )
    joint = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(joint)
    a = complex(*tf["complex_a"])
    return lambda img: joint.resample_tile(img, a, fill=fill)


def _rescale_rounded(image, dtype):
    """Rescale to the full range of an unsigned dtype, rounding to the nearest value."""
    top = np.iinfo(dtype).max
    if np.issubdtype(image.dtype, np.integer):
        scaled = image.astype(np.float32) / np.iinfo(image.dtype).max * top
    else:
        scaled = np.clip(image, 0, 1).astype(np.float32) * top
    np.rint(scaled, out=scaled)
    np.clip(scaled, 0, top, out=scaled)
    return scaled.astype(dtype)


def convert_dtype(image, output_format):
    output_format = output_format.lower()
    if output_format == "preserve":
        return image
    if output_format in ("uint8", "uint16"):
        if image.dtype == np.dtype(output_format):
            return image
        return _rescale_rounded(image, np.dtype(output_format))
    raise ValueError(f"Unsupported output_format: {output_format}")


def output_dtype(input_dtype, output_format):
    if output_format == "preserve":
        return input_dtype
    return np.dtype(output_format)


def blend_rounded(target, image):
    blended = utils.pastefunc_blend(target, image)
    if np.issubdtype(target.dtype, np.integer):
        return np.rint(blended)
    return blended


def feather_blend(target, image, covered):
    """Ashlar's linear blend, told which canvas pixels earlier tiles have covered.

    The weights are those of utils.pastefunc_blend: the deeper a pixel lies in the covered
    part, the more it keeps the canvas. Ashlar takes the canvas pixels that are not 0 as
    covered and keeps the canvas wherever the tile is 0, a stopgap for the zero border
    rotation leaves (its FIXME asks for a mask from the tile boundaries). With `covered`
    as the mask, a 0 in the canvas or the tile is a measured value.
    """
    dist = scipy.ndimage.distance_transform_cdt(covered)
    dmax = dist.max()
    # As in ashlar: nothing covered takes the tile, all covered (-1 everywhere) keeps the canvas.
    alpha = 0.0 if dmax == 0 else dist / dmax
    return target * alpha + image * (1 - alpha)


def paste_covered(canvas, covered, image, position):
    """Paste one tile as utils.paste does, blending with feather_blend and updating `covered`.

    The placement is ashlar's: whole-pixel offset, clipping to the canvas, the spline shift
    by the fractional offset and dropping the row or column that shift darkens. Integer
    canvases get the blend rounded to the nearest value.
    """
    position = np.asarray(position, dtype=float)
    if np.any(position >= canvas.shape[:2]) or np.any(position + image.shape[:2] < 0):
        return
    fraction, whole = np.modf(position)
    y, x = whole.astype(int)
    if y < 0:
        image, y = image[-y:], 0
    if x < 0:
        image, x = image[:, -x:], 0
    image = image[: canvas.shape[0] - y, : canvas.shape[1] - x]
    region = np.s_[y : y + image.shape[0], x : x + image.shape[1]]
    target, done = canvas[region], covered[region]
    if fraction.any():
        image = scipy.ndimage.shift(image, fraction)
        keep = tuple(slice(1 if f > 0 else None, -1 if f < 0 else None) for f in fraction)
        image, target, done = image[keep], target[keep], done[keep]
    if not np.all(image.shape):
        return
    if np.issubdtype(image.dtype, np.floating):
        np.clip(image, 0, 1, out=image)
    image = utils.dtype_convert(image, canvas.dtype)
    blended = feather_blend(target, image, done)
    if np.issubdtype(canvas.dtype, np.integer):
        np.rint(blended, out=blended)
    target[...] = blended
    done[...] = True


class BlendMosaic(Mosaic):
    """Mosaic that pastes with a chosen blend; runs on stock ashlar 1.19.

    Stock ashlar always pastes with utils.pastefunc_blend. pastefunc puts another function of
    that form in its place (blend_rounded for --blend_rounding). zero_safe pastes with
    paste_covered instead and records the pixels tiles have covered (one byte per canvas
    pixel), so 0 in a tile is a measured value, not "no tile here".
    """

    def __init__(
        self, aligner, shape, pastefunc=utils.pastefunc_blend, zero_safe=False, verbose=False
    ):
        super().__init__(aligner=aligner, shape=shape, verbose=verbose)
        self.pastefunc = pastefunc
        self.zero_safe = zero_safe

    def assemble_channel(self, channel, out=None):
        if out is None:
            out = np.zeros(self.shape, self.dtype)
        elif out.shape != self.shape:
            raise ValueError(
                f"out array shape {out.shape} does not match Mosaic shape {self.shape}"
            )
        covered = np.zeros(self.shape, bool) if self.zero_safe else None
        num_tiles = len(self.aligner.positions)
        for si, position in enumerate(self.aligner.positions):
            if self.verbose:
                sys.stdout.write(f"\r        merging tile {si + 1}/{num_tiles}")
                sys.stdout.flush()
            img = self.aligner.reader.read(c=channel, series=si)
            img = self.correct_illumination(img, channel)
            if self.zero_safe:
                paste_covered(out, covered, img, position)
            else:
                utils.paste(out, img, position, func=self.pastefunc)
        if self.verbose:
            print()
        return out


def _replace_channel_path(fname, channel_from, channel_to):
    if not channel_from or not channel_to:
        return fname

    from_name = channel_from.strip().lower()
    to_name = channel_to.strip()
    parts = fname.replace("\\", "/").split("/")
    for idx, part in enumerate(parts):
        if part.lower() == from_name:
            parts[idx] = to_name
            return "/".join(parts)

    filename = parts[-1]
    filename_lower = filename.lower()
    token_idx = filename_lower.find(from_name)
    if token_idx >= 0:
        parts[-1] = (
            filename[:token_idx] + to_name + filename[token_idx + len(from_name) :]
        )
        return "/".join(parts)

    raise ValueError(
        f"Could not replace channel token '{channel_from}' in '{fname}'. "
        "Use a real channel folder name such as DAPI/488-CD144, or a "
        "filename token such as ch03."
    )


class TiffDirectReader(reg.PlateReader):
    """Reader that exposes TileConfiguration coordinates to Ashlar's Mosaic."""

    def __init__(
        self,
        directory,
        config_file,
        channel_from=None,
        channel_to=None,
        mode="mip",
        rotate90=False,
        pixel_size_um=1.0,
        slice_index=None,
        output_format="preserve",
        tile_transform=None,
        flat_field=None,
        flat_field_border=0,
    ):
        self.path = directory
        self.mode = mode
        self.rotate90 = rotate90
        self.pixel_size_um = pixel_size_um
        self.slice_index = slice_index
        self.output_format = output_format
        self.tile_transform = tile_transform
        self.flat_field = flat_field
        self.coords_data = self._parse_config(config_file, channel_from, channel_to)

        if not self.coords_data:
            print("Error: No coordinates found in config file!")
            sys.exit(1)

        first_file = os.path.join(self.path, self.coords_data[0]["filename"])
        try:
            img = tifffile.imread(first_file)
            print(f"[DirectReader] First file: {os.path.basename(first_file)}")
            print(
                f"[DirectReader] Raw Shape: {img.shape}, Detected input dtype: {img.dtype}"
            )
            print(f"[DirectReader] Stitch output_format: {self.output_format}")

            self.raw_ndim = img.ndim
            self.pixel_dtype = output_dtype(img.dtype, self.output_format)
            if self.flat_field is not None and self.flat_field.shape != img.shape[-2:]:
                raise ValueError(
                    f"Flat-field profile shape {self.flat_field.shape} does not match "
                    f"sensor YX {img.shape[-2:]} in {first_file}"
                )

            if self.raw_ndim == 3:
                self.z_depth = img.shape[0]
                self.tile_size_val = np.array(img.shape[-2:])
            else:
                self.z_depth = 1
                self.tile_size_val = np.array(img.shape)

            if self.rotate90:
                self.tile_size_val = np.array(
                    [self.tile_size_val[1], self.tile_size_val[0]]
                )
                print("[DirectReader] Rotate90 enabled: tile dimensions swapped")

            if self.mode == "slice":
                if self.slice_index is None:
                    raise ValueError("slice mode requires slice_index")
                if self.slice_index < 1 or self.slice_index > self.z_depth:
                    raise ValueError(
                        f"slice_index {self.slice_index} out of range [1, {self.z_depth}]"
                    )

            print(f"[DirectReader] Z-depth: {self.z_depth}")
            print(f"[DirectReader] Tile Size (Y, X): {self.tile_size_val}")
            print(f"[DirectReader] Pixel size: {self.pixel_size_um} um/pixel")
        except Exception as e:
            print(f"Error reading first image {first_file}: {e}")
            sys.exit(1)

        self.tile_flat_fields = [self.flat_field] * len(self.coords_data)
        if self.flat_field is not None and flat_field_border:
            from p33_estimate_flat_field import fill_open_sides, open_sides

            sides = open_sides(self.metadata.positions, self.tile_size_val, self.rotate90)
            profiles = {
                key: fill_open_sides(self.flat_field, key, flat_field_border) for key in set(sides)
            }
            self.tile_flat_fields = [profiles[key] for key in sides]
            print(
                f"[DirectReader] {sum(map(any, sides))} of {len(sides)} tiles have sides without a "
                f"neighbour; their outer {flat_field_border} px take the profile level inside them"
            )

    @staticmethod
    def _parse_config(config_file, channel_from, channel_to):
        data = []
        with open(config_file, "r") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#") or line.startswith("dim"):
                    continue
                if "(" not in line or ")" not in line:
                    continue

                parts = line.split(";")
                fname = parts[0].strip()
                if channel_from and channel_to:
                    fname = _replace_channel_path(fname, channel_from, channel_to)

                coords_str = parts[-1].strip().replace("(", "").replace(")", "")
                try:
                    vals = list(map(float, coords_str.split(",")))
                    data.append({"filename": fname, "x": vals[0], "y": vals[1]})
                except Exception as e:
                    print(f"Warning: Skipping line: {line} -> {e}")
        return data

    @property
    def metadata(self):
        class Meta:
            pass

        m = Meta()
        m.num_images = len(self.coords_data)
        m.num_channels = self.z_depth if self.mode == "stack" else 1
        m.pixel_size = self.pixel_size_um
        m.positions = np.array([[d["y"], d["x"]] for d in self.coords_data])
        m.size = self.tile_size_val
        m.filename = [d["filename"] for d in self.coords_data]
        m.origin = m.positions.min(axis=0)
        m.pixel_dtype = self.pixel_dtype
        return m

    def _apply_rotate90(self, img_2d):
        if self.rotate90:
            return np.rot90(img_2d, k=3)  # clockwise 90 degrees
        return img_2d

    def _finalize_image(self, image, series):
        flat_field = self.tile_flat_fields[series]
        if flat_field is not None:
            if image.shape != flat_field.shape:
                raise ValueError(
                    f"Flat-field profile shape {flat_field.shape} does not match "
                    f"sensor YX {image.shape}"
                )
            corrected = np.divide(image, flat_field, dtype=np.float64)
            if np.issubdtype(image.dtype, np.integer):
                limits = np.iinfo(image.dtype)
                np.rint(corrected, out=corrected)
                np.clip(corrected, limits.min, limits.max, out=corrected)
            image = corrected.astype(image.dtype)
        image = self._apply_rotate90(image)
        if self.tile_transform is not None:
            image = self.tile_transform(image)
        return convert_dtype(image, self.output_format)

    def read(self, series, c):
        fname = self.coords_data[series]["filename"]
        full_path = os.path.join(self.path, fname)
        img = tifffile.imread(full_path)

        if self.mode == "mip":
            if img.ndim == 3:
                return self._finalize_image(np.max(img, axis=0), series)
            return self._finalize_image(img, series)

        if self.mode == "stack":
            if img.ndim == 3:
                z_index = min(c, self.z_depth - 1)
                return self._finalize_image(img[z_index, :, :], series)
            return self._finalize_image(img, series)

        if self.mode == "slice":
            if img.ndim == 3:
                return self._finalize_image(img[self.slice_index - 1, :, :], series)
            if self.slice_index != 1:
                raise ValueError(f"2D input only supports slice_index=1: {full_path}")
            return self._finalize_image(img, series)

        return self._finalize_image(img, series)


class DirectAligner:
    """Minimal aligner interface required by ashlar.reg.Mosaic."""

    def __init__(self, reader, canvas_origin=None, canvas_shape=None):
        self.reader = reader
        self.metadata = reader.metadata
        self.origin = (
            self.metadata.positions.min(axis=0)
            if canvas_origin is None
            else np.asarray(canvas_origin, dtype=float)
        )
        self.positions = self.metadata.positions - self.origin
        self.centers = self.positions + self.metadata.size / 2
        self.canvas_shape = None if canvas_shape is None else tuple(canvas_shape)

    @property
    def mosaic_shape(self):
        if self.canvas_shape is not None:
            return self.canvas_shape
        upper = self.positions + self.metadata.size
        return tuple(np.ceil(upper.max(axis=0)).astype(int))


def main():
    parser = build_parser()
    args = parser.parse_args()
    do_make_3d = args.make_3d.lower() == "true"
    slice_indices = parse_slice_indices(args.slice_indices)
    if args.flat_field_border < 0:
        parser.error("--flat_field_border must not be negative")
    rotate90 = args.rotate90
    transform_spec = None
    canvas_origin = None
    canvas_shape = None
    summary_mode = "no summary; per-config canvas"
    ref_canvas_config = None
    summary = {}
    if args.tile_transform_json:
        with open(args.tile_transform_json) as f:
            summary = json.load(f)
        if "rounds" in summary:
            transform_spec = summary["rounds"][args.round_name]["tile_transform"]
            canvas_origin = summary["canvas_origin_yx"]
            canvas_shape = summary["canvas_shape_yx"]
            rotate90 = summary["rotate90"]
            summary_mode = "three-round summary; shared canvas"
        else:
            if args.round_name == "seqE":
                raise ValueError("Legacy joint summaries support ref and IF only")
            if args.round_name == "IF":
                transform_spec = summary.get("if_tile_transform")
            summary_mode = "legacy two-round summary; per-config canvas"
    if args.canvas_mode != "joint" and "rounds" not in summary:
        parser.error(f"--canvas_mode {args.canvas_mode} requires a joint summary with per-round metadata")
    if args.canvas_mode == "ref":
        ref_round = summary["rounds"]["ref"]
        ref_canvas_config = args.ref_canvas_config or ref_round["tile_config"]
        ref_tiles = TiffDirectReader._parse_config(ref_canvas_config, None, None)
        ref_positions = np.asarray([[tile["y"], tile["x"]] for tile in ref_tiles])
        ref_origin = ref_positions.min(axis=0)
        ref_upper = ref_positions.max(axis=0) + np.asarray(ref_round["tile_size_yx"])
        canvas_origin = ref_origin.tolist()
        canvas_shape = np.ceil(ref_upper - ref_origin).astype(int).tolist()
        summary_mode = "joint summary; reference canvas"
    elif args.canvas_mode == "round":
        # p31 writes the same 0.01-pixel positions to both the config and coordinate CSV.
        tiles = TiffDirectReader._parse_config(args.config_file, None, None)
        positions = np.asarray([[tile["y"], tile["x"]] for tile in tiles])
        origin = positions.min(axis=0)
        tile_size = np.asarray(summary["rounds"][args.round_name]["tile_size_yx"])
        canvas_origin = origin.tolist()
        canvas_shape = np.ceil(positions.max(axis=0) - origin + tile_size).astype(int).tolist()
        summary_mode = "joint summary; current-round canvas"
    tile_transform = build_tile_transform(
        transform_spec, fill="nearest" if args.zero_safe_blend else "zero"
    )

    path_2d = f"{args.output_image_prefix}_2d.ome.tif"
    path_3d = f"{args.output_image_prefix}_3d.ome.tif"
    slice_paths = [
        (index, f"{args.output_image_prefix}_z{index:03d}_2d.ome.tif")
        for index in slice_indices
    ]
    output_paths = [path_2d] + [path for _, path in slice_paths]
    if do_make_3d:
        output_paths.append(path_3d)
    use_flat_field = args.flat_field.lower() != "none"
    slice_field_mode = args.slice_flat_field.lower()
    renders_planes = bool(slice_paths) or do_make_3d
    # Single slices and the 3D stack get a profile of their own, saved next to the MIP's.
    separate_slice_field = renders_planes and slice_field_mode not in {"same", "none"}
    applied_profile_path = f"{args.output_image_prefix}_flatfield.tif"
    applied_slice_profile_path = f"{args.output_image_prefix}_slice_flatfield.tif"
    canvas_path = f"{args.output_image_prefix}_canvas.json"
    if use_flat_field:
        output_paths.append(applied_profile_path)
    if separate_slice_field:
        output_paths.append(applied_slice_profile_path)
    if args.canvas_mode != "joint":
        output_paths.append(canvas_path)
    existing_outputs = [path for path in output_paths if os.path.lexists(path)]
    if existing_outputs:
        raise FileExistsError(f"Outputs already exist: {', '.join(existing_outputs)}")
    os.makedirs(os.path.dirname(os.path.abspath(args.output_image_prefix)), exist_ok=True)

    flat_field = None
    slice_flat_field = None
    if use_flat_field or separate_slice_field:
        # Estimation dependencies are only needed when correction is enabled.
        from p33_estimate_flat_field import estimate_flat_fields, load_flat_field

        # auto pools the FOVs this config consumes: each FOV's maximum over z for the MIP
        # profile, its mean over z for the slice profile, both from one read.
        projections = []
        if args.flat_field.lower() == "auto":
            projections.append("max")
        if separate_slice_field and slice_field_mode == "auto":
            projections.append("mean")
        estimated = {}
        if projections:
            tiles = TiffDirectReader._parse_config(
                args.config_file, args.channel_from, args.channel_to
            )
            source_files = [os.path.join(args.input_dir, tile["filename"]) for tile in tiles]
            estimated = estimate_flat_fields(source_files, projections=projections)

        def resolve_profile(label, spec, projection):
            if projection in estimated:
                profile = estimated[projection]
                print(f"{label}: auto ({projection} over z) from {len(source_files)} selected FOVs")
            else:
                profile = load_flat_field(spec)
                print(f"{label}: {os.path.abspath(spec)}")
            print(
                f"{label} sensor YX: {profile.shape}, "
                f"correction gain min/max: {1 / profile.max():.4g}/{1 / profile.min():.4g}"
            )
            return profile

        if use_flat_field:
            flat_field = resolve_profile("Flat field", args.flat_field, "max")
        if separate_slice_field:
            slice_flat_field = resolve_profile("Slice flat field", args.slice_flat_field, "mean")
    if not renders_planes:
        if slice_field_mode != "same":
            print("Slice flat field: unused (no z-slice or 3D output)")
    elif not separate_slice_field:
        slice_flat_field = flat_field if slice_field_mode == "same" else None
        print(f"Slice flat field: {'same as the MIP' if slice_flat_field is not None else 'none'}")

    def build_mosaic(aligner):
        if args.zero_safe_blend:
            return BlendMosaic(aligner, aligner.mosaic_shape, zero_safe=True, verbose=True)
        if args.blend_rounding:
            return BlendMosaic(aligner, aligner.mosaic_shape, blend_rounded, verbose=True)
        return Mosaic(aligner=aligner, shape=aligner.mosaic_shape, verbose=True)

    channel_info = ""
    if args.channel_from and args.channel_to:
        channel_info = f" (replacing {args.channel_from} -> {args.channel_to})"
    print(f"=== Direct Stitch{channel_info} ===")
    print(f"Config: {args.config_file}")
    print(f"Output Prefix: {args.output_image_prefix}")
    print(f"Output format: {args.output_format}")
    print(f"Round: {args.round_name}")
    print(f"Summary mode: {summary_mode}")
    print(f"Rotate90: {rotate90}")
    print(f"Blend rounding: {args.blend_rounding}")
    print(f"Zero-safe blend: {args.zero_safe_blend}")
    if canvas_origin is not None:
        print(f"Canvas origin (Y, X): {canvas_origin}")
        print(f"Canvas shape (Y, X): {canvas_shape}")
    print(
        f"Tile transform: {'applied from ' + args.tile_transform_json if tile_transform else 'none'}"
    )

    print("\n=== Phase 1: Writing 2D MIP Mosaic (Direct, no alignment) ===")
    reader_2d = TiffDirectReader(
        args.input_dir,
        args.config_file,
        channel_from=args.channel_from,
        channel_to=args.channel_to,
        mode="mip",
        rotate90=rotate90,
        pixel_size_um=args.pixel_size_um,
        output_format=args.output_format,
        tile_transform=tile_transform,
        flat_field=flat_field,
        flat_field_border=args.flat_field_border,
    )
    aligner_2d = DirectAligner(reader_2d, canvas_origin, canvas_shape)

    mosaic_2d = build_mosaic(aligner_2d)
    writer_2d = PyramidWriter(
        mosaics=[mosaic_2d], path=path_2d, scale=2, tile_size=1024, verbose=True
    )
    writer_2d.run()
    print(f"2D Image saved: {path_2d}")

    for slice_index, path_slice in slice_paths:
        print(f"\n=== Phase 2: Writing Z-slice {slice_index} Mosaic ===")
        reader_slice = TiffDirectReader(
            args.input_dir,
            args.config_file,
            channel_from=args.channel_from,
            channel_to=args.channel_to,
            mode="slice",
            rotate90=rotate90,
            pixel_size_um=args.pixel_size_um,
            slice_index=slice_index,
            output_format=args.output_format,
            tile_transform=tile_transform,
            flat_field=slice_flat_field,
            flat_field_border=args.flat_field_border,
        )
        aligner_slice = DirectAligner(reader_slice, canvas_origin, canvas_shape)

        mosaic_slice = build_mosaic(aligner_slice)
        writer_slice = PyramidWriter(
            mosaics=[mosaic_slice],
            path=path_slice,
            scale=2,
            tile_size=1024,
            verbose=True,
        )
        writer_slice.run()
        print(f"Z-slice {slice_index} image saved: {path_slice}")

    if do_make_3d:
        print("\n=== Phase 3: Writing 3D Stack Mosaic ===")
        reader_3d = TiffDirectReader(
            args.input_dir,
            args.config_file,
            channel_from=args.channel_from,
            channel_to=args.channel_to,
            mode="stack",
            rotate90=rotate90,
            pixel_size_um=args.pixel_size_um,
            output_format=args.output_format,
            tile_transform=tile_transform,
            flat_field=slice_flat_field,
            flat_field_border=args.flat_field_border,
        )
        aligner_3d = DirectAligner(reader_3d, canvas_origin, canvas_shape)

        mosaic_3d = build_mosaic(aligner_3d)
        writer_3d = PyramidWriter(
            mosaics=[mosaic_3d], path=path_3d, scale=2, tile_size=1024, verbose=True
        )
        writer_3d.run()
        print(f"3D Image saved: {path_3d}")

    if flat_field is not None:
        with open(applied_profile_path, "xb") as handle:
            tifffile.imwrite(handle, flat_field, photometric="minisblack", metadata={"axes": "YX"})
        print(f"Applied flat field saved: {applied_profile_path}")
    if separate_slice_field:
        with open(applied_slice_profile_path, "xb") as handle:
            tifffile.imwrite(handle, slice_flat_field, photometric="minisblack", metadata={"axes": "YX"})
        print(f"Applied slice flat field saved: {applied_slice_profile_path}")
    if args.canvas_mode != "joint":
        canvas = {
            "canvas_mode": args.canvas_mode,
            "canvas_origin_yx": canvas_origin,
            "canvas_shape_yx": canvas_shape,
            "rotate90": rotate90,
            "round_name": args.round_name,
            "joint_summary": os.path.abspath(args.tile_transform_json),
        }
        if ref_canvas_config is not None:
            canvas["ref_tile_config"] = os.path.abspath(ref_canvas_config)
        else:
            canvas["tile_config"] = os.path.abspath(args.config_file)
        with open(canvas_path, "x") as handle:
            json.dump(canvas, handle, indent=2)
        print(f"Canvas saved: {canvas_path}")

    print("\nDirect stitch complete.")


if __name__ == "__main__":
    main()
