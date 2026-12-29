"""Estimate one sensor-oriented flat-field profile per imaging round and channel."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_erosion, gaussian_filter, zoom
import tifffile


ROUND_ROLES = {"ref", "IF", "seqE"}
DEFAULT_SIGMA = 64.0
PROJECTIONS = ("max", "mean")

# Tissue pooling: tissue is selected on blocks, the profile is averaged on cells (sensor pixels).
# Little of the tissue's own pattern gets into that profile, so narrow smoothing is enough.
TISSUE_SIGMA = 4.0
BLOCK = 32
CELL = 4
# Every block needs this many FOVs with tissue. The tissue's brightness in a block varies by
# 10-40 % from FOV to FOV, so ten of them can still leave 12 % of noise in the profile.
MIN_FOVS = 10
# The neighbours' exposures bleach the overlaps, which leaves a dark border with a steep edge in
# the tiles: up to 240 px wide in 2048 px Leica tiles that overlap by 202 px, 254 adds a margin.
# An open side (no neighbour) is not bleached; there the profile takes the mean of the
# INNER_PIXELS next to the border.
BORDER_PIXELS = 254
INNER_PIXELS = 60


class SparseTissueError(ValueError):
    """Too few FOVs show tissue in some part of the sensor for tissue pooling."""


def _normalise_profile(image, source):
    if image.ndim != 2 or not np.isfinite(image).all() or np.any(image <= 0):
        raise ValueError(f"Expected a finite, positive YX flat-field profile: {source}")
    profile = (image / image.mean(dtype=np.float64)).astype(np.float32)
    if not np.isfinite(profile).all() or np.any(profile <= 0):
        raise ValueError(f"Flat-field profile cannot be represented as positive float32: {source}")
    return profile


def load_flat_field(path):
    """Read a YX TIFF profile and normalize its sensor gain to mean one."""
    return _normalise_profile(tifffile.imread(path), path)


def _read_fov_stack(path):
    """Read one grayscale FOV as ZYX; a YX image becomes a single plane."""
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        if series.axes == "YX":
            return series.asarray()[np.newaxis]
        if series.axes in {"ZYX", "QYX", "IYX"}:
            # Plain multi-page grayscale TIFF may label its page axis Q or I.
            return series.asarray()
        raise ValueError(f"Expected grayscale YX or ZYX TIFF at {path}, got {series.axes}")


def _project_fov(path, projections, slice_planes=None):
    """Read one FOV once and return {projection: YX plane}.

    max covers the whole stack, mean the 1-based slice_planes (first, last) or the whole stack.
    """
    stack = _read_fov_stack(path)
    planes = {}
    for name in projections:
        if name == "max":
            planes[name] = np.max(stack, axis=0).astype(np.float64)
            continue
        first, last = slice_planes or (1, len(stack))
        if last > len(stack):
            raise ValueError(f"Slice planes {first}-{last} exceed the {len(stack)} planes of {path}")
        planes[name] = np.mean(stack[first - 1 : last], axis=0, dtype=np.float64)
    return planes


def estimate_flat_fields(paths, sigma=DEFAULT_SIGMA, projections=("max",), slice_planes=None):
    """Average one z projection per FOV, then smooth and normalize in the sensor frame.

    max (the MIP) suits the MIP mosaic. mean stays proportional to the illumination, so it
    suits single slices and the 3D stack, where the MIP of a sparse channel flattens the
    profile. slice_planes limits mean to these 1-based planes (first, last). Each FOV is read
    once; returns {projection: profile}.
    """
    projections = tuple(dict.fromkeys(projections))
    if not projections or not set(projections) <= set(PROJECTIONS):
        raise ValueError(f"Projections must be among {', '.join(PROJECTIONS)}: {projections}")
    totals = dict.fromkeys(projections)
    count = 0
    for count, path in enumerate(paths, start=1):
        for name, plane in _project_fov(path, projections, slice_planes).items():
            total = totals[name]
            if total is None:
                totals[name] = plane
            elif plane.shape != total.shape:
                raise ValueError(f"TIFF shape {plane.shape} does not match {total.shape}: {path}")
            else:
                total += plane

    if count == 0:
        raise ValueError("Flat-field estimation requires at least one source TIFF")
    return {
        name: _normalise_profile(
            gaussian_filter(total / count, sigma=sigma), f"pooled FOV {name} projections"
        )
        for name, total in totals.items()
    }


def estimate_flat_field(paths, sigma=DEFAULT_SIGMA, projection="max"):
    """Profile from one z projection per FOV; see estimate_flat_fields."""
    return estimate_flat_fields(paths, sigma=sigma, projections=(projection,))[projection]


def _bin(image, size):
    height, width = image.shape
    return image.reshape(height // size, size, width // size, size).mean(axis=(1, 3))


def _trimmed_mean(values):
    """Mean over the FOVs (first axis) without the lowest and highest 15 %; NaN is no value."""
    ordered = np.sort(values, axis=0)  # NaN goes last
    count = np.isfinite(ordered).sum(axis=0)
    cut = (0.15 * count).astype(int)
    rank = np.arange(len(ordered))[:, np.newaxis, np.newaxis]
    kept = (rank >= cut) & (rank < count - cut)
    total = np.where(kept, ordered, 0).sum(axis=0, dtype=np.float64)
    return np.where(count > 0, total / np.maximum(count - 2 * cut, 1), np.nan)


def _average_tissue(cells, tissue):
    """Average the tissue cells of the FOVs, each FOV divided by its own brightness level.

    A FOV's level is its tissue relative to the profile below that tissue, so a partly covered
    FOV counts like a full one. Level and profile are refined in turn on blocks.
    """
    ratio = BLOCK // CELL
    blocks = np.stack([_bin(image, ratio) for image in cells])
    profile = np.ones(tissue.shape[1:])
    for _ in range(8):
        levels = (blocks * tissue).sum(axis=(1, 2)) / (profile * tissue).sum(axis=(1, 2))
        levels = levels[:, np.newaxis, np.newaxis]
        profile = _trimmed_mean(np.where(tissue, blocks / levels, np.nan))
        profile = np.where(np.isfinite(profile), profile, 1)
        profile /= profile.mean()
    tissue_cells = tissue.repeat(ratio, axis=1).repeat(ratio, axis=2)
    profile = _trimmed_mean(np.where(tissue_cells, cells / levels, np.nan))
    return np.where(np.isfinite(profile), profile, np.nanmean(profile))


def _pool_tissue(cells, blocks, inside, label):
    """Cell profile from the tissue blocks of all FOVs; inside excludes the open borders.

    Tissue lies between 0.4 and 3 times the usual level, away from its edges; FOVs with less
    than 15 % of it are left out. The bleached border would hide dim tissue from a threshold on
    the raw brightness, so tissue is selected again after dividing by the profile it gave.
    """
    profile = np.ones(blocks.shape[1:])
    for _ in range(3):
        corrected = blocks / profile
        level = np.median(np.percentile(corrected, 75, axis=(1, 2)))
        tissue = (corrected > 0.4 * level) & (corrected < 3 * level)
        tissue = np.stack([binary_erosion(mask, border_value=1) for mask in tissue]) & inside
        selected = tissue.mean(axis=(1, 2)) > 0.15
        fovs = tissue[selected].sum(axis=0)[inside.any(axis=0)]
        if not selected.any() or fovs.min() < MIN_FOVS:
            raise SparseTissueError(
                f"{label}: fewer than {MIN_FOVS} FOVs show tissue in part of the sensor"
            )
        pooled = _average_tissue(cells[selected], tissue[selected])
        profile = _bin(pooled, BLOCK // CELL)
    print(
        f"{label}: {selected.sum()} of {len(selected)} FOVs used, "
        f"{fovs.min()}-{fovs.max()} per sensor block"
    )
    return pooled


def estimate_tissue_flat_fields(tiles, sigma=TISSUE_SIGMA, projections=("max",), slice_planes=None):
    """Average only the tissue of the FOVs, so the layout of the section stays out of the profile.

    tiles maps each FOV path to its open sides (see open_sides). Every FOV counts with its own
    brightness level, bright spots are capped and extreme FOVs trimmed at each sensor cell.
    Otherwise as estimate_flat_fields.
    """
    projections = tuple(dict.fromkeys(projections))
    if not projections or not set(projections) <= set(PROJECTIONS):
        raise ValueError(f"Projections must be among {', '.join(PROJECTIONS)}: {projections}")
    if not tiles:
        raise ValueError("Flat-field estimation requires at least one source TIFF")
    blocks = {name: [] for name in projections}
    cells = {name: [] for name in projections}
    inside = []
    shape = None
    for path, sides in tiles.items():
        for name, plane in _project_fov(path, projections, slice_planes).items():
            shape = shape or plane.shape
            if plane.shape != shape:
                raise ValueError(f"TIFF shape {plane.shape} does not match {shape}: {path}")
            if any(size % BLOCK for size in shape):
                raise ValueError(f"Tissue pooling needs a sensor size divisible by {BLOCK}: {shape}")
            block = _bin(plane, BLOCK)
            cap = max(2.5 * np.percentile(block, 75), 1e-3)
            blocks[name].append(block)
            cells[name].append(np.minimum(_bin(plane, CELL), cap).astype(np.float32))
        inside.append(_inside_open_borders(block.shape, sides))

    profiles = {}
    for name in projections:
        label = f"tissue in the FOV {name} projections"
        pooled = _pool_tissue(np.stack(cells[name]), np.stack(blocks[name]), np.stack(inside), label)
        smooth = gaussian_filter(pooled, sigma / CELL, mode="nearest")
        full = zoom(smooth, CELL, order=1, mode="nearest", grid_mode=True)
        profiles[name] = _normalise_profile(full, label)
    return profiles


def open_sides(positions_yx, tile_size_yx, rotate90=False):
    """Return each tile's (left, right, top, bottom), True where no other tile overlaps it.

    Positions and size are those on the mosaic. With rotate90 (tiles turned clockwise before
    placement, as in steps 31 and 32) the sides are given for the sensor image before the turn.
    """
    positions = np.asarray(positions_yx, dtype=float)
    height, width = tile_size_yx
    step_y, step_x = np.moveaxis(positions[np.newaxis] - positions[:, np.newaxis], -1, 0)
    far_y, far_x = np.abs(step_y), np.abs(step_x)
    beside = (far_y < height / 2) & (far_x > width / 2) & (far_x < width)
    stacked = (far_x < width / 2) & (far_y > height / 2) & (far_y < height)
    covered = np.stack([
        beside & (step_x < 0), beside & (step_x > 0), stacked & (step_y < 0), stacked & (step_y > 0),
    ]).any(axis=2)
    if rotate90:
        covered = covered[[2, 3, 1, 0]]
    return [tuple(sides) for sides in (~covered.T).tolist()]


def _inside_open_borders(shape, sides):
    """Mask of the blocks outside the borders of the open sides."""
    border = -(-BORDER_PIXELS // BLOCK)
    left, right, top, bottom = sides
    inside = np.ones(shape, dtype=bool)
    inside[:, :border] &= not left
    inside[:, -border:] &= not right
    inside[:border] &= not top
    inside[-border:] &= not bottom
    return inside


def fill_open_sides(profile, sides, border):
    """Replace the outer `border` pixels of the open sides by the level just inside them."""
    inner = border + INNER_PIXELS
    if inner > min(profile.shape):
        raise ValueError(f"A flat-field border of {border} px does not fit the sensor {profile.shape}")
    left, right, top, bottom = sides
    filled = profile.copy()
    if left:
        filled[:, :border] = filled[:, border:inner].mean(axis=1, keepdims=True)
    if right:
        filled[:, -border:] = filled[:, -inner:-border].mean(axis=1, keepdims=True)
    if top:
        filled[:border] = filled[border:inner].mean(axis=0, keepdims=True)
    if bottom:
        filled[-border:] = filled[-inner:-border].mean(axis=0, keepdims=True)
    return filled


def read_open_sides(joint_summary, role):
    """Return {tile name: open sides} for one round of a step 31 joint summary."""
    summary = json.loads(Path(joint_summary).read_text(encoding="utf-8"))
    if "rounds" not in summary:
        raise ValueError(f"Tissue pooling needs a joint summary with per-round metadata: {joint_summary}")
    layout = summary["rounds"][role]
    with open(layout["coordinates"], encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    positions = [(float(row["global_y"]), float(row["global_x"])) for row in rows]
    sides = open_sides(positions, layout["tile_size_yx"], summary["rotate90"])
    return {row["filename"]: tile for row, tile in zip(rows, sides)}


def plane_range(text):
    """Parse FIRST-LAST, 1-based and inclusive."""
    first, last = (int(value) for value in text.split("-"))
    if not 1 <= first <= last:
        raise ValueError(text)
    return first, last


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input_manifest", required=True, type=Path,
        help=(
            "CSV columns round,channel,source_tiff; --pooling tissue also needs joint_summary. "
            "Relative paths resolve from the CSV directory."
        ),
    )
    parser.add_argument("--output_dir", required=True, type=Path, help="New directory for profiles and profiles.csv.")
    parser.add_argument(
        "--pooling", choices=("all", "tissue"), default="all",
        help=(
            "all averages every pixel of every FOV. tissue averages the tissue only, without the "
            "outer border of tile sides that have no neighbour; the step 31 joint summary in the "
            "manifest column joint_summary gives the neighbours, and profiles.csv gets the column "
            "border_pixels, which makes step 32 treat those sides the same way. A channel with too "
            "little tissue, such as sparse spots, falls back to all with a warning."
        ),
    )
    parser.add_argument(
        "--sigma", type=float,
        help=(
            "Gaussian smoothing sigma in sensor pixels; "
            f"default {DEFAULT_SIGMA:g} for --pooling all, {TISSUE_SIGMA:g} for tissue."
        ),
    )
    parser.add_argument(
        "--slice_projection", choices=("none", "mean"), default="none",
        help=(
            "mean also writes a profile from each FOV's mean over z, for the single-slice and "
            "3D mosaics (profiles.csv column slice_profile_tif); none keeps them on the MIP profile."
        ),
    )
    parser.add_argument(
        "--slice_planes", type=plane_range, metavar="FIRST-LAST",
        help="Limit that mean to these 1-based planes, e.g. 21-25 for z-slice 23; default: all planes.",
    )
    args = parser.parse_args()
    slice_profiles = args.slice_projection != "none"
    if args.slice_planes and not slice_profiles:
        parser.error("--slice_planes needs --slice_projection mean")
    tissue = args.pooling == "tissue"
    sigma = args.sigma if args.sigma is not None else TISSUE_SIGMA if tissue else DEFAULT_SIGMA

    input_manifest = args.input_manifest.resolve(strict=True)
    groups = {}
    tile_sides = {}
    with input_manifest.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            role = row["round"].strip()
            channel = row["channel"].strip()
            if role not in ROUND_ROLES or Path(channel).name != channel or channel in {"", ".", ".."}:
                raise ValueError(f"Invalid flat-field round or channel: {role!r}, {channel!r}")
            source = input_manifest.parent / row["source_tiff"].strip()
            path = source.resolve(strict=True)
            paths = groups.setdefault((role, channel), {})
            if path in paths:
                raise ValueError(f"Repeated FOV for {role}/{channel}: {path}")
            paths[path] = None
            if tissue:
                if not (row.get("joint_summary") or "").strip():
                    raise ValueError(f"--pooling tissue needs a joint_summary for {source}")
                summary = input_manifest.parent / row["joint_summary"].strip()
                if (summary, role) not in tile_sides:
                    tile_sides[summary, role] = read_open_sides(summary, role)
                # The summary lists the tile names of the stitching layout, which are links.
                if source.name not in tile_sides[summary, role]:
                    raise ValueError(f"{source.name} is not among the {role} tiles of {summary}")
                paths[path] = tile_sides[summary, role][source.name]
    if not groups:
        raise ValueError(f"No source TIFFs listed in {input_manifest}")

    output_dir = args.output_dir.absolute()
    output_dir.mkdir(parents=True)
    output_dir = output_dir.resolve(strict=True)
    print(f"Source manifest: {input_manifest}")
    print(f"Output directory: {output_dir}")
    print(f"Pooling: {args.pooling}")
    print(f"Gaussian sigma: {sigma:g} sensor pixels")
    print(f"Slice projection: {args.slice_projection}")
    if args.slice_planes:
        print("Slice planes: {}-{}".format(*args.slice_planes))

    # MIP profiles go to <role>/<channel>.tif, slice profiles to <projection>_projection/<role>/.
    layout = {"max": output_dir}
    if slice_profiles:
        layout[args.slice_projection] = output_dir / f"{args.slice_projection}_projection"
    profiles = []
    for (role, channel), paths in groups.items():
        print(f"Estimating {role}/{channel} from {len(paths)} FOV TIFFs")
        options = {"projections": tuple(layout), "slice_planes": args.slice_planes}
        estimated = None
        if tissue:
            try:
                estimated = estimate_tissue_flat_fields(paths, sigma=sigma, **options)
            except SparseTissueError as error:
                print(f"WARNING: {role}/{channel} falls back to --pooling all "
                      f"(sigma={DEFAULT_SIGMA:g} sensor pixels); {error}")
        border = BORDER_PIXELS if estimated else ""
        if not estimated:
            estimated = estimate_flat_fields(paths, sigma=DEFAULT_SIGMA if tissue else sigma, **options)
        row = [role, channel]
        for projection, root in layout.items():
            profile = estimated[projection]
            profile_path = root / role / f"{channel}.tif"
            profile_path.parent.mkdir(parents=True, exist_ok=True)
            tifffile.imwrite(profile_path, profile, photometric="minisblack")
            row.append(profile_path)
            print(
                f"Wrote {projection} over z: {profile_path}, "
                f"gain min={profile.min():.4g}, max={profile.max():.4g}"
            )
        if tissue:
            row.append(border)
        profiles.append(row)

    profile_manifest = output_dir / "profiles.csv"
    with profile_manifest.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ("round", "channel", "profile_tif")
            + (("slice_profile_tif",) if slice_profiles else ())
            + (("border_pixels",) if tissue else ())
        )
        writer.writerows(profiles)
    print(f"Profile manifest: {profile_manifest}")


if __name__ == "__main__":
    main()
