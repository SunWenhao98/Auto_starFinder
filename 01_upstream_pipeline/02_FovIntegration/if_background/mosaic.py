"""One marker of one sample put together to the whole section. usage: mosaic.py <marker> <mip|z>   (started by p36_if_background.py)

Same tile positions, flat field (also on tile sides without a neighbour), turning, blending and canvas as the mosaic of
step 32 (--zero_safe_blend true), so every pixel lies on that mosaic. The kept area of the fields is stitched like an image
(255 = kept); from half on a pixel is kept.
    z     kept pixels carry the value of the step 32 slice, all others 0
    mip   max projection over the kept voxels only, stitched like the raw one; never above the step 32 projection
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import p32_ashlar_stitch_mosaic_joint as p32  # noqa: E402
from p33_estimate_flat_field import fill_open_sides, load_flat_field, open_sides  # noqa: E402

RUN = json.loads(Path(os.environ["IFBG_RUN_FILE"]).read_text(encoding="utf-8"))
SIDE, HALF = 2048, 128
START = time.time()


def say(*words: object) -> None:
    print(f"{time.time() - START:6.0f}s", *words, flush=True)


def write_pyramid(path: Path, image: np.ndarray) -> None:
    """Tiled OME-TIFF with the writer of step 32; read back and compared before it takes its final name."""
    mosaic = SimpleNamespace(
        shape=image.shape,
        channels=[0],
        dtype=np.uint8,
        assemble_channel=lambda channel, out=image: out,
        aligner=SimpleNamespace(
            metadata=SimpleNamespace(pixel_dtype=np.dtype(np.uint8), pixel_size=RUN["pixel_size_um"])
        ),
    )
    with TemporaryDirectory(dir=path.parent, prefix="if_background_") as directory:
        part = Path(directory) / path.name
        p32.PyramidWriter(mosaics=[mosaic], path=str(part), scale=2, tile_size=1024, verbose=False).run()
        with tifffile.TiffFile(part) as tif:
            if not np.array_equal(np.squeeze(tif.series[0].levels[0].asarray()), image):
                raise OSError(f"file differs from the image in memory: {part}")
        # Publish the verified image without replacing a file that already exists.
        path.hardlink_to(part)


def main() -> None:
    marker, projection = sys.argv[1:3]
    suffix = "" if projection == "mip" else f"_z{RUN['slice_index']:03d}"
    with tifffile.TiffFile(f"{RUN['mosaic_prefix']}_{marker}{suffix}_2d.ome.tif") as tif:
        raw = np.squeeze(tif.series[0].levels[0].asarray())
    canvas = RUN["canvas"]
    if raw.dtype != np.uint8 or tuple(canvas["canvas_shape_yx"]) != raw.shape:
        raise ValueError(f"step 32 mosaic and canvas file do not fit: {raw.dtype} {raw.shape} {canvas}")
    say(RUN["sample"], marker, projection, "step 32 mosaic", raw.shape)

    fields = p32.TiffDirectReader._parse_config(RUN["tile_config"], None, None)
    summary = json.loads(Path(RUN["tile_transform_json"]).read_text(encoding="utf-8"))
    turn = p32.build_tile_transform(summary["rounds"]["IF"]["tile_transform"], fill="nearest") or (lambda tile: tile)
    kind = "flatfield" if projection == "mip" else "slice_flatfield"
    flat_field = load_flat_field(f"{RUN['mosaic_prefix']}_{marker}_{kind}.tif")
    border = RUN["flat_field_border_px"][marker]
    sides = open_sides([(field["y"], field["x"]) for field in fields], (SIDE, SIDE))
    profiles = {key: fill_open_sides(flat_field, key, border) if border else flat_field for key in set(sides)}
    say(f"flat field border {border} px,", sum(map(any, sides)), "fields have a side without a neighbour")

    light, area = np.zeros(raw.shape, np.uint8), np.zeros(raw.shape, np.uint8)
    light_seen, area_seen = np.zeros(raw.shape, bool), np.zeros(raw.shape, bool)
    for field, open_side in zip(fields, sides):
        position = int(Path(field["filename"]).stem.removeprefix("Position"))
        data = np.load(Path(RUN["output_dir"]) / "fields" / f"Position{position:03d}" / "clean.npz")
        place = np.array([field["y"], field["x"]]) - canvas["canvas_origin_yx"]
        value = data[f"{projection}|{marker}"]
        kept = np.unpackbits(data[f"k{projection}|{marker}"], count=SIDE * SIDE).reshape(SIDE, SIDE)
        corrected = np.clip(np.rint(value / profiles[open_side]), 0, 255).astype(np.uint8)
        p32.paste_covered(light, light_seen, turn(corrected), place)
        p32.paste_covered(area, area_seen, turn((kept * 255).astype(np.uint8)), place)
    say(len(fields), "fields pasted")

    out = np.zeros(raw.shape, np.uint8)
    inner = same = kept_pixels = 0
    for y in range(0, raw.shape[0], 1024):
        rows = slice(y, y + 1024)
        a, c, r = area[rows], light[rows], raw[rows]
        if projection == "z":
            out[rows] = np.where(a >= HALF, r, 0)
        else:
            value = np.minimum(np.rint(c.astype(np.float32) * 255 / np.maximum(a, 1)), r)
            out[rows] = np.where(a >= HALF, value, 0)
        whole = a == 255
        inner += int(whole.sum())
        same += int((c[whole] == r[whole]).sum())
        kept_pixels += int((a >= HALF).sum())
    check = {
        "marker": marker,
        "projection": projection,
        "fields": len(fields),
        "kept_percent_of_imaged_area": round(100 * kept_pixels / max(int(area_seen.sum()), 1), 3),
        "same_as_step32_percent": round(100 * same / max(inner, 1), 3),
    }
    name = f"{RUN['output_prefix']}_{marker}_nobg{suffix}_2d"
    write_pyramid(Path(RUN["output_dir"]) / f"{name}.ome.tif", out)
    with (Path(RUN["output_dir"]) / f"{name}.json").open("x", encoding="utf-8") as handle:
        json.dump(check, handle, indent=1)
    say("DONE", check)


if __name__ == "__main__":
    main()
