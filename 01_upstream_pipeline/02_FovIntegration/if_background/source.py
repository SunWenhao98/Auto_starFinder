"""Images of one sample as the rules need them: raw stacks, flat fields and tile positions of the joint stitching.

All paths come from the run file written by p36_if_background.py (environment variable IFBG_RUN_FILE).
IFBG_RAW_PREFIX replaces the raw folder by a copy in the memory of the compute node.
"""

from __future__ import annotations

import json
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
import tifffile

sys.path.append(str(Path(__file__).resolve().parents[1]))
from p33_estimate_flat_field import fill_open_sides, open_sides  # noqa: E402

RUN = json.loads(Path(os.environ["IFBG_RUN_FILE"]).read_text(encoding="utf-8"))
CHANNELS = ("DAPI", "561-CA9", "488-CD144", "647-CD31")
SIDE = 2048
RAW_PREFIX = os.environ.get("IFBG_RAW_PREFIX") or RUN["raw_prefix"]
IO = ThreadPoolExecutor(4)  # few files at a time: the shared disk is used by everybody


def raw_file(channel: str, position: int, prefix: str | None = None) -> str:
    return f"{prefix or RAW_PREFIX}{channel}/Position{position:03d}.tif"


def read(sample: str, position: int, channel: str, cut: tuple[slice, slice] | None = None) -> np.ndarray:
    """One raw stack (z, y, x), or only the rows and columns given by cut.

    Plain reads of whole rows; memory mapping stalls the shared disk.
    """
    path = raw_file(channel, position)
    if cut is None:
        return np.squeeze(tifffile.imread(path))
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        offset, shape = series.dataoffset, [n for n in series.shape if n > 1]
        if offset is None or series.dtype != np.uint8:
            raise ValueError(f"expected one contiguous uint8 stack: {path}")
    (depth, height, width), (rows, columns) = shape, cut
    out = np.empty((depth, rows.stop - rows.start, columns.stop - columns.start), np.uint8)
    with open(path, "rb", buffering=0) as handle:
        for z in range(depth):
            handle.seek(offset + (z * height + rows.start) * width)
            block = np.empty((rows.stop - rows.start) * width, np.uint8)
            if handle.readinto(block) != block.size:
                raise OSError(f"file is shorter than expected: {path}")
            out[z] = block.reshape(-1, width)[:, columns]
    return out


@lru_cache(maxsize=None)
def layout() -> dict[int, tuple[float, float]]:
    """x, y (px) of every stitched field in the section."""
    text = Path(RUN["tile_config"]).read_text(encoding="utf-8")
    found = re.findall(r"Position(\d+)\.tif; ; \(([-\d.]+), ([-\d.]+)", text)
    return {int(p): (float(x), float(y)) for p, x, y in found}


@lru_cache(maxsize=None)
def open_fields() -> dict[int, tuple[bool, ...]]:
    """Sides of every field (left, right, top, bottom) without a neighbour, by the rule of step 32."""
    places = layout()
    return dict(zip(places, open_sides([(y, x) for x, y in places.values()], (SIDE, SIDE))))


@lru_cache(maxsize=None)
def profile(channel: str, sides: tuple[bool, ...] | None) -> np.ndarray:
    field = np.squeeze(tifffile.imread(f"{RUN['mosaic_prefix']}_{channel}_slice_flatfield.tif")).astype(np.float32)
    field = field / field.mean()
    return fill_open_sides(field, sides, RUN["flat_field_border_px"][channel]) if sides else field


def flat(sample: str, channel: str, position: int) -> np.ndarray:
    """Slice flat field of step 33 for one field, mean 1.

    The dark border in it comes from the exposures of the neighbours; a side without a neighbour has none and gets the
    level just inside that border, as in step 32.
    """
    border = RUN["flat_field_border_px"][channel]
    return profile(channel, open_fields().get(position) if border else None)


def tiles(sample: str) -> dict[int, tuple[float, float]]:
    """x, y (px) of every stitched field in the frame of the raw IF images.

    Step 32 turns and scales each IF tile about its centre by z -> a z before pasting it;
    the distances between raw tiles are therefore those of the section divided by a.
    """
    turn = json.loads(Path(RUN["tile_transform_json"]).read_text(encoding="utf-8"))["rounds"]["IF"].get(
        "tile_transform"
    )
    a = complex(*turn["complex_a"]) if turn else 1.0
    places = {p: complex(x, y) / a for p, (x, y) in layout().items()}
    return {p: (v.real, v.imag) for p, v in places.items()}
