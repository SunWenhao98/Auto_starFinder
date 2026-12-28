"""Settings of a new sample, measured in its own fields. usage: calibrate.py <part> [position]   (started by p36_if_background.py)

    levels                24 fields spread over the sample: haze of ordinary tissue per channel and slice, grey value per
                          photon, CA9 per DAPI in nuclei
    windows <position>    one of these fields: how far 36 um x 15-slice windows rise over the expected background
    thresholds            most windows hold no signal, so the main peak over all windows describes background; the lines
                          are drawn at fixed factors above it (the same factors for every sample)
    fine <position>       one of these fields: fine structure of ordinary tissue
    granules <position>   one of these fields, processed with these lines: colour of its autofluorescent granules
    settings              all parts together -> settings file of the sample
"""

from __future__ import annotations

import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

os.environ["IFBG_MARGIN_PX"] = "0"  # settings are measured in single fields
from gate import M3, N, UM, Gate, gauss3, per_slice, rep  # noqa: E402
from look import CN, SF, SW  # noqa: E402
from source import CHANNELS, RUN, flat, read, tiles  # noqa: E402

WORK = Path(RUN["output_dir"]) / "settings_work"
CALIBRATION_FIELDS = 24
BLOCK = 16
WINDOW, WINDOW_SLICES = 256, 15
LOW, HIGH, HIGH_LINE = (
    1.2,
    1.75,
    1.4,
)  # lines over the background peak: extension, seeds, seeds of the elongated windows
FAR, USUAL = 1.5, 1.13  # peak over the emptiest tenth of the windows: implausible, usual


def save(name: str, content: object) -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    part = WORK / f"{name}.part"
    part.write_text(json.dumps(content), encoding="utf-8")
    part.replace(WORK / f"{name}.json")


def load(name: str) -> dict:
    return json.loads((WORK / f"{name}.json").read_text(encoding="utf-8"))


def blocks(stack: np.ndarray, size: int) -> np.ndarray:
    depth, height, width = stack.shape
    return stack.reshape(depth, height // size, size, width // size, size).mean((2, 4), dtype=np.float32)


# ---- levels
def field_levels(position: int) -> dict:
    sample, out, level = RUN["sample"], {"position": position}, {}
    for channel in CHANNELS:
        stack = read(sample, position, channel)
        middle = stack[20:26].astype(np.float32)
        spread = (middle[:, :, 1::2] - middle[:, :, ::2]) ** 2 / 2
        mean = blocks(middle, 32)
        variance = spread.reshape(spread.shape[0], 64, 32, 64, 16).mean((2, 4))
        k = (mean > 0.5) & (mean < 60)
        out["gpp_" + channel] = float((variance[k] * mean[k]).sum() / (mean[k] ** 2).sum()) if k.any() else None
        level[channel] = blocks(stack, BLOCK) / blocks(flat(sample, channel, position)[None], BLOCK)
    dapi, ca9 = level["DAPI"], level["561-CA9"]
    tissue = np.zeros(dapi.shape, bool)
    if (dapi > 1.0).any():
        tissue = dapi > 0.35 * np.median(dapi[dapi > 1.0])
    if tissue.mean() > 0.02:  # start from DAPI, then every channel votes
        usual = {c: max(float(np.median(level[c][tissue])), 0.2) for c in CHANNELS}
        vote = sum(np.minimum(level[c] / usual[c], 1.5) for c in CHANNELS) / 4
        tissue = ndi.uniform_filter(vote, (3, 1, 1)) > 0.55
    out["tissue"] = float(tissue.mean())
    for c in CHANNELS:
        out["q40_" + c] = [
            float(np.percentile(level[c][z][tissue[z]], 40).round(3)) if tissue[z].mean() > 0.05 else None
            for z in range(tissue.shape[0])
        ]

    def smooth(a: np.ndarray) -> np.ndarray:
        return ndi.gaussian_filter(a, (0.5, 2, 2), mode="nearest")

    mean_dapi, mean_ca9 = smooth(dapi), smooth(ca9)
    variance = smooth(dapi * dapi) - mean_dapi**2
    covariance = smooth(dapi * ca9) - mean_dapi * mean_ca9
    k = tissue & (variance > 100)
    out["slope"] = float(np.percentile(covariance[k] / variance[k], 50).round(4)) if k.sum() > 200 else None
    return out


def make_levels() -> None:
    positions = sorted(tiles(RUN["sample"]))
    if len(positions) > CALIBRATION_FIELDS:
        steps = np.linspace(0, len(positions) - 1, 2 * CALIBRATION_FIELDS)[::2]
        positions = [positions[int(i)] for i in steps]
    with ProcessPoolExecutor(int(os.environ.get("IFBG_PROCESSES", 8))) as pool:
        rows = [row for row in pool.map(field_levels, positions) if row["tissue"] > 0.3]
    if not rows:
        raise ValueError("no field with enough tissue to measure the settings")
    levels: dict[str, object] = {}
    for channel in CHANNELS:
        levels["gpp_" + channel] = float(np.median([row["gpp_" + channel] for row in rows]))
        q40 = np.array([[np.nan if v is None else v for v in row["q40_" + channel]] for row in rows], float)
        found = np.flatnonzero(np.isfinite(q40).any(0))
        haze = np.full(q40.shape[1], np.nan)
        haze[found] = np.nanmedian(q40[:, found], 0)
        nearest = found[np.abs(np.arange(len(haze))[:, None] - found[None]).argmin(1)]  # slices without tissue
        levels["haze_z_" + channel] = haze[nearest].round(3).tolist()
    slopes = [
        (float(np.median([v for v in row["q40_561-CA9"] if v is not None])), row["slope"])
        for row in rows
        if row["slope"] is not None
    ]
    dim = sorted(slopes)[: max(3, len(slopes) // 2)]  # fields with little CA9
    levels["k0"] = float(np.median([slope for _, slope in dim]))
    levels["dapi_haze"] = float(np.median(np.array(levels["haze_z_DAPI"], float)))
    save("levels", {"fields": [row["position"] for row in rows], "levels": levels})
    print("calibration fields", [row["position"] for row in rows], "CA9 per DAPI", levels["k0"], flush=True)


# ---- windows
def fine_structure(gate: Gate) -> list[float] | None:
    """Fine structure (0.2 - 0.7 um, photon noise taken off) over the haze in ordinary tissue away from nuclei."""
    side, depth = N // 8, gate.nz
    free = (~gate.out).astype(np.float32)
    tissue = per_slice(lambda z: rep(gate.tissue[z] > 0, 2), depth, bool, (side, side))
    window = (3.0, 2.5 / (8 * UM), 2.5 / (8 * UM))

    def total(f) -> np.ndarray:
        small = per_slice(
            lambda z: f(z).reshape(side, 8, side, 8).mean((1, 3), dtype=np.float32) * tissue[z],
            depth,
            shape=(side, side),
        )
        return ndi.gaussian_filter(small, window, mode="nearest", truncate=3)

    def half(a: np.ndarray) -> np.ndarray:
        return a.astype(np.float32).reshape(depth, side // 2, 2, side // 2, 2).mean((2, 4), dtype=np.float32)

    density = gauss3(free, SF)
    nuclei = gate.nuclei()
    small = per_slice(lambda z: nuclei[z].reshape(N // 2, 2, N // 2, 2).any((1, 3)), depth, bool, (N // 2, N // 2))
    disk = np.hypot(*np.ogrid[-2:3, -2:3]) <= 2.3
    off = per_slice(
        lambda z: free[z] * ~rep(ndi.binary_dilation(small[max(z - 1, 0) : z + 2].any(0), disk), 2), depth
    )  # more than 0.7 um from nuclei
    weight = np.maximum(total(lambda z: free[z]), 1e-3)
    share = total(lambda z: off[z]) / weight
    floor = np.maximum(share, 0.02)
    raised = total(lambda z: gate.R[M3[0]][z] * off[z]) / weight / floor
    ok = (half(weight) > 0.4) & (half(tissue) > 0.5) & (half(share) > 0.1) & (half(raised) < 1.1)
    if ok.sum() <= 2000:
        return None
    out = []
    for marker in M3:
        values = gauss3(per_slice(lambda z: gate.U[marker][z] * free[z], depth), SF)
        fine = per_slice(
            lambda z: np.where(density[z] > 0.5, values[z] / np.maximum(density[z], 0.05), gate.S[marker][z]), depth
        )
        wide = gauss3(fine, SW)
        mean = total(lambda z: fine[z] * off[z]) / weight / floor
        spread = total(lambda z: ((fine[z] - wide[z]) * free[z]) ** 2 * off[z]) / weight / floor
        spread = half(spread - gate.gpp[marker] * mean * CN)
        haze = np.asarray(gate.h[marker])[:, None, None]
        out.append(float(np.median((np.sqrt(np.maximum(spread, 0)) / haze)[ok])))
    return out


def measured_field(position: int, levels: dict) -> Gate:
    """The first steps of the rules: granules left out, density over the expected background."""
    gate = Gate(RUN["sample"], position, levels)
    gate.granules()
    gate.Q = None
    gate.expected()
    gate.ratio()
    return gate


def field_windows(position: int) -> None:
    gate = measured_field(position, load("levels")["levels"])
    gate.line_ratio()
    tissue = np.repeat(np.repeat(gate.tissue > 0, 8, 1), 8, 2)  # at every 2nd pixel
    rows = []
    for z in range(0, gate.nz - WINDOW_SLICES + 1, WINDOW_SLICES):
        for y in range(0, N, WINDOW):
            for x in range(0, N, WINDOW):
                zz = slice(z, z + WINDOW_SLICES)
                full = (zz, slice(y, y + WINDOW, 2), slice(x, x + WINDOW, 2))
                inside = tissue[zz, y // 2 : (y + WINDOW) // 2, x // 2 : (x + WINDOW) // 2]
                ok = inside & ~gate.out[full]
                if ok.sum() < 20000 or inside.mean() <= 0.7:
                    continue
                row = {m: np.percentile(gate.R[m][full][ok], [99, 99.9]).round(3).tolist() for m in M3}
                row["dapi"] = float(np.percentile(gate.S["DAPI"][full][ok], 97).round(2))
                for m in M3[1:]:
                    single, pair = (a[m][full][ok].astype(np.float32) for a in (gate.L1, gate.L))
                    row["line_" + m] = [
                        float(np.percentile(single, 99).round(3)),
                        float(np.percentile(pair, 99.9).round(3)),
                    ]
                rows.append(row)
    save(f"windows_{position:03d}", {"windows": rows})
    print(position, len(rows), "windows", flush=True)


# ---- thresholds
def peak(values: np.ndarray, width: float) -> float:
    v = np.log(np.maximum(values, 1e-3))
    grid = np.linspace(np.percentile(v, 1), np.percentile(v, 90), 400)
    return float(np.exp(grid[np.argmax(np.exp(-0.5 * ((grid[:, None] - v[None]) / width) ** 2).sum(1))]))


def lines(
    q99: np.ndarray, q999: np.ndarray, high: float, width: float = 0.06, cap: bool = False
) -> tuple[float, float]:
    """Extension and seed line. cap (CA9, which can fill most windows of a sample): the smaller of the peak and what
    the emptiest tenth of the windows says; otherwise the peak, unless it lies implausibly far above that tenth."""
    low_peak, high_peak = peak(q99, width), peak(q999, width)
    empty = [USUAL * float(np.percentile(q, 10)) for q in (q99, q999)]
    if cap:
        low_peak, high_peak = min(low_peak, empty[0]), min(high_peak, empty[1])
    elif low_peak > FAR / USUAL * empty[0] or high_peak > FAR / USUAL * empty[1]:
        low_peak, high_peak = empty
    return round(LOW * low_peak, 2), round(high * high_peak, 2)


def make_thresholds() -> None:
    base = load("levels")
    parts = [load(f"windows_{position:03d}") for position in base["fields"]]
    rows = [row for part in parts for row in part["windows"]]
    column = lambda key, i: np.array([row[key][i] for row in rows], float)  # noqa: E731
    thresholds = {}
    for marker in M3:
        low, high = lines(column(marker, 0), column(marker, 1), HIGH, cap=marker == M3[0])
        thresholds[marker] = {"t_lo": low, "t_hi": high}
        if marker != M3[0]:
            low, high = lines(column("line_" + marker, 0), column("line_" + marker, 1), HIGH_LINE, 0.03)
            thresholds[marker].update(l_lo=low, l_hi=high)
    levels = {
        **base["levels"],
        "dapi_nuc": float(np.median([row["dapi"] for row in rows])),
        "fine": None,
        "granule": None,
    }
    save("thresholds", {**base, "levels": levels, "thresholds": thresholds})
    print(len(rows), "windows", thresholds, flush=True)


# ---- fine structure
def field_fine(position: int) -> None:
    fine = fine_structure(measured_field(position, load("thresholds")["levels"]))
    save(f"fine_{position:03d}", {"fine": fine})
    print(position, "fine structure", fine, flush=True)


def with_fine_structure() -> dict:
    """Settings so far, with the usual fine structure of the sample (its quieter fields: 30th percentile)."""
    settings = load("thresholds")
    fine = [load(f"fine_{position:03d}")["fine"] for position in settings["fields"]]
    fine = np.array([values for values in fine if values], float)
    if not len(fine):
        raise ValueError("no field with enough ordinary tissue to measure its fine structure")
    settings["levels"]["fine"] = [round(float(v), 3) for v in np.percentile(fine, 30, axis=0)]
    return settings


# ---- granules
def field_granules(position: int) -> None:
    """Median log ratio CD144 / CA9 and CD31 / CA9 in the bright cores of the granules, away from kept vessels."""
    settings = with_fine_structure()
    gate = measured_field(position, settings["levels"])
    kept = gate.masks(settings["thresholds"])
    side = N // 2
    vessel = per_slice(
        lambda z: (kept[M3[1]][z] | kept[M3[2]][z]).reshape(side, 2, side, 2).any((1, 3)), gate.nz, bool, (side, side)
    )
    near = per_slice(
        lambda z: ndi.maximum_filter(vessel[max(z - 8, 0) : z + 9].any(0).view(np.uint8), 25) > 0,
        gate.nz,
        bool,
        (side, side),
    )
    contrast = gate.Qaf
    core = (contrast[M3[0]] > 3) & (contrast[M3[1]] > 3) & ~near[gate.af2]
    over = {m: np.maximum(contrast[m][core] - 1, 0.02) for m in M3}
    colour = [float(np.median(np.log(over[m] / over[M3[0]]))) for m in M3[1:]] if core.sum() > 500 else None
    save(f"granules_{position:03d}", {"voxels": int(core.sum()), "colour": colour})
    print(position, int(core.sum()), "granule voxels", colour, flush=True)


def make_settings() -> None:
    settings = with_fine_structure()
    colours = [load(f"granules_{position:03d}")["colour"] for position in settings["fields"]]
    colours = np.array([colour for colour in colours if colour], float)
    if len(colours) >= 3:  # otherwise vessels under granules are not looked for
        settings["levels"]["granule"] = [round(float(v), 3) for v in np.median(colours, axis=0)]
    out = {
        "sample": RUN["sample"],
        "rules": "version 5 (2026-12-24)",
        "calibration_fields": settings["fields"],
        "levels": settings["levels"],
        "thresholds": settings["thresholds"],
    }
    target = Path(RUN["settings_json"])
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("settings written", target, "granule colour", settings["levels"]["granule"], flush=True)


if __name__ == "__main__":
    match sys.argv[1:]:
        case ["levels"]:
            make_levels()
        case ["windows", position]:
            field_windows(int(position))
        case ["thresholds"]:
            make_thresholds()
        case ["fine", position]:
            field_fine(int(position))
        case ["granules", position]:
            field_granules(int(position))
        case ["settings"]:
            make_settings()
        case _:
            raise SystemExit(__doc__)
