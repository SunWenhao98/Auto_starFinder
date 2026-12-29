#!/usr/bin/env python
"""IF background removal of one sample, after the joint stitching (steps 31, 33 and 32).

    settings   per-sample settings; taken from if_background/settings/<sample>.json, measured in the sample's own fields if
               there is no such file
    fields     every stitched field, together with a margin of its neighbours: each voxel keeps its raw value or becomes 0
    mosaic     the fields put together on the canvas of step 32: max projection and one slice per marker

The raw images are copied once into the memory of the node; the fields then run side by side from there. Finished parts are
skipped, so a stopped run can simply be started again.
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile

from p33_estimate_flat_field import load_flat_field

HERE = Path(__file__).resolve().parent / "if_background"
MARKERS = ("561-CA9", "488-CD144", "647-CD31")
SIDE = 2048
MEMORY = Path("/dev/shm")
START = time.time()


def say(*words: object) -> None:
    print(f"{time.time() - START:7.0f}s", *words, flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--work_dir", type=Path, required=True, help="stitching folder of the sample")
    parser.add_argument("--output_dir", type=Path, required=True)
    parser.add_argument("--channel_dir_prefix", default="IF/raw-")
    parser.add_argument("--input_config", default="TileConfiguration.registered.IF.AshlarJoint.txt")
    parser.add_argument("--tile_transform_json", required=True)
    parser.add_argument("--stitch_result_dirname", default="stitching_results")
    parser.add_argument("--mosaic_prefix", required=True, help="output prefix of step 32")
    parser.add_argument(
        "--flat_field_manifest", type=Path, help="flat field list given to step 32 (profiles.csv of 33)"
    )
    parser.add_argument("--output_prefix", required=True)
    parser.add_argument("--canvas_mode", choices=("joint", "ref", "round"), default="joint", help="canvas of step 32")
    parser.add_argument("--slice_index", type=int, default=23, help="z slice to stitch, counted from 1")
    parser.add_argument("--margin_px", type=int, default=512, help="margin taken from the neighbouring fields")
    parser.add_argument("--pixel_size_um", type=float, default=0.142)
    parser.add_argument("--settings_json", type=Path, help="read-only settings for this sample")
    parser.add_argument("--recalibrate", action="store_true", help="ignore input settings and calibrate in a new output folder")
    parser.add_argument(
        "--positions", type=int, nargs="+", help="only these fields, no mosaics (to look at a sample first)"
    )
    return parser.parse_args()


# ---- the node
def node() -> tuple[int, float]:
    """CPUs and memory (GB) of this job."""
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 1))
    if "SLURM_MEM_PER_CPU" in os.environ:
        return cpus, cpus * int(os.environ["SLURM_MEM_PER_CPU"]) / 1000
    if "SLURM_MEM_PER_NODE" in os.environ:
        return cpus, int(os.environ["SLURM_MEM_PER_NODE"]) / 1000
    return cpus, 0.8 * os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1e9


def field_memory(slices: int, margin: int) -> float:
    """Peak memory (GB) of one field, measured: 48 GB for 45 slices and a margin of 512 px, 22 GB without margin."""
    return 2 + 110e-9 * slices * (SIDE + 2 * margin) ** 2


def worker(script: str, *words: object, log: Path, env: dict[str, str]) -> bool:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8") as handle:
        command = [sys.executable, "-u", str(HERE / script), *map(str, words)]
        return subprocess.run(command, env=env, stdout=handle, stderr=subprocess.STDOUT).returncode == 0


def side_by_side(name: str, jobs: Sequence, at_once: int, run: Callable[[object, int], bool], cpus: int) -> list:
    """Run the jobs, at_once at a time, and give back those that failed."""
    threads = max(4, round(1.4 * cpus / at_once))  # the steps inside a field do not keep all threads busy
    say(f"{name}: {len(jobs)} to do, {at_once} at once, {threads} threads each")
    failed = []
    with ThreadPoolExecutor(at_once) as pool:
        started = {pool.submit(run, job, threads): job for job in jobs}
        for count, future in enumerate(as_completed(started), start=1):
            good = future.result()
            failed += [] if good else [started[future]]
            say(f"{name} {started[future]}", "ok" if good else "FAILED", f"{count}/{len(jobs)}")
    return failed


def flat_field_borders(manifest: Path | None, mosaic_prefix: Path) -> dict[str, int]:
    """border_pixels of every channel in the flat field list of step 32: width of the dark border, 0 = none."""
    borders = dict.fromkeys(("DAPI", *MARKERS), 0)
    if manifest is None:
        return borders
    with manifest.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle) if row["round"] == "IF" and row["channel"] in borders]
    if sorted(row["channel"] for row in rows) != sorted(borders):
        raise ValueError(f"Expected one IF flat-field assignment for each of {list(borders)} in {manifest}")
    for row in rows:
        channel = row["channel"]
        for key, suffix in (("profile_tif", "flatfield"), ("slice_profile_tif", "slice_flatfield")):
            used = load_flat_field(f"{mosaic_prefix}_{channel}_{suffix}.tif")
            profile = load_flat_field(manifest.parent / row[key].strip())
            if profile.shape != used.shape or not np.allclose(profile, used, rtol=1e-4):
                raise ValueError(f"Step 32 used another {key} for {channel} than the one in {manifest}")
        borders[channel] = int(row.get("border_pixels") or 0)
    return borders


def if_canvas(mode: str, summary: Path, prefix: Path) -> dict:
    """Joint uses step 31 bounds. Step 32 records separate bounds for ref and round."""
    if mode == "joint":
        data = json.loads(summary.read_text(encoding="utf-8"))
    else:
        canvases = []
        for marker in MARKERS:
            path = Path(f"{prefix}_{marker}_canvas.json")
            channel = json.loads(path.read_text(encoding="utf-8"))
            if channel["canvas_mode"] != mode or channel["round_name"] != "IF":
                raise ValueError(f"Expected IF {mode} canvas: {path}")
            canvases.append(channel)
        data = canvases[0]
        for key in ("canvas_origin_yx", "canvas_shape_yx", "rotate90"):
            if any(channel[key] != data[key] for channel in canvases[1:]):
                raise ValueError(f"IF markers use different {key} in step 32")
    if data["rotate90"]:
        raise ValueError("IF background removal requires unrotated input")
    return {key: data[key] for key in ("canvas_origin_yx", "canvas_shape_yx")}


# ---- the stages
def copy_raw(files: Sequence[tuple[Path, str]], target: Path) -> str:
    """Raw stacks into the memory of the node, 4 files at a time; returns the new prefix."""

    def one(item: tuple[Path, str]) -> int:
        source, channel = item
        copy = target / f"raw-{channel}" / source.name
        copy.parent.mkdir(parents=True, exist_ok=True)
        with source.open("rb", buffering=0) as a, copy.open("wb") as b:
            shutil.copyfileobj(a, b, 16 << 20)
        if copy.stat().st_size != source.stat().st_size:
            raise OSError(f"copy is incomplete: {source}")
        return copy.stat().st_size

    begin = time.time()
    with ThreadPoolExecutor(4) as pool:
        size = sum(pool.map(one, files)) / 1e9
    say(f"raw images in memory: {size:.0f} GB in {time.time() - begin:.0f} s")
    return f"{target}/raw-"


def make_settings(run: dict, slices: int, env: dict[str, str], cpus: int, room: float) -> None:
    output = Path(run["output_dir"])
    parts, logs = output / "settings_work", output / "logs"
    at_once = max(1, min(int(room / field_memory(slices, 0)), cpus // 5))

    def step(part: str) -> None:
        if not worker(
            "calibrate.py", part, log=logs / f"settings_{part}.log", env=env | {"IFBG_PROCESSES": str(max(1, cpus // 4))}
        ):
            raise RuntimeError(f"settings, part {part} failed, see {logs / f'settings_{part}.log'}")

    def per_field(part: str) -> None:
        def one(position: object, threads: int) -> bool:
            log = logs / f"settings_{part}_{position:03d}.log"
            return worker("calibrate.py", part, position, log=log, env=env | {"IFBG_THREADS": str(threads)})

        fields = json.loads((parts / "levels.json").read_text(encoding="utf-8"))["fields"]
        failed = side_by_side(f"settings, {part}", fields, at_once, one, cpus)
        if failed:
            raise RuntimeError(f"settings, part {part} failed for fields {failed}, see {logs}")

    step("levels")
    per_field("windows")
    step("thresholds")
    per_field("fine")
    per_field("granules")
    step("settings")
    say("settings measured:", run["settings_json"])


def make_fields(run: dict, positions: Sequence[int], slices: int, env: dict[str, str], cpus: int, room: float) -> None:
    output = Path(run["output_dir"])
    done = lambda p: (output / "fields" / f"Position{p:03d}" / "done").exists()  # noqa: E731

    def one(position: object, threads: int) -> bool:
        more = {"IFBG_THREADS": str(threads), "IFBG_MARGIN_PX": str(run["margin_px"])}
        log = output / "logs" / f"Position{position:03d}.log"
        return worker("field.py", position, log=log, env=env | more) and done(position)

    todo = [p for p in positions if not done(p)]
    at_once = max(1, min(int(room / field_memory(slices, run["margin_px"])), len(todo), 12))
    failed = side_by_side("field", todo, at_once, one, cpus)
    if failed:  # once more with more room
        failed = side_by_side("field, second try", failed, max(1, at_once // 2), one, cpus)
    if failed:
        raise RuntimeError(f"fields without result: {failed}, see {output / 'logs'}")


def make_mosaics(run: dict, env: dict[str, str], cpus: int) -> None:
    output = Path(run["output_dir"])

    def one(job: object, threads: int) -> bool:
        return worker("mosaic.py", *job, log=output / "logs" / f"mosaic_{'_'.join(job)}.log", env=env)

    jobs = []
    for marker in MARKERS:
        for projection, suffix in (("mip", ""), ("z", f"_z{run['slice_index']:03d}")):
            name = f"{run['output_prefix']}_{marker}_nobg{suffix}_2d"
            image = output / f"{name}.ome.tif"
            summary = output / f"{name}.json"
            if not os.path.lexists(image) and not os.path.lexists(summary):
                jobs.append((marker, projection))
            elif not (image.is_file() and image.stat().st_size and summary.is_file() and summary.stat().st_size):
                raise FileExistsError(f"Incomplete mosaic pair for {name}; preserve it and choose a new output folder")
    if not jobs:
        say("mosaics already complete")
        return
    failed = side_by_side("mosaic", jobs, len(jobs), one, cpus)
    if failed:
        raise RuntimeError(f"mosaics without result: {failed}, see {output / 'logs'}")


def read_settings(path: Path, sample: str) -> dict:
    settings = json.loads(path.read_text(encoding="utf-8"))
    if settings["sample"] != sample:
        raise ValueError(f"Settings in {path} belong to {settings['sample']}, expected {sample}")
    return settings


def main() -> None:
    args = parse_args()
    work, output = args.work_dir.resolve(), args.output_dir.resolve()
    results = work / args.stitch_result_dirname
    own = HERE / "settings" / f"{args.sample}.json"
    measure = args.recalibrate or (args.settings_json is None and not own.exists())
    settings = output / f"{args.sample}_settings.json" if measure else (args.settings_json or own).resolve()
    run = {
        "sample": args.sample,
        "raw_prefix": f"{work}/{args.channel_dir_prefix}",
        "tile_config": str(work / args.input_config),
        "tile_transform_json": str(work / args.tile_transform_json),
        "mosaic_prefix": str(results / args.mosaic_prefix),
        "canvas_mode": args.canvas_mode,
        "canvas": if_canvas(args.canvas_mode, work / args.tile_transform_json, results / args.mosaic_prefix),
        "flat_field_border_px": flat_field_borders(args.flat_field_manifest, results / args.mosaic_prefix),
        "output_dir": str(output),
        "output_prefix": args.output_prefix,
        "slice_index": args.slice_index,
        "margin_px": args.margin_px,
        "pixel_size_um": args.pixel_size_um,
        "settings_json": str(settings),
    }
    if not measure:
        run["settings"] = read_settings(settings, args.sample)

    output.mkdir(parents=True, exist_ok=True)
    run_file = output / "run.json"
    resume = run_file.exists()
    if not resume and any(output.iterdir()):
        raise FileExistsError(f"Nonempty output folder without run.json: {output}")
    # A partial run and a full run must never write the same fields concurrently.
    with run_file.open("r+" if resume else "x+", encoding="utf-8") as record:
        fcntl.flock(record, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if resume:
            previous = json.load(record)
            if measure and "settings" in previous:
                run["settings"] = read_settings(settings, args.sample)
            if previous != run:
                raise ValueError(f"{output} holds other options or settings; choose a new output folder")
        else:
            json.dump(run, record, indent=1)
            record.flush()
        process_sample(args, run, record)


def process_sample(args: argparse.Namespace, run: dict, record) -> None:
    output = Path(run["output_dir"])
    settings = Path(run["settings_json"])
    run_file = output / "run.json"
    env = {**os.environ, "IFBG_RUN_FILE": str(run_file)}
    env |= {name: "1" for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")}

    os.environ["IFBG_RUN_FILE"] = str(run_file)
    sys.path.insert(0, str(HERE))
    from source import CHANNELS, raw_file, tiles

    places = tiles(args.sample)  # only fields that have a place in the section, row by row
    positions = sorted(places, key=lambda p: (round(places[p][1] / 1500), places[p][0]))
    files = [(Path(raw_file(c, p, run["raw_prefix"])), c) for p in positions for c in CHANNELS]
    ends = (
        "_2d.ome.tif",
        f"_z{args.slice_index:03d}_2d.ome.tif",
        "_flatfield.tif",
        "_slice_flatfield.tif",
    )
    needed = [Path(f"{run['mosaic_prefix']}_{marker}{end}") for marker in MARKERS for end in ends]
    needed += [Path(f"{run['mosaic_prefix']}_DAPI_slice_flatfield.tif"), *(path for path, _ in files)]
    missing = [str(path) for path in needed if not path.exists()]
    if missing or not positions:
        raise FileNotFoundError(
            f"{len(positions)} stitched fields; {len(missing)} inputs of steps 31-33 missing: {missing[:5]}"
        )
    with tifffile.TiffFile(files[0][0]) as tif:
        slices = max(tif.series[0].shape[0], 1) if len(tif.series[0].shape) > 2 else 1
    if args.positions:
        unknown = set(args.positions).difference(places)
        if unknown:
            raise ValueError(f"Requested positions absent from the IF layout: {sorted(unknown)}")
    chosen = [p for p in positions if p in args.positions] if args.positions else positions
    todo = [p for p in chosen if not (output / "fields" / f"Position{p:03d}" / "done").exists()]
    cpus, memory = node()
    say(
        args.sample,
        "on",
        os.uname().nodename,
        f"{cpus} CPUs, {memory:.0f} GB;",
        len(positions),
        "fields,",
        len(todo),
        "to do; flat field border",
        run["flat_field_border_px"],
    )

    def stop(*_: object) -> None:
        raise SystemExit(143)

    signal.signal(signal.SIGTERM, stop)
    if todo or "settings" not in run:
        raw = sum(path.stat().st_size for path, _ in files) / 1e9
        room = memory - 5
        copy = None
        try:
            if not args.positions:
                enough = 2 * field_memory(slices, args.margin_px)
                if room - raw >= enough and MEMORY.is_dir() and shutil.disk_usage(MEMORY).free / 1e9 > raw + 5:
                    copy = TemporaryDirectory(dir=MEMORY, prefix="if_background_")
                    env["IFBG_RAW_PREFIX"] = copy_raw(files, Path(copy.name))
                    room -= raw
                else:
                    say(f"no room for the raw images ({raw:.0f} GB) in memory, they are read from the shared disk")
            if "settings" not in run:
                if not settings.exists():
                    make_settings(run, slices, env, cpus, room)
                run["settings"] = read_settings(settings, args.sample)
                record.seek(0)
                json.dump(run, record, indent=1)
                record.truncate()
                record.flush()
            make_fields(run, chosen, slices, env, cpus, room)
        finally:
            if copy is not None:
                copy.cleanup()
    if not args.positions:
        make_mosaics(run, env, cpus)
    say("finished:", output)


if __name__ == "__main__":
    main()
