"""Fiji wrapper contracts for XY-only fusion and optional Z23 output."""

import configparser
import os
from pathlib import Path
import shlex
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]
FOV_DIR = ROOT / "02_FovIntegration"
LAYOUT = (
    "# Layout written from real coordinates\n"
    "dim = 3\n"
    "Position001.tif; ; ( +12.3400, -0.2e+02, -5.5 )\n"
    "Position002.tif; ; (-13, +2.750,  9)\n"
)
XY_LAYOUT = LAYOUT.replace("-5.5", "0").replace("  9)", "  0)")


@pytest.fixture
def fiji_job(tmp_path):
    fiji_dir = tmp_path / "Fiji.app"
    fiji_dir.mkdir()
    executable = fiji_dir / "ImageJ-linux64"
    executable.write_text(
        """#!/bin/bash
set -euo pipefail
stem="$OUTPUT_DIRECTORY/$OUTPUT_NAME"
printf 'mip\\n' > "${stem}_2d_Fiji.ome.tif"
if [[ -n "${MAIN_Z:-}" && -z "${OMIT_MAIN:-}" ]]; then
    printf -v z 'z%03d' "$MAIN_Z"
    printf 'single slice\\n' > "${stem}_${z}_2d_Fiji.ome.tif"
fi
if [[ "$STITCH_PATTERN" == "Positions_from_file" ]]; then
    cp "$INPUT_DIR/$LAYOUT_FILE" "$INPUT_DIR/${LAYOUT_FILE%.txt}.registered.txt"
fi
""",
        encoding="utf-8",
    )
    executable.chmod(0o755)

    workdir = tmp_path / "sample" / "02_registration_test" / "Fiji"
    (workdir / "raw-DAPI").mkdir(parents=True)
    original = workdir / "original.txt"
    original.write_text(LAYOUT, encoding="utf-8")
    environment = {"PATH": os.environ["PATH"]}
    for key in (
        "JOB_ID", "JOB_NAME", "JOB_USER", "SUBMIT_HOST", "SUBMIT_DIR", "NODELIST",
        "JOB_NUM_NODES", "JOB_PARTITION", "CPUS_PER_TASK", "JOB_CPUS_PER_NODE",
    ):
        environment[f"SLURM_{key}"] = "test"
    environment["SLURMD_NODENAME"] = "test"

    common = [
        "--project_root", tmp_path, "--project_name", "sample", "--reg_dir_suffix", "_test",
        "--stitching_workdir", "Fiji", "--input_config", original.name,
        "--script_dir", FOV_DIR, "--fiji_dir", fiji_dir, "--save_format", "ome_tiff",
    ]
    return workdir, original, common, environment


@pytest.mark.parametrize("step", ["initial", "mosaic"])
@pytest.mark.parametrize("include_main", [False, True])
def test_fiji_wrappers_copy_requested_plane_and_mip(fiji_job, step, include_main):
    workdir, original, common, environment = fiji_job
    if step == "initial":
        wrapper = FOV_DIR / "15_fiji_stitch_initial.sh"
        stage_args = ["--source_channel", "raw-DAPI", "--output_config", "registered.txt"]
        layout_name = "TileConfiguration.txt"
        stem = "stitched_raw-DAPI"
    else:
        wrapper = FOV_DIR / "16_fiji_stitch_mosaic.sh"
        stage_args = ["--channel_mode", "DAPI"]
        if include_main:
            stage_args += ["--mosaic_xy_only", "true"]
        layout_name = "TileConfiguration.mosaic.txt"
        stem = "stitched_fiji_DAPI"
    if include_main:
        stage_args += ["--main_z", "23"]

    result = subprocess.run(
        ["bash", wrapper, *common, *stage_args],
        env=environment, capture_output=True, text=True, timeout=20,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert original.read_text() == LAYOUT
    expected_layout = XY_LAYOUT if step == "mosaic" and include_main else LAYOUT
    assert (workdir / "raw-DAPI" / layout_name).read_text() == expected_layout
    if step == "initial":
        assert (workdir / "registered.txt").read_text() == LAYOUT

    final = workdir / "stitched_test"
    assert (final / f"sample_{stem}_2d_Fiji.ome.tif").read_text() == "mip\n"
    main = final / f"sample_{stem}_z023_2d_Fiji.ome.tif"
    if include_main:
        assert main.read_text() == "single slice\n"
    else:
        assert not main.exists()


def test_requested_fiji_main_must_be_present(fiji_job):
    workdir, _, common, environment = fiji_job
    environment["OMIT_MAIN"] = "true"
    result = subprocess.run(
        [
            "bash", FOV_DIR / "16_fiji_stitch_mosaic.sh", *common,
            "--channel_mode", "DAPI", "--main_z", "23",
        ],
        env=environment, capture_output=True, text=True, timeout=20,
    )
    assert result.returncode != 0
    assert "STATUS: FAILED" in result.stdout
    assert (workdir / "raw-DAPI" / "stitched_fiji_DAPI_2d_Fiji.ome.tif").is_file()
    assert not (workdir / "stitched_test").exists()


def test_generated_fiji_commands_enable_xy_only_for_selected_mosaic(tmp_path):
    config = configparser.ConfigParser()
    config.read(ROOT / "batch_config.upstream.ini")
    for name in config.sections():
        config.remove_section(name)
    defaults = config["DEFAULT"]
    for key in defaults:
        if key.startswith("run_"):
            defaults[key] = "false"
    defaults["samples"] = '{"sample": 1}'
    defaults["fovIntegration"] = str(FOV_DIR)
    defaults["stitch_log"] = str(tmp_path / "stitch logs")
    config["JOB_FIJI_XY"] = {
        "project_name": "sample",
        "job_suffix": "fiji_xy",
        "regDir_suffix": "_fiji_xy",
        "run_fiji_stitch_initial": "true",
        "run_fiji_stitch_mosaic": "true",
        "fiji_stitch_initial_main_z": "23",
        "fiji_stitch_mosaic_main_z": "23",
        "fiji_stitch_mosaic_xy_only": "true",
    }
    config["JOB_FIJI_LEGACY"] = {
        "project_name": "sample",
        "job_suffix": "fiji_legacy",
        "regDir_suffix": "_fiji_legacy",
        "run_fiji_stitch_mosaic": "true",
    }
    ini = tmp_path / "config.ini"
    with ini.open("x") as handle:
        config.write(handle)
    generated = tmp_path / "submit.sh"
    subprocess.run(
        [
            sys.executable, str(ROOT / "generator_upstream_pipeline.py"),
            "--config", str(ini), "--output", str(generated),
        ],
        check=True, capture_output=True, text=True, timeout=20,
    )
    subprocess.run(["bash", "-n", generated], check=True)
    script = generated.read_text()
    commands = [
        shlex.split(tail.split(")\n", 1)[0].replace("\\\n", ""))
        for tail in script.split("OUTPUT=$(submit_when_ready ")[1:]
    ]
    initial, = [args for args in commands if str(FOV_DIR / "15_fiji_stitch_initial.sh") in args]
    mosaics = {
        args[args.index("--reg_dir_suffix") + 1]: args for args in commands
        if str(FOV_DIR / "16_fiji_stitch_mosaic.sh") in args
    }
    assert initial[initial.index("--main_z") + 1] == "23"
    assert "--mosaic_xy_only" not in initial
    xy = mosaics["_fiji_xy"]
    assert xy[xy.index("--main_z") + 1] == "23"
    assert xy[xy.index("--mosaic_xy_only") + 1] == "true"
    assert "--main_z" not in mosaics["_fiji_legacy"]
    assert "--mosaic_xy_only" not in mosaics["_fiji_legacy"]
