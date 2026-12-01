"""Fiji wrapper contracts for XY-only fusion, output placement, and Z23."""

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
if [[ -n "${RENDER_LAYOUT_CAPTURE:-}" ]]; then
    cp "$INPUT_DIR/$LAYOUT_FILE" "$RENDER_LAYOUT_CAPTURE"
fi
""",
        encoding="utf-8",
    )
    executable.chmod(0o755)

    workdir = tmp_path / "sample" / "02_registration_test" / "Fiji" / "IF"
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
        "--stitching_workdir", "Fiji/IF", "--input_config", original.name,
        "--script_dir", FOV_DIR, "--fiji_dir", fiji_dir, "--save_format", "ome_tiff",
    ]
    return workdir, original, common, environment


@pytest.mark.parametrize("step", ["initial", "mosaic"])
@pytest.mark.parametrize(
    ("direct_output", "include_main"),
    [(False, False), (False, True), (True, True)],
    ids=["legacy-mip", "legacy-pair", "direct-pair"],
)
def test_fiji_wrappers_write_requested_plane_and_mip(fiji_job, step, direct_output, include_main):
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
    if direct_output:
        stage_args += ["--stitch_result_workdir", "Fiji/stitching_results/IF"]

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

    if direct_output:
        final = workdir.parent / "stitching_results" / "IF"
        assert not (workdir / "stitched_test").exists()
        assert not list((workdir / "raw-DAPI").glob("*.ome.tif"))
        assert all(path.is_file() for path in final.iterdir())
    else:
        final = workdir / "stitched_test"
    assert (final / f"sample_{stem}_2d_Fiji.ome.tif").read_text() == "mip\n"
    main = final / f"sample_{stem}_z023_2d_Fiji.ome.tif"
    if include_main:
        assert main.read_text() == "single slice\n"
    else:
        assert not main.exists()


@pytest.mark.parametrize(
    ("wrapper", "stage_args", "stem"),
    [
        ("15_fiji_stitch_initial.sh", ["--source_channel", "raw-DAPI", "--output_config", "registered.txt"],
         "stitched_raw-DAPI"),
        ("16_fiji_stitch_mosaic.sh", ["--channel_mode", "DAPI"], "stitched_fiji_DAPI"),
    ],
)
def test_fiji_wrappers_preserve_existing_direct_main(fiji_job, wrapper, stage_args, stem):
    workdir, _, common, environment = fiji_job
    final = workdir.parent / "stitching_results" / "IF"
    final.mkdir(parents=True)
    main = final / f"sample_{stem}_z023_2d_Fiji.ome.tif"
    main.write_text("existing result\n", encoding="utf-8")

    result = subprocess.run(
        ["bash", FOV_DIR / wrapper, *common, *stage_args, "--main_z", "23",
         "--stitch_result_workdir", "Fiji/stitching_results/IF"],
        env=environment, capture_output=True, text=True, timeout=20,
    )

    assert result.returncode != 0
    assert "STATUS: FAILED" in result.stdout
    assert main.read_text() == "existing result\n"
    assert list(final.iterdir()) == [main]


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


def test_fiji_initial_renders_from_registered_xy_without_rewriting_coordinates(fiji_job):
    workdir, original, common, environment = fiji_job
    registered = workdir / "registered.txt"
    registered.write_text(LAYOUT)
    capture = workdir / "render_layout.txt"
    environment["RENDER_LAYOUT_CAPTURE"] = str(capture)
    channel = workdir / "raw-DAPI"
    initial_copy = channel / "TileConfiguration.txt"
    initial_copy.write_text("prior initial layout\n")

    result = subprocess.run(
        [
            "bash", FOV_DIR / "15_fiji_stitch_initial.sh", *common,
            "--source_channel", "raw-DAPI", "--render_config", registered.name,
            "--main_z", "23", "--stitch_result_workdir", "Fiji/stitching_results/IF",
        ],
        env=environment, capture_output=True, text=True, timeout=20,
    )

    assert result.returncode == 0, result.stdout + result.stderr
    assert registered.read_text() == original.read_text() == LAYOUT
    assert initial_copy.read_text() == "prior initial layout\n"
    assert list(channel.iterdir()) == [initial_copy]
    assert capture.read_text() == XY_LAYOUT
    final = workdir.parent / "stitching_results" / "IF"
    assert {path.name for path in final.iterdir()} == {
        "sample_stitched_raw-DAPI_2d_Fiji.ome.tif",
        "sample_stitched_raw-DAPI_z023_2d_Fiji.ome.tif",
    }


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
