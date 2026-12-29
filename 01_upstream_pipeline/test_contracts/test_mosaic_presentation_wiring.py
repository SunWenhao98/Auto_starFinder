"""Submission wiring for mosaic registration, flat-field estimation, and display."""

import configparser
from pathlib import Path
import shlex
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    ("wrapper", "removed_option"),
    [
        ("15_fiji_stitch_initial.sh", "--render_config"),
        ("22_ashlar_stitch_initial.sh", "--render_coordinates"),
    ],
)
def test_initial_stitch_rejects_removed_coordinate_reuse_option(wrapper, removed_option):
    result = subprocess.run(
        ["bash", str(ROOT / "02_FovIntegration" / wrapper), removed_option, "old", "--help"],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0


def test_generated_joint_mosaic_waits_for_flat_field_estimation(tmp_path):
    config = configparser.ConfigParser()
    config.read(ROOT / "batch_config.upstream.ini")
    for section in config.sections():
        config.remove_section(section)
    defaults = config["DEFAULT"]
    for key in defaults:
        if key.startswith("run_"):
            defaults[key] = "false"
    defaults["samples"] = '{"sample": 1}'
    defaults["fovIntegration"] = str(ROOT / "02_FovIntegration")
    defaults["stitch_log"] = str(tmp_path / "stitch logs")
    manifest = tmp_path / "flat field inputs.csv"
    profiles = tmp_path / "flat field profiles"
    config["JOB_JOINT_MOSAIC"] = {
        "project_name": "sample",
        "job_suffix": "joint",
        "regDir_suffix": "_joint",
        "run_estimate_flat_field": "true",
        "flat_field_input_manifest": str(manifest),
        "flat_field_output_dir": str(profiles),
        "flat_field_pooling": "tissue",
        "flat_field_sigma": "4",
        "flat_field_slice_projection": "mean",
        "flat_field_slice_planes": "21-25",
        "run_ashlar_joint_mosaic": "true",
        "ashlar_joint_mosaic_flat_field_manifest": str(profiles / "profiles.csv"),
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
        check=True,
        capture_output=True,
        text=True,
    )
    subprocess.run(["bash", "-n", str(generated)], check=True)
    script = generated.read_text()
    assert script.index("33_estimate_flat_field.sh") < script.index("32_ashlar_stitch_mosaic_joint.sh")
    assert "logs033_flat_field" in script
    estimator = script.split("FLAT_FIELD_OUTPUT=$(submit_when_ready ", 1)[1]
    mosaic = script.split("ASHLAR_JOINT_MOSAIC_OUTPUT=$(submit_when_ready ", 1)[1]
    estimator_argv = shlex.split(estimator.split(")\n", 1)[0].replace("\\\n", ""))
    mosaic_argv = shlex.split(mosaic.split(")\n", 1)[0].replace("\\\n", ""))
    assert estimator_argv[estimator_argv.index("--input_manifest") + 1] == str(manifest)
    assert estimator_argv[estimator_argv.index("--output_dir") + 1] == str(profiles)
    assert estimator_argv[estimator_argv.index("--pooling") + 1] == "tissue"
    assert estimator_argv[estimator_argv.index("--sigma") + 1] == "4"
    assert estimator_argv[estimator_argv.index("--slice_projection") + 1] == "mean"
    assert estimator_argv[estimator_argv.index("--slice_planes") + 1] == "21-25"
    assert mosaic_argv[4] == "${FLAT_FIELD_JOB_ID}"
    assert mosaic_argv[mosaic_argv.index("--flat_field_manifest") + 1] == str(profiles / "profiles.csv")


@pytest.mark.parametrize(
    ("external_configs", "legacy_wrapper"),
    [(False, False), (True, False), (False, True)],
    ids=["relative", "absolute", "legacy"],
)
def test_generated_display_depends_on_requested_route_b_application(
    tmp_path, external_configs, legacy_wrapper
):
    config_dir = tmp_path / "formal configs"
    channel_manifest = str(config_dir / "extra planes.json") if external_configs else "IF/extra planes.json"
    input_manifest = str(config_dir / "aligned planes.json") if external_configs else "aligned planes.json"
    display_profile = str(config_dir / "display profile.json") if external_configs else "display profile.json"
    config = configparser.ConfigParser()
    config.read(ROOT / "batch_config.upstream.ini")
    for section in config.sections():
        config.remove_section(section)
    defaults = config["DEFAULT"]
    for key in defaults:
        if key.startswith("run_"):
            defaults[key] = "false"
    defaults["samples"] = '{"sample": 1}'
    defaults["fovIntegration"] = str(ROOT / "02_FovIntegration")
    defaults["stitch_log"] = str(tmp_path / "stitch logs")
    if legacy_wrapper:
        defaults["script_mosaic_display"] = "%(fovIntegration)s/33_prepare_mosaic_display.sh"
    config["JOB_REVIEW"] = {
        "project_name": "sample",
        "job_suffix": "review",
        "regDir_suffix": "_review",
        "run_apply_mosaic_transform": "true",
        "transform_apply_channel_manifest": channel_manifest,
        "run_mosaic_display": "true",
        "mosaic_display_input_manifest": input_manifest,
        "mosaic_display_profile": display_profile,
        "mosaic_display_subtract_background": "true",
        "mosaic_display_apply_display_mapping": "false",
    }
    ini = tmp_path / "config.ini"
    with ini.open("x") as handle:
        config.write(handle)
    generated = tmp_path / "submit.sh"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "generator_upstream_pipeline.py"),
            "--config", str(ini),
            "--output", str(generated),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    subprocess.run(["bash", "-n", str(generated)], check=True)
    script = generated.read_text()
    step = "33" if legacy_wrapper else "35"
    assert script.index("29_apply_mosaic_transform.sh") < script.index(f"{step}_prepare_mosaic_display.sh")
    assert f"logs0{step}_mosaic_display" in script
    apply = script.split("TRANSFORM_APPLY_OUTPUT=$(submit_when_ready ", 1)[1]
    display = script.split("MOSAIC_DISPLAY_OUTPUT=$(submit_when_ready ", 1)[1]
    apply_argv = shlex.split(apply.split(")\n", 1)[0].replace("\\\n", ""))
    display_argv = shlex.split(display.split(")\n", 1)[0].replace("\\\n", ""))
    assert display_argv[4] == "${TRANSFORM_APPLY_JOB_ID}"
    assert apply_argv[apply_argv.index("--channel_manifest") + 1] == channel_manifest
    assert display_argv[display_argv.index("--input_manifest") + 1] == input_manifest
    assert display_argv[display_argv.index("--display_profile") + 1] == display_profile
    assert display_argv[display_argv.index("--subtract_background") + 1] == "true"
    assert display_argv[display_argv.index("--apply_display_mapping") + 1] == "false"


def test_generated_if_and_seqe_mip_reviews_keep_round_jobs_separate(tmp_path):
    config = configparser.ConfigParser()
    config.read(ROOT / "batch_config.upstream.ini")
    for section in config.sections():
        config.remove_section(section)
    defaults = config["DEFAULT"]
    for key in defaults:
        if key.startswith("run_"):
            defaults[key] = "false"
    defaults["samples"] = '{"sample": 1}'
    defaults["fovIntegration"] = str(ROOT / "02_FovIntegration")
    defaults["stitch_log"] = str(tmp_path / "stitch logs")
    for round_name in ("IF", "seqE"):
        config[f"JOB_REVIEW_{round_name}"] = {
            "project_name": "sample",
            "job_suffix": f"review_{round_name}",
            "regDir_suffix": "_review",
            "run_apply_mosaic_transform": "true",
            "transform_apply_channel_manifest": f"{round_name}/channels.json",
            "transform_apply_output_label": f"{round_name}_to_ref",
            "run_mosaic_display": "true",
            "mosaic_display_stitching_workdir": "B_Ashlar",
            "mosaic_display_input_manifest": f"{round_name}/display_mip_inputs.json",
            "mosaic_display_profile": f"{round_name}/display_profile.json",
            "mosaic_display_output_dirname": f"{round_name}/display_review",
        }
    ini = tmp_path / "round_reviews.ini"
    with ini.open("x") as handle:
        config.write(handle)
    generated = tmp_path / "submit_round_reviews.sh"
    subprocess.run(
        [
            sys.executable, str(ROOT / "generator_upstream_pipeline.py"),
            "--config", str(ini), "--output", str(generated),
        ],
        check=True, capture_output=True, text=True,
    )
    subprocess.run(["bash", "-n", str(generated)], check=True)
    script = generated.read_text()
    applications = script.split("TRANSFORM_APPLY_OUTPUT=$(submit_when_ready ")[1:]
    assert len(applications) == 2
    for round_name, application in zip(("IF", "seqE"), applications):
        apply_argv = shlex.split(application.split(")\n", 1)[0].replace("\\\n", ""))
        displays = application.split("MOSAIC_DISPLAY_OUTPUT=$(submit_when_ready ")
        assert len(displays) == 2
        display_argv = shlex.split(displays[1].split(")\n", 1)[0].replace("\\\n", ""))
        assert display_argv[4] == "${TRANSFORM_APPLY_JOB_ID}"
        assert apply_argv[apply_argv.index("--channel_manifest") + 1] == f"{round_name}/channels.json"
        assert display_argv[display_argv.index("--stitching_workdir") + 1] == "B_Ashlar"
        assert display_argv[display_argv.index("--input_manifest") + 1] == f"{round_name}/display_mip_inputs.json"
        assert display_argv[display_argv.index("--display_profile") + 1] == f"{round_name}/display_profile.json"
        assert display_argv[display_argv.index("--output_dirname") + 1] == f"{round_name}/display_review"
