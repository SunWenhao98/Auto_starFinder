"""Submission wiring and settings files of step 36, IF background removal."""

import configparser
import json
from pathlib import Path
import shlex
import subprocess
import sys

import numpy as np
import pytest
import tifffile


ROOT = Path(__file__).resolve().parents[1]
STEP = ROOT / "02_FovIntegration"
MARKERS = ("561-CA9", "488-CD144", "647-CD31")


def generate(tmp_path, **job):
    config = configparser.ConfigParser()
    config.read(ROOT / "batch_config.upstream.ini", encoding="utf-8")
    for section in config.sections():
        config.remove_section(section)
    defaults = config["DEFAULT"]
    for key in defaults:
        if key.startswith("run_"):
            defaults[key] = "false"
    defaults["samples"] = '{"GBM025": 1}'
    defaults["fovIntegration"] = str(STEP)
    defaults["stitch_log"] = str(tmp_path / "stitch logs")
    config["JOB_IF"] = {
        "project_name": "GBM025",
        "job_suffix": "if",
        "regDir_suffix": "001_GBM025",
        "run_ashlar_joint_mosaic": "true",
        "run_if_background": "true",
        **job,
    }
    ini, generated = tmp_path / "config.ini", tmp_path / "submit.sh"
    with ini.open("x", encoding="utf-8") as handle:
        config.write(handle)
    command = [
        sys.executable,
        str(ROOT / "generator_upstream_pipeline.py"),
        "--config",
        str(ini),
        "--output",
        str(generated),
    ]
    subprocess.run(command, check=True, capture_output=True, text=True)
    subprocess.run(["bash", "-n", str(generated)], check=True)
    script = generated.read_text(encoding="utf-8")
    call = script.split("IF_BACKGROUND_OUTPUT=$(submit_when_ready ", 1)[1].split(")\n", 1)[0]
    return script, shlex.split(call.replace("\\\n", ""))


def test_step_follows_the_joint_mosaic_and_reads_its_outputs(tmp_path):
    script, argv = generate(
        tmp_path, ashlar_joint_mosaic_output_prefix="joint_round001",
        ashlar_joint_mosaic_stitching_workdir="25_joint_stitch_Ashlar", ashlar_joint_mosaic_canvas_mode="round",
    )
    assert argv[4] == "${ASHLAR_JOINT_MOSAIC_JOB_ID}"
    assert "logs036_if_background" in script
    value = lambda flag: argv[argv.index(flag) + 1]  # noqa: E731
    assert value("--mosaic_prefix") == "joint_round001"
    assert value("--stitching_workdir") == "25_joint_stitch_Ashlar"
    assert value("--canvas_mode") == "round"
    assert value("--output_prefix") == "GBM025"
    assert value("--output_root") == ""
    assert value("--slice_index") == "23"
    assert "--positions" not in argv and "--settings_json" not in argv


def test_optional_settings_reach_the_wrapper(tmp_path):
    _, argv = generate(tmp_path, if_background_positions="6 33", if_background_output_root="/a folder")
    assert argv[argv.index("--positions") + 1] == "6 33"
    assert argv[argv.index("--output_root") + 1] == "/a folder"


def test_flat_field_list_of_step_32_reaches_the_wrapper(tmp_path):
    _, argv = generate(tmp_path, ashlar_joint_mosaic_flat_field_manifest="/a folder/profiles.csv")
    assert argv[argv.index("--flat_field_manifest") + 1] == "/a folder/profiles.csv"


def test_fields_get_the_flat_field_of_step_32(tmp_path, monkeypatch):
    """Also on tile sides without a neighbour, for which step 33 gives border_pixels."""
    monkeypatch.syspath_prepend(str(STEP))
    monkeypatch.syspath_prepend(str(STEP / "if_background"))
    import p32_ashlar_stitch_mosaic_joint as p32
    import p36_if_background as p36

    side, border, marker = 2048, 254, MARKERS[0]
    y, x = np.ogrid[:side, :side]
    edge = np.minimum(np.minimum(y, side - 1 - y), np.minimum(x, side - 1 - x))
    profile = (1 + y / 9000 + x / 7000 - 0.1 * (edge < border)).astype(np.float32)
    tifffile.imwrite(tmp_path / "estimated.tif", profile)
    manifest = tmp_path / "profiles.csv"
    header = "round,channel,profile_tif,slice_profile_tif,border_pixels\n"
    rows = []
    for channel in ("DAPI", *MARKERS):
        for suffix in ("flatfield", "slice_flatfield"):
            (tmp_path / f"joint_{channel}_{suffix}.tif").symlink_to("estimated.tif")
        rows.append(f"IF,{channel},estimated.tif,estimated.tif,{border if channel == marker else ''}\n")
    manifest.write_text(header + "".join(rows), encoding="utf-8")
    places = {1: (0, 0), 4: (1846, 3), 5: (-2, 1846)}
    config = tmp_path / "tiles.txt"
    lines = [f"Position{p:03d}.tif; ; ({x}.0, {y}.0)" for p, (x, y) in places.items()]
    config.write_text("dim = 2\n" + "\n".join(lines) + "\n", encoding="utf-8")
    tifffile.imwrite(tmp_path / "Position001.tif", np.zeros((side, side), np.uint8))

    borders = p36.flat_field_borders(manifest, tmp_path / "joint")
    assert borders == {"DAPI": 0, marker: border, MARKERS[1]: 0, MARKERS[2]: 0}
    run = {
        "raw_prefix": "",
        "tile_config": str(config),
        "mosaic_prefix": str(tmp_path / "joint"),
        "flat_field_border_px": borders,
    }
    (tmp_path / "run.json").write_text(json.dumps(run), encoding="utf-8")
    monkeypatch.setenv("IFBG_RUN_FILE", str(tmp_path / "run.json"))
    monkeypatch.delitem(sys.modules, "source", raising=False)
    import source

    reader = p32.TiffDirectReader(
        str(tmp_path), str(config), flat_field=profile / profile.mean(), flat_field_border=border
    )
    for position, expected in zip(places, reader.tile_flat_fields):
        np.testing.assert_allclose(source.flat("", marker, position), expected, rtol=1e-5)
    assert not np.allclose(source.flat("", marker, 4), source.flat("", marker, 5))

    for invalid in (rows[:-1], rows + rows[:1]):
        manifest.write_text(header + "".join(invalid), encoding="utf-8")
        with pytest.raises(ValueError):
            p36.flat_field_borders(manifest, tmp_path / "joint")

    tifffile.imwrite(tmp_path / "other.tif", np.ones((side, side), np.float32))
    for columns in ("estimated.tif,other.tif", "other.tif,estimated.tif"):
        manifest.write_text(header + "".join(rows).replace("estimated.tif,estimated.tif", columns, 1))
        with pytest.raises(ValueError):
            p36.flat_field_borders(manifest, tmp_path / "joint")


def test_wrapper_accepts_every_generated_option(tmp_path):
    usage = subprocess.run(
        ["bash", str(STEP / "36_if_background.sh"), "--help"], capture_output=True, text=True, check=True
    )
    _, argv = generate(
        tmp_path,
        if_background_positions="6",
        if_background_recalibrate="true",
        if_background_settings_json="x",
        if_background_flat_field_manifest="x",
    )
    start = next(i for i, word in enumerate(argv) if word.endswith("36_if_background.sh"))
    for flag in (word for word in argv[start + 1 :] if word.startswith("--")):
        assert flag in usage.stdout


@pytest.mark.parametrize(
    "path", sorted((STEP / "if_background" / "settings").glob("*.json")), ids=lambda path: path.stem
)
def test_settings_files_are_complete(path):
    settings = json.loads(path.read_text(encoding="utf-8"))
    assert settings["sample"] == path.stem
    levels = settings["levels"]
    for channel in ("DAPI", *MARKERS):
        assert levels["gpp_" + channel] > 0
        assert len(levels["haze_z_" + channel]) > 1 and min(levels["haze_z_" + channel]) > 0
    assert len(levels["fine"]) == 3 and levels["dapi_nuc"] > levels["dapi_haze"] > 0 and levels["k0"] > 0
    for marker in MARKERS:
        lines = settings["thresholds"][marker]
        assert 1 < lines["t_lo"] < lines["t_hi"]
        assert (
            marker == MARKERS[0] or min(lines["l_lo"], lines["l_hi"]) > 1
        )  # from different windows, either may be larger
