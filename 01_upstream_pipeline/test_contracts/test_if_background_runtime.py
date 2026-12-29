"""Synthetic 32 -> 36 checks with real TIFF I/O and preselected voxel masks."""

import json
from pathlib import Path
import sys

import numpy as np
import pytest
import tifffile


STEP = Path(__file__).resolve().parents[1] / "02_FovIntegration"
MARKER = "561-CA9"


@pytest.fixture
def if_run(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(STEP))
    monkeypatch.syspath_prepend(str(STEP / "if_background"))
    monkeypatch.setattr(sys, "path", list(sys.path))
    monkeypatch.setenv("IFBG_RUN_FILE", "")
    monkeypatch.delenv("IFBG_RAW_PREFIX", raising=False)
    monkeypatch.delitem(sys.modules, "source", raising=False)
    import p36_if_background as p36

    monkeypatch.setattr(p36.signal, "signal", lambda *args: None)
    monkeypatch.setattr(p36, "MEMORY", tmp_path / "no_shared_memory")
    monkeypatch.setattr(p36, "SIDE", 16)
    results = tmp_path / "stitching_results"
    results.mkdir()
    output = tmp_path / "results"
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("dim = 3\nPosition100.tif; ; (20, 10, 0)\nPosition1000.tif; ; (36, 10, 0)\n")
    (tmp_path / "ref.txt").write_text("dim = 3\nPosition100.tif; ; (19, 9, 0)\nPosition1000.tif; ; (36, 10, 0)\n")
    summary = {
        "rounds": {
            "IF": {"tile_transform": None, "tile_size_yx": [16, 16]},
            "ref": {"tile_config": str(tmp_path / "ref.txt"), "tile_size_yx": [16, 16]},
        },
        "canvas_origin_yx": [8, 18], "canvas_shape_yx": [18, 34], "rotate90": False,
    }
    (tmp_path / "summary.json").write_text(json.dumps(summary))
    for channel in ("DAPI", *p36.MARKERS):
        raw = tmp_path / "IF" / f"raw-{channel}"
        raw.mkdir(parents=True)
        for n, level in [(100, 11), (1000, 73)]:
            tifffile.imwrite(raw / f"Position{n}.tif", np.full((3, 16, 16), level, np.uint8), photometric="minisblack")
        for suffix in ("flatfield", "slice_flatfield"):
            tifffile.imwrite(results / f"joint_{channel}_{suffix}.tif", np.ones((16, 16), np.float32))
        for suffix in ("", "_z002"):
            tifffile.imwrite(results / f"joint_{channel}{suffix}_2d.ome.tif", np.ones((18, 34), np.uint8))
    calls = []

    def worker(script, *args, log, env):
        if script == "field.py":
            position, = args
            calls.append(position)
            folder = output / "fields" / f"Position{position:03d}"
            folder.mkdir(parents=True, exist_ok=True)
            kept = np.full((16, 16), position == 1000)
            np.savez(folder / "clean.npz", **{
                f"{prefix}|{MARKER}": pixels
                for kind in ("mip", "z")
                for prefix, pixels in [(kind, kept.astype(np.uint8) * 73), ("k" + kind, np.packbits(kept))]
            })
            (folder / "done").touch()
        elif script == "mosaic.py":
            calls.append(args)
            channel, projection = args
            suffix = "" if projection == "mip" else "_z002"
            prefix = output / f"test_{channel}_nobg{suffix}_2d"
            Path(f"{prefix}.ome.tif").write_bytes(b"image")
            Path(f"{prefix}.json").write_text("{}")
        else:
            raise AssertionError(script)
        return True

    monkeypatch.setattr(p36, "worker", worker)

    def run(*options):
        monkeypatch.delitem(sys.modules, "source", raising=False)
        monkeypatch.setattr(sys, "argv", [
            "p36", "--sample", "GBM011", "--work_dir", str(tmp_path), "--output_dir", str(output),
            "--input_config", tiles.name, "--tile_transform_json", "summary.json", "--mosaic_prefix", "joint",
            "--slice_index", "2", "--output_prefix", "test", *map(str, options),
        ])
        p36.main()

    return p36, run, calls, output


def test_reject_unplaced_position_before_processing_any_fields(if_run):
    _, run, calls, _ = if_run
    with pytest.raises(ValueError):
        run("--positions", "100", "999")
    assert not calls


@pytest.mark.parametrize("mode,offset", [("joint", 2), ("ref", 1), ("round", 0)])
def test_mosaics_use_step32_canvas_and_complete_position(if_run, tmp_path, monkeypatch, mode, offset):
    import p32_ashlar_stitch_mosaic_joint as p32

    p36, run, calls, output = if_run
    results = tmp_path / "stitching_results"
    # Generate real step 32 outputs including the mode-dependent canvas files.
    for channel in p36.MARKERS:
        prefix = results / f"joint_{channel}"
        for suffix in ("_2d.ome.tif", "_z002_2d.ome.tif"):
            Path(f"{prefix}{suffix}").unlink()
        monkeypatch.setattr(sys, "argv", [
            "p32", "--input_dir", str(tmp_path / "IF" / f"raw-{channel}"),
            "--config_file", str(tmp_path / "tiles.txt"), "--output_image_prefix", str(prefix),
            "--round_name", "IF", "--canvas_mode", mode, "--zero_safe_blend",
            "--tile_transform_json", str(tmp_path / "summary.json"), "--slice_indices", "2",
        ])
        p32.main()
    run("--positions", "100", "1000", "--canvas_mode", mode)
    assert sorted(calls) == [100, 1000]
    monkeypatch.delitem(sys.modules, "mosaic", raising=False)
    import mosaic
    monkeypatch.setattr(mosaic, "SIDE", 16)
    for projection, suffix in [("mip", ""), ("z", "_z002")]:
        monkeypatch.setattr(sys, "argv", ["mosaic", MARKER, projection])
        mosaic.main()
        actual = tifffile.imread(output / f"test_{MARKER}_nobg{suffix}_2d.ome.tif")
        expected = np.zeros((16 + offset, 32 + offset), np.uint8)
        expected[offset:, 16 + offset:] = 73
        np.testing.assert_array_equal(actual, expected)


def test_settings_are_read_only_and_bound_to_sample_and_content(if_run, tmp_path):
    _, run, calls, _ = if_run
    external = tmp_path / "external.json"
    with pytest.raises(FileNotFoundError):
        run("--settings_json", external, "--positions", "100")
    assert not external.exists()
    external.write_text(json.dumps({"sample": "GBM002"}))
    with pytest.raises(ValueError):
        run("--settings_json", external, "--positions", "100")
    assert not calls
    external.write_text(json.dumps({"sample": "GBM011", "thresholds": {"x": 1}}))
    run("--settings_json", external, "--positions", "100")
    external.write_text(json.dumps({"sample": "GBM011", "thresholds": {"x": 2}}))
    with pytest.raises(ValueError):
        run("--settings_json", external)
    assert calls == [100]


def test_recalibration_then_resume_without_overwriting_settings_or_mosaics(if_run, tmp_path, monkeypatch):
    p36, run, calls, output = if_run
    external = tmp_path / "external.json"
    original = json.dumps({"sample": "GBM011", "levels": {"k0": 0.2}})
    external.write_text(original)
    calibrated = []

    def measure(options, *args):
        path = Path(options["settings_json"])
        calibrated.append(path)
        path.write_text(json.dumps({"sample": "GBM011", "levels": {"k0": 0.3}}))

    monkeypatch.setattr(p36, "make_settings", measure)
    options = ("--settings_json", external, "--recalibrate")
    run(*options, "--positions", "100")
    assert len(calibrated) == 1 and calibrated[0].parent == output
    assert external.read_text() == original
    assert calls == [100]
    run(*options)
    assert len(calibrated) == 1
    assert calls[:2] == [100, 1000]
    assert len(calls) == 8
    calls.clear()
    run(*options)
    assert not calls
    # A lost summary must not lead to replacement of the surviving image.
    prefix = output / f"test_{MARKER}_nobg_2d"
    Path(f"{prefix}.json").unlink()
    with pytest.raises(FileExistsError):
        run(*options)
    assert not calls
    assert Path(f"{prefix}.ome.tif").read_bytes() == b"image"


def test_reject_unrelated_nonempty_directory(if_run):
    _, run, calls, output = if_run
    output.mkdir()
    (output / "foreign").touch()
    with pytest.raises(FileExistsError):
        run("--positions", "100")
    assert not calls
    assert list(output.iterdir()) == [output / "foreign"]
