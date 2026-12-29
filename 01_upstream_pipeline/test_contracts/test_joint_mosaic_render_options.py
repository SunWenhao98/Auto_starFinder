"""Synthetic numeric contracts for the opt-in joint mosaic render modes."""

import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import tifffile


RUNNER = (
    Path(__file__).resolve().parents[1]
    / "02_FovIntegration"
    / "p32_ashlar_stitch_mosaic_joint.py"
)


def load_script(filename):
    spec = importlib.util.spec_from_file_location(Path(filename).stem, RUNNER.parent / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class JointMosaicRenderOptions(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory(prefix="0001_joint_mosaic_options_")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.tiles = self.root / "tiles"
        self.tiles.mkdir()
        self.config = self.root / "registered.txt"
        self.environment = {
            **os.environ,
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MPLCONFIGDIR": str(self.root / "matplotlib"),
        }

    def write_config(self, path, tiles):
        lines = ["dim = 3"]
        lines.extend(f"{name}; ; ({x}, {y}, 0)" for name, y, x in tiles)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def write_tile(self, name, pixels):
        tifffile.imwrite(self.tiles / name, pixels, photometric="minisblack")

    def render(self, name, *options, expect_success=True):
        result = subprocess.run(
            [
                sys.executable, "-B", str(RUNNER),
                "--input_dir", str(self.tiles),
                "--config_file", str(self.config),
                "--output_image_prefix", str(self.root / name),
                *map(str, options),
            ],
            env=self.environment, text=True, capture_output=True, timeout=120,
        )
        if expect_success:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)

    def test_sensor_profile_precedes_rotation_for_mip_slice_and_stack(self):
        height, width = 24, 40
        yy, xx = np.indices((height, width))
        volume = np.stack([120 + yy + xx + level for level in (0, 20, 30, 40)]).astype(np.uint8)
        profile = np.where(xx < width // 2, 0.5, 1.5).astype(np.float32)
        profile_path = self.root / "profile.tif"
        tifffile.imwrite(profile_path, profile)
        self.write_tile("Position001.tif", volume)
        self.write_config(self.config, [("Position001.tif", 0, 0)])
        self.render(
            "corrected", "--flat_field", profile_path, "--rotate90",
            "--slice_indices", "2", "--make_3d", "true",
        )

        corrected = np.clip(np.rint(volume / profile), 0, 255).astype(np.uint8)
        rotated = np.rot90(corrected, -1, axes=(-2, -1))
        np.testing.assert_array_equal(
            tifffile.imread(self.root / "corrected_2d.ome.tif"), rotated.max(axis=0),
        )
        np.testing.assert_array_equal(
            tifffile.imread(self.root / "corrected_z002_2d.ome.tif"), rotated[1],
        )
        np.testing.assert_array_equal(
            tifffile.imread(self.root / "corrected_3d.ome.tif"), rotated,
        )
        np.testing.assert_array_equal(
            tifffile.imread(self.root / "corrected_flatfield.tif"), profile,
        )

        tifffile.imwrite(self.root / "wrong_shape.tif", profile.T)
        self.render(
            "wrong", "--flat_field", self.root / "wrong_shape.tif", "--rotate90",
            expect_success=False,
        )
        self.assertFalse((self.root / "wrong_2d.ome.tif").exists())

    def test_slices_and_stack_use_the_slice_profile_while_the_mip_keeps_its_own(self):
        height, width = 24, 40
        yy, xx = np.indices((height, width))
        volume = np.stack([120 + yy + xx + level for level in (0, 20, 30, 40)]).astype(np.uint8)
        mip_profile = np.where(xx < width // 2, 0.5, 1.5).astype(np.float32)
        slice_profile = np.where(yy < height // 2, 0.75, 1.25).astype(np.float32)
        tifffile.imwrite(self.root / "mip_profile.tif", mip_profile)
        tifffile.imwrite(self.root / "slice_profile.tif", slice_profile)
        self.write_tile("Position001.tif", volume)
        self.write_config(self.config, [("Position001.tif", 0, 0)])
        self.render(
            "split", "--flat_field", self.root / "mip_profile.tif",
            "--slice_flat_field", self.root / "slice_profile.tif", "--rotate90",
            "--slice_indices", "2", "--make_3d", "true",
        )

        def corrected(profile, image=volume, rotate=True):
            image = np.clip(np.rint(np.divide(image, profile, dtype=np.float64)), 0, 255).astype(np.uint8)
            return np.rot90(image, -1, axes=(-2, -1)) if rotate else image

        expected = {
            "split_2d.ome.tif": corrected(mip_profile).max(axis=0),
            "split_z002_2d.ome.tif": corrected(slice_profile)[1],
            "split_3d.ome.tif": corrected(slice_profile),
            "split_flatfield.tif": mip_profile,
            "split_slice_flatfield.tif": slice_profile,
        }
        for name, pixels in expected.items():
            np.testing.assert_array_equal(tifffile.imread(self.root / name), pixels, err_msg=name)

        # none leaves the slices uncorrected; auto pools the FOVs' means over z, also without --flat_field.
        self.render(
            "plain", "--flat_field", self.root / "mip_profile.tif", "--slice_flat_field", "none",
            "--slice_indices", "2",
        )
        np.testing.assert_array_equal(tifffile.imread(self.root / "plain_z002_2d.ome.tif"), volume[1])
        self.assertFalse((self.root / "plain_slice_flatfield.tif").exists())
        self.render("auto", "--slice_flat_field", "auto", "--slice_indices", "2")
        mean_profile = load_script("p33_estimate_flat_field.py").estimate_flat_field(
            [self.tiles / "Position001.tif"], projection="mean",
        )
        np.testing.assert_array_equal(tifffile.imread(self.root / "auto_slice_flatfield.tif"), mean_profile)
        np.testing.assert_array_equal(
            tifffile.imread(self.root / "auto_z002_2d.ome.tif"),
            corrected(mean_profile, volume[1], rotate=False),
        )
        np.testing.assert_array_equal(tifffile.imread(self.root / "auto_2d.ome.tif"), volume.max(axis=0))
        self.assertFalse((self.root / "auto_flatfield.tif").exists())

    def test_flat_field_border_spares_the_tile_sides_without_a_neighbour(self):
        height, width, border = 96, 120, 8
        profile = np.full((height, width), 0.5, dtype=np.float32)
        profile[border:-border, border:-border] = 1
        tifffile.imwrite(self.root / "profile.tif", profile)
        for name in ("Position001.tif", "Position002.tif"):
            self.write_tile(name, np.stack([np.full((height, width), v, np.uint8) for v in (100, 80)]))
        for turn, tile_width, step in (((), width, 100), (("--rotate90",), height, 76)):
            with self.subTest(options=turn):
                self.write_config(self.config, [("Position001.tif", 0, 0), ("Position002.tif", 0, step)])
                options = (
                    "--flat_field", self.root / "profile.tif", "--slice_indices", "2",
                    "--make_3d", "true", *turn,
                )
                name = "turned" if turn else "plain"
                self.render(f"{name}_as_is", *options)
                self.render(f"{name}_border", *options, "--flat_field_border", border)
                level = 1 / profile.mean()
                for suffix, value in (("2d", 100), ("z002_2d", 80), ("3d", np.array([[[100]], [[80]]]))):
                    expected = np.rint(value / level)
                    as_is = tifffile.imread(self.root / f"{name}_as_is_{suffix}.ome.tif")
                    spared = tifffile.imread(self.root / f"{name}_border_{suffix}.ome.tif")
                    self.assertTrue((as_is[..., :border, :step] > 1.9 * expected).all())
                    # Only the sides the two tiles share keep the correction of the border.
                    outside = np.delete(spared, np.s_[step:tile_width], axis=-1)
                    np.testing.assert_array_equal(outside, np.broadcast_to(expected, outside.shape))
                    self.assertTrue((spared[..., step:tile_width] > expected).any())
                np.testing.assert_array_equal(
                    tifffile.imread(self.root / f"{name}_border_flatfield.tif"),
                    tifffile.imread(self.root / f"{name}_as_is_flatfield.tif"),
                )
        self.render("negative", "--flat_field_border", "-1", expect_success=False)

    def test_auto_uses_tiles_selected_by_configuration_and_channel(self):
        self.write_config(self.config, [("Position001_ch03.tif", 0, 0)])
        pixels = np.full((16, 18), 100, dtype=np.uint16)
        self.write_tile("Position001_ch01.tif", pixels)
        self.write_tile("Position002_ch01.tif", np.ones((24, 30), dtype=np.uint16))
        self.render(
            "auto", "--flat_field", "auto", "--channel_from", "ch03",
            "--channel_to", "ch01",
        )
        np.testing.assert_array_equal(tifffile.imread(self.root / "auto_2d.ome.tif"), pixels)
        np.testing.assert_array_equal(tifffile.imread(self.root / "auto_flatfield.tif"), 1.0)

    def test_reference_canvas_uses_reference_origin_and_crops_moving_extent(self):
        tile_size = (16, 18)
        self.write_config(self.config, [
            ("Position001.tif", 0, 0),
            ("Position002.tif", 24, 25),
        ])
        self.write_tile("Position001.tif", np.full(tile_size, 31, dtype=np.uint16))
        self.write_tile("Position002.tif", np.full(tile_size, 99, dtype=np.uint16))
        ref_config = self.root / "ref_registered.txt"
        self.write_config(ref_config, [("Position003.tif", 4, 6)])
        summary_path = self.root / "joint_summary.json"
        summary_path.write_text(json.dumps({
            "rotate90": False,
            "canvas_origin_yx": [0, 0],
            "canvas_shape_yx": [40, 43],
            "rounds": {
                "ref": {"tile_config": str(ref_config), "tile_size_yx": list(tile_size)},
                "IF": {"tile_transform": None},
            },
        }), encoding="utf-8")
        self.render("joint", "--tile_transform_json", summary_path)
        self.render("ref", "--tile_transform_json", summary_path, "--canvas_mode", "ref")
        joint = tifffile.imread(self.root / "joint_2d.ome.tif")
        ref = tifffile.imread(self.root / "ref_2d.ome.tif")
        canvas = json.loads((self.root / "ref_canvas.json").read_text(encoding="utf-8"))
        self.assertEqual(canvas["canvas_origin_yx"], [4, 6])
        self.assertEqual(canvas["canvas_shape_yx"], list(tile_size))
        self.assertEqual(ref.shape, tile_size)
        np.testing.assert_array_equal(ref, joint[4:20, 6:24])

    def test_round_canvas_keeps_moving_coverage_and_shared_coordinate_origin(self):
        tile_size = (16, 18)
        positions = [
            ("Position001.tif", 8.25, 6.75),
            ("Position002.tif", 32.50, 29.25),
        ]
        self.write_config(self.config, positions)
        for name, value in (("Position001.tif", 31), ("Position002.tif", 99)):
            volume = np.full((23, *tile_size), value, dtype=np.uint16)
            volume[22] = value - 10
            self.write_tile(name, volume)
        summary_path = self.root / "joint_summary.json"
        summary_path.write_text(json.dumps({
            "rotate90": False,
            "canvas_origin_yx": [0, 0],
            "canvas_shape_yx": [49, 48],
            "rounds": {
                "ref": {"tile_size_yx": list(tile_size)},
                "IF": {"tile_transform": None, "tile_size_yx": list(tile_size)},
            },
        }), encoding="utf-8")
        self.render(
            "round", "--tile_transform_json", summary_path, "--canvas_mode", "round",
            "--slice_indices", "23",
        )
        canvas = json.loads((self.root / "round_canvas.json").read_text(encoding="utf-8"))
        self.assertEqual(canvas["round_name"], "IF")
        self.assertEqual(canvas["canvas_origin_yx"], [8.25, 6.75])
        self.assertEqual(canvas["canvas_shape_yx"], [41, 41])
        for name, value in (("round_2d.ome.tif", 99), ("round_z023_2d.ome.tif", 89)):
            image = tifffile.imread(self.root / name)
            self.assertEqual(image.shape, (41, 41))
            self.assertEqual(image[30, 30], value)

    def test_rounding_changes_only_noninteger_overlap_values(self):
        self.write_config(self.config, [
            ("Position001.tif", 0, 0),
            ("Position002.tif", 0, 8),
        ])
        for name, value in (("Position001.tif", 11), ("Position002.tif", 12)):
            self.write_tile(name, np.full((16, 16), value, dtype=np.uint8))
        self.render("native")
        self.render("rounded", "--blend_rounding")
        native = tifffile.imread(self.root / "native_2d.ome.tif")
        rounded = tifffile.imread(self.root / "rounded_2d.ome.tif")
        difference = rounded.astype(int) - native.astype(int)
        np.testing.assert_array_equal(difference[:, :8], 0)
        np.testing.assert_array_equal(difference[:, 16:], 0)
        self.assertEqual(difference.min(), 0)
        self.assertEqual(difference.max(), 1)

    def test_zero_safe_blend_keeps_measured_zeros_outside_the_overlap(self):
        self.write_config(self.config, [
            ("Position001.tif", 0, 0),
            ("Position002.tif", 0, 8),
        ])
        yy, xx = np.indices((16, 16))
        for dtype, scale in ((np.uint8, 1), (np.uint16, 1000)):
            with self.subTest(dtype=np.dtype(dtype).name):
                sparse = np.where((yy + xx) % 2 == 0, 0, 60 * scale).astype(dtype)
                self.write_tile("Position001.tif", np.full((16, 16), 40 * scale, dtype=dtype))
                self.write_tile("Position002.tif", sparse)
                name = np.dtype(dtype).name
                self.render(f"native_{name}")
                self.render(f"safe_{name}", "--zero_safe_blend", "--blend_rounding")
                native = tifffile.imread(self.root / f"native_{name}_2d.ome.tif")
                safe = tifffile.imread(self.root / f"safe_{name}_2d.ome.tif")
                # Every pixel of the sparse tile touches a 0, so Ashlar keeps the empty canvas.
                self.assertEqual(native[:, 16:].max(), 0)
                self.assertEqual(safe.dtype, dtype)
                np.testing.assert_array_equal(safe[:, 16:], sparse[:, 8:])
                np.testing.assert_array_equal(safe[:, :8], 40 * scale)

    def test_zero_safe_blend_matches_ashlar_where_tiles_have_no_zeros(self):
        # Without zeros Ashlar's "0 = no data" rule never fires, so the covered-pixel record
        # must give its rounded blend exactly, sub-pixel shifts and the 4-tile corner included.
        positions = [
            ("Position001.tif", 0.0, 0.0),
            ("Position002.tif", 0.5, 11.25),
            ("Position003.tif", 11.75, 0.25),
            ("Position004.tif", 11.5, 11.5),
        ]
        self.write_config(self.config, positions)
        for dtype, scale in ((np.uint8, 1), (np.uint16, 250)):
            name = np.dtype(dtype).name
            with self.subTest(dtype=name):
                for index, (tile, _, _) in enumerate(positions):
                    self.write_tile(tile, np.full((16, 16), (60 + 50 * index) * scale, dtype=dtype))
                self.render(f"ashlar_{name}", "--blend_rounding")
                self.render(f"covered_{name}", "--zero_safe_blend")
                ashlar = tifffile.imread(self.root / f"ashlar_{name}_2d.ome.tif")
                covered = tifffile.imread(self.root / f"covered_{name}_2d.ome.tif")
                self.assertEqual(covered.dtype, dtype)
                np.testing.assert_array_equal(covered, ashlar)
                # The first overlap ramps between tiles 1 and 2 instead of taking either one.
                overlap = ashlar[2:10, 12:16]
                self.assertTrue(((overlap > 60 * scale) & (overlap < 110 * scale)).any())

    def test_zero_safe_blend_fills_the_rotated_tile_border(self):
        self.write_config(self.config, [("Position001.tif", 0, 0)])
        self.write_tile("Position001.tif", np.full((24, 24), 100, dtype=np.uint8))
        angle = np.radians(2.0)
        summary_path = self.root / "joint_summary.json"
        summary_path.write_text(json.dumps({
            "rotate90": False,
            "canvas_origin_yx": [0, 0],
            "canvas_shape_yx": [24, 24],
            "rounds": {"IF": {"tile_transform": {"complex_a": [np.cos(angle), np.sin(angle)]}}},
        }), encoding="utf-8")
        self.render("zero_border", "--tile_transform_json", summary_path)
        self.render("filled_border", "--tile_transform_json", summary_path, "--zero_safe_blend")
        zero_border = tifffile.imread(self.root / "zero_border_2d.ome.tif")
        self.assertEqual(set(np.unique(zero_border)), {0, 100})
        np.testing.assert_array_equal(tifffile.imread(self.root / "filled_border_2d.ome.tif"), 100)

    def test_resampling_and_dtype_conversion_round_to_the_nearest_value(self):
        joint = load_script("p31_ashlar_stitch_joint.py")
        mosaic = load_script("p32_ashlar_stitch_mosaic_joint.py")
        a = 1.0001 * np.exp(1j * np.radians(2.0))
        pixels = (np.indices((24, 24)).sum(axis=0) * 5 + 3).astype(np.uint8)
        exact = joint.resample_tile(pixels.astype(np.float32), a)
        self.assertTrue((np.floor(exact) != np.rint(exact)).any())
        np.testing.assert_array_equal(joint.resample_tile(pixels, a), np.rint(exact))
        self.assertTrue((exact == 0).any())
        self.assertGreater(joint.resample_tile(pixels, a, fill="nearest").min(), 0)
        np.testing.assert_array_equal(
            mosaic.convert_dtype(np.array([128, 129, 385, 386], dtype=np.uint16), "uint8"),
            [0, 1, 1, 2],
        )


if __name__ == "__main__":
    unittest.main()
