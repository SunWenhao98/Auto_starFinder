"""Profile estimation from actual grayscale TIFF and manifest inputs."""

import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import tifffile


RUNNER = Path(__file__).resolve().parents[1] / "02_FovIntegration" / "p33_estimate_flat_field.py"


class FlatFieldEstimatorContracts(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.manifest = self.work / "sources.csv"
        self.output = self.work / "profiles"
        self.command = [
            sys.executable, str(RUNNER),
            "--input_manifest", str(self.manifest),
            "--output_dir", str(self.output),
            "--sigma", "0",
        ]

    def write_manifest(self, rows, *extra_columns):
        with self.manifest.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(("round", "channel", "source_tiff", *extra_columns))
            writer.writerows(rows)

    def test_fov_mips_are_pooled_by_round_and_channel(self):
        y, x = np.indices((5, 7), dtype=np.uint16)
        if_first = 10 + 2 * x + y
        if_second = 30 + x + 3 * y
        seqe = 40 + 4 * x + y
        sources = {
            "first.tif": np.stack([if_first - 3, if_first, if_first - 1]),
            "second.tif": np.stack([if_second - 1, if_second - 3, if_second, if_second - 4]),
            "seqe.tif": seqe,
        }
        for name, image in sources.items():
            tifffile.imwrite(self.work / name, image, photometric="minisblack")
        self.write_manifest([
            ("IF", "DAPI", "first.tif"),
            ("IF", "DAPI", "second.tif"),
            ("seqE", "DAPI", self.work / "seqe.tif"),
        ])

        result = subprocess.run(self.command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.output / "profiles.csv").open(encoding="utf-8", newline="") as handle:
            profiles = {(row["round"], row["channel"]): Path(row["profile_tif"]) for row in csv.DictReader(handle)}
        self.assertEqual(set(profiles), {("IF", "DAPI"), ("seqE", "DAPI")})
        for role, expected in [("IF", if_first + if_second), ("seqE", seqe)]:
            path = profiles[(role, "DAPI")]
            self.assertEqual(path, self.output / role / "DAPI.tif")
            data = tifffile.imread(path)
            self.assertEqual(data.dtype, np.float32)
            np.testing.assert_allclose(data, expected / expected.mean(), rtol=1e-7)

        retry = subprocess.run(self.command, capture_output=True, text=True)
        self.assertNotEqual(retry.returncode, 0)
        np.testing.assert_array_equal(tifffile.imread(profiles[("seqE", "DAPI")]), data)

    def test_slice_profiles_pool_fov_means_over_z_beside_the_mip_profiles(self):
        y, x = np.indices((5, 7), dtype=np.uint16)
        sources = {
            "first.tif": np.stack([10 + x, 40 + 2 * x + y, 12 + y]),
            "second.tif": np.stack([30 + 3 * y, 20 + x, 25 + x + y, 31 + 0 * x]),
            "seqe.tif": 40 + 4 * x + y,
        }
        for name, image in sources.items():
            tifffile.imwrite(self.work / name, image, photometric="minisblack")
        self.write_manifest([
            ("IF", "DAPI", "first.tif"),
            ("IF", "DAPI", "second.tif"),
            ("seqE", "DAPI", "seqe.tif"),
        ])

        default = subprocess.run(self.command, capture_output=True, text=True)
        self.assertEqual(default.returncode, 0, default.stderr)
        with (self.output / "profiles.csv").open(encoding="utf-8", newline="") as handle:
            self.assertEqual(csv.DictReader(handle).fieldnames, ["round", "channel", "profile_tif"])
        self.assertFalse((self.output / "mean_projection").exists())

        output = self.work / "with slice profiles"
        command = [*self.command, "--slice_projection", "mean"]
        command[command.index("--output_dir") + 1] = str(output)
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        with (output / "profiles.csv").open(encoding="utf-8", newline="") as handle:
            rows = {(row["round"], row["channel"]): row for row in csv.DictReader(handle)}
        self.assertEqual(set(rows), {("IF", "DAPI"), ("seqE", "DAPI")})
        means = {
            "IF": (sources["first.tif"].mean(axis=0) + sources["second.tif"].mean(axis=0)) / 2,
            "seqE": sources["seqe.tif"],
        }
        for role, expected in means.items():
            row = rows[(role, "DAPI")]
            self.assertEqual(Path(row["slice_profile_tif"]), output / "mean_projection" / role / "DAPI.tif")
            data = tifffile.imread(row["slice_profile_tif"])
            self.assertEqual(data.dtype, np.float32)
            np.testing.assert_allclose(data, expected / expected.mean(), rtol=1e-6)
            np.testing.assert_array_equal(
                tifffile.imread(row["profile_tif"]), tifffile.imread(self.output / role / "DAPI.tif"),
            )

    def test_slice_planes_limit_the_mean_over_z(self):
        y, x = np.indices((5, 7), dtype=np.uint16)
        stack = np.stack([90 + 9 * y, 40 + 2 * x + y, 30 + x, 95 - 5 * x])
        tifffile.imwrite(self.work / "fov.tif", stack, photometric="minisblack")
        self.write_manifest([("IF", "DAPI", "fov.tif")])

        planes = [*self.command, "--slice_projection", "mean", "--slice_planes"]
        result = subprocess.run([*planes, "2-3"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        for path, expected in (
            (self.output / "IF" / "DAPI.tif", stack.max(axis=0)),
            (self.output / "mean_projection" / "IF" / "DAPI.tif", stack[1:3].mean(axis=0)),
        ):
            np.testing.assert_allclose(tifffile.imread(path), expected / expected.mean(), rtol=1e-6)

        refused = {
            "beyond the stack": [*planes, "2-5"],
            "zero-based": [*planes, "0-3"],
            "without the mean": [*self.command, "--slice_planes", "2-3"],
        }
        for name, command in refused.items():
            with self.subTest(name):
                output = self.work / name
                command[command.index("--output_dir") + 1] = str(output)
                self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)
                self.assertFalse((output / "profiles.csv").exists())

    def write_section(self):
        """5 x 5 tiles of one section in the stitching layout; return a surrounded tile's gain."""
        size, step, frame, grid = 768, 700, 100, 5
        rng = np.random.default_rng(3)
        y, x = np.indices((size, size))
        lamp = (0.9 + 0.2 * x / size) * (1.05 - 0.4 * (y / size - 0.5) ** 2)
        # The neighbours' exposures bleach a frame into the tile; sides without one lack it.
        sides = (x < frame, x >= size - frame, y < frame, y >= size - frame)
        raw, links, tables = (self.work / name for name in ("raw", "links", "tables"))
        for folder in (raw, links, tables):
            folder.mkdir()
        rows, coordinates = [], []
        for index in range(grid * grid):
            row, column = divmod(index, grid)
            covered = (column > 0, column < grid - 1, row > 0, row < grid - 1)
            bleached = np.any([side for side, near in zip(sides, covered) if near], axis=0)
            tissue = rng.uniform(800, 2400) * lamp * np.where(bleached, 0.8, 1)
            tissue *= rng.normal(1, 0.05, (size, size))
            if index in (6, 7):  # a very bright and a moderately bright vessel
                tissue[300:380, 420:500] *= {6: 12, 7: 2}[index]
            # The section ends inside the last column and the last row.
            glass = (column == grid - 1) & (x > 420) | (row == grid - 1) & (y > 520)
            plane = np.where(glass, 5, tissue)
            stack = np.stack([0.5 * plane, plane]).round().astype(np.uint16)
            name = f"Position{index + 1:03d}.tif"
            tifffile.imwrite(raw / f"plate01_{name}", stack, photometric="minisblack")
            (links / name).symlink_to(raw / f"plate01_{name}")
            rows.append(("IF", "DAPI", f"links/{name}", "tables/joint_summary.json"))
            coordinates.append(("IF", name, 40 + row * step, column * step - 7.25))
        with (tables / "IF_coordinates.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(("round", "filename", "global_y", "global_x"))
            writer.writerows(coordinates)
        (tables / "joint_summary.json").write_text(json.dumps({
            "rotate90": False,
            "rounds": {"IF": {
                "coordinates": str(tables / "IF_coordinates.csv"), "tile_size_yx": [size, size],
            }},
        }), encoding="utf-8")
        gain = lamp * np.where(np.any(sides, axis=0), 0.8, 1)
        steps = [abs(axis - edge) < 14 for axis in (x, y) for edge in (frame, size - frame)]
        return rows, gain / gain.mean(), ~np.any(steps, axis=0)

    def test_tissue_pooling_recovers_the_gain_from_a_section_with_empty_glass(self):
        rows, gain, away_from_steps = self.write_section()
        self.write_manifest(rows, "joint_summary")
        command = self.command[:self.command.index("--sigma")]

        def error(path):
            profile = tifffile.imread(path)
            self.assertEqual((profile.dtype, profile.shape), (np.float32, gain.shape))
            return np.abs(profile / gain - 1)[away_from_steps].max()

        result = subprocess.run(
            [*command, "--pooling", "tissue", "--slice_projection", "mean"], capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.output / "profiles.csv").open(encoding="utf-8", newline="") as handle:
            (row,) = csv.DictReader(handle)
        self.assertEqual(
            list(row), ["round", "channel", "profile_tif", "slice_profile_tif", "border_pixels"],
        )
        self.assertEqual(row["border_pixels"], "254")
        self.assertLess(error(row["profile_tif"]), 0.02)
        self.assertLess(error(row["slice_profile_tif"]), 0.02)

        # The same tiles averaged as they are: the empty glass and the smoothing enter the profile.
        command[command.index("--output_dir") + 1] = str(self.work / "all")
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.work / "all" / "profiles.csv").open(encoding="utf-8", newline="") as handle:
            (row,) = csv.DictReader(handle)
        self.assertNotIn("border_pixels", row)
        self.assertGreater(error(row["profile_tif"]), 0.1)

    def test_tissue_pooling_leaves_channels_with_too_little_tissue_as_they_were(self):
        rows, _, _ = self.write_section()
        sparse = [("IF", "647-CD31", *row[2:]) for row in rows[:2]]
        self.write_manifest([*rows, *sparse], "joint_summary")
        profiles = {}
        for pooling in ("tissue", "all"):
            command = [*self.command[:self.command.index("--sigma")], "--pooling", pooling]
            command[command.index("--output_dir") + 1] = str(self.work / pooling)
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual("WARNING: IF/647-CD31 falls back" in result.stdout, pooling == "tissue")
            with (self.work / pooling / "profiles.csv").open(encoding="utf-8", newline="") as handle:
                profiles[pooling] = {row["channel"]: row for row in csv.DictReader(handle)}
        self.assertEqual(
            {channel: row["border_pixels"] for channel, row in profiles["tissue"].items()},
            {"DAPI": "254", "647-CD31": ""},
        )
        same = {
            channel: np.array_equal(*(tifffile.imread(profiles[p][channel]["profile_tif"]) for p in profiles))
            for channel in ("DAPI", "647-CD31")
        }
        self.assertEqual(same, {"DAPI": False, "647-CD31": True})

    def test_tissue_pooling_needs_the_tile_layout(self):
        rows, _, _ = self.write_section()
        refused = {
            "joint_summary": ([row[:3] for row in rows], ()),
            "is not among the IF tiles": (
                [(*rows[0][:2], "raw/plate01_Position001.tif", rows[0][3])], ("joint_summary",),
            ),
        }
        for message, (listed, columns) in refused.items():
            with self.subTest(message):
                self.write_manifest(listed, *columns)
                command = [*self.command, "--pooling", "tissue"]
                command[command.index("--output_dir") + 1] = str(self.work / message)
                result = subprocess.run(command, capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse((self.work / message / "profiles.csv").exists())

    def test_rgb_source_cannot_be_pooled_as_a_z_stack(self):
        tifffile.imwrite(self.work / "rgb.tif", np.ones((5, 7, 3), dtype=np.uint8), photometric="rgb")
        self.write_manifest([("IF", "DAPI", "rgb.tif")])

        result = subprocess.run(self.command, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse((self.output / "profiles.csv").exists())


if __name__ == "__main__":
    unittest.main()
