"""Small TIFF contracts for the independent mosaic display step."""

import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

import numpy as np
from PIL import Image
from scipy.ndimage import white_tophat
import tifffile


RUNNER = (
    Path(__file__).resolve().parents[1]
    / "02_FovIntegration"
    / "p35_prepare_mosaic_display.py"
)


def test_archived_python_entry_supports_runpy():
    archived_runner = RUNNER.with_name("p33_prepare_mosaic_display.py")
    prepare_display = runpy.run_path(str(archived_runner))["prepare_display"]
    assert callable(prepare_display)


class MosaicDisplayContracts(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        yy, xx = np.indices((519, 1031))
        self.ref = (2000 + yy * 3 + xx * 2).astype(np.uint16)
        self.ref[505:514, 508:519] += 1400
        self.ref[-1, -1] = 16000
        self.if_dapi = np.full(self.ref.shape, 113, dtype=np.uint8)
        self.if_dapi[511, 513] = 172
        with tifffile.TiffWriter(self.root / "ref.ome.tif", ome=True, bigtiff=True) as tif:
            tif.write(
                self.ref,
                tile=(256, 256),
                subifds=1,
                photometric="minisblack",
                compression="deflate",
            )
            tif.write(self.ref[::2, ::2], tile=(128, 128), subfiletype=1)
        tifffile.imwrite(self.root / "if_dapi.tif", self.if_dapi, tile=(256, 256))
        self.manifest = self.root / "inputs.json"
        self.manifest.write_text(
            json.dumps(
                {
                    "pixel_size_um": 0.142,
                    "planes": {
                        "mip": {"ref_DAPI": "ref.ome.tif", "IF_DAPI": "if_dapi.tif"},
                        "z020": {"IF_DAPI": "if_dapi.tif", "ref_DAPI": "ref.ome.tif"},
                    },
                }
            )
        )
        self.profile = self.root / "profile.json"
        self.profile.write_text(
            json.dumps(
                {
                    "channels": {
                        "ref_DAPI": {
                            "background_radius_px": 7,
                            "color": [0, 114, 178],
                            "limits": [100, 4000],
                        },
                        "IF_DAPI": {"color": [230, 159, 0], "limits": [12, 220]},
                    },
                    "planes": {
                        "z020": {
                            "channels": {"ref_DAPI": {"background_radius_px": 0}},
                            "overlays": {"reference": ["ref_DAPI"]},
                        }
                    },
                    "overlays": {"DAPI": ["ref_DAPI", "IF_DAPI"]},
                }
            )
        )

    def run_display(self, output, *flags):
        return subprocess.run(
            [
                sys.executable,
                "-B",
                str(RUNNER),
                "--input_manifest",
                str(self.manifest),
                "--display_profile",
                str(self.profile),
                "--output_dir",
                str(output),
                *flags,
            ],
            cwd=self.root,
            env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
            capture_output=True,
            text=True,
            timeout=45,
        )

    def test_background_and_mapping_are_independent(self):
        expected_background_subtraction = white_tophat(self.ref, size=(15, 15))
        for background, mapping in ((False, False), (False, True), (True, False), (True, True)):
            with self.subTest(background=background, mapping=mapping):
                flags = []
                if background:
                    flags.append("--subtract_background")
                if mapping:
                    flags.append("--apply_display_mapping")
                output = self.root / f"out_{background}_{mapping}"
                result = self.run_display(output, *flags)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                with tifffile.TiffFile(output / "mip.ome.tif") as tif:
                    self.assertTrue(tif.is_ome and tif.is_bigtiff)
                    series = tif.series[0]
                    self.assertEqual(series.axes, "CYX")
                    self.assertEqual(series.dtype, np.dtype("uint16"))
                    self.assertGreaterEqual(len(series.levels), 3)
                    self.assertTrue(all(level.pages[0].is_tiled for level in series.levels))
                    self.assertEqual(series.levels[1].shape, (2, 260, 516))
                    self.assertEqual(series.levels[2].shape, (2, 130, 258))
                    pixels = series.asarray()
                    expected = expected_background_subtraction if background else self.ref
                    np.testing.assert_array_equal(pixels[0], expected)
                    np.testing.assert_array_equal(pixels[1], self.if_dapi)
                    first_level = series.levels[1].asarray()
                    np.testing.assert_array_equal(first_level[:, -1, -1], pixels[:, -1, -1])
                    xml = ElementTree.fromstring(tif.ome_metadata)
                    ome_pixels = xml.find(".//{*}Pixels")
                    self.assertEqual(float(ome_pixels.attrib["PhysicalSizeX"]), 0.142)
                    self.assertEqual(
                        [channel.attrib["Name"] for channel in ome_pixels.findall("{*}Channel")],
                        ["ref_DAPI", "IF_DAPI"],
                    )
                np.testing.assert_array_equal(
                    tifffile.imread(output / "z020.ome.tif"),
                    np.stack((self.if_dapi, self.ref)),
                )
                presets = json.loads((output / "display_presets.json").read_text())
                overlay = presets["planes"]["mip"]["overlays"]["DAPI"]
                self.assertEqual(overlay["selections"], [{"c": 0, "z": 0, "t": 0}, {"c": 1, "z": 0, "t": 0}])
                self.assertEqual(overlay["channelsVisible"], [True, True])
                self.assertEqual(overlay["contrastLimits"][0], [100, 4000] if mapping else [0, 65535])
                self.assertEqual(overlay["colors"][0], [0, 114, 178] if mapping else [255, 255, 255])
                diagnostic_overlay = presets["planes"]["z020"]["overlays"]["reference"]
                self.assertEqual(diagnostic_overlay["selections"], [{"c": 1, "z": 0, "t": 0}])
                with Image.open(output / "mip_01_DAPI.png") as png:
                    self.assertEqual((png.format, png.mode, png.size), ("PNG", "RGB", (1031, 519)))
                    if mapping:
                        self.assertEqual(png.getpixel((1030, 518)), (112, 191, 178))
                    else:
                        value = round(113 + int(expected[-1, -1]) / 257)
                        self.assertEqual(png.getpixel((1030, 518)), (value,) * 3)
                with Image.open(output / "z020_01_reference.png") as png:
                    self.assertEqual(png.getpixel((1030, 518)), (0, 114, 178) if mapping else (62,) * 3)

    def test_if_and_seqe_mip_reviews_use_independent_round_grids_and_channels(self):
        rounds = (
            ("IF", ("561-CA9", "488-CD144", "647-CD31", "DAPI"), (33, 57), np.uint16),
            ("seqE", ("647-GCnt", "561-GTrb", "DAPI"), (29, 43), np.uint8),
        )
        colors = ((230, 159, 0), (86, 180, 233), (0, 114, 178), (204, 121, 167))
        first_outputs = {}
        for round_name, channels, shape, dtype in rounds:
            with self.subTest(round=round_name):
                directory = self.root / round_name
                directory.mkdir()
                yy, xx = np.indices(shape)
                arrays = [
                    ((yy * (index + 2) + xx * (index + 3) + index * 31) % 200 + 10)
                    .astype(dtype)
                    for index in range(len(channels))
                ]
                if dtype == np.uint16:
                    arrays = [array * 257 for array in arrays]
                files = {}
                for channel, array in zip(channels, arrays):
                    filename = directory / f"{channel}.tif"
                    tifffile.imwrite(filename, array, photometric="minisblack")
                    files[channel] = str(filename.relative_to(self.root))
                self.manifest = self.root / f"{round_name}_mip_inputs.json"
                self.manifest.write_text(json.dumps({
                    "pixel_size_um": 0.142,
                    "planes": {"mip": files},
                }))
                self.profile = self.root / f"{round_name}_display_profile.json"
                maximum = np.iinfo(dtype).max
                self.profile.write_text(json.dumps({
                    "channels": {
                        channel: {"color": list(color), "limits": [0, int(maximum)]}
                        for channel, color in zip(channels, colors)
                    },
                    "overlays": {"all": list(channels)},
                }))
                output = self.root / "review" / round_name
                result = self.run_display(output, "--apply_display_mapping")
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(sorted(p.name for p in output.glob("*.ome.tif")), ["mip.ome.tif"])
                with tifffile.TiffFile(output / "mip.ome.tif") as tif:
                    series = tif.series[0]
                    self.assertEqual(series.axes, "CYX")
                    self.assertEqual(series.shape, (len(channels), *shape))
                    self.assertEqual(series.dtype, np.dtype(dtype))
                    np.testing.assert_array_equal(series.asarray(), np.stack(arrays))
                    xml = ElementTree.fromstring(tif.ome_metadata)
                    pixels = xml.find(".//{*}Pixels")
                    self.assertEqual(
                        (int(pixels.attrib["SizeC"]), int(pixels.attrib["SizeZ"]), int(pixels.attrib["SizeT"])),
                        (len(channels), 1, 1),
                    )
                    self.assertEqual(
                        [c.attrib["Name"] for c in pixels.findall("{*}Channel")],
                        list(channels),
                    )
                expected_rgb = sum(
                    array.astype(np.float64)[..., None] / maximum * np.asarray(color)
                    for array, color in zip(arrays, colors)
                )
                expected_rgb = np.rint(np.clip(expected_rgb, 0, 255)).astype(np.uint8)
                with Image.open(output / "mip_01_all.png") as png:
                    self.assertEqual((png.mode, png.size), ("RGB", (shape[1], shape[0])))
                    np.testing.assert_array_equal(np.asarray(png), expected_rgb)
                presets = json.loads((output / "display_presets.json").read_text())
                self.assertEqual(list(presets["planes"]), ["mip"])
                self.assertNotIn("Padlayer", files)
                if first_outputs:
                    for filename, data in first_outputs.items():
                        self.assertEqual(filename.read_bytes(), data)
                else:
                    first_outputs = {filename: filename.read_bytes() for filename in output.iterdir()}

    def test_png_only_matches_pyramid_preview_and_indexes_source_tiffs(self):
        yy, xx = np.indices((65, 4097))
        pixels = ((17 * yy + 31 * xx) % 250 + 1).astype(np.uint8)
        marker = (pixels.astype(np.uint16) * 3 + 3200)
        marker[25:29, 510:516] += 2500
        tifffile.imwrite(self.root / "large.tif", pixels)
        tifffile.imwrite(self.root / "marker.tif", marker)
        sources = {"DAPI": "large.tif", "marker": "marker.tif"}
        self.manifest.write_text(json.dumps({
            "pixel_size_um": 0.142, "planes": {"mip": sources, "z023": sources},
        }))
        self.profile.write_text(json.dumps({
            "channels": {
                "DAPI": {"color": [0, 64, 255], "limits": [30, 200]},
                "marker": {"color": [255, 128, 0], "limits": [0, 2000], "background_radius_px": 3},
            },
            "overlays": {"all": ["DAPI", "marker"]},
        }))
        output = self.root / "large_preview"
        preview_only = self.root / "png_only"
        flags = ("--apply_display_mapping", "--subtract_background")
        for result in (
            self.run_display(output, *flags),
            self.run_display(preview_only, *flags, "--png_only"),
        ):
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(
            {file.name for file in preview_only.iterdir()},
            {"display_presets.json", "mip_01_all.png", "z023_01_all.png"},
        )
        presets = json.loads((preview_only / "display_presets.json").read_text())
        for plane, record in presets["planes"].items():
            self.assertEqual(record["source_images"], {
                channel: str(self.root / filename) for channel, filename in sources.items()
            })
            self.assertEqual(record["png_preview"]["pyramid_level"], 2)
            self.assertNotIn("image", record)
            png_name = record["png_preview"]["overlays"]["all"]
            with Image.open(output / png_name) as expected, Image.open(preview_only / png_name) as png:
                self.assertEqual(png.size, (1025, 17))
                np.testing.assert_array_equal(np.asarray(png), np.asarray(expected))

    def test_mismatched_shape_and_existing_directory_are_rejected(self):
        tifffile.imwrite(self.root / "if_dapi.tif", self.if_dapi[:-1])
        output = self.root / "mismatch"
        self.assertNotEqual(self.run_display(output).returncode, 0)
        self.assertFalse((output / "display_presets.json").exists())
        output = self.root / "protected"
        output.mkdir()
        sentinel = output / "mip.ome.tif"
        sentinel.write_bytes(b"previous")
        self.assertNotEqual(self.run_display(output).returncode, 0)
        self.assertEqual(sentinel.read_bytes(), b"previous")


if __name__ == "__main__":
    unittest.main()
