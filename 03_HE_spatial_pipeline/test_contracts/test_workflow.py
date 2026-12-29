"""用无患者数据的最小样本测试配置装配和阶段语义。"""
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from heflow.adapter import assemble, read_rows, stages


def row(path, **fields):
    with path.open("r", newline="") as stream:
        columns = next(csv.reader(stream))
    with path.open("a", newline="") as stream:
        csv.DictWriter(stream, columns).writerow(fields)


class Pipeline(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.profile = self.root/"sample profile"
        subprocess.run([sys.executable, str(ROOT/"tools/new_profile.py"),
                        "--output_dir", str(self.profile)], check=True, stdout=subprocess.PIPE)
        self.sm = "test-A"
        row(self.profile/"samples.csv", sample_id=self.sm, scan="scan-X", plate="A", well="C2",
            position_dir="/test/02_registration_x", reference_round="round005", initial_method="geometry",
            angle="315", flip="1", wide="1", refinement="dense")
        row(self.profile/"measurements.csv", sample_id=self.sm)
        self.case = self.root/"case"

    def test_registration_and_evidence(self):
        for key in ("lesions", "brain", "edges", "review_status", "panels", "lineages"):
            self.assertEqual(read_rows(self.profile/(key+".csv")), [])
        x = assemble(self.profile, self.sm, self.case, "registration")
        self.assertEqual(stages(x, "registration", None)[-1].module, "registration.refine")
        self.assertFalse((self.case/"inputs/molecular.csv").exists())
        with self.assertRaises(FileExistsError):
            assemble(self.profile, self.sm, self.case, "registration")
        out = self.root/"evidence"
        y = assemble(self.profile, self.sm, out, "evidence")
        self.assertEqual(stages(y, "evidence", None)[-1].stage, "volume")
        self.assertFalse((out/"inputs/lesions.csv").exists())

    def test_pending_review_is_not_negative(self):
        row(self.profile/"review_status.csv", sample_id=self.sm, scan="scan-X",
            reference_round="round005", status="pending_review")
        with self.assertRaises(ValueError):
            assemble(self.profile, self.sm, self.case, "release")

    def test_negative_and_wrong_scan(self):
        row(self.profile/"review_status.csv", sample_id=self.sm, scan="scan-X",
            reference_round="round005", status="reviewed_negative")
        x = assemble(self.profile, self.sm, self.case, "release")
        self.assertEqual(stages(x, "release", self.profile/"holdout")[-1].stage, "data")
        self.assertEqual(read_rows(self.case/"inputs/lesions.csv"), [])
        table = self.profile/"review_status.csv"
        table.write_text(table.read_text().replace("scan-X", "scan-Y"))
        with self.assertRaises(ValueError):
            assemble(self.profile, self.sm, self.root/"wrong", "release")

    def test_ref_round_and_mosaic(self):
        job = self.profile/"jobs.ini"
        job.write_text("[DEFAULT]\nproject_name = test-A\nregDir_suffix = _x\n"
                       "ref_round = 1\n[JOB_a]\n[JOB_b]\nref_round = 5\n")
        manifest = self.profile/"reference.json"
        base = "/test/02_registration_x/25_joint_stitch_Ashlar/stitching_results/joint_round005_refDAPI"
        record = dict(sample=self.sm, reference_round="round005", role="ref", method="25_joint_stitch_Ashlar",
                      path=base+"_2d.ome.tif", producer_node="b",
                      planes={"z023":{"DAPI":base+"_z023_2d.ome.tif"}})
        manifest.write_text(json.dumps([record]))
        links = self.profile/"upstream_links.csv"
        links.write_text("sample_id,ini,section,reference_outputs\ntest-A,jobs.ini,JOB_a,reference.json\n")
        with self.assertRaises(ValueError):
            assemble(self.profile, self.sm, self.root/"bad", "registration")
        links.write_text(links.read_text().replace("JOB_a","JOB_b"))
        assemble(self.profile, self.sm, self.case, "registration")
        record["path"] = record["path"].replace("round005", "round001")
        manifest.write_text(json.dumps([record]))
        with self.assertRaises(ValueError):
            assemble(self.profile, self.sm, self.root/"mixed", "registration")
