"""实际读图版本和坐标来源独立。验证跨轮、缺行、默认和显式两种输入。"""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from heflow.adapter import assemble, read_rows, write_rows


class ImageSources(unittest.TestCase):
    def setUp(self):
        work=TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root=Path(work.name)
        self.profile=self.root/"profile"
        subprocess.run([sys.executable,str(ROOT/"tools/new_profile.py"),"--output_dir",str(self.profile)],
                       check=True,capture_output=True)
        with (self.profile/"samples.csv").open("a") as fh:
            fh.write("case1,A,A2,scan1,round005,/test/02_registration_xy,x.vsi,x.ets,review,pair,0,0,0,,green,1,,0,0\n")
        self.sample={"sample_id":"case1","reference_round":"round005"}
        self.keys=["refDAPI","refDAPI_z023","DAPI","561-CA9","647-CD31","488-CD144"]
        self.paths={k:f"/read only/case1/joint_round005_{k}_2d.ome.tif" for k in self.keys}

    def test_explicit_images_keep_declared_coordinates(self):
        direct=self.root/"direct"
        assemble(self.profile,"case1",direct,"registration")
        src,=read_rows(direct/"inputs/images.csv")
        self.assertTrue(src["DAPI"].endswith("/stitching_results/joint_round005_DAPI_2d.ome.tif"))
        write_rows(self.profile/"image_sources.csv",[{**self.sample,**self.paths}])
        pinned=self.root/"pinned"
        assemble(self.profile,"case1",pinned,"registration")
        changed,=read_rows(pinned/"inputs/images.csv")
        self.assertEqual({k:changed[k] for k in self.keys},self.paths)
        self.assertEqual(read_rows(direct/"inputs/seq.csv"),read_rows(pinned/"inputs/seq.csv"))

    def test_no_implicit_replacement(self):
        records=[dict(self.sample,reference_round="round001",**self.paths), dict(self.sample,sample_id="other",**self.paths)]
        write_rows(self.profile/"image_sources.csv",records)
        with self.assertRaises(ValueError):
            assemble(self.profile,"case1",self.root/"case","registration")
