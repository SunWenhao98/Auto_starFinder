"""执行生成文本时使用本地替身，验证任务图和 shell 转义，不访问调度器。"""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]


class Dispatch(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.tmp = Path(work.name)
        self.ini = self.tmp/"batch.ini"
        self.out = self.tmp/"submit.sh"
        self.target = self.tmp/"target with spaces"
        self.cmd = [sys.executable, str(ROOT/"generator_he_pipeline.py"), "--config", str(self.ini),
                    "--output", str(self.out)]

    def generate(self, options):
        text = (ROOT/"batch_config.he.ini").read_text().split("[JOB_")[0]
        self.ini.write_text(text + "\n[JOB_test]\nhe_pipeline = "+str(ROOT)+"\nrun_dir = "+str(self.target)+
                            "\nprofile = preview\nsample_ids = A3,A1,A2\n"+options+"\n")
        subprocess.run(self.cmd, check=True)
        self.assertFalse(self.target.exists())
        subprocess.run(["bash","-n",str(self.out)],check=True)
        # Guard against actual submissions even on hosts with Slurm installed.
        stub = self.tmp/"sbatch"
        stub.write_text('#!/bin/bash\nprintf "%s\\n" "$*" >> "$LOG"\nwc -l < "$LOG"\n')
        stub.chmod(0o700)
        log = self.tmp/"calls"
        env = dict(os.environ, LOG=str(log), PATH=str(self.tmp)+":"+os.environ["PATH"])
        subprocess.run(["bash",str(self.out)], env=env, check=True, capture_output=True)
        return log.read_text().splitlines()

    def test_batch_and_no_clobber(self):
        first, second = self.generate("run_001 = true\nstep001_through = release\nrun_003 = true\n"
                                      "step001_parallel_tasks = 2")
        self.assertIn("--array=1-3%2", first)
        self.assertIn("A3,A1,A2", first)
        self.assertIn("001_he_sample.slurm", first)
        self.assertIn("--dependency=afterok:1", second)
        self.assertNotIn("--array=", second)
        self.assertNotEqual(subprocess.run(self.cmd,capture_output=True).returncode,0)

    def test_training_and_review_chain(self):
        calls = self.generate("run_001=true\nstep001_through=markers\nrun_004=true\nplate_ids=P1,P2\n"
                              "run_002=true\nstep002_through=release\nrun_003=true")
        self.assertEqual(len(calls),4)
        self.assertIn("004_he_holdout.slurm",calls[1])
        self.assertIn("--array=1-2%",calls[1])
        self.assertIn("--dependency=afterok:1",calls[1])
        self.assertIn("--dependency=afterok:2",calls[2])
        self.assertIn("--dependency=afterok:3",calls[3])

    def test_review_only_with_offset(self):
        only, = self.generate("run_002 = true\nstep002_through = bands\nstep002_offset = 1\n"
                              "step002_source_cases = /existing set/cases")
        self.assertIn("--array=1-2%", only)
        self.assertIn("--offset 1", only)
        self.assertIn("/existing set/cases",only)
        self.assertNotIn("--dependency",only)
