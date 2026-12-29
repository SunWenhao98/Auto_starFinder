"""Synthetic two-plate contract. No project samples or frozen predictions are used."""
import csv
import gzip
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class PlateTest(unittest.TestCase):
    def test_leave_one_plate_out(self):
        for tags in ("XY","XYZ"):
            with self.subTest(tags=tags):
                self.check_plate(tags)

    def check_plate(self, tags):
        with TemporaryDirectory() as temp:
            base = Path(temp)
            profile = base/"profile"
            profile.mkdir()
            (profile/"samples.csv").write_text("sample_id,plate,seed_offset\ntrain,A,1\ntest,B,2\n")
            (profile/"lineages.csv").write_text("anchor_107,tags_107,wnn_119,marker_genes\n"
                                                "X,X,X,g1 g2\nY,Y,Y,g3 g4\n" +
                                                ("Z,Z,Z,g2 g4\n" if "Z" in tags else ""))
            for sample in ("train", "test"):
                path = base/"cases"/sample/"markers"/sample
                path.mkdir(parents=True)
                with gzip.open(path/"cells.csv.gz","wt",newline="") as fh:
                    writer = csv.writer(fh)
                    writer.writerow(["unique_cell_id","original_barcode","totalRNA","genes","rough_celltype",
                                     "wnn_identity_final","wnn_identity_source"])
                    for i,tag in enumerate("XXYY" if tags=="XY" else "XXYZ"):
                        writer.writerow([sample+str(i),i,300,100,tag,tag,"synthetic"])
                np.savez(path/"markers.npz", genes=np.array(["g1","g2","g3","g4"]), barcodes=np.arange(4),
                         counts=np.array([[10,11,0,0],[20,10,0,0],[0,0,20,11],[0,0,13,20]]))
            out = base/"holdout"
            if tags=="XY":
                # Run the real wrapper with a local placeholder for activation. No sbatch or real data.
                activate = base/"conda.sh"
                activate.write_text('conda() { return 0; }\npython() { "$EXE" "$@"; }\n')
                env = dict(os.environ,EXE=sys.executable,SLURM_JOB_ID="local",SLURM_JOB_NODELIST="test",
                           SLURM_CPUS_PER_TASK="1",SLURM_ARRAY_TASK_ID="1",SLURM_JOB_NAME="he_holdout")
                done = subprocess.run(["bash",str(ROOT/"slurm/004_he_holdout.slurm"),
                                       "--script_dir",str(ROOT),"--config_root",str(base),
                                       "--profile","profile","--run_dir",str(base),
                                       "--conda_sh",str(activate),"--plates","A,B","--offset","1"],
                                      cwd=base,env=env,check=True,stdout=subprocess.PIPE,text=True)
                self.assertIn("STATUS: SUCCESS",done.stdout)
            else:
                out.mkdir()
                subprocess.run([sys.executable,"-B","-m","heflow.molecules.holdout","--plate","B",
                                "--input_dir",str(profile),"--panel",str(profile/"lineages.csv"),
                                "--markers",str(base/"cases"),"--output_dir",str(out)], cwd=ROOT,check=True,
                               env=dict(os.environ, PYTHONPATH=str(ROOT)), stdout=subprocess.PIPE)
            with (out/"B/reference.csv").open() as fh:
                self.assertEqual({r["sample_id"] for r in csv.DictReader(fh)}, {"train"})
            with gzip.open(out/"test.csv.gz","rt") as fh:
                self.assertEqual([r["unique_cell_id"] for r in csv.DictReader(fh)], ["test"+str(i) for i in range(4)])
            with (out/"B/coefficients.csv").open() as fh:
                self.assertEqual([r["anchor"] for r in csv.DictReader(fh)], list("Y" if tags=="XY" else tags))
            self.assertFalse((out/"train.csv.gz").exists())
