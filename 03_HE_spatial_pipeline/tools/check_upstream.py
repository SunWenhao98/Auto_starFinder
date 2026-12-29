"""按样本和参考轮只读核对指定的正式拼接结果，写出所用连接。"""
import argparse
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from heflow.adapter import read_rows, select, linked_coordinates, image_sources, PLANES

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--profile_dir", type=Path, required=True)
parser.add_argument("--sample_ids", nargs="+")
args = parser.parse_args()
samples = args.sample_ids or [s["sample_id"] for s in read_rows(args.profile_dir/"samples.csv")]
writer = csv.writer(sys.stdout)
writer.writerow(["sample_id","section","reference_round","position_dir","joint_csv","ref_dapi","ini","reference_outputs", *PLANES])
for sm in samples:
    case = select(args.profile_dir, sm)
    link, source = linked_coordinates(args.profile_dir, case)
    images = image_sources(args.profile_dir.resolve(), case, source)
    writer.writerow([sm,link["section"],case["reference_round"],case["position_dir"],source["joint_csv"],
                     source["ref_dapi"],link["ini"],link["reference_outputs"], *[images[k] for k in PLANES]])
