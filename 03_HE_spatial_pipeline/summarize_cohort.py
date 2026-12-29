"""汇总发布表中的目标区、复核区及同片配准留出窗口。保留零阳性样本。"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from heflow.adapter import read_rows, write_rows
from heflow.pathology.stratify import TARGETS
from heflow.sources import summary_inputs

parser = argparse.ArgumentParser(description=__doc__)
source = parser.add_mutually_exclusive_group(required=True)
source.add_argument("--cases_dir", type=Path, help="单例或复核结果的父目录")
source.add_argument("--case_sources", type=Path, help="sample_id,evidence_dir,result_dir 逐例选取发布版本")
parser.add_argument("--sample_ids", nargs="+", required=True, help="要汇总的样本键，用空格分开")
parser.add_argument("--output_dir", type=Path, required=True)
args = parser.parse_args()

sources = read_rows(args.case_sources) if args.case_sources else None
args.output_dir.mkdir()
summaries = []
regions = []
windows = []
for sm in args.sample_ids:
    case, cfg, reg = summary_inputs(sm, args.cases_dir, sources)
    summary = json.loads((case/"data/summary.json").read_text())
    info = dict(sample_id=sm, scan=cfg["scan"], reference_round=cfg["reference_round"])
    print("Summarize", sm, cfg["scan"], cfg["reference_round"], flush=True)
    counts = Counter()
    objects = Counter()
    primary = Counter()
    labels = []
    # 使用格点实际对象总数和可进入主分析的对象数，不将一个空格点当成一个对象。
    with gzip.open(case/"data"/sm/"grid.csv.gz","rt",newline="") as f:
        for row in csv.DictReader(f):
            region = row["region"]
            labels.append(region)
            if region not in TARGETS and region not in ("Low_review","Rim_review"):
                continue
            if region == "Necrosis":
                tag = row["grade"] + row["core"]
            elif region == "Low_review":
                tag = "C" + row["check"]
            else:
                tag = row["segment"] or region
            key = region, tag, row["grade"]
            counts[key] += 1
            objects[key] += int(float(row["n_obj"]))
            primary[key] += int(row["niche_primary"])
    totals = {}
    for target in TARGETS:
        keys = [k for k in counts if k[0]==target]
        totals[target+"_bins"] = sum(counts[k] for k in keys)
        totals[target+"_objects"] = sum(objects[k] for k in keys)
        totals[target+"_mm2"] = summary["region_mm2"][target]
    summaries.append(dict(**info, n_objects=summary["n"], niche_primary=summary["cells_primary"],
                          core_residual=summary["n_core_residual"], grid_n=len(labels), **totals))
    for key,n in counts.items():
        regions.append(dict(**info, zone=key[0], tag=key[1], grade=key[2], bins=n,
                            area_mm2=n*summary["bin_um"]**2/1e6, n_obj=objects[key], niche_primary=primary[key]))

    # 与首轮 section_stats 的 canvas/目标区口径一致，分母保留所有局部留出位置。
    labels = np.array(labels)
    for channel in ("he","if"):
        with np.load(reg/(channel+"_grid.npz"),allow_pickle=False) as a:
            held = a["local_heldout"]
            measured = held & (a["ncc"] > .34) & (a["margin"] > .08)
            row = np.floor(a["y_um"]/summary["bin_um"]).astype(int)
            col = np.floor(a["x_um"]/summary["bin_um"]).astype(int)
            ix = np.ravel_multi_index((row,col),(summary["rows"],summary["cols"]), mode="clip")
            for zone in ("canvas", *TARGETS):
                use = np.ones_like(held) if zone=="canvas" else labels[ix]==zone
                values = a["error_um"][use & measured]
                q = np.percentile(values, [50,90,95]) if values.size else ("","","")
                windows.append(dict(**info, channel=channel, zone=zone, n_holdout=int((held&use).sum()),
                                    n_measurable=values.size, n_stable=int((held&use&a["clear"]).sum()),
                                    median_um=q[0], p90_um=q[1], p95_um=q[2]))
write_rows(args.output_dir/"samples.csv",summaries)
write_rows(args.output_dir/"regions.csv",regions,
           ["sample_id","scan","reference_round","zone","tag","grade","bins","area_mm2","n_obj","niche_primary"])
write_rows(args.output_dir/"registration.csv",windows)
