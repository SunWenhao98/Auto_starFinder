"""由一张样本表运行同片空间病理流程。按样本名选择，写入新的单例目录。"""
import argparse
from pathlib import Path

from heflow.adapter import assemble, stages, THROUGH, coordinates
from heflow.execute import execute

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--profile_dir", type=Path, required=True, help="样本、测量、面板和复核表目录")
parser.add_argument("--sample_id", required=True)
parser.add_argument("--output_dir", type=Path, required=True, help="新建的单例目录")
parser.add_argument("--env_root", type=Path, default=Path.home()/"anaconda3/envs")
parser.add_argument("--through", choices=THROUGH, default="evidence", help="运行至指定阶段，含该阶段")
parser.add_argument("--holdout_dir", type=Path, help="发布用整板留出结果，默认使用 profile_dir/holdout")
args = parser.parse_args()

profile = args.profile_dir.resolve()
out = args.output_dir.resolve()
holdout = args.holdout_dir.resolve() if args.holdout_dir else profile/"holdout"
case = assemble(profile, args.sample_id, out, args.through)
tasks = stages(case, args.through, holdout)
print("Profile", profile, "sample", args.sample_id, "scan", case["scan"],
      case["reference_round"], "output", out, flush=True)
print("Alignment", case["initial_method"], "wide", case["wide"], "adjust", case["refinement"] or "none",
      "reference canvas", coordinates(case)["ref_dapi"], "ETS", case["ets"], flush=True)
execute(tasks, out, args.env_root.resolve())
print("Finished", args.sample_id, tasks[-1].stage, out, flush=True)
