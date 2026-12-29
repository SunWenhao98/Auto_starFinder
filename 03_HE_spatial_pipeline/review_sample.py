"""复用已有单例的图像、分子与深度证据，只重算边界及发布表。"""
import argparse
from pathlib import Path
import shutil

from heflow.adapter import Step, decisions, read_rows, review_inputs, write_rows
from heflow.execute import execute

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--case_dir", type=Path, required=True, help="含 screen、fov 和 volume 的原单例目录")
parser.add_argument("--review_dir", type=Path, required=True, help="包含 lesions/edges/brain.csv 和 criteria.ini 的目录")
parser.add_argument("--through", choices=("bands","release"), default="release")
parser.add_argument("--holdout_dir", type=Path, help="整板留出结果，含逐对象预测与板级 counts.csv")
parser.add_argument("--output_dir", type=Path, required=True)
parser.add_argument("--env_root", type=Path, default=Path.home()/"anaconda3/envs")
args = parser.parse_args()

source = args.case_dir.resolve()
out = args.output_dir.resolve()
out.mkdir()
dst = out/"inputs"
dst.mkdir()
job, = read_rows(source/"inputs/atlas.csv")
sm = job["sample_id"]
for k in ("reg", "mol", "spot"):
    job[k] = str(source/job[k])
write_rows(dst/"atlas.csv", [job])
for name in ("sample", "seq"):
    shutil.copyfile(source/"inputs"/(name+".csv"), dst/(name+".csv"))
decisions(args.review_dir, dst, sm, ("lesions",))
shared = ("--analysis","inputs/atlas.csv","--sources",str(source),
          "--screen",str(source/"screen"),"--lesions","inputs/lesions.csv")
tasks = [Step("bands","pathology.bands", shared)]
if args.through == "release":
    review_inputs(args.review_dir, dst, job)
    holdout = args.holdout_dir or args.review_dir/"holdout"
    tasks.append(Step("data","pathology.release", shared+(
        "--bands","bands","--volume",str(source/"volume"),"--fov",str(source/"fov/fov_qc.csv"),
        "--holdout",str(holdout.resolve()),"--edges","inputs/edges.csv",
        "--brain","inputs/brain.csv","--criteria","inputs/criteria.ini")))
print("Evidence", source, "sample", sm, job["reference_round"], "review", args.review_dir, "output", out)
execute(tasks, out, args.env_root.resolve())
