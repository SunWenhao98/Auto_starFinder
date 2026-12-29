"""创建同片分析的空输入表，不携带样本、人工决定、谱系预测或队列 marker。"""
import argparse
from pathlib import Path
import shutil

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--template_dir", type=Path, default=Path(__file__).resolve().parents[1]/"templates")
parser.add_argument("--output_dir", type=Path, required=True)
parser.add_argument("--linked", action="store_true", help="同时建立上游 INI 和联合拼接清单连接表")
parser.add_argument("--pinned", action="store_true", help="同时建立同一画布的独立图像版本表")
args = parser.parse_args()

args.output_dir.mkdir()
names = ["samples", "measurements", "panels", "lineages", "lesions", "edges", "brain", "review_status"]
if args.linked:
    names.append("upstream_links")
if args.pinned:
    names.append("image_sources")
for name in names:
    shutil.copyfile(args.template_dir/(name+".csv.example"), args.output_dir/(name+".csv"))
shutil.copyfile(args.template_dir/"criteria.example.ini", args.output_dir/"criteria.ini")
print("Empty profile", args.output_dir, "tables", names)
