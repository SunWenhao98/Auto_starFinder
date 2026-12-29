"""导出可筛选的调用图、主要输入输出和当前参数。只读样本清单，不调用工作脚本。"""
import argparse
from pathlib import Path
import shlex
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from heflow.adapter import THROUGH, read_rows, select, stages, write_rows
from heflow.execute import command

# 直接数据依赖。reg 指被采用的 H&E 变换。外部整板留出在 release 时读取。
IO = {
    "calibration": ("", "VSI", "calibration.csv"),
    "overview_he": ("calibration", "scans.csv ETS", "{scan}.npz"),
    "overview_dapi": ("calibration", "seq.csv images.csv refDAPI", "{sm}.npz"),
    "initial": ("overview_he overview_dapi", "pairs.csv", "summary.json"),
    "fit": ("initial overview_he overview_dapi", "fit.csv seq.csv images.csv IF+canvas",
            "{tag}/he_grid.npz {tag}/if_grid.npz {tag}/if_channels.npz {tag}/aligned_he.npy"),
    "adjusted": ("fit overview_he overview_dapi", "analysis.csv",
                 "{tag}/he_grid.npz {tag}/if_grid.npz {tag}/if_channels.npz {tag}/aligned_he.npy"),
    "mol": ("", "seq.csv molecular.csv panels.csv 107 119 centers joint_coords tuned_coords h5ad points",
            "{sm}/tiles.csv {sm}/molecules.csv.gz"),
    "spot": ("mol", "seq.csv molecular.csv panels.csv goodPoints logs refDAPI_canvas",
             "{sm}/grid.npz {sm}/decoding.csv"),
    "zoom": ("reg mol", "atlas.csv images.csv ETS refDAPI refDAPI_z023 segmentation",
             "{sm}/he.npy {sm}/dapi.npy {sm}/slice.npy"),
    "nuclei": ("reg mol zoom", "atlas.csv", "{sm}/nuclei.csv.gz {sm}/object_support.csv.gz"),
    "explore": ("reg mol spot zoom nuclei", "atlas.csv", "{sm}/fields.npz {sm}/features.npz"),
    "screen": ("reg mol spot nuclei explore", "atlas.csv", "{sm}/screen.npz {sm}/components.csv"),
    "fov": ("explore spot screen mol", "atlas.csv molecular.csv global_log", "fov_qc.csv audit_tiles.csv"),
    "volume": ("fov mol spot", "atlas.csv refDAPI_stacks allSpots intensity",
               "{sm}/depth.csv.gz {sm}/optics.csv.gz {sm}/tiles.csv"),
    "bands": ("reg spot explore screen zoom", "atlas.csv seq.csv lesions.csv", "{sm}/bands.npz"),
    "markers": ("mol", "atlas.csv seq.csv lineages.csv h5ad", "{sm}/markers.npz {sm}/cells.csv.gz"),
    "data": ("mol spot nuclei explore screen fov volume bands",
             "atlas.csv seq.csv criteria.ini lesions.csv edges.csv brain.csv holdout fold_counts",
             "{sm}/grid.csv.gz {sm}/objects.csv.gz {sm}/niche.csv.gz {sm}/hint_audit.csv"),
}

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--profile_dir", required=True, type=Path)
parser.add_argument("--output_csv", required=True, type=Path)
parser.add_argument("--sample_ids", nargs="+", help="默认使用样本表顺序和全部样本")
parser.add_argument("--through", choices=THROUGH, default="release")
parser.add_argument("--env_root", type=Path, default=Path.home()/"anaconda3/envs")
parser.add_argument("--holdout_dir", type=Path)
args = parser.parse_args()
profile = args.profile_dir.resolve()
holdout = (args.holdout_dir or profile/"holdout").resolve()
samples = args.sample_ids or [r["sample_id"] for r in read_rows(profile/"samples.csv")]
output = []
for sm in samples:
    cfg = select(profile, sm)
    scan = cfg["scan"]
    reg = "adjusted" if cfg["refinement"] else "fit"
    idx = {}
    for n, step in enumerate(stages(cfg,args.through,holdout),1):
        key = step.stage
        if key == "overview":
            key += "_" + step.options[step.options.index("--modality")+1]
        needs, inputs, files = IO[key]
        deps = [reg if k=="reg" else k for k in needs.split()]
        idx[key] = n
        products = [step.stage+"/"+f.format(sm=sm,scan=scan,tag=sm+"_"+scan) for f in files.split()]
        script = ("heflow/registration/Probe.java" if step.module=="Probe.java"
                  else "heflow/"+step.module.replace(".","/")+".py")
        output.append(dict(sample_id=sm, scan=scan, reference_round=cfg["reference_round"], order=n, stage=key,
                           needs_order=" ".join(str(idx[k]) for k in deps), needs=" ".join(deps),
                           runner=script, environment=step.environment, inputs=inputs, outputs=" | ".join(products),
                           argv_in_case_dir=shlex.join(command(step,args.env_root.resolve()))))
write_rows(args.output_csv,output)
print("Planned calls",len(output),"samples",len(samples),"no jobs submitted")
