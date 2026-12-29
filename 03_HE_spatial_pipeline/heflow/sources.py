"""按显式样本键绑定每个发布版本使用的测序和配准证据。"""
from pathlib import Path

from heflow.adapter import read_rows


def summary_inputs(sample_id, cases_dir, sources):
    if sources is None:
        case = cases_dir / sample_id
    else:
        row, = (r for r in sources if r["sample_id"] == sample_id)
        case = Path(row["result_dir"])
    cfg, = read_rows(case/"inputs/sample.csv")
    job, = read_rows(case/"inputs/atlas.csv")
    reg = case / job["reg"]
    if cfg["sample_id"] != sample_id or job["sample_id"] != sample_id:
        raise ValueError(f"{sample_id} 与该发布目录中的样本不符")
    if sources is not None:
        evidence = Path(row["evidence_dir"])
        original, = read_rows(evidence/"inputs/atlas.csv")
        # 同一样本可以有多版证据，避免把旧 ROI 汇总到新变换的窗口上。
        if (any(job[k] != original[k] for k in ("sample_id","scan","reference_round")) or
                reg.resolve() != (evidence / original["reg"]).resolve()):
            raise ValueError(f"{sample_id} 选定的配准与发布时使用的证据不符")
    return case, cfg, reg
