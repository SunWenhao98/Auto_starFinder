"""由样本键生成明确的单例输入表及工作序列。无调度动作，无历史任务号。"""
from configparser import ConfigParser
import csv
import json
from dataclasses import dataclass
from pathlib import Path
import shutil

THROUGH = ("registration", "spot", "screen", "evidence", "bands", "markers", "release")
IMAGE = "ClusterMapV2"
RNA = "data_analysis_env"


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_rows(path, records, columns=None):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns or list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def select(profile, sample_id):
    # 一条样本记录唯一决定测序轮、扫描和校正分支。
    case, = (r for r in read_rows(profile/"samples.csv") if r["sample_id"] == sample_id)
    return case


def check_upstream(case, ini, section):
    """只读连接独立上游配置。显式传入 section，拒绝同名样本的另一参考轮。"""
    parser = ConfigParser(interpolation=None)
    with ini.open(encoding="utf-8-sig") as stream:
        parser.read_file(stream)
    job = parser[section]
    actual = (job["project_name"], f"round{job.getint('ref_round'):03d}",
              "02_registration" + job["regDir_suffix"])
    expected = (case["sample_id"], case["reference_round"], Path(case["position_dir"]).name)
    if actual != expected:
        raise ValueError(f"{section} supplied {actual}, profile requires {expected}")


def coordinates(case):
    """同一 reference_round 推导所有测序画布，沿用已拼接的 Ashlar 输入契约。"""
    base = Path(case["position_dir"]) / "25_joint_stitch_Ashlar"
    stem = "joint_" + case["reference_round"]
    return dict(joint_csv=str(base/(stem+"_ref_coordinates.csv")),
                ref_dapi=str(base/"stitching_results"/(stem+"_refDAPI_2d.ome.tif")))


PLANES = ("refDAPI","refDAPI_z023","DAPI","561-CA9","647-CD31","488-CD144")


def image_sources(profile, case, canvas):
    """测序画布记录坐标来源，单独的图像表可指定同画布的历史成像版本。"""
    key = dict(sample_id=case["sample_id"], reference_round=case["reference_round"])
    table = profile/"image_sources.csv"
    if table.is_file():
        # 一张切片有多轮参考图。已指定版本表时不能退回正在更新的同名文件。
        row, = (r for r in read_rows(table) if all(r[k] == v for k,v in key.items()))
        return dict(**key, **{k:str(profile/Path(row[k]).expanduser()) for k in PLANES})
    root = Path(canvas["ref_dapi"]).parent
    stem = "joint_" + key["reference_round"] + "_"
    return dict(**key, **{k:str(root/(stem+k+"_2d.ome.tif")) for k in PLANES})


def linked_coordinates(profile, case):
    """绑定实际生产 section 和 Joint-Ashlar 参考清单。同片可同时存在两个参考轮。"""
    sm = case["sample_id"]
    link, = (r for r in read_rows(profile/"upstream_links.csv") if r["sample_id"] == sm)
    for name in ("ini", "reference_outputs"):
        link[name] = str((profile / Path(link[name]).expanduser()).resolve())
    check_upstream(case, Path(link["ini"]), link["section"])
    source = coordinates(case)
    records = json.loads(Path(link["reference_outputs"]).read_text(encoding="utf-8-sig"))
    chosen, = (r for r in records if r["sample"] == sm and r["reference_round"] == case["reference_round"]
               and r["method"] == "25_joint_stitch_Ashlar" and r["role"] == "ref")
    mip = Path(source["ref_dapi"])
    z = mip.with_name("joint_" + case["reference_round"] + "_refDAPI_z023_2d.ome.tif")
    if (link["section"] != "JOB_" + chosen["producer_node"] or Path(chosen["path"]) != mip or
            Path(chosen["planes"]["z023"]["DAPI"]) != z):
        raise ValueError(f"{sm} 的拼接生产任务、参考画布或 z023 与所选证据不符")
    return link, source


def review_inputs(profile, dst, case):
    """未复核的空表没有阴性含义。历史发布表单独保留导入状态。"""
    sm = case["sample_id"]
    status, = (r for r in read_rows(profile/"review_status.csv") if r["sample_id"] == sm)
    if (any(status[k] != case[k] for k in ("scan","reference_round")) or
            status["status"] not in ("reviewed_positive","reviewed_negative","imported_release")):
        raise ValueError(f"{sm} 没有对应扫描及参考轮的已审阅决定")
    write_rows(dst/"review_status.csv", [status])
    decisions(profile, dst, sm, ("edges","brain"))
    if status["status"] != "imported_release":
        has_targets = any(r["grade"] in ("A", "B") for r in read_rows(dst/"lesions.csv")) or bool(read_rows(dst/"brain.csv"))
        if has_targets != (status["status"] == "reviewed_positive"):
            raise ValueError(f"{sm} 阳性/阴性决定与核心及脑样区复核表不符")
    shutil.copyfile(profile/"criteria.ini", dst/"criteria.ini")


def decisions(profile, dest, sample_id, names):
    # 无复核决定时保留表头，不能从未关联样本补入阳性。
    for name in names:
        with (profile / (name+".csv")).open(encoding="utf-8-sig", newline="") as stream:
            source = csv.DictReader(stream)
            records = [d for d in source if d["sample_id"] == sample_id]
            write_rows(dest / (name+".csv"), records, source.fieldnames)


def assemble(profile, sample_id, output, through):
    """快照选择的输入。创建全新单例目录，注册阶段不要求对象、复核或谱系输入。"""
    case = select(profile, sample_id)
    output.mkdir()
    dst = output/"inputs"
    dst.mkdir()
    write_rows(dst/"sample.csv", [case])
    scan = case["scan"]
    base = dict(sample_id=sample_id, scan=scan)
    seq = {key:case[key] for key in ("sample_id","plate","well","reference_round")}
    linked = (profile/"upstream_links.csv").is_file()
    if linked:
        link, canvas = linked_coordinates(profile, case)
        write_rows(dst/"upstream_links.csv", [link])
        seq.update(canvas)
    else:
        seq.update(coordinates(case))
    images = image_sources(profile, case, seq)
    write_rows(dst/"images.csv", [images])
    for channel in PLANES:
        print("Image", channel, images[channel], flush=True)
    write_rows(dst/"scans.csv", [dict(scan=scan, ets=case["ets"], vsi=case["vsi"])])
    write_rows(dst/"pairs.csv", [dict(**base, angle=case["angle"], flip=case["flip"])])
    write_rows(dst/"fit.csv", [dict(**base, initial="initial/summary.json", wide=case["wide"])])
    tag = sample_id + "_" + scan
    job = dict(**base, reg="fit/"+tag, ets=case["ets"], ref_dapi=seq["ref_dapi"],
               reference_round=seq["reference_round"], he_signal=case["he_signal"],
               position_dir=case["position_dir"])
    write_rows(dst/"analysis.csv", [job])
    if through == "registration":
        write_rows(dst/"seq.csv", [seq])
        return case

    measure, = (r for r in read_rows(profile/"measurements.csv") if r["sample_id"] == sample_id)
    if linked:
        # 同一切片可以有多套整合原点。只在与独立坐标表连接时检查一次。
        reg = Path(case["position_dir"])
        origin = reg.parent / reg.name.replace("02_registration", "03_integration", 1)
        if Path(measure["origin_csv"]).parents[1].resolve() != origin.resolve():
            raise ValueError(f"{sample_id} 的整合坐标与所选参考目录不匹配")
    molecular = {key:measure.pop(key) for key in ("points","wnn","point_file","log_suffix")}
    molecular.update(sample_id=sample_id, position_dir=case["position_dir"])
    write_rows(dst/"molecular.csv", [molecular])
    write_rows(dst/"seq.csv", [{**seq, **measure}])
    shutil.copyfile(profile/"panels.csv", dst/"panels.csv")
    job.update(mol="mol/"+sample_id, spot="spot/"+sample_id,
               audit_per_group=case["audit_per_group"], audit_component=case["audit_component"],
               track_c19=case["track_c19"])
    if case["refinement"]:
        job["reg"] = "adjusted/"+tag
    write_rows(dst/"atlas.csv", [job])
    if through in ("bands","markers","release"):
        decisions(profile, dst, sample_id, ["lesions"])
    if through in ("markers","release"):
        shutil.copyfile(profile/"lineages.csv", dst/"lineages.csv")
    if through == "release":
        review_inputs(profile, dst, case)
    return case


@dataclass(frozen=True)
class Step:
    stage: str
    module: str
    options: tuple = ()
    environment: str = IMAGE


def stages(case, through, holdout):
    """每个步骤一个工作目录。同片 HE、DAPI 各有一个具名 overview 输出。"""
    initial = {"pair":"registration.pair", "geometry":"registration.geometry"}[case["initial_method"]]
    pipeline = [Step("calibration","Probe.java",
                     (case["scan"], case["vsi"], "calibration/calibration.csv"),"bftools")]
    for modality in ("he","dapi"):
        pipeline.append(Step("overview","registration.overview",
                             ("--calibration","calibration/calibration.csv","--modality",modality)))
    pipeline.extend([
        Step("initial", initial, ("--pairs","inputs/pairs.csv","--overview","overview")),
        Step("fit", "registration.fit", ("--jobs","inputs/fit.csv","--overview","overview"))])
    if case["refinement"]:
        mode = {"green":"--green", "dense":"--dense"}[case["refinement"]]
        pipeline.append(Step("adjusted","registration.refine",
                             ("--analysis","inputs/analysis.csv","--overview","overview",mode)))
    if through == "registration":
        return pipeline

    pipeline.extend([Step("mol","molecules.molecules",environment=RNA),
                     Step("spot","molecules.spot_domains",("--molecular_dir","mol"),RNA)])
    if through == "spot":
        return pipeline
    analysis = ("--analysis","inputs/atlas.csv")
    maps = analysis + ("--sources",".")
    screening = maps + ("--screen","screen")
    pipeline.extend([
        Step("zoom","evidence.highres",analysis),
        Step("nuclei","evidence.objects",analysis+("--zoom","zoom")),
        Step("explore","evidence.explore",analysis+("--zoom","zoom","--nuclei","nuclei")),
        Step("screen","pathology.screen",maps)])
    if through == "screen":
        return pipeline
    pipeline.extend([
        Step("fov","evidence.fov_audit",screening),
        Step("volume","evidence.volume",analysis+("--tiles","fov/audit_tiles.csv"))])
    if through == "evidence":
        return pipeline
    pipeline.append(Step("bands","pathology.bands",screening+("--lesions","inputs/lesions.csv")))
    if through == "bands":
        return pipeline
    pipeline.append(Step("markers","molecules.target_markers",analysis+("--panel","inputs/lineages.csv"),RNA))
    if through == "markers":
        return pipeline
    pipeline.append(Step("data","pathology.release",screening+(
        "--bands","bands","--volume","volume","--fov","fov/fov_qc.csv","--holdout",str(holdout),
        "--lesions","inputs/lesions.csv","--edges","inputs/edges.csv","--brain","inputs/brain.csv",
        "--criteria","inputs/criteria.ini")))
    return pipeline
