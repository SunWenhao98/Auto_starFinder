# 同片 H&E 配准与空间病理候选区工作流

本目录是 AutoStarFinder 中可单独使用的 H&E 工作流。它读取已完成的 Joint-Ashlar 拼接、测序和注释，用 H&E 同片核结构对齐 refDAPI，交付配准证据、候选区和分割对象的分析用途。程序不提交上游解码，不回写源图、细胞注释或聚类。模板未放入项目数据，所有步骤初始关闭。

**先读[操作指南](docs/execution_plans/0001_261228_163425_he_operations.md)**，按需要选择入口。

| 目的 | 执行入口 | 主要产物 |
|---|---|---|
| 只看配准 | 001，`step001_through = registration` | 变换、局部检验窗口、IF 通道和配准预览数组 |
| 给新切片准备审阅材料 | 001，默认 `evidence` | 格点、核与对象支持、候选组件、FOV 和深度审计 |
| 已有复核决定与整板留出提示 | 001 直接到 `release`，或 002 复用已有证据 | `grid.csv.gz`、`objects.csv.gz`、`niche.csv.gz`、`hint_audit.csv` |
| 合并已完成样本及复核版本 | 003 | `samples.csv`、`regions.csv`、`registration.csv` |
| 显式组织新队列的留板训练 | 004 按板运行，独立选择 | 逐板训练摘要、系数、核对计数和逐样本预测 |

## 代码入口

1. [独立 INI](batch_config.he.ini) 与 [generator](generator_he_pipeline.py) 设置样本列表、启用步骤、资源、作业依赖及日志。generator 只生成可审阅的 Bash 文件。
2. [SLURM 包装脚本](slurm/) 把项目输入、数组位置与输出目录传给 [单例](run_sample.py)、[复核](review_sample.py)、[汇总](summarize_cohort.py) 和 [留板训练](heflow/molecules/holdout.py)。
3. [adapter](heflow/adapter.py) 按样本键选择配准与复核输入，组织内部步骤。[execute](heflow/execute.py) 调用各环境下的功能脚本并保存命令。[sources](heflow/sources.py) 关联发布版本与原始配准证据。
4. [registration](heflow/registration/) 负责物理尺度与图像对齐，[molecules](heflow/molecules/) 负责原始计数、光点与谱系提示，[evidence](heflow/evidence/) 负责核、视野、深度和表达证据，[pathology](heflow/pathology/) 负责候选区、边缘和对象用途。
5. [空配置模板](templates/) 与 [准备工具](tools/) 供项目生成新配置。[轻量测试](test_contracts/) 使用临时合成输入，不读项目数据，不提交调度器。

## 使用边界

- 当前适配 Olympus VSI 与五维 RGB8 ETS、Joint-Ashlar 的 2D OME-TIFF 与通道画布，以及首轮定义的 RNA、IF 和注释接口。新项目先核对格式、染色、通道和面板。仅替换样本名不能适配不同平台。
- 物理视野内的低信号、缺氧、细胞核状态与技术损失分别保留。`Necrosis`、`PAN`、`PNZ`、`LE` 均为待复核的空间区域。`niche_primary` 表示满足既定主分析条件，不能单凭这个字段判定完整活细胞或推断蛋白产量。
- 上游在相同画布更新过图像时，可使用 `image_sources.csv` 固定各通道版本。`inputs/images.csv` 记录实际读图路径，`seq.csv` 与 `atlas.csv` 的 `ref_dapi` 保留原拼接坐标来源。
- 每个项目独立维护 `config_bysample/<profile>`，运行文件与日志写入新的工作批次。数据目录的协作权限按所属项目规则验收。
