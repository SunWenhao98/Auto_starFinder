# 31–32: Joint ref / IF / seqE Stitching

本流程用各轮 DAPI 联合求解 FOV 位置，再把位置与轮次变换用于该轮全部通道。ref、IF、seqE 保留各自的 FOV 清单，最终输出同一原点、尺寸与方向的画布，可直接叠加。

`30` 是可单独使用的单轮 MST/LSQ 拼接；`31` 复用其求解器，但不要求先执行 `30`。`32` 只按已求出的几何关系出图，不重新配准蛋白或 seqE 信号。

## 输入与准备

三轮需要各自的DAPI tile目录和对应的名义TileConfiguration。31求解器本身保留独立FOV/config输入能力，不要求三轮同名、同数量，也不先取交集。标准共享准备仍按11b→12执行：11b布局各轮全部原始FOV，12按参考轮生成方法根initial，并在建立链接时核对各轮均包含其中要求的Position；缺少必需FOV时停止，额外moving FOV允许且保留布局。读取器按config选图，额外FOV不会自动进入共享config的求解；如需纳入，显式提供该轮独立config。MAF的物理Position身份与样本offset在准备时核对，不能用过滤后的细胞矩阵清单替代原始拍摄清单。

推荐在新的stitching workdir内使用以下实体子目录；11b准备通道布局，12生成初始配置及其链接，31/32读取这些输入：

```text
new_joint_workdir/
  TileConfiguration.initial.txt    # 本方法运行一次12的名义坐标
  tile_summary.csv
  ref/raw-refDAPI/                  # 参考轮 ch03
  ref/TileConfiguration.initial.txt -> ../TileConfiguration.initial.txt
  ref/tile_summary.csv -> ../tile_summary.csv
  IF/raw-DAPI/                     # IF ch03
  IF/raw-561-CA9/                   # IF ch00
  IF/raw-488-CD144/                 # IF ch01
  IF/raw-647-CD31/                  # IF ch02
  IF/TileConfiguration.initial.txt -> ../TileConfiguration.initial.txt
  IF/tile_summary.csv -> ../tile_summary.csv
  seqE/raw-DAPI/                   # round011 ch03
  seqE/raw-647-GCnt/                # round011 ch00
  seqE/raw-561-GTrb/                # round011 ch01
  seqE/TileConfiguration.initial.txt -> ../TileConfiguration.initial.txt
  seqE/tile_summary.csv -> ../tile_summary.csv
```

`11b`的IF和seqE模式都会生成 `raw-DAPI`，因此两轮使用独立子目录。三轮布局通过11b的轮次清单准备；12读取参考DAPI、在本方法根计算一次名义坐标，复用同一清单在成功后创建各轮相对链接。其它方法独立运行自己的12，不跨方法共享；其它轮次任务不重复启用12。名义summary与布局图、preflight也只计算一次。保留原始位深时，准备与出图都选择 `preserve`；已转为uint8的输入无法通过后续转回uint16恢复精度。

每通道 TIFF 按二维 `Y,X` 或灰度堆栈 `Z,Y,X` 读取。31 通过 30 的 reader 使用 `tifffile.imread()`，32 同样直接读取 TIFF，3/4 页堆栈不会再经过 skimage 的自动换轴。普通多页 TIFF 的 `QYX` 元数据沿用本流程的 Z 页堆栈语义；配准使用 MIP，指定层与 stack 按 Z 选择。

## 实际调用链与算法

```text
各轮布局和名义 config → 31 wrapper → p31 → p30.MSTEdgeAligner
                                         ↓
                          三份联合 config + summary
                                         ↓
                       32 wrapper → p32 → 八个单通道 MIP mosaic
```

1. **读入与节点对应**：每轮分别读取 MIP，按 ref、IF、seqE 连接节点索引。轮内文件名必须唯一；不同轮允许出现同名 FOV。当前 Ashlar 配准使用一个共享 tile XY 尺寸，因此不同轮尺寸不同时明确失败。
2. **粗定位**：三轮名义坐标放在同一低分辨率画布，缩小 16 倍；按各轮实际覆盖范围建立 mask，使用 masked normalized cross-correlation 得到 IF、seqE 相对 ref 的粗平移；平滑在有效覆盖边界按权重归一化，避免把缺失 FOV 当成暗信号。此处沿用 scikit-image 0.26 的默认最小重叠比例 0.3。粗平移用于发现实际重叠的邻居，不要求同编号 FOV 之间有重叠。
3. **一次联合问题**：以矩形真实交叠建立候选边，包含位置完全重合的跨轮 tile。ref–ref、IF–IF、seqE–seqE 和各跨轮边共同进入 MST、一致性/环路复核及加权 LSQ。三轮并非两次独立的 ref–moving 求解。
4. **分别估计几何变换**：从第一遍各轮内部边求得未旋转布局，固定这些布局；利用 ref 与每个 moving 的实测跨轮边拟合相似变换。IF、seqE 分别估计旋转和尺度。默认旋转阈值 10 mdeg，超过阈值时绕 tile 中心按拟合的相似变换重采样；所有轮随后再次联合求解。最多三次重采样复求解，变化小于 1 mdeg 时停止，summary 记录收敛状态。小于旋转阈值时不会单独因尺度差异而重采样。
5. **有效连接与输出**：相似变换必须有可辨识的实测边；最终每个 moving 连通分量必须通过实测跨轮边到达 ref，不能仅靠猜测跨轮边判为成功。轮内低纹理 tile 可沿用名义布局 fallback，需结合边表人工复核。最终配置保留 0.01 px 精度，全部输出坐标的外包范围确定共同画布。

当前不是非刚性配准，也不保证任意大旋转、弱 DAPI 或完全无重叠样本可成功。每个 moving 的相似变换仍需与 ref 的有效直接匹配。三轮联合会影响 ref 的最终位置，和旧双轮结果不是同一个可直接互换的坐标版本。

## 共同画布与输出

默认的 `canvas_mode=joint` 为各轮共用输出画布：

```text
canvas_pixel_yx = joint_coordinate_yx - canvas_origin_yx
canvas_shape_yx = ceil(max(all_tile_positions + tile_size) - canvas_origin_yx)
```

`p32` 从新 summary 读取共同原点、尺寸、`rotate90` 与 `rounds[round_name].tile_transform`。先按记录的方向旋转 tile，再应用该轮变换，最后放入共同画布。MIP、指定 Z 切片和既有 stack 分支均沿用这个 XY 画布。缺少某轮覆盖的位置为空白，不裁掉该轮以外的视野。

| 输出 | 含义 |
|---|---|
| `TileConfiguration.registered.round001.AshlarJoint.txt` | ref 全部 FOV 的联合坐标 |
| `TileConfiguration.registered.IF.AshlarJoint.txt` | IF 全部 FOV 的联合坐标 |
| `TileConfiguration.registered.round011.AshlarJoint.txt` | seqE 全部 FOV 的联合坐标，启用 seqE 时生成 |
| `<prefix>_summary.json` | 各轮输入、配置、变换、收敛状态、共同画布与边组残差 |
| `<prefix>_coordinates.csv`、`_<round>_coordinates.csv` | 联合及各轮位置；行键是 round + filename |
| `<prefix>_if_fov_shifts.csv`、`_seqe_fov_shifts.csv` | 同名 ref 对照及各自名义位置的偏移；无同名 ref 时 `has_matching_ref=false`、对应参考坐标为空，不删除该 FOV |
| `<prefix>_edge_alignment.csv`、可选 `_pass1_edge_alignment.csv` | 最终及首遍实测边、筛选状态与 LSQ 残差 |

同名 FOV 偏移表是位置诊断，经过旋转的图像需要同时应用 tile transform，不能把该表当作旧逐 FOV 纯平移流程的直接替代。

32 输出参考 DAPI 一通道、IF 四通道、seqE 三通道，共八通道。前缀分别为 `<prefix>_refDAPI`、`<prefix>_<IF channel>`、`<prefix>_seqE_<seqE channel>`；IF DAPI 与 seqE DAPI 不会撞名。seqE 的拼接通道固定为 647-GCnt、561-GTrb、DAPI；原始 ch02=Padlayer 与 11a 四项 panel 保留，拼接不处理占位通道。

本批正式图像使用 `*_2d.ome.tif` MIP 金字塔图，`make_3d=false`、`slice_indices=`。35 分别打包 IF 四通道和 seqE 三通道 MIP，输出二维多通道 OME-TIFF 和叠加 PNG。已有 C 路线三轮共画布能力保留，但展示只要求各轮内部通道匹配；不增加完整 3D 叠加或 Z 位移补偿验收。

写入前检查本次目标路径，已有结果直接失败；不提供覆盖开关。输入与输出可同属 workdir，重复计算应换新的工作目录或完整输出名，不能删除旧文件后冒充续跑。

## 33 平场估计与 32 出图选项

`33_estimate_flat_field.sh` 支持独立运行，也可在 INI 通过 `run_estimate_flat_field` 启用。配置提供 `flat_field_input_manifest`、`flat_field_output_dir`、`flat_field_pooling` 和 `flat_field_sigma`，同一 JOB 启用 32 时，生成器为 32 建立依赖。输入 CSV 每行对应一个已选 FOV 的单通道原始 TIFF，包含 `round,channel,source_tiff`。`round` 使用 `ref`、`IF` 或 `seqE`，例如 `IF,647-CD31,/path/to/tile.tif`。仅把同一采集设置下可共用校正的影像列在同一份清单中，实际参考轮（如 round001 和 round005）使用各自的校准集。

33 逐 FOV 做 MIP，按轮次和通道合并均值，经高斯平滑后写出均值为 1 的二维 profile 和 `profiles.csv`。`--output_dir` 指向新的项目目录。32 使用下面的可选设置；没有分配 profile 的通道沿用原始灰度。相对 `profile_tif` 路径以清单目录为基准。

```ini
ashlar_joint_mosaic_flat_field_manifest = /absolute/path/profiles.csv
ashlar_joint_mosaic_blend_rounding = false
ashlar_joint_mosaic_zero_safe_blend = false
ashlar_joint_mosaic_canvas_mode = joint
```

平场在传感器 XY 方向应用，随后才旋转和重放轮次变换。每个校正通道的输出前缀旁保存实际使用的 `_flatfield.tif`。`p32` 的 `--flat_field auto` 从当前 config 实际消费的 FOV 估计，供同样本诊断。

单层图和 3D 堆栈可以另用一份平场。设 `flat_field_slice_projection = mean`（即 33 的 `--slice_projection mean`）后，33 还会对每个 FOV 沿 z 取平均，按同样方式合并、平滑，写到 `mean_projection/<round>/<channel>.tif`，并在 `profiles.csv` 增加 `slice_profile_tif` 列。32 读到这一列，就用它校正指定切片和 3D 输出，MIP 仍用 `profile_tif`；输出前缀旁另存 `_slice_flatfield.tif`。原因是稀疏通道的 MIP 每个像素只取最亮的一层，亮的地方和暗的地方差别被压小，估出的平场偏平，拿来校正单层图会校不够；沿 z 的平均值跟照明强度成正比，更接近单层图实际受到的照明。默认 `none` 保持原做法，切片和 3D 也用 MIP 平场；该列为空的通道同样沿用 `profile_tif`。直接调用 `p32` 时用 `--slice_flat_field`：`same`（默认，与 `--flat_field` 相同）、`none`、`auto`（从当前 config 的 FOV 沿 z 平均估计）或 TIFF 路径。

拼图里留有跟着视野走的淡网格（视野边上暗一圈，或每个视野都从一侧到另一侧慢慢变亮）时，设 `flat_field_pooling = tissue`（33 的 `--pooling tissue`）。网格来自平场本身不准，原因有三个：

- 默认的 `all` 把所有像素直接平均，切片外的空玻璃和组织的疏密也算了进去，平场带上了切片的摆放形状，每个视野都会朝一侧变亮。
- 相邻视野的重叠区多曝光一次，被漂白得更暗，每个视野靠邻居的边上有一圈暗框，内边界很陡（2048 px 的 Leica 视野、重叠约 202 px 时，框宽最多约 240 px）。σ=64 的平滑把这条边抹开，框的内侧就留下一条线。
- 切片外缘没有邻居的那一侧没有被漂白，也一起平均，框就估浅了。

`tissue` 只统计有组织的小块，每个视野先除以自己的亮度，过亮的点封顶，各视野之间去掉最高和最低各 15 % 再平均，平滑默认 σ=4；没有邻居的那一侧，最外 254 px 不参与统计。`flat_field_sigma` 留空就用各自的默认值（`all` 为 64，`tissue` 为 4）。

用 `tissue` 时清单要多一列 `joint_summary`，填 31 写出的 `<prefix>_summary.json`，33 从中读取该轮各视野的位置，判断哪一侧没有邻居。`source_tiff` 填拼接目录里的 tile（如 `IF/raw-647-CD31/Position001.tif`），文件名要跟 summary 对得上。`profiles.csv` 会多一列 `border_pixels`，32 读到后，没有邻居的那一侧不再按暗框去提亮，改用框内侧的平场值；直接调用 `p32` 时用 `--flat_field_border 254`。输出前缀旁保存的 `_flatfield.tif` 仍是未改动的平场。

`flat_field_slice_planes`（`--slice_planes`）限定沿 z 平均用哪几层。只出第 23 层时，`21-25` 比全部 45 层平均略准；信号很弱的通道 5 层不够亮，留空用全部层更稳。

2026-12-25 用 GBM006、008、021、027 的 647-CD31 比较过，网格的起伏（把所有视野叠在一起平均，看一侧到另一侧的亮度差）MIP 从 2.7–16.3 % 降到 0.8–1.6 %，第 23 层从 6.0–18.9 % 降到 1.0–5.8 %；同一张图上随机取位置，起伏本来就有 1–2 %（MIP）和 2–5 %（第 23 层）。信号较暗的 GBM006 和 008，第 23 层上下方向比随机位置还略高 1–2 %。其他通道用 GBM027 核对过平场：相邻视野的重叠处拍的是同一块组织，校正后两边应当一样亮，亮度比用原平场是 0.89–0.97，用 `tissue` 是 0.99–1.05（IF 四个通道、参考轮和 seqE 的 DAPI）；整张拼图还没有逐一看。

点状、稀疏的通道（如 GBM027 seqE 的 561-GTrb 和 647-GCnt）组织块太少，传感器上有的位置不到 10 个视野可用，33 会对该通道的 MIP 和单层平场一起退回 `all`，固定采用 σ=64（即使显式指定了其他 σ），实际值随 `WARNING` 写入日志，`border_pixels` 留空，不影响清单里的其他通道。

`all` 仍是默认，结果跟原来逐像素相同；`p32` 的 `--flat_field auto` 也仍按 `all` 估计。

融合取整可单独打开，用于整数重叠区域的舍入对照。轮次旋转后的重采样和 `output_format` 的位深转换都四舍五入，不截断。

`zero_safe_blend` 用于稀疏通道单层图在 tile 重叠处出现的亮网格。Ashlar 自带的融合（`utils.pastefunc_blend`）把 0 当作“没有数据”：画布上为 0 的像素算作还没有 tile 贴过，新 tile 里为 0 的像素和紧挨着它们的一圈像素都保留画布原有的值。这是 Ashlar 为兼容旋转等校正留下的 0 边框而设的临时办法。单层图里真实测到的 0 很多，重叠区因而比只有一张 tile 的区域更满、更亮；MIP 里几乎没有 0，所以看不出来。打开后改用 p32 自己的融合：渐变权重与 Ashlar 相同，但另记一张覆盖图，哪些像素已被前面的 tile 贴过以它为准，0 按测量值处理；融合结果四舍五入，不必再开 `blend_rounding`。轮次旋转留下的无数据边框改用最近的像素填充，不再置 0。覆盖图每个画布像素占 1 字节。tile 里没有 0 时，结果与 Ashlar 原融合加取整逐像素相同。

`canvas_mode=ref` 使用已求解的参考轮外包范围，仍重放各轮 tile 变换。超出 ref 画布的 moving 区域会裁掉。

`canvas_mode=round` 使用当前轮次的外包范围。外包原点取该轮已求解的 FOV 左上位置最小值，画布尺寸为 `ceil(最大位置 - 最小位置 + tile_size_yx)`。每轮沿用联合求解的 XY 坐标、旋转和 tile 变换，因此可保留超出 ref 的覆盖。同轮所有通道的 MIP 和指定切片共用该画布。使用 `ref` 或 `round` 时，每通道的 `_canvas.json` 记录其在公共 XY 坐标系中的原点和尺寸。

新的展示入口为 `35_prepare_mosaic_display.sh`，日志写在 `logs035_mosaic_display`。旧配置引用的 `33_prepare_mosaic_display.sh` 仍可转发至 35，保留历史日志目录。

## 三轮配置示例

以下为完整批配置中需要调整的项，不是可独立提交的完整 INI。先准备三轮输入，再生成 31 → 32 的任务链；不要把本示例指向已有生产输出目录。

```ini
run_prepare_layout = true
run_prepare_tile_config = true
prepare_layout_stitching_workdir = new_joint_workdir
prepare_layout_round_manifest = /absolute/path/round_layout.csv
prepare_tile_config_stitching_workdir = new_joint_workdir
prepare_tile_config_source_channel_dir = ref/raw-refDAPI
prepare_tile_config_output_config = TileConfiguration.initial.txt
run_ashlar_joint_stitch = true
run_ashlar_joint_mosaic = true
ashlar_joint_stitch_stitching_workdir = new_joint_workdir
ashlar_joint_stitch_ref_channel_dir = ref/raw-refDAPI
ashlar_joint_stitch_if_channel_dir = IF/raw-DAPI
ashlar_joint_stitch_input_config = ref/TileConfiguration.initial.txt
ashlar_joint_stitch_if_input_config = IF/TileConfiguration.initial.txt
ashlar_joint_stitch_seqe_channel_dir = seqE/raw-DAPI
ashlar_joint_stitch_seqe_input_config = seqE/TileConfiguration.initial.txt
ashlar_joint_stitch_output_ref_config = TileConfiguration.registered.round001.AshlarJoint.txt
ashlar_joint_stitch_output_if_config = TileConfiguration.registered.IF.AshlarJoint.txt
ashlar_joint_stitch_output_seqe_config = TileConfiguration.registered.round011.AshlarJoint.txt
ashlar_joint_stitch_output_prefix = joint_round001-IF-round011

ashlar_joint_mosaic_stitching_workdir = new_joint_workdir
ashlar_joint_mosaic_channel_mode = LeicaIF
ashlar_joint_mosaic_channel_dir_prefix = IF/raw-
ashlar_joint_mosaic_input_config = TileConfiguration.registered.IF.AshlarJoint.txt
ashlar_joint_mosaic_ref_channel_dir = ref/raw-refDAPI
ashlar_joint_mosaic_ref_input_config = TileConfiguration.registered.round001.AshlarJoint.txt
ashlar_joint_mosaic_seqe_channel_dir_prefix = seqE/raw-
ashlar_joint_mosaic_seqe_input_config = TileConfiguration.registered.round011.AshlarJoint.txt
ashlar_joint_mosaic_tile_transform_json = joint_round001-IF-round011_summary.json
ashlar_joint_mosaic_stitch_result_dirname = stitching_results
ashlar_joint_mosaic_output_prefix = stitched_joint
ashlar_joint_mosaic_output_format = preserve
ashlar_joint_mosaic_make_3d = false
ashlar_joint_mosaic_slice_indices =
```

wrapper 主通道组始终对应 31 的 IF/moving 角色；`channel_mode` 只选择通道名称，因此旧双轮中将 seqE 当作 moving 的调用也保持此语义。新增 seqE 前缀才启用第三轮。未设置 seqE 输入时，31 保留两轮调用能力；IF 未另给 config 时仍使用参考 config。新生成的两轮 summary 也采用共同画布。32 仍可读取旧 summary：ref 不应用 IF 变换，IF 使用旧变换，两轮保留旧式独立画布；旧 summary 不可用于 seqE。不传 summary 时保留直接拼图的独立画布行为，不能宣称可直接叠加。

新三轮结果若用于reads整合，`cellreads_registration_if_dirname` 指向方法根，`cellreads_registered_tile_config` 采用本次 `TileConfiguration.registered.round001.AshlarJoint.txt` 及对应画布原点。参考轮改变时同步修改文件名，例如round005参考写为 `TileConfiguration.registered.round005.AshlarJoint.txt`。不能把新图像直接套在旧矩阵坐标上；本次代码扩展不重跑 reads 整合。

## 验证范围与历史记录

当前测试入口：`test_contracts/test_joint_stitching_contracts.py`（wrapper / generator）、`test_contracts/test_ashlar_tiff_readers.py`（真实灰度 TIFF reader）和 `test_contracts/test_joint_three_round_contracts.py`（真实合成 TIFF / CLI）。真实 reader / CLI 契约需激活 ashlar 环境以设置 Java，并在计算节点运行。reader 契约覆盖二维及 3/4/5/45 层、非正方形宽高、原位深、MIP/指定层/stack 像素和旋转。三轮 CLI 契约保留独立 FOV 清单、已知平移、小旋转、共同画布、实际地标、缺乏匹配失败及防覆盖检查，并增加 3 页堆栈案例，核对真实相对坐标、独立计算的画布范围和三轮地标叠加。测试使用 Ashlar 1.20.0；行为依据实际安装的 `ashlar/reg.py`，可对照[官方 v1.20.0 源码](https://github.com/labsyspharm/ashlar/blob/v1.20.0/ashlar/reg.py)。2026-11-19：9 项 wrapper/generator 契约通过；合成作业 5242827 的 3 项真实 TIFF 行为契约全部通过（18 秒、4 CPU 配额、计算线程 1）。首轮不同覆盖测试曾失败，定位并修正粗配准覆盖边界偏差后重测通过；未通过放宽坐标误差容限处理。诊断日志保存在项目 `02_Upstream/04_stitching/submit011_261123_205624_stitching_dev_validation/0001_261119_002916_joint_three_round_contracts/`。合成测试通过不等于 GBM 三轮真实数据已验收。

保留原说明中的历史事实：2026-10 的双轮版本曾记录 GBM001–016 连通、跨轮残差中位数 0.18–0.37 px，GBM006–009 约 1 px；GBM001/002 旋转约 −1.35°，GBM003–009、015 约 26–58 mdeg。旧说明还记录不同实现间绝对尺度最多约 60 ppm、跨轮整体平移约 0.3 px 的差异。这些是旧双轮版本的自洽性记录，本次未独立复算，也不能作为新三轮版本或生物学正确性的验收证据。
