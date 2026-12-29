# 36: IF 去背景

对一个样本的 CA9、CD144、CD31 去背景。每个体素要么保留原始灰度，要么写 0；不做减法，不平滑，不改留下的数值。

## 前置步骤

1. `31` 联合求坐标。
2. `33` 估计平场，`flat_field_pooling = tissue`（去掉跟着视野走的淡网格），`flat_field_slice_projection = mean`（要有单层平场）。
3. `32` 拼图，`ashlar_joint_mosaic_flat_field_manifest` 填 33 写出的 `profiles.csv`，`ashlar_joint_mosaic_zero_safe_blend = true`，`slice_indices` 里要有下面要拼的那一层（默认 23）。

同一 JOB 内，36 默认继承 32 的工作目录、画布模式、像素尺寸和输入前缀。分开提交时，在 36 的 JOB 中填入实际的 32 配置。直接运行时用 `--canvas_mode` 指定模式。默认 `joint` 从 31 的 summary 取画布原点和尺寸，`ref` 和 `round` 从 32 的三个 IF 标记对应的 `*_canvas.json` 读取相同的画布。

36 默认读 32 使用的平场清单。提供清单时，IF 的 DAPI、561-CA9、488-CD144、647-CD31 各需一行。程序分别核对 MIP 和单层平场与 32 留存的平场。无邻居边缘的处理宽度由清单的 `border_pixels` 决定，无法从保存的平场图反推。

已经拼好、手边没有清单的样本，自己写一份就行，列名和 `profiles.csv` 一样：`profile_tif`、`slice_profile_tif` 填拼图旁边保存的 `_flatfield.tif`、`_slice_flatfield.tif`；`border_pixels` 按各通道实际使用的值填写，`tissue` 填 254，`all` 和组织稀疏而退回 `all` 的通道留空。

## 运行

INI 的 JOB 里打开 `run_if_background = true`，由 `generator_upstream_pipeline.py` 生成提交脚本，和其他步骤一样提交。每个样本占一个整节点（默认 C64M512G，60 核）。中途停了，重新提交会接着算没算完的视野。

常用选项（INI 里都是 `if_background_` 开头）：

- `output_root`：留空写到 `<拼接目录>/if_background`；填一个目录就写到 `<目录>/<样本名>`。
- `flat_field_manifest`：平场清单，默认和 32 用同一份；留空表示平场没有暗框要另外处理。
- `positions` 只算指定视野，不拼图。使用完整的 Position 数字编号，其中任一编号不在 IF 布局内会报错。
- `settings_json`、`recalibrate`：换一份参数，或者重新测参数。

## 调用链

```text
36_if_background.sh → p36_if_background.py
    settings   样本参数：if_background/settings/<样本>.json；没有就先从这个样本自己的 24 个视野里测（calibrate.py）
    fields     每个视野连同相邻视野 512 px 的边一起判断（field.py → gate.py → look.py）
    mosaic     把各视野拼回 32 的画布（mosaic.py，用 32 的拼接和写文件函数）
```

| 文件 | 内容 |
| --- | --- |
| `source.py` | 原始图、平场、坐标在哪里 |
| `gate.py` | 去颗粒 → 局部平均 → 正常底色 → 相除 → 卡线 → 整团检查 |
| `look.py` | 复查：补回淡血管和淡 CA9，去掉细胞边和颗粒光晕 |
| `calibrate.py` | 新样本的参数：底色、每个光子的灰度、判断线、细纹理、颗粒颜色 |
| `settings/` | GBM001–031 已经测好的参数。用旧平场测的；GBM011 用 `tissue` 平场重测过，判断线最多差 1.4%，不用重测 |

`gate.py`、`look.py` 是 2026-12-24 定稿的第 5 版规则。判断线用同一套系数，乘在每个样本自己的底色上，不手调。

## 输出

```text
<输出目录>/
  <样本>_<通道>_nobg_2d.ome.tif          最大投影，8 位，画布和 32 的结果一样，可以直接叠
  <样本>_<通道>_nobg_z023_2d.ome.tif     第 23 层；留下的像素和 32 的单层图数值相同
  fields/PositionNNN/masks.npz           三维结果：留下的体素（按位压缩，三个通道）和自发荧光颗粒
  fields/PositionNNN/clean.npz           这个视野的最大投影和第 23 层
  logs/                                  每个视野、每张图的日志
```

读三维结果：

```python
data = np.load("masks.npz")
shape = tuple(data["shape"])
kept = np.unpackbits(data["561-CA9"], count=np.prod(shape)).reshape(shape).astype(bool)
clean = np.where(kept, raw, 0)
```

## 和 2026-12-26 那批结果的差别

GBM001–031 现有的结果是用旧平场判断、用 `tissue` 平场拼合的。用这一步重跑，判断也换成 `tissue` 平场，整张图看起来一样，但卡在判断线附近的块会变。GBM011 整片重跑，最大投影上：

| 通道 | 保留面积 | 原来留下的还在 |
| --- | --- | --- |
| 561-CA9 | +0.7% | 96% |
| 488-CD144 | −2.8% | 87% |
| 647-CD31 | −3.6% | 85% |

所以同一批样本要么都用现有结果，要么都重跑，不要混用。

## 已知限制

- 当前使用未旋转、连续存储的 `uint8` IF 堆栈，视野为 2048 × 2048，XY 采样间隔 0.142 µm，Z 步长 0.3386 µm。`pixel_size_um` 仅用于 OME 元数据，修改它不会改变判定规则的物理尺度。其他采样条件需重新验证。
- 第 4–7 批（GBM010–028）的 CD31 底色重，淡血管会丢或断开；看血管形态以 CD144 为准。
- 规则是按这三个标记写的，换标记要重新验证。
- 留下的像素里仍含那里的底色，比较亮度时要注意。
