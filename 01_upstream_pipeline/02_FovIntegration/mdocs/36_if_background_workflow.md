# 36: IF 去背景

对一个样本的 CA9、CD144、CD31 去背景。每个体素要么保留原始灰度，要么写 0；不做减法，不平滑，不改留下的数值。

## 前置步骤

1. `31` 联合求坐标。
2. `33` 估计平场，`flat_field_pooling = tissue`（去掉跟着视野走的淡网格），`flat_field_slice_projection = mean`（要有单层平场）。
3. `32` 拼图，`ashlar_joint_mosaic_flat_field_manifest` 填 33 写出的 `profiles.csv`，`ashlar_joint_mosaic_zero_safe_blend = true`，`slice_indices` 里要有下面要拼的那一层（默认 23）。

36 默认读 32 用的那份平场清单，判断和拼合都用同一份平场，没有邻居的那一侧也按 32 的办法处理（清单里的 `border_pixels`）。清单和拼图对不上会报错。

已经拼好、手边没有清单的样本，自己写一份就行，列名和 `profiles.csv` 一样：`profile_tif`、`slice_profile_tif` 填拼图旁边保存的 `_flatfield.tif`、`_slice_flatfield.tif`；`border_pixels`，用 `tissue` 估的平场填 254，用 `all` 估的留空。

## 运行

INI 的 JOB 里打开 `run_if_background = true`，由 `generator_upstream_pipeline.py` 生成提交脚本，和其他步骤一样提交。每个样本占一个整节点（默认 C64M512G，60 核）。中途停了，重新提交会接着算没算完的视野。

常用选项（INI 里都是 `if_background_` 开头）：

- `output_root`：留空写到 `<拼接目录>/if_background`；填一个目录就写到 `<目录>/<样本名>`。
- `flat_field_manifest`：平场清单，默认和 32 用同一份；留空表示平场没有暗框要另外处理。
- `positions`：只算指定的几个视野，不拼图。新样本可以先这样看一眼。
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

- 第 4–7 批（GBM010–028）的 CD31 底色重，淡血管会丢或断开；看血管形态以 CD144 为准。
- 规则是按这三个标记写的，换标记要重新验证。
- 留下的像素里仍含那里的底色，比较亮度时要注意。
