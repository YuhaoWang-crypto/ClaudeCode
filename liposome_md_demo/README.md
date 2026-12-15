# 脂质体分子动力学分析 Demo（EGCG + miR-30a-5p 联合递送）

本目录是一个**可运行的分析流水线演示**，对应技术方案
《脂质体分子动力学模拟技术方案》中的四个核心科学问题。它的目的是在投入
2.4 μs 正式生产采样之前，**验证"分析方法学"本身是否成立**：每一个方案要求
的观测量是否可计算、A/B/C/D 四组对照是否能给出预期的科学读数、出图与统计
（n=3 均值±SD、块平均、t 检验）是否闭环。

> ⚠️ **关于数据来源（务必知悉）**
> 真实的 4 组 × 200 ns × 3 重复 = 2.4 μs 全原子 MD 需要 GROMACS + CHARMM-GUI
> 在 GPU 上运行数周，本环境无法产出。因此本 demo 使用**合成轨迹**
> （`demo/synth.py`，内置已知的"地面真值"物理）来驱动流水线。所有图片均带
> `SYNTHETIC DEMO` 水印。**图中的数值不是生产结果**，而是证明"分析代码能把
> 预设的物理趋势正确地测量出来"。
> 接真实轨迹时，只需把 `demo/synth.load_group()` 换成
> `MDAnalysis.Universe(topology, trajectory)` 读取器，**下游每一个分析函数都
> 无需改动**。

## 运行

```bash
pip install -r requirements.txt
python run_all.py
```

输出：`results/summary.json`、`results/metrics.csv`，以及 `figures/` 下四张图。

## 四个模块 ↔ 方案四问

| 模块 | 方案核心问题 | 组别对照 | 计算的观测量 |
|---|---|---|---|
| `m1_egcg_loading` | ① EGCG 如何稳定在膜中 | A vs B | 沿膜法向质量/数密度、插入深度（质心/没食子酰基）、取向角、与各基团的氢键占有率与寿命、SCD、APL |
| `m2_rna_adsorption` | ② DDAB 如何吸附 miRNA | B vs C | RNA–膜法向距离、最小接触距离与接触持续比、DDAB N⁺···RNA 磷酸氧离子对数、RNA Rg/RMSD、DDAB 侧向富集 |
| `m3_acid_response` | ③ 酸性环境如何改变膜结构、促释 | B vs D | 整体与分组分 APL、P-P/疏水层厚度、SCD、水渗透深度、CHEMS···DDAB 近邻对、EGCG–膜接触频率 |
| `m4_peg_exposure` | ④ PEG 末端是否充分暴露 | B（D 复核） | 接枝间距 D、Flory 半径 R_F、D/R_F 刷层判据、端到端/Rg、刷层厚度、反折比例、末端 N 高度分布、NH₃⁺ 的 SASA |

## 关键结果（合成数据，用于验证流水线）

- **模块一**：EGCG 质心位于磷平面下约 0.21 nm、没食子酰基更深约 0.44 nm、取向
  约 126° → 定位在极性界面；主要氢键给体/受体为 P=O、C=O、水；载药后 APL 轻度
  扩张、|SCD| 轻度下降（Sirk 2009 界面型多酚温和流化，p < 0.05）。
- **模块二**：B 组 RNA 稳定吸附（距膜 ~1.1 nm、**去重离子对 ~13**、接触≈100%）；
  去 DDAB 的 C 组在 ~150 ns 内脱附至 ~3.9 nm、离子对为 0、RMSD 增大。B/C 显著
  （p < 0.01）。**注**：去 DDAB 使膜电荷 −60→−90，B/C 比的是"含/不含 DDAB 配方"。
- **模块三**：pH 4.5（D）相对 pH 7.4（B），CHEMS 质子化去电荷排斥 →
  **膜收缩**：整体 APL 0.562→0.520 nm²（p < 0.01）、CHEMS 局部 Voronoi APL
  0.61→0.42（ΔAPL 最大）、P–P 膜厚 4.02→4.37 nm 增厚、水渗透加深、CHEMS···DDAB
  离子对塌缩 → Hafez–Cullis 酸促释早期前兆。
- **模块四**：D/R_F ≈ 0.74 → 刷状构象；末端 N 位于刷层外缘附近，NH₃⁺ SASA 约为
  自由基团的 54% → 末端氨基充分暴露，为偶联转铁蛋白提供空间条件。

## 真实轨迹实跑验证（GromacsAdapter 零改动）

`proof_gromacs.py` 用一段**真实 GROMACS `.gro/.xtc`**（MDAnalysis 自带的 YiiP
POPE/POPG 膜蛋白体系，43 480 原子/5 帧/276 磷脂）经 `GromacsBilayerAdapter`
读入，**不改动任何分析代码**地调用 m1–m4 所依赖的同一批算子
（`demo/voronoi.py`、`demo/geometry.py`，脚本打印其 sha256 以供核对）：

```bash
pip install MDAnalysis MDAnalysisTests
python proof_gromacs.py        # 输出 + figures/gromacs_poc.png
```

实跑结果（真实坐标，算子零改动）：Voronoi 分叶 APL 0.82/0.86 nm²、P–P 膜厚
3.68 nm、蛋白–磷脂最小距离 0.50 nm、SASA 能区分埋藏 P(0.007) 与暴露头基
(0.374 nm²)。说明"换数据源即可"：真实脂质体 `.tpr/.xtc` 就位后，差别只是体系含
EGCG/DDAB/CHEMS/RNA，可直接走完整 m1–m4。

## v2 升级（内化自参考 Demo 对比）

| 项 | v1 | v2（本版） |
|---|---|---|
| APL | 盒面积/标量近似 | **周期性 2D Voronoi**（`voronoi.py`，3×3 镜像+鞋带），整体均值=盒面积/256 自洽校验，分组分 CHEMS 收缩可见 |
| 离子对 | 原始计数 | **按 (DDAB, 核苷酸) 去重**（OP1/OP2 不重复计，方案 3.2） |
| 酸响应方向 | 膜变薄/APL 增大（反了） | **Hafez–Cullis**：质子化→收缩（APL↓、膜厚↑、\|SCD\|↑） |
| 载药方向 | 凝聚/有序 | **Sirk**：界面多酚温和流化（APL↑、\|SCD\|↓） |
| 真实轨迹接入 | 代码注释 | `TrajectoryAdapter`（`SyntheticAdapter`/`GromacsAdapter` + CHARMM36 选择式） |
| 交付形态 | 静态 PNG + 仓库 | 静态 PNG **＋ 交互式自包含 HTML**（`build_artifact.py`）＋ 两层验证策略（`STRATEGY.md`） |

交互式报告：`artifact/index.html`（纯内联、可切换均值/分重复、Voronoi 柱状图、
CSV 复制）。生成：`python build_artifact.py`。
上机路线与 128 脂质缩微 PoC：见 `STRATEGY.md`。

## Demo 能证明什么 / 不能证明什么

**能**：观测量定义与可计算性、组间对照逻辑、统计与不确定度处理、交付图表格式、
分析脚本对真实轨迹的即插即用性。可直接作为正式报告的"方法学"骨架与验收标准。

**不能**：真实的热力学/动力学数值、力场参数校验、相变与长时标行为、宏观释放
动力学（以体外 HPLC 为准）。这些必须由真正的生产采样给出。

## 目录

```
demo/
  config.py            组成、分子数、分组、常数、配色
  synth.py             合成轨迹生成器 + TrajectoryAdapter（Synthetic/Gromacs）
  geometry.py          密度剖面、距离、Shrake–Rupley SASA 等通用算子
  voronoi.py           周期性 2D Voronoi 分组分 APL（3×3 镜像 + 鞋带）
  stats.py             n=3 均值±SD、Flyvbjerg–Petersen 块平均、Welch t 检验
  m1_egcg_loading.py   模块一
  m2_rna_adsorption.py 模块二（含离子对去重）
  m3_acid_response.py  模块三（含 Voronoi APL）
  m4_peg_exposure.py   模块四
  figures.py           静态出图（带 SYNTHETIC 水印）
  artifact_template.html  交互式报告模板（内联 SVG 图）
run_all.py             一键运行分析 + 静态图
build_artifact.py      生成交互式自包含 HTML（artifact/index.html）
STRATEGY.md            两层验证策略与 128 脂质上机 PoC
results/ figures/ artifact/   输出
```
