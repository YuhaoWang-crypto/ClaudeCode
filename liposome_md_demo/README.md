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

- **模块一**：EGCG 质心位于磷酸平面下约 0.43 nm、没食子酰基更深约 0.80 nm →
  定位在极性界面；主要氢键给体/受体为 P=O、C=O、水；载药后 SCD 升高、APL 降低
  （p < 0.01）。流水线能分辨 A/B 差异。
- **模块二**：B 组 RNA 稳定吸附（距膜 ~1.1 nm、离子对 ~15、接触持续≈1）；
  去除 DDAB 的 C 组 RNA 在 ~150 ns 内脱附至 ~3.9 nm、离子对为 0、RMSD 翻倍。
  B/C 差异显著（p < 1e-5）。
- **模块三**：pH 4.5（D）相对 pH 7.4（B）APL 由 0.51→0.59 nm²（p < 0.001）、
  膜变薄、水渗透加深、CHEMS···DDAB 离子对塌缩、EGCG 头基氢键下降 →
  与"酸促释前兆"一致。
- **模块四**：D/R_F ≈ 0.71 → 刷状构象；末端 N 高度中位数位于刷层外缘附近，
  NH₃⁺ 溶剂可及面积约为自由基团的 54% → 末端氨基充分暴露，为偶联转铁蛋白提供
  空间条件。

## Demo 能证明什么 / 不能证明什么

**能**：观测量定义与可计算性、组间对照逻辑、统计与不确定度处理、交付图表格式、
分析脚本对真实轨迹的即插即用性。可直接作为正式报告的"方法学"骨架与验收标准。

**不能**：真实的热力学/动力学数值、力场参数校验、相变与长时标行为、宏观释放
动力学（以体外 HPLC 为准）。这些必须由真正的生产采样给出。

## 目录

```
demo/
  config.py            组成、分子数、分组、常数、配色
  synth.py             合成轨迹生成器（内置地面真值物理）← 生产时替换为 MDAnalysis 读取器
  geometry.py          密度剖面、距离、Shrake–Rupley SASA 等通用算子
  stats.py             n=3 均值±SD、Flyvbjerg–Petersen 块平均、Welch t 检验
  m1_egcg_loading.py   模块一
  m2_rna_adsorption.py 模块二
  m3_acid_response.py  模块三
  m4_peg_exposure.py   模块四
  figures.py           出图（带 SYNTHETIC 水印）
run_all.py             一键运行
results/ figures/      输出
```
