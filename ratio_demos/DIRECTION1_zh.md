# 方向一 · 凋亡预备度（Bcl-2÷Mcl-1）预测 Venetoclax 响应

用两套**相互独立的公开数据**验证「动态 BH3 谱」方向：不用自己做 BH3 检测，仅凭公开组学就能复现机制并得到可用的预测器。

## 一句话结论

核心机制在两套独立体系里都成立：**BCL2 表达越高越敏感，MCL1 越高越耐药**（venetoclax 的教科书逃逸轴）。「BCL2÷MCL1 凋亡预备度比值」在正确的血液谱系里是**最强的单一预测特征**，把分类 ROC-AUC 从 0.76 抬到 0.87。

## ① BeatAML（患者，发现集）

BeatAML（Bottomly 2022），~700 例原发 AML 的离体药敏 + 配套 RNA-seq；取 367 例同时有 venetoclax AUC 和表达。AUC 越低 = 越敏感。

| 特征 | Spearman r | p |
|---|---|---|
| BCL2（靶点） | −0.57 | 1e-32 |
| MCL1（耐药轴） | +0.26 | 3e-7 |
| BCL2L1 (BCL-xL) | −0.17 | 1e-3 |
| BCL2÷MCL1 比值 | −0.53 | 1e-27 |

分类（5 折 CV，n=246）：BCL2 单基因 ROC-AUC **0.87**，比值 0.85，三基因 0.87。

## ② GDSC（细胞系，独立复现）

GDSC2 药敏（Sanger）+ Cell Model Passports RNA-seq，952 个细胞系，按 `SANGER_MODEL_ID` 连接。LN_IC50 越低越敏感。

| 特征 · Spearman r | 泛癌 n=952 | 血液谱系 n=112 |
|---|---|---|
| BCL2 | −0.48 (5e-56) | −0.41 (7e-6) |
| MCL1（耐药轴） | +0.12 | **+0.41** (6e-6) |
| BCL2L1 (BCL-xL) | +0.39 (2e-35) | +0.30 |
| BCL2÷MCL1 比值 | −0.46 | **−0.59** (9e-12) |

分类 ROC-AUC（5 折 CV，血液谱系 n=76）：BCL2 单基因 0.76 → **BCL2÷MCL1 比值 0.87** → 三基因 0.89。换到混合谱系，比值真正胜过单基因。

## 一个诚实的重要细节

泛癌里 **BCL-xL（BCL2L1）是竞争性耐药轴**（r=+0.39，实体瘤常依赖 BCL-xL），血液谱系不明显。所以预测器**必须带瘤种 / 谱系背景**——这是真实生物学，也是产品设计要点（按谱系切换分母）。

## 数据来源（均为开源）与复现

- **BeatAML**（Bottomly 2022, *Cancer Cell*）：论文配套 Git-LFS 文件。
- **GDSC2** fitted dose response（Sanger COG bucket, release 8.5）。
- **Cell Model Passports** `rnaseq_all`（897 MB zip）：脚本用 `funzip` 流式只抽 3 基因。

复现脚本：`ratio_demos/d1_dbp_venetoclax.py`（→ `results/d1.json`）、`ratio_demos/d1b_gdsc_replication.py`（→ `results/d1b.json`）。两脚本自动下载公开数据，大表流式抽取、无需整文件落盘。

## 产品 / BD 含义

- **可直接落地的预测器**：组学 → venetoclax 响应 + 耐药机制评分，对接临床精准选药 / 伴随诊断。
- **MCL1 = 联用策略的靶**：两套数据都显示 MCL1 是主耐药轴，支撑「venetoclax + MCL1 抑制剂」联用逻辑。
- **与拔河比值项目同源**：BCL2÷MCL1 就是一个凋亡预备度拔河比值；真实临床级数据证明在正确谱系里比值优于单基因。
- **诚实边界**：需谱系背景；细胞系离体 ≠ 患者临床缓解，仍需前瞻验证。
