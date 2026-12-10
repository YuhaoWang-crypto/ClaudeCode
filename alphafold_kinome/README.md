# AlphaFold Kinome (AFK) 学习与使用笔记

> Basu, Zielinski, Assael, Curran … Nurse & Kohli. *Structure-based prediction of kinase signalling across evolution* (Google DeepMind × Francis Crick Institute, 2026-12 预印本)

## 1. 它是什么

- **任务**：预测 **激酶–底物–位点** 关系，即“哪个激酶磷酸化哪个蛋白的哪个 Ser/Thr”（**不含 Tyr**）。
- **背景**：人和模式生物中，95% 以上已观测到的 Ser/Thr 磷酸位点不知道上游激酶。传统方法（如 Kinase Library PSSM）只看短肽 motif，假设各位置相互独立，也没有可靠性评分。
- **架构**：
  - 以 **AlphaFold 3** 为基础。AF3 trunk 冻结，每层加 **LoRA** 适配器。
  - 输入为激酶全长、底物全长，外加固定的 Mg²⁺ 和 ADP 辅因子。推理时以位点为中心裁剪到 768 token，保留位点 ±7 个残基。
  - 共 16 个“激酶–底物”预测头，训练时由 router 选其中 4 个，推理时 16 个全用。每个头把界面注意力和位点局部窗口结合起来。
  - 推理时**不生成 3D 结构**，只输入序列，所以能扫完整个蛋白组。
- **输出**：
  - `P(k,s)`：激酶 k 磷酸化位点 s 的校准后概率。
  - `ETD@10(s)`：位点级可信度，表示 top-10 候选激酶中预期有多少个是真的。
  - 可信度分 5 档：Very High (≥2.75) / High (≥2.25) / Medium (≥1.75) / Low (≥1.25) / Very Low (<1.25，即弃权)。阈值取自人类数据，其他物种另有阈值。
- **规模**：覆盖人、小鼠、果蝇、线虫、酿酒酵母、裂殖酵母 6 个物种，共 548,045 个位点、1,303 个激酶、1.5 亿对预测。

## 2. 能不能“安装运行模型”？—— 现在不能

论文 Resource availability 原文：

> "Complete methodological details, along with code and model weights, will be made available upon final peer-reviewed publication."

也就是说，**模型代码和权重要等论文正式发表后才放出**。目前公开的只有**预计算好的预测结果**，已整合进 AlphaFold DB（https://alphafold.ebi.ac.uk/）。
即使以后放出，它也基于 AF3。AF3 权重需要向 DeepMind 申请，跑起来还需要 A100/H100 级别的 GPU，可以参考 AF3 的部署方式。

## 3. 现在能做的：通过 AlphaFold DB API 查询全部预测

AlphaFold DB 新增了以下端点（完整接口见 https://alphafold.ebi.ac.uk/api/openapi.json ）：

| 端点 | 用途 |
|---|---|
| `GET /api/kinase-annotations/{底物UniProt}?residue=&confidence_threshold=` | 查某个底物（或某个位点）的预测上游激酶 |
| `GET /api/kinase-substrates/{激酶UniProt}?kinase_score_rank=&limit=&offset=` | 查某个激酶的预测底物，支持分页 |
| `POST /api/kinase-substrates`（body 为激酶 accession 列表） | 批量查询多个激酶 |
| `GET /api/kinase-summary/{激酶UniProt}` | 查激酶的元数据 |
| `POST /api/phosphorylation-sites`（body 为 accession 列表） | 查蛋白的预测磷酸位点和 ETD 分数 |

`afk.py` 是对这些端点的封装，**只用 Python 标准库，无需安装任何依赖**：

```bash
python afk.py site    P04637 15                # TP53 S15 的上游激酶
python afk.py protein P04637 --top 1 --min-tier "very high"
python afk.py kinase  Q13315 --rank 1 --limit 20             # ATM 排第 1 的底物位点
python afk.py kinase  Q13315 --rank 1 --all --csv atm.csv    # 全部导出为 CSV
python afk.py sites   P04637 P38398
```

也可以在 Python 里直接调用：`from afk import kinase_annotations, kinase_substrates_all`。

注意：`kinase-substrates` 不加 `--rank` 时，会返回该激酶对**所有**底物的打分（人类约 1.27 万个蛋白）。如果只想要“该激酶是主要候选”的位点，用 `--rank N` 筛选（该激酶在所有激酶中排前 N），并配合 `--min-tier`。

### 实测结果（2026-12-10）：用 TP53 做合理性检查

| 位点 | AFK top-1 | 已知激酶 |
|---|---|---|
| S15 | ATM（第 2、3 名为 ATR、DNA-PK），Very High | ATM/ATR/DNA-PK ✔ |
| S20 | CHEK1 | CHK1/CHK2 ✔ |
| S37 | ATR | ATR/DNA-PK ✔ |
| S46 | MAPK14 (p38α) | p38/HIPK2/DYRK2 ✔ |

ATM 作为 top-1 激酶的位点共 5,906 个，全量分页导出约 16 秒。

## 4. 许可

AlphaFold Kinome 数据采用 **CC BY-NC 4.0**，**禁止商业使用**。AlphaFold DB 中的其他数据为 CC BY 4.0。
