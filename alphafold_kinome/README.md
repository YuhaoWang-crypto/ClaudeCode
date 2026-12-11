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

## 5. 注释你自己的磷酸化蛋白组数据：`annotate.py`

```bash
pip install pandas matplotlib openpyxl      # openpyxl 只在读 xlsx 时需要
python annotate.py "Phospho (STY)Sites.txt" --fc-col "log2FC" --out results/
```

**自动识别以下输入格式**：
- MaxQuant `Phospho (STY)Sites.txt`：自动去掉 REV/CON，并按 Localization prob ≥ 0.75 过滤
- Spectronaut：`PTM.CollapseKey`，或 `PG.UniProtIds` + `PTM.SiteAA` + `PTM.SiteLocation`
- DIA-NN site report：`Protein` + `Residue` + `Site`
- 任意表中形如 `P04637_S15`、`sp|P04637|P53_HUMAN_S15`、`P04637;S15` 的位点 ID 列

如果识别不了，可以手动指定列：`--site-col`，或 `--protein-col` + `--pos-col` [`--aa-col`]。

**输出**（写到 `--out` 指定的目录）：

| 文件 | 内容 |
|---|---|
| `annotated.tsv` | 原表全部列，加上 AFK_status、AFK_ETD10、AFK_tier、top-3 激酶及其 P，以及 top-10 激酶串 |
| `site_kinase_long.tsv` | 长表：每个位点 × top-10 激酶 |
| `kinase_summary.tsv` | 在测到的位点中，各激酶作为 top-1 / top-K 候选的次数 |
| `ksea.tsv` / `ksea.png` | 给了 `--fc-col` 才会生成。用 AFK 指派的底物集做 KSEA z-score（Casado 2013），并做 BH 校正 |
| `summary.md` | 汇总报告 |

KSEA 底物集的定义：激酶在该位点的排名 ≤ `--ksea-topk`（默认 3），且位点可信度 ≥ `--ksea-min-tier`（默认 medium）。每个激酶至少要有 `--ksea-min-sub` 个位点（默认 5）。
查询结果缓存在 `~/.cache/afk/sites.sqlite`，重复运行不会重新联网。并行 8 线程时速度约 30 位点/秒，1 万个位点约 6 分钟。
同一位点出现多行时（例如不同 multiplicity），计算 KSEA 前会对 FC 取平均。

注意事项：
- AFK 不覆盖 Tyr 位点，这类行会被标记出来。
- 非经典异构体（如 `Q9H4X1-2`）直接按原 accession 查询，AFK 对部分异构体有预测。
- 如果 AFK 返回的残基和输入不一致，标记为 `residue mismatch`，通常是编号体系不同。

### 阳性对照（`make_demo.py` 生成的模拟数据，FC 为人为设定）
模拟场景是 DNA 损伤加 AKT 抑制：19 个文献 ATM/ATR 位点上调，11 个 AKT 位点下调，另有约 780 个背景位点。
KSEA 结果：**ATM (z=+6.5)、ATR (+6.0)、PRKDC (+4.3)** 上调，**AKT2 (−5.9)、AKT3、SGK1、AKT1 (−4.7)** 下调，FDR 均 < 1e-3。其他激酶的 FDR 都 > 0.4。结果见 `demo/results/`。

## 6. 真实数据盲测（Hijazi 2020，MCF-7 + 6 种激酶抑制剂）

详见 `validation/hijazi2020/RESULTS.md`。一句话总结：**MEK→ERK、CDK1/2/9→CDK1/2 能找回，而且比 PhosphoSitePlus 更好或相当；PI3K/AKT→AKT 和 CDK4/6 找不回，PhosphoSitePlus 在这几项上更好；所有结果都没有达到 FDR 显著**。
根据这次盲测，默认设置改为 `--ksea-topk 1`，并新增 `--fc-clip`、`--ksea-stat rank` 两个选项。FC 重尾时程序会自动给出警告。
实际使用时，建议把 AFK 和 PhosphoSitePlus/OmniPath 等文献底物集**互补使用**：AFK 用来覆盖文献没有记载的位点和激酶，文献底物集用来检验经典通路。

## 7. 与 PhosphoSitePlus 结合：`--ksea-sets kinase-fill`

```bash
python annotate.py sites.tsv --fc-col log2FC --fc-clip 2 --ksea-sets union
```

- `afk`（默认）：只用 AFK 底物集。
- `psp`：只用 PhosphoSitePlus 底物集。数据首次运行时经 OmniPath 自动下载并缓存，仅限人类数据。
- `kinase-fill`：某个激酶在你的数据里有 ≥ `--ksea-min-sub` 个 PSP 位点时用 PSP，其余激酶用 AFK 补位。`ksea.tsv` 中的 `set_source` 列会标明每个激酶的底物集来自哪里。

在 Hijazi 基准上对比了 6 种结合方式，**激酶级补位最好**。它的准确度与仅用 PSP 持平、略好，可检验的激酶从 28 个增加到 72 个。并集等直接混合的方式反而更差。详见 `validation/hijazi2020/RESULTS.md` 第二轮。
PSP 数据许可为 CC BY-NC-SA 3.0，仅限学术用途。

### 更新（第三轮，benchmarKIN 295 个扰动实验–靶点对）
在更大的基准上，**并集 `--ksea-sets union` 是最佳的结合方式**，推翻了第二轮基于 6 个比较得出的"激酶级补位"推荐。
- 覆盖率：PSP 单独为 55%，并集为 77%。
- 平均百分位：PSP 为 0.371，并集为 0.309。
- 只看 PSP 能检验的靶点，并集也有 21/30 个靶点精度更高（p = 0.004）。
- 对 PSP 无法检验的靶点，并集能检验 63/132 对，其中 43 对好于随机（p = 0.003）。
单独使用时，AFK 与 PSP 精度相当。详见 `validation/benchmarkin/RESULTS.md`。
