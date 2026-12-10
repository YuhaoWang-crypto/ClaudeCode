# 真实数据盲测：Hijazi et al. 2020 (Nat Biotech 38:493) MCF-7 激酶抑制剂磷酸化组

**数据**：论文 Supplementary Dataset 5（MOESM7）。MCF-7 细胞分别用 6 种激酶抑制剂处理，与 DMSO 对照比较，给出 log2FC 和 p 值。
- 映射后共 6,069 个唯一位点：S/T 位点 6,017 个，可注释；Y 位点 52 个，AFK 不覆盖。
- 多位点肽段拆分到每个位点；同一位点出现多次时取平均。

**测试方法**：每种抑制剂的靶激酶是已知的，看 AFK-KSEA 能否把靶激酶排在"活性下降"榜的前列。表中数值是靶激酶中排名最好者的名次/参与检验的激酶总数，括号内为 z 值。
对照基准是原作者自己基于 PhosphoSitePlus 底物集做的 KSEA（sheet `ksea_psite`）。

"contrast" 指用该抑制剂的 FC 减去其余 5 种抑制剂 FC 的均值。这样做是因为 6 个比较共用同一 DMSO 对照，彼此相关系数 r = 0.35–0.66，存在很强的共同成分。

复现命令：`python run_validation.py`，约 1 分钟，首次运行要联网下载 19 MB 补充材料。完整结果见 `validation_results.tsv`。

## 结果（节选）

| 设置 | MEK 抑制剂 → ERK | ERK 抑制剂 → ERK | PI3K 抑制剂 → AKT | AKT 抑制剂 → AKT | CDK4/6 抑制剂 → CDK4/6 | CDK1/2/9 抑制剂 → CDK1/2 |
|---|---|---|---|---|---|---|
| raw；top-3, tier≥medium, mean（旧默认） | 20/131 | 21/131 | 57/131 | 86/131 | 64/131 | 44/131 |
| raw；top-1, tier≥medium, mean（新默认） | 7/68 | 21/68 | 54/68 | 60/68 | 无法检验 | 15/68 |
| contrast；top-1, tier≥high, mean, clip±2 | **2/47** | 32/47 | 18/47 | 30/47 | 无法检验 | **3/47** |
| contrast；top-1, tier≥high, rank | **4/47** | 12/47 | 25/47 | 13/47 | 无法检验 | **2/47** |
| 原作者 KSEA，PhosphoSitePlus 底物集 | 17/58 | 41/58 | **5/58** | **5/58** | **2/58** | **1/58** |

## 结论

1. **MEK 抑制剂 → ERK1/2、CDK1/2/9 抑制剂 → CDK1/2：AFK 能找回**。在 top-1 加 contrast 的设置下排进前 2–7 名，在多种设置下都稳定。MEK→ERK 这一项**优于** PhosphoSitePlus 基准（17/58）。
2. **PI3K/AKT 抑制剂 → AKT：AFK 在所有设置下都失败**，PhosphoSitePlus 基准则排第 5 名。在家族层面（AGC/Akt family）汇总也救不回来。下降最多的位点，AFK 给出的首选激酶分散在 CK2、MAPK、AURK 等无关激酶上。
3. **ERK 抑制剂 → ERK：两种方法都失败**。更可能是数据本身的问题：GDC-0994 会解除负反馈，ERK 自身磷酸化反而上升，ERK1 pY204 为 +1.7。
4. **CDK4/6**：AFK 中 CDK4/6 作为首选激酶的位点少于 5 个，无法检验。PhosphoSitePlus 基准排第 2 名。
5. **统计显著性**：即使排名靠前，AFK 的 |z| 也只有 ≤2.2，没有一个达到 FDR < 0.05。所以这些只是排名层面的信号，不是显著结果。
6. **方法学教训**：
   - 只取 top-1 指派明显优于 top-3。top-3 会把同家族的旁系激酶都拉进来，导致信号稀释。
   - 这批数据有大量 |log2FC| > 3 的值，很可能来自缺失值填补。对 FC 截断或改用秩统计更稳健。
   - 共享对照造成的共同成分需要去除，否则 PKC 等激酶会在所有比较里都排在前面。

**注意**：以上设置是在同一数据上比较的（post hoc），最好的那一行存在过拟合风险。在新数据上应该事先定好设置，这里推荐 top-1, tier≥medium/high，再加 `--fc-clip 2` 或 `--ksea-stat rank`。
另外，PhosphoSitePlus 的优势部分来自文献偏倚：AKT、CDK 这些经典靶点的位点本来就研究得最多。AFK 能覆盖 131 个激酶，PhosphoSitePlus 只有 58 个，但覆盖更多激酶并不等于每个激酶都更准。
