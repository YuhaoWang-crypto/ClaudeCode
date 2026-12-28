# SynthIDBio 精读 + 可复现 Demo

对 **Stutz et al., "Function-preserving watermarking of AI-generated proteins", Nature 660:912-920 (2026)**
([DOI](https://doi.org/10.1038/s41586-026-10965-y)，据 PubMed 检索；开放获取全文见
[PMC13877484](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC13877484/)) 与官方代码
[google-deepmind/synthidbio](https://github.com/google-deepmind/synthidbio) 的学习笔记与实验。

包含：
1. **从零实现**（`synthid_bio_min.py`，纯 NumPy，~260 行）—— 与官方 `synthid_text` **逐位等价**，
   25 项等价性测试全部通过。
2. **三个可运行实验** —— 玩具模型解剖、真实 ProteinMPNN 设计、论文自带真实数据复现。

---

## 一、算法：一句话到完整公式

> 水印不改模型、不改训练，只改**自回归采样的那一步**：用密钥把"上下文 + 候选 token"
> 哈希成一个伪随机比特 g，采样时偏向 g=1 的 token；检测时用同一把密钥重算所有 g 取均值，
> 非本模型生成的序列应该落在 0.5。

### 1. 伪随机 g 值

设 L = `ngram_len`（论文记 H，默认 4），取前 L−1 个已生成 token 作上下文
c_t = x_{t−L+1..t−1}。对每个候选 token v 和第 d 层密钥 k_d：

```
IV = SHA256(keys)                                  # 不可预测的初始向量
h  = LCG_accumulate(IV, c_t)                       # 上下文哈希（可增量更新）
h  = LCG_accumulate(h,  [v])                       # 混入候选 token
h  = LCG_accumulate(h,  [k_d])                     # 混入该层密钥
g_d(c_t, v) = extract_bit(h) ∈ {0, 1}
```

`LCG_accumulate(x, data)` 是逐元素的线性同余累积（乘子 6364136223846793005，增量 1，int64 回绕），
满足 `f(x, data[:T]) = f(f(x, data[:T-1]), data[T])`。`extract_bit` 是 12 轮 rehash + 右移 5 位，
最后取第 30 位奇偶。

**关键性质**：生成方和检测方只要持有同一组 keys，就能对任意序列**无需模型、无需日志**重算出
完全相同的 g 值；没有 keys 则 g 值不可预测。

### 2. 嵌入：竞赛采样（tournament sampling）

概念上是一棵淘汰赛树：抽 2^L 个候选，第 l 层用 g_l 两两对决，偏好 g_l=1 者，L 层后剩一个赢家。
实现上不必真抽 2^L 个样本，而是对分布做闭式变换，逐层更新（`num_leaves = 2`，**非扭曲**）：

```
m_d = Σ_v p(v)·g_d(v)                # 该层 g=1 的概率质量
p(v) ← p(v)·(1 + g_d(v) − m_d)       # d = 1..D
```

该更新保持 Σp = 1，且在密钥的期望意义下**保持 token 边缘分布不变** —— 这就是
"non-distortionary"。`num_leaves = N > 2` 时切到**扭曲**版本（等价于每层抽 N 个取 g=1 者）：

```
p(v) ← p(v)·(1 − (1−m_d)^N)/m_d      if g_d(v) = 1
p(v) ← p(v)·(1 − m_d)^(N−1)          if g_d(v) = 0
```

另有两条规则，检测端必须同样遵守：
- **重复上下文跳过**：c_t 的哈希若在最近 `context_history_size`（默认 1024）个上下文中出现过，
  该步不加水印（保护序列多样性与质量）；
- 前 L−1 个 token 不加水印（`skip_first_ngram_calls`）。

### 3. 检测：掩码加权的 g 值均值

论文公式 (3)，只需要序列本身 + 密钥：

```
score(x) = (1 / (L · Σ_t m_t)) · Σ_t Σ_d  m_t · g_d(c_t, x_t)
```

零假设下每个 g ~ Bernoulli(0.5)，故 score ≈ 0.5；水印序列显著偏大。
论文用**两侧 Wilcoxon 秩和检验**比较分布差异，用 **Fisher 精确检验**比较命中率等离散数据 ——
不是参数化 z 检验。阈值通过**经验零分布**校准（见下）。

### 4. 两套方法

| | SynthIDBio-sequence | SynthIDBio-structure |
|---|---|---|
| 载体 | 蛋白序列 | 生物分子结构 |
| 宿主模型 | ProteinMPNN（逆折叠） | AlphaFold 3 |
| 做法 | 采样时做竞赛采样，**权重不变** | **微调** diffusion + confidence 模块，联合训练一个水印检测器 |
| 检测 | 用密钥重算 g 值 | 用保密的神经网络检测器 |
| 本仓库代码 | ✅ 有 | ❌ 无（指向 alphafold3 仓库） |

SynthIDBio-structure 的要点（论文 Fig. 4，本仓库无代码，只有逐残基 g 值的 CIF 产物）：
把水印目标函数加进 AF3 的 diffusion loss，用强度参数 s ∈ {0.001, 0.01, 0.1} 微调；
推荐 s = 0.001，此时 LDDT 与 TM score 相对 AF3 基线**无下降**，而 0.1% FPR 下 TPR > 99.8%
（0.01% FPR 下仍有 98.99%）。水印藏在原子间距里（主要是 C–Cα 距离的分布漂移），
对刚体变换天然不变、对 0.01 Å 高斯噪声稳健，蛋白 / RNA / DNA 都能检出，
残基数 32–48 以上即可工作。

---

## 二、必须踩过才知道的 6 个坑

这些是我在复现时实际撞上、并用实验确认过的点。

### 坑 1：`0.5 + 0.25·(1 − 1/V) = 0.7381` 只对**单层**成立

官方 `g_value_expectations.py` 的注释写明是 "single-layer"，但很容易被当成 25 层检测分数的期望。
实测（均匀分布，V=21）：

| 配置 | 第 1 层 g | 全层均值 |
|---|---|---|
| L=6, D=1 | **0.7383** ← 精确命中理论值 | 0.7383 |
| L=4, D=1 | 0.7299 | 0.7299 |
| L=6, D=25 | 0.7236 | **0.6569** |
| L=4, D=25 | 0.7215 | 0.6544 |

D=25 时逐层单调衰减（0.726 → 0.587）：最终采到的 token 由 25 层共同决定，不再是第 1 层自己的赢家。
L=4 比 L=6 低，是因为 3-gram 上下文更容易撞进 `context_history` 被跳过。

### 坑 2："重复密钥 = 更强水印" 要除以零分布的离散度才成立

README 说重复密钥给出 "a stronger watermark signal"，论文 Methods 说明它**就是扭曲型水印**
（`k_l = k_l'` 等价于增加 leaves）。但重复密钥让 25 层的 g 值**完全相同**，有效深度塌缩为 1：

| 密钥 | 零分布 | 方差膨胀 | g(水印) | 标准化间距 |
|---|---|---|---|---|
| 不同密钥 0..24 | 0.4988 ± 0.0071 | 0.8× | 0.6005 | **14.2 σ** |
| 重复密钥 [0]×25 | 0.5188 ± 0.0416 | **25.4×** | 0.9733 | 10.9 σ |

分数从 0.60 跳到 0.97 看着强得多，但零分布方差同步膨胀 ~25 倍（正好等于 D）。
**高分数 ≠ 强证据**。报告检测结果要给 σ 或经验 p 值，不要只给 `mean_g_value`。

### 坑 3：熵不够时，非扭曲水印根本嵌不进去

这是整篇论文最核心的张力。蛋白设计习惯用 T=0.1 的低温采样以保证质量，而低温 = 低熵 =
竞赛采样没有可操作的随机性。论文的两条出路：**升温到 0.3/0.5**，或**改用扭曲型水印**。
体外验证就是这两种配置：非扭曲 T=0.5，和扭曲 T=0.1。

在真实 ProteinMPNN 上（5L33 + 6MRR，每条件 120 条设计，负样本为同温度的非水印设计）
这个张力非常清楚 —— 注意第二行：

| 条件 | mean_g | AUC | TPR@1%FPR | 单条可判定 | Δseq_recovery |
|---|---|---|---|---|---|
| 非扭曲 N=2，**T=0.1** | 0.5161 | **0.703** | **0.150** | **18/120** | −0.034 |
| 非扭曲 N=2，T=0.5 | 0.5501 | 0.999 | 0.967 | 116/120 | **−0.0006** |
| 扭曲 N=25 重复密钥，T=0.1 | 0.8013 | 1.000 | 1.000 | 120/120 | −0.049 |
| 扭曲 N=25 重复密钥，T=0.5 | 0.9898 | 1.000 | 1.000 | 120/120 | −0.156 |

默认低温下的非扭曲水印**基本检测不出来**（AUC 0.70）。而论文选的两种体外配置
（非扭曲 T=0.5、扭曲 T=0.1）都给出近乎完美的检测。质量代价也完全符合命名：
非扭曲 T=0.5 的序列回复率只掉 0.0006（统计噪声量级），扭曲型则掉 0.05–0.16。

（注：`demo1_toy.py` 的一阶马尔可夫玩具模型在 T=0.1 会落入短周期、序列高度重复，
无法反映真实模型的低温行为 —— 这个结论只能由 demo2 的真实模型给出，demo1 里已明确标注。）

### 坑 4：「近乎完美检测」的机制不在检测器，而在**生成阶段的筛选**

这是最容易被摘要误导的一点。论文在设计流水线里加了一道 **g 值过滤器**：
阈值按目标 FPR 在**约 350 万条非水印序列**上校准（70 万条非水印 binder + 66 万条 PDB
+ 210 万条 UniRef50，含刻意截短到 40/140 残基的短序列），低于阈值的设计**直接丢弃**。
于是留下的设计按定义 100% 可检出，代价是通过率下降 —— 非扭曲 T=0.5 在 0.1% FPR 下
通过率降 41.7%（需多生成约 1.72 倍候选）。因为算力大头是 AF3 结构验证、而未过阈值的候选
不必跑 AF3，实际额外成本很小。

论文 Fig. 2c 给出了具体阈值：**序列级平均 g 值 0.545**（按 0.1% FPR 校准）。
在仓库自带的 801 个真实设计上核对这个数字，吻合得非常干净：

| | ≥ 0.545 的比例 | 极值 |
|---|---|---|
| 零分布（非水印设计 + parent，n=267） | **0.000** | 最大 0.5287 |
| 水印 T=0.5 非扭曲（n=267） | 0.985 | 最小 **0.5449** |
| 水印 T=0.1 扭曲（n=267） | 1.000 | 最小 0.7227 |

非扭曲型最低的 5 个分数是 **0.544906, 0.544954, 0.544957, 0.5449999999999999, 0.545041** ——
第 4 低分数学上正好等于 0.545（浮点表示略低），说明阈值确实就是这个数。
最低的 3 条比阈值低不到万分之六，可能源于论文筛选时的实现细节或本脚本从 CIF 还原掩码的
细微差别（如实保留，未作修饰）。
**推论**：这 801 个 CIF 就是通过该阈值筛选后留下的设计，用它们算通过率必然是 100%，
测不出过滤代价（demo3 第 C 节明确标注了这一点）。

过滤代价要用**未过滤**的原始输出来测。在本地 ProteinMPNN 上测得（阈值按同温度非水印设计校准）：

| 条件 | 目标 FPR | 通过率 | 需多生成候选 |
|---|---|---|---|
| 非扭曲 T=0.5 | 1% | 0.967 | 1.03× |
| 非扭曲 **T=0.1** | 1% | **0.150** | **6.67×** |
| 扭曲 T=0.1 | 1% | 1.000 | 1.00× |

低温非扭曲这一格要多生成近 7 倍候选才能凑够可检出的设计 —— 这就是论文宁可升温或改用
扭曲型的量化理由。

### 坑 5：检测阈值必须用经验零分布，别套解析 z 检验

g 值在位置之间并非严格独立（共享上下文、重复 n-gram），低复杂度序列上尤其如此。
论文整套做法（350 万条校准集 + 非参数检验）就是在回避这个问题。
`compute_g_values.py` 只输出分数、不给阈值，正是把这一步留给使用者。

### 坑 6：水印要求**严格左到右解码**

原版 ProteinMPNN 用随机解码顺序；开了 `--watermark` 后 `protein_mpnn_utils.py` 会强制
`decoding_order = arange(N)`，并要求 `batch_size = 1`。因为第 t 步的 g 值依赖 x_<t，
乱序解码时上下文不存在。这是一处真实的行为改变，不只是"加了个后处理"。

---

## 三、结果图

四张图全部由 `make_figures.py` 从 `results/*.json` 和逐条序列的原始分数
（`results/raw_scores.csv`，1521 条）重新生成，没有手工数字。

### 图 1 · 检测分离度

![检测分离度](figures/fig1_detection.png)

左：论文自带的 801 个体外验证设计，三个靶点一致 —— 扭曲型（橙，T=0.1）打到 0.77~0.81，
非扭曲型（蓝，T=0.5）紧贴论文阈值 0.545 之上，非水印与 parent 对照（灰）压在 0.5。
注意蓝色那簇的下沿几乎就是阈值线：**这批数据是过了阈值才被挑出来的**，不是自然分布。

右：本地 720 条。多出来的信息是论文没有展示的那一格 —— **非扭曲 + T=0.1（AUC 0.703）
落在零分布里，基本测不出**。这正是论文为什么要么升温到 T=0.5、要么换扭曲型。

### 图 2 · 三方权衡

![权衡](figures/fig2_tradeoff.png)

左：扭曲 T=0.5 和非扭曲 T=0.5 的 TPR 一样（1.00 / 0.97），质量代价却差两个数量级
（−0.156 vs −0.0006）。扭曲型不是免费的。

右：g 值过滤要多生成多少候选才能补回通过率。非扭曲 T=0.1 在 1% FPR 下要 **6.67 倍**，
这就是「近乎完美检测」在算力上的真实价格。

### 图 3 · 鲁棒性

![鲁棒性](figures/fig3_robustness.png)

点突变 10% 以内几乎无损，30% 时 TPR 掉到 0.392。截断则几乎不伤：保留 25% 仍 100% 检出，
因为分数是逐位置均值，截短不移动均值、只让它更不稳（σ 从 6.5 降到 3.6）。

### 图 4 · 机制解剖

![机制](figures/fig4_mechanism.png)

a：`0.5+0.25(1−1/V)=0.7381` 只对第 1 层成立，之后逐层衰减到 0.587，全层均值 0.657。
b：重复密钥把分数从 0.600 推到 0.973 看着更强，但零分布方差同步膨胀 25.4×，
按 σ 算反而更差（10.9σ vs 14.2σ）—— **高分数 ≠ 强证据**。
c：深度增大时每层变弱、观测数 ×D，净效果是升到 D≈16 后饱和。
d：高熵下增大 num_leaves 只增加对 token 边缘分布的扭曲（TVD 0.022→0.092），不增加检测力。

---

## 四、复现结果

### 实验 0：从零实现 vs 官方实现（`test_equivalence.py`）

```
25 passed
```

逐位一致的项目：`accumulate_hash`、`hash_iv`（SHA256 → int64）、整条序列的 g 值矩阵
（3 组密钥 × 3 种 ngram_len）、全词表候选 g 值 + 上下文哈希、概率更新
（num_leaves = 2/3/25，float64 下 rtol=1e-12）、`detector_mean.mean_score`、
`expected_mean_g_value`。

### 实验 1：玩具自回归模型（`demo1_toy.py`）

坑 1/2/3 的数据来源。另含深度 D 扫描（标准化间距从 D=1 的 ~5σ 升到 D≥16 的 ~14σ 后饱和）
与错误密钥对照（0.6161 vs 0.4998）。

### 实验 2：真实 ProteinMPNN（`demo2_protein.py`）

在 5L33 / 6MRR 上各生成 60 条设计 × 6 种条件（共 720 条），用真实权重。
坑 3/坑 4 的数据来源，见 `results/demo2_protein.json`。

**与官方实现的自洽性**：本实现算出的分数与官方 `protein_mpnn_run.py` 写进 FASTA header 的
`mean_g_value` 最大绝对偏差 **4.95e-05**（header 只印 4 位小数，即完全一致），6 种条件全部通过。

**鲁棒性**（扭曲 T=0.1，阈值按 1% FPR 校准）：

| 扰动 | mean_g | AUC | TPR@1%FPR |
|---|---|---|---|
| 无 | 0.8013 | 1.000 | 1.000 |
| 点突变 5% | 0.7438 | 1.000 | 1.000 |
| 点突变 10% | 0.6959 | 0.998 | 0.958 |
| 点突变 20% | 0.6387 | 0.983 | 0.733 |
| 点突变 30% | 0.5858 | 0.921 | **0.392** |
| 点突变 50% | 0.5233 | 0.691 | 0.125 |
| 截断至 25% 长度 | 0.8005 | 0.999 | **1.000** |

截断几乎无损（分数是逐位置均值，短一点只是方差大一点）；点突变到 30% 以上则显著失效。
与论文一致：水印防的是无意传播，不是有能力的主动攻击。

**错误密钥对照**：正确密钥 0.8013 vs 错误密钥 0.4971。

### 实验 3：论文自带的真实设计数据（`demo3_paper_data.py`）

`data/cifs/` 的 801 个 CIF 把逐残基水印信息编码在 mmCIF 字段里
（`occupancy` = 掩码 m_t，`B_iso_or_equiv` = g 值），据此复现论文公式 (3)：

| 靶点 | 非水印 T=0.1 | parent 序列 | 水印 T=0.1 扭曲 | 水印 T=0.5 非扭曲 |
|---|---|---|---|---|
| PD-L1 | 0.5003 ± 0.0126 | 0.5017 | **0.8146 ± 0.0316** | **0.5555 ± 0.0069** |
| VEGF-A | 0.5019 ± 0.0091 | 0.5011 | 0.7838 ± 0.0341 | 0.5520 ± 0.0054 |
| SC2RBD | 0.4962 ± 0.0100 | 0.4970 | 0.7713 ± 0.0338 | 0.5518 ± 0.0061 |

合并三靶点，零分布（n=267）为 0.4995 ± 0.0107、最大 0.5287；两种水印条件的
**AUC 均为 1.0000**（扭曲型 27.3σ，非扭曲型 5.0σ）。
注意非扭曲型分数只有 0.552，却因为自身离散度极小（±0.006，最小值 0.5449 已高于零分布最大值
0.5287）而完美可分 —— 又一次印证坑 2。

**密钥保密性**：用仓库示例密钥（`0..24` 和 `[0]*25`）重算这些序列的 g 值，结果全部落在 0.5
附近，与论文用私钥算出的分数相关系数 r ∈ [−0.03, +0.22]。真正的水印密钥没有公开 ——
这既是设计意图（无密钥不可检测），也意味着第三方无法独立复核某条序列是否带水印。

---

## 五、批判性评价

**成立的部分**：函数保持的主张有体外证据支撑（SPR 测定的 k_on/k_off/K_D，三个靶点，
亲和力分布与命中率与非水印对照无显著差异），这是此前工作没有的。检测端不需要模型、
不需要中心化数据库、可离线验证，工程上很干净。

**需要注意的边界**：

1. **鲁棒性对重新测序攻击很弱**。论文自己报告（基于 38,396 个 binder 的攻击实验）：
   拿已知能结合的水印 binder 跑一遍非水印 ProteinMPNN 重新测序，就能有效去除水印；
   带结构过滤时攻击者的估计命中率仍有 97%（SC2RBD）/ 70%（PD-L1）/ 66%（VEGF-A）。
   结构水印同样如此 —— 用 OpenMM + Amber99sb 力场做一次约束弛豫就能摧毁它。
   所以它防的是无意传播与溯源，不是对抗有能力的恶意方。论文也只自称 proof-of-concept。
2. **密钥集中化**。检测依赖私钥，意味着只有模型提供方能检测。它消除了"中心化数据库"，
   但没有消除"中心化信任"。第三方（期刊、DNA 合成商、监管方）要验证就必须依赖持钥方，
   或拿到密钥 —— 而密钥一旦分发就等于失效。
3. **短序列是硬约束**。binder 长度只有 ~100 残基，g 值方差随长度上升；论文专门把校准集
   富集了 40/140 残基的短序列。对更短的肽，这套方法的信噪比会迅速恶化。
4. **扭曲型水印的"函数无损"只能靠实验判定**。论文说得很明确：distortion 的定义是关于
   token 分布的，不是关于语义的；扭曲型水印完全可能不影响功能，但这**只能通过实验测试确定**。
   demo2 的 `seq_recovery` 等只是廉价的代理指标，不能替代湿实验。

---

## 六、运行方式

```bash
uv venv .venv --python 3.11
```

```bash
source .venv/bin/activate && uv pip install torch==2.4.0 --index-url https://download.pytorch.org/whl/cpu
```

```bash
uv pip install "jax[cpu]==0.4.30" "numpy==2.0.2" immutabledict==4.2.0 tqdm absl-py pytest
```

```bash
git clone --depth 1 https://github.com/google-deepmind/synthidbio /path/to/synthidbio
```

```bash
uv pip install -e /path/to/synthidbio/synthidbio_sequence/third_party/synthid-text
```

然后：

```bash
python -m pytest test_equivalence.py -v
```

```bash
python demo1_toy.py
```

```bash
python demo2_protein.py --mpnn-dir /path/to/synthidbio/synthidbio_sequence/third_party/ProteinMPNN --n-seq 60
```

```bash
python demo3_paper_data.py --cif-dir /path/to/synthidbio/synthidbio_sequence/data/cifs
```

画图（需要 matplotlib；`results/raw_scores.csv` 已随仓库提交，不带参数即可直接重画）：

```bash
python make_figures.py
```

重新计算逐条分数时才需要两个目录（`--mpnn-work` 指向 `demo2_protein.py` 的 `--work` 输出）：

```bash
python make_figures.py --mpnn-work ./demo2_out --cif-dir /path/to/synthidbio/synthidbio_sequence/data/cifs
```

官方自带的测试（`cd synthidbio_sequence/third_party/ProteinMPNN && pytest`）在本环境
（Linux / Python 3.11 / torch 2.4.0 CPU，官方建议 3.9）下 **16/21 通过**；
5 个失败都是与 golden 文件在第 4 位小数上的浮点差异（例如 `score=0.7090` vs 期望 `0.7091`），
属平台/版本差异，**全部 watermark 相关测试通过**。

---

## 七、接到你自己的模型上

`watermark_adapter.py` 提供三条接入路径，核心算法仍是 `synthid_bio_min.py`。

### HuggingFace `generate()`

```python
from synthid_bio_min import SynthIDBio
from watermark_adapter import WatermarkLogitsProcessor, Calibrator, entropy_preflight

wm   = SynthIDBio(ngram_len=4, keys=tuple(range(25)), vocab_size=model.config.vocab_size)
proc = WatermarkLogitsProcessor(wm, temperature=0.9, top_k=50)   # 采样参数写在这里

out = model.generate(
    input_ids, do_sample=True,
    temperature=1.0, top_k=0, top_p=1.0,      # 必须中性，见下
    logits_processor=[proc], max_new_tokens=200,
)
```

### 自己的采样循环

```python
from watermark_adapter import watermark_step

hist = []                                      # 每条序列一份
for t in range(L):
    logits = model(prefix)[-1]
    probs, _ = watermark_step(wm, logits, prefix, hist, temperature=0.9, top_k=50)
    prefix.append(int(rng.choice(len(probs), p=probs)))
```

### 接入时实际会咬人的三件事

**1. HF 的 warper 跑在自定义 processor 之后。** 实测 transformers 4.46 的顺序是
`自定义 processor → Temperature → TopK → TopP`。所以 `generate(temperature=0.5,
logits_processor=[wm])` 会让温度作用在已加水印的分布上。

这里有个反直觉的点，值得单独说：**顺序错了不会让水印变弱**。实测检测力反而略升
（31.5σ → 34.5σ），因为事后拉尖会放大水印已造成的偏置。损失在分布保真度上 ——
生成序列在原模型下的 ΔNLL：

| | 检测间距 | ΔNLL（相对非水印基线） |
|---|---|---|
| 正确（水印最后） | 28~32σ | **−0.0016 ± 0.0046**（跨零，非扭曲成立） |
| 错误（温度在后） | 31~35σ | **+0.0281 ± 0.0033**（3/3 种子均为正） |

也就是说顺序错了会把非扭曲水印**悄悄变成扭曲水印**：看起来更强，但你当初选
非扭曲的理由没了。`WatermarkLogitsProcessor` 因此自己承担 temperature/top_k/top_p，
并在 `strict=True`（默认）时检查到非中性 warper 就直接报错。它同时会拦下
beam search 和 `do_sample=False` —— 这两种情况水印根本无法嵌入。

**2. 必须严格左到右、逐条解码。** 第 t 步的 g 值依赖 x_<t。`batch > 1` 可以
（每行独立维护状态），但 beam search、乱序/并行解码、推测解码都会破坏它。

**3. 先做事前体检，别等生成完才发现嵌不进去。**

```python
r = entropy_preflight(lambda prefix: model_logits(prefix), V, temperature=0.9, top_k=50)
print(r["verdict"])
```

它同时测两件事：每步可操作的熵，以及**重复上下文跳过率**。后者才是低熵真正的
杀手 —— 玩具模型在 T=0.05 下 90% 的步因上下文重复被完全跳过，估计间距只有 0.4σ。
光看熵会高估水印强度，因为被跳过的步对水印零贡献。

**阈值一定要用经验零分布**（`Calibrator`），别用解析 z 检验：相邻位置的 g 值
不独立，低复杂度序列会把零分布推歪。`Calibrator` 在样本量不足以支撑目标 FPR 时
会主动警告（论文用了约 350 万条非水印序列做校准）。

验证见 `test_adapter.py`（9 项，含上面那张表的定量复现）。

---

## 八、真实模型实测：ZymCTRL (AI4PD, 710M)

`demo4_zymctrl.py`。选 ZymCTRL 的原因：GPT2 架构的自回归酶序列模型，直接走
`generate()`；而且它**官方推荐 `top_k=9`** —— 一个低熵设置，正好检验"熵不够
就嵌不进去"在真实模型上成不成立。

> **ESM-2 / Nucleotide Transformer 这类掩码语言模型接不了这个水印**，
> 竞赛采样要求严格左到右的自回归解码。这是选模型时的第一道筛子。

96 条非水印对照 + 每组 64 条水印序列，160 残基，`repetition_penalty=1.2`。

![ZymCTRL 实测](figures/fig5_zymctrl.png)

图中 (d) 是机制解释：`top_k=9` 把单位置熵的中位数从 2.19 bit 压到 1.26 bit，
"熵低于 0.1 bit、几乎没有可操作空间"的位置从 16% 升到 25% —— 水印能偏移的量
正比于每步剩下的熵，所以 10.6σ 掉到 5.4σ。

| 条件 | g 值 | 零分布 | 间距 | AUC | TPR@1%FPR | 氨基酸组成 TVD |
|---|---|---|---|---|---|---|
| 非扭曲 top_k=0 | 0.5829 | 0.5000±0.0079 | 10.6σ | 0.957 | 0.859 | 0.0241 |
| 非扭曲 **top_k=9（官方推荐）** | 0.5441 | 0.5021±0.0077 | **5.4σ** | 0.921 | 0.797 | 0.0381 |
| 扭曲 top_k=9, N=25 重复密钥 | 0.9784 | 0.5018±0.0398 | 12.0σ | **1.000** | **1.000** | 0.0818 |

**结论和论文一致，但换了个模型、换了个物种。** 官方推荐的采样设置把非扭曲水印
从 10.6σ 压到 5.4σ、TPR 掉到 0.80；换扭曲型能拉满，代价是氨基酸组成的 TVD
翻 2 倍以上（0.0381 → 0.0818）。

错误密钥对照全部回到 0.5006±0.0002。点突变到 20% 仍 100% 检出，30% 时 0.734。

### 接入时踩到的三个真实问题

**1. prompt 不能进水印上下文。** ZymCTRL 靠 EC 号 prompt 条件生成。如果上下文
取 `input_ids` 的末尾（包含 prompt），检测前几个残基时就必须知道当初的 EC 号 ——
而真实场景你只会拿到一条裸 FASTA。`WatermarkLogitsProcessor(prompt_len=...)`
把上下文限制在已生成的 token 上，于是：

```
token 流打分 vs 裸序列重编码打分，最大偏差 0.00e+00
```

**2. 强制 `min_new_tokens` 会越过 `<end>`。** ZymCTRL 用 `<end>` 标记蛋白结束，
强制长度会让它接着吐出下一条记录的 EC 号头。3.9% 的序列中招，那段不是蛋白序列，
还会让 tokenizer 往返不可逆。必须在 `<end>` 处截断。

**3. ΔNLL 不能当保真度指标。** 展开是
`E_q[−log p] − E_p[−log p] = KL(q‖p) + H(q) − H(p)`。竞赛采样降低熵，
所以熵项为负，整体可正可负 —— 实测非扭曲两组的 ΔNLL 都是**负的**
（−0.079 / −0.220）。该看的是 token 边缘分布的 TVD，那才是非扭曲真正承诺保持的。

### 事前体检工具自己的坑

`entropy_preflight` 最初只走一条自采样轨迹，在 ZymCTRL 上掉进了一个低熵区，
给出 0.17 bit / 0.6σ —— 而真实序列的平均熵是 1.26 bit、实测 5.4σ，**低估了近 10 倍**。
我一开始猜是没算 `repetition_penalty`，实测它只把 0.6σ 抬到 0.9σ，猜错了；
真正的原因是单轨迹估计方差太大。改成 8 条轨迹平均后给出 1.23 bit / 6.7σ，
作为上界是合理的。这个量当上界看，别当点估计。

## 文件

| 文件 | 说明 |
|---|---|
| `synthid_bio_min.py` | 从零实现：哈希、g 值、竞赛采样、检测。纯 NumPy。 |
| `test_equivalence.py` | 25 项与官方实现的逐位等价性测试。 |
| `demo1_toy.py` | 玩具模型上的 5 组解剖实验。 |
| `demo2_protein.py` | 真实 ProteinMPNN 的 6 组实验。 |
| `demo3_paper_data.py` | 论文 801 个真实设计 CIF 的检测复现。 |
| `make_figures.py` | 从结果 JSON 生成四张图，并导出逐条分数。 |
| `results/*.json` | 全部实验的原始数值。 |
| `watermark_adapter.py` | 接到任意自回归模型：HF processor / 采样循环 / 校准 / 体检。 |
| `test_adapter.py` | 接入层的 9 项端到端验证。 |
| `demo4_zymctrl.py` | 接到真实开源蛋白模型 ZymCTRL 的完整实测。 |
| `results/raw_scores.csv` | 1521 条序列的逐条检测分数（绘图数据源）。 |
| `figures/*.png` | 四张结果图。 |
| `export_zym_scores.py` | 从缓存序列导出逐条分数与逐位置熵（绘图数据源）。 |
| `results/demo4_zymctrl.json` | ZymCTRL 实测的全部数值。 |
| `results/zym_scores.csv` | 477 条 ZymCTRL 序列的逐条检测分数。 |
| `results/zym_entropy.json` | 真实序列上的逐位置熵（两档 top_k）。 |

## 许可与来源

本目录代码 Apache-2.0。算法与数据来源：
- 论文：Stutz et al., Nature 660:912-920 (2026), [DOI](https://doi.org/10.1038/s41586-026-10965-y)。
  据 PubMed 检索获得元数据与开放获取全文（PMID 42816606 / PMC13877484）。
- 代码：`google-deepmind/synthidbio`（Apache-2.0）；内含 ProteinMPNN（MIT,
  © 2022 Justas Dauparas）与 `synthid-text`（Apache-2.0）；`data/` 为 CC-BY 4.0。
- 上游 README 的研究用途声明同样适用：**not intended, validated, or approved for clinical use**。
