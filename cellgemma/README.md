# CellGemma 实测

Google CellGemma (`google/cellgemma-e4b`) 的安装、运行与 demo 结果。

结果页面：https://claude.ai/artifact/XfVGCHXQVddxrR6shXgVgm

## 模型

- 基座 Gemma 4 E4B，8B 总参数 / 4.5B 有效参数，bf16 权重 15.6 GB，Apache 2.0，HF 上无需申请权限
- 非对话模型：输入对照细胞表达谱 + 扰动，输出基因上调/下调及幅度
- 两段式：语言模型输出排序基因（`+GYPB -VIM ...`）→ 数据集专属 MLP 换算成连续表达值
- 自带 13 个解码器：tahoe、sciplex、l1000、emeraldbay、k562、rpe1、jurkat、hepg2、norman、vcc、parse、dong、tisch

## 两种跑法

无 GPU，调用官方 HF Space（约 21 秒 / 400 token，免费 ZeroGPU 有每日配额，仅支持 A549 加药与 K562 敲低）：

```bash
pip install gradio_client
python space_client.py panobinostat 400   # 或 myc_kd / dnmt1_kd / gata1_kd / dasatinib / trametinib
python space_batch.py                     # 批量
```

本地运行（bf16 需约 18 GB 显存；16 GB T4 可用 4-bit，官方注明精度未评测）。纯 CPU 也可以：权重按需从磁盘读入，15 GB 内存够用，4 核约 80 秒 / 200 token：

```bash
pip install -U transformers torch accelerate safetensors huggingface_hub rdkit
hf download google/cellgemma-e4b --local-dir ./model
python local_run.py k562 crispr GATA1 "" 0.5 200
python local_run.py tahoe drug Vorinostat "ONC(=O)CCCCCCC(=O)Nc1ccccc1" 5 200
python local_screen.py     # 10 个敲低 + 2 个药物的小规模筛选
python big_screen.py       # 71 个基因的大规模筛选（批量，可断点续跑）
python analyze_big.py      # 功能组还原度评估（AUROC + 零分布）
python build_data.py       # 汇总 results/ 为 site/data.json
```

`batched.py` 提供批量生成：CPU 上逐条解码受内存带宽限制，一次跑 6 个敲低把每个基因的耗时
从约 360 秒降到约 56 秒，且 MYC 的输出与单条运行逐 token 完全一致。

本地脚本复用官方 Space 的 `engine.py`（`hf download google/cellgemma --repo-type space`），
把 `hf_hub_download` 指向本地目录，并把设备改成 CPU bf16（Space 在 CPU 上默认 fp32，需约 32 GB 内存）。

## 大规模虚拟筛选（71 个敲低）

在 K562 中逐个敲低 71 个基因，覆盖 13 个已知功能组，检验模型是否把功能相关的基因聚到一起：

- **AUROC 0.728**（同组相似度高于异组的概率），打乱标签的零分布中位数 0.497，经验 p < 0.005
- 把核糖体大小亚基合并、CDKN1A（p21）归入细胞周期后升至 **0.775**——部分“失误”来自分组划得过细
- 清晰还原：核糖体大亚基（组内 0.44 vs 组外 0.09）、核糖体小亚基（0.38 vs 0.08）、蛋白酶体（0.31 vs 0.03）、细胞周期（0.21 vs 0.09）
- 基本未还原：血红素合成（0.08 vs 0.08）、BCR-ABL 信号（0.09 vs 0.08）、抑癌基因（0.04 vs 0.07，组内反而低于组外）
- 被敲基因出现在自己下调列表中的只有 24/71（排名第 1 的 6 个）。模型只输出约 200 个基因，未出现不等于预测不下调

`analyze_big.py` 生成 `site/screen.json`，页面据此渲染 71×71 热图。

## 这次跑出的结果

CPU 与 Space GPU 在贪心解码下前 26 个基因 token 完全一致，之后因 bf16 数值误差顺序略有差异。

符合已知生物学的例子：

- GATA1 敲低 → 珠蛋白 −HBZ/−HBG1/−HBG2 下调，髓系 +TYROBP/+CSF3R 上调
- MYC 敲低 → 核糖体合成基因下调，红系分化 +ALAS2/+GYPB 上调
- Bortezomib → 热休克蛋白 +HSP90AA1/+HSP90AB1 上调
- Panobinostat → 组蛋白 +H1-0/+H3-3B 上调，−MDM2 下调
- HDAC1、RPL5 敲低时，被敲基因本身排在下调第 1 位；MAX 与 MYC 反应相似

局限：K562 几乎没有功能性 TP53，模型对 TP53 敲低仍预测出强烈反应，且与 CDK4、EZH2 高度相似，
说明缺乏特异信号时会退回到通用敲低反应。每个扰动只取 1 个细胞、200 个 token，适合产生假设，不是结论。

## 目录

- `space_client.py` / `space_batch.py` — 走官方 Space
- `local_run.py` / `local_screen.py` — 本地 CPU
- `build_data.py` — 汇总结果
- `results/` — 全部运行输出 JSON
- `site/` — 结果页面

链接：[模型卡](https://huggingface.co/google/cellgemma-e4b) ·
[官方 Space](https://huggingface.co/spaces/google/cellgemma) ·
[推理指南](https://gemma.ai/models/cellgemma/inference/)
