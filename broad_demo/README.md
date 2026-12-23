# Broad Institute：koina / seqr / 组织内 skill 的安装与 demo 实测

环境：4 核、15 GB 内存、无 GPU 的云容器。测试的提交：koina `a2db6c8`，seqr `cc96563`。

## koina（质谱肽段预测模型服务）
`broadinstitute/koina` 是 wilhelm-lab/koina 的同源仓库，官方只支持 NVIDIA GPU。这里做了 CPU 改造：

    broad_demo/koina/setup_cpu.sh ~/koina-cpu "Prosit_2020_intensity_HCD,ms2pip_HCD2021"

- 49 个权重文件全部下载成功并通过 md5；自带测试 234 个，230 通过、4 失败。
- `setup_cpu.sh` 从全新克隆实跑过，抽选的 48 个测试全过。
- 10 个代表模型 × 11 条 iRT 肽段，本机与 koina.wilhelmlab.org 的结果最大绝对差 6.1e-5（CCS，数值为数百），谱图强度差 ≤ 1.0e-6。见 `figures/koina_cpu_vs_public.png`。
- 需要的改动：
  1. 配置里的 `KIND_GPU` 改为 CPU，副本数降为 1；
  2. 7 个 Prosit 2019/2020 权重使用仅 GPU 的 `CudnnRNN`，`cudnn2cpu.py` 改写为等价 GRU（权重不变）；
  3. 3 个 TorchScript 写死 `cuda:0`，`ts2cpu.py` 改为 cpu；
  4. 上游 Dockerfile 未锁 numpy，装到 1.26 后 MultiFrag 报错，这里锁 1.24.3。
- 4 个失败：
  - `IM2Deep`（相对差 4e-7）和 `Prosit_2024_irt_PTMs_gl`（115.68915 对 115.689156）：仅 float32 舍入，超出测试的绝对容差。
  - `Prosit_2024_irt_cit` 及其 core：瓜氨酸 `R[UNIMOD:7]` 编码为 22，而词表只有 0–21。CPU 直接报错；TensorFlow 的 GPU Gather 对越界索引返回 0，所以 GPU 上不报错，推断瓜氨酸被当成零向量。**使用该模型的瓜氨酸 iRT 前应向上游确认。**
- 15 GB 内存不能一次加载全部模型，用第二个参数选需要的。

## seqr（罕见病变异分析平台）
步骤见 `seqr/README.md`。它是 Web 平台，不含可运行的 AI 模型。
- 前端：构建成功，448/448 单测通过。
- 后端：397 个测试全过（76 + 321；其中 2 个页面测试首次失败，因为我先构建了前端，在干净目录单独重跑通过）。
- 真实服务：登录 → 1kg 示例项目 → 变异搜索。示例三人家系任意遗传模式 11 个、de novo 6 个。见 `figures/seqr_search.png`。
- 未做：用自己的 VCF 走 Hail 加载流程、全量参考库、Helm 部署；`loading_pipeline` 和 `vlm` 的测试也没跑。pipeline-runner 用桩代替。

## 组织内的 skill
| 仓库 | 用途 | 实测 |
|---|---|---|
| email-domain-skill | 报表邮箱域名脱敏 + MCP | 201 测试通过 |
| fiss-mcp | Terra 工作流 MCP + 5 个 skill | 414 测试通过；真实使用需 Terra/Google 账号 |
| dapper | 论文编码为结构化声明，3 个 skill | 1036 测试通过 |
| gnomad-skills | gnomAD 仓库的提交/PR 流程，5 个 skill | 安装脚本成功（装到临时目录）；未实际触发 |
| jx | JUMP Cell Painting 分析 | nb05、nb06 可运行；nb01 失败：清单指向的 S3 文件不存在（NoSuchKey），依赖它的 nb07 也会受影响 |

viral-ngs、Drop-seq、gnomad-browser、backstage、mccarroll_nextflow 的 skill 是各仓库的开发辅助，未测试。以上只验证了安装和代码，没有让 Claude 实际按 skill 执行任务。
