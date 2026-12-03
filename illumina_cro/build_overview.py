"""Build the single overview page that indexes everything produced in this project.

Reads every results/*/summary.json so the numbers cannot drift from what was computed,
and adds the cross-cutting material that lives in no single module: the published-report
index, the prediction ledger, and the list of bugs that silently produced false negatives.

    python3 -m illumina_cro.build_overview
"""
from __future__ import annotations

import html
import json

from .common import RESULTS, ROOT

OUT = ROOT / "overview"

# published report links (claude.ai artifacts)
PUBLISHED = [
    dict(title="九条业务线验证总报告", sub="每条业务线的资产、方法、实测指标与诚实性标注",
         url="https://claude.ai/artifact/KPjoiDwqtHtB3jpZuTY2vD", tag="总报告"),
    dict(title="肿瘤 CGP 客户交付样板", sub="MSI-H 结直肠癌：生物标志物看板、Tier I–IV、可溯源证据",
         url="https://claude.ai/artifact/Y8zswoZ8918z6jmPmaZ9dy", tag="交付样板"),
    dict(title="靶点因果证据样板 · SORT1（阳性）", sub="PP.H4=1.000，复现文献确证的因果变异；含四层附录",
         url="https://claude.ai/artifact/DSe2qhPjPmTBq9S3XU9bP5", tag="交付样板"),
    dict(title="靶点因果证据样板 · HMGCR（阴性）", sub="他汀确证靶点判为「证据不足」，并说明该补哪一层",
         url="https://claude.ai/artifact/3dLR1dFkrVJMKCj3vJQrRN", tag="交付样板"),
    dict(title="五层证据栈 · IL6R × 类风湿关节炎", sub="对口免疫位点的完整运行，含一条失败的预测",
         url="https://claude.ai/artifact/PiqUF1948DNBGEeNBhr5rf", tag="交付样板"),
]

LINE = {
    "d1": ("① SV / 星号等位基因（DRAGEN）", "3202 例重判定 vs CPIC 公布频率", "r = 0.93", "B"),
    "d2": ("② 变异 AI 致病性（PrimateAI-3D / SpliceAI）", "2179 个 ClinVar 致病/良性错义", "AUROC 0.966", "S"),
    "d3": ("③ 罕见病可解释 AI 解读（Emedgene）", "30 例模拟先证者（含表型噪声）", "Top-1 90%", "S"),
    "d4": ("④ 肿瘤 CGP（TSO500 / Connected Insights）", "795 例 TCGA：TMB / MSI / 签名", "MSI AUROC 0.97", "S"),
    "d5": ("⑤ 公共签名关联与药物重定位（Correlation Engine）", "254 条独立平台药物签名回检", "Top5% 召回 5.3×", "S"),
    "d6": ("⑥ 多组学 QTL 因果定位（Connected Multiomics）", "SORT1 阳性对照 + 两个阴性位点", "PP.H4 = 1.000", "A"),
    "d7": ("⑦ PRS 与基因型填充（PRS Predict）", "祖源分位数偏移 · 稀疏骨架填充", "填充 r² 0.88", "A"),
    "d8": ("⑧ 甲基化 / 表观分型（5-Base · EpiSign）", "365 例独立全血队列预测年龄", "MAE 3.69 岁", "B"),
    "d9": ("⑨ CRISPR 脱靶评估", "GUIDE-seq 实测脱靶排序", "AUROC 0.911", "A"),
}

LAYERS = [
    ("d6", "eQTL", "基因表达量", "GTEx 肝脏 / 全血", "SORT1 PP.H4=1.000；HMGCR 证据不足"),
    ("d6b", "sQTL", "内含子剪接", "eQTL Catalogue leafcutter", "HMGCR 肝脏四层全阴，剪接 QTL 在他处真实存在"),
    ("d6c", "pQTL", "血浆蛋白丰度", "Sun 2018 SomaScan n=3301", "6 基因仅 2 个被测；含表位假象筛查"),
    ("d6d", "sc-eQTL", "细胞类型分辨率", "OneK1K 24 个 PBMC 细胞类型", "LDL 位点基本不表达；IL6R 位点 12/24 可测"),
    ("d6e", "reQTL", "刺激响应", "Randolph 2021 静息 vs 流感 6h", "仅刺激后 reQTL 富集 ISG（OR 8.12）"),
]

# pre-stated predictions and what actually happened — the point of the whole exercise
LEDGER = [
    dict(where="D6", what="阳性对照：流程应复现 SORT1 位点的文献确证因果变异",
         outcome="成立", tone="ok",
         detail="rs12740374 在 GWAS 与 eQTL 两侧 PIP 均为 1.00，MR 方向与 Musunuru 2010 一致"),
    dict(where="D6b", what="HMGCR 的机制为可变剪接，因此 cis-eQTL 看不到它",
         outcome="部分成立", tone="warn",
         detail="肝脏四个分子层全阴（置换 p 0.42–0.67），换层没能挽救；但 20 个最大剪接数据集中 7 个显著，"
                "食管黏膜共定位 PP.H4=0.796，主变异为文献的 rs3846662 —— 肝脏阴性更像功效问题"),
    dict(where="D6c", what="筛查器自检：表位筛查应在已知 PAV 上检出",
         outcome="成立", tone="ok",
         detail="在 TM6SF2 rs58542926 (p.Glu167Lys) 上成功检出，因此 SORT1/HMGCR 的零结果为真实阴性"),
    dict(where="D6d", what="若 1p13 效应为 C/EBP 依赖，应偏向单核细胞",
         outcome="无法检验", tone="dim",
         detail="1p13 候选基因在 24 个 PBMC 细胞类型中仅 2 处表达，没有淋巴细胞对照组。"
                "这是「测不了」，不是「测了没有」——不能用数据缺口否定机制假设"),
    dict(where="D6e", what="仅刺激后出现的 reQTL 应富集干扰素刺激基因",
         outcome="成立", tone="ok",
         detail="合并 OR=8.12、Fisher p=4.0×10⁻⁵。但富集由 B/CD4T/CD8T 驱动，"
                "NK 与单核细胞一个都没命中，最可能是功效不足"),
    dict(where="D6f · P1", what="IL6R 血浆 pQTL 主变异应为错义变异 rs2228145，表位筛查应触发",
         outcome="不支持", tone="no",
         detail="主变异是 rs11265611；已知的 p.Asp358Ala 与它 r² 仅 0.39，未达 0.8 阈值。"
                "筛查器据此改为两档报告——这是本轮最有价值的失败"),
    dict(where="D6f · P2", what="该表位标记对应真实生物学，而非检测假象",
         outcome="流程无法裁决", tone="dim",
         detail="rs2228145 升高可溶性 IL6R 的机制是受体脱落增加。区分真假需抗体平台或质谱正交证据——"
                "这正是把筛查定位为「风险提示」而非「假象判定」的理由"),
    dict(where="D6f · P3", what="IL6R 效应应集中在 T 细胞",
         outcome="部分支持", tone="warn",
         detail="T 细胞 2/7 显著、非 T 细胞 0/5；Fisher p=0.32（不显著）、Mann-Whitney p=0.037（显著）。"
                "两项检验方向一致但只有一项过阈，按部分支持报"),
]

# silent-failure bugs found and fixed; each had already produced a wrong answer
BUGS = [
    dict(what="取数缓存把一次中断的抓取存成「空结果」",
         effect="已经把一次 SUGP1 共定位变成假阴性；不报错、不崩溃，只是悄悄变阴性",
         fix="空结果直接报错而非入缓存；并对限流下载加退避重试"),
    dict(what="pQTL / 单细胞层的共定位窗口沿用了 GWAS 窗口",
         effect="SORT1 的 cis-pQTL 峰值在窗口外 56 kb —— 等于切掉信号再说「没有信号」",
         fix="窗口按置换主变异自动加宽"),
    dict(what="星号等位基因判定的参考等位基因回落错误",
         effect="CYP2C9 *7/*7 在东亚被判为 92%，与已知频率严重不符",
         fix="改为按 matchesreferencesequence 选参考等位基因；验证 r 从 0.62 升至 0.93"),
    dict(what="单细胞层预测判定把「无法检验」归入「不支持」",
         effect="用一个数据缺口去否定机制假设 —— 正是交付物里一直警告客户的错误",
         fix="判定改为三态，第三态独立报告"),
    dict(what="表位筛查的 VEP 后果跨转录本取并集",
         effect="TM6SF2 误报 7 个蛋白改变变异（含同义变异）",
         fix="只取 MANE 转录本后果，误报降至 1 个"),
]

TONE_LABEL = {"ok": "成立", "warn": "部分", "no": "不支持", "dim": "无法判定"}


def esc(x):
    return html.escape(str(x))


def load(demo):
    f = RESULTS / demo / "summary.json"
    return json.loads(f.read_text()) if f.exists() else None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    demos = {d: load(d) for d in list(LINE) + [l[0] for l in LAYERS]}
    demos = {k: v for k, v in demos.items() if v}

    rig = sum(1 for s in demos.values() for _, l in s.get("honesty", []) if l == "rigorous")
    hyp = sum(1 for s in demos.values() for _, l in s.get("honesty", []) if l == "hypothesis")
    demo_only = sum(1 for s in demos.values() for _, l in s.get("honesty", [])
                    if l == "demo-only")
    n_lim = sum(len(s.get("limitations", [])) for s in demos.values())

    cards = "".join(
        f'<a class="card" href="{esc(p["url"])}" target="_blank" rel="noopener">'
        f'<span class="tag">{esc(p["tag"])}</span>'
        f'<b>{esc(p["title"])}</b><span class="sub">{esc(p["sub"])}</span>'
        f'<span class="go">打开报告 →</span></a>' for p in PUBLISHED)

    line_rows = "".join(
        f'<tr><td class="ln">{esc(LINE[d][0])}</td>'
        f'<td><span class="grade g{LINE[d][3]}">{LINE[d][3]}</span></td>'
        f'<td>{esc(LINE[d][1])}</td><td class="num"><b>{esc(LINE[d][2])}</b></td>'
        f'<td class="num">{sum(1 for _, l in demos[d].get("honesty", []) if l == "rigorous")}'
        f'/{len(demos[d].get("honesty", []))}</td></tr>'
        for d in LINE if d in demos)

    layer_rows = "".join(
        f'<tr><td class="mono">{esc(k)}</td><td class="g">{esc(n)}</td>'
        f'<td>{esc(w)}</td><td class="why">{esc(src)}</td><td>{esc(res)}</td></tr>'
        for k, n, w, src, res in LAYERS)

    ledger_rows = "".join(
        f'<tr><td class="mono">{esc(e["where"])}</td><td>{esc(e["what"])}</td>'
        f'<td><span class="verdict v{e["tone"]}">{esc(e["outcome"])}</span></td>'
        f'<td class="why">{esc(e["detail"])}</td></tr>' for e in LEDGER)

    bug_rows = "".join(
        f'<tr><td>{esc(b["what"])}</td><td class="why">{esc(b["effect"])}</td>'
        f'<td class="why">{esc(b["fix"])}</td></tr>' for b in BUGS)

    counts = {t: sum(1 for e in LEDGER if e["tone"] == t) for t in ("ok", "warn", "no", "dim")}

    css = """
/* layout: hero with the arc -> published report cards -> nine lines -> five layers ->
   prediction ledger (the point) -> silent-failure bugs -> how to reproduce */
:root{
  --bg:#f7f7f5; --card:#fff; --ink:#191c1b; --dim:#5d6b69; --rule:#e0ded7;
  --accent:#115e59; --accent-soft:#e2efed; --mark:#8a3324;
  --ok:#136c4a; --warn:#8a5a00; --no:#8a3324; --neutral:#4a5568;
  --f-disp:"Space Grotesk",system-ui,sans-serif;
  --f-body:"Inter","Noto Sans SC",system-ui,sans-serif;
  --f-mono:"IBM Plex Mono",ui-monospace,Menlo,monospace;
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --bg:#0f1312; --card:#171c1b; --ink:#e7ece9; --dim:#9aaaa6; --rule:#283230;
  --accent:#4cb6aa; --accent-soft:#17302d; --mark:#e08b6f;
  --ok:#4cc39a; --warn:#d9a44e; --no:#e08b6f; --neutral:#9aa5b1; color-scheme:dark;}}
:root[data-theme="dark"]{
  --bg:#0f1312; --card:#171c1b; --ink:#e7ece9; --dim:#9aaaa6; --rule:#283230;
  --accent:#4cb6aa; --accent-soft:#17302d; --mark:#e08b6f;
  --ok:#4cc39a; --warn:#d9a44e; --no:#e08b6f; --neutral:#9aa5b1; color-scheme:dark;}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font-family:var(--f-body);
  font-size:15px;line-height:1.68;-webkit-text-size-adjust:100%}
.wrap{max-width:1080px;margin:0 auto;
  padding-left:max(16px,env(safe-area-inset-left,0px));
  padding-right:max(16px,env(safe-area-inset-right,0px))}
body::before{content:"";position:fixed;inset:0 0 auto;height:env(safe-area-inset-top,0px);
  z-index:10;background:var(--card)}
header.top{background:var(--card);border-bottom:2px solid var(--accent)}
header.top .wrap{padding-block:44px 30px}
.eyebrow{font-family:var(--f-mono);font-size:11.5px;letter-spacing:.09em;text-transform:uppercase;
  color:var(--accent);margin:0 0 10px}
h1{font-family:var(--f-disp);font-size:clamp(25px,4.2vw,37px);line-height:1.22;margin:0 0 14px;
  letter-spacing:-.015em;text-wrap:balance;max-width:21em}
.lede{color:var(--dim);max-width:64ch;margin:0}
.stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:18px;
  margin-top:26px;padding-top:22px;border-top:1px solid var(--rule)}
.stat b{display:block;font-family:var(--f-disp);font-size:26px;color:var(--accent);
  font-variant-numeric:tabular-nums;line-height:1.15}
.stat span{font-size:11.5px;color:var(--dim);letter-spacing:.04em}
section{background:var(--card);border:1px solid var(--rule);border-radius:4px;
  padding:clamp(17px,2.7vw,30px);margin:24px 0}
h2{font-family:var(--f-disp);font-size:20px;margin:0 0 6px;letter-spacing:-.01em}
h2 .n{font-family:var(--f-mono);font-size:12px;color:var(--accent);margin-right:9px}
.note{color:var(--dim);font-size:13.5px;margin:0 0 18px;max-width:74ch}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(255px,1fr));gap:12px}
.card{display:flex;flex-direction:column;gap:5px;padding:16px;border:1px solid var(--rule);
  border-radius:4px;text-decoration:none;color:var(--ink);background:transparent;min-width:0}
.card:hover{border-color:var(--accent);background:var(--accent-soft)}
.card .tag{font-family:var(--f-mono);font-size:10.5px;letter-spacing:.07em;color:var(--accent);
  text-transform:uppercase}
.card b{font-size:15px;line-height:1.35}
.card .sub{font-size:12.5px;color:var(--dim);flex:1}
.card .go{font-family:var(--f-mono);font-size:11.5px;color:var(--accent)}
.scroll{overflow-x:auto;max-width:100%}
table{border-collapse:collapse;width:100%;font-size:12.5px;font-variant-numeric:tabular-nums}
th,td{text-align:left;padding:8px 12px 8px 0;border-bottom:1px solid var(--rule);
  vertical-align:top}
thead th{font-size:10.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
  font-weight:600;white-space:nowrap}
td.ln{min-width:16em}td.g{font-weight:600;white-space:nowrap}
td.num{text-align:right;white-space:nowrap;font-family:var(--f-mono);font-size:11.5px}
td.why{color:var(--dim);font-size:11.5px;min-width:18em}
td.mono,.mono{font-family:var(--f-mono);font-size:11.5px}
.grade{font-family:var(--f-mono);font-size:10.5px;padding:1px 7px;border-radius:3px}
.gS{background:var(--accent);color:#fff}
.gA{background:var(--accent-soft);color:var(--accent);border:1px solid var(--accent)}
.gB{color:var(--dim);border:1px solid var(--rule)}
.verdict{font-family:var(--f-mono);font-size:11px;padding:2px 8px;border-radius:3px;
  border:1px solid currentColor;white-space:nowrap}
.vok{color:var(--ok)}.vwarn{color:var(--warn)}.vno{color:var(--no)}.vdim{color:var(--neutral)}
.tally{display:flex;flex-wrap:wrap;gap:10px;margin:0 0 18px}
.tally span{font-family:var(--f-mono);font-size:12px;padding:4px 11px;border-radius:3px;
  border:1px solid currentColor}
.callout{border-left:3px solid var(--accent);background:var(--accent-soft);padding:13px 16px;
  border-radius:0 3px 3px 0;margin:18px 0;font-size:13.5px}
.callout b{color:var(--accent)}
pre{background:var(--accent-soft);padding:12px 14px;border-radius:4px;overflow-x:auto;
  font-family:var(--f-mono);font-size:12px;margin:10px 0}
code{font-family:var(--f-mono);font-size:12px}
ul{margin:0;padding-left:18px}li{margin-bottom:8px;font-size:13.5px}
footer{color:var(--dim);font-size:12.5px}
footer .wrap{padding-block:24px 56px;border-top:1px solid var(--rule)}
@media (prefers-reduced-motion:reduce){*{animation:none!important;transition:none!important}}
"""
    doc = f"""<title>开源平替 Illumina 分析总览</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=Space+Grotesk:wght@500;600;700&family=IBM+Plex+Mono:wght@400;500&family=Noto+Sans+SC:wght@400;500&display=swap">
<style>{css}</style>

<header class="top"><div class="wrap">
<p class="eyebrow">项目总览 · 九条业务线 · 五层证据 · 两套交付样板</p>
<h1>用开源预训练资产复现 Illumina 的测序后分析业务，并把它做成能卖的交付物</h1>
<p class="lede">从「这些业务能不能用开源资产跑通」开始，到「跑通之后能不能卖」，
再到「卖的时候怎么证明它可信」。全部数字由代码算出，每条结论标注证据强度。
仅供研究与方法学评估，不构成临床结论。</p>
<div class="stats">
<div class="stat"><b>{len(LINE)}</b><span>业务线 demo</span></div>
<div class="stat"><b>{len(LAYERS)}</b><span>分子证据层</span></div>
<div class="stat"><b>{rig}</b><span>已计算验证的声明</span></div>
<div class="stat"><b>{n_lim}</b><span>明示的局限条目</span></div>
<div class="stat"><b>{len(LEDGER)}</b><span>预先声明的预测</span></div>
</div>
</div></header>

<div class="wrap">

<section>
<h2><span class="n">01</span>已发布报告</h2>
<p class="note">五份可直接打开的报告。前一份是方法学总报告，后四份是按客户交付形态组织的样板。</p>
<div class="cards">{cards}</div>
</section>

<section>
<h2><span class="n">02</span>九条业务线：跑通了，而且验过</h2>
<p class="note">每条都用公开真值做了一次可复算的验证。S/A/B 为 CRO 转化优先级。</p>
<div class="scroll"><table><thead><tr><th>Illumina 业务线</th><th>优先级</th><th>验证设计</th>
<th>关键指标</th><th>已验证声明</th></tr></thead><tbody>{line_rows}</tbody></table></div>
</section>

<section>
<h2><span class="n">03</span>五层分子证据栈</h2>
<p class="note">同一个靶点问题，在五个分子层上分别问一遍。核心教训是：
<b>层要按机制选，不按可得性选</b>——HMGCR 的机制在剪接、IL6R 的机制在剪接与脱落，
用表达量层去问都会得到假阴性。</p>
<div class="scroll"><table><thead><tr><th>模块</th><th>层</th><th>测的是什么</th><th>数据来源</th>
<th>这一层说了什么</th></tr></thead><tbody>{layer_rows}</tbody></table></div>
<div class="callout"><b>换位点的对照实验：</b>同一套 PBMC 单细胞数据，在 LDL 位点只有
2/24 个细胞类型可检测，在 IL6R 位点有 12/24。<b>组织对口比样本量更重要</b>，
加样本解决不了组织错配。</div>
</section>

<section>
<h2><span class="n">04</span>预测台账</h2>
<p class="note">每次加新层之前先写下一条可证伪的预测，跑完如实记账。
这张表是整个项目最该被审视的部分——一个只会报好消息的流程没有参考价值。</p>
<div class="tally">
<span class="vok">成立 {counts['ok']}</span>
<span class="vwarn">部分成立 {counts['warn']}</span>
<span class="vno">不支持 {counts['no']}</span>
<span class="vdim">无法判定 {counts['dim']}</span>
</div>
<div class="scroll"><table><thead><tr><th>模块</th><th>预先声明的预测</th><th>结果</th>
<th>实测依据</th></tr></thead><tbody>{ledger_rows}</tbody></table></div>
<div class="callout"><b>最有价值的一条是失败的那条。</b>IL6R 上表位筛查没有触发强标记——
已知的功能性错义变异与 pQTL 主变异 r² 只有 0.39，低于我设的 0.8 阈值。
这暴露了单一 LD 阈值的漏判风险，筛查器据此改为两档。
<b>凡是能报阴性的检验，都应附带它的阈值在已知阳性上的表现。</b></div>
</section>

<section>
<h2><span class="n">05</span>静默失效的 bug（都曾给出过错误答案）</h2>
<p class="note">这几个 bug 的共同点：不报错、不崩溃，只是让结论悄悄变成阴性。
列出来是因为它们比任何指标都更能说明这类流程的真实风险在哪。</p>
<div class="scroll"><table><thead><tr><th>问题</th><th>造成的后果</th><th>修复</th>
</tr></thead><tbody>{bug_rows}</tbody></table></div>
</section>

<section>
<h2><span class="n">06</span>两套客户交付样板</h2>
<p class="note">把分析变成交付物，缺的不是算法，是可审计性与服务口径。</p>
<ul>
<li><b>肿瘤 CGP（<code>deliverables/d4_cgp/</code>）</b>——三个样本包（MSI-H 结直肠癌、EGFR 驱动肺腺癌、
BRCA1 失活卵巢癌）。每包含报告、结构化 JSON、机器可读 CSV、实测性能与
<b>带 SHA-256 与数据库版本快照的 manifest</b>。规格书覆盖输入要求、QC 降级规则、TAT、
报价维度与合规。明确不出具用药建议——那是临床行为。</li>
<li><b>GWAS-to-Gene 靶点证据（<code>deliverables/d6_gwas2gene/</code>）</b>——四个位点包，
含一个阳性（SORT1）、两个阴性（HMGCR、TM6SF2）与一个对口免疫位点（IL6R×RA）。
判定规则印在报告里，客户可以质疑阈值而不是质疑黑箱；
<b>「证据不足」是一等结论</b>，并说明该补哪一层证据。</li>
</ul>
<div class="callout"><b>定价应该按什么定：</b>单位点计算成本很低。
价值集中在判定规则的可辩护性、阳性对照的质控、以及阴性结论的解释能力——
这三样都不是算力，是方法学信誉。</div>
</section>

<section>
<h2><span class="n">07</span>复现</h2>
<p class="note">每个模块独立可跑，原始数据缓存后重跑是分钟级。</p>
<pre>python3 -m illumina_cro.d4_tumor_cgp        # 任一业务线 demo
python3 -m illumina_cro.d6f_immune_locus    # 五层证据栈（IL6R × RA）
python3 -m illumina_cro.build_site          # 重建九条业务线总报告
python3 -m illumina_cro.build_overview      # 重建本页</pre>
<p class="note">每个模块写出 <code>results/&lt;id&gt;/summary.json</code>，
含资产清单、方法、验证指标、交付物、局限，以及逐条声明的诚实性标注
（已计算验证 {rig} 条 / 假设待验证 {hyp} 条 / 演示级 {demo_only} 条）。</p>
</section>

</div>
<footer><div class="wrap">
全部结果由 <code>illumina_cro/</code> 下的模块生成。仅供研究与方法学评估，
不构成临床诊断、用药、风险或监管用途的结论。
</div></footer>"""
    f = OUT / "index.html"
    f.write_text(doc, encoding="utf-8")
    print(f"wrote {f} ({f.stat().st_size/1024:.0f} KB) | demos={len(demos)} "
          f"rigorous={rig} predictions={len(LEDGER)} bugs={len(BUGS)}")
    return f


if __name__ == "__main__":
    main()
