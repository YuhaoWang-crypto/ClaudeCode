"""D4 deliverable template — turn one sample's CGP result into a client package.

Produces, per sample, under illumina_cro/deliverables/d4_cgp/<sample>/ :

    report.html          designed single-file report (the thing the client reads)
    report.json          schema-versioned payload for the client's own systems
    variants_tiered.csv  every variant with tier + reason
    evidence.csv         knowledge-base evidence rows with provenance (CIViC EID etc.)
    trials.csv           recruiting-trial matches with NCT ids
    manifest.json        package contents + SHA-256 + database snapshot versions

RESEARCH USE ONLY. The report is an evidence-retrieval document for research
customers: knowledge-base hits are reported with their provenance, not as
treatment recommendations, and nothing here is reviewed by a clinician or
validated as a clinical test.

    python3 -m illumina_cro.d4_client_report            # all demo samples
    python3 -m illumina_cro.d4_client_report CRC_MSI_H  # one
"""
from __future__ import annotations

import hashlib
import html
import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .common import RESULTS, ROOT

D4 = RESULTS / "d4"
PKG = ROOT / "deliverables" / "d4_cgp"
PIPELINE_VERSION = "cgp-ruo/0.1.0"
SCHEMA_VERSION = "cgp-report/1.0"

# Database snapshot — what a client audit asks for first.
DB_SNAPSHOT = [
    ("COSMIC SBS reference signatures", "v3.4 (GRCh37)", "外显子三核苷酸频率重归一化（hg19）"),
    ("CIViC", "GraphQL API, ACCEPTED 证据，运行日快照", "证据等级 A–E，含 EID 可溯源"),
    ("Cancer Hotspots", "v2", "热点密码子判定"),
    ("OncoKB 基因列表", "公开策展列表（ONCOGENE / TSG 角色）", "仅用基因角色，未用其分级内容"),
    ("Ensembl VEP", "GRCh37 REST + AlphaMissense / CADD", "VUS 功能性预测"),
    ("ClinicalTrials.gov", "API v2，运行日快照", "RECRUITING 状态筛选"),
    ("参照队列", "TCGA PanCancer Atlas（cBioPortal API，795 例 / 6 癌种）", "TMB·MSI·签名的人群分位数参照"),
    ("参考基因组", "hg19 / GRCh37（refGene CDS 区间）", "panel TMB 的 CDS 长度定义"),
]

# Analytical performance, copied from the cohort validation run (not re-asserted here).
PERF_KEYS = [
    ("TMB 与 cBioPortal 公布值一致性", "WES_TMB_vs_cBioPortal_spearman", "Spearman ρ", ""),
    ("模拟 panel TMB vs 全外显子 TMB", "panelTMB_vs_WES_spearman", "Spearman ρ", ""),
    ("TMB≥10 阈值判定总体一致率", "TMB10_overall_agreement", "", "PPA/NPA 见附录"),
    ("MSI 判别（vs MANTIS≥0.4）", "MSI_AUROC_homopolymer_indel_per_Mb", "AUROC", ""),
    ("MSI 灵敏度 / 特异度（Youden 阈值）", "MSI_sens@cut", "灵敏度", "同阈值特异度见附录"),
    ("HRD 签名（SBS3 vs BRCA1/2 体细胞失活）", "SBS3_AUROC_BRCA12_status_OV+BRCA", "AUROC", "弱，见局限"),
    ("吸烟签名 SBS4（LUAD vs 其他）", "SBS4_AUROC_LUAD_vs_other", "AUROC", ""),
]

TIER_DESC = {
    "Tier I": ("具强临床意义", "本癌种中有 A/B 级预测性或预后证据"),
    "Tier II": ("具潜在临床意义", "跨癌种证据、或本癌种较低等级证据"),
    "Tier III": ("意义未明（致癌候选）", "热点 / 抑癌基因失活 / 模型预测致病，但缺知识库证据"),
    "Tier IV": ("良性或可能良性", "无致癌证据，按被动突变处理"),
}


def esc(x):
    return html.escape(str(x))


def sha256(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def pct_rank(series, value):
    s = pd.to_numeric(series, errors="coerce").dropna()
    if not len(s) or value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    return round(float((s < value).mean() * 100), 1)


def find_samples():
    out = []
    for p in sorted(D4.glob("client_*_report.json")):
        r = json.loads(p.read_text())
        stem = p.name[len("client_"):-len("_report.json")]
        out.append((r["label"], stem, r))
    return out


# --------------------------------------------------------------------------- HTML
def kpi(label, value, sub, tone="neutral"):
    return (f'<div class="kpi {tone}"><span class="k-lab">{esc(label)}</span>'
            f'<b class="k-val">{esc(value)}</b><span class="k-sub">{esc(sub)}</span></div>')


def num(v, fmt="{:.3f}", dash="—"):
    """Format a possibly-missing number without tripping over nested quotes."""
    if isinstance(v, (int, float)) and v == v:
        return fmt.format(v)
    return dash if v is None or v != v else str(v)


def var_rows(rows, show_reason=True):
    out = []
    for v in rows:
        am = num(v.get("AlphaMissense"))
        cadd = num(v.get("CADD"), "{:.1f}")
        vaf = num(v.get("VAF"), "{:.2f}")
        tier = v.get("tier", "")
        out.append(
            f'<tr><td class="g">{esc(v.get("gene"))}</td><td class="mono">{esc(v.get("protein") or "—")}</td>'
            f'<td>{esc(v.get("type", "").replace("_", " "))}</td>'
            f'<td class="num">{esc(vaf)}</td>'
            f'<td>{esc(v.get("oncokb_role") or "—")}</td>'
            f'<td>{"是" if v.get("hotspot") else "否"}</td>'
            f'<td class="num">{am}</td><td class="num">{cadd}</td>'
            f'<td class="num">{esc(v.get("civic_items", 0))}</td>'
            f'<td><span class="tier t{tier[-4:].strip().replace(" ", "")}">{esc(tier)}</span></td>'
            + (f'<td class="why">{esc(v.get("tier_reason"))}</td>' if show_reason else "")
            + "</tr>")
    return "".join(out)


def build_html(rep, ev, tr, ctx, figure_name):
    b = rep["biomarkers"]
    s = rep["sample"]
    tier_counts = rep.get("tier_counts", {})
    tmb = b.get("TMB_WES")
    raw_hrd = str(b.get("HRD_call_ours", "—"))
    ctx["hrd_short"] = ("阳性（签名）" if raw_hrd.startswith("HRD-signature+")
                        else "阴性 / 不确定" if "indeterminate" in raw_hrd or "−" in raw_hrd
                        else raw_hrd)
    ctx["hrd_detail"] = "SBS3 暴露 " + num(b.get("SBS3_fraction")) + f" · 原始判定 {raw_hrd}"
    tmb_pct = ctx["tmb_pct"]
    msi_pct = ctx["msi_pct"]

    kpis = "".join([
        kpi("TMB（全外显子）", num(tmb, "{:.1f}"),
            "mut/Mb" + (f" · 同癌种第 {tmb_pct} 百分位" if tmb_pct is not None else ""),
            "hi" if b.get("TMB_high(>=10)") else "neutral"),
        kpi("模拟 panel TMB", num(b.get("TMB_panel_insilico"), "{:.1f}"),
            "mut/Mb · IMPACT468 1.177 Mb CDS"),
        kpi("MSI 状态", b.get("MSI_call_ours", "—"),
            "同源聚合物 indel " + num(b.get("MSI_proxy_hp_indel_per_Mb"), "{:.2f}") + "/Mb"
            + (f" · 第 {msi_pct} 百分位" if msi_pct is not None else ""),
            "hi" if str(b.get("MSI_call_ours", "")).startswith("MSI-H") else "neutral"),
        kpi("HRD 签名", ctx["hrd_short"], ctx["hrd_detail"],
            "hi" if ctx["hrd_short"].startswith("阳性") else "neutral"),
        kpi("MMR 签名负荷", num(b.get("MMR_signature_fraction"), "{:.2f}"),
            "SBS6/15/20/26/44 合计占比"),
        kpi("签名拟合所用 SNV", num(b.get("n_SNV_for_signatures"), "{:,.0f}"),
            "<25 时签名结果判为不确定"),
    ])

    ev_rows = "".join(
        f'<tr><td class="g">{esc(r["gene"])}</td><td class="mono">{esc(r.get("variant") or "—")}</td>'
        f'<td>{esc(r.get("profile"))}</td><td>{esc(r.get("therapy"))}</td>'
        f'<td>{esc(str(r.get("significance", "")).title())}</td>'
        f'<td><span class="lvl">{esc(r.get("level"))}</span></td>'
        f'<td>{esc(r.get("disease"))}</td>'
        f'<td class="mono src">{esc(r.get("civic_eid"))}</td></tr>'
        for r in ev)

    tr_rows = "".join(
        f'<tr><td class="mono"><a href="https://clinicaltrials.gov/study/{esc(t["nct"])}" '
        f'target="_blank" rel="noopener">{esc(t["nct"])}</a></td>'
        f'<td>{esc(t.get("phase", "").replace("PHASE", "Phase "))}</td>'
        f'<td class="ttl">{esc(t.get("title"))}</td>'
        f'<td class="why">{esc(str(t.get("interventions"))[:120])}</td>'
        f'<td class="mono src">{esc(t.get("query"))}</td></tr>'
        for t in tr)

    perf_rows = []
    for lbl, key, unit, note in PERF_KEYS:
        if key not in ctx["perf"]:
            continue
        perf_rows.append(f'<tr><td>{esc(lbl)}</td><td class="mono num">'
                         f'{esc(num(ctx["perf"][key]))}</td><td>{esc(unit)}</td>'
                         f'<td class="why">{esc(note)}</td></tr>')
    perf = "".join(perf_rows)

    dbs = "".join(f'<tr><td>{esc(n)}</td><td class="mono">{esc(v)}</td><td class="why">{esc(u)}</td></tr>'
                  for n, v, u in DB_SNAPSHOT)

    tiers = "".join(
        f'<tr><td><span class="tier t{k[-4:].strip().replace(" ", "")}">{esc(k)}</span></td>'
        f'<td>{esc(TIER_DESC.get(k, ("", ""))[0])}</td>'
        f'<td class="num">{v:,}</td><td class="why">{esc(TIER_DESC.get(k, ("", ""))[1])}</td></tr>'
        for k, v in sorted(tier_counts.items()))

    css = """
/* layout: report masthead -> RUO banner -> KPI board -> tiered findings ->
   evidence with provenance -> trials -> methods/performance -> limitations  */
:root{
  --paper:#fbfaf7; --card:#fff; --ink:#15211f; --dim:#5a6b68; --rule:#dcd9d1;
  --accent:#115e59; --accent-soft:#e3f0ee; --mark:#8a3324;
  --hi:#0f766e; --warn:#8a5a00; --flat:#4b5563;
  --t1:#8a3324; --t2:#8a5a00; --t3:#3f5486; --t4:#6b7280;
  --f-disp:"Space Grotesk",system-ui,sans-serif;
  --f-body:"Inter","Noto Sans SC",system-ui,sans-serif;
  --f-mono:"IBM Plex Mono",ui-monospace,Menlo,monospace;
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --paper:#0f1413; --card:#161d1c; --ink:#e6ece9; --dim:#9aaaa6; --rule:#28322f;
  --accent:#4cb6aa; --accent-soft:#17302d; --mark:#e08b6f;
  --hi:#4cb6aa; --warn:#d9a44e; --flat:#9ca3af;
  --t1:#e08b6f; --t2:#d9a44e; --t3:#93a7dd; --t4:#9ca3af; color-scheme:dark;}}
:root[data-theme="dark"]{
  --paper:#0f1413; --card:#161d1c; --ink:#e6ece9; --dim:#9aaaa6; --rule:#28322f;
  --accent:#4cb6aa; --accent-soft:#17302d; --mark:#e08b6f;
  --hi:#4cb6aa; --warn:#d9a44e; --flat:#9ca3af;
  --t1:#e08b6f; --t2:#d9a44e; --t3:#93a7dd; --t4:#9ca3af; color-scheme:dark;}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font-family:var(--f-body);
  font-size:14.5px;line-height:1.65;-webkit-text-size-adjust:100%}
.wrap{max-width:1000px;margin:0 auto;
  padding-left:max(16px,env(safe-area-inset-left,0px));
  padding-right:max(16px,env(safe-area-inset-right,0px))}
body::before{content:"";position:fixed;inset:0 0 auto;height:env(safe-area-inset-top,0px);
  z-index:10;background:var(--card)}
.mast{background:var(--card);border-bottom:2px solid var(--accent)}
.mast .wrap{padding-block:34px 24px}
.eyebrow{font-family:var(--f-mono);font-size:11.5px;letter-spacing:.09em;text-transform:uppercase;
  color:var(--accent);margin:0 0 8px}
h1{font-family:var(--f-disp);font-size:clamp(22px,3.6vw,31px);margin:0 0 6px;letter-spacing:-.015em;
  text-wrap:balance}
.sampleline{font-family:var(--f-mono);font-size:13px;color:var(--dim);margin:0}
.meta{display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:12px 22px;
  margin-top:20px;padding-top:18px;border-top:1px solid var(--rule)}
.meta div span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;
  color:var(--dim)}
.meta div b{font-family:var(--f-mono);font-weight:500;font-size:13px}
.ruo{background:var(--accent-soft);border-left:3px solid var(--mark)}
.ruo .wrap{padding-block:13px}
.ruo p{margin:0;font-size:13px;color:var(--ink)}
.ruo b{color:var(--mark)}
section{background:var(--card);border:1px solid var(--rule);border-radius:4px;
  padding:clamp(16px,2.6vw,28px);margin:22px 0}
h2{font-family:var(--f-disp);font-size:18px;margin:0 0 4px;letter-spacing:-.01em}
h2 .n{font-family:var(--f-mono);font-size:12px;color:var(--accent);margin-right:9px}
.note{color:var(--dim);font-size:13px;margin:0 0 16px;max-width:72ch}
.board{display:grid;grid-template-columns:repeat(auto-fit,minmax(178px,1fr));gap:10px}
.kpi{background:var(--card);border:1px solid var(--rule);border-radius:3px;
  padding:14px 16px;min-width:0}
.k-lab{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--dim)}
.k-val{display:block;font-family:var(--f-disp);font-size:24px;line-height:1.25;margin:3px 0 2px;
  font-variant-numeric:tabular-nums;overflow-wrap:anywhere}
.kpi.hi .k-val{color:var(--hi)}
.k-sub{display:block;font-size:11.5px;color:var(--dim);overflow-wrap:anywhere}
.scroll{overflow-x:auto;max-width:100%}
table{border-collapse:collapse;width:100%;font-size:12.5px;font-variant-numeric:tabular-nums}
th,td{text-align:left;padding:7px 11px 7px 0;border-bottom:1px solid var(--rule);
  vertical-align:top}
thead th{font-size:10.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
  font-weight:600;white-space:nowrap}
td.g{font-weight:600;white-space:nowrap}
td.mono,.mono{font-family:var(--f-mono);font-size:11.5px}
td.num{text-align:right;white-space:nowrap;font-family:var(--f-mono);font-size:11.5px}
td.why{color:var(--dim);font-size:11.5px;min-width:14em}
td.ttl{min-width:20em}
td.src{color:var(--dim)}
a{color:var(--accent)}
.tier{font-family:var(--f-mono);font-size:10.5px;padding:1px 7px;border-radius:3px;
  border:1px solid currentColor;white-space:nowrap}
.tierI,.tI{color:var(--t1)}.tierII,.tII{color:var(--t2)}
.tier.tI{color:var(--t1)}.tier.tII{color:var(--t2)}.tier.tIII{color:var(--t3)}.tier.tIV{color:var(--t4)}
.lvl{font-family:var(--f-mono);font-size:10.5px;padding:1px 6px;border-radius:3px;
  background:var(--accent-soft);color:var(--accent);white-space:nowrap}
figure{margin:18px 0 0}
figure img{display:block;width:100%;border:1px solid var(--rule);border-radius:3px;background:#fff}
figcaption{font-family:var(--f-mono);font-size:11px;color:var(--dim);margin-top:7px}
ul{margin:0;padding-left:18px}
li{margin-bottom:7px;font-size:13.5px}
ul.lim li{color:var(--ink)}
.files code{font-family:var(--f-mono);font-size:11px;background:var(--accent-soft);
  color:var(--accent);padding:2px 7px;border-radius:3px}
.files{display:flex;flex-wrap:wrap;gap:6px;margin:0}
footer{color:var(--dim);font-size:12px}
footer .wrap{padding-block:22px 54px;border-top:1px solid var(--rule)}
@media (prefers-reduced-motion:reduce){*{animation:none!important;transition:none!important}}
"""
    return f"""<title>肿瘤 CGP 分子画像报告</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=Space+Grotesk:wght@500;600;700&family=IBM+Plex+Mono:wght@400;500&family=Noto+Sans+SC:wght@400;500&display=swap">
<style>{css}</style>

<header class="mast"><div class="wrap">
<p class="eyebrow">肿瘤综合基因组分析 · 研究用样板报告</p>
<h1>体细胞变异分级与生物标志物解读报告</h1>
<p class="sampleline">样本 {esc(s)} · {esc(rep['tumor'])} · 场景标签 {esc(rep['label'])}</p>
<div class="meta">
<div><span>报告编号</span><b>{esc(ctx['report_id'])}</b></div>
<div><span>分析流程版本</span><b>{esc(PIPELINE_VERSION)}</b></div>
<div><span>报告生成日期</span><b>{esc(ctx['date'])}</b></div>
<div><span>样本来源</span><b>{esc(ctx['source'])}</b></div>
<div><span>检测范围</span><b>全外显子体细胞突变</b></div>
<div><span>配对正常对照</span><b>有（TCGA tumor–normal）</b></div>
</div>
</div></header>

<div class="ruo"><div class="wrap"><p><b>仅供研究使用（Research Use Only）。</b>
本报告由自动化流程生成，未经临床医师或分子病理专家审核，不构成诊断、治疗或用药建议，
不得用于临床决策。下文「知识库证据」一节是按变异-疾病自动检索到的公开文献证据条目及其出处，
请以原始文献与各自适应症为准。</p></div></div>

<div class="wrap">

<section>
<h2><span class="n">01</span>生物标志物看板</h2>
<p class="note">百分位为该样本在同癌种 TCGA 参照队列（{esc(ctx['cohort_n_tumor'])} 例
{esc(rep['tumor'])}）中的位置，用于判断数值是否异常，而非临床分层阈值。</p>
<div class="board">{kpis}</div>
<figure><img src="{esc(figure_name)}" alt="SBS96 mutational signature profile">
<figcaption>{esc(figure_name)} · 96 通道三核苷酸突变谱与 COSMIC SBS v3.4 拟合结果</figcaption></figure>
</section>

<section>
<h2><span class="n">02</span>变异分级汇总</h2>
<p class="note">按 AMP/ASCO/CAP 四级框架的简化实现（Tier I–IV）。分级依据与证据条数逐条给出，
可追溯到具体知识库记录。</p>
<div class="scroll"><table><thead><tr><th>分级</th><th>含义</th><th>变异数</th><th>判定口径</th>
</tr></thead><tbody>{tiers}</tbody></table></div>
</section>

<section>
<h2><span class="n">03</span>Tier I / II 变异明细</h2>
<p class="note">具临床意义或潜在临床意义的变异，共 {len(rep.get('tier_I_II', []))} 个。</p>
<div class="scroll"><table><thead><tr><th>基因</th><th>蛋白改变</th><th>变异类型</th><th>VAF</th>
<th>基因角色</th><th>热点</th><th>AlphaMissense</th><th>CADD</th><th>CIViC 条目</th><th>分级</th>
<th>判定依据</th></tr></thead><tbody>{var_rows(rep.get('tier_I_II', []))}</tbody></table></div>
</section>

<section>
<h2><span class="n">04</span>知识库证据检索结果</h2>
<p class="note">自动检索到的公开知识库证据条目，按变异/生物标志物与癌种匹配。
「出处」列给出 CIViC 证据 ID 或规则来源，便于复核；证据等级沿用各知识库自身定义。
<b>此表为证据检索结果，不是治疗建议。</b></p>
<div class="scroll"><table><thead><tr><th>基因/标志物</th><th>变异</th><th>分子特征</th>
<th>相关药物</th><th>证据方向</th><th>等级</th><th>疾病背景</th><th>出处</th>
</tr></thead><tbody>{ev_rows}</tbody></table></div>
</section>

<section>
<h2><span class="n">05</span>在招临床试验匹配</h2>
<p class="note">按癌种 + 分子特征在 ClinicalTrials.gov 检索 RECRUITING 状态研究，未做地域与
入排细节过滤，仅作研究线索。</p>
<div class="scroll"><table><thead><tr><th>NCT</th><th>期别</th><th>研究标题</th><th>干预</th>
<th>检索式</th></tr></thead><tbody>{tr_rows}</tbody></table></div>
</section>

<section>
<h2><span class="n">06</span>Tier III 致癌候选（研究线索）</h2>
<p class="note">缺少知识库证据、但具热点位置 / 抑癌基因失活 / 模型预测致病特征的变异，
适合作为功能验证或队列富集的候选。</p>
<div class="scroll"><table><thead><tr><th>基因</th><th>蛋白改变</th><th>变异类型</th><th>VAF</th>
<th>基因角色</th><th>热点</th><th>AlphaMissense</th><th>CADD</th><th>CIViC 条目</th><th>分级</th>
<th>判定依据</th></tr></thead><tbody>{var_rows(rep.get('top_tier_III', []))}</tbody></table></div>
</section>

<section>
<h2><span class="n">07</span>分析性能（队列验证实测值）</h2>
<p class="note">以下为本流程在 {esc(ctx['perf'].get('cohort_n', '—'))} 例 TCGA 公开队列上的实测性能，
非厂商宣称值。完整验证数据见随包交付的 <code>cohort_validation.json</code>。</p>
<div class="scroll"><table><thead><tr><th>验证项</th><th>数值</th><th>口径</th><th>备注</th>
</tr></thead><tbody>{perf}</tbody></table></div>
</section>

<section>
<h2><span class="n">08</span>数据库与参考资源快照</h2>
<p class="note">知识库内容随时间更新，同一样本在不同日期重跑可能得到不同证据条目。
下表为本次分析实际调用的版本。</p>
<div class="scroll"><table><thead><tr><th>资源</th><th>版本 / 快照</th><th>用途</th>
</tr></thead><tbody>{dbs}</tbody></table></div>
</section>

<section>
<h2><span class="n">09</span>局限与适用边界</h2>
<ul class="lim">
<li><b>非临床检测。</b>流程未经 CAP/CLIA 或 NMPA 体系验证，无室间质评数据，结果不可用于诊疗决策。</li>
<li><b>仅覆盖体细胞 SNV/Indel。</b>未纳入拷贝数扩增、基因融合、大片段重排与表达层证据；
阴性结果不等于不存在相应变异。</li>
<li><b>胚系变异未区分。</b>本例使用 TCGA 配对肿瘤-正常数据；若客户为 tumor-only 样本，
需额外的胚系过滤步骤，假阳性率与本报告不可直接比较。</li>
<li><b>HRD 判定弱。</b>SBS3 对 BRCA1/2 失活的判别 AUROC 仅 0.68，且在突变数少时不稳定；
HRD 结论须以 CNV scar 评分或正交检测确认。</li>
<li><b>MSI 为替代指标。</b>基于同源聚合物 indel 密度的代理指标，阈值在同一队列上选取与评估，
性能可能偏乐观；临床判读需 PCR/IHC 或经验证的 MSI 检测。</li>
<li><b>证据匹配为字符串规则。</b>未处理联合用药特征、融合、扩增与表达标志物；
证据等级与适应症以原始知识库与药品说明书为准。</li>
</ul>
</section>

<section>
<h2><span class="n">10</span>随包交付文件</h2>
<p class="note">同一结果同时提供机器可读版本，便于客户侧系统直接接入。</p>
<p class="files">{''.join(f'<code>{esc(f)}</code>' for f in ctx['files'])}</p>
</section>

</div>
<footer><div class="wrap">
{esc(ctx['report_id'])} · 流程 {esc(PIPELINE_VERSION)} · 数据结构 {esc(SCHEMA_VERSION)} ·
生成于 {esc(ctx['date'])}。本报告仅供研究使用，不用于临床诊断或治疗决策。
</div></footer>"""


# --------------------------------------------------------------------------- package
def build_package(label, stem, rep):
    out = PKG / label
    out.mkdir(parents=True, exist_ok=True)
    cohort = pd.read_csv(D4 / "cohort_features.csv").rename(columns={"Unnamed: 0": "sample"})
    perf = json.loads((D4 / "cohort_validation.json").read_text())
    same = cohort[cohort.tumor == rep["tumor"]]
    b = rep["biomarkers"]
    ctx = {
        "report_id": f"CGP-RUO-{label}-{time.strftime('%Y%m%d')}",
        "date": time.strftime("%Y-%m-%d"),
        "source": "TCGA PanCancer Atlas（公开数据，作为样板样本）",
        "cohort_n_tumor": len(same),
        "tmb_pct": pct_rank(same.TMB_ours, b.get("TMB_WES")),
        "msi_pct": pct_rank(same.hp_indel_per_mb, b.get("MSI_proxy_hp_indel_per_Mb")),
        "perf": perf,
    }
    # machine-readable copies
    src = {
        "variants_tiered.csv": D4 / f"client_{stem}_variants_tiered.csv",
        "evidence.csv": D4 / f"client_{stem}_therapies.csv",
        "trials.csv": D4 / f"client_{stem}_trials.csv",
    }
    for name, p in src.items():
        shutil.copy(p, out / name)
    fig_src = next(D4.glob(f"client_{rep['label']}_sbs96.png"))
    fig_name = "signature_sbs96.png"
    shutil.copy(fig_src, out / fig_name)
    shutil.copy(D4 / "cohort_validation.json", out / "cohort_validation.json")

    payload = {
        "schema_version": SCHEMA_VERSION,
        "pipeline_version": PIPELINE_VERSION,
        "report_id": ctx["report_id"],
        "generated": ctx["date"],
        "intended_use": "RESEARCH_USE_ONLY — not for diagnostic or treatment decisions",
        "sample": {"id": rep["sample"], "tumor_type": rep["tumor"], "scenario": rep["label"],
                   "source": ctx["source"], "assay": "WES somatic, tumor-normal paired"},
        "biomarkers": b,
        "cohort_context": {"tumor_type_n": ctx["cohort_n_tumor"],
                           "TMB_percentile_in_tumor_type": ctx["tmb_pct"],
                           "MSI_proxy_percentile_in_tumor_type": ctx["msi_pct"]},
        "tier_counts": rep.get("tier_counts", {}),
        "tier_I_II": rep.get("tier_I_II", []),
        "tier_III_top": rep.get("top_tier_III", []),
        "evidence": rep.get("therapies_top", []),
        "trials": rep.get("trials", []),
        "analytical_performance": perf,
        "database_snapshot": [{"resource": n, "version": v, "use": u} for n, v, u in DB_SNAPSHOT],
    }
    (out / "report.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False))

    ctx["files"] = ["report.html", "report.json", "variants_tiered.csv", "evidence.csv",
                    "trials.csv", "signature_sbs96.png", "cohort_validation.json", "manifest.json"]
    (out / "report.html").write_text(
        build_html(rep, rep.get("therapies_top", []), rep.get("trials", []), ctx, fig_name),
        encoding="utf-8")

    manifest = {
        "package": f"d4_cgp/{label}", "report_id": ctx["report_id"],
        "pipeline_version": PIPELINE_VERSION, "schema_version": SCHEMA_VERSION,
        "generated": time.strftime("%Y-%m-%d %H:%M"),
        "intended_use": "RESEARCH_USE_ONLY",
        "sample_id": rep["sample"], "tumor_type": rep["tumor"],
        "database_snapshot": [{"resource": n, "version": v} for n, v, _ in DB_SNAPSHOT],
        "files": [{"name": f, "bytes": (out / f).stat().st_size, "sha256": sha256(out / f)}
                  for f in ctx["files"] if (out / f).exists()],
        "reproduce": "python3 -m illumina_cro.d4_tumor_cgp && "
                     "python3 -m illumina_cro.d4_client_report",
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False))
    return out, ctx


def main(argv=None):
    argv = argv if argv is not None else sys.argv[1:]
    samples = find_samples()
    if argv:
        samples = [x for x in samples if x[0] in argv]
    if not samples:
        raise SystemExit("no client report JSON found — run d4_tumor_cgp first")
    for label, stem, rep in samples:
        out, ctx = build_package(label, stem, rep)
        print(f"[{label}] {ctx['report_id']} -> {out} "
              f"(TMB pct {ctx['tmb_pct']}, {len(rep.get('tier_I_II', []))} Tier I/II)")
    print(f"\npackages under {PKG}")
    return PKG


if __name__ == "__main__":
    main()
