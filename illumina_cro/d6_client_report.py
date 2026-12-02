"""D6 deliverable template — turn one GWAS locus into a target-causality evidence package.

Produces, per locus, under illumina_cro/deliverables/d6_gwas2gene/<locus>/ :

    report.html          designed report with an explicit verdict on the nominated gene
    report.json          schema-versioned payload for the client's target-tracking system
    coloc_all_genes.csv  every gene in the window ranked by PP.H4
    credible_sets.csv    SuSiE 95% credible sets (GWAS and eQTL)
    mr.csv               single-instrument Wald ratio with direction
    client_projection.csv  n=1 genotype -> predicted expression shift (if available)
    locus_overview.png   GWAS / eQTL / PIP panels
    manifest.json        contents + SHA-256 + data snapshot

The verdict is rule-based and the rule is printed in the report, so a reviewer can
disagree with the threshold rather than with a black box. "Insufficient evidence" is a
first-class result: a locus with genome-wide GWAS signal and no cis-eQTL in the tested
tissue is reported as such, never forced onto the nearest gene.

RESEARCH USE ONLY.

    python3 -m illumina_cro.d6_client_report               # all loci
    python3 -m illumina_cro.d6_client_report SORT1_1p13
"""
from __future__ import annotations

import hashlib
import html
import json
import shutil
import sys
import time

import pandas as pd

from .common import RESULTS, ROOT

D6 = RESULTS / "d6"
PKG = ROOT / "deliverables" / "d6_gwas2gene"
PIPELINE_VERSION = "gwas2gene-ruo/0.1.0"
SCHEMA_VERSION = "target-evidence/1.0"

# nominated gene = the gene the locus is named after (what the client asked about)
LOCI = {
    "SORT1_1p13": dict(gene="SORT1", cytoband="1p13.3", trait="LDL 胆固醇",
                       note="文献阳性对照：Musunuru 2010 已用功能实验证明 rs12740374 在肝细胞中"
                            "创造 C/EBP 结合位点并调控 SORT1。本位点的作用是验证流程本身——"
                            "若流程在此处无法复现已知答案，其他位点的结论都不可信。"),
    "HMGCR_5q13": dict(gene="HMGCR", cytoband="5q13.3", trait="LDL 胆固醇",
                       note="HMGCR 是他汀类药物的已知靶点。本流程在肝脏稳态表达层未检出支持证据，"
                            "说明的是「该证据层不适用于这个靶点」，而非「该基因不是靶点」。"
                            "【解释性假设，非本次计算结论】文献报道 HMGCR 区域的功能变异以"
                            "可变剪接（外显子 13 跳跃）为主要机制，而 cis-eQTL 衡量的是稳态总表达量，"
                            "对剪接介导的机制不敏感；叠加 GTEx 肝脏 n=208 的功效限制，"
                            "阴性结果符合预期。建议按第 06 节补 sQTL 层复核。"),
    "TM6SF2_19p13": dict(gene="TM6SF2", cytoband="19p13.11", trait="LDL 胆固醇",
                         note="TM6SF2 p.E167K (rs58542926) 是已知的脂代谢相关编码变异。"
                              "【解释性假设，非本次计算结论】编码区错义变异通过改变蛋白功能起效时，"
                              "不必然伴随 mRNA 表达量改变，因此 eQTL 共定位天然难以捕捉此类机制；"
                              "此时应优先用编码变异的功能证据与 pQTL，而非表达量共定位。"),
}

TRAIT_SOURCE = dict(
    gwas="GLGC 2021 LDL-C 全汇总统计（GWAS Catalog GCST90239658，EUR N=1,320,016，GRCh38）",
    eqtl="GTEx v8 肝脏 cis-eQTL 全汇总统计（eQTL Catalogue QTD000266，n=208）",
    ld="1000 Genomes 高覆盖 EUR 单倍型（n=633）",
)

DB_SNAPSHOT = [
    ("GWAS 汇总统计", "GCST90239658（GLGC 2021 LDL-C，EUR N=1.32M）", "结局性状"),
    ("eQTL 汇总统计", "eQTL Catalogue QTD000266（GTEx v8 liver, n=208）", "暴露/分子表型"),
    ("LD 参照面板", "1000G 高覆盖 EUR, n=633", "SuSiE 精细定位的相关矩阵"),
    ("基因注释", "Ensembl / eQTL Catalogue gene_id + median_tpm", "窗口内基因枚举与表达量"),
    ("coloc 先验", "p1=p2=1e-4, p12=1e-5, W=0.15²", "Wakefield ABF 参数"),
]

# verdict thresholds — printed in the report so the client can argue with the rule
TH = dict(h4=0.8, h4_h3=5.0, eqtl_p=1e-5, h3=0.5, mr_p=0.05)

VERDICT_STYLE = {
    "支持": ("ok", "共定位支持该基因为因果基因"),
    "不支持（不同因果变异）": ("no", "该组织存在 eQTL，但与 GWAS 信号来自不同因果变异"),
    "证据不足（该组织无 QTL 信号）": ("warn", "该组织该分子层未检出显著 cis-eQTL，无法做因果归属"),
    "不确定": ("warn", "证据方向不一致，需补充证据层"),
}


def esc(x):
    return html.escape(str(x))


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fmt_p(p):
    try:
        p = float(p)
    except (TypeError, ValueError):
        return "—"
    if p == 0:
        return "<1e-300"
    return f"{p:.2e}"


def num(v, fmt="{:.3f}", dash="—"):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return dash
    return dash if f != f else fmt.format(f)


# --------------------------------------------------------------------- verdict
def decide(row, mr):
    """Rule-based verdict for the nominated gene. Returns (verdict, reasons[])."""
    if row is None:
        return "证据不足（该组织无 QTL 信号）", ["该基因不在 eQTL 数据集的检测窗口内或无 cis-eQTL 记录"]
    h4, h3, h1 = float(row.PP_H4), float(row.PP_H3), float(row.PP_H1)
    ep = float(row.eqtl_top_p)
    r = [f"共定位 PP.H4={h4:.3f}、PP.H3={h3:.3f}、PP.H1={h1:.3f}",
         f"该基因在本组织的最强 cis-eQTL p={fmt_p(ep)}（判定门限 {TH['eqtl_p']:.0e}）"]
    if ep >= TH["eqtl_p"]:
        r.append(f"PP.H1={h1:.3f} 为主导假设：仅 GWAS 有信号，分子表型侧无信号")
        return "证据不足（该组织无 QTL 信号）", r
    if h4 >= TH["h4"] and (h3 <= 0 or h4 / max(h3, 1e-12) >= TH["h4_h3"]):
        r.append(f"H4/H3={h4 / max(h3, 1e-12):.3g} ≥ {TH['h4_h3']}，支持共享单一因果变异")
        if mr is not None:
            r.append(f"MR Wald 比值 p={fmt_p(mr['p'])}，方向可判")
        return "支持", r
    if h3 >= TH["h3"]:
        r.append("H3 占优：两个性状各有因果变异但并非同一个")
        return "不支持（不同因果变异）", r
    return "不确定", r


def direction_text(gene, mr):
    if mr is None:
        return "—", "无单工具变量 MR 结果"
    w = float(mr["wald_ratio"])
    arrow = "↓" if w < 0 else "↑"
    verb = "降低" if w < 0 else "升高"
    opp = "升高" if w < 0 else "降低"
    return (f"{gene} 表达每 +1 SD → 结局 {arrow} {abs(w):.3f} SD",
            f"若以{verb}结局为目标，方向上应提高 {gene} 的功能/表达；"
            f"反向调控预计使结局{opp}。单工具变量，无法检验水平多效性。")


# --------------------------------------------------------------------- HTML
def build_html(locus, info, ctx):
    addendum = addendum_html(ctx["addendum"]) if ctx.get("addendum") else ""
    addendum += pqtl_html(ctx["pqtl"], info["gene"]) if ctx.get("pqtl") else ""
    addendum += sceqtl_html(ctx["sceqtl"], info["gene"]) if ctx.get("sceqtl") else ""
    addendum += reqtl_html(ctx["reqtl"], info["gene"]) if ctx.get("reqtl") else ""
    co = ctx["coloc"]
    nom = ctx["nominated_row"]
    verdict, reasons = ctx["verdict"], ctx["reasons"]
    tone, vdesc = VERDICT_STYLE[verdict]

    top_rows = "".join(
        f'<tr class="{"hit" if r.gene == info["gene"] else ""}">'
        f'<td class="g">{esc(r.gene)}{" ← 送检基因" if r.gene == info["gene"] else ""}</td>'
        f'<td class="num">{num(r.PP_H4)}</td><td class="num">{num(r.PP_H3)}</td>'
        f'<td class="num">{num(r.PP_H1)}</td>'
        f'<td class="num">{num(r.PP_H4_over_H3, "{:.3g}")}</td>'
        f'<td class="mono">{esc(r.eqtl_top_rsid)}</td>'
        f'<td class="num">{fmt_p(r.eqtl_top_p)}</td>'
        f'<td class="num">{num(r.median_tpm, "{:.1f}")}</td></tr>'
        for r in co.head(8).itertuples())
    if info["gene"] not in set(co.head(8).gene) and nom is not None:
        r = nom
        top_rows += (f'<tr class="hit"><td class="g">{esc(r.gene)} ← 送检基因'
                     f'（窗口内排名第 {ctx["nom_rank"]}）</td>'
                     f'<td class="num">{num(r.PP_H4)}</td><td class="num">{num(r.PP_H3)}</td>'
                     f'<td class="num">{num(r.PP_H1)}</td>'
                     f'<td class="num">{num(r.PP_H4_over_H3, "{:.3g}")}</td>'
                     f'<td class="mono">{esc(r.eqtl_top_rsid)}</td>'
                     f'<td class="num">{fmt_p(r.eqtl_top_p)}</td>'
                     f'<td class="num">{num(r.median_tpm, "{:.1f}")}</td></tr>')

    cs = ctx["cs"]
    cs_rows = "".join(
        f'<tr><td>{esc(r.trait)}</td><td class="num">{esc(r.effect)}</td>'
        f'<td class="num">{esc(r.cs_size)}</td><td class="mono">{esc(r.rsid)}</td>'
        f'<td class="num">{esc(r.pos)}</td><td class="mono">{esc(r.allele)}</td>'
        f'<td class="num">{num(r.pip)}</td><td class="num">{fmt_p(r.gwas_p)}</td>'
        f'<td class="num">{num(getattr(r, "eqtl_z", None), "{:.1f}")}</td></tr>'
        for r in cs.itertuples()) or '<tr><td colspan="9">本位点无通过 purity 过滤的可信集</td></tr>'

    mr = ctx["mr"]
    dir_head, dir_note = direction_text(ctx["mr_gene"] or info["gene"], mr)
    mr_block = (
        f'<div class="board">'
        f'<div class="kpi"><span class="k-lab">工具变量</span>'
        f'<b class="k-val mono sm">{esc(mr["instrument"])}</b>'
        f'<span class="k-sub">效应等位 {esc(mr["allele"])}</span></div>'
        f'<div class="kpi"><span class="k-lab">暴露（{esc(ctx["mr_gene"])} 表达）</span>'
        f'<b class="k-val">{num(mr["beta_exposure"], "{:+.3f}")}</b>'
        f'<span class="k-sub">SD/allele · p={fmt_p(mr["p_exposure"])}</span></div>'
        f'<div class="kpi"><span class="k-lab">结局（{esc(info["trait"])}）</span>'
        f'<b class="k-val">{num(mr["beta_outcome"], "{:+.3f}")}</b>'
        f'<span class="k-sub">SD/allele · p={fmt_p(mr["p_outcome"])}</span></div>'
        f'<div class="kpi {tone if verdict == "支持" else ""}">'
        f'<span class="k-lab">Wald 比值</span>'
        f'<b class="k-val">{num(mr["wald_ratio"], "{:+.3f}")}</b>'
        f'<span class="k-sub">p={fmt_p(mr["p"])}</span></div></div>'
        f'<p class="dirline">{esc(dir_head)}</p><p class="note">{esc(dir_note)}</p>'
        if mr is not None else '<p class="note">本位点无单工具变量 MR 结果（无合格工具变量）。</p>')

    proj = ctx["projection"]
    proj_block = ""
    if proj is not None and len(proj):
        rows = "".join(
            f'<tr><td class="mono">{esc(r.sample)}</td><td class="mono">{esc(r.rsid)}</td>'
            f'<td class="num">{esc(r.dosage)}</td><td class="mono">{esc(r.effect_allele)}</td>'
            f'<td class="num">{num(r.eur_allele_freq)}</td><td class="g">{esc(r.gene)}</td>'
            f'<td class="num">{num(r.pred_expr_shift_sd, "{:+.2f}")}</td>'
            f'<td class="num">{num(r.pred_expr_percentile_in_EUR, "{:.1f}")}</td>'
            f'<td class="num">{num(r.pred_ldl_shift_sd, "{:+.3f}")}</td></tr>'
            for r in proj.itertuples())
        proj_block = f"""
<section>
<h2><span class="n">05</span>单样本（n=1）基因型投影</h2>
<p class="note">把客户个体在可信集变异上的基因型投到预计算 eQTL 权重上，给出该个体相对
EUR 人群的预测表达偏移。单 SNP cis-TWAS-lite，不等于完整 PrediXcan 弹性网络模型。</p>
<div class="scroll"><table><thead><tr><th>样本</th><th>变异</th><th>剂量</th><th>效应等位</th>
<th>EUR 频率</th><th>基因</th><th>预测表达偏移</th><th>EUR 百分位</th><th>结局方向偏移</th>
</tr></thead><tbody>{rows}</tbody></table></div>
</section>"""

    reasons_li = "".join(f"<li>{esc(x)}</li>" for x in reasons)
    nexts = "".join(f"<li>{esc(x)}</li>" for x in ctx["next_steps"])
    dbs = "".join(f'<tr><td>{esc(n)}</td><td class="mono">{esc(v)}</td><td class="why">{esc(u)}</td></tr>'
                  for n, v, u in DB_SNAPSHOT)
    lims = "".join(f"<li>{esc(x)}</li>" for x in ctx["limitations"])

    css = """
/* layout: masthead -> verdict hero -> coloc table -> fine-mapping -> MR direction ->
   n=1 projection -> next evidence layer -> methods/snapshot -> limitations */
:root{
  --paper:#f7f7fa; --card:#fff; --ink:#191b26; --dim:#5e6476; --rule:#dedfe8;
  --accent:#3b4a8c; --accent-soft:#e6e9f6; --mark:#8a3324;
  --ok:#1b6b4a; --warn:#8a5a00; --no:#8a3324;
  --f-disp:"Space Grotesk",system-ui,sans-serif;
  --f-body:"Inter","Noto Sans SC",system-ui,sans-serif;
  --f-mono:"IBM Plex Mono",ui-monospace,Menlo,monospace;
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --paper:#101219; --card:#171a24; --ink:#e8eaf2; --dim:#9aa1b8; --rule:#272b38;
  --accent:#8fa0e8; --accent-soft:#1d2338; --mark:#e08b6f;
  --ok:#4cc39a; --warn:#d9a44e; --no:#e08b6f; color-scheme:dark;}}
:root[data-theme="dark"]{
  --paper:#101219; --card:#171a24; --ink:#e8eaf2; --dim:#9aa1b8; --rule:#272b38;
  --accent:#8fa0e8; --accent-soft:#1d2338; --mark:#e08b6f;
  --ok:#4cc39a; --warn:#d9a44e; --no:#e08b6f; color-scheme:dark;}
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
h1{font-family:var(--f-disp);font-size:clamp(22px,3.6vw,31px);margin:0 0 6px;
  letter-spacing:-.015em;text-wrap:balance}
.sampleline{font-family:var(--f-mono);font-size:13px;color:var(--dim);margin:0}
.meta{display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:12px 22px;
  margin-top:20px;padding-top:18px;border-top:1px solid var(--rule)}
.meta div span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;
  color:var(--dim)}
.meta div b{font-family:var(--f-mono);font-weight:500;font-size:13px;overflow-wrap:anywhere}
.ruo{background:var(--accent-soft);border-left:3px solid var(--mark)}
.ruo .wrap{padding-block:13px}
.ruo p{margin:0;font-size:13px}.ruo b{color:var(--mark)}
section{background:var(--card);border:1px solid var(--rule);border-radius:4px;
  padding:clamp(16px,2.6vw,28px);margin:22px 0}
h2{font-family:var(--f-disp);font-size:18px;margin:0 0 4px;letter-spacing:-.01em}
h2 .n{font-family:var(--f-mono);font-size:12px;color:var(--accent);margin-right:9px}
.note{color:var(--dim);font-size:13px;margin:0 0 16px;max-width:74ch}
.verdict{border-left:4px solid var(--accent)}
.vhead{display:flex;flex-wrap:wrap;gap:14px;align-items:baseline}
.vbadge{font-family:var(--f-disp);font-size:20px;padding:5px 15px;border-radius:4px;
  border:2px solid currentColor}
.vbadge.ok{color:var(--ok)}.vbadge.warn{color:var(--warn)}.vbadge.no{color:var(--no)}
.vgene{font-family:var(--f-disp);font-size:24px}
.vdesc{color:var(--dim);font-size:13.5px;margin:10px 0 0}
ul.reasons{margin:14px 0 0;padding-left:18px}
ul.reasons li{font-size:13.5px;margin-bottom:6px}
.rule{margin-top:14px;padding:11px 14px;background:var(--accent-soft);border-radius:3px;
  font-size:12.5px;font-family:var(--f-mono);overflow-wrap:anywhere}
.board{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:10px;
  margin:14px 0}
.kpi{background:var(--card);border:1px solid var(--rule);border-radius:3px;padding:13px 15px;
  min-width:0}
.k-lab{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--dim)}
.k-val{display:block;font-family:var(--f-disp);font-size:23px;line-height:1.25;margin:3px 0 2px;
  font-variant-numeric:tabular-nums;overflow-wrap:anywhere}
.k-val.sm{font-size:15px}
.kpi.ok .k-val{color:var(--ok)}
.k-sub{display:block;font-size:11.5px;color:var(--dim);overflow-wrap:anywhere}
.dirline{font-family:var(--f-disp);font-size:17px;margin:14px 0 4px}
.scroll{overflow-x:auto;max-width:100%}
table{border-collapse:collapse;width:100%;font-size:12.5px;font-variant-numeric:tabular-nums}
th,td{text-align:left;padding:7px 11px 7px 0;border-bottom:1px solid var(--rule);
  vertical-align:top}
thead th{font-size:10.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
  font-weight:600;white-space:nowrap}
tr.hit{background:var(--accent-soft)}
td.g{font-weight:600;white-space:nowrap}
td.mono,.mono{font-family:var(--f-mono);font-size:11.5px}
td.num{text-align:right;white-space:nowrap;font-family:var(--f-mono);font-size:11.5px}
td.why{color:var(--dim);font-size:11.5px}
figure{margin:18px 0 0}
figure img{display:block;width:100%;border:1px solid var(--rule);border-radius:3px;background:#fff}
figcaption{font-family:var(--f-mono);font-size:11px;color:var(--dim);margin-top:7px}
ul{margin:0;padding-left:18px}li{margin-bottom:7px;font-size:13.5px}
.callout{border-left:3px solid var(--warn);background:var(--accent-soft);padding:12px 15px;
  border-radius:0 3px 3px 0;margin:14px 0;font-size:13.5px}
.callout b{color:var(--warn)}
.files{display:flex;flex-wrap:wrap;gap:6px;margin:0}
.files code{font-family:var(--f-mono);font-size:11px;background:var(--accent-soft);
  color:var(--accent);padding:2px 7px;border-radius:3px}
footer{color:var(--dim);font-size:12px}
footer .wrap{padding-block:22px 54px;border-top:1px solid var(--rule)}
@media (prefers-reduced-motion:reduce){*{animation:none!important;transition:none!important}}
"""
    return f"""<title>GWAS 靶点因果证据报告</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=Space+Grotesk:wght@500;600;700&family=IBM+Plex+Mono:wght@400;500&family=Noto+Sans+SC:wght@400;500&display=swap">
<style>{css}</style>

<header class="mast"><div class="wrap">
<p class="eyebrow">GWAS-to-Gene 靶点因果证据包 · 研究用样板报告</p>
<h1>{esc(info['gene'])} @ {esc(info['cytoband'])} 与{esc(info['trait'])}的因果证据评估</h1>
<p class="sampleline">位点 {esc(locus)} · 送检基因 {esc(info['gene'])} · 组织 肝脏（GTEx v8）</p>
<div class="meta">
<div><span>报告编号</span><b>{esc(ctx['report_id'])}</b></div>
<div><span>流程版本</span><b>{esc(PIPELINE_VERSION)}</b></div>
<div><span>生成日期</span><b>{esc(ctx['date'])}</b></div>
<div><span>窗口内基因数</span><b>{len(co)}</b></div>
<div><span>共享变异数</span><b>{esc(ctx['nsnps'])}</b></div>
<div><span>结局性状</span><b>{esc(info['trait'])}</b></div>
</div>
</div></header>

<div class="ruo"><div class="wrap"><p><b>仅供研究使用（Research Use Only）。</b>
本报告为遗传学证据整合分析，结论为统计学因果推断，不等同于实验验证的生物学因果，
也不构成任何临床或监管用途的结论。遗传变异的终生效应不等于药物的急性剂量效应。</p></div></div>

<div class="wrap">

<section class="verdict">
<h2><span class="n">01</span>判定</h2>
<div class="vhead"><span class="vbadge {tone}">{esc(verdict)}</span>
<span class="vgene">{esc(info['gene'])}</span></div>
<p class="vdesc">{esc(vdesc)}</p>
<ul class="reasons">{reasons_li}</ul>
<div class="rule">判定规则（可复核）：支持 = PP.H4 ≥ {TH['h4']} 且 H4/H3 ≥ {TH['h4_h3']}
且该基因 cis-eQTL p &lt; {TH['eqtl_p']:.0e}；不支持（不同因果变异）= PP.H3 ≥ {TH['h3']}
且 eQTL 显著；证据不足 = eQTL p ≥ {TH['eqtl_p']:.0e}（H1 主导，分子表型侧无信号）</div>
<div class="callout"><b>位点背景：</b>{esc(info['note'])}</div>
</section>

<section>
<h2><span class="n">02</span>共定位分析（coloc.abf）</h2>
<p class="note">窗口内全部基因按 PP.H4 排序。H4 = 两性状共享同一因果变异；H3 = 各有不同因果变异；
H1 = 仅 GWAS 有信号。送检基因行已高亮。</p>
<div class="scroll"><table><thead><tr><th>基因</th><th>PP.H4</th><th>PP.H3</th><th>PP.H1</th>
<th>H4/H3</th><th>eQTL 主变异</th><th>eQTL p</th><th>表达 TPM</th>
</tr></thead><tbody>{top_rows}</tbody></table></div>
<figure><img src="locus_overview.png" alt="GWAS / eQTL / PIP panels">
<figcaption>locus_overview.png · GWAS 与 eQTL 的 −log10(p) 及 SuSiE PIP（含全部三个样板位点）
</figcaption></figure>
</section>

<section>
<h2><span class="n">03</span>统计精细定位（SuSiE-RSS 95% 可信集）</h2>
<p class="note">用 1000G EUR 样本外 LD 计算。</p>
<div class="scroll"><table><thead><tr><th>性状</th><th>效应</th><th>可信集大小</th><th>变异</th>
<th>位置</th><th>等位</th><th>PIP</th><th>GWAS p</th><th>eQTL z</th>
</tr></thead><tbody>{cs_rows}</tbody></table></div>
<div class="callout"><b>解读须知：</b>在 N 超过百万的 GWAS 上使用样本外 LD 时，SuSiE 会把可信集
系统性压缩成单变量（本位点全部 size=1）。这是已知的 LD 不匹配过度自信现象，
<b>不应解读为「已锁定 N 个独立因果变异」</b>。要把可信集用于实验设计，需用 in-sample LD 复算。</div>
</section>

<section>
<h2><span class="n">04</span>效应方向（单工具变量孟德尔随机化）</h2>
<p class="note">以共定位主变异为工具，Wald 比值估计分子表型对结局的效应方向。</p>
{mr_block}
</section>
{proj_block}
<section>
<h2><span class="n">06</span>建议补充的证据层</h2>
<p class="note">按本次判定结果给出的下一步，按性价比排序。</p>
<ul>{nexts}</ul>
</section>

{addendum}
<section>
<h2><span class="n">07</span>数据与参数快照</h2>
<div class="scroll"><table><thead><tr><th>资源</th><th>版本 / 参数</th><th>用途</th>
</tr></thead><tbody>{dbs}</tbody></table></div>
</section>

<section>
<h2><span class="n">08</span>局限与适用边界</h2>
<ul>{lims}</ul>
</section>

<section>
<h2><span class="n">09</span>随包交付文件</h2>
<p class="files">{''.join(f'<code>{esc(f)}</code>' for f in ctx['files'])}</p>
</section>

</div>
<footer><div class="wrap">
{esc(ctx['report_id'])} · 流程 {esc(PIPELINE_VERSION)} · 数据结构 {esc(SCHEMA_VERSION)} ·
生成于 {esc(ctx['date'])}。仅供研究使用。
</div></footer>"""


# --------------------------------------------------------------------- package
def next_steps(verdict, gene, has_mr):
    base = {
        "支持": [
            f"正交分子层确认：在 pQTL（UKB-PPP / deCODE）中检验 {gene} 蛋白水平是否同向共定位",
            "多工具 MR：纳入独立工具变量做 MR-Egger / weighted median，检验水平多效性",
            "细胞类型解析：用单细胞 eQTL（OneK1K 等）定位效应发生在哪类细胞",
            f"功能验证：对可信集变异做 MPRA / CRISPRi，确认其调控 {gene} 的启动子/增强子活性",
            "可成药性评估：结构可及性、已知配体、旁系同源物的安全信号",
        ],
        "证据不足（该组织无 QTL 信号）": [
            "换分子层：该基因的机制可能不经稳态表达量——优先补 sQTL（剪接）与 pQTL（蛋白）",
            "换组织/细胞状态：检验其他相关组织，以及刺激响应型 reQTL（静息态看不到的效应）",
            "换证据类型：编码区功能变异的 burden test / rare-variant 关联，绕开调控层",
            "提高功效：GTEx 肝脏 n=208 功效有限，换用更大的 eQTL 资源（eQTLGen、UKB-PPP）",
            "暂不升级为「阴性」：本结论只说明该证据层不支持，不能推翻其他来源的靶点证据",
        ],
        "不支持（不同因果变异）": [
            "确认 LD 结构：用 in-sample LD 复算共定位，排除 LD 不匹配造成的假 H3",
            "逐效应共定位：对多信号位点做条件分析后分别共定位",
            "扩展候选基因：窗口内 PP.H4 更高的其他基因可能才是真正的因果基因",
            "补 sQTL / pQTL 层，确认是否在其他分子层面共享因果变异",
        ],
        "不确定": [
            "补充独立数据集重复共定位",
            "用 in-sample LD 与条件分析拆分多信号",
            "补 sQTL / pQTL 层",
        ],
    }
    steps = list(base[verdict])
    if not has_mr:
        steps.append("寻找合格工具变量以估计效应方向（当前无单工具变量 MR 结果）")
    return steps


LIMITATIONS = [
    "统计学共定位不等于生物学因果：共享因果变异只是必要条件，仍需功能实验确认。",
    "LD 来自 1000G EUR（n≈630）而非 GWAS 原始样本，样本外 LD 不匹配会影响多信号拆分与可信集大小。",
    "SuSiE-RSS 为精简实现（先验方差网格搜索代替 EM，sigma² 固定为 1），交付前建议与 R susieR 交叉验证。",
    "单工具变量 MR 无法检验水平多效性，需要多工具 MR-Egger / weighted median 补充。",
    "eQTL 仅覆盖稳态总表达量，对剪接、蛋白丰度、刺激响应型调控不敏感。",
    "GTEx 肝脏 n=208，弱 eQTL 的检出功效有限；阴性结果部分来自功效不足而非真实无效应。",
    "n=1 投影使用单 SNP cis 权重，不等于完整 TWAS/PrediXcan 弹性网络模型。",
    "遗传变异的终生效应不等于药物干预的急性剂量效应，方向可参考、幅度不可外推。",
]


D6B = RESULTS / "d6b"
D6C = RESULTS / "d6c"
D6D = RESULTS / "d6d"
D6E = RESULTS / "d6e"


def load_addendum(locus):
    """D6b sQTL follow-up, folded in for the locus it was run on."""
    f = D6B / "summary.json"
    if locus != "HMGCR_5q13" or not f.exists():
        return None
    v = json.loads(f.read_text()).get("validation", {})
    layers = pd.read_csv(D6B / "hmgcr_liver_all_layers.csv") \
        if (D6B / "hmgcr_liver_all_layers.csv").exists() else None
    scan = pd.read_csv(D6B / "hmgcr_sqtl_cross_tissue.csv") \
        if (D6B / "hmgcr_sqtl_cross_tissue.csv").exists() else None
    coloc = pd.read_csv(D6B / "hmgcr_sqtl_coloc.csv") \
        if (D6B / "hmgcr_sqtl_coloc.csv").exists() else None
    return dict(val=v, layers=layers, scan=scan, coloc=coloc)


def load_pqtl(locus):
    """D6c protein layer — relevant to every locus, keyed by the genes in that window."""
    f = D6C / "summary.json"
    if not f.exists():
        return None
    v = json.loads(f.read_text()).get("validation", {})
    lay = pd.read_csv(D6C / "three_layer_consistency.csv") \
        if (D6C / "three_layer_consistency.csv").exists() else None
    if lay is not None:
        lay = lay[lay.locus == locus]
        if not len(lay):
            return None
    coloc = pd.read_csv(D6C / "pqtl_coloc.csv") if (D6C / "pqtl_coloc.csv").exists() else None
    return dict(val=v, lay=lay, coloc=coloc)


def pqtl_html(pq, gene):
    v, lay, coloc = pq["val"], pq["lay"], pq["coloc"]
    rows = "".join(
        f'<tr class="{"hit" if r.gene == gene else ""}"><td class="g">{esc(r.gene)}'
        f'{" ← 送检基因" if r.gene == gene else ""}</td>'
        f'<td class="num">{num(r.eqtl_PP_H4)}</td>'
        f'<td>{"是" if r.protein_measured else "<b>平台未检测</b>"}</td>'
        f'<td class="num">{num(r.pqtl_p_beta)}</td>'
        f'<td>{"显著" if r.pqtl_significant else "不显著"}</td>'
        f'<td class="num">{num(r.pqtl_PP_H4)}</td>'
        f'<td>{"⚠ 触发" if r.epitope_flag is True else ("未触发" if r.epitope_flag is False else "—")}</td>'
        f'</tr>' for r in lay.itertuples())
    s1 = v.get("SORT1", {})
    ctrl = v.get("epitope_screen_positive_control", {})
    sort1_note = ""
    if s1.get("permuted_lead_type") == "indel":
        sort1_note = (
            f"<div class=\"callout\"><b>跨层共定位的一个系统性陷阱：</b>"
            f"SORT1 蛋白层置换检验显著，但其主变异 {esc(s1.get('permuted_lead_rsid'))} 是 "
            f"<b>indel</b>，而 LDL GWAS 汇总统计中不含该位点，等位基因对齐后被丢弃——"
            f"因此蛋白层的那个信号在跨层共定位中<b>根本没有被评估</b>。"
            f"与 GWAS 共有的 SNV 子集里最强 pQTL p 仅 {esc(f"{s1.get('best_shared_snv_p', 0):.1e}")}，"
            f"于是 PP.H4 只有 {esc(s1.get('pqtl_PP_H4'))}。"
            f"实际项目中跨数据源共定位前必须先做变异表示归一化，否则会把"
            f"「两侧变异集不一致」误读为「分子层不支持」。</div>")
    return f"""
<section>
<h2><span class="n">0B</span>附录 B · 蛋白层（pQTL）与表位假象筛查</h2>
<p class="note">平台：{esc(v.get('platform', ''))}。
蛋白层回答两个问题：遗传信号是否传导到蛋白；以及这个蛋白信号是不是检测平台的假象。</p>

<div class="scroll"><table><thead><tr><th>基因</th><th>eQTL PP.H4</th><th>蛋白是否被检测</th>
<th>pQTL 置换 p</th><th>pQTL 显著性</th><th>pQTL PP.H4</th><th>表位风险</th>
</tr></thead><tbody>{rows}</tbody></table></div>
<p class="note"><b>「平台未检测」是独立于「测了没信号」的第三种答案。</b>
本次 {esc(v.get('genes_tested'))} 个候选基因中只有 {esc(v.get('proteins_measured'))} 个蛋白在该平台上有探针
（未检测：{esc('、'.join(v.get('proteins_not_on_panel', [])) or '无')}）。
把「未检测」当成阴性，是蛋白层最容易犯的错误。</p>
{sort1_note}
<div class="callout"><b>表位假象筛查：</b>对有显著 cis-pQTL 的蛋白，枚举基因体内 MAF≥1% 的常见变异、
用 VEP 取 MANE 转录本后果、再算与 pQTL 主变异的 EUR LD；r²≥0.8 即提示该「蛋白水平变化」
可能是探针结合受损造成的假象，而非真实丰度改变。
本次筛查器已在阳性对照 {esc(ctrl.get('control_gene'))} {esc(ctrl.get('control_variant'))} 上
{"成功检出" if ctrl.get('detected') else "未能检出"}（{esc(ctrl.get('hgvsp'))}），
因此本位点「未触发」为真实阴性，不是注释失效的空结果。</div>
<p class="note"><b>本层最大缺口：</b>只拿到适配体（SomaScan）单平台。
表位假象的确认需要抗体平台（UKB-PPP Olink）与质谱的交叉验证，这两者属受控访问资源，
本环境无法获取——所以上表只给风险提示，不给假象判定。</p>
</section>"""


def load_sceqtl(locus):
    f = D6D / "summary.json"
    if not f.exists():
        return None
    v = json.loads(f.read_text()).get("validation", {})
    scan = pd.read_csv(D6D / "cell_type_scan.csv") if (D6D / "cell_type_scan.csv").exists() \
        else None
    coloc = pd.read_csv(D6D / "cell_type_coloc.csv") if (D6D / "cell_type_coloc.csv").exists() \
        else None
    return dict(val=v, scan=scan, coloc=coloc)


def sceqtl_html(sc, gene):
    v, scan, coloc = sc["val"], sc["scan"], sc["coloc"]
    g = scan[scan.gene == gene] if scan is not None else None
    expressed = g[g.expressed] if g is not None else None
    rows = "".join(
        f'<tr class="{"hit" if r.significant else ""}"><td>{esc(r.cell_type)}</td>'
        f'<td class="why">{esc(r.lineage)}</td><td class="num">{esc(r.n)}</td>'
        f'<td class="num">{fmt_p(r.nominal_p)}</td><td class="num">{num(r.p_beta)}</td>'
        f'<td>{"显著" if r.significant else "不显著"}</td></tr>'
        for r in expressed.itertuples()) if expressed is not None and len(expressed) else ""
    pred = v.get("cebp_prediction", {})
    obs = v.get("expression_restriction_observation") or {}
    col = "".join(
        f'<tr><td>{esc(r.cell_type)}</td><td class="why">{esc(r.lineage)}</td>'
        f'<td class="g">{esc(r.gene)}</td><td class="num">{num(r.PP_H4)}</td>'
        f'<td class="num">{num(r.PP_H3)}</td><td class="mono">{esc(r.eqtl_lead_rsid)}</td>'
        f'<td class="num">{fmt_p(r.eqtl_lead_p)}</td></tr>'
        for r in coloc.itertuples()) if coloc is not None and len(coloc) else ""
    per = (v.get("per_gene") or {}).get(gene, {})
    nexp = per.get("cell_types_expressed")
    ntot = per.get("cell_types_total")
    return f"""
<section>
<h2><span class="n">0C</span>附录 C · 单细胞 eQTL 层（细胞类型分辨率）</h2>
<p class="note">{esc(v.get('study', ''))}。
bulk 组织 eQTL 是所有细胞类型的平均，局限于单一细胞群的效应会被稀释，
而所有细胞共享的效应看起来与特异效应没有区别。本层把这两种情形分开。</p>

<div class="callout"><b>先看组织边界：</b>{esc(v.get('tissue_caveat', ''))}
本层买到的是「调控效应的细胞类型归属」与一次功效交叉核对，不是对靶点的裁决。</div>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">C1 · {esc(gene)} 在各细胞类型中的 cis-eQTL</h3>
<p class="note">{esc(gene)} 在 {esc(nexp)}/{esc(ntot)} 个细胞类型中达到可检测表达
（未达检测线的细胞类型不参与检验，按「缺失」而非「阴性」处理）。</p>
{f'<div class="scroll"><table><thead><tr><th>细胞类型</th><th>谱系</th><th>样本量</th><th>名义 p</th><th>置换 p_beta</th><th>判定</th></tr></thead><tbody>{rows}</tbody></table></div>' if rows else '<p class="note">该基因在任何细胞类型中均未达到可检测表达。</p>'}

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">C2 · 预先声明的可证伪预测</h3>
<p class="note"><b>预测：</b>{esc(pred.get('statement', ''))}
（依据 Musunuru 2010 的 C/EBP 机制，C/EBP 家族在肝脏与髓系高表达、淋巴系低表达）。</p>
<div class="callout"><b>检验结果：{esc(pred.get('result', ''))}</b> —— {esc(pred.get('why', ''))}</div>
{f'<p class="note">表达层面有一个方向一致但强度更弱的观察：1p13 候选基因在 23 个 PBMC 细胞类型中仅 {esc(obs.get("cell_types_expressing"))} 处达到可检测表达，且{"全部属于髓系" if obs.get("all_myeloid") else "并非全部属于髓系"}（{esc("、".join(obs.get("detail", [])))}）。这与 C/EBP 的表达背景一致，但它说明的是<b>表达存在与否</b>，不是<b>eQTL 效应偏好</b>——两者不可混为一谈。</p>' if obs else ''}

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">C3 · 细胞类型层与 LDL GWAS 的共定位</h3>
{f'<div class="scroll"><table><thead><tr><th>细胞类型</th><th>谱系</th><th>基因</th><th>PP.H4</th><th>PP.H3</th><th>主变异</th><th>eQTL p</th></tr></thead><tbody>{col}</tbody></table></div>' if col else '<p class="note">无显著细胞类型可做共定位。</p>'}
<p class="note">样本量对比值得注意：OneK1K 单个细胞类型 n≈530–981，是 D6 正文所用 GTEx 肝脏（n=208）的
数倍。因此本层的阴性比肝脏的阴性更有信息量——<b>但组织不对口无法用样本量弥补</b>。</p>
</section>"""


def load_reqtl(locus):
    f = D6E / "summary.json"
    if not f.exists():
        return None
    v = json.loads(f.read_text()).get("validation", {})
    loci = pd.read_csv(D6E / "d6_loci_through_reqtl.csv") \
        if (D6E / "d6_loci_through_reqtl.csv").exists() else None
    if loci is not None:
        loci = loci[loci.locus == locus]
    return dict(val=v, loci=loci)


def reqtl_html(rq, gene):
    v, loci = rq["val"], rq["loci"]
    per = v.get("per_cell_type", {})
    enr = v.get("isg_enrichment_by_cell_type", {})
    pooled = v.get("isg_enrichment_pooled", {})
    pred = v.get("prediction", {})
    rows = "".join(
        f'<tr><td>{esc(c)}</td><td class="num">{esc(d.get("n_donors"))}</td>'
        f'<td class="num">{esc(d.get("genes_tested_both"))}</td>'
        f'<td class="num">{esc(d.get("shared"))}</td>'
        f'<td class="num"><b>{esc(d.get("stimulation_only"))}</b></td>'
        f'<td class="num">{esc(d.get("resting_only"))}</td>'
        f'<td class="num">{esc(enr.get(c, {}).get("odds_ratio"))}</td>'
        f'<td class="num">{fmt_p(enr.get(c, {}).get("fisher_p"))}</td></tr>'
        for c, d in per.items())
    lrows = "".join(
        f'<tr class="{"hit" if r.gene == gene else ""}"><td class="g">{esc(r.gene)}'
        f'{" ← 送检基因" if r.gene == gene else ""}</td>'
        f'<td class="num">{esc(r.cell_types_tested_both)}</td>'
        f'<td class="num">{esc(r.stimulation_only)}</td>'
        f'<td class="num">{esc(r.shared)}</td>'
        f'<td class="num">{esc(r.resting_only)}</td>'
        f'<td class="num">{num(r.min_q_flu)}</td></tr>'
        for r in loci.itertuples()) if loci is not None and len(loci) else ""
    return f"""
<section>
<h2><span class="n">0D</span>附录 D · 刺激响应型 eQTL（reQTL）层</h2>
<p class="note">{esc(v.get('study', ''))}。
静息态测到的 cis-eQTL 会漏掉「需要细胞先被激活才存在」的效应——
这正是「基因型平时无害，一给药或一感染就出问题」的分子基础。</p>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">D1 · 静息 vs 刺激：各细胞类型的条件特异 eQTL</h3>
<div class="scroll"><table><thead><tr><th>细胞类型</th><th>供体数</th><th>双条件检测基因</th>
<th>共享</th><th>仅刺激后</th><th>仅静息</th><th>ISG 富集 OR</th><th>p</th>
</tr></thead><tbody>{rows}</tbody></table></div>
<p class="note">显著性口径：{esc(v.get('significance', ''))}。</p>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">D2 · 预先声明的可证伪检验</h3>
<p class="note"><b>预测：</b>{esc(pred.get('statement', ''))}</p>
<div class="callout"><b>结果：{esc(pred.get('result', ''))}</b> ——
合并 OR={esc(pooled.get('odds_ratio'))}、p={esc(fmt_p(pooled.get('fisher_p')))}
（仅刺激后组 {esc(pooled.get('stim_only_isg'))}/{esc(pooled.get('stim_only_n'))} 为 ISG，
背景 {esc(pooled.get('background_isg'))}/{esc(pooled.get('background_n'))}）。
这说明本层筛出的条件特异信号整体上落在了生物学预期的程序里，而不是随机抖动。</div>
<p class="note"><b>但分细胞类型并不一致：</b>富集由 B / CD4 T / CD8 T 驱动，
NK 与单核细胞一个 ISG 都没命中。单核细胞本应是干扰素响应主力，这里为阴性 ——
最可能是「仅刺激后」基因数太少（20 个）导致功效不足，但也不能排除分类阈值带来的偏倚。
这条写在正文而不是附录，因为它限制了本层结论能推多远。</p>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">D3 · 本位点候选基因在该层的表现</h3>
{f'<div class="scroll"><table><thead><tr><th>基因</th><th>双条件检测的细胞类型</th><th>仅刺激后</th><th>共享</th><th>仅静息</th><th>最小 q(flu)</th></tr></thead><tbody>{lrows}</tbody></table></div>' if lrows else '<p class="note">本位点候选基因在该数据集中无双条件检测结果。</p>'}
<div class="callout"><b>方法学口径（必读）：</b>
「条件特异」在这里是用「一侧过阈、另一侧不过阈」定义的，<b>这不是正式的 G×E 交互检验</b>；
阈值两侧的抖动会被计入。正式检验需要个体水平的基因型×条件交互模型。
且两个条件来自<b>同一批供体</b>，效应量相关，基于汇总统计的差异检验假设独立，偏反保守。
n=89/条件，本层应作为筛查而非判定。</div>
</section>"""


def addendum_html(add):
    v = add["val"]
    layers, scan, coloc = add["layers"], add["scan"], add["coloc"]
    lay_rows = "".join(
        f'<tr><td>{esc(r.layer)}</td><td class="why">{esc(r.description)}</td>'
        f'<td class="mono">{esc(r.dataset)}</td><td class="num">{esc(r.traits_tested)}</td>'
        f'<td class="num">{fmt_p(r.best_nominal_p)}</td>'
        f'<td class="num">{num(r.best_p_beta)}</td>'
        f'<td>{"显著" if r.significant else "不显著"}</td></tr>'
        for r in layers.itertuples()) if layers is not None else ""
    sig = scan[scan.significant.fillna(False)] if scan is not None and "significant" in scan \
        else None
    scan_rows = "".join(
        f'<tr class="{"hit" if r.significant else ""}">'
        f'<td>{esc(r.study)} / {esc(r.tissue)}</td><td class="num">{esc(r.n)}</td>'
        f'<td class="num">{esc(r.introns_tested)}</td>'
        f'<td class="num">{fmt_p(r.best_nominal_p)}</td>'
        f'<td class="num">{num(r.best_p_beta, "{:.2e}")}</td>'
        f'<td class="mono">{esc(r.lead_pos)}</td>'
        f'<td class="why">{esc(r.lead_is_literature_variant if isinstance(r.lead_is_literature_variant, str) else "")}</td>'
        f'</tr>'
        for r in scan.head(12).itertuples()) if scan is not None else ""
    col_rows = "".join(
        f'<tr><td>{esc(r.study)} / {esc(r.tissue)}</td><td class="num">{esc(r.n_qtl)}</td>'
        f'<td class="num">{esc(r.nsnps)}</td><td class="num">{num(r.PP_H4)}</td>'
        f'<td class="num">{num(r.PP_H3)}</td><td class="mono">{esc(r.sqtl_top_rsid)}</td>'
        f'<td class="num">{fmt_p(r.sqtl_top_p)}</td>'
        f'<td class="why">{esc(r.lead_is_literature_variant if isinstance(r.lead_is_literature_variant, str) else "")}</td>'
        f'</tr>'
        for r in coloc.itertuples()) if coloc is not None and len(coloc) else ""
    nsig = v.get("datasets_with_significant_HMGCR_sQTL", 0)
    nscan = v.get("datasets_scanned", 0)
    return f"""
<section>
<h2><span class="n">0A</span>附录 A · 剪接层（sQTL）验证</h2>
<p class="note">本节检验正文第 01 节中标注为「解释性假设」的说法：HMGCR 的机制若以可变剪接为主，
cis-eQTL 就看不到它。该假设是可证伪的，下面是检验结果。</p>

<div class="callout"><b>检验结论：</b>{esc(v.get('verdict', ''))}</div>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">A1 · 肝脏四个分子层：是否有被遗漏的信号</h3>
<p class="note">用 eQTL Catalogue 自带的置换检验结果判定，因此「不显著」是
<b>检测过但不显著</b>，不是数据缺失。</p>
<div class="scroll"><table><thead><tr><th>分子层</th><th>含义</th><th>数据集</th>
<th>检测性状数</th><th>最优名义 p</th><th>置换 p_beta</th><th>判定</th>
</tr></thead><tbody>{lay_rows}</tbody></table></div>
<p class="note">四层全部阴性 → 在 GTEx 肝脏（n={esc(v.get('liver_sample_size'))}）这一数据集上，
换分子层并不能挽救 HMGCR。正文第 01 节的「证据不足」判定维持不变。</p>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">A2 · 跨组织扫描：是「无效应」还是「肝脏没功效」</h3>
<p class="note">扫描目录中样本量最大的 {esc(nscan)} 个剪接数据集。</p>
<div class="scroll"><table><thead><tr><th>数据集</th><th>样本量</th><th>内含子数</th>
<th>最优名义 p</th><th>置换 p_beta</th><th>主变异位置</th><th>是否文献变异</th>
</tr></thead><tbody>{scan_rows}</tbody></table></div>
<p class="note">{esc(nsig)}/{esc(nscan)} 个数据集检出显著的 HMGCR 内含子剪接 QTL，
最强为 {esc(v.get('best_dataset'))}，置换 p={esc(v.get('best_p_beta'))}。
HMGCR 的剪接调控真实存在；肝脏阴性更可能来自样本量功效，而非该基因没有剪接调控。</p>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);
margin:22px 0 8px">A3 · 剪接信号与 LDL GWAS 的共定位</h3>
<div class="scroll"><table><thead><tr><th>数据集</th><th>样本量</th><th>共享变异数</th>
<th>PP.H4</th><th>PP.H3</th><th>主变异</th><th>sQTL p</th><th>文献对应</th>
</tr></thead><tbody>{col_rows}</tbody></table></div>
<p class="note">共定位主变异为
{esc('、'.join(v.get('coloc_lead_variants', [])) or '—')}，
{"与文献报道的外显子 13 跳跃变异位置一致。" if v.get('coloc_lead_matches_exon13_variant') else "与文献位置不一致。"}
最大 PP.H4={esc(v.get('max_PP_H4_vs_LDL'))}。</p>

<div class="callout"><b>对交付结论的影响：</b>正文判定不变（肝脏证据不足）。
但「下一步」的内容要改：对 HMGCR 这类靶点，仅仅「加一层 sQTL」不够，
必须<b>加一层样本量足够的 sQTL</b>；组织选择与样本量是同等重要的变量。
需要注意：非肝脏组织的剪接-LDL 共定位只说明变异层面可能共享，
不能据此断定该组织是 LDL 的效应组织——剪接效应常跨组织共享，而疾病效应可能仅发生在肝脏。</div>
</section>"""


def build_package(locus, info):
    out = PKG / locus
    out.mkdir(parents=True, exist_ok=True)
    co = pd.read_csv(D6 / f"coloc_{locus}.csv").sort_values("PP_H4", ascending=False)
    cs = pd.read_csv(D6 / f"credible_sets_{locus}.csv")
    mr_all = pd.read_csv(D6 / "mr_wald.csv")
    mr_row = mr_all[mr_all.locus == locus]
    mr = mr_row.iloc[0].to_dict() if len(mr_row) else None
    nom = co[co.gene == info["gene"]]
    nom_row = nom.iloc[0] if len(nom) else None
    nom_rank = int(co.reset_index(drop=True).index[co.reset_index(drop=True).gene ==
                                                   info["gene"]][0]) + 1 if len(nom) else None
    verdict, reasons = decide(nom_row, mr)

    proj_path = D6 / "client_n1_projection.csv"
    proj = None
    if proj_path.exists():
        p = pd.read_csv(proj_path)
        p = p[p.locus == locus]
        proj = p if len(p) else None

    # files
    co.to_csv(out / "coloc_all_genes.csv", index=False)
    cs.to_csv(out / "credible_sets.csv", index=False)
    (mr_row if mr is not None else mr_all.head(0)).to_csv(out / "mr.csv", index=False)
    if proj is not None:
        proj.to_csv(out / "client_projection.csv", index=False)
    shutil.copy(D6 / "d6_locuszoom.png", out / "locus_overview.png")

    add = load_addendum(locus)
    pq = load_pqtl(locus)
    sc = load_sceqtl(locus)
    rq = load_reqtl(locus)
    ctx = dict(
        addendum=add, pqtl=pq, sceqtl=sc, reqtl=rq,
        report_id=f"G2G-RUO-{locus}-{time.strftime('%Y%m%d')}",
        date=time.strftime("%Y-%m-%d"),
        coloc=co, cs=cs, mr=mr, projection=proj,
        nominated_row=nom_row, nom_rank=nom_rank,
        mr_gene=(mr["gene"] if mr is not None else info["gene"]),
        verdict=verdict, reasons=reasons,
        nsnps=int(co.nsnps.max()) if len(co) else 0,
        next_steps=next_steps(verdict, info["gene"], mr is not None),
        limitations=LIMITATIONS,
    )
    ctx["files"] = ["report.html", "report.json", "coloc_all_genes.csv", "credible_sets.csv",
                    "mr.csv", "locus_overview.png", "manifest.json"] + \
                   (["client_projection.csv"] if proj is not None else [])

    payload = {
        "schema_version": SCHEMA_VERSION, "pipeline_version": PIPELINE_VERSION,
        "report_id": ctx["report_id"], "generated": ctx["date"],
        "intended_use": "RESEARCH_USE_ONLY — statistical causal inference, not experimental proof",
        "locus": {"id": locus, "nominated_gene": info["gene"], "cytoband": info["cytoband"],
                  "trait": info["trait"], "tissue": "liver (GTEx v8)",
                  "genes_in_window": int(len(co)), "shared_variants": ctx["nsnps"]},
        "verdict": {"call": verdict, "description": VERDICT_STYLE[verdict][1],
                    "reasons": reasons, "thresholds": TH},
        "nominated_gene_stats": (None if nom_row is None else {
            "PP_H4": float(nom_row.PP_H4), "PP_H3": float(nom_row.PP_H3),
            "PP_H1": float(nom_row.PP_H1), "rank_in_window": nom_rank,
            "eqtl_top_rsid": nom_row.eqtl_top_rsid, "eqtl_top_p": float(nom_row.eqtl_top_p),
            "median_tpm": float(nom_row.median_tpm)}),
        "top_colocalised_genes": co.head(5)[
            ["gene", "PP_H4", "PP_H3", "PP_H1", "eqtl_top_rsid", "eqtl_top_p"]
        ].to_dict("records"),
        "credible_sets": cs.to_dict("records"),
        "mendelian_randomisation": mr,
        "n1_projection": (None if proj is None else proj.to_dict("records")),
        "recommended_next_evidence": ctx["next_steps"],
        "sqtl_addendum": (None if add is None else add["val"]),
        "pqtl_addendum": (None if pq is None else pq["val"]),
        "sceqtl_addendum": (None if sc is None else sc["val"]),
        "reqtl_addendum": (None if rq is None else rq["val"]),
        "data_sources": TRAIT_SOURCE,
        "database_snapshot": [{"resource": n, "version": v, "use": u} for n, v, u in DB_SNAPSHOT],
        "limitations": LIMITATIONS,
    }
    (out / "report.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False,
                                                default=str))
    (out / "report.html").write_text(build_html(locus, info, ctx), encoding="utf-8")

    manifest = {
        "package": f"d6_gwas2gene/{locus}", "report_id": ctx["report_id"],
        "pipeline_version": PIPELINE_VERSION, "schema_version": SCHEMA_VERSION,
        "generated": time.strftime("%Y-%m-%d %H:%M"), "intended_use": "RESEARCH_USE_ONLY",
        "nominated_gene": info["gene"], "verdict": verdict,
        "database_snapshot": [{"resource": n, "version": v} for n, v, _ in DB_SNAPSHOT],
        "files": [{"name": f, "bytes": (out / f).stat().st_size, "sha256": sha256(out / f)}
                  for f in ctx["files"] if (out / f).exists()],
        "reproduce": "python3 -m illumina_cro.d6_qtl_coloc && "
                     "python3 -m illumina_cro.d6_client_report",
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False))
    return out, ctx


def main(argv=None):
    argv = argv if argv is not None else sys.argv[1:]
    loci = {k: v for k, v in LOCI.items() if not argv or k in argv}
    if not loci:
        raise SystemExit(f"unknown locus; available: {', '.join(LOCI)}")
    for locus, info in loci.items():
        if not (D6 / f"coloc_{locus}.csv").exists():
            print(f"[{locus}] skipped — run d6_qtl_coloc first")
            continue
        out, ctx = build_package(locus, info)
        print(f"[{locus}] {ctx['report_id']} -> {out}\n"
              f"    判定: {ctx['verdict']} ({info['gene']}, 窗口内 {len(ctx['coloc'])} 基因)")
    print(f"\npackages under {PKG}")
    return PKG


if __name__ == "__main__":
    main()
