"""Aggregate every demo's summary.json (+ figures, + headline CSVs) into one
self-contained interactive HTML report — the "live report" deliverable from the
CRO roadmap (section 7 of the Illumina analysis: replace static PDF).

    python3 -m illumina_cro.build_report
"""
from __future__ import annotations

import base64
import html
import json
from pathlib import Path

import pandas as pd

from .common import RESULTS, ROOT

ORDER = ["d1", "d2", "d3", "d4", "d5", "d6", "d7", "d8", "d9"]
LINE = {
    "d1": "① 泛基因组比对 / SV / 星号等位基因（DRAGEN）",
    "d2": "② 编码与非编码变异 AI 致病性预测（PrimateAI-3D / SpliceAI / PromoterAI）",
    "d3": "③ 罕见病可解释 AI 三级解读（Emedgene XAI）",
    "d4": "④ 肿瘤 CGP 与体细胞临床解读（TSO500 / Connected Insights）",
    "d5": "⑤ 公共组学签名关联与药物重定位（Correlation Engine）",
    "d6": "⑥ 多组学 QTL 因果定位（Connected Multiomics）",
    "d7": "⑦ 多基因风险评分与基因型填充（PRS Predict）",
    "d8": "⑧ 甲基化 / 表观遗传分型（5-Base + EpiSign）",
    "d9": "⑨ CRISPR 脱靶评估与扰动预测",
}
HEADLINE = {
    "d1": ("星号等位基因频率 vs CPIC 公布值", "Pearson r=0.93 / 平均绝对差 0.037"),
    "d2": ("ClinVar 致病/良性错义基准 AUROC", "AlphaMissense 0.966 / 共识(去REVEL) 0.959"),
    "d3": ("30 例模拟先证者致病基因排序召回", "表型×变异 Top-1 90% / Top-5 100%"),
    "d4": ("TMB 与 cBioPortal 一致性 / MSI 判别", "Spearman 0.990 / MSI AUROC 0.968"),
    "d5": ("跨平台同药召回（阳性对照）", "AUROC 0.625，Top5% 召回 0.264 (随机 0.05)"),
    "d6": ("SORT1 阳性对照共定位 + 因果变异", "PP.H4=1.000，rs12740374 PIP=1.00"),
    "d7": ("PRS 祖源偏移 / 填充一致率", "见 validation"),
    "d8": ("表观年龄时钟独立队列验证", "Horvath r=0.974 / MAE 3.69 岁"),
    "d9": ("CFD 排序 GUIDE-seq 实测脱靶", "AUROC 0.911（MIT 0.677 / 错配基线 0.734）"),
}
BADGE = {"rigorous": ("✅ 已计算验证", "ok"), "hypothesis": ("⚠️ 假设/待验证", "warn"),
         "demo-only": ("🔬 演示级交付", "demo")}


def b64img(p: Path) -> str:
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode()


def csv_preview(p: Path, n=12):
    try:
        df = pd.read_csv(p)
    except Exception:
        return ""
    total = len(df)
    if df.shape[1] > 12:
        df = df.iloc[:, :12]
    df = df.head(n)
    for c in df.columns:
        if df[c].dtype.kind == "f":
            df[c] = df[c].map(lambda v: f"{v:.4g}" if pd.notna(v) else "")
    th = "".join(f"<th>{html.escape(str(c))}</th>" for c in df.columns)
    tr = "".join("<tr>" + "".join(f"<td>{html.escape(str(v))}</td>" for v in row) + "</tr>"
                 for row in df.values)
    return (f'<div class="tblwrap"><div class="tblcap">{html.escape(p.name)} '
            f'<span class="dim">（前 {len(df)} 行 / 共 {total} 行）</span></div>'
            f'<table class="data"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table></div>')


def kv_table(d, depth=0):
    if not isinstance(d, dict):
        return html.escape(str(d))
    rows = []
    for k, v in d.items():
        if isinstance(v, dict) and depth < 2:
            vv = kv_table(v, depth + 1)
        elif isinstance(v, (list, tuple)):
            vv = html.escape(", ".join(map(str, v))[:400])
        else:
            vv = html.escape(str(v))
        rows.append(f"<tr><th>{html.escape(str(k))}</th><td>{vv}</td></tr>")
    return f'<table class="kv">{"".join(rows)}</table>'


def section(demo_id, s, d: Path):
    figs = sorted(d.glob("*.png"))
    csvs = [p for p in sorted(d.glob("*.csv")) if p.stat().st_size < 3_000_000]
    pick = [p for p in csvs if "client" in p.name.lower()][:2] + \
           [p for p in csvs if "client" not in p.name.lower()][:2]
    hon = "".join(
        f'<li><span class="badge {BADGE.get(lvl, ("?", "demo"))[1]}">'
        f'{BADGE.get(lvl, ("?", "demo"))[0]}</span> {html.escape(claim)}</li>'
        for claim, lvl in s.get("honesty", []))
    return f"""
<section id="{demo_id}" class="demo">
  <h2><span class="tag">{demo_id.upper()}</span> {html.escape(s.get('title', demo_id))}</h2>
  <p class="line">对标业务线：{html.escape(LINE.get(demo_id, ''))}</p>
  <div class="grid">
    <div class="card"><h4>客户样本 / 输入</h4><p>{html.escape(str(s.get('client_sample','')))}</p>
      <p class="dim">{html.escape(str(s.get('inputs','')))}</p></div>
    <div class="card"><h4>预训练 / 预计算资产（固定资产）</h4><ul>
      {''.join(f'<li>{html.escape(x)}</li>' for x in s.get('pretrained_assets', []))}</ul></div>
    <div class="card"><h4>方法</h4><ol>
      {''.join(f'<li>{html.escape(x)}</li>' for x in s.get('methods', []))}</ol></div>
  </div>
  <h4>核心结果</h4>
  <ul class="results">{''.join(f'<li>{html.escape(x)}</li>' for x in s.get('key_results', []))}</ul>
  <h4>可验证指标</h4>
  {kv_table(s.get('validation', {}))}
  {''.join(f'<figure><img src="{b64img(p)}" alt="{p.name}"><figcaption>{html.escape(p.name)}</figcaption></figure>' for p in figs)}
  {''.join(csv_preview(p) for p in pick)}
  <h4>交付物</h4>
  <p class="files">{''.join(f'<code>results/{demo_id}/{html.escape(x)}</code> ' for x in s.get('deliverables', []))}</p>
  <details><summary>适配边界 / 局限（必读）</summary><ul>
    {''.join(f'<li>{html.escape(x)}</li>' for x in s.get('limitations', []))}</ul></details>
  <h4>诚实性标注</h4><ul class="honesty">{hon}</ul>
</section>"""


def main():
    loaded = []
    for d in ORDER:
        f = RESULTS / d / "summary.json"
        if f.exists():
            loaded.append((d, json.loads(f.read_text()), RESULTS / d))
    ov = "".join(
        f"<tr><td>{html.escape(LINE.get(d,''))}</td><td><a href='#{d}'>{d.upper()}</a></td>"
        f"<td>{html.escape(HEADLINE.get(d,('',''))[0])}</td>"
        f"<td><b>{html.escape(HEADLINE.get(d,('',''))[1])}</b></td>"
        f"<td>{sum(1 for _, l in s.get('honesty', []) if l == 'rigorous')}/"
        f"{len(s.get('honesty', []))}</td></tr>"
        for d, s, _ in loaded)
    overview = (f'<section class="demo"><h2>总览：9 条业务线 → 可运行 demo → 可复算验证指标</h2>'
                f'<div class="tblwrap"><table class="data" style="font-size:12.5px">'
                f'<thead><tr><th>Illumina 业务线</th><th>Demo</th><th>主要验证方式</th>'
                f'<th>关键指标</th><th>✅已验证/总声明</th></tr></thead><tbody>{ov}'
                f'</tbody></table></div></section>')
    nav = "".join(f'<a href="#{d}">{d.upper()}</a>' for d, _, _ in loaded)
    n_rig = sum(1 for _, s, _ in loaded for _, l in s.get("honesty", []) if l == "rigorous")
    body = "".join(section(d, s, p) for d, s, p in loaded)
    css = """
:root{--bg:#f7f8fa;--fg:#1a1d21;--dim:#5b6470;--card:#fff;--line:#e3e6ea;--acc:#2e8b8b;
--ok:#1b7f5c;--warn:#b26a00;--demo:#4a5a8a;}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){--bg:#14171a;--fg:#e8eaed;
--dim:#9aa4af;--card:#1d2126;--line:#2e343b;--acc:#4fb3b3;--ok:#4cc39a;--warn:#e0a44a;--demo:#8fa3d6;}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);
font:15px/1.65 -apple-system,BlinkMacSystemFont,"Segoe UI","PingFang SC","Hiragino Sans GB",
"Microsoft YaHei",sans-serif}
header{padding:40px 16px 26px;border-bottom:1px solid var(--line);background:var(--card)}
.wrap{max-width:1100px;margin:0 auto;padding:0 16px}
h1{font-size:26px;margin:0 0 8px}h2{font-size:20px;margin:0 0 4px}h4{margin:22px 0 8px;font-size:14px;
letter-spacing:.04em;text-transform:uppercase;color:var(--dim)}
nav{position:sticky;top:0;background:var(--card);border-bottom:1px solid var(--line);
padding:10px 16px;z-index:9;overflow-x:auto;white-space:nowrap}
nav a{display:inline-block;margin-right:10px;padding:4px 11px;border:1px solid var(--line);
border-radius:99px;color:var(--fg);text-decoration:none;font-size:13px}
nav a:hover{border-color:var(--acc);color:var(--acc)}
section.demo{background:var(--card);border:1px solid var(--line);border-radius:14px;
padding:26px;margin:26px 0}
.tag{display:inline-block;background:var(--acc);color:#fff;border-radius:6px;padding:1px 9px;
font-size:14px;margin-right:6px}
.line{color:var(--dim);margin:2px 0 10px;font-size:13px}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:14px;margin:14px 0}
.card{border:1px solid var(--line);border-radius:10px;padding:14px;background:transparent}
.card h4{margin:0 0 8px}.card ul,.card ol{margin:0;padding-left:18px}
.card li{font-size:13px;margin-bottom:5px}
ul.results li{margin-bottom:8px}
table.kv{border-collapse:collapse;width:100%;font-size:13px;margin:6px 0}
table.kv th{text-align:left;padding:5px 10px;background:rgba(127,127,127,.07);
border:1px solid var(--line);width:38%;font-weight:600;vertical-align:top}
table.kv td{padding:5px 10px;border:1px solid var(--line)}
figure{margin:18px 0}figure img{width:100%;border:1px solid var(--line);border-radius:10px;
background:#fff}
figcaption{font-size:12px;color:var(--dim);margin-top:6px}
.tblwrap{overflow-x:auto;margin:14px 0}.tblcap{font-size:12px;color:var(--dim);margin-bottom:5px}
table.data{border-collapse:collapse;font-size:12px}
table.data th,table.data td{border:1px solid var(--line);padding:4px 8px;white-space:nowrap}
table.data th{background:rgba(127,127,127,.07);position:sticky;top:0}
.badge{display:inline-block;border-radius:5px;padding:0 7px;font-size:12px;margin-right:6px;
border:1px solid currentColor}
.badge.ok{color:var(--ok)}.badge.warn{color:var(--warn)}.badge.demo{color:var(--demo)}
ul.honesty{list-style:none;padding:0}ul.honesty li{margin-bottom:6px;font-size:13.5px}
code{background:rgba(127,127,127,.12);padding:1px 6px;border-radius:5px;font-size:12px}
.files code{display:inline-block;margin:0 4px 5px 0}
.dim{color:var(--dim)}details{margin:12px 0;font-size:13.5px}
summary{cursor:pointer;color:var(--acc)}
footer{padding:30px 16px 60px;color:var(--dim);font-size:13px}
@media(max-width:600px){section.demo{padding:16px}header{padding:26px 16px 18px}}
"""
    out = f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>CRO 单样本交付验证</title><style>{css}</style></head><body>
<header><div class="wrap">
<h1>基于开源预训练资产的 Illumina 测序后客制化分析 — 可运行 Demo 与验证结果</h1>
<p class="dim">共 {len(loaded)} 条业务线，每条都用公开数据跑通「预计算/预训练资产 → 单客户样本 → 客制化输出」，
并给出可复算的验证指标（{n_rig} 项标注为已计算验证）。所有内容仅供研究与方法学评估，不构成临床结论。</p>
</div></header>
<nav><div class="wrap">{nav}</div></nav>
<div class="wrap">{overview}{body}
<footer>由 <code>illumina_cro/</code> 模块自动生成；每个 demo 可独立复现：
<code>python3 -m illumina_cro.&lt;module&gt;</code>。原始结果见 <code>illumina_cro/results/</code>。</footer>
</div></body></html>"""
    p = ROOT / "cro_demo_report.html"
    p.write_text(out, encoding="utf-8")
    print(f"wrote {p} ({p.stat().st_size/1024:.0f} KB) from {len(loaded)} demos: "
          f"{', '.join(d for d, _, _ in loaded)}")
    return p


if __name__ == "__main__":
    main()
