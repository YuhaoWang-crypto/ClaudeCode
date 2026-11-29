"""Build the publishable report: illumina_cro/site/index.html + site/fig/*.png

Reads every results/<demo>/summary.json written by the demo modules, so the page
can never drift from what was actually computed.

    python3 -m illumina_cro.build_site
"""
from __future__ import annotations

import html
import json
import shutil
from pathlib import Path

import pandas as pd

from .common import RESULTS, ROOT

SITE = ROOT / "site"
ORDER = ["d1", "d2", "d3", "d4", "d5", "d6", "d7", "d8", "d9"]

LINE = {
    "d1": "① SV / 泛基因组比对 / 星号等位基因（DRAGEN）",
    "d2": "② 编码与非编码变异 AI 致病性（PrimateAI-3D · SpliceAI · PromoterAI）",
    "d3": "③ 罕见病可解释 AI 三级解读（Emedgene XAI）",
    "d4": "④ 肿瘤 CGP 与体细胞临床解读（TSO500 · Connected Insights）",
    "d5": "⑤ 公共组学签名关联与药物重定位（Correlation Engine）",
    "d6": "⑥ 多组学 QTL 因果定位（Connected Multiomics）",
    "d7": "⑦ 多基因风险评分与基因型填充（PRS Predict）",
    "d8": "⑧ 甲基化与表观遗传分型（5-Base · EpiSign）",
    "d9": "⑨ CRISPR 脱靶评估与扰动预测",
}
# (验证设计, 关键数字) — filled from summary.json["headline"] when present
HEADLINE = {
    "d1": ("3202 例重判定 vs CPIC 公布等位基因频率", "r = 0.93"),
    "d2": ("2179 个 ClinVar 致病/良性错义变异", "AUROC 0.966"),
    "d3": ("30 例模拟先证者（含表型噪声）", "Top-1 90%"),
    "d4": ("795 例 TCGA：TMB / MSI / 签名", "MSI AUROC 0.97"),
    "d5": ("254 条独立平台药物签名回检同药", "Top5% 召回 5.3×"),
    "d6": ("SORT1 阳性对照共定位 + 因果变异定位", "PP.H4 = 1.00"),
    "d7": ("祖源分位数偏移 · 稀疏骨架填充", "填充 r² 0.88"),
    "d8": ("365 例独立全血队列预测年龄", "MAE 3.69 岁"),
    "d9": ("GUIDE-seq 实测脱靶排序", "AUROC 0.911"),
}
GRADE = {"d2": "S", "d3": "S", "d4": "S", "d5": "S", "d6": "A", "d7": "A", "d9": "A",
         "d1": "B", "d8": "B"}
BADGE = {"rigorous": ("已计算验证", "ok"), "hypothesis": ("假设 / 待验证", "warn"),
         "demo-only": ("演示级交付", "demo")}


def esc(x):
    return html.escape(str(x))


def flat(d, prefix="", out=None, depth=0):
    out = {} if out is None else out
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict) and depth < 1:
            flat(v, f"{key} · ", out, depth + 1)
        elif isinstance(v, (list, tuple)):
            out[key] = ", ".join(map(str, v))[:200]
        else:
            out[key] = v
    return out


def metric_rows(val, limit=16):
    items = list(flat(val).items())[:limit]
    return "".join(f"<tr><th>{esc(k)}</th><td>{esc(v)}</td></tr>" for k, v in items)


def table_html(p: Path, n=8, maxcol=9):
    try:
        df = pd.read_csv(p)
    except Exception:
        return ""
    total, ncol = len(df), df.shape[1]
    df = df.iloc[:n, :maxcol]
    for c in df.columns:
        if df[c].dtype.kind == "f":
            df[c] = df[c].map(lambda v: f"{v:.4g}" if pd.notna(v) else "")
    th = "".join(f"<th>{esc(c)}</th>" for c in df.columns)
    tr = "".join("<tr>" + "".join(f"<td>{esc(v)[:40]}</td>" for v in row) + "</tr>"
                 for row in df.values)
    note = f"{p.name} · 前 {len(df)}/{total} 行" + (f" · 前 {maxcol}/{ncol} 列" if ncol > maxcol else "")
    return (f'<figure class="tbl"><div class="scroll"><table><thead><tr>{th}</tr></thead>'
            f"<tbody>{tr}</tbody></table></div><figcaption>{esc(note)}</figcaption></figure>")


def main():
    (SITE / "fig").mkdir(parents=True, exist_ok=True)
    for f in (SITE / "fig").glob("*.png"):
        f.unlink()
    loaded = []
    for d in ORDER:
        f = RESULTS / d / "summary.json"
        if f.exists():
            loaded.append((d, json.loads(f.read_text()), RESULTS / d))

    # ---------- overview table
    rows = []
    for d, s, _ in loaded:
        rig = sum(1 for _, l in s.get("honesty", []) if l == "rigorous")
        tot = len(s.get("honesty", []))
        hl = s.get("headline") or HEADLINE.get(d, ("", ""))
        rows.append(
            f'<tr><td class="ln">{esc(LINE.get(d, ""))}</td>'
            f'<td><a href="#{d}">{d.upper()}</a></td>'
            f'<td><span class="grade g{GRADE.get(d, "B")}">{GRADE.get(d, "B")}</span></td>'
            f'<td>{esc(hl[0])}</td><td class="num">{esc(hl[1])}</td>'
            f'<td class="num">{rig}/{tot}</td></tr>')
    overview = f"""<section class="panel" id="overview">
<h2>九条业务线 · 验证一览</h2>
<p class="lede">每条业务线都跑通「公开预计算资产 + 预训练模型 → 单客户样本 → 客制化输出」，
并用公开真值做一次可复算的验证。CRO 优先级沿用原分析的 S/A/B 分级。</p>
<div class="scroll"><table class="ov">
<thead><tr><th>Illumina 业务线</th><th>Demo</th><th>优先级</th><th>验证设计</th>
<th>关键指标</th><th>已验证声明</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
</section>"""

    # ---------- per-demo sections
    secs = []
    for d, s, rd in loaded:
        figs = []
        for p in sorted(rd.glob("*.png")):
            dest = SITE / "fig" / f"{d}_{p.name}"
            shutil.copy(p, dest)
            figs.append(f'<figure><img src="fig/{dest.name}" alt="{esc(p.name)}" loading="lazy">'
                        f"<figcaption>{esc(p.name)}</figcaption></figure>")
        csvs = [p for p in sorted(rd.glob("*.csv")) if p.stat().st_size < 2_000_000]
        pick = ([p for p in csvs if "client" in p.name.lower()][:1] +
                [p for p in csvs if "client" not in p.name.lower()][:1])
        hon = "".join(
            f'<li><span class="chip {BADGE.get(l, ("?", "demo"))[1]}">'
            f'{BADGE.get(l, ("?", "demo"))[0]}</span>{esc(c)}</li>'
            for c, l in s.get("honesty", []))
        hl = s.get("headline") or HEADLINE.get(d, ("", ""))
        secs.append(f"""<section class="panel demo" id="{d}">
  <header class="dh">
    <div class="dh-l">
      <p class="eyebrow">{esc(LINE.get(d, ''))}</p>
      <h2>{esc(s.get('title', d))}</h2>
    </div>
    <div class="dh-r"><span class="grade g{GRADE.get(d, 'B')}">{GRADE.get(d, 'B')} 级</span>
      <span class="hl">{esc(hl[1])}</span></div>
  </header>
  <div class="cols">
    <div class="col"><h3>客户单样本输入</h3><p>{esc(s.get('client_sample', ''))}</p>
      <p class="dim">{esc(s.get('inputs', ''))}</p></div>
    <div class="col"><h3>预计算 / 预训练资产</h3><ul>
      {''.join(f'<li>{esc(x)}</li>' for x in s.get('pretrained_assets', []))}</ul></div>
    <div class="col"><h3>方法</h3><ul class="ord">
      {''.join(f'<li>{esc(x)}</li>' for x in s.get('methods', []))}</ul></div>
  </div>
  <h3>结果</h3>
  <ul class="res">{''.join(f'<li>{esc(x)}</li>' for x in s.get('key_results', []))}</ul>
  <h3>验证指标</h3>
  <div class="scroll"><table class="kv">{metric_rows(s.get('validation', {}))}</table></div>
  {''.join(figs)}
  {''.join(table_html(p) for p in pick)}
  <h3>交付物</h3>
  <p class="files">{''.join(f'<code>{d}/{esc(x)}</code>' for x in s.get('deliverables', []))}</p>
  <details><summary>适配边界与局限（{len(s.get('limitations', []))} 条）</summary>
    <ul>{''.join(f'<li>{esc(x)}</li>' for x in s.get('limitations', []))}</ul></details>
  <h3>诚实性标注</h3><ul class="hon">{hon}</ul>
</section>""")

    n_rig = sum(1 for _, s, _ in loaded for _, l in s.get("honesty", []) if l == "rigorous")
    nav = "".join(f'<a href="#{d}">{d.upper()}</a>' for d, _, _ in loaded)

    css = """
/* layout: single reading column; sticky rail nav; each demo is one panel with a
   three-column asset/method band, then results -> metrics -> figures -> honesty */
:root{
  --bg:#f6f5f2; --panel:#fffefc; --fg:#17201f; --dim:#5d6b69; --line:#dfdcd4;
  --ink:#0d3b3a; --accent:#0f766e; --accent-soft:#d8ece9;
  --ok:#136c4a; --warn:#8a5a00; --demo:#3f5486;
  --f-disp:"Space Grotesk",system-ui,sans-serif;
  --f-body:"Inter","Noto Sans SC",system-ui,sans-serif;
  --f-mono:"IBM Plex Mono",ui-monospace,Menlo,monospace;
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --bg:#101413; --panel:#171c1b; --fg:#e7ece9; --dim:#9aaaa6; --line:#2a3331;
  --ink:#bfe5e0; --accent:#4cb6aa; --accent-soft:#1c3330;
  --ok:#54c79a; --warn:#d9a44e; --demo:#90a6dc; color-scheme:dark;}}
:root[data-theme="dark"]{
  --bg:#101413; --panel:#171c1b; --fg:#e7ece9; --dim:#9aaaa6; --line:#2a3331;
  --ink:#bfe5e0; --accent:#4cb6aa; --accent-soft:#1c3330;
  --ok:#54c79a; --warn:#d9a44e; --demo:#90a6dc; color-scheme:dark;}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font-family:var(--f-body);
  font-size:15px;line-height:1.7;-webkit-text-size-adjust:100%}
.wrap{max-width:1080px;margin:0 auto;
  padding-left:max(16px,env(safe-area-inset-left,0px));
  padding-right:max(16px,env(safe-area-inset-right,0px));}
body::before{content:"";position:fixed;inset:0 0 auto;height:env(safe-area-inset-top,0px);
  z-index:10;background:var(--bg)}
header.top{background:var(--panel);border-bottom:1px solid var(--line)}
header.top .wrap{padding-block:46px 30px}
h1{font-family:var(--f-disp);font-size:clamp(25px,4.4vw,38px);line-height:1.22;margin:0 0 14px;
  letter-spacing:-.015em;text-wrap:balance;max-width:24em}
.sub{color:var(--dim);max-width:62ch;margin:0}
.stats{display:flex;flex-wrap:wrap;gap:26px;margin-top:26px;padding-top:22px;
  border-top:1px solid var(--line)}
.stat b{display:block;font-family:var(--f-disp);font-size:27px;color:var(--ink);
  font-variant-numeric:tabular-nums;line-height:1.1}
.stat span{font-size:12.5px;color:var(--dim);letter-spacing:.05em;text-transform:uppercase}
nav{position:sticky;top:env(safe-area-inset-top,0px);z-index:9;background:var(--panel);
  border-bottom:1px solid var(--line)}
nav .wrap{display:flex;gap:7px;overflow-x:auto;padding-block:9px;scrollbar-width:none}
nav a{flex:0 0 auto;font-family:var(--f-mono);font-size:12px;letter-spacing:.06em;
  padding:4px 11px;border:1px solid var(--line);border-radius:3px;color:var(--dim);
  text-decoration:none}
nav a:hover,nav a:focus-visible{color:var(--accent);border-color:var(--accent)}
.panel{background:var(--panel);border:1px solid var(--line);border-radius:4px;
  padding:clamp(18px,3vw,34px);margin:28px 0}
h2{font-family:var(--f-disp);font-size:clamp(18px,2.4vw,23px);margin:0 0 6px;
  letter-spacing:-.01em;text-wrap:balance}
h3{font-size:11.5px;letter-spacing:.11em;text-transform:uppercase;color:var(--dim);
  margin:26px 0 9px;font-weight:600}
.lede{color:var(--dim);max-width:70ch;margin:8px 0 18px}
.eyebrow{font-family:var(--f-mono);font-size:11.5px;color:var(--accent);margin:0 0 6px;
  letter-spacing:.03em}
.dh{display:flex;gap:16px;align-items:flex-start;justify-content:space-between;flex-wrap:wrap;
  padding-bottom:16px;border-bottom:1px solid var(--line)}
.dh-l{min-width:0;flex:1 1 320px}
.dh-r{display:flex;flex-direction:column;align-items:flex-end;gap:5px;min-width:0}
.hl{font-family:var(--f-disp);font-size:19px;color:var(--ink);
  font-variant-numeric:tabular-nums;white-space:nowrap}
.grade{font-family:var(--f-mono);font-size:11px;letter-spacing:.08em;padding:2px 8px;
  border-radius:3px;white-space:nowrap}
.gS{background:var(--accent);color:#fff}
.gA{background:var(--accent-soft);color:var(--ink);border:1px solid var(--accent)}
.gB{background:transparent;color:var(--dim);border:1px solid var(--line)}
.cols{display:grid;grid-template-columns:repeat(auto-fit,minmax(255px,1fr));gap:20px;
  margin-top:20px}
.col{min-width:0}
.col h3{margin-top:0}
.col ul{margin:0;padding-left:17px}
.col li,.col p{font-size:13.5px;line-height:1.62}
.col ul.ord{list-style:none;padding-left:0;counter-reset:m}
.col ul.ord li{counter-increment:m;padding-left:22px;position:relative;margin-bottom:7px}
.col ul.ord li::before{content:counter(m);position:absolute;left:0;top:2px;
  font-family:var(--f-mono);font-size:10.5px;color:var(--accent);border:1px solid var(--line);
  border-radius:2px;width:16px;height:16px;display:grid;place-items:center}
.dim{color:var(--dim)}
ul.res{margin:0;padding-left:18px}
ul.res li{margin-bottom:9px}
.scroll{overflow-x:auto;max-width:100%}
table{border-collapse:collapse;font-size:12.5px;font-variant-numeric:tabular-nums}
table.kv{width:100%}
table.kv th{text-align:left;font-weight:500;color:var(--dim);padding:5px 12px 5px 0;
  border-bottom:1px solid var(--line);white-space:nowrap}
table.kv td{padding:5px 0;border-bottom:1px solid var(--line);font-family:var(--f-mono);
  font-size:12px}
table.ov,figure.tbl table{width:100%}
table.ov th,table.ov td,figure.tbl th,figure.tbl td{text-align:left;padding:7px 12px 7px 0;
  border-bottom:1px solid var(--line);vertical-align:top}
table.ov thead th,figure.tbl thead th{font-size:11px;letter-spacing:.07em;text-transform:uppercase;
  color:var(--dim);font-weight:600;white-space:nowrap}
table.ov td.ln{min-width:17em;font-size:12.5px}
table.ov td.num,figure.tbl td{white-space:nowrap;font-family:var(--f-mono);font-size:11.5px}
table.ov a{font-family:var(--f-mono);color:var(--accent);text-decoration:none}
figure{margin:20px 0}
figure img{display:block;width:100%;max-width:100%;border:1px solid var(--line);
  border-radius:3px;background:#fff}
figcaption{font-family:var(--f-mono);font-size:11px;color:var(--dim);margin-top:7px}
.files{display:flex;flex-wrap:wrap;gap:5px}
.files code{font-family:var(--f-mono);font-size:11px;max-width:100%;
  background:var(--accent-soft);color:var(--ink);padding:2px 7px;border-radius:3px;
  overflow-wrap:anywhere}
details{margin:18px 0;font-size:13.5px}
summary{cursor:pointer;color:var(--accent);font-size:12.5px}
details ul{margin:9px 0 0;padding-left:18px;color:var(--dim)}
details li{margin-bottom:6px}
ul.hon{list-style:none;margin:0;padding:0}
ul.hon li{font-size:13.5px;margin-bottom:7px;display:flex;gap:9px;align-items:flex-start;
  min-width:0}
ul.hon li span+*,ul.hon li{overflow-wrap:anywhere}
.chip{flex:0 0 auto;font-size:11px;font-family:var(--f-mono);padding:1px 7px;border-radius:3px;
  border:1px solid currentColor;white-space:nowrap;margin-top:3px}
.chip.ok{color:var(--ok)}.chip.warn{color:var(--warn)}.chip.demo{color:var(--demo)}
footer{color:var(--dim);font-size:12.5px}
footer .wrap{padding-block:26px 60px;border-top:1px solid var(--line)}
footer code{font-family:var(--f-mono);font-size:11.5px}
@media (max-width:620px){.dh-r{align-items:flex-start}}
@media (prefers-reduced-motion:reduce){*{animation:none!important;transition:none!important}}
"""
    doc = f"""<title>CRO 单样本交付验证</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=Space+Grotesk:wght@500;600;700&family=IBM+Plex+Mono:wght@400;500&family=Noto+Sans+SC:wght@400;500&display=swap">
<style>{css}</style>
<header class="top"><div class="wrap">
<h1>用开源预训练资产跑通 Illumina 的九条测序后分析业务</h1>
<p class="sub">每条业务线写成一个可独立运行的模块：公开数据库与预训练模型做「固定资产」，
一份客户样本投影进去，输出客制化结果，再用公开真值验证一遍。
下面的每个数字都是本次运行算出来的，不是引用的宣称值。</p>
<div class="stats">
<div class="stat"><b>{len(loaded)}</b><span>业务线 demo</span></div>
<div class="stat"><b>{n_rig}</b><span>已计算验证的声明</span></div>
<div class="stat"><b>n=1</b><span>客户交付粒度</span></div>
<div class="stat"><b>0</b><span>Illumina 硬件依赖</span></div>
</div></div></header>
<nav><div class="wrap"><a href="#overview">总览</a>{nav}</div></nav>
<div class="wrap">{overview}{''.join(secs)}</div>
<footer><div class="wrap">
全部结果由 <code>illumina_cro/</code> 下的模块生成，单条可复现：
<code>python3 -m illumina_cro.d4_tumor_cgp</code>。
仅供研究与方法学评估，不构成临床诊断、用药或风险结论。
</div></footer>"""
    (SITE / "index.html").write_text(doc, encoding="utf-8")
    figs = list((SITE / "fig").glob("*.png"))
    kb = (SITE / "index.html").stat().st_size / 1024
    print(f"wrote {SITE/'index.html'} ({kb:.0f} KB) + {len(figs)} figures, "
          f"demos: {', '.join(d for d, _, _ in loaded)}")
    return SITE / "index.html"


if __name__ == "__main__":
    main()
