"""要测什么、按什么顺序测 —— 从十四条 demo 已经算好的 EVPPI 里直接导出。

前十四条每一条都做过留一 EVPPI：假想把某个参数测准（先验塌缩到一点），
决策损失平均能降多少"组"。减去该测法的代价，就是净值。

**净值为正的测量才值得做。** 这张表就是按净值排的，所以它不是"把所有参数
都测一遍"的清单，而是"只测这几个，其余别花钱"的清单。

    python3 -m mismatch_prescreen.data_request            # 打印清单
    python3 -m mismatch_prescreen.data_request --template # 生成待填 CSV
"""

from __future__ import annotations

import json
import pathlib
import sys

from . import bayes_calibrate as CAL
from . import observables as OB

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
TEMPLATE = RESULTS / "measurements_template.csv"

# 每条 demo 里，除了参数本身，还有哪些"派生量"值得测 —— 一条曲线同时约束
# 好几个参数，而且能把模型本身证伪，所以往往比单测一个参数更值钱。
KEY_DERIVED = {
    "D1": [("inhibition_cellline_72h", "细胞系 72 h 相对抑制率", "", "活力测定（CTG）"),
           ("inhibition_tissue_72h", "组织背景 72 h 相对抑制率", "", "加 HGF 的活力测定")],
    "D3": [("inhibition_cellline", "细胞系相对抑制率", "", "活力测定"),
           ("inhibition_tissue", "组织背景相对抑制率", "", "活力测定")],
    "D11": [("cell_accum_ratio", "整细胞药量比（细胞系/组织）", "倍", "LC-MS/MS 或荧光定量"),
            ("lyso_fraction_cellline", "溶酶体内药量占比", "", "LysoTracker 共定位"),
            ("nuclear_bound_ratio", "核内结合药量比", "倍", "分级分离 / 共聚焦")],
    "D12": [("mark_rel_cellline", "细胞系 H3K27me3 剩余比例", "", "WB 或 CUT&RUN"),
            ("mark_rel_tissue", "组织背景 H3K27me3 剩余比例", "", "WB 或 CUT&RUN")],
    "D13": [("stiffness_at_peak_traction_kPa", "牵引力峰值所在刚度", "kPa",
             "刚度梯度水凝胶 + 牵引力显微（TFM）"),
            ("traction_ratio_tissue_over_plastic", "牵引力比（组织刚度/塑料）", "倍", "TFM 两点"),
            ("pFAK_tissue", "组织刚度上的 pFAK", "", "WB 或 IF"),
            ("yap_48h_after_replating", "换基底后 48 h 核内 YAP", "", "IF 核质比"),
            ("history_artifact_48h_pp", "仅由扩增历史造成的假差异", "pp",
             "两种扩增历史 + 同一终末基底")],
    "D14": [("pooled_or", "合并优势比", "", "既有队列，直接算"),
            ("stratified_or", "按中心分层后的优势比", "", "既有队列，直接算"),
            ("loco_agreement", "留一中心方向一致率", "", "既有队列，直接算"),
            ("center_sd_outcome", "中心间结局基线的标准差", "logit", "既有队列，直接算")],
}


def load(demo: str) -> dict | None:
    f = RESULTS / f"{demo.lower()}.json"
    return json.loads(f.read_text()) if f.exists() else None


def collect(min_net: float = -1e9) -> list:
    """把十四条的排序表拼成一张，按净值排。"""
    out = []
    for i in range(1, 15):
        demo = f"D{i}"
        d = load(demo)
        if not d:
            continue
        rk = d.get("ranking", {})
        p_prior = rk.get("p_prior")
        p_star = rk.get("p_star")
        if p_prior is None:                      # D1–D8 放在别处，键名各不相同
            pr = d.get("probability", {}) or {}
            for k in ("p_mismatch", "p_mismatch_bulk"):
                if isinstance(pr.get(k), (int, float)):
                    p_prior = pr[k]
                    break
        rdec = rk.get("decision") if isinstance(rk.get("decision"), dict) else {}
        if p_prior is None:
            p_prior = rdec.get("p_prior")
        if p_star is None:
            # 代价存在 <demo>_DECISION 里，而不是结果 JSON 里
            from . import params as _P
            dd = getattr(_P, f"{demo}_DECISION", None) or {}
            ck = (dd.get("cost_keep_arm") or rdec.get("cost_keep_arm")
                  or _P.DECISION.get("cost_keep_arm"))
            cm = (dd.get("cost_missed") or rdec.get("cost_missed")
                  or _P.DECISION.get("cost_missed"))
            if ck and cm:
                p_star = ck / cm
        for r in rk.get("rows", []):
            net = r.get("net_groups")
            if net is None or net < min_net:
                continue
            # 代价的键名在十四条里有三套写法（cost_groups /
            # measure_cost_groups / cost），D3–D6 干脆没存。只认一个键，
            # 会把大半张表悄悄丢掉 —— 这里统一归一化，取不到就按
            # provenance 从 COST_MEASURE 还原。
            cost = next((r[k] for k in ("cost_groups", "measure_cost_groups",
                                        "cost") if r.get(k) is not None), None)
            if cost is None:
                from . import params as _PP
                cost = _PP.COST_MEASURE.get(r.get("provenance"))
            if r.get("evppi_groups") is None or cost is None:
                continue
            out.append(dict(
                demo=demo, title=d.get("title", ""), key=r["key"],
                label=r.get("label", r["key"]), unit=r.get("unit", ""),
                assay=r.get("assay", ""), provenance=r.get("provenance", ""),
                ST=r.get("ST_decision") or 0.0, evppi=r.get("evppi_groups"),
                cost=cost, net=net,
                p_prior=p_prior, p_star=p_star))
    out.sort(key=lambda r: (-(r["net"] or 0), -(r["ST"] or 0)))
    return out


def build_template() -> list:
    """待填 CSV：净值为正的测量在前，其次是每条 demo 的关键派生量。"""
    rows, seen = [], set()
    for r in collect():
        if (r["net"] or 0) <= 0 or r["provenance"] == "design":
            continue
        rows.append(dict(
            demo=r["demo"], quantity=r["key"], unit=r["unit"], assay=r["assay"],
            kind="lognormal", gsd="1.3",
            why=f"净值 +{r['net']:.2f} 组（EVPPI {r['evppi']:.2f} − 代价 {r['cost']:.2f}）"
                f"；ST={r['ST']:.3f}"))
        seen.add((r["demo"], r["key"]))
    for demo, items in KEY_DERIVED.items():
        d = load(demo)
        for q, label, unit, assay in items:
            if (demo, q) in seen:
                continue
            rows.append(dict(demo=demo, quantity=q, unit=unit, assay=assay,
                             kind="lognormal", gsd="1.3",
                             why=f"派生量：{label}。一条就能同时约束多个参数，"
                                 f"并可直接检验模型是否被证伪"))
            seen.add((demo, q))
    return rows


def main(argv=None) -> None:
    argv = sys.argv[1:] if argv is None else argv
    rows = collect()
    pos = [r for r in rows if (r["net"] or 0) > 0
           and r["provenance"] != "design"]
    design = [r for r in rows if (r["net"] or 0) > 0
              and r["provenance"] == "design"]

    print("=" * 94)
    print("净值为正的测量 —— 只有这些值得花钱")
    print("=" * 94)
    if not pos:
        print("  （一条都没有）")
    for r in pos:
        print(f"  {r['demo']:>4s}  {r['label']:<18s} {r['assay']:<34s}"
              f" EVPPI {r['evppi']:+.2f} − 代价 {r['cost']:.2f} = 净 {r['net']:+.2f} 组")
    print(f"\n  其余 {len(rows) - len(pos) - len(design)} 项的净值 ≤ 0："
          f"先验已经把决策推到一边，测了也不改变动作。")
    if design:
        print("\n  以下是**设计量**，不是测量 —— 代价为 0 是因为它由你选定，不用花钱测，")
        print("  但选在哪里会改变结论，所以要有意识地定，而不是沿用默认：")
        for r in design:
            print(f"    {r['demo']:>4s}  {r['label']:<18s} 影响 {r['evppi']:+.2f} 组"
                  f"  —— {r['assay'] or '实验设计参数'}")

    print("\n" + "=" * 94)
    print("各条 demo 的决策位置（先验概率 vs 翻转阈值）")
    print("=" * 94)
    print(f"  {'demo':<5s}{'P(失配)':>9s}{'阈值 P*':>9s}  {'距离':>7s}  说明")
    seen = set()
    for r in rows:
        if r["demo"] in seen or r["p_prior"] is None or r["p_star"] is None:
            continue
        seen.add(r["demo"])
        gap = r["p_prior"] - r["p_star"]
        note = ("两者很近 —— 测量在这里才有价值" if abs(gap) < 0.08 else
                "先验已远在阈值之上，直接保留" if gap > 0 else
                "先验已远在阈值之下，直接不保留")
        print(f"  {r['demo']:<5s}{r['p_prior']:>9.3f}{r['p_star']:>9.3f}"
              f"  {gap:>+7.3f}  {note}")

    if "--template" in argv:
        t = build_template()
        TEMPLATE.parent.mkdir(parents=True, exist_ok=True)
        CAL.write_template(TEMPLATE, t)
        print(f"\n待填数据表已写入 {TEMPLATE}（{len(t)} 行）")
        print("填好 value 列（以及需要时的 gsd/n/kind），然后：")
        print(f"  python3 -m mismatch_prescreen.run_calibration {TEMPLATE}")


if __name__ == "__main__":
    main()
