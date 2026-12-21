"""跑完整个 demo：两条机制的定量内核 + 全部图。"""

from . import d1_run, d2_run, figures


def main():
    print("== Demo 1: HCC827 / 吉非替尼 / HGF–MET 旁路（机制 02+25）")
    r1 = d1_run.main()
    p = r1["probability"]
    print(f"   P(失配)={p['p_mismatch']:.3f}  落差中位 {p['gap_pp_quantiles'][2]:.0f} pp")
    print("== Demo 2: 二甲双胍 / 肺肿瘤 暴露门控（机制 29+10+30）")
    r2 = d2_run.main()
    q = r2["probability"]
    print(f"   P(暴露不支持)={q['p_mismatch']:.3f}  ρ 中位 {q['rho_peak_quantiles'][2]:.2e}")
    print("== 出图")
    figures.main()
    print("\n结果 JSON: results/d1.json, results/d2.json")
    print("图:       figures/mismatch/*.png")


if __name__ == "__main__":
    main()
