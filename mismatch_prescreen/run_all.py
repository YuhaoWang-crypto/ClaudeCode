"""跑完整个 demo：六条机制的定量内核 + 全部图 + 仪表板数据。"""

from . import (d1_run, d2_run, d3_run, d4_run, d5_run, d6_run, figures,
               make_dashboard_data)


def main():
    print("== Demo 1: HCC827 / 吉非替尼 / HGF–MET 旁路（机制 02+25）")
    p = d1_run.main()["probability"]
    print(f"   P(失配)={p['p_mismatch']:.3f}  落差中位 {p['gap_pp_quantiles'][2]:.0f} pp")

    print("== Demo 2: 二甲双胍 / 肺肿瘤 暴露门控（机制 29+10+30）")
    q = d2_run.main()["probability"]
    print(f"   P(暴露不支持)={q['p_mismatch']:.3f}  ρ 中位 {q['rho_peak_quantiles'][2]:.2e}")

    print("== Demo 3: RKO / 维莫非尼 / 负反馈解除（机制 01+18）")
    r3 = d3_run.main()
    p3 = r3["probability"]
    print(f"   P(失配)={p3['p_mismatch']:.3f}  落差中位 {p3['gap_pp_quantiles'][2]:.0f} pp"
          f"  决策翻转读出时间 t*={r3['consequence']['t_star_h']:.0f} h")

    print("== Demo 4: HeLa / TRAIL / 群体异质性与尾部（机制 06+23）")
    r4 = d4_run.main()
    print(f"   判据 A（均值）P={r4['criterion_a']['p_mismatch']:.4f} —— 结构性失灵；"
          f"判据 B（尾部）P={r4['probability']['p_mismatch']:.3f}")

    print("== Demo 5: A549 / GLS 抑制 / 培养液胱氨酸（机制 07+09+11）")
    r5 = d5_run.main()
    p5 = r5["probability"]
    c5 = r5["shadow_prices"]["decomposition"]["checks"][1]
    print(f"   P(失配)={p5['p_mismatch']:.3f}  落差中位 {p5['gap_pp_quantiles'][2]:.0f} pp"
          f"  谷氨酸外排 {r5['consequence']['glu_efflux']['ratio']:.1f}×"
          f"  恒等式残差 {c5['residual_path']:.0e}")

    print("== Demo 6: Jurkat → 人原代 T 细胞（机制 J1+26+28）")
    r6 = d6_run.main()
    p6 = r6["probability"]
    ab = r6["ablation"]
    print(f"   P(选错冠军)={p6['p_mismatch']:.3f}  结构性盲区={p6['p_false_inert']:.3f}"
          f"  换 PTEN 完好亚株后 ={ab['cells']['PTEN 完好 / 有超激动类']['p_mismatch']:.3f}")

    print("== 出图")
    figures.main()
    print("== 仪表板数据")
    make_dashboard_data.main()
    print("\n结果 JSON: results/d1.json … d6.json")
    print("图:        figures/mismatch/*.png")
    print("仪表板:    mismatch_prescreen/dashboard/（index.html + data.json）")


if __name__ == "__main__":
    main()
