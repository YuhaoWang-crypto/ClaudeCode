"""跑完整个 demo：十四条机制的定量内核 + 全部图 + 仪表板数据。"""

from . import (d1_run, d2_run, d3_run, d4_run, d5_run, d6_run, d7_run,
               d8_run, d9_run, d10_run, d11_run, d12_run,
               d13_run, d14_run,
               figures, make_dashboard_data)
from . import data_request, run_calibration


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

    print("== Demo 7: HCT116 肿瘤球 / 多柔比星 / 空间梯度（机制 17+08+15）")
    r7 = d7_run.main()
    p7 = r7["probability"]
    sc7 = max(a["max_abs_err"] for a in r7["selfcheck"]["analytic"])
    print(f"   P(整球判失配)={p7['p_mismatch_bulk']:.3f}  P(核心判失配)={p7['p_mismatch_core']:.3f}"
          f"  P(整球说没事/核心说失配)={p7['p_bulk_says_fine_core_says_mismatch']:.3f}"
          f"  解析自检 {sc7:.0e}")

    print("== Demo 8: WM989 / 维莫非尼 / 预存 vs 诱导（机制 22+20+24）")
    r8 = d8_run.main()
    ni = r8["nonidentifiability"]
    fl = r8["fluctuation"]
    print(f"   均值只差 {100 * ni['mean_relative_difference']:.1f}% 而方差-均值比差 "
          f"{ni['vmr_ratio']:.0e} 倍；涨落检验要 {fl['n_cultures_for_power_80']} 个平行培养"
          f"（均值检验永远到不了 0.8）")

    print("== Demo 9: REF52 / 血清 / Rb–E2F 开关（机制 03+19）")
    r9 = d9_run.main()
    p9, k9 = r9["probability"], r9["ranking"]
    sq = r9["selfcheck"]["folds"]["sqrt_scaling"]["fitted_exponent"]
    print(f"   机制有能力 P={p9['p_capable']:.3f}  这个实验撞上 P={p9['p_mismatch']:.3f}"
          f"（采样点选错漏掉 {p9['missed_fold']:.1f} 倍）"
          f"  开关不可逆占 {p9['p_irreversible']:.3f}")
    print(f"   最佳测量 EVPPI {k9['control_arm']['best_measurement_evppi']:.2f} 组 < "
          f"EVPI 天花板 {k9['evpi_groups']:.2f} 组 ⇒ 留对照，别测"
          f"；鞍结自检指数 {sq:.3f}（期望 0.5）")

    print("== Demo 10: MCF7 / DNA 损伤 / p53 脉冲还是持续（机制 18+05）")
    r10 = d10_run.main()
    p10 = r10["probability"]
    s10 = r10["selfcheck"]
    rq = r10["sampling"]["requirement"][-1]
    print(f"   P(失配)={p10['p_mismatch']:.3f}  而两个情境的 p53 累积量相对差 "
          f"{s10['matched_auc']['rel_diff']:.0e}（按构造相同）")
    print(f"   看出在动：间隔 ≤{rq['max_dt_detect_variability']:g} h；"
          f"认出周期：间隔 ≤{rq['max_dt_recover_period']:g} h"
          f"（奈奎斯特 {r10['sampling']['period_h']/2:.2f} h）")

    print("== Demo 11: HCT116 / 多柔比星 / 胞内外 pH（机制 12）")
    r11 = d11_run.main()
    p11, d11d = r11["probability"], r11["direction"]
    print(f"   P(失配)={p11['p_mismatch']:.3f}  组织更敏感的比例 "
          f"{p11['p_tissue_better']:.3f} —— 方向是单边的")
    print(f"   符号定理：{d11d['sign_theorem']['n_grid']} 点网格无一负值；"
          f"换成弱酸才翻号（"
          f"{list(d11d['charge'].values())[1]['gap_pp']:+.1f} pp）")
    ta = r11["three_arms"]
    print(f"   只酸化培养液能复现 {100*ta['frac_reproduced']:.0f}%，"
          f"漏 {ta['missed_pp']:.1f} pp")

    print("== Demo 12: Z-138 / EZH2 抑制 / EZH1 冗余（机制 04）")
    r12 = d12_run.main()
    p12, dc, dv = r12["probability"], r12["decomposition"], r12["division"]
    print(f"   P(失配)={p12['p_mismatch']:.3f}  落差中位 "
          f"{p12['gap_pp_quantiles'][2]:.0f} pp")
    print(f"   复制稀释份额中位 {dc['dilution_share_quantiles'][1]:.2f} > "
          f"旁系同源酶 {dc['paralog_share_quantiles'][1]:.2f}"
          f"（原表只点了后者）")
    print(f"   把分裂速度调成一样，落差只从 {dv['gap_nominal_pp']:.1f} 掉到 "
          f"{dv['gap_if_division_matched_pp']:.1f} pp")

    print("== Demo 13: BRAF 黑色素瘤 / RAFi / 基质硬度与机械记忆（机制 13+21+14）")
    r13 = d13_run.main()
    p13, s13 = r13["probability"], r13["sign"]
    print(f"   P(失配)={p13['p_mismatch']:.3f}  组织更敏感 {p13['p_tissue_sensitive']:.3f} "
          f"vs 更耐药 {p13['p_tissue_resistant']:.3f} —— 符号会翻")
    print(f"   变号刚度 {s13['sign_flips'][0]:.0f} kPa；牵引力最优 "
          f"{s13['E_optimal_traction']:.0f} kPa，塑料只有最优的 "
          f"{100 * s13['T_plastic_vs_optimum']:.0f}%")
    k13 = r13["ranking"]
    print(f"   先验 {k13['p_prior']:.3f} vs 阈值 {k13['p_star']:.3f} ⇒ "
          f"{k13['rows'][0]['label']} 净值 {k13['rows'][0]['net_groups']:+.2f} 组"
          f"（十四条里唯一为正的一项）")

    print("== Demo 14: 菌群 / 抗 PD-L1 关联的可迁移性（机制 27）")
    r14 = d14_run.main()
    n14, e14, dp14 = r14["null_slice"], r14["evalue"], r14["design_power"]
    print(f"   真实效应恰好为零时：合并 OR {n14['pooled_or_median']:.2f}、"
          f"判阳 {100 * n14['p_pooled_calls_positive']:.0f}%（名义 5%）；"
          f"留一中心一致率 {n14['agreement_mean']:.3f}")
    print(f"   合并 OR 低于 {e14['or_fully_explicable_by_center']:.2f} 的关联，"
          f"单靠中心（强度 {e14['center_or_strength']:.2f}）就能解释光")
    print(f"   有效 n {dp14['effective_n']['n_effective']:.0f}/"
          f"{dp14['effective_n']['n_total']:.0f}，"
          f"{dp14['K_now']} 个中心的上界是 "
          f"{dp14['effective_n']['ceiling_from_K']:.0f} ⇒ 要信息只能加中心")

    print("== 标定管线（先验→后验、恢复检验、AFM 扫描）")
    run_calibration.full_report()
    print("== 数据需求清单")
    data_request.main(["--template"])

    print("== 出图")
    figures.main()
    print("== 仪表板数据")
    make_dashboard_data.main()
    print("\n结果 JSON: results/d1.json … d14.json, calibration.json")
    print("数据表:    results/measurements_template.csv（待填）")
    print("图:        figures/mismatch/*.png")
    print("仪表板:    mismatch_prescreen/dashboard/（index.html + data.json）")


if __name__ == "__main__":
    main()
