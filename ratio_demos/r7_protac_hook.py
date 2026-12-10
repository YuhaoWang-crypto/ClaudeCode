#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 7 — Ternary hook-window ratio
    phi = [D] / sqrt(Kd,POI * Kd,E3)

Claim in the source table: there is a strict analytic optimum - in the ideal
symmetric non-cooperative limit the ternary complex peaks exactly at phi = 1.
We demonstrate the PROTAC "hook effect" by solving the three-body mass-action
equilibrium (Target + PROTAC + E3 ligase), locate the dose that maximises the
productive ternary complex, and show it sits at phi ~ 1; we then show how
positive cooperativity alpha shifts and sharpens the window.

Equilibria (D = PROTAC, T = target/POI, E = E3):
    [DT]  = [D][T]/Kd1
    [DE]  = [D][E]/Kd2
    [TDE] = alpha * [D][T][E] / (Kd1 Kd2)
Conservation of T0, E0, D0 solved numerically for free [D],[T],[E].

The bell shape is the core PROTAC/molecular-glue liability: raising dose past
the optimum DESTROYS ternary complex (each of T and E gets saturated by PROTAC
separately, so the bridge cannot form). That is a real, usable design rule.
"""
import json, os
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_FIG = os.path.join(os.path.dirname(__file__), "..", "figures", "ratio_demos", "r7_protac_hook.png")
OUT_JSON = os.path.join(os.path.dirname(__file__), "results", "r7.json")

def solve_ternary(D0, T0, E0, Kd1, Kd2, alpha):
    """Solve equilibrium for given totals; return dict of species concentrations."""
    # unknown free D in (0, D0). Given free D, free T and E solve linearly:
    #   T0 = T (1 + D/Kd1 + alpha*D*E/(Kd1 Kd2))
    #   E0 = E (1 + D/Kd2 + alpha*D*T/(Kd1 Kd2))
    # couple through the alpha term -> fixed-point on (T,E) for fixed D.
    def TE_given_D(D):
        T, E = T0, E0
        for _ in range(200):
            T_new = T0 / (1 + D / Kd1 + alpha * D * E / (Kd1 * Kd2))
            E_new = E0 / (1 + D / Kd2 + alpha * D * T_new / (Kd1 * Kd2))
            if abs(T_new - T) < 1e-15 and abs(E_new - E) < 1e-15:
                T, E = T_new, E_new
                break
            T, E = T_new, E_new
        return T, E

    def massbalance_D(D):
        T, E = TE_given_D(D)
        DT = D * T / Kd1
        DE = D * E / Kd2
        TDE = alpha * D * T * E / (Kd1 * Kd2)
        return D + DT + DE + TDE - D0

    # bracket
    lo, hi = 1e-18, D0
    D = brentq(massbalance_D, lo, hi, xtol=1e-18, rtol=1e-12, maxiter=500)
    T, E = TE_given_D(D)
    DT = D * T / Kd1
    DE = D * E / Kd2
    TDE = alpha * D * T * E / (Kd1 * Kd2)
    return {"D": D, "T": T, "E": E, "DT": DT, "DE": DE, "TDE": TDE}

def ternary_curve(D0s, T0, E0, Kd1, Kd2, alpha):
    return np.array([solve_ternary(d, T0, E0, Kd1, Kd2, alpha)["TDE"] for d in D0s])

def main():
    Kd1 = 100.0   # nM, PROTAC-POI
    Kd2 = 100.0   # nM, PROTAC-E3
    T0 = 10.0     # nM target
    E0 = 10.0     # nM E3
    geo = np.sqrt(Kd1 * Kd2)

    D0s = np.logspace(-1, 6, 800)   # nM total PROTAC

    scenarios = {
        "alpha=1 (ideal)":   1.0,
        "alpha=5 (positive coop.)": 5.0,
        "alpha=30 (strong coop.)": 30.0,
    }
    results = {}
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.7))
    colors = ["#1240e0", "#0ca678", "#d6336c"]

    for (lab, alpha), c in zip(scenarios.items(), colors):
        TDE = ternary_curve(D0s, T0, E0, Kd1, Kd2, alpha)
        imax = int(np.argmax(TDE))
        D0_peak = float(D0s[imax])
        # free-D ratio at the peak
        sp = solve_ternary(D0_peak, T0, E0, Kd1, Kd2, alpha)
        phi_freeD = sp["D"] / geo
        results[lab] = {
            "alpha": alpha,
            "D0_peak_nM": D0_peak,
            "freeD_peak_nM": sp["D"],
            "phi_at_peak_freeD": phi_freeD,
            "max_TDE_nM": float(TDE[imax]),
            "max_ternary_fraction_of_target": float(TDE[imax] / T0),
        }
        ax[0].plot(D0s, TDE, color=c, lw=2.3, label=lab)
        ax[0].plot(D0_peak, TDE[imax], "o", color=c, ms=6)

    ax[0].set_xscale("log")
    ax[0].set_xlabel("total PROTAC dose  $[D]_0$  (nM)")
    ax[0].set_ylabel("ternary complex  [TDE]  (nM)")
    ax[0].set_title("Hook effect: ternary is bell-shaped in dose")
    ax[0].legend(frameon=False, fontsize=9)

    # second panel: ternary vs free-D ratio phi, ideal case; mark phi=1
    alpha = 1.0
    TDE = ternary_curve(D0s, T0, E0, Kd1, Kd2, alpha)
    freeD = np.array([solve_ternary(d, T0, E0, Kd1, Kd2, alpha)["D"] for d in D0s])
    phi = freeD / geo
    ax[1].plot(phi, TDE / TDE.max(), color="#1240e0", lw=2.4)
    ax[1].axvline(1.0, color="k", ls="--", lw=1)
    ipk = int(np.argmax(TDE))
    ax[1].plot(phi[ipk], 1.0, "o", color="#1240e0", ms=7)
    ax[1].set_xscale("log")
    ax[1].set_xlabel(r"ratio 7   $\phi=[D]_{\mathrm{free}}/\sqrt{K_{d1}K_{d2}}$")
    ax[1].set_ylabel("ternary (normalised)")
    ax[1].set_title(r"Ideal symmetric limit: peak at $\phi\approx1$"
                    + f"\n(peak at $\\phi$={phi[ipk]:.2f})")
    ax[1].set_xlim(1e-3, 1e3)

    fig.suptitle("Ratio 7  PROTAC ternary hook: an exact analytic optimum near 1 (dose-window design rule)",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG, dpi=130, bbox_inches="tight")
    print("wrote", OUT_FIG)

    out = {
        "ratio": 7,
        "name": "ternary hook-window ratio",
        "model": "three-body mass-action equilibrium (POI + PROTAC + E3)",
        "data_source": "none (analytic); parameterisable from PROTAC-DB 3.0 Kd/cooperativity",
        "params": {"Kd1_nM": Kd1, "Kd2_nM": Kd2, "T0_nM": T0, "E0_nM": E0},
        "scenarios": results,
        "finding": ("Ternary complex is bell-shaped in dose (the hook effect): beyond the optimum, "
                    "more PROTAC destroys ternary. In the ideal symmetric non-cooperative limit the "
                    "peak sits at free-D ratio phi ~ 1 (phi_peak=%.2f). Positive cooperativity alpha "
                    "raises and widens the productive window. '1' is a true analytic optimum, not a "
                    "fitted boundary." % results["alpha=1 (ideal)"]["phi_at_peak_freeD"]),
        "verdict_threshold_at_1": "REAL analytic optimum (ideal symmetric limit)",
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(out, open(OUT_JSON, "w"), ensure_ascii=False, indent=2)
    print(json.dumps(results, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
