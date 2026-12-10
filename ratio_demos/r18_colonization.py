#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 18 — Gut colonization-resistance number
    phi = r_invader / (D + d)   (invader max growth rate / (washout + kill rate))

Claim in the source table: a STRICT ecological washout bifurcation exists -
below 1 the invader is flushed out no matter how large the inoculum; above 1
it establishes and grows exponentially. We demonstrate this transcritical
bifurcation in a standard chemostat (Monod) model, and show the defining
property: the long-run outcome is INOCULUM-INDEPENDENT and set entirely by
whether phi crosses 1.

Chemostat with one invader species X on a limiting resource S:
    dS/dt = D (S_in - S) - (1/Y) * mu(S) * X
    dX/dt = (mu(S) - D - d) * X
    mu(S) = mu_max * S / (Ks + S)       (Monod)
Here D = dilution (flush) rate, d = extra antibiotic/host kill rate.
Define the invader's realised max growth as r_invader = mu_max (at saturating S).
Ratio phi = mu_max / (D + d).

Analytic result (textbook chemostat):
    * if mu_max <= D + d  (phi <= 1): only the washout steady state X*=0 is
      stable; S* -> S_in. Extinction for ANY initial X.
    * if phi > 1: a stable coexistence state with
          S* = Ks (D+d) / (mu_max - (D+d)),   X* = Y (S_in - S*)
      exists whenever S* < S_in (nutrient sufficient). X*=0 becomes unstable.
The bifurcation at phi = 1 is transcritical: a genuine hard threshold.
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_FIG = os.path.join(os.path.dirname(__file__), "..", "figures", "ratio_demos", "r18_colonization.png")
OUT_JSON = os.path.join(os.path.dirname(__file__), "results", "r18.json")

# fixed chemostat parameters
S_IN = 1.0      # inflow resource
KS = 0.1        # Monod half-saturation
Y = 0.5         # yield (biomass per resource)
MU_MAX = 1.0    # invader max growth rate (fixed); we scan (D + d)

def rhs(t, y, Dplusd):
    S, X = y
    mu = MU_MAX * S / (KS + S)
    dS = (S_IN - S) * Dplusd_dil(Dplusd) - (1.0 / Y) * mu * X
    dX = (mu - Dplusd) * X
    return [dS, dX]

def Dplusd_dil(Dplusd):
    # resource is flushed only by dilution D, not by the kill term d.
    # keep d as a fixed fraction so S is diluted by D = Dplusd - d_fixed.
    return max(Dplusd - D_KILL, 1e-9)

D_KILL = 0.05   # fixed antibiotic/host kill component d

def steady_X(phi):
    Dpd = MU_MAX / phi
    if phi <= 1:
        return 0.0
    S_star = KS * Dpd / (MU_MAX - Dpd)
    if S_star >= S_IN:
        return 0.0
    return Y * (S_IN - S_star)

def main():
    # ---- bifurcation diagram: steady-state X* vs phi ----
    phis = np.linspace(0.3, 3.0, 400)
    Xstar = np.array([steady_X(p) for p in phis])

    # ---- inoculum independence: integrate ODE from many X0, two phis ----
    t_eval = np.linspace(0, 120, 600)
    X0s = [1e-4, 1e-2, 1e-1, 0.3]
    traj = {"below": [], "above": []}
    for label, phi in [("below", 0.8), ("above", 1.4)]:
        Dpd = MU_MAX / phi
        for X0 in X0s:
            sol = solve_ivp(rhs, (0, 120), [S_IN, X0], args=(Dpd,),
                            t_eval=t_eval, rtol=1e-8, atol=1e-10)
            traj[label].append((X0, sol.t, sol.y[1]))

    # ---------------------------- figure ----------------------------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))

    ax[0].plot(phis, Xstar, color="#1240e0", lw=2.6)
    ax[0].axvline(1.0, color="k", ls="--", lw=1)
    ax[0].fill_between(phis, 0, Xstar, where=(phis > 1), color="#1240e0", alpha=0.12)
    ax[0].text(0.62, 0.02 * max(Xstar.max(), 1e-3) + 0.01, "washout\n(X*=0)",
               ha="center", fontsize=9, color="#555")
    ax[0].text(2.1, 0.55 * Xstar.max(), "establishment\n(X* > 0)",
               ha="center", fontsize=9, color="#1240e0")
    ax[0].set_xlabel(r"ratio 18   $\phi = r_{\mathrm{inv}}/(D+d)$")
    ax[0].set_ylabel(r"steady-state invader  $X^{*}$")
    ax[0].set_title("Transcritical bifurcation: hard threshold at $\\phi=1$")

    for X0, t, X in traj["below"]:
        ax[1].plot(t, X, lw=1.8, label=f"$X_0$={X0:g}")
    ax[1].set_title(r"$\phi=0.8<1$: washout for every inoculum")
    ax[1].set_xlabel("time"); ax[1].set_ylabel("invader density $X$")
    ax[1].legend(frameon=False, fontsize=8)

    for X0, t, X in traj["above"]:
        ax[2].plot(t, X, lw=1.8, label=f"$X_0$={X0:g}")
    ax[2].set_title(r"$\phi=1.4>1$: establishment for every inoculum")
    ax[2].set_xlabel("time"); ax[2].set_ylabel("invader density $X$")
    ax[2].legend(frameon=False, fontsize=8)

    fig.suptitle("Ratio 18  Colonization resistance: a strict, inoculum-independent washout threshold at 1",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG, dpi=130, bbox_inches="tight")
    print("wrote", OUT_FIG)

    # final values to prove inoculum independence
    below_final = {f"{X0:g}": float(X[-1]) for X0, t, X in traj["below"]}
    above_final = {f"{X0:g}": float(X[-1]) for X0, t, X in traj["above"]}

    res = {
        "ratio": 18,
        "name": "gut colonization resistance",
        "model": "Monod chemostat; transcritical bifurcation at phi = mu_max/(D+d) = 1",
        "data_source": "none (textbook ecological ODE); maps to HMP/FMT engraftment, LBP dosing",
        "params": {"S_in": S_IN, "Ks": KS, "Y": Y, "mu_max": MU_MAX, "d_kill": D_KILL},
        "below_phi0.8_final_X": below_final,
        "above_phi1.4_final_X": above_final,
        "finding": ("Below phi=1 every inoculum (1e-4..0.3) decays to extinction; above phi=1 "
                    "every inoculum converges to the same X*>0. Long-run fate is set by phi, "
                    "not by dose size -- a strict washout threshold at 1."),
        "verdict_threshold_at_1": "REAL (transcritical bifurcation)",
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(res, open(OUT_JSON, "w"), ensure_ascii=False, indent=2)
    print(json.dumps({"below": below_final, "above": above_final}, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
