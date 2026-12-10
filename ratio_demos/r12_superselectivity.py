#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 12 — Multivalent super-selectivity number
    phi = sigma_R / sigma_R*   (receptor density / critical flip density)

Claim in the source table: a GENUINE sharp on/off boundary exists, and the
cliff at phi = 1 gets sharper the higher the valency k.

This is the opposite of cross-system ratios 1-5 (smooth gradients). Here we
show from the Martinez-Veracoechea & Frenkel super-selectivity model
(PNAS 2011) that a multivalent binder's bound fraction is a SHARP, tunable
step in receptor density, and that the selectivity alpha = d(ln theta)/d(ln sigma)
peaks far above 1 and grows with valency.

Model (transparent mean-field, standard super-selectivity treatment):
    * particle carries k ligands; each ligand can form 0/1 bond to a receptor.
    * single-bond activity a = sigma * Kbond  (receptor density x single-bond
      association constant, folding in local concentration / configurational cost).
    * surface partition function over bond number i=0..k:  Q(a) = (1+a)^k.
    * a particle counts as "attached" if it has >=1 bond; its statistical weight
      relative to the unbound (bulk) reference W gives the adsorbed fraction
          theta(sigma) = (Q-1) / (Q-1 + W).
    * selectivity alpha(sigma) = d ln theta / d ln sigma  (log-log slope).

No external data needed; this is a first-principles statistical-mechanics demo.
Everything is dimensionless. We additionally compute the practical BD quantity:
the tumor/healthy therapeutic window theta(sigma_hi)/theta(sigma_lo) as a
function of valency, which is the whole point of low-affinity/high-valency
CAR-T and targeted-LNP design (on-target off-tumor mitigation).
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_FIG = os.path.join(os.path.dirname(__file__), "..", "figures", "ratio_demos", "r12_superselectivity.png")
OUT_JSON = os.path.join(os.path.dirname(__file__), "results", "r12.json")

W = 1.0e4          # bulk reference weight (sets where the transition sits; fixed)
KBOND = 1.0        # single-bond association constant (absorb units into sigma)

def theta_of_sigma(sigma, k, W=W, Kbond=KBOND):
    a = sigma * Kbond
    # use log-space for (1+a)^k with large k
    lnQ = k * np.log1p(a)
    Q = np.exp(lnQ)
    Qm1 = np.expm1(lnQ)            # Q - 1, accurate for small a
    return Qm1 / (Qm1 + W)

def critical_sigma(k, W=W, Kbond=KBOND):
    # theta = 0.5  ->  Q - 1 = W  ->  (1+a)^k = 1 + W
    a_star = np.expm1(np.log1p(W) / k)
    return a_star / Kbond

def alpha_of_sigma(sigma, k):
    ls = np.log(sigma)
    lt = np.log(theta_of_sigma(sigma, k))
    return np.gradient(lt, ls)

def main():
    valencies = [1, 2, 5, 15, 40]
    sigma = np.logspace(-6, 2, 4000)

    curves, alphas, sstar, amax = {}, {}, {}, {}
    for k in valencies:
        th = theta_of_sigma(sigma, k)
        al = alpha_of_sigma(sigma, k)
        curves[k] = th
        alphas[k] = al
        sstar[k] = float(critical_sigma(k))
        amax[k] = float(np.nanmax(al))

    # ---- practical window: high-antigen tumor vs low-antigen healthy ----
    # Fixed 10x receptor-density contrast between the two cell types. For each
    # valency we TUNE the single-bond affinity so the critical density sigma*(k)
    # sits at the geometric mean of the two cell types (u = sigma/sigma*): this
    # is exactly the super-selectivity design move. Discrimination then improves
    # with valency. Work in normalised density u so sigma*(k) is pinned to 1.
    def theta_u(u, k, W=W):
        a_star = np.expm1(np.log1p(W) / k)   # single-bond activity at sigma*
        lnQ = k * np.log1p(a_star * u)
        Qm1 = np.expm1(lnQ)
        return Qm1 / (Qm1 + W)

    contrast = 10.0
    u_lo, u_hi = 1.0 / np.sqrt(contrast), np.sqrt(contrast)
    window = {}
    for k in valencies:
        tl = float(theta_u(u_lo, k))
        th = float(theta_u(u_hi, k))
        window[k] = {"theta_low": tl, "theta_high": th,
                     "window_ratio": (th / tl) if tl > 0 else float("inf")}

    # ---------------------------- figure ----------------------------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    cmap = plt.cm.viridis(np.linspace(0.08, 0.86, len(valencies)))

    for c, k in zip(cmap, valencies):
        ax[0].plot(sigma / sstar[k], curves[k], color=c, lw=2.2, label=f"k = {k}")
    ax[0].axvline(1.0, color="k", ls="--", lw=1, alpha=0.6)
    ax[0].set_xscale("log")
    ax[0].set_xlabel(r"receptor density  $\sigma_R/\sigma_R^{*}$  (ratio 12)")
    ax[0].set_ylabel(r"bound fraction  $\theta$")
    ax[0].set_title("Higher valency $k$ -> sharper on/off step at ratio = 1")
    ax[0].legend(frameon=False, fontsize=9)
    ax[0].set_xlim(1e-2, 1e2)

    for c, k in zip(cmap, valencies):
        ax[1].plot(sigma / sstar[k], alphas[k], color=c, lw=2.2, label=f"k = {k}")
    ax[1].axhline(1.0, color="r", ls=":", lw=1.2)
    ax[1].axvline(1.0, color="k", ls="--", lw=1, alpha=0.6)
    ax[1].set_xscale("log")
    ax[1].set_xlabel(r"receptor density  $\sigma_R/\sigma_R^{*}$")
    ax[1].set_ylabel(r"selectivity  $\alpha=\mathrm{d}\ln\theta/\mathrm{d}\ln\sigma$")
    ax[1].set_title(r"$\alpha>1$ = super-selective; peak grows with $k$")
    ax[1].set_xlim(1e-2, 1e2)

    ks = np.array(valencies, float)
    wr = np.array([window[k]["window_ratio"] for k in valencies])
    amx = np.array([amax[k] for k in valencies])
    ax[2].plot(ks, wr, "o-", color="#1240e0", lw=2.2, label="tumor/healthy window (10x density)")
    ax[2].set_xlabel("valency  $k$")
    ax[2].set_ylabel(r"$\theta_{\mathrm{tumor}}/\theta_{\mathrm{healthy}}$", color="#1240e0")
    ax[2].tick_params(axis="y", labelcolor="#1240e0")
    ax[2].set_yscale("log")
    ax2b = ax[2].twinx()
    ax2b.plot(ks, amx, "s--", color="#d6336c", lw=1.8, label=r"peak $\alpha$")
    ax2b.set_ylabel(r"peak selectivity  $\alpha_{\max}$", color="#d6336c")
    ax2b.tick_params(axis="y", labelcolor="#d6336c")
    ax[2].set_title("Low-affinity + high-valency = wider therapeutic window")

    fig.suptitle("Ratio 12  Multivalent super-selectivity: a REAL, valency-tunable threshold at 1",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG, dpi=130, bbox_inches="tight")
    print("wrote", OUT_FIG)

    res = {
        "ratio": 12,
        "name": "multivalent super-selectivity",
        "model": "Martinez-Veracoechea & Frenkel 2011 mean-field; theta=(Q-1)/(Q-1+W), Q=(1+a)^k",
        "data_source": "none (first-principles statistical mechanics)",
        "valencies": valencies,
        "critical_sigma": {str(k): sstar[k] for k in valencies},
        "peak_selectivity_alpha": {str(k): amax[k] for k in valencies},
        "therapeutic_window_10x": {str(k): window[k] for k in valencies},
        "finding": ("Bound fraction is a sharp step in receptor density; the step "
                    "sharpens and peak selectivity alpha grows monotonically with valency. "
                    "sigma/sigma*=1 is a genuine on/off boundary (unlike smooth ratios 1-5). "
                    "A 10x tumor/healthy antigen contrast is amplified from ~%.1fx (k=1) to "
                    "~%.0fx (k=40) bound-fraction window."
                    % (window[1]["window_ratio"], window[40]["window_ratio"])),
        "verdict_threshold_at_1": "REAL (tunable by valency and single-bond affinity)",
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(res, open(OUT_JSON, "w"), ensure_ascii=False, indent=2)
    print(json.dumps({k: res[k] for k in ("peak_selectivity_alpha", "finding")}, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
