#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 6 — Metabolic overflow number
    phi = J_energy_demand / (sigma_r * Phi_r,max)
        = ATP flux the cell needs / max ATP flux the respiratory proteome can supply

Claim in the source table: a GENUINE sharp broken-line kink - below 1 no
overflow by-product (acetate / lactate), above 1 the by-product takes off
linearly once the respiratory proteome hard-cap is saturated.

This is a MODEL demo (the "proteome allocation model" the table itself names
for ratio 6), NOT a fit to raw data: the Basan et al. 2015 Nature source-data
tables sit behind the publisher (Springer ESM returns 403 from this sandbox),
so we reproduce their central, well-replicated result from the two-pathway
proteome-economy argument rather than overlay their points. The robust,
repeatedly observed empirical fact is only that a positive critical growth rate
lambda_c exists below which acetate excretion is ~0 and above which it is linear.

Two ways to meet the ATP demand J_E(lambda) = J_maint + c_E * lambda:
  * respiration: proteome-expensive per ATP flux, carbon-efficient.
    max ATP flux = sigma_r * Phi_r,max  (hard cap on respiratory proteome sector)
  * fermentation/overflow: proteome-cheap per ATP flux, carbon-wasteful ->
    secretes acetate. Used only AFTER respiration saturates.
Carbon-efficient optimum: use respiration first; overflow = max(0, J_E - cap).
Acetate flux proportional to the fermentative ATP flux.
=> acetate(lambda) = 0 for lambda < lambda_c, linear for lambda > lambda_c.
Kink at phi = J_E/cap = 1.
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_FIG = os.path.join(os.path.dirname(__file__), "..", "figures", "ratio_demos", "r6_overflow.png")
OUT_JSON = os.path.join(os.path.dirname(__file__), "results", "r6.json")

# proteome-economy parameters (illustrative, dimensionless/relative units)
J_MAINT = 0.3        # maintenance ATP flux (growth-independent)
C_E = 1.0            # ATP flux per unit growth rate
SIGMA_R = 1.0        # ATP flux per unit respiratory proteome
PHI_R_MAX = 1.0      # hard cap on respiratory proteome sector
ATP_PER_FERM = 0.4   # acetate produced per unit fermentative ATP flux (low yield)

CAP = SIGMA_R * PHI_R_MAX            # max respiratory ATP flux
LAMBDA_C = (CAP - J_MAINT) / C_E     # critical growth rate where phi crosses 1

def energy_demand(lam):
    return J_MAINT + C_E * lam

def acetate(lam):
    JE = energy_demand(lam)
    ferm = np.maximum(0.0, JE - CAP)
    return ATP_PER_FERM * ferm

def phi(lam):
    return energy_demand(lam) / CAP

def fit_breakpoint(lam, ace):
    """Confirm a broken-stick (continuous, 0 then linear) beats a single line."""
    # single straight line
    A1 = np.vstack([lam, np.ones_like(lam)]).T
    r1 = ace - A1 @ np.linalg.lstsq(A1, ace, rcond=None)[0]
    sse1 = float(r1 @ r1)
    # grid-search breakpoint for a hinge: y = b*max(0, lam - bp)
    best = None
    for bp in np.linspace(lam.min(), lam.max(), 400):
        x = np.maximum(0.0, lam - bp)
        b = float((x @ ace) / (x @ x)) if (x @ x) > 0 else 0.0
        r = ace - b * x
        sse = float(r @ r)
        if best is None or sse < best[0]:
            best = (sse, bp, b)
    return {"sse_single_line": sse1, "sse_hinge": best[0],
            "breakpoint": best[1], "slope_above": best[2]}

def main():
    lam = np.linspace(0.0, 1.6, 400)
    ace = acetate(lam)
    ph = phi(lam)

    # emulate a measurement series (noise-free kink; the physics is the point)
    lam_pts = np.linspace(0.1, 1.5, 15)
    ace_pts = acetate(lam_pts)
    fit = fit_breakpoint(lam_pts, ace_pts)

    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.7))

    ax[0].plot(lam, ace, color="#1240e0", lw=2.6)
    ax[0].plot(lam_pts, ace_pts, "o", color="#1240e0", ms=5, alpha=0.7)
    ax[0].axvline(LAMBDA_C, color="k", ls="--", lw=1)
    ax[0].text(LAMBDA_C + 0.02, 0.02, r"$\lambda_c$ ($\phi=1$)", fontsize=10)
    ax[0].fill_between(lam, 0, ace, where=(lam > LAMBDA_C), color="#1240e0", alpha=0.12)
    ax[0].set_xlabel(r"growth rate  $\lambda$")
    ax[0].set_ylabel("acetate overflow flux")
    ax[0].set_title("Broken-line kink: overflow is 0 then linear")

    ax[1].plot(ph, ace, color="#d6336c", lw=2.6)
    ax[1].axvline(1.0, color="k", ls="--", lw=1)
    ax[1].set_xlabel(r"ratio 6   $\phi = J_{\mathrm{demand}}/(\sigma_r\Phi_{r,\max})$")
    ax[1].set_ylabel("acetate overflow flux")
    ax[1].set_title("Overflow switches on exactly at $\\phi=1$")
    ax[1].set_xlim(0.3, ph.max())

    fig.suptitle("Ratio 6  Metabolic overflow (proteome-allocation MODEL): a genuine hard-cap kink at 1",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG, dpi=130, bbox_inches="tight")
    print("wrote", OUT_FIG)

    out = {
        "ratio": 6,
        "name": "metabolic overflow number",
        "model": "two-pathway proteome-allocation economy (respiration hard-cap then fermentation)",
        "data_source": ("MODEL only. Basan et al. 2015 Nature (nature15765) source data is behind "
                        "the publisher (Springer ESM 403 in sandbox); not overlaid. Reproduces their "
                        "central, well-replicated result: a positive critical growth rate lambda_c."),
        "params": {"J_maint": J_MAINT, "c_E": C_E, "sigma_r": SIGMA_R,
                   "Phi_r_max": PHI_R_MAX, "cap": CAP},
        "lambda_c": LAMBDA_C,
        "breakpoint_fit": fit,
        "finding": ("The hard respiratory-proteome cap makes acetate overflow a broken line: "
                    "identically 0 below lambda_c (phi<1) and linear above (phi>1). A hinge model "
                    "fits essentially exactly (SSE %.2e vs single-line SSE %.2e) with breakpoint "
                    "%.3f, matching the imposed lambda_c=%.3f. This is the hard-capacity archetype: "
                    "'1' is a real kink, unlike the smooth cross-system ratios 1-5."
                    % (fit["sse_hinge"], fit["sse_single_line"], fit["breakpoint"], LAMBDA_C)),
        "verdict_threshold_at_1": "REAL kink (hard proteome capacity); empirical overlay pending publisher access",
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(out, open(OUT_JSON, "w"), ensure_ascii=False, indent=2)
    print(json.dumps({"lambda_c": LAMBDA_C, "breakpoint_fit": fit}, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
