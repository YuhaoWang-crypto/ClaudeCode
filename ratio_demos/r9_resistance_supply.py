#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 9 — Resistance-mutation supply number
    phi = N * mu * L   (population size * per-site mutation rate * number of resistance sites)
        = expected number of pre-existing resistant cells at treatment start

Claim in the source table: a hard probabilistic watershed. Far below 1, a
targeted drug / antibiotic / antiviral reliably works (no resistant mutant
pre-exists); cross 1 and a resistant lineage almost certainly already exists ->
monotherapy is doomed, combination is required.

The existence probability is exact (Poisson zero-class of the Luria-Delbruck
process): P(>=1 resistant) = 1 - exp(-phi). Transition centred at phi = 1.
We also (a) Monte-Carlo the Luria-Delbruck "jackpot" distribution to show the
count is heavy-tailed (variance >> mean, so you cannot average it away), and
(b) show how a two-drug combination moves the watershed by ~1/(mu*L) in
population size -- the quantitative single-vs-combination decision rule.
"""
import json, os
import numpy as np
rng = np.random.default_rng(11)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_FIG = os.path.join(os.path.dirname(__file__), "..", "figures", "ratio_demos", "r9_resistance_supply.png")
OUT_JSON = os.path.join(os.path.dirname(__file__), "results", "r9.json")

def p_resistance(phi):
    return 1.0 - np.exp(-phi)

def luria_delbruck_mc(N, mu_eff, ncultures=20000):
    """
    Final mutant count per culture under Luria-Delbruck.
    Number of mutational events k ~ Poisson(mu_eff*N) (one chance per division,
    ~N divisions). An event at population size u (uniform in 1..N) founds a clone
    that grows deterministically to N/u cells by harvest. Total = sum of clone sizes.
    """
    m = mu_eff * N
    counts = np.zeros(ncultures)
    k_all = rng.poisson(m, ncultures)
    for i, k in enumerate(k_all):
        if k == 0:
            continue
        u = rng.uniform(1.0, N, k)          # population size when each mutation arose
        counts[i] = np.sum(np.floor(N / u))
    return counts

def main():
    # ---- panel 1: existence probability vs phi ----
    phi = np.logspace(-3, 2, 500)
    P = p_resistance(phi)

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    ax[0].semilogx(phi, P, color="#1240e0", lw=2.6)
    ax[0].axvline(1.0, color="k", ls="--", lw=1)
    ax[0].axhline(1 - np.exp(-1), color="#ccc", ls=":", lw=1)
    ax[0].text(1.1, 0.2, r"$\phi=1$: $P=0.63$", fontsize=9)
    ax[0].set_xlabel(r"ratio 9   $\phi = N\,\mu\,L$")
    ax[0].set_ylabel(r"P(>=1 pre-existing resistant cell)")
    ax[0].set_title(r"Watershed: $P=1-e^{-\phi}$")

    # ---- panel 2: Luria-Delbruck jackpot distribution vs Poisson ----
    N = 1e7
    mu_eff = 5e-7          # phi = N*mu_eff = 5
    phi_mc = N * mu_eff
    counts = luria_delbruck_mc(N, mu_eff, ncultures=20000)
    pois = rng.poisson(phi_mc, 20000)
    # survival function P(X >= x) on log-log
    def surv(x):
        xs = np.sort(x)
        ccdf = 1.0 - np.arange(len(xs)) / len(xs)
        return xs, ccdf
    xL, cL = surv(counts[counts > 0])
    xP, cP = surv(pois[pois > 0])
    ax[1].loglog(xL, cL, color="#d6336c", lw=2.2, label=f"Luria-Delbruck (var/mean={counts.var()/max(counts.mean(),1e-9):.0f})")
    ax[1].loglog(xP, cP, color="#0ca678", lw=2.0, ls="--", label=f"Poisson (var/mean=1)")
    ax[1].set_xlabel("resistant cells per culture")
    ax[1].set_ylabel("P(X >= x)")
    ax[1].set_title(f"Jackpot: heavy tail at $\\phi$={phi_mc:.0f}")
    ax[1].legend(frameon=False, fontsize=8.5)

    # ---- panel 3: monotherapy vs combination, watershed vs N ----
    mu, L = 1e-9, 10          # per-bp per-division, number of resistance sites
    muL = mu * L
    Ns = np.logspace(4, 18, 400)
    P_mono = p_resistance(Ns * muL)
    P_combo = p_resistance(Ns * muL * muL)   # need resistance to BOTH independent drugs
    ax[2].semilogx(Ns, P_mono, color="#d6336c", lw=2.4, label="monotherapy  $N\\mu L$")
    ax[2].semilogx(Ns, P_combo, color="#1240e0", lw=2.4, label="2-drug combo  $N(\\mu L)^2$")
    N_mono = 1.0 / muL
    N_combo = 1.0 / (muL * muL)
    var_over_mean = float(counts.var() / max(counts.mean(), 1e-9))
    ax[2].axvline(N_mono, color="#d6336c", ls=":", lw=1)
    ax[2].axvline(N_combo, color="#1240e0", ls=":", lw=1)
    ax[2].axvspan(1e8, 1e9, color="#888", alpha=0.12)
    ax[2].text(1.3e8, 0.05, "1 cm3 tumor\n~1e9 cells", fontsize=8, color="#555")
    ax[2].set_xlabel("population size  N  (cells)")
    ax[2].set_ylabel("P(pre-existing resistance)")
    ax[2].set_title("Combination moves the watershed by $1/\\mu L$")
    ax[2].legend(frameon=False, fontsize=9)

    fig.suptitle("Ratio 9  Resistance-mutation supply: a probabilistic watershed at N*mu*L = 1",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG, dpi=130, bbox_inches="tight")
    print("wrote", OUT_FIG)

    out = {
        "ratio": 9,
        "name": "resistance-mutation supply number",
        "model": "Luria-Delbruck existence probability (exact) + fluctuation MC + combination rule",
        "data_source": "none (population genetics); maps to fluctuation assays, ctDNA burden, mutation-rate DBs",
        "params": {"example_mu_per_bp": mu, "L_sites": L, "mu_eff": muL},
        "watershed_N_monotherapy": N_mono,
        "watershed_N_combination": N_combo,
        "mc": {"N": N, "mu_eff": mu_eff, "phi": phi_mc,
               "mean_mutants": float(counts.mean()), "var_mutants": float(counts.var()),
               "var_over_mean": float(counts.var() / max(counts.mean(), 1e-9)),
               "P_ge1_mc": float((counts > 0).mean()), "P_ge1_analytic": float(p_resistance(phi_mc))},
        "finding": ("Existence of pre-existing resistance is a sharp watershed P=1-exp(-N mu L), centred "
                    "at phi=1 (P=0.63). The Luria-Delbruck count is heavy-tailed (var/mean ~ %.0f in MC, "
                    "not 1), so 'on average low' does not protect you -- jackpot cultures dominate. "
                    "Monotherapy fails above N~1/muL=%.0e cells (a 1 cm3 tumor ~1e9 exceeds it); a 2-drug "
                    "combination pushes the watershed to N~1/(muL)^2=%.0e, essentially eliminating "
                    "pre-existing resistance. This is the quantitative single-vs-combination rule."
                    % (var_over_mean, N_mono, N_combo)),
        "verdict_threshold_at_1": "REAL probabilistic watershed",
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(out, open(OUT_JSON, "w"), ensure_ascii=False, indent=2)
    print(json.dumps({k: out[k] for k in ("watershed_N_monotherapy", "watershed_N_combination", "mc")},
                     ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
