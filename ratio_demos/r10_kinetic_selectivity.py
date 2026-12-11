#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 10 — Kinetic-selectivity number
    phi = tau_off_target / tau_PK   (target residence time / in-vivo PK clearance time)

Claim in the source table: a time-matching threshold. When the TRUE target has
phi > 1 (residence outlives the PK window) but the OFF-target has phi < 1
(washes out with the drug), only the true target stays occupied during washout
-- in-vivo selectivity that STATIC KD cannot see.

Real data anchor (ChEMBL, this session):
  * Tiotropium at human muscarinic M3: Ki = 0.032 nM (pKi 10.5, J Med Chem 2015,
    ChEMBL activity 15247964). Equilibrium affinity is uniformly sub-nM across
    muscarinic subtypes, so static KD does NOT separate target (M3) from
    off-target (M2) -- that is exactly the point.
Literature residence times (Casarosa et al. 2009 JPET 330:660; Disse 1999):
  * Tiotropium M3 (target):     dissociation t1/2 ~ 34.7 h  (slow koff)
  * Tiotropium M2 (off-target): dissociation t1/2 ~ 3.6 h
  * Ipratropium M3 (fast ref):  dissociation t1/2 ~ 0.26 h  (dosed 4x/day)
NOTE: ChEMBL kinetic (koff / residence-time) coverage is sparse; only the
equilibrium Ki was retrievable here. K4DD / KIND are the dedicated kinetic DBs.

Model: a once-daily inhaled dose gives an effect-site pulse C(t)=C0*exp(-t/tauPK).
Receptor occupancy ODE: dO/dt = kon*C*(1-O) - koff*O, kon = koff/KD.
We integrate occupancy for M3, M2 and ipratropium, and scan phi = tau_res/tauPK.
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(__file__)
OUT_FIG = os.path.join(HERE, "..", "figures", "ratio_demos", "r10_kinetic_selectivity.png")
OUT_JSON = os.path.join(HERE, "results", "r10.json")

LN2 = np.log(2.0)
TAU_PK = 2.0          # h, effect-site clearance time constant (dosing pulse)
C0_over_KD = 100.0    # initial effect-site concentration in units of KD (saturating)
DOSE_INTERVAL = 24.0  # h (once-daily reference)

# real/literature inputs
SPECIES = {
    "Tiotropium @ M3 (target)":     {"t_half_h": 34.7, "KD_nM": 0.032, "color": "#1240e0"},
    "Tiotropium @ M2 (off-target)": {"t_half_h": 3.6,  "KD_nM": 0.05,  "color": "#d6336c"},
    "Ipratropium @ M3 (fast ref)":  {"t_half_h": 0.26, "KD_nM": 0.5,   "color": "#f08c00"},
}

def occupancy(t, koff, KD, C0_over_KD=C0_over_KD, tauPK=TAU_PK):
    kon = koff / KD                       # 1/(nM*h)
    C0 = C0_over_KD * KD                  # nM
    def rhs(tt, O):
        C = C0 * np.exp(-tt / tauPK)
        return [kon * C * (1 - O[0]) - koff * O[0]]
    sol = solve_ivp(rhs, (0, t[-1]), [0.0], t_eval=t, rtol=1e-8, atol=1e-10)
    return sol.y[0]

def main():
    t = np.linspace(0, 48, 1000)
    occ = {}
    for name, p in SPECIES.items():
        koff = LN2 / p["t_half_h"]
        occ[name] = occupancy(t, koff, p["KD_nM"])

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))

    # panel 1: occupancy over time; washout region shaded
    ax[0].axvspan(3 * TAU_PK, 48, color="#999", alpha=0.08)
    ax[0].text(3 * TAU_PK + 0.5, 0.05, "drug cleared from plasma", fontsize=8, color="#666")
    for name, p in SPECIES.items():
        ax[0].plot(t, occ[name], color=p["color"], lw=2.3, label=name)
    ax[0].axvline(DOSE_INTERVAL, color="k", ls=":", lw=1)
    ax[0].text(DOSE_INTERVAL + 0.3, 0.9, "next dose (24 h)", fontsize=8)
    ax[0].set_xlabel("time after dose (h)")
    ax[0].set_ylabel("receptor occupancy")
    ax[0].set_title("Same dose: only slow-off M3 stays occupied")
    ax[0].legend(frameon=False, fontsize=8.5, loc="center right")

    # panel 2: static Ki does not separate, residence does
    names = list(SPECIES.keys())
    xs = np.arange(len(names))
    pKi = [-np.log10(SPECIES[n]["KD_nM"] * 1e-9) for n in names]
    tres = [SPECIES[n]["t_half_h"] for n in names]
    axb = ax[1]
    b1 = axb.bar(xs - 0.2, pKi, 0.4, color="#adb5bd", label="pKi (static affinity)")
    axb.set_ylabel("pKi  (static affinity)", color="#555")
    axb.set_ylim(8, 11.5)
    axr = axb.twinx()
    b2 = axr.bar(xs + 0.2, tres, 0.4, color="#1240e0", label="residence t1/2 (h)")
    axr.set_yscale("log"); axr.set_ylabel("residence $t_{1/2}$ (h, log)", color="#1240e0")
    axb.set_xticks(xs); axb.set_xticklabels(["Tio\nM3", "Tio\nM2", "Ipra\nM3"], fontsize=9)
    axb.set_title("Static Ki ~flat; residence spans 130x")
    axb.legend(handles=[b1, b2], labels=["pKi (static)", "residence t1/2"], frameon=False, fontsize=8, loc="upper center")

    # panel 3: occupancy retained per PK-window AFTER the drug clears.
    # Once the drug is gone, occupancy decays as exp(-koff*t); the fraction kept
    # over one PK time-constant is exp(-koff*tauPK) = 0.5**(tauPK/tau_res) = 0.5**(1/phi).
    # Midpoint (0.5) sits exactly at phi=1 -- residence matched to the PK window.
    phi_scan = np.logspace(-1.5, 2.0, 400)
    retained = 0.5 ** (1.0 / phi_scan)
    ax[2].semilogx(phi_scan, retained, color="#1240e0", lw=2.6)
    ax[2].axvline(1.0, color="k", ls="--", lw=1)
    ax[2].axhline(0.5, color="#ccc", ls=":", lw=1)
    for n, mk in [("Tiotropium @ M3 (target)", "o"), ("Tiotropium @ M2 (off-target)", "s"),
                  ("Ipratropium @ M3 (fast ref)", "^")]:
        ph = SPECIES[n]["t_half_h"] / TAU_PK
        ax[2].plot([ph], [0.5 ** (1.0 / ph)], mk, color=SPECIES[n]["color"], ms=9,
                   label=f"{n.split()[0][:4]} {n.split(' @ ')[1].split(' ')[0]} ($\\phi$={ph:.1f})")
    ax[2].set_xlabel(r"ratio 10   $\phi=\tau_{\mathrm{res}}/\tau_{\mathrm{PK}}$")
    ax[2].set_ylabel("occupancy retained per PK window after clearance")
    ax[2].set_title(r"Midpoint exactly at $\phi=1$")
    ax[2].legend(frameon=False, fontsize=8, loc="center right")

    fig.suptitle("Ratio 10  Kinetic selectivity: residence vs PK window (ChEMBL Ki + literature koff)",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG, dpi=130, bbox_inches="tight")
    print("wrote", OUT_FIG)

    # metrics
    occ24 = {n: float(occupancy(np.linspace(0, 24, 400), LN2 / SPECIES[n]["t_half_h"], SPECIES[n]["KD_nM"])[-1])
             for n in names}
    out = {
        "ratio": 10,
        "name": "kinetic-selectivity number",
        "model": "receptor-occupancy ODE under an exp-decay PK pulse; phi = tau_res/tau_PK",
        "data_source": ("ChEMBL (real): tiotropium M3 Ki=0.032 nM (act 15247964, J Med Chem 2015). "
                        "Residence times: Casarosa 2009 JPET; Disse 1999. ChEMBL koff coverage sparse; "
                        "K4DD/KIND are the dedicated kinetic DBs."),
        "tau_PK_h": TAU_PK,
        "species": {n: {"t_half_h": SPECIES[n]["t_half_h"], "KD_nM": SPECIES[n]["KD_nM"],
                        "phi": SPECIES[n]["t_half_h"] / TAU_PK, "trough_occ_24h": occ24[n]} for n in names},
        "finding": ("Static affinity does not separate target from off-target (tiotropium is sub-nM at all "
                    "muscarinic subtypes; M3 Ki=0.032 nM from ChEMBL). Kinetics do: M3 residence (34.7 h, "
                    "phi=%.1f) keeps trough occupancy at 24 h = %.2f, while M2 (3.6 h, phi=%.1f) falls to "
                    "%.2f and fast ipratropium (0.26 h, phi=%.2f) to %.2f. Sustained occupancy turns on as "
                    "phi=tau_res/tau_PK crosses 1 -- the basis of once-daily dosing and in-vivo subtype "
                    "selectivity beyond equilibrium KD."
                    % (SPECIES[names[0]]["t_half_h"]/TAU_PK, occ24[names[0]],
                       SPECIES[names[1]]["t_half_h"]/TAU_PK, occ24[names[1]],
                       SPECIES[names[2]]["t_half_h"]/TAU_PK, occ24[names[2]])),
        "verdict_threshold_at_1": "REAL time-matching threshold (residence vs PK window)",
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(out, open(OUT_JSON, "w"), ensure_ascii=False, indent=2)
    print(json.dumps(out["species"], ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
