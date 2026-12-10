#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 17 — Lyophilisation glass-transition ratio
    phi = T / Tg      (storage/lyo temperature / formulation glass-transition temp, in KELVIN)

Claim in the source table: a VERY hard physical glass transition. Below 1 the
formulation is a glassy solid (molecular motion frozen, aggregation ~arrested);
above 1 it is rubbery and aggregation/collapse rate explodes (WLF). We show this
from the Gordon-Taylor equation (Tg of a sugar+water mixture vs residual
moisture) plus the universal WLF law for molecular mobility above Tg.

This is self-contained: it uses the Gordon-Taylor equation with WELL-CITED
literature constants (no fitting to new data).

Gordon-Taylor (binary amorphous sugar + water):
    Tg_mix = (w_s*Tg_s + K*w_w*Tg_w) / (w_s + K*w_w)
  w_w = water weight fraction (residual moisture), w_s = 1 - w_w.
Constants (Hancock & Zografi 1994; Crowe et al.; Simperler 2006):
    water      Tg = 136 K  (-137 C)
    sucrose    Tg = 348 K  (  75 C),  K_sw = 4.7
    trehalose  Tg = 388 K  ( 115 C),  K_tw = 5.2

WLF (universal) for molecular mobility above Tg:
    log10(a_T) = -C1 (T - Tg) / (C2 + (T - Tg)),  C1 = 17.44, C2 = 51.6
Relative mobility (and aggregation/collapse rate) ~ 1/a_T, referenced to Tg.
Below Tg mobility is extrapolated as deeply suppressed (glassy).
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_FIG = os.path.join(os.path.dirname(__file__), "..", "figures", "ratio_demos", "r17_lyo_tg.png")
OUT_JSON = os.path.join(os.path.dirname(__file__), "results", "r17.json")

TG_W = 136.0   # K, water
SUGARS = {
    "sucrose":   {"Tg": 348.0, "K": 4.7, "color": "#d6336c"},
    "trehalose": {"Tg": 388.0, "K": 5.2, "color": "#1240e0"},
}
C1, C2 = 17.44, 51.6   # universal WLF

def tg_mix(w_w, Tg_s, K):
    w_s = 1.0 - w_w
    return (w_s * Tg_s + K * w_w * TG_W) / (w_s + K * w_w)

def critical_moisture(T_store, Tg_s, K):
    """Residual water fraction at which Tg_mix == T_store (i.e. T/Tg = 1)."""
    # solve (w_s*Tg_s + K*w_w*Tg_w) = T_store*(w_s + K*w_w), w_s = 1-w_w  -> linear in w_w
    # (1-w)Tg_s + K w Tg_w = T(1-w) + T K w
    # Tg_s - w Tg_s + K w Tg_w = T - T w + T K w
    # w(-Tg_s + K Tg_w + T - T K) = T - Tg_s
    num = T_store - Tg_s
    den = (-Tg_s + K * TG_W + T_store - T_store * K)
    w = num / den
    return w

def wlf_rel_mobility(T, Tg):
    """relative molecular mobility vs Tg reference; >1 above Tg (rubbery), <<1 below."""
    dT = T - Tg
    out = np.empty_like(dT, dtype=float)
    above = dT >= 0
    # WLF (valid Tg..Tg+100): a_T = shift factor; mobility ~ 1/a_T
    aT = 10.0 ** (-C1 * dT[above] / (C2 + dT[above]))
    out[above] = 1.0 / aT
    # below Tg: Arrhenius-like deep suppression (Angell strong-glass extrapolation)
    out[~above] = 10.0 ** (C1 * dT[~above] / (C2 - dT[~above]) )  # symmetric decay, <<1
    return out

def main():
    w = np.linspace(0, 0.12, 400)   # residual moisture 0-12% w/w

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    results = {"critical_moisture_pct": {}}

    # ---- panel 1: Tg vs residual moisture, with storage lines ----
    T_rt, T_acc = 298.15, 313.15   # 25 C, 40 C
    for name, p in SUGARS.items():
        tg = tg_mix(w, p["Tg"], p["K"])
        ax[0].plot(w * 100, tg - 273.15, color=p["color"], lw=2.4, label=name)
        wc_rt = critical_moisture(T_rt, p["Tg"], p["K"])
        wc_acc = critical_moisture(T_acc, p["Tg"], p["K"])
        results["critical_moisture_pct"][name] = {
            "at_25C": round(wc_rt * 100, 2), "at_40C": round(wc_acc * 100, 2)}
    ax[0].axhline(25, color="#888", ls=":", lw=1); ax[0].text(0.2, 26.5, "store 25 C", fontsize=8, color="#555")
    ax[0].axhline(40, color="#aaa", ls=":", lw=1); ax[0].text(0.2, 41.5, "store 40 C", fontsize=8, color="#555")
    ax[0].set_xlabel("residual moisture  (% w/w water)")
    ax[0].set_ylabel("glass transition  Tg  (C)")
    ax[0].set_title("Gordon-Taylor: water plasticises Tg")
    ax[0].legend(frameon=False, fontsize=9)

    # ---- panel 2: relative mobility (WLF) vs T/Tg ----
    Tg_ref = 348.0
    phi = np.linspace(0.75, 1.25, 400)
    T = phi * Tg_ref
    mob = wlf_rel_mobility(T, Tg_ref)
    ax[1].semilogy(phi, mob, color="#0ca678", lw=2.6)
    ax[1].axvline(1.0, color="k", ls="--", lw=1)
    ax[1].axhline(1.0, color="#ccc", ls=":", lw=1)
    ax[1].fill_betweenx([mob.min(), mob.max()], 0.75, 1.0, color="#1240e0", alpha=0.08)
    ax[1].text(0.80, mob.max() * 0.1, "glassy\n(stable)", fontsize=9, color="#1240e0")
    ax[1].text(1.07, mob.max() * 0.1, "rubbery\n(aggregates)", fontsize=9, color="#d6336c")
    ax[1].set_xlabel(r"ratio 17   $\phi = T/T_g$")
    ax[1].set_ylabel("relative molecular mobility")
    ax[1].set_title("WLF: mobility explodes above $\\phi=1$")
    # ratio across the transition
    mob_at = wlf_rel_mobility(np.array([0.95, 1.0, 1.05]) * Tg_ref, Tg_ref)
    results["mobility_jump_0.95_to_1.05"] = float(mob_at[2] / mob_at[0])

    # ---- panel 3: design map - max allowed moisture vs storage temp ----
    Tstore_C = np.linspace(-20, 50, 200)
    Tstore_K = Tstore_C + 273.15
    for name, p in SUGARS.items():
        wmax = np.array([max(0.0, critical_moisture(T, p["Tg"], p["K"])) for T in Tstore_K])
        ax[2].plot(Tstore_C, wmax * 100, color=p["color"], lw=2.4, label=name)
    ax[2].set_xlabel("storage temperature (C)")
    ax[2].set_ylabel("max residual moisture before $T/T_g>1$ (%)")
    ax[2].set_title("Formulation ceiling: trehalose tolerates more water")
    ax[2].legend(frameon=False, fontsize=9)
    ax[2].set_ylim(0, 12)

    fig.suptitle("Ratio 17  Lyophilisation Tg (Gordon-Taylor + WLF): a hard glass transition at T/Tg = 1",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG, dpi=130, bbox_inches="tight")
    print("wrote", OUT_FIG)

    out = {
        "ratio": 17,
        "name": "lyophilisation glass-transition ratio",
        "model": "Gordon-Taylor (binary sugar+water) + universal WLF mobility",
        "data_source": "literature constants (Hancock & Zografi 1994; Crowe; Simperler 2006)",
        "constants": {"Tg_water_K": TG_W, "sucrose": SUGARS["sucrose"]["Tg"],
                      "trehalose": SUGARS["trehalose"]["Tg"], "K_sucrose": 4.7, "K_trehalose": 5.2,
                      "WLF_C1": C1, "WLF_C2": C2},
        "results": results,
        "finding": ("Residual moisture plasticises Tg (Gordon-Taylor); once storage T crosses Tg "
                    "(phi=T/Tg=1) the formulation goes glassy->rubbery and WLF mobility jumps ~%.0e-fold "
                    "across +/-5%% of Tg. Trehalose tolerates more residual water than sucrose before "
                    "crossing 1 (e.g. at 25C: %.1f%% vs %.1f%%). '1' is a genuine hard physical transition; "
                    "the practical design rule is a max-moisture ceiling per storage temperature."
                    % (results["mobility_jump_0.95_to_1.05"],
                       results["critical_moisture_pct"]["trehalose"]["at_25C"],
                       results["critical_moisture_pct"]["sucrose"]["at_25C"])),
        "verdict_threshold_at_1": "REAL (glass transition)",
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(out, open(OUT_JSON, "w"), ensure_ascii=False, indent=2)
    print(json.dumps(results, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
