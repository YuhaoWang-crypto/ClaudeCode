"""
Central configuration for the EGCG + miR-30a-5p liposome MD analysis demo.

Everything here mirrors the technical scheme
("脂质体分子动力学模拟技术方案"):
  - lipid composition and per-leaflet molecule counts,
  - the four simulation groups A/B/C/D,
  - physical constants and analysis cut-offs used across all modules.

NOTE ON THE DEMO
----------------
A real production run is 4 groups x 200 ns x 3 replicates = 2.4 us of all-atom
MD, which requires GROMACS + CHARMM-GUI on GPUs over weeks. This container
cannot produce that. The purpose of THIS code is to validate the *analysis
pipeline*: synthetic trajectories carrying a known ground truth are generated
(see synth.py), and the same analysis functions you would run on real .xtc/.gro
output recover the intended contrasts. Swap `synth.make_trajectory()` for an
`MDAnalysis.Universe(top, traj)` loader and every downstream function is
unchanged.
"""

from __future__ import annotations

# ----------------------------------------------------------------------------
# Lipid composition (from scheme section 1.1), normalised to 100 mol%.
# per_leaflet counts sum to 256; both leaflets -> 512 lipids.
# ----------------------------------------------------------------------------
COMPOSITION = {
    # name:            (raw_ratio, mol_percent, per_leaflet, role)
    "DPPC":            (45, 43.7, 112, "bilayer backbone"),
    "Cholesterol":     (12, 11.7, 30,  "membrane order"),
    "CHEMS":           (18, 17.5, 45,  "pH-responsive"),
    "DDAB":            (6,  5.8,  15,  "cationic, miRNA adsorption"),
    "OleylAlcohol":    (13, 12.6, 32,  "fluidity / curvature"),
    "DSPE_PEG2000_NH2":(9,  8.7,  22,  "stealth + Tf conjugation site"),
}
LIPIDS_PER_LEAFLET = 256
LIPIDS_TOTAL = 512

# miR-30a-5p guide strand (scheme section 2)
MIRNA_SEQ = "UGUAAACAUCCUCGACUGGAAG"   # 22 nt
MIRNA_NT = len(MIRNA_SEQ)

# PEG physical parameters (scheme section 3.4)
PEG_N_MONOMERS = 45          # PEG2000 ~ 45 ethylene-oxide units
PEG_KUHN_A_NM = 0.35         # monomer length a (nm)
PEG_PER_LEAFLET = 22
PEG_FRACTION = PEG_PER_LEAFLET / LIPIDS_PER_LEAFLET   # x in D = sqrt(APL/x)

# ----------------------------------------------------------------------------
# Simulation groups (scheme section 2).
# ----------------------------------------------------------------------------
GROUPS = {
    "A": dict(label="A: pH7.4, no EGCG",        pH=7.4, egcg=False, ddab=30, chems_charge=-1),
    "B": dict(label="B: pH7.4, +EGCG (ref)",    pH=7.4, egcg=True,  ddab=30, chems_charge=-1),
    "C": dict(label="C: pH7.4, +EGCG, no DDAB", pH=7.4, egcg=True,  ddab=0,  chems_charge=-1),
    "D": dict(label="D: pH4.5, +EGCG (acidic)", pH=4.5, egcg=True,  ddab=30, chems_charge=0),
}
REPLICATES = 3                     # independent repeats per group (n=3)
PRODUCTION_NS = 200.0              # production length per replicate
FRAME_DT_NS = 0.5                 # analysis frame spacing
N_FRAMES = int(PRODUCTION_NS / FRAME_DT_NS)       # 400 frames
EQUIL_DISCARD_FRAMES = 100         # discard first 50 ns (section 4.3)

# ----------------------------------------------------------------------------
# Analysis cut-offs (taken verbatim from the scheme).
# ----------------------------------------------------------------------------
HBOND_DIST_NM = 0.35               # donor-acceptor heavy-atom distance
HBOND_ANGLE_DEV_DEG = 30.0         # deviation of D-H...A from 180 deg
CONTACT_RNA_LIPID_NM = 0.45        # RNA-lipid heavy-atom contact
IONPAIR_NM = 0.45                  # DDAB N+ ... phosphate/carboxyl O
SASA_PROBE_NM = 0.14               # water probe radius

# ----------------------------------------------------------------------------
# Plot palette (dataviz skill, validated categorical slots, fixed order).
# A=blue, B=orange, C=aqua, D=yellow.
# ----------------------------------------------------------------------------
GROUP_COLOR = {"A": "#257de0", "B": "#f47230", "C": "#00b894", "D": "#f2a600"}
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#d9d9d9"
