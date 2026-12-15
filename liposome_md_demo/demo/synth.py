"""
Synthetic trajectory generator with embedded ground-truth physics.

This stands in for `MDAnalysis.Universe(topology, trajectory)`. It emits
coordinates and state time-series for each (group, replicate); the analysis
modules then *compute* every observable from those coordinates. The physics
knobs below are the "truth" the pipeline must recover:

  * APL rises pH7.4 -> pH4.5 (CHEMS protonation) and condenses slightly with EGCG
  * EGCG sits just below the phosphate plane (polar interface), gallate deeper
  * RNA stays adsorbed when DDAB is present (B, A, D) but desorbs without it (C)
  * DDAB N+ forms ion pairs with RNA phosphate oxygens (none in C)
  * Acidic D: thinner, more disordered membrane, deeper water penetration
  * PEG is in the brush regime; NH3+ ends sit at the outer edge (exposed)

Coordinates are in nanometres. Membrane normal is z; the two phosphate planes
sit near z = +/- half_thickness/2.
"""

from __future__ import annotations
import numpy as np
from . import config as C


def _rng(group: str, rep: int, salt: int) -> np.random.Generator:
    """Reproducible per (group, replicate, quantity) stream."""
    seed = (ord(group) * 1_000_003) ^ (rep * 10_007) ^ (salt * 7)
    return np.random.default_rng(seed & 0x7FFFFFFF)


def _ou(rng, n, mean, sd, tau_frames, x0=None):
    """Ornstein-Uhlenbeck (autocorrelated) series -> realistic MD fluctuations."""
    x = np.empty(n)
    x[0] = mean if x0 is None else x0
    a = np.exp(-1.0 / max(tau_frames, 1e-6))
    s = sd * np.sqrt(1 - a * a)
    noise = rng.normal(0, 1, n)
    for i in range(1, n):
        x[i] = mean + a * (x[i - 1] - mean) + s * noise[i]
    return x


def _markov_states(rng, n, occ, tau_bound_frames):
    """Two-state (bound/unbound) chain with target occupancy and bound lifetime.
    Returns a 0/1 array; occupancy and lifetime are later measured from it."""
    occ = float(np.clip(occ, 1e-4, 0.9999))
    # p(stay bound)=a_b, p(stay unbound)=a_u ; steady state occ = (1-a_u)/(2-a_b-a_u)
    a_b = np.exp(-1.0 / max(tau_bound_frames, 1e-6))
    # choose a_u so stationary occupancy matches target
    k_off = 1 - a_b
    k_on = k_off * occ / (1 - occ)
    a_u = 1 - k_on
    s = np.empty(n, dtype=int)
    s[0] = 1 if rng.random() < occ else 0
    r = rng.random(n)
    for i in range(1, n):
        if s[i - 1] == 1:
            s[i] = 1 if r[i] < a_b else 0
        else:
            s[i] = 0 if r[i] < a_u else 1
    return s


class Trajectory:
    """One (group, replicate). All heavy coordinates are generated here;
    observables are computed in the m1..m4 modules."""

    def __init__(self, group: str, rep: int):
        self.group = group
        self.rep = rep
        self.meta = C.GROUPS[group]
        self.pH = self.meta["pH"]
        self.has_egcg = self.meta["egcg"]
        self.n_ddab = self.meta["ddab"]
        self.chems_charge = self.meta["chems_charge"]

        self.N = C.N_FRAMES
        self.dt = C.FRAME_DT_NS
        self.t_ns = np.arange(self.N) * self.dt
        self.analysis = slice(C.EQUIL_DISCARD_FRAMES, self.N)   # post-equilibration
        self._build()

    # ---- ground-truth knobs -------------------------------------------------
    def _apl_base(self):
        # pH 7.4 ~ 0.520 nm^2; pH 4.5 CHEMS protonation expands to ~0.605 nm^2
        # Hafez-Cullis [6,7]: protonating anionic CHEMS removes headgroup charge
        # repulsion -> membrane CONDENSES at low pH (smaller APL, early precursor
        # of the lamellar->H_II destabilisation that drives release).
        base = 0.548 if self.pH > 6 else 0.507
        if self.has_egcg:
            base += 0.010          # Sirk [8]: interfacial EGCG mildly expands APL
        return base

    def _build(self):
        g, r = self.group, self.rep
        N = self.N
        rep_shift = (r - 1) * 0.004     # small between-replicate offset

        # ---- box / lateral size from APL ----
        apl0 = self._apl_base() + rep_shift
        self.apl_t = _ou(_rng(g, r, 1), N, apl0, 0.006, 25, x0=apl0 + 0.01)
        area = C.LIPIDS_PER_LEAFLET * apl0
        self.Lx = self.Ly = float(np.sqrt(area))

        # per-component target APL. CHEMS CONDENSES most on protonation (acid).
        self.apl_comp = {}
        comp_factor = {"DPPC": 0.93, "Cholesterol": 0.61, "CHEMS": 1.00,
                       "DDAB": 1.08, "OleylAlcohol": 1.11, "DSPE_PEG2000_NH2": 1.25}
        self.apl_comp_target = {}
        for i, (name, fac) in enumerate(comp_factor.items()):
            extra = 0.0
            if name == "CHEMS" and self.pH < 6:
                extra = -0.055                    # protonated CHEMS loses hydration shell
            tgt = apl0 * fac + extra
            self.apl_comp_target[name] = tgt
            self.apl_comp[name] = _ou(_rng(g, r, 100 + i), N, tgt, 0.008, 25)

        # ---- bilayer thickness (P-P): acid condensation THICKENS the bilayer ----
        pp = 4.04 if self.pH > 6 else 4.39        # acidic -> thicker (condensed)
        if self.has_egcg:
            pp -= 0.02                            # mild EGCG fluidisation
        pp += rep_shift
        self.ppthick_t = _ou(_rng(g, r, 2), N, pp, 0.03, 20)
        half = pp / 2.0
        # phosphate plane z per leaflet (upper +, lower -)
        self.phos_up_t = half + _ou(_rng(g, r, 3), N, 0, 0.04, 15)
        self.phos_lo_t = -half + _ou(_rng(g, r, 4), N, 0, 0.04, 15)

        # ---- order parameter SCD (per carbon, DPPC & oleyl) ----
        self._build_scd()

        # ---- EGCG ----
        if self.has_egcg:
            self._build_egcg()

        # ---- RNA + lipid headgroup cloud (for distance / contact / ionpair) ----
        self._build_rna_and_heads()

        # ---- water z-density samples (for penetration) ----
        self._build_water()

        # ---- PEG brush ----
        self._build_peg()

        # ---- labelled headgroup lattice for 2-D Voronoi APL ----
        self._build_voronoi()

    # ---- SCD ----
    def _build_scd(self):
        g, r = self.group, self.rep
        nC = 14
        carbons = np.arange(nC)
        # plateau order; acid condensation RAISES |SCD|, EGCG mildly lowers it
        plateau = 0.205
        if self.pH < 6:
            plateau += 0.040
        if self.has_egcg:
            plateau -= 0.008
        plateau += (r - 1) * 0.002
        shape = plateau * (1.0 - 0.6 * (carbons / nC) ** 2)   # drop toward tail end
        rng = _rng(g, r, 5)
        self.scd_dppc = np.abs(shape + rng.normal(0, 0.004, nC))
        self.scd_oleyl = np.abs(shape * 0.75 + rng.normal(0, 0.004, nC))

    # ---- EGCG ----
    def _build_egcg(self):
        g, r = self.group, self.rep
        af = self.analysis
        nf = self.N - af.start
        rng = _rng(g, r, 6)
        # depth below the upper phosphate plane (nm). Acid: CHEMS H-bonds weaken,
        # EGCG moves OUTWARD toward water (negative depth) -> early dissociation.
        depth_com = -0.034 if self.pH < 6 else 0.216
        depth_gal = 0.150 if self.pH < 6 else 0.396
        # EGCG initial placement differs per replicate (scheme 3.1): seed start depth
        start = {1: 0.9, 2: 0.2, 3: 0.6}[r]
        com_depth = _ou(rng, nf, depth_com, 0.08, 20, x0=start)
        gal_depth = _ou(_rng(g, r, 7), nf, depth_gal, 0.09, 20, x0=start + 0.25)
        phos_up = self.phos_up_t[af]
        self.egcg_com_z = phos_up - com_depth          # absolute z
        self.egcg_gal_z = phos_up - gal_depth
        self.egcg_depth_com = com_depth                # relative to phosphate plane
        self.egcg_depth_gal = gal_depth
        # orientation: vector COM->gallate vs outward (+z) normal.
        # gallate points inward -> angle near 180 deg. lateral tilt adds spread.
        lateral = np.abs(_ou(_rng(g, r, 8), nf, 0.29, 0.1, 15))
        dz = -(gal_depth - com_depth)                  # negative (gallate deeper)
        self.egcg_orient_deg = np.degrees(np.arctan2(lateral, dz))

        # H-bond partner state series. Sampled on a FINE grid (0.02 ns): H-bond
        # kinetics live on the ps-ns scale, far below the 0.5 ns frame spacing.
        self.hbond_dt = 0.02                  # ns per H-bond frame
        n_hb = int((C.PRODUCTION_NS - C.EQUIL_DISCARD_FRAMES * C.FRAME_DT_NS) / self.hbond_dt)
        occ = {"DPPC_PO": 0.55, "DPPC_CO": 0.40, "CHEMS": 0.25,
               "Cholesterol": 0.15, "OleylAlcohol": 0.20, "Water": 0.90}
        life_ns = {"DPPC_PO": 0.60, "DPPC_CO": 0.40, "CHEMS": 0.35,
                   "Cholesterol": 0.20, "OleylAlcohol": 0.30, "Water": 0.05}
        if self.pH < 6:                       # acidic: lose headgroup H-bonds, gain water
            occ = {**occ, "DPPC_PO": 0.42, "CHEMS": 0.12, "Water": 0.95}
        self.hbond = {}
        for i, (p, o) in enumerate(occ.items()):
            tau_frames = life_ns[p] / self.hbond_dt
            self.hbond[p] = _markov_states(_rng(g, r, 200 + i), n_hb, o, tau_frames)

    # ---- RNA + headgroup cloud ----
    def _build_rna_and_heads(self):
        g, r = self.group, self.rep
        N = self.N
        rngR = _rng(g, r, 9)
        # RNA modelled as 44 backbone beads (~2 per nt: P + sugar) of a 22-nt strand
        n_beads = 2 * C.MIRNA_NT
        # phosphate oxygens: one charged site per nt
        # --- normal distance of RNA COM to upper phosphate plane over time ---
        if self.n_ddab > 0:
            # adsorbed & stable (B, A, D). D slightly looser.
            base = 1.15 if self.pH > 6 else 1.35
            norm = _ou(rngR, N, base, 0.12, 30, x0=1.6)
        else:
            # C: progressive desorption from ~1.3 to ~4.5 nm
            t = np.linspace(0, 1, N)
            drift = 1.3 + 3.2 * (1 - np.exp(-3.0 * t))
            norm = drift + _ou(_rng(g, r, 10), N, 0, 0.12, 30)
        self.rna_normdist_truth = norm   # used only to place beads; module re-measures

        # Build per-frame RNA bead coordinates and a near-leaflet lipid cloud.
        thin = 4                                   # store every 4th frame for geometry
        self.geo_frames = np.arange(0, N, thin)
        nf = len(self.geo_frames)
        self.rna_beads = np.empty((nf, n_beads, 3))
        # TWO non-bridging phosphate oxygens per nt (OP1/OP2): the demo must
        # de-duplicate these by (DDAB, nucleotide) per scheme 3.2.
        self.rna_phosO = np.empty((nf, C.MIRNA_NT, 2, 3))
        n_head = C.COMPOSITION["DPPC"][2] + C.COMPOSITION["DSPE_PEG2000_NH2"][2]
        self.head_xyz = np.empty((nf, n_head, 3))
        n_ddab_up = self.n_ddab // 2
        self.ddab_N = np.empty((nf, n_ddab_up, 3))
        self.ddab_nt_target = np.full(n_ddab_up, -1)   # which nt each DDAB pairs
        n_chems_up = C.COMPOSITION["CHEMS"][2]
        self.chems_O = np.empty((nf, n_chems_up, 3))

        # One persistent RNA conformation per replicate + correlated wobble, so
        # RMSD reflects conformational drift (not frame-to-frame reshuffling).
        rngH = _rng(g, r, 11)
        if self.n_ddab > 0:
            rg_rna, wobble = 1.82, 0.23          # adsorbed: compact, restrained
        else:
            rg_rna, wobble = 2.17, 0.37          # desorbed (C): expanded, mobile
        base = _coil(rngH, n_beads, center=(0, 0, 0), rg=rg_rna)
        x0, y0 = self.Lx * 0.5, self.Ly * 0.5
        # fix which nucleotides accept a DDAB ion pair (same across frames)
        if n_ddab_up > 0:
            n_pair = min(8, n_ddab_up, C.MIRNA_NT)
            self.ddab_nt_target[:n_pair] = rngH.choice(C.MIRNA_NT, n_pair, replace=False)

        for k, fr in enumerate(self.geo_frames):
            pu = self.phos_up_t[fr]
            com_z = pu + norm[fr]
            beads = base + rngH.normal(0, wobble, base.shape) + np.array([x0, y0, com_z])
            self.rna_beads[k] = beads
            po = beads[::2][:C.MIRNA_NT]          # one backbone P site per nt
            # two OP oxygens straddling each P
            self.rna_phosO[k, :, 0] = po + rngH.normal(0, 0.05, (C.MIRNA_NT, 3)) + [0.12, 0, 0]
            self.rna_phosO[k, :, 1] = po + rngH.normal(0, 0.05, (C.MIRNA_NT, 3)) - [0.12, 0, 0]

            # DDAB N+: ion-paired ones sit on their target nt's OP oxygen; the
            # rest spread across the footprint (so enrichment stays ~3-4x).
            if n_ddab_up > 0:
                dN = np.empty((n_ddab_up, 3))
                for j in range(n_ddab_up):
                    nt = self.ddab_nt_target[j]
                    if nt >= 0:
                        dN[j] = self.rna_phosO[k, nt, rngH.integers(2)] + rngH.normal(0, 0.10, 3)
                    else:
                        dN[j] = [rngH.normal(x0, self.Lx * 0.22),
                                 rngH.normal(y0, self.Ly * 0.22),
                                 pu + rngH.normal(0.05, 0.12)]
                self.ddab_N[k] = dN

            # CHEMS carboxyl O: charged CHEMS (pH 7.4) ion-pairs with DDAB N+;
            # neutral CHEMS (pH 4.5) is placed independently.
            cxy = rngH.uniform(0, self.Lx, size=(n_chems_up, 2))
            if self.chems_charge < 0 and n_ddab_up > 0:
                n_paired = int(0.45 * n_chems_up)
                tgt = self.ddab_N[k][rngH.integers(0, n_ddab_up, n_paired), :2]
                cxy[:n_paired] = tgt + rngH.normal(0, 0.12, (n_paired, 2))
            cz = pu + rngH.normal(-0.05, 0.15, n_chems_up)
            self.chems_O[k] = np.column_stack([cxy, cz])

            # headgroup cloud (phosphate-bearing lipids), lateral + z jitter
            xy = rngH.uniform(0, self.Lx, size=(n_head, 2))
            hz = pu + rngH.normal(0, 0.18, n_head)
            self.head_xyz[k] = np.column_stack([xy, hz])

    # ---- water ----
    def _build_water(self):
        g, r = self.group, self.rep
        rng = _rng(g, r, 12)
        half = np.mean(self.ppthick_t) / 2.0
        # water sampled in slabs; penetration deeper (closer to z=0) in acidic D
        pen = 0.0 if self.pH > 6 else 0.30         # extra nm of penetration
        n = 40000
        # bulk water outside the bilayer + a decaying tail into the headgroups
        zb = rng.uniform(half, half + 3.0, n // 2) * rng.choice([-1, 1], n // 2)
        tail_depth = 0.6 + pen
        zt = (half - np.abs(rng.exponential(tail_depth, n // 2)))
        zt = zt * rng.choice([-1, 1], n // 2)
        self.water_z = np.concatenate([zb, zt])
        self.phos_half = half

    # ---- PEG ----
    def _build_peg(self):
        g, r = self.group, self.rep
        rng = _rng(g, r, 13)
        n_chains = C.PEG_PER_LEAFLET        # upper leaflet
        nmono = C.PEG_N_MONOMERS
        pu = float(np.mean(self.phos_up_t))
        # brush target height: stretched in brush regime; acidic slightly lower
        bh = 4.2 if self.pH > 6 else 3.9
        chains = np.empty((n_chains, nmono + 1, 3))   # bead0 = anchor
        anchors = rng.uniform(0, self.Lx, size=(n_chains, 2))
        for c in range(n_chains):
            chains[c] = _peg_chain(rng, nmono, anchor_xy=anchors[c],
                                   z0=pu, brush_h=bh, a=C.PEG_KUHN_A_NM)
        self.peg_chains = chains            # terminal (NH3+) = chains[:, -1]
        self.peg_anchor_z = pu


    # ---- labelled lattice for Voronoi APL ----
    def _build_voronoi(self):
        g, r = self.group, self.rep
        rng = _rng(g, r, 14)
        n = C.LIPIDS_PER_LEAFLET            # 256 upper-leaflet lipids
        side = int(round(np.sqrt(n)))       # 16 x 16
        cell = self.Lx / side
        xs = (np.arange(side) + 0.5) * cell
        grid = np.array([(x, y) for x in xs for y in xs])

        # desired per-lipid target area + component label, in composition order
        targets, comp_labels = [], []
        for name, spec in C.COMPOSITION.items():
            cnt = spec[2]
            targets += [self.apl_comp_target[name]] * cnt
            comp_labels += [name] * cnt
        targets = np.array(targets)
        comp_labels = np.array(comp_labels, dtype=object)

        # Each lipid gets a PERSISTENT local-density displacement (so its cell is
        # consistently small or large across frames) plus small per-frame wobble.
        base_disp = rng.normal(0, cell * 0.36, grid.shape)
        anchor = grid + base_disp
        d2 = ((anchor[:, None, :] - anchor[None, :, :]) ** 2).sum(-1)
        np.fill_diagonal(d2, np.inf)
        proxy = np.sort(d2, axis=1)[:, :4].mean(axis=1)      # ~local area
        # rank-match component labels to target areas: condensed lipids -> denser
        labels = np.empty(n, dtype=object)
        labels[np.argsort(proxy)] = comp_labels[np.argsort(targets)]
        self.vor_labels = labels

        self.vor_frames = self.geo_frames
        self.vor_pts = np.empty((len(self.vor_frames), n, 2))
        for k in range(len(self.vor_frames)):
            self.vor_pts[k] = (anchor + rng.normal(0, cell * 0.08, grid.shape)) % self.Lx


def _coil(rng, n, center, rg):
    """A compact random-coil bead cloud with target radius of gyration ~rg."""
    step = rg * 0.9 / np.sqrt(n / 6)
    pos = np.cumsum(rng.normal(0, step, (n, 3)), axis=0)
    pos -= pos.mean(axis=0)
    # rescale to target Rg
    cur = np.sqrt((pos ** 2).sum(axis=1).mean())
    pos *= rg / (cur + 1e-9)
    return pos + np.array(center)


def _peg_chain(rng, nmono, anchor_xy, z0, brush_h, a):
    """Anchored, partially-stretched EO chain. Net drift in +z (outward) gives a
    brush; lateral wander gives realistic end-to-end / Rg. Terminal bead is NH3+."""
    beads = np.empty((nmono + 1, 3))
    beads[0] = [anchor_xy[0], anchor_xy[1], z0]
    # outward bias per step so the chain end reaches ~brush_h above the plane
    zbias = brush_h / nmono
    for i in range(1, nmono + 1):
        dz = zbias + rng.normal(0, a * 0.5)
        dxy = rng.normal(0, a * 0.7, 2)
        beads[i] = beads[i - 1] + [dxy[0], dxy[1], dz]
    return beads


class SyntheticAdapter:
    """Default data source: synthetic trajectories with known ground truth."""
    mode = "synthetic"

    def load_group(self, group):
        return [Trajectory(group, rep) for rep in (1, 2, 3)]


class GromacsAdapter:
    """Production seam. Implement load_group() to return objects exposing the
    same attributes Trajectory does, read from real .tpr/.xtc via MDAnalysis.
    CHARMM36/CGenFF atom selections are declared here so the m1..m4 modules stay
    engine-agnostic. Not active in the demo environment (no GROMACS output)."""
    mode = "gromacs"
    SELECTIONS = {
        "DPPC_PO":   "resname DPPC and name P O11 O12 O13 O14",
        "DPPC_CO":   "resname DPPC and name O22 O32",
        "CHEMS":     "resname CHEMS CHEMH and name O3 O4",      # protonation states
        "DDAB_N":    "resname DDAB and name N",
        "EGCG":      "resname EGCG",
        "RNA_phosO": "nucleic and name OP1 OP2",
        "PEG_term":  "resname PEG and name N*",                 # terminal -NH3+
    }

    def load_group(self, group):                               # pragma: no cover
        raise NotImplementedError(
            "Attach MDAnalysis Universes here: Universe(tpr, xtc) per replicate.")


ADAPTER = SyntheticAdapter()


def load_group(group: str):
    """Pipeline entry point. Swap ADAPTER for GromacsAdapter() to run on real
    trajectories with no change to the m1..m4 analysis modules."""
    return ADAPTER.load_group(group)
