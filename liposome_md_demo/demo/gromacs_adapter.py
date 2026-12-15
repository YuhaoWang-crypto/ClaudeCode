"""Real GROMACS trajectory adapter (MDAnalysis-backed).

This is the production seam promised in synth.GromacsAdapter, implemented for a
lipid bilayer. It reads actual .gro/.xtc, assigns leaflets, and yields per-frame
headgroup / atom coordinates in nm + the box. The point of the PoC: the shared
analysis operators the m1..m4 modules are built on -- demo.voronoi and
demo.geometry -- then run on this real data with ZERO changes to that code.

The full m1..m4 pipeline additionally needs the liposome's own species
(EGCG / DDAB / CHEMS / miR-30a-5p); a public membrane does not contain them, so
the PoC exercises the system-agnostic operators (Voronoi APL, density profile,
Shrake-Rupley SASA, min-distance) that every module is built from.
"""

from __future__ import annotations
import numpy as np
import MDAnalysis as mda

# element -> VDW radius (nm), matching demo.geometry.VDW conventions
_RADIUS = {"C": 0.170, "O": 0.152, "N": 0.155, "P": 0.180, "H": 0.120, "S": 0.180}


def _elem(name):
    n = name.strip()
    return n[0] if n and n[0].isalpha() else "C"


class GromacsBilayerAdapter:
    mode = "gromacs"

    def __init__(self, topology, trajectory, phosphate_sel="name P",
                 tail_sel="name C2* C3*"):
        self.u = mda.Universe(topology, trajectory)
        self.P = self.u.select_atoms(phosphate_sel)
        self.tails = self.u.select_atoms(tail_sel)
        self.u.trajectory[0]
        zc = self.P.positions[:, 2].mean()
        self.upper = self.P.positions[:, 2] > zc        # fixed leaflet assignment
        self.radii_all = np.array([_RADIUS.get(_elem(n), 0.17)
                                   for n in self.u.atoms.names])

    @property
    def n_frames(self):
        return len(self.u.trajectory)

    def frames(self):
        """Yield per-frame coordinates in nm (GROMACS stores Angstrom)."""
        for ts in self.u.trajectory:
            yield dict(
                frame=ts.frame,
                box=ts.dimensions[:3] / 10.0,
                P_up=self.P.positions[self.upper] / 10.0,
                P_lo=self.P.positions[~self.upper] / 10.0,
                P_all=self.P.positions / 10.0,
                tails=self.tails.positions / 10.0,
                all_pos=self.u.atoms.positions / 10.0,
            )
