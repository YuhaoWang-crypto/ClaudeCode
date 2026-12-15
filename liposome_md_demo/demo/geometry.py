"""Shared geometric analysis helpers. These are force-field/engine agnostic and
operate on plain (N,3) coordinate arrays in nanometres."""

from __future__ import annotations
import numpy as np


def density_profile(z_samples, zmin, zmax, nbins=120):
    """1-D number-density histogram along the membrane normal (per nm)."""
    hist, edges = np.histogram(z_samples, bins=nbins, range=(zmin, zmax))
    centers = 0.5 * (edges[:-1] + edges[1:])
    width = edges[1] - edges[0]
    dens = hist / (width * max(len(z_samples), 1))   # normalised
    return centers, dens


def min_distance(a, b):
    """Minimum pairwise distance between point sets a:(n,3) and b:(m,3)."""
    d2 = ((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)
    return np.sqrt(d2.min())


def count_pairs_within(a, b, cutoff):
    """Number of (i in a, j in b) pairs within cutoff."""
    d2 = ((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)
    return int((d2 <= cutoff * cutoff).sum())


def radius_of_gyration(coords):
    c = coords - coords.mean(axis=0)
    return float(np.sqrt((c ** 2).sum(axis=1).mean()))


def rmsd_to_ref(coords, ref):
    """RMSD after removing translation (no rotation fit: beads are pre-aligned)."""
    a = coords - coords.mean(axis=0)
    b = ref - ref.mean(axis=0)
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


# Fibonacci sphere points for Shrake-Rupley SASA
def _sphere_points(n=192):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.sin(phi) * np.cos(theta),
                            np.sin(phi) * np.sin(theta),
                            np.cos(phi)])


_SP = _sphere_points(192)

# united-atom-ish VDW radii (nm)
VDW = {"C": 0.170, "O": 0.152, "N": 0.155, "P": 0.180, "H": 0.120}


def sasa_atom(center, center_r, neighbors, neighbor_r, probe=0.14):
    """Solvent-accessible surface area (nm^2) of one atom via Shrake-Rupley.
    `neighbors` are nearby atom coords, `neighbor_r` their radii."""
    R = center_r + probe
    pts = center + _SP * R
    if len(neighbors) == 0:
        return 4 * np.pi * R * R
    nr = (np.asarray(neighbor_r) + probe) ** 2
    d2 = ((pts[:, None, :] - neighbors[None, :, :]) ** 2).sum(-1)   # (npts, nnb)
    buried = (d2 <= nr[None, :]).any(axis=1)
    frac = 1.0 - buried.mean()
    return 4 * np.pi * R * R * frac
