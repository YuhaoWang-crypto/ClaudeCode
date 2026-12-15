"""Periodic 2-D Voronoi area-per-lipid.

Dividing the box area by a lipid count hides real local packing changes in a
multi-component membrane. This computes a genuine per-lipid area: each headgroup
xy is tessellated under periodic boundary conditions (3x3 image tiling) and the
central cell's polygon area is evaluated with the shoelace formula. The mean of
all cells equals Lx*Ly/N by construction, which doubles as an algorithm
self-check; per-component means reveal which lipid condenses or expands.
"""

from __future__ import annotations
import numpy as np
from scipy.spatial import Voronoi


def _shoelace(poly):
    x, y = poly[:, 0], poly[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))


def periodic_cell_areas(pts, Lx, Ly):
    """Area (nm^2) of each point's Voronoi cell under PBC. pts: (N,2)."""
    n = len(pts)
    tiles = []
    for dx in (-Lx, 0, Lx):
        for dy in (-Ly, 0, Ly):
            tiles.append(pts + np.array([dx, dy]))
    tiled = np.vstack(tiles)
    vor = Voronoi(tiled)
    central0 = 4 * n                      # index offset of the (0,0) tile block
    areas = np.full(n, np.nan)
    for i in range(n):
        region = vor.regions[vor.point_region[central0 + i]]
        if region and -1 not in region:
            areas[i] = _shoelace(vor.vertices[region])
    return areas
