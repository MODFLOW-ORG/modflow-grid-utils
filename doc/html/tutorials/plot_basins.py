"""
Basins with divides on cell faces
=================================

Basins, such as hydrologic units read from a shapefile, can be meshed
separately and joined into one grid whose divides lie on cell faces, so
every cell belongs wholly to one basin and the cells on either side of a
divide can take HFB or zone budgets. Here the square is three basins whose
divides meet at a junction.
"""

import warnings

import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

SIDE = 400.0
JUNCTION = (170.0, 210.0)
NORTH, WEST, SOUTH = (170.0, SIDE), (0.0, 210.0), (170.0, 0.0)
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
FAULT = [(40.0, 50.0), (110.0, 130.0)]
# the spacing of points along the divides and boundary, in meters
SPACING = 20.0


def densify(start, end):
    """Points every SPACING or less from start to end."""
    count = int(np.ceil(np.hypot(end[0] - start[0], end[1] - start[1]) / SPACING))
    return np.linspace(start, end, count + 1)


# %%
# The basins
# ----------
# Each basin is a ring of points, counterclockwise. Basins that share a
# divide share its points, which is all mgu needs to find the divides.

north, west, south = (densify(JUNCTION, end) for end in (NORTH, WEST, SOUTH))
northwest = [
    *west[::-1],
    *north[1:],
    *densify(NORTH, (0.0, SIDE))[1:],
    *densify((0.0, SIDE), WEST)[1:-1],
]
southwest = [
    *densify((0.0, 0.0), SOUTH),
    *south[::-1][1:],
    *west[1:],
    *densify(WEST, (0.0, 0.0))[1:-1],
]
east = [
    *south,
    *densify(SOUTH, (SIDE, 0.0))[1:],
    *densify((SIDE, 0.0), (SIDE, SIDE))[1:],
    *densify((SIDE, SIDE), NORTH)[1:],
    *north[::-1][1:-1],
]
basins = [northwest, southwest, east]

# %%
# Each basin's geometry puts the divides on faces. Its own features are added
# to it, and it is meshed without points added on its boundary, so the
# meshes match along the divides and join.

# mgu notes that each divide, a straight line, is kept as its two ends
with warnings.catch_warnings():
    warnings.simplefilter("ignore", mgu.MguWarning)
    geometries = mgu.basin_geometries(basins, None, SPACING, markers=[1, 1, 1])
geometries[0].add_points([WELL])
geometries[1].add_face_line(FAULT, 10.0)
geometries[2].add_line(STREAM, spacing=10.0, marker=3)
meshes = [
    mgu.generate(
        geometry,
        maximum_area=200.0,
        minimum_angle=30.0,
        conforming_delaunay=True,
        boundary_points=False,
    )
    for geometry in geometries
]
grid = mgu.voronoi_grid(mgu.join(meshes))
print(f"{len(grid.cells)} cells")

# %%
# A cell's basin is the basin its center lies in.

basin = np.zeros(len(grid.cells), dtype=int)
x, y = grid.centers.T
basin[(x > JUNCTION[0])] = 2
basin[(x < JUNCTION[0]) & (y < JUNCTION[1])] = 1
for name, number in (("northwest", 0), ("southwest", 1), ("east", 2)):
    print(f"{name}: {np.count_nonzero(basin == number)} cells")

fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
ax.add_collection(
    PolyCollection(
        [grid.vertices[cell] for cell in grid.cells],
        array=basin,
        cmap="Pastel1",
        edgecolors="0.4",
        linewidths=0.4,
    )
)
for divide in (north, west, south):
    ax.plot(*divide.T, color="black", lw=1.5)
ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
ax.plot(*zip(*FAULT, strict=True), color="tab:red")
ax.plot(*WELL, "o", color="black")
ax.set_aspect("equal")
ax.autoscale()
