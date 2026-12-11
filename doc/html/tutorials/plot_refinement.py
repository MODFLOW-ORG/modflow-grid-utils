"""
Smaller cells near a well
=========================

Heads change fastest near a pumping well, so cells there should be small.
Three ways to get them from a mesh: a ring of small triangles around the
well, refinement where an estimate of the drawdown changes quickly across a
triangle, and a hybrid grid with Voronoi cells near the well and stream and
triangles elsewhere.
"""

import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

SIDE = 400.0
BOUNDARY = [(0.0, 0.0), (SIDE, 0.0), (SIDE, SIDE), (0.0, SIDE)]
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
BOUNDARY_MARKER, STREAM_MARKER, WELL_MARKER = 1, 3, 5


def square(ring):
    """The square with the stream, and the well as a point or in a ring."""
    geometry = mgu.Geometry()
    geometry.add_polygon(BOUNDARY, spacing=20.0, marker=BOUNDARY_MARKER)
    geometry.add_line(STREAM, spacing=10.0, marker=STREAM_MARKER)
    if ring:
        # 12 points on a ring 40 m in radius, triangles of at most 20 m2 inside
        geometry.add_ring(
            *WELL, radius=40.0, point_count=12, area_limit=20.0, marker=WELL_MARKER
        )
    else:
        geometry.add_points([WELL])
    return geometry


def mesh_of(geometry):
    """A conforming Delaunay mesh of triangles of at most 200 m2."""
    return mgu.generate(
        geometry, maximum_area=200.0, minimum_angle=30.0, conforming_delaunay=True
    )


# %%
# A ring around the well
# ----------------------

ring = mgu.voronoi(mesh_of(square(ring=True)))

# %%
# Refined by the drawdown
# -----------------------
# The Thiem equation's log of distance from the well stands in for drawdown
# from a model run; a triangle across which it changes by more than 0.15 is
# split, down to 10 m2. With heads from a run, the same call refines where
# the simulated heads change fastest.

mesh = mesh_of(square(ring=False))
drawdown = np.log(np.hypot(*(mesh.vertices - WELL).T) + 1.0)
refined = mgu.voronoi(
    mgu.refine_by_field(
        mesh,
        drawdown,
        0.15,
        minimum_area=10.0,
        minimum_angle=30.0,
        conforming_delaunay=True,
    )
)

# %%
# A hybrid grid
# -------------
# Voronoi cells within 20 m of the stream and the well, so their centers lie
# on them, and triangles elsewhere.

improved = mgu.improve(mesh, maximum_angle=90.0)
near = np.union1d(
    mgu.feature_vertices(improved, [STREAM_MARKER], distance=20.0),
    np.flatnonzero(np.hypot(*(improved.vertices - WELL).T) <= 20.0),
)
hybrid = mgu.hybrid_grid(improved, near)

grids = {"Ring": ring, "Refined by drawdown": refined, "Hybrid": hybrid}
for title, grid in grids.items():
    print(f"{title}: {len(grid.cells)} cells")

fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), layout="constrained")
for ax, (title, grid) in zip(axes, grids.items(), strict=True):
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            facecolors="none",
            edgecolors="0.4",
            linewidths=0.4,
        )
    )
    ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
    ax.plot(*WELL, "o", color="black")
    ax.set_title(title)
    ax.set_aspect("equal")
    ax.autoscale()
