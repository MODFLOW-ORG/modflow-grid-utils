"""
Layers with their own grids
===========================

Where a well's screen is open only to the lower layers, those layers need
small cells near it while the layers above do not. Each layer can have its
own grid, as long as every cell lies under cells of the layer above, which
it may overlap only in part; the vertical flow between cells that partly
overlap is corrected with ghost nodes. Three layers, each 10 m thick, are
shown for triangles, Voronoi cells, and quadtrees; the ghost-node tutorial
runs a model on such layers.
"""

import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

SIDE = 400.0
BOUNDARY = [(0.0, 0.0), (SIDE, 0.0), (SIDE, SIDE), (0.0, SIDE)]
WELL = (80.0, 300.0)
TOP, BOTTOMS = 30.0, [20.0, 10.0, 0.0]


def mesh_of(ring):
    """The square meshed, the well as a point or in a ring of small
    triangles."""
    geometry = mgu.Geometry()
    geometry.add_polygon(BOUNDARY, spacing=20.0, marker=1)
    if ring:
        geometry.add_ring(*WELL, radius=40.0, point_count=12, area_limit=20.0)
    else:
        geometry.add_points([WELL])
    return mgu.generate(
        geometry, maximum_area=200.0, minimum_angle=30.0, conforming_delaunay=True
    )


# %%
# Triangles
# ---------
# The triangles are split in four at their sides' midpoints: not at all in
# the upper layer, once within 90 m of the well in the middle layer, and in
# the lower layer twice within 40 m and once to 90 m.

triangles = mgu.triangle_grid(
    mgu.improve(mesh_of(False), maximum_angle=90.0), "centroid"
)
distance = np.hypot(*(triangles.centers - WELL).T)
levels = np.where(distance < 40.0, 2, np.where(distance < 90.0, 1, 0))
triangle_layers = mgu.split_layers(
    triangles, [np.zeros_like(levels), np.minimum(levels, 1), levels], TOP, BOTTOMS
)

# %%
# Voronoi cells
# -------------
# Voronoi cells cannot be split and stay Voronoi cells, so the lower layers
# use the Voronoi grid of a mesh with a ring of small triangles at the well.

coarse, fine = mgu.voronoi_grid(mesh_of(False)), mgu.voronoi_grid(mesh_of(True))
voronoi_layers = mgu.voronoi_layers([coarse, fine, fine], TOP, BOTTOMS)

# %%
# Quadtrees
# ---------
# The well's rectangles are split once in the middle layer and three times
# in the lower layer; the layers above are split as needed to stay within a
# level of the layers below.

quadtree_layers = mgu.stacked_layers(
    mgu.quadtree_layer_grids(
        [40.0] * 10,
        [40.0] * 10,
        layer_features=[[], [("point", [WELL], 1)], [("point", [WELL], 3)]],
    ),
    TOP,
    BOTTOMS,
)

kinds = {
    "Triangles": triangle_layers,
    "Voronoi cells": voronoi_layers,
    "Quadtrees": quadtree_layers,
}
for name, layers in kinds.items():
    counts = ", ".join(str(len(grid.cells)) for grid in layers.grids)
    print(f"{name}: {counts} cells; {len(layers.ghost_nodes().gncdata())} ghost nodes")

fig, axes = plt.subplots(3, 3, figsize=(10, 10), layout="constrained")
for row, (name, layers) in zip(axes, kinds.items(), strict=True):
    for layer, (ax, grid) in enumerate(zip(row, layers.grids, strict=True)):
        ax.add_collection(
            PolyCollection(
                [grid.vertices[cell] for cell in grid.cells],
                facecolors="none",
                edgecolors="0.4",
                linewidths=0.4,
            )
        )
        ax.plot(*WELL, "o", color="black", ms=3)
        ax.set_xlim(0.0, 200.0)
        ax.set_ylim(200.0, SIDE)
        ax.set_aspect("equal")
        ax.set_title(f"{name}, layer {layer + 1}", fontsize=10)
