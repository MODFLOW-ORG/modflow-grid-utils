"""
Rectangles merged with triangles
================================

An existing structured model can keep its rows and columns and take finer
cells only where they are needed. A patch of rectangles around the well is
removed, the hole is filled with the triangles of a finer mesh, and the two
are merged into one grid. The rectangles beside the patch take the
triangles' corners on their sides, so the flow between them is corrected
with ghost nodes.
"""

import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

SIDE = 400.0
WELL = (80.0, 300.0)
# the rectangles' side, and the patch's lower left and upper right corners,
# on the rectangles' lines, in meters
SPACING = 20.0
(X0, Y0), (X1, Y1) = (40.0, 260.0), (120.0, 340.0)

columns = round(SIDE / SPACING)
rectangles = mgu.structured_grid([SPACING] * columns, [SPACING] * columns)
in_patch = np.all(
    (rectangles.centers > (X0, Y0)) & (rectangles.centers < (X1, Y1)), axis=1
)

# %%
# The patch is meshed with points every 10 m on its sides, which fall on the
# rectangles' corners and halfway between, and triangles of at most 30 m2.

patch = mgu.Geometry()
patch.add_polygon([(X0, Y0), (X1, Y0), (X1, Y1), (X0, Y1)], spacing=10.0, marker=1)
patch.add_points([WELL])
mesh = mgu.generate(
    patch, maximum_area=30.0, minimum_angle=30.0, conforming_delaunay=True
)
grid = mgu.merge_grids(
    [rectangles.select(~in_patch), mgu.triangle_grid(mesh, "centroid")]
)
layers = mgu.grid_layers(grid, 30.0, [0.0])
ghost_nodes = layers.ghost_nodes()
print(f"{len(grid.cells)} cells, {len(ghost_nodes.gncdata())} ghost nodes")

fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
ax.add_collection(
    PolyCollection(
        [grid.vertices[cell] for cell in grid.cells],
        facecolors="none",
        edgecolors="0.4",
        linewidths=0.5,
    )
)
ax.plot(*WELL, "o", color="black")
ax.set_xlim(0.0, 200.0)
ax.set_ylim(200.0, SIDE)
ax.set_title("Northwest quarter")
ax.set_aspect("equal")
