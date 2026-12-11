"""
Quadtree
========

A quadtree starts from coarse rectangles and splits each in four, again and
again, only near the features: three times at a pumping well and twice
along a stream and a fault. Neighboring cells stay within one level of each
other, so each face is shared by at most two cells on a side.
"""

import matplotlib.pyplot as plt
import mgu
from matplotlib.collections import PolyCollection

# the square's side, and its coarsest rectangles, in meters
SIDE, COARSEST = 400.0, 40.0
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
FAULT = [(40.0, 50.0), (110.0, 130.0)]

columns = round(SIDE / COARSEST)
grid = mgu.quadtree_grid(
    [COARSEST] * columns,
    [COARSEST] * columns,
    features=[("point", [WELL], 3), ("line", STREAM, 2), ("line", FAULT, 2)],
)
print(f"{len(grid.cells)} cells")

# %%
# Cells beside smaller ones have more than four corners, so MODFLOW 6 reads
# the grid with DISV, and the flow between such cells is corrected with ghost
# nodes (the GNC package).

fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
ax.add_collection(
    PolyCollection(
        [grid.vertices[cell] for cell in grid.cells],
        facecolors="none",
        edgecolors="0.4",
        linewidths=0.5,
    )
)
ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
ax.plot(*zip(*FAULT, strict=True), color="tab:red")
ax.plot(*WELL, "o", color="black")
ax.set_aspect("equal")
ax.autoscale()
