"""
Rows and columns
================

A grid of rows and columns is the grid of a structured model. With uniform
spacing every cell is the same size; with graded spacing the rows and
columns are narrow at the features where the head changes fastest, a
pumping well and a stream, and widen away from them.
"""

import itertools

import matplotlib.pyplot as plt
import mgu
from matplotlib.collections import PolyCollection

# the square's side, the well, and the stream, in meters
SIDE = 400.0
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]

# %%
# Uniform spacing
# ---------------
# Twenty columns and twenty rows, each 20 m wide.

uniform = mgu.structured_grid([20.0] * 20, [20.0] * 20)
print(f"{len(uniform.cells)} cells")

# %%
# Graded spacing
# --------------
# The spacing is 5 m at the well and across the stream and grows by a factor
# of 1.2 from them to at most 40 m. Along x, the stream's segments that run
# more north and south are features; along y, those that run more east and
# west.


def stream_spans(axis):
    """The spans of the stream's segments along x (axis 0) or y (axis 1)."""
    spans = []
    for (xa, ya), (xb, yb) in itertools.pairwise(STREAM):
        if (abs(yb - ya) >= abs(xb - xa)) == (axis == 0):
            spans.append(tuple(sorted((xa, xb) if axis == 0 else (ya, yb))))
    return spans


widths = mgu.graded_spacing(0.0, SIDE, [WELL[0], *stream_spans(0)], 5.0, 1.2, 40.0)
# rows are numbered from the north, so the heights run north to south
heights = mgu.graded_spacing(0.0, SIDE, [WELL[1], *stream_spans(1)], 5.0, 1.2, 40.0)
graded = mgu.structured_grid(widths, heights[::-1])
print(f"{len(widths)} columns, {len(heights)} rows, {len(graded.cells)} cells")

# %%
# The two grids, with the well and the stream.

fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), layout="constrained")
for ax, grid, title in zip(axes, (uniform, graded), ("Uniform", "Graded"), strict=True):
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            facecolors="none",
            edgecolors="0.4",
            linewidths=0.5,
        )
    )
    ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
    ax.plot(*WELL, "o", color="black")
    ax.set_title(title)
    ax.set_aspect("equal")
    ax.autoscale()
