"""
Rows and columns aligned with flow
==================================

Where groundwater flows predominantly in one direction, rows and columns
aligned with it, rather than with the map's north, follow the flow.
MODFLOW 6's DIS places such a grid by its lower left corner, XORIGIN and
YORIGIN, and ANGROT, the angle in degrees the rows and columns are turned
counterclockwise about that corner. Here the predominant direction of flow
is taken as the general course of a stream that flows south-southwest, and
the columns are aligned with it, first with uniform spacing and then with
spacing graded from a pumping well and across the stream; the cells
centered outside the model are inactive, shown in light grey.
"""

import itertools

import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

# the boundary, the well, and the stream, in map coordinates, in meters
BOUNDARY = [(0.0, 0.0), (400.0, 0.0), (400.0, 400.0), (0.0, 400.0)]
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
# ANGROT, in degrees: 25 clockwise aligns the columns with the flow
ANGROT = -25.0

# %%
# The grid's frame
# ----------------
# The rows and columns must cover the model once it is turned into the
# grid's frame. Their lower left corner in that frame, turned back into map
# coordinates, is XORIGIN and YORIGIN.

c, s = np.cos(np.radians(ANGROT)), np.sin(np.radians(ANGROT))
to_frame = np.array([[c, -s], [s, c]])
low = (np.array(BOUNDARY) @ to_frame).min(axis=0)
high = (np.array(BOUNDARY) @ to_frame).max(axis=0)
xorigin, yorigin = c * low[0] - s * low[1], s * low[0] + c * low[1]
print(f"XORIGIN {xorigin:.2f}  YORIGIN {yorigin:.2f}  ANGROT {ANGROT:g}")


def in_frame(points):
    """Points in the grid's frame, measured from its lower left corner."""
    return np.atleast_2d(points) @ to_frame - low + (xorigin, yorigin)


# %%
# Uniform spacing
# ---------------
# Columns and rows 20 m wide; the same grid in a DIS file is
# ``mgu dis --delr 27x20 --delc 27x20 --x-origin ... --y-origin ...
# --angle -25 --domain boundary.txt``.

side = 20.0
columns, rows = np.ceil((high - low) / side).astype(int)
uniform = mgu.structured_grid(
    [side] * columns,
    [side] * rows,
    x_origin=xorigin,
    y_origin=yorigin,
    angle=ANGROT,
    domain=BOUNDARY,
)
print(f"uniform: {columns} columns, {rows} rows, {len(uniform.cells)} active cells")

# %%
# Graded spacing
# --------------
# Graded from 5 m at the well and across the stream to 40 m, growing by at
# most 1.2. The spacing is graded in the grid's frame, so the well and the
# stream are turned into it first: a segment of the stream that runs more
# along the columns narrows the columns it spans, and one that runs more
# along the rows narrows the rows. ``mgu dis --smallest 5 --largest 40
# --growth 1.2 --refine-points well.txt --refine-lines stream.txt --angle
# -25 ...`` does the turning itself, with the features in map coordinates.

well = in_frame(WELL)[0]
spans = [[], []]
for (xa, ya), (xb, yb) in itertools.pairwise(in_frame(STREAM)):
    axis = 0 if abs(yb - ya) >= abs(xb - xa) else 1
    spans[axis].append(tuple(sorted((xa, xb) if axis == 0 else (ya, yb))))
widths = mgu.graded_spacing(
    xorigin, xorigin + high[0] - low[0], [well[0], *spans[0]], 5.0, 1.2, 40.0
)
# rows are numbered from the north, so the heights run north to south
heights = mgu.graded_spacing(
    yorigin, yorigin + high[1] - low[1], [well[1], *spans[1]], 5.0, 1.2, 40.0
)
graded = mgu.structured_grid(
    widths,
    heights[::-1],
    x_origin=xorigin,
    y_origin=yorigin,
    angle=ANGROT,
    domain=BOUNDARY,
)
print(f"graded: {len(widths)} columns, {len(heights)} rows,", end=" ")
print(f"{len(graded.cells)} active cells")

# %%
# The cells are in map coordinates, so a DISV or DISU file lists the turned
# vertices and needs no ANGROT, while a DIS file takes XORIGIN, YORIGIN, and
# ANGROT. A quadtree is turned the same way, with
# ``mgu.quadtree_grid(..., angle=ANGROT)``.


def inactive_cells(widths, heights, grid):
    """The cells of the whole grid that are not active in grid."""
    whole = mgu.structured_grid(
        widths, heights, x_origin=xorigin, y_origin=yorigin, angle=ANGROT
    )
    centers = {tuple(np.round(grid.vertices[c].mean(axis=0), 6)) for c in grid.cells}
    cells = [whole.vertices[c] for c in whole.cells]
    return [c for c in cells if tuple(np.round(c.mean(axis=0), 6)) not in centers]


def outline(widths, heights):
    """The corners of the whole grid, turned into place about XORIGIN, YORIGIN."""
    width, height = sum(widths), sum(heights)
    corners = np.array([(0, 0), (width, 0), (width, height), (0, height), (0, 0)])
    return corners @ to_frame.T + (xorigin, yorigin)


fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), layout="constrained")
spacings = (([side] * columns, [side] * rows), (widths, heights[::-1]))
for ax, grid, (delr, delc), title in zip(
    axes, (uniform, graded), spacings, ("Uniform", "Graded"), strict=True
):
    ax.add_collection(
        PolyCollection(
            inactive_cells(delr, delc, grid),
            facecolors="0.85",
            edgecolors="0.6",
            linewidths=0.5,
        )
    )
    ax.plot(*outline(delr, delc).T, color="0.3", lw=1.0)
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            facecolors="none",
            edgecolors="0.4",
            linewidths=0.5,
        )
    )
    ax.plot(*np.array([*BOUNDARY, BOUNDARY[0]]).T, color="black", lw=1.0)
    ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
    ax.plot(*WELL, "o", color="black")
    ax.plot(xorigin, yorigin, "o", color="tab:red")
    ax.annotate(
        "XORIGIN, YORIGIN",
        (xorigin, yorigin),
        textcoords="axes fraction",
        xytext=(0.03, 0.03),
        color="tab:red",
        arrowprops={"arrowstyle": "-", "color": "tab:red", "lw": 0.8},
    )
    ax.set_title(title)
    ax.set_aspect("equal")
    ax.autoscale()
