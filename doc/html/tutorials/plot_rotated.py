"""
Turned rows and columns
=======================

Rows and columns can follow a valley or the regional direction of flow
rather than the map's north. MODFLOW 6 places such a grid by its lower left
corner, XORIGIN and YORIGIN, and ANGROT, the angle in degrees the rows and
columns are turned counterclockwise about that corner. Here the columns
run along a stream that flows south-southwest, and only the cells centered
inside the model's boundary are kept.
"""

import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

# the boundary and the stream, in map coordinates, in meters
BOUNDARY = [(0.0, 0.0), (400.0, 0.0), (400.0, 400.0), (0.0, 400.0)]
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
# the angle, ANGROT, in degrees: 25 clockwise turns the columns to the
# stream's general course
ANGLE = -25.0
SIDE = 20.0

# %%
# The rows and columns must cover the boundary once it is turned into the
# grid's frame; their lower left corner is that frame's corner turned back
# into map coordinates.

c, s = np.cos(np.radians(ANGLE)), np.sin(np.radians(ANGLE))
in_frame = np.array(BOUNDARY) @ np.array([[c, -s], [s, c]])
low, high = in_frame.min(axis=0), in_frame.max(axis=0)
columns, rows = np.ceil((high - low) / SIDE).astype(int)
x_origin, y_origin = c * low[0] - s * low[1], s * low[0] + c * low[1]
grid = mgu.structured_grid(
    [SIDE] * columns,
    [SIDE] * rows,
    x_origin=x_origin,
    y_origin=y_origin,
    angle=ANGLE,
    domain=BOUNDARY,
)
print(f"{columns} columns, {rows} rows, {len(grid.cells)} cells in the model")
print(f"XORIGIN {x_origin:.2f}, YORIGIN {y_origin:.2f}, ANGROT {ANGLE:g}")

# %%
# The cells are in map coordinates, so a DISV file lists the turned vertices
# and needs no ANGROT; a DIS file of the same rows and columns takes XORIGIN,
# YORIGIN, and ANGROT instead, as ``mgu dis --angle`` writes them. A quadtree
# is turned the same way, with ``mgu.quadtree_grid(..., angle=ANGLE)``.

fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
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
ax.plot(x_origin, y_origin, "o", color="tab:red")
ax.annotate(
    "XORIGIN, YORIGIN",
    (x_origin, y_origin),
    textcoords="offset points",
    xytext=(6, -12),
    color="tab:red",
)
ax.set_aspect("equal")
ax.autoscale()
