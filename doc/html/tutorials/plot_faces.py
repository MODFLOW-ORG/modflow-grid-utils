"""
A fault on cell faces
=====================

A fault that impedes flow is represented with the HFB package, which needs
the fault to lie on the faces between cells. A face line puts it there: the
mesh has pairs of points on either side of the line, so the Voronoi cells
around them meet along it. The stream stays on cell centers.
"""

import matplotlib.pyplot as plt
import mgu
from matplotlib.collections import LineCollection, PolyCollection

SIDE = 400.0
BOUNDARY = [(0.0, 0.0), (SIDE, 0.0), (SIDE, SIDE), (0.0, SIDE)]
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
FAULT = [(40.0, 50.0), (110.0, 130.0)]

geometry = mgu.Geometry()
geometry.add_polygon(BOUNDARY, spacing=20.0, marker=1)
# the fault on faces, with faces about 10 m long
geometry.add_face_line(FAULT, 10.0)
geometry.add_line(STREAM, spacing=10.0, marker=3)
geometry.add_points([WELL])
mesh = mgu.generate(
    geometry, maximum_area=200.0, minimum_angle=30.0, conforming_delaunay=True
)
grid = mgu.voronoi(mesh)

# %%
# The pairs of cells across the fault are the rows of the HFB package.

pairs = mgu.barrier_pairs(grid, FAULT)
print(f"{len(grid.cells)} cells, {len(pairs.cells)} pairs across the fault")

fig, ax = plt.subplots(figsize=(5, 5), layout="constrained")
ax.add_collection(
    PolyCollection(
        [grid.vertices[cell] for cell in grid.cells],
        facecolors="none",
        edgecolors="0.4",
        linewidths=0.4,
    )
)
# a line between the centers of each pair crosses the fault
ax.add_collection(
    LineCollection(grid.centers[pairs.cells], colors="tab:orange", linewidths=1.0)
)
ax.plot(*zip(*FAULT, strict=True), color="tab:red")
ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
ax.plot(*WELL, "o", color="black")
ax.set_xlim(0.0, 200.0)
ax.set_ylim(0.0, 200.0)
ax.set_title("Southwest quarter")
ax.set_aspect("equal")
