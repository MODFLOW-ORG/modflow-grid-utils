"""
Triangles and Voronoi cells
===========================

Triangle meshes the model area with the well, stream, fault, and divides
between basins as features, so mesh points lie on them. The mesh gives two
kinds of grid: its triangles, or the Voronoi cells around its points, which
put the cell centers on the stream and at the well.
"""

import matplotlib.pyplot as plt
import mgu
from matplotlib.collections import PolyCollection

SIDE = 400.0
BOUNDARY = [(0.0, 0.0), (SIDE, 0.0), (SIDE, SIDE), (0.0, SIDE)]
JUNCTION = (170.0, 210.0)
DIVIDES = [
    [JUNCTION, (170.0, SIDE)],
    [JUNCTION, (0.0, 210.0)],
    [JUNCTION, (170.0, 0.0)],
]
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
FAULT = [(40.0, 50.0), (110.0, 130.0)]
BOUNDARY_MARKER, DIVIDE_MARKER, STREAM_MARKER, FAULT_MARKER = 1, 2, 3, 4

# %%
# The model area
# --------------
# Points every 20 m along the boundary and divides, and every 10 m along the
# stream and fault. Each feature's marker identifies the cells along it.

geometry = mgu.Geometry()
geometry.add_polygon(BOUNDARY, spacing=20.0, marker=BOUNDARY_MARKER)
for divide in DIVIDES:
    geometry.add_line(divide, spacing=20.0, marker=DIVIDE_MARKER)
geometry.add_line(STREAM, spacing=10.0, marker=STREAM_MARKER)
geometry.add_line(FAULT, spacing=10.0, marker=FAULT_MARKER)
geometry.add_points([WELL])

# %%
# The mesh
# --------
# Triangles of at most 200 m2 with no angle under 30 degrees, refined so
# that none is over 100 degrees. In a conforming Delaunay mesh each Voronoi
# cell is centered on its mesh point, and the line between two cells'
# centers crosses their shared face at a right angle.

mesh = mgu.generate(
    geometry, maximum_area=200.0, minimum_angle=30.0, conforming_delaunay=True
)
mesh = mgu.refine(
    mesh, minimum_angle=30.0, maximum_angle=100.0, conforming_delaunay=True
)

# %%
# Two grids from the mesh
# -----------------------
# The Voronoi grid has a cell around each mesh point. The triangle grid uses
# the mesh improved toward right angles, each cell centered on its centroid.

voronoi = mgu.voronoi_grid(mesh)
triangles = mgu.triangle_grid(mgu.improve(mesh, maximum_angle=90.0), "centroid")
print(f"Voronoi: {len(voronoi.cells)} cells; triangles: {len(triangles.cells)} cells")

# the cells along the stream, by the marker of the mesh points they are
# centered on
stream_cells = mgu.feature_vertices(mesh, [STREAM_MARKER])
print(f"{len(stream_cells)} Voronoi cells are centered on the stream")

fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), layout="constrained")
for ax, grid, title in zip(
    axes, (voronoi, triangles), ("Voronoi cells", "Triangles"), strict=True
):
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            facecolors="none",
            edgecolors="0.4",
            linewidths=0.4,
        )
    )
    for divide in DIVIDES:
        ax.plot(*zip(*divide, strict=True), color="tab:green", lw=1)
    ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
    ax.plot(*zip(*FAULT, strict=True), color="tab:red")
    ax.plot(*WELL, "o", color="black")
    ax.set_title(title)
    ax.set_aspect("equal")
    ax.autoscale()
