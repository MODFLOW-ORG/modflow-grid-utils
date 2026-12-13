"""
Holes
=====

A hole polygon removes an area inside the model, such as a quarry, an
island, or an area outside the aquifer. The Voronoi cells along its edge
are centered on it, and its marker identifies them, so they can take a
boundary condition of their own. Overlapping holes remove their union, a
hole across the boundary removes its part inside the model, and a hole
inside another removes nothing more; meshing warns of each, so a digitizing
error is not taken for intent. Below, the cells along each hole's edge are
shaded by its marker.
"""

import warnings

import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

SIDE = 400.0
BOUNDARY = [(0.0, 0.0), (SIDE, 0.0), (SIDE, SIDE), (0.0, SIDE)]


def rectangle(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


circle = [
    (290.0 + 50.0 * np.cos(a), 120.0 + 50.0 * np.sin(a))
    for a in np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False)
]
# each arrangement's holes and their markers
HOLES = {
    "Separate": [(rectangle(80, 220, 180, 320), 2), (circle, 3)],
    "Overlapping": [
        (rectangle(100, 110, 240, 250), 2),
        (rectangle(180, 180, 310, 300), 3),
    ],
    "Crossing the boundary": [(rectangle(220, -60, 330, 120), 2)],
    "Nested": [(rectangle(100, 100, 300, 300), 2), (rectangle(160, 160, 240, 240), 3)],
}

fig, axes = plt.subplots(1, 4, figsize=(14, 3.8), layout="constrained")
for ax, (title, holes) in zip(axes, HOLES.items(), strict=True):
    geometry = mgu.Geometry()
    geometry.add_polygon(BOUNDARY, spacing=20.0, marker=1)
    for points, marker in holes:
        geometry.add_hole_polygon(points, spacing=20.0, marker=marker)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mesh = mgu.generate(
            geometry, maximum_area=200.0, minimum_angle=30.0, conforming_delaunay=True
        )
    grid = mgu.voronoi_grid(mesh)
    print(f"{title}: {len(grid.cells)} cells")
    for warning in caught:
        print(f"    warning: {warning.message}")
    # the cells on each hole's edge, by its marker
    edge = np.zeros(len(grid.cells))
    for _, marker in holes:
        vertices = mgu.feature_vertices(mesh, [marker])
        edge[np.isin(grid.sources, vertices)] = marker
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            array=edge,
            clim=(0, 3),
            cmap="Pastel1_r",
            edgecolors="0.4",
            linewidths=0.4,
        )
    )
    ax.set_title(title)
    ax.set_aspect("equal")
    ax.set_xlim(0.0, SIDE)
    ax.set_ylim(0.0, SIDE)
