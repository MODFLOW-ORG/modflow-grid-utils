"""Lloyd's algorithm on a square, as the user guide shows.

A Voronoi grid of a square is smoothed toward a centroidal Voronoi grid with
the full step, and its cells are counted by their number of sides after
several numbers of passes.
"""

import mgu
import numpy as np

# a square 1,000 m on a side with a point every 62.5 m on its sides, and
# triangles of at most 3,000 square meters and at least 20 degrees
SIDE, SPACING = 1000.0, 62.5
MAXIMUM_AREA, MINIMUM_ANGLE = 3000.0, 20.0
# the numbers of passes shown, and a longer run for the cells left
PASSES = (0, 10, 25, 100)
LONG_PASSES = 200

geometry = mgu.Geometry()
geometry.add_polygon([(0, 0), (SIDE, 0), (SIDE, SIDE), (0, SIDE)], spacing=SPACING)
mesh = mgu.generate(
    geometry,
    maximum_area=MAXIMUM_AREA,
    minimum_angle=MINIMUM_ANGLE,
    conforming_delaunay=True,
)
# the mesh after each number of passes, each vertex moved all the way to its
# cell's centroid (Lloyd's algorithm)
smoothed = {
    n: mgu.improve(mesh, smoothing="voronoi", iterations=n, tolerance=0.0, damping=1.0)
    for n in (*PASSES, LONG_PASSES)
}
grids = {n: mgu.voronoi_grid(m) for n, m in smoothed.items()}


def inside(mesh):
    """Whether each vertex, and so each cell, is off the boundary."""
    flags = np.ones(len(mesh.vertices), dtype=bool)
    flags[np.unique(mesh.segments)] = False
    return flags


def hexagons(grid, mesh):
    """The fraction of the cells off the boundary that have six sides."""
    sides = np.array([len(cell) for cell in grid.cells])
    return (sides[inside(mesh)] == 6).mean()
