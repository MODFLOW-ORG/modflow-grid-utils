"""Two basins meshed separately and joined into one mesh and Voronoi grid.

A rectangle is divided into a south and a north basin by a winding divide,
densified once, with a fault on cell faces in the north basin; each basin is
meshed on its own, the points Triangle adds on the divide are given to both
basins until neither adds any, and the meshes are joined, as the user guide
shows.
"""

import numpy as np
import triangle_utils as tu

# the rectangle: length west to east and width, in meters
LENGTH, WIDTH = 1000.0, 600.0
# the divide's spacing, in meters, and the mesh's largest triangle, in square
# meters, and smallest angle, in degrees
SPACING = 25.0
MAXIMUM_AREA = 400.0
MINIMUM_ANGLE = 28.0
# a fault in the north basin, on cell faces, and its spacing, in meters
FAULT = [(300.0, 420.0), (700.0, 500.0)]
FAULT_SPACING = 20.0

# the divide, west to east, a point every spacing along x
x = np.linspace(0.0, LENGTH, int(LENGTH / SPACING) + 1)
divide = np.column_stack([x, 0.5 * WIDTH + 60.0 * np.sin(2.0 * np.pi * x / 500.0)])


def rings(divide):
    """The south and north basins, counterclockwise, sharing the divide."""
    south = [(0.0, 0.0), (LENGTH, 0.0), *divide[::-1]]
    north = [*divide, (LENGTH, WIDTH), (0.0, WIDTH)]
    return south, north


def mesh_basin(ring, fault=None):
    """A basin's conforming Delaunay mesh, with a fault on its faces if given."""
    geometry = tu.Geometry()
    geometry.add_polygon(ring, marker=1)
    if fault is not None:
        geometry.add_face_line(fault, FAULT_SPACING)
    return tu.generate(
        geometry,
        maximum_area=MAXIMUM_AREA,
        minimum_angle=MINIMUM_ANGLE,
        conforming_delaunay=True,
    )


def on_divide(points, divide):
    """Whether each point is on the divide, between its ends."""
    a, b = divide[:-1], divide[1:]
    d = b - a
    t = np.clip(
        ((points[:, None, :] - a) * d).sum(axis=2) / (d * d).sum(axis=1), 0.0, 1.0
    )
    foot = a + t[:, :, None] * d
    distance = np.hypot(*(points[:, None, :] - foot).transpose(2, 0, 1)).min(axis=1)
    inside = (points[:, 0] > divide[0, 0]) & (points[:, 0] < divide[-1, 0])
    return (distance <= 1e-9 * SPACING) & inside


def join_basins(divide):
    """The basins' meshes, their joined mesh, the settled divide, and the
    rounds of meshing it took: each basin is meshed, and the points Triangle
    adds on the divide are given to both basins, until neither adds any."""
    rounds = 0
    while True:
        rounds += 1
        south, north = rings(divide)
        meshes = [mesh_basin(south), mesh_basin(north, FAULT)]
        given = {tuple(point) for point in divide}
        added = []
        for mesh in meshes:
            boundary = mesh.vertices[np.unique(mesh.segments)]
            added += [
                point
                for point in boundary[on_divide(boundary, divide)]
                if tuple(point) not in given
            ]
        if not added:
            return meshes, tu.join(meshes), divide, rounds
        # the divide runs west to east, so it stays in order by x
        divide = np.unique(np.vstack([divide, added]), axis=0)
        divide = divide[np.argsort(divide[:, 0], kind="stable")]


meshes, joined, settled, rounds = join_basins(divide)
grid = tu.voronoi(joined)
