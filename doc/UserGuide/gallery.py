"""The grids of the user guide's gallery, one for each option, on one example.

A square is divided into three basins by divides that meet at a junction,
with a pumping well in the northwest basin, a fault in the southwest basin,
and a stream in the east basin; three layers of it are split, or refined as
Voronoi grids, around the well, its structured rectangles are merged with a
finer grid around the well, of triangles or of Voronoi cells, and it is meshed
with hole polygons.
"""

import itertools
import warnings

import mgu
import numpy as np

# the square's side and the junction of the divides, in meters
SIDE = 400.0
JUNCTION = (170.0, 210.0)
# the divides' ends on the boundary: north, west, and south of the junction
NORTH, WEST, SOUTH = (JUNCTION[0], SIDE), (0.0, JUNCTION[1]), (JUNCTION[0], 0.0)
DIVIDES = [[JUNCTION, NORTH], [JUNCTION, WEST], [JUNCTION, SOUTH]]
WELL = (80.0, 300.0)
FAULT = [(40.0, 50.0), (110.0, 130.0)]
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
BOUNDARY = [(0.0, 0.0), (SIDE, 0.0), (SIDE, SIDE), (0.0, SIDE)]

# the spacing of points along the boundary and divides, and along the stream
# and fault, in meters
SPACING = 20.0
FEATURE_SPACING = 10.0
# the largest triangle area, in square meters, and the smallest angle, the
# largest angle refining aims for, and the largest angle improving aims for,
# in degrees
MAXIMUM_AREA = 200.0
MINIMUM_ANGLE = 30.0
MAXIMUM_ANGLE = 100.0
IMPROVE_ANGLE = 90.0
# the spacing of points along the boundary of the mesh whose nodes are moved
# onto it, in meters, coarse enough that many triangles there are obtuse
BOUNDARY_NODES_SPACING = 40.0
# the sweeps of Lloyd's algorithm
LLOYD_SWEEPS = 30
# the distance from the stream and well within which a hybrid grid has
# Voronoi cells, in meters
HYBRID_DISTANCE = 20.0
# the most the well's drawdown, in units of the Thiem equation's log of
# distance, changes across a triangle refined by it, and the smallest
# triangle that refining makes, in square meters
DRAWDOWN_CHANGE = 0.15
FIELD_SMALLEST_AREA = 10.0
# the side of the structured rectangles, in meters, the patch around the well
# a finer grid fills, its lower left and upper right corners on the
# rectangles' lines, in meters, the spacing of points on its sides, in
# meters, and its largest triangle, in square meters
STRUCTURED_SPACING = 20.0
PATCH = ((40.0, 260.0), (120.0, 340.0))
PATCH_SPACING = 10.0
PATCH_AREA = 30.0
# the distances from the well within which the lowest of three layers is
# split twice and once, and the top and the bottom of each layer, in meters
SPLIT_INNER = 40.0
SPLIT_OUTER = 90.0
LAYER_TOP = 30.0
LAYER_BOTTOMS = (20.0, 10.0, 0.0)
# the well's ring: its radius (m), its points, and its largest triangle area
# (m2)
WELL_RADIUS = 40.0
WELL_POINTS = 12
WELL_AREA = 20.0
BOUNDARY_MARKER, DIVIDE_MARKER, STREAM_MARKER, FAULT_MARKER, WELL_MARKER = (
    1,
    2,
    3,
    4,
    5,
)


def square_geometry(ring=False, boundary_spacing=SPACING):
    """The square with the divides, stream, and fault as lines and the well as
    a point, or at the center of a ring."""
    geometry = mgu.Geometry()
    geometry.add_polygon(BOUNDARY, spacing=boundary_spacing, marker=BOUNDARY_MARKER)
    for divide in DIVIDES:
        geometry.add_line(divide, spacing=SPACING, marker=DIVIDE_MARKER)
    geometry.add_line(STREAM, spacing=FEATURE_SPACING, marker=STREAM_MARKER)
    geometry.add_line(FAULT, spacing=FEATURE_SPACING, marker=FAULT_MARKER)
    if ring:
        geometry.add_ring(
            *WELL,
            radius=WELL_RADIUS,
            point_count=WELL_POINTS,
            area_limit=WELL_AREA,
            marker=WELL_MARKER,
        )
    else:
        geometry.add_points([WELL])
    return geometry


def delaunay(geometry):
    """A conforming Delaunay mesh, generated and refined."""
    mesh = mgu.generate(
        geometry,
        maximum_area=MAXIMUM_AREA,
        minimum_angle=MINIMUM_ANGLE,
        conforming_delaunay=True,
    )
    return mgu.refine(
        mesh,
        minimum_angle=MINIMUM_ANGLE,
        maximum_angle=MAXIMUM_ANGLE,
        conforming_delaunay=True,
    )


# Voronoi grid, the stream and well on cell centers
mesh = delaunay(square_geometry())
voronoi_grid = mgu.voronoi_grid(mesh)

# smoothed toward a centroidal Voronoi grid (Lloyd's algorithm)
smoothed = mgu.improve(
    mesh, smoothing="voronoi", iterations=LLOYD_SWEEPS, tolerance=0.0
)
smoothed_grid = mgu.voronoi_grid(smoothed)

# triangles of the mesh improved toward right angles, centered on centroids
improved = mgu.improve(mesh, maximum_angle=IMPROVE_ANGLE)
triangle_cells = mgu.triangle_grid(improved, "centroid")

# Voronoi cells along the stream and around the well, triangles elsewhere
near_well = np.hypot(*(improved.vertices - WELL).T) <= HYBRID_DISTANCE
features = np.union1d(
    mgu.feature_vertices(improved, [STREAM_MARKER], distance=HYBRID_DISTANCE),
    np.flatnonzero(near_well),
)
hybrid = mgu.hybrid_grid(improved, features)

# the divides and fault on cell faces, for HFB; the stream and well on
# cell centers
face_geometry = mgu.Geometry()
face_geometry.add_polygon(BOUNDARY, spacing=SPACING, marker=BOUNDARY_MARKER)
for divide in DIVIDES:
    face_geometry.add_face_line(divide, SPACING)
face_geometry.add_face_line(FAULT, FEATURE_SPACING)
face_geometry.add_line(STREAM, spacing=FEATURE_SPACING, marker=STREAM_MARKER)
face_geometry.add_points([WELL])
face_mesh = mgu.generate(
    face_geometry,
    maximum_area=MAXIMUM_AREA,
    minimum_angle=MINIMUM_ANGLE,
    conforming_delaunay=True,
)
face_grid = mgu.voronoi_grid(face_mesh)


# the basins meshed separately and joined: each divide densified from the
# junction outward, and the boundary between divides densified the same way
def densify(start, end):
    """Points every spacing or less from start to end."""
    count = int(np.ceil(np.hypot(end[0] - start[0], end[1] - start[1]) / SPACING))
    return np.linspace(start, end, count + 1)


def rings(divides):
    """The northwest, southwest, and east basins, counterclockwise, from the
    divides' points (north, west, and south)."""
    north, west, south = divides
    northwest = [
        *west[::-1],
        *north[1:],
        *densify(NORTH, (0.0, SIDE))[1:],
        *densify((0.0, SIDE), WEST)[1:-1],
    ]
    southwest = [
        *densify((0.0, 0.0), SOUTH),
        *south[::-1][1:],
        *west[1:],
        *densify(WEST, (0.0, 0.0))[1:-1],
    ]
    east = [
        *south,
        *densify(SOUTH, (SIDE, 0.0))[1:],
        *densify((SIDE, 0.0), (SIDE, SIDE))[1:],
        *densify((SIDE, SIDE), NORTH)[1:],
        *north[::-1][1:-1],
    ]
    return northwest, southwest, east


def mesh_basin(ring, add):
    """Mesh a basin from its ring, with the features add puts in it."""
    geometry = mgu.Geometry()
    geometry.add_polygon(ring, marker=BOUNDARY_MARKER)
    add(geometry)
    return mgu.generate(
        geometry,
        maximum_area=MAXIMUM_AREA,
        minimum_angle=MINIMUM_ANGLE,
        conforming_delaunay=True,
    )


# each basin's features, and the basins on each side of each divide
BASIN_FEATURES = [
    lambda g: g.add_points([WELL]),
    lambda g: g.add_line(FAULT, spacing=FEATURE_SPACING, marker=FAULT_MARKER),
    lambda g: g.add_line(STREAM, spacing=FEATURE_SPACING, marker=STREAM_MARKER),
]
# the same, with the fault on cell faces, for the basins joined with their
# divides on faces
FACE_BASIN_FEATURES = [
    BASIN_FEATURES[0],
    lambda g: g.add_face_line(FAULT, FEATURE_SPACING),
    BASIN_FEATURES[2],
]
DIVIDE_BASINS = [(0, 2), (0, 1), (1, 2)]


def on_divide(points, divide):
    """Whether each point is on a divide, which runs north-south or east-west,
    between its ends."""
    (x0, y0), (x1, y1) = divide[0], divide[-1]
    if x0 == x1:
        return (points[:, 0] == x0) & (
            np.abs(points[:, 1] - 0.5 * (y0 + y1)) < 0.5 * abs(y1 - y0)
        )
    return (points[:, 1] == y0) & (
        np.abs(points[:, 0] - 0.5 * (x0 + x1)) < 0.5 * abs(x1 - x0)
    )


def join_basins(divides):
    """The basins' meshes, joined, and the divides and rounds of meshing it
    took: the points Triangle adds on a divide are given to both basins
    beside it until none are added."""
    rounds = 0
    while True:
        rounds += 1
        meshes = [
            mesh_basin(ring, add)
            for ring, add in zip(rings(divides), BASIN_FEATURES, strict=True)
        ]
        added = 0
        for k, divide in enumerate(divides):
            points = np.vstack(
                [
                    m.vertices[on_divide(m.vertices, divide)]
                    for m in (meshes[b] for b in DIVIDE_BASINS[k])
                ]
            )
            points = np.unique(np.vstack([divide, points]), axis=0)
            added += len(points) - len(divide)
            # in order from the junction
            order = np.argsort(np.hypot(*(points - JUNCTION).T), kind="stable")
            divides[k] = points[order]
        if not added:
            return meshes, mgu.join(meshes), divides, rounds


divides = [densify(*divide) for divide in DIVIDES]
basin_meshes, joined, settled, rounds = join_basins(divides)
joined_grid = mgu.voronoi_grid(joined)

# the basins joined with the divides on cell faces: each basin's geometry
# from the basins, which share the divides' points, with the divides the
# edges they share (None), meshed without adding points on its boundary
basin_rings = rings([densify(*divide) for divide in DIVIDES])
face_basins = mgu.basin_geometries(
    basin_rings,
    None,
    SPACING,
    markers=[BOUNDARY_MARKER] * len(basin_rings),
)
face_basin_meshes = []
for geometry, add in zip(face_basins, FACE_BASIN_FEATURES, strict=True):
    add(geometry)
    face_basin_meshes.append(
        mgu.generate(
            geometry,
            maximum_area=MAXIMUM_AREA,
            minimum_angle=MINIMUM_ANGLE,
            conforming_delaunay=True,
            boundary_points=False,
        )
    )
face_joined = mgu.join(face_basin_meshes)
face_joined_grid = mgu.voronoi_grid(face_joined)

# finer cells around the well, in a ring of smaller triangles
ring_mesh = delaunay(square_geometry(ring=True))
ring_grid = mgu.voronoi_grid(ring_mesh)

# three layers of the triangles of A, the lower two split around the well,
# where the head changes fastest: the second once and the third twice near
# the well, and once farther out
distance = np.hypot(*(triangle_cells.centers - WELL).T)
split_levels = np.where(
    distance < SPLIT_INNER, 2, np.where(distance < SPLIT_OUTER, 1, 0)
)
split_layers = mgu.split_layers(
    triangle_cells,
    [np.zeros_like(split_levels), np.minimum(split_levels, 1), split_levels],
    LAYER_TOP,
    list(LAYER_BOTTOMS),
)
split_cells = split_layers.grids[-1]
split_ghost_nodes = split_layers.ghost_nodes()

# three layers of Voronoi grids, Voronoi over Voronoi: the grid of B over
# the grid of D, refined around the well, twice
voronoi_layers = mgu.voronoi_layers(
    [voronoi_grid, ring_grid, ring_grid], LAYER_TOP, list(LAYER_BOTTOMS)
)
voronoi_ghost_nodes = voronoi_layers.ghost_nodes()

# the mesh of B refined where the drawdown of the well, here from the Thiem
# equation in place of heads from a model run, changes by more than
# DRAWDOWN_CHANGE across a triangle
drawdown = np.log(np.hypot(*(mesh.vertices - WELL).T) + 1.0)
field_mesh = mgu.refine_by_field(
    mesh,
    drawdown,
    DRAWDOWN_CHANGE,
    minimum_area=FIELD_SMALLEST_AREA,
    minimum_angle=MINIMUM_ANGLE,
    conforming_delaunay=True,
)
field_grid = mgu.voronoi_grid(field_mesh)

# the square as structured rectangles, with a hole around the well that the
# triangles of a finer mesh fill, centered on their centroids, merged into
# one grid
columns = round(SIDE / STRUCTURED_SPACING)
structured = mgu.structured_grid(
    [STRUCTURED_SPACING] * columns, [STRUCTURED_SPACING] * columns
)
(x0, y0), (x1, y1) = PATCH
in_patch = np.all(
    (structured.centers > (x0, y0)) & (structured.centers < (x1, y1)), axis=1
)
patch_geometry = mgu.Geometry()
patch_geometry.add_polygon(
    [(x0, y0), (x1, y0), (x1, y1), (x0, y1)],
    spacing=PATCH_SPACING,
    marker=BOUNDARY_MARKER,
)
patch_geometry.add_points([WELL])
patch_mesh = mgu.generate(
    patch_geometry,
    maximum_area=PATCH_AREA,
    minimum_angle=MINIMUM_ANGLE,
    conforming_delaunay=True,
)
merged_grid = mgu.merge_grids(
    [structured.select(~in_patch), mgu.triangle_grid(patch_mesh, "centroid")]
)

# the same hole filled with Voronoi cells: a mesh one rectangle wider than the
# hole, with the hole's sides on cell faces, smoothed with the full step, and
# its cells inside the hole merged with the rectangles
outer = [
    (x0 - STRUCTURED_SPACING, y0 - STRUCTURED_SPACING),
    (x1 + STRUCTURED_SPACING, y0 - STRUCTURED_SPACING),
    (x1 + STRUCTURED_SPACING, y1 + STRUCTURED_SPACING),
    (x0 - STRUCTURED_SPACING, y1 + STRUCTURED_SPACING),
]
hole = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
face_geometry = mgu.Geometry()
face_geometry.add_polygon(outer, spacing=PATCH_SPACING)
face_geometry.add_face_polygon(hole, PATCH_SPACING)
face_geometry.add_points([WELL])
face_mesh = mgu.improve(
    mgu.generate(
        face_geometry,
        maximum_area=PATCH_AREA,
        minimum_angle=MINIMUM_ANGLE,
        conforming_delaunay=True,
    ),
    smoothing="voronoi",
    iterations=LLOYD_SWEEPS,
    tolerance=0.0,
    damping=1.0,
)
patch_cells = mgu.voronoi_grid(face_mesh)
in_hole = mgu.cell_polygons(patch_cells, [hole, outer]) == 0
merged_voronoi_grid = mgu.merge_grids(
    [structured.select(~in_patch), patch_cells.select(in_hole)]
)

# the side of the square's largest rectangles, graded and unsplit
QUADTREE_SIDE = 40.0

# rows and columns graded from the well and across the stream: 5 m at them,
# growing by 1.2 to 40 m
GRADED_SMALLEST, GRADED_GROWTH = 5.0, 1.2


def stream_spans(axis):
    """The spans along x (axis 0) of the stream's segments that run more
    north and south, or along y (axis 1) of those that run more east and
    west."""
    spans = []
    for (xa, ya), (xb, yb) in itertools.pairwise(STREAM):
        if (abs(yb - ya) >= abs(xb - xa)) == (axis == 0):
            spans.append(tuple(sorted((xa, xb) if axis == 0 else (ya, yb))))
    return spans


graded_grid = mgu.structured_grid(
    mgu.graded_spacing(
        0.0,
        SIDE,
        [WELL[0], *stream_spans(0)],
        GRADED_SMALLEST,
        GRADED_GROWTH,
        QUADTREE_SIDE,
    ),
    mgu.graded_spacing(
        0.0,
        SIDE,
        [WELL[1], *stream_spans(1)],
        GRADED_SMALLEST,
        GRADED_GROWTH,
        QUADTREE_SIDE,
    )[::-1],
)

# rows and columns turned 25 degrees clockwise (ANGROT -25) to align with
# the predominant direction of flow, taken as the stream's general course
# from the northeast toward the south; the rectangles cover the
# square turned into the grid's frame, and those centered in it are kept
# (IDOMAIN 1 in DIS)
TURNED_ANGLE = -25.0
turned_cos, turned_sin = (
    np.cos(np.radians(TURNED_ANGLE)),
    np.sin(np.radians(TURNED_ANGLE)),
)
square_in_frame = np.array(BOUNDARY) @ np.array(
    [[turned_cos, -turned_sin], [turned_sin, turned_cos]]
)
low, high = square_in_frame.min(axis=0), square_in_frame.max(axis=0)
# XORIGIN and YORIGIN: the frame's lower left corner turned back
turned_origin = (
    turned_cos * low[0] - turned_sin * low[1],
    turned_sin * low[0] + turned_cos * low[1],
)
turned_columns, turned_rows = np.ceil((high - low) / STRUCTURED_SPACING).astype(int)
turned_grid = mgu.structured_grid(
    [STRUCTURED_SPACING] * turned_columns,
    [STRUCTURED_SPACING] * turned_rows,
    *turned_origin,
    angle=TURNED_ANGLE,
    domain=BOUNDARY,
)


def in_frame(points):
    """Points in the turned grid's frame, measured from its origin."""
    turned = np.atleast_2d(points) @ np.array(
        [[turned_cos, -turned_sin], [turned_sin, turned_cos]]
    )
    return turned - low + turned_origin


# the same turned rows and columns graded from the well and across the
# stream, as in the grid that is not turned: the well and the stream in the
# grid's frame give the spans along its rows and columns
frame_well = in_frame(WELL)[0]
frame_stream = in_frame(STREAM)
frame_spans = [[], []]
for (xa, ya), (xb, yb) in itertools.pairwise(frame_stream):
    axis = 0 if abs(yb - ya) >= abs(xb - xa) else 1
    frame_spans[axis].append(tuple(sorted((xa, xb) if axis == 0 else (ya, yb))))
turned_widths = mgu.graded_spacing(
    turned_origin[0],
    turned_origin[0] + high[0] - low[0],
    [frame_well[0], *frame_spans[0]],
    GRADED_SMALLEST,
    GRADED_GROWTH,
    QUADTREE_SIDE,
)
turned_heights = mgu.graded_spacing(
    turned_origin[1],
    turned_origin[1] + high[1] - low[1],
    [frame_well[1], *frame_spans[1]],
    GRADED_SMALLEST,
    GRADED_GROWTH,
    QUADTREE_SIDE,
)
turned_graded_grid = mgu.structured_grid(
    turned_widths,
    turned_heights[::-1],
    *turned_origin,
    angle=TURNED_ANGLE,
    domain=BOUNDARY,
)

# the square's rectangles split as a quadtree: to level 3 at the well and
# level 2 along the stream and the fault, neighbors at most a level apart
quadtree_columns = round(SIDE / QUADTREE_SIDE)
quadtree_grid = mgu.quadtree_grid(
    [QUADTREE_SIDE] * quadtree_columns,
    [QUADTREE_SIDE] * quadtree_columns,
    features=[("point", [WELL], 3), ("line", STREAM, 2), ("line", FAULT, 2)],
)

# three layers of the square's rectangles as quadtrees, the well's cells
# split once in the middle layer and three times in the lower one, as where
# a well's screen is open to the lower layers; the cells above are split to
# keep each a level from the cells below it
quadtree_layers = mgu.stacked_layers(
    mgu.quadtree_layer_grids(
        [QUADTREE_SIDE] * quadtree_columns,
        [QUADTREE_SIDE] * quadtree_columns,
        layer_features=[[], [("point", [WELL], 1)], [("point", [WELL], 3)]],
    ),
    LAYER_TOP,
    list(LAYER_BOTTOMS),
)
quadtree_ghost_nodes = quadtree_layers.ghost_nodes()

# a mesh that is not conforming Delaunay, whose triangles on the boundary
# can have an angle over 90 degrees opposite it, as from another program;
# the vertices opposite those edges are moved onto the boundary, so their
# cells are centered on it
boundary_mesh = mgu.generate(
    square_geometry(boundary_spacing=BOUNDARY_NODES_SPACING),
    maximum_area=MAXIMUM_AREA,
    minimum_angle=MINIMUM_ANGLE,
)
moved_mesh = mgu.move_to_boundary(boundary_mesh)
boundary_grid = mgu.voronoi_grid(moved_mesh)

# holes in the square, as a model area with a quarry or an island cut out:
# two separate holes, two that overlap, one that crosses the boundary, and
# one inside another; each hole's marker identifies the cells on its edge
SQUARE_MARKER = 1
HOLES = {
    "separate": [
        ([(80.0, 220.0), (180.0, 220.0), (180.0, 320.0), (80.0, 320.0)], 2),
        (
            [
                (290.0 + 50.0 * np.cos(a), 120.0 + 50.0 * np.sin(a))
                for a in np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False)
            ],
            3,
        ),
    ],
    "overlapping": [
        ([(100.0, 110.0), (240.0, 110.0), (240.0, 250.0), (100.0, 250.0)], 2),
        ([(180.0, 180.0), (310.0, 180.0), (310.0, 300.0), (180.0, 300.0)], 3),
    ],
    "crossing": [
        ([(220.0, -60.0), (330.0, -60.0), (330.0, 120.0), (220.0, 120.0)], 2),
    ],
    "nested": [
        ([(100.0, 100.0), (300.0, 100.0), (300.0, 300.0), (100.0, 300.0)], 2),
        ([(160.0, 160.0), (240.0, 160.0), (240.0, 240.0), (160.0, 240.0)], 3),
    ],
}


# the square with each arrangement of holes
hole_geometries = {}
for name, holes in HOLES.items():
    geometry = mgu.Geometry()
    geometry.add_polygon(BOUNDARY, spacing=SPACING, marker=SQUARE_MARKER)
    for points, marker in holes:
        geometry.add_hole_polygon(points, spacing=SPACING, marker=marker)
    hole_geometries[name] = geometry


def hole_grid(geometry):
    """The Voronoi grid of a geometry, its mesh, and the warnings meshing
    gives."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        hole_mesh = mgu.generate(
            geometry,
            maximum_area=MAXIMUM_AREA,
            minimum_angle=MINIMUM_ANGLE,
            conforming_delaunay=True,
        )
    return mgu.voronoi_grid(hole_mesh), hole_mesh, [str(w.message) for w in caught]


hole_grids = {name: hole_grid(geometry) for name, geometry in hole_geometries.items()}
