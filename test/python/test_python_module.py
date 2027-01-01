"""
Tests the Python module over the C API.

Cases:
  - test_cells_sequence : cells kept as offsets and corners read by index,
                         negative index, slice, and iteration across blocks;
                         an index past the end is an IndexError.
  - test_boundary_points : without boundary points, refining adds no point on
                         a square's split boundary, and with them it does.
  - test_basin_geometries : three basins of a square, meshed from their
                         geometries without boundary points and joined, have
                         the junction and the divides' ends as cell corners,
                         and the divides derived from the shared edges give
                         the same vertices;
                         a basin a divide does not bound is an error.
  - test_balanced_submodels : METIS splits a grid's layers into three
                         submodels, none empty, keeping a fault's pairs and
                         a lake's cells together, and heavy weights keep a
                         split in two out of the middle; a count of 0, a
                         group too large, or the wrong number of weights is
                         an error; without METIS, the split is an error.
  - test_submodel_maps : with inactive cells in both submodels, a split's
                         maps from whole cells and nodes to submodel cells
                         and nodes and back agree, and gather rebuilds a
                         whole array from cell or node arrays with inactive
                         cells filled; a wrong count or size is an error.
  - test_convergence_weights : an IMS CSV file's largest-change nodes, in DISV
                         and DISU numbering, weight their cells largest and
                         the cells around them by rings, and node 0, no
                         change, is skipped; a file from two models, naming a
                         node not in the layers or blank, with no row, or
                         without the IMS columns, or a bad argument, is an
                         error; an outer file is read as an inner one.
  - test_cell_polygons : the Voronoi grid of those joined basins has each
                         cell in its basin; a cell in no polygon, or a
                         polygon of 2 points, is an error.
  - test_join          : two boxes meshed with the same seam vertices join
                         into one mesh with each seam vertex once and a
                         Voronoi grid, also within a merge distance, and no
                         meshes join into none; a seam vertex on one side
                         only is an error.
  - test_generate      : a square with a hole, a river, regions, and a well
                         meshes to the domain's area, with each region's
                         attribute and the well's area limit, keeps each
                         triangle's limit, and smoothing of each kind leaves
                         at most 2 triangles past it.
  - test_refine        : refining the mesh by area limits and a maximum angle
                         keeps its area and segments, and counts what is left.
  - test_refine_by_field : a field steep near one corner refines the mesh
                         there, keeping its area; a flat field sets no limit,
                         and a change of 0 is an error.
  - test_improve       : improving toward 90 degrees removes obtuse triangles,
                         keeps the area, and does not move the ring's center.
  - test_voronoi_smoothing : Voronoi smoothing reduces the mean centroid
                         offset, keeps the area and a valid Voronoi grid,
                         stops at the first sweep within the tolerance,
                         converges faster with the full step, adds
                         few angles over a maximum angle, leaves fewer
                         triangles over it than without one or before in a
                         mesh graded from streams, and with fix_neighbors
                         does not move the ring center's neighbors.
  - test_smoothing_keeps_delaunay : Laplacian, centroidal, and Voronoi
                         smoothing of a mesh graded away from a line keep a
                         mesh that makes a Voronoi grid.
  - test_default_ghost_node_tolerance : two cells whose centers' line is
                         tilted by 5e-11 need a ghost node at a tolerance of
                         0 and none at the default of 1e-9.
  - test_threads       : the threads set are reported, 0 is every core, and a
                         negative number is an error.
  - test_voronoi       : the Voronoi grid of a conforming Delaunay mesh has a
                         cell per vertex centered on it, covering the area,
                         in flopy's DISV form; a mesh that is not Delaunay
                         raises Error.
  - test_input_segments : a generated mesh records its input segments, and
                         refining and improving keep them.
  - test_move_to_boundary : free vertices opposite obtuse boundary triangles
                         move straight onto the boundary, keeping their
                         numbers and the area, and the Voronoi grid is
                         built; a fixed one is an error.
  - test_write_disv    : a grid written with two layers has its dimensions,
                         vertices, and cells, with top, botm, and idomain as
                         given, every cell active without idomain, from a
                         grid of either kind of cells; a bad top raises
                         ValueError and a bad path Error, leaving no file.
  - test_grid_from_modelgrid : a Voronoi grid written to DISV files by FloPy
                         and loaded again, and the same arrays given
                         directly, from 0 or 1 and with the vertices out of
                         order, and FloPy's UnstructuredGrid of it, give its
                         cells and centers,
                         and with a ghost-node tolerance of 1e-4 no ghost
                         nodes, which the rounded coordinates otherwise
                         give, nor do its two submodels' exchanges, which
                         without it have some; moved and turned by FloPy,
                         its centers stay in their cells; a
                         quadtree keeps its ghost nodes; a rotated DIS grid gives
                         FloPy's cell centers and splits into two
                         submodels; a DISU grid without cell vertices, a
                         bad cell2d row,
                         vertices or cells out of numbering, a vertex
                         number not listed, a DISU grid without
                         centers, or another
                         object is an error.
  - test_triangle_grid : a triangle grid has a cell per triangle with its
                         attributes; a bad center raises ValueError.
  - test_hybrid_grid   : the river's vertices, and those near it, get Voronoi
                         cells centered on them, the rest of the square is
                         covered once by cells from the triangles, and the
                         Voronoi and triangle grids mark every cell around a
                         vertex or none; a bad center or vertex raises.
  - test_cells         : the river's cells in a Voronoi grid, in order, sum to
                         its length, the boundary's cells, with the hole's,
                         sum to their length, and the ring's center is in the
                         cell centered on it, a point outside in none; a grid
                         with a bad cell raises Error. In a triangle grid,
                         with both_sides, each part of the river is in the two
                         triangles along it, marked shared.
  - test_face_line_and_polygon : a fault and a lake added as face features lie
                         on Voronoi faces, so every part of each is shared by
                         two cells, the HFB's barrier pairs; no spacing is
                         an error.
  - test_smoothing_face_corners : 100 passes of Voronoi smoothing with the
                         full step keep a face polygon's corners and a face
                         line's ends and bend on cell corners, so the cells
                         inside the polygon fill it, and with either step the
                         whole line stays on faces.
  - test_face_line_junction : three face lines that share an end, as three
                         zones meet, each lie on faces for their whole
                         length, shared by the cells on either side, and so
                         does a short line between two junctions; lines
                         that meet under 50 degrees apart, or a line too
                         short for its two junctions, raise Error.
  - test_barrier_pairs : the pairs of triangles, and of a hybrid grid's
                         cells, a fault separates are on its left and right,
                         in order along it; in layers only
                         active cells are paired, with FloPy's HFB data for
                         DISV and DISU and a hydchr for each pair; a line
                         through Voronoi centers raises Error.
  - test_warnings      : a line outside the square warns from generate, at
                         the caller's line, and from cells_along_line and
                         barrier_pairs; a line inside warns of nothing, and
                         a warning raised as an error still frees the mesh.
  - test_grid_quality  : the Voronoi grid's connections are perpendicular to
                         their faces and a triangle grid's on centroids are
                         not; the area ratios are at least 1, the cells'
                         largest values are over their own connections, and
                         a cell with none is nan; values of the wrong length
                         raise ValueError.
  - test_connections   : the Voronoi grid's connections are symmetric, each
                         face bisecting the line between its centers, and an
                         interior cell's area follows from them; circumcenters
                         outside their triangles raise Error, and a grid with
                         no cells has no connections.
  - test_split_layers  : a triangle grid split toward one corner has parts
                         that tile it, layers split to different levels get
                         their tops from the bottoms above, connect part to
                         whole in DISU, give flopy's DISU arguments, and have
                         vertical ghost nodes; split and layered cells keep
                         their triangle or vertex and attributes, a grid
                         with no sources splits, and sources of the wrong
                         length raise ValueError; Voronoi grids of a mesh and
                         its refinement layer by the area they share, with no
                         ghost node left out, and through a thin layer that
                         passes flow through; mixing kinds, levels on a
                         Voronoi cell, and values of the wrong size raise
                         errors.
  - test_rotated_grids : structured and quadtree grids turned with angle,
                         given the domain, holes, and features turned alike,
                         are the grids unturned, turned about the origin,
                         exactly for 90 degrees; an angle that is not finite
                         raises ValueError, and no angle leaves the domain
                         as given; exchangedata(angrot=) gives the angles
                         along the rows of turned DIS submodels.
  - test_structured_and_merged : a structured grid's rectangles and triangles
                         tile it, numbered from the top row; a domain keeps
                         the rectangles centered in it, holes left out, and
                         a domain holding none raises Error; a quadtree
                         splits at a point to its level and keeps the cells
                         centered in a domain; quadtrees by layer stay a
                         level apart vertically and stack for DISU, and a flat list of
                         features for them raises ValueError; graded spacing
                         fill the extent from the
                         smallest, grow by at most the growth, and warn above
                         1.5; a hole selected
                         out of it, filled with a finer grid and merged, gives
                         connected cells, the rectangles taking the finer
                         grid's corners on their sides.
  - test_geojson_and_vtk : a grid's GeoJSON has a closed counterclockwise
                         polygon for each cell with its properties and
                         values; the VTK file of layers, of one grid or their
                         own, has a prism for each DISU node whose faces
                         enclose its area times its thickness, with values
                         given for each node or each layer cell.
  - test_layers        : elevations at the mesh's vertices give each cell's
                         value; top, botm, and idomain are taken as numbers,
                         values for each layer, or values for each cell, and
                         a minimum thickness makes thin cells pass-through;
                         the DISU nodes and connections match the layers,
                         and the arguments for FloPy hold the arrays;
                         crossing bottoms raise Error and bad shapes
                         ValueError.
  - test_full_connectivity : full connectivity joins overlapping cells across
                         faces with IHC 2, skipping others; a barrier covers
                         each of them across its face, and submodels exchange
                         them; misuse is an error.
  - test_fault_pairs   : a dipping fault pairs the cells across it in each
                         layer and above and below where it crosses a layer
                         bottom, ends at its traces, and is a vertical barrier
                         where its traces are; reversed traces swap the
                         sides, and a bent trace changes the dip along the
                         fault; pairs between layers need DISU, and bad
                         traces or a center on the fault are an error.
  - test_layers_with_elevations : new elevations give the layers built with
                         them, with the given idomain and minimum thickness:
                         a thinned cell passes through and the first
                         elevations restore it; another layer count raises
                         ValueError.
  - test_layer_cells   : points with elevations are in the layer that holds
                         them, with their DISU node, or -1 above the top or
                         outside; a well through a column has a part in each
                         layer, an inactive one without a node, and a
                         sloping line's parts follow it without gaps, each
                         in the cell and layer of its middle;
                         their DISV and DISU cellids are zero or one based,
                         None without a cell or node; points without z and
                         another discretization raise ValueError.
  - test_ghost_nodes   : a Voronoi grid has no ghost nodes; a triangle grid on
                         centroids has them, in the layer of their
                         connection and in active cells, with their DISV and
                         DISU gncdata zero or one based; another
                         discretization raises ValueError.
  - test_shapes        : arrays of the wrong shape, length, or range, and
                         values too large for an int, raise ValueError before
                         the library reads them.
  - test_points_are_copied : changing a list after adding it does not change
                         the mesh.
  - test_version       : the versions of modflow-grid-utils, Triangle, and its
                         release are returned.
  - test_error         : the library's reason is raised as Error.
  - test_geometry_identity : geometries compare by identity and hash, so
                         they can be dictionary keys.
  - test_geometry_values : a hole, region, or ring value that is not a
                         number, and an infinite count, raise ValueError when
                         added.
  - test_grid_handles_freed : a grid whose vertex_cells cannot be converted,
                         and a bad grid after a good one in voronoi_layers,
                         raise ValueError and free the grids made.
"""

import dataclasses
import itertools
import warnings

import mgu
import numpy as np
import pytest


def square_geometry():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (10, 0), (10, 10), (0, 10)], marker=1)
    geometry.add_hole_polygon([(6, 6), (8, 6), (8, 8), (6, 8)])
    # a river from side to side, with a region on each side
    geometry.add_line([(0, 3), (5, 4), (10, 3)], spacing=0.5, marker=2)
    geometry.add_region(1, 1, attribute=1)
    geometry.add_region(1, 9, attribute=2)
    geometry.add_ring(3, 7, radius=0.5, point_count=12, attribute=3, area_limit=0.01)
    return geometry


def test_generate():
    mesh = mgu.generate(square_geometry(), maximum_area=0.5, minimum_angle=25)
    areas = mesh.triangle_areas()
    assert areas.min() > 0.0
    assert areas.max() <= 0.5 + 1e-12
    assert areas.sum() == pytest.approx(96.0)
    assert set(np.unique(mesh.attributes[:, 0])) == {1.0, 2.0, 3.0}
    assert areas[mesh.attributes[:, 0] == 3.0].max() <= 0.01 + 1e-12
    assert set(np.unique(mesh.segment_markers)) >= {1, 2}
    assert mesh.neighbors.shape == mesh.triangles.shape
    # each triangle keeps its limit, the ring's or the maximum area, and
    # smoothing keeps it; only the last flips, which keep the mesh Delaunay,
    # may leave a triangle past it (without the limits, Laplacian smoothing
    # leaves 11)
    ring = mesh.attributes[:, 0] == 3.0
    np.testing.assert_array_equal(mesh.area_limits, np.where(ring, 0.01, 0.5))
    for smoothing in ("laplacian", "centroidal", "voronoi"):
        smoothed = mgu.improve(mesh, smoothing=smoothing)
        over = smoothed.triangle_areas() > smoothed.area_limits + 1e-12
        assert np.count_nonzero(over) <= 2


def test_refine_by_field():
    mesh = mgu.generate(square_geometry(), minimum_angle=25)

    def field(points):
        # a cone of drawdown around the origin, as of a well there
        return 10.0 + np.log(np.hypot(*points.T) + 0.5)

    limits = mgu.field_area_limits(mesh, field(mesh.vertices), 0.1, minimum_area=0.01)
    assert limits.shape == (len(mesh.triangles),)
    assert (limits >= 0.01).all()
    refined = mgu.refine_by_field(mesh, field(mesh.vertices), 0.1, minimum_area=0.01)
    assert len(refined.triangles) > len(mesh.triangles)
    assert refined.triangle_areas().sum() == pytest.approx(96.0)
    centers = refined.vertices[refined.triangles].mean(axis=1)
    near = np.hypot(*centers.T) < 1.0
    assert (
        refined.triangle_areas()[near].mean()
        < 0.25 * refined.triangle_areas()[~near].mean()
    )
    # a flat field keeps the mesh's own limits, those of its regions
    flat = mgu.field_area_limits(mesh, np.ones(len(mesh.vertices)), 0.1)
    np.testing.assert_array_equal(flat, mesh.area_limits)
    with pytest.raises(mgu.Error, match="the change is 0"):
        mgu.field_area_limits(mesh, field(mesh.vertices), 0.0)


def test_refine():
    mesh = mgu.generate(square_geometry(), minimum_angle=25)
    mesh.area_limits = np.where(mesh.attributes[:, 0] == 1.0, 0.05, 0.0)
    refined = mgu.refine(mesh, minimum_angle=25, maximum_angle=100)
    areas = refined.triangle_areas()
    assert areas.sum() == pytest.approx(96.0)
    assert areas[refined.attributes[:, 0] == 1.0].max() <= 0.05 + 1e-12
    assert len(refined.segments) > len(mesh.segments)
    assert mgu.count_angles_over(refined, 100) == (refined.largest_angles() > 100).sum()


def test_version():
    utils, triangle, release = mgu.version()
    assert utils.count(".") == 2
    assert triangle == "1.6"
    assert release.startswith("1.6.")


def test_improve():
    mesh = mgu.generate(square_geometry(), minimum_angle=25)
    refined = mgu.refine(mesh, minimum_angle=25, maximum_angle=100)
    improved = mgu.improve(refined, maximum_angle=90)
    assert improved.triangle_areas().sum() == pytest.approx(96.0)
    assert mgu.count_angles_over(improved, 90) < mgu.count_angles_over(refined, 90)
    # the ring's center, a fixed vertex, does not move
    assert len(mesh.fixed_vertices) == 1
    np.testing.assert_array_equal(improved.fixed_vertices, refined.fixed_vertices)
    center = refined.vertices[refined.fixed_vertices[0]]
    np.testing.assert_array_equal(improved.vertices[improved.fixed_vertices[0]], center)
    with pytest.raises(ValueError, match="smoothing must be"):
        mgu.improve(refined, smoothing="other")


def test_voronoi_smoothing():
    mesh = mgu.generate(square_geometry(), minimum_angle=25, conforming_delaunay=True)
    before = mgu.centroid_offsets(mesh)
    smoothed = mgu.improve(mesh, smoothing="voronoi", iterations=30, tolerance=0.0)
    after = mgu.centroid_offsets(smoothed)
    assert after[0] < 0.8 * before[0]
    assert smoothed.triangle_areas().sum() == pytest.approx(96.0)
    # the mesh still makes a Voronoi grid, and a looser tolerance stops sooner
    assert len(mgu.voronoi_grid(smoothed).cells) == len(smoothed.vertices)
    # a loose tolerance stops at the first sweep that reaches it
    tolerance = 0.9 * before[0]
    loose = mgu.improve(mesh, smoothing="voronoi", tolerance=tolerance)
    sweeps = [
        n
        for n in range(31)
        if np.array_equal(
            mgu.improve(
                mesh, smoothing="voronoi", iterations=n, tolerance=0.0
            ).vertices,
            loose.vertices,
        )
    ]
    assert sweeps and 0 < sweeps[0] < 30
    # the full step converges faster, and a damping out of range is an error
    full = mgu.improve(mesh, smoothing="voronoi", iterations=5, damping=1.0)
    damped = mgu.improve(mesh, smoothing="voronoi", iterations=5, tolerance=0.0)
    assert mgu.centroid_offsets(full)[0] < mgu.centroid_offsets(damped)[0]
    assert len(mgu.voronoi_grid(full).cells) == len(full.vertices)
    for damping in (0.0, 1.5, float("nan")):
        with pytest.raises(mgu.Error, match="the damping is"):
            mgu.improve(mesh, smoothing="voronoi", damping=damping)
    # with a maximum angle, each move keeps the angles around its vertex, so
    # only the flips after it can add an obtuse triangle, which is rare
    improved = mgu.improve(mesh, maximum_angle=90)
    kept = mgu.improve(
        improved, smoothing="voronoi", maximum_angle=90, iterations=30, tolerance=0.0
    )
    assert mgu.count_angles_over(kept, 90) <= 1.1 * mgu.count_angles_over(improved, 90)
    assert mgu.centroid_offsets(kept)[0] < mgu.centroid_offsets(improved)[0]
    # with a maximum angle, fewer triangles end over it than without one,
    # in a mesh graded from streams, a hole, and wells
    graded = mgu.Geometry()
    graded.add_polygon(
        [(0, 0), (2000, 0), (2000, 1500), (0, 1500)], spacing=80.0, marker=1
    )
    graded.add_hole_polygon(
        [(1400, 1000), (1600, 1000), (1600, 1200), (1400, 1200)],
        spacing=80.0,
        marker=1,
    )
    graded.add_line([(100, 1400), (800, 900), (1200, 300)], spacing=30.0, marker=3)
    graded.add_line([(1900, 1400), (1700, 700), (1200, 300)], spacing=30.0, marker=3)
    graded.add_points([(500, 400), (1000, 1000)])
    streams = mgu.generate(
        graded, maximum_area=8000, minimum_angle=30, conforming_delaunay=True
    )
    free = mgu.improve(streams, smoothing="voronoi")
    limited = mgu.improve(streams, smoothing="voronoi", maximum_angle=100)
    assert mgu.count_angles_over(limited, 100) < mgu.count_angles_over(free, 100)
    assert mgu.count_angles_over(limited, 100) < mgu.count_angles_over(streams, 100)
    assert len(mgu.voronoi_grid(limited).cells) == len(limited.vertices)
    # the ring's center and, with fix_neighbors, its neighbors stay
    fixed = mgu.improve(mesh, smoothing="voronoi", iterations=30, fix_neighbors=True)
    center = mesh.fixed_vertices[0]
    beside = np.unique(mesh.triangles[(mesh.triangles == center).any(axis=1)])
    np.testing.assert_array_equal(fixed.vertices[beside], mesh.vertices[beside])
    assert not np.array_equal(smoothed.vertices[beside], mesh.vertices[beside])


def test_smoothing_keeps_delaunay():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (0, 1000), (1000, 1000), (1000, 0)], spacing=100.0)
    geometry.add_line([(500, 200), (500, 800)], spacing=20.0, marker=10)
    mesh = mgu.generate(
        geometry, maximum_area=1e4, minimum_angle=30, conforming_delaunay=True
    )
    # triangles 20 wide at the line, growing to 100 away from it
    centers = mesh.vertices[mesh.triangles].mean(axis=1)
    distance = np.hypot(
        centers[:, 0] - 500.0, np.clip(centers[:, 1], 200.0, 800.0) - centers[:, 1]
    )
    size = np.minimum(20.0 + 0.25 * distance, 100.0)
    limits = np.sqrt(3.0) / 4.0 * size**2
    mesh = mgu.refine(
        dataclasses.replace(mesh, area_limits=limits),
        minimum_angle=30,
        conforming_delaunay=True,
    )
    for smoothing in ("laplacian", "centroidal", "voronoi"):
        smoothed = mgu.improve(mesh, smoothing=smoothing)
        assert len(mgu.voronoi_grid(smoothed).cells) == len(smoothed.vertices)


def test_default_ghost_node_tolerance():
    # two cells 100 long and 1 wide; the second center is 5e-9 off the
    # first's row, a tilt of 5e-11 that is 5 times 1e-9 of the face's width
    vertices = [
        [0, 0, 1],
        [1, 100, 1],
        [2, 200, 1],
        [3, 200, 0],
        [4, 100, 0],
        [5, 0, 0],
    ]
    cell2d = [[0, 50.0, 0.5, 4, 0, 1, 4, 5], [1, 150.0, 0.5 + 5e-9, 4, 1, 2, 3, 4]]
    grid = mgu.grid_from_arrays(vertices, cell2d)
    # the face needs a ghost node at 0, left out with no cells to interpolate
    exact = mgu.grid_layers(grid, 1.0, [0.0], ghost_node_tolerance=0.0).ghost_nodes()
    assert len(exact.cells) + exact.left_out == 1
    layers = mgu.grid_layers(grid, 1.0, [0.0])
    assert layers.ghost_node_tolerance == 1e-9
    ghost = layers.ghost_nodes()
    assert len(ghost.cells) == ghost.left_out == 0


def test_threads():
    mgu.set_threads(2)
    assert mgu.threads() == 2
    mgu.set_threads(0)
    assert mgu.threads() >= 1
    with pytest.raises(mgu.Error, match="the threads are -1"):
        mgu.set_threads(-1)


def cell_areas(grid):
    """The area of each cell, positive for clockwise corners."""
    areas = []
    for cell in grid.cells:
        x, y = grid.vertices[cell].T
        areas.append(0.5 * (np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1))))
    return np.array(areas)


def test_voronoi():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    assert len(grid.cells) == len(mesh.vertices)
    np.testing.assert_array_equal(grid.sources, np.arange(len(mesh.vertices)))
    np.testing.assert_array_equal(grid.centers, mesh.vertices)
    areas = cell_areas(grid)
    assert (areas > 0).all()
    assert areas.sum() == pytest.approx(96.0)
    assert grid.attributes.shape == (len(grid.cells), 1)
    assert set(np.unique(grid.attributes)) == {1.0, 2.0, 3.0}
    vertices = grid.disv_vertices()
    cell2d = grid.disv_cell2d()
    assert vertices[0] == [0, *grid.vertices[0].tolist()]
    assert cell2d[0][:4] == [0, *grid.centers[0].tolist(), len(grid.cells[0])]
    assert cell2d[0][4:] == grid.cells[0].tolist()
    obtuse = mgu.Mesh(
        np.array([(0.0, 0.0), (2.0, 0.0), (1.0, 0.2)]), np.array([(0, 1, 2)])
    )
    with pytest.raises(mgu.Error, match="over 90"):
        mgu.voronoi_grid(obtuse)


def test_input_segments():
    mesh = mgu.generate(square_geometry(), maximum_area=0.5, minimum_angle=25)
    given = mesh.input_segments
    # the river's first segment runs from (0, 3) east, as digitized, and
    # none runs back into it
    start = np.flatnonzero((mesh.vertices == (0.0, 3.0)).all(axis=1))[0]
    east = mesh.vertices[given[:, 1], 0] > 0.0
    assert ((given[:, 0] == start) & east).sum() == 1
    assert not ((given[:, 1] == start) & (mesh.vertices[given[:, 0], 0] > 0.0)).any()
    refined = mgu.refine(mesh, maximum_area=0.1)
    np.testing.assert_array_equal(refined.input_segments, given)
    np.testing.assert_array_equal(mgu.improve(mesh).input_segments, given)


def test_move_to_boundary():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (60, 0), (60, 40), (0, 40)], spacing=30.0)
    geometry.add_points([(15, 11), (44, 9), (30, 18), (15, 24), (45, 24)])
    mesh = mgu.generate(geometry, boundary_points=False)
    # the points are wells, which stay
    with pytest.raises(mgu.Error, match="is fixed, so it cannot move"):
        mgu.move_to_boundary(mesh)
    free = dataclasses.replace(mesh, fixed_vertices=np.zeros(0, dtype=np.int32))
    with pytest.raises(mgu.Error, match="over 90"):
        mgu.voronoi_grid(free)
    moved = mgu.move_to_boundary(free)
    assert len(moved.vertices) == len(free.vertices)
    shifted = np.flatnonzero((moved.vertices != free.vertices).any(axis=1))
    np.testing.assert_array_equal(moved.vertices[shifted], [(15.0, 0.0), (44.0, 0.0)])
    grid = mgu.voronoi_grid(moved)
    assert cell_areas(grid).sum() == pytest.approx(2400.0)


def test_write_disv(tmp_path):
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    count = len(grid.cells)
    path = tmp_path / "square.disv"
    mgu.write_disv(path, grid, 10.0, [0.0, np.linspace(-5.0, -4.0, count)], [1, 0])
    text = path.read_text()
    assert f"NLAY 2\n  NCPL {count}\n  NVERT {len(grid.vertices)}\n" in text
    assert "TOP\n    CONSTANT 10\n" in text
    assert "BOTM LAYERED\n    CONSTANT 0\n    INTERNAL\n      -5 " in text
    assert "IDOMAIN LAYERED\n    CONSTANT 1\n    CONSTANT 0\n" in text
    cell2d = text.split("BEGIN CELL2D\n")[1].split("END CELL2D")[0].splitlines()
    assert len(cell2d) == count
    first = cell2d[0].split()
    assert int(first[0]) == 1 and int(first[3]) == len(grid.cells[0])
    assert [int(v) - 1 for v in first[4:]] == grid.cells[0].tolist()
    # a grid of a list of cells, as a caller builds it, without idomain
    listed = mgu.Grid(
        grid.vertices, list(grid.cells), grid.centers, grid.sources, grid.attributes
    )
    mgu.write_disv(path, listed, 10.0, 0.0)
    assert "IDOMAIN LAYERED\n    CONSTANT 1\nEND GRIDDATA" in path.read_text()
    with pytest.raises(ValueError):
        mgu.write_disv(path, grid, np.zeros(count + 1), 0.0)
    missing = tmp_path / "missing" / "square.disv"
    with pytest.raises(mgu.Error, match="could not be opened"):
        mgu.write_disv(missing, grid, 10.0, 0.0)
    assert not missing.parent.exists()


def test_grid_from_modelgrid(tmp_path):
    flopy = pytest.importorskip("flopy")
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    voronoi = mgu.voronoi_grid(mesh)
    count = len(voronoi.cells)
    vertices = [[i, x, y] for i, (x, y) in enumerate(voronoi.vertices)]
    cell2d = [
        [i, *voronoi.centers[i], len(cell), *cell]
        for i, cell in enumerate(voronoi.cells)
    ]
    simulation = flopy.mf6.MFSimulation(sim_ws=tmp_path)
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(simulation)
    model = flopy.mf6.ModflowGwf(simulation, modelname="square")
    flopy.mf6.ModflowGwfdisv(
        model,
        nlay=1,
        ncpl=count,
        nvert=len(vertices),
        top=1.0,
        botm=[0.0],
        vertices=vertices,
        cell2d=cell2d,
    )
    simulation.write_simulation(silent=True)
    loaded = flopy.mf6.MFSimulation.load(sim_ws=tmp_path, verbosity_level=0)
    modelgrid = loaded.get_model("square").modelgrid
    one_based = [[row[0] + 1, *row[1:4], *(np.asarray(row[4:]) + 1)] for row in cell2d]
    shuffled = [[i + 1, x, y] for i, x, y in vertices][::-1]
    moved = flopy.discretization.VertexGrid(
        vertices=vertices, cell2d=cell2d, xoff=100.0, yoff=50.0, angrot=30.0
    )
    unstructured = flopy.discretization.UnstructuredGrid(
        vertices=vertices,
        iverts=[list(cell) for cell in voronoi.cells],
        xcenters=voronoi.centers[:, 0],
        ycenters=voronoi.centers[:, 1],
        ncpl=[count],
    )
    for grid in (
        mgu.grid_from_modelgrid(modelgrid),
        mgu.grid_from_modelgrid(unstructured),
        mgu.grid_from_arrays(vertices, cell2d),
        mgu.grid_from_arrays(shuffled, one_based, one_based=True),
    ):
        assert len(grid.cells) == count
        for cell, expected in zip(grid.cells, voronoi.cells, strict=True):
            np.testing.assert_allclose(
                grid.vertices[cell], voronoi.vertices[expected], atol=1e-9
            )
        np.testing.assert_allclose(grid.centers, voronoi.centers, atol=1e-9)
    grid = mgu.grid_from_modelgrid(modelgrid)
    read = mgu.grid_layers(grid, 1.0, [0.0])
    assert len(read.ghost_nodes().cells) > 0
    read = mgu.grid_layers(grid, 1.0, [0.0], ghost_node_tolerance=1e-4)
    assert len(read.ghost_nodes().cells) == read.ghost_nodes().left_out == 0
    assert read.with_elevations(2.0, [0.0]).ghost_node_tolerance == 1e-4
    if mgu.has_metis():
        submodels = read.split(read.balanced_submodels(2))
        assert submodels.exchanges
        assert all(m.ghost_node_tolerance == 1e-4 for m in submodels.models)
        assert all(
            len(m.ghost_nodes().cells) == m.ghost_nodes().left_out == 0
            for m in submodels.models
        )
        assert all(
            not np.any([row[-2:] for row in e.gncdata()]) for e in submodels.exchanges
        )
        rounded = mgu.grid_layers(grid, 1.0, [0.0])
        split = rounded.split(read.balanced_submodels(2))
        assert any(np.any([row[-2:] for row in e.gncdata()]) for e in split.exchanges)
    built = mgu.quadtree_grid(
        [2.0] * 4, [2.0] * 4, features=[("point", [(3.0, 3.0)], 2)]
    )
    quadtree = mgu.grid_from_arrays(
        [[i, x, y] for i, (x, y) in enumerate(built.vertices)],
        [
            [i, *built.centers[i], len(cell), *cell]
            for i, cell in enumerate(built.cells)
        ],
    )
    assert (
        len(
            mgu.grid_layers(quadtree, 1.0, [0.0], ghost_node_tolerance=1e-4)
            .ghost_nodes()
            .cells
        )
        == len(mgu.grid_layers(quadtree, 1.0, [0.0]).ghost_nodes().cells)
        > 0
    )
    with pytest.raises(mgu.Error):
        mgu.grid_layers(grid, 1.0, [0.0], ghost_node_tolerance=1.0)

    # moved and turned, as FloPy places a grid, the cells keep their shapes
    # and their centers stay inside them
    turned = mgu.grid_from_modelgrid(moved)
    np.testing.assert_allclose(
        turned.centers,
        np.column_stack((moved.xcellcenters, moved.ycellcenters)),
        atol=1e-9,
    )
    assert np.all(mgu.cells_at_points(turned, turned.centers) == np.arange(count))
    structured = flopy.discretization.StructuredGrid(
        delr=np.array([10.0, 20.0, 30.0, 20.0]),
        delc=np.array([5.0, 15.0, 10.0]),
        xoff=100.0,
        yoff=50.0,
        angrot=30.0,
    )
    grid = mgu.grid_from_modelgrid(structured)
    np.testing.assert_allclose(
        grid.centers,
        np.column_stack(
            (structured.xcellcenters.ravel(), structured.ycellcenters.ravel())
        ),
        atol=1e-9,
    )
    if mgu.has_metis():
        layers = mgu.grid_layers(grid, 1.0, [0.0])
        submodels = layers.split(layers.balanced_submodels(2))
        assert sorted(np.concatenate(submodels.cells).tolist()) == list(range(12))

    no_vertices = flopy.discretization.UnstructuredGrid(
        ncpl=[4], top=np.ones(4), botm=np.zeros(4)
    )
    with pytest.raises(ValueError):
        mgu.grid_from_modelgrid(no_vertices)
    with pytest.raises(ValueError):
        mgu.grid_from_arrays(vertices, [[0, 0.5, 0.5, 4, 0, 1, 2]])
    with pytest.raises(ValueError):
        mgu.grid_from_arrays(vertices[1:], cell2d)
    for corner in (-1, len(vertices), 1.5):
        with pytest.raises(ValueError):
            mgu.grid_from_arrays(vertices, [[0, 0.5, 0.5, 3, 0, 1, corner]])
    with pytest.raises(ValueError):
        mgu.grid_from_modelgrid(
            flopy.discretization.UnstructuredGrid(
                vertices=vertices,
                iverts=[list(cell) for cell in voronoi.cells],
                ncpl=[count],
            )
        )
    with pytest.raises(ValueError):
        mgu.grid_from_arrays(vertices, cell2d[::-1])
    with pytest.raises(ValueError):
        mgu.grid_from_modelgrid(voronoi)


def test_triangle_grid():
    mesh = mgu.generate(square_geometry(), maximum_area=0.5, minimum_angle=25)
    for center in ("centroid", "circumcenter"):
        grid = mgu.triangle_grid(mesh, center=center)
        assert len(grid.cells) == len(mesh.triangles)
        assert cell_areas(grid).sum() == pytest.approx(96.0)
        np.testing.assert_array_equal(grid.attributes, mesh.attributes)
    centroids = mesh.vertices[mesh.triangles].mean(axis=1)
    np.testing.assert_allclose(mgu.triangle_grid(mesh).centers, centroids)
    with pytest.raises(ValueError, match="center must be"):
        mgu.triangle_grid(mesh, center="other")


def test_hybrid_grid():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    river = mgu.feature_vertices(mesh, [2])
    near = mgu.feature_vertices(mesh, [2], distance=0.5)
    assert len(river) > 0
    assert set(river) < set(near)
    grid = mgu.hybrid_grid(mesh, near)
    assert grid.vertex_cells.dtype == bool
    sources = grid.sources[grid.vertex_cells]
    assert set(near) <= set(sources)
    for vertex in near:
        cell = np.flatnonzero(grid.vertex_cells & (grid.sources == vertex))[0]
        np.testing.assert_array_equal(grid.centers[cell], mesh.vertices[vertex])
    np.testing.assert_allclose(
        cell_areas(grid).sum(), cell_areas(mgu.voronoi_grid(mesh)).sum()
    )
    mgu.cell_connections(grid)
    assert mgu.voronoi_grid(mesh).vertex_cells.all()
    assert not mgu.triangle_grid(mesh).vertex_cells.any()
    with pytest.raises(ValueError, match="center must be"):
        mgu.hybrid_grid(mesh, near, center="middle")
    with pytest.raises(mgu.Error, match="is not in the mesh"):
        mgu.hybrid_grid(mesh, [len(mesh.vertices)])


def test_cells():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    river = [(0, 3), (5, 4), (10, 3)]
    along = mgu.cells_along_line(grid, river)
    assert along.lengths.sum() == pytest.approx(2 * np.hypot(5, 1))
    np.testing.assert_allclose(along.starts[1:], (along.starts + along.lengths)[:-1])
    assert (along.cells[1:] != along.cells[:-1]).all()
    # the outer boundary (40) and the hole (8) both have marker 1
    boundary = mgu.cells_on_segments(grid, mesh, 1)
    assert boundary.lengths.sum() == pytest.approx(48.0)
    assert len(np.unique(boundary.cells)) == len(boundary.cells)
    bad = mgu.Grid(grid.vertices, [np.array([0, 1])], grid.centers[:1], None, None)
    with pytest.raises(mgu.Error, match="cell 0 has 2 corners"):
        mgu.cells_along_line(bad, river)
    # the ring's center is a vertex of the mesh, so in its own cell
    center = mesh.vertices[mesh.fixed_vertices[0]]
    with pytest.warns(mgu.MguWarning, match=r"point 1 at \(20, 20\)"):
        cells = mgu.cells_at_points(grid, [center, (20.0, 20.0)])
    np.testing.assert_array_equal(grid.centers[cells[0]], center)
    assert cells[1] == -1
    centerless = mgu.Grid(grid.vertices, grid.cells, grid.centers[:1], None, None)
    with pytest.raises(ValueError, match="centers has 1 rows"):
        mgu.cells_along_line(centerless, river)
    assert not along.shared.any()
    # the river is on the triangles' edges, so each part is shared by two
    triangles = mgu.triangle_grid(mesh, "centroid")
    one = mgu.cells_along_line(triangles, river)
    both = mgu.cells_along_line(triangles, river, both_sides=True)
    assert not one.shared.any()
    assert both.shared.all()
    assert both.lengths.sum() == pytest.approx(2 * one.lengths.sum())
    np.testing.assert_array_equal(both.cells[0::2], one.cells)
    assert (both.cells[0::2] != both.cells[1::2]).all()
    np.testing.assert_array_equal(both.starts[0::2], both.starts[1::2])
    np.testing.assert_array_equal(both.lengths[0::2], one.lengths)
    np.testing.assert_array_equal(both.lengths[1::2], one.lengths)
    on_river = mgu.cells_on_segments(triangles, mesh, 2, both_sides=True)
    assert on_river.shared.all()
    assert on_river.lengths.sum() == pytest.approx(4 * np.hypot(5, 1))


def test_face_line_and_polygon():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (1000, 0), (1000, 600), (0, 600)], spacing=50)
    fault = [(100, 100), (500, 250), (900, 500)]
    lake = [(100, 350), (300, 350), (300, 500), (150, 550)]
    geometry.add_face_line(fault, 20)
    geometry.add_face_polygon(lake, 20)
    mesh = mgu.generate(
        geometry, maximum_area=2000, minimum_angle=28, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    # the fault is on faces, so each part of it is shared by the cells on
    # either side, an HFB's pairs, and they cover its length twice
    parts = mgu.cells_along_line(grid, fault, both_sides=True)
    assert parts.shared.all()
    assert parts.lengths.sum() == pytest.approx(
        2 * (np.hypot(400, 150) + np.hypot(400, 250))
    )
    # the lake's shore is on faces, so no cell has its center on one side
    # and part of its area on the other
    shore = mgu.cells_along_line(grid, lake + lake[:1], both_sides=True)
    assert shore.shared.all()
    perimeter = sum(
        np.hypot(*np.subtract(lake[(i + 1) % 4], lake[i])) for i in range(4)
    )
    assert shore.lengths.sum() == pytest.approx(2 * perimeter)
    # the HFB's pairs along the fault are those cells, left then right
    pairs = mgu.barrier_pairs(grid, fault)
    assert pairs.cells.tolist() == parts.cells.reshape(-1, 2).tolist()
    with pytest.raises(mgu.Error, match="face line 0 has a spacing of 0"):
        bad = mgu.Geometry()
        bad.add_polygon([(0, 0), (10, 0), (10, 10)])
        bad.add_face_line([(1, 1), (5, 5)], 0)
        mgu.generate(bad)


def test_smoothing_face_corners():
    def smoothed_grid(geometry, damping=1.0):
        mesh = mgu.generate(
            geometry, maximum_area=30, minimum_angle=30, conforming_delaunay=True
        )
        return mgu.voronoi_grid(
            mgu.improve(
                mesh,
                smoothing="voronoi",
                iterations=100,
                tolerance=0.0,
                damping=damping,
            )
        )

    def on_corners(grid, points):
        for point in points:
            assert np.hypot(*(grid.vertices - point).T).min() < 1e-6

    outer = [(20, 240), (140, 240), (140, 360), (20, 360)]
    hole = [(40, 260), (120, 260), (120, 340), (40, 340)]
    geometry = mgu.Geometry()
    geometry.add_polygon(outer, spacing=10)
    geometry.add_face_polygon(hole, 10)
    grid = smoothed_grid(geometry)
    on_corners(grid, hole)
    area = 0.0
    for cell, polygon in zip(grid.cells, mgu.cell_polygons(grid, [hole, outer])):
        if polygon == 0:
            x, y = grid.vertices[cell].T
            area += 0.5 * abs((x * np.roll(y, -1) - np.roll(x, -1) * y).sum())
    assert area == pytest.approx(6400.0)
    line = [(30, 40), (70, 80), (120, 60)]
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (150, 0), (150, 120), (0, 120)], spacing=10)
    geometry.add_face_line(line, 8)
    for damping in (1.0, 0.2):
        grid = smoothed_grid(geometry, damping)
        on_corners(grid, line)
        # the whole line is on faces, shared by the cells on either side
        parts = mgu.cells_along_line(grid, line, both_sides=True)
        assert parts.shared.all()
        assert parts.lengths.sum() == pytest.approx(
            2 * (np.hypot(40, 40) + np.hypot(50, 20))
        )


def test_face_line_junction():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (1000, 0), (1000, 600), (0, 600)], spacing=50)
    lines = [
        [(500, 300), (500, 550)],
        [(500, 300), (250, 150)],
        [(750, 150), (500, 300)],
    ]
    for line in lines:
        geometry.add_face_line(line, 20)
    mesh = mgu.generate(
        geometry, maximum_area=2000, minimum_angle=28, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    for line in lines:
        parts = mgu.cells_along_line(grid, line, both_sides=True)
        assert parts.shared.all()
        assert parts.lengths.sum() == pytest.approx(
            2 * np.hypot(*np.subtract(line[1], line[0]))
        )
    # a line three spacings long between two junctions, and one too short
    for gap, fits in ((60, True), (40, False)):
        bridged = mgu.Geometry()
        bridged.add_polygon([(0, 0), (1000, 0), (1000, 600), (0, 600)], spacing=50)
        a, b = (470, 300), (470 + gap, 300)
        bridge = [a, b]
        others = [
            [a, (320, 450)],
            [(320, 150), a],
            [b, (b[0] + 150, 450)],
            [b, (b[0] + 150, 150)],
        ]
        for line in [bridge, *others]:
            bridged.add_face_line(line, 20)
        if not fits:
            with pytest.raises(mgu.Error, match="at both ends but is 40 long"):
                mgu.generate(bridged, maximum_area=2000, conforming_delaunay=True)
            continue
        grid = mgu.voronoi_grid(
            mgu.generate(
                bridged, maximum_area=2000, minimum_angle=28, conforming_delaunay=True
            )
        )
        for line in [bridge, *others]:
            parts = mgu.cells_along_line(grid, line, both_sides=True)
            assert parts.shared.all()
            assert parts.lengths.sum() == pytest.approx(
                2 * np.hypot(*np.subtract(line[1], line[0]))
            )
    narrow = mgu.Geometry()
    narrow.add_polygon([(0, 0), (1000, 0), (1000, 600), (0, 600)], spacing=50)
    narrow.add_face_line([(500, 300), (800, 300)], 20)
    narrow.add_face_line([(500, 300), (800, 400)], 20)
    with pytest.raises(mgu.Error, match="at least 50 degrees apart"):
        mgu.generate(narrow, maximum_area=2000, conforming_delaunay=True)


def test_barrier_pairs():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
    mesh = mgu.generate(
        geometry, maximum_area=1, minimum_angle=28, conforming_delaunay=True
    )
    grid = mgu.triangle_grid(mesh)
    fault = [(0.3, 0.2), (9.6, 9.7)]
    pairs = mgu.barrier_pairs(grid, fault)
    assert len(pairs.cells) > 0
    assert np.all(np.diff(pairs.starts) >= 0)
    # the first cell of each pair is on the fault's left
    left, right = grid.centers[pairs.cells[:, 0]], grid.centers[pairs.cells[:, 1]]
    dx, dy = np.subtract(fault[1], fault[0])

    def side(points):
        return dx * (points[:, 1] - fault[0][1]) - dy * (points[:, 0] - fault[0][0])

    assert np.all(side(left) > 0)
    assert np.all(side(right) < 0)
    # in layers, only active cells are paired
    cell_count = len(grid.cells)
    idomain = np.ones((2, cell_count), dtype=int)
    idomain[1, pairs.cells[0, 0]] = 0
    layers = mgu.grid_layers(grid, 10.0, [5.0, 0.0], idomain=idomain)
    found = layers.barrier_pairs(fault)
    assert len(found.cells) == 2 * len(pairs.cells) - 1
    assert found.layers[:, 0].tolist() == found.layers[:, 1].tolist()
    data = found.hfbdata(1e-4)
    assert data[0] == ((0, *pairs.cells[0][:1]), (0, *pairs.cells[0][1:]), 1e-4)
    first = found.nodes[0]
    assert found.hfbdata(1e-4, "disu", one_based=True)[0][:2] == (
        (int(first[0]) + 1,),
        (int(first[1]) + 1,),
    )
    hydchr = np.arange(len(found.cells), dtype=float)
    assert [row[2] for row in found.hfbdata(hydchr)] == hydchr.tolist()
    with pytest.raises(ValueError, match="hydchr has 2 rows"):
        found.hfbdata([1.0, 2.0])
    # in a hybrid grid, Voronoi cells around the middle, the pairs still have
    # the fault's left first
    middle = [i for i, v in enumerate(mesh.vertices) if 3 < v[0] < 7 and 3 < v[1] < 7]
    hybrid = mgu.hybrid_grid(mesh, middle)
    pairs = mgu.barrier_pairs(hybrid, fault)
    assert len(pairs.cells) > 0
    assert np.all(side(hybrid.centers[pairs.cells[:, 0]]) > 0)
    assert np.all(side(hybrid.centers[pairs.cells[:, 1]]) < 0)
    # a line through the centers of a Voronoi grid's cells separates none
    with pytest.raises(mgu.Error, match="passes through the center of cell"):
        mgu.barrier_pairs(mgu.voronoi_grid(mesh), [(0, 0), (10, 0), (10, 10)])


def test_grid_quality():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    voronoi = mgu.grid_quality(mgu.voronoi_grid(mesh))
    assert voronoi.nonorthogonal_angles.max() < 1e-9
    assert (voronoi.area_ratios >= 1.0).all()
    assert isinstance(voronoi.missed_faces, int) and voronoi.missed_faces >= 0
    triangles = mgu.triangle_grid(mesh, "centroid")
    quality = mgu.grid_quality(triangles)
    assert len(quality.smallest_angles) == len(triangles.cells)
    assert quality.smallest_angles.min() >= 25.0 - 1e-6
    np.testing.assert_allclose(quality.areas.sum(), voronoi.areas.sum())
    assert quality.nonorthogonal_angles.max() > 1.0
    assert len(quality.face_offsets) == len(quality.connections.cells)
    largest = quality.largest_by_cell(quality.nonorthogonal_angles)
    offsets = quality.connections.offsets
    cell = int(np.argmax(np.diff(offsets)))
    assert (
        largest[cell]
        == quality.nonorthogonal_angles[offsets[cell] : offsets[cell + 1]].max()
    )
    assert np.nanmax(largest) == quality.nonorthogonal_angles.max()
    # a cell with no connections between two that have them is nan
    connections = mgu.Connections(
        np.array([0, 2, 2, 3]), np.array([2, 2, 0]), *[np.zeros(3)] * 3
    )
    sparse = mgu.GridQuality(*[np.zeros(3)] * 2, connections, *[np.zeros(3)] * 3, 0)
    np.testing.assert_array_equal(
        sparse.largest_by_cell([1.0, 4.0, 2.0]), [4.0, np.nan, 2.0]
    )
    with pytest.raises(ValueError, match="there are 4 values, but 3 connections"):
        sparse.largest_by_cell(np.zeros(4))


def test_connections():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    connections = mgu.cell_connections(grid)
    assert len(connections.offsets) == len(grid.cells) + 1
    cell = np.repeat(np.arange(len(grid.cells)), np.diff(connections.offsets))
    other = connections.cells
    pairs = dict(zip(zip(cell.tolist(), other.tolist(), strict=True), range(len(cell))))
    back = np.array([pairs[(m, n)] for n, m in zip(cell, other, strict=True)])
    np.testing.assert_allclose(connections.widths[back], connections.widths)
    np.testing.assert_allclose(
        (connections.angles[back] - connections.angles) % 360.0, 180.0
    )
    assert ((connections.angles >= 0.0) & (connections.angles < 360.0)).all()
    for start, end in itertools.pairwise(connections.offsets):
        assert (np.diff(connections.cells[start:end]) > 0).all()
    gap = np.hypot(*(grid.centers[other] - grid.centers[cell]).T)
    np.testing.assert_allclose(connections.distances, 0.5 * gap)
    # a cell whose every side is a face is the triangles between its center
    # and its faces
    interior = np.flatnonzero(
        np.diff(connections.offsets) == [len(corners) for corners in grid.cells]
    )
    assert len(interior) > 100
    halves = np.bincount(cell, weights=0.5 * connections.widths * connections.distances)
    np.testing.assert_allclose(halves[interior], cell_areas(grid)[interior])
    obtuse = mgu.Mesh(
        np.array([(0.0, 0.0), (4.0, 0.0), (2.0, 2.0 / np.sqrt(3.0)), (2.0, -5.0)]),
        np.array([(0, 1, 2), (1, 0, 3)]),
    )
    mgu.cell_connections(mgu.triangle_grid(obtuse))
    with pytest.raises(mgu.Error, match="the center of cell 0 is not on its side"):
        mgu.cell_connections(mgu.triangle_grid(obtuse, center="circumcenter"))
    empty = mgu.cell_connections(
        mgu.Grid(np.zeros((0, 2)), [], np.zeros((0, 2)), None, None)
    )
    np.testing.assert_array_equal(empty.offsets, [0])
    assert len(empty.cells) == 0


def test_split_layers():
    mesh = mgu.generate(square_geometry(), maximum_area=0.5, minimum_angle=25)
    grid = mgu.triangle_grid(mesh, "centroid")
    count = len(grid.cells)
    near = np.hypot(*grid.centers.T) < 1.0
    levels = np.where(near, 1, 0)
    split = mgu.split_grid(grid, levels)
    assert len(split.cells) == count + 3 * near.sum()
    x, y = split.vertices.T
    area = sum(
        0.5 * abs(np.dot(x[c], np.roll(y[c], -1)) - np.dot(y[c], np.roll(x[c], -1)))
        for c in split.cells
    )
    assert area == pytest.approx(mesh.triangle_areas().sum())
    # each part keeps its cell's triangle and attributes
    np.testing.assert_array_equal(
        np.bincount(split.sources, minlength=count), np.where(near, 4, 1)
    )
    np.testing.assert_array_equal(split.attributes, grid.attributes[split.sources])
    unsourced = dataclasses.replace(grid, sources=None)
    assert len(mgu.split_grid(unsourced, levels).cells) == len(split.cells)
    with pytest.raises(ValueError, match="sources has 2 rows"):
        mgu.split_grid(dataclasses.replace(grid, sources=grid.sources[:2]), levels)

    layers = mgu.split_layers(
        grid, [np.zeros(count, int), levels, 2 * levels], 10.0, [6.0, 3.0, 0.0]
    )
    assert [len(g.cells) for g in layers.grids] == [
        count,
        count + 3 * near.sum(),
        count + 15 * near.sum(),
    ]
    for layer in layers.grids:
        np.testing.assert_array_equal(layer.attributes, grid.attributes[layer.sources])
    np.testing.assert_allclose(layers.top[1], 6.0)
    np.testing.assert_allclose(layers.top[2], 3.0)
    d = layers.disu
    assert len(d.cells) == sum(len(g.cells) for g in layers.grids)
    # the vertical connections of the first layer cover its area once
    first = np.flatnonzero(d.layers == 0)
    vertical = sum(
        d.hwva[start + 1 : start + size][d.ihc[start + 1 : start + size] == 0].sum()
        for start, size in zip(np.cumsum(np.r_[0, d.iac])[first], d.iac[first])
    )
    assert vertical == pytest.approx(d.area[first].sum())
    arguments = layers.disu_arguments()
    assert arguments["nodes"] == len(d.cells) and len(arguments["cell2d"]) == len(
        d.cells
    )
    ghost_nodes = layers.ghost_nodes()
    across = ghost_nodes.layers[:, 0] != ghost_nodes.layers[:, 1]
    assert across.any()
    # a vertical ghost node is in the larger cell, interpolated in its layer
    assert (ghost_nodes.layers[across, 2] == ghost_nodes.layers[across, 0]).all()
    assert len(ghost_nodes.gncdata("disu")) == len(ghost_nodes.weights)

    # Voronoi over Voronoi, the middle layer refined near the corner
    coarse = mgu.generate(square_geometry(), maximum_area=0.5, conforming_delaunay=True)
    fine = mgu.refine(coarse, maximum_area=0.1, conforming_delaunay=True)
    grids = [mgu.voronoi_grid(coarse), mgu.voronoi_grid(fine), mgu.voronoi_grid(coarse)]
    voronoi = mgu.voronoi_layers(grids, 10.0, [6.0, 3.0, 0.0])
    for layer, given in zip(voronoi.grids, grids, strict=True):
        np.testing.assert_array_equal(layer.sources, given.sources)
        np.testing.assert_array_equal(layer.attributes, given.attributes)
    d = voronoi.disu
    assert len(d.cells) == sum(len(g.cells) for g in grids)
    # each interface is crossed by the domain's area once
    assert d.hwva[d.ihc == 0].sum() == pytest.approx(
        2 * 2 * mesh.triangle_areas().sum()
    )
    assert voronoi.ghost_nodes().left_out == 0
    # the middle layer thin everywhere passes flow through, and the layers
    # above and below connect across the whole area
    pinched = mgu.voronoi_layers(grids, 10.0, [6.0, 5.99, 0.0], minimum_thickness=0.1)
    assert (pinched.idomain[1] == -1).all()
    d = pinched.disu
    assert set(d.layers) == {0, 2}
    assert d.hwva[d.ihc == 0].sum() == pytest.approx(2 * mesh.triangle_areas().sum())
    with pytest.raises(mgu.Error, match="is not a Voronoi grid"):
        mgu.voronoi_layers([grids[0], grid], 1.0, [0.5, 0.0])
    with pytest.raises(mgu.Error, match="triangles over triangles"):
        mgu.split_layers(grids[0], np.zeros((1, len(grids[0].cells)), int), 1.0, [0.0])
    with pytest.raises(mgu.Error, match="only a triangle can be split"):
        mgu.split_grid(
            mgu.voronoi_grid(mgu.generate(square_geometry(), conforming_delaunay=True)),
            1,
        )
    with pytest.raises(ValueError, match="levels must have"):
        mgu.split_layers(grid, [[0]], 1.0, [0.0])
    with pytest.raises(ValueError, match="botm of layer 1 must be"):
        mgu.split_layers(grid, [levels, levels], 1.0, [0.5, np.zeros(count)])


def test_rotated_grids():
    def turned(points, angle, x0=100.0, y0=200.0):
        c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
        p = np.asarray(points, dtype=float) - (x0, y0)
        return np.column_stack(
            (x0 + c * p[:, 0] - s * p[:, 1], y0 + s * p[:, 0] + c * p[:, 1])
        )

    origin = {"x_origin": 100.0, "y_origin": 200.0}
    square = [(100, 200), (100, 204), (104, 204), (104, 200)]
    middle = [(101, 201), (101, 203), (103, 203), (103, 201)]
    for angle in (30.0, -47.5):
        flat = mgu.structured_grid(
            [1.0] * 4, [1.0] * 4, **origin, domain=square, holes=[middle]
        )
        grid = mgu.structured_grid(
            [1.0] * 4,
            [1.0] * 4,
            **origin,
            domain=turned(square, angle),
            holes=[turned(middle, angle)],
            angle=angle,
        )
        np.testing.assert_array_equal(grid.sources, flat.sources)
        np.testing.assert_allclose(
            grid.vertices, turned(flat.vertices, angle), atol=1e-9
        )
        np.testing.assert_allclose(grid.centers, turned(flat.centers, angle), atol=1e-9)
        features = [
            ("point", [(101.3, 202.7)], 2),
            ("line", [(100.5, 200), (103, 204)], 1),
        ]
        flat = mgu.quadtree_grid([2.0] * 2, [2.0] * 2, **origin, features=features)
        grid = mgu.quadtree_grid(
            [2.0] * 2,
            [2.0] * 2,
            **origin,
            features=[(k, turned(p, angle), level) for k, p, level in features],
            angle=angle,
        )
        assert len(grid.cells) == len(flat.cells) > 4
        np.testing.assert_array_equal(grid.attributes, flat.attributes)
        np.testing.assert_allclose(
            grid.vertices, turned(flat.vertices, angle), atol=1e-9
        )
    # exchange angles along the rows of turned DIS submodels: model 1 west
    # of model 2, and model 1 north of model 2
    for parts, along in (([0, 0, 1, 1] * 4, 0.0), ([0] * 8 + [1] * 8, 270.0)):
        for angle in (90.0, -25.0):
            grid = mgu.structured_grid([1.0] * 4, [1.0] * 4, **origin, angle=angle)
            layers = mgu.grid_layers(grid, 1.0, [0.0])
            (exchange,) = layers.split(np.array(parts)).exchanges
            rows = exchange.exchangedata(angrot=angle)
            assert {row[-1] for row in rows} == {along}
            default = [row[-1] for row in exchange.exchangedata()]
            assert default == list(exchange.angldegx) and set(default) != {along}
    # rounded to whole degrees, with 360 and -0 as 0
    angles = mgu._along_rows([270.0000000000001, 30.0, 0.0, 120.5], 30.0)
    np.testing.assert_array_equal(angles, [240.0, 0.0, 330.0, 90.5])
    assert not np.signbit(angles).any()
    assert mgu._along_rows([359.9999999999999], -0.0000000000001)[0] == 0.0
    for angrot in (float("nan"), float("inf")):
        with pytest.raises(ValueError, match="angrot must be finite"):
            exchange.exchangedata(angrot=angrot)
    # a quarter turn is exact
    grid = mgu.structured_grid([1.0, 2.0], [1.0], **origin, angle=90)
    assert set(map(tuple, grid.vertices)) == {
        (100.0, 200.0),
        (99.0, 200.0),
        (100.0, 201.0),
        (99.0, 201.0),
        (100.0, 203.0),
        (99.0, 203.0),
    }
    with pytest.raises(ValueError, match="finite"):
        mgu.structured_grid([1.0], [1.0], angle=float("nan"))
    with pytest.raises(ValueError, match="finite"):
        mgu.structured_grid([1.0], [1.0], domain=square, angle=float("inf"))
    # a huge angle is its remainder of a full turn, and no angle leaves the
    # domain as it is given
    assert len(mgu.structured_grid([1.0], [1.0], angle=360.0 * 1e300).cells) == 1
    far = {"x_origin": 500000.1, "y_origin": 4100000.3}
    box = [(500000.1, 4100000.3), (500000.1, 4100001.3), (500001.1, 4100001.3)]
    np.testing.assert_array_equal(
        mgu._to_frame(np.array(box), *far.values(), 0.0), np.array(box)
    )


def test_structured_and_merged():
    grid = mgu.structured_grid([1.0, 2.0, 1.0], [2.0, 1.0], x_origin=5.0, y_origin=1.0)
    assert len(grid.cells) == 6
    np.testing.assert_allclose(grid.centers[0], [5.5, 3.0])
    np.testing.assert_array_equal(grid.sources, np.arange(6))
    for parts in (2, 4):
        triangles = mgu.structured_grid([1.0, 2.0, 1.0], [2.0, 1.0], parts=parts)
        assert len(triangles.cells) == 6 * parts
        np.testing.assert_array_equal(triangles.sources, np.repeat(np.arange(6), parts))
    with pytest.raises(mgu.Error, match="parts is 3"):
        mgu.structured_grid([1.0], [1.0], parts=3)
    with pytest.raises(mgu.Error, match="width"):
        mgu.structured_grid([1.0, -1.0], [1.0])
    with pytest.raises(ValueError, match="delr and delc"):
        mgu.structured_grid([[1.0, 2.0]], [1.0])

    # a triangle below the diagonal of 4 by 4 squares
    triangle = [(0.0, 0.0), (0.0, 4.0), (4.0, 0.0)]
    kept = mgu.structured_grid([1.0] * 4, [1.0] * 4, domain=triangle)
    np.testing.assert_array_equal(kept.sources, [4, 8, 9, 12, 13, 14])
    with pytest.raises(ValueError, match="parts=1"):
        mgu.structured_grid([1.0], [1.0], parts=2, domain=triangle)
    with pytest.raises(mgu.Error, match="holds no cell"):
        mgu.structured_grid([1.0], [1.0], domain=[(5, 5), (5, 6), (6, 5)])
    # a hole over the middle squares, and two polygons as one domain
    square = [(0, 0), (0, 4), (4, 4), (4, 0)]
    middle = [(1, 1), (1, 3), (3, 3), (3, 1)]
    holed = mgu.structured_grid([1.0] * 4, [1.0] * 4, domain=square, holes=[middle])
    assert len(holed.cells) == 12
    halves = [[(0, 0), (0, 4), (2, 4), (2, 0)], [(2, 0), (2, 4), (4, 4), (4, 0)]]
    assert len(mgu.structured_grid([1.0] * 4, [1.0] * 4, domain=halves).cells) == 16
    with pytest.raises(ValueError, match="holes are for a grid with a domain"):
        mgu.structured_grid([1.0], [1.0], holes=[middle])
    # a quadtree split at a point and kept within the domain
    quad = mgu.quadtree_grid(
        [1.0] * 4, [1.0] * 2, features=[("point", [(0.3, 1.7)], 2)]
    )
    assert quad.attributes[:, 0].max() == 2 and quad.sources[0] == 0
    in_domain = mgu.quadtree_grid(
        [1.0] * 4,
        [1.0] * 2,
        features=[("point", [(0.3, 1.7)], 2)],
        domain=[(0, 0), (0, 2), (3, 0)],
    )
    assert 0 < len(in_domain.cells) < len(quad.cells)
    # quadtrees by layer, a level apart vertically, stacked for DISU
    layer_grids = mgu.quadtree_layer_grids(
        [1.0] * 4, [1.0] * 4, layer_features=[[], [("point", [(1.3, 2.7)], 2)]]
    )
    assert [int(g.attributes[:, 0].max()) for g in layer_grids] == [1, 2]
    stacked = mgu.stacked_layers(
        layer_grids,
        1.0,
        [np.full(len(g.cells), b) for g, b in zip(layer_grids, (0.5, 0.0))],
    )
    assert stacked.ghost_nodes().left_out == 0
    with pytest.raises(ValueError, match="a list of each layer's features"):
        mgu.quadtree_layer_grids(
            [1.0] * 4, [1.0] * 4, layer_features=[("point", [(1.3, 2.7)], 2)]
        )
    with pytest.raises(ValueError, match="kind must be point, line, or polygon"):
        mgu.quadtree_grid([1.0], [1.0], features=[("area", [(0, 0)], 1)])
    # widths graded from a point and a line's extent
    widths = mgu.graded_spacing(0, 1000, [300, (600, 700)], 10, 1.3, 100)
    assert widths.sum() == pytest.approx(1000)
    assert widths.min() == pytest.approx(10)
    assert (
        np.max(np.maximum(widths[1:] / widths[:-1], widths[:-1] / widths[1:]))
        <= 1.3 + 1e-9
    )
    with pytest.warns(mgu.MguWarning, match="growth 2 is over 1.5"):
        mgu.graded_spacing(0, 100, [50], 1, 2, 10)
    with pytest.raises(mgu.Error, match="growth"):
        mgu.graded_spacing(0, 100, [50], 1, 0.5, 10)

    # a 4 by 4 grid with its middle 2 by 2 filled by 4 by 4 finer squares
    coarse = mgu.structured_grid([1.0] * 4, [1.0] * 4)
    inside = np.all((coarse.centers > 1.0) & (coarse.centers < 3.0), axis=1)
    fine = mgu.structured_grid([0.5] * 4, [0.5] * 4, x_origin=1.0, y_origin=1.0)
    merged = mgu.merge_grids([coarse.select(~inside), fine])
    assert len(merged.cells) == 12 + 16
    np.testing.assert_array_equal(
        merged.sources, np.r_[np.arange(12), 12 + np.arange(16)]
    )
    # each coarse cell beside the hole takes the fine corner on its side
    assert sorted({len(cell) for cell in merged.cells}) == [4, 5]
    connections = mgu.cell_connections(merged)
    # 12 faces among the coarse cells, 24 among the fine, and 2 between each
    # of the 8 coarse cells beside the hole and the fine cells
    assert len(connections.cells) // 2 == 12 + 24 + 16
    # attributes are kept where every grid has as many
    coarse.attributes = np.ones((16, 1))
    fine.attributes = np.full((16, 1), 2.0)
    with_attributes = mgu.merge_grids([coarse.select(~inside), fine])
    np.testing.assert_array_equal(
        with_attributes.attributes[:, 0], [1.0] * 12 + [2.0] * 16
    )
    with pytest.raises(ValueError, match="a mask of cells must have 16 values"):
        coarse.select(np.ones(3, bool))
    assert len(coarse.select(0).cells) == 1


def prism_volumes(path):
    """The volume each polyhedron of a .vtu file's faces enclose, positive
    where the faces point out."""
    import xml.etree.ElementTree as ElementTree

    arrays = {}
    for array in ElementTree.parse(path).iter("DataArray"):
        arrays[array.get("Name") or "points"] = np.array(
            array.text.split(), dtype=float
        )
    points = arrays["points"].reshape(-1, 3)
    faces = arrays["faces"].astype(int)
    volumes, at = [], 0
    for end in arrays["faceoffsets"].astype(int):
        count, at, volume = faces[at], at + 1, 0.0
        for _ in range(count):
            n = faces[at]
            ring = points[faces[at + 1 : at + 1 + n]]
            at += 1 + n
            for i in range(1, n - 1):
                volume += np.dot(ring[0], np.cross(ring[i], ring[i + 1])) / 6.0
        assert at == end
        volumes.append(volume)
    return np.array(volumes), arrays


def test_geojson_and_vtk(tmp_path):
    import json

    mesh = mgu.generate(square_geometry(), maximum_area=2.0, conforming_delaunay=True)
    grid = mgu.voronoi_grid(mesh)
    count = len(grid.cells)
    mgu.write_geojson(tmp_path / "grid.geojson", grid, {"head": grid.centers[:, 0]})
    features = json.loads((tmp_path / "grid.geojson").read_text())["features"]
    assert len(features) == count
    for cell, feature in enumerate(features):
        ring = np.array(feature["geometry"]["coordinates"][0])
        np.testing.assert_array_equal(ring[0], ring[-1])
        x, y = ring.T
        assert np.dot(x[:-1], y[1:]) - np.dot(x[1:], y[:-1]) > 0.0
        assert feature["properties"]["cell"] == cell + 1
        assert feature["properties"]["head"] == pytest.approx(grid.centers[cell, 0])
    with pytest.raises(ValueError, match="must have"):
        mgu.write_geojson(tmp_path / "bad.geojson", grid, {"head": [1.0]})

    layers = mgu.grid_layers(grid, 10.0, [6.0, 0.0])
    d = layers.disu
    mgu.write_vtk(tmp_path / "layers.vtu", layers, {"z": 0.5 * (d.top + d.bot)})
    volumes, arrays = prism_volumes(tmp_path / "layers.vtu")
    np.testing.assert_allclose(volumes, d.area * (d.top - d.bot))
    np.testing.assert_allclose(arrays["z"], 0.5 * (d.top + d.bot))
    # a value for each cell of each layer, flat or as rows
    by_cell = np.arange(2 * count, dtype=float)
    for given in (by_cell, by_cell.reshape(2, count)):
        mgu.write_vtk(tmp_path / "cells.vtu", layers, {"v": given})
        _, arrays = prism_volumes(tmp_path / "cells.vtu")
        np.testing.assert_array_equal(arrays["v"], d.layers * count + d.cells)
    with pytest.raises(mgu.Error, match="not finite"):
        mgu.write_vtk(
            tmp_path / "nan.vtu", layers, {"v": np.full(len(d.cells), np.nan)}
        )
    # layers with their own grids, with a value for each cell of each layer
    triangles = mgu.triangle_grid(mesh, "centroid")
    levels = [np.zeros(len(triangles.cells), int), np.ones(len(triangles.cells), int)]
    split = mgu.split_layers(triangles, levels, 10.0, [6.0, 0.0])
    cell_values = [np.arange(len(g.cells), dtype=float) for g in split.grids]
    mgu.write_vtk(tmp_path / "split.vtu", split, {"cell": cell_values})
    volumes, arrays = prism_volumes(tmp_path / "split.vtu")
    s = split.disu
    np.testing.assert_allclose(volumes, s.area * (s.top - s.bot))
    np.testing.assert_array_equal(arrays["cell"], s.cells)


def test_layers():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    cell_count = len(grid.cells)
    x = grid.centers[:, 0]
    top = mgu.values_at_centers(grid, mesh, 20.0 - mesh.vertices[:, 0])
    np.testing.assert_allclose(top, 20.0 - x)
    layers = mgu.grid_layers(grid, top, [np.full(cell_count, 5.0), 3.0, 0.0])
    assert layers.botm.shape == (3, cell_count)
    np.testing.assert_array_equal(layers.botm[1], 3.0)
    np.testing.assert_array_equal(layers.idomain, 1)
    np.testing.assert_array_equal(layers.top, top)
    # the second layer is thinner than 0.5 west of x = 5
    thin = mgu.grid_layers(
        grid, top, np.vstack([np.full(cell_count, 5.0), 5.0 - 0.1 * x]), [1, 1], 0.5
    )
    np.testing.assert_array_equal(thin.idomain[1] == -1, 0.1 * x < 0.5)
    assert (thin.idomain[1] == -1).any() and (thin.idomain[1] == 1).any()
    np.testing.assert_array_equal(thin.idomain[0], 1)

    # the DISU nodes are the active cells, layer by layer
    d = thin.disu
    active = np.argwhere(thin.idomain > 0)
    np.testing.assert_array_equal(np.column_stack([d.layers, d.cells]), active)
    np.testing.assert_array_equal(
        thin.nodes[d.layers, d.cells], np.arange(len(d.cells))
    )
    assert (thin.nodes[thin.idomain <= 0] == -1).all()
    np.testing.assert_allclose(d.area, cell_areas(grid)[d.cells])
    np.testing.assert_array_equal(d.top, np.where(d.layers == 0, top[d.cells], 5.0))
    assert d.iac.sum() == len(d.ja)
    starts = np.concatenate([[0], np.cumsum(d.iac)[:-1]])
    np.testing.assert_array_equal(d.ja[starts], np.arange(len(d.cells)))
    node = np.repeat(np.arange(len(d.cells)), d.iac)
    vertical = (d.ihc == 0) & (node != d.ja)
    np.testing.assert_allclose(d.hwva[vertical], d.area[node[vertical]])
    np.testing.assert_allclose(d.cl12[vertical], 0.5 * (d.top - d.bot)[node[vertical]])
    # the first layer's cells above pass-through cells connect to nothing
    # below
    assert set(d.ja[vertical].tolist()) == set(
        thin.nodes[0, thin.idomain[1] > 0].tolist()
    ) | set(thin.nodes[1, thin.idomain[1] > 0].tolist())

    disv = thin.disv_arguments()
    assert (disv["nlay"], disv["ncpl"]) == (2, cell_count)
    assert disv["cell2d"] == grid.disv_cell2d()
    disu = thin.disu_arguments()
    assert (disu["nodes"], disu["nja"]) == (len(d.cells), len(d.ja))
    assert disu["cell2d"][0][:3] == [0, *grid.centers[d.cells[0]].tolist()]
    assert len(disu["cell2d"]) == len(d.cells)

    # numbers and values for each layer
    layers = mgu.grid_layers(grid, 10.0, [6.0, 2.0], idomain=[1, 0])
    assert layers.idomain.tolist() == [[1] * cell_count, [0] * cell_count]
    assert len(layers.disu.cells) == cell_count
    assert (
        layers.disu.ihc[
            layers.disu.ja != np.repeat(np.arange(cell_count), layers.disu.iac)
        ]
        == 1
    ).all()
    one = mgu.grid_layers(grid, 1.0, 0.0)
    assert one.botm.shape == (1, cell_count)

    with pytest.raises(mgu.Error, match="in layer 1 has a top of 6 and a bottom of 7"):
        mgu.grid_layers(grid, 10.0, [6.0, 7.0])
    # a crossing bottom made pass-through moves up, and the layer below starts
    # at the bottom above
    crossing = mgu.grid_layers(grid, 10.0, [6.0, 7.0, 0.0], minimum_thickness=0.5)
    np.testing.assert_array_equal(crossing.idomain[1], -1)
    np.testing.assert_array_equal(crossing.botm[1], 6.0)
    np.testing.assert_array_equal(crossing.disu.top[crossing.disu.layers == 2], 6.0)
    with pytest.raises(mgu.Error, match="is not active but has a bottom of 7"):
        mgu.grid_layers(grid, 10.0, [6.0, 7.0, 0.0], idomain=[1, 0, 1])
    obtuse = mgu.Mesh(
        np.array([(0.0, 0.0), (4.0, 0.0), (2.0, 2.0 / np.sqrt(3.0)), (2.0, -5.0)]),
        np.array([(0, 1, 2), (1, 0, 3)]),
    )
    with pytest.raises(mgu.Error, match="the layers' connections: the center"):
        mgu.grid_layers(mgu.triangle_grid(obtuse, center="circumcenter"), 10.0, 0.0)
    with pytest.raises(ValueError, match="botm must be"):
        mgu.grid_layers(grid, 10.0, np.zeros((2, 3)))
    with pytest.raises(ValueError, match=r"botm must be .* not the shapes"):
        mgu.grid_layers(grid, 10.0, [np.zeros(cell_count), np.zeros(cell_count + 1)])
    with pytest.raises(ValueError, match="at least one layer"):
        mgu.grid_layers(grid, 10.0, [])
    with pytest.raises(ValueError, match="top must be"):
        mgu.grid_layers(grid, [10.0, 9.0], 0.0)
    with pytest.raises(ValueError, match="idomain must be"):
        mgu.grid_layers(grid, 10.0, [5.0, 0.0], idomain=[1, 1, 1])
    with pytest.raises(ValueError, match="idomain must be whole"):
        mgu.grid_layers(grid, 10.0, [5.0, 0.0], idomain=0.5)
    with pytest.raises(mgu.Error, match="minimum thickness"):
        mgu.grid_layers(grid, 10.0, 0.0, minimum_thickness=-1.0)
    with pytest.raises(mgu.Error, match="vertex count is 2"):
        mgu.values_at_centers(grid, mesh, [1.0, 2.0])


def assert_layers_equal(a, b):
    for name in ("top", "botm", "idomain", "nodes", "given_idomain"):
        np.testing.assert_array_equal(getattr(a, name), getattr(b, name), name)
    for name in ("layers", "cells", "top", "bot", "iac", "ja", "ihc", "cl12", "hwva"):
        np.testing.assert_array_equal(
            getattr(a.disu, name), getattr(b.disu, name), name
        )


def dipping_strip(connectivity):
    """Two layers of three columns whose elevations drop half a layer from
    each column to the next."""
    grid = mgu.structured_grid([1.0] * 3, [1.0], 0.0, 0.0)
    top = np.array([2.0, 1.5, 1.0])
    return mgu.grid_layers(grid, top, [top - 1.0, top - 2.0], connectivity=connectivity)


def connections_of(disu):
    """The other nodes and IHC of each node's connections, without itself."""
    offsets = np.concatenate([[0], np.cumsum(disu.iac)])
    return [
        (
            list(disu.ja[offsets[n] + 1 : offsets[n + 1]]),
            list(disu.ihc[offsets[n] + 1 : offsets[n + 1]]),
        )
        for n in range(len(disu.iac))
    ]


def test_full_connectivity():
    layered = dipping_strip("layered")
    assert layered.connectivity == "layered"
    assert connections_of(layered.disu)[1] == ([0, 2, 4], [1, 1, 0])
    full = dipping_strip("full")
    assert full.connectivity == "full"
    # nodes 0 to 2 are the first layer and 3 to 5 the second, west to east
    assert connections_of(full.disu) == [
        ([1, 3], [2, 0]),
        ([0, 2, 3, 4], [2, 2, 2, 0]),
        ([1, 4, 5], [2, 2, 0]),
        ([0, 1, 4], [0, 2, 2]),
        ([1, 2, 3, 5], [0, 2, 2, 2]),
        ([2, 4], [0, 2]),
    ]
    offsets = np.concatenate([[0], np.cumsum(full.disu.iac)])
    for n in range(len(full.disu.iac)):
        for c in range(offsets[n] + 1, offsets[n + 1]):
            m = full.disu.ja[c]
            back = offsets[m] + list(full.disu.ja[offsets[m] : offsets[m + 1]]).index(n)
            assert full.disu.ihc[back] == full.disu.ihc[c]
            assert full.disu.hwva[back] == pytest.approx(full.disu.hwva[c])
            if full.disu.ihc[c] == 2:
                assert full.disu.hwva[c] == pytest.approx(1.0)
                assert full.disu.cl12[c] == pytest.approx(0.5)
    # the base case of Provost et al. (2025): 11 columns, an aquifer of three
    # layers dipping 30 degrees, with three layers above and below
    rise = np.tan(np.radians(30.0))
    aquifer_top = 6.0 + rise * (np.arange(11) + 0.5)
    model_top = 9.0 + 10.0 * rise
    bottoms = [model_top - (model_top - aquifer_top) * k / 3 for k in (1, 2, 3)]
    bottoms += [aquifer_top - k for k in (1, 2, 3)]
    bottoms += [(aquifer_top - 3.0) * (1 - k / 3) for k in (1, 2, 3)]
    grid = mgu.structured_grid([1.0] * 11, [1.0], 0.0, 0.0)
    for connectivity, count in (("layered", 178), ("full", 258)):
        layers = mgu.grid_layers(grid, model_top, bottoms, connectivity=connectivity)
        assert (layers.disu.iac - 1).sum() == 2 * count
    # a barrier between the first two columns covers each pair of cells
    # connected across that face, and only those
    pairs = full.barrier_pairs([(1.0, -1.0), (1.0, 2.0)])
    assert pairs.nodes.tolist() == [[0, 1], [3, 1], [3, 4]]
    assert pairs.layers.tolist() == [[0, 0], [1, 0], [1, 1]]
    assert pairs.cells.tolist() == [[0, 1], [0, 1], [0, 1]]
    assert pairs.starts == pytest.approx([1.5] * 3)
    across = {
        (n, m)
        for n in (0, 3)
        for m, ihc in zip(*connections_of(full.disu)[n], strict=True)
        if ihc == 2 and m in (1, 4)
    }
    assert {tuple(p) for p in pairs.nodes.tolist()} == across
    assert layered.barrier_pairs([(1.0, -1.0), (1.0, 2.0)]).nodes.tolist() == [
        [0, 1],
        [3, 4],
    ]
    moved = full.with_elevations(full.top, full.botm)
    assert moved.connectivity == "full"
    assert connections_of(moved.disu) == connections_of(full.disu)
    # columns a whole layer apart only touch
    grid = mgu.structured_grid([1.0] * 2, [1.0], 0.0, 0.0)
    top = np.array([2.0, 1.0])
    touching = mgu.grid_layers(grid, top, [top - 1.0, top - 2.0], connectivity="full")
    assert connections_of(touching.disu) == [
        ([2], [0]),
        ([2, 3], [2, 0]),
        ([0, 1], [0, 2]),
        ([1], [0]),
    ]
    # an inactive cell and a pass-through cell are not connected across a
    # face, and the cell below them has none above
    grid = mgu.structured_grid([1.0] * 3, [1.0], 0.0, 0.0)
    top = np.array([3.0, 2.5, 2.0])
    skipped = mgu.grid_layers(
        grid,
        top,
        [top - 1.0, top - 2.0, top - 3.0],
        [[1, 0, 1], [1, -1, 1], [1, 1, 1]],
        connectivity="full",
    )
    nodes = skipped.nodes
    assert nodes[0, 1] == nodes[1, 1] == -1
    middle = connections_of(skipped.disu)[nodes[2, 1]]
    assert dict(zip(*middle, strict=True)) == {
        nodes[2, 0]: 2,
        nodes[1, 2]: 2,
        nodes[2, 2]: 2,
    }
    # and a barrier between them pairs only those connected cells
    pairs = skipped.barrier_pairs([(2.0, -1.0), (2.0, 2.0)])
    assert len(pairs.nodes) == 2
    assert {tuple(p) for p in pairs.nodes.tolist()} == {
        (n, m)
        for n in nodes[:, 1]
        if n >= 0
        for m, ihc in zip(*connections_of(skipped.disu)[n], strict=True)
        if ihc == 2 and m in nodes[:, 2]
    }
    with pytest.raises(mgu.Error, match="ghost nodes are not available"):
        full.ghost_nodes()
    # submodels exchange the staggered connections across their faces, as
    # the undivided layers connect them
    split = full.split([0, 1, 1])
    assert split.models[1].connectivity == "full"
    exchange = split.exchanges[0]
    assert exchange.exchangedata("disu") == [
        ((0,), (0,), 2, 0.5, 0.5, 1.0, 0.0),
        ((1,), (0,), 2, 0.5, 0.5, 1.0, 0.0),
        ((1,), (2,), 2, 0.5, 0.5, 1.0, 0.0),
    ]
    assert exchange.layers.tolist() == [0, 1, 1]
    assert exchange.layers2.tolist() == [0, 0, 1]
    assert (exchange.ghost_cells == -1).all() and exchange.ghost_left_out == 0
    # an inactive and a pass-through cell beside the boundary are not
    # exchanged, as they are not connected
    skipped_exchange = skipped.split([0, 0, 1]).exchanges[0]
    assert set(
        zip(skipped_exchange.layers.tolist(), skipped_exchange.layers2.tolist())
    ) == {(2, 1), (2, 2)}
    layered_exchange = layered.split([0, 1, 1]).exchanges[0]
    assert set(layered_exchange.ihc) == {1}
    assert (layered_exchange.layers == layered_exchange.layers2).all()
    if mgu.has_metis():
        assert set(full.balanced_submodels(2)) == {0, 1}
    with pytest.raises(ValueError, match='connectivity must be "layered" or "full"'):
        dipping_strip("staggered")


def test_fault_pairs():
    # a fault dipping east at 2 vertical to 1 horizontal, from x = 1 at the
    # top to x = 3 at the bottom of four layers
    grid = mgu.structured_grid([1.0] * 4, [1.0], 0.0, 0.0)
    layers = mgu.grid_layers(grid, 4.0, [3.0, 2.0, 1.0, 0.0])
    top_trace = [(1.0, -1.0, 4.0), (1.0, 2.0, 4.0)]
    pairs = layers.fault_pairs([top_trace, [(3.0, -1.0, 0.0), (3.0, 2.0, 0.0)]])
    # each layer's pair steps east, and the second and third columns pair
    # vertically where the fault crosses a layer bottom, the cell west of the
    # fault first
    assert pairs.layers.tolist() == [[0, 0], [1, 0], [1, 1], [2, 2], [3, 2], [3, 3]]
    assert pairs.cells.tolist() == [[0, 1], [1, 1], [1, 2], [1, 2], [2, 2], [2, 3]]
    assert pairs.starts == pytest.approx([1.5] * 6)
    assert pairs.hfbdata(1e-6, "disu")[1] == ((5,), (1,), 1e-6)
    with pytest.raises(ValueError, match="disu"):
        pairs.hfbdata(1e-6)
    # the fault ends at its bottom trace, between the second and third layers
    short = layers.fault_pairs([top_trace, [(2.0, -1.0, 2.0), (2.0, 2.0, 2.0)]])
    assert short.layers.tolist() == [[0, 0], [1, 0], [1, 1]]
    assert short.cells.tolist() == [[0, 1], [1, 1], [1, 2]]
    # a vertical fault pairs as a barrier line, also across staggered
    # connections
    for connectivity in ("layered", "full"):
        strip = dipping_strip(connectivity)
        vertical = strip.fault_pairs(
            [[(1.0, -1.0, 3.0), (1.0, 2.0, 3.0)], [(1.0, -1.0, -2.0), (1.0, 2.0, -2.0)]]
        )
        line = strip.barrier_pairs([(1.0, -1.0), (1.0, 2.0)])
        assert sorted(vertical.nodes.tolist()) == sorted(line.nodes.tolist())
        assert vertical.hfbdata(1e-6, "disu") == line.hfbdata(1e-6, "disu")
    # staggered pairs are between layers, which DISV cannot take
    with pytest.raises(ValueError, match="disu"):
        line.hfbdata(1e-6)
    # traces given the other way swap the sides
    back = layers.fault_pairs(
        [[(1.0, 2.0, 4.0), (1.0, -1.0, 4.0)], [(3.0, 2.0, 0.0), (3.0, -1.0, 0.0)]]
    )
    assert back.layers.tolist() == pairs.layers[:, ::-1].tolist()
    assert back.cells.tolist() == pairs.cells[:, ::-1].tolist()
    # a bottom trace bent so the fault is vertical in the south row (cells 4
    # to 7) and dips east in the north row
    grid = mgu.structured_grid([1.0] * 4, [1.0] * 2, 0.0, 0.0)
    rows = mgu.grid_layers(grid, 4.0, [3.0, 2.0, 1.0, 0.0])
    bent = rows.fault_pairs(
        [
            [(1.0, -1.0, 4.0), (1.0, 3.0, 4.0)],
            [(1.0, -1.0, 0.0), (1.0, 1.0, 0.0), (3.0, 2.0, 0.0), (3.0, 3.0, 0.0)],
        ]
    )
    # three traces, the middle one of three points, give the pairs of the
    # two faults they join
    middle = [(2.0, -1.0, 2.0), (2.0, 0.5, 2.0), (2.0, 2.0, 2.0)]
    three = layers.fault_pairs([top_trace, middle, [(3.0, -1.0, 0.0), (3.0, 2.0, 0.0)]])
    assert three.nodes.tolist() == pairs.nodes.tolist()
    cells = bent.cells.tolist()
    assert [c for c in cells if min(c) >= 4] == [[4, 5]] * 4
    assert [1, 1] in cells
    for traces, match in (
        ([top_trace], "at least 2"),
        ([top_trace, [(1.0, -1.0, 5.0), (1.0, 2.0, 5.0)]], "not below"),
        ([top_trace, [(1.0, -1.0, 0.0)]], "at least 2"),
        (
            [[(0.0, -1.0, 4.0), (2.0, 2.0, 4.0)], [(2.0, -1.0, 0.0), (0.0, 2.0, 0.0)]],
            "cross",
        ),
        (
            [
                [(0.0, 0.0, 4.0), (2.0, 1.0, 4.0), (2.0, 0.0, 4.0), (0.0, 1.0, 4.0)],
                [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)],
            ],
            "crosses itself",
        ),
        (
            [[(0.5, -1.0, 4.0), (0.5, 2.0, 4.0)], [(0.5, -1.0, 0.0), (0.5, 2.0, 0.0)]],
            "center",
        ),
        ([top_trace, [(3.0, 2.0, 0.0), (3.0, -1.0, 0.0)]], "twists"),
        ([top_trace, [(1.0, 2.0, 0.0), (1.0, -1.0, 0.0)]], "twists"),
        (
            [top_trace, [(3.0, -1.0, 0.0), (3.0, -1.0, -1.0), (3.0, 2.0, -1.0)]],
            "above or below",
        ),
        ([top_trace, [(1.0, -1.0, np.nan), (1.0, 2.0, 0.0)]], "not finite"),
    ):
        with pytest.raises(mgu.Error, match=match):
            layers.fault_pairs(traces)
    with pytest.raises(ValueError, match="3 columns"):
        layers.fault_pairs([[(1.0, -1.0)], top_trace])


def test_layers_with_elevations():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    x = grid.centers[:, 0]
    idomain = np.ones((3, len(x)), dtype=int)
    idomain[1, 0] = 0
    layers = mgu.grid_layers(grid, 10.0, [5.0, 3.0, 0.0], idomain, 0.5)
    np.testing.assert_array_equal(layers.given_idomain, idomain)
    assert layers.minimum_thickness == 0.5
    # the middle layer thins to 0.1 m west of x = 5 under a rising top
    top = 12.0 + 0.1 * x
    botm = [5.0, np.where(x < 5.0, 4.9, 3.0), 0.0]
    changed = layers.with_elevations(top, botm)
    assert_layers_equal(changed, mgu.grid_layers(grid, top, botm, idomain, 0.5))
    thin = (x < 5.0) & (idomain[1] == 1)
    assert thin.any()
    np.testing.assert_array_equal(changed.idomain[1, thin], -1)
    assert changed.idomain[1, 0] == 0
    assert len(changed.disu.cells) < len(layers.disu.cells)
    # the first elevations restore the thin cells
    assert_layers_equal(changed.with_elevations(10.0, [5.0, 3.0, 0.0]), layers)
    with pytest.raises(ValueError, match="botm must have 3 layers, as the layers do"):
        layers.with_elevations(10.0, [5.0, 0.0])


def test_layer_cells():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    x = grid.centers[:, 0]
    idomain = np.ones((3, len(x)), dtype=int)
    idomain[1, 0] = 0
    # the middle layer 0.2 m thick, and pass-through, west of x = 5
    botm = [5.0, np.where(x < 5.0, 4.8, 3.0), 0.0]
    layers = mgu.grid_layers(grid, 10.0, botm, idomain, 0.5)
    count = len(x)
    cells = np.arange(count)
    found = layers.cells_at_points(np.column_stack([grid.centers, np.full(count, 7.0)]))
    np.testing.assert_array_equal(found.layers, 0)
    np.testing.assert_array_equal(found.cells, cells)
    np.testing.assert_array_equal(found.nodes, layers.nodes[0])
    with pytest.warns(mgu.MguWarning, match="outside the grid or the layers"):
        found = layers.cells_at_points(
            [(*grid.centers[0], 4.9), (5, 5, 10.5), (20, 5, 1)]
        )
    np.testing.assert_array_equal(found.layers, [1, -1, -1])
    np.testing.assert_array_equal(found.cells, [0, -1, -1])
    np.testing.assert_array_equal(found.nodes, [-1, -1, -1])

    # a well through cell 0, from above the top to below the bottom
    well = layers.cells_along_line([(*grid.centers[0], 12.0), (*grid.centers[0], -1.0)])
    np.testing.assert_array_equal(well.layers, [0, 1, 2])
    np.testing.assert_array_equal(well.cells, [0, 0, 0])
    np.testing.assert_array_equal(
        well.nodes, [layers.nodes[0, 0], -1, layers.nodes[2, 0]]
    )
    np.testing.assert_allclose(well.starts, [2.0, 7.0, 7.2])
    np.testing.assert_allclose(well.lengths, [5.0, 0.2, 4.8])
    assert well.cellids() == [(0, 0), (1, 0), (2, 0)]
    assert well.cellids(one_based=True) == [(1, 1), (2, 1), (3, 1)]
    top_node, bottom_node = int(layers.nodes[0, 0]), int(layers.nodes[2, 0])
    assert well.cellids("disu") == [(top_node,), None, (bottom_node,)]
    assert well.cellids("disu", one_based=True) == [
        (top_node + 1,),
        None,
        (bottom_node + 1,),
    ]
    assert found.cellids() == [(1, 0), None, None]
    assert found.cellids("disu") == [None, None, None]
    with pytest.raises(ValueError, match="discretization must be disv or disu"):
        well.cellids("dis")

    line = np.array([(0.5, 1.0, 9.0), (9.5, 1.0, 1.0)])
    parts = layers.cells_along_line(line)
    length = np.linalg.norm(line[1] - line[0])
    assert parts.lengths.sum() == pytest.approx(length)
    np.testing.assert_allclose(parts.starts[1:], parts.starts[:-1] + parts.lengths[:-1])
    middles = line[0] + np.outer(
        (parts.starts + 0.5 * parts.lengths) / length, line[1] - line[0]
    )
    np.testing.assert_array_equal(
        parts.cells, mgu.cells_at_points(grid, middles[:, :2])
    )
    tops = np.vstack([layers.top, layers.botm[:-1]])
    assert (tops[parts.layers, parts.cells] >= middles[:, 2]).all()
    assert (layers.botm[parts.layers, parts.cells] <= middles[:, 2]).all()
    np.testing.assert_array_equal(parts.nodes, layers.nodes[parts.layers, parts.cells])
    assert set(parts.layers) == {0, 1, 2}

    with pytest.raises(ValueError, match="points must have 3 columns"):
        layers.cells_at_points([(1, 1)])
    with pytest.raises(ValueError, match="line must have 3 columns"):
        layers.cells_along_line([(1, 1), (2, 2)])


def test_ghost_nodes():
    mesh = mgu.generate(
        square_geometry(), maximum_area=0.5, minimum_angle=25, conforming_delaunay=True
    )
    found = mgu.grid_layers(mgu.voronoi_grid(mesh), 10.0, [5.0, 0.0]).ghost_nodes()
    assert (len(found.weights), found.left_out) == (0, 0)
    assert found.gncdata() == []

    grid = mgu.triangle_grid(mesh, "centroid")
    idomain = np.ones((2, len(grid.cells)), dtype=int)
    idomain[1, 0] = 0
    layers = mgu.grid_layers(grid, 10.0, [5.0, 0.0], idomain)
    found = layers.ghost_nodes()
    count = len(found.weights)
    assert count > 0
    assert found.left_out == 0
    assert found.cells.shape == found.layers.shape == found.nodes.shape == (count, 4)
    assert found.weights.shape == (count, 2)
    np.testing.assert_array_equal(
        found.layers, np.repeat(found.layers[:, :1], 4, axis=1)
    )
    np.testing.assert_array_equal(found.nodes, layers.nodes[found.layers, found.cells])
    assert (found.nodes >= 0).all()
    rows = found.gncdata()
    assert len(rows) == count
    assert rows[0][:4] == tuple(
        (int(k), int(c)) for k, c in zip(found.layers[0], found.cells[0], strict=True)
    )
    assert rows[0][4:] == pytest.approx(tuple(found.weights[0]))
    assert found.gncdata("disu", one_based=True)[0][:4] == tuple(
        (int(n) + 1,) for n in found.nodes[0]
    )
    with pytest.raises(ValueError, match="disv or disu"):
        found.gncdata("dis")


def test_shapes():
    mesh = mgu.generate(square_geometry())
    short = mgu.Mesh(mesh.vertices, mesh.triangles, area_limits=np.ones(3))
    with pytest.raises(ValueError, match="area_limits has 3 rows"):
        mgu.refine(short)
    flat = mgu.Mesh(mesh.vertices.reshape(-1), mesh.triangles)
    with pytest.raises(ValueError, match="vertices must have 2 columns"):
        mgu.refine(flat)
    markers = mgu.Mesh(
        mesh.vertices, mesh.triangles, segments=mesh.segments, segment_markers=[1]
    )
    with pytest.raises(ValueError, match="segment_markers has 1 rows"):
        mgu.refine(markers)
    fractional = mgu.Mesh(mesh.vertices, mesh.triangles + 0.5)
    with pytest.raises(ValueError, match="triangles must be whole numbers"):
        mgu.refine(fractional)
    unsegmented = mgu.Mesh(mesh.vertices, mesh.triangles, segment_markers=[1])
    with pytest.raises(ValueError, match="without segments"):
        mgu.refine(unsegmented)
    wrapped = mgu.Mesh(mesh.vertices, mesh.triangles.astype(np.int64) + 2**32)
    with pytest.raises(ValueError, match="triangles must be from"):
        mgu.refine(wrapped)
    with pytest.raises(ValueError, match="maximum_angle_splits must be"):
        mgu.refine(mesh, maximum_angle_splits=2**40)
    geometry = mgu.Geometry()
    with pytest.raises(ValueError, match="points must have 2 columns"):
        geometry.add_polygon([0, 0, 1])
    with pytest.raises(ValueError, match="point_count must be"):
        geometry.add_ring(1, 1, 0.5, 2**40)


def test_points_are_copied():
    # a list changed after it is added does not change the mesh
    square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
    geometry = mgu.Geometry()
    geometry.add_polygon(square)
    square[2] = [5.0, 5.0]
    assert mgu.generate(geometry).triangle_areas().sum() == pytest.approx(1.0)


def test_error():
    geometry = mgu.Geometry()
    geometry.add_points([(0, 0), (1, 0)])
    with pytest.raises(mgu.Error, match="at least three input vertices"):
        mgu.generate(geometry)


def test_warnings():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
    geometry.add_line([(12, 1), (15, 1)])
    with pytest.warns(mgu.MguWarning) as caught:
        mesh = mgu.generate(geometry, minimum_angle=25, conforming_delaunay=True)
    assert [str(warning.message) for warning in caught] == [
        "line 0 near (12, 1) is outside the polygons or inside a hole, "
        "and is left out of the mesh"
    ]
    # reported where the module was called
    assert caught[0].filename == __file__
    grid = mgu.voronoi_grid(mesh)
    outside = "the line from \\(12, 1\\) meets no cell of the grid"
    with pytest.warns(mgu.MguWarning, match=outside) as caught:
        assert len(mgu.cells_along_line(grid, [(12, 1), (15, 1)]).cells) == 0
    # through a helper of the module, still at the caller's line
    assert caught[0].filename == __file__
    with pytest.warns(mgu.MguWarning, match=outside):
        assert len(mgu.barrier_pairs(grid, [(12, 1), (15, 1)]).cells) == 0
    # raised as an error, the warning still frees the mesh
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(mgu.MguWarning):
            mgu.generate(geometry)
    # a call that leaves nothing out warns of nothing
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        mgu.cells_along_line(grid, [(1, 1), (9, 9)])


def test_cells_sequence(monkeypatch):
    monkeypatch.setattr(mgu, "CELL_BLOCK", 2)
    offsets = np.array([0, 3, 7, 10, 13, 17])
    corners = np.arange(17)
    cells = mgu.Cells(offsets, corners)
    expected = [corners[offsets[i] : offsets[i + 1]] for i in range(5)]
    assert len(cells) == 5
    assert [c.tolist() for c in cells] == [c.tolist() for c in expected]
    assert cells[-1].tolist() == expected[4].tolist()
    assert [c.tolist() for c in cells[1:4]] == [c.tolist() for c in expected[1:4]]
    with pytest.raises(IndexError):
        cells[5]


def test_join():
    def box(points):
        geometry = mgu.Geometry()
        geometry.add_polygon(points, marker=1)
        return mgu.generate(geometry, conforming_delaunay=True)

    left = box([(0, 0), (1, 0), (1, 0.5), (1, 1), (0, 1)])
    right = box([(1, 0), (2, 0), (2, 1), (1, 1), (1, 0.5)])
    joined = mgu.join([left, right])
    assert len(joined.vertices) == len(left.vertices) + len(right.vertices) - 3
    assert len(joined.triangles) == len(left.triangles) + len(right.triangles)
    assert len(mgu.voronoi_grid(joined).cells) == len(joined.vertices)
    # within a merge distance, a seam a little off still joins
    nudged = mgu.Mesh(**{**vars(right), "vertices": right.vertices + 1e-9})
    assert len(mgu.join([left, nudged], merge_distance=1e-6).vertices) == len(
        joined.vertices
    )
    assert len(mgu.join([]).vertices) == 0
    with pytest.raises(mgu.Error, match="on one side only"):
        mgu.join([left, box([(1, 0), (2, 0), (2, 1), (1, 1)])])


def test_boundary_points():
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (100, 0), (100, 100), (0, 100)], spacing=20.0)
    given = 20

    def on_boundary(mesh):
        x, y = mesh.vertices.T
        return int(np.sum((x == 0) | (x == 100) | (y == 0) | (y == 100)))

    kept = mgu.generate(geometry, maximum_area=10.0, boundary_points=False)
    assert on_boundary(kept) == given
    added = mgu.generate(geometry, maximum_area=10.0)
    assert on_boundary(added) > given


def test_basin_geometries():
    spacing = 10.0
    basins = [
        [(0, 150), (150, 150), (150, 300), (0, 300)],
        [(0, 0), (150, 0), (150, 150), (0, 150)],
        [(150, 0), (300, 0), (300, 300), (150, 300), (150, 150)],
    ]
    divides = [[(150, 150), (150, 300)], [(150, 150), (0, 150)], [(150, 150), (150, 0)]]
    geometries = mgu.basin_geometries(basins, divides, spacing, markers=[1, 2, 3])
    assert len(geometries) == 3
    meshes = [
        mgu.generate(
            geometry,
            maximum_area=0.64 * spacing**2,
            minimum_angle=28.0,
            conforming_delaunay=True,
            boundary_points=False,
        )
        for geometry in geometries
    ]
    joined = mgu.join(meshes)
    corners = mgu.voronoi_grid(joined).vertices
    for point in [(150, 150), (150, 300), (0, 150), (150, 0)]:
        assert np.hypot(*(corners - point).T).min() < 1e-9
    # the divides derived from the edges the basins share give the same vertices
    derived = mgu.join(
        [
            mgu.generate(
                geometry,
                maximum_area=0.64 * spacing**2,
                minimum_angle=28.0,
                conforming_delaunay=True,
                boundary_points=False,
            )
            for geometry in mgu.basin_geometries(
                basins, None, spacing, markers=[1, 2, 3]
            )
        ]
    )
    assert sorted(map(tuple, derived.vertices)) == sorted(map(tuple, joined.vertices))
    with pytest.raises(mgu.Error, match="basin 1 has no part"):
        mgu.basin_geometries(
            [
                [(0, 0), (100, 0), (100, 100), (0, 100)],
                [(100, 0), (200, 0), (200, 100), (100, 100)],
                [(200, 0), (400, 0), (400, 100), (200, 100)],
            ],
            [[(100, 0), (100, 100)]],
            spacing,
        )


def test_convergence_weights(tmp_path):
    grid = mgu.voronoi_grid(
        mgu.generate(
            square_geometry(),
            maximum_area=0.5,
            minimum_angle=28,
            conforming_delaunay=True,
        )
    )
    count = len(grid.cells)
    idomain = np.ones((2, count), dtype=int)
    idomain[1, 0] = 0
    layers = mgu.grid_layers(grid, 1.0, [0.0, -1.0], idomain=idomain)
    path = tmp_path / "inner.csv"

    def write(nodes, models=None):
        models = [1] * len(nodes) if models is None else models
        rows = "".join(f"{m},{n}\n" for m, n in zip(models, nodes, strict=True))
        path.write_text("solution_inner_dvmax_model,solution_inner_dvmax_node\n" + rows)

    # cell 5 twice, in layer 1 and layer 2, and cell 7 once, in DISV numbers
    write([6, count + 6, 8])
    weights = layers.convergence_weights(path, largest=11, rings=0)
    expected = np.ones(count, dtype=int)
    expected[[5, 7]] = [11, 6]
    assert np.array_equal(weights, expected)
    # the same cells by their DISU nodes
    nodes = [layers.nodes[0, 5], layers.nodes[1, 5], layers.nodes[0, 7]]
    write([int(n) + 1 for n in nodes])
    assert np.array_equal(
        layers.convergence_weights(path, "disu", largest=11, rings=0), expected
    )
    # one ring weights cell 5's neighbors as cell 5
    connections = mgu.cell_connections(grid)
    around = connections.cells[connections.offsets[5] : connections.offsets[6]]
    weights = layers.convergence_weights(path, "disu", largest=11, rings=1)
    assert np.all(weights[around] == 11)
    assert weights.min() == 1
    write([6, 6], models=[1, 2])
    with pytest.raises(ValueError, match="more than one model"):
        layers.convergence_weights(path)
    write([2 * count + 1])
    with pytest.raises(ValueError, match="not in the layers"):
        layers.convergence_weights(path)
    # one row, with node 0 for no change, gives all 1
    write([0])
    assert np.all(layers.convergence_weights(path) == 1)
    path.write_text("solution_inner_dvmax_model,solution_inner_dvmax_node\n1,\n")
    with pytest.raises(ValueError, match="blank or unreadable"):
        layers.convergence_weights(path)
    # an outer file, its package column empty
    path.write_text(
        "nouter,solution_outer_dvmax_model,solution_outer_dvmax_package,"
        "solution_outer_dvmax_node\n1,1,,6\n2,1,,8\n"
    )
    weights = layers.convergence_weights(path, largest=11, rings=0)
    assert weights[5] == weights[7] == 11
    for arguments in ({"discretization": "dis"}, {"largest": 0}, {"rings": -1}):
        with pytest.raises(ValueError):
            layers.convergence_weights(path, **arguments)
    write([])
    with pytest.raises(ValueError, match="holds no iteration"):
        layers.convergence_weights(path)
    path.write_text("a,b\n1,2\n")
    with pytest.raises(ValueError, match="not an IMS CSV file"):
        layers.convergence_weights(path)


def test_cell_polygons():
    spacing = 10.0
    basins = [
        [(0, 150), (150, 150), (150, 300), (0, 300)],
        [(0, 0), (150, 0), (150, 150), (0, 150)],
        [(150, 0), (300, 0), (300, 300), (150, 300), (150, 150)],
    ]
    meshes = [
        mgu.generate(
            geometry,
            maximum_area=0.64 * spacing**2,
            minimum_angle=28.0,
            conforming_delaunay=True,
            boundary_points=False,
        )
        for geometry in mgu.basin_geometries(basins, None, spacing)
    ]
    grid = mgu.voronoi_grid(mgu.join(meshes))
    found = mgu.cell_polygons(grid, basins)
    assert sorted(set(found)) == [0, 1, 2]
    # no cell crosses a divide, so each lies in its basin's box
    for cell, basin in zip(grid.cells, found, strict=True):
        x, y = grid.vertices[cell].T
        low, high = np.min(basins[basin], axis=0), np.max(basins[basin], axis=0)
        assert np.all((x >= low[0] - 1e-9) & (x <= high[0] + 1e-9))
        assert np.all((y >= low[1] - 1e-9) & (y <= high[1] + 1e-9))
    with pytest.raises(mgu.Error, match="is in no polygon"):
        mgu.cell_polygons(grid, basins[:2])
    with pytest.raises(mgu.Error, match="polygon 0 has 2 points"):
        mgu.cell_polygons(grid, [[(0, 0), (1, 1)]])


def test_balanced_submodels():
    grid = mgu.voronoi_grid(
        mgu.generate(
            square_geometry(),
            maximum_area=0.05,
            minimum_angle=28,
            conforming_delaunay=True,
        )
    )
    layers = mgu.grid_layers(grid, 1.0, [0.0])
    if not mgu.has_metis():
        with pytest.raises(mgu.Error, match="without METIS"):
            layers.balanced_submodels(2)
        return
    models = layers.balanced_submodels(3)
    assert len(models) == len(grid.cells)
    assert np.bincount(models).min() > 0
    with pytest.raises(mgu.Error, match="the submodel count is 0"):
        layers.balanced_submodels(0)
    # a fault across the middle and a lake's cells each stay in one submodel
    fault = mgu.barrier_pairs(grid, [(5.03, 0.5), (5.03, 9.5)])
    x, y = np.asarray(grid.centers).T
    lake = np.flatnonzero(np.hypot(x - 2.0, y - 7.0) < 1.0)
    assert len(fault.cells) and len(lake) > 1
    models = layers.balanced_submodels(3, together=[fault, lake])
    assert np.all(models[fault.cells[:, 0]] == models[fault.cells[:, 1]])
    assert len(set(models[lake])) == 1
    assert np.bincount(models).min() > 0
    # heavy weights in the middle keep the split in two out of it
    middle = np.abs(x - 5.0) < 1.0
    weights = np.where(middle, 1000, 1)
    connections = mgu.cell_connections(grid)
    first = np.repeat(np.arange(len(grid.cells)), np.diff(connections.offsets))
    inside = middle[first] & middle[connections.cells]

    def cut(models):
        return np.count_nonzero(inside & (models[first] != models[connections.cells]))

    plain = cut(layers.balanced_submodels(2))
    assert plain > 0
    assert cut(layers.balanced_submodels(2, weights=weights)) < plain
    with pytest.raises(mgu.Error, match="keeps"):
        layers.balanced_submodels(2, together=[np.arange(len(grid.cells) * 3 // 4)])
    with pytest.raises(ValueError, match="weights must have"):
        layers.balanced_submodels(2, weights=[1, 1])


def test_submodel_maps():
    grid = mgu.voronoi_grid(
        mgu.generate(square_geometry(), maximum_area=0.5, conforming_delaunay=True)
    )
    x, y = np.asarray(grid.centers).T
    # two layers, the lower with its south edge out of the model, split
    # east-west so both submodels have inactive cells
    idomain = np.ones((2, len(grid.cells)), dtype=int)
    idomain[1, y < 3.0] = 0
    layers = mgu.grid_layers(grid, 1.0, [0.0, -1.0], idomain)
    models = (x > 5.0).astype(int)
    submodels = layers.split(models)
    np.testing.assert_array_equal(submodels.model_of_cell, models)
    for cells in submodels.cells:
        np.testing.assert_array_equal(
            submodels.local_cell[cells], np.arange(len(cells))
        )
    # the node maps are inverses of each other
    node_models, local = submodels.node_models()
    assert len(node_models) == len(layers.disu.cells)
    for model in range(2):
        whole = submodels.whole_nodes(model)
        np.testing.assert_array_equal(node_models[whole], model)
        np.testing.assert_array_equal(local[whole], np.arange(len(whole)))
    # gather rebuilds a whole array from cell arrays or node arrays
    value = np.arange(layers.idomain.size, dtype=float).reshape(layers.idomain.shape)
    expected = np.where(layers.idomain > 0, value, -1.0)
    by_cell = [value[:, cells] for cells in submodels.cells]
    np.testing.assert_array_equal(submodels.gather(by_cell, fill=-1.0), expected)
    node_value = value[layers.disu.layers, layers.disu.cells]
    by_node = [node_value[submodels.whole_nodes(model)] for model in range(2)]
    np.testing.assert_array_equal(submodels.gather(by_node, fill=-1.0), expected)
    with pytest.raises(ValueError, match="there must be 2 arrays"):
        submodels.gather(by_cell[:1])
    with pytest.raises(ValueError, match="the array of submodel 0 must have"):
        submodels.gather([[1.0], by_cell[1]])


def test_geometry_identity():
    a, b = square_geometry(), square_geometry()
    assert a == a and a != b
    assert {a: "basin"}[a] == "basin"


def test_geometry_values():
    geometry = mgu.Geometry()
    with pytest.raises(ValueError, match="y must be a number"):
        geometry.add_hole(5, "a")
    with pytest.raises(ValueError, match="x must be a number"):
        geometry.add_hole(10**400, 0)
    with pytest.raises(ValueError, match="x must be a number"):
        geometry.add_hole("5", 5)
    with pytest.raises(ValueError, match="area_limit must be a number"):
        geometry.add_region(1, 1, area_limit=None)
    with pytest.raises(ValueError, match="point_count must be"):
        geometry.add_ring(5, 5, 1, float("inf"))
    with pytest.raises(ValueError, match="threads must be"):
        mgu.set_threads(float("inf"))


def test_grid_handles_freed(monkeypatch):
    mesh = mgu.generate(square_geometry(), conforming_delaunay=True)
    grid = mgu.voronoi_grid(mesh)
    api = mgu._api()
    free = api.mgu_grid_free
    freed = []

    def counted(handle):
        freed.append(handle)
        free(handle)

    monkeypatch.setattr(api, "mgu_grid_free", counted)
    cell_count = len(grid.cells)
    bad = mgu.Grid(
        grid.vertices,
        grid.cells,
        grid.centers,
        grid.sources,
        grid.attributes,
        np.array(["a"] * cell_count),
    )
    with pytest.raises(ValueError):
        mgu.cell_connections(bad)
    assert len(freed) == 1
    short = mgu.Grid(
        grid.vertices, grid.cells, grid.centers[:3], grid.sources, grid.attributes
    )
    with pytest.raises(ValueError, match="centers has 3 rows"):
        mgu.voronoi_layers([grid, short], 10.0, [5.0, 0.0])
    assert len(freed) == 2
