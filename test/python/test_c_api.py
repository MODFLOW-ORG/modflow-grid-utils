"""
Tests the C API through ctypes.

The library is named by the MGU_LIBRARY environment variable,
which meson test sets.

Cases:
  - test_version       : the version string matches the version numbers,
                         and null arguments are ignored.
  - test_triangle      : Triangle's version is 1.6 and its release is set.
  - test_license       : the license names CC0, and Triangle's copyright
                         names its author and its terms.
  - test_mesh          : a mesh of the unit square reports its counts and
                         clears the last error of an earlier failure, with
                         no warnings.
  - test_empty_mesh    : a mesh with no vertices or triangles is valid.
  - test_field_area_limits : a field of 2 x on the unit square limits both
                         triangles to an equilateral triangle's area across
                         which it changes by the change; wrong counts and a
                         change of 0 are invalid arguments or errors.
  - test_mesh_error    : a clockwise triangle, a corner out of range, and a
                         vertex not finite are errors with their reason, and
                         the mesh is null.
  - test_neighbors     : a mesh takes neighbors across its edges and rejects
                         wrong ones and a wrong count, unchanged.
  - test_invalid       : null pointers and negative counts are invalid
                         arguments, and the mesh is null.
  - test_fixed_vertices : a mesh takes fixed vertices and returns them, and
                         rejects one out of range, a negative or wrong count,
                         and a null array, unchanged; it has no given
                         segments until set, takes and returns them, and
                         rejects an end out of range.
  - test_grid          : the Voronoi and triangle grids of a square report
                         their counts, clockwise cells, centers, and sources;
                         wrong counts, a bad center, and null pointers are
                         invalid arguments, and the grid is null.
  - test_grid_create   : a grid from arrays maps a line to its cells, warns
                         of a line beyond it, maps a line along the cells'
                         face to both, marked shared, or without the option
                         to the left cell only, and a line of one point is
                         an error; bad offsets and null pointers are invalid
                         arguments, and the result is null.
  - test_barrier_pairs : a line across the face of two cells pairs them, the
                         left first; a count mismatch and null pointers are
                         invalid arguments, and a failure leaves the result
                         null.
  - test_connections   : two cells side by side connect through their shared
                         face; a center past the face is an error, wrong
                         counts and null pointers are invalid arguments, and
                         the result is null.
  - test_grid_quality  : two cells whose centers are offset across their face
                         report the angle from perpendicular and bisect it;
                         wrong counts and null pointers are invalid arguments.
  - test_split_layers  : a triangle split once gives five cells; layers of
                         the two triangles and of those five overlap part to
                         whole, with the bottoms above as tops, give seven
                         DISU nodes, and wrong counts, layers, and levels are
                         invalid arguments or errors; the same cells marked
                         as Voronoi cells layer over themselves.
  - test_structured_and_merged : a structured grid of 2 by 1 rectangles and a
                         grid beside it merge into one; wrong counts and
                         parts are invalid arguments.
  - test_write_geojson_vtk : two cells write as GeoJSON with a named value
                         and as VTK prisms; a wrong value count is an invalid
                         argument.
  - test_write_file_errors : a target that is a directory is an error, not
                         an internal one; a partial file that cannot be
                         opened is an error and is left in place.
  - test_full_connectivity : MGU_FULL joins overlapping cells with IHC 2 and
                         makes ghost nodes an error; a barrier and a vertical
                         fault on a face pair the same cells, and a negative
                         trace count is an error; another value is an error.
  - test_ghost_node_tolerance : the tolerance is 1e-9 by default and reads
                         back as set; two cells whose centers' line is
                         tilted by a sine of 0.02 need a ghost node (left
                         out, with no cells to interpolate it) in each of
                         two layers at 0.01 and
                         none at 0.03, counted again after each change; a
                         negative, 1, or NaN tolerance is an error that
                         keeps it.
  - test_layers        : two layers of two cells give four DISU nodes with
                         their horizontal and vertical connections; a
                         minimum thickness makes a thin cell pass-through, a
                         crossing bottom is an error naming its cell and
                         layer, and wrong counts and null pointers are
                         invalid arguments; a grid whose cells cannot be
                         connected has layers, and an error for DISU; new
                         elevations make a thin cell pass-through, and the
                         first elevations restore it.
  - test_submodels    : two layers of two cells split into one cell each
                         give two submodels of two nodes and one exchange of
                         a connection in each layer, with the whole face's
                         distances, width, and angle, and no ghost nodes, its
                         centers being on the face's normal; a negative
                         submodel, one not below the cell count, a submodel
                         without cells, and a submodel or exchange that does
                         not exist are errors, a wrong count and null
                         pointers invalid arguments, and the result is null;
                         the grouped METIS split of both cells together into
                         two, a negative group count, or a first group
                         offset not 0 is an error, and a null output an
                         invalid argument.
  - test_layer_cells   : points and a line with elevations in two layers of
                         two cells, one inactive, give their cells in the
                         layers and the nodes of those cells, -1 outside;
                         wrong counts and null pointers are invalid
                         arguments, and the result is null.
  - test_hybrid_grid   : a square's Voronoi cell around its middle vertex, and
                         a cell from each triangle; the feature vertices of
                         its marked segment; wrong counts, a bad center, and
                         null pointers are invalid arguments.
  - test_ghost_nodes   : three cells side by side, the middle one's center
                         lowered, put a ghost node for each connection in the
                         middle cell, halfway between the outer centers; a
                         wrong count and null pointers are invalid arguments.
  - test_vertex_values : values at a square's corners give the plane's value
                         at each triangle's centroid; a wrong count is an
                         invalid argument.
  - test_write_disv    : a grid writes a DISV file with its cells and the
                         layer elevations; null pointers and a layer count
                         below 1 are invalid arguments, and a missing
                         directory is an error that leaves no file.
  - test_basin_geometries : two squares split by a divide give two geometry
                         handles, which add to other geometry and to
                         themselves; a null or negative argument, or offsets
                         that decrease or start above 0, is an invalid
                         argument, and no divide or one that does not split
                         the basins an error, with every handle NULL; the
                         divide derived from the shared edge gives two
                         handles, and a spacing of 0 is an error.
  - test_mesh_generate_flags : meshing flags 3 are accepted, and 4 and -1 are
                         invalid arguments with the mesh NULL; a maximum
                         area is each triangle's limit, none gives no limits,
                         and the wrong count is an invalid argument.
  - test_checked_values : a grid given counterclockwise is returned
                         clockwise; offsets that rise past the corners, a top
                         or vertex that is not finite, and refining flags
                         other than 0 or 1 are rejected, writing no file;
                         segments set without markers are found by marker 0.
  - test_join          : two triangles sharing an edge join into a mesh of
                         four vertices; a negative count and null pointers
                         are invalid arguments, and the result is null.
  - test_improve       : an interior vertex moves to the middle of a square
                         unless it is fixed; a bad smoothing and a null result
                         pointer are invalid arguments, and the result is null.
  - test_centroid_offsets : a square's off-center vertex has an offset from
                         its Voronoi cell's centroid that Voronoi smoothing
                         all but removes; null pointers are invalid.
"""

import ctypes
import math
import re

import pytest
from mgu._library import (
    CELL_LENGTHS_POINTER,
    CELL_PAIRS_POINTER,
    CONNECTIONS_POINTER,
    ERROR,
    GEOMETRY_POINTER,
    GRID_POINTER,
    INVALID_ARGUMENT,
    LAYER_GRIDS_POINTER,
    LAYERS_POINTER,
    MESH_POINTER,
    OK,
    SUBMODELS_POINTER,
)


def not_null(pointer_type=MESH_POINTER):
    """A pointer that is not null, a mesh's unless another type is given, to
    check that a failure resets it."""
    return ctypes.cast(ctypes.c_void_p(1), pointer_type)


def create_mesh(library, vertex_xy, triangle_corners):
    """Create a mesh and return its status and pointer."""
    vertices = (ctypes.c_double * len(vertex_xy))(*vertex_xy)
    corners = (ctypes.c_int * len(triangle_corners))(*triangle_corners)
    mesh = not_null()
    status = library.mgu_mesh_create(
        len(vertex_xy) // 2,
        vertices,
        len(triangle_corners) // 3,
        corners,
        ctypes.byref(mesh),
    )
    return status, mesh


def test_version(library):
    numbers = [ctypes.c_int(-1) for _ in range(3)]
    library.mgu_version_numbers(*[ctypes.byref(n) for n in numbers])
    version = library.mgu_version().decode()
    # a pre-release (0.2.0a1) adds a suffix the numbers leave out
    numeric = ".".join(str(n.value) for n in numbers)
    assert re.fullmatch(re.escape(numeric) + r"((a|b|rc)(0|[1-9]\d*))?", version)
    library.mgu_version_numbers(None, None, None)


def test_triangle(library):
    assert library.mgu_triangle_version() == b"1.6"
    assert library.mgu_triangle_release().startswith(b"1.6.")


def test_license(library):
    assert b"CC0 1.0" in library.mgu_license()
    notice = library.mgu_triangle_copyright()
    assert b"Jonathan Richard Shewchuk" in notice
    assert b"commercial system" in notice


def test_mesh(library):
    status, _ = create_mesh(library, [0.0, 0.0, 1.0, 0.0, 1.0, 1.0], [0, 2, 1])
    assert status == ERROR
    status, mesh = create_mesh(
        library, [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0], [0, 1, 2, 0, 2, 3]
    )
    try:
        assert status == OK
        assert library.mgu_last_error() == b""
        assert library.mgu_warning_count() == 0
        assert library.mgu_warning(0) is None
        vertex_count = ctypes.c_int(-1)
        triangle_count = ctypes.c_int(-1)
        status = library.mgu_mesh_counts(
            mesh, ctypes.byref(vertex_count), ctypes.byref(triangle_count)
        )
        assert status == OK
        assert (vertex_count.value, triangle_count.value) == (4, 2)
    finally:
        library.mgu_mesh_free(mesh)


def test_field_area_limits(library):
    status, mesh = create_mesh(
        library, [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0], [0, 1, 2, 0, 2, 3]
    )
    assert status == OK
    try:
        values = (ctypes.c_double * 4)(0.0, 2.0, 2.0, 0.0)
        limits = (ctypes.c_double * 2)()
        status = library.mgu_mesh_field_area_limits(
            mesh, 4, values, 0.5, 0.0, 2, limits
        )
        assert status == OK
        # a gradient of 2, so a side of 0.25
        assert list(limits) == pytest.approx([math.sqrt(3) / 4 * 0.0625] * 2)
        status = library.mgu_mesh_field_area_limits(
            mesh, 3, values, 0.5, 0.0, 2, limits
        )
        assert status == INVALID_ARGUMENT
        status = library.mgu_mesh_field_area_limits(
            mesh, 4, values, 0.0, 0.0, 2, limits
        )
        assert status == ERROR
    finally:
        library.mgu_mesh_free(mesh)


def test_empty_mesh(library):
    status, mesh = create_mesh(library, [], [])
    try:
        assert status == OK
        vertex_count = ctypes.c_int(-1)
        triangle_count = ctypes.c_int(-1)
        status = library.mgu_mesh_counts(
            mesh, ctypes.byref(vertex_count), ctypes.byref(triangle_count)
        )
        assert status == OK
        assert (vertex_count.value, triangle_count.value) == (0, 0)
    finally:
        library.mgu_mesh_free(mesh)


def test_mesh_error(library):
    status, mesh = create_mesh(library, [0.0, 0.0, 1.0, 0.0, 1.0, 1.0], [0, 2, 1])
    assert status == ERROR
    assert not mesh
    assert b"triangle 0 is not counterclockwise" in library.mgu_last_error()
    status, mesh = create_mesh(library, [0.0, 0.0, 1.0, 0.0, 1.0, 1.0], [0, 1, 3])
    assert status == ERROR
    assert not mesh
    assert b"refers to vertex 3" in library.mgu_last_error()
    status, mesh = create_mesh(library, [0.0, 0.0, math.nan, 0.0], [])
    assert status == ERROR
    assert not mesh
    assert library.mgu_last_error() == (b"vertex 1 has a coordinate that is not finite")


def test_neighbors(library):
    status, mesh = create_mesh(
        library, [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0], [0, 1, 2, 0, 2, 3]
    )
    try:
        assert status == OK
        right = (ctypes.c_int * 6)(-1, 1, -1, -1, -1, 0)
        wrong = (ctypes.c_int * 6)(-1, -1, -1, -1, -1, 0)
        assert library.mgu_mesh_set_neighbors(mesh, 2, right) == OK
        assert library.mgu_mesh_set_neighbors(mesh, 2, wrong) == ERROR
        assert library.mgu_last_error().startswith(
            b"triangle 0 has neighbor -1 opposite corner 1"
        )
        status = library.mgu_mesh_set_neighbors(mesh, 1, right)
        assert status == INVALID_ARGUMENT
        assert library.mgu_last_error() == (
            b"the triangle count is 1, but the mesh has 2 triangles"
        )
        status = library.mgu_mesh_set_neighbors(mesh, 2, None)
        assert status == INVALID_ARGUMENT
    finally:
        library.mgu_mesh_free(mesh)


def test_invalid(library):
    status = library.mgu_mesh_create(0, None, 0, None, None)
    assert status == INVALID_ARGUMENT
    assert library.mgu_last_error() == b"the mesh pointer is null"
    vertices = (ctypes.c_double * 6)(0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
    for arguments, reason in (
        ((-1, None, 0, None), b"vertex count is negative (-1)"),
        ((0, None, -2, None), b"triangle count is negative (-2)"),
        ((3, None, 0, None), b"vertex coordinate pointer is null"),
        ((3, vertices, 1, None), b"triangle corner pointer is null"),
    ):
        mesh = not_null()
        status = library.mgu_mesh_create(*arguments, ctypes.byref(mesh))
        assert status == INVALID_ARGUMENT
        assert not mesh
        assert reason in library.mgu_last_error()
    count = ctypes.c_int()
    status = library.mgu_mesh_counts(None, ctypes.byref(count), ctypes.byref(count))
    assert status == INVALID_ARGUMENT
    assert library.mgu_last_error() == b"the mesh pointer is null"
    status, mesh = create_mesh(library, [], [])
    try:
        status = library.mgu_mesh_counts(mesh, None, ctypes.byref(count))
        assert status == INVALID_ARGUMENT
        assert b"vertex count pointer is null" in library.mgu_last_error()
        status = library.mgu_mesh_counts(mesh, ctypes.byref(count), None)
        assert status == INVALID_ARGUMENT
        assert b"triangle count pointer is null" in library.mgu_last_error()
    finally:
        library.mgu_mesh_free(mesh)
    library.mgu_mesh_free(None)


def square_with_center(library, x, y):
    """A unit square with one interior vertex, in four triangles."""
    return create_mesh(
        library,
        [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, x, y],
        [0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4],
    )


def fixed_of(library, mesh):
    count = ctypes.c_int(-1)
    assert library.mgu_mesh_fixed_vertex_count(mesh, ctypes.byref(count)) == OK
    fixed = (ctypes.c_int * max(count.value, 1))()
    assert library.mgu_mesh_fixed_vertices(mesh, count.value, fixed) == OK
    return list(fixed)[: count.value]


def test_fixed_vertices(library):
    status, mesh = square_with_center(library, 0.3, 0.4)
    try:
        assert status == OK
        assert fixed_of(library, mesh) == []
        fixed = (ctypes.c_int * 2)(4, 1)
        assert library.mgu_mesh_set_fixed_vertices(mesh, 2, fixed) == OK
        assert fixed_of(library, mesh) == [4, 1]
        out_of_range = (ctypes.c_int * 1)(5)
        status = library.mgu_mesh_set_fixed_vertices(mesh, 1, out_of_range)
        assert status == ERROR
        assert b"fixed vertex 5 is not a vertex of the mesh" in (
            library.mgu_last_error()
        )
        status = library.mgu_mesh_set_fixed_vertices(mesh, -1, fixed)
        assert status == INVALID_ARGUMENT
        status = library.mgu_mesh_set_fixed_vertices(mesh, 1, None)
        assert status == INVALID_ARGUMENT
        assert fixed_of(library, mesh) == [4, 1]
        status = library.mgu_mesh_fixed_vertices(mesh, 1, fixed)
        assert status == INVALID_ARGUMENT
        # the input segments, none until set
        count = ctypes.c_int(-1)
        assert library.mgu_mesh_input_segment_count(mesh, ctypes.byref(count)) == OK
        assert count.value == 0
        ends = (ctypes.c_int * 4)(0, 4, 4, 2)
        assert library.mgu_mesh_set_input_segments(mesh, 2, ends) == OK
        read = (ctypes.c_int * 4)()
        assert library.mgu_mesh_input_segments(mesh, 2, read) == OK
        assert list(read) == [0, 4, 4, 2]
        status = library.mgu_mesh_set_input_segments(mesh, 1, (ctypes.c_int * 2)(0, 9))
        assert status == ERROR
        assert b"input segment end 9" in library.mgu_last_error()
        assert library.mgu_mesh_input_segments(mesh, 1, read) == (INVALID_ARGUMENT)
    finally:
        library.mgu_mesh_free(mesh)


def improved_center(library, mesh):
    improved = not_null()
    status = library.mgu_mesh_improve(
        mesh, 0, 0.0, 0.0, 100, 1e-4, 0.2, ctypes.byref(improved)
    )
    assert status == OK
    try:
        xy = (ctypes.c_double * 10)()
        assert library.mgu_mesh_vertices(improved, 5, xy) == OK
        return xy[8], xy[9]
    finally:
        library.mgu_mesh_free(improved)


def test_improve(library):
    status, mesh = square_with_center(library, 0.3, 0.4)
    try:
        assert status == OK
        x, y = improved_center(library, mesh)
        assert math.isclose(x, 0.5, abs_tol=1e-3)
        assert math.isclose(y, 0.5, abs_tol=1e-3)
        fixed = (ctypes.c_int * 1)(4)
        assert library.mgu_mesh_set_fixed_vertices(mesh, 1, fixed) == OK
        assert improved_center(library, mesh) == (0.3, 0.4)
        improved = not_null()
        status = library.mgu_mesh_improve(
            mesh, 3, 0.0, 0.0, 100, 1e-4, 0.2, ctypes.byref(improved)
        )
        assert status == INVALID_ARGUMENT
        assert not improved
        assert b"the smoothing is 3" in library.mgu_last_error()
        status = library.mgu_mesh_improve(mesh, 0, 0.0, 0.0, 100, 1e-4, 0.2, None)
        assert status == INVALID_ARGUMENT
    finally:
        library.mgu_mesh_free(mesh)


def test_centroid_offsets(library):
    status, mesh = square_with_center(library, 0.3, 0.4)
    try:
        assert status == OK
        mean, largest = ctypes.c_double(), ctypes.c_double()
        assert (
            library.mgu_mesh_centroid_offsets(
                mesh, ctypes.byref(mean), ctypes.byref(largest)
            )
            == OK
        )
        # the center is the one vertex inside
        assert mean.value == largest.value > 0.0
        before = mean.value
        improved = not_null()
        status = library.mgu_mesh_improve(
            mesh, 2, 0.0, 0.0, 100, 0.0, 0.2, ctypes.byref(improved)
        )
        assert status == OK
        try:
            assert (
                library.mgu_mesh_centroid_offsets(
                    improved, ctypes.byref(mean), ctypes.byref(largest)
                )
                == OK
            )
            assert mean.value < 0.01 * before
        finally:
            library.mgu_mesh_free(improved)
        status = library.mgu_mesh_centroid_offsets(mesh, None, largest)
        assert status == INVALID_ARGUMENT
        status = library.mgu_mesh_centroid_offsets(mesh, mean, None)
        assert status == INVALID_ARGUMENT
        status = library.mgu_mesh_centroid_offsets(None, mean, largest)
        assert status == INVALID_ARGUMENT
    finally:
        library.mgu_mesh_free(mesh)


def test_grid(library):
    status, mesh = square_with_center(library, 0.5, 0.5)
    try:
        assert status == OK
        for build in (
            lambda grid: library.mgu_mesh_voronoi_grid(mesh, grid),
            lambda grid: library.mgu_mesh_triangle_grid(mesh, 1, grid),
        ):
            grid = not_null(GRID_POINTER)
            assert build(ctypes.byref(grid)) == OK
            try:
                counts = [ctypes.c_int(-1) for _ in range(3)]
                status = library.mgu_grid_counts(
                    grid, *[ctypes.byref(count) for count in counts]
                )
                assert status == OK
                vertex_count, cell_count, corner_count = (c.value for c in counts)
                xy = (ctypes.c_double * (2 * vertex_count))()
                assert library.mgu_grid_vertices(grid, vertex_count, xy) == OK
                offsets = (ctypes.c_int * (cell_count + 1))()
                corners = (ctypes.c_int * corner_count)()
                status = library.mgu_grid_cells(
                    grid, cell_count, offsets, corner_count, corners
                )
                assert status == OK
                assert offsets[cell_count] == corner_count
                for cell in range(cell_count):
                    ring = corners[offsets[cell] : offsets[cell + 1]]
                    x = [xy[2 * v] for v in ring]
                    y = [xy[2 * v + 1] for v in ring]
                    twice = sum(
                        x[i] * y[(i + 1) % len(ring)] - x[(i + 1) % len(ring)] * y[i]
                        for i in range(len(ring))
                    )
                    assert twice < 0
                centers = (ctypes.c_double * (2 * cell_count))()
                assert library.mgu_grid_centers(grid, cell_count, centers) == OK
                sources = (ctypes.c_int * cell_count)()
                assert library.mgu_grid_sources(grid, cell_count, sources) == OK
                assert list(sources) == list(range(cell_count))
                count = ctypes.c_int(-1)
                status = library.mgu_grid_attribute_count(grid, ctypes.byref(count))
                assert (status, count.value) == (OK, 0)
                assert library.mgu_grid_attributes(grid, 0, None) == OK
                status = library.mgu_grid_vertices(grid, vertex_count + 1, xy)
                assert status == INVALID_ARGUMENT
                assert (
                    library.mgu_last_error()
                    == (
                        f"the vertex count is {vertex_count + 1}, but the grid has "
                        f"{vertex_count}"
                    ).encode()
                )
                status = library.mgu_grid_cells(
                    grid, cell_count, offsets, corner_count - 1, corners
                )
                assert status == INVALID_ARGUMENT
            finally:
                library.mgu_grid_free(grid)
        # the Voronoi grid has a cell per vertex, the triangle grid one per
        # triangle
        grid = GRID_POINTER()
        assert library.mgu_mesh_voronoi_grid(mesh, ctypes.byref(grid)) == OK
        counts = [ctypes.c_int() for _ in range(3)]
        library.mgu_grid_counts(grid, *[ctypes.byref(c) for c in counts])
        library.mgu_grid_free(grid)
        assert counts[1].value == 5
        grid = not_null(GRID_POINTER)
        status = library.mgu_mesh_triangle_grid(mesh, 2, ctypes.byref(grid))
        assert status == INVALID_ARGUMENT
        assert not grid
        assert b"the center is 2" in library.mgu_last_error()
        assert library.mgu_mesh_voronoi_grid(mesh, None) == INVALID_ARGUMENT
        grid = not_null(GRID_POINTER)
        status = library.mgu_mesh_voronoi_grid(None, ctypes.byref(grid))
        assert status == INVALID_ARGUMENT
        assert not grid
    finally:
        library.mgu_mesh_free(mesh)


def test_grid_create(library):
    # the unit square as two cells, split at x = 0.5
    xy = (ctypes.c_double * 12)(0, 0, 0.5, 0, 1, 0, 1, 1, 0.5, 1, 0, 1)
    offsets = (ctypes.c_int * 3)(0, 4, 8)
    corners = (ctypes.c_int * 8)(0, 5, 4, 1, 1, 4, 3, 2)
    centers = (ctypes.c_double * 4)(0.25, 0.5, 0.75, 0.5)
    grid = not_null(GRID_POINTER)
    status = library.mgu_grid_create(
        6, xy, 2, offsets, 8, corners, centers, ctypes.byref(grid)
    )
    assert status == OK
    try:
        # a line beyond the square warns, until the next call
        outside = (ctypes.c_double * 4)(2, 0.5, 3, 0.5)
        result = not_null(CELL_LENGTHS_POINTER)
        status = library.mgu_grid_cells_along_line(
            grid, 2, outside, ctypes.byref(result)
        )
        assert status == OK
        library.mgu_cell_lengths_free(result)
        assert library.mgu_warning_count() == 1
        assert library.mgu_warning(0) == (
            b"the line from (2, 0.5) meets no cell of the grid"
        )
        assert library.mgu_warning(1) is None
        count = ctypes.c_int()
        assert (
            library.mgu_grid_counts(
                grid, ctypes.byref(count), ctypes.byref(count), ctypes.byref(count)
            )
            == OK
        )
        assert library.mgu_warning_count() == 0
        line = (ctypes.c_double * 4)(0, 0.5, 1, 0.5)
        result = not_null(CELL_LENGTHS_POINTER)
        status = library.mgu_grid_cells_along_line(grid, 2, line, ctypes.byref(result))
        assert status == OK
        try:
            count = ctypes.c_int(-1)
            assert library.mgu_cell_lengths_count(result, ctypes.byref(count)) == OK
            assert count.value == 2
            cells = (ctypes.c_int * 2)()
            starts = (ctypes.c_double * 2)()
            lengths = (ctypes.c_double * 2)()
            status = library.mgu_cell_lengths(result, 2, cells, starts, lengths)
            assert status == OK
            assert list(cells) == [0, 1]
            assert list(starts) == pytest.approx([0.0, 0.5])
            assert list(lengths) == pytest.approx([0.5, 0.5])
            status = library.mgu_cell_lengths(result, 3, cells, starts, lengths)
            assert status == INVALID_ARGUMENT
            status = library.mgu_cell_lengths(result, 2, None, starts, lengths)
            assert status == INVALID_ARGUMENT
            assert library.mgu_cell_lengths_count(result, None) == INVALID_ARGUMENT
            status = library.mgu_cell_lengths_count(None, ctypes.byref(count))
            assert status == INVALID_ARGUMENT
        finally:
            library.mgu_cell_lengths_free(result)
        result = not_null(CELL_LENGTHS_POINTER)
        status = library.mgu_grid_cells_along_line(grid, 1, line, ctypes.byref(result))
        assert status == ERROR
        assert not result
        assert b"the line has 1 points" in library.mgu_last_error()
        # up the face at x = 0.5, in both cells, the left first, shared
        face = (ctypes.c_double * 4)(0.5, 0, 0.5, 1)
        status = library.mgu_grid_cells_along_line_both_sides(
            grid, 2, face, 1, ctypes.byref(result)
        )
        assert status == OK
        try:
            cells = (ctypes.c_int * 2)()
            starts = (ctypes.c_double * 2)()
            lengths = (ctypes.c_double * 2)()
            shared = (ctypes.c_int * 2)()
            assert library.mgu_cell_lengths(result, 2, cells, starts, lengths) == OK
            assert list(cells) == [0, 1]
            assert list(lengths) == pytest.approx([1.0, 1.0])
            assert library.mgu_cell_lengths_on_shared_faces(result, 2, shared) == OK
            assert list(shared) == [1, 1]
            for arguments in (
                (result, 3, shared),
                (result, 2, None),
                (None, 2, shared),
            ):
                status = library.mgu_cell_lengths_on_shared_faces(*arguments)
                assert status == INVALID_ARGUMENT
        finally:
            library.mgu_cell_lengths_free(result)
        # without the option, in the left cell only, not shared
        status = library.mgu_grid_cells_along_line_both_sides(
            grid, 2, face, 0, ctypes.byref(result)
        )
        assert status == OK
        try:
            shared = (ctypes.c_int * 1)(7)
            assert library.mgu_cell_lengths_on_shared_faces(result, 1, shared) == OK
            assert list(shared) == [0]
        finally:
            library.mgu_cell_lengths_free(result)
        # null pointers are invalid, and the result is null after a failure
        for status in (
            library.mgu_grid_cells_along_line_both_sides(
                None, 2, face, 1, ctypes.byref(result)
            ),
            library.mgu_grid_cells_along_line_both_sides(grid, 2, face, 1, None),
            library.mgu_grid_cells_on_segments_both_sides(
                grid, None, 1, 1, ctypes.byref(result)
            ),
            library.mgu_grid_cells_on_segments_both_sides(
                None, None, 1, 1, ctypes.byref(result)
            ),
        ):
            assert status == INVALID_ARGUMENT
            assert not result
    finally:
        library.mgu_grid_free(grid)
    bad = (ctypes.c_int * 3)(0, 4, 7)
    grid = not_null(GRID_POINTER)
    status = library.mgu_grid_create(
        6, xy, 2, bad, 8, corners, centers, ctypes.byref(grid)
    )
    assert status == INVALID_ARGUMENT
    assert not grid
    assert b"must run from 0 to the corner count, 8" in library.mgu_last_error()


def connect(library, centers):
    """The status and connections of the unit square as two cells, split at
    x = 0.5, with the centers given."""
    xy = (ctypes.c_double * 12)(0, 0, 0.5, 0, 1, 0, 1, 1, 0.5, 1, 0, 1)
    offsets = (ctypes.c_int * 3)(0, 4, 8)
    corners = (ctypes.c_int * 8)(0, 5, 4, 1, 1, 4, 3, 2)
    center_xy = (ctypes.c_double * 4)(*centers)
    grid = GRID_POINTER()
    status = library.mgu_grid_create(
        6, xy, 2, offsets, 8, corners, center_xy, ctypes.byref(grid)
    )
    assert status == OK
    try:
        result = not_null(CONNECTIONS_POINTER)
        status = library.mgu_grid_cell_connections(grid, ctypes.byref(result))
        return status, result
    finally:
        library.mgu_grid_free(grid)


def test_grid_quality(library):
    # the unit square as two cells, split at x = 0.5, with the centers
    # offset across the face, so the line joining them crosses its midpoint
    xy = (ctypes.c_double * 12)(0, 0, 0.5, 0, 1, 0, 1, 1, 0.5, 1, 0, 1)
    offsets = (ctypes.c_int * 3)(0, 4, 8)
    corners = (ctypes.c_int * 8)(0, 5, 4, 1, 1, 4, 3, 2)
    centers = (ctypes.c_double * 4)(0.25, 0.4, 0.75, 0.6)
    grid = GRID_POINTER()
    assert (
        library.mgu_grid_create(
            6, xy, 2, offsets, 8, corners, centers, ctypes.byref(grid)
        )
        == OK
    )
    try:
        angles, areas, ratios, perpendicular, face_offsets = (
            (ctypes.c_double * 2)() for _ in range(5)
        )
        missed = ctypes.c_int(-1)
        arrays = (angles, areas, 2, ratios, perpendicular, face_offsets, missed)
        assert library.mgu_grid_quality(grid, 2, *arrays) == OK
        assert missed.value == 0
        assert list(angles) == pytest.approx([90.0, 90.0])
        assert list(areas) == pytest.approx([0.5, 0.5])
        assert list(ratios) == pytest.approx([1.0, 1.0])
        expected = math.degrees(math.atan2(0.2, 0.5))
        assert list(perpendicular) == pytest.approx([expected, expected])
        assert list(face_offsets) == pytest.approx([0.0, 0.0], abs=1e-12)
        status = library.mgu_grid_quality(grid, 3, *arrays)
        assert status == INVALID_ARGUMENT
        assert library.mgu_last_error() == (b"the cell count is 3, but the grid has 2")
        status = library.mgu_grid_quality(
            grid, 2, angles, areas, 1, ratios, perpendicular, face_offsets, missed
        )
        assert status == INVALID_ARGUMENT
        for missing in range(6):
            pointers = [angles, areas, ratios, perpendicular, face_offsets, missed]
            pointers[missing] = None
            first, second, *rest = pointers
            status = library.mgu_grid_quality(grid, 2, first, second, 2, *rest)
            assert status == INVALID_ARGUMENT
        status = library.mgu_grid_quality(None, 2, *arrays)
        assert status == INVALID_ARGUMENT
    finally:
        library.mgu_grid_free(grid)


def test_barrier_pairs(library):
    # the unit square as two cells, split at x = 0.5
    xy = (ctypes.c_double * 12)(0, 0, 0.5, 0, 1, 0, 1, 1, 0.5, 1, 0, 1)
    offsets = (ctypes.c_int * 3)(0, 4, 8)
    corners = (ctypes.c_int * 8)(0, 5, 4, 1, 1, 4, 3, 2)
    centers = (ctypes.c_double * 4)(0.25, 0.5, 0.75, 0.5)
    grid = not_null(GRID_POINTER)
    assert (
        library.mgu_grid_create(
            6, xy, 2, offsets, 8, corners, centers, ctypes.byref(grid)
        )
        == OK
    )
    try:
        # up the face, so the cell at x < 0.5 is on the left
        line = (ctypes.c_double * 4)(0.5, 0, 0.5, 1)
        result = not_null(CELL_PAIRS_POINTER)
        status = library.mgu_grid_barrier_pairs(grid, 2, line, ctypes.byref(result))
        assert status == OK
        try:
            count = ctypes.c_int(-1)
            assert library.mgu_cell_pairs_count(result, ctypes.byref(count)) == OK
            assert count.value == 1
            left = (ctypes.c_int * 1)()
            right = (ctypes.c_int * 1)()
            starts = (ctypes.c_double * 1)()
            assert library.mgu_cell_pairs(result, 1, left, right, starts) == OK
            assert (left[0], right[0]) == (0, 1)
            assert starts[0] == pytest.approx(0.5)
            assert (
                library.mgu_cell_pairs(result, 2, left, right, starts)
                == INVALID_ARGUMENT
            )
            assert (
                library.mgu_cell_pairs(result, 1, None, right, starts)
                == INVALID_ARGUMENT
            )
            assert library.mgu_cell_pairs_count(result, None) == INVALID_ARGUMENT
        finally:
            library.mgu_cell_pairs_free(result)
        result = not_null(CELL_PAIRS_POINTER)
        status = library.mgu_grid_barrier_pairs(grid, 1, line, ctypes.byref(result))
        assert status == ERROR
        assert not result
        assert (
            library.mgu_grid_barrier_pairs(None, 2, line, ctypes.byref(result))
            == INVALID_ARGUMENT
        )
    finally:
        library.mgu_grid_free(grid)


def test_connections(library):
    status, result = connect(library, (0.25, 0.5, 0.75, 0.5))
    assert status == OK
    try:
        counts = [ctypes.c_int(-1) for _ in range(2)]
        status = library.mgu_connections_count(
            result, *[ctypes.byref(count) for count in counts]
        )
        assert status == OK
        assert [count.value for count in counts] == [2, 2]
        offsets = (ctypes.c_int * 3)()
        cells = (ctypes.c_int * 2)()
        distances, widths, angles = ((ctypes.c_double * 2)() for _ in range(3))
        arrays = (offsets, 2, cells, distances, widths, angles)
        assert library.mgu_connections(result, 2, *arrays) == OK
        assert list(offsets) == [0, 1, 2]
        assert list(cells) == [1, 0]
        assert list(distances) == pytest.approx([0.25, 0.25])
        assert list(widths) == pytest.approx([1.0, 1.0])
        assert list(angles) == [0.0, 180.0]
        status = library.mgu_connections(result, 3, *arrays)
        assert status == INVALID_ARGUMENT
        assert library.mgu_last_error() == (
            b"the cell count is 3, but the result has 2"
        )
        status = library.mgu_connections(
            result, 2, offsets, 3, cells, distances, widths, angles
        )
        assert status == INVALID_ARGUMENT
        assert library.mgu_last_error() == (
            b"the connection count is 3, but the result has 2"
        )
        for missing in range(5):
            pointers = [offsets, cells, distances, widths, angles]
            pointers[missing] = None
            offset_pointer, *rest = pointers
            status = library.mgu_connections(result, 2, offset_pointer, 2, *rest)
            assert status == INVALID_ARGUMENT
        status = library.mgu_connections_count(result, ctypes.byref(counts[0]), None)
        assert status == INVALID_ARGUMENT
    finally:
        library.mgu_connections_free(result)
    library.mgu_connections_free(None)
    # the first center is past the face, in the second cell
    status, result = connect(library, (0.6, 0.5, 0.75, 0.5))
    assert status == ERROR
    assert not result
    assert b"the center of cell 0 is not on its side" in (library.mgu_last_error())
    result = not_null(CONNECTIONS_POINTER)
    status = library.mgu_grid_cell_connections(None, ctypes.byref(result))
    assert status == INVALID_ARGUMENT
    assert not result
    assert library.mgu_grid_cell_connections(None, None) == INVALID_ARGUMENT


def two_cells(library, center_xy=(0.25, 0.5, 0.75, 0.5)):
    """The unit square as two cells, split at x = 0.5."""
    xy = (ctypes.c_double * 12)(0, 0, 0.5, 0, 1, 0, 1, 1, 0.5, 1, 0, 1)
    offsets = (ctypes.c_int * 3)(0, 4, 8)
    corners = (ctypes.c_int * 8)(0, 5, 4, 1, 1, 4, 3, 2)
    centers = (ctypes.c_double * 4)(*center_xy)
    grid = GRID_POINTER()
    status = library.mgu_grid_create(
        6, xy, 2, offsets, 8, corners, centers, ctypes.byref(grid)
    )
    assert status == OK
    return grid


def make_layers(library, grid, bottoms, minimum_thickness=0.0, idomain=None):
    """The status and layers of the two cells with a top of 10."""
    top = (ctypes.c_double * 2)(10.0, 10.0)
    bottom_values = (ctypes.c_double * 4)(*bottoms)
    domain = None if idomain is None else (ctypes.c_int * 4)(*idomain)
    layers = not_null(LAYERS_POINTER)
    status = library.mgu_grid_layers(
        grid, 2, 2, top, bottom_values, domain, minimum_thickness, ctypes.byref(layers)
    )
    return status, layers


def disu(library, layers):
    """The DISU nodes and connections of layers, as lists."""
    counts = [ctypes.c_int(-1) for _ in range(2)]
    status = library.mgu_layers_disu_count(
        layers, *[ctypes.byref(count) for count in counts]
    )
    assert status == OK
    nodes, count = (c.value for c in counts)
    cells = (ctypes.c_int * nodes)()
    top, bottom, area = ((ctypes.c_double * nodes)() for _ in range(3))
    status = library.mgu_layers_disu_nodes(layers, nodes, cells, top, bottom, area)
    assert status == OK
    offsets = (ctypes.c_int * (nodes + 1))()
    ja, ihc = ((ctypes.c_int * count)() for _ in range(2))
    cl12, hwva, angles = ((ctypes.c_double * count)() for _ in range(3))
    status = library.mgu_layers_disu_connections(
        layers, nodes, offsets, count, ja, ihc, cl12, hwva, angles
    )
    assert status == OK
    return {
        "cells": list(cells),
        "top": list(top),
        "bottom": list(bottom),
        "area": list(area),
        "offsets": list(offsets),
        "ja": list(ja),
        "ihc": list(ihc),
        "cl12": list(cl12),
        "hwva": list(hwva),
        "angles": list(angles),
    }


def two_triangles(library):
    """The unit square as two triangles, centered on their centroids."""
    xy = (ctypes.c_double * 8)(0, 0, 1, 0, 1, 1, 0, 1)
    offsets = (ctypes.c_int * 3)(0, 3, 6)
    corners = (ctypes.c_int * 6)(0, 2, 1, 0, 3, 2)
    centers = (ctypes.c_double * 4)(2 / 3, 1 / 3, 1 / 3, 2 / 3)
    grid = GRID_POINTER()
    status = library.mgu_grid_create(
        4, xy, 2, offsets, 6, corners, centers, ctypes.byref(grid)
    )
    assert status == OK
    return grid


def test_split_layers(library):
    grid = two_triangles(library)
    try:
        split = GRID_POINTER()
        levels = (ctypes.c_int * 2)(1, 0)
        assert library.mgu_grid_split(grid, 2, levels, ctypes.byref(split)) == OK
        counts = [ctypes.c_int(-1) for _ in range(3)]
        assert (
            library.mgu_grid_counts(split, *[ctypes.byref(count) for count in counts])
            == OK
        )
        # the midpoints of the first triangle's sides added to the corners
        assert [count.value for count in counts] == [7, 5, 16]
        library.mgu_grid_free(split)
        status = library.mgu_grid_split(
            grid, 2, (ctypes.c_int * 2)(17, 0), ctypes.byref(split)
        )
        assert status == ERROR
        assert not split

        layer_levels = (ctypes.c_int * 4)(0, 0, 1, 0)
        top = (ctypes.c_double * 2)(10.0, 10.0)
        bottoms = (ctypes.c_double * 7)(5.0, 5.0, 0, 0, 0, 0, 0)
        layers = not_null(LAYER_GRIDS_POINTER)
        status = library.mgu_grid_split_layers(
            grid,
            2,
            2,
            layer_levels,
            2,
            top,
            7,
            bottoms,
            None,
            0.0,
            ctypes.byref(layers),
        )
        assert status == OK
        try:
            layer_count, value_count = ctypes.c_int(), ctypes.c_int()
            assert (
                library.mgu_layer_grids_count(
                    layers, ctypes.byref(layer_count), ctypes.byref(value_count)
                )
                == OK
            )
            assert (layer_count.value, value_count.value) == (2, 7)
            cell_counts = (ctypes.c_int * 2)()
            assert library.mgu_layer_grids_cell_counts(layers, 2, cell_counts) == OK
            assert list(cell_counts) == [2, 5]
            base_cells = (ctypes.c_int * 7)()
            assert library.mgu_layer_grids_base_cells(layers, 7, base_cells) == OK
            assert list(base_cells) == [0, 1, 0, 0, 0, 0, 1]
            tops = (ctypes.c_double * 7)()
            assert library.mgu_layer_grids_top(layers, 7, tops) == OK
            domains = (ctypes.c_int * 7)()
            assert library.mgu_layer_grids_idomain(layers, 7, domains) == OK
            assert list(domains) == [1] * 7
            got = (ctypes.c_double * 7)()
            assert library.mgu_layer_grids_bottoms(layers, 7, got) == OK
            assert list(got) == list(bottoms)
            assert (
                library.mgu_layer_grids_idomain(layers, 6, domains) == INVALID_ARGUMENT
            )
            assert list(tops) == [10, 10, 5, 5, 5, 5, 5]
            node_count, connection_count = ctypes.c_int(), ctypes.c_int()
            assert (
                library.mgu_layer_grids_disu_count(
                    layers, ctypes.byref(node_count), ctypes.byref(connection_count)
                )
                == OK
            )
            assert node_count.value == 7
            n, count = node_count.value, connection_count.value
            cells = (ctypes.c_int * n)()
            node_top, node_bottom, area = ((ctypes.c_double * n)() for _ in range(3))
            assert (
                library.mgu_layer_grids_disu_nodes(
                    layers, n, cells, node_top, node_bottom, area
                )
                == OK
            )
            assert list(area) == pytest.approx([0.5, 0.5] + [0.125] * 4 + [0.5])
            offsets = (ctypes.c_int * (n + 1))()
            ja, ihc = ((ctypes.c_int * count)() for _ in range(2))
            cl12, hwva, angles = ((ctypes.c_double * count)() for _ in range(3))
            assert (
                library.mgu_layer_grids_disu_connections(
                    layers, n, offsets, count, ja, ihc, cl12, hwva, angles
                )
                == OK
            )
            # the first triangle reaches the four parts below it
            first = list(ja[offsets[0] : offsets[1]])
            assert first == [0, 1, 2, 3, 4, 5]
            assert list(hwva[offsets[0] + 2 : offsets[1]]) == pytest.approx([0.125] * 4)
            ghost_count, left_out = ctypes.c_int(-1), ctypes.c_int(-1)
            assert (
                library.mgu_layer_grids_ghost_node_count(
                    layers, ctypes.byref(ghost_count), ctypes.byref(left_out)
                )
                == OK
            )
            g = ghost_count.value
            ghost_cells = (ctypes.c_int * (4 * g))()
            weights = (ctypes.c_double * (2 * g))()
            assert (
                library.mgu_layer_grids_ghost_nodes(layers, g, ghost_cells, weights)
                == OK
            )
            assert (
                library.mgu_layer_grids_ghost_nodes(layers, g + 1, ghost_cells, weights)
                == INVALID_ARGUMENT
            )
            grid_out = not_null(GRID_POINTER)
            status = library.mgu_layer_grids_grid(layers, 2, ctypes.byref(grid_out))
            assert status == INVALID_ARGUMENT
            assert not grid_out
            assert library.mgu_layer_grids_grid(layers, 1, ctypes.byref(grid_out)) == OK
            library.mgu_grid_free(grid_out)
            assert library.mgu_layer_grids_top(layers, 6, tops) == INVALID_ARGUMENT
        finally:
            library.mgu_layer_grids_free(layers)
        library.mgu_layer_grids_free(None)
        # bottoms for 6 cells, not 7
        status = library.mgu_grid_split_layers(
            grid,
            2,
            2,
            layer_levels,
            2,
            top,
            6,
            bottoms,
            None,
            0.0,
            ctypes.byref(layers),
        )
        assert status == ERROR
        assert not layers
        status = library.mgu_grid_split_layers(
            grid,
            0,
            2,
            layer_levels,
            2,
            top,
            7,
            bottoms,
            None,
            0.0,
            ctypes.byref(layers),
        )
        assert status == INVALID_ARGUMENT
        status = library.mgu_grid_split_layers(
            grid,
            2,
            2,
            layer_levels,
            2,
            top,
            7,
            bottoms,
            None,
            -1.0,
            ctypes.byref(layers),
        )
        assert status == ERROR
        assert b"minimum thickness" in library.mgu_last_error()
        # the triangles are not Voronoi cells until marked as around vertices
        grids = (GRID_POINTER * 2)(grid, grid)
        voronoi_bottoms = (ctypes.c_double * 4)(5.0, 5.0, 0.0, 0.0)
        status = library.mgu_voronoi_layers(
            2, grids, 2, top, 4, voronoi_bottoms, None, 0.0, ctypes.byref(layers)
        )
        assert status == ERROR
        assert b"is not a Voronoi grid" in library.mgu_last_error()
        around = (ctypes.c_int * 2)(1, 1)
        assert library.mgu_grid_set_vertex_cells(grid, 2, around) == OK
        status = library.mgu_voronoi_layers(
            2, grids, 2, top, 4, voronoi_bottoms, None, 0.0, ctypes.byref(layers)
        )
        assert status == OK
        try:
            cells = (ctypes.c_int * 4)()
            assert library.mgu_layer_grids_base_cells(layers, 4, cells) == OK
            assert list(cells) == [-1, -1, -1, -1]
        finally:
            library.mgu_layer_grids_free(layers)
        status = library.mgu_grid_set_vertex_cells(grid, 2, (ctypes.c_int * 2)(1, 2))
        assert status == INVALID_ARGUMENT
        # a created grid's cells have no source until set
        sources = (ctypes.c_int * 2)()
        assert library.mgu_grid_sources(grid, 2, sources) == OK
        assert list(sources) == [-1, -1]
        assert library.mgu_grid_set_sources(grid, 2, (ctypes.c_int * 2)(4, 7)) == OK
        assert library.mgu_grid_sources(grid, 2, sources) == OK
        assert list(sources) == [4, 7]
        status = library.mgu_grid_set_sources(grid, 2, (ctypes.c_int * 2)(0, -2))
        assert status == INVALID_ARGUMENT
        assert b"cell 1 has a source of -2" in library.mgu_last_error()
        status = library.mgu_grid_set_sources(grid, 3, (ctypes.c_int * 3)(0, 1, 2))
        assert status == INVALID_ARGUMENT
    finally:
        library.mgu_grid_free(grid)


def test_structured_and_merged(library):
    delr = (ctypes.c_double * 2)(1.0, 1.0)
    delc = (ctypes.c_double * 1)(1.0)
    left, right, merged = (GRID_POINTER() for _ in range(3))
    assert (
        library.mgu_grid_structured(2, delr, 1, delc, 0.0, 0.0, 1, ctypes.byref(left))
        == OK
    )
    assert (
        library.mgu_grid_structured(1, delr, 1, delc, 2.0, 0.0, 2, ctypes.byref(right))
        == OK
    )
    try:
        grids = (GRID_POINTER * 2)(left, right)
        assert library.mgu_grids_merge(2, grids, 0.0, ctypes.byref(merged)) == OK
        counts = [ctypes.c_int(-1) for _ in range(3)]
        assert (
            library.mgu_grid_counts(merged, *[ctypes.byref(count) for count in counts])
            == OK
        )
        # 2 rectangles and 2 triangles on 6 + 4 vertices, 2 of them shared
        assert [count.value for count in counts][:2] == [8, 4]
        library.mgu_grid_free(merged)
        merged = GRID_POINTER()
        status = library.mgu_grids_merge(0, grids, 0.0, ctypes.byref(merged))
        assert status == INVALID_ARGUMENT
        assert not merged
        values = (ctypes.c_double * 2)(1.0, 2.0)
        assert library.mgu_grid_set_attributes(left, 1, 2, values) == OK
        assert library.mgu_grid_set_attributes(left, 1, 3, values) == INVALID_ARGUMENT
    finally:
        library.mgu_grid_free(merged)
        library.mgu_grid_free(left)
        library.mgu_grid_free(right)
    status = library.mgu_grid_structured(
        2, delr, 1, delc, 0.0, 0.0, 3, ctypes.byref(left)
    )
    assert status == INVALID_ARGUMENT
    assert not left


def test_write_geojson_vtk(library, tmp_path):
    grid = two_cells(library)
    try:
        names = (ctypes.c_char_p * 1)(b"head")
        values = (ctypes.c_double * 2)(1.0, 2.0)
        path = str(tmp_path / "cells.geojson").encode()
        status = library.mgu_grid_write_geojson(grid, path, 1, names, 2, values)
        assert status == OK
        assert b'"head": 2' in (tmp_path / "cells.geojson").read_bytes()
        status = library.mgu_grid_write_geojson(grid, path, 1, names, 3, values)
        assert status == INVALID_ARGUMENT
        # a failed write leaves the file as it was, and no partial file
        taken = (ctypes.c_char_p * 1)(b"x")
        status = library.mgu_grid_write_geojson(grid, path, 1, taken, 2, values)
        assert status == ERROR
        assert b'"head": 2' in (tmp_path / "cells.geojson").read_bytes()
        assert not (tmp_path / "cells.geojson.partial").exists()
    finally:
        library.mgu_grid_free(grid)
    xy = (ctypes.c_double * 8)(0, 0, 0, 1, 1, 1, 1, 0)
    offsets = (ctypes.c_int * 2)(0, 4)
    corners = (ctypes.c_int * 4)(0, 1, 2, 3)
    top, bottom = (ctypes.c_double * 1)(1.0), (ctypes.c_double * 1)(0.0)
    path = str(tmp_path / "prism.vtu").encode()
    names = (ctypes.c_char_p * 1)(b"head")
    head = (ctypes.c_double * 1)(3.5)
    status = library.mgu_write_vtk(
        path, 4, xy, 1, offsets, 4, corners, top, bottom, 1, names, 1, head
    )
    assert status == OK
    text = (tmp_path / "prism.vtu").read_bytes()
    assert b'NumberOfCells="1"' in text
    assert b'Name="head" format="ascii">\n3.5\n' in text
    # two caps and four sides of the unit square's prism
    assert b"6 4 3 2 1 0 4 4 5 6 7 4 0 1 5 4" in text


def test_write_file_errors(library, tmp_path):
    grid = two_cells(library)
    try:
        (tmp_path / "taken").mkdir()
        path = str(tmp_path / "taken").encode()
        status = library.mgu_grid_write_geojson(grid, path, 0, None, 0, None)
        assert status == ERROR
        assert b"could not be renamed" in library.mgu_last_error()
        assert not (tmp_path / "taken.partial").exists()
        partial = tmp_path / "kept.geojson.partial"
        partial.mkdir()
        path = str(tmp_path / "kept.geojson").encode()
        status = library.mgu_grid_write_geojson(grid, path, 0, None, 0, None)
        assert status == ERROR
        assert partial.is_dir()
    finally:
        library.mgu_grid_free(grid)


def test_ghost_node_tolerance(library):
    # the line between the centers is tilted by 0.01 / hypot(0.01, 0.5)
    grid = two_cells(library, (0.25, 0.5, 0.75, 0.51))
    try:
        status, layers = make_layers(library, grid, (5, 4, 0, 0))
        assert status == OK
        try:
            tolerance = ctypes.c_double(-1.0)
            assert (
                library.mgu_layers_ghost_node_tolerance(layers, ctypes.byref(tolerance))
                == OK
            )
            assert tolerance.value == 1e-9
            count, left_out = ctypes.c_int(), ctypes.c_int()
            for value, needed in ((0.0, 2), (0.01, 2), (0.03, 0)):
                assert library.mgu_layers_set_ghost_node_tolerance(layers, value) == OK
                assert (
                    library.mgu_layers_ghost_node_count(
                        layers, ctypes.byref(count), ctypes.byref(left_out)
                    )
                    == OK
                )
                assert count.value + left_out.value == needed
            assert library.mgu_layers_set_ghost_node_tolerance(layers, 1e-4) == OK
            for bad in (-1e-4, 1.0, float("nan")):
                assert library.mgu_layers_set_ghost_node_tolerance(layers, bad) == ERROR
            assert (
                library.mgu_layers_ghost_node_tolerance(layers, ctypes.byref(tolerance))
                == OK
            )
            assert tolerance.value == 1e-4
        finally:
            library.mgu_layers_free(layers)
    finally:
        library.mgu_grid_free(grid)


def test_full_connectivity(library):
    grid = two_cells(library)
    try:
        status, layers = make_layers(library, grid, (5, 4, 0, 0))
        assert status == OK
        try:
            connectivity = ctypes.c_int(-1)
            assert (
                library.mgu_layers_connectivity(layers, ctypes.byref(connectivity))
                == OK
            )
            assert connectivity.value == 0
            assert disu(library, layers)["ihc"] == [0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1]
            assert library.mgu_layers_set_connectivity(layers, 1) == OK
            assert (
                library.mgu_layers_connectivity(layers, ctypes.byref(connectivity))
                == OK
            )
            assert connectivity.value == 1
            d = disu(library, layers)
            # the second layer's west cell overlaps the first layer's east
            # cell from 4 to 5
            assert d["offsets"] == [0, 3, 7, 11, 14]
            assert d["ja"] == [0, 1, 2, 1, 0, 2, 3, 2, 0, 1, 3, 3, 1, 2]
            assert d["ihc"] == [0, 2, 0, 0, 2, 2, 0, 0, 0, 2, 2, 0, 0, 2]
            assert d["hwva"] == pytest.approx(
                [0, 1, 0.5, 0, 1, 1, 0.5, 0, 0.5, 1, 1, 0, 0.5, 1]
            )
            # a barrier on the face pairs the cells connected across it
            line = (ctypes.c_double * 4)(0.5, 0, 0.5, 1)
            pairs = not_null(CELL_PAIRS_POINTER)
            status = library.mgu_layers_barrier_pairs(
                layers, 2, line, ctypes.byref(pairs)
            )
            assert status == OK
            try:
                left = (ctypes.c_int * 3)()
                right = (ctypes.c_int * 3)()
                starts = (ctypes.c_double * 3)()
                assert library.mgu_cell_pairs(pairs, 3, left, right, starts) == OK
                assert list(zip(left, right, strict=True)) == [(0, 1), (2, 1), (2, 3)]
                assert list(starts) == pytest.approx([0.5] * 3)
            finally:
                library.mgu_cell_pairs_free(pairs)
            # a vertical fault on the face pairs the same cells
            counts = (ctypes.c_int * 2)(2, 2)
            traces = (ctypes.c_double * 12)(
                0.5, 0, 11, 0.5, 1, 11, 0.5, 0, -1, 0.5, 1, -1
            )
            pairs = not_null(CELL_PAIRS_POINTER)
            status = library.mgu_layers_fault_pairs(
                layers, 2, counts, traces, ctypes.byref(pairs)
            )
            assert status == OK
            try:
                assert library.mgu_cell_pairs(pairs, 3, left, right, starts) == OK
                assert list(zip(left, right, strict=True)) == [(0, 1), (2, 1), (2, 3)]
            finally:
                library.mgu_cell_pairs_free(pairs)
            pairs = not_null(CELL_PAIRS_POINTER)
            status = library.mgu_layers_fault_pairs(
                layers, -1, counts, traces, ctypes.byref(pairs)
            )
            assert status == INVALID_ARGUMENT
            assert not pairs
            for bad_counts in (None, (ctypes.c_int * 2)(2, -1)):
                status = library.mgu_layers_fault_pairs(
                    layers, 2, bad_counts, traces, ctypes.byref(pairs)
                )
                assert status == INVALID_ARGUMENT
                assert not pairs
            top = (ctypes.c_double * 2)(10.0, 10.0)
            bottoms = (ctypes.c_double * 4)(5, 4, 0, 0)
            moved = not_null(LAYERS_POINTER)
            status = library.mgu_layers_with_elevations(
                layers, 2, top, 4, bottoms, ctypes.byref(moved)
            )
            assert status == OK
            try:
                assert disu(library, moved)["ihc"] == d["ihc"]
            finally:
                library.mgu_layers_free(moved)
            count, left_out = ctypes.c_int(), ctypes.c_int()
            status = library.mgu_layers_ghost_node_count(
                layers, ctypes.byref(count), ctypes.byref(left_out)
            )
            assert status == ERROR
            assert b"ghost nodes are not available" in library.mgu_last_error()
            assert library.mgu_layers_set_connectivity(layers, 2) == ERROR
        finally:
            library.mgu_layers_free(layers)
    finally:
        library.mgu_grid_free(grid)


def test_layers(library):
    grid = two_cells(library)
    try:
        status, layers = make_layers(library, grid, (5, 5, 0, 0))
        assert status == OK
        try:
            idomain = (ctypes.c_int * 4)()
            assert library.mgu_layers_idomain(layers, 4, idomain) == OK
            assert list(idomain) == [1, 1, 1, 1]
            bottoms = (ctypes.c_double * 4)()
            assert library.mgu_layers_bottoms(layers, 4, bottoms) == OK
            assert list(bottoms) == [5, 5, 0, 0]
            status = library.mgu_layers_bottoms(layers, 5, bottoms)
            assert status == INVALID_ARGUMENT
            d = disu(library, layers)
            assert d["cells"] == [0, 1, 2, 3]
            assert d["top"] == [10, 10, 5, 5]
            assert d["bottom"] == [5, 5, 0, 0]
            assert d["area"] == pytest.approx([0.5, 0.5, 0.5, 0.5])
            assert d["offsets"] == [0, 3, 6, 9, 12]
            # each node itself, then the others in increasing order
            assert d["ja"] == [0, 1, 2, 1, 0, 3, 2, 0, 3, 3, 1, 2]
            assert d["ihc"] == [0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1]
            assert d["cl12"] == pytest.approx(
                [0, 0.25, 2.5, 0, 0.25, 2.5, 0, 2.5, 0.25, 0, 2.5, 0.25]
            )
            assert d["hwva"] == pytest.approx(
                [0, 1, 0.5, 0, 1, 0.5, 0, 0.5, 1, 0, 0.5, 1]
            )
            assert d["angles"] == [0, 0, 0, 0, 180, 0, 0, 0, 0, 0, 0, 180]
            status = library.mgu_layers_idomain(layers, 3, idomain)
            assert status == INVALID_ARGUMENT
            assert library.mgu_layers_idomain(layers, 4, None) == (INVALID_ARGUMENT)
            cells = (ctypes.c_int * 4)()
            status = library.mgu_layers_disu_nodes(layers, 4, cells, None, None, None)
            assert status == INVALID_ARGUMENT
            status = library.mgu_layers_disu_connections(
                layers, 4, None, 12, None, None, None, None, None
            )
            assert status == INVALID_ARGUMENT
        finally:
            library.mgu_layers_free(layers)
        library.mgu_layers_free(None)

        # the second cell's second layer is 0.05 thick: pass-through with a
        # minimum thickness, and connected through to nothing below it
        status, layers = make_layers(library, grid, (5, 5, 0, 4.95), 0.1)
        assert status == OK
        try:
            idomain = (ctypes.c_int * 4)()
            assert library.mgu_layers_idomain(layers, 4, idomain) == OK
            assert list(idomain) == [1, 1, 1, -1]
            assert disu(library, layers)["cells"] == [0, 1, 2]
        finally:
            library.mgu_layers_free(layers)

        status, layers = make_layers(library, grid, (5, 5, 0, 6))
        assert status == ERROR
        assert not layers
        assert library.mgu_last_error() == (
            b"cell 1 in layer 1 has a top of 5 and a bottom of 6, so it is not "
            b"thicker than 0"
        )
        # not if it is inactive
        status, layers = make_layers(library, grid, (5, 5, 0, 6), idomain=(1, 1, 1, 0))
        assert status == OK
        library.mgu_layers_free(layers)

        top = (ctypes.c_double * 2)(10.0, 10.0)
        bottoms = (ctypes.c_double * 4)(5, 5, 0, 0)
        layers = not_null(LAYERS_POINTER)
        for arguments in (
            (grid, 2, 3, top, bottoms, None, 0.0),
            (grid, 0, 2, top, bottoms, None, 0.0),
            (grid, 2, 2, None, bottoms, None, 0.0),
            (None, 2, 2, top, bottoms, None, 0.0),
            # more values than an int counts, refused before they are read
            (grid, 2**30, 2, top, bottoms, None, 0.0),
        ):
            status = library.mgu_grid_layers(*arguments, ctypes.byref(layers))
            assert status == INVALID_ARGUMENT
            assert not layers
        assert library.mgu_grid_layers(grid, 2, 2, top, bottoms, None, 0.0, None) == (
            INVALID_ARGUMENT
        )
    finally:
        library.mgu_grid_free(grid)

    # new elevations make the second cell's second layer thin, and the first
    # elevations restore it
    grid = two_cells(library)
    try:
        status, layers = make_layers(library, grid, (5, 5, 0, 0), 0.1)
        assert status == OK
        # its connections, made here, are kept for the new layers
        assert len(disu(library, layers)["cells"]) == 4
        top = (ctypes.c_double * 2)(10.0, 10.0)
        result = not_null(LAYERS_POINTER)
        try:
            thin = (ctypes.c_double * 4)(5, 5, 0, 4.95)
            status = library.mgu_layers_with_elevations(
                layers, 2, top, 4, thin, ctypes.byref(result)
            )
            assert status == OK
            try:
                idomain = (ctypes.c_int * 4)()
                assert library.mgu_layers_idomain(result, 4, idomain) == OK
                assert list(idomain) == [1, 1, 1, -1]
                assert disu(library, result)["cells"] == [0, 1, 2]
                # as built with those elevations, through the cached
                # connections, and the first layers unchanged
                status, built = make_layers(library, grid, tuple(thin), 0.1)
                assert status == OK
                assert disu(library, result) == disu(library, built)
                library.mgu_layers_free(built)
                assert library.mgu_layers_idomain(layers, 4, idomain) == OK
                assert list(idomain) == [1, 1, 1, 1]
                bottoms = (ctypes.c_double * 4)()
                assert library.mgu_layers_bottoms(layers, 4, bottoms) == OK
                assert list(bottoms) == [5, 5, 0, 0]
                restored = LAYERS_POINTER()
                first = (ctypes.c_double * 4)(5, 5, 0, 0)
                status = library.mgu_layers_with_elevations(
                    result, 2, top, 4, first, ctypes.byref(restored)
                )
                assert status == OK
                assert library.mgu_layers_idomain(restored, 4, idomain) == OK
                assert list(idomain) == [1, 1, 1, 1]
                assert disu(library, restored) == disu(library, layers)
                library.mgu_layers_free(restored)
            finally:
                library.mgu_layers_free(result)
            # a bottom that is not finite, as mgu_grid_layers
            # reports it
            crossing = (ctypes.c_double * 4)(5, math.nan, 0, 0)
            result = not_null(LAYERS_POINTER)
            status = library.mgu_layers_with_elevations(
                layers, 2, top, 4, crossing, ctypes.byref(result)
            )
            assert status == ERROR
            assert not result
            assert library.mgu_last_error() == (
                b"the bottom of cell 1 in layer 0 is not finite"
            )
            for arguments in (
                (layers, 3, top, 4, thin),
                (layers, 2, top, 3, thin),
                (layers, 2, None, 4, thin),
                (None, 2, top, 4, thin),
            ):
                status = library.mgu_layers_with_elevations(
                    *arguments, ctypes.byref(result)
                )
                assert status == INVALID_ARGUMENT
                assert not result
            status = library.mgu_layers_with_elevations(layers, 2, top, 4, thin, None)
            assert status == INVALID_ARGUMENT
        finally:
            library.mgu_layers_free(layers)
    finally:
        library.mgu_grid_free(grid)

    # the first center is past the face: DISV layers, but no DISU
    grid = two_cells(library, (0.6, 0.5, 0.75, 0.5))
    try:
        status, layers = make_layers(library, grid, (5, 5, 0, 0))
        assert status == OK
        try:
            idomain = (ctypes.c_int * 4)()
            assert library.mgu_layers_idomain(layers, 4, idomain) == OK
            counts = [ctypes.c_int(-1) for _ in range(2)]
            status = library.mgu_layers_disu_count(
                layers, *[ctypes.byref(count) for count in counts]
            )
            assert status == ERROR
            assert library.mgu_last_error().startswith(
                b"the layers' connections: the center of cell 0 is not on its side"
            )
        finally:
            library.mgu_layers_free(layers)
    finally:
        library.mgu_grid_free(grid)


def test_layer_cells(library):
    grid = two_cells(library)
    try:
        # the second cell of the lower layer is not active
        status, layers = make_layers(library, grid, (5, 5, 0, 0), idomain=(1, 1, 1, 0))
        assert status == OK
        try:
            nodes = (ctypes.c_int * 4)()
            assert library.mgu_layers_cell_nodes(layers, 4, nodes) == OK
            assert list(nodes) == [0, 1, 2, -1]
            assert library.mgu_layers_cell_nodes(layers, 3, nodes) == (INVALID_ARGUMENT)
            # in each layer, on the middle bottom, above the top, and outside
            xyz = (ctypes.c_double * 15)(
                0.25, 0.5, 7, 0.75, 0.5, 2, 0.25, 0.5, 5, 0.25, 0.5, 11, 2, 0.5, 2
            )
            cells = (ctypes.c_int * 5)()
            status = library.mgu_layers_cells_at_points(layers, 5, xyz, cells)
            assert status == OK
            assert list(cells) == [0, 3, 0, -1, -1]
            for arguments in ((None, 5, xyz, cells), (layers, -1, xyz, cells)):
                status = library.mgu_layers_cells_at_points(*arguments)
                assert status == INVALID_ARGUMENT

            # down through the first cell, then across into the second
            line = (ctypes.c_double * 9)(0.25, 0.5, 12, 0.25, 0.5, 4, 0.75, 0.5, 4)
            result = not_null(CELL_LENGTHS_POINTER)
            status = library.mgu_layers_cells_along_line(
                layers, 3, line, ctypes.byref(result)
            )
            assert status == OK
            try:
                count = ctypes.c_int()
                assert library.mgu_cell_lengths_count(result, count) == OK
                assert count.value == 3
                found = (ctypes.c_int * 3)()
                starts, lengths = ((ctypes.c_double * 3)() for _ in range(2))
                status = library.mgu_cell_lengths(result, 3, found, starts, lengths)
                assert status == OK
                assert list(found) == [0, 2, 3]
                assert list(starts) == pytest.approx([2, 7, 8.25])
                assert list(lengths) == pytest.approx([5, 1.25, 0.25])
            finally:
                library.mgu_cell_lengths_free(result)
            # a line of one point is an error; null pointers are invalid
            for arguments, expected in (
                ((None, 3, line), INVALID_ARGUMENT),
                ((layers, 1, line), ERROR),
                ((layers, 3, None), INVALID_ARGUMENT),
            ):
                result = not_null(CELL_LENGTHS_POINTER)
                status = library.mgu_layers_cells_along_line(
                    *arguments, ctypes.byref(result)
                )
                assert status == expected
                assert not result
            status = library.mgu_layers_cells_along_line(layers, 3, line, None)
            assert status == INVALID_ARGUMENT
        finally:
            library.mgu_layers_free(layers)
    finally:
        library.mgu_grid_free(grid)


def test_hybrid_grid(library):
    # a square split into four triangles at its middle, which a segment
    # marked 2 ends at
    mesh = MESH_POINTER()
    xy = (ctypes.c_double * 10)(0, 0, 2, 0, 2, 2, 0, 2, 1, 1)
    corners = (ctypes.c_int * 12)(0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4)
    assert library.mgu_mesh_create(5, xy, 4, corners, ctypes.byref(mesh)) == OK
    try:
        ends = (ctypes.c_int * 2)(0, 4)
        markers = (ctypes.c_int * 1)(2)
        assert library.mgu_mesh_set_segments(mesh, 1, ends, markers) == OK
        found = (ctypes.c_int * 5)()
        status = library.mgu_mesh_feature_vertices(mesh, 1, markers, 0.0, 5, found)
        assert status == OK
        assert list(found) == [1, 0, 0, 0, 1]
        status = library.mgu_mesh_feature_vertices(mesh, 1, markers, 0.0, 4, found)
        assert status == INVALID_ARGUMENT
        middle = (ctypes.c_int * 1)(4)
        # the triangles centered on their centroids
        centroid = 0
        grid = not_null(GRID_POINTER)
        status = library.mgu_mesh_hybrid_grid(
            mesh, 1, middle, centroid, ctypes.byref(grid)
        )
        assert status == OK
        try:
            counts = [ctypes.c_int(-1) for _ in range(3)]
            status = library.mgu_grid_counts(grid, *[ctypes.byref(c) for c in counts])
            assert status == OK
            # the middle's cell and a part of each triangle
            assert counts[1].value == 5
            around = (ctypes.c_int * 5)()
            assert library.mgu_grid_vertex_cells(grid, 5, around) == OK
            assert list(around) == [1, 0, 0, 0, 0]
            sources = (ctypes.c_int * 5)()
            assert library.mgu_grid_sources(grid, 5, sources) == OK
            assert list(sources) == [4, 0, 1, 2, 3]
            status = library.mgu_grid_vertex_cells(grid, 4, around)
            assert status == INVALID_ARGUMENT
        finally:
            library.mgu_grid_free(grid)
        for arguments in (
            (None, 1, middle, centroid),
            (mesh, -1, middle, centroid),
            (mesh, 1, None, centroid),
            (mesh, 1, middle, 2),
        ):
            grid = not_null(GRID_POINTER)
            status = library.mgu_mesh_hybrid_grid(*arguments, ctypes.byref(grid))
            assert status == INVALID_ARGUMENT
            assert not grid
    finally:
        library.mgu_mesh_free(mesh)


def test_ghost_nodes(library):
    # the unit square as three cells side by side, the middle one centered
    # below the others
    xy = (ctypes.c_double * 16)(
        0, 0, 1 / 3, 0, 2 / 3, 0, 1, 0, 1, 1, 2 / 3, 1, 1 / 3, 1, 0, 1
    )
    offsets = (ctypes.c_int * 4)(0, 4, 8, 12)
    corners = (ctypes.c_int * 12)(0, 7, 6, 1, 1, 6, 5, 2, 2, 5, 4, 3)
    centers = (ctypes.c_double * 6)(1 / 6, 0.5, 0.5, 0.3, 5 / 6, 0.5)
    grid = GRID_POINTER()
    status = library.mgu_grid_create(
        8, xy, 3, offsets, 12, corners, centers, ctypes.byref(grid)
    )
    assert status == OK
    try:
        top = (ctypes.c_double * 3)(1, 1, 1)
        bottoms = (ctypes.c_double * 3)(0, 0, 0)
        layers = LAYERS_POINTER()
        status = library.mgu_grid_layers(
            grid, 1, 3, top, bottoms, None, 0.0, ctypes.byref(layers)
        )
        assert status == OK
    finally:
        library.mgu_grid_free(grid)
    try:
        count, left_out = ctypes.c_int(-1), ctypes.c_int(-1)
        status = library.mgu_layers_ghost_node_count(
            layers, ctypes.byref(count), ctypes.byref(left_out)
        )
        assert status == OK
        assert (count.value, left_out.value) == (2, 0)
        cells = (ctypes.c_int * 8)()
        weights = (ctypes.c_double * 4)()
        status = library.mgu_layers_ghost_nodes(layers, 2, cells, weights)
        assert status == OK
        # in the middle cell, for its connection to each outer cell, at
        # (0.5, 0.5), halfway between them
        assert list(cells) == [1, 0, 0, 2, 1, 2, 0, 2]
        assert list(weights) == pytest.approx([0.5] * 4)
        for arguments in (
            (None, 2, cells, weights),
            (layers, 1, cells, weights),
            (layers, 2, None, weights),
            (layers, 2, cells, None),
        ):
            status = library.mgu_layers_ghost_nodes(*arguments)
            assert status == INVALID_ARGUMENT
        count_pointer, left_out_pointer = ctypes.byref(count), ctypes.byref(left_out)
        for arguments in (
            (None, count_pointer, left_out_pointer),
            (layers, None, left_out_pointer),
            (layers, count_pointer, None),
        ):
            status = library.mgu_layers_ghost_node_count(*arguments)
            assert status == INVALID_ARGUMENT
    finally:
        library.mgu_layers_free(layers)


def test_vertex_values(library):
    status, mesh = create_mesh(library, [0, 0, 1, 0, 1, 1, 0, 1], [0, 1, 2, 0, 2, 3])
    assert status == OK
    try:
        grid = GRID_POINTER()
        status = library.mgu_mesh_triangle_grid(mesh, 0, ctypes.byref(grid))
        assert status == OK
        try:
            # the plane 1 + 2x + 3y
            values = (ctypes.c_double * 4)(1, 3, 6, 4)
            result = (ctypes.c_double * 2)()
            status = library.mgu_grid_values_at_centers(
                grid, mesh, 4, values, 2, result
            )
            assert status == OK
            centroids = [(2 / 3, 1 / 3), (1 / 3, 2 / 3)]
            assert list(result) == pytest.approx(
                [1 + 2 * x + 3 * y for x, y in centroids]
            )
            status = library.mgu_grid_values_at_centers(
                grid, mesh, 3, values, 2, result
            )
            assert status == INVALID_ARGUMENT
            status = library.mgu_grid_values_at_centers(grid, mesh, 4, values, 2, None)
            assert status == INVALID_ARGUMENT
        finally:
            library.mgu_grid_free(grid)
    finally:
        library.mgu_mesh_free(mesh)


def test_write_disv(library, tmp_path):
    status, mesh = create_mesh(library, [0, 0, 1, 0, 1, 1, 0, 1], [0, 1, 2, 0, 2, 3])
    assert status == OK
    try:
        grid = GRID_POINTER()
        status = library.mgu_mesh_triangle_grid(mesh, 0, ctypes.byref(grid))
        assert status == OK
        try:
            top = (ctypes.c_double * 2)(1.0, 1.0)
            bottoms = (ctypes.c_double * 2)(0.0, 0.0)
            path = tmp_path / "grid.disv"
            status = library.mgu_grid_write_disv(
                grid, bytes(path), 1, top, bottoms, None
            )
            assert status == OK
            text = path.read_text()
            assert "NCPL 2" in text.upper()
            for arguments in (
                (None, bytes(path), 1, top, bottoms, None),
                (grid, None, 1, top, bottoms, None),
                (grid, bytes(path), 1, None, bottoms, None),
                (grid, bytes(path), 1, top, None, None),
                (grid, bytes(path), 0, top, bottoms, None),
            ):
                status = library.mgu_grid_write_disv(*arguments)
                assert status == INVALID_ARGUMENT
            missing = tmp_path / "missing" / "grid.disv"
            status = library.mgu_grid_write_disv(
                grid, bytes(missing), 1, top, bottoms, None
            )
            assert status == ERROR
            assert not (tmp_path / "missing").exists()
        finally:
            library.mgu_grid_free(grid)
    finally:
        library.mgu_mesh_free(mesh)


def test_join(library):
    _, left = create_mesh(library, [0, 0, 1, 0, 0, 1], [0, 1, 2])
    _, right = create_mesh(library, [1, 0, 1, 1, 0, 1], [0, 1, 2])
    try:
        meshes = (MESH_POINTER * 2)(left, right)
        joined = not_null()
        status = library.mgu_mesh_join(2, meshes, 0.0, ctypes.byref(joined))
        assert status == OK
        try:
            counts = [ctypes.c_int(-1) for _ in range(2)]
            library.mgu_mesh_counts(joined, *[ctypes.byref(count) for count in counts])
            assert counts[0].value == 4
        finally:
            library.mgu_mesh_free(joined)
        for count, array in ((-1, meshes), (2, None)):
            joined = not_null()
            status = library.mgu_mesh_join(count, array, 0.0, ctypes.byref(joined))
            assert status == INVALID_ARGUMENT
            assert not joined
        status = library.mgu_mesh_join(2, meshes, 0.0, None)
        assert status == INVALID_ARGUMENT
    finally:
        library.mgu_mesh_free(left)
        library.mgu_mesh_free(right)


def test_basin_geometries(library):
    offsets = (ctypes.c_int * 3)(0, 4, 8)
    points = (ctypes.c_double * 16)(
        *[0, 0, 10, 0, 10, 10, 0, 10, 10, 0, 20, 0, 20, 10, 10, 10]
    )
    markers = (ctypes.c_int * 2)(1, 2)
    divide_offsets = (ctypes.c_int * 2)(0, 2)
    divide_points = (ctypes.c_double * 4)(10, 0, 10, 10)
    spacings = (ctypes.c_double * 1)(2.0)

    def call(
        basin_count=2,
        basin_offsets=offsets,
        basin_points=points,
        basin_markers=markers,
        divide_count=1,
        divide_offsets=divide_offsets,
        divide_points=divide_points,
        divide_spacings=spacings,
    ):
        handles = (GEOMETRY_POINTER * 2)()
        status = library.mgu_basin_geometries(
            basin_count,
            basin_offsets,
            basin_points,
            basin_markers,
            divide_count,
            divide_offsets,
            divide_points,
            divide_spacings,
            handles,
        )
        return status, handles

    status, handles = call()
    assert status == OK
    try:
        assert all(handles)
        combined = GEOMETRY_POINTER()
        assert library.mgu_geometry_create(ctypes.byref(combined)) == OK
        try:
            assert library.mgu_geometry_add_geometry(combined, handles[0]) == OK
            assert library.mgu_geometry_add_geometry(combined, None) == INVALID_ARGUMENT
            # geometry added to itself has its features once more
            assert library.mgu_geometry_add_geometry(handles[1], handles[1]) == OK
        finally:
            library.mgu_geometry_free(combined)
    finally:
        for handle in handles:
            library.mgu_geometry_free(handle)
    for arguments in (
        {"basin_count": -1},
        {"basin_offsets": None},
        {"basin_offsets": (ctypes.c_int * 3)(0, 5, 4)},
        {"basin_offsets": (ctypes.c_int * 3)(1, 4, 8)},
        {"basin_points": None},
        {"basin_markers": None},
        {"divide_count": -1},
        {"divide_offsets": None},
        {"divide_points": None},
        {"divide_spacings": None},
    ):
        status, handles = call(**arguments)
        assert status == INVALID_ARGUMENT
        assert not any(handles)
    # a divide that stops short of the far side does not split the basins, and
    # no divide is an error
    for arguments in (
        {"divide_points": (ctypes.c_double * 4)(10, 0, 10, 6)},
        {"divide_count": 0},
    ):
        status, handles = call(**arguments)
        assert status == ERROR
        assert not any(handles)
    status = library.mgu_basin_geometries(
        2, offsets, points, markers, 1, divide_offsets, divide_points, spacings, None
    )
    assert status == INVALID_ARGUMENT
    # the divide derived from the edge the squares share
    for spacing, expected in ((2.0, OK), (0.0, ERROR)):
        handles = (GEOMETRY_POINTER * 2)()
        status = library.mgu_basin_geometries_shared_edges(
            2, offsets, points, markers, spacing, handles
        )
        try:
            assert status == expected
            assert all(handles) == (expected == OK)
        finally:
            for handle in handles:
                library.mgu_geometry_free(handle)
    status = library.mgu_basin_geometries_shared_edges(
        2, None, points, markers, 2.0, (GEOMETRY_POINTER * 2)()
    )
    assert status == INVALID_ARGUMENT


def test_mesh_generate_flags(library):
    geometry = GEOMETRY_POINTER()
    assert library.mgu_geometry_create(ctypes.byref(geometry)) == OK
    try:
        square = (ctypes.c_double * 8)(0, 0, 1, 0, 1, 1, 0, 1)
        assert library.mgu_geometry_add_polygon(geometry, 4, square, 0.0, 1) == OK
        for flags, expected in ((3, OK), (4, INVALID_ARGUMENT), (-1, INVALID_ARGUMENT)):
            mesh = MESH_POINTER()
            status = library.mgu_mesh_generate(
                geometry, 0.0, 0.0, 0.0, flags, ctypes.byref(mesh)
            )
            try:
                assert status == expected
                assert bool(mesh) == (expected == OK)
            finally:
                library.mgu_mesh_free(mesh)
        # the maximum area is each triangle's limit, and without one there
        # are no limits
        for maximum_area in (0.5, 0.0):
            mesh = MESH_POINTER()
            assert (
                library.mgu_mesh_generate(
                    geometry, maximum_area, 0.0, 0.0, 1, ctypes.byref(mesh)
                )
                == OK
            )
            try:
                vertex_count, triangle_count = ctypes.c_int(), ctypes.c_int()
                assert (
                    library.mgu_mesh_counts(
                        mesh, ctypes.byref(vertex_count), ctypes.byref(triangle_count)
                    )
                    == OK
                )
                count = ctypes.c_int(-1)
                assert (
                    library.mgu_mesh_area_limit_count(mesh, ctypes.byref(count)) == OK
                )
                expected = triangle_count.value if maximum_area else 0
                assert count.value == expected
                limits = (ctypes.c_double * max(expected, 1))()
                assert library.mgu_mesh_area_limits(mesh, expected, limits) == OK
                assert list(limits[:expected]) == [maximum_area] * expected
                assert (
                    library.mgu_mesh_area_limits(mesh, expected + 1, limits)
                    == INVALID_ARGUMENT
                )
            finally:
                library.mgu_mesh_free(mesh)
    finally:
        library.mgu_geometry_free(geometry)


def test_checked_values(library, tmp_path):
    # a grid given counterclockwise is kept clockwise, as DISV lists cells
    xy = (ctypes.c_double * 8)(0, 0, 1, 0, 1, 1, 0, 1)
    offsets = (ctypes.c_int * 3)(0, 3, 6)
    corners = (ctypes.c_int * 6)(0, 1, 2, 0, 2, 3)
    centers = (ctypes.c_double * 4)(0.67, 0.33, 0.33, 0.67)
    grid = GRID_POINTER()
    status = library.mgu_grid_create(
        4, xy, 2, offsets, 6, corners, centers, ctypes.byref(grid)
    )
    assert status == OK
    try:
        returned_offsets = (ctypes.c_int * 3)()
        returned = (ctypes.c_int * 6)()
        status = library.mgu_grid_cells(grid, 2, returned_offsets, 6, returned)
        assert status == OK
        assert list(returned) == [2, 1, 0, 3, 2, 0]
        # a top that is not finite is an error, not written
        path = tmp_path / "grid.disv"
        top = (ctypes.c_double * 2)(math.nan, math.inf)
        bottoms = (ctypes.c_double * 2)(0.0, 0.0)
        status = library.mgu_grid_write_disv(grid, bytes(path), 1, top, bottoms, None)
        assert status == ERROR
        assert not path.exists()
    finally:
        library.mgu_grid_free(grid)

    # offsets that rise past the corners and then fall are rejected first
    bad = (ctypes.c_int * 3)(0, 100, 6)
    grid = GRID_POINTER()
    status = library.mgu_grid_create(
        4, xy, 2, bad, 6, corners, centers, ctypes.byref(grid)
    )
    assert status == INVALID_ARGUMENT
    one, two = (ctypes.c_double * 2)(1.0, 1.0), (ctypes.c_double * 2)(0.0, 0.0)
    vtu = str(tmp_path / "prism.vtu").encode()
    status = library.mgu_write_vtk(
        vtu, 4, xy, 2, bad, 6, corners, one, two, 0, None, 0, None
    )
    assert status == INVALID_ARGUMENT
    # a vertex that is not finite is an error in a VTK file
    xy[5] = math.nan
    status = library.mgu_write_vtk(
        vtu, 4, xy, 2, offsets, 6, corners, one, two, 0, None, 0, None
    )
    assert status == ERROR
    assert not (tmp_path / "prism.vtu").exists()

    # segments set without markers are found by marker 0
    status, mesh = create_mesh(library, [0, 0, 1, 0, 1, 1, 0, 1], [0, 1, 2, 0, 2, 3])
    assert status == OK
    try:
        ends = (ctypes.c_int * 8)(0, 1, 1, 2, 2, 3, 3, 0)
        assert library.mgu_mesh_set_segments(mesh, 4, ends, None) == OK
        markers = (ctypes.c_int * 1)(0)
        is_feature = (ctypes.c_int * 4)()
        status = library.mgu_mesh_feature_vertices(mesh, 1, markers, 0.0, 4, is_feature)
        assert status == OK
        assert list(is_feature) == [1, 1, 1, 1]
        grid = GRID_POINTER()
        status = library.mgu_mesh_triangle_grid(mesh, 0, ctypes.byref(grid))
        assert status == OK
        try:
            result = CELL_LENGTHS_POINTER()
            status = library.mgu_grid_cells_on_segments(
                grid, mesh, 0, ctypes.byref(result)
            )
            assert status == OK
            library.mgu_cell_lengths_free(result)
        finally:
            library.mgu_grid_free(grid)
        # refining takes only 0 or conforming Delaunay
        for flags, expected in ((1, OK), (2, INVALID_ARGUMENT), (-7, INVALID_ARGUMENT)):
            refined = MESH_POINTER()
            status = library.mgu_mesh_refine(
                mesh, 0.1, 0.0, 0.0, 0, flags, ctypes.byref(refined)
            )
            try:
                assert status == expected
            finally:
                library.mgu_mesh_free(refined)
    finally:
        library.mgu_mesh_free(mesh)


def test_submodels(library):
    grid = two_cells(library)
    try:
        status, layers = make_layers(library, grid, (5, 5, 0, 0))
        assert status == OK
        try:
            models = (ctypes.c_int * 2)(0, 1)
            submodels = not_null(SUBMODELS_POINTER)
            status = library.mgu_layers_split(
                layers, 2, models, ctypes.byref(submodels)
            )
            assert status == OK
            try:
                counts = [ctypes.c_int(-1) for _ in range(2)]
                status = library.mgu_submodels_count(
                    submodels, *[ctypes.byref(count) for count in counts]
                )
                assert status == OK
                assert [count.value for count in counts] == [2, 1]
                for model in (0, 1):
                    count = ctypes.c_int(-1)
                    cells = (ctypes.c_int * 1)()
                    status = library.mgu_submodels_cells(
                        submodels, model, ctypes.byref(count), cells
                    )
                    assert status == OK
                    assert (count.value, list(cells)) == (1, [model])
                    part = not_null(LAYERS_POINTER)
                    status = library.mgu_submodels_layers(
                        submodels, model, ctypes.byref(part)
                    )
                    assert status == OK
                    try:
                        assert disu(library, part)["cells"] == [0, 1]
                    finally:
                        library.mgu_layers_free(part)
                    part_grid = not_null(GRID_POINTER)
                    status = library.mgu_submodels_grid(
                        submodels, model, ctypes.byref(part_grid)
                    )
                    assert status == OK
                    library.mgu_grid_free(part_grid)
                ends = [ctypes.c_int(-1) for _ in range(3)]
                status = library.mgu_submodels_exchange_count(
                    submodels, 0, *[ctypes.byref(end) for end in ends]
                )
                assert status == OK
                assert [end.value for end in ends] == [0, 1, 2]
                ints = [(ctypes.c_int * 2)() for _ in range(4)]
                doubles = [(ctypes.c_double * 2)() for _ in range(4)]
                status = library.mgu_submodels_exchange(
                    submodels, 0, 2, *ints, *doubles
                )
                assert status == OK
                # a connection in each layer, each cell its submodel's only one
                assert [list(values) for values in ints] == [[0, 1]] * 4
                assert list(doubles[0]) == pytest.approx([0.25, 0.25])
                assert list(doubles[1]) == pytest.approx([0.25, 0.25])
                assert list(doubles[2]) == pytest.approx([1.0, 1.0])
                assert list(doubles[3]) == [0.0, 0.0]
                status = library.mgu_submodels_exchange(
                    submodels, 0, 3, *ints, *doubles
                )
                assert status == INVALID_ARGUMENT
                # the centers are on the face's normal, so no ghost nodes
                ghosts = (ctypes.c_int * 4)()
                weights = (ctypes.c_double * 4)(1, 1, 1, 1)
                left_out = ctypes.c_int(-1)
                status = library.mgu_submodels_exchange_ghost_nodes(
                    submodels, 0, 2, ghosts, weights, ctypes.byref(left_out)
                )
                assert status == OK
                assert list(ghosts) == [-1] * 4
                assert list(weights) == [0.0] * 4
                assert left_out.value == 0
                status = library.mgu_submodels_exchange_ghost_nodes(
                    submodels, 0, 3, ghosts, weights, ctypes.byref(left_out)
                )
                assert status == INVALID_ARGUMENT
                status = library.mgu_submodels_exchange_ghost_nodes(
                    submodels, 0, 2, ghosts, weights, None
                )
                assert status == INVALID_ARGUMENT
                # horizontal connections in layered layers
                directions = (ctypes.c_int * 2)(-1, -1)
                status = library.mgu_submodels_exchange_directions(
                    submodels, 0, 2, directions
                )
                assert status == OK
                assert list(directions) == [1, 1]
                status = library.mgu_submodels_exchange_directions(
                    submodels, 0, 3, directions
                )
                assert status == INVALID_ARGUMENT
                for model in (-1, 2):
                    part = not_null(LAYERS_POINTER)
                    status = library.mgu_submodels_layers(
                        submodels, model, ctypes.byref(part)
                    )
                    assert status == INVALID_ARGUMENT
                    assert not part
                status = library.mgu_submodels_exchange_count(
                    submodels, 1, *[ctypes.byref(end) for end in ends]
                )
                assert status == INVALID_ARGUMENT
                status = library.mgu_submodels_count(
                    None, *[ctypes.byref(count) for count in counts]
                )
                assert status == INVALID_ARGUMENT
            finally:
                library.mgu_submodels_free(submodels)
            for bad, message in (
                ((-1, 0), b"numbered from 0"),
                ((0, 2), b"but the grid has 2 cells"),
                ((1, 1), b"submodel 0 has no cells"),
            ):
                result = not_null(SUBMODELS_POINTER)
                status = library.mgu_layers_split(
                    layers, 2, (ctypes.c_int * 2)(*bad), ctypes.byref(result)
                )
                assert status == ERROR
                assert not result
                assert message in library.mgu_last_error()
            result = not_null(SUBMODELS_POINTER)
            status = library.mgu_layers_split(layers, 3, models, ctypes.byref(result))
            assert status == INVALID_ARGUMENT
            assert not result
            status = library.mgu_layers_split(layers, 2, None, ctypes.byref(result))
            assert status == INVALID_ARGUMENT
            library.mgu_submodels_free(None)
            # the grouped METIS split: both cells kept together leave one
            # vertex for two submodels; bad groups and a missing output
            found = (ctypes.c_int * 2)()
            offsets, cells = (ctypes.c_int * 2)(0, 2), (ctypes.c_int * 2)(0, 1)
            status = library.mgu_layers_balanced_submodels_grouped(
                layers, 2, 2, 1, offsets, cells, None, found
            )
            assert status == ERROR
            expected = b"leave only 1" if library.mgu_has_metis() else b"without METIS"
            assert expected in library.mgu_last_error()
            for count, bad, message in (
                (-1, (0, 2), b"must not be negative"),
                (1, (1, 2), b"first group offset must be 0"),
            ):
                status = library.mgu_layers_balanced_submodels_grouped(
                    layers, 2, 2, count, (ctypes.c_int * 2)(*bad), cells, None, found
                )
                assert status == ERROR
                assert message in library.mgu_last_error()
            status = library.mgu_layers_balanced_submodels_grouped(
                layers, 2, 2, 0, None, None, None, None
            )
            assert status == INVALID_ARGUMENT
        finally:
            library.mgu_layers_free(layers)
    finally:
        library.mgu_grid_free(grid)
