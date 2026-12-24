"""
Tests the user guide's examples, doc/UserGuide/valley.py, valley_gis.py,
basins.py, gallery.py, uniform_flow.py, well_flow.py, dipping_flow.py,
dipping_fault.py, lloyd_square.py, valley_model.py, valley_split.py, and
valley_existing.py.

It runs from geometry to grid, connections, features, and layers, as a
user of the package would, and runs against each wheel.

Cases:
  - test_example : the valley's Voronoi grid matches its DISV arrays, its
                   connections are symmetric, its hybrid grid centers a
                   Voronoi cell on each feature vertex, covers the valley,
                   and has ghost nodes in its layers, each stream's cells
                   run in order to the confluence's cell, one of the
                   river's, and its layers make the clay's thin cells
                   pass-through and leave them out of the DISU nodes; a
                   raised clay base makes more pass-through, and the first
                   restores them.
  - test_gis     : the valley's geometry read from shapefiles meshes to the
                   same mesh as its coordinates, and the library's reader
                   gives the streams geopandas does (skipped without
                   geopandas).
  - test_basins  : two basins meshed separately, with the points added on
                   their divide given to both, join into a mesh with each
                   divide vertex once and a Voronoi grid of a cell for each
                   vertex, with the north basin's fault on cell faces.
  - test_gallery : each of the gallery's grids has cells, the hybrid grid
                   has both Voronoi cells and triangles, the ring's cell at
                   the well is smaller than the plain grid's, the three
                   basins join into a grid of a cell for each joined vertex,
                   and the face grid's faces run the length of the fault
                   and each divide, from end to end, as the joined grid's
                   faces do along each divide of the basins meshed from
                   mgu.basin_geometries; the lowest split layer has more
                   cells than the triangles and vertical ghost nodes, and
                   the Voronoi layers vertical ghost nodes only; the grid
                   refined by the well's drawdown has a smaller cell at
                   the well than the plain grid; the merged grid has
                   rectangles with the triangles' corners on their sides,
                   and the hole filled with smoothed Voronoi cells is filled
                   exactly, with fewer ghost nodes, all beside rectangles.
  - test_uniform_flow : the aquifer of uniform flow misses the exact heads,
                   direction, and inflow without ghost nodes and gives them
                   with them (skipped without mf6).
  - test_well_flow : a well on a triangle's corner is off its cell's center
                   and misses the Thiem heads by over 0.5 m inside the
                   ring; in the hybrid grid it is at the center of a
                   Voronoi cell and misses them by less than a quarter of
                   that inside the ring and half beyond it (skipped
                   without mf6).
  - test_dipping_flow : full connectivity reduces the dipping aquifer's head
                   errors, below 0.05 m with XT3D (skipped without mf6).
  - test_dipping_fault : a dipping fault's barrier pairs, vertical ones among
                   them, pass less than 3 times a vertical fault's flow,
                   and without its vertical pairs over 100 times as much
                   crosses it (skipped without mf6).
  - test_lloyd_square : smoothing the square raises the share of hexagons
                   off the boundary and lowers the mean centroid offset with
                   each number of passes shown.
  - test_valley_model : the water table of the valley's model is below the
                   land surface away from the lake; its mesh refined by its
                   heads and land surface has more cells, each field limits
                   triangles the other does not, and no head changes by as
                   much as the refinement's head change (skipped without
                   mf6).
  - test_valley_split : the valley's model split by METIS with the fault's
                   pairs and the lake kept whole has every pair and the lake
                   in one submodel and gives the whole model's heads; a
                   split pair changes them (skipped without mf6 or METIS).
  - test_valley_existing : the valley's grid read from its DISV file has the
                         grid's cells, gets ghost nodes from the rounded
                         coordinates without a tolerance and none with it,
                         and splits into its submodels with none on the
                         exchanges.
"""

import runpy
import shutil
from pathlib import Path

import mgu
import numpy as np
import pytest

REPOSITORY = Path(__file__).resolve().parents[2]
GUIDE = REPOSITORY / "doc" / "UserGuide"


def length(points, closed=False):
    """The length of a line, or of a polygon's boundary if closed."""
    xy = np.array(points, dtype=float)
    if closed:
        xy = np.vstack([xy, xy[:1]])
    return np.hypot(*np.diff(xy, axis=0).T).sum()


def cell_area(grid):
    """The area of each cell."""
    return np.array(
        [
            0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
            for x, y in (grid.vertices[cell].T for cell in grid.cells)
        ]
    )


def test_example():
    valley = runpy.run_path(str(REPOSITORY / "doc" / "UserGuide" / "valley.py"))
    grid = valley["grid"]
    assert len(grid.cells) > 1000
    assert len(valley["disv_vertices"]) == len(grid.vertices)
    assert len(valley["disv_cell2d"]) == len(grid.cells)
    connections = valley["connections"]
    cell = np.repeat(np.arange(len(grid.cells)), np.diff(connections.offsets))
    pairs = set(zip(cell.tolist(), connections.cells.tolist(), strict=True))
    assert all((m, n) in pairs for n, m in pairs)
    assert (connections.distances > 0).all()
    # the hybrid grid centers a Voronoi cell on each feature vertex, and its
    # cells cover the valley as the Voronoi grid's do
    hybrid = valley["hybrid"]
    mesh = valley["delaunay_improved"]
    centered = set(hybrid.sources[hybrid.vertex_cells].tolist())
    assert set(valley["features"].tolist()) <= centered
    np.testing.assert_allclose(cell_area(hybrid).sum(), cell_area(grid).sum())
    assert 0 < hybrid.vertex_cells.sum() < len(mesh.vertices)
    # its ghost nodes in the valley's layers interpolate every connection
    found = valley["hybrid_ghost_nodes"]
    assert len(found.weights) > 0 and found.left_out == 0
    assert len(valley["hybrid_gncdata"]) == len(found.weights)
    river, tributary = valley["stream_cells"]
    for cells, stream in zip(valley["stream_cells"], valley["STREAMS"], strict=True):
        assert cells.lengths.sum() == pytest.approx(length(stream))
        # in order: from the cell centered on the first point to the one on
        # the last, each next to the one before
        np.testing.assert_allclose(
            grid.centers[cells.cells[[0, -1]]], [stream[0], stream[-1]]
        )
        for here, there in zip(cells.cells[:-1], cells.cells[1:], strict=True):
            start, end = connections.offsets[here : here + 2]
            assert there in connections.cells[start:end]
    # the tributary ends in the cell centered on the point it shares with the
    # river, which is one of the river's
    confluence = tributary.cells[-1]
    np.testing.assert_allclose(grid.centers[confluence], valley["TRIBUTARY"][-1])
    assert confluence in river.cells
    boundary = valley["boundary_cells"]
    assert boundary.lengths.sum() == pytest.approx(
        length(valley["BOUNDARY"], closed=True)
    )
    np.testing.assert_allclose(grid.centers[valley["well_cells"]], valley["WELLS"])
    layers = valley["layers"]
    x = grid.centers[:, 0]
    clay = layers.botm[0] - layers.botm[1]
    np.testing.assert_array_equal(
        layers.idomain[1] == -1, clay < valley["MINIMUM_THICKNESS"]
    )
    assert (x[layers.idomain[1] == -1] > 2000.0).all()
    np.testing.assert_array_equal(layers.idomain[[0, 2]], 1)
    disu = valley["disu"]
    assert disu["nodes"] == (layers.idomain > 0).sum()
    assert valley["disv"]["nlay"] == 3
    # the raised clay base makes more cells pass-through, and the first
    # elevations restore them
    revised = valley["revised"]
    assert (revised.idomain < 0).sum() > (layers.idomain < 0).sum()
    assert len(revised.disu.cells) == (revised.idomain > 0).sum()
    restored = revised.with_elevations(layers.top, layers.botm)
    np.testing.assert_array_equal(restored.idomain, layers.idomain)


def test_gis(monkeypatch):
    pytest.importorskip("geopandas")
    # valley_gis.py imports valley.py from beside it
    monkeypatch.syspath_prepend(str(GUIDE))
    gis = runpy.run_path(str(GUIDE / "valley_gis.py"))
    valley = runpy.run_path(str(GUIDE / "valley.py"))
    mesh, expected = gis["mesh"], valley["mesh"]
    np.testing.assert_array_equal(mesh.vertices, expected.vertices)
    np.testing.assert_array_equal(mesh.triangles, expected.triangles)
    np.testing.assert_array_equal(mesh.attributes, expected.attributes)
    np.testing.assert_array_equal(mesh.segment_markers, expected.segment_markers)
    # the library's reader gives the streams geopandas does
    streams = mgu.read_features(gis["folder"] / "streams.shp", **gis["columns"])
    assert len(gis["streams"]) == len(streams) == 2
    for feature, other in zip(gis["streams"], streams, strict=True):
        assert (feature.kind, feature.marker, feature.spacing) == (
            other.kind,
            other.marker,
            other.spacing,
        )
        np.testing.assert_array_equal(feature.points, other.points)


def test_uniform_flow(tmp_path):
    if shutil.which("mf6") is None:
        pytest.skip("mf6 is not installed")
    example = runpy.run_path(str(GUIDE / "uniform_flow.py"))
    exact = example["exact_discharge"]
    interior = np.setdiff1d(np.arange(len(example["grid"].cells)), example["ends"])
    for gnc in (False, True):
        heads, discharge, inflow = example["run"](tmp_path / str(gnc), gnc)
        head_error = np.abs(heads - example["exact_heads"]).max()
        discharge_error = np.abs(discharge[interior] - [exact, 0.0]).max()
        inflow_error = abs(inflow - example["exact_inflow"])
        if gnc:
            assert head_error < 1e-7
            assert discharge_error < 1e-6 * exact
            assert inflow_error < 1e-6
        else:
            assert head_error > 1e-3
            assert discharge_error > 1e-2 * exact
            assert inflow_error > 0.1


def test_dipping_flow(tmp_path):
    if shutil.which("mf6") is None:
        pytest.skip("mf6 is not installed")
    example = runpy.run_path(str(GUIDE / "dipping_flow.py"))
    errors = {}
    for connectivity in ("layered", "full"):
        for xt3d in (False, True):
            _, aquifer, expected, head = example["run"](
                tmp_path / f"{connectivity}{int(xt3d)}", connectivity, xt3d
            )
            errors[connectivity, xt3d] = np.abs(head - expected)[aquifer].max()
    assert errors["layered", False] > 0.4
    assert errors["layered", True] > 0.4
    assert errors["full", False] < errors["layered", False] / 2
    assert errors["full", True] < 0.05


def test_dipping_fault(tmp_path):
    if shutil.which("mf6") is None:
        pytest.skip("mf6 is not installed")
    example = runpy.run_path(str(GUIDE / "dipping_fault.py"))
    flows = {}
    for fault, vertical_pairs in (
        ("vertical", True),
        ("dipping", True),
        ("dipping", False),
    ):
        pairs, _, flows[fault, vertical_pairs] = example["run"](
            tmp_path / f"{fault}{int(vertical_pairs)}", fault, vertical_pairs
        )
        if fault == "dipping":
            assert (pairs.cells[:, 0] == pairs.cells[:, 1]).sum() > 0
    assert flows["dipping", True] < 3.0 * flows["vertical", True]
    assert flows["dipping", False] > 100.0 * flows["dipping", True]


def test_lloyd_square():
    example = runpy.run_path(str(GUIDE / "lloyd_square.py"))
    hexagons = [
        example["hexagons"](example["grids"][n], example["smoothed"][n])
        for n in example["PASSES"]
    ]
    offsets = [
        mgu.centroid_offsets(example["smoothed"][n])[0] for n in example["PASSES"]
    ]
    assert np.all(np.diff(hexagons) > 0.0)
    assert np.all(np.diff(offsets) < 0.0)


def test_well_flow(tmp_path):
    if shutil.which("mf6") is None:
        pytest.skip("mf6 is not installed")
    example = runpy.run_path(str(GUIDE / "well_flow.py"))
    errors = {}
    for name, grid in example["grids"].items():
        heads, well, edge = example["run"](tmp_path / name, grid)
        distance, error, inside, outside = example["head_errors"](
            grid, heads, well, edge
        )
        errors[name] = (
            distance[well],
            np.abs(error[inside]).max(),
            np.abs(error[outside]).max(),
        )
        if name == "hybrid":
            assert grid.vertex_cells[well]
    offset, near, far = errors["triangles"]
    hybrid_offset, hybrid_near, hybrid_far = errors["hybrid"]
    assert offset > 1.0
    assert hybrid_offset < 1e-9
    assert near > 0.5 and hybrid_near < 0.5
    assert hybrid_near < near / 4
    assert hybrid_far < far / 2


def test_basins():
    basins = runpy.run_path(str(GUIDE / "basins.py"))
    meshes, joined = basins["meshes"], basins["joined"]
    divide = len(basins["settled"])
    assert len(joined.vertices) == sum(len(m.vertices) for m in meshes) - divide
    assert len(basins["grid"].cells) == len(joined.vertices)
    # the fault's piece ends are corners of the joined grid's cells
    fault = np.array(basins["FAULT"])
    pieces = int(np.ceil(np.hypot(*(fault[1] - fault[0])) / basins["FAULT_SPACING"]))
    ends = fault[0] + np.outer(np.linspace(0.0, 1.0, pieces + 1), fault[1] - fault[0])
    corners = basins["grid"].vertices
    for end in ends:
        assert np.hypot(*(corners - end).T).min() < 1e-9


def test_gallery():
    gallery = runpy.run_path(str(GUIDE / "gallery.py"))
    for name in (
        "voronoi_grid",
        "smoothed_grid",
        "triangle_cells",
        "hybrid",
        "face_grid",
        "joined_grid",
        "face_joined_grid",
        "ring_grid",
        "split_cells",
        "field_grid",
        "merged_grid",
    ):
        assert len(gallery[name].cells) > 100, name
    # the lowest layer is split near the well, and its smaller cells have
    # vertical ghost nodes in the larger cells above them
    assert len(gallery["split_cells"].cells) > len(gallery["triangle_cells"].cells)
    ghost_nodes = gallery["split_ghost_nodes"]
    assert (ghost_nodes.layers[:, 0] != ghost_nodes.layers[:, 1]).any()
    # the Voronoi layers have only vertical ghost nodes, none left out
    ghost_nodes = gallery["voronoi_ghost_nodes"]
    assert (ghost_nodes.layers[:, 0] != ghost_nodes.layers[:, 1]).all()
    assert ghost_nodes.left_out == 0
    # the hybrid grid has Voronoi cells near the stream and well, and
    # triangles elsewhere
    sizes = {len(cell) for cell in gallery["hybrid"].cells}
    assert 3 in sizes and max(sizes) > 3
    # the ring's cells are smaller near the well than the plain grid's
    well = np.array(gallery["WELL"])

    def nearest_area(grid):
        cell = grid.cells[np.argmin(np.hypot(*(grid.centers - well).T))]
        x, y = grid.vertices[cell].T
        return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))

    assert nearest_area(gallery["ring_grid"]) < nearest_area(gallery["voronoi_grid"])
    # refining by the drawdown makes the cells near the well smaller
    assert nearest_area(gallery["field_grid"]) < nearest_area(gallery["voronoi_grid"])
    joined = gallery["joined"]
    assert len(gallery["joined_grid"].cells) == len(joined.vertices)
    # each divide's points, the junction among them, are in two meshes, and
    # the junction in all three
    shared = sum(len(divide) - 1 for divide in gallery["settled"]) + 2
    meshes = gallery["basin_meshes"]
    assert len(joined.vertices) == sum(len(m.vertices) for m in meshes) - shared
    # the faces on each face line cover it, so its piece ends are corners
    # and the basins joined with the divides on faces have them the same way
    faces = [
        (gallery["face_grid"], [*gallery["DIVIDES"], gallery["FAULT"]]),
        (gallery["face_joined_grid"], [*gallery["DIVIDES"], gallery["FAULT"]]),
    ]
    for grid, lines in faces:
        edges = {
            (min(a, b), max(a, b))
            for cell in grid.cells
            for a, b in zip(cell, np.roll(cell, -1), strict=True)
        }
        edges = np.array(sorted(edges))
        for line in lines:
            start, end = np.array(line, dtype=float)
            step = end - start

            def off(points, start=start, step=step):
                along = np.clip((points - start) @ step / (step @ step), 0.0, 1.0)
                return np.hypot(*(points - start - np.outer(along, step)).T)

            a, b = grid.vertices[edges[:, 0]], grid.vertices[edges[:, 1]]
            on = (off(a) < 1e-9) & (off(b) < 1e-9)
            assert np.hypot(*(b - a)[on].T).sum() == pytest.approx(length(line))
            for point in (start, end):
                assert np.hypot(*(grid.vertices - point).T).min() < 1e-9
    # the hole filled with smoothed Voronoi cells: they fill it exactly, and
    # the merged grid needs ghost nodes only beside the rectangles, fewer
    # than with triangles
    rectangles = int(np.count_nonzero(~gallery["in_patch"]))
    merged = gallery["merged_voronoi_grid"]
    area = 0.0
    for cell in merged.cells[rectangles:]:
        x, y = merged.vertices[cell].T
        area += 0.5 * abs((x * np.roll(y, -1) - np.roll(x, -1) * y).sum())
    (x0, y0), (x1, y1) = gallery["PATCH"]
    assert area == pytest.approx((x1 - x0) * (y1 - y0))
    voronoi = mgu.grid_layers(merged, 1.0, [0.0]).ghost_nodes()
    triangles = mgu.grid_layers(gallery["merged_grid"], 1.0, [0.0]).ghost_nodes()
    assert (voronoi.cells[:, :2] < rectangles).any(axis=1).all()
    assert len(voronoi.weights) < len(triangles.weights)


def test_valley_model(tmp_path, monkeypatch):
    if shutil.which("mf6") is None:
        pytest.skip("mf6 is not installed")
    monkeypatch.syspath_prepend(str(GUIDE))
    example = runpy.run_path(str(GUIDE / "valley_model.py"))
    runs = example["refine_by_heads"](tmp_path)
    mesh, grid, heads = runs["valley"]
    _refined, refined_grid, refined_heads = runs["refined"]
    assert len(refined_grid.cells) > len(grid.cells)
    # the water table is below the land surface away from the lake, in both
    # runs, and no upper cell is dry or inactive
    for run_grid, run_heads, run_mesh in (
        (grid, heads, mesh),
        (refined_grid, refined_heads, _refined),
    ):
        _, layers, _, lake, _ = example["build"](run_mesh)
        top = layers.disv_arguments()["top"]
        away = np.ones(len(run_grid.cells), dtype=bool)
        away[lake] = False
        assert (run_heads[0][away] < top[away]).all()
    # each field limits triangles the other does not
    corners = mesh.vertices[mesh.triangles]
    u, v = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    heads_over = area > runs["limits"]["heads"]
    land_over = area > runs["limits"]["land"]
    assert (heads_over & ~land_over).any() and (land_over & ~heads_over).any()
    change = example["head_changes"](runs)
    assert np.abs(change).max() < example["HEAD_CHANGE"]


def test_valley_split(tmp_path, monkeypatch):
    if shutil.which("mf6") is None:
        pytest.skip("mf6 is not installed")
    if not mgu.has_metis():
        pytest.skip("built without METIS")
    monkeypatch.syspath_prepend(str(GUIDE))
    example = runpy.run_path(str(GUIDE / "valley_split.py"))
    _, pairs, lake, found, heads = example["compare"](tmp_path)
    kept = found["kept"]
    assert np.all(kept[pairs[:, 0]] == kept[pairs[:, 1]])
    assert len(set(kept[lake])) == 1
    assert len(set(kept)) == example["SUBMODELS"]
    # kept whole, the split gives the whole model's heads; a pair split
    # between submodels loses its barrier and changes them
    np.testing.assert_allclose(
        heads["kept"], heads["whole"], atol=example["KEPT_TOLERANCE"]
    )
    balanced = found["balanced"]
    assert np.any(balanced[pairs[:, 0]] != balanced[pairs[:, 1]])
    assert np.nanmax(np.abs(heads["balanced"] - heads["whole"])) > 0.5


def test_valley_existing(tmp_path, monkeypatch):
    if not mgu.has_metis():
        pytest.skip("built without METIS")
    monkeypatch.syspath_prepend(str(GUIDE))
    example = runpy.run_path(str(GUIDE / "valley_existing.py"))
    example["write"](tmp_path)
    grid, rounded, layers, submodels = example["read"](tmp_path)
    built = runpy.run_path(str(GUIDE / "valley.py"))["grid"]
    assert len(grid.cells) == len(built.cells)
    assert len(rounded.ghost_nodes().cells) > 0
    assert len(layers.ghost_nodes().cells) == layers.ghost_nodes().left_out == 0
    assert len(set(submodels)) == example["SUBMODELS"]
    split = layers.split(submodels)
    assert split.exchanges
    assert all(
        not np.any([row[-2:] for row in exchange.gncdata()])
        for exchange in split.exchanges
    )
