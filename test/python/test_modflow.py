"""
Tests that MODFLOW 6 runs the grids, when mf6 is installed (pixi run get-mf6).

Flow between fixed heads at the two ends of a rectangle has a head linear in
x, which a grid whose connections are perpendicular to their faces gives
exactly.

Cases:
  - test_voronoi_grid_runs : the Python module's Voronoi grid, in FloPy's DISV
                         package, gives the linear head.
  - test_disv_file_runs : the DISV file the disv command writes, run in place
                         of FloPy's, gives the linear head.
  - test_write_disv_runs : the DISV file the Python module's write_disv
                         writes, run in place of FloPy's, gives the linear
                         head.
  - test_disu_runs     : the Voronoi grid in DISU, with its connections, gives
                         the linear head and the uniform specific discharge,
                         as in DISV.
  - test_layers_run    : three layers of the Voronoi grid, with pass-through,
                         thin, and inactive cells, give the same heads in
                         DISV and DISU.
  - test_layer_files_run : the DISV and DISU files the disv and disu commands
                         write for those layers, lowered below the heads,
                         from files of values, give the heads of the Python
                         module's layers, and so does the MODFLOW-USG DISU
                         file in mfusg and mfusgt, where installed (pixi run
                         get-mfusg).
  - test_ghost_nodes_run : a triangle grid on centroids, without ghost nodes,
                         misses the linear head; with the Python module's
                         ghost nodes, or the GNC files disv and disu write
                         with -n, in DISV and DISU, it gives the linear head,
                         and so does the MODFLOW-USG GNC file in mfusg and
                         mfusgt, where installed.
  - test_ghost_nodes_uniform_flow : a refined and improved triangle grid on
                         centroids misses the uniform specific discharge and
                         the inflow without ghost nodes, and gives them, and
                         the linear head, with them.
  - test_hybrid_grid_uniform_flow : a hybrid grid of a refined and improved
                         mesh, Voronoi cells around a line and triangles
                         elsewhere, misses the uniform flow without ghost
                         nodes, and gives it, in DISV and DISU, with the
                         ghost nodes of its triangles and the cells between.
  - test_clipped_rectangles_run : squares cut to a hexagon miss the linear
                         head, fixed in the cut cells, without ghost nodes,
                         and give it with the Python module's, and with the
                         DISV, DISU, and GNC files disv and disu write with
                         --delr, --delc, --domain, and --clip.
  - test_quadtree_runs : squares split around a well, a river, and a pond
                         miss the linear head without ghost nodes and give it
                         with them.
  - test_dis_runs      : rows and columns graded from a well and a river, in
                         the DIS file dis writes, give the linear head
                         between fixed heads at the ends; cut to a domain
                         with a hole and split into two DIS submodels, and
                         into four offset in x and y, joined by exchanges,
                         they give the whole model's heads, with and without
                         XT3D at an angle to the rows and columns (only with
                         XT3D do the heads depend on the offsets).
  - test_submodels_run : the layers of test_layers_run split into three
                         submodels joined by GWF-GWF exchanges, across a
                         pass-through band and inactive cells, give the
                         whole model's heads in DISV and DISU, and so do
                         flat layers with the inactive cells, with
                         anisotropic conductivity at an angle by XT3D in the
                         models and the exchanges.
  - test_basin_submodels_run : the box meshed as three basins, joined, and
                         split by cell_polygons into a submodel for each
                         basin gives the whole model's heads.
  - test_balanced_submodels_run : the layers of test_layers_run split by
                         METIS into four submodels give the whole model's
                         heads in DISV and DISU (skipped without METIS).
  - test_balanced_barrier_run : the layers of test_layers_run split by
                         METIS into four submodels with each pair of an HFB
                         fault in one, the barrier there, give the whole
                         model's heads with the barrier (skipped without
                         METIS).
  - test_submodel_ghost_nodes_run : triangles on their centroids in two
                         layers, split into three submodels with ghost nodes
                         in each and, explicit, on each exchange, give the
                         exact head of flow between the ends in DISV and DISU.
  - test_submodel_files_run : the files disv and disu write with -P for
                         those submodels, of the command line's mesh, run in
                         place of FloPy's and give the exact head.
  - test_full_connectivity_runs : with XT3D, full connectivity gives the linear
                         head along a dipping aquifer and layered does not.
  - test_full_connectivity_barrier_runs : an HFB of full connectivity's barrier
                         pairs stops all flow across a fault; layered pairs do not.
  - test_full_connectivity_split_runs : two submodels with full connectivity
                         and XT3D give the linear head along a dipping aquifer.
  - test_full_connectivity_usg_runs : MODFLOW-USG matches MODFLOW 6 with
                         LAYTYP 4 and not with LAYTYP 0 (skipped without mfusg).
"""

import itertools
import os
import shutil
import subprocess

import mgu
import numpy as np
import pytest

flopy = pytest.importorskip("flopy")
pytestmark = pytest.mark.skipif(
    shutil.which("mf6") is None, reason="mf6 is not installed"
)

LENGTH, WIDTH = 10.0, 4.0
# an HFB fault across part of the box, off the cell centers
FAULT = [(5.03, 0.3), (5.03, 2.6)]
# the heads at the west and east ends
WEST_HEAD, EAST_HEAD = 1.0, 0.0


def run_model(workspace, vertices, cell2d, disv_file=None, connections=None):
    """The heads and specific discharge of a steady model with the grid and
    fixed heads at the ends, with its DISV file replaced by disv_file if
    given, or in DISU with the connections if given."""
    centers = np.array([cell[1:3] for cell in cell2d])
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-12,
        inner_dvclose=1e-12,
        rcloserecord=[1e-10, "strict"],
        inner_maximum=500,
        linear_acceleration="bicgstab",
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="grid", save_flows=True)
    if connections is None:
        flopy.mf6.ModflowGwfdisv(
            model,
            nlay=1,
            ncpl=len(cell2d),
            nvert=len(vertices),
            top=1.0,
            botm=0.0,
            vertices=vertices,
            cell2d=cell2d,
        )
    else:
        add_disu(model, vertices, cell2d, connections)
    flopy.mf6.ModflowGwfnpf(model, k=1.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(model, strt=0.5)
    # DISU cells have no layer
    layer = () if connections is not None else (0,)
    fixed = [
        [(*layer, cell), WEST_HEAD] for cell in np.flatnonzero(centers[:, 0] == 0.0)
    ]
    fixed += [
        [(*layer, cell), EAST_HEAD] for cell in np.flatnonzero(centers[:, 0] == LENGTH)
    ]
    flopy.mf6.ModflowGwfchd(model, stress_period_data=fixed)
    flopy.mf6.ModflowGwfoc(
        model,
        head_filerecord="grid.hds",
        budget_filerecord="grid.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    simulation.write_simulation(silent=True)
    if disv_file is not None:
        shutil.copy(disv_file, workspace / "grid.disv")
    success, _ = simulation.run_simulation(silent=True)
    assert success
    discharge = model.output.budget().get_data(text="DATA-SPDIS")[0]
    return (
        centers,
        model.output.head().get_data().ravel(),
        np.column_stack([discharge["qx"], discharge["qy"]]),
    )


def add_disu(model, vertices, cell2d, connections):
    """A one-layer DISU package with the grid's horizontal connections; each
    cell's row starts with the cell itself."""
    xy = np.array([vertex[1:] for vertex in vertices])
    corners = [cell[4:] for cell in cell2d]
    area = [
        0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
        for x, y in (xy[cell].T for cell in corners)
    ]
    iac, ja, cl12, hwva, angldegx = [], [], [], [], []
    for cell, (start, end) in enumerate(itertools.pairwise(connections.offsets)):
        iac.append(end - start + 1)
        ja += [cell, *connections.cells[start:end]]
        cl12 += [0.0, *connections.distances[start:end]]
        hwva += [0.0, *connections.widths[start:end]]
        angldegx += [0.0, *connections.angles[start:end]]
    flopy.mf6.ModflowGwfdisu(
        model,
        nodes=len(cell2d),
        nja=len(ja),
        nvert=len(vertices),
        top=1.0,
        bot=0.0,
        area=area,
        iac=iac,
        ja=ja,
        ihc=[1] * len(ja),
        cl12=cl12,
        hwva=hwva,
        angldegx=angldegx,
        vertices=vertices,
        cell2d=cell2d,
    )


def run_program(*arguments):
    """Run the command-line program, failing the test if it fails."""
    program = os.environ["MGU_PROGRAM"]
    return subprocess.run([program, *arguments], check=True, capture_output=True)


def box_mesh_python():
    """The box meshed through the Python module, as the models here mesh it."""
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
    return mgu.generate(
        geometry, maximum_area=0.2, minimum_angle=28, conforming_delaunay=True
    )


def box_mesh(tmp_path, area):
    """Write the box as box.poly, mesh it with the command line with
    triangles of at most an area, and return the mesh's base, box.1."""
    (tmp_path / "box.poly").write_text(
        f"4 2 0 0\n1 0 0\n2 {LENGTH} 0\n3 {LENGTH} {WIDTH}\n4 0 {WIDTH}\n"
        "4 0\n1 1 2\n2 2 3\n3 3 4\n4 4 1\n0\n"
    )
    base = str(tmp_path / "box")
    run_program("generate", "-a", str(area), "-q", "28", "-D", base)
    return f"{base}.1"


def linear_head(x):
    return WEST_HEAD + (EAST_HEAD - WEST_HEAD) * x / LENGTH


def check_linear(centers, heads):
    expected = linear_head(centers[:, 0])
    np.testing.assert_allclose(heads, expected, atol=1e-8)


def test_voronoi_grid_runs(tmp_path):
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
    mesh = mgu.generate(
        geometry, maximum_area=0.2, minimum_angle=28, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    centers, heads, _ = run_model(tmp_path, grid.disv_vertices(), grid.disv_cell2d())
    check_linear(centers, heads)


def test_disv_file_runs(tmp_path):
    base = box_mesh(tmp_path, 0.2)[: -len(".1")]
    run_program("disv", f"{base}.1")
    # the grid as the file gives it, for FloPy, whose own DISV file is replaced
    # by the program's
    vertices, cell2d, block = [], [], None
    for words in (line.split() for line in open(f"{base}.1.disv")):
        if words[:1] == ["BEGIN"] or words[:1] == ["END"]:
            block = words[1] if words[0] == "BEGIN" else None
        elif block == "VERTICES":
            vertices.append([int(words[0]) - 1, float(words[1]), float(words[2])])
        elif block == "CELL2D":
            corners = [int(word) - 1 for word in words[4:]]
            cell2d.append(
                [int(words[0]) - 1, float(words[1]), float(words[2]), len(corners)]
            )
            cell2d[-1] += corners
    workspace = tmp_path / "model"
    centers, heads, _ = run_model(
        workspace, vertices, cell2d, disv_file=f"{base}.1.disv"
    )
    check_linear(centers, heads)


def test_write_disv_runs(tmp_path):
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
    mesh = mgu.generate(
        geometry, maximum_area=0.2, minimum_angle=28, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    mgu.write_disv(tmp_path / "grid.disv", grid, 1.0, 0.0)
    centers, heads, _ = run_model(
        tmp_path / "model",
        grid.disv_vertices(),
        grid.disv_cell2d(),
        disv_file=tmp_path / "grid.disv",
    )
    check_linear(centers, heads)


def test_disu_runs(tmp_path):
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
    mesh = mgu.generate(
        geometry, maximum_area=0.2, minimum_angle=28, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    arguments = (grid.disv_vertices(), grid.disv_cell2d())
    centers, heads, discharge = run_model(
        tmp_path / "disu", *arguments, connections=mgu.cell_connections(grid)
    )
    check_linear(centers, heads)
    _, disv_heads, disv_discharge = run_model(tmp_path / "disv", *arguments)
    np.testing.assert_allclose(heads, disv_heads, atol=1e-8)
    # the exact specific discharge is uniform, along x
    exact = [(WEST_HEAD - EAST_HEAD) / LENGTH, 0.0]
    np.testing.assert_allclose(discharge, np.tile(exact, (len(heads), 1)), atol=1e-7)
    np.testing.assert_allclose(disv_discharge, discharge, atol=1e-7)


def npf(model, xt3d):
    """The NPF package of the layered models: isotropic horizontal
    conductivity, or with xt3d, conductivity 0.3 across a direction 30
    degrees from the x axis, by XT3D, which needs ANGLDEGX."""
    if xt3d:
        flopy.mf6.ModflowGwfnpf(
            model, k=1.0, k22=0.3, k33=0.1, angle1=30.0, xt3doptions=True
        )
    else:
        flopy.mf6.ModflowGwfnpf(model, k=1.0, k33=0.1)


def add_barrier(model, layers, pairs, disu):
    """An HFB barrier between each pair of cells, given as cells of the
    layers' grid, in every layer where both are active."""
    records = []
    for layer in range(len(layers.botm)):
        for cell, other in pairs:
            if layers.nodes[layer, cell] < 0 or layers.nodes[layer, other] < 0:
                continue
            if disu:
                ids = (layers.nodes[layer, cell],), (layers.nodes[layer, other],)
            else:
                ids = (layer, cell), (layer, other)
            records.append([*ids, 1e-3])
    flopy.mf6.ModflowGwfhfb(model, maxhfb=len(records), stress_period_data=records)


def run_layers(workspace, layers, disu, dis_file=None, xt3d=False, barrier=()):
    """The heads of a steady model of the layers, in DISV or DISU, with a
    fixed head at the west end of the top layer and the east end of the
    bottom layer, as an array of layer by cell (nan where there is no node);
    FloPy's DISV or DISU file is replaced by dis_file if given; with xt3d,
    the horizontal conductivity is anisotropic, at an angle, by XT3D; an HFB
    barrier separates each pair of cells in barrier."""
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-12,
        inner_dvclose=1e-12,
        rcloserecord=[1e-10, "strict"],
        outer_maximum=50,
        inner_maximum=2000,
        # XT3D makes the matrix nonsymmetric
        linear_acceleration="bicgstab" if xt3d else "cg",
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="layers")
    if disu:
        flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    else:
        flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
    npf(model, xt3d)
    if len(barrier):
        add_barrier(model, layers, barrier, disu)
    flopy.mf6.ModflowGwfic(model, strt=0.5)
    x = layers.grid.centers[:, 0]
    bottom = len(layers.botm) - 1
    fixed = []
    for layer, cells, head in (
        (0, np.flatnonzero(x == 0.0), WEST_HEAD),
        (bottom, np.flatnonzero(x == LENGTH), EAST_HEAD),
    ):
        for cell in cells:
            cellid = (layers.nodes[layer, cell],) if disu else (layer, cell)
            fixed.append([cellid, head])
    flopy.mf6.ModflowGwfchd(model, stress_period_data=fixed)
    flopy.mf6.ModflowGwfoc(
        model, head_filerecord="layers.hds", saverecord=[("HEAD", "ALL")]
    )
    simulation.write_simulation(silent=True)
    if dis_file is not None:
        shutil.copy(dis_file, workspace / f"layers.{'disu' if disu else 'disv'}")
    success, _ = simulation.run_simulation(silent=True)
    assert success
    heads = model.output.head().get_data().ravel()
    if disu:
        result = np.full(layers.nodes.shape, np.nan)
        result[layers.disu.layers, layers.disu.cells] = heads
        return result
    heads = heads.reshape(layers.nodes.shape)
    return np.where(layers.nodes >= 0, heads, np.nan)


def test_layers_run(tmp_path):
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
    mesh = mgu.generate(
        geometry, maximum_area=0.2, minimum_angle=28, conforming_delaunay=True
    )
    grid = mgu.voronoi_grid(mesh)
    x, y = grid.centers.T
    # a top sloping to the east, from the mesh's vertices, and a middle
    # layer that thins to nothing in a band and is cut out of a patch
    top = mgu.values_at_centers(grid, mesh, 10.0 - 0.2 * mesh.vertices[:, 0])
    middle = np.where(np.abs(x - 5.0) < 1.0, 5.0 - 0.01, 3.0)
    botm = np.array([np.full_like(x, 5.0), middle, np.full_like(x, 0.0)])
    idomain = np.ones(botm.shape, dtype=int)
    idomain[1, (x > 7.0) & (y > 2.0)] = 0
    layers = mgu.grid_layers(grid, top, botm, idomain, minimum_thickness=0.1)
    assert (layers.idomain[1] == -1).sum() > 0
    assert (layers.idomain == 0).sum() == (idomain == 0).sum()
    disv = run_layers(tmp_path / "disv", layers, disu=False)
    disu = run_layers(tmp_path / "disu", layers, disu=True)
    np.testing.assert_array_equal(np.isnan(disv), np.isnan(disu))
    np.testing.assert_allclose(disu, disv, atol=1e-8)
    # flow crosses the thin band only through its pass-through cells
    assert np.nanmax(disu) - np.nanmin(disu) > 0.5


# the layers of test_layer_files_run are those of test_layers_run lowered by
# 10, so the heads are above every bottom, which MODFLOW-USG needs and
# MODFLOW 6 does not
LOWERED = 10.0


def lowered_layers(mesh, grid):
    """The top of each mesh vertex, and the bottoms and idomain of each cell
    in each layer, of test_layers_run lowered by LOWERED."""
    x, y = grid.centers.T
    top = 10.0 - 0.2 * mesh.vertices[:, 0] - LOWERED
    middle = np.where(np.abs(x - 5.0) < 1.0, 5.0 - 0.01, 3.0)
    botm = np.array([np.full_like(x, 5.0), middle, np.full_like(x, 0.0)]) - LOWERED
    idomain = np.ones(botm.shape, dtype=int)
    idomain[1, (x > 7.0) & (y > 2.0)] = 0
    return top, botm, idomain


def layer_options(tmp_path, mesh, grid):
    """The options of the disv and disu commands for lowered_layers, with the
    top in a file of the mesh's vertices and the middle layer's bottom and
    idomain in files of the cells."""
    top, botm, idomain = lowered_layers(mesh, grid)
    np.savetxt(tmp_path / "top.txt", top)
    np.savetxt(tmp_path / "middle.txt", botm[1])
    np.savetxt(tmp_path / "idomain.txt", idomain[1], fmt="%d")
    return [
        *("-t", str(tmp_path / "top.txt"), "-b", str(botm[0, 0]), "-b"),
        *(str(tmp_path / "middle.txt"), "-b", str(botm[2, 0]), "-i", "1", "-i"),
        *(str(tmp_path / "idomain.txt"), "-i", "1", "-m", "0.1"),
    ]


def read_mesh(base):
    """The mesh in Triangle's .node and .ele files, numbered from 1."""
    node = np.loadtxt(f"{base}.node", skiprows=1, comments="#", ndmin=2)
    ele = np.loadtxt(f"{base}.ele", skiprows=1, comments="#", dtype=int, ndmin=2)
    return mgu.Mesh(node[:, 1:3], ele[:, 1:4] - 1)


def test_layer_files_run(tmp_path):
    base = box_mesh(tmp_path, 0.2)
    mesh = read_mesh(base)
    grid = mgu.voronoi_grid(mesh)
    options = layer_options(tmp_path, mesh, grid)
    for command in ("disv", "disu"):
        run_program(command, *options, base)
    top, botm, idomain = lowered_layers(mesh, grid)
    top = mgu.values_at_centers(grid, mesh, top)
    layers = mgu.grid_layers(grid, top, botm, idomain, minimum_thickness=0.1)
    expected = run_layers(tmp_path / "python", layers, disu=False)
    disv = run_layers(tmp_path / "disv", layers, False, f"{base}.disv")
    disu = run_layers(tmp_path / "disu", layers, True, f"{base}.disu")
    for heads in (disv, disu):
        np.testing.assert_array_equal(np.isnan(heads), np.isnan(expected))
        np.testing.assert_allclose(heads, expected, atol=1e-8)
    for program_name in ("mfusg", "mfusgt"):
        if shutil.which(program_name) is None:
            continue
        run_program("disu", "-f", "usg", "-o", f"{base}.usg", *options, base)
        heads = run_usg(
            tmp_path / program_name, layers, f"{base}.usg.disu", program_name
        )
        np.testing.assert_array_equal(np.isnan(heads), np.isnan(expected))
        np.testing.assert_allclose(heads, expected, atol=1e-6)


def run_usg(workspace, layers, disu_file, program_name):
    """The heads of the model of run_layers in MODFLOW-USG or
    MODFLOW-USG-Transport, with FloPy's packages and disu_file for DISU."""
    d = layers.disu
    layer_count = len(layers.botm)
    in_layer = [d.layers == layer for layer in range(layer_count)]
    model = flopy.mfusg.MfUsg(
        modelname="layers", model_ws=workspace, exe_name=program_name, structured=False
    )
    # replaced by disu_file; FloPy needs it for the other packages
    flopy.mfusg.MfUsgDisU(
        model,
        nodes=len(d.cells),
        nlay=layer_count,
        njag=len(d.ja),
        nodelay=[int(nodes.sum()) for nodes in in_layer],
        top=[d.top[nodes] for nodes in in_layer],
        bot=[d.bot[nodes] for nodes in in_layer],
        area=[d.area[nodes] for nodes in in_layer],
        iac=d.iac,
        ja=d.ja,
        cl12=d.cl12,
        fahl=d.hwva,
    )
    x = layers.grid.centers[d.cells, 0]
    west = (d.layers == 0) & (x == 0.0)
    east = (d.layers == layer_count - 1) & (x == LENGTH)
    ibound = np.where(west | east, -1, 1)
    strt = np.where(west, WEST_HEAD, np.where(east, EAST_HEAD, 0.5))
    flopy.mfusg.MfUsgBas(
        model,
        ibound=[ibound[nodes] for nodes in in_layer],
        strt=[strt[nodes] for nodes in in_layer],
        structured=False,
    )
    flopy.mfusg.MfUsgLpf(model, hk=1.0, vka=0.1)
    flopy.mfusg.MfUsgSms(
        model,
        hclose=1e-8,
        hiclose=1e-10,
        mxiter=50,
        iter1=2000,
        linmeth=2,
        rclosepcgu=1e-10,
    )
    flopy.modflow.ModflowOc(model, stress_period_data={(0, 0): ["save head"]})
    model.write_input()
    shutil.copy(disu_file, workspace / "layers.disu")
    success, _ = model.run_model(silent=True)
    assert success
    heads = np.concatenate(flopy.utils.HeadUFile(workspace / "layers.hds").get_data())
    result = np.full(layers.nodes.shape, np.nan)
    result[d.layers, d.cells] = heads
    return result


def run_triangles(
    workspace, layers, disu=False, gncdata=None, files=(), fixed_cells=None
):
    """The heads, specific discharge, and inflow through the west end of a
    steady one-layer model of the layers between fixed linear heads in the
    cells on the ends, or fixed_cells if given, in DISV or DISU, with the
    ghost nodes of gncdata if given; files replace FloPy's, by extension."""
    centers = layers.grid.centers
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-10,
        inner_dvclose=1e-11,
        rcloserecord=[1e-9, "strict"],
        inner_maximum=500,
        # ghost nodes make the matrix nonsymmetric
        linear_acceleration="cg" if gncdata is None else "bicgstab",
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="triangles", save_flows=True)
    if disu:
        flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    else:
        flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
    flopy.mf6.ModflowGwfnpf(model, k=1.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(model, strt=0.5)
    ends = end_cells(layers.grid) if fixed_cells is None else fixed_cells
    flopy.mf6.ModflowGwfchd(
        model,
        stress_period_data=[
            [(cell,) if disu else (0, cell), linear_head(centers[cell, 0])]
            for cell in ends
        ],
    )
    if gncdata is not None:
        flopy.mf6.ModflowGwfgnc(
            model, numgnc=len(gncdata), numalphaj=2, gncdata=gncdata
        )
    flopy.mf6.ModflowGwfoc(
        model,
        head_filerecord="triangles.hds",
        budget_filerecord="triangles.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    simulation.write_simulation(silent=True)
    for extension, name in files:
        shutil.copy(name, workspace / f"triangles.{extension}")
    success, _ = simulation.run_simulation(silent=True)
    assert success
    budget = model.output.budget()
    discharge = budget.get_data(text="DATA-SPDIS")[0]
    fixed = budget.get_data(text="CHD")[0]
    west = [cell for cell in ends if centers[cell, 0] < LENGTH / 2]
    return (
        model.output.head().get_data().ravel(),
        np.column_stack([discharge["qx"], discharge["qy"]]),
        fixed["q"][np.isin(fixed["node"] - 1, west)].sum(),
    )


def end_cells(grid):
    """The cells with a side on the west or east end."""
    return [
        cell
        for cell, corners in enumerate(grid.cells)
        if any(
            np.count_nonzero(grid.vertices[corners, 0] == x) >= 2 for x in (0.0, LENGTH)
        )
    ]


def run_usg_triangles(workspace, layers, disu_file, gnc_file, program_name):
    """The heads of the model of run_triangles in MODFLOW-USG or
    MODFLOW-USG-Transport, with disu_file and gnc_file."""
    d = layers.disu
    model = flopy.mfusg.MfUsg(
        modelname="triangles",
        model_ws=workspace,
        exe_name=program_name,
        structured=False,
    )
    # replaced by the files; FloPy needs them for the other packages
    flopy.mfusg.MfUsgDisU(
        model,
        nodes=len(d.cells),
        nlay=1,
        njag=len(d.ja),
        nodelay=[len(d.cells)],
        top=[d.top],
        bot=[d.bot],
        area=[d.area],
        iac=d.iac,
        ja=d.ja,
        cl12=d.cl12,
        fahl=d.hwva,
    )
    flopy.mfusg.MfUsgGnc(model, numgnc=1, numalphaj=2, gncdata=[(0, 1, 0, 1, 0.0, 0.0)])
    ends = end_cells(layers.grid)
    ibound = np.ones(len(d.cells), dtype=int)
    ibound[ends] = -1
    strt = np.full(len(d.cells), 0.5)
    strt[ends] = linear_head(layers.grid.centers[ends, 0])
    flopy.mfusg.MfUsgBas(model, ibound=[ibound], strt=[strt], structured=False)
    flopy.mfusg.MfUsgLpf(model, hk=1.0)
    flopy.mfusg.MfUsgSms(
        model,
        hclose=1e-10,
        hiclose=1e-11,
        mxiter=50,
        iter1=2000,
        linmeth=2,
        rclosepcgu=1e-10,
    )
    flopy.modflow.ModflowOc(model, stress_period_data={(0, 0): ["save head"]})
    model.write_input()
    shutil.copy(disu_file, workspace / "triangles.disu")
    shutil.copy(gnc_file, workspace / "triangles.gnc")
    success, _ = model.run_model(silent=True)
    assert success
    return np.concatenate(flopy.utils.HeadUFile(workspace / "triangles.hds").get_data())


def test_ghost_nodes_run(tmp_path):
    base = box_mesh(tmp_path, 0.05)
    grid = mgu.triangle_grid(read_mesh(base), "centroid")
    layers = mgu.grid_layers(grid, 1.0, [0.0])
    expected = linear_head(grid.centers[:, 0])
    heads = run_triangles(tmp_path / "none", layers)[0]
    assert np.max(np.abs(heads - expected)) > 1e-3

    found = layers.ghost_nodes()
    assert found.left_out == 0
    heads = run_triangles(tmp_path / "python", layers, gncdata=found.gncdata())[0]
    np.testing.assert_allclose(heads, expected, atol=1e-8)
    options = ["-g", "centroid", "-n", "-t", "1", "-b", "0"]
    for command in ("disv", "disu"):
        run_program(command, *options, base)
        disu = command == "disu"
        heads = run_triangles(
            tmp_path / command,
            layers,
            disu,
            found.gncdata(command),
            [(command, f"{base}.{command}"), ("gnc", f"{base}.gnc")],
        )[0]
        np.testing.assert_allclose(heads, expected, atol=1e-8)
    for program_name in ("mfusg", "mfusgt"):
        if shutil.which(program_name) is None:
            continue
        run_program("disu", "-f", "usg", "-o", f"{base}.usg", *options, base)
        heads = run_usg_triangles(
            tmp_path / program_name,
            layers,
            f"{base}.usg.disu",
            f"{base}.usg.gnc",
            program_name,
        )
        np.testing.assert_allclose(heads, expected, atol=1e-6)


def test_ghost_nodes_uniform_flow(tmp_path):
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
    mesh = mgu.generate(geometry, maximum_area=0.2, minimum_angle=28)
    refined = mgu.refine(mesh, minimum_angle=28, maximum_angle=100)
    improved = mgu.improve(refined, maximum_angle=90)
    layers = mgu.grid_layers(mgu.triangle_grid(improved, "centroid"), 1.0, [0.0])
    interior = np.setdiff1d(np.arange(len(layers.grid.cells)), end_cells(layers.grid))
    # Darcy's law with a hydraulic conductivity of 1 and a thickness of 1
    gradient = (WEST_HEAD - EAST_HEAD) / LENGTH
    exact = np.tile([gradient, 0.0], (len(interior), 1))
    _, discharge, inflow = run_triangles(tmp_path / "none", layers)
    assert np.abs(discharge[interior] - exact).max() > 1e-2
    assert abs(inflow - gradient * WIDTH) > 1e-3
    found = layers.ghost_nodes()
    assert found.left_out == 0
    heads, discharge, inflow = run_triangles(
        tmp_path / "gnc", layers, gncdata=found.gncdata()
    )
    np.testing.assert_allclose(heads, linear_head(layers.grid.centers[:, 0]), atol=1e-8)
    np.testing.assert_allclose(discharge[interior], exact, atol=1e-8)
    assert inflow == pytest.approx(gradient * WIDTH, abs=1e-8)


def test_hybrid_grid_uniform_flow(tmp_path):
    geometry = mgu.Geometry()
    geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
    geometry.add_line([(2, 2), (8, 2.5)], spacing=0.4, marker=2)
    mesh = mgu.generate(
        geometry, maximum_area=0.1, minimum_angle=28, conforming_delaunay=True
    )
    # refined and improved toward right triangles before the Voronoi cells
    # are cut out of it
    mesh = mgu.refine(
        mesh, minimum_angle=28, maximum_angle=100, conforming_delaunay=True
    )
    mesh = mgu.improve(mesh, maximum_angle=90)
    grid = mgu.hybrid_grid(mesh, mgu.feature_vertices(mesh, [2], distance=0.5))
    assert grid.vertex_cells.any() and not grid.vertex_cells.all()
    layers = mgu.grid_layers(grid, 1.0, [0.0])
    interior = np.setdiff1d(np.arange(len(grid.cells)), end_cells(grid))
    gradient = (WEST_HEAD - EAST_HEAD) / LENGTH
    exact = np.tile([gradient, 0.0], (len(interior), 1))
    _, discharge, _ = run_triangles(tmp_path / "none", layers)
    assert np.abs(discharge[interior] - exact).max() > 1e-2
    found = layers.ghost_nodes()
    assert found.left_out == 0
    for disu in (False, True):
        heads, discharge, inflow = run_triangles(
            tmp_path / ("disu" if disu else "disv"),
            layers,
            disu,
            found.gncdata("disu" if disu else "disv"),
        )
        np.testing.assert_allclose(heads, linear_head(grid.centers[:, 0]), atol=1e-8)
        np.testing.assert_allclose(discharge[interior], exact, atol=1e-6)
        assert inflow == pytest.approx(gradient * WIDTH, abs=1e-7)


def test_clipped_rectangles_run(tmp_path):
    # a hexagon, clockwise, over squares of 0.5, cut to it
    domain = [(0.3, 2.0), (2.0, 3.8), (8.1, 3.7), (9.7, 2.0), (8.0, 0.25), (2.0, 0.3)]
    widths = ["--delr", "20x0.5", "--delc", "8x0.5", "--clip", "0.1"]
    grid = mgu.structured_grid([0.5] * 20, [0.5] * 8, domain=domain, clip=0.1)
    layers = mgu.grid_layers(grid, 1.0, [0.0])
    areas = np.array(
        [
            0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
            for x, y in (grid.vertices[corners].T for corners in grid.cells)
        ]
    )
    cut = np.flatnonzero(areas < 0.25 - 1e-12)
    expected = linear_head(grid.centers[:, 0])
    heads = run_triangles(tmp_path / "none", layers, fixed_cells=cut)[0]
    assert np.max(np.abs(heads - expected)) > 1e-3

    found = layers.ghost_nodes()
    assert found.left_out == 0
    heads = run_triangles(
        tmp_path / "python", layers, gncdata=found.gncdata(), fixed_cells=cut
    )[0]
    np.testing.assert_allclose(heads, expected, atol=1e-8)
    (tmp_path / "domain.txt").write_text("".join(f"{x} {y}\n" for x, y in domain))
    base = str(tmp_path / "hexagon")
    for command in ("disv", "disu"):
        run_program(
            command, *widths, "--domain", str(tmp_path / "domain.txt"), "-n", base
        )
        heads = run_triangles(
            tmp_path / command,
            layers,
            command == "disu",
            found.gncdata(command),
            [(command, f"{base}.{command}"), ("gnc", f"{base}.gnc")],
            fixed_cells=cut,
        )[0]
        np.testing.assert_allclose(heads, expected, atol=1e-8)


def test_quadtree_runs(tmp_path):
    # squares split around a well, a river, and a pond, between fixed heads
    features = [
        ("point", [(3.3, 1.7)], 3),
        ("line", [(6.6, 0.0), (7.1, 4.0)], 2),
        ("polygon", [(1.0, 2.5), (2.0, 3.5), (2.5, 2.5)], 2),
    ]
    grid = mgu.quadtree_grid([0.5] * 20, [0.5] * 8, features=features)
    layers = mgu.grid_layers(grid, 1.0, [0.0])
    expected = linear_head(grid.centers[:, 0])
    heads = run_triangles(tmp_path / "none", layers)[0]
    assert np.max(np.abs(heads - expected)) > 1e-3
    found = layers.ghost_nodes()
    assert found.left_out == 0
    heads = run_triangles(tmp_path / "gnc", layers, gncdata=found.gncdata())[0]
    np.testing.assert_allclose(heads, expected, atol=1e-8)


def read_dis_widths(name):
    """The DELR and DELC of a DIS file."""
    words = open(name).read().split()
    columns = int(words[words.index("NCOL") + 1])
    rows = int(words[words.index("NROW") + 1])
    at = words.index("DELR") + 2
    delr = [float(w) for w in words[at : at + columns]]
    at = words.index("DELC") + 2
    delc = [float(w) for w in words[at : at + rows]]
    return delr, delc


def read_dis_idomain(name, rows, columns):
    """The IDOMAIN of a two-layer DIS file, as layer by row by column."""
    words = open(name).read().split()
    at = words.index("IDOMAIN") + 2
    layers = []
    for _ in range(2):
        if words[at] == "CONSTANT":
            layers.append(np.full((rows, columns), int(words[at + 1])))
            at += 2
        else:
            at += 1 if words[at] == "INTERNAL" else 0
            values = [int(w) for w in words[at : at + rows * columns]]
            layers.append(np.reshape(values, (rows, columns)))
            at += rows * columns
    return np.array(layers)


def run_dis(workspace, models, exchanges=(), xt3d=False):
    """The heads of each model of DIS files, each (name, file, fixed), fixed
    the heads of cells (layer, row, column), joined by the exchange files'
    rows, each (first, second, file), first and second numbered from 0; with
    xt3d, as run_layers, and the exchanges use XT3D too."""
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-11,
        inner_dvclose=1e-12,
        rcloserecord=[1e-10, "strict"],
        inner_maximum=1000,
        linear_acceleration="bicgstab",
    )
    gwfs = []
    for name, dis_file, fixed in models:
        model = flopy.mf6.ModflowGwf(simulation, modelname=name)
        delr, delc = read_dis_widths(dis_file)
        flopy.mf6.ModflowGwfdis(
            model,
            nlay=2,
            nrow=len(delc),
            ncol=len(delr),
            delr=delr,
            delc=delc,
            top=1.0,
            botm=[0.5, 0.0],
            filename=f"{name}.dis",
        )
        npf(model, xt3d)
        flopy.mf6.ModflowGwfic(model, strt=0.5)
        if fixed:
            flopy.mf6.ModflowGwfchd(model, stress_period_data=fixed)
        flopy.mf6.ModflowGwfoc(
            model, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "ALL")]
        )
        gwfs.append(model)
    for first, second, exchange_file in exchanges:
        rows = []
        for line in open(exchange_file):
            values = line.split()
            if len(values) == 11:
                ids = [int(v) - 1 for v in values[:6]]
                rows.append(
                    [tuple(ids[:3]), tuple(ids[3:]), 1, *map(float, values[7:11])]
                )
        flopy.mf6.ModflowGwfgwf(
            simulation,
            exgtype="GWF6-GWF6",
            exgmnamea=models[first][0],
            exgmnameb=models[second][0],
            nexg=len(rows),
            auxiliary=["ANGLDEGX"],
            xt3d=xt3d,
            exchangedata=rows,
            filename=f"{first}_{second}.gwfgwf",
        )
    simulation.write_simulation(silent=True)
    for name, dis_file, _ in models:
        shutil.copy(dis_file, workspace / f"{name}.dis")
    success, _ = simulation.run_simulation(silent=True)
    assert success
    return [model.output.head().get_data() for model in gwfs]


def test_dis_runs(tmp_path):
    # rows and columns graded from a well and a north-south river
    (tmp_path / "well.txt").write_text("3.3 1.7\n")
    (tmp_path / "river.txt").write_text("6.6 0\n7.1 4\n")
    graded = ["--smallest", "0.1", "--largest", "0.8", "--growth", "1.3"]
    graded += ["--x-length", str(LENGTH), "--y-length", str(WIDTH)]
    graded += ["--refine-points", str(tmp_path / "well.txt")]
    graded += ["--refine-lines", str(tmp_path / "river.txt")]
    base = str(tmp_path / "graded")
    run_program("dis", *graded, "-t", "1", "-b", "0.5", "-b", "0", base)
    delr, delc = read_dis_widths(f"{base}.dis")
    columns = len(delr)
    x = np.cumsum(delr) - 0.5 * np.array(delr)
    ends = [
        [(layer, row, column), linear_head(x[column])]
        for layer in range(2)
        for row in range(len(delc))
        for column in (0, columns - 1)
    ]
    heads = run_dis(tmp_path / "whole", [("whole", f"{base}.dis", ends)])[0]
    np.testing.assert_allclose(
        heads, np.broadcast_to(linear_head(x), heads.shape), atol=1e-8
    )

    # cut to a domain with a hole
    (tmp_path / "domain.txt").write_text("0 0\n0 4\n9 4\n10 2\n10 0\n")
    (tmp_path / "hole.txt").write_text("4.5 1\n4.5 3\n5.5 3\n5.5 1\n")
    cut = [*graded, "--domain", str(tmp_path / "domain.txt")]
    cut += ["--hole", str(tmp_path / "hole.txt"), "-t", "1", "-b", "0.5", "-b", "0"]
    base = str(tmp_path / "cut")
    run_program("dis", *cut, base)
    rows = len(delc)
    # fixed heads in the active cells of the first and last columns, so the
    # heads vary across the model
    idomain = read_dis_idomain(f"{base}.dis", rows, columns)
    fixed = [
        [(layer, row, column), linear_head(x[column])]
        for layer in range(2)
        for row in range(rows)
        for column in (0, columns - 1)
        if idomain[layer, row, column] > 0
    ]
    # split by columns, offset in x, and in quadrants, offset in x and y;
    # only with XT3D do the heads depend on the offsets, since the interface
    # model places the cells by each submodel's XORIGIN and YORIGIN
    row_of, column_of = np.divmod(np.arange(rows * columns), columns)
    halves = (column_of >= columns // 2).astype(int) + 1
    quadrants = halves + 2 * (row_of >= rows // 2)
    for xt3d in (False, True):
        whole = run_dis(
            tmp_path / f"cut{xt3d}", [("whole", f"{base}.dis", fixed)], xt3d=xt3d
        )[0]
        for split_name, model_of in (("halves", halves), ("quadrants", quadrants)):
            check_split_dis(
                tmp_path, f"{split_name}{xt3d}", cut, base, model_of, fixed, whole, xt3d
            )


def check_split_dis(tmp_path, name, cut, base, model_of, fixed, whole, xt3d):
    """Split the cut grid into DIS submodels by model_of, numbered from 1 for
    each cell, run them, and check they give the whole model's heads."""
    columns = whole.shape[2]
    partition = tmp_path / f"{name}.txt"
    np.savetxt(partition, model_of, fmt="%d")
    split = str(tmp_path / name)
    run_program("dis", *cut, "-P", str(partition), "-o", split, base)
    count = int(model_of.max())
    models = []
    offsets = []
    for number in range(1, count + 1):
        cells = np.loadtxt(f"{split}.{number}.cells", skiprows=2, dtype=int)[:, 1] - 1
        r0, c0 = (cells // columns).min(), (cells % columns).min()
        offsets.append((r0, c0, cells))
        inside = set(cells)
        part_fixed = [
            [(layer, row - r0, column - c0), head]
            for (layer, row, column), head in fixed
            if row * columns + column in inside
        ]
        models.append((f"part{number}", f"{split}.{number}.dis", part_fixed))
    exchanges = []
    for first in range(count):
        for second in range(first + 1, count):
            path = f"{split}.{first + 1}-{second + 1}.gwfgwf"
            if os.path.exists(path):
                exchanges.append((first, second, path))
    assert exchanges
    heads = run_dis(tmp_path / name, models, exchanges, xt3d=xt3d)
    for (r0, c0, cells), part in zip(offsets, heads, strict=True):
        for cell in cells:
            row, column = divmod(cell, columns)
            for layer in range(2):
                if whole[layer, row, column] < 1e20:
                    # the XT3D runs in quadrants differ by about 1e-8, the
                    # solver's closure; a submodel offset by half a cell
                    # differs by about 0.03 with XT3D
                    assert part[layer, row - r0, column - c0] == pytest.approx(
                        whole[layer, row, column], abs=1e-7 if xt3d else 1e-8
                    )
    if xt3d:
        # the heads vary in y, across the rows of a column, as well as in x,
        # so the flow crosses the exchanges at an angle
        heads = np.where(whole < 1e20, whole, np.nan)
        assert np.nanmax(np.nanmax(heads, axis=1) - np.nanmin(heads, axis=1)) > 1e-3


def run_submodels(workspace, submodels, disu, xt3d=False, barrier=()):
    """The heads of the model of run_layers split into submodels joined by
    GWF-GWF exchanges, in DISV or DISU, as an array of layer by cell of each
    submodel (nan where there is no node); with xt3d, as run_layers, and the
    exchanges use XT3D too; each pair of cells in barrier, cells of the whole
    grid, both in one submodel, gets an HFB barrier there."""
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-12,
        inner_dvclose=1e-12,
        rcloserecord=[1e-10, "strict"],
        outer_maximum=50,
        inner_maximum=2000,
        linear_acceleration="bicgstab",
    )
    models = []
    for number, layers in enumerate(submodels.models):
        model = flopy.mf6.ModflowGwf(simulation, modelname=f"part{number}")
        if disu:
            flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
        else:
            flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
        npf(model, xt3d)
        local = {cell: k for k, cell in enumerate(submodels.cells[number])}
        pairs = [(local[a], local[b]) for a, b in barrier if a in local and b in local]
        assert all((a in local) == (b in local) for a, b in barrier)
        if pairs:
            add_barrier(model, layers, pairs, disu)
        flopy.mf6.ModflowGwfic(model, strt=0.5)
        x = layers.grid.centers[:, 0]
        bottom = len(layers.botm) - 1
        fixed = []
        for layer, cells, head in (
            (0, np.flatnonzero(x == 0.0), WEST_HEAD),
            (bottom, np.flatnonzero(x == LENGTH), EAST_HEAD),
        ):
            for cell in cells:
                cellid = (layers.nodes[layer, cell],) if disu else (layer, cell)
                fixed.append([cellid, head])
        if fixed:
            flopy.mf6.ModflowGwfchd(model, stress_period_data=fixed)
        flopy.mf6.ModflowGwfoc(
            model, head_filerecord=f"part{number}.hds", saverecord=[("HEAD", "ALL")]
        )
        models.append(model)
    discretization = "disu" if disu else "disv"
    for exchange in submodels.exchanges:
        flopy.mf6.ModflowGwfgwf(
            simulation,
            exgtype="GWF6-GWF6",
            pname=f"gwfgwf{exchange.first}{exchange.second}",
            filename=f"part{exchange.first}_{exchange.second}.gwfgwf",
            exgmnamea=f"part{exchange.first}",
            exgmnameb=f"part{exchange.second}",
            nexg=len(exchange.cl1),
            auxiliary=["ANGLDEGX"],
            xt3d=xt3d,
            exchangedata=exchange.exchangedata(discretization),
        )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    assert success
    result = []
    for model, layers in zip(models, submodels.models, strict=True):
        heads = model.output.head().get_data().ravel()
        if disu:
            part = np.full(layers.nodes.shape, np.nan)
            part[layers.disu.layers, layers.disu.cells] = heads
        else:
            part = np.where(
                layers.nodes >= 0, heads.reshape(layers.nodes.shape), np.nan
            )
        result.append(part)
    return result


def test_submodels_run(tmp_path):
    mesh = box_mesh_python()
    grid = mgu.voronoi_grid(mesh)
    top, botm, idomain = lowered_layers(mesh, grid)
    top = mgu.values_at_centers(grid, mesh, top)
    layers = mgu.grid_layers(grid, top, botm, idomain, minimum_thickness=0.1)
    x, y = grid.centers.T
    # west, east, and a northeast patch, so a pass-through band, inactive
    # cells, and a junction of three submodels lie on the splits
    models = np.where(x < 5.0, 0, np.where(y > 2.0, 2, 1))
    submodels = layers.split(models)
    assert len(submodels.models) == 3
    assert len(submodels.exchanges) == 3
    # with XT3D, MODFLOW 6's interface model does not give the whole model's
    # heads where cell thickness varies along an exchange (6.9.0.dev0), so the
    # XT3D runs have flat layers, with the inactive patch
    flat = mgu.grid_layers(grid, 10.0, [5.0, 3.0, 0.0], idomain)
    for disu in (False, True):
        for xt3d, case in ((False, layers), (True, flat)):
            name = f"{disu}{xt3d}"
            expected = run_layers(tmp_path / f"whole{name}", case, disu, xt3d=xt3d)
            parts = run_submodels(
                tmp_path / f"parts{name}", case.split(models), disu, xt3d
            )
            for part, cells in zip(parts, submodels.cells, strict=True):
                np.testing.assert_array_equal(
                    np.isnan(part), np.isnan(expected[:, cells])
                )
                np.testing.assert_allclose(part, expected[:, cells], atol=1e-8)


def run_split_triangles(workspace, submodels, disu, files=None):
    """Run the submodels of two layers of triangles, with ghost nodes in each
    and, explicit, on each exchange, between fixed heads at the ends, and
    check the linear head; files, if given, is the base of the command
    line's files for them, which replace FloPy's."""
    discretization = "disu" if disu else "disv"
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-10,
        inner_dvclose=1e-11,
        rcloserecord=[1e-9, "strict"],
        outer_maximum=100,
        inner_maximum=5000,
        # ghost nodes make the matrix nonsymmetric
        linear_acceleration="bicgstab",
    )
    models = []
    for number, part in enumerate(submodels.models):
        model = flopy.mf6.ModflowGwf(simulation, modelname=f"part{number}")
        if disu:
            flopy.mf6.ModflowGwfdisu(model, **part.disu_arguments())
        else:
            flopy.mf6.ModflowGwfdisv(model, **part.disv_arguments())
        flopy.mf6.ModflowGwfnpf(model, k=1.0, k33=0.1)
        flopy.mf6.ModflowGwfic(model, strt=0.5)
        fixed = [
            [(part.nodes[layer, cell],) if disu else (layer, cell), head]
            for cell in end_cells(part.grid)
            for layer in range(2)
            for head in [linear_head(part.grid.centers[cell, 0])]
        ]
        if fixed:
            flopy.mf6.ModflowGwfchd(model, stress_period_data=fixed)
        ghosts = part.ghost_nodes()
        flopy.mf6.ModflowGwfgnc(
            model,
            numgnc=len(ghosts.cells),
            numalphaj=2,
            gncdata=ghosts.gncdata(discretization),
        )
        flopy.mf6.ModflowGwfoc(
            model, head_filerecord=f"part{number}.hds", saverecord=[("HEAD", "ALL")]
        )
        models.append(model)
    for exchange in submodels.exchanges:
        name = f"part{exchange.first}_{exchange.second}"
        gwfgwf = flopy.mf6.ModflowGwfgwf(
            simulation,
            exgtype="GWF6-GWF6",
            pname=name,
            filename=f"{name}.gwfgwf",
            exgmnamea=f"part{exchange.first}",
            exgmnameb=f"part{exchange.second}",
            nexg=len(exchange.cl1),
            auxiliary=["ANGLDEGX"],
            exchangedata=exchange.exchangedata(discretization),
        )
        rows = exchange.gncdata(discretization)
        # MODFLOW 6 6.9.0.dev0 does not give exact heads with an
        # exchange's ghost nodes implicit, as it does explicit
        gwfgwf.gnc.initialize(
            filename=f"{name}.gnc",
            explicit=True,
            numgnc=len(rows),
            numalphaj=2,
            gncdata=rows,
        )
    simulation.write_simulation(silent=True)
    if files is not None:
        for number in range(len(submodels.models)):
            for extension in (discretization, "gnc"):
                shutil.copy(
                    f"{files}.{number + 1}.{extension}",
                    workspace / f"part{number}.{extension}",
                )
        for exchange in submodels.exchanges:
            pair = f"{exchange.first + 1}-{exchange.second + 1}"
            name = f"part{exchange.first}_{exchange.second}"
            shutil.copy(f"{files}.{pair}.gwfgwf", workspace / f"{name}.gwfgwf")
            # named in the exchange file
            shutil.copy(f"{files}.{pair}.gnc", workspace)
    success, _ = simulation.run_simulation(silent=True)
    assert success
    for model, part in zip(models, submodels.models, strict=True):
        heads = model.output.head().get_data().ravel()
        if disu:
            layer_heads = np.full(part.nodes.shape, np.nan)
            layer_heads[part.disu.layers, part.disu.cells] = heads
        else:
            layer_heads = heads.reshape(part.nodes.shape)
        expected = linear_head(part.grid.centers[:, 0])
        for layer in range(2):
            np.testing.assert_allclose(layer_heads[layer], expected, atol=1e-8)


def split_models(grid):
    """The submodel of each cell: west of x = 5, and east of it south and
    north of y = 2."""
    x, y = grid.centers.T
    return np.where(x < 5.0, 0, np.where(y > 2.0, 2, 1))


def test_basin_submodels_run(tmp_path):
    # the box meshed as three basins and joined, each basin a submodel
    spacing = 0.4
    basins = [
        [(0, 0), (5, 0), (5, 2), (5, 4), (0, 4)],
        [(5, 0), (10, 0), (10, 2), (5, 2)],
        [(5, 2), (10, 2), (10, 4), (5, 4)],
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
    layers = mgu.grid_layers(grid, 10.0, [5.0, 0.0])
    models = mgu.cell_polygons(grid, basins)
    submodels = layers.split(models)
    assert len(submodels.exchanges) == 3
    expected = run_layers(tmp_path / "whole", layers, False)
    parts = run_submodels(tmp_path / "parts", submodels, False)
    for part, cells in zip(parts, submodels.cells, strict=True):
        np.testing.assert_allclose(part, expected[:, cells], atol=1e-8)


@pytest.mark.skipif(not mgu.has_metis(), reason="built without METIS")
def test_balanced_submodels_run(tmp_path):
    mesh = box_mesh_python()
    grid = mgu.voronoi_grid(mesh)
    top, botm, idomain = lowered_layers(mesh, grid)
    top = mgu.values_at_centers(grid, mesh, top)
    layers = mgu.grid_layers(grid, top, botm, idomain, minimum_thickness=0.1)
    models = layers.balanced_submodels(4)
    assert sorted(set(models)) == [0, 1, 2, 3]
    submodels = layers.split(models)
    for disu in (False, True):
        name = "disu" if disu else "disv"
        expected = run_layers(tmp_path / f"whole{name}", layers, disu)
        parts = run_submodels(tmp_path / f"parts{name}", submodels, disu)
        for part, cells in zip(parts, submodels.cells, strict=True):
            np.testing.assert_array_equal(np.isnan(part), np.isnan(expected[:, cells]))
            np.testing.assert_allclose(part, expected[:, cells], atol=1e-8)


def test_balanced_barrier_run(tmp_path):
    mesh = box_mesh_python()
    grid = mgu.voronoi_grid(mesh)
    top, botm, idomain = lowered_layers(mesh, grid)
    top = mgu.values_at_centers(grid, mesh, top)
    layers = mgu.grid_layers(grid, top, botm, idomain, minimum_thickness=0.1)
    if not mgu.has_metis():
        pytest.skip("built without METIS")
    fault = mgu.barrier_pairs(grid, FAULT)
    assert len(fault.cells)
    models = layers.balanced_submodels(4, together=[fault])
    assert np.all(models[fault.cells[:, 0]] == models[fault.cells[:, 1]])
    submodels = layers.split(models)
    for disu in (False, True):
        name = "disu" if disu else "disv"
        expected = run_layers(
            tmp_path / f"whole{name}", layers, disu, barrier=fault.cells
        )
        unbarred = run_layers(tmp_path / f"open{name}", layers, disu)
        # the barrier changes the heads, so the split must carry it
        assert np.nanmax(np.abs(expected - unbarred)) > 1e-3
        parts = run_submodels(
            tmp_path / f"parts{name}", submodels, disu, barrier=fault.cells
        )
        for part, cells in zip(parts, submodels.cells, strict=True):
            np.testing.assert_allclose(part, expected[:, cells], atol=1e-8)


def test_submodel_ghost_nodes_run(tmp_path):
    mesh = mgu.improve(
        mgu.refine(box_mesh_python(), maximum_angle=100.0), maximum_angle=90.0
    )
    grid = mgu.triangle_grid(mesh, "centroid")
    layers = mgu.grid_layers(grid, 1.0, [0.5, 0.0])
    submodels = layers.split(split_models(grid))
    assert all(exchange.ghost_left_out == 0 for exchange in submodels.exchanges)
    for disu in (False, True):
        run_split_triangles(tmp_path / ("disu" if disu else "disv"), submodels, disu)


def test_submodel_files_run(tmp_path):
    base = box_mesh(tmp_path, 0.05)
    grid = mgu.triangle_grid(read_mesh(base), "centroid")
    layers = mgu.grid_layers(grid, 1.0, [0.5, 0.0])
    models = split_models(grid)
    submodels = layers.split(models)
    partition = tmp_path / "submodels.txt"
    np.savetxt(partition, models + 1, fmt="%d")
    options = ["-g", "centroid", "-n", "-t", "1", "-b", "0.5", "-b", "0"]
    for command in ("disv", "disu"):
        files = str(tmp_path / f"split_{command}")
        run_program(command, *options, "-P", str(partition), "-o", files, base)
        run_split_triangles(tmp_path / command, submodels, command == "disu", files)


DIP = np.radians(30.0)


def dipping_bottoms():
    """The model top and each layer's bottoms of the cross section of
    Provost et al. (2025): 11 columns, an aquifer of three layers dipping 30
    degrees, and three layers above and below."""
    aquifer_top = 6.0 + np.tan(DIP) * (np.arange(11) + 0.5)
    model_top = 9.0 + 10.0 * np.tan(DIP)
    bottoms = [model_top - (model_top - aquifer_top) * k / 3 for k in (1, 2, 3)]
    bottoms += [aquifer_top - k for k in (1, 2, 3)]
    bottoms += [(aquifer_top - 3.0) * (1 - k / 3) for k in (1, 2, 3)]
    return model_top, bottoms


def run_dipping(workspace, layers, conductivity, xt3d=False, angles=True, barrier=None):
    """The expected head of uniform flow along the dip, 100 m at the origin,
    fixed on the edges, and the heads of MODFLOW 6, with an HFB of the
    barrier's pairs if given, that passes almost no water."""
    disu = layers.disu
    x = layers.grid.centers[disu.cells, 0]
    z = 0.5 * (disu.top + disu.bot)
    expected = 100.0 - x * np.cos(DIP) - z * np.sin(DIP)
    edge = (disu.layers == 0) | (disu.layers == 8)
    edge |= (disu.cells == 0) | (disu.cells == 10)
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        linear_acceleration="bicgstab",
        inner_dvclose=1e-11,
        outer_dvclose=1e-11,
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="dip")
    flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    # XT3D takes the vertical offsets of the cell centers only with ANGLE2
    # and ANGLE3
    angle = 0.0 if angles else None
    flopy.mf6.ModflowGwfnpf(
        model,
        k=conductivity,
        save_flows=True,
        xt3doptions=xt3d,
        angle1=angle,
        angle2=angle,
        angle3=angle,
    )
    flopy.mf6.ModflowGwfic(model, strt=expected)
    flopy.mf6.ModflowGwfchd(
        model,
        stress_period_data=[[(int(n),), expected[n]] for n in np.flatnonzero(edge)],
    )
    if barrier is not None:
        # XT3D takes a hydraulic characteristic of 0 as a factor of 0 on the
        # correction, which leaves the connection open
        records = barrier.hfbdata(1e-12, "disu")
        flopy.mf6.ModflowGwfhfb(model, maxhfb=len(records), stress_period_data=records)
    flopy.mf6.ModflowGwfoc(
        model,
        head_filerecord="dip.hds",
        budget_filerecord="dip.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    assert success
    return expected, edge, model.output.head().get_data().ravel()


def flows_across(workspace, layers, column):
    """The flows of MODFLOW 6 from the nodes of a column to those of the
    next, from the budget file in workspace."""
    disu = layers.disu
    flowja = (
        flopy.utils.CellBudgetFile(workspace / "dip.cbc")
        .get_data(text="FLOW-JA-FACE")[0]
        .ravel()
    )
    offsets = np.concatenate([[0], np.cumsum(disu.iac)])
    return [
        flowja[c]
        for n in np.flatnonzero(disu.cells == column)
        for c in range(offsets[n] + 1, offsets[n + 1])
        if disu.cells[disu.ja[c]] == column + 1
    ]


def test_full_connectivity_runs(tmp_path):
    model_top, bottoms = dipping_bottoms()
    grid = mgu.structured_grid([1.0] * 11, [1.0], 0.0, 0.0)
    errors = {}
    for connectivity in ("layered", "full"):
        layers = mgu.grid_layers(grid, model_top, bottoms, connectivity=connectivity)
        expected, _, head = run_dipping(tmp_path / connectivity, layers, 1.0, True)
        errors[connectivity] = np.abs(head - expected).max()
    # uniform conductivity, so the head of uniform flow along the dip is
    # linear everywhere
    assert errors["full"] < 1e-6
    assert errors["layered"] > 0.1
    full = mgu.grid_layers(grid, model_top, bottoms, connectivity="full")
    _, _, standard = run_dipping(tmp_path / "standard", full, 1.0)
    _, _, unangled = run_dipping(tmp_path / "unangled", full, 1.0, True, False)
    np.testing.assert_allclose(unangled, standard, atol=1e-8)


def test_full_connectivity_barrier_runs(tmp_path):
    model_top, bottoms = dipping_bottoms()
    grid = mgu.structured_grid([1.0] * 11, [1.0], 0.0, 0.0)
    full = mgu.grid_layers(grid, model_top, bottoms, connectivity="full")
    fault = [(5.0, -1.0), (5.0, 2.0)]
    run_dipping(tmp_path / "open", full, 1.0, True)
    assert np.abs(flows_across(tmp_path / "open", full, 4)).max() > 0.01
    # the barrier pairs of full connectivity close every connection across
    # the face; those of layered connectivity leave the staggered ones open
    run_dipping(tmp_path / "full", full, 1.0, True, barrier=full.barrier_pairs(fault))
    assert np.abs(flows_across(tmp_path / "full", full, 4)).max() < 1e-9
    layered = mgu.grid_layers(grid, model_top, bottoms).barrier_pairs(fault)
    run_dipping(tmp_path / "layered", full, 1.0, True, barrier=layered)
    assert np.abs(flows_across(tmp_path / "layered", full, 4)).max() > 0.01


def test_full_connectivity_split_runs(tmp_path):
    model_top, bottoms = dipping_bottoms()
    grid = mgu.structured_grid([1.0] * 11, [1.0], 0.0, 0.0)
    full = mgu.grid_layers(grid, model_top, bottoms, connectivity="full")
    submodels = full.split([0] * 5 + [1] * 6)
    exchange = submodels.exchanges[0]
    assert set(exchange.ihc) == {2}
    assert (exchange.layers != exchange.layers2).any()
    simulation = flopy.mf6.MFSimulation(sim_ws=tmp_path, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        linear_acceleration="bicgstab",
        inner_dvclose=1e-11,
        outer_dvclose=1e-11,
    )
    expected = []
    for number, layers in enumerate(submodels.models):
        model = flopy.mf6.ModflowGwf(simulation, modelname=f"part{number}")
        flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
        flopy.mf6.ModflowGwfnpf(
            model, k=1.0, xt3doptions=True, angle1=0.0, angle2=0.0, angle3=0.0
        )
        disu = layers.disu
        x = layers.grid.centers[disu.cells, 0]
        z = 0.5 * (disu.top + disu.bot)
        head = 100.0 - x * np.cos(DIP) - z * np.sin(DIP)
        whole = submodels.cells[number][disu.cells]
        edge = (disu.layers == 0) | (disu.layers == 8) | (whole == 0) | (whole == 10)
        flopy.mf6.ModflowGwfic(model, strt=head)
        flopy.mf6.ModflowGwfchd(
            model,
            stress_period_data=[[(int(n),), head[n]] for n in np.flatnonzero(edge)],
        )
        flopy.mf6.ModflowGwfoc(
            model, head_filerecord=f"part{number}.hds", saverecord=[("HEAD", "ALL")]
        )
        expected.append(head)
    flopy.mf6.ModflowGwfgwf(
        simulation,
        exgtype="GWF6-GWF6",
        exgmnamea="part0",
        exgmnameb="part1",
        nexg=len(exchange.cl1),
        auxiliary=["ANGLDEGX"],
        xt3d=True,
        exchangedata=exchange.exchangedata("disu"),
    )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    assert success
    # uniform conductivity, so the head of uniform flow along the dip is
    # linear everywhere, as in the undivided model
    for number, head in enumerate(expected):
        simulated = simulation.get_model(f"part{number}").output.head().get_data()
        np.testing.assert_allclose(simulated.ravel(), head, atol=1e-6)


def test_full_connectivity_usg_runs(tmp_path):
    if shutil.which("mfusg") is None:
        pytest.skip("mfusg is not installed")
    model_top, bottoms = dipping_bottoms()
    grid = mgu.structured_grid([1.0] * 11, [1.0], 0.0, 0.0)
    layers = mgu.grid_layers(grid, model_top, bottoms, connectivity="full")
    d = layers.disu
    conductivity = np.where((d.layers >= 3) & (d.layers <= 5), 1.0, 0.01)
    expected, edge, heads = run_dipping(tmp_path / "mf6", layers, conductivity)
    np.savetxt(tmp_path / "top.txt", np.full(11, model_top))
    options = ["--delr", "11x1", "--delc", "1x1", "-t", str(tmp_path / "top.txt")]
    for k, bottom in enumerate(bottoms):
        np.savetxt(tmp_path / f"bottom{k}.txt", bottom)
        options += ["-b", str(tmp_path / f"bottom{k}.txt")]
    base = str(tmp_path / "dip")
    run_program("disu", *options, "-f", "usg", "--connectivity", "full", base)
    in_layer = [d.layers == layer for layer in range(9)]
    differences = {}
    for laytyp in (0, 4):
        workspace = tmp_path / f"mfusg{laytyp}"
        model = flopy.mfusg.MfUsg(
            modelname="dip", model_ws=workspace, exe_name="mfusg", structured=False
        )
        # replaced by the disu command's file; FloPy needs it for the other
        # packages
        flopy.mfusg.MfUsgDisU(
            model,
            nodes=len(d.cells),
            nlay=9,
            njag=len(d.ja),
            nodelay=[int(nodes.sum()) for nodes in in_layer],
            top=[d.top[nodes] for nodes in in_layer],
            bot=[d.bot[nodes] for nodes in in_layer],
            area=[d.area[nodes] for nodes in in_layer],
            iac=d.iac,
            ja=d.ja,
            cl12=d.cl12,
            fahl=d.hwva,
        )
        ibound = np.where(edge, -1, 1)
        flopy.mfusg.MfUsgBas(
            model,
            ibound=[ibound[nodes] for nodes in in_layer],
            strt=[expected[nodes] for nodes in in_layer],
            structured=False,
        )
        flopy.mfusg.MfUsgLpf(
            model,
            laytyp=laytyp,
            hk=[conductivity[nodes] for nodes in in_layer],
            vka=[conductivity[nodes] for nodes in in_layer],
        )
        flopy.mfusg.MfUsgSms(
            model,
            hclose=1e-10,
            hiclose=1e-11,
            mxiter=50,
            iter1=2000,
            linmeth=2,
            rclosepcgu=1e-11,
        )
        flopy.modflow.ModflowOc(model, stress_period_data={(0, 0): ["save head"]})
        model.write_input()
        shutil.copy(f"{base}.disu", workspace / "dip.disu")
        success, _ = model.run_model(silent=True)
        assert success
        usg = np.concatenate(flopy.utils.HeadUFile(workspace / "dip.hds").get_data())
        differences[laytyp] = np.abs(usg - heads).max()
    # MODFLOW-USG takes the overlap only in layers of LAYTYP 4
    assert differences[4] < 1e-4
    assert differences[0] > 0.05
