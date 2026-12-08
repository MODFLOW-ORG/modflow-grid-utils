"""
Run triangle-utils' grids in MODFLOW 6, MODFLOW-USG, and MODFLOW-USG-Transport.

Each case fixes the heads of the cells on the domain's boundaries at a head
that varies linearly in x and y, and in z across split layers, which a grid
whose flow is calculated correctly gives exactly in every other cell. Run
as a script (pixi run check-models), it prints the head error and run time
of every case.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import triangle_utils as tu

# the exact head, H0 + GX x + GY y, in a confined layer 1 thick with a
# hydraulic conductivity of 1, so the specific discharge is (-GX, -GY)
H0, GX, GY = 10.0, -0.1, -0.05
# the largest head error of a case that represents the flow correctly; the
# MODFLOW-USG programs save heads in single precision, 6e-8 relative
TOLERANCE = {"mf6": 1e-6, "mfusg": 1e-5, "mfusgt": 1e-5}
# how many times the tolerance a case that misses the head must miss it by
MISS = 100
# the segment markers of the outer boundary, a hole's boundary, and the
# interior boundaries
OUTER, HOLE, INTERIOR = 1, 2, 3
# the side of the square domains and of the lattice's triangle
SIDE = 10.0
# the triangles along each side of the lattice, and the largest move of
# its interior vertices as a fraction of their spacing
LATTICE_DIVISIONS = 12
LATTICE_JITTER = 0.1


def exact_head(points):
    return H0 + GX * points[:, 0] + GY * points[:, 1]


def square_geometry(name):
    """A square, with a square hole ("hole") or with a polygon and a line
    inside it ("interior")."""
    geometry = tu.Geometry()
    geometry.add_polygon([(0, 0), (SIDE, 0), (SIDE, SIDE), (0, SIDE)], marker=OUTER)
    if name == "hole":
        geometry.add_hole_polygon([(4, 4), (6, 4), (6, 6), (4, 6)], marker=HOLE)
    elif name == "interior":
        geometry.add_polygon([(3, 3), (7, 3), (7, 7), (3, 7)], marker=INTERIOR)
        geometry.add_line([(1, 8), (9, 9)], marker=INTERIOR)
    return geometry


def lattice_geometry(name):
    """An equilateral triangle on a lattice with its interior vertices moved
    slightly, so every angle is acute, with a hole or a line on the lattice."""
    n = LATTICE_DIVISIONS
    spacing = SIDE / n
    height = np.sqrt(3.0) / 2.0

    def point(i, j):
        # the lattice point i along the base and j up the rows
        return np.array([spacing * (i + 0.5 * j), spacing * height * j])

    # the hole, a lattice triangle of side 3, and the line, the row j = 8
    hole = [(4, 2), (7, 2), (4, 5)]
    in_hole = {(i, j) for i in range(4, 8) for j in range(2, 6) if i + j <= 9}
    on_hole = {(i, j) for (i, j) in in_hole if i == 4 or j == 2 or i + j == 9}
    on_line = {(i, 8) for i in range(n - 8 + 1)}
    rng = np.random.default_rng(18)
    boundary = [point(i, 0) for i in range(n)]
    boundary += [point(n - j, j) for j in range(n)]
    boundary += [point(0, n - j) for j in range(n)]
    geometry = tu.Geometry()
    geometry.add_polygon(boundary, marker=OUTER)
    interior = []
    for j in range(1, n):
        for i in range(1, n - j):
            if name == "hole" and (i, j) in in_hole - on_hole:
                continue
            fixed = (name == "hole" and (i, j) in on_hole) or (
                name == "interior" and (i, j) in on_line
            )
            moved = point(i, j)
            if not fixed:
                moved = moved + LATTICE_JITTER * spacing * rng.uniform(-1, 1, 2)
            interior.append(moved)
    geometry.add_points(np.array(interior))
    if name == "hole":
        geometry.add_hole_polygon([point(i, j) for i, j in hole], marker=HOLE)
    elif name == "interior":
        geometry.add_line([point(0, 8), point(n - 8, 8)], marker=INTERIOR)
    return geometry


def build_grid(kind, geometry_name):
    """The mesh and grid of a kind, "voronoi", "centroid", or "circumcenter"."""
    if kind == "circumcenter":
        mesh = tu.generate(lattice_geometry(geometry_name))
        if mesh.largest_angles().max() >= 90.0:
            raise ValueError("the lattice has a triangle that is not acute")
        return mesh, tu.triangle_grid(mesh, "circumcenter")
    mesh = tu.generate(
        square_geometry(geometry_name),
        maximum_area=0.5,
        minimum_angle=28,
        conforming_delaunay=True,
    )
    if kind == "voronoi":
        return mesh, tu.voronoi(mesh)
    mesh = tu.refine(mesh, minimum_angle=28, maximum_angle=100)
    mesh = tu.improve(mesh, maximum_angle=90)
    return mesh, tu.triangle_grid(mesh, "centroid")


def boundary_cells(grid, mesh):
    """The cells on the outer boundary and a hole's boundary, if any."""
    markers = [OUTER] + [HOLE] * bool((mesh.segment_markers == HOLE).any())
    return np.unique(
        np.concatenate(
            [tu.cells_on_segments(grid, mesh, marker).cells for marker in markers]
        )
    )


@dataclass
class Result:
    # the largest head error in the cells whose heads are not fixed
    head_error: float
    # the largest error in the specific discharge of those cells, or nan
    # where the program does not report it
    discharge_error: float
    # the time the program took, in seconds
    seconds: float
    cell_count: int = 0


def run_mf6(workspace, layers, fixed, discretization, correction):
    """Run MODFLOW 6 on one layer with the cells in fixed at the exact head,
    and correction "none", "gnc", or "xt3d"."""
    import flopy

    centers = layers.grid.centers
    disu = discretization == "disu"
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-10,
        inner_dvclose=1e-11,
        rcloserecord=[1e-10, "strict"],
        inner_maximum=1000,
        # ghost nodes and XT3D make the matrix nonsymmetric; every case uses
        # the same solver, so only the correction differs between them
        linear_acceleration="bicgstab",
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="check", save_flows=True)
    if disu:
        flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    else:
        flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
    flopy.mf6.ModflowGwfnpf(
        model,
        k=1.0,
        save_specific_discharge=True,
        xt3doptions=correction == "xt3d",
    )
    flopy.mf6.ModflowGwfic(model, strt=H0)
    heads = exact_head(centers[fixed])
    flopy.mf6.ModflowGwfchd(
        model,
        stress_period_data=[
            [(cell,) if disu else (0, cell), head]
            for cell, head in zip(fixed, heads, strict=True)
        ],
    )
    if correction == "gnc":
        gncdata = layers.ghost_nodes().gncdata(discretization)
        flopy.mf6.ModflowGwfgnc(
            model, numgnc=len(gncdata), numalphaj=2, gncdata=gncdata
        )
    flopy.mf6.ModflowGwfoc(
        model,
        head_filerecord="check.hds",
        budget_filerecord="check.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    simulation.write_simulation(silent=True)
    start = time.perf_counter()
    success, _ = simulation.run_simulation(silent=True)
    seconds = time.perf_counter() - start
    if not success:
        raise RuntimeError(f"mf6 did not terminate normally in {workspace}")
    head = model.output.head().get_data().ravel()
    discharge = model.output.budget().get_data(text="DATA-SPDIS")[0]
    q = np.column_stack([discharge["qx"], discharge["qy"]])
    free = np.setdiff1d(np.arange(len(centers)), fixed)
    return Result(
        np.abs(head[free] - exact_head(centers[free])).max(),
        np.abs(q[free] - [-GX, -GY]).max(),
        seconds,
    )


def write_mesh(base, mesh):
    """Write a mesh to Triangle's .node and .ele files, numbered from 1."""
    with open(f"{base}.node", "w") as file:
        file.write(f"{len(mesh.vertices)} 2 0 0\n")
        for number, (x, y) in enumerate(mesh.vertices, 1):
            file.write(f"{number} {float(x)!r} {float(y)!r}\n")
    with open(f"{base}.ele", "w") as file:
        file.write(f"{len(mesh.triangles)} 3 0\n")
        for number, corners in enumerate(mesh.triangles + 1, 1):
            file.write(f"{number} {corners[0]} {corners[1]} {corners[2]}\n")


def run_usg(workspace, mesh, layers, fixed, kind, correction, program_name):
    """Run MODFLOW-USG or MODFLOW-USG-Transport on the DISU file, and with
    correction "gnc" the GNC file, that the disu command writes for the mesh."""
    import flopy

    workspace.mkdir(parents=True, exist_ok=True)
    base = str(workspace / "mesh")
    write_mesh(base, mesh)
    options = ["-g", kind, "-t", "1", "-b", "0", "-f", "usg", "-o", base]
    if correction == "gnc":
        options.append("-n")
    subprocess.run(
        [
            os.environ.get("TRIANGLE_UTILS_PROGRAM", "triangle-utils"),
            "disu",
            *options,
            base,
        ],
        check=True,
        capture_output=True,
    )
    d = layers.disu
    cell_count = len(d.cells)
    model = flopy.mfusg.MfUsg(
        modelname="check", model_ws=workspace, exe_name=program_name, structured=False
    )
    # replaced by the files; FloPy needs them for the other packages
    flopy.mfusg.MfUsgDisU(
        model,
        nodes=cell_count,
        nlay=1,
        njag=len(d.ja),
        nodelay=[cell_count],
        top=[d.top],
        bot=[d.bot],
        area=[d.area],
        iac=d.iac,
        ja=d.ja,
        cl12=d.cl12,
        fahl=d.hwva,
    )
    if correction == "gnc":
        flopy.mfusg.MfUsgGnc(
            model, numgnc=1, numalphaj=2, gncdata=[(0, 1, 0, 1, 0.0, 0.0)]
        )
    centers = layers.grid.centers
    ibound = np.ones(cell_count, dtype=int)
    ibound[fixed] = -1
    strt = np.full(cell_count, H0)
    strt[fixed] = exact_head(centers[fixed])
    flopy.mfusg.MfUsgBas(model, ibound=[ibound], strt=[strt], structured=False)
    flopy.mfusg.MfUsgLpf(model, hk=1.0)
    flopy.mfusg.MfUsgSms(
        model,
        hclose=1e-10,
        hiclose=1e-11,
        mxiter=100,
        iter1=2000,
        linmeth=2,
        rclosepcgu=1e-10,
    )
    flopy.modflow.ModflowOc(model, stress_period_data={(0, 0): ["save head"]})
    model.write_input()
    shutil.copy(f"{base}.disu", workspace / "check.disu")
    if correction == "gnc":
        shutil.copy(f"{base}.gnc", workspace / "check.gnc")
    start = time.perf_counter()
    success, _ = model.run_model(silent=True)
    seconds = time.perf_counter() - start
    if not success:
        raise RuntimeError(f"{program_name} did not terminate normally in {workspace}")
    head = np.concatenate(flopy.utils.HeadUFile(workspace / "check.hds").get_data())
    free = np.setdiff1d(np.arange(cell_count), fixed)
    return Result(np.abs(head[free] - exact_head(centers[free])).max(), np.nan, seconds)


# the grids, and the corrections each is run with: a triangle grid on
# centroids needs ghost nodes or XT3D, and misses the head without them
GRIDS = {
    "voronoi": ("none",),
    "circumcenter": ("none",),
    "centroid": ("none", "gnc", "xt3d"),
}
GEOMETRIES = ("plain", "hole", "interior")
# the program and discretization of each run
PROGRAMS = (
    ("mf6", "disv"),
    ("mf6", "disu"),
    ("mfusg", "disu"),
    ("mfusgt", "disu"),
)


@dataclass(frozen=True)
class Case:
    kind: str
    geometry: str
    correction: str
    program: str
    discretization: str

    @property
    def name(self):
        return "-".join(
            [
                self.kind,
                self.geometry,
                self.correction,
                self.program,
                self.discretization,
            ]
        )

    @property
    def expected(self):
        """Whether the case gives the "exact" head, "misses" it, or is
        "approximate", as XT3D is next to the fixed heads."""
        if self.kind in (
            "centroid",
            "split",
            "voronoi-layers",
            "quadtree-layers",
            "merged",
        ) and (self.correction == "none"):
            return "misses"
        if self.correction == "xt3d":
            return "approximate"
        return "exact"


def cases():
    """Every case; XT3D is MODFLOW 6's, layers with their own grids are DISU
    only, and a layer pinched out everywhere runs in MODFLOW 6 only."""
    return (
        [
            Case(kind, geometry, correction, program, discretization)
            for kind, corrections in GRIDS.items()
            for geometry in GEOMETRIES
            for correction in corrections
            for program, discretization in PROGRAMS
            if not (correction == "xt3d" and program != "mf6")
        ]
        + [
            # rectangles merged with finer triangles, in MODFLOW 6 from the
            # Python module's arrays
            Case("merged", "plain", correction, "mf6", discretization)
            for correction in ("none", "gnc", "xt3d")
            for discretization in ("disv", "disu")
        ]
        + [
            Case(kind, geometry, correction, program, "disu")
            for kind in ("split", "voronoi-layers")
            for geometry in ("plain", "pinched")
            for correction in ("none", "gnc")
            for program, discretization in PROGRAMS
            # MODFLOW-USG needs an active cell in every layer, which a layer
            # pinched out everywhere has not
            if discretization == "disu"
            and not (geometry == "pinched" and program != "mf6")
        ]
        + [
            # quadtrees refined toward the middle in the lower layers, in
            # MODFLOW 6 from the Python module's arrays
            Case("quadtree-layers", geometry, correction, "mf6", "disu")
            for geometry in ("plain", "pinched")
            for correction in ("none", "gnc")
        ]
    )


# the bottoms of the split layers' four layers, the top of the first, and
# the vertical part of the exact head, GZ z
SPLIT_TOP = 4.0
SPLIT_BOTTOMS = (3.0, 2.0, 1.0, 0.0)
GZ = 0.02


# the thinnest active cell of a layered case, in meters, below which the
# second layer, pinched out to no thickness, passes flow through
PINCHED_THICKNESS = 0.1


def case_bottoms(grids, pinched):
    """The bottoms of each layer's cells, the second layer pinched out where
    pinched(centers) is true, at the bottom of the layer above."""
    bottoms = [
        np.full(len(grid.cells), bottom) for grid, bottom in zip(grids, SPLIT_BOTTOMS)
    ]
    if pinched is not None:
        bottoms[1][pinched(grids[1].centers)] = SPLIT_BOTTOMS[0]
    return bottoms


def split_case_layers(pinched=False):
    """The mesh, grid, levels, and split layers of a square refined toward
    its middle in the second and third of four layers, the second pinched
    out everywhere if pinched, which keeps the layers below flat, so the
    head linear in z is exact."""
    mesh, grid = build_grid("centroid", "")
    distance = np.hypot(*(grid.centers - 0.5 * SIDE).T)
    levels = np.zeros((len(SPLIT_BOTTOMS), len(grid.cells)), dtype=int)
    levels[1][distance < 3.0] = 1
    levels[2][distance < 4.5] = 1
    levels[2][distance < 3.0] = 2
    grids = [tu.split_grid(grid, layer_levels) for layer_levels in levels]
    bottoms = case_bottoms(
        grids, (lambda c: np.ones(len(c), bool)) if pinched else None
    )
    layers = tu.split_layers(
        grid, levels, SPLIT_TOP, bottoms, minimum_thickness=PINCHED_THICKNESS
    )
    return mesh, grid, levels, layers


def voronoi_case_layers(pinched=False):
    """The meshes of four Voronoi layers of the square, the middle two
    refined in a square around its middle, and the layers, the second
    pinched out everywhere if pinched."""

    def layer_mesh(refined):
        geometry = square_geometry("")
        if refined:
            geometry.add_polygon([(3, 3), (7, 3), (7, 7), (3, 7)], marker=INTERIOR)
            geometry.add_region(5, 5, area_limit=0.1)
        return tu.generate(
            geometry, maximum_area=1.0, minimum_angle=28, conforming_delaunay=True
        )

    coarse, fine = layer_mesh(False), layer_mesh(True)
    meshes = [coarse, fine, fine, coarse]
    grids = [tu.voronoi(mesh) for mesh in meshes]
    bottoms = case_bottoms(
        grids, (lambda c: np.ones(len(c), bool)) if pinched else None
    )
    layers = tu.voronoi_layers(
        grids, SPLIT_TOP, bottoms, minimum_thickness=PINCHED_THICKNESS
    )
    return meshes, layers


def quadtree_case_layers(pinched=False):
    """Four layers of the square's unit squares as quadtrees, split around
    its middle once in the second layer and twice in the third, the
    second pinched out everywhere if pinched."""
    columns = round(SIDE)
    middle = [("point", [(0.5 * SIDE, 0.5 * SIDE)], 1)]
    grids = tu.quadtree_layer_grids(
        [SIDE / columns] * columns,
        [SIDE / columns] * columns,
        layer_features=[
            [],
            middle,
            [("polygon", [(3, 3), (7, 3), (7, 7), (3, 7)], 2)],
            [],
        ],
    )
    bottoms = case_bottoms(
        grids, (lambda c: np.ones(len(c), bool)) if pinched else None
    )
    layers = tu.stacked_layers(
        grids, SPLIT_TOP, bottoms, minimum_thickness=PINCHED_THICKNESS
    )
    return layers


def split_fixed(layers):
    """The DISU nodes of the first and last layers and of the cells on the
    square's sides, and the exact head of every node."""
    d = layers.disu
    centers = np.array(
        [layers.grids[layer].centers[cell] for layer, cell in zip(d.layers, d.cells)]
    )
    exact = exact_head(centers) + GZ * 0.5 * (d.top + d.bot)
    fixed = set(np.flatnonzero((d.layers == 0) | (d.layers == len(layers.grids) - 1)))
    for node, (layer, cell) in enumerate(zip(d.layers, d.cells)):
        corners = layers.grids[layer].vertices[layers.grids[layer].cells[cell]]
        if any(
            np.count_nonzero(corners[:, i] == side) >= 2
            for i in (0, 1)
            for side in (0, SIDE)
        ):
            fixed.add(node)
    return np.array(sorted(fixed)), exact


def run_split(case, workspace):
    """Run the split layers in MODFLOW 6 from the Python module's arrays, or
    in MODFLOW-USG or MODFLOW-USG-Transport from the disu command's files."""
    import flopy

    pinched = case.geometry == "pinched"
    if case.kind == "split":
        mesh, _grid, levels, layers = split_case_layers(pinched)
    elif case.kind == "quadtree-layers":
        layers = quadtree_case_layers(pinched)
    else:
        meshes, layers = voronoi_case_layers(pinched)
    fixed, exact = split_fixed(layers)
    d = layers.disu
    node_count = len(d.cells)
    free = np.setdiff1d(np.arange(node_count), fixed)
    if case.program == "mf6":
        simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
        flopy.mf6.ModflowTdis(simulation)
        flopy.mf6.ModflowIms(
            simulation,
            outer_dvclose=1e-10,
            inner_dvclose=1e-11,
            rcloserecord=[1e-10, "strict"],
            inner_maximum=1000,
            linear_acceleration="bicgstab",
        )
        model = flopy.mf6.ModflowGwf(simulation, modelname="check")
        flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
        flopy.mf6.ModflowGwfnpf(model, k=1.0)
        flopy.mf6.ModflowGwfic(model, strt=H0)
        flopy.mf6.ModflowGwfchd(
            model, stress_period_data=[[(node,), exact[node]] for node in fixed]
        )
        if case.correction == "gnc":
            gncdata = layers.ghost_nodes().gncdata("disu")
            flopy.mf6.ModflowGwfgnc(
                model, numgnc=len(gncdata), numalphaj=2, gncdata=gncdata
            )
        flopy.mf6.ModflowGwfoc(
            model, head_filerecord="check.hds", saverecord=[("HEAD", "ALL")]
        )
        simulation.write_simulation(silent=True)
        start = time.perf_counter()
        success, _ = simulation.run_simulation(silent=True)
        seconds = time.perf_counter() - start
        if not success:
            raise RuntimeError(f"mf6 did not terminate normally in {workspace}")
        head = model.output.head().get_data().ravel()
    else:
        workspace.mkdir(parents=True, exist_ok=True)
        base = str(workspace / "mesh")
        kind = "centroid" if case.kind == "split" else "voronoi"
        options = ["-g", kind, "-t", str(SPLIT_TOP), "-f", "usg", "-o", base]
        if case.kind == "split":
            write_mesh(base, mesh)
        else:
            write_mesh(base, meshes[0])
        options += ["-m", str(PINCHED_THICKNESS)]
        for layer, bottom in enumerate(layers.botm):
            np.savetxt(workspace / f"bottom{layer}.txt", bottom)
            options += ["-b", str(workspace / f"bottom{layer}.txt")]
            if case.kind == "split":
                np.savetxt(workspace / f"levels{layer}.txt", levels[layer], fmt="%d")
                options += ["-s", str(workspace / f"levels{layer}.txt")]
            else:
                write_mesh(str(workspace / f"layer{layer}"), meshes[layer])
                options += ["-L", str(workspace / f"layer{layer}")]
        if case.correction == "gnc":
            options.append("-n")
        subprocess.run(
            [
                os.environ.get("TRIANGLE_UTILS_PROGRAM", "triangle-utils"),
                "disu",
                *options,
                base,
            ],
            check=True,
            capture_output=True,
        )
        layer_count = len(SPLIT_BOTTOMS)
        in_layer = [d.layers == layer for layer in range(layer_count)]
        model = flopy.mfusg.MfUsg(
            modelname="check",
            model_ws=workspace,
            exe_name=case.program,
            structured=False,
        )
        # replaced by the files; FloPy needs them for the other packages
        flopy.mfusg.MfUsgDisU(
            model,
            nodes=node_count,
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
        if case.correction == "gnc":
            flopy.mfusg.MfUsgGnc(
                model, numgnc=1, numalphaj=2, gncdata=[(0, 1, 0, 1, 0.0, 0.0)]
            )
        ibound = np.ones(node_count, dtype=int)
        ibound[fixed] = -1
        strt = np.where(ibound < 0, exact, H0)
        flopy.mfusg.MfUsgBas(
            model,
            ibound=[ibound[nodes] for nodes in in_layer],
            strt=[strt[nodes] for nodes in in_layer],
            structured=False,
        )
        flopy.mfusg.MfUsgLpf(model, hk=1.0, vka=1.0)
        flopy.mfusg.MfUsgSms(
            model,
            hclose=1e-10,
            hiclose=1e-11,
            mxiter=100,
            iter1=2000,
            linmeth=2,
            rclosepcgu=1e-10,
        )
        flopy.modflow.ModflowOc(model, stress_period_data={(0, 0): ["save head"]})
        model.write_input()
        shutil.copy(f"{base}.disu", workspace / "check.disu")
        if case.correction == "gnc":
            shutil.copy(f"{base}.gnc", workspace / "check.gnc")
        start = time.perf_counter()
        success, _ = model.run_model(silent=True)
        seconds = time.perf_counter() - start
        if not success:
            raise RuntimeError(
                f"{case.program} did not terminate normally in {workspace}"
            )
        head = np.concatenate(flopy.utils.HeadUFile(workspace / "check.hds").get_data())
    return Result(np.abs(head[free] - exact[free]).max(), np.nan, seconds, node_count)


def merged_case_grid():
    """The square as rectangles of side 1, with the triangles of a finer mesh
    centered on their centroids in a hole in its middle, merged."""
    columns = round(SIDE)
    structured = tu.structured_grid([1.0] * columns, [1.0] * columns)
    inside = np.all((structured.centers > 3.0) & (structured.centers < 7.0), axis=1)
    geometry = tu.Geometry()
    geometry.add_polygon([(3, 3), (7, 3), (7, 7), (3, 7)], spacing=0.5, marker=OUTER)
    patch = tu.generate(geometry, maximum_area=0.1, minimum_angle=28)
    return tu.merge_grids(
        [structured.select(~inside), tu.triangle_grid(patch, "centroid")]
    )


def side_cells(grid):
    """The cells with a side on the square's sides."""
    return np.array(
        [
            cell
            for cell, corners in enumerate(grid.cells)
            if any(
                np.count_nonzero(grid.vertices[corners][:, i] == side) >= 2
                for i in (0, 1)
                for side in (0.0, SIDE)
            )
        ]
    )


def run_case(case, workspace):
    """The result of a case, run in workspace."""
    if case.kind in ("split", "voronoi-layers", "quadtree-layers"):
        return run_split(case, workspace)
    if case.kind == "merged":
        grid = merged_case_grid()
        layers = tu.layer_grid(grid, 1.0, [0.0])
        result = run_mf6(
            workspace, layers, side_cells(grid), case.discretization, case.correction
        )
        result.cell_count = len(grid.cells)
        return result
    geometry = "" if case.geometry == "plain" else case.geometry
    mesh, grid = build_grid(case.kind, geometry)
    layers = tu.layer_grid(grid, 1.0, [0.0])
    fixed = boundary_cells(grid, mesh)
    if case.program == "mf6":
        result = run_mf6(workspace, layers, fixed, case.discretization, case.correction)
    else:
        result = run_usg(
            workspace, mesh, layers, fixed, case.kind, case.correction, case.program
        )
    result.cell_count = len(grid.cells)
    return result


def failure(case, result, uncorrected=None):
    """Why a case's result is wrong, or None; an XT3D case is compared with
    the head error without correction, if given."""
    tolerance = TOLERANCE[case.program]
    if case.expected == "exact":
        if result.head_error >= tolerance:
            return "the head is not exact"
        reported = not np.isnan(result.discharge_error)
        if reported and not result.discharge_error < 10 * tolerance:
            return "the specific discharge is not exact"
    elif case.expected == "misses":
        if not result.head_error > MISS * tolerance:
            return "the head does not miss"
    elif uncorrected is not None and not result.head_error < 0.5 * uncorrected:
        return "XT3D is not closer to the head than no correction"
    return None


def main():
    print(
        f"{'case':<40} {'cells':>6} {'head error':>11} {'discharge':>10} {'seconds':>8}"
    )
    failed = ran = 0
    # the head error of each triangle grid on centroids without correction
    uncorrected = {}
    with tempfile.TemporaryDirectory() as directory:
        for case in cases():
            if shutil.which(case.program) is None:
                print(f"{case.name:<40} skipped, {case.program} is not installed")
                continue
            result = run_case(case, Path(directory) / case.name)
            ran += 1
            key = (case.kind, case.geometry, case.program, case.discretization)
            if case.correction == "none":
                uncorrected[key] = result.head_error
            reason = failure(case, result, uncorrected.get(key))
            failed += reason is not None
            print(
                f"{case.name:<40} {result.cell_count:>6} {result.head_error:>11.2e} "
                f"{result.discharge_error:>10.2e} {result.seconds:>8.3f}"
                + ("" if reason is None else f"  FAILED: {reason}")
            )
    if ran == 0:
        print("no case ran: install MODFLOW with pixi run get-mf6 and get-mfusg")
    return 1 if failed or ran == 0 else 0


if __name__ == "__main__":
    sys.exit(main())
