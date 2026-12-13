"""Drawdown around a pumping well in a triangle grid and a hybrid grid.

A well pumps from a circular aquifer whose edge is held at the heads of the
Thiem solution; MODFLOW 6 runs one mesh as triangles, with the well on a
corner, and as a hybrid grid, with the well at a cell center, as the user
guide shows. Run it with the workspace as its argument.
"""

import sys
import time
from pathlib import Path

import flopy
import mgu
import numpy as np

# the aquifer: its radius, in meters, around the well at its center
RADIUS = 1000.0
# its thickness, in meters, and hydraulic conductivity, in meters per day
THICKNESS, CONDUCTIVITY = 10.0, 10.0
# the pumping rate, in cubic meters per day
RATE = 1000.0
# the mesh: the spacing of points on the edge, in meters, the largest
# triangle, in square meters, and the angles, in degrees, it is refined and
# improved to
EDGE_SPACING = 50.0
MAXIMUM_AREA = 2000.0
MINIMUM_ANGLE = 28.0
REFINE_ANGLE = 100.0
IMPROVE_ANGLE = 90.0
# the well's ring: its radius, in meters, its points, and its largest
# triangle, in square meters
RING_RADIUS, RING_POINTS, RING_AREA = 20.0, 16, 50.0
# the distance from the ring within which vertices of the hybrid grid get
# Voronoi cells, in meters
HYBRID_DISTANCE = 40.0
EDGE_MARKER, WELL_MARKER = 1, 2

# one mesh, with a ring around the well, refined and improved toward right
# triangles
angles = np.linspace(
    0.0, 2.0 * np.pi, round(2.0 * np.pi * RADIUS / EDGE_SPACING), endpoint=False
)
# the aquifer's edge, a circle of points EDGE_SPACING apart
edge_points = np.column_stack([RADIUS * np.cos(angles), RADIUS * np.sin(angles)])
geometry = mgu.Geometry()
geometry.add_polygon(edge_points, marker=EDGE_MARKER)
geometry.add_ring(
    0.0, 0.0, RING_RADIUS, RING_POINTS, area_limit=RING_AREA, marker=WELL_MARKER
)
mesh = mgu.generate(
    geometry,
    maximum_area=MAXIMUM_AREA,
    minimum_angle=MINIMUM_ANGLE,
    conforming_delaunay=True,
)
mesh = mgu.refine(
    mesh,
    minimum_angle=MINIMUM_ANGLE,
    maximum_angle=REFINE_ANGLE,
    conforming_delaunay=True,
)
mesh = mgu.improve(mesh, maximum_angle=IMPROVE_ANGLE)

# the triangles as cells, with the well on a corner of several, and a hybrid
# grid, with Voronoi cells around the well
grids = {
    "triangles": mgu.triangle_grid(mesh, "centroid"),
    "hybrid": mgu.hybrid_grid(
        mesh, mgu.feature_vertices(mesh, [WELL_MARKER], distance=HYBRID_DISTANCE)
    ),
}

# the Thiem solution, the head, in meters, at a distance from the well,
# zero at the aquifer's edge
transmissivity = CONDUCTIVITY * THICKNESS


def thiem(distance):
    """The Thiem head at a distance from the well, 0 at the aquifer's edge."""
    return -RATE / (2.0 * np.pi * transmissivity) * np.log(RADIUS / distance)


def run(workspace, grid, grid_mesh=None, correction="ghost nodes", runs=1):
    """The heads, the well's cell, and the fixed-head cells of a grid of a
    mesh, the ring's if not given, run with the correction of the flow
    between cells, "ghost nodes" (if it needs any), "xt3d", or "none"; also
    the fewest seconds of its runs and its inner iterations, if runs > 1."""
    layers = mgu.grid_layers(grid, THICKNESS, [0.0])
    distance = np.hypot(*grid.centers.T)
    # the cells on the edge, held at the Thiem head at their centers
    edge = mgu.cells_on_segments(grid, grid_mesh or mesh, EDGE_MARKER).cells
    well = mgu.cells_at_points(grid, [(0.0, 0.0)])[0]
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    # the implicit GNC package and XT3D need BICGSTAB, used for every
    # correction so the run times compare only the correction
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        inner_maximum=500,
        linear_acceleration="bicgstab",
        csv_inner_output_filerecord="inner.csv",
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="well")
    flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
    flopy.mf6.ModflowGwfnpf(model, k=CONDUCTIVITY, xt3doptions=correction == "xt3d")
    flopy.mf6.ModflowGwfic(model, strt=0.0)
    flopy.mf6.ModflowGwfchd(
        model, stress_period_data=[[(0, cell), thiem(distance[cell])] for cell in edge]
    )
    flopy.mf6.ModflowGwfwel(model, stress_period_data=[[(0, well), -RATE]])
    rows = layers.ghost_nodes().gncdata() if correction == "ghost nodes" else []
    # a Voronoi grid needs none
    if rows:
        flopy.mf6.ModflowGwfgnc(model, numgnc=len(rows), numalphaj=2, gncdata=rows)
    flopy.mf6.ModflowGwfoc(
        model, head_filerecord="well.hds", saverecord=[("HEAD", "ALL")]
    )
    simulation.write_simulation(silent=True)
    seconds = []
    for _ in range(runs):
        start = time.perf_counter()
        success, _ = simulation.run_simulation(silent=True)
        seconds.append(time.perf_counter() - start)
        if not success:
            raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    heads = model.output.head().get_data().ravel()
    if runs == 1:
        return heads, well, edge
    iterations = np.genfromtxt(
        Path(workspace) / "inner.csv", delimiter=",", names=True, ndmin=1
    )["total_inner_iterations"][-1]
    return heads, well, edge, min(seconds), int(iterations)


def head_errors(grid, heads, well, edge):
    """The distance of each cell's center from the well, its head minus the
    Thiem head, in meters, and whether it is inside the ring, or on or beyond
    it, leaving out the well's cell and the fixed-head cells."""
    distance = np.hypot(*grid.centers.T)
    error = heads - thiem(np.maximum(distance, 1e-12))
    free = np.ones(len(grid.cells), dtype=bool)
    free[edge] = False
    free[well] = False
    # the cells of the ring's vertices are on the ring, within round-off
    inside = distance < RING_RADIUS * (1.0 - 1e-6)
    return distance, error, free & inside, free & ~inside


# the aquifer meshed coarsely, without the ring, with the well at a vertex
coarse_geometry = mgu.Geometry()
coarse_geometry.add_polygon(edge_points, marker=EDGE_MARKER)
coarse_geometry.add_points([(0.0, 0.0)])
coarse = mgu.generate(
    coarse_geometry,
    maximum_area=MAXIMUM_AREA,
    minimum_angle=MINIMUM_ANGLE,
    conforming_delaunay=True,
)
# the most the head may change across a triangle, in meters, and the
# smallest triangle refining by it makes, in square meters
HEAD_CHANGE = 0.1
SMALLEST_AREA = 50.0


def refine_by_heads(workspace):
    """The coarse mesh's Voronoi grid run, its mesh refined where the heads
    change by more than HEAD_CHANGE across a triangle, and a mesh refined
    everywhere to about as many triangles, for comparison."""
    coarse_grid = mgu.voronoi_grid(coarse)
    heads = run(workspace / "coarse", coarse_grid, coarse)[0]
    # a Voronoi grid's cells are its mesh's vertices, so these are the heads
    # at the vertices
    vertex_heads = np.full(len(coarse.vertices), np.nan)
    vertex_heads[coarse_grid.sources] = heads
    by_heads = mgu.refine_by_field(
        coarse,
        vertex_heads,
        HEAD_CHANGE,
        minimum_area=SMALLEST_AREA,
        minimum_angle=MINIMUM_ANGLE,
        conforming_delaunay=True,
    )
    uniform = mgu.refine(
        coarse,
        maximum_area=MAXIMUM_AREA * len(coarse.triangles) / len(by_heads.triangles),
        minimum_angle=MINIMUM_ANGLE,
        conforming_delaunay=True,
    )
    return {"coarse": coarse, "by heads": by_heads, "uniform": uniform}


# the largest triangle of the mesh the corrections are compared on, in square
# meters, finer than MAXIMUM_AREA so the run times are not those of starting
# MODFLOW 6, and the runs of each, the fewest seconds of which is reported
COST_AREA = 100.0
COST_RUNS = 5
COST_CASES = (
    ("voronoi", "none"),
    ("triangles", "none"),
    ("triangles", "ghost nodes"),
    ("triangles", "xt3d"),
)


def correction_costs(workspace):
    """For the Voronoi grid with no correction and the triangles with none,
    ghost nodes, and XT3D, of a mesh refined to COST_AREA: the cells, the
    largest head error on and beyond the ring, in meters, the seconds of a
    run, and the inner iterations."""
    fine = mgu.improve(
        mgu.refine(
            mgu.generate(
                geometry,
                maximum_area=COST_AREA,
                minimum_angle=MINIMUM_ANGLE,
                conforming_delaunay=True,
            ),
            minimum_angle=MINIMUM_ANGLE,
            maximum_angle=REFINE_ANGLE,
            conforming_delaunay=True,
        ),
        maximum_angle=IMPROVE_ANGLE,
    )
    fine_grids = {
        "voronoi": mgu.voronoi_grid(fine),
        "triangles": mgu.triangle_grid(fine, "centroid"),
    }
    costs = {}
    for name, correction in COST_CASES:
        grid = fine_grids[name]
        heads, well, edge, seconds, iterations = run(
            Path(workspace) / f"{name} {correction}",
            grid,
            fine,
            correction,
            COST_RUNS,
        )
        error, outside = head_errors(grid, heads, well, edge)[1::2]
        costs[name, correction] = (
            len(grid.cells),
            float(np.abs(error[outside]).max()),
            seconds,
            iterations,
        )
    return costs


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python well_flow.py <workspace>")
    workspace = Path(sys.argv[1])
    for name, grid in grids.items():
        heads, well, edge = run(workspace / name, grid)
        distance, error, inside, outside = head_errors(grid, heads, well, edge)
        print(
            f"{name}: {len(grid.cells):,} cells, the well's cell centered",
            f"{distance[well]:.1f} m from it, head error",
            f"{np.abs(error[inside]).max():.3f} m inside the ring and",
            f"{np.abs(error[outside]).max():.3f} m on and beyond it",
        )
    for (name, correction), (cells, error, seconds, iterations) in correction_costs(
        workspace / "costs"
    ).items():
        print(
            f"{name}, {correction}: {cells:,} cells, head error {error:.3f} m on",
            f"and beyond the ring, {seconds:.2f} s, {iterations} inner iterations",
        )
