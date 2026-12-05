"""A steady MODFLOW 6 model of the example valley, and its mesh refined by the
model's heads.

The valley's Voronoi grid and three layers, with the streams as rivers at the
land surface, the lake at a fixed stage, the wells pumping, and recharge
over the valley, are run, the mesh is refined where the heads change fastest,
and the refined grid is run again, as the user guide shows. Run it with the
workspace as its argument.
"""

import sys
from dataclasses import replace
from pathlib import Path

import flopy
import numpy as np
import triangle_utils as tu
import valley

# the hydraulic conductivity of the upper aquifer, the clay, and the lower
# aquifer, in meters per day, horizontal and vertical
CONDUCTIVITY = [10.0, 0.01, 20.0]
VERTICAL_CONDUCTIVITY = [1.0, 0.001, 2.0]
# the recharge, in meters per day (about 180 millimeters per year)
RECHARGE = 0.0005
# the conductance of the streambed for each meter of stream, in square
# meters per day, and the depth of the streambed below the land surface,
# in meters
STREAMBED_CONDUCTANCE = 10.0
STREAMBED_DEPTH = 1.0
# the lake's stage, in meters
LAKE_STAGE = 9.0
# each well's pumping rate, in cubic meters per day
PUMPING_RATE = 3000.0
# the most the head and the land surface may change across a triangle, in
# meters, and the smallest triangle refining by them makes, in square meters
HEAD_CHANGE = 0.25
LAND_CHANGE = 1.0
SMALLEST_AREA = 400.0


def build(mesh):
    """The Voronoi grid of a conforming Delaunay mesh of the valley and its
    three layers, with the cells of the streams, the lake, and the wells'
    screens."""
    grid = tu.voronoi(mesh)
    land, clay, base = valley.surfaces(mesh.vertices)
    layers = tu.layer_grid(
        grid,
        tu.values_at_centers(grid, mesh, land),
        [
            valley.UPPER_BOTTOM,
            tu.values_at_centers(grid, mesh, clay),
            tu.values_at_centers(grid, mesh, base),
        ],
        minimum_thickness=valley.MINIMUM_THICKNESS,
    )
    streams = [tu.cells_along_line(grid, stream) for stream in valley.STREAMS]
    lake = np.flatnonzero(valley.inside_polygon(grid.centers, valley.LAKE))
    screens = [
        layers.cells_along_line(
            [(x, y, valley.SCREEN_TOP), (x, y, valley.SCREEN_BOTTOM)]
        )
        for x, y in valley.WELLS
    ]
    return grid, layers, streams, lake, screens


def run(workspace, mesh):
    """The grid of a mesh of the valley and the steady heads of its layers,
    one row for each layer."""
    grid, layers, streams, lake, screens = build(mesh)
    top = layers.disv_arguments()["top"]
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation, outer_dvclose=1e-6, inner_dvclose=1e-8, inner_maximum=500
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="valley")
    flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
    flopy.mf6.ModflowGwfnpf(model, k=CONDUCTIVITY, k33=VERTICAL_CONDUCTIVITY)
    flopy.mf6.ModflowGwfic(model, strt=float(np.mean(top)))
    flopy.mf6.ModflowGwfrcha(model, recharge=RECHARGE)
    # the streams at the land surface of each cell, their conductance in
    # proportion to the length of stream in it
    rivers = [
        [
            (0, int(cell)),
            top[cell],
            STREAMBED_CONDUCTANCE * length,
            top[cell] - STREAMBED_DEPTH,
        ]
        for stream in streams
        for cell, length in zip(stream.cells, stream.lengths, strict=True)
    ]
    flopy.mf6.ModflowGwfriv(model, stress_period_data=rivers)
    flopy.mf6.ModflowGwfchd(
        model, stress_period_data=[[(0, int(cell)), LAKE_STAGE] for cell in lake]
    )
    # each well's rate divided among the active cells of its screen by the
    # length of screen in each
    wells = []
    for screen in screens:
        active = layers.idomain[screen.layers, screen.cells] > 0
        share = screen.lengths[active] / screen.lengths[active].sum()
        wells.extend(
            [(int(layer), int(cell)), -PUMPING_RATE * fraction]
            for layer, cell, fraction in zip(
                screen.layers[active], screen.cells[active], share, strict=True
            )
        )
    flopy.mf6.ModflowGwfwel(model, stress_period_data=wells)
    flopy.mf6.ModflowGwfoc(
        model, head_filerecord="valley.hds", saverecord=[("HEAD", "ALL")]
    )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    if not success:
        raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    heads = model.output.head().get_data().reshape(len(layers.idomain), -1)
    return grid, heads


def refine_by_heads(workspace):
    """The valley's mesh and grid run, its mesh refined where the heads of the
    upper aquifer change by more than HEAD_CHANGE or the land surface by more
    than LAND_CHANGE across a triangle, and the refined grid run; the meshes
    and the grid and heads of each run, and each triangle's area limit by
    the heads and by the land surface."""
    mesh = valley.delaunay_refined
    grid, heads = run(workspace / "valley", mesh)
    # a Voronoi grid's cells are its mesh's vertices, so these are the heads
    # at the vertices
    vertex_heads = np.full(len(mesh.vertices), np.nan)
    vertex_heads[grid.sources] = heads[0]
    land = valley.surfaces(mesh.vertices)[0]
    limits = {
        "heads": tu.field_area_limits(mesh, vertex_heads, HEAD_CHANGE, SMALLEST_AREA),
        "land": tu.field_area_limits(mesh, land, LAND_CHANGE, SMALLEST_AREA),
    }
    # each triangle limited by whichever field needs it smaller
    limited = replace(mesh, area_limits=np.minimum(limits["heads"], limits["land"]))
    refined = tu.refine(
        limited, minimum_angle=valley.MINIMUM_ANGLE, conforming_delaunay=True
    )
    refined_run = run(workspace / "refined", refined)
    return {
        "valley": (mesh, grid, heads),
        "refined": (refined, *refined_run),
        "limits": limits,
    }


def head_changes(runs):
    """For each cell of the first run's grid, the head of the upper aquifer of
    the refined run at the same vertex of the mesh minus the first run's, in
    meters."""
    mesh, grid, heads = runs["valley"]
    refined, refined_grid, refined_heads = runs["refined"]
    # refining keeps the mesh's vertices, so each first cell has a match
    index = {
        tuple(xy): cell
        for cell, xy in enumerate(refined.vertices[refined_grid.sources])
    }
    matches = [index[tuple(xy)] for xy in mesh.vertices[grid.sources]]
    return refined_heads[0, matches] - heads[0]


if __name__ == "__main__":
    workspace = Path(sys.argv[1])
    runs = refine_by_heads(workspace)
    change = head_changes(runs)
    for name, (_, grid, heads) in runs.items():
        print(
            f"{name}: {len(grid.cells):,} cells, upper heads "
            f"{heads[0].min():.2f} to {heads[0].max():.2f} m"
        )
    print(f"largest change {np.abs(change).max():.3f} m")
