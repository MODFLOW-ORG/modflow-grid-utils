"""Uniform flow through an aquifer of triangles, without and with ghost nodes.

A rectangular aquifer between fixed heads at its west and east ends has a
uniform gradient; MODFLOW 6 runs it on triangles centered on their centroids,
as the user guide shows. Run it with the workspace as its argument.
"""

import sys
from pathlib import Path

import flopy
import numpy as np
import triangle_utils as tu

# the aquifer: length west to east and width, in meters
LENGTH, WIDTH = 1000.0, 400.0
# its thickness, in meters, and hydraulic conductivity, in meters per day
THICKNESS, CONDUCTIVITY = 10.0, 10.0
# the fixed heads at the west and east ends, in meters
WEST_HEAD, EAST_HEAD = 10.0, 9.0
# the mesh: the largest triangle, in square meters, and the angles, in
# degrees, it is refined and improved to
MAXIMUM_AREA = 2000.0
MINIMUM_ANGLE = 28.0
REFINE_ANGLE = 100.0
IMPROVE_ANGLE = 90.0

# the triangles of a refined and improved mesh, centered on their centroids,
# in one layer, and their ghost nodes
geometry = tu.Geometry()
geometry.add_polygon([(0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH)], marker=1)
mesh = tu.generate(geometry, maximum_area=MAXIMUM_AREA, minimum_angle=MINIMUM_ANGLE)
mesh = tu.refine(mesh, minimum_angle=MINIMUM_ANGLE, maximum_angle=REFINE_ANGLE)
mesh = tu.improve(mesh, maximum_angle=IMPROVE_ANGLE)
grid = tu.triangle_grid(mesh, "centroid")
layers = tu.layer_grid(grid, THICKNESS, [0.0])
ghost_nodes = layers.ghost_nodes()

# the triangles with a side on the west or east end, held at the head of a
# uniform gradient at their centers
x = grid.centers[:, 0]
ends = [
    cell
    for cell, corners in enumerate(grid.cells)
    if any(
        np.count_nonzero(grid.vertices[corners, 0] == end) >= 2 for end in (0, LENGTH)
    )
]
west = [cell for cell in ends if x[cell] < LENGTH / 2]
exact_heads = WEST_HEAD + (EAST_HEAD - WEST_HEAD) * x / LENGTH
# the exact specific discharge, in meters per day, and inflow, in cubic
# meters per day
exact_discharge = CONDUCTIVITY * (WEST_HEAD - EAST_HEAD) / LENGTH
exact_inflow = exact_discharge * THICKNESS * WIDTH


def run(workspace, gnc):
    """The heads, specific discharge, and inflow through the west end, with
    the ghost nodes if gnc."""
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    # the implicit GNC package needs BICGSTAB
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        inner_maximum=500,
        linear_acceleration="bicgstab",
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="aquifer", save_flows=True)
    flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
    flopy.mf6.ModflowGwfnpf(model, k=CONDUCTIVITY, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(model, strt=WEST_HEAD)
    flopy.mf6.ModflowGwfchd(
        model, stress_period_data=[[(0, cell), exact_heads[cell]] for cell in ends]
    )
    if gnc:
        rows = ghost_nodes.gncdata()
        flopy.mf6.ModflowGwfgnc(model, numgnc=len(rows), numalphaj=2, gncdata=rows)
    flopy.mf6.ModflowGwfoc(
        model,
        head_filerecord="aquifer.hds",
        budget_filerecord="aquifer.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    if not success:
        raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    budget = model.output.budget()
    discharge = budget.get_data(text="DATA-SPDIS")[0]
    fixed = budget.get_data(text="CHD")[0]
    return (
        model.output.head().get_data().ravel(),
        np.column_stack([discharge["qx"], discharge["qy"]]),
        fixed["q"][np.isin(fixed["node"] - 1, west)].sum(),
    )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python uniform_flow.py <workspace>")
    workspace = Path(sys.argv[1])
    results = {
        gnc: run(workspace / ("gnc" if gnc else "none"), gnc) for gnc in (False, True)
    }
    for gnc, (heads, _, inflow) in results.items():
        print(
            "with ghost nodes" if gnc else "without",
            f"head error {np.abs(heads - exact_heads).max():.2e} m,",
            f"inflow {inflow:.4f} of {exact_inflow:.4f} m3/d",
        )
