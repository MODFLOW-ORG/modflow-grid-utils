"""Flow across a fault that flattens with depth, as HFB barrier pairs.

A cross section with heads fixed at its west and east ends and a fault that
dips steeply near the top and flattens below, given as three traces, run in
MODFLOW 6 with the fault's barrier pairs, with only its pairs in each layer,
and with a vertical fault, as the user guide shows. Run it with the workspace
as its argument.
"""

import sys
from pathlib import Path

import flopy
import mgu
import numpy as np

# 30 columns 10 m wide in one row 10 m wide, and 10 layers 5 m thick
COLUMNS, WIDTH = 30, 10.0
TOP, LAYERS = 50.0, 10
# the hydraulic conductivity of the aquifer, in meters per day, the
# hydraulic characteristic of the fault, per day, and the heads at the west
# and east ends, in meters
K, HYDCHR = 1.0, 1e-5
WEST_HEAD, EAST_HEAD = 10.0, 0.0

grid = mgu.structured_grid([WIDTH] * COLUMNS, [WIDTH], 0.0, 0.0)
layers = mgu.grid_layers(grid, TOP, [TOP - 5.0 * (k + 1) for k in range(LAYERS)])


def trace(x, z):
    """A trace of the fault across the row, from south to north, at x and
    elevation z."""
    return [(x, -WIDTH, z), (x, 2.0 * WIDTH, z)]


# the fault dips 45 degrees from the top to 25 m and about 27 degrees below,
# from top to bottom
faults = {
    "dipping": [trace(100.0, TOP), trace(125.0, 25.0), trace(175.0, 0.0)],
    "vertical": [trace(100.0, TOP), trace(100.0, 0.0)],
}


def run(workspace, fault, vertical_pairs=True):
    """The fault's barrier pairs, with or without its vertical pairs, the
    simulated head, and the flow from west to east, in cubic meters per
    day."""
    pairs = layers.fault_pairs(faults[fault])
    disu = layers.disu
    hfb = pairs.hfbdata(HYDCHR, "disu")
    if not vertical_pairs:
        hfb = [h for h, (a, b) in zip(hfb, pairs.layers, strict=True) if a == b]
    ends = [
        [(int(n),), WEST_HEAD if disu.cells[n] == 0 else EAST_HEAD]
        for n in np.flatnonzero((disu.cells == 0) | (disu.cells == COLUMNS - 1))
    ]
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(simulation, inner_dvclose=1e-10, outer_dvclose=1e-10)
    model = flopy.mf6.ModflowGwf(simulation, modelname="fault")
    flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    flopy.mf6.ModflowGwfnpf(model, k=K)
    flopy.mf6.ModflowGwfic(model, strt=EAST_HEAD)
    flopy.mf6.ModflowGwfchd(model, stress_period_data=ends, save_flows=True)
    flopy.mf6.ModflowGwfhfb(model, stress_period_data=hfb)
    flopy.mf6.ModflowGwfoc(
        model,
        head_filerecord="fault.hds",
        budget_filerecord="fault.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    if not success:
        raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    head = model.output.head().get_data().ravel()
    chd = model.output.budget().get_data(text="CHD")[0]
    flow = chd["q"][chd["q"] > 0.0].sum()
    return pairs, head, flow


if __name__ == "__main__":
    workspace = Path(sys.argv[1])
    for fault, vertical_pairs in (
        ("vertical", True),
        ("dipping", True),
        ("dipping", False),
    ):
        pairs, _, flow = run(
            workspace / f"{fault}{int(vertical_pairs)}", fault, vertical_pairs
        )
        between = (pairs.layers[:, 0] != pairs.layers[:, 1]).sum()
        print(
            f"{fault}, vertical pairs {vertical_pairs}: {len(pairs.cells)} pairs, "
            f"{between} between layers, flow {flow:.4f} m3/d"
        )
