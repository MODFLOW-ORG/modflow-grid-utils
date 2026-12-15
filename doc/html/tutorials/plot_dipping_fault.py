"""
A dipping fault
===============

A fault given as a line in plan view is vertical, and its HFB barrier pairs
are the same in every layer. A fault that dips crosses a different face in
each layer and steps from one column to the next across the tops and
bottoms of cells, so its barrier also needs those vertical connections.
``Layers.fault_pairs`` takes the fault as two or more traces of points with
elevations, from top to bottom, all running the same way, and joins each to
the next at equal fractions of their lengths, so the fault's dip can change
with depth.

The model is a cross section 300 m long and 50 m deep, with heads fixed at
its west and east ends, crossed by a fault that dips 45 degrees near the
land surface and flattens below 25 m. It is run with a vertical fault, with
the dipping fault, and with the dipping fault's pairs in each layer alone.
"""

import tempfile
from pathlib import Path

import flopy
import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

# 30 columns 10 m wide in one row, and 10 layers 5 m thick
COLUMNS, WIDTH, LAYERS = 30, 10.0, 10
# the hydraulic conductivity, in m/d, and the fault's hydraulic
# characteristic, per day
K, HYDCHR = 1.0, 1e-5

grid = mgu.structured_grid([WIDTH] * COLUMNS, [WIDTH], 0.0, 0.0)
layers = mgu.grid_layers(grid, 50.0, [50.0 - 5.0 * (k + 1) for k in range(LAYERS)])

# %%
# The fault
# ---------
# Each trace crosses the row from south to north at one elevation. HFB in
# DISV takes only pairs in one layer, so the vertical pairs need DISU.


def trace(x, z):
    """A trace of the fault across the row at x and elevation z."""
    return [(x, -WIDTH, z), (x, 2.0 * WIDTH, z)]


faults = {
    "vertical": [trace(100.0, 50.0), trace(100.0, 0.0)],
    "dipping": [trace(100.0, 50.0), trace(125.0, 25.0), trace(175.0, 0.0)],
}
pairs = {name: layers.fault_pairs(traces) for name, traces in faults.items()}
for name, found in pairs.items():
    vertical = (found.cells[:, 0] == found.cells[:, 1]).sum()
    print(f"{name} fault: {len(found.cells)} pairs, {vertical} of them vertical")

# %%
# The models
# ----------
# The flow across the fault is the water that enters at the west end.


def run(workspace, name, vertical_pairs=True):
    """The simulated head, and the flow across the fault in m3/d."""
    disu = layers.disu
    hfb = pairs[name].hfbdata(HYDCHR, "disu")
    if not vertical_pairs:
        hfb = [h for h, (a, b) in zip(hfb, pairs[name].layers, strict=True) if a == b]
    ends = np.flatnonzero((disu.cells == 0) | (disu.cells == COLUMNS - 1))
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(simulation, inner_dvclose=1e-10, outer_dvclose=1e-10)
    model = flopy.mf6.ModflowGwf(simulation, modelname="fault")
    flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    flopy.mf6.ModflowGwfnpf(model, k=K)
    flopy.mf6.ModflowGwfic(model, strt=0.0)
    flopy.mf6.ModflowGwfchd(
        model,
        stress_period_data=[
            [(int(n),), 10.0 if disu.cells[n] == 0 else 0.0] for n in ends
        ],
        save_flows=True,
    )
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
        raise RuntimeError(f"MODFLOW 6 did not run in {workspace}")
    chd = model.output.budget().get_data(text="CHD")[0]
    return model.output.head().get_data().ravel(), chd["q"][chd["q"] > 0].sum()


# %%
# The heads
# ---------
# The dipping fault passes more than twice as much water as the vertical
# one, since its barrier is longer. Without its vertical pairs, water goes around each
# barrier face through the tops and bottoms of the cells beside it, and more
# than a hundred times as much crosses the fault.

cases = [("vertical", True), ("dipping", True), ("dipping", False)]
with tempfile.TemporaryDirectory() as folder:
    results = [run(Path(folder) / f"{n}{int(v)}", n, v) for n, v in cases]

disu = layers.disu
west = grid.centers[disu.cells, 0] - 0.5 * WIDTH
boxes = [
    [(a, b), (a + WIDTH, b), (a + WIDTH, t), (a, t)]
    for a, b, t in zip(west, disu.bot, disu.top, strict=True)
]
figure, axes = plt.subplots(3, 1, figsize=(8, 4.5), sharex=True)
for ax, (name, vertical_pairs), (head, flow) in zip(axes, cases, results, strict=True):
    shaded = PolyCollection(boxes, array=head, edgecolors="0.7", linewidths=0.3)
    shaded.set_clim(0.0, 10.0)
    ax.add_collection(shaded)
    traces = faults[name]
    ax.plot([t[0][0] for t in traces], [t[0][2] for t in traces], "k--", lw=0.8)
    found = pairs[name]
    for (a, b), (ca, cb) in zip(found.nodes, found.cells, strict=True):
        if ca == cb:
            # a vertical pair's face is the bottom of the upper cell
            z = max(disu.bot[a], disu.bot[b])
            x, z = [ca * WIDTH, (ca + 1) * WIDTH], [z, z]
            barrier = vertical_pairs
        else:
            x = [max(ca, cb) * WIDTH] * 2
            z = [max(disu.bot[a], disu.bot[b]), min(disu.top[a], disu.top[b])]
            barrier = True
        ax.plot(
            x, z, color="red" if barrier else "orange", lw=2, ls="-" if barrier else ":"
        )
    which = "" if vertical_pairs else ", without its vertical pairs"
    ax.set_title(f"{name} fault{which}: {flow:.2f} m3/d crosses it", fontsize=9)
    ax.set_xlim(0, COLUMNS * WIDTH)
    ax.set_ylim(0, 50)
    ax.set_aspect("equal")
    ax.set_ylabel("elevation, in meters")
axes[-1].set_xlabel("x, in meters")
figure.colorbar(shaded, ax=axes, shrink=0.7, label="simulated head, in meters")
plt.show()
