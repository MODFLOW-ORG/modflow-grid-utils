"""
Splitting a model with METIS
============================

A large model runs faster in parallel when MODFLOW 6 splits it into
submodels, one for each processor, joined by GWF-GWF exchanges. METIS
chooses the split: submodels of about the same number of cells, cutting as
few connections as it can. Here the square, with recharge, a river along
the stream, and a pumping well, is run as one model and as four submodels,
and the heads are compared. Run without MPI, as here, MODFLOW 6 solves the
submodels together in one solution; the heads agree with a parallel run's
to the solver's closure.
"""

import tempfile
from pathlib import Path

import flopy
import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

SIDE = 400.0
BOUNDARY = [(0.0, 0.0), (SIDE, 0.0), (SIDE, SIDE), (0.0, SIDE)]
WELL = (80.0, 300.0)
STREAM = [(390.0, 360.0), (300.0, 250.0), (280.0, 120.0), (240.0, 40.0)]
STREAM_MARKER = 3
# two layers, the top of the aquifer and the layers' bottoms, in meters
TOP, BOTTOMS = 30.0, [15.0, 0.0]
# hydraulic conductivity (m/d), recharge (m/d), the river's stage (m) and
# conductance (m2/d), and the rate (m3/d) of the well, in the lower layer
CONDUCTIVITY, RECHARGE = 5.0, 0.001
STAGE, RIVER_CONDUCTANCE = 25.0, 100.0
PUMPING = -150.0
SUBMODELS = 4

# %%
# The grid
# --------
# Voronoi cells, centered on the stream and at the well.

geometry = mgu.Geometry()
geometry.add_polygon(BOUNDARY, spacing=20.0, marker=1)
geometry.add_line(STREAM, spacing=10.0, marker=STREAM_MARKER)
geometry.add_points([WELL])
mesh = mgu.generate(
    geometry, maximum_area=200.0, minimum_angle=30.0, conforming_delaunay=True
)
grid = mgu.voronoi_grid(mesh)
layers = mgu.grid_layers(grid, TOP, BOTTOMS)
river_cells = np.flatnonzero(
    np.isin(grid.sources, mgu.feature_vertices(mesh, [STREAM_MARKER]))
)
well_cell = int(np.argmin(np.hypot(*(grid.centers - WELL).T)))
print(f"{len(grid.cells)} cells in each layer, {len(river_cells)} river cells")

# %%
# The split
# ---------
# The submodel of each cell, the same in every layer.

models = layers.balanced_submodels(SUBMODELS)
submodels = layers.split(models)
for number in range(SUBMODELS):
    print(f"submodel {number}: {np.count_nonzero(models == number)} cells")
print(f"{len(submodels.exchanges)} pairs of submodels share faces")

# %%
# The simulation
# --------------
# One function builds the simulation as one model or as the submodels. Each
# submodel's cells are numbered from 0, so the river and well cells are
# found in the submodel that holds them.


def run(workspace, split=None):
    """The heads of each cell, one row per layer."""
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-8,
        inner_dvclose=1e-10,
        linear_acceleration="bicgstab",
    )
    if split is None:
        parts = [(layers, np.arange(len(grid.cells)))]
    else:
        parts = list(zip(split.models, split.cells, strict=True))
    gwfs = []
    for number, (part, cells) in enumerate(parts):
        local = {int(cell): k for k, cell in enumerate(cells)}
        model = flopy.mf6.ModflowGwf(simulation, modelname=f"part{number}")
        flopy.mf6.ModflowGwfdisv(model, **part.disv_arguments())
        flopy.mf6.ModflowGwfnpf(model, k=CONDUCTIVITY)
        flopy.mf6.ModflowGwfic(model, strt=TOP)
        flopy.mf6.ModflowGwfrcha(model, recharge=RECHARGE)
        rivers = [
            [(0, local[cell]), STAGE, RIVER_CONDUCTANCE, BOTTOMS[0]]
            for cell in river_cells
            if cell in local
        ]
        if rivers:
            flopy.mf6.ModflowGwfriv(model, stress_period_data=rivers)
        if well_cell in local:
            flopy.mf6.ModflowGwfwel(
                model, stress_period_data=[[(1, local[well_cell]), PUMPING]]
            )
        flopy.mf6.ModflowGwfoc(
            model, head_filerecord=f"part{number}.hds", saverecord=[("HEAD", "ALL")]
        )
        gwfs.append(model)
    for exchange in [] if split is None else split.exchanges:
        flopy.mf6.ModflowGwfgwf(
            simulation,
            exgtype="GWF6-GWF6",
            exgmnamea=f"part{exchange.first}",
            exgmnameb=f"part{exchange.second}",
            nexg=len(exchange.cl1),
            auxiliary=["ANGLDEGX"],
            exchangedata=exchange.exchangedata("disv"),
            # a file of its own; flopy would otherwise write each to one name
            filename=f"part{exchange.first}_{exchange.second}.gwfgwf",
        )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    if not success:
        raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    heads = np.empty((len(BOTTOMS), len(grid.cells)))
    for model, (_, cells) in zip(gwfs, parts, strict=True):
        head_file = model.output.head()
        heads[:, cells] = head_file.get_data().reshape(len(BOTTOMS), -1)
        head_file.close()
    return heads


with tempfile.TemporaryDirectory() as workspace:
    whole = run(Path(workspace) / "whole")
    split = run(Path(workspace) / "split", submodels)
difference = np.abs(split - whole).max()
print(f"largest difference in head: {difference:.2e} m")

# %%
# The submodels and the heads of the lower layer, which the well pumps.

fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), layout="constrained")
polygons = [grid.vertices[cell] for cell in grid.cells]
axes[0].add_collection(
    PolyCollection(
        polygons, array=models, cmap="Pastel1", edgecolors="0.4", linewidths=0.3
    )
)
axes[0].set_title(f"{SUBMODELS} submodels")
cells = axes[1].add_collection(
    PolyCollection(polygons, array=split[1], cmap="viridis", edgecolors="none")
)
fig.colorbar(cells, ax=axes[1], label="Head, in meters")
axes[1].set_title("Heads of the split model, lower layer")
for ax in axes:
    ax.plot(*zip(*STREAM, strict=True), color="tab:blue")
    ax.plot(*WELL, "o", color="black")
    ax.set_aspect("equal")
    ax.autoscale()
