"""
Ghost nodes for layers with their own grids
===========================================

The flow between two cells is calculated from the difference in their
heads, as if the line between their centers crossed their shared face at a
right angle. Between triangles centered on their centroids it does not, and
between layers with grids of their own a cell's center is not directly
below the center of the larger cell above it. Ghost nodes (the GNC package)
correct both: horizontal ghost nodes for the connections within a layer,
and vertical ghost nodes for those between layers.

A flow whose head varies linearly in x, y, and z is exact in any grid, so a
model of it shows the error each correction removes. Four layers of
triangles, the middle two split around the well as in the layers tutorial,
are run in MODFLOW 6 with no ghost nodes, with only the horizontal or only
the vertical ones, and with both.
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
# four layers, each 10 m thick, in meters
TOP, BOTTOMS = 40.0, [30.0, 20.0, 10.0, 0.0]
# the head: 100 m at the origin, changing by these amounts per meter of x,
# y, and z
HEAD, GRADIENT = 100.0, np.array([-0.002, 0.001, 0.01])

# %%
# The layers
# ----------
# Triangles split in four around the well: once within 90 m in the second
# layer and, in the third, twice within 40 m and once to 90 m.

geometry = mgu.Geometry()
geometry.add_polygon(BOUNDARY, spacing=20.0, marker=1)
geometry.add_points([WELL])
mesh = mgu.generate(
    geometry, maximum_area=200.0, minimum_angle=30.0, conforming_delaunay=True
)
grid = mgu.triangle_grid(mgu.improve(mesh, maximum_angle=90.0), "centroid")
distance = np.hypot(*(grid.centers - WELL).T)
near = np.where(distance < 40.0, 2, np.where(distance < 90.0, 1, 0))
levels = [np.zeros_like(near), np.minimum(near, 1), near, np.zeros_like(near)]
layers = mgu.split_layers(grid, levels, TOP, BOTTOMS)

# %%
# The ghost nodes
# ---------------
# A ghost node whose cell and connected cell are in different layers is
# vertical; the others are horizontal.

ghost_nodes = layers.ghost_nodes()
rows = ghost_nodes.gncdata("disu")
vertical = ghost_nodes.layers[:, 0] != ghost_nodes.layers[:, 1]
print(
    f"{np.count_nonzero(~vertical)} horizontal and "
    f"{np.count_nonzero(vertical)} vertical ghost nodes"
)

# %%
# Where the ghost nodes are in each layer, near the well. A horizontal ghost
# node lies in its cell on the line through the connected cell's center at a
# right angle to their shared face, as far from the face as its own cell's
# center. A vertical ghost node lies in the larger cell, directly above or
# below the smaller cell's center.


def horizontal_position(layer, cell, other):
    """The ghost node of cell's connection to other, in one layer."""
    grid = layers.grids[layer]
    shared = np.intersect1d(grid.cells[cell], grid.cells[other])
    start, end = grid.vertices[shared[:2]]
    along = (end - start) / np.hypot(*(end - start))
    normal = np.array([-along[1], along[0]])
    offset = grid.centers[cell] - start
    if offset @ normal < 0.0:
        normal = -normal
    foot = start + ((grid.centers[other] - start) @ along) * along
    return foot + (offset @ normal) * normal


fig, axes = plt.subplots(2, 2, figsize=(9, 9), layout="constrained")
for layer, ax in enumerate(axes.flat):
    grid = layers.grids[layer]
    ax.add_collection(
        PolyCollection(
            [grid.vertices[cell] for cell in grid.cells],
            facecolors="none",
            edgecolors="0.6",
            linewidths=0.4,
        )
    )
    ax.plot(*grid.centers.T, ".", color="0.4", ms=1.5)
    mine = ghost_nodes.layers[:, 0] == layer
    flat = np.flatnonzero(mine & ~vertical)
    if len(flat):
        positions = np.array(
            [horizontal_position(layer, *ghost_nodes.cells[k, :2]) for k in flat]
        )
        ax.plot(*positions.T, "x", color="tab:orange", ms=3, label="Horizontal")
    up_down = np.flatnonzero(mine & vertical)
    if len(up_down):
        # directly above or below the connected cell's center
        positions = np.array(
            [
                layers.grids[ghost_nodes.layers[k, 1]].centers[ghost_nodes.cells[k, 1]]
                for k in up_down
            ]
        )
        ax.plot(*positions.T, "o", color="tab:blue", ms=2.5, label="Vertical")
    ax.plot(*WELL, "*", color="black", ms=9)
    ax.set_xlim(30.0, 130.0)
    ax.set_ylim(250.0, 350.0)
    ax.set_aspect("equal")
    ax.set_title(f"Layer {layer + 1}, near the well")
    ax.legend(loc="lower right", fontsize=8)

# %%
# The model
# ---------
# The layers differ in their grids, so MODFLOW 6 reads them with DISU. The
# heads of the top and bottom layers and of the cells on the square's sides
# are fixed at the exact head; the heads of the rest are simulated.

d = layers.disu
centers = np.array(
    [layers.grids[layer].centers[cell] for layer, cell in zip(d.layers, d.cells)]
)
elevations = 0.5 * (d.top + d.bot)
exact = HEAD + centers @ GRADIENT[:2] + GRADIENT[2] * elevations
on_side = np.array(
    [
        np.any(
            np.isclose(
                layers.grids[layer].vertices[layers.grids[layer].cells[cell]], 0.0
            )
            | np.isclose(
                layers.grids[layer].vertices[layers.grids[layer].cells[cell]], SIDE
            )
        )
        for layer, cell in zip(d.layers, d.cells)
    ]
)
fixed = np.flatnonzero((d.layers == 0) | (d.layers == len(BOTTOMS) - 1) | on_side)


def run(workspace, keep):
    """The heads of every cell, with the ghost nodes keep selects."""
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    # the GNC package needs BICGSTAB
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-10,
        inner_dvclose=1e-11,
        inner_maximum=1000,
        linear_acceleration="bicgstab",
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="layers")
    flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    flopy.mf6.ModflowGwfnpf(model, k=1.0)
    flopy.mf6.ModflowGwfic(model, strt=HEAD)
    flopy.mf6.ModflowGwfchd(
        model, stress_period_data=[[(node,), exact[node]] for node in fixed]
    )
    chosen = [row for row, k in zip(rows, keep) if k]
    if chosen:
        flopy.mf6.ModflowGwfgnc(model, numgnc=len(chosen), numalphaj=2, gncdata=chosen)
    flopy.mf6.ModflowGwfoc(
        model, head_filerecord="layers.hds", saverecord=[("HEAD", "ALL")]
    )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    if not success:
        raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    head_file = model.output.head()
    heads = head_file.get_data().ravel()
    head_file.close()
    return heads


cases = {
    "No ghost nodes": np.zeros(len(rows), bool),
    "Horizontal only": ~vertical,
    "Vertical only": vertical,
    "Both": np.ones(len(rows), bool),
}
errors = {}
with tempfile.TemporaryDirectory() as workspace:
    for number, (name, keep) in enumerate(cases.items()):
        errors[name] = run(Path(workspace) / str(number), keep) - exact
        print(f"{name}: largest head error {np.abs(errors[name]).max():.1e} m")

# %%
# The head error in the third layer, the most refined, for each case.

layer = 2
in_layer = np.flatnonzero(d.layers == layer)
cells = layers.grids[layer]
polygons = [cells.vertices[cells.cells[c]] for c in d.cells[in_layer]]
largest = max(np.abs(error[in_layer]).max() for error in errors.values())
fig, axes = plt.subplots(2, 2, figsize=(9, 8.5), layout="constrained")
for ax, (name, error) in zip(axes.flat, errors.items(), strict=True):
    shown = ax.add_collection(
        PolyCollection(
            polygons,
            array=error[in_layer],
            cmap="RdBu_r",
            clim=(-largest, largest),
            edgecolors="none",
        )
    )
    ax.plot(*WELL, "o", color="black", ms=3)
    ax.set_title(name)
    ax.set_aspect("equal")
    ax.autoscale()
fig.colorbar(shown, ax=axes, shrink=0.6, label="Head error, in meters")
