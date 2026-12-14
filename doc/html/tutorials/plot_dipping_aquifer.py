"""
Flow along a dipping aquifer
============================

Where model layers follow a dipping aquifer, each column's cells are offset
vertically from the next column's, and the face of a cell overlaps cells of
other layers in the column beside it. With the usual layered connections, a
cell connects only to the cell in its own layer, so water cannot move
between layers where the aquifer steps up. Provost and others (2025) show
that the simulated flow along the dip is then too nearly horizontal, and
that full connectivity, which connects each cell to every cell across a face
whose elevations overlap its own, with the XT3D formulation of MODFLOW 6
gives the flow along the dip.

The model is their base case: a cross section of 11 columns, 1 m wide, with
an aquifer of three layers dipping 30 degrees between three layers of much
less permeable material above and below, and heads fixed on its edges at
those of a uniform flow of 1 m/d along the dip. It is run with layered and
full connectivity, each with the standard formulation and with XT3D.
"""

import tempfile
from pathlib import Path

import flopy
import matplotlib.pyplot as plt
import mgu
import numpy as np
from matplotlib.collections import PolyCollection

DIP = np.radians(30.0)
COLUMNS = 11
# hydraulic conductivity of the aquifer and the material around it, in m/d
AQUIFER_K, CONFINING_K = 1.0, 1e-6

# %%
# The layers
# ----------
# The aquifer's cells are 1 m squares, each column's 0.577 m higher than
# the last, so that the aquifer's true top and bottom pass through the
# middle of each cell's top and bottom. The model's top and bottom are flat,
# and the layers above and below the aquifer divide the rest evenly.

rise = np.tan(DIP)
aquifer_top = 6.0 + rise * (np.arange(COLUMNS) + 0.5)
model_top = 9.0 + (COLUMNS - 1) * rise
bottoms = [model_top - (model_top - aquifer_top) * k / 3 for k in (1, 2, 3)]
bottoms += [aquifer_top - k for k in (1, 2, 3)]
bottoms += [(aquifer_top - 3.0) * (1 - k / 3) for k in (1, 2, 3)]
grid = mgu.structured_grid([1.0] * COLUMNS, [1.0], 0.0, 0.0)

# %%
# The models
# ----------
# XT3D takes the vertical offset between cell centers into account only when
# the NPF package is given ANGLE2 and ANGLE3. The heads on the edges, and the
# expected heads everywhere, are those of a uniform flow along the dip.


def run(workspace, connectivity, xt3d):
    """The layers' DISU data, the expected head, and the simulated head."""
    layers = mgu.grid_layers(grid, model_top, bottoms, connectivity=connectivity)
    disu = layers.disu
    x = grid.centers[disu.cells, 0]
    z = 0.5 * (disu.top + disu.bot)
    expected = -x * np.cos(DIP) - z * np.sin(DIP)
    aquifer = (disu.layers >= 3) & (disu.layers <= 5)
    edge = (disu.layers == 0) | (disu.layers == 8)
    edge |= (disu.cells == 0) | (disu.cells == COLUMNS - 1)
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        linear_acceleration="bicgstab",
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
    )
    model = flopy.mf6.ModflowGwf(simulation, modelname="dip")
    flopy.mf6.ModflowGwfdisu(model, **layers.disu_arguments())
    flopy.mf6.ModflowGwfnpf(
        model,
        k=np.where(aquifer, AQUIFER_K, CONFINING_K),
        xt3doptions=xt3d,
        angle1=0.0,
        angle2=0.0,
        angle3=0.0,
    )
    flopy.mf6.ModflowGwfic(model, strt=expected)
    flopy.mf6.ModflowGwfchd(
        model,
        stress_period_data=[[(int(n),), expected[n]] for n in np.flatnonzero(edge)],
    )
    flopy.mf6.ModflowGwfoc(
        model, head_filerecord="dip.hds", saverecord=[("HEAD", "ALL")]
    )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    if not success:
        raise RuntimeError(f"MODFLOW 6 did not run in {workspace}")
    return disu, aquifer, expected, model.output.head().get_data().ravel()


# %%
# The head errors
# ---------------
# Each panel shows the cross section with each cell shaded by the difference
# between its simulated and expected head; the aquifer is outlined. With
# layered connections the aquifer's heads are wrong by up to half a meter
# whichever formulation is used. Full connectivity reduces the errors, and
# with XT3D the heads in the aquifer are within about a centimeter of those
# of the uniform flow along the dip. The less permeable cells still differ by
# tenths of a meter: the aquifer's top and bottom step from one column to the
# next, and a little water leaks across the steps, which shifts the heads of
# cells that transmit so little. With the same hydraulic conductivity
# everywhere, full connectivity with XT3D gives the expected heads exactly.

cases = [(c, x) for c in ("layered", "full") for x in (False, True)]
with tempfile.TemporaryDirectory() as folder:
    results = [run(Path(folder) / f"{c}{int(x)}", c, x) for c, x in cases]

figure, axes = plt.subplots(2, 2, figsize=(8, 7), sharex=True, sharey=True)
limit = 0.6
for ax, (connectivity, xt3d), (disu, aquifer, expected, head) in zip(
    axes.ravel(), cases, results, strict=True
):
    x0 = grid.centers[disu.cells, 0] - 0.5
    boxes = [
        [(a, b), (a + 1, b), (a + 1, t), (a, t)]
        for a, b, t in zip(x0, disu.bot, disu.top, strict=True)
    ]
    shaded = PolyCollection(
        boxes, array=head - expected, cmap="RdBu", edgecolors="0.6", linewidths=0.4
    )
    shaded.set_clim(-limit, limit)
    ax.add_collection(shaded)
    ax.add_collection(
        PolyCollection(
            [b for b, a in zip(boxes, aquifer, strict=True) if a],
            facecolors="none",
            edgecolors="black",
            linewidths=1.0,
        )
    )
    worst = np.abs(head - expected)[aquifer].max()
    formulation = "XT3D" if xt3d else "standard"
    ax.set_title(
        f"{connectivity} connectivity, {formulation}\n"
        f"largest aquifer head error {worst:.3f} m",
        fontsize=9,
    )
    ax.set_xlim(0, COLUMNS)
    ax.set_ylim(0, model_top)
    ax.set_aspect("equal")
for ax in axes[1]:
    ax.set_xlabel("x, in meters")
for ax in axes[:, 0]:
    ax.set_ylabel("elevation, in meters")
figure.colorbar(
    shaded, ax=axes, shrink=0.7, label="simulated less expected head, in meters"
)
plt.show()

# %%
# Reference
# ---------
# Provost, A.M., Bardot, K., Langevin, C.D., and McCallum, J.L., 2025,
# Accurate simulation of flow through dipping aquifers with MODFLOW 6 using
# enhanced cell connectivity: Groundwater, v. 63, no. 3, p. 399--408,
# https://doi.org/10.1111/gwat.13459.
