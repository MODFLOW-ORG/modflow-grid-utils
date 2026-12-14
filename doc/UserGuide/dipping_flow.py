"""Flow along an aquifer dipping 30 degrees, with layered and full connectivity.

The cross section of Provost and others (2025): an aquifer of three layers
between three layers of much less permeable material above and below, with
heads fixed on its edges at those of a uniform flow along the dip, run in
MODFLOW 6 with layered and full connectivity and the standard formulation
and XT3D, as the user guide shows. Run it with the workspace as its argument.
"""

import sys
from pathlib import Path

import flopy
import mgu
import numpy as np

# the aquifer's dip, in degrees, and the number of columns, each 1 m wide
DIP = 30.0
COLUMNS = 11
# the hydraulic conductivity of the aquifer and the material around it, in
# meters per day
AQUIFER_K, CONFINING_K = 1.0, 1e-6

# the aquifer's cells are 1 m squares, each column's higher than the last,
# so the aquifer's true top and bottom pass through the middle of each cell's
# top and bottom; the layers above and below divide the rest evenly
rise = np.tan(np.radians(DIP))
aquifer_top = 6.0 + rise * (np.arange(COLUMNS) + 0.5)
model_top = 9.0 + (COLUMNS - 1) * rise
bottoms = [model_top - (model_top - aquifer_top) * k / 3 for k in (1, 2, 3)]
bottoms += [aquifer_top - k for k in (1, 2, 3)]
bottoms += [(aquifer_top - 3.0) * (1 - k / 3) for k in (1, 2, 3)]
grid = mgu.structured_grid([1.0] * COLUMNS, [1.0], 0.0, 0.0)
layers = {
    connectivity: mgu.grid_layers(grid, model_top, bottoms, connectivity=connectivity)
    for connectivity in ("layered", "full")
}


def run(workspace, connectivity, xt3d):
    """The DISU data, whether each node is in the aquifer, and the expected
    and simulated heads, with the connectivity and XT3D if xt3d."""
    disu = layers[connectivity].disu
    x = grid.centers[disu.cells, 0]
    z = 0.5 * (disu.top + disu.bot)
    dip = np.radians(DIP)
    expected = -x * np.cos(dip) - z * np.sin(dip)
    aquifer = (disu.layers >= 3) & (disu.layers <= 5)
    edge = (disu.layers == 0) | (disu.layers == len(bottoms) - 1)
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
    flopy.mf6.ModflowGwfdisu(model, **layers[connectivity].disu_arguments())
    # XT3D takes the vertical offsets of the cell centers only with ANGLE2
    # and ANGLE3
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
        raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    return disu, aquifer, expected, model.output.head().get_data().ravel()


if __name__ == "__main__":
    workspace = Path(sys.argv[1])
    for connectivity in ("layered", "full"):
        for xt3d in (False, True):
            _, aquifer, expected, head = run(
                workspace / f"{connectivity}{int(xt3d)}", connectivity, xt3d
            )
            error = np.abs(head - expected)[aquifer].max()
            name = "XT3D" if xt3d else "standard"
            print(f"{connectivity}, {name}: largest aquifer head error {error:.3f} m")
