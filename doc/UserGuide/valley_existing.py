"""The example valley's grid read from the DISV file of an existing model,
given layers and ghost nodes, and split into submodels for a parallel run.

The valley's Voronoi grid and layers are written to MODFLOW 6 files, as an
existing model would be, and read back with FloPy. Run it with the
workspace as its argument.
"""

import sys
from pathlib import Path

import flopy
import mgu
import valley
import valley_model

# the largest tilt, as the sine of the angle, of the line between two cell
# centers from their face's normal at which the face needs no ghost node
TILT = 1e-4
# the number of submodels, as for a run on that many processors
SUBMODELS = 4


def write(workspace):
    """Write the valley's grid and layers to a MODFLOW 6 DISV file."""
    _, layers, _, _, _ = valley_model.build(valley.delaunay_refined)
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace)
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(simulation)
    model = flopy.mf6.ModflowGwf(simulation, modelname="valley")
    flopy.mf6.ModflowGwfdisv(model, **layers.disv_arguments())
    simulation.write_simulation(silent=True)


def read(workspace):
    """The grid of the model in the workspace, its layers with the default
    tilt and with a larger one within which faces need no ghost node, and its
    submodels."""
    simulation = flopy.mf6.MFSimulation.load(sim_ws=workspace, verbosity_level=0)
    model = simulation.get_model("valley")
    grid = mgu.grid_from_modelgrid(model.modelgrid)
    top = model.dis.top.array
    botm = model.dis.botm.array
    idomain = model.dis.idomain.array
    rounded = mgu.grid_layers(grid, top, botm, idomain)
    layers = mgu.grid_layers(grid, top, botm, idomain, ghost_node_tolerance=TILT)
    submodels = layers.balanced_submodels(SUBMODELS)
    return grid, rounded, layers, submodels


if __name__ == "__main__":
    workspace = Path(sys.argv[1])
    write(workspace)
    grid, rounded, layers, submodels = read(workspace)
    print(
        f"{len(grid.cells)} cells, "
        f"{len(rounded.ghost_nodes().cells)} ghost nodes from rounding, "
        f"{len(layers.ghost_nodes().cells)} with a tilt of {TILT}"
    )
