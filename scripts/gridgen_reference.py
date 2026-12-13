"""Write GRIDGEN's quadtree cells for the cases test_gridgen.py compares.

Runs GRIDGEN (the program named by the GRIDGEN environment variable, 1.1.00
or later) through FloPy's Gridgen on each case of CASES and writes each
grid's cells, as rectangles in GRIDGEN's order, to
test/python/gridgen_cells.json. Needs flopy, pyshp, and geopandas.
"""

import json
import os
import sys
import tempfile
from pathlib import Path

import flopy
import numpy as np
from flopy.utils.gridgen import Gridgen

REPOSITORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY / "test" / "python"))
from test_gridgen import CASES  # noqa: E402


def gridgen_cells(case, workspace):
    """The cells of GRIDGEN's quadtree for a case, as rectangles."""
    delr, delc = np.array(case["delr"]), np.array(case["delc"])
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace)
    flopy.mf6.ModflowTdis(simulation)
    model = flopy.mf6.ModflowGwf(simulation)
    flopy.mf6.ModflowGwfdis(
        model, nrow=len(delc), ncol=len(delr), delr=delr, delc=delc, top=1, botm=0
    )
    gridgen = Gridgen(
        model.modelgrid, model_ws=workspace, exe_name=os.environ["GRIDGEN"]
    )
    for kind, points, level in case["features"]:
        points = [tuple(point) for point in points]
        if kind == "polygon":
            shape = [[[*points, points[0]]]]
        elif kind == "line":
            shape = [points]
        else:
            shape = points
        gridgen.add_refinement_features(shape, kind, level, [0])
    gridgen.build(verbose=False)
    properties = gridgen.get_gridprops_disv()
    vertices = {v[0]: (v[1], v[2]) for v in properties["vertices"]}
    cells = []
    for cell in properties["cell2d"]:
        xy = np.array([vertices[i] for i in cell[4:]])
        cells.append([*xy.min(axis=0).tolist(), *xy.max(axis=0).tolist()])
    return cells


def main():
    reference = {}
    for name, case in CASES.items():
        with tempfile.TemporaryDirectory() as workspace:
            reference[name] = gridgen_cells(case, workspace)
        print(f"{name}: {len(reference[name])} cells")
    path = REPOSITORY / "test" / "python" / "gridgen_cells.json"
    # one cell to a line
    text = ",\n".join(
        f"{json.dumps(name)}: [\n" + ",\n".join(json.dumps(c) for c in cells) + "\n]"
        for name, cells in reference.items()
    )
    path.write_text("{\n" + text + "\n}\n")


if __name__ == "__main__":
    main()
