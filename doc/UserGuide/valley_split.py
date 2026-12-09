"""The example valley's model split into submodels by METIS for a parallel run
of MODFLOW 6.

The model of valley_model.py on the grid with the fault on cell faces, with
an HFB along the fault, run whole and as submodels joined by GWF-GWF
exchanges: split for balance alone, and split with each pair of cells across
the fault and the lake's cells kept in one submodel and the split kept out of
the cells far from the streams, lake, and wells. Run it with the workspace as
its argument.
"""

import sys
from pathlib import Path

import flopy
import mgu
import numpy as np
import valley
import valley_model

# the number of submodels, as for a run on that many processors
SUBMODELS = 12
# the fault's hydraulic characteristic, per day
FAULT_CHARACTERISTIC = 1e-4
# cells farther than this from a stream, the lake, or a well, in meters, are
# weighted against a cut, as where the heads converge slowly
FAR_DISTANCE = 600.0
FAR_WEIGHT = 100
# the most the heads of the split kept whole may differ from the whole
# model's, in meters
KEPT_TOLERANCE = 0.001


def build():
    """The grid with the fault on its faces, its layers, the cells of the
    streams, the lake, and the wells' screens, and the fault's cell pairs."""
    grid, layers, streams, lake, screens = valley_model.build(valley.face_mesh)
    pairs = mgu.barrier_pairs(grid, valley.FAULT)
    return grid, layers, streams, lake, screens, pairs


def far_weights(grid):
    """FAR_WEIGHT for each cell farther than FAR_DISTANCE from a stream, the
    lake, and every well, and 1 for the others."""
    distance = valley.distance_to_lines(
        grid.centers, [*valley.STREAMS, [*valley.LAKE, valley.LAKE[0]]]
    )
    for x, y in valley.WELLS:
        distance = np.minimum(distance, np.hypot(*(grid.centers - (x, y)).T))
    distance[valley.inside_polygon(grid.centers, valley.LAKE)] = 0.0
    return np.where(distance > FAR_DISTANCE, FAR_WEIGHT, 1)


def splits(layers, pairs, lake, grid):
    """The submodel of each cell split for balance alone, and split with the
    fault's pairs and the lake kept whole and the far cells weighted."""
    return {
        "balanced": layers.balanced_submodels(SUBMODELS),
        "kept": layers.balanced_submodels(
            SUBMODELS, together=[pairs, lake], weights=far_weights(grid)
        ),
    }


def add_stresses(model, layers, cells, streams, lake, screens, pairs):
    """The packages of valley_model.py for the cells of the whole grid that a
    model holds, cells[k] the whole grid's cell of its cell k, and an HFB
    between each pair of the fault in it."""
    local = {int(cell): k for k, cell in enumerate(cells)}
    top = layers.disv_arguments()["top"]
    flopy.mf6.ModflowGwfnpf(
        model,
        k=valley_model.CONDUCTIVITY,
        k33=valley_model.VERTICAL_CONDUCTIVITY,
    )
    flopy.mf6.ModflowGwfic(model, strt=float(np.mean(top)))
    flopy.mf6.ModflowGwfrcha(model, recharge=valley_model.RECHARGE)
    rivers = [
        [
            (0, local[cell]),
            top[local[cell]] - valley_model.STAGE_DEPTH,
            valley_model.STREAMBED_CONDUCTANCE * length,
            top[local[cell]] - valley_model.STAGE_DEPTH - valley_model.STREAMBED_DEPTH,
        ]
        for stream in streams
        for cell, length in zip(stream.cells, stream.lengths, strict=True)
        if cell in local
    ]
    if rivers:
        flopy.mf6.ModflowGwfriv(model, stress_period_data=rivers)
    stage = [
        [(0, local[cell]), valley_model.LAKE_STAGE] for cell in lake if cell in local
    ]
    if stage:
        flopy.mf6.ModflowGwfchd(model, stress_period_data=stage)
    wells = []
    for screen in screens:
        # a screen is in one column, so in one model
        if screen.cells[0] not in local:
            continue
        active = np.array(
            [
                layers.idomain[layer, local[cell]] > 0
                for layer, cell in zip(screen.layers, screen.cells, strict=True)
            ]
        )
        share = screen.lengths[active] / screen.lengths[active].sum()
        wells.extend(
            [(int(layer), local[cell]), -valley_model.PUMPING_RATE * fraction]
            for layer, cell, fraction in zip(
                screen.layers[active], screen.cells[active], share, strict=True
            )
        )
    if wells:
        flopy.mf6.ModflowGwfwel(model, stress_period_data=wells)
    barriers = [
        [(layer, local[first]), (layer, local[second]), FAULT_CHARACTERISTIC]
        for layer in range(len(layers.idomain))
        for first, second in pairs
        if first in local
        and second in local
        and layers.idomain[layer, local[first]] > 0
        and layers.idomain[layer, local[second]] > 0
    ]
    if barriers:
        flopy.mf6.ModflowGwfhfb(
            model, maxhfb=len(barriers), stress_period_data=barriers
        )


def run(workspace, layers, streams, lake, screens, pairs, models=None):
    """The steady heads of the layers, one row for each layer, as one model,
    or, given the submodel of each cell, as submodels joined by GWF-GWF
    exchanges; the fault's pairs split between submodels have no HFB."""
    simulation = flopy.mf6.MFSimulation(sim_ws=workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(simulation)
    flopy.mf6.ModflowIms(
        simulation,
        outer_dvclose=1e-8,
        inner_dvclose=1e-10,
        inner_maximum=500,
        linear_acceleration="bicgstab",
    )
    cell_count = len(layers.grid.cells)
    if models is None:
        submodels = None
        parts = [(layers, np.arange(cell_count))]
    else:
        submodels = layers.split(models)
        parts = list(zip(submodels.models, submodels.cells, strict=True))
    gwfs = []
    for number, (part, cells) in enumerate(parts):
        model = flopy.mf6.ModflowGwf(simulation, modelname=f"part{number}")
        flopy.mf6.ModflowGwfdisv(model, **part.disv_arguments())
        add_stresses(model, part, cells, streams, lake, screens, pairs)
        flopy.mf6.ModflowGwfoc(
            model, head_filerecord=f"part{number}.hds", saverecord=[("HEAD", "ALL")]
        )
        gwfs.append(model)
    for exchange in [] if submodels is None else submodels.exchanges:
        flopy.mf6.ModflowGwfgwf(
            simulation,
            exgtype="GWF6-GWF6",
            exgmnamea=f"part{exchange.first}",
            exgmnameb=f"part{exchange.second}",
            nexg=len(exchange.cl1),
            auxiliary=["ANGLDEGX"],
            exchangedata=exchange.exchangedata("disv"),
            filename=f"part{exchange.first}_{exchange.second}.gwfgwf",
        )
    simulation.write_simulation(silent=True)
    success, _ = simulation.run_simulation(silent=True)
    if not success:
        raise RuntimeError(f"MODFLOW 6 did not finish in {workspace}")
    heads = np.full((len(layers.idomain), cell_count), np.nan)
    for model, (part, cells) in zip(gwfs, parts, strict=True):
        part_heads = model.output.head().get_data().reshape(len(part.idomain), -1)
        heads[:, cells] = np.where(part.idomain > 0, part_heads, np.nan)
    return heads


def compare(workspace):
    """The heads of the whole model and of each split, and the splits."""
    grid, layers, streams, lake, screens, pairs = build()
    found = splits(layers, pairs, lake, grid)
    heads = {
        "whole": run(workspace / "whole", layers, streams, lake, screens, pairs.cells)
    }
    for name, models in found.items():
        heads[name] = run(
            workspace / name, layers, streams, lake, screens, pairs.cells, models
        )
    return grid, pairs.cells, lake, found, heads


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python valley_split.py <workspace>")
    grid, pairs, lake, found, heads = compare(Path(sys.argv[1]))
    for name, models in found.items():
        split = np.count_nonzero(models[pairs[:, 0]] != models[pairs[:, 1]])
        difference = np.nanmax(np.abs(heads[name] - heads["whole"]))
        print(
            f"{name}: {split} of {len(pairs)} fault pairs split, the lake in "
            f"{len(set(models[lake]))} submodels, largest head difference "
            f"{difference:.4f} m"
        )
