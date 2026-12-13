"""
Tests quadtree grids against GRIDGEN's.

The active cells GRIDGEN 1.1.00 gives for each case, as rectangles in its
order, are in gridgen_cells.json, written by scripts/gridgen_reference.py.
The cases leave out lines ending exactly on a cell's side or corner where
GRIDGEN's result depends on rounding; those it gets the same way are in.

Cases:
  - test_matches_gridgen : points, polygons, and lines at levels 1 to 4,
                           with no domain, give GRIDGEN's cells in its order.
  - test_differences     : GRIDGEN refines a cell a line only touches at its
                           end, and keeps and splits more cells by a domain.
"""

import json
from pathlib import Path

import mgu
import numpy as np
import pytest

TEN = [10.0] * 4
UNEVEN = {
    "delr": [100.0, 60.0, 40.0, 40.0, 60.0, 100.0],
    "delc": [80.0, 50.0, 50.0, 80.0],
}
SQUARE = {"delr": [40.0] * 10, "delc": [40.0] * 10}
STREAM = [(391.3, 361.7), (301.3, 251.7), (281.3, 121.7), (241.3, 41.7)]


def line(points, level=1):
    return {"delr": TEN, "delc": TEN, "features": [("line", points, level)]}


CASES = {
    "point at level 3": {**SQUARE, "features": [("point", [(80.0, 300.0)], 3)]},
    "points at three levels": {
        "delr": [64.0] * 8,
        "delc": [64.0] * 8,
        "features": [
            ("point", [(30.0, 30.0)], 4),
            ("point", [(400.0, 400.0)], 2),
            ("point", [(256.0, 256.0)], 3),
        ],
    },
    "polygon at level 2": {
        "delr": [50.0] * 8,
        "delc": [50.0] * 8,
        "features": [
            (
                "polygon",
                [(110.0, 90.0), (290.0, 120.0), (240.0, 310.0), (90.0, 260.0)],
                2,
            )
        ],
    },
    "polygon on cell sides": {
        "delr": TEN,
        "delc": TEN,
        "features": [
            ("polygon", [(10.0, 10.0), (20.0, 10.0), (20.0, 20.0), (10.0, 20.0)], 1)
        ],
    },
    "line on uneven spacing at level 4": {
        **UNEVEN,
        "features": [("line", [(10.3, 20.7), (389.1, 239.3)], 4)],
    },
    "well, stream, and fault": {
        **SQUARE,
        "features": [
            ("point", [(80.0, 300.0)], 3),
            ("line", STREAM, 2),
            ("line", [(40.7, 50.3), (110.0, 130.0)], 2),
        ],
    },
    "lines along sides at level 3": {
        "delr": [40.0] * 6,
        "delc": [40.0] * 6,
        "features": [
            ("line", [(40.0, 0.0), (40.0, 240.0)], 3),
            ("line", [(0.0, 120.0), (240.0, 120.0)], 3),
        ],
    },
    "line along a side and one through corners": {
        "delr": [40.0] * 6,
        "delc": [40.0] * 6,
        "features": [
            ("line", [(40.0, 0.0), (40.0, 240.0)], 2),
            ("line", [(81.3, 81.3), (158.7, 158.7)], 2),
        ],
    },
    "line crossing cells": line([(15.0, 15.0), (25.0, 16.0)]),
    "line along a side": line([(20.0, 5.0), (20.0, 35.0)]),
    "line ending on a side": line([(5.0, 15.0), (20.0, 15.0)]),
    "line starting at a corner": line([(20.0, 20.0), (25.0, 26.0)]),
    "line through a corner": line([(15.0, 15.0), (25.0, 25.0)]),
    "line touching a corner": line([(10.0, 30.0), (20.0, 20.0)]),
    "line bending at a corner": line([(15.0, 15.0), (20.0, 20.0), (25.0, 25.0)]),
    "line ending inside a cell": line([(12.0, 12.0), (17.0, 18.0)]),
}


DIFFERENT_CASES = {
    "line from corner to corner": line([(10.0, 10.0), (30.0, 30.0)]),
    "domain: square": {
        "delr": [10.0] * 8,
        "delc": [10.0] * 8,
        "features": [("point", [(75.0, 75.0)], 3)],
        "domain": [(0.0, 0.0), (50.0, 0.0), (50.0, 50.0), (0.0, 50.0)],
    },
    "domain: point outside a triangle": {
        "delr": [10.0] * 8,
        "delc": [10.0] * 8,
        "features": [("point", [(45.0, 38.0)], 3)],
        "domain": [(0.0, 0.0), (80.0, 0.0), (0.0, 80.0)],
    },
}


def rectangles(grid):
    """Each cell's west, south, east, and north sides."""
    vertices = np.asarray(grid.vertices)
    return [[*vertices[c].min(axis=0), *vertices[c].max(axis=0)] for c in grid.cells]


@pytest.mark.parametrize("name", list(CASES))
def test_matches_gridgen(name):
    reference = json.loads((Path(__file__).parent / "gridgen_cells.json").read_text())
    case = CASES[name]
    grid = mgu.quadtree_grid(case["delr"], case["delc"], features=case["features"])
    np.testing.assert_allclose(rectangles(grid), reference[name], atol=1e-9)


def test_differences():
    reference = json.loads((Path(__file__).parent / "gridgen_cells.json").read_text())
    cells = {}
    for name, case in DIFFERENT_CASES.items():
        grid = mgu.quadtree_grid(
            case["delr"],
            case["delc"],
            features=case["features"],
            domain=case.get("domain"),
        )
        cells[name] = (
            {tuple(c) for c in np.round(rectangles(grid), 9)},
            {tuple(c) for c in np.round(reference[name], 9)},
        )
    # the line refines the squares it crosses and the four at (20, 20) it
    # passes through; GRIDGEN also splits squares it only touches at an end
    ours, theirs = cells["line from corner to corner"]
    assert len(ours) == 28 and len(theirs) == 34
    # the squares below (10, 10) and above (30, 30), touched at the ends only
    assert ours - theirs == {(10.0, 0.0, 20.0, 10.0), (20.0, 30.0, 30.0, 40.0)}
    # the 25 squares inside here; GRIDGEN adds the 10 that touch it along
    # its north and east sides, not the one at its corner
    ours, theirs = cells["domain: square"]
    assert len(ours) == 25 and ours < theirs
    assert all(c[1] == 50.0 or c[0] == 50.0 for c in theirs - ours)
    assert len(theirs - ours) == 10
    # GRIDGEN splits a square inside the triangle, toward the point outside
    ours, theirs = cells["domain: point outside a triangle"]
    assert (30.0, 30.0, 40.0, 40.0) in ours
    assert (30.0, 30.0, 35.0, 35.0) in theirs
