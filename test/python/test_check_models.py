"""
Tests that MODFLOW 6, MODFLOW-USG, and MODFLOW-USG-Transport give the exact
head on modflow-grid-utils' grids, for each program installed.

The cells on the domain's boundaries are fixed at a head linear in x and y
(model_checks.py), which a grid whose flow is calculated correctly gives in
every other cell. The domains are a square, one with a hole, and one with a
polygon and a line inside it.

Cases:
  - test_case          : the Voronoi grid and the acute lattice's triangles on
                         circumcenters give the exact head, and in MODFLOW 6
                         the exact specific discharge, in DISV and DISU; the
                         triangles on centroids miss it without correction
                         and give it with ghost nodes, in every program; so do
                         four layers whose triangles are split toward the
                         middle, or of Voronoi grids, with a head linear in z
                         too, in DISU, with vertical ghost nodes, and with the
                         second layer pinched out to pass flow through, in
                         MODFLOW 6; and rectangles merged with finer triangles
                         give it with ghost nodes, in MODFLOW 6.
  - test_xt3d          : with XT3D, the triangles on centroids, and the
                         rectangles merged with triangles, are closer to the
                         exact head than without correction, in DISV and
                         DISU.
"""

import shutil

import model_checks as mc
import pytest

pytest.importorskip("flopy")

CASES = [case for case in mc.cases() if case.expected != "approximate"]


@pytest.mark.parametrize("case", CASES, ids=[case.name for case in CASES])
def test_case(case, tmp_path):
    if shutil.which(case.program) is None:
        pytest.skip(f"{case.program} is not installed")
    result = mc.run_case(case, tmp_path)
    assert mc.failure(case, result) is None


@pytest.mark.parametrize("discretization", ["disv", "disu"])
@pytest.mark.parametrize(
    ("kind", "geometry"),
    [("centroid", geometry) for geometry in mc.GEOMETRIES] + [("merged", "plain")],
)
def test_xt3d(kind, geometry, discretization, tmp_path):
    if shutil.which("mf6") is None:
        pytest.skip("mf6 is not installed")
    cases = {
        correction: mc.Case(kind, geometry, correction, "mf6", discretization)
        for correction in ("none", "xt3d")
    }
    results = {
        correction: mc.run_case(case, tmp_path / correction)
        for correction, case in cases.items()
    }
    reason = mc.failure(cases["xt3d"], results["xt3d"], results["none"].head_error)
    assert reason is None
