"""
Tests the modflow-grid-utils program.

The program is named by the MGU_PROGRAM environment variable,
which meson test sets; each test runs it and checks its output and exit
status.

Cases:
  - test_help          : -h and --help print the usage and exit 0.
  - test_version       : --version prints the modflow-grid-utils and Triangle
                         versions and exits 0.
  - test_license       : --license prints CC0, Triangle's terms, and
                         shapelib's MIT license, and exits 0.
  - test_usage_errors  : no arguments, an unknown option or command,
                         arguments after --version or --license, and check
                         without one base or with an unknown option exit 2
                         with a message.
  - test_check_help    : check -h and --help print the command's usage and
                         exit 0.
  - test_check         : a valid mesh, with and without neighbors, exits 0.
  - test_check_numbered_from_zero : a mesh numbered from 0, with comments and
                         CRLF line ends, exits 0.
  - test_check_errors  : a clockwise triangle, a wrong neighbor, a corner out
                         of range, a neighbor file for another mesh, no
                         triangles, and a bad line exit 1 with the reason.
  - test_check_missing_file : a missing file exits 1 with the reason.
  - test_generate      : a closed box with a square hole, given in a .poly
                         file numbered from 1, meshes to its area within the
                         maximum area, and check accepts the mesh.
  - test_generate_options : -s, -D, -m, and -o mesh to the same area, -s adds
                         points, and a .poly without vertices, numbered from
                         0, takes them from the .node file.
  - test_refine        : a generated mesh refines by an .area file and a
                         maximum area to x.2 within the limits, keeping its
                         area, and reports angles over a maximum angle; -F
                         and -c refine by a field of a value at each vertex,
                         and need each other and one value for each vertex.
  - test_improve_voronoi : voronoi smoothing on two threads reports the mean
                         centroid offset falling.
  - test_improve_keeps_points : generate, refine, and improve keep a point
                         feature of the .poly file in place, through the
                         marker each writes.
  - test_improve_command : a refined mesh improves toward 90 degrees to x.3,
                         keeping its area and a vertex marked in the .node
                         file, and reports angles over 90 degrees.
  - test_disv          : a conforming Delaunay mesh of the box writes a
                         Voronoi DISV grid with a cell per vertex covering
                         the box, and a .cells file; the triangle grids have
                         a cell per triangle.
  - test_disv_boundary_nodes : a mesh with an obtuse triangle on the boundary
                         is an error for disv, and with -B writes DISV and
                         DISU grids that cover it, with the vertex opposite
                         that edge moved onto it.
  - test_disv_cells    : a mesh numbered from 0 with triangle attributes writes
                         each cell's vertex or triangle from 0 and its
                         attributes to the .cells file.
  - test_disv_ignores_poly : disv reads only the .node and .ele files, so a
                         .poly file with its own vertices beside them does
                         not stop it.
  - test_disv_errors   : a mesh that is not Delaunay, and a top below the
                         bottom, exit 1 with the reason.
  - test_disv_layers   : three layers, with a top from a file of the mesh's
                         vertices, a bottom and idomain from files of the
                         cells, and a minimum thickness, write their arrays,
                         with pass-through and inactive cells, to the DISV file.
  - test_quality       : the quality of the box's Voronoi grid is perpendicular
                         and a triangle grid's on centroids is not; -o writes
                         a row for each cell, and a bad grid is a usage error.
  - test_disu_split    : -s splits the second layer's triangles; the DISU
                         file has a node for each cell of both layers, the
                         .nodes file each node's layer, cell, and grid cell,
                         and -n writes vertical ghost nodes; with -m, a thin
                         layer passes flow through; -s for some layers or on
                         a Voronoi grid is an error;
                         -L layers the Voronoi grids of meshes, with no ghost
                         nodes for a grid over itself, and only with -g
                         voronoi and without -s.
  - test_geojson_vtk   : -J and -K write the grid's cells as GeoJSON and the
                         active cells as VTK prisms, and with -s one GeoJSON
                         file for each layer.
  - test_disu          : the same layers write a MODFLOW 6 DISU file with a
                         node for each active cell, each row starting with the
                         node, a .nodes file of each node's layer and cell,
                         and a MODFLOW-USG DISU file.
  - test_disu_full_connectivity : --connectivity full writes IHC 2, and IVC 2
                         and the overlap area for MODFLOW-USG, and -P exchanges
                         the staggered connections; misuse exits 2.
  - test_disu_errors   : a file with the wrong number of values or a word, an
                         idomain that is not a whole number, and a MODFLOW-USG
                         layer with no active cells exit 1 with the reason.
  - test_split_shapefile : -P with a shapefile of two polygons puts each
                         cell in the submodel of the record whose polygon
                         holds it; a cell in no polygon, a record with a
                         hole, or one that holds no cell exits 1.
  - test_split_metis   : disv -M 2 and disu -M 2 put each cell in one of
                         two submodels joined by an exchange (skipped
                         without METIS).
  - test_split_metis_together : disv -M 3 with a fault and a lake from
                         --together and --split-weights keeps the lake's
                         cells in one submodel and the weights change the
                         split; a polygon holding no cell center, a line
                         through a center, either option without -M, or a
                         weight below 1, is an error.
  - test_split_metis_together_shapefile : a shapefile lake with an island
                         and a pond on the island, its own record, keeps the
                         lake's ring and the pond each in one submodel, and
                         a lake around a large island fits in one of two
                         submodels, the island left out; a point record is an error.
  - test_split_padded  : disv -g centroid -P -n and disu -P with ten submodels
                         pad the numbers in the names of every submodel and
                         exchange file, and in the GNC file named in each
                         exchange.
  - test_split_errors  : -P with -f usg, -s, or -L, or with no file, -M of
                         under 2 or not a number, -M with -P, or -M with
                         -f usg exits 2;
                         a file of the wrong length, a submodel numbered 0
                         or above the cell count, or a number with no
                         cells, exits 1 with the reason.
  - test_rectangles    : disv and disu with --delr and --delc write a grid of
                         rectangles with no mesh, each cell's row and column
                         in .cells; --domain, a file of points or a
                         shapefile of one polygon, keeps the rectangles
                         centered in it, and --clip cuts them to it; a file
                         of one value for each rectangle gives the layers;
                         cells, layer-cells, and quality find the cells of a
                         point and a line, a point's layer, and the quality.
  - test_dis           : dis writes graded rows and columns that fill the
                         extent, a north-running river refining columns only;
                         IDOMAIN 0 outside the domain and in a hole; and DIS
                         submodels over the rows and columns of their cells,
                         with (layer, row, column) cellids in the exchange;
                         ten submodels' file names padded to two digits.
  - test_rotated       : dis --angle writes ANGROT with the same IDOMAIN as
                         the grid unturned, its submodels' origins and a
                         graded grid's origin turned into place, and
                         exchange angles from the submodels' axes; disv
                         --angle writes the quadtree's vertices turned, with
                         no ANGROT.
  - test_quadtree      : disv and disu with --quadtree-points and
                         --quadtree-lines at levels split the cells there,
                         write each cell's level to .cells and ghost nodes
                         with -n, and take a top for each rectangle and
                         features from shapefiles; disu with
                         --quadtree-layers gives each layer its own grid, a
                         level apart vertically, with ghost nodes and each
                         layer's .cells, and with a domain cut alike in every
                         layer, an idomain for each rectangle, MODFLOW-USG,
                         and a hole; a bottom file that fits another layer
                         exits 1 naming the layer; disv with it, a reversed
                         or malformed range, or no file after it exits 2,
                         and a range past the layers exits 1; dis with a
                         quadtree exits 2, and a shapefile with no lines for
                         --quadtree-lines exits 1.
  - test_rectangle_errors : --delr without --delc, a malformed width,
                         --clip without --domain or out of range, or with -g,
                         -s, -L, or cells -m, dis with no grid, with --clip,
                         with --delr and --smallest, graded spacing with no
                         extent or the largest below the smallest, --hole
                         without --domain, or --refine-points with --delr
                         exits 2; a domain crossing a cell twice, or a layer
                         file of the wrong length, exits 1; a shapefile of
                         two polygons is one domain, and a polygon's hole is
                         left out.
  - test_ghost_nodes   : disv and disu with -n write no GNC file for a Voronoi
                         grid; for a triangle grid on centroids, a MODFLOW 6
                         GNC file of active cells, the same ghost nodes as
                         DISU nodes, and the same as MODFLOW-USG data.
  - test_hybrid_grid   : disv -g hybrid with the hole's marker writes a
                         Voronoi cell for each vertex of the hole, marks the
                         cells file's Voronoi cells 1 and triangle cells 0,
                         and writes ghost nodes with -n; -g hybrid without
                         -V, -V without it, and a negative -d exit 2.
  - test_cells         : a line across the box and the box's boundary print
                         their cells, numbered from 1, whose lengths sum to
                         the line's length in the box and to the boundary's,
                         and points print their cells, 0 outside the box,
                         with a warning;
                         with -s, the boundary's cells are marked not shared,
                         and an edge two triangles share is in both, shared.
  - test_cells_errors  : a bad line file and a marker no segment has exit 1
                         with the reason.
  - test_layer_cells   : with the layers of test_disv_layers, a well through
                         a column prints a part in each layer, with its DISU
                         node from the .nodes file, and the thickness of
                         each layer as its length; points print their layer, cell, and
                         node, 0 for an inactive cell and 0 0 0 outside.
  - test_layer_cells_errors : a line file without z exits 1 with the reason,
                         and both -l and -p, or neither, exit 2.
  - test_layer_cells_shapefile : a shapefile's lines and points with z print
                         as the same coordinates do from a file; one without
                         z exits 1 (skipped without geopandas).
  - test_generate_shapefiles : polygons with a hole, a line, regions, and
                         wells in shapefiles, with values from fields and
                         numbers for the next shapefile only, mesh as the
                         Python module meshes the same features; cells reads
                         a shapefile's lines and points; a missing field, a
                         marker that is not whole, and a shapefile with no
                         lines exit 1 (skipped without geopandas).
  - test_generate_errors : a bad option value is a usage error (2), and a
                         boundary not closed and a missing file are errors
                         (1).
  - test_negative_markers : segments marked -2 select by cells -m -2 and
                         disv -g hybrid -V -2.
  - test_hybrid_no_marker : a hybrid grid's marker that no segment has exits
                         1 naming the marker.
  - test_disu_layer_meshes_base : disu -L does not read <base>, which only
                         names the output.
  - test_output_same_file : refine -o naming the input in another case, where
                         the file system ignores case, exits 2 and leaves
                         the input; quality -o <base> writes <base>.quality.
  - test_number_names  : a top file named inf is read as a file, not refused
                         as a number that is not finite.
  - test_guide_commands : the guide's commands, with valley.py's values, give
                         the valley's mesh, grid, cells, layers, and the cells
                         of a well's screen from the files valley_files.py
                         writes.
"""

import itertools
import math
import os
import re
import runpy
import subprocess
import sys
from pathlib import Path

import pytest

PROGRAM = os.environ.get("MGU_PROGRAM", "")

# the unit square in two triangles, numbered from 1
SQUARE_NODE = "4 2 0 0\n1 0 0\n2 1 0\n3 1 1\n4 0 1\n"
SQUARE_ELE = "2 3 0\n1 1 2 3\n2 1 3 4\n"
SQUARE_NEIGH = "2 3\n1 -1 2 -1\n2 -1 -1 1\n"


def run(*arguments):
    """Run the program and return its exit status, output, and errors."""
    result = subprocess.run(
        [PROGRAM, *arguments], capture_output=True, text=True, check=False
    )
    return result.returncode, result.stdout, result.stderr


def write_mesh(directory, node=SQUARE_NODE, ele=SQUARE_ELE, neigh=None):
    """Write a mesh's files and return their base name."""
    base = directory / "square"
    # newline="" writes the line ends as given, on Windows too
    (directory / "square.node").write_text(node, newline="")
    (directory / "square.ele").write_text(ele, newline="")
    if neigh is not None:
        (directory / "square.neigh").write_text(neigh, newline="")
    return str(base)


@pytest.mark.parametrize("option", ["-h", "--help"])
def test_help(option):
    status, output, _ = run(option)
    assert status == 0
    assert output.startswith("usage: mgu <command>")
    assert "check" in output


def test_version():
    status, output, _ = run("--version")
    assert status == 0
    lines = output.splitlines()
    assert lines[0].startswith("modflow-grid-utils ")
    assert lines[1].startswith("Triangle 1.6 (MODFLOW-ORG/triangle 1.6.")


def test_license():
    status, output, _ = run("--license")
    assert status == 0
    assert "CC0 1.0" in output
    assert "Jonathan Richard Shewchuk" in output
    assert "commercial system" in output
    # shapelib's license, as LICENSE-shapelib has it
    shapelib = Path(__file__).resolve().parents[2] / "LICENSE-shapelib"
    assert shapelib.read_text().strip() in output


@pytest.mark.parametrize(
    "arguments, reason",
    [
        ((), "give a command or an option"),
        (("generate", "-a", "big", "box"), 'generate: -a needs a number, not "big"'),
        (("generate", "box", "-o"), "generate: -o needs a value"),
        (("generate",), "generate: give one <base>"),
        (("refine", "-n", "1.5", "box"), "refine: -n needs a whole number, not 1.5"),
        (("refine",), "refine: give one <base>"),
        (
            ("improve", "-s", "other", "box"),
            "improve: the smoothing must be laplacian, centroidal, or voronoi, "
            "not other",
        ),
        (
            ("refine", "--conforming-delaunay=yes", "box"),
            "refine: --conforming-delaunay takes no value",
        ),
        (
            ("generate", "-o", "box", "box"),
            "generate: the output would replace the input; give another -o",
        ),
        (("--bogus",), "unknown option --bogus"),
        (("bogus",), "unknown command bogus"),
        (("--version", "extra"), "--version takes no arguments"),
        (("--license", "extra"), "--license takes no arguments"),
        (
            ("disv", "-g", "other", "box"),
            "disv: the grid must be voronoi, centroid, circumcenter, or hybrid, "
            "not other",
        ),
        (
            ("disv", "-i", "1", "-i", "1", "box"),
            "disv: give -i once for each layer, 1, not 2 times",
        ),
        (
            ("disv", "-m", "-1", "box"),
            "disv: the minimum thickness (-1) must not be negative",
        ),
        (("disv",), "disv: give one <base>"),
        (
            ("disv", "-g", "centroid", "-B", "box"),
            "disv: -B is for a Voronoi grid (-g voronoi)",
        ),
        (
            ("disu", "-f", "mf2005", "box"),
            "disu: the format must be mf6 or usg, not mf2005",
        ),
        (("disu", "-b", "0", "box", "box"), "disu: give one <base>"),
        (("cells", "box"), "cells: give one of -l, -p, and -m"),
        (("cells", "-l", "x", "-m", "1", "box"), "cells: give one of -l, -p, and -m"),
        (("cells", "-m", "1.5", "box"), "cells: -m needs a whole number, not 1.5"),
        (("cells", "-s", "-p", "x", "box"), "cells: -s is for -l and -m"),
        (("check",), "check: give one <base>"),
        (("check", "one", "two"), "check: give one <base>"),
        (("check", "--bogus", "base"), "check: unknown option --bogus"),
    ],
)
def test_usage_errors(arguments, reason):
    status, output, errors = run(*arguments)
    assert status == 2
    assert output == ""
    assert errors.startswith(f"mgu: {reason}\n")
    assert "mgu -h" in errors


@pytest.mark.parametrize("option", ["-h", "--help"])
def test_check_help(option):
    status, output, _ = run("check", option)
    assert status == 0
    assert output.startswith("usage: mgu check")


def test_check(tmp_path):
    base = write_mesh(tmp_path)
    status, output, _ = run("check", base)
    assert status == 0
    assert output == f"{base}: 4 vertices and 2 triangles; the mesh is valid\n"
    base = write_mesh(tmp_path, neigh=SQUARE_NEIGH)
    status, output, _ = run("check", base)
    assert status == 0
    assert "with neighbors" in output


def test_check_numbered_from_zero(tmp_path):
    node = (
        "# the unit square\r\n4 2 0 0\r\n0 0 0\r\n1 1 0  # corner\r\n2 1 1\r\n3 0 1\r\n"
    )
    ele = "2 3 0\r\n0 0 1 2\r\n1 0 2 3\r\n"
    neigh = "2 3\r\n0 -1 1 -1\r\n1 -1 -1 0\r\n"
    base = write_mesh(tmp_path, node=node, ele=ele, neigh=neigh)
    status, output, _ = run("check", base)
    assert status == 0
    assert output.endswith("2 triangles, with neighbors; the mesh is valid\n")


@pytest.mark.parametrize(
    "files, reason",
    [
        (
            {"ele": "2 3 0\n1 1 3 2\n2 1 3 4\n"},
            "triangle 0 is not counterclockwise",
        ),
        (
            {"neigh": "2 3\n1 -1 -1 -1\n2 -1 -1 1\n"},
            "triangle 0 has neighbor -1 opposite corner 1",
        ),
        ({"node": "4 2 0 0\n1 0 0\n2 1 zero\n"}, "square.node line 3"),
        ({"ele": "1 3 0\n1 1 2 5\n"}, "square.ele line 2: a triangle corner"),
        ({"neigh": "1 3\n1 -1 -1 -1\n"}, "the file has 1 triangles, but the mesh"),
        ({"ele": "0 3 0\n"}, "square.ele has no triangles"),
    ],
)
def test_check_errors(tmp_path, files, reason):
    base = write_mesh(tmp_path, **files)
    status, output, errors = run("check", base)
    assert status == 1
    assert output == ""
    assert errors.startswith("mgu: error: ")
    assert reason in errors


def test_check_missing_file(tmp_path):
    status, _, errors = run("check", str(tmp_path / "missing"))
    assert status == 1
    assert "cannot open" in errors


# a 3 by 3 box with a 1 by 1 square hole, numbered from 1
BOX_POLY = """8 2 0 1
1 0 0 0
2 3 0 0
3 3 3 0
4 0 3 0
5 1 1 0
6 2 1 0
7 2 2 0
8 1 2 0
8 1
1 1 2 1
2 2 3 1
3 3 4 1
4 4 1 1
5 5 6 2
6 6 7 2
7 7 8 2
8 8 5 2
1
1 1.5 1.5
"""


def read_mesh_area(base, first_number):
    """The total area and largest triangle of a mesh's .node and .ele files."""
    node = [line.split() for line in open(f"{base}.node") if line.strip()]
    ele = [line.split() for line in open(f"{base}.ele") if line.strip()]
    first = int(node[1][0])
    xy = {int(row[0]): (float(row[1]), float(row[2])) for row in node[1:]}
    area = 0.0
    largest = 0.0
    for row in ele[1:]:
        (ax, ay), (bx, by), (cx, cy) = (xy[int(v)] for v in row[1:4])
        triangle = 0.5 * ((bx - ax) * (cy - ay) - (cx - ax) * (by - ay))
        area += triangle
        largest = max(largest, triangle)
    assert first == first_number
    return area, largest


def test_generate(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    status, output, _ = run("generate", "-a", "0.1", "--minimum-angle=25", base)
    assert status == 0
    assert output.startswith(f"{base}.1: ")
    area, largest = read_mesh_area(f"{base}.1", 1)
    assert area == pytest.approx(8.0)
    assert largest <= 0.1 + 1e-12
    status, output, _ = run("check", f"{base}.1")
    assert status == 0
    assert output.endswith("with neighbors; the mesh is valid\n")


def test_generate_errors(tmp_path):
    open_box = BOX_POLY.replace("8 1\n1 1 2 1\n2 2 3 1\n3 3 4 1\n4 4 1 1\n", "4 1\n")
    (tmp_path / "open.poly").write_text(open_box)
    status, _, errors = run("generate", str(tmp_path / "open"))
    assert status == 1
    assert "the mesh has no triangles" in errors
    status, _, errors = run("generate", str(tmp_path / "missing"))
    assert status == 1
    assert "cannot open" in errors


def vertex_count(base):
    """The number of vertices in a .node file."""
    return int(open(f"{base}.node").readline().split()[0])


def test_generate_options(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", base)[0] == 0
    plain = vertex_count(f"{base}.1")
    out = str(tmp_path / "spaced")
    status, output, _ = run(
        "generate", "-s", "0.25", "-D", "-m", "1e-9", "-o", out, base
    )
    assert status == 0
    assert output.startswith(f"{out}: ")
    assert vertex_count(out) > plain
    assert read_mesh_area(out, 1)[0] == pytest.approx(8.0)

    # the vertices in a .node file, numbered from 0
    node = "4 2 0 0\n0 0 0\n1 2 0\n2 2 2\n3 0 2\n"
    poly = "0 2 0 0\n4 0\n0 0 1\n1 1 2\n2 2 3\n3 3 0\n0\n"
    (tmp_path / "zero.node").write_text(node)
    (tmp_path / "zero.poly").write_text(poly)
    status, _, _ = run("generate", "-a", "0.5", str(tmp_path / "zero"))
    assert status == 0
    area, largest = read_mesh_area(str(tmp_path / "zero.1"), 0)
    assert area == pytest.approx(4.0)
    assert largest <= 0.5 + 1e-12


def read_triangles(base):
    """The corners of each triangle in a mesh's .node and .ele files."""
    node = [line.split() for line in open(f"{base}.node") if line.strip()]
    ele = [line.split() for line in open(f"{base}.ele") if line.strip()]
    xy = {int(row[0]): (float(row[1]), float(row[2])) for row in node[1:]}
    return [tuple(xy[int(v)] for v in row[1:4]) for row in ele[1:]]


def largest_angle(corners):
    """The largest angle of a triangle in degrees."""
    largest = 0.0
    for index in range(3):
        (ax, ay), (bx, by), (cx, cy) = (corners[(index + k) % 3] for k in range(3))
        ux, uy, vx, vy = bx - ax, by - ay, cx - ax, cy - ay
        angle = math.degrees(math.atan2(abs(ux * vy - uy * vx), ux * vx + uy * vy))
        largest = max(largest, angle)
    return largest


def test_refine(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-q", "30", base)[0] == 0
    original = read_triangles(f"{base}.1")
    limits = "".join(
        f"{t + 1} {0.01 if t == 0 else -1}\n" for t in range(len(original))
    )
    (tmp_path / "box.1.area").write_text(f"{len(original)}\n{limits}")
    status, output, _ = run("refine", "-a", "0.2", "-A", "100", f"{base}.1")
    assert status == 0
    assert output.startswith(f"{base}.2: ")
    # the reported count is that of the written mesh
    reported = int(output.rsplit("; ", 1)[1].split()[0])
    assert reported == sum(
        largest_angle(corners) > 100.0 for corners in read_triangles(f"{base}.2")
    )
    area, largest = read_mesh_area(f"{base}.2", 1)
    assert area == pytest.approx(8.0)
    assert largest <= 0.2 + 1e-12
    # the .area file's limit refines further than -a alone; Triangle spreads
    # a limit across the edges it flips, so it is not exact per triangle
    for suffix in ("node", "ele", "poly"):
        text = (tmp_path / f"box.1.{suffix}").read_text()
        (tmp_path / f"plain.{suffix}").write_text(text)
    assert run("refine", "-a", "0.2", str(tmp_path / "plain"))[0] == 0
    assert len(read_triangles(f"{base}.2")) > len(
        read_triangles(str(tmp_path / "plain.1"))
    )
    status, output, _ = run("check", f"{base}.2")
    assert status == 0

    # a field steep at the west end refines there
    with open(f"{base}.1.node") as node_file:
        rows = [line.split() for line in node_file][1:]
    x = [float(row[1]) for row in rows if row and row[0] != "#"]
    (tmp_path / "field.txt").write_text("\n".join(f"{1.0 / (0.2 + v)}" for v in x))
    field_options = ["-F", str(tmp_path / "field.txt"), "-c", "0.2"]
    status, _, errors = run("refine", *field_options, "-o", f"{base}.f", f"{base}.1")
    assert status == 0, errors
    refined = read_triangles(f"{base}.f")
    assert len(refined) > len(original)
    # more of them at the steep west end
    centers = [sum(corner[0] for corner in t) / 3.0 for t in refined]
    assert sum(c < 1.0 for c in centers) > sum(c > 3.0 for c in centers)
    status, _, errors = run("refine", "-F", str(tmp_path / "field.txt"), f"{base}.1")
    assert status == 2
    assert "give -F and -c together" in errors
    status, _, errors = run("refine", *field_options[:2], "-c", "0", f"{base}.1")
    assert status == 2
    assert "the change (0) must be over 0" in errors
    # a smallest area keeps the triangles at the steep end from being split
    # as far
    status, _, errors = run(
        "refine", *field_options, "-m", "0.05", "-o", f"{base}.m", f"{base}.1"
    )
    assert status == 0, errors
    assert len(read_triangles(f"{base}.m")) < len(refined)
    status, _, errors = run("refine", "-m", "0.05", f"{base}.1")
    assert status == 2
    assert "-m is for refining by a field (-F)" in errors
    (tmp_path / "short.txt").write_text("1 2")
    status, _, errors = run(
        "refine", "-F", str(tmp_path / "short.txt"), "-c", "1", f"{base}.1"
    )
    assert status == 1
    assert "short.txt has 2 values, but the mesh has" in errors


def test_improve_command(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-q", "30", "-a", "0.1", base)[0] == 0
    assert run("refine", "-q", "30", "-A", "100", f"{base}.1")[0] == 0
    # mark an interior vertex to keep in place
    lines = open(f"{base}.2.node").read().splitlines()
    header = lines[0].split()
    count = int(header[0])
    rows = [line.split() for line in lines[1 : count + 1]]
    interior = next(
        i
        for i, row in enumerate(rows)
        if 0.2 < float(row[1]) < 0.8 and 0.2 < float(row[2]) < 0.8
    )
    marked = [f"{count} 2 0 1"] + [
        " ".join([*row[:3], "7" if i == interior else "0"])
        for i, row in enumerate(rows)
    ]
    (tmp_path / "box.2.node").write_text("\n".join(marked) + "\n")
    status, output, _ = run(
        "improve", "-A", "90", "--smoothing", "centroidal", f"{base}.2"
    )
    assert status == 0
    assert output.startswith(f"{base}.3: ")
    assert output.endswith(" with an angle over 90 degrees\n")
    assert read_mesh_area(f"{base}.3", 1)[0] == pytest.approx(8.0)
    improved = open(f"{base}.3.node").read().splitlines()[interior + 1].split()
    assert improved[1:3] == rows[interior][1:3]
    assert run("check", f"{base}.3")[0] == 0


def test_improve_voronoi(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-D", "-q", "30", "-a", "0.01", base)[0] == 0
    status, output, _ = run(
        "improve", "-s", "voronoi", "-F", "-n", "30", "-j", "2", f"{base}.1"
    )
    assert status == 0
    match = re.search(r"centroid offsets, mean (\S+) to (\S+), largest", output)
    assert match and float(match[2]) < float(match[1])


def test_improve_keeps_points(tmp_path):
    # a square with a point feature, which generate marks as fixed
    poly = (
        "5 2 0 0\n1 0 0\n2 1 0\n3 1 1\n4 0 1\n5 0.33 0.41\n"
        "4 0\n1 1 2\n2 2 3\n3 3 4\n4 4 1\n0\n"
    )
    (tmp_path / "w.poly").write_text(poly)
    base = str(tmp_path / "w")
    assert run("generate", "-a", "0.01", "-q", "25", base)[0] == 0
    assert run("refine", "-A", "100", f"{base}.1")[0] == 0
    assert run("improve", "-A", "90", f"{base}.2")[0] == 0
    for name in (f"{base}.1", f"{base}.2", f"{base}.3"):
        lines = open(f"{name}.node").read().splitlines()
        rows = [line.split() for line in lines[1:] if line and not line.startswith("#")]
        point = [r for r in rows if float(r[1]) == 0.33 and float(r[2]) == 0.41]
        assert len(point) == 1, name
        assert point[0][3] == "1"


def read_disv(name):
    """The dimensions, vertices, and cells of a DISV file."""
    lines = [line.split() for line in open(name) if line.strip()]
    block = None
    dimensions, vertices, cells = {}, {}, []
    for words in lines:
        if words[0] == "BEGIN":
            block = words[1]
        elif words[0] == "END":
            block = None
        elif block == "DIMENSIONS":
            dimensions[words[0]] = int(words[1])
        elif block == "VERTICES":
            vertices[int(words[0])] = (float(words[1]), float(words[2]))
        elif block == "CELL2D":
            count = int(words[3])
            corners = [int(word) for word in words[4 : 4 + count]]
            assert len(words) == 4 + count
            cells.append((int(words[0]), float(words[1]), float(words[2]), corners))
    return dimensions, vertices, cells


def clockwise_area(vertices, corners):
    """The area of a cell, positive for clockwise corners."""
    points = [vertices[corner] for corner in corners]
    return 0.5 * sum(
        bx * ay - ax * by
        for (ax, ay), (bx, by) in zip(points, points[1:] + points[:1], strict=True)
    )


def test_disv(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-q", "25", "-D", base)[0] == 0
    vertex_total = vertex_count(f"{base}.1")
    status, output, _ = run("disv", "-t", "10", "-b", "-5", f"{base}.1")
    assert status == 0
    assert output.startswith(f"{base}.1.disv: {vertex_total} cells and ")
    dimensions, vertices, cells = read_disv(f"{base}.1.disv")
    assert dimensions == {"NLAY": 1, "NCPL": vertex_total, "NVERT": len(vertices)}
    assert [cell[0] for cell in cells] == list(range(1, vertex_total + 1))
    areas = [clockwise_area(vertices, cell[3]) for cell in cells]
    assert min(areas) > 0
    assert sum(areas) == pytest.approx(8.0)
    text = open(f"{base}.1.disv").read()
    assert "TOP\n    CONSTANT 10\n" in text
    assert "BOTM LAYERED\n    CONSTANT -5\n" in text
    assert "IDOMAIN LAYERED\n    CONSTANT 1\n" in text
    rows = [line.split() for line in open(f"{base}.1.cells")][1:]
    assert rows[0] == [str(vertex_total), "0"]
    assert [row[:2] for row in rows[1:]] == [
        [str(cell), str(cell)] for cell in range(1, vertex_total + 1)
    ]
    for grid in ("centroid", "circumcenter"):
        status, output, _ = run("disv", "-g", grid, "-o", f"{base}.{grid}", f"{base}.1")
        assert status == 0
        dimensions, vertices, cells = read_disv(f"{base}.{grid}.disv")
        triangle_total = len(open(f"{base}.1.ele").readlines()) - 1
        assert dimensions["NCPL"] == triangle_total
        assert len(vertices) == vertex_total
        assert sum(clockwise_area(vertices, cell[3]) for cell in cells) == (
            pytest.approx(8.0)
        )


def test_disv_boundary_nodes(tmp_path):
    # the triangle on the south edge is obtuse opposite it
    base = write_mesh(
        tmp_path,
        node="5 2 0 0\n1 0 0\n2 4 0\n3 2 0.5\n4 4 3\n5 0 3\n",
        ele="4 3 0\n1 1 2 3\n2 2 4 3\n3 4 5 3\n4 5 1 3\n",
    )
    status, _, error = run("disv", base)
    assert status == 1
    assert "over 90" in error
    for command in ("disv", "disu"):
        status, _, _ = run(command, "-B", "-o", f"{base}.{command}", base)
        assert status == 0
    dimensions, vertices, cells = read_disv(f"{base}.disv.disv")
    assert dimensions["NCPL"] == 5
    assert sum(clockwise_area(vertices, cell[3]) for cell in cells) == pytest.approx(
        12.0
    )
    # the third vertex's cell is centered on the south edge
    assert cells[2][1:3] == pytest.approx((2.0, 0.0))


def test_disv_cells(tmp_path):
    # the unit square in two triangles, numbered from 0, each with two
    # attributes
    base = write_mesh(
        tmp_path,
        node="4 2 0 0\n0 0 0\n1 1 0\n2 1 1\n3 0 1\n",
        ele="2 3 2\n0 0 1 2 5 50\n1 0 2 3 6 60\n",
    )
    assert run("disv", "-g", "centroid", base)[0] == 0
    rows = [line.split() for line in open(f"{base}.cells")][1:]
    assert rows == [["2", "2"], ["1", "0", "5", "50"], ["2", "1", "6", "60"]]
    assert run("disv", base)[0] == 0
    rows = [line.split() for line in open(f"{base}.cells")][1:]
    assert rows[0] == ["4", "2"]
    # vertices 1 and 3 are each in one triangle
    assert rows[2] == ["2", "1", "5", "50"]
    assert rows[4] == ["4", "3", "6", "60"]


def test_disv_ignores_poly(tmp_path):
    base = write_mesh(tmp_path)
    (tmp_path / "square.poly").write_text(BOX_POLY)
    assert run("refine", base)[0] == 1
    status, output, _ = run("disv", base)
    assert status == 0
    assert output.startswith(f"{base}.disv: 4 cells")


def test_disv_errors(tmp_path):
    # a triangle whose angle opposite its long edge is obtuse
    base = write_mesh(
        tmp_path, node="3 2 0 0\n1 0 0\n2 2 0\n3 1 0.2\n", ele="1 3 0\n1 1 2 3\n"
    )
    status, output, errors = run("disv", base)
    assert status == 1
    assert output == ""
    assert "over 90" in errors
    assert "conforming Delaunay" in errors
    base = write_mesh(tmp_path)
    status, _, errors = run("disv", "-t", "0", "-b", "1", base)
    assert status == 1
    assert "cell 0 in layer 0 has a top of 0 and a bottom of 1" in errors


def read_arrays(name):
    """The arrays of a MODFLOW 6 file by name, each a list of its values (one
    for a CONSTANT); a LAYERED array is a list of each layer's."""
    arrays, layered, values, current = {}, set(), None, None
    for words in (line.split() for line in open(name)):
        if not words or words[0].startswith("#") or words[0] in ("BEGIN", "END"):
            values = None
        elif words[0] in ("CONSTANT", "INTERNAL"):
            values = [float(word) for word in words[1:]]
            arrays[current].append(values)
        elif words[0][0].isalpha():
            current, values = words[0], None
            arrays[current] = []
            if words[1:] == ["LAYERED"]:
                layered.add(current)
        elif values is not None:
            values += [float(word) for word in words]
    return {
        key: values if key in layered else values[0]
        for key, values in arrays.items()
        if values
    }


def layer_files(tmp_path):
    """A mesh of the box, its cells' centers, and the options of three layers:
    a top from the mesh's vertices, a middle bottom from the cells that thins
    to pass-through in a band, and a middle layer cut out of the northeast
    corner."""
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.05", "-q", "28", "-D", base)[0] == 0
    base += ".1"
    assert run("disv", base)[0] == 0
    centers = [(cell[1], cell[2]) for cell in read_disv(f"{base}.disv")[2]]
    rows = [line.split() for line in open(f"{base}.node")][1:]
    vertices = [(float(row[1]), float(row[2])) for row in rows if row and row[0] != "#"]
    (tmp_path / "top.txt").write_text(
        "# the top of each vertex\n" + "\n".join(f"{10 - x}" for x, _ in vertices)
    )
    middle = [4.95 if abs(x - 0.5) < 0.25 else 3.0 for x, _ in centers]
    (tmp_path / "middle.txt").write_text(" ".join(map(str, middle)))
    cut = [0 if x > 2.5 and y > 2.5 else 1 for x, y in centers]
    (tmp_path / "idomain.txt").write_text(" ".join(map(str, cut)))
    options = ["-t", str(tmp_path / "top.txt"), "-b", "5", "-b"]
    options += [str(tmp_path / "middle.txt"), "-b", "0", "-i", "1", "-i"]
    options += [str(tmp_path / "idomain.txt"), "-i", "1", "-m", "0.1"]
    return base, centers, options


def test_disv_layers(tmp_path):
    base, centers, options = layer_files(tmp_path)
    status, output, _ = run("disv", *options, base)
    assert status == 0
    arrays = read_arrays(f"{base}.disv")
    count = len(centers)
    band = [abs(x - 0.5) < 0.25 for x, _ in centers]
    cut = [x > 2.5 and y > 2.5 for x, y in centers]
    assert output == (
        f"{base}.disv: {count} cells and {len(read_disv(f'{base}.disv')[1])} "
        f"vertices in 3 layers, {sum(band)} pass-through\n"
    )
    assert read_disv(f"{base}.disv")[0]["NLAY"] == 3
    # a Voronoi cell's top is its vertex's
    assert arrays["TOP"] == pytest.approx([10 - x for x, _ in centers])
    assert arrays["BOTM"][0] == [5.0]
    assert arrays["BOTM"][2] == [0.0]
    assert arrays["BOTM"][1] == [4.95 if b else 3.0 for b in band]
    assert arrays["IDOMAIN"][0] == [1.0]
    assert arrays["IDOMAIN"][1] == [
        0.0 if c else -1.0 if b else 1.0 for b, c in zip(band, cut, strict=True)
    ]
    # a triangle grid has more cells than the mesh has vertices, so the top's
    # file is interpolated, exactly for a plane
    top = options[options.index("-t") + 1]
    output_base = f"{base}.centroid"
    status, _, _ = run("disv", "-g", "centroid", "-o", output_base, "-t", top, base)
    assert status == 0
    centroids = [(cell[1], cell[2]) for cell in read_disv(f"{output_base}.disv")[2]]
    assert len(centroids) != len(centers)
    assert read_arrays(f"{output_base}.disv")["TOP"] == pytest.approx(
        [10 - x for x, _ in centroids]
    )


def test_quality(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.05", "-q", "28", "-D", base)[0] == 0
    base += ".1"
    status, output, _ = run("quality", base)
    assert status == 0
    lines = output.splitlines()
    assert lines[0].startswith(f"{base}: ") and lines[0].endswith(" connections")
    assert float(lines[1].split()[-2]) >= 28.0 - 1e-6
    assert float(lines[3].split(",")[1].split()[1]) < 1e-9
    assert lines[5].startswith("  faces the line between centers misses: ")
    status, output, _ = run("quality", "-g", "centroid", "-o", f"{base}.t", base)
    assert status == 0
    assert float(output.splitlines()[3].split(",")[1].split()[1]) > 1.0
    rows = [line.split() for line in open(f"{base}.t.quality")]
    count = int(rows[2][0])
    assert len(rows) == count + 3
    assert [int(row[0]) for row in rows[3:]] == list(range(1, count + 1))
    assert all(len(row) == 6 for row in rows[3:])
    status, _, errors = run("quality", "-g", "square", base)
    assert status == 2
    assert "the grid must be" in errors


def test_disu_split(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.05", "-q", "28", "-D", base)[0] == 0
    base += ".1"
    triangles = int(open(f"{base}.ele").readline().split()[0])
    # the first half of the triangles split once, the rest not
    levels = tmp_path / "levels.txt"
    levels.write_text(
        "\n".join("1" if t < triangles // 2 else "0" for t in range(triangles))
    )
    options = ["-g", "centroid", "-t", "10", "-b", "5", "-s", "0", "-b", "0"]
    options += ["-s", str(levels), "-n"]
    status, output, errors = run("disu", *options, base)
    assert status == 0, errors
    second = triangles + 3 * (triangles // 2)
    nodes = triangles + second
    assert output.splitlines()[0] == (
        f"{base}.disu: {nodes} nodes and "
        + output.splitlines()[0].split(" nodes and ")[1].split(" ")[0]
        + f" connections in 2 layers of {triangles} and {second} cells, 0 pass-through"
    )
    assert read_disv(f"{base}.disu")[0]["NODES"] == nodes
    rows = [line.split() for line in open(f"{base}.nodes")][2:]
    assert len(rows) == nodes and all(len(row) == 4 for row in rows)
    assert {row[1] for row in rows} == {"1", "2"}
    assert output.splitlines()[1].startswith(f"{base}.gnc: ")
    status, _, errors = run("disu", *options, "-f", "usg", "-o", f"{base}.usg", base)
    assert status == 0, errors
    assert Path(f"{base}.usg.gnc").exists()

    status, _, errors = run(
        "disu", "-g", "centroid", "-b", "5", "-s", "1", "-b", "0", base
    )
    assert status == 2
    assert "give -s once for each layer, 2, not 1 times" in errors
    # a second layer thinner than -m everywhere passes flow through
    status, output, errors = run(
        "disu",
        "-g",
        "centroid",
        "-t",
        "10",
        "-b",
        "5",
        "-s",
        "0",
        "-b",
        "4.95",
        "-s",
        str(levels),
        "-b",
        "0",
        "-s",
        "0",
        "-m",
        "0.1",
        "-o",
        f"{base}.p",
        base,
    )
    assert status == 0, errors
    assert output.splitlines()[0].endswith(f"cells, {second} pass-through")
    status, _, errors = run("disu", "-b", "0", "-s", "0", base)
    assert status == 2
    assert "-s is for triangles on centroids" in errors

    # Voronoi over Voronoi: the mesh's Voronoi grid over itself
    options = ["-t", "10", "-b", "5", "-L", base, "-b", "0", "-L", base, "-n"]
    status, output, errors = run("disu", *options, "-o", f"{base}.v", base)
    assert status == 0, errors
    assert " in 2 layers of " in output.splitlines()[0]
    rows = [line.split() for line in open(f"{base}.v.nodes")][2:]
    assert all(len(row) == 3 for row in rows)
    # the same cells one over the other need no ghost nodes
    assert (
        output.splitlines()[1]
        == f"{base}.v.gnc: not written, no ghost nodes, 0 left out"
    )
    status, _, errors = run("disu", "-g", "centroid", *options, base)
    assert status == 2
    assert "-L is for Voronoi layers" in errors
    status, _, errors = run(
        "disu", "-g", "voronoi", "-b", "0", "-L", base, "-s", "0", base
    )
    assert status == 2
    assert "give -s or -L, not both" in errors


def cell_data(path):
    """The cell data of a .vtu file, by name."""
    import xml.etree.ElementTree as ElementTree

    data = ElementTree.parse(path).getroot().find(".//CellData")
    return {array.get("Name"): [float(v) for v in array.text.split()] for array in data}


def test_geojson_vtk(tmp_path):
    import json

    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-q", "28", "-D", base)[0] == 0
    base += ".1"
    status, output, errors = run(
        "disv", "-J", "-K", "-t", "10", "-b", "5", "-b", "0", base
    )
    assert status == 0, errors
    cells = len(json.loads(Path(f"{base}.geojson").read_text())["features"])
    assert f"{base}.vtu: {2 * cells} active cells as prisms" in output
    # each prism's layer and cell, from 1, as the DISU nodes are numbered
    data = cell_data(f"{base}.vtu")
    assert data["layer"] == [1.0] * cells + [2.0] * cells
    assert data["cell"] == list(range(1, cells + 1)) * 2
    options = ["-g", "centroid", "-t", "10", "-b", "5", "-s", "0", "-b", "0", "-s", "1"]
    status, output, errors = run("disu", "-J", "-K", *options, "-o", f"{base}.s", base)
    assert status == 0, errors
    first = len(json.loads(Path(f"{base}.s.1.geojson").read_text())["features"])
    second = len(json.loads(Path(f"{base}.s.2.geojson").read_text())["features"])
    assert second == 4 * first
    data = cell_data(f"{base}.s.vtu")
    assert data["layer"] == [1.0] * first + [2.0] * second
    assert data["cell"] == list(range(1, first + 1)) + list(range(1, second + 1))


def test_disu(tmp_path):
    base, centers, options = layer_files(tmp_path)
    assert run("disv", *options, base)[0] == 0
    idomain = read_arrays(f"{base}.disv")["IDOMAIN"]
    count = len(centers)
    active = [1.0] * count + idomain[1] + [1.0] * count
    nodes = [(i // count + 1, i % count + 1) for i, a in enumerate(active) if a > 0]
    status, output, _ = run("disu", *options, base)
    assert status == 0
    assert output.startswith(
        f"{base}.disu: {len(nodes)} nodes and "
    ) and output.endswith(
        f" in 3 layers of {count} cells, {active.count(-1.0)} pass-through\n"
    )
    text = open(f"{base}.disu").read()
    dimensions = read_disv(f"{base}.disu")[0]
    assert dimensions["NODES"] == len(nodes)
    arrays = read_arrays(f"{base}.disu")
    assert len(arrays["IAC"]) == len(nodes)
    assert sum(arrays["IAC"]) == dimensions["NJA"] == len(arrays["JA"])
    # each node's row starts with the node itself
    iac = [int(value) for value in arrays["IAC"]]
    starts = list(itertools.accumulate(iac, initial=0))[:-1]
    assert [arrays["JA"][s] for s in starts] == list(range(1, len(nodes) + 1))
    assert "BEGIN CELL2D" in text
    rows = [line.split() for line in open(f"{base}.nodes")]
    assert rows[1] == [str(len(nodes))]
    assert [(int(r[1]), int(r[2])) for r in rows[2:]] == nodes
    assert len(open(f"{base}.cells").readlines()) == count + 2

    status, output, _ = run("disu", "-f", "usg", "-o", f"{base}.usg", *options, base)
    assert status == 0
    lines = open(f"{base}.usg.disu").read().splitlines()
    # IVSD 0, one period, undefined units, and CL12
    assert lines[1] == f"{len(nodes)} 3 {dimensions['NJA']} 0 1 0 0 0"
    assert lines[-1] == "1 1 1 SS"
    # the arrays of the MODFLOW 6 file, with each horizontal face's area
    usg = read_usg_arrays(f"{base}.usg.disu", 3, dimensions["NODES"], dimensions["NJA"])
    assert usg["NODELAY"] == [sum(1 for n in nodes if n[0] == k) for k in (1, 2, 3)]
    for name in ("TOP", "BOT", "AREA", "IAC", "JA", "CL12"):
        assert usg[name] == pytest.approx(arrays[name]), name
    rows = [n for n, count in enumerate(iac) for _ in range(count)]
    thickness = [t - b for t, b in zip(arrays["TOP"], arrays["BOT"], strict=True)]
    for c, (row, other) in enumerate(zip(rows, arrays["JA"], strict=True)):
        mean = 0.5 * (thickness[row] + thickness[int(other) - 1])
        width = arrays["HWVA"][c]
        expected = width * mean if arrays["IHC"][c] == 1 else width
        assert usg["FAHL"][c] == pytest.approx(expected)


def read_usg_arrays(name, layer_count, node_count, connection_count, ivc=False):
    """The arrays of a MODFLOW-USG DISU file, each layer's arrays joined, with
    IVC if ivc."""
    words = " ".join(open(name).read().splitlines()[3:]).split()
    position = 0

    def array(count):
        nonlocal position
        if words[position] == "CONSTANT":
            values = [float(words[position + 1])] * count
            position += 2
        else:
            assert words[position : position + 4] == ["INTERNAL", "1", "(FREE)", "-1"]
            values = [
                float(word) for word in words[position + 4 : position + 4 + count]
            ]
            position += 4 + count
        return values

    arrays = {"NODELAY": [int(value) for value in array(layer_count)]}
    for key in ("TOP", "BOT", "AREA"):
        arrays[key] = [v for count in arrays["NODELAY"] for v in array(count)]
    arrays["IAC"] = array(node_count)
    for key in ("JA", "IVC", "CL12", "FAHL") if ivc else ("JA", "CL12", "FAHL"):
        arrays[key] = array(connection_count)
    assert words[position:] == ["1", "1", "1", "SS"]
    return arrays


def test_disu_full_connectivity(tmp_path):
    (tmp_path / "top.txt").write_text("2\n1.5\n1\n")
    (tmp_path / "middle.txt").write_text("1\n0.5\n0\n")
    (tmp_path / "bottom.txt").write_text("0\n-0.5\n-1\n")
    base = str(tmp_path / "strip")
    options = ["--delr", "3x1", "--delc", "1x1", "-t", str(tmp_path / "top.txt")]
    options += ["-b", str(tmp_path / "middle.txt"), "-b", str(tmp_path / "bottom.txt")]
    status, output, _ = run("disu", *options, "--connectivity", "full", base)
    assert status == 0
    assert output.startswith(f"{base}.disu: 6 nodes and 24 connections")
    arrays = read_arrays(f"{base}.disu")
    # each node, then the others in increasing order: nodes 1 to 3 are the
    # first layer, west to east
    assert arrays["JA"] == [
        1,
        2,
        4,
        2,
        1,
        3,
        4,
        5,
        3,
        2,
        5,
        6,
        4,
        1,
        2,
        5,
        5,
        2,
        3,
        4,
        6,
        6,
        3,
        5,
    ]
    assert arrays["IHC"] == [
        0,
        2,
        0,
        0,
        2,
        2,
        2,
        0,
        0,
        2,
        2,
        0,
        0,
        0,
        2,
        2,
        0,
        0,
        2,
        2,
        2,
        0,
        0,
        2,
    ]
    status, _, _ = run("disu", *options, "--connectivity", "full", "-f", "usg", base)
    assert status == 0
    lines = open(f"{base}.disu").read().splitlines()
    assert lines[1] == "6 2 24 1 1 0 0 0"
    usg = read_usg_arrays(f"{base}.disu", 2, 6, 24, ivc=True)
    assert usg["IVC"] == [
        1,
        2,
        1,
        1,
        2,
        2,
        2,
        1,
        1,
        2,
        2,
        1,
        1,
        1,
        2,
        2,
        1,
        1,
        2,
        2,
        2,
        1,
        1,
        2,
    ]
    # half a meter of overlap across each face of width 1
    staggered = [f for f, v in zip(usg["FAHL"], usg["IVC"], strict=True) if v == 2]
    assert staggered == pytest.approx([0.5] * len(staggered))
    status, _, errors = run("disu", *options, "--connectivity", "offset", base)
    assert status == 2
    assert "the connectivity must be layered or full, not offset" in errors
    status, _, errors = run("disu", *options, "--connectivity", "full", "-n", base)
    assert status == 2
    assert "--connectivity full is for layers of one grid" in errors
    # submodels exchange the staggered connections across their faces
    parts = tmp_path / "parts.txt"
    parts.write_text("1 2 2\n")
    status, _, errors = run(
        "disu", *options, "--connectivity", "full", "-P", str(parts), base
    )
    assert status == 0, errors
    rows = Path(f"{base}.1-2.gwfgwf").read_text().split("BEGIN EXCHANGEDATA\n")[1]
    assert rows.splitlines()[:3] == [
        "  1 1 2 0.5 0.5 1 0",
        "  2 1 2 0.5 0.5 1 0",
        "  2 3 2 0.5 0.5 1 0",
    ]
    status, _, errors = run("disu", *options, "--connectivity", "full", "-M", "2", base)
    assert status == 0, errors
    rows = Path(f"{base}.1-2.gwfgwf").read_text().split("BEGIN EXCHANGEDATA\n")[1]
    assert all(row.split()[2] == "2" for row in rows.splitlines()[:-1])


def test_disu_errors(tmp_path):
    base, centers, _ = layer_files(tmp_path)
    (tmp_path / "short.txt").write_text("1 2 3")
    status, _, errors = run("disu", "-b", str(tmp_path / "short.txt"), base)
    assert status == 1
    assert "short.txt has 3 values, but the grid has " in errors
    (tmp_path / "word.txt").write_text("1\ntwo\n")
    status, _, errors = run("disu", "-t", str(tmp_path / "word.txt"), base)
    assert status == 1
    assert 'word.txt line 2: "two" is not a finite number' in errors
    status, _, errors = run("disu", "-t", "nan", base)
    assert status == 1
    assert "cannot open nan" in errors
    status, _, errors = run("disu", "-i", "1.5", base)
    assert status == 1
    assert "the idomain 1.5 is not an integer" in errors
    (tmp_path / "half.txt").write_text("0.5\n" * len(centers))
    status, _, errors = run("disu", "-i", str(tmp_path / "half.txt"), base)
    assert status == 1
    assert "the idomain 0.5 in " in errors and "half.txt is not an integer" in errors
    # a layer of only pass-through cells, which MODFLOW-USG cannot read,
    # leaving the files as they were
    Path(f"{base}.disu").write_text("kept")
    status, _, errors = run(
        "disu",
        "-f",
        "usg",
        "-t",
        "10",
        "-b",
        "5",
        "-b",
        "5",
        "-b",
        "0",
        "-m",
        "1",
        base,
    )
    assert status == 1
    assert "layer 1 has no active cells, which MODFLOW-USG needs" in errors
    assert Path(f"{base}.disu").read_text() == "kept"
    assert not Path(f"{base}.nodes").exists()


def test_split_metis(tmp_path):
    base, centers, _ = layer_files(tmp_path)
    for command in ("disv", "disu"):
        output = str(tmp_path / f"metis_{command}")
        status, out, errors = run(command, "-M", "2", "-o", output, base)
        if status == 1 and "without METIS" in errors:
            pytest.skip("built without METIS")
        assert status == 0
        assert f"metis_{command}.1-2.gwfgwf" in out
        whole = []
        for model in (1, 2):
            lines = Path(f"{output}.{model}.cells").read_text().split("\n")[2:]
            whole += [int(line.split()[1]) for line in lines if line]
        assert sorted(whole) == list(range(1, len(centers) + 1))


def test_split_metis_together(tmp_path):
    base, centers, _ = layer_files(tmp_path)
    (tmp_path / "fault.txt").write_text("1.53 0.05\n1.53 0.95\n")
    (tmp_path / "lake.txt").write_text("2.2 2.2\n2.9 2.2\n2.9 2.9\n2.2 2.9\n2.2 2.2\n")
    weights = [1000 if abs(x - 1.5) < 0.5 else 1 for x, _ in centers]
    (tmp_path / "weights.txt").write_text("\n".join(map(str, weights)) + "\n")
    output = str(tmp_path / "kept")
    together = ["--together", str(tmp_path / "fault.txt")]
    together += ["--together", str(tmp_path / "lake.txt")]
    status, _, errors = run(
        "disv",
        "-M",
        "3",
        *together,
        "--split-weights",
        str(tmp_path / "weights.txt"),
        "-o",
        output,
        base,
    )
    if status == 1 and "without METIS" in errors:
        pytest.skip("built without METIS")
    assert status == 0, errors
    assert "meets no cell" not in errors
    model_of = {}
    for model in (1, 2, 3):
        lines = Path(f"{output}.{model}.cells").read_text().split("\n")[2:]
        model_of.update({int(line.split()[1]) - 1: model for line in lines if line})
    assert sorted(model_of) == list(range(len(centers)))
    lake = [k for k, (x, y) in enumerate(centers) if 2.2 < x < 2.9 and 2.2 < y < 2.9]
    assert len(lake) > 1 and len({model_of[k] for k in lake}) == 1
    # each pair of cells across the fault is in one submodel
    import mgu
    import numpy as np

    node = np.loadtxt(f"{base}.node", skiprows=1, comments="#", ndmin=2)
    ele = np.loadtxt(f"{base}.ele", skiprows=1, comments="#", dtype=int, ndmin=2)
    grid = mgu.voronoi_grid(mgu.Mesh(node[:, 1:3], ele[:, 1:4] - 1))
    pairs = mgu.barrier_pairs(grid, [(1.53, 0.05), (1.53, 0.95)]).cells
    assert len(pairs)
    assert all(model_of[a] == model_of[b] for a, b in pairs)
    # the weights change the split
    plain = str(tmp_path / "plain")
    assert run("disv", "-M", "3", *together, "-o", plain, base)[0] == 0
    assert any(
        Path(f"{plain}.{model}.cells").read_text()
        != Path(f"{output}.{model}.cells").read_text()
        for model in (1, 2, 3)
    )
    # each file reaches its reader: a polygon holding no center, and a line
    # through a Voronoi cell's center, are errors
    (tmp_path / "empty.txt").write_text("0.01 0.01\n0.02 0.01\n0.02 0.02\n0.01 0.01\n")
    status, _, errors = run(
        "disv", "-M", "2", "--together", str(tmp_path / "empty.txt"), base
    )
    assert status == 1
    assert "holds the center of no cell" in errors
    x0, y0 = centers[len(centers) // 2]
    (tmp_path / "through.txt").write_text(f"{x0 - 0.3} {y0}\n{x0 + 0.3} {y0}\n")
    status, _, errors = run(
        "disv", "-M", "2", "--together", str(tmp_path / "through.txt"), base
    )
    assert status == 1
    assert "through the center" in errors
    status, _, errors = run("disv", "--together", str(tmp_path / "fault.txt"), base)
    assert status == 2
    assert "need -M" in errors
    (tmp_path / "zero.txt").write_text("0\n" * len(centers))
    status, _, errors = run(
        "disv", "-M", "2", "--split-weights", str(tmp_path / "zero.txt"), base
    )
    assert status == 1
    assert "at least 1" in errors


def test_split_metis_together_shapefile(tmp_path):
    geopandas = pytest.importorskip("geopandas")
    from shapely.geometry import Point, Polygon

    base, centers, _ = layer_files(tmp_path)
    # a lake with an island, and a pond on the island, its own record
    island = [(2.35, 2.35), (2.75, 2.35), (2.75, 2.75), (2.35, 2.75)]
    lake = Polygon([(2.1, 2.1), (2.95, 2.1), (2.95, 2.95), (2.1, 2.95)], [island])
    pond = Polygon(island)
    geopandas.GeoDataFrame(geometry=[lake, pond]).to_file(tmp_path / "lakes.shp")
    output = str(tmp_path / "lakes")
    status, _, errors = run(
        "disv", "-M", "3", "--together", str(tmp_path / "lakes.shp"), "-o", output, base
    )
    if status == 1 and "without METIS" in errors:
        pytest.skip("built without METIS")
    assert status == 0, errors
    model_of = {}
    for model in (1, 2, 3):
        lines = Path(f"{output}.{model}.cells").read_text().split("\n")[2:]
        model_of.update({int(line.split()[1]) - 1: model for line in lines if line})

    def inside(box, x, y):
        return box[0] < x < box[1] and box[0] < y < box[1]

    ring = [
        k
        for k, (x, y) in enumerate(centers)
        if inside((2.1, 2.95), x, y) and not inside((2.35, 2.75), x, y)
    ]
    on_island = [k for k, (x, y) in enumerate(centers) if inside((2.35, 2.75), x, y)]
    assert len(ring) > 1 and len(on_island) > 1
    assert len({model_of[k] for k in ring}) == 1
    assert len({model_of[k] for k in on_island}) == 1
    # the island is left out of the lake, so the lake fits in one of two
    # submodels; with the island it would hold more, an error
    big = [(0.2, 0.2), (2.8, 0.2), (2.8, 2.8), (0.2, 2.8)]
    shore = Polygon([(-1, -1), (4, -1), (4, 4), (-1, 4)], [big])
    geopandas.GeoDataFrame(geometry=[shore]).to_file(tmp_path / "shore.shp")
    status, _, errors = run(
        "disv", "-M", "2", "--together", str(tmp_path / "shore.shp"), base
    )
    assert status == 0, errors
    # a point record is an error
    geopandas.GeoDataFrame(geometry=[Point(1.0, 1.0)]).to_file(tmp_path / "point.shp")
    status, _, errors = run(
        "disv", "-M", "2", "--together", str(tmp_path / "point.shp"), base
    )
    assert status == 1
    assert "is a point" in errors


def test_split_padded(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-q", "28", base)[0] == 0
    count = int(open(f"{base}.1.ele").readline().split()[0])
    parts = tmp_path / "parts.txt"
    # ten bands of triangles in their order in the mesh
    parts.write_text("\n".join(str(10 * k // count + 1) for k in range(count)) + "\n")
    output = str(tmp_path / "ten")
    status, _, errors = run(
        "disv", "-g", "centroid", "-P", str(parts), "-n", "-o", output, f"{base}.1"
    )
    assert status == 0, errors
    for model in range(1, 11):
        assert os.path.exists(f"{output}.{model:02d}.disv")
        assert os.path.exists(f"{output}.{model:02d}.cells")
        if model < 10:
            assert not os.path.exists(f"{output}.{model}.cells")
    exchanges = sorted(tmp_path.glob("ten.*.gwfgwf"))
    assert exchanges
    for exchange in exchanges:
        assert re.fullmatch(r"ten\.\d\d-\d\d\.gwfgwf", exchange.name)
        for name in re.findall(r"\S+\.gnc", exchange.read_text()):
            assert re.fullmatch(r"ten\.\d\d-\d\d\.gnc", Path(name).name)
            assert (tmp_path / Path(name).name).exists()
    assert list(tmp_path.glob("ten.*-*.gnc"))
    # each submodel's own ghost nodes
    gnc = [path.name for path in tmp_path.glob("ten.*.gnc") if "-" not in path.name]
    assert gnc
    assert all(re.fullmatch(r"ten\.\d\d\.gnc", name) for name in gnc)
    # disu writes padded .disu and .nodes files
    output = str(tmp_path / "tenu")
    status, _, errors = run(
        "disu", "-g", "centroid", "-P", str(parts), "-o", output, f"{base}.1"
    )
    assert status == 0, errors
    for model in range(1, 11):
        assert os.path.exists(f"{output}.{model:02d}.disu")
        assert os.path.exists(f"{output}.{model:02d}.nodes")


def test_rectangles(tmp_path):
    output = str(tmp_path / "squares")
    status, out, _ = run("disv", "--delr", "3x1", "--delc", "2x1", output)
    assert status == 0
    assert "squares.disv: 6 cells and 12 vertices" in out
    lines = Path(f"{output}.cells").read_text().splitlines()
    assert lines[0] == "# cell, row, and column"
    assert lines[2:] == ["1 1 1", "2 1 2", "3 1 3", "4 2 1", "5 2 2", "6 2 3"]

    # a triangle, below the diagonal of 4 by 4 squares at (10, 20)
    domain = tmp_path / "domain.txt"
    domain.write_text("10 20\n10 24\n14 20\n")
    widths = tmp_path / "widths.txt"
    widths.write_text("1 1\n1 1\n")
    options = ["--delr", str(widths), "--delc", "4x1", "--x-origin", "10"]
    options += ["--y-origin", "20", "--domain", str(domain)]
    status, out, _ = run("disv", *options, output)
    assert status == 0
    assert "6 cells" in out
    status, out, _ = run("disv", *options, "--clip", "0", output)
    assert status == 0
    assert "10 cells" in out
    rows = Path(f"{output}.cells").read_text().splitlines()[2:]
    assert [row.split()[1:] for row in rows][:2] == [["1", "1"], ["2", "1"]]
    # bottoms of each rectangle, taken for its cell
    bottoms = tmp_path / "bottoms.txt"
    bottoms.write_text(" ".join(str(-k) for k in range(16)))
    status, out, _ = run("disu", *options, "-b", str(bottoms), output)
    assert status == 0
    text = Path(f"{output}.disu").read_text()
    bottom = text.split("BOT")[1].split("AREA")[0].split()
    rows = Path(f"{output}.cells").read_text().splitlines()[2:]
    rectangles = [4 * (int(r) - 1) + int(c) - 1 for _, r, c in map(str.split, rows)]
    assert [float(v) for v in bottom[-6:]] == [-k for k in rectangles]

    # the cells of a point and a line, the layer of a point, and the quality
    squares = ["--delr", "4x1", "--delc", "4x1"]
    (tmp_path / "point.txt").write_text("2.5 1.5\n")
    status, out, _ = run("cells", *squares, "-p", str(tmp_path / "point.txt"), output)
    assert status == 0
    assert out.splitlines()[1] == "1 11"
    (tmp_path / "line.txt").write_text("0.5 0.5\n3.5 0.5\n")
    status, out, _ = run("cells", *squares, "-l", str(tmp_path / "line.txt"), output)
    assert status == 0
    assert [row.split()[0] for row in out.splitlines()[1:]] == ["13", "14", "15", "16"]
    (tmp_path / "point_z.txt").write_text("2.5 1.5 -1.5\n")
    status, out, _ = run(
        "layer-cells",
        *squares,
        "-b",
        "-1",
        "-b",
        "-2",
        "-p",
        str(tmp_path / "point_z.txt"),
        output,
    )
    assert status == 0
    assert out.splitlines()[1] == "1 2 11 27"
    status, out, _ = run("quality", *squares, output)
    assert status == 0
    assert "16 cells" in out

    geopandas = pytest.importorskip("geopandas")
    from shapely.geometry import Polygon

    geopandas.GeoDataFrame(
        geometry=[Polygon([(10, 20), (10, 24), (14, 20)])], crs="EPSG:26916"
    ).to_file(tmp_path / "domain.shp")
    options[-1] = str(tmp_path / "domain.shp")
    status, out, _ = run("disv", *options, output)
    assert status == 0
    assert "6 cells" in out


def test_dis(tmp_path):
    output = str(tmp_path / "rows")
    (tmp_path / "well.txt").write_text("30 17\n")
    (tmp_path / "river.txt").write_text("66 0\n71 40\n")
    graded = ["--smallest", "1", "--largest", "8", "--growth", "1.3"]
    graded += ["--x-length", "100", "--y-length", "40"]
    graded += ["--refine-points", str(tmp_path / "well.txt")]
    graded += ["--refine-lines", str(tmp_path / "river.txt")]
    status, out, _ = run("dis", *graded, "-b", "-1", "-b", "-2", output)
    assert status == 0
    text = Path(f"{output}.dis").read_text()
    words = text.split()
    columns = int(words[words.index("NCOL") + 1])
    rows = int(words[words.index("NROW") + 1])
    assert f"{rows} rows and {columns} columns in 2 layers" in out
    delr = [float(w) for w in words[words.index("DELR") + 2 :][:columns]]
    delc = [float(w) for w in words[words.index("DELC") + 2 :][:rows]]
    assert sum(delr) == pytest.approx(100) and sum(delc) == pytest.approx(40)
    # the river runs north, so it refines columns, not rows
    assert min(delr) == pytest.approx(1) and delc.count(min(delc)) == 1

    # IDOMAIN 0 outside the domain and in the hole
    (tmp_path / "domain.txt").write_text("0 0\n0 4\n4 4\n4 0\n")
    (tmp_path / "hole.txt").write_text("1 1\n1 3\n3 3\n3 1\n")
    status, out, _ = run(
        "dis",
        "--delr",
        "5x1",
        "--delc",
        "4x1",
        "--domain",
        str(tmp_path / "domain.txt"),
        "--hole",
        str(tmp_path / "hole.txt"),
        output,
    )
    assert status == 0
    assert "12 active cells" in out
    idomain = (
        Path(f"{output}.dis").read_text().split("IDOMAIN LAYERED")[1].split()[1:21]
    )
    assert idomain == "1 1 1 1 0 1 0 0 1 0 1 0 0 1 0 1 1 1 1 0".split()

    # split by METIS or a file into DIS submodels joined by an exchange
    parts = tmp_path / "parts.txt"
    parts.write_text("1 1 2 2 2\n" * 4)
    status, out, _ = run(
        "dis", "--delr", "5x1", "--delc", "4x1", "-P", str(parts), output
    )
    assert status == 0
    assert "rows.1.dis: 4 rows and 2 columns" in out
    assert "rows.2.dis: 4 rows and 3 columns" in out
    exchange = Path(f"{output}.1-2.gwfgwf").read_text()
    assert "  1 1 2 1 1 1 1 0.5 0.5 1 0\n" in exchange
    assert "XORIGIN 2" in Path(f"{output}.2.dis").read_text()
    # split with the domain and the hole: IDOMAIN 0 there in each submodel
    status, out, _ = run(
        "dis",
        "--delr",
        "5x1",
        "--delc",
        "4x1",
        "--domain",
        str(tmp_path / "domain.txt"),
        "--hole",
        str(tmp_path / "hole.txt"),
        "-P",
        str(parts),
        output,
    )
    assert status == 0
    assert "rows.1.dis: 4 rows and 2 columns in 1 layer, 6 active cells" in out
    assert "rows.2.dis: 4 rows and 3 columns in 1 layer, 6 active cells" in out
    # ten submodels, one a column: their numbers padded to two digits
    ten = str(tmp_path / "ten")
    parts.write_text(" ".join(str(k + 1) for k in range(10)) + "\n")
    status, out, _ = run(
        "dis", "--delr", "10x1", "--delc", "1x1", "-P", str(parts), ten
    )
    assert status == 0
    assert "ten.01.dis: 1 rows and 1 columns" in out
    assert "ten.10.dis: 1 rows and 1 columns" in out
    assert "ten.09-10.gwfgwf" in out
    assert not os.path.exists(f"{ten}.1.dis")
    assert "XORIGIN 9" in Path(f"{ten}.10.dis").read_text()


def test_rotated(tmp_path):
    output = str(tmp_path / "turned")

    def turned(points, angle, x0=100.0, y0=200.0):
        # points turned counterclockwise about the origin
        c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
        return [
            (x0 + c * (x - x0) - s * (y - y0), y0 + s * (x - x0) + c * (y - y0))
            for x, y in points
        ]

    def write(name, points):
        (tmp_path / name).write_text("".join(f"{x!r} {y!r}\n" for x, y in points))
        return str(tmp_path / name)

    square = [(100, 200), (100, 204), (104, 204), (104, 200)]
    middle = [(101, 201), (101, 203), (103, 203), (103, 201)]
    rows = ["--delr", "5x1", "--delc", "4x1", "--x-origin", "100", "--y-origin", "200"]
    status, _, _ = run(
        "dis",
        *rows,
        "--angle",
        "90",
        "--domain",
        write("domain.txt", turned(square, 90)),
        "--hole",
        write("hole.txt", turned(middle, 90)),
        output,
    )
    assert status == 0
    text = Path(f"{output}.dis").read_text()
    assert "XORIGIN 100\n  YORIGIN 200\n  ANGROT 90\n" in text
    idomain = text.split("IDOMAIN LAYERED")[1].split()[1:21]
    assert idomain == "1 1 1 1 0 1 0 0 1 0 1 0 0 1 0 1 1 1 1 0".split()
    # a submodel's origin is its lower left corner turned into place
    parts = tmp_path / "parts.txt"
    parts.write_text("1 1 2 2 2\n" * 4)
    status, _, _ = run("dis", *rows, "--angle", "90", "-P", str(parts), output)
    assert status == 0
    assert (
        "XORIGIN 100\n  YORIGIN 202\n  ANGROT 90\n"
        in Path(f"{output}.2.dis").read_text()
    )
    # ANGLDEGX is from the submodels' x axis: model 2 is east of model 1
    exchange = Path(f"{output}.1-2.gwfgwf").read_text()
    lines = exchange.split("BEGIN EXCHANGEDATA")[1].split("END")[0].splitlines()
    angles = {line.split()[-1] for line in lines if line.strip()}
    assert angles == {"0"}
    # at an angle off the axes, model 2 south of model 1
    parts.write_text("1 1 1 1 1\n" * 2 + "2 2 2 2 2\n" * 2)
    status, _, _ = run("dis", *rows, "--angle", "-25", "-P", str(parts), output)
    assert status == 0
    exchange = Path(f"{output}.1-2.gwfgwf").read_text()
    lines = exchange.split("BEGIN EXCHANGEDATA")[1].split("END")[0].splitlines()
    angles = {line.split()[-1] for line in lines if line.strip()}
    assert angles == {"270"}
    # graded from a domain with no origin given, turned about (0, 0)
    status, _, _ = run(
        "dis",
        "--smallest",
        "1",
        "--largest",
        "1",
        "--angle",
        "90",
        "--domain",
        # (10, 20) to (14, 24) turned 90 degrees about (0, 0)
        write("box.txt", [(-20, 10), (-24, 10), (-24, 14), (-20, 14)]),
        output,
    )
    assert status == 0
    assert (
        "XORIGIN -20\n  YORIGIN 10\n  ANGROT 90\n" in Path(f"{output}.dis").read_text()
    )
    # a quadtree turned 30 degrees: the vertices of the grid unturned, turned
    quadtree = ["--quadtree-level", "2", "--quadtree-points"]
    status, _, _ = run(
        "disv",
        *rows,
        "--angle",
        "30",
        *quadtree,
        write("well.txt", turned([(101.3, 202.7)], 30)),
        "-o",
        output,
        output,
    )
    assert status == 0
    status, _, _ = run(
        "disv",
        *rows,
        *quadtree,
        write("flat.txt", [(101.3, 202.7)]),
        "-o",
        f"{output}.flat",
        output,
    )
    assert status == 0
    _, vertices, cells = read_disv(f"{output}.disv")
    _, flat_vertices, flat_cells = read_disv(f"{output}.flat.disv")
    assert len(cells) == len(flat_cells) > 20
    expected = turned([flat_vertices[k] for k in sorted(flat_vertices)], 30)
    found = [vertices[k] for k in sorted(vertices)]
    assert found == [pytest.approx(v, abs=1e-9) for v in expected]
    assert "ANGROT" not in Path(f"{output}.disv").read_text()


def test_quadtree(tmp_path):
    output = str(tmp_path / "quad")
    (tmp_path / "well.txt").write_text("0.3 1.7\n")
    (tmp_path / "river.txt").write_text("2.5 0\n2.6 2\n")
    options = ["--delr", "4x1", "--delc", "2x1", "--quadtree-level", "2"]
    options += [
        "--quadtree-points",
        str(tmp_path / "well.txt"),
        "--quadtree-level",
        "1",
    ]
    options += ["--quadtree-lines", str(tmp_path / "river.txt")]
    for command in ("disv", "disu"):
        status, out, _ = run(command, *options, "-n", output)
        assert status == 0, out
    lines = Path(f"{output}.cells").read_text().splitlines()
    assert lines[0] == "# cell, row, column, and level"
    assert lines[2] == "1 1 1 2"
    assert Path(f"{output}.gnc").exists()
    status, _, errors = run("dis", *options, output)
    assert status == 2
    assert "a quadtree is for disv and disu" in errors
    # a top for each rectangle, taken by the cells split from it
    (tmp_path / "top.txt").write_text("1 2 3 4\n5 6 7 8\n")
    status, out, _ = run("disv", *options, "-t", str(tmp_path / "top.txt"), output)
    assert status == 0, out
    words = Path(f"{output}.disv").read_text().split("TOP")[1].split("BOTM")[0].split()
    rows = Path(f"{output}.cells").read_text().splitlines()[2:]
    tops = [4 * (int(r) - 1) + int(c) for _, r, c, _ in map(str.split, rows)]
    assert [float(v) for v in words[1:]] == tops
    # refined in the second of three layers only, each layer its own grid
    by_layer = ["--delr", "4x1", "--delc", "2x1", "--quadtree-layers", "2"]
    by_layer += [
        "--quadtree-level",
        "2",
        "--quadtree-points",
        str(tmp_path / "well.txt"),
    ]
    layers = ["-b", "-1", "-b", "-2", "-b", "-3"]
    status, out, _ = run("disu", *by_layer, *layers, "-n", output)
    assert status == 0, out
    assert "in 3 layers of 11, 14, and 11 cells" in out
    assert Path(f"{output}.gnc").exists()
    lines = Path(f"{output}.2.cells").read_text().splitlines()
    assert lines[0] == "# cell, row, column, and level" and lines[1] == "14"
    # an idomain for each rectangle, MODFLOW-USG, a hole, and a bottom file
    # that fits another layer, named in the error
    (tmp_path / "domain1.txt").write_text("1 1 1 1 1 1 1 0\n")
    (tmp_path / "hole.txt").write_text("3.2 0.2\n3.8 0.2\n3.8 0.8\n3.2 0.8\n")
    (tmp_path / "square.txt").write_text("0 0\n4 0\n4 2\n0 2\n")
    status, out, _ = run(
        "disu",
        *by_layer,
        *layers,
        "-i",
        str(tmp_path / "domain1.txt"),
        "-i",
        "1",
        "-i",
        "1",
        "-f",
        "usg",
        "--domain",
        str(tmp_path / "square.txt"),
        "--hole",
        str(tmp_path / "hole.txt"),
        "-n",
        output,
    )
    assert status == 0, out
    (tmp_path / "fourteen.txt").write_text("-2\n" * 14)
    status, _, errors = run(
        "disu",
        *by_layer,
        "-b",
        "-1",
        "-b",
        "-2",
        "-b",
        str(tmp_path / "fourteen.txt"),
        output,
    )
    assert status == 1
    assert "layer 3: " in errors and "has 14 values" in errors
    # a domain the layers are cut to alike, and a range reset to all layers
    (tmp_path / "domain.txt").write_text("0.2 0.1\n3.8 0.3\n3.6 1.9\n0.3 1.8\n")
    status, out, _ = run(
        "disu",
        *by_layer,
        "--quadtree-layers",
        "all",
        "--quadtree-level",
        "1",
        "--quadtree-lines",
        str(tmp_path / "river.txt"),
        "--domain",
        str(tmp_path / "domain.txt"),
        "--clip",
        "0.1",
        *layers,
        "-n",
        output,
    )
    assert status == 0, out
    for command, options, code, message in (
        ("disv", [*by_layer, *layers], 2, "--quadtree-layers is for disu"),
        ("disu", [*by_layer, "-b", "-1"], 1, "reach layer 2, but there are 1"),
        (
            "disu",
            [*by_layer[:4], "--quadtree-layers", "3-2", *by_layer[6:], *layers],
            2,
            "must be all, <first>-<last>",
        ),
        (
            "disu",
            [*by_layer[:4], "--quadtree-layers", "02", *by_layer[6:], *layers],
            2,
            "must be all, <first>-<last>",
        ),
        (
            "disu",
            [*by_layer, "--quadtree-layers", "3", *layers],
            2,
            "give a quadtree file",
        ),
        (
            "disu",
            [*by_layer, "--quadtree-layers", "2", *layers],
            2,
            "give a quadtree file",
        ),
    ):
        status, _, errors = run(command, *options, output)
        assert status == code, errors
        assert message in errors

    geopandas = pytest.importorskip("geopandas")
    from shapely.geometry import LineString, Point, Polygon

    for name, shape in (
        ("wells.shp", Point(0.3, 1.7)),
        ("rivers.shp", LineString([(2.5, 0), (2.6, 2)])),
        ("ponds.shp", Polygon([(1.2, 0.2), (1.2, 0.8), (1.8, 0.8), (1.8, 0.2)])),
    ):
        geopandas.GeoDataFrame(geometry=[shape], crs="EPSG:26916").to_file(
            tmp_path / name
        )
    shapes = ["--delr", "4x1", "--delc", "2x1", "--quadtree-level", "2"]
    shapes += [
        "--quadtree-points",
        str(tmp_path / "wells.shp"),
        "--quadtree-level",
        "1",
    ]
    shapes += ["--quadtree-lines", str(tmp_path / "rivers.shp")]
    shapes += ["--quadtree-polygons", str(tmp_path / "ponds.shp")]
    status, out, _ = run("disv", *shapes, output)
    assert status == 0, out
    levels = [
        int(row.split()[3])
        for row in Path(f"{output}.cells").read_text().splitlines()[2:]
    ]
    assert max(levels) == 2 and levels.count(1) > 4
    status, _, errors = run(
        "disv",
        "--delr",
        "4x1",
        "--delc",
        "2x1",
        "--quadtree-lines",
        str(tmp_path / "wells.shp"),
        output,
    )
    assert status == 1
    assert "has no lines" in errors


def test_rectangle_errors(tmp_path):
    output = str(tmp_path / "squares")
    domain = tmp_path / "domain.txt"
    domain.write_text("0 0\n0 2\n2 0\n")
    rectangles = ["--delr", "2x1", "--delc", "2x1"]
    for command, options in (
        ("disv", ["--delr", "2x1"]),
        ("disv", [*rectangles, "--clip", "0"]),
        ("disv", [*rectangles, "--domain", str(domain), "--clip", "1"]),
        ("disv", [*rectangles, "-g", "centroid"]),
        ("disv", ["--delr", "2x", "--delc", "2x1"]),
        ("disu", [*rectangles, "-s", "0"]),
        ("disu", [*rectangles, "-L", output]),
        ("cells", [*rectangles, "-m", "1"]),
        ("dis", []),
        ("dis", [*rectangles, "--domain", str(domain), "--clip", "0"]),
        ("dis", [*rectangles, "--smallest", "1", "--largest", "2"]),
        ("dis", ["--smallest", "1", "--largest", "2"]),
        (
            "dis",
            ["--smallest", "2", "--largest", "1", "--x-length", "1", "--y-length", "1"],
        ),
        ("disv", [*rectangles, "--hole", str(domain)]),
        ("disv", [*rectangles, "--refine-points", str(domain)]),
    ):
        status, _, errors = run(command, *options, output)
        assert status == 2, options
        assert "usage" in errors.lower() or "Run 'mgu -h'" in errors
    # a notch splits the upper right square in two
    notched = tmp_path / "notched.txt"
    notched.write_text("0 0\n0 2\n1.4 2\n1.4 0.8\n1.6 0.8\n1.6 2\n2 2\n2 0\n")
    status, _, errors = run(
        "disv", *rectangles, "--domain", str(notched), "--clip", "0", output
    )
    assert status == 1
    assert "row 1, column 2 more than once" in errors
    (tmp_path / "three.txt").write_text("0 0 0")
    status, _, errors = run(
        "disv", *rectangles, "-b", str(tmp_path / "three.txt"), output
    )
    assert status == 1
    assert "has 3 values, but the grid has 4 cells of 4 rectangles" in errors

    geopandas = pytest.importorskip("geopandas")
    from shapely.geometry import Polygon

    # two polygons are one domain
    geopandas.GeoDataFrame(
        geometry=[
            Polygon([(0, 0), (0, 1), (1, 1), (1, 0)]),
            Polygon([(1, 1), (1, 2), (2, 2), (2, 1)]),
        ],
        crs="EPSG:26916",
    ).to_file(tmp_path / "two.shp")
    status, out, _ = run(
        "disv", *rectangles, "--domain", str(tmp_path / "two.shp"), output
    )
    assert status == 0
    assert "2 cells" in out
    # a polygon with a hole in a shapefile leaves the hole out
    geopandas.GeoDataFrame(
        geometry=[
            Polygon(
                [(0, 0), (0, 2), (2, 2), (2, 0)],
                [[(0.2, 1.2), (0.8, 1.2), (0.8, 1.8), (0.2, 1.8)]],
            )
        ],
        crs="EPSG:26916",
    ).to_file(tmp_path / "holed.shp")
    status, out, _ = run(
        "disv", *rectangles, "--domain", str(tmp_path / "holed.shp"), output
    )
    assert status == 0
    assert "3 cells" in out


def test_split_errors(tmp_path):
    base, centers, _ = layer_files(tmp_path)
    partition = tmp_path / "submodels.txt"
    partition.write_text("1\n" * len(centers))
    for options in (["-f", "usg"], ["-g", "centroid", "-s", "0"]):
        status, _, errors = run("disu", *options, "-P", str(partition), base)
        assert status == 2
        assert "-P and -M are for" in errors
    (tmp_path / "zero.txt").write_text("0\n" * len(centers))
    status, _, errors = run("disv", "-P", str(tmp_path / "zero.txt"), base)
    assert status == 1
    assert "the submodel 0 in " in errors and "is not numbered from 1" in errors
    status, _, errors = run("disu", "-P", str(partition), "-L", base, base)
    assert status == 2
    assert "-P and -M are for" in errors
    status, _, errors = run("disv", "-P", "", base)
    assert status == 2
    (tmp_path / "short.txt").write_text("1 2")
    status, _, errors = run("disv", "-P", str(tmp_path / "short.txt"), base)
    assert status == 1
    assert "short.txt has 2 submodel values" in errors
    (tmp_path / "big.txt").write_text(f"{10**9}\n" * len(centers))
    status, _, errors = run("disv", "-P", str(tmp_path / "big.txt"), base)
    assert status == 1
    assert "is more than the" in errors
    for options in (["-M", "1"], ["-M", "two"], ["-P", str(partition), "-M", "2"]):
        status, _, errors = run("disv", *options, base)
        assert status == 2
    status, _, errors = run("disu", "-f", "usg", "-M", "2", base)
    assert status == 2
    assert "-P and -M are for" in errors
    (tmp_path / "gap.txt").write_text("2\n" * len(centers))
    status, _, errors = run("disv", "-P", str(tmp_path / "gap.txt"), base)
    assert status == 1
    assert "submodel 1 has no cells in " in errors


def read_gnc(name):
    """The NUMGNC and NUMALPHAJ of a MODFLOW 6 GNC file, and its rows."""
    lines = [line.split() for line in open(name) if line.strip() and line[0] != "#"]
    dimensions = {
        line[0]: int(line[1]) for line in lines if line[0] in ("NUMGNC", "NUMALPHAJ")
    }
    start = lines.index(["BEGIN", "GNCDATA"]) + 1
    end = lines.index(["END", "GNCDATA"])
    return dimensions, lines[start:end]


def test_ghost_nodes(tmp_path):
    base, _, options = layer_files(tmp_path)
    status, output, _ = run("disv", "-n", *options, base)
    assert status == 0
    assert output.endswith(f"{base}.gnc: not written, no ghost nodes, 0 left out\n")
    assert not os.path.exists(f"{base}.gnc")

    # the triangles' own middle layer cut out of the northeast corner
    assert run("disv", "-g", "centroid", base)[0] == 0
    centers = [(cell[1], cell[2]) for cell in read_disv(f"{base}.disv")[2]]
    cut = [0 if x > 2.5 and y > 2.5 else 1 for x, y in centers]
    (tmp_path / "triangles.txt").write_text(" ".join(map(str, cut)))
    options = [*options[:2], "-b", "5", "-b", "3", "-b", "0", "-i", "1", "-i"]
    options += [str(tmp_path / "triangles.txt"), "-i", "1"]
    status, output, _ = run("disv", "-g", "centroid", "--ghost-nodes", *options, base)
    assert status == 0
    dimensions, rows = read_gnc(f"{base}.gnc")
    count = dimensions["NUMGNC"]
    assert output.endswith(f"{base}.gnc: {count} ghost nodes, 0 left out\n")
    assert dimensions["NUMALPHAJ"] == 2
    assert len(rows) == count > 0
    # each in a layer and with its cells active in it
    idomain = read_arrays(f"{base}.disv")["IDOMAIN"]
    for row in rows:
        cellids = [(int(row[i]), int(row[i + 1])) for i in range(0, 8, 2)]
        assert len({layer for layer, _ in cellids}) == 1
        for layer, cell in cellids:
            # a CONSTANT layer has one value
            values = idomain[layer - 1]
            assert values[0 if len(values) == 1 else cell - 1] > 0
        assert 0.0 <= float(row[8]) + float(row[9]) <= 1.0 + 1e-12

    status, output, _ = run("disu", "-g", "centroid", "-n", *options, base)
    assert status == 0
    assert output.endswith(f"{base}.gnc: {count} ghost nodes, 0 left out\n")
    node_rows = [line.split() for line in open(f"{base}.nodes")][2:]
    nodes = {(int(r[1]), int(r[2])): int(r[0]) for r in node_rows}
    as_nodes = [
        [str(nodes[(int(row[i]), int(row[i + 1]))]) for i in range(0, 8, 2)] + row[8:]
        for row in rows
    ]
    assert read_gnc(f"{base}.gnc") == ({"NUMGNC": count, "NUMALPHAJ": 2}, as_nodes)

    status, output, _ = run("disu", "-g", "centroid", "-f", "usg", "-n", *options, base)
    assert status == 0
    lines = [line.split() for line in open(f"{base}.gnc")]
    assert lines[0][0] == "#"
    assert lines[1] == ["0", "0", str(count), "2", "0", "0", "0"]
    assert lines[2:] == as_nodes


def test_hybrid_grid(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.05", "-q", "28", "-D", base)[0] == 0
    base += ".1"
    status, output, _ = run("disv", "-g", "hybrid", "-V", "2", "-d", "0.3", "-n", base)
    assert status == 0
    lines = open(f"{base}.cells").read().splitlines()
    assert lines[0] == "# cell, 1 and its vertex or 0 and its triangle, and attributes"
    rows = [line.split() for line in lines[2:]]
    assert len(rows) == int(lines[1].split()[0])
    assert {row[1] for row in rows} == {"0", "1"}
    voronoi = {int(row[2]) for row in rows if row[1] == "1"}
    # the vertices of the hole's segments, marked 2 in the .poly file
    poly = [line.split() for line in open(f"{base}.poly")]
    count = int(poly[1][0])
    hole = {int(v) for row in poly[2 : 2 + count] if row[3] == "2" for v in row[1:3]}
    assert hole and hole <= voronoi
    assert f"{base}.gnc: " in output and os.path.exists(f"{base}.gnc")
    for arguments, reason in (
        (["-g", "hybrid"], "give -V for each marker"),
        (["-V", "2"], "-V and -d are for a hybrid grid"),
        (["-g", "hybrid", "-V", "2", "-d", "-1"], "must not be negative"),
    ):
        status, _, error = run("disv", *arguments, base)
        assert status == 2
        assert reason in error


def read_cells(output):
    """The cells, starts, and lengths cells prints, after its comment."""
    lines = output.splitlines()
    assert lines[0].startswith("# cell, start, and length along ")
    rows = [line.split() for line in lines[1:]]
    return [(int(cell), float(start), float(length)) for cell, start, length in rows]


def interior_edge(base):
    """The ends of the first edge two triangles of a mesh share."""
    nodes = [line.split() for line in open(f"{base}.node")]
    xy = {
        int(row[0]): (row[1], row[2]) for row in nodes[1:] if row and row[0][0] != "#"
    }
    seen = set()
    for row in [line.split() for line in open(f"{base}.ele")][1:]:
        if not row or row[0][0] == "#":
            continue
        corners = [int(v) for v in row[1:4]]
        for i in range(3):
            edge = tuple(sorted((corners[i], corners[(i + 1) % 3])))
            if edge in seen:
                return [xy[edge[0]], xy[edge[1]]]
            seen.add(edge)
    raise AssertionError("no edge is shared")


def test_cells(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-q", "25", "-D", base)[0] == 0
    # from outside the box to beyond it, through 3 of the box and none of the
    # hole, which it misses
    (tmp_path / "line.txt").write_text("# x y\n-1 0.5\n\n4 0.5  # east of the box\n")
    status, output, _ = run("cells", "-l", str(tmp_path / "line.txt"), f"{base}.1")
    assert status == 0
    cells = read_cells(output)
    assert cells[0][1] == pytest.approx(1.0)
    assert sum(length for _, _, length in cells) == pytest.approx(3.0)
    for (_, start, length), (_, next_start, _) in itertools.pairwise(cells):
        assert next_start == pytest.approx(start + length)
    vertex_total = vertex_count(f"{base}.1")
    assert all(1 <= cell <= vertex_total for cell, _, _ in cells)
    # a point of the box's corner and one outside it
    (tmp_path / "points.txt").write_text("0 0\n5 5\n")
    status, output, errors = run(
        "cells", "-p", str(tmp_path / "points.txt"), f"{base}.1"
    )
    assert status == 0
    assert errors.endswith("warning: point 1 at (5, 5) is outside the grid\n")
    rows = [line.split() for line in output.splitlines()[1:]]
    assert [row[0] for row in rows] == ["1", "2"]
    assert int(rows[0][1]) >= 1
    assert rows[1][1] == "0"
    for grid in ("voronoi", "centroid"):
        status, output, _ = run("cells", "-g", grid, "-m", "1", f"{base}.1")
        assert status == 0
        cells = read_cells(output)
        assert sum(length for _, _, length in cells) == pytest.approx(12.0)
        assert len({cell for cell, _, _ in cells}) == len(cells)
    # the boundary has one cell along each part, so none is shared
    status, output, _ = run("cells", "-g", "centroid", "-s", "-m", "1", f"{base}.1")
    assert status == 0
    rows = [line.split() for line in output.splitlines()[1:]]
    assert {row[3] for row in rows} == {"0"}
    assert sum(float(row[2]) for row in rows) == pytest.approx(12.0)
    # along an edge two triangles share, in both, each marked shared
    edge = interior_edge(f"{base}.1")
    (tmp_path / "edge.txt").write_text("".join(f"{x} {y}\n" for x, y in edge))
    status, output, _ = run(
        "cells", "-g", "centroid", "-s", "-l", str(tmp_path / "edge.txt"), f"{base}.1"
    )
    assert status == 0
    rows = [line.split() for line in output.splitlines()[1:]]
    assert len(rows) == 2
    assert rows[0][0] != rows[1][0]
    assert [row[3] for row in rows] == ["1", "1"]


def test_cells_errors(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-D", base)[0] == 0
    (tmp_path / "bad.txt").write_text("0 0\n1\n")
    status, _, errors = run("cells", "-l", str(tmp_path / "bad.txt"), f"{base}.1")
    assert status == 1
    assert "bad.txt line 2: expected x and y" in errors
    status, _, errors = run("cells", "-m", "7", f"{base}.1")
    assert status == 1
    assert "no segment of the mesh has marker 7" in errors


def node_numbers(base):
    """The DISU node of each (layer, cell) in a .nodes file."""
    rows = [line.split() for line in open(f"{base}.nodes")][2:]
    return {(int(r[1]), int(r[2])): int(r[0]) for r in rows}


def test_layer_cells(tmp_path):
    base, centers, options = layer_files(tmp_path)
    assert run("disv", *options, base)[0] == 0
    assert run("disu", *options, base)[0] == 0
    nodes = node_numbers(base)
    top = read_arrays(f"{base}.disv")["TOP"]
    # a cell outside the thin band and the cut corner, and one in the corner
    cell = next(i for i, (x, y) in enumerate(centers) if 1.2 < x < 2.2 and y < 0.9)
    corner = next(i for i, (x, y) in enumerate(centers) if x > 2.7 and y > 2.7)
    x, y = centers[cell]
    (tmp_path / "well.txt").write_text(f"{x} {y} {top[cell] + 1}\n{x} {y} -1\n")
    status, output, _ = run(
        "layer-cells", *options, "-l", str(tmp_path / "well.txt"), base
    )
    assert status == 0
    lines = output.splitlines()
    assert (
        lines[0]
        == f"# layer, cell, node, start, and length along {tmp_path / 'well.txt'}"
    )
    parts = [line.split() for line in lines[1:]]
    assert [(int(p[0]), int(p[1])) for p in parts] == [(k, cell + 1) for k in (1, 2, 3)]
    assert [int(p[2]) for p in parts] == [nodes[(k, cell + 1)] for k in (1, 2, 3)]
    starts = [float(p[3]) for p in parts]
    lengths = [float(p[4]) for p in parts]
    assert starts[0] == pytest.approx(1.0)
    assert lengths == pytest.approx([top[cell] - 5.0, 2.0, 3.0])

    cx, cy = centers[corner]
    (tmp_path / "points.txt").write_text(
        f"{x} {y} 5\n{cx} {cy} 4\n{x} {y} {top[cell] + 0.5}\n9 9 1\n"
    )
    status, output, _ = run(
        "layer-cells", *options, "-p", str(tmp_path / "points.txt"), base
    )
    assert status == 0
    rows = [line.split() for line in output.splitlines()[1:]]
    assert rows == [
        ["1", "1", str(cell + 1), str(nodes[(1, cell + 1)])],
        ["2", "2", str(corner + 1), "0"],
        ["3", "0", "0", "0"],
        ["4", "0", "0", "0"],
    ]


def test_layer_cells_errors(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-D", base)[0] == 0
    (tmp_path / "flat.txt").write_text("0.5 0.5\n1 1\n")
    status, _, errors = run(
        "layer-cells", "-l", str(tmp_path / "flat.txt"), f"{base}.1"
    )
    assert status == 1
    assert "flat.txt line 1: expected x, y, and z" in errors
    for options in ([], ["-l", "a.txt", "-p", "b.txt"]):
        status, _, errors = run("layer-cells", *options, f"{base}.1")
        assert status == 2
        assert "layer-cells: give one of -l and -p" in errors


def test_split_shapefile(tmp_path):
    geopandas = pytest.importorskip("geopandas")
    from shapely.geometry import Polygon

    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-q", "28", base)[0] == 0
    # east first, so it is submodel 1
    polygons = [
        Polygon([(1.37, -1), (4, -1), (4, 4), (1.37, 4)]),
        Polygon([(-1, -1), (1.37, -1), (1.37, 4), (-1, 4)]),
    ]
    geopandas.GeoDataFrame(geometry=polygons, crs="EPSG:26916").to_file(
        tmp_path / "parts.shp"
    )
    output = str(tmp_path / "split")
    status, out, _ = run(
        "disv",
        "-g",
        "centroid",
        "-P",
        str(tmp_path / "parts.shp"),
        "-o",
        output,
        f"{base}.1",
    )
    assert status == 0
    assert "split.1-2.gwfgwf" in out

    def rows(name):
        lines = Path(name).read_text().splitlines()[1:]
        return [line.split() for line in lines if line.split()[:1] != ["#"]]

    node_x = {row[0]: float(row[1]) for row in rows(f"{base}.1.node")}
    # each triangle's centroid's x
    x = [sum(node_x[v] for v in row[1:4]) / 3 for row in rows(f"{base}.1.ele")]
    for model, east in ((1, True), (2, False)):
        whole = rows(f"{output}.{model}.cells")[1:]
        assert whole
        assert all((x[int(row[1]) - 1] > 1.37) == east for row in whole)
    geopandas.GeoDataFrame(geometry=polygons[:1], crs="EPSG:26916").to_file(
        tmp_path / "east.shp"
    )
    status, _, errors = run(
        "disv", "-g", "centroid", "-P", str(tmp_path / "east.shp"), f"{base}.1"
    )
    assert status == 1
    assert "is in no polygon" in errors
    # a record with a hole, and one away from the grid
    holed = Polygon(
        [(-1, -1), (4, -1), (4, 4), (-1, 4)],
        [[(1.2, 1.2), (1.8, 1.2), (1.8, 1.8), (1.2, 1.8)]],
    )
    away = Polygon([(10, 10), (11, 10), (11, 11), (10, 11)])
    for name, shapes, expected in (
        ("holed", [holed], "record 1 of "),
        ("away", [*polygons, away], "record 3 of "),
    ):
        geopandas.GeoDataFrame(geometry=shapes, crs="EPSG:26916").to_file(
            tmp_path / f"{name}.shp"
        )
        status, _, errors = run(
            "disu", "-g", "centroid", "-P", str(tmp_path / f"{name}.shp"), f"{base}.1"
        )
        assert status == 1
        assert expected in errors
        assert (
            "has a hole" if name == "holed" else "holds the centroid of no cell"
        ) in errors


def test_layer_cells_shapefile(tmp_path):
    geopandas = pytest.importorskip("geopandas")
    from shapely.geometry import LineString, Point

    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.1", "-q", "28", "-D", base)[0] == 0
    options = ["-t", "10", "-b", "5", "-b", "0"]
    lines = [[(0.5, 0.5, 9.0), (2.5, 0.7, 2.0)], [(2.2, 2.6, 11.0), (2.2, 2.6, 1.0)]]
    points = [(0.5, 0.5, 9.0), (2.5, 0.7, 2.0), (2.2, 2.6, 5.0)]
    crs = "EPSG:26916"
    geopandas.GeoDataFrame(
        geometry=[LineString(line) for line in lines], crs=crs
    ).to_file(tmp_path / "wells.shp")
    geopandas.GeoDataFrame(geometry=[Point(p) for p in points], crs=crs).to_file(
        tmp_path / "ends.shp"
    )
    for i, line in enumerate(lines):
        text = "\n".join(" ".join(map(str, p)) for p in line)
        (tmp_path / f"line{i}.txt").write_text(text)
    (tmp_path / "ends.txt").write_text("\n".join(" ".join(map(str, p)) for p in points))

    status, output, _ = run(
        "layer-cells", *options, "-l", str(tmp_path / "wells.shp"), f"{base}.1"
    )
    assert status == 0
    sections = output.split("# ")[1:]
    assert len(sections) == 2
    for i, section in enumerate(sections):
        heading, *rows = section.splitlines()
        assert heading.endswith(f"wells.shp line {i + 1}, from row {i}")
        status, text, _ = run(
            "layer-cells", *options, "-l", str(tmp_path / f"line{i}.txt"), f"{base}.1"
        )
        assert status == 0
        assert rows == text.splitlines()[1:]
    status, output, _ = run(
        "layer-cells", *options, "-p", str(tmp_path / "ends.shp"), f"{base}.1"
    )
    assert status == 0
    status, text, _ = run(
        "layer-cells", *options, "-p", str(tmp_path / "ends.txt"), f"{base}.1"
    )
    assert output.splitlines()[1:] == text.splitlines()[1:]

    geopandas.GeoDataFrame(geometry=[Point(1, 1)], crs=crs).to_file(
        tmp_path / "flat.shp"
    )
    status, _, errors = run(
        "layer-cells", "-p", str(tmp_path / "flat.shp"), f"{base}.1"
    )
    assert status == 1
    assert "flat.shp has no z, which layer-cells needs" in errors


def test_guide_commands(tmp_path):
    guide = Path(__file__).resolve().parents[2] / "doc" / "UserGuide"
    valley = runpy.run_path(str(guide / "valley.py"))
    lines = (guide / "valley_commands.txt").read_text().splitlines()
    # the scripts of the guide's folder, which import valley.py from beside
    # them, and the program
    scripts = [line.split() for line in lines if line.startswith("python ")]
    commands = [line.split() for line in lines if not line.startswith("python ")]
    # the scripts find the module as the tests do
    environment = {**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}
    outputs = {}
    for words in (line.split() for line in lines):
        if words[0] == "python":
            arguments = [sys.executable, str(guide / words[1]), *words[2:]]
        else:
            assert words[0] == "mgu"
            arguments = [PROGRAM, *words[1:]]
        result = subprocess.run(
            arguments,
            capture_output=True,
            text=True,
            check=False,
            cwd=tmp_path,
            env=environment,
        )
        assert result.returncode == 0, result.stderr
        outputs[" ".join(words[1:])] = result.stdout
    assert [script[1] for script in scripts] == ["valley_files.py"] * 2
    # the grid file, and the cells of each stream, the boundary, and the wells
    assert (tmp_path / "valley.2.disv").stat().st_size > 0
    # the layers, from the surfaces at the mesh's vertices, with cells of the
    # clay passing flow between the aquifers
    disu = commands[[c[1] for c in commands].index("disu")]
    layers = outputs[" ".join(disu[1:])]
    assert layers.startswith("valley.2.disu: ")
    assert " in 3 layers of " in layers
    assert int(layers.split(", ")[-1].split()[0]) > 0

    def rows(command):
        output = outputs[f"cells {command} valley.2"]
        return [line.split() for line in output.splitlines() if line[:1] != "#"]

    # a line passes through a cell centered on each of its points, and the
    # boundary through one on each corner
    assert len(rows("-l river.txt")) >= len(valley["RIVER"])
    assert len(rows("-l tributary.txt")) >= len(valley["TRIBUTARY"])
    assert len(rows("-m 1")) >= len(valley["BOUNDARY"])
    # each well in a cell of its own
    wells = [int(row[1]) for row in rows("-p wells.txt")]
    assert len(wells) == len(valley["WELLS"])
    assert min(wells) > 0 and len(set(wells)) == len(wells)
    # the .poly file gave the wells, the regions, and the markers
    node = (tmp_path / "valley.1.node").read_text().split("\n")
    vertices = {
        (float(w[1]), float(w[2])): int(w[-1])
        for w in (line.split() for line in node[1:])
        if w
    }
    assert all(vertices[well] == 1 for well in valley["WELLS"])
    # the second well's screen, in each of the three layers, as in valley.py
    screen = [
        line.split()
        for line in outputs[" ".join(commands[-1][1:])].splitlines()
        if line[:1] != "#"
    ]
    assert commands[-1][1] == "layer-cells"
    assert [int(row[0]) for row in screen] == [1, 2, 3]
    assert [float(row[4]) for row in screen] == pytest.approx(
        valley["screens"][1].lengths.tolist()
    )
    assert all(int(row[2]) > 0 for row in screen)
    ele = [line.split() for line in (tmp_path / "valley.1.ele").read_text().split("\n")]
    assert ele[0][2] == "1"
    attributes = {float(w[4]) for w in ele[1:] if w}
    assert attributes == {valley["AQUIFER"], valley["LAKE_REGION"]}
    poly = [
        line.split() for line in (tmp_path / "valley.1.poly").read_text().split("\n")
    ]
    segment_count = int(poly[1][0])
    markers = {int(w[3]) for w in poly[2 : 2 + segment_count]}
    marker_names = ("BOUNDARY_MARKER", "RIVER_MARKER", "LAKE_MARKER")
    assert markers == {valley[name] for name in marker_names}
    # the commands use the values of valley.py
    options = {(c[1], c[i]): c[i + 1] for c in commands for i in range(2, len(c) - 1)}
    assert float(options["generate", "-a"]) == valley["MAXIMUM_AREA"]
    assert float(options["generate", "-q"]) == valley["MINIMUM_ANGLE"]
    assert float(options["generate", "-s"]) == valley["BOUNDARY_SPACING"]
    assert float(options["refine", "-A"]) == valley["MAXIMUM_ANGLE"]
    assert float(options["improve", "-A"]) == valley["IMPROVE_ANGLE"]
    assert int(options["cells", "-m"]) == valley["BOUNDARY_MARKER"]
    assert float(disu[disu.index("-b") + 1]) == valley["UPPER_BOTTOM"]
    assert float(options["disu", "-m"]) == valley["MINIMUM_THICKNESS"]
    # layer-cells uses the layers of disu
    assert commands[-1][2 : commands[-1].index("-l")] == disu[2:-1]


def test_generate_shapefiles(tmp_path):
    geopandas = pytest.importorskip("geopandas")
    import mgu
    import numpy as np
    from shapely.geometry import LineString, MultiPoint, Point, Polygon

    square = [(0, 0), (10, 0), (10, 10), (0, 10)]
    hole = [(6, 6), (8, 6), (8, 8), (6, 8)]
    frames = {
        "areas": geopandas.GeoDataFrame(
            {"marker": [1], "spacing": [2.0]},
            geometry=[Polygon(square, [hole])],
            crs="EPSG:26916",
        ),
        "river": geopandas.GeoDataFrame(
            {"marker": [2]},
            geometry=[LineString([(1, 5), (5, 3), (9, 5)])],
            crs="EPSG:26916",
        ),
        "regions": geopandas.GeoDataFrame(
            {"zone": [1.0, 2.0], "area": [0.5, 0.0]},
            geometry=[MultiPoint([(2, 8)]), MultiPoint([(5, 1)])],
            crs="EPSG:26916",
        ),
        "wells": geopandas.GeoDataFrame(
            geometry=[Point(3, 3), Point(7, 2)], crs="EPSG:26916"
        ),
        # a point in the hole the polygon's hole makes
        "inside": geopandas.GeoDataFrame(geometry=[Point(7, 7)], crs="EPSG:26916"),
    }
    for name, frame in frames.items():
        frame.to_file(tmp_path / f"{name}.shp")
    shapefile = {name: str(tmp_path / f"{name}.shp") for name in frames}
    base = str(tmp_path / "model")
    status, output, errors = run(
        *("generate", "-a", "1", "-q", "28", "-D", "-o", base),
        *(
            "--marker",
            "marker",
            "--feature-spacing",
            "spacing",
            "-f",
            shapefile["areas"],
        ),
        # the values are the areas' only, so the river's marker is 0
        *("-f", shapefile["river"]),
        *("--attribute", "zone", "--area-limit", "area", "-r", shapefile["regions"]),
        *("-f", shapefile["wells"], "-H", shapefile["inside"], str(tmp_path / "none")),
    )
    assert status == 0, errors
    assert output.startswith(f"{base}: ")

    geometry = mgu.Geometry()
    values = {"marker": "marker", "spacing": "spacing"}
    geometry.add_features(mgu.read_features(shapefile["areas"], **values))
    geometry.add_features(mgu.read_features(shapefile["river"]))
    regions = mgu.read_features(
        shapefile["regions"], attribute="zone", area_limit="area"
    )
    geometry.add_features(regions, points="regions")
    geometry.add_features(mgu.read_features(shapefile["wells"]))
    geometry.add_features(mgu.read_features(shapefile["inside"]), points="holes")
    mesh = mgu.generate(
        geometry, maximum_area=1, minimum_angle=28, conforming_delaunay=True
    )
    node = np.loadtxt(f"{base}.node", skiprows=1, comments="#", ndmin=2)
    ele = np.loadtxt(f"{base}.ele", skiprows=1, comments="#", ndmin=2)
    np.testing.assert_array_equal(node[:, 1:3], mesh.vertices)
    np.testing.assert_array_equal(ele[:, 1:4] - 1, mesh.triangles)
    np.testing.assert_array_equal(ele[:, 4:], mesh.attributes)
    # the wells are kept in place, and the regions are in the .poly file
    wells = [tuple(row[1:3]) for row in node if row[3] == 1]
    assert set(wells) == {(3.0, 3.0), (7.0, 2.0)}
    # the segments and their markers, and the regions and the hole
    rows = [line.split() for line in open(f"{base}.poly") if line.strip()]
    segment_count = int(rows[1][0])
    segments = np.array(rows[2 : 2 + segment_count], dtype=float)
    np.testing.assert_array_equal(segments[:, 1:3] - 1, mesh.segments)
    np.testing.assert_array_equal(segments[:, 3], mesh.segment_markers)
    assert 0 in mesh.segment_markers and 1 in mesh.segment_markers
    holes = rows[2 + segment_count]
    assert holes[0] == "1"
    assert rows[3 + segment_count][1:] == ["7", "7"]
    assert rows[5 + segment_count][1:] == ["2", "8", "1", "0.5"]

    status, output, _ = run("cells", "-l", shapefile["river"], base)
    assert status == 0
    assert output.splitlines()[0] == (
        f"# cell, start, and length along {shapefile['river']} line 1, from row 0"
    )
    cells = read_cells(output)
    assert sum(length for _, _, length in cells) == pytest.approx(2 * math.hypot(4, 2))
    status, output, _ = run("cells", "-p", shapefile["wells"], base)
    assert status == 0
    assert [line.split()[0] for line in output.splitlines()[1:]] == ["1", "2"]

    for arguments, reason in (
        (
            ("--marker", "zone", "-f", shapefile["areas"]),
            "the marker field zone is not in the .dbf file",
        ),
        (
            ("--marker", "1.5", "-f", shapefile["areas"]),
            "the marker 1.5 is not a whole",
        ),
    ):
        status, _, errors = run("generate", "-o", base, *arguments, str(tmp_path / "x"))
        assert status == 1
        assert reason in errors
    status, _, errors = run("cells", "-l", shapefile["wells"], base)
    assert status == 1
    assert "has no lines" in errors
    # a value after the last shapefile is for none
    status, _, errors = run("generate", "-f", shapefile["areas"], "--marker", "2", base)
    assert status == 2
    assert "give --marker, --feature-spacing, --attribute, and --area-limit" in errors


def test_negative_markers(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY.replace(" 2\n", " -2\n"))
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.05", "-q", "28", "-D", base)[0] == 0
    status, output, errors = run("cells", "-m", "-2", f"{base}.1")
    assert status == 0, errors
    assert sum(row[2] for row in read_cells(output)) == pytest.approx(4.0)
    status, _, errors = run("disv", "-g", "hybrid", "-V", "-2", f"{base}.1")
    assert status == 0, errors


def test_hybrid_no_marker(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.05", "-D", base)[0] == 0
    status, _, errors = run("disv", "-g", "hybrid", "-V", "7", f"{base}.1")
    assert status == 1
    assert "no segment of the mesh has marker 7" in errors
    assert not os.path.exists(f"{base}.1.cells")


def test_disu_layer_meshes_base(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.05", "-q", "28", "-D", base)[0] == 0
    output = str(tmp_path / "layered")
    options = ["-t", "10", "-b", "5", "-L", f"{base}.1", "-b", "0", "-L", f"{base}.1"]
    status, _, errors = run("disu", *options, output)
    assert status == 0, errors
    assert os.path.exists(f"{output}.disu")


def test_output_same_file(tmp_path):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.5", "-D", base)[0] == 0
    status, _, errors = run("quality", "-o", f"{base}.1", f"{base}.1")
    assert status == 0, errors
    assert os.path.exists(f"{base}.1.quality")
    if not os.path.exists(str(tmp_path / "BOX.1.node")):
        pytest.skip("the file system tells case apart")
    before = open(f"{base}.1.ele").read()
    status, _, errors = run(
        "refine", "-a", "0.05", "-o", str(tmp_path / "BOX.1"), f"{base}.1"
    )
    assert status == 2
    assert "would replace the input" in errors
    assert open(f"{base}.1.ele").read() == before


def test_number_names(tmp_path, monkeypatch):
    (tmp_path / "box.poly").write_text(BOX_POLY)
    base = str(tmp_path / "box")
    assert run("generate", "-a", "0.5", "-D", base)[0] == 0
    cells = vertex_count(f"{base}.1")
    (tmp_path / "inf").write_text("10\n" * cells)
    monkeypatch.chdir(tmp_path)
    status, _, errors = run("disv", "-t", "inf", "-b", "0", f"{base}.1")
    assert status == 0, errors
