"""Time each step of modflow-grid-utils and record its peak memory on inputs of
increasing size.

Each case, a step at a size, runs in a process of its own, which builds the
step's inputs, then runs the step and reports its time, the time spent in
the library's C API, the cells it gives, and the process's peak memory and
its rise during the step, which is 0 for a step that needs less memory than
building its inputs did; a command's memory is the program's own on macOS,
while on Linux it can include the memory of the process that started it.
POSIX only (resource and wait4). The results are written
to a JSON file, and --compare prints a later run beside an earlier one.
"""

import argparse
import json
import math
import os
import platform
import resource
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import mgu  # noqa: E402

# a square model area, its side in meters, with a boundary of many points
# as a shapefile of a real boundary has, a river across it, and wells
SIDE = 10000.0
BOUNDARY_MARKER = 1
RIVER_MARKER = 2
WELL_COUNT = 10
# the boundary's points for each cell along a side, so a detailed boundary
# grows with the grid
BOUNDARY_POINTS_PER_CELL = 4
# the distance from the river of the hybrid grid's Voronoi cells, in cells
HYBRID_CELLS = 2.0
# the fraction of the model area a hole of merged triangles covers
MERGED_FRACTION = 0.04
LAYER_TOP = 100.0
LAYER_BOTTOMS = [50.0, 0.0]
SUBMODEL_COUNT = 4
# a step whose time grows faster than this power of its cells is reported
LARGEST_GROWTH = 1.2
# the cell counts aimed at; the meshes give about these many triangles
SIZES = (10000, 100000, 1000000)
QUICK_SIZES = (1000, 10000)
PROGRAM = os.environ.get("MGU_PROGRAM", str(ROOT / "bin" / "mgu"))


def peak_megabytes():
    """The process's peak resident memory in megabytes."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # bytes on macOS, kilobytes on Linux
    return peak / 2**20 if sys.platform == "darwin" else peak / 2**10


class TimedApi:
    """The library, with the time spent in its calls added up."""

    def __init__(self, api):
        self._api = api
        self.seconds = 0.0

    def __getattr__(self, name):
        function = getattr(self._api, name)
        if not callable(function):
            return function

        def timed(*arguments):
            start = time.perf_counter()
            try:
                return function(*arguments)
            finally:
                self.seconds += time.perf_counter() - start

        return timed


class Model:
    """The inputs of the steps for a size, each built when first needed."""

    def __init__(self, size, folder):
        self.size = size
        self.folder = Path(folder)
        # the side of a cell of that many cells over the square
        self.cell = SIDE / math.sqrt(size)
        self._built = {}

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        if name not in self._built:
            self._built[name] = getattr(self, "make_" + name)()
        return self._built[name]

    def make_boundary(self):
        count = max(16, int(4 * BOUNDARY_POINTS_PER_CELL * SIDE / self.cell))
        turn = np.linspace(0.0, 2.0 * np.pi, count, endpoint=False)
        # a square-ish outline with a wavy edge
        radius = 0.45 * SIDE * (1.0 + 0.01 * np.sin(37.0 * turn))
        squareness = np.maximum(np.abs(np.cos(turn)), np.abs(np.sin(turn)))
        radius = radius / squareness
        return np.column_stack(
            [0.5 * SIDE + radius * np.cos(turn), 0.5 * SIDE + radius * np.sin(turn)]
        )

    def make_river(self):
        x = np.linspace(0.1 * SIDE, 0.9 * SIDE, 200)
        return np.column_stack([x, 0.5 * SIDE + 0.1 * SIDE * np.sin(x / SIDE * 9.0)])

    def make_wells(self):
        turn = np.linspace(0.0, 2.0 * np.pi, WELL_COUNT, endpoint=False)
        return np.column_stack(
            [0.5 * SIDE + 0.25 * SIDE * np.cos(turn), 0.3 * SIDE + 0.1 * np.sin(turn)]
        )

    def make_geometry(self):
        geometry = mgu.Geometry()
        geometry.add_polygon(self.boundary, marker=BOUNDARY_MARKER)
        geometry.add_line(self.river, spacing=self.cell, marker=RIVER_MARKER)
        geometry.add_points(self.wells)
        return geometry

    def make_area(self):
        # a triangle of this area gives about one Voronoi cell per cell
        return 0.5 * self.cell**2

    def make_mesh(self):
        return mgu.generate(
            self.geometry,
            maximum_area=self.area,
            minimum_angle=30.0,
            conforming_delaunay=True,
        )

    def make_refined(self):
        return mgu.refine(
            self.mesh, minimum_angle=30.0, maximum_angle=100.0, conforming_delaunay=True
        )

    def make_improved(self):
        return mgu.improve(self.refined, maximum_angle=90.0)

    def make_voronoi(self):
        return mgu.voronoi_grid(self.mesh)

    def make_triangles(self):
        return mgu.triangle_grid(self.improved, "centroid")

    def make_hybrid_vertices(self):
        return mgu.feature_vertices(
            self.improved, [RIVER_MARKER], HYBRID_CELLS * self.cell
        )

    def make_layers(self):
        return mgu.grid_layers(self.triangles, LAYER_TOP, LAYER_BOTTOMS)

    def make_voronoi_layers(self):
        return mgu.grid_layers(self.voronoi, LAYER_TOP, LAYER_BOTTOMS)

    def make_split_levels(self):
        # split once near the wells
        centers = self.triangles.centers
        distance = np.min(
            np.hypot(
                *(centers[:, None, :] - self.wells[None, :, :]).transpose(2, 0, 1)
            ),
            axis=1,
        )
        return (distance < 0.05 * SIDE).astype(int)

    def make_submodels(self):
        return self.voronoi_layers.balanced_submodels(SUBMODEL_COUNT)

    def make_halves(self):
        # two basins sharing the points of the divide at x = SIDE / 2
        count = int(SIDE / self.cell)
        divide = np.column_stack(
            [np.full(count + 1, 0.5 * SIDE), np.linspace(0.0, SIDE, count + 1)]
        )
        edge = np.linspace(0.0, 0.5 * SIDE, count // 2 + 1)
        meshes = []
        for west in (True, False):
            x = edge if west else 0.5 * SIDE + edge
            south = np.column_stack([x, np.zeros_like(x)])
            north = np.column_stack([x[::-1], np.full_like(x, SIDE)])
            side = (
                np.column_stack(
                    [np.zeros(count + 1), np.linspace(SIDE, 0.0, count + 1)]
                )
                if west
                else np.column_stack(
                    [np.full(count + 1, SIDE), np.linspace(0.0, SIDE, count + 1)]
                )
            )
            if west:
                ring = np.vstack([south[:-1], divide[:-1], north[:-1], side[:-1]])
            else:
                ring = np.vstack([south[:-1], side[:-1], north[:-1], divide[::-1][:-1]])
            geometry = mgu.Geometry()
            geometry.add_polygon(ring, marker=BOUNDARY_MARKER)
            meshes.append(
                mgu.generate(
                    geometry,
                    maximum_area=self.area,
                    minimum_angle=30.0,
                    conforming_delaunay=True,
                    boundary_points=False,
                )
            )
        return meshes

    def make_widths(self):
        return [self.cell] * round(SIDE / self.cell)

    def make_structured(self):
        return mgu.structured_grid(self.widths, self.widths)

    def make_patch(self):
        # the rectangles in a square hole in the middle, and its triangles
        half = 0.5 * math.sqrt(MERGED_FRACTION) * SIDE
        low, high = 0.5 * SIDE - half, 0.5 * SIDE + half
        low = math.floor(low / self.cell) * self.cell
        high = math.ceil(high / self.cell) * self.cell
        centers = self.structured.centers
        inside = np.all((centers > low) & (centers < high), axis=1)
        square = [(low, low), (high, low), (high, high), (low, high)]
        geometry = mgu.Geometry()
        geometry.add_polygon(square, spacing=0.5 * self.cell)
        mesh = mgu.generate(
            geometry, maximum_area=0.1 * self.cell**2, minimum_angle=30.0
        )
        return inside, mgu.triangle_grid(mesh, "centroid")

    def make_quadtree_widths(self):
        # coarse rectangles split twice near the features, so the cells are
        # about the size aimed at
        return [4.0 * self.cell] * round(SIDE / (4.0 * self.cell))

    def make_points(self):
        generator = np.random.default_rng(1)
        return generator.uniform(0.1 * SIDE, 0.9 * SIDE, (max(10, self.size // 10), 2))

    def make_files(self):
        """The .poly file, the domain, and the river, for the commands."""
        base = self.folder / "model"
        boundary = self.boundary
        river = self.river
        points = np.vstack([boundary, river])
        lines = [f"{len(points)} 2 0 1"]
        lines += [f"{k + 1} {x:.17g} {y:.17g} 0" for k, (x, y) in enumerate(points)]
        count = len(boundary)
        segments = [(k, (k + 1) % count, BOUNDARY_MARKER) for k in range(count)]
        segments += [
            (count + k, count + k + 1, RIVER_MARKER) for k in range(len(river) - 1)
        ]
        lines.append(f"{len(segments)} 1")
        lines += [
            f"{k + 1} {a + 1} {b + 1} {m}" for k, (a, b, m) in enumerate(segments)
        ]
        lines.append("0")
        Path(f"{base}.poly").write_text("\n".join(lines) + "\n")
        np.savetxt(self.folder / "domain.txt", boundary)
        np.savetxt(self.folder / "river.txt", river)
        np.savetxt(self.folder / "wells.txt", self.wells)
        return base

    def make_command_mesh(self):
        base = self.files
        run(["generate", "-D", "-q", "30", "-a", f"{self.area:.17g}", str(base)])
        return Path(f"{base}.1")


# the peak memory in megabytes of the last program run
program_peak = 0.0


def run(arguments):
    """Run the program, keeping its own peak memory, and raise an error with
    its output if it fails."""
    global program_peak
    with tempfile.TemporaryFile("w+") as output:
        process = subprocess.Popen([PROGRAM, *arguments], stdout=output, stderr=output)
        _, status, usage = os.wait4(process.pid, 0)
        process.returncode = os.waitstatus_to_exitcode(status)
        # bytes on macOS, kilobytes on Linux
        divisor = 2**20 if sys.platform == "darwin" else 2**10
        program_peak = usage.ru_maxrss / divisor
        if process.returncode != 0:
            output.seek(0)
            raise RuntimeError(f"exit {process.returncode}: {output.read()}")


def cells_of(result):
    """The cells a step gives, if it gives a grid or layers of one."""
    if isinstance(result, mgu.Grid):
        return len(result.cells)
    if isinstance(result, mgu.Mesh):
        return len(result.triangles)
    if isinstance(result, tuple) and result and isinstance(result[0], mgu.Grid):
        return len(result[0].cells)
    return None


# each step, given the model, gives its result; the model's inputs are built
# before the step is timed
STEPS = {
    "generate": (
        ("geometry",),
        lambda m: mgu.generate(
            m.geometry,
            maximum_area=m.area,
            minimum_angle=30.0,
            conforming_delaunay=True,
        ),
    ),
    "refine": (
        ("mesh",),
        lambda m: mgu.refine(
            m.mesh, minimum_angle=30.0, maximum_angle=100.0, conforming_delaunay=True
        ),
    ),
    "improve": (("refined",), lambda m: mgu.improve(m.refined, maximum_angle=90.0)),
    "voronoi grid": (("mesh",), lambda m: mgu.voronoi_grid(m.mesh)),
    "triangle grid": (
        ("improved",),
        lambda m: mgu.triangle_grid(m.improved, "centroid"),
    ),
    "hybrid grid": (
        ("improved", "hybrid_vertices"),
        lambda m: mgu.hybrid_grid(m.improved, m.hybrid_vertices),
    ),
    "structured grid": (("widths",), lambda m: mgu.structured_grid(m.widths, m.widths)),
    "structured in domain": (
        ("widths", "boundary"),
        lambda m: mgu.structured_grid(m.widths, m.widths, domain=m.boundary),
    ),
    "structured cut": (
        ("widths", "boundary"),
        lambda m: mgu.structured_grid(m.widths, m.widths, domain=m.boundary, clip=0.1),
    ),
    "merged grid": (
        ("structured", "patch"),
        lambda m: mgu.merge_grids([m.structured.select(~m.patch[0]), m.patch[1]]),
    ),
    "graded spacing": (
        ("wells",),
        lambda m: mgu.graded_spacing(
            0.0, SIDE, list(m.wells[:, 0]), 0.25 * m.cell, 1.2, 4.0 * m.cell
        ),
    ),
    "quadtree grid": (
        ("quadtree_widths", "wells", "river", "boundary"),
        lambda m: mgu.quadtree_grid(
            m.quadtree_widths,
            m.quadtree_widths,
            features=[("point", m.wells, 3), ("line", m.river, 2)],
            domain=m.boundary,
        ),
    ),
    "connections": (("triangles",), lambda m: mgu.cell_connections(m.triangles)),
    "quality": (("triangles",), lambda m: mgu.grid_quality(m.triangles)),
    "layers": (
        ("triangles",),
        lambda m: mgu.grid_layers(m.triangles, LAYER_TOP, LAYER_BOTTOMS),
    ),
    "ghost nodes": (("layers",), lambda m: m.layers.ghost_nodes()),
    "disu": (("layers",), lambda m: m.layers.disu_arguments()),
    "split layers": (
        ("triangles", "split_levels"),
        lambda m: mgu.split_layers(
            m.triangles,
            [np.zeros_like(m.split_levels), m.split_levels],
            LAYER_TOP,
            LAYER_BOTTOMS,
        ),
    ),
    "voronoi layers": (
        ("voronoi",),
        lambda m: mgu.voronoi_layers([m.voronoi, m.voronoi], LAYER_TOP, LAYER_BOTTOMS),
    ),
    "cells along line": (
        ("voronoi", "river"),
        lambda m: mgu.cells_along_line(m.voronoi, m.river),
    ),
    "cells on segments": (
        ("voronoi", "mesh"),
        lambda m: mgu.cells_on_segments(m.voronoi, m.mesh, BOUNDARY_MARKER),
    ),
    "cells at points": (
        ("voronoi", "points"),
        lambda m: mgu.cells_at_points(m.voronoi, m.points),
    ),
    "join": (("halves",), lambda m: mgu.join(m.halves)),
    "balanced submodels": (
        ("voronoi_layers",),
        lambda m: m.voronoi_layers.balanced_submodels(SUBMODEL_COUNT),
    ),
    "split submodels": (
        ("voronoi_layers", "submodels"),
        lambda m: m.voronoi_layers.split(m.submodels),
    ),
    "write disv": (
        ("voronoi",),
        lambda m: mgu.write_disv(
            m.folder / "model.disv", m.voronoi, LAYER_TOP, LAYER_BOTTOMS
        ),
    ),
    "write geojson": (
        ("voronoi",),
        lambda m: mgu.write_geojson(m.folder / "model.geojson", m.voronoi),
    ),
    "write vtk": (
        ("voronoi_layers",),
        lambda m: mgu.write_vtk(m.folder / "model.vtk", m.voronoi_layers),
    ),
    "command generate": (
        ("files", "area"),
        lambda m: run(
            ["generate", "-D", "-q", "30", "-a", f"{m.area:.17g}", str(m.files)]
        ),
    ),
    "command disv": (
        ("command_mesh",),
        lambda m: run(
            ["disv", "-t", "100", "-b", "50", "-b", "0", str(m.command_mesh)]
        ),
    ),
    "command disu ghost nodes": (
        ("command_mesh",),
        lambda m: run(
            [
                "disu",
                "-g",
                "centroid",
                "-n",
                "-t",
                "100",
                "-b",
                "50",
                "-b",
                "0",
                str(m.command_mesh),
            ]
        ),
    ),
    "command dis": (
        ("files", "widths"),
        lambda m: run(
            [
                "dis",
                "--delr",
                f"{len(m.widths)}x{m.cell!r}",
                "--delc",
                f"{len(m.widths)}x{m.cell!r}",
                "--domain",
                str(m.folder / "domain.txt"),
                "-t",
                "100",
                "-b",
                "50",
                "-b",
                "0",
                "-o",
                str(m.folder / "rows"),
                str(m.folder / "rows"),
            ]
        ),
    ),
}

# steps that need METIS, which a build may leave out
METIS_STEPS = {"balanced submodels", "split submodels"}


def run_case(step, size):
    """Run one step at one size in this process and return its record."""
    needs, function = STEPS[step]
    with tempfile.TemporaryDirectory() as folder:
        model = Model(size, folder)
        for name in needs:
            getattr(model, name)
        api = TimedApi(mgu._api())
        mgu._loaded = api
        before = peak_megabytes()
        start = time.perf_counter()
        result = function(model)
        seconds = time.perf_counter() - start
        after = peak_megabytes()
        if step.startswith("command"):
            # the program's own memory, since it runs in a process of its own
            before, after = 0.0, program_peak
    return {
        "step": step,
        "size": size,
        "cells": cells_of(result),
        "seconds": seconds,
        "c_seconds": api.seconds,
        "peak_mb": after,
        "step_mb": max(0.0, after - before),
    }


def growth(records):
    """The power of the cells (or size) that each step's time grows with,
    from its two largest sizes."""
    rates = {}
    for step in STEPS:
        rows = sorted(
            (r for r in records if r["step"] == step and "seconds" in r),
            key=lambda r: r["size"],
        )
        if len(rows) < 2:
            continue
        low, high = rows[-2], rows[-1]
        count = lambda r: r["cells"] or r["size"]  # noqa: E731
        if low["seconds"] <= 1e-3 or count(high) == count(low):
            continue
        rates[step] = math.log(high["seconds"] / low["seconds"]) / math.log(
            count(high) / count(low)
        )
    return rates


def print_table(records, earlier=None):
    by_case = {(r["step"], r["size"]): r for r in earlier or []}
    print(
        f"{'step':26}{'size':>9}{'cells':>10}{'s':>9}{'C s':>9}{'peak MB':>9}"
        f"{'step MB':>9}" + ("  before s" if earlier else "")
    )
    for r in records:
        if "error" in r:
            print(f"{r['step']:26}{r['size']:>9}  {r['error']}")
            continue
        line = (
            f"{r['step']:26}{r['size']:>9}{r['cells'] or '':>10}"
            f"{r['seconds']:9.3f}{r['c_seconds']:9.3f}{r['peak_mb']:9.0f}"
            f"{r['step_mb']:9.0f}"
        )
        old = by_case.get((r["step"], r["size"]))
        if old and "seconds" in old:
            line += f"{old['seconds']:10.3f}"
        print(line)
    for step, rate in growth(records).items():
        if rate > LARGEST_GROWTH:
            print(f"{step}: time grows as cells^{rate:.2f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sizes", type=int, nargs="+", help="cell counts aimed at")
    parser.add_argument("--quick", action="store_true", help=f"sizes {QUICK_SIZES}")
    parser.add_argument(
        "--steps", nargs="+", choices=sorted(STEPS), help="steps to run"
    )
    parser.add_argument(
        "--output", type=Path, help="write the results to this JSON file"
    )
    parser.add_argument("--compare", type=Path, help="an earlier results file")
    parser.add_argument(
        "--timeout", type=float, default=1800.0, help="seconds per case"
    )
    parser.add_argument("--case", nargs=2, help=argparse.SUPPRESS)
    options = parser.parse_args()
    if options.case:
        print(json.dumps(run_case(options.case[0], int(options.case[1]))))
        return
    sizes = options.sizes or (QUICK_SIZES if options.quick else SIZES)
    steps = options.steps or list(STEPS)
    if not mgu.has_metis():
        steps = [s for s in steps if s not in METIS_STEPS]
    records = []
    for size in sizes:
        for step in steps:
            command = [sys.executable, __file__, "--case", step, str(size)]
            try:
                # a session of its own, so a timeout also stops the program a
                # case runs
                process = subprocess.Popen(
                    command,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                    start_new_session=True,
                )
                try:
                    out, err = process.communicate(timeout=options.timeout)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.communicate()
                    raise
                done = subprocess.CompletedProcess(
                    command, process.returncode, out, err
                )
                lines = done.stdout.strip().splitlines()
                if done.returncode == 0 and lines:
                    record = json.loads(lines[-1])
                else:
                    reason = (done.stderr.strip().splitlines() or ["failed"])[-1]
                    record = {"step": step, "size": size, "error": reason}
            except subprocess.TimeoutExpired:
                record = {"step": step, "size": size, "error": "timed out"}
            records.append(record)
            print(json.dumps(record), file=sys.stderr, flush=True)
    earlier = (
        json.loads(options.compare.read_text())["records"] if options.compare else None
    )
    print_table(records, earlier)
    if options.output:
        machine = {
            "platform": platform.platform(),
            "processor": platform.processor() or platform.machine(),
            "cpus": os.cpu_count(),
            "python": platform.python_version(),
            "threads": mgu.threads(),
        }
        options.output.write_text(
            json.dumps({"machine": machine, "records": records}, indent=1) + "\n"
        )


if __name__ == "__main__":
    main()
