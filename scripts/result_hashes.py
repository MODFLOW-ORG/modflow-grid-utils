"""
Hash the results of the user guide's examples, to show a refactoring leaves
them bit-for-bit identical.

Runs each guide script and hashes every array, mesh, grid, and value it
makes, and what its functions return as make_figures.py calls them (the
models' heads and the GIS files, but not the MODFLOW input files), runs the
command-line example and hashes every file and output it writes, and hashes
the guide's values.tex. Exits 1 if results differ and 2 if a run fails.
Hashes depend on the compiler and platform, so a baseline is compared only
on the machine that wrote it; run `pixi run build` and `pixi run -e doc
build-guide` first.
"""

import argparse
import collections
import collections.abc
import dataclasses
import hashlib
import json
import os
import runpy
import shutil
import subprocess
import sys
import tempfile
import types
from pathlib import Path

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[1]
# the package from the repository, which finds the library `pixi run build`
# installs there
sys.path.insert(0, str(REPOSITORY / "python"))
GUIDE = REPOSITORY / "doc" / "UserGuide"
PROGRAM = (
    REPOSITORY / "bin" / ("triangle-utils.exe" if os.name == "nt" else "triangle-utils")
)
# values that hold no result, left out quietly; others left out are counted
QUIET = (types.ModuleType, types.FunctionType, types.BuiltinFunctionType, type, Path)
NOT_HASHED = collections.Counter()
# the guide's scripts, and what each needs beyond the package
SCRIPTS = {
    "valley.py": None,
    "basins.py": None,
    "gallery.py": None,
    "valley_gis.py": "geopandas",
    "uniform_flow.py": "mf6",
    "well_flow.py": "mf6",
    "valley_model.py": "mf6",
}


# the deepest nesting of containers hashed, past which a value is an error,
# as a sequence that yields a new sequence would recurse forever
MAXIMUM_DEPTH = 64


def digest(value, seen):
    """The SHA-256 of a value: an array's type, shape, and bytes, or the
    digests of a dataclass's fields or a container's items; None for a
    value with no result, such as a module or function."""
    if id(value) in seen:
        return None
    if isinstance(value, np.ndarray):
        array = np.ascontiguousarray(value)
        if array.dtype == object:
            return digest(array.tolist(), seen)
        header = f"{array.dtype.str}{array.shape}".encode()
        return hashlib.sha256(header + array.tobytes()).hexdigest()
    if isinstance(value, (bool, int, float, complex, str, bytes, type(None))):
        return hashlib.sha256(repr(value).encode()).hexdigest()
    if isinstance(value, np.generic):
        return digest(np.asarray(value), seen)
    if len(seen) > MAXIMUM_DEPTH:
        raise RecursionError(
            f"a {type(value).__name__} is nested over {MAXIMUM_DEPTH} deep"
        )
    seen = seen | {id(value)}
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        parts = {
            f.name: digest(getattr(value, f.name), seen)
            for f in dataclasses.fields(value)
        }
    elif isinstance(value, collections.abc.Mapping):
        parts = {repr(key): digest(item, seen) for key, item in value.items()}
    elif isinstance(value, collections.abc.Sequence):
        # such as a grid's Cells
        parts = {str(k): digest(item, seen) for k, item in enumerate(value)}
    else:
        if not isinstance(value, QUIET):
            NOT_HASHED[type(value).__name__] += 1
        return None
    text = json.dumps({key: part for key, part in parts.items() if part is not None})
    return hashlib.sha256(text.encode()).hexdigest()


def available(need):
    """Whether what a script needs is installed."""
    if need is None:
        return True
    if need == "mf6":
        return shutil.which("mf6") is not None
    try:
        __import__(need)
    except ImportError:
        return False
    return True


def script_hashes(workspace):
    """The digest of each result of each guide script, run in a workspace,
    and of the models and files its functions make, as make_figures.py runs
    them."""
    hashes = {}
    namespaces = {}
    sys.path.insert(0, str(GUIDE))
    cwd = os.getcwd()
    os.chdir(workspace)
    try:
        for name, need in SCRIPTS.items():
            if not available(need):
                hashes[name] = f"skipped: no {need}"
                print(f"skipped {name}: no {need}")
                continue
            # as a module, as the tests and make_figures.py run them; the models'
            # results reach values.tex
            namespace = runpy.run_path(str(GUIDE / name))
            namespaces[name] = namespace
            for key in sorted(namespace):
                if key.startswith("_"):
                    continue
                value = digest(namespace[key], frozenset())
                if value is not None:
                    hashes[f"{name}:{key}"] = value
        hashes.update(function_hashes(Path(workspace), namespaces))
    finally:
        os.chdir(cwd)
        sys.path.remove(str(GUIDE))
    return hashes


def function_hashes(workspace, namespaces):
    """The digest of what the guide's functions return and write: the
    valley's GeoJSON and VTK files, and, with MODFLOW 6, the models' runs."""
    hashes = {}
    gis = workspace / "gis"
    gis.mkdir()
    namespaces["valley.py"]["write_for_gis_and_3d"](gis)
    for path in sorted(gis.iterdir()):
        hashes[f"file {path.name}"] = hashlib.sha256(path.read_bytes()).hexdigest()
    if not available("mf6"):
        return hashes
    models = workspace / "models"
    uniform = namespaces["uniform_flow.py"]
    wells = namespaces["well_flow.py"]
    valley_model = namespaces["valley_model.py"]
    results = {
        f"uniform_flow.py:run({gnc})": uniform["run"](models / f"uniform {gnc}", gnc)
        for gnc in (False, True)
    }
    for name, grid in wells["grids"].items():
        results[f"well_flow.py:run({name})"] = wells["run"](
            models / f"well {name}", grid
        )
    results["well_flow.py:refine_by_heads"] = wells["refine_by_heads"](models / "field")
    results["valley_model.py:refine_by_heads"] = valley_model["refine_by_heads"](
        models / "valley"
    )
    for key, result in results.items():
        hashes[key] = digest(result, frozenset())
    return hashes


def command_hashes(workspace):
    """The digest of each output and file of the command-line example."""
    hashes = {}
    environment = {**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}
    for line in (GUIDE / "valley_commands.txt").read_text().splitlines():
        words = line.split()
        if not words:
            continue
        if words[0] == "python":
            arguments = [sys.executable, str(GUIDE / words[1]), *words[2:]]
        else:
            arguments = [str(PROGRAM), *words[1:]]
        result = subprocess.run(
            arguments, capture_output=True, check=False, cwd=workspace, env=environment
        )
        if result.returncode != 0:
            print(f"{line} failed:\n{result.stderr.decode(errors='replace')}")
            sys.exit(2)
        hashes[f"$ {line}"] = hashlib.sha256(result.stdout).hexdigest()
    for path in sorted(Path(workspace).rglob("*")):
        if path.is_file():
            name = str(path.relative_to(workspace))
            hashes[f"file {name}"] = hashlib.sha256(path.read_bytes()).hexdigest()
    return hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument(
        "--output", type=Path, help="write the hashes to this JSON file"
    )
    parser.add_argument(
        "--compare", type=Path, help="compare with a JSON file of hashes"
    )
    arguments = parser.parse_args()

    # a values.tex older than the library the package loads would hide a
    # change, so it is checked before the runs
    from triangle_utils._library import library_path

    values = GUIDE / "values.tex"
    library = library_path()
    if values.exists() and values.stat().st_mtime < library.stat().st_mtime:
        print(f"values.tex is older than {library}; run pixi run -e doc build-guide")
        return 2

    hashes = {}
    with tempfile.TemporaryDirectory() as workspace:
        hashes.update(script_hashes(workspace))
    with tempfile.TemporaryDirectory() as workspace:
        hashes.update(command_hashes(workspace))
    if values.exists():
        hashes["values.tex"] = hashlib.sha256(values.read_bytes()).hexdigest()
    print(f"{len(hashes)} results hashed")
    for name, count in sorted(NOT_HASHED.items()):
        print(f"not hashed: {count} {name}")

    if arguments.output:
        arguments.output.write_text(json.dumps(hashes, indent=1, sort_keys=True) + "\n")
    if arguments.compare:
        baseline = json.loads(arguments.compare.read_text())
        differ = sorted(
            key
            for key in baseline.keys() | hashes.keys()
            if baseline.get(key) != hashes.get(key)
        )
        for key in differ:
            print(f"differs: {key}")
        print(f"{len(differ)} of {len(baseline.keys() | hashes.keys())} results differ")
        return 1 if differ else 0
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as error:
        # a failed run, told apart from results that differ
        print(f"failed: {error!r}")
        sys.exit(2)
