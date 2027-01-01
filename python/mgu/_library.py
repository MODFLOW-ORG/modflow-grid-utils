"""
The C API's functions, status codes, and handles for ctypes.

load() opens the library and declares each function's types: the library
named by the MGU_LIBRARY environment variable, which meson test
sets, or else the one installed beside the module, or else the one
`pixi run build` installs in the repository, or else the one in the
environment, which a conda package installs.
"""

import ctypes
import os
import sys
from pathlib import Path

OK = 0
ERROR = 1
INVALID_ARGUMENT = 2


class Mesh(ctypes.Structure):
    """The opaque mesh."""


class Geometry(ctypes.Structure):
    """The opaque geometry."""


class Grid(ctypes.Structure):
    """The opaque grid."""


class CellLengths(ctypes.Structure):
    """The opaque cell lengths."""


class CellPairs(ctypes.Structure):
    """The opaque cell pairs."""


class Connections(ctypes.Structure):
    """The opaque connections."""


class Layers(ctypes.Structure):
    """The opaque layers."""


class LayerGrids(ctypes.Structure):
    """The opaque split layers."""


class Submodels(ctypes.Structure):
    """The opaque submodels."""


class Features(ctypes.Structure):
    """The opaque features."""


MESH_POINTER = ctypes.POINTER(Mesh)
GEOMETRY_POINTER = ctypes.POINTER(Geometry)
GRID_POINTER = ctypes.POINTER(Grid)
CELL_LENGTHS_POINTER = ctypes.POINTER(CellLengths)
CELL_PAIRS_POINTER = ctypes.POINTER(CellPairs)
CONNECTIONS_POINTER = ctypes.POINTER(Connections)
LAYERS_POINTER = ctypes.POINTER(Layers)
LAYER_GRIDS_POINTER = ctypes.POINTER(LayerGrids)
FEATURES_POINTER = ctypes.POINTER(Features)
SUBMODELS_POINTER = ctypes.POINTER(Submodels)

INT = ctypes.c_int
DOUBLE = ctypes.c_double
INT_ARRAY = ctypes.POINTER(ctypes.c_int)
DOUBLE_ARRAY = ctypes.POINTER(ctypes.c_double)
# added to a smoothing to fix the neighbors of fixed vertices, as in
# mgu.h
FIX_NEIGHBORS = 256
# generate: no point added on the boundary
NO_BOUNDARY_POINTS = 2


class MguWarning(UserWarning):
    """A warning the library reports, such as a feature outside the domain."""


# the result and argument types of each function, by name without its
# mgu_ prefix
SIGNATURES = {
    "last_error": (ctypes.c_char_p, []),
    "warning_count": (INT, []),
    "warning": (ctypes.c_char_p, [INT]),
    "version": (ctypes.c_char_p, []),
    "set_threads": (ctypes.c_int, [ctypes.c_int]),
    "threads": (ctypes.c_int, []),
    "version_numbers": (None, [INT_ARRAY] * 3),
    "triangle_version": (ctypes.c_char_p, []),
    "triangle_release": (ctypes.c_char_p, []),
    "license": (ctypes.c_char_p, []),
    "triangle_copyright": (ctypes.c_char_p, []),
    "mesh_create": (
        INT,
        [INT, DOUBLE_ARRAY, INT, INT_ARRAY, ctypes.POINTER(MESH_POINTER)],
    ),
    "mesh_set_neighbors": (INT, [MESH_POINTER, INT, INT_ARRAY]),
    "mesh_free": (None, [MESH_POINTER]),
    "mesh_counts": (INT, [MESH_POINTER, INT_ARRAY, INT_ARRAY]),
    "mesh_vertices": (INT, [MESH_POINTER, INT, DOUBLE_ARRAY]),
    "mesh_triangles": (INT, [MESH_POINTER, INT, INT_ARRAY]),
    "mesh_triangle_attribute_count": (INT, [MESH_POINTER, INT_ARRAY]),
    "mesh_triangle_attributes": (INT, [MESH_POINTER, INT, DOUBLE_ARRAY]),
    "mesh_area_limit_count": (INT, [MESH_POINTER, INT_ARRAY]),
    "mesh_area_limits": (INT, [MESH_POINTER, INT, DOUBLE_ARRAY]),
    "mesh_neighbors": (INT, [MESH_POINTER, INT, INT_ARRAY]),
    "mesh_segment_count": (INT, [MESH_POINTER, INT_ARRAY]),
    "mesh_segments": (INT, [MESH_POINTER, INT, INT_ARRAY, INT_ARRAY]),
    "mesh_set_segments": (INT, [MESH_POINTER, INT, INT_ARRAY, INT_ARRAY]),
    "mesh_set_triangle_attributes": (INT, [MESH_POINTER, INT, INT, DOUBLE_ARRAY]),
    "mesh_set_area_limits": (INT, [MESH_POINTER, INT, DOUBLE_ARRAY]),
    "mesh_field_area_limits": (
        INT,
        [MESH_POINTER, INT, DOUBLE_ARRAY, DOUBLE, DOUBLE, INT, DOUBLE_ARRAY],
    ),
    "mesh_refine": (
        INT,
        [MESH_POINTER, DOUBLE, DOUBLE, DOUBLE, INT, INT, ctypes.POINTER(MESH_POINTER)],
    ),
    "mesh_count_angles_over": (INT, [MESH_POINTER, DOUBLE, INT_ARRAY]),
    "mesh_set_fixed_vertices": (INT, [MESH_POINTER, INT, INT_ARRAY]),
    "mesh_fixed_vertex_count": (INT, [MESH_POINTER, INT_ARRAY]),
    "mesh_fixed_vertices": (INT, [MESH_POINTER, INT, INT_ARRAY]),
    "mesh_set_input_segments": (INT, [MESH_POINTER, INT, INT_ARRAY]),
    "mesh_input_segment_count": (INT, [MESH_POINTER, INT_ARRAY]),
    "mesh_input_segments": (INT, [MESH_POINTER, INT, INT_ARRAY]),
    "mesh_join": (
        INT,
        [INT, ctypes.POINTER(MESH_POINTER), DOUBLE, ctypes.POINTER(MESH_POINTER)],
    ),
    "mesh_improve": (
        INT,
        [
            MESH_POINTER,
            INT,
            DOUBLE,
            DOUBLE,
            INT,
            DOUBLE,
            DOUBLE,
            ctypes.POINTER(MESH_POINTER),
        ],
    ),
    "mesh_centroid_offsets": (INT, [MESH_POINTER, DOUBLE_ARRAY, DOUBLE_ARRAY]),
    "mesh_move_to_boundary": (INT, [MESH_POINTER, ctypes.POINTER(MESH_POINTER)]),
    "mesh_voronoi_grid": (INT, [MESH_POINTER, ctypes.POINTER(GRID_POINTER)]),
    "mesh_triangle_grid": (INT, [MESH_POINTER, INT, ctypes.POINTER(GRID_POINTER)]),
    "mesh_hybrid_grid": (
        INT,
        [MESH_POINTER, INT, INT_ARRAY, INT, ctypes.POINTER(GRID_POINTER)],
    ),
    "mesh_feature_vertices": (
        INT,
        [MESH_POINTER, INT, INT_ARRAY, DOUBLE, INT, INT_ARRAY],
    ),
    "grid_free": (None, [GRID_POINTER]),
    "grid_counts": (INT, [GRID_POINTER, INT_ARRAY, INT_ARRAY, INT_ARRAY]),
    "grid_vertices": (INT, [GRID_POINTER, INT, DOUBLE_ARRAY]),
    "grid_cells": (INT, [GRID_POINTER, INT, INT_ARRAY, INT, INT_ARRAY]),
    "grid_centers": (INT, [GRID_POINTER, INT, DOUBLE_ARRAY]),
    "grid_sources": (INT, [GRID_POINTER, INT, INT_ARRAY]),
    "grid_vertex_cells": (INT, [GRID_POINTER, INT, INT_ARRAY]),
    "grid_attribute_count": (INT, [GRID_POINTER, INT_ARRAY]),
    "grid_attributes": (INT, [GRID_POINTER, INT, DOUBLE_ARRAY]),
    "grid_write_disv": (
        INT,
        [GRID_POINTER, ctypes.c_char_p, INT, DOUBLE_ARRAY, DOUBLE_ARRAY, INT_ARRAY],
    ),
    "grid_create": (
        INT,
        [
            INT,
            DOUBLE_ARRAY,
            INT,
            INT_ARRAY,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            ctypes.POINTER(GRID_POINTER),
        ],
    ),
    "grid_cells_along_line": (
        INT,
        [GRID_POINTER, INT, DOUBLE_ARRAY, ctypes.POINTER(CELL_LENGTHS_POINTER)],
    ),
    "grid_cells_on_segments": (
        INT,
        [GRID_POINTER, MESH_POINTER, INT, ctypes.POINTER(CELL_LENGTHS_POINTER)],
    ),
    "grid_cells_along_line_both_sides": (
        INT,
        [GRID_POINTER, INT, DOUBLE_ARRAY, INT, ctypes.POINTER(CELL_LENGTHS_POINTER)],
    ),
    "grid_cells_on_segments_both_sides": (
        INT,
        [GRID_POINTER, MESH_POINTER, INT, INT, ctypes.POINTER(CELL_LENGTHS_POINTER)],
    ),
    "grid_cells_at_points": (INT, [GRID_POINTER, INT, DOUBLE_ARRAY, INT_ARRAY]),
    "grid_barrier_pairs": (
        INT,
        [GRID_POINTER, INT, DOUBLE_ARRAY, ctypes.POINTER(CELL_PAIRS_POINTER)],
    ),
    "cell_pairs_free": (None, [CELL_PAIRS_POINTER]),
    "cell_pairs_count": (INT, [CELL_PAIRS_POINTER, INT_ARRAY]),
    "cell_pairs": (
        INT,
        [CELL_PAIRS_POINTER, INT, INT_ARRAY, INT_ARRAY, DOUBLE_ARRAY],
    ),
    "layers_barrier_pairs": (
        INT,
        [LAYERS_POINTER, INT, DOUBLE_ARRAY, ctypes.POINTER(CELL_PAIRS_POINTER)],
    ),
    "layers_fault_pairs": (
        INT,
        [
            LAYERS_POINTER,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            ctypes.POINTER(CELL_PAIRS_POINTER),
        ],
    ),
    "cell_lengths_free": (None, [CELL_LENGTHS_POINTER]),
    "cell_lengths_count": (INT, [CELL_LENGTHS_POINTER, INT_ARRAY]),
    "cell_lengths": (
        INT,
        [CELL_LENGTHS_POINTER, INT, INT_ARRAY, DOUBLE_ARRAY, DOUBLE_ARRAY],
    ),
    "cell_lengths_on_shared_faces": (INT, [CELL_LENGTHS_POINTER, INT, INT_ARRAY]),
    "grid_cell_connections": (
        INT,
        [GRID_POINTER, ctypes.POINTER(CONNECTIONS_POINTER)],
    ),
    "connections_free": (None, [CONNECTIONS_POINTER]),
    "connections_count": (INT, [CONNECTIONS_POINTER, INT_ARRAY, INT_ARRAY]),
    "connections": (
        INT,
        [
            CONNECTIONS_POINTER,
            INT,
            INT_ARRAY,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
        ],
    ),
    "grid_quality": (
        INT,
        [
            GRID_POINTER,
            INT,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            INT_ARRAY,
        ],
    ),
    "grid_values_at_centers": (
        INT,
        [GRID_POINTER, MESH_POINTER, INT, DOUBLE_ARRAY, INT, DOUBLE_ARRAY],
    ),
    "grid_layers": (
        INT,
        [
            GRID_POINTER,
            INT,
            INT,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            INT_ARRAY,
            DOUBLE,
            ctypes.POINTER(LAYERS_POINTER),
        ],
    ),
    "layers_free": (None, [LAYERS_POINTER]),
    "layers_with_elevations": (
        INT,
        [
            LAYERS_POINTER,
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            ctypes.POINTER(LAYERS_POINTER),
        ],
    ),
    "layers_idomain": (INT, [LAYERS_POINTER, INT, INT_ARRAY]),
    "layers_set_connectivity": (INT, [LAYERS_POINTER, INT]),
    "layers_connectivity": (INT, [LAYERS_POINTER, INT_ARRAY]),
    "layers_set_ghost_node_tolerance": (INT, [LAYERS_POINTER, DOUBLE]),
    "layers_ghost_node_tolerance": (INT, [LAYERS_POINTER, DOUBLE_ARRAY]),
    "layers_bottoms": (INT, [LAYERS_POINTER, INT, DOUBLE_ARRAY]),
    "layers_disu_count": (INT, [LAYERS_POINTER, INT_ARRAY, INT_ARRAY]),
    "layers_disu_nodes": (
        INT,
        [LAYERS_POINTER, INT, INT_ARRAY, DOUBLE_ARRAY, DOUBLE_ARRAY, DOUBLE_ARRAY],
    ),
    "layers_disu_connections": (
        INT,
        [
            LAYERS_POINTER,
            INT,
            INT_ARRAY,
            INT,
            INT_ARRAY,
            INT_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
        ],
    ),
    "layers_cell_nodes": (INT, [LAYERS_POINTER, INT, INT_ARRAY]),
    "layers_ghost_node_count": (INT, [LAYERS_POINTER, INT_ARRAY, INT_ARRAY]),
    "grid_set_vertex_cells": (INT, [GRID_POINTER, INT, INT_ARRAY]),
    "grid_set_sources": (INT, [GRID_POINTER, INT, INT_ARRAY]),
    "grid_write_geojson": (
        INT,
        [
            GRID_POINTER,
            ctypes.c_char_p,
            INT,
            ctypes.POINTER(ctypes.c_char_p),
            INT,
            DOUBLE_ARRAY,
        ],
    ),
    "write_vtk": (
        INT,
        [
            ctypes.c_char_p,
            INT,
            DOUBLE_ARRAY,
            INT,
            INT_ARRAY,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            INT,
            ctypes.POINTER(ctypes.c_char_p),
            INT,
            DOUBLE_ARRAY,
        ],
    ),
    "grid_set_attributes": (INT, [GRID_POINTER, INT, INT, DOUBLE_ARRAY]),
    "grid_rotate": (INT, [GRID_POINTER, DOUBLE, DOUBLE, DOUBLE]),
    "grid_structured": (
        INT,
        [
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            DOUBLE,
            DOUBLE,
            INT,
            ctypes.POINTER(GRID_POINTER),
        ],
    ),
    "grid_structured_domain": (
        INT,
        [
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            DOUBLE,
            DOUBLE,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            INT_ARRAY,
            ctypes.POINTER(GRID_POINTER),
        ],
    ),
    "grid_quadtree": (
        INT,
        [
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            DOUBLE,
            DOUBLE,
            INT,
            INT_ARRAY,
            INT_ARRAY,
            INT_ARRAY,
            DOUBLE_ARRAY,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            INT_ARRAY,
            ctypes.POINTER(GRID_POINTER),
        ],
    ),
    "graded_spacing": (
        INT,
        [
            DOUBLE,
            DOUBLE,
            INT,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE,
            DOUBLE,
            DOUBLE,
            INT,
            DOUBLE_ARRAY,
            ctypes.POINTER(INT),
        ],
    ),
    "grids_merge": (
        INT,
        [INT, ctypes.POINTER(GRID_POINTER), DOUBLE, ctypes.POINTER(GRID_POINTER)],
    ),
    "grid_split": (INT, [GRID_POINTER, INT, INT_ARRAY, ctypes.POINTER(GRID_POINTER)]),
    "grid_split_layers": (
        INT,
        [
            GRID_POINTER,
            INT,
            INT,
            INT_ARRAY,
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            INT_ARRAY,
            DOUBLE,
            ctypes.POINTER(LAYER_GRIDS_POINTER),
        ],
    ),
    "voronoi_layers": (
        INT,
        [
            INT,
            ctypes.POINTER(GRID_POINTER),
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            INT_ARRAY,
            DOUBLE,
            ctypes.POINTER(LAYER_GRIDS_POINTER),
        ],
    ),
    "stacked_layers": (
        INT,
        [
            INT,
            ctypes.POINTER(GRID_POINTER),
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            INT_ARRAY,
            DOUBLE,
            ctypes.POINTER(LAYER_GRIDS_POINTER),
        ],
    ),
    "grid_quadtree_layers": (
        INT,
        [
            INT,
            DOUBLE_ARRAY,
            INT,
            DOUBLE_ARRAY,
            DOUBLE,
            DOUBLE,
            INT,
            INT,
            INT_ARRAY,
            INT_ARRAY,
            INT_ARRAY,
            INT_ARRAY,
            DOUBLE_ARRAY,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            INT_ARRAY,
            ctypes.POINTER(GRID_POINTER),
        ],
    ),
    "layer_grids_free": (None, [LAYER_GRIDS_POINTER]),
    "layer_grids_count": (INT, [LAYER_GRIDS_POINTER, INT_ARRAY, INT_ARRAY]),
    "layer_grids_cell_counts": (INT, [LAYER_GRIDS_POINTER, INT, INT_ARRAY]),
    "layer_grids_grid": (
        INT,
        [LAYER_GRIDS_POINTER, INT, ctypes.POINTER(GRID_POINTER)],
    ),
    "layer_grids_top": (INT, [LAYER_GRIDS_POINTER, INT, DOUBLE_ARRAY]),
    "layer_grids_idomain": (INT, [LAYER_GRIDS_POINTER, INT, INT_ARRAY]),
    "layer_grids_bottoms": (INT, [LAYER_GRIDS_POINTER, INT, DOUBLE_ARRAY]),
    "layer_grids_base_cells": (INT, [LAYER_GRIDS_POINTER, INT, INT_ARRAY]),
    "layer_grids_disu_count": (INT, [LAYER_GRIDS_POINTER, INT_ARRAY, INT_ARRAY]),
    "layer_grids_disu_nodes": (
        INT,
        [
            LAYER_GRIDS_POINTER,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
        ],
    ),
    "layer_grids_disu_connections": (
        INT,
        [
            LAYER_GRIDS_POINTER,
            INT,
            INT_ARRAY,
            INT,
            INT_ARRAY,
            INT_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
        ],
    ),
    "layer_grids_ghost_node_count": (
        INT,
        [LAYER_GRIDS_POINTER, INT_ARRAY, INT_ARRAY],
    ),
    "layer_grids_ghost_nodes": (
        INT,
        [LAYER_GRIDS_POINTER, INT, INT_ARRAY, DOUBLE_ARRAY],
    ),
    "layers_ghost_nodes": (INT, [LAYERS_POINTER, INT, INT_ARRAY, DOUBLE_ARRAY]),
    "grid_cell_polygons": (
        INT,
        [GRID_POINTER, INT, INT_ARRAY, DOUBLE_ARRAY, INT, INT_ARRAY],
    ),
    "has_metis": (INT, []),
    "layers_balanced_submodels": (INT, [LAYERS_POINTER, INT, INT, INT_ARRAY]),
    "layers_balanced_submodels_grouped": (
        INT,
        [LAYERS_POINTER, INT, INT, INT, INT_ARRAY, INT_ARRAY, INT_ARRAY, INT_ARRAY],
    ),
    "layers_split": (
        INT,
        [LAYERS_POINTER, INT, INT_ARRAY, ctypes.POINTER(SUBMODELS_POINTER)],
    ),
    "submodels_free": (None, [SUBMODELS_POINTER]),
    "submodels_count": (
        INT,
        [SUBMODELS_POINTER, ctypes.POINTER(INT), ctypes.POINTER(INT)],
    ),
    "submodels_layers": (INT, [SUBMODELS_POINTER, INT, ctypes.POINTER(LAYERS_POINTER)]),
    "submodels_grid": (INT, [SUBMODELS_POINTER, INT, ctypes.POINTER(GRID_POINTER)]),
    "submodels_cells": (INT, [SUBMODELS_POINTER, INT, ctypes.POINTER(INT), INT_ARRAY]),
    "submodels_exchange_count": (
        INT,
        [
            SUBMODELS_POINTER,
            INT,
            ctypes.POINTER(INT),
            ctypes.POINTER(INT),
            ctypes.POINTER(INT),
        ],
    ),
    "submodels_exchange_ghost_nodes": (
        INT,
        [SUBMODELS_POINTER, INT, INT, INT_ARRAY, DOUBLE_ARRAY, ctypes.POINTER(INT)],
    ),
    "submodels_exchange_directions": (
        INT,
        [SUBMODELS_POINTER, INT, INT, INT_ARRAY],
    ),
    "submodels_exchange": (
        INT,
        [SUBMODELS_POINTER, INT, INT] + [INT_ARRAY] * 4 + [DOUBLE_ARRAY] * 4,
    ),
    "layers_cells_at_points": (INT, [LAYERS_POINTER, INT, DOUBLE_ARRAY, INT_ARRAY]),
    "layers_cells_along_line": (
        INT,
        [LAYERS_POINTER, INT, DOUBLE_ARRAY, ctypes.POINTER(CELL_LENGTHS_POINTER)],
    ),
    "geometry_create": (INT, [ctypes.POINTER(GEOMETRY_POINTER)]),
    "geometry_free": (None, [GEOMETRY_POINTER]),
    "geometry_add_polygon": (INT, [GEOMETRY_POINTER, INT, DOUBLE_ARRAY, DOUBLE, INT]),
    "geometry_add_hole_polygon": (
        INT,
        [GEOMETRY_POINTER, INT, DOUBLE_ARRAY, DOUBLE, INT],
    ),
    "geometry_add_line": (INT, [GEOMETRY_POINTER, INT, DOUBLE_ARRAY, DOUBLE, INT]),
    "geometry_add_face_line": (INT, [GEOMETRY_POINTER, INT, DOUBLE_ARRAY, DOUBLE]),
    "geometry_add_face_polygon": (INT, [GEOMETRY_POINTER, INT, DOUBLE_ARRAY, DOUBLE]),
    "geometry_add_hole": (INT, [GEOMETRY_POINTER, DOUBLE, DOUBLE]),
    "geometry_add_region": (INT, [GEOMETRY_POINTER, DOUBLE, DOUBLE, DOUBLE, DOUBLE]),
    "geometry_add_points": (INT, [GEOMETRY_POINTER, INT, DOUBLE_ARRAY]),
    "geometry_add_geometry": (INT, [GEOMETRY_POINTER, GEOMETRY_POINTER]),
    "basin_geometries": (
        INT,
        [
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            INT_ARRAY,
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            ctypes.POINTER(GEOMETRY_POINTER),
        ],
    ),
    "basin_geometries_shared_edges": (
        INT,
        [
            INT,
            INT_ARRAY,
            DOUBLE_ARRAY,
            INT_ARRAY,
            ctypes.c_double,
            ctypes.POINTER(GEOMETRY_POINTER),
        ],
    ),
    "shapefile_read": (
        INT,
        [
            ctypes.c_char_p,
            ctypes.c_char_p,
            INT,
            ctypes.c_char_p,
            DOUBLE,
            ctypes.c_char_p,
            DOUBLE,
            ctypes.c_char_p,
            DOUBLE,
            ctypes.POINTER(FEATURES_POINTER),
        ],
    ),
    "features_free": (None, [FEATURES_POINTER]),
    "features_count": (INT, [FEATURES_POINTER, INT_ARRAY, INT_ARRAY]),
    "features": (
        INT,
        [
            FEATURES_POINTER,
            INT,
            INT_ARRAY,
            INT_ARRAY,
            INT_ARRAY,
            INT,
            DOUBLE_ARRAY,
            INT_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
            DOUBLE_ARRAY,
        ],
    ),
    "features_elevations": (
        INT,
        [FEATURES_POINTER, INT, INT_ARRAY, INT, DOUBLE_ARRAY],
    ),
    "geometry_add_features": (INT, [GEOMETRY_POINTER, FEATURES_POINTER, INT]),
    "geometry_add_ring": (
        INT,
        [GEOMETRY_POINTER, DOUBLE, DOUBLE, DOUBLE, INT, DOUBLE, DOUBLE, INT],
    ),
    "mesh_generate": (
        INT,
        [GEOMETRY_POINTER, DOUBLE, DOUBLE, DOUBLE, INT, ctypes.POINTER(MESH_POINTER)],
    ),
}


# the repository, where `pixi run build` installs the library
REPOSITORY = Path(__file__).resolve().parents[2]


def library_path():
    """The library to load."""
    if os.environ.get("MGU_LIBRARY"):
        return Path(os.environ["MGU_LIBRARY"])
    # the library installed with the package, beside the module
    for name in (
        "libmgu.so",
        "libmgu.dylib",
        "libmgu.dll",
    ):
        bundled = Path(__file__).parent / name
        if bundled.exists():
            return bundled
    # the shared library, or its DLL, which Windows installs in bin, in a
    # clone or in the environment a conda package installs it in
    for root in (REPOSITORY, Path(sys.prefix), Path(sys.prefix) / "Library"):
        for pattern in (
            "lib/libmgu.so",
            "lib/libmgu.dylib",
            "bin/*mgu*.dll",
        ):
            found = sorted(root.glob(pattern))
            if found:
                return found[0]
    raise FileNotFoundError(
        "the modflow-grid-utils library was not found beside the module, in the "
        "repository, or in the environment; reinstall the package, run `pixi run "
        "build` in a clone, or set MGU_LIBRARY to its path"
    )


def load():
    """Open the library and declare its functions."""
    path = library_path()
    # on Windows, the standard search order (winmode 0), which includes PATH,
    # finds the compiler's runtime DLLs a repository build depends on; the
    # package's library, and a conda environment's, whose DLLs are beside it,
    # are loaded with the default order, which searches the library's folder
    bundled = path.parent == Path(__file__).parent
    in_environment = path.resolve().is_relative_to(Path(sys.prefix).resolve())
    winmode = 0 if os.name == "nt" and not (bundled or in_environment) else None
    library = ctypes.CDLL(str(path), winmode=winmode)
    for name, (result, arguments) in SIGNATURES.items():
        function = getattr(library, f"mgu_{name}")
        function.restype = result
        function.argtypes = arguments
    return library


def doubles(values):
    """A ctypes array of doubles."""
    return (ctypes.c_double * len(values))(*values)
