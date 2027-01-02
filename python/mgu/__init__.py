"""
Python access to modflow-grid-utils through its C API.

Meshes and grids go in and out as NumPy arrays; geometry is added to a
Geometry and meshed with generate(), and a grid's vertices and cells are
given in the form FloPy's DISV package takes.
"""

import ctypes
import itertools
import math
import os
import sys
import warnings
from collections.abc import Sequence
from dataclasses import dataclass, field, replace

import numpy as np

from ._features import KINDS, Feature, read_features
from ._library import (
    CELL_LENGTHS_POINTER,
    CELL_PAIRS_POINTER,
    CONNECTIONS_POINTER,
    FEATURES_POINTER,
    FIX_NEIGHBORS,
    GEOMETRY_POINTER,
    GRID_POINTER,
    LAYER_GRIDS_POINTER,
    LAYERS_POINTER,
    MESH_POINTER,
    NO_BOUNDARY_POINTS,
    OK,
    SUBMODELS_POINTER,
    MguWarning,
    load,
)

__all__ = [
    "CellLengths",
    "CellPairs",
    "Cells",
    "Connections",
    "Disu",
    "Error",
    "Exchange",
    "Feature",
    "Geometry",
    "GhostNodes",
    "Grid",
    "GridQuality",
    "LayerCellLengths",
    "LayerCellPairs",
    "LayerCells",
    "LayerGrids",
    "Layers",
    "Mesh",
    "MguWarning",
    "Submodels",
    "barrier_pairs",
    "basin_geometries",
    "cell_connections",
    "cell_polygons",
    "cells_along_line",
    "cells_at_points",
    "cells_on_segments",
    "centroid_offsets",
    "count_angles_over",
    "feature_vertices",
    "field_area_limits",
    "generate",
    "graded_spacing",
    "grid_from_arrays",
    "grid_from_modelgrid",
    "grid_layers",
    "grid_quality",
    "has_metis",
    "hybrid_grid",
    "improve",
    "join",
    "merge_grids",
    "move_to_boundary",
    "quadtree_grid",
    "quadtree_layer_grids",
    "read_features",
    "read_shapefile",
    "refine",
    "refine_by_field",
    "set_threads",
    "split_grid",
    "split_layers",
    "stacked_layers",
    "structured_grid",
    "threads",
    "triangle_grid",
    "values_at_centers",
    "version",
    "voronoi_grid",
    "voronoi_layers",
    "write_disv",
    "write_geojson",
    "write_vtk",
]

# the library once loaded; not named _library, which is the submodule
_loaded = None

# the range of the library's int
INT_MIN = int(np.iinfo(np.intc).min)
INT_MAX = int(np.iinfo(np.intc).max)


def _api():
    """The library, opened on first use."""
    global _loaded
    if _loaded is None:
        _loaded = load()
    return _loaded


_PACKAGE = os.path.dirname(os.path.abspath(__file__))


class Error(RuntimeError):
    """An error the library reports, with its reason."""


def _caller_level():
    # the stack level of the first frame outside the package
    level = 1
    frame = sys._getframe(1)
    while frame is not None and os.path.abspath(frame.f_code.co_filename).startswith(
        _PACKAGE + os.sep
    ):
        frame = frame.f_back
        level += 1
    return level


def _check(status):
    api = _api()
    if status != OK:
        raise Error(api.mgu_last_error().decode())
    for index in range(api.mgu_warning_count()):
        message = api.mgu_warning(index).decode()
        warnings.warn(message, MguWarning, stacklevel=_caller_level())


# _doubles and _ints return the array with its pointer: the array must be kept
# until the call that reads the pointer returns


def _doubles(values):
    array = np.ascontiguousarray(values, dtype=np.float64)
    return array, array.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _ints(values):
    array = np.ascontiguousarray(values, dtype=np.intc)
    return array, array.ctypes.data_as(ctypes.POINTER(ctypes.c_int))


@dataclass(eq=False)
class Mesh:
    """A triangular mesh; indices are zero based."""

    # x and y of each vertex, shape (vertex count, 2)
    vertices: np.ndarray
    # corners of each triangle, counterclockwise, shape (triangle count, 3)
    triangles: np.ndarray
    # attributes of each triangle, shape (triangle count, attribute count)
    attributes: np.ndarray = None
    # the neighbor opposite each corner, or -1, shape (triangle count, 3)
    neighbors: np.ndarray = None
    # segments, shape (segment count, 2), and their markers
    segments: np.ndarray = None
    segment_markers: np.ndarray = None
    # an area limit for each triangle, which improve() keeps and refine()
    # uses, or None; generate() sets those of regions, rings, and
    # maximum_area, and a refined mesh has none
    area_limits: np.ndarray = None
    # vertices improve() must not move, besides those on segments and the
    # boundary, such as wells; generate() sets its points and ring centers
    fixed_vertices: np.ndarray = None
    # the segments as given, shape (count, 2), each from the vertex it was
    # digitized from, before Triangle split them; generate() sets them, and
    # a chain of marked segments runs their way
    input_segments: np.ndarray = None

    def triangle_areas(self):
        """The area of each triangle."""
        corners = self.vertices[self.triangles]
        first = corners[:, 1] - corners[:, 0]
        second = corners[:, 2] - corners[:, 0]
        return 0.5 * (first[:, 0] * second[:, 1] - first[:, 1] * second[:, 0])

    def largest_angles(self):
        """The largest angle of each triangle in degrees."""
        corners = self.vertices[self.triangles]
        largest = np.zeros(len(self.triangles))
        for corner in range(3):
            to_next = corners[:, (corner + 1) % 3] - corners[:, corner]
            to_previous = corners[:, (corner + 2) % 3] - corners[:, corner]
            cross = np.abs(
                to_next[:, 0] * to_previous[:, 1] - to_next[:, 1] * to_previous[:, 0]
            )
            dot = (to_next * to_previous).sum(axis=1)
            largest = np.maximum(largest, np.degrees(np.arctan2(cross, dot)))
        return largest


def _mesh_from_handle(handle):
    """A Mesh with the arrays of a mesh handle."""
    api = _api()
    vertex_count = ctypes.c_int()
    triangle_count = ctypes.c_int()
    _check(
        api.mgu_mesh_counts(
            handle, ctypes.byref(vertex_count), ctypes.byref(triangle_count)
        )
    )
    vertices, vertex_pointer = _doubles(np.zeros((vertex_count.value, 2)))
    _check(api.mgu_mesh_vertices(handle, vertex_count, vertex_pointer))
    triangles, triangle_pointer = _ints(np.zeros((triangle_count.value, 3)))
    _check(api.mgu_mesh_triangles(handle, triangle_count, triangle_pointer))
    attribute_count = ctypes.c_int()
    _check(api.mgu_mesh_triangle_attribute_count(handle, ctypes.byref(attribute_count)))
    attributes, attribute_pointer = _doubles(
        np.zeros((triangle_count.value, attribute_count.value))
    )
    _check(api.mgu_mesh_triangle_attributes(handle, attributes.size, attribute_pointer))
    limit_count = ctypes.c_int()
    _check(api.mgu_mesh_area_limit_count(handle, ctypes.byref(limit_count)))
    limits = None
    if limit_count.value:
        limits, limit_pointer = _doubles(np.zeros(limit_count.value))
        _check(api.mgu_mesh_area_limits(handle, limit_count, limit_pointer))
    neighbors, neighbor_pointer = _ints(np.zeros((triangle_count.value, 3)))
    _check(api.mgu_mesh_neighbors(handle, triangle_count, neighbor_pointer))
    segment_count = ctypes.c_int()
    _check(api.mgu_mesh_segment_count(handle, ctypes.byref(segment_count)))
    segments, segment_pointer = _ints(np.zeros((segment_count.value, 2)))
    markers, marker_pointer = _ints(np.zeros(segment_count.value))
    _check(
        api.mgu_mesh_segments(handle, segment_count, segment_pointer, marker_pointer)
    )
    fixed_count = ctypes.c_int()
    _check(api.mgu_mesh_fixed_vertex_count(handle, ctypes.byref(fixed_count)))
    fixed, fixed_pointer = _ints(np.zeros(fixed_count.value))
    _check(api.mgu_mesh_fixed_vertices(handle, fixed_count, fixed_pointer))
    given_count = ctypes.c_int()
    _check(api.mgu_mesh_input_segment_count(handle, ctypes.byref(given_count)))
    given, given_pointer = _ints(np.zeros((given_count.value, 2)))
    _check(api.mgu_mesh_input_segments(handle, given_count, given_pointer))
    return Mesh(
        vertices,
        triangles,
        attributes,
        neighbors,
        segments,
        markers,
        fixed_vertices=fixed,
        input_segments=given,
        area_limits=limits,
    )


def _integers(values, name):
    """An int array; ValueError if a value is not a whole number."""
    array = np.asarray(values)
    if array.size and not np.issubdtype(array.dtype, np.integer):
        if not np.issubdtype(array.dtype, np.number) or np.any(
            array != np.round(array)
        ):
            raise ValueError(f"{name} must be whole numbers")
    if array.size and (array.min() < INT_MIN or array.max() > INT_MAX):
        raise ValueError(f"{name} must be from {INT_MIN} to {INT_MAX}")
    return array.astype(np.intc)


def _int(value, name):
    """A whole number for an int argument; ValueError if it does not fit."""
    try:
        whole = int(value)
    except (OverflowError, ValueError):
        whole = None
    if whole is None or whole != value or not INT_MIN <= whole <= INT_MAX:
        raise ValueError(f"{name} must be a whole number from {INT_MIN} to {INT_MAX}")
    return whole


def _float(value, name):
    """A float for a double argument; ValueError if it is not a number."""
    if isinstance(value, (str, bytes)):
        raise ValueError(f"{name} must be a number, not {value!r}")
    try:
        return float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{name} must be a number, not {value!r}") from None


def _rows(values, columns, name, dtype):
    """An array of rows of the given number of columns; ValueError if it is not."""
    array = (
        _integers(values, name) if dtype is np.intc else np.asarray(values, dtype=dtype)
    )
    if array.ndim != 2 or array.shape[1] != columns:
        raise ValueError(f"{name} must have {columns} columns, not shape {array.shape}")
    return array


def _check_length(values, length, name, what):
    """ValueError unless an array has one value or row for each item."""
    if len(values) != length:
        raise ValueError(
            f"{name} has {len(values)} rows, but there are {length} {what}"
        )


def _to_handle(mesh):
    """A new mesh handle with the arrays of a Mesh; free it after use."""
    api = _api()
    # each array is checked before the library reads from it
    vertices, vertex_pointer = _doubles(_rows(mesh.vertices, 2, "vertices", np.float64))
    triangles, triangle_pointer = _ints(_rows(mesh.triangles, 3, "triangles", np.intc))
    count = len(triangles)
    attributes = None
    if mesh.attributes is not None and np.size(mesh.attributes) > 0:
        attributes = np.asarray(mesh.attributes, dtype=np.float64)
        if attributes.ndim == 1:
            attributes = attributes.reshape(-1, 1)
        if attributes.ndim != 2:
            raise ValueError(
                f"attributes must have 1 or 2 dimensions, not {attributes.ndim}"
            )
        _check_length(attributes, count, "attributes", "triangles")
    segments = markers = None
    if mesh.segments is not None and len(mesh.segments) > 0:
        segments = _rows(mesh.segments, 2, "segments", np.intc)
        if mesh.segment_markers is not None:
            markers = _integers(mesh.segment_markers, "segment_markers").reshape(-1)
            _check_length(markers, len(segments), "segment_markers", "segments")
    elif mesh.segment_markers is not None and len(mesh.segment_markers) > 0:
        raise ValueError("segment_markers are given without segments")
    fixed = None
    if mesh.fixed_vertices is not None:
        fixed = _integers(mesh.fixed_vertices, "fixed_vertices").reshape(-1)
    limits = None
    if mesh.area_limits is not None:
        limits = np.asarray(mesh.area_limits, dtype=np.float64).reshape(-1)
        _check_length(limits, count, "area_limits", "triangles")

    handle = MESH_POINTER()
    _check(
        api.mgu_mesh_create(
            len(vertices), vertex_pointer, count, triangle_pointer, ctypes.byref(handle)
        )
    )
    try:
        if attributes is not None:
            attributes, pointer = _doubles(attributes)
            _check(
                api.mgu_mesh_set_triangle_attributes(
                    handle, count, attributes.shape[1], pointer
                )
            )
        if segments is not None:
            segments, pointer = _ints(segments)
            marker_pointer = None
            if markers is not None:
                markers, marker_pointer = _ints(markers)
            _check(
                api.mgu_mesh_set_segments(
                    handle, len(segments), pointer, marker_pointer
                )
            )
        if limits is not None:
            limits, pointer = _doubles(limits)
            _check(api.mgu_mesh_set_area_limits(handle, count, pointer))
        if fixed is not None:
            fixed, pointer = _ints(fixed)
            _check(api.mgu_mesh_set_fixed_vertices(handle, len(fixed), pointer))
        if mesh.input_segments is not None and len(mesh.input_segments):
            given, pointer = _ints(
                _rows(mesh.input_segments, 2, "input_segments", np.intc)
            )
            _check(api.mgu_mesh_set_input_segments(handle, len(given), pointer))
    except BaseException:
        api.mgu_mesh_free(handle)
        raise
    return handle


class _GeometryHandle:
    """A geometry handle the library made, freed with this object."""

    def __init__(self, handle):
        self._as_parameter_ = handle

    def __del__(self):
        try:
            _api().mgu_geometry_free(self._as_parameter_)
        except Exception:
            pass

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self


@dataclass(eq=False)
class Geometry:
    """What to mesh; each method adds a feature, with points as (x, y) rows."""

    _features: list = field(default_factory=list, init=False, repr=False)

    # each feature's points and values are copied and checked when it is
    # added, so changing the caller's arrays later changes nothing

    def _add_chain(self, name, points, spacing, marker):
        points = np.array(_rows(points, 2, "points", np.float64))
        self._features.append(
            (name, "points", points, float(spacing), _int(marker, "marker"))
        )

    def add_polygon(self, points, spacing=0.0, marker=0):
        """Add a boundary or internal boundary the mesh follows."""
        self._add_chain("geometry_add_polygon", points, spacing, marker)

    def add_hole_polygon(self, points, spacing=0.0, marker=0):
        """Add a polygon whose inside, and everything in it, is not meshed."""
        self._add_chain("geometry_add_hole_polygon", points, spacing, marker)

    def add_line(self, points, spacing=0.0, marker=0):
        """Add an open line the mesh follows, such as a river."""
        self._add_chain("geometry_add_line", points, spacing, marker)

    def add_face_line(self, points, spacing):
        """Add an open line that the faces of a Voronoi grid of the mesh follow,
        such as a fault for HFB, from vertex pairs about spacing apart."""
        points = np.array(_rows(points, 2, "points", np.float64))
        self._features.append(
            ("geometry_add_face_line", "points", points, float(spacing))
        )

    def add_face_polygon(self, points, spacing):
        """Add a polygon that the faces of a Voronoi grid of the mesh follow,
        such as a lake's shore or a zone, so each cell is wholly inside or
        outside it."""
        points = np.array(_rows(points, 2, "points", np.float64))
        self._features.append(
            ("geometry_add_face_polygon", "points", points, float(spacing))
        )

    def add_hole(self, x, y):
        """Add a point inside a hole bounded by the polygons."""
        self._features.append(
            ("geometry_add_hole", None, _float(x, "x"), _float(y, "y"))
        )

    def add_region(self, x, y, attribute=0.0, area_limit=0.0):
        """Add a region by a point inside it, up to the segments around it."""
        self._features.append(
            (
                "geometry_add_region",
                None,
                _float(x, "x"),
                _float(y, "y"),
                _float(attribute, "attribute"),
                _float(area_limit, "area_limit"),
            )
        )

    def add_points(self, points):
        """Add points the mesh includes as vertices."""
        points = np.array(_rows(points, 2, "points", np.float64))
        self._features.append(("geometry_add_points", "points", points))

    def add_ring(
        self, x, y, radius, point_count, attribute=0.0, area_limit=0.0, marker=0
    ):
        """Add a ring of finer triangles around a point, such as a well."""
        self._features.append(
            (
                "geometry_add_ring",
                None,
                _float(x, "x"),
                _float(y, "y"),
                _float(radius, "radius"),
                _int(point_count, "point_count"),
                _float(attribute, "attribute"),
                _float(area_limit, "area_limit"),
                _int(marker, "marker"),
            )
        )

    def add_features(self, features, points="vertices"):
        """Add features, such as those of read_features(), with point features
        as "vertices", "regions", or "holes".

        Polygons, hole polygons, and lines get their spacing and marker
        whatever points is, and regions their attribute and area limit."""
        if points not in ("vertices", "regions", "holes"):
            raise ValueError(
                f'points must be "vertices", "regions", or "holes", not {points!r}'
            )
        # added to a new geometry first, so an error adds nothing
        staged = Geometry()
        vertices = []
        for feature in features:
            if feature.kind not in KINDS:
                raise ValueError(f"{feature.kind!r} is not a kind of feature")
            if feature.kind != "point":
                add = getattr(staged, f"add_{feature.kind}")
                add(
                    feature.points,
                    spacing=float(feature.spacing),
                    marker=feature.marker,
                )
                continue
            for x, y in _rows(feature.points, 2, "points", np.float64):
                if points == "vertices":
                    vertices.append((x, y))
                elif points == "regions":
                    staged.add_region(
                        x, y, float(feature.attribute), float(feature.area_limit)
                    )
                else:
                    staged.add_hole(x, y)
        # in one call, after the other features
        if vertices:
            staged.add_points(vertices)
        self._features.extend(staged._features)

    def _handle(self):
        """A new geometry handle with the features; free it after use."""
        api = _api()
        handle = GEOMETRY_POINTER()
        _check(api.mgu_geometry_create(ctypes.byref(handle)))
        try:
            for name, kind, *arguments in self._features:
                function = getattr(api, f"mgu_{name}")
                if kind is None:
                    _check(function(handle, *arguments))
                    continue
                points, pointer = _doubles(arguments[0])
                _check(function(handle, len(points), pointer, *arguments[1:]))
        except BaseException:
            api.mgu_geometry_free(handle)
            raise
        return handle


def basin_geometries(basins, divides, spacing, markers=None):
    """The geometry of each basin, to mesh with generate(...,
    boundary_points=False) and join so the divides lie on Voronoi faces.

    The basins must share their common edges point for point, and the divides,
    lines along the edges two basins share, must be two spacings apart; with
    divides None, each run of shared edges is a divide."""
    api = _api()
    basin_rows = [np.array(_rows(b, 2, "basin", np.float64)) for b in basins]
    if markers is None:
        markers = [0] * len(basin_rows)
    markers = [_int(m, "marker") for m in markers]
    _check_length(markers, len(basin_rows), "markers", "basin")

    def joined(rows):
        offsets = np.zeros(len(rows) + 1, dtype=np.intc)
        offsets[1:] = np.cumsum([len(r) for r in rows])
        points = np.concatenate(rows) if rows else np.zeros((0, 2))
        return offsets, points

    basin_offsets, basin_points = joined(basin_rows)
    basin_offsets, basin_offset_pointer = _ints(basin_offsets)
    basin_points, basin_point_pointer = _doubles(basin_points)
    markers, marker_pointer = _ints(markers)
    handles = (GEOMETRY_POINTER * max(len(basin_rows), 1))()
    if divides is None:
        status = api.mgu_basin_geometries_shared_edges(
            len(basin_rows),
            basin_offset_pointer,
            basin_point_pointer,
            marker_pointer,
            float(spacing),
            handles,
        )
    else:
        divide_rows = [np.array(_rows(d, 2, "divide", np.float64)) for d in divides]
        divide_offsets, divide_points = joined(divide_rows)
        divide_offsets, divide_offset_pointer = _ints(divide_offsets)
        divide_points, divide_point_pointer = _doubles(divide_points)
        _spacings, spacing_pointer = _doubles(np.full(len(divide_rows), float(spacing)))
        status = api.mgu_basin_geometries(
            len(basin_rows),
            basin_offset_pointer,
            basin_point_pointer,
            marker_pointer,
            len(divide_rows),
            divide_offset_pointer,
            divide_point_pointer,
            spacing_pointer,
            handles,
        )
    # owned before the status is checked, so a warning raised as an error
    # frees them
    owned = [_GeometryHandle(handles[i]) for i in range(len(basin_rows))]
    _check(status)
    geometries = []
    for handle in owned:
        geometry = Geometry()
        geometry._features.append(("geometry_add_geometry", None, handle))
        geometries.append(geometry)
    return geometries


def generate(
    geometry,
    maximum_area=0.0,
    minimum_angle=0.0,
    merge_distance=0.0,
    conforming_delaunay=False,
    boundary_points=True,
):
    """Mesh the geometry; a limit of 0 is no limit, and without
    boundary_points no point is added on the boundary. Warns of each feature
    the mesh leaves out or ignores, and of features that nearly touch."""
    api = _api()
    geometry_handle = geometry._handle()
    mesh_handle = MESH_POINTER()
    try:
        # checked inside, since a warning raised as an error leaves the mesh
        # to free
        _check(
            api.mgu_mesh_generate(
                geometry_handle,
                maximum_area,
                minimum_angle,
                merge_distance,
                int(conforming_delaunay)
                + (0 if boundary_points else NO_BOUNDARY_POINTS),
                ctypes.byref(mesh_handle),
            )
        )
        return _mesh_from_handle(mesh_handle)
    finally:
        api.mgu_geometry_free(geometry_handle)
        api.mgu_mesh_free(mesh_handle)


def _mesh_to_mesh(mesh, call):
    """The mesh a C function makes from a mesh: call takes the mesh's handle
    and a reference to the new mesh's, and returns the status."""
    api = _api()
    mesh_handle = _to_handle(mesh)
    try:
        result = MESH_POINTER()
        _check(call(mesh_handle, ctypes.byref(result)))
    finally:
        api.mgu_mesh_free(mesh_handle)
    try:
        return _mesh_from_handle(result)
    finally:
        api.mgu_mesh_free(result)


def refine(
    mesh,
    maximum_area=0.0,
    minimum_angle=0.0,
    maximum_angle=0.0,
    maximum_angle_splits=100000,
    conforming_delaunay=False,
):
    """Refine a mesh by its area limits and these limits; 0 is no limit. Its
    segments must be edges of triangles that do not overlap; its area limits
    are used but not kept."""
    maximum_angle_splits = _int(maximum_angle_splits, "maximum_angle_splits")
    return _mesh_to_mesh(
        mesh,
        lambda handle, refined: _api().mgu_mesh_refine(
            handle,
            maximum_area,
            minimum_angle,
            maximum_angle,
            maximum_angle_splits,
            int(conforming_delaunay),
            refined,
        ),
    )


def field_area_limits(mesh, values, change, minimum_area=0.0):
    """The area limit of each triangle that keeps the change of a field, such
    as heads, given at each vertex, to at most change across a triangle, no
    smaller than minimum_area. Raises Error if a value is not finite, change
    is not over 0, or minimum_area is negative."""
    values, value_pointer = _doubles(np.asarray(values, dtype=np.float64).reshape(-1))
    api = _api()
    handle = _to_handle(mesh)
    try:
        count = len(mesh.triangles)
        limits, limit_pointer = _doubles(np.zeros(count))
        _check(
            api.mgu_mesh_field_area_limits(
                handle,
                len(values),
                value_pointer,
                float(change),
                float(minimum_area),
                count,
                limit_pointer,
            )
        )
    finally:
        api.mgu_mesh_free(handle)
    return limits


def refine_by_field(mesh, values, change, minimum_area=0.0, **options):
    """The mesh refined so a field given at each vertex, such as heads from a
    model run, changes by at most about change across each triangle, with the
    limits of field_area_limits() and the options of refine(). The field at
    the new vertices is not known, so a further pass needs the field again,
    from another run."""
    limited = replace(
        mesh, area_limits=field_area_limits(mesh, values, change, minimum_area)
    )
    return refine(limited, **options)


def count_angles_over(mesh, limit):
    """The number of a mesh's triangles with an angle over limit degrees."""
    api = _api()
    handle = _to_handle(mesh)
    try:
        count = ctypes.c_int()
        _check(api.mgu_mesh_count_angles_over(handle, limit, ctypes.byref(count)))
        return count.value
    finally:
        api.mgu_mesh_free(handle)


def version():
    """The versions of modflow-grid-utils, Triangle, and its MODFLOW-ORG release."""
    api = _api()
    return (
        api.mgu_version().decode(),
        api.mgu_triangle_version().decode(),
        api.mgu_triangle_release().decode(),
    )


def set_threads(threads):
    """Set the threads that improving a mesh uses, 0 for every core (the
    default); the result does not depend on the number."""
    _check(_api().mgu_set_threads(_int(threads, "threads")))


def threads():
    """The threads that improving a mesh uses."""
    return _api().mgu_threads()


def centroid_offsets(mesh):
    """The mean and largest distance from a vertex inside a mesh, fixed or
    not, to the centroid of its Voronoi cell, divided by the square root of
    the cell's area."""
    api = _api()
    handle = _to_handle(mesh)
    try:
        mean = ctypes.c_double()
        largest = ctypes.c_double()
        _check(
            api.mgu_mesh_centroid_offsets(
                handle, ctypes.byref(mean), ctypes.byref(largest)
            )
        )
        return mean.value, largest.value
    finally:
        api.mgu_mesh_free(handle)


def improve(
    mesh,
    smoothing="laplacian",
    maximum_angle=0.0,
    minimum_angle=0.0,
    iterations=100,
    tolerance=1e-4,
    fix_neighbors=False,
    damping=0.2,
):
    """Improve a mesh by moving the vertices that are not fixed and flipping
    edges; smoothing is "laplacian", "centroidal", or "voronoi", damping is
    used only by "voronoi", which with a maximum angle moves a vertex beside
    a larger angle to reduce it where it cannot move toward its cell's
    centroid, a minimum angle of 0 keeps the mesh's smallest angle, and
    fix_neighbors also fixes the neighbors of fixed vertices."""
    choices = {"laplacian": 0, "centroidal": 1, "voronoi": 2}
    if smoothing not in choices:
        raise ValueError(
            'smoothing must be "laplacian", "centroidal", or "voronoi", '
            f"not {smoothing!r}"
        )
    iterations = _int(iterations, "iterations")
    return _mesh_to_mesh(
        mesh,
        lambda handle, improved: _api().mgu_mesh_improve(
            handle,
            choices[smoothing] + (FIX_NEIGHBORS if fix_neighbors else 0),
            maximum_angle,
            minimum_angle,
            iterations,
            tolerance,
            damping,
            improved,
        ),
    )


def move_to_boundary(mesh):
    """The mesh with each free vertex opposite a boundary edge at over 90
    degrees moved onto the edge, so its Voronoi cell is centered on the
    boundary and every face stays perpendicular to the line between centers;
    the vertices keep their numbers."""
    return _mesh_to_mesh(mesh, _api().mgu_mesh_move_to_boundary)


def join(meshes, merge_distance=0.0):
    """Join meshes into one, merging vertices within merge_distance; the
    meshes must have the same vertices on each seam. Raises Error if two
    vertices of one mesh would merge or the meshes overlap."""
    api = _api()
    handles = []
    try:
        for mesh in meshes:
            handles.append(_to_handle(mesh))
        array = (MESH_POINTER * len(handles))(*handles)
        joined = MESH_POINTER()
        _check(
            api.mgu_mesh_join(len(handles), array, merge_distance, ctypes.byref(joined))
        )
    finally:
        for handle in handles:
            api.mgu_mesh_free(handle)
    try:
        return _mesh_from_handle(joined)
    finally:
        api.mgu_mesh_free(joined)


# cells whose offsets Cells iterates as Python ints at once
CELL_BLOCK = 1_000_000


class Cells(Sequence):
    """The vertices of each cell, read as a list of arrays but kept as two
    arrays, which a grid of many cells needs."""

    def __init__(self, offsets, corners):
        # cell i's vertices are corners[offsets[i]:offsets[i + 1]]
        self.offsets = offsets
        self.corners = corners

    def __len__(self):
        return len(self.offsets) - 1

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [self[i] for i in range(*index.indices(len(self)))]
        if index < 0:
            index += len(self)
        if not 0 <= index < len(self):
            raise IndexError("cell index out of range")
        return self.corners[self.offsets[index] : self.offsets[index + 1]]

    def __iter__(self):
        # one cell at a time, so a large grid is not copied into arrays
        # offsets a block at a time, so they are not all Python ints at once
        corners = self.corners
        offsets = self.offsets
        for first in range(0, len(self), CELL_BLOCK):
            bounds = offsets[first : first + CELL_BLOCK + 1].tolist()
            for start, end in itertools.pairwise(bounds):
                yield corners[start:end]


@dataclass(eq=False)
class Grid:
    """A grid of polygonal cells for MODFLOW 6 DISV; indices are zero based."""

    # x and y of each vertex, each once, shape (vertex count, 2)
    vertices: np.ndarray
    # the vertices of each cell, clockwise, one array per cell: a Cells, or
    # a list
    cells: Sequence
    # x and y of each cell's center, shape (cell count, 2)
    centers: np.ndarray
    # the mesh vertex (Voronoi grid) or triangle (triangle grid) of each cell
    sources: np.ndarray
    # attributes of each cell, shape (cell count, attribute count)
    attributes: np.ndarray
    # whether each cell is around a mesh vertex, whose number its source is,
    # rather than from a triangle; a hybrid grid has both
    vertex_cells: np.ndarray = None

    def select(self, cells):
        """The grid of only some of the cells, given by index or as a mask,
        with every vertex, such as a structured grid with a hole for another
        grid to merge into it."""
        cells = np.asarray(cells)
        if cells.dtype != bool:
            cells = cells.astype(np.intp)
        elif cells.shape != (len(self.cells),):
            raise ValueError(f"a mask of cells must have {len(self.cells)} values")
        keep = np.atleast_1d(np.arange(len(self.cells))[cells])
        return Grid(
            self.vertices,
            [np.asarray(self.cells[i]) for i in keep],
            self.centers[keep],
            self.sources[keep],
            self.attributes[keep],
            None if self.vertex_cells is None else self.vertex_cells[keep],
        )

    def disv_vertices(self):
        """The vertices as flopy's ModflowGwfdisv takes them."""
        return [[vertex, x, y] for vertex, (x, y) in enumerate(self.vertices.tolist())]

    def disv_cell2d(self):
        """The cells as flopy's ModflowGwfdisv takes them."""
        return [
            [cell, x, y, len(corners), *corners.tolist()]
            for cell, ((x, y), corners) in enumerate(
                zip(self.centers.tolist(), self.cells, strict=True)
            )
        ]


def _grid_from_handle(handle):
    """A Grid with the arrays of a grid handle."""
    api = _api()
    vertex_count = ctypes.c_int()
    cell_count = ctypes.c_int()
    corner_count = ctypes.c_int()
    _check(
        api.mgu_grid_counts(
            handle,
            ctypes.byref(vertex_count),
            ctypes.byref(cell_count),
            ctypes.byref(corner_count),
        )
    )
    vertices, vertex_pointer = _doubles(np.zeros((vertex_count.value, 2)))
    _check(api.mgu_grid_vertices(handle, vertex_count, vertex_pointer))
    offsets, offset_pointer = _ints(np.zeros(cell_count.value + 1))
    corners, corner_pointer = _ints(np.zeros(corner_count.value))
    _check(
        api.mgu_grid_cells(
            handle, cell_count, offset_pointer, corner_count, corner_pointer
        )
    )
    centers, center_pointer = _doubles(np.zeros((cell_count.value, 2)))
    _check(api.mgu_grid_centers(handle, cell_count, center_pointer))
    sources, source_pointer = _ints(np.zeros(cell_count.value))
    _check(api.mgu_grid_sources(handle, cell_count, source_pointer))
    attribute_count = ctypes.c_int()
    _check(api.mgu_grid_attribute_count(handle, ctypes.byref(attribute_count)))
    attributes, attribute_pointer = _doubles(
        np.zeros((cell_count.value, attribute_count.value))
    )
    _check(api.mgu_grid_attributes(handle, attributes.size, attribute_pointer))
    around, around_pointer = _ints(np.zeros(cell_count.value))
    _check(api.mgu_grid_vertex_cells(handle, cell_count, around_pointer))
    return Grid(
        vertices,
        Cells(offsets, corners),
        centers,
        sources,
        attributes,
        around.astype(bool),
    )


def _grid(mesh, build):
    """The grid a C API function builds from a mesh."""
    api = _api()
    mesh_handle = _to_handle(mesh)
    try:
        grid = GRID_POINTER()
        _check(build(mesh_handle, ctypes.byref(grid)))
    finally:
        api.mgu_mesh_free(mesh_handle)
    try:
        return _grid_from_handle(grid)
    finally:
        api.mgu_grid_free(grid)


def voronoi_grid(mesh):
    """The Voronoi grid of a conforming Delaunay mesh: a cell around each
    vertex, centered on it."""
    return _grid(mesh, _api().mgu_mesh_voronoi_grid)


def _center(center):
    """The C API's value of a triangle center's name."""
    choices = {"centroid": 0, "circumcenter": 1}
    if center not in choices:
        raise ValueError(f'center must be "centroid" or "circumcenter", not {center!r}')
    return choices[center]


def triangle_grid(mesh, center="centroid"):
    """A grid whose cells are the mesh's triangles; center is "centroid" or
    "circumcenter"."""
    value = _center(center)
    return _grid(
        mesh,
        lambda handle, grid: _api().mgu_mesh_triangle_grid(handle, value, grid),
    )


def hybrid_grid(mesh, vertices, center="centroid"):
    """A grid of a conforming Delaunay mesh with Voronoi cells around the
    vertices, such as those of feature_vertices(), and triangles as cells
    elsewhere, centered on their "centroid" or "circumcenter"; vertex_cells
    tells which cells are Voronoi cells."""
    value = _center(center)
    chosen, chosen_pointer = _ints(_integers(np.ravel(vertices), "vertices"))
    return _grid(
        mesh,
        lambda handle, grid: _api().mgu_mesh_hybrid_grid(
            handle, len(chosen), chosen_pointer, value, grid
        ),
    )


def feature_vertices(mesh, markers, distance=0.0):
    """The vertices of the mesh on its segments with one of the markers, such
    as those of rivers and wells' rings, and those within distance of them;
    a point feature, which has no segment, is added from fixed_vertices."""
    chosen, marker_pointer = _ints(_integers(np.ravel(markers), "markers"))
    api = _api()
    handle = _to_handle(mesh)
    try:
        found, found_pointer = _ints(np.zeros(len(mesh.vertices)))
        _check(
            api.mgu_mesh_feature_vertices(
                handle,
                len(chosen),
                marker_pointer,
                float(distance),
                len(found),
                found_pointer,
            )
        )
    finally:
        api.mgu_mesh_free(handle)
    return np.flatnonzero(found).astype(np.intc)


def _grid_handle(grid, with_attributes=False):
    """A grid handle with the grid's vertices, cells, centers, sources, and
    which cells are around a vertex, and its attributes if with_attributes,
    as merging and splitting keep them; free it with
    mgu_grid_free."""
    vertices = _rows(grid.vertices, 2, "vertices", np.float64)
    centers = _rows(grid.centers, 2, "centers", np.float64)
    if isinstance(grid.cells, Cells):
        offsets = _integers(grid.cells.offsets, "cells")
        corners = _integers(grid.cells.corners, "cells")
    else:
        cells = [_integers(cell, "cells") for cell in grid.cells]
        offsets = np.concatenate([[0], np.cumsum([len(cell) for cell in cells])])
        corners = np.concatenate(cells) if cells else np.zeros(0)
    _check_length(centers, len(offsets) - 1, "centers", "cells")
    # the arrays are kept until the call that reads their pointers returns
    vertex_array, vertex_pointer = _doubles(vertices)
    _offset_array, offset_pointer = _ints(offsets)
    corner_array, corner_pointer = _ints(corners)
    _center_array, center_pointer = _doubles(centers)
    handle = GRID_POINTER()
    _check(
        _api().mgu_grid_create(
            len(vertex_array),
            vertex_pointer,
            len(offsets) - 1,
            offset_pointer,
            len(corner_array),
            corner_pointer,
            center_pointer,
            ctypes.byref(handle),
        )
    )
    try:
        sources = getattr(grid, "sources", None)
        if sources is not None and len(sources):
            _check_length(sources, len(offsets) - 1, "sources", "cells")
            sources, source_pointer = _ints(sources)
            _check(_api().mgu_grid_set_sources(handle, len(sources), source_pointer))
        around = getattr(grid, "vertex_cells", None)
        if around is not None and len(around):
            around, around_pointer = _ints(around)
            _check(
                _api().mgu_grid_set_vertex_cells(handle, len(around), around_pointer)
            )
        attributes = getattr(grid, "attributes", None) if with_attributes else None
        if (
            attributes is not None
            and np.ndim(attributes) == 2
            and np.shape(attributes)[1]
        ):
            values, value_pointer = _doubles(attributes)
            _check(
                _api().mgu_grid_set_attributes(
                    handle, values.shape[1], values.size, value_pointer
                )
            )
    except BaseException:
        _api().mgu_grid_free(handle)
        raise
    return handle


@dataclass(eq=False)
class CellLengths:
    """Cells a line or marked segments pass through; indices are zero based."""

    # each cell
    cells: np.ndarray
    # where its part starts along the line or segments
    starts: np.ndarray
    # the length of line or segment in it
    lengths: np.ndarray
    # whether the part runs along a face shared with another part's cell
    shared: np.ndarray


def _cell_lengths(build):
    """The cell lengths a C API function returns."""
    api = _api()
    handle = CELL_LENGTHS_POINTER()
    try:
        _check(build(ctypes.byref(handle)))
        count = ctypes.c_int()
        _check(api.mgu_cell_lengths_count(handle, ctypes.byref(count)))
        cells, cell_pointer = _ints(np.zeros(count.value))
        starts, start_pointer = _doubles(np.zeros(count.value))
        lengths, length_pointer = _doubles(np.zeros(count.value))
        shared, shared_pointer = _ints(np.zeros(count.value))
        _check(
            api.mgu_cell_lengths(
                handle, count, cell_pointer, start_pointer, length_pointer
            )
        )
        _check(api.mgu_cell_lengths_on_shared_faces(handle, count, shared_pointer))
        return CellLengths(cells, starts, lengths, shared.astype(bool))
    finally:
        api.mgu_cell_lengths_free(handle)


def cells_along_line(grid, line, both_sides=False):
    """The cells along a line of (x, y) points, such as a river for SFR reaches
    or RIV, in order, with the length of line in each; a part along a face two
    cells share is in the cell on the line's left, or with both_sides in both,
    the left first, marked shared, so a RIV, DRN, or GHB can be given to
    both. Warns if the line meets no cell."""
    points, point_pointer = _doubles(_rows(line, 2, "line", np.float64))
    api = _api()
    handle = _grid_handle(grid)
    try:
        return _cell_lengths(
            lambda result: api.mgu_grid_cells_along_line_both_sides(
                handle, len(points), point_pointer, int(bool(both_sides)), result
            )
        )
    finally:
        api.mgu_grid_free(handle)


def cells_on_segments(grid, mesh, marker, both_sides=False):
    """The cells on the mesh's segments with a marker, such as a boundary for
    GHB or CHD, each once, with the length of segment in each; a segment along
    a face two cells share is in one of them, or with both_sides in both,
    marked shared, and a cell then appears once for its shared length and once
    for the rest."""
    marker = _int(marker, "marker")
    api = _api()
    grid_handle = _grid_handle(grid)
    try:
        mesh_handle = _to_handle(mesh)
        try:
            return _cell_lengths(
                lambda result: api.mgu_grid_cells_on_segments_both_sides(
                    grid_handle, mesh_handle, marker, int(bool(both_sides)), result
                )
            )
        finally:
            api.mgu_mesh_free(mesh_handle)
    finally:
        api.mgu_grid_free(grid_handle)


def cells_at_points(grid, points):
    """The cell containing each (x, y) point, such as a WEL or MAW well, or -1
    outside the grid, with a warning; a point on a face or corner is in the
    cell there with the closest center, the lowest-numbered on a tie."""
    xy, point_pointer = _doubles(_rows(points, 2, "points", np.float64))
    cells, cell_pointer = _ints(np.zeros(len(xy)))
    api = _api()
    handle = _grid_handle(grid)
    try:
        _check(
            api.mgu_grid_cells_at_points(handle, len(xy), point_pointer, cell_pointer)
        )
    finally:
        api.mgu_grid_free(handle)
    return cells


@dataclass(eq=False)
class CellPairs:
    """The pairs of connected cells a line separates; indices are zero
    based."""

    # the cell on the line's left and the one on its right, shape (count, 2)
    cells: np.ndarray
    # where the line first crosses their connection
    starts: np.ndarray


def _cell_pairs(build):
    """The cells of each pair and where the line crosses, from a C API
    function."""
    api = _api()
    handle = CELL_PAIRS_POINTER()
    try:
        _check(build(ctypes.byref(handle)))
        count = ctypes.c_int()
        _check(api.mgu_cell_pairs_count(handle, ctypes.byref(count)))
        left, left_pointer = _ints(np.zeros(count.value))
        right, right_pointer = _ints(np.zeros(count.value))
        starts, start_pointer = _doubles(np.zeros(count.value))
        _check(
            api.mgu_cell_pairs(
                handle, count, left_pointer, right_pointer, start_pointer
            )
        )
        return np.column_stack((left, right)).astype(np.intc), starts
    finally:
        api.mgu_cell_pairs_free(handle)


def has_metis():
    """Whether the library was built with METIS, for
    Layers.balanced_submodels()."""
    return bool(_api().mgu_has_metis())


def cell_polygons(grid, polygons):
    """The polygon that holds the centroid of each cell's area, the first
    that holds it, numbered from 0, such as the basin of each cell of joined
    basins' grid, for Layers.split(); polygons are lists of (x, y) points. An
    error if a polygon has under 3 points or a centroid is in none."""
    rows = [np.asarray(_rows(p, 2, "polygon", np.float64)) for p in polygons]
    offsets = np.zeros(len(rows) + 1, dtype=np.intc)
    offsets[1:] = np.cumsum([len(r) for r in rows])
    offsets, offset_pointer = _ints(offsets)
    # kept, so the pointer stays valid
    _points, point_pointer = _doubles(
        np.concatenate(rows) if rows else np.zeros((0, 2))
    )
    found = np.zeros(len(grid.cells), dtype=np.intc)
    api = _api()
    handle = _grid_handle(grid)
    try:
        _check(
            api.mgu_grid_cell_polygons(
                handle,
                len(rows),
                offset_pointer,
                point_pointer,
                len(found),
                found.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            )
        )
    finally:
        api.mgu_grid_free(handle)
    return found


def barrier_pairs(grid, line):
    """The pairs of connected cells on opposite sides of a line of (x, y)
    points, such as a fault for HFB, in order along the line, the cell on its
    left first; a line that ends on its first point is closed. Raises Error if
    the line runs along a connection or through a cell's center; warns if it
    meets no cell."""
    points, point_pointer = _doubles(_rows(line, 2, "line", np.float64))
    api = _api()
    handle = _grid_handle(grid)
    try:
        return CellPairs(
            *_cell_pairs(
                lambda result: api.mgu_grid_barrier_pairs(
                    handle, len(points), point_pointer, result
                )
            )
        )
    finally:
        api.mgu_grid_free(handle)


@dataclass(eq=False)
class Connections:
    """The faces the cells of a grid share, for MODFLOW DISU; indices are
    zero based. Those of cell i are offsets[i] up to offsets[i + 1], in
    increasing order of the other cell, and each is listed from both of its
    cells."""

    # cell count + 1 values
    offsets: np.ndarray
    # the other cell (DISU JA, without the cell itself)
    cells: np.ndarray
    # the distance from the cell's center to the face, normal to it (CL12)
    distances: np.ndarray
    # the width of the face (HWVA)
    widths: np.ndarray
    # the direction of the face's normal out of the cell, in degrees
    # counterclockwise from the x axis, 0 up to 360 (ANGLDEGX)
    angles: np.ndarray


def cell_connections(grid):
    """The connections of a grid's cells to the cells they share a face with,
    at two common corners;
    an error if a center is on a face or beyond it, as an obtuse triangle's
    circumcenter is."""
    api = _api()
    grid_handle = _grid_handle(grid)
    try:
        handle = CONNECTIONS_POINTER()
        _check(api.mgu_grid_cell_connections(grid_handle, ctypes.byref(handle)))
    finally:
        api.mgu_grid_free(grid_handle)
    try:
        cell_count = ctypes.c_int()
        count = ctypes.c_int()
        _check(
            api.mgu_connections_count(
                handle, ctypes.byref(cell_count), ctypes.byref(count)
            )
        )
        offsets, offset_pointer = _ints(np.zeros(cell_count.value + 1))
        cells, cell_pointer = _ints(np.zeros(count.value))
        distances, distance_pointer = _doubles(np.zeros(count.value))
        widths, width_pointer = _doubles(np.zeros(count.value))
        angles, angle_pointer = _doubles(np.zeros(count.value))
        _check(
            api.mgu_connections(
                handle,
                cell_count,
                offset_pointer,
                count,
                cell_pointer,
                distance_pointer,
                width_pointer,
                angle_pointer,
            )
        )
        return Connections(offsets, cells, distances, widths, angles)
    finally:
        api.mgu_connections_free(handle)


@dataclass(eq=False)
class GridQuality:
    """The quality of a grid's cells and of their connections, which are in
    the order of connections."""

    # the smallest angle inside each cell, in degrees
    smallest_angles: np.ndarray
    # the area of each cell
    areas: np.ndarray
    connections: Connections
    # the larger area of the two cells over the smaller
    area_ratios: np.ndarray
    # the angle between the line joining the two centers and the face's
    # normal, in degrees; 0 where the line is perpendicular to the face
    nonorthogonal_angles: np.ndarray
    # the distance from the face's midpoint to where the line joining the
    # centers crosses it, over the distance between the centers; 0 where it
    # bisects the face
    face_offsets: np.ndarray
    # the faces the line joining the centers crosses beyond an end
    missed_faces: int

    def largest_by_cell(self, values):
        """The largest of a value for each connection over each cell's
        connections, or nan for a cell with none."""
        values = np.asarray(values, dtype=np.float64)
        if values.shape != self.connections.cells.shape:
            raise ValueError(
                f"there are {len(values)} values, but {len(self.connections.cells)} "
                "connections"
            )
        offsets = self.connections.offsets
        result = np.full(len(offsets) - 1, np.nan)
        connected = offsets[1:] > offsets[:-1]
        if connected.any():
            result[connected] = np.maximum.reduceat(values, offsets[:-1][connected])
        return result


def grid_quality(grid):
    """The quality of a grid: the smallest angle and area of each cell, and
    for each connection the ratio of its cells' areas and how far the line
    joining their centers is from perpendicular to the face and from
    bisecting it, and the number of faces that line misses; an error as for
    cell_connections."""
    api = _api()
    connections = cell_connections(grid)
    cell_count = len(connections.offsets) - 1
    count = len(connections.cells)
    smallest_angles, smallest_angle_pointer = _doubles(np.zeros(cell_count))
    areas, area_pointer = _doubles(np.zeros(cell_count))
    area_ratios, area_ratio_pointer = _doubles(np.zeros(count))
    nonorthogonal_angles, nonorthogonal_pointer = _doubles(np.zeros(count))
    face_offsets, face_offset_pointer = _doubles(np.zeros(count))
    missed_faces = ctypes.c_int()
    grid_handle = _grid_handle(grid)
    try:
        _check(
            api.mgu_grid_quality(
                grid_handle,
                cell_count,
                smallest_angle_pointer,
                area_pointer,
                count,
                area_ratio_pointer,
                nonorthogonal_pointer,
                face_offset_pointer,
                ctypes.byref(missed_faces),
            )
        )
    finally:
        api.mgu_grid_free(grid_handle)
    return GridQuality(
        smallest_angles,
        areas,
        connections,
        area_ratios,
        nonorthogonal_angles,
        face_offsets,
        missed_faces.value,
    )


def write_disv(path, grid, top, botm, idomain=None):
    """Write the grid and its layers to a MODFLOW 6 DISV file. top is a number
    or a value for each cell; botm, and idomain if given, are a number, a
    value for each layer, or one for each cell of each layer; without
    idomain, every cell is active."""
    cell_count = len(grid.cells)
    layer_count = _layer_count(botm)
    tops = np.ascontiguousarray(
        np.broadcast_to(np.asarray(top, dtype=np.float64), cell_count)
    )
    bottoms = _layer_values(botm, layer_count, cell_count, "botm", np.float64)
    _top_array, top_pointer = _doubles(tops)
    _bottom_array, bottom_pointer = _doubles(bottoms)
    domain_pointer = None
    if idomain is not None:
        domains = _layer_values(idomain, layer_count, cell_count, "idomain", np.float64)
        _domain_array, domain_pointer = _ints(_integers(domains, "idomain"))
    grid_handle = _grid_handle(grid)
    try:
        _check(
            _api().mgu_grid_write_disv(
                grid_handle,
                os.fsencode(path),
                layer_count,
                top_pointer,
                bottom_pointer,
                domain_pointer,
            )
        )
    finally:
        _api().mgu_grid_free(grid_handle)


def _checked_grid(vertices, cells, centers):
    """The Grid of vertices, cells, and centers, as the library checks and
    orders it."""
    cells = [np.asarray(cell, dtype=np.intp) for cell in cells]
    # a cell listed with its first vertex again at the end
    cells = [
        cell[:-1] if len(cell) > 3 and cell[0] == cell[-1] else cell for cell in cells
    ]
    grid = Grid(
        _rows(vertices, 2, "vertices", np.float64),
        cells,
        _rows(centers, 2, "centers", np.float64),
        np.full(len(cells), -1),
        np.zeros((len(cells), 0)),
    )
    handle = _grid_handle(grid)
    try:
        return _grid_from_handle(handle)
    finally:
        _api().mgu_grid_free(handle)


def grid_from_arrays(vertices, cell2d, one_based=False):
    """The grid of an existing model's DISV vertices, rows of iv, x, and y,
    and cell2d, rows of icell2d, xc, yc, ncvert, and ncvert vertex numbers,
    with cells in order; numbers count from 1 if one_based. Raises ValueError
    if the vertices are not numbered without a gap, a row of cell2d is out of
    order, has the wrong length, or names a vertex not listed, and Error if a
    cell has fewer than 3 vertices or no area. For
    coordinates rounded in a file, give grid_layers() a ghost_node_tolerance
    of about 1e-4 for a Voronoi grid."""
    vertices = np.asarray(vertices, dtype=np.float64)
    if vertices.ndim != 2 or vertices.shape[1] != 3:
        raise ValueError("each row of vertices must be iv, x, and y")
    first = 1 if one_based else 0
    order = np.argsort(vertices[:, 0], kind="stable")
    vertices = vertices[order]
    if not np.array_equal(vertices[:, 0], np.arange(first, first + len(vertices))):
        raise ValueError(
            f"the vertices must be numbered {first} to {first + len(vertices) - 1}"
        )
    centers = np.zeros((len(cell2d), 2))
    cells = []
    for cell, row in enumerate(cell2d):
        row = list(row)
        if int(row[0]) != cell + first:
            raise ValueError(f"row {cell} of cell2d must be cell {cell + first}")
        if len(row) < 4 or len(row) != 4 + int(row[3]):
            raise ValueError(
                f"row {cell} of cell2d must be icell2d, xc, yc, ncvert, and "
                "ncvert vertex numbers"
            )
        centers[cell] = row[1:3]
        corners = np.asarray(row[4:], dtype=np.float64)
        if np.any(corners != np.round(corners)) or np.any(
            (corners < first) | (corners >= first + len(vertices))
        ):
            raise ValueError(f"row {cell} of cell2d names a vertex that is not listed")
        cells.append(corners.astype(np.intp) - first)
    return _checked_grid(vertices[:, 1:], cells, centers)


def grid_from_modelgrid(modelgrid):
    """The grid of an existing model's FloPy model grid: the rectangles of a
    StructuredGrid, or the cells of a VertexGrid or an UnstructuredGrid, in
    its coordinates. Each cell of an UnstructuredGrid is a cell of the grid,
    so a layered DISU gives a cell for each node. Its coordinates are as
    rounded in the files, so give grid_layers() a ghost_node_tolerance of
    about 1e-4 for a Voronoi grid. Raises ValueError if the model grid has
    no cell vertices or centers or is of another type."""
    grid_type = getattr(modelgrid, "grid_type", None)
    if grid_type == "structured":
        return structured_grid(
            modelgrid.delr,
            modelgrid.delc,
            modelgrid.xoffset,
            modelgrid.yoffset,
            angle=modelgrid.angrot,
        )
    if grid_type not in ("vertex", "unstructured"):
        raise ValueError(
            "modelgrid must be a FloPy StructuredGrid, VertexGrid, or UnstructuredGrid"
        )
    if modelgrid.iverts is None or modelgrid.verts is None:
        raise ValueError(
            "the model grid has no cell vertices (DISU without VERTICES and CELL2D)"
        )
    if any(center is None for center in np.ravel(modelgrid.xcellcenters)):
        raise ValueError("the model grid has no cell centers")
    centers = np.column_stack(
        (np.ravel(modelgrid.xcellcenters), np.ravel(modelgrid.ycellcenters))
    )
    return _checked_grid(modelgrid.verts, modelgrid.iverts, centers)


def values_at_centers(grid, mesh, vertex_values):
    """The value at each cell's center, such as an elevation, interpolated
    linearly from a value at each of the mesh's vertices; a center on a
    vertex, as in a Voronoi grid, gets the vertex's value."""
    values, value_pointer = _doubles(np.asarray(vertex_values, dtype=np.float64))
    if values.ndim != 1:
        raise ValueError(
            f"vertex_values must be one value per vertex, not {values.shape}"
        )
    result, result_pointer = _doubles(np.zeros(len(grid.cells)))
    api = _api()
    grid_handle = _grid_handle(grid)
    try:
        mesh_handle = _to_handle(mesh)
        try:
            _check(
                api.mgu_grid_values_at_centers(
                    grid_handle,
                    mesh_handle,
                    len(values),
                    value_pointer,
                    len(result),
                    result_pointer,
                )
            )
        finally:
            api.mgu_mesh_free(mesh_handle)
    finally:
        api.mgu_grid_free(grid_handle)
    return result


@dataclass(eq=False)
class Disu:
    """The DISU data of layers, a node for each active cell numbered layer by
    layer; indices are zero based. The connections of node n are iac[n]
    values of ja and the arrays beside it, the first to n itself."""

    # the layer and cell of each node
    layers: np.ndarray
    cells: np.ndarray
    top: np.ndarray
    bot: np.ndarray
    area: np.ndarray
    iac: np.ndarray
    ja: np.ndarray
    # 0 vertical, 1 horizontal, 2 vertically staggered horizontal
    ihc: np.ndarray
    # 0 for a node's connection to itself
    cl12: np.ndarray
    hwva: np.ndarray
    angldegx: np.ndarray


def _along_rows(angles, angrot):
    """Angles in degrees less angrot, in [0, 360), as mgu dis writes them."""
    angrot = float(angrot)
    if not np.isfinite(angrot):
        raise ValueError(f"angrot must be finite, not {angrot}")
    if angrot == 0.0:
        return angles
    angles = np.mod(np.asarray(angles, dtype=float) - angrot, 360.0)
    # the faces of rows and columns are at whole degrees
    whole = np.round(angles)
    angles = np.where(np.abs(angles - whole) < 1e-9, whole, angles)
    return np.where(angles >= 360.0, 0.0, angles) + 0.0


def _cellids(layers, cells, nodes, discretization, one_based):
    """The cellid of each cell for DISV, (layer, cell), or DISU, (node,), or
    None for one without."""
    if discretization not in ("disv", "disu"):
        raise ValueError(f"discretization must be disv or disu, not {discretization!r}")
    first = 1 if one_based else 0
    if discretization == "disv":
        return [
            (int(k) + first, int(c) + first) if c >= 0 else None
            for k, c in zip(layers, cells, strict=True)
        ]
    return [(int(n) + first,) if n >= 0 else None for n in nodes]


@dataclass(eq=False)
class LayerCells:
    """The cells in layers of points with elevations; indices are zero based,
    and -1 outside the grid or the layers."""

    # the layer and cell of each point
    layers: np.ndarray
    cells: np.ndarray
    # the DISU node of its cell, or -1 if the cell is not active
    nodes: np.ndarray

    def cellids(self, discretization="disv", one_based=False):
        """The cellid of each point, (layer, cell) for "disv" or (node,) for
        "disu", zero based as FloPy takes them, or one based as MODFLOW
        input files have them; None outside the grid or the layers, and for
        DISU in a cell that is not active."""
        return _cellids(self.layers, self.cells, self.nodes, discretization, one_based)


@dataclass(eq=False)
class LayerCellLengths:
    """The cells in layers a line with elevations passes through; indices are
    zero based."""

    # the layer and cell of each part
    layers: np.ndarray
    cells: np.ndarray
    # the DISU node of its cell, or -1 if the cell is not active
    nodes: np.ndarray
    # where the part starts along the line, and its length, in three
    # dimensions
    starts: np.ndarray
    lengths: np.ndarray

    def cellids(self, discretization="disv", one_based=False):
        """The cellid of each part, (layer, cell) for "disv" or (node,) for
        "disu", zero based as FloPy takes them, or one based as MODFLOW
        input files have them; None for DISU in a cell that is not active."""
        return _cellids(self.layers, self.cells, self.nodes, discretization, one_based)


@dataclass(eq=False)
class LayerCellPairs:
    """The pairs of active cells in layers a line separates; indices are zero
    based."""

    # the layer, cell, and DISU node of the cell on the line's left and the
    # one on its right, shape (count, 2)
    layers: np.ndarray
    cells: np.ndarray
    nodes: np.ndarray
    # where the line first crosses their connection
    starts: np.ndarray

    def hfbdata(self, hydchr, discretization="disv", one_based=False):
        """The stress_period_data of FloPy's ModflowGwfhfb: for each pair,
        the cellids of its two cells, (layer, cell) for "disv" or (node,)
        for "disu", and the barrier's hydraulic characteristic, one value or
        one for each pair. ValueError for "disv" if a pair is between layers."""
        if discretization == "disv" and np.any(self.layers[:, 0] != self.layers[:, 1]):
            raise ValueError(
                'HFB in DISV takes only pairs in one layer; use "disu" for '
                "vertical and staggered pairs"
            )
        values = np.asarray(hydchr, dtype=float)
        if values.ndim == 0:
            values = np.full(len(self.cells), float(values))
        else:
            _check_length(values, len(self.cells), "hydchr", "pairs")
        cellids = _cellids(
            self.layers.ravel(),
            self.cells.ravel(),
            self.nodes.ravel(),
            discretization,
            one_based,
        )
        return [
            (cellids[2 * i], cellids[2 * i + 1], float(value))
            for i, value in enumerate(values)
        ]


@dataclass(eq=False)
class GhostNodes:
    """The ghost nodes of layers for the GNC package; indices are zero based.
    Each is in a cell, for its connection to another, and its head is
    interpolated from its cell's and two contributing cells'."""

    # the layer, cell, and DISU node of each ghost node's cell, the cell
    # connected to it, and its two contributing cells, shape (count, 4)
    layers: np.ndarray
    cells: np.ndarray
    nodes: np.ndarray
    # the weights of the two contributing cells, shape (count, 2); the
    # cell's own is 1 less their sum
    weights: np.ndarray
    # the ghost nodes no two active cells could interpolate
    left_out: int

    def gncdata(self, discretization="disv", one_based=False):
        """The gncdata of FloPy's ModflowGwfgnc, with numalphaj=2: for each
        ghost node, the cellids of its cell, the cell connected to it, and its
        two contributing cells, then the two weights."""
        cellids = _cellids(
            self.layers.ravel(),
            self.cells.ravel(),
            self.nodes.ravel(),
            discretization,
            one_based,
        )
        return [
            (*cellids[4 * i : 4 * i + 4], float(w[0]), float(w[1]))
            for i, w in enumerate(self.weights)
        ]


@dataclass(eq=False)
class Exchange:
    """The GWF-GWF exchange between two submodels, first < second: a
    connection for each face an active cell of one shares with an active
    cell of the other in the same layer, or with full connectivity in any
    layer whose elevations overlap; indices are zero based."""

    first: int
    second: int
    # each connection's layer in the first submodel, and its cell and DISU
    # node in each submodel
    layers: np.ndarray
    cells1: np.ndarray
    cells2: np.ndarray
    nodes1: np.ndarray
    nodes2: np.ndarray
    # CL1 and CL2, the distance from each cell's center to the face, HWVA,
    # the face's width, and ANGLDEGX, the direction of its normal out of the
    # first submodel's cell
    cl1: np.ndarray
    cl2: np.ndarray
    hwva: np.ndarray
    angldegx: np.ndarray
    # each connection's ghost node, in the first submodel's cell, as MODFLOW
    # 6's exchange GNC takes it: its two contributing cells and their DISU
    # nodes in that submodel, shape (connection count, 2), -1 where it needs
    # none or no two of the submodel's active cells interpolate it, and their
    # weights; and the number that need one but have none
    ghost_cells: np.ndarray
    ghost_nodes: np.ndarray
    ghost_weights: np.ndarray
    ghost_left_out: int
    # each connection's layer in the second submodel, and its IHC, 1
    # horizontal or 2 vertically staggered
    layers2: np.ndarray
    ihc: np.ndarray

    def exchangedata(self, discretization="disv", one_based=False, angrot=0.0):
        """The exchangedata of FloPy's ModflowGwfgwf, with auxiliary
        ["ANGLDEGX"]: each connection's cellids, IHC, CL1, CL2, HWVA, and
        ANGLDEGX, measured along the rows of a grid turned angrot degrees."""
        first = _cellids(
            self.layers, self.cells1, self.nodes1, discretization, one_based
        )
        second = _cellids(
            self.layers2, self.cells2, self.nodes2, discretization, one_based
        )
        angles = _along_rows(self.angldegx, angrot)
        return [
            (a, b, int(ihc), float(c1), float(c2), float(w), float(angle))
            for a, b, ihc, c1, c2, w, angle in zip(
                first,
                second,
                self.ihc,
                self.cl1,
                self.cl2,
                self.hwva,
                angles,
                strict=True,
            )
        ]

    def gncdata(self, discretization="disv", one_based=False):
        """The gncdata of FloPy's ModflowGwfgnc for the exchange, with
        numalphaj=2, a row for each connection in the order of exchangedata(); a
        connection without a ghost node has zero cellids and weights."""
        first = _cellids(
            self.layers, self.cells1, self.nodes1, discretization, one_based
        )
        second = _cellids(
            self.layers2, self.cells2, self.nodes2, discretization, one_based
        )
        # MODFLOW's dummy cellid of zeros, whatever the numbering
        dummy = -1 if not one_based else 0
        rows = []
        for i, (a, b) in enumerate(zip(first, second, strict=True)):
            if self.ghost_cells[i, 0] < 0:
                cellid = (dummy, dummy) if discretization == "disv" else (dummy,)
                rows.append((a, b, cellid, cellid, 0.0, 0.0))
                continue
            contributors = _cellids(
                [self.layers[i]] * 2,
                self.ghost_cells[i],
                self.ghost_nodes[i],
                discretization,
                one_based,
            )
            weights = self.ghost_weights[i]
            rows.append((a, b, *contributors, float(weights[0]), float(weights[1])))
        return rows


@dataclass(eq=False)
class Submodels:
    """Layers of a grid split into the submodels of a MODFLOW 6 simulation,
    each with its own grid, and the exchanges between them."""

    # each submodel's layers, and the whole grid's cell of each of its cells
    models: list
    cells: list
    # one for each pair of submodels with connected active cells
    exchanges: list
    # the submodel of each whole-grid cell and its cell in that submodel
    model_of_cell: np.ndarray = None
    local_cell: np.ndarray = None
    # the whole model's DISU node of each cell in each layer, or -1
    nodes: np.ndarray = None

    def node_models(self):
        """The submodel of each whole-model DISU node and its node in that
        submodel."""
        layers, cells = np.nonzero(self.nodes >= 0)
        order = np.argsort(self.nodes[layers, cells])
        layers, cells = layers[order], cells[order]
        models = self.model_of_cell[cells]
        local = np.empty(len(cells), dtype=int)
        for model, sub in enumerate(self.models):
            here = models == model
            local[here] = sub.nodes[layers[here], self.local_cell[cells[here]]]
        return models, local

    def whole_nodes(self, model):
        """The whole-model DISU node of each node of a submodel."""
        sub = self.models[model].nodes
        layers, cells = np.nonzero(sub >= 0)
        result = np.empty(int(sub.max()) + 1, dtype=int)
        result[sub[layers, cells]] = self.nodes[layers, self.cells[model][cells]]
        return result

    def gather(self, arrays, fill=np.nan):
        """A whole-model array, one row for each layer, from one array for each
        submodel, such as its heads; each is for every cell of every layer or
        for each DISU node. Inactive cells get fill, NaN by default. Raises
        ValueError if the count of arrays or the size of one does not match."""
        if len(arrays) != len(self.models):
            raise ValueError(
                f"there must be {len(self.models)} arrays, one for each "
                f"submodel, not {len(arrays)}"
            )
        result = np.full(self.nodes.shape, fill, dtype=float)
        for model, (sub, cells, array) in enumerate(
            zip(self.models, self.cells, arrays, strict=True)
        ):
            values = np.ravel(np.asarray(array, dtype=float))
            layers, local = np.nonzero(sub.idomain > 0)
            if values.size == sub.idomain.size:
                values = values.reshape(sub.idomain.shape)[layers, local]
            elif values.size == int(sub.nodes.max()) + 1:
                values = values[sub.nodes[layers, local]]
            else:
                raise ValueError(
                    f"the array of submodel {model} must have "
                    f"{sub.idomain.size} values, one for each cell of each "
                    f"layer, or {int(sub.nodes.max()) + 1}, one for each "
                    f"node, not {values.size}"
                )
            result[layers, cells[local]] = values
        return result


@dataclass(eq=False)
class Layers:
    """Layers of a grid, each with the grid's cells, with their DISV and DISU
    data; indices are zero based."""

    grid: Grid
    # the top of each cell, shape (cell count,)
    top: np.ndarray
    # the bottom of each cell in each layer, shape (layer count, cell count),
    # with a bottom the minimum thickness made pass-through moved up to its
    # top if it was above it
    botm: np.ndarray
    # > 0 active, 0 not in the model, < 0 vertical pass-through, with the
    # pass-through cells the minimum thickness made
    idomain: np.ndarray
    # the DISU node of each cell in each layer, or -1
    nodes: np.ndarray
    disu: Disu
    # the idomain and minimum thickness the layers were given, before thin
    # cells were made pass-through
    given_idomain: np.ndarray
    minimum_thickness: float
    # "layered" or "full", how the DISU nodes connect horizontally
    connectivity: str = "layered"
    # the largest tilt of the line between two centers from their face's
    # normal, as a sine, at which the face needs no ghost node
    ghost_node_tolerance: float = 1e-9

    def with_elevations(self, top, botm):
        """Layers of the same grid with a new top and botm, given as for
        grid_layers(), and the idomain, minimum thickness, connectivity, and
        ghost-node tolerance given to grid_layers()."""
        layer_count = _layer_count(botm)
        if layer_count != len(self.given_idomain):
            raise ValueError(
                f"botm must have {len(self.given_idomain)} layers, as the layers "
                f"do, not {layer_count}"
            )
        return grid_layers(
            self.grid,
            top,
            botm,
            self.given_idomain,
            self.minimum_thickness,
            self.connectivity,
            self.ghost_node_tolerance,
        )

    def balanced_submodels(self, count, together=None, weights=None):
        """The submodel of each cell, numbered from 0, splitting the layers into
        count submodels of about the same number of active cells by METIS. Each
        group in together, such as a lake's cells or a CellPairs, is kept in one
        submodel, and weights, at least 1 for each cell, keep cuts away from
        heavy cells. Raises Error if the library was built without METIS or a
        group is too large for one submodel."""
        found = np.zeros(len(self.grid.cells), dtype=np.intc)
        groups = []
        for group in [] if together is None else together:
            if isinstance(group, CellPairs):
                # each pair is a group, so a fault may be split between pairs
                groups += [_integers(pair, "together") for pair in group.cells]
            else:
                groups.append(np.ravel(_integers(group, "together")))
        offsets = np.zeros(len(groups) + 1, dtype=np.intc)
        offsets[1:] = np.cumsum([len(group) for group in groups])
        cells = (
            np.concatenate(groups).astype(np.intc)
            if groups
            else np.zeros(0, dtype=np.intc)
        )
        api = _api()
        handle = self._handle()
        try:
            if together is None and weights is None:
                status = api.mgu_layers_balanced_submodels(
                    handle,
                    _int(count, "count"),
                    len(found),
                    found.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                )
            else:
                cell_weights = None
                if weights is not None:
                    cell_weights = np.ascontiguousarray(
                        _integers(np.ravel(weights), "weights"), dtype=np.intc
                    )
                    if len(cell_weights) != len(found):
                        raise ValueError(
                            f"weights must have {len(found)} values, one for each "
                            f"cell, not {len(cell_weights)}"
                        )
                status = api.mgu_layers_balanced_submodels_grouped(
                    handle,
                    _int(count, "count"),
                    len(found),
                    len(groups),
                    offsets.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                    cells.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                    None
                    if cell_weights is None
                    else cell_weights.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                    found.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                )
            _check(status)
        finally:
            api.mgu_layers_free(handle)
        return found

    def convergence_weights(self, path, discretization="disv", largest=100, rings=2):
        """Weights for balanced_submodels(), one for each cell, from 1 up to
        largest, from an IMS CSV_INNER_OUTPUT or CSV_OUTER_OUTPUT file of a run of
        these layers as one model. Raises ValueError if the file holds no
        iteration, is from more than one model, or names a node not in the
        layers."""
        if discretization not in ("disv", "disu"):
            raise ValueError(
                f"discretization must be disv or disu, not {discretization!r}"
            )
        if _int(largest, "largest") < 1 or _int(rings, "rings") < 0:
            raise ValueError("largest must be at least 1 and rings at least 0")
        with open(path) as file:
            if not file.readline().strip():
                raise ValueError(f"{path} is not an IMS CSV file")
        table = np.genfromtxt(path, delimiter=",", names=True, ndmin=1)
        names = table.dtype.names or ()
        node_name = next((n for n in names if n.endswith("_dvmax_node")), None)
        model_name = next((n for n in names if n.endswith("_dvmax_model")), None)
        if node_name is None or model_name is None:
            raise ValueError(f"{path} is not an IMS CSV file")
        if len(table) == 0:
            raise ValueError(f"{path} holds no iteration")
        nodes = table[node_name]
        if not np.all(np.isfinite(nodes)):
            raise ValueError(f"{path} has a blank or unreadable node")
        # node 0 is an iteration with no head change
        changed = nodes != 0
        if len(np.unique(table[model_name][changed])) > 1:
            raise ValueError(f"{path} is from more than one model")
        nodes = nodes[changed]
        if np.any(nodes != np.rint(nodes)):
            raise ValueError(f"{path} has a node that is not a whole number")
        # MODFLOW node numbers are one based
        nodes = nodes.astype(np.int64) - 1
        cell_count = len(self.grid.cells)
        if discretization == "disv":
            node_count = self.nodes.size
        else:
            node_count = len(self.disu.cells)
        if np.any((nodes < 0) | (nodes >= node_count)):
            raise ValueError(f"{path} names a node not in the layers")
        if discretization == "disv":
            cells = nodes % cell_count
        else:
            cells = self.disu.cells[nodes]
        counts = np.bincount(cells, minlength=cell_count)
        if rings:
            connections = cell_connections(self.grid)
            first = np.repeat(np.arange(cell_count), np.diff(connections.offsets))
            for _ in range(rings):
                grown = counts.copy()
                np.maximum.at(grown, first, counts[connections.cells])
                counts = grown
        if counts.max() == 0:
            return np.ones(cell_count, dtype=np.intc)
        return (1 + np.rint((largest - 1) * counts / counts.max())).astype(np.intc)

    def split(self, models):
        """The layers split into the submodels of a MODFLOW 6 simulation, given
        the submodel of each cell, numbered from 0, with an Exchange for each pair
        that share a face. Raises Error if a number is negative or not below the
        cell count, or a submodel has no cells."""
        values, value_pointer = _ints(_integers(np.ravel(models), "models"))
        api = _api()
        handle = self._handle()
        try:
            result = SUBMODELS_POINTER()
            _check(
                api.mgu_layers_split(
                    handle, values.size, value_pointer, ctypes.byref(result)
                )
            )
        finally:
            api.mgu_layers_free(handle)
        try:
            model_count = ctypes.c_int()
            exchange_count = ctypes.c_int()
            _check(
                api.mgu_submodels_count(
                    result, ctypes.byref(model_count), ctypes.byref(exchange_count)
                )
            )
            submodels = Submodels([], [], [], nodes=self.nodes.copy())
            cell_count = len(self.grid.cells)
            submodels.model_of_cell = np.full(cell_count, -1, dtype=int)
            submodels.local_cell = np.full(cell_count, -1, dtype=int)
            for model in range(model_count.value):
                count = ctypes.c_int()
                _check(
                    api.mgu_submodels_cells(result, model, ctypes.byref(count), None)
                )
                cells, cell_pointer = _ints(np.zeros(count.value))
                _check(
                    api.mgu_submodels_cells(
                        result, model, ctypes.byref(count), cell_pointer
                    )
                )
                grid = GRID_POINTER()
                _check(api.mgu_submodels_grid(result, model, ctypes.byref(grid)))
                try:
                    sub_grid = _grid_from_handle(grid)
                finally:
                    api.mgu_grid_free(grid)
                submodels.cells.append(cells)
                submodels.model_of_cell[cells] = model
                submodels.local_cell[cells] = np.arange(len(cells))
                submodels.models.append(
                    grid_layers(
                        sub_grid,
                        self.top[cells],
                        self.botm[:, cells],
                        self.given_idomain[:, cells],
                        self.minimum_thickness,
                        self.connectivity,
                        self.ghost_node_tolerance,
                    )
                )
            for exchange in range(exchange_count.value):
                first = ctypes.c_int()
                second = ctypes.c_int()
                count = ctypes.c_int()
                _check(
                    api.mgu_submodels_exchange_count(
                        result,
                        exchange,
                        ctypes.byref(first),
                        ctypes.byref(second),
                        ctypes.byref(count),
                    )
                )
                n = count.value
                ints = [_ints(np.zeros(n)) for _ in range(4)]
                doubles = [_doubles(np.zeros(n)) for _ in range(4)]
                _check(
                    api.mgu_submodels_exchange(
                        result,
                        exchange,
                        n,
                        *(pointer for _, pointer in ints),
                        *(pointer for _, pointer in doubles),
                    )
                )
                cells1, cells2, nodes1, nodes2 = (array for array, _ in ints)
                ihc, ihc_pointer = _ints(np.zeros(n))
                _check(
                    api.mgu_submodels_exchange_directions(
                        result, exchange, n, ihc_pointer
                    )
                )
                cl1, cl2, hwva, angldegx = (array for array, _ in doubles)
                count1 = len(submodels.cells[first.value])
                count2 = len(submodels.cells[second.value])
                ghosts, ghost_pointer = _ints(np.zeros((n, 2)))
                weights, weight_pointer = _doubles(np.zeros((n, 2)))
                left_out = ctypes.c_int()
                _check(
                    api.mgu_submodels_exchange_ghost_nodes(
                        result,
                        exchange,
                        n,
                        ghost_pointer,
                        weight_pointer,
                        ctypes.byref(left_out),
                    )
                )
                first_nodes = submodels.models[first.value].nodes.ravel()
                ghost_nodes = np.where(
                    ghosts >= 0, first_nodes[np.maximum(ghosts, 0)], -1
                ).astype(np.intc)
                submodels.exchanges.append(
                    Exchange(
                        first.value,
                        second.value,
                        (cells1 // count1).astype(np.intc),
                        (cells1 % count1).astype(np.intc),
                        (cells2 % count2).astype(np.intc),
                        nodes1,
                        nodes2,
                        cl1,
                        cl2,
                        hwva,
                        angldegx,
                        np.where(ghosts >= 0, ghosts % count1, -1).astype(np.intc),
                        ghost_nodes,
                        weights,
                        left_out.value,
                        (cells2 // count2).astype(np.intc),
                        ihc,
                    )
                )
            return submodels
        finally:
            api.mgu_submodels_free(result)

    def cells_at_points(self, points):
        """The cells in the layers of (x, y, z) points, such as well screens'
        ends; a point on a face or corner is in the cell there with the closest
        center, the lowest-numbered on a tie, and one on a bottom in the layer
        above it; a layer without thickness holds it only where no layer with
        thickness does. Warns of each point outside the grid or the layers."""
        xyz, point_pointer = _doubles(_rows(points, 3, "points", np.float64))
        found, found_pointer = _ints(np.zeros(len(xyz)))
        api = _api()
        handle = self._handle()
        try:
            _check(
                api.mgu_layers_cells_at_points(
                    handle, len(xyz), point_pointer, found_pointer
                )
            )
        finally:
            api.mgu_layers_free(handle)
        return LayerCells(*self._layer_cells(found))

    def cells_along_line(self, line):
        """The cells in the layers along a line of (x, y, z) points, such as a
        well screen, in order, with the length of line in each, in three
        dimensions; the line crosses into the next layer at a bottom, and
        parts outside the grid or the layers are left out, with a warning if
        the line meets no cell. Otherwise as cells_along_line()."""
        points, point_pointer = _doubles(_rows(line, 3, "line", np.float64))
        api = _api()
        handle = self._handle()
        try:
            found = _cell_lengths(
                lambda result: api.mgu_layers_cells_along_line(
                    handle, len(points), point_pointer, result
                )
            )
        finally:
            api.mgu_layers_free(handle)
        return LayerCellLengths(
            *self._layer_cells(found.cells), found.starts, found.lengths
        )

    def barrier_pairs(self, line):
        """The pairs of active cells in the layers that a line of (x, y)
        points separates, layer by layer; with full connectivity, face by
        face, each pair across the face whose elevations overlap. Otherwise
        as barrier_pairs()."""
        points, point_pointer = _doubles(_rows(line, 2, "line", np.float64))
        api = _api()
        handle = self._handle()
        try:
            found, starts = _cell_pairs(
                lambda result: api.mgu_layers_barrier_pairs(
                    handle, len(points), point_pointer, result
                )
            )
        finally:
            api.mgu_layers_free(handle)
        layers, cells, nodes = (
            a.reshape(-1, 2) for a in self._layer_cells(found.ravel())
        )
        return LayerCellPairs(layers, cells, nodes, starts)

    def fault_pairs(self, traces):
        """The pairs of active cells in the layers that a dipping fault
        separates, horizontal and vertical: those whose connection, the line
        between their centers, crosses it. The fault is two or more traces of
        (x, y, z) points from top to bottom, each joined to the next at equal
        fractions of their plan lengths, and ends at its first and last
        traces, which run the same way. The cell on the fault's left, facing
        along the traces, is first, and starts are along the first trace.
        Pairs between layers need "disu" in hfbdata()."""
        rows = [_rows(trace, 3, "trace", np.float64) for trace in traces]
        _counts, count_pointer = _ints([len(r) for r in rows])
        # the arrays are kept until the call that reads them returns
        _points, point_pointer = _doubles(
            np.concatenate(rows) if rows else np.zeros((0, 3))
        )
        api = _api()
        handle = self._handle()
        try:
            found, starts = _cell_pairs(
                lambda result: api.mgu_layers_fault_pairs(
                    handle, len(rows), count_pointer, point_pointer, result
                )
            )
        finally:
            api.mgu_layers_free(handle)
        layers, cells, nodes = (
            a.reshape(-1, 2) for a in self._layer_cells(found.ravel())
        )
        return LayerCellPairs(layers, cells, nodes, starts)

    def ghost_nodes(self):
        """The ghost nodes of the horizontal connections between active cells whose
        centers are not on a line normal to their face. MODFLOW 6's implicit GNC
        needs BICGSTAB in IMS."""
        found, weights, left_out = _read_ghost_nodes(self._handle(), "layers")
        layers, cells, nodes = (a.reshape(-1, 4) for a in self._layer_cells(found))
        return GhostNodes(layers, cells, nodes, weights, left_out)

    def _layer_cells(self, found):
        """The layer, cell, and DISU node of each cell in the layers, or -1."""
        # at least 1, so that a grid without cells divides
        cell_count = max(len(self.grid.cells), 1)
        inside = found >= 0
        index = np.where(inside, found, 0)
        return (
            np.where(inside, index // cell_count, -1).astype(np.intc),
            np.where(inside, index % cell_count, -1).astype(np.intc),
            np.where(inside, self.nodes.ravel()[index], -1).astype(np.intc),
        )

    def _handle(self):
        """A C API handle of the layers, to free."""
        layer_count, cell_count = self.botm.shape
        # the arrays are kept while their pointers are used
        _tops, top_pointer = _doubles(self.top)
        _bottoms, bottom_pointer = _doubles(self.botm)
        _domain, domain_pointer = _ints(self.idomain)
        api = _api()
        grid_handle = _grid_handle(self.grid)
        try:
            handle = LAYERS_POINTER()
            # the thin cells are pass-through already
            _check(
                api.mgu_grid_layers(
                    grid_handle,
                    layer_count,
                    cell_count,
                    top_pointer,
                    bottom_pointer,
                    domain_pointer,
                    0.0,
                    ctypes.byref(handle),
                )
            )
        finally:
            api.mgu_grid_free(grid_handle)
        try:
            _check(
                api.mgu_layers_set_connectivity(
                    handle, _CONNECTIVITY[self.connectivity]
                )
            )
            _check(
                api.mgu_layers_set_ghost_node_tolerance(
                    handle, self.ghost_node_tolerance
                )
            )
        except BaseException:
            api.mgu_layers_free(handle)
            raise
        return handle

    def disv_arguments(self):
        """The arguments of flopy's ModflowGwfdisv for the layers; DISV
        connects layers only as layered connectivity does, whatever the
        layers' connectivity."""
        layer_count, cell_count = self.botm.shape
        return {
            "nlay": layer_count,
            "ncpl": cell_count,
            "nvert": len(self.grid.vertices),
            "top": self.top,
            "botm": self.botm,
            "idomain": self.idomain,
            "vertices": self.grid.disv_vertices(),
            "cell2d": self.grid.disv_cell2d(),
        }

    def disu_arguments(self):
        """The arguments of flopy's ModflowGwfdisu for the layers, with each
        node's cell as its vertices."""
        d = self.disu
        centers = self.grid.centers[d.cells].tolist()
        corners = [self.grid.cells[cell].tolist() for cell in d.cells]
        cell2d = [
            [node, x, y, len(cell), *cell]
            for node, ((x, y), cell) in enumerate(zip(centers, corners, strict=True))
        ]
        return _disu_arguments(
            d, len(self.grid.vertices), self.grid.disv_vertices(), cell2d
        )


def _layer_values(values, layer_count, cell_count, name, dtype):
    """Values for each cell in each layer from a number, or for each layer a
    number or a value for each cell."""
    try:
        if isinstance(values, (list, tuple)):
            # a number or a value for each cell, for each layer
            array = np.array(
                [
                    np.broadcast_to(np.asarray(v, dtype=dtype), cell_count)
                    for v in values
                ]
            )
        else:
            array = np.asarray(values, dtype=dtype)
            if array.ndim == 1:
                array = array[:, np.newaxis]
        return np.ascontiguousarray(np.broadcast_to(array, (layer_count, cell_count)))
    except ValueError:
        if isinstance(values, (list, tuple)):
            shape = f"the shapes {[np.shape(v) for v in values]}"
        else:
            shape = f"shape {np.shape(values)}"
        raise ValueError(
            f"{name} must be a number, a value for each of {layer_count} layers, "
            f"or shape ({layer_count}, {cell_count}), not {shape}"
        ) from None


def read_shapefile(name, marker=0, spacing=0.0, attribute=0.0, area_limit=0.0):
    """A list of a Feature for each part of the shapes of a shapefile.

    Each value is a number or the name of the .dbf field that holds it.
    A marker must be a whole number. Coordinates must be projected in feet or
    meters; a .prj with geographic coordinates raises Error."""
    arguments = []
    for value, whole in (
        (marker, True),
        (spacing, False),
        (attribute, False),
        (area_limit, False),
    ):
        if isinstance(value, str):
            arguments += [value.encode(), 0]
        else:
            number = float(value)
            arguments += [None, _int(number, "marker") if whole else number]
    api = _api()
    handle = FEATURES_POINTER()
    try:
        _check(
            api.mgu_shapefile_read(os.fsencode(name), *arguments, ctypes.byref(handle))
        )
        feature_count = ctypes.c_int()
        point_count = ctypes.c_int()
        _check(
            api.mgu_features_count(
                handle, ctypes.byref(feature_count), ctypes.byref(point_count)
            )
        )
        n = feature_count.value
        kinds, kind_pointer = _ints(np.zeros(n))
        rows, row_pointer = _ints(np.zeros(n))
        offsets, offset_pointer = _ints(np.zeros(n + 1))
        xy, xy_pointer = _doubles(np.zeros((point_count.value, 2)))
        markers, marker_pointer = _ints(np.zeros(n))
        values = [_doubles(np.zeros(n)) for _ in range(3)]
        has_z, has_z_pointer = _ints(np.zeros(n))
        z, z_pointer = _doubles(np.zeros(point_count.value))
        _check(
            api.mgu_features(
                handle,
                n,
                kind_pointer,
                row_pointer,
                offset_pointer,
                point_count.value,
                xy_pointer,
                marker_pointer,
                *(pointer for _, pointer in values),
            )
        )
        _check(
            api.mgu_features_elevations(
                handle, n, has_z_pointer, point_count.value, z_pointer
            )
        )
    finally:
        api.mgu_features_free(handle)
    spacings, attributes, area_limits = (array for array, _ in values)
    return [
        Feature(
            KINDS[kinds[i]],
            xy[offsets[i] : offsets[i + 1]].copy(),
            int(rows[i]),
            int(markers[i]),
            float(spacings[i]),
            float(attributes[i]),
            float(area_limits[i]),
            z[offsets[i] : offsets[i + 1]].copy() if has_z[i] else None,
        )
        for i in range(n)
    ]


def _layer_count(botm):
    """The number of layers botm gives, as grid_layers() takes it."""
    scalar = not isinstance(botm, (list, tuple)) and np.ndim(botm) == 0
    return 1 if scalar else len(botm)


def _disu_arguments(d, nvert, vertices, cell2d):
    """The arguments of flopy's ModflowGwfdisu for a Disu and its vertices."""
    return {
        "nodes": len(d.cells),
        "nja": len(d.ja),
        "nvert": nvert,
        "top": d.top,
        "bot": d.bot,
        "area": d.area,
        "iac": d.iac,
        "ja": d.ja,
        "ihc": d.ihc,
        "cl12": d.cl12,
        "hwva": d.hwva,
        "angldegx": d.angldegx,
        "vertices": vertices,
        "cell2d": cell2d,
    }


def _read_ghost_nodes(handle, prefix):
    """The cells of each ghost node, four to a node, its weights, and the
    count left out, of layers or layer grids, by the C functions with the
    prefix; frees the handle."""
    api = _api()
    try:
        count = ctypes.c_int()
        left_out = ctypes.c_int()
        _check(
            getattr(api, f"mgu_{prefix}_ghost_node_count")(
                handle, ctypes.byref(count), ctypes.byref(left_out)
            )
        )
        found, found_pointer = _ints(np.zeros(4 * count.value))
        weights, weight_pointer = _doubles(np.zeros((count.value, 2)))
        _check(
            getattr(api, f"mgu_{prefix}_ghost_nodes")(
                handle, count.value, found_pointer, weight_pointer
            )
        )
    finally:
        getattr(api, f"mgu_{prefix}_free")(handle)
    return found, weights, left_out.value


def _read_disu(api, handle, prefix):
    """The DISU nodes' cells, and the values of a Disu after its layers and
    cells, of layers or layer grids, by the C functions with the prefix."""
    node_count = ctypes.c_int()
    count = ctypes.c_int()
    _check(
        getattr(api, f"mgu_{prefix}_disu_count")(
            handle, ctypes.byref(node_count), ctypes.byref(count)
        )
    )
    n = node_count.value
    cells, cell_pointer = _ints(np.zeros(n))
    node_top, node_top_pointer = _doubles(np.zeros(n))
    node_bot, node_bot_pointer = _doubles(np.zeros(n))
    area, area_pointer = _doubles(np.zeros(n))
    _check(
        getattr(api, f"mgu_{prefix}_disu_nodes")(
            handle,
            n,
            cell_pointer,
            node_top_pointer,
            node_bot_pointer,
            area_pointer,
        )
    )
    offsets, offset_pointer = _ints(np.zeros(n + 1))
    ja, ja_pointer = _ints(np.zeros(count.value))
    ihc, ihc_pointer = _ints(np.zeros(count.value))
    cl12, cl12_pointer = _doubles(np.zeros(count.value))
    hwva, hwva_pointer = _doubles(np.zeros(count.value))
    angles, angle_pointer = _doubles(np.zeros(count.value))
    _check(
        getattr(api, f"mgu_{prefix}_disu_connections")(
            handle,
            n,
            offset_pointer,
            count,
            ja_pointer,
            ihc_pointer,
            cl12_pointer,
            hwva_pointer,
            angle_pointer,
        )
    )
    return cells, (
        node_top,
        node_bot,
        area,
        np.diff(offsets).astype(np.intc),
        ja,
        ihc,
        cl12,
        hwva,
        angles,
    )


# the C API's MGU_LAYERED and MGU_FULL
_CONNECTIVITY = {"layered": 0, "full": 1}


def grid_layers(
    grid,
    top,
    botm,
    idomain=None,
    minimum_thickness=0.0,
    connectivity="layered",
    ghost_node_tolerance=1e-9,
):
    """Layers of a grid from top, a number or a value for each cell, and botm,
    a number or a value for each cell for each layer; idomain, if given, is as
    botm.

    An active cell thinner than minimum_thickness, if positive, becomes
    pass-through (idomain -1). connectivity "full" connects each DISU node to
    every cell across a face whose elevations overlap its own (IHC 2), for
    XT3D in a vertically offset grid; such layers have no ghost nodes. A face
    needs no ghost node where the line between its cells' centers is tilted
    from its normal by no more than ghost_node_tolerance, the angle's sine;
    the default of 1e-9 leaves out those from rounding in the grid's own
    arithmetic, and about 1e-4 suits a Voronoi grid read from files and
    leaves the ghost nodes of other grids, such as a quadtree, as they are.
    Raises Error if an active cell is not thicker than 0, the grid's cells
    cannot be connected, or ghost_node_tolerance is not from 0 to below 1."""
    if connectivity not in _CONNECTIVITY:
        raise ValueError(
            f'connectivity must be "layered" or "full", not {connectivity!r}'
        )
    cell_count = len(grid.cells)
    layer_count = _layer_count(botm)
    if layer_count == 0:
        raise ValueError("botm must have a bottom for at least one layer")
    bottoms = _layer_values(botm, layer_count, cell_count, "botm", np.float64)
    tops = np.asarray(top, dtype=np.float64)
    if tops.ndim == 0:
        tops = np.full(cell_count, tops)
    elif tops.shape != (cell_count,):
        raise ValueError(
            f"top must be a number or one of {cell_count} values, not shape "
            f"{tops.shape}"
        )
    domain_pointer = None
    given = np.ones((layer_count, cell_count), dtype=np.intc)
    if idomain is not None:
        domain = _integers(
            _layer_values(idomain, layer_count, cell_count, "idomain", np.float64),
            "idomain",
        )
        domain, domain_pointer = _ints(domain)
        given = domain.copy()
    tops, top_pointer = _doubles(tops)
    bottoms, bottom_pointer = _doubles(bottoms)
    api = _api()
    grid_handle = _grid_handle(grid)
    try:
        handle = LAYERS_POINTER()
        _check(
            api.mgu_grid_layers(
                grid_handle,
                layer_count,
                cell_count,
                top_pointer,
                bottom_pointer,
                domain_pointer,
                float(minimum_thickness),
                ctypes.byref(handle),
            )
        )
    finally:
        api.mgu_grid_free(grid_handle)
    try:
        _check(api.mgu_layers_set_connectivity(handle, _CONNECTIVITY[connectivity]))
        _check(
            api.mgu_layers_set_ghost_node_tolerance(handle, float(ghost_node_tolerance))
        )
        result, result_pointer = _ints(np.zeros((layer_count, cell_count)))
        _check(api.mgu_layers_idomain(handle, result.size, result_pointer))
        bottoms, bottom_pointer = _doubles(np.zeros((layer_count, cell_count)))
        _check(api.mgu_layers_bottoms(handle, bottoms.size, bottom_pointer))
        cells, disu_values = _read_disu(api, handle, "layers")
        n = len(cells)
    finally:
        api.mgu_layers_free(handle)
    nodes = np.full(layer_count * cell_count, -1, dtype=np.intc)
    nodes[cells] = np.arange(n, dtype=np.intc)
    disu = Disu(
        cells // cell_count if cell_count else cells,
        cells % cell_count if cell_count else cells,
        *disu_values,
    )
    return Layers(
        grid,
        tops,
        bottoms,
        result,
        nodes.reshape(layer_count, cell_count),
        disu,
        given.reshape(layer_count, cell_count),
        float(minimum_thickness),
        connectivity,
        float(ghost_node_tolerance),
    )


def split_grid(grid, levels):
    """The grid with each triangle split into four levels[cell] times; levels is
    a number or one for each cell. Raises Error if a level is negative or over
    16, the grid would have over 1e7 cells, or a split cell is not a
    triangle."""
    levels = _integers(levels, "levels")
    if levels.ndim == 0:
        levels = np.full(len(grid.cells), levels)
    levels, level_pointer = _ints(levels)
    api = _api()
    grid_handle = _grid_handle(grid, with_attributes=True)
    try:
        result = GRID_POINTER()
        _check(
            api.mgu_grid_split(
                grid_handle, len(levels), level_pointer, ctypes.byref(result)
            )
        )
    finally:
        api.mgu_grid_free(grid_handle)
    try:
        return _grid_from_handle(result)
    finally:
        api.mgu_grid_free(result)


@dataclass(eq=False)
class LayerGrids:
    """Layers whose grids split the same grid's triangles to different
    levels, for MODFLOW DISU; indices are zero based. Each layer's values are
    for the cells of its own grid."""

    # the grid of each layer
    grids: list
    # the top and bottom of each cell of each layer
    top: list
    botm: list
    # > 0 active, 0 not in the model, < 0 vertical pass-through, for each
    # cell of each layer, with the pass-through cells the minimum thickness
    # made; the bottoms with those above their tops moved up to them
    idomain: list
    # the DISU data; its layers and cells are each node's layer and its cell
    # in that layer's grid
    disu: Disu
    # makes a C API handle of the layers, to free, for the ghost nodes
    _handle: object

    def ghost_nodes(self):
        """The ghost nodes of each layer's horizontal connections and of the
        vertical connections between active cells whose centers are apart."""
        found, weights, left_out = _read_ghost_nodes(self._handle(), "layer_grids")
        offsets = np.cumsum([0] + [len(grid.cells) for grid in self.grids])
        layers = (np.searchsorted(offsets, found, side="right") - 1).astype(np.intc)
        cells = (found - offsets[layers]).astype(np.intc)
        nodes = np.full(offsets[-1], -1, dtype=np.intc)
        nodes[offsets[self.disu.layers] + self.disu.cells] = np.arange(
            len(self.disu.cells), dtype=np.intc
        )
        return GhostNodes(
            layers.reshape(-1, 4),
            cells.reshape(-1, 4),
            nodes[found].reshape(-1, 4),
            weights,
            left_out,
        )

    def disu_arguments(self):
        """The arguments of flopy's ModflowGwfdisu for the layers, with each
        node's cell as its vertices, the layers' vertices one after another."""
        d = self.disu
        first = np.cumsum([0] + [len(grid.vertices) for grid in self.grids])
        vertices = [
            [int(first[layer]) + i, float(x), float(y)]
            for layer, grid in enumerate(self.grids)
            for i, (x, y) in enumerate(grid.vertices)
        ]
        cell2d = []
        for node, (layer, cell) in enumerate(zip(d.layers, d.cells, strict=True)):
            grid = self.grids[layer]
            corners = (grid.cells[cell] + first[layer]).tolist()
            x, y = grid.centers[cell]
            cell2d.append([node, float(x), float(y), len(corners), *corners])
        return _disu_arguments(d, len(vertices), vertices, cell2d)


def _split_layers_handle(grid, levels, top, botm, idomain, minimum_thickness):
    """A C API handle of split layers, to free."""
    layer_count, cell_count = levels.shape
    _levels, level_pointer = _ints(levels)
    tops, top_pointer = _doubles(top)
    bottoms, bottom_pointer = _doubles(np.concatenate(botm))
    # the domain array is kept while its pointer is used
    _domain, domain_pointer = (None, None)
    if idomain is not None:
        _domain, domain_pointer = _ints(np.concatenate(idomain))
    api = _api()
    grid_handle = _grid_handle(grid, with_attributes=True)
    try:
        handle = LAYER_GRIDS_POINTER()
        _check(
            api.mgu_grid_split_layers(
                grid_handle,
                layer_count,
                cell_count,
                level_pointer,
                len(tops),
                top_pointer,
                len(bottoms),
                bottom_pointer,
                domain_pointer,
                float(minimum_thickness),
                ctypes.byref(handle),
            )
        )
    finally:
        api.mgu_grid_free(grid_handle)
    return handle


def _per_layer(values, name, counts):
    """A float array for each layer's cells from a number for every cell, or
    for each layer a number or a value for each of its cells."""
    if not isinstance(values, (list, tuple)) and np.ndim(values) == 0:
        values = [values] * len(counts)
    if len(values) != len(counts):
        raise ValueError(f"{name} must have a value for each of {len(counts)} layers")
    result = []
    for layer, (value, count) in enumerate(zip(values, counts, strict=True)):
        array = np.asarray(value, dtype=np.float64)
        if array.ndim == 0:
            array = np.full(count, array)
        if array.shape != (count,):
            raise ValueError(
                f"{name} of layer {layer} must be a number or {count} values, not "
                f"shape {array.shape}"
            )
        result.append(array)
    return result


def _layer_grids(grids, top, botm, idomain, make_handle):
    """LayerGrids of grids from the values split_layers() and
    voronoi_layers() take, with make_handle(top, bottoms, domains) making the
    C API handle."""
    counts = [len(g.cells) for g in grids]
    tops = _per_layer([top] + [0.0] * (len(counts) - 1), "top", counts)[0]
    bottoms = _per_layer(botm, "botm", counts)
    domains = None
    if idomain is not None:
        domains = [
            _integers(values, "idomain").astype(np.intc)
            for values in _per_layer(idomain, "idomain", counts)
        ]
    api = _api()
    handle = make_handle(tops, bottoms, domains)
    try:
        total = sum(counts)
        all_tops, all_top_pointer = _doubles(np.zeros(total))
        _check(api.mgu_layer_grids_top(handle, total, all_top_pointer))
        all_bottoms, all_bottom_pointer = _doubles(np.zeros(total))
        _check(api.mgu_layer_grids_bottoms(handle, total, all_bottom_pointer))
        all_domains, all_domain_pointer = _ints(np.zeros(total))
        _check(api.mgu_layer_grids_idomain(handle, total, all_domain_pointer))
        cells, disu_values = _read_disu(api, handle, "layer_grids")
    finally:
        api.mgu_layer_grids_free(handle)
    first = np.cumsum([0, *counts])
    node_layers = (np.searchsorted(first, cells, side="right") - 1).astype(np.intc)
    disu = Disu(
        node_layers,
        (cells - first[node_layers]).astype(np.intc),
        *disu_values,
    )
    return LayerGrids(
        grids,
        np.split(all_tops, first[1:-1]),
        np.split(all_bottoms, first[1:-1]),
        np.split(all_domains, first[1:-1]),
        disu,
        lambda: make_handle(tops, bottoms, domains),
    )


def split_layers(grid, levels, top, botm, idomain=None, minimum_thickness=0.0):
    """Layers whose grids are split_grid(grid, levels[layer]), for DISU only.
    top is for the first layer's cells, and botm and idomain for each layer's
    cells, each a number or a value for each cell; minimum_thickness is as for
    grid_layers(). Raises ValueError if a count does not match or a cell is
    not a centroid-centered triangle, and as split_grid() and grid_layers()
    do."""
    levels = np.atleast_2d(_integers(levels, "levels")).astype(np.intc)
    cell_count = levels.shape[1]
    if cell_count != len(grid.cells):
        raise ValueError(
            f"levels must have {len(grid.cells)} values for each layer, "
            f"not {cell_count}"
        )
    grids = [split_grid(grid, layer_levels) for layer_levels in levels]
    return _layer_grids(
        grids,
        top,
        botm,
        idomain,
        lambda tops, bottoms, domains: _split_layers_handle(
            grid, levels, tops, bottoms, domains, minimum_thickness
        ),
    )


def _voronoi_layers_handle(grids, top, botm, idomain, minimum_thickness, voronoi=True):
    """A C API handle of Voronoi layers, or with voronoi False, of any grids'
    layers, to free."""
    tops, top_pointer = _doubles(top)
    bottoms, bottom_pointer = _doubles(np.concatenate(botm))
    # the domain array is kept while its pointer is used
    _domain, domain_pointer = (None, None)
    if idomain is not None:
        _domain, domain_pointer = _ints(np.concatenate(idomain))
    api = _api()
    grid_handles = []
    try:
        for grid in grids:
            grid_handles.append(_grid_handle(grid, with_attributes=True))
        handles = (GRID_POINTER * len(grids))(*grid_handles)
        handle = LAYER_GRIDS_POINTER()
        _check(
            (api.mgu_voronoi_layers if voronoi else api.mgu_stacked_layers)(
                len(grids),
                handles,
                len(tops),
                top_pointer,
                len(bottoms),
                bottom_pointer,
                domain_pointer,
                float(minimum_thickness),
                ctypes.byref(handle),
            )
        )
    finally:
        for grid_handle in grid_handles:
            api.mgu_grid_free(grid_handle)
    return handle


def voronoi_layers(grids, top, botm, idomain=None, minimum_thickness=0.0):
    """Layers of Voronoi grids of the same model area, grids[layer] the grid
    of each layer, for DISU only; top, botm, idomain, and minimum_thickness
    are as for split_layers()."""
    grids = list(grids)
    return _layer_grids(
        grids,
        top,
        botm,
        idomain,
        lambda tops, bottoms, domains: _voronoi_layers_handle(
            grids, tops, bottoms, domains, minimum_thickness
        ),
    )


def stacked_layers(grids, top, botm, idomain=None, minimum_thickness=0.0):
    """Layers of grids of the same model area, grids[layer] the grid of each
    layer, such as quadtrees refined differently in each layer
    (quadtree_layer_grids); as voronoi_layers takes them, without needing
    Voronoi grids. The layers are for DISU only."""
    grids = list(grids)
    return _layer_grids(
        grids,
        top,
        botm,
        idomain,
        lambda tops, bottoms, domains: _voronoi_layers_handle(
            grids, tops, bottoms, domains, minimum_thickness, voronoi=False
        ),
    )


def _turn(angle):
    """The cosine and sine of angle degrees, exact for a multiple of 90."""
    angle = float(angle)
    if not np.isfinite(angle):
        raise ValueError(f"angle must be finite, not {angle}")
    turns = math.fmod(angle / 90.0, 4.0)
    if turns == round(turns):
        return [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][round(turns) % 4]
    radians = np.radians(float(angle))
    return float(np.cos(radians)), float(np.sin(radians))


def _to_frame(points, x_origin, y_origin, angle):
    """Points of x and y in the frame of a grid turned angle degrees
    counterclockwise about the origin; unchanged for no angle."""
    c, s = _turn(angle)
    if not angle:
        return points
    dx, dy = points[:, 0] - x_origin, points[:, 1] - y_origin
    return np.column_stack((x_origin + c * dx + s * dy, y_origin - s * dx + c * dy))


def _rotated(api, handle, x_origin, y_origin, angle):
    """The grid of a handle, turned angle degrees about the origin."""
    if angle:
        _check(
            api.mgu_grid_rotate(handle, float(x_origin), float(y_origin), float(angle))
        )
    return _grid_from_handle(handle)


def structured_grid(
    delr,
    delc,
    x_origin=0.0,
    y_origin=0.0,
    parts=1,
    domain=None,
    holes=(),
    angle=0.0,
):
    """The grid of the rectangles of DIS column spacing (delr) and row spacing
    (delc), its lower left corner at the origin, numbered row by row from the
    top; parts is 1, 2, or 4 cells for each rectangle. With domain and holes,
    polygons of x and y, only rectangles centered in the domain are kept.
    angle turns the grid counterclockwise about the origin, as ANGROT does."""
    _turn(angle)  # a ValueError if it is not finite
    delr = np.atleast_1d(np.asarray(delr, dtype=np.float64))
    delc = np.atleast_1d(np.asarray(delc, dtype=np.float64))
    if delr.ndim != 1 or delc.ndim != 1:
        raise ValueError("delr and delc must each be a number or one value for each")
    delr, delr_pointer = _doubles(delr)
    delc, delc_pointer = _doubles(delc)
    api = _api()
    handle = GRID_POINTER()
    holes = list(holes)
    if domain is None and holes:
        raise ValueError("holes are for a grid with a domain")
    if domain is not None:
        if parts != 1:
            raise ValueError("a domain is for rectangles as cells (parts=1)")
        first = np.asarray(domain[0], dtype=np.float64)
        polygons = [domain] if first.ndim == 1 else list(domain)
        arrays = [
            np.asarray(polygon, dtype=np.float64) for polygon in [*polygons, *holes]
        ]
        for array in arrays:
            if array.ndim != 2 or array.shape[1] != 2:
                raise ValueError(
                    "each polygon must be an array of x and y of each point"
                )
        arrays = [_to_frame(array, x_origin, y_origin, angle) for array in arrays]
        _offsets, offset_pointer = _ints(
            np.r_[0, np.cumsum([len(array) for array in arrays])]
        )
        _xy, xy_pointer = _doubles(np.concatenate(arrays))
        _is_hole, hole_pointer = _ints(
            np.r_[np.zeros(len(polygons)), np.ones(len(holes))]
        )
        _check(
            api.mgu_grid_structured_domain(
                len(delr),
                delr_pointer,
                len(delc),
                delc_pointer,
                float(x_origin),
                float(y_origin),
                len(arrays),
                offset_pointer,
                xy_pointer,
                hole_pointer,
                ctypes.byref(handle),
            )
        )
        try:
            return _rotated(api, handle, x_origin, y_origin, angle)
        finally:
            api.mgu_grid_free(handle)
    _check(
        api.mgu_grid_structured(
            len(delr),
            delr_pointer,
            len(delc),
            delc_pointer,
            float(x_origin),
            float(y_origin),
            _int(parts, "parts"),
            ctypes.byref(handle),
        )
    )
    try:
        return _rotated(api, handle, x_origin, y_origin, angle)
    finally:
        api.mgu_grid_free(handle)


def quadtree_grid(
    delr,
    delc,
    x_origin=0.0,
    y_origin=0.0,
    features=(),
    domain=None,
    holes=(),
    angle=0.0,
):
    """The quadtree grid of the rectangles of DIS column and row spacing,
    split into four to each feature's level, cells sharing a face at most one
    level apart. Each feature is (kind, points, level), kind "point", "line",
    or "polygon"; domain, holes, and angle are as for structured_grid.
    Each cell's attribute is its level. Warns of each feature outside the
    grid."""
    return quadtree_layer_grids(
        delr, delc, x_origin, y_origin, [features], domain, holes, angle
    )[0]


def quadtree_layer_grids(
    delr,
    delc,
    x_origin=0.0,
    y_origin=0.0,
    layer_features=((),),
    domain=None,
    holes=(),
    angle=0.0,
):
    """The quadtree grids of layers of the same rectangles, each split where
    its layer's features are (layer_features[layer], a list of features as
    quadtree_grid takes them), cells sharing a face in a layer or with the
    layers above and below at most one level apart; a grid for each layer,
    for stacked_layers; angle is as for quadtree_grid."""
    _turn(angle)  # a ValueError if it is not finite
    kinds_of = {"point": 0, "line": 1, "polygon": 2}
    delr, delr_pointer = _doubles(np.atleast_1d(np.asarray(delr, dtype=np.float64)))
    delc, delc_pointer = _doubles(np.atleast_1d(np.asarray(delc, dtype=np.float64)))
    layer_features = [list(features) for features in layer_features]
    if any(
        isinstance(features, (list, tuple))
        and len(features) == 3
        and isinstance(features[0], str)
        for features in layer_features
    ):
        raise ValueError("layer_features must be a list of each layer's features")
    layers, kinds, levels, feature_arrays = [], [], [], []
    for layer, features in enumerate(layer_features):
        for kind, points, level in features:
            if kind not in kinds_of:
                raise ValueError(
                    f"a feature's kind must be point, line, or polygon, not {kind}"
                )
            array = np.atleast_2d(np.asarray(points, dtype=np.float64))
            if array.ndim != 2 or array.shape[1] != 2:
                raise ValueError("a feature's points must be x and y of each")
            layers.append(layer)
            kinds.append(kinds_of[kind])
            levels.append(_int(level, "level"))
            feature_arrays.append(_to_frame(array, x_origin, y_origin, angle))
    _layers, layer_pointer = _ints(np.array(layers))
    _kinds, kind_pointer = _ints(np.array(kinds))
    _levels, level_pointer = _ints(np.array(levels))
    _feature_offsets, feature_offset_pointer = _ints(
        np.r_[0, np.cumsum([len(a) for a in feature_arrays])]
    )
    _feature_xy, feature_xy_pointer = _doubles(
        np.concatenate(feature_arrays) if feature_arrays else np.zeros((0, 2))
    )
    holes = list(holes)
    polygons = []
    if domain is not None:
        first = np.asarray(domain[0], dtype=np.float64)
        polygons = [domain] if first.ndim == 1 else list(domain)
    elif holes:
        raise ValueError("holes are for a grid with a domain")
    arrays = [
        _to_frame(np.asarray(p, dtype=np.float64), x_origin, y_origin, angle)
        for p in [*polygons, *holes]
    ]
    _offsets, offset_pointer = _ints(np.r_[0, np.cumsum([len(a) for a in arrays])])
    _xy, xy_pointer = _doubles(np.concatenate(arrays) if arrays else np.zeros((0, 2)))
    _is_hole, hole_pointer = _ints(np.r_[np.zeros(len(polygons)), np.ones(len(holes))])
    api = _api()
    handles = (GRID_POINTER * len(layer_features))()
    _check(
        api.mgu_grid_quadtree_layers(
            len(delr),
            delr_pointer,
            len(delc),
            delc_pointer,
            float(x_origin),
            float(y_origin),
            len(layer_features),
            len(kinds),
            layer_pointer,
            kind_pointer,
            level_pointer,
            feature_offset_pointer,
            feature_xy_pointer,
            len(arrays),
            offset_pointer,
            xy_pointer,
            hole_pointer,
            handles,
        )
    )
    try:
        return [_rotated(api, handle, x_origin, y_origin, angle) for handle in handles]
    finally:
        for handle in handles:
            api.mgu_grid_free(handle)


def graded_spacing(start, end, features, smallest, growth, largest):
    """DIS column or row spacing from start to end, smallest over each feature,
    a coordinate for a point or a (low, high) pair for a span, and growing by
    at most growth (over 1) up to largest away from them. For DELC, give y and
    reverse the spacing."""
    lows, highs = [], []
    for feature in features:
        values = np.atleast_1d(np.asarray(feature, dtype=np.float64))
        if values.shape not in ((1,), (2,)):
            raise ValueError("each feature must be a coordinate or a low and high pair")
        lows.append(values[0])
        highs.append(values[-1])
    lows, lows_pointer = _doubles(np.array(lows, dtype=np.float64))
    highs, highs_pointer = _doubles(np.array(highs, dtype=np.float64))
    api = _api()
    count = ctypes.c_int()
    arguments = [
        float(start),
        float(end),
        len(lows),
        lows_pointer,
        highs_pointer,
        float(smallest),
        float(growth),
        float(largest),
    ]
    # the count only; the call that fills the widths gives the warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", MguWarning)
        _check(api.mgu_graded_spacing(*arguments, 0, None, ctypes.byref(count)))
    widths, widths_pointer = _doubles(np.zeros(count.value))
    _check(
        api.mgu_graded_spacing(
            *arguments, count.value, widths_pointer, ctypes.byref(count)
        )
    )
    return widths


def merge_grids(grids, tolerance=0.0):
    """One grid of the cells of several, merging vertices within tolerance so
    the cells share faces; a cell's source is its index in the grids' cells,
    one grid after another."""
    grids = list(grids)
    api = _api()
    handles = []
    try:
        for grid in grids:
            handles.append(_grid_handle(grid, with_attributes=True))
        array = (GRID_POINTER * len(handles))(*handles)
        merged = GRID_POINTER()
        _check(
            api.mgu_grids_merge(
                len(handles), array, float(tolerance), ctypes.byref(merged)
            )
        )
    finally:
        for handle in handles:
            api.mgu_grid_free(handle)
    try:
        return _grid_from_handle(merged)
    finally:
        api.mgu_grid_free(merged)


def _named_values(values, count):
    """The names and values, name by name, of a mapping of names to a value
    for each of count cells, as the C API takes them."""
    values = dict(values or {})
    names = (ctypes.c_char_p * max(len(values), 1))(
        *[str(name).encode() for name in values]
    )
    arrays = []
    for name, array in values.items():
        array = np.asarray(array, dtype=np.float64).reshape(-1)
        if len(array) != count:
            raise ValueError(
                f"values {name!r} must have {count} values, not {len(array)}"
            )
        arrays.append(array)
    flat = np.concatenate(arrays) if arrays else np.zeros(0)
    flat, flat_pointer = _doubles(flat)
    return len(values), names, len(flat), flat, flat_pointer


def write_geojson(path, grid, values=None):
    """Write a grid's cells to a GeoJSON file of polygons, for a GIS, with
    values, a mapping of names to a value for each cell, none named cell, x,
    y, or attribute1 to attribute."""
    count, names, size, _flat, flat_pointer = _named_values(values, len(grid.cells))
    api = _api()
    handle = _grid_handle(grid, with_attributes=True)
    try:
        _check(
            api.mgu_grid_write_geojson(
                handle, os.fsencode(path), count, names, size, flat_pointer
            )
        )
    finally:
        api.mgu_grid_free(handle)


def write_vtk(path, layers, values=None):
    """Write the active cells of layers to a VTK file (.vtu) of prisms, for
    viewing in 3D, with values, a mapping of names to a value for each active
    cell or for each cell of each layer."""
    d = layers.disu
    if isinstance(layers, LayerGrids):
        grids = layers.grids
        cell_counts = [len(grid.cells) for grid in grids]
    else:
        grids = [layers.grid] * len(layers.botm)
        cell_counts = [len(layers.grid.cells)] * len(layers.botm)
    first_vertex = np.cumsum([0] + [len(grid.vertices) for grid in grids])
    vertices = np.concatenate([grid.vertices for grid in grids]).astype(np.float64)
    polygons = [
        np.asarray(grids[layer].cells[cell]) + first_vertex[layer]
        for layer, cell in zip(d.layers, d.cells, strict=True)
    ]
    first_cell = np.cumsum([0, *cell_counts])
    node_values = {}
    for name, array in (values or {}).items():
        # a list of an array for each layer, not a list of numbers
        if (
            isinstance(array, (list, tuple))
            and len(array) == len(grids)
            and all(np.ndim(a) == 1 for a in array)
        ):
            array = np.concatenate([np.asarray(a, dtype=np.float64) for a in array])
        array = np.asarray(array, dtype=np.float64).reshape(-1)
        if len(array) == first_cell[-1] and len(array) != len(d.cells):
            array = array[first_cell[d.layers] + d.cells]
        elif len(array) != len(d.cells):
            raise ValueError(
                f"values {name!r} must have a value for each of {len(d.cells)} nodes "
                f"or each of {first_cell[-1]} cells of the layers, not {len(array)}"
            )
        node_values[name] = array
    count, names, size, _flat, flat_pointer = _named_values(node_values, len(d.cells))
    offsets = np.concatenate([[0], np.cumsum([len(p) for p in polygons])])
    corners = np.concatenate(polygons) if polygons else np.zeros(0)
    # the arrays are kept while their pointers are used
    _vertex_xy, vertex_pointer = _doubles(vertices)
    offsets, offset_pointer = _ints(offsets)
    corners, corner_pointer = _ints(corners)
    _top, top_pointer = _doubles(d.top)
    _bottom, bottom_pointer = _doubles(d.bot)
    _check(
        _api().mgu_write_vtk(
            os.fsencode(path),
            len(vertices),
            vertex_pointer,
            len(polygons),
            offset_pointer,
            len(corners),
            corner_pointer,
            top_pointer,
            bottom_pointer,
            count,
            names,
            size,
            flat_pointer,
        )
    )
