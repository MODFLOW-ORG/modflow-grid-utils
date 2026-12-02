"""
Features read from GIS files, GeoDataFrames, and shapely geometries.

Each part of a feature becomes the (x, y) points Geometry and the mapping
functions take; geopandas and shapely are imported only when features are
read.
"""

import os
import warnings
from dataclasses import dataclass

import numpy as np

from ._library import TriangleUtilsWarning

KINDS = ("polygon", "hole_polygon", "line", "point")
# the meters in a meter, an international foot, and a US survey foot
UNIT_METERS = (1.0, 0.3048, 1200.0 / 3937.0)


@dataclass(eq=False)
class Feature:
    """One part of a feature: its kind (one of KINDS), its (x, y) points, the
    row of the source it came from, its values, and the elevation of each
    point, or None if the source has none."""

    kind: str
    points: np.ndarray
    row: int
    marker: int = 0
    spacing: float = 0.0
    attribute: float = 0.0
    area_limit: float = 0.0
    z: np.ndarray | None = None


def _frame(source, layer):
    """The source as a GeoDataFrame, or a list of shapely geometries."""
    if isinstance(source, (str, os.PathLike)):
        import geopandas
        import shapely

        try:
            return geopandas.read_file(source, layer=layer)
        except shapely.errors.GEOSException as error:
            # GDAL reads a multipatch of triangle strips or fans as a TIN,
            # which shapely does not take
            raise ValueError(
                f"{source} has a shape that cannot be read ({error}), such as a "
                "multipatch of triangles; convert it to polygons, for example "
                "with ogr2ogr -nlt MULTIPOLYGON"
            ) from None
    if layer is not None:
        raise ValueError("layer is only for a file")
    if hasattr(source, "geometry"):
        return source
    import shapely

    if isinstance(source, shapely.Geometry):
        return [source]
    return list(source)


def _value(frame, value, name, whole):
    """A function of a row that gives its value: a column's, or a number."""
    if not isinstance(value, str):
        number = _number(value, name, whole)
        return lambda row: number
    if not hasattr(frame, "columns"):
        raise ValueError(f"{name} names a column, but the source has none")
    if value not in frame.columns:
        raise ValueError(f"{name} names column {value!r}, which the source lacks")
    if list(frame.columns).count(value) > 1:
        raise ValueError(f"{name} names column {value!r}, which the source repeats")
    import pandas

    column = frame[value].tolist()

    def row_value(row):
        if pandas.isna(column[row]):
            raise ValueError(f"column {value!r} has no value in row {row}")
        return _number(column[row], f"column {value!r} in row {row}", whole)

    return row_value


def _number(value, name, whole):
    """A finite number, or a whole number if whole; ValueError if not."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number, not {value!r}") from None
    if not np.isfinite(number):
        raise ValueError(f"{name} must be a finite number, not {value!r}")
    if whole:
        from . import _int

        return _int(number, name)
    return number


def _coordinates(geometry):
    """A geometry's points, (x, y) or, if it has z, (x, y, z)."""
    import shapely

    return shapely.get_coordinates(geometry, include_z=geometry.has_z)


def _ring(ring):
    """A ring's points, counterclockwise from its first, without the last,
    which repeats the first."""
    points = _coordinates(ring)[:-1]
    # relative to the first point, so the area of a small ring far from the
    # origin keeps its sign
    x, y = (points[:, :2] - points[:1, :2]).T
    if np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y) < 0:
        points = np.vstack([points[:1], points[:0:-1]])
    return points


def _parts(geometry):
    """The (kind, points) of each part of a geometry, with z if it has it;
    nothing if it is empty."""
    import shapely

    if geometry is None:
        return
    if not isinstance(geometry, shapely.Geometry):
        raise ValueError(f"{geometry!r} is not a shapely geometry")
    if geometry.is_empty:
        return
    kind = geometry.geom_type
    if kind == "Polygon":
        # counterclockwise, since a shapefile's outer rings are clockwise and
        # the order sets the mesh's numbering
        yield "polygon", _ring(geometry.exterior)
        for ring in geometry.interiors:
            yield "hole_polygon", _ring(ring)
    elif kind in ("LineString", "LinearRing"):
        yield "line", _coordinates(geometry)
    elif kind == "Point":
        yield "point", _coordinates(geometry)
    elif hasattr(geometry, "geoms"):
        for part in geometry.geoms:
            yield from _parts(part)
    else:
        raise ValueError(f"a {kind} is not a point, line, or polygon")


def read_features(
    source, layer=None, marker=0, spacing=0.0, attribute=0.0, area_limit=0.0
):
    """A list of a Feature for each part of the features of a file geopandas
    reads (a shapefile, GeoPackage, or GeoJSON), a GeoDataFrame, or shapely
    geometries.

    Each value is a number or, for a file or GeoDataFrame, the name of the
    column that holds it. A polygon's holes are hole polygons with its values,
    every polygon is counterclockwise, empty and null shapes are skipped, a
    feature's row is its position in the source, and its z is that of its
    points if the source has it. Coordinates must be projected in feet or
    meters: a geographic CRS raises ValueError, a projected one in another
    unit warns, and a source without a CRS is taken to be projected."""
    frame = _frame(source, layer)
    crs = getattr(frame, "crs", None)
    # the horizontal part of a compound CRS, and the source of a bound one
    while crs is not None and (crs.is_compound or crs.is_bound):
        crs = crs.sub_crs_list[0] if crs.is_compound else crs.source_crs
    if crs is not None and crs.is_geographic:
        raise ValueError(
            f"the coordinates are geographic ({crs.name}); project them, for "
            "example with GeoDataFrame.to_crs()"
        )
    if crs is not None and crs.is_projected and crs.axis_info:
        unit = crs.axis_info[0]
        meters = unit.unit_conversion_factor
        if not any(abs(meters - known) <= 1e-6 * known for known in UNIT_METERS):
            warnings.warn(
                f"the coordinates are in {unit.unit_name} ({meters} m), not feet "
                "or meters, so lengths and areas are in that unit",
                TriangleUtilsWarning,
                stacklevel=2,
            )
    # each value's function of a row, with numbers checked now and a
    # column's values when their row has a shape, since a null shape's may
    # be missing
    values = [
        _value(frame, value, name, whole)
        for name, value, whole in (
            ("marker", marker, True),
            ("spacing", spacing, False),
            ("attribute", attribute, False),
            ("area_limit", area_limit, False),
        )
    ]
    geometries = frame.geometry if hasattr(frame, "geometry") else frame
    features = []
    for row, geometry in enumerate(geometries):
        parts = list(_parts(geometry))
        if parts:
            row_values = [value(row) for value in values]
            features.extend(
                Feature(
                    kind,
                    np.array(points[:, :2]),
                    row,
                    *row_values,
                    z=np.array(points[:, 2]) if points.shape[1] == 3 else None,
                )
                for kind, points in parts
            )
    return features
