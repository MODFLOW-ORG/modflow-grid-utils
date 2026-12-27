"""
Grid from GeoDataFrames
=======================

The boundary, streams, and wells of a model area are often already
GeoDataFrames, read from a GIS or built in a script. ``mgu.read_features``
takes a GeoDataFrame directly, with each feature's marker and spacing in its
columns, so no file is written. Below, a boundary, two streams, and two
pumping wells are meshed into a Voronoi grid, and the cells of the wells and
the streams are found from the same frames. Needs geopandas
(modflow-grid-utils[gis]).
"""

import geopandas
import matplotlib.pyplot as plt
import mgu
from matplotlib.collections import PolyCollection
from shapely.geometry import LineString, Point, Polygon

# a projected coordinate system in meters (UTM zone 16N)
CRS = "EPSG:26916"
X0, Y0 = 500000.0, 4400000.0

# %%
# The features
# ------------
# Each frame holds its marker, which identifies its cells later, and its
# spacing, the length of the segments along it. A spacing of 0 keeps a
# line's own points.

boundary = geopandas.GeoDataFrame(
    {"marker": [1], "spacing": [50.0]},
    geometry=[
        Polygon(
            [
                (X0, Y0),
                (X0 + 1200.0, Y0),
                (X0 + 1400.0, Y0 + 900.0),
                (X0 + 300.0, Y0 + 1100.0),
            ]
        )
    ],
    crs=CRS,
)
streams = geopandas.GeoDataFrame(
    {"name": ["North Creek", "South Creek"], "marker": [2, 3], "spacing": [20.0, 20.0]},
    geometry=[
        LineString([(X0 + 350.0, Y0 + 1050.0), (X0 + 600.0, Y0 + 600.0)]),
        LineString(
            [(X0 + 600.0, Y0 + 600.0), (X0 + 800.0, Y0 + 300.0), (X0 + 900.0, Y0)]
        ),
    ],
    crs=CRS,
)
wells = geopandas.GeoDataFrame(
    {"name": ["PW-1", "PW-2"], "radius": [15.0, 25.0]},
    geometry=[Point(X0 + 400.0, Y0 + 400.0), Point(X0 + 1000.0, Y0 + 700.0)],
    crs=CRS,
)

# %%
# Meshing
# -------
# The boundary and the streams are read with their marker and spacing
# columns. Each well gets a ring of points at its radius from the frame, so
# its Voronoi cell is centered on the well and small cells surround it.

columns = {"marker": "marker", "spacing": "spacing"}
geometry = mgu.Geometry()
geometry.add_features(mgu.read_features(boundary, **columns))
geometry.add_features(mgu.read_features(streams, **columns))
for well, radius in zip(mgu.read_features(wells), wells["radius"], strict=True):
    x, y = well.points[0]
    geometry.add_ring(x, y, radius=radius, point_count=8, marker=4)

mesh = mgu.generate(
    geometry, maximum_area=5000.0, minimum_angle=30.0, conforming_delaunay=True
)
grid = mgu.voronoi_grid(mesh)
print(f"{len(grid.cells)} cells")

# %%
# The cells of the wells and the streams
# --------------------------------------
# The wells' cells, for a WEL or MAW package, are found from the frame's
# points, and each stream's cells, for SFR or RIV, from its line, with the
# length of stream in each cell.

well_cells = mgu.cells_at_points(grid, [(p.x, p.y) for p in wells.geometry])
for name, cell in zip(wells["name"], well_cells, strict=True):
    print(f"{name}: cell {cell}")
stream_cells = {}
for name, line in zip(streams["name"], streams.geometry, strict=True):
    stream_cells[name] = mgu.cells_along_line(grid, list(line.coords))
    print(f"{name}: {len(stream_cells[name].cells)} cells")

# %%
# A frame in geographic coordinates (longitude and latitude) raises an error;
# project it first, for example ``mgu.read_features(frame.to_crs(CRS))``.

fig, ax = plt.subplots(figsize=(6.5, 5.5), layout="constrained")
ax.add_collection(
    PolyCollection(
        [grid.vertices[cell] for cell in grid.cells],
        facecolors="none",
        edgecolors="0.6",
        linewidths=0.4,
    )
)
for name, color in zip(streams["name"], ["tab:blue", "tab:cyan"], strict=True):
    cells = stream_cells[name].cells
    ax.add_collection(
        PolyCollection(
            [grid.vertices[grid.cells[c]] for c in cells],
            facecolors=color,
            alpha=0.3,
            edgecolors="none",
        )
    )
ax.add_collection(
    PolyCollection(
        [grid.vertices[grid.cells[c]] for c in well_cells],
        facecolors="tab:red",
        edgecolors="none",
    )
)
boundary.boundary.plot(ax=ax, color="black", linewidth=1.0)
streams.plot(ax=ax, color="tab:blue", linewidth=1.2)
wells.plot(ax=ax, color="black", markersize=8)
ax.set_aspect("equal")
ax.set_xlabel("Easting, in meters")
ax.set_ylabel("Northing, in meters")
ax.ticklabel_format(useOffset=False, style="plain")
plt.show()
