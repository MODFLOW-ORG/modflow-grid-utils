<!-- an absolute link, so the logo also shows on PyPI -->
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/MODFLOW-ORG/modflow-grid-utils/main/doc/logo/mgu-logo-white.svg">
  <img src="https://raw.githubusercontent.com/MODFLOW-ORG/modflow-grid-utils/main/doc/logo/mgu-logo.svg" alt="mgu logo" width="300">
</picture>

# modflow-grid-utils

> [!NOTE]
> modflow-grid-utils is in alpha: until version 1.0, its Python module,
> C library, and command may change between minor versions (0.1 to 0.2).

modflow-grid-utils (mgu, the name of its command, Python module, and C
functions) builds the grids of MODFLOW models. Its utilities call
[Triangle](https://github.com/MODFLOW-ORG/triangle) to work with
two-dimensional triangular meshes:

- **Refine** an existing mesh, using a maximum area for each triangle
- **Improve** mesh quality by moving vertices and triangulating again
- **Convert** a triangular mesh to a Voronoi mesh clipped to the domain, for
  MODFLOW 6 DISV grids
- **Generate** a mesh from geometry in memory: polygons, holes, regions,
  points, lines the mesh follows, and rings of finer triangles around wells
- **Put lines and polygons on Voronoi cell faces**, such as a fault for HFB
  or a lake's shore, from vertex pairs mirrored across them
- **Find the cell pairs a barrier separates**, for HFB, in Voronoi, triangle,
  and hybrid grids

Every coordinate given to modflow-grid-utils, of features and of the points and
lines mapped to cells, must be in one projected coordinate system in feet or
meters, the length units of the MODFLOW model. Areas, spacings, and the
distances and widths of cell connections are in those units, and coordinates
in degrees, such as WGS 84 latitude and longitude, give a mesh that means
nothing.

A feature outside the model domain is left out with a warning rather than an
error, since a regional GIS layer of wells or rivers often covers more than
the model: `generate` warns of each line, hole polygon, ring, and point outside
the polygons or inside a hole, and the mapping functions of a line or
point that meets no cell. A face line or polygon outside the mesh is still an
error.

## Design

The utilities are a C++20 library with a C API, so they can be called in
memory from C, C++, Python (`ctypes`), and Fortran (`iso_c_binding`). A
command-line program reads Triangle's file formats (`.node`, `.poly`, `.ele`,
`.neigh`) and shapefiles and calls the same API. The library reads shapefiles
itself, with shapelib (`src/shapelib/`), so a model area drawn in a GIS needs
no other library or Python.

## C API

`mgu.h` declares the API and documents each function. A function
that can fail returns a status code, and `mgu_last_error()` gives
the reason, which includes Triangle's own when it cannot mesh the input;
`mgu_warning_count()` and `mgu_warning()` give the
warnings of the last call, such as a feature outside the domain. Meshing and
Triangle's files use a decimal point whatever C locale the program has set.
A mesh is an opaque handle with create and free functions, and getters for its arrays.
Geometry is a handle that polygons, hole polygons, holes, regions, points,
lines, and rings are added to, each with its own spacing and marker where it
has segments; `mgu_mesh_generate()` meshes it with a maximum area, a
minimum angle, a distance within which points are merged and a point near a
segment splits it (by default, 1e-12 of the largest coordinate, so only
coordinates that differ in their last digits match), and conforming Delaunay
triangles if a Voronoi grid will follow. The mesh covers the polygons, less
everything inside a hole polygon, including polygons, lines, and rings there.
Overlapping hole polygons remove their union within the domain; `generate`
warns of a hole polygon that crosses the model boundary, whose marker then
marks that part of it, and of hole polygons that cross or lie inside one
another within the domain. A
region's attribute and limit spread only up to segments, so a line across a
polygon, or a ring, needs a region on each side; a ring centered on the
boundary still gets its own. Where segments repeat, the
first one's marker is kept, and segments with marker 0 on the mesh's boundary
get marker 1, as Triangle gives them.
`mgu_geometry_add_face_line()` and `_add_face_polygon()` add a
line or polygon that the faces of the mesh's Voronoi grid follow, such as a
fault for HFB or a lake's shore, from fixed vertex pairs mirrored across it
about a spacing apart; it is not a segment, and the free vertices near it are
removed and the rest meshed again without refinement. Meshing fails, saying
where, if it leaves the faces, as where it comes within about two spacings of
another, a segment, or a point, or the given line has a corner under 35
degrees. Points are
dropped where a segment is too short for the corners at its ends, and where
that leaves a corner under 35 degrees, with a warning of how far the faces then
are from the given line. An open line may end on the model boundary, an outer
edge of the polygons, as a fault often does: its last piece meets the edge at a right angle,
turning there with a warning if it meets it at a slant, two vertices on the
edge mirrored across it replace the polygon's points near the end, and the
faces run to the boundary, where `barrier_pairs` pairs the two boundary cells.
Open face lines that share an end meet there, as where three zones meet: the
junction is a corner of the cells around it, and each line's first piece
points to its first point two spacings away, with nearer points dropped. The
lines must have the same spacing and meet at least 50 degrees apart, and a
line's turn to the boundary must be at least two spacings from a junction and
not change the line's direction there; a line that ends on the middle of
another is not treated as a junction.
`mgu_mesh_refine()` refines a mesh by its area limits, a maximum
area, and a minimum and maximum angle, keeping the segments and triangle
attributes set by `mgu_mesh_set_segments()` and
`_set_triangle_attributes()`; the area limits of `_set_area_limits()` are used
but not kept. Its triangles must not overlap, and each segment must be an edge.
Triangle can reach a maximum angle of about 95 to 100 degrees, not 90, so a set
number of splits stops it, and `mgu_mesh_count_angles_over()` tells
what is left. Refining gives boundary segments with marker 0 the marker 1, as
generating does. Refining keeps triangle attributes exact only where segments
bound them, since Triangle averages them across the edges it flips.
`mgu_mesh_field_area_limits()`, `field_area_limits()` and
`refine_by_field()` in Python, and `refine -F` with `-c` limit each triangle
so a field given at each vertex, such as heads from a model run, changes by
at most a given amount across it: the area of an equilateral triangle across
which it changes by that amount, no smaller than a smallest area; a flat
triangle keeps its own limit, and each call is one pass.
`mgu_mesh_improve()` moves the vertices that are not fixed and flips
edges, toward a maximum angle such as 90 degrees, without making the smallest
angle smaller unless a smaller minimum angle is given; a mesh's fixed vertices,
which `generate` sets to its point features and ring centers, do not move.
Voronoi smoothing (Lloyd's algorithm) moves each free vertex a fraction of the
way to its Voronoi cell's centroid in each sweep, 0.2 by default or 1 for the
full step; no move widens the angle the vertex subtends over a nearby boundary
edge or segment past 90 degrees. It stops when the mean centroid offset of the
vertices that move, the distance from a vertex to its cell's centroid over the
square root of the cell's area, is at most the tolerance. Its sweeps run on
every core, or the number set by `mgu_set_threads()`
(`set_threads()` in Python, `-j` on the command line), and the mesh does not
depend on the number.
Smoothing is for Voronoi grids; it moves a triangle's centroid off the normal
of the edges it shares, so a triangle or hybrid grid is built from a mesh
improved toward 90 degrees and not smoothed.
`mgu_mesh_centroid_offsets()` reports the offsets of all vertices
inside the mesh.
`mgu_mesh_join()`, `join()` in Python, joins meshes of separate
basins into one, a vertex of one within the merge distance of a vertex of
another becoming one vertex. Each seam needs the same vertices on both sides,
as when the basins are meshed from the same densified boundary without
adding points on it, and the joined mesh must be Delaunay, so the meshes are
conforming Delaunay; the join reports a seam vertex on one side only, two
vertices of one mesh that would merge, meshes that overlap along an edge, and
an edge that is not Delaunay. The meshes must have the same number of
triangle attributes, and a boundary vertex within the merge distance of
another boundary edge, as across a channel narrower than the distance, is
reported as a seam. A merged vertex keeps the first nonzero marker,
so a seam's vertices keep their boundary markers, and the seam's segments
stay in the joined mesh.
`mgu_basin_geometries()`, `basin_geometries()` in Python, takes
basins that share their common edges point for point, the divides along those
edges, and the spacing of the divides' pieces, and gives each basin's
geometry. `mgu_basin_geometries_shared()`, or `None` for the
divides in Python, takes the divides to be the runs of edges two basins
share, from each junction or the outer boundary to the next. Each divide is
placed as vertex pairs, as for a face line, and the cells along it, whose
faces are the divide, are built in the lowest-numbered basin beside it: that
basin's boundary runs along the pairs on the other basin's side, and the
pairs on its own side are points inside it.
`mgu_geometry_add_geometry()` adds a basin's geometry to another
geometry, and in Python each basin's features are added to its geometry
directly. Each basin meshed without boundary points and conforming Delaunay,
then joined, has the ends of the divides' pieces, the divides' ends, and the
junctions as cell corners of the joined Voronoi grid, with no points
exchanged between basins, and no cell straddles a divide. The outer boundary
has points only at the smallest divide spacing, so the basins are meshed with
a maximum area and minimum angle that triangles of that spacing can meet;
with a smaller maximum area, the mesh is made, but the triangles along the
boundary stay larger than it and those beside them have smaller angles than
the minimum. Without boundary points (`MGU_NO_BOUNDARY_POINTS` in
the flags of `mgu_mesh_generate()`, beside
`MGU_CONFORMING_DELAUNAY`; `boundary_points=False` in Python's
`generate`), Triangle adds no point on the boundary, which must then be split
as finely as the triangles need. `mgu_mesh_generate()`'s
`conforming_delaunay` argument now takes only 0 to 3, the two flags, so
another nonzero value, which used to mean conforming Delaunay, is an error;
`mgu_mesh_refine()`'s takes only 0 or
`MGU_CONFORMING_DELAUNAY`, so a refined mesh cannot be asked to
leave out boundary points.
Divides must be at least two spacings
apart, so a basin between two divides is at least two spacings wide.
`mgu_mesh_voronoi()` builds the Voronoi grid of a conforming
Delaunay mesh: a cell around each vertex, centered on it, so the line between
two cells' centers is perpendicular to their shared face; a cell on the
boundary is centered on its edge, and is not convex where the boundary turns
inward; a cell on a segment inside the mesh, such as a lake's shore, spans both
sides and takes the attributes of the side with most of its area.
`mgu_mesh_move_to_boundary()` (`move_to_boundary()` in Python,
`-B` for `disv` and `disu`) moves each free vertex opposite a boundary edge at
over 90 degrees, a hole's included, onto the edge at the foot of its
perpendicular and rebuilds the triangles around it, flipping edges to stay
Delaunay, until no such edge is left: the vertex's Voronoi cell is then
centered on the boundary, where a boundary condition is placed, and every
face stays perpendicular to the line between its cells' centers. The
vertices keep their numbers; a vertex on a segment, fixed, or on the boundary
does not move, and a mesh that needs one moved is an error.
`mgu_mesh_triangle_grid()` makes the triangles the cells, centered
on their centroids or circumcenters. `mgu_mesh_hybrid_grid()`
keeps Voronoi cells only for the vertices given, such as those
`mgu_mesh_feature_vertices()` finds on and near the segments
with given markers, and makes the triangles the cells elsewhere; a triangle
between them gives up the corner nearest each Voronoi cell's vertex, up to
the midpoints of its edges or to its circumcenter, and the rest is one cell,
whose connections need ghost nodes. The Voronoi cells grow past obtuse
triangles, and `mgu_grid_around_vertex()` tells which cells are
around a vertex. Each grid lists each vertex once and each cell's corners
clockwise, as MODFLOW 6 DISV does.
`mgu_grid_line_cells()` gives the cells along a line, such as a
river, in order, with the length of line in each, for stream reaches; a part
along a face is in the cell on the line's left, or on its right where none is
on the left. `mgu_grid_segment_cells()` gives the cells on a mesh's
segments with a marker, such as a boundary, each once, with the length of
segment in each, for boundary conductances, in the order and direction the
segments were digitized, which the mesh's given segments record
(`mgu_mesh_given_segments()`; a mesh read from files has none,
and its vertex numbers decide); a segment between two cells, as inside a
triangle grid, is in only one of them.
`mgu_grid_line_cells_sides()` and
`mgu_grid_segment_cells_sides()` put such a part in both cells
instead, and `mgu_cell_lengths_shared()` tells which parts are
shared, so a river, drain, or general-head boundary along a face can be given
to both cells and its conductance split between them.
`mgu_grid_point_cells()` gives the cell containing each point, such
as a well, or for a point on a face or corner the cell there with the closest
center. `mgu_grid_connections()` gives, for each face
two cells share at two common corners, the distance from each center to the face along its normal,
the face's width, and the direction of its normal, for MODFLOW DISU (CL12,
HWVA, and ANGLDEGX); a center on a face or beyond it, as an obtuse triangle's
circumcenter, is an error. `mgu_grid_quality()`, `grid_quality()` in
Python, and the `quality` command report the smallest angle and area of each
cell and, for each connection, the ratio of its cells' areas, the angle between
the line joining their centers and the face's normal, and where that line
crosses the face, from its midpoint over the distance between the centers,
with the number of faces that line misses; the angle is 0 for a
Voronoi grid's faces, and where it is not, flow needs ghost nodes or XT3D.
`mgu_grid_layers()` gives a grid layers,
from the top of each cell, the bottom of each cell in each layer, and IDOMAIN,
and returns the DISV IDOMAIN, with an active cell thinner than a minimum
thickness made a pass-through cell, and the DISU nodes and connections, which
connect through pass-through cells as MODFLOW 6 does in DISV, and which
are an error, on the first DISU call, for a grid whose cells cannot be
connected; `mgu_layers_with_elevations()` gives the same layers
with new elevations, from the IDOMAIN and minimum thickness they were given,
so thin cells pass through, cells no longer thin are restored, and the DISU
data follow the elevations, which editing TOP and BOT in DISU input does not
do; `mgu_grid_vertex_values()` interpolates values at the mesh's
vertices, such as elevations, to the cell centers. In Python,
`layer_grid()` returns them with the arguments of FloPy's DISV and DISU
packages, and the layers' `with_elevations()` gives them with new
elevations.
Each layer can have its own grid, triangles over triangles, Voronoi over
Voronoi, or quadtrees over quadtrees (`disu --quadtree-layers`, below): `mgu_grid_split_layers()`, `split_layers()` in Python,
and `disu -s` split the grid's triangles into four at their edges' midpoints
a number of times for each cell, so smaller cells nest inside larger ones,
and `mgu_voronoi_layers()`, `voronoi_layers()`, and `disu -L`
layer the Voronoi grids of each layer's own mesh (`disu -L` does not read
`<base>`, which only names the output). A node connects to the
cells above and below through the area their polygons share, the ghost
nodes include one for each vertical connection whose centers are apart, and
the layers are for DISU only; an active cell thinner than a minimum
thickness passes flow through, and a cell connects through pass-through
cells to the active cells beyond, through the area they all share; the
pass-through cells are left out of the DISU nodes, since neither MODFLOW 6
nor MODFLOW-USG takes them in DISU.
`mgu_shapefile_read()` reads a shapefile's features,
one for each part of each point, line, polygon, or multipatch ring, with a
polygon's holes as hole polygons and every polygon counterclockwise, skipping
null shapes; each feature's marker, spacing, region attribute, and area limit
is a number or comes from a field of the `.dbf` file, which may hold integers,
decimals, or text; a value that is not wholly a number, such as `12.5xyz`
or `1,5`, is an error, and multipatch rings that follow no first ring are
polygons. `mgu_geometry_add_features()` adds them to
geometry, with points as vertices, regions, or holes, and
`mgu_features()` gives their points for the mapping functions.
A shapefile whose `.prj` file gives a geographic coordinate system, in
degrees, is an error, and one in a projected unit other than feet or meters,
such as kilometers, warns; without a `.prj` file, its coordinates are taken as
given.
`mgu_layers_point_cells()` and
`mgu_layers_line_cells()` map points and lines given with
elevations, such as well screens, to the cells of the layers that hold them,
a line split at each bottom with lengths in three dimensions, and
`mgu_layers_cell_nodes()` gives each cell's DISU node;
`mgu_features_z()` gives the elevations of a shapefile's features.
In Python, the layers' `cells_at_points()` and `cells_along_line()` give the
layer, cell, and DISU node of each, and their `cellids()` give them as FloPy's
DISV or DISU cellids, zero based or one based; a feature's `z` holds its
elevations.
`mgu_layers_ghost_node_count()` and
`mgu_layers_ghost_nodes()` give the ghost nodes of the GNC
package for a grid whose centers are not on lines normal to their faces, as
in a triangle grid on centroids: one for each such horizontal connection
between active cells, in one of its cells, on the line through the other
center normal to the face, with two contributing cells and their weights,
so the flow of a linear head is exact. A Voronoi grid needs none. In
Python, the layers' `ghost_nodes()` gives them, and its `gncdata()` gives
the rows of FloPy's GNC package.
`mgu_layers_split()` splits layers into the submodels of a
MODFLOW 6 simulation, given the submodel of each cell, a cell being in its
submodel in every layer: each submodel's layers, from
`mgu_submodels_layers()`, have their own grid, connections, and
DISU data, and `mgu_submodels_exchange()` gives the GWF-GWF
exchange of each pair of submodels with active cells in the same layer that
share a face, with CL1, CL2, HWVA, and ANGLDEGX from the whole grid, so the
submodels give the whole model's heads. In Python, the layers' `split()`
gives each submodel's layers and cells, and each exchange's `exchangedata()`
gives the rows of FloPy's GWF-GWF package. The submodels keep the whole
grid's coordinates, so each takes the whole model's XORIGIN, YORIGIN, and
ANGROT, if any. The exchanges' ANGLDEGX is from the x axis of the grid's
coordinates; MODFLOW 6 measures it along the rows of DIS submodels, so for a
turned grid subtract ANGROT, which `mgu dis` does in the files it writes.
The split is for MODFLOW 6, whose multi-model simulations MODFLOW-USG does
not have. With XT3D, MODFLOW 6's interface model gives the
whole model's heads across an exchange only where cell thickness does not
vary along it (6.9.0.dev0). Each exchange connection has a ghost node where
its centers are not on the face's normal, from
`mgu_submodels_exchange_ghost_nodes()`: in the first submodel's
cell, interpolated from two of that submodel's cells, as MODFLOW 6's
exchange GNC requires, with an entry for every connection; in Python, each
exchange's `gncdata()` gives the rows of FloPy's GNC package for the
exchange, and each submodel's layers give its own ghost nodes. MODFLOW 6
takes ghost nodes on an exchange only in a serial run without XT3D, and in
6.9.0.dev0 gives the exact head of a linear flow with them EXPLICIT but not
implicit.
On the command line, `disv -P` and `disu -P` take a file of the submodel of
each cell, numbered from 1, and write each submodel's DISV or DISU file and
the GWF-GWF exchange files, with `-n` each submodel's GNC file and each
exchange's, EXPLICIT and named in the exchange file; `disu -P` is an error
with `-f usg`, `-s`, or `-L`. The submodel numbers in the file names are
padded to the digits of the submodel count, so ten submodels write
`out.01.disv` to `out.10.disv` and `out.01-02.gwfgwf`, and the names sort in
order.
`mgu_grid_cell_polygons()`, `cell_polygons()` in Python, gives
the polygon that holds the centroid of each cell's area, so the basins of
joined meshes, whose cells do not cross a divide, give each cell's
submodel. A cell goes to the first polygon that holds its centroid, and a
cell in none is an error. `-P` takes a shapefile of polygons the same way,
each record a submodel; a record with a hole, or one that holds no cell, is
an error.
`mgu_layers_balanced_submodels()`, the layers' `balanced_submodels()` in
Python, and `disv -M` and `disu -M` split the layers into a number of
submodels of about the same number of active cells, cutting few connections,
by METIS, each in one piece where the grid allows; a build gives the same
split on every run. METIS can leave a submodel empty when there are nearly
as many as cells, which is an error.
`mgu_layers_balanced_submodels_grouped()`, `balanced_submodels()` with
`together` and `weights`, and `--together` and `--split-weights` with `-M`
keep groups of cells in one submodel and steer the split. A group, such as
each of an HFB fault's barrier pairs, which a GWF-GWF exchange cannot carry,
or the cells of a lake, becomes one vertex of METIS's graph, so it is never
cut, and a group with more active cells than one submodel holds is an error.
A weight of at least 1 for each cell makes a connection cost the larger of
its cells' weights to cut, which keeps the boundaries out of an area, such
as one that converges slowly; it steers the split but does not forbid a cut,
and weights that sum past METIS's integers are an error. The layers'
`convergence_weights()` makes such weights from the IMS CSV_INNER_OUTPUT or
CSV_OUTER_OUTPUT file of a run of the whole model, from the cells most often
with the largest head change and those within `rings` connections of them.
METIS is optional: the Meson option `metis` builds it in, from `metis_dir`, and `pixi run
setup` enables it with the pixi environment's METIS from conda-forge, a
shared library found through an rpath to that environment, or on Windows
through PATH, as the pixi environment sets it. The wheels are built without
it until METIS is built from source with the library; `mgu_has_metis()`,
`has_metis()` in Python, says whether it is there, and the split is an error
without it. `mgu_grid_barrier_pairs()` gives the pairs of connected cells on
either side of a line, such as a fault, for the HFB package: those whose
centers are joined across it an odd number of times, so the faces between
them form one barrier along it, on a face line or zigzagging across
triangles. A line through a cell's center, as through a Voronoi grid's, is
an error. An open line's end on the grid's edge, at a corner two cells share
that the connection between their centers passes through, as in a Voronoi
grid, separates them, so a fault on the model boundary has a pair there.
`mgu_layers_barrier_pairs()` gives those of active cells, layer by layer; in
Python, the layers' `barrier_pairs()` gives them, and its `hfbdata()` gives
the rows of FloPy's HFB package. `mgu_grid_create()` makes a grid from a
caller's arrays, and `mgu_grid_set_sources()` gives its cells their mesh
vertices or triangles, so a grid passed back from Python to be split or
layered keeps them and its attributes. `mgu_grid_write_disv()`,
`write_disv()` in Python, writes a grid and its layers to a MODFLOW 6 DISV
file from the library, without building FloPy's arrays; each number has the
fewest digits that read back to its value. The API also returns the versions
of modflow-grid-utils and Triangle, the license, and Triangle's copyright
notice. Calls may run on several threads at once; each thread reads its own
error and warnings, and Triangle, which keeps global state, meshes for one
call at a time.

`mgu_grid_structured()`, `structured_grid()` in Python, gives the
rectangles of DIS column spacing (delr) and row spacing (delc), the lower left
corner at the origin, numbered row by row from the top, each centered on its
centroid, or each divided into 2 triangles by the diagonal from its upper
left corner or into 4 around its center (parts 1, 2, or 4), a cell's source
its rectangle; spacing that is not finite and positive is an error.
`mgu_grid_structured_domain()`, `structured_grid()` with `domain` and
`holes`, keeps the rectangles whose centers are inside a polygon of the
domain and in no hole, or with `clip`, those with over that fraction of
their area so, cut to it and centered on the centroid of the part kept; a
cut cell's neighbors take its new corners on their sides, and its
connections need ghost nodes or XT3D. Overlapping polygons, or holes, count
as their union. When cutting, a polygon that crosses a rectangle more than
once, leaving it in pieces, two polygons that cross one, or a hole inside
one are errors. `mgu_graded_spacing()`, `graded_spacing()` in Python, gives
DIS column or row spacing from a start to an end: whole cells of the
smallest width over each feature, a point centered in a cell (unless it
shares a span with another feature or an end) or the span of a line, growing
by at most the growth (over 1) away from them up to the largest, with a
warning for a growth over 1.5. Features, or a feature and an end, with too
little room between them for two grown cells share one span; where a gap is
still too short to grow across evenly, its cells are those that fit
stretched to it, or, where that would pass the largest, a few equal ones no
wider than the largest, so neighboring cells can differ by more than the
growth there, and where no whole number of cells between the smallest and
the largest fills a length, a cell falls just outside them.
`mgu_grids_merge()`, `merge_grids()`, joins several grids' cells
into one, keeping their centers: vertices within the tolerance of a vertex
already kept become it, a vertex on another cell's side becomes its
corner, so the cells share faces, and vertices no cell uses are left out, as
for a structured grid with a finer grid of triangles in a hole in it; a
cell's source is its index in the grids' cells in turn, the attributes are
kept where every grid has as many, and the rectangles and the finer cells
need ghost nodes or XT3D. A Voronoi grid's boundary cells are centered
on its boundary, so a Voronoi grid cannot fill such a hole as it is.
`mgu_grid_write_geojson()`, `write_geojson()` in Python, and
`disv`/`disu -J` write a grid's cells as GeoJSON polygons for a GIS, with
each cell's number, center, attributes, and named values (null where not
finite); `mgu_write_vtk()`, `write_vtk()`, and `-K` write the
active cells of layers, of one grid or their own, as prisms in a VTK
unstructured grid (.vtu) of polyhedra for ParaView, with finite values for
each node or each cell of each layer, since VTK's ASCII reader reads no nan.
`Grid.select()` in Python keeps some of a grid's cells, as for the hole, and
`mgu_grid_set_attributes()` sets a grid's cell attributes, which
merging keeps.

## User guide

The user guide in `doc/UserGuide/` describes the utilities for groundwater
modelers, with examples; `pixi run -e doc build-guide` builds it, and CI
uploads the PDF with each run of its workflow. The Python module in
`python/mgu/` calls the library from Python, with meshes as NumPy
arrays.

## Python package

The module in `python/mgu/` is packaged with the C API library
beside it (`pyproject.toml`, built with meson-python); Triangle is linked
into the library, and the package needs only NumPy. `read_features()`,
which reads features from shapefiles, GeoPackages, GeoJSON, GeoDataFrames,
and shapely geometries, also needs geopandas, an optional dependency
(`pip install modflow-grid-utils[gis]`); `read_shapefile()` reads shapefiles
the same way through the library, without geopandas. The library's warnings
are raised with `warnings.warn` as `MguWarning`, and the program
prints them to standard error. `pixi run wheel`
builds the wheel for
this platform and the pixi environment's Python in `dist/`, to install with
`pip install`. CI builds and tests a wheel for each of Linux
(manylinux, x86_64 and aarch64), macOS (arm64), and Windows (x86_64), built
for Python 3.11 and installable on CPython 3.11 and later, but not on
free-threaded builds; macOS on Intel is not supported. The wheels are
published to PyPI as `modflow-grid-utils` with each release.

## Command line

```shell
mgu generate [options] <base>  # mesh <base>.poly to <base>.1.*
mgu refine [options] <base>    # refine <base>.node and .ele
mgu improve [options] <base>   # move its vertices
mgu dis [options] <base>       # write <base>.dis of rows and columns
mgu disv [options] <base>      # write <base>.disv for MODFLOW 6
mgu disu [options] <base>      # write <base>.disu, MODFLOW 6 or USG
mgu quality [options] <base>   # report the quality of its grid
mgu cells [options] <base>     # cells of points, a line, a boundary
mgu layer-cells [options] <base>  # layers and cells of points and
                                             # lines with elevations
mgu check <base>   # check <base>.node, .ele, and .neigh
mgu --version      # the versions of modflow-grid-utils and Triangle,
                              # and the MODFLOW-ORG/triangle release
mgu --license      # the license, and Triangle's copyright
```

`generate` takes Triangle's maximum area (`-a`) and minimum angle (`-q`),
a spacing for points added along the segments (`-s`), a distance within
which points are merged (`-m`), conforming Delaunay triangles (`-D`), and
an output base name (`-o`); `mgu generate -h` describes them.
It also meshes the features of shapefiles (`-f`), with their points as
regions (`-r`) or holes (`-H`) if given so, and reads `<base>.poly` only if
it exists; `--marker`, `--feature-spacing`, `--attribute`, and
`--area-limit` set the next shapefile's values, each a number or a `.dbf`
field.

```shell
mgu generate -a 40000 -q 30 -D -o valley.1 \
    --marker marker --feature-spacing spacing -f boundary.shp \
    --attribute zone --area-limit area -r regions.shp -f wells.shp valley
```

```shell
mgu generate -a 0.5 -q 30 -s 1 domain   # writes domain.1.*
```

`generate`, `refine`, and `improve` write `x.1` for input `x`, and `x.2` for
`x.1`, as Triangle names its output, unless `-o` names it; `refine` and
`improve` also read `<base>.poly` and `<base>.area` if they exist. A vertex
that improving must not move, such as a well, has marker 1 in the `.node`
files they write, and a vertex with any nonzero marker in a `.node` file they
read is kept in place; no vertex attributes are written. The program exits
with 0 on success, 1 on an error, and 2 on a usage error.

`disv` writes the Voronoi grid of the mesh in `<base>.node` and `.ele`, which
must be conforming Delaunay (`-D`; with `-B`, a vertex opposite a boundary
edge at over 90 degrees is first moved onto it, reading `<base>.poly` so the
vertices of its segments stay, and a vertex with a nonzero marker in
`<base>.node` stays too), or its triangles (`-g centroid` or
`-g circumcenter`), or a hybrid grid (`-g hybrid`, with Voronoi cells for the
vertices of the segments of `<base>.poly` with each marker `-V`, and those
within `-d` of them; an error if no segment has a marker `-V`), with its
layers, as a MODFLOW 6 DISV file, `<base>.disv`, and each cell's mesh vertex
or triangle and attributes to `<base>.cells`.
The top (`-t`) and each layer's bottom (`-b`, once for each layer, from the
top down) are a number or a file of values, one for each cell or for each
mesh vertex, interpolated to the cell centers; `-i` gives each layer's
IDOMAIN, and `-m` a minimum thickness. `disu` writes the same layers as a
MODFLOW 6 DISU file, or a MODFLOW-USG DISU file (`-f usg`) that
MODFLOW-USG-Transport also reads, with one steady-state stress period and
each horizontal face's area (width times the mean thickness of its two
cells), and each node's layer and cell to `<base>.nodes`. With `-n`,
`disv` and `disu` write the grid's ghost nodes to `<base>.gnc`, as a
MODFLOW 6 GNC file, or for `disu -f usg` as MODFLOW-USG GNC data. The files
apply the correction implicitly, which in MODFLOW 6 needs BICGSTAB; adding
`EXPLICIT` to a MODFLOW 6 file's OPTIONS block, or setting `ISYMGNCn` to 1 in
a MODFLOW-USG file, applies it explicitly instead, usually with more outer
iterations.

```shell
mgu disu -t land.txt -b -5 -b clay.txt -b base.txt -m 1 valley.2
```

With `--delr` and `--delc`, `disv` and `disu` write a grid of rectangles in
place of a mesh's grid, and `<base>` only names the output: each is
`<n>x<w>`, n columns or rows of width w, or a file of the spacing, with the
lower left corner at `--x-origin` and `--y-origin`. `--domain`, a file of x
and y or a shapefile of one polygon, keeps only the rectangles whose centers
are inside it, so the grid has no inactive cells outside the model;
`--clip <f>` instead keeps those with over the fraction f of their area
inside, cut to the polygon, which need ghost nodes (`-n`). Each cell's row
and column go to `<output>.cells`, and a layer file has a value for each cell
or for each rectangle, row by row from the top. `-g`, `-V`, `-d`, `-B`, `-s`,
and `-L` are for a mesh's grid and are errors with them. `cells` (`-p` and
`-l`), `layer-cells`, and `quality` take the same options.

```shell
mgu disv --delr 200x50 --delc 120x50 --x-origin 500000 \
    --y-origin 4100000 --domain basin.shp --clip 0.1 -n -t land.txt -b -50 basin
```

`dis` writes the same rows and columns as a MODFLOW 6 DIS file, with
IDOMAIN 0 for the cells centered outside `--domain` or in a hole
(`--hole`, or a hole of a domain polygon); `--clip` is not for DIS, whose
cells are whole rectangles. With `--smallest` and `--largest` in place of
`--delr` and `--delc`, `dis`, `disv`, and `disu` grade the spacing from
features: the smallest width over each point of `--refine-points`,
centered in a cell, and across each segment of the lines and polygons of
`--refine-lines`, the columns it spans where it runs more north and south
and the rows where it runs more east and west, growing by at most
`--growth` (default 1.2) away from them, over `--x-length` and
`--y-length` from the origin or the box of `--domain`. With `-P` or `-M`,
each submodel is a DIS file over the rows and columns its cells span, with
IDOMAIN 0 for the cells of other submodels, and the exchanges' cellids are
layer, row, and column; the submodel numbers are padded as for `disv -P`.

```shell
mgu dis --smallest 10 --largest 200 --growth 1.2 \
    --refine-points wells.shp --refine-lines rivers.shp --domain basin.shp \
    --hole quarry.shp -t land.txt -b -50 -b -120 -M 4 basin
```

`--angle <a>` turns the rows and columns, or a quadtree's rectangles, a
degrees counterclockwise about the origin (`--x-origin`, `--y-origin`), as
MODFLOW 6's ANGROT does, to align them with the predominant direction
of flow; the features, `--domain`, and `--hole` stay in map coordinates.
`dis` writes XORIGIN, YORIGIN, and ANGROT, each submodel's origin its own
lower left corner; `disv` and `disu` write the turned vertices, with no
ANGROT. With no origin given, a grid graded from `--domain` turns about
(0, 0). `structured_grid()`, `quadtree_grid()`, and
`quadtree_layer_grids()` take `angle` in Python, and `mgu_grid_rotate()`
turns a grid's vertices and centers.

```shell
mgu dis --delr 60x50 --delc 40x50 --x-origin 500000 --y-origin 4100000 \
    --angle 30 --domain basin.shp -t land.txt -b -50 basin
```

With `--quadtree-points`, `--quadtree-lines`, or `--quadtree-polygons`, `disv`
and `disu` split each rectangle into four, level by level, where a point is, a
line runs (through it, along a side, or through a corner, not only touching it
at the line's end), or a polygon shares area, to the `--quadtree-level` given
before the file, and keep cells that share a face at most one level apart,
splitting the coarser, deepest first, as GRIDGEN does (differences below);
cells are numbered by rectangle, row by row, then NW, NE, SW, and SE within
it, and each cell's level follows its row and column in `<output>.cells`. The
cells of different levels need ghost nodes (`-n`). `--domain`, `--hole`, and
`--clip` leave out or cut the cells as for rows and columns, before the cells
are balanced, so cells outside the model are not split; a cell in the model
split into parts all centered outside it keeps those the domain's sides run
through. The holes of a polygon that refines the grid are not left unsplit;
the default level is 1. `mgu_grid_quadtree()`, `quadtree_grid()` in Python,
builds the same grid, each cell's attribute its level. With `--quadtree-layers
<first>-<last>` before quadtree files, `disu` refines only those layers, each
layer its own quadtree, as GRIDGEN does: a cell is kept a level from the cells
above and below as well as beside it, and connects to the cells above and
below that share area with it, through that area, with vertical ghost nodes
(`-n`). A range lasts until the next (`all` for every layer); the cells
`--domain` or `--hole` crosses are split alike in every layer, so the layers
cover the same area; and each layer's cells go to `<output>.<layer>.cells`.
`mgu_grid_quadtree_layers()`, `quadtree_layer_grids()` in Python, builds the
layers' grids, and `mgu_stacked_layers()`, `stacked_layers()`, their DISU
layers, as for Voronoi layers.

```shell
mgu disv --delr 100x50 --delc 80x50 --quadtree-level 4 \
    --quadtree-points wells.shp --quadtree-level 2 --quadtree-lines rivers.shp \
    --domain basin.shp -n -t land.txt -b -50 basin
```

Compared with GRIDGEN 1.1.00 (MODFLOW-ORG/gridgen; its report,
[Open-File Report 2014-1109](https://doi.org/10.3133/ofr20141109),
describes version 1.0), the quadtree has the same cells in the same order
for points, polygons, and lines on one layer; `test/python/test_gridgen.py`
checks this, and the differences below, against cells GRIDGEN wrote. As in
GRIDGEN's code, neighbors are balanced a level apart across faces and
between layers, not diagonally. The grids differ in three ways:

- a line that ends exactly on a cell's side or corner: GRIDGEN sometimes
  also refines a cell the line only touches at that end, depending on
  rounding; modflow-grid-utils does not. (The report says a cell that
  "touches" a line is refined, and GRIDGEN 1.0.02 refines every such cell;
  1.1.00's code leaves out those touched only at the line's end.)
- a domain: GRIDGEN keeps the cells the domain reaches, those it only
  touches along a side too, and splits cells inside it toward a feature
  just outside it. modflow-grid-utils keeps the cells centered inside, or
  cuts them to it with `--clip`, and a feature outside splits nothing.
- smoothing: cells are always kept within one level of their neighbors,
  where GRIDGEN's SMOOTHING options can allow larger differences or turn
  smoothing off.

Otherwise: a line or polygon refines a cell when it runs or shares area
beyond 1e-9 of the cell, where GRIDGEN's line test uses a fixed 1e-10
(`SMALLNUMBER` in its source), and coordinates within rounding of a cell's
side are put on it; both turn the rows and columns, here with MODFLOW 6's
ANGROT (`--angle`); features come from shapefiles, GeoDataFrames, or lists
of points, not GRIDGEN's definition files; and GRIDGEN's intersection
outputs are replaced by `cells` and `layer-cells`.

`pixi run get-mf6` downloads MODFLOW 6 into the pixi environment,
`pixi run get-mf6-nightly` its latest nightly build, which CI runs the
MODFLOW tests with, and `pixi run get-mfusg` MODFLOW-USG and
MODFLOW-USG-Transport.

`cells` prints the cells of the same grid that points contain (`-p`, a file
of x and y or a shapefile), or that a line (`-l`, a file of x and y, or each
line of a shapefile in turn) or the segments of `<base>.poly` with a marker
(`-m`) pass through, with where each part starts and its length; cells are
numbered from 1, as in the DISV file. With `-s`, a part along a face is in
both cells, and a fourth column marks the shared parts.

`layer-cells` prints the layer, cell, and DISU node of points (`-p`) and
lines (`-l`) given with elevations, each a file of x, y, and z or a
shapefile with z, in the layers `disv` and `disu` build from the same
options; a line, such as a well screen, is split at each bottom, with the
start and length of each part in three dimensions. A cell that is not active
has node 0, and a point outside the grid or the layers prints 0 0 0.

## Performance

`pixi run benchmark` times each step of the library, the Python module, and
the command line, and records its peak memory, on models of about 10,000,
100,000, and 1,000,000 cells (`--quick` for smaller ones);
`--output` keeps the results and `--compare` prints a later run beside them.
`scripts/benchmark_results.json` holds the results on an Apple M4 Max with
16 cores and 128 GB, with which these commands, at about 1,000,000 cells,
take, with memory in GB of 2^30 bytes:

| Command | Grid | Time | Peak memory |
| --- | --- | --- | --- |
| `generate` | 2.6 million triangles | 2.6 s | 0.7 GB |
| `disv` | Voronoi grid of 1.3 million cells | 3.3 s | 0.8 GB |
| `disu -n` | 2.6 million triangles in 2 layers, with ghost nodes | 34 s | 4.3 GB |
| `dis` | 1,000 rows and 1,000 columns | 1.0 s | 0.6 GB |

Time grows about in proportion to the cells (refining a mesh as their 1.1
power), except for improving a mesh, whose sweeps each take time in
proportion to the mesh but which takes more sweeps to settle on a larger
one, up to its limit (`improve -n`, 100 by default). The Python module adds little time to the library's, except in
building the lists FloPy takes (`disu_arguments`, about 1 microsecond a
node) and in `write_vtk`.

## License

The code in this repository is released under CC0 1.0 (see [LICENSE](LICENSE)).
Triangle, which is built and linked into the utilities, is copyright Jonathan
Richard Shewchuk and is distributed under its own terms (see the
[Triangle license](https://github.com/MODFLOW-ORG/triangle/blob/main/LICENSE)):
it may be redistributed only free of charge, with its copyright notices, and
distribution as part of a commercial system requires an arrangement with the
author. These terms apply to any program or library built from this
repository; `LICENSE-Triangle` is a copy of them, installed with the Python
package. shapelib, also linked into the library, is copyright Frank
Warmerdam and Even Rouault and is used under the MIT license, in
`LICENSE-shapelib`, which the Python package installs and
`mgu --license` prints.
