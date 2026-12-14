// The modflow-grid-utils command line: reads Triangle's files, calls the C API,
// and writes the results.

#include <algorithm>
#include <array>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

#include "error.hpp"
#include "modflow_files.hpp"
#include "triangle_files.hpp"
#include "mgu.h"

namespace
{

constexpr int EXIT_OK = 0;
constexpr int EXIT_ERROR = 1;
constexpr int EXIT_USAGE = 2;

constexpr const char * PROGRAM = "mgu";

constexpr const char * USAGE = R"(usage: mgu <command> [options]
       mgu -h | --help | --version | --license

Commands:
  check     check a mesh in Triangle's .node, .ele, and .neigh files
  generate  mesh the geometry in a .poly file
  refine    refine a mesh in Triangle's files by area and angle
  improve   improve a mesh in Triangle's files by moving vertices
  dis       write a layered MODFLOW 6 DIS grid of rows and columns
  disv      write a layered MODFLOW 6 DISV grid of a mesh in Triangle's files
  disu      write a layered MODFLOW 6 or MODFLOW-USG DISU grid of a mesh
  quality   report the quality of a grid of a mesh in Triangle's files
  cells     find the cells a line or marked segments pass through
  layer-cells  find the layer, cell, and DISU node of points and lines
               with elevations

Options:
  -h, --help    show this help
  --version     show the versions of modflow-grid-utils, Triangle, and the
                MODFLOW-ORG/triangle release
  --license     show the license and Triangle's copyright and terms

Run 'mgu <command> -h' for the options of a command. mgu exits 0 on
success, 1 on an error, and 2 on a usage error.
)";

constexpr const char * CHECK_USAGE = R"(usage: mgu check [-h] <base>

Check the mesh in <base>.node and <base>.ele, and its neighbors in
<base>.neigh if that file exists: the triangles are counterclockwise with a
positive area, and each neighbor is the triangle across its edge.

Options:
  -h, --help    show this help
)";

constexpr const char * GENERATE_USAGE = R"(usage: mgu generate [options] <base>

Mesh the geometry in <base>.poly (with its vertices in <base>.node if the
.poly file has none): its segments, which the mesh follows, its vertices,
holes, and regions; and the features of shapefiles. Write the mesh to
<output>.node, .ele, .neigh, and .poly, without vertex attributes; the
vertices of the .poly file and the shapefiles' points, such as wells, have
marker 1, so improving keeps them in place, and the vertices Triangle adds
have 0. With a shapefile, <base>.poly is read only if it exists.

A shapefile's polygons are boundaries or internal boundaries the mesh
follows, its polygons' holes are not meshed, and its lines, such as rivers,
are followed; its points are vertices (-f), regions (-r), or points inside
holes (-H). --marker, --feature-spacing, --attribute, and --area-limit set
the values of the next shapefile, each a number, or else the name of a
field of its .dbf file: the marker of the segments, the spacing of the
points added along them, and a region's attribute and area limit (0, none).
Coordinates must be in one projected coordinate system in feet or meters;
a shapefile whose .prj file gives a geographic one is an error, and one in
another projected unit a warning. A line, hole polygon, ring, or point
outside the domain is left out with a warning.

Options:
  -h, --help                show this help
  -o, --output <output>     the output base name (default <base>.1, or
                            x.2 for x.1), which must not be <base>
  -a, --maximum-area <a>    the largest triangle area (default 0, none)
  -q, --minimum-angle <q>   the smallest angle in degrees, at most 34
                            (default 0, none)
  -s, --spacing <s>         add points along the segments so none is
                            farther than s from the next (default 0, none)
  -m, --merge-distance <d>  merge points closer than d, and split a segment
                            a point is that close to (default 0: 1e-12 of
                            the largest coordinate)
  -D, --conforming-delaunay make every triangle Delaunay, as a Voronoi grid
                            needs
  -f, --features <shp>      add a shapefile's features, its points as
                            vertices
  -r, --regions <shp>       add a shapefile's points as regions
  -H, --holes <shp>         add a shapefile's points as holes
  --marker <m>              the marker of the next shapefile (default 0)
  --feature-spacing <s>     its spacing (default 0, none)
  --attribute <a>           its regions' attribute (default 0)
  --area-limit <l>          its regions' area limit (default 0, none)
)";

constexpr const char * REFINE_USAGE = R"(usage: mgu refine [options] <base>

Refine the mesh in <base>.node and <base>.ele, keeping its boundary, the
segments in <base>.poly if it exists (each an edge of the mesh), and its
triangle attributes where segments bound them; triangles are split to meet
their limits in <base>.area if it exists, which, like the attributes, are
averaged across edges Triangle flips where no segment bounds them. Write the
mesh to <output>.node, .ele, .neigh, and .poly, without vertex attributes,
holes, or regions; a vertex with a nonzero marker in <base>.node, such as a
well, has marker 1, so improving keeps it in place.

Options:
  -h, --help                show this help
  -o, --output <output>     the output base name (default <base>.1, or
                            x.2 for x.1), which must not be <base>
  -a, --maximum-area <a>    the largest triangle area (default 0, none)
  -q, --minimum-angle <q>   the smallest angle in degrees, at most 34
                            (default 0, none)
  -A, --maximum-angle <A>   the largest angle in degrees, over 60 and under
                            180 (default 0, none); Triangle can reach about
                            95 to 100, not 90
  -n, --angle-splits <n>    the most times triangles are flagged for
                            splitting for the maximum angle (default 100000)
  -D, --conforming-delaunay make every triangle Delaunay
  -F, --field <file>        a file of a value for each vertex, such as heads
                            from a model run, numbers separated by white
                            space with # comments; with -c, each triangle is
                            limited to the area of an equilateral triangle
                            across which the field, linear in the triangle,
                            changes by -c, or its own limit if smaller
  -c, --change <c>          the most the field may change across a triangle
  -m, --minimum-area <m>    the smallest area -F sets (default 0, none)
)";

constexpr const char * IMPROVE_USAGE = R"(usage: mgu improve [options] <base>

Improve the mesh in <base>.node and <base>.ele by moving its vertices and
flipping edges, keeping in place the vertices on the segments of <base>.poly
if it exists, on the boundary, where triangles of different attributes or
area limits meet, and with a nonzero marker in <base>.node, such as wells;
no triangle grows beyond its limit in <base>.area if it exists. Write the
mesh to <output>.node, .ele, .neigh, and .poly.

Options:
  -h, --help                show this help
  -o, --output <output>     the output base name (default <base>.1, or
                            x.2 for x.1), which must not be <base>
  -A, --maximum-angle <A>   the largest angle in degrees to aim for, over 60
                            and under 180, such as 90 (default 0: improve
                            the smallest angle only)
  -q, --minimum-angle <q>   the smallest angle in degrees a move may leave,
                            up to 60 (default 0: the mesh's own, so it
                            does not decrease); lower trades smaller angles
                            for fewer over the maximum angle
  -s, --smoothing <s>       laplacian (default), centroidal, or voronoi:
                            toward each Voronoi cell's centroid (Lloyd's
                            algorithm)
  -F, --fix-neighbors       also keep in place the neighbors of vertices
                            with a nonzero marker, such as wells
  -n, --iterations <n>      the most sweeps over the vertices (default 100)
  -t, --tolerance <t>       stop when no vertex moves farther than t times
                            the mean edge length, or, for voronoi, when the
                            mean centroid offset of the vertices that move
                            is at most t (default 1e-4)
  -d, --damping <d>         the fraction of the way to its centroid a vertex
                            moves in a voronoi sweep, over 0 and up to 1
                            (default 0.2; 1 is Lloyd's full step)
  -j, --threads <j>         the threads to use (default 0: every core);
                            the mesh does not depend on it

The voronoi smoothing reports the mean and largest centroid offset, the
distance from a vertex to its Voronoi cell's centroid divided by the square
root of the cell's area, before and after, of all vertices inside the mesh,
fixed or not; the tolerance applies to those that move.
)";

constexpr const char * DIS_USAGE = R"(usage: mgu dis [options] <base>

Write a grid of rows and columns, with its layers, to <output>.dis for
MODFLOW 6; <base> only names the output. The column and row spacing is
--delr and --delc, each <n>x<w> or a file, or are graded from features:
--smallest over each point of --refine-points, on a cell's center unless
it shares a span with a feature or an end, and across each line or polygon
of --refine-lines, each a file of x and y or a shapefile, given as often
as needed, growing by at most --growth (over 1, default 1.2; a warning
above 1.5) away from them up to --largest, where the room between features
allows; features with too little room between them for two grown cells
share one span of the smallest width. Graded spacing cover --x-length and
--y-length from the origin, or the box of --domain, whose lower left
corner is the origin unless --x-origin and --y-origin are given. With
--angle, the rows and columns turn that many degrees counterclockwise
about the origin, or (0, 0) for graded spacing with no origin given,
written as ANGROT; the features, --domain, and --hole stay in map
coordinates. With --domain, a file of x and y or a shapefile of polygons,
whose holes, and those of --hole, are not in the model, a cell whose
center is not in the model has IDOMAIN 0 in every layer. The layers'
options are those of disv; a file of values has one for each cell, row by
row from the top.

With -P or -M, the layers are split into submodels as disv splits them,
each written to <output>.<m>.dis over the rows and columns its cells span,
with IDOMAIN 0 for the cells of other submodels, and the exchanges' cellids
are each cell's layer, row, and column in its submodel. Rows and columns
need no ghost nodes. The submodel numbers are padded as disv pads them.

Options:
  -h, --help              show this help
  -o, --output <output>   the output base name (default <base>)
  --delr <w>, --delc <w>  the column and row spacing, <n>x<w> or a file
  --smallest <w>, --largest <w>, --growth <g>
                          spacing graded from the features instead
  --refine-points <file>, --refine-lines <file>
                          the features: points on cell centers, and lines
                          or polygons whose extent is at the smallest width
  --x-length <l>, --y-length <l>
                          the extent of graded spacing from the origin
  --x-origin <x>, --y-origin <y>
                          the lower left corner (default 0, or the box of
                          --domain for graded spacing)
  --angle <a>             turn the rows and columns a degrees
                          counterclockwise about the origin (ANGROT)
  --domain <file>         cells centered outside it have IDOMAIN 0
  --hole <file>           cells centered in it have IDOMAIN 0
  -J, --geojson           write the grid's cells to <output>.geojson, for a
                          GIS
  -K, --vtk               write the active cells as prisms, with their layer
                          and cell, to <output>.vtu, for viewing in 3D
  -P, --partition <file>  split the layers into submodels, given the
                          submodel of each cell or a shapefile of polygons
  -M, --metis <n>         split the layers into n balanced submodels
  --together <file>       with -M, cells kept in one submodel: a fault's
                          pairs or a lake's polygons
  --split-weights <file>  with -M, each cell's weight against a cut
  -t, --top <top>         the top of the first layer (default 1)
  -b, --bottom <bottom>   the bottom of a layer (default one layer, 0)
  -i, --idomain <i>       the idomain of a layer (default 1)
  -m, --minimum-thickness <t>
                          the thinnest active cell (default 0, none)
)";

constexpr const char * DISV_USAGE = R"(usage: mgu disv [options] <base>

Build a grid from the mesh in <base>.node and <base>.ele and write it, with
its layers, to <output>.disv for MODFLOW 6. The Voronoi grid has a cell
around each vertex, centered on it, so the line between two cells' centers
is perpendicular to their shared face; its mesh must be conforming Delaunay
(generate or refine with -D). A cell on the boundary is centered on its
edge, and is not convex where the boundary turns inward. A cell on a segment
inside the mesh, such as a lake's shore, spans both sides and takes the
attributes of the side with most of its area. A triangle grid has the
triangles as its cells. A hybrid grid has the Voronoi cells of the vertices
of the segments in <base>.poly with a marker given by -V (an error if none
has one), and of those within -d of them, the triangles centered on their
centroids as cells elsewhere, and between them a cell of each triangle with
some of those vertices, the part their cells leave; the Voronoi cells grow
past obtuse triangles, and the connections of the cells between need ghost
nodes (-n). Each cell's vertex or triangle, numbered as in <base>.node or
<base>.ele, and its attributes are written to <output>.cells, with, for a
hybrid grid, 1 before a vertex and 0 before a triangle.

The top and each bottom is a number, or a file of numbers separated by white
space, with # comments: one for each cell, or one for each vertex of the
mesh, interpolated at the cells' centers; a file with one value for each
cell is read as such, and a Voronoi grid's cells are its vertices. Give -b
once for each layer, from the top down; -i, if given, once for each layer as
well, a whole number or a file of one for each cell: > 0 active, 0 not in the
model, and < 0 a vertical pass-through cell. With -m above 0, an active cell
thinner than the minimum thickness becomes a pass-through cell, and a bottom
above its top moves up to it; otherwise an active cell not thicker than 0
is an error.

With -n, the ghost nodes of the GNC package are written to <output>.gnc,
one for each horizontal connection between active cells whose centers are
not on a line normal to their face, as in a triangle grid on centroids; a
Voronoi grid needs none, and no file is written. Each ghost node's head is
interpolated from its cell's and two cells sharing a corner with it. The
GNC package is implicit, which needs BICGSTAB in MODFLOW 6's IMS.

With --delr and --delc, the grid is of rectangles of DIS column and row
spacing, numbered row by row from the top, in place of a mesh's grid, and
<base> only names the output: each is <n>x<w> for n of width w, or a file
of the spacing, with the lower left corner at --x-origin and --y-origin
(default 0), or are graded from features with --smallest and --largest, as
for dis, and turned with --angle as for dis; the vertices written are
turned, so the file has no ANGROT. With --domain, a file of x and y or a
shapefile of polygons, only the rectangles whose centers are inside a
polygon and in none of its holes, or of the polygons of --hole, are cells,
so no inactive cells are needed outside the model; with --clip, those with
over that fraction of their area in the model are cells, cut to it and
centered on the centroid of the part in it, an error where the cut leaves
a rectangle in pieces or with a hole, or two polygons cross one. Cut cells
need ghost nodes (-n). With --quadtree-points, --quadtree-lines, or
--quadtree-polygons, files of x and y or shapefiles, each rectangle is
split into four, level by level, where a point is, a line runs, or a
polygon shares area, to the --quadtree-level given before the file
(default 1; a polygon's holes are split too), and cells sharing a face are
kept at most one level apart; the cells of different levels need ghost
nodes (-n). --quadtree-layers <first>-<last> or <layer> limits the files
after it to those layers, numbered from 1, until another (all for every
layer), for disu: each layer is then its own quadtree, its cells kept a
level from those above and below as well, the cells a --domain or --hole
crosses split alike in every layer, and connected to the cells above and
below that share area with them; each layer's cells go to
<output>.<layer>.cells. Each cell's row and column, and a quadtree cell's
level, go to <output>.cells, and a top, bottom, or idomain file may have
one value for each rectangle, row by row, in place of one for each cell.

With -P, the layers are split into the submodels of a MODFLOW 6
simulation: a file gives the submodel of each cell, numbered from 1, or a
shapefile of polygons, such as the basins of joined meshes, puts each cell
in the submodel of the record, numbered from 1 among those with polygons,
whose polygon holds the centroid of its area; a record with a hole or
holding no cell is an error. A cell is in its submodel in every layer.
Each submodel's grid and layers go
to <output>.<m>.disv, with its cells numbered from 1 within it, and each
cell's cell in the whole grid to <output>.<m>.cells. The GWF-GWF exchange
between submodels m and n, m < n, whose active cells share a face in a
layer goes to <output>.<m>-<n>.gwfgwf, with ANGLDEGX. With -n, each
submodel's ghost nodes go to <output>.<m>.gnc, and an exchange's, a row for
each connection, applied explicitly, to <output>.<m>-<n>.gnc, named in the
exchange file. MODFLOW 6 takes ghost nodes on an exchange only without XT3D
and in a serial run. The submodel numbers in the file names are padded to
the digits of the submodel count, from out.01 to out.10 for ten submodels.
<output>.cells, -J, and -K are of the whole grid.

With -M in place of -P, METIS splits the layers into that many submodels
of about the same number of active cells, cutting few connections, each in
one piece where the grid allows; a build gives the same split on every
run. -M needs modflow-grid-utils built with METIS, and is not given with -P.
With -M, each --together file keeps cells in one submodel: each pair of
cells a line separates, as across an HFB fault, which a GWF-GWF exchange
cannot carry, and the cells centered in each polygon, less its holes, as
of a lake, from a shapefile, or a file of x and y, a polygon if it ends on
its first point.
--split-weights gives each cell a whole number of at least 1, and a
connection costs more to cut the larger its cells' weights, which keeps
the submodel boundaries out of an area, such as one that converges slowly.

Options:
  -h, --help              show this help
  -o, --output <output>   the output base name (default <base>)
  -g, --grid <g>          voronoi (default), centroid or circumcenter for
                          the triangles centered on either, or hybrid
  -B, --boundary-nodes    for a Voronoi grid, first move each free vertex
                          opposite a boundary edge at over 90 degrees onto
                          the edge, so its cell is centered on the boundary;
                          an error if such a vertex is on a segment of
                          <base>.poly or has a nonzero marker
  -V, --voronoi-marker <m>
                          for a hybrid grid, the marker of segments in
                          <base>.poly whose vertices get Voronoi cells
  -d, --voronoi-distance <d>
                          for a hybrid grid, the distance from those
                          segments within which vertices get them too
  --delr <w>, --delc <w>  a grid of rectangles of this column and row
                          spacing, <n>x<w> or a file, in place of a mesh's
  --smallest, --largest, --growth, --refine-points, --refine-lines,
  --x-length, --y-length  spacing graded from features, as for dis
  --x-origin <x>, --y-origin <y>
                          the lower left corner of the rectangles (default 0)
  --angle <a>             turn the rectangles a degrees counterclockwise
                          about the origin
  --domain <file>         keep the rectangles centered in its polygons, a
                          file of x and y or a shapefile
  --hole <file>           leave out those centered in its polygons
  --clip <f>              keep those with over the fraction f of their area
                          in the model, cut to it
  --quadtree-level <n>    the level of the quadtree files after it
  --quadtree-layers <l>   the layers of the quadtree files after it, for disu
  --quadtree-points <file>, --quadtree-lines <file>,
  --quadtree-polygons <file>
                          split the rectangles where these features are
  -n, --ghost-nodes       write the ghost nodes to <output>.gnc
  -J, --geojson           write the grid's cells to <output>.geojson, for a
                          GIS
  -K, --vtk               write the active cells as prisms, with their layer
                          and cell, to <output>.vtu, for viewing in 3D
  -P, --partition <file>  split the layers into submodels, given the
                          submodel of each cell or a shapefile of polygons
  -M, --metis <n>         split the layers into n balanced submodels
  --together <file>       with -M, cells kept in one submodel: a fault's
                          pairs or a lake's polygons
  --split-weights <file>  with -M, each cell's weight against a cut
  -t, --top <top>         the top of the first layer (default 1)
  -b, --bottom <bottom>   the bottom of a layer (default one layer, 0)
  -i, --idomain <i>       the idomain of a layer (default 1)
  -m, --minimum-thickness <t>
                          the thinnest active cell (default 0, none)
)";

constexpr const char * DISU_USAGE = R"(usage: mgu disu [options] <base>

Build a grid from the mesh in <base>.node and <base>.ele, or a grid of
rectangles (--delr and --delc, not with -s or -L), as disv does, and write
its layers to <output>.disu: a node for each active cell, numbered layer by
layer, connected to the active cells beside it in its layer and
to the active cells above and below it, through any pass-through cells
between, as MODFLOW 6 connects DISV cells. Each node's layer and cell,
numbered as in the DISV file, are written to <output>.nodes, and each
cell's vertex or triangle and its attributes to <output>.cells. The layers'
options are those of disv.

With -s, once for each layer, each layer has its own grid: the grid's
triangles split a number of times, a whole number for every cell or a file
of one for each cell, into four at their edges' midpoints each time, so
every part lies inside one cell of a layer split fewer times. A node then
connects to the cells above and below that overlap it, with the smaller
cell's area as HWVA. A bottom or idomain file has one value for each cell of
its layer's grid, or a bottom one for each vertex of the mesh; a cell's top
is the mean of the bottoms above it, by area, and a node connects through
pass-through cells, as -m and -i make them, to the active cells beyond,
through the area they all share. Each node's layer, its cell in the layer,
and the grid's cell that holds it are written to <output>.nodes, and no
.cells file. With -L, once for each layer and -g voronoi, each layer's
grid is the Voronoi grid of its
own mesh, such as the mesh refined near a well, Voronoi over Voronoi: a node
connects to the cells above and below whose polygons share area with it,
through that area, and a bottom file of one value for each vertex is of
that layer's mesh; <base> only names the output and is not read. With -n, the
ghost nodes include one for each vertical connection between cells whose
centers are apart, in the larger cell above or below the smaller one's
center, or the other way where the larger cannot interpolate it.

The MODFLOW 6 file has each node's cell in its VERTICES and CELL2D blocks.
The MODFLOW-USG file, which MODFLOW-USG-Transport also reads, has one
steady-state stress period, with a length of 1, and leaves the time and
length units undefined. The angles of the horizontal connections, which
anisotropy and dispersion need, go in MODFLOW-USG's flow and transport
packages, in radians, rather than in DISU; ANGLDEGX of the MODFLOW 6 file
gives them in degrees. With -n, the ghost nodes are written to
<output>.gnc, as disv writes them, with nodes for cellids, in the format of
the DISU file.

With -P or -M, the layers are split into submodels as disv splits them, each
written to <output>.<m>.disu, with its nodes in <output>.<m>.nodes, and
the exchanges' cellids are nodes, the numbers padded as disv pads them. -P
and -M are for MODFLOW 6, not -f usg, and not with -s, -L, or
--quadtree-layers.

With --quadtree-layers before quadtree files, as for disv, each layer is
its own quadtree, refined near the features of its layers only, its cells
a level from those above and below as well as beside them, and connected to
the cells above and below that share area with them, through that area, as
with -s; each layer's cells, rows, columns, and levels go to
<output>.<layer>.cells.

Options:
  -h, --help              show this help
  -o, --output <output>   the output base name (default <base>)
  -g, --grid <g>          voronoi (default), centroid, circumcenter, or
                          hybrid, with -V and -d, as for disv; -B for
                          voronoi
  --delr, --delc, --smallest, --largest, --growth, --refine-points,
  --refine-lines, --x-length, --y-length, --x-origin, --y-origin, --angle,
  --domain, --hole, --clip, --quadtree-level, --quadtree-layers,
  --quadtree-points, --quadtree-lines, --quadtree-polygons
                          a grid of rectangles or a quadtree, as for disv
  -f, --format <f>        mf6 (default) for MODFLOW 6, or usg for
                          MODFLOW-USG and MODFLOW-USG-Transport
  --connectivity <c>      layered (default) or full: connect each node to
                          every cell across a face whose elevations
                          overlap its own (IHC 2), for XT3D in a
                          vertically offset grid; not with -n, -s, -L,
                          or --quadtree-layers
  -n, --ghost-nodes       write the ghost nodes to <output>.gnc
  -J, --geojson           write the grid's cells to <output>.geojson, for a
                          GIS, or each layer's to <output>.<layer>.geojson
                          with -s, -L, or --quadtree-layers
  -K, --vtk               write the active cells as prisms, with their layer
                          and cell, to <output>.vtu, for viewing in 3D
  -s, --split <s>         the times a layer's triangles are split (with -g
                          centroid; give it for every layer or none)
  -L, --layer-mesh <base> the mesh in <base>.node and .ele whose Voronoi grid
                          is a layer's grid (with -g voronoi; give it for
                          every layer or none)
  -P, --partition <file>  split the layers into submodels, given the
                          submodel of each cell, as for disv
  -M, --metis <n>         split the layers into n balanced submodels, as for
                          disv
  --together <file>, --split-weights <file>
                          with -M, as for disv
  -t, --top <top>         the top of the first layer (default 1)
  -b, --bottom <bottom>   the bottom of a layer (default one layer, 0)
  -i, --idomain <i>       the idomain of a layer (default 1)
  -m, --minimum-thickness <t>
                          the thinnest active cell (default 0, none)
)";

constexpr const char * QUALITY_USAGE = R"(usage: mgu quality [options] <base>

Build a grid from the mesh in <base>.node and <base>.ele, as disv does, and
report its quality: the smallest angle in a cell, the largest ratio of the
areas of two connected cells, and how far the line joining two connected
cells' centers is from perpendicular to their face, as an angle, and from
bisecting it, as a fraction of the distance between the centers, and the
number of faces that line misses, crossing beyond an end. The angle is 0 for a
Voronoi grid's connections, and where it is not, the flow between the cells
needs ghost nodes or XT3D to be accurate. With -o, each cell's
smallest angle, area, and the largest of each of the others over its
connections, or nan for a cell with none, are written to <output>.quality.

Options:
  -h, --help              show this help
  -o, --output <output>   write each cell's quality to <output>.quality
  --delr, --delc, --smallest, --largest, --growth, --refine-points,
  --refine-lines, --x-length, --y-length, --x-origin, --y-origin, --angle,
  --domain, --hole, --clip, --quadtree-level, --quadtree-layers,
  --quadtree-points, --quadtree-lines, --quadtree-polygons
                          a grid of rectangles or a quadtree, as for disv
  -g, --grid <g>          voronoi (default), centroid or circumcenter for
                          the triangles centered on either, or hybrid
  -B, --boundary-nodes    for a Voronoi grid, first move each free vertex
                          opposite a boundary edge at over 90 degrees onto
                          the edge, so its cell is centered on the boundary;
                          an error if such a vertex is on a segment of
                          <base>.poly or has a nonzero marker
  -V, --voronoi-marker <m>
                          for a hybrid grid, the marker of segments in
                          <base>.poly whose vertices get Voronoi cells
  -d, --voronoi-distance <d>
                          for a hybrid grid, the distance from those
                          segments within which vertices get them too
)";

constexpr const char * CELLS_USAGE = R"(usage: mgu cells [options] <base>

Find the cells of the grid of the mesh in <base>.node and <base>.ele that
points contain, or that a line or the segments of <base>.poly with a marker
pass through. For points, such as wells, print each point's number and its
cell, numbered from 1 as in the DISV file, or 0 outside the grid; a point on a
face or corner is in the cell there with the closest center, the
lowest-numbered on a tie. For a line or segments, print each cell, where its
part starts along the line or segments, and its length. A .shp file of lines
prints the cells of each line in turn, and a .shp file of points those of its
points. Along a line, such as a river, the cells are in order, and a cell the
line enters twice is printed twice; a part along a face is in the cell on the
line's left, or on its right where none is on the left. On segments, such as a
boundary, each cell is printed once, with its length of segment summed, in the
order the segments were digitized; a segment between two cells is in only one
of them. With -s, a part of a line or segments along a face is in both cells,
and each cell is printed with a fourth column, 1 for a part along a face it
shares and 0 otherwise; on segments, a cell is then printed once for each.

Options:
  -h, --help              show this help
  -s, --both-sides        a line or segments along a face in both cells
  --delr, --delc, --smallest, --largest, --growth, --refine-points,
  --refine-lines, --x-length, --y-length, --x-origin, --y-origin, --angle,
  --domain, --hole, --clip, --quadtree-level, --quadtree-layers,
  --quadtree-points, --quadtree-lines, --quadtree-polygons
                          a grid of rectangles or a quadtree, as for disv
  -g, --grid <g>          voronoi (default), centroid, circumcenter, or
                          hybrid, with -V and -d, as for disv; -B for
                          voronoi
  -l, --line <file>       a line: x and y of a point on each line of the
                          file, with # comments, or a shapefile's lines
  -p, --points <file>     points: x and y of a point on each line of the
                          file, with # comments, or a shapefile's points
  -m, --marker <m>        the segments of <base>.poly with marker m
)";

constexpr const char * LAYER_CELLS_USAGE = R"(usage: mgu layer-cells [options] <base>

Find the cells in the layers of the grid of the mesh in <base>.node and
<base>.ele that points with elevations contain, such as the ends of well
screens, or that a line with elevations passes through, such as a screen or
a horizontal well. The grid and layers are those disv and disu build from the
same options. Each cell is printed as its layer, its cell, numbered as in the
DISV file, and its DISU node, numbered as in the DISU file, or 0 for a cell
that is not active; a point outside the grid, above the top, or below the last
bottom prints 0 0 0. A point on a face or corner is in the cell there with the
closest center, the lowest-numbered on a tie, and one on a bottom in the layer
above it; a layer without thickness holds it only where no layer with thickness
does.

For points, print each point's number and its cell. For a line, print each
cell, where its part starts along the line, and its length, both in three
dimensions, in order; the line crosses into the next layer at a bottom, and
parts outside the grid or the layers are left out. A .shp file of lines with
z prints the cells of each line in turn, and one of points with z those of
its points.

Options:
  -h, --help              show this help
  --delr, --delc, --smallest, --largest, --growth, --refine-points,
  --refine-lines, --x-length, --y-length, --x-origin, --y-origin, --angle,
  --domain, --hole, --clip, --quadtree-level, --quadtree-layers,
  --quadtree-points, --quadtree-lines, --quadtree-polygons
                          a grid of rectangles or a quadtree, as for disv
  -g, --grid <g>          voronoi (default), centroid, circumcenter, or
                          hybrid, with -V and -d, as for disv; -B for
                          voronoi
  -l, --line <file>       a line: x, y, and z of a point on each line of the
                          file, with # comments, or a shapefile's lines
  -p, --points <file>     points: x, y, and z of a point on each line of the
                          file, with # comments, or a shapefile's points
  -t, --top <top>         the top of the first layer (default 1)
  -b, --bottom <bottom>   the bottom of a layer (default one layer, 0)
  -i, --idomain <i>       the idomain of a layer (default 1)
  -m, --minimum-thickness <t>
                          the thinnest active cell (default 0, none)
)";

// A command line that cannot be run as given.
class UsageError : public std::runtime_error
{
public:
    explicit UsageError(const std::string & message) : std::runtime_error(message) {}
};

// Print the C API's warnings, and throw Error with its reason if a call did
// not succeed.
void check_status(int status)
{
    for (int index = 0; index < mgu_warning_count(); index++)
        std::cerr << PROGRAM << ": warning: " << mgu_warning(index) << "\n";
    if (status != MGU_OK) throw mgu::Error(mgu_last_error());
}

struct MeshFree
{
    void operator()(MguMesh * mesh) const { mgu_mesh_free(mesh); }
};

using MeshHandle = std::unique_ptr<MguMesh, MeshFree>;

int check_command(const std::vector<std::string> & arguments)
{
    std::vector<std::string> bases;
    for (const std::string & argument : arguments)
    {
        if (argument == "-h" || argument == "--help")
        {
            std::cout << CHECK_USAGE;
            return EXIT_OK;
        }
        if (argument.size() > 1 && argument[0] == '-')
            throw UsageError(mgu::message("check: unknown option ", argument));
        bases.push_back(argument);
    }
    if (bases.size() != 1) throw UsageError("check: give one <base>");
    const std::string & base = bases[0];

    const std::string node_name = base + ".node";
    std::ifstream node_file(node_name);
    if (!node_file) throw mgu::Error(mgu::message("cannot open ", node_name));
    const mgu::VertexFile vertices = mgu::read_node(node_file, node_name);

    const std::string ele_name = base + ".ele";
    std::ifstream ele_file(ele_name);
    if (!ele_file) throw mgu::Error(mgu::message("cannot open ", ele_name));
    const mgu::TriangleFile triangles = mgu::read_ele(ele_file, ele_name, vertices);

    std::vector<double> vertex_xy;
    for (const mgu::Point & vertex : vertices.vertices)
    {
        vertex_xy.push_back(vertex.x);
        vertex_xy.push_back(vertex.y);
    }
    std::vector<int> corners;
    for (const auto & triangle : triangles.triangles)
    {
        corners.insert(corners.end(), triangle.begin(), triangle.end());
    }
    // the file readers limit the counts to what an int holds
    const int vertex_count = static_cast<int>(vertices.vertices.size());
    const int triangle_count = static_cast<int>(triangles.triangles.size());
    if (triangle_count == 0) throw mgu::Error(mgu::message(ele_name, " has no triangles"));
    MguMesh * created = nullptr;
    check_status(
        mgu_mesh_create(vertex_count, vertex_xy.data(), triangle_count, corners.data(), &created));
    MeshHandle mesh(created);

    const std::string neigh_name = base + ".neigh";
    std::error_code exists_error;
    const bool has_neighbors = std::filesystem::exists(neigh_name, exists_error);
    if (exists_error) throw mgu::Error(mgu::message("cannot tell whether ", neigh_name, " exists"));
    if (has_neighbors)
    {
        std::ifstream neigh_file(neigh_name);
        if (!std::filesystem::is_regular_file(neigh_name, exists_error) || !neigh_file)
            throw mgu::Error(mgu::message("cannot open ", neigh_name));
        std::vector<int> neighbors;
        for (const auto & triangle : mgu::read_neigh(neigh_file, neigh_name, vertices.first_number,
                                                     triangles.triangles.size()))
        {
            neighbors.insert(neighbors.end(), triangle.begin(), triangle.end());
        }
        check_status(mgu_mesh_set_neighbors(mesh.get(), triangle_count, neighbors.data()));
    }

    std::cout << base << ": " << vertex_count << " vertices and " << triangle_count << " triangles"
              << (has_neighbors ? ", with neighbors" : "") << "; the mesh is valid\n";
    return EXIT_OK;
}

// The text as a number, if it is a finite one; otherwise it is a name.
bool parse_number(const std::string & text, double & value)
{
    char * end = nullptr;
    value = std::strtod(text.c_str(), &end);
    return !text.empty() && end == text.c_str() + text.size() && std::isfinite(value);
}

// A command's arguments: options as -x value, --name value, or --name=value,
// flags, and the other arguments.
class Options
{
public:
    Options(std::string command, const std::vector<std::string> & arguments)
        : m_command(std::move(command)), m_arguments(arguments)
    {
    }

    // Move to the next argument; false after the last.
    bool next()
    {
        if (++m_index >= m_arguments.size()) return false;
        m_option = m_arguments[m_index];
        m_has_value = false;
        const std::size_t equals = m_option.find('=');
        if (m_option.starts_with("--") && equals != std::string::npos)
        {
            m_value = m_option.substr(equals + 1);
            m_option.erase(equals);
            m_has_value = true;
        }
        return true;
    }

    bool is(const char * short_name, const char * long_name) const
    {
        return m_option == short_name || m_option == long_name;
    }

    // Whether the argument is this flag, which takes no value.
    bool is_flag(const char * short_name, const char * long_name) const
    {
        if (!is(short_name, long_name)) return false;
        if (m_has_value)
            throw UsageError(mgu::message(m_command, ": ", m_option, " takes no value"));
        return true;
    }

    bool is_option() const { return m_option.size() > 1 && m_option[0] == '-'; }

    const std::string & argument() const { return m_option; }

    // The option's value, after = or in the next argument.
    std::string value()
    {
        if (m_has_value) return m_value;
        if (m_index + 1 >= m_arguments.size())
            throw UsageError(mgu::message(m_command, ": ", m_option, " needs a value"));
        return m_arguments[++m_index];
    }

    double number()
    {
        const std::string text = value();
        double result = 0.0;
        if (!parse_number(text, result))
            throw UsageError(
                mgu::message(m_command, ": ", m_option, " needs a number, not \"", text, "\""));
        return result;
    }

    int integer()
    {
        const double result = number();
        if (result != std::floor(result) || result < 0.0 || result > INT_MAX)
            throw UsageError(
                mgu::message(m_command, ": ", m_option, " needs a whole number, not ", result));
        return static_cast<int>(result);
    }

    // A segment marker, which may be negative.
    int marker()
    {
        const double result = number();
        if (result != std::floor(result) || std::abs(result) > INT_MAX)
            throw UsageError(
                mgu::message(m_command, ": ", m_option, " needs a whole number, not ", result));
        return static_cast<int>(result);
    }

    [[noreturn]] void unknown() const
    {
        throw UsageError(mgu::message(m_command, ": unknown option ", m_option));
    }

private:
    std::string m_command;
    const std::vector<std::string> & m_arguments;
    std::size_t m_index = static_cast<std::size_t>(-1);
    std::string m_option;
    std::string m_value;
    bool m_has_value = false;
};

// The output base name after base, as Triangle numbers them: x.1 after x,
// and x.2 after x.1.
std::string next_base(const std::string & base)
{
    const std::size_t dot = base.find_last_of('.');
    if (dot != std::string::npos && dot + 1 < base.size() &&
        base.find_first_not_of("0123456789", dot + 1) == std::string::npos &&
        base.size() - dot - 1 < 9)
        return base.substr(0, dot + 1) + std::to_string(std::stoi(base.substr(dot + 1)) + 1);
    return base + ".1";
}

// Throw UsageError if writing to output would replace base's files.
void check_output(const std::string & command, const std::string & output, const std::string & base)
{
    bool same = std::filesystem::absolute(output).lexically_normal() ==
                std::filesystem::absolute(base).lexically_normal();
    // the same file under another name, by case or a link
    for (const char * extension : {".node", ".ele", ".poly"})
    {
        std::error_code ignored;
        same = same || std::filesystem::equivalent(output + extension, base + extension, ignored);
    }
    if (same) throw UsageError(command + ": the output would replace the input; give another -o");
}

std::ifstream open_input(const std::string & name)
{
    std::ifstream file(name);
    if (!file) throw mgu::Error(mgu::message("cannot open ", name));
    return file;
}

std::ofstream open_output(const std::string & name)
{
    std::ofstream file(name);
    if (!file) throw mgu::Error(mgu::message("cannot create ", name));
    return file;
}

// Close the file, and throw Error if any of it could not be written.
void close_output(std::ofstream & file, const std::string & what)
{
    file.close();
    if (!file) throw mgu::Error(what + " could not be written");
}

struct GeometryFree
{
    void operator()(MguGeometry * geometry) const { mgu_geometry_free(geometry); }
};

// The mesh's vertex and triangle counts, through the C API.
std::pair<int, int> mesh_counts(const MguMesh * mesh)
{
    int vertex_count = 0;
    int triangle_count = 0;
    check_status(mgu_mesh_counts(mesh, &vertex_count, &triangle_count));
    return {vertex_count, triangle_count};
}

std::string mesh_summary(const MguMesh * mesh)
{
    const auto [vertex_count, triangle_count] = mesh_counts(mesh);
    return mgu::message(vertex_count, " vertices and ", triangle_count, " triangles");
}

// Write a mesh's .node, .ele, .neigh, and .poly files, with the input's
// holes and regions in the .poly file.
void write_mesh(const MguMesh * mesh, const std::string & base, int first_number,
                const mgu::PolyFile & input)
{
    const auto [vertex_count, triangle_count] = mesh_counts(mesh);
    std::vector<double> vertex_xy(2 * static_cast<std::size_t>(vertex_count));
    check_status(mgu_mesh_vertices(mesh, vertex_count, vertex_xy.data()));
    mgu::VertexFile vertices;
    vertices.first_number = first_number;
    for (std::size_t vertex = 0; vertex < static_cast<std::size_t>(vertex_count); vertex++)
    {
        vertices.vertices.push_back({vertex_xy[2 * vertex], vertex_xy[2 * vertex + 1]});
    }
    // a fixed vertex, such as a well, has marker 1, which reading the mesh
    // again takes as fixed
    int fixed_count = 0;
    check_status(mgu_mesh_fixed_vertex_count(mesh, &fixed_count));
    std::vector<int> fixed(static_cast<std::size_t>(fixed_count));
    check_status(mgu_mesh_fixed_vertices(mesh, fixed_count, fixed.data()));
    vertices.markers.assign(vertices.vertices.size(), 0);
    for (const int vertex : fixed) vertices.markers[vertex] = 1;

    std::vector<int> corners(3 * static_cast<std::size_t>(triangle_count));
    check_status(mgu_mesh_triangles(mesh, triangle_count, corners.data()));
    int attribute_count = 0;
    check_status(mgu_mesh_triangle_attribute_count(mesh, &attribute_count));
    mgu::TriangleFile triangles;
    triangles.attribute_count = attribute_count;
    triangles.attributes.resize(static_cast<std::size_t>(attribute_count) * triangle_count);
    check_status(mgu_mesh_triangle_attributes(mesh, static_cast<int>(triangles.attributes.size()),
                                              triangles.attributes.data()));
    std::vector<int> neighbor_list(3 * static_cast<std::size_t>(triangle_count));
    check_status(mgu_mesh_neighbors(mesh, triangle_count, neighbor_list.data()));
    std::vector<std::array<int, 3>> neighbors;
    for (std::size_t triangle = 0; triangle < static_cast<std::size_t>(triangle_count); triangle++)
    {
        triangles.triangles.push_back(
            {corners[3 * triangle], corners[3 * triangle + 1], corners[3 * triangle + 2]});
        neighbors.push_back({neighbor_list[3 * triangle], neighbor_list[3 * triangle + 1],
                             neighbor_list[3 * triangle + 2]});
    }

    int segment_count = 0;
    check_status(mgu_mesh_segment_count(mesh, &segment_count));
    std::vector<int> ends(2 * static_cast<std::size_t>(segment_count));
    mgu::PolyFile poly;
    poly.segment_markers.resize(static_cast<std::size_t>(segment_count));
    check_status(mgu_mesh_segments(mesh, segment_count, ends.data(), poly.segment_markers.data()));
    for (std::size_t segment = 0; segment < static_cast<std::size_t>(segment_count); segment++)
    {
        poly.segments.push_back({ends[2 * segment], ends[2 * segment + 1]});
    }
    poly.holes = input.holes;
    poly.regions = input.regions;

    std::ofstream node_file = open_output(base + ".node");
    mgu::write_node(node_file, vertices);
    std::ofstream ele_file = open_output(base + ".ele");
    mgu::write_ele(ele_file, triangles, first_number);
    std::ofstream neigh_file = open_output(base + ".neigh");
    mgu::write_neigh(neigh_file, neighbors, first_number);
    std::ofstream poly_file = open_output(base + ".poly");
    mgu::write_poly(poly_file, poly, first_number);
}

// The mesh in <base>.node and <base>.ele, with the segments of <base>.poly
// and the area limits of <base>.area if they exist and are asked for.
MeshHandle read_mesh(const std::string & base, mgu::VertexFile & vertices,
                     bool with_segments_and_limits = true)
{
    const std::string node_name = base + ".node";
    std::ifstream node_file = open_input(node_name);
    vertices = mgu::read_node(node_file, node_name);
    const std::string ele_name = base + ".ele";
    std::ifstream ele_file = open_input(ele_name);
    const mgu::TriangleFile triangles = mgu::read_ele(ele_file, ele_name, vertices);

    std::vector<double> vertex_xy;
    for (const mgu::Point & vertex : vertices.vertices)
    {
        vertex_xy.push_back(vertex.x);
        vertex_xy.push_back(vertex.y);
    }
    std::vector<int> corners;
    for (const auto & triangle : triangles.triangles)
        corners.insert(corners.end(), triangle.begin(), triangle.end());
    // the file readers limit the counts to what an int holds
    const int triangle_count = static_cast<int>(triangles.triangles.size());
    MguMesh * created = nullptr;
    check_status(mgu_mesh_create(static_cast<int>(vertices.vertices.size()), vertex_xy.data(),
                                 triangle_count, corners.data(), &created));
    MeshHandle mesh(created);
    check_status(mgu_mesh_set_triangle_attributes(
        mesh.get(), triangle_count, triangles.attribute_count, triangles.attributes.data()));
    // a vertex with a nonzero marker, such as a well, stays in place when
    // the mesh is improved
    std::vector<int> fixed;
    for (std::size_t vertex = 0; vertex < vertices.markers.size(); vertex++)
        if (vertices.markers[vertex] != 0) fixed.push_back(static_cast<int>(vertex));
    check_status(
        mgu_mesh_set_fixed_vertices(mesh.get(), static_cast<int>(fixed.size()), fixed.data()));

    if (!with_segments_and_limits) return mesh;
    std::error_code exists_error;
    const std::string poly_name = base + ".poly";
    if (std::filesystem::exists(poly_name, exists_error))
    {
        std::ifstream poly_file = open_input(poly_name);
        const mgu::PolyFile poly = mgu::read_poly(poly_file, poly_name, &vertices);
        if (!poly.vertices.vertices.empty())
            throw mgu::Error(mgu::message(
                poly_name, " has vertices; its segments must use those of ", node_name));
        std::vector<int> ends;
        for (const auto & segment : poly.segments)
            ends.insert(ends.end(), segment.begin(), segment.end());
        check_status(mgu_mesh_set_segments(
            mesh.get(), static_cast<int>(poly.segments.size()), ends.data(),
            poly.segment_markers.empty() ? nullptr : poly.segment_markers.data()));
    }
    const std::string area_name = base + ".area";
    if (std::filesystem::exists(area_name, exists_error))
    {
        std::ifstream area_file = open_input(area_name);
        const std::vector<double> limits =
            mgu::read_area(area_file, area_name, triangles.triangles.size());
        check_status(mgu_mesh_set_area_limits(mesh.get(), triangle_count, limits.data()));
    }
    return mesh;
}

std::vector<double> read_numbers(const std::string & name);

// Print the count of a mesh's triangles with an angle over a maximum, if one
// is given.
void print_angles_over(const MguMesh * mesh, double maximum_angle)
{
    if (maximum_angle > 0.0)
    {
        int over = 0;
        check_status(mgu_mesh_count_angles_over(mesh, maximum_angle, &over));
        std::cout << "; " << over << " with an angle over " << maximum_angle << " degrees";
    }
}

int refine_command(const std::vector<std::string> & arguments)
{
    std::string output_base;
    double maximum_area = 0.0;
    double minimum_angle = 0.0;
    double maximum_angle = 0.0;
    int angle_splits = 100000;
    bool conforming_delaunay = false;
    std::string field;
    double change = 0.0;
    bool change_given = false;
    double minimum_area = 0.0;
    std::vector<std::string> bases;
    Options options("refine", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << REFINE_USAGE;
            return EXIT_OK;
        }
        if (options.is("-o", "--output"))
            output_base = options.value();
        else if (options.is("-a", "--maximum-area"))
            maximum_area = options.number();
        else if (options.is("-q", "--minimum-angle"))
            minimum_angle = options.number();
        else if (options.is("-A", "--maximum-angle"))
            maximum_angle = options.number();
        else if (options.is("-n", "--angle-splits"))
            angle_splits = options.integer();
        else if (options.is_flag("-D", "--conforming-delaunay"))
            conforming_delaunay = true;
        else if (options.is("-F", "--field"))
            field = options.value();
        else if (options.is("-c", "--change"))
        {
            change = options.number();
            change_given = true;
        }
        else if (options.is("-m", "--minimum-area"))
            minimum_area = options.number();
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("refine: give one <base>");
    if (field.empty() == change_given) throw UsageError("refine: give -F and -c together");
    if (change_given && !(change > 0.0))
        throw UsageError(mgu::message("refine: the change (", change, ") must be over 0"));
    if (field.empty() && minimum_area != 0.0)
        throw UsageError("refine: -m is for refining by a field (-F)");
    const std::string & base = bases[0];
    if (output_base.empty()) output_base = next_base(base);
    check_output("refine", output_base, base);

    mgu::VertexFile vertices;
    const MeshHandle mesh = read_mesh(base, vertices);
    if (!field.empty())
    {
        const std::vector<double> values = read_numbers(field);
        const auto [vertex_count, triangle_count] = mesh_counts(mesh.get());
        if (values.size() != static_cast<std::size_t>(vertex_count))
            throw mgu::Error(mgu::message(field, " has ", values.size(),
                                          " values, but the mesh has ", vertex_count, " vertices"));
        std::vector<double> limits(static_cast<std::size_t>(triangle_count));
        check_status(mgu_mesh_field_area_limits(mesh.get(), vertex_count, values.data(), change,
                                                minimum_area, triangle_count, limits.data()));
        check_status(mgu_mesh_set_area_limits(mesh.get(), triangle_count, limits.data()));
    }
    MguMesh * refined = nullptr;
    check_status(mgu_mesh_refine(mesh.get(), maximum_area, minimum_angle, maximum_angle,
                                 angle_splits, conforming_delaunay ? 1 : 0, &refined));
    const MeshHandle result(refined);
    write_mesh(result.get(), output_base, vertices.first_number, {});
    std::cout << output_base << ": " << mesh_summary(result.get());
    print_angles_over(result.get(), maximum_angle);
    std::cout << "\n";
    return EXIT_OK;
}

int improve_command(const std::vector<std::string> & arguments)
{
    std::string output_base;
    double maximum_angle = 0.0;
    double minimum_angle = 0.0;
    int smoothing = MGU_LAPLACIAN;
    int iterations = 100;
    double tolerance = 1e-4;
    double damping = 0.2;
    bool fix_neighbors = false;
    std::vector<std::string> bases;
    Options options("improve", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << IMPROVE_USAGE;
            return EXIT_OK;
        }
        if (options.is("-o", "--output"))
            output_base = options.value();
        else if (options.is("-A", "--maximum-angle"))
            maximum_angle = options.number();
        else if (options.is("-q", "--minimum-angle"))
            minimum_angle = options.number();
        else if (options.is("-s", "--smoothing"))
        {
            const std::string name = options.value();
            if (name == "laplacian")
                smoothing = MGU_LAPLACIAN;
            else if (name == "centroidal")
                smoothing = MGU_CENTROIDAL;
            else if (name == "voronoi")
                smoothing = MGU_VORONOI;
            else
                throw UsageError(mgu::message(
                    "improve: the smoothing must be laplacian, centroidal, or voronoi, not ",
                    name));
        }
        else if (options.is_flag("-F", "--fix-neighbors"))
            fix_neighbors = true;
        else if (options.is("-n", "--iterations"))
            iterations = options.integer();
        else if (options.is("-t", "--tolerance"))
            tolerance = options.number();
        else if (options.is("-d", "--damping"))
            damping = options.number();
        else if (options.is("-j", "--threads"))
            check_status(mgu_set_threads(options.integer()));
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("improve: give one <base>");
    const std::string & base = bases[0];
    if (output_base.empty()) output_base = next_base(base);
    check_output("improve", output_base, base);

    mgu::VertexFile vertices;
    const MeshHandle mesh = read_mesh(base, vertices);
    MguMesh * improved = nullptr;
    double mean_before = 0.0, largest_before = 0.0;
    if (smoothing == MGU_VORONOI)
        check_status(mgu_mesh_centroid_offsets(mesh.get(), &mean_before, &largest_before));
    check_status(mgu_mesh_improve(mesh.get(), smoothing + (fix_neighbors ? MGU_FIX_NEIGHBORS : 0),
                                  maximum_angle, minimum_angle, iterations, tolerance, damping,
                                  &improved));
    const MeshHandle result(improved);
    write_mesh(result.get(), output_base, vertices.first_number, {});
    std::cout << output_base << ": " << mesh_summary(result.get());
    if (smoothing == MGU_VORONOI)
    {
        double mean = 0.0, largest = 0.0;
        check_status(mgu_mesh_centroid_offsets(result.get(), &mean, &largest));
        std::cout << "; centroid offsets, mean " << mean_before << " to " << mean << ", largest "
                  << largest_before << " to " << largest;
    }
    print_angles_over(result.get(), maximum_angle);
    std::cout << "\n";
    return EXIT_OK;
}

struct GridFree
{
    void operator()(MguGrid * grid) const { mgu_grid_free(grid); }
};

using GridHandle = std::unique_ptr<MguGrid, GridFree>;

// The grid the options choose, and the features of a hybrid grid.
struct GridOptions
{
    std::string name = "voronoi";
    std::vector<int> markers;
    double distance = 0.0;
    bool boundary_nodes = false;

    // Take the option if it is one of these; true if it was.
    bool take(Options & options)
    {
        if (options.is("-g", "--grid"))
            name = options.value();
        else if (options.is("-V", "--voronoi-marker"))
            markers.push_back(options.marker());
        else if (options.is("-d", "--voronoi-distance"))
            distance = options.number();
        else if (options.is("-B", "--boundary-nodes"))
            boundary_nodes = true;
        else
            return false;
        return true;
    }

    bool hybrid() const { return name == "hybrid"; }

    // Throw UsageError if the grid is not one the commands build, or a
    // hybrid grid's options do not fit it.
    void check(const std::string & command) const
    {
        if (name != "voronoi" && name != "centroid" && name != "circumcenter" && !hybrid())
            throw UsageError(mgu::message(
                command, ": the grid must be voronoi, centroid, circumcenter, or hybrid, not ",
                name));
        if (hybrid() && markers.empty())
            throw UsageError(command + ": give -V for each marker of a hybrid grid's features");
        if (!hybrid() && (!markers.empty() || distance != 0.0))
            throw UsageError(command + ": -V and -d are for a hybrid grid (-g hybrid)");
        if (boundary_nodes && name != "voronoi")
            throw UsageError(command + ": -B is for a Voronoi grid (-g voronoi)");
        if (distance < 0.0)
            throw UsageError(
                mgu::message(command, ": the distance (", distance, ") must not be negative"));
    }
};

// The mesh, or with move the mesh with its vertices opposite obtuse boundary
// edges moved onto them.
MeshHandle to_boundary(MeshHandle mesh, bool move)
{
    if (!move) return mesh;
    MguMesh * moved = nullptr;
    check_status(mgu_mesh_move_to_boundary(mesh.get(), &moved));
    return MeshHandle(moved);
}

// The grid the options choose: the Voronoi grid of a mesh, its triangles
// centered on their centroids or circumcenters, or the hybrid grid of the
// features' vertices, with its triangles centered on their centroids.
GridHandle build_grid(const MguMesh * mesh, const GridOptions & options)
{
    MguGrid * built = nullptr;
    if (options.name == "voronoi")
        check_status(mgu_mesh_voronoi_grid(mesh, &built));
    else if (options.hybrid())
    {
        int vertex_count = 0, triangle_count = 0;
        check_status(mgu_mesh_counts(mesh, &vertex_count, &triangle_count));
        std::vector<int> is_feature(static_cast<std::size_t>(vertex_count));
        check_status(mgu_mesh_feature_vertices(mesh, static_cast<int>(options.markers.size()),
                                               options.markers.data(), options.distance,
                                               vertex_count, is_feature.data()));
        std::vector<int> features;
        for (int vertex = 0; vertex < vertex_count; vertex++)
            if (is_feature[vertex]) features.push_back(vertex);
        if (features.empty())
        {
            std::ostringstream markers;
            for (std::size_t k = 0; k < options.markers.size(); k++)
                markers << (k == 0 ? "" : ", ") << options.markers[k];
            throw mgu::Error(mgu::message("no segment of the mesh has marker ", markers.str(),
                                          " for the hybrid grid"));
        }
        check_status(mgu_mesh_hybrid_grid(mesh, static_cast<int>(features.size()), features.data(),
                                          MGU_CENTROID, &built));
    }
    else
        check_status(mgu_mesh_triangle_grid(
            mesh, options.name == "centroid" ? MGU_CENTROID : MGU_CIRCUMCENTER, &built));
    return GridHandle(built);
}

struct LayersFree
{
    void operator()(MguLayers * layers) const { mgu_layers_free(layers); }
};

using LayersHandle = std::unique_ptr<MguLayers, LayersFree>;

// A grid's cells, the mesh vertex or triangle of each, and their
// attributes, through the C API.
struct GridData
{
    mgu::GridCells cells;
    std::vector<int> sources;
    // 1 for a cell around a vertex, 0 for one from a triangle
    std::vector<int> vertex_cells;
    int attribute_count = 0;
    std::vector<double> attributes;
    // for a grid of rectangles, the columns of the rectangles it is cut from
    int columns = 0;
};

GridData grid_data(const MguGrid * grid)
{
    int vertex_count = 0, cell_count = 0, corner_count = 0;
    check_status(mgu_grid_counts(grid, &vertex_count, &cell_count, &corner_count));
    std::vector<double> vertex_xy(2 * static_cast<std::size_t>(vertex_count));
    check_status(mgu_grid_vertices(grid, vertex_count, vertex_xy.data()));
    std::vector<int> offsets(static_cast<std::size_t>(cell_count) + 1);
    std::vector<int> corners(static_cast<std::size_t>(corner_count));
    check_status(mgu_grid_cells(grid, cell_count, offsets.data(), corner_count, corners.data()));
    std::vector<double> center_xy(2 * static_cast<std::size_t>(cell_count));
    check_status(mgu_grid_centers(grid, cell_count, center_xy.data()));
    GridData data;
    data.sources.resize(static_cast<std::size_t>(cell_count));
    check_status(mgu_grid_sources(grid, cell_count, data.sources.data()));
    data.vertex_cells.resize(static_cast<std::size_t>(cell_count));
    check_status(mgu_grid_vertex_cells(grid, cell_count, data.vertex_cells.data()));
    check_status(mgu_grid_attribute_count(grid, &data.attribute_count));
    data.attributes.resize(static_cast<std::size_t>(cell_count) * data.attribute_count);
    check_status(mgu_grid_attributes(grid, static_cast<int>(data.attributes.size()),
                                     data.attributes.data()));
    for (std::size_t vertex = 0; vertex < static_cast<std::size_t>(vertex_count); vertex++)
        data.cells.vertices.push_back({vertex_xy[2 * vertex], vertex_xy[2 * vertex + 1]});
    for (std::size_t cell = 0; cell < static_cast<std::size_t>(cell_count); cell++)
    {
        data.cells.cells.emplace_back(corners.begin() + offsets[cell],
                                      corners.begin() + offsets[cell + 1]);
        data.cells.centers.push_back({center_xy[2 * cell], center_xy[2 * cell + 1]});
    }
    return data;
}

// Write each cell's vertex or triangle, numbered as in Triangle's files,
// and its attributes to <output_base>.cells; a hybrid grid's cells say which
// they have, 1 for a vertex and 0 for a triangle.
void write_cells(const std::string & output_base, const std::string & grid_name,
                 const GridData & data, int first_number)
{
    std::ofstream file = open_output(output_base + ".cells");
    file.precision(std::numeric_limits<double>::max_digits10);
    const std::size_t cell_count = data.sources.size();
    if (grid_name == "rectangles")
    {
        // a quadtree's cells have their level
        const bool levels = data.attribute_count == 1;
        file << (levels ? "# cell, row, column, and level\n" : "# cell, row, and column\n")
             << cell_count << "\n";
        for (std::size_t cell = 0; cell < cell_count; cell++)
        {
            file << cell + 1 << " " << data.sources[cell] / data.columns + 1 << " "
                 << data.sources[cell] % data.columns + 1;
            if (levels) file << " " << data.attributes[cell];
            file << "\n";
        }
        close_output(file, "the cells file");
        return;
    }
    const bool hybrid = grid_name == "hybrid";
    file << "# cell, "
         << (hybrid ? "1 and its vertex or 0 and its triangle"
                    : (grid_name == "voronoi" ? "vertex" : "triangle"))
         << ", and attributes\n"
         << cell_count << " " << data.attribute_count << "\n";
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        file << cell + 1 << " ";
        if (hybrid) file << data.vertex_cells[cell] << " ";
        file << data.sources[cell] + first_number;
        for (int attribute = 0; attribute < data.attribute_count; attribute++)
            file << " " << data.attributes[cell * data.attribute_count + attribute];
        file << "\n";
    }
    close_output(file, "the cells file");
}

// The numbers of a file, separated by white space, with # comments.
std::vector<double> read_numbers(const std::string & name)
{
    std::ifstream file = open_input(name);
    std::vector<double> numbers;
    std::string text;
    int number = 0;
    while (std::getline(file, text))
    {
        number++;
        const std::size_t comment = text.find('#');
        if (comment != std::string::npos) text.erase(comment);
        std::istringstream words(text);
        std::string word;
        while (words >> word)
        {
            char * end = nullptr;
            const double value = std::strtod(word.c_str(), &end);
            if (end != word.c_str() + word.size() || !std::isfinite(value))
                throw mgu::Error(mgu::message(name, " line ", number, ": \"", word,
                                              "\" is not a finite number"));
            numbers.push_back(value);
        }
    }
    return numbers;
}

// The layers as the options give them: the top, and each layer's bottom and
// idomain, each a number or a file.
struct LayerOptions
{
    std::string top = "1";
    std::vector<std::string> bottoms;
    std::vector<std::string> idomain;
    double minimum_thickness = 0.0;

    // Take the option if it is one of these; true if it was.
    bool take(Options & options)
    {
        if (options.is("-t", "--top"))
            top = options.value();
        else if (options.is("-b", "--bottom"))
            bottoms.push_back(options.value());
        else if (options.is("-i", "--idomain"))
            idomain.push_back(options.value());
        else if (options.is("-m", "--minimum-thickness"))
            minimum_thickness = options.number();
        else
            return false;
        return true;
    }

    // Throw UsageError if the options do not give the same layers.
    void check(const std::string & command)
    {
        if (bottoms.empty()) bottoms.push_back("0");
        if (!idomain.empty() && idomain.size() != bottoms.size())
            throw UsageError(mgu::message(command, ": give -i once for each layer, ",
                                          bottoms.size(), ", not ", idomain.size(), " times"));
        if (minimum_thickness < 0.0)
            throw UsageError(mgu::message(command, ": the minimum thickness (", minimum_thickness,
                                          ") must not be negative"));
    }
};

// A grid's rectangles: their count, and the rectangle of each cell.
struct Rectangles
{
    int count = 0;
    std::vector<int> of_cell;
};

// The values of each cell's rectangle, for a file with one for each of a
// grid's rectangles; the values unchanged otherwise.
template <typename T>
std::vector<T> rectangle_values(std::vector<T> values, const Rectangles & rectangles,
                                int cell_count)
{
    if (rectangles.count == 0 || values.size() == static_cast<std::size_t>(cell_count) ||
        values.size() != static_cast<std::size_t>(rectangles.count))
        return values;
    std::vector<T> of_cells;
    for (const int rectangle : rectangles.of_cell) of_cells.push_back(values[rectangle]);
    return of_cells;
}

// A value of each cell: a number, the values of a file with one for each
// cell, or each rectangle of a grid of rectangles, or with one for each
// vertex of the mesh, interpolated at the cells' centers.
std::vector<double> cell_values(const std::string & text, const MguGrid * grid,
                                const MguMesh * mesh, int cell_count,
                                const Rectangles & rectangles = {})
{
    double number = 0.0;
    if (parse_number(text, number))
        return std::vector<double>(static_cast<std::size_t>(cell_count), number);
    std::vector<double> values = rectangle_values(read_numbers(text), rectangles, cell_count);
    if (values.size() == static_cast<std::size_t>(cell_count)) return values;
    if (mesh == nullptr)
        throw mgu::Error(mgu::message(text, " has ", values.size(), " values, but the grid has ",
                                      cell_count, " cells of ", rectangles.count, " rectangles"));
    const int vertex_count = mesh_counts(mesh).first;
    if (values.size() != static_cast<std::size_t>(vertex_count))
        throw mgu::Error(mgu::message(text, " has ", values.size(), " values, but the grid has ",
                                      cell_count, " cells and the mesh ", vertex_count,
                                      " vertices"));
    std::vector<double> at_centers(static_cast<std::size_t>(cell_count));
    check_status(mgu_grid_values_at_centers(grid, mesh, vertex_count, values.data(), cell_count,
                                            at_centers.data()));
    return at_centers;
}

// An idomain of each cell: a whole number, or the values of a file with one
// for each cell, or each rectangle of a grid of rectangles.
std::vector<int> cell_idomain(const std::string & text, int cell_count,
                              const char * name = "idomain", const Rectangles & rectangles = {})
{
    double number = 0.0;
    const bool is_number = parse_number(text, number);
    const std::vector<double> values =
        is_number ? std::vector<double>(cell_count, number)
                  : rectangle_values(read_numbers(text), rectangles, cell_count);
    if (values.size() != static_cast<std::size_t>(cell_count))
        throw mgu::Error(mgu::message(text, " has ", values.size(), " ", name,
                                      " values, but the grid has ", cell_count, " cells"));
    std::vector<int> idomain;
    for (const double value : values)
    {
        if (value != std::floor(value) || std::abs(value) > INT_MAX)
            throw mgu::Error(mgu::message("the ", name, " ", value, is_number ? "" : " in " + text,
                                          " is not an integer"));
        idomain.push_back(static_cast<int>(value));
    }
    return idomain;
}

// The layers of a grid as the options give them, with the top of each cell,
// and the bottoms and idomain after the minimum thickness.
struct BuiltLayers
{
    LayersHandle layers;
    int layer_count = 0;
    std::vector<double> top;
    std::vector<double> bottoms;
    std::vector<int> idomain;
};

BuiltLayers build_layers(const LayerOptions & options, const MguGrid * grid, const MguMesh * mesh,
                         int cell_count, const Rectangles & rectangles = {},
                         const std::vector<int> & active = {})
{
    BuiltLayers built;
    built.layer_count = static_cast<int>(options.bottoms.size());
    built.top = cell_values(options.top, grid, mesh, cell_count, rectangles);
    for (const std::string & bottom : options.bottoms)
    {
        const std::vector<double> values = cell_values(bottom, grid, mesh, cell_count, rectangles);
        built.bottoms.insert(built.bottoms.end(), values.begin(), values.end());
    }
    for (const std::string & idomain : options.idomain)
    {
        const std::vector<int> values = cell_idomain(idomain, cell_count, "idomain", rectangles);
        built.idomain.insert(built.idomain.end(), values.begin(), values.end());
    }
    // cells outside the model are not in it in any layer
    if (!active.empty())
    {
        if (built.idomain.empty())
            built.idomain.assign(static_cast<std::size_t>(built.layer_count) * cell_count, 1);
        for (std::size_t i = 0; i < built.idomain.size(); i++)
            if (active[i % static_cast<std::size_t>(cell_count)] == 0) built.idomain[i] = 0;
    }
    MguLayers * layers = nullptr;
    check_status(mgu_grid_layers(grid, built.layer_count, cell_count, built.top.data(),
                                 built.bottoms.data(),
                                 built.idomain.empty() ? nullptr : built.idomain.data(),
                                 options.minimum_thickness, &layers));
    built.layers.reset(layers);
    const int value_count = static_cast<int>(built.bottoms.size());
    built.idomain.resize(built.bottoms.size());
    check_status(mgu_layers_idomain(built.layers.get(), value_count, built.idomain.data()));
    check_status(mgu_layers_bottoms(built.layers.get(), value_count, built.bottoms.data()));
    return built;
}

// The number of cells in the layers with idomain below 0.
int pass_through_count(const std::vector<int> & idomain)
{
    return static_cast<int>(
        std::count_if(idomain.begin(), idomain.end(), [](int value) { return value < 0; }));
}

// Write a file through write(stream) to a temporary file beside it, which
// replaces the file once complete, so an error leaves the file as it was.
template <typename Write>
void write_output(const std::string & name, const char * what, Write write)
{
    const std::string partial = name + ".partial";
    try
    {
        std::ofstream file = open_output(partial);
        write(file);
        close_output(file, what);
    }
    catch (...)
    {
        std::remove(partial.c_str());
        throw;
    }
    // replaces the file, on Windows as well
    std::error_code error;
    std::filesystem::rename(partial, name, error);
    if (error)
    {
        std::remove(partial.c_str());
        throw mgu::Error(mgu::message("cannot create ", name, ": ", error.message()));
    }
}

// Write a DISU file in a format, mf6 or usg.
void write_disu_file(const std::string & name, const mgu::DisuFile & disu,
                     const std::string & format)
{
    write_output(name, "the DISU file",
                 [&](std::ostream & text)
                 {
                     if (format == "mf6")
                         mgu::write_disu(text, disu);
                     else
                         mgu::write_usg_disu(text, disu);
                 });
}

// Write a GNC file of count ghost nodes, in a format, and say so.
void write_gnc_file(const std::string & name, const mgu::GncFile & gnc, const std::string & format,
                    int count, int left_out)
{
    write_output(name, "the GNC file",
                 [&](std::ostream & text)
                 {
                     if (format == "usg")
                         mgu::write_usg_gnc(text, gnc);
                     else
                         mgu::write_gnc(text, gnc);
                 });
    std::cout << name << ": " << count << " ghost nodes, " << left_out << " left out\n";
}

// Get the DISU nodes of layers into disu with the C API's count and nodes
// functions; return the count of connections.
template <typename Layers, typename Count, typename Nodes>
int get_disu_nodes(mgu::DisuFile & disu, const Layers * layers, Count count, Nodes nodes)
{
    int node_count = 0, connection_count = 0;
    check_status(count(layers, &node_count, &connection_count));
    const std::size_t size = static_cast<std::size_t>(node_count);
    disu.node_cells.resize(size);
    disu.top.resize(size);
    disu.bottom.resize(size);
    disu.area.resize(size);
    check_status(nodes(layers, node_count, disu.node_cells.data(), disu.top.data(),
                       disu.bottom.data(), disu.area.data()));
    return connection_count;
}

// Get the DISU connections of layers into disu, after its nodes.
template <typename Layers, typename Connections>
void get_disu_connections(mgu::DisuFile & disu, const Layers * layers, int connection_count,
                          Connections connections)
{
    const std::size_t size = static_cast<std::size_t>(connection_count);
    disu.offsets.resize(disu.node_cells.size() + 1);
    disu.nodes.resize(size);
    disu.directions.resize(size);
    disu.distances.resize(size);
    disu.widths.resize(size);
    disu.angles.resize(size);
    check_status(connections(layers, static_cast<int>(disu.node_cells.size()), disu.offsets.data(),
                             connection_count, disu.nodes.data(), disu.directions.data(),
                             disu.distances.data(), disu.widths.data(), disu.angles.data()));
}

// Write the ghost nodes of the layers to <output>.gnc, with DISV cellids, or
// DISU nodes for MODFLOW 6 (mf6) or MODFLOW-USG (usg), and say how many; with
// none, write no file.
void write_ghost_nodes(const std::string & output_base, const MguLayers * layers, int layer_count,
                       int cell_count, const std::string & format)
{
    int count = 0, left_out = 0;
    check_status(mgu_layers_ghost_node_count(layers, &count, &left_out));
    const std::string name = output_base + ".gnc";
    if (count == 0)
    {
        std::cout << name << ": not written, no ghost nodes, " << left_out << " left out\n";
        return;
    }
    std::vector<int> cells(4 * static_cast<std::size_t>(count));
    mgu::GncFile gnc;
    gnc.weights.resize(2 * static_cast<std::size_t>(count));
    check_status(mgu_layers_ghost_nodes(layers, count, cells.data(), gnc.weights.data()));
    if (format == "disv")
    {
        for (const int cell : cells)
        {
            gnc.cellids.push_back(cell / cell_count);
            gnc.cellids.push_back(cell % cell_count);
        }
    }
    else
    {
        std::vector<int> nodes(static_cast<std::size_t>(layer_count) * cell_count);
        check_status(mgu_layers_cell_nodes(layers, static_cast<int>(nodes.size()), nodes.data()));
        gnc.cellid_size = 1;
        for (const int cell : cells) gnc.cellids.push_back(nodes[cell]);
    }
    write_gnc_file(name, gnc, format, count, left_out);
}

// Write a grid's cells to a GeoJSON file, for a GIS, and say so.
void write_geojson_file(const std::string & name, const MguGrid * grid)
{
    check_status(mgu_grid_write_geojson(grid, name.c_str(), 0, nullptr, 0, nullptr));
    std::cout << name << ": the grid's cells for a GIS\n";
}

// Write DISU nodes as prisms to a VTK file, with each node's layer and cell.
void write_vtk_file(const std::string & name, const mgu::GridCells & cells,
                    const std::vector<int> & polygon_of, const std::vector<double> & top,
                    const std::vector<double> & bottom, const std::vector<int> & layers,
                    const std::vector<int> & layer_cells)
{
    std::vector<double> xy;
    for (const auto & p : cells.vertices)
    {
        xy.push_back(p.x);
        xy.push_back(p.y);
    }
    std::vector<int> offsets{0}, corners;
    for (const int polygon : polygon_of)
    {
        const auto & corner_list = cells.cells[polygon];
        corners.insert(corners.end(), corner_list.begin(), corner_list.end());
        offsets.push_back(static_cast<int>(corners.size()));
    }
    const std::size_t nodes = polygon_of.size();
    std::vector<double> values;
    for (const int layer : layers) values.push_back(layer + 1.0);
    for (const int cell : layer_cells) values.push_back(cell + 1.0);
    const char * names[] = {"layer", "cell"};
    check_status(mgu_write_vtk(
        name.c_str(), static_cast<int>(cells.vertices.size()), xy.data(), static_cast<int>(nodes),
        offsets.data(), static_cast<int>(corners.size()), corners.data(), top.data(), bottom.data(),
        2, names, static_cast<int>(values.size()), values.data()));
    std::cout << name << ": " << nodes << " active cells as prisms, for viewing in 3D\n";
}

// Write DISU nodes as prisms to a VTK file, each node's cell numbered
// layer * cell_count + cell in a grid of cell_count cells.
void write_layers_vtk_file(const std::string & name, const mgu::GridCells & cells,
                           const std::vector<int> & node_cells, int cell_count,
                           const std::vector<double> & top, const std::vector<double> & bottom)
{
    std::vector<int> polygon_of, layers, layer_cells;
    for (const int cell : node_cells)
    {
        polygon_of.push_back(cell % cell_count);
        layers.push_back(cell / cell_count);
        layer_cells.push_back(cell % cell_count);
    }
    write_vtk_file(name, cells, polygon_of, top, bottom, layers, layer_cells);
}

struct SubmodelsFree
{
    void operator()(MguSubmodels * submodels) const { mgu_submodels_free(submodels); }
};

using SubmodelsHandle = std::unique_ptr<MguSubmodels, SubmodelsFree>;

// The cellids of cells in layers of cell_count cells (layer * cell_count +
// cell): a layer and a cell for DISV, or the node of each for DISU; -1 stays
// -1, MODFLOW's 0.
std::vector<int> cellids_of(const std::vector<int> & cells, int cell_count,
                            const std::vector<int> & nodes, bool disv)
{
    std::vector<int> cellids;
    for (const int cell : cells)
    {
        if (disv)
        {
            cellids.push_back(cell < 0 ? -1 : cell / cell_count);
            cellids.push_back(cell < 0 ? -1 : cell % cell_count);
        }
        else
            cellids.push_back(cell < 0 ? -1 : nodes[cell]);
    }
    return cellids;
}

bool is_shapefile(const std::string & name);

// The cosine and sine of angle degrees, exact for a multiple of 90.
std::pair<double, double> turn(double angle)
{
    const double turns = std::fmod(angle / 90.0, 4.0);
    if (turns == std::round(turns))
    {
        const long quarter = ((std::lround(turns) % 4) + 4) % 4;
        return {quarter == 0   ? 1.0
                : quarter == 2 ? -1.0
                               : 0.0,
                quarter == 1   ? 1.0
                : quarter == 3 ? -1.0
                               : 0.0};
    }
    return {std::cos(angle * std::numbers::pi / 180.0), std::sin(angle * std::numbers::pi / 180.0)};
}

// A grid of rectangles the options give, in place of a mesh's grid.
struct RectangleOptions
{
    std::string delr;
    std::string delc;
    double x_origin = 0.0;
    double y_origin = 0.0;
    bool origin_given = false;
    // the rows and columns turned counterclockwise about the origin, as
    // MODFLOW 6's ANGROT turns them
    double angle = 0.0;

    // Points of x and y in the frame of the grid before it is turned.
    void to_frame(std::vector<double> & xy) const
    {
        if (angle == 0.0) return;
        const auto [c, s] = turn(angle);
        for (std::size_t k = 0; k + 1 < xy.size(); k += 2)
        {
            const double dx = xy[k] - x_origin, dy = xy[k + 1] - y_origin;
            xy[k] = x_origin + c * dx + s * dy;
            xy[k + 1] = y_origin - s * dx + c * dy;
        }
    }

    // A grid built in that frame, turned into place.
    void place(MguGrid * grid) const
    {
        if (angle != 0.0) check_status(mgu_grid_rotate(grid, x_origin, y_origin, angle));
    }

    // the spacing graded from features, and the extent they cover
    double smallest = 0.0;
    double growth = 1.2;
    double largest = 0.0;
    std::vector<std::string> refine_points;
    std::vector<std::string> refine_lines;
    double x_length = 0.0;
    double y_length = 0.0;
    // the quadtree's features: each file, its kind (0 points, 1 lines, 2
    // polygons), and the level its cells are split to
    struct QuadtreeFile
    {
        std::string name;
        int kind = 0;
        int level = 1;
        // the layers it splits, numbered from 1, or 0 and 0 for all
        int first_layer = 0;
        int last_layer = 0;
    };
    std::vector<QuadtreeFile> quadtree;
    int quadtree_level = 1;
    int quadtree_first = 0;
    int quadtree_last = 0;
    // whether a --quadtree-layers has no quadtree file after it yet
    bool quadtree_layers_pending = false;

    // whether a quadtree file splits some layers only
    bool by_layer() const
    {
        return std::any_of(quadtree.begin(), quadtree.end(),
                           [](const QuadtreeFile & file) { return file.first_layer > 0; });
    }
    std::string domain;
    std::vector<std::string> holes;
    bool clip = false;
    double minimum_fraction = 0.0;

    // Take the option if it is one of these; true if it was.
    bool take(Options & options)
    {
        if (options.is("--delr", "--delr"))
            delr = options.value();
        else if (options.is("--delc", "--delc"))
            delc = options.value();
        else if (options.is("--x-origin", "--x-origin"))
        {
            x_origin = options.number();
            origin_given = true;
        }
        else if (options.is("--y-origin", "--y-origin"))
        {
            y_origin = options.number();
            origin_given = true;
        }
        else if (options.is("--angle", "--angle"))
            angle = options.number();
        else if (options.is("--smallest", "--smallest"))
        {
            smallest = options.number();
            graded_options = true;
        }
        else if (options.is("--growth", "--growth"))
        {
            growth = options.number();
            graded_options = true;
        }
        else if (options.is("--largest", "--largest"))
        {
            largest = options.number();
            graded_options = true;
        }
        else if (options.is("--refine-points", "--refine-points"))
            refine_points.push_back(options.value());
        else if (options.is("--refine-lines", "--refine-lines"))
            refine_lines.push_back(options.value());
        else if (options.is("--x-length", "--x-length"))
            x_length = options.number();
        else if (options.is("--y-length", "--y-length"))
            y_length = options.number();
        else if (options.is("--quadtree-level", "--quadtree-level"))
            quadtree_level = options.integer();
        else if (options.is("--quadtree-layers", "--quadtree-layers"))
        {
            // all, <first>-<last>, or <layer>, numbered from 1
            const std::string text = options.value();
            const std::size_t dash = text.find('-');
            const std::string first = text.substr(0, dash);
            const std::string last = dash == std::string::npos ? first : text.substr(dash + 1);
            const auto whole = [](const std::string & digits)
            {
                return !digits.empty() && digits.size() < 10 && digits[0] != '0' &&
                       std::all_of(
                           digits.begin(), digits.end(),
                           [](char c) { return c >= '0' && c <= '9'; });
            };
            if (text == "all")
                quadtree_first = quadtree_last = 0;
            else if (!whole(first) || !whole(last) || std::stoi(last) < std::stoi(first))
                throw UsageError(
                    mgu::message("--quadtree-layers \"", text,
                                 "\" must be all, <first>-<last>, or a layer, numbered from 1"));
            else
            {
                quadtree_first = std::stoi(first);
                quadtree_last = std::stoi(last);
            }
            quadtree_layers_pending = true;
        }
        else if (options.is("--quadtree-points", "--quadtree-points"))
        {
            quadtree.push_back({options.value(), 0, quadtree_level, quadtree_first, quadtree_last});
            quadtree_layers_pending = false;
        }
        else if (options.is("--quadtree-lines", "--quadtree-lines"))
        {
            quadtree.push_back({options.value(), 1, quadtree_level, quadtree_first, quadtree_last});
            quadtree_layers_pending = false;
        }
        else if (options.is("--quadtree-polygons", "--quadtree-polygons"))
        {
            quadtree.push_back({options.value(), 2, quadtree_level, quadtree_first, quadtree_last});
            quadtree_layers_pending = false;
        }
        else if (options.is("--domain", "--domain"))
            domain = options.value();
        else if (options.is("--hole", "--hole"))
            holes.push_back(options.value());
        else if (options.is("--clip", "--clip"))
        {
            clip = true;
            minimum_fraction = options.number();
        }
        else
            return false;
        given_options = true;
        return true;
    }

    bool given() const { return given_options; }

    // whether the spacing is graded from features rather than given
    bool graded() const { return graded_options; }

    // Throw UsageError if the options do not give a grid of rectangles, or
    // also give a mesh's grid.
    void check(const std::string & command, const GridOptions & grid) const
    {
        if (!given()) return;
        if (graded())
        {
            if (!delr.empty() || !delc.empty())
                throw UsageError(command + ": give --delr and --delc, or --smallest and "
                                           "--largest, not both");
            if (!(smallest > 0.0) || !(largest >= smallest))
                throw UsageError(mgu::message(command, ": --smallest (", smallest,
                                              ") must be over 0 and --largest (", largest,
                                              ") not under it"));
            if ((x_length == 0.0 || y_length == 0.0) && domain.empty())
                throw UsageError(command + ": give --x-length and --y-length, or --domain, for "
                                           "the extent of graded spacing");
            if (x_length < 0.0 || y_length < 0.0)
                throw UsageError(command + ": --x-length and --y-length must not be negative");
        }
        else if (delr.empty() || delc.empty())
            throw UsageError(command + ": give --delr and --delc, or --smallest and --largest, "
                                       "for a grid of rectangles");
        else if (!refine_points.empty() || !refine_lines.empty() || x_length != 0.0 ||
                 y_length != 0.0)
            throw UsageError(command + ": --refine-points, --refine-lines, --x-length, and "
                                       "--y-length are for graded spacing (--smallest)");
        if (clip && domain.empty()) throw UsageError(command + ": --clip needs --domain");
        if (!holes.empty() && domain.empty()) throw UsageError(command + ": --hole needs --domain");
        if (quadtree_layers_pending)
            throw UsageError(command + ": give a quadtree file after --quadtree-layers");
        if (clip && !(minimum_fraction >= 0.0 && minimum_fraction < 1.0))
            throw UsageError(mgu::message(command, ": the fraction of --clip (", minimum_fraction,
                                          ") must be at least 0 and below 1"));
        if (grid.name != "voronoi" || !grid.markers.empty() || grid.distance != 0.0 ||
            grid.boundary_nodes)
            throw UsageError(command + ": -g, -V, -d, and -B are for a mesh's grid, not with "
                                       "--delr and --delc");
    }

private:
    bool given_options = false;
    bool graded_options = false;
};

// The grid of rectangles the options give, its rectangles, and their
// columns.
GridHandle rectangle_grid(const RectangleOptions & options, Rectangles & rectangles, int & columns);

// The quadtree grid of each of layer_count layers the options give, the
// rectangles of each, and their columns.
std::vector<GridHandle> quadtree_layer_handles(const RectangleOptions & options, int layer_count,
                                               std::vector<Rectangles> & rectangles, int & columns);

// The grid the options give, of rectangles or of the mesh in <base>, read
// with its segments if segments.
struct ChosenGrid
{
    MeshHandle mesh;
    GridHandle grid;
    Rectangles rectangles;
    int columns = 0;
    std::string name;
};

ChosenGrid choose_grid(const std::string & base, mgu::VertexFile & vertices,
                       const GridOptions & grid_options, const RectangleOptions & rectangle_options,
                       bool segments = false)
{
    ChosenGrid chosen;
    if (rectangle_options.by_layer())
        throw UsageError("--quadtree-layers is for disu, whose layers can have their own grids");
    if (rectangle_options.given())
    {
        chosen.grid = rectangle_grid(rectangle_options, chosen.rectangles, chosen.columns);
        chosen.name = "rectangles";
        return chosen;
    }
    chosen.mesh = to_boundary(
        read_mesh(base, vertices, segments || grid_options.hybrid() || grid_options.boundary_nodes),
        grid_options.boundary_nodes);
    chosen.grid = build_grid(chosen.mesh.get(), grid_options);
    chosen.name = grid_options.name;
    return chosen;
}

// The number of submodels -M gives, a whole number of at least 2.
int submodel_count(const std::string & text)
{
    double number = 0.0;
    if (!parse_number(text, number) || number != std::floor(number) || number < 2.0 ||
        number > INT_MAX)
        throw UsageError(mgu::message("give -M a whole number of submodels of at "
                                      "least 2, not ",
                                      text));
    return static_cast<int>(number);
}
std::vector<int> shapefile_cell_polygons(const std::string & name, const MguGrid * grid,
                                         int cell_count);
std::vector<double> read_line(const std::string & name, bool with_z);
std::vector<std::vector<int>> together_groups(const std::string & name, const MguGrid * grid,
                                              int cell_count);

// The METIS split: the submodel count (0 for none), the files of the
// features whose cells stay in one submodel, and the file of each cell's
// weight against a cut.
struct Balance
{
    int count = 0;
    std::vector<std::string> together;
    std::string weights;

    bool take(Options & options)
    {
        if (options.is("-M", "--metis"))
            count = submodel_count(options.value());
        else if (options.is("--together", "--together"))
            together.push_back(options.value());
        else if (options.is("--split-weights", "--split-weights"))
            weights = options.value();
        else
            return false;
        return true;
    }

    void check(const char * command) const
    {
        if (count == 0 && (!together.empty() || !weights.empty()))
            throw UsageError(mgu::message(command, ": --together and --split-weights need -M"));
    }
};

// The columns and rows the options give, and their lower left corner.
struct RectangleLayout
{
    std::vector<double> delr;
    std::vector<double> delc;
    double x_origin = 0.0;
    double y_origin = 0.0;
    // the angle the grid is turned, and the point it is turned about
    double angle = 0.0;
    double x_pivot = 0.0;
    double y_pivot = 0.0;

    // A point of the frame before the grid is turned, in place.
    std::pair<double, double> placed(double x, double y) const
    {
        const auto [c, s] = turn(angle);
        const double dx = x - x_pivot, dy = y - y_pivot;
        return {x_pivot + c * dx - s * dy, y_pivot + s * dx + c * dy};
    }
};

// Split the layers into submodels, given a file of the submodel of each
// cell, from 1, or a shapefile of polygons, each record a submodel, and
// write each one's files, <output>.<m>.disv or .disu (format disv, mf6, or
// usg), .cells, and with ghost nodes .gnc, and each exchange's to
// <output>.<m1>-<m2>.gwfgwf, with ghost nodes .gnc, the numbers padded to
// the digits of the submodel count.
void write_submodels(const std::string & output_base, const MguGrid * grid,
                     const BuiltLayers & built, int cell_count, const std::string & partition,
                     const Balance & balance, const std::string & format, bool ghost_nodes,
                     const RectangleLayout * layout = nullptr)
{
    // the submodels from 1, from METIS, a shapefile, or a file
    const std::string source = balance.count > 0 ? std::string("the METIS split") : partition;
    std::vector<int> models(static_cast<std::size_t>(cell_count));
    if (balance.count > 0)
    {
        std::vector<int> offsets{0}, cells;
        for (const std::string & name : balance.together)
            for (const auto & group : together_groups(name, grid, cell_count))
            {
                cells.insert(cells.end(), group.begin(), group.end());
                offsets.push_back(static_cast<int>(cells.size()));
            }
        const std::vector<int> weights = balance.weights.empty()
                                             ? std::vector<int>{}
                                             : cell_idomain(balance.weights, cell_count, "weight");
        check_status(mgu_layers_balanced_submodels_grouped(
            built.layers.get(), balance.count, cell_count, static_cast<int>(offsets.size()) - 1,
            offsets.data(), cells.data(), weights.empty() ? nullptr : weights.data(),
            models.data()));
        for (int & model : models) model++;
    }
    else if (is_shapefile(partition))
        models = shapefile_cell_polygons(partition, grid, cell_count);
    else
        models = cell_idomain(partition, cell_count, "submodel");
    for (int & model : models)
    {
        if (model < 1)
            throw mgu::Error(
                mgu::message("the submodel ", model, " in ", source, " is not numbered from 1"));
        model--;
    }
    const int largest = *std::max_element(models.begin(), models.end());
    if (largest >= cell_count)
        throw mgu::Error(mgu::message("the submodel ", largest + 1, " in ", source,
                                      " is more than the ", cell_count, " cells"));
    std::vector<bool> used(static_cast<std::size_t>(largest) + 1);
    for (const int model : models) used[model] = true;
    for (std::size_t model = 0; model < used.size(); model++)
        if (!used[model])
            throw mgu::Error(mgu::message("submodel ", model + 1, " has no cells in ", source));
    MguSubmodels * split = nullptr;
    check_status(mgu_layers_split(built.layers.get(), cell_count, models.data(), &split));
    const SubmodelsHandle submodels(split);
    int model_count = 0, exchange_count = 0;
    check_status(mgu_submodels_count(submodels.get(), &model_count, &exchange_count));
    // a submodel's number from 1, padded to the digits of the submodel count
    const std::size_t digits = std::to_string(model_count).size();
    const auto number = [digits](int model)
    {
        std::string text = std::to_string(model + 1);
        return std::string(digits - text.size(), '0') + text;
    };
    const bool disv = format == "disv";
    const bool dis = format == "dis";
    // for DIS, each submodel's cells of the whole grid, and the first row and
    // column and the columns of the rows and columns that hold them
    std::vector<std::vector<int>> model_whole_cells;
    std::vector<std::array<int, 3>> model_boxes;
    std::vector<LayersHandle> model_layers;
    std::vector<int> model_cell_counts;
    // each submodel's DISU node of each cell in its layers
    std::vector<std::vector<int>> model_nodes;
    for (int model = 0; model < model_count; model++)
    {
        const std::string name = output_base + "." + number(model);
        int count = 0;
        check_status(mgu_submodels_cells(submodels.get(), model, &count, nullptr));
        std::vector<int> cells(static_cast<std::size_t>(count));
        check_status(mgu_submodels_cells(submodels.get(), model, &count, cells.data()));
        MguLayers * layers = nullptr;
        check_status(mgu_submodels_layers(submodels.get(), model, &layers));
        model_layers.emplace_back(layers);
        model_cell_counts.push_back(count);
        MguGrid * grid = nullptr;
        check_status(mgu_submodels_grid(submodels.get(), model, &grid));
        const GridHandle grid_handle(grid);
        GridData data = grid_data(grid);
        const std::size_t values = static_cast<std::size_t>(built.layer_count) * count;
        std::vector<int> idomain(values);
        check_status(mgu_layers_idomain(layers, static_cast<int>(values), idomain.data()));
        std::vector<int> nodes(values);
        check_status(mgu_layers_cell_nodes(layers, static_cast<int>(values), nodes.data()));
        model_nodes.push_back(nodes);
        if (dis)
        {
            const int columns = static_cast<int>(layout->delr.size());
            const int rows = static_cast<int>(layout->delc.size());
            int r0 = rows, r1 = -1, c0 = columns, c1 = -1;
            std::vector<bool> in_model(static_cast<std::size_t>(cell_count), false);
            for (const int cell : cells)
            {
                in_model[cell] = true;
                r0 = std::min(r0, cell / columns);
                r1 = std::max(r1, cell / columns);
                c0 = std::min(c0, cell % columns);
                c1 = std::max(c1, cell % columns);
            }
            mgu::DisFile file;
            file.delr.assign(layout->delr.begin() + c0, layout->delr.begin() + c1 + 1);
            file.delc.assign(layout->delc.begin() + r0, layout->delc.begin() + r1 + 1);
            // the lower left corner: past the columns west of it and the rows
            // south of it
            file.x_origin = layout->x_origin;
            for (int c = 0; c < c0; c++) file.x_origin += layout->delr[c];
            file.y_origin = layout->y_origin;
            for (int r = r1 + 1; r < rows; r++) file.y_origin += layout->delc[r];
            std::tie(file.x_origin, file.y_origin) = layout->placed(file.x_origin, file.y_origin);
            file.angle = layout->angle;
            file.layer_count = built.layer_count;
            for (int r = r0; r <= r1; r++)
                for (int c = c0; c <= c1; c++) file.top.push_back(built.top[r * columns + c]);
            int active = 0;
            for (int layer = 0; layer < built.layer_count; layer++)
                for (int r = r0; r <= r1; r++)
                    for (int c = c0; c <= c1; c++)
                    {
                        const int cell = r * columns + c;
                        const std::size_t at = static_cast<std::size_t>(layer) * cell_count + cell;
                        file.bottoms.push_back(built.bottoms[at]);
                        // a cell of another submodel is not in this one
                        file.idomain.push_back(in_model[cell] ? built.idomain[at] : 0);
                        if (file.idomain.back() > 0) active++;
                    }
            write_output(name + ".dis", "the DIS file",
                         [&](std::ostream & text) { mgu::write_dis(text, file); });
            std::cout << name << ".dis: " << r1 - r0 + 1 << " rows and " << c1 - c0 + 1
                      << " columns in " << built.layer_count
                      << (built.layer_count == 1 ? " layer" : " layers") << ", " << active
                      << " active cells\n";
            model_whole_cells.push_back(cells);
            model_boxes.push_back({r0, c0, columns});
        }
        else if (disv)
        {
            mgu::DisvFile file;
            file.grid = std::move(data.cells);
            file.layer_count = built.layer_count;
            for (const int cell : cells) file.top.push_back(built.top[cell]);
            file.bottoms.resize(values);
            check_status(mgu_layers_bottoms(layers, static_cast<int>(values), file.bottoms.data()));
            file.idomain = idomain;
            write_output(name + ".disv", "the DISV file",
                         [&](std::ostream & text) { mgu::write_disv(text, file); });
            std::cout << name << ".disv: " << count << " cells and " << file.grid.vertices.size()
                      << " vertices in " << built.layer_count
                      << (built.layer_count == 1 ? " layer" : " layers") << ", "
                      << pass_through_count(idomain) << " pass-through\n";
        }
        else
        {
            mgu::DisuFile file;
            file.layer_count = built.layer_count;
            const int connection_count =
                get_disu_nodes(file, layers, mgu_layers_disu_count, mgu_layers_disu_nodes);
            get_disu_connections(file, layers, connection_count, mgu_layers_disu_connections);
            file.grid = std::move(data.cells);
            write_disu_file(name + ".disu", file, format);
            std::ofstream nodes_file = open_output(name + ".nodes");
            nodes_file << "# node, layer, and cell\n" << file.node_cells.size() << "\n";
            for (std::size_t node = 0; node < file.node_cells.size(); node++)
                nodes_file << node + 1 << " " << file.node_cells[node] / count + 1 << " "
                           << file.node_cells[node] % count + 1 << "\n";
            close_output(nodes_file, "the nodes file");
            std::cout << name << ".disu: " << file.node_cells.size() << " nodes and "
                      << connection_count << " connections in " << built.layer_count
                      << (built.layer_count == 1 ? " layer" : " layers") << " of " << count
                      << " cells, " << pass_through_count(idomain) << " pass-through\n";
        }
        // each cell and its cell in the whole grid, numbered from 1
        std::ofstream cells_file = open_output(name + ".cells");
        cells_file << "# cell and its cell in the whole grid\n" << count << "\n";
        for (std::size_t cell = 0; cell < cells.size(); cell++)
            cells_file << cell + 1 << " " << cells[cell] + 1 << "\n";
        close_output(cells_file, "the cells file");
        if (ghost_nodes) write_ghost_nodes(name, layers, built.layer_count, count, format);
    }
    for (int exchange = 0; exchange < exchange_count; exchange++)
    {
        int first = 0, second = 0, count = 0;
        check_status(
            mgu_submodels_exchange_count(submodels.get(), exchange, &first, &second, &count));
        const std::size_t size = static_cast<std::size_t>(count);
        std::vector<int> cells1(size), cells2(size), nodes1(size), nodes2(size);
        mgu::ExchangeFile file;
        file.cellid_size = dis ? 3 : (disv ? 2 : 1);
        file.distances1.resize(size);
        file.distances2.resize(size);
        file.widths.resize(size);
        file.angles.resize(size);
        check_status(mgu_submodels_exchange(submodels.get(), exchange, count, cells1.data(),
                                            cells2.data(), nodes1.data(), nodes2.data(),
                                            file.distances1.data(), file.distances2.data(),
                                            file.widths.data(), file.angles.data()));
        file.directions.resize(size);
        check_status(mgu_submodels_exchange_directions(submodels.get(), exchange, count,
                                                       file.directions.data()));
        const int n1 = model_cell_counts[first], n2 = model_cell_counts[second];
        if (dis)
        {
            // ANGLDEGX from the submodels' x axis, which ANGROT turns
            for (double & angle : file.angles)
            {
                angle = std::fmod(angle - layout->angle, 360.0);
                if (angle < 0.0) angle += 360.0;
                // the faces are along the rows and columns
                if (std::abs(angle - std::round(angle)) < 1e-9) angle = std::round(angle);
                // 0 for 360 and -0
                if (angle == 360.0 || angle == 0.0) angle = 0.0;
            }
            // each cell's layer, and its row and column in its submodel
            const auto dis_cellids = [&](const std::vector<int> & cells, int n, int model)
            {
                std::vector<int> ids;
                const auto [r0, c0, columns] = model_boxes[model];
                for (const int cell : cells)
                {
                    const int whole = model_whole_cells[model][cell % n];
                    ids.insert(ids.end(), {cell / n, whole / columns - r0, whole % columns - c0});
                }
                return ids;
            };
            file.cellids1 = dis_cellids(cells1, n1, first);
            file.cellids2 = dis_cellids(cells2, n2, second);
        }
        else
        {
            file.cellids1 = cellids_of(cells1, n1, model_nodes[first], disv);
            file.cellids2 = cellids_of(cells2, n2, model_nodes[second], disv);
        }
        const std::string name = output_base + "." + number(first) + "-" + number(second);
        if (ghost_nodes)
        {
            std::vector<int> ghost_cells(2 * size);
            mgu::GncFile gnc;
            gnc.weights.resize(2 * size);
            int left_out = 0;
            check_status(mgu_submodels_exchange_ghost_nodes(submodels.get(), exchange, count,
                                                            ghost_cells.data(), gnc.weights.data(),
                                                            &left_out));
            int ghost_count = 0;
            for (std::size_t i = 0; i < size; i++)
                if (ghost_cells[2 * i] >= 0) ghost_count++;
            if (ghost_count == 0)
                std::cout << name << ".gnc: not written, no ghost nodes, " << left_out
                          << " left out\n";
            else
            {
                // a row for each connection, in the order of EXCHANGEDATA, as
                // MODFLOW 6 needs; explicit, which gives the exact heads
                const std::size_t id = static_cast<std::size_t>(file.cellid_size);
                const std::vector<int> contributors =
                    cellids_of(ghost_cells, n1, model_nodes[first], disv);
                gnc.cellid_size = file.cellid_size;
                gnc.explicit_correction = true;
                for (std::size_t i = 0; i < size; i++)
                {
                    gnc.cellids.insert(gnc.cellids.end(), file.cellids1.begin() + id * i,
                                       file.cellids1.begin() + id * (i + 1));
                    gnc.cellids.insert(gnc.cellids.end(), file.cellids2.begin() + id * i,
                                       file.cellids2.begin() + id * (i + 1));
                    gnc.cellids.insert(gnc.cellids.end(), contributors.begin() + 2 * id * i,
                                       contributors.begin() + 2 * id * (i + 1));
                }
                write_output(name + ".gnc", "the GNC file",
                             [&](std::ostream & text) { mgu::write_gnc(text, gnc); });
                std::cout << name << ".gnc: " << ghost_count << " ghost nodes, " << left_out
                          << " left out\n";
                file.gnc_file = std::filesystem::path(name + ".gnc").filename().string();
            }
        }
        write_output(name + ".gwfgwf", "the exchange file",
                     [&](std::ostream & text) { mgu::write_exchange(text, file); });
        std::cout << name << ".gwfgwf: " << count << " connections between submodels " << first + 1
                  << " and " << second + 1 << "\n";
    }
}

// Write the files of the whole grid that a split leaves as they are: its
// cells, and with geojson or vtk, its cells for a GIS and its active cells as
// prisms.
void write_whole_grid_files(const std::string & output_base, const std::string & grid_name,
                            const GridData & data, int first_number, const MguGrid * grid,
                            const BuiltLayers & built, bool geojson, bool vtk)
{
    write_cells(output_base, grid_name, data, first_number);
    if (geojson) write_geojson_file(output_base + ".geojson", grid);
    if (vtk)
    {
        mgu::DisuFile disu;
        get_disu_nodes(disu, built.layers.get(), mgu_layers_disu_count, mgu_layers_disu_nodes);
        write_layers_vtk_file(output_base + ".vtu", data.cells, disu.node_cells,
                              static_cast<int>(data.sources.size()), disu.top, disu.bottom);
    }
}

int disv_command(const std::vector<std::string> & arguments)
{
    std::string output_base;
    GridOptions grid_options;
    LayerOptions layer_options;
    bool ghost_nodes = false;
    bool geojson = false, vtk = false;
    std::string partition;
    Balance balance;
    std::vector<std::string> bases;
    RectangleOptions rectangle_options;
    Options options("disv", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << DISV_USAGE;
            return EXIT_OK;
        }
        if (options.is("-o", "--output"))
            output_base = options.value();
        else if (grid_options.take(options) || rectangle_options.take(options))
            continue;
        else if (options.is_flag("-n", "--ghost-nodes"))
            ghost_nodes = true;
        else if (options.is_flag("-J", "--geojson"))
            geojson = true;
        else if (options.is_flag("-K", "--vtk"))
            vtk = true;
        else if (options.is("-P", "--partition"))
        {
            partition = options.value();
            if (partition.empty()) throw UsageError("give -P a file");
        }
        else if (balance.take(options))
            continue;
        else if (layer_options.take(options))
            continue;
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("disv: give one <base>");
    if (!partition.empty() && balance.count > 0) throw UsageError("disv: give -P or -M, not both");
    balance.check("disv");
    grid_options.check("disv");
    rectangle_options.check("disv", grid_options);
    layer_options.check("disv");
    const std::string & base = bases[0];
    if (output_base.empty()) output_base = base;

    mgu::VertexFile vertices;
    auto [mesh, grid, rectangles, columns, grid_name] =
        choose_grid(base, vertices, grid_options, rectangle_options);
    GridData data = grid_data(grid.get());
    data.columns = columns;
    const int cell_count = static_cast<int>(data.sources.size());
    BuiltLayers built = build_layers(layer_options, grid.get(), mesh.get(), cell_count, rectangles);
    if (!partition.empty() || balance.count > 0)
    {
        write_submodels(output_base, grid.get(), built, cell_count, partition, balance, "disv",
                        ghost_nodes);
        write_whole_grid_files(output_base, grid_name, data, vertices.first_number, grid.get(),
                               built, geojson, vtk);
        return EXIT_OK;
    }

    mgu::DisvFile disv;
    disv.grid = std::move(data.cells);
    disv.layer_count = built.layer_count;
    disv.top = std::move(built.top);
    disv.bottoms = std::move(built.bottoms);
    disv.idomain = std::move(built.idomain);
    write_output(output_base + ".disv", "the DISV file",
                 [&](std::ostream & text) { mgu::write_disv(text, disv); });
    write_cells(output_base, grid_name, data, vertices.first_number);

    std::cout << output_base << ".disv: " << cell_count << " cells and "
              << disv.grid.vertices.size() << " vertices in " << disv.layer_count
              << (disv.layer_count == 1 ? " layer" : " layers") << ", "
              << pass_through_count(disv.idomain) << " pass-through\n";
    if (ghost_nodes)
        write_ghost_nodes(output_base, built.layers.get(), disv.layer_count, cell_count, "disv");
    if (geojson) write_geojson_file(output_base + ".geojson", grid.get());
    if (vtk)
    {
        mgu::DisuFile disu;
        get_disu_nodes(disu, built.layers.get(), mgu_layers_disu_count, mgu_layers_disu_nodes);
        write_layers_vtk_file(output_base + ".vtu", disv.grid, disu.node_cells, cell_count,
                              disu.top, disu.bottom);
    }
    return EXIT_OK;
}

int quality_command(const std::vector<std::string> & arguments)
{
    std::string output_base;
    GridOptions grid_options;
    std::vector<std::string> bases;
    RectangleOptions rectangle_options;
    Options options("quality", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << QUALITY_USAGE;
            return EXIT_OK;
        }
        if (options.is("-o", "--output"))
            output_base = options.value();
        else if (grid_options.take(options) || rectangle_options.take(options))
            continue;
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("quality: give one <base>");
    grid_options.check("quality");
    rectangle_options.check("quality", grid_options);
    const std::string & base = bases[0];

    mgu::VertexFile vertices;
    const GridHandle grid =
        std::move(choose_grid(base, vertices, grid_options, rectangle_options).grid);
    MguConnections * built = nullptr;
    check_status(mgu_grid_cell_connections(grid.get(), &built));
    std::unique_ptr<MguConnections, void (*)(MguConnections *)> connections(built,
                                                                            mgu_connections_free);
    int cell_count = 0, connection_count = 0;
    check_status(mgu_connections_count(connections.get(), &cell_count, &connection_count));
    const std::size_t cells = static_cast<std::size_t>(cell_count);
    const std::size_t count = static_cast<std::size_t>(connection_count);
    std::vector<int> offsets(cells + 1), others(count);
    std::vector<double> distances(count), widths(count), angles(count);
    check_status(mgu_connections(connections.get(), cell_count, offsets.data(), connection_count,
                                 others.data(), distances.data(), widths.data(), angles.data()));
    std::vector<double> smallest_angles(cells), areas(cells), ratios(count), nonorthogonal(count),
        face_offsets(count);
    int missed = 0;
    check_status(mgu_grid_quality(grid.get(), cell_count, smallest_angles.data(), areas.data(),
                                  connection_count, ratios.data(), nonorthogonal.data(),
                                  face_offsets.data(), &missed));

    const auto largest = [](const std::vector<double> & values)
    { return values.empty() ? 0.0 : *std::max_element(values.begin(), values.end()); };
    const auto mean = [](const std::vector<double> & values)
    {
        double sum = 0.0;
        for (const double value : values) sum += value;
        return values.empty() ? 0.0 : sum / static_cast<double>(values.size());
    };
    std::cout << base << ": " << cell_count << " cells, " << connection_count / 2
              << " connections\n"
              << "  smallest angle in a cell: "
              << (smallest_angles.empty()
                      ? 0.0
                      : *std::min_element(smallest_angles.begin(), smallest_angles.end()))
              << " degrees\n"
              << "  largest area ratio: " << largest(ratios) << "\n"
              << "  angle from perpendicular: mean " << mean(nonorthogonal) << ", largest "
              << largest(nonorthogonal) << " degrees\n"
              << "  offset from the face's midpoint: mean " << mean(face_offsets) << ", largest "
              << largest(face_offsets) << " of the distance between centers\n"
              << "  faces the line between centers misses: " << missed << "\n";

    if (!output_base.empty())
    {
        std::ofstream file = open_output(output_base + ".quality");
        file.precision(std::numeric_limits<double>::max_digits10);
        file << "# cell, smallest angle (degrees), area, and over its connections the largest\n"
             << "# area ratio, angle from perpendicular (degrees), and face offset\n"
             << cell_count << "\n";
        for (std::size_t cell = 0; cell < cells; cell++)
        {
            // nan for a cell with no connections
            double ratio = std::numeric_limits<double>::quiet_NaN(), angle = ratio, offset = ratio;
            for (int k = offsets[cell]; k < offsets[cell + 1]; k++)
            {
                // the first connection replaces the nan, which std::max would keep
                ratio = k == offsets[cell] ? ratios[k] : std::max(ratio, ratios[k]);
                angle = k == offsets[cell] ? nonorthogonal[k] : std::max(angle, nonorthogonal[k]);
                offset = k == offsets[cell] ? face_offsets[k] : std::max(offset, face_offsets[k]);
            }
            file << cell + 1 << " " << smallest_angles[cell] << " " << areas[cell] << " " << ratio
                 << " " << angle << " " << offset << "\n";
        }
        close_output(file, "the quality file");
    }
    return EXIT_OK;
}

struct LayerGridsFree
{
    void operator()(MguLayerGrids * layers) const { mgu_layer_grids_free(layers); }
};

// Write the DISU file, the nodes, and with ghost_nodes the GNC file of layers
// with their own grids, and say what was written: the grid's cells split by
// the levels in split, the Voronoi grids of the meshes in layer_meshes, or
// the quadtrees in quadtrees, with their rectangles,
void write_layer_grids_disu(const std::string & output_base, const MguGrid * grid,
                            const MguMesh * mesh, const LayerOptions & options,
                            const std::vector<std::string> & split,
                            const std::vector<MeshHandle> & layer_meshes,
                            const std::string & format, bool ghost_nodes, bool geojson, bool vtk,
                            std::vector<GridHandle> quadtrees = {},
                            const std::vector<Rectangles> & rectangles = {})
{
    const int layer_count = static_cast<int>(options.bottoms.size());
    const bool quadtree = !quadtrees.empty();
    // a grid of each layer's own, with no base grid's cell to say
    const bool voronoi = !layer_meshes.empty() || quadtree;
    const int cell_count = voronoi ? 0 : static_cast<int>(grid_data(grid).sources.size());
    std::vector<int> levels;
    for (const std::string & text : split)
    {
        const std::vector<int> values = cell_idomain(text, cell_count, "split level");
        levels.insert(levels.end(), values.begin(), values.end());
    }
    // each layer's grid and mesh, for the elevations at its cells
    std::vector<GridHandle> grids;
    std::vector<const MguMesh *> meshes;
    std::vector<int> counts;
    for (int layer = 0; layer < layer_count; layer++)
    {
        if (quadtree)
        {
            grids.push_back(std::move(quadtrees[layer]));
            meshes.push_back(nullptr);
            counts.push_back(static_cast<int>(rectangles[layer].of_cell.size()));
            continue;
        }
        MguGrid * layer_grid = nullptr;
        if (voronoi)
            check_status(mgu_mesh_voronoi_grid(layer_meshes[layer].get(), &layer_grid));
        else
            check_status(mgu_grid_split(
                grid, cell_count, levels.data() + static_cast<std::size_t>(layer) * cell_count,
                &layer_grid));
        grids.emplace_back(layer_grid);
        meshes.push_back(voronoi ? layer_meshes[layer].get() : mesh);
        counts.push_back(static_cast<int>(grid_data(layer_grid).sources.size()));
    }
    // a layer's rectangles, for a value file of one for each
    const auto rectangles_of = [&](int layer)
    { return quadtree ? rectangles[layer] : Rectangles{}; };
    const std::vector<double> top =
        cell_values(options.top, grids[0].get(), meshes[0], counts[0], rectangles_of(0));
    std::vector<double> bottoms;
    std::vector<int> idomain;
    for (int layer = 0; layer < layer_count; layer++) try
        {
            const auto values = cell_values(options.bottoms[layer], grids[layer].get(),
                                            meshes[layer], counts[layer], rectangles_of(layer));
            bottoms.insert(bottoms.end(), values.begin(), values.end());
            if (!options.idomain.empty())
            {
                const auto domain = cell_idomain(options.idomain[layer], counts[layer], "idomain",
                                                 rectangles_of(layer));
                idomain.insert(idomain.end(), domain.begin(), domain.end());
            }
        }
        catch (const mgu::Error & error)
        {
            // each layer has its own cells, so say whose
            throw mgu::Error(mgu::message("layer ", layer + 1, ": ", error.what()));
        }
    MguLayerGrids * built = nullptr;
    if (voronoi)
    {
        std::vector<const MguGrid *> handles;
        for (const auto & layer_grid : grids) handles.push_back(layer_grid.get());
        check_status((quadtree ? mgu_stacked_layers : mgu_voronoi_layers)(
            layer_count, handles.data(), static_cast<int>(top.size()), top.data(),
            static_cast<int>(bottoms.size()), bottoms.data(),
            idomain.empty() ? nullptr : idomain.data(), options.minimum_thickness, &built));
    }
    else
        check_status(mgu_grid_split_layers(
            grid, layer_count, cell_count, levels.data(), static_cast<int>(top.size()), top.data(),
            static_cast<int>(bottoms.size()), bottoms.data(),
            idomain.empty() ? nullptr : idomain.data(), options.minimum_thickness, &built));
    const std::unique_ptr<MguLayerGrids, LayerGridsFree> layers(built);

    // the layers' cells one after another, as the DISU file's grid
    mgu::DisuFile disu;
    disu.layer_count = layer_count;
    disu.layer_offsets.push_back(0);
    for (int layer = 0; layer < layer_count; layer++)
    {
        const GridData data = grid_data(grids[layer].get());
        const int first = static_cast<int>(disu.grid.vertices.size());
        disu.grid.vertices.insert(disu.grid.vertices.end(), data.cells.vertices.begin(),
                                  data.cells.vertices.end());
        for (std::size_t cell = 0; cell < data.cells.cells.size(); cell++)
        {
            std::vector<int> corners = data.cells.cells[cell];
            for (int & corner : corners) corner += first;
            disu.grid.cells.push_back(std::move(corners));
            disu.grid.centers.push_back(data.cells.centers[cell]);
        }
        disu.layer_offsets.push_back(static_cast<int>(disu.grid.cells.size()));
    }
    const int connection_count =
        get_disu_nodes(disu, layers.get(), mgu_layer_grids_disu_count, mgu_layer_grids_disu_nodes);
    get_disu_connections(disu, layers.get(), connection_count, mgu_layer_grids_disu_connections);
    const int node_count = static_cast<int>(disu.node_cells.size());
    const std::size_t nodes = disu.node_cells.size();
    write_disu_file(output_base + ".disu", disu, format);

    // each node's layer, its cell in the layer's grid, and the grid's cell
    // that holds it, numbered from 1
    std::vector<int> base_cells(disu.grid.cells.size());
    check_status(mgu_layer_grids_base_cells(layers.get(), static_cast<int>(base_cells.size()),
                                            base_cells.data()));
    std::ofstream nodes_file = open_output(output_base + ".nodes");
    nodes_file << (voronoi ? "# node, layer, and cell in the layer\n"
                           : "# node, layer, cell in the layer, and the grid's cell that holds "
                             "it\n")
               << node_count << "\n";
    for (std::size_t node = 0; node < nodes; node++)
    {
        const int cell = disu.node_cells[node];
        const auto layer = static_cast<std::size_t>(
            std::upper_bound(disu.layer_offsets.begin(), disu.layer_offsets.end(), cell) -
            disu.layer_offsets.begin() - 1);
        nodes_file << node + 1 << " " << layer + 1 << " " << cell - disu.layer_offsets[layer] + 1;
        if (!voronoi) nodes_file << " " << base_cells[cell] + 1;
        nodes_file << "\n";
    }
    close_output(nodes_file, "the nodes file");
    std::cout << output_base << ".disu: " << node_count << " nodes and " << connection_count
              << " connections in " << layer_count << (layer_count == 1 ? " layer" : " layers")
              << " of ";
    for (int layer = 0; layer < layer_count; layer++)
        std::cout << (layer == 0                ? ""
                      : layer + 1 < layer_count ? ", "
                      : layer_count == 2        ? " and "
                                                : ", and ")
                  << counts[layer];
    std::vector<int> final_idomain(disu.grid.cells.size());
    check_status(mgu_layer_grids_idomain(layers.get(), static_cast<int>(final_idomain.size()),
                                         final_idomain.data()));
    std::cout << " cells, " << pass_through_count(final_idomain) << " pass-through\n";
    if (geojson)
        for (int layer = 0; layer < layer_count; layer++)
            write_geojson_file(output_base + "." + std::to_string(layer + 1) + ".geojson",
                               grids[layer].get());
    if (vtk)
    {
        std::vector<int> node_layers, node_cells;
        for (const int cell : disu.node_cells)
        {
            const auto layer = static_cast<int>(
                std::upper_bound(disu.layer_offsets.begin(), disu.layer_offsets.end(), cell) -
                disu.layer_offsets.begin() - 1);
            node_layers.push_back(layer);
            node_cells.push_back(cell - disu.layer_offsets[layer]);
        }
        write_vtk_file(output_base + ".vtu", disu.grid, disu.node_cells, disu.top, disu.bottom,
                       node_layers, node_cells);
    }
    if (!ghost_nodes) return;

    int count = 0, left_out = 0;
    check_status(mgu_layer_grids_ghost_node_count(layers.get(), &count, &left_out));
    const std::string name = output_base + ".gnc";
    if (count == 0)
    {
        std::cout << name << ": not written, no ghost nodes, " << left_out << " left out\n";
        return;
    }
    std::vector<int> cells(4 * static_cast<std::size_t>(count));
    mgu::GncFile gnc;
    gnc.weights.resize(2 * static_cast<std::size_t>(count));
    check_status(
        mgu_layer_grids_ghost_nodes(layers.get(), count, cells.data(), gnc.weights.data()));
    std::vector<int> node_of(disu.grid.cells.size(), -1);
    for (std::size_t node = 0; node < nodes; node++)
        node_of[disu.node_cells[node]] = static_cast<int>(node);
    gnc.cellid_size = 1;
    for (const int cell : cells) gnc.cellids.push_back(node_of[cell]);
    write_gnc_file(name, gnc, format, count, left_out);
}

int disu_command(const std::vector<std::string> & arguments)
{
    std::string output_base;
    GridOptions grid_options;
    std::string format = "mf6";
    LayerOptions layer_options;
    std::vector<std::string> split;
    std::vector<std::string> layer_mesh_bases;
    bool ghost_nodes = false;
    bool geojson = false, vtk = false;
    std::string connectivity = "layered";
    std::string partition;
    Balance balance;
    std::vector<std::string> bases;
    RectangleOptions rectangle_options;
    Options options("disu", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << DISU_USAGE;
            return EXIT_OK;
        }
        if (options.is("-o", "--output"))
            output_base = options.value();
        else if (grid_options.take(options) || rectangle_options.take(options))
            continue;
        else if (options.is("-f", "--format"))
            format = options.value();
        else if (options.is_flag("-n", "--ghost-nodes"))
            ghost_nodes = true;
        else if (options.is("--connectivity", "--connectivity"))
            connectivity = options.value();
        else if (options.is("-s", "--split"))
            split.push_back(options.value());
        else if (options.is("-L", "--layer-mesh"))
            layer_mesh_bases.push_back(options.value());
        else if (options.is("-P", "--partition"))
        {
            partition = options.value();
            if (partition.empty()) throw UsageError("give -P a file");
        }
        else if (balance.take(options))
            continue;
        else if (options.is_flag("-J", "--geojson"))
            geojson = true;
        else if (options.is_flag("-K", "--vtk"))
            vtk = true;
        else if (layer_options.take(options))
            continue;
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("disu: give one <base>");
    grid_options.check("disu");
    rectangle_options.check("disu", grid_options);
    if (rectangle_options.given() && (!split.empty() || !layer_mesh_bases.empty()))
        throw UsageError("disu: -s and -L are for a mesh's grid, not with --delr and --delc");
    if (format != "mf6" && format != "usg")
        throw UsageError(mgu::message("disu: the format must be mf6 or usg, not ", format));
    layer_options.check("disu");
    if (connectivity != "layered" && connectivity != "full")
        throw UsageError(
            mgu::message("disu: the connectivity must be layered or full, not ", connectivity));
    if (connectivity == "full" && (ghost_nodes || !split.empty() || !layer_mesh_bases.empty() ||
                                   rectangle_options.by_layer()))
        throw UsageError("disu: --connectivity full is for layers of one grid, not with -n, -s, "
                         "-L, or --quadtree-layers");
    if (!split.empty() && !layer_mesh_bases.empty())
        throw UsageError("disu: give -s or -L, not both");
    if (!partition.empty() && balance.count > 0) throw UsageError("disu: give -P or -M, not both");
    balance.check("disu");
    if (!partition.empty() || balance.count > 0)
    {
        if (format == "usg")
            throw UsageError(
                "disu: -P and -M are for MODFLOW 6 (-f mf6), whose models exchange flow");
        if (!split.empty() || !layer_mesh_bases.empty())
            throw UsageError("disu: -P and -M are for layers of one grid, not with -s or -L");
    }
    if (!layer_mesh_bases.empty())
    {
        if (layer_mesh_bases.size() != layer_options.bottoms.size())
            throw UsageError(mgu::message("disu: give -L once for each layer, ",
                                          layer_options.bottoms.size(), ", not ",
                                          layer_mesh_bases.size(), " times"));
        if (grid_options.name != "voronoi")
            throw UsageError("disu: -L is for Voronoi layers (-g voronoi), Voronoi over Voronoi");
    }
    if (!split.empty())
    {
        if (grid_options.name != "centroid")
            throw UsageError("disu: -s is for triangles on centroids (-g centroid), triangles over "
                             "triangles");
        if (split.size() != layer_options.bottoms.size())
            throw UsageError(mgu::message("disu: give -s once for each layer, ",
                                          layer_options.bottoms.size(), ", not ", split.size(),
                                          " times"));
    }
    const std::string & base = bases[0];
    if (output_base.empty()) output_base = base;

    // with -L, <base> only names the output
    if (!layer_mesh_bases.empty())
    {
        std::vector<MeshHandle> layer_meshes;
        for (const std::string & layer_base : layer_mesh_bases)
        {
            mgu::VertexFile layer_vertices;
            layer_meshes.push_back(
                to_boundary(read_mesh(layer_base, layer_vertices, grid_options.boundary_nodes),
                            grid_options.boundary_nodes));
        }
        write_layer_grids_disu(output_base, nullptr, nullptr, layer_options, split, layer_meshes,
                               format, ghost_nodes, geojson, vtk);
        return EXIT_OK;
    }
    // quadtrees that differ by layer, each layer its own grid
    if (rectangle_options.by_layer())
    {
        if (!partition.empty() || balance.count > 0)
            throw UsageError("disu: -P and -M are for layers of one grid, not with "
                             "--quadtree-layers");
        std::vector<Rectangles> layer_rectangles;
        int layer_columns = 0;
        std::vector<GridHandle> quadtrees = quadtree_layer_handles(
            rectangle_options, static_cast<int>(layer_options.bottoms.size()), layer_rectangles,
            layer_columns);
        // each layer's cells, their rows, columns, and levels
        for (std::size_t layer = 0; layer < quadtrees.size(); layer++)
        {
            GridData data = grid_data(quadtrees[layer].get());
            data.columns = layer_columns;
            write_cells(mgu::message(output_base, ".", layer + 1), "rectangles", data, 0);
        }
        write_layer_grids_disu(output_base, nullptr, nullptr, layer_options, {}, {}, format,
                               ghost_nodes, geojson, vtk, std::move(quadtrees), layer_rectangles);
        return EXIT_OK;
    }
    mgu::VertexFile vertices;
    auto [mesh, grid, rectangles, columns, grid_name] =
        choose_grid(base, vertices, grid_options, rectangle_options);
    if (!split.empty())
    {
        write_layer_grids_disu(output_base, grid.get(), mesh.get(), layer_options, split, {},
                               format, ghost_nodes, geojson, vtk);
        return EXIT_OK;
    }
    GridData data = grid_data(grid.get());
    data.columns = columns;
    const int cell_count = static_cast<int>(data.sources.size());
    const BuiltLayers built =
        build_layers(layer_options, grid.get(), mesh.get(), cell_count, rectangles);
    if (connectivity == "full")
        check_status(mgu_layers_set_connectivity(built.layers.get(), MGU_FULL));
    if (!partition.empty() || balance.count > 0)
    {
        write_submodels(output_base, grid.get(), built, cell_count, partition, balance, format,
                        ghost_nodes);
        write_whole_grid_files(output_base, grid_name, data, vertices.first_number, grid.get(),
                               built, geojson, vtk);
        return EXIT_OK;
    }

    mgu::DisuFile disu;
    disu.layer_count = built.layer_count;
    const int connection_count =
        get_disu_nodes(disu, built.layers.get(), mgu_layers_disu_count, mgu_layers_disu_nodes);
    get_disu_connections(disu, built.layers.get(), connection_count, mgu_layers_disu_connections);
    const int node_count = static_cast<int>(disu.node_cells.size());
    const std::size_t nodes = disu.node_cells.size();
    disu.grid = std::move(data.cells);
    write_disu_file(output_base + ".disu", disu, format);
    write_cells(output_base, grid_name, data, vertices.first_number);

    // each node's layer and cell, numbered from 1
    std::ofstream nodes_file = open_output(output_base + ".nodes");
    nodes_file << "# node, layer, and cell\n" << node_count << "\n";
    for (std::size_t node = 0; node < nodes; node++)
        nodes_file << node + 1 << " " << disu.node_cells[node] / cell_count + 1 << " "
                   << disu.node_cells[node] % cell_count + 1 << "\n";
    close_output(nodes_file, "the nodes file");

    std::cout << output_base << ".disu: " << node_count << " nodes and " << connection_count
              << " connections in " << disu.layer_count
              << (disu.layer_count == 1 ? " layer" : " layers") << " of " << cell_count
              << " cells, " << pass_through_count(built.idomain) << " pass-through\n";
    if (ghost_nodes)
        write_ghost_nodes(output_base, built.layers.get(), disu.layer_count, cell_count, format);
    if (geojson) write_geojson_file(output_base + ".geojson", grid.get());
    if (vtk)
    {
        write_layers_vtk_file(output_base + ".vtu", disu.grid, disu.node_cells, cell_count,
                              disu.top, disu.bottom);
    }
    return EXIT_OK;
}

struct CellLengthsFree
{
    void operator()(MguCellLengths * cell_lengths) const { mgu_cell_lengths_free(cell_lengths); }
};

struct FeaturesFree
{
    void operator()(MguFeatures * features) const { mgu_features_free(features); }
};

using FeaturesHandle = std::unique_ptr<MguFeatures, FeaturesFree>;

// The values of a shapefile's features as the options give them, each a
// number or the name of a .dbf field.
struct ShapefileValues
{
    std::string marker = "0";
    std::string spacing = "0";
    std::string attribute = "0";
    std::string area_limit = "0";
    // whether an option set a value
    bool given = false;

    // Take the option if it is one of these; true if it was.
    bool take(Options & options)
    {
        if (options.is("--marker", "--marker"))
            marker = options.value();
        else if (options.is("--feature-spacing", "--feature-spacing"))
            spacing = options.value();
        else if (options.is("--attribute", "--attribute"))
            attribute = options.value();
        else if (options.is("--area-limit", "--area-limit"))
            area_limit = options.value();
        else
            return false;
        given = true;
        return true;
    }
};

// Whether a file name ends with .shp, in any case.
bool is_shapefile(const std::string & name)
{
    std::string extension = std::filesystem::path(name).extension().string();
    for (char & character : extension)
        character = static_cast<char>(std::tolower(static_cast<unsigned char>(character)));
    return extension == ".shp";
}

FeaturesHandle read_shapefile(const std::string & name, const ShapefileValues & values)
{
    // a value that is a number is the number, and otherwise names a field
    std::array<std::string, 4> fields;
    std::array<double, 4> numbers{};
    const std::array<const std::string *, 4> texts = {&values.marker, &values.spacing,
                                                      &values.attribute, &values.area_limit};
    for (std::size_t i = 0; i < texts.size(); i++)
        if (!parse_number(*texts[i], numbers[i])) fields[i] = *texts[i];
    if (fields[0].empty() &&
        (numbers[0] != std::floor(numbers[0]) || std::abs(numbers[0]) > INT_MAX))
        throw mgu::Error(mgu::message("the marker ", values.marker, " is not a whole number"));
    const auto field = [&](std::size_t i)
    { return fields[i].empty() ? nullptr : fields[i].c_str(); };
    MguFeatures * read = nullptr;
    check_status(mgu_shapefile_read(name.c_str(), field(0), static_cast<int>(numbers[0]), field(1),
                                    numbers[1], field(2), numbers[2], field(3), numbers[3], &read));
    return FeaturesHandle(read);
}

// The kinds, offsets, and points of features, through the C API.
struct FeatureData
{
    std::vector<int> kinds;
    std::vector<int> rows;
    std::vector<int> offsets;
    std::vector<double> xy;
    std::vector<int> markers;
    std::vector<double> spacings;
    std::vector<double> attributes;
    std::vector<double> area_limits;
};

FeatureData feature_data(const MguFeatures * features)
{
    int feature_count = 0, point_count = 0;
    check_status(mgu_features_count(features, &feature_count, &point_count));
    const std::size_t n = static_cast<std::size_t>(feature_count);
    FeatureData data;
    data.kinds.resize(n);
    data.rows.resize(n);
    data.offsets.resize(n + 1);
    data.xy.resize(2 * static_cast<std::size_t>(point_count));
    data.markers.resize(n);
    data.spacings.resize(n);
    data.attributes.resize(n);
    data.area_limits.resize(n);
    check_status(mgu_features(features, feature_count, data.kinds.data(), data.rows.data(),
                              data.offsets.data(), point_count, data.xy.data(), data.markers.data(),
                              data.spacings.data(), data.attributes.data(),
                              data.area_limits.data()));
    return data;
}

// The submodel of each cell, from 1: the record, in order among those with
// polygons, of the shapefile polygon that holds the centroid of its area.
std::vector<int> shapefile_cell_polygons(const std::string & name, const MguGrid * grid,
                                         int cell_count)
{
    const FeaturesHandle features = read_shapefile(name, {});
    const FeatureData data = feature_data(features.get());
    std::vector<int> offsets{0}, rows;
    std::vector<double> xy;
    for (std::size_t i = 0; i < data.kinds.size(); i++)
    {
        if (data.kinds[i] == MGU_HOLE_POLYGON)
            throw mgu::Error(
                mgu::message("record ", data.rows[i] + 1, " of ", name,
                             " has a hole, or an outer ring wound counterclockwise; give the area "
                             "inside a hole its own record"));
        if (data.kinds[i] != MGU_POLYGON) continue;
        xy.insert(xy.end(), data.xy.begin() + 2 * data.offsets[i],
                  data.xy.begin() + 2 * data.offsets[i + 1]);
        offsets.push_back(static_cast<int>(xy.size() / 2));
        rows.push_back(data.rows[i]);
    }
    if (rows.empty()) throw mgu::Error(mgu::message(name, " has no polygons"));
    std::vector<int> polygons(static_cast<std::size_t>(cell_count));
    check_status(mgu_grid_cell_polygons(grid, static_cast<int>(rows.size()), offsets.data(),
                                        xy.data(), cell_count, polygons.data()));
    std::vector<int> ranked = rows;
    std::sort(ranked.begin(), ranked.end());
    ranked.erase(std::unique(ranked.begin(), ranked.end()), ranked.end());
    std::vector<int> models;
    std::vector<bool> used(ranked.size());
    for (const int polygon : polygons)
    {
        const auto rank =
            std::lower_bound(ranked.begin(), ranked.end(), rows[polygon]) - ranked.begin();
        used[rank] = true;
        models.push_back(static_cast<int>(rank) + 1);
    }
    for (std::size_t rank = 0; rank < ranked.size(); rank++)
        if (!used[rank])
            throw mgu::Error(
                mgu::message("record ", ranked[rank] + 1, " of ", name,
                             " holds the centroid of no cell, so its submodel would have none"));
    return models;
}

// The pairs of cells on both sides of a line, its barrier pairs, as for an
// HFB fault, each a group.
std::vector<std::vector<int>> barrier_cells(const MguGrid * grid, const std::vector<double> & xy)
{
    MguCellPairs * found = nullptr;
    const int status =
        mgu_grid_barrier_pairs(grid, static_cast<int>(xy.size() / 2), xy.data(), &found);
    const std::unique_ptr<MguCellPairs, void (*)(MguCellPairs *)> pairs(found, mgu_cell_pairs_free);
    check_status(status);
    int count = 0;
    check_status(mgu_cell_pairs_count(pairs.get(), &count));
    std::vector<int> left(static_cast<std::size_t>(count)), right(left.size());
    std::vector<double> starts(left.size());
    check_status(mgu_cell_pairs(pairs.get(), count, left.data(), right.data(), starts.data()));
    std::vector<std::vector<int>> groups;
    for (std::size_t k = 0; k < left.size(); k++) groups.push_back({left[k], right[k]});
    return groups;
}

// The cells centered inside a polygon, as for a lake.
std::vector<int> polygon_cells(const std::vector<double> & centers, const std::vector<double> & xy)
{
    const std::size_t points = xy.size() / 2;
    std::vector<int> cells;
    for (std::size_t cell = 0; 2 * cell < centers.size(); cell++)
    {
        const double x = centers[2 * cell], y = centers[2 * cell + 1];
        bool inside = false;
        for (std::size_t i = 0, j = points - 1; i < points; j = i++)
        {
            const double xi = xy[2 * i], yi = xy[2 * i + 1], xj = xy[2 * j], yj = xy[2 * j + 1];
            if ((yi > y) != (yj > y) && x < xi + (y - yi) * (xj - xi) / (yj - yi)) inside = !inside;
        }
        if (inside) cells.push_back(static_cast<int>(cell));
    }
    return cells;
}

// The groups of cells kept in one submodel by the features of a file: each
// of a line's barrier pairs, and a polygon's cells centered inside it less
// those of its record's holes, from a shapefile, or from a file of x and y,
// a polygon if it ends on its first point.
std::vector<std::vector<int>> together_groups(const std::string & name, const MguGrid * grid,
                                              int cell_count)
{
    std::vector<double> centers(2 * static_cast<std::size_t>(cell_count));
    check_status(mgu_grid_centers(grid, cell_count, centers.data()));
    std::vector<std::vector<int>> groups;
    const auto add_polygon = [&](const std::vector<double> & xy)
    {
        groups.push_back(polygon_cells(centers, xy));
        if (groups.back().empty())
            throw mgu::Error(mgu::message("a polygon of ", name, " holds the center of no cell"));
    };
    if (is_shapefile(name))
    {
        const FeaturesHandle features = read_shapefile(name, {});
        const FeatureData data = feature_data(features.get());
        const auto points = [&](std::size_t i)
        {
            return std::vector<double>(data.xy.begin() + 2 * data.offsets[i],
                                       data.xy.begin() + 2 * data.offsets[i + 1]);
        };
        const auto has_polygon = [&](int row)
        {
            for (std::size_t k = 0; k < data.kinds.size(); k++)
                if (data.kinds[k] == MGU_POLYGON && data.rows[k] == row) return true;
            return false;
        };
        for (std::size_t i = 0; i < data.kinds.size(); i++)
        {
            if (data.kinds[i] == MGU_LINE)
                for (auto & pair : barrier_cells(grid, points(i))) groups.push_back(pair);
            else if (data.kinds[i] == MGU_POINT)
                throw mgu::Error(mgu::message("record ", data.rows[i] + 1, " of ", name,
                                              " is a point; give lines or polygons"));
            else if (data.kinds[i] == MGU_HOLE_POLYGON && !has_polygon(data.rows[i]))
                throw mgu::Error(mgu::message(
                    "record ", data.rows[i] + 1, " of ", name,
                    " has a hole, or an outer ring wound counterclockwise, with no polygon"));
            else if (data.kinds[i] == MGU_POLYGON)
            {
                // the cells of the record's holes, as a lake's islands, are not kept
                add_polygon(points(i));
                for (std::size_t j = 0; j < data.kinds.size(); j++)
                {
                    if (data.kinds[j] != MGU_HOLE_POLYGON || data.rows[j] != data.rows[i]) continue;
                    const std::vector<int> inside = polygon_cells(centers, points(j));
                    auto & group = groups.back();
                    group.erase(
                        std::remove_if(
                            group.begin(), group.end(), [&](int cell)
                            { return std::binary_search(inside.begin(), inside.end(), cell); }),
                        group.end());
                }
            }
        }
        if (groups.empty()) throw mgu::Error(mgu::message(name, " has no lines or polygons"));
        return groups;
    }
    const std::vector<double> xy = read_line(name, false);
    const std::size_t n = xy.size();
    if (n >= 8 && xy[0] == xy[n - 2] && xy[1] == xy[n - 1])
        add_polygon(xy);
    else
        groups = barrier_cells(grid, xy);
    return groups;
}

// The points of a file: x and y, or x, y, and z if with_z, on each line,
// with # comments.
std::vector<double> read_line(const std::string & name, bool with_z = false)
{
    std::ifstream file = open_input(name);
    const char * expected = with_z ? ": expected x, y, and z" : ": expected x and y";
    const int columns = with_z ? 3 : 2;
    std::vector<double> values;
    std::string text;
    int number = 0;
    while (std::getline(file, text))
    {
        number++;
        const std::size_t comment = text.find('#');
        if (comment != std::string::npos) text.erase(comment);
        if (text.find_first_not_of(" \t\r") == std::string::npos) continue;
        std::istringstream words(text);
        std::string extra;
        for (int column = 0; column < columns; column++)
        {
            double value = 0.0;
            if (!(words >> value)) throw mgu::Error(mgu::message(name, " line ", number, expected));
            values.push_back(value);
        }
        if (words >> extra) throw mgu::Error(mgu::message(name, " line ", number, expected));
    }
    return values;
}

// The spacing of DIS columns or rows: <n>x<w> for n of width w, or the numbers
// of a file.
std::vector<double> widths(const std::string & text)
{
    const std::size_t times = text.find('x');
    double count = 0.0, width = 0.0;
    if (times == std::string::npos || std::filesystem::exists(text) ||
        !parse_number(text.substr(0, times), count))
        return read_numbers(text);
    if (!parse_number(text.substr(times + 1), width))
        throw UsageError(mgu::message("the spacing \"", text, "\" must be <n>x<w> or a file"));
    if (count != std::floor(count) || count < 1.0 || count > INT_MAX)
        throw UsageError(
            mgu::message("the count of \"", text, "\" must be a whole number of at least 1"));
    return std::vector<double>(static_cast<std::size_t>(count), width);
}

// Polygons of a domain or its holes, the points of each in xy from its
// offset: a file's x and y, or a shapefile's polygons, with the rings of
// their holes as holes unless all are holes.
struct DomainPolygons
{
    std::vector<int> offsets{0};
    std::vector<double> xy;
    std::vector<int> holes;

    void add(const double * begin, const double * end, bool hole)
    {
        xy.insert(xy.end(), begin, end);
        offsets.push_back(static_cast<int>(xy.size() / 2));
        holes.push_back(hole ? 1 : 0);
    }

    void read(const std::string & name, bool all_holes)
    {
        if (!is_shapefile(name))
        {
            const std::vector<double> points = read_line(name);
            add(points.data(), points.data() + points.size(), all_holes);
            return;
        }
        const FeaturesHandle features = read_shapefile(name, {});
        const FeatureData data = feature_data(features.get());
        int count = 0;
        for (std::size_t i = 0; i < data.kinds.size(); i++)
        {
            const bool hole = data.kinds[i] == MGU_HOLE_POLYGON;
            if (!hole && data.kinds[i] != MGU_POLYGON) continue;
            add(data.xy.data() + 2 * data.offsets[i], data.xy.data() + 2 * data.offsets[i + 1],
                all_holes || hole);
            count++;
        }
        if (count == 0) throw mgu::Error(mgu::message(name, " has no polygons"));
    }
};

// The spans along x and y that graded spacing refine: each point's x and y,
// and across each segment of a line or polygon, its x span where it runs
// more north and south and its y span where it runs more east and west.
struct FeatureSpans
{
    std::vector<double> lows[2];
    std::vector<double> highs[2];

    void add(int axis, double a, double b)
    {
        lows[axis].push_back(std::min(a, b));
        highs[axis].push_back(std::max(a, b));
    }

    // Add the points of a file or a shapefile's points, or with lines a
    // file's line or a shapefile's lines and polygons.
    void read(const std::string & name, bool lines, const RectangleOptions & options)
    {
        const auto add_points = [&](const double * xy, std::size_t count)
        {
            for (std::size_t k = 0; k < count; k++)
            {
                add(0, xy[2 * k], xy[2 * k]);
                add(1, xy[2 * k + 1], xy[2 * k + 1]);
            }
        };
        const auto add_line = [&](const double * xy, std::size_t count, bool closed)
        {
            for (std::size_t k = 0; k + 1 < count + (closed ? 1 : 0); k++)
            {
                const std::size_t next = (k + 1) % count;
                const double dx = xy[2 * next] - xy[2 * k];
                const double dy = xy[2 * next + 1] - xy[2 * k + 1];
                if (std::abs(dy) >= std::abs(dx))
                    add(0, xy[2 * k], xy[2 * next]);
                else
                    add(1, xy[2 * k + 1], xy[2 * next + 1]);
            }
        };
        if (!is_shapefile(name))
        {
            std::vector<double> xy = read_line(name, false);
            options.to_frame(xy);
            if (lines)
                add_line(xy.data(), xy.size() / 2, false);
            else
                add_points(xy.data(), xy.size() / 2);
            return;
        }
        const FeaturesHandle features = read_shapefile(name, {});
        FeatureData data = feature_data(features.get());
        options.to_frame(data.xy);
        int found = 0;
        for (std::size_t i = 0; i < data.kinds.size(); i++)
        {
            const double * xy = data.xy.data() + 2 * data.offsets[i];
            const auto count = static_cast<std::size_t>(data.offsets[i + 1] - data.offsets[i]);
            const bool point = data.kinds[i] == MGU_POINT;
            if (point == lines) continue;
            found++;
            if (point)
                add_points(xy, count);
            else
                add_line(xy, count, data.kinds[i] != MGU_LINE);
        }
        if (found == 0)
            throw mgu::Error(
                mgu::message(name, " has no ", lines ? "lines or polygons" : "points"));
    }
};

// Spacing graded from the features' spans along x (axis 0) or y (axis 1).
std::vector<double> graded(double start, double end, const FeatureSpans & spans, int axis,
                           const RectangleOptions & options)
{
    const std::vector<double> & lows = spans.lows[axis];
    const std::vector<double> & highs = spans.highs[axis];
    int count = 0;
    const auto call = [&](int capacity, double * widths)
    {
        check_status(mgu_graded_spacing(start, end, static_cast<int>(lows.size()), lows.data(),
                                        highs.data(), options.smallest, options.growth,
                                        options.largest, capacity, widths, &count));
    };
    call(0, nullptr);
    std::vector<double> widths(static_cast<std::size_t>(count));
    call(count, widths.data());
    return widths;
}

RectangleLayout rectangle_layout(const RectangleOptions & options)
{
    RectangleLayout layout;
    layout.x_origin = options.x_origin;
    layout.y_origin = options.y_origin;
    layout.angle = options.angle;
    layout.x_pivot = options.x_origin;
    layout.y_pivot = options.y_origin;
    if (!options.graded())
    {
        layout.delr = widths(options.delr);
        layout.delc = widths(options.delc);
        return layout;
    }
    // the extent: the lengths from the origin, or the domain's box
    double x_end = options.x_origin + options.x_length;
    double y_end = options.y_origin + options.y_length;
    if (!options.domain.empty())
    {
        DomainPolygons polygons;
        polygons.read(options.domain, false);
        options.to_frame(polygons.xy);
        double west = polygons.xy[0], east = west, south = polygons.xy[1], north = south;
        for (std::size_t k = 0; k < polygons.xy.size() / 2; k++)
        {
            west = std::min(west, polygons.xy[2 * k]);
            east = std::max(east, polygons.xy[2 * k]);
            south = std::min(south, polygons.xy[2 * k + 1]);
            north = std::max(north, polygons.xy[2 * k + 1]);
        }
        if (!options.origin_given)
        {
            layout.x_origin = west;
            layout.y_origin = south;
        }
        x_end = options.x_length > 0.0 ? layout.x_origin + options.x_length : east;
        y_end = options.y_length > 0.0 ? layout.y_origin + options.y_length : north;
    }
    FeatureSpans spans;
    for (const std::string & name : options.refine_points) spans.read(name, false, options);
    for (const std::string & name : options.refine_lines) spans.read(name, true, options);
    layout.delr = graded(layout.x_origin, x_end, spans, 0, options);
    layout.delc = graded(layout.y_origin, y_end, spans, 1, options);
    // DELC runs from the top down
    std::reverse(layout.delc.begin(), layout.delc.end());
    return layout;
}

// The features of a quadtree's files: each one's layer, kind, level, and
// points, a file's features repeated for each of its layers of layer_count.
struct QuadtreeFeatures
{
    std::vector<int> layers;
    std::vector<int> kinds;
    std::vector<int> levels;
    std::vector<int> offsets{0};
    std::vector<double> xy;
};

QuadtreeFeatures read_quadtree_features(const RectangleOptions & options, int layer_count)
{
    QuadtreeFeatures read;
    for (const auto & file : options.quadtree)
    {
        if (file.last_layer > layer_count)
            throw mgu::Error(mgu::message("the layers of ", file.name, " reach layer ",
                                          file.last_layer, ", but there are ", layer_count));
        const int first = file.first_layer > 0 ? file.first_layer - 1 : 0;
        const int last = file.first_layer > 0 ? file.last_layer - 1 : layer_count - 1;
        const auto add = [&](const double * begin, std::size_t count)
        {
            for (int layer = first; layer <= last; layer++)
            {
                read.xy.insert(read.xy.end(), begin, begin + 2 * count);
                read.offsets.push_back(static_cast<int>(read.xy.size() / 2));
                read.layers.push_back(layer);
                read.kinds.push_back(file.kind);
                read.levels.push_back(file.level);
            }
        };
        if (!is_shapefile(file.name))
        {
            const std::vector<double> xy = read_line(file.name);
            if (file.kind == 0)
                for (std::size_t k = 0; k < xy.size() / 2; k++) add(xy.data() + 2 * k, 1);
            else
                add(xy.data(), xy.size() / 2);
            continue;
        }
        const FeaturesHandle features = read_shapefile(file.name, {});
        const FeatureData data = feature_data(features.get());
        const int wanted = file.kind == 0 ? MGU_POINT : file.kind == 1 ? MGU_LINE : MGU_POLYGON;
        int found = 0;
        for (std::size_t i = 0; i < data.kinds.size(); i++)
        {
            if (data.kinds[i] != wanted) continue;
            found++;
            const double * xy = data.xy.data() + 2 * data.offsets[i];
            const auto count = static_cast<std::size_t>(data.offsets[i + 1] - data.offsets[i]);
            if (file.kind == 0)
                for (std::size_t k = 0; k < count; k++) add(xy + 2 * k, 1);
            else
                add(xy, count);
        }
        if (found == 0)
            throw mgu::Error(
                mgu::message(file.name, " has no ",
                             file.kind == 0 ? "points" : (file.kind == 1 ? "lines" : "polygons")));
    }
    options.to_frame(read.xy);
    return read;
}

std::vector<GridHandle> quadtree_layer_handles(const RectangleOptions & options, int layer_count,
                                               std::vector<Rectangles> & rectangles, int & columns)
{
    const RectangleLayout layout = rectangle_layout(options);
    const QuadtreeFeatures features = read_quadtree_features(options, layer_count);
    DomainPolygons polygons;
    if (!options.domain.empty())
    {
        polygons.read(options.domain, false);
        for (const std::string & hole : options.holes) polygons.read(hole, true);
        options.to_frame(polygons.xy);
    }
    std::vector<MguGrid *> built(static_cast<std::size_t>(layer_count), nullptr);
    check_status(mgu_grid_quadtree_layers(
        static_cast<int>(layout.delr.size()), layout.delr.data(),
        static_cast<int>(layout.delc.size()), layout.delc.data(), layout.x_origin, layout.y_origin,
        layer_count, static_cast<int>(features.kinds.size()), features.layers.data(),
        features.kinds.data(), features.levels.data(), features.offsets.data(), features.xy.data(),
        static_cast<int>(polygons.holes.size()), polygons.offsets.data(), polygons.xy.data(),
        polygons.holes.data(), options.clip ? 1 : 0, options.minimum_fraction, built.data()));
    std::vector<GridHandle> grids;
    for (MguGrid * grid : built) grids.emplace_back(grid);
    for (const GridHandle & grid : grids) options.place(grid.get());
    columns = static_cast<int>(layout.delr.size());
    rectangles.clear();
    for (const GridHandle & grid : grids)
    {
        int vertex_count = 0, cell_count = 0, corner_count = 0;
        check_status(mgu_grid_counts(grid.get(), &vertex_count, &cell_count, &corner_count));
        Rectangles of_layer;
        of_layer.count = static_cast<int>(layout.delr.size() * layout.delc.size());
        of_layer.of_cell.resize(static_cast<std::size_t>(cell_count));
        check_status(mgu_grid_sources(grid.get(), cell_count, of_layer.of_cell.data()));
        rectangles.push_back(std::move(of_layer));
    }
    return grids;
}

GridHandle rectangle_grid(const RectangleOptions & options, Rectangles & rectangles, int & columns)
{
    const RectangleLayout layout = rectangle_layout(options);
    const std::vector<double> & delr = layout.delr;
    const std::vector<double> & delc = layout.delc;
    if (delr.size() * delc.size() > static_cast<std::size_t>(INT_MAX))
        throw mgu::Error("the grid has too many rectangles");
    MguGrid * built = nullptr;
    if (options.quadtree.empty() && options.domain.empty())
        check_status(mgu_grid_structured(static_cast<int>(delr.size()), delr.data(),
                                         static_cast<int>(delc.size()), delc.data(),
                                         layout.x_origin, layout.y_origin, 1, &built));
    else if (options.quadtree.empty())
    {
        DomainPolygons polygons;
        polygons.read(options.domain, false);
        for (const std::string & hole : options.holes) polygons.read(hole, true);
        options.to_frame(polygons.xy);
        check_status(mgu_grid_structured_domain(
            static_cast<int>(delr.size()), delr.data(), static_cast<int>(delc.size()), delc.data(),
            layout.x_origin, layout.y_origin, static_cast<int>(polygons.holes.size()),
            polygons.offsets.data(), polygons.xy.data(), polygons.holes.data(),
            options.clip ? 1 : 0, options.minimum_fraction, &built));
    }
    else
    {
        const QuadtreeFeatures features = read_quadtree_features(options, 1);
        DomainPolygons polygons;
        if (!options.domain.empty())
        {
            polygons.read(options.domain, false);
            for (const std::string & hole : options.holes) polygons.read(hole, true);
            options.to_frame(polygons.xy);
        }
        check_status(mgu_grid_quadtree(
            static_cast<int>(delr.size()), delr.data(), static_cast<int>(delc.size()), delc.data(),
            layout.x_origin, layout.y_origin, static_cast<int>(features.kinds.size()),
            features.kinds.data(), features.levels.data(), features.offsets.data(),
            features.xy.data(), static_cast<int>(polygons.holes.size()), polygons.offsets.data(),
            polygons.xy.data(), polygons.holes.data(), options.clip ? 1 : 0,
            options.minimum_fraction, &built));
    }
    GridHandle grid(built);
    options.place(grid.get());
    int vertex_count = 0, cell_count = 0, corner_count = 0;
    check_status(mgu_grid_counts(grid.get(), &vertex_count, &cell_count, &corner_count));
    rectangles.count = static_cast<int>(delr.size() * delc.size());
    rectangles.of_cell.resize(static_cast<std::size_t>(cell_count));
    check_status(mgu_grid_sources(grid.get(), cell_count, rectangles.of_cell.data()));
    columns = static_cast<int>(delr.size());
    return grid;
}

// The x, y, and z of each point of the features of a kind in a shapefile,
// where each feature's points start, and its row; an error if there are
// none, or a feature has no z.
std::vector<double> shapefile_xyz(const std::string & name, int kind, std::vector<int> & starts,
                                  std::vector<int> & rows)
{
    const FeaturesHandle features = read_shapefile(name, {});
    const FeatureData data = feature_data(features.get());
    const std::size_t feature_count = data.kinds.size();
    std::vector<int> has_z(feature_count);
    std::vector<double> z(data.xy.size() / 2);
    check_status(mgu_features_elevations(features.get(), static_cast<int>(feature_count),
                                         has_z.data(), static_cast<int>(z.size()), z.data()));
    std::vector<double> xyz;
    for (std::size_t i = 0; i < feature_count; i++)
    {
        if (data.kinds[i] != kind) continue;
        if (!has_z[i]) throw mgu::Error(mgu::message(name, " has no z, which layer-cells needs"));
        starts.push_back(static_cast<int>(xyz.size() / 3));
        rows.push_back(data.rows[i]);
        for (int point = data.offsets[i]; point < data.offsets[i + 1]; point++)
            xyz.insert(xyz.end(), {data.xy[2 * point], data.xy[2 * point + 1], z[point]});
    }
    if (xyz.empty())
        throw mgu::Error(
            mgu::message(name, kind == MGU_POINT ? " has no points" : " has no lines"));
    starts.push_back(static_cast<int>(xyz.size() / 3));
    return xyz;
}

int dis_command(const std::vector<std::string> & arguments)
{
    std::string output_base;
    RectangleOptions rectangle_options;
    LayerOptions layer_options;
    bool geojson = false, vtk = false;
    std::string partition;
    Balance balance;
    std::vector<std::string> bases;
    Options options("dis", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << DIS_USAGE;
            return EXIT_OK;
        }
        if (options.is("-o", "--output"))
            output_base = options.value();
        else if (rectangle_options.take(options))
            continue;
        else if (options.is_flag("-J", "--geojson"))
            geojson = true;
        else if (options.is_flag("-K", "--vtk"))
            vtk = true;
        else if (options.is("-P", "--partition"))
        {
            partition = options.value();
            if (partition.empty()) throw UsageError("give -P a file");
        }
        else if (balance.take(options))
            continue;
        else if (layer_options.take(options))
            continue;
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("dis: give one <base>");
    if (!rectangle_options.given())
        throw UsageError("dis: give --delr and --delc, or --smallest and --largest");
    rectangle_options.check("dis", GridOptions{});
    if (rectangle_options.clip)
        throw UsageError("dis: --clip is for disv and disu; DIS cells are whole rectangles");
    if (!rectangle_options.quadtree.empty())
        throw UsageError("dis: a quadtree is for disv and disu; DIS cells are rows and columns");
    layer_options.check("dis");
    if (!partition.empty() && balance.count > 0) throw UsageError("dis: give -P or -M, not both");
    balance.check("dis");
    if (output_base.empty()) output_base = bases[0];

    const RectangleLayout layout = rectangle_layout(rectangle_options);
    const int columns = static_cast<int>(layout.delr.size());
    const int rows = static_cast<int>(layout.delc.size());
    if (static_cast<double>(columns) * rows > INT_MAX)
        throw mgu::Error("the grid has too many cells");
    const int cell_count = columns * rows;
    MguGrid * built_grid = nullptr;
    check_status(mgu_grid_structured(columns, layout.delr.data(), rows, layout.delc.data(),
                                     layout.x_origin, layout.y_origin, 1, &built_grid));
    const GridHandle grid(built_grid);
    rectangle_options.place(grid.get());
    // the cells in the model: centered inside the domain and in no hole
    std::vector<int> active;
    if (!rectangle_options.domain.empty())
    {
        active.assign(static_cast<std::size_t>(cell_count), 0);
        DomainPolygons polygons;
        polygons.read(rectangle_options.domain, false);
        for (const std::string & hole : rectangle_options.holes) polygons.read(hole, true);
        rectangle_options.to_frame(polygons.xy);
        MguGrid * in_domain = nullptr;
        check_status(mgu_grid_structured_domain(
            columns, layout.delr.data(), rows, layout.delc.data(), layout.x_origin, layout.y_origin,
            static_cast<int>(polygons.holes.size()), polygons.offsets.data(), polygons.xy.data(),
            polygons.holes.data(), 0, 0.0, &in_domain));
        const GridHandle domain_grid(in_domain);
        int vertex_count = 0, kept_count = 0, corner_count = 0;
        check_status(mgu_grid_counts(domain_grid.get(), &vertex_count, &kept_count, &corner_count));
        std::vector<int> sources(static_cast<std::size_t>(kept_count));
        check_status(mgu_grid_sources(domain_grid.get(), kept_count, sources.data()));
        for (const int source : sources) active[source] = 1;
    }
    BuiltLayers built = build_layers(layer_options, grid.get(), nullptr, cell_count, {}, active);
    if (!partition.empty() || balance.count > 0)
        write_submodels(output_base, grid.get(), built, cell_count, partition, balance, "dis",
                        false, &layout);
    else
    {
        mgu::DisFile file;
        file.delr = layout.delr;
        file.delc = layout.delc;
        std::tie(file.x_origin, file.y_origin) = layout.placed(layout.x_origin, layout.y_origin);
        file.angle = layout.angle;
        file.layer_count = built.layer_count;
        file.top = built.top;
        file.bottoms = built.bottoms;
        file.idomain = built.idomain;
        write_output(output_base + ".dis", "the DIS file",
                     [&](std::ostream & text) { mgu::write_dis(text, file); });
        const auto in_model =
            std::count_if(built.idomain.begin(), built.idomain.end(), [](int i) { return i > 0; });
        std::cout << output_base << ".dis: " << rows << " rows and " << columns << " columns in "
                  << built.layer_count << (built.layer_count == 1 ? " layer" : " layers") << ", "
                  << in_model << " active cells, " << pass_through_count(built.idomain)
                  << " pass-through\n";
    }
    if (geojson) write_geojson_file(output_base + ".geojson", grid.get());
    if (vtk)
    {
        const GridData data = grid_data(grid.get());
        mgu::DisuFile disu;
        get_disu_nodes(disu, built.layers.get(), mgu_layers_disu_count, mgu_layers_disu_nodes);
        write_layers_vtk_file(output_base + ".vtu", data.cells, disu.node_cells, cell_count,
                              disu.top, disu.bottom);
    }
    return EXIT_OK;
}

int cells_command(const std::vector<std::string> & arguments)
{
    GridOptions grid_options;
    std::string line_name;
    std::string points_name;
    bool has_marker = false;
    int marker = 0;
    bool both_sides = false;
    std::vector<std::string> bases;
    RectangleOptions rectangle_options;
    Options options("cells", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << CELLS_USAGE;
            return EXIT_OK;
        }
        if (grid_options.take(options) || rectangle_options.take(options))
            continue;
        else if (options.is("-l", "--line"))
            line_name = options.value();
        else if (options.is("-p", "--points"))
            points_name = options.value();
        else if (options.is("-m", "--marker"))
        {
            marker = options.marker();
            has_marker = true;
        }
        else if (options.is_flag("-s", "--both-sides"))
            both_sides = true;
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("cells: give one <base>");
    grid_options.check("cells");
    rectangle_options.check("cells", grid_options);
    if (!line_name.empty() + !points_name.empty() + has_marker != 1)
        throw UsageError("cells: give one of -l, -p, and -m");
    if (has_marker && rectangle_options.given())
        throw UsageError("cells: -m is for a mesh's segments, not with --delr and --delc");
    if (both_sides && !points_name.empty()) throw UsageError("cells: -s is for -l and -m");
    const std::string & base = bases[0];

    mgu::VertexFile vertices;
    // a marker needs the segments of <base>.poly
    const auto [mesh, grid, rectangles, columns, grid_name] =
        choose_grid(base, vertices, grid_options, rectangle_options, has_marker);
    std::cout.precision(std::numeric_limits<double>::max_digits10);
    if (!points_name.empty())
    {
        std::vector<double> xy;
        if (is_shapefile(points_name))
        {
            // each point of the point features, in order
            const FeaturesHandle features = read_shapefile(points_name, {});
            const FeatureData data = feature_data(features.get());
            for (std::size_t i = 0; i < data.kinds.size(); i++)
                if (data.kinds[i] == MGU_POINT)
                    xy.insert(xy.end(), data.xy.begin() + 2 * data.offsets[i],
                              data.xy.begin() + 2 * data.offsets[i + 1]);
            if (xy.empty()) throw mgu::Error(mgu::message(points_name, " has no points"));
        }
        else
            xy = read_line(points_name);
        std::vector<int> cells(xy.size() / 2);
        check_status(mgu_grid_cells_at_points(grid.get(), static_cast<int>(cells.size()), xy.data(),
                                              cells.data()));
        // cells from 1, and 0 for a point outside the grid
        std::cout << "# point and cell of " << points_name << "\n";
        for (std::size_t point = 0; point < cells.size(); point++)
            std::cout << point + 1 << " " << cells[point] + 1 << "\n";
        return EXIT_OK;
    }
    // print the cells found along a line or segments, described
    const auto print = [both_sides](MguCellLengths * found, const std::string & along)
    {
        const std::unique_ptr<MguCellLengths, CellLengthsFree> result(found);
        int count = 0;
        check_status(mgu_cell_lengths_count(result.get(), &count));
        std::vector<int> cells(static_cast<std::size_t>(count));
        std::vector<double> starts(cells.size()), lengths(cells.size());
        check_status(
            mgu_cell_lengths(result.get(), count, cells.data(), starts.data(), lengths.data()));
        std::vector<int> shared(cells.size());
        check_status(mgu_cell_lengths_on_shared_faces(result.get(), count, shared.data()));
        std::cout << (both_sides ? "# cell, start, length, and shared"
                                 : "# cell, start, and length")
                  << " along " << along << "\n";
        for (std::size_t i = 0; i < cells.size(); i++)
        {
            std::cout << cells[i] + 1 << " " << starts[i] << " " << lengths[i];
            if (both_sides) std::cout << " " << shared[i];
            std::cout << "\n";
        }
    };
    MguCellLengths * found = nullptr;
    if (has_marker)
    {
        check_status(mgu_grid_cells_on_segments_both_sides(grid.get(), mesh.get(), marker,
                                                           both_sides, &found));
        print(found, "the segments with marker " + std::to_string(marker));
    }
    else if (is_shapefile(line_name))
    {
        // each line of the shapefile in turn
        const FeaturesHandle features = read_shapefile(line_name, {});
        const FeatureData data = feature_data(features.get());
        int line = 0;
        for (std::size_t i = 0; i < data.kinds.size(); i++)
        {
            if (data.kinds[i] != MGU_LINE) continue;
            line++;
            check_status(mgu_grid_cells_along_line_both_sides(
                grid.get(), data.offsets[i + 1] - data.offsets[i],
                data.xy.data() + 2 * data.offsets[i], both_sides, &found));
            print(found, mgu::message(line_name, " line ", line, ", from row ", data.rows[i]));
        }
        if (line == 0) throw mgu::Error(mgu::message(line_name, " has no lines"));
    }
    else
    {
        const std::vector<double> xy = read_line(line_name);
        check_status(mgu_grid_cells_along_line_both_sides(
            grid.get(), static_cast<int>(xy.size() / 2), xy.data(), both_sides, &found));
        print(found, line_name);
    }
    return EXIT_OK;
}

int layer_cells_command(const std::vector<std::string> & arguments)
{
    GridOptions grid_options;
    std::string line_name;
    std::string points_name;
    LayerOptions layer_options;
    std::vector<std::string> bases;
    RectangleOptions rectangle_options;
    Options options("layer-cells", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << LAYER_CELLS_USAGE;
            return EXIT_OK;
        }
        if (grid_options.take(options) || rectangle_options.take(options))
            continue;
        else if (options.is("-l", "--line"))
            line_name = options.value();
        else if (options.is("-p", "--points"))
            points_name = options.value();
        else if (layer_options.take(options))
            continue;
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("layer-cells: give one <base>");
    grid_options.check("layer-cells");
    rectangle_options.check("layer-cells", grid_options);
    if (line_name.empty() == points_name.empty())
        throw UsageError("layer-cells: give one of -l and -p");
    layer_options.check("layer-cells");
    const std::string & base = bases[0];

    mgu::VertexFile vertices;
    const auto [mesh, grid, rectangles, columns, grid_name] =
        choose_grid(base, vertices, grid_options, rectangle_options);
    int vertex_count = 0, cell_count = 0, corner_count = 0;
    check_status(mgu_grid_counts(grid.get(), &vertex_count, &cell_count, &corner_count));
    const BuiltLayers built =
        build_layers(layer_options, grid.get(), mesh.get(), cell_count, rectangles);
    std::vector<int> nodes(built.idomain.size());
    check_status(
        mgu_layers_cell_nodes(built.layers.get(), static_cast<int>(nodes.size()), nodes.data()));
    // the layer, cell, and node of a cell in the layers, numbered from 1,
    // with 0 for none
    const auto describe = [&](int found)
    {
        if (found < 0) return std::string("0 0 0");
        return mgu::message(found / cell_count + 1, " ", found % cell_count + 1, " ",
                            nodes[static_cast<std::size_t>(found)] + 1);
    };
    std::cout.precision(std::numeric_limits<double>::max_digits10);
    const std::string & name = points_name.empty() ? line_name : points_name;
    std::vector<int> starts, rows;
    std::vector<double> xyz;
    if (is_shapefile(name))
        xyz = shapefile_xyz(name, points_name.empty() ? MGU_LINE : MGU_POINT, starts, rows);
    else
    {
        xyz = read_line(name, true);
        starts = {0, static_cast<int>(xyz.size() / 3)};
    }
    if (!points_name.empty())
    {
        std::vector<int> found(xyz.size() / 3);
        check_status(mgu_layers_cells_at_points(built.layers.get(), static_cast<int>(found.size()),
                                                xyz.data(), found.data()));
        std::cout << "# point, layer, cell, and node of " << name << "\n";
        for (std::size_t point = 0; point < found.size(); point++)
            std::cout << point + 1 << " " << describe(found[point]) << "\n";
        return EXIT_OK;
    }
    for (std::size_t line = 0; line + 1 < starts.size(); line++)
    {
        MguCellLengths * result = nullptr;
        check_status(mgu_layers_cells_along_line(built.layers.get(),
                                                 starts[line + 1] - starts[line],
                                                 xyz.data() + 3 * starts[line], &result));
        const std::unique_ptr<MguCellLengths, CellLengthsFree> found(result);
        int count = 0;
        check_status(mgu_cell_lengths_count(found.get(), &count));
        std::vector<int> cells(static_cast<std::size_t>(count));
        std::vector<double> part_starts(cells.size()), lengths(cells.size());
        check_status(
            mgu_cell_lengths(found.get(), count, cells.data(), part_starts.data(), lengths.data()));
        std::cout << "# layer, cell, node, start, and length along " << name;
        if (!rows.empty()) std::cout << " line " << line + 1 << ", from row " << rows[line];
        std::cout << "\n";
        for (std::size_t i = 0; i < cells.size(); i++)
            std::cout << describe(cells[i]) << " " << part_starts[i] << " " << lengths[i] << "\n";
    }
    return EXIT_OK;
}

int generate_command(const std::vector<std::string> & arguments)
{
    std::string output_base;
    double maximum_area = 0.0;
    double minimum_angle = 0.0;
    double spacing = 0.0;
    double merge_distance = 0.0;
    bool conforming_delaunay = false;
    std::vector<std::string> bases;
    // each shapefile, what its points add, and its values
    struct Shapefile
    {
        std::string name;
        int points;
        ShapefileValues values;
    };
    std::vector<Shapefile> shapefiles;
    ShapefileValues values;
    Options options("generate", arguments);
    while (options.next())
    {
        if (options.is_flag("-h", "--help"))
        {
            std::cout << GENERATE_USAGE;
            return EXIT_OK;
        }
        if (options.is("-o", "--output"))
            output_base = options.value();
        else if (options.is("-a", "--maximum-area"))
            maximum_area = options.number();
        else if (options.is("-q", "--minimum-angle"))
            minimum_angle = options.number();
        else if (options.is("-s", "--spacing"))
            spacing = options.number();
        else if (options.is("-m", "--merge-distance"))
            merge_distance = options.number();
        else if (options.is_flag("-D", "--conforming-delaunay"))
            conforming_delaunay = true;
        else if (options.is("-f", "--features") || options.is("-r", "--regions") ||
                 options.is("-H", "--holes"))
        {
            const int points = options.is("-f", "--features")  ? MGU_VERTICES
                               : options.is("-r", "--regions") ? MGU_REGIONS
                                                               : MGU_HOLES;
            // the values are the next shapefile's only
            shapefiles.push_back({options.value(), points, values});
            values = {};
        }
        else if (values.take(options))
            continue;
        else if (options.is_option())
            options.unknown();
        else
            bases.push_back(options.argument());
    }
    if (bases.size() != 1) throw UsageError("generate: give one <base>");
    if (values.given)
        throw UsageError("generate: give --marker, --feature-spacing, --attribute, and "
                         "--area-limit before the shapefile they are for");
    const std::string & base = bases[0];
    if (output_base.empty()) output_base = next_base(base);
    check_output("generate", output_base, base);

    // the .poly file's vertices, or the .node file's if it has none, as
    // Triangle reads them; a .poly file starts with a vertex section
    const std::string poly_name = base + ".poly";
    mgu::VertexFile node;
    const mgu::VertexFile * separate_vertices = nullptr;
    mgu::PolyFile poly;
    const bool has_poly = shapefiles.empty() || std::filesystem::exists(poly_name);
    if (has_poly)
    {
        std::ifstream poly_vertices = open_input(poly_name);
        if (mgu::read_node(poly_vertices, poly_name).vertices.empty())
        {
            const std::string node_name = base + ".node";
            std::ifstream node_file = open_input(node_name);
            node = mgu::read_node(node_file, node_name);
            separate_vertices = &node;
        }
    }
    if (has_poly)
    {
        std::ifstream poly_file = open_input(poly_name);
        poly = mgu::read_poly(poly_file, poly_name, separate_vertices);
    }
    const mgu::VertexFile & vertices = poly.vertices.vertices.empty() ? node : poly.vertices;

    MguGeometry * created = nullptr;
    check_status(mgu_geometry_create(&created));
    const std::unique_ptr<MguGeometry, GeometryFree> geometry(created);
    std::vector<double> point_xy;
    for (const mgu::Point & vertex : vertices.vertices)
    {
        point_xy.push_back(vertex.x);
        point_xy.push_back(vertex.y);
    }
    // the file readers limit the counts to what an int holds
    check_status(mgu_geometry_add_points(geometry.get(), static_cast<int>(vertices.vertices.size()),
                                         point_xy.data()));
    // each segment is a line, so the spacing and its marker apply to it
    for (std::size_t segment = 0; segment < poly.segments.size(); segment++)
    {
        const mgu::Point & first = vertices.vertices[poly.segments[segment][0]];
        const mgu::Point & second = vertices.vertices[poly.segments[segment][1]];
        const double ends[] = {first.x, first.y, second.x, second.y};
        const int marker = poly.segment_markers.empty() ? 0 : poly.segment_markers[segment];
        check_status(mgu_geometry_add_line(geometry.get(), 2, ends, spacing, marker));
    }
    for (const mgu::Point & hole : poly.holes)
    {
        check_status(mgu_geometry_add_hole(geometry.get(), hole.x, hole.y));
    }
    for (const mgu::Region & region : poly.regions)
    {
        check_status(mgu_geometry_add_region(geometry.get(), region.point.x, region.point.y,
                                             region.attribute, region.area_limit));
    }
    // the shapefiles' regions and holes are written to the output's .poly
    // file, as the input's are
    mgu::PolyFile output_poly = poly;
    for (const Shapefile & shapefile : shapefiles)
    {
        const FeaturesHandle features = read_shapefile(shapefile.name, shapefile.values);
        check_status(mgu_geometry_add_features(geometry.get(), features.get(), shapefile.points));
        if (shapefile.points == MGU_VERTICES) continue;
        const FeatureData data = feature_data(features.get());
        for (std::size_t i = 0; i < data.kinds.size(); i++)
        {
            if (data.kinds[i] != MGU_POINT) continue;
            for (int point = data.offsets[i]; point < data.offsets[i + 1]; point++)
            {
                const mgu::Point xy{data.xy[2 * point], data.xy[2 * point + 1]};
                if (shapefile.points == MGU_REGIONS)
                    output_poly.regions.push_back({xy, data.attributes[i], data.area_limits[i]});
                else
                    output_poly.holes.push_back(xy);
            }
        }
    }

    MguMesh * generated = nullptr;
    check_status(mgu_mesh_generate(geometry.get(), maximum_area, minimum_angle, merge_distance,
                                   conforming_delaunay ? 1 : 0, &generated));
    const MeshHandle mesh(generated);
    write_mesh(mesh.get(), output_base, has_poly ? vertices.first_number : 1, output_poly);
    std::cout << output_base << ": " << mesh_summary(mesh.get()) << "\n";
    return EXIT_OK;
}

int run(const std::vector<std::string> & arguments)
{
    if (arguments.empty()) throw UsageError("give a command or an option");
    const std::string & first = arguments[0];
    if (first == "-h" || first == "--help")
    {
        std::cout << USAGE;
        return EXIT_OK;
    }
    if (first == "--version")
    {
        if (arguments.size() > 1) throw UsageError("--version takes no arguments");
        std::cout << "modflow-grid-utils " << mgu_version() << "\n"
                  << "Triangle " << mgu_triangle_version() << " (MODFLOW-ORG/triangle "
                  << mgu_triangle_release() << ")\n";
        return EXIT_OK;
    }
    if (first == "--license")
    {
        if (arguments.size() > 1) throw UsageError("--license takes no arguments");
        std::cout << mgu_license() << "\n" << mgu_triangle_copyright();
        return EXIT_OK;
    }
    const std::vector<std::string> rest(arguments.begin() + 1, arguments.end());
    if (first == "check") return check_command(rest);
    if (first == "generate") return generate_command(rest);
    if (first == "refine") return refine_command(rest);
    if (first == "improve") return improve_command(rest);
    if (first == "dis") return dis_command(rest);
    if (first == "disv") return disv_command(rest);
    if (first == "disu") return disu_command(rest);
    if (first == "quality") return quality_command(rest);
    if (first == "cells") return cells_command(rest);
    if (first == "layer-cells") return layer_cells_command(rest);
    if (!first.empty() && first[0] == '-') throw UsageError(mgu::message("unknown option ", first));
    throw UsageError(mgu::message("unknown command ", first));
}

} // namespace

int main(int argc, char * argv[])
{
    try
    {
        const int status = run(std::vector<std::string>(argv + 1, argv + argc));
        std::cout.flush();
        if (!std::cout) throw mgu::Error("cannot write to standard output");
        return status;
    }
    catch (const UsageError & error)
    {
        std::cerr << PROGRAM << ": " << error.what() << "\n"
                  << "Run '" << PROGRAM << " -h' for help.\n";
        return EXIT_USAGE;
    }
    catch (const std::exception & error)
    {
        std::cerr << PROGRAM << ": error: " << error.what() << "\n";
        return EXIT_ERROR;
    }
    catch (...)
    {
        std::cerr << PROGRAM << ": error: an unknown error occurred\n";
        return EXIT_ERROR;
    }
}
