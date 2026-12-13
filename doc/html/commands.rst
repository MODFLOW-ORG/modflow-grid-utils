Commands
========

.. code:: shell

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

``generate`` takes Triangle's maximum area (``-a``) and minimum angle (``-q``),
a spacing for points added along the segments (``-s``), a distance within
which points are merged (``-m``), conforming Delaunay triangles (``-D``), and
an output base name (``-o``); ``mgu generate -h`` describes them.
It also meshes the features of shapefiles (``-f``), with their points as
regions (``-r``) or holes (``-H``) if given so, and reads ``<base>.poly`` only if
it exists; ``--marker``, ``--feature-spacing``, ``--attribute``, and
``--area-limit`` set the next shapefile's values, each a number or a ``.dbf``
field.

.. code:: shell

   mgu generate -a 40000 -q 30 -D -o valley.1 \
       --marker marker --feature-spacing spacing -f boundary.shp \
       --attribute zone --area-limit area -r regions.shp -f wells.shp valley

.. code:: shell

   mgu generate -a 0.5 -q 30 -s 1 domain   # writes domain.1.*

``generate``, ``refine``, and ``improve`` write ``x.1`` for input ``x``, and ``x.2`` for
``x.1``, as Triangle names its output, unless ``-o`` names it; ``refine`` and
``improve`` also read ``<base>.poly`` and ``<base>.area`` if they exist. A vertex
that improving must not move, such as a well, has marker 1 in the ``.node``
files they write, and a vertex with any nonzero marker in a ``.node`` file they
read is kept in place; no vertex attributes are written. The program exits
with 0 on success, 1 on an error, and 2 on a usage error.

``disv`` writes the Voronoi grid of the mesh in ``<base>.node`` and ``.ele``, which
must be conforming Delaunay (``-D``; with ``-B``, a vertex opposite a boundary
edge at over 90 degrees is first moved onto it, reading ``<base>.poly`` so the
vertices of its segments stay, and a vertex with a nonzero marker in
``<base>.node`` stays too), or its triangles (``-g centroid`` or
``-g circumcenter``), or a hybrid grid (``-g hybrid``, with Voronoi cells for the
vertices of the segments of ``<base>.poly`` with each marker ``-V``, and those
within ``-d`` of them; an error if no segment has a marker ``-V``), with its
layers, as a MODFLOW 6 DISV file, ``<base>.disv``, and each cell's mesh vertex
or triangle and attributes to ``<base>.cells``.
The top (``-t``) and each layer's bottom (``-b``, once for each layer, from the
top down) are a number or a file of values, one for each cell or for each
mesh vertex, interpolated to the cell centers; ``-i`` gives each layer's
IDOMAIN, and ``-m`` a minimum thickness. ``disu`` writes the same layers as a
MODFLOW 6 DISU file, or a MODFLOW-USG DISU file (``-f usg``) that
MODFLOW-USG-Transport also reads, with one steady-state stress period and
each horizontal face's area (width times the mean thickness of its two
cells), and each node's layer and cell to ``<base>.nodes``. With ``-n``,
``disv`` and ``disu`` write the grid's ghost nodes to ``<base>.gnc``, as a
MODFLOW 6 GNC file, or for ``disu -f usg`` as MODFLOW-USG GNC data. The files
apply the correction implicitly, which in MODFLOW 6 needs BICGSTAB; adding
``EXPLICIT`` to a MODFLOW 6 file's OPTIONS block, or setting ``ISYMGNCn`` to 1 in
a MODFLOW-USG file, applies it explicitly instead, usually with more outer
iterations.

.. code:: shell

   mgu disu -t land.txt -b -5 -b clay.txt -b base.txt -m 1 valley.2

With ``--delr`` and ``--delc``, ``disv`` and ``disu`` write a grid of rectangles in
place of a mesh's grid, and ``<base>`` only names the output: each is
``<n>x<w>``, n columns or rows of width w, or a file of the spacing, with the
lower left corner at ``--x-origin`` and ``--y-origin``. ``--domain``, a file of x
and y or a shapefile of one polygon, keeps only the rectangles whose centers
are inside it, so the grid has no inactive cells outside the model;
``--clip <f>`` instead keeps those with over the fraction f of their area
inside, cut to the polygon, which need ghost nodes (``-n``). Each cell's row
and column go to ``<output>.cells``, and a layer file has a value for each cell
or for each rectangle, row by row from the top. ``-g``, ``-V``, ``-d``, ``-B``, ``-s``,
and ``-L`` are for a mesh's grid and are errors with them. ``cells`` (``-p`` and
``-l``), ``layer-cells``, and ``quality`` take the same options.

.. code:: shell

   mgu disv --delr 200x50 --delc 120x50 --x-origin 500000 \
       --y-origin 4100000 --domain basin.shp --clip 0.1 -n -t land.txt -b -50 basin

``dis`` writes the same rows and columns as a MODFLOW 6 DIS file, with
IDOMAIN 0 for the cells centered outside ``--domain`` or in a hole
(``--hole``, or a hole of a domain polygon); ``--clip`` is not for DIS, whose
cells are whole rectangles. With ``--smallest`` and ``--largest`` in place of
``--delr`` and ``--delc``, ``dis``, ``disv``, and ``disu`` grade the spacing from
features: the smallest width over each point of ``--refine-points``,
centered in a cell, and across each segment of the lines and polygons of
``--refine-lines``, the columns it spans where it runs more north and south
and the rows where it runs more east and west, growing by at most
``--growth`` (default 1.2) away from them, over ``--x-length`` and
``--y-length`` from the origin or the box of ``--domain``. With ``-P`` or ``-M``,
each submodel is a DIS file over the rows and columns its cells span, with
IDOMAIN 0 for the cells of other submodels, and the exchanges' cellids are
layer, row, and column; the submodel numbers are padded as for ``disv -P``.

.. code:: shell

   mgu dis --smallest 10 --largest 200 --growth 1.2 \
       --refine-points wells.shp --refine-lines rivers.shp --domain basin.shp \
       --hole quarry.shp -t land.txt -b -50 -b -120 -M 4 basin

``--angle <a>`` turns the rows and columns, or a quadtree's rectangles, a
degrees counterclockwise about the origin (``--x-origin``, ``--y-origin``), as
MODFLOW 6's ANGROT does, to align them with the predominant direction
of flow; the features, ``--domain``, and ``--hole`` stay in map coordinates.
``dis`` writes XORIGIN, YORIGIN, and ANGROT, each submodel's origin its own
lower left corner; ``disv`` and ``disu`` write the turned vertices, with no
ANGROT. With no origin given, a grid graded from ``--domain`` turns about
(0, 0). ``structured_grid()``, ``quadtree_grid()``, and
``quadtree_layer_grids()`` take ``angle`` in Python, and ``mgu_grid_rotate()``
turns a grid's vertices and centers.

.. code:: shell

   mgu dis --delr 60x50 --delc 40x50 --x-origin 500000 --y-origin 4100000 \
       --angle 30 --domain basin.shp -t land.txt -b -50 basin

With ``--quadtree-points``, ``--quadtree-lines``, or ``--quadtree-polygons``, ``disv``
and ``disu`` split each rectangle into four, level by level, where a point is, a
line runs (through it, along a side, or through a corner, not only touching it
at the line's end), or a polygon shares area, to the ``--quadtree-level`` given
before the file, and keep cells that share a face at most one level apart,
splitting the coarser, deepest first, as GRIDGEN does (differences below);
cells are numbered by rectangle, row by row, then NW, NE, SW, and SE within
it, and each cell's level follows its row and column in ``<output>.cells``. The
cells of different levels need ghost nodes (``-n``). ``--domain``, ``--hole``, and
``--clip`` leave out or cut the cells as for rows and columns, before the cells
are balanced, so cells outside the model are not split; a cell in the model
split into parts all centered outside it keeps those the domain's sides run
through. The holes of a polygon that refines the grid are not left unsplit;
the default level is 1. ``mgu_grid_quadtree()``, ``quadtree_grid()`` in Python,
builds the same grid, each cell's attribute its level. With ``--quadtree-layers <first>-<last>`` before quadtree files, ``disu`` refines only those layers, each
layer its own quadtree, as GRIDGEN does: a cell is kept a level from the cells
above and below as well as beside it, and connects to the cells above and
below that share area with it, through that area, with vertical ghost nodes
(``-n``). A range lasts until the next (``all`` for every layer); the cells
``--domain`` or ``--hole`` crosses are split alike in every layer, so the layers
cover the same area; and each layer's cells go to ``<output>.<layer>.cells``.
``mgu_grid_quadtree_layers()``, ``quadtree_layer_grids()`` in Python, builds the
layers' grids, and ``mgu_stacked_layers()``, ``stacked_layers()``, their DISU
layers, as for Voronoi layers.

.. code:: shell

   mgu disv --delr 100x50 --delc 80x50 --quadtree-level 4 \
       --quadtree-points wells.shp --quadtree-level 2 --quadtree-lines rivers.shp \
       --domain basin.shp -n -t land.txt -b -50 basin

Compared with GRIDGEN 1.1.00 (MODFLOW-ORG/gridgen; its report,
`Open-File Report 2014-1109 <https://doi.org/10.3133/ofr20141109>`__,
describes version 1.0), the quadtree has the same cells in the same order
for points, polygons, and lines on one layer; ``test/python/test_gridgen.py``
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
  cuts them to it with ``--clip``, and a feature outside splits nothing.
- smoothing: cells are always kept within one level of their neighbors,
  where GRIDGEN's SMOOTHING options can allow larger differences or turn
  smoothing off.

Otherwise: a line or polygon refines a cell when it runs or shares area
beyond 1e-9 of the cell, where GRIDGEN's line test uses a fixed 1e-10
(``SMALLNUMBER`` in its source), and coordinates within rounding of a cell's
side are put on it; both turn the rows and columns, here with MODFLOW 6's
ANGROT (``--angle``); features come from shapefiles, GeoDataFrames, or lists
of points, not GRIDGEN's definition files; and GRIDGEN's intersection
outputs are replaced by ``cells`` and ``layer-cells``.

``pixi run get-mf6`` downloads MODFLOW 6 into the pixi environment,
``pixi run get-mf6-nightly`` its latest nightly build, which CI runs the
MODFLOW tests with, and ``pixi run get-mfusg`` MODFLOW-USG and
MODFLOW-USG-Transport.

``cells`` prints the cells of the same grid that points contain (``-p``, a file
of x and y or a shapefile), or that a line (``-l``, a file of x and y, or each
line of a shapefile in turn) or the segments of ``<base>.poly`` with a marker
(``-m``) pass through, with where each part starts and its length; cells are
numbered from 1, as in the DISV file. With ``-s``, a part along a face is in
both cells, and a fourth column marks the shared parts.

``layer-cells`` prints the layer, cell, and DISU node of points (``-p``) and
lines (``-l``) given with elevations, each a file of x, y, and z or a
shapefile with z, in the layers ``disv`` and ``disu`` build from the same
options; a line, such as a well screen, is split at each bottom, with the
start and length of each part in three dimensions. A cell that is not active
has node 0, and a point outside the grid or the layers prints 0 0 0.

Each command's options are listed in :doc:`generated/cli`.
