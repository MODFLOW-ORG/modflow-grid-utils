modflow-grid-utils
==================

modflow-grid-utils (mgu) builds the grids of MODFLOW 6 and MODFLOW-USG models
from the coverages of a model area that a GIS holds: rows and columns, a
quadtree, and the Voronoi, triangular, and hybrid grids of a triangular mesh.
It finds the cells of rivers, boundaries, and wells, gives the grid layers,
corrects the flow between cells with ghost nodes, and writes the input of
the discretization and Ghost-Node Correction packages.

These pages hold the installation, tutorials, short scripts that build each
kind of grid for a small model area, the user guide, converted from the LaTeX
of its PDF, and the references of the Python module, the command line, and
the C library.

Coordinates and features outside the model
------------------------------------------

Every coordinate given to modflow-grid-utils, of features and of the points and
lines mapped to cells, must be in one projected coordinate system in feet or
meters, the length units of the MODFLOW model. Areas, spacings, and the
distances and widths of cell connections are in those units, and coordinates
in degrees, such as WGS 84 latitude and longitude, give a mesh that means
nothing.

A feature outside the model domain is left out with a warning rather than an
error, since a regional GIS layer of wells or rivers often covers more than
the model: ``generate`` warns of each line, hole polygon, ring, and point outside
the polygons or inside a hole, and the mapping functions of a line or
point that meets no cell. A face line or polygon outside the mesh is still an
error.

.. toctree::
   :maxdepth: 2

   install
   generated/tutorials/index
   guide

.. toctree::
   :maxdepth: 2
   :caption: Reference

   python
   commands
   generated/cli
   library
   generated/c_api
   performance
   license
