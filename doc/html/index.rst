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
of its PDF, and the references of the command line and the C API.

.. toctree::
   :maxdepth: 2

   install
   generated/tutorials/index
   guide
   generated/cli
   generated/c_api
