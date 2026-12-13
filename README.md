<!-- an absolute link, so the logo also shows on PyPI -->
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/MODFLOW-ORG/modflow-grid-utils/main/doc/logo/mgu-logo-white.svg">
  <img src="https://raw.githubusercontent.com/MODFLOW-ORG/modflow-grid-utils/main/doc/logo/mgu-logo.svg" alt="mgu logo" width="300">
</picture>

# modflow-grid-utils

> [!NOTE]
> modflow-grid-utils is in alpha: until version 1.0, its Python module,
> C library, and command may change between minor versions (0.1 to 0.2).

modflow-grid-utils (mgu) builds the grids of MODFLOW 6 and MODFLOW-USG models
from the coverages of a model area: rows and columns, quadtrees, and the
Voronoi, triangular, and hybrid grids of a triangular mesh made with
[Triangle](https://github.com/MODFLOW-ORG/triangle). It finds the cells of
rivers, boundaries, and wells, gives the grid layers, corrects the flow
between cells with ghost nodes, and writes the DIS, DISV, DISU, and GNC
input. It is a C++ library with a C API, called from Python, the `mgu`
command, C, and Fortran.

## Installation

```shell
pip install modflow-grid-utils
```

`pip install modflow-grid-utils[gis]` adds geopandas, to read features from
GIS files. To build the program and library from source, see the
[installation page](https://modflow-grid-utils.readthedocs.io/en/latest/install.html).

## Documentation

The [documentation](https://modflow-grid-utils.readthedocs.io) has
tutorials, the user guide, and the references of the Python module, the
command line, and the C library. [Performance](https://github.com/MODFLOW-ORG/modflow-grid-utils/blob/main/doc/performance.md) gives
the time and memory of large grids.

## License

The code in this repository is released under CC0 1.0 (see [LICENSE](https://github.com/MODFLOW-ORG/modflow-grid-utils/blob/main/LICENSE)).
Triangle, linked into the library, is copyright Jonathan Richard Shewchuk and
may be redistributed only free of charge, with its copyright notices;
distribution as part of a commercial system requires an arrangement with the
author (see `LICENSE-Triangle`). shapelib, also linked in, is used under the
MIT license (`LICENSE-shapelib`). See [the license terms](https://github.com/MODFLOW-ORG/modflow-grid-utils/blob/main/doc/license.md) for
detail.
