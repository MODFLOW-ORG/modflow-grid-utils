Installation
============

Python
------

The Python package is on PyPI::

   pip install modflow-grid-utils

It needs Python 3.11 or later and NumPy. Wheels are built for Linux (x86_64
and aarch64), macOS (Apple silicon), and Windows (x86_64); macOS on Intel is
not supported. Reading features from GIS files and GeoDataFrames with
``read_features()`` also needs geopandas::

   pip install modflow-grid-utils[gis]

The package imports as ``mgu``::

   import mgu
   print(mgu.version())

Program and C library
---------------------

The ``mgu`` program and the C library are built from the source with
`pixi <https://pixi.sh>`_, which installs the compilers and Meson from
conda-forge::

   git clone https://github.com/MODFLOW-ORG/modflow-grid-utils
   cd modflow-grid-utils
   pixi run setup
   pixi run build

The program is installed in ``bin/``, the library in ``lib/``, and the
headers in ``include/``.
C, C++, and Fortran (``iso_c_binding``) programs call the library through
``mgu.h``. A source build with pixi includes METIS (the Meson option
``metis``), which ``-M`` and
``balanced_submodels`` need; the PyPI wheels do not (``mgu.has_metis()``).
