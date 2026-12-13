Performance
===========

``pixi run benchmark`` times each step of the library, the Python module, and
the command line, and records its peak memory, on models of about 10,000,
100,000, and 1,000,000 cells (``--quick`` for smaller ones);
``--output`` keeps the results and ``--compare`` prints a later run beside them.
``scripts/benchmark_results.json`` holds the results on an Apple M4 Max with
16 cores and 128 GB, with which these commands, at about 1,000,000 cells,
take, with memory in GB of 2^30 bytes:

+--------------+---------------------------------+-------+-------------+
| Command      | Grid                            | Time  | Peak memory |
+==============+=================================+=======+=============+
| ``generate`` | 2.6 million triangles           | 2.6 s | 0.7 GB      |
+--------------+---------------------------------+-------+-------------+
| ``disv``     | Voronoi grid of 1.3 million     | 3.3 s | 0.8 GB      |
|              | cells                           |       |             |
+--------------+---------------------------------+-------+-------------+
| ``disu -n``  | 2.6 million triangles in 2      | 34 s  | 4.3 GB      |
|              | layers, with ghost nodes        |       |             |
+--------------+---------------------------------+-------+-------------+
| ``dis``      | 1,000 rows and 1,000 columns    | 1.0 s | 0.6 GB      |
+--------------+---------------------------------+-------+-------------+

Time grows about in proportion to the cells (refining a mesh as their 1.1
power), except for improving a mesh, whose sweeps each take time in
proportion to the mesh but which takes more sweeps to settle on a larger
one, up to its limit (``improve -n``, 100 by default). The Python module adds little time to the library's, except in
building the lists FloPy takes (``disu_arguments``, about 1 microsecond a
node) and in ``write_vtk``.
