# Plan

The order of work, the dependency on MODFLOW-ORG/triangle, and the decisions
that hold across issues. The issues hold the scope of each step; this file
does not repeat it. Read it before starting an issue or proposing a release,
and update it in the pull request that changes the plan.

## First release (0.1.0)

Every open issue, in this order; each depends only on those before it (see
its `Depends on` lines and comments). Done: #2 (build), #3 (CI), #4 (core
mesh type and property checks), #5 (C API skeleton and ctypes tests), #6
(Triangle files and the command-line program), #11 (generate a mesh from
geometry), #7 (refine), #40 (start the user guide), #42 (a point on an
edge splits it), #8 (improve by moving vertices), #9 (Voronoi and triangle
grids for DISV), #12 (the cells of points, lines, and boundaries), #13
(DISU connection data), #46 (the Python package's wheels), #55 (a
tributary in the guide's example), #50 (features from GeoDataFrames and
shapely geometries in Python), #19 (layers, with DISV and DISU arrays),
#61 (the guide's code beside its sections, with the full listings in an
appendix), #58 (layered DISV and DISU files from the command line), #59
(layers with new elevations), #51 (shapefiles read in the library, with
shapelib), #52 (GeoPackage and FlatGeobuf evaluated; the library reads
neither), #66 (the layer, cell, and node of points and lines with
elevations), #23 (ghost-node correction), #43 (hybrid grid), #44 (a well
centered in a triangle, evaluated and not added), #72 (the guide's example
of a pumping well in a triangle grid and a hybrid grid), #78 (clearer
sentences in the guide), #73 (a point on a face or corner in the cell with
the closest center), #74 (a line along a face in both cells), #75 (lines
and polygons on Voronoi cell faces), #76 (the cell pairs a barrier line
separates, for HFB), #96 (subsection headings in the guide's longer
sections), #97 (coordinates in one projection in feet or meters), #98
(warnings for features outside the model domain and for projected units
other than feet or meters), #99 (warnings for hole polygons that cross the
boundary or each other), #93 (face lines simplified before their vertex
pairs are placed), #94 (a face line that ends on the model boundary), #85
(Voronoi cell centers moved toward their centroids, Lloyd's algorithm),
#114 (which mesh suits which grid), #116 (face lines that meet at a
junction), #119 (face lines checked against their own vertices before
meshing), #121 (Lloyd's algorithm searches for constrained edges only
beside them and keeps the neighbors as edges flip), #109 (a Voronoi grid
of 121 million cells over the CONUS outlines, each step about n log n),
#117 (the MODFLOW tests run in CI with the MODFLOW 6 nightly build), #110
(meshes of separate basins joined into one), #130 (a gallery of grid
options in the user guide), #131 (a face line ending on the boundary at
any length), #128 (meshes joined with the basin divides on cell faces),
#14 (grid quality report), #18 (the grids checked in MODFLOW 6,
MODFLOW-USG, and MODFLOW-USG-Transport), #20 (layers with their own grids,
triangles split to nest or Voronoi grids by overlap), #142 (refinement
where a field changes quickly), #141 (pass-through cells in layers with
their own grids), #143 (structured grids and merged polygon cells), #144
(grids written as GeoJSON and VTK), #146 (the valley refined by the heads
of a model of it and its land surface), #137 (the sweeps of Lloyd's
algorithm on all cores), #151 (basin divides derived from the edges basins
share), #161 (comments and README matched to the code), #158 (tolerances
scaled to the coordinates), #159 (input and output values checked), #160
(command-line and Python error handling), #157 (overlapping triangles
refused by improve), #154 (polygons kept when the merge distance moves
their boundaries), #155 (numbers read with a decimal point in any locale),
#170 (vertices opposite obtuse boundary triangles moved onto the
boundary, for Voronoi grids), #156 (split and layered grids keep their
sources and attributes in Python), #163 (marked lines keep their digitized
direction when Triangle adds most of their vertices). #15 (structured grids, merged
cells, field refinement, and GeoJSON and VTK) was split into #142, #143, and
#144.
Closed without a change: #86 (adding vertices raised the count of obtuse
triangles), #112 (a domain meshed basin by basin in parallel; one mesh is
faster, #110).

1. #105 the whole code reviewed for bugs not yet found, with Fable 5.2
    (reviewed; its findings are #154 to #161 and #163, fixed in the order
    #161, #158, #159, #160, #157, #154, #155, #156, #163; #161, #158,
    #159, #160, #157, #154, #155, #156, and #163 done)
2. #106 all C++ and Python code refactored for clarity and duplicate
    functionality removed, with results bit-for-bit identical to those after
    #105
3. #21 user guide, its structure re-evaluated after #93, #94, and #85
4. #90 the project renamed triangle-mfutils
5. #82 the repository moved to MODFLOW-ORG
6. #22 Read the Docs
7. #24 release notes
8. #80 a package build portable to a conda-forge feedstock
9. #10 release and conda-forge package

## Triangle

- Triangle is built from MODFLOW-ORG/triangle as a static subproject
  (`subprojects/triangle.wrap`), now commit c0eee16 on Triangle's `main`
  (after v1.6.2).
- A Triangle change triangle-utils needs is a pull request to Triangle's
  `main`, with no Triangle release (#10). The wrap then points at that
  commit, through GitHub's archive of it (`archive/<sha>.tar.gz`) with its
  hash.
- One Triangle release is cut just before #10, with every change made
  since 1.6.2, and the wrap moves to its `triangle_source.zip`. Do not run
  that release's workflow again once the wrap uses it: it rebuilds the
  archive, whose hash then changes (Releases in Triangle's `AGENTS.md`).
- Before proposing that release, check every open issue here for what it
  needs from Triangle.
- Changes on Triangle's `main` for triangle-utils:
  - MODFLOW-ORG/triangle#59 (merged in #60, 5cee628): build with icx on
    Windows, with `/fp:strict`; the meshes match the MSVC build.
  - MODFLOW-ORG/triangle#43 (in 1.6.2): the `u` switch's test,
    `triangle_set_unsuitable()`, which refining by maximum angle uses (#7).
  - MODFLOW-ORG/triangle#61 (merged in #62, fd28514): the library keeps
    Triangle's messages (`triangle_messages()`) and can stop printing them
    (`triangle_set_print()`).
  - MODFLOW-ORG/triangle#63 (merged in #64, 7890e27): the exact
    arithmetic no longer reads past the end of an array, which stopped the
    sanitizer tests of #42; results and speed are unchanged.
  - MODFLOW-ORG/triangle#65 (merged in #66, c0eee16): allocations of 4 GB
    or more, from about 30 million input vertices, are no longer cut short,
    which the CONUS grid of #109 needs.

## Decisions

- **Compilers:** gcc 15 from conda-forge on Linux and Windows (the `gcc`
  pixi environment); Homebrew gcc on macOS, since programs the conda-forge
  g++ builds there link the conda-forge libc++ and corrupt `std::string`.
- **Floating point:** the C++ has gridgen's options (`meson.build`):
  `-ffp-contract=off`, and `-fp-model=precise` or `/fp:precise` for icx and
  MSVC. Triangle's C keeps its own, which are stricter (`/fp:strict` for
  icx on Windows), since its exact predicates need them.
- **Triangle's errors:** the core calls Triangle through `run_triangle()`,
  which turns off Triangle's printing and throws its reason, so the C API's
  last error includes it (#5, MODFLOW-ORG/triangle#61).
- **Obtuse triangles:** refinement by maximum angle stops at about 95 to
  100 degrees (#7); moving vertices removes the rest away from the
  boundary (#8). A boundary point where two triangles meet keeps an obtuse
  angle if it has one, since its two angles sum to 180 degrees; removing it
  needs a third triangle there, which only refinement can add.
- **Cells on interior boundaries:** a Voronoi cell on a segment inside the
  mesh, such as a lake's shore, spans both sides, centered on its vertex,
  and takes the attributes of the side with most of its area (#9). Every
  connection stays perpendicular to its face; splitting the cell along the
  segment would need centers off the vertex and a correction, and faces on
  the shore need mirrored points, as in #43.
- **Shapefiles** (#51): shapelib 1.6.3, the OSGeo release of 2026-03-18,
  is vendored unmodified in `src/shapelib/` rather than gridgen's copy,
  which is of 2008 and was converted to C++. The library reads shapefiles
  as the Python module's `read_features()` does with geopandas (#50), and
  `test_features.py` checks that the two give the same features. A file
  name is passed to `fopen` as given, so a name outside the system's code
  page may not open on Windows.
- **GeoPackage and FlatGeobuf** (#52): the library reads neither; a file
  is converted to a shapefile with `ogr2ogr` or read in Python. GeoPackage
  needs SQLite, whose 1.0 MB of code (3.54.1 at `-O1`, macOS arm64) would
  make the library about three times its 550 KB. FlatGeobuf has no C++
  release, so its generated headers would come from a git commit, with the
  flatbuffers headers (Apache-2.0), and ArcGIS Pro writes it only through
  GDAL-based tools or the Data Interoperability extension.
- **Points and lines with elevations** (#66): a point is in the layer whose
  top and bottom bound its z, the upper one on a shared bottom; a layer
  without thickness holds it only where no layer with thickness does. A
  line is split where it crosses a bottom, with lengths in three
  dimensions; a part above the top or below the last bottom is left out,
  and one in a cell that is not active is kept, without a DISU node, for
  the caller to place. z is taken in the model's datum and units.
- **Ghost nodes** (#23): a connection whose centers are not on a line
  normal to its face gets one ghost node, in one of its cells, on the line
  through the other center normal to the face, so its flow is exact for a
  linear head. A ghost node in each cell, on the face's perpendicular
  bisector, is exact too, but MODFLOW 6 6.7.0 did not converge with it on a
  triangle grid of 6,177 cells. The interpolating triangle is the one that
  holds the ghost node with the largest weight of its own cell, which
  changes its row least; the triangle it is farthest inside did not
  converge at 30,660 cells. A triangle grid on centroids of a 10 by 4
  rectangle between fixed heads, at 30,660 cells: no correction misses the
  linear head by 3.4e-3 in 0.9 s, GNC by 1.2e-7 in 1.2 s, and XT3D did not
  converge (9.4e-5 in 0.1 s at 6,177 cells, where GNC took 0.2 s).
- **Hybrid grid** (#43): the given vertices keep their Voronoi cells, and
  a triangle with some of them gives up the part nearest each: with one,
  the corner up to its edges' midpoints; with two, the parts up to its
  circumcenter. The rest of the triangle is one cell, centered on its
  centroid, so each pair of cells shares one straight face. Cutting at the
  circumcenter with one such vertex made two faces at an angle, which
  MODFLOW 6 DISV, building its own connections from shared corners, did not
  take as connect_cells() does: GNC then missed a uniform flow by 6e-3 in
  DISV, and did not converge in DISU. An obtuse triangle's circumcenter is
  outside it, so the vertices of an obtuse triangle with two of the given
  vertices, and of those between an obtuse triangle with three and its
  circumcenter, get Voronoi cells too; the cells' area is checked against
  the mesh's. With ghost nodes, uniform flow through a hybrid grid is exact
  in DISV and DISU.
- **A well centered in a triangle** (#44): not added; the hybrid grid
  (#43) gives a well its own cell center in a triangle grid, as accurately
  and with no limit on the triangles around it, as the guide's example of
  a pumping well shows (#72). An equilateral triangle
  around the well, as a polygon of three points, keeps its shape when
  vertices move, since its corners are on segments, but stays whole only
  where the triangles around it may be larger. In 40 random cases it
  survived every time with an area limit around it of 1.2 times its own
  area; at 1.0, refining by maximum angle split an obtuse neighbor next to
  a side, which split the triangle, every time. Leaving the triangle's own
  area unlimited does not help, since the mesh's maximum area still applies
  there, and a line within one to two sides split it too. A well pumping
  1,000 m3/d from an aquifer with a transmissivity of 100 m2/d, in a circle
  1,000 m in radius held at the Thiem heads, with 10-m triangles near it,
  draws down about 6.7 m nearby; the largest head error from 1.5 to 10
  sides away was 0.040 m with the well centered and ghost nodes (5,374
  cells), 0.11 m without them, and 0.66 m with the well at a triangle
  corner; it was 0.029 m in the hybrid grid with ghost nodes (5,321 cells)
  and 0.047 m in a Voronoi grid of half as many cells. 20-m triangles gave
  the same order.
- **MODFLOW-USG DISU** (#58): the command line writes IVSD 0, so
  MODFLOW-USG takes each connection to a later layer as vertical, and FAHL
  as each face's area, a horizontal face's width times the mean thickness of
  its two cells; MODFLOW-USG divides it by that mean thickness (`FILLGFU`),
  which gives back the width MODFLOW 6 takes. MODFLOW-USG-Transport
  reads the same file (its DISU reader is MODFLOW-USG's), and is `mfusgt` in
  MODFLOW-ORG/executables from release 30.0 (`mfusg_gsi` before). The face
  angles go in the flow package (LPF or BCF, for anisotropy) and, in
  MODFLOW-USG-Transport, in the transport package for dispersion, which
  the command line does not write.
- **Corrections for triangle grids**, in order (#14, #21): a Voronoi grid
  or a triangle grid with circumcenters and no obtuse triangles needs none,
  so a grid with obtuse triangles is first refined by maximum angle (#7)
  and has its vertices moved (#8); then ghost-node correction (#23); then
  XT3D where accuracy matters more than run time. MODFLOW-USG has no XT3D,
  so there the choices end at GNC. `XT3D RHS` is not a cheaper XT3D.

## Release

- **Windows runtime DLLs:** the Windows DLL depends on its compiler's
  runtime DLLs (the Intel build failed to load from Python without them in
  #38), which Python since 3.8 does not look for on `PATH`; the tests load
  it with `winmode=0`. #46 links the runtimes statically in the wheels
  (`b_vscrt=mt`, and `-static-libstdc++` and `-static-libgcc` with gcc), so
  a wheel needs nothing beside it; the release (#10) does the same for its
  archives.
- **PyPI:** #46 builds and tests the wheels in CI but publishes nothing. The
  wheels go to PyPI, as `triangle-utils`, only with the first release
  (#10), from the same tag as the release archives and the conda-forge
  package. #10 also decides how a wheel's Triangle source is made available:
  `NOTICE` gives the wrap's archive URL, and there is no sdist yet. The
  release archives (#10) carry `LICENSE-shapelib` beside `LICENSE` and
  `LICENSE-Triangle`, as the wheels do.
- **Wheel platforms:** Linux (manylinux) x86_64 and aarch64, macOS arm64,
  and Windows x86_64, each an abi3 wheel for CPython 3.11 and later. macOS
  on Intel is not supported (decided in #46): Triangle's CI does not test it.

## User guide

- The guide (`doc/UserGuide/`) grows with the features: each feature's
  pull request adds its section and figures (#40, `AGENTS.md`), so the
  meshes are looked at as each is built. #21 keeps what needs every
  feature: the layered DISU grid, the model checks, and the release notes.

## Open questions

- **Python wrapper:** `python/triangle_utils/` (#40) is a minimal module,
  meshes in and out as NumPy arrays, packaged with the library inside each
  wheel (#46); layers return the arguments of FloPy's DISV and DISU
  packages (#19).
