/* The modflow-grid-utils C API.

   Each function that can fail returns a status code; after a status other
   than MGU_OK, mgu_last_error() gives the reason,
   and mgu_warning() gives the input a call left out, such as a
   feature outside the model domain.
   The version is the API version: before 1.0.0 a minor version may change
   the API incompatibly, and from 1.0.0 on only a major version does.
   Calls may run on several threads at once: the error and warnings are
   the calling thread's, and Triangle, which keeps global state, meshes for
   one call at a time. The library turns off Triangle's printing for the
   whole process. Meshing and Triangle's files use a decimal point whatever
   the C locale.
   Indices are zero based. */

#ifndef MGU_H
#define MGU_H

#include "mgu_version.h"

#ifdef __cplusplus
extern "C"
{
#endif

/* == Status codes == */

/* status codes */
#define MGU_OK 0
/* the input is not valid, or Triangle could not mesh it */
#define MGU_ERROR 1
/* a null pointer, a negative count, or another argument that is not valid */
#define MGU_INVALID_ARGUMENT 2
#define MGU_OUT_OF_MEMORY 3
/* an error in modflow-grid-utils itself */
#define MGU_INTERNAL_ERROR 4

/* == Handles == */

/* A mesh; create it with mgu_mesh_create() and free it with
   mgu_mesh_free(). */
typedef struct MguMesh MguMesh;

/* Geometry to mesh; create it with mgu_geometry_create(), add to
   it, mesh it with mgu_mesh_generate(), and free it with
   mgu_geometry_free(). Points are x and y of each in turn. */
typedef struct MguGeometry MguGeometry;

/* A grid of polygonal cells for MODFLOW 6 DISV, built from a mesh with
   mgu_mesh_voronoi_grid() or mgu_mesh_triangle_grid(); free
   it with mgu_grid_free(). */
typedef struct MguGrid MguGrid;

/* The cells a line or marked segments pass through, with the length in
   each; free it with mgu_cell_lengths_free(). */
typedef struct MguCellLengths MguCellLengths;

/* The pairs of connected cells a line separates, for HFB; free it with
   mgu_cell_pairs_free(). */
typedef struct MguCellPairs MguCellPairs;

/* The faces the cells of a grid share, for MODFLOW DISU; free it with
   mgu_connections_free(). */
typedef struct MguConnections MguConnections;

/* The layers of a grid, with their MODFLOW DISV idomain and DISU data; free
   them with mgu_layers_free(). */
typedef struct MguLayers MguLayers;

/* Layers with their own grids, triangles split to nest or Voronoi grids;
   free with mgu_layer_grids_free(). */
typedef struct MguLayerGrids MguLayerGrids;
/* Layers split into submodels with the exchanges between them; free with
   mgu_submodels_free(). */
typedef struct MguSubmodels MguSubmodels;

/* Features read from a GIS file, one for each part of each shape; free them
   with mgu_features_free(). */
typedef struct MguFeatures MguFeatures;

/* == Feature kinds == */

/* the kind of a feature */
#define MGU_POLYGON 0
#define MGU_HOLE_POLYGON 1
#define MGU_LINE 2
#define MGU_POINT 3

/* what point features add to geometry */
#define MGU_VERTICES 0
#define MGU_REGIONS 1
#define MGU_HOLES 2

/* == Errors, versions, and threads == */

/* The reason for the thread's last status other than MGU_OK, or an empty
   string after a function that returns a status succeeded; valid until the
   thread's next such call. */
const char * mgu_last_error(void);

/* The number of warnings of the thread's last function that returns a
   status. */
int mgu_warning_count(void);

/* A warning of the thread's last function that returns a status, or NULL
   if the index is out of range; valid until the thread's next such call. */
const char * mgu_warning(int index);

/* The library's version, such as "0.1.0" or "0.2.0a1". */
const char * mgu_version(void);

/* The library's version as numbers, without a pre-release suffix, to
   compare with the MGU_VERSION macros of the header a caller was built
   with. */
void mgu_version_numbers(int * major, int * minor, int * patch);

/* Set the threads that improving a mesh uses, 0 for every core (the
   default); the result does not depend on the number. */
int mgu_set_threads(int threads);

/* The threads that improving a mesh uses. */
int mgu_threads(void);

/* Triangle's version, "1.6". */
const char * mgu_triangle_version(void);

/* The version of MODFLOW-ORG/triangle the library was built with; a build
   from a commit after a release reports that release. */
const char * mgu_triangle_release(void);

/* The license of modflow-grid-utils (CC0 1.0), and the MIT license of shapelib,
   which the library contains. */
const char * mgu_license(void);

/* Triangle's copyright notice and terms of use, which a program that
   contains the library must make available to its users. */
const char * mgu_triangle_copyright(void);

/* == Meshes == */

/* Create a mesh from vertex_count vertices (x and y of each in turn) and
   triangle_count triangles (three corners of each in turn,
   counterclockwise); each coordinate must be finite and each triangle must
   have a positive area. The arrays are copied. *mesh is NULL after a
   failure. */
int mgu_mesh_create(int vertex_count, const double * vertex_xy, int triangle_count,
                    const int * triangle_corners, MguMesh ** mesh);

/* Set the neighbors of a mesh's triangle_count triangles (the triangle
   opposite each corner in turn, or -1 for none); each must be the triangle
   across that edge. The array is copied, and the mesh is unchanged after a
   failure. */
int mgu_mesh_set_neighbors(MguMesh * mesh, int triangle_count, const int * neighbors);

/* Set the segments of a mesh: segment_count pairs of vertices, and a marker
   for each if markers is not NULL. The arrays are copied, and the mesh is
   unchanged after a failure. */
int mgu_mesh_set_segments(MguMesh * mesh, int segment_count, const int * ends, const int * markers);

/* Set the attributes of a mesh's triangle_count triangles, attribute_count of
   each in turn, such as a region's. The array is copied, and the mesh is
   unchanged after a failure. */
int mgu_mesh_set_triangle_attributes(MguMesh * mesh, int triangle_count, int attribute_count,
                                     const double * attributes);

/* Set an area limit for each of a mesh's triangle_count triangles, for
   mgu_mesh_refine(); a limit that is not positive is no limit.
   The array is copied, and the mesh is unchanged after a failure. */
int mgu_mesh_set_area_limits(MguMesh * mesh, int triangle_count, const double * area_limits);

/* Set the vertices of a mesh that improving must not move, besides those on
   segments and the boundary, such as wells; a generated mesh has its point
   features and ring centers. The array is copied, and the mesh is unchanged
   after a failure. */
int mgu_mesh_set_fixed_vertices(MguMesh * mesh, int fixed_count, const int * fixed_vertices);

/* Free a mesh; NULL is ignored. */
void mgu_mesh_free(MguMesh * mesh);

/* The number of vertices and triangles of a mesh; unchanged after a
   failure. */
int mgu_mesh_counts(const MguMesh * mesh, int * vertex_count, int * triangle_count);

/* The mesh's vertices, x and y of each in turn; vertex_count must be the
   mesh's. */
int mgu_mesh_vertices(const MguMesh * mesh, int vertex_count, double * vertex_xy);

/* The mesh's triangles, three corners of each in turn, counterclockwise. */
int mgu_mesh_triangles(const MguMesh * mesh, int triangle_count, int * triangle_corners);

/* The number of attributes of each triangle: 1 for a generated mesh with
   regions, the region's attribute, or 0. */
int mgu_mesh_triangle_attribute_count(const MguMesh * mesh, int * attribute_count);

/* The triangles' attributes, attribute_count of each in turn; value_count is
   the attribute count times the triangle count. */
int mgu_mesh_triangle_attributes(const MguMesh * mesh, int value_count, double * attributes);

/* The mesh's neighbors (the triangle opposite each corner in turn, or -1);
   an error if the mesh has none. */
int mgu_mesh_neighbors(const MguMesh * mesh, int triangle_count, int * neighbors);

/* The number of the mesh's segments. */
int mgu_mesh_segment_count(const MguMesh * mesh, int * segment_count);

/* The mesh's segments, two ends of each in turn, and the marker of each, if
   markers is not NULL. */
int mgu_mesh_segments(const MguMesh * mesh, int segment_count, int * ends, int * markers);

/* == Geometry to mesh == */

/* Create empty geometry; *geometry is NULL after a failure. */
int mgu_geometry_create(MguGeometry ** geometry);

/* Free geometry; NULL is ignored. */
void mgu_geometry_free(MguGeometry * geometry);

/* Add a polygon of point_count points, a boundary or an internal boundary
   the mesh follows. Points are added along it so none is farther than
   spacing from the next, unless spacing is not positive; its segments get
   the marker. */
int mgu_geometry_add_polygon(MguGeometry * geometry, int point_count, const double * point_xy,
                             double spacing, int marker);

/* Add a polygon whose inside is not meshed, as for
   mgu_geometry_add_polygon(). */
int mgu_geometry_add_hole_polygon(MguGeometry * geometry, int point_count, const double * point_xy,
                                  double spacing, int marker);

/* Add an open line the mesh follows, such as a river, as for
   mgu_geometry_add_polygon(). */
int mgu_geometry_add_line(MguGeometry * geometry, int point_count, const double * point_xy,
                          double spacing, int marker);

/* Add an open line that the faces of a Voronoi grid of the mesh follow, such
   as a fault for HFB, from vertex pairs mirrored across it about spacing
   apart, which must be positive; it is not a segment, and the free
   vertices near it are removed after meshing. Points are dropped, with a
   warning, where a segment is too short for its corners. An end on the
   model boundary meets it at a right angle, turning with a warning if it
   comes at a slant, and its faces run to the edge. */
int mgu_geometry_add_face_line(MguGeometry * geometry, int point_count, const double * point_xy,
                               double spacing);

/* Add a polygon that the faces of a Voronoi grid of the mesh follow, such as
   a lake's shore or a zone, so each cell is wholly inside or outside it, as
   for mgu_geometry_add_face_line(). */
int mgu_geometry_add_face_polygon(MguGeometry * geometry, int point_count, const double * point_xy,
                                  double spacing);

/* Add a point inside a hole bounded by the polygons. */
int mgu_geometry_add_hole(MguGeometry * geometry, double x, double y);

/* Add a region by a point inside it: its triangles get the attribute and
   are at most area_limit in area, or have no limit if it is not positive.
   A region spreads only up to segments, so a line across a polygon needs a
   region on each side; so does a ring's region. */
int mgu_geometry_add_region(MguGeometry * geometry, double x, double y, double attribute,
                            double area_limit);

/* Add point_count points the mesh includes as vertices. */
int mgu_geometry_add_points(MguGeometry * geometry, int point_count, const double * point_xy);

/* Add a ring of finer triangles around a point, such as a well: a vertex at
   (x, y), a polygon of point_count points at the radius with the marker,
   and a region inside it and the domain, even with the center on the
   boundary, with the attribute and area limit. */
int mgu_geometry_add_ring(MguGeometry * geometry, double x, double y, double radius,
                          int point_count, double attribute, double area_limit, int marker);

/* Add the features of other geometry, such as a basin's from
   mgu_basin_geometries(). */
int mgu_geometry_add_geometry(MguGeometry * geometry, const MguGeometry * other);

/* The geometry of each basin, to mesh with MGU_NO_BOUNDARY_POINTS and join so
   the divides lie on the faces of a Voronoi grid. Basin i is the polygon of
   points basin_offsets[i] up to basin_offsets[i + 1] of basin_xy, with
   basin_markers[i]; divide j is the open line of points divide_offsets[j] up
   to divide_offsets[j + 1] of divide_xy, with the spacing of its vertex pairs.
   The basins cover one polygon without holes and share their common edges
   point for point, and the divides run along the edges two basins share at
   least two spacings from each other, or it is an error. The cells along a
   divide are built in the lowest-numbered basin beside it. The outer boundary
   has points only at the smallest divide spacing, so the basins are meshed
   with a maximum area and minimum angle triangles of that spacing can meet;
   finer triangles leave those along the boundary larger than the maximum area
   and those beside them with smaller angles. geometries has basin_count
   handles, each freed with mgu_geometry_free(); geometries[0..basin_count) are
   NULL after a failure. */
int mgu_basin_geometries(int basin_count, const int * basin_offsets, const double * basin_xy,
                         const int * basin_markers, int divide_count, const int * divide_offsets,
                         const double * divide_xy, const double * divide_spacings,
                         MguGeometry ** geometries);

/* The geometry of each basin as mgu_basin_geometries() gives it,
   with the divides the runs of edges two basins share, each from a junction
   or the outer boundary to the next, with vertex pairs spacing apart. */
int mgu_basin_geometries_shared_edges(int basin_count, const int * basin_offsets,
                                      const double * basin_xy, const int * basin_markers,
                                      double spacing, MguGeometry ** geometries);

/* == Features from GIS files == */

/* Read the features of a shapefile (.shp, .shx, and .dbf), named with or
   without .shp: a feature for each part of its points, lines, and polygons,
   in their multi-part and Z and M forms, and multipatch rings, in the order
   of its shapes, with a polygon's holes as hole polygons and every polygon
   counterclockwise. Null and empty shapes are skipped. Each value is read
   from the .dbf field named, or is the number given if the field name is
   NULL or ""; a field of integers, decimals, or text that is a number can
   be read if each value is wholly a number, and a marker must be a whole
   number in the range of int. Coordinates must be
   projected in feet or meters, and are taken as given without a .prj file.
   A warning if the .prj file gives a projected unit other than feet or
   meters. An error if it gives a geographic coordinate system, a file
   cannot be read, a field is not found, is not a number, or has no value in
   a row with a shape, or a multipatch has triangles; multipatch rings that
   follow no first ring are read as polygons.
   *features is NULL after a failure. */
int mgu_shapefile_read(const char * name, const char * marker_field, int marker,
                       const char * spacing_field, double spacing, const char * attribute_field,
                       double attribute, const char * area_limit_field, double area_limit,
                       MguFeatures ** features);

/* Free features; NULL is ignored. */
void mgu_features_free(MguFeatures * features);

/* The number of features and of their points. */
int mgu_features_count(const MguFeatures * features, int * feature_count, int * point_count);

/* The points of feature i are offsets[i] up to offsets[i + 1] of point_xy,
   so offsets has feature_count + 1 values. For each feature: its kind
   (MGU_POLYGON, MGU_HOLE_POLYGON, MGU_LINE,
   or MGU_POINT), the row of the shape it came from, and its
   marker, spacing, attribute, and area limit. Points and lines can be given
   to the mapping functions, such as mgu_grid_cells_along_line(). */
int mgu_features(const MguFeatures * features, int feature_count, int * kinds, int * rows,
                 int * offsets, int point_count, double * point_xy, int * markers,
                 double * spacings, double * attributes, double * area_limits);

/* For each feature, whether its shape has elevations (has_z, 1 or 0), and
   the elevation of each point, 0 for a feature without them; the counts and
   order are those of mgu_features(). Points and lines with
   elevations can be given to mgu_layers_cells_at_points() and
   mgu_layers_cells_along_line(). */
int mgu_features_elevations(const MguFeatures * features, int feature_count, int * has_z,
                            int point_count, double * point_z);

/* Add features to geometry: polygons, hole polygons, and lines with their
   spacing and marker, and points as vertices (MGU_VERTICES),
   regions with their attribute and area limit (MGU_REGIONS), or
   holes (MGU_HOLES). */
int mgu_geometry_add_features(MguGeometry * geometry, const MguFeatures * features, int points);

/* == Generating, refining, joining, and improving meshes == */

/* options of mgu_mesh_generate(): every triangle Delaunay, as a Voronoi
   grid needs, and no point added on the boundary */
#define MGU_CONFORMING_DELAUNAY 1
#define MGU_NO_BOUNDARY_POINTS 2

/* Mesh the geometry. Triangles are at most maximum_area in area and have no
   angle under minimum_angle degrees (at most 34), each with no limit if 0;
   points closer than merge_distance, or than 1e-12 of the largest
   coordinate if that is larger, are merged, and a point that close to a
   segment splits it. conforming_delaunay is 0, or
   MGU_CONFORMING_DELAUNAY for every triangle to be Delaunay, as a
   Voronoi grid needs, plus MGU_NO_BOUNDARY_POINTS for no point to
   be added on the boundary, which must then be split as finely as the
   triangles need; other values are an error. The mesh covers the polygons
   (or what the segments enclose, without polygons), less everything inside
   a hole polygon, and has only the vertices its triangles use. Where
   segments repeat, including the pieces of split segments, the first one's
   marker is kept, and segments with marker 0 on the mesh's boundary get
   marker 1, as Triangle gives them. The mesh has neighbors and segments. A
   warning for each line, hole polygon, ring, and point the mesh leaves out,
   outside the polygons or inside a hole, for hole polygons that cross the
   boundary or each other or lie inside one another, and for each face line
   or polygon simplified. *mesh is NULL after a failure. */
int mgu_mesh_generate(const MguGeometry * geometry, double maximum_area, double minimum_angle,
                      double merge_distance, int conforming_delaunay, MguMesh ** mesh);

/* The area limit of each of a mesh's triangle_count triangles that keeps
   the change of a field, given at each of its vertex_count vertices and
   linear across each triangle, to at most change: the area of an
   equilateral triangle across which the field changes by change, no smaller
   than minimum_area, and no larger than the mesh's own limit; a triangle
   where the field is flat keeps its own limit, 0 for none. Give the limits
   to mgu_mesh_set_area_limits() and refine, as for heads from a
   model run, so the mesh is finer where they change fastest. An error if a
   value is not finite, change is not over 0, or minimum_area is negative. */
int mgu_mesh_field_area_limits(const MguMesh * mesh, int vertex_count, const double * values,
                               double change, double minimum_area, int triangle_count,
                               double * area_limits);

/* Refine a mesh by its area limits, maximum_area, minimum_angle (at most 34),
   and maximum_angle (over 60 and under 180), each none if 0, keeping its
   boundary and segments, which must be edges of triangles that do not overlap;
   its area limits are used but not kept, and segments of marker 0 on the
   boundary get marker 1. At most maximum_angle_splits triangles are flagged
   for the maximum angle. conforming_delaunay is 0 or MGU_CONFORMING_DELAUNAY;
   another value is an error. *refined is NULL after a failure. */
int mgu_mesh_refine(const MguMesh * mesh, double maximum_area, double minimum_angle,
                    double maximum_angle, int maximum_angle_splits, int conforming_delaunay,
                    MguMesh ** refined);

/* The number of a mesh's triangles with an angle over limit degrees. */
int mgu_mesh_count_angles_over(const MguMesh * mesh, double limit, int * count);

/* The number of a mesh's fixed vertices. */
int mgu_mesh_fixed_vertex_count(const MguMesh * mesh, int * fixed_count);

/* The mesh's fixed vertices; fixed_count must be the mesh's. */
int mgu_mesh_fixed_vertices(const MguMesh * mesh, int fixed_count, int * fixed_vertices);

/* Set the mesh's segments as given, segment_count pairs of vertices in
   ends, each from the vertex it was digitized from to the one it runs to,
   as mgu_mesh_generate() records them before Triangle splits
   them; a chain of marked segments runs the way most of these on it do. A
   created mesh has none, and its vertex numbers decide. */
int mgu_mesh_set_input_segments(MguMesh * mesh, int segment_count, const int * ends);

/* The number of the mesh's input segments. */
int mgu_mesh_input_segment_count(const MguMesh * mesh, int * segment_count);

/* The mesh's input segments, two vertices each; segment_count must be the
   mesh's. */
int mgu_mesh_input_segments(const MguMesh * mesh, int segment_count, int * ends);

/* Join mesh_count meshes into one, a vertex of one within merge_distance of
   a vertex of another becoming one vertex; a seam's segment is kept once.
   The meshes must have the same number of triangle attributes, a seam the
   same vertices on both sides, and the joined mesh must be Delaunay. A
   merged vertex keeps the first nonzero marker. A boundary vertex within
   merge_distance of another boundary edge, as across a narrow channel, is
   taken as a seam. An error if two vertices of one mesh would merge or the
   meshes overlap along an edge. *joined is NULL after a failure. */
int mgu_mesh_join(int mesh_count, const MguMesh * const * meshes, double merge_distance,
                  MguMesh ** joined);

/* Smoothing for mgu_mesh_improve(): toward the average of a
   vertex's neighbors, of its triangles' centroids weighted by area, or the
   damping fraction of the way to its Voronoi cell's centroid (Lloyd's
   algorithm). Add
   MGU_FIX_NEIGHBORS to also fix the neighbors of fixed vertices,
   such as wells. */
#define MGU_LAPLACIAN 0
#define MGU_CENTROIDAL 1
#define MGU_VORONOI 2
#define MGU_FIX_NEIGHBORS 256

/* Improve a mesh by moving the vertices that are not fixed and flipping edges
   that are not segments: a move is kept only where no triangle inverts, no
   angle falls below minimum_angle degrees (up to 60, or the mesh's own
   smallest angle if 0, so it does not decrease), no triangle exceeds its
   area limit, and the worst angle around the vertex improves, toward
   maximum_angle degrees (over 60 and under 180; 90 puts every circumcenter
   inside its triangle), or the smallest angle only if it is 0. A
   minimum_angle below the mesh's trades smaller angles for fewer over
   maximum_angle. Voronoi smoothing moves a vertex damping (over 0, up to 1)
   of the way to its centroid in a sweep; other smoothings ignore damping.
   Sweeps stop after iterations, or when no vertex moves farther than
   tolerance times the mean edge length, or, for Voronoi
   smoothing, when the mean centroid offset of the vertices that move is at
   most tolerance; a Voronoi move does not widen the angle it subtends
   over a nearby boundary edge or segment past 90 degrees. A boundary point
   where two triangles meet keeps an obtuse angle if it has one, since its two
   angles sum to 180 degrees; mgu_mesh_count_angles_over() tells
   what is left. The triangles must not overlap. *improved is NULL after a
   failure. */
int mgu_mesh_improve(const MguMesh * mesh, int smoothing, double maximum_angle,
                     double minimum_angle, int iterations, double tolerance, double damping,
                     MguMesh ** improved);

/* The mesh with each free vertex opposite a boundary edge at over 90
   degrees moved onto the edge, at the foot of its perpendicular, and its
   flattened triangle removed, repeated until no angle opposite the boundary
   is over 90 degrees, with edges flipped to stay Delaunay. The vertex's
   Voronoi cell is then centered on the boundary, as a boundary condition
   there needs, and no circumcenter is beyond it. The vertices keep their
   numbers; one on a boundary segment splits it and takes its marker. It is
   an error if such a vertex is on a segment, fixed, or already on the
   boundary. Edges flip to stay Delaunay even where a triangle then exceeds
   its area limit. *moved is NULL after a failure. */
int mgu_mesh_move_to_boundary(const MguMesh * mesh, MguMesh ** moved);

/* The mean and largest distance from a vertex inside a mesh to the centroid
   of its Voronoi cell, divided by the square root of the cell's area; 0
   with no vertex inside. The mesh should be conforming Delaunay. */
int mgu_mesh_centroid_offsets(const MguMesh * mesh, double * mean, double * largest);

/* Whether each vertex of the mesh is on a segment with one of marker_count
   markers, or within distance of one: 1 or 0 in is_feature, which has
   vertex_count values, the mesh's vertex count. */
int mgu_mesh_feature_vertices(const MguMesh * mesh, int marker_count, const int * markers,
                              double distance, int vertex_count, int * is_feature);

/* == Grids of a mesh == */

/* The Voronoi grid of a mesh: a cell around each vertex, centered on it, with
   corners at the circumcenters of the vertex's triangles, closed on the
   boundary by the midpoints of its edges, and by its vertices where it
   turns, so a boundary cell's center is on its edge and the cell is not
   convex where the boundary turns inward, as at a hole's corner. A cell on
   a segment inside the mesh, such as a lake's shore, spans both sides and
   takes the attributes of the side with most of its area. The mesh must be
   conforming Delaunay (Triangle's D switch), so each circumcenter is in the
   mesh. *grid is NULL after a failure. */
int mgu_mesh_voronoi_grid(const MguMesh * mesh, MguGrid ** grid);

/* Centers for mgu_mesh_triangle_grid(): each triangle's centroid,
   or its circumcenter, which joins neighbors perpendicular to their shared
   edge but lies outside an obtuse triangle. */
#define MGU_CENTROID 0
#define MGU_CIRCUMCENTER 1

/* A grid whose cells are the mesh's triangles, with their attributes.
   *grid is NULL after a failure. */
int mgu_mesh_triangle_grid(const MguMesh * mesh, int center, MguGrid ** grid);

/* A grid with the Voronoi cells, as mgu_mesh_voronoi_grid() makes
   them, of vertex_count vertices of the mesh, such as those of rivers and
   wells, and the triangles as cells elsewhere, centered as for
   mgu_mesh_triangle_grid(). A triangle with some of the
   vertices but not all is one cell, the part their cells leave, centered on
   its centroid: one vertex's cell takes the corner up to its edges'
   midpoints, and two vertices' cells meet at the circumcenter. Each pair
   of cells shares one straight face; the connections of these cells are the
   ones that need ghost nodes, and, with circumcenters, the only ones. An
   obtuse triangle's circumcenter is outside it, so the vertices of an
   obtuse triangle with two of them, and of the triangles between an obtuse
   triangle with all of them and its circumcenter, get Voronoi cells too
   (mgu_grid_vertex_cells() tells which). The mesh must be
   conforming Delaunay. *grid is NULL after a failure. */
int mgu_mesh_hybrid_grid(const MguMesh * mesh, int vertex_count, const int * vertices, int center,
                         MguGrid ** grid);

/* == Grids == */

/* Free a grid; NULL is ignored. */
void mgu_grid_free(MguGrid * grid);

/* The number of vertices and cells of a grid, and the number of corners of
   all its cells; unchanged after a failure. */
int mgu_grid_counts(const MguGrid * grid, int * vertex_count, int * cell_count, int * corner_count);

/* The grid's vertices, x and y of each in turn; each is listed once. */
int mgu_grid_vertices(const MguGrid * grid, int vertex_count, double * vertex_xy);

/* The corners of each cell, clockwise as DISV lists them: those of cell i
   are corners[corner_offsets[i]] up to corners[corner_offsets[i + 1]], so
   corner_offsets has cell_count + 1 values. */
int mgu_grid_cells(const MguGrid * grid, int cell_count, int * corner_offsets, int corner_count,
                   int * corners);

/* The center of each cell, x and y in turn. */
int mgu_grid_centers(const MguGrid * grid, int cell_count, double * center_xy);

/* The mesh vertex (Voronoi grid) or triangle (triangle grid) of each cell;
   a hybrid grid has both, as mgu_grid_vertex_cells() tells. */
int mgu_grid_sources(const MguGrid * grid, int cell_count, int * sources);

/* Whether each cell is around a mesh vertex (1), whose number its source is,
   or from a triangle (0); 0 for a grid made from arrays. */
int mgu_grid_vertex_cells(const MguGrid * grid, int cell_count, int * vertex_cells);

/* The number of attributes of each cell, as of the mesh's triangles. */
int mgu_grid_attribute_count(const MguGrid * grid, int * attribute_count);

/* The cells' attributes, attribute_count of each in turn; value_count is the
   attribute count times the cell count. */
int mgu_grid_attributes(const MguGrid * grid, int value_count, double * attributes);

/* == Making grids: rows and columns, quadtrees, and merged grids == */

/* A grid from its vertices, x and y of each in turn, its cells' corners
   (those of cell i are corners[corner_offsets[i]] up to
   corners[corner_offsets[i + 1]]), and its centers, such as a grid read back
   from a caller's arrays; its sources are -1 and it has no attributes until
   set (mgu_grid_set_sources()). Cells may be in
   either direction, and are kept clockwise. *grid is NULL after a
   failure. */
int mgu_grid_create(int vertex_count, const double * vertex_xy, int cell_count,
                    const int * corner_offsets, int corner_count, const int * corners,
                    const double * center_xy, MguGrid ** grid);

/* The grid of the rectangles of DIS column widths (delr) and row widths
   (delc), numbered row by row from the top, as 1, 2, or 4 cells each
   (parts), the lower left corner at the origin. An error if a width is not
   finite and positive. *grid is NULL after a failure. */
int mgu_grid_structured(int column_count, const double * delr, int row_count, const double * delc,
                        double x_origin, double y_origin, int parts, MguGrid ** grid);

/* The rectangles of DIS column and row widths, as
   mgu_grid_structured() numbers them, in a domain of
   polygon_count polygons (the points of polygon i are xy[2 * offsets[i]]
   up to xy[2 * offsets[i + 1]], x and y of each in turn), each a hole where
   holes[i] is not 0 (none if holes is NULL): those whose center is inside a
   polygon and not in a hole, or with clip not 0, those with over
   minimum_fraction of their area so, cut to it. Each cell's source is its
   rectangle. Overlapping polygons and holes count as their union; a cut
   cell's neighbors take its new corners. An error, when clipping, if a
   rectangle is left in pieces, two polygons cross it, or a hole is inside
   it. *grid is NULL after a failure. */
int mgu_grid_structured_domain(int column_count, const double * delr, int row_count,
                               const double * delc, double x_origin, double y_origin,
                               int polygon_count, const int * offsets, const double * xy,
                               const int * holes, int clip, double minimum_fraction,
                               MguGrid ** grid);

/* Feature kinds of mgu_grid_quadtree() */
#define MGU_QUADTREE_POINT 0
#define MGU_QUADTREE_LINE 1
#define MGU_QUADTREE_POLYGON 2

/* The quadtree grid of the rectangles of DIS column and row widths, each
   split into four, level by level, where each of feature_count features is,
   to its level (kinds[i], levels[i], and the points of feature i
   feature_xy[2 * feature_offsets[i]] up to feature_xy[2 * feature_offsets[i
   + 1]]), cells sharing a face at most one level apart, in a domain as
   mgu_grid_structured_domain() keeps them, or all if
   polygon_count is 0. Each cell's source is its rectangle and its
   attribute its level; a cell in the domain split into parts all centered
   outside it keeps those the domain's sides run through. *grid is NULL
   after a failure. */
int mgu_grid_quadtree(int column_count, const double * delr, int row_count, const double * delc,
                      double x_origin, double y_origin, int feature_count, const int * kinds,
                      const int * levels, const int * feature_offsets, const double * feature_xy,
                      int polygon_count, const int * offsets, const double * xy, const int * holes,
                      int clip, double minimum_fraction, MguGrid ** grid);

/* The quadtree grids of layer_count layers of the same rectangles, as
   mgu_grid_quadtree() builds one, feature i splitting the cells
   of layer feature_layers[i], cells sharing a face in a layer or with the
   layers above and below at most one level apart; grids gets a grid for
   each layer, to free each. On a failure every grids[i] is NULL. */
int mgu_grid_quadtree_layers(int column_count, const double * delr, int row_count,
                             const double * delc, double x_origin, double y_origin, int layer_count,
                             int feature_count, const int * feature_layers, const int * kinds,
                             const int * levels, const int * feature_offsets,
                             const double * feature_xy, int polygon_count, const int * offsets,
                             const double * xy, const int * holes, int clip,
                             double minimum_fraction, MguGrid ** grids);

/* The spacing of DIS columns or rows from start to end, graded from the
   smallest width over each of feature_count features, from lows[i] to highs[i]
   (a point where they are equal), growing by at most growth (over 1) away from
   them up to largest where the room between them allows; where it does not,
   neighbors may differ by more than growth, and a width may fall just outside
   smallest or largest. *width_count is the number of widths, and widths, if
   not NULL, gets them, given room for capacity. */
int mgu_graded_spacing(double start, double end, int feature_count, const double * lows,
                       const double * highs, double smallest, double growth, double largest,
                       int capacity, double * widths, int * width_count);

/* One grid of the cells of grid_count grids, a vertex on another cell's
   side becoming its corner, with attributes only if every grid has as many.
   *merged is NULL after a failure. */
int mgu_grids_merge(int grid_count, const MguGrid * const * grids, double tolerance,
                    MguGrid ** merged);

/* Set whether each cell is around a mesh vertex, 1, as a Voronoi grid's
   cells are, or from a triangle, 0, as mgu_grid_vertex_cells()
   gives them; values are 0 or 1. */
int mgu_grid_set_vertex_cells(MguGrid * grid, int cell_count, const int * vertex_cells);

/* Set the mesh vertex or triangle of each cell, as
   mgu_grid_sources() gives them, or -1 for none; a grid made by
   mgu_grid_create() has -1 for every cell. */
int mgu_grid_set_sources(MguGrid * grid, int cell_count, const int * sources);

/* Set attribute_count attributes of each cell, as
   mgu_grid_attributes() gives them; value_count is the attribute
   count times the cell count. */
int mgu_grid_set_attributes(MguGrid * grid, int attribute_count, int value_count,
                            const double * attributes);

/* Turn a grid's vertices and centers angle degrees counterclockwise about
   (x_origin, y_origin), as MODFLOW 6's ANGROT turns a grid about XORIGIN
   and YORIGIN. */
int mgu_grid_rotate(MguGrid * grid, double x_origin, double y_origin, double angle);

/* == Writing grids == */

/* Write a grid's cells to a GeoJSON file of polygons, for a GIS, each with
   its cell number from 1, its center, its attributes, and value_count named
   values, names[k] taking values[k * cell_count + cell], none named cell,
   x, y, or attribute1 to attribute for a grid with N attributes; a value
   that is not finite is null. The path is UTF-8, and the file is written as
   path.partial and renamed. */
int mgu_grid_write_geojson(const MguGrid * grid, const char * path, int value_count,
                           const char * const * names, int values_size, const double * values);

/* Write prisms to a VTK unstructured grid file (.vtu) of polyhedra, for
   viewing in 3D: cell_count polygons of the vertices, in either direction,
   as mgu_grid_create() takes cells, each between its top and
   bottom, with value_count named values as for
   mgu_grid_write_geojson(), each finite, since VTK's ASCII reader
   reads no nan or inf. The path is UTF-8, and the file is written as
   path.partial and renamed. */
int mgu_write_vtk(const char * path, int vertex_count, const double * vertex_xy, int cell_count,
                  const int * corner_offsets, int corner_count, const int * corners,
                  const double * top, const double * bottom, int value_count,
                  const char * const * names, int values_size, const double * values);

/* Write the grid and its layers to a MODFLOW 6 DISV file: top has a value
   for each cell, and bottoms and idomain one for each cell of each layer,
   layer by layer; a NULL idomain is all active. The path is UTF-8. The file
   is written as path.partial and renamed, so an error leaves an existing file
   as it was. */
int mgu_grid_write_disv(const MguGrid * grid, const char * path, int layer_count,
                        const double * top, const double * bottoms, const int * idomain);

/* == Cells of wells, streams, and barriers == */

/* The cells along a line of point_count points, such as a river for SFR
   reaches or RIV, in order, with the length of line in each; a cell the line
   enters twice appears twice, a part along a face is in the cell on the line's
   left, or on its right where none is on the left, and parts outside the grid
   are left out, with a warning if no part is left. *cell_lengths is NULL after
   a failure. */
int mgu_grid_cells_along_line(const MguGrid * grid, int point_count, const double * point_xy,
                              MguCellLengths ** cell_lengths);

/* The cells on the mesh's segments with a marker, such as a boundary for GHB
   or CHD, each once, in order of where they first meet the segments, with the
   length of segment in each; a segment along a face two cells share is in only
   one of them; an error if no segment has the marker. *cell_lengths is NULL
   after a failure. */
int mgu_grid_cells_on_segments(const MguGrid * grid, const MguMesh * mesh, int marker,
                               MguCellLengths ** cell_lengths);

/* As mgu_grid_cells_along_line(), but where both_sides is nonzero a part
   along a face two cells share is in both, the left first, each with the
   part's length and marked shared, so a RIV, DRN, or GHB can be given to both
   cells. */
int mgu_grid_cells_along_line_both_sides(const MguGrid * grid, int point_count,
                                         const double * point_xy, int both_sides,
                                         MguCellLengths ** cell_lengths);

/* As mgu_grid_cells_on_segments(), but where both_sides is nonzero a
   segment along a face two cells share is in both, marked shared; a cell
   then appears once for its shared length and once for the rest. */
int mgu_grid_cells_on_segments_both_sides(const MguGrid * grid, const MguMesh * mesh, int marker,
                                          int both_sides, MguCellLengths ** cell_lengths);

/* The cell containing each of point_count points, such as WEL or MAW wells, or
   -1 outside the grid, with a warning; a point on a face or corner is in the
   cell there with the closest center, the lowest-numbered on a tie. cells has
   point_count values. */
int mgu_grid_cells_at_points(const MguGrid * grid, int point_count, const double * point_xy,
                             int * cells);

/* The pairs of connected cells on opposite sides of a line of point_count
   points of x and y, such as a fault for HFB: those whose connection, the
   segment between their centers, crosses it an odd number of times, each
   once, in order along the line, the cell on the line's left, where it
   crosses nearest that cell, first; an open line's end on the grid's edge, at
   a corner both cells share that their connection passes through, as in a
   Voronoi grid, separates them. A line that ends on its first
   point is closed. An error if the line runs along a connection or through the center
   of a cell with a connection it meets, or the grid's cells cannot be
   connected. *cell_pairs is NULL after a failure. */
int mgu_grid_barrier_pairs(const MguGrid * grid, int point_count, const double * point_xy,
                           MguCellPairs ** cell_pairs);

/* Free cell pairs; NULL is ignored. */
void mgu_cell_pairs_free(MguCellPairs * cell_pairs);

/* The number of cell pairs. */
int mgu_cell_pairs_count(const MguCellPairs * cell_pairs, int * count);

/* The cell on the line's left and the one on its right of each pair, and
   where the line first crosses their connection; count must be the number
   of cell pairs. */
int mgu_cell_pairs(const MguCellPairs * cell_pairs, int count, int * left, int * right,
                   double * starts);

/* Free cell lengths; NULL is ignored. */
void mgu_cell_lengths_free(MguCellLengths * cell_lengths);

/* The number of cell lengths. */
int mgu_cell_lengths_count(const MguCellLengths * cell_lengths, int * count);

/* Each cell, where its part starts along the line or segments, and its
   length; count must be the number of cell lengths. */
int mgu_cell_lengths(const MguCellLengths * cell_lengths, int count, int * cells, double * starts,
                     double * lengths);

/* Whether each part runs along a face shared with another cell's part, 1 or
   0; count must be the number of cell lengths. */
int mgu_cell_lengths_on_shared_faces(const MguCellLengths * cell_lengths, int count, int * shared);

/* == Connections, grid quality, and values at cells == */

/* The connections of a grid's cells to the cells they share a face with;
   cells that share a face share its two corners, so a corner of one cell
   inside another's side is not a face, and the edges two cells share are
   one face. An error if an edge is a side of more than two cells,
   two cells overlap, or a center is on a face, within 1e-9 of its width, or
   beyond it, as an obtuse triangle's circumcenter is.
   *connections is NULL after a failure. */
int mgu_grid_cell_connections(const MguGrid * grid, MguConnections ** connections);

/* Free connections; NULL is ignored. */
void mgu_connections_free(MguConnections * connections);

/* The number of cells and of connections, each listed from both of its
   cells. */
int mgu_connections_count(const MguConnections * connections, int * cell_count,
                          int * connection_count);

/* The connections of cell i are offsets[i] up to offsets[i + 1], so offsets
   has cell_count + 1 values; for each, in increasing order of the other
   cell: the other cell (DISU JA, without the cell itself), the distance from
   the cell's center to the face, normal to it (CL12), the face's width
   (HWVA), and the direction of its normal out of the cell, in degrees
   counterclockwise from the x axis, 0 up to 360 (ANGLDEGX). */
int mgu_connections(const MguConnections * connections, int cell_count, int * offsets,
                    int connection_count, int * cells, double * distances, double * widths,
                    double * angles);

/* The quality of a grid: for each cell, the smallest angle inside it in
   degrees and its area; for each connection, in the order of
   mgu_connections(), the larger area of its two cells over the
   smaller, the angle between the line joining their centers and the face's
   normal in degrees, and the distance from the face's midpoint to where that
   line crosses the face over the distance between the centers, or infinity
   where the face is not between them; and the number of faces that line
   crosses beyond an end. An error as for
   mgu_grid_cell_connections(), except for a center on a face or
   beyond it. */
int mgu_grid_quality(const MguGrid * grid, int cell_count, double * smallest_angles, double * areas,
                     int connection_count, double * area_ratios, double * nonorthogonal_angles,
                     double * face_offsets, int * missed_faces);

/* The value at each cell's center, interpolated linearly from values at
   the mesh's vertices over the triangle that holds it; a center on a vertex,
   as in a Voronoi grid, gets the vertex's value. An error if a center is
   outside the mesh. */
int mgu_grid_values_at_centers(const MguGrid * grid, const MguMesh * mesh, int vertex_count,
                               const double * vertex_values, int cell_count, double * cell_values);

/* == Layers == */

/* Layers of a grid, each with the grid's cells, from the top of each cell
   and the bottom of each cell in each layer, and idomain (> 0 active, 0 not
   in the model, < 0 vertical pass-through), or all 1 if idomain is NULL;
   values in layers are layer by layer (layer * cell_count + cell), as DISV
   lists them. A cell's top is the bottom of the cell above it, as in
   MODFLOW. An active cell thinner than minimum_thickness, if it is
   positive, becomes a pass-through cell, and a bottom above its top moves
   up to it, so the cell below does not overlap the cells above. An error if
   a value is not finite, an active cell is not thicker than 0, or a cell
   that is not active, above the last layer, has a bottom above its top,
   naming the cell and layer. mgu_layers_bottoms() gives the
   bottoms. *layers is NULL after a failure. */
int mgu_grid_layers(const MguGrid * grid, int layer_count, int cell_count, const double * top,
                    const double * bottoms, const int * idomain, double minimum_thickness,
                    MguLayers ** layers);

/* Free layers; NULL is ignored. */
void mgu_layers_free(MguLayers * layers);

/* Layers of the same grid with a new top of each cell and new bottoms of
   each cell in each layer, from the idomain and minimum thickness the
   layers were given: a cell the new elevations make thinner than the
   minimum thickness becomes pass-through, and one they make thick enough
   is active again, so the DISV idomain and the DISU nodes, connections,
   and CL12 follow the new elevations. The layers are not changed; free
   the result with mgu_layers_free(). An error as for
   mgu_grid_layers(), or if a count does not match the layers,
   and the first DISU call of the result reports a grid whose cells cannot
   be connected. *result is NULL after a failure. */
int mgu_layers_with_elevations(const MguLayers * layers, int cell_count, const double * top,
                               int value_count, const double * bottoms, MguLayers ** result);

/* The idomain of each cell in each layer, with the pass-through cells the
   minimum thickness made; value_count must be the layer count times the
   cell count. */
int mgu_layers_idomain(const MguLayers * layers, int value_count, int * idomain);

/* The bottom of each cell in each layer, with a bottom that the minimum
   thickness made pass-through moved up to its top if it was above it;
   value_count must be the layer count times
   the cell count. */
int mgu_layers_bottoms(const MguLayers * layers, int value_count, double * bottoms);

/* The number of DISU nodes, one for each active cell, and of DISU
   connections (NJA), each node's connection to itself included. The first
   DISU call connects the grid's cells, an error if they cannot be connected
   (mgu_grid_cell_connections()), so DISV needs no connections. */
int mgu_layers_disu_count(const MguLayers * layers, int * node_count, int * connection_count);

/* For each DISU node, numbered layer by layer: its cell in the layers
   (layer * cell_count + cell), top, bottom, and area. */
int mgu_layers_disu_nodes(const MguLayers * layers, int node_count, int * cells, double * top,
                          double * bottom, double * area);

/* The DISU node of each cell in the layers (layer * cell_count + cell), or
   -1 for a cell that is not active; value_count must be the layer count
   times the cell count. */
int mgu_layers_cell_nodes(const MguLayers * layers, int value_count, int * nodes);

/* The cell in the layers (layer * cell_count + cell) containing each of
   point_count points of x, y, and z, or -1 outside the grid, above the top, or
   below the last bottom; a point on a face or corner is in the cell there with
   the closest center, the lowest-numbered on a tie, and one on a bottom in the
   layer above it; a layer without thickness holds it only where no layer with
   thickness does. cells has point_count values. */
int mgu_layers_cells_at_points(const MguLayers * layers, int point_count, const double * point_xyz,
                               int * cells);

/* The cells in the layers (layer * cell_count + cell) along a line of
   point_count points of x, y, and z, in order, with where each part starts
   along the line and its length, both in three dimensions. The line crosses
   into the next layer at a bottom, and a vertical part on a face or corner
   is in the cell there with the closest center; otherwise as
   mgu_grid_cells_along_line(). Parts outside the grid, above the top,
   or below the last bottom are left out. *cell_lengths is NULL after a
   failure. */
int mgu_layers_cells_along_line(const MguLayers * layers, int point_count, const double * point_xyz,
                                MguCellLengths ** cell_lengths);

/* The pairs of active cells in the layers (layer * cell_count + cell) that a
   line of point_count points of x and y separates, layer by layer; otherwise
   as mgu_grid_barrier_pairs(). *cell_pairs is NULL after a
   failure. */
int mgu_layers_barrier_pairs(const MguLayers * layers, int point_count, const double * point_xy,
                             MguCellPairs ** cell_pairs);

/* The DISU connections of node n are offsets[n] up to offsets[n + 1], so
   offsets has node_count + 1 values and IAC is the difference of each pair;
   the first is to n itself and the rest are in increasing order of the
   other node. For each: the other node (JA), 0 for vertical or 1 for
   horizontal (IHC), CL12, HWVA, and ANGLDEGX, which are 0 for the node
   itself. A node connects to the active cells beside it in its layer and to
   the active cells above and below it, through any pass-through cells
   between, as MODFLOW 6 connects DISV cells; a vertical connection's CL12
   is half the node's thickness and its HWVA the cell's area. */
int mgu_layers_disu_connections(const MguLayers * layers, int node_count, int * offsets,
                                int connection_count, int * nodes, int * directions,
                                double * distances, double * widths, double * angles);

/* The number of ghost nodes for the GNC package, and of those left out. A
   horizontal connection between active cells whose centers are not on a
   line normal to their face gets one, in one of its cells, on the line
   through the other cell's center normal to the face, as far from the face
   as its own cell's center. Its head is interpolated linearly from its
   cell's and those of two active cells sharing a corner with it, choosing
   the cell and the triangle that hold it with the largest weight of its own
   cell, or extrapolated, with no weight below -0.5, where none holds it; one
   that cannot be is left out. A Voronoi grid has none. The first call
   connects the grid's cells, as the first DISU call does. */
int mgu_layers_ghost_node_count(const MguLayers * layers, int * ghost_node_count, int * left_out);

/* For each ghost node, four cells in the layers (layer * cell_count +
   cell): the cell it is in, the cell connected to it, and the two
   contributing cells; and two weights, those of the contributing cells,
   the cell's own being 1 less their sum. cells has 4 values and weights 2
   for each ghost node, ordered by layer. */
int mgu_layers_ghost_nodes(const MguLayers * layers, int ghost_node_count, int * cells,
                           double * weights);

/* == Submodels for a parallel run == */

/* 1 if the library was built with METIS, for
   mgu_layers_balanced_submodels(), or 0. */
int mgu_has_metis(void);

/* The submodel of each cell, numbered from 0, that splits the layers into
   model_count submodels of about the same number of active cells, cutting
   few connections, by METIS, for mgu_layers_split(). An error if
   the library was built without METIS, model_count is not from 1 to the
   cell count, METIS fails, or it leaves a submodel empty. */
int mgu_layers_balanced_submodels(const MguLayers * layers, int model_count, int cell_count,
                                  int * models);

/* mgu_layers_balanced_submodels() with group_count groups of cells kept in
   one submodel, group k's cells group_cells[group_offsets[k]] to before
   group_offsets[k + 1], such as the cells of an HFB fault's pairs or of a
   lake, and a weight for each cell, at least 1, or NULL for 1, that makes
   a connection costlier to cut the larger its cells' weights. Also an
   error if a group holds more active cells than one submodel or the
   weights sum past METIS's integer range. */
int mgu_layers_balanced_submodels_grouped(const MguLayers * layers, int model_count, int cell_count,
                                          int group_count, const int * group_offsets,
                                          const int * group_cells, const int * weights,
                                          int * models);

/* The layers split into the submodels of a MODFLOW 6 simulation, given the
   submodel of each cell of the grid, numbered from 0; a cell is in its
   submodel in every layer. An error if a submodel number is negative or
   not below the cell count, or a submodel has no cells. *submodels is NULL
   after a failure. */
int mgu_layers_split(const MguLayers * layers, int cell_count, const int * models,
                     MguSubmodels ** submodels);

/* The polygon, numbered from 0, that holds the centroid of each cell's
   area, the first that holds it, such as the basin of each cell of joined
   basins' grid, for mgu_layers_split(). Polygon i is points
   polygon_offsets[i] up to polygon_offsets[i + 1] of polygon_xy. An error if
   a polygon has under 3 points or a centroid is in none. */
int mgu_grid_cell_polygons(const MguGrid * grid, int polygon_count, const int * polygon_offsets,
                           const double * polygon_xy, int cell_count, int * polygons);

/* Free submodels; NULL is ignored. */
void mgu_submodels_free(MguSubmodels * submodels);

/* The number of submodels, and of exchanges, one for each pair of
   submodels with active cells in the same layer that share a face. */
int mgu_submodels_count(const MguSubmodels * submodels, int * model_count, int * exchange_count);

/* A submodel's layers, with its own grid, numbered from 0; free them with
   mgu_layers_free(). *layers is NULL after a failure. */
int mgu_submodels_layers(const MguSubmodels * submodels, int model, MguLayers ** layers);

/* A submodel's grid, its cells numbered from 0; free it with
   mgu_grid_free(). *grid is NULL after a failure. */
int mgu_submodels_grid(const MguSubmodels * submodels, int model, MguGrid ** grid);

/* The number of a submodel's cells, and the grid's cell of each. cells may
   be NULL to get the count first. */
int mgu_submodels_cells(const MguSubmodels * submodels, int model, int * cell_count, int * cells);

/* An exchange's two submodels, first < second, and its number of
   connections. */
int mgu_submodels_exchange_count(const MguSubmodels * submodels, int exchange, int * first,
                                 int * second, int * count);

/* An exchange's connections: each one's cell in each submodel's layers
   (layer * cell_count + cell) and DISU node, CL1 and CL2, HWVA, and
   ANGLDEGX out of the first submodel's cell, for GWF-GWF EXCHANGEDATA. */
int mgu_submodels_exchange(const MguSubmodels * submodels, int exchange, int count, int * cells1,
                           int * cells2, int * nodes1, int * nodes2, double * distances1,
                           double * distances2, double * widths, double * angles);

/* An exchange's ghost nodes, one for each connection, in the first
   submodel's cell, as MODFLOW 6's exchange GNC takes them: for each, its two
   contributing cells in that submodel's layers (layer * cell_count + cell),
   or -1 where the connection needs none or no two of that submodel's active
   cells interpolate it, and their two weights; left_out is the number that
   need one but have none. */
int mgu_submodels_exchange_ghost_nodes(const MguSubmodels * submodels, int exchange, int count,
                                       int * cells, double * weights, int * left_out);

/* == Layers with their own grids == */

/* A grid's cells with each triangle split levels[cell] times, into four
   at its edges' midpoints each time, so every part lies inside one cell of
   a grid split fewer times; a cell beside a split one takes the midpoints
   on its sides as corners. A part is centered on its centroid; a cell not
   split keeps its center. An error if a level is negative or over 16, the
   grid would have over 1e7 cells, or a cell with a level above 0 is not a
   triangle. *result is NULL after a failure. */
int mgu_grid_split(const MguGrid * grid, int cell_count, const int * levels, MguGrid ** result);

/* Layers whose grids are a grid's cells split, levels giving each cell's
   level in each layer (layer * cell_count + cell), from the top of each cell
   of the first layer and the bottom of each cell of each layer, and
   idomain, > 0 active, 0 not in the model, and < 0 vertical pass-through,
   or all 1 if NULL; values of the layers' cells are layer by layer, as
   mgu_layer_grids_cell_counts() gives them. Each layer's grid is
   mgu_grid_split() of the grid with its levels. A cell's top is
   the mean of the bottoms above it, by area, and an active cell thinner than
   minimum_thickness, if positive, becomes a pass-through cell, as in
   mgu_grid_layers(); a cell connects through pass-through cells
   to the active cells beyond, through the area they all share. An error as
   for mgu_grid_split() and mgu_grid_layers(), or if a
   count does not match or a cell is not a triangle, is around a vertex, or
   is not centered on its centroid.
   *layers is NULL after a failure. */
int mgu_grid_split_layers(const MguGrid * grid, int layer_count, int cell_count, const int * levels,
                          int top_count, const double * top, int value_count,
                          const double * bottoms, const int * idomain, double minimum_thickness,
                          MguLayerGrids ** layers);

/* Layers of Voronoi grids of the same model area, grids[layer] the grid of
   each layer, as mgu_grid_split_layers() takes their values: a
   cell connects to the cells above and below whose polygons share area with
   it, through that area. An error if a grid is not a Voronoi grid, a cell
   is not wholly over the layer below and under the layer above, or as for
   mgu_grid_split_layers(). *layers is NULL after a failure. */
int mgu_voronoi_layers(int layer_count, const MguGrid * const * grids, int top_count,
                       const double * top, int value_count, const double * bottoms,
                       const int * idomain, double minimum_thickness, MguLayerGrids ** layers);

/* Layers of grids of the same model area, as
   mgu_voronoi_layers() takes them without the Voronoi check,
   such as quadtrees refined differently in each layer
   (mgu_grid_quadtree_layers()). *layers is NULL after a
   failure. */
int mgu_stacked_layers(int layer_count, const MguGrid * const * grids, int top_count,
                       const double * top, int value_count, const double * bottoms,
                       const int * idomain, double minimum_thickness, MguLayerGrids ** layers);

/* Free layers with their own grids; NULL is ignored. */
void mgu_layer_grids_free(MguLayerGrids * layers);

/* The number of layers and of cells in all of them. */
int mgu_layer_grids_count(const MguLayerGrids * layers, int * layer_count, int * value_count);

/* The number of cells in each layer. */
int mgu_layer_grids_cell_counts(const MguLayerGrids * layers, int layer_count, int * cell_counts);

/* The grid of a layer, numbered from 0. *grid is NULL after a failure. */
int mgu_layer_grids_grid(const MguLayerGrids * layers, int layer, MguGrid ** grid);

/* The cell of the grid the layers split that holds each cell of each
   layer, layer by layer, or -1 for each cell of Voronoi layers. */
int mgu_layer_grids_base_cells(const MguLayerGrids * layers, int value_count, int * base_cells);

/* The idomain of each cell of each layer, layer by layer, with the
   pass-through cells the minimum thickness made. */
int mgu_layer_grids_idomain(const MguLayerGrids * layers, int value_count, int * idomain);

/* The bottom of each cell of each layer, layer by layer, with a bottom the
   minimum thickness made pass-through moved up to its top if above it. */
int mgu_layer_grids_bottoms(const MguLayerGrids * layers, int value_count, double * bottoms);

/* The top of each cell of each layer, layer by layer. */
int mgu_layer_grids_top(const MguLayerGrids * layers, int value_count, double * top);

/* The number of DISU nodes, one for each active cell, and of DISU
   connections (NJA), each node's connection to itself included. The first
   DISU or ghost node call connects each layer's cells, an error if they
   cannot be connected. */
int mgu_layer_grids_disu_count(const MguLayerGrids * layers, int * node_count,
                               int * connection_count);

/* For each DISU node, numbered layer by layer: its cell in the layers,
   counted layer by layer, top, bottom, and area. */
int mgu_layer_grids_disu_nodes(const MguLayerGrids * layers, int node_count, int * cells,
                               double * top, double * bottom, double * area);

/* The DISU connections, as mgu_layers_disu_connections() gives
   them; a node connects to the active cells beside it and to the active
   cells above and below that overlap it, with the area they share, a split
   cell's whole area, as HWVA and half the node's thickness as CL12. */
int mgu_layer_grids_disu_connections(const MguLayerGrids * layers, int node_count, int * offsets,
                                     int connection_count, int * nodes, int * directions,
                                     double * distances, double * widths, double * angles);

/* The number of ghost nodes for the GNC package, and of those left out: one
   for each horizontal connection, as mgu_layers_ghost_node_count()
   finds them in each layer, and one for each vertical connection between
   active cells whose centers are apart, in the larger cell below or above
   the smaller cell's center, its head interpolated from the larger cell's
   and two active cells near it in its layer, or the other way where the
   larger cell cannot interpolate it. */
int mgu_layer_grids_ghost_node_count(const MguLayerGrids * layers, int * ghost_node_count,
                                     int * left_out);

/* For each ghost node, four cells in the layers, counted layer by layer,
   and two weights, as mgu_layers_ghost_nodes() gives them. */
int mgu_layer_grids_ghost_nodes(const MguLayerGrids * layers, int ghost_node_count, int * cells,
                                double * weights);

#ifdef __cplusplus
}
#endif

#endif
