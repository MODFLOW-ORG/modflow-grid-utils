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

/* Set an area limit for each of a mesh's triangle_count triangles, which
   mgu_mesh_refine() uses and mgu_mesh_improve() keeps; a limit that is not
   positive is no limit.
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

/* The number of the mesh's area limits: its triangle count, or 0 if it has
   none. */
int mgu_mesh_area_limit_count(const MguMesh * mesh, int * limit_count);

/* The mesh's area limits, one for each triangle; a limit that is not
   positive is no limit. */
int mgu_mesh_area_limits(const MguMesh * mesh, int limit_count, double * area_limits);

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
   region on each side. */
int mgu_geometry_add_region(MguGeometry * geometry, double x, double y, double attribute,
                            double area_limit);

/* Add point_count points the mesh includes as vertices. */
int mgu_geometry_add_points(MguGeometry * geometry, int point_count, const double * point_xy);

/* Add a ring of finer triangles around a point, such as a well: a vertex at
   (x, y), a polygon of point_count points at the radius with the marker,
   and a region inside it and the domain, even with the center on the
   boundary or a segment across it, with the attribute and area limit. */
int mgu_geometry_add_ring(MguGeometry * geometry, double x, double y, double radius,
                          int point_count, double attribute, double area_limit, int marker);

/* Add the features of other geometry, such as a basin's from
   mgu_basin_geometries(). */
int mgu_geometry_add_geometry(MguGeometry * geometry, const MguGeometry * other);

/* The geometry of each basin, to mesh with MGU_NO_BOUNDARY_POINTS and join
   so the divides lie on Voronoi faces. Basin i is points basin_offsets[i] up
   to basin_offsets[i + 1] of basin_xy with marker basin_markers[i]; divide j
   is points divide_offsets[j] up to divide_offsets[j + 1] of divide_xy with
   spacing divide_spacings[j]. An error if the basins do not share their
   common edges point for point or divides are closer than two spacings.
   Each geometries[i] is freed with mgu_geometry_free(), and all are NULL
   after a failure. */
int mgu_basin_geometries(int basin_count, const int * basin_offsets, const double * basin_xy,
                         const int * basin_markers, int divide_count, const int * divide_offsets,
                         const double * divide_xy, const double * divide_spacings,
                         MguGeometry ** geometries);

/* The geometry of each basin, as mgu_basin_geometries() gives it, with a
   divide of the given spacing along each run of edges two basins share. */
int mgu_basin_geometries_shared_edges(int basin_count, const int * basin_offsets,
                                      const double * basin_xy, const int * basin_markers,
                                      double spacing, MguGeometry ** geometries);

/* == Features from GIS files == */

/* Read the features of a shapefile, named with or without .shp, one for each
   part of each shape. Each value is read from the .dbf field named, or is
   the number given if the name is NULL or "". Coordinates must be projected
   in feet or meters. An error if the file cannot be read, a field is
   missing, not a number, or empty in a row with a shape, a marker is not a
   whole number, a multipatch has triangles, or the .prj gives geographic
   coordinates; a warning if it gives a projected unit other than feet or
   meters.
   *features is NULL after a failure. */
int mgu_shapefile_read(const char * name, const char * marker_field, int marker,
                       const char * spacing_field, double spacing, const char * attribute_field,
                       double attribute, const char * area_limit_field, double area_limit,
                       MguFeatures ** features);

/* Free features; NULL is ignored. */
void mgu_features_free(MguFeatures * features);

/* The number of features and of their points. */
int mgu_features_count(const MguFeatures * features, int * feature_count, int * point_count);

/* Each feature's kind, shape row, points (offsets[i] up to offsets[i + 1] of
   point_xy; offsets has feature_count + 1 values), marker, spacing,
   attribute, and area limit. */
int mgu_features(const MguFeatures * features, int feature_count, int * kinds, int * rows,
                 int * offsets, int point_count, double * point_xy, int * markers,
                 double * spacings, double * attributes, double * area_limits);

/* Whether each feature has elevations (1 or 0), and the elevation of each
   point, 0 without them, in the order of mgu_features(). */
int mgu_features_elevations(const MguFeatures * features, int feature_count, int * has_z,
                            int point_count, double * point_z);

/* Add features to geometry, the point features as points (MGU_VERTICES),
   regions (MGU_REGIONS), or holes (MGU_HOLES). */
int mgu_geometry_add_features(MguGeometry * geometry, const MguFeatures * features, int points);

/* == Generating, refining, joining, and improving meshes == */

/* options of mgu_mesh_generate(): every triangle Delaunay, as a Voronoi
   grid needs, and no point added on the boundary */
#define MGU_CONFORMING_DELAUNAY 1
#define MGU_NO_BOUNDARY_POINTS 2

/* Mesh the geometry, with triangles at most maximum_area in area and no
   angle under minimum_angle degrees (at most 34), 0 for no limit; points
   closer than merge_distance are merged. conforming_delaunay is 0 or
   MGU_CONFORMING_DELAUNAY, plus MGU_NO_BOUNDARY_POINTS; another value is an
   error. Each triangle's area limit is the smaller of its region's and
   maximum_area, where either is given. A warning for each feature the
   mesh leaves out or ignores, and for features that nearly touch. *mesh is
   NULL after a failure. */
int mgu_mesh_generate(const MguGeometry * geometry, double maximum_area, double minimum_angle,
                      double merge_distance, int conforming_delaunay, MguMesh ** mesh);

/* The area limit of each triangle that keeps the change of a field, given
   at each vertex, to at most change across a triangle, no smaller than
   minimum_area. An error if a value is not finite, change is not over 0,
   or minimum_area is negative. */
int mgu_mesh_field_area_limits(const MguMesh * mesh, int vertex_count, const double * values,
                               double change, double minimum_area, int triangle_count,
                               double * area_limits);

/* Refine a mesh by its area limits, maximum_area, minimum_angle (at most
   34), and maximum_angle (over 60 and under 180), 0 for no limit, keeping
   its boundary and segments, which must be edges of triangles that do not
   overlap; at most maximum_angle_splits triangles are
   split for the maximum angle. conforming_delaunay is 0 or
   MGU_CONFORMING_DELAUNAY. *refined is NULL after a failure. */
int mgu_mesh_refine(const MguMesh * mesh, double maximum_area, double minimum_angle,
                    double maximum_angle, int maximum_angle_splits, int conforming_delaunay,
                    MguMesh ** refined);

/* The number of a mesh's triangles with an angle over limit degrees. */
int mgu_mesh_count_angles_over(const MguMesh * mesh, double limit, int * count);

/* The number of a mesh's fixed vertices. */
int mgu_mesh_fixed_vertex_count(const MguMesh * mesh, int * fixed_count);

/* The mesh's fixed vertices; fixed_count must be the mesh's. */
int mgu_mesh_fixed_vertices(const MguMesh * mesh, int fixed_count, int * fixed_vertices);

/* Set the mesh's segments as digitized, segment_count pairs of vertices in
   ends, before Triangle split them. */
int mgu_mesh_set_input_segments(MguMesh * mesh, int segment_count, const int * ends);

/* The number of the mesh's input segments. */
int mgu_mesh_input_segment_count(const MguMesh * mesh, int * segment_count);

/* The mesh's input segments, two vertices each; segment_count must be the
   mesh's. */
int mgu_mesh_input_segments(const MguMesh * mesh, int segment_count, int * ends);

/* Join mesh_count meshes into one, merging vertices within merge_distance
   of each other. The meshes must have the same number of triangle
   attributes and the same vertices on each seam. An error if two vertices
   of one mesh would merge, the meshes overlap, or the result is not
   Delaunay. *joined is NULL after a failure. */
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

/* Improve a mesh by moving the vertices that are not fixed and flipping
   edges that are not segments, keeping every angle at least minimum_angle
   degrees (up to 60; 0 for the mesh's smallest) and working toward
   maximum_angle (over 60 and under 180; 0 for none). smoothing is
   MGU_LAPLACIAN, MGU_CENTROIDAL, or MGU_VORONOI, plus MGU_FIX_NEIGHBORS;
   damping (over 0, up to 1) is used only by MGU_VORONOI, which with a
   maximum_angle moves a vertex beside a larger angle to reduce it where it
   cannot move toward its cell's centroid. Sweeps stop after
   iterations or when moves fall below tolerance. The triangles must not
   overlap. *improved is NULL after a
   failure. */
int mgu_mesh_improve(const MguMesh * mesh, int smoothing, double maximum_angle,
                     double minimum_angle, int iterations, double tolerance, double damping,
                     MguMesh ** improved);

/* The mesh with each free vertex opposite a boundary edge at over 90 degrees
   moved onto the edge, so its Voronoi cell is centered on the boundary; the
   vertices keep their numbers. An error if such a vertex is on a segment,
   fixed, or on the boundary. *moved is NULL after a failure. */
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

/* The Voronoi grid of a mesh, a cell centered on each vertex. The mesh must
   be conforming Delaunay. *grid is NULL after a failure. */
int mgu_mesh_voronoi_grid(const MguMesh * mesh, MguGrid ** grid);

/* Centers for mgu_mesh_triangle_grid(): each triangle's centroid,
   or its circumcenter, which joins neighbors perpendicular to their shared
   edge but lies outside an obtuse triangle. */
#define MGU_CENTROID 0
#define MGU_CIRCUMCENTER 1

/* A grid whose cells are the mesh's triangles, with their attributes.
   *grid is NULL after a failure. */
int mgu_mesh_triangle_grid(const MguMesh * mesh, int center, MguGrid ** grid);

/* A grid with Voronoi cells around vertex_count vertices of the mesh, such
   as those of rivers and wells, and triangles as cells elsewhere, centered
   as for mgu_mesh_triangle_grid(); mgu_grid_vertex_cells() tells which. The
   mesh must be conforming Delaunay. *grid is NULL after a failure. */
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

/* A grid from its vertices, its cells' corners (those of cell i are
   corners[corner_offsets[i]] up to corners[corner_offsets[i + 1]], in
   either direction), and its centers; its sources are -1 and it has no
   attributes. *grid is NULL after a failure. */
int mgu_grid_create(int vertex_count, const double * vertex_xy, int cell_count,
                    const int * corner_offsets, int corner_count, const int * corners,
                    const double * center_xy, MguGrid ** grid);

/* The grid of the rectangles of DIS column widths (delr) and row widths
   (delc), numbered row by row from the top, as 1, 2, or 4 cells each
   (parts), the lower left corner at the origin. An error if a width is not
   finite and positive. *grid is NULL after a failure. */
int mgu_grid_structured(int column_count, const double * delr, int row_count, const double * delc,
                        double x_origin, double y_origin, int parts, MguGrid ** grid);

/* The rectangles of DIS column and row widths inside a domain of
   polygon_count polygons (points offsets[i] up to offsets[i + 1] of xy),
   each a hole where holes[i] is not 0 (none if holes is NULL): those
   centered in the domain. *grid is NULL after a failure. */
int mgu_grid_structured_domain(int column_count, const double * delr, int row_count,
                               const double * delc, double x_origin, double y_origin,
                               int polygon_count, const int * offsets, const double * xy,
                               const int * holes, MguGrid ** grid);

/* Feature kinds of mgu_grid_quadtree() */
#define MGU_QUADTREE_POINT 0
#define MGU_QUADTREE_LINE 1
#define MGU_QUADTREE_POLYGON 2

/* The quadtree grid of the rectangles of DIS column and row widths, split
   into four to levels[i] where each of feature_count features is (kinds[i],
   points feature_offsets[i] up to feature_offsets[i + 1] of feature_xy),
   cells sharing a face at most one level apart, in a domain as
   mgu_grid_structured_domain() keeps it, or all if polygon_count is 0. Each
   cell's attribute is its level. A warning for each feature outside the
   grid. *grid is NULL after a failure. */
int mgu_grid_quadtree(int column_count, const double * delr, int row_count, const double * delc,
                      double x_origin, double y_origin, int feature_count, const int * kinds,
                      const int * levels, const int * feature_offsets, const double * feature_xy,
                      int polygon_count, const int * offsets, const double * xy, const int * holes,
                      MguGrid ** grid);

/* The quadtree grids of layer_count layers, as mgu_grid_quadtree() builds
   one, feature i refining layer feature_layers[i], cells sharing a face in
   or across layers at most one level apart. Every grids[i] is NULL after a
   failure. */
int mgu_grid_quadtree_layers(int column_count, const double * delr, int row_count,
                             const double * delc, double x_origin, double y_origin, int layer_count,
                             int feature_count, const int * feature_layers, const int * kinds,
                             const int * levels, const int * feature_offsets,
                             const double * feature_xy, int polygon_count, const int * offsets,
                             const double * xy, const int * holes, MguGrid ** grids);

/* The DIS column or row widths from start to end, smallest over each
   feature (lows[i] to highs[i]) and growing by at most growth (over 1) up
   to largest away from them. *width_count is the number of widths, and
   widths, if not NULL, gets up to capacity of them. */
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

/* Write a grid's cells to a GeoJSON file of polygons, with their numbers
   from 1, centers, attributes, and value_count named values, names[k]
   taking values[k * cell_count + cell], none named cell, x, y, or
   attribute1 to attribute; a value that is not finite is null. The path is UTF-8. */
int mgu_grid_write_geojson(const MguGrid * grid, const char * path, int value_count,
                           const char * const * names, int values_size, const double * values);

/* Write prisms to a VTK unstructured grid file (.vtu): cell_count polygons
   of the vertices, as mgu_grid_create() takes cells, each between its top
   and bottom, with named values as for mgu_grid_write_geojson(), each
   finite. The path is UTF-8. */
int mgu_write_vtk(const char * path, int vertex_count, const double * vertex_xy, int cell_count,
                  const int * corner_offsets, int corner_count, const int * corners,
                  const double * top, const double * bottom, int value_count,
                  const char * const * names, int values_size, const double * values);

/* Write the grid and its layers to a MODFLOW 6 DISV file: top for each
   cell, and bottoms and idomain for each cell of each layer, layer by
   layer; a NULL idomain is all active. The path is UTF-8, and an error
   leaves an existing file as it was. */
int mgu_grid_write_disv(const MguGrid * grid, const char * path, int layer_count,
                        const double * top, const double * bottoms, const int * idomain);

/* == Cells of wells, streams, and barriers == */

/* The cells along a line of point_count points, such as a river, in order,
   with the length of line in each; parts outside the grid are left out,
   with a warning if no part is left. *cell_lengths is NULL after a
   failure. */
int mgu_grid_cells_along_line(const MguGrid * grid, int point_count, const double * point_xy,
                              MguCellLengths ** cell_lengths);

/* The cells on the mesh's segments with a marker, such as a boundary, each
   once, with the length of segment in each. An error if no segment has
   the marker. *cell_lengths is NULL after a failure. */
int mgu_grid_cells_on_segments(const MguGrid * grid, const MguMesh * mesh, int marker,
                               MguCellLengths ** cell_lengths);

/* As mgu_grid_cells_along_line(), but with both_sides nonzero a part
   along a face two cells share is in both, marked shared. */
int mgu_grid_cells_along_line_both_sides(const MguGrid * grid, int point_count,
                                         const double * point_xy, int both_sides,
                                         MguCellLengths ** cell_lengths);

/* As mgu_grid_cells_on_segments(), but with both_sides nonzero a segment
   along a face two cells share is in both, marked shared. */
int mgu_grid_cells_on_segments_both_sides(const MguGrid * grid, const MguMesh * mesh, int marker,
                                          int both_sides, MguCellLengths ** cell_lengths);

/* The cell containing each of point_count points, such as wells, or -1
   outside the grid, with a warning. */
int mgu_grid_cells_at_points(const MguGrid * grid, int point_count, const double * point_xy,
                             int * cells);

/* The pairs of connected cells on opposite sides of a line of point_count
   points, such as a fault for HFB, in order along the line, the cell on
   its left first; a line that ends on its first point is closed. An error
   if the line runs along a connection or through a cell's center.
   *cell_pairs is NULL after a failure. */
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

/* The connections of a grid's cells to the cells they share a face with.
   An error if an edge is a side of more than two cells, two cells overlap,
   or a center is on or beyond a face. *connections is NULL after a
   failure. */
int mgu_grid_cell_connections(const MguGrid * grid, MguConnections ** connections);

/* Free connections; NULL is ignored. */
void mgu_connections_free(MguConnections * connections);

/* The number of cells and of connections, each listed from both of its
   cells. */
int mgu_connections_count(const MguConnections * connections, int * cell_count,
                          int * connection_count);

/* The connections of cell i are offsets[i] up to offsets[i + 1] (offsets
   has cell_count + 1 values), in order of the other cell: the other cell
   (JA), CL12, HWVA, and ANGLDEGX (0 up to 360). */
int mgu_connections(const MguConnections * connections, int cell_count, int * offsets,
                    int connection_count, int * cells, double * distances, double * widths,
                    double * angles);

/* The quality of a grid: each cell's smallest angle (degrees) and area;
   each connection's area ratio, nonorthogonal angle (degrees), and face
   offset (infinity where the face is not between the centers); and the
   number of faces missed. An error as for mgu_grid_cell_connections(),
   except for a center on or beyond a face. */
int mgu_grid_quality(const MguGrid * grid, int cell_count, double * smallest_angles, double * areas,
                     int connection_count, double * area_ratios, double * nonorthogonal_angles,
                     double * face_offsets, int * missed_faces);

/* The value at each cell's center, interpolated linearly from values at
   the mesh's vertices. An error if a center is outside the mesh. */
int mgu_grid_values_at_centers(const MguGrid * grid, const MguMesh * mesh, int vertex_count,
                               const double * vertex_values, int cell_count, double * cell_values);

/* == Layers == */

/* Layers of a grid from the top of each cell and the bottom of each cell in
   each layer, and idomain, all 1 if NULL; values are layer by layer
   (layer * cell_count + cell). An active cell thinner than
   minimum_thickness, if positive, becomes pass-through. An error if a value
   is not finite or an active cell is not thicker than 0. *layers is NULL
   after a failure. */
int mgu_grid_layers(const MguGrid * grid, int layer_count, int cell_count, const double * top,
                    const double * bottoms, const int * idomain, double minimum_thickness,
                    MguLayers ** layers);

/* Free layers; NULL is ignored. */
void mgu_layers_free(MguLayers * layers);

/* Layers of the same grid with a new top and bottoms, and the idomain and
   minimum thickness the layers were given. An error as for
   mgu_grid_layers(), or if a count does not match the layers. *result is
   NULL after a failure. */
int mgu_layers_with_elevations(const MguLayers * layers, int cell_count, const double * top,
                               int value_count, const double * bottoms, MguLayers ** result);

/* connectivity of mgu_layers_set_connectivity(): horizontal connections
   only to the cell in the same layer, or to every cell across a face whose
   elevations overlap */
#define MGU_LAYERED 0
#define MGU_FULL 1

/* Set how the DISU nodes connect horizontally, MGU_LAYERED (the default)
   or MGU_FULL, whose connections are vertically staggered (IHC 2), for
   XT3D in a vertically offset grid. Layers with full connectivity have no
   ghost nodes. */
int mgu_layers_set_connectivity(MguLayers * layers, int connectivity);

/* The layers' connectivity, MGU_LAYERED or MGU_FULL. */
int mgu_layers_connectivity(const MguLayers * layers, int * connectivity);

/* Set the largest tilt, the sine of the angle between the line joining two
   cell centers and their face's normal, at which the face needs no ghost
   node; 1e-9 by default, and about 1e-4 for a Voronoi grid whose coordinates
   were rounded in a file. An error unless it is from 0 to below 1. */
int mgu_layers_set_ghost_node_tolerance(MguLayers * layers, double tolerance);

/* The layers' ghost-node tolerance. */
int mgu_layers_ghost_node_tolerance(const MguLayers * layers, double * tolerance);

/* The idomain of each cell in each layer, with the pass-through cells the
   minimum thickness made; value_count must be the layer count times the
   cell count. */
int mgu_layers_idomain(const MguLayers * layers, int value_count, int * idomain);

/* The bottom of each cell in each layer, a pass-through cell's raised to
   its top if above it; value_count must be the layer count times the cell
   count. */
int mgu_layers_bottoms(const MguLayers * layers, int value_count, double * bottoms);

/* The number of DISU nodes, one for each active cell, and of DISU
   connections (NJA). An error if the grid's cells cannot be connected. */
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
   point_count points of x, y, and z, or -1 outside the grid, above the
   top, or below the last bottom. */
int mgu_layers_cells_at_points(const MguLayers * layers, int point_count, const double * point_xyz,
                               int * cells);

/* The cells in the layers (layer * cell_count + cell) along a line of
   point_count points of x, y, and z, in order, with where each part starts
   and its length in three dimensions; parts outside the layers are left
   out. *cell_lengths is NULL after a failure. */
int mgu_layers_cells_along_line(const MguLayers * layers, int point_count, const double * point_xyz,
                                MguCellLengths ** cell_lengths);

/* The pairs of active cells in the layers (layer * cell_count + cell) that a
   line of point_count points of x and y separates, layer by layer; with full
   connectivity, each pair across a separated face whose elevations
   overlap. Otherwise as mgu_grid_barrier_pairs(). *cell_pairs is NULL after a
   failure. */
int mgu_layers_barrier_pairs(const MguLayers * layers, int point_count, const double * point_xy,
                             MguCellPairs ** cell_pairs);

/* The pairs of active cells in the layers (layer * cell_count + cell) that a
   fault separates, horizontal and vertical: those whose DISU connection
   crosses it. The fault is trace_count traces from top to bottom, trace i of
   point_counts[i] points of x, y, and z, one after another in point_xyz, each
   joined to the next at equal fractions of their plan lengths; it ends at the
   first and last traces, which run the same way. The cell on the fault's left
   is first, and the start is along the first trace. *cell_pairs is NULL after
   a failure. */
int mgu_layers_fault_pairs(const MguLayers * layers, int trace_count, const int * point_counts,
                           const double * point_xyz, MguCellPairs ** cell_pairs);

/* The DISU connections of node n are offsets[n] up to offsets[n + 1]
   (offsets has node_count + 1 values), the first to n itself: the other
   node (JA), IHC (2 with full connectivity), CL12, HWVA, and ANGLDEGX. */
int mgu_layers_disu_connections(const MguLayers * layers, int node_count, int * offsets,
                                int connection_count, int * nodes, int * directions,
                                double * distances, double * widths, double * angles);

/* The number of ghost nodes for the GNC package, one for each horizontal
   connection whose centers are not on a line normal to its face, and of
   those left out. An error if the grid's cells cannot be connected. */
int mgu_layers_ghost_node_count(const MguLayers * layers, int * ghost_node_count, int * left_out);

/* For each ghost node, four cells in the layers (layer * cell_count +
   cell): its cell, the connected cell, and two contributing cells; and the
   contributing cells' two weights; cells has 4 values and weights 2 for
   each ghost node. */
int mgu_layers_ghost_nodes(const MguLayers * layers, int ghost_node_count, int * cells,
                           double * weights);

/* == Submodels for a parallel run == */

/* 1 if the library was built with METIS, for
   mgu_layers_balanced_submodels(), or 0. */
int mgu_has_metis(void);

/* The submodel of each cell, numbered from 0, splitting the layers into
   model_count submodels of about the same number of active cells by METIS.
   An error if the library was built without METIS, model_count is not from
   1 to the cell count, or a submodel is empty. */
int mgu_layers_balanced_submodels(const MguLayers * layers, int model_count, int cell_count,
                                  int * models);

/* As mgu_layers_balanced_submodels(), with group_count groups of cells kept
   in one submodel (group k is group_cells[group_offsets[k]] up to
   group_offsets[k + 1]), such as a fault's cells, and a weight of at least
   1 for each cell, or NULL for 1. Also an error if a group is too large for
   one submodel. */
int mgu_layers_balanced_submodels_grouped(const MguLayers * layers, int model_count, int cell_count,
                                          int group_count, const int * group_offsets,
                                          const int * group_cells, const int * weights,
                                          int * models);

/* The layers split into the submodels of a MODFLOW 6 simulation, given the
   submodel of each cell, numbered from 0. An error if a number is negative
   or not below the cell count, or a submodel has no cells. *submodels is
   NULL after a failure. */
int mgu_layers_split(const MguLayers * layers, int cell_count, const int * models,
                     MguSubmodels ** submodels);

/* The first polygon, numbered from 0, that holds each cell's centroid;
   polygon i is points polygon_offsets[i] up to polygon_offsets[i + 1] of
   polygon_xy. An error if a polygon has under 3 points or a centroid is in
   none. */
int mgu_grid_cell_polygons(const MguGrid * grid, int polygon_count, const int * polygon_offsets,
                           const double * polygon_xy, int cell_count, int * polygons);

/* Free submodels; NULL is ignored. */
void mgu_submodels_free(MguSubmodels * submodels);

/* The number of submodels, and of exchanges, one for each pair of
   submodels with connected active cells. */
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
   submodel's cell: two contributing cells in its layers, or -1 where none
   is needed or found, and their two weights; left_out counts those
   needed but not found. */
int mgu_submodels_exchange_ghost_nodes(const MguSubmodels * submodels, int exchange, int count,
                                       int * cells, double * weights, int * left_out);

/* An exchange's IHC, one for each connection: 1, horizontal, or with full
   connectivity 2, vertically staggered. */
int mgu_submodels_exchange_directions(const MguSubmodels * submodels, int exchange, int count,
                                      int * directions);

/* == Layers with their own grids == */

/* A grid's triangles each split into four levels[cell] times, at the
   midpoints of its edges. An error if a level is negative or over 16, the
   grid would have over 1e7 cells, or a cell with a level above 0 is not a
   triangle. *result is NULL after a failure. */
int mgu_grid_split(const MguGrid * grid, int cell_count, const int * levels, MguGrid ** result);

/* Layers whose grids are a grid split by levels (layer * cell_count + cell),
   from the top of the first layer, the bottoms of each layer, and idomain,
   as for mgu_grid_layers(). An error as for mgu_grid_split() and
   mgu_grid_layers(), or if a count does not match or a cell is not a
   centroid-centered triangle. *layers is NULL after a failure. */
int mgu_grid_split_layers(const MguGrid * grid, int layer_count, int cell_count, const int * levels,
                          int top_count, const double * top, int value_count,
                          const double * bottoms, const int * idomain, double minimum_thickness,
                          MguLayerGrids ** layers);

/* Layers of Voronoi grids of the same model area, grids[layer] the grid of
   each layer, with values as for mgu_grid_split_layers(). An error if a
   grid is not a Voronoi grid, a cell is not wholly over the layer below,
   or as for mgu_grid_split_layers(). *layers is NULL after a failure. */
int mgu_voronoi_layers(int layer_count, const MguGrid * const * grids, int top_count,
                       const double * top, int value_count, const double * bottoms,
                       const int * idomain, double minimum_thickness, MguLayerGrids ** layers);

/* As mgu_voronoi_layers() for any grids, such as quadtrees refined
   differently in each layer. *layers is NULL after a failure. */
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
   connections (NJA). An error if a layer's cells cannot be connected. */
int mgu_layer_grids_disu_count(const MguLayerGrids * layers, int * node_count,
                               int * connection_count);

/* For each DISU node, numbered layer by layer: its cell in the layers,
   counted layer by layer, top, bottom, and area. */
int mgu_layer_grids_disu_nodes(const MguLayerGrids * layers, int node_count, int * cells,
                               double * top, double * bottom, double * area);

/* The DISU connections, as mgu_layers_disu_connections() gives them,
   vertical ones through the area each pair of cells shares. */
int mgu_layer_grids_disu_connections(const MguLayerGrids * layers, int node_count, int * offsets,
                                     int connection_count, int * nodes, int * directions,
                                     double * distances, double * widths, double * angles);

/* The number of ghost nodes for the GNC package, horizontal and vertical,
   and of those left out. */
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
