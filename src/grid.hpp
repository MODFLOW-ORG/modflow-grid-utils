// Grids of polygonal cells built from a mesh, for MODFLOW 6 DISV.

#ifndef TRIANGLE_UTILS_GRID_HPP
#define TRIANGLE_UTILS_GRID_HPP

#include <vector>

#include "mesh.hpp"

namespace triangle_utils
{

// A grid of polygonal cells; indices are zero based.
struct Grid
{
    // each vertex once
    std::vector<Point> vertices;
    // the vertices of each cell, clockwise, as DISV lists them
    std::vector<std::vector<int>> cells;
    // the center of each cell
    std::vector<Point> centers;
    // the mesh vertex or triangle of each cell
    std::vector<int> sources;
    // 1 for a cell around a mesh vertex, 0 for one from a triangle, or empty
    std::vector<int> around_vertex;
    // number of attributes of each cell, from the mesh's triangles
    int attribute_count = 0;
    // attribute_count values for each cell in turn
    std::vector<double> attributes;
};

// Where a triangle cell is centered.
enum class TriangleCenter
{
    CENTROID,
    CIRCUMCENTER,
};

// The Voronoi grid of a conforming Delaunay mesh: a cell around each
// vertex, centered on it; a boundary vertex's cell is not convex where the
// boundary turns inward. Throws Error if the mesh is not Delaunay.
Grid voronoi_grid(const Mesh & mesh);

// A grid whose cells are the mesh's triangles.
Grid triangle_grid(const Mesh & mesh, TriangleCenter center);

// A grid of a conforming Delaunay mesh with the Voronoi cells of the given
// vertices, and of those of the obtuse triangles the cells reach into, the
// triangles without any of them as cells centered as given, and, from each
// triangle with some, the part their cells leave, centered on its centroid;
// one vertex's cell takes the corner up to its edges' midpoints. Throws
// Error if the mesh is not Delaunay or a vertex does not exist.
Grid hybrid_grid(const Mesh & mesh, const std::vector<int> & voronoi_vertices,
                 TriangleCenter center);

// The vertices of the segments with one of the markers, and those within a
// distance of those segments.
std::vector<int> feature_vertices(const Mesh & mesh, const std::vector<int> & markers,
                                  double distance);

// Throw Error if a point is not finite, a cell has fewer than 3 corners,
// refers to a vertex that does not exist, or has no area, or an array's size
// does not match the cell count.
void check_grid(const Grid & grid);

} // namespace triangle_utils

#endif
