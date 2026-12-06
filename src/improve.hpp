// Improving a mesh by moving vertices and flipping edges.

#ifndef TRIANGLE_UTILS_IMPROVE_HPP
#define TRIANGLE_UTILS_IMPROVE_HPP

#include <vector>

#include "mesh.hpp"

namespace triangle_utils
{

// Where a free vertex is moved toward.
enum class Smoothing
{
    // the average of its neighboring vertices
    LAPLACIAN,
    // the average of the centroids of its triangles, weighted by area
    CENTROIDAL,
    // the centroid of its Voronoi cell (Lloyd's algorithm)
    VORONOI,
};

// Options for improving.
struct ImproveOptions
{
    Smoothing smoothing = Smoothing::LAPLACIAN;
    // the largest angle to aim for in degrees, or 0 for none
    double maximum_angle = 0.0;
    // the smallest angle a move may leave in degrees, or 0 for the mesh's own
    double minimum_angle = 0.0;
    // the most sweeps over the vertices
    int iterations = 100;
    // the sweeps stop when no vertex moves farther than this fraction of
    // the mean edge length, or for Voronoi smoothing when the mean centroid
    // offset of the vertices that move is at most this
    double tolerance = 1e-4;
    // the fraction of the way to its Voronoi cell's centroid a vertex moves
    // in a sweep: 0.2 as in VOROGRIDGEN, or 1 as in Lloyd's algorithm
    double damping = 0.2;
    // whether the neighbors of fixed vertices, such as wells, are fixed too
    bool fix_beside_fixed = false;
};

// The mean and largest centroid offset of a mesh's vertices.
struct CentroidOffsets
{
    double mean = 0.0;
    double largest = 0.0;
    // the number of vertices measured
    int count = 0;
};

// The distances from the vertices inside a mesh, but those skipped, to the
// centroids of their Voronoi cells over the square roots of the cells' areas.
CentroidOffsets centroid_offsets(const Mesh & mesh, const std::vector<bool> & skipped = {});

// Improve a mesh by moving its vertices that are not fixed and flipping
// edges. Throws Error if the mesh or options are not valid, or triangles
// overlap.
Mesh improve_mesh(const Mesh & mesh, const ImproveOptions & options);

// Move each free vertex opposite a boundary edge at over 90 degrees onto the
// edge, at the foot of its perpendicular, so the Voronoi grid needs no
// circumcenter beyond the boundary and the vertex's cell is centered on it;
// the vertices keep their numbers, and edges flip to stay Delaunay even past
// an area limit. Throws Error if such a vertex is fixed or on the boundary.
Mesh move_to_boundary(const Mesh & mesh);

} // namespace triangle_utils

#endif
