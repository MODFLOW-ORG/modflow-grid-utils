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
    // the centroid of its Voronoi cell (Lloyd's algorithm), a damped step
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
    // the mean edge length
    double tolerance = 1e-4;
    // whether the neighbors of fixed vertices, such as wells, are fixed too
    bool fix_beside_fixed = false;
};

// The distances from the vertices inside a mesh to the centroids of their
// Voronoi cells, each divided by the square root of its cell's area, leaving
// out those skipped; 0 if there are none.
struct CentroidOffsets
{
    double mean = 0.0;
    double largest = 0.0;
};

CentroidOffsets centroid_offsets(const Mesh & mesh, const std::vector<bool> & skipped = {});

// Improve a mesh by moving its vertices that are not fixed and flipping
// edges; Voronoi smoothing also stops when the mean centroid offset of the
// vertices that move is at most the tolerance. Throws Error if the mesh or options are not valid.
Mesh improve_mesh(const Mesh & mesh, const ImproveOptions & options);

} // namespace triangle_utils

#endif
