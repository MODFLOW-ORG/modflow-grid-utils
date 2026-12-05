// Refining a mesh: smaller triangles by area, and better shaped ones by
// minimum and maximum angle.

#ifndef TRIANGLE_UTILS_REFINE_HPP
#define TRIANGLE_UTILS_REFINE_HPP

#include <cstddef>
#include <vector>

#include "mesh.hpp"

namespace triangle_utils
{

// Options for refining.
struct RefineOptions
{
    // the largest triangle area, or no limit if 0; the mesh's area limits
    // apply as well
    double maximum_area = 0.0;
    // the smallest angle in degrees, at most 34, or no limit if 0
    double minimum_angle = 0.0;
    // the largest angle in degrees, over 60 and under 180, or no limit if 0;
    // Triangle can reach about 95 to 100 degrees, not 90
    double maximum_angle = 0.0;
    // the most times a triangle is flagged for splitting for the maximum
    // angle; after them, refining for it stops, since it may never finish
    int maximum_angle_splits = 100000;
    // whether every triangle is Delaunay (Triangle's D switch)
    bool conforming_delaunay = false;
};

// Refine a mesh with Triangle, keeping its boundary and segments. Throws
// Error if the options are not valid, the triangles overlap, a segment is not
// an edge, or Triangle cannot refine the mesh.
Mesh refine_mesh(const Mesh & mesh, const RefineOptions & options);

// The area limit of each triangle that keeps the change of a field across it,
// linear between its vertices' values, to at most change: the area of an
// equilateral triangle across which the field changes by change, no smaller
// than minimum_area, and no larger than the mesh's own limit. A triangle
// where the field is flat keeps its own limit, 0 for none. Throws Error if
// there is not one finite value for each vertex, or change or minimum_area
// is not valid.
std::vector<double> field_area_limits(const Mesh & mesh, const std::vector<double> & values,
                                      double change, double minimum_area);

// The number of triangles with an angle over the limit in degrees.
std::size_t count_angles_over(const Mesh & mesh, double limit);

} // namespace triangle_utils

#endif
