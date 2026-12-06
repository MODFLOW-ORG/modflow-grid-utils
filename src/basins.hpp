// The geometry of basins meshed on their own and joined with their divides on
// cell faces.

#ifndef TRIANGLE_UTILS_BASINS_HPP
#define TRIANGLE_UTILS_BASINS_HPP

#include <vector>

#include "geometry.hpp"

namespace triangle_utils
{

// The geometry of each basin, meshed with boundary_points false, so the
// joined meshes put the divides on the faces of a Voronoi grid. The basins
// are polygons that cover one domain without holes and share their common
// edges point for point, and each divide is an open line, with the spacing
// of its vertex pairs, along the edges two basins share, between the outer
// boundary and junctions; the basins' spacing is not used. The cells along a
// divide are built in the lowest-numbered basin beside it. The outer
// boundary is split at the smallest divide spacing and nowhere else, so the
// basins are meshed with a maximum area and minimum angle triangles of that
// spacing can meet. Throws Error if a divide leaves the edges two basins
// share or the divides do not split the domain into the basins.
std::vector<Geometry> basin_geometries(const std::vector<Chain> & basins,
                                       const std::vector<Chain> & divides);

// The divides of basins that share their common edges point for point: the
// runs of edges two basins share, each from a junction where three or more
// basins meet, or the outer boundary, to the next, with the spacing. Throws
// Error if the spacing is not positive, an edge is in more than two basins,
// or a basin is inside another.
std::vector<Chain> shared_divides(const std::vector<Chain> & basins, double spacing);

} // namespace triangle_utils

#endif
