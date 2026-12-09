// Joining meshes that share vertices along their seams into one mesh.

#ifndef MGU_JOIN_HPP
#define MGU_JOIN_HPP

#include <vector>

#include "mesh.hpp"

namespace mgu
{

// Join meshes into one, a vertex of one within merge_distance of a vertex of
// another becoming one vertex. Throws Error if the meshes differ in their
// attribute count, a seam has a vertex on one side only, an edge is in more
// than two triangles, or an edge is not Delaunay.
Mesh join_meshes(const std::vector<const Mesh *> & meshes, double merge_distance);

} // namespace mgu

#endif
