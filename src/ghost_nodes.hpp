// Ghost-node correction data of layers, for the MODFLOW GNC package.

#ifndef TRIANGLE_UTILS_GHOST_NODES_HPP
#define TRIANGLE_UTILS_GHOST_NODES_HPP

#include <array>
#include <vector>

#include "connections.hpp"
#include "grid.hpp"
#include "layers.hpp"

namespace triangle_utils
{

// A ghost node in a cell for its connection to another cell, its head
// interpolated from the cell's and two contributing cells'; cells are in the
// layers (layer * cell_count + cell).
struct GhostNode
{
    int cell = 0;
    int other = 0;
    std::array<int, 2> contributors{};
    // the weight of each contributing cell; the cell's own is 1 less their sum
    std::array<double, 2> weights{};
};

// The ghost nodes of layers.
struct GhostNodes
{
    std::vector<GhostNode> nodes;
    // the ghost nodes no two active cells around their cell can interpolate
    // or extrapolate
    int left_out = 0;
};

// The ghost nodes of the horizontal connections between active cells whose
// centers are not on a line normal to their face, one for each: in one of
// its cells, on the line through the other cell's center normal to the face,
// as far from the face as its own cell's center, so the flow between it and
// the other center is that of a linear head. Its head is interpolated from
// its cell's and two active cells sharing a corner with it, choosing the
// cell and the triangle that hold it with the largest weight of its own
// cell, or extrapolated, with no weight below -0.5, where none holds it. A
// Voronoi grid has none. Throws Error if the connections or layers do not
// match the grid.
GhostNodes layer_ghost_nodes(const Grid & grid, const Connections & connections,
                             const Layers & layers);

} // namespace triangle_utils

#endif
