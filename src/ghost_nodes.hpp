// Ghost-node correction data of layers, for the MODFLOW GNC package.

#ifndef TRIANGLE_UTILS_GHOST_NODES_HPP
#define TRIANGLE_UTILS_GHOST_NODES_HPP

#include <array>
#include <vector>

#include "connections.hpp"
#include "grid.hpp"
#include "layers.hpp"
#include "layer_grids.hpp"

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
// centers are not on a line normal to their face, one for each. Throws Error
// if the connections or layers do not match the grid.
GhostNodes layer_ghost_nodes(const Grid & grid, const Connections & connections,
                             const Layers & layers);

// The ghost nodes of layers with their own grids, horizontal and vertical.
// A vertical one is in the larger cell at the other's center, or the other
// way where the larger cannot interpolate it.
GhostNodes layer_grids_ghost_nodes(const LayerGrids & layers,
                                   const std::vector<Connections> & connections);

} // namespace triangle_utils

#endif
