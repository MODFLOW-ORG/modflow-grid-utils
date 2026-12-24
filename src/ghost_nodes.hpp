// Ghost-node correction data of layers, for the MODFLOW GNC package.

#ifndef MGU_GHOST_NODES_HPP
#define MGU_GHOST_NODES_HPP

#include <array>
#include <functional>
#include <optional>
#include <vector>

#include "connections.hpp"
#include "grid.hpp"
#include "layers.hpp"
#include "layer_grids.hpp"

namespace mgu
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

// The cells that share a corner with each cell, in increasing order.
std::vector<std::vector<int>> cells_around(const Grid & grid);

// The ghost node of a cell's connection, the index connection of its
// connections, in the cell, interpolated from two of the usable cells, in
// increasing order, that active accepts: none if the line between the centers
// is normal to the face, or tilted from it by no more than tolerance (as
// Layers::ghost_node_tolerance), and contributors of -1 if no two can
// interpolate it.
std::optional<GhostNode> connection_ghost_node(const Grid & grid, const Connections & connections,
                                               int cell, int connection,
                                               const std::vector<int> & usable,
                                               const std::function<bool(int)> & active,
                                               double tolerance);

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

} // namespace mgu

#endif
