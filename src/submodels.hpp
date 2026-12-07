// Layers of a grid split into the submodels of a MODFLOW 6 simulation, with
// the GWF-GWF exchanges between them.

#ifndef TRIANGLE_UTILS_SUBMODELS_HPP
#define TRIANGLE_UTILS_SUBMODELS_HPP

#include <vector>

#include "connections.hpp"
#include "grid.hpp"
#include "layers.hpp"

namespace triangle_utils
{

// One submodel: its cells of the whole grid, in order, and its own grid,
// connections, layers, and DISU data, numbered from 0 within it.
struct Submodel
{
    // the whole grid's cell of each of the submodel's cells
    std::vector<int> cells;
    Grid grid;
    Connections connections;
    Layers layers;
    Disu disu;
};

// The GWF-GWF exchange between two submodels, first < second: a connection
// for each face that an active cell of one shares with an active cell of
// the other in the same layer.
struct Exchange
{
    int first = 0;
    int second = 0;
    // each connection's cell in each submodel's layers
    // (layer * cell_count + cell), and its DISU node
    std::vector<int> cells1;
    std::vector<int> cells2;
    std::vector<int> nodes1;
    std::vector<int> nodes2;
    // CL1 and CL2, the distance from each cell's center to the face, HWVA,
    // the face's width, and ANGLDEGX, the direction of its normal out of the
    // first submodel's cell
    std::vector<double> distances1;
    std::vector<double> distances2;
    std::vector<double> widths;
    std::vector<double> angles;
};

// Layers of a grid split into submodels.
struct Submodels
{
    std::vector<Submodel> models;
    // one for each pair of submodels with active cells in the same layer
    // that share a face, in order of the pair
    std::vector<Exchange> exchanges;
};

// Split layers of a grid into submodels, given the submodel of each cell,
// numbered from 0; a cell is in its submodel in every layer. Throws Error
// if the sizes do not match, a submodel number is negative or not below the
// cell count, or a submodel has no cells.
Submodels split_layers(const Grid & grid, const Connections & connections, const Layers & layers,
                       const std::vector<int> & model_of_cell);

} // namespace triangle_utils

#endif
