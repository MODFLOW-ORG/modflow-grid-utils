// Layers of a grid split into the submodels of a MODFLOW 6 simulation, with
// the GWF-GWF exchanges between them.

#ifndef MGU_SUBMODELS_HPP
#define MGU_SUBMODELS_HPP

#include <array>
#include <vector>

#include "connections.hpp"
#include "geometry.hpp"
#include "grid.hpp"
#include "layers.hpp"

namespace mgu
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
// the other in the same layer, or with full connectivity in any layer whose
// elevations overlap.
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
    // IHC, 1 horizontal or 2 vertically staggered (full connectivity)
    std::vector<int> directions;
    // CL1 and CL2, the distance from each cell's center to the face, HWVA,
    // the face's width, and ANGLDEGX, the direction of its normal out of the
    // first submodel's cell
    std::vector<double> distances1;
    std::vector<double> distances2;
    std::vector<double> widths;
    std::vector<double> angles;
    // each connection's ghost node, which MODFLOW 6 puts in the first
    // submodel's cell: its two contributing cells in that submodel's layers,
    // or -1 where the connection needs none or no two of that submodel's
    // active cells interpolate it, and their weights
    std::vector<std::array<int, 2>> ghost_cells;
    std::vector<std::array<double, 2>> ghost_weights;
    // the connections that need a ghost node but have none
    int ghost_left_out = 0;
};

// Layers of a grid split into submodels.
struct Submodels
{
    std::vector<Submodel> models;
    // one for each pair of submodels with connected active cells, in order
    // of the pair
    std::vector<Exchange> exchanges;
};

// The polygon, numbered from 0, that holds the centroid of each cell's
// area, such as the basin of each cell of joined basins' grid; the first
// that holds it. Throws Error if a polygon has under 3 points or a centroid
// is in none.
std::vector<int> cell_polygons(const Grid & grid, const std::vector<Chain> & polygons);

// Split layers of a grid into submodels, given the submodel of each cell,
// numbered from 0; a cell is in its submodel in every layer. Throws Error
// if the sizes do not match, a submodel number is negative or not below the
// cell count, or a submodel has no cells.
Submodels split_layers(const Grid & grid, const Connections & connections, const Layers & layers,
                       const std::vector<int> & model_of_cell);

} // namespace mgu

#endif
