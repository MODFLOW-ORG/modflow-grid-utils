// Layers whose grids split a base grid's triangles to different levels.

#ifndef TRIANGLE_UTILS_SPLIT_LAYERS_HPP
#define TRIANGLE_UTILS_SPLIT_LAYERS_HPP

#include <cstdint>
#include <vector>

#include "connections.hpp"
#include "grid.hpp"
#include "layers.hpp"

namespace triangle_utils
{

// the most times a cell can be split
constexpr int MAXIMUM_SPLIT_LEVEL = 16;

// A grid whose cells are a base grid's cells, the triangles split into four
// at their edges' midpoints a number of times, so every cell lies inside one
// cell of a grid split fewer times.
struct SplitGrid
{
    Grid grid;
    // the base cell of each cell
    std::vector<int> base_cells;
    // the times each cell's base cell was split to make it
    std::vector<int> levels;
    // which of the four parts the cell is at each split, two bits each, the
    // first split highest
    std::vector<std::uint64_t> paths;
};

// The grid of a base grid with each cell split levels[cell] times; a cell
// beside a split one takes the midpoints on its sides as corners. Throws
// Error if the grid is not valid, a level is negative or over
// MAXIMUM_SPLIT_LEVEL, or a cell with a level above 0 is not a triangle.
SplitGrid split_grid(const Grid & base, const std::vector<int> & levels);

// Layers whose grids split the same base grid; values of each layer's cells
// are layer by layer, from offsets[layer].
struct SplitLayers
{
    std::vector<SplitGrid> grids;
    // layer count + 1 values: the first layer cell of each layer
    std::vector<int> offsets;
    // the top and bottom of each layer cell
    std::vector<double> top;
    std::vector<double> bottom;
    // > 0 active, 0 not in the model
    std::vector<int> idomain;
};

// Layers of split grids of a base grid, levels[layer] giving each base
// cell's level in the layer, from the top of each cell of the first layer
// and the bottom of each layer cell; idomain is all 1 if empty. A cell's top
// is the mean of the bottoms above it, by area. Throws Error as split_grid()
// does, or if a size does not match, a value is not finite, an idomain is
// negative, or an active cell is not thicker than 0.
SplitLayers split_layers(const Grid & base, const std::vector<std::vector<int>> & levels,
                         const std::vector<double> & top, const std::vector<double> & bottoms,
                         const std::vector<int> & idomain);

// A cell of one layer that overlaps a cell of the next: the smaller lies
// inside the larger.
struct Overlap
{
    // the layer cells, upper first
    int upper = 0;
    int lower = 0;
    // the area of the smaller
    double area = 0.0;
};

// The cells of each layer that overlap cells of the next, in order of the
// upper cell and then the lower.
std::vector<Overlap> layer_overlaps(const SplitLayers & layers);

// The DISU data of split layers, with the connections of each layer's grid:
// a node connects to the active cells beside it and to the active cells of
// the layers above and below that overlap it, with the overlap's area as
// HWVA and half of each node's thickness as CL12.
Disu split_disu(const SplitLayers & layers, const std::vector<Connections> & connections);

} // namespace triangle_utils

#endif
