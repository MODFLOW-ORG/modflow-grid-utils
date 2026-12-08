// Layers with their own grids: triangles split to nest, or Voronoi grids.

#ifndef TRIANGLE_UTILS_LAYER_GRIDS_HPP
#define TRIANGLE_UTILS_LAYER_GRIDS_HPP

#include <cstdint>
#include <vector>

#include "connections.hpp"
#include "grid.hpp"
#include "layers.hpp"

namespace triangle_utils
{

// the most times a cell can be split
constexpr int MAXIMUM_SPLIT_LEVEL = 16;
// the most cells a split grid can have, about 2 GB of cells
constexpr double MAXIMUM_SPLIT_CELLS = 1e7;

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
// Error if the grid is not valid, the levels do not match its cells, a level
// is negative or over MAXIMUM_SPLIT_LEVEL, the grid would have over
// MAXIMUM_SPLIT_CELLS cells, or a cell with a level above 0 is not a
// triangle.
SplitGrid split_grid(const Grid & base, const std::vector<int> & levels);

// A cell of one layer that overlaps a cell of the next.
struct Overlap
{
    // the layer cells, upper first
    int upper = 0;
    int lower = 0;
    // the area they share
    double area = 0.0;
};

// Layers with their own grids; values of each layer's cells are layer by
// layer, from offsets[layer].
struct LayerGrids
{
    // each layer's grid; a Voronoi grid has no split data
    std::vector<SplitGrid> grids;
    // layer count + 1 values: the first layer cell of each layer
    std::vector<int> offsets;
    // the top and bottom of each layer cell
    std::vector<double> top;
    std::vector<double> bottom;
    // > 0 active, 0 not in the model, < 0 vertical pass-through, with the
    // pass-through cells the minimum thickness made
    std::vector<int> idomain;
    // the area of each layer cell
    std::vector<double> areas;
    // the cells of each layer that overlap cells of the next, in order of
    // the upper cell and then the lower
    std::vector<Overlap> overlaps;
    // the active cells connected vertically, directly or through
    // pass-through cells, with the area they share, in the same order
    std::vector<Overlap> vertical;
};

// Layers of split grids of a base grid, levels[layer] giving each base
// cell's level in the layer, from the top of each cell of the first layer
// and the bottom of each layer cell; idomain is all 1 if empty, and an
// active cell thinner than minimum_thickness, if positive, passes flow
// through. A cell's top is the mean of the bottoms above it, by area. Throws
// Error as split_grid() and layer_grid() do, or if a cell is not a triangle,
// is around a vertex, or is not centered on its centroid.
LayerGrids split_layers(const Grid & base, const std::vector<std::vector<int>> & levels,
                        const std::vector<double> & top, const std::vector<double> & bottoms,
                        const std::vector<int> & idomain, double minimum_thickness = 0.0);

// Layers of Voronoi grids of the same model area, one for each layer, as
// split_layers() takes their values; a cell overlaps the cells of the next
// layer its polygon shares area with. Throws Error if a grid is not valid
// or not a Voronoi grid, if a cell is not wholly over the layer below and
// under the layer above, or as split_layers() does.
LayerGrids voronoi_layers(const std::vector<Grid> & grids, const std::vector<double> & top,
                          const std::vector<double> & bottoms, const std::vector<int> & idomain,
                          double minimum_thickness = 0.0);

// Layers of grids of the same model area, one for each layer, such as
// quadtrees refined differently in each layer, as voronoi_layers() takes
// them without the Voronoi check. Throws Error as voronoi_layers() does.
LayerGrids stacked_layers(const std::vector<Grid> & grids, const std::vector<double> & top,
                          const std::vector<double> & bottoms, const std::vector<int> & idomain,
                          double minimum_thickness = 0.0);

// The overlaps of layers, as LayerGrids holds them.
std::vector<Overlap> layer_overlaps(const LayerGrids & layers);

// The DISU data of layers with their own grids, with each layer's
// connections; a vertical one's HWVA is the area its cells share.
Disu layer_grids_disu(const LayerGrids & layers, const std::vector<Connections> & connections);

} // namespace triangle_utils

#endif
