// Grids of a structured model's rectangles, and grids merged from pieces.

#ifndef TRIANGLE_UTILS_STRUCTURED_HPP
#define TRIANGLE_UTILS_STRUCTURED_HPP

#include <vector>

#include "grid.hpp"

namespace triangle_utils
{

// How each rectangle of a structured grid is divided.
enum class RectangleParts
{
    // the rectangle as one cell
    WHOLE,
    // two triangles, split by the diagonal from its upper left corner
    TWO,
    // four triangles, around its center
    FOUR,
};

// The grid of the rectangles of DIS column and row widths, numbered row by
// row from the top, or each divided into triangles.
Grid structured_grid(const std::vector<double> & delr, const std::vector<double> & delc,
                     double x_origin, double y_origin, RectangleParts parts);

// One grid of the cells of several, a vertex on another cell's side becoming
// its corner; each cell's source is its index in the grids' cells in turn.
Grid merge_grids(const std::vector<Grid> & grids, double tolerance);

} // namespace triangle_utils

#endif
