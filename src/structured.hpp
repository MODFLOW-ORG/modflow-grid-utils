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

// The grid of the rectangles of DIS column widths (delr, along x) and row
// widths (delc, along y), its lower left corner at the origin, cells
// numbered row by row from the top, as MODFLOW numbers them, each centered
// on its centroid; a divided rectangle's triangles are numbered in turn.
// Throws Error if a width is not finite and positive or there is none.
Grid structured_grid(const std::vector<double> & delr, const std::vector<double> & delc,
                     double x_origin, double y_origin, RectangleParts parts);

// One grid of the cells of several, keeping their centers: vertices within
// tolerance of each other are one, and a vertex on another cell's side
// becomes a corner of that cell, so the cells share faces. Each cell's
// source is its index in the grids' cells one grid after another. Throws
// Error if a grid is not valid or tolerance is negative or not finite.
Grid merge_grids(const std::vector<Grid> & grids, double tolerance);

} // namespace triangle_utils

#endif
