// Grids of a structured model's rectangles, and grids merged from pieces.

#ifndef TRIANGLE_UTILS_STRUCTURED_HPP
#define TRIANGLE_UTILS_STRUCTURED_HPP

#include <utility>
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

// A polygon of a domain, or a hole in it.
struct DomainPolygon
{
    std::vector<Point> points;
    bool hole = false;
};

// The rectangles of DIS column and row widths in a domain, inside its
// polygons and outside its holes, numbered row by row from the top, each
// its rectangle's source: those whose center is in it, or with clip, those
// with over minimum_fraction of their area in it, cut to it. Throws Error if
// a polygon has under 3 points, the domain holds no rectangle, or with clip
// one polygon crosses a rectangle more than once, two cross one, or one
// lies inside one.
Grid domain_grid(const std::vector<double> & delr, const std::vector<double> & delc,
                 double x_origin, double y_origin, const std::vector<DomainPolygon> & rings,
                 bool clip, double minimum_fraction);

// A feature a quadtree grid is refined at: a point, a line, or a polygon,
// and the level its cells are split to.
struct QuadtreeFeature
{
    enum Kind
    {
        POINT,
        LINE,
        POLYGON
    } kind = POINT;
    std::vector<Point> points;
    int level = 1;
};

// The quadtree grid of the rectangles of DIS column and row widths: each
// split into four, level by level, where a feature is, until its level,
// cells sharing a face at most one level apart, in a domain as domain_grid()
// keeps them (no domain if rings is empty). Cells are numbered by rectangle,
// row by row, then NW, NE, SW, and SE within it; each cell's source is its
// rectangle and its attribute its level. Throws Error as domain_grid() does,
// or if a level is under 0 or over 20.
Grid quadtree_grid(const std::vector<double> & delr, const std::vector<double> & delc,
                   double x_origin, double y_origin, const std::vector<QuadtreeFeature> & features,
                   const std::vector<DomainPolygon> & rings, bool clip, double minimum_fraction);

// The quadtree grids of layers of the same rectangles, each split where its
// layer's features are, cells sharing a face in a layer or with the layers
// above and below at most one level apart, as quadtree_grid() splits them.
std::vector<Grid>
quadtree_layer_grids(const std::vector<double> & delr, const std::vector<double> & delc,
                     double x_origin, double y_origin,
                     const std::vector<std::vector<QuadtreeFeature>> & layer_features,
                     const std::vector<DomainPolygon> & rings, bool clip, double minimum_fraction);

// Widths of DIS columns or rows from start to end, the smallest width over
// each feature, a point (low equal to high) on a cell's center or a line's
// span covered, growing by at most growth away from them up to largest
// where the room between features and ends allows.
// Throws Error if the values are not finite and ordered, or growth is not over
// 1; warns if growth is over 1.5.
std::vector<double> graded_widths(double start, double end,
                                  const std::vector<std::pair<double, double>> & features,
                                  double smallest, double growth, double largest);

// One grid of the cells of several, a vertex on another cell's side becoming
// its corner; each cell's source is its index in the grids' cells in turn.
Grid merge_grids(const std::vector<Grid> & grids, double tolerance);

} // namespace triangle_utils

#endif
