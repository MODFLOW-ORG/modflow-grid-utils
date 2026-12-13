// Tests structured and merged grids: rectangles numbered from the top row,
// divided into two or four triangles that tile them, and grids merged so a
// vertex on another cell's side becomes its corner and the cells connect,
// with vertices within the tolerance made one; rectangles in a domain, kept
// by their centers or cut to it, tile the domain.

#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "error.hpp"
#include "structured.hpp"

using namespace mgu;

namespace
{

constexpr double TOLERANCE = 1e-12;

// A domain of one polygon.
std::vector<DomainPolygon> rings_of(const std::vector<Point> & points)
{
    return {{points, false}};
}

double area(const Grid & grid, std::size_t cell)
{
    const auto & corners = grid.cells[cell];
    double sum = 0.0;
    for (std::size_t i = 0; i < corners.size(); i++)
    {
        const Point & a = grid.vertices[corners[i]];
        const Point & b = grid.vertices[corners[(i + 1) % corners.size()]];
        sum += a.x * b.y - b.x * a.y;
    }
    return 0.5 * sum;
}

} // namespace

TEST(Structured, RectanglesFromTheTopRow)
{
    const Grid grid = structured_grid({1.0, 2.0}, {3.0, 1.0}, 10.0, 20.0, RectangleParts::WHOLE);
    ASSERT_EQ(grid.cells.size(), 4u);
    // the first cell is the upper left, clockwise, so its area is negative
    EXPECT_NEAR(grid.centers[0].x, 10.5, TOLERANCE);
    EXPECT_NEAR(grid.centers[0].y, 22.5, TOLERANCE);
    EXPECT_NEAR(area(grid, 0), -3.0, TOLERANCE);
    EXPECT_NEAR(grid.centers[3].x, 12.0, TOLERANCE);
    EXPECT_NEAR(grid.centers[3].y, 20.5, TOLERANCE);
    EXPECT_EQ(connect_cells(grid).cells.size(), 8u);
}

TEST(Structured, TrianglesTileTheRectangles)
{
    for (const auto parts : {RectangleParts::TWO, RectangleParts::FOUR})
    {
        const Grid grid = structured_grid({1.0, 2.0}, {3.0, 1.0}, 0.0, 0.0, parts);
        const std::size_t per = parts == RectangleParts::TWO ? 2 : 4;
        ASSERT_EQ(grid.cells.size(), 4 * per);
        double total = 0.0;
        for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        {
            EXPECT_LT(area(grid, cell), 0.0);
            total += area(grid, cell);
            EXPECT_EQ(grid.sources[cell], static_cast<int>(cell / per));
        }
        EXPECT_NEAR(total, -12.0, TOLERANCE);
        EXPECT_NO_THROW(connect_cells(grid));
    }
}

TEST(Structured, InvalidWidthsAreErrors)
{
    EXPECT_THROW(structured_grid({}, {1.0}, 0.0, 0.0, RectangleParts::WHOLE), Error);
    EXPECT_THROW(structured_grid({1.0, 0.0}, {1.0}, 0.0, 0.0, RectangleParts::WHOLE), Error);
    EXPECT_THROW(structured_grid({1.0}, {NAN}, 0.0, 0.0, RectangleParts::WHOLE), Error);
}

TEST(Structured, MergedCellsShareFaces)
{
    // a coarse cell of side 2 beside two fine cells of side 1, the fine
    // grid's shared corner on the coarse cell's side
    const Grid coarse = structured_grid({2.0}, {2.0}, 0.0, 0.0, RectangleParts::WHOLE);
    const Grid fine = structured_grid({1.0}, {1.0, 1.0}, 2.0, 0.0, RectangleParts::WHOLE);
    const Grid merged = merge_grids({coarse, fine}, 0.0);
    ASSERT_EQ(merged.cells.size(), 3u);
    EXPECT_EQ(merged.vertices.size(), 8u);
    // the coarse cell takes the midpoint of its east side
    EXPECT_EQ(merged.cells[0].size(), 5u);
    EXPECT_EQ(merged.sources, (std::vector<int>{0, 1, 2}));
    const Connections connections = connect_cells(merged);
    EXPECT_EQ(connections.offsets[1] - connections.offsets[0], 2);
    EXPECT_NEAR(connections.widths[0] + connections.widths[1], 2.0, TOLERANCE);
}

TEST(Structured, VerticesWithinTheToleranceAreOne)
{
    const Grid left = structured_grid({1.0}, {1.0}, 0.0, 0.0, RectangleParts::WHOLE);
    const Grid right = structured_grid({1.0}, {1.0}, 1.0 + 1e-6, 0.0, RectangleParts::WHOLE);
    EXPECT_EQ(merge_grids({left, right}, 0.0).vertices.size(), 8u);
    const Grid merged = merge_grids({left, right}, 1e-5);
    EXPECT_EQ(merged.vertices.size(), 6u);
    EXPECT_EQ(connect_cells(merged).cells.size(), 2u);
    EXPECT_THROW(merge_grids({left}, -1.0), Error);
    EXPECT_THROW(merge_grids({}, 0.0), Error);
}

TEST(Structured, ThinCellKeepsItsCornersOffItsSides)
{
    // vertex 2 is 0.3 from side 0-1 of the cell it is a corner of
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {10.0, 0.0}, {5.0, 0.3}, {5.0, 5.0}};
    grid.cells = {{0, 2, 1}, {2, 0, 3}};
    grid.centers = {{5.0, 0.1}, {3.3, 1.8}};
    const Grid merged = merge_grids({grid}, 0.5);
    EXPECT_EQ(merged.cells[0].size(), 3u);
    EXPECT_NO_THROW(check_grid(merged));
}

TEST(Structured, UnusedVerticesAreLeftOut)
{
    // a 3 by 1 row with its middle cell taken out, and two fine cells in the
    // hole; the coarse grid's corners of the hole are used, its others not
    Grid coarse = structured_grid({1.0, 1.0, 1.0}, {2.0}, 0.0, 0.0, RectangleParts::WHOLE);
    coarse.cells.erase(coarse.cells.begin() + 1);
    coarse.centers.erase(coarse.centers.begin() + 1);
    coarse.sources.erase(coarse.sources.begin() + 1);
    // a vertex of no cell, in the middle of the hole
    coarse.vertices.push_back({1.5, 1.0});
    const Grid fine = structured_grid({1.0}, {1.0, 1.0}, 1.0, 0.0, RectangleParts::WHOLE);
    const Grid merged = merge_grids({coarse, fine}, 0.0);
    EXPECT_EQ(merged.vertices.size(), 10u);
    for (const auto & corners : merged.cells)
        for (const int vertex : corners)
            EXPECT_FALSE(merged.vertices[vertex].x == 1.5 && merged.vertices[vertex].y == 1.0);
}

TEST(Structured, AttributesAreKeptWhereEveryGridHasAsMany)
{
    Grid left = structured_grid({1.0}, {1.0}, 0.0, 0.0, RectangleParts::WHOLE);
    Grid right = structured_grid({1.0}, {1.0}, 1.0, 0.0, RectangleParts::WHOLE);
    left.attribute_count = right.attribute_count = 2;
    left.attributes = {1.0, 2.0};
    right.attributes = {3.0, 4.0};
    const Grid merged = merge_grids({left, right}, 0.0);
    EXPECT_EQ(merged.attribute_count, 2);
    EXPECT_EQ(merged.attributes, (std::vector<double>{1.0, 2.0, 3.0, 4.0}));
    right.attribute_count = 1;
    right.attributes = {3.0};
    const Grid fewer = merge_grids({left, right}, 0.0);
    EXPECT_EQ(fewer.attribute_count, 0);
    EXPECT_TRUE(fewer.attributes.empty());
    // a count its attributes do not fill is an error
    right.attribute_count = 2;
    EXPECT_THROW(merge_grids({left, right}, 0.0), Error);
}

TEST(Structured, DomainKeepsTheRectanglesCenteredInIt)
{
    // a triangle, clockwise, over 4 by 4 unit squares
    const std::vector<Point> domain{{0.0, 0.0}, {0.0, 4.0}, {4.0, 0.0}};
    const Grid grid = domain_grid({1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0, 1.0}, 0.0, 0.0,
                                  rings_of(domain), false, 0.0);
    // the squares below the diagonal, numbered from the top row
    EXPECT_EQ(grid.sources, (std::vector<int>{4, 8, 9, 12, 13, 14}));
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        EXPECT_NEAR(area(grid, cell), -1.0, TOLERANCE);
}

TEST(Structured, CutCellsTileTheDomain)
{
    const std::vector<Point> domain{{0.0, 0.0}, {0.0, 4.0}, {4.0, 0.0}};
    const Grid grid = domain_grid({1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0, 1.0}, 0.0, 0.0,
                                  rings_of(domain), true, 0.0);
    // the 6 squares below the diagonal and the 4 halves on it
    EXPECT_EQ(grid.sources, (std::vector<int>{0, 4, 5, 8, 9, 10, 12, 13, 14, 15}));
    double total = 0.0;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        // clockwise
        EXPECT_LT(area(grid, cell), 0.0);
        total += area(grid, cell);
    }
    EXPECT_NEAR(total, -8.0, TOLERANCE);
    // the same cells from the domain counterclockwise
    const Grid reversed = domain_grid({1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0, 1.0}, 0.0, 0.0,
                                      rings_of({{0.0, 0.0}, {4.0, 0.0}, {0.0, 4.0}}), true, 0.0);
    EXPECT_EQ(reversed.sources, grid.sources);
    // the half on the diagonal is centered on its centroid
    EXPECT_NEAR(grid.centers[0].x, 1.0 / 3.0, TOLERANCE);
    EXPECT_NEAR(grid.centers[0].y, 3.0 + 1.0 / 3.0, TOLERANCE);
    const Connections connections = connect_cells(grid);
    // 3 faces in each of the 4 rows and columns of the staircase, less the
    // outer ones: 6 between squares and 6 between squares and halves
    EXPECT_EQ(connections.cells.size(), 2u * 12u);
}

TEST(Structured, CutCellsBelowTheFractionAreLeftOut)
{
    // 0.1 of the top row's squares
    const std::vector<Point> domain{{0.0, 0.0}, {0.0, 1.1}, {2.0, 1.1}, {2.0, 0.0}};
    const Grid kept = domain_grid({1.0, 1.0}, {1.0, 1.0}, 0.0, 0.0, rings_of(domain), true, 0.0);
    EXPECT_EQ(kept.cells.size(), 4u);
    const Grid left = domain_grid({1.0, 1.0}, {1.0, 1.0}, 0.0, 0.0, rings_of(domain), true, 0.5);
    EXPECT_EQ(left.sources, (std::vector<int>{2, 3}));
}

TEST(Structured, DomainPointsByCornersAreCorners)
{
    // a domain point 1e-12 from a corner is the corner, so the cut cell is
    // in one piece and its neighbors take the same corner
    const Grid one = domain_grid({1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, 0.0, 0.0,
                                 rings_of({{2.999999999999, 1.999999999999},
                                           {1.5, 1.5},
                                           {3.500000000001, 6.500000000001},
                                           {-1e-12, 1.000000000001},
                                           {4.0, 1.499999999999},
                                           {4.0, 2.499999999999}}),
                                 true, 0.0);
    EXPECT_FALSE(one.cells.empty());
    const Grid two = domain_grid({1.0, 1.0}, {1.0, 1.0, 1.0, 1.0}, 0.0, 0.0,
                                 rings_of({{0.999999999999, 3.0},
                                           {1.499999999999, 7.0},
                                           {0.499999999999, 6.000000000001},
                                           {0.499999999999, 5.500000000001}}),
                                 true, 0.0);
    for (const auto & corners : two.cells)
        for (std::size_t i = 0; i < corners.size(); i++)
            for (std::size_t j = i + 1; j < corners.size(); j++) EXPECT_NE(corners[i], corners[j]);
}

TEST(Structured, DomainErrors)
{
    const std::vector<double> widths{1.0, 1.0};
    EXPECT_THROW(
        domain_grid(widths, widths, 0.0, 0.0, rings_of({{0.0, 0.0}, {1.0, 1.0}}), false, 0.0),
        Error);
    // far from the grid
    EXPECT_THROW(domain_grid(widths, widths, 0.0, 0.0,
                             rings_of({{10.0, 10.0}, {10.0, 11.0}, {11.0, 10.0}}), false, 0.0),
                 Error);
    const std::vector<Point> square{{0.0, 0.0}, {0.0, 2.0}, {2.0, 2.0}, {2.0, 0.0}};
    EXPECT_THROW(domain_grid(widths, widths, 0.0, 0.0, rings_of(square), true, 1.0), Error);
    // a notch that splits the upper right square in two
    const std::vector<Point> notched{{0.0, 0.0}, {0.0, 2.0}, {1.4, 2.0}, {1.4, 0.8},
                                     {1.6, 0.8}, {1.6, 2.0}, {2.0, 2.0}, {2.0, 0.0}};
    try
    {
        domain_grid(widths, widths, 0.0, 0.0, rings_of(notched), true, 0.0);
        FAIL() << "no error";
    }
    catch (const Error & error)
    {
        EXPECT_NE(std::string(error.what()).find("row 1, column 2 more than once"),
                  std::string::npos);
    }
}

TEST(Structured, HolesAreLeftOut)
{
    // a 4 by 4 square with a hole over the middle 2 by 2 squares, and one
    // crossing the upper left square's corner
    const std::vector<DomainPolygon> domain{
        {{{0.0, 0.0}, {0.0, 4.0}, {4.0, 4.0}, {4.0, 0.0}}, false},
        {{{1.0, 1.0}, {1.0, 3.0}, {3.0, 3.0}, {3.0, 1.0}}, true}};
    const std::vector<double> widths{1.0, 1.0, 1.0, 1.0};
    const Grid kept = domain_grid(widths, widths, 0.0, 0.0, domain, false, 0.0);
    EXPECT_EQ(kept.cells.size(), 12u);
    std::vector<DomainPolygon> corner = domain;
    corner[1].points = {{1.5, 2.5}, {1.5, 3.5}, {2.5, 3.5}, {2.5, 2.5}};
    const Grid cut = domain_grid(widths, widths, 0.0, 0.0, corner, true, 0.0);
    // the four squares around the hole lose a quarter each
    double total = 0.0;
    for (std::size_t cell = 0; cell < cut.cells.size(); cell++) total += area(cut, cell);
    EXPECT_EQ(cut.cells.size(), 16u);
    EXPECT_NEAR(total, -15.0, TOLERANCE);
    // a hole inside one square would leave it with a hole
    corner[1].points = {{1.2, 1.2}, {1.2, 1.8}, {1.8, 1.8}, {1.8, 1.2}};
    EXPECT_THROW(domain_grid(widths, widths, 0.0, 0.0, corner, true, 0.0), Error);
    // overlapping holes leave out both
    std::vector<DomainPolygon> overlapping = domain;
    overlapping.push_back({{{2.0, 1.0}, {2.0, 3.0}, {3.6, 3.0}, {3.6, 1.0}}, true});
    EXPECT_EQ(domain_grid(widths, widths, 0.0, 0.0, overlapping, false, 0.0).cells.size(), 10u);
}

TEST(Structured, GradedWidthsGrowFromTheFeatures)
{
    // a point at 300 and a line from 600 to 700, from 0 to 1000
    const std::vector<double> widths =
        graded_spacing(0.0, 1000.0, {{300.0, 300.0}, {600.0, 700.0}}, 10.0, 1.3, 100.0);
    double at = 0.0, largest_ratio = 1.0;
    bool centered = false;
    for (std::size_t i = 0; i < widths.size(); i++)
    {
        EXPECT_GE(widths[i], 10.0 * (1.0 - 1e-9));
        EXPECT_LE(widths[i], 100.0 * (1.0 + 1e-9));
        if (std::abs(at + 0.5 * widths[i] - 300.0) < 1e-9) centered = true;
        if (i > 0)
            largest_ratio = std::max(
                largest_ratio, std::max(widths[i] / widths[i - 1], widths[i - 1] / widths[i]));
        at += widths[i];
    }
    EXPECT_TRUE(centered);
    EXPECT_LE(largest_ratio, 1.3 + 1e-9);
    EXPECT_EQ(at, 1000.0);
    // no features: the fewest widths of at most the largest
    EXPECT_EQ(graded_spacing(0.0, 95.0, {}, 10.0, 1.3, 30.0), std::vector<double>(4, 23.75));
    EXPECT_THROW(graded_spacing(0.0, 10.0, {}, 0.0, 1.3, 30.0), Error);
    EXPECT_THROW(graded_spacing(0.0, 10.0, {}, 1.0, 1.0, 30.0), Error);
    // a gap too short to grow across stays within the largest, a gap between
    // two features grows from both toward the largest, and a long extent is
    // quick
    for (const double largest : {2.0, 3.0})
        for (const double width : graded_spacing(0.0, 5.89, {{0.0, 1.99}}, 1.0, 1.5, largest))
            EXPECT_LE(width, largest * (1.0 + 1e-9));
    const std::vector<double> between =
        graded_spacing(0.0, 200.0, {{10.0, 10.0}, {190.0, 190.0}}, 1.0, 1.2, 20.0);
    double widest = 0.0;
    for (std::size_t i = 0; i < between.size(); i++)
    {
        widest = std::max(widest, between[i]);
        EXPECT_LE(between[i], 20.0 * (1.0 + 1e-9));
        if (i > 0)
            EXPECT_LE(std::max(between[i] / between[i - 1], between[i - 1] / between[i]),
                      1.2 + 1e-9);
    }
    EXPECT_GT(widest, 10.0);
    EXPECT_LT(graded_spacing(0.0, 1e6, {{5e5, 5e5}}, 1.0, 1.2, 100.0).size(), 10100u);
    EXPECT_THROW(graded_spacing(0.0, 1e12, {}, 1.0, 1.2, 1.0), Error);
    // a long gap grows to the largest, rather than staying at the smallest
    // where the grown widths do not fill it exactly
    for (const double end : {40.15, 472.31})
    {
        const std::vector<double> long_gap =
            graded_spacing(0.0, end, {{0.5, 0.5}}, 1.0, 1.2, 100.0);
        EXPECT_LT(long_gap.size(), 30u);
        for (std::size_t i = 1; i < long_gap.size(); i++)
            EXPECT_LE(long_gap[i] / long_gap[i - 1], 1.2 + 1e-9);
    }
    // a line not a whole number of the smallest widths, and points just past
    // the ends: no width under the smallest, and the growth kept
    for (const auto & features : std::vector<std::vector<std::pair<double, double>>>{
             {{40.0, 41.01}}, {{104.99, 104.99}}, {{-4.99, -4.99}}, {{99.98, 115.0}}})
    {
        const std::vector<double> graded = graded_spacing(0.0, 100.0, features, 1.0, 1.1, 10.0);
        double sum = 0.0, ratio = 1.0;
        for (std::size_t i = 0; i < graded.size(); i++)
        {
            EXPECT_GE(graded[i], 1.0 - 1e-9);
            if (i > 0)
                ratio =
                    std::max(ratio, std::max(graded[i] / graded[i - 1], graded[i - 1] / graded[i]));
            sum += graded[i];
        }
        EXPECT_LE(ratio, 1.1 + 1e-9);
        EXPECT_NEAR(sum, 100.0, 1e-9);
    }
    EXPECT_THROW(graded_spacing(10.0, 0.0, {}, 1.0, 1.3, 30.0), Error);
}

TEST(Structured, QuadtreeSplitsAtItsFeatures)
{
    // a 4 by 2 grid of unit squares, a point split to level 2
    const std::vector<double> widths{1.0, 1.0, 1.0, 1.0};
    const Grid grid = quadtree_grid(widths, {1.0, 1.0}, 0.0, 0.0,
                                    {{QuadtreeFeature::POINT, {{0.3, 1.7}}, 2}}, {}, false, 0.0);
    // the upper left square in 4 squares, its upper left in 4 more, and its
    // neighbors split once to keep them a level apart
    double total = 0.0;
    int deepest = 0;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        total += area(grid, cell);
        deepest = std::max(deepest, static_cast<int>(grid.attributes[cell]));
    }
    EXPECT_NEAR(total, -8.0, TOLERANCE);
    EXPECT_EQ(deepest, 2);
    // numbered by rectangle, then NW, NE, SW, SE: the first is the deepest
    // at the upper left corner
    EXPECT_EQ(grid.sources[0], 0);
    EXPECT_EQ(grid.attributes[0], 2.0);
    EXPECT_NEAR(grid.centers[0].x, 0.125, TOLERANCE);
    EXPECT_NEAR(grid.centers[0].y, 1.875, TOLERANCE);
    const Connections connections = connect_cells(grid);
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        for (int i = connections.offsets[cell]; i < connections.offsets[cell + 1]; i++)
            EXPECT_LE(std::abs(grid.attributes[cell] - grid.attributes[connections.cells[i]]), 1.0);
    // as GRIDGEN: a line along a side splits the cells on both sides, one
    // through a corner the four cells there, and one starting at a corner or
    // ending on a side only the cells it runs into; a polyline bending at a
    // corner is two segments ending there
    const auto line_cells = [&](const Point & a, const Point & b)
    {
        return quadtree_grid(widths, {1.0, 1.0}, 0.0, 0.0, {{QuadtreeFeature::LINE, {a, b}, 1}}, {},
                             false, 0.0)
            .cells.size();
    };
    EXPECT_EQ(line_cells({1.0, 0.0}, {1.0, 2.0}), 20u);
    EXPECT_EQ(line_cells({0.5, 0.5}, {1.5, 1.5}), 20u);
    EXPECT_EQ(line_cells({1.0, 1.0}, {1.5, 1.6}), 11u);
    EXPECT_EQ(line_cells({0.2, 0.5}, {1.0, 0.5}), 11u);
    EXPECT_EQ(quadtree_grid(widths, {1.0, 1.0}, 0.0, 0.0,
                            {{QuadtreeFeature::LINE, {{0.5, 0.5}, {1.0, 1.0}, {1.5, 1.5}}, 1}}, {},
                            false, 0.0)
                  .cells.size(),
              14u);
    // a line or a point off a side by rounding is on it, with coordinates
    // near the origin or far from it
    const std::vector<double> tenths(10, 0.1);
    for (const double origin : {0.0, 5e6})
    {
        const auto at = [&](double x, double y) { return Point{origin + x, origin + y}; };
        EXPECT_EQ(quadtree_grid(tenths, tenths, origin, origin,
                                {{QuadtreeFeature::LINE, {at(0.1 * 7, 0.0), at(0.1 * 7, 1.0)}, 1}},
                                {}, false, 0.0)
                      .cells.size(),
                  160u);
        EXPECT_EQ(quadtree_grid(tenths, tenths, origin, origin,
                                {{QuadtreeFeature::POINT, {at(0.1 * 7, 0.55)}, 1}}, {}, false, 0.0)
                      .cells.size(),
                  106u);
        // just past the grid's east and south edges, on them, in one cell
        const Point east{std::nextafter(origin + 1.0, INFINITY), origin + 0.55};
        const Point south{origin + 0.55, std::nextafter(origin, -INFINITY)};
        for (const Point & edge : {east, south})
            EXPECT_EQ(quadtree_grid(tenths, tenths, origin, origin,
                                    {{QuadtreeFeature::POINT, {edge}, 1}}, {}, false, 0.0)
                          .cells.size(),
                      103u);
    }
    // a polygon splits the cells it shares area with
    const Grid pond = quadtree_grid(
        widths, {1.0, 1.0}, 0.0, 0.0,
        {{QuadtreeFeature::POLYGON, {{1.2, 0.2}, {1.2, 0.8}, {1.8, 0.8}, {1.8, 0.2}}, 1}}, {},
        false, 0.0);
    EXPECT_EQ(pond.cells.size(), 11u);
    // a point on a rectangle's side, or the grid's east or south edge, splits
    // the cells it touches
    const Grid on_side =
        quadtree_grid({1.0, 1.5, 2.0}, {1.5}, 0.0, 0.0,
                      {{QuadtreeFeature::POINT, {{1.0, 0.68}}, 1}}, {}, false, 0.0);
    EXPECT_EQ(on_side.cells.size(), 9u);
    for (const Point & edge : {Point{0.5, 0.0}, Point{1.0, 0.5}})
        EXPECT_EQ(quadtree_grid({1.0}, {1.0}, 0.0, 0.0, {{QuadtreeFeature::POINT, {edge}, 1}}, {},
                                false, 0.0)
                      .cells.size(),
                  4u);
    // with clip as without, a feature outside the domain splits nothing
    const std::vector<double> twos{2.0, 2.0, 2.0, 2.0};
    for (const bool clip : {false, true})
        EXPECT_EQ(
            quadtree_grid(twos, {2.0, 2.0}, 0.0, 0.0, {{QuadtreeFeature::POINT, {{5.5, 3.5}}, 3}},
                          rings_of({{0.0, 0.0}, {0.0, 4.0}, {4.0, 4.0}, {4.0, 0.0}}), clip, 0.0)
                .cells.size(),
            4u);
    // a cell kept by its center keeps the parts the domain reaches when
    // split, though their centers are outside it: the triangle is in the
    // upper two
    const Grid sliver =
        quadtree_grid({1.0}, {1.0}, 0.0, 0.0, {{QuadtreeFeature::POINT, {{0.5, 0.5}}, 1}},
                      rings_of({{0.1, 0.5}, {0.9, 0.5}, {0.5, 0.55}}), false, 0.0);
    EXPECT_EQ(sliver.cells.size(), 2u);
    // and split further, only the parts the domain reaches stay, not every
    // part of the cell
    const Grid small = quadtree_grid(
        {1.0}, {1.0}, 0.0, 0.0,
        {{QuadtreeFeature::POLYGON, {{-1.0, -1.0}, {2.0, -1.0}, {2.0, 2.0}, {-1.0, 2.0}}, 3}},
        rings_of({{0.45, 0.45}, {0.55, 0.45}, {0.5, 0.55}}), false, 0.0);
    EXPECT_LE(small.cells.size(), 16u);
    // left out by the domain, and errors
    const Grid half =
        quadtree_grid(widths, {1.0, 1.0}, 0.0, 0.0, {{QuadtreeFeature::POINT, {{0.3, 1.7}}, 2}},
                      rings_of({{0.0, 0.0}, {0.0, 2.0}, {2.0, 2.0}, {2.0, 0.0}}), false, 0.0);
    EXPECT_LT(half.cells.size(), grid.cells.size());
    EXPECT_THROW(quadtree_grid(widths, {1.0}, 0.0, 0.0,
                               {{QuadtreeFeature::POINT, {{0.5, 0.5}}, 21}}, {}, false, 0.0),
                 Error);
    EXPECT_THROW(quadtree_grid(widths, {1.0}, 0.0, 0.0, {{QuadtreeFeature::LINE, {{0.5, 0.5}}, 1}},
                               {}, false, 0.0),
                 Error);
}

TEST(Structured, QuadtreeLayersStayALevelApart)
{
    // a point split to level 3 in the lowest of three layers: the layers
    // above split to levels 2 and 1 over it
    const std::vector<double> widths{1.0, 1.0, 1.0, 1.0};
    const std::vector<Grid> grids =
        quadtree_layer_grids(widths, widths, 0.0, 0.0,
                             {{}, {}, {{QuadtreeFeature::POINT, {{1.3, 2.7}}, 3}}}, {}, false, 0.0);
    ASSERT_EQ(grids.size(), 3u);
    for (std::size_t layer = 0; layer < 3; layer++)
    {
        double deepest = 0.0, total = 0.0;
        for (std::size_t cell = 0; cell < grids[layer].cells.size(); cell++)
        {
            deepest = std::max(deepest, grids[layer].attributes[cell]);
            total += area(grids[layer], cell);
        }
        EXPECT_EQ(deepest, static_cast<double>(layer + 1));
        EXPECT_NEAR(total, -16.0, TOLERANCE);
    }
    EXPECT_THROW(quadtree_layer_grids(widths, widths, 0.0, 0.0, {}, {}, false, 0.0), Error);
    // with a domain, the cells its sides reach are split alike in every
    // layer, so each layer covers the same area, cut or not
    const auto domain = rings_of({{0.5, 0.5}, {3.6, 0.9}, {3.4, 3.75}, {0.5, 3.45}});
    for (const bool clip : {false, true})
    {
        const std::vector<Grid> cut =
            quadtree_layer_grids(widths, widths, 0.0, 0.0,
                                 {{{QuadtreeFeature::POINT, {{1.3, 2.7}}, 3}},
                                  {{QuadtreeFeature::LINE, {{0.0, 0.0}, {4.0, 4.0}}, 2}}},
                                 domain, clip, 0.1);
        std::vector<double> areas;
        for (const Grid & grid : cut)
        {
            double total = 0.0;
            for (std::size_t cell = 0; cell < grid.cells.size(); cell++) total += area(grid, cell);
            areas.push_back(total);
        }
        EXPECT_NEAR(areas[0], areas[1], 1e-12);
    }
}
