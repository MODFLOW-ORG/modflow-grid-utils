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

using namespace triangle_utils;

namespace
{

constexpr double TOLERANCE = 1e-12;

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
    const Grid grid =
        domain_grid({1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0, 1.0}, 0.0, 0.0, domain, false, 0.0);
    // the squares below the diagonal, numbered from the top row
    EXPECT_EQ(grid.sources, (std::vector<int>{4, 8, 9, 12, 13, 14}));
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        EXPECT_NEAR(area(grid, cell), -1.0, TOLERANCE);
}

TEST(Structured, CutCellsTileTheDomain)
{
    const std::vector<Point> domain{{0.0, 0.0}, {0.0, 4.0}, {4.0, 0.0}};
    const Grid grid =
        domain_grid({1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0, 1.0}, 0.0, 0.0, domain, true, 0.0);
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
                                      {{0.0, 0.0}, {4.0, 0.0}, {0.0, 4.0}}, true, 0.0);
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
    const Grid kept = domain_grid({1.0, 1.0}, {1.0, 1.0}, 0.0, 0.0, domain, true, 0.0);
    EXPECT_EQ(kept.cells.size(), 4u);
    const Grid left = domain_grid({1.0, 1.0}, {1.0, 1.0}, 0.0, 0.0, domain, true, 0.5);
    EXPECT_EQ(left.sources, (std::vector<int>{2, 3}));
}

TEST(Structured, DomainPointsByCornersAreCorners)
{
    // a domain point 1e-12 from a corner is the corner, so the cut cell is
    // in one piece and its neighbors take the same corner
    const Grid one = domain_grid({1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, 0.0, 0.0,
                                 {{2.999999999999, 1.999999999999},
                                  {1.5, 1.5},
                                  {3.500000000001, 6.500000000001},
                                  {-1e-12, 1.000000000001},
                                  {4.0, 1.499999999999},
                                  {4.0, 2.499999999999}},
                                 true, 0.0);
    EXPECT_FALSE(one.cells.empty());
    const Grid two = domain_grid({1.0, 1.0}, {1.0, 1.0, 1.0, 1.0}, 0.0, 0.0,
                                 {{0.999999999999, 3.0},
                                  {1.499999999999, 7.0},
                                  {0.499999999999, 6.000000000001},
                                  {0.499999999999, 5.500000000001}},
                                 true, 0.0);
    for (const auto & corners : two.cells)
        for (std::size_t i = 0; i < corners.size(); i++)
            for (std::size_t j = i + 1; j < corners.size(); j++) EXPECT_NE(corners[i], corners[j]);
}

TEST(Structured, DomainErrors)
{
    const std::vector<double> widths{1.0, 1.0};
    EXPECT_THROW(domain_grid(widths, widths, 0.0, 0.0, {{0.0, 0.0}, {1.0, 1.0}}, false, 0.0),
                 Error);
    // far from the grid
    EXPECT_THROW(domain_grid(widths, widths, 0.0, 0.0, {{10.0, 10.0}, {10.0, 11.0}, {11.0, 10.0}},
                             false, 0.0),
                 Error);
    const std::vector<Point> square{{0.0, 0.0}, {0.0, 2.0}, {2.0, 2.0}, {2.0, 0.0}};
    EXPECT_THROW(domain_grid(widths, widths, 0.0, 0.0, square, true, 1.0), Error);
    // a notch that splits the upper right square in two
    const std::vector<Point> notched{{0.0, 0.0}, {0.0, 2.0}, {1.4, 2.0}, {1.4, 0.8},
                                     {1.6, 0.8}, {1.6, 2.0}, {2.0, 2.0}, {2.0, 0.0}};
    try
    {
        domain_grid(widths, widths, 0.0, 0.0, notched, true, 0.0);
        FAIL() << "no error";
    }
    catch (const Error & error)
    {
        EXPECT_NE(std::string(error.what()).find("row 1, column 2 more than once"),
                  std::string::npos);
    }
}
