// Tests structured and merged grids: rectangles numbered from the top row,
// divided into two or four triangles that tile them, and grids merged so a
// vertex on another cell's side becomes its corner and the cells connect,
// with vertices within the tolerance made one.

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
