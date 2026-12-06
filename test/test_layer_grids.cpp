// Tests layers with their own grids: a split triangle's parts tile it and a
// neighbor takes the midpoints as corners, so the cells connect; layers of
// different levels overlap part to whole, with the bottoms above as the tops
// below; their DISU connections are symmetric; the vertical ghost nodes are
// in the larger cell, none where the centers are one above the other; and
// Voronoi layers overlap by the area their polygons share, cover each cell
// once, and reject a grid that is not Voronoi or covers a different area.

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "error.hpp"
#include "geometry.hpp"
#include "ghost_nodes.hpp"
#include "grid.hpp"
#include "mesh.hpp"
#include "layer_grids.hpp"

using namespace triangle_utils;

namespace
{

constexpr double TOLERANCE = 1e-12;

// Two triangles of a unit square, centered on their centroids.
Grid square_grid()
{
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    mesh.triangles = {{0, 1, 2}, {0, 2, 3}};
    return triangle_grid(mesh, TriangleCenter::CENTROID);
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
    return 0.5 * std::abs(sum);
}

std::vector<Connections> connect(const LayerGrids & layers)
{
    std::vector<Connections> connections;
    for (const auto & split : layers.grids) connections.push_back(connect_cells(split.grid));
    return connections;
}

} // namespace

TEST(LayerGrids, SplitTriangleTilesItAndItsNeighborConnects)
{
    const Grid base = square_grid();
    const SplitGrid split = split_grid(base, {1, 0});
    ASSERT_EQ(split.grid.cells.size(), 5u);
    for (int cell = 0; cell < 4; cell++)
    {
        EXPECT_EQ(split.base_cells[cell], 0);
        EXPECT_EQ(split.levels[cell], 1);
        EXPECT_EQ(split.paths[cell], static_cast<std::uint64_t>(cell));
        EXPECT_NEAR(area(split.grid, cell), 0.125, TOLERANCE);
    }
    // the neighbor takes the midpoint of the diagonal
    EXPECT_EQ(split.grid.cells[4].size(), 4u);
    EXPECT_EQ(split.levels[4], 0);
    EXPECT_NEAR(area(split.grid, 4), 0.5, TOLERANCE);
    const Connections connections = connect_cells(split.grid);
    // the neighbor connects to the two parts on the diagonal
    EXPECT_EQ(connections.offsets[5] - connections.offsets[4], 2);
}

TEST(LayerGrids, TwoLevelsBesideAnUnsplitCell)
{
    const SplitGrid split = split_grid(square_grid(), {2, 0});
    ASSERT_EQ(split.grid.cells.size(), 17u);
    EXPECT_EQ(split.grid.cells[16].size(), 6u);
    double total = 0.0;
    for (std::size_t cell = 0; cell < 16; cell++) total += area(split.grid, cell);
    EXPECT_NEAR(total, 0.5, TOLERANCE);
    const Connections connections = connect_cells(split.grid);
    EXPECT_EQ(connections.offsets[17] - connections.offsets[16], 4);
}

TEST(LayerGrids, InvalidLevelsAreErrors)
{
    const Grid base = square_grid();
    EXPECT_THROW(split_grid(base, {1}), Error);
    EXPECT_THROW(split_grid(base, {-1, 0}), Error);
    EXPECT_THROW(split_grid(base, {MAXIMUM_SPLIT_LEVEL + 1, 0}), Error);
    Grid square;
    square.vertices = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0}};
    square.cells = {{0, 1, 2, 3}};
    square.centers = {{0.5, 0.5}};
    square.sources = {-1};
    EXPECT_THROW(split_grid(square, {1}), Error);
    EXPECT_NO_THROW(split_grid(square, {0}));
}

TEST(LayerGrids, FineBelowCoarseOverlapsPartToWhole)
{
    // two layers, the second split once; the first layer's bottoms 5 and 3
    const LayerGrids layers = split_layers(square_grid(), {{0, 0}, {1, 1}}, {10.0, 10.0},
                                           {5.0, 3.0, 0, 0, 0, 0, 0, 0, 0, 0}, {});
    ASSERT_EQ(layers.offsets, (std::vector<int>{0, 2, 10}));
    const auto overlaps = layer_overlaps(layers);
    ASSERT_EQ(overlaps.size(), 8u);
    for (const Overlap & overlap : overlaps)
    {
        EXPECT_NEAR(overlap.area, 0.125, TOLERANCE);
        EXPECT_EQ(overlap.upper, layers.grids[1].base_cells[overlap.lower - 2]);
        EXPECT_EQ(layers.top[overlap.lower], overlap.upper == 0 ? 5.0 : 3.0);
    }
}

TEST(LayerGrids, CoarseBelowFineTakesTheMeanBottom)
{
    // the first layer split once, its parts with bottoms 1 to 4 in the
    // first triangle; the second layer not split
    std::vector<double> bottoms{4.0, 3.0, 2.0, 1.0, 2.0, 2.0, 2.0, 2.0, 0.0, 0.0};
    const LayerGrids layers =
        split_layers(square_grid(), {{1, 1}, {0, 0}}, std::vector<double>(8, 10.0), bottoms, {});
    EXPECT_NEAR(layers.top[8], 2.5, TOLERANCE);
    EXPECT_NEAR(layers.top[9], 2.0, TOLERANCE);
    EXPECT_EQ(layer_overlaps(layers).size(), 8u);
}

TEST(LayerGrids, InvalidLayersAreErrors)
{
    const Grid base = square_grid();
    EXPECT_THROW(split_layers(base, {}, {}, {}, {}), Error);
    EXPECT_THROW(split_layers(base, {{0, 0}}, {1.0}, {0.0, 0.0}, {}), Error);
    EXPECT_THROW(split_layers(base, {{0, 0}}, {1.0, 1.0}, {0.0}, {}), Error);
    EXPECT_THROW(split_layers(base, {{0, 0}}, {1.0, 1.0}, {0.0, 0.0}, {}, -1.0), Error);
    // a pass-through cell above another layer with its bottom above its top
    EXPECT_THROW(
        split_layers(base, {{0, 0}, {0, 0}}, {1.0, 1.0}, {2.0, 0.0, -1.0, -1.0}, {-1, 1, 1, 1}),
        Error);
    EXPECT_THROW(split_layers(base, {{0, 0}}, {1.0, 1.0}, {0.0, 2.0}, {}), Error);
    EXPECT_NO_THROW(split_layers(base, {{0, 0}}, {1.0, 1.0}, {0.0, 2.0}, {1, 0}));
    // triangles centered on their circumcenters, which split parts are not
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    mesh.triangles = {{0, 1, 2}, {0, 2, 3}};
    EXPECT_THROW(split_layers(triangle_grid(mesh, TriangleCenter::CIRCUMCENTER), {{0, 0}},
                              {1.0, 1.0}, {0.0, 0.0}, {}),
                 Error);
}

TEST(LayerGrids, DisuConnectionsAreSymmetric)
{
    std::vector<double> bottoms(2 + 17, 0.0);
    bottoms[0] = bottoms[1] = 5.0;
    // the second cell of the second layer not in the model
    std::vector<int> idomain(19, 1);
    idomain[3] = 0;
    const LayerGrids layers =
        split_layers(square_grid(), {{0, 0}, {2, 0}}, {10.0, 10.0}, bottoms, idomain);
    const Disu disu = layer_grids_disu(layers, connect(layers));
    ASSERT_EQ(disu.cells.size(), 18u);
    double vertical = 0.0;
    for (std::size_t node = 0; node < disu.cells.size(); node++)
    {
        EXPECT_EQ(disu.nodes[disu.offsets[node]], static_cast<int>(node));
        for (int k = disu.offsets[node] + 1; k < disu.offsets[node + 1]; k++)
        {
            if (k > disu.offsets[node] + 1)
            {
                EXPECT_LT(disu.nodes[k - 1], disu.nodes[k]);
            }
            const int other = disu.nodes[k];
            const auto begin = disu.nodes.begin() + disu.offsets[other];
            const auto end = disu.nodes.begin() + disu.offsets[other + 1];
            const auto back = std::find(begin, end, static_cast<int>(node));
            ASSERT_NE(back, end);
            const auto j = back - disu.nodes.begin();
            EXPECT_EQ(disu.directions[k], disu.directions[j]);
            EXPECT_NEAR(disu.widths[k], disu.widths[j], TOLERANCE);
            if (disu.directions[k] == 0 && node < 2) vertical += disu.widths[k];
        }
    }
    // the first cell reaches the 15 active parts below it, and the second
    // the cell below it
    EXPECT_NEAR(vertical, 15.0 / 32.0 + 0.5, TOLERANCE);
}

TEST(LayerGrids, VerticalGhostNodesAreInTheLargerCell)
{
    // a square of 4 by 4 squares, each two triangles, the second layer split
    Mesh mesh;
    for (int j = 0; j <= 4; j++)
        for (int i = 0; i <= 4; i++) mesh.vertices.push_back({double(i), double(j)});
    for (int j = 0; j < 4; j++)
        for (int i = 0; i < 4; i++)
        {
            const int a = 5 * j + i, b = a + 1, c = a + 6, d = a + 5;
            mesh.triangles.push_back({a, b, c});
            mesh.triangles.push_back({a, c, d});
        }
    const Grid base = triangle_grid(mesh, TriangleCenter::CENTROID);
    const std::size_t count = base.cells.size();
    std::vector<double> bottoms(count * 5, 0.0);
    std::fill(bottoms.begin(), bottoms.begin() + count, 5.0);
    const LayerGrids layers =
        split_layers(base, {std::vector<int>(count, 0), std::vector<int>(count, 1)},
                     std::vector<double>(count, 10.0), bottoms, {});
    const GhostNodes ghost_nodes = layer_grids_ghost_nodes(layers, connect(layers));
    const int first = static_cast<int>(count);
    int vertical = 0;
    for (const GhostNode & node : ghost_nodes.nodes)
    {
        // the vertical ones, in the larger cell above, interpolated from
        // cells beside it, for a corner part, whose center is not below the
        // larger cell's
        if (node.cell >= first || node.other < first) continue;
        vertical++;
        EXPECT_LT(node.contributors[0], first);
        EXPECT_LT(node.contributors[1], first);
        EXPECT_NE(layers.grids[1].paths[node.other - first], 3u);
    }
    // the three corner parts of each triangle, less any left out
    EXPECT_EQ(vertical + ghost_nodes.left_out, static_cast<int>(3 * count));
    EXPECT_GT(vertical, static_cast<int>(2 * count));
}

namespace
{

// The Voronoi grid of a square of side 10, with a finer region in its middle
// if refined.
Grid square_voronoi(bool refined)
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 0.0, 1});
    if (refined)
    {
        geometry.polygons.push_back({{{3.0, 3.0}, {7.0, 3.0}, {7.0, 7.0}, {3.0, 7.0}}, 0.0, 2});
        geometry.regions.push_back({{5.0, 5.0}, 0.0, 0.1});
    }
    MeshOptions options;
    options.maximum_area = 1.0;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    return voronoi_grid(generate_mesh(geometry, options));
}

} // namespace

TEST(LayerGrids, VoronoiLayersOverlapByTheirSharedArea)
{
    const std::vector<Grid> grids{square_voronoi(false), square_voronoi(true)};
    const std::size_t first = grids[0].cells.size(), second = grids[1].cells.size();
    std::vector<double> bottoms(first + second, 0.0);
    std::fill(bottoms.begin(), bottoms.begin() + first, 5.0);
    const LayerGrids layers = voronoi_layers(grids, std::vector<double>(first, 10.0), bottoms, {});
    // each cell of either layer is covered once by the other's
    std::vector<double> covered(first + second, 0.0);
    for (const Overlap & overlap : layers.overlaps)
    {
        covered[overlap.upper] += overlap.area;
        covered[overlap.lower] += overlap.area;
    }
    for (std::size_t i = 0; i < covered.size(); i++)
        EXPECT_NEAR(covered[i], layers.areas[i], 1e-9 * layers.areas[i]) << i;
    for (std::size_t i = first; i < first + second; i++) EXPECT_NEAR(layers.top[i], 5.0, 1e-12);
    // the same grid below itself overlaps cell to cell
    std::vector<double> same_bottoms(2 * first, 0.0);
    std::fill(same_bottoms.begin(), same_bottoms.begin() + first, 5.0);
    const LayerGrids same =
        voronoi_layers({grids[0], grids[0]}, std::vector<double>(first, 10.0), same_bottoms, {});
    ASSERT_EQ(same.overlaps.size(), first);
    for (const Overlap & overlap : same.overlaps)
        EXPECT_EQ(overlap.lower, overlap.upper + static_cast<int>(first));
    const GhostNodes ghost_nodes = layer_grids_ghost_nodes(layers, connect(layers));
    EXPECT_EQ(ghost_nodes.left_out, 0);
    EXPECT_FALSE(ghost_nodes.nodes.empty());
}

TEST(LayerGrids, VoronoiLayersAreVoronoiGrids)
{
    const Grid voronoi = square_voronoi(false);
    const std::size_t count = voronoi.cells.size();
    EXPECT_THROW(voronoi_layers({}, {}, {}, {}), Error);
    EXPECT_THROW(voronoi_layers({voronoi, square_grid()}, std::vector<double>(count, 1.0),
                                std::vector<double>(count + 2, 0.0), {}),
                 Error);
    EXPECT_THROW(split_layers(voronoi, {std::vector<int>(count, 0)},
                              std::vector<double>(count, 1.0), std::vector<double>(count, 0.0), {}),
                 Error);
    // a grid of a different area leaves a cell under no cell above
    Grid shifted = voronoi;
    for (Point & vertex : shifted.vertices) vertex.x += 20.0;
    for (Point & center : shifted.centers) center.x += 20.0;
    EXPECT_THROW(voronoi_layers({voronoi, shifted}, std::vector<double>(count, 1.0),
                                std::vector<double>(2 * count, 0.0), {}),
                 Error);
}

TEST(LayerGrids, VoronoiLayersCoverTheSameArea)
{
    // a grid 3 percent wider than the other, below it and above it
    const Grid voronoi = square_voronoi(false);
    Grid wider = voronoi;
    for (Point & vertex : wider.vertices) vertex.x *= 1.03;
    for (Point & center : wider.centers) center.x *= 1.03;
    const std::size_t count = voronoi.cells.size();
    for (const auto & grids :
         {std::vector<Grid>{voronoi, wider}, std::vector<Grid>{wider, voronoi}})
    {
        std::vector<double> bottoms(2 * count, 0.0);
        std::fill(bottoms.begin(), bottoms.begin() + count, 5.0);
        try
        {
            voronoi_layers(grids, std::vector<double>(count, 10.0), bottoms, {});
            ADD_FAILURE();
        }
        catch (const Error & error)
        {
            EXPECT_NE(std::string(error.what()).find("Voronoi layers must cover the same area"),
                      std::string::npos)
                << error.what();
        }
    }
}

TEST(LayerGrids, PassThroughConnectsTheLayersAround)
{
    // three layers, the middle split once and thin over the first triangle,
    // so its four parts there pass flow through
    std::vector<double> bottoms{6.0, 6.0};
    for (int part = 0; part < 4; part++) bottoms.push_back(6.0 - 1e-3);
    bottoms.push_back(3.0);
    bottoms.push_back(0.0);
    bottoms.push_back(0.0);
    const LayerGrids layers =
        split_layers(square_grid(), {{0, 0}, {1, 0}, {0, 0}}, {10.0, 10.0}, bottoms, {}, 0.01);
    ASSERT_EQ(layers.offsets, (std::vector<int>{0, 2, 7, 9}));
    for (int i = 2; i < 6; i++) EXPECT_EQ(layers.idomain[i], -1);
    // the first triangle reaches the cell two layers below through them
    double through = 0.0;
    for (const Overlap & overlap : layers.vertical)
    {
        EXPECT_GT(layers.idomain[overlap.upper], 0);
        EXPECT_GT(layers.idomain[overlap.lower], 0);
        if (overlap.upper == 0 && overlap.lower == 7) through += overlap.area;
    }
    EXPECT_NEAR(through, 0.5, 1e-12);
    const Disu disu = layer_grids_disu(layers, connect(layers));
    EXPECT_EQ(disu.cells.size(), 5u);
}

TEST(LayerGrids, PassThroughVoronoiLayers)
{
    const std::vector<Grid> grids{square_voronoi(false), square_voronoi(true),
                                  square_voronoi(false)};
    const std::size_t a = grids[0].cells.size(), b = grids[1].cells.size();
    std::vector<double> bottoms(a + b + a, 0.0);
    std::fill(bottoms.begin(), bottoms.begin() + a, 6.0);
    std::fill(bottoms.begin() + a, bottoms.begin() + a + b, 6.0);
    const LayerGrids layers = voronoi_layers(grids, std::vector<double>(a, 10.0), bottoms, {}, 0.5);
    // the whole middle layer passes through, so each upper cell reaches the
    // same cell below, over its whole area
    std::vector<double> covered(a, 0.0);
    for (const Overlap & overlap : layers.vertical)
    {
        ASSERT_LT(overlap.upper, static_cast<int>(a));
        EXPECT_EQ(overlap.lower, overlap.upper + static_cast<int>(a + b));
        covered[overlap.upper] += overlap.area;
    }
    for (std::size_t i = 0; i < a; i++) EXPECT_NEAR(covered[i], layers.areas[i], 1e-9);
}

TEST(LayerGrids, PassThroughStopsAtACellOutsideTheModel)
{
    // the middle layer passes flow through over the first triangle; the
    // first triangle's cell below it is outside the model, so the cell above
    // connects to nothing below
    const LayerGrids layers =
        split_layers(square_grid(), {{0, 0}, {0, 0}, {0, 0}}, {10.0, 10.0},
                     {6.0, 6.0, 5.999, 3.0, 0.0, 0.0}, {1, 1, 1, 1, 0, 1}, 0.01);
    EXPECT_EQ(layers.idomain[2], -1);
    // the first triangle connects to nothing below, and the second still
    // connects to the cell below it
    bool second = false;
    for (const Overlap & overlap : layers.vertical)
    {
        EXPECT_NE(overlap.upper, 0);
        second = second || (overlap.upper == 1 && overlap.lower == 3);
    }
    EXPECT_TRUE(second);
}

TEST(LayerGrids, ThinCellBottomMovesUpToItsTop)
{
    // the middle layer's first cell has its bottom above its top of 6
    const LayerGrids layers = split_layers(square_grid(), {{0, 0}, {0, 0}, {0, 0}}, {10.0, 10.0},
                                           {6.0, 6.0, 6.5, 3.0, 0.0, 0.0}, {}, 0.01);
    EXPECT_EQ(layers.idomain[2], -1);
    EXPECT_EQ(layers.bottom[2], 6.0);
    EXPECT_EQ(layers.top[4], 6.0);
}

TEST(LayerGrids, PassThroughTwoLayersInARow)
{
    // four layers, the middle two thin everywhere and split differently, so
    // the top layer reaches the bottom one through both
    // 2, 5, 20, and 2 cells; all above the last at 6, so the middle two
    // have no thickness
    std::vector<double> bottoms(2 + 5 + 20, 6.0);
    bottoms.push_back(0.0);
    bottoms.push_back(0.0);
    const LayerGrids layers = split_layers(square_grid(), {{0, 0}, {1, 0}, {2, 1}, {0, 0}},
                                           {10.0, 10.0}, bottoms, {}, 0.01);
    const int last = layers.offsets[3];
    double reached = 0.0;
    for (const Overlap & overlap : layers.vertical)
    {
        EXPECT_LT(overlap.upper, 2);
        EXPECT_EQ(overlap.lower, last + overlap.upper);
        reached += overlap.area;
    }
    EXPECT_NEAR(reached, 1.0, 1e-12);
}

TEST(LayerGrids, SmallTrianglesAtProjectedCoordinatesAreCentered)
{
    // jittered triangles with sides of about 0.5 at UTM coordinates
    Mesh mesh;
    for (int row = 0; row <= 4; row++)
        for (int column = 0; column <= 4; column++)
            mesh.vertices.push_back(
                {512345.678 + 0.5 * column + 0.07 * std::sin(7.0 * row + 3.0 * column),
                 5123456.789 + 0.5 * row + 0.07 * std::cos(5.0 * row + 2.0 * column)});
    for (int row = 0; row < 4; row++)
        for (int column = 0; column < 4; column++)
        {
            const int a = row * 5 + column;
            mesh.triangles.push_back({a, a + 1, a + 6});
            mesh.triangles.push_back({a, a + 6, a + 5});
        }
    const Grid grid = triangle_grid(mesh, TriangleCenter::CENTROID);
    const std::size_t n = grid.cells.size();
    std::vector<double> bottoms(5 * n, 0.0);
    std::fill(bottoms.begin(), bottoms.begin() + n, 5.0);
    EXPECT_NO_THROW(split_layers(grid, {std::vector<int>(n, 0), std::vector<int>(n, 1)},
                                 std::vector<double>(n, 10.0), bottoms, {}));
}
