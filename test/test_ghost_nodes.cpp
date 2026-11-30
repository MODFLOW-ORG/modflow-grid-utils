// Tests the ghost nodes of layers: a Voronoi grid and a triangle grid on
// circumcenters need none, a triangle grid on centroids gets ghost nodes that
// make the flow of a linear head field exact on every connection, they skip
// inactive cells and interpolate only from active ones, a ghost node is
// extrapolated with no weight below -0.5, and one without two cells to
// interpolate from is counted as left out; a connection without its reverse
// is an error.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "error.hpp"
#include "geometry.hpp"
#include "ghost_nodes.hpp"
#include "grid.hpp"
#include "layers.hpp"

using namespace triangle_utils;

namespace
{

constexpr double TOLERANCE = 1e-9;

// A rectangle meshed with conforming Delaunay triangles.
Mesh rectangle_mesh()
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 4.0}, {0.0, 4.0}}, 0.0, 1});
    MeshOptions options;
    options.maximum_area = 1.0;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    return generate_mesh(geometry, options);
}

double plane(const Point & p)
{
    return 10.0 + 0.3 * p.x - 0.2 * p.y;
}

// Two acute triangles sharing a side, centered on their centroids or their
// circumcenters.
Grid two_triangles(bool centroids)
{
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 1.6}, {3.0, 1.6}};
    grid.cells = {{0, 2, 1}, {1, 2, 3}};
    for (const auto & cell : grid.cells)
    {
        const Point & a = grid.vertices[cell[0]];
        const Point & b = grid.vertices[cell[1]];
        const Point & c = grid.vertices[cell[2]];
        if (centroids)
        {
            grid.centers.push_back({(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0});
            continue;
        }
        const double d = 2.0 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
        const double a2 = a.x * a.x + a.y * a.y, b2 = b.x * b.x + b.y * b.y,
                     c2 = c.x * c.x + c.y * c.y;
        grid.centers.push_back({(a2 * (b.y - c.y) + b2 * (c.y - a.y) + c2 * (a.y - b.y)) / d,
                                (a2 * (c.x - b.x) + b2 * (a.x - c.x) + c2 * (b.x - a.x)) / d});
    }
    grid.sources = {0, 1};
    return grid;
}

// Three cells side by side in the unit square, the middle one centered at
// (0.5, 0.3) and the last at (5/6, last_y), so the middle cell's ghost nodes
// are interpolated from the outer cells.
Grid three_cells(double last_y)
{
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {1.0 / 3.0, 0.0}, {2.0 / 3.0, 0.0}, {1.0, 0.0},
                     {1.0, 1.0}, {2.0 / 3.0, 1.0}, {1.0 / 3.0, 1.0}, {0.0, 1.0}};
    grid.cells = {{0, 7, 6, 1}, {1, 6, 5, 2}, {2, 5, 4, 3}};
    grid.centers = {{1.0 / 6.0, 0.5}, {0.5, 0.3}, {5.0 / 6.0, last_y}};
    grid.sources = {0, 1, 2};
    return grid;
}

Layers flat_layers(const Grid & grid, int layer_count, const std::vector<int> & idomain = {})
{
    std::vector<double> bottoms;
    for (int layer = 0; layer < layer_count; layer++)
        bottoms.insert(bottoms.end(), grid.cells.size(), -1.0 - layer);
    return layer_grid(grid, layer_count, std::vector<double>(grid.cells.size(), 0.0), bottoms,
                      idomain, 0.0);
}

// The head of a cell in the layers, corrected by its ghost node for its
// connection to another cell, if it has one.
double corrected_head(const Grid & grid, const std::map<std::pair<int, int>, GhostNode> & rows,
                      int cell, int other)
{
    const int cell_count = static_cast<int>(grid.cells.size());
    const double head = plane(grid.centers[cell % cell_count]);
    const auto row = rows.find({cell, other});
    if (row == rows.end()) return head;
    double sum = head;
    for (int j = 0; j < 2; j++)
        sum += row->second.weights[j] *
               (plane(grid.centers[row->second.contributors[j] % cell_count]) - head);
    return sum;
}

// The message of the Error an action throws, or "" if it throws none.
template <typename Action> std::string error_of(Action && action)
{
    try
    {
        action();
    }
    catch (const Error & error)
    {
        return error.what();
    }
    return "";
}

} // namespace

TEST(GhostNodes, VoronoiGridHasNone)
{
    const Grid grid = voronoi_grid(rectangle_mesh());
    const GhostNodes ghost_nodes =
        layer_ghost_nodes(grid, connect_cells(grid), flat_layers(grid, 2));
    EXPECT_TRUE(ghost_nodes.nodes.empty());
    EXPECT_EQ(ghost_nodes.left_out, 0);
}

TEST(GhostNodes, CircumcentersOfAcuteTrianglesNeedNone)
{
    const Grid grid = two_triangles(false);
    const GhostNodes ghost_nodes =
        layer_ghost_nodes(grid, connect_cells(grid), flat_layers(grid, 1));
    EXPECT_TRUE(ghost_nodes.nodes.empty());
    EXPECT_EQ(ghost_nodes.left_out, 0);
}

TEST(GhostNodes, CentroidsWithoutCellsAroundAreLeftOut)
{
    const Grid grid = two_triangles(true);
    const GhostNodes ghost_nodes =
        layer_ghost_nodes(grid, connect_cells(grid), flat_layers(grid, 2));
    EXPECT_TRUE(ghost_nodes.nodes.empty());
    // the ghost node of their connection, in each layer
    EXPECT_EQ(ghost_nodes.left_out, 2);
}

TEST(GhostNodes, ExtrapolatesNoFurtherThanTheLowestWeight)
{
    // the ghost node toward the first cell is just outside the triangle of
    // centers, with its own cell's weight -1/7
    Grid grid = three_cells(0.45);
    GhostNodes ghost_nodes = layer_ghost_nodes(grid, connect_cells(grid), flat_layers(grid, 1));
    ASSERT_EQ(ghost_nodes.nodes.size(), 2u);
    EXPECT_EQ(ghost_nodes.left_out, 0);
    const GhostNode & node = ghost_nodes.nodes[0];
    EXPECT_EQ(node.cell, 1);
    EXPECT_EQ(node.other, 0);
    EXPECT_NEAR(1.0 - node.weights[0] - node.weights[1], -1.0 / 7.0, TOLERANCE);
    // farther outside, its own weight -3 and the other's -1, both are left out
    grid = three_cells(0.2);
    ghost_nodes = layer_ghost_nodes(grid, connect_cells(grid), flat_layers(grid, 1));
    EXPECT_TRUE(ghost_nodes.nodes.empty());
    EXPECT_EQ(ghost_nodes.left_out, 2);
}

TEST(GhostNodes, CentroidGridFlowOfALinearFieldIsExact)
{
    const Grid grid = triangle_grid(rectangle_mesh(), TriangleCenter::CENTROID);
    const Connections connections = connect_cells(grid);
    const GhostNodes ghost_nodes = layer_ghost_nodes(grid, connections, flat_layers(grid, 1));
    ASSERT_FALSE(ghost_nodes.nodes.empty());
    EXPECT_EQ(ghost_nodes.left_out, 0);
    std::map<std::pair<int, int>, GhostNode> rows;
    double lowest = 1.0;
    for (const GhostNode & node : ghost_nodes.nodes)
    {
        lowest = std::min(
            {lowest, node.weights[0], node.weights[1], 1.0 - node.weights[0] - node.weights[1]});
        EXPECT_NE(node.contributors[0], node.cell);
        EXPECT_NE(node.contributors[1], node.cell);
        EXPECT_TRUE(rows.insert({{node.cell, node.other}, node}).second);
    }
    // the corrected head difference is the gradient normal to the face times
    // the distance between the ghost nodes, as for centers on the bisector
    int uncorrected = 0;
    for (int cell = 0; cell < static_cast<int>(grid.cells.size()); cell++)
        for (int c = connections.offsets[cell]; c < connections.offsets[cell + 1]; c++)
        {
            const int other = connections.cells[c];
            const double angle = connections.angles[c] * std::numbers::pi / 180.0;
            int back = connections.offsets[other];
            while (connections.cells[back] != cell) back++;
            const double expected = (0.3 * std::cos(angle) - 0.2 * std::sin(angle)) *
                                    (connections.distances[c] + connections.distances[back]);
            const double difference =
                corrected_head(grid, rows, other, cell) - corrected_head(grid, rows, cell, other);
            EXPECT_NEAR(difference, expected, TOLERANCE) << "cells " << cell << " and " << other;
            const double centers = plane(grid.centers[other]) - plane(grid.centers[cell]);
            if (std::abs(centers - expected) > 1e-6) uncorrected++;
        }
    EXPECT_GE(lowest, -0.5);
    // without the ghost nodes most connections would be wrong
    EXPECT_GT(uncorrected, static_cast<int>(connections.cells.size()) / 2);
}

TEST(GhostNodes, InactiveCellsAreSkippedAndDoNotContribute)
{
    const Grid grid = triangle_grid(rectangle_mesh(), TriangleCenter::CENTROID);
    const Connections connections = connect_cells(grid);
    const int cell_count = static_cast<int>(grid.cells.size());
    const GhostNodes one = layer_ghost_nodes(grid, connections, flat_layers(grid, 1));
    // the second layer has no cell 0, and each of its cells is also in the
    // first layer
    std::vector<int> idomain(2 * cell_count, 1);
    idomain[cell_count] = 0;
    const GhostNodes two = layer_ghost_nodes(grid, connections, flat_layers(grid, 2, idomain));
    int first_layer = 0;
    for (const GhostNode & node : two.nodes)
    {
        const int layer = node.cell / cell_count;
        EXPECT_EQ(node.other / cell_count, layer);
        for (const int j : node.contributors)
        {
            EXPECT_EQ(j / cell_count, layer);
            EXPECT_NE(idomain[j], 0);
        }
        EXPECT_NE(idomain[node.cell], 0);
        EXPECT_NE(idomain[node.other], 0);
        if (layer == 0) first_layer++;
    }
    EXPECT_EQ(first_layer, static_cast<int>(one.nodes.size()));
    // a ghost node of the first layer without cell 0 is the same in the
    // second, and one with it is chosen again from active cells
    std::map<std::pair<int, int>, GhostNode> second;
    for (const GhostNode & node : two.nodes)
        if (node.cell >= cell_count)
            second[{node.cell - cell_count, node.other - cell_count}] = node;
    int same = 0;
    for (const GhostNode & node : one.nodes)
    {
        if (node.cell == 0 || node.other == 0 || node.contributors[0] == 0 ||
            node.contributors[1] == 0)
            continue;
        const auto found = second.find({node.cell, node.other});
        ASSERT_NE(found, second.end());
        EXPECT_EQ(found->second.contributors[0], node.contributors[0] + cell_count);
        EXPECT_EQ(found->second.contributors[1], node.contributors[1] + cell_count);
        EXPECT_EQ(found->second.weights, node.weights);
        same++;
    }
    EXPECT_GT(same, 0);
    EXPECT_LT(two.nodes.size() + two.left_out, 2 * one.nodes.size());
}

TEST(GhostNodes, ErrorsGiveTheReason)
{
    const Grid grid = triangle_grid(rectangle_mesh(), TriangleCenter::CENTROID);
    const Connections connections = connect_cells(grid);
    const Grid other = two_triangles(true);
    EXPECT_NE(error_of([&] { layer_ghost_nodes(grid, connections, flat_layers(other, 1)); })
                  .find("the layers have 2 cells, but the grid has"),
              std::string::npos);
    EXPECT_NE(error_of([&] { layer_ghost_nodes(other, connections, flat_layers(other, 1)); })
                  .find("the connections do not match the grid's 2 cells"),
              std::string::npos);
    // the middle cell's connection back to the first made a second one to
    // the last
    const Grid three = three_cells(0.45);
    Connections one_way = connect_cells(three);
    one_way.cells[one_way.offsets[1]] = 2;
    EXPECT_EQ(error_of([&] { layer_ghost_nodes(three, one_way, flat_layers(three, 1)); }),
              "cell 0 connects to cell 1, but cell 1 does not connect to it");
    // the first cell's only connection removed
    one_way = connect_cells(three);
    for (auto * values : {&one_way.distances, &one_way.widths, &one_way.angles})
        values->erase(values->begin());
    one_way.cells.erase(one_way.cells.begin());
    for (std::size_t cell = 1; cell < one_way.offsets.size(); cell++) one_way.offsets[cell]--;
    EXPECT_EQ(error_of([&] { layer_ghost_nodes(three, one_way, flat_layers(three, 1)); }),
              "cell 1 connects to cell 0, but cell 0 does not connect to it");
}
