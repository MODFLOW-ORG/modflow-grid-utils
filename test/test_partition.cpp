// Tests the balanced split by METIS: each submodel of the rectangle's Voronoi
// grid has about the same number of active cells and is in one piece, the
// split is the same on every run, a grid in pieces is split, an empty
// submodel or a bad count is an error; skipped where
// the library was built without METIS, which is then the error.

#include <algorithm>
#include <cstddef>
#include <set>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "error.hpp"
#include "geometry.hpp"
#include "grid.hpp"
#include "helpers.hpp"
#include "layers.hpp"
#include "mesh.hpp"
#include "meshes.hpp"
#include "partition.hpp"

using namespace triangle_utils;
using test_helpers::error_message;
using test_meshes::rectangle_mesh;

namespace
{

struct Case
{
    Grid grid;
    Connections connections;
    Layers layers;
};

Case two_layers()
{
    Case found;
    found.grid = voronoi_grid(rectangle_mesh());
    found.connections = connect_cells(found.grid);
    const std::size_t count = found.grid.cells.size();
    std::vector<double> bottoms(2 * count, 0.0);
    std::fill(bottoms.begin(), bottoms.begin() + count, 5.0);
    found.layers = layer_grid(found.grid, 2, std::vector<double>(count, 10.0), bottoms, {}, 0.0);
    return found;
}

} // namespace

TEST(Partition, SubmodelsAreBalancedAndWhole)
{
    if (!has_metis()) GTEST_SKIP() << "built without METIS";
    const Case split = two_layers();
    const std::size_t count = split.grid.cells.size();
    for (const int parts : {2, 3, 4})
    {
        const auto models = balanced_submodels(split.connections, split.layers, parts);
        ASSERT_EQ(models.size(), count);
        EXPECT_EQ(models, balanced_submodels(split.connections, split.layers, parts));
        for (int model = 0; model < parts; model++)
        {
            const auto size = std::count(models.begin(), models.end(), model);
            // within METIS's default 3 percent imbalance, and a cell
            EXPECT_LE(size, static_cast<long>(1.03 * count / parts) + 1) << parts;
            ASSERT_GT(size, 0) << parts;
            // one piece: every cell of the submodel reached from its first
            std::vector<bool> reached(count, false);
            std::vector<int> stack{
                static_cast<int>(std::find(models.begin(), models.end(), model) - models.begin())};
            reached[stack[0]] = true;
            long seen = 0;
            while (!stack.empty())
            {
                const int cell = stack.back();
                stack.pop_back();
                seen++;
                for (int j = split.connections.offsets[cell];
                     j < split.connections.offsets[cell + 1]; j++)
                {
                    const int other = split.connections.cells[j];
                    if (models[other] == model && !reached[other])
                    {
                        reached[other] = true;
                        stack.push_back(other);
                    }
                }
            }
            EXPECT_EQ(seen, size) << parts;
        }
    }
    EXPECT_EQ(balanced_submodels(split.connections, split.layers, 1), std::vector<int>(count, 0));
}

TEST(Partition, GridInPiecesIsSplit)
{
    if (!has_metis()) GTEST_SKIP() << "built without METIS";
    // two rectangles apart, which no submodel can join, so the split falls
    // back from one piece each
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {4.0, 0.0}, {4.0, 3.0}, {0.0, 3.0}}, 0.0, 1});
    geometry.polygons.push_back({{{6.0, 0.0}, {10.0, 0.0}, {10.0, 3.0}, {6.0, 3.0}}, 0.0, 1});
    MeshOptions options;
    options.maximum_area = 0.3;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    const Grid grid = voronoi_grid(generate_mesh(geometry, options));
    const std::size_t count = grid.cells.size();
    const Layers layers = layer_grid(grid, 1, std::vector<double>(count, 1.0),
                                     std::vector<double>(count, 0.0), {}, 0.0);
    const auto models = balanced_submodels(connect_cells(grid), layers, 3);
    for (int model = 0; model < 3; model++)
        EXPECT_GT(std::count(models.begin(), models.end(), model), 0);
}

TEST(Partition, EmptySubmodelsAreErrors)
{
    if (!has_metis()) GTEST_SKIP() << "built without METIS";
    const Case split = two_layers();
    const int cells = static_cast<int>(split.grid.cells.size());
    // as many submodels as cells leaves some empty, or none, which is fine
    std::string message;
    try
    {
        const auto models = balanced_submodels(split.connections, split.layers, cells);
        EXPECT_EQ(std::set<int>(models.begin(), models.end()).size(),
                  static_cast<std::size_t>(cells));
    }
    catch (const Error & error)
    {
        message = error.what();
        EXPECT_NE(message.find("empty"), std::string::npos);
    }
}

TEST(Partition, BadCountsAreErrors)
{
    const Case split = two_layers();
    if (!has_metis())
    {
        EXPECT_NE(error_message([&] { balanced_submodels(split.connections, split.layers, 2); })
                      .find("without METIS"),
                  std::string::npos);
        return;
    }
    for (const int parts : {0, static_cast<int>(split.grid.cells.size()) + 1})
        EXPECT_NE(error_message([&] { balanced_submodels(split.connections, split.layers, parts); })
                      .find("the submodel count is"),
                  std::string::npos);
}
