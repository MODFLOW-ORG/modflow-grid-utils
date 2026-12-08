// Tests the balanced split by METIS: each submodel of the rectangle's Voronoi
// grid has about the same number of active cells and is in one piece, the
// split is the same on every run, and a bad count is an error; skipped where
// the library was built without METIS, which is then the error.

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "grid.hpp"
#include "helpers.hpp"
#include "layers.hpp"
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
