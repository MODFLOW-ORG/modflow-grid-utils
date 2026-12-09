// Tests the balanced split by METIS: each submodel of the rectangle's Voronoi
// grid has about the same number of active cells and is in one piece, the
// split is the same on every run, a grid in pieces is split, a fault's and a
// lake's cells stay in one submodel, heavy weights keep the split out of an
// area, an empty submodel, a bad count, a group too large, a bad weight, or
// weights that sum past METIS's integers are errors; skipped where the library was built without METIS, which is
// then the error.

#include <algorithm>
#include <climits>
#include <cmath>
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

using namespace mgu;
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

TEST(Partition, GroupsStayInOneSubmodel)
{
    if (!has_metis()) GTEST_SKIP() << "built without METIS";
    const Case split = two_layers();
    const std::size_t count = split.grid.cells.size();
    // a fault across the middle, where a split in two would cut, and a lake
    std::vector<int> fault, lake;
    for (std::size_t cell = 0; cell < count; cell++)
    {
        const Point & center = split.grid.centers[cell];
        if (center.x > 4.0 && center.x < 6.0 && center.y < 3.0) fault.push_back(cell);
        if (std::hypot(center.x - 8.0, center.y - 2.0) < 1.2) lake.push_back(cell);
    }
    ASSERT_GT(fault.size(), 1u);
    ASSERT_GT(lake.size(), 1u);
    for (const int parts : {2, 3})
    {
        const auto models =
            balanced_submodels(split.connections, split.layers, parts, {fault, lake});
        for (const auto & group : {fault, lake})
            for (const int cell : group) EXPECT_EQ(models[cell], models[group[0]]) << parts;
        for (int model = 0; model < parts; model++)
            EXPECT_GT(std::count(models.begin(), models.end(), model), 0) << parts;
    }
}

TEST(Partition, WeightsKeepTheSplitOutOfAnArea)
{
    if (!has_metis()) GTEST_SKIP() << "built without METIS";
    const Case split = two_layers();
    const std::size_t count = split.grid.cells.size();
    // the lower middle, where a split in two would cut
    std::vector<int> weights(count, 1);
    for (std::size_t cell = 0; cell < count; cell++)
    {
        const Point & center = split.grid.centers[cell];
        if (center.x > 3.5 && center.x < 6.5 && center.y < 2.5) weights[cell] = 1000;
    }
    const auto cut_inside = [&](const std::vector<int> & models)
    {
        int cut = 0;
        for (std::size_t cell = 0; cell < count; cell++)
            for (int k = split.connections.offsets[cell]; k < split.connections.offsets[cell + 1];
                 k++)
            {
                const int other = split.connections.cells[k];
                if (models[cell] != models[other] && weights[cell] > 1 && weights[other] > 1) cut++;
            }
        return cut;
    };
    const int plain = cut_inside(balanced_submodels(split.connections, split.layers, 2));
    const int weighted =
        cut_inside(balanced_submodels(split.connections, split.layers, 2, {}, weights));
    EXPECT_GT(plain, 0);
    EXPECT_LT(weighted, plain);
}

TEST(Partition, BadGroupsAndWeightsAreErrors)
{
    if (!has_metis()) GTEST_SKIP() << "built without METIS";
    const Case split = two_layers();
    const int count = static_cast<int>(split.grid.cells.size());
    const auto fails = [&](const std::vector<std::vector<int>> & together,
                           const std::vector<int> & weights, int parts)
    {
        return error_message(
            [&] { balanced_submodels(split.connections, split.layers, parts, together, weights); });
    };
    std::vector<int> all(count), most(count * 3 / 4);
    for (int cell = 0; cell < count; cell++) all[cell] = cell;
    for (int cell = 0; cell < count * 3 / 4; cell++) most[cell] = cell;
    EXPECT_NE(fails({all}, {}, 2).find("leave only 1"), std::string::npos);
    EXPECT_NE(fails({most}, {}, 2).find("group 0 keeps"), std::string::npos);
    EXPECT_NE(fails({{0, count}}, {}, 2).find("is not from 0"), std::string::npos);
    EXPECT_NE(fails({}, std::vector<int>(count, 0), 2).find("at least 1"), std::string::npos);
    EXPECT_NE(fails({}, {1, 1}, 2).find("weights, but"), std::string::npos);
    // weights whose sum passes METIS's integers, where an int can give them
    const long long connections = split.connections.cells.size();
    const long long weight = metis_integer_max() / connections + 1;
    if (weight <= INT_MAX)
        EXPECT_NE(fails({}, std::vector<int>(count, static_cast<int>(weight)), 2)
                      .find("more than METIS takes"),
                  std::string::npos);
}
