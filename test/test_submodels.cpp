// Tests splitting layers into submodels: each cell is in one submodel in
// every layer, the submodels' DISU data and the exchanges between them hold
// every connection of the whole layers once, each exchange connection has
// the whole grid's distances, width, and angle, and bad submodel numbers
// are errors.

#include <cstddef>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "grid.hpp"
#include "helpers.hpp"
#include "layers.hpp"
#include "meshes.hpp"
#include "submodels.hpp"

using namespace triangle_utils;
using test_helpers::error_message;
using test_meshes::rectangle_mesh;

namespace
{

// The Voronoi grid of the rectangle in two layers, the lower one with an
// inactive cell, and the submodel of each cell: west or east of x = 5, or
// in a third submodel north of y = 3 if three.
struct Split
{
    Grid grid;
    Connections connections;
    Layers layers;
    std::vector<int> model_of_cell;
};

Split split_case(int model_count)
{
    Split split;
    split.grid = voronoi_grid(rectangle_mesh());
    split.connections = connect_cells(split.grid);
    const std::size_t count = split.grid.cells.size();
    std::vector<double> top(count, 10.0), bottoms(2 * count);
    for (std::size_t cell = 0; cell < count; cell++)
    {
        bottoms[cell] = 5.0;
        bottoms[count + cell] = 0.0;
    }
    std::vector<int> idomain(2 * count, 1);
    idomain[count + count / 2] = 0;
    split.layers = layer_grid(split.grid, 2, top, bottoms, idomain, 0.0);
    for (const Point & center : split.grid.centers)
        split.model_of_cell.push_back(model_count == 3 && center.y > 3.0 ? 2
                                      : center.x < 5.0                   ? 0
                                                                         : 1);
    return split;
}

} // namespace

TEST(Submodels, EachCellIsInOneSubmodel)
{
    const Split split = split_case(2);
    const auto submodels =
        split_layers(split.grid, split.connections, split.layers, split.model_of_cell);
    ASSERT_EQ(submodels.models.size(), 2u);
    std::vector<int> seen(split.grid.cells.size(), 0);
    for (std::size_t m = 0; m < 2; m++)
    {
        const auto & model = submodels.models[m];
        EXPECT_EQ(model.grid.cells.size(), model.cells.size());
        EXPECT_EQ(model.layers.cell_count, static_cast<int>(model.cells.size()));
        for (std::size_t local = 0; local < model.cells.size(); local++)
        {
            const int cell = model.cells[local];
            seen[cell]++;
            EXPECT_EQ(split.model_of_cell[cell], static_cast<int>(m));
            EXPECT_EQ(model.grid.centers[local].x, split.grid.centers[cell].x);
            EXPECT_EQ(model.grid.centers[local].y, split.grid.centers[cell].y);
            EXPECT_EQ(model.grid.cells[local].size(), split.grid.cells[cell].size());
            for (std::size_t corner = 0; corner < model.grid.cells[local].size(); corner++)
            {
                const Point & a = model.grid.vertices[model.grid.cells[local][corner]];
                const Point & b = split.grid.vertices[split.grid.cells[cell][corner]];
                EXPECT_EQ(a.x, b.x);
                EXPECT_EQ(a.y, b.y);
            }
            for (int layer = 0; layer < 2; layer++)
            {
                const std::size_t whole = layer * split.grid.cells.size() + cell;
                const std::size_t part = layer * model.cells.size() + local;
                EXPECT_EQ(model.layers.bottoms[part], split.layers.bottoms[whole]);
                EXPECT_EQ(model.layers.idomain[part], split.layers.idomain[whole]);
            }
        }
    }
    for (const int count : seen) EXPECT_EQ(count, 1);
}

TEST(Submodels, ConnectionsAreHeldOnce)
{
    for (const int model_count : {2, 3})
    {
        const Split split = split_case(model_count);
        const Disu whole = layer_disu(split.grid, split.connections, split.layers);
        const auto submodels =
            split_layers(split.grid, split.connections, split.layers, split.model_of_cell);
        // the nodes and the connections between different cells
        std::size_t nodes = 0, connections = 0;
        for (const auto & model : submodels.models)
        {
            nodes += model.disu.cells.size();
            connections += model.disu.nodes.size() - model.disu.cells.size();
        }
        for (const auto & exchange : submodels.exchanges)
        {
            EXPECT_LT(exchange.first, exchange.second);
            // each listed once, where DISU lists it from both nodes
            connections += 2 * exchange.cells1.size();
        }
        EXPECT_EQ(nodes, whole.cells.size()) << model_count;
        EXPECT_EQ(connections, whole.nodes.size() - whole.cells.size()) << model_count;
        EXPECT_EQ(submodels.exchanges.size(), model_count == 2 ? 1u : 3u);
    }
}

TEST(Submodels, ExchangesKeepTheFaces)
{
    for (const int model_count : {2, 3})
    {
        const Split split = split_case(model_count);
        const auto submodels =
            split_layers(split.grid, split.connections, split.layers, split.model_of_cell);
        const std::size_t count = split.grid.cells.size();
        for (const auto & exchange : submodels.exchanges)
        {
            const auto & first = submodels.models[exchange.first];
            const auto & second = submodels.models[exchange.second];
            ASSERT_GT(exchange.cells1.size(), 0u);
            for (std::size_t i = 0; i < exchange.cells1.size(); i++)
            {
                const int layer = exchange.cells1[i] / first.layers.cell_count;
                EXPECT_EQ(exchange.cells2[i] / second.layers.cell_count, layer);
                const int cell = first.cells[exchange.cells1[i] % first.layers.cell_count];
                const int other = second.cells[exchange.cells2[i] % second.layers.cell_count];
                EXPECT_EQ(split.model_of_cell[cell], exchange.first);
                EXPECT_EQ(split.model_of_cell[other], exchange.second);
                EXPECT_GT(split.layers.idomain[layer * count + cell], 0);
                EXPECT_GT(split.layers.idomain[layer * count + other], 0);
                EXPECT_EQ(first.disu.cells[exchange.nodes1[i]], exchange.cells1[i]);
                EXPECT_EQ(second.disu.cells[exchange.nodes2[i]], exchange.cells2[i]);
                // the whole grid's face, from each side
                bool found = false;
                for (int j = split.connections.offsets[cell];
                     j < split.connections.offsets[cell + 1]; j++)
                    if (split.connections.cells[j] == other)
                    {
                        found = true;
                        EXPECT_EQ(exchange.distances1[i], split.connections.distances[j]);
                        EXPECT_EQ(exchange.widths[i], split.connections.widths[j]);
                        EXPECT_EQ(exchange.angles[i], split.connections.angles[j]);
                    }
                EXPECT_TRUE(found);
                for (int j = split.connections.offsets[other];
                     j < split.connections.offsets[other + 1]; j++)
                    if (split.connections.cells[j] == cell)
                        EXPECT_EQ(exchange.distances2[i], split.connections.distances[j]);
            }
        }
    }
}

TEST(Submodels, BadSubmodelsAreErrors)
{
    Split split = split_case(2);
    auto models = split.model_of_cell;
    models.pop_back();
    EXPECT_NE(
        error_message([&] { split_layers(split.grid, split.connections, split.layers, models); })
            .find("cells"),
        std::string::npos);
    models = split.model_of_cell;
    models[0] = -1;
    EXPECT_NE(
        error_message([&] { split_layers(split.grid, split.connections, split.layers, models); })
            .find("numbered from 0"),
        std::string::npos);
    models = split.model_of_cell;
    models[0] = static_cast<int>(models.size());
    EXPECT_NE(
        error_message([&] { split_layers(split.grid, split.connections, split.layers, models); })
            .find("but the grid has"),
        std::string::npos);
    models = split.model_of_cell;
    for (int & model : models)
        if (model == 1) model = 2;
    EXPECT_EQ(
        error_message([&] { split_layers(split.grid, split.connections, split.layers, models); }),
        "submodel 1 has no cells");
}
