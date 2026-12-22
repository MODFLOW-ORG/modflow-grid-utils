// Layers of a grid split into the submodels of a MODFLOW 6 simulation, with
// the GWF-GWF exchanges between them.

#include "submodels.hpp"

#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>
#include <utility>
#include <vector>

#include "error.hpp"
#include "ghost_nodes.hpp"

namespace mgu
{

namespace
{

// The submodel's grid: its cells, with the vertices they use, numbered in
// the whole grid's order.
Grid sub_grid(const Grid & grid, const std::vector<int> & cells)
{
    std::vector<int> vertex_of(grid.vertices.size(), -1);
    for (const int cell : cells)
        for (const int vertex : grid.cells[cell]) vertex_of[vertex] = 0;
    Grid sub;
    for (std::size_t vertex = 0; vertex < vertex_of.size(); vertex++)
        if (vertex_of[vertex] == 0)
        {
            vertex_of[vertex] = static_cast<int>(sub.vertices.size());
            sub.vertices.push_back(grid.vertices[vertex]);
        }
    const auto count = static_cast<std::size_t>(grid.attribute_count);
    sub.attribute_count = grid.attribute_count;
    for (const int cell : cells)
    {
        std::vector<int> corners;
        for (const int vertex : grid.cells[cell]) corners.push_back(vertex_of[vertex]);
        sub.cells.push_back(std::move(corners));
        sub.centers.push_back(grid.centers[cell]);
        if (!grid.sources.empty()) sub.sources.push_back(grid.sources[cell]);
        if (!grid.vertex_cells.empty()) sub.vertex_cells.push_back(grid.vertex_cells[cell]);
        for (std::size_t i = 0; i < count; i++)
            sub.attributes.push_back(grid.attributes[cell * count + i]);
    }
    return sub;
}

// The connections between the submodel's cells, from the whole grid's.
Connections sub_connections(const Connections & connections, const std::vector<int> & cells,
                            const std::vector<int> & local)
{
    Connections sub;
    sub.offsets.push_back(0);
    for (const int cell : cells)
    {
        for (int i = connections.offsets[cell]; i < connections.offsets[cell + 1]; i++)
        {
            const int other = connections.cells[i];
            if (local[other] < 0) continue;
            sub.cells.push_back(local[other]);
            sub.distances.push_back(connections.distances[i]);
            sub.widths.push_back(connections.widths[i]);
            sub.angles.push_back(connections.angles[i]);
        }
        sub.offsets.push_back(static_cast<int>(sub.cells.size()));
    }
    return sub;
}

// The submodel's layers: the whole layers' values of its cells.
Layers sub_layers(const Layers & layers, const std::vector<int> & cells)
{
    Layers sub;
    sub.layer_count = layers.layer_count;
    sub.cell_count = static_cast<int>(cells.size());
    sub.minimum_thickness = layers.minimum_thickness;
    sub.full_connectivity = layers.full_connectivity;
    sub.ghost_node_tolerance = layers.ghost_node_tolerance;
    for (const int cell : cells) sub.top.push_back(layers.top[cell]);
    for (int layer = 0; layer < layers.layer_count; layer++)
        for (const int cell : cells)
        {
            const std::size_t i = static_cast<std::size_t>(layer) * layers.cell_count + cell;
            sub.bottoms.push_back(layers.bottoms[i]);
            sub.idomain.push_back(layers.idomain[i]);
            if (!layers.given_idomain.empty()) sub.given_idomain.push_back(layers.given_idomain[i]);
        }
    return sub;
}

} // namespace

Submodels split_layers(const Grid & grid, const Connections & connections, const Layers & layers,
                       const std::vector<int> & model_of_cell)
{
    const std::size_t cell_count = grid.cells.size();
    if (model_of_cell.size() != cell_count || connections.offsets.size() != cell_count + 1 ||
        static_cast<std::size_t>(layers.cell_count) != cell_count)
        throw Error(message("the grid has ", cell_count, " cells, but the submodels have ",
                            model_of_cell.size(), ", the connections ",
                            connections.offsets.size() - 1, ", and the layers ",
                            layers.cell_count));
    const std::size_t values = static_cast<std::size_t>(layers.layer_count) * cell_count;
    if (layers.layer_count < 1 || layers.top.size() != cell_count ||
        layers.bottoms.size() != values || layers.idomain.size() != values ||
        (!layers.given_idomain.empty() && layers.given_idomain.size() != values))
        throw Error(message("the layers' values do not match ", layers.layer_count, " layers of ",
                            cell_count, " cells"));
    int model_count = 0;
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        if (model_of_cell[cell] < 0)
            throw Error(message("cell ", cell, " has submodel ", model_of_cell[cell],
                                ", but submodels are numbered from 0"));
        // no more submodels than cells can each have one
        if (static_cast<std::size_t>(model_of_cell[cell]) >= cell_count)
            throw Error(message("cell ", cell, " has submodel ", model_of_cell[cell],
                                ", but the grid has ", cell_count, " cells"));
        model_count = std::max(model_count, model_of_cell[cell] + 1);
    }

    Submodels result;
    result.models.resize(static_cast<std::size_t>(model_count));
    // each cell's number within its submodel
    std::vector<int> local(cell_count);
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        auto & model = result.models[model_of_cell[cell]];
        local[cell] = static_cast<int>(model.cells.size());
        model.cells.push_back(static_cast<int>(cell));
    }
    for (int m = 0; m < model_count; m++)
    {
        auto & model = result.models[m];
        if (model.cells.empty()) throw Error(message("submodel ", m, " has no cells"));
        std::vector<int> local_of(cell_count, -1);
        for (const int cell : model.cells) local_of[cell] = local[cell];
        model.grid = sub_grid(grid, model.cells);
        model.connections = sub_connections(connections, model.cells, local_of);
        model.layers = sub_layers(layers, model.cells);
        model.disu = layer_disu(model.grid, model.connections, model.layers);
    }

    // the DISU node of each cell of each submodel's layers, or -1
    std::vector<std::vector<int>> node_of(result.models.size());
    for (std::size_t m = 0; m < result.models.size(); m++)
    {
        const auto & model = result.models[m];
        node_of[m].assign(model.layers.idomain.size(), -1);
        for (std::size_t node = 0; node < model.disu.cells.size(); node++)
            node_of[m][model.disu.cells[node]] = static_cast<int>(node);
    }
    // the cells around each cell in its own submodel, from which its ghost
    // nodes on an exchange are interpolated
    std::vector<std::vector<int>> usable = cells_around(grid);
    for (std::size_t cell = 0; cell < cell_count; cell++)
        std::erase_if(usable[cell],
                      [&](int other) { return model_of_cell[other] != model_of_cell[cell]; });
    auto top_of = [&](std::size_t i)
    { return i < cell_count ? layers.top[i] : layers.bottoms[i - cell_count]; };
    std::map<std::pair<int, int>, Exchange> exchanges;
    for (int layer = 0; layer < layers.layer_count; layer++)
        for (std::size_t cell = 0; cell < cell_count; cell++)
            for (int i = connections.offsets[cell]; i < connections.offsets[cell + 1]; i++)
                // the other cell's layers: its own, or with full connectivity
                // any whose elevations overlap
                for (int layer2 = layers.full_connectivity ? 0 : layer;
                     layer2 < (layers.full_connectivity ? layers.layer_count : layer + 1); layer2++)
                {
                    const int other = connections.cells[i];
                    const int first = model_of_cell[cell], second = model_of_cell[other];
                    if (first >= second) continue;
                    const std::size_t at = static_cast<std::size_t>(layer) * cell_count;
                    const std::size_t at2 = static_cast<std::size_t>(layer2) * cell_count;
                    if (layers.idomain[at + cell] <= 0 || layers.idomain[at2 + other] <= 0)
                        continue;
                    // as layer_disu() connects them
                    if (layers.full_connectivity &&
                        std::min(top_of(at + cell), top_of(at2 + other)) <=
                            std::max(layers.bottoms[at + cell], layers.bottoms[at2 + other]))
                        continue;
                    // the face as the other cell sees it, for its distance
                    const auto begin = connections.cells.begin() + connections.offsets[other];
                    const auto end = connections.cells.begin() + connections.offsets[other + 1];
                    const auto back = std::lower_bound(begin, end, static_cast<int>(cell));
                    auto & exchange = exchanges[{first, second}];
                    exchange.first = first;
                    exchange.second = second;
                    const int cell1 = layer * result.models[first].layers.cell_count + local[cell];
                    const int cell2 =
                        layer2 * result.models[second].layers.cell_count + local[other];
                    exchange.cells1.push_back(cell1);
                    exchange.cells2.push_back(cell2);
                    exchange.nodes1.push_back(node_of[first][cell1]);
                    exchange.nodes2.push_back(node_of[second][cell2]);
                    exchange.directions.push_back(layers.full_connectivity ? 2 : 1);
                    exchange.distances1.push_back(connections.distances[i]);
                    exchange.distances2.push_back(
                        connections.distances[connections.offsets[other] + (back - begin)]);
                    exchange.widths.push_back(connections.widths[i]);
                    exchange.angles.push_back(connections.angles[i]);
                    // full connectivity has no ghost nodes
                    std::optional<GhostNode> ghost;
                    if (!layers.full_connectivity)
                        ghost = connection_ghost_node(
                            grid, connections, static_cast<int>(cell), i, usable[cell],
                            [&](int around) { return layers.idomain[at + around] > 0; },
                            layers.ghost_node_tolerance);
                    std::array<int, 2> ghost_cells{-1, -1};
                    std::array<double, 2> ghost_weights{0.0, 0.0};
                    if (ghost && ghost->contributors[0] >= 0)
                    {
                        const int count1 = result.models[first].layers.cell_count;
                        for (int k = 0; k < 2; k++)
                            ghost_cells[k] = layer * count1 + local[ghost->contributors[k]];
                        ghost_weights = ghost->weights;
                    }
                    else if (ghost)
                        exchange.ghost_left_out++;
                    exchange.ghost_cells.push_back(ghost_cells);
                    exchange.ghost_weights.push_back(ghost_weights);
                }
    for (auto & [pair, exchange] : exchanges) result.exchanges.push_back(std::move(exchange));
    return result;
}

std::vector<int> cell_polygons(const Grid & grid, const std::vector<Chain> & polygons)
{
    for (std::size_t polygon = 0; polygon < polygons.size(); polygon++)
        if (polygons[polygon].points.size() < 3)
            throw Error(message("polygon ", polygon, " has ", polygons[polygon].points.size(),
                                " points, but at least 3 are needed"));
    std::vector<int> found(grid.cells.size(), -1);
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        // the centroid of the cell's area, inside it even where its center is
        // on its edge, as on a divide or the boundary
        double area = 0.0, x = 0.0, y = 0.0;
        const auto & corners = grid.cells[cell];
        // about the cell's center, so large coordinates keep their digits
        const Point & origin = grid.centers[cell];
        for (std::size_t k = 0; k < corners.size(); k++)
        {
            const Point & pa = grid.vertices[corners[k]];
            const Point & pb = grid.vertices[corners[(k + 1) % corners.size()]];
            const Point a{pa.x - origin.x, pa.y - origin.y};
            const Point b{pb.x - origin.x, pb.y - origin.y};
            const double cross = a.x * b.y - b.x * a.y;
            area += cross;
            x += (a.x + b.x) * cross;
            y += (a.y + b.y) * cross;
        }
        const Point centroid =
            area == 0.0 ? origin : Point{origin.x + x / (3.0 * area), origin.y + y / (3.0 * area)};
        for (std::size_t polygon = 0; polygon < polygons.size() && found[cell] < 0; polygon++)
        {
            // crossings of a ray east of the centroid
            const auto & points = polygons[polygon].points;
            bool inside = false;
            for (std::size_t k = 0, j = points.size() - 1; k < points.size(); j = k++)
                if ((points[k].y > centroid.y) != (points[j].y > centroid.y) &&
                    centroid.x < points[j].x + (centroid.y - points[j].y) *
                                                   (points[k].x - points[j].x) /
                                                   (points[k].y - points[j].y))
                    inside = !inside;
            if (inside) found[cell] = static_cast<int>(polygon);
        }
        if (found[cell] < 0)
            throw Error(message("cell ", cell, ", numbered from 0, at (", centroid.x, ", ",
                                centroid.y, ") is in no polygon"));
    }
    return found;
}

} // namespace mgu
