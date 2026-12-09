// A balanced split of layers into submodels, by METIS.

#include "partition.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <vector>

#include "error.hpp"

#ifdef MGU_METIS
#include <metis.h>
#endif

namespace mgu
{

bool has_metis()
{
#ifdef MGU_METIS
    return true;
#else
    return false;
#endif
}

namespace
{

// The root of a cell's group, compressing the path to it.
int root(std::vector<int> & parents, int cell)
{
    while (parents[cell] != cell)
    {
        parents[cell] = parents[parents[cell]];
        cell = parents[cell];
    }
    return cell;
}

} // namespace

long long metis_integer_max()
{
#ifdef MGU_METIS
    return std::numeric_limits<idx_t>::max();
#else
    return 0;
#endif
}

std::vector<int> balanced_submodels(const Connections & connections, const Layers & layers,
                                    int count, const std::vector<std::vector<int>> & together,
                                    const std::vector<int> & weights)
{
    const std::size_t cell_count = static_cast<std::size_t>(layers.cell_count);
    if (count < 1 || static_cast<std::size_t>(count) > cell_count)
        throw Error(message("the submodel count is ", count, ", but it must be from 1 to the ",
                            cell_count, " cells"));
    if (connections.offsets.size() != cell_count + 1)
        throw Error(message("the connections have ", connections.offsets.size() - 1,
                            " cells, but the layers have ", cell_count));
    for (std::size_t group = 0; group < together.size(); group++)
        for (const int cell : together[group])
            if (cell < 0 || static_cast<std::size_t>(cell) >= cell_count)
                throw Error(message("cell ", cell, " of group ", group, " is not from 0 to ",
                                    cell_count - 1));
    if (!weights.empty() && weights.size() != cell_count)
        throw Error(message("there are ", weights.size(), " weights, but ", cell_count, " cells"));
    for (std::size_t cell = 0; cell < weights.size(); cell++)
        if (weights[cell] < 1)
            throw Error(message("the weight of cell ", cell, " is ", weights[cell],
                                ", but it must be at least 1"));
    if (!has_metis())
        throw Error("the library was built without METIS (meson setup -Dmetis=enabled)");
    std::vector<int> models(cell_count, 0);
    if (count == 1) return models;
#ifdef MGU_METIS
    // each cell weighted by its active cells, at least 1
    std::vector<idx_t> active(cell_count, 0);
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        for (int layer = 0; layer < layers.layer_count; layer++)
            if (layers.idomain[layer * cell_count + cell] > 0) active[cell]++;
        active[cell] = std::max<idx_t>(active[cell], 1);
    }
    // the cells kept together become one vertex of the graph
    std::vector<int> parents(cell_count);
    std::iota(parents.begin(), parents.end(), 0);
    for (const auto & group : together)
        for (std::size_t k = 1; k < group.size(); k++)
            parents[root(parents, group[k])] = root(parents, group[0]);
    std::vector<int> vertex_of(cell_count, -1);
    std::vector<int> roots;
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        const int top = root(parents, static_cast<int>(cell));
        if (vertex_of[top] < 0)
        {
            vertex_of[top] = static_cast<int>(roots.size());
            roots.push_back(top);
        }
        vertex_of[cell] = vertex_of[top];
    }
    const std::size_t vertex_count = roots.size();
    if (static_cast<std::size_t>(count) > vertex_count)
        throw Error(message("the submodel count is ", count,
                            ", but the cells kept together "
                            "leave only ",
                            vertex_count, " to split"));
    std::vector<idx_t> vertex_weights(vertex_count, 0);
    idx_t total = 0;
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        vertex_weights[vertex_of[cell]] += active[cell];
        total += active[cell];
    }
    // a group larger than a submodel cannot be balanced
    for (std::size_t group = 0; group < together.size(); group++)
        if (!together[group].empty())
        {
            const idx_t size = vertex_weights[vertex_of[together[group][0]]];
            if (static_cast<long long>(size) * count > total)
                throw Error(message("group ", group, " keeps ", size, " of the ", total,
                                    " active cells together, more than one of ", count,
                                    " submodels holds"));
        }
    long long total_weight = 0;
    // the edges between vertices, each weighted by the sum of its
    // connections' weights, a connection's the larger of its cells'
    std::vector<std::map<int, long long>> edges(vertex_count);
    for (std::size_t cell = 0; cell < cell_count; cell++)
        for (int k = connections.offsets[cell]; k < connections.offsets[cell + 1]; k++)
        {
            const int other = connections.cells[k];
            const int from = vertex_of[cell], to = vertex_of[other];
            if (from == to) continue;
            const long long weight = weights.empty() ? 1 : std::max(weights[cell], weights[other]);
            edges[from][to] += weight;
            total_weight += weight;
        }
    // METIS sums the edge weights in its own integers
    if (total_weight > std::numeric_limits<idx_t>::max())
        throw Error(message("the connections' weights sum to ", total_weight,
                            ", more than METIS takes; give smaller weights"));
    std::vector<idx_t> offsets(1, 0), neighbors, edge_weights;
    for (const auto & vertex : edges)
    {
        for (const auto & [to, weight] : vertex)
        {
            neighbors.push_back(to);
            edge_weights.push_back(weight);
        }
        offsets.push_back(static_cast<idx_t>(neighbors.size()));
    }
    idx_t vertices = static_cast<idx_t>(vertex_count), constraints = 1, parts = count, cut = 0;
    std::vector<idx_t> part(vertex_count);
    idx_t options[METIS_NOPTIONS];
    METIS_SetDefaultOptions(options);
    // the same split on every run
    options[METIS_OPTION_SEED] = 0;
    // each submodel in one piece where the grid allows
    options[METIS_OPTION_CONTIG] = 1;
    int status = METIS_PartGraphKway(&vertices, &constraints, offsets.data(), neighbors.data(),
                                     vertex_weights.data(), nullptr, edge_weights.data(), &parts,
                                     nullptr, nullptr, options, &cut, part.data());
    if (status != METIS_OK)
    {
        // a grid in pieces cannot be split into connected submodels
        options[METIS_OPTION_CONTIG] = 0;
        status = METIS_PartGraphKway(&vertices, &constraints, offsets.data(), neighbors.data(),
                                     vertex_weights.data(), nullptr, edge_weights.data(), &parts,
                                     nullptr, nullptr, options, &cut, part.data());
    }
    if (status != METIS_OK) throw Error(message("METIS failed with status ", status));
    for (std::size_t cell = 0; cell < cell_count; cell++) models[cell] = part[vertex_of[cell]];
    // METIS can leave a part empty when there are nearly as many as cells
    std::vector<bool> used(static_cast<std::size_t>(count), false);
    for (const int model : models) used[model] = true;
    for (int model = 0; model < count; model++)
        if (!used[model])
            throw Error(message("METIS left submodel ", model, " of ", count,
                                " empty; split into fewer submodels"));
#endif
    return models;
}

} // namespace mgu
