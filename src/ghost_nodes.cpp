// Ghost-node correction data of layers, for the MODFLOW GNC package.

#include "ghost_nodes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include "error.hpp"

namespace mgu
{

namespace
{

// the distance of a center from the perpendicular bisector of a face, or
// between the centers of two cells that overlap vertically, as a fraction of
// the face's or overlap's width, within which it needs no ghost node
constexpr double OFFSET_FRACTION = 1e-9;

// how far below 0 a weight can round and its triangle still hold the ghost
// node
constexpr double INSIDE_TOLERANCE = 1e-12;

// the lowest weight of a ghost node outside its triangle, extrapolated; one
// farther outside is left out
constexpr double LOWEST_WEIGHT = -0.5;

// the smallest area of a triangle of centers, as a fraction of the product
// of its two sides from the cell's center, for it to interpolate
constexpr double AREA_FRACTION = 1e-9;

// Two cells that, with a ghost node's cell, interpolate its head.
struct Pair
{
    // the ghost node's cell
    int cell = 0;
    int first = 0;
    int second = 0;
    std::array<double, 2> weights{};
    // the smallest of the three weights
    double smallest = 0.0;
};

} // namespace

std::vector<std::vector<int>> cells_around(const Grid & grid)
{
    std::vector<std::vector<int>> at_vertex(grid.vertices.size());
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        for (const int vertex : grid.cells[cell])
            at_vertex[vertex].push_back(static_cast<int>(cell));
    std::vector<std::vector<int>> around(grid.cells.size());
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        auto & cells = around[cell];
        for (const int vertex : grid.cells[cell])
            for (const int other : at_vertex[vertex])
                if (other != static_cast<int>(cell)) cells.push_back(other);
        std::sort(cells.begin(), cells.end());
        cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    }
    return around;
}

namespace
{

// The pairs of cells around a cell whose centers, with the cell's, make a
// triangle that holds a point or is near it.
std::vector<Pair> pairs_around(const Grid & grid, int cell, const std::vector<int> & around,
                               const Point & point)
{
    const Point & c = grid.centers[cell];
    const double px = point.x - c.x, py = point.y - c.y;
    std::vector<Pair> pairs;
    for (std::size_t i = 0; i < around.size(); i++)
    {
        const Point & a = grid.centers[around[i]];
        const double ax = a.x - c.x, ay = a.y - c.y;
        for (std::size_t j = i + 1; j < around.size(); j++)
        {
            const Point & b = grid.centers[around[j]];
            const double bx = b.x - c.x, by = b.y - c.y;
            const double area = ax * by - ay * bx;
            if (!(std::abs(area) > AREA_FRACTION * std::hypot(ax, ay) * std::hypot(bx, by)))
                continue;
            Pair pair;
            pair.cell = cell;
            pair.first = around[i];
            pair.second = around[j];
            pair.weights[0] = (px * by - py * bx) / area;
            pair.weights[1] = (ax * py - ay * px) / area;
            pair.smallest = std::min(
                {1.0 - pair.weights[0] - pair.weights[1], pair.weights[0], pair.weights[1]});
            if (pair.smallest >= LOWEST_WEIGHT) pairs.push_back(pair);
        }
    }
    return pairs;
}

// Sort pairs into the order they are chosen in.
void sort_pairs(std::vector<Pair> & pairs)
{
    // those whose triangle holds the ghost node, the most weight on its own
    // cell first, which changes its row least; then the nearest outside
    const auto key = [](const Pair & p)
    {
        const bool inside = p.smallest >= -INSIDE_TOLERANCE;
        return std::make_tuple(!inside, inside ? p.weights[0] + p.weights[1] : -p.smallest, p.cell,
                               p.first, p.second);
    };
    std::sort(pairs.begin(), pairs.end(),
              [&](const Pair & p, const Pair & q) { return key(p) < key(q); });
}

// A connection that needs a ghost node, with where it would be in each of
// its cells and the pair chosen when every cell is active.
struct Corrected
{
    int cell = 0;
    int other = 0;
    Point ghost;
    Point other_ghost;
    bool has_pair = false;
    Pair best;
};

// The pairs, in either cell of a connection, that can interpolate its ghost
// node, in the order they are chosen in.
std::vector<Pair> connection_pairs(const Grid & grid, const std::vector<std::vector<int>> & around,
                                   const Corrected & c)
{
    auto pairs = pairs_around(grid, c.cell, around[c.cell], c.ghost);
    const auto other_pairs = pairs_around(grid, c.other, around[c.other], c.other_ghost);
    pairs.insert(pairs.end(), other_pairs.begin(), other_pairs.end());
    sort_pairs(pairs);
    return pairs;
}

} // namespace

std::optional<GhostNode> connection_ghost_node(const Grid & grid, const Connections & connections,
                                               int cell, int connection,
                                               const std::vector<int> & usable,
                                               const std::function<bool(int)> & active,
                                               double tolerance)
{
    const int other = connections.cells[connection];
    int back = connections.offsets[other];
    while (back < connections.offsets[other + 1] && connections.cells[back] != cell) back++;
    if (back == connections.offsets[other + 1])
        throw Error(message("cell ", cell, " connects to cell ", other, ", but cell ", other,
                            " does not connect to it"));
    const double angle = connections.angles[connection] * std::numbers::pi / 180.0;
    const double nx = std::cos(angle), ny = std::sin(angle);
    const Point & center = grid.centers[cell];
    const Point & other_center = grid.centers[other];
    const double apart = (other_center.x - center.x) * -ny + (other_center.y - center.y) * nx;
    const double between = connections.distances[connection] + connections.distances[back];
    if (std::abs(apart) <= OFFSET_FRACTION * connections.widths[connection] ||
        std::abs(apart) <= tolerance * std::hypot(apart, between))
        return std::nullopt;
    // on the line through the other center normal to the face, as far from it
    // as the cell's own center
    const Point ghost{other_center.x - between * nx, other_center.y - between * ny};
    auto pairs = pairs_around(grid, cell, usable, ghost);
    sort_pairs(pairs);
    GhostNode node{cell, other, {-1, -1}, {0.0, 0.0}};
    for (const Pair & pair : pairs)
        if (active(pair.first) && active(pair.second))
        {
            node.contributors = {pair.first, pair.second};
            node.weights = pair.weights;
            break;
        }
    return node;
}

GhostNodes layer_ghost_nodes(const Grid & grid, const Connections & connections,
                             const Layers & layers)
{
    const std::size_t cell_count = grid.cells.size();
    if (connections.offsets.size() != cell_count + 1)
        throw Error(message("the connections do not match the grid's ", cell_count, " cells"));
    if (layers.cell_count != static_cast<int>(cell_count))
        throw Error(message("the layers have ", layers.cell_count, " cells, but the grid has ",
                            cell_count));

    const auto around = cells_around(grid);
    std::vector<Corrected> corrected;
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        const Point & center = grid.centers[cell];
        for (int c = connections.offsets[cell]; c < connections.offsets[cell + 1]; c++)
        {
            const int other = connections.cells[c];
            int back = connections.offsets[other];
            while (back < connections.offsets[other + 1] &&
                   connections.cells[back] != static_cast<int>(cell))
                back++;
            if (back == connections.offsets[other + 1])
                throw Error(message("cell ", cell, " connects to cell ", other, ", but cell ",
                                    other, " does not connect to it"));
            // each connection once
            if (other < static_cast<int>(cell)) continue;
            const double angle = connections.angles[c] * std::numbers::pi / 180.0;
            const double nx = std::cos(angle), ny = std::sin(angle);
            const Point & other_center = grid.centers[other];
            // how far apart the centers are along the face
            const double apart =
                (other_center.x - center.x) * -ny + (other_center.y - center.y) * nx;
            const double between = connections.distances[c] + connections.distances[back];
            if (std::abs(apart) <= OFFSET_FRACTION * connections.widths[c] ||
                std::abs(apart) <= layers.ghost_node_tolerance * std::hypot(apart, between))
                continue;
            Corrected connection;
            connection.cell = static_cast<int>(cell);
            connection.other = other;
            // in either cell, on the line through the other center normal to
            // the face, as far from it as the cell's own center
            connection.ghost = {other_center.x - between * nx, other_center.y - between * ny};
            connection.other_ghost = {center.x + between * nx, center.y + between * ny};
            const auto pairs = connection_pairs(grid, around, connection);
            connection.has_pair = !pairs.empty();
            if (connection.has_pair) connection.best = pairs.front();
            corrected.push_back(connection);
        }
    }

    GhostNodes ghost_nodes;
    const auto active = [&](int layer, int cell)
    { return layers.idomain[static_cast<std::size_t>(layer) * cell_count + cell] > 0; };
    for (int layer = 0; layer < layers.layer_count; layer++)
    {
        const int first = layer * static_cast<int>(cell_count);
        const auto both_active = [&](const Pair & p)
        { return active(layer, p.first) && active(layer, p.second); };
        for (const Corrected & c : corrected)
        {
            if (!active(layer, c.cell) || !active(layer, c.other)) continue;
            std::optional<Pair> pair;
            if (c.has_pair && both_active(c.best))
                pair = c.best;
            else if (c.has_pair)
            {
                // found again only where a cell of the best pair is not
                // active, so the pairs are not kept for every connection
                const auto pairs = connection_pairs(grid, around, c);
                const auto found = std::find_if(pairs.begin(), pairs.end(), both_active);
                if (found != pairs.end()) pair = *found;
            }
            if (!pair)
            {
                ghost_nodes.left_out++;
                continue;
            }
            const int other = pair->cell == c.cell ? c.other : c.cell;
            ghost_nodes.nodes.push_back({first + pair->cell,
                                         first + other,
                                         {first + pair->first, first + pair->second},
                                         pair->weights});
        }
    }
    return ghost_nodes;
}

GhostNodes layer_grids_ghost_nodes(const LayerGrids & layers,
                                   const std::vector<Connections> & connections)
{
    const std::size_t layer_count = layers.grids.size();
    if (connections.size() != layer_count)
        throw Error(message("there are ", layer_count, " layers but ", connections.size(),
                            " sets of connections"));
    GhostNodes ghost_nodes;
    // the cells around each cell of each layer
    std::vector<std::vector<std::vector<int>>> around;
    for (std::size_t layer = 0; layer < layer_count; layer++)
    {
        const Grid & grid = layers.grids[layer].grid;
        const int first = layers.offsets[layer];
        Layers one;
        one.layer_count = 1;
        one.cell_count = static_cast<int>(grid.cells.size());
        one.idomain.assign(layers.idomain.begin() + first,
                           layers.idomain.begin() + layers.offsets[layer + 1]);
        const GhostNodes found = layer_ghost_nodes(grid, connections[layer], one);
        for (GhostNode node : found.nodes)
        {
            node.cell += first;
            node.other += first;
            node.contributors[0] += first;
            node.contributors[1] += first;
            ghost_nodes.nodes.push_back(node);
        }
        ghost_nodes.left_out += found.left_out;
        around.push_back(cells_around(grid));
    }

    // the layer of each layer cell
    std::vector<int> layer_of(layers.offsets.back());
    for (std::size_t layer = 0; layer < layer_count; layer++)
        std::fill(layer_of.begin() + layers.offsets[layer],
                  layer_of.begin() + layers.offsets[layer + 1], static_cast<int>(layer));
    const auto active = [&](int i) { return layers.idomain[i] > 0; };
    for (const Overlap & overlap : layers.vertical)
    {
        if (!active(overlap.upper) || !active(overlap.lower)) continue;
        const auto local = [&](int i) { return i - layers.offsets[layer_of[i]]; };
        // the larger cell holds the ghost node, at the smaller cell's center,
        // or the smaller one, at the larger's, where the larger cannot
        // interpolate it
        const bool upper_larger = layers.areas[overlap.upper] >= layers.areas[overlap.lower];
        const auto try_in = [&](int cell, int other) -> bool
        {
            const Grid & grid = layers.grids[layer_of[cell]].grid;
            const Grid & other_grid = layers.grids[layer_of[other]].grid;
            const Point & there = other_grid.centers[local(other)];
            const int first = layers.offsets[layer_of[cell]];
            const auto & cells_around = around[layer_of[cell]];
            const auto usable = [&](const Pair & p)
            { return active(first + p.first) && active(first + p.second); };
            auto pairs = pairs_around(grid, local(cell), cells_around[local(cell)], there);
            sort_pairs(pairs);
            auto found = std::find_if(pairs.begin(), pairs.end(), usable);
            if (found == pairs.end())
            {
                // the cells around those around it, for a center a small
                // overlap puts more than a cell away
                std::vector<int> ring = cells_around[local(cell)];
                for (const int near : cells_around[local(cell)])
                    ring.insert(ring.end(), cells_around[near].begin(), cells_around[near].end());
                std::sort(ring.begin(), ring.end());
                ring.erase(std::unique(ring.begin(), ring.end()), ring.end());
                ring.erase(std::remove(ring.begin(), ring.end(), local(cell)), ring.end());
                pairs = pairs_around(grid, local(cell), ring, there);
                sort_pairs(pairs);
                found = std::find_if(pairs.begin(), pairs.end(), usable);
            }
            if (found == pairs.end()) return false;
            ghost_nodes.nodes.push_back(
                {cell, other, {first + found->first, first + found->second}, found->weights});
            return true;
        };
        const int large = upper_larger ? overlap.upper : overlap.lower;
        const int small = upper_larger ? overlap.lower : overlap.upper;
        const Point & here = layers.grids[layer_of[large]].grid.centers[local(large)];
        const Point & there = layers.grids[layer_of[small]].grid.centers[local(small)];
        if (std::hypot(there.x - here.x, there.y - here.y) <=
            OFFSET_FRACTION * std::sqrt(overlap.area))
            continue;
        if (!try_in(large, small) && !try_in(small, large)) ghost_nodes.left_out++;
    }
    return ghost_nodes;
}

} // namespace mgu
