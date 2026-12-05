// Layers whose grids split a base grid's triangles to different levels.

#include "split_layers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

#include "error.hpp"

namespace triangle_utils
{

namespace
{

// The area of a polygon, by the corners of a grid.
double polygon_area(const Grid & grid, const std::vector<int> & corners)
{
    // relative to the first corner, so a small cell far from the origin
    // keeps its precision
    const Point & origin = grid.vertices[corners[0]];
    double sum = 0.0;
    for (std::size_t i = 1; i + 1 < corners.size(); i++)
    {
        const Point & a = grid.vertices[corners[i]];
        const Point & b = grid.vertices[corners[i + 1]];
        sum += (a.x - origin.x) * (b.y - origin.y) - (b.x - origin.x) * (a.y - origin.y);
    }
    return 0.5 * std::abs(sum);
}

// The vertices of a split grid, each point once.
class Vertices
{
public:
    explicit Vertices(std::vector<Point> & points) : points_(points)
    {
        for (std::size_t i = 0; i < points.size(); i++)
            index_.emplace(std::make_pair(points[i].x, points[i].y), static_cast<int>(i));
    }

    // The vertex at the midpoint of two vertices, added if new.
    int midpoint(int a, int b)
    {
        const Point m{0.5 * (points_[a].x + points_[b].x), 0.5 * (points_[a].y + points_[b].y)};
        const auto [found, added] =
            index_.emplace(std::make_pair(m.x, m.y), static_cast<int>(points_.size()));
        if (added) points_.push_back(m);
        return found->second;
    }

    // The vertex at the midpoint of two vertices, or -1 if there is none.
    int find_midpoint(int a, int b) const
    {
        const auto found = index_.find(std::make_pair(0.5 * (points_[a].x + points_[b].x),
                                                      0.5 * (points_[a].y + points_[b].y)));
        return found == index_.end() ? -1 : found->second;
    }

private:
    std::vector<Point> & points_;
    std::map<std::pair<double, double>, int> index_;
};

// A cell of a split grid, before the midpoints on its sides are added.
struct Part
{
    std::vector<int> corners;
    int base = 0;
    int level = 0;
    std::uint64_t path = 0;
};

// Add the parts of a triangle split level more times.
void split_triangle(Vertices & vertices, std::array<int, 3> t, int base, int level, int depth,
                    std::uint64_t path, std::vector<Part> & parts)
{
    if (depth == level)
    {
        parts.push_back({{t[0], t[1], t[2]}, base, level, path});
        return;
    }
    const int ab = vertices.midpoint(t[0], t[1]);
    const int bc = vertices.midpoint(t[1], t[2]);
    const int ca = vertices.midpoint(t[2], t[0]);
    // each keeps the triangle's orientation; the last is the middle one
    const std::array<std::array<int, 3>, 4> children{
        {{t[0], ab, ca}, {ab, t[1], bc}, {ca, bc, t[2]}, {ab, bc, ca}}};
    for (std::uint64_t child = 0; child < 4; child++)
        split_triangle(vertices, children[child], base, level, depth + 1, (path << 2) | child,
                       parts);
}

// Append the corners of a side from a to b, with the midpoints on it.
void add_side(const Vertices & vertices, int a, int b, std::vector<int> & corners)
{
    const int m = vertices.find_midpoint(a, b);
    if (m < 0 || m == a || m == b)
    {
        corners.push_back(a);
        return;
    }
    add_side(vertices, a, m, corners);
    add_side(vertices, m, b, corners);
}

void check_finite(const std::vector<double> & values, const char * name)
{
    for (std::size_t i = 0; i < values.size(); i++)
        if (!std::isfinite(values[i]))
            throw Error(message("the ", name, " of layer cell ", i, " is not finite"));
}

} // namespace

SplitGrid split_grid(const Grid & base, const std::vector<int> & levels)
{
    check_grid(base);
    const std::size_t cell_count = base.cells.size();
    if (levels.size() != cell_count)
        throw Error(
            message("the grid has ", cell_count, " cells but ", levels.size(), " split levels"));
    double part_count = 0.0;
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        const int level = levels[cell];
        if (level < 0 || level > MAXIMUM_SPLIT_LEVEL)
            throw Error(message("cell ", cell, " has a split level of ", level,
                                ", but it must be 0 to ", MAXIMUM_SPLIT_LEVEL));
        if (level > 0 && base.cells[cell].size() != 3)
            throw Error(message("cell ", cell, " has ", base.cells[cell].size(),
                                " corners, but only a triangle can be split"));
        part_count += std::pow(4.0, level);
    }
    if (part_count > std::numeric_limits<int>::max())
        throw Error(message("splitting the cells would make ", part_count, " cells, too many"));

    SplitGrid split;
    split.grid.vertices = base.vertices;
    Vertices vertices(split.grid.vertices);
    std::vector<Part> parts;
    parts.reserve(static_cast<std::size_t>(part_count));
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        const auto & corners = base.cells[cell];
        if (levels[cell] == 0)
            parts.push_back({corners, static_cast<int>(cell), 0, 0});
        else
            split_triangle(vertices, {corners[0], corners[1], corners[2]}, static_cast<int>(cell),
                           levels[cell], 0, 0, parts);
    }

    Grid & grid = split.grid;
    const int attribute_count = base.attribute_count;
    grid.attribute_count = attribute_count;
    for (const Part & part : parts)
    {
        std::vector<int> corners;
        for (std::size_t i = 0; i < part.corners.size(); i++)
            add_side(vertices, part.corners[i], part.corners[(i + 1) % part.corners.size()],
                     corners);
        grid.cells.push_back(std::move(corners));
        if (part.level == 0)
            grid.centers.push_back(base.centers[part.base]);
        else
        {
            // the centroid of the triangle
            const Point & a = grid.vertices[part.corners[0]];
            const Point & b = grid.vertices[part.corners[1]];
            const Point & c = grid.vertices[part.corners[2]];
            grid.centers.push_back({(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0});
        }
        grid.sources.push_back(base.sources.empty() ? -1 : base.sources[part.base]);
        if (!base.around_vertex.empty())
            grid.around_vertex.push_back(part.level == 0 ? base.around_vertex[part.base] : 0);
        for (int k = 0; k < attribute_count; k++)
            grid.attributes.push_back(
                base.attributes[static_cast<std::size_t>(part.base) * attribute_count + k]);
        split.base_cells.push_back(part.base);
        split.levels.push_back(part.level);
        split.paths.push_back(part.path);
    }
    return split;
}

SplitLayers split_layers(const Grid & base, const std::vector<std::vector<int>> & levels,
                         const std::vector<double> & top, const std::vector<double> & bottoms,
                         const std::vector<int> & idomain)
{
    if (levels.empty()) throw Error("there are no layers");
    SplitLayers layers;
    layers.offsets.push_back(0);
    for (const auto & layer_levels : levels)
    {
        layers.grids.push_back(split_grid(base, layer_levels));
        const std::size_t total =
            static_cast<std::size_t>(layers.offsets.back()) + layers.grids.back().grid.cells.size();
        if (total > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw Error("the layers have more cells than an int holds");
        layers.offsets.push_back(static_cast<int>(total));
    }
    const std::size_t total = layers.offsets.back();
    const std::size_t first_count = layers.grids[0].grid.cells.size();
    if (top.size() != first_count)
        throw Error(
            message("the first layer has ", first_count, " cells but ", top.size(), " top values"));
    if (bottoms.size() != total)
        throw Error(
            message("the layers have ", total, " cells but ", bottoms.size(), " bottom values"));
    if (!idomain.empty() && idomain.size() != total)
        throw Error(
            message("the layers have ", total, " cells but ", idomain.size(), " idomain values"));
    check_finite(top, "top");
    check_finite(bottoms, "bottom");
    layers.idomain = idomain.empty() ? std::vector<int>(total, 1) : idomain;
    for (std::size_t i = 0; i < total; i++)
        if (layers.idomain[i] < 0)
            throw Error(message("layer cell ", i, " has an idomain of ", layers.idomain[i],
                                ", but split layers have no pass-through cells"));
    layers.bottom = bottoms;
    layers.top.assign(total, 0.0);
    std::copy(top.begin(), top.end(), layers.top.begin());
    // the top of a cell below the first layer, the bottoms above it by area,
    // as a difference from the first, so equal bottoms give it exactly
    const auto overlaps = layer_overlaps(layers);
    std::vector<double> first_bottom(total, std::numeric_limits<double>::quiet_NaN());
    std::vector<double> weighted(total, 0.0), covered(total, 0.0);
    for (const Overlap & overlap : overlaps)
    {
        double & reference = first_bottom[overlap.lower];
        if (std::isnan(reference)) reference = layers.bottom[overlap.upper];
        weighted[overlap.lower] += overlap.area * (layers.bottom[overlap.upper] - reference);
        covered[overlap.lower] += overlap.area;
    }
    for (std::size_t i = first_count; i < total; i++)
        layers.top[i] = first_bottom[i] + weighted[i] / covered[i];
    for (std::size_t layer = 0; layer + 1 < layers.offsets.size(); layer++)
        for (int i = layers.offsets[layer]; i < layers.offsets[layer + 1]; i++)
            if (layers.idomain[i] > 0 && !(layers.top[i] > layers.bottom[i]))
                throw Error(message("cell ", i - layers.offsets[layer], " in layer ", layer,
                                    " has a top of ", layers.top[i], " and a bottom of ",
                                    layers.bottom[i], ", so it is not thicker than 0"));
    return layers;
}

std::vector<Overlap> layer_overlaps(const SplitLayers & layers)
{
    std::vector<Overlap> overlaps;
    using Key = std::tuple<int, int, std::uint64_t>;
    for (std::size_t layer = 0; layer + 1 < layers.grids.size(); layer++)
    {
        const SplitGrid & upper = layers.grids[layer];
        const SplitGrid & lower = layers.grids[layer + 1];
        const int upper_first = layers.offsets[layer];
        const int lower_first = layers.offsets[layer + 1];
        const auto index = [](const SplitGrid & split)
        {
            std::map<Key, int> cells;
            for (std::size_t cell = 0; cell < split.base_cells.size(); cell++)
                cells.emplace(Key{split.base_cells[cell], split.levels[cell], split.paths[cell]},
                              static_cast<int>(cell));
            return cells;
        };
        // the cell of a split grid that is a part's ancestor, or the part
        // itself if equal is true, or -1
        const auto ancestor = [](const std::map<Key, int> & cells, const SplitGrid & split,
                                 std::size_t cell, bool equal) -> int
        {
            std::uint64_t path = split.paths[cell];
            int level = split.levels[cell];
            if (!equal)
            {
                if (level == 0) return -1;
                path >>= 2;
                level--;
            }
            for (; level >= 0; level--, path >>= 2)
            {
                const auto found = cells.find(Key{split.base_cells[cell], level, path});
                if (found != cells.end()) return found->second;
            }
            return -1;
        };
        const auto upper_cells = index(upper);
        const auto lower_cells = index(lower);
        const std::size_t start = overlaps.size();
        for (std::size_t cell = 0; cell < upper.base_cells.size(); cell++)
        {
            const int found = ancestor(lower_cells, upper, cell, true);
            if (found >= 0)
                overlaps.push_back({upper_first + static_cast<int>(cell), lower_first + found,
                                    polygon_area(upper.grid, upper.grid.cells[cell])});
        }
        for (std::size_t cell = 0; cell < lower.base_cells.size(); cell++)
        {
            const int found = ancestor(upper_cells, lower, cell, false);
            if (found >= 0)
                overlaps.push_back({upper_first + found, lower_first + static_cast<int>(cell),
                                    polygon_area(lower.grid, lower.grid.cells[cell])});
        }
        std::sort(overlaps.begin() + static_cast<std::ptrdiff_t>(start), overlaps.end(),
                  [](const Overlap & p, const Overlap & q)
                  { return std::tie(p.upper, p.lower) < std::tie(q.upper, q.lower); });
    }
    return overlaps;
}

Disu split_disu(const SplitLayers & layers, const std::vector<Connections> & connections)
{
    const std::size_t layer_count = layers.grids.size();
    if (connections.size() != layer_count)
        throw Error(message("there are ", layer_count, " layers but ", connections.size(),
                            " sets of connections"));
    for (std::size_t layer = 0; layer < layer_count; layer++)
        if (connections[layer].offsets.size() != layers.grids[layer].grid.cells.size() + 1)
            throw Error(message("the connections of layer ", layer, " do not match its grid"));
    const std::size_t total = layers.offsets.back();
    std::vector<int> node_of(total, -1);
    Disu disu;
    for (std::size_t i = 0; i < total; i++)
        if (layers.idomain[i] > 0)
        {
            node_of[i] = static_cast<int>(disu.cells.size());
            disu.cells.push_back(static_cast<int>(i));
        }
    // the cells overlapping each layer cell above and below it
    std::vector<std::vector<std::pair<int, double>>> above(total), below(total);
    for (const Overlap & overlap : layer_overlaps(layers))
    {
        below[overlap.upper].push_back({overlap.lower, overlap.area});
        above[overlap.lower].push_back({overlap.upper, overlap.area});
    }

    disu.offsets.push_back(0);
    std::size_t layer = 0;
    for (std::size_t node = 0; node < disu.cells.size(); node++)
    {
        const int i = disu.cells[node];
        while (i >= layers.offsets[layer + 1]) layer++;
        const int cell = i - layers.offsets[layer];
        const Grid & grid = layers.grids[layer].grid;
        const double half_thickness = 0.5 * (layers.top[i] - layers.bottom[i]);
        disu.top.push_back(layers.top[i]);
        disu.bottom.push_back(layers.bottom[i]);
        disu.area.push_back(polygon_area(grid, grid.cells[cell]));
        auto add = [&](int other, int direction, double distance, double width, double angle)
        {
            disu.nodes.push_back(other);
            disu.directions.push_back(direction);
            disu.distances.push_back(distance);
            disu.widths.push_back(width);
            disu.angles.push_back(angle);
        };
        add(static_cast<int>(node), 0, 0.0, 0.0, 0.0);
        // above, beside, and below, in increasing order of node
        for (const auto & [other, area] : above[i])
            if (node_of[other] >= 0) add(node_of[other], 0, half_thickness, area, 0.0);
        const Connections & c = connections[layer];
        for (int k = c.offsets[cell]; k < c.offsets[cell + 1]; k++)
        {
            const int other = node_of[layers.offsets[layer] + c.cells[k]];
            if (other >= 0) add(other, 1, c.distances[k], c.widths[k], c.angles[k]);
        }
        for (const auto & [other, area] : below[i])
            if (node_of[other] >= 0) add(node_of[other], 0, half_thickness, area, 0.0);
        if (disu.nodes.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw Error("the layers have more connections than an int holds");
        disu.offsets.push_back(static_cast<int>(disu.nodes.size()));
    }
    return disu;
}

} // namespace triangle_utils
