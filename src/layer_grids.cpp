// Layers whose grids split a base grid's triangles to different levels.

#include "layer_grids.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>

#include "error.hpp"

namespace triangle_utils
{

namespace
{

// the fraction of a Voronoi layer cell's area its overlaps may differ by
constexpr double COVER_TOLERANCE = 1e-6;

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
    if (base.attributes.size() != cell_count * static_cast<std::size_t>(base.attribute_count))
        throw Error(message("the grid has ", base.attributes.size(), " attributes, not ",
                            base.attribute_count, " for each of ", cell_count, " cells"));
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
    if (part_count > MAXIMUM_SPLIT_CELLS)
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

namespace
{

// The overlaps of nested split grids, each part inside a larger cell.
std::vector<Overlap> nested_overlaps(const LayerGrids & layers)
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

// the smallest overlap kept, as a fraction of the smaller cell's area; the
// cells along a shared side clip to slivers of rounding
constexpr double OVERLAP_FRACTION = 1e-9;

using Triangle = std::array<Point, 3>;

double cross(const Point & a, const Point & b, const Point & c)
{
    return (b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y);
}

// The triangles of a polygon, counterclockwise, relative to an origin.
std::vector<Triangle> triangulate(const Grid & grid, const std::vector<int> & corners,
                                  const Point & origin)
{
    std::vector<Point> points;
    for (const int corner : corners)
    {
        const Point p{grid.vertices[corner].x - origin.x, grid.vertices[corner].y - origin.y};
        if (points.empty() || p.x != points.back().x || p.y != points.back().y) points.push_back(p);
    }
    while (points.size() > 1 && points.front().x == points.back().x &&
           points.front().y == points.back().y)
        points.pop_back();
    double twice_area = 0.0, scale = 0.0;
    for (std::size_t i = 0; i < points.size(); i++)
    {
        const Point & a = points[i];
        const Point & b = points[(i + 1) % points.size()];
        const Point & o = points[0];
        twice_area += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
        scale = std::max({scale, std::abs(a.x - points[0].x), std::abs(a.y - points[0].y)});
    }
    if (twice_area < 0.0) std::reverse(points.begin(), points.end());
    // a corner whose sides turn by less than this is on a straight side
    const double straight = 1e-12 * scale * scale;
    std::vector<int> left(points.size());
    std::iota(left.begin(), left.end(), 0);
    std::vector<Triangle> triangles;
    while (left.size() > 3)
    {
        bool clipped = false;
        for (std::size_t i = 0; i < left.size() && !clipped; i++)
        {
            const std::size_t n = left.size();
            const Point & a = points[left[(i + n - 1) % n]];
            const Point & b = points[left[i]];
            const Point & c = points[left[(i + 1) % n]];
            const double turn = cross(a, b, c);
            if (std::abs(turn) <= straight)
            {
                left.erase(left.begin() + static_cast<std::ptrdiff_t>(i));
                clipped = true;
                continue;
            }
            if (turn < 0.0) continue;
            bool empty = true;
            for (std::size_t j = 0; j < n && empty; j++)
            {
                if (j == i || j == (i + 1) % n || j == (i + n - 1) % n) continue;
                const Point & p = points[left[j]];
                // a point on a side blocks it too, unless it is a corner
                const bool corner = (p.x == a.x && p.y == a.y) || (p.x == b.x && p.y == b.y) ||
                                    (p.x == c.x && p.y == c.y);
                empty = corner ||
                        !(cross(a, b, p) >= 0.0 && cross(b, c, p) >= 0.0 && cross(c, a, p) >= 0.0);
            }
            if (!empty) continue;
            triangles.push_back({a, b, c});
            left.erase(left.begin() + static_cast<std::ptrdiff_t>(i));
            clipped = true;
        }
        if (!clipped) throw Error("a cell could not be divided into triangles");
    }
    if (left.size() == 3 && cross(points[left[0]], points[left[1]], points[left[2]]) > straight)
        triangles.push_back({points[left[0]], points[left[1]], points[left[2]]});
    return triangles;
}

// The part of a convex counterclockwise polygon inside a counterclockwise
// triangle.
std::vector<Point> clip(std::vector<Point> polygon, const Triangle & b)
{
    std::vector<Point> next;
    for (int side = 0; side < 3 && !polygon.empty(); side++)
    {
        const Point & p = b[side];
        const Point & q = b[(side + 1) % 3];
        next.clear();
        for (std::size_t i = 0; i < polygon.size(); i++)
        {
            const Point & s = polygon[i];
            const Point & e = polygon[(i + 1) % polygon.size()];
            const double ds = cross(p, q, s), de = cross(p, q, e);
            if (ds >= 0.0) next.push_back(s);
            if ((ds >= 0.0) != (de >= 0.0))
            {
                const double t = ds / (ds - de);
                next.push_back({s.x + t * (e.x - s.x), s.y + t * (e.y - s.y)});
            }
        }
        polygon.swap(next);
    }
    return polygon;
}

// The area of a counterclockwise polygon, 0 if it is not.
double area_of(const std::vector<Point> & polygon)
{
    double twice_area = 0.0;
    for (std::size_t i = 0; i < polygon.size(); i++)
    {
        const Point & s = polygon[i];
        const Point & e = polygon[(i + 1) % polygon.size()];
        const Point & o = polygon[0];
        twice_area += (s.x - o.x) * (e.y - o.y) - (e.x - o.x) * (s.y - o.y);
    }
    return 0.5 * std::max(twice_area, 0.0);
}

// The area two counterclockwise triangles share.
double shared_area(const Triangle & a, const Triangle & b)
{
    return area_of(clip({a.begin(), a.end()}, b));
}

// The overlaps of the cells of adjacent layers whose polygons share area.
std::vector<Overlap> clipped_overlaps(const LayerGrids & layers)
{
    std::vector<Overlap> overlaps;
    for (std::size_t layer = 0; layer + 1 < layers.grids.size(); layer++)
    {
        const Grid & upper = layers.grids[layer].grid;
        const Grid & lower = layers.grids[layer + 1].grid;
        // the bounding box of each lower cell, in buckets of about two cells
        struct Box
        {
            double x0, y0, x1, y1;
        };
        const auto box_of = [](const Grid & grid, const std::vector<int> & corners)
        {
            Box box{grid.vertices[corners[0]].x, grid.vertices[corners[0]].y,
                    grid.vertices[corners[0]].x, grid.vertices[corners[0]].y};
            for (const int corner : corners)
            {
                const Point & p = grid.vertices[corner];
                box = {std::min(box.x0, p.x), std::min(box.y0, p.y), std::max(box.x1, p.x),
                       std::max(box.y1, p.y)};
            }
            return box;
        };
        std::vector<Box> boxes;
        Box all = box_of(lower, lower.cells[0]);
        double total_area = 0.0;
        for (std::size_t cell = 0; cell < lower.cells.size(); cell++)
        {
            boxes.push_back(box_of(lower, lower.cells[cell]));
            const Box & b = boxes.back();
            all = {std::min(all.x0, b.x0), std::min(all.y0, b.y0), std::max(all.x1, b.x1),
                   std::max(all.y1, b.y1)};
            total_area += layers.areas[layers.offsets[layer + 1] + cell];
        }
        double size =
            std::max(2.0 * std::sqrt(total_area / static_cast<double>(lower.cells.size())),
                     1e-12 * std::max(all.x1 - all.x0, all.y1 - all.y0));
        // at most about four buckets a cell, where the cells are spread out
        const double most = 4.0 * static_cast<double>(lower.cells.size()) + 16.0;
        const double needed =
            std::ceil((all.x1 - all.x0) / size + 1.0) * std::ceil((all.y1 - all.y0) / size + 1.0);
        if (needed > most) size *= std::sqrt(needed / most);
        const int columns = std::max(1, static_cast<int>(std::ceil((all.x1 - all.x0) / size)));
        const int rows = std::max(1, static_cast<int>(std::ceil((all.y1 - all.y0) / size)));
        const auto column = [&](double x)
        { return static_cast<int>(std::clamp((x - all.x0) / size, 0.0, columns - 1.0)); };
        const auto row = [&](double y)
        { return static_cast<int>(std::clamp((y - all.y0) / size, 0.0, rows - 1.0)); };
        std::vector<std::vector<int>> buckets(static_cast<std::size_t>(columns) * rows);
        for (std::size_t cell = 0; cell < boxes.size(); cell++)
            for (int j = row(boxes[cell].y0); j <= row(boxes[cell].y1); j++)
                for (int i = column(boxes[cell].x0); i <= column(boxes[cell].x1); i++)
                    buckets[static_cast<std::size_t>(j) * columns + i].push_back(
                        static_cast<int>(cell));

        std::vector<int> seen(lower.cells.size(), -1);
        for (std::size_t cell = 0; cell < upper.cells.size(); cell++)
        {
            const Box b = box_of(upper, upper.cells[cell]);
            // relative to the upper cell's first corner, for precision
            const Point origin = upper.vertices[upper.cells[cell][0]];
            const auto upper_triangles = triangulate(upper, upper.cells[cell], origin);
            const int upper_index = layers.offsets[layer] + static_cast<int>(cell);
            std::vector<int> candidates;
            for (int j = row(b.y0); j <= row(b.y1); j++)
                for (int i = column(b.x0); i <= column(b.x1); i++)
                    for (const int other : buckets[static_cast<std::size_t>(j) * columns + i])
                        if (seen[other] != static_cast<int>(cell))
                        {
                            seen[other] = static_cast<int>(cell);
                            const Box & o = boxes[other];
                            if (o.x0 < b.x1 && b.x0 < o.x1 && o.y0 < b.y1 && b.y0 < o.y1)
                                candidates.push_back(other);
                        }
            std::sort(candidates.begin(), candidates.end());
            for (const int other : candidates)
            {
                const int lower_index = layers.offsets[layer + 1] + other;
                double area = 0.0;
                for (const Triangle & t : triangulate(lower, lower.cells[other], origin))
                    for (const Triangle & u : upper_triangles) area += shared_area(u, t);
                const double smaller =
                    std::min(layers.areas[upper_index], layers.areas[lower_index]);
                if (area > OVERLAP_FRACTION * smaller)
                    overlaps.push_back({upper_index, lower_index, area});
            }
        }
    }
    return overlaps;
}

// The vertical connections of active cells: to the cells of the next layer
// they overlap, and through pass-through cells to the active cells below
// that, through the area all of them share.
std::vector<Overlap> vertical_connections(const LayerGrids & layers)
{
    const std::size_t total = layers.offsets.back();
    std::vector<std::vector<std::pair<int, double>>> below(total);
    for (const Overlap & overlap : layers.overlaps)
        below[overlap.upper].push_back({overlap.lower, overlap.area});
    std::vector<int> layer_of(total);
    for (std::size_t layer = 0; layer + 1 < layers.offsets.size(); layer++)
        std::fill(layer_of.begin() + layers.offsets[layer],
                  layer_of.begin() + layers.offsets[layer + 1], static_cast<int>(layer));
    const auto triangles_of = [&](int i, const Point & origin)
    {
        const Grid & grid = layers.grids[layer_of[i]].grid;
        return triangulate(grid, grid.cells[i - layers.offsets[layer_of[i]]], origin);
    };
    std::vector<Overlap> connections;
    for (std::size_t upper = 0; upper < total; upper++)
    {
        if (layers.idomain[upper] <= 0) continue;
        // the area reached through pass-through cells, by lower cell
        std::map<int, double> reached;
        // the cells to go through, with the region of the upper cell over
        // them, as convex pieces relative to the upper cell's first corner
        const Grid & grid = layers.grids[layer_of[upper]].grid;
        const Point origin = grid.vertices[grid.cells[upper - layers.offsets[layer_of[upper]]][0]];
        std::vector<std::pair<int, std::vector<std::vector<Point>>>> stack;
        for (const auto & [lower, area] : below[upper])
        {
            if (layers.idomain[lower] > 0)
                connections.push_back({static_cast<int>(upper), lower, area});
            else if (layers.idomain[lower] < 0)
            {
                std::vector<std::vector<Point>> pieces;
                for (const Triangle & t : triangles_of(static_cast<int>(upper), origin))
                    for (const Triangle & u : triangles_of(lower, origin))
                    {
                        auto piece = clip({t.begin(), t.end()}, u);
                        if (area_of(piece) > 0.0) pieces.push_back(std::move(piece));
                    }
                stack.push_back({lower, std::move(pieces)});
            }
        }
        while (!stack.empty())
        {
            auto [through, pieces] = std::move(stack.back());
            stack.pop_back();
            for (const auto & [next, unused] : below[through])
            {
                (void)unused;
                if (layers.idomain[next] == 0) continue;
                std::vector<std::vector<Point>> shared;
                double area = 0.0;
                for (const Triangle & u : triangles_of(next, origin))
                    for (const auto & piece : pieces)
                    {
                        auto part = clip(piece, u);
                        const double part_area = area_of(part);
                        if (part_area > 0.0)
                        {
                            area += part_area;
                            shared.push_back(std::move(part));
                        }
                    }
                if (!(area > 0.0)) continue;
                if (layers.idomain[next] > 0)
                    reached[next] += area;
                else
                    stack.push_back({next, std::move(shared)});
            }
        }
        // the slivers dropped by the total over all paths, as for direct
        // overlaps
        for (const auto & [lower, area] : reached)
            if (area > OVERLAP_FRACTION * std::min(layers.areas[upper], layers.areas[lower]))
                connections.push_back({static_cast<int>(upper), lower, area});
    }
    std::sort(connections.begin(), connections.end(), [](const Overlap & p, const Overlap & q)
              { return std::tie(p.upper, p.lower) < std::tie(q.upper, q.lower); });
    return connections;
}

// Check the values of layers whose grids, offsets, and areas are set, and
// set their values, overlaps, vertical connections, and the tops below the
// first layer; an active cell thinner than minimum_thickness, if it is
// positive, becomes a pass-through cell, its bottom moved up to its top if
// it is above it.
void finish_layers(LayerGrids & layers, const std::vector<double> & top,
                   const std::vector<double> & bottoms, const std::vector<int> & idomain,
                   double minimum_thickness, bool nested)
{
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
    if (!(minimum_thickness >= 0.0 && std::isfinite(minimum_thickness)))
        throw Error(message("the minimum thickness ", minimum_thickness,
                            " is not a finite number of at least 0"));
    layers.idomain = idomain.empty() ? std::vector<int>(total, 1) : idomain;
    layers.bottom = bottoms;
    layers.top.assign(total, 0.0);
    std::copy(top.begin(), top.end(), layers.top.begin());
    layers.overlaps = nested ? nested_overlaps(layers) : clipped_overlaps(layers);
    // the overlaps above each layer cell
    std::vector<std::vector<const Overlap *>> above(total);
    for (const Overlap & overlap : layers.overlaps) above[overlap.lower].push_back(&overlap);
    const int layer_count = static_cast<int>(layers.grids.size());
    if (!nested)
    {
        // each cell is wholly over the layer below and under the layer above
        std::vector<double> covered(total, 0.0), over(total, 0.0);
        for (const Overlap & overlap : layers.overlaps)
        {
            covered[overlap.lower] += overlap.area;
            over[overlap.upper] += overlap.area;
        }
        for (int layer = 0; layer < layer_count; layer++)
            for (int i = layers.offsets[layer]; i < layers.offsets[layer + 1]; i++)
            {
                const double area = layers.areas[i];
                const auto partly = [&](double part, const char * where)
                {
                    if (std::abs(part - area) > COVER_TOLERANCE * area)
                        throw Error(message("cell ", i - layers.offsets[layer], " in layer ", layer,
                                            " has ", 100.0 * part / area, " percent of its area ",
                                            where, "; Voronoi layers must cover the same area"));
                };
                // a cell under none is reported below
                if (layer > 0 && covered[i] > 0.0) partly(covered[i], "under the layer above");
                if (layer + 1 < layer_count) partly(over[i], "over the layer below");
            }
    }
    for (int layer = 0; layer < layer_count; layer++)
        for (int i = layers.offsets[layer]; i < layers.offsets[layer + 1]; i++)
        {
            const int cell = i - layers.offsets[layer];
            if (layer > 0)
            {
                // the bottoms above it by area, as a difference from the
                // first, so equal bottoms give it exactly
                double reference = 0.0, weighted = 0.0, covered = 0.0;
                for (std::size_t k = 0; k < above[i].size(); k++)
                {
                    const Overlap & overlap = *above[i][k];
                    if (k == 0) reference = layers.bottom[overlap.upper];
                    weighted += overlap.area * (layers.bottom[overlap.upper] - reference);
                    covered += overlap.area;
                }
                if (!(covered > 0.0))
                    throw Error(message("cell ", cell, " in layer ", layer,
                                        " is under no cell of the layer above"));
                layers.top[i] = reference + weighted / covered;
            }
            const double thickness = layers.top[i] - layers.bottom[i];
            if (layers.idomain[i] <= 0)
            {
                // its bottom is the top of the cell below
                if (thickness < 0.0 && layer + 1 < layer_count)
                    throw Error(message("cell ", cell, " in layer ", layer,
                                        " is not active but has a bottom of ", layers.bottom[i],
                                        " above its top of ", layers.top[i],
                                        ", so the cells below it would overlap the cells above"));
                continue;
            }
            if (minimum_thickness > 0.0 && thickness < minimum_thickness)
            {
                layers.idomain[i] = -1;
                if (thickness < 0.0) layers.bottom[i] = layers.top[i];
            }
            else if (!(thickness > 0.0))
                throw Error(message("cell ", cell, " in layer ", layer, " has a top of ",
                                    layers.top[i], " and a bottom of ", layers.bottom[i],
                                    ", so it is not thicker than 0"));
        }
    layers.vertical = vertical_connections(layers);
}

// Set the offsets and areas of layers whose grids are set.
void count_cells(LayerGrids & layers)
{
    layers.offsets.assign(1, 0);
    for (const SplitGrid & split : layers.grids)
    {
        const std::size_t total =
            static_cast<std::size_t>(layers.offsets.back()) + split.grid.cells.size();
        if (total > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw Error("the layers have more cells than an int holds");
        layers.offsets.push_back(static_cast<int>(total));
        for (const auto & corners : split.grid.cells)
            layers.areas.push_back(polygon_area(split.grid, corners));
    }
}

} // namespace

LayerGrids split_layers(const Grid & base, const std::vector<std::vector<int>> & levels,
                        const std::vector<double> & top, const std::vector<double> & bottoms,
                        const std::vector<int> & idomain, double minimum_thickness)
{
    if (levels.empty()) throw Error("there are no layers");
    check_grid(base);
    for (std::size_t cell = 0; cell < base.cells.size(); cell++)
    {
        const auto & corners = base.cells[cell];
        if (corners.size() != 3 || (!base.around_vertex.empty() && base.around_vertex[cell] != 0))
            throw Error(message("cell ", cell,
                                " is not a triangle, but layers split from a "
                                "grid are triangles over triangles"));
        // the parts are centered on their centroids, so the cells are too
        const Point & a = base.vertices[corners[0]];
        const Point & b = base.vertices[corners[1]];
        const Point & c = base.vertices[corners[2]];
        const double x = (a.x + b.x + c.x) / 3.0, y = (a.y + b.y + c.y) / 3.0;
        // within the side's length or the round-off of the coordinates
        const double near = std::max(1e-9 * std::hypot(b.x - a.x, b.y - a.y),
                                     1e-14 * std::max({std::abs(x), std::abs(y)}));
        if (std::hypot(base.centers[cell].x - x, base.centers[cell].y - y) > near)
            throw Error(message("cell ", cell,
                                " is not centered on its centroid, but split triangles are"));
    }
    LayerGrids layers;
    for (const auto & layer_levels : levels) layers.grids.push_back(split_grid(base, layer_levels));
    count_cells(layers);
    finish_layers(layers, top, bottoms, idomain, minimum_thickness, true);
    return layers;
}

LayerGrids voronoi_layers(const std::vector<Grid> & grids, const std::vector<double> & top,
                          const std::vector<double> & bottoms, const std::vector<int> & idomain,
                          double minimum_thickness)
{
    if (grids.empty()) throw Error("there are no layers");
    LayerGrids layers;
    for (std::size_t layer = 0; layer < grids.size(); layer++)
    {
        const Grid & grid = grids[layer];
        check_grid(grid);
        if (grid.cells.empty()) throw Error(message("the grid of layer ", layer, " has no cells"));
        const bool voronoi = grid.around_vertex.size() == grid.cells.size() &&
                             std::all_of(grid.around_vertex.begin(), grid.around_vertex.end(),
                                         [](int around) { return around == 1; });
        if (!voronoi)
            throw Error(message("the grid of layer ", layer,
                                " is not a Voronoi grid, but Voronoi layers are Voronoi grids "
                                "over Voronoi grids"));
        SplitGrid split;
        split.grid = grid;
        layers.grids.push_back(std::move(split));
    }
    count_cells(layers);
    finish_layers(layers, top, bottoms, idomain, minimum_thickness, false);
    return layers;
}

std::vector<Overlap> layer_overlaps(const LayerGrids & layers)
{
    return layers.overlaps;
}

Disu layer_grids_disu(const LayerGrids & layers, const std::vector<Connections> & connections)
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
    for (const Overlap & overlap : layers.vertical)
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
