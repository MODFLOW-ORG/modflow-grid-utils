// Grids of a structured model's rectangles, and grids merged from pieces.

#include "structured.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "error.hpp"

namespace triangle_utils
{

namespace
{

// the distance within which points are one, as a fraction of the largest
// coordinate, so rounding between grids does not split a vertex
constexpr double ROUNDING_FRACTION = 1e-12;
// the side of the buckets vertices are merged in, in merge distances
constexpr double MERGE_BUCKETS = 4.0;
// 2^64 over the golden ratio, which spreads one index's bits over the hash
constexpr std::uint64_t GOLDEN_RATIO_BITS = 0x9e3779b97f4a7c15ULL;

// The centroid of a polygon of a grid's vertices.
Point centroid(const std::vector<Point> & vertices, const std::vector<int> & corners)
{
    const Point & origin = vertices[corners[0]];
    double twice_area = 0.0, x = 0.0, y = 0.0;
    for (std::size_t i = 0; i < corners.size(); i++)
    {
        const Point & p = vertices[corners[i]];
        const Point & q = vertices[corners[(i + 1) % corners.size()]];
        const double px = p.x - origin.x, py = p.y - origin.y;
        const double qx = q.x - origin.x, qy = q.y - origin.y;
        const double cross = px * qy - qx * py;
        twice_area += cross;
        x += (px + qx) * cross;
        y += (py + qy) * cross;
    }
    return {origin.x + x / (3.0 * twice_area), origin.y + y / (3.0 * twice_area)};
}

void check_widths(const std::vector<double> & widths, const char * name)
{
    if (widths.empty()) throw Error(message("there are no ", name, " widths"));
    for (std::size_t i = 0; i < widths.size(); i++)
        if (!(widths[i] > 0.0 && std::isfinite(widths[i])))
            throw Error(message("the ", name, " width ", i, " is ", widths[i],
                                ", but it must be finite and over 0"));
}

// Points in square buckets, to find those merge_distance a point or a segment.
class Buckets
{
public:
    explicit Buckets(double size) : size_(size) {}

    void add(const Point & p, int index) { buckets_[{cell(p.x), cell(p.y)}].push_back(index); }

    // The indices in the buckets a box touches.
    template <typename F> void in_box(double x0, double y0, double x1, double y1, F && visit) const
    {
        const std::int64_t i0 = cell(x0), i1 = cell(x1), j0 = cell(y0), j1 = cell(y1);
        // a box of more buckets than are filled, as a long side among small
        // cells has, looks through the filled ones instead
        if (static_cast<double>(i1 - i0 + 1) * static_cast<double>(j1 - j0 + 1) >
            static_cast<double>(buckets_.size()))
        {
            for (const auto & [key, indices] : buckets_)
                if (key.first >= i0 && key.first <= i1 && key.second >= j0 && key.second <= j1)
                    for (const int index : indices) visit(index);
            return;
        }
        for (std::int64_t i = i0; i <= i1; i++)
            for (std::int64_t j = j0; j <= j1; j++)
            {
                const auto found = buckets_.find({i, j});
                if (found == buckets_.end()) continue;
                for (const int index : found->second) visit(index);
            }
    }

private:
    using Key = std::pair<std::int64_t, std::int64_t>;
    struct Hash
    {
        std::size_t operator()(const Key & key) const
        {
            // the two indices mixed; the map compares keys, so a clash only
            // shares a slot
            return std::hash<std::int64_t>()(key.first) ^
                   (std::hash<std::int64_t>()(key.second) * GOLDEN_RATIO_BITS);
        }
    };
    std::int64_t cell(double v) const { return static_cast<std::int64_t>(std::floor(v / size_)); }

    double size_;
    std::unordered_map<Key, std::vector<int>, Hash> buckets_;
};

} // namespace

Grid structured_grid(const std::vector<double> & delr, const std::vector<double> & delc,
                     double x_origin, double y_origin, RectangleParts parts)
{
    check_widths(delr, "column");
    check_widths(delc, "row");
    if (!std::isfinite(x_origin) || !std::isfinite(y_origin))
        throw Error("the origin is not finite");
    const std::size_t columns = delr.size(), rows = delc.size();
    const std::size_t pieces =
        parts == RectangleParts::WHOLE ? 1 : (parts == RectangleParts::TWO ? 2 : 4);
    const double count = static_cast<double>(rows) * static_cast<double>(columns);
    const double vertices = static_cast<double>(rows + 1) * static_cast<double>(columns + 1) +
                            (parts == RectangleParts::FOUR ? count : 0.0);
    if (std::max(count * pieces, vertices) > static_cast<double>(std::numeric_limits<int>::max()))
        throw Error(message(rows, " rows of ", columns, " columns are too many cells"));
    std::vector<double> xs{x_origin}, ys;
    for (const double width : delr) xs.push_back(xs.back() + width);
    double top = y_origin;
    for (const double width : delc) top += width;
    ys.push_back(top);
    for (const double width : delc) ys.push_back(ys.back() - width);
    // the last row's bottom is the origin exactly
    ys.back() = y_origin;

    Grid grid;
    for (std::size_t r = 0; r <= rows; r++)
        for (std::size_t c = 0; c <= columns; c++) grid.vertices.push_back({xs[c], ys[r]});
    const auto vertex = [&](std::size_t r, std::size_t c)
    { return static_cast<int>(r * (columns + 1) + c); };
    for (std::size_t r = 0; r < rows; r++)
        for (std::size_t c = 0; c < columns; c++)
        {
            // clockwise from the upper left
            const int ul = vertex(r, c), ur = vertex(r, c + 1);
            const int lr = vertex(r + 1, c + 1), ll = vertex(r + 1, c);
            const int rectangle = static_cast<int>(r * columns + c);
            std::vector<std::vector<int>> cells;
            if (parts == RectangleParts::WHOLE)
                cells = {{ul, ur, lr, ll}};
            else if (parts == RectangleParts::TWO)
                cells = {{ul, ur, lr}, {ul, lr, ll}};
            else
            {
                const int center = static_cast<int>(grid.vertices.size());
                grid.vertices.push_back({0.5 * (xs[c] + xs[c + 1]), 0.5 * (ys[r] + ys[r + 1])});
                cells = {{ul, ur, center}, {ur, lr, center}, {lr, ll, center}, {ll, ul, center}};
            }
            for (auto & corners : cells)
            {
                grid.centers.push_back(centroid(grid.vertices, corners));
                grid.cells.push_back(std::move(corners));
                grid.sources.push_back(rectangle);
            }
        }
    return grid;
}

Grid merge_grids(const std::vector<Grid> & grids, double tolerance)
{
    if (!(tolerance >= 0.0 && std::isfinite(tolerance)))
        throw Error(
            message("the tolerance is ", tolerance, ", but it must be finite and at least 0"));
    if (grids.empty()) throw Error("there are no grids to merge");
    double extent = 0.0;
    std::size_t cell_count = 0;
    for (const Grid & grid : grids)
    {
        check_grid(grid);
        if (grid.attributes.size() !=
            grid.cells.size() * static_cast<std::size_t>(std::max(grid.attribute_count, 0)))
            throw Error(message("a grid has ", grid.attributes.size(), " attributes, not ",
                                grid.attribute_count, " for each of ", grid.cells.size(),
                                " cells"));
        cell_count += grid.cells.size();
        for (const Point & p : grid.vertices)
            extent = std::max({extent, std::abs(p.x), std::abs(p.y)});
    }
    if (cell_count > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw Error("the grids have more cells than an int holds");
    // points this close are one, so rounding between grids does not split
    // a vertex in two
    const double merge_distance = std::max(tolerance, ROUNDING_FRACTION * extent);

    // each grid's vertices as merged vertices
    Grid merged;
    Buckets points(merge_distance > 0.0 ? MERGE_BUCKETS * merge_distance : 1.0);
    // only the vertices some cell has, so one a grid left without its cell,
    // as inside a hole for another grid, does not become a corner
    std::vector<std::vector<int>> index(grids.size());
    for (std::size_t g = 0; g < grids.size(); g++)
    {
        std::vector<bool> used(grids[g].vertices.size(), false);
        for (const auto & corners : grids[g].cells)
            for (const int vertex : corners) used[vertex] = true;
        index[g].assign(grids[g].vertices.size(), -1);
        for (std::size_t vertex = 0; vertex < grids[g].vertices.size(); vertex++)
        {
            if (!used[vertex]) continue;
            const Point & p = grids[g].vertices[vertex];
            int found = -1;
            double nearest = merge_distance;
            points.in_box(p.x - merge_distance, p.y - merge_distance, p.x + merge_distance,
                          p.y + merge_distance,
                          [&](int other)
                          {
                              const Point & q = merged.vertices[other];
                              const double d = std::hypot(q.x - p.x, q.y - p.y);
                              if (d <= nearest && (found < 0 || d < nearest))
                              {
                                  found = other;
                                  nearest = d;
                              }
                          });
            if (found < 0)
            {
                found = static_cast<int>(merged.vertices.size());
                merged.vertices.push_back(p);
                points.add(p, found);
            }
            index[g][vertex] = found;
        }
    }

    // the vertices in buckets about as large as a cell's side
    double side_sum = 0.0;
    std::size_t side_count = 0;
    for (const Grid & grid : grids)
        for (const auto & corners : grid.cells)
            for (std::size_t i = 0; i < corners.size(); i++)
            {
                const Point & a = grid.vertices[corners[i]];
                const Point & b = grid.vertices[corners[(i + 1) % corners.size()]];
                side_sum += std::hypot(b.x - a.x, b.y - a.y);
                side_count++;
            }
    const double bucket = side_count > 0 && side_sum > 0.0 ? side_sum / side_count : 1.0;
    Buckets all(bucket);
    for (std::size_t v = 0; v < merged.vertices.size(); v++)
        all.add(merged.vertices[v], static_cast<int>(v));

    const bool attributes =
        std::all_of(grids.begin(), grids.end(), [&](const Grid & grid)
                    { return grid.attribute_count == grids[0].attribute_count; });
    merged.attribute_count = attributes ? grids[0].attribute_count : 0;
    int source = 0;
    for (std::size_t g = 0; g < grids.size(); g++)
    {
        const Grid & grid = grids[g];
        for (std::size_t cell = 0; cell < grid.cells.size(); cell++, source++)
        {
            std::vector<int> corners;
            for (const int vertex : grid.cells[cell])
            {
                const int v = index[g][vertex];
                if (corners.empty() || corners.back() != v) corners.push_back(v);
            }
            while (corners.size() > 1 && corners.front() == corners.back()) corners.pop_back();
            if (corners.size() < 3)
                throw Error(message("cell ", cell, " of grid ", g,
                                    " has fewer than 3 corners after merging vertices"));
            // each side with the vertices on it, in order along it
            std::vector<int> sides;
            for (std::size_t i = 0; i < corners.size(); i++)
            {
                const int a = corners[i], b = corners[(i + 1) % corners.size()];
                const Point & p = merged.vertices[a];
                const Point & q = merged.vertices[b];
                const double dx = q.x - p.x, dy = q.y - p.y;
                const double length = std::hypot(dx, dy);
                std::vector<std::pair<double, int>> on;
                all.in_box(
                    std::min(p.x, q.x) - merge_distance, std::min(p.y, q.y) - merge_distance,
                    std::max(p.x, q.x) + merge_distance, std::max(p.y, q.y) + merge_distance,
                    [&](int other)
                    {
                        // a cell's own corner is never on its side
                        if (length == 0.0 ||
                            std::find(corners.begin(), corners.end(), other) != corners.end())
                            return;
                        const Point & r = merged.vertices[other];
                        const double t = ((r.x - p.x) * dx + (r.y - p.y) * dy) / (length * length);
                        const double off = std::abs((r.x - p.x) * dy - (r.y - p.y) * dx) / length;
                        if (t > 0.0 && t < 1.0 && off <= merge_distance) on.push_back({t, other});
                    });
                std::sort(on.begin(), on.end());
                sides.push_back(a);
                for (const auto & [t, other] : on) sides.push_back(other);
            }
            merged.cells.push_back(std::move(sides));
            merged.centers.push_back(grid.centers[cell]);
            merged.sources.push_back(source);
            merged.around_vertex.push_back(grid.around_vertex.empty() ? 0
                                                                      : grid.around_vertex[cell]);
            if (merged.attribute_count > 0)
                for (int k = 0; k < merged.attribute_count; k++)
                    merged.attributes.push_back(
                        grid.attributes[cell * static_cast<std::size_t>(grid.attribute_count) + k]);
        }
    }
    check_grid(merged);
    return merged;
}

} // namespace triangle_utils
