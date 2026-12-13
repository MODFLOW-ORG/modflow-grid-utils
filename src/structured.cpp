// Grids of a structured model's rectangles, and grids merged from pieces.

#include "structured.hpp"

#include <algorithm>
#include <string>
#include <queue>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "error.hpp"

namespace mgu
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
// the distance within which a cut cell's point is on its rectangle's side,
// as a fraction of the rectangle's diagonal
constexpr double CUT_POINT_FRACTION = 1e-9;
// the smallest part of a rectangle kept as a cut cell, and the part within
// which a cut rectangle is whole, as fractions of its area
constexpr double SMALLEST_PART = 1e-9;
constexpr double WHOLE_PART = 1.0 - 1e-12;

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

// Twice the signed area of a polygon, positive counterclockwise.
double twice_area(const std::vector<Point> & polygon)
{
    const Point & origin = polygon[0];
    double sum = 0.0;
    for (std::size_t i = 1; i + 1 < polygon.size(); i++)
        sum += (polygon[i].x - origin.x) * (polygon[i + 1].y - origin.y) -
               (polygon[i + 1].x - origin.x) * (polygon[i].y - origin.y);
    return sum;
}

// The part of a polygon on one side of the line where x (axis 0) or y
// (axis 1) is value: above it if keep_above, else below.
std::vector<Point> clip_side(const std::vector<Point> & polygon, int axis, double value,
                             bool keep_above)
{
    const auto coordinate = [&](const Point & p) { return axis == 0 ? p.x : p.y; };
    const auto inside = [&](const Point & p)
    { return keep_above ? coordinate(p) >= value : coordinate(p) <= value; };
    const auto crossing = [&](Point a, Point b)
    {
        // from the same end of a side, so the cells on both sides of a line
        // get the same point
        if (b.x < a.x || (b.x == a.x && b.y < a.y)) std::swap(a, b);
        const double t = (value - coordinate(a)) / (coordinate(b) - coordinate(a));
        return axis == 0 ? Point{value, a.y + t * (b.y - a.y)}
                         : Point{a.x + t * (b.x - a.x), value};
    };
    std::vector<Point> result;
    for (std::size_t i = 0; i < polygon.size(); i++)
    {
        const Point & a = polygon[i];
        const Point & b = polygon[(i + 1) % polygon.size()];
        if (inside(a))
        {
            result.push_back(a);
            if (!inside(b)) result.push_back(crossing(a, b));
        }
        else if (inside(b))
            result.push_back(crossing(a, b));
    }
    return result;
}

// The polygon without the spikes clipping leaves along a rectangle's sides,
// where a side runs out and straight back.
std::vector<Point> without_spikes(std::vector<Point> polygon)
{
    bool removed = true;
    while (removed && polygon.size() >= 3)
    {
        removed = false;
        for (std::size_t i = 0; i < polygon.size() && polygon.size() >= 3; i++)
        {
            const std::size_t n = polygon.size();
            const Point & a = polygon[(i + n - 1) % n];
            const Point & b = polygon[i];
            const Point & c = polygon[(i + 1) % n];
            const double cross = (b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x);
            const double dot = (b.x - a.x) * (c.x - b.x) + (b.y - a.y) * (c.y - b.y);
            if (cross == 0.0 && dot <= 0.0)
            {
                polygon.erase(polygon.begin() + static_cast<std::ptrdiff_t>(i));
                removed = true;
                i = i == 0 ? 0 : i - 1;
            }
        }
    }
    return polygon;
}

// Whether segments ab and cd touch or cross.
bool segments_meet(const Point & a, const Point & b, const Point & c, const Point & d)
{
    const auto orient = [](const Point & p, const Point & q, const Point & r)
    {
        const double v = (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
        return (v > 0.0) - (v < 0.0);
    };
    const auto within = [](const Point & p, const Point & q, const Point & r)
    {
        return std::min(p.x, q.x) <= r.x && r.x <= std::max(p.x, q.x) &&
               std::min(p.y, q.y) <= r.y && r.y <= std::max(p.y, q.y);
    };
    const int o1 = orient(a, b, c), o2 = orient(a, b, d);
    const int o3 = orient(c, d, a), o4 = orient(c, d, b);
    if (o1 != o2 && o3 != o4 && o1 != 0 && o2 != 0 && o3 != 0 && o4 != 0) return true;
    return (o1 == 0 && within(a, b, c)) || (o2 == 0 && within(a, b, d)) ||
           (o3 == 0 && within(c, d, a)) || (o4 == 0 && within(c, d, b));
}

// Whether a polygon's sides meet only where one ends and the next begins,
// and no side turns back along the one before it.
bool is_simple(const std::vector<Point> & polygon)
{
    const std::size_t n = polygon.size();
    for (std::size_t i = 0; i < n; i++)
    {
        const Point & a = polygon[i];
        const Point & b = polygon[(i + 1) % n];
        const Point & c = polygon[(i + 2) % n];
        const double cross = (b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x);
        const double dot = (b.x - a.x) * (c.x - b.x) + (b.y - a.y) * (c.y - b.y);
        if (cross == 0.0 && dot < 0.0) return false;
        for (std::size_t j = i + 2; j < n; j++)
        {
            if (i == 0 && j == n - 1) continue;
            if (segments_meet(a, b, polygon[j], polygon[(j + 1) % n])) return false;
        }
    }
    return true;
}

// The area outside a polygon, within a box around it and the rectangle from
// ul to lr, as one polygon joined to the box by a cut that misses the
// rectangle; empty if every cut meets it.
std::vector<Point> outside_of(const std::vector<Point> & polygon, const Point & ul,
                              const Point & lr)
{
    double west = ul.x, east = lr.x, south = lr.y, north = ul.y;
    for (const Point & p : polygon)
    {
        west = std::min(west, p.x);
        east = std::max(east, p.x);
        south = std::min(south, p.y);
        north = std::max(north, p.y);
    }
    const double margin = std::max(east - west, north - south);
    west -= margin;
    east += margin;
    south -= margin;
    north += margin;
    // the box clockwise from its upper left, and each side's cut: from the
    // polygon's point farthest toward it straight out to it
    const std::array<Point, 4> box{Point{west, north}, Point{east, north}, Point{east, south},
                                   Point{west, south}};
    const auto farthest = [&](auto key)
    {
        return static_cast<std::size_t>(std::max_element(polygon.begin(), polygon.end(),
                                                         [&](const Point & a, const Point & b)
                                                         { return key(a) < key(b); }) -
                                        polygon.begin());
    };
    const std::array<std::size_t, 4> from{farthest([](const Point & p) { return p.y; }),
                                          farthest([](const Point & p) { return p.x; }),
                                          farthest([](const Point & p) { return -p.y; }),
                                          farthest([](const Point & p) { return -p.x; })};
    for (std::size_t side = 0; side < 4; side++)
    {
        const Point & v = polygon[from[side]];
        const Point out = side == 0   ? Point{v.x, north}
                          : side == 1 ? Point{east, v.y}
                          : side == 2 ? Point{v.x, south}
                                      : Point{west, v.y};
        const bool vertical = side % 2 == 0;
        const bool meets =
            vertical ? (v.x >= ul.x && v.x <= lr.x && (side == 0 ? v.y <= ul.y : v.y >= lr.y))
                     : (v.y >= lr.y && v.y <= ul.y && (side == 1 ? v.x <= lr.x : v.x >= ul.x));
        if (meets) continue;
        // the box clockwise from the cut, and the polygon the other way
        std::vector<Point> result{out};
        for (std::size_t k = 1; k <= 4; k++) result.push_back(box[(side + k) % 4]);
        result.push_back(out);
        std::vector<Point> around;
        for (std::size_t k = 0; k <= polygon.size(); k++)
            around.push_back(polygon[(from[side] + k) % polygon.size()]);
        if (twice_area(polygon) < 0.0) std::reverse(around.begin(), around.end());
        result.insert(result.end(), around.begin(), around.end());
        return result;
    }
    return {};
}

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

namespace
{

// Whether a point is inside a polygon, by the crossings of a ray east of it.
bool is_inside(const Point & p, const std::vector<Point> & polygon)
{
    bool inside = false;
    for (std::size_t k = 0, j = polygon.size() - 1; k < polygon.size(); j = k++)
        if ((polygon[k].y > p.y) != (polygon[j].y > p.y) &&
            p.x < polygon[j].x + (p.y - polygon[j].y) * (polygon[k].x - polygon[j].x) /
                                     (polygon[k].y - polygon[j].y))
            inside = !inside;
    return inside;
}

// A rectangle's part in a model: out of it, whole, or cut to it, clockwise.
struct CellPart
{
    enum Kind
    {
        OUT,
        WHOLE,
        CUT
    } kind = OUT;
    std::vector<Point> points;
};

// The part in the model of the rectangle from ul to lr, given the polygon or
// hole that reaches into it (rings.size() for none) and whether the others
// put its center in a polygon and in a hole; where names it in errors.
CellPart cut_rectangle(const std::vector<DomainPolygon> & rings, std::size_t ring, bool in_domain,
                       bool in_hole, const Point & ul, const Point & lr, bool clip,
                       double minimum_fraction, const std::string & where)
{
    // in the model: inside a polygon and in no hole
    if (ring == rings.size()) return {in_domain && !in_hole ? CellPart::WHOLE : CellPart::OUT, {}};
    if (in_hole || (rings[ring].hole && !in_domain)) return {};
    if (!rings[ring].hole && in_domain) return {CellPart::WHOLE, {}};
    if (!clip)
    {
        // by its center, inside the polygon or outside the hole
        const Point center{0.5 * (ul.x + lr.x), 0.5 * (ul.y + lr.y)};
        return {is_inside(center, rings[ring].points) != rings[ring].hole ? CellPart::WHOLE
                                                                          : CellPart::OUT,
                {}};
    }
    // the part inside the polygon, or outside the hole
    std::vector<Point> part =
        !rings[ring].hole ? rings[ring].points : outside_of(rings[ring].points, ul, lr);
    if (part.empty())
        throw Error(message("a hole lies inside the cell ", where,
                            ", which would have a hole; use smaller cells there"));
    part = clip_side(part, 0, ul.x, true);
    part = clip_side(part, 0, lr.x, false);
    part = clip_side(part, 1, lr.y, true);
    part = clip_side(part, 1, ul.y, false);
    // points this close to a side are on it, so a point by a corner is the
    // corner, as in the cells beside it
    const double close = CUT_POINT_FRACTION * std::hypot(lr.x - ul.x, ul.y - lr.y);
    for (Point & p : part)
    {
        for (const double x : {ul.x, lr.x})
            if (std::abs(p.x - x) <= close) p.x = x;
        for (const double y : {ul.y, lr.y})
            if (std::abs(p.y - y) <= close) p.y = y;
    }
    // without repeated points, as where a side meets a corner, and without
    // spikes, which can leave points repeated
    const auto distinct = [](const std::vector<Point> & in)
    {
        std::vector<Point> out;
        for (const Point & p : in)
            if (out.empty() || p.x != out.back().x || p.y != out.back().y) out.push_back(p);
        while (out.size() > 1 && out.front().x == out.back().x && out.front().y == out.back().y)
            out.pop_back();
        return out;
    };
    CellPart result{CellPart::CUT, distinct(without_spikes(distinct(part)))};
    if (result.points.size() < 3) return {};
    const double area = 0.5 * twice_area(result.points);
    const double fraction = std::abs(area) / ((lr.x - ul.x) * (ul.y - lr.y));
    if (fraction <= minimum_fraction || fraction < SMALLEST_PART) return {};
    if (fraction > WHOLE_PART) return {CellPart::WHOLE, {}};
    if (!is_simple(result.points))
        throw Error(message("the domain crosses the cell ", where,
                            " more than once; use smaller cells there"));
    // clockwise, as DISV lists corners
    if (area > 0.0) std::reverse(result.points.begin(), result.points.end());
    return result;
}

} // namespace

Grid domain_grid(const std::vector<double> & delr, const std::vector<double> & delc,
                 double x_origin, double y_origin, const std::vector<DomainPolygon> & rings,
                 bool clip, double minimum_fraction)
{
    if (std::none_of(rings.begin(), rings.end(),
                     [](const DomainPolygon & ring) { return !ring.hole; }))
        throw Error("the domain has no polygon");
    for (std::size_t i = 0; i < rings.size(); i++)
    {
        if (rings[i].points.size() < 3)
            throw Error(message("polygon ", i, " of the domain has ", rings[i].points.size(),
                                " points, but at least 3 are needed"));
        for (const Point & p : rings[i].points)
            if (!std::isfinite(p.x) || !std::isfinite(p.y))
                throw Error("a point of the domain is not finite");
    }
    if (clip && !(minimum_fraction >= 0.0 && minimum_fraction < 1.0))
        throw Error(message("the minimum fraction is ", minimum_fraction,
                            ", but it must be at least 0 and below 1"));
    Grid rectangles = structured_grid(delr, delc, x_origin, y_origin, RectangleParts::WHOLE);
    const std::size_t columns = delr.size(), rows = delc.size();
    // the column lines west to east, and the row lines north to south
    std::vector<double> xs, ys;
    for (std::size_t c = 0; c <= columns; c++) xs.push_back(rectangles.vertices[c].x);
    for (std::size_t r = 0; r <= rows; r++) ys.push_back(rectangles.vertices[r * (columns + 1)].y);
    // each side of the polygons: its ring and its end points
    struct Side
    {
        std::size_t ring;
        Point a, b;
    };
    std::vector<Side> sides;
    for (std::size_t i = 0; i < rings.size(); i++)
    {
        const auto & points = rings[i].points;
        for (std::size_t k = 0; k < points.size(); k++)
            sides.push_back({i, points[(k + points.size() - 1) % points.size()], points[k]});
    }
    // the sides that reach into each row
    std::vector<std::vector<std::size_t>> row_sides(rows);
    for (std::size_t k = 0; k < sides.size(); k++)
    {
        const double low = std::min(sides[k].a.y, sides[k].b.y);
        const double high = std::max(sides[k].a.y, sides[k].b.y);
        // the first row whose bottom is at or below high, and the first
        // whose top is below low
        const auto first =
            std::partition_point(ys.begin() + 1, ys.end(), [&](double y) { return y > high; }) -
            (ys.begin() + 1);
        const auto end =
            std::partition_point(ys.begin(), ys.end() - 1, [&](double y) { return y >= low; }) -
            ys.begin();
        for (auto r = first; r < end; r++) row_sides[r].push_back(k);
    }

    Grid kept;
    kept.vertices = rectangles.vertices;
    std::vector<int> sources;
    const auto keep_whole = [&](std::size_t cell)
    {
        kept.cells.push_back(rectangles.cells[cell]);
        kept.centers.push_back(rectangles.centers[cell]);
        sources.push_back(static_cast<int>(cell));
    };
    // where the sides cross the line through a row's centers, and their rings
    std::vector<std::pair<double, std::size_t>> crossings;
    // the ring whose sides reach each column, or MANY_RINGS
    constexpr std::size_t NO_RING = SIZE_MAX, MANY_RINGS = SIZE_MAX - 1;
    std::vector<std::size_t> touched(columns);
    // the polygons and holes with an odd number of crossings east of a center
    std::vector<std::size_t> odd;
    for (std::size_t row = 0; row < rows; row++)
    {
        const double yc = rectangles.centers[row * columns].y;
        crossings.clear();
        std::fill(touched.begin(), touched.end(), NO_RING);
        for (const std::size_t k : row_sides[row])
        {
            const Point & a = sides[k].a;
            const Point & b = sides[k].b;
            if ((b.y > yc) != (a.y > yc))
                crossings.push_back({a.x + (yc - a.y) * (b.x - a.x) / (b.y - a.y), sides[k].ring});
            // a side along a row's edge does not reach into it
            if (!clip || (a.y == b.y && (a.y == ys[row] || a.y == ys[row + 1]))) continue;
            // the columns the side's part in the row reaches into
            double x0 = a.x, x1 = b.x;
            if (a.y != b.y)
            {
                const double t0 = std::clamp((ys[row + 1] - a.y) / (b.y - a.y), 0.0, 1.0);
                const double t1 = std::clamp((ys[row] - a.y) / (b.y - a.y), 0.0, 1.0);
                x0 = a.x + t0 * (b.x - a.x);
                x1 = a.x + t1 * (b.x - a.x);
            }
            const double west = std::min(x0, x1), east = std::max(x0, x1);
            // past the column lines, so a side along one reaches into neither
            const auto c0 = std::upper_bound(xs.begin() + 1, xs.end(), west) - (xs.begin() + 1);
            const auto c1 = std::lower_bound(xs.begin(), xs.end() - 1, east) - xs.begin();
            for (auto c = c0; c < c1; c++)
                touched[c] = touched[c] == NO_RING || touched[c] == sides[k].ring ? sides[k].ring
                                                                                  : MANY_RINGS;
        }
        std::sort(crossings.begin(), crossings.end());
        for (std::size_t column = 0; column < columns; column++)
        {
            const std::size_t cell = row * columns + column;
            const auto & corners = rectangles.cells[cell];
            const std::size_t ring = touched[column];
            if (ring == MANY_RINGS)
                throw Error(message("two of the domain's polygons cross the cell in row ", row + 1,
                                    ", column ", column + 1, "; use smaller cells there"));
            // the polygons and holes that hold the center, from the
            // crossings east of it, but the one that reaches the cell
            const double xc = rectangles.centers[cell].x;
            odd.clear();
            for (auto it = std::upper_bound(crossings.begin(), crossings.end(),
                                            std::pair<double, std::size_t>{xc, SIZE_MAX});
                 it != crossings.end(); ++it)
            {
                if (it->second == ring) continue;
                const auto found = std::find(odd.begin(), odd.end(), it->second);
                if (found == odd.end())
                    odd.push_back(it->second);
                else
                    odd.erase(found);
            }
            const bool in_domain =
                std::any_of(odd.begin(), odd.end(), [&](std::size_t i) { return !rings[i].hole; });
            const bool in_hole =
                std::any_of(odd.begin(), odd.end(), [&](std::size_t i) { return rings[i].hole; });
            const Point & ul = rectangles.vertices[corners[0]];
            const Point & lr = rectangles.vertices[corners[2]];
            const CellPart part = cut_rectangle(
                rings, ring == NO_RING ? rings.size() : ring, in_domain, in_hole, ul, lr, clip,
                minimum_fraction, message("in row ", row + 1, ", column ", column + 1));
            if (part.kind == CellPart::WHOLE) keep_whole(cell);
            if (part.kind != CellPart::CUT) continue;
            std::vector<int> cut;
            for (const Point & p : part.points)
            {
                cut.push_back(static_cast<int>(kept.vertices.size()));
                kept.vertices.push_back(p);
            }
            kept.centers.push_back(centroid(kept.vertices, cut));
            kept.cells.push_back(std::move(cut));
            sources.push_back(static_cast<int>(cell));
        }
    }
    if (kept.cells.empty()) throw Error("the domain holds no cell of the grid");
    // the vertices of cut cells joined to their neighbors' sides
    Grid merged = merge_grids({kept}, 0.0);
    merged.sources = std::move(sources);
    return merged;
}

namespace
{

// the growth above which the widths change too fast for an accurate
// solution, as is usual for structured models
constexpr double LARGEST_ADVISED_GROWTH = 1.5;
// the part of a width by which a length may exceed a whole number of them
constexpr double WIDTH_ROUNDING = 1e-9;

// Widths filling a length beside cells of the widths before and after it,
// 0 for none, growing away from them.
std::vector<double> gap_widths(double length, double before, double after, double growth,
                               double largest)
{
    const bool fine_before = before > 0.0, fine_after = after > 0.0;
    if (!fine_before && !fine_after)
    {
        const double count = std::ceil(length / largest - WIDTH_ROUNDING);
        return std::vector<double>(static_cast<std::size_t>(std::max(count, 1.0)),
                                   length / std::max(count, 1.0));
    }
    // count widths growing by g from both sides, the narrower next first
    const auto grown = [&](double g, std::size_t count)
    {
        std::vector<double> front, back;
        double next_front = std::min(before * g, largest);
        double next_back = std::min(after * g, largest);
        for (std::size_t k = 0; k < count; k++)
            if (fine_before && (!fine_after || next_front <= next_back))
            {
                front.push_back(next_front);
                next_front = std::min(next_front * g, largest);
            }
            else
            {
                back.push_back(next_back);
                next_back = std::min(next_back * g, largest);
            }
        front.insert(front.end(), back.rbegin(), back.rend());
        return front;
    };
    const auto sum = [](const std::vector<double> & widths)
    {
        double total = 0.0;
        for (const double width : widths) total += width;
        return total;
    };
    const auto scaled = [](std::vector<double> widths, double factor)
    {
        for (double & width : widths) width *= factor;
        return widths;
    };
    // the most widths growing by the growth that fit, in the order they grow
    std::size_t fit = 0;
    {
        double next_front = std::min(before * growth, largest);
        double next_back = std::min(after * growth, largest);
        double total = 0.0;
        while (true)
        {
            const bool from_front = fine_before && (!fine_after || next_front <= next_back);
            const double next = from_front ? next_front : next_back;
            if (total + next > length * (1.0 + WIDTH_ROUNDING)) break;
            total += next;
            fit++;
            (from_front ? next_front : next_back) = std::min(next * growth, largest);
        }
    }
    // one more, growing by less, to fill the length
    const std::size_t count = fit + 1;
    if (sum(grown(1.0, count)) <= length)
    {
        double low = 1.0, high = growth;
        for (int i = 0; i < 100 && high - low > 1e-15 * growth; i++)
        {
            const double middle = 0.5 * (low + high);
            (sum(grown(middle, count)) > length ? high : low) = middle;
        }
        const std::vector<double> widths = grown(low, count);
        return scaled(widths, length / sum(widths));
    }
    // too short for that: those that fit, stretched, or equal widths
    if (fit > 0)
    {
        const std::vector<double> widths =
            scaled(grown(growth, fit), length / sum(grown(growth, fit)));
        if (*std::max_element(widths.begin(), widths.end()) <= largest * (1.0 + WIDTH_ROUNDING))
            return widths;
    }
    else if (length <= largest * (1.0 + WIDTH_ROUNDING))
        return {length};
    const double count_equal = std::ceil(length / largest - WIDTH_ROUNDING);
    return std::vector<double>(static_cast<std::size_t>(std::max(count_equal, 1.0)),
                               length / std::max(count_equal, 1.0));
}

} // namespace

std::vector<double> graded_spacing(double start, double end,
                                   const std::vector<std::pair<double, double>> & features,
                                   double smallest, double growth, double largest)
{
    if (!std::isfinite(start) || !std::isfinite(end) || !(end > start))
        throw Error(message("the extent ", start, " to ", end, " must be finite and increasing"));
    if (!(smallest > 0.0 && std::isfinite(smallest)) || !(largest >= smallest) ||
        !std::isfinite(largest))
        throw Error(message("the smallest and largest widths are ", smallest, " and ", largest,
                            ", but they must be finite, the smallest over 0 and not over the "
                            "largest"));
    if (!(growth > 1.0 && std::isfinite(growth)))
        throw Error(message("the growth is ", growth, ", but it must be finite and over 1"));
    if ((end - start) / smallest > static_cast<double>(std::numeric_limits<int>::max()))
        throw Error(message("the extent ", end - start, " holds too many widths of ", smallest));
    if (growth > LARGEST_ADVISED_GROWTH)
        warn("the growth ", growth, " is over ", LARGEST_ADVISED_GROWTH,
             ", so neighboring cells differ in size more than is usual for an accurate solution");

    // each feature's span: whole cells of the smallest width, centered
    const auto whole = [&](double a, double b)
    {
        const double count = std::max(1.0, std::ceil((b - a) / smallest - WIDTH_ROUNDING));
        const double middle = 0.5 * (a + b);
        return std::pair<double, double>{middle - 0.5 * count * smallest,
                                         middle + 0.5 * count * smallest};
    };
    std::vector<std::pair<double, double>> spans;
    for (const auto & [low, high] : features)
    {
        if (!std::isfinite(low) || !std::isfinite(high) || high < low)
            throw Error(
                message("the feature from ", low, " to ", high, " must be finite and increasing"));
        const auto span = whole(low, high);
        if (span.second > start && span.first < end) spans.push_back(span);
    }
    std::sort(spans.begin(), spans.end());
    // spans, or a span and an end, too close for two grown cells are one
    // the room two cells growing from the smallest need
    const double room = smallest * growth * (1.0 + growth);
    std::vector<std::pair<double, double>> merged;
    bool changed = true;
    while (changed)
    {
        changed = false;
        merged.clear();
        for (const auto & span : spans)
        {
            merged.push_back(span);
            while (merged.size() > 1 &&
                   merged.back().first - merged[merged.size() - 2].second < room)
            {
                const double high =
                    std::max(merged.back().second, merged[merged.size() - 2].second);
                merged.pop_back();
                merged.back() = whole(merged.back().first, high);
                changed = true;
            }
        }
        if (merged.empty()) break;
        auto & front = merged.front();
        if (front.first != start && front.first - start < room)
        {
            front.first = start;
            front.second = std::min(end, std::max(front.second, start + smallest));
            changed = true;
        }
        auto & back = merged.back();
        if (back.second != end && end - back.second < room)
        {
            back.second = end;
            back.first = std::max(start, std::min(back.first, end - smallest));
            changed = true;
        }
        spans = merged;
    }

    std::vector<double> widths;
    double at = start, before = 0.0;
    for (std::size_t k = 0; k <= merged.size(); k++)
    {
        const double gap_end = k < merged.size() ? merged[k].first : end;
        // the cells of the span, at least the smallest width
        std::vector<double> cells;
        if (k < merged.size())
        {
            const double length = merged[k].second - merged[k].first;
            const double count = std::max(1.0, std::floor(length / smallest + WIDTH_ROUNDING));
            cells.assign(static_cast<std::size_t>(count), length / count);
        }
        if (gap_end > at)
        {
            const auto gap = gap_widths(gap_end - at, before, cells.empty() ? 0.0 : cells.front(),
                                        growth, largest);
            widths.insert(widths.end(), gap.begin(), gap.end());
        }
        if (k == merged.size()) break;
        widths.insert(widths.end(), cells.begin(), cells.end());
        before = cells.back();
        at = merged[k].second;
    }
    // the last width takes up the rounding
    double sum = start;
    for (std::size_t i = 0; i + 1 < widths.size(); i++) sum += widths[i];
    widths.back() = end - sum;
    return widths;
}

namespace
{

// the deepest level a quadtree cell is split to
constexpr int DEEPEST_LEVEL = 20;
// the part of a cell's area a polygon must share with it, and the part of
// its size a line must run inside it, to split it
constexpr double SHARED_PART = 1e-9;

// A quadtree cell: its level, its column and row among the cells of that
// level, from the west and the north, and its layer.
struct Cell
{
    int level = 0;
    std::int64_t column = 0;
    std::int64_t row = 0;
    int layer = 0;

    bool operator==(const Cell & other) const
    {
        return level == other.level && column == other.column && row == other.row &&
               layer == other.layer;
    }
};

struct CellHash
{
    std::size_t operator()(const Cell & cell) const
    {
        return std::hash<std::int64_t>()(cell.column) ^
               (std::hash<std::int64_t>()(cell.row) * GOLDEN_RATIO_BITS) ^
               static_cast<std::size_t>(cell.level) ^ (static_cast<std::size_t>(cell.layer) << 8);
    }
};

// The sides of a domain's polygons, found by the rows of a band of y.
class DomainSides
{
public:
    explicit DomainSides(const std::vector<DomainPolygon> & rings) : rings_(rings)
    {
        double low = INFINITY, high = -INFINITY;
        for (std::size_t i = 0; i < rings.size(); i++)
        {
            const auto & points = rings[i].points;
            for (std::size_t k = 0; k < points.size(); k++)
            {
                sides_.push_back({i, points[(k + points.size() - 1) % points.size()], points[k]});
                low = std::min(low, points[k].y);
                high = std::max(high, points[k].y);
            }
        }
        low_ = low;
        bands_ = std::max<std::size_t>(1, sides_.size() / 4);
        band_ = high > low ? (high - low) / static_cast<double>(bands_) : 1.0;
        by_band_.resize(bands_);
        for (std::size_t k = 0; k < sides_.size(); k++)
        {
            const auto [first, last] = bands(std::min(sides_[k].a.y, sides_[k].b.y),
                                             std::max(sides_[k].a.y, sides_[k].b.y));
            for (std::size_t b = first; b <= last; b++) by_band_[b].push_back(k);
        }
        seen_.assign(sides_.size(), 0);
    }

    // The ring whose sides reach into the box from ul to lr (rings.size()
    // for none, or SIZE_MAX for two), and whether the others put its center
    // in a polygon and in a hole.
    void classify(const Point & ul, const Point & lr, bool reach, std::size_t & ring,
                  bool & in_domain, bool & in_hole)
    {
        ring = rings_.size();
        stamp_++;
        const auto [first, last] = bands(lr.y, ul.y);
        if (reach)
            for (std::size_t b = first; b <= last; b++)
                for (const std::size_t k : by_band_[b])
                {
                    if (seen_[k] == stamp_) continue;
                    seen_[k] = stamp_;
                    if (!reaches(sides_[k].a, sides_[k].b, ul, lr)) continue;
                    if (ring != rings_.size() && ring != sides_[k].ring)
                    {
                        ring = SIZE_MAX;
                        return;
                    }
                    ring = sides_[k].ring;
                }
        // the rings with an odd number of crossings east of the center
        const Point c{0.5 * (ul.x + lr.x), 0.5 * (ul.y + lr.y)};
        odd_.clear();
        const auto [band, unused] = bands(c.y, c.y);
        (void)unused;
        for (const std::size_t k : by_band_[band])
        {
            const Point & a = sides_[k].a;
            const Point & b = sides_[k].b;
            if (sides_[k].ring == ring || (b.y > c.y) == (a.y > c.y)) continue;
            if (!(c.x < a.x + (c.y - a.y) * (b.x - a.x) / (b.y - a.y))) continue;
            const auto found = std::find(odd_.begin(), odd_.end(), sides_[k].ring);
            if (found == odd_.end())
                odd_.push_back(sides_[k].ring);
            else
                odd_.erase(found);
        }
        in_domain =
            std::any_of(odd_.begin(), odd_.end(), [&](std::size_t i) { return !rings_[i].hole; });
        in_hole =
            std::any_of(odd_.begin(), odd_.end(), [&](std::size_t i) { return rings_[i].hole; });
    }

private:
    struct Side
    {
        std::size_t ring;
        Point a, b;
    };

    std::pair<std::size_t, std::size_t> bands(double low, double high) const
    {
        const auto band = [&](double y)
        {
            const double b = std::floor((y - low_) / band_);
            return static_cast<std::size_t>(std::clamp(b, 0.0, static_cast<double>(bands_ - 1)));
        };
        return {band(low), band(high)};
    }

    // Whether a segment runs into the open box from ul to lr.
    static bool reaches(const Point & a, const Point & b, const Point & ul, const Point & lr)
    {
        double t0 = 0.0, t1 = 1.0;
        const double dx = b.x - a.x, dy = b.y - a.y;
        const auto clip = [&](double p, double q)
        {
            if (p == 0.0) return q > 0.0;
            const double t = q / p;
            if (p < 0.0)
                t0 = std::max(t0, t);
            else
                t1 = std::min(t1, t);
            return t0 < t1;
        };
        if (!clip(-dx, a.x - ul.x) || !clip(dx, lr.x - a.x) || !clip(-dy, a.y - lr.y) ||
            !clip(dy, ul.y - a.y))
            return false;
        // the middle of its part in the box, off the box's sides
        const double t = 0.5 * (t0 + t1);
        const double x = a.x + t * dx, y = a.y + t * dy;
        return x > ul.x && x < lr.x && y > lr.y && y < ul.y;
    }

    const std::vector<DomainPolygon> & rings_;
    std::vector<Side> sides_;
    double low_ = 0.0;
    double band_ = 1.0;
    std::size_t bands_ = 1;
    std::vector<std::vector<std::size_t>> by_band_;
    std::vector<std::size_t> seen_;
    std::size_t stamp_ = 0;
    std::vector<std::size_t> odd_;
};

} // namespace

std::vector<Grid>
quadtree_layer_grids(const std::vector<double> & delr, const std::vector<double> & delc,
                     double x_origin, double y_origin,
                     const std::vector<std::vector<QuadtreeFeature>> & layer_features,
                     const std::vector<DomainPolygon> & rings, bool clip, double minimum_fraction)
{
    check_widths(delr, "column");
    check_widths(delc, "row");
    if (layer_features.empty()) throw Error("there are no layers");
    const int layer_count = static_cast<int>(layer_features.size());
    for (const auto & features : layer_features)
        for (const QuadtreeFeature & feature : features)
        {
            if (feature.level < 0 || feature.level > DEEPEST_LEVEL)
                throw Error(message("a feature's level is ", feature.level,
                                    ", but it must be 0 to ", DEEPEST_LEVEL));
            if (feature.points.empty() ||
                (feature.kind == QuadtreeFeature::LINE && feature.points.size() < 2) ||
                (feature.kind == QuadtreeFeature::POLYGON && feature.points.size() < 3))
                throw Error("a feature has too few points for its kind");
            for (const Point & p : feature.points)
                if (!std::isfinite(p.x) || !std::isfinite(p.y))
                    throw Error("a point of a feature is not finite");
        }
    if (clip && !(minimum_fraction >= 0.0 && minimum_fraction < 1.0))
        throw Error(message("the minimum fraction is ", minimum_fraction,
                            ", but it must be at least 0 and below 1"));
    const Grid rectangles = structured_grid(delr, delc, x_origin, y_origin, RectangleParts::WHOLE);
    const std::int64_t columns = static_cast<std::int64_t>(delr.size());
    const std::int64_t rows = static_cast<std::int64_t>(delc.size());
    std::vector<double> xs, ys;
    for (std::int64_t c = 0; c <= columns; c++) xs.push_back(rectangles.vertices[c].x);
    for (std::int64_t r = 0; r <= rows; r++) ys.push_back(rectangles.vertices[r * (columns + 1)].y);

    // a line between cells of a level, k from the west or north of the
    // rectangle's, the same at every level that has it
    const auto x_at = [&](std::int64_t c, std::int64_t k, int level)
    {
        return k == (std::int64_t{1} << level) ? xs[c + 1]
                                               : xs[c] + delr[c] * k / std::ldexp(1.0, level);
    };
    const auto y_at = [&](std::int64_t r, std::int64_t k, int level)
    {
        return k == (std::int64_t{1} << level) ? ys[r + 1]
                                               : ys[r] - delc[r] * k / std::ldexp(1.0, level);
    };
    // a cell's upper left and lower right corners
    const auto corners = [&](const Cell & cell)
    {
        const std::int64_t c = cell.column >> cell.level, r = cell.row >> cell.level;
        const std::int64_t i = cell.column - (c << cell.level), j = cell.row - (r << cell.level);
        return std::pair<Point, Point>{{x_at(c, i, cell.level), y_at(r, j, cell.level)},
                                       {x_at(c, i + 1, cell.level), y_at(r, j + 1, cell.level)}};
    };

    DomainSides domain(rings);
    // each cell made: split, or a leaf in the model or not
    enum State : char
    {
        OUT,
        LEAF,
        SPLIT
    };
    std::unordered_map<Cell, State, CellHash> cells;
    // whether a leaf is in the model: by its center, or with clip, also if
    // the domain's sides reach into it
    const auto state_of = [&](const Cell & cell)
    {
        if (rings.empty()) return LEAF;
        const auto [ul, lr] = corners(cell);
        std::size_t ring = 0;
        bool in_domain = false, in_hole = false;
        domain.classify(ul, lr, clip, ring, in_domain, in_hole);
        if (clip && ring != rings.size()) return LEAF;
        return in_domain && !in_hole ? LEAF : OUT;
    };
    for (int layer = 0; layer < layer_count; layer++)
        for (std::int64_t r = 0; r < rows; r++)
            for (std::int64_t c = 0; c < columns; c++)
            {
                const Cell cell{0, c, r, layer};
                cells[cell] = state_of(cell);
            }
    const auto children = [](const Cell & cell)
    {
        const int l = cell.level + 1;
        const std::int64_t c = 2 * cell.column, r = 2 * cell.row;
        // NW, NE, SW, and SE, the order they are numbered in
        const int k = cell.layer;
        return std::array<Cell, 4>{Cell{l, c, r, k}, Cell{l, c + 1, r, k}, Cell{l, c, r + 1, k},
                                   Cell{l, c + 1, r + 1, k}};
    };
    // a cell in the model whose parts are all centered outside it keeps
    // those the domain's sides reach into, or all of them if none, so
    // splitting it does not take the model's area out
    const auto split = [&](const Cell & cell)
    {
        const bool kept = cells[cell] == LEAF;
        cells[cell] = SPLIT;
        bool any = false;
        for (const Cell & child : children(cell)) any |= (cells[child] = state_of(child)) == LEAF;
        if (!kept || any) return;
        for (const Cell & child : children(cell))
        {
            const auto [ul, lr] = corners(child);
            std::size_t ring = 0;
            bool in_domain = false, in_hole = false;
            domain.classify(ul, lr, true, ring, in_domain, in_hole);
            if (ring != rings.size()) cells[child] = LEAF;
            any |= cells[child] == LEAF;
        }
        if (!any)
            for (const Cell & child : children(cell)) cells[child] = LEAF;
    };

    // split the cells where each feature is to its level, descending from
    // the rectangles its box overlaps
    for (int layer = 0; layer < layer_count; layer++)
        for (const QuadtreeFeature & given : layer_features[layer])
        {
            // a point or a line's vertex within rounding of a cell's side at
            // the feature's level is put on it, so it is on that side exactly
            QuadtreeFeature feature = given;
            if (feature.kind != QuadtreeFeature::POLYGON)
                for (Point & p : feature.points)
                {
                    const auto snap = [&](double & v, const std::vector<double> & edges,
                                          const std::vector<double> & widths, bool down,
                                          const auto & at)
                    {
                        const auto first =
                            down ? std::lower_bound(edges.begin(), edges.end(), v, std::greater<>())
                                 : std::lower_bound(edges.begin(), edges.end(), v);
                        // the rectangles on either side of the nearest edge,
                        // the last one too for a value just past the last edge
                        for (std::int64_t i = (first - edges.begin()) - 2;
                             i <= first - edges.begin(); i++)
                        {
                            if (i < 0 || i + 1 >= static_cast<std::int64_t>(edges.size())) continue;
                            const double scale = std::ldexp(1.0, feature.level);
                            const double fraction = std::abs(v - edges[i]) / widths[i] * scale;
                            if (!(fraction <= scale + 0.5)) continue;
                            const double side = at(i, std::llround(fraction), feature.level);
                            const double tolerance = SHARED_PART * widths[i] / scale +
                                                     8.0 * std::numeric_limits<double>::epsilon() *
                                                         std::max(std::abs(v), std::abs(side));
                            if (std::abs(v - side) <= tolerance)
                            {
                                v = side;
                                return;
                            }
                        }
                    };
                    snap(p.x, xs, delr, false, x_at);
                    snap(p.y, ys, delc, true, y_at);
                }
            double west = INFINITY, east = -INFINITY, south = INFINITY, north = -INFINITY;
            for (const Point & p : feature.points)
            {
                west = std::min(west, p.x);
                east = std::max(east, p.x);
                south = std::min(south, p.y);
                north = std::max(north, p.y);
            }
            // whether the feature is in a cell: holds the point, a line runs
            // inside it, or a polygon shares area with it
            const auto meets = [&](const Point & ul, const Point & lr)
            {
                if (feature.kind == QuadtreeFeature::POINT)
                {
                    for (const Point & p : feature.points)
                        if (p.x >= ul.x && p.x <= lr.x && p.y >= lr.y && p.y <= ul.y) return true;
                    return false;
                }
                if (feature.kind == QuadtreeFeature::LINE)
                {
                    for (std::size_t k = 0; k + 1 < feature.points.size(); k++)
                    {
                        const Point & a = feature.points[k];
                        const Point & b = feature.points[k + 1];
                        double t0 = 0.0, t1 = 1.0;
                        const double dx = b.x - a.x, dy = b.y - a.y;
                        bool inside = true;
                        for (const auto & [p, q] :
                             {std::pair{-dx, a.x - ul.x}, std::pair{dx, lr.x - a.x},
                              std::pair{-dy, a.y - lr.y}, std::pair{dy, ul.y - a.y}})
                        {
                            if (p == 0.0)
                            {
                                if (q < 0.0) inside = false;
                                continue;
                            }
                            (p < 0.0 ? t0 : t1) =
                                p < 0.0 ? std::max(t0, q / p) : std::min(t1, q / p);
                        }
                        // a segment through a corner may clip to a point by
                        // rounding on either side of it
                        if (!inside || t1 < t0 - 8.0 * std::numeric_limits<double>::epsilon())
                            continue;
                        t1 = std::max(t0, t1);
                        // as GRIDGEN: a part longer than a sliver of the cell,
                        // inside it or along a side, or the segment passing
                        // through a corner, but not only touching at its end
                        const double length = std::hypot(dx, dy);
                        const double sliver = SHARED_PART * std::hypot(lr.x - ul.x, ul.y - lr.y) +
                                              8.0 * std::numeric_limits<double>::epsilon() *
                                                  std::max({std::abs(ul.x), std::abs(lr.x),
                                                            std::abs(ul.y), std::abs(lr.y)});
                        if ((t1 - t0) * length > sliver) return true;
                        const double t = 0.5 * (t0 + t1);
                        const double x = a.x + t * dx, y = a.y + t * dy;
                        const bool corner =
                            (std::abs(x - ul.x) <= sliver || std::abs(x - lr.x) <= sliver) &&
                            (std::abs(y - ul.y) <= sliver || std::abs(y - lr.y) <= sliver);
                        if (corner && t * length > sliver && (1.0 - t) * length > sliver)
                            return true;
                    }
                    return false;
                }
                std::vector<Point> part = feature.points;
                part = clip_side(part, 0, ul.x, true);
                part = clip_side(part, 0, lr.x, false);
                part = clip_side(part, 1, lr.y, true);
                part = clip_side(part, 1, ul.y, false);
                return part.size() >= 3 && std::abs(0.5 * twice_area(part)) >
                                               SHARED_PART * (lr.x - ul.x) * (ul.y - lr.y);
            };
            // the rectangles the box touches, a line's neighbors as well
            const auto c0 = std::max<std::int64_t>(0, std::lower_bound(xs.begin(), xs.end(), west) -
                                                          xs.begin() - 1);
            const auto c1 = std::min<std::int64_t>(
                columns - 1, std::lower_bound(xs.begin(), xs.end(), east) - xs.begin());
            const auto r0 = std::max<std::int64_t>(
                0,
                std::lower_bound(ys.begin(), ys.end(), north, std::greater<>()) - ys.begin() - 1);
            const auto r1 = std::min<std::int64_t>(
                rows - 1,
                std::lower_bound(ys.begin(), ys.end(), south, std::greater<>()) - ys.begin());
            std::vector<Cell> stack;
            for (std::int64_t r = r0; r <= r1; r++)
                for (std::int64_t c = c0; c <= c1; c++) stack.push_back({0, c, r, layer});
            while (!stack.empty())
            {
                const Cell cell = stack.back();
                stack.pop_back();
                const auto [ul, lr] = corners(cell);
                if (!meets(ul, lr)) continue;
                State & state = cells[cell];
                if (state != SPLIT)
                {
                    if (cell.level >= feature.level || state == OUT) continue;
                    split(cell);
                }
                for (const Cell & child : children(cell)) stack.push_back(child);
            }
        }

    // cells in the model sharing a face, in a layer or with the layers above
    // and below, at most one level apart: split the coarser neighbor of each,
    // deepest first
    const auto balance = [&]
    {
        std::priority_queue<std::pair<int, std::array<std::int64_t, 3>>> deepest;
        const auto push = [&](const Cell & cell)
        { deepest.push({cell.level, {cell.column, cell.row, cell.layer}}); };
        for (const auto & [cell, state] : cells)
            if (state == LEAF) push(cell);
        while (!deepest.empty())
        {
            const auto [level, at] = deepest.top();
            deepest.pop();
            const Cell cell{level, at[0], at[1], static_cast<int>(at[2])};
            const auto found = cells.find(cell);
            if (found == cells.end() || found->second != LEAF) continue;
            bool changed = false;
            for (const auto & [dc, dr, dk] :
                 {std::array{1, 0, 0}, std::array{-1, 0, 0}, std::array{0, 1, 0},
                  std::array{0, -1, 0}, std::array{0, 0, 1}, std::array{0, 0, -1}})
            {
                const std::int64_t c = cell.column + dc, r = cell.row + dr;
                const int k = cell.layer + dk;
                if (c < 0 || r < 0 || c >= (columns << level) || r >= (rows << level) || k < 0 ||
                    k >= layer_count)
                    continue;
                // the leaf beside it at its level or coarser
                for (int l = level; l >= 0; l--)
                {
                    const Cell beside{l, c >> (level - l), r >> (level - l), k};
                    const auto it = cells.find(beside);
                    if (it == cells.end()) continue;
                    if (it->second == LEAF && l < level - 1)
                    {
                        split(beside);
                        for (const Cell & child : children(beside))
                            if (cells[child] == LEAF) push(child);
                        changed = true;
                    }
                    break;
                }
            }
            if (changed) push(cell);
        }
    };
    balance();

    // with a domain, the cells its sides reach split alike in every layer,
    // so the layers' cells in the model cover the same area: split each to
    // the finest of the layers there, and balance again, until none changes
    bool matched = rings.empty() || layer_count == 1;
    while (!matched)
    {
        matched = true;
        std::vector<Cell> coarser;
        for (const auto & [cell, state] : cells)
        {
            if (state == SPLIT) continue;
            bool finer = false;
            for (int k = 0; k < layer_count && !finer; k++)
            {
                const auto it = cells.find(Cell{cell.level, cell.column, cell.row, k});
                finer = k != cell.layer && it != cells.end() && it->second == SPLIT;
            }
            if (!finer) continue;
            const auto [ul, lr] = corners(cell);
            std::size_t ring = 0;
            bool in_domain = false, in_hole = false;
            domain.classify(ul, lr, true, ring, in_domain, in_hole);
            if (ring != rings.size()) coarser.push_back(cell);
        }
        for (const Cell & cell : coarser)
        {
            split(cell);
            matched = false;
        }
        if (!matched) balance();
    }

    // each layer's leaves in the model, by rectangle row by row, then NW,
    // NE, SW, SE
    std::vector<Grid> grids;
    for (int layer = 0; layer < layer_count; layer++)
    {
        Grid grid;
        grid.attribute_count = 1;
        std::vector<int> sources;
        std::vector<Cell> stack;
        for (std::int64_t r = 0; r < rows; r++)
            for (std::int64_t c = 0; c < columns; c++)
            {
                stack.push_back({0, c, r, layer});
                while (!stack.empty())
                {
                    const Cell cell = stack.back();
                    stack.pop_back();
                    const State state = cells[cell];
                    if (state == SPLIT)
                    {
                        const auto four = children(cell);
                        for (auto it = four.rbegin(); it != four.rend(); ++it) stack.push_back(*it);
                        continue;
                    }
                    if (state == OUT) continue;
                    const auto [ul, lr] = corners(cell);
                    std::vector<Point> points{ul, {lr.x, ul.y}, lr, {ul.x, lr.y}};
                    if (!rings.empty() && clip)
                    {
                        std::size_t ring = 0;
                        bool in_domain = false, in_hole = false;
                        domain.classify(ul, lr, true, ring, in_domain, in_hole);
                        const std::string where =
                            message("at (", 0.5 * (ul.x + lr.x), ", ", 0.5 * (ul.y + lr.y), ")");
                        if (ring == SIZE_MAX)
                            throw Error(message("two of the domain's polygons cross the cell ",
                                                where, "; use smaller cells there"));
                        const CellPart part = cut_rectangle(rings, ring, in_domain, in_hole, ul, lr,
                                                            true, minimum_fraction, where);
                        if (part.kind == CellPart::OUT) continue;
                        if (part.kind == CellPart::CUT) points = part.points;
                    }
                    std::vector<int> corners_of;
                    for (const Point & p : points)
                    {
                        corners_of.push_back(static_cast<int>(grid.vertices.size()));
                        grid.vertices.push_back(p);
                    }
                    grid.centers.push_back(centroid(grid.vertices, corners_of));
                    grid.cells.push_back(std::move(corners_of));
                    grid.attributes.push_back(static_cast<double>(cell.level));
                    sources.push_back(static_cast<int>((cell.row >> cell.level) * columns +
                                                       (cell.column >> cell.level)));
                }
            }
        if (grid.cells.empty()) throw Error("the domain holds no cell of the grid");
        // the cells' corners joined, a finer neighbor's corner on a side
        Grid merged = merge_grids({grid}, 0.0);
        merged.sources = std::move(sources);
        grids.push_back(std::move(merged));
    }
    return grids;
}

Grid quadtree_grid(const std::vector<double> & delr, const std::vector<double> & delc,
                   double x_origin, double y_origin, const std::vector<QuadtreeFeature> & features,
                   const std::vector<DomainPolygon> & rings, bool clip, double minimum_fraction)
{
    return quadtree_layer_grids(delr, delc, x_origin, y_origin, {features}, rings, clip,
                                minimum_fraction)[0];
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

} // namespace mgu
