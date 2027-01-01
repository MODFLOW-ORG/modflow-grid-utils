// Geometry to mesh: polygons, holes, regions, points, lines, and rings, and
// the triangular mesh Triangle builds from them.

#include "geometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "error.hpp"
#include "run_triangle.hpp"
#include "plane.hpp"

namespace mgu
{

namespace
{

// the most vertices or segments the input can have; Triangle indexes them
// with int, with room for the triangles it adds
constexpr double MAX_INPUT_COUNT = std::numeric_limits<int>::max() / 3;

// the distance, relative to the largest coordinate, within which points
// are merged and a point is taken to lie on a segment: thousands of times
// double rounding (about 1e-16), so coordinates that differ only in their
// last digits match, and far below any feature a mesh resolves (4.5
// micrometers at a UTM northing of 4,500 km)
constexpr double SPLIT_TOLERANCE = 1e-12;

// the largest minimum angle; Triangle may not finish above it
constexpr double MAX_MINIMUM_ANGLE = 34.0;

// a vertex nearer a segment than this fraction of its length leaves cells
// far smaller than those around them
constexpr double NEAR_FRACTION = 1e-3;

// lengths, and the cosine of a right angle, equal within round-off
constexpr double SAME_FRACTION = 1e-9;
constexpr double SAME_ANGLE = 1e-9;

// the sharpest corner of a face line or polygon, in degrees; below it the
// vertices inside the corner come too near the other edge
constexpr double FACE_MINIMUM_ANGLE = 35.0;
// the angle, in degrees, within which the vertices inside a corner are taken
// to meet, so the corner shares one rather than leaving two slivers
constexpr double FACE_CROSS_MARGIN = 10.0;

// the largest corner, in degrees, that shares its inside vertex; nearer
// straight, the vertex's direction is lost to round-off
constexpr double SHARED_MAXIMUM_ANGLE = 170.0;
// the turn, in degrees, under which a point of a face line or polygon is
// taken to be on a straight run and dropped
constexpr double STRAIGHT_ANGLE = 0.01;

// The lowest and highest coordinates of points.
std::pair<Point, Point> bounds(const std::vector<Point> & points)
{
    Point low{HUGE_VAL, HUGE_VAL}, high{-HUGE_VAL, -HUGE_VAL};
    for (const Point & point : points)
    {
        low = {std::min(low.x, point.x), std::min(low.y, point.y)};
        high = {std::max(high.x, point.x), std::max(high.y, point.y)};
    }
    return {low, high};
}

// Whether a line goes on straight at a corner between the points before and
// after it.
bool straight(const Point & before, const Point & corner, const Point & after)
{
    const double ax = corner.x - before.x, ay = corner.y - before.y;
    const double bx = after.x - corner.x, by = after.y - corner.y;
    const double la = std::hypot(ax, ay), lb = std::hypot(bx, by);
    return la > 0.0 && lb > 0.0 &&
           (ax * bx + ay * by) / (la * lb) > std::cos(STRAIGHT_ANGLE * std::numbers::pi / 180.0);
}

// the distance from a face line or polygon, in radii of its vertex pairs,
// within which other free vertices are removed; the pairs are one radius
// from the line's piece ends
constexpr double FACE_CLEARANCE = 1.5;

// at a junction, the largest angle, in degrees, of a line's first pair from
// the line
constexpr double JUNCTION_PAIR_ANGLE = 45.0;
// the smallest such angle
constexpr double JUNCTION_MINIMUM_PAIR_ANGLE = 20.0;
// the angle kept between the pairs of neighboring lines, so lines meet at
// least 2 * (20 + 5) = 50 degrees apart
constexpr double JUNCTION_MARGIN = 5.0;
// the distance, in spacings, from a junction to the point a line's first
// piece aims at; the points nearer are dropped
constexpr double JUNCTION_REACH = 2.0;

void check_finite(const Point & point, const char * what, std::size_t item)
{
    if (!std::isfinite(point.x) || !std::isfinite(point.y))
        throw Error(message(what, " ", item, " has a coordinate that is not finite"));
}

void check_chain(const Chain & chain, std::size_t minimum, const char * what, std::size_t item)
{
    if (chain.points.size() < minimum)
        throw Error(message(what, " ", item, " has ", chain.points.size(), " points, but at least ",
                            minimum, " are needed"));
    if (!(chain.spacing >= 0.0 && std::isfinite(chain.spacing)))
        throw Error(message(what, " ", item, " has a spacing of ", chain.spacing,
                            ", but it must be finite and at least 0"));
    for (const Point & point : chain.points) check_finite(point, what, item);
}

// Triangle's input: vertices with near or identical points merged, and
// segments without repeats.
class Builder
{
public:
    explicit Builder(double merge_distance) : m_merge_distance(merge_distance) {}

    int add_vertex(const Point & point)
    {
        if (m_merge_distance == 0.0)
        {
            const auto [found, added] = m_exact.try_emplace({point.x, point.y}, vertex_count());
            if (added) m_vertices.push_back(point);
            return found->second;
        }
        const std::int64_t cell_x = cell(point.x);
        const std::int64_t cell_y = cell(point.y);
        for (std::int64_t dx = -1; dx <= 1; dx++)
        {
            for (std::int64_t dy = -1; dy <= 1; dy++)
            {
                const auto found = m_cells.find({cell_x + dx, cell_y + dy});
                if (found == m_cells.end()) continue;
                for (const int vertex : found->second)
                {
                    const Point & other = m_vertices[vertex];
                    if (std::hypot(other.x - point.x, other.y - point.y) < m_merge_distance)
                        return vertex;
                }
            }
        }
        const int vertex = vertex_count();
        m_vertices.push_back(point);
        m_cells[{cell_x, cell_y}].push_back(vertex);
        return vertex;
    }

    void add_segment(int first, int second, int marker)
    {
        // a segment whose ends were merged, or a repeat, adds nothing
        if (first == second) return;
        if (!m_segment_keys.insert(std::minmax(first, second)).second) return;
        if (m_segments.size() >= MAX_INPUT_COUNT)
            throw Error("the geometry has too many segments for Triangle");
        m_segments.push_back({first, second});
        m_markers.push_back(marker);
    }

    // Add a chain's segments; its points as merged.
    std::vector<Point> add_chain(const std::vector<Point> & points, bool closed, int marker)
    {
        std::vector<int> indices;
        for (const Point & point : points) indices.push_back(add_vertex(point));
        for (std::size_t index = 0; index + 1 < indices.size(); index++)
        {
            add_segment(indices[index], indices[index + 1], marker);
        }
        if (closed) add_segment(indices.back(), indices.front(), marker);
        std::vector<Point> merged;
        for (const int index : indices) merged.push_back(m_vertices[index]);
        return merged;
    }

    // Split each segment at the vertices that lie on it, within tolerance and
    // away from its ends, so features that meet there share the vertex; left
    // to Triangle, the crossing it computes can fall a rounding error away
    // and leave a segment too short to refine.
    void split_segments_at_vertices(double tolerance)
    {
        if (m_vertices.empty() || m_segments.empty()) return;
        // the vertices in square cells about the size of the spacing of a
        // uniform grid of them, so a segment tests only those near it
        double low_x = m_vertices[0].x, high_x = low_x;
        double low_y = m_vertices[0].y, high_y = low_y;
        for (const Point & vertex : m_vertices)
        {
            low_x = std::min(low_x, vertex.x);
            high_x = std::max(high_x, vertex.x);
            low_y = std::min(low_y, vertex.y);
            high_y = std::max(high_y, vertex.y);
        }
        const double extent = std::max(high_x - low_x, high_y - low_y);
        if (extent == 0.0) return;
        const double size =
            std::max(extent / std::sqrt(static_cast<double>(m_vertices.size())), tolerance);
        auto cell_of = [&](double value, double low)
        { return static_cast<std::int64_t>(std::floor((value - low) / size)); };
        std::map<std::pair<std::int64_t, std::int64_t>, std::vector<int>> cells;
        for (std::size_t vertex = 0; vertex < m_vertices.size(); vertex++)
        {
            cells[{cell_of(m_vertices[vertex].x, low_x), cell_of(m_vertices[vertex].y, low_y)}]
                .push_back(static_cast<int>(vertex));
        }

        std::vector<std::array<int, 2>> segments;
        std::vector<int> markers;
        std::set<std::pair<int, int>> keys;
        auto add = [&](int first, int second, int marker)
        {
            if (first == second || !keys.insert(std::minmax(first, second)).second) return;
            if (segments.size() >= MAX_INPUT_COUNT)
                throw Error("the geometry has too many segments for Triangle");
            segments.push_back({first, second});
            markers.push_back(marker);
        };
        for (std::size_t segment = 0; segment < m_segments.size(); segment++)
        {
            const int start = m_segments[segment][0];
            const int end = m_segments[segment][1];
            const Point & a = m_vertices[start];
            const Point & b = m_vertices[end];
            const double dx = b.x - a.x, dy = b.y - a.y;
            const double length = std::hypot(dx, dy);
            // the vertices on the segment, by distance along it
            std::vector<std::pair<double, int>> on;
            const std::int64_t first_x = cell_of(std::min(a.x, b.x) - tolerance, low_x);
            const std::int64_t last_x = cell_of(std::max(a.x, b.x) + tolerance, low_x);
            const std::int64_t first_y = cell_of(std::min(a.y, b.y) - tolerance, low_y);
            const std::int64_t last_y = cell_of(std::max(a.y, b.y) + tolerance, low_y);
            for (std::int64_t cx = first_x; cx <= last_x; cx++)
            {
                for (std::int64_t cy = first_y; cy <= last_y; cy++)
                {
                    const auto found = cells.find({cx, cy});
                    if (found == cells.end()) continue;
                    for (const int vertex : found->second)
                    {
                        if (vertex == start || vertex == end) continue;
                        const Point & point = m_vertices[vertex];
                        const double along = ((point.x - a.x) * dx + (point.y - a.y) * dy) / length;
                        const double off =
                            std::abs((point.x - a.x) * dy - (point.y - a.y) * dx) / length;
                        // a vertex nearer an end than the tolerance was merged with it
                        if (off <= tolerance && along > 0.0 && along < length &&
                            std::hypot(point.x - a.x, point.y - a.y) >= tolerance &&
                            std::hypot(point.x - b.x, point.y - b.y) >= tolerance)
                            on.push_back({along, vertex});
                    }
                }
            }
            std::sort(on.begin(), on.end());
            int previous = start;
            for (const auto & [along, vertex] : on)
            {
                add(previous, vertex, m_markers[segment]);
                previous = vertex;
            }
            add(previous, end, m_markers[segment]);
        }
        m_segments = std::move(segments);
        m_markers = std::move(markers);
    }

    // Warn once of the vertices nearer a segment, not their own, than
    // NEAR_FRACTION of its length, giving the nearest.
    void warn_near() const
    {
        if (m_vertices.empty() || m_segments.empty()) return;
        double low_x = m_vertices[0].x, high_x = low_x;
        double low_y = m_vertices[0].y, high_y = low_y;
        for (const Point & vertex : m_vertices)
        {
            low_x = std::min(low_x, vertex.x);
            high_x = std::max(high_x, vertex.x);
            low_y = std::min(low_y, vertex.y);
            high_y = std::max(high_y, vertex.y);
        }
        const double extent = std::max(high_x - low_x, high_y - low_y);
        if (extent == 0.0) return;
        const double size = extent / std::sqrt(static_cast<double>(m_vertices.size()));
        auto cell_of = [&](double value, double low)
        { return static_cast<std::int64_t>(std::floor((value - low) / size)); };
        std::map<std::pair<std::int64_t, std::int64_t>, std::vector<int>> cells;
        for (std::size_t vertex = 0; vertex < m_vertices.size(); vertex++)
            cells[{cell_of(m_vertices[vertex].x, low_x), cell_of(m_vertices[vertex].y, low_y)}]
                .push_back(static_cast<int>(vertex));
        // a vertex's shortest segment sets the spacing there
        std::vector<double> spacing(m_vertices.size(), HUGE_VAL);
        for (const auto & [start, end] : m_segments)
        {
            const double length = std::hypot(m_vertices[end].x - m_vertices[start].x,
                                             m_vertices[end].y - m_vertices[start].y);
            spacing[start] = std::min(spacing[start], length);
            spacing[end] = std::min(spacing[end], length);
        }
        // or, for a point on no segment, its nearest vertex in the cells around
        for (std::size_t vertex = 0; vertex < m_vertices.size(); vertex++)
        {
            if (spacing[vertex] < HUGE_VAL) continue;
            const Point & point = m_vertices[vertex];
            const std::int64_t cx = cell_of(point.x, low_x), cy = cell_of(point.y, low_y);
            for (std::int64_t i = cx - 1; i <= cx + 1; i++)
                for (std::int64_t j = cy - 1; j <= cy + 1; j++)
                {
                    const auto found = cells.find({i, j});
                    if (found == cells.end()) continue;
                    for (const int other : found->second)
                        if (other != static_cast<int>(vertex))
                            spacing[vertex] = std::min(spacing[vertex],
                                                       std::hypot(m_vertices[other].x - point.x,
                                                                  m_vertices[other].y - point.y));
                }
        }
        std::vector<bool> near_vertex(m_vertices.size(), false);
        double nearest = NEAR_FRACTION, gap = 0.0;
        Point at;
        for (const auto & [start, end] : m_segments)
        {
            const Point & a = m_vertices[start];
            const Point & b = m_vertices[end];
            const double dx = b.x - a.x, dy = b.y - a.y;
            const double length = std::hypot(dx, dy);
            const double reach = NEAR_FRACTION * length;
            for (std::int64_t cx = cell_of(std::min(a.x, b.x) - reach, low_x);
                 cx <= cell_of(std::max(a.x, b.x) + reach, low_x); cx++)
                for (std::int64_t cy = cell_of(std::min(a.y, b.y) - reach, low_y);
                     cy <= cell_of(std::max(a.y, b.y) + reach, low_y); cy++)
                {
                    const auto found = cells.find({cx, cy});
                    if (found == cells.end()) continue;
                    for (const int vertex : found->second)
                    {
                        if (vertex == start || vertex == end) continue;
                        const Point & point = m_vertices[vertex];
                        const double t = std::clamp(((point.x - a.x) * dx + (point.y - a.y) * dy) /
                                                        (length * length),
                                                    0.0, 1.0);
                        const double off =
                            std::hypot(point.x - a.x - t * dx, point.y - a.y - t * dy);
                        const double scale = std::min(length, spacing[vertex]);
                        if (!(off < NEAR_FRACTION * scale)) continue;
                        near_vertex[vertex] = true;
                        if (off / scale < nearest)
                        {
                            nearest = off / scale;
                            gap = off;
                            at = point;
                        }
                    }
                }
        }
        const auto count =
            static_cast<std::size_t>(std::count(near_vertex.begin(), near_vertex.end(), true));
        if (count == 0) return;
        std::ostringstream near;
        near << std::setprecision(12) << "(" << at.x << ", " << at.y << ")";
        const std::string more =
            count > 1 ? message(", and ", count - 1, " more are nearer than that fraction") : "";
        warn("a vertex of the features near ", near.str(), " is ", gap,
             " from a segment, less than ", NEAR_FRACTION, " of the spacing there", more,
             "; the cells there are far smaller than those around them");
    }

    std::vector<Point> & vertices() { return m_vertices; }
    std::vector<std::array<int, 2>> & segments() { return m_segments; }
    std::vector<int> & markers() { return m_markers; }

private:
    int vertex_count() const
    {
        if (m_vertices.size() >= MAX_INPUT_COUNT)
            throw Error("the geometry has too many points for Triangle");
        return static_cast<int>(m_vertices.size());
    }

    std::int64_t cell(double coordinate) const
    {
        const double index = std::floor(coordinate / m_merge_distance);
        // beyond this, cells are not distinct integers
        constexpr double LARGEST_CELL = 1e15;
        if (std::abs(index) > LARGEST_CELL)
            throw Error(message("the merge distance ", m_merge_distance,
                                " is too small for a coordinate of ", coordinate));
        return static_cast<std::int64_t>(index);
    }

    double m_merge_distance;
    std::vector<Point> m_vertices;
    std::map<std::pair<double, double>, int> m_exact;
    std::map<std::pair<std::int64_t, std::int64_t>, std::vector<int>> m_cells;
    std::vector<std::array<int, 2>> m_segments;
    std::vector<int> m_markers;
    std::set<std::pair<int, int>> m_segment_keys;
};

// Whether a point is inside a polygon, by the even-odd rule.
bool inside(const Point & point, const std::vector<Point> & polygon)
{
    bool result = false;
    for (std::size_t index = 0, previous = polygon.size() - 1; index < polygon.size();
         previous = index++)
    {
        const Point & start = polygon[previous];
        const Point & end = polygon[index];
        if ((start.y > point.y) != (end.y > point.y) &&
            point.x < start.x + (point.y - start.y) * (end.x - start.x) / (end.y - start.y))
            result = !result;
    }
    return result;
}

// Keep the marked triangles, with the vertices and segments they use,
// renumbered; a removed neighbor becomes NO_NEIGHBOR, and, as Triangle does,
// segments and vertices with marker 0 on the new boundary get marker 1.
void keep_triangles(Mesh & mesh, const std::vector<bool> & keep)
{
    std::vector<int> new_triangle(mesh.triangles.size(), NO_NEIGHBOR);
    std::vector<int> new_vertex(mesh.vertices.size(), -1);
    Mesh kept;
    kept.triangle_attribute_count = mesh.triangle_attribute_count;
    const std::size_t attribute_count = static_cast<std::size_t>(mesh.triangle_attribute_count);
    // the vertices kept keep their order
    std::vector<bool> used(mesh.vertices.size(), false);
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        if (keep[triangle])
            for (const int vertex : mesh.triangles[triangle]) used[vertex] = true;
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
    {
        if (!used[vertex]) continue;
        new_vertex[vertex] = static_cast<int>(kept.vertices.size());
        kept.vertices.push_back(mesh.vertices[vertex]);
        if (!mesh.vertex_markers.empty())
            kept.vertex_markers.push_back(mesh.vertex_markers[vertex]);
    }
    for (const auto & segment : mesh.input_segments)
        if (new_vertex[segment[0]] >= 0 && new_vertex[segment[1]] >= 0)
            kept.input_segments.push_back({new_vertex[segment[0]], new_vertex[segment[1]]});
    // the number of kept triangles on each edge, by its new vertices
    std::map<std::pair<int, int>, int> edges;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        if (!keep[triangle]) continue;
        new_triangle[triangle] = static_cast<int>(kept.triangles.size());
        std::array<int, 3> corners{};
        for (std::size_t corner = 0; corner < 3; corner++)
            corners[corner] = new_vertex[mesh.triangles[triangle][corner]];
        for (std::size_t corner = 0; corner < 3; corner++)
            edges[std::minmax(corners[corner], corners[(corner + 1) % 3])]++;
        kept.triangles.push_back(corners);
        for (std::size_t attribute = 0; attribute < attribute_count; attribute++)
            kept.triangle_attributes.push_back(
                mesh.triangle_attributes[triangle * attribute_count + attribute]);
        if (!mesh.triangle_area_limits.empty())
            kept.triangle_area_limits.push_back(mesh.triangle_area_limits[triangle]);
    }
    if (!mesh.neighbors.empty())
    {
        for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        {
            if (!keep[triangle]) continue;
            std::array<int, 3> neighbors{};
            for (std::size_t corner = 0; corner < 3; corner++)
            {
                const int neighbor = mesh.neighbors[triangle][corner];
                neighbors[corner] = neighbor == NO_NEIGHBOR ? NO_NEIGHBOR : new_triangle[neighbor];
            }
            kept.neighbors.push_back(neighbors);
        }
    }
    // a segment is kept if it is an edge of a kept triangle
    for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
    {
        const auto & ends = mesh.segments[segment];
        if (new_vertex[ends[0]] < 0 || new_vertex[ends[1]] < 0) continue;
        const auto edge = std::minmax(new_vertex[ends[0]], new_vertex[ends[1]]);
        const auto found = edges.find(edge);
        if (found == edges.end()) continue;
        kept.segments.push_back({new_vertex[ends[0]], new_vertex[ends[1]]});
        if (!mesh.segment_markers.empty())
        {
            const int marker = mesh.segment_markers[segment];
            kept.segment_markers.push_back(marker == 0 && found->second == 1 ? 1 : marker);
        }
    }
    if (!kept.vertex_markers.empty())
    {
        for (const auto & [edge, count] : edges)
        {
            if (count != 1) continue;
            for (const int vertex : {edge.first, edge.second})
                if (kept.vertex_markers[vertex] == 0) kept.vertex_markers[vertex] = 1;
        }
    }
    for (const int vertex : mesh.fixed_vertices)
        if (new_vertex[vertex] >= 0) kept.fixed_vertices.push_back(new_vertex[vertex]);
    mesh = std::move(kept);
}

// The distance from a point to a chain.
double distance_to(const Point & point, const std::vector<Point> & chain, bool closed)
{
    double nearest = HUGE_VAL;
    const std::size_t n = chain.size();
    for (std::size_t k = 0; k < (closed ? n : n - 1); k++)
    {
        const Point & a = chain[k];
        const Point & b = chain[(k + 1) % n];
        const double dx = b.x - a.x, dy = b.y - a.y;
        if (dx == 0.0 && dy == 0.0) continue;
        const double t = std::clamp(
            ((point.x - a.x) * dx + (point.y - a.y) * dy) / (dx * dx + dy * dy), 0.0, 1.0);
        nearest = std::min(nearest, std::hypot(point.x - a.x - t * dx, point.y - a.y - t * dy));
    }
    return nearest;
}

// A boundary edge an open face line ends on, from a to b.
struct FaceEnd
{
    bool on_boundary = false;
    Point a, b;
    // where it meets other face lines, the length of its first piece and
    // its direction from the junction, in radians
    bool junction = false;
    double piece = 0.0;
    double direction = 0.0;
};

// A piece end or middle, and the distance within which no other vertex may
// be, or the face line or polygon leaves the faces there.
struct FaceCheck
{
    Point point;
    double radius = 0.0;
};

// The index of the first point of a line, from its start or its end, at least
// reach from that end, which sets its direction at a junction; 0 if none.
std::size_t junction_target(const std::vector<Point> & p, std::size_t side, double reach)
{
    const Point & e = side == 0 ? p.front() : p.back();
    for (std::size_t k = 1; k < p.size(); k++)
    {
        const Point & q = side == 0 ? p[k] : p[p.size() - 1 - k];
        if (std::hypot(q.x - e.x, q.y - e.y) >= reach) return k;
    }
    return 0;
}

// The ends of the face lines where two or more meet, with the length of each
// line's first piece there: its pair is at the radius from the junction, at
// most JUNCTION_PAIR_ANGLE from the line and a margin from the neighbors'.
std::vector<std::array<FaceEnd, 2>> junction_ends(const std::vector<Chain> & lines,
                                                  double tolerance)
{
    std::vector<std::array<FaceEnd, 2>> ends(lines.size());
    struct End
    {
        std::size_t line, side;
        Point point;
        double angle;
    };
    std::vector<End> all;
    for (std::size_t line = 0; line < lines.size(); line++)
    {
        const auto & p = lines[line].points;
        if (p.size() < 2) continue;
        for (std::size_t side = 0; side < 2; side++)
        {
            const Point & e = side == 0 ? p.front() : p.back();
            // the direction to the first point two spacings away, past the
            // short segments a raster's outline has
            std::size_t k = junction_target(p, side, JUNCTION_REACH * lines[line].spacing);
            if (k == 0) k = p.size() - 1;
            const Point & next = side == 0 ? p[k] : p[p.size() - 1 - k];
            all.push_back({line, side, e, std::atan2(next.y - e.y, next.x - e.x)});
        }
    }
    std::sort(all.begin(), all.end(),
              [](const End & a, const End & b) { return a.point.x < b.point.x; });
    std::vector<bool> grouped(all.size(), false);
    const double degree = std::numbers::pi / 180.0;
    for (std::size_t first = 0; first < all.size(); first++)
    {
        if (grouped[first]) continue;
        std::vector<End> group{all[first]};
        for (std::size_t k = first + 1;
             k < all.size() && all[k].point.x - all[first].point.x <= tolerance; k++)
            // a line's own other end is no junction, as when it repeats a point
            if (!grouped[k] && all[k].line != all[first].line &&
                std::hypot(all[k].point.x - all[first].point.x,
                           all[k].point.y - all[first].point.y) <= tolerance)
            {
                grouped[k] = true;
                group.push_back(all[k]);
            }
        if (group.size() < 2) continue;
        const Point j = group[0].point;
        const double spacing = lines[group[0].line].spacing;
        for (const End & end : group)
            if (lines[end.line].spacing != spacing)
                throw Error(message("face lines ", group[0].line, " and ", end.line, " meet at (",
                                    j.x, ", ", j.y, ") with different spacings"));
        std::sort(group.begin(), group.end(),
                  [](const End & a, const End & b) { return a.angle < b.angle; });
        const std::size_t n = group.size();
        // the angle from each line to the next, counterclockwise
        std::vector<double> sector(n);
        for (std::size_t i = 0; i < n; i++)
            sector[i] = i + 1 < n ? group[i + 1].angle - group[i].angle
                                  : group[0].angle + 2.0 * std::numbers::pi - group[i].angle;
        const double radius = spacing / std::sqrt(2.0);
        for (std::size_t i = 0; i < n; i++)
        {
            const double narrowest = std::min(sector[i], sector[(i + n - 1) % n]);
            const double angle =
                std::min(JUNCTION_PAIR_ANGLE * degree, narrowest / 2.0 - JUNCTION_MARGIN * degree);
            // a margin for rounding, so lines exactly 50 degrees apart meet
            if (angle < JUNCTION_MINIMUM_PAIR_ANGLE * degree - SAME_ANGLE)
                throw Error(message("face lines meet at (", j.x, ", ", j.y, ") at ",
                                    narrowest / degree, " degrees, but must meet at least ",
                                    2.0 * (JUNCTION_MINIMUM_PAIR_ANGLE + JUNCTION_MARGIN),
                                    " degrees apart"));
            FaceEnd & end = ends[group[i].line][group[i].side];
            end.junction = true;
            end.piece = 2.0 * radius * std::cos(angle);
            end.direction = group[i].angle;
        }
    }
    return ends;
}

// The vertex pairs that put a face line or polygon on Voronoi faces. Each
// segment is cut into pieces no longer than the spacing, and each piece gets a
// pair mirrored across its middle, each as far from both its ends as the
// radius, spacing / sqrt(2), so every piece end is a Voronoi vertex on the
// line. Where the vertices inside a corner would meet or cross, as at a corner
// of 90 degrees or less, the two edges share one; an open line's ends get a
// vertex beyond them, so its faces stop there, unless it ends on a boundary
// edge, where its last piece meets the edge at a right angle and boundary
// gets two vertices on the edge mirrored across it, or at a junction, where its
// first piece is the junction's. Points are dropped until each segment is long
// enough for its corners, and line is set to what is left.
std::vector<Point> face_vertices(const Chain & chain, bool closed, const char * what,
                                 std::size_t item, std::vector<FaceCheck> & checks,
                                 std::vector<Point> & line, const std::array<FaceEnd, 2> & ends,
                                 std::vector<Point> & boundary)
{
    if (!(chain.spacing > 0.0 && std::isfinite(chain.spacing)))
        throw Error(message(what, " ", item, " has a spacing of ", chain.spacing,
                            ", but it must be positive"));
    std::vector<Point> p = chain.points;
    // a polygon closed by repeating its first point, as a shapefile's is
    if (closed && p.size() > 3 && p.front().x == p.back().x && p.front().y == p.back().y)
        p.pop_back();
    // the points added so an end on a boundary edge meets it at a right
    // angle, which are kept
    std::vector<Point> bends;
    // the last of bends are at junctions, and the points dropped there
    std::size_t junction_bends = 0;
    std::size_t junction_dropped = 0;
    const auto bend = [&](const Point & point)
    {
        return std::any_of(bends.begin(), bends.end(), [&](const Point & other)
                           { return other.x == point.x && other.y == point.y; });
    };
    // each end and its neighbor, before a turn is added at the other end
    const std::array<std::pair<Point, Point>, 2> end_points{std::pair{p.front(), p[1]},
                                                            std::pair{p.back(), p[p.size() - 2]}};
    for (std::size_t side = 0; side < 2 && !closed; side++)
    {
        if (!ends[side].on_boundary) continue;
        const auto & [e, next] = end_points[side];
        const double tx = ends[side].b.x - ends[side].a.x, ty = ends[side].b.y - ends[side].a.y;
        const double t = std::hypot(tx, ty);
        // the edge's normal toward the line
        Point normal{-ty / t, tx / t};
        const double toward = (next.x - e.x) * normal.x + (next.y - e.y) * normal.y;
        const double length = std::hypot(next.x - e.x, next.y - e.y);
        if (!(toward > 0.0) && !(toward < 0.0))
            throw Error(message(what, " ", item, " runs along the boundary at its ",
                                side == 0 ? "start" : "end"));
        if (toward < 0.0) normal = {-normal.x, -normal.y};
        if (std::abs(toward) / length > std::cos(STRAIGHT_ANGLE * std::numbers::pi / 180.0))
            continue;
        // the turn's corner needs the next point a spacing from the edge, or
        // it is sharper than a right angle, and room past it
        if (length < 2.0 * chain.spacing || std::abs(toward) < chain.spacing)
            throw Error(message(what, " ", item, "'s segment at its ", side == 0 ? "start" : "end",
                                " on the boundary is ", length, " long and reaches ",
                                std::abs(toward), " from it, but turning square to the boundary ",
                                "needs two spacings (", 2.0 * chain.spacing,
                                ") and one spacing from it (", chain.spacing, ")"));
        const Point corner{e.x + chain.spacing * normal.x, e.y + chain.spacing * normal.y};
        bends.push_back(corner);
        p.insert(side == 0 ? p.begin() + 1 : p.end() - 1, corner);
    }
    // an end at a junction gets a point the junction's piece from it, aimed
    // at the line's first point two spacings away; both are found before
    // either end changes the points
    std::array<std::size_t, 2> target{0, p.size() - 1};
    for (std::size_t side = 0; side < 2 && !closed; side++)
    {
        if (!ends[side].junction) continue;
        const std::size_t k = junction_target(p, side, JUNCTION_REACH * chain.spacing);
        if (k == 0)
            throw Error(message(what, " ", item, " meets other face lines at its ",
                                side == 0 ? "start" : "end", " but reaches no point ",
                                JUNCTION_REACH * chain.spacing, " from it"));
        target[side] = side == 0 ? k : p.size() - 1 - k;
        // a boundary end's turn is kept, so it cannot be dropped
        const std::size_t from = side == 0 ? 1 : target[side] + 1;
        const std::size_t to = side == 0 ? target[side] : p.size() - 1;
        for (std::size_t i = from; i < to; i++)
            if (bend(p[i]))
                throw Error(message(what, " ", item, "'s turn to the boundary is within ",
                                    JUNCTION_REACH * chain.spacing, " of its junction at its ",
                                    side == 0 ? "start" : "end"));
        // the junction's angles are from the given line, so a turn to the
        // boundary must not change its direction there
        const Point & e = side == 0 ? p.front() : p.back();
        const Point & t = p[target[side]];
        const double turn = std::remainder(std::atan2(t.y - e.y, t.x - e.x) - ends[side].direction,
                                           2.0 * std::numbers::pi);
        if (std::abs(turn) > SAME_ANGLE)
            throw Error(message(what, " ", item,
                                "'s turn to the boundary changes its direction "
                                "at its junction at its ",
                                side == 0 ? "start" : "end",
                                "; end it farther from the junction or square to the boundary"));
    }
    // a line short enough that its targets cross runs straight between its
    // junctions, if it is longer than their pieces
    if (!closed && ends[0].junction && ends[1].junction && target[0] > target[1])
    {
        const double length = std::hypot(p.back().x - p.front().x, p.back().y - p.front().y);
        if (length < ends[0].piece + ends[1].piece + 0.5 * chain.spacing)
            throw Error(message(what, " ", item, " meets other face lines at both ends but is ",
                                length, " long; it needs ",
                                ends[0].piece + ends[1].piece + 0.5 * chain.spacing));
        junction_dropped += p.size() - 2;
        p = {p.front(), p.back()};
        target = {1, 0};
    }
    // the points nearer a junction are dropped, the end's first, so its
    // first piece runs straight
    if (!closed && ends[1].junction && target[1] + 2 < p.size())
    {
        junction_dropped += p.size() - 2 - target[1];
        p.erase(p.begin() + static_cast<std::ptrdiff_t>(target[1]) + 1, p.end() - 1);
    }
    if (!closed && ends[0].junction && target[0] > 1)
    {
        junction_dropped += target[0] - 1;
        p.erase(p.begin() + 1, p.begin() + static_cast<std::ptrdiff_t>(target[0]));
    }
    for (std::size_t side = 0; side < 2 && !closed; side++)
    {
        if (!ends[side].junction) continue;
        const Point e = side == 0 ? p.front() : p.back();
        const Point next = side == 0 ? p[1] : p[p.size() - 2];
        const double length = std::hypot(next.x - e.x, next.y - e.y);
        const double piece = ends[side].piece;
        const Point corner{e.x + piece * (next.x - e.x) / length,
                           e.y + piece * (next.y - e.y) / length};
        bends.push_back(corner);
        junction_bends++;
        p.insert(side == 0 ? p.begin() + 1 : p.end() - 1, corner);
    }
    // points where the line goes on straight, as a straight fault digitized
    // finely has, so its pieces are cut from the whole straight run
    for (std::size_t i = closed ? 0 : 1;
         p.size() > (closed ? 3u : 2u) && i < (closed ? p.size() : p.size() - 1);)
    {
        const std::size_t m = p.size();
        const Point & a = p[(i + m - 1) % m];
        const Point & c = p[i];
        const Point & b = p[(i + 1) % m];
        if (!bend(c) && straight(a, c, b))
            p.erase(p.begin() + static_cast<std::ptrdiff_t>(i));
        else
            i++;
    }
    std::size_t n = p.size();
    const double radius = chain.spacing / std::sqrt(2.0);
    const auto unit = [&](const Point & from, const Point & to)
    {
        const double length = std::hypot(to.x - from.x, to.y - from.y);
        if (length == 0.0) throw Error(message(what, " ", item, " repeats a point"));
        return Point{(to.x - from.x) / length, (to.y - from.y) / length};
    };
    // g mirrored across the line through a along unit u
    const auto mirror = [](const Point & g, const Point & a, const Point & u)
    {
        const double along = (g.x - a.x) * u.x + (g.y - a.y) * u.y;
        return Point{2.0 * (a.x + along * u.x) - g.x, 2.0 * (a.y + along * u.y) - g.y};
    };
    // the half-length of a piece of segment k, and the angle from the segment
    // of its pair's vertices, which sit on the radius around its ends
    const auto half_piece = [&](std::size_t k)
    {
        const Point & a = p[k];
        const Point & b = p[(k + 1) % n];
        const double length = std::hypot(b.x - a.x, b.y - a.y);
        return length / (2.0 * std::ceil(length / chain.spacing - SAME_FRACTION));
    };
    const auto pair_angle = [&](std::size_t k)
    { return std::acos(std::min(1.0, half_piece(k) / radius)); };
    // at each corner whose inside vertices would meet or cross, the shared
    // vertex and the length of the first piece on either side
    std::vector<bool> sharp;
    std::vector<Point> shared;
    std::vector<double> first;
    // a corner sharper than the minimum is an error in the given line, and
    // in the simplified line the point to drop next
    std::optional<std::size_t> too_sharp;
    const auto find_corners = [&](bool given)
    {
        n = p.size();
        too_sharp.reset();
        sharp.assign(n, false);
        shared.assign(n, Point{});
        first.assign(n, 0.0);
        for (std::size_t i = closed ? 0 : 1; i < (closed ? n : n - 1); i++)
        {
            const Point & c = p[i];
            const Point u1 = unit(c, p[(i + n - 1) % n]);
            const Point u2 = unit(c, p[(i + 1) % n]);
            const double cosine = std::clamp(u1.x * u2.x + u1.y * u2.y, -1.0, 1.0);
            const double angle = std::acos(cosine);
            if (angle < FACE_MINIMUM_ANGLE * std::numbers::pi / 180.0 && !given)
            {
                too_sharp = i;
                return;
            }
            if (angle < FACE_MINIMUM_ANGLE * std::numbers::pi / 180.0)
                throw Error(message(what, " ", item, "'s corner at point ", i, " is ",
                                    angle * 180.0 / std::numbers::pi,
                                    " degrees, but it must be at least ", FACE_MINIMUM_ANGLE));
            const bool cross = pair_angle((i + n - 1) % n) + pair_angle(i) >
                               angle - FACE_CROSS_MARGIN * std::numbers::pi / 180.0;
            // a nearly straight corner has no vertex inside it to share
            if ((angle > std::numbers::pi / 2.0 + SAME_ANGLE && !cross) ||
                angle > SHARED_MAXIMUM_ANGLE * std::numbers::pi / 180.0)
                continue;
            const double bx = u1.x + u2.x, by = u1.y + u2.y;
            const double b = std::hypot(bx, by);
            sharp[i] = true;
            shared[i] = {c.x + radius * bx / b, c.y + radius * by / b};
            first[i] = 2.0 * radius * std::cos(angle / 2.0);
        }
    };
    // the room left on segment k between the pieces of its corners
    const auto room = [&](std::size_t k)
    {
        const Point & a = p[k];
        const Point & b = p[(k + 1) % n];
        const double length = std::hypot(b.x - a.x, b.y - a.y);
        return length - (sharp[k] ? first[k] : 0.0) -
               (sharp[(k + 1) % n] ? first[(k + 1) % n] : 0.0) + SAME_FRACTION * length;
    };
    // the distance of point i from the segment between its neighbors
    const auto offset = [&](std::size_t i)
    { return distance_to(p[i], {p[(i + n - 1) % n], p[(i + 1) % n]}, false); };
    find_corners(true);
    bool dropped = false;
    for (std::size_t k = 0; k < (closed ? n : n - 1);)
    {
        if (room(k) >= 0.0)
        {
            k++;
            continue;
        }
        // drop the end of the short segment nearer the line without it; an
        // open line keeps its ends, and a polygon three points
        const std::size_t i0 = k, i1 = (k + 1) % n;
        const bool can0 = (closed ? n > 3 : i0 > 0) && !bend(p[i0]);
        const bool can1 = (closed ? n > 3 : i1 < n - 1) && !bend(p[i1]);
        if (!can0 && !can1) break;
        const std::size_t drop = !can1 || (can0 && offset(i0) < offset(i1)) ? i0 : i1;
        p.erase(p.begin() + static_cast<std::ptrdiff_t>(drop));
        dropped = true;
        find_corners(false);
        // a corner the drop made too sharp is dropped too
        while (too_sharp && (closed ? n > 3 : true))
        {
            p.erase(p.begin() + static_cast<std::ptrdiff_t>(*too_sharp));
            find_corners(false);
        }
        if (too_sharp)
            throw Error(message(what, " ", item,
                                " cannot be simplified to three points with corners of at least ",
                                FACE_MINIMUM_ANGLE, " degrees"));
        k = 0;
    }
    // the given points, less a polygon's closing repeat
    std::size_t given = chain.points.size();
    if (closed && given > 3 && chain.points.front().x == chain.points.back().x &&
        chain.points.front().y == chain.points.back().y)
        given--;
    if (dropped || junction_dropped > 0)
    {
        double farthest = 0.0;
        for (const Point & point : chain.points)
            farthest = std::max(farthest, distance_to(point, p, closed));
        warn(what, " ", item, " is simplified from ", given, " to ", p.size() - junction_bends,
             " points so each segment has room for its corners and junctions, "
             "and its faces are up to ",
             farthest, " from the given line");
    }
    std::vector<Point> vertices;
    const std::size_t segments = closed ? n : n - 1;
    double total = 0.0;
    for (std::size_t k = 0; k < segments; k++)
    {
        total += std::ceil(std::hypot(p[(k + 1) % n].x - p[k].x, p[(k + 1) % n].y - p[k].y) /
                           chain.spacing);
        if (2.0 * total > MAX_INPUT_COUNT)
            throw Error(
                message(what, " ", item, "'s spacing ", chain.spacing, " adds too many points"));
    }
    for (std::size_t k = 0; k < segments; k++)
    {
        const std::size_t i0 = k, i1 = (k + 1) % n;
        const Point & a = p[i0];
        const Point u = unit(a, p[i1]);
        const double length = std::hypot(p[i1].x - a.x, p[i1].y - a.y);
        const double start = sharp[i0] ? first[i0] : 0.0;
        const double end = sharp[i1] ? first[i1] : 0.0;
        const double middle = length - start - end;
        if (middle < -SAME_FRACTION * length)
            throw Error(message(what, " ", item, "'s segment ", k,
                                " is too short for the corners at its ends"));
        const auto at = [&](double along) { return Point{a.x + along * u.x, a.y + along * u.y}; };
        // the corner pieces' middles, which their shared vertex is nearest
        const auto corner_check = [&](double from, double piece)
        {
            checks.push_back(
                {at(from + piece / 2.0), std::sqrt(radius * radius - piece * piece / 4.0)});
            checks.push_back({at(from + piece), radius});
        };
        checks.push_back({a, radius});
        if (sharp[i0])
        {
            vertices.insert(vertices.end(), {shared[i0], mirror(shared[i0], a, u)});
            corner_check(0.0, start);
        }
        if (sharp[i1]) corner_check(length - end, end);
        const bool at_junction =
            !closed && ((k == 0 && ends[0].junction) || (k == segments - 1 && ends[1].junction));
        const int pieces = at_junction ? 1
                           : middle > SAME_FRACTION * length
                               ? static_cast<int>(std::ceil(middle / chain.spacing - SAME_FRACTION))
                               : 0;
        for (int piece = 0; piece < pieces; piece++)
        {
            const double half = middle / pieces / 2.0;
            const double along = start + (2 * piece + 1) * half;
            const double height = std::sqrt(radius * radius - half * half);
            const Point m = at(along);
            vertices.insert(vertices.end(), {{m.x - height * u.y, m.y + height * u.x},
                                             {m.x + height * u.y, m.y - height * u.x}});
            checks.push_back({m, height});
            checks.push_back({at(along + half), radius});
        }
        if (sharp[i1]) vertices.push_back(mirror(shared[i1], a, u));
    }
    if (!closed)
        for (std::size_t side = 0; side < 2; side++)
        {
            const Point & e = side == 0 ? p[0] : p[n - 1];
            const Point & f = side == 0 ? p[1] : p[n - 2];
            if (ends[side].junction)
            {
                checks.push_back({e, radius});
                continue;
            }
            if (!ends[side].on_boundary)
            {
                const Point u = unit(f, e);
                vertices.push_back({e.x + radius * u.x, e.y + radius * u.y});
                checks.push_back({e, radius});
                continue;
            }
            // the last piece's length, from its pair, the two vertices nearest
            // the end
            std::vector<Point> nearest = vertices;
            std::partial_sort(
                nearest.begin(), nearest.begin() + 2, nearest.end(),
                [&](const Point & a, const Point & b)
                { return std::hypot(a.x - e.x, a.y - e.y) < std::hypot(b.x - e.x, b.y - e.y); });
            const double piece = 2.0 * std::hypot(0.5 * (nearest[0].x + nearest[1].x) - e.x,
                                                  0.5 * (nearest[0].y + nearest[1].y) - e.y);
            // the boundary vertices' distance from the end: farther than the
            // last piece's middle allows, and nearer than its pair, so the
            // edge between them is not split
            const double gap =
                0.5 * (std::sqrt(std::max(radius * radius - piece * piece / 2.0, 0.0)) + radius);
            const Point u = unit(ends[side].a, ends[side].b);
            for (const double sign : {-1.0, 1.0})
                boundary.push_back({e.x + sign * gap * u.x, e.y + sign * gap * u.y});
            // the pieces end at the end within rounding, which can leave
            // their last end a little off it
            for (FaceCheck & check : checks)
                if (std::hypot(check.point.x - e.x, check.point.y - e.y) <= SAME_FRACTION * radius)
                    check.radius = gap;
            checks.push_back({e, gap});
        }
    for (std::size_t k = 0; k + junction_bends < bends.size(); k++)
    {
        const Point & corner = bends[k];
        warn(what, " ", item,
             " turns to meet the boundary at a right angle, so its faces are up to ",
             distance_to(corner, chain.points, false), " from the given line");
    }
    line = p;
    return vertices;
}

// The first point where segments of two closed chains cross, other than where
// they only touch, that accept() takes; empty if there is none.
std::optional<Point>
crossing(const std::vector<Point> & first, const std::vector<Point> & second,
         const std::function<bool(const Point &, const Point &, const Point &)> & accept)
{
    // the segments of both chains, by their lowest x, swept left to right
    struct Segment
    {
        Point a, b;
        bool second;
    };
    std::vector<Segment> segments;
    for (const auto * chain : {&first, &second})
        for (std::size_t index = 0; index < chain->size(); index++)
            segments.push_back(
                {(*chain)[index], (*chain)[(index + 1) % chain->size()], chain == &second});
    for (Segment & segment : segments)
        if (segment.b.x < segment.a.x) std::swap(segment.a, segment.b);
    std::sort(segments.begin(), segments.end(),
              [](const Segment & a, const Segment & b) { return a.a.x < b.a.x; });
    const auto side = [](const Point & a, const Point & b, const Point & c)
    {
        const double twice = cross(a, b, c);
        return (twice > 0.0) - (twice < 0.0);
    };
    for (std::size_t one = 0; one < segments.size(); one++)
        for (std::size_t two = one + 1;
             two < segments.size() && segments[two].a.x <= segments[one].b.x; two++)
        {
            const Segment & s = segments[one];
            const Segment & t = segments[two];
            if (s.second == t.second) continue;
            const int sa = side(t.a, t.b, s.a), sb = side(t.a, t.b, s.b);
            const int ta = side(s.a, s.b, t.a), tb = side(s.a, s.b, t.b);
            if (sa * sb >= 0 || ta * tb >= 0) continue;
            const double dx = s.b.x - s.a.x, dy = s.b.y - s.a.y;
            const double ex = t.b.x - t.a.x, ey = t.b.y - t.a.y;
            const double f = ((t.a.x - s.a.x) * ey - (t.a.y - s.a.y) * ex) / (dx * ey - dy * ex);
            const Point point{s.a.x + f * dx, s.a.y + f * dy};
            const Segment & other = s.second ? s : t;
            if (accept(point, other.a, other.b)) return point;
        }
    return std::nullopt;
}

// Warn of each hole polygon that crosses the model boundary or another hole
// polygon, or lies inside another; returns those inside another.
std::vector<bool> warn_holes(const Geometry & geometry, double tolerance)
{
    const auto near = [](const Point & point)
    {
        std::ostringstream text;
        text << std::setprecision(12) << "(" << point.x << ", " << point.y << ")";
        return text.str();
    };
    const auto in_polygons = [&](const Point & point)
    {
        return std::any_of(geometry.polygons.begin(), geometry.polygons.end(),
                           [&](const Chain & polygon) { return inside(point, polygon.points); });
    };
    // a crossing on the boundary, not on an edge between two polygons, has
    // the polygons on one side only
    const auto on_boundary = [&](const Point & point, const Point & a, const Point & b)
    {
        // a millionth of the edge to each side
        const double nx = 1e-6 * (a.y - b.y), ny = 1e-6 * (b.x - a.x);
        return in_polygons({point.x + nx, point.y + ny}) !=
               in_polygons({point.x - nx, point.y - ny});
    };
    const auto in_domain = [&](const Point & point, const Point &, const Point &)
    { return in_polygons(point); };
    // the chains' extents overlap
    const auto overlap = [](const std::vector<Point> & first, const std::vector<Point> & second)
    {
        const auto [low_one, high_one] = bounds(first);
        const auto [low_two, high_two] = bounds(second);
        return low_one.x <= high_two.x && low_two.x <= high_one.x && low_one.y <= high_two.y &&
               low_two.y <= high_one.y;
    };
    // the middles of a chain's edges, which tell where it goes when it only
    // touches another chain at vertices
    const auto middles = [](const std::vector<Point> & chain)
    {
        std::vector<Point> result;
        for (std::size_t index = 0; index < chain.size(); index++)
        {
            const Point & a = chain[index];
            const Point & b = chain[(index + 1) % chain.size()];
            result.push_back(midpoint(a, b));
        }
        return result;
    };
    // the vertex between an edge whose middle is in and one whose middle is
    // out, of a chain that meets another only at vertices
    const auto straddle = [](const std::vector<Point> & chain, const std::vector<Point> & middle,
                             const std::function<int(const Point &)> & where)
    {
        std::optional<Point> result;
        for (std::size_t index = 0; index < chain.size() && !result; index++)
        {
            const int before = where(middle[(index + chain.size() - 1) % chain.size()]);
            const int after = where(middle[index]);
            if (before >= 0 && after >= 0 && before != after) result = chain[index];
        }
        return result;
    };
    const auto & holes = geometry.hole_polygons;
    std::vector<bool> nested(holes.size(), false);
    for (std::size_t hole = 0; hole < holes.size(); hole++)
    {
        const auto & points = holes[hole].points;
        const auto middle = middles(points);
        for (std::size_t polygon = 0; polygon < geometry.polygons.size(); polygon++)
        {
            const auto & edge = geometry.polygons[polygon].points;
            if (!overlap(points, edge)) continue;
            auto point = crossing(points, edge, on_boundary);
            if (!point)
                // in this polygon, outside every polygon, or neither, as on
                // its edge or in another polygon
                point = straddle(points, middle,
                                 [&](const Point & at)
                                 {
                                     if (distance_to(at, edge, true) <= tolerance) return -1;
                                     return inside(at, edge) ? 1 : in_polygons(at) ? -1 : 0;
                                 });
            if (point)
            {
                warn("hole polygon ", hole, " crosses the edge of polygon ", polygon, " near ",
                     near(*point), ", so its marker marks part of the model boundary");
                break;
            }
        }
        for (std::size_t other = 0; other < holes.size(); other++)
        {
            if (other == hole || !overlap(points, holes[other].points)) continue;
            const auto & around = holes[other].points;
            if (other > hole)
            {
                auto point = crossing(points, around, in_domain);
                if (!point)
                {
                    point = straddle(points, middle,
                                     [&](const Point & at)
                                     {
                                         if (distance_to(at, around, true) <= tolerance) return -1;
                                         return inside(at, around) ? 1 : 0;
                                     });
                    if (point && !in_polygons(*point)) point.reset();
                }
                if (point)
                {
                    warn("hole polygons ", hole, " and ", other, " cross near ", near(*point));
                    continue;
                }
            }
            // every middle inside or on the other hole, and one inside it
            const auto on = [&](const Point & at)
            { return distance_to(at, around, true) <= tolerance; };
            if (!nested[hole] &&
                std::all_of(middle.begin(), middle.end(),
                            [&](const Point & at) { return on(at) || inside(at, around); }) &&
                !std::all_of(middle.begin(), middle.end(), on) &&
                std::any_of(middle.begin(), middle.end(), in_polygons) &&
                !crossing(points, around, in_domain))
            {
                warn("hole polygon ", hole, " is inside hole polygon ", other);
                nested[hole] = true;
            }
        }
    }
    // a polygon inside a hole polygon is in no part of the domain
    for (std::size_t polygon = 0; polygon < geometry.polygons.size(); polygon++)
    {
        const auto & points = geometry.polygons[polygon].points;
        const auto middle = middles(points);
        for (std::size_t hole = 0; hole < holes.size(); hole++)
        {
            const auto & around = holes[hole].points;
            if (!overlap(points, around)) continue;
            const auto on = [&](const Point & at)
            { return distance_to(at, around, true) <= tolerance; };
            const auto within = [&](const Point & at) { return on(at) || inside(at, around); };
            if (std::all_of(middle.begin(), middle.end(), within) &&
                std::all_of(points.begin(), points.end(), within) &&
                !std::all_of(middle.begin(), middle.end(), on) &&
                !crossing(points, around,
                          [](const Point &, const Point &, const Point &) { return true; }))
            {
                warn("polygon ", polygon, " is inside hole polygon ", hole,
                     ", and is left out of the mesh");
                break;
            }
        }
    }
    return nested;
}

// Warn of each line, hole polygon, ring, and point the mesh has no part of,
// as one outside the polygons or inside a hole.
void warn_outside(const Geometry & geometry, const std::vector<std::vector<Point>> & circles,
                  const Mesh & mesh, double tolerance, const std::vector<bool> & nested)
{
    // the mesh's vertices and segment middles, by x
    std::vector<Point> vertices = mesh.vertices;
    std::vector<Point> middles;
    for (const auto & segment : mesh.segments)
    {
        const Point & a = mesh.vertices[segment[0]];
        const Point & b = mesh.vertices[segment[1]];
        middles.push_back(midpoint(a, b));
    }
    const auto by_x = [](const Point & a, const Point & b) { return a.x < b.x; };
    std::sort(vertices.begin(), vertices.end(), by_x);
    std::sort(middles.begin(), middles.end(), by_x);
    // twice the merge tolerance, since merging moves a vertex up to it
    const double reach = 2.0 * tolerance;
    // whether a point of the sorted list within the chain's extent is on it
    const auto meets =
        [&](const std::vector<Point> & sorted, const std::vector<Point> & chain, bool closed)
    {
        const auto [low, high] = bounds(chain);
        auto it = std::lower_bound(sorted.begin(), sorted.end(), Point{low.x - reach, 0.0}, by_x);
        for (; it != sorted.end() && it->x <= high.x + reach; ++it)
        {
            if (it->y < low.y - reach || it->y > high.y + reach) continue;
            if (chain.size() == 1 ? std::hypot(it->x - chain[0].x, it->y - chain[0].y) <= reach
                                  : distance_to(*it, chain, closed) <= reach)
                return true;
        }
        return false;
    };
    const auto warn_chain = [&](const char * what, std::size_t item, const Point & point)
    {
        std::ostringstream near;
        near << std::setprecision(12) << "(" << point.x << ", " << point.y << ")";
        warn(what, " ", item, " near ", near.str(),
             " is outside the polygons or inside a hole, and is left out of the mesh");
    };
    // whether a point is a vertex of the mesh
    const auto kept = [&](const Point & point) { return meets(vertices, {point}, false); };
    // a vertex of the chain in the mesh before its segments, which can be many
    const auto chain_meets = [&](const std::vector<Point> & chain, bool closed)
    { return std::any_of(chain.begin(), chain.end(), kept) || meets(middles, chain, closed); };
    for (std::size_t line = 0; line < geometry.lines.size(); line++)
        if (!chain_meets(geometry.lines[line].points, false))
            warn_chain("line", line, geometry.lines[line].points[0]);
    for (std::size_t hole = 0; hole < geometry.hole_polygons.size(); hole++)
        if (!nested[hole] && !chain_meets(geometry.hole_polygons[hole].points, true))
            warn_chain("hole polygon", hole, geometry.hole_polygons[hole].points[0]);
    for (std::size_t ring = 0; ring < circles.size(); ring++)
        // its center is a vertex, and its region seeds the area around it
        if (!kept(geometry.rings[ring].center) && !chain_meets(circles[ring], true))
            warn_chain("ring", ring, geometry.rings[ring].center);
    for (std::size_t point = 0; point < geometry.points.size(); point++)
        if (!kept(geometry.points[point])) warn_chain("point", point, geometry.points[point]);
    // the triangles in square cells by their extents, so a point tests only
    // those near it
    double low_x = HUGE_VAL, low_y = HUGE_VAL, high_x = -HUGE_VAL, high_y = -HUGE_VAL;
    for (const Point & vertex : mesh.vertices)
    {
        low_x = std::min(low_x, vertex.x);
        high_x = std::max(high_x, vertex.x);
        low_y = std::min(low_y, vertex.y);
        high_y = std::max(high_y, vertex.y);
    }
    const double size =
        std::max(high_x - low_x, high_y - low_y) /
        std::sqrt(static_cast<double>(std::max<std::size_t>(mesh.triangles.size(), 1)));
    const auto cell_of = [&](double value, double low)
    { return static_cast<std::int64_t>(std::floor((value - low) / size)); };
    std::map<std::pair<std::int64_t, std::int64_t>, std::vector<std::size_t>> cells;
    if (!geometry.regions.empty() && size > 0.0)
        for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        {
            std::vector<Point> corners;
            for (const int corner : mesh.triangles[triangle])
                corners.push_back(mesh.vertices[corner]);
            const auto [low, high] = bounds(corners);
            for (std::int64_t cx = cell_of(low.x, low_x); cx <= cell_of(high.x, low_x); cx++)
                for (std::int64_t cy = cell_of(low.y, low_y); cy <= cell_of(high.y, low_y); cy++)
                    cells[{cx, cy}].push_back(triangle);
        }
    const auto in_mesh = [&](const Point & point)
    {
        if (!(size > 0.0) ||
            !(point.x >= low_x && point.x <= high_x && point.y >= low_y && point.y <= high_y))
            return false;
        const auto found = cells.find({cell_of(point.x, low_x), cell_of(point.y, low_y)});
        if (found == cells.end()) return false;
        for (const std::size_t triangle : found->second)
        {
            const auto & corners = mesh.triangles[triangle];
            bool in = true;
            for (int k = 0; k < 3 && in; k++)
            {
                const Point & a = mesh.vertices[corners[k]];
                const Point & b = mesh.vertices[corners[(k + 1) % 3]];
                // within the tolerance of the edge counts as inside
                in = (b.x - a.x) * (point.y - a.y) - (b.y - a.y) * (point.x - a.x) >=
                     -tolerance * std::hypot(b.x - a.x, b.y - a.y);
            }
            if (in) return true;
        }
        return false;
    };
    const auto near = [](const Point & point)
    {
        std::ostringstream text;
        text << std::setprecision(12) << "(" << point.x << ", " << point.y << ")";
        return text.str();
    };
    for (std::size_t region = 0; region < geometry.regions.size(); region++)
        if (!in_mesh(geometry.regions[region].point))
            warn("region ", region, " near ", near(geometry.regions[region].point),
                 " is in no triangle of the mesh, and is ignored");
    for (std::size_t hole = 0; hole < geometry.holes.size(); hole++)
        if (!geometry.polygons.empty() &&
            std::none_of(geometry.polygons.begin(), geometry.polygons.end(),
                         [&](const Chain & polygon)
                         { return inside(geometry.holes[hole], polygon.points); }))
            warn("hole ", hole, " near ", near(geometry.holes[hole]),
                 " is outside the polygons, and is ignored");
}

// Points sorted by x, to visit those within a distance of a point.
class NearPoints
{
public:
    explicit NearPoints(std::vector<Point> points) : by_x(std::move(points))
    {
        std::sort(by_x.begin(), by_x.end(),
                  [](const Point & a, const Point & b) { return a.x < b.x; });
    }

    // call action with the distance to each point within distance of point
    template <class Action> void visit(const Point & point, double distance, Action && action) const
    {
        const auto low = std::lower_bound(by_x.begin(), by_x.end(), point.x - distance,
                                          [](const Point & a, double x) { return a.x < x; });
        for (auto it = low; it != by_x.end() && it->x <= point.x + distance; ++it)
        {
            const double gap = std::hypot(it->x - point.x, it->y - point.y);
            if (gap <= distance) action(gap);
        }
    }

private:
    std::vector<Point> by_x;
};

} // namespace

std::vector<Point> densify(const Chain & chain, bool closed)
{
    std::vector<Point> result;
    const std::size_t count = chain.points.size();
    const std::size_t edge_count = closed ? count : (count > 0 ? count - 1 : 0);
    double total = static_cast<double>(count);
    for (std::size_t edge = 0; edge < edge_count; edge++)
    {
        const Point & first = chain.points[edge];
        const Point & second = chain.points[(edge + 1) % count];
        // computed from the lower end, so an edge given in either direction
        // gets the same points
        const bool reversed = std::pair(second.x, second.y) < std::pair(first.x, first.y);
        const Point & start = reversed ? second : first;
        const Point & end = reversed ? first : second;
        double pieces = 1.0;
        if (chain.spacing > 0.0)
            pieces = std::max(
                1.0, std::ceil(std::hypot(end.x - start.x, end.y - start.y) / chain.spacing));
        total += pieces - 1.0;
        if (total > MAX_INPUT_COUNT)
            throw Error(message("the spacing ", chain.spacing, " adds too many points"));
        result.push_back(first);
        for (double piece = 1.0; piece < pieces; piece++)
        {
            const double fraction = (reversed ? pieces - piece : piece) / pieces;
            result.push_back(
                {start.x + fraction * (end.x - start.x), start.y + fraction * (end.y - start.y)});
        }
    }
    if (!closed && count > 0) result.push_back(chain.points.back());
    return result;
}

Point point_inside(const std::vector<Point> & polygon)
{
    // a horizontal line through the middle of the widest gap between the
    // vertices' y values, which passes through no vertex
    std::vector<double> heights;
    for (const Point & point : polygon) heights.push_back(point.y);
    std::sort(heights.begin(), heights.end());
    double best_gap = 0.0;
    double y = 0.0;
    for (std::size_t index = 0; index + 1 < heights.size(); index++)
    {
        const double gap = heights[index + 1] - heights[index];
        if (gap > best_gap)
        {
            best_gap = gap;
            y = heights[index] + 0.5 * gap;
        }
    }
    if (best_gap == 0.0) throw Error("a hole polygon has no area");

    // the polygon is inside between pairs of crossings; take the middle of
    // the widest
    std::vector<double> crossings;
    for (std::size_t index = 0; index < polygon.size(); index++)
    {
        const Point & start = polygon[index];
        const Point & end = polygon[(index + 1) % polygon.size()];
        if ((start.y < y) != (end.y < y))
            crossings.push_back(start.x + (y - start.y) * (end.x - start.x) / (end.y - start.y));
    }
    std::sort(crossings.begin(), crossings.end());
    double best_width = 0.0;
    double x = 0.0;
    for (std::size_t index = 0; index + 1 < crossings.size(); index += 2)
    {
        const double width = crossings[index + 1] - crossings[index];
        if (width > best_width)
        {
            best_width = width;
            x = crossings[index] + 0.5 * width;
        }
    }
    if (best_width == 0.0) throw Error("a hole polygon has no area");
    return {x, y};
}

Mesh generate_mesh(const Geometry & geometry, const MeshOptions & options)
{
    std::vector<PlacedFaceLine> placed;
    return generate_mesh(geometry, options, placed);
}

Mesh generate_mesh(const Geometry & geometry, const MeshOptions & options,
                   std::vector<PlacedFaceLine> & placed)
{
    if (!(options.maximum_area >= 0.0 && std::isfinite(options.maximum_area)))
        throw Error(message("the maximum area is ", options.maximum_area,
                            ", but it must be finite and at least 0"));
    if (!(options.minimum_angle >= 0.0 && options.minimum_angle <= MAX_MINIMUM_ANGLE))
        throw Error(message("the minimum angle is ", options.minimum_angle,
                            ", but it must be 0 to ", MAX_MINIMUM_ANGLE, " degrees"));
    if (!(options.merge_distance >= 0.0 && std::isfinite(options.merge_distance)))
        throw Error(message("the merge distance is ", options.merge_distance,
                            ", but it must be finite and at least 0"));

    // points closer than a rounding error of the geometry's size, or than the
    // merge distance, are merged, and a point that close to a segment splits
    // it; left to Triangle, a point that near another vertex or segment
    // leaves an edge too short to refine
    double extent = 0.0;
    auto extend = [&](const Point & point)
    {
        if (std::isfinite(point.x) && std::isfinite(point.y))
            extent = std::max({extent, std::abs(point.x), std::abs(point.y)});
    };
    for (const auto * chains : {&geometry.polygons, &geometry.hole_polygons, &geometry.lines})
        for (const Chain & chain : *chains)
            for (const Point & point : chain.points) extend(point);
    for (const Point & point : geometry.points) extend(point);
    for (const Ring & ring : geometry.rings)
        if (std::isfinite(ring.radius))
            extend({std::abs(ring.center.x) + ring.radius, std::abs(ring.center.y) + ring.radius});
    const double tolerance = std::max(options.merge_distance, SPLIT_TOLERANCE * extent);

    Builder builder(tolerance);
    // the point features and ring centers, which improving the mesh keeps in
    // place; Triangle numbers the input vertices first, in order
    std::vector<int> fixed;
    std::vector<Point> holes = geometry.holes;
    std::vector<Region> regions = geometry.regions;
    std::vector<std::vector<Point>> circles;

    // the face lines' and polygons' vertex pairs, which stay in place, found
    // before the polygons are added, since an end on a polygon's edge clears
    // the polygon's points near it
    struct Face
    {
        std::vector<Point> points;
        bool closed;
        double radius;
        const char * what;
        std::size_t item;
        std::vector<FaceCheck> checks;
        std::vector<Point> vertices;
        Point low, high;
        std::vector<Point> boundary;
        std::vector<Point> ends;
        std::vector<std::size_t> end_polygons;
    };
    std::vector<Face> faces;
    for (std::size_t polygon = 0; polygon < geometry.polygons.size(); polygon++)
        check_chain(geometry.polygons[polygon], 3, "polygon", polygon);
    // the face lines are checked before their ends are compared
    for (std::size_t line = 0; line < geometry.face_lines.size(); line++)
        check_chain(geometry.face_lines[line], 2, "face line", line);
    const auto junctions = junction_ends(geometry.face_lines, tolerance);
    for (const auto & [chains, closed, what] :
         {std::tuple{&geometry.face_lines, false, "face line"},
          std::tuple{&geometry.face_polygons, true, "face polygon"}})
        for (std::size_t item = 0; item < chains->size(); item++)
        {
            const Chain & chain = (*chains)[item];
            check_chain(chain, closed ? 3 : 2, what, item);
            // the polygon edge each end of an open line is on, if any
            std::array<FaceEnd, 2> ends;
            if (!closed) ends = junctions[item];
            std::vector<Point> on_boundary;
            std::vector<std::size_t> end_polygons;
            for (std::size_t side = 0; side < 2 && !closed; side++)
            {
                const Point & e = side == 0 ? chain.points.front() : chain.points.back();
                const Point & next =
                    side == 0 ? chain.points[1] : chain.points[chain.points.size() - 2];
                for (std::size_t polygon = 0; polygon < geometry.polygons.size(); polygon++)
                {
                    const auto & points = geometry.polygons[polygon].points;
                    bool found = false;
                    for (std::size_t k = 0; k < points.size() && !found; k++)
                    {
                        const Point & a = points[k];
                        const Point & b = points[(k + 1) % points.size()];
                        if (distance_to(e, {a, b}, false) > tolerance) continue;
                        // on the domain's outer edge: just past it, away from
                        // the line, is outside every polygon
                        double nx = a.y - b.y, ny = b.x - a.x;
                        if (nx * (next.x - e.x) + ny * (next.y - e.y) > 0.0)
                        {
                            nx = -nx;
                            ny = -ny;
                        }
                        const Point past{e.x + 1e-6 * nx, e.y + 1e-6 * ny};
                        if (std::any_of(geometry.polygons.begin(), geometry.polygons.end(),
                                        [&](const Chain & other)
                                        { return inside(past, other.points); }))
                            continue;
                        if (ends[side].junction)
                            throw Error(message(what, " ", item,
                                                " meets other face lines on "
                                                "the boundary at its ",
                                                side == 0 ? "start" : "end"));
                        // another polygon may share the edge, and its points
                        // near the end are cleared too
                        if (!ends[side].on_boundary) ends[side] = {true, a, b};
                        on_boundary.push_back(e);
                        end_polygons.push_back(polygon);
                        found = true;
                    }
                }
            }
            std::vector<FaceCheck> checks;
            std::vector<Point> line, boundary;
            const std::vector<Point> vertices =
                face_vertices(chain, closed, what, item, checks, line, ends, boundary);
            const auto [low, high] = bounds(line);
            faces.push_back({line, closed, chain.spacing / std::sqrt(2.0), what, item, checks,
                             vertices, low, high, boundary, on_boundary, end_polygons});
        }
    placed.clear();
    for (std::size_t line = 0; line < geometry.face_lines.size(); line++)
        placed.push_back({faces[line].points, faces[line].radius});
    // a divide's faces have their vertices in the polygons and points, so
    // only the clearance and the checks at its corners are added
    for (std::size_t item = 0; item < geometry.divide_faces.size(); item++)
    {
        const DivideFaces & divide = geometry.divide_faces[item];
        check_chain({divide.line}, 2, "divide face", item);
        if (!(divide.radius > 0.0 && std::isfinite(divide.radius)))
            throw Error(message("divide face ", item, " has a radius of ", divide.radius,
                                ", but it must be positive"));
        if (divide.corner_radii.size() != divide.corners.size())
            throw Error(message("divide face ", item, " has ", divide.corners.size(),
                                " corners but ", divide.corner_radii.size(), " corner radii"));
        std::vector<FaceCheck> checks;
        for (std::size_t corner = 0; corner < divide.corners.size(); corner++)
        {
            check_finite(divide.corners[corner], "divide face", item);
            if (!(divide.corner_radii[corner] > 0.0 && std::isfinite(divide.corner_radii[corner])))
                throw Error(message("divide face ", item, " has a corner radius of ",
                                    divide.corner_radii[corner], ", but it must be positive"));
            checks.push_back({divide.corners[corner], divide.corner_radii[corner]});
        }
        const auto [low, high] = bounds(divide.line);
        faces.push_back({divide.line,
                         false,
                         divide.radius,
                         "divide face",
                         item,
                         checks,
                         {},
                         low,
                         high,
                         {},
                         {},
                         {}});
    }
    // the polygons and holes with their points merged, which the patches of
    // triangles are tested against
    std::vector<std::vector<Point>> meshed_polygons, meshed_holes;
    for (std::size_t polygon = 0; polygon < geometry.polygons.size(); polygon++)
    {
        const Chain & chain = geometry.polygons[polygon];
        // a face line's end on its edge clears its points near the end;
        // its corners cannot be moved
        std::vector<Point> points = densify(chain, true);
        for (const Face & face : faces)
            for (std::size_t index = 0; index < face.ends.size(); index++)
            {
                if (face.end_polygons[index] != polygon) continue;
                const Point & end = face.ends[index];
                const double clear = FACE_CLEARANCE * face.radius;
                // without the closing point a shapefile's polygon repeats
                std::vector<Point> corners = chain.points;
                if (corners.size() > 3 && corners.front().x == corners.back().x &&
                    corners.front().y == corners.back().y)
                    corners.pop_back();
                for (std::size_t k = 0; k < corners.size(); k++)
                {
                    const std::size_t m = corners.size();
                    const Point & corner = corners[k];
                    const Point & before = corners[(k + m - 1) % m];
                    const Point & after = corners[(k + 1) % m];
                    // a point where the edge goes on straight is not a corner
                    if (straight(before, corner, after)) continue;
                    if (std::hypot(corner.x - end.x, corner.y - end.y) < clear)
                        throw Error(message(face.what, " ", face.item, " ends on polygon ", polygon,
                                            " within ", clear, " of its corner (", corner.x, ", ",
                                            corner.y, "); end it farther from the corner"));
                }
                std::erase_if(points, [&](const Point & point)
                              { return std::hypot(point.x - end.x, point.y - end.y) < clear; });
            }
        meshed_polygons.push_back(builder.add_chain(points, true, chain.marker));
    }
    for (std::size_t polygon = 0; polygon < geometry.hole_polygons.size(); polygon++)
    {
        const Chain & chain = geometry.hole_polygons[polygon];
        check_chain(chain, 3, "hole polygon", polygon);
        meshed_holes.push_back(builder.add_chain(densify(chain, true), true, chain.marker));
        try
        {
            holes.push_back(point_inside(chain.points));
        }
        catch (const Error &)
        {
            throw Error(message("hole polygon ", polygon, " has no area"));
        }
    }
    for (std::size_t line = 0; line < geometry.lines.size(); line++)
    {
        const Chain & chain = geometry.lines[line];
        check_chain(chain, 2, "line", line);
        builder.add_chain(densify(chain, false), false, chain.marker);
    }
    for (std::size_t ring = 0; ring < geometry.rings.size(); ring++)
    {
        const Ring & item = geometry.rings[ring];
        check_finite(item.center, "ring", ring);
        if (!(item.radius > 0.0 && std::isfinite(item.radius)))
            throw Error(message("ring ", ring, " has a radius of ", item.radius,
                                ", but it must be positive"));
        if (!std::isfinite(item.attribute) || !std::isfinite(item.area_limit))
            throw Error(message("ring ", ring, " has an attribute or area that is not finite"));
        if (item.point_count < 3 || item.point_count > MAX_INPUT_COUNT)
            throw Error(message("ring ", ring, " has ", item.point_count, " points, but 3 to ",
                                MAX_INPUT_COUNT, " are needed"));
        // the distance between the circle's points, and from them to the
        // center, must survive merging
        const double chord = 2.0 * item.radius * std::sin(std::numbers::pi / item.point_count);
        if (std::min(chord, item.radius) < tolerance)
            throw Error(message("ring ", ring, "'s points are closer than the merge tolerance ",
                                tolerance));
        std::vector<Point> circle;
        for (int point = 0; point < item.point_count; point++)
        {
            const double angle = 2.0 * std::numbers::pi * point / item.point_count;
            circle.push_back({item.center.x + item.radius * std::cos(angle),
                              item.center.y + item.radius * std::sin(angle)});
        }
        builder.add_chain(circle, true, item.marker);
        circles.push_back(circle);
        fixed.push_back(builder.add_vertex(item.center));
        // the region's points are the center and points at fractions of the
        // inscribed radius in each sector, those inside the domain, so the
        // region fills the ring where the center is on the boundary or a
        // segment crosses the ring
        bool on_boundary = false;
        for (const auto * chains : {&geometry.polygons, &geometry.hole_polygons})
            for (const Chain & chain : *chains)
                on_boundary = on_boundary || distance_to(item.center, chain.points, true) <=
                                                 std::max(tolerance, 1e-9 * item.radius);
        if (!on_boundary) regions.push_back({item.center, item.attribute, item.area_limit});
        const double inscribed = item.radius * std::cos(std::numbers::pi / item.point_count);
        for (int point = 0; point < item.point_count; point++)
            for (const double fraction : {0.25, 0.5, 0.75, 0.95})
            {
                const double angle = 2.0 * std::numbers::pi * (point + 0.5) / item.point_count;
                const Point at{item.center.x + fraction * inscribed * std::cos(angle),
                               item.center.y + fraction * inscribed * std::sin(angle)};
                bool in_domain = geometry.polygons.empty();
                for (const Chain & polygon : geometry.polygons)
                    in_domain = in_domain || inside(at, polygon.points);
                for (const Chain & hole : geometry.hole_polygons)
                    in_domain = in_domain && !inside(at, hole.points);
                if (in_domain) regions.push_back({at, item.attribute, item.area_limit});
            }
    }
    for (std::size_t point = 0; point < geometry.points.size(); point++)
    {
        check_finite(geometry.points[point], "point", point);
        fixed.push_back(builder.add_vertex(geometry.points[point]));
    }
    for (Face & face : faces)
    {
        for (const Point & point : face.vertices) fixed.push_back(builder.add_vertex(point));
        for (const Point & point : face.boundary) fixed.push_back(builder.add_vertex(point));
    }
    for (std::size_t hole = 0; hole < holes.size(); hole++) check_finite(holes[hole], "hole", hole);

    std::vector<double> region_list;
    bool has_region_limits = false;
    for (std::size_t region = 0; region < regions.size(); region++)
    {
        const Region & item = regions[region];
        check_finite(item.point, "region", region);
        if (!std::isfinite(item.attribute) || !std::isfinite(item.area_limit))
            throw Error(message("region ", region, " has an attribute or area that is not finite"));
        // Triangle reads a negative area as no limit
        const double area_limit = item.area_limit > 0.0 ? item.area_limit : -1.0;
        has_region_limits = has_region_limits || item.area_limit > 0.0;
        // the region's number in place of its attribute, so each triangle's
        // region, and with it its area limit, is known after meshing
        region_list.insert(region_list.end(), {item.point.x, item.point.y,
                                               static_cast<double>(region + 1), area_limit});
    }

    builder.split_segments_at_vertices(tolerance);
    builder.warn_near();

    triangulateio input{};
    input.pointlist = builder.vertices().empty() ? nullptr : &builder.vertices()[0].x;
    input.numberofpoints = static_cast<int>(builder.vertices().size());
    input.segmentlist = builder.segments().empty() ? nullptr : builder.segments()[0].data();
    input.segmentmarkerlist = builder.markers().empty() ? nullptr : builder.markers().data();
    input.numberofsegments = static_cast<int>(builder.segments().size());
    input.holelist = holes.empty() ? nullptr : &holes[0].x;
    input.numberofholes = static_cast<int>(holes.size());
    input.regionlist = region_list.empty() ? nullptr : region_list.data();
    input.numberofregions = static_cast<int>(regions.size());

    // p: segments, z: numbered from 0, n: neighbors, A: region attributes,
    // a: region limits, a<area>: the maximum area, q<angle>: the minimum angle
    std::string switches = "pzn";
    if (!regions.empty()) switches += "A";
    if (has_region_limits) switches += "a";
    if (options.maximum_area > 0.0) switches += "a" + switch_number(options.maximum_area);
    if (options.minimum_angle > 0.0) switches += "q" + switch_number(options.minimum_angle);
    if (options.conforming_delaunay) switches += "D";
    if (!options.boundary_points) switches += "Y";

    // no vertex nearer a piece end or middle than its face's vertices, or
    // the face leaves the line there
    const auto check_faces = [&](const NearPoints & near)
    {
        for (const Face & face : faces)
            for (const FaceCheck & check : face.checks)
            {
                const double limit = check.radius * (1.0 - SAME_FRACTION);
                near.visit(check.point, limit,
                           [&](double gap)
                           {
                               if (gap < limit)
                                   throw Error(message(
                                       face.what, " ", face.item, " leaves the cell faces near (",
                                       check.point.x, ", ", check.point.y, "), where a vertex is ",
                                       gap, " from it, nearer than its own vertices (",
                                       check.radius,
                                       "); keep it at least two spacings from other face "
                                       "features, segments, and points, with corners of at "
                                       "least ",
                                       FACE_MINIMUM_ANGLE, " degrees"));
                           });
            }
    };
    // the face vertices, which are all in the mesh, so a conflict among them
    // fails before meshing
    if (!faces.empty())
    {
        std::vector<Point> face_vertices;
        for (const Face & face : faces)
        {
            face_vertices.insert(face_vertices.end(), face.vertices.begin(), face.vertices.end());
            face_vertices.insert(face_vertices.end(), face.boundary.begin(), face.boundary.end());
        }
        check_faces(NearPoints(std::move(face_vertices)));
    }

    TriangleOutput output;
    run_triangle(switches, input, output);
    Mesh mesh = from_triangulateio(output.get());
    // Triangle numbers the given vertices first, in their order, so the
    // input segments keep their ends' numbers and their direction
    for (int segment = 0; segment < input.numberofsegments; segment++)
        mesh.input_segments.push_back(
            {input.segmentlist[2 * segment], input.segmentlist[2 * segment + 1]});
    std::sort(fixed.begin(), fixed.end());
    fixed.erase(std::unique(fixed.begin(), fixed.end()), fixed.end());
    mesh.fixed_vertices = fixed;

    if (!faces.empty())
    {
        // the vertices Triangle added near a face line or polygon are removed,
        // except on segments, and the rest meshed again without adding any
        std::vector<bool> kept(mesh.vertices.size(), true);
        std::vector<bool> on_segment(mesh.vertices.size(), false);
        for (const auto & segment : mesh.segments)
            for (const int end : segment) on_segment[end] = true;
        for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
        {
            if (std::binary_search(fixed.begin(), fixed.end(), vertex)) continue;
            const Point & point = mesh.vertices[vertex];
            // one Triangle added on a segment near an end on the boundary,
            // such as where it splits the edge between the end's vertices
            if (on_segment[vertex])
            {
                if (vertex < static_cast<std::size_t>(input.numberofpoints)) continue;
                for (const Face & face : faces)
                    for (const Point & end : face.ends)
                        if (std::hypot(point.x - end.x, point.y - end.y) <
                            FACE_CLEARANCE * face.radius)
                            kept[vertex] = false;
                continue;
            }
            for (const Face & face : faces)
            {
                // the feature's extent, widened by the clearance, before the
                // distance to each of its segments
                const double reach = FACE_CLEARANCE * face.radius;
                if (point.x < face.low.x - reach || point.x > face.high.x + reach ||
                    point.y < face.low.y - reach || point.y > face.high.y + reach)
                    continue;
                if (distance_to(point, face.points, face.closed) < reach) kept[vertex] = false;
            }
        }
        std::vector<int> renumbered(mesh.vertices.size(), -1);
        std::vector<Point> vertices;
        for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
            if (kept[vertex])
            {
                renumbered[vertex] = static_cast<int>(vertices.size());
                vertices.push_back(mesh.vertices[vertex]);
            }
        // the segments, with those through a removed vertex joined
        std::vector<std::array<int, 2>> joined = mesh.segments;
        std::vector<int> joined_markers = mesh.segment_markers;
        for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
        {
            if (kept[vertex] || !on_segment[vertex]) continue;
            const int v = static_cast<int>(vertex);
            std::vector<std::size_t> through;
            for (std::size_t k = 0; k < joined.size(); k++)
                if (joined[k][0] == v || joined[k][1] == v) through.push_back(k);
            if (through.size() != 2)
                throw Error("a vertex on a segment near a face line's end could not be removed");
            const auto other = [&](std::size_t k)
            { return joined[k][0] == v ? joined[k][1] : joined[k][0]; };
            joined[through[0]] = {other(through[0]), other(through[1])};
            joined.erase(joined.begin() + static_cast<std::ptrdiff_t>(through[1]));
            joined_markers.erase(joined_markers.begin() + static_cast<std::ptrdiff_t>(through[1]));
        }
        std::vector<std::array<int, 2>> segments;
        for (const auto & segment : joined)
            segments.push_back({renumbered[segment[0]], renumbered[segment[1]]});
        std::vector<int> markers = joined_markers;
        triangulateio again{};
        again.pointlist = vertices.empty() ? nullptr : &vertices[0].x;
        again.numberofpoints = static_cast<int>(vertices.size());
        again.segmentlist = segments.empty() ? nullptr : segments[0].data();
        again.segmentmarkerlist = markers.empty() ? nullptr : markers.data();
        again.numberofsegments = static_cast<int>(segments.size());
        again.holelist = input.holelist;
        again.numberofholes = input.numberofholes;
        again.regionlist = input.regionlist;
        again.numberofregions = input.numberofregions;
        // the same switches without refinement: no area limits or minimum angle
        std::string plain = "pzn";
        if (!regions.empty()) plain += "A";
        if (options.conforming_delaunay) plain += "D";
        if (!options.boundary_points) plain += "Y";
        TriangleOutput second;
        run_triangle(plain, again, second);
        const auto given = mesh.input_segments;
        mesh = from_triangulateio(second.get());
        for (const auto & segment : given)
            if (renumbered[segment[0]] >= 0 && renumbered[segment[1]] >= 0)
                mesh.input_segments.push_back({renumbered[segment[0]], renumbered[segment[1]]});
        std::vector<int> moved;
        for (const int vertex : fixed) moved.push_back(renumbered[vertex]);
        mesh.fixed_vertices = moved;
    }

    // each triangle's attribute and area limit from its region, the smaller
    // of the region's limit and the maximum area, so improving keeps them
    const bool has_limits = has_region_limits || options.maximum_area > 0.0;
    if (has_limits) mesh.triangle_area_limits.assign(mesh.triangles.size(), options.maximum_area);
    if (!regions.empty())
        for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        {
            // 0 outside every region
            const int number = static_cast<int>(mesh.triangle_attributes[triangle]) - 1;
            const Region * region = number >= 0 ? &regions[number] : nullptr;
            mesh.triangle_attributes[triangle] = region ? region->attribute : 0.0;
            if (region && region->area_limit > 0.0 &&
                (options.maximum_area <= 0.0 || region->area_limit < options.maximum_area))
                mesh.triangle_area_limits[triangle] = region->area_limit;
        }

    // Triangle's removal of a hole stops at any segment, and a line or ring
    // that leaves the polygons encloses area outside them, so remove the
    // triangles inside a hole polygon or outside every polygon
    std::vector<bool> keep(mesh.triangles.size(), true);
    bool removes = false;
    // the polygons' edges are segments, so one triangle tests each patch the
    // segments enclose, and the rest of the patch is reached across edges
    const auto segment_edges = segment_keys(mesh);
    // Triangle's neighbors (n switch), each opposite its corner
    std::vector<std::array<int, 3>> found;
    if (mesh.neighbors.size() != mesh.triangles.size()) found = find_neighbors(mesh);
    const auto & neighbors = found.empty() ? mesh.neighbors : found;
    std::vector<bool> visited(mesh.triangles.size(), false);
    std::vector<std::size_t> stack, patch;
    for (std::size_t first = 0; first < mesh.triangles.size(); first++)
    {
        if (visited[first]) continue;
        visited[first] = true;
        stack.push_back(first);
        patch.clear();
        while (!stack.empty())
        {
            const std::size_t triangle = stack.back();
            stack.pop_back();
            patch.push_back(triangle);
            const auto & corners = mesh.triangles[triangle];
            for (int k = 0; k < 3; k++)
            {
                const int neighbor = neighbors[triangle][k];
                if (neighbor < 0 || visited[static_cast<std::size_t>(neighbor)]) continue;
                if (segment_edges.count(std::minmax(corners[(k + 1) % 3], corners[(k + 2) % 3])))
                    continue;
                visited[static_cast<std::size_t>(neighbor)] = true;
                stack.push_back(static_cast<std::size_t>(neighbor));
            }
        }
        // the patch's largest triangle, whose centroid is farthest from the
        // strips a merged or split boundary leaves between the polygons as
        // given and as meshed
        const std::size_t largest =
            *std::max_element(patch.begin(), patch.end(), [&](std::size_t a, std::size_t b)
                              { return signed_area(mesh, a) < signed_area(mesh, b); });
        Point center;
        for (const int corner : mesh.triangles[largest])
        {
            center.x += mesh.vertices[corner].x / 3.0;
            center.y += mesh.vertices[corner].y / 3.0;
        }
        // the polygons are the domain; without them, what the segments enclose
        bool in_domain = meshed_polygons.empty();
        for (const auto & polygon : meshed_polygons)
            in_domain = in_domain || inside(center, polygon);
        for (const auto & hole : meshed_holes) in_domain = in_domain && !inside(center, hole);
        removes = removes || !in_domain;
        for (const std::size_t triangle : patch) keep[triangle] = in_domain;
    }
    // also drop vertices no triangle uses, such as points outside the domain
    std::vector<bool> used(mesh.vertices.size(), false);
    for (const auto & corners : mesh.triangles)
        for (const int corner : corners) used[corner] = true;
    const bool unused = std::find(used.begin(), used.end(), false) != used.end();
    if (removes || unused) keep_triangles(mesh, keep);
    // Triangle removes the triangles outside the segments, so a domain
    // whose boundary is not closed by them has none
    if (mesh.triangles.empty())
        throw Error("the mesh has no triangles; close the domain's boundary with polygons or "
                    "segments");
    if (!faces.empty())
    {
        const NearPoints near(mesh.vertices);
        // each face vertex is in the mesh, so the feature is inside the domain
        for (const Face & face : faces)
            for (const Point & vertex : face.vertices)
            {
                bool covered = false;
                near.visit(vertex, tolerance, [&](double) { covered = true; });
                if (!covered)
                    throw Error(message(face.what, " ", face.item, " is outside the mesh near (",
                                        vertex.x, ", ", vertex.y,
                                        "), outside the polygons or inside a hole"));
            }
        // every mesh vertex, including those Triangle added
        check_faces(near);
    }
    warn_outside(geometry, circles, mesh, tolerance, warn_holes(geometry, tolerance));
    return mesh;
}

void add_features(Geometry & geometry, const std::vector<Feature> & features, PointsAs points)
{
    for (const Feature & feature : features)
    {
        const Chain chain{feature.points, feature.spacing, feature.marker};
        switch (feature.kind)
        {
            case FeatureKind::POLYGON: geometry.polygons.push_back(chain); break;
            case FeatureKind::HOLE_POLYGON: geometry.hole_polygons.push_back(chain); break;
            case FeatureKind::LINE: geometry.lines.push_back(chain); break;
            case FeatureKind::POINT:
                for (const Point & point : feature.points)
                {
                    if (points == PointsAs::VERTICES)
                        geometry.points.push_back(point);
                    else if (points == PointsAs::REGIONS)
                        geometry.regions.push_back({point, feature.attribute, feature.area_limit});
                    else
                        geometry.holes.push_back(point);
                }
                break;
        }
    }
}

} // namespace mgu
