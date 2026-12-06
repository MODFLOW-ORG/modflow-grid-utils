// Grids of polygonal cells built from a mesh, for MODFLOW 6 DISV.

#include "grid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "error.hpp"

namespace triangle_utils
{

namespace
{

// the rounding allowed in the opposite angle sums, in degrees; points within
// it of a limit are one Voronoi vertex
constexpr double ANGLE_TOLERANCE = 1e-6;
// the cross product of a boundary vertex's two edges, as a fraction of their
// lengths' product, below which the boundary is straight there
constexpr double STRAIGHT_FRACTION = 1e-9;
// how far a hybrid or clipped grid's cells' area can round from the mesh's,
// as a fraction of it
constexpr double AREA_FRACTION = 1e-9;
// the distance, as a fraction of a clipped edge's length, within which a
// circumcenter is on the edge's line, a crossing is on the edge, or a crossing
// is the circumcenter beside it
constexpr double CORNER_FRACTION = 1e-9;
// the narrowest square of the vertices near segments, as a fraction of the
// largest coordinate, and the most points along the segments
constexpr double SQUARE_FRACTION = 1e-12;
constexpr double MAXIMUM_POINTS = 1e6;

Point midpoint(const Point & a, const Point & b)
{
    return {0.5 * (a.x + b.x), 0.5 * (a.y + b.y)};
}

// The angle at a between b and c, in degrees.
double angle(const Point & a, const Point & b, const Point & c)
{
    const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
    return std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy) * 180.0 / std::numbers::pi;
}

Point circumcenter(const Point & a, const Point & b, const Point & c)
{
    // relative to a, which keeps large coordinates from losing precision
    const double bx = b.x - a.x, by = b.y - a.y, cx = c.x - a.x, cy = c.y - a.y;
    const double twice = 2.0 * (bx * cy - by * cx);
    const double b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    return {a.x + (cy * b2 - by * c2) / twice, a.y + (bx * c2 - cx * b2) / twice};
}

// Twice the signed area of a polygon, positive when counterclockwise.
double twice_area(const std::vector<Point> & polygon)
{
    double sum = 0.0;
    // relative to the first corner, so large coordinates keep their digits
    for (std::size_t i = 1; i + 1 < polygon.size(); i++)
    {
        const double ax = polygon[i].x - polygon[0].x, ay = polygon[i].y - polygon[0].y;
        const double bx = polygon[i + 1].x - polygon[0].x, by = polygon[i + 1].y - polygon[0].y;
        sum += ax * by - bx * ay;
    }
    return sum;
}

// An angle in degrees with enough digits to show how far it is from a limit.
std::string degrees(double value)
{
    std::ostringstream text;
    text.precision(12);
    text << value;
    return text.str();
}

// The sum of the angles opposite each edge, or twice the angle opposite a
// boundary edge, so the limit is 180 degrees for both.
std::vector<std::array<double, 3>> opposite_sums(const Mesh & mesh,
                                                 const std::vector<std::array<int, 3>> & neighbors)
{
    const auto & v = mesh.vertices;
    std::vector<std::array<double, 3>> sums(mesh.triangles.size());
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        for (int corner = 0; corner < 3; corner++)
        {
            const int b = t[(corner + 1) % 3], c = t[(corner + 2) % 3];
            const double opposite = angle(v[t[corner]], v[b], v[c]);
            const int neighbor = neighbors[triangle][corner];
            if (neighbor == NO_NEIGHBOR)
            {
                sums[triangle][corner] = 2.0 * opposite;
                continue;
            }
            const auto & n = mesh.triangles[neighbor];
            int across = 0;
            while (n[across] == b || n[across] == c) across++;
            sums[triangle][corner] = opposite + angle(v[n[across]], v[b], v[c]);
        }
    }
    return sums;
}

void check_mesh(const Mesh & mesh)
{
    check_sizes(mesh);
    check_triangles(mesh);
    if (mesh.triangles.empty()) throw Error("the mesh has no triangles");
}

// Throw Error unless every circumcenter is in the mesh and in order.
void check_delaunay(const Mesh & mesh, const std::vector<std::array<int, 3>> & neighbors,
                    const std::vector<std::array<double, 3>> & sums, bool clip_boundary)
{
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        for (int corner = 0; corner < 3; corner++)
        {
            if (sums[triangle][corner] <= 180.0 + ANGLE_TOLERANCE) continue;
            const int b = t[(corner + 1) % 3], c = t[(corner + 2) % 3];
            if (neighbors[triangle][corner] == NO_NEIGHBOR && clip_boundary) continue;
            if (neighbors[triangle][corner] == NO_NEIGHBOR)
                throw Error(message("the angle opposite the boundary edge from vertex ", b,
                                    " to vertex ", c, " is ", degrees(0.5 * sums[triangle][corner]),
                                    " degrees, over 90, so its triangle's circumcenter is "
                                    "outside the mesh; generate or refine the mesh with "
                                    "conforming Delaunay triangles, or clip the cells at the "
                                    "boundary"));
            throw Error(message("the angles opposite the edge from vertex ", b, " to vertex ", c,
                                " sum to ", degrees(sums[triangle][corner]),
                                " degrees, over 180, so the mesh is not Delaunay; generate or "
                                "refine the mesh with conforming Delaunay triangles"));
        }
    }
}

// Sets of points that are one Voronoi vertex.
class Merged
{
public:
    explicit Merged(std::size_t count) : m_parent(count)
    {
        std::iota(m_parent.begin(), m_parent.end(), 0);
    }

    int root(int item)
    {
        while (m_parent[item] != item)
        {
            m_parent[item] = m_parent[m_parent[item]];
            item = m_parent[item];
        }
        return item;
    }

    void join(int a, int b)
    {
        a = root(a);
        b = root(b);
        // the smaller index is the root, so a set's point is its first
        if (a != b) m_parent[std::max(a, b)] = std::min(a, b);
    }

private:
    std::vector<int> m_parent;
};

// Copy the attributes of a triangle to the end of a cell's.
void add_attributes(const Mesh & mesh, std::size_t triangle, std::vector<double> & attributes)
{
    const auto first = mesh.triangle_attributes.begin() +
                       static_cast<std::ptrdiff_t>(triangle) * mesh.triangle_attribute_count;
    attributes.insert(attributes.end(), first, first + mesh.triangle_attribute_count);
}

} // namespace

namespace
{

// The centroid of a polygon's area.
Point centroid(const std::vector<Point> & polygon)
{
    // relative to the first corner, which keeps large coordinates from
    // losing precision
    const Point & o = polygon[0];
    double area = 0.0, x = 0.0, y = 0.0;
    for (std::size_t i = 1; i + 1 < polygon.size(); i++)
    {
        const double ax = polygon[i].x - o.x, ay = polygon[i].y - o.y;
        const double bx = polygon[i + 1].x - o.x, by = polygon[i + 1].y - o.y;
        const double twice = ax * by - bx * ay;
        area += twice;
        x += twice * (ax + bx);
        y += twice * (ay + by);
    }
    return {o.x + x / (3.0 * area), o.y + y / (3.0 * area)};
}

// Whether a point is inside a triangle or on it.
bool holds(const Mesh & mesh, std::size_t triangle, const Point & p)
{
    const auto & t = mesh.triangles[triangle];
    for (int corner = 0; corner < 3; corner++)
    {
        const Point & a = mesh.vertices[t[corner]];
        const Point & b = mesh.vertices[t[(corner + 1) % 3]];
        if ((b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x) < 0.0) return false;
    }
    return true;
}

// Mark around the vertices of the triangles the Voronoi cells of the marked
// vertices reach into: an obtuse triangle with two of them, and those
// between an obtuse triangle with all of them and its circumcenter.
void grow_past_obtuse(const Mesh & mesh, const std::vector<std::array<int, 3>> & neighbors,
                      std::vector<char> & around)
{
    const auto & v = mesh.vertices;
    const auto count = [&](std::size_t triangle)
    {
        const auto & t = mesh.triangles[triangle];
        return around[t[0]] + around[t[1]] + around[t[2]];
    };
    const auto mark = [&](std::size_t triangle)
    {
        for (const int vertex : mesh.triangles[triangle]) around[vertex] = 1;
    };
    for (bool grew = true; grew;)
    {
        grew = false;
        for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        {
            const int marked = count(triangle);
            if (marked == 0) continue;
            const auto & t = mesh.triangles[triangle];
            bool obtuse = false;
            // obtuse past the right angles whose circumcenter is joined to
            // the edge's midpoint
            for (int corner = 0; corner < 3; corner++)
                obtuse = obtuse ||
                         2.0 * angle(v[t[corner]], v[t[(corner + 1) % 3]], v[t[(corner + 2) % 3]]) >
                             180.0 + ANGLE_TOLERANCE;
            if (!obtuse) continue;
            // one marked vertex is cut off across its corner, which needs
            // no circumcenter
            if (marked == 1) continue;
            if (marked == 2)
            {
                mark(triangle);
                grew = true;
                continue;
            }
            // walk toward the circumcenter, across the edge it is beyond
            const Point center = circumcenter(v[t[0]], v[t[1]], v[t[2]]);
            std::size_t here = triangle;
            for (std::size_t steps = 0; !holds(mesh, here, center) && steps < mesh.triangles.size();
                 steps++)
            {
                const auto & h = mesh.triangles[here];
                int beyond = 0;
                for (int corner = 0; corner < 3; corner++)
                {
                    const Point & a = v[h[(corner + 1) % 3]];
                    const Point & b = v[h[(corner + 2) % 3]];
                    if ((b.x - a.x) * (center.y - a.y) - (b.y - a.y) * (center.x - a.x) < 0.0)
                        beyond = corner;
                }
                const int next = neighbors[here][beyond];
                if (next == NO_NEIGHBOR) break;
                here = static_cast<std::size_t>(next);
                if (count(here) < 3)
                {
                    mark(here);
                    grew = true;
                }
            }
        }
    }
}

// Whether no two sides of a polygon cross.
bool simple(const std::vector<Point> & corners)
{
    const std::size_t n = corners.size();
    auto side = [](const Point & a, const Point & b, const Point & c)
    { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); };
    for (std::size_t i = 0; i < n; i++)
        for (std::size_t j = i + 2; j < n; j++)
        {
            if (i == 0 && j == n - 1) continue;
            const Point &a = corners[i], &b = corners[(i + 1) % n];
            const Point &c = corners[j], &d = corners[(j + 1) % n];
            const double d1 = side(a, b, c), d2 = side(a, b, d);
            const double d3 = side(c, d, a), d4 = side(c, d, b);
            if (((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) &&
                ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0)))
                return false;
        }
    return true;
}

// Clip the grid at a triangle's boundary edge: mark the triangles from it,
// across their edges, whose circumcenters are beyond the edge, and add the
// points where the faces leaving them cross it. Throws Error where the faces
// would not end on the edge.
void clip_region(const Mesh & mesh, const std::vector<std::array<int, 3>> & neighbors, int start,
                 int side, int index, std::vector<Point> & points, std::vector<int> & region,
                 std::vector<std::array<int, 3>> & crossing)
{
    const auto & v = mesh.vertices;
    const auto & s = mesh.triangles[start];
    const Point & a = v[s[(side + 1) % 3]];
    const Point & b = v[s[(side + 2) % 3]];
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double length = std::hypot(dx, dy);
    // the distance of a point beyond the edge's line, outward
    auto beyond = [&](const Point & p) { return (dx * (p.y - a.y) - dy * (p.x - a.x)) / -length; };
    auto refuse = [&](const char * why)
    {
        throw Error(message("the cells clipped at the boundary edge from vertex ",
                            s[(side + 1) % 3], " to vertex ", s[(side + 2) % 3], " ", why,
                            "; refine the mesh there with conforming Delaunay triangles"));
    };
    std::vector<int> stack = {start};
    if (region[start] >= 0) refuse("meet the cells clipped at another edge");
    region[start] = index;
    std::vector<int> members;
    while (!stack.empty())
    {
        const int triangle = stack.back();
        stack.pop_back();
        members.push_back(triangle);
        for (int corner = 0; corner < 3; corner++)
        {
            const int next = neighbors[triangle][corner];
            if (next == NO_NEIGHBOR || region[next] == index) continue;
            const auto & n = mesh.triangles[next];
            // a triangle clipped at another edge keeps that edge
            if (region[next] >= 0 ||
                beyond(circumcenter(v[n[0]], v[n[1]], v[n[2]])) <= CORNER_FRACTION * length)
                continue;
            region[next] = index;
            stack.push_back(next);
        }
    }
    for (const int triangle : members)
    {
        const auto & t = mesh.triangles[triangle];
        for (int corner = 0; corner < 3; corner++)
        {
            const int next = neighbors[triangle][corner];
            if (next == NO_NEIGHBOR ? triangle == start && corner == side : region[next] == index)
                continue;
            // where the bisector of the edge's ends crosses the clipped edge
            const Point & p = v[t[(corner + 1) % 3]];
            const Point & q = v[t[(corner + 2) % 3]];
            const double px = p.x - a.x, py = p.y - a.y, qx = q.x - a.x, qy = q.y - a.y;
            const double across = 2.0 * (dx * (qx - px) + dy * (qy - py));
            const double along = (qx * qx + qy * qy - px * px - py * py) / across;
            if (!std::isfinite(along) || along < -CORNER_FRACTION || along > 1.0 + CORNER_FRACTION)
                refuse("would reach past its ends");
            crossing[triangle][corner] = static_cast<int>(points.size());
            // a triangle not clipped shares the point; one clipped at another
            // edge has its own there
            if (next != NO_NEIGHBOR && region[next] < 0)
            {
                const auto & n = mesh.triangles[next];
                int back = 0;
                while (n[back] == t[(corner + 1) % 3] || n[back] == t[(corner + 2) % 3]) back++;
                crossing[next][back] = crossing[triangle][corner];
            }
            points.push_back({a.x + along * dx, a.y + along * dy});
        }
    }
}

// The Voronoi cells of the vertices marked around, then a cell from each
// triangle not all of whose vertices are.
Grid cells_of(const Mesh & mesh, std::vector<char> around, TriangleCenter center,
              bool clip_boundary = false)
{
    check_mesh(mesh);
    const auto neighbors = find_neighbors(mesh);
    const auto sums = opposite_sums(mesh, neighbors);
    check_delaunay(mesh, neighbors, sums, clip_boundary);
    const auto & v = mesh.vertices;
    const std::size_t triangle_count = mesh.triangles.size();
    if (std::find(around.begin(), around.end(), 0) != around.end())
        grow_past_obtuse(mesh, neighbors, around);
    const bool hybrid = std::find(around.begin(), around.end(), 0) != around.end();

    // the points of the cells' corners: each triangle's circumcenter, then
    // each boundary edge's midpoint, and for a hybrid grid each interior
    // edge's midpoint and each vertex
    std::vector<Point> points;
    for (const auto & t : mesh.triangles) points.push_back(circumcenter(v[t[0]], v[t[1]], v[t[2]]));
    std::vector<std::array<int, 3>> edge_point(triangle_count, {-1, -1, -1});
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        for (int corner = 0; corner < 3; corner++)
            if (neighbors[triangle][corner] == NO_NEIGHBOR)
            {
                edge_point[triangle][corner] = static_cast<int>(points.size());
                points.push_back(midpoint(v[t[(corner + 1) % 3]], v[t[(corner + 2) % 3]]));
            }
    }
    // each boundary edge clipped, and the triangles whose circumcenters are
    // beyond it; a face from such a triangle to one that is not ends where it
    // crosses the edge
    std::vector<int> region(triangle_count, -1);
    std::vector<std::array<int, 3>> crossing(triangle_count, {-1, -1, -1});
    std::vector<std::pair<int, int>> clipped_edges;
    for (std::size_t triangle = 0; triangle < triangle_count && clip_boundary; triangle++)
        for (int corner = 0; corner < 3; corner++)
            if (neighbors[triangle][corner] == NO_NEIGHBOR &&
                sums[triangle][corner] > 180.0 + ANGLE_TOLERANCE)
            {
                clip_region(mesh, neighbors, static_cast<int>(triangle), corner,
                            static_cast<int>(clipped_edges.size()), points, region, crossing);
                clipped_edges.push_back({static_cast<int>(triangle), corner});
            }
    auto middle_point = edge_point;
    std::vector<int> vertex_point;
    if (hybrid)
    {
        for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
        {
            const auto & t = mesh.triangles[triangle];
            for (int corner = 0; corner < 3; corner++)
            {
                if (middle_point[triangle][corner] >= 0) continue;
                const int b = t[(corner + 1) % 3], c = t[(corner + 2) % 3];
                const int neighbor = neighbors[triangle][corner];
                const auto & n = mesh.triangles[neighbor];
                int across = 0;
                while (n[across] == b || n[across] == c) across++;
                // the neighbor's, if it has one already
                int & shared = middle_point[neighbor][across];
                if (shared < 0)
                {
                    shared = static_cast<int>(points.size());
                    points.push_back(midpoint(v[b], v[c]));
                }
                middle_point[triangle][corner] = shared;
            }
        }
        for (const Point & vertex : v)
        {
            vertex_point.push_back(static_cast<int>(points.size()));
            points.push_back(vertex);
        }
    }
    Merged merged(points.size());
    // a crossing on the circumcenter beside it is that corner
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
        for (int corner = 0; corner < 3; corner++)
        {
            const int neighbor = neighbors[triangle][corner];
            if (region[triangle] < 0 || neighbor == NO_NEIGHBOR || region[neighbor] >= 0) continue;
            const auto & t = mesh.triangles[triangle];
            const Point & p = points[crossing[triangle][corner]];
            const Point & o = points[neighbor];
            const Point &a = v[t[(corner + 1) % 3]], &b = v[t[(corner + 2) % 3]];
            if (std::hypot(p.x - o.x, p.y - o.y) <=
                CORNER_FRACTION * std::hypot(b.x - a.x, b.y - a.y))
                merged.join(neighbor, crossing[triangle][corner]);
        }
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        for (int corner = 0; corner < 3; corner++)
        {
            const int neighbor = neighbors[triangle][corner];
            // a clipped triangle's circumcenter is not a corner
            if (sums[triangle][corner] >= 180.0 - ANGLE_TOLERANCE && region[triangle] < 0 &&
                (neighbor == NO_NEIGHBOR || region[neighbor] < 0))
                merged.join(static_cast<int>(triangle),
                            neighbor == NO_NEIGHBOR ? edge_point[triangle][corner] : neighbor);
            // a right triangle's circumcenter is the midpoint of its edge
            if (hybrid && neighbor != NO_NEIGHBOR &&
                std::abs(2.0 * angle(v[t[corner]], v[t[(corner + 1) % 3]], v[t[(corner + 2) % 3]]) -
                         180.0) <= ANGLE_TOLERANCE)
                merged.join(static_cast<int>(triangle), middle_point[triangle][corner]);
        }
    }

    Grid grid;
    grid.attribute_count = mesh.triangle_attribute_count;
    std::vector<int> grid_vertex(points.size(), -1);
    auto vertex_of_point = [&](int point)
    {
        const int root = merged.root(point);
        if (grid_vertex[root] < 0)
        {
            grid_vertex[root] = static_cast<int>(grid.vertices.size());
            grid.vertices.push_back(points[root]);
        }
        return grid_vertex[root];
    };

    // a triangle and corner at each vertex, and how many triangles meet there
    std::vector<std::pair<int, int>> at_vertex(v.size(), {-1, -1});
    std::vector<int> triangle_counts(v.size(), 0);
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
        for (int corner = 0; corner < 3; corner++)
        {
            const int vertex = mesh.triangles[triangle][corner];
            at_vertex[vertex] = {static_cast<int>(triangle), corner};
            triangle_counts[vertex]++;
        }
    auto corner_of = [&](int triangle, int vertex)
    {
        const auto & t = mesh.triangles[triangle];
        return t[0] == vertex ? 0 : (t[1] == vertex ? 1 : 2);
    };

    for (std::size_t vertex = 0; vertex < v.size(); vertex++)
    {
        if (!around[vertex]) continue;
        if (at_vertex[vertex].first < 0)
            throw Error(message("vertex ", vertex, " is in no triangle, so it has no cell"));
        const int here = static_cast<int>(vertex);
        // turn clockwise to the first triangle after the boundary, if any
        auto [first, first_corner] = at_vertex[vertex];
        bool on_boundary = false;
        for (int turns = 0; turns < triangle_counts[vertex]; turns++)
        {
            const int previous = neighbors[first][(first_corner + 2) % 3];
            if (previous == NO_NEIGHBOR)
            {
                on_boundary = true;
                break;
            }
            first = previous;
            first_corner = corner_of(first, here);
        }

        // the cell counterclockwise, as points, and the area of each side
        // of the segments through the vertex
        std::vector<int> ring;
        std::vector<std::pair<std::size_t, double>> sides;
        int triangle = first, corner = first_corner, visited = 0;
        while (true)
        {
            const auto & t = mesh.triangles[triangle];
            // a triangle with no other marked vertex is cut across its
            // corner, between its edges' midpoints, so each face is straight
            const bool cut = region[triangle] >= 0;
            if (!cut && around[t[0]] + around[t[1]] + around[t[2]] > 1) ring.push_back(triangle);
            visited++;
            if (grid.attribute_count > 0)
            {
                // the part of the cell in this triangle, which is signed
                // when the circumcenter is outside it, so the parts sum
                const Point after = midpoint(v[here], v[t[(corner + 1) % 3]]);
                const Point before = midpoint(v[here], v[t[(corner + 2) % 3]]);
                // a clipped triangle's part is taken as its corner, which is
                // close enough to weigh the sides
                const double part = cut ? twice_area({v[here], after, before})
                                        : twice_area({v[here], after, points[triangle], before});
                auto same = std::find_if(
                    sides.begin(), sides.end(),
                    [&](const auto & side)
                    {
                        return std::equal(
                            mesh.triangle_attributes.begin() + side.first * grid.attribute_count,
                            mesh.triangle_attributes.begin() +
                                (side.first + 1) * grid.attribute_count,
                            mesh.triangle_attributes.begin() + triangle * grid.attribute_count);
                    });
                if (same == sides.end())
                    sides.push_back({static_cast<std::size_t>(triangle), part});
                else
                    same->second += part;
            }
            const int next = neighbors[triangle][(corner + 1) % 3];
            // the face to the next vertex ends on the boundary, or runs from
            // one clipped edge to another
            if (next != NO_NEIGHBOR && region[triangle] != region[next])
            {
                ring.push_back(crossing[triangle][(corner + 1) % 3]);
                if (cut && region[next] >= 0)
                {
                    const auto & n = mesh.triangles[next];
                    int back = 0;
                    while (n[back] == here || n[back] == t[(corner + 2) % 3]) back++;
                    ring.push_back(crossing[next][back]);
                }
            }
            // the cell beside it across this edge is not a Voronoi cell, so
            // the edge's midpoint is a corner of both
            if (next != NO_NEIGHBOR && !around[t[(corner + 2) % 3]])
                ring.push_back(middle_point[triangle][(corner + 1) % 3]);
            if (next == NO_NEIGHBOR || next == first || visited > triangle_counts[vertex]) break;
            triangle = next;
            corner = corner_of(triangle, here);
        }
        if (visited != triangle_counts[vertex])
            throw Error(message("vertex ", vertex,
                                " is where parts of the mesh meet at a point, so its cell is "
                                "not one polygon"));

        std::vector<int> cell;
        if (on_boundary)
        {
            // a clipped triangle's crossing is the cell's corner on the
            // boundary in place of the edge's midpoint
            const int first_side = (first_corner + 2) % 3, last_side = (corner + 1) % 3;
            const int first_edge = edge_point[first][first_side];
            const int last_edge = edge_point[triangle][last_side];
            // a clipped triangle's own clipped edge has no corner on it but
            // the crossings, and its other boundary edge's face ends on the
            // clipped edge
            auto is_clipped = [&](int t, int side)
            { return region[t] >= 0 && clipped_edges[region[t]] == std::pair<int, int>{t, side}; };
            const Point first_middle = points[first_edge];
            const Point last_middle = points[last_edge];
            // the vertex is a corner of its cell only where the boundary
            // turns
            const double ux = first_middle.x - v[here].x, uy = first_middle.y - v[here].y;
            const double wx = last_middle.x - v[here].x, wy = last_middle.y - v[here].y;
            if (std::abs(ux * wy - uy * wx) >
                STRAIGHT_FRACTION * std::hypot(ux, uy) * std::hypot(wx, wy))
            {
                cell.push_back(static_cast<int>(grid.vertices.size()));
                grid.vertices.push_back(v[here]);
            }
            if (!is_clipped(first, first_side)) cell.push_back(vertex_of_point(first_edge));
            if (region[first] >= 0 && !is_clipped(first, first_side))
                cell.push_back(vertex_of_point(crossing[first][first_side]));
            for (const int part : ring) cell.push_back(vertex_of_point(part));
            if (region[triangle] >= 0 && !is_clipped(triangle, last_side))
                cell.push_back(vertex_of_point(crossing[triangle][last_side]));
            if (!is_clipped(triangle, last_side)) cell.push_back(vertex_of_point(last_edge));
        }
        else
        {
            for (const int part : ring) cell.push_back(vertex_of_point(part));
        }
        // merged points appear once
        cell.erase(std::unique(cell.begin(), cell.end()), cell.end());
        while (cell.size() > 1 && cell.front() == cell.back()) cell.pop_back();
        if (cell.size() < 3)
            throw Error(message("the cell of vertex ", vertex, " has fewer than 3 corners"));
        std::reverse(cell.begin(), cell.end());
        grid.cells.push_back(std::move(cell));
        grid.centers.push_back(v[here]);
        grid.sources.push_back(here);
        grid.around_vertex.push_back(1);
        if (grid.attribute_count > 0)
        {
            // the attributes of the side with the most of the cell
            const auto largest =
                std::max_element(sides.begin(), sides.end(), [](const auto & a, const auto & b)
                                 { return a.second < b.second; });
            add_attributes(mesh, largest->first, grid.attributes);
        }
    }

    for (std::size_t triangle = 0; triangle < triangle_count && hybrid; triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        const int count = around[t[0]] + around[t[1]] + around[t[2]];
        if (count == 3) continue;
        // counterclockwise, the triangle less the parts of the Voronoi cells
        std::vector<int> part;
        for (int corner = 0; corner < 3; corner++)
        {
            const int here = t[corner];
            const int next = t[(corner + 1) % 3], previous = t[(corner + 2) % 3];
            if (!around[here])
            {
                part.push_back(vertex_of_point(vertex_point[here]));
                continue;
            }
            if (!around[previous])
                part.push_back(vertex_of_point(middle_point[triangle][(corner + 1) % 3]));
            if (count > 1) part.push_back(vertex_of_point(static_cast<int>(triangle)));
            if (!around[next])
                part.push_back(vertex_of_point(middle_point[triangle][(corner + 2) % 3]));
        }
        part.erase(std::unique(part.begin(), part.end()), part.end());
        while (part.size() > 1 && part.front() == part.back()) part.pop_back();
        std::vector<Point> corners;
        for (const int vertex : part) corners.push_back(grid.vertices[vertex]);
        if (count > 0)
            grid.centers.push_back(centroid(corners));
        else if (center == TriangleCenter::CENTROID)
            grid.centers.push_back({(v[t[0]].x + v[t[1]].x + v[t[2]].x) / 3.0,
                                    (v[t[0]].y + v[t[1]].y + v[t[2]].y) / 3.0});
        else
            grid.centers.push_back(points[triangle]);
        std::reverse(part.begin(), part.end());
        grid.cells.push_back(std::move(part));
        grid.sources.push_back(static_cast<int>(triangle));
        grid.around_vertex.push_back(0);
        if (grid.attribute_count > 0) add_attributes(mesh, triangle, grid.attributes);
    }
    if (clip_boundary)
    {
        // the clipped cells are simple and cover the mesh once
        double cells = 0.0;
        for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        {
            std::vector<Point> corners;
            for (const int vertex : grid.cells[cell]) corners.push_back(grid.vertices[vertex]);
            const double area = -0.5 * twice_area(corners);
            if (area <= 0.0 || !simple(corners))
                throw Error(message("the cell of vertex ", grid.sources[cell],
                                    " crosses itself where it is clipped at the boundary; "
                                    "refine the mesh there with conforming Delaunay "
                                    "triangles"));
            cells += area;
        }
        const double mesh_area = total_area(mesh);
        if (std::abs(cells - mesh_area) > AREA_FRACTION * mesh_area)
            throw Error(message("the cells' area is ", cells, ", but the mesh's is ", mesh_area,
                                ", so cells clipped at the boundary fold over; refine the mesh "
                                "near the boundary"));
    }
    if (hybrid)
    {
        // the cells cover the mesh once, or some overlap
        double cells = 0.0;
        for (const auto & cell : grid.cells)
        {
            std::vector<Point> corners;
            for (const int vertex : cell) corners.push_back(grid.vertices[vertex]);
            cells -= 0.5 * twice_area(corners);
        }
        const double mesh_area = total_area(mesh);
        if (std::abs(cells - mesh_area) > AREA_FRACTION * mesh_area)
            throw Error(message("the cells' area is ", cells, ", but the mesh's is ", mesh_area,
                                ", so some cells overlap"));
    }
    return grid;
}

} // namespace

Grid voronoi_grid(const Mesh & mesh, bool clip_boundary)
{
    return cells_of(mesh, std::vector<char>(mesh.vertices.size(), 1), TriangleCenter::CIRCUMCENTER,
                    clip_boundary);
}

Grid hybrid_grid(const Mesh & mesh, const std::vector<int> & voronoi_vertices,
                 TriangleCenter center)
{
    std::vector<char> around(mesh.vertices.size(), 0);
    for (const int vertex : voronoi_vertices)
    {
        if (vertex < 0 || static_cast<std::size_t>(vertex) >= mesh.vertices.size())
            throw Error(message("vertex ", vertex, " is not in the mesh, which has ",
                                mesh.vertices.size(), " vertices"));
        around[vertex] = 1;
    }
    return cells_of(mesh, around, center);
}

std::vector<int> feature_vertices(const Mesh & mesh, const std::vector<int> & markers,
                                  double distance)
{
    if (!std::isfinite(distance) || distance < 0.0)
        throw Error(message("the distance ", distance, " is not a finite number of at least 0"));
    if (!mesh.segment_markers.empty() && mesh.segment_markers.size() != mesh.segments.size())
        throw Error(message("the mesh has ", mesh.segments.size(), " segments but ",
                            mesh.segment_markers.size(), " segment markers"));
    const auto & v = mesh.vertices;
    for (std::size_t vertex = 0; vertex < v.size(); vertex++)
        if (!std::isfinite(v[vertex].x) || !std::isfinite(v[vertex].y))
            throw Error(message("vertex ", vertex, " has a coordinate that is not finite"));
    std::vector<std::array<int, 2>> features;
    std::vector<char> found(v.size(), 0);
    for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
    {
        // a mesh without segment markers has marker 0 on every segment
        const int marker = mesh.segment_markers.empty() ? 0 : mesh.segment_markers[segment];
        if (std::find(markers.begin(), markers.end(), marker) == markers.end()) continue;
        const auto & s = mesh.segments[segment];
        for (const int vertex : s)
            if (vertex < 0 || static_cast<std::size_t>(vertex) >= v.size())
                throw Error(message("segment ", segment, " refers to vertex ", vertex,
                                    ", but the mesh has ", v.size(), " vertices"));
        features.push_back(s);
        found[s[0]] = found[s[1]] = 1;
    }
    if (distance > 0.0 && !features.empty())
    {
        // points along the segments a square apart, so a vertex within the
        // distance is two squares or less from one
        double extent = 0.0, length = 0.0;
        for (const Point & p : v) extent = std::max({extent, std::abs(p.x), std::abs(p.y)});
        for (const auto & f : features)
            length += std::hypot(v[f[1]].x - v[f[0]].x, v[f[1]].y - v[f[0]].y);
        const double side = std::max({distance, extent * SQUARE_FRACTION, length / MAXIMUM_POINTS});
        std::map<std::pair<long long, long long>, std::vector<std::size_t>> squares;
        auto square_of = [&](double x, double y)
        {
            return std::pair{static_cast<long long>(std::floor(x / side)),
                             static_cast<long long>(std::floor(y / side))};
        };
        for (std::size_t i = 0; i < features.size(); i++)
        {
            const Point & a = v[features[i][0]];
            const Point & b = v[features[i][1]];
            const auto steps = static_cast<long long>(
                std::max(1.0, std::ceil(std::hypot(b.x - a.x, b.y - a.y) / side)));
            std::pair<long long, long long> last{};
            for (long long k = 0; k <= steps; k++)
            {
                const double f = static_cast<double>(k) / static_cast<double>(steps);
                const auto square = square_of(a.x + f * (b.x - a.x), a.y + f * (b.y - a.y));
                if (k > 0 && square == last) continue;
                squares[square].push_back(i);
                last = square;
            }
        }
        for (std::size_t vertex = 0; vertex < v.size(); vertex++)
        {
            if (found[vertex]) continue;
            const Point & p = v[vertex];
            const auto [sx, sy] = square_of(p.x, p.y);
            for (long long x = sx - 2; x <= sx + 2 && !found[vertex]; x++)
                for (long long y = sy - 2; y <= sy + 2 && !found[vertex]; y++)
                {
                    const auto in = squares.find({x, y});
                    if (in == squares.end()) continue;
                    for (const std::size_t i : in->second)
                    {
                        const Point & a = v[features[i][0]];
                        const Point & b = v[features[i][1]];
                        const double dx = b.x - a.x, dy = b.y - a.y;
                        const double length2 = dx * dx + dy * dy;
                        const double along =
                            length2 > 0.0
                                ? std::clamp(((p.x - a.x) * dx + (p.y - a.y) * dy) / length2, 0.0,
                                             1.0)
                                : 0.0;
                        if (std::hypot(p.x - a.x - along * dx, p.y - a.y - along * dy) <= distance)
                        {
                            found[vertex] = 1;
                            break;
                        }
                    }
                }
        }
    }
    // a vertex in no triangle has no cell
    std::vector<char> used(v.size(), 0);
    for (const auto & t : mesh.triangles)
        for (const int vertex : t)
            if (vertex >= 0 && static_cast<std::size_t>(vertex) < v.size()) used[vertex] = 1;
    std::vector<int> vertices;
    for (std::size_t vertex = 0; vertex < v.size(); vertex++)
        if (found[vertex] && used[vertex]) vertices.push_back(static_cast<int>(vertex));
    return vertices;
}

Grid triangle_grid(const Mesh & mesh, TriangleCenter center)
{
    check_mesh(mesh);
    const auto & v = mesh.vertices;
    Grid grid;
    grid.attribute_count = mesh.triangle_attribute_count;
    // the vertices the triangles use, in order
    std::vector<int> grid_vertex(v.size(), -1);
    for (const auto & t : mesh.triangles)
        for (const int vertex : t) grid_vertex[vertex] = 0;
    for (std::size_t vertex = 0; vertex < v.size(); vertex++)
        if (grid_vertex[vertex] == 0)
        {
            grid_vertex[vertex] = static_cast<int>(grid.vertices.size());
            grid.vertices.push_back(v[vertex]);
        }
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        grid.cells.push_back({grid_vertex[t[0]], grid_vertex[t[2]], grid_vertex[t[1]]});
        grid.centers.push_back(center == TriangleCenter::CENTROID
                                   ? Point{(v[t[0]].x + v[t[1]].x + v[t[2]].x) / 3.0,
                                           (v[t[0]].y + v[t[1]].y + v[t[2]].y) / 3.0}
                                   : circumcenter(v[t[0]], v[t[1]], v[t[2]]));
        grid.sources.push_back(static_cast<int>(triangle));
        grid.around_vertex.push_back(0);
        if (grid.attribute_count > 0) add_attributes(mesh, triangle, grid.attributes);
    }
    return grid;
}

void check_grid(const Grid & grid)
{
    for (std::size_t vertex = 0; vertex < grid.vertices.size(); vertex++)
        if (!std::isfinite(grid.vertices[vertex].x) || !std::isfinite(grid.vertices[vertex].y))
            throw Error(message("vertex ", vertex, " has a coordinate that is not finite"));
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        if (grid.cells[cell].size() < 3)
            throw Error(message("cell ", cell, " has ", grid.cells[cell].size(),
                                " corners, but it needs at least 3"));
        for (const int vertex : grid.cells[cell])
            if (vertex < 0 || static_cast<std::size_t>(vertex) >= grid.vertices.size())
                throw Error(message("cell ", cell, " refers to vertex ", vertex,
                                    ", but the grid has ", grid.vertices.size(), " vertices"));
        std::vector<Point> corners;
        for (const int vertex : grid.cells[cell]) corners.push_back(grid.vertices[vertex]);
        if (twice_area(corners) == 0.0) throw Error(message("cell ", cell, " has no area"));
    }
    if (grid.centers.size() != grid.cells.size())
        throw Error(message("the grid has ", grid.cells.size(), " cells but ", grid.centers.size(),
                            " centers"));
    for (std::size_t cell = 0; cell < grid.centers.size(); cell++)
        if (!std::isfinite(grid.centers[cell].x) || !std::isfinite(grid.centers[cell].y))
            throw Error(message("the center of cell ", cell, " is not finite"));
    if (!grid.around_vertex.empty() && grid.around_vertex.size() != grid.cells.size())
        throw Error(message("the grid has ", grid.cells.size(), " cells but ",
                            grid.around_vertex.size(), " values of around_vertex"));
}

} // namespace triangle_utils
