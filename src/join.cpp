// Joining meshes that share vertices along their seams into one mesh.

#include "join.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>

#include "error.hpp"

namespace triangle_utils
{

namespace
{

// the margin, in degrees, by which the angles opposite an edge may sum to
// more than 180 and the edge still count as Delaunay, for rounding
constexpr double DELAUNAY_MARGIN = 1e-9;
// the distance off a seam edge, as a fraction of its length or coordinates,
// within which a vertex is on it
constexpr double ON_EDGE_FRACTION = 1e-14;

// The angle in degrees at a between b and c.
double angle_at(const Point & a, const Point & b, const Point & c)
{
    const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
    return std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy) * 180.0 / std::numbers::pi;
}

// The root of a vertex in a union of vertices, halving the path.
std::size_t root_of(std::vector<std::size_t> & parent, std::size_t vertex)
{
    while (parent[vertex] != vertex)
    {
        parent[vertex] = parent[parent[vertex]];
        vertex = parent[vertex];
    }
    return vertex;
}

// The distance from a point to the segment a-b.
double distance_to_segment(const Point & point, const Point & a, const Point & b)
{
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double length_squared = dx * dx + dy * dy;
    double t =
        length_squared > 0.0 ? ((point.x - a.x) * dx + (point.y - a.y) * dy) / length_squared : 0.0;
    t = std::clamp(t, 0.0, 1.0);
    return std::hypot(point.x - (a.x + t * dx), point.y - (a.y + t * dy));
}

// Points sorted into square cells, to find those near a place.
class CellIndex
{
public:
    CellIndex(const std::vector<Point> & points, std::vector<std::size_t> indices, double size)
        : m_points(points), m_size(size), m_indices(std::move(indices))
    {
        std::sort(m_indices.begin(), m_indices.end(), [&](std::size_t a, std::size_t b)
                  { return std::make_pair(key(a), a) < std::make_pair(key(b), b); });
        for (const std::size_t index : m_indices) m_keys.push_back(key(index));
    }

    // Call action with each point in the cells from (x0, y0) to (x1, y1).
    template <class Action>
    void visit(double x0, double y0, double x1, double y1, Action && action) const
    {
        for (std::int64_t cx = cell(x0); cx <= cell(x1); cx++)
        {
            const auto first = std::lower_bound(
                m_keys.begin(), m_keys.end(), std::pair<std::int64_t, std::int64_t>{cx, cell(y0)});
            const auto last = std::upper_bound(m_keys.begin(), m_keys.end(),
                                               std::pair<std::int64_t, std::int64_t>{cx, cell(y1)});
            for (auto it = first; it != last; ++it)
                action(m_indices[static_cast<std::size_t>(it - m_keys.begin())]);
        }
    }

private:
    std::int64_t cell(double value) const
    {
        return static_cast<std::int64_t>(std::floor(value / m_size));
    }
    std::pair<std::int64_t, std::int64_t> key(std::size_t index) const
    {
        return {cell(m_points[index].x), cell(m_points[index].y)};
    }

    const std::vector<Point> & m_points;
    double m_size;
    std::vector<std::size_t> m_indices;
    std::vector<std::pair<std::int64_t, std::int64_t>> m_keys;
};

// Throw Error if a vertex on the boundary lies on a boundary edge it is not
// an end of: a seam with the vertex on one side only.
void check_seams(const Mesh & mesh, const std::vector<std::array<int, 3>> & neighbors,
                 double merge_distance)
{
    std::vector<bool> on_boundary(mesh.vertices.size(), false);
    std::vector<std::pair<int, int>> edges;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        for (int corner = 0; corner < 3; corner++)
            if (neighbors[triangle][corner] == NO_NEIGHBOR)
            {
                const int a = mesh.triangles[triangle][(corner + 1) % 3];
                const int b = mesh.triangles[triangle][(corner + 2) % 3];
                on_boundary[a] = on_boundary[b] = true;
                edges.emplace_back(a, b);
            }
    // the boundary vertices in cells about as wide as the boundary edges
    std::vector<std::size_t> boundary;
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
        if (on_boundary[vertex]) boundary.push_back(vertex);
    double length = 0.0;
    for (const auto & [a, b] : edges)
        length += std::hypot(mesh.vertices[b].x - mesh.vertices[a].x,
                             mesh.vertices[b].y - mesh.vertices[a].y);
    double largest = 0.0;
    for (const std::size_t vertex : boundary)
        largest = std::max(
            {largest, std::abs(mesh.vertices[vertex].x), std::abs(mesh.vertices[vertex].y)});
    // no more than 1e18 cells across, under the 9.2e18 an int64 holds
    const double size =
        std::max({merge_distance, edges.empty() ? 1.0 : length / edges.size(), largest / 1e18});
    if (!(size > 0.0)) return;
    const CellIndex index(mesh.vertices, std::move(boundary), size);
    for (const auto & [a, b] : edges)
    {
        const Point & p = mesh.vertices[a];
        const Point & q = mesh.vertices[b];
        // a vertex on the edge to round-off is on it
        const double on =
            std::max(merge_distance, ON_EDGE_FRACTION * std::max({std::hypot(q.x - p.x, q.y - p.y),
                                                                  std::abs(p.x), std::abs(p.y)}));
        index.visit(std::min(p.x, q.x) - on, std::min(p.y, q.y) - on, std::max(p.x, q.x) + on,
                    std::max(p.y, q.y) + on,
                    [&](std::size_t vertex)
                    {
                        const int v = static_cast<int>(vertex);
                        if (v == a || v == b) return;
                        const Point & point = mesh.vertices[vertex];
                        // near an end, as the far end of a short boundary
                        // edge beside this one is
                        if (std::hypot(point.x - p.x, point.y - p.y) <= merge_distance ||
                            std::hypot(point.x - q.x, point.y - q.y) <= merge_distance)
                            return;
                        if (distance_to_segment(point, p, q) <= on)
                            throw Error(message("the seam has vertex ", vertex, " at (", point.x,
                                                ", ", point.y,
                                                ") on one side only, on the edge from (", p.x, ", ",
                                                p.y, ") to (", q.x, ", ", q.y, ")"));
                    });
    }
}

} // namespace

Mesh join_meshes(const std::vector<const Mesh *> & meshes, double merge_distance)
{
    if (!(merge_distance >= 0.0 && std::isfinite(merge_distance)))
        throw Error(
            message("the merge distance is ", merge_distance, ", but it must be 0 or more"));
    for (const Mesh * mesh : meshes)
    {
        if (!mesh) throw Error("a mesh to join is missing");
        check_sizes(*mesh);
        check_triangles(*mesh);
    }
    // finite coordinates, and cells of the merge distance that fit an int64
    double largest = 0.0;
    for (const Mesh * mesh : meshes)
        for (const Point & point : mesh->vertices)
        {
            if (!std::isfinite(point.x) || !std::isfinite(point.y))
                throw Error(message("a mesh to join has a vertex at (", point.x, ", ", point.y,
                                    "), but its coordinates must be finite"));
            largest = std::max({largest, std::abs(point.x), std::abs(point.y)});
        }
    // 1e18 cells, under the 9.2e18 an int64 holds
    if (merge_distance > 0.0 && largest / merge_distance > 1e18)
        throw Error(message("the merge distance is ", merge_distance,
                            ", too small for coordinates as large as ", largest));
    Mesh joined;
    if (meshes.empty()) return joined;
    joined.triangle_attribute_count = meshes[0]->triangle_attribute_count;
    bool any_markers = false, any_limits = false, any_segment_markers = false;
    for (const Mesh * mesh : meshes)
    {
        if (mesh->triangle_attribute_count != joined.triangle_attribute_count)
            throw Error(message("the meshes have ", joined.triangle_attribute_count, " and ",
                                mesh->triangle_attribute_count,
                                " triangle attributes, but they must have the same"));
        any_markers = any_markers || !mesh->vertex_markers.empty();
        any_limits = any_limits || !mesh->triangle_area_limits.empty();
        any_segment_markers = any_segment_markers || !mesh->segment_markers.empty();
    }

    // every vertex in turn, mesh by mesh, and the mesh it is from
    std::vector<std::size_t> offsets(meshes.size() + 1, 0);
    for (std::size_t m = 0; m < meshes.size(); m++)
        offsets[m + 1] = offsets[m] + meshes[m]->vertices.size();
    const std::size_t total = offsets.back();
    std::vector<Point> points(total);
    std::vector<std::size_t> owner(total);
    for (std::size_t m = 0; m < meshes.size(); m++)
        for (std::size_t vertex = 0; vertex < meshes[m]->vertices.size(); vertex++)
        {
            points[offsets[m] + vertex] = meshes[m]->vertices[vertex];
            owner[offsets[m] + vertex] = m;
        }

    // vertices of different meshes within the merge distance become one,
    // the first of them
    std::vector<std::size_t> parent(total);
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    const auto join = [&](std::size_t a, std::size_t b)
    {
        if (owner[a] == owner[b]) return;
        const std::size_t root_a = root_of(parent, a), root_b = root_of(parent, b);
        if (root_a != root_b) parent[std::max(root_a, root_b)] = std::min(root_a, root_b);
    };
    if (merge_distance == 0.0)
    {
        // only vertices at the same place merge
        std::vector<std::size_t> order(total);
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::sort(order.begin(), order.end(),
                  [&](std::size_t a, std::size_t b)
                  {
                      return std::tie(points[a].x, points[a].y, a) <
                             std::tie(points[b].x, points[b].y, b);
                  });
        for (std::size_t i = 1; i < total; i++)
            if (points[order[i]].x == points[order[i - 1]].x &&
                points[order[i]].y == points[order[i - 1]].y)
                join(order[i - 1], order[i]);
    }
    else
    {
        std::vector<std::size_t> all(total);
        std::iota(all.begin(), all.end(), std::size_t{0});
        const CellIndex index(points, std::move(all), merge_distance);
        for (std::size_t a = 0; a < total; a++)
            index.visit(points[a].x - merge_distance, points[a].y - merge_distance,
                        points[a].x + merge_distance, points[a].y + merge_distance,
                        [&](std::size_t b)
                        {
                            if (b > a && std::hypot(points[b].x - points[a].x,
                                                    points[b].y - points[a].y) <= merge_distance)
                                join(a, b);
                        });
    }
    std::vector<int> number(total, -1);
    for (std::size_t vertex = 0; vertex < total; vertex++)
    {
        const std::size_t root = root_of(parent, vertex);
        if (number[root] < 0)
        {
            number[root] = static_cast<int>(joined.vertices.size());
            joined.vertices.push_back(points[root]);
            if (any_markers) joined.vertex_markers.push_back(0);
        }
        number[vertex] = number[root];
        // a merged vertex keeps the first nonzero marker
        const Mesh & mesh = *meshes[owner[vertex]];
        if (any_markers && !mesh.vertex_markers.empty() &&
            joined.vertex_markers[number[vertex]] == 0)
            joined.vertex_markers[number[vertex]] =
                mesh.vertex_markers[vertex - offsets[owner[vertex]]];
    }

    // two vertices of one mesh would become one, through vertices of others
    {
        std::vector<std::size_t> seen(joined.vertices.size(), meshes.size());
        std::vector<std::size_t> first_of(joined.vertices.size(), 0);
        for (std::size_t vertex = 0; vertex < total; vertex++)
        {
            const int joined_vertex = number[vertex];
            if (seen[joined_vertex] == owner[vertex])
            {
                const Point & point = points[vertex];
                throw Error(message("vertices ", first_of[joined_vertex] - offsets[owner[vertex]],
                                    " and ", vertex - offsets[owner[vertex]], " of mesh ",
                                    owner[vertex], " would become one, at (", point.x, ", ",
                                    point.y,
                                    "), since they are within the merge distance of "
                                    "each other or of the same vertices of other meshes"));
            }
            seen[joined_vertex] = owner[vertex];
            first_of[joined_vertex] = vertex;
        }
    }

    // the triangles, segments, and fixed vertices, renumbered
    std::vector<std::tuple<int, int, int>> segments;
    for (std::size_t m = 0; m < meshes.size(); m++)
    {
        const Mesh & mesh = *meshes[m];
        const auto renumber = [&](int vertex) { return number[offsets[m] + vertex]; };
        for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        {
            const auto & corners = mesh.triangles[triangle];
            joined.triangles.push_back(
                {renumber(corners[0]), renumber(corners[1]), renumber(corners[2])});
            if (any_limits)
                joined.triangle_area_limits.push_back(
                    mesh.triangle_area_limits.empty() ? 0.0 : mesh.triangle_area_limits[triangle]);
        }
        joined.triangle_attributes.insert(joined.triangle_attributes.end(),
                                          mesh.triangle_attributes.begin(),
                                          mesh.triangle_attributes.end());
        for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
        {
            const int first = renumber(mesh.segments[segment][0]);
            const int second = renumber(mesh.segments[segment][1]);
            const auto [low, high] = std::minmax(first, second);
            segments.emplace_back(low, high,
                                  mesh.segment_markers.empty() ? 0 : mesh.segment_markers[segment]);
        }
        for (const int vertex : mesh.fixed_vertices)
            joined.fixed_vertices.push_back(renumber(vertex));
    }
    // a seam's segment, given by both sides, once, with the first nonzero
    // marker
    std::stable_sort(segments.begin(), segments.end(),
                     [](const auto & a, const auto & b)
                     {
                         return std::tie(std::get<0>(a), std::get<1>(a)) <
                                std::tie(std::get<0>(b), std::get<1>(b));
                     });
    for (std::size_t first = 0; first < segments.size();)
    {
        auto [low, high, marker] = segments[first];
        std::size_t last = first + 1;
        for (; last < segments.size() && std::get<0>(segments[last]) == low &&
               std::get<1>(segments[last]) == high;
             last++)
            if (marker == 0) marker = std::get<2>(segments[last]);
        joined.segments.push_back({low, high});
        if (any_segment_markers) joined.segment_markers.push_back(marker);
        first = last;
    }
    std::sort(joined.fixed_vertices.begin(), joined.fixed_vertices.end());
    joined.fixed_vertices.erase(
        std::unique(joined.fixed_vertices.begin(), joined.fixed_vertices.end()),
        joined.fixed_vertices.end());

    // an edge in more than two triangles is where meshes overlap
    {
        std::vector<std::pair<int, int>> edges;
        edges.reserve(3 * joined.triangles.size());
        for (const auto & corners : joined.triangles)
            for (int corner = 0; corner < 3; corner++)
                edges.push_back(std::minmax(corners[corner], corners[(corner + 1) % 3]));
        std::sort(edges.begin(), edges.end());
        for (std::size_t first = 0; first < edges.size();)
        {
            std::size_t last = first + 1;
            while (last < edges.size() && edges[last] == edges[first]) last++;
            if (last - first > 2)
            {
                const Point & p = joined.vertices[edges[first].first];
                const Point & q = joined.vertices[edges[first].second];
                throw Error(message("the meshes overlap: the edge from (", p.x, ", ", p.y, ") to (",
                                    q.x, ", ", q.y, ") is in ", last - first, " triangles"));
            }
            first = last;
        }
    }
    // a merged vertex may move a thin triangle of a later mesh, and the
    // counts must still fit Triangle's int
    check_sizes(joined);
    check_triangles(joined);
    joined.neighbors = find_neighbors(joined);
    // two triangles on one edge run along it in opposite directions, unless
    // they overlap
    for (std::size_t triangle = 0; triangle < joined.triangles.size(); triangle++)
        for (int corner = 0; corner < 3; corner++)
        {
            const int other = joined.neighbors[triangle][corner];
            if (other == NO_NEIGHBOR) continue;
            const auto & corners = joined.triangles[triangle];
            const int a = corners[(corner + 1) % 3];
            const int b = corners[(corner + 2) % 3];
            const auto & others = joined.triangles[other];
            bool opposite = false;
            for (int k = 0; k < 3; k++)
                opposite = opposite || (others[k] == b && others[(k + 1) % 3] == a);
            if (!opposite)
            {
                const Point & p = joined.vertices[a];
                const Point & q = joined.vertices[b];
                throw Error(message("the meshes overlap: two triangles lie on the same side of "
                                    "the edge from (",
                                    p.x, ", ", p.y, ") to (", q.x, ", ", q.y, ")"));
            }
        }
    check_seams(joined, joined.neighbors, merge_distance);

    // the angles opposite each edge sum to at most 180 degrees
    for (std::size_t triangle = 0; triangle < joined.triangles.size(); triangle++)
        for (int corner = 0; corner < 3; corner++)
        {
            const int other = joined.neighbors[triangle][corner];
            if (other == NO_NEIGHBOR || static_cast<std::size_t>(other) < triangle) continue;
            const auto & corners = joined.triangles[triangle];
            const int c = corners[corner];
            const int a = corners[(corner + 1) % 3];
            const int b = corners[(corner + 2) % 3];
            int d = c;
            for (const int vertex : joined.triangles[other])
                if (vertex != a && vertex != b) d = vertex;
            const auto & v = joined.vertices;
            const double sum = angle_at(v[c], v[a], v[b]) + angle_at(v[d], v[b], v[a]);
            if (sum > 180.0 + DELAUNAY_MARGIN)
                throw Error(message("the joined mesh is not Delaunay: the angles opposite the "
                                    "edge from (",
                                    v[a].x, ", ", v[a].y, ") to (", v[b].x, ", ", v[b].y,
                                    ") sum to ", sum,
                                    " degrees; the meshes must be conforming Delaunay"));
        }
    return joined;
}

} // namespace triangle_utils
