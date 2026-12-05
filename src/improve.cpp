// Improving a mesh by moving vertices and flipping edges.

#include "improve.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <set>
#include <span>
#include <utility>
#include <vector>

#include "error.hpp"
#include "parallel.hpp"

namespace triangle_utils
{

namespace
{

// the margin, in degrees, by which a move or a flip must improve an angle,
// so neither repeats on rounding alone
constexpr double ANGLE_MARGIN = 1e-9;

// the fractions of the way to its target a vertex is tried at, in turn
constexpr std::array<double, 3> STEP_FRACTIONS = {1.0, 0.5, 0.25};

// the steps, as fractions of the mean length of a vertex's edges, of the
// search around a vertex whose triangles exceed the target angle
constexpr std::array<double, 4> SEARCH_STEPS = {0.2, 0.1, 0.05, 0.02};

// the fewest vertices or triangles worth a thread
constexpr std::size_t ITEMS_PER_THREAD = 2048;

// the vertices whose centroid offsets are summed together, a number that
// does not depend on the threads, so neither does the sum
constexpr std::size_t OFFSET_CHUNK = 4096;

// Twice the signed area of the triangle a, b, c.
double cross(const Point & a, const Point & b, const Point & c)
{
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

// The angle in degrees at a between b and c.
double angle_at(const Point & a, const Point & b, const Point & c)
{
    const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
    return std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy) * 180.0 / std::numbers::pi;
}

Point circumcenter_of(const Point & a, const Point & b, const Point & c)
{
    const double bx = b.x - a.x, by = b.y - a.y, cx = c.x - a.x, cy = c.y - a.y;
    const double d = 2.0 * (bx * cy - by * cx);
    const double b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    return {a.x + (cy * b2 - by * c2) / d, a.y + (bx * c2 - cx * b2) / d};
}

// The centroid and area of the Voronoi cell of a vertex inside the mesh, the
// polygon of its triangles' circumcenters in order around it; false if the
// polygon has no positive area.
bool voronoi_cell(const Mesh & mesh, int vertex, std::span<const int> triangles, Point & centroid,
                  double & area)
{
    const Point & here = mesh.vertices[vertex];
    std::vector<std::pair<double, Point>> corners;
    for (const int triangle : triangles)
    {
        const auto & t = mesh.triangles[triangle];
        const Point & a = mesh.vertices[t[0]];
        const Point & b = mesh.vertices[t[1]];
        const Point & c = mesh.vertices[t[2]];
        const double mx = (a.x + b.x + c.x) / 3.0 - here.x, my = (a.y + b.y + c.y) / 3.0 - here.y;
        corners.emplace_back(std::atan2(my, mx), circumcenter_of(a, b, c));
    }
    std::sort(corners.begin(), corners.end(),
              [](const auto & one, const auto & other) { return one.first < other.first; });
    double twice = 0.0, x = 0.0, y = 0.0;
    for (std::size_t i = 0; i < corners.size(); i++)
    {
        const Point & p = corners[i].second;
        const Point & q = corners[(i + 1) % corners.size()].second;
        // relative to the vertex, to keep the products small
        const double px = p.x - here.x, py = p.y - here.y, qx = q.x - here.x, qy = q.y - here.y;
        const double term = px * qy - qx * py;
        twice += term;
        x += (px + qx) * term;
        y += (py + qy) * term;
    }
    if (!(twice > 0.0)) return false;
    area = 0.5 * twice;
    centroid = {here.x + x / (3.0 * twice), here.y + y / (3.0 * twice)};
    return true;
}

// The triangles around each vertex, in one array.
class Around
{
public:
    explicit Around(const Mesh & mesh) : starts_(mesh.vertices.size() + 1, 0)
    {
        for (const auto & corners : mesh.triangles)
            for (const int vertex : corners) starts_[vertex + 1]++;
        std::partial_sum(starts_.begin(), starts_.end(), starts_.begin());
        triangles_.resize(starts_.back());
        std::vector<std::size_t> next(starts_.begin(), starts_.end() - 1);
        for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
            for (const int vertex : mesh.triangles[triangle])
                triangles_[next[vertex]++] = static_cast<int>(triangle);
    }

    std::span<const int> operator[](std::size_t vertex) const
    {
        return {triangles_.data() + starts_[vertex], starts_[vertex + 1] - starts_[vertex]};
    }

private:
    std::vector<std::size_t> starts_;
    std::vector<int> triangles_;
};

// Whether each vertex is on the boundary, where an edge has one triangle.
std::vector<bool> on_boundary(const Mesh & mesh)
{
    std::vector<bool> boundary(mesh.vertices.size(), false);
    const auto neighbors = find_neighbors(mesh);
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        for (int corner = 0; corner < 3; corner++)
            if (neighbors[triangle][corner] == NO_NEIGHBOR)
            {
                boundary[mesh.triangles[triangle][(corner + 1) % 3]] = true;
                boundary[mesh.triangles[triangle][(corner + 2) % 3]] = true;
            }
    return boundary;
}

// The smallest and largest angles of a set of triangles.
struct Shape
{
    double smallest = 180.0;
    double largest = 0.0;
};

void add_triangle(Shape & shape, const Point & a, const Point & b, const Point & c)
{
    for (const double angle : {angle_at(a, b, c), angle_at(b, c, a), angle_at(c, a, b)})
    {
        shape.smallest = std::min(shape.smallest, angle);
        shape.largest = std::max(shape.largest, angle);
    }
}

// Whether a new area for a triangle would exceed its area limit, where it
// has a positive one, and its current area, so a triangle over its limit
// may still shrink.
bool over_limit(const Mesh & mesh, int triangle, double area, double current)
{
    return !mesh.triangle_area_limits.empty() && mesh.triangle_area_limits[triangle] > 0.0 &&
           area > mesh.triangle_area_limits[triangle] && area > current;
}

// Whether two triangles carry the same attributes and area limit, so an
// edge between them can be flipped without changing either.
bool same_values(const Mesh & mesh, int first, int second)
{
    const std::size_t count = static_cast<std::size_t>(mesh.triangle_attribute_count);
    for (std::size_t attribute = 0; attribute < count; attribute++)
        if (mesh.triangle_attributes[first * count + attribute] !=
            mesh.triangle_attributes[second * count + attribute])
            return false;
    return mesh.triangle_area_limits.empty() ||
           mesh.triangle_area_limits[first] == mesh.triangle_area_limits[second];
}

// Whether the edge of a triangle opposite a corner is not a segment, joins
// triangles of the same values, and is not locally Delaunay.
bool flippable(const Mesh & mesh, const std::set<std::pair<int, int>> & segments,
               const std::vector<std::array<int, 3>> & neighbors, std::size_t first, int corner)
{
    const int second = neighbors[first][corner];
    if (second == NO_NEIGHBOR) return false;
    const auto & one = mesh.triangles[first];
    const int c = one[corner];
    const int a = one[(corner + 1) % 3];
    const int b = one[(corner + 2) % 3];
    if (segments.contains(std::minmax(a, b)) || !same_values(mesh, static_cast<int>(first), second))
        return false;
    int d = -1;
    for (const int vertex : mesh.triangles[second])
        if (vertex != a && vertex != b) d = vertex;
    const auto & v = mesh.vertices;
    return angle_at(v[c], v[a], v[b]) + angle_at(v[d], v[b], v[a]) > 180.0 + ANGLE_MARGIN;
}

// The triangles with an edge to flip, in order, found on several threads;
// one without stays so until a neighbor flips.
std::vector<std::size_t> needing_flips(const Mesh & mesh,
                                       const std::set<std::pair<int, int>> & segments,
                                       const std::vector<std::array<int, 3>> & neighbors)
{
    std::vector<char> needs(mesh.triangles.size(), 0);
    parallel_ranges(mesh.triangles.size(), ITEMS_PER_THREAD,
                    [&](int, std::size_t first, std::size_t last)
                    {
                        for (std::size_t triangle = first; triangle < last; triangle++)
                            for (int corner = 0; corner < 3 && !needs[triangle]; corner++)
                                needs[triangle] =
                                    flippable(mesh, segments, neighbors, triangle, corner);
                    });
    std::vector<std::size_t> found;
    for (std::size_t triangle = 0; triangle < needs.size(); triangle++)
        if (needs[triangle]) found.push_back(triangle);
    return found;
}

// Flip edges that are not segments until every one is locally Delaunay: the
// two angles opposite it sum to at most 180 degrees.
void flip_to_delaunay(Mesh & mesh, const std::set<std::pair<int, int>> & segments,
                      std::vector<std::array<int, 3>> & neighbors)
{
    // each flip reduces the sum of the opposite angles below 180 degrees, so
    // the passes end; the limit guards against a mesh where they do not
    constexpr int MAX_PASSES = 10000;
    // the neighbor of a triangle across the edge opposite its vertex
    const auto across = [&](int triangle, int vertex)
    {
        const auto & corners = mesh.triangles[triangle];
        for (int k = 0; k < 3; k++)
            if (corners[k] == vertex) return neighbors[triangle][k];
        return NO_NEIGHBOR;
    };
    // point an outer triangle's neighbor at a new triangle
    const auto retarget = [&](int outer, int from, int to)
    {
        if (outer == NO_NEIGHBOR) return;
        for (int & neighbor : neighbors[outer])
            if (neighbor == from) neighbor = to;
    };
    // an edge whose two triangles did not change keeps its test, so a pass
    // after the first checks only the triangles flipped and those beside them
    std::vector<std::size_t> checked = needing_flips(mesh, segments, neighbors);
    std::vector<bool> changed(mesh.triangles.size(), false);
    std::vector<std::size_t> flips;
    for (int pass = 0; pass < MAX_PASSES; pass++)
    {
        bool flipped = false;
        for (const std::size_t first : checked)
        {
            for (int corner = 0; corner < 3 && !changed[first]; corner++)
            {
                const int second = neighbors[first][corner];
                if (second == NO_NEIGHBOR || changed[second] ||
                    !flippable(mesh, segments, neighbors, first, corner))
                    continue;
                auto & one = mesh.triangles[first];
                auto & other = mesh.triangles[second];
                // the first triangle is c, a, b with the edge a-b opposite c;
                // the second runs b to a, with d opposite
                const int c = one[corner];
                const int a = one[(corner + 1) % 3];
                const int b = one[(corner + 2) % 3];
                int d = -1;
                for (const int vertex : other)
                    if (vertex != a && vertex != b) d = vertex;
                const auto & v = mesh.vertices;
                // the flipped triangles must both be counterclockwise
                if (!(cross(v[c], v[a], v[d]) > 0.0 && cross(v[d], v[b], v[c]) > 0.0)) continue;
                // the two share an area limit, which both flipped triangles must meet
                const double larger =
                    0.5 * std::max(cross(v[c], v[a], v[b]), cross(v[d], v[b], v[a]));
                if (over_limit(mesh, static_cast<int>(first), 0.5 * cross(v[c], v[a], v[d]),
                               larger) ||
                    over_limit(mesh, static_cast<int>(first), 0.5 * cross(v[d], v[b], v[c]),
                               larger))
                    continue;
                const int first_index = static_cast<int>(first);
                const int beside_ca = neighbors[first][(corner + 2) % 3];
                const int beside_bc = neighbors[first][(corner + 1) % 3];
                const int beside_ad = across(second, b);
                const int beside_db = across(second, a);
                one = {c, a, d};
                other = {d, b, c};
                neighbors[first] = {beside_ad, second, beside_ca};
                neighbors[second] = {beside_bc, first_index, beside_db};
                retarget(beside_ad, second, first_index);
                retarget(beside_bc, first_index, second);
                changed[first] = changed[second] = true;
                flips.push_back(first);
                flips.push_back(static_cast<std::size_t>(second));
                flipped = true;
            }
        }
        if (!flipped) return;
        checked.clear();
        for (const std::size_t triangle : flips)
        {
            changed[triangle] = false;
            checked.push_back(triangle);
            for (const int neighbor : neighbors[triangle])
                if (neighbor != NO_NEIGHBOR) checked.push_back(static_cast<std::size_t>(neighbor));
        }
        flips.clear();
        std::sort(checked.begin(), checked.end());
        checked.erase(std::unique(checked.begin(), checked.end()), checked.end());
    }
}

// The centroid offsets, given the triangles around each vertex and the
// boundary vertices.
CentroidOffsets offsets_of(const Mesh & mesh, const std::vector<bool> & skipped,
                           const Around & around, const std::vector<bool> & boundary)
{
    const std::size_t chunks = (mesh.vertices.size() + OFFSET_CHUNK - 1) / OFFSET_CHUNK;
    std::vector<CentroidOffsets> parts(chunks);
    parallel_ranges(
        chunks, 1,
        [&](int, std::size_t first, std::size_t last)
        {
            for (std::size_t chunk = first; chunk < last; chunk++)
            {
                CentroidOffsets & part = parts[chunk];
                const std::size_t end = std::min(mesh.vertices.size(), (chunk + 1) * OFFSET_CHUNK);
                for (std::size_t vertex = chunk * OFFSET_CHUNK; vertex < end; vertex++)
                {
                    if (boundary[vertex] || around[vertex].empty() ||
                        (!skipped.empty() && skipped[vertex]))
                        continue;
                    Point centroid;
                    double area = 0.0;
                    if (!voronoi_cell(mesh, static_cast<int>(vertex), around[vertex], centroid,
                                      area))
                        continue;
                    const Point & here = mesh.vertices[vertex];
                    const double offset =
                        std::hypot(centroid.x - here.x, centroid.y - here.y) / std::sqrt(area);
                    part.mean += offset;
                    part.largest = std::max(part.largest, offset);
                    part.count++;
                }
            }
        });
    CentroidOffsets offsets;
    for (const auto & part : parts)
    {
        offsets.mean += part.mean;
        offsets.largest = std::max(offsets.largest, part.largest);
        offsets.count += part.count;
    }
    if (offsets.count > 0) offsets.mean /= offsets.count;
    return offsets;
}

// The vertices that move, in groups of which no two share a triangle, each
// given the lowest group none of its neighbors is in.
std::vector<std::vector<std::size_t>> colors_of(const Mesh & mesh, const std::vector<bool> & fixed,
                                                const Around & around)
{
    std::vector<int> color(mesh.vertices.size(), -1);
    std::vector<std::vector<std::size_t>> groups;
    std::vector<bool> taken;
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
    {
        if (fixed[vertex] || around[vertex].empty()) continue;
        taken.assign(groups.size() + 1, false);
        for (const int triangle : around[vertex])
            for (const int neighbor : mesh.triangles[triangle])
                if (color[neighbor] >= 0) taken[color[neighbor]] = true;
        const auto chosen =
            static_cast<std::size_t>(std::find(taken.begin(), taken.end(), false) - taken.begin());
        if (chosen == groups.size()) groups.emplace_back();
        color[vertex] = static_cast<int>(chosen);
        groups[chosen].push_back(vertex);
    }
    return groups;
}

} // namespace

CentroidOffsets centroid_offsets(const Mesh & mesh, const std::vector<bool> & skipped)
{
    return offsets_of(mesh, skipped, Around(mesh), on_boundary(mesh));
}

Mesh improve_mesh(const Mesh & mesh, const ImproveOptions & options)
{
    if (!(options.maximum_angle == 0.0 ||
          (options.maximum_angle > 60.0 && options.maximum_angle < 180.0)))
        throw Error(message("the maximum angle is ", options.maximum_angle,
                            ", but it must be 0 or over 60 and under 180 degrees"));
    if (!(options.minimum_angle >= 0.0 && options.minimum_angle <= 60.0))
        throw Error(message("the minimum angle is ", options.minimum_angle,
                            ", but it must be 0 to 60 degrees"));
    if (options.iterations < 0)
        throw Error(
            message("the iterations are ", options.iterations, ", but they must be at least 0"));
    if (options.smoothing == Smoothing::VORONOI &&
        !(options.damping > 0.0 && options.damping <= 1.0))
        throw Error(
            message("the damping is ", options.damping, ", but it must be over 0 and at most 1"));
    if (!(options.tolerance >= 0.0 && std::isfinite(options.tolerance)))
        throw Error(message("the tolerance is ", options.tolerance,
                            ", but it must be finite and at least 0"));
    if (mesh.triangles.empty()) throw Error("the mesh has no triangles to improve");
    check_sizes(mesh);
    check_triangles(mesh);

    Mesh result = mesh;
    std::set<std::pair<int, int>> segments;
    std::vector<bool> fixed(result.vertices.size(), false);
    for (const auto & segment : result.segments)
    {
        segments.insert(std::minmax(segment[0], segment[1]));
        fixed[segment[0]] = fixed[segment[1]] = true;
    }
    for (const int vertex : result.fixed_vertices) fixed[vertex] = true;
    // a vertex where triangles with different attributes or area limits meet,
    // which marks the edge of a region even without a segment
    {
        std::vector<int> first(result.vertices.size(), -1);
        for (std::size_t triangle = 0; triangle < result.triangles.size(); triangle++)
            for (const int vertex : result.triangles[triangle])
            {
                if (first[vertex] < 0)
                    first[vertex] = static_cast<int>(triangle);
                else if (!same_values(result, first[vertex], static_cast<int>(triangle)))
                    fixed[vertex] = true;
            }
    }
    const auto boundary = on_boundary(result);
    // the edges a Voronoi grid needs the angle opposite of at most 90 degrees,
    // so the circumcenter stays in the mesh: segments and the boundary
    std::set<std::pair<int, int>> constrained = segments;
    // kept current as edges flip, since moving a vertex changes no neighbor
    auto neighbors = find_neighbors(result);
    {
        for (std::size_t triangle = 0; triangle < result.triangles.size(); triangle++)
            for (int corner = 0; corner < 3; corner++)
                if (neighbors[triangle][corner] == NO_NEIGHBOR)
                    constrained.insert(std::minmax(result.triangles[triangle][(corner + 1) % 3],
                                                   result.triangles[triangle][(corner + 2) % 3]));
    }
    // the ends of the constrained edges, which a flip never changes
    std::vector<bool> constrained_end(result.vertices.size(), false);
    for (const auto & [a, b] : constrained) constrained_end[a] = constrained_end[b] = true;
    for (std::size_t vertex = 0; vertex < result.vertices.size(); vertex++)
        if (boundary[vertex]) fixed[vertex] = true;
    if (options.fix_beside_fixed)
    {
        std::vector<bool> chosen(result.vertices.size(), false);
        for (const int vertex : result.fixed_vertices) chosen[vertex] = true;
        for (const auto & corners : result.triangles)
            if (chosen[corners[0]] || chosen[corners[1]] || chosen[corners[2]])
                for (const int vertex : corners) fixed[vertex] = true;
    }

    // the smallest angle a move may leave: the option, or the mesh's own
    Shape whole;
    for (const auto & corners : result.triangles)
        add_triangle(whole, result.vertices[corners[0]], result.vertices[corners[1]],
                     result.vertices[corners[2]]);
    const double floor = options.minimum_angle > 0.0 ? options.minimum_angle : whole.smallest;
    const double target = options.maximum_angle;
    const bool voronoi = options.smoothing == Smoothing::VORONOI;

    for (int iteration = 0; iteration < options.iterations; iteration++)
    {
        flip_to_delaunay(result, segments, neighbors);
        // the triangles around each vertex, and the mean edge length
        const Around around(result);
        double total_length = 0.0;
        for (const auto & corners : result.triangles)
        {
            for (int corner = 0; corner < 3; corner++)
            {
                const Point & a = result.vertices[corners[corner]];
                const Point & b = result.vertices[corners[(corner + 1) % 3]];
                total_length += std::hypot(b.x - a.x, b.y - a.y);
            }
        }
        const double mean_length = total_length / (3.0 * result.triangles.size());
        // the vertices that move, so fixed ones cannot keep it from stopping
        if (voronoi)
        {
            const auto offsets = offsets_of(result, fixed, around, boundary);
            if (offsets.count > 0 && offsets.mean <= options.tolerance) break;
        }

        // the corners of the triangles with a constrained edge, so only a
        // vertex beside one looks for those edges
        std::vector<bool> beside_constrained(voronoi ? result.vertices.size() : 0, false);
        if (voronoi)
            for (const auto & corners : result.triangles)
                for (int corner = 0; corner < 3; corner++)
                {
                    const int a = corners[corner], b = corners[(corner + 1) % 3];
                    if (constrained_end[a] && constrained_end[b] &&
                        constrained.contains(std::minmax(a, b)))
                        for (const int c : corners) beside_constrained[c] = true;
                }
        // move a vertex and return how far it moved; it reads only its own
        // triangles and the fixed ends of constrained edges near it
        const auto move_vertex = [&](std::size_t vertex) -> double
        {
            const Point here = result.vertices[vertex];
            // the mean length of the vertex's edges, the scale of its moves
            double local_length = 0.0;
            int edge_count = 0;
            for (const int triangle : around[vertex])
                for (const int corner : result.triangles[triangle])
                    if (corner != static_cast<int>(vertex))
                    {
                        const Point & other = result.vertices[corner];
                        local_length += std::hypot(other.x - here.x, other.y - here.y);
                        edge_count++;
                    }
            local_length /= edge_count;
            // the shape of the triangles around the vertex with it at a
            // point, or none if a triangle would not be counterclockwise or
            // would exceed its area limit
            auto shape_with = [&](const Point & at, Shape & shape)
            {
                const double minimum_area = 1e-12 * local_length * local_length;
                for (const int triangle : around[vertex])
                {
                    std::array<Point, 3> points;
                    for (int corner = 0; corner < 3; corner++)
                    {
                        const int index = result.triangles[triangle][corner];
                        points[corner] =
                            index == static_cast<int>(vertex) ? at : result.vertices[index];
                    }
                    const double twice_area = cross(points[0], points[1], points[2]);
                    if (twice_area <= minimum_area) return false;
                    const auto & corners = result.triangles[triangle];
                    const double current =
                        0.5 * cross(result.vertices[corners[0]], result.vertices[corners[1]],
                                    result.vertices[corners[2]]);
                    if (over_limit(result, triangle, 0.5 * twice_area, current)) return false;
                    add_triangle(shape, points[0], points[1], points[2]);
                }
                return true;
            };
            // the worst angle to reduce first: the excess over the target,
            // then the smallest angle
            auto excess = [&](const Shape & shape)
            { return target > 0.0 ? std::max(shape.largest, target) : 0.0; };

            // the largest angle over 90 degrees the vertex at a point subtends
            // over a constrained edge near it, which a flip could make the
            // edge's opposite angle
            std::set<std::pair<int, int>> near_edges;
            bool near_constrained = false;
            if (voronoi)
                for (const int triangle : around[vertex])
                    for (const int neighbor : result.triangles[triangle])
                        near_constrained = near_constrained || beside_constrained[neighbor];
            if (near_constrained)
                for (const int triangle : around[vertex])
                    for (const int neighbor : result.triangles[triangle])
                        for (const int other : around[neighbor])
                        {
                            const auto & corners = result.triangles[other];
                            for (int corner = 0; corner < 3; corner++)
                            {
                                const auto edge =
                                    std::minmax(corners[corner], corners[(corner + 1) % 3]);
                                if (edge.first != static_cast<int>(vertex) &&
                                    edge.second != static_cast<int>(vertex) &&
                                    constrained.contains(edge))
                                    near_edges.insert(edge);
                            }
                        }
            auto opposite_excess = [&](const Point & at)
            {
                double largest = 90.0;
                for (const auto & [a, b] : near_edges)
                    largest =
                        std::max(largest, angle_at(at, result.vertices[a], result.vertices[b]));
                return largest;
            };
            Shape now;
            // a vertex whose triangles are already degenerate stays put
            if (!shape_with(here, now)) return 0.0;

            Point goal;
            if (options.smoothing == Smoothing::LAPLACIAN)
            {
                std::set<int> ring;
                for (const int triangle : around[vertex])
                    for (const int corner : result.triangles[triangle])
                        if (corner != static_cast<int>(vertex)) ring.insert(corner);
                for (const int neighbor : ring)
                {
                    goal.x += result.vertices[neighbor].x / ring.size();
                    goal.y += result.vertices[neighbor].y / ring.size();
                }
            }
            else if (voronoi)
            {
                double area = 0.0;
                if (!voronoi_cell(result, static_cast<int>(vertex), around[vertex], goal, area))
                    return 0.0;
                goal.x = here.x + options.damping * (goal.x - here.x);
                goal.y = here.y + options.damping * (goal.y - here.y);
            }
            else
            {
                double area_sum = 0.0;
                for (const int triangle : around[vertex])
                {
                    const auto & corners = result.triangles[triangle];
                    const Point & a = result.vertices[corners[0]];
                    const Point & b = result.vertices[corners[1]];
                    const Point & c = result.vertices[corners[2]];
                    const double area = 0.5 * cross(a, b, c);
                    goal.x += area * (a.x + b.x + c.x) / 3.0;
                    goal.y += area * (a.y + b.y + c.y) / 3.0;
                    area_sum += area;
                }
                goal.x /= area_sum;
                goal.y /= area_sum;
            }

            // whether the vertex at a point is better than now
            auto better = [&](const Point & at, Shape & then)
            {
                // the floor, or the vertex's own smallest angle if that is
                // lower, so a vertex beside a triangle below the floor can
                // still move without making it worse
                const double local_floor = std::min(floor, now.smallest);
                if (!shape_with(at, then) || then.smallest < local_floor - ANGLE_MARGIN)
                    return false;
                // a move toward the cell's centroid need only not worsen the
                // excess over the target
                if (voronoi)
                    return excess(then) <= excess(now) + ANGLE_MARGIN &&
                           opposite_excess(at) <= opposite_excess(here) + ANGLE_MARGIN;
                return excess(then) < excess(now) - ANGLE_MARGIN ||
                       (excess(then) <= excess(now) + ANGLE_MARGIN &&
                        then.smallest > now.smallest + ANGLE_MARGIN);
            };
            bool moved = false;
            Point best = here;
            for (const double fraction : STEP_FRACTIONS)
            {
                const Point at{here.x + fraction * (goal.x - here.x),
                               here.y + fraction * (goal.y - here.y)};
                Shape then;
                if (!better(at, then)) continue;
                best = at;
                moved = true;
                break;
            }
            // over the target, the smoothing may not reduce the largest angle,
            // so search steps in eight directions, shrinking, for the best move
            // (not for Voronoi smoothing, where the angles only limit the moves)
            if (!moved && !voronoi && target > 0.0 && now.largest > target + ANGLE_MARGIN)
            {
                Shape best_shape = now;
                for (const double size : SEARCH_STEPS)
                {
                    for (int direction = 0; direction < 8; direction++)
                    {
                        const double theta = direction * std::numbers::pi / 4.0;
                        const Point at{here.x + size * local_length * std::cos(theta),
                                       here.y + size * local_length * std::sin(theta)};
                        Shape then;
                        if (!better(at, then)) continue;
                        if (excess(then) < excess(best_shape) - ANGLE_MARGIN ||
                            (excess(then) <= excess(best_shape) + ANGLE_MARGIN &&
                             then.smallest > best_shape.smallest + ANGLE_MARGIN) ||
                            !moved)
                        {
                            best = at;
                            best_shape = then;
                            moved = true;
                        }
                    }
                    if (moved) break;
                }
            }
            if (!moved) return 0.0;
            result.vertices[vertex] = best;
            return std::hypot(best.x - here.x, best.y - here.y);
        };
        double largest_move = 0.0;
        if (voronoi)
        {
            // no two vertices of a color share a triangle, so a color's
            // vertices move at once with the same result in any order
            for (const auto & group : colors_of(result, fixed, around))
            {
                std::vector<double> largest(thread_count(), 0.0);
                parallel_ranges(group.size(), ITEMS_PER_THREAD,
                                [&](int thread, std::size_t first, std::size_t last)
                                {
                                    for (std::size_t i = first; i < last; i++)
                                        largest[thread] =
                                            std::max(largest[thread], move_vertex(group[i]));
                                });
                for (const double move : largest) largest_move = std::max(largest_move, move);
            }
        }
        else
            for (std::size_t vertex = 0; vertex < result.vertices.size(); vertex++)
                if (!fixed[vertex] && !around[vertex].empty())
                    largest_move = std::max(largest_move, move_vertex(vertex));
        // Voronoi smoothing stops on the centroid offsets instead
        if (voronoi ? largest_move == 0.0 : largest_move <= options.tolerance * mean_length) break;
    }
    flip_to_delaunay(result, segments, neighbors);
    result.neighbors = std::move(neighbors);
    return result;
}

} // namespace triangle_utils
