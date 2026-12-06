// The geometry of basins meshed on their own and joined with their divides on
// cell faces.

#include "basins.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

#include "error.hpp"

namespace triangle_utils
{

namespace
{

// the distance, in pair radii, within which a circumcenter is on a divide and
// two circumcenters are one cell corner
constexpr double CORNER_TOLERANCE = 1e-6;

// the most triangles a part between divides may have and still be split
// evenly between basins
constexpr std::size_t SMALL_PART = 4;

using Key = std::pair<double, double>;

Key key(const Point & point)
{
    return {point.x, point.y};
}

// Whether a point is inside a polygon, by crossings.
bool inside(const Point & point, const std::vector<Point> & polygon)
{
    bool in = false;
    for (std::size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++)
    {
        const Point & a = polygon[i];
        const Point & b = polygon[j];
        if ((a.y > point.y) != (b.y > point.y) &&
            point.x < a.x + (point.y - a.y) * (b.x - a.x) / (b.y - a.y))
            in = !in;
    }
    return in;
}

// The distance from a point to an open line.
double distance_to(const Point & point, const std::vector<Point> & line)
{
    double nearest = HUGE_VAL;
    for (std::size_t k = 0; k + 1 < line.size(); k++)
    {
        const Point & a = line[k];
        const Point & b = line[k + 1];
        const double dx = b.x - a.x, dy = b.y - a.y;
        const double length = dx * dx + dy * dy;
        double t = length > 0.0 ? ((point.x - a.x) * dx + (point.y - a.y) * dy) / length : 0.0;
        t = std::clamp(t, 0.0, 1.0);
        nearest = std::min(nearest, std::hypot(point.x - a.x - t * dx, point.y - a.y - t * dy));
    }
    return nearest;
}

// The circumcenter of a triangle.
Point circumcenter(const Point & a, const Point & b, const Point & c)
{
    const double bx = b.x - a.x, by = b.y - a.y, cx = c.x - a.x, cy = c.y - a.y;
    const double d = 2.0 * (bx * cy - by * cx);
    const double b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    return {a.x + (cy * b2 - by * c2) / d, a.y + (bx * c2 - cx * b2) / d};
}

// The basin's points counterclockwise, without a closing repeat.
std::vector<Point> counterclockwise(const Chain & basin, std::size_t item)
{
    std::vector<Point> points = basin.points;
    if (points.size() > 3 && points.front().x == points.back().x &&
        points.front().y == points.back().y)
        points.pop_back();
    if (points.size() < 3)
        throw Error(message("basin ", item, " has ", points.size(),
                            " points, but at least 3 are "
                            "needed"));
    double area = 0.0;
    for (std::size_t k = 0; k < points.size(); k++)
    {
        const Point & a = points[k];
        const Point & b = points[(k + 1) % points.size()];
        if (!std::isfinite(a.x) || !std::isfinite(a.y))
            throw Error(message("basin ", item, " has a coordinate that is not finite"));
        const Point & o = points[0];
        area += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
    }
    if (area == 0.0) throw Error(message("basin ", item, " has no area"));
    if (area < 0.0) std::reverse(points.begin(), points.end());
    return points;
}

// The ring the edges of the basins that no other basin shares make.
std::vector<Point> outer_ring(const std::vector<std::vector<Point>> & basins)
{
    std::map<std::pair<Key, Key>, std::size_t> edges;
    for (const auto & points : basins)
        for (std::size_t k = 0; k < points.size(); k++)
            edges[{key(points[k]), key(points[(k + 1) % points.size()])}]++;
    std::map<Key, Key> following;
    std::size_t count = 0;
    for (const auto & [edge, uses] : edges)
    {
        if (edges.count({edge.second, edge.first})) continue;
        if (uses > 1 || !following.emplace(edge.first, edge.second).second)
            throw Error(message("the basins overlap or their outline touches itself at (",
                                edge.first.first, ", ", edge.first.second, ")"));
        count++;
    }
    if (following.empty()) throw Error("the basins have no outer boundary");
    std::vector<Point> ring;
    Key at = following.begin()->first;
    do
    {
        ring.push_back({at.first, at.second});
        const auto next = following.find(at);
        if (next == following.end() || ring.size() > count)
            throw Error("the basins' outline is not closed; basins must share their common edges "
                        "point for point");
        at = next->second;
    } while (at != following.begin()->first);
    if (ring.size() != count)
        throw Error("the basins do not cover one polygon without holes; they must share their "
                    "common edges point for point");
    return ring;
}

} // namespace

std::vector<Chain> shared_divides(const std::vector<Chain> & basins, double spacing)
{
    if (!(spacing > 0.0 && std::isfinite(spacing)))
        throw Error(message("the spacing is ", spacing, ", but it must be positive"));
    // the points, each once, and the basins of each edge between two
    std::map<Key, int> index;
    std::vector<Point> points;
    const auto number = [&](const Point & point)
    {
        const auto [found, added] = index.try_emplace(key(point), static_cast<int>(points.size()));
        if (added) points.push_back(point);
        return found->second;
    };
    std::map<std::pair<int, int>, std::vector<std::size_t>> edges;
    for (std::size_t basin = 0; basin < basins.size(); basin++)
    {
        auto ring = basins[basin].points;
        for (const Point & point : ring)
            if (!std::isfinite(point.x) || !std::isfinite(point.y))
                throw Error(message("basin ", basin, " has a coordinate that is not finite"));
        if (ring.size() > 1 && key(ring.front()) == key(ring.back())) ring.pop_back();
        for (std::size_t i = 0; i < ring.size(); i++)
        {
            const int a = number(ring[i]), b = number(ring[(i + 1) % ring.size()]);
            if (a == b) continue;
            auto & beside = edges[std::minmax(a, b)];
            if (beside.empty() || beside.back() != basin) beside.push_back(basin);
        }
    }
    // the shared edges at each point
    std::vector<std::vector<int>> next(points.size());
    for (const auto & [edge, beside] : edges)
    {
        if (beside.size() > 2)
            throw Error(message("the edge from (", points[edge.first].x, ", ", points[edge.first].y,
                                ") to (", points[edge.second].x, ", ", points[edge.second].y,
                                ") is in ", beside.size(),
                                " basins, but an edge can be in at most 2"));
        if (beside.size() == 2)
        {
            next[edge.first].push_back(edge.second);
            next[edge.second].push_back(edge.first);
        }
    }
    // each divide from a junction, then from the boundary, to the next end
    std::set<std::pair<int, int>> used;
    std::vector<Chain> divides;
    const auto walk = [&](int start)
    {
        for (const int first : next[start])
        {
            if (used.contains(std::minmax(start, first))) continue;
            Chain divide{{points[start]}, spacing, 0};
            int previous = start, here = first;
            used.insert(std::minmax(start, first));
            while (true)
            {
                divide.points.push_back(points[here]);
                if (next[here].size() != 2) break;
                const int after = next[here][0] == previous ? next[here][1] : next[here][0];
                // a divide is between the same two basins along its length
                if (used.contains(std::minmax(here, after)) ||
                    edges.at(std::minmax(here, after)) != edges.at(std::minmax(start, first)))
                    break;
                used.insert(std::minmax(here, after));
                previous = here;
                here = after;
            }
            divides.push_back(std::move(divide));
        }
    };
    for (std::size_t point = 0; point < points.size(); point++)
        if (next[point].size() > 2) walk(static_cast<int>(point));
    for (std::size_t point = 0; point < points.size(); point++)
        if (next[point].size() == 1) walk(static_cast<int>(point));
    // and from where the basins on either side change
    for (std::size_t point = 0; point < points.size(); point++)
        if (next[point].size() == 2 &&
            edges.at(std::minmax(static_cast<int>(point), next[point][0])) !=
                edges.at(std::minmax(static_cast<int>(point), next[point][1])))
            walk(static_cast<int>(point));
    // a shared edge left is on a loop with no end, around a basin inside another
    for (std::size_t point = 0; point < points.size(); point++)
        for (const int other : next[point])
            if (!used.contains(std::minmax(static_cast<int>(point), other)))
                throw Error(message("the divide through (", points[point].x, ", ", points[point].y,
                                    ") is a loop; a basin must not be inside another"));
    return divides;
}

std::vector<Geometry> basin_geometries(const std::vector<Chain> & basins,
                                       const std::vector<Chain> & divides)
{
    if (basins.size() < 2)
        throw Error(message("there are ", basins.size(), " basins, but at least 2 are needed"));
    if (divides.empty()) throw Error("there are no divides");
    std::vector<std::vector<Point>> outlines;
    for (std::size_t basin = 0; basin < basins.size(); basin++)
        outlines.push_back(counterclockwise(basins[basin], basin));
    double spacing = HUGE_VAL;
    for (std::size_t divide = 0; divide < divides.size(); divide++)
    {
        if (!(divides[divide].spacing > 0.0 && std::isfinite(divides[divide].spacing)))
            throw Error(message("divide ", divide, " has a spacing of ", divides[divide].spacing,
                                ", but it must be positive"));
        spacing = std::min(spacing, divides[divide].spacing);
    }
    // one mesh of the domain with the divides as face lines places their
    // vertex pairs, and, with no refinement, has no other vertices near them
    Geometry whole;
    whole.polygons.push_back({outer_ring(outlines), spacing, 0});
    // the divides follow edges two basins share
    std::map<std::pair<Key, Key>, int> edge_uses;
    for (const auto & points : outlines)
        for (std::size_t k = 0; k < points.size(); k++)
            edge_uses[std::minmax(key(points[k]), key(points[(k + 1) % points.size()]))]++;
    std::vector<std::array<Point, 2>> shared;
    std::set<Key> shared_points;
    for (const auto & [edge, uses] : edge_uses)
        if (uses == 2)
        {
            shared.push_back({Point{edge.first.first, edge.first.second},
                              Point{edge.second.first, edge.second.second}});
            shared_points.insert(edge.first);
            shared_points.insert(edge.second);
        }
    const auto on_shared = [&](const Point & point)
    {
        if (shared_points.contains(key(point))) return true;
        for (const auto & edge : shared)
            if (distance_to(point, {edge[0], edge[1]}) <= CORNER_TOLERANCE * spacing) return true;
        return false;
    };
    for (std::size_t divide = 0; divide < divides.size(); divide++)
    {
        const auto & points = divides[divide].points;
        for (std::size_t k = 0; k < points.size(); k++)
        {
            const Point & point = points[k];
            bool on = on_shared(point);
            // and between its points, unless they are a shared edge's ends
            if (on && k + 1 < points.size() &&
                !(edge_uses.contains(std::minmax(key(point), key(points[k + 1]))) &&
                  edge_uses.at(std::minmax(key(point), key(points[k + 1]))) == 2))
                on = on_shared(
                    {0.5 * (point.x + points[k + 1].x), 0.5 * (point.y + points[k + 1].y)});
            if (!on)
                throw Error(message("divide ", divide, " near (", point.x, ", ", point.y,
                                    ") is not on an edge two basins share"));
        }
    }
    whole.face_lines = divides;
    std::vector<PlacedFaceLine> placed;
    const Mesh mesh = generate_mesh(whole, MeshOptions{}, placed);
    const auto & neighbors = mesh.neighbors;
    if (neighbors.size() != mesh.triangles.size())
        throw Error("the mesh of the basins has no neighbors");
    const std::size_t triangle_count = mesh.triangles.size();
    std::vector<bool> face_vertex(mesh.vertices.size(), false);
    for (const int vertex : mesh.fixed_vertices) face_vertex[vertex] = true;

    // the triangles of face vertices around a cell corner on a divide, and the
    // corner and the divides it is on
    double radius = HUGE_VAL;
    for (const PlacedFaceLine & line : placed) radius = std::min(radius, line.radius);
    const double tolerance = CORNER_TOLERANCE * radius;
    std::vector<Point> centers(triangle_count);
    std::vector<std::size_t> on_divide;
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
    {
        const auto & corners = mesh.triangles[triangle];
        if (!face_vertex[corners[0]] || !face_vertex[corners[1]] || !face_vertex[corners[2]])
            continue;
        centers[triangle] = circumcenter(mesh.vertices[corners[0]], mesh.vertices[corners[1]],
                                         mesh.vertices[corners[2]]);
        for (const PlacedFaceLine & line : placed)
            if (distance_to(centers[triangle], line.points) <= tolerance)
            {
                on_divide.push_back(triangle);
                break;
            }
    }
    // triangles with the same circumcenter are one group
    constexpr std::size_t NONE = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> group_of(triangle_count, NONE);
    std::sort(on_divide.begin(), on_divide.end(),
              [&](std::size_t a, std::size_t b) { return centers[a].x < centers[b].x; });
    std::vector<Point> group_centers;
    std::vector<double> group_radii;
    for (std::size_t first = 0; first < on_divide.size(); first++)
    {
        const std::size_t triangle = on_divide[first];
        if (group_of[triangle] != NONE) continue;
        group_of[triangle] = group_centers.size();
        const Point & center = centers[triangle];
        for (std::size_t k = first + 1;
             k < on_divide.size() && centers[on_divide[k]].x - center.x <= tolerance; k++)
            if (group_of[on_divide[k]] == NONE &&
                std::hypot(centers[on_divide[k]].x - center.x,
                           centers[on_divide[k]].y - center.y) <= tolerance)
                group_of[on_divide[k]] = group_centers.size();
        const Point & corner = mesh.vertices[mesh.triangles[triangle][0]];
        group_centers.push_back(center);
        group_radii.push_back(std::hypot(corner.x - center.x, corner.y - center.y));
    }

    // the other triangles, in parts the groups separate, each in one basin
    std::vector<std::size_t> part_of(triangle_count, NONE);
    std::vector<std::size_t> part_basins;
    std::vector<std::vector<std::size_t>> part_ties;
    for (std::size_t first = 0; first < triangle_count; first++)
    {
        if (group_of[first] != NONE || part_of[first] != NONE) continue;
        const std::size_t part = part_basins.size();
        std::vector<std::size_t> in_basin(basins.size(), 0);
        std::size_t size = 0;
        std::vector<std::size_t> stack{first};
        part_of[first] = part;
        while (!stack.empty())
        {
            const std::size_t triangle = stack.back();
            stack.pop_back();
            size++;
            const auto & corners = mesh.triangles[triangle];
            Point centroid;
            for (const int corner : corners)
            {
                centroid.x += mesh.vertices[corner].x / 3.0;
                centroid.y += mesh.vertices[corner].y / 3.0;
            }
            for (std::size_t basin = 0; basin < basins.size(); basin++)
                if (inside(centroid, outlines[basin]))
                {
                    in_basin[basin]++;
                    break;
                }
            for (const int neighbor : neighbors[triangle])
            {
                if (neighbor < 0) continue;
                const auto next = static_cast<std::size_t>(neighbor);
                if (group_of[next] != NONE || part_of[next] != NONE) continue;
                part_of[next] = part;
                stack.push_back(next);
            }
        }
        // a small part split evenly between basins, as at a junction, is
        // resolved below from the parts beside it
        const std::size_t most = *std::max_element(in_basin.begin(), in_basin.end());
        std::vector<std::size_t> tied;
        for (std::size_t basin = 0; basin < basins.size(); basin++)
            if (in_basin[basin] == most) tied.push_back(basin);
        if (2 * most <= size && (tied.size() == 1 || most == 0 || size > SMALL_PART))
        {
            const Point & at = mesh.vertices[mesh.triangles[first][0]];
            throw Error(message("the part of the domain between divides near (", at.x, ", ", at.y,
                                ") is not mostly in one basin; each basin must be bounded by "
                                "divides and the outer boundary"));
        }
        part_basins.push_back(tied.size() == 1 ? tied[0] : NONE);
        part_ties.push_back(std::move(tied));
    }
    // a tied part takes the lowest-numbered tied basin of a part across a
    // group from it, or else the lowest-numbered tied basin
    std::vector<std::set<std::size_t>> group_parts(group_centers.size());
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
    {
        if (group_of[triangle] == NONE) continue;
        for (const int neighbor : neighbors[triangle])
            if (neighbor >= 0 && part_of[neighbor] != NONE)
                group_parts[group_of[triangle]].insert(part_of[neighbor]);
    }
    for (std::size_t part = 0; part < part_basins.size(); part++)
    {
        if (part_basins[part] != NONE) continue;
        const auto & tied = part_ties[part];
        std::size_t chosen = NONE;
        for (const auto & parts : group_parts)
        {
            if (!parts.count(part)) continue;
            for (const std::size_t other : parts)
                if (other != part && part_basins[other] != NONE &&
                    std::find(tied.begin(), tied.end(), part_basins[other]) != tied.end())
                    chosen = std::min(chosen, part_basins[other]);
        }
        part_basins[part] = chosen != NONE ? chosen : tied.front();
    }
    for (std::size_t basin = 0; basin < basins.size(); basin++)
        if (std::find(part_basins.begin(), part_basins.end(), basin) == part_basins.end())
            throw Error(message("basin ", basin,
                                " has no part of the domain between divides; each basin must "
                                "be bounded by divides and the outer boundary"));

    // each group goes wholly to the lowest-numbered basin of the parts its
    // triangles touch, or, with none, of the groups beside it
    std::vector<std::size_t> group_basins(group_centers.size(), NONE);
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
    {
        if (group_of[triangle] == NONE) continue;
        for (const int neighbor : neighbors[triangle])
            if (neighbor >= 0 && part_of[neighbor] != NONE)
                group_basins[group_of[triangle]] =
                    std::min(group_basins[group_of[triangle]], part_basins[part_of[neighbor]]);
    }
    for (bool changed = true; changed;)
    {
        changed = false;
        std::vector<std::size_t> found(group_centers.size(), NONE);
        for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
        {
            const std::size_t group = group_of[triangle];
            if (group == NONE || group_basins[group] != NONE) continue;
            for (const int neighbor : neighbors[triangle])
                if (neighbor >= 0 && group_of[neighbor] != NONE)
                    found[group] = std::min(found[group], group_basins[group_of[neighbor]]);
        }
        for (std::size_t group = 0; group < group_centers.size(); group++)
            if (found[group] != NONE)
            {
                group_basins[group] = found[group];
                changed = true;
            }
    }
    std::vector<std::size_t> basin_of(triangle_count);
    for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
    {
        if (part_of[triangle] != NONE)
        {
            basin_of[triangle] = part_basins[part_of[triangle]];
            continue;
        }
        const std::size_t basin = group_basins[group_of[triangle]];
        if (basin == NONE)
        {
            const Point & at = group_centers[group_of[triangle]];
            throw Error(message("the cell corner on a divide at (", at.x, ", ", at.y,
                                ") is beside no basin"));
        }
        basin_of[triangle] = basin;
    }

    std::vector<Geometry> geometries(basins.size());
    for (std::size_t basin = 0; basin < basins.size(); basin++)
    {
        // the ring from the edges no other triangle of the basin shares, each
        // counterclockwise
        std::map<int, int> following;
        std::vector<bool> used(mesh.vertices.size(), false);
        for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
        {
            if (basin_of[triangle] != basin) continue;
            const auto & corners = mesh.triangles[triangle];
            for (int k = 0; k < 3; k++)
            {
                used[corners[k]] = true;
                const int neighbor = neighbors[triangle][k];
                if (neighbor >= 0 && basin_of[neighbor] == basin) continue;
                const int from = corners[(k + 1) % 3];
                if (!following.emplace(from, corners[(k + 2) % 3]).second)
                {
                    const Point & at = mesh.vertices[from];
                    throw Error(message("basin ", basin, "'s mesh touches itself at (", at.x, ", ",
                                        at.y, "); it must be one polygon"));
                }
            }
        }
        std::vector<int> ring{following.begin()->first};
        for (auto next = following.find(ring.back());
             next != following.end() && next->second != ring.front() &&
             ring.size() <= following.size();
             next = following.find(ring.back()))
            ring.push_back(next->second);
        if (ring.size() != following.size() || following.find(ring.back()) == following.end() ||
            following.find(ring.back())->second != ring.front())
            throw Error(message("basin ", basin,
                                "'s mesh is not one polygon without holes; its divides must "
                                "bound it, at least two spacings apart"));

        Geometry & geometry = geometries[basin];
        Chain polygon{{}, 0.0, basins[basin].marker};
        std::vector<bool> on_ring(mesh.vertices.size(), false);
        for (const int vertex : ring)
        {
            polygon.points.push_back(mesh.vertices[vertex]);
            on_ring[vertex] = true;
        }
        geometry.polygons.push_back(polygon);
        // the pairs on its own side of a divide whose corners it takes
        for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
            if (used[vertex] && face_vertex[vertex] && !on_ring[vertex])
                geometry.points.push_back(mesh.vertices[vertex]);
        // the corners of the groups that share a vertex with the basin
        for (std::size_t line = 0; line < placed.size(); line++)
        {
            DivideFaces faces{placed[line].points, placed[line].radius, {}, {}};
            std::vector<bool> taken(group_centers.size(), false);
            for (std::size_t triangle = 0; triangle < triangle_count; triangle++)
            {
                const std::size_t group = group_of[triangle];
                if (group == NONE || taken[group]) continue;
                const auto & corners = mesh.triangles[triangle];
                if (!used[corners[0]] && !used[corners[1]] && !used[corners[2]]) continue;
                if (distance_to(group_centers[group], placed[line].points) > tolerance) continue;
                taken[group] = true;
                faces.corners.push_back(group_centers[group]);
                faces.corner_radii.push_back(group_radii[group]);
            }
            if (!faces.corners.empty()) geometry.divide_faces.push_back(std::move(faces));
        }
    }
    return geometries;
}

} // namespace triangle_utils
