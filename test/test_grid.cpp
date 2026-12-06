// Tests the Voronoi, triangle, and hybrid grids: cells are clockwise and,
// but for some hybrid cells, convex, do not overlap, cover the mesh, write
// each vertex once, and connect centers perpendicular to their shared faces;
// a hybrid grid centers a cell on each feature vertex, grows its Voronoi
// cells past obtuse triangles, and needs ghost nodes only where its zones
// meet; its cells are simple, with their centers inside. Face lines and
// polygons lie on Voronoi faces for their whole length, corners and ends
// included, in either direction, and the faces of the cell pairs they
// separate, for HFB, are those faces. Clipped cells end at the boundary
// where a triangle on it is obtuse.

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "features.hpp"
#include "error.hpp"
#include "geometry.hpp"
#include "ghost_nodes.hpp"
#include "grid.hpp"
#include "layers.hpp"

using namespace triangle_utils;

namespace
{

constexpr double TOLERANCE = 1e-9;
constexpr double AQUIFER = 1.0;
constexpr double LAKE = 2.0;

// A square with a lake, a river, a well, and a square hole, meshed with
// conforming Delaunay triangles.
Mesh valley_mesh()
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 0.0, 1});
    geometry.polygons.push_back({{{6.0, 6.0}, {8.5, 6.0}, {8.5, 8.5}, {6.0, 8.5}}, 0.0, 2});
    geometry.hole_polygons.push_back({{{6.0, 1.5}, {8.0, 1.5}, {8.0, 3.0}, {6.0, 3.0}}});
    geometry.lines.push_back({{{2.0, 0.0}, {3.0, 5.0}, {2.5, 10.0}}, 0.5, 3});
    geometry.points.push_back({4.5, 4.5});
    // the river divides the aquifer, so it has a region on each side
    geometry.regions.push_back({{1.0, 1.0}, AQUIFER, 0.0});
    geometry.regions.push_back({{5.0, 1.0}, AQUIFER, 0.0});
    geometry.regions.push_back({{7.0, 7.0}, LAKE, 0.1});
    MeshOptions options;
    options.maximum_area = 0.3;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    return generate_mesh(geometry, options);
}

// A linear congruential generator, the same on every compiler.
struct Random
{
    unsigned long long state;

    double next()
    {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) / 9007199254740992.0;
    }
};

// Nearly equilateral triangles, every angle under 90 degrees, in rows, with
// segments marked 2 along the middle row.
Mesh acute_mesh()
{
    constexpr int columns = 12, rows = 8;
    const double height = std::sqrt(3.0) / 2.0;
    Mesh mesh;
    auto index = [&](int i, int j) { return j * (columns + 1) + i; };
    for (int j = 0; j <= rows; j++)
        for (int i = 0; i <= columns; i++)
        {
            const bool edge = i == 0 || i == columns || j == 0 || j == rows;
            // moved a little inside, so centroids and circumcenters differ
            const double dx = edge ? 0.0 : 0.04 * std::sin(7.0 * i + 3.0 * j);
            const double dy = edge ? 0.0 : 0.04 * std::cos(5.0 * i + 11.0 * j);
            mesh.vertices.push_back({i + (j % 2 == 1 ? 0.5 : 0.0) + dx, j * height + dy});
        }
    for (int j = 0; j < rows; j++)
        for (int i = 0; i < columns; i++)
            if (j % 2 == 0)
            {
                mesh.triangles.push_back({index(i, j), index(i + 1, j), index(i, j + 1)});
                mesh.triangles.push_back({index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)});
            }
            else
            {
                mesh.triangles.push_back({index(i, j), index(i + 1, j + 1), index(i, j + 1)});
                mesh.triangles.push_back({index(i, j), index(i + 1, j), index(i + 1, j + 1)});
            }
    for (int i = 0; i < columns; i++)
    {
        mesh.segments.push_back({index(i, rows / 2), index(i + 1, rows / 2)});
        mesh.segment_markers.push_back(2);
    }
    return mesh;
}

// The vertex of each cell around one, and whether each triangle has one.
std::pair<std::vector<int>, std::vector<char>> voronoi_parts(const Grid & grid, const Mesh & mesh)
{
    std::vector<char> around(mesh.vertices.size(), 0);
    std::vector<int> vertices;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        if (grid.around_vertex[cell])
        {
            around[grid.sources[cell]] = 1;
            vertices.push_back(grid.sources[cell]);
        }
    std::vector<char> touched(mesh.triangles.size(), 0);
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        for (const int vertex : mesh.triangles[triangle])
            touched[triangle] = touched[triangle] || around[vertex];
    return {vertices, touched};
}

double cross(const Point & a, const Point & b, const Point & c);

// Whether a cell's sides cross or touch only at their shared corners and do
// not double back, and, for a cell from a triangle, its center is inside it,
// off its sides and corners; a Voronoi cell on the boundary is centered on
// its side.
bool simple_with_center_inside(const Grid & grid, std::size_t cell)
{
    std::vector<Point> corners;
    for (const int vertex : grid.cells[cell]) corners.push_back(grid.vertices[vertex]);
    const std::size_t n = corners.size();
    // a cross product this small, for sides this long, is on one line
    auto on_line = [](double product, double length)
    { return std::abs(product) <= 1e-12 * length * length; };
    for (std::size_t i = 0; i < n; i++)
    {
        const Point & a = corners[i];
        const Point & b = corners[(i + 1) % n];
        const Point & c = corners[(i + 2) % n];
        const double length = std::hypot(b.x - a.x, b.y - a.y) + std::hypot(c.x - b.x, c.y - b.y);
        // the next side turning back along this one
        if (on_line(cross(a, b, c), length) &&
            (b.x - a.x) * (c.x - b.x) + (b.y - a.y) * (c.y - b.y) < 0.0)
            return false;
    }
    for (std::size_t i = 0; i < n; i++)
        for (std::size_t j = i + 1; j < n; j++)
        {
            if (j == i + 1 || (i == 0 && j == n - 1)) continue;
            const Point & a = corners[i];
            const Point & b = corners[(i + 1) % n];
            const Point & c = corners[j];
            const Point & d = corners[(j + 1) % n];
            const double ab_c = cross(a, b, c), ab_d = cross(a, b, d);
            const double cd_a = cross(c, d, a), cd_b = cross(c, d, b);
            const double length =
                std::hypot(b.x - a.x, b.y - a.y) + std::hypot(d.x - c.x, d.y - c.y);
            if (on_line(ab_c, length) && on_line(ab_d, length))
            {
                // on one line, they cross only if they overlap along it
                const double ux = b.x - a.x, uy = b.y - a.y;
                const double c_along = (c.x - a.x) * ux + (c.y - a.y) * uy;
                const double d_along = (d.x - a.x) * ux + (d.y - a.y) * uy;
                if (std::max(std::min(c_along, d_along), 0.0) <
                    std::min(std::max(c_along, d_along), ux * ux + uy * uy))
                    return false;
                continue;
            }
            if (ab_c * ab_d <= 0.0 && cd_a * cd_b <= 0.0) return false;
        }
    if (grid.around_vertex[cell]) return true;
    const Point & center = grid.centers[cell];
    int crossings = 0;
    for (std::size_t i = 0; i < n; i++)
    {
        const Point & a = corners[i];
        const Point & b = corners[(i + 1) % n];
        if ((a.y > center.y) != (b.y > center.y) &&
            center.x < a.x + (center.y - a.y) * (b.x - a.x) / (b.y - a.y))
            crossings++;
        const double length = std::hypot(b.x - a.x, b.y - a.y);
        const double along =
            ((center.x - a.x) * (b.x - a.x) + (center.y - a.y) * (b.y - a.y)) / (length * length);
        if (along >= 0.0 && along <= 1.0 && std::abs(cross(a, b, center)) / length < TOLERANCE)
            return false;
    }
    return crossings % 2 == 1;
}

double cross(const Point & a, const Point & b, const Point & c)
{
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

double twice_area(const Grid & grid, std::size_t cell)
{
    const auto & corners = grid.cells[cell];
    double sum = 0.0;
    for (std::size_t i = 0; i < corners.size(); i++)
    {
        const Point & a = grid.vertices[corners[i]];
        const Point & b = grid.vertices[corners[(i + 1) % corners.size()]];
        sum += a.x * b.y - b.x * a.y;
    }
    return sum;
}

// The length of the mesh's boundary: the edges of one triangle.
double boundary_length(const Mesh & mesh)
{
    const auto neighbors = find_neighbors(mesh);
    double length = 0.0;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        for (int corner = 0; corner < 3; corner++)
            if (neighbors[triangle][corner] == NO_NEIGHBOR)
            {
                const Point & a = mesh.vertices[mesh.triangles[triangle][(corner + 1) % 3]];
                const Point & b = mesh.vertices[mesh.triangles[triangle][(corner + 2) % 3]];
                length += std::hypot(b.x - a.x, b.y - a.y);
            }
    return length;
}

// Check that the cells tile the mesh: each is clockwise, the faces are
// shared by at most two cells running opposite ways, the unshared faces
// make up the boundary, and the areas sum to the mesh's. Returns the shared
// faces as (cell, cell, start, end).
std::vector<std::array<int, 4>> check_tiling(const Grid & grid, const Mesh & mesh)
{
    const double scale = std::sqrt(total_area(mesh));
    EXPECT_EQ(grid.cells.size(), grid.centers.size());
    EXPECT_EQ(grid.cells.size(), grid.sources.size());
    EXPECT_EQ(grid.attributes.size(), grid.cells.size() * grid.attribute_count);
    double area = 0.0;
    std::map<std::pair<int, int>, int> faces;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        const auto & corners = grid.cells[cell];
        EXPECT_GE(corners.size(), 3u);
        EXPECT_LT(twice_area(grid, cell), 0.0) << "cell " << cell << " is not clockwise";
        area -= 0.5 * twice_area(grid, cell);
        for (std::size_t i = 0; i < corners.size(); i++)
        {
            const auto face = std::make_pair(corners[i], corners[(i + 1) % corners.size()]);
            EXPECT_EQ(faces.count(face), 0u) << "two cells run along a face the same way";
            faces[face] = static_cast<int>(cell);
        }
    }
    EXPECT_NEAR(area, total_area(mesh), TOLERANCE * total_area(mesh));

    std::vector<std::array<int, 4>> shared;
    double unshared = 0.0;
    for (const auto & [face, cell] : faces)
    {
        const auto other = faces.find({face.second, face.first});
        if (other == faces.end())
        {
            const Point & a = grid.vertices[face.first];
            const Point & b = grid.vertices[face.second];
            unshared += std::hypot(b.x - a.x, b.y - a.y);
        }
        else if (cell < other->second)
            shared.push_back({cell, other->second, face.first, face.second});
    }
    EXPECT_NEAR(unshared, boundary_length(mesh), TOLERANCE * scale);

    // each vertex once
    std::vector<Point> sorted = grid.vertices;
    std::sort(sorted.begin(), sorted.end(), [](const Point & a, const Point & b)
              { return a.x < b.x || (a.x == b.x && a.y < b.y); });
    for (std::size_t i = 0; i + 1 < sorted.size(); i++)
        for (std::size_t j = i + 1; j < sorted.size() && sorted[j].x - sorted[i].x <= 1e-9 * scale;
             j++)
            EXPECT_GT(std::hypot(sorted[j].x - sorted[i].x, sorted[j].y - sorted[i].y),
                      1e-9 * scale);
    return shared;
}

// The distance from a point to a chain.
double chain_distance(const Point & p, const std::vector<Point> & chain, bool closed)
{
    double nearest = HUGE_VAL;
    const std::size_t n = chain.size();
    for (std::size_t k = 0; k < (closed ? n : n - 1); k++)
    {
        const Point & a = chain[k];
        const Point & b = chain[(k + 1) % n];
        const double dx = b.x - a.x, dy = b.y - a.y;
        const double t =
            std::clamp(((p.x - a.x) * dx + (p.y - a.y) * dy) / (dx * dx + dy * dy), 0.0, 1.0);
        nearest = std::min(nearest, std::hypot(p.x - a.x - t * dx, p.y - a.y - t * dy));
    }
    return nearest;
}

// The length of a chain, and the length of the grid's faces on it; faces
// that run on past it are counted in overshoot.
std::pair<double, double> faces_on(const Grid & grid, const std::vector<Point> & chain, bool closed,
                                   int & overshoot)
{
    double length = 0.0;
    for (std::size_t k = 0; k < (closed ? chain.size() : chain.size() - 1); k++)
        length += std::hypot(chain[(k + 1) % chain.size()].x - chain[k].x,
                             chain[(k + 1) % chain.size()].y - chain[k].y);
    double on = 0.0;
    overshoot = 0;
    std::map<std::pair<int, int>, bool> seen;
    for (const auto & cell : grid.cells)
        for (std::size_t i = 0; i < cell.size(); i++)
        {
            const auto edge = std::minmax(cell[i], cell[(i + 1) % cell.size()]);
            if (!seen.emplace(edge, true).second) continue;
            const Point & a = grid.vertices[edge.first];
            const Point & b = grid.vertices[edge.second];
            const Point middle{(a.x + b.x) / 2.0, (a.y + b.y) / 2.0};
            const double near = 1e-6;
            if (chain_distance(middle, chain, closed) > near) continue;
            if (chain_distance(a, chain, closed) < near && chain_distance(b, chain, closed) < near)
                on += std::hypot(b.x - a.x, b.y - a.y);
            else
                overshoot++;
        }
    return {length, on};
}

} // namespace

TEST(Grid, VoronoiCellsTileTheMeshAndAreConvex)
{
    const Mesh mesh = valley_mesh();
    const Grid grid = voronoi_grid(mesh);
    ASSERT_EQ(grid.cells.size(), mesh.vertices.size());
    check_tiling(grid, mesh);
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        const Point & center = mesh.vertices[grid.sources[cell]];
        EXPECT_EQ(grid.centers[cell].x, center.x);
        EXPECT_EQ(grid.centers[cell].y, center.y);
        // clockwise corners turn right; the angle at the cell's own vertex,
        // on the boundary, is skipped, since it is reflex at a hole's corner
        const auto & corners = grid.cells[cell];
        for (std::size_t i = 0; i < corners.size(); i++)
        {
            const Point & a = grid.vertices[corners[i]];
            const Point & b = grid.vertices[corners[(i + 1) % corners.size()]];
            const Point & c = grid.vertices[corners[(i + 2) % corners.size()]];
            if (b.x == center.x && b.y == center.y) continue;
            EXPECT_LE(cross(a, b, c), TOLERANCE) << "cell " << cell << " is not convex";
        }
    }
}

TEST(Grid, VoronoiCentersJoinPerpendicularToTheirFaces)
{
    const Mesh mesh = valley_mesh();
    const Grid grid = voronoi_grid(mesh);
    const auto shared = check_tiling(grid, mesh);
    ASSERT_FALSE(shared.empty());
    for (const auto & [first, second, start, end] : shared)
    {
        const Point & a = grid.centers[first];
        const Point & b = grid.centers[second];
        const Point & p = grid.vertices[start];
        const Point & q = grid.vertices[end];
        const double dx = b.x - a.x, dy = b.y - a.y, fx = q.x - p.x, fy = q.y - p.y;
        EXPECT_LE(std::abs(dx * fx + dy * fy), 1e-6 * std::hypot(dx, dy) * std::hypot(fx, fy));
        // the face crosses the line between the centers at its midpoint
        EXPECT_LT(cross(p, q, a) * cross(p, q, b), 0.0);
    }
}

TEST(Grid, VoronoiCellsTakeTheAttributeOfMostOfTheirArea)
{
    const Mesh mesh = valley_mesh();
    const Grid grid = voronoi_grid(mesh);
    ASSERT_EQ(grid.attribute_count, 1);
    int lake = 0;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        const Point & c = grid.centers[cell];
        const bool inside = c.x > 6.0 && c.x < 8.5 && c.y > 6.0 && c.y < 8.5;
        const bool outside = c.x < 6.0 || c.x > 8.5 || c.y < 6.0 || c.y > 8.5;
        if (inside) EXPECT_EQ(grid.attributes[cell], LAKE);
        if (outside) EXPECT_EQ(grid.attributes[cell], AQUIFER);
        if (grid.attributes[cell] == LAKE) lake++;
    }
    EXPECT_GT(lake, 0);
    // a cell on the shore's corner is mostly outside the lake
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        if (grid.centers[cell].x == 6.0 && grid.centers[cell].y == 6.0)
            EXPECT_EQ(grid.attributes[cell], AQUIFER);
}

// A square lattice of n by n squares, each in two triangles, whose vertices
// move by up to jitter, so neighboring circumcenters nearly coincide.
Mesh lattice(int n, double jitter)
{
    Mesh mesh;
    for (int row = 0; row <= n; row++)
        for (int column = 0; column <= n; column++)
        {
            // a fixed pattern rather than random numbers, so the test repeats
            const double shift = jitter * std::sin(7.0 * row + 3.0 * column);
            const bool inside = row > 0 && row < n && column > 0 && column < n;
            mesh.vertices.push_back(
                {column + (inside ? shift : 0.0), row + (inside ? -shift : 0.0)});
        }
    for (int row = 0; row < n; row++)
        for (int column = 0; column < n; column++)
        {
            const int a = row * (n + 1) + column, b = a + 1, c = a + n + 2, d = a + n + 1;
            mesh.triangles.push_back({a, b, c});
            mesh.triangles.push_back({a, c, d});
        }
    return mesh;
}

// Check a clipped grid: it tiles the mesh, its cells are simple, its
// corners are in the mesh, and its faces are perpendicular to the lines
// between centers.
void check_clipped(const Grid & grid, const Mesh & mesh)
{
    const double scale = std::sqrt(total_area(mesh));
    const auto shared = check_tiling(grid, mesh);
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        EXPECT_TRUE(simple_with_center_inside(grid, cell)) << "cell " << cell;
    for (const Point & corner : grid.vertices)
    {
        bool inside = false;
        for (const auto & t : mesh.triangles)
        {
            const Point &a = mesh.vertices[t[0]], &b = mesh.vertices[t[1]],
                        &c = mesh.vertices[t[2]];
            const double tolerance = -1e-9 * scale * scale;
            inside =
                inside || (cross(a, b, corner) >= tolerance && cross(b, c, corner) >= tolerance &&
                           cross(c, a, corner) >= tolerance);
        }
        EXPECT_TRUE(inside) << "corner " << corner.x << ", " << corner.y;
    }
    for (const auto & [first, second, start, end] : shared)
    {
        const Point & a = grid.centers[first];
        const Point & b = grid.centers[second];
        const Point & p = grid.vertices[start];
        const Point & q = grid.vertices[end];
        const double dx = b.x - a.x, dy = b.y - a.y, fx = q.x - p.x, fy = q.y - p.y;
        EXPECT_LE(std::abs(dx * fx + dy * fy), 1e-6 * std::hypot(dx, dy) * std::hypot(fx, fy));
    }
}

TEST(Grid, ClippedCellsEndAtTheBoundaryWhereTrianglesAreObtuse)
{
    // the triangles on the south and north edges have angles of about 152
    // and 106 degrees at the vertex inside, opposite those edges
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 0.5}, {4.0, 2.0}, {0.0, 2.0}};
    mesh.triangles = {{0, 1, 2}, {1, 3, 2}, {3, 4, 2}, {4, 0, 2}};
    EXPECT_THROW(voronoi_grid(mesh), Error);
    const Grid grid = voronoi_grid(mesh, true);
    ASSERT_EQ(grid.cells.size(), mesh.vertices.size());
    const auto shared = check_tiling(grid, mesh);
    for (const Point & corner : grid.vertices)
    {
        EXPECT_GE(corner.x, -TOLERANCE);
        EXPECT_LE(corner.x, 4.0 + TOLERANCE);
        EXPECT_GE(corner.y, -TOLERANCE);
        EXPECT_LE(corner.y, 2.0 + TOLERANCE);
    }
    for (const auto & [first, second, start, end] : shared)
    {
        const Point & a = grid.centers[first];
        const Point & b = grid.centers[second];
        const Point & p = grid.vertices[start];
        const Point & q = grid.vertices[end];
        const double dx = b.x - a.x, dy = b.y - a.y, fx = q.x - p.x, fy = q.y - p.y;
        EXPECT_LE(std::abs(dx * fx + dy * fy), 1e-9 * std::hypot(dx, dy) * std::hypot(fx, fy));
    }
    // the inside vertex's cell reaches the south and north edges
    std::size_t inside = 0;
    while (grid.sources[inside] != 2) inside++;
    int south = 0, north = 0;
    for (const int corner : grid.cells[inside])
    {
        south += std::abs(grid.vertices[corner].y) <= TOLERANCE;
        north += std::abs(grid.vertices[corner].y - 2.0) <= TOLERANCE;
    }
    EXPECT_EQ(south, 2);
    EXPECT_EQ(north, 2);

    // one obtuse triangle: the obtuse corner's cell reaches the long edge
    Mesh single;
    single.vertices = {{0.0, 0.0}, {10.0, 0.0}, {3.0, 1.0}};
    single.triangles = {{0, 1, 2}};
    const Grid one = voronoi_grid(single, true);
    check_tiling(one, single);

    // a crossing on the circumcenter beside it is one corner
    Mesh coincident;
    coincident.vertices = {{0.0, 0.0}, {30.0, 0.0}, {9.0, 3.0}, {5.0, 5.0}};
    coincident.triangles = {{0, 1, 2}, {0, 2, 3}};
    const Grid merged = voronoi_grid(coincident, true);
    int at = 0;
    for (const Point & corner : merged.vertices)
        at += std::abs(corner.x - 5.0) <= TOLERANCE && std::abs(corner.y) <= TOLERANCE;
    EXPECT_EQ(at, 1);
    check_tiling(merged, coincident);

    // a triangle beside the clipped one whose circumcenter is beyond the
    // edge too is clipped with it
    Mesh beside;
    beside.vertices = {{0.0, 0.0}, {10.0, 0.0}, {3.0, 1.0}, {1.0, 1.0}};
    beside.triangles = {{0, 1, 2}, {0, 2, 3}};
    check_clipped(voronoi_grid(beside, true), beside);
    // an inner triangle's circumcenter beyond a clipped edge
    Mesh inner;
    inner.vertices = {{4.998105982025818, 1.7465217714242698},
                      {4.806145190096268, 4.9610254535438365},
                      {3.0566581874108167, 8.043076207169698},
                      {5.053229983693688, 5.946087624129152}};
    inner.triangles = {{1, 3, 2}, {0, 1, 2}, {1, 0, 3}};
    check_clipped(voronoi_grid(inner, true), inner);

    // a mesh with no such triangle is not changed
    const Mesh valley = valley_mesh();
    const Grid plain = voronoi_grid(valley);
    const Grid clipped = voronoi_grid(valley, true);
    EXPECT_EQ(clipped.cells, plain.cells);
    ASSERT_EQ(clipped.vertices.size(), plain.vertices.size());
    for (std::size_t i = 0; i < plain.vertices.size(); i++)
    {
        EXPECT_EQ(clipped.vertices[i].x, plain.vertices[i].x);
        EXPECT_EQ(clipped.vertices[i].y, plain.vertices[i].y);
    }
}

TEST(Grid, ClippedGridsOfRandomMeshesAreValidOrRefused)
{
    // a square, an L, and a square with a square hole, with a coarse boundary
    // and random points inside
    const std::vector<std::vector<Point>> outlines = {
        {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}},
        {{0.0, 0.0}, {1.0, 0.0}, {1.0, 0.5}, {0.5, 0.5}, {0.5, 1.0}, {0.0, 1.0}},
        {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}}};
    Random random{17};
    int built = 0, refused = 0;
    for (std::size_t shape = 0; shape < outlines.size(); shape++)
        for (int trial = 0; trial < 40; trial++)
        {
            Geometry geometry;
            geometry.polygons.push_back({outlines[shape], 0.25, 1});
            if (shape == 2)
            {
                geometry.hole_polygons.push_back(
                    {{{0.4, 0.4}, {0.6, 0.4}, {0.6, 0.6}, {0.4, 0.6}}, 0.0, 2});
                geometry.holes.push_back({0.5, 0.5});
            }
            for (int point = 0; point < 30; point++)
            {
                const Point p{0.02 + 0.96 * random.next(), 0.02 + 0.96 * random.next()};
                const bool in_l = shape != 1 || p.x < 0.48 || p.y < 0.48;
                const bool off_hole =
                    shape != 2 || std::abs(p.x - 0.5) > 0.12 || std::abs(p.y - 0.5) > 0.12;
                if (in_l && off_hole) geometry.points.push_back(p);
            }
            MeshOptions options;
            options.boundary_points = false;
            const Mesh mesh = generate_mesh(geometry, options);
            try
            {
                const Grid grid = voronoi_grid(mesh, true);
                check_clipped(grid, mesh);
                built++;
            }
            catch (const Error & error)
            {
                // only the clipping refuses: the meshes are Delaunay inside
                EXPECT_NE(std::string(error.what()).find("clipped"), std::string::npos)
                    << error.what();
                refused++;
            }
        }
    EXPECT_GT(built, 3 * refused);
}

TEST(Grid, NearlyCocircularCircumcentersAreOneVertex)
{
    // the exact lattice's cells are squares, which share their corners
    const Grid exact = voronoi_grid(lattice(6, 0.0));
    check_tiling(exact, lattice(6, 0.0));
    for (const double jitter : {1e-12, 1e-9})
    {
        const Mesh mesh = lattice(6, jitter);
        const Grid grid = voronoi_grid(mesh);
        check_tiling(grid, mesh);
        EXPECT_EQ(grid.vertices.size(), exact.vertices.size()) << "jitter " << jitter;
    }
}

TEST(Grid, ReentrantCornerCellIsTheOnlyOneNotConvex)
{
    Geometry geometry;
    geometry.polygons.push_back(
        {{{0.0, 0.0}, {4.0, 0.0}, {4.0, 2.0}, {2.0, 2.0}, {2.0, 4.0}, {0.0, 4.0}}, 0.0, 1});
    MeshOptions options;
    options.maximum_area = 0.2;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    const Mesh mesh = generate_mesh(geometry, options);
    const Grid grid = voronoi_grid(mesh);
    check_tiling(grid, mesh);
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        const auto & corners = grid.cells[cell];
        bool convex = true;
        for (std::size_t i = 0; i < corners.size(); i++)
            if (cross(grid.vertices[corners[i]], grid.vertices[corners[(i + 1) % corners.size()]],
                      grid.vertices[corners[(i + 2) % corners.size()]]) > TOLERANCE)
                convex = false;
        const Point & center = grid.centers[cell];
        EXPECT_EQ(convex, !(center.x == 2.0 && center.y == 2.0)) << "cell " << cell;
    }
}

TEST(Grid, BoundaryVerticesAreCornersOnlyWhereTheBoundaryTurns)
{
    const Mesh mesh = valley_mesh();
    const Grid grid = voronoi_grid(mesh);
    int corners = 0, straight = 0;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        const Point & c = grid.centers[cell];
        const bool on_side = c.x == 0.0 || c.x == 10.0 || c.y == 0.0 || c.y == 10.0;
        if (!on_side) continue;
        const bool at_corner = (c.x == 0.0 || c.x == 10.0) && (c.y == 0.0 || c.y == 10.0);
        const bool listed = std::any_of(
            grid.cells[cell].begin(), grid.cells[cell].end(), [&](int vertex)
            { return grid.vertices[vertex].x == c.x && grid.vertices[vertex].y == c.y; });
        EXPECT_EQ(listed, at_corner) << "cell " << cell;
        (at_corner ? corners : straight)++;
    }
    EXPECT_EQ(corners, 4);
    EXPECT_GT(straight, 0);
}

TEST(Grid, CellsTakeEveryAttributeOfTheirLargerSide)
{
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {0.0, 1.0}};
    mesh.triangles = {{0, 1, 2}, {0, 2, 3}};
    mesh.triangle_attribute_count = 2;
    mesh.triangle_attributes = {1.0, 10.0, 2.0, 20.0};
    const Grid grid = voronoi_grid(mesh);
    ASSERT_EQ(grid.attribute_count, 2);
    // vertices 1 and 3 are each in one triangle
    EXPECT_EQ(grid.attributes[2], 1.0);
    EXPECT_EQ(grid.attributes[3], 10.0);
    EXPECT_EQ(grid.attributes[6], 2.0);
    EXPECT_EQ(grid.attributes[7], 20.0);
}

TEST(Grid, RectangleCellsShareTheirCircumcenter)
{
    // two triangles of a rectangle share a circumcenter, one Voronoi vertex
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {0.0, 1.0}};
    mesh.triangles = {{0, 1, 2}, {0, 2, 3}};
    const Grid grid = voronoi_grid(mesh);
    check_tiling(grid, mesh);
    // the center, the four edge midpoints, and the four corners
    EXPECT_EQ(grid.vertices.size(), 9u);
    for (const auto & cell : grid.cells) EXPECT_EQ(cell.size(), 4u);
}

TEST(Grid, TriangleCellsAreTheTriangles)
{
    Mesh mesh = valley_mesh();
    // a vertex no triangle uses is left out
    mesh.vertices.push_back({20.0, 20.0});
    if (!mesh.vertex_markers.empty()) mesh.vertex_markers.push_back(0);
    for (const TriangleCenter center : {TriangleCenter::CENTROID, TriangleCenter::CIRCUMCENTER})
    {
        const Grid grid = triangle_grid(mesh, center);
        ASSERT_EQ(grid.cells.size(), mesh.triangles.size());
        EXPECT_EQ(grid.vertices.size(), mesh.vertices.size() - 1);
        const auto shared = check_tiling(grid, mesh);
        for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        {
            EXPECT_EQ(grid.sources[cell], static_cast<int>(cell));
            EXPECT_EQ(grid.attributes[cell], mesh.triangle_attributes[cell]);
            const auto & t = mesh.triangles[cell];
            const Point & a = mesh.vertices[t[0]];
            const Point & b = mesh.vertices[t[1]];
            const Point & c = mesh.vertices[t[2]];
            const Point & at = grid.centers[cell];
            if (center == TriangleCenter::CENTROID)
            {
                EXPECT_NEAR(at.x, (a.x + b.x + c.x) / 3.0, TOLERANCE);
                EXPECT_NEAR(at.y, (a.y + b.y + c.y) / 3.0, TOLERANCE);
            }
            else
            {
                const double ra = std::hypot(at.x - a.x, at.y - a.y);
                EXPECT_NEAR(std::hypot(at.x - b.x, at.y - b.y), ra, TOLERANCE * ra);
                EXPECT_NEAR(std::hypot(at.x - c.x, at.y - c.y), ra, TOLERANCE * ra);
            }
        }
        // circumcenters join perpendicular to the faces, as centroids do not
        if (center == TriangleCenter::CIRCUMCENTER)
            for (const auto & [first, second, start, end] : shared)
            {
                const Point & a = grid.centers[first];
                const Point & b = grid.centers[second];
                const Point & p = grid.vertices[start];
                const Point & q = grid.vertices[end];
                const double dx = b.x - a.x, dy = b.y - a.y, fx = q.x - p.x, fy = q.y - p.y;
                EXPECT_LE(std::abs(dx * fx + dy * fy),
                          1e-6 * std::hypot(fx, fy) * std::hypot(fx, fy));
            }
    }
}

TEST(Grid, HybridCellsCoverTheMeshAndCenterOnTheFeatures)
{
    const Mesh mesh = valley_mesh();
    const auto features = feature_vertices(mesh, {3}, 0.5);
    ASSERT_FALSE(features.empty());
    const Grid grid = hybrid_grid(mesh, features, TriangleCenter::CENTROID);
    ASSERT_EQ(grid.around_vertex.size(), grid.cells.size());
    double area = 0.0;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        // clockwise
        EXPECT_LT(twice_area(grid, cell), 0.0) << "cell " << cell;
        area -= 0.5 * twice_area(grid, cell);
    }
    EXPECT_NEAR(area, total_area(mesh), TOLERANCE * total_area(mesh));
    // the cells share their faces, so they connect without overlapping
    EXPECT_NO_THROW(connect_cells(grid));
    std::map<int, std::size_t> around;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        if (grid.around_vertex[cell]) around[grid.sources[cell]] = cell;
    for (const int vertex : features)
    {
        ASSERT_TRUE(around.count(vertex)) << "vertex " << vertex;
        EXPECT_EQ(grid.centers[around[vertex]].x, mesh.vertices[vertex].x);
        EXPECT_EQ(grid.centers[around[vertex]].y, mesh.vertices[vertex].y);
    }
}

TEST(Grid, HybridCellsAreSimpleWithTheirCentersInside)
{
    // meshes of a square with a line, with obtuse triangles, and vertices
    // chosen at random; seeds 815 and 917 made a cell cross itself when an
    // obtuse triangle's circumcenter was taken for its edge's midpoint
    for (unsigned long long seed = 800; seed <= 920; seed++)
    {
        Random random{seed};
        Geometry geometry;
        geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 0.0, 1});
        const Point a{1.0 + 8.0 * random.next(), 1.0 + 8.0 * random.next()};
        const Point b{1.0 + 8.0 * random.next(), 1.0 + 8.0 * random.next()};
        geometry.lines.push_back({{a, b}, 0.3 + 0.5 * random.next(), 3});
        MeshOptions options;
        options.maximum_area = 0.1 + 0.5 * random.next();
        options.minimum_angle = random.next() < 0.5 ? 20.0 : 28.0;
        options.conforming_delaunay = true;
        const Mesh mesh = generate_mesh(geometry, options);
        const double fraction = 0.5 * random.next();
        std::vector<int> chosen;
        for (int vertex = 0; vertex < static_cast<int>(mesh.vertices.size()); vertex++)
            if (random.next() < fraction) chosen.push_back(vertex);
        const Grid grid = hybrid_grid(mesh, chosen, TriangleCenter::CENTROID);
        for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
            EXPECT_TRUE(simple_with_center_inside(grid, cell))
                << "seed " << seed << ", cell " << cell;
    }
}

TEST(Grid, HybridOfAllOrNoVerticesIsTheVoronoiOrTriangleGrid)
{
    const Mesh mesh = valley_mesh();
    std::vector<int> all(mesh.vertices.size());
    for (std::size_t vertex = 0; vertex < all.size(); vertex++)
        all[vertex] = static_cast<int>(vertex);
    const Grid voronoi = voronoi_grid(mesh);
    const Grid every = hybrid_grid(mesh, all, TriangleCenter::CENTROID);
    EXPECT_EQ(every.cells, voronoi.cells);
    ASSERT_EQ(every.vertices.size(), voronoi.vertices.size());
    for (std::size_t vertex = 0; vertex < voronoi.vertices.size(); vertex++)
    {
        EXPECT_EQ(every.vertices[vertex].x, voronoi.vertices[vertex].x);
        EXPECT_EQ(every.vertices[vertex].y, voronoi.vertices[vertex].y);
    }
    const Grid triangles = triangle_grid(mesh, TriangleCenter::CENTROID);
    const Grid none = hybrid_grid(mesh, {}, TriangleCenter::CENTROID);
    ASSERT_EQ(none.cells.size(), triangles.cells.size());
    for (std::size_t cell = 0; cell < none.cells.size(); cell++)
    {
        EXPECT_EQ(none.sources[cell], triangles.sources[cell]);
        EXPECT_EQ(none.around_vertex[cell], 0);
        EXPECT_NEAR(none.centers[cell].x, triangles.centers[cell].x, TOLERANCE);
        EXPECT_NEAR(none.centers[cell].y, triangles.centers[cell].y, TOLERANCE);
    }
}

TEST(Grid, HybridNeedsGhostNodesOnlyWhereItsZonesMeet)
{
    const Mesh mesh = acute_mesh();
    const auto features = feature_vertices(mesh, {2}, 0.0);
    const Grid grid = hybrid_grid(mesh, features, TriangleCenter::CIRCUMCENTER);
    const auto [vertices, touched] = voronoi_parts(grid, mesh);
    // no triangle is obtuse, so the Voronoi cells are those asked for
    EXPECT_EQ(vertices, features);
    // a cell from a triangle with a Voronoi cell's vertex is between the zones
    std::vector<char> between(grid.cells.size(), 0);
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        between[cell] = !grid.around_vertex[cell] && touched[grid.sources[cell]];
    const Connections connections = connect_cells(grid);
    int inside = 0;
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        for (int c = connections.offsets[cell]; c < connections.offsets[cell + 1]; c++)
        {
            const int other = connections.cells[c];
            if (between[cell] || between[other]) continue;
            // inside a zone, the line between the centers is normal to the face
            const double angle = connections.angles[c] * std::numbers::pi / 180.0;
            const Point & a = grid.centers[cell];
            const Point & b = grid.centers[other];
            const double along = (b.x - a.x) * -std::sin(angle) + (b.y - a.y) * std::cos(angle);
            EXPECT_NEAR(along, 0.0, TOLERANCE) << "cells " << cell << " and " << other;
            inside++;
        }
    EXPECT_GT(inside, 0);
    const Layers layers = layer_grid(grid, 1, std::vector<double>(grid.cells.size(), 1.0),
                                     std::vector<double>(grid.cells.size(), 0.0), {}, 0.0);
    const GhostNodes ghost_nodes = layer_ghost_nodes(grid, connections, layers);
    ASSERT_FALSE(ghost_nodes.nodes.empty());
    EXPECT_EQ(ghost_nodes.left_out, 0);
    for (const GhostNode & node : ghost_nodes.nodes)
        EXPECT_TRUE(between[node.cell] || between[node.other])
            << "cells " << node.cell << " and " << node.other;
}

TEST(Grid, HybridVoronoiCellsGrowPastObtuseTriangles)
{
    const Mesh mesh = valley_mesh();
    const auto features = feature_vertices(mesh, {3}, 0.0);
    const Grid grid = hybrid_grid(mesh, features, TriangleCenter::CENTROID);
    const auto [vertices, touched] = voronoi_parts(grid, mesh);
    EXPECT_GT(vertices.size(), features.size());
    for (const int vertex : features)
        EXPECT_TRUE(std::find(vertices.begin(), vertices.end(), vertex) != vertices.end());
    // a triangle with two Voronoi cells' vertices holds its circumcenter
    std::vector<char> around(mesh.vertices.size(), 0);
    for (const int vertex : vertices) around[vertex] = 1;
    for (const auto & t : mesh.triangles)
    {
        if (around[t[0]] + around[t[1]] + around[t[2]] != 2) continue;
        for (int corner = 0; corner < 3; corner++)
        {
            const Point & a = mesh.vertices[t[corner]];
            const Point & b = mesh.vertices[t[(corner + 1) % 3]];
            const Point & c = mesh.vertices[t[(corner + 2) % 3]];
            EXPECT_GE((b.x - a.x) * (c.x - a.x) + (b.y - a.y) * (c.y - a.y), -TOLERANCE);
        }
    }
}

TEST(Grid, FeatureVerticesAreOnOrNearMarkedSegments)
{
    const Mesh mesh = acute_mesh();
    const auto on = feature_vertices(mesh, {2}, 0.0);
    // the middle row's 13 vertices
    EXPECT_EQ(on.size(), 13u);
    EXPECT_TRUE(feature_vertices(mesh, {5}, 1.0).empty());
    // the rows on either side are under a triangle's height away, but for
    // their last vertices, past the segments' end and 1 away
    const auto near = feature_vertices(mesh, {2}, 0.95);
    EXPECT_EQ(near.size(), 13u + 12u + 12u);
    for (const int vertex : on) EXPECT_TRUE(std::binary_search(near.begin(), near.end(), vertex));
}

TEST(Grid, FeatureVerticesNearALongSegmentAreFound)
{
    // a segment a million times longer than the distance
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {1000.0, 1000.0}, {500.0, 500.0005}, {500.0, 501.0}};
    mesh.triangles = {{0, 1, 3}, {0, 2, 1}};
    mesh.segments = {{0, 1}};
    mesh.segment_markers = {2};
    EXPECT_EQ(feature_vertices(mesh, {2}, 0.001), (std::vector<int>{0, 1, 2}));
}

TEST(Grid, FeatureVerticesLeaveOutVerticesInNoTriangle)
{
    // vertex 4, as in a hole of a mesh Triangle wrote without -j, has no cell
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}, {1.0, 0.1}};
    mesh.triangles = {{0, 1, 2}, {0, 2, 3}};
    mesh.segments = {{0, 1}};
    mesh.segment_markers = {5};
    EXPECT_EQ(feature_vertices(mesh, {5}, 0.5), (std::vector<int>{0, 1}));
}

TEST(Grid, HybridAtProjectedCoordinatesHasNoFalseOverlap)
{
    // an equilateral lattice with 1 m sides at UTM coordinates, Voronoi on its
    // left half
    Mesh mesh;
    for (int row = 0; row <= 10; row++)
        for (int column = 0; column <= 10; column++)
            mesh.vertices.push_back(
                {512345.678 + column + 0.5 * row, 4123456.789 + 0.8660254037844386 * row});
    for (int row = 0; row < 10; row++)
        for (int column = 0; column < 10; column++)
        {
            const int a = row * 11 + column;
            mesh.triangles.push_back({a, a + 1, a + 11});
            mesh.triangles.push_back({a + 1, a + 12, a + 11});
        }
    std::vector<int> left;
    for (int vertex = 0; vertex < 121; vertex++)
        if (vertex % 11 < 5) left.push_back(vertex);
    EXPECT_NO_THROW(hybrid_grid(mesh, left, TriangleCenter::CENTROID));
}

TEST(Grid, HybridErrorsGiveTheReason)
{
    const Mesh mesh = acute_mesh();
    auto reason = [](auto && action)
    {
        try
        {
            action();
        }
        catch (const Error & error)
        {
            return std::string(error.what());
        }
        return std::string();
    };
    EXPECT_EQ(reason([&] { hybrid_grid(mesh, {117}, TriangleCenter::CENTROID); }),
              "vertex 117 is not in the mesh, which has 117 vertices");
    EXPECT_EQ(reason([&] { feature_vertices(mesh, {2}, -1.0); }),
              "the distance -1 is not a finite number of at least 0");
}

TEST(Grid, ErrorsGiveTheReason)
{
    auto reason = [](const Mesh & mesh)
    {
        try
        {
            voronoi_grid(mesh);
        }
        catch (const Error & error)
        {
            return std::string(error.what());
        }
        return std::string();
    };
    Mesh obtuse;
    obtuse.vertices = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 0.2}};
    obtuse.triangles = {{0, 1, 2}};
    EXPECT_NE(reason(obtuse).find("the angle opposite the boundary edge from vertex 0 to vertex 1"),
              std::string::npos)
        << reason(obtuse);

    Mesh thin;
    thin.vertices = {{-1.0, 0.0}, {1.0, 0.0}, {0.0, 0.2}, {0.0, -0.2}};
    thin.triangles = {{0, 1, 2}, {1, 0, 3}};
    EXPECT_NE(reason(thin).find("the angles opposite the edge from vertex 0 to vertex 1 sum to"),
              std::string::npos)
        << reason(thin);
    EXPECT_NE(reason(thin).find("conforming Delaunay"), std::string::npos);

    Mesh unused;
    unused.vertices = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}, {5.0, 5.0}};
    unused.triangles = {{0, 1, 2}};
    EXPECT_EQ(reason(unused), "vertex 3 is in no triangle, so it has no cell");

    EXPECT_EQ(reason(Mesh{}), "the mesh has no triangles");

    // two triangles that share only a vertex
    Mesh bow_tie;
    bow_tie.vertices = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}, {0.0, -1.0}};
    bow_tie.triangles = {{0, 1, 2}, {0, 3, 4}};
    EXPECT_EQ(
        reason(bow_tie),
        "vertex 0 is where parts of the mesh meet at a point, so its cell is not one polygon");

    // an angle just over 90 degrees is given with the digits that show it
    Mesh barely;
    barely.vertices = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 0.99999}};
    barely.triangles = {{0, 1, 2}};
    EXPECT_NE(reason(barely).find("is 90.0005729"), std::string::npos) << reason(barely);
}

TEST(Grid, FaceLinesAndPolygonsAreOnVoronoiFaces)
{
    const std::vector<Point> box{{0, 0}, {1000, 0}, {1000, 600}, {0, 600}};
    const std::vector<Point> fault{{100, 100}, {500, 250}, {900, 500}};
    // corners of 76, 86, 90, and 108 degrees
    const std::vector<Point> lake{{600, 300}, {800, 300}, {800, 450}, {650, 500}};
    const std::vector<Point> zigzag{{100, 400}, {250, 550}, {300, 380}, {450, 560}};
    const std::vector<Point> clockwise(lake.rbegin(), lake.rend());
    // a curve digitized every 10, well under the spacing, and a corner just
    // over 90 degrees
    std::vector<Point> curve;
    for (int k = 0; k < 60; k++)
    {
        const double angle = std::numbers::pi + k * std::numbers::pi / 2.0 / 59.0;
        curve.push_back({500.0 + 300.0 * std::cos(angle), 400.0 + 300.0 * std::sin(angle)});
    }
    const double turn = 95.0 * std::numbers::pi / 180.0;
    const std::vector<Point> obtuse{
        {200, 100}, {500, 100}, {500 - 300 * std::cos(turn), 100 + 300 * std::sin(turn)}};
    // a polygon closed by repeating its first point, as a shapefile's is, and
    // a straight fault digitized every 5, which had Triangle loop forever
    std::vector<Point> repeated = lake;
    repeated.push_back(lake.front());
    std::vector<Point> dense;
    for (int k = 0; k <= 80; k++) dense.push_back({200.0 + 5.0 * k, 300.0 + 0.3 * k});
    for (const auto & [chain, closed] :
         {std::pair{fault, false}, std::pair{lake, true}, std::pair{clockwise, true},
          std::pair{zigzag, false}, std::pair{curve, false}, std::pair{obtuse, false},
          std::pair{repeated, true}, std::pair{dense, false}})
    {
        Geometry geometry;
        geometry.polygons.push_back({box, 50.0, 1});
        (closed ? geometry.face_polygons : geometry.face_lines).push_back({chain, 20.0, 0});
        MeshOptions options;
        options.maximum_area = 2000.0;
        options.minimum_angle = 28.0;
        options.conforming_delaunay = true;
        geometry.points = {{950.0, 550.0}};
        const Mesh mesh = generate_mesh(geometry, options);
        // the point and the face vertices stay fixed through the second
        // meshing, the point first
        ASSERT_FALSE(mesh.fixed_vertices.empty());
        EXPECT_EQ(mesh.vertices[mesh.fixed_vertices[0]].x, 950.0);
        EXPECT_EQ(mesh.vertices[mesh.fixed_vertices[0]].y, 550.0);
        for (std::size_t i = 1; i < mesh.fixed_vertices.size(); i++)
            EXPECT_LT(chain_distance(mesh.vertices[mesh.fixed_vertices[i]], chain, closed),
                      20.0 / std::sqrt(2.0) + 1e-9);
        const Grid grid = voronoi_grid(mesh);
        int overshoot = 0;
        const auto [length, on] = faces_on(grid, chain, closed, overshoot);
        EXPECT_NEAR(on, length, 1e-6 * length) << chain.size() << " points, closed " << closed;
        EXPECT_EQ(overshoot, 0);
        // the faces of the pairs the line separates are the faces on it
        std::vector<Point> barrier = chain;
        if (closed && (chain.front().x != chain.back().x || chain.front().y != chain.back().y))
            barrier.push_back(chain.front());
        const Connections connections = connect_cells(grid);
        double width = 0.0;
        for (const CellPair & pair : barrier_pairs(grid, connections, barrier))
            for (int k = connections.offsets[pair.left]; k < connections.offsets[pair.left + 1];
                 k++)
                if (connections.cells[k] == pair.right) width += connections.widths[k];
        EXPECT_NEAR(width, length, 1e-6 * length) << chain.size() << " points, closed " << closed;
        // an open line's faces end at its ends: a cell corner is there
        if (!closed)
            for (const Point & end : {chain.front(), chain.back()})
            {
                double nearest = HUGE_VAL;
                for (const Point & corner : grid.vertices)
                    nearest = std::min(nearest, std::hypot(corner.x - end.x, corner.y - end.y));
                EXPECT_LT(nearest, 1e-6);
            }
    }
}

TEST(Grid, FaceLinesMeetingAtAJunctionAreOnVoronoiFaces)
{
    const std::vector<Point> box{{0, 0}, {1000, 0}, {1000, 600}, {0, 600}};
    const Point junction{500, 300};
    const auto ray = [&](double degrees, bool stepped)
    {
        const double a = degrees * std::numbers::pi / 180.0;
        std::vector<Point> line{junction};
        // a raster outline's short steps near the junction, a jog off the
        // line and back
        if (stepped)
            for (int k = 1; k <= 3; k++)
                line.push_back({junction.x + 2.0 * k * std::cos(a) + (k == 1) * std::sin(a),
                                junction.y + 2.0 * k * std::sin(a) - (k == 1) * std::cos(a)});
        line.push_back({junction.x + 120.0 * std::cos(a), junction.y + 120.0 * std::sin(a)});
        line.push_back(
            {junction.x + 220.0 * std::cos(a + 0.2), junction.y + 220.0 * std::sin(a + 0.2)});
        return line;
    };
    for (const auto & [angles, stepped] : {std::pair{std::vector<double>{0, 120, 240}, false},
                                           std::pair{std::vector<double>{0, 90, 180}, false},
                                           std::pair{std::vector<double>{0, 60, 200}, false},
                                           std::pair{std::vector<double>{10, 100, 190, 280}, false},
                                           std::pair{std::vector<double>{0, 120, 240}, true}})
    {
        Geometry geometry;
        geometry.polygons.push_back({box, 50.0, 1});
        std::vector<std::vector<Point>> lines;
        // the junction is one end of some lines and the other end of others
        for (std::size_t k = 0; k < angles.size(); k++)
        {
            std::vector<Point> line = ray(angles[k], stepped);
            if (k % 2 == 1) std::reverse(line.begin(), line.end());
            geometry.face_lines.push_back({line, 20.0, 0});
            lines.push_back(line);
        }
        MeshOptions options;
        options.maximum_area = 2000.0;
        options.minimum_angle = 28.0;
        options.conforming_delaunay = true;
        const Mesh mesh = generate_mesh(geometry, options);
        const Grid grid = voronoi_grid(mesh);
        const Connections connections = connect_cells(grid);
        for (const auto & line : lines)
        {
            int overshoot = 0;
            const auto [length, on] = faces_on(grid, line, false, overshoot);
            // stepped lines are straightened within a spacing of the junction
            const double tolerance = stepped ? 0.1 * length : 1e-6 * length;
            EXPECT_NEAR(on, length, tolerance) << angles.size() << " lines, stepped " << stepped;
            double width = 0.0;
            for (const CellPair & pair : barrier_pairs(grid, connections, line))
                for (int k = connections.offsets[pair.left]; k < connections.offsets[pair.left + 1];
                     k++)
                    if (connections.cells[k] == pair.right) width += connections.widths[k];
            EXPECT_NEAR(width, length, tolerance) << angles.size() << " lines";
        }
        // the junction is a corner of the cells around it
        double nearest = HUGE_VAL;
        for (const Point & corner : grid.vertices)
            nearest = std::min(nearest, std::hypot(corner.x - junction.x, corner.y - junction.y));
        EXPECT_LT(nearest, 1e-6) << angles.size() << " lines";
    }

    const auto reason = [&](const std::vector<double> & angles, std::vector<double> spacings)
    {
        Geometry geometry;
        geometry.polygons.push_back({box, 50.0, 1});
        for (std::size_t k = 0; k < angles.size(); k++)
            geometry.face_lines.push_back({ray(angles[k], false), spacings[k], 0});
        MeshOptions options;
        options.maximum_area = 2000.0;
        options.conforming_delaunay = true;
        try
        {
            generate_mesh(geometry, options);
        }
        catch (const Error & error)
        {
            return std::string(error.what());
        }
        return std::string();
    };
    EXPECT_NE(reason({0, 40, 200}, {20, 20, 20}).find("at least 50 degrees apart"),
              std::string::npos);
    EXPECT_NE(reason({0, 120, 240}, {20, 20, 25}).find("with different spacings"),
              std::string::npos);
    // a line from the boundary to a junction: one square to the boundary
    // meshes, and one at a slant, whose turn to the boundary is within two
    // spacings of the junction or changes its direction there, is an error
    for (const auto & [start, x, meshes] :
         {std::tuple{Point{0, 300}, 70.0, true}, std::tuple{Point{0, 280}, 45.0, false},
          std::tuple{Point{0, 280}, 70.0, false}})
    {
        Geometry turned;
        turned.polygons.push_back({box, 50.0, 1});
        const Point near{x, 300};
        turned.face_lines.push_back({{start, near}, 20.0, 0});
        for (const double degrees : {60.0, -60.0})
        {
            const double a = degrees * std::numbers::pi / 180.0;
            turned.face_lines.push_back(
                {{near, {near.x + 150.0 * std::cos(a), near.y + 150.0 * std::sin(a)}}, 20.0, 0});
        }
        MeshOptions turned_options;
        turned_options.maximum_area = 2000.0;
        turned_options.conforming_delaunay = true;
        if (meshes)
        {
            EXPECT_NO_THROW(generate_mesh(turned, turned_options));
            continue;
        }
        try
        {
            generate_mesh(turned, turned_options);
            ADD_FAILURE() << "a slanted line to a junction at " << x << " meshed";
        }
        catch (const Error & error)
        {
            EXPECT_NE(std::string(error.what()).find("turn to the boundary"), std::string::npos)
                << error.what();
        }
    }
    // lines exactly 50 degrees apart across the wrap of the angle meet
    EXPECT_EQ(reason({0, 155, -155}, {20, 20, 20}), "");
    // a line too short to reach two spacings from the junction
    Geometry stub;
    stub.polygons.push_back({box, 50.0, 1});
    stub.face_lines.push_back({ray(0, false), 20.0, 0});
    stub.face_lines.push_back({{junction, {530, 300}}, 20.0, 0});
    MeshOptions options;
    options.conforming_delaunay = true;
    EXPECT_THROW(generate_mesh(stub, options), Error);
}

TEST(Grid, SegmentsWithoutMarkersHaveMarkerZero)
{
    Mesh mesh = valley_mesh();
    Mesh zeros = mesh;
    zeros.segment_markers.assign(mesh.segments.size(), 0);
    mesh.segment_markers.clear();
    const auto features = feature_vertices(mesh, {0}, 0.5);
    EXPECT_FALSE(features.empty());
    EXPECT_EQ(features, feature_vertices(zeros, {0}, 0.5));
}
