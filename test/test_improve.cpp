// Tests improving a mesh by moving vertices: the smallest angle does not
// decrease, fixed and boundary vertices do not move, the area is kept,
// obtuse triangles are removed toward a maximum angle, and Voronoi smoothing
// moves vertices toward their cells' centroids, the same on any threads.
// Vertices opposite obtuse boundary edges move onto them, unless fixed.

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "error.hpp"
#include "geometry.hpp"
#include "grid.hpp"
#include "improve.hpp"
#include "parallel.hpp"
#include "refine.hpp"

using namespace triangle_utils;

namespace
{

constexpr double TOLERANCE = 1e-9;

Geometry polygon_geometry()
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0},
                                  {10.0, 0.0},
                                  {10.0, 3.0},
                                  {7.0, 3.0},
                                  {6.0, 8.0},
                                  {2.0, 9.0},
                                  {1.0, 4.0},
                                  {0.0, 2.0}},
                                 0.0,
                                 4});
    return geometry;
}

double smallest_angle(const Mesh & mesh)
{
    double smallest = 180.0;
    for (const auto & corners : mesh.triangles)
    {
        for (int corner = 0; corner < 3; corner++)
        {
            const Point & a = mesh.vertices[corners[corner]];
            const Point & b = mesh.vertices[corners[(corner + 1) % 3]];
            const Point & c = mesh.vertices[corners[(corner + 2) % 3]];
            const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
            smallest =
                std::min(smallest, std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy) *
                                       180.0 / 3.14159265358979323846);
        }
    }
    return smallest;
}

void check_mesh(const Mesh & mesh, double area)
{
    check_sizes(mesh);
    check_triangles(mesh);
    check_neighbors(mesh);
    EXPECT_NEAR(total_area(mesh), area, TOLERANCE * area);
}

// The corners with an obtuse angle, as (vertex, triangle) pairs.
std::vector<std::pair<int, int>> obtuse_corners(const Mesh & mesh, double limit)
{
    std::vector<std::pair<int, int>> corners;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        for (int corner = 0; corner < 3; corner++)
        {
            const Point & a = mesh.vertices[t[corner]];
            const Point & b = mesh.vertices[t[(corner + 1) % 3]];
            const Point & c = mesh.vertices[t[(corner + 2) % 3]];
            const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
            if (std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy) * 180.0 /
                    3.14159265358979323846 >
                limit)
                corners.push_back({t[corner], static_cast<int>(triangle)});
        }
    }
    return corners;
}

// Whether each vertex is on the boundary, where an edge has one triangle.
std::vector<bool> on_boundary(const Mesh & mesh)
{
    std::vector<bool> boundary(mesh.vertices.size(), false);
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        for (int corner = 0; corner < 3; corner++)
            if (mesh.neighbors[triangle][corner] == NO_NEIGHBOR)
            {
                boundary[mesh.triangles[triangle][(corner + 1) % 3]] = true;
                boundary[mesh.triangles[triangle][(corner + 2) % 3]] = true;
            }
    return boundary;
}

template <typename Action> std::string error_message(Action && action)
{
    try
    {
        action();
    }
    catch (const Error & error)
    {
        return error.what();
    }
    return "";
}

} // namespace

TEST(Improve, ObtuseTrianglesAwayFromTheBoundaryAreRemoved)
{
    MeshOptions mesh_options;
    mesh_options.minimum_angle = 30.0;
    mesh_options.maximum_area = 0.5;
    const Mesh mesh = generate_mesh(polygon_geometry(), mesh_options);
    RefineOptions refine_options;
    refine_options.minimum_angle = 30.0;
    refine_options.maximum_angle = 100.0;
    const Mesh refined = refine_mesh(mesh, refine_options);
    const std::vector<bool> boundary = on_boundary(refined);
    ASSERT_GT(obtuse_corners(refined, 90.0).size(), 0u);

    for (const Smoothing smoothing : {Smoothing::LAPLACIAN, Smoothing::CENTROIDAL})
    {
        ImproveOptions options;
        options.smoothing = smoothing;
        options.maximum_angle = 90.0;
        const Mesh improved = improve_mesh(refined, options);
        check_mesh(improved, 58.0);
        EXPECT_GE(smallest_angle(improved), smallest_angle(refined) - TOLERANCE);
        EXPECT_LT(count_angles_over(improved, 90.0), count_angles_over(refined, 90.0));
        // what remains is obtuse at a boundary point where two triangles meet,
        // whose angles sum to 180 degrees, which moving vertices cannot change
        for (const auto & [vertex, triangle] : obtuse_corners(improved, 90.0))
            EXPECT_TRUE(boundary[vertex]) << "obtuse at interior vertex " << vertex;
        // boundary and segment vertices do not move
        for (std::size_t vertex = 0; vertex < refined.vertices.size(); vertex++)
        {
            if (!boundary[vertex]) continue;
            EXPECT_EQ(improved.vertices[vertex].x, refined.vertices[vertex].x);
            EXPECT_EQ(improved.vertices[vertex].y, refined.vertices[vertex].y);
        }
        EXPECT_EQ(improved.segments, refined.segments);
    }
}

TEST(Improve, ALowerMinimumAngleRemovesMoreObtuseTriangles)
{
    // the user guide's valley, meshed at 30 degrees and refined: some obtuse
    // triangles can be removed only by taking an angle below 30 degrees,
    // which a lower minimum angle allows
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0},
                                  {4000.0, 0.0},
                                  {4600.0, 2200.0},
                                  {4200.0, 6000.0},
                                  {2600.0, 8000.0},
                                  {600.0, 7600.0},
                                  {0.0, 4000.0}},
                                 200.0,
                                 1});
    geometry.lines.push_back({{{1800.0, 7840.0},
                               {1900.0, 6500.0},
                               {2300.0, 5200.0},
                               {2100.0, 3800.0},
                               {2500.0, 2400.0},
                               {2600.0, 1000.0},
                               {2400.0, 0.0}},
                              50.0,
                              2});
    geometry.polygons.push_back(
        {{{700.0, 5200.0}, {1300.0, 4700.0}, {1500.0, 5400.0}, {1200.0, 6200.0}, {700.0, 6000.0}},
         60.0,
         3});
    geometry.regions.push_back({{500.0, 1000.0}, 1.0, 0.0});
    geometry.regions.push_back({{4000.0, 1000.0}, 1.0, 0.0});
    geometry.regions.push_back({{1100.0, 5400.0}, 2.0, 3600.0});
    for (const Point & well : {Point{3300.0, 4400.0}, Point{1000.0, 2000.0}, Point{3400.0, 1500.0}})
        geometry.rings.push_back({well, 50.0, 16, 3.0, 300.0, 4});
    MeshOptions mesh_options;
    mesh_options.minimum_angle = 30.0;
    mesh_options.maximum_area = 40000.0;
    const Mesh mesh = generate_mesh(geometry, mesh_options);
    RefineOptions refine_options;
    refine_options.minimum_angle = 30.0;
    refine_options.maximum_angle = 100.0;
    const Mesh refined = refine_mesh(mesh, refine_options);

    ImproveOptions options;
    options.maximum_angle = 90.0;
    const Mesh kept = improve_mesh(refined, options);
    options.minimum_angle = 25.0;
    const Mesh traded = improve_mesh(refined, options);
    EXPECT_GE(smallest_angle(kept), smallest_angle(refined) - TOLERANCE);
    EXPECT_GE(smallest_angle(traded), 25.0 - TOLERANCE);
    EXPECT_LT(count_angles_over(traded, 90.0), count_angles_over(kept, 90.0));
    for (const int vertex : refined.fixed_vertices)
    {
        EXPECT_EQ(traded.vertices[vertex].x, refined.vertices[vertex].x);
        EXPECT_EQ(traded.vertices[vertex].y, refined.vertices[vertex].y);
    }
}

TEST(Improve, SmallestAngleIncreasesAndFixedVerticesStay)
{
    // a mesh without a minimum angle, with a well's ring and a point
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 1.0, 1});
    geometry.rings.push_back({{4.0, 6.0}, 0.5, 8, 2.0, 0.0, 3});
    geometry.points.push_back({7.0, 3.0});
    MeshOptions mesh_options;
    mesh_options.maximum_area = 0.5;
    const Mesh mesh = generate_mesh(geometry, mesh_options);
    ASSERT_EQ(mesh.fixed_vertices.size(), 2u);

    const Mesh improved = improve_mesh(mesh, {});
    check_mesh(improved, 100.0);
    EXPECT_GT(smallest_angle(improved), smallest_angle(mesh) + 0.5);
    for (const int vertex : mesh.fixed_vertices)
    {
        EXPECT_EQ(improved.vertices[vertex].x, mesh.vertices[vertex].x);
        EXPECT_EQ(improved.vertices[vertex].y, mesh.vertices[vertex].y);
    }
    EXPECT_EQ(improved.fixed_vertices, mesh.fixed_vertices);
    EXPECT_EQ(improved.triangle_attributes.size(), mesh.triangle_attributes.size());
    // the ring's triangles keep its attribute: the region is bounded by its
    // polygon, which is a segment
    double ring_area = 0.0;
    for (std::size_t triangle = 0; triangle < improved.triangles.size(); triangle++)
        if (improved.triangle_attributes[triangle] == 2.0)
            ring_area += signed_area(improved, triangle);
    double original_ring_area = 0.0;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        if (mesh.triangle_attributes[triangle] == 2.0)
            original_ring_area += signed_area(mesh, triangle);
    EXPECT_NEAR(ring_area, original_ring_area, TOLERANCE);
}

TEST(Improve, AreaLimitsHolesRegionsAndFixedVerticesAreKept)
{
    // a hole polygon with a point inside it, which the hole removes, and a
    // region with an area limit on each side of a line
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 1.0, 1});
    geometry.hole_polygons.push_back({{{6.0, 6.0}, {8.0, 6.0}, {8.0, 8.0}, {6.0, 8.0}}});
    geometry.points.push_back({7.0, 7.0});
    geometry.points.push_back({2.0, 8.0});
    geometry.lines.push_back({{{0.0, 3.0}, {10.0, 3.0}}, 0.5, 2});
    geometry.regions.push_back({{1.0, 1.0}, 1.0, 0.05});
    geometry.regions.push_back({{1.0, 9.0}, 2.0, 0.0});
    MeshOptions mesh_options;
    mesh_options.minimum_angle = 25.0;
    const Mesh mesh = generate_mesh(geometry, mesh_options);
    // the point in the hole is not a vertex of the mesh, so only the other
    // is fixed
    ASSERT_EQ(mesh.fixed_vertices.size(), 1u);
    EXPECT_EQ(mesh.vertices[mesh.fixed_vertices[0]].x, 2.0);
    Mesh limited = mesh;
    limited.triangle_area_limits.assign(mesh.triangles.size(), 0.0);
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        if (mesh.triangle_attributes[triangle] == 1.0)
            limited.triangle_area_limits[triangle] = 0.05;
    RefineOptions refine_options;
    refine_options.minimum_angle = 25.0;
    refine_options.maximum_angle = 100.0;
    const Mesh refined = refine_mesh(limited, refine_options);
    Mesh carried = refined;
    carried.triangle_area_limits.assign(refined.triangles.size(), 0.0);
    for (std::size_t triangle = 0; triangle < refined.triangles.size(); triangle++)
        if (refined.triangle_attributes[triangle] == 1.0)
            carried.triangle_area_limits[triangle] = 0.05;

    for (const Smoothing smoothing : {Smoothing::LAPLACIAN, Smoothing::CENTROIDAL})
    {
        ImproveOptions options;
        options.smoothing = smoothing;
        options.maximum_angle = 90.0;
        const Mesh improved = improve_mesh(carried, options);
        check_mesh(improved, 96.0);
        double lower = 0.0;
        for (std::size_t triangle = 0; triangle < improved.triangles.size(); triangle++)
        {
            if (improved.triangle_attributes[triangle] != 1.0) continue;
            EXPECT_LE(signed_area(improved, triangle), 0.05 + TOLERANCE);
            lower += signed_area(improved, triangle);
        }
        // the region below the line keeps its area: 10 by 3
        EXPECT_NEAR(lower, 30.0, 1e-9);
        EXPECT_EQ(improved.vertices[refined.fixed_vertices[0]].x, 2.0);
        EXPECT_EQ(improved.vertices[refined.fixed_vertices[0]].y, 8.0);
    }
}

TEST(Improve, AMinimumAngleAboveTheMeshsStillMovesVertices)
{
    MeshOptions mesh_options;
    mesh_options.maximum_area = 1.0;
    mesh_options.minimum_angle = 25.0;
    const Mesh mesh = generate_mesh(polygon_geometry(), mesh_options);
    const double before = smallest_angle(mesh);
    ImproveOptions options;
    options.minimum_angle = 40.0;
    const Mesh improved = improve_mesh(mesh, options);
    check_mesh(improved, total_area(mesh));
    EXPECT_GT(smallest_angle(improved), before + 0.5);
}

// Two triangles with an attribute each and no segment between them, which
// improving must not move apart.
TEST(Improve, VerticesBetweenRegionsStay)
{
    MeshOptions mesh_options;
    mesh_options.maximum_area = 0.5;
    mesh_options.minimum_angle = 25.0;
    Mesh mesh = generate_mesh(polygon_geometry(), mesh_options);
    mesh.triangle_attributes.assign(mesh.triangles.size(), 1.0);
    mesh.triangle_attribute_count = 1;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const auto & t = mesh.triangles[triangle];
        const double x =
            (mesh.vertices[t[0]].x + mesh.vertices[t[1]].x + mesh.vertices[t[2]].x) / 3.0;
        if (x > 4.0) mesh.triangle_attributes[triangle] = 2.0;
    }
    auto area_of = [](const Mesh & m, double attribute)
    {
        double area = 0.0;
        for (std::size_t triangle = 0; triangle < m.triangles.size(); triangle++)
            if (m.triangle_attributes[triangle] == attribute) area += signed_area(m, triangle);
        return area;
    };
    ImproveOptions options;
    options.maximum_angle = 90.0;
    const Mesh improved = improve_mesh(mesh, options);
    check_mesh(improved, total_area(mesh));
    EXPECT_NEAR(area_of(improved, 2.0), area_of(mesh, 2.0), TOLERANCE * total_area(mesh));
}

TEST(Improve, ErrorsGiveTheReason)
{
    const Mesh mesh = generate_mesh(polygon_geometry(), {});
    ImproveOptions options;
    options.maximum_angle = 45.0;
    EXPECT_EQ(error_message([&] { improve_mesh(mesh, options); }),
              "the maximum angle is 45, but it must be 0 or over 60 and under 180 degrees");
    options = {};
    options.minimum_angle = 70.0;
    EXPECT_EQ(error_message([&] { improve_mesh(mesh, options); }),
              "the minimum angle is 70, but it must be 0 to 60 degrees");
    options = {};
    options.iterations = -1;
    EXPECT_EQ(error_message([&] { improve_mesh(mesh, options); }),
              "the iterations are -1, but they must be at least 0");
    EXPECT_EQ(error_message([] { improve_mesh({}, {}); }), "the mesh has no triangles to improve");
    Mesh bad = mesh;
    bad.fixed_vertices = {static_cast<int>(mesh.vertices.size())};
    EXPECT_NE(error_message([&] { improve_mesh(bad, {}); }).find("fixed vertex"),
              std::string::npos);
    // triangles that repeat or fold over an edge overlap
    Mesh overlap;
    overlap.vertices = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 0.5}};
    overlap.triangles = {{0, 1, 2}, {0, 1, 2}};
    EXPECT_EQ(error_message([&] { improve_mesh(overlap, {}); }),
              "triangle 1 runs along edge 0-1 the same way as another triangle, so they overlap");
    overlap.vertices = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 3.0}, {2.0, 1.0}};
    overlap.triangles = {{0, 1, 2}, {0, 1, 3}};
    EXPECT_EQ(error_message([&] { improve_mesh(overlap, {}); }),
              "triangle 1 runs along edge 0-1 the same way as another triangle, so they overlap");
}

TEST(Improve, VoronoiSmoothingMovesVerticesTowardTheirCellsCentroids)
{
    // a conforming Delaunay mesh with a well's ring
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 1.0, 1});
    geometry.rings.push_back({{4.0, 6.0}, 0.5, 8, 2.0, 0.0, 3});
    MeshOptions mesh_options;
    mesh_options.maximum_area = 0.5;
    mesh_options.minimum_angle = 25.0;
    mesh_options.conforming_delaunay = true;
    const Mesh mesh = generate_mesh(geometry, mesh_options);
    ASSERT_EQ(mesh.fixed_vertices.size(), 1u);

    ImproveOptions options;
    options.smoothing = Smoothing::VORONOI;
    options.iterations = 30;
    options.tolerance = 0.0;
    const Mesh smoothed = improve_mesh(mesh, options);
    check_mesh(smoothed, 100.0);
    EXPECT_LT(centroid_offsets(smoothed).mean, 0.7 * centroid_offsets(mesh).mean);
    EXPECT_GE(smallest_angle(smoothed), smallest_angle(mesh) - TOLERANCE);
    // every circumcenter stays in the mesh, so the Voronoi grid builds
    EXPECT_NO_THROW(voronoi_grid(smoothed));
    // so does every angle opposite the boundary stay at most 90 degrees
    for (const auto & corners : smoothed.triangles)
        for (int corner = 0; corner < 3; corner++)
        {
            const int a = corners[(corner + 1) % 3], b = corners[(corner + 2) % 3];
            bool boundary_edge = true;
            for (const auto & other : smoothed.triangles)
                if (&other != &corners && std::find(other.begin(), other.end(), a) != other.end() &&
                    std::find(other.begin(), other.end(), b) != other.end())
                    boundary_edge = false;
            if (!boundary_edge) continue;
            const Point & p = smoothed.vertices[corners[corner]];
            const Point & u = smoothed.vertices[a];
            const Point & v = smoothed.vertices[b];
            EXPECT_GE((u.x - p.x) * (v.x - p.x) + (u.y - p.y) * (v.y - p.y), -TOLERANCE);
        }

    // the well's neighbors stay when they are fixed too
    options.fix_beside_fixed = true;
    const Mesh kept = improve_mesh(mesh, options);
    const int well = mesh.fixed_vertices[0];
    int beside = 0;
    for (const auto & corners : mesh.triangles)
        if (std::find(corners.begin(), corners.end(), well) != corners.end())
            for (const int vertex : corners)
            {
                EXPECT_EQ(kept.vertices[vertex].x, mesh.vertices[vertex].x);
                EXPECT_EQ(kept.vertices[vertex].y, mesh.vertices[vertex].y);
                beside++;
            }
    EXPECT_GT(beside, 0);
}

TEST(Improve, VoronoiSmoothingDoesNotDependOnTheThreads)
{
    // enough vertices that each color is split among a dozen threads, with a
    // well's ring and a segment across the domain
    Geometry geometry = polygon_geometry();
    geometry.rings.push_back({{4.0, 4.0}, 0.5, 8, 2.0, 0.0, 3});
    geometry.lines.push_back({{{1.0, 3.0}, {9.0, 2.5}}, 0.1, 5});
    MeshOptions mesh_options;
    mesh_options.maximum_area = 0.0003;
    mesh_options.minimum_angle = 25.0;
    mesh_options.conforming_delaunay = true;
    const Mesh mesh = generate_mesh(geometry, mesh_options);
    ASSERT_GT(mesh.vertices.size(), 150000u);
    ASSERT_EQ(mesh.fixed_vertices.size(), 1u);

    ImproveOptions options;
    options.smoothing = Smoothing::VORONOI;
    options.iterations = 2;
    options.tolerance = 0.0;
    set_thread_count(1);
    const Mesh one = improve_mesh(mesh, options);
    set_thread_count(16);
    const Mesh many = improve_mesh(mesh, options);
    set_thread_count(0);
    EXPECT_GE(thread_count(), 1);
    ASSERT_EQ(one.vertices.size(), many.vertices.size());
    for (std::size_t vertex = 0; vertex < one.vertices.size(); vertex++)
    {
        EXPECT_EQ(one.vertices[vertex].x, many.vertices[vertex].x);
        EXPECT_EQ(one.vertices[vertex].y, many.vertices[vertex].y);
    }
    EXPECT_EQ(one.triangles, many.triangles);
    // and with the well's neighbors fixed too
    options.fix_beside_fixed = true;
    set_thread_count(1);
    const Mesh kept_one = improve_mesh(mesh, options);
    set_thread_count(16);
    const Mesh kept_many = improve_mesh(mesh, options);
    set_thread_count(0);
    for (std::size_t vertex = 0; vertex < kept_one.vertices.size(); vertex++)
    {
        EXPECT_EQ(kept_one.vertices[vertex].x, kept_many.vertices[vertex].x);
        EXPECT_EQ(kept_one.vertices[vertex].y, kept_many.vertices[vertex].y);
    }
    EXPECT_LT(centroid_offsets(many).mean, centroid_offsets(mesh).mean);
    EXPECT_THROW(set_thread_count(-1), Error);
}

// A rectangle with a point every 30 m on its sides and points inside, two of
// them near its south side, so the triangles there are obtuse opposite it.
Mesh obtuse_boundary_mesh()
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {60.0, 0.0}, {60.0, 40.0}, {0.0, 40.0}}, 30.0, 1});
    geometry.points = {{15.0, 11.0}, {44.0, 9.0}, {30.0, 18.0}, {15.0, 24.0}, {45.0, 24.0}};
    MeshOptions options;
    options.boundary_points = false;
    Mesh mesh = generate_mesh(geometry, options);
    // the points are ordinary vertices here, not wells
    mesh.fixed_vertices.clear();
    return mesh;
}

TEST(MoveToBoundary, VerticesOppositeObtuseBoundaryEdgesMoveOntoThem)
{
    const Mesh mesh = obtuse_boundary_mesh();
    EXPECT_THROW(voronoi_grid(mesh), Error);
    const Mesh moved = move_to_boundary(mesh);
    ASSERT_EQ(moved.vertices.size(), mesh.vertices.size());
    EXPECT_NEAR(total_area(moved), 2400.0, 1e-9);
    int on_south = 0;
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
    {
        const Point & before = mesh.vertices[vertex];
        const Point & after = moved.vertices[vertex];
        if (before.x == after.x && before.y == after.y) continue;
        // straight down onto the south side
        EXPECT_EQ(after.x, before.x);
        EXPECT_NEAR(after.y, 0.0, 1e-12);
        on_south++;
    }
    EXPECT_EQ(on_south, 2);
    // the south side's segments are split at the moved vertices, which take
    // their marker
    EXPECT_EQ(moved.segments.size(), mesh.segments.size() + 2);
    for (const int marker : moved.segment_markers) EXPECT_EQ(marker, 1);
    // the Voronoi grid is built, with every cell centered on its vertex
    const Grid grid = voronoi_grid(moved);
    EXPECT_EQ(grid.cells.size(), moved.vertices.size());
}

TEST(MoveToBoundary, AMeshWithNoObtuseBoundaryAngleIsUnchanged)
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 1.0, 1});
    MeshOptions options;
    options.maximum_area = 1.0;
    options.minimum_angle = 30.0;
    options.conforming_delaunay = true;
    const Mesh mesh = generate_mesh(geometry, options);
    const Mesh moved = move_to_boundary(mesh);
    ASSERT_EQ(moved.vertices.size(), mesh.vertices.size());
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
    {
        EXPECT_EQ(moved.vertices[vertex].x, mesh.vertices[vertex].x);
        EXPECT_EQ(moved.vertices[vertex].y, mesh.vertices[vertex].y);
    }
    EXPECT_EQ(moved.triangles.size(), mesh.triangles.size());
}

TEST(MoveToBoundary, AFixedVertexIsAnError)
{
    Mesh mesh = obtuse_boundary_mesh();
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
        if (mesh.vertices[vertex].x == 15.0 && mesh.vertices[vertex].y == 11.0)
            mesh.fixed_vertices.push_back(static_cast<int>(vertex));
    try
    {
        move_to_boundary(mesh);
        ADD_FAILURE() << "a fixed vertex moved";
    }
    catch (const Error & error)
    {
        EXPECT_NE(std::string(error.what()).find("is fixed, so it cannot move"), std::string::npos)
            << error.what();
    }
}

TEST(MoveToBoundary, RandomMeshesOfASquareAnLAndAHoleGiveVoronoiGrids)
{
    const std::vector<std::vector<Point>> outlines = {
        {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}},
        {{0.0, 0.0}, {1.0, 0.0}, {1.0, 0.5}, {0.5, 0.5}, {0.5, 1.0}, {0.0, 1.0}},
        {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}}};
    // a linear congruential generator, the same on every compiler
    unsigned long long state = 17;
    auto next = [&]
    {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) / 9007199254740992.0;
    };
    int moved_meshes = 0;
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
                const Point p{0.02 + 0.96 * next(), 0.02 + 0.96 * next()};
                const bool in_l = shape != 1 || p.x < 0.48 || p.y < 0.48;
                const bool off_hole =
                    shape != 2 || std::abs(p.x - 0.5) > 0.12 || std::abs(p.y - 0.5) > 0.12;
                if (in_l && off_hole) geometry.points.push_back(p);
            }
            MeshOptions options;
            options.boundary_points = false;
            Mesh mesh = generate_mesh(geometry, options);
            mesh.fixed_vertices.clear();
            // every other mesh has an area limit below most of its triangles,
            // which must not keep an edge from flipping to Delaunay
            if (trial % 2 == 1)
            {
                std::vector<double> areas;
                for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
                    areas.push_back(signed_area(mesh, triangle));
                std::sort(areas.begin(), areas.end());
                mesh.triangle_area_limits.assign(mesh.triangles.size(),
                                                 0.7 * areas[areas.size() / 2]);
            }
            const Mesh moved = move_to_boundary(mesh);
            EXPECT_NEAR(total_area(moved), total_area(mesh), 1e-12) << shape << " " << trial;
            const Grid grid = voronoi_grid(moved);
            EXPECT_EQ(grid.cells.size(), moved.vertices.size());
            moved_meshes += moved.triangles.size() != mesh.triangles.size();
        }
    EXPECT_GT(moved_meshes, 60);
}

TEST(MoveToBoundary, AttributesAreaLimitsAndMarkersAreKept)
{
    Mesh mesh = obtuse_boundary_mesh();
    // an attribute and an area limit below most triangles, which flips to
    // Delaunay must still pass
    mesh.triangle_attribute_count = 1;
    mesh.triangle_attributes.assign(mesh.triangles.size(), 3.0);
    std::vector<double> areas;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        areas.push_back(signed_area(mesh, triangle));
    std::sort(areas.begin(), areas.end());
    mesh.triangle_area_limits.assign(mesh.triangles.size(), 0.7 * areas[areas.size() / 2]);
    mesh.vertex_markers.assign(mesh.vertices.size(), 0);
    for (const auto & segment : mesh.segments)
        mesh.vertex_markers[segment[0]] = mesh.vertex_markers[segment[1]] = 1;
    const Mesh moved = move_to_boundary(mesh);
    ASSERT_EQ(moved.triangle_attributes.size(), moved.triangles.size());
    for (const double attribute : moved.triangle_attributes) EXPECT_EQ(attribute, 3.0);
    EXPECT_EQ(moved.triangle_area_limits.size(), moved.triangles.size());
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
        if (moved.vertices[vertex].y != mesh.vertices[vertex].y)
        {
            EXPECT_EQ(moved.vertex_markers[vertex], 1) << "vertex " << vertex;
        }
    const Grid grid = voronoi_grid(moved);
    EXPECT_EQ(grid.cells.size(), moved.vertices.size());
}
