// Tests meshing geometry: the mesh covers the domain, follows every boundary
// and line, carries region attributes and limits, and merges repeated points;
// a face line or polygon with no spacing, a repeated point, corners too close
// together, or a divide's faces with a bad radius or corner, or a vertex near
// a corner, is an error; a face line ends on the boundary at any length, and
// without boundary points keeps the boundary's given points. A polygon inside a
// hole polygon, region and hole points ignored, and near features warn; a
// ring crossed by a line keeps its region on both sides.

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "error.hpp"
#include "geometry.hpp"
#include "helpers.hpp"

using namespace mgu;
using test_helpers::error_message;
using test_helpers::length_on;
using test_helpers::on_segment;

namespace
{

constexpr double TOLERANCE = 1e-9;

Chain square(double low, double high, double spacing = 0.0, int marker = 0)
{
    return {{{low, low}, {high, low}, {high, high}, {low, high}}, spacing, marker};
}

Point centroid(const Mesh & mesh, std::size_t triangle)
{
    const auto & corners = mesh.triangles[triangle];
    Point result;
    for (const int corner : corners)
    {
        result.x += mesh.vertices[corner].x / 3.0;
        result.y += mesh.vertices[corner].y / 3.0;
    }
    return result;
}

double smallest_angle(const Mesh & mesh, std::size_t triangle)
{
    double smallest = 180.0;
    for (int corner = 0; corner < 3; corner++)
    {
        const Point & a = mesh.vertices[mesh.triangles[triangle][corner]];
        const Point & b = mesh.vertices[mesh.triangles[triangle][(corner + 1) % 3]];
        const Point & c = mesh.vertices[mesh.triangles[triangle][(corner + 2) % 3]];
        const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
        smallest = std::min(smallest, std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy) *
                                          180.0 / 3.14159265358979323846);
    }
    return smallest;
}

// Check the properties every generated mesh has, including that each segment
// is an edge of a triangle.
void check_mesh(const Mesh & mesh, double area)
{
    check_sizes(mesh);
    check_triangles(mesh);
    check_neighbors(mesh);
    std::set<std::pair<int, int>> edges;
    for (const auto & corners : mesh.triangles)
    {
        for (int corner = 0; corner < 3; corner++)
            edges.insert(std::minmax(corners[corner], corners[(corner + 1) % 3]));
    }
    for (const auto & segment : mesh.segments)
        EXPECT_TRUE(edges.contains(std::minmax(segment[0], segment[1])));
    // every vertex is a corner of a triangle
    std::set<int> used;
    for (const auto & corners : mesh.triangles) used.insert(corners.begin(), corners.end());
    EXPECT_EQ(used.size(), mesh.vertices.size());
    EXPECT_NEAR(total_area(mesh), area, TOLERANCE * area);
}

} // namespace

TEST(Geometry, SquareWithHoleMeetsAreaAndAngle)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.hole_polygons.push_back(square(4.0, 6.0));
    MeshOptions options;
    options.maximum_area = 1.0;
    options.minimum_angle = 25.0;
    const Mesh mesh = generate_mesh(geometry, options);

    check_mesh(mesh, 96.0);
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        EXPECT_LE(signed_area(mesh, triangle), 1.0 + TOLERANCE);
        EXPECT_GE(smallest_angle(mesh, triangle), 25.0 - TOLERANCE);
        const Point center = centroid(mesh, triangle);
        EXPECT_FALSE(center.x > 4.0 && center.x < 6.0 && center.y > 4.0 && center.y < 6.0);
    }
    // the outer boundary and the hole's are followed
    EXPECT_NEAR(length_on(mesh, {0.0, 0.0}, {10.0, 0.0}), 10.0, TOLERANCE);
    EXPECT_NEAR(length_on(mesh, {4.0, 6.0}, {4.0, 4.0}), 2.0, TOLERANCE);
}

TEST(Geometry, HolePointsAreNotTiedToPolygons)
{
    // the hole's point is given before the polygon that bounds it
    Geometry geometry;
    geometry.holes.push_back({5.0, 5.0});
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.polygons.push_back(square(4.0, 6.0));
    check_mesh(generate_mesh(geometry, {}), 96.0);
}

TEST(Geometry, HolePolygonsRemoveEverythingInside)
{
    MeshOptions options;
    options.maximum_area = 0.5;
    // a line, an island polygon, and a ring inside hole polygons, and two
    // hole polygons that overlap: the union of the holes is removed
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.hole_polygons.push_back(square(1.0, 4.0));
    geometry.hole_polygons.push_back(square(3.0, 5.0));
    geometry.lines.push_back({{{1.5, 2.0}, {3.5, 2.0}}});
    geometry.polygons.push_back(square(2.0, 3.0));
    geometry.hole_polygons.push_back(square(6.0, 9.0));
    geometry.rings.push_back({{7.5, 7.5}, 0.5, 8, 1.0, 0.01, 0});
    const Mesh mesh = generate_mesh(geometry, options);
    // 100, less the union of the first two holes (9 + 4 - 1) and the third (9)
    check_mesh(mesh, 100.0 - 12.0 - 9.0);
}

TEST(Geometry, SmallAreaLimitsAreMet)
{
    // a limit Triangle would read wrongly in scientific notation
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 0.01));
    MeshOptions options;
    options.maximum_area = 1e-7;
    const Mesh mesh = generate_mesh(geometry, options);
    check_mesh(mesh, 1e-4);
    EXPECT_GE(mesh.triangles.size(), 1000u);
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
        EXPECT_LE(signed_area(mesh, triangle), 1e-7 * (1.0 + TOLERANCE));
}

TEST(Geometry, RingsAcrossTheBoundaryAddNoArea)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.rings.push_back({{10.0, 5.0}, 2.0, 16, 1.0, 0.05, 0});
    check_mesh(generate_mesh(geometry, {}), 100.0);
}

TEST(Geometry, LinesOutsideThePolygonsAddNoArea)
{
    // a river that leaves the square and returns, enclosing area outside it
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.lines.push_back({{{5.0, 5.0}, {5.0, 15.0}, {8.0, 15.0}, {8.0, 8.0}}});
    const Mesh mesh = generate_mesh(geometry, {});
    check_mesh(mesh, 100.0);
    EXPECT_NEAR(length_on(mesh, {5.0, 5.0}, {5.0, 15.0}), 5.0, TOLERANCE);
}

TEST(Geometry, FeaturesOutsideTheDomainWarn)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    // a hole polygon inside and one outside
    geometry.hole_polygons.push_back(square(6.0, 8.0));
    geometry.hole_polygons.push_back(square(20.0, 25.0));
    // lines across the square, outside it, and along its edge
    geometry.lines.push_back({{{-2.0, 5.0}, {12.0, 5.0}}});
    geometry.lines.push_back({{{12.0, 1.0}, {15.0, 1.0}}});
    geometry.lines.push_back({{{0.0, 0.0}, {10.0, 0.0}}});
    // rings across the edge and outside
    geometry.rings.push_back({{10.0, 2.0}, 1.0, 8, 0.0, 0.0, 0});
    geometry.rings.push_back({{30.0, 30.0}, 1.0, 8, 0.0, 0.0, 0});
    // points inside, inside the hole polygon, and outside
    geometry.points = {{2.0, 2.0}, {7.0, 7.0}, {20.0, 20.0}};
    warnings().clear();
    generate_mesh(geometry, {});
    const std::string outside =
        " is outside the polygons or inside a hole, and is left out of the mesh";
    EXPECT_EQ(warnings(), (std::vector<std::string>{"line 1 near (12, 1)" + outside,
                                                    "hole polygon 1 near (20, 20)" + outside,
                                                    "ring 1 near (30, 30)" + outside,
                                                    "point 1 near (7, 7)" + outside,
                                                    "point 2 near (20, 20)" + outside}));
}

TEST(Geometry, FeaturesThatReachTheDomainDoNotWarn)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.hole_polygons.push_back(square(6.0, 8.0));
    // a densified line from outside into the hole polygon, a ring whose
    // circle encloses the square around a center inside it, and a densified
    // line outside, which still warns
    geometry.lines.push_back({{{-2.0, 7.0}, {7.0, 7.0}}, 0.5});
    geometry.lines.push_back({{{12.0, 1.0}, {15.0, 1.0}}, 0.5});
    geometry.rings.push_back({{5.0, 5.0}, 100.0, 16, 0.0, 0.0, 0});
    warnings().clear();
    generate_mesh(geometry, {});
    ASSERT_EQ(warnings().size(), 1u);
    EXPECT_EQ(warnings()[0].rfind("line 1 near (12, 1)", 0), 0u);
}

TEST(Geometry, HolesThatCrossOrNestWarn)
{
    Geometry geometry;
    // two squares sharing the edge x = 10
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.polygons.push_back({{{10.0, 0.0}, {20.0, 0.0}, {20.0, 10.0}, {10.0, 10.0}}});
    // holes across the shared edge, across the outer edge, overlapping, and
    // one inside another
    geometry.hole_polygons.push_back({{{8.0, 4.0}, {12.0, 4.0}, {12.0, 6.0}, {8.0, 6.0}}});
    geometry.hole_polygons.push_back({{{18.0, 1.0}, {22.0, 1.0}, {22.0, 3.0}, {18.0, 3.0}}});
    geometry.hole_polygons.push_back(square(1.0, 4.0));
    geometry.hole_polygons.push_back(square(3.0, 6.0));
    geometry.hole_polygons.push_back(square(1.5, 2.5));
    warnings().clear();
    const Mesh mesh = generate_mesh(geometry, {});
    EXPECT_EQ(
        warnings(),
        (std::vector<std::string>{
            "hole polygon 1 crosses the edge of polygon 1 near (20, 1), so its marker "
            "marks part of the model boundary",
            "hole polygons 2 and 3 cross near (3, 4)", "hole polygon 4 is inside hole polygon 2"}));
    // the union of the holes within the domain is removed: 8 + 4 + 9 + 9 - 1
    EXPECT_NEAR(total_area(mesh), 200.0 - 29.0, 1e-9);
}

TEST(Geometry, HolesThatMeetAtVerticesOrLieOutside)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    // a diamond across the edge x = 10 that meets it only at vertices, a
    // square touching the edge from inside at a vertex, two squares
    // overlapping outside the polygon, and one inside another outside it
    geometry.hole_polygons.push_back({{{8.0, 5.0}, {10.0, 3.0}, {12.0, 5.0}, {10.0, 7.0}}});
    geometry.hole_polygons.push_back({{{1.0, 1.0}, {2.0, 0.0}, {3.0, 1.0}, {2.0, 2.0}}});
    geometry.hole_polygons.push_back(square(20.0, 24.0));
    geometry.hole_polygons.push_back(square(22.0, 26.0));
    geometry.hole_polygons.push_back(square(21.0, 21.5));
    warnings().clear();
    generate_mesh(geometry, {});
    const std::string outside =
        " is outside the polygons or inside a hole, and is left out of the mesh";
    EXPECT_EQ(
        warnings(),
        (std::vector<std::string>{
            "hole polygon 0 crosses the edge of polygon 0 near (10, 3), so its marker "
            "marks part of the model boundary",
            "hole polygon 2 near (20, 20)" + outside, "hole polygon 3 near (22, 22)" + outside,
            "hole polygon 4 near (21, 21)" + outside}));
}

TEST(Geometry, HolesFlushWithEdgesDoNotWarn)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    // holes along the right and top edges, the bottom and left edges, and
    // two holes that share an edge
    geometry.hole_polygons.push_back(square(7.0, 10.0));
    geometry.hole_polygons.push_back(square(0.0, 2.0));
    geometry.hole_polygons.push_back({{{3.0, 4.0}, {5.0, 4.0}, {5.0, 6.0}, {3.0, 6.0}}});
    geometry.hole_polygons.push_back({{{5.0, 4.0}, {6.0, 4.0}, {6.0, 6.0}, {5.0, 6.0}}});
    // and two identical holes
    geometry.hole_polygons.push_back(square(3.0, 3.5));
    geometry.hole_polygons.push_back(square(3.0, 3.5));
    warnings().clear();
    generate_mesh(geometry, {});
    EXPECT_TRUE(warnings().empty());
}

TEST(Geometry, FaceLineEndsOnTheBoundaryAtAnyLength)
{
    // lines from inside to the west edge whose last piece ends a rounding
    // off the edge; 165 and 170 failed before
    for (const double x : {150.0, 160.0, 165.0, 170.0, 175.0})
    {
        Geometry geometry;
        geometry.polygons.push_back(square(0.0, 400.0));
        geometry.face_lines.push_back({{{x, 200.0}, {0.0, 200.0}}, 20.0});
        MeshOptions options;
        options.maximum_area = 200.0;
        options.minimum_angle = 30.0;
        options.conforming_delaunay = true;
        EXPECT_NO_THROW(generate_mesh(geometry, options)) << x;
        // and the same line given from the edge, ending there first
        geometry.face_lines = {{{{0.0, 200.0}, {x, 200.0}}, 20.0}};
        EXPECT_NO_THROW(generate_mesh(geometry, options)) << x << " reversed";
    }
}

TEST(Geometry, FaceLineWithoutBoundaryPointsKeepsTheBoundary)
{
    // refinement adds points near the face line, which the second pass
    // removes; without boundary points the boundary keeps its given points
    Geometry geometry;
    geometry.polygons.push_back(
        {{{0, 0}, {50, 0}, {100, 0}, {100, 50}, {100, 100}, {50, 100}, {0, 100}, {0, 50}}});
    geometry.face_lines.push_back({{{30.0, 50.0}, {70.0, 50.0}}, 10.0});
    const MeshOptions options{.maximum_area = 20.0,
                              .minimum_angle = 20.0,
                              .conforming_delaunay = true,
                              .boundary_points = false};
    const Mesh mesh = generate_mesh(geometry, options);
    check_mesh(mesh, 100.0 * 100.0);
    for (const Point & vertex : mesh.vertices)
    {
        if (vertex.x != 0.0 && vertex.x != 100.0 && vertex.y != 0.0 && vertex.y != 100.0) continue;
        bool given = false;
        for (const Point & point : geometry.polygons[0].points)
            given = given || (point.x == vertex.x && point.y == vertex.y);
        EXPECT_TRUE(given) << vertex.x << ", " << vertex.y;
    }
}

TEST(Geometry, FaceLinesWithShortSegmentsAreSimplified)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 100.0));
    // a jog of 2 between right-angle corners that need 10 at a spacing of 5
    geometry.face_lines.push_back({{{10.0, 50.0}, {48.0, 50.0}, {48.0, 52.0}, {90.0, 52.0}}, 5.0});
    warnings().clear();
    generate_mesh(geometry, {});
    ASSERT_EQ(warnings().size(), 1u);
    // the dropped corner is about 2 from the line through the others
    EXPECT_EQ(warnings()[0].rfind("face line 0 is simplified from 4 to 3 points", 0), 0u)
        << warnings()[0];
    EXPECT_NE(warnings()[0].find("up to 1.99"), std::string::npos) << warnings()[0];

    // a polygon closed by repeating its first point, with a right-angle jog
    // of 2 across the closing
    geometry.face_lines.clear();
    geometry.face_polygons.push_back({{{30.0, 30.0},
                                       {70.0, 30.0},
                                       {70.0, 70.0},
                                       {28.0, 70.0},
                                       {28.0, 32.0},
                                       {30.0, 32.0},
                                       {30.0, 30.0}},
                                      5.0});
    warnings().clear();
    generate_mesh(geometry, {});
    ASSERT_EQ(warnings().size(), 1u);
    EXPECT_EQ(warnings()[0].rfind("face polygon 0 is simplified from 6 to", 0), 0u)
        << warnings()[0];
}

TEST(Geometry, OnlyUsedVerticesAndBoundaryMarkers)
{
    // a point outside the polygon, and a hole polygon at a corner
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.points.push_back({20.0, 20.0});
    geometry.hole_polygons.push_back(square(0.0, 4.0));
    check_mesh(generate_mesh(geometry, {}), 84.0);

    // after triangles outside are removed, the new boundary segments and
    // vertices get marker 1, as Triangle gives the rest
    geometry = {};
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.lines.push_back({{{5.0, 5.0}, {5.0, 15.0}, {8.0, 15.0}, {8.0, 8.0}}, 0.0, 3});
    const Mesh mesh = generate_mesh(geometry, {});
    check_mesh(mesh, 100.0);
    for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
    {
        const Point & first = mesh.vertices[mesh.segments[segment][0]];
        const Point & second = mesh.vertices[mesh.segments[segment][1]];
        if (first.y == 10.0 && second.y == 10.0)
        {
            EXPECT_EQ(mesh.segment_markers[segment], 1);
        }
    }
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
    {
        // where the river crosses, a vertex has the river's marker
        if (mesh.vertices[vertex].y == 10.0)
        {
            EXPECT_NE(mesh.vertex_markers[vertex], 0);
        }
    }
}

TEST(Geometry, ALineEndingOnAnEdgeSplitsIt)
{
    // a river that starts on a sloped boundary edge between two of its
    // points, which made Triangle fail or never finish (#42)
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
    geometry.lines.push_back({{{1800.0, 7840.0}, {2300.0, 5200.0}, {2400.0, 0.0}}, 50.0, 2});
    geometry.regions.push_back({{500.0, 1000.0}, 1.0, 0.0});
    geometry.regions.push_back({{4000.0, 1000.0}, 1.0, 0.0});
    MeshOptions options;
    options.minimum_angle = 30.0;
    options.maximum_area = 40000.0;
    const Mesh mesh = generate_mesh(geometry, options);

    // the polygon's area, by the shoelace formula
    const auto & points = geometry.polygons[0].points;
    double area = 0.0;
    for (std::size_t point = 0; point < points.size(); point++)
    {
        const Point & next = points[(point + 1) % points.size()];
        area += 0.5 * (points[point].x * next.y - next.x * points[point].y);
    }
    check_mesh(mesh, area);
    // the river starts at a vertex of the mesh, and the boundary is followed
    // on both sides of it
    const auto start = std::find_if(mesh.vertices.begin(), mesh.vertices.end(),
                                    [](const Point & p) { return p.x == 1800.0 && p.y == 7840.0; });
    EXPECT_NE(start, mesh.vertices.end());
    EXPECT_NEAR(length_on(mesh, {600.0, 7600.0}, {2600.0, 8000.0}), std::hypot(2000.0, 400.0),
                1e-6);
    EXPECT_NEAR(length_on(mesh, {1800.0, 7840.0}, {2300.0, 5200.0}), std::hypot(500.0, 2640.0),
                1e-6);
}

TEST(Geometry, PointsARoundingErrorOffAreMergedOrSplit)
{
    // the end of a river a rounding error from a densified point of the
    // boundary, and a point a rounding error off a sloped edge; each made
    // Triangle crash or never finish
    const Chain triangle_polygon{{{0.0, 0.0}, {10.0, 0.0}, {10.0, 7.0}}, 4.2, 1};
    const Point densified = densify(triangle_polygon, true)[5];
    MeshOptions options;
    options.minimum_angle = 30.0;
    options.maximum_area = 0.5;
    for (const int steps : {-3, -1, 1, 2})
    {
        Point end = densified;
        for (int step = 0; step < std::abs(steps); step++)
            end.x = std::nextafter(end.x, steps > 0 ? 20.0 : -20.0);
        Geometry geometry;
        geometry.polygons.push_back(triangle_polygon);
        geometry.lines.push_back({{end, {8.0, 3.0}}, 0.0, 2});
        const Mesh mesh = generate_mesh(geometry, options);
        check_mesh(mesh, 35.0);
        // the boundary keeps its marker where it was split
        for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
        {
            const Point & first = mesh.vertices[mesh.segments[segment][0]];
            const Point & second = mesh.vertices[mesh.segments[segment][1]];
            if (first.y == 0.0 && second.y == 0.0)
            {
                EXPECT_EQ(mesh.segment_markers[segment], 1);
            }
        }
    }

    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}}});
    geometry.points.push_back({std::nextafter(10.0 / 3.0, 0.0), 10.0 / 3.0});
    const Mesh mesh = generate_mesh(geometry, options);
    check_mesh(mesh, 50.0);
    EXPECT_NEAR(length_on(mesh, {0.0, 0.0}, {10.0, 10.0}), std::hypot(10.0, 10.0), 1e-9);
}

TEST(Geometry, PointsOnEdgesInLargeCoordinates)
{
    // the river of the #42 valley, in coordinates like UTM northings
    Geometry geometry;
    const double x0 = 500000.0, y0 = 4500000.0;
    geometry.polygons.push_back({{{x0, y0},
                                  {x0 + 4000.0, y0},
                                  {x0 + 4600.0, y0 + 2200.0},
                                  {x0 + 2600.0, y0 + 8000.0},
                                  {x0 + 600.0, y0 + 7600.0}},
                                 200.0,
                                 1});
    geometry.lines.push_back({{{x0 + 1800.0, y0 + 7840.0}, {x0 + 2400.0, y0}}, 50.0, 2});
    geometry.regions.push_back({{x0 + 500.0, y0 + 1000.0}, 1.0, 0.0});
    geometry.regions.push_back({{x0 + 3500.0, y0 + 1000.0}, 1.0, 0.0});
    MeshOptions options;
    options.minimum_angle = 30.0;
    options.maximum_area = 40000.0;
    const Mesh mesh = generate_mesh(geometry, options);
    check_sizes(mesh);
    check_triangles(mesh);
    check_neighbors(mesh);
    EXPECT_NEAR(length_on(mesh, {x0 + 1800.0, y0 + 7840.0}, {x0 + 2400.0, y0}),
                std::hypot(600.0, 7840.0), 1e-3);
}

TEST(Geometry, RegionsCarryAttributesAndLimits)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.polygons.push_back(square(2.0, 5.0));
    geometry.regions.push_back({{3.0, 3.0}, 7.0, 0.05});
    geometry.regions.push_back({{8.0, 8.0}, 3.0, 0.0});
    const Mesh mesh = generate_mesh(geometry, {});

    check_mesh(mesh, 100.0);
    ASSERT_EQ(mesh.triangle_attribute_count, 1);
    double inner_area = 0.0;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const Point center = centroid(mesh, triangle);
        const bool inner = center.x > 2.0 && center.x < 5.0 && center.y > 2.0 && center.y < 5.0;
        EXPECT_EQ(mesh.triangle_attributes[triangle], inner ? 7.0 : 3.0);
        if (inner)
        {
            EXPECT_LE(signed_area(mesh, triangle), 0.05 + TOLERANCE);
            inner_area += signed_area(mesh, triangle);
        }
    }
    EXPECT_NEAR(inner_area, 9.0, TOLERANCE);
}

TEST(Geometry, LinesAndPointsAreFollowed)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0, 0.0, 1));
    // a river that bends, densified to a spacing, and a point
    geometry.lines.push_back({{{1.0, 1.0}, {5.0, 3.0}, {9.0, 2.0}}, 0.5, 5});
    geometry.points.push_back({7.0, 7.0});
    const Mesh mesh = generate_mesh(geometry, {});

    check_mesh(mesh, 100.0);
    EXPECT_NEAR(length_on(mesh, {1.0, 1.0}, {5.0, 3.0}), std::hypot(4.0, 2.0), TOLERANCE);
    EXPECT_NEAR(length_on(mesh, {5.0, 3.0}, {9.0, 2.0}), std::hypot(4.0, 1.0), TOLERANCE);
    for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
    {
        const Point & first = mesh.vertices[mesh.segments[segment][0]];
        const Point & second = mesh.vertices[mesh.segments[segment][1]];
        const double length = std::hypot(second.x - first.x, second.y - first.y);
        if (on_segment(first, {1.0, 1.0}, {5.0, 3.0}) && on_segment(second, {1.0, 1.0}, {5.0, 3.0}))
        {
            EXPECT_LE(length, 0.5 + TOLERANCE);
            EXPECT_EQ(mesh.segment_markers[segment], 5);
        }
    }
    const auto point = std::find_if(mesh.vertices.begin(), mesh.vertices.end(),
                                    [](const Point & p) { return p.x == 7.0 && p.y == 7.0; });
    EXPECT_NE(point, mesh.vertices.end());
}

TEST(Geometry, RingsRefineAroundAPoint)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.rings.push_back({{5.0, 5.0}, 1.0, 12, 2.0, 0.01, 0});
    const Mesh mesh = generate_mesh(geometry, {});

    check_mesh(mesh, 100.0);
    const auto center = std::find_if(mesh.vertices.begin(), mesh.vertices.end(),
                                     [](const Point & p) { return p.x == 5.0 && p.y == 5.0; });
    EXPECT_NE(center, mesh.vertices.end());
    int ring_triangles = 0;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const Point c = centroid(mesh, triangle);
        if (std::hypot(c.x - 5.0, c.y - 5.0) < 0.9)
        {
            EXPECT_EQ(mesh.triangle_attributes[triangle], 2.0);
            EXPECT_LE(signed_area(mesh, triangle), 0.01 + TOLERANCE);
            ring_triangles++;
        }
    }
    EXPECT_GT(ring_triangles, 100);
    // outside the ring, triangles keep no attribute and no limit
    double largest_outside = 0.0;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const Point c = centroid(mesh, triangle);
        if (std::hypot(c.x - 5.0, c.y - 5.0) > 1.0)
        {
            EXPECT_EQ(mesh.triangle_attributes[triangle], 0.0);
            largest_outside = std::max(largest_outside, signed_area(mesh, triangle));
        }
    }
    EXPECT_GT(largest_outside, 1.0);

    // a ring whose points would merge is an error, not a region over all,
    // with a merge distance or with the tolerance of large coordinates
    MeshOptions options;
    options.merge_distance = 0.01;
    geometry.rings[0].radius = 0.001;
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, options); }),
              "ring 0's points are closer than the merge tolerance 0.01");
    Geometry large;
    large.polygons.push_back(square(0.0, 1e6));
    large.rings.push_back({{5e5, 5e5}, 1e-7, 8, 7.0, 0.0, 0});
    EXPECT_EQ(error_message([&] { generate_mesh(large, {}); }),
              "ring 0's points are closer than the merge tolerance 1e-06");
}

TEST(Geometry, RepeatedPointsAreMerged)
{
    // two squares sharing an edge, given with the shared points twice
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {5.0, 0.0}, {5.0, 5.0}, {0.0, 5.0}}});
    geometry.polygons.push_back({{{5.0, 0.0}, {10.0, 0.0}, {10.0, 5.0}, {5.0, 5.0}}});
    Mesh mesh = generate_mesh(geometry, {});
    check_mesh(mesh, 50.0);
    EXPECT_EQ(mesh.vertices.size(), 6u);

    // points a rounding error apart are merged; points farther apart only
    // within the merge distance
    geometry.polygons[1].points[0].x = std::nextafter(5.0, 6.0);
    EXPECT_EQ(generate_mesh(geometry, {}).vertices.size(), 6u);
    geometry.polygons[1].points[0].x = 5.0 + 1e-9;
    geometry.polygons[1].points[3].x = 5.0 - 1e-9;
    EXPECT_GT(generate_mesh(geometry, {}).vertices.size(), 6u);
    MeshOptions options;
    options.merge_distance = 1e-6;
    mesh = generate_mesh(geometry, options);
    check_mesh(mesh, 50.0);
    EXPECT_EQ(mesh.vertices.size(), 6u);

    // an edge and a line along it in the other direction, both densified,
    // share their points and segments
    Geometry shared;
    shared.polygons.push_back(square(0.0, 10.0, 0.7));
    shared.lines.push_back({{{10.0, 0.0}, {0.0, 0.0}}, 0.7});
    const Mesh with_line = generate_mesh(shared, {});
    shared.lines.clear();
    EXPECT_EQ(with_line.vertices.size(), generate_mesh(shared, {}).vertices.size());
}

TEST(Geometry, DensifyAndPointInside)
{
    const std::vector<Point> points = densify({{{0.0, 0.0}, {1.0, 0.0}}, 0.3}, false);
    ASSERT_EQ(points.size(), 5u);
    EXPECT_NEAR(points[1].x, 0.25, TOLERANCE);
    EXPECT_EQ(points.back().x, 1.0);
    EXPECT_EQ(densify(square(0.0, 1.0, 0.5), true).size(), 8u);
    // a spacing longer than the edge adds nothing, and either direction gives
    // the same points
    EXPECT_EQ(densify({{{0.0, 0.0}, {1.0, 0.0}}, 5.0}, false).size(), 2u);
    std::vector<Point> backward = densify({{{1.0, 0.3}, {0.0, 0.0}}, 0.3}, false);
    std::reverse(backward.begin(), backward.end());
    const std::vector<Point> forward = densify({{{0.0, 0.0}, {1.0, 0.3}}, 0.3}, false);
    ASSERT_EQ(backward.size(), forward.size());
    for (std::size_t point = 0; point < forward.size(); point++)
    {
        EXPECT_EQ(backward[point].x, forward[point].x);
        EXPECT_EQ(backward[point].y, forward[point].y);
    }

    // a U shape, whose centroid is outside it
    const std::vector<Point> u_shape = {{0.0, 0.0}, {3.0, 0.0}, {3.0, 3.0}, {2.0, 3.0},
                                        {2.0, 1.0}, {1.0, 1.0}, {1.0, 3.0}, {0.0, 3.0}};
    const Point inside = point_inside(u_shape);
    const bool in_base = inside.y > 0.0 && inside.y < 1.0 && inside.x > 0.0 && inside.x < 3.0;
    const bool in_arm = inside.y > 1.0 && inside.y < 3.0 &&
                        ((inside.x > 0.0 && inside.x < 1.0) || (inside.x > 2.0 && inside.x < 3.0));
    EXPECT_TRUE(in_base || in_arm);
}

TEST(Geometry, ErrorsGiveTheReason)
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {1.0, 0.0}}});
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "polygon 0 has 2 points, but at least 3 are needed");

    MeshOptions options;
    options.maximum_area = -1.0;
    EXPECT_EQ(error_message([&] { generate_mesh({}, options); }),
              "the maximum area is -1, but it must be finite and at least 0");
    options.maximum_area = 0.0;
    options.minimum_angle = 40.0;
    EXPECT_EQ(error_message([&] { generate_mesh({}, options); }),
              "the minimum angle is 40, but it must be 0 to 34 degrees");

    // Triangle removes every triangle outside the segments, so a boundary that
    // is not closed leaves none
    geometry.polygons.clear();
    geometry.lines.push_back({{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}}});
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "the mesh has no triangles; close the domain's boundary with polygons or segments");
    geometry.lines.clear();

    // a face line needs a spacing; a polygon's corners need room on each edge
    geometry.polygons = {{{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}}};
    geometry.face_lines.push_back({{{10.0, 10.0}, {90.0, 90.0}}});
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "face line 0 has a spacing of 0, but it must be positive");
    geometry.face_lines = {{{{10.0, 10.0}, {10.0, 10.0}, {90.0, 90.0}}, 5.0}};
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }), "face line 0 repeats a point");
    geometry.face_lines.clear();
    // corners of 90 degrees take 20 of each 10-unit edge
    geometry.face_polygons.push_back(
        {{{40.0, 40.0}, {50.0, 40.0}, {50.0, 50.0}, {40.0, 50.0}}, 20.0});
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "face polygon 0's segment 0 is too short for the corners at its ends");
    geometry.face_polygons.clear();
    // a corner sharper than 35 degrees, and a face line crossing another off
    // its piece ends
    geometry.face_lines = {{{{10.0, 10.0}, {90.0, 10.0}, {10.0, 40.0}}, 5.0}};
    EXPECT_NE(error_message([&] { generate_mesh(geometry, {}); })
                  .find("face line 0's corner at point 1 is 20.5"),
              std::string::npos);
    geometry.face_lines = {{{{10.0, 50.0}, {90.0, 50.0}}, 5.0},
                           {{{52.3, 10.7}, {52.3, 90.0}}, 5.0}};
    EXPECT_NE(
        error_message([&] { generate_mesh(geometry, {}); }).find("leaves the cell faces near"),
        std::string::npos);
    // a zigzag whose own vertices conflict, found before meshing, so ahead of
    // its being outside the polygons
    geometry.face_lines = {{{{265.1, 71.2},
                             {257.0, 83.4},
                             {249.6, 74.1},
                             {239.5, 71.6},
                             {235.8, 45.5},
                             {221.1, 42.7},
                             {218.3, 53.7},
                             {202.4, 58.2}},
                            5.0}};
    EXPECT_NE(
        error_message([&] { generate_mesh(geometry, {}); }).find("leaves the cell faces near"),
        std::string::npos);
    // a face line outside the polygons, inside a hole, or with a spacing too
    // small for its length
    geometry.face_lines = {{{{150.0, 50.0}, {190.0, 50.0}}, 5.0}};
    EXPECT_NE(error_message([&] { generate_mesh(geometry, {}); }).find("is outside the mesh near"),
              std::string::npos);
    geometry.hole_polygons = {square(30.0, 70.0)};
    geometry.face_lines = {{{{40.0, 50.0}, {60.0, 50.0}}, 2.0}};
    EXPECT_NE(error_message([&] { generate_mesh(geometry, {}); }).find("is outside the mesh near"),
              std::string::npos);
    geometry.hole_polygons.clear();
    geometry.face_lines = {{{{10.0, 50.0}, {90.0, 50.0}}, 1e-8}};
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "face line 0's spacing 1e-08 adds too many points");
    geometry.face_lines.clear();

    // a divide's faces need a positive radius, a radius for each corner, and
    // finite corners, and no vertex nearer a corner than its radius
    geometry.divide_faces = {{{{40.0, 50.0}, {60.0, 50.0}}, 0.0, {{50.0, 50.0}}, {5.0}}};
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "divide face 0 has a radius of 0, but it must be positive");
    geometry.divide_faces[0].radius = 5.0;
    geometry.divide_faces[0].corner_radii.clear();
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "divide face 0 has 1 corners but 0 corner radii");
    geometry.divide_faces[0].corner_radii = {5.0};
    geometry.divide_faces[0].corners = {{HUGE_VAL, 50.0}};
    EXPECT_NE(error_message([&] { generate_mesh(geometry, {}); }).find("not finite"),
              std::string::npos);
    geometry.divide_faces[0].corners = {{50.0, 50.0}};
    geometry.points = {{51.0, 50.0}};
    EXPECT_NE(error_message([&] { generate_mesh(geometry, {}); })
                  .find("divide face 0 leaves the cell faces near (50, 50)"),
              std::string::npos);
    geometry.points.clear();
    geometry.divide_faces.clear();

    // Triangle's own reason
    geometry.polygons.clear();
    geometry.points = {{0.0, 0.0}, {1.0, 0.0}};
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "Triangle could not mesh the input: Input must have at least three input "
              "vertices.");
}

TEST(Geometry, RingsCenteredOnTheBoundaryKeepTheirRegion)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.rings.push_back({{0.0, 5.0}, 1.0, 8, 7.0, 0.01, 0});
    const Mesh mesh = generate_mesh(geometry, {});
    check_mesh(mesh, 100.0);
    int ring_triangles = 0;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const Point c = centroid(mesh, triangle);
        if (std::hypot(c.x, c.y - 5.0) >= 0.9) continue;
        EXPECT_EQ(mesh.triangle_attributes[triangle], 7.0);
        EXPECT_LE(signed_area(mesh, triangle), 0.01 + TOLERANCE);
        ring_triangles++;
    }
    EXPECT_GT(ring_triangles, 50);
}

TEST(Geometry, RingsCrossedByALineKeepTheirRegion)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    // a line across the ring's outer part
    geometry.lines.push_back({{{0.0, 5.8}, {10.0, 5.8}}});
    geometry.rings.push_back({{5.0, 5.0}, 1.0, 12, 7.0, 0.01, 0});
    const Mesh mesh = generate_mesh(geometry, {});
    check_mesh(mesh, 100.0);
    int beyond = 0;
    for (std::size_t triangle = 0; triangle < mesh.triangles.size(); triangle++)
    {
        const Point c = centroid(mesh, triangle);
        if (std::hypot(c.x - 5.0, c.y - 5.0) >= 0.9) continue;
        EXPECT_EQ(mesh.triangle_attributes[triangle], 7.0);
        EXPECT_LE(signed_area(mesh, triangle), 0.01 + TOLERANCE);
        if (c.y > 5.8) beyond++;
    }
    EXPECT_GT(beyond, 3);
    // a ring of three points keeps its region inside it
    Geometry three;
    three.polygons.push_back(square(0.0, 10.0));
    three.rings.push_back({{5.0, 5.0}, 1.0, 3, 7.0, 0.01, 0});
    const Mesh small = generate_mesh(three, {});
    for (std::size_t triangle = 0; triangle < small.triangles.size(); triangle++)
    {
        const Point c = centroid(small, triangle);
        if (std::hypot(c.x - 5.0, c.y - 5.0) > 1.0)
            EXPECT_EQ(small.triangle_attributes[triangle], 0.0);
    }
}

TEST(Geometry, IgnoredFeaturesWarn)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.hole_polygons.push_back(square(2.0, 8.0));
    // an island in the hole, a region in the hole and one outside, and a
    // hole point outside
    geometry.polygons.push_back(square(4.0, 6.0));
    geometry.regions.push_back({{3.0, 3.0}, 1.0, 0.0});
    geometry.regions.push_back({{20.0, 5.0}, 2.0, 0.0});
    geometry.regions.push_back({{1.0, 1.0}, 3.0, 0.0});
    geometry.holes.push_back({30.0, 30.0});
    warnings().clear();
    const Mesh mesh = generate_mesh(geometry, {});
    const std::string ignored = " is in no triangle of the mesh, and is ignored";
    EXPECT_EQ(warnings(), (std::vector<std::string>{
                              "polygon 1 is inside hole polygon 0, and is left out of the mesh",
                              "region 0 near (3, 3)" + ignored, "region 1 near (20, 5)" + ignored,
                              "hole 0 near (30, 30) is outside the polygons, and is ignored"}));
    EXPECT_NEAR(total_area(mesh), 64.0, 1e-9);
    // a polygon crossing the hole, with its edge middles inside it, does not warn
    Geometry crossing;
    crossing.hole_polygons.push_back(square(0.0, 10.0));
    crossing.polygons.push_back({{{-1.0, 1.0}, {11.0, 1.0}, {5.0, 12.0}}});
    warnings().clear();
    generate_mesh(crossing, {});
    for (const std::string & text : warnings())
        EXPECT_EQ(text.find("is inside hole polygon"), std::string::npos) << text;
}

TEST(Geometry, NearFeaturesWarn)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.lines.push_back({{{5.0, 0.0}, {5.0, 10.0}}});
    geometry.points.push_back({5.000001, 5.0});
    warnings().clear();
    generate_mesh(geometry, {});
    ASSERT_EQ(warnings().size(), 1u);
    EXPECT_EQ(warnings()[0].rfind("a vertex of the features near (5.000001, 5) is 1e-06 from a "
                                  "segment, less than 0.001 of the spacing there;",
                                  0),
              0u)
        << warnings()[0];
    // a point a hundredth of the line's length away does not warn
    geometry.points[0].x = 5.1;
    warnings().clear();
    generate_mesh(geometry, {});
    EXPECT_TRUE(warnings().empty());
    // nor a ring near a long edge given no spacing
    Geometry wide;
    wide.polygons.push_back(square(0.0, 10000.0));
    wide.rings.push_back({{5000.0, 9.0}, 1.0, 12, 1.0, 0.1, 0});
    warnings().clear();
    generate_mesh(wide, {});
    EXPECT_TRUE(warnings().empty());
}

TEST(Geometry, RingValuesAndRepeatedFacePointsNameTheirItem)
{
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.regions.push_back({{1.0, 1.0}, 1.0, 0.0});
    geometry.rings.push_back({{5.0, 5.0}, 1.0, 8, NAN, 0.0, 0});
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }),
              "ring 0 has an attribute or area that is not finite");
    geometry.rings.clear();
    geometry.face_lines.push_back({{{5.0, 5.0}, {5.0, 5.0}}, 0.5});
    EXPECT_EQ(error_message([&] { generate_mesh(geometry, {}); }), "face line 0 repeats a point");
}

TEST(Geometry, FaceLineEndsAtTheClosingPointOfAPolygon)
{
    // a polygon closed by repeating its first point, mid-edge, as shapely gives
    Geometry geometry;
    geometry.polygons.push_back({{{5, 0}, {10, 0}, {10, 10}, {0, 10}, {0, 0}, {5, 0}}});
    geometry.face_lines.push_back({{{5.0, 0.0}, {5.0, 5.0}}, 0.5});
    MeshOptions options;
    options.conforming_delaunay = true;
    check_mesh(generate_mesh(geometry, options), 100.0);
}

TEST(Geometry, PolygonsMergedTogetherKeepTheirArea)
{
    // a square 0.5 from another, its near corners merged onto the other's,
    // at every refinement, wherever Triangle numbers the patch's first
    // triangle
    Geometry geometry;
    geometry.polygons.push_back(square(0.0, 10.0));
    geometry.polygons.push_back({{{10.5, 0.0}, {20.0, 0.0}, {20.0, 10.0}, {10.5, 10.0}}, 0.0, 0});
    MeshOptions options;
    options.merge_distance = 1.0;
    options.minimum_angle = 20.0;
    for (const double area : {0.0, 1.0, 0.1, 0.01, 0.003})
    {
        options.maximum_area = area;
        EXPECT_NEAR(total_area(generate_mesh(geometry, options)), 200.0, 1e-9) << area;
    }
    // or a point within the merge distance of an edge, which bends it
    Geometry bent;
    bent.polygons.push_back(square(0.0, 10.0));
    bent.points.push_back({5.0, -0.3});
    for (const double area : {0.0, 1.0, 0.1, 0.01, 0.003})
    {
        options.maximum_area = area;
        EXPECT_NEAR(total_area(generate_mesh(bent, options)), 101.5, 1e-9) << area;
    }
}
