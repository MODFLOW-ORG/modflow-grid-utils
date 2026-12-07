// Tests joining meshes: two squares that share a seam join into one mesh
// with one copy of each seam vertex and segment and neighbors across the
// seam; a seam vertex on one side only, two vertices of one mesh that
// would become one, overlapping meshes, different attribute counts, and an
// edge that is not Delaunay are errors, as are coordinates not finite or too
// large for the merge distance; no meshes join into none, three meshes meet
// at a point, vertices of negative coordinates merge within the distance, a
// boundary edge shorter than it is not a seam, and markers, attributes, area
// limits, and fixed vertices carry over.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "error.hpp"
#include "join.hpp"

using namespace triangle_utils;

namespace
{

// The unit square from x0 to x0 + 1, split at its seam point (x0 + 1, 0.5)
// when right_middle, and at (x0, 0.5) when left_middle, fanned from its
// middle, with its outline as segments marked with marker.
Mesh square(double x0, bool left_middle, bool right_middle, int marker)
{
    Mesh mesh;
    std::vector<Point> ring = {{x0, 0.0}, {x0 + 1.0, 0.0}};
    if (right_middle) ring.push_back({x0 + 1.0, 0.5});
    ring.push_back({x0 + 1.0, 1.0});
    ring.push_back({x0, 1.0});
    if (left_middle) ring.push_back({x0, 0.5});
    mesh.vertices = ring;
    mesh.vertices.push_back({x0 + 0.5, 0.5});
    const int middle = static_cast<int>(ring.size());
    for (int i = 0; i < middle; i++)
    {
        const int next = (i + 1) % middle;
        mesh.triangles.push_back({i, next, middle});
        mesh.segments.push_back({i, next});
        mesh.segment_markers.push_back(marker);
    }
    return mesh;
}

std::string error_of(const std::vector<const Mesh *> & meshes, double distance)
{
    try
    {
        join_meshes(meshes, distance);
    }
    catch (const Error & error)
    {
        return error.what();
    }
    return "";
}

} // namespace

TEST(Join, SquaresShareASeam)
{
    const Mesh left = square(0.0, false, true, 1);
    Mesh right = square(1.0, true, false, 2);
    // within the merge distance of the left square's corner
    right.vertices[0].x += 1e-12;
    const Mesh joined = join_meshes({&left, &right}, 1e-9);
    // 6 + 6 vertices, 3 of them shared
    EXPECT_EQ(joined.vertices.size(), 9u);
    EXPECT_EQ(joined.triangles.size(), 10u);
    // 5 + 5 segments, 2 of them on the seam
    EXPECT_EQ(joined.segments.size(), 8u);
    int across = 0;
    for (std::size_t triangle = 0; triangle < 5; triangle++)
        for (const int neighbor : joined.neighbors[triangle])
            if (neighbor >= 5) across++;
    EXPECT_EQ(across, 2);
    // the seam's segments keep the left square's marker
    for (std::size_t segment = 0; segment < joined.segments.size(); segment++)
    {
        const auto & ends = joined.segments[segment];
        if (joined.vertices[ends[0]].x == 1.0 && joined.vertices[ends[1]].x == 1.0)
        {
            EXPECT_EQ(joined.segment_markers[segment], 1);
        }
    }
}

TEST(Join, SeamVertexOnOneSide)
{
    const Mesh left = square(0.0, false, false, 1);
    const Mesh right = square(1.0, true, false, 1);
    EXPECT_NE(error_of({&left, &right}, 1e-9).find("on one side only"), std::string::npos);
}

TEST(Join, SeamVertexOnOneSideToRoundOff)
{
    // (0.9, 0.3) is on the edge from (0, 0) to (3, 1) only to round-off
    Mesh a;
    a.vertices = {{0.0, 0.0}, {3.0, 1.0}, {0.0, 2.0}};
    a.triangles = {{0, 1, 2}};
    Mesh b;
    b.vertices = {{0.0, 0.0}, {0.9, 0.3}, {3.0, 1.0}, {3.0, -1.0}};
    b.triangles = {{0, 3, 1}, {1, 3, 2}};
    EXPECT_NE(error_of({&a, &b}, 0.0).find("on one side only"), std::string::npos);
}

TEST(Join, Overlap)
{
    const Mesh mesh = square(0.0, false, false, 1);
    EXPECT_NE(error_of({&mesh, &mesh}, 1e-9).find("overlap"), std::string::npos);
}

TEST(Join, AttributeCounts)
{
    const Mesh left = square(0.0, false, false, 1);
    Mesh right = square(1.0, false, false, 1);
    right.triangle_attribute_count = 1;
    right.triangle_attributes.assign(right.triangles.size(), 1.0);
    EXPECT_NE(error_of({&left, &right}, 1e-9).find("attributes"), std::string::npos);
}

TEST(Join, NotDelaunay)
{
    // thin triangles either side of the seam x = 1, whose angles opposite it
    // are each about 157 degrees
    Mesh left;
    left.vertices = {{1.0, 0.0}, {1.0, 1.0}, {0.9, 0.5}};
    left.triangles = {{0, 1, 2}};
    Mesh right;
    right.vertices = {{1.0, 1.0}, {1.0, 0.0}, {1.1, 0.5}};
    right.triangles = {{0, 1, 2}};
    EXPECT_NE(error_of({&left, &right}, 1e-9).find("not Delaunay"), std::string::npos);
}

TEST(Join, BadDistance)
{
    const Mesh mesh = square(0.0, false, false, 1);
    EXPECT_THROW(join_meshes({&mesh}, -1.0), Error);
}

TEST(Join, MergeWithinOneMesh)
{
    // a merge distance as wide as the squares' corners are apart
    const Mesh left = square(0.0, false, true, 1);
    const Mesh right = square(1.0, true, false, 1);
    EXPECT_NE(error_of({&left, &right}, 0.6).find("would become one"), std::string::npos);
}

TEST(Join, NoMeshes)
{
    const Mesh joined = join_meshes({}, 0.0);
    EXPECT_TRUE(joined.vertices.empty());
    EXPECT_TRUE(joined.triangles.empty());
}

TEST(Join, SameSideOverlap)
{
    // two triangles above the edge from (0, 0) to (1, 0)
    Mesh low;
    low.vertices = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    low.triangles = {{0, 1, 2}};
    Mesh high;
    high.vertices = {{0.0, 0.0}, {1.0, 0.0}, {0.5, 0.2}};
    high.triangles = {{0, 1, 2}};
    EXPECT_NE(error_of({&low, &high}, 0.0).find("overlap"), std::string::npos);
}

TEST(Join, ThreeMeshesMeetAtAPoint)
{
    // three triangles around (0, 0), each from its own mesh
    Mesh a, b, c;
    a.vertices = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    a.triangles = {{0, 1, 2}};
    b.vertices = {{0.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}};
    b.triangles = {{0, 1, 2}};
    c.vertices = {{0.0, 0.0}, {-1.0, 0.0}, {0.0, -1.0}};
    c.triangles = {{0, 1, 2}};
    const Mesh joined = join_meshes({&a, &b, &c}, 0.0);
    // 9 vertices: the middle shared by all three, and (0, 1) and (-1, 0)
    // by two each
    EXPECT_EQ(joined.vertices.size(), 5u);
}

TEST(Join, KeepsValues)
{
    Mesh left = square(0.0, false, false, 0);
    Mesh right = square(1.0, false, false, 3);
    left.vertex_markers.assign(left.vertices.size(), 0);
    right.vertex_markers.assign(right.vertices.size(), 2);
    left.triangle_attribute_count = right.triangle_attribute_count = 1;
    left.triangle_attributes.assign(left.triangles.size(), 1.0);
    right.triangle_attributes.assign(right.triangles.size(), 2.0);
    right.triangle_area_limits.assign(right.triangles.size(), 0.5);
    left.fixed_vertices = {4};
    right.fixed_vertices = {0, 4};
    const Mesh joined = join_meshes({&left, &right}, 0.0);
    ASSERT_EQ(joined.vertices.size(), 8u);
    // the shared corners take the right square's nonzero marker, and the
    // left's own vertices keep 0
    EXPECT_EQ(joined.vertex_markers[1], 2);
    EXPECT_EQ(joined.vertex_markers[0], 0);
    EXPECT_EQ(joined.triangle_attributes.front(), 1.0);
    EXPECT_EQ(joined.triangle_attributes.back(), 2.0);
    // the left square's triangles have no limit
    EXPECT_EQ(joined.triangle_area_limits.front(), 0.0);
    EXPECT_EQ(joined.triangle_area_limits.back(), 0.5);
    // the left middle, the right's corner (the left's), and the right middle
    EXPECT_EQ(joined.fixed_vertices.size(), 3u);
    // the seam's segment, marked 0 on the left, takes the right's marker
    for (std::size_t segment = 0; segment < joined.segments.size(); segment++)
    {
        const auto & ends = joined.segments[segment];
        if (joined.vertices[ends[0]].x == 1.0 && joined.vertices[ends[1]].x == 1.0)
        {
            EXPECT_EQ(joined.segment_markers[segment], 3);
        }
    }
}

TEST(Join, NegativeCoordinatesWithinDistance)
{
    // the squares left of x = 0, their shared corners 1e-7 apart across a
    // cell boundary of the 1e-6 search
    const Mesh left = square(-2.0, false, false, 1);
    Mesh right = square(-1.0, false, false, 1);
    for (Point & vertex : right.vertices)
        if (vertex.x == -1.0) vertex.x -= 1e-7;
    const Mesh joined = join_meshes({&left, &right}, 1e-6);
    EXPECT_EQ(joined.vertices.size(), 8u);
}

TEST(Join, ShortBoundaryEdge)
{
    // a boundary edge shorter than the merge distance is not a seam
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 0.01}, {0.0, 1.0}};
    mesh.triangles = {{0, 1, 2}, {0, 2, 3}};
    EXPECT_NO_THROW(join_meshes({&mesh}, 0.05));
}

TEST(Join, BadCoordinates)
{
    Mesh mesh = square(0.0, false, false, 1);
    mesh.vertices.push_back({std::nan(""), 0.0});
    EXPECT_NE(error_of({&mesh}, 0.0).find("finite"), std::string::npos);
    const Mesh far = square(5e6, false, false, 1);
    EXPECT_NE(error_of({&far}, 1e-13).find("too small"), std::string::npos);
}
