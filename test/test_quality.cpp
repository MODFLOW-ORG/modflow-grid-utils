// Tests the quality of grids: a mesh of equilateral triangles and its
// Voronoi grid have connections perpendicular to their faces that bisect
// them, a triangle grid's centroids do not where its triangles are not
// equilateral, the cells' angles and areas are those of their shapes with
// repeated corners skipped, a face not between the centers gives an infinite
// offset, a line beyond a face's end misses it, and an invalid grid is an error.

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "error.hpp"
#include "grid.hpp"
#include "quality.hpp"

using namespace triangle_utils;

namespace
{

constexpr double TOLERANCE = 1e-9;

// A hexagon of six equilateral triangles of side 1 around the origin.
Mesh hexagon_mesh()
{
    Mesh mesh;
    mesh.vertices.push_back({0.0, 0.0});
    for (int i = 0; i < 6; i++)
    {
        const double theta = i * std::numbers::pi / 3.0;
        mesh.vertices.push_back({std::cos(theta), std::sin(theta)});
    }
    for (int i = 0; i < 6; i++) mesh.triangles.push_back({0, 1 + i, 1 + (i + 1) % 6});
    return mesh;
}

double largest(const std::vector<double> & values)
{
    return *std::max_element(values.begin(), values.end());
}

} // namespace

TEST(Quality, EquilateralTrianglesArePerpendicularAndBisected)
{
    const Grid grid = triangle_grid(hexagon_mesh(), TriangleCenter::CENTROID);
    const GridQuality quality = grid_quality(grid);
    ASSERT_EQ(quality.smallest_angles.size(), 6u);
    for (const double angle : quality.smallest_angles) EXPECT_NEAR(angle, 60.0, TOLERANCE);
    for (const double area : quality.areas) EXPECT_NEAR(area, std::sqrt(3.0) / 4.0, TOLERANCE);
    ASSERT_EQ(quality.area_ratios.size(), connect_cells(grid).cells.size());
    EXPECT_NEAR(largest(quality.area_ratios), 1.0, TOLERANCE);
    EXPECT_NEAR(largest(quality.nonorthogonal_angles), 0.0, 1e-6);
    EXPECT_NEAR(largest(quality.face_offsets), 0.0, TOLERANCE);
}

TEST(Quality, VoronoiGridOfEquilateralTrianglesIsPerpendicular)
{
    const Grid grid = voronoi_grid(hexagon_mesh());
    const GridQuality quality = grid_quality(grid);
    // the center cell is a regular hexagon
    EXPECT_NEAR(*std::max_element(quality.smallest_angles.begin(), quality.smallest_angles.end()),
                120.0, TOLERANCE);
    EXPECT_NEAR(largest(quality.nonorthogonal_angles), 0.0, 1e-6);
    EXPECT_EQ(quality.face_offsets.size(), connect_cells(grid).cells.size());
}

TEST(Quality, CentroidsOfUnequalTrianglesAreNotPerpendicular)
{
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {4.0, 0.0}, {1.0, 3.0}, {3.0, -1.0}};
    mesh.triangles = {{0, 1, 2}, {1, 0, 3}};
    const GridQuality quality = grid_quality(triangle_grid(mesh, TriangleCenter::CENTROID));
    ASSERT_EQ(quality.nonorthogonal_angles.size(), 2u);
    // the centroids (5/3, 1) and (7/3, -1/3) against the normal along y
    const double expected = std::atan2(2.0 / 3.0, 4.0 / 3.0) * 180.0 / std::numbers::pi;
    EXPECT_NEAR(quality.nonorthogonal_angles[0], expected, 1e-9);
    EXPECT_NEAR(quality.nonorthogonal_angles[1], expected, 1e-9);
    EXPECT_NEAR(quality.area_ratios[0], 3.0, TOLERANCE);
    // the line crosses y = 0 at x = 13/6, 1/6 from the midpoint, over the
    // distance between the centers, sqrt(20) / 3
    EXPECT_NEAR(quality.face_offsets[0], 0.5 / std::sqrt(20.0), TOLERANCE);
    EXPECT_NEAR(quality.face_offsets[1], 0.5 / std::sqrt(20.0), TOLERANCE);
    EXPECT_EQ(quality.missed_faces, 0);
}

TEST(Quality, CircumcentersOfAcuteTrianglesAreOnTheBisector)
{
    Mesh mesh;
    mesh.vertices = {{0.0, 0.0}, {4.0, 0.0}, {1.5, 3.0}, {2.5, -2.5}};
    mesh.triangles = {{0, 1, 2}, {1, 0, 3}};
    const GridQuality quality = grid_quality(triangle_grid(mesh, TriangleCenter::CIRCUMCENTER));
    EXPECT_NEAR(largest(quality.nonorthogonal_angles), 0.0, 1e-6);
    EXPECT_NEAR(largest(quality.face_offsets), 0.0, TOLERANCE);
}

TEST(Quality, AnglesOfASquareCellWithARepeatedCorner)
{
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {0.0, 2.0}, {2.0, 2.0}, {2.0, 1.0},
                     {2.0, 0.0}, {2.0, 2.0}, {0.0, 0.0}};
    // clockwise, with a corner on a side, a corner repeated at the same
    // point, and the first corner repeated last
    grid.cells = {{0, 1, 2, 5, 3, 4, 6}};
    grid.centers = {{1.0, 1.0}};
    grid.sources = {-1};
    const GridQuality quality = grid_quality(grid);
    EXPECT_NEAR(quality.smallest_angles[0], 90.0, TOLERANCE);
    EXPECT_NEAR(quality.areas[0], 4.0, TOLERANCE);
    EXPECT_TRUE(quality.area_ratios.empty());
}

TEST(Quality, InvalidGridIsAnError)
{
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}};
    grid.cells = {{0, 1, 99}};
    grid.centers = {{0.3, 0.3}};
    grid.sources = {-1};
    EXPECT_THROW(grid_quality(grid), Error);
}

TEST(Quality, CenterBeyondAFaceHasAnInfiniteOffset)
{
    // two unit squares, the first centered past the face they share
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0}, {2.0, 1.0}, {2.0, 0.0}};
    grid.cells = {{0, 1, 2, 3}, {3, 2, 4, 5}};
    grid.centers = {{1.6, 0.5}, {1.5, 0.5}};
    grid.sources = {-1, -1};
    const GridQuality quality = grid_quality(grid);
    ASSERT_EQ(quality.face_offsets.size(), 2u);
    EXPECT_TRUE(std::isinf(quality.face_offsets[0]));
    EXPECT_NEAR(quality.nonorthogonal_angles[0], 180.0, TOLERANCE);
    // the second center short of the face, on the first cell's side
    grid.centers = {{0.5, 0.5}, {0.8, 0.5}};
    const GridQuality short_of = grid_quality(grid);
    EXPECT_TRUE(std::isinf(short_of.face_offsets[0]));
    EXPECT_TRUE(std::isinf(short_of.face_offsets[1]));
}

TEST(Quality, LineBeyondAFaceEndMissesIt)
{
    // two unit squares sharing the face x = 1 from y = 0 to 1, with centers
    // whose line crosses it at y = 1.5
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0}, {2.0, 1.0}, {2.0, 0.0}};
    grid.cells = {{0, 1, 2, 3}, {3, 2, 4, 5}};
    grid.centers = {{0.5, 1.5}, {1.5, 1.5}};
    grid.sources = {-1, -1};
    GridQuality quality = grid_quality(grid);
    EXPECT_EQ(quality.missed_faces, 1);
    EXPECT_NEAR(quality.face_offsets[0], 1.0, TOLERANCE);
    // at the face's end, as a boundary cell's line is, it does not miss
    grid.centers = {{0.5, 1.0}, {1.5, 1.0}};
    quality = grid_quality(grid);
    EXPECT_EQ(quality.missed_faces, 0);
}
