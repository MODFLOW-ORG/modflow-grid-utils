// Tests the geometry of basins joined with their divides on cell faces: three
// basins of a square whose divides meet at a junction, and two basins split by
// a curved divide, are meshed on their own, joined, and every cell corner on
// a divide (the piece ends, the divides' ends, and the junction) is a corner of
// the joined Voronoi grid; a divide that does not split the basins, a basin without a part of its
// own, basins that overlap, and too few basins are errors.

#include <cmath>
#include <numbers>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "basins.hpp"
#include "error.hpp"
#include "grid.hpp"
#include "join.hpp"

using namespace triangle_utils;

namespace
{

// Mesh each basin with refinement and no points on its boundary, join the
// meshes, and give the corners on the divides farthest from a grid corner.
double farthest_corner(const std::vector<Geometry> & geometries, double spacing,
                       std::size_t & corner_count)
{
    const MeshOptions options{.maximum_area = 0.64 * spacing * spacing,
                              .minimum_angle = 28.0,
                              .conforming_delaunay = true,
                              .boundary_points = false};
    std::vector<Mesh> meshes;
    for (const Geometry & geometry : geometries) meshes.push_back(generate_mesh(geometry, options));
    std::vector<const Mesh *> parts;
    for (const Mesh & mesh : meshes) parts.push_back(&mesh);
    const Grid grid = voronoi_grid(join_meshes(parts, 0.0));
    double farthest = 0.0;
    corner_count = 0;
    for (const Geometry & geometry : geometries)
        for (const DivideFaces & faces : geometry.divide_faces)
            for (const Point & corner : faces.corners)
            {
                double nearest = HUGE_VAL;
                for (const Point & vertex : grid.vertices)
                    nearest =
                        std::min(nearest, std::hypot(vertex.x - corner.x, vertex.y - corner.y));
                farthest = std::max(farthest, nearest);
                corner_count++;
            }
    return farthest;
}

std::string error_of(const std::vector<Chain> & basins, const std::vector<Chain> & divides)
{
    try
    {
        basin_geometries(basins, divides);
    }
    catch (const Error & error)
    {
        return error.what();
    }
    return "";
}

} // namespace

TEST(Basins, ThreeBasinsMeetAtAJunction)
{
    // a 300-m square split up, left, and down from its center
    const double spacing = 10.0;
    const std::vector<Chain> basins = {
        {{{0, 150}, {150, 150}, {150, 300}, {0, 300}}, 0.0, 1},
        {{{0, 0}, {150, 0}, {150, 150}, {0, 150}}, 0.0, 2},
        {{{150, 0}, {300, 0}, {300, 300}, {150, 300}, {150, 150}}, 0.0, 3},
    };
    const std::vector<Chain> divides = {
        {{{150, 150}, {150, 300}}, spacing, 0},
        {{{150, 150}, {0, 150}}, spacing, 0},
        {{{150, 150}, {150, 0}}, spacing, 0},
    };
    const auto geometries = basin_geometries(basins, divides);
    ASSERT_EQ(geometries.size(), 3u);
    for (std::size_t basin = 0; basin < 3; basin++)
    {
        ASSERT_EQ(geometries[basin].polygons.size(), 1u);
        EXPECT_EQ(geometries[basin].polygons[0].marker, basins[basin].marker);
        EXPECT_FALSE(geometries[basin].divide_faces.empty());
    }
    std::size_t count = 0;
    EXPECT_LT(farthest_corner(geometries, spacing, count), 1e-9);
    // each basin has the junction among its corners
    EXPECT_GT(count, 3u * 300u / spacing);
    for (const Geometry & geometry : geometries)
    {
        bool junction = false;
        for (const DivideFaces & faces : geometry.divide_faces)
            for (const Point & corner : faces.corners)
                junction = junction || std::hypot(corner.x - 150.0, corner.y - 150.0) < 1e-9;
        EXPECT_TRUE(junction);
    }
}

TEST(Basins, TwoBasinsSplitByACurvedDivide)
{
    // a 1,000 by 600-m rectangle split by an arc from bottom to top
    const double spacing = 25.0;
    std::vector<Point> divide;
    for (int k = 0; k <= 8; k++)
    {
        const double y = 600.0 * k / 8.0;
        divide.push_back({500.0 + 120.0 * std::sin(std::numbers::pi * y / 600.0), y});
    }
    std::vector<Point> left{{0, 0}};
    for (const Point & point : divide) left.push_back(point);
    left.push_back({0, 600});
    std::vector<Point> right{{1000, 0}, {1000, 600}};
    for (auto point = divide.rbegin(); point != divide.rend(); ++point) right.push_back(*point);
    const auto geometries =
        basin_geometries({{left, 0.0, 1}, {right, 0.0, 2}}, {{divide, spacing, 0}});
    ASSERT_EQ(geometries.size(), 2u);
    std::size_t count = 0;
    EXPECT_LT(farthest_corner(geometries, spacing, count), 1e-9);
    EXPECT_GT(count, 2u * 600u / spacing);
}

TEST(Basins, Errors)
{
    const std::vector<Chain> halves = {
        {{{0, 0}, {100, 0}, {100, 100}, {0, 100}}, 0.0, 1},
        {{{100, 0}, {200, 0}, {200, 100}, {100, 100}}, 0.0, 2},
    };
    // a divide that does not reach across leaves the halves one part
    EXPECT_NE(error_of(halves, {{{{100, 0}, {100, 60}}, 10.0, 0}}).find("not mostly in one basin"),
              std::string::npos);
    // without a divide between the middle and the wider right strip, the
    // middle has no part of its own
    const std::vector<Chain> strips = {
        halves[0], halves[1], {{{200, 0}, {400, 0}, {400, 100}, {200, 100}}, 0.0, 3}};
    EXPECT_NE(error_of(strips, {{{{100, 0}, {100, 100}}, 10.0, 0}}).find("basin 1 has no part"),
              std::string::npos);
    EXPECT_NE(error_of({halves[0], halves[0]}, {{{{50, 0}, {50, 100}}, 10.0, 0}}).find("overlap"),
              std::string::npos);
    EXPECT_NE(error_of({halves[0]}, {{{{50, 0}, {50, 100}}, 10.0, 0}}).find("at least 2"),
              std::string::npos);
    EXPECT_NE(error_of(halves, {{{{100, 0}, {100, 100}}, 0.0, 0}}).find("must be positive"),
              std::string::npos);
}
