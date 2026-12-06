// Tests the geometry of basins joined with their divides on cell faces: three
// basins of a square whose divides meet at a junction, at 90 or 50.2 degrees,
// the same at UTM-scale coordinates, two basins split by a curved divide, and
// a basin two spacings wide between two others are meshed on their own,
// joined, and every cell corner on a divide (the piece ends, the divides'
// ends, and the junction) is a corner of the joined Voronoi grid; a divide
// that does not split the basins or leaves their shared edges, a basin without a part of its own, a basin
// one spacing wide, basins that overlap, and too few basins are errors. The
// divides derived from the edges basins share run from the junction to the
// boundary, in either direction of a ring, and split where the basins beside
// them change; an edge in three basins, a basin inside another, and a
// coordinate that is not finite are errors.

#include <algorithm>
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

TEST(Basins, ThreeBasinsAtUtmCoordinates)
{
    // the square of three basins moved to UTM-scale coordinates
    const double spacing = 10.0, x0 = 500000.0, y0 = 4000000.0;
    std::vector<Chain> basins = {
        {{{0, 150}, {150, 150}, {150, 300}, {0, 300}}, 0.0, 1},
        {{{0, 0}, {150, 0}, {150, 150}, {0, 150}}, 0.0, 2},
        {{{150, 0}, {300, 0}, {300, 300}, {150, 300}, {150, 150}}, 0.0, 3},
    };
    std::vector<Chain> divides = {
        {{{150, 150}, {150, 300}}, spacing, 0},
        {{{150, 150}, {0, 150}}, spacing, 0},
        {{{150, 150}, {150, 0}}, spacing, 0},
    };
    for (auto * chains : {&basins, &divides})
        for (Chain & chain : *chains)
            for (Point & point : chain.points) point = {point.x + x0, point.y + y0};
    const auto geometries = basin_geometries(basins, divides);
    ASSERT_EQ(geometries.size(), 3u);
    std::size_t count = 0;
    EXPECT_LT(farthest_corner(geometries, spacing, count), 1e-6);
    EXPECT_GT(count, 3u * 300u / spacing);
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

TEST(Basins, DividesMeetAtASmallAngle)
{
    // a 300-m square split right of a junction and by two divides 50.2
    // degrees apart to its left, so few triangles lie between them there
    const double spacing = 10.0;
    const std::vector<Chain> basins = {
        {{{150, 150}, {150, 300}, {0, 300}, {0, 225}, {60, 225}}, 0.0, 1},
        {{{0, 0}, {150, 0}, {150, 150}, {60, 225}, {0, 225}}, 0.0, 2},
        {{{150, 0}, {300, 0}, {300, 300}, {150, 300}, {150, 150}}, 0.0, 3},
    };
    const std::vector<Chain> divides = {
        {{{150, 150}, {150, 300}}, spacing, 0},
        {{{150, 150}, {60, 225}, {0, 225}}, spacing, 0},
        {{{150, 150}, {150, 0}}, spacing, 0},
    };
    const auto geometries = basin_geometries(basins, divides);
    ASSERT_EQ(geometries.size(), 3u);
    std::size_t count = 0;
    EXPECT_LT(farthest_corner(geometries, spacing, count), 1e-9);
}

TEST(Basins, NarrowBasinBetweenTwoOthers)
{
    // a 300-m square split into strips, the middle one two spacings wide
    const double spacing = 10.0;
    const std::vector<Chain> basins = {
        {{{0, 0}, {140, 0}, {140, 300}, {0, 300}}, 0.0, 1},
        {{{140, 0}, {160, 0}, {160, 300}, {140, 300}}, 0.0, 2},
        {{{160, 0}, {300, 0}, {300, 300}, {160, 300}}, 0.0, 3},
    };
    const std::vector<Chain> divides = {
        {{{140, 0}, {140, 300}}, spacing, 0},
        {{{160, 0}, {160, 300}}, spacing, 0},
    };
    const auto geometries = basin_geometries(basins, divides);
    ASSERT_EQ(geometries.size(), 3u);
    std::size_t count = 0;
    EXPECT_LT(farthest_corner(geometries, spacing, count), 1e-9);
    EXPECT_GT(count, 2u * 300u / spacing);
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
    // a basin one spacing wide has no triangles of its own between its divides
    const std::vector<Chain> narrow = {{{{0, 0}, {95, 0}, {95, 100}, {0, 100}}, 0.0, 1},
                                       {{{95, 0}, {105, 0}, {105, 100}, {95, 100}}, 0.0, 2},
                                       {{{105, 0}, {200, 0}, {200, 100}, {105, 100}}, 0.0, 3}};
    EXPECT_NE(error_of(narrow, {{{{95, 0}, {95, 100}}, 10.0, 0}, {{{105, 0}, {105, 100}}, 10.0, 0}})
                  .find("two spacings apart"),
              std::string::npos);
    EXPECT_NE(error_of({halves[0], halves[0]}, {{{{50, 0}, {50, 100}}, 10.0, 0}}).find("overlap"),
              std::string::npos);
    EXPECT_NE(error_of({halves[0]}, {{{{50, 0}, {50, 100}}, 10.0, 0}}).find("at least 2"),
              std::string::npos);
    EXPECT_NE(error_of(halves, {{{{100, 0}, {100, 100}}, 0.0, 0}}).find("must be positive"),
              std::string::npos);
    // a divide off the shared edge, or cutting across between its points
    EXPECT_EQ(error_of(halves, {{{{90, 0}, {90, 100}}, 10.0, 0}}),
              "divide 0 near (90, 0) is not on an edge two basins share");
    EXPECT_EQ(error_of(halves, {{{{100, 0}, {150, 50}, {100, 100}}, 10.0, 0}}),
              "divide 0 near (100, 0) is not on an edge two basins share");
    // a basin's coordinate that is not finite, when the divides are derived
    std::vector<Chain> bad = halves;
    bad[0].points[1].x = NAN;
    try
    {
        shared_divides(bad, 10.0);
        ADD_FAILURE();
    }
    catch (const Error & error)
    {
        EXPECT_STREQ(error.what(), "basin 0 has a coordinate that is not finite");
    }
}

TEST(Basins, SharedDivides)
{
    // the three basins of ThreeBasinsMeetAtAJunction, the first closed and
    // with a point on the left divide, which the second gives twice
    const std::vector<Chain> basins = {
        {{{0, 150}, {75, 150}, {150, 150}, {150, 300}, {0, 300}, {0, 150}}, 0.0, 1},
        {{{0, 0}, {150, 0}, {150, 150}, {75, 150}, {75, 150}, {0, 150}}, 0.0, 2},
        {{{150, 0}, {300, 0}, {300, 300}, {150, 300}, {150, 150}}, 0.0, 3},
    };
    const auto divides = shared_divides(basins, 10.0);
    ASSERT_EQ(divides.size(), 3u);
    std::vector<Point> ends;
    for (const Chain & divide : divides)
    {
        EXPECT_EQ(divide.spacing, 10.0);
        // each from the junction
        EXPECT_EQ(divide.points.front().x, 150.0);
        EXPECT_EQ(divide.points.front().y, 150.0);
        ends.push_back(divide.points.back());
    }
    std::sort(ends.begin(), ends.end(), [](const Point & a, const Point & b)
              { return a.x < b.x || (a.x == b.x && a.y < b.y); });
    EXPECT_EQ(ends[0].x, 0.0);
    EXPECT_EQ(ends[0].y, 150.0);
    EXPECT_EQ(ends[1].y, 0.0);
    EXPECT_EQ(ends[2].y, 300.0);
    // the given divides' basin geometries take them
    EXPECT_EQ(basin_geometries(basins, divides).size(), 3u);

    // two basins with no junction share one divide, boundary to boundary
    const std::vector<Chain> halves = {
        {{{0, 0}, {100, 0}, {100, 50}, {100, 100}, {0, 100}}, 0.0, 1},
        {{{100, 0}, {200, 0}, {200, 100}, {100, 100}, {100, 50}}, 0.0, 2},
    };
    const auto split = shared_divides(halves, 5.0);
    ASSERT_EQ(split.size(), 1u);
    EXPECT_EQ(split[0].points.size(), 3u);
    // the same with the second basin clockwise
    auto clockwise = halves;
    std::reverse(clockwise[1].points.begin(), clockwise[1].points.end());
    EXPECT_EQ(shared_divides(clockwise, 5.0).size(), 1u);

    // two basins on a third that touch only where the boundary pinches
    // between them: the third's edges with each are two divides
    const std::vector<Chain> pinched = {
        {{{0, 0}, {200, 0}, {200, 50}, {100, 50}, {0, 50}}, 0.0, 1},
        {{{0, 50}, {100, 50}, {50, 100}}, 0.0, 2},
        {{{100, 50}, {200, 50}, {150, 100}}, 0.0, 3},
    };
    EXPECT_EQ(shared_divides(pinched, 5.0).size(), 2u);

    const auto error = [](const std::vector<Chain> & given)
    {
        try
        {
            shared_divides(given, 10.0);
        }
        catch (const Error & caught)
        {
            return std::string(caught.what());
        }
        return std::string();
    };
    EXPECT_NE(error({halves[0], halves[0], halves[1]}).find("at most 2"), std::string::npos);
    const std::vector<Chain> inside = {
        {{{0, 0},
          {100, 0},
          {100, 100},
          {0, 100},
          {0, 0},
          {40, 40},
          {40, 60},
          {60, 60},
          {60, 40},
          {40, 40}},
         0.0,
         1},
        {{{40, 40}, {60, 40}, {60, 60}, {40, 60}}, 0.0, 2},
    };
    EXPECT_NE(error(inside).find("is a loop"), std::string::npos);
    try
    {
        shared_divides(halves, 0.0);
        ADD_FAILURE();
    }
    catch (const Error & caught)
    {
        EXPECT_NE(std::string(caught.what()).find("must be positive"), std::string::npos);
    }
}
