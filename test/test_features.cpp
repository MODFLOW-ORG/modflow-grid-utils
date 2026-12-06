// Tests mapping lines and marked segments to cells: the lengths sum to the
// line's or segments' length, and the cells are in order along the line;
// points and lines with elevations are also in the layer that holds them,
// one with thickness where one without it shares their elevation, and one
// without only where none with thickness holds it. The cell pairs a barrier
// line separates are on its two sides, their faces form one wall along it,
// and in layers only active cells are paired. A line keeps its digitized
// direction when Triangle adds most of its vertices, its ends are an
// earlier feature's, or other lines cross it, and a boundary loop runs as it
// was digitized.

#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <set>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "connections.hpp"
#include "error.hpp"
#include "features.hpp"
#include "geometry.hpp"
#include "grid.hpp"
#include "layers.hpp"

using namespace triangle_utils;

namespace
{

constexpr double TOLERANCE = 1e-9;
constexpr int BOUNDARY = 1;
constexpr int RIVER = 3;
const std::vector<Point> RIVER_LINE = {{2.0, 0.0}, {3.0, 5.0}, {2.5, 10.0}};

// A square crossed by a river, meshed with conforming Delaunay triangles.
Mesh square_mesh()
{
    Geometry geometry;
    geometry.polygons.push_back(
        {{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 0.0, BOUNDARY});
    geometry.lines.push_back({RIVER_LINE, 0.5, RIVER});
    MeshOptions options;
    options.maximum_area = 0.3;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    return generate_mesh(geometry, options);
}

double line_length(const std::vector<Point> & line)
{
    double length = 0.0;
    for (std::size_t i = 0; i + 1 < line.size(); i++)
        length += std::hypot(line[i + 1].x - line[i].x, line[i + 1].y - line[i].y);
    return length;
}

// The point a distance along a line.
Point along(const std::vector<Point> & line, double distance)
{
    for (std::size_t i = 0; i + 1 < line.size(); i++)
    {
        const double length = std::hypot(line[i + 1].x - line[i].x, line[i + 1].y - line[i].y);
        if (distance <= length || i + 2 == line.size())
        {
            const double f = distance / length;
            return {line[i].x + f * (line[i + 1].x - line[i].x),
                    line[i].y + f * (line[i + 1].y - line[i].y)};
        }
        distance -= length;
    }
    return line.back();
}

// Whether a polygon contains a point, or has it on a face.
bool touches(const Grid & grid, int cell, const Point & point)
{
    const auto & corners = grid.cells[cell];
    bool inside = false;
    for (std::size_t i = 0, j = corners.size() - 1; i < corners.size(); j = i++)
    {
        const Point & a = grid.vertices[corners[i]];
        const Point & b = grid.vertices[corners[j]];
        const double cross = (b.x - a.x) * (point.y - a.y) - (b.y - a.y) * (point.x - a.x);
        const double dot = (point.x - a.x) * (point.x - b.x) + (point.y - a.y) * (point.y - b.y);
        if (std::abs(cross) <= TOLERANCE * std::hypot(b.x - a.x, b.y - a.y) && dot <= 0.0)
            return true;
        if ((a.y > point.y) != (b.y > point.y) &&
            point.x < a.x + (point.y - a.y) * (b.x - a.x) / (b.y - a.y))
            inside = !inside;
    }
    return inside;
}

// Check that the parts follow the line in order, without gaps, from its
// start, sum to its length, and lie in their cells.
void check_along(const Grid & grid, const std::vector<Point> & line,
                 const std::vector<CellLength> & parts)
{
    ASSERT_FALSE(parts.empty());
    EXPECT_NEAR(parts.front().start, 0.0, TOLERANCE);
    double sum = 0.0;
    for (std::size_t i = 0; i < parts.size(); i++)
    {
        EXPECT_GT(parts[i].length, 0.0);
        sum += parts[i].length;
        if (i > 0)
        {
            EXPECT_NEAR(parts[i].start, parts[i - 1].start + parts[i - 1].length, TOLERANCE);
            EXPECT_NE(parts[i].cell, parts[i - 1].cell) << "part " << i;
        }
        const Point middle = along(line, parts[i].start + 0.5 * parts[i].length);
        EXPECT_TRUE(touches(grid, parts[i].cell, middle)) << "part " << i;
    }
    EXPECT_NEAR(sum, line_length(line), TOLERANCE * line_length(line));
}

// A grid of n by n unit squares, numbered by row from the bottom, with
// corners clockwise.
Grid squares(int n)
{
    Grid grid;
    for (int row = 0; row <= n; row++)
        for (int column = 0; column <= n; column++)
            grid.vertices.push_back({static_cast<double>(column), static_cast<double>(row)});
    for (int row = 0; row < n; row++)
        for (int column = 0; column < n; column++)
        {
            const int a = row * (n + 1) + column;
            grid.cells.push_back({a, a + n + 1, a + n + 2, a + 1});
            grid.centers.push_back({column + 0.5, row + 0.5});
        }
    return grid;
}

// Two layers of a 2 by 2 grid of unit squares: the top at 10, and bottoms
// at 5 and 0.
Layers two_layers(const Grid & grid)
{
    return layer_grid(grid, 2, std::vector<double>(4, 10.0),
                      {5.0, 5.0, 5.0, 5.0, 0.0, 0.0, 0.0, 0.0}, {}, 0.0);
}

std::vector<int> cells_of(const std::vector<CellLength> & parts)
{
    std::vector<int> cells;
    for (const CellLength & part : parts) cells.push_back(part.cell);
    return cells;
}

// A quadrilateral at UTM coordinates crossed by a river line marked RIVER,
// meshed with conforming Delaunay triangles.
Mesh projected_mesh(std::vector<Point> & river)
{
    const double x = 512345.3, y = 4612345.7;
    river = {{x + 100.1, y + 50.3}, {x + 433.7, y + 287.9}, {x + 611.3, y + 255.1}};
    Geometry geometry;
    geometry.polygons.push_back(
        {{{x, y}, {x + 700.3, y + 3.1}, {x + 710.7, y + 411.9}, {x - 7.3, y + 400.1}},
         0.0,
         BOUNDARY});
    geometry.lines.push_back({river, 0.0, RIVER});
    MeshOptions options;
    options.maximum_area = 300.0;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    return generate_mesh(geometry, options);
}

} // namespace

TEST(Features, LineThroughCornersCrossesTheDiagonalCells)
{
    const auto parts = cells_along_line(squares(3), {{0.0, 0.0}, {3.0, 3.0}});
    EXPECT_EQ(cells_of(parts), (std::vector<int>{0, 4, 8}));
    for (const CellLength & part : parts) EXPECT_NEAR(part.length, std::sqrt(2.0), TOLERANCE);
}

TEST(Features, LineAlongFacesIsInTheCellsOnItsLeft)
{
    const Grid grid = squares(3);
    // up x = 1, the left is x < 1; down it, x > 1
    EXPECT_EQ(cells_of(cells_along_line(grid, {{1.0, 0.0}, {1.0, 3.0}})),
              (std::vector<int>{0, 3, 6}));
    EXPECT_EQ(cells_of(cells_along_line(grid, {{1.0, 3.0}, {1.0, 0.0}})),
              (std::vector<int>{7, 4, 1}));
    // along the boundary, in the only cells there, whichever the direction
    EXPECT_EQ(cells_of(cells_along_line(grid, {{0.0, 0.0}, {3.0, 0.0}})),
              (std::vector<int>{0, 1, 2}));
    EXPECT_EQ(cells_of(cells_along_line(grid, {{3.0, 0.0}, {0.0, 0.0}})),
              (std::vector<int>{2, 1, 0}));
}

TEST(Features, LineAlongFacesIsInBothCellsWhenAsked)
{
    const Grid grid = squares(3);
    // up x = 1, through three points on the first face: each face's two cells,
    // the left first, with the length along it
    const auto parts =
        cells_along_line(grid, {{1.0, 0.0}, {1.0, 0.5}, {1.0, 1.0}, {1.0, 2.0}}, true);
    ASSERT_EQ(cells_of(parts), (std::vector<int>{0, 1, 3, 4}));
    for (const CellLength & part : parts)
    {
        EXPECT_TRUE(part.shared);
        EXPECT_NEAR(part.length, 1.0, TOLERANCE);
    }
    EXPECT_NEAR(parts[2].start, 1.0, TOLERANCE);
    EXPECT_NEAR(parts[3].start, 1.0, TOLERANCE);
    // along the boundary, and through a cell, in one cell, not shared
    const auto edge = cells_along_line(grid, {{0.0, 0.0}, {0.0, 1.0}, {0.5, 1.5}}, true);
    ASSERT_EQ(cells_of(edge), (std::vector<int>{0, 3}));
    EXPECT_FALSE(edge[0].shared);
    EXPECT_FALSE(edge[1].shared);
    // without the option, as before
    for (const CellLength & part : cells_along_line(grid, {{1.0, 0.0}, {1.0, 2.0}}))
        EXPECT_FALSE(part.shared);
    // down the face, the left is cell 1; then off it, through cell 0, a part
    // of its own, not joined to cell 0's shared part
    const auto down = cells_along_line(grid, {{1.0, 1.0}, {1.0, 0.5}, {0.5, 0.25}}, true);
    ASSERT_EQ(cells_of(down), (std::vector<int>{1, 0, 0}));
    EXPECT_TRUE(down[0].shared);
    EXPECT_TRUE(down[1].shared);
    EXPECT_FALSE(down[2].shared);
    EXPECT_NEAR(down[2].length, std::hypot(0.5, 0.25), TOLERANCE);
}

TEST(Features, LineThatLeavesAndReturnsEntersTheCellTwice)
{
    const Grid grid = squares(1);
    const std::vector<Point> line = {{0.5, 0.2}, {2.0, 0.2}, {2.0, 0.8}, {0.5, 0.8}};
    const auto parts = cells_along_line(grid, line);
    ASSERT_EQ(parts.size(), 2u);
    EXPECT_EQ(cells_of(parts), (std::vector<int>{0, 0}));
    EXPECT_NEAR(parts[0].length, 0.5, TOLERANCE);
    EXPECT_NEAR(parts[1].start, 1.5 + 0.6 + 1.0, TOLERANCE);
    EXPECT_NEAR(parts[1].length, 0.5, TOLERANCE);
}

TEST(Features, LineAlongCellsThinnerThanTheOffsetIsInThem)
{
    // 1,000 cells, each 1 wide and 1e-9 tall, and a line along their middle
    Grid grid;
    for (int column = 0; column <= 1000; column++)
    {
        grid.vertices.push_back({static_cast<double>(column), 0.0});
        grid.vertices.push_back({static_cast<double>(column), 1e-9});
    }
    for (int column = 0; column < 1000; column++)
    {
        const int a = 2 * column;
        grid.cells.push_back({a, a + 1, a + 3, a + 2});
        grid.centers.push_back({column + 0.5, 5e-10});
    }
    const auto parts = cells_along_line(grid, {{0.0, 5e-10}, {1000.0, 5e-10}});
    ASSERT_EQ(parts.size(), 1000u);
    double sum = 0.0;
    for (const CellLength & part : parts) sum += part.length;
    EXPECT_NEAR(sum, 1000.0, 1e-6);
}

TEST(Features, LineCrossesTheNotchOfACellThatIsNotConvex)
{
    // an L, clockwise, whose notch is the square from (1, 1) to (2, 2)
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {0.0, 2.0}, {1.0, 2.0}, {1.0, 1.0}, {2.0, 1.0}, {2.0, 0.0}};
    grid.cells = {{0, 1, 2, 3, 4, 5}};
    grid.centers = {{0.5, 0.5}};
    double sum = 0.0;
    for (const CellLength & part : cells_along_line(grid, {{-1.0, 1.5}, {3.0, 1.5}}))
        sum += part.length;
    EXPECT_NEAR(sum, 1.0, TOLERANCE);
    const auto low = cells_along_line(grid, {{-1.0, 0.5}, {3.0, 0.5}});
    ASSERT_EQ(low.size(), 1u);
    EXPECT_NEAR(low[0].length, 2.0, TOLERANCE);
}

TEST(Features, DenselyDigitizedLineHasOnePartPerCell)
{
    // two cells 100 km wide, and a line of 200,001 points 0.7 m apart across
    // both, whose distances along it round by more than a part's tolerance
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {0.0, 1e5}, {1e5, 1e5}, {1e5, 0.0}, {2e5, 1e5}, {2e5, 0.0}};
    grid.cells = {{0, 1, 2, 3}, {3, 2, 4, 5}};
    grid.centers = {{5e4, 5e4}, {1.5e5, 5e4}};
    std::vector<Point> line;
    for (int point = 0; point <= 200000; point++) line.push_back({0.7 + 0.7 * point, 5e4 + 0.1});
    const auto parts = cells_along_line(grid, line);
    EXPECT_EQ(cells_of(parts), (std::vector<int>{0, 1}));
    EXPECT_NEAR(parts[0].length + parts[1].length, 1.4e5, 1e-6);
}

TEST(Features, RiverRunsThroughTheVoronoiCellsOfItsVertices)
{
    const Mesh mesh = square_mesh();
    const Grid grid = voronoi_grid(mesh);
    const auto parts = cells_along_line(grid, RIVER_LINE);
    check_along(grid, RIVER_LINE, parts);
    // the river's vertices are the centers of the cells it crosses
    std::set<int> river_vertices;
    for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
        if (mesh.segment_markers[segment] == RIVER)
            river_vertices.insert(mesh.segments[segment].begin(), mesh.segments[segment].end());
    std::set<int> crossed;
    for (const CellLength & part : parts) crossed.insert(grid.sources[part.cell]);
    EXPECT_EQ(crossed, river_vertices);
    // in order: each part holds its cell's center, which is on the river
    for (const CellLength & part : parts)
    {
        const Point & center = grid.centers[part.cell];
        double nearest = HUGE_VAL, at = 0.0;
        for (double d = part.start; d <= part.start + part.length; d += part.length / 64.0)
        {
            const Point point = along(RIVER_LINE, d);
            const double gap = std::hypot(point.x - center.x, point.y - center.y);
            if (gap < nearest) nearest = gap, at = d;
        }
        EXPECT_LT(nearest, 0.02 * part.length) << "the center of part at " << at;
    }
}

TEST(Features, RiverAlongTriangleEdgesIsInTheCellsOnItsLeft)
{
    const Grid grid = triangle_grid(square_mesh(), TriangleCenter::CENTROID);
    const auto parts = cells_along_line(grid, RIVER_LINE);
    check_along(grid, RIVER_LINE, parts);
    for (const CellLength & part : parts)
    {
        // the cell's center is left of the line where the part is
        const Point a = along(RIVER_LINE, part.start);
        const Point b = along(RIVER_LINE, part.start + part.length);
        const Point & c = grid.centers[part.cell];
        EXPECT_GT((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x), 0.0);
    }
}

TEST(Features, LineAcrossTheGridEndsAtItsEdges)
{
    const Grid grid = voronoi_grid(square_mesh());
    // a line from outside to outside, which crosses 10 of the square
    const std::vector<Point> line = {{-2.0, 4.3}, {12.0, 4.3}};
    const auto parts = cells_along_line(grid, line);
    ASSERT_FALSE(parts.empty());
    EXPECT_NEAR(parts.front().start, 2.0, TOLERANCE);
    double sum = 0.0;
    for (const CellLength & part : parts) sum += part.length;
    EXPECT_NEAR(sum, 10.0, TOLERANCE);
}

TEST(Features, BoundaryCellsShareTheBoundaryLength)
{
    const Mesh mesh = square_mesh();
    for (const bool voronoi : {true, false})
    {
        const Grid grid =
            voronoi ? voronoi_grid(mesh) : triangle_grid(mesh, TriangleCenter::CENTROID);
        const auto cells = cells_on_segments(grid, mesh, BOUNDARY);
        double sum = 0.0;
        std::set<int> seen;
        for (const CellLength & cell : cells)
        {
            EXPECT_TRUE(seen.insert(cell.cell).second) << "cell " << cell.cell << " twice";
            EXPECT_GT(cell.length, 0.0);
            sum += cell.length;
        }
        EXPECT_NEAR(sum, 40.0, TOLERANCE);
        if (!voronoi) continue;
        // a boundary vertex's cell has half of each boundary segment at it
        for (const CellLength & cell : cells)
        {
            const int vertex = grid.sources[cell.cell];
            double half = 0.0;
            for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
            {
                const auto & ends = mesh.segments[segment];
                if (mesh.segment_markers[segment] != BOUNDARY ||
                    (ends[0] != vertex && ends[1] != vertex))
                    continue;
                const Point & p = mesh.vertices[ends[0]];
                const Point & q = mesh.vertices[ends[1]];
                half += 0.5 * std::hypot(q.x - p.x, q.y - p.y);
            }
            EXPECT_NEAR(cell.length, half, TOLERANCE);
        }
    }
}

TEST(Features, MarkedSegmentsAreInTheOrderTheyWereDigitized)
{
    const Mesh mesh = square_mesh();
    const Grid grid = voronoi_grid(mesh);
    // the river's segments give the cells its line does, in order
    EXPECT_EQ(cells_of(cells_on_segments(grid, mesh, RIVER)),
              cells_of(cells_along_line(grid, RIVER_LINE)));
    // the boundary, digitized from (0, 0) toward (10, 0), starts there and
    // goes that way around: each cell's center is farther along it
    const auto cells = cells_on_segments(grid, mesh, BOUNDARY);
    auto along_boundary = [](const Point & p)
    {
        if (p.y == 0.0) return p.x;
        if (p.x == 10.0) return 10.0 + p.y;
        if (p.y == 10.0) return 30.0 - p.x;
        return 40.0 - p.y;
    };
    EXPECT_EQ(grid.centers[cells.front().cell].x, 0.0);
    EXPECT_EQ(grid.centers[cells.front().cell].y, 0.0);
    for (std::size_t i = 1; i < cells.size(); i++)
    {
        EXPECT_GT(along_boundary(grid.centers[cells[i].cell]),
                  along_boundary(grid.centers[cells[i - 1].cell]))
            << "cell " << i;
        EXPECT_GT(cells[i].start, cells[i - 1].start);
    }
}

TEST(Features, PointsAreInTheCellsThatContainThem)
{
    const Grid grid = squares(3);
    // inside, on a face, on a corner of four, on the grid's edge, outside
    const auto cells =
        cells_at_points(grid, {{1.5, 2.5}, {1.0, 0.5}, {2.0, 2.0}, {3.0, 0.5}, {4.0, 1.0}});
    EXPECT_EQ(cells, (std::vector<int>{7, 0, 4, 2, -1}));
    // a mesh vertex is in its own Voronoi cell
    const Mesh mesh = square_mesh();
    const Grid voronoi = voronoi_grid(mesh);
    const auto at_vertices = cells_at_points(voronoi, mesh.vertices);
    for (std::size_t vertex = 0; vertex < mesh.vertices.size(); vertex++)
        EXPECT_EQ(voronoi.sources[at_vertices[vertex]], static_cast<int>(vertex));
}

TEST(Features, FeaturesOutsideTheGridWarn)
{
    const Grid grid = squares(3);
    const Connections connections = connect_cells(grid);
    warnings().clear();
    cells_at_points(grid, {{1.5, 1.5}, {4.0, 1.0}});
    EXPECT_EQ(warnings(), (std::vector<std::string>{"point 1 at (4, 1) is outside the grid"}));
    warnings().clear();
    EXPECT_TRUE(cells_along_line(grid, {{5.0, 5.0}, {6.0, 6.0}}).empty());
    EXPECT_TRUE(barrier_pairs(grid, connections, {{5.0, -1.0}, {5.0, 4.0}}).empty());
    EXPECT_EQ(warnings(),
              (std::vector<std::string>{"the line from (5, 5) meets no cell of the grid",
                                        "the line from (5, -1) meets no cell of the grid"}));
    // a line inside one cell separates no cells, but meets the grid
    warnings().clear();
    EXPECT_TRUE(barrier_pairs(grid, connections, {{0.2, 0.2}, {0.4, 0.4}}).empty());
    cells_along_line(grid, {{-1.0, 0.5}, {4.0, 0.5}});
    // a line of no length inside the grid has no parts, but is in it
    EXPECT_TRUE(cells_along_line(grid, {{0.5, 0.5}, {0.5, 0.5}}).empty());
    EXPECT_TRUE(barrier_pairs(grid, connections, {{0.5, 0.5}, {0.5, 0.5}}).empty());
    EXPECT_TRUE(warnings().empty());
    // with elevations
    const Layers layers = two_layers(squares(2));
    layer_cells_at_points(squares(2), layers, {{0.5, 0.5, 7.0}, {0.5, 0.5, 10.5}});
    EXPECT_EQ(warnings(),
              (std::vector<std::string>{
                  "point 1 at (0.5, 0.5) and elevation 10.5 is outside the grid or the layers"}));
    warnings().clear();
    layer_cells_along_line(squares(2), layers, {{0.5, 0.5, 7.0}, {0.5, 0.5, 7.0}});
    EXPECT_TRUE(warnings().empty());
    // of no length, above the layers
    layer_cells_along_line(squares(2), layers, {{0.5, 0.5, 11.0}, {0.5, 0.5, 11.0}});
    EXPECT_EQ(warnings().size(), 1u);
    warnings().clear();
    EXPECT_TRUE(
        layer_cells_along_line(squares(2), layers, {{0.5, 0.5, 11.0}, {0.5, 0.5, 12.0}}).empty());
    EXPECT_EQ(warnings(), (std::vector<std::string>{
                              "the line from (0.5, 0.5) meets no cell of the grid or the layers"}));
}

TEST(Features, PointsOnAFaceOrCornerAreInTheCellWithTheClosestCenter)
{
    Grid grid = squares(3);
    // cell 1's center nearer its face with cell 0, and cell 8's nearer its
    // corner with cells 4, 5, and 7
    grid.centers[1] = {1.2, 0.5};
    grid.centers[8] = {2.1, 2.1};
    const auto cells = cells_at_points(grid, {{1.0, 0.5}, {2.0, 2.0}, {1.0, 2.0}});
    // the last is on the corner of cells 3, 4, 6, and 7, equally far from all
    EXPECT_EQ(cells, (std::vector<int>{1, 8, 3}));
    // the same in the layers
    const Layers layers =
        layer_grid(grid, 1, std::vector<double>(9, 1.0), std::vector<double>(9, 0.0), {}, 0.0);
    EXPECT_EQ(layer_cells_at_points(grid, layers, {{1.0, 0.5, 0.5}, {2.0, 2.0, 0.5}}),
              (std::vector<int>{1, 8}));
    // a vertical line on the face, such as a well screen
    EXPECT_EQ(cells_of(layer_cells_along_line(grid, layers, {{1.0, 0.5, 0.9}, {1.0, 0.5, 0.1}})),
              (std::vector<int>{1}));
    // a point inside cell 0 stays there, though cell 1's center is closer
    EXPECT_EQ(cells_at_points(grid, {{0.9, 0.5}}), (std::vector<int>{0}));
}

TEST(Features, EquallyCloseCentersAreATieInProjectedCoordinates)
{
    // 7.3-m squares in UTM-like coordinates, with centers computed there,
    // whose distances from a shared corner differ in round-off
    const double x0 = 512345.678, y0 = 4500000.456;
    Grid grid = squares(3);
    for (Point & vertex : grid.vertices) vertex = {vertex.x * 7.3 + x0, vertex.y * 7.3 + y0};
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
    {
        Point center{0.0, 0.0};
        for (const int corner : grid.cells[cell])
        {
            center.x += grid.vertices[corner].x / 4.0;
            center.y += grid.vertices[corner].y / 4.0;
        }
        grid.centers[cell] = center;
    }
    // cell 0's center 1e-9 m farther, well within the round-off of these
    // coordinates, so only the tie keeps the corner in it
    grid.centers[0].x -= 1e-9;
    // the corner of cells 0, 1, 3, and 4
    EXPECT_EQ(cells_at_points(grid, {grid.vertices[5]}), (std::vector<int>{0}));
}

// A mesh of segments alone, with marker 1, for the chaining.
Mesh segments_mesh(const std::vector<Point> & vertices,
                   const std::vector<std::array<int, 2>> & segments)
{
    Mesh mesh;
    mesh.vertices = vertices;
    mesh.segments = segments;
    mesh.segment_markers.assign(segments.size(), 1);
    return mesh;
}

TEST(Features, SegmentsAlongFacesAreInBothCellsWhenAsked)
{
    const Grid grid = squares(3);
    // along the boundary at y = 0 from x = 3, then up x = 1 for two cells
    const Mesh mesh = segments_mesh({{3.0, 0.0}, {1.0, 0.0}, {1.0, 2.0}}, {{1, 2}, {0, 1}});
    const auto cells = cells_on_segments(grid, mesh, 1, true);
    std::vector<std::pair<int, bool>> found;
    for (const CellLength & part : cells) found.push_back({part.cell, part.shared});
    // cell 1 once for its shared length on x = 1 and once on the boundary
    EXPECT_EQ(found, (std::vector<std::pair<int, bool>>{
                         {2, false}, {1, false}, {0, true}, {1, true}, {3, true}, {4, true}}));
    EXPECT_EQ(cells_of(cells_on_segments(grid, mesh, 1)).size(), 4u);
}

TEST(Features, LineDigitizedTowardAnEarlierFeatureKeepsItsDirection)
{
    // a line digitized from (3.5, 3.5) to (0, 0), a corner numbered first, as
    // a river may end where it meets the boundary
    const Grid grid = squares(4);
    const Mesh mesh =
        segments_mesh({{0.0, 0.0}, {3.5, 3.5}, {2.5, 2.5}, {1.5, 1.5}}, {{1, 2}, {2, 3}, {3, 0}});
    EXPECT_EQ(cells_of(cells_on_segments(grid, mesh, 1)),
              cells_of(cells_along_line(grid, {{3.5, 3.5}, {0.0, 0.0}})));
}

TEST(Features, ALineMostlyOfTriangleAddedVerticesKeepsItsDirection)
{
    // with no spacing, nearly every vertex of the river is one Triangle
    // added, numbered as it inserted them
    const std::vector<Point> river = {
        {100.1, 50.3}, {433.7, 287.9}, {611.3, 255.1}, {905.9, 571.7}};
    Geometry geometry;
    geometry.polygons.push_back(
        {{{0.0, 0.0}, {1000.3, 3.1}, {1010.7, 611.9}, {-7.3, 600.1}}, 0.0, 1});
    geometry.lines.push_back({river, 0.0, 5});
    MeshOptions options;
    options.maximum_area = 300.0;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    const Mesh mesh = generate_mesh(geometry, options);
    // the polygon's four sides and the river's three
    EXPECT_EQ(mesh.given_segments.size(), 7u);
    const Grid grid = triangle_grid(mesh, TriangleCenter::CENTROID);
    const auto cells = cells_on_segments(grid, mesh, 5);
    ASSERT_FALSE(cells.empty());
    // the first cell is at the river's first point, not its last
    const Point & first = grid.centers[cells.front().cell];
    EXPECT_LT(std::hypot(first.x - river.front().x, first.y - river.front().y), 50.0);
    EXPECT_EQ(cells.front().start, 0.0);
}

TEST(Features, ALineBetweenAnEarlierFeaturesVerticesKeepsItsDirection)
{
    // rivers from corner to corner of a square, whose ends are the square's
    // vertices, at several sizes of triangle
    const std::vector<std::vector<Point>> rivers = {{{100.0, 100.0}, {0.0, 0.0}},
                                                    {{100.0, 100.0}, {50.0, 60.0}, {0.0, 0.0}},
                                                    {{0.0, 0.0}, {50.0, 60.0}, {100.0, 100.0}}};
    for (const auto & river : rivers)
        for (const double area : {5.0, 50.0})
        {
            Geometry geometry;
            geometry.polygons.push_back(
                {{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 0.0, 1});
            geometry.lines.push_back({river, 0.0, 5});
            MeshOptions options;
            options.maximum_area = area;
            options.minimum_angle = 28.0;
            const Mesh mesh = generate_mesh(geometry, options);
            const Grid grid = triangle_grid(mesh, TriangleCenter::CENTROID);
            const auto cells = cells_on_segments(grid, mesh, 5);
            ASSERT_FALSE(cells.empty());
            const Point & first = grid.centers[cells.front().cell];
            const Point & last = grid.centers[cells.back().cell];
            const auto from_start = [&](const Point & p)
            { return std::hypot(p.x - river.front().x, p.y - river.front().y); };
            EXPECT_LT(from_start(first), from_start(last))
                << "river from " << river.front().x << " at area " << area;
        }
}

TEST(Features, LinesSplitWhereTheyCrossKeepTheirDirection)
{
    // two lines that cross where neither has a point, so Triangle adds a
    // vertex there and each chain from it has one given end
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 0.0, 1});
    geometry.lines.push_back({{{10.0, 10.0}, {90.0, 90.0}}, 0.0, 5});
    geometry.lines.push_back({{{10.0, 90.0}, {90.0, 10.0}}, 0.0, 5});
    MeshOptions options;
    options.maximum_area = 3.0;
    options.minimum_angle = 28.0;
    const Mesh mesh = generate_mesh(geometry, options);
    const Grid grid = triangle_grid(mesh, TriangleCenter::CENTROID);
    const auto cells = cells_on_segments(grid, mesh, 5);
    // within each chain, cells next to each other on one line move as it
    // was digitized, x increasing
    int steps = 0;
    for (std::size_t k = 1; k < cells.size(); k++)
    {
        const Point & a = grid.centers[cells[k - 1].cell];
        const Point & b = grid.centers[cells[k].cell];
        const bool same_line =
            std::abs((a.y - a.x) - (b.y - b.x)) < 5.0 || std::abs((a.y + a.x) - (b.y + b.x)) < 5.0;
        if (!same_line || std::hypot(b.x - a.x, b.y - a.y) > 5.0) continue;
        EXPECT_GT(b.x, a.x) << "cell " << k;
        steps++;
    }
    EXPECT_GT(steps, 50);
}

TEST(Features, APieceBetweenTwoCrossingsKeepsItsDirection)
{
    // a line crossed by two others, so its middle piece has only vertices
    // Triangle added; in each order the lines are given, the piece runs as
    // it was digitized, x increasing
    const std::vector<std::vector<Point>> lines = {
        {{10.0, 50.0}, {90.0, 50.0}}, {{30.0, 10.0}, {30.0, 90.0}}, {{60.0, 90.0}, {60.0, 10.0}}};
    std::vector<int> order = {0, 1, 2};
    do
    {
        Geometry geometry;
        geometry.polygons.push_back(
            {{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 0.0, 1});
        for (const int line : order) geometry.lines.push_back({lines[line], 0.0, 5});
        MeshOptions options;
        options.maximum_area = 40.0;
        options.minimum_angle = 28.0;
        const Mesh mesh = generate_mesh(geometry, options);
        const Grid grid = triangle_grid(mesh, TriangleCenter::CENTROID);
        const auto cells = cells_on_segments(grid, mesh, 5);
        for (std::size_t k = 1; k < cells.size(); k++)
        {
            const Point & a = grid.centers[cells[k - 1].cell];
            const Point & b = grid.centers[cells[k].cell];
            // consecutive cells of the middle piece
            if (a.x > 32.0 && a.x < 58.0 && b.x > 32.0 && b.x < 58.0 &&
                std::abs(a.y - 50.0) < 5.0 && std::abs(b.y - 50.0) < 5.0)
            {
                EXPECT_GT(b.x, a.x) << "order " << order[0] << order[1] << order[2];
            }
        }
    } while (std::next_permutation(order.begin(), order.end()));
}

TEST(Features, ABoundaryLoopRunsAsItWasDigitized)
{
    // a square boundary digitized counterclockwise, so its cells run that way
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 0.0, 7});
    MeshOptions options;
    options.maximum_area = 40.0;
    options.minimum_angle = 28.0;
    const Mesh mesh = generate_mesh(geometry, options);
    const Grid grid = triangle_grid(mesh, TriangleCenter::CENTROID);
    const auto cells = cells_on_segments(grid, mesh, 7);
    ASSERT_GT(cells.size(), 8u);
    // the turn from each cell to the next, about the square's center, is
    // counterclockwise for most of them
    int counterclockwise = 0;
    for (std::size_t k = 1; k < cells.size(); k++)
    {
        const Point & a = grid.centers[cells[k - 1].cell];
        const Point & b = grid.centers[cells[k].cell];
        counterclockwise += (a.x - 50.0) * (b.y - 50.0) - (a.y - 50.0) * (b.x - 50.0) > 0.0;
    }
    EXPECT_GT(counterclockwise, static_cast<int>(cells.size()) * 9 / 10);
}

TEST(Features, MarkedSegmentsJoinIntoChains)
{
    const Grid grid = squares(4);
    // two lines, given second first, across rows 0 and 2, in the order of
    // their lowest vertices
    const Mesh lines =
        segments_mesh({{0.5, 0.5}, {2.5, 0.5}, {0.5, 2.5}, {2.5, 2.5}}, {{2, 3}, {0, 1}});
    EXPECT_EQ(cells_of(cells_on_segments(grid, lines, 1)), (std::vector<int>{0, 1, 2, 8, 9, 10}));
    // three arms from a branch at (1.5, 1.5), each from the branch, and a
    // repeated segment counted once
    const Mesh branch = segments_mesh({{1.5, 1.5}, {0.5, 1.5}, {3.5, 1.5}, {1.5, 3.5}},
                                      {{0, 1}, {0, 2}, {3, 0}, {1, 0}});
    const auto cells = cells_on_segments(grid, branch, 1);
    EXPECT_EQ(cells_of(cells), (std::vector<int>{5, 4, 6, 7, 9, 13}));
    double sum = 0.0;
    for (const CellLength & cell : cells) sum += cell.length;
    EXPECT_NEAR(sum, 5.0, TOLERANCE);
}

TEST(Features, ErrorsGiveTheReason)
{
    const Mesh mesh = square_mesh();
    const Grid grid = voronoi_grid(mesh);
    auto reason = [](const auto & call)
    {
        try
        {
            call();
        }
        catch (const Error & error)
        {
            return std::string(error.what());
        }
        return std::string();
    };
    EXPECT_EQ(reason([&] { cells_along_line(grid, {{1.0, 1.0}}); }),
              "the line has 1 points, but it needs at least 2");
    EXPECT_EQ(reason([&] { cells_along_line(grid, {{1.0, 1.0}, {NAN, 2.0}}); }),
              "point 1 of the line is not finite");
    EXPECT_EQ(reason([&] { cells_on_segments(grid, mesh, 9); }),
              "no segment of the mesh has marker 9");
    EXPECT_EQ(reason([&] { cells_at_points(grid, {{1.0, NAN}}); }), "point 0 is not finite");
    Grid flat = squares(1);
    flat.vertices = {{0.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}, {3.0, 0.0}};
    EXPECT_EQ(reason([&] { cells_along_line(flat, {{0.0, 0.0}, {1.0, 0.0}}); }),
              "cell 0 has no area");
}

TEST(Features, PointsWithElevationsAreInTheLayerThatHoldsThem)
{
    const Grid grid = squares(2);
    const Layers layers = two_layers(grid);
    // in each layer, on a bottom (the layer above), on the top and the last
    // bottom, above and below the layers, and outside the grid
    const std::vector<Point3> points = {{0.5, 0.5, 7.0},  {1.5, 1.5, 2.0}, {1.5, 0.5, 5.0},
                                        {0.5, 1.5, 10.0}, {0.5, 1.5, 0.0}, {0.5, 0.5, 10.5},
                                        {0.5, 0.5, -0.5}, {3.0, 0.5, 7.0}};
    EXPECT_EQ(layer_cells_at_points(grid, layers, points),
              (std::vector<int>{0, 4 + 3, 1, 2, 4 + 2, -1, -1, -1}));
}

TEST(Features, VerticalLineIsSplitAtTheBottoms)
{
    const Grid grid = squares(2);
    const Layers layers = two_layers(grid);
    // a well from above the top, through both layers, to below the bottom
    const auto parts = layer_cells_along_line(grid, layers, {{1.5, 1.5, 12.0}, {1.5, 1.5, -1.0}});
    ASSERT_EQ(cells_of(parts), (std::vector<int>{3, 4 + 3}));
    EXPECT_NEAR(parts[0].start, 2.0, TOLERANCE);
    EXPECT_NEAR(parts[0].length, 5.0, TOLERANCE);
    EXPECT_NEAR(parts[1].start, 7.0, TOLERANCE);
    EXPECT_NEAR(parts[1].length, 5.0, TOLERANCE);
}

TEST(Features, SlopingLineCrossesCellsAndLayers)
{
    const Grid grid = squares(2);
    const Layers layers = two_layers(grid);
    // into the next cell at x = 1, z = 6, and into the lower layer at z = 5
    const std::vector<Point3> line = {{0.5, 0.5, 8.0}, {1.5, 0.5, 4.0}};
    const auto parts = layer_cells_along_line(grid, layers, line);
    const double length = std::hypot(1.0, 4.0);
    ASSERT_EQ(cells_of(parts), (std::vector<int>{0, 1, 4 + 1}));
    EXPECT_NEAR(parts[0].start, 0.0, TOLERANCE);
    EXPECT_NEAR(parts[0].length, 0.5 * length, TOLERANCE);
    EXPECT_NEAR(parts[1].start, 0.5 * length, TOLERANCE);
    EXPECT_NEAR(parts[1].length, 0.25 * length, TOLERANCE);
    EXPECT_NEAR(parts[2].start, 0.75 * length, TOLERANCE);
    EXPECT_NEAR(parts[2].length, 0.25 * length, TOLERANCE);
}

TEST(Features, LineWithElevationsJoinsPartsInOneCell)
{
    const Grid grid = squares(2);
    const Layers layers = two_layers(grid);
    // a bend in the same cell and layer, then a vertical part to below the
    // bottom, then back up into the layers
    const std::vector<Point3> line = {
        {0.2, 0.5, 9.0}, {0.5, 0.5, 8.0}, {0.5, 0.5, -1.0}, {0.5, 0.6, 1.0}};
    const auto parts = layer_cells_along_line(grid, layers, line);
    ASSERT_EQ(cells_of(parts), (std::vector<int>{0, 4, 4}));
    EXPECT_NEAR(parts[0].length, std::hypot(0.3, 1.0) + 3.0, TOLERANCE);
    EXPECT_NEAR(parts[1].length, 5.0, TOLERANCE);
    const double back = std::hypot(0.1, 2.0);
    EXPECT_NEAR(parts[2].start, std::hypot(0.3, 1.0) + 9.0 + 0.5 * back, TOLERANCE);
    EXPECT_NEAR(parts[2].length, 0.5 * back, TOLERANCE);
}

TEST(Features, LayerWithThicknessIsPreferredToOneWithout)
{
    const Grid grid = squares(2);
    // a first layer of no thickness, passed through, at the land surface
    const Layers layers =
        layer_grid(grid, 2, std::vector<double>(4, 10.0),
                   {10.0, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0, 0.0}, {-1, -1, -1, -1, 1, 1, 1, 1}, 0.0);
    EXPECT_EQ(layer_cells_at_points(grid, layers, {{0.5, 0.5, 10.0}}), (std::vector<int>{4}));
    // a line along the land surface is in the layer below it
    const auto parts = layer_cells_along_line(grid, layers, {{0.2, 0.5, 10.0}, {0.8, 0.5, 10.0}});
    ASSERT_EQ(cells_of(parts), (std::vector<int>{4}));
    EXPECT_NEAR(parts[0].length, 0.6, TOLERANCE);
    // where every layer has no thickness, the first holds it
    const Layers none = layer_grid(grid, 2, std::vector<double>(4, 10.0),
                                   std::vector<double>(8, 10.0), std::vector<int>(8, -1), 0.0);
    EXPECT_EQ(layer_cells_at_points(grid, none, {{0.5, 0.5, 10.0}}), (std::vector<int>{0}));
}

TEST(Features, VerticalLineOnAFaceBetweenEqualCellsIsInTheLowestNumbered)
{
    const Grid grid = squares(2);
    const Layers layers = two_layers(grid);
    // on the face between cells 0 and 1
    const auto parts = layer_cells_along_line(grid, layers, {{1.0, 0.5, 8.0}, {1.0, 0.5, 2.0}});
    EXPECT_EQ(cells_of(parts), (std::vector<int>{0, 4}));
}

TEST(Features, LineWithElevationsLeavesAndReturnsToTheGrid)
{
    const Grid grid = squares(2);
    const Layers layers = two_layers(grid);
    // east out of the grid, north, and back west into it
    const auto parts = layer_cells_along_line(
        grid, layers, {{0.5, 0.5, 7.0}, {3.0, 0.5, 7.0}, {3.0, 1.5, 7.0}, {0.5, 1.5, 7.0}});
    ASSERT_EQ(cells_of(parts), (std::vector<int>{0, 1, 3, 2}));
    EXPECT_NEAR(parts[2].start, 4.5, TOLERANCE);
    EXPECT_NEAR(parts[3].start, 5.5, TOLERANCE);
    EXPECT_NEAR(parts[3].length, 0.5, TOLERANCE);
}

TEST(Features, ErrorsWithElevationsGiveTheReason)
{
    const Grid grid = squares(2);
    const Layers layers = two_layers(grid);
    const Grid other = squares(3);
    auto reason = [](const auto & call)
    {
        try
        {
            call();
        }
        catch (const Error & error)
        {
            return std::string(error.what());
        }
        return std::string();
    };
    EXPECT_EQ(reason([&] { layer_cells_at_points(other, layers, {}); }),
              "the layers have 4 cells, but the grid has 9");
    EXPECT_EQ(reason([&] { layer_cells_at_points(grid, layers, {{0.5, 0.5, NAN}}); }),
              "point 0 is not finite");
    EXPECT_EQ(reason([&] { layer_cells_along_line(grid, layers, {{0.5, 0.5, 1.0}}); }),
              "the line has 1 points, but it needs at least 2");
    EXPECT_EQ(
        reason([&] { layer_cells_along_line(grid, layers, {{0.5, 0.5, 1.0}, {1.0, 1.0, NAN}}); }),
        "point 1 of the line is not finite");
}

TEST(Features, BarrierBetweenColumnsSeparatesEachRow)
{
    const Grid grid = squares(3);
    const auto pairs = barrier_pairs(grid, connect_cells(grid), {{1.0, -1.0}, {1.0, 4.0}});
    ASSERT_EQ(pairs.size(), 3u);
    for (int row = 0; row < 3; row++)
    {
        // going up, the first column is on the left
        EXPECT_EQ(pairs[row].left, 3 * row);
        EXPECT_EQ(pairs[row].right, 3 * row + 1);
        EXPECT_NEAR(pairs[row].start, row + 1.5, TOLERANCE);
    }
}

TEST(Features, BarrierAcrossTrianglesIsAContinuousWall)
{
    const Grid grid = triangle_grid(square_mesh(), TriangleCenter::CENTROID);
    const std::vector<Point> line{{0.3, 0.2}, {6.1, 4.3}, {9.6, 9.7}};
    const auto pairs = barrier_pairs(grid, connect_cells(grid), line);
    ASSERT_FALSE(pairs.empty());
    // each pair's centers are on either side, and the faces they share meet
    // end to end in one chain from near one end of the line to the other
    std::map<int, int> degree;
    double start = 0.0;
    for (const CellPair & pair : pairs)
    {
        EXPECT_GE(pair.start, start);
        start = pair.start;
        const Point a = along(line, pair.start);
        const Point b = along(line, pair.start + 1e-3);
        const Point & left = grid.centers[pair.left];
        const Point & right = grid.centers[pair.right];
        EXPECT_GT((b.x - a.x) * (left.y - a.y) - (b.y - a.y) * (left.x - a.x), 0.0);
        EXPECT_LT((b.x - a.x) * (right.y - a.y) - (b.y - a.y) * (right.x - a.x), 0.0);
        int shared = 0;
        for (int corner : grid.cells[pair.left])
            for (int other : grid.cells[pair.right])
                if (corner == other) degree[corner]++, shared++;
        EXPECT_EQ(shared, 2);
    }
    std::vector<int> ends;
    for (const auto & [corner, count] : degree)
        if (count % 2 == 1) ends.push_back(corner);
    ASSERT_EQ(ends.size(), 2u);
    EXPECT_EQ(static_cast<int>(pairs.size()), static_cast<int>(degree.size()) - 1);
    for (const Point & end : {line.front(), line.back()})
    {
        double nearest = HUGE_VAL;
        for (int corner : ends)
            nearest = std::min(nearest, std::hypot(grid.vertices[corner].x - end.x,
                                                   grid.vertices[corner].y - end.y));
        EXPECT_LT(nearest, 2.0);
    }
}

TEST(Features, ClosedBarrierHasItsInsideOnTheLeft)
{
    // a counterclockwise square around the middle four of 4 by 4 cells
    const Grid grid = squares(4);
    const auto pairs = barrier_pairs(grid, connect_cells(grid),
                                     {{1.0, 1.0}, {3.0, 1.0}, {3.0, 3.0}, {1.0, 3.0}, {1.0, 1.0}});
    ASSERT_EQ(pairs.size(), 8u);
    const std::set<int> inside{5, 6, 9, 10};
    for (const CellPair & pair : pairs)
    {
        EXPECT_TRUE(inside.count(pair.left)) << pair.left;
        EXPECT_FALSE(inside.count(pair.right)) << pair.right;
    }
}

TEST(Features, ConcaveBarrierHasItsInsideOnTheLeft)
{
    // a counterclockwise polygon with a reentrant corner, where a connection
    // crosses the shore three times, first along it away from its inside
    // cell
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}}, 0.0, 1});
    MeshOptions options;
    options.maximum_area = 0.5;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    const Grid grid = triangle_grid(generate_mesh(geometry, options), TriangleCenter::CENTROID);
    std::vector<Point> shore{{6.6943, 6.7540}, {6.0843, 6.4444}, {3.9865, 7.9819}, {2.4905, 6.0531},
                             {4.3811, 4.0746}, {5.1447, 3.7841}, {6.1942, 3.8930}};
    shore.push_back(shore.front());
    auto inside = [&](const Point & point)
    {
        bool in = false;
        for (std::size_t i = 0, j = shore.size() - 2; i + 1 < shore.size(); j = i++)
            if ((shore[i].y > point.y) != (shore[j].y > point.y) &&
                point.x < shore[i].x + (point.y - shore[i].y) * (shore[j].x - shore[i].x) /
                                           (shore[j].y - shore[i].y))
                in = !in;
        return in;
    };
    const auto pairs = barrier_pairs(grid, connect_cells(grid), shore);
    ASSERT_FALSE(pairs.empty());
    for (const CellPair & pair : pairs)
    {
        EXPECT_TRUE(inside(grid.centers[pair.left])) << pair.left;
        EXPECT_FALSE(inside(grid.centers[pair.right])) << pair.right;
    }
}

TEST(Features, BarrierThroughAConnectionAtAVertexSeparatesWhereItTurns)
{
    const Grid grid = squares(2);
    const Connections connections = connect_cells(grid);
    // a vertex at the middle of the connection of cells 0 and 1: a line that
    // folds back there separates them, cell 0 inside the turn on its left,
    // then cells 0 and 2 on the way back
    const auto folded = barrier_pairs(grid, connections, {{0.2, 0.0}, {1.0, 0.5}, {0.2, 1.0}});
    ASSERT_EQ(folded.size(), 2u);
    EXPECT_EQ(folded[0].left, 0);
    EXPECT_EQ(folded[0].right, 1);
    EXPECT_NEAR(folded[0].start, std::hypot(0.8, 0.5), TOLERANCE);
    EXPECT_EQ(folded[1].left, 0);
    EXPECT_EQ(folded[1].right, 2);
    // one that goes on through separates them once, then cells 3 and 1
    const auto through = barrier_pairs(grid, connections, {{0.2, 0.0}, {1.0, 0.5}, {1.8, 1.0}});
    ASSERT_EQ(through.size(), 2u);
    EXPECT_EQ(through[0].left, 0);
    EXPECT_EQ(through[0].right, 1);
    EXPECT_EQ(through[1].left, 3);
    EXPECT_EQ(through[1].right, 1);
    // an open line's end there separates nothing; its faces above it do
    const auto ending = barrier_pairs(grid, connections, {{1.0, 0.5}, {1.0, 2.0}});
    ASSERT_EQ(ending.size(), 1u);
    EXPECT_EQ(ending[0].left, 2);
    EXPECT_EQ(ending[0].right, 3);
}

TEST(Features, FaceLineEndsOnTheBoundaryWithAPairThere)
{
    // a face line square to the bottom edge, and one at a slant to it, which
    // turns square in its last piece
    for (const auto & line : {std::vector<Point>{{50.0, 0.0}, {50.0, 60.0}},
                              std::vector<Point>{{40.0, 0.0}, {60.0, 60.0}}})
    {
        Geometry geometry;
        geometry.polygons.push_back(
            {{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 10.0});
        geometry.face_lines.push_back({line, 5.0});
        warnings().clear();
        const Mesh mesh = generate_mesh(geometry, {20.0, 0.0, 0.0, true});
        const bool slanted = line[0].x != line[1].x;
        ASSERT_EQ(warnings().size(), slanted ? 1u : 0u);
        if (slanted)
        {
            EXPECT_EQ(warnings()[0].rfind("face line 0 turns to meet the boundary", 0), 0u);
        }
        const Grid grid = voronoi_grid(mesh);
        const auto pairs = barrier_pairs(grid, connect_cells(grid), line);
        // the cells either side of the end, both centered on the bottom edge
        const auto at_end = std::count_if(pairs.begin(), pairs.end(),
                                          [&](const CellPair & pair)
                                          {
                                              const Point & left = grid.centers[pair.left];
                                              const Point & right = grid.centers[pair.right];
                                              return left.y == 0.0 && right.y == 0.0 &&
                                                     std::abs(left.x - line[0].x) < 5.0 &&
                                                     std::abs(right.x - line[0].x) < 5.0;
                                          });
        EXPECT_EQ(at_end, 1);
    }
}

TEST(Features, FaceLineAcrossTheDomainHasAPairAtEachEnd)
{
    // both ends on the boundary, and a small area, at which Triangle splits
    // the edge between an end's boundary vertices
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {400.0, 0.0}, {400.0, 400.0}, {0.0, 400.0}}, 25.0});
    const std::vector<Point> line{{200.3, 0.0}, {200.3, 400.0}};
    geometry.face_lines.push_back({line, 7.5});
    const Grid grid = voronoi_grid(generate_mesh(geometry, {5.0, 0.0, 0.0, true}));
    const auto pairs = barrier_pairs(grid, connect_cells(grid), line);
    const auto on_edge = [&](const CellPair & pair, double y)
    { return grid.centers[pair.left].y == y && grid.centers[pair.right].y == y; };
    EXPECT_TRUE(on_edge(pairs.front(), 0.0));
    EXPECT_TRUE(on_edge(pairs.back(), 400.0));
}

TEST(Features, FaceLineEndsBesideAStraightBoundaryPointAndOnBothSlantedEnds)
{
    // a point where the bottom edge goes on straight is not a corner
    Geometry geometry;
    geometry.polygons.push_back(
        {{{0.0, 0.0}, {50.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 10.0});
    geometry.face_lines.push_back({{{52.0, 0.0}, {52.0, 60.0}}, 5.0});
    EXPECT_NO_THROW(generate_mesh(geometry, {20.0, 0.0, 0.0, true}));
    // a two-point line slanted to both edges of a strip turns at each end
    geometry.polygons = {{{{0.0, 0.0}, {200.0, 0.0}, {200.0, 30.0}, {0.0, 30.0}}, 20.0}};
    geometry.face_lines = {{{{100.0, 0.0}, {106.0, 30.0}}, 5.0}};
    warnings().clear();
    EXPECT_NO_THROW(generate_mesh(geometry, {10.0, 0.0, 0.0, true}));
    EXPECT_EQ(warnings().size(), 2u);
    // a second polygon sharing the bottom edge, in either order
    for (const bool inner_first : {false, true})
    {
        const Chain outer{{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 10.0};
        const Chain inner{{{40.0, 0.0}, {70.0, 0.0}, {70.0, 30.0}, {40.0, 30.0}}, 3.0};
        geometry.polygons =
            inner_first ? std::vector<Chain>{inner, outer} : std::vector<Chain>{outer, inner};
        geometry.face_lines = {{{{55.0, 0.0}, {55.0, 22.0}}, 5.0}};
        EXPECT_NO_THROW(generate_mesh(geometry, {20.0, 0.0, 0.0, true})) << inner_first;
    }
    // a long last segment whose next point is under a spacing from the edge
    geometry.polygons = {{{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}, 10.0}};
    geometry.face_lines = {{{{30.0, 0.0}, {42.3, 2.17}, {70.0, 60.0}}, 5.0}};
    try
    {
        generate_mesh(geometry, {20.0, 0.0, 0.0, true});
        FAIL() << "no error";
    }
    catch (const Error & error)
    {
        EXPECT_NE(std::string(error.what()).find("one spacing from it"), std::string::npos)
            << error.what();
    }
}

TEST(Features, FaceLineEndingNearABoundaryCornerIsAnError)
{
    Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {100.0, 0.0}, {100.0, 100.0}, {0.0, 100.0}}});
    geometry.face_lines.push_back({{{3.0, 0.0}, {3.0, 60.0}}, 5.0});
    try
    {
        generate_mesh(geometry, {20.0, 0.0, 0.0, true});
        FAIL() << "no error";
    }
    catch (const Error & error)
    {
        EXPECT_EQ(std::string(error.what()).rfind("face line 0 ends on polygon 0 within", 0), 0u)
            << error.what();
    }
    // a slanted end shorter than the turn square to the boundary needs
    geometry.face_lines = {{{{40.0, 0.0}, {45.0, 5.0}}, 5.0}};
    try
    {
        generate_mesh(geometry, {20.0, 0.0, 0.0, true});
        FAIL() << "no error";
    }
    catch (const Error & error)
    {
        EXPECT_NE(std::string(error.what()).find("needs two spacings"), std::string::npos)
            << error.what();
    }
    // an end on an inner polygon's edge is not on the boundary, and is too
    // near its segments
    geometry.face_lines = {{{{50.0, 30.0}, {50.0, 10.0}}, 5.0}};
    geometry.polygons.push_back({{{30.0, 30.0}, {70.0, 30.0}, {70.0, 70.0}, {30.0, 70.0}}, 10.0});
    try
    {
        generate_mesh(geometry, {20.0, 0.0, 0.0, true});
        FAIL() << "no error";
    }
    catch (const Error & error)
    {
        EXPECT_NE(std::string(error.what()).find("leaves the cell faces"), std::string::npos)
            << error.what();
    }
}

TEST(Features, BarrierPairsInLayersAreActiveCells)
{
    const Grid grid = squares(2);
    std::vector<int> idomain(8, 1);
    // the second layer's third cell is not in the model
    idomain[6] = 0;
    const Layers layers = layer_grid(grid, 2, std::vector<double>(4, 10.0),
                                     {5.0, 5.0, 5.0, 5.0, 0.0, 0.0, 0.0, 0.0}, idomain, 0.0);
    const auto pairs =
        layer_barrier_pairs(grid, connect_cells(grid), layers, {{1.0, 0.0}, {1.0, 2.0}});
    std::vector<std::array<int, 2>> found;
    for (const CellPair & pair : pairs) found.push_back({pair.left, pair.right});
    EXPECT_EQ(found, (std::vector<std::array<int, 2>>{{0, 1}, {2, 3}, {4, 5}}));
}

TEST(Features, BarrierErrorsGiveTheReason)
{
    const Mesh mesh = square_mesh();
    const Grid voronoi = voronoi_grid(mesh);
    const Grid grid = squares(2);
    auto reason = [](const auto & call)
    {
        try
        {
            call();
        }
        catch (const Error & error)
        {
            return std::string(error.what());
        }
        return std::string();
    };
    EXPECT_EQ(reason([&] { barrier_pairs(grid, connect_cells(grid), {{1.0, 1.0}}); }),
              "the line has 1 points, but it needs at least 2");
    EXPECT_EQ(reason([&] { barrier_pairs(grid, connect_cells(squares(3)), {{1, 0}, {1, 2}}); }),
              "the connections have 9 cells, but the grid has 4");
    EXPECT_EQ(reason([&] { barrier_pairs(grid, connect_cells(grid), {{0.6, 0.5}, {1.4, 0.5}}); }),
              "the line runs along the connection of cells 0 and 1 near (0.6, 0.5), so it does "
              "not separate them");
    // the river's vertices are the Voronoi cells' centers
    EXPECT_EQ(reason([&] { barrier_pairs(voronoi, connect_cells(voronoi), RIVER_LINE); })
                  .rfind("the line runs along the connection of cells ", 0),
              0u);
}

TEST(Features, PointsOnFacesAtProjectedCoordinatesAreInTheGrid)
{
    // points on every face of a triangle grid at UTM coordinates
    std::vector<Point> river;
    const Grid grid = triangle_grid(projected_mesh(river), TriangleCenter::CENTROID);
    std::vector<Point> points;
    for (const auto & corners : grid.cells)
        for (std::size_t i = 0; i < corners.size(); i++)
        {
            const Point & a = grid.vertices[corners[i]];
            const Point & b = grid.vertices[corners[(i + 1) % corners.size()]];
            points.push_back({a.x + 0.37 * (b.x - a.x), a.y + 0.37 * (b.y - a.y)});
        }
    const std::vector<int> cells = cells_at_points(grid, points);
    EXPECT_EQ(std::count(cells.begin(), cells.end(), -1), 0);
}

TEST(Features, LineAlongEdgesAtProjectedCoordinatesHasNoTinyParts)
{
    // the river's edges at UTM coordinates border only the cells on them
    std::vector<Point> river;
    const Mesh mesh = projected_mesh(river);
    const Grid grid = triangle_grid(mesh, TriangleCenter::CENTROID);
    EXPECT_EQ(cells_along_line(grid, river).size(), cells_on_segments(grid, mesh, RIVER).size());
}

TEST(Features, LineShorterThanTheRoundOffHasOnePart)
{
    // two points 1e-9 m apart at UTM coordinates
    std::vector<Point> river;
    const Grid grid = triangle_grid(projected_mesh(river), TriangleCenter::CENTROID);
    const Point & p = grid.centers[0];
    const auto parts = cells_along_line(grid, {p, {p.x + 1e-9, p.y}});
    ASSERT_EQ(parts.size(), 1U);
    EXPECT_EQ(parts[0].cell, 0);
}

TEST(Features, SegmentsWithoutMarkersHaveMarkerZero)
{
    const Grid grid = squares(3);
    Mesh mesh = segments_mesh({{0.5, 2.5}, {2.5, 2.5}, {2.5, 0.5}}, {{0, 1}, {1, 2}});
    mesh.segment_markers.clear();
    EXPECT_EQ(cells_of(cells_on_segments(grid, mesh, 0)), (std::vector<int>{6, 7, 8, 5, 2}));
}
