// Tests writing grids for a GIS and for viewing in 3D: a GeoJSON polygon is
// closed and counterclockwise with its cell's properties and values, a VTK
// polyhedron has its two caps and a side for each edge, and values of the
// wrong size, and values or vertices that are not finite in VTK, DISV, or
// DISU files, are errors; an exchange file has a row for each connection, and
// a DIS file writes each row of an array from a new line.

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "error.hpp"
#include "export_files.hpp"
#include "modflow_files.hpp"

using namespace triangle_utils;

namespace
{

// A unit square cell, clockwise, with one attribute.
Grid square()
{
    Grid grid;
    grid.vertices = {{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0}};
    grid.cells = {{0, 1, 2, 3}};
    grid.centers = {{0.5, 0.5}};
    grid.sources = {-1};
    grid.attribute_count = 1;
    grid.attributes = {7.0};
    return grid;
}

std::size_t count(const std::string & text, const std::string & part)
{
    std::size_t found = 0;
    for (auto at = text.find(part); at != std::string::npos; at = text.find(part, at + 1)) found++;
    return found;
}

} // namespace

TEST(ExportFiles, GeoJsonPolygonsAreClosedAndCounterclockwise)
{
    std::ostringstream output;
    write_geojson(output, square(), {{"head", "a\"b"}, {{1.5}, {std::nan("")}}});
    const std::string text = output.str();
    EXPECT_NE(text.find("[[[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]]]"), std::string::npos);
    EXPECT_NE(text.find("\"cell\": 1, \"x\": 0.5, \"y\": 0.5, \"attribute1\": 7"),
              std::string::npos);
    EXPECT_NE(text.find("\"head\": 1.5"), std::string::npos);
    EXPECT_NE(text.find("\"a\\\"b\": null"), std::string::npos);
    EXPECT_THROW(write_geojson(output, square(), {{"head"}, {{1.0, 2.0}}}), Error);
    // a value named as a property would be a second key of it
    EXPECT_THROW(write_geojson(output, square(), {{"x"}, {{1.0}}}), Error);
    EXPECT_THROW(write_geojson(output, square(), {{"attribute1"}, {{1.0}}}), Error);
    EXPECT_THROW(write_geojson(output, square(), {{"h", "h"}, {{1.0}, {2.0}}}), Error);
    EXPECT_THROW(write_geojson(output, square(), {{""}, {{1.0}}}), Error);
    // the same cell listed counterclockwise writes the same ring
    Grid counterclockwise = square();
    counterclockwise.cells = {{0, 3, 2, 1}};
    std::ostringstream reversed, given;
    write_geojson(reversed, counterclockwise, {});
    write_geojson(given, square(), {});
    EXPECT_EQ(reversed.str(), given.str());
}

TEST(ExportFiles, VtkPolyhedraHaveCapsAndSides)
{
    const Grid grid = square();
    Prisms prisms;
    prisms.vertices = grid.vertices;
    prisms.polygons = grid.cells;
    prisms.top = {10.0};
    prisms.bottom = {4.0};
    std::ostringstream output;
    write_vtu(output, prisms, {{"head"}, {{3.0}}});
    const std::string text = output.str();
    EXPECT_NE(text.find("NumberOfPoints=\"8\" NumberOfCells=\"1\""), std::string::npos);
    // two caps of 4 and 4 sides of 4
    EXPECT_NE(text.find("6 4 3 2 1 0 4 4 5 6 7 4 0 1 5 4 4 1 2 6 5 4 2 3 7 6 4 3 0 4 7"),
              std::string::npos);
    EXPECT_EQ(count(text, "<DataArray"), 7u);
    // a counterclockwise polygon gives the same faces, and a name's control
    // character is escaped
    Prisms counterclockwise = prisms;
    counterclockwise.polygons = {{3, 2, 1, 0}};
    std::ostringstream other;
    write_vtu(other, counterclockwise, {{"a\tb"}, {{3.0}}});
    EXPECT_NE(other.str().find("6 4 3 2 1 0 4 4 5 6 7"), std::string::npos);
    EXPECT_NE(other.str().find("Name=\"a&#9;b\""), std::string::npos);
    EXPECT_THROW(write_vtu(output, prisms, {{"a\x01b"}, {{3.0}}}), Error);
    // VTK's ASCII reader reads no nan
    EXPECT_THROW(write_vtu(output, prisms, {{"head"}, {{std::nan("")}}}), Error);
    Prisms bad_vertex = prisms;
    bad_vertex.vertices[1].y = std::nan("");
    EXPECT_THROW(write_vtu(output, bad_vertex, {}), Error);
    prisms.top.clear();
    EXPECT_THROW(write_vtu(output, prisms, {}), Error);
}

TEST(ExportFiles, ModflowFilesHoldOnlyFiniteValues)
{
    // MODFLOW reads no nan or inf in DISV or DISU
    const Grid grid = square();
    const GridCells cells{grid.vertices, grid.cells, grid.centers};
    std::ostringstream output;
    const std::vector<double> top{std::nan("")}, bottom{0.0};
    EXPECT_THROW(write_disv(output, DisvFile{cells, 1, top, bottom, {}}), Error);
    DisuFile disu;
    disu.grid = cells;
    disu.node_cells = {0};
    disu.top = {1.0};
    disu.bottom = {0.0};
    disu.area = {HUGE_VAL};
    disu.offsets = {0, 1};
    disu.nodes = {0};
    disu.directions = {0};
    disu.distances = {0.0};
    disu.widths = {0.0};
    disu.angles = {0.0};
    EXPECT_THROW(write_disu(output, disu), Error);
    disu.area = {1.0};
    EXPECT_NO_THROW(write_disu(output, disu));
}

TEST(ExportFiles, ExchangeFilesHoldEachConnection)
{
    ExchangeFile exchange;
    exchange.cellids1 = {0, 2};
    exchange.cellids2 = {0, 5};
    exchange.distances1 = {0.5};
    exchange.distances2 = {0.25};
    exchange.widths = {1.0};
    exchange.angles = {90.0};
    exchange.gnc_file = "a.gnc";
    std::ostringstream output;
    write_exchange(output, exchange);
    const std::string text = output.str();
    EXPECT_NE(text.find("  GNC6 FILEIN a.gnc\n"), std::string::npos);
    EXPECT_NE(text.find("  NEXG 1\n"), std::string::npos);
    EXPECT_NE(text.find("  1 3 1 6 1 0.5 0.25 1 90\n"), std::string::npos);
    exchange.angles = {std::nan("")};
    EXPECT_THROW(write_exchange(output, exchange), Error);
    exchange.angles = {};
    EXPECT_THROW(write_exchange(output, exchange), Error);
    // DISU nodes, and no GNC file
    exchange.cellid_size = 1;
    exchange.cellids1 = {3};
    exchange.cellids2 = {7};
    exchange.angles = {0.0};
    exchange.gnc_file.clear();
    std::ostringstream nodes;
    write_exchange(nodes, exchange);
    EXPECT_EQ(nodes.str().find("GNC6"), std::string::npos);
    EXPECT_NE(nodes.str().find("  4 8 1 0.5 0.25 1 0\n"), std::string::npos);
    exchange.cellids2.clear();
    EXPECT_THROW(write_exchange(output, exchange), Error);
}

TEST(ExportFiles, ExplicitGhostNodesSaySo)
{
    GncFile gnc;
    gnc.cellids = {0, 0, 0, 1, 0, 2, 0, 3};
    gnc.weights = {0.25, 0.25};
    std::ostringstream implicit, explicit_output;
    write_gnc(implicit, gnc);
    EXPECT_EQ(implicit.str().find("EXPLICIT"), std::string::npos);
    gnc.explicit_correction = true;
    write_gnc(explicit_output, gnc);
    EXPECT_NE(explicit_output.str().find("BEGIN OPTIONS\n  EXPLICIT\nEND OPTIONS"),
              std::string::npos);
}

TEST(ExportFiles, DisFilesWriteEachRowFromANewLine)
{
    DisFile dis;
    dis.delr = {1.0, 2.0, 1.0};
    dis.delc = {1.0, 1.0};
    dis.x_origin = 10.0;
    dis.layer_count = 1;
    dis.top = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    dis.bottoms = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    dis.idomain = {1, 1, 0, 1, 1, 1};
    std::ostringstream output;
    write_dis(output, dis);
    const std::string text = output.str();
    EXPECT_NE(text.find("  XORIGIN 10\n"), std::string::npos);
    EXPECT_NE(text.find("  NROW 2\n  NCOL 3\n"), std::string::npos);
    // MODFLOW 6 reads each row from a new line
    EXPECT_NE(text.find("  TOP\n    INTERNAL\n      1 2 3\n      4 5 6\n"), std::string::npos);
    EXPECT_NE(text.find("    CONSTANT 0\n"), std::string::npos);
    EXPECT_NE(text.find("      1 1 0\n      1 1 1\n"), std::string::npos);
    dis.top.pop_back();
    EXPECT_THROW(write_dis(output, dis), Error);
    // a layer, row, and column in an exchange
    ExchangeFile exchange;
    exchange.cellid_size = 3;
    exchange.cellids1 = {0, 1, 2};
    exchange.cellids2 = {0, 1, 3};
    exchange.distances1 = {0.5};
    exchange.distances2 = {0.5};
    exchange.widths = {1.0};
    exchange.angles = {0.0};
    std::ostringstream exchange_text;
    write_exchange(exchange_text, exchange);
    EXPECT_NE(exchange_text.str().find("  1 2 3 1 2 4 1 0.5 0.5 1 0\n"), std::string::npos);
}
