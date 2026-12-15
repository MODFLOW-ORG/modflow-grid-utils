// Writing MODFLOW 6 and MODFLOW-USG files, for the command line; indices in
// memory are zero based and are written from 1.

#ifndef MGU_MODFLOW_FILES_HPP
#define MGU_MODFLOW_FILES_HPP

#include <ostream>
#include <string>
#include <vector>

#include <span>

#include "grid.hpp"
#include "mesh.hpp"

namespace mgu
{

// The cells of a grid, as DISV lists them.
struct GridCells
{
    std::vector<Point> vertices;
    // the vertices of each cell, clockwise
    std::vector<std::vector<int>> cells;
    std::vector<Point> centers;
};

// A layered DISV grid; values of each cell in each layer are layer by layer
// (layer * cell_count + cell).
struct DisvFile
{
    GridCells grid;
    int layer_count = 1;
    // the top of each cell
    std::vector<double> top;
    std::vector<double> bottoms;
    std::vector<int> idomain;
};

// A DISU grid of layers: a node for each active cell, numbered layer by
// layer, and its connections, the first to itself.
struct DisuFile
{
    GridCells grid;
    int layer_count = 1;
    // the cell of each node in the layers (layer * cell_count + cell), or,
    // where layer_offsets is given, its cell in grid
    std::vector<int> node_cells;
    // where each layer has its own cells, layer count + 1 values: the first
    // cell of each layer in grid
    std::vector<int> layer_offsets;
    std::vector<double> top;
    std::vector<double> bottom;
    std::vector<double> area;
    // node count + 1 values; IAC is each difference
    std::vector<int> offsets;
    // JA, IHC (0 vertical, 1 horizontal), CL12, HWVA, and ANGLDEGX
    std::vector<int> nodes;
    std::vector<int> directions;
    std::vector<double> distances;
    std::vector<double> widths;
    std::vector<double> angles;
};

// Ghost-node correction data, with two contributing cells for each ghost
// node.
struct GncFile
{
    // 2 for DISV, a layer and a cell, or 1 for DISU, a node
    int cellid_size = 2;
    // for each ghost node, the cellids of its cell, the cell connected to
    // it, and its two contributing cells
    std::vector<int> cellids;
    // the two contributing weights of each ghost node
    std::vector<double> weights;
    // whether MODFLOW 6 applies the correction explicitly
    bool explicit_correction = false;
};

// A MODFLOW 6 GWF-GWF exchange: a horizontal connection for each face that
// a cell of the first model shares with a cell of the second.
// A layered DIS grid of rows and columns; values of each cell in each layer
// are layer by layer, each layer row by row from the top.
struct DisFile
{
    std::vector<double> delr;
    std::vector<double> delc;
    // the lower left corner of the grid
    double x_origin = 0.0;
    double y_origin = 0.0;
    // the degrees the rows and columns turn counterclockwise about it
    double angle = 0.0;
    int layer_count = 1;
    std::vector<double> top;
    std::vector<double> bottoms;
    std::vector<int> idomain;
};

// Write a MODFLOW 6 DIS file. Throws Error if the counts do not match or a
// value is not finite.
void write_dis(std::ostream & output, const DisFile & dis);

struct ExchangeFile
{
    // 3 for DIS, a layer, row, and column, 2 for DISV, a layer and a cell, or
    // 1 for DISU, a node
    int cellid_size = 2;
    // the cellids of each connection's cell in each model
    std::vector<int> cellids1;
    std::vector<int> cellids2;
    // each connection's IHC, or empty for 1, horizontal
    std::vector<int> directions;
    // CL1, CL2, HWVA, and ANGLDEGX
    std::vector<double> distances1;
    std::vector<double> distances2;
    std::vector<double> widths;
    std::vector<double> angles;
    // the name of the exchange's GNC file, or empty for none
    std::string gnc_file;
};

// Write a MODFLOW 6 DISV file. Throws Error if a cell refers to a vertex
// that does not exist, the counts do not match, or a value is not finite.
void write_disv(std::ostream & output, const DisvFile & disv);

// Write a DISV file of a grid's cells and their layers, with values of each
// cell in each layer layer by layer; an empty idomain is all active.
void write_disv(std::ostream & output, const Grid & grid, int layer_count,
                std::span<const double> top, std::span<const double> bottoms,
                std::span<const int> idomain);

// Write a MODFLOW 6 DISU file, with each node's cell in VERTICES and CELL2D.
// Throws Error if the counts do not match or a value is not finite.
void write_disu(std::ostream & output, const DisuFile & disu);

// Write a MODFLOW-USG DISU file, with one steady-state stress period.
// Throws Error if the counts do not match, a value is not finite, or a
// layer has no nodes.
void write_usg_disu(std::ostream & output, const DisuFile & disu);

// Write a MODFLOW 6 GNC file, implicit unless explicit_correction. Throws
// Error if the counts do not match or there are no ghost nodes.
void write_gnc(std::ostream & output, const GncFile & gnc);

// Write a MODFLOW 6 GWF-GWF exchange file, with ANGLDEGX. Throws Error if
// the counts do not match, a value is not finite, or there are no
// connections.
void write_exchange(std::ostream & output, const ExchangeFile & exchange);

// Write a MODFLOW-USG GNC file, implicit. Throws Error if the counts do not
// match, the cellids are not nodes, or there are no ghost nodes.
void write_usg_gnc(std::ostream & output, const GncFile & gnc);

} // namespace mgu

#endif
