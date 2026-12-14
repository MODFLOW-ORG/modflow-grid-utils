// Writing MODFLOW 6 and MODFLOW-USG files, for the command line.

#include "modflow_files.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <type_traits>
#include <cstdlib>
#include <cstdio>
#include <cstddef>
#include <span>
#include <string>
#include <utility>

#include "error.hpp"
#include "shortest.hpp"

namespace mgu
{

namespace
{

// values on each line of an INTERNAL array
constexpr std::size_t VALUES_PER_LINE = 10;

// A number written in the fewest digits that read back to its value.
template <typename T> struct Exact
{
    T value;
};

template <typename T> std::ostream & operator<<(std::ostream & output, Exact<T> number)
{
    return write_shortest(output, number.value);
}

template <typename T> Exact<T> exact(T value)
{
    return {value};
}

// Throw Error if a value is not finite, which MODFLOW cannot read.
void check_finite(std::span<const double> values, const char * name)
{
    for (std::size_t k = 0; k < values.size(); k++)
        if (!std::isfinite(values[k]))
            throw Error(message("the ", name, " value ", k, " is ", values[k], ", not finite"));
}

template <typename G> void check_cells(const G & grid)
{
    for (std::size_t vertex = 0; vertex < grid.vertices.size(); vertex++)
        if (!std::isfinite(grid.vertices[vertex].x) || !std::isfinite(grid.vertices[vertex].y))
            throw Error(message("vertex ", vertex, " has a coordinate that is not finite"));
    for (std::size_t cell = 0; cell < grid.centers.size(); cell++)
        if (!std::isfinite(grid.centers[cell].x) || !std::isfinite(grid.centers[cell].y))
            throw Error(message("the center of cell ", cell, " is not finite"));
    if (grid.centers.size() != grid.cells.size())
        throw Error(message("the grid has ", grid.cells.size(), " cells but ", grid.centers.size(),
                            " centers"));
    for (std::size_t cell = 0; cell < grid.cells.size(); cell++)
        for (const int vertex : grid.cells[cell])
            if (vertex < 0 || static_cast<std::size_t>(vertex) >= grid.vertices.size())
                throw Error(message("cell ", cell, " refers to vertex ", vertex,
                                    ", but the grid has ", grid.vertices.size(), " vertices"));
}

// Write values plus added as a CONSTANT if all the same, or as the internal
// array header and the values, each header and line of values indented.
template <typename T>
void write_array(std::ostream & output, std::span<const T> values, T added,
                 const char * header_indent, const char * internal, const char * value_indent)
{
    if (!values.empty() &&
        std::all_of(values.begin(), values.end(), [&](T value) { return value == values[0]; }))
    {
        output << header_indent << "CONSTANT " << exact<T>(values[0] + added) << "\n";
        return;
    }
    output << header_indent << internal << "\n";
    for (std::size_t i = 0; i < values.size(); i++)
        output << (i % VALUES_PER_LINE == 0 ? value_indent : " ") << exact<T>(values[i] + added)
               << (i % VALUES_PER_LINE == VALUES_PER_LINE - 1 || i + 1 == values.size() ? "\n"
                                                                                        : "");
}

// Write a DIS array of rows of columns values, each row from a new line, as
// MODFLOW 6 reads them.
template <typename T>
void write_rows(std::ostream & output, std::span<const T> values, std::size_t columns)
{
    if (!values.empty() &&
        std::all_of(values.begin(), values.end(), [&](T value) { return value == values[0]; }))
    {
        output << "    CONSTANT " << exact<T>(values[0]) << "\n";
        return;
    }
    output << "    INTERNAL\n";
    for (std::size_t i = 0; i < values.size(); i++)
    {
        const std::size_t column = i % columns;
        output << (column % VALUES_PER_LINE == 0 ? "      " : " ") << exact<T>(values[i])
               << (column % VALUES_PER_LINE == VALUES_PER_LINE - 1 || column + 1 == columns ? "\n"
                                                                                            : "");
    }
}

// Write values as a MODFLOW 6 array, plus added.
template <typename T>
void write_values(std::ostream & output, std::span<const T> values, T added = 0)
{
    write_array(output, values, added, "    ", "INTERNAL", "      ");
}

// The connections of each node.
std::vector<int> connection_counts(const DisuFile & disu)
{
    std::vector<int> iac(disu.node_cells.size());
    for (std::size_t node = 0; node < iac.size(); node++)
        iac[node] = disu.offsets[node + 1] - disu.offsets[node];
    return iac;
}

template <typename G> void write_vertices(std::ostream & output, const G & grid)
{
    output << "BEGIN VERTICES\n";
    for (std::size_t vertex = 0; vertex < grid.vertices.size(); vertex++)
        output << "  " << exact(vertex + 1) << " " << exact(grid.vertices[vertex].x) << " "
               << exact(grid.vertices[vertex].y) << "\n";
    output << "END VERTICES\n\n";
}

// Write the CELL2D line of a cell, numbered number.
template <typename G>
void write_cell2d(std::ostream & output, const G & grid, std::size_t number, std::size_t cell)
{
    output << "  " << exact(number) << " " << exact(grid.centers[cell].x) << " "
           << exact(grid.centers[cell].y) << " " << exact(grid.cells[cell].size());
    for (const int vertex : grid.cells[cell]) output << " " << exact(vertex + 1);
    output << "\n";
}

// Throw Error if the DISU values do not match.
void check_disu(const DisuFile & disu)
{
    check_cells(disu.grid);
    const std::size_t cell_count = disu.grid.cells.size();
    const std::size_t node_count = disu.node_cells.size();
    const std::size_t connection_count = disu.nodes.size();
    if (disu.layer_count < 1)
        throw Error(message("the DISU grid has ", disu.layer_count, " layers, not at least 1"));
    if (disu.top.size() != node_count || disu.bottom.size() != node_count ||
        disu.area.size() != node_count || disu.offsets.size() != node_count + 1 ||
        disu.directions.size() != connection_count || disu.distances.size() != connection_count ||
        disu.widths.size() != connection_count || disu.angles.size() != connection_count)
        throw Error(message("the DISU values do not match ", node_count, " nodes and ",
                            connection_count, " connections"));
    const std::size_t layer_cells = disu.layer_offsets.empty()
                                        ? static_cast<std::size_t>(disu.layer_count) * cell_count
                                        : cell_count;
    if (!disu.layer_offsets.empty() &&
        (disu.layer_offsets.size() != static_cast<std::size_t>(disu.layer_count) + 1 ||
         disu.layer_offsets.front() != 0 ||
         static_cast<std::size_t>(disu.layer_offsets.back()) != cell_count ||
         !std::is_sorted(disu.layer_offsets.begin(), disu.layer_offsets.end())))
        throw Error(message("the layer offsets do not match ", disu.layer_count, " layers of ",
                            cell_count, " cells in all"));
    for (const int cell : disu.node_cells)
        if (cell < 0 || static_cast<std::size_t>(cell) >= layer_cells)
            throw Error(message("a node's cell ", cell, " is not one of the layers' ", layer_cells,
                                " cells"));
    check_finite(disu.top, "TOP");
    check_finite(disu.bottom, "BOT");
    check_finite(disu.area, "AREA");
    check_finite(disu.distances, "CL12");
    check_finite(disu.widths, "HWVA");
    check_finite(disu.angles, "ANGLDEGX");
}

// The layer of a node's cell, and its cell in the DISU file's grid.
std::pair<int, int> node_layer_cell(const DisuFile & disu, int cell)
{
    if (disu.layer_offsets.empty())
    {
        const int cell_count = static_cast<int>(disu.grid.cells.size());
        return {cell / cell_count, cell % cell_count};
    }
    const auto after = std::upper_bound(disu.layer_offsets.begin(), disu.layer_offsets.end(), cell);
    return {static_cast<int>(after - disu.layer_offsets.begin()) - 1, cell};
}

// The header line's description of the layers.
std::string layers_description(const DisuFile & disu)
{
    if (!disu.layer_offsets.empty()) return message(disu.layer_count, " layers of their own grids");
    return message(disu.layer_count, " layers of ", disu.grid.cells.size(), " cells");
}

// Write values as a MODFLOW-USG array, in free format, plus added.
template <typename T>
void write_usg_values(std::ostream & output, std::span<const T> values, T added = 0)
{
    write_array(output, values, added, "", "INTERNAL 1 (FREE) -1", "");
}

} // namespace

namespace
{

template <typename G>
void write_disv_of(std::ostream & output, const G & grid, int layer_count,
                   std::span<const double> top, std::span<const double> bottoms,
                   std::span<const int> idomain)
{
    check_cells(grid);
    const std::size_t cell_count = grid.cells.size();
    const std::size_t value_count = static_cast<std::size_t>(layer_count) * cell_count;
    if (layer_count < 1 || top.size() != cell_count || bottoms.size() != value_count ||
        (!idomain.empty() && idomain.size() != value_count))
        throw Error(message("the DISV values do not match ", layer_count, " layers of ", cell_count,
                            " cells"));
    check_finite(top, "TOP");
    check_finite(bottoms, "BOTM");
    output << "# MODFLOW 6 DISV written by modflow-grid-utils\n"
           << "BEGIN OPTIONS\nEND OPTIONS\n\n"
           << "BEGIN DIMENSIONS\n"
           << "  NLAY " << layer_count << "\n"
           << "  NCPL " << cell_count << "\n"
           << "  NVERT " << grid.vertices.size() << "\n"
           << "END DIMENSIONS\n\n"
           << "BEGIN GRIDDATA\n"
           << "  TOP\n";
    write_values<double>(output, top);
    output << "  BOTM LAYERED\n";
    for (std::size_t layer = 0; layer < static_cast<std::size_t>(layer_count); layer++)
        write_values<double>(output, bottoms.subspan(layer * cell_count, cell_count));
    output << "  IDOMAIN LAYERED\n";
    for (std::size_t layer = 0; layer < static_cast<std::size_t>(layer_count); layer++)
        if (idomain.empty())
            output << "    CONSTANT 1\n";
        else
            write_values<int>(output, idomain.subspan(layer * cell_count, cell_count));
    output << "END GRIDDATA\n\n";
    write_vertices(output, grid);
    output << "BEGIN CELL2D\n";
    for (std::size_t cell = 0; cell < cell_count; cell++)
        write_cell2d(output, grid, cell + 1, cell);
    output << "END CELL2D\n";
    if (!output) throw Error("the DISV file could not be written");
}

} // namespace

void write_disv(std::ostream & output, const DisvFile & disv)
{
    write_disv_of(output, disv.grid, disv.layer_count, disv.top, disv.bottoms, disv.idomain);
}

void write_disv(std::ostream & output, const Grid & grid, int layer_count,
                std::span<const double> top, std::span<const double> bottoms,
                std::span<const int> idomain)
{
    write_disv_of(output, grid, layer_count, top, bottoms, idomain);
}

void write_dis(std::ostream & output, const DisFile & dis)
{
    const std::size_t cell_count = dis.delr.size() * dis.delc.size();
    const std::size_t value_count = static_cast<std::size_t>(dis.layer_count) * cell_count;
    if (dis.delr.empty() || dis.delc.empty() || dis.layer_count < 1 ||
        dis.top.size() != cell_count || dis.bottoms.size() != value_count ||
        (!dis.idomain.empty() && dis.idomain.size() != value_count))
        throw Error(message("the DIS values do not match ", dis.layer_count, " layers of ",
                            dis.delc.size(), " rows and ", dis.delr.size(), " columns"));
    check_finite(dis.delr, "DELR");
    check_finite(dis.delc, "DELC");
    if (!std::isfinite(dis.angle)) throw Error(message("ANGROT is ", dis.angle, ", not finite"));
    check_finite(dis.top, "TOP");
    check_finite(dis.bottoms, "BOTM");
    output << "# MODFLOW 6 DIS written by modflow-grid-utils\n"
           << "BEGIN OPTIONS\n  XORIGIN " << exact(dis.x_origin) << "\n  YORIGIN "
           << exact(dis.y_origin) << "\n";
    if (dis.angle != 0.0) output << "  ANGROT " << exact(dis.angle) << "\n";
    output << "END OPTIONS\n\n"
           << "BEGIN DIMENSIONS\n"
           << "  NLAY " << dis.layer_count << "\n"
           << "  NROW " << dis.delc.size() << "\n"
           << "  NCOL " << dis.delr.size() << "\n"
           << "END DIMENSIONS\n\n"
           << "BEGIN GRIDDATA\n"
           << "  DELR\n";
    write_values<double>(output, dis.delr);
    output << "  DELC\n";
    write_values<double>(output, dis.delc);
    output << "  TOP\n";
    const std::size_t columns = dis.delr.size();
    write_rows<double>(output, dis.top, columns);
    const std::span<const double> bottoms(dis.bottoms);
    output << "  BOTM LAYERED\n";
    for (std::size_t layer = 0; layer < static_cast<std::size_t>(dis.layer_count); layer++)
        write_rows<double>(output, bottoms.subspan(layer * cell_count, cell_count), columns);
    output << "  IDOMAIN LAYERED\n";
    const std::span<const int> idomain(dis.idomain);
    for (std::size_t layer = 0; layer < static_cast<std::size_t>(dis.layer_count); layer++)
        if (idomain.empty())
            output << "    CONSTANT 1\n";
        else
            write_rows<int>(output, idomain.subspan(layer * cell_count, cell_count), columns);
    output << "END GRIDDATA\n";
    if (!output) throw Error("the DIS file could not be written");
}

void write_disu(std::ostream & output, const DisuFile & disu)
{
    check_disu(disu);
    const std::size_t node_count = disu.node_cells.size();
    const std::size_t connection_count = disu.nodes.size();
    const std::vector<int> iac = connection_counts(disu);

    output << "# MODFLOW 6 DISU written by modflow-grid-utils, " << layers_description(disu) << "\n"
           << "BEGIN OPTIONS\nEND OPTIONS\n\n"
           << "BEGIN DIMENSIONS\n"
           << "  NODES " << node_count << "\n"
           << "  NJA " << connection_count << "\n"
           << "  NVERT " << disu.grid.vertices.size() << "\n"
           << "END DIMENSIONS\n\n"
           << "BEGIN GRIDDATA\n"
           << "  TOP\n";
    write_values<double>(output, disu.top);
    output << "  BOT\n";
    write_values<double>(output, disu.bottom);
    output << "  AREA\n";
    write_values<double>(output, disu.area);
    output << "END GRIDDATA\n\n"
           << "BEGIN CONNECTIONDATA\n"
           << "  IAC\n";
    write_values<int>(output, iac);
    output << "  JA\n";
    write_values<int>(output, disu.nodes, 1);
    output << "  IHC\n";
    write_values<int>(output, disu.directions);
    output << "  CL12\n";
    write_values<double>(output, disu.distances);
    output << "  HWVA\n";
    write_values<double>(output, disu.widths);
    output << "  ANGLDEGX\n";
    write_values<double>(output, disu.angles);
    output << "END CONNECTIONDATA\n\n";
    write_vertices(output, disu.grid);
    output << "BEGIN CELL2D\n";
    for (std::size_t node = 0; node < node_count; node++)
        write_cell2d(output, disu.grid, node + 1,
                     node_layer_cell(disu, disu.node_cells[node]).second);
    output << "END CELL2D\n";
    if (!output) throw Error("the DISU file could not be written");
}

void write_usg_disu(std::ostream & output, const DisuFile & disu)
{
    check_disu(disu);
    const std::size_t node_count = disu.node_cells.size();
    const std::size_t connection_count = disu.nodes.size();
    // the nodes of each layer, which are numbered layer by layer
    std::vector<int> layer_nodes(static_cast<std::size_t>(disu.layer_count));
    for (const int cell : disu.node_cells) layer_nodes[node_layer_cell(disu, cell).first]++;
    for (std::size_t layer = 0; layer < layer_nodes.size(); layer++)
        if (layer_nodes[layer] == 0)
            throw Error(message("layer ", layer, " has no active cells, which MODFLOW-USG needs"));
    const std::vector<int> iac = connection_counts(disu);
    // FAHL is a face's area: a horizontal face's width times the mean
    // thickness of its nodes, and a staggered one's (IHC 2) times their overlap
    std::vector<double> face_areas(connection_count);
    for (std::size_t node = 0; node < node_count; node++)
        for (int c = disu.offsets[node]; c < disu.offsets[node + 1]; c++)
        {
            const int other = disu.nodes[c];
            const double mean_thickness =
                0.5 * (disu.top[node] - disu.bottom[node] + disu.top[other] - disu.bottom[other]);
            const double overlap = std::min(disu.top[node], disu.top[other]) -
                                   std::max(disu.bottom[node], disu.bottom[other]);
            face_areas[c] = disu.directions[c] == 1   ? disu.widths[c] * mean_thickness
                            : disu.directions[c] == 2 ? disu.widths[c] * overlap
                                                      : disu.widths[c];
        }

    // NODES NLAY NJAG IVSD NPER ITMUNI LENUNI IDSYMRD; with IVSD 0, a
    // connection to a later layer is vertical, so staggered connections
    // need IVSD 1 and IVC
    const bool staggered =
        std::find(disu.directions.begin(), disu.directions.end(), 2) != disu.directions.end();
    output << "# MODFLOW-USG DISU written by modflow-grid-utils, " << layers_description(disu)
           << "\n"
           << node_count << " " << disu.layer_count << " " << connection_count << " "
           << (staggered ? 1 : 0) << " 1 0 0 0\n";
    // LAYCBD: no confining beds
    for (int layer = 0; layer < disu.layer_count; layer++) output << (layer == 0 ? "" : " ") << 0;
    output << "\n";
    write_usg_values<int>(output, layer_nodes);
    // TOP, BOT, and AREA, each an array for each layer
    for (const auto * values : {&disu.top, &disu.bottom, &disu.area})
    {
        std::size_t first = 0;
        for (const int count : layer_nodes)
        {
            write_usg_values<double>(output, std::span(*values).subspan(first, count));
            first += count;
        }
    }
    write_usg_values<int>(output, iac);
    write_usg_values<int>(output, disu.nodes, 1);
    if (staggered)
    {
        // IVC: 1 vertical, 0 horizontal, 2 staggered
        std::vector<int> ivc(connection_count);
        for (std::size_t c = 0; c < connection_count; c++)
            ivc[c] = disu.directions[c] == 0 ? 1 : disu.directions[c] == 1 ? 0 : 2;
        write_usg_values<int>(output, ivc);
    }
    write_usg_values<double>(output, disu.distances);
    write_usg_values<double>(output, face_areas);
    // PERLEN NSTP TSMULT Ss/tr
    output << "1 1 1 SS\n";
    if (!output) throw Error("the DISU file could not be written");
}

namespace
{

// The number of ghost nodes, or Error if the counts do not match or there are
// none.
std::size_t ghost_node_count(const GncFile & gnc)
{
    if (gnc.cellid_size != 1 && gnc.cellid_size != 2)
        throw Error(message("a cellid has ", gnc.cellid_size, " values, not 1 or 2"));
    const std::size_t count = gnc.weights.size() / 2;
    if (gnc.weights.size() != 2 * count ||
        gnc.cellids.size() != 4 * count * static_cast<std::size_t>(gnc.cellid_size))
        throw Error(message("the GNC cellids and weights do not match"));
    if (count == 0) throw Error("the grid has no ghost nodes");
    return count;
}

// Write a ghost node's cellids, from 1, and its weights.
void write_gnc_row(std::ostream & output, const GncFile & gnc, std::size_t row)
{
    const std::size_t size = static_cast<std::size_t>(gnc.cellid_size);
    for (std::size_t i = 0; i < 4 * size; i++)
        output << (i == 0 ? "" : " ") << gnc.cellids[4 * size * row + i] + 1;
    output << " " << exact(gnc.weights[2 * row]) << " " << exact(gnc.weights[2 * row + 1]) << "\n";
}

} // namespace

void write_gnc(std::ostream & output, const GncFile & gnc)
{
    const std::size_t count = ghost_node_count(gnc);
    output << "# MODFLOW 6 GNC written by modflow-grid-utils, " << count << " ghost nodes\n"
           << "BEGIN OPTIONS\n"
           << (gnc.explicit_correction ? "  EXPLICIT\n" : "") << "END OPTIONS\n\n"
           << "BEGIN DIMENSIONS\n  NUMGNC " << count << "\n  NUMALPHAJ 2\nEND DIMENSIONS\n\n"
           << "BEGIN GNCDATA\n";
    for (std::size_t row = 0; row < count; row++)
    {
        output << "  ";
        write_gnc_row(output, gnc, row);
    }
    output << "END GNCDATA\n";
    if (!output) throw Error("the GNC file could not be written");
}

void write_exchange(std::ostream & output, const ExchangeFile & exchange)
{
    const std::size_t size = static_cast<std::size_t>(exchange.cellid_size);
    const std::size_t count = exchange.widths.size();
    if (size < 1 || size > 3 || exchange.cellids1.size() != size * count ||
        exchange.cellids2.size() != size * count || exchange.distances1.size() != count ||
        exchange.distances2.size() != count || exchange.angles.size() != count ||
        (!exchange.directions.empty() && exchange.directions.size() != count))
        throw Error("the exchange's cellids and connections do not match");
    if (count == 0) throw Error("the exchange has no connections");
    check_finite(exchange.distances1, "CL1");
    check_finite(exchange.distances2, "CL2");
    check_finite(exchange.widths, "HWVA");
    check_finite(exchange.angles, "ANGLDEGX");
    output << "# MODFLOW 6 GWF-GWF exchange written by modflow-grid-utils, " << count
           << " connections\nBEGIN OPTIONS\n  AUXILIARY ANGLDEGX\n";
    if (!exchange.gnc_file.empty()) output << "  GNC6 FILEIN " << exchange.gnc_file << "\n";
    output << "END OPTIONS\n\nBEGIN DIMENSIONS\n  NEXG " << count
           << "\nEND DIMENSIONS\n\nBEGIN EXCHANGEDATA\n";
    for (std::size_t i = 0; i < count; i++)
    {
        output << " ";
        for (std::size_t k = 0; k < size; k++) output << " " << exchange.cellids1[size * i + k] + 1;
        for (std::size_t k = 0; k < size; k++) output << " " << exchange.cellids2[size * i + k] + 1;
        output << " " << (exchange.directions.empty() ? 1 : exchange.directions[i]) << " "
               << exact(exchange.distances1[i]) << " " << exact(exchange.distances2[i]) << " "
               << exact(exchange.widths[i]) << " " << exact(exchange.angles[i]) << "\n";
    }
    output << "END EXCHANGEDATA\n";
    if (!output) throw Error("the exchange file could not be written");
}

void write_usg_gnc(std::ostream & output, const GncFile & gnc)
{
    const std::size_t count = ghost_node_count(gnc);
    if (gnc.cellid_size != 1) throw Error("MODFLOW-USG ghost nodes need DISU nodes");
    // NPGNCn MXGNn NGNCNPn MXADJn I2Kn ISYMGNCn IFLALPHAn: no parameters, two
    // contributing nodes, and the implicit form
    output << "# MODFLOW-USG GNC written by modflow-grid-utils, " << count << " ghost nodes\n"
           << "0 0 " << count << " 2 0 0 0\n";
    for (std::size_t row = 0; row < count; row++) write_gnc_row(output, gnc, row);
    if (!output) throw Error("the GNC file could not be written");
}

} // namespace mgu
