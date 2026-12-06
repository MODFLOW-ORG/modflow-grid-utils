// Writing grids for GIS (GeoJSON) and for viewing in 3D (VTK).

#include "export_files.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "error.hpp"
#include "shortest.hpp"

namespace triangle_utils
{

namespace
{

// Write a number with the fewest digits that read back to it, or null for
// JSON if it is not finite.
template <typename T> void write_number(std::ostream & output, T value, bool json = false)
{
    if (!std::isfinite(value))
    {
        output << (json ? "null" : (std::isnan(value) ? "nan" : (value > 0 ? "inf" : "-inf")));
        return;
    }
    write_shortest(output, value);
}

// Write a string as a JSON string, escaping the characters JSON requires.
void write_string(std::ostream & output, const std::string & text)
{
    output << '"';
    for (const char c : text)
    {
        if (c == '"' || c == '\\')
            output << '\\' << c;
        else if (static_cast<unsigned char>(c) < 0x20)
        {
            const char * hex = "0123456789abcdef";
            output << "\\u00" << hex[(c >> 4) & 0xf] << hex[c & 0xf];
        }
        else
            output << c;
    }
    output << '"';
}

// Escape a name for an XML attribute.
std::string xml_attribute(const std::string & text)
{
    std::string escaped;
    for (const char c : text)
    {
        if (c == '&')
            escaped += "&amp;";
        else if (c == '<')
            escaped += "&lt;";
        else if (c == '"')
            escaped += "&quot;";
        else if (c == '\t' || c == '\n' || c == '\r')
            escaped += "&#" + std::to_string(static_cast<int>(c)) + ";";
        else if (static_cast<unsigned char>(c) < 0x20)
            // XML 1.0 has no other control character, even as a reference
            throw Error(message("a value's name has control character ", static_cast<int>(c)));
        else
            escaped += c;
    }
    return escaped;
}

// Twice a polygon's signed area, positive when counterclockwise.
double twice_area(const std::vector<Point> & vertices, const std::vector<int> & polygon)
{
    // from the first corner, so large coordinates do not round the sign away
    const Point & o = vertices[polygon[0]];
    double sum = 0.0;
    for (std::size_t i = 1; i + 1 < polygon.size(); i++)
    {
        const Point & a = vertices[polygon[i]];
        const Point & b = vertices[polygon[i + 1]];
        sum += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
    }
    return sum;
}

void check_values(const CellValues & values, std::size_t cell_count)
{
    if (values.names.size() != values.values.size())
        throw Error(message("there are ", values.names.size(), " value names but ",
                            values.values.size(), " value arrays"));
    for (std::size_t k = 0; k < values.names.size(); k++)
    {
        if (values.names[k].empty()) throw Error("a value's name is empty");
        for (std::size_t j = 0; j < k; j++)
            if (values.names[j] == values.names[k])
                throw Error(message("two values are named ", values.names[k]));
    }
    for (std::size_t k = 0; k < values.values.size(); k++)
        if (values.values[k].size() != cell_count)
            throw Error(message("the values ", values.names[k], " have ", values.values[k].size(),
                                " values, but there are ", cell_count, " cells"));
}

} // namespace

void write_geojson(std::ostream & output, const Grid & grid, const CellValues & values)
{
    check_grid(grid);
    const std::size_t cell_count = grid.cells.size();
    check_values(values, cell_count);
    if (grid.attributes.size() != cell_count * static_cast<std::size_t>(grid.attribute_count))
        throw Error(message("the grid has ", grid.attributes.size(), " attributes, not ",
                            grid.attribute_count, " for each of ", cell_count, " cells"));
    // a value of a property's name would be a second key of it
    for (const std::string & name : values.names)
    {
        bool taken = name == "cell" || name == "x" || name == "y";
        for (int k = 0; k < grid.attribute_count; k++)
            taken = taken || name == "attribute" + std::to_string(k + 1);
        if (taken) throw Error(message("a value's name is ", name, ", a property's own name"));
    }
    output << "{\"type\": \"FeatureCollection\", \"features\": [\n";
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        output << (cell == 0 ? "" : ",\n")
               << "{\"type\": \"Feature\", \"geometry\": {\"type\": \"Polygon\", "
                  "\"coordinates\": [[";
        // counterclockwise, as GeoJSON's exterior rings are, and closed
        const auto & corners = grid.cells[cell];
        const bool reverse = twice_area(grid.vertices, corners) < 0.0;
        for (std::size_t i = 0; i <= corners.size(); i++)
        {
            const std::size_t corner =
                reverse ? (corners.size() - i) % corners.size() : i % corners.size();
            const Point & p = grid.vertices[corners[corner]];
            output << (i == 0 ? "[" : ", [");
            write_number(output, p.x, true);
            output << ", ";
            write_number(output, p.y, true);
            output << "]";
        }
        output << "]]}, \"properties\": {\"cell\": " << cell + 1 << ", \"x\": ";
        write_number(output, grid.centers[cell].x, true);
        output << ", \"y\": ";
        write_number(output, grid.centers[cell].y, true);
        for (int k = 0; k < grid.attribute_count; k++)
        {
            output << ", \"attribute" << k + 1 << "\": ";
            write_number(output,
                         grid.attributes[cell * static_cast<std::size_t>(grid.attribute_count) + k],
                         true);
        }
        for (std::size_t k = 0; k < values.names.size(); k++)
        {
            output << ", ";
            write_string(output, values.names[k]);
            output << ": ";
            write_number(output, values.values[k][cell], true);
        }
        output << "}}";
    }
    output << "\n]}\n";
    if (!output) throw Error("the GeoJSON file could not be written");
}

void write_vtu(std::ostream & output, const Prisms & prisms, const CellValues & values)
{
    const std::size_t cell_count = prisms.polygons.size();
    if (prisms.top.size() != cell_count || prisms.bottom.size() != cell_count)
        throw Error(message("there are ", cell_count, " prisms but ", prisms.top.size(),
                            " tops and ", prisms.bottom.size(), " bottoms"));
    check_values(values, cell_count);
    // VTK's ASCII reader does not read nan or inf
    for (std::size_t k = 0; k < values.values.size(); k++)
        for (const double value : values.values[k])
            if (!std::isfinite(value))
                throw Error(message("the values ", values.names[k],
                                    " have one that is not finite, which a VTK file cannot hold"));
    for (std::size_t cell = 0; cell < cell_count; cell++)
        if (!std::isfinite(prisms.top[cell]) || !std::isfinite(prisms.bottom[cell]))
            throw Error(message("the top or bottom of prism ", cell, " is not finite"));
    for (std::size_t vertex = 0; vertex < prisms.vertices.size(); vertex++)
        if (!std::isfinite(prisms.vertices[vertex].x) || !std::isfinite(prisms.vertices[vertex].y))
            throw Error(message("vertex ", vertex, " has a coordinate that is not finite"));
    std::size_t point_count = 0;
    for (const auto & polygon : prisms.polygons)
    {
        if (polygon.size() < 3) throw Error("a prism's polygon has fewer than 3 corners");
        for (const int vertex : polygon)
            if (vertex < 0 || static_cast<std::size_t>(vertex) >= prisms.vertices.size())
                throw Error(message("a prism refers to vertex ", vertex, ", but there are ",
                                    prisms.vertices.size()));
        point_count += 2 * polygon.size();
    }
    // each polygon clockwise, as DISV lists cells, so the faces point out
    std::vector<std::vector<int>> polygons = prisms.polygons;
    for (auto & polygon : polygons)
        if (twice_area(prisms.vertices, polygon) > 0.0)
            std::reverse(polygon.begin(), polygon.end());

    output << "<?xml version=\"1.0\"?>\n"
           << "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" "
              "header_type=\"UInt64\">\n"
           << "<UnstructuredGrid>\n<Piece NumberOfPoints=\"" << point_count << "\" NumberOfCells=\""
           << cell_count << "\">\n"
           << "<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" "
              "format=\"ascii\">\n";
    // each prism's own points, its top corners and then its bottom corners
    for (std::size_t cell = 0; cell < cell_count; cell++)
        for (const double z : {prisms.top[cell], prisms.bottom[cell]})
            for (const int vertex : polygons[cell])
            {
                write_number(output, prisms.vertices[vertex].x);
                output << " ";
                write_number(output, prisms.vertices[vertex].y);
                output << " ";
                write_number(output, z);
                output << "\n";
            }
    output << "</DataArray>\n</Points>\n<Cells>\n"
           << "<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    std::size_t first = 0;
    for (const auto & polygon : polygons)
    {
        for (std::size_t i = 0; i < 2 * polygon.size(); i++)
            output << (i == 0 ? "" : " ") << first + i;
        output << "\n";
        first += 2 * polygon.size();
    }
    output << "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    first = 0;
    for (const auto & polygon : polygons)
    {
        first += 2 * polygon.size();
        output << first << "\n";
    }
    // VTK_POLYHEDRON
    output << "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
    for (std::size_t cell = 0; cell < cell_count; cell++) output << "42\n";
    // each face's points, ordered so its normal points out of the prism
    output << "</DataArray>\n<DataArray type=\"Int64\" Name=\"faces\" format=\"ascii\">\n";
    std::vector<std::size_t> face_offsets;
    std::size_t face_values = 0;
    first = 0;
    for (const auto & polygon : polygons)
    {
        const std::size_t n = polygon.size();
        output << n + 2;
        // the top, counterclockwise from above, then the bottom, clockwise
        output << " " << n;
        for (std::size_t i = 0; i < n; i++) output << " " << first + (n - 1 - i);
        output << " " << n;
        for (std::size_t i = 0; i < n; i++) output << " " << first + n + i;
        for (std::size_t i = 0; i < n; i++)
        {
            const std::size_t a = i, b = (i + 1) % n;
            output << " 4 " << first + a << " " << first + b << " " << first + n + b << " "
                   << first + n + a;
        }
        output << "\n";
        face_values += 1 + 2 * (1 + n) + 5 * n;
        face_offsets.push_back(face_values);
        first += 2 * n;
    }
    output << "</DataArray>\n<DataArray type=\"Int64\" Name=\"faceoffsets\" format=\"ascii\">\n";
    for (const std::size_t offset : face_offsets) output << offset << "\n";
    output << "</DataArray>\n</Cells>\n<CellData>\n";
    for (std::size_t k = 0; k < values.names.size(); k++)
    {
        output << "<DataArray type=\"Float64\" Name=\"" << xml_attribute(values.names[k])
               << "\" format=\"ascii\">\n";
        for (const double value : values.values[k])
        {
            write_number(output, value);
            output << "\n";
        }
        output << "</DataArray>\n";
    }
    output << "</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n";
    if (!output) throw Error("the VTK file could not be written");
}

} // namespace triangle_utils
