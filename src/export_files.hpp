// Writing grids for GIS (GeoJSON) and for viewing in 3D (VTK).

#ifndef TRIANGLE_UTILS_EXPORT_FILES_HPP
#define TRIANGLE_UTILS_EXPORT_FILES_HPP

#include <ostream>
#include <string>
#include <vector>

#include "grid.hpp"

namespace triangle_utils
{

// Values given for each cell, by name.
struct CellValues
{
    std::vector<std::string> names;
    // the values of each name in turn, one for each cell
    std::vector<std::vector<double>> values;
};

// Write a grid's cells as a GeoJSON FeatureCollection of polygons, each with
// its cell number from 1, its center, its attributes, and its values; a
// value that is not finite is null. Throws Error if the grid is not valid, a
// value array does not have one value for each cell, or a value is named as
// a property is.
void write_geojson(std::ostream & output, const Grid & grid, const CellValues & values);

// Prisms, each a polygon of vertices, clockwise, between a top and a bottom.
struct Prisms
{
    std::vector<Point> vertices;
    std::vector<std::vector<int>> polygons;
    std::vector<double> top;
    std::vector<double> bottom;
};

// Write prisms as a VTK unstructured grid (.vtu) of polyhedra, with their
// values as cell data. Throws Error if the sizes do not match or a value is
// not finite.
void write_vtu(std::ostream & output, const Prisms & prisms, const CellValues & values);

} // namespace triangle_utils

#endif
