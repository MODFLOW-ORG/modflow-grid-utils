// The C API: each function catches the core's exceptions and returns a status.

#include "triangle_utils.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include "basins.hpp"
#include "connections.hpp"
#include "error.hpp"
#include "export_files.hpp"
#include "features.hpp"
#include "geometry.hpp"
#include "ghost_nodes.hpp"
#include "grid.hpp"
#include "improve.hpp"
#include "join.hpp"
#include "layers.hpp"
#include "mesh.hpp"
#include "modflow_files.hpp"
#include "parallel.hpp"
#include "partition.hpp"
#include "quality.hpp"
#include "refine.hpp"
#include "shapefile.hpp"
#include "structured.hpp"
#include "submodels.hpp"
#include "layer_grids.hpp"

struct TriangleUtilsMesh
{
    triangle_utils::Mesh mesh;
};

struct TriangleUtilsGrid
{
    triangle_utils::Grid grid;
};

struct TriangleUtilsCellLengths
{
    std::vector<triangle_utils::CellLength> cell_lengths;
};

struct TriangleUtilsCellPairs
{
    std::vector<triangle_utils::CellPair> cell_pairs;
};

struct TriangleUtilsConnections
{
    triangle_utils::Connections connections;
};

struct TriangleUtilsLayers
{
    triangle_utils::Grid grid;
    triangle_utils::Layers layers;
    // connected on the first DISU call, since DISV does not need them, and
    // kept for layers with new elevations
    mutable std::optional<triangle_utils::Connections> connections;
    mutable std::optional<triangle_utils::Disu> disu;
    mutable std::optional<triangle_utils::GhostNodes> ghost_nodes;
};

struct TriangleUtilsSubmodels
{
    triangle_utils::Submodels submodels;
};

struct TriangleUtilsLayerGrids
{
    triangle_utils::LayerGrids layers;
    // connected on the first DISU or ghost node call
    mutable std::optional<std::vector<triangle_utils::Connections>> connections;
    mutable std::optional<triangle_utils::Disu> disu;
    mutable std::optional<triangle_utils::GhostNodes> ghost_nodes;
};

struct TriangleUtilsFeatures
{
    std::vector<triangle_utils::Feature> features;
};

struct TriangleUtilsGeometry
{
    triangle_utils::Geometry geometry;
};

namespace
{

// the longest reason kept, with room for the null
constexpr std::size_t LAST_ERROR_SIZE = 1024;
// a fixed array, so that keeping a reason cannot fail
char last_error[LAST_ERROR_SIZE] = "";

// An argument that is not valid, such as a null pointer.
class ArgumentError : public std::runtime_error
{
public:
    explicit ArgumentError(const std::string & message) : std::runtime_error(message) {}
};

void set_last_error(const char * reason)
{
    std::snprintf(last_error, LAST_ERROR_SIZE, "%s", reason);
}

// Run an action and return its status, keeping the reason for an error.
template <typename Action> int call(Action && action) noexcept
{
    triangle_utils::warnings().clear();
    try
    {
        action();
        last_error[0] = '\0';
        return TRIANGLE_UTILS_OK;
    }
    catch (const ArgumentError & error)
    {
        set_last_error(error.what());
        return TRIANGLE_UTILS_INVALID_ARGUMENT;
    }
    catch (const triangle_utils::Error & error)
    {
        set_last_error(error.what());
        return TRIANGLE_UTILS_ERROR;
    }
    catch (const std::bad_alloc &)
    {
        set_last_error("there is not enough memory");
        return TRIANGLE_UTILS_OUT_OF_MEMORY;
    }
    catch (const std::exception & error)
    {
        set_last_error(error.what());
        return TRIANGLE_UTILS_INTERNAL_ERROR;
    }
    catch (...)
    {
        set_last_error("an unknown error occurred in triangle-utils");
        return TRIANGLE_UTILS_INTERNAL_ERROR;
    }
}

void check_pointer(const void * pointer, const char * name)
{
    if (pointer == nullptr)
    {
        throw ArgumentError(triangle_utils::message("the ", name, " pointer is null"));
    }
}

void check_count(int count, const char * name)
{
    if (count < 0)
    {
        throw ArgumentError(
            triangle_utils::message("the ", name, " count is negative (", count, ")"));
    }
}

// Copy points out as x and y in turn.
void put_points(const std::vector<triangle_utils::Point> & points, double * xy)
{
    for (std::size_t point = 0; point < points.size(); point++)
    {
        xy[2 * point] = points[point].x;
        xy[2 * point + 1] = points[point].y;
    }
}

// Copy tuples of N integers out, one after another.
template <std::size_t N>
void put_tuples(const std::vector<std::array<int, N>> & tuples, int * values)
{
    for (std::size_t tuple = 0; tuple < tuples.size(); tuple++)
        for (std::size_t i = 0; i < N; i++) values[N * tuple + i] = tuples[tuple][i];
}

// Copy count tuples of N integers in, one after another.
template <std::size_t N> std::vector<std::array<int, N>> take_tuples(int count, const int * values)
{
    std::vector<std::array<int, N>> tuples(static_cast<std::size_t>(count));
    for (std::size_t tuple = 0; tuple < tuples.size(); tuple++)
        for (std::size_t i = 0; i < N; i++) tuples[tuple][i] = values[N * tuple + i];
    return tuples;
}

} // namespace

// C linkage comes from the declarations in triangle_utils.h

const char * triangle_utils_last_error(void)
{
    return last_error;
}

int triangle_utils_warning_count(void)
{
    return static_cast<int>(triangle_utils::warnings().size());
}

const char * triangle_utils_warning(int index)
{
    const auto & kept = triangle_utils::warnings();
    if (index < 0 || static_cast<std::size_t>(index) >= kept.size()) return nullptr;
    return kept[index].c_str();
}

int triangle_utils_set_threads(int threads)
{
    return call([&] { triangle_utils::set_thread_count(threads); });
}

int triangle_utils_threads(void)
{
    return triangle_utils::thread_count();
}

const char * triangle_utils_version(void)
{
    return TRIANGLE_UTILS_VERSION;
}

void triangle_utils_version_numbers(int * major, int * minor, int * patch)
{
    if (major != nullptr) *major = TRIANGLE_UTILS_VERSION_MAJOR;
    if (minor != nullptr) *minor = TRIANGLE_UTILS_VERSION_MINOR;
    if (patch != nullptr) *patch = TRIANGLE_UTILS_VERSION_PATCH;
}

const char * triangle_utils_triangle_version(void)
{
    return triangle_version();
}

const char * triangle_utils_triangle_release(void)
{
    return triangle_release_version();
}

const char * triangle_utils_license(void)
{
    return "triangle-utils\n"
           "\n"
           "The code of triangle-utils is dedicated to the public domain under\n"
           "Creative Commons CC0 1.0 Universal:\n"
           "https://creativecommons.org/publicdomain/zero/1.0/\n"
           "It contains Triangle, which is under its own terms\n"
           "(triangle_utils_triangle_copyright()), and shapelib, which it uses\n"
           "under the MIT license:\n"
           "\n"
           "MIT License\n"
           "\n"
           "Copyright (c) 2011-2024, Even Rouault\n"
           "Copyright (c) 1999-2013, Frank Warmerdam\n"
           "\n"
           "Permission is hereby granted, free of charge, to any person obtaining a copy\n"
           "of this software and associated documentation files (the \"Software\"), to deal\n"
           "in the Software without restriction, including without limitation the rights\n"
           "to use, copy, modify, merge, publish, distribute, sublicense, and/or sell\n"
           "copies of the Software, and to permit persons to whom the Software is\n"
           "furnished to do so, subject to the following conditions:\n"
           "\n"
           "The above copyright notice and this permission notice shall be included in all\n"
           "copies or substantial portions of the Software.\n"
           "\n"
           "THE SOFTWARE IS PROVIDED \"AS IS\", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR\n"
           "IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,\n"
           "FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE\n"
           "AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER\n"
           "LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,\n"
           "OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE\n"
           "SOFTWARE.\n";
}

const char * triangle_utils_triangle_copyright(void)
{
    return triangle_copyright();
}

int triangle_utils_mesh_create(int vertex_count, const double * vertex_xy, int triangle_count,
                               const int * triangle_corners, TriangleUtilsMesh ** mesh)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            *mesh = nullptr;
            check_count(vertex_count, "vertex");
            check_count(triangle_count, "triangle");
            if (vertex_count > 0) check_pointer(vertex_xy, "vertex coordinate");
            if (triangle_count > 0) check_pointer(triangle_corners, "triangle corner");

            auto created = std::make_unique<TriangleUtilsMesh>();
            auto & vertices = created->mesh.vertices;
            vertices.resize(static_cast<std::size_t>(vertex_count));
            for (std::size_t vertex = 0; vertex < vertices.size(); vertex++)
            {
                vertices[vertex] = {vertex_xy[2 * vertex], vertex_xy[2 * vertex + 1]};
                if (!std::isfinite(vertices[vertex].x) || !std::isfinite(vertices[vertex].y))
                {
                    throw triangle_utils::Error(triangle_utils::message(
                        "vertex ", vertex, " has a coordinate that is not finite"));
                }
            }
            created->mesh.triangles = take_tuples<3>(triangle_count, triangle_corners);
            triangle_utils::check_sizes(created->mesh);
            triangle_utils::check_triangles(created->mesh);
            *mesh = created.release();
        });
}

int triangle_utils_mesh_set_neighbors(TriangleUtilsMesh * mesh, int triangle_count,
                                      const int * neighbors)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(triangle_count, "triangle");
            if (static_cast<std::size_t>(triangle_count) != mesh->mesh.triangles.size())
            {
                throw ArgumentError(triangle_utils::message(
                    "the triangle count is ", triangle_count, ", but the mesh has ",
                    mesh->mesh.triangles.size(), " triangles"));
            }
            if (triangle_count > 0) check_pointer(neighbors, "neighbor");
            triangle_utils::Mesh checked = mesh->mesh;
            checked.neighbors = take_tuples<3>(triangle_count, neighbors);
            triangle_utils::check_neighbors(checked);
            mesh->mesh.neighbors = std::move(checked.neighbors);
        });
}

void triangle_utils_mesh_free(TriangleUtilsMesh * mesh)
{
    delete mesh;
}

int triangle_utils_mesh_counts(const TriangleUtilsMesh * mesh, int * vertex_count,
                               int * triangle_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(vertex_count, "vertex count");
            check_pointer(triangle_count, "triangle count");
            // check_sizes limits the counts to what an int holds
            *vertex_count = static_cast<int>(mesh->mesh.vertices.size());
            *triangle_count = static_cast<int>(mesh->mesh.triangles.size());
        });
}

namespace
{

// Throw ArgumentError if a count the caller gives is not the mesh's.
void check_matches(int given, std::size_t actual, const char * name, const char * owner = "mesh")
{
    check_count(given, name);
    if (static_cast<std::size_t>(given) != actual)
    {
        throw ArgumentError(triangle_utils::message("the ", name, " count is ", given, ", but the ",
                                                    owner, " has ", actual));
    }
}

// Copy point_count points from x, y, and z in turn.
std::vector<triangle_utils::Point3> copy_points3(int point_count, const double * point_xyz)
{
    check_count(point_count, "point");
    if (point_count > 0) check_pointer(point_xyz, "point coordinate");
    std::vector<triangle_utils::Point3> points(static_cast<std::size_t>(point_count));
    for (std::size_t point = 0; point < points.size(); point++)
        points[point] = {point_xyz[3 * point], point_xyz[3 * point + 1], point_xyz[3 * point + 2]};
    return points;
}

// Copy point_count points from x and y in turn.
std::vector<triangle_utils::Point> copy_points(int point_count, const double * point_xy)
{
    check_count(point_count, "point");
    if (point_count > 0) check_pointer(point_xy, "point coordinate");
    std::vector<triangle_utils::Point> points(static_cast<std::size_t>(point_count));
    for (std::size_t point = 0; point < points.size(); point++)
    {
        points[point] = {point_xy[2 * point], point_xy[2 * point + 1]};
    }
    return points;
}

// Copy values out, after checking the caller's count of them and pointer.
template <typename T>
void put_values(const std::vector<T> & values, int count, T * out, const char * count_name,
                const char * pointer_name, const char * owner)
{
    check_matches(count, values.size(), count_name, owner);
    if (count > 0) check_pointer(out, pointer_name);
    std::copy(values.begin(), values.end(), out);
}

} // namespace

int triangle_utils_mesh_vertices(const TriangleUtilsMesh * mesh, int vertex_count,
                                 double * vertex_xy)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(vertex_count, mesh->mesh.vertices.size(), "vertex");
            if (vertex_count > 0) check_pointer(vertex_xy, "vertex coordinate");
            put_points(mesh->mesh.vertices, vertex_xy);
        });
}

int triangle_utils_mesh_triangles(const TriangleUtilsMesh * mesh, int triangle_count,
                                  int * triangle_corners)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            if (triangle_count > 0) check_pointer(triangle_corners, "triangle corner");
            put_tuples(mesh->mesh.triangles, triangle_corners);
        });
}

int triangle_utils_mesh_triangle_attribute_count(const TriangleUtilsMesh * mesh,
                                                 int * attribute_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(attribute_count, "attribute count");
            *attribute_count = mesh->mesh.triangle_attribute_count;
        });
}

int triangle_utils_mesh_triangle_attributes(const TriangleUtilsMesh * mesh, int value_count,
                                            double * attributes)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            put_values(mesh->mesh.triangle_attributes, value_count, attributes, "attribute value",
                       "attribute", "mesh");
        });
}

int triangle_utils_mesh_neighbors(const TriangleUtilsMesh * mesh, int triangle_count,
                                  int * neighbors)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            if (mesh->mesh.neighbors.size() != mesh->mesh.triangles.size())
                throw triangle_utils::Error("the mesh has no neighbors");
            if (triangle_count > 0) check_pointer(neighbors, "neighbor");
            put_tuples(mesh->mesh.neighbors, neighbors);
        });
}

int triangle_utils_mesh_segment_count(const TriangleUtilsMesh * mesh, int * segment_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(segment_count, "segment count");
            *segment_count = static_cast<int>(mesh->mesh.segments.size());
        });
}

int triangle_utils_mesh_segments(const TriangleUtilsMesh * mesh, int segment_count, int * ends,
                                 int * markers)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(segment_count, mesh->mesh.segments.size(), "segment");
            if (segment_count > 0) check_pointer(ends, "segment end");
            const auto & segments = mesh->mesh.segments;
            const auto & segment_markers = mesh->mesh.segment_markers;
            for (std::size_t segment = 0; segment < segments.size(); segment++)
            {
                ends[2 * segment] = segments[segment][0];
                ends[2 * segment + 1] = segments[segment][1];
                if (markers != nullptr)
                    markers[segment] = segment_markers.empty() ? 0 : segment_markers[segment];
            }
        });
}

int triangle_utils_geometry_create(TriangleUtilsGeometry ** geometry)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            *geometry = nullptr;
            *geometry = new TriangleUtilsGeometry();
        });
}

void triangle_utils_geometry_free(TriangleUtilsGeometry * geometry)
{
    delete geometry;
}

namespace
{

// Add a chain to one of the geometry's lists.
int add_chain(TriangleUtilsGeometry * geometry,
              std::vector<triangle_utils::Chain> triangle_utils::Geometry::* list, int point_count,
              const double * point_xy, double spacing, int marker)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            (geometry->geometry.*list)
                .push_back({copy_points(point_count, point_xy), spacing, marker});
        });
}

} // namespace

int triangle_utils_geometry_add_polygon(TriangleUtilsGeometry * geometry, int point_count,
                                        const double * point_xy, double spacing, int marker)
{
    return add_chain(geometry, &triangle_utils::Geometry::polygons, point_count, point_xy, spacing,
                     marker);
}

int triangle_utils_geometry_add_hole_polygon(TriangleUtilsGeometry * geometry, int point_count,
                                             const double * point_xy, double spacing, int marker)
{
    return add_chain(geometry, &triangle_utils::Geometry::hole_polygons, point_count, point_xy,
                     spacing, marker);
}

int triangle_utils_geometry_add_line(TriangleUtilsGeometry * geometry, int point_count,
                                     const double * point_xy, double spacing, int marker)
{
    return add_chain(geometry, &triangle_utils::Geometry::lines, point_count, point_xy, spacing,
                     marker);
}

int triangle_utils_geometry_add_face_line(TriangleUtilsGeometry * geometry, int point_count,
                                          const double * point_xy, double spacing)
{
    return add_chain(geometry, &triangle_utils::Geometry::face_lines, point_count, point_xy,
                     spacing, 0);
}

int triangle_utils_geometry_add_face_polygon(TriangleUtilsGeometry * geometry, int point_count,
                                             const double * point_xy, double spacing)
{
    return add_chain(geometry, &triangle_utils::Geometry::face_polygons, point_count, point_xy,
                     spacing, 0);
}

int triangle_utils_geometry_add_hole(TriangleUtilsGeometry * geometry, double x, double y)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            geometry->geometry.holes.push_back({x, y});
        });
}

int triangle_utils_geometry_add_region(TriangleUtilsGeometry * geometry, double x, double y,
                                       double attribute, double area_limit)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            geometry->geometry.regions.push_back({{x, y}, attribute, area_limit});
        });
}

int triangle_utils_geometry_add_points(TriangleUtilsGeometry * geometry, int point_count,
                                       const double * point_xy)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            const auto points = copy_points(point_count, point_xy);
            geometry->geometry.points.insert(geometry->geometry.points.end(), points.begin(),
                                             points.end());
        });
}

int triangle_utils_geometry_add_geometry(TriangleUtilsGeometry * geometry,
                                         const TriangleUtilsGeometry * other)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            check_pointer(other, "other geometry");
            triangle_utils::Geometry & to = geometry->geometry;
            // a copy, so geometry added to itself is added once
            const triangle_utils::Geometry from = other->geometry;
            const auto append = [](auto & list, const auto & items)
            { list.insert(list.end(), items.begin(), items.end()); };
            append(to.polygons, from.polygons);
            append(to.hole_polygons, from.hole_polygons);
            append(to.holes, from.holes);
            append(to.regions, from.regions);
            append(to.points, from.points);
            append(to.lines, from.lines);
            append(to.rings, from.rings);
            append(to.face_lines, from.face_lines);
            append(to.face_polygons, from.face_polygons);
            append(to.divide_faces, from.divide_faces);
        });
}

namespace
{

// Copy count chains whose points are offsets[i] up to offsets[i + 1] of
// point_xy.
std::vector<triangle_utils::Chain> copy_chains(int count, const int * offsets,
                                               const double * point_xy, const char * name)
{
    check_count(count, name);
    std::vector<triangle_utils::Chain> chains(static_cast<std::size_t>(count));
    if (count == 0) return chains;
    check_pointer(offsets, name);
    if (offsets[0] != 0)
        throw ArgumentError(
            triangle_utils::message("the first ", name, " offset is ", offsets[0], ", not 0"));
    for (int i = 0; i < count; i++)
        if (offsets[i + 1] < offsets[i])
            throw ArgumentError(
                triangle_utils::message("the ", name, " offsets decrease at ", i + 1));
    const auto points = copy_points(offsets[count], point_xy);
    for (int i = 0; i < count; i++)
        chains[static_cast<std::size_t>(i)].points.assign(points.begin() + offsets[i],
                                                          points.begin() + offsets[i + 1]);
    return chains;
}

} // namespace

namespace
{

// Hand each basin's geometry to the caller.
void return_geometries(std::vector<triangle_utils::Geometry> results,
                       TriangleUtilsGeometry ** geometries)
{
    std::vector<std::unique_ptr<TriangleUtilsGeometry>> handles;
    for (auto & result : results)
    {
        handles.push_back(std::make_unique<TriangleUtilsGeometry>());
        handles.back()->geometry = std::move(result);
    }
    for (std::size_t i = 0; i < handles.size(); i++) geometries[i] = handles[i].release();
}

} // namespace

int triangle_utils_basin_geometries(int basin_count, const int * basin_offsets,
                                    const double * basin_xy, const int * basin_markers,
                                    int divide_count, const int * divide_offsets,
                                    const double * divide_xy, const double * divide_spacings,
                                    TriangleUtilsGeometry ** geometries)
{
    return call(
        [&]
        {
            check_count(basin_count, "basin");
            if (basin_count > 0)
            {
                check_pointer(geometries, "geometries");
                std::fill(geometries, geometries + basin_count, nullptr);
            }
            auto basins = copy_chains(basin_count, basin_offsets, basin_xy, "basin");
            if (basin_count > 0) check_pointer(basin_markers, "basin marker");
            for (int i = 0; i < basin_count; i++)
                basins[static_cast<std::size_t>(i)].marker = basin_markers[i];
            auto divides = copy_chains(divide_count, divide_offsets, divide_xy, "divide");
            if (divide_count > 0) check_pointer(divide_spacings, "divide spacing");
            for (int i = 0; i < divide_count; i++)
                divides[static_cast<std::size_t>(i)].spacing = divide_spacings[i];
            return_geometries(triangle_utils::basin_geometries(basins, divides), geometries);
        });
}

int triangle_utils_basin_geometries_shared(int basin_count, const int * basin_offsets,
                                           const double * basin_xy, const int * basin_markers,
                                           double spacing, TriangleUtilsGeometry ** geometries)
{
    return call(
        [&]
        {
            check_count(basin_count, "basin");
            if (basin_count > 0)
            {
                check_pointer(geometries, "geometries");
                std::fill(geometries, geometries + basin_count, nullptr);
            }
            auto basins = copy_chains(basin_count, basin_offsets, basin_xy, "basin");
            if (basin_count > 0) check_pointer(basin_markers, "basin marker");
            for (int i = 0; i < basin_count; i++)
                basins[static_cast<std::size_t>(i)].marker = basin_markers[i];
            return_geometries(triangle_utils::basin_geometries(
                                  basins, triangle_utils::shared_divides(basins, spacing)),
                              geometries);
        });
}

int triangle_utils_shapefile_read(const char * name, const char * marker_field, int marker,
                                  const char * spacing_field, double spacing,
                                  const char * attribute_field, double attribute,
                                  const char * area_limit_field, double area_limit,
                                  TriangleUtilsFeatures ** features)
{
    return call(
        [&]
        {
            check_pointer(features, "features");
            *features = nullptr;
            check_pointer(name, "name");
            const auto value = [](const char * field, double number)
            { return triangle_utils::FeatureValue{field == nullptr ? "" : field, number}; };
            auto read = std::make_unique<TriangleUtilsFeatures>();
            read->features = triangle_utils::read_shapefile(
                name, {value(marker_field, marker), value(spacing_field, spacing),
                       value(attribute_field, attribute), value(area_limit_field, area_limit)});
            *features = read.release();
        });
}

void triangle_utils_features_free(TriangleUtilsFeatures * features)
{
    delete features;
}

namespace
{

// the C API's numbers for the kinds of features and for what points add
static_assert(static_cast<int>(triangle_utils::FeatureKind::POLYGON) == TRIANGLE_UTILS_POLYGON);
static_assert(static_cast<int>(triangle_utils::FeatureKind::HOLE_POLYGON) ==
              TRIANGLE_UTILS_HOLE_POLYGON);
static_assert(static_cast<int>(triangle_utils::FeatureKind::LINE) == TRIANGLE_UTILS_LINE);
static_assert(static_cast<int>(triangle_utils::FeatureKind::POINT) == TRIANGLE_UTILS_POINT);
static_assert(static_cast<int>(triangle_utils::PointsAs::VERTICES) == TRIANGLE_UTILS_VERTICES);
static_assert(static_cast<int>(triangle_utils::PointsAs::REGIONS) == TRIANGLE_UTILS_REGIONS);
static_assert(static_cast<int>(triangle_utils::PointsAs::HOLES) == TRIANGLE_UTILS_HOLES);

// The number of points of features.
std::size_t point_total(const TriangleUtilsFeatures * features)
{
    std::size_t total = 0;
    for (const auto & feature : features->features) total += feature.points.size();
    return total;
}

} // namespace

int triangle_utils_features_count(const TriangleUtilsFeatures * features, int * feature_count,
                                  int * point_count)
{
    return call(
        [&]
        {
            check_pointer(features, "features");
            check_pointer(feature_count, "feature count");
            check_pointer(point_count, "point count");
            const std::size_t points = point_total(features);
            constexpr auto INT_LIMIT = static_cast<std::size_t>(std::numeric_limits<int>::max());
            if (features->features.size() > INT_LIMIT || points > INT_LIMIT)
                throw triangle_utils::Error("the features have more points than an int counts");
            *feature_count = static_cast<int>(features->features.size());
            *point_count = static_cast<int>(points);
        });
}

int triangle_utils_features(const TriangleUtilsFeatures * features, int feature_count, int * kinds,
                            int * rows, int * offsets, int point_count, double * point_xy,
                            int * markers, double * spacings, double * attributes,
                            double * area_limits)
{
    return call(
        [&]
        {
            check_pointer(features, "features");
            check_matches(feature_count, features->features.size(), "feature", "features");
            check_matches(point_count, point_total(features), "point", "features");
            check_pointer(offsets, "offset");
            if (feature_count > 0)
            {
                check_pointer(kinds, "kind");
                check_pointer(rows, "row");
                check_pointer(markers, "marker");
                check_pointer(spacings, "spacing");
                check_pointer(attributes, "attribute");
                check_pointer(area_limits, "area limit");
            }
            if (point_count > 0) check_pointer(point_xy, "point");
            int offset = 0;
            for (std::size_t i = 0; i < features->features.size(); i++)
            {
                const auto & feature = features->features[i];
                kinds[i] = static_cast<int>(feature.kind);
                rows[i] = feature.row;
                markers[i] = feature.marker;
                spacings[i] = feature.spacing;
                attributes[i] = feature.attribute;
                area_limits[i] = feature.area_limit;
                offsets[i] = offset;
                for (const auto & point : feature.points)
                {
                    point_xy[2 * offset] = point.x;
                    point_xy[2 * offset + 1] = point.y;
                    offset++;
                }
            }
            offsets[features->features.size()] = offset;
        });
}

int triangle_utils_features_z(const TriangleUtilsFeatures * features, int feature_count,
                              int * has_z, int point_count, double * point_z)
{
    return call(
        [&]
        {
            check_pointer(features, "features");
            check_matches(feature_count, features->features.size(), "feature", "features");
            check_matches(point_count, point_total(features), "point", "features");
            if (feature_count > 0) check_pointer(has_z, "has z");
            if (point_count > 0) check_pointer(point_z, "z");
            std::size_t offset = 0;
            for (std::size_t i = 0; i < features->features.size(); i++)
            {
                const auto & feature = features->features[i];
                has_z[i] = feature.z.empty() ? 0 : 1;
                for (std::size_t point = 0; point < feature.points.size(); point++)
                    point_z[offset++] = feature.z.empty() ? 0.0 : feature.z[point];
            }
        });
}

int triangle_utils_geometry_add_features(TriangleUtilsGeometry * geometry,
                                         const TriangleUtilsFeatures * features, int points)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            check_pointer(features, "features");
            if (points < TRIANGLE_UTILS_VERTICES || points > TRIANGLE_UTILS_HOLES)
                throw ArgumentError(triangle_utils::message(
                    "points is ", points,
                    ", not TRIANGLE_UTILS_VERTICES, TRIANGLE_UTILS_REGIONS, or "
                    "TRIANGLE_UTILS_HOLES"));
            triangle_utils::add_features(geometry->geometry, features->features,
                                         static_cast<triangle_utils::PointsAs>(points));
        });
}

int triangle_utils_geometry_add_ring(TriangleUtilsGeometry * geometry, double x, double y,
                                     double radius, int point_count, double attribute,
                                     double area_limit, int marker)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            geometry->geometry.rings.push_back(
                {{x, y}, radius, point_count, attribute, area_limit, marker});
        });
}

int triangle_utils_mesh_generate(const TriangleUtilsGeometry * geometry, double maximum_area,
                                 double minimum_angle, double merge_distance,
                                 int conforming_delaunay, TriangleUtilsMesh ** mesh)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            *mesh = nullptr;
            check_pointer(geometry, "geometry");
            triangle_utils::MeshOptions options;
            options.maximum_area = maximum_area;
            options.minimum_angle = minimum_angle;
            options.merge_distance = merge_distance;
            if (conforming_delaunay &
                ~(TRIANGLE_UTILS_CONFORMING_DELAUNAY | TRIANGLE_UTILS_NO_BOUNDARY_POINTS))
                throw ArgumentError(triangle_utils::message(
                    "the meshing flags are ", conforming_delaunay, ", but they must be ",
                    TRIANGLE_UTILS_CONFORMING_DELAUNAY, " (conforming Delaunay), ",
                    TRIANGLE_UTILS_NO_BOUNDARY_POINTS, " (no boundary points), or both"));
            options.conforming_delaunay =
                (conforming_delaunay & TRIANGLE_UTILS_CONFORMING_DELAUNAY) != 0;
            options.boundary_points =
                (conforming_delaunay & TRIANGLE_UTILS_NO_BOUNDARY_POINTS) == 0;
            auto generated = std::make_unique<TriangleUtilsMesh>();
            generated->mesh = triangle_utils::generate_mesh(geometry->geometry, options);
            *mesh = generated.release();
        });
}

int triangle_utils_mesh_set_segments(TriangleUtilsMesh * mesh, int segment_count, const int * ends,
                                     const int * markers)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(segment_count, "segment");
            if (segment_count > 0) check_pointer(ends, "segment end");
            triangle_utils::Mesh checked = mesh->mesh;
            checked.segments.resize(static_cast<std::size_t>(segment_count));
            checked.segment_markers.clear();
            for (std::size_t segment = 0; segment < checked.segments.size(); segment++)
            {
                for (std::size_t end = 0; end < 2; end++)
                {
                    const int vertex = ends[2 * segment + end];
                    if (vertex < 0 || static_cast<std::size_t>(vertex) >= checked.vertices.size())
                        throw triangle_utils::Error(triangle_utils::message(
                            "segment ", segment, " refers to vertex ", vertex,
                            ", but the mesh has ", checked.vertices.size(), " vertices"));
                    checked.segments[segment][end] = vertex;
                }
                if (markers != nullptr) checked.segment_markers.push_back(markers[segment]);
            }
            triangle_utils::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int triangle_utils_mesh_set_triangle_attributes(TriangleUtilsMesh * mesh, int triangle_count,
                                                int attribute_count, const double * attributes)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            check_count(attribute_count, "attribute");
            const std::size_t value_count = static_cast<std::size_t>(triangle_count) *
                                            static_cast<std::size_t>(attribute_count);
            if (value_count > 0) check_pointer(attributes, "attribute");
            triangle_utils::Mesh checked = mesh->mesh;
            checked.triangle_attribute_count = attribute_count;
            checked.triangle_attributes.assign(attributes, attributes + value_count);
            for (const double value : checked.triangle_attributes)
                if (!std::isfinite(value))
                    throw triangle_utils::Error("a triangle attribute is not finite");
            triangle_utils::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int triangle_utils_mesh_set_area_limits(TriangleUtilsMesh * mesh, int triangle_count,
                                        const double * area_limits)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            if (triangle_count > 0) check_pointer(area_limits, "area limit");
            std::vector<double> limits(area_limits, area_limits + triangle_count);
            for (const double limit : limits)
                if (!std::isfinite(limit))
                    throw triangle_utils::Error("an area limit is not finite");
            mesh->mesh.triangle_area_limits = std::move(limits);
        });
}

int triangle_utils_mesh_field_area_limits(const TriangleUtilsMesh * mesh, int vertex_count,
                                          const double * values, double change, double minimum_area,
                                          int triangle_count, double * area_limits)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(vertex_count, mesh->mesh.vertices.size(), "vertex");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            if (vertex_count > 0) check_pointer(values, "value");
            if (triangle_count > 0) check_pointer(area_limits, "area limit");
            const auto limits = triangle_utils::field_area_limits(
                mesh->mesh, std::vector<double>(values, values + vertex_count), change,
                minimum_area);
            std::copy(limits.begin(), limits.end(), area_limits);
        });
}

int triangle_utils_mesh_refine(const TriangleUtilsMesh * mesh, double maximum_area,
                               double minimum_angle, double maximum_angle, int maximum_angle_splits,
                               int conforming_delaunay, TriangleUtilsMesh ** refined)
{
    return call(
        [&]
        {
            check_pointer(refined, "refined mesh");
            *refined = nullptr;
            check_pointer(mesh, "mesh");
            triangle_utils::RefineOptions options;
            options.maximum_area = maximum_area;
            options.minimum_angle = minimum_angle;
            options.maximum_angle = maximum_angle;
            options.maximum_angle_splits = maximum_angle_splits;
            if (conforming_delaunay != 0 &&
                conforming_delaunay != TRIANGLE_UTILS_CONFORMING_DELAUNAY)
                throw ArgumentError(triangle_utils::message(
                    "the refining flags are ", conforming_delaunay, ", but they must be 0 or ",
                    TRIANGLE_UTILS_CONFORMING_DELAUNAY, " (conforming Delaunay)"));
            options.conforming_delaunay = conforming_delaunay != 0;
            auto result = std::make_unique<TriangleUtilsMesh>();
            result->mesh = triangle_utils::refine_mesh(mesh->mesh, options);
            *refined = result.release();
        });
}

int triangle_utils_mesh_count_angles_over(const TriangleUtilsMesh * mesh, double limit, int * count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(count, "count");
            // check_sizes limits the triangle count to what an int holds
            *count = static_cast<int>(triangle_utils::count_angles_over(mesh->mesh, limit));
        });
}

int triangle_utils_mesh_set_fixed_vertices(TriangleUtilsMesh * mesh, int fixed_count,
                                           const int * fixed_vertices)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(fixed_count, "fixed vertex");
            if (fixed_count > 0) check_pointer(fixed_vertices, "fixed vertex");
            triangle_utils::Mesh checked = mesh->mesh;
            checked.fixed_vertices.assign(fixed_vertices, fixed_vertices + fixed_count);
            triangle_utils::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int triangle_utils_mesh_set_given_segments(TriangleUtilsMesh * mesh, int segment_count,
                                           const int * ends)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(segment_count, "given segment");
            if (segment_count > 0) check_pointer(ends, "given segment end");
            triangle_utils::Mesh checked = mesh->mesh;
            checked.given_segments = take_tuples<2>(segment_count, ends);
            triangle_utils::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int triangle_utils_mesh_given_segment_count(const TriangleUtilsMesh * mesh, int * segment_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(segment_count, "given segment count");
            *segment_count = static_cast<int>(mesh->mesh.given_segments.size());
        });
}

int triangle_utils_mesh_given_segments(const TriangleUtilsMesh * mesh, int segment_count,
                                       int * ends)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(segment_count, mesh->mesh.given_segments.size(), "given segment");
            if (segment_count > 0) check_pointer(ends, "given segment end");
            put_tuples(mesh->mesh.given_segments, ends);
        });
}

int triangle_utils_mesh_fixed_vertex_count(const TriangleUtilsMesh * mesh, int * fixed_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(fixed_count, "fixed vertex count");
            *fixed_count = static_cast<int>(mesh->mesh.fixed_vertices.size());
        });
}

int triangle_utils_mesh_fixed_vertices(const TriangleUtilsMesh * mesh, int fixed_count,
                                       int * fixed_vertices)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(fixed_count, mesh->mesh.fixed_vertices.size(), "fixed vertex");
            if (fixed_count > 0) check_pointer(fixed_vertices, "fixed vertex");
            std::copy(mesh->mesh.fixed_vertices.begin(), mesh->mesh.fixed_vertices.end(),
                      fixed_vertices);
        });
}

int triangle_utils_mesh_join(int mesh_count, const TriangleUtilsMesh * const * meshes,
                             double merge_distance, TriangleUtilsMesh ** joined)
{
    return call(
        [&]
        {
            check_pointer(joined, "joined mesh");
            *joined = nullptr;
            if (mesh_count < 0)
                throw ArgumentError(triangle_utils::message("the mesh count is ", mesh_count,
                                                            ", but it must be 0 or more"));
            if (mesh_count > 0) check_pointer(meshes, "meshes");
            std::vector<const triangle_utils::Mesh *> parts;
            for (int m = 0; m < mesh_count; m++)
            {
                check_pointer(meshes[m], "mesh");
                parts.push_back(&meshes[m]->mesh);
            }
            auto result = std::make_unique<TriangleUtilsMesh>();
            result->mesh = triangle_utils::join_meshes(parts, merge_distance);
            *joined = result.release();
        });
}

int triangle_utils_mesh_improve(const TriangleUtilsMesh * mesh, int smoothing, double maximum_angle,
                                double minimum_angle, int iterations, double tolerance,
                                double damping, TriangleUtilsMesh ** improved)
{
    return call(
        [&]
        {
            check_pointer(improved, "improved mesh");
            *improved = nullptr;
            check_pointer(mesh, "mesh");
            triangle_utils::ImproveOptions options;
            options.fix_beside_fixed = (smoothing & TRIANGLE_UTILS_FIX_NEIGHBORS) != 0;
            const int kind = smoothing & ~TRIANGLE_UTILS_FIX_NEIGHBORS;
            if (kind == TRIANGLE_UTILS_LAPLACIAN)
                options.smoothing = triangle_utils::Smoothing::LAPLACIAN;
            else if (kind == TRIANGLE_UTILS_CENTROIDAL)
                options.smoothing = triangle_utils::Smoothing::CENTROIDAL;
            else if (kind == TRIANGLE_UTILS_VORONOI)
                options.smoothing = triangle_utils::Smoothing::VORONOI;
            else
                throw ArgumentError(triangle_utils::message(
                    "the smoothing is ", smoothing, ", but it must be ", TRIANGLE_UTILS_LAPLACIAN,
                    " (Laplacian), ", TRIANGLE_UTILS_CENTROIDAL, " (centroidal), or ",
                    TRIANGLE_UTILS_VORONOI, " (Voronoi), plus ", TRIANGLE_UTILS_FIX_NEIGHBORS,
                    " to fix the neighbors of fixed vertices"));
            options.maximum_angle = maximum_angle;
            options.minimum_angle = minimum_angle;
            options.iterations = iterations;
            options.tolerance = tolerance;
            options.damping = damping;
            auto result = std::make_unique<TriangleUtilsMesh>();
            result->mesh = triangle_utils::improve_mesh(mesh->mesh, options);
            *improved = result.release();
        });
}

int triangle_utils_mesh_move_to_boundary(const TriangleUtilsMesh * mesh, TriangleUtilsMesh ** moved)
{
    return call(
        [&]
        {
            check_pointer(moved, "moved mesh");
            *moved = nullptr;
            check_pointer(mesh, "mesh");
            auto result = std::make_unique<TriangleUtilsMesh>();
            result->mesh = triangle_utils::move_to_boundary(mesh->mesh);
            *moved = result.release();
        });
}

int triangle_utils_mesh_centroid_offsets(const TriangleUtilsMesh * mesh, double * mean,
                                         double * largest)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(mean, "mean");
            check_pointer(largest, "largest");
            const auto offsets = triangle_utils::centroid_offsets(mesh->mesh);
            *mean = offsets.mean;
            *largest = offsets.largest;
        });
}

int triangle_utils_mesh_voronoi(const TriangleUtilsMesh * mesh, TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            check_pointer(mesh, "mesh");
            auto result = std::make_unique<TriangleUtilsGrid>();
            result->grid = triangle_utils::voronoi_grid(mesh->mesh);
            *grid = result.release();
        });
}

namespace
{

triangle_utils::TriangleCenter center_of(int center)
{
    if (center == TRIANGLE_UTILS_CENTROID) return triangle_utils::TriangleCenter::CENTROID;
    if (center == TRIANGLE_UTILS_CIRCUMCENTER) return triangle_utils::TriangleCenter::CIRCUMCENTER;
    throw ArgumentError(triangle_utils::message("the center is ", center, ", but it must be ",
                                                TRIANGLE_UTILS_CENTROID, " (centroid) or ",
                                                TRIANGLE_UTILS_CIRCUMCENTER, " (circumcenter)"));
}

} // namespace

int triangle_utils_mesh_triangle_grid(const TriangleUtilsMesh * mesh, int center,
                                      TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            check_pointer(mesh, "mesh");
            const auto at = center_of(center);
            auto result = std::make_unique<TriangleUtilsGrid>();
            result->grid = triangle_utils::triangle_grid(mesh->mesh, at);
            *grid = result.release();
        });
}

int triangle_utils_mesh_hybrid_grid(const TriangleUtilsMesh * mesh, int vertex_count,
                                    const int * vertices, int center, TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            check_pointer(mesh, "mesh");
            check_count(vertex_count, "vertex");
            if (vertex_count > 0) check_pointer(vertices, "vertex");
            const auto at = center_of(center);
            auto result = std::make_unique<TriangleUtilsGrid>();
            result->grid = triangle_utils::hybrid_grid(
                mesh->mesh, std::vector<int>(vertices, vertices + vertex_count), at);
            *grid = result.release();
        });
}

int triangle_utils_mesh_feature_vertices(const TriangleUtilsMesh * mesh, int marker_count,
                                         const int * markers, double distance, int vertex_count,
                                         int * is_feature)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(marker_count, "marker");
            if (marker_count > 0) check_pointer(markers, "marker");
            check_matches(vertex_count, mesh->mesh.vertices.size(), "vertex");
            if (vertex_count > 0) check_pointer(is_feature, "feature");
            const auto found = triangle_utils::feature_vertices(
                mesh->mesh, std::vector<int>(markers, markers + marker_count), distance);
            std::fill(is_feature, is_feature + vertex_count, 0);
            for (const int vertex : found) is_feature[vertex] = 1;
        });
}

void triangle_utils_grid_free(TriangleUtilsGrid * grid)
{
    delete grid;
}

namespace
{

std::size_t corner_total(const triangle_utils::Grid & grid)
{
    std::size_t total = 0;
    for (const auto & cell : grid.cells) total += cell.size();
    return total;
}

} // namespace

int triangle_utils_grid_counts(const TriangleUtilsGrid * grid, int * vertex_count, int * cell_count,
                               int * corner_count)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(vertex_count, "vertex count");
            check_pointer(cell_count, "cell count");
            check_pointer(corner_count, "corner count");
            // a grid's counts are bounded by its mesh's, which fit an int
            *vertex_count = static_cast<int>(grid->grid.vertices.size());
            *cell_count = static_cast<int>(grid->grid.cells.size());
            *corner_count = static_cast<int>(corner_total(grid->grid));
        });
}

int triangle_utils_grid_vertices(const TriangleUtilsGrid * grid, int vertex_count,
                                 double * vertex_xy)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(vertex_count, grid->grid.vertices.size(), "vertex", "grid");
            if (vertex_count > 0) check_pointer(vertex_xy, "vertex coordinate");
            put_points(grid->grid.vertices, vertex_xy);
        });
}

int triangle_utils_grid_cells(const TriangleUtilsGrid * grid, int cell_count, int * corner_offsets,
                              int corner_count, int * corners)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            check_matches(corner_count, corner_total(grid->grid), "corner", "grid");
            check_pointer(corner_offsets, "corner offset");
            if (corner_count > 0) check_pointer(corners, "corner");
            int offset = 0;
            for (std::size_t cell = 0; cell < grid->grid.cells.size(); cell++)
            {
                corner_offsets[cell] = offset;
                for (const int corner : grid->grid.cells[cell]) corners[offset++] = corner;
            }
            corner_offsets[cell_count] = offset;
        });
}

int triangle_utils_grid_centers(const TriangleUtilsGrid * grid, int cell_count, double * center_xy)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(center_xy, "center coordinate");
            put_points(grid->grid.centers, center_xy);
        });
}

int triangle_utils_grid_sources(const TriangleUtilsGrid * grid, int cell_count, int * sources)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(sources, "source");
            std::copy(grid->grid.sources.begin(), grid->grid.sources.end(), sources);
        });
}

int triangle_utils_grid_around_vertex(const TriangleUtilsGrid * grid, int cell_count,
                                      int * around_vertex)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(around_vertex, "around-vertex");
            const auto & around = grid->grid.around_vertex;
            if (around.empty())
                std::fill(around_vertex, around_vertex + cell_count, 0);
            else
                std::copy(around.begin(), around.end(), around_vertex);
        });
}

int triangle_utils_grid_attribute_count(const TriangleUtilsGrid * grid, int * attribute_count)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(attribute_count, "attribute count");
            *attribute_count = grid->grid.attribute_count;
        });
}

int triangle_utils_grid_attributes(const TriangleUtilsGrid * grid, int value_count,
                                   double * attributes)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            put_values(grid->grid.attributes, value_count, attributes, "attribute value",
                       "attribute", "grid");
        });
}

int triangle_utils_grid_create(int vertex_count, const double * vertex_xy, int cell_count,
                               const int * corner_offsets, int corner_count, const int * corners,
                               const double * center_xy, TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            const auto vertices = copy_points(vertex_count, vertex_xy);
            check_count(cell_count, "cell");
            check_count(corner_count, "corner");
            check_pointer(corner_offsets, "corner offset");
            if (corner_count > 0) check_pointer(corners, "corner");
            if (corner_offsets[0] != 0 || corner_offsets[cell_count] != corner_count)
                throw ArgumentError(triangle_utils::message(
                    "the corner offsets run from ", corner_offsets[0], " to ",
                    corner_offsets[cell_count], ", but they must run from 0 to the corner count, ",
                    corner_count));
            // every offset before any is used
            for (std::size_t cell = 0; cell < static_cast<std::size_t>(cell_count); cell++)
                if (corner_offsets[cell + 1] < corner_offsets[cell])
                    throw ArgumentError(
                        triangle_utils::message("the corner offsets decrease at cell ", cell));
            auto created = std::make_unique<TriangleUtilsGrid>();
            created->grid.vertices = vertices;
            for (std::size_t cell = 0; cell < static_cast<std::size_t>(cell_count); cell++)
                created->grid.cells.emplace_back(corners + corner_offsets[cell],
                                                 corners + corner_offsets[cell + 1]);
            created->grid.centers = copy_points(cell_count, center_xy);
            created->grid.sources.assign(static_cast<std::size_t>(cell_count), -1);
            triangle_utils::check_grid(created->grid);
            // clockwise, as the library's grids and DISV list cells
            for (auto & cell : created->grid.cells)
            {
                double twice_area = 0.0;
                const triangle_utils::Point & origin = vertices[cell[0]];
                for (std::size_t k = 1; k + 1 < cell.size(); k++)
                {
                    const triangle_utils::Point & a = vertices[cell[k]];
                    const triangle_utils::Point & b = vertices[cell[k + 1]];
                    twice_area +=
                        (a.x - origin.x) * (b.y - origin.y) - (b.x - origin.x) * (a.y - origin.y);
                }
                if (twice_area > 0.0) std::reverse(cell.begin(), cell.end());
            }
            *grid = created.release();
        });
}

namespace
{

// Write a file at a UTF-8 path through path.partial, then rename it.
template <typename F> void write_file(const char * path, F && write)
{
    std::filesystem::path target;
    std::filesystem::path partial;
    try
    {
        // UTF-8, as Python's fsencode gives it on Windows
        const std::string_view bytes(path);
        target = std::filesystem::path(std::u8string(bytes.begin(), bytes.end()));
        partial = target;
        partial += ".partial";
    }
    catch (const std::exception &)
    {
        throw triangle_utils::Error(triangle_utils::message("the path ", path, " is not valid"));
    }
    // a large buffer, since a file can be tens of gigabytes
    std::vector<char> buffer(1 << 20);
    std::ofstream output;
    output.rdbuf()->pubsetbuf(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    output.open(partial, std::ios::binary);
    // not removed, since this call did not create it
    if (!output)
        throw triangle_utils::Error(
            triangle_utils::message("the file ", path, ".partial could not be opened"));
    try
    {
        write(output);
        output.close();
        if (!output)
            throw triangle_utils::Error(
                triangle_utils::message("the file ", path, ".partial could not be written"));
        std::error_code renamed;
        std::filesystem::rename(partial, target, renamed);
        if (renamed)
            throw triangle_utils::Error(triangle_utils::message("the file ", path,
                                                                ".partial could not be renamed to ",
                                                                path, ": ", renamed.message()));
    }
    catch (...)
    {
        output.close();
        std::error_code ignored;
        std::filesystem::remove(partial, ignored);
        throw;
    }
}

// Named values for each of cell_count cells.
triangle_utils::CellValues cell_values(int value_count, const char * const * names, int values_size,
                                       const double * values, std::size_t cell_count)
{
    if (value_count < 0)
        throw ArgumentError(
            triangle_utils::message("the value count is ", value_count, ", not at least 0"));
    check_matches(values_size, static_cast<std::size_t>(value_count) * cell_count, "value",
                  "cells");
    triangle_utils::CellValues result;
    if (value_count == 0) return result;
    check_pointer(names, "names");
    if (values_size > 0) check_pointer(values, "values");
    for (int k = 0; k < value_count; k++)
    {
        check_pointer(names[k], "name");
        result.names.emplace_back(names[k]);
        result.values.emplace_back(values + k * cell_count, values + (k + 1) * cell_count);
    }
    return result;
}

} // namespace

int triangle_utils_grid_write_geojson(const TriangleUtilsGrid * grid, const char * path,
                                      int value_count, const char * const * names, int values_size,
                                      const double * values)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(path, "path");
            const auto named =
                cell_values(value_count, names, values_size, values, grid->grid.cells.size());
            write_file(path, [&](std::ostream & output)
                       { triangle_utils::write_geojson(output, grid->grid, named); });
        });
}

int triangle_utils_write_vtk(const char * path, int vertex_count, const double * vertex_xy,
                             int cell_count, const int * corner_offsets, int corner_count,
                             const int * corners, const double * top, const double * bottom,
                             int value_count, const char * const * names, int values_size,
                             const double * values)
{
    return call(
        [&]
        {
            check_pointer(path, "path");
            if (vertex_count < 0 || cell_count < 0 || corner_count < 0)
                throw ArgumentError("a count is negative");
            if (vertex_count > 0) check_pointer(vertex_xy, "vertex");
            check_pointer(corner_offsets, "corner offset");
            if (corner_count > 0) check_pointer(corners, "corner");
            if (cell_count > 0)
            {
                check_pointer(top, "top");
                check_pointer(bottom, "bottom");
            }
            triangle_utils::Prisms prisms;
            for (int v = 0; v < vertex_count; v++)
                prisms.vertices.push_back({vertex_xy[2 * v], vertex_xy[2 * v + 1]});
            if (corner_offsets[0] != 0 || corner_offsets[cell_count] != corner_count)
                throw ArgumentError("the corner offsets do not span the corners");
            // every offset before any is used
            for (int cell = 0; cell < cell_count; cell++)
                if (corner_offsets[cell + 1] < corner_offsets[cell])
                    throw ArgumentError("the corner offsets decrease");
            for (int cell = 0; cell < cell_count; cell++)
                prisms.polygons.emplace_back(corners + corner_offsets[cell],
                                             corners + corner_offsets[cell + 1]);
            prisms.top.assign(top, top + cell_count);
            prisms.bottom.assign(bottom, bottom + cell_count);
            const auto named = cell_values(value_count, names, values_size, values,
                                           static_cast<std::size_t>(cell_count));
            write_file(path, [&](std::ostream & output)
                       { triangle_utils::write_vtu(output, prisms, named); });
        });
}

int triangle_utils_grid_write_disv(const TriangleUtilsGrid * grid, const char * path,
                                   int layer_count, const double * top, const double * bottoms,
                                   const int * idomain)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(path, "path");
            check_pointer(top, "top");
            check_pointer(bottoms, "bottoms");
            if (layer_count < 1)
                throw ArgumentError(triangle_utils::message("the layer count is ", layer_count,
                                                            ", but it must be at least 1"));
            const std::size_t cell_count = grid->grid.cells.size();
            const std::size_t value_count = static_cast<std::size_t>(layer_count) * cell_count;
            write_file(path,
                       [&](std::ostream & output)
                       {
                           triangle_utils::write_disv(
                               output, grid->grid, layer_count, {top, cell_count},
                               {bottoms, value_count},
                               idomain ? std::span<const int>(idomain, value_count)
                                       : std::span<const int>());
                       });
        });
}

namespace
{

// Store cell pairs in a new handle.
TriangleUtilsCellPairs * store_pairs(std::vector<triangle_utils::CellPair> cell_pairs)
{
    auto stored = std::make_unique<TriangleUtilsCellPairs>();
    stored->cell_pairs = std::move(cell_pairs);
    return stored.release();
}

// Store cell lengths in a new handle.
TriangleUtilsCellLengths * store(std::vector<triangle_utils::CellLength> cell_lengths)
{
    auto stored = std::make_unique<TriangleUtilsCellLengths>();
    stored->cell_lengths = std::move(cell_lengths);
    return stored.release();
}

} // namespace

int triangle_utils_grid_line_cells(const TriangleUtilsGrid * grid, int point_count,
                                   const double * point_xy,
                                   TriangleUtilsCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            *cell_lengths = store(
                triangle_utils::cells_along_line(grid->grid, copy_points(point_count, point_xy)));
        });
}

int triangle_utils_grid_segment_cells(const TriangleUtilsGrid * grid,
                                      const TriangleUtilsMesh * mesh, int marker,
                                      TriangleUtilsCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            check_pointer(mesh, "mesh");
            *cell_lengths =
                store(triangle_utils::cells_on_segments(grid->grid, mesh->mesh, marker));
        });
}

int triangle_utils_grid_line_cells_sides(const TriangleUtilsGrid * grid, int point_count,
                                         const double * point_xy, int both_sides,
                                         TriangleUtilsCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            *cell_lengths = store(triangle_utils::cells_along_line(
                grid->grid, copy_points(point_count, point_xy), both_sides != 0));
        });
}

int triangle_utils_grid_segment_cells_sides(const TriangleUtilsGrid * grid,
                                            const TriangleUtilsMesh * mesh, int marker,
                                            int both_sides,
                                            TriangleUtilsCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            check_pointer(mesh, "mesh");
            *cell_lengths = store(
                triangle_utils::cells_on_segments(grid->grid, mesh->mesh, marker, both_sides != 0));
        });
}

int triangle_utils_grid_barrier_pairs(const TriangleUtilsGrid * grid, int point_count,
                                      const double * point_xy, TriangleUtilsCellPairs ** cell_pairs)
{
    return call(
        [&]
        {
            check_pointer(cell_pairs, "cell pairs");
            *cell_pairs = nullptr;
            check_pointer(grid, "grid");
            const auto line = copy_points(point_count, point_xy);
            *cell_pairs = store_pairs(triangle_utils::barrier_pairs(
                grid->grid, triangle_utils::connect_cells(grid->grid), line));
        });
}

void triangle_utils_cell_pairs_free(TriangleUtilsCellPairs * cell_pairs)
{
    delete cell_pairs;
}

int triangle_utils_cell_pairs_count(const TriangleUtilsCellPairs * cell_pairs, int * count)
{
    return call(
        [&]
        {
            check_pointer(cell_pairs, "cell pairs");
            check_pointer(count, "count");
            // bounded by the grid's connections, which fit an int
            *count = static_cast<int>(cell_pairs->cell_pairs.size());
        });
}

int triangle_utils_cell_pairs(const TriangleUtilsCellPairs * cell_pairs, int count, int * left,
                              int * right, double * starts)
{
    return call(
        [&]
        {
            check_pointer(cell_pairs, "cell pairs");
            check_matches(count, cell_pairs->cell_pairs.size(), "cell pair", "result");
            if (count > 0)
            {
                check_pointer(left, "left cell");
                check_pointer(right, "right cell");
                check_pointer(starts, "start");
            }
            for (std::size_t i = 0; i < cell_pairs->cell_pairs.size(); i++)
            {
                left[i] = cell_pairs->cell_pairs[i].left;
                right[i] = cell_pairs->cell_pairs[i].right;
                starts[i] = cell_pairs->cell_pairs[i].start;
            }
        });
}

void triangle_utils_cell_lengths_free(TriangleUtilsCellLengths * cell_lengths)
{
    delete cell_lengths;
}

int triangle_utils_cell_lengths_count(const TriangleUtilsCellLengths * cell_lengths, int * count)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            check_pointer(count, "count");
            // bounded by the grid's cells and the line's points, which fit an int
            *count = static_cast<int>(cell_lengths->cell_lengths.size());
        });
}

int triangle_utils_cell_lengths(const TriangleUtilsCellLengths * cell_lengths, int count,
                                int * cells, double * starts, double * lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            check_matches(count, cell_lengths->cell_lengths.size(), "cell length", "result");
            if (count > 0)
            {
                check_pointer(cells, "cell");
                check_pointer(starts, "start");
                check_pointer(lengths, "length");
            }
            for (std::size_t i = 0; i < cell_lengths->cell_lengths.size(); i++)
            {
                cells[i] = cell_lengths->cell_lengths[i].cell;
                starts[i] = cell_lengths->cell_lengths[i].start;
                lengths[i] = cell_lengths->cell_lengths[i].length;
            }
        });
}

int triangle_utils_cell_lengths_shared(const TriangleUtilsCellLengths * cell_lengths, int count,
                                       int * shared)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            check_matches(count, cell_lengths->cell_lengths.size(), "cell length", "result");
            if (count > 0) check_pointer(shared, "shared");
            for (std::size_t i = 0; i < cell_lengths->cell_lengths.size(); i++)
                shared[i] = cell_lengths->cell_lengths[i].shared ? 1 : 0;
        });
}

int triangle_utils_grid_point_cells(const TriangleUtilsGrid * grid, int point_count,
                                    const double * point_xy, int * cells)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            const auto points = copy_points(point_count, point_xy);
            if (point_count > 0) check_pointer(cells, "cell");
            const auto found = triangle_utils::cells_at_points(grid->grid, points);
            std::copy(found.begin(), found.end(), cells);
        });
}

int triangle_utils_grid_connections(const TriangleUtilsGrid * grid,
                                    TriangleUtilsConnections ** connections)
{
    return call(
        [&]
        {
            check_pointer(connections, "connections");
            *connections = nullptr;
            check_pointer(grid, "grid");
            auto stored = std::make_unique<TriangleUtilsConnections>();
            stored->connections = triangle_utils::connect_cells(grid->grid);
            *connections = stored.release();
        });
}

void triangle_utils_connections_free(TriangleUtilsConnections * connections)
{
    delete connections;
}

int triangle_utils_connections_count(const TriangleUtilsConnections * connections, int * cell_count,
                                     int * connection_count)
{
    return call(
        [&]
        {
            check_pointer(connections, "connections");
            check_pointer(cell_count, "cell count");
            check_pointer(connection_count, "connection count");
            // bounded by the grid's corners, which fit an int
            *cell_count = static_cast<int>(connections->connections.offsets.size() - 1);
            *connection_count = static_cast<int>(connections->connections.cells.size());
        });
}

int triangle_utils_connections(const TriangleUtilsConnections * connections, int cell_count,
                               int * offsets, int connection_count, int * cells, double * distances,
                               double * widths, double * angles)
{
    return call(
        [&]
        {
            check_pointer(connections, "connections");
            const auto & c = connections->connections;
            check_matches(cell_count, c.offsets.size() - 1, "cell", "result");
            check_matches(connection_count, c.cells.size(), "connection", "result");
            check_pointer(offsets, "offset");
            if (connection_count > 0)
            {
                check_pointer(cells, "cell");
                check_pointer(distances, "distance");
                check_pointer(widths, "width");
                check_pointer(angles, "angle");
            }
            std::copy(c.offsets.begin(), c.offsets.end(), offsets);
            std::copy(c.cells.begin(), c.cells.end(), cells);
            std::copy(c.distances.begin(), c.distances.end(), distances);
            std::copy(c.widths.begin(), c.widths.end(), widths);
            std::copy(c.angles.begin(), c.angles.end(), angles);
        });
}

int triangle_utils_grid_quality(const TriangleUtilsGrid * grid, int cell_count,
                                double * smallest_angles, double * areas, int connection_count,
                                double * area_ratios, double * nonorthogonal_angles,
                                double * face_offsets, int * missed_faces)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(missed_faces, "missed face count");
            const auto quality = triangle_utils::grid_quality(grid->grid);
            check_matches(cell_count, quality.areas.size(), "cell", "grid");
            check_matches(connection_count, quality.area_ratios.size(), "connection", "grid");
            if (cell_count > 0)
            {
                check_pointer(smallest_angles, "smallest angle");
                check_pointer(areas, "area");
            }
            if (connection_count > 0)
            {
                check_pointer(area_ratios, "area ratio");
                check_pointer(nonorthogonal_angles, "nonorthogonal angle");
                check_pointer(face_offsets, "face offset");
            }
            std::copy(quality.smallest_angles.begin(), quality.smallest_angles.end(),
                      smallest_angles);
            std::copy(quality.areas.begin(), quality.areas.end(), areas);
            std::copy(quality.area_ratios.begin(), quality.area_ratios.end(), area_ratios);
            std::copy(quality.nonorthogonal_angles.begin(), quality.nonorthogonal_angles.end(),
                      nonorthogonal_angles);
            std::copy(quality.face_offsets.begin(), quality.face_offsets.end(), face_offsets);
            *missed_faces = quality.missed_faces;
        });
}

int triangle_utils_grid_vertex_values(const TriangleUtilsGrid * grid,
                                      const TriangleUtilsMesh * mesh, int vertex_count,
                                      const double * vertex_values, int cell_count,
                                      double * cell_values)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(mesh, "mesh");
            check_matches(vertex_count, mesh->mesh.vertices.size(), "vertex");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (vertex_count > 0) check_pointer(vertex_values, "vertex value");
            if (cell_count > 0) check_pointer(cell_values, "cell value");
            const auto values = triangle_utils::values_at_centers(
                grid->grid, mesh->mesh,
                std::vector<double>(vertex_values, vertex_values + vertex_count));
            std::copy(values.begin(), values.end(), cell_values);
        });
}

int triangle_utils_grid_layers(const TriangleUtilsGrid * grid, int layer_count, int cell_count,
                               const double * top, const double * bottoms, const int * idomain,
                               double minimum_thickness, TriangleUtilsLayers ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (layer_count < 1)
                throw ArgumentError(
                    triangle_utils::message("the layer count is ", layer_count, ", not positive"));
            // before the copies, which read layer_count * cell_count values
            if (cell_count > 0 && layer_count > std::numeric_limits<int>::max() / cell_count)
                throw ArgumentError(triangle_utils::message(layer_count, " layers of ", cell_count,
                                                            " cells are too many"));
            const std::size_t cells = static_cast<std::size_t>(cell_count);
            const std::size_t values = static_cast<std::size_t>(layer_count) * cells;
            if (cells > 0)
            {
                check_pointer(top, "top");
                check_pointer(bottoms, "bottom");
            }
            std::vector<int> domain;
            if (idomain != nullptr) domain.assign(idomain, idomain + values);
            auto stored = std::make_unique<TriangleUtilsLayers>();
            stored->layers = triangle_utils::layer_grid(
                grid->grid, layer_count, std::vector<double>(top, top + cells),
                std::vector<double>(bottoms, bottoms + values), domain, minimum_thickness);
            stored->grid = grid->grid;
            *layers = stored.release();
        });
}

namespace
{

// The connections of the layers' grid, connected on the first call.
const triangle_utils::Connections & layers_connections(const TriangleUtilsLayers * layers)
{
    if (!layers->connections)
    {
        try
        {
            layers->connections = triangle_utils::connect_cells(layers->grid);
        }
        catch (const triangle_utils::Error & error)
        {
            throw triangle_utils::Error(
                triangle_utils::message("the layers' connections: ", error.what()));
        }
    }
    return *layers->connections;
}

// The DISU data of layers, connected on the first call.
const triangle_utils::Disu & layers_disu(const TriangleUtilsLayers * layers)
{
    if (!layers->disu)
        layers->disu =
            triangle_utils::layer_disu(layers->grid, layers_connections(layers), layers->layers);
    return *layers->disu;
}

// The ghost nodes of layers, found on the first call.
const triangle_utils::GhostNodes & layers_ghost_nodes(const TriangleUtilsLayers * layers)
{
    if (!layers->ghost_nodes)
        layers->ghost_nodes = triangle_utils::layer_ghost_nodes(
            layers->grid, layers_connections(layers), layers->layers);
    return *layers->ghost_nodes;
}

} // namespace

namespace
{

// Copy a DISU grid's nodes out.
void put_disu_nodes(const triangle_utils::Disu & d, int node_count, int * cells, double * top,
                    double * bottom, double * area)
{
    check_matches(node_count, d.cells.size(), "node", "layers");
    if (node_count > 0)
    {
        check_pointer(cells, "cell");
        check_pointer(top, "top");
        check_pointer(bottom, "bottom");
        check_pointer(area, "area");
    }
    std::copy(d.cells.begin(), d.cells.end(), cells);
    std::copy(d.top.begin(), d.top.end(), top);
    std::copy(d.bottom.begin(), d.bottom.end(), bottom);
    std::copy(d.area.begin(), d.area.end(), area);
}

// Copy a DISU grid's connections out.
void put_disu_connections(const triangle_utils::Disu & d, int node_count, int * offsets,
                          int connection_count, int * nodes, int * directions, double * distances,
                          double * widths, double * angles)
{
    check_matches(node_count, d.cells.size(), "node", "layers");
    check_matches(connection_count, d.nodes.size(), "connection", "layers");
    check_pointer(offsets, "offset");
    if (connection_count > 0)
    {
        check_pointer(nodes, "node");
        check_pointer(directions, "direction");
        check_pointer(distances, "distance");
        check_pointer(widths, "width");
        check_pointer(angles, "angle");
    }
    std::copy(d.offsets.begin(), d.offsets.end(), offsets);
    std::copy(d.nodes.begin(), d.nodes.end(), nodes);
    std::copy(d.directions.begin(), d.directions.end(), directions);
    std::copy(d.distances.begin(), d.distances.end(), distances);
    std::copy(d.widths.begin(), d.widths.end(), widths);
    std::copy(d.angles.begin(), d.angles.end(), angles);
}

// Copy the count of ghost nodes, and of those left out, out.
void put_ghost_node_count(const triangle_utils::GhostNodes & g, int * ghost_node_count,
                          int * left_out)
{
    if (g.nodes.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw triangle_utils::Error(
            triangle_utils::message(g.nodes.size(), " ghost nodes are too many"));
    *ghost_node_count = static_cast<int>(g.nodes.size());
    *left_out = g.left_out;
}

// Copy the ghost nodes out.
void put_ghost_nodes(const triangle_utils::GhostNodes & g, int ghost_node_count, int * cells,
                     double * weights)
{
    check_matches(ghost_node_count, g.nodes.size(), "ghost node", "layers");
    if (ghost_node_count > 0)
    {
        check_pointer(cells, "cell");
        check_pointer(weights, "weight");
    }
    for (std::size_t i = 0; i < g.nodes.size(); i++)
    {
        const auto & node = g.nodes[i];
        cells[4 * i] = node.cell;
        cells[4 * i + 1] = node.other;
        cells[4 * i + 2] = node.contributors[0];
        cells[4 * i + 3] = node.contributors[1];
        weights[2 * i] = node.weights[0];
        weights[2 * i + 1] = node.weights[1];
    }
}

} // namespace

void triangle_utils_layers_free(TriangleUtilsLayers * layers)
{
    delete layers;
}

int triangle_utils_layers_with_elevations(const TriangleUtilsLayers * layers, int cell_count,
                                          const double * top, int value_count,
                                          const double * bottoms, TriangleUtilsLayers ** result)
{
    return call(
        [&]
        {
            check_pointer(result, "result");
            *result = nullptr;
            check_pointer(layers, "layers");
            check_matches(cell_count, layers->grid.cells.size(), "cell", "layers");
            check_matches(value_count, layers->layers.bottoms.size(), "bottom value", "layers");
            if (cell_count > 0) check_pointer(top, "top");
            if (value_count > 0) check_pointer(bottoms, "bottom");
            auto stored = std::make_unique<TriangleUtilsLayers>();
            stored->grid = layers->grid;
            stored->connections = layers->connections;
            stored->layers = triangle_utils::layers_with_elevations(
                layers->grid, layers->layers, std::vector<double>(top, top + cell_count),
                std::vector<double>(bottoms, bottoms + value_count));
            *result = stored.release();
        });
}

int triangle_utils_layers_idomain(const TriangleUtilsLayers * layers, int value_count,
                                  int * idomain)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.idomain, value_count, idomain, "idomain value", "idomain",
                       "layers");
        });
}

int triangle_utils_layers_bottoms(const TriangleUtilsLayers * layers, int value_count,
                                  double * bottoms)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.bottoms, value_count, bottoms, "bottom value", "bottom",
                       "layers");
        });
}

int triangle_utils_layers_disu_count(const TriangleUtilsLayers * layers, int * node_count,
                                     int * connection_count)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_pointer(node_count, "node count");
            check_pointer(connection_count, "connection count");
            // layer_grid and layer_disu limit both to what an int holds
            const auto & d = layers_disu(layers);
            *node_count = static_cast<int>(d.cells.size());
            *connection_count = static_cast<int>(d.nodes.size());
        });
}

int triangle_utils_layers_disu_nodes(const TriangleUtilsLayers * layers, int node_count,
                                     int * cells, double * top, double * bottom, double * area)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_nodes(layers_disu(layers), node_count, cells, top, bottom, area);
        });
}

int triangle_utils_layers_cell_nodes(const TriangleUtilsLayers * layers, int value_count,
                                     int * nodes)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            const auto & idomain = layers->layers.idomain;
            check_matches(value_count, idomain.size(), "cell", "layers");
            if (value_count > 0) check_pointer(nodes, "node");
            // nodes are the active cells, numbered layer by layer
            int node = 0;
            for (std::size_t cell = 0; cell < idomain.size(); cell++)
                nodes[cell] = idomain[cell] > 0 ? node++ : -1;
        });
}

int triangle_utils_layers_point_cells(const TriangleUtilsLayers * layers, int point_count,
                                      const double * point_xyz, int * cells)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            const auto points = copy_points3(point_count, point_xyz);
            if (point_count > 0) check_pointer(cells, "cell");
            const auto found =
                triangle_utils::layer_cells_at_points(layers->grid, layers->layers, points);
            std::copy(found.begin(), found.end(), cells);
        });
}

int triangle_utils_layers_line_cells(const TriangleUtilsLayers * layers, int point_count,
                                     const double * point_xyz,
                                     TriangleUtilsCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(layers, "layers");
            *cell_lengths = store(triangle_utils::layer_cells_along_line(
                layers->grid, layers->layers, copy_points3(point_count, point_xyz)));
        });
}

int triangle_utils_layers_barrier_pairs(const TriangleUtilsLayers * layers, int point_count,
                                        const double * point_xy,
                                        TriangleUtilsCellPairs ** cell_pairs)
{
    return call(
        [&]
        {
            check_pointer(cell_pairs, "cell pairs");
            *cell_pairs = nullptr;
            check_pointer(layers, "layers");
            const auto line = copy_points(point_count, point_xy);
            *cell_pairs = store_pairs(triangle_utils::layer_barrier_pairs(
                layers->grid, layers_connections(layers), layers->layers, line));
        });
}

int triangle_utils_layers_disu_connections(const TriangleUtilsLayers * layers, int node_count,
                                           int * offsets, int connection_count, int * nodes,
                                           int * directions, double * distances, double * widths,
                                           double * angles)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_connections(layers_disu(layers), node_count, offsets, connection_count, nodes,
                                 directions, distances, widths, angles);
        });
}

int triangle_utils_layers_ghost_node_count(const TriangleUtilsLayers * layers,
                                           int * ghost_node_count, int * left_out)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_pointer(ghost_node_count, "ghost node count");
            check_pointer(left_out, "left-out count");
            put_ghost_node_count(layers_ghost_nodes(layers), ghost_node_count, left_out);
        });
}

int triangle_utils_layers_ghost_nodes(const TriangleUtilsLayers * layers, int ghost_node_count,
                                      int * cells, double * weights)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_ghost_nodes(layers_ghost_nodes(layers), ghost_node_count, cells, weights);
        });
}

int triangle_utils_has_metis(void)
{
    return triangle_utils::has_metis() ? 1 : 0;
}

int triangle_utils_layers_balanced_submodels(const TriangleUtilsLayers * layers, int model_count,
                                             int cell_count, int * models)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_matches(cell_count, layers->grid.cells.size(), "cell", "layers");
            if (cell_count > 0) check_pointer(models, "submodel");
            const auto found = triangle_utils::balanced_submodels(layers_connections(layers),
                                                                  layers->layers, model_count);
            std::copy(found.begin(), found.end(), models);
        });
}

int triangle_utils_layers_split(const TriangleUtilsLayers * layers, int cell_count,
                                const int * models, TriangleUtilsSubmodels ** submodels)
{
    return call(
        [&]
        {
            check_pointer(submodels, "submodels");
            *submodels = nullptr;
            check_pointer(layers, "layers");
            check_matches(cell_count, layers->grid.cells.size(), "cell", "layers");
            if (cell_count > 0) check_pointer(models, "submodel");
            auto stored = std::make_unique<TriangleUtilsSubmodels>();
            stored->submodels = triangle_utils::split_layers(
                layers->grid, layers_connections(layers), layers->layers,
                std::vector<int>(models, models + cell_count));
            *submodels = stored.release();
        });
}

int triangle_utils_grid_cell_polygons(const TriangleUtilsGrid * grid, int polygon_count,
                                      const int * polygon_offsets, const double * polygon_xy,
                                      int cell_count, int * polygons)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(polygons, "polygons");
            const auto chains = copy_chains(polygon_count, polygon_offsets, polygon_xy, "polygon");
            const auto found = triangle_utils::cell_polygons(grid->grid, chains);
            std::copy(found.begin(), found.end(), polygons);
        });
}

void triangle_utils_submodels_free(TriangleUtilsSubmodels * submodels)
{
    delete submodels;
}

namespace
{

// The submodel numbered model, checked.
const triangle_utils::Submodel & submodel(const TriangleUtilsSubmodels * submodels, int model)
{
    check_pointer(submodels, "submodels");
    const auto & models = submodels->submodels.models;
    if (model < 0 || static_cast<std::size_t>(model) >= models.size())
        throw ArgumentError(
            triangle_utils::message("submodel ", model, " is not one of the ", models.size()));
    return models[model];
}

// The exchange numbered exchange, checked.
const triangle_utils::Exchange & exchange_of(const TriangleUtilsSubmodels * submodels, int exchange)
{
    check_pointer(submodels, "submodels");
    const auto & exchanges = submodels->submodels.exchanges;
    if (exchange < 0 || static_cast<std::size_t>(exchange) >= exchanges.size())
        throw ArgumentError(triangle_utils::message("exchange ", exchange, " is not one of the ",
                                                    exchanges.size()));
    return exchanges[exchange];
}

} // namespace

int triangle_utils_submodels_count(const TriangleUtilsSubmodels * submodels, int * model_count,
                                   int * exchange_count)
{
    return call(
        [&]
        {
            check_pointer(submodels, "submodels");
            check_pointer(model_count, "submodel count");
            check_pointer(exchange_count, "exchange count");
            *model_count = static_cast<int>(submodels->submodels.models.size());
            *exchange_count = static_cast<int>(submodels->submodels.exchanges.size());
        });
}

int triangle_utils_submodels_layers(const TriangleUtilsSubmodels * submodels, int model,
                                    TriangleUtilsLayers ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            const auto & part = submodel(submodels, model);
            auto stored = std::make_unique<TriangleUtilsLayers>();
            stored->grid = part.grid;
            stored->layers = part.layers;
            stored->connections = part.connections;
            stored->disu = part.disu;
            *layers = stored.release();
        });
}

int triangle_utils_submodels_grid(const TriangleUtilsSubmodels * submodels, int model,
                                  TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            const auto & part = submodel(submodels, model);
            auto stored = std::make_unique<TriangleUtilsGrid>();
            stored->grid = part.grid;
            *grid = stored.release();
        });
}

int triangle_utils_submodels_cells(const TriangleUtilsSubmodels * submodels, int model,
                                   int * cell_count, int * cells)
{
    return call(
        [&]
        {
            const auto & part = submodel(submodels, model);
            check_pointer(cell_count, "cell count");
            *cell_count = static_cast<int>(part.cells.size());
            if (cells != nullptr) std::copy(part.cells.begin(), part.cells.end(), cells);
        });
}

int triangle_utils_submodels_exchange_count(const TriangleUtilsSubmodels * submodels, int exchange,
                                            int * first, int * second, int * count)
{
    return call(
        [&]
        {
            const auto & e = exchange_of(submodels, exchange);
            check_pointer(first, "first submodel");
            check_pointer(second, "second submodel");
            check_pointer(count, "connection count");
            *first = e.first;
            *second = e.second;
            *count = static_cast<int>(e.cells1.size());
        });
}

int triangle_utils_submodels_exchange_ghost_nodes(const TriangleUtilsSubmodels * submodels,
                                                  int exchange, int count, int * cells,
                                                  double * weights, int * left_out)
{
    return call(
        [&]
        {
            const auto & e = exchange_of(submodels, exchange);
            check_matches(count, e.ghost_cells.size(), "connection", "exchange");
            check_pointer(left_out, "left-out count");
            if (count > 0)
            {
                check_pointer(cells, "contributing cell");
                check_pointer(weights, "weight");
            }
            for (std::size_t i = 0; i < e.ghost_cells.size(); i++)
                for (std::size_t k = 0; k < 2; k++)
                {
                    cells[2 * i + k] = e.ghost_cells[i][k];
                    weights[2 * i + k] = e.ghost_weights[i][k];
                }
            *left_out = e.ghost_left_out;
        });
}

int triangle_utils_submodels_exchange(const TriangleUtilsSubmodels * submodels, int exchange,
                                      int count, int * cells1, int * cells2, int * nodes1,
                                      int * nodes2, double * distances1, double * distances2,
                                      double * widths, double * angles)
{
    return call(
        [&]
        {
            const auto & e = exchange_of(submodels, exchange);
            check_matches(count, e.cells1.size(), "connection", "exchange");
            if (count > 0)
            {
                check_pointer(cells1, "first cell");
                check_pointer(cells2, "second cell");
                check_pointer(nodes1, "first node");
                check_pointer(nodes2, "second node");
                check_pointer(distances1, "first distance");
                check_pointer(distances2, "second distance");
                check_pointer(widths, "width");
                check_pointer(angles, "angle");
            }
            std::copy(e.cells1.begin(), e.cells1.end(), cells1);
            std::copy(e.cells2.begin(), e.cells2.end(), cells2);
            std::copy(e.nodes1.begin(), e.nodes1.end(), nodes1);
            std::copy(e.nodes2.begin(), e.nodes2.end(), nodes2);
            std::copy(e.distances1.begin(), e.distances1.end(), distances1);
            std::copy(e.distances2.begin(), e.distances2.end(), distances2);
            std::copy(e.widths.begin(), e.widths.end(), widths);
            std::copy(e.angles.begin(), e.angles.end(), angles);
        });
}

int triangle_utils_grid_structured(int column_count, const double * delr, int row_count,
                                   const double * delc, double x_origin, double y_origin, int parts,
                                   TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(triangle_utils::message("the column and row counts are ",
                                                            column_count, " and ", row_count,
                                                            ", but each must be at least 1"));
            check_pointer(delr, "column width");
            check_pointer(delc, "row width");
            if (parts != 1 && parts != 2 && parts != 4)
                throw ArgumentError(
                    triangle_utils::message("parts is ", parts, ", but it must be 1, 2, or 4"));
            auto stored = std::make_unique<TriangleUtilsGrid>();
            stored->grid = triangle_utils::structured_grid(
                std::vector<double>(delr, delr + column_count),
                std::vector<double>(delc, delc + row_count), x_origin, y_origin,
                parts == 1   ? triangle_utils::RectangleParts::WHOLE
                : parts == 2 ? triangle_utils::RectangleParts::TWO
                             : triangle_utils::RectangleParts::FOUR);
            *grid = stored.release();
        });
}

int triangle_utils_grid_structured_domain(int column_count, const double * delr, int row_count,
                                          const double * delc, double x_origin, double y_origin,
                                          int polygon_count, const int * offsets, const double * xy,
                                          const int * holes, int clip, double minimum_fraction,
                                          TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(triangle_utils::message("the column and row counts are ",
                                                            column_count, " and ", row_count,
                                                            ", but each must be at least 1"));
            check_pointer(delr, "column width");
            check_pointer(delc, "row width");
            if (polygon_count < 1)
                throw ArgumentError(triangle_utils::message("the polygon count is ", polygon_count,
                                                            ", but at least 1 is needed"));
            check_pointer(offsets, "polygon offsets");
            check_pointer(xy, "polygon points");
            std::vector<triangle_utils::DomainPolygon> domain;
            for (int i = 0; i < polygon_count; i++)
            {
                if (offsets[i] < 0 || offsets[i + 1] < offsets[i])
                    throw ArgumentError(triangle_utils::message(
                        "the offsets of polygon ", i, " are ", offsets[i], " and ", offsets[i + 1],
                        ", but they must be at least 0 and not decrease"));
                triangle_utils::DomainPolygon polygon;
                for (int k = offsets[i]; k < offsets[i + 1]; k++)
                    polygon.points.push_back({xy[2 * k], xy[2 * k + 1]});
                polygon.hole = holes != nullptr && holes[i] != 0;
                domain.push_back(std::move(polygon));
            }
            auto stored = std::make_unique<TriangleUtilsGrid>();
            stored->grid =
                triangle_utils::domain_grid(std::vector<double>(delr, delr + column_count),
                                            std::vector<double>(delc, delc + row_count), x_origin,
                                            y_origin, domain, clip != 0, minimum_fraction);
            *grid = stored.release();
        });
}

int triangle_utils_grid_quadtree(int column_count, const double * delr, int row_count,
                                 const double * delc, double x_origin, double y_origin,
                                 int feature_count, const int * kinds, const int * levels,
                                 const int * feature_offsets, const double * feature_xy,
                                 int polygon_count, const int * offsets, const double * xy,
                                 const int * holes, int clip, double minimum_fraction,
                                 TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(triangle_utils::message("the column and row counts are ",
                                                            column_count, " and ", row_count,
                                                            ", but each must be at least 1"));
            check_pointer(delr, "column width");
            check_pointer(delc, "row width");
            if (feature_count < 0 || polygon_count < 0)
                throw ArgumentError("the feature and polygon counts must not be negative");
            std::vector<triangle_utils::QuadtreeFeature> features;
            if (feature_count > 0)
            {
                check_pointer(kinds, "feature kinds");
                check_pointer(levels, "feature levels");
                check_pointer(feature_offsets, "feature offsets");
                check_pointer(feature_xy, "feature points");
            }
            for (int i = 0; i < feature_count; i++)
            {
                if (kinds[i] < 0 || kinds[i] > 2)
                    throw ArgumentError(triangle_utils::message("the kind of feature ", i, " is ",
                                                                kinds[i], ", not 0, 1, or 2"));
                if (feature_offsets[i] < 0 || feature_offsets[i + 1] < feature_offsets[i])
                    throw ArgumentError(
                        triangle_utils::message("the offsets of feature ", i, " decrease"));
                triangle_utils::QuadtreeFeature feature;
                feature.kind = static_cast<triangle_utils::QuadtreeFeature::Kind>(kinds[i]);
                feature.level = levels[i];
                for (int k = feature_offsets[i]; k < feature_offsets[i + 1]; k++)
                    feature.points.push_back({feature_xy[2 * k], feature_xy[2 * k + 1]});
                features.push_back(std::move(feature));
            }
            std::vector<triangle_utils::DomainPolygon> domain;
            if (polygon_count > 0)
            {
                check_pointer(offsets, "polygon offsets");
                check_pointer(xy, "polygon points");
            }
            for (int i = 0; i < polygon_count; i++)
            {
                if (offsets[i] < 0 || offsets[i + 1] < offsets[i])
                    throw ArgumentError(
                        triangle_utils::message("the offsets of polygon ", i, " decrease"));
                triangle_utils::DomainPolygon polygon;
                for (int k = offsets[i]; k < offsets[i + 1]; k++)
                    polygon.points.push_back({xy[2 * k], xy[2 * k + 1]});
                polygon.hole = holes != nullptr && holes[i] != 0;
                domain.push_back(std::move(polygon));
            }
            if (polygon_count > 0 &&
                std::none_of(domain.begin(), domain.end(),
                             [](const triangle_utils::DomainPolygon & p) { return !p.hole; }))
                throw triangle_utils::Error("the domain has no polygon");
            for (std::size_t i = 0; i < domain.size(); i++)
                if (domain[i].points.size() < 3)
                    throw triangle_utils::Error(triangle_utils::message(
                        "polygon ", i, " of the domain has under 3 points"));
            auto stored = std::make_unique<TriangleUtilsGrid>();
            stored->grid = triangle_utils::quadtree_grid(
                std::vector<double>(delr, delr + column_count),
                std::vector<double>(delc, delc + row_count), x_origin, y_origin, features, domain,
                clip != 0, minimum_fraction);
            *grid = stored.release();
        });
}

int triangle_utils_grid_quadtree_layers(
    int column_count, const double * delr, int row_count, const double * delc, double x_origin,
    double y_origin, int layer_count, int feature_count, const int * feature_layers,
    const int * kinds, const int * levels, const int * feature_offsets, const double * feature_xy,
    int polygon_count, const int * offsets, const double * xy, const int * holes, int clip,
    double minimum_fraction, TriangleUtilsGrid ** grids)
{
    return call(
        [&]
        {
            check_pointer(grids, "grids");
            if (layer_count < 1)
                throw ArgumentError(
                    triangle_utils::message("the layer count is ", layer_count, ", not positive"));
            for (int layer = 0; layer < layer_count; layer++) grids[layer] = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(triangle_utils::message("the column and row counts are ",
                                                            column_count, " and ", row_count,
                                                            ", but each must be at least 1"));
            check_pointer(delr, "column width");
            check_pointer(delc, "row width");
            if (feature_count < 0 || polygon_count < 0)
                throw ArgumentError("the feature and polygon counts must not be negative");
            std::vector<std::vector<triangle_utils::QuadtreeFeature>> features(
                static_cast<std::size_t>(layer_count));
            if (feature_count > 0)
            {
                check_pointer(feature_layers, "feature layers");
                check_pointer(kinds, "feature kinds");
                check_pointer(levels, "feature levels");
                check_pointer(feature_offsets, "feature offsets");
                check_pointer(feature_xy, "feature points");
            }
            for (int i = 0; i < feature_count; i++)
            {
                if (kinds[i] < 0 || kinds[i] > 2)
                    throw ArgumentError(triangle_utils::message("the kind of feature ", i, " is ",
                                                                kinds[i], ", not 0, 1, or 2"));
                if (feature_offsets[i] < 0 || feature_offsets[i + 1] < feature_offsets[i])
                    throw ArgumentError(
                        triangle_utils::message("the offsets of feature ", i, " decrease"));
                triangle_utils::QuadtreeFeature feature;
                feature.kind = static_cast<triangle_utils::QuadtreeFeature::Kind>(kinds[i]);
                feature.level = levels[i];
                for (int k = feature_offsets[i]; k < feature_offsets[i + 1]; k++)
                    feature.points.push_back({feature_xy[2 * k], feature_xy[2 * k + 1]});
                if (feature_layers[i] < 0 || feature_layers[i] >= layer_count)
                    throw ArgumentError(triangle_utils::message("the layer of feature ", i, " is ",
                                                                feature_layers[i], ", not 0 to ",
                                                                layer_count - 1));
                features[feature_layers[i]].push_back(std::move(feature));
            }
            std::vector<triangle_utils::DomainPolygon> domain;
            if (polygon_count > 0)
            {
                check_pointer(offsets, "polygon offsets");
                check_pointer(xy, "polygon points");
            }
            for (int i = 0; i < polygon_count; i++)
            {
                if (offsets[i] < 0 || offsets[i + 1] < offsets[i])
                    throw ArgumentError(
                        triangle_utils::message("the offsets of polygon ", i, " decrease"));
                triangle_utils::DomainPolygon polygon;
                for (int k = offsets[i]; k < offsets[i + 1]; k++)
                    polygon.points.push_back({xy[2 * k], xy[2 * k + 1]});
                polygon.hole = holes != nullptr && holes[i] != 0;
                domain.push_back(std::move(polygon));
            }
            if (polygon_count > 0 &&
                std::none_of(domain.begin(), domain.end(),
                             [](const triangle_utils::DomainPolygon & p) { return !p.hole; }))
                throw triangle_utils::Error("the domain has no polygon");
            for (std::size_t i = 0; i < domain.size(); i++)
                if (domain[i].points.size() < 3)
                    throw triangle_utils::Error(triangle_utils::message(
                        "polygon ", i, " of the domain has under 3 points"));
            auto built = triangle_utils::quadtree_layer_grids(
                std::vector<double>(delr, delr + column_count),
                std::vector<double>(delc, delc + row_count), x_origin, y_origin, features, domain,
                clip != 0, minimum_fraction);
            std::vector<std::unique_ptr<TriangleUtilsGrid>> stored;
            for (auto & layer_grid : built)
            {
                stored.push_back(std::make_unique<TriangleUtilsGrid>());
                stored.back()->grid = std::move(layer_grid);
            }
            for (int layer = 0; layer < layer_count; layer++)
                grids[layer] = stored[layer].release();
        });
}

int triangle_utils_graded_widths(double start, double end, int feature_count, const double * lows,
                                 const double * highs, double smallest, double growth,
                                 double largest, int capacity, double * widths, int * width_count)
{
    return call(
        [&]
        {
            check_pointer(width_count, "width count");
            *width_count = 0;
            if (feature_count < 0)
                throw ArgumentError(
                    triangle_utils::message("the feature count is ", feature_count, ", negative"));
            if (feature_count > 0)
            {
                check_pointer(lows, "feature lows");
                check_pointer(highs, "feature highs");
            }
            std::vector<std::pair<double, double>> features;
            for (int i = 0; i < feature_count; i++) features.push_back({lows[i], highs[i]});
            const std::vector<double> found =
                triangle_utils::graded_widths(start, end, features, smallest, growth, largest);
            if (found.size() > static_cast<std::size_t>(INT_MAX))
                throw triangle_utils::Error("there are too many widths");
            if (widths != nullptr)
            {
                if (capacity < static_cast<int>(found.size()))
                    throw ArgumentError(triangle_utils::message(
                        "there are ", found.size(), " widths, but room for ", capacity));
                std::copy(found.begin(), found.end(), widths);
            }
            *width_count = static_cast<int>(found.size());
        });
}

int triangle_utils_grids_merge(int grid_count, const TriangleUtilsGrid * const * grids,
                               double tolerance, TriangleUtilsGrid ** merged)
{
    return call(
        [&]
        {
            check_pointer(merged, "merged grid");
            *merged = nullptr;
            if (grid_count < 1)
                throw ArgumentError(
                    triangle_utils::message("the grid count is ", grid_count, ", not positive"));
            check_pointer(grids, "grids");
            std::vector<triangle_utils::Grid> pieces;
            for (int i = 0; i < grid_count; i++)
            {
                check_pointer(grids[i], "grid");
                pieces.push_back(grids[i]->grid);
            }
            auto stored = std::make_unique<TriangleUtilsGrid>();
            stored->grid = triangle_utils::merge_grids(pieces, tolerance);
            *merged = stored.release();
        });
}

int triangle_utils_grid_set_attributes(TriangleUtilsGrid * grid, int attribute_count,
                                       int value_count, const double * attributes)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            if (attribute_count < 0)
                throw ArgumentError(triangle_utils::message("the attribute count is ",
                                                            attribute_count, ", not at least 0"));
            check_matches(value_count,
                          grid->grid.cells.size() * static_cast<std::size_t>(attribute_count),
                          "attribute value", "grid");
            if (value_count > 0) check_pointer(attributes, "attribute");
            std::vector<double> values(attributes, attributes + value_count);
            for (const double value : values)
                if (!std::isfinite(value))
                    throw triangle_utils::Error("an attribute is not finite");
            grid->grid.attribute_count = attribute_count;
            grid->grid.attributes = std::move(values);
        });
}

int triangle_utils_grid_set_around_vertex(TriangleUtilsGrid * grid, int cell_count,
                                          const int * around_vertex)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(around_vertex, "around-vertex value");
            std::vector<int> values(around_vertex, around_vertex + cell_count);
            for (int cell = 0; cell < cell_count; cell++)
                if (values[cell] != 0 && values[cell] != 1)
                    throw ArgumentError(triangle_utils::message("cell ", cell,
                                                                " has an around-vertex value of ",
                                                                values[cell], ", not 0 or 1"));
            grid->grid.around_vertex = std::move(values);
        });
}

int triangle_utils_grid_set_sources(TriangleUtilsGrid * grid, int cell_count, const int * sources)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(sources, "source");
            std::vector<int> values(sources, sources + cell_count);
            for (int cell = 0; cell < cell_count; cell++)
                if (values[cell] < -1)
                    throw ArgumentError(triangle_utils::message("cell ", cell, " has a source of ",
                                                                values[cell], ", not -1 or more"));
            grid->grid.sources = std::move(values);
        });
}

int triangle_utils_grid_split(const TriangleUtilsGrid * grid, int cell_count, const int * levels,
                              TriangleUtilsGrid ** result)
{
    return call(
        [&]
        {
            check_pointer(result, "result");
            *result = nullptr;
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(levels, "level");
            auto stored = std::make_unique<TriangleUtilsGrid>();
            stored->grid = triangle_utils::split_grid(grid->grid,
                                                      std::vector<int>(levels, levels + cell_count))
                               .grid;
            *result = stored.release();
        });
}

int triangle_utils_grid_split_layers(const TriangleUtilsGrid * grid, int layer_count,
                                     int cell_count, const int * levels, int top_count,
                                     const double * top, int value_count, const double * bottoms,
                                     const int * idomain, double minimum_thickness,
                                     TriangleUtilsLayerGrids ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (layer_count < 1)
                throw ArgumentError(
                    triangle_utils::message("the layer count is ", layer_count, ", not positive"));
            if (cell_count > 0 && layer_count > std::numeric_limits<int>::max() / cell_count)
                throw ArgumentError(triangle_utils::message(layer_count, " layers of ", cell_count,
                                                            " cells are too many"));
            if (top_count < 0 || value_count < 0) throw ArgumentError("a count is negative");
            if (cell_count > 0) check_pointer(levels, "level");
            if (top_count > 0) check_pointer(top, "top");
            if (value_count > 0) check_pointer(bottoms, "bottom");
            std::vector<std::vector<int>> layer_levels;
            for (int layer = 0; layer < layer_count; layer++)
                layer_levels.emplace_back(levels + static_cast<std::size_t>(layer) * cell_count,
                                          levels +
                                              static_cast<std::size_t>(layer + 1) * cell_count);
            std::vector<int> domain;
            if (idomain != nullptr) domain.assign(idomain, idomain + value_count);
            auto stored = std::make_unique<TriangleUtilsLayerGrids>();
            stored->layers = triangle_utils::split_layers(
                grid->grid, layer_levels, std::vector<double>(top, top + top_count),
                std::vector<double>(bottoms, bottoms + value_count), domain, minimum_thickness);
            *layers = stored.release();
        });
}

int triangle_utils_voronoi_layers(int layer_count, const TriangleUtilsGrid * const * grids,
                                  int top_count, const double * top, int value_count,
                                  const double * bottoms, const int * idomain,
                                  double minimum_thickness, TriangleUtilsLayerGrids ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            if (layer_count < 1)
                throw ArgumentError(
                    triangle_utils::message("the layer count is ", layer_count, ", not positive"));
            if (top_count < 0 || value_count < 0) throw ArgumentError("a count is negative");
            check_pointer(grids, "grids");
            std::vector<triangle_utils::Grid> layer_grids;
            for (int layer = 0; layer < layer_count; layer++)
            {
                check_pointer(grids[layer], "grid");
                layer_grids.push_back(grids[layer]->grid);
            }
            if (top_count > 0) check_pointer(top, "top");
            if (value_count > 0) check_pointer(bottoms, "bottom");
            std::vector<int> domain;
            if (idomain != nullptr) domain.assign(idomain, idomain + value_count);
            auto stored = std::make_unique<TriangleUtilsLayerGrids>();
            stored->layers = triangle_utils::voronoi_layers(
                layer_grids, std::vector<double>(top, top + top_count),
                std::vector<double>(bottoms, bottoms + value_count), domain, minimum_thickness);
            *layers = stored.release();
        });
}

int triangle_utils_stacked_layers(int layer_count, const TriangleUtilsGrid * const * grids,
                                  int top_count, const double * top, int value_count,
                                  const double * bottoms, const int * idomain,
                                  double minimum_thickness, TriangleUtilsLayerGrids ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            if (layer_count < 1)
                throw ArgumentError(
                    triangle_utils::message("the layer count is ", layer_count, ", not positive"));
            if (top_count < 0 || value_count < 0) throw ArgumentError("a count is negative");
            check_pointer(grids, "grids");
            std::vector<triangle_utils::Grid> layer_grids;
            for (int layer = 0; layer < layer_count; layer++)
            {
                check_pointer(grids[layer], "grid");
                layer_grids.push_back(grids[layer]->grid);
            }
            if (top_count > 0) check_pointer(top, "top");
            if (value_count > 0) check_pointer(bottoms, "bottom");
            std::vector<int> domain;
            if (idomain != nullptr) domain.assign(idomain, idomain + value_count);
            auto stored = std::make_unique<TriangleUtilsLayerGrids>();
            stored->layers = triangle_utils::stacked_layers(
                layer_grids, std::vector<double>(top, top + top_count),
                std::vector<double>(bottoms, bottoms + value_count), domain, minimum_thickness);
            *layers = stored.release();
        });
}

void triangle_utils_layer_grids_free(TriangleUtilsLayerGrids * layers)
{
    delete layers;
}

namespace
{

// The connections of each layer's grid, connected on the first call.
const std::vector<triangle_utils::Connections> &
split_connections(const TriangleUtilsLayerGrids * layers)
{
    if (!layers->connections)
    {
        std::vector<triangle_utils::Connections> connections;
        for (std::size_t layer = 0; layer < layers->layers.grids.size(); layer++)
        {
            try
            {
                connections.push_back(
                    triangle_utils::connect_cells(layers->layers.grids[layer].grid));
            }
            catch (const triangle_utils::Error & error)
            {
                throw triangle_utils::Error(triangle_utils::message("the connections of layer ",
                                                                    layer, ": ", error.what()));
            }
        }
        layers->connections = std::move(connections);
    }
    return *layers->connections;
}

const triangle_utils::Disu & layer_grids_disu(const TriangleUtilsLayerGrids * layers)
{
    if (!layers->disu)
        layers->disu = triangle_utils::layer_grids_disu(layers->layers, split_connections(layers));
    return *layers->disu;
}

const triangle_utils::GhostNodes & layer_grids_ghost_nodes(const TriangleUtilsLayerGrids * layers)
{
    if (!layers->ghost_nodes)
        layers->ghost_nodes =
            triangle_utils::layer_grids_ghost_nodes(layers->layers, split_connections(layers));
    return *layers->ghost_nodes;
}

} // namespace

int triangle_utils_layer_grids_count(const TriangleUtilsLayerGrids * layers, int * layer_count,
                                     int * value_count)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_pointer(layer_count, "layer count");
            check_pointer(value_count, "value count");
            *layer_count = static_cast<int>(layers->layers.grids.size());
            *value_count = layers->layers.offsets.back();
        });
}

int triangle_utils_layer_grids_cell_counts(const TriangleUtilsLayerGrids * layers, int layer_count,
                                           int * cell_counts)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            const auto & offsets = layers->layers.offsets;
            check_matches(layer_count, offsets.size() - 1, "layer", "layers");
            check_pointer(cell_counts, "cell count");
            for (int layer = 0; layer < layer_count; layer++)
                cell_counts[layer] = offsets[layer + 1] - offsets[layer];
        });
}

int triangle_utils_layer_grids_grid(const TriangleUtilsLayerGrids * layers, int layer,
                                    TriangleUtilsGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            check_pointer(layers, "layers");
            const int layer_count = static_cast<int>(layers->layers.grids.size());
            if (layer < 0 || layer >= layer_count)
                throw ArgumentError(
                    triangle_utils::message("layer ", layer, " is not 0 to ", layer_count - 1));
            auto stored = std::make_unique<TriangleUtilsGrid>();
            stored->grid = layers->layers.grids[layer].grid;
            *grid = stored.release();
        });
}

int triangle_utils_layer_grids_base_cells(const TriangleUtilsLayerGrids * layers, int value_count,
                                          int * base_cells)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_matches(value_count, layers->layers.top.size(), "value", "layers");
            if (value_count > 0) check_pointer(base_cells, "base cell");
            for (const auto & split : layers->layers.grids)
                if (split.base_cells.empty())
                    base_cells = std::fill_n(base_cells, split.grid.cells.size(), -1);
                else
                    base_cells =
                        std::copy(split.base_cells.begin(), split.base_cells.end(), base_cells);
        });
}

int triangle_utils_layer_grids_idomain(const TriangleUtilsLayerGrids * layers, int value_count,
                                       int * idomain)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.idomain, value_count, idomain, "value", "idomain", "layers");
        });
}

int triangle_utils_layer_grids_bottoms(const TriangleUtilsLayerGrids * layers, int value_count,
                                       double * bottoms)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.bottom, value_count, bottoms, "value", "bottom", "layers");
        });
}

int triangle_utils_layer_grids_top(const TriangleUtilsLayerGrids * layers, int value_count,
                                   double * top)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.top, value_count, top, "value", "top", "layers");
        });
}

int triangle_utils_layer_grids_disu_count(const TriangleUtilsLayerGrids * layers, int * node_count,
                                          int * connection_count)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_pointer(node_count, "node count");
            check_pointer(connection_count, "connection count");
            const auto & d = layer_grids_disu(layers);
            *node_count = static_cast<int>(d.cells.size());
            *connection_count = static_cast<int>(d.nodes.size());
        });
}

int triangle_utils_layer_grids_disu_nodes(const TriangleUtilsLayerGrids * layers, int node_count,
                                          int * cells, double * top, double * bottom, double * area)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_nodes(layer_grids_disu(layers), node_count, cells, top, bottom, area);
        });
}

int triangle_utils_layer_grids_disu_connections(const TriangleUtilsLayerGrids * layers,
                                                int node_count, int * offsets, int connection_count,
                                                int * nodes, int * directions, double * distances,
                                                double * widths, double * angles)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_connections(layer_grids_disu(layers), node_count, offsets, connection_count,
                                 nodes, directions, distances, widths, angles);
        });
}

int triangle_utils_layer_grids_ghost_node_count(const TriangleUtilsLayerGrids * layers,
                                                int * ghost_node_count, int * left_out)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_pointer(ghost_node_count, "ghost node count");
            check_pointer(left_out, "left-out count");
            put_ghost_node_count(layer_grids_ghost_nodes(layers), ghost_node_count, left_out);
        });
}

int triangle_utils_layer_grids_ghost_nodes(const TriangleUtilsLayerGrids * layers,
                                           int ghost_node_count, int * cells, double * weights)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_ghost_nodes(layer_grids_ghost_nodes(layers), ghost_node_count, cells, weights);
        });
}
