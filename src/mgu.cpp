// The C API: each function catches the core's exceptions and returns a status.

#include "mgu.h"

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
#include <numbers>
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

struct MguMesh
{
    mgu::Mesh mesh;
};

struct MguGrid
{
    mgu::Grid grid;
};

struct MguCellLengths
{
    std::vector<mgu::CellLength> cell_lengths;
};

struct MguCellPairs
{
    std::vector<mgu::CellPair> cell_pairs;
};

struct MguConnections
{
    mgu::Connections connections;
};

struct MguLayers
{
    mgu::Grid grid;
    mgu::Layers layers;
    // connected on the first DISU call, since DISV does not need them, and
    // kept for layers with new elevations
    mutable std::optional<mgu::Connections> connections;
    mutable std::optional<mgu::Disu> disu;
    mutable std::optional<mgu::GhostNodes> ghost_nodes;
};

struct MguSubmodels
{
    mgu::Submodels submodels;
};

struct MguLayerGrids
{
    mgu::LayerGrids layers;
    // connected on the first DISU or ghost node call
    mutable std::optional<std::vector<mgu::Connections>> connections;
    mutable std::optional<mgu::Disu> disu;
    mutable std::optional<mgu::GhostNodes> ghost_nodes;
};

struct MguFeatures
{
    std::vector<mgu::Feature> features;
};

struct MguGeometry
{
    mgu::Geometry geometry;
};

namespace
{

// the longest reason kept, with room for the null
constexpr std::size_t LAST_ERROR_SIZE = 1024;
// a fixed array, so that keeping a reason cannot fail
thread_local char last_error[LAST_ERROR_SIZE] = "";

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
    mgu::warnings().clear();
    try
    {
        action();
        last_error[0] = '\0';
        return MGU_OK;
    }
    catch (const ArgumentError & error)
    {
        set_last_error(error.what());
        return MGU_INVALID_ARGUMENT;
    }
    catch (const mgu::Error & error)
    {
        set_last_error(error.what());
        return MGU_ERROR;
    }
    catch (const std::bad_alloc &)
    {
        set_last_error("there is not enough memory");
        return MGU_OUT_OF_MEMORY;
    }
    catch (const std::exception & error)
    {
        set_last_error(error.what());
        return MGU_INTERNAL_ERROR;
    }
    catch (...)
    {
        set_last_error("an unknown error occurred in modflow-grid-utils");
        return MGU_INTERNAL_ERROR;
    }
}

void check_pointer(const void * pointer, const char * name)
{
    if (pointer == nullptr)
    {
        throw ArgumentError(mgu::message("the ", name, " pointer is null"));
    }
}

void check_count(int count, const char * name)
{
    if (count < 0)
    {
        throw ArgumentError(mgu::message("the ", name, " count is negative (", count, ")"));
    }
}

// Copy points out as x and y in turn.
void put_points(const std::vector<mgu::Point> & points, double * xy)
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

// C linkage comes from the declarations in mgu.h

const char * mgu_last_error(void)
{
    return last_error;
}

int mgu_warning_count(void)
{
    return static_cast<int>(mgu::warnings().size());
}

const char * mgu_warning(int index)
{
    const auto & kept = mgu::warnings();
    if (index < 0 || static_cast<std::size_t>(index) >= kept.size()) return nullptr;
    return kept[index].c_str();
}

int mgu_set_threads(int threads)
{
    return call([&] { mgu::set_thread_count(threads); });
}

int mgu_threads(void)
{
    return mgu::thread_count();
}

const char * mgu_version(void)
{
    return MGU_VERSION;
}

void mgu_version_numbers(int * major, int * minor, int * patch)
{
    if (major != nullptr) *major = MGU_VERSION_MAJOR;
    if (minor != nullptr) *minor = MGU_VERSION_MINOR;
    if (patch != nullptr) *patch = MGU_VERSION_PATCH;
}

const char * mgu_triangle_version(void)
{
    return triangle_version();
}

const char * mgu_triangle_release(void)
{
    return triangle_release_version();
}

const char * mgu_license(void)
{
    return "modflow-grid-utils\n"
           "\n"
           "The code of modflow-grid-utils is dedicated to the public domain under\n"
           "Creative Commons CC0 1.0 Universal:\n"
           "https://creativecommons.org/publicdomain/zero/1.0/\n"
           "It contains Triangle, which is under its own terms\n"
           "(mgu_triangle_copyright()), and shapelib, which it uses\n"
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

const char * mgu_triangle_copyright(void)
{
    return triangle_copyright();
}

int mgu_mesh_create(int vertex_count, const double * vertex_xy, int triangle_count,
                    const int * triangle_corners, MguMesh ** mesh)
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

            auto created = std::make_unique<MguMesh>();
            auto & vertices = created->mesh.vertices;
            vertices.resize(static_cast<std::size_t>(vertex_count));
            for (std::size_t vertex = 0; vertex < vertices.size(); vertex++)
            {
                vertices[vertex] = {vertex_xy[2 * vertex], vertex_xy[2 * vertex + 1]};
                if (!std::isfinite(vertices[vertex].x) || !std::isfinite(vertices[vertex].y))
                {
                    throw mgu::Error(
                        mgu::message("vertex ", vertex, " has a coordinate that is not finite"));
                }
            }
            created->mesh.triangles = take_tuples<3>(triangle_count, triangle_corners);
            mgu::check_sizes(created->mesh);
            mgu::check_triangles(created->mesh);
            *mesh = created.release();
        });
}

int mgu_mesh_set_neighbors(MguMesh * mesh, int triangle_count, const int * neighbors)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(triangle_count, "triangle");
            if (static_cast<std::size_t>(triangle_count) != mesh->mesh.triangles.size())
            {
                throw ArgumentError(mgu::message("the triangle count is ", triangle_count,
                                                 ", but the mesh has ", mesh->mesh.triangles.size(),
                                                 " triangles"));
            }
            if (triangle_count > 0) check_pointer(neighbors, "neighbor");
            mgu::Mesh checked = mesh->mesh;
            checked.neighbors = take_tuples<3>(triangle_count, neighbors);
            mgu::check_neighbors(checked);
            mesh->mesh.neighbors = std::move(checked.neighbors);
        });
}

void mgu_mesh_free(MguMesh * mesh)
{
    delete mesh;
}

int mgu_mesh_counts(const MguMesh * mesh, int * vertex_count, int * triangle_count)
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
        throw ArgumentError(
            mgu::message("the ", name, " count is ", given, ", but the ", owner, " has ", actual));
    }
}

// Copy point_count points from x, y, and z in turn.
std::vector<mgu::Point3> copy_points3(int point_count, const double * point_xyz)
{
    check_count(point_count, "point");
    if (point_count > 0) check_pointer(point_xyz, "point coordinate");
    std::vector<mgu::Point3> points(static_cast<std::size_t>(point_count));
    for (std::size_t point = 0; point < points.size(); point++)
        points[point] = {point_xyz[3 * point], point_xyz[3 * point + 1], point_xyz[3 * point + 2]};
    return points;
}

// Copy point_count points from x and y in turn.
std::vector<mgu::Point> copy_points(int point_count, const double * point_xy)
{
    check_count(point_count, "point");
    if (point_count > 0) check_pointer(point_xy, "point coordinate");
    std::vector<mgu::Point> points(static_cast<std::size_t>(point_count));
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

int mgu_mesh_vertices(const MguMesh * mesh, int vertex_count, double * vertex_xy)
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

int mgu_mesh_triangles(const MguMesh * mesh, int triangle_count, int * triangle_corners)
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

int mgu_mesh_triangle_attribute_count(const MguMesh * mesh, int * attribute_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(attribute_count, "attribute count");
            *attribute_count = mesh->mesh.triangle_attribute_count;
        });
}

int mgu_mesh_triangle_attributes(const MguMesh * mesh, int value_count, double * attributes)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            put_values(mesh->mesh.triangle_attributes, value_count, attributes, "attribute value",
                       "attribute", "mesh");
        });
}

int mgu_mesh_area_limit_count(const MguMesh * mesh, int * limit_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(limit_count, "limit count");
            *limit_count = static_cast<int>(mesh->mesh.triangle_area_limits.size());
        });
}

int mgu_mesh_area_limits(const MguMesh * mesh, int limit_count, double * area_limits)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            put_values(mesh->mesh.triangle_area_limits, limit_count, area_limits, "area limit",
                       "area limit", "mesh");
        });
}

int mgu_mesh_neighbors(const MguMesh * mesh, int triangle_count, int * neighbors)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            if (mesh->mesh.neighbors.size() != mesh->mesh.triangles.size())
                throw mgu::Error("the mesh has no neighbors");
            if (triangle_count > 0) check_pointer(neighbors, "neighbor");
            put_tuples(mesh->mesh.neighbors, neighbors);
        });
}

int mgu_mesh_segment_count(const MguMesh * mesh, int * segment_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(segment_count, "segment count");
            *segment_count = static_cast<int>(mesh->mesh.segments.size());
        });
}

int mgu_mesh_segments(const MguMesh * mesh, int segment_count, int * ends, int * markers)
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

int mgu_geometry_create(MguGeometry ** geometry)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            *geometry = nullptr;
            *geometry = new MguGeometry();
        });
}

void mgu_geometry_free(MguGeometry * geometry)
{
    delete geometry;
}

namespace
{

// Add a chain to one of the geometry's lists.
int add_chain(MguGeometry * geometry, std::vector<mgu::Chain> mgu::Geometry::* list,
              int point_count, const double * point_xy, double spacing, int marker)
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

int mgu_geometry_add_polygon(MguGeometry * geometry, int point_count, const double * point_xy,
                             double spacing, int marker)
{
    return add_chain(geometry, &mgu::Geometry::polygons, point_count, point_xy, spacing, marker);
}

int mgu_geometry_add_hole_polygon(MguGeometry * geometry, int point_count, const double * point_xy,
                                  double spacing, int marker)
{
    return add_chain(geometry, &mgu::Geometry::hole_polygons, point_count, point_xy, spacing,
                     marker);
}

int mgu_geometry_add_line(MguGeometry * geometry, int point_count, const double * point_xy,
                          double spacing, int marker)
{
    return add_chain(geometry, &mgu::Geometry::lines, point_count, point_xy, spacing, marker);
}

int mgu_geometry_add_face_line(MguGeometry * geometry, int point_count, const double * point_xy,
                               double spacing)
{
    return add_chain(geometry, &mgu::Geometry::face_lines, point_count, point_xy, spacing, 0);
}

int mgu_geometry_add_face_polygon(MguGeometry * geometry, int point_count, const double * point_xy,
                                  double spacing)
{
    return add_chain(geometry, &mgu::Geometry::face_polygons, point_count, point_xy, spacing, 0);
}

int mgu_geometry_add_hole(MguGeometry * geometry, double x, double y)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            geometry->geometry.holes.push_back({x, y});
        });
}

int mgu_geometry_add_region(MguGeometry * geometry, double x, double y, double attribute,
                            double area_limit)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            geometry->geometry.regions.push_back({{x, y}, attribute, area_limit});
        });
}

int mgu_geometry_add_points(MguGeometry * geometry, int point_count, const double * point_xy)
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

int mgu_geometry_add_geometry(MguGeometry * geometry, const MguGeometry * other)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            check_pointer(other, "other geometry");
            mgu::Geometry & to = geometry->geometry;
            // a copy, so geometry added to itself is added once
            const mgu::Geometry from = other->geometry;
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
std::vector<mgu::Chain> copy_chains(int count, const int * offsets, const double * point_xy,
                                    const char * name)
{
    check_count(count, name);
    std::vector<mgu::Chain> chains(static_cast<std::size_t>(count));
    if (count == 0) return chains;
    check_pointer(offsets, name);
    if (offsets[0] != 0)
        throw ArgumentError(mgu::message("the first ", name, " offset is ", offsets[0], ", not 0"));
    for (int i = 0; i < count; i++)
        if (offsets[i + 1] < offsets[i])
            throw ArgumentError(mgu::message("the ", name, " offsets decrease at ", i + 1));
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
void return_geometries(std::vector<mgu::Geometry> results, MguGeometry ** geometries)
{
    std::vector<std::unique_ptr<MguGeometry>> handles;
    for (auto & result : results)
    {
        handles.push_back(std::make_unique<MguGeometry>());
        handles.back()->geometry = std::move(result);
    }
    for (std::size_t i = 0; i < handles.size(); i++) geometries[i] = handles[i].release();
}

} // namespace

int mgu_basin_geometries(int basin_count, const int * basin_offsets, const double * basin_xy,
                         const int * basin_markers, int divide_count, const int * divide_offsets,
                         const double * divide_xy, const double * divide_spacings,
                         MguGeometry ** geometries)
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
            return_geometries(mgu::basin_geometries(basins, divides), geometries);
        });
}

int mgu_basin_geometries_shared_edges(int basin_count, const int * basin_offsets,
                                      const double * basin_xy, const int * basin_markers,
                                      double spacing, MguGeometry ** geometries)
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
            return_geometries(mgu::basin_geometries(basins, mgu::shared_divides(basins, spacing)),
                              geometries);
        });
}

int mgu_shapefile_read(const char * name, const char * marker_field, int marker,
                       const char * spacing_field, double spacing, const char * attribute_field,
                       double attribute, const char * area_limit_field, double area_limit,
                       MguFeatures ** features)
{
    return call(
        [&]
        {
            check_pointer(features, "features");
            *features = nullptr;
            check_pointer(name, "name");
            const auto value = [](const char * field, double number)
            { return mgu::FeatureValue{field == nullptr ? "" : field, number}; };
            auto read = std::make_unique<MguFeatures>();
            read->features = mgu::read_shapefile(
                name, {value(marker_field, marker), value(spacing_field, spacing),
                       value(attribute_field, attribute), value(area_limit_field, area_limit)});
            *features = read.release();
        });
}

void mgu_features_free(MguFeatures * features)
{
    delete features;
}

namespace
{

// the C API's numbers for the kinds of features and for what points add
static_assert(static_cast<int>(mgu::FeatureKind::POLYGON) == MGU_POLYGON);
static_assert(static_cast<int>(mgu::FeatureKind::HOLE_POLYGON) == MGU_HOLE_POLYGON);
static_assert(static_cast<int>(mgu::FeatureKind::LINE) == MGU_LINE);
static_assert(static_cast<int>(mgu::FeatureKind::POINT) == MGU_POINT);
static_assert(static_cast<int>(mgu::PointsAs::VERTICES) == MGU_VERTICES);
static_assert(static_cast<int>(mgu::PointsAs::REGIONS) == MGU_REGIONS);
static_assert(static_cast<int>(mgu::PointsAs::HOLES) == MGU_HOLES);

// The number of points of features.
std::size_t point_total(const MguFeatures * features)
{
    std::size_t total = 0;
    for (const auto & feature : features->features) total += feature.points.size();
    return total;
}

} // namespace

int mgu_features_count(const MguFeatures * features, int * feature_count, int * point_count)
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
                throw mgu::Error("the features have more points than an int counts");
            *feature_count = static_cast<int>(features->features.size());
            *point_count = static_cast<int>(points);
        });
}

int mgu_features(const MguFeatures * features, int feature_count, int * kinds, int * rows,
                 int * offsets, int point_count, double * point_xy, int * markers,
                 double * spacings, double * attributes, double * area_limits)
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

int mgu_features_elevations(const MguFeatures * features, int feature_count, int * has_z,
                            int point_count, double * point_z)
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

int mgu_geometry_add_features(MguGeometry * geometry, const MguFeatures * features, int points)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            check_pointer(features, "features");
            if (points < MGU_VERTICES || points > MGU_HOLES)
                throw ArgumentError(mgu::message("points is ", points,
                                                 ", not MGU_VERTICES, MGU_REGIONS, or "
                                                 "MGU_HOLES"));
            mgu::add_features(geometry->geometry, features->features,
                              static_cast<mgu::PointsAs>(points));
        });
}

int mgu_geometry_add_ring(MguGeometry * geometry, double x, double y, double radius,
                          int point_count, double attribute, double area_limit, int marker)
{
    return call(
        [&]
        {
            check_pointer(geometry, "geometry");
            geometry->geometry.rings.push_back(
                {{x, y}, radius, point_count, attribute, area_limit, marker});
        });
}

int mgu_mesh_generate(const MguGeometry * geometry, double maximum_area, double minimum_angle,
                      double merge_distance, int conforming_delaunay, MguMesh ** mesh)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            *mesh = nullptr;
            check_pointer(geometry, "geometry");
            mgu::MeshOptions options;
            options.maximum_area = maximum_area;
            options.minimum_angle = minimum_angle;
            options.merge_distance = merge_distance;
            if (conforming_delaunay & ~(MGU_CONFORMING_DELAUNAY | MGU_NO_BOUNDARY_POINTS))
                throw ArgumentError(mgu::message("the meshing flags are ", conforming_delaunay,
                                                 ", but they must be ", MGU_CONFORMING_DELAUNAY,
                                                 " (conforming Delaunay), ", MGU_NO_BOUNDARY_POINTS,
                                                 " (no boundary points), or both"));
            options.conforming_delaunay = (conforming_delaunay & MGU_CONFORMING_DELAUNAY) != 0;
            options.boundary_points = (conforming_delaunay & MGU_NO_BOUNDARY_POINTS) == 0;
            auto generated = std::make_unique<MguMesh>();
            generated->mesh = mgu::generate_mesh(geometry->geometry, options);
            *mesh = generated.release();
        });
}

int mgu_mesh_set_segments(MguMesh * mesh, int segment_count, const int * ends, const int * markers)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(segment_count, "segment");
            if (segment_count > 0) check_pointer(ends, "segment end");
            mgu::Mesh checked = mesh->mesh;
            checked.segments.resize(static_cast<std::size_t>(segment_count));
            checked.segment_markers.clear();
            for (std::size_t segment = 0; segment < checked.segments.size(); segment++)
            {
                for (std::size_t end = 0; end < 2; end++)
                {
                    const int vertex = ends[2 * segment + end];
                    if (vertex < 0 || static_cast<std::size_t>(vertex) >= checked.vertices.size())
                        throw mgu::Error(mgu::message("segment ", segment, " refers to vertex ",
                                                      vertex, ", but the mesh has ",
                                                      checked.vertices.size(), " vertices"));
                    checked.segments[segment][end] = vertex;
                }
                if (markers != nullptr) checked.segment_markers.push_back(markers[segment]);
            }
            mgu::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int mgu_mesh_set_triangle_attributes(MguMesh * mesh, int triangle_count, int attribute_count,
                                     const double * attributes)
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
            mgu::Mesh checked = mesh->mesh;
            checked.triangle_attribute_count = attribute_count;
            checked.triangle_attributes.assign(attributes, attributes + value_count);
            for (const double value : checked.triangle_attributes)
                if (!std::isfinite(value)) throw mgu::Error("a triangle attribute is not finite");
            mgu::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int mgu_mesh_set_area_limits(MguMesh * mesh, int triangle_count, const double * area_limits)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            if (triangle_count > 0) check_pointer(area_limits, "area limit");
            std::vector<double> limits(area_limits, area_limits + triangle_count);
            for (const double limit : limits)
                if (!std::isfinite(limit)) throw mgu::Error("an area limit is not finite");
            mesh->mesh.triangle_area_limits = std::move(limits);
        });
}

int mgu_mesh_field_area_limits(const MguMesh * mesh, int vertex_count, const double * values,
                               double change, double minimum_area, int triangle_count,
                               double * area_limits)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(vertex_count, mesh->mesh.vertices.size(), "vertex");
            check_matches(triangle_count, mesh->mesh.triangles.size(), "triangle");
            if (vertex_count > 0) check_pointer(values, "value");
            if (triangle_count > 0) check_pointer(area_limits, "area limit");
            const auto limits = mgu::field_area_limits(
                mesh->mesh, std::vector<double>(values, values + vertex_count), change,
                minimum_area);
            std::copy(limits.begin(), limits.end(), area_limits);
        });
}

int mgu_mesh_refine(const MguMesh * mesh, double maximum_area, double minimum_angle,
                    double maximum_angle, int maximum_angle_splits, int conforming_delaunay,
                    MguMesh ** refined)
{
    return call(
        [&]
        {
            check_pointer(refined, "refined mesh");
            *refined = nullptr;
            check_pointer(mesh, "mesh");
            mgu::RefineOptions options;
            options.maximum_area = maximum_area;
            options.minimum_angle = minimum_angle;
            options.maximum_angle = maximum_angle;
            options.maximum_angle_splits = maximum_angle_splits;
            if (conforming_delaunay != 0 && conforming_delaunay != MGU_CONFORMING_DELAUNAY)
                throw ArgumentError(mgu::message(
                    "the refining flags are ", conforming_delaunay, ", but they must be 0 or ",
                    MGU_CONFORMING_DELAUNAY, " (conforming Delaunay)"));
            options.conforming_delaunay = conforming_delaunay != 0;
            auto result = std::make_unique<MguMesh>();
            result->mesh = mgu::refine_mesh(mesh->mesh, options);
            *refined = result.release();
        });
}

int mgu_mesh_count_angles_over(const MguMesh * mesh, double limit, int * count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(count, "count");
            // check_sizes limits the triangle count to what an int holds
            *count = static_cast<int>(mgu::count_angles_over(mesh->mesh, limit));
        });
}

int mgu_mesh_set_fixed_vertices(MguMesh * mesh, int fixed_count, const int * fixed_vertices)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(fixed_count, "fixed vertex");
            if (fixed_count > 0) check_pointer(fixed_vertices, "fixed vertex");
            mgu::Mesh checked = mesh->mesh;
            checked.fixed_vertices.assign(fixed_vertices, fixed_vertices + fixed_count);
            mgu::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int mgu_mesh_set_input_segments(MguMesh * mesh, int segment_count, const int * ends)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(segment_count, "input segment");
            if (segment_count > 0) check_pointer(ends, "input segment end");
            mgu::Mesh checked = mesh->mesh;
            checked.input_segments = take_tuples<2>(segment_count, ends);
            mgu::check_sizes(checked);
            mesh->mesh = std::move(checked);
        });
}

int mgu_mesh_input_segment_count(const MguMesh * mesh, int * segment_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(segment_count, "input segment count");
            *segment_count = static_cast<int>(mesh->mesh.input_segments.size());
        });
}

int mgu_mesh_input_segments(const MguMesh * mesh, int segment_count, int * ends)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_matches(segment_count, mesh->mesh.input_segments.size(), "input segment");
            if (segment_count > 0) check_pointer(ends, "input segment end");
            put_tuples(mesh->mesh.input_segments, ends);
        });
}

int mgu_mesh_fixed_vertex_count(const MguMesh * mesh, int * fixed_count)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(fixed_count, "fixed vertex count");
            *fixed_count = static_cast<int>(mesh->mesh.fixed_vertices.size());
        });
}

int mgu_mesh_fixed_vertices(const MguMesh * mesh, int fixed_count, int * fixed_vertices)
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

int mgu_mesh_join(int mesh_count, const MguMesh * const * meshes, double merge_distance,
                  MguMesh ** joined)
{
    return call(
        [&]
        {
            check_pointer(joined, "joined mesh");
            *joined = nullptr;
            if (mesh_count < 0)
                throw ArgumentError(
                    mgu::message("the mesh count is ", mesh_count, ", but it must be 0 or more"));
            if (mesh_count > 0) check_pointer(meshes, "meshes");
            std::vector<const mgu::Mesh *> parts;
            for (int m = 0; m < mesh_count; m++)
            {
                check_pointer(meshes[m], "mesh");
                parts.push_back(&meshes[m]->mesh);
            }
            auto result = std::make_unique<MguMesh>();
            result->mesh = mgu::join_meshes(parts, merge_distance);
            *joined = result.release();
        });
}

int mgu_mesh_improve(const MguMesh * mesh, int smoothing, double maximum_angle,
                     double minimum_angle, int iterations, double tolerance, double damping,
                     MguMesh ** improved)
{
    return call(
        [&]
        {
            check_pointer(improved, "improved mesh");
            *improved = nullptr;
            check_pointer(mesh, "mesh");
            mgu::ImproveOptions options;
            options.fix_beside_fixed = (smoothing & MGU_FIX_NEIGHBORS) != 0;
            const int kind = smoothing & ~MGU_FIX_NEIGHBORS;
            if (kind == MGU_LAPLACIAN)
                options.smoothing = mgu::Smoothing::LAPLACIAN;
            else if (kind == MGU_CENTROIDAL)
                options.smoothing = mgu::Smoothing::CENTROIDAL;
            else if (kind == MGU_VORONOI)
                options.smoothing = mgu::Smoothing::VORONOI;
            else
                throw ArgumentError(
                    mgu::message("the smoothing is ", smoothing, ", but it must be ", MGU_LAPLACIAN,
                                 " (Laplacian), ", MGU_CENTROIDAL, " (centroidal), or ",
                                 MGU_VORONOI, " (Voronoi), plus ", MGU_FIX_NEIGHBORS,
                                 " to fix the neighbors of fixed vertices"));
            options.maximum_angle = maximum_angle;
            options.minimum_angle = minimum_angle;
            options.iterations = iterations;
            options.tolerance = tolerance;
            options.damping = damping;
            auto result = std::make_unique<MguMesh>();
            result->mesh = mgu::improve_mesh(mesh->mesh, options);
            *improved = result.release();
        });
}

int mgu_mesh_move_to_boundary(const MguMesh * mesh, MguMesh ** moved)
{
    return call(
        [&]
        {
            check_pointer(moved, "moved mesh");
            *moved = nullptr;
            check_pointer(mesh, "mesh");
            auto result = std::make_unique<MguMesh>();
            result->mesh = mgu::move_to_boundary(mesh->mesh);
            *moved = result.release();
        });
}

int mgu_mesh_centroid_offsets(const MguMesh * mesh, double * mean, double * largest)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_pointer(mean, "mean");
            check_pointer(largest, "largest");
            const auto offsets = mgu::centroid_offsets(mesh->mesh);
            *mean = offsets.mean;
            *largest = offsets.largest;
        });
}

int mgu_mesh_voronoi_grid(const MguMesh * mesh, MguGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            check_pointer(mesh, "mesh");
            auto result = std::make_unique<MguGrid>();
            result->grid = mgu::voronoi_grid(mesh->mesh);
            *grid = result.release();
        });
}

namespace
{

mgu::TriangleCenter center_of(int center)
{
    if (center == MGU_CENTROID) return mgu::TriangleCenter::CENTROID;
    if (center == MGU_CIRCUMCENTER) return mgu::TriangleCenter::CIRCUMCENTER;
    throw ArgumentError(mgu::message("the center is ", center, ", but it must be ", MGU_CENTROID,
                                     " (centroid) or ", MGU_CIRCUMCENTER, " (circumcenter)"));
}

} // namespace

int mgu_mesh_triangle_grid(const MguMesh * mesh, int center, MguGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            check_pointer(mesh, "mesh");
            const auto at = center_of(center);
            auto result = std::make_unique<MguGrid>();
            result->grid = mgu::triangle_grid(mesh->mesh, at);
            *grid = result.release();
        });
}

int mgu_mesh_hybrid_grid(const MguMesh * mesh, int vertex_count, const int * vertices, int center,
                         MguGrid ** grid)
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
            auto result = std::make_unique<MguGrid>();
            result->grid = mgu::hybrid_grid(
                mesh->mesh, std::vector<int>(vertices, vertices + vertex_count), at);
            *grid = result.release();
        });
}

int mgu_mesh_feature_vertices(const MguMesh * mesh, int marker_count, const int * markers,
                              double distance, int vertex_count, int * is_feature)
{
    return call(
        [&]
        {
            check_pointer(mesh, "mesh");
            check_count(marker_count, "marker");
            if (marker_count > 0) check_pointer(markers, "marker");
            check_matches(vertex_count, mesh->mesh.vertices.size(), "vertex");
            if (vertex_count > 0) check_pointer(is_feature, "feature");
            const auto found = mgu::feature_vertices(
                mesh->mesh, std::vector<int>(markers, markers + marker_count), distance);
            std::fill(is_feature, is_feature + vertex_count, 0);
            for (const int vertex : found) is_feature[vertex] = 1;
        });
}

void mgu_grid_free(MguGrid * grid)
{
    delete grid;
}

namespace
{

std::size_t corner_total(const mgu::Grid & grid)
{
    std::size_t total = 0;
    for (const auto & cell : grid.cells) total += cell.size();
    return total;
}

} // namespace

int mgu_grid_counts(const MguGrid * grid, int * vertex_count, int * cell_count, int * corner_count)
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

int mgu_grid_vertices(const MguGrid * grid, int vertex_count, double * vertex_xy)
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

int mgu_grid_cells(const MguGrid * grid, int cell_count, int * corner_offsets, int corner_count,
                   int * corners)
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

int mgu_grid_centers(const MguGrid * grid, int cell_count, double * center_xy)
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

int mgu_grid_sources(const MguGrid * grid, int cell_count, int * sources)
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

int mgu_grid_vertex_cells(const MguGrid * grid, int cell_count, int * vertex_cells)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(vertex_cells, "vertex cell");
            const auto & around = grid->grid.vertex_cells;
            if (around.empty())
                std::fill(vertex_cells, vertex_cells + cell_count, 0);
            else
                std::copy(around.begin(), around.end(), vertex_cells);
        });
}

int mgu_grid_attribute_count(const MguGrid * grid, int * attribute_count)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(attribute_count, "attribute count");
            *attribute_count = grid->grid.attribute_count;
        });
}

int mgu_grid_attributes(const MguGrid * grid, int value_count, double * attributes)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            put_values(grid->grid.attributes, value_count, attributes, "attribute value",
                       "attribute", "grid");
        });
}

int mgu_grid_create(int vertex_count, const double * vertex_xy, int cell_count,
                    const int * corner_offsets, int corner_count, const int * corners,
                    const double * center_xy, MguGrid ** grid)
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
                throw ArgumentError(mgu::message("the corner offsets run from ", corner_offsets[0],
                                                 " to ", corner_offsets[cell_count],
                                                 ", but they must run from 0 to the corner count, ",
                                                 corner_count));
            // every offset before any is used
            for (std::size_t cell = 0; cell < static_cast<std::size_t>(cell_count); cell++)
                if (corner_offsets[cell + 1] < corner_offsets[cell])
                    throw ArgumentError(mgu::message("the corner offsets decrease at cell ", cell));
            auto created = std::make_unique<MguGrid>();
            created->grid.vertices = vertices;
            for (std::size_t cell = 0; cell < static_cast<std::size_t>(cell_count); cell++)
                created->grid.cells.emplace_back(corners + corner_offsets[cell],
                                                 corners + corner_offsets[cell + 1]);
            created->grid.centers = copy_points(cell_count, center_xy);
            created->grid.sources.assign(static_cast<std::size_t>(cell_count), -1);
            mgu::check_grid(created->grid);
            // clockwise, as the library's grids and DISV list cells
            for (auto & cell : created->grid.cells)
            {
                double twice_area = 0.0;
                const mgu::Point & origin = vertices[cell[0]];
                for (std::size_t k = 1; k + 1 < cell.size(); k++)
                {
                    const mgu::Point & a = vertices[cell[k]];
                    const mgu::Point & b = vertices[cell[k + 1]];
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
        throw mgu::Error(mgu::message("the path ", path, " is not valid"));
    }
    // a large buffer, since a file can be tens of gigabytes
    std::vector<char> buffer(1 << 20);
    std::ofstream output;
    output.rdbuf()->pubsetbuf(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    output.open(partial, std::ios::binary);
    // not removed, since this call did not create it
    if (!output) throw mgu::Error(mgu::message("the file ", path, ".partial could not be opened"));
    try
    {
        write(output);
        output.close();
        if (!output)
            throw mgu::Error(mgu::message("the file ", path, ".partial could not be written"));
        std::error_code renamed;
        std::filesystem::rename(partial, target, renamed);
        if (renamed)
            throw mgu::Error(mgu::message("the file ", path, ".partial could not be renamed to ",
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
mgu::CellValues cell_values(int value_count, const char * const * names, int values_size,
                            const double * values, std::size_t cell_count)
{
    if (value_count < 0)
        throw ArgumentError(mgu::message("the value count is ", value_count, ", not at least 0"));
    check_matches(values_size, static_cast<std::size_t>(value_count) * cell_count, "value",
                  "cells");
    mgu::CellValues result;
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

int mgu_grid_write_geojson(const MguGrid * grid, const char * path, int value_count,
                           const char * const * names, int values_size, const double * values)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(path, "path");
            const auto named =
                cell_values(value_count, names, values_size, values, grid->grid.cells.size());
            write_file(path, [&](std::ostream & output)
                       { mgu::write_geojson(output, grid->grid, named); });
        });
}

int mgu_write_vtk(const char * path, int vertex_count, const double * vertex_xy, int cell_count,
                  const int * corner_offsets, int corner_count, const int * corners,
                  const double * top, const double * bottom, int value_count,
                  const char * const * names, int values_size, const double * values)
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
            mgu::Prisms prisms;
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
            write_file(path, [&](std::ostream & output) { mgu::write_vtu(output, prisms, named); });
        });
}

int mgu_grid_write_disv(const MguGrid * grid, const char * path, int layer_count,
                        const double * top, const double * bottoms, const int * idomain)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(path, "path");
            check_pointer(top, "top");
            check_pointer(bottoms, "bottoms");
            if (layer_count < 1)
                throw ArgumentError(mgu::message("the layer count is ", layer_count,
                                                 ", but it must be at least 1"));
            const std::size_t cell_count = grid->grid.cells.size();
            const std::size_t value_count = static_cast<std::size_t>(layer_count) * cell_count;
            write_file(path,
                       [&](std::ostream & output)
                       {
                           mgu::write_disv(output, grid->grid, layer_count, {top, cell_count},
                                           {bottoms, value_count},
                                           idomain ? std::span<const int>(idomain, value_count)
                                                   : std::span<const int>());
                       });
        });
}

namespace
{

// Store cell pairs in a new handle.
MguCellPairs * store_pairs(std::vector<mgu::CellPair> cell_pairs)
{
    auto stored = std::make_unique<MguCellPairs>();
    stored->cell_pairs = std::move(cell_pairs);
    return stored.release();
}

// Store cell lengths in a new handle.
MguCellLengths * store(std::vector<mgu::CellLength> cell_lengths)
{
    auto stored = std::make_unique<MguCellLengths>();
    stored->cell_lengths = std::move(cell_lengths);
    return stored.release();
}

} // namespace

int mgu_grid_cells_along_line(const MguGrid * grid, int point_count, const double * point_xy,
                              MguCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            *cell_lengths =
                store(mgu::cells_along_line(grid->grid, copy_points(point_count, point_xy)));
        });
}

int mgu_grid_cells_on_segments(const MguGrid * grid, const MguMesh * mesh, int marker,
                               MguCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            check_pointer(mesh, "mesh");
            *cell_lengths = store(mgu::cells_on_segments(grid->grid, mesh->mesh, marker));
        });
}

int mgu_grid_cells_along_line_both_sides(const MguGrid * grid, int point_count,
                                         const double * point_xy, int both_sides,
                                         MguCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            *cell_lengths = store(mgu::cells_along_line(
                grid->grid, copy_points(point_count, point_xy), both_sides != 0));
        });
}

int mgu_grid_cells_on_segments_both_sides(const MguGrid * grid, const MguMesh * mesh, int marker,
                                          int both_sides, MguCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(grid, "grid");
            check_pointer(mesh, "mesh");
            *cell_lengths =
                store(mgu::cells_on_segments(grid->grid, mesh->mesh, marker, both_sides != 0));
        });
}

int mgu_grid_barrier_pairs(const MguGrid * grid, int point_count, const double * point_xy,
                           MguCellPairs ** cell_pairs)
{
    return call(
        [&]
        {
            check_pointer(cell_pairs, "cell pairs");
            *cell_pairs = nullptr;
            check_pointer(grid, "grid");
            const auto line = copy_points(point_count, point_xy);
            *cell_pairs =
                store_pairs(mgu::barrier_pairs(grid->grid, mgu::connect_cells(grid->grid), line));
        });
}

void mgu_cell_pairs_free(MguCellPairs * cell_pairs)
{
    delete cell_pairs;
}

int mgu_cell_pairs_count(const MguCellPairs * cell_pairs, int * count)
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

int mgu_cell_pairs(const MguCellPairs * cell_pairs, int count, int * left, int * right,
                   double * starts)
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

void mgu_cell_lengths_free(MguCellLengths * cell_lengths)
{
    delete cell_lengths;
}

int mgu_cell_lengths_count(const MguCellLengths * cell_lengths, int * count)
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

int mgu_cell_lengths(const MguCellLengths * cell_lengths, int count, int * cells, double * starts,
                     double * lengths)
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

int mgu_cell_lengths_on_shared_faces(const MguCellLengths * cell_lengths, int count, int * shared)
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

int mgu_grid_cells_at_points(const MguGrid * grid, int point_count, const double * point_xy,
                             int * cells)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            const auto points = copy_points(point_count, point_xy);
            if (point_count > 0) check_pointer(cells, "cell");
            const auto found = mgu::cells_at_points(grid->grid, points);
            std::copy(found.begin(), found.end(), cells);
        });
}

int mgu_grid_cell_connections(const MguGrid * grid, MguConnections ** connections)
{
    return call(
        [&]
        {
            check_pointer(connections, "connections");
            *connections = nullptr;
            check_pointer(grid, "grid");
            auto stored = std::make_unique<MguConnections>();
            stored->connections = mgu::connect_cells(grid->grid);
            *connections = stored.release();
        });
}

void mgu_connections_free(MguConnections * connections)
{
    delete connections;
}

int mgu_connections_count(const MguConnections * connections, int * cell_count,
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

int mgu_connections(const MguConnections * connections, int cell_count, int * offsets,
                    int connection_count, int * cells, double * distances, double * widths,
                    double * angles)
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

int mgu_grid_quality(const MguGrid * grid, int cell_count, double * smallest_angles, double * areas,
                     int connection_count, double * area_ratios, double * nonorthogonal_angles,
                     double * face_offsets, int * missed_faces)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_pointer(missed_faces, "missed face count");
            const auto quality = mgu::grid_quality(grid->grid);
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

int mgu_grid_values_at_centers(const MguGrid * grid, const MguMesh * mesh, int vertex_count,
                               const double * vertex_values, int cell_count, double * cell_values)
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
            const auto values = mgu::values_at_centers(
                grid->grid, mesh->mesh,
                std::vector<double>(vertex_values, vertex_values + vertex_count));
            std::copy(values.begin(), values.end(), cell_values);
        });
}

int mgu_grid_layers(const MguGrid * grid, int layer_count, int cell_count, const double * top,
                    const double * bottoms, const int * idomain, double minimum_thickness,
                    MguLayers ** layers)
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
                    mgu::message("the layer count is ", layer_count, ", not positive"));
            // before the copies, which read layer_count * cell_count values
            if (cell_count > 0 && layer_count > std::numeric_limits<int>::max() / cell_count)
                throw ArgumentError(
                    mgu::message(layer_count, " layers of ", cell_count, " cells are too many"));
            const std::size_t cells = static_cast<std::size_t>(cell_count);
            const std::size_t values = static_cast<std::size_t>(layer_count) * cells;
            if (cells > 0)
            {
                check_pointer(top, "top");
                check_pointer(bottoms, "bottom");
            }
            std::vector<int> domain;
            if (idomain != nullptr) domain.assign(idomain, idomain + values);
            auto stored = std::make_unique<MguLayers>();
            stored->layers = mgu::layer_grid(
                grid->grid, layer_count, std::vector<double>(top, top + cells),
                std::vector<double>(bottoms, bottoms + values), domain, minimum_thickness);
            stored->grid = grid->grid;
            *layers = stored.release();
        });
}

namespace
{

// The connections of the layers' grid, connected on the first call.
const mgu::Connections & layers_connections(const MguLayers * layers)
{
    if (!layers->connections)
    {
        try
        {
            layers->connections = mgu::connect_cells(layers->grid);
        }
        catch (const mgu::Error & error)
        {
            throw mgu::Error(mgu::message("the layers' connections: ", error.what()));
        }
    }
    return *layers->connections;
}

// The DISU data of layers, connected on the first call.
const mgu::Disu & layers_disu(const MguLayers * layers)
{
    if (!layers->disu)
        layers->disu = mgu::layer_disu(layers->grid, layers_connections(layers), layers->layers);
    return *layers->disu;
}

// Throw Error if the layers have full connectivity.
void check_layered(const MguLayers * layers, const char * what)
{
    if (layers->layers.full_connectivity)
        throw mgu::Error(mgu::message(what, " are not available with full connectivity"));
}

// The ghost nodes of layers, found on the first call.
const mgu::GhostNodes & layers_ghost_nodes(const MguLayers * layers)
{
    check_layered(layers, "ghost nodes");
    if (!layers->ghost_nodes)
        layers->ghost_nodes =
            mgu::layer_ghost_nodes(layers->grid, layers_connections(layers), layers->layers);
    return *layers->ghost_nodes;
}

} // namespace

namespace
{

// Copy a DISU grid's nodes out.
void put_disu_nodes(const mgu::Disu & d, int node_count, int * cells, double * top, double * bottom,
                    double * area)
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
void put_disu_connections(const mgu::Disu & d, int node_count, int * offsets, int connection_count,
                          int * nodes, int * directions, double * distances, double * widths,
                          double * angles)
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
void put_ghost_node_count(const mgu::GhostNodes & g, int * ghost_node_count, int * left_out)
{
    if (g.nodes.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw mgu::Error(mgu::message(g.nodes.size(), " ghost nodes are too many"));
    *ghost_node_count = static_cast<int>(g.nodes.size());
    *left_out = g.left_out;
}

// Copy the ghost nodes out.
void put_ghost_nodes(const mgu::GhostNodes & g, int ghost_node_count, int * cells, double * weights)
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

void mgu_layers_free(MguLayers * layers)
{
    delete layers;
}

int mgu_layers_with_elevations(const MguLayers * layers, int cell_count, const double * top,
                               int value_count, const double * bottoms, MguLayers ** result)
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
            auto stored = std::make_unique<MguLayers>();
            stored->grid = layers->grid;
            stored->connections = layers->connections;
            stored->layers = mgu::layers_with_elevations(
                layers->grid, layers->layers, std::vector<double>(top, top + cell_count),
                std::vector<double>(bottoms, bottoms + value_count));
            *result = stored.release();
        });
}

int mgu_layers_set_connectivity(MguLayers * layers, int connectivity)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            if (connectivity != MGU_LAYERED && connectivity != MGU_FULL)
                throw mgu::Error(
                    mgu::message("connectivity ", connectivity, " is not MGU_LAYERED or MGU_FULL"));
            layers->layers.full_connectivity = connectivity == MGU_FULL;
            layers->disu.reset();
        });
}

int mgu_layers_connectivity(const MguLayers * layers, int * connectivity)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_pointer(connectivity, "connectivity");
            *connectivity = layers->layers.full_connectivity ? MGU_FULL : MGU_LAYERED;
        });
}

int mgu_layers_set_ghost_node_tolerance(MguLayers * layers, double tolerance)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            if (!(tolerance >= 0.0 && tolerance < 1.0))
                throw mgu::Error(mgu::message("the ghost-node tolerance ", tolerance,
                                              " is not from 0 to below 1"));
            layers->layers.ghost_node_tolerance = tolerance;
            layers->ghost_nodes.reset();
        });
}

int mgu_layers_ghost_node_tolerance(const MguLayers * layers, double * tolerance)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_pointer(tolerance, "tolerance");
            *tolerance = layers->layers.ghost_node_tolerance;
        });
}

int mgu_layers_idomain(const MguLayers * layers, int value_count, int * idomain)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.idomain, value_count, idomain, "idomain value", "idomain",
                       "layers");
        });
}

int mgu_layers_bottoms(const MguLayers * layers, int value_count, double * bottoms)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.bottoms, value_count, bottoms, "bottom value", "bottom",
                       "layers");
        });
}

int mgu_layers_disu_count(const MguLayers * layers, int * node_count, int * connection_count)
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

int mgu_layers_disu_nodes(const MguLayers * layers, int node_count, int * cells, double * top,
                          double * bottom, double * area)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_nodes(layers_disu(layers), node_count, cells, top, bottom, area);
        });
}

int mgu_layers_cell_nodes(const MguLayers * layers, int value_count, int * nodes)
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

int mgu_layers_cells_at_points(const MguLayers * layers, int point_count, const double * point_xyz,
                               int * cells)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            const auto points = copy_points3(point_count, point_xyz);
            if (point_count > 0) check_pointer(cells, "cell");
            const auto found = mgu::layer_cells_at_points(layers->grid, layers->layers, points);
            std::copy(found.begin(), found.end(), cells);
        });
}

int mgu_layers_cells_along_line(const MguLayers * layers, int point_count, const double * point_xyz,
                                MguCellLengths ** cell_lengths)
{
    return call(
        [&]
        {
            check_pointer(cell_lengths, "cell lengths");
            *cell_lengths = nullptr;
            check_pointer(layers, "layers");
            *cell_lengths = store(mgu::layer_cells_along_line(
                layers->grid, layers->layers, copy_points3(point_count, point_xyz)));
        });
}

int mgu_layers_barrier_pairs(const MguLayers * layers, int point_count, const double * point_xy,
                             MguCellPairs ** cell_pairs)
{
    return call(
        [&]
        {
            check_pointer(cell_pairs, "cell pairs");
            *cell_pairs = nullptr;
            check_pointer(layers, "layers");
            const auto line = copy_points(point_count, point_xy);
            *cell_pairs = store_pairs(mgu::layer_barrier_pairs(
                layers->grid, layers_connections(layers), layers->layers, line));
        });
}

int mgu_layers_fault_pairs(const MguLayers * layers, int trace_count, const int * point_counts,
                           const double * point_xyz, MguCellPairs ** cell_pairs)
{
    return call(
        [&]
        {
            check_pointer(cell_pairs, "cell pairs");
            *cell_pairs = nullptr;
            check_pointer(layers, "layers");
            check_count(trace_count, "trace");
            if (trace_count > 0) check_pointer(point_counts, "point count");
            std::vector<std::vector<mgu::Point3>> traces;
            std::size_t first = 0;
            for (int i = 0; i < trace_count; i++)
            {
                check_count(point_counts[i], "point");
                traces.push_back(copy_points3(
                    point_counts[i], point_counts[i] > 0 ? point_xyz + 3 * first : point_xyz));
                first += static_cast<std::size_t>(point_counts[i]);
            }
            *cell_pairs = store_pairs(mgu::layer_fault_pairs(
                layers->grid, layers_connections(layers), layers->layers, traces));
        });
}

int mgu_layers_disu_connections(const MguLayers * layers, int node_count, int * offsets,
                                int connection_count, int * nodes, int * directions,
                                double * distances, double * widths, double * angles)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_connections(layers_disu(layers), node_count, offsets, connection_count, nodes,
                                 directions, distances, widths, angles);
        });
}

int mgu_layers_ghost_node_count(const MguLayers * layers, int * ghost_node_count, int * left_out)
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

int mgu_layers_ghost_nodes(const MguLayers * layers, int ghost_node_count, int * cells,
                           double * weights)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_ghost_nodes(layers_ghost_nodes(layers), ghost_node_count, cells, weights);
        });
}

int mgu_has_metis(void)
{
    return mgu::has_metis() ? 1 : 0;
}

int mgu_layers_balanced_submodels(const MguLayers * layers, int model_count, int cell_count,
                                  int * models)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_matches(cell_count, layers->grid.cells.size(), "cell", "layers");
            if (cell_count > 0) check_pointer(models, "submodel");
            const auto found =
                mgu::balanced_submodels(layers_connections(layers), layers->layers, model_count);
            std::copy(found.begin(), found.end(), models);
        });
}

int mgu_layers_balanced_submodels_grouped(const MguLayers * layers, int model_count, int cell_count,
                                          int group_count, const int * group_offsets,
                                          const int * group_cells, const int * weights,
                                          int * models)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            check_matches(cell_count, layers->grid.cells.size(), "cell", "layers");
            if (cell_count > 0) check_pointer(models, "submodel");
            if (group_count < 0)
                throw mgu::Error(mgu::message("the group count is ", group_count,
                                              ", but it must not be negative"));
            std::vector<std::vector<int>> together(static_cast<std::size_t>(group_count));
            if (group_count > 0)
            {
                check_pointer(group_offsets, "group offset");
                if (group_offsets[0] != 0) throw mgu::Error("the first group offset must be 0");
                for (int group = 0; group < group_count; group++)
                {
                    if (group_offsets[group + 1] < group_offsets[group])
                        throw mgu::Error(
                            mgu::message("the group offsets decrease at group ", group));
                    if (group_offsets[group + 1] > group_offsets[group])
                        check_pointer(group_cells, "group cell");
                    together[group].assign(group_cells + group_offsets[group],
                                           group_cells + group_offsets[group + 1]);
                }
            }
            std::vector<int> cell_weights;
            if (weights != nullptr) cell_weights.assign(weights, weights + cell_count);
            const auto found = mgu::balanced_submodels(layers_connections(layers), layers->layers,
                                                       model_count, together, cell_weights);
            std::copy(found.begin(), found.end(), models);
        });
}

int mgu_layers_split(const MguLayers * layers, int cell_count, const int * models,
                     MguSubmodels ** submodels)
{
    return call(
        [&]
        {
            check_pointer(submodels, "submodels");
            *submodels = nullptr;
            check_pointer(layers, "layers");
            check_matches(cell_count, layers->grid.cells.size(), "cell", "layers");
            if (cell_count > 0) check_pointer(models, "submodel");
            auto stored = std::make_unique<MguSubmodels>();
            stored->submodels =
                mgu::split_layers(layers->grid, layers_connections(layers), layers->layers,
                                  std::vector<int>(models, models + cell_count));
            *submodels = stored.release();
        });
}

int mgu_grid_cell_polygons(const MguGrid * grid, int polygon_count, const int * polygon_offsets,
                           const double * polygon_xy, int cell_count, int * polygons)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(polygons, "polygons");
            const auto chains = copy_chains(polygon_count, polygon_offsets, polygon_xy, "polygon");
            const auto found = mgu::cell_polygons(grid->grid, chains);
            std::copy(found.begin(), found.end(), polygons);
        });
}

void mgu_submodels_free(MguSubmodels * submodels)
{
    delete submodels;
}

namespace
{

// The submodel numbered model, checked.
const mgu::Submodel & submodel(const MguSubmodels * submodels, int model)
{
    check_pointer(submodels, "submodels");
    const auto & models = submodels->submodels.models;
    if (model < 0 || static_cast<std::size_t>(model) >= models.size())
        throw ArgumentError(mgu::message("submodel ", model, " is not one of the ", models.size()));
    return models[model];
}

// The exchange numbered exchange, checked.
const mgu::Exchange & exchange_of(const MguSubmodels * submodels, int exchange)
{
    check_pointer(submodels, "submodels");
    const auto & exchanges = submodels->submodels.exchanges;
    if (exchange < 0 || static_cast<std::size_t>(exchange) >= exchanges.size())
        throw ArgumentError(
            mgu::message("exchange ", exchange, " is not one of the ", exchanges.size()));
    return exchanges[exchange];
}

} // namespace

int mgu_submodels_count(const MguSubmodels * submodels, int * model_count, int * exchange_count)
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

int mgu_submodels_layers(const MguSubmodels * submodels, int model, MguLayers ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            const auto & part = submodel(submodels, model);
            auto stored = std::make_unique<MguLayers>();
            stored->grid = part.grid;
            stored->layers = part.layers;
            stored->connections = part.connections;
            stored->disu = part.disu;
            *layers = stored.release();
        });
}

int mgu_submodels_grid(const MguSubmodels * submodels, int model, MguGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            const auto & part = submodel(submodels, model);
            auto stored = std::make_unique<MguGrid>();
            stored->grid = part.grid;
            *grid = stored.release();
        });
}

int mgu_submodels_cells(const MguSubmodels * submodels, int model, int * cell_count, int * cells)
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

int mgu_submodels_exchange_count(const MguSubmodels * submodels, int exchange, int * first,
                                 int * second, int * count)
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

int mgu_submodels_exchange_ghost_nodes(const MguSubmodels * submodels, int exchange, int count,
                                       int * cells, double * weights, int * left_out)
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

int mgu_submodels_exchange_directions(const MguSubmodels * submodels, int exchange, int count,
                                      int * directions)
{
    return call(
        [&]
        {
            const auto & e = exchange_of(submodels, exchange);
            check_matches(count, e.directions.size(), "connection", "exchange");
            if (count > 0) check_pointer(directions, "direction");
            std::copy(e.directions.begin(), e.directions.end(), directions);
        });
}

int mgu_submodels_exchange(const MguSubmodels * submodels, int exchange, int count, int * cells1,
                           int * cells2, int * nodes1, int * nodes2, double * distances1,
                           double * distances2, double * widths, double * angles)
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

int mgu_grid_structured(int column_count, const double * delr, int row_count, const double * delc,
                        double x_origin, double y_origin, int parts, MguGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(mgu::message("the column and row counts are ", column_count,
                                                 " and ", row_count,
                                                 ", but each must be at least 1"));
            check_pointer(delr, "column spacing");
            check_pointer(delc, "row spacing");
            if (parts != 1 && parts != 2 && parts != 4)
                throw ArgumentError(
                    mgu::message("parts is ", parts, ", but it must be 1, 2, or 4"));
            auto stored = std::make_unique<MguGrid>();
            stored->grid = mgu::structured_grid(std::vector<double>(delr, delr + column_count),
                                                std::vector<double>(delc, delc + row_count),
                                                x_origin, y_origin,
                                                parts == 1   ? mgu::RectangleParts::WHOLE
                                                : parts == 2 ? mgu::RectangleParts::TWO
                                                             : mgu::RectangleParts::FOUR);
            *grid = stored.release();
        });
}

int mgu_grid_structured_domain(int column_count, const double * delr, int row_count,
                               const double * delc, double x_origin, double y_origin,
                               int polygon_count, const int * offsets, const double * xy,
                               const int * holes, MguGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(mgu::message("the column and row counts are ", column_count,
                                                 " and ", row_count,
                                                 ", but each must be at least 1"));
            check_pointer(delr, "column spacing");
            check_pointer(delc, "row spacing");
            if (polygon_count < 1)
                throw ArgumentError(mgu::message("the polygon count is ", polygon_count,
                                                 ", but at least 1 is needed"));
            check_pointer(offsets, "polygon offsets");
            check_pointer(xy, "polygon points");
            std::vector<mgu::DomainPolygon> domain;
            for (int i = 0; i < polygon_count; i++)
            {
                if (offsets[i] < 0 || offsets[i + 1] < offsets[i])
                    throw ArgumentError(mgu::message(
                        "the offsets of polygon ", i, " are ", offsets[i], " and ", offsets[i + 1],
                        ", but they must be at least 0 and not decrease"));
                mgu::DomainPolygon polygon;
                for (int k = offsets[i]; k < offsets[i + 1]; k++)
                    polygon.points.push_back({xy[2 * k], xy[2 * k + 1]});
                polygon.hole = holes != nullptr && holes[i] != 0;
                domain.push_back(std::move(polygon));
            }
            auto stored = std::make_unique<MguGrid>();
            stored->grid = mgu::domain_grid(std::vector<double>(delr, delr + column_count),
                                            std::vector<double>(delc, delc + row_count), x_origin,
                                            y_origin, domain);
            *grid = stored.release();
        });
}

int mgu_grid_quadtree(int column_count, const double * delr, int row_count, const double * delc,
                      double x_origin, double y_origin, int feature_count, const int * kinds,
                      const int * levels, const int * feature_offsets, const double * feature_xy,
                      int polygon_count, const int * offsets, const double * xy, const int * holes,
                      MguGrid ** grid)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            *grid = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(mgu::message("the column and row counts are ", column_count,
                                                 " and ", row_count,
                                                 ", but each must be at least 1"));
            check_pointer(delr, "column spacing");
            check_pointer(delc, "row spacing");
            if (feature_count < 0 || polygon_count < 0)
                throw ArgumentError("the feature and polygon counts must not be negative");
            std::vector<mgu::QuadtreeFeature> features;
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
                    throw ArgumentError(mgu::message("the kind of feature ", i, " is ", kinds[i],
                                                     ", not 0, 1, or 2"));
                if (feature_offsets[i] < 0 || feature_offsets[i + 1] < feature_offsets[i])
                    throw ArgumentError(mgu::message("the offsets of feature ", i, " decrease"));
                mgu::QuadtreeFeature feature;
                feature.kind = static_cast<mgu::QuadtreeFeature::Kind>(kinds[i]);
                feature.level = levels[i];
                for (int k = feature_offsets[i]; k < feature_offsets[i + 1]; k++)
                    feature.points.push_back({feature_xy[2 * k], feature_xy[2 * k + 1]});
                features.push_back(std::move(feature));
            }
            std::vector<mgu::DomainPolygon> domain;
            if (polygon_count > 0)
            {
                check_pointer(offsets, "polygon offsets");
                check_pointer(xy, "polygon points");
            }
            for (int i = 0; i < polygon_count; i++)
            {
                if (offsets[i] < 0 || offsets[i + 1] < offsets[i])
                    throw ArgumentError(mgu::message("the offsets of polygon ", i, " decrease"));
                mgu::DomainPolygon polygon;
                for (int k = offsets[i]; k < offsets[i + 1]; k++)
                    polygon.points.push_back({xy[2 * k], xy[2 * k + 1]});
                polygon.hole = holes != nullptr && holes[i] != 0;
                domain.push_back(std::move(polygon));
            }
            if (polygon_count > 0 &&
                std::none_of(domain.begin(), domain.end(),
                             [](const mgu::DomainPolygon & p) { return !p.hole; }))
                throw mgu::Error("the domain has no polygon");
            for (std::size_t i = 0; i < domain.size(); i++)
                if (domain[i].points.size() < 3)
                    throw mgu::Error(
                        mgu::message("polygon ", i, " of the domain has under 3 points"));
            auto stored = std::make_unique<MguGrid>();
            stored->grid = mgu::quadtree_grid(std::vector<double>(delr, delr + column_count),
                                              std::vector<double>(delc, delc + row_count), x_origin,
                                              y_origin, features, domain);
            *grid = stored.release();
        });
}

int mgu_grid_quadtree_layers(int column_count, const double * delr, int row_count,
                             const double * delc, double x_origin, double y_origin, int layer_count,
                             int feature_count, const int * feature_layers, const int * kinds,
                             const int * levels, const int * feature_offsets,
                             const double * feature_xy, int polygon_count, const int * offsets,
                             const double * xy, const int * holes, MguGrid ** grids)
{
    return call(
        [&]
        {
            check_pointer(grids, "grids");
            if (layer_count < 1)
                throw ArgumentError(
                    mgu::message("the layer count is ", layer_count, ", not positive"));
            for (int layer = 0; layer < layer_count; layer++) grids[layer] = nullptr;
            if (column_count < 1 || row_count < 1)
                throw ArgumentError(mgu::message("the column and row counts are ", column_count,
                                                 " and ", row_count,
                                                 ", but each must be at least 1"));
            check_pointer(delr, "column spacing");
            check_pointer(delc, "row spacing");
            if (feature_count < 0 || polygon_count < 0)
                throw ArgumentError("the feature and polygon counts must not be negative");
            std::vector<std::vector<mgu::QuadtreeFeature>> features(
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
                    throw ArgumentError(mgu::message("the kind of feature ", i, " is ", kinds[i],
                                                     ", not 0, 1, or 2"));
                if (feature_offsets[i] < 0 || feature_offsets[i + 1] < feature_offsets[i])
                    throw ArgumentError(mgu::message("the offsets of feature ", i, " decrease"));
                mgu::QuadtreeFeature feature;
                feature.kind = static_cast<mgu::QuadtreeFeature::Kind>(kinds[i]);
                feature.level = levels[i];
                for (int k = feature_offsets[i]; k < feature_offsets[i + 1]; k++)
                    feature.points.push_back({feature_xy[2 * k], feature_xy[2 * k + 1]});
                if (feature_layers[i] < 0 || feature_layers[i] >= layer_count)
                    throw ArgumentError(mgu::message("the layer of feature ", i, " is ",
                                                     feature_layers[i], ", not 0 to ",
                                                     layer_count - 1));
                features[feature_layers[i]].push_back(std::move(feature));
            }
            std::vector<mgu::DomainPolygon> domain;
            if (polygon_count > 0)
            {
                check_pointer(offsets, "polygon offsets");
                check_pointer(xy, "polygon points");
            }
            for (int i = 0; i < polygon_count; i++)
            {
                if (offsets[i] < 0 || offsets[i + 1] < offsets[i])
                    throw ArgumentError(mgu::message("the offsets of polygon ", i, " decrease"));
                mgu::DomainPolygon polygon;
                for (int k = offsets[i]; k < offsets[i + 1]; k++)
                    polygon.points.push_back({xy[2 * k], xy[2 * k + 1]});
                polygon.hole = holes != nullptr && holes[i] != 0;
                domain.push_back(std::move(polygon));
            }
            if (polygon_count > 0 &&
                std::none_of(domain.begin(), domain.end(),
                             [](const mgu::DomainPolygon & p) { return !p.hole; }))
                throw mgu::Error("the domain has no polygon");
            for (std::size_t i = 0; i < domain.size(); i++)
                if (domain[i].points.size() < 3)
                    throw mgu::Error(
                        mgu::message("polygon ", i, " of the domain has under 3 points"));
            auto built = mgu::quadtree_layer_grids(std::vector<double>(delr, delr + column_count),
                                                   std::vector<double>(delc, delc + row_count),
                                                   x_origin, y_origin, features, domain);
            std::vector<std::unique_ptr<MguGrid>> stored;
            for (auto & layer_grid : built)
            {
                stored.push_back(std::make_unique<MguGrid>());
                stored.back()->grid = std::move(layer_grid);
            }
            for (int layer = 0; layer < layer_count; layer++)
                grids[layer] = stored[layer].release();
        });
}

int mgu_graded_spacing(double start, double end, int feature_count, const double * lows,
                       const double * highs, double smallest, double growth, double largest,
                       int capacity, double * widths, int * width_count)
{
    return call(
        [&]
        {
            check_pointer(width_count, "width count");
            *width_count = 0;
            if (feature_count < 0)
                throw ArgumentError(
                    mgu::message("the feature count is ", feature_count, ", negative"));
            if (feature_count > 0)
            {
                check_pointer(lows, "feature lows");
                check_pointer(highs, "feature highs");
            }
            std::vector<std::pair<double, double>> features;
            for (int i = 0; i < feature_count; i++) features.push_back({lows[i], highs[i]});
            const std::vector<double> found =
                mgu::graded_spacing(start, end, features, smallest, growth, largest);
            if (found.size() > static_cast<std::size_t>(INT_MAX))
                throw mgu::Error("there are too many widths");
            if (widths != nullptr)
            {
                if (capacity < static_cast<int>(found.size()))
                    throw ArgumentError(mgu::message("there are ", found.size(),
                                                     " widths, but room for ", capacity));
                std::copy(found.begin(), found.end(), widths);
            }
            *width_count = static_cast<int>(found.size());
        });
}

int mgu_grids_merge(int grid_count, const MguGrid * const * grids, double tolerance,
                    MguGrid ** merged)
{
    return call(
        [&]
        {
            check_pointer(merged, "merged grid");
            *merged = nullptr;
            if (grid_count < 1)
                throw ArgumentError(
                    mgu::message("the grid count is ", grid_count, ", not positive"));
            check_pointer(grids, "grids");
            std::vector<mgu::Grid> pieces;
            for (int i = 0; i < grid_count; i++)
            {
                check_pointer(grids[i], "grid");
                pieces.push_back(grids[i]->grid);
            }
            auto stored = std::make_unique<MguGrid>();
            stored->grid = mgu::merge_grids(pieces, tolerance);
            *merged = stored.release();
        });
}

int mgu_grid_set_attributes(MguGrid * grid, int attribute_count, int value_count,
                            const double * attributes)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            if (attribute_count < 0)
                throw ArgumentError(
                    mgu::message("the attribute count is ", attribute_count, ", not at least 0"));
            check_matches(value_count,
                          grid->grid.cells.size() * static_cast<std::size_t>(attribute_count),
                          "attribute value", "grid");
            if (value_count > 0) check_pointer(attributes, "attribute");
            std::vector<double> values(attributes, attributes + value_count);
            for (const double value : values)
                if (!std::isfinite(value)) throw mgu::Error("an attribute is not finite");
            grid->grid.attribute_count = attribute_count;
            grid->grid.attributes = std::move(values);
        });
}

int mgu_grid_rotate(MguGrid * grid, double x_origin, double y_origin, double angle)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            if (!std::isfinite(x_origin) || !std::isfinite(y_origin) || !std::isfinite(angle))
                throw ArgumentError(mgu::message("the origin and the angle must be finite, not ",
                                                 x_origin, ", ", y_origin, ", and ", angle));
            // a multiple of 90 degrees turns exactly
            const double turns = std::fmod(angle / 90.0, 4.0);
            double c = std::cos(angle * std::numbers::pi / 180.0);
            double s = std::sin(angle * std::numbers::pi / 180.0);
            if (turns == std::round(turns))
            {
                const long quarter = ((std::lround(turns) % 4) + 4) % 4;
                c = quarter == 0 ? 1.0 : quarter == 2 ? -1.0 : 0.0;
                s = quarter == 1 ? 1.0 : quarter == 3 ? -1.0 : 0.0;
            }
            const auto turn = [&](mgu::Point & p)
            {
                const double dx = p.x - x_origin, dy = p.y - y_origin;
                p = {x_origin + c * dx - s * dy, y_origin + s * dx + c * dy};
            };
            for (mgu::Point & p : grid->grid.vertices) turn(p);
            for (mgu::Point & p : grid->grid.centers) turn(p);
        });
}

int mgu_grid_set_vertex_cells(MguGrid * grid, int cell_count, const int * vertex_cells)
{
    return call(
        [&]
        {
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(vertex_cells, "vertex cell value");
            std::vector<int> values(vertex_cells, vertex_cells + cell_count);
            for (int cell = 0; cell < cell_count; cell++)
                if (values[cell] != 0 && values[cell] != 1)
                    throw ArgumentError(mgu::message("cell ", cell, " has a vertex cell value of ",
                                                     values[cell], ", not 0 or 1"));
            grid->grid.vertex_cells = std::move(values);
        });
}

int mgu_grid_set_sources(MguGrid * grid, int cell_count, const int * sources)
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
                    throw ArgumentError(mgu::message("cell ", cell, " has a source of ",
                                                     values[cell], ", not -1 or more"));
            grid->grid.sources = std::move(values);
        });
}

int mgu_grid_split(const MguGrid * grid, int cell_count, const int * levels, MguGrid ** result)
{
    return call(
        [&]
        {
            check_pointer(result, "result");
            *result = nullptr;
            check_pointer(grid, "grid");
            check_matches(cell_count, grid->grid.cells.size(), "cell", "grid");
            if (cell_count > 0) check_pointer(levels, "level");
            auto stored = std::make_unique<MguGrid>();
            stored->grid =
                mgu::split_grid(grid->grid, std::vector<int>(levels, levels + cell_count)).grid;
            *result = stored.release();
        });
}

int mgu_grid_split_layers(const MguGrid * grid, int layer_count, int cell_count, const int * levels,
                          int top_count, const double * top, int value_count,
                          const double * bottoms, const int * idomain, double minimum_thickness,
                          MguLayerGrids ** layers)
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
                    mgu::message("the layer count is ", layer_count, ", not positive"));
            if (cell_count > 0 && layer_count > std::numeric_limits<int>::max() / cell_count)
                throw ArgumentError(
                    mgu::message(layer_count, " layers of ", cell_count, " cells are too many"));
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
            auto stored = std::make_unique<MguLayerGrids>();
            stored->layers = mgu::split_layers(
                grid->grid, layer_levels, std::vector<double>(top, top + top_count),
                std::vector<double>(bottoms, bottoms + value_count), domain, minimum_thickness);
            *layers = stored.release();
        });
}

int mgu_voronoi_layers(int layer_count, const MguGrid * const * grids, int top_count,
                       const double * top, int value_count, const double * bottoms,
                       const int * idomain, double minimum_thickness, MguLayerGrids ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            if (layer_count < 1)
                throw ArgumentError(
                    mgu::message("the layer count is ", layer_count, ", not positive"));
            if (top_count < 0 || value_count < 0) throw ArgumentError("a count is negative");
            check_pointer(grids, "grids");
            std::vector<mgu::Grid> layer_grids;
            for (int layer = 0; layer < layer_count; layer++)
            {
                check_pointer(grids[layer], "grid");
                layer_grids.push_back(grids[layer]->grid);
            }
            if (top_count > 0) check_pointer(top, "top");
            if (value_count > 0) check_pointer(bottoms, "bottom");
            std::vector<int> domain;
            if (idomain != nullptr) domain.assign(idomain, idomain + value_count);
            auto stored = std::make_unique<MguLayerGrids>();
            stored->layers = mgu::voronoi_layers(
                layer_grids, std::vector<double>(top, top + top_count),
                std::vector<double>(bottoms, bottoms + value_count), domain, minimum_thickness);
            *layers = stored.release();
        });
}

int mgu_stacked_layers(int layer_count, const MguGrid * const * grids, int top_count,
                       const double * top, int value_count, const double * bottoms,
                       const int * idomain, double minimum_thickness, MguLayerGrids ** layers)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            *layers = nullptr;
            if (layer_count < 1)
                throw ArgumentError(
                    mgu::message("the layer count is ", layer_count, ", not positive"));
            if (top_count < 0 || value_count < 0) throw ArgumentError("a count is negative");
            check_pointer(grids, "grids");
            std::vector<mgu::Grid> layer_grids;
            for (int layer = 0; layer < layer_count; layer++)
            {
                check_pointer(grids[layer], "grid");
                layer_grids.push_back(grids[layer]->grid);
            }
            if (top_count > 0) check_pointer(top, "top");
            if (value_count > 0) check_pointer(bottoms, "bottom");
            std::vector<int> domain;
            if (idomain != nullptr) domain.assign(idomain, idomain + value_count);
            auto stored = std::make_unique<MguLayerGrids>();
            stored->layers = mgu::stacked_layers(
                layer_grids, std::vector<double>(top, top + top_count),
                std::vector<double>(bottoms, bottoms + value_count), domain, minimum_thickness);
            *layers = stored.release();
        });
}

void mgu_layer_grids_free(MguLayerGrids * layers)
{
    delete layers;
}

namespace
{

// The connections of each layer's grid, connected on the first call.
const std::vector<mgu::Connections> & split_connections(const MguLayerGrids * layers)
{
    if (!layers->connections)
    {
        std::vector<mgu::Connections> connections;
        for (std::size_t layer = 0; layer < layers->layers.grids.size(); layer++)
        {
            try
            {
                connections.push_back(mgu::connect_cells(layers->layers.grids[layer].grid));
            }
            catch (const mgu::Error & error)
            {
                throw mgu::Error(
                    mgu::message("the connections of layer ", layer, ": ", error.what()));
            }
        }
        layers->connections = std::move(connections);
    }
    return *layers->connections;
}

const mgu::Disu & layer_grids_disu(const MguLayerGrids * layers)
{
    if (!layers->disu)
        layers->disu = mgu::layer_grids_disu(layers->layers, split_connections(layers));
    return *layers->disu;
}

const mgu::GhostNodes & layer_grids_ghost_nodes(const MguLayerGrids * layers)
{
    if (!layers->ghost_nodes)
        layers->ghost_nodes =
            mgu::layer_grids_ghost_nodes(layers->layers, split_connections(layers));
    return *layers->ghost_nodes;
}

} // namespace

int mgu_layer_grids_count(const MguLayerGrids * layers, int * layer_count, int * value_count)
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

int mgu_layer_grids_cell_counts(const MguLayerGrids * layers, int layer_count, int * cell_counts)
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

int mgu_layer_grids_grid(const MguLayerGrids * layers, int layer, MguGrid ** grid)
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
                    mgu::message("layer ", layer, " is not 0 to ", layer_count - 1));
            auto stored = std::make_unique<MguGrid>();
            stored->grid = layers->layers.grids[layer].grid;
            *grid = stored.release();
        });
}

int mgu_layer_grids_base_cells(const MguLayerGrids * layers, int value_count, int * base_cells)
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

int mgu_layer_grids_idomain(const MguLayerGrids * layers, int value_count, int * idomain)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.idomain, value_count, idomain, "value", "idomain", "layers");
        });
}

int mgu_layer_grids_bottoms(const MguLayerGrids * layers, int value_count, double * bottoms)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.bottom, value_count, bottoms, "value", "bottom", "layers");
        });
}

int mgu_layer_grids_top(const MguLayerGrids * layers, int value_count, double * top)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_values(layers->layers.top, value_count, top, "value", "top", "layers");
        });
}

int mgu_layer_grids_disu_count(const MguLayerGrids * layers, int * node_count,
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

int mgu_layer_grids_disu_nodes(const MguLayerGrids * layers, int node_count, int * cells,
                               double * top, double * bottom, double * area)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_nodes(layer_grids_disu(layers), node_count, cells, top, bottom, area);
        });
}

int mgu_layer_grids_disu_connections(const MguLayerGrids * layers, int node_count, int * offsets,
                                     int connection_count, int * nodes, int * directions,
                                     double * distances, double * widths, double * angles)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_disu_connections(layer_grids_disu(layers), node_count, offsets, connection_count,
                                 nodes, directions, distances, widths, angles);
        });
}

int mgu_layer_grids_ghost_node_count(const MguLayerGrids * layers, int * ghost_node_count,
                                     int * left_out)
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

int mgu_layer_grids_ghost_nodes(const MguLayerGrids * layers, int ghost_node_count, int * cells,
                                double * weights)
{
    return call(
        [&]
        {
            check_pointer(layers, "layers");
            put_ghost_nodes(layer_grids_ghost_nodes(layers), ghost_node_count, cells, weights);
        });
}
