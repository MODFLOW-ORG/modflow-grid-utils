// Meshes and checks the C++ tests of layers, ghost nodes, refining, and
// improving share.

#ifndef TRIANGLE_UTILS_TEST_MESHES_HPP
#define TRIANGLE_UTILS_TEST_MESHES_HPP

#include <gtest/gtest.h>

#include "geometry.hpp"
#include "mesh.hpp"

namespace test_meshes
{

// A rectangle 10 by 4 meshed with conforming Delaunay triangles.
inline triangle_utils::Mesh rectangle_mesh()
{
    triangle_utils::Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 4.0}, {0.0, 4.0}}, 0.0, 1});
    triangle_utils::MeshOptions options;
    options.maximum_area = 1.0;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    return triangle_utils::generate_mesh(geometry, options);
}

// A plane, linear in x and y.
inline double plane(const triangle_utils::Point & p)
{
    return 10.0 + 0.3 * p.x - 0.2 * p.y;
}

// Check that a mesh is consistent and covers an area, within a fraction
// tolerance of it.
inline void check_mesh(const triangle_utils::Mesh & mesh, double area, double tolerance)
{
    triangle_utils::check_sizes(mesh);
    triangle_utils::check_triangles(mesh);
    triangle_utils::check_neighbors(mesh);
    EXPECT_NEAR(triangle_utils::total_area(mesh), area, tolerance * area);
}

} // namespace test_meshes

#endif
