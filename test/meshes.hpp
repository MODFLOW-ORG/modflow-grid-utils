// Meshes and checks the C++ tests of layers, ghost nodes, refining, and
// improving share.

#ifndef MGU_TEST_MESHES_HPP
#define MGU_TEST_MESHES_HPP

#include <gtest/gtest.h>

#include "geometry.hpp"
#include "mesh.hpp"

namespace test_meshes
{

// A rectangle 10 by 4 meshed with conforming Delaunay triangles.
inline mgu::Mesh rectangle_mesh()
{
    mgu::Geometry geometry;
    geometry.polygons.push_back({{{0.0, 0.0}, {10.0, 0.0}, {10.0, 4.0}, {0.0, 4.0}}, 0.0, 1});
    mgu::MeshOptions options;
    options.maximum_area = 1.0;
    options.minimum_angle = 28.0;
    options.conforming_delaunay = true;
    return mgu::generate_mesh(geometry, options);
}

// A plane, linear in x and y.
inline double plane(const mgu::Point & p)
{
    return 10.0 + 0.3 * p.x - 0.2 * p.y;
}

// Check that a mesh is consistent and covers an area, within a fraction
// tolerance of it.
inline void check_mesh(const mgu::Mesh & mesh, double area, double tolerance)
{
    mgu::check_sizes(mesh);
    mgu::check_triangles(mesh);
    mgu::check_neighbors(mesh);
    EXPECT_NEAR(mgu::total_area(mesh), area, tolerance * area);
}

} // namespace test_meshes

#endif
