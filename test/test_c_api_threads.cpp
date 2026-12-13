// Tests calling the C API from several threads at once: each thread meshes
// and refines with its own number of maximum angle splits, gets the mesh a
// call on one thread gets, and reads back only its own warnings and error.

#include <string>
#include <thread>
#include <vector>

#include <gtest/gtest.h>

#include "mgu.h"

namespace
{

constexpr int THREADS = 4;
constexpr int REPEATS = 20;

// The triangles of a square meshed with thread + 1 points outside it and
// refined with 2 * thread + 1 maximum angle splits, or -1 after a failure;
// failures gets what this thread saw.
int run_once(int thread, std::vector<std::string> & failures)
{
    const double square[] = {0.0, 0.0, 10.0, 0.0, 10.0, 10.0, 0.0, 10.0};
    std::vector<double> outside;
    for (int i = 0; i <= thread; i++)
    {
        outside.push_back(20.0 + i);
        outside.push_back(5.0);
    }
    MguGeometry * geometry = nullptr;
    MguMesh * mesh = nullptr;
    MguMesh * refined = nullptr;
    int vertex_count = 0;
    int triangle_count = -1;
    if (mgu_geometry_create(&geometry) != MGU_OK ||
        mgu_geometry_add_polygon(geometry, 4, square, 0.0, 1) != MGU_OK ||
        mgu_geometry_add_points(geometry, thread + 1, outside.data()) != MGU_OK ||
        mgu_mesh_generate(geometry, 1.0, 20.0, 0.0, 0, &mesh) != MGU_OK)
        failures.push_back(std::string("meshing failed: ") + mgu_last_error());
    else if (mgu_warning_count() != thread + 1)
        failures.push_back("warnings: " + std::to_string(mgu_warning_count()));
    else if (mgu_mesh_refine(mesh, 0.0, 0.0, 70.0, 2 * thread + 1, 0, &refined) != MGU_OK ||
             mgu_mesh_counts(refined, &vertex_count, &triangle_count) != MGU_OK)
        failures.push_back(std::string("refining failed: ") + mgu_last_error());
    else if (mgu_set_threads(-(thread + 1)) == MGU_OK ||
             std::string(mgu_last_error()).find(std::to_string(-(thread + 1))) == std::string::npos)
        failures.push_back(std::string("error: ") + mgu_last_error());
    mgu_mesh_free(refined);
    mgu_mesh_free(mesh);
    mgu_geometry_free(geometry);
    return triangle_count;
}

// Run REPEATS times, checking the triangles against expected; the failures.
std::vector<std::string> run(int thread, int expected)
{
    std::vector<std::string> failures;
    for (int repeat = 0; repeat < REPEATS; repeat++)
    {
        const int triangles = run_once(thread, failures);
        if (triangles != expected)
            failures.push_back("triangles: " + std::to_string(triangles) + ", not " +
                               std::to_string(expected));
    }
    return failures;
}

} // namespace

TEST(CApiThreads, ConcurrentCalls)
{
    // each thread's mesh from a call on this thread alone
    std::vector<int> expected(THREADS);
    std::vector<std::string> serial;
    for (int thread = 0; thread < THREADS; thread++) expected[thread] = run_once(thread, serial);
    for (const auto & failure : serial) ADD_FAILURE() << failure;
    for (int thread = 1; thread < THREADS; thread++)
        EXPECT_NE(expected[thread], expected[0]) << "the splits do not change the mesh";
    std::vector<std::vector<std::string>> failures(THREADS);
    std::vector<std::thread> running;
    for (int thread = 0; thread < THREADS; thread++)
        running.emplace_back([&failures, &expected, thread]
                             { failures[thread] = run(thread, expected[thread]); });
    for (auto & thread : running) thread.join();
    for (int thread = 0; thread < THREADS; thread++)
        for (const auto & failure : failures[thread])
            ADD_FAILURE() << "thread " << thread << ": " << failure;
}
