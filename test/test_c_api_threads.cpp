// Tests calling the C API from several threads at once: each thread meshes
// and refines with the maximum angle test, and reads back only its own
// warnings and error.

#include <string>
#include <thread>
#include <vector>

#include <gtest/gtest.h>

#include "mgu.h"

namespace
{

constexpr int THREADS = 4;
constexpr int REPEATS = 20;

// Mesh a square with thread + 1 points outside it, then refine it; the
// failures this thread saw.
std::vector<std::string> run(int thread)
{
    std::vector<std::string> failures;
    const double square[] = {0.0, 0.0, 10.0, 0.0, 10.0, 10.0, 0.0, 10.0};
    std::vector<double> outside;
    for (int i = 0; i <= thread; i++)
    {
        outside.push_back(20.0 + i);
        outside.push_back(5.0);
    }
    for (int repeat = 0; repeat < REPEATS; repeat++)
    {
        MguGeometry * geometry = nullptr;
        MguMesh * mesh = nullptr;
        MguMesh * refined = nullptr;
        if (mgu_geometry_create(&geometry) != MGU_OK ||
            mgu_geometry_add_polygon(geometry, 4, square, 0.0, 1) != MGU_OK ||
            mgu_geometry_add_points(geometry, thread + 1, outside.data()) != MGU_OK ||
            mgu_mesh_generate(geometry, 1.0, 20.0, 0.0, 0, &mesh) != MGU_OK)
            failures.push_back(std::string("meshing failed: ") + mgu_last_error());
        else if (mgu_warning_count() != thread + 1)
            failures.push_back("warnings: " + std::to_string(mgu_warning_count()));
        else if (mgu_mesh_refine(mesh, 0.5, 0.0, 100.0, 1000, 0, &refined) != MGU_OK)
            failures.push_back(std::string("refining failed: ") + mgu_last_error());
        else if (mgu_set_threads(-(thread + 1)) == MGU_OK ||
                 std::string(mgu_last_error()).find(std::to_string(-(thread + 1))) ==
                     std::string::npos)
            failures.push_back(std::string("error: ") + mgu_last_error());
        mgu_mesh_free(refined);
        mgu_mesh_free(mesh);
        mgu_geometry_free(geometry);
    }
    return failures;
}

} // namespace

TEST(CApiThreads, ConcurrentCalls)
{
    std::vector<std::vector<std::string>> failures(THREADS);
    std::vector<std::thread> running;
    for (int thread = 0; thread < THREADS; thread++)
        running.emplace_back([&failures, thread] { failures[thread] = run(thread); });
    for (auto & thread : running) thread.join();
    for (int thread = 0; thread < THREADS; thread++)
        for (const auto & failure : failures[thread])
            ADD_FAILURE() << "thread " << thread << ": " << failure;
}
