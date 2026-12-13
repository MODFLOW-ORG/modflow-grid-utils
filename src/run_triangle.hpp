// Calls to Triangle that report its errors as exceptions.

#ifndef MGU_RUN_TRIANGLE_HPP
#define MGU_RUN_TRIANGLE_HPP

#include <mutex>
#include <string>

#include "mesh.hpp"

namespace mgu
{

// A lock on Triangle, whose state is shared by every thread; run_triangle
// takes it, and a caller that sets Triangle's state first takes it before.
std::unique_lock<std::recursive_mutex> lock_triangle();

// Run Triangle quietly (Q is added to the switches). Throws Error with
// Triangle's reason if it fails, or std::bad_alloc if it runs out of memory;
// output and voronoi are then not valid.
void run_triangle(const std::string & switches, triangulateio & input, TriangleOutput & output,
                  TriangleOutput * voronoi = nullptr);

// A positive number for Triangle's switches, in fixed notation with 17
// significant digits, since Triangle reads only digits and a point there.
std::string switch_number(double value);

} // namespace mgu

#endif
