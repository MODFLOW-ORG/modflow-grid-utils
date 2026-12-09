// Helpers the C++ tests share: the message of an Error, and the segments of
// a mesh on a line.

#ifndef MGU_TEST_HELPERS_HPP
#define MGU_TEST_HELPERS_HPP

#include <cmath>
#include <string>

#include "error.hpp"
#include "mesh.hpp"

namespace test_helpers
{

// the distance from a line within which a point is on it
constexpr double ON_LINE_TOLERANCE = 1e-9;

// The message of the Error an action throws, or an empty string.
template <typename Action> std::string error_message(Action && action)
{
    try
    {
        action();
    }
    catch (const mgu::Error & error)
    {
        return error.what();
    }
    return "";
}

// Whether a point lies on the segment from start to end.
inline bool on_segment(const mgu::Point & point, const mgu::Point & start, const mgu::Point & end)
{
    const double dx = end.x - start.x, dy = end.y - start.y;
    const double length = std::hypot(dx, dy);
    const double cross = (point.x - start.x) * dy - (point.y - start.y) * dx;
    const double along = ((point.x - start.x) * dx + (point.y - start.y) * dy) / length;
    return std::abs(cross) / length < ON_LINE_TOLERANCE && along > -ON_LINE_TOLERANCE &&
           along < length + ON_LINE_TOLERANCE;
}

// The length of the mesh's segments that lie on the line from start to end.
inline double length_on(const mgu::Mesh & mesh, const mgu::Point & start, const mgu::Point & end)
{
    double length = 0.0;
    for (const auto & segment : mesh.segments)
    {
        const mgu::Point & first = mesh.vertices[segment[0]];
        const mgu::Point & second = mesh.vertices[segment[1]];
        if (on_segment(first, start, end) && on_segment(second, start, end))
            length += std::hypot(second.x - first.x, second.y - first.y);
    }
    return length;
}

} // namespace test_helpers

#endif
