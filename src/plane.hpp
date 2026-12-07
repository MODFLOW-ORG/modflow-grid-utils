// Plane geometry of points: midpoints, cross products, angles, circumcenters,
// and areas.

#ifndef TRIANGLE_UTILS_PLANE_HPP
#define TRIANGLE_UTILS_PLANE_HPP

#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

#include "mesh.hpp"

namespace triangle_utils
{

inline Point midpoint(const Point & a, const Point & b)
{
    return {0.5 * (a.x + b.x), 0.5 * (a.y + b.y)};
}

// Twice the signed area of the triangle a, b, c.
inline double cross(const Point & a, const Point & b, const Point & c)
{
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

// The angle in degrees at a between b and c.
inline double angle_at(const Point & a, const Point & b, const Point & c)
{
    const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - a.x, vy = c.y - a.y;
    return std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy) * 180.0 / std::numbers::pi;
}

inline Point circumcenter(const Point & a, const Point & b, const Point & c)
{
    // relative to a, which keeps large coordinates from losing precision
    const double bx = b.x - a.x, by = b.y - a.y, cx = c.x - a.x, cy = c.y - a.y;
    const double twice = 2.0 * (bx * cy - by * cx);
    const double b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    return {a.x + (cy * b2 - by * c2) / twice, a.y + (bx * c2 - cx * b2) / twice};
}

// Twice the signed area of the polygon of the given corners of points,
// positive when counterclockwise.
template <typename Corners>
double twice_area(const std::vector<Point> & points, const Corners & corners)
{
    // relative to the first corner, so large coordinates keep their digits
    const Point & o = points[corners[0]];
    double sum = 0.0;
    for (std::size_t i = 1; i + 1 < corners.size(); i++)
    {
        const Point & a = points[corners[i]];
        const Point & b = points[corners[i + 1]];
        sum += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
    }
    return sum;
}

// Twice the signed area of a polygon, positive when counterclockwise.
inline double twice_area(const std::vector<Point> & polygon)
{
    double sum = 0.0;
    for (std::size_t i = 1; i + 1 < polygon.size(); i++)
    {
        const Point & o = polygon[0];
        const Point & a = polygon[i];
        const Point & b = polygon[i + 1];
        sum += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
    }
    return sum;
}

} // namespace triangle_utils

#endif
