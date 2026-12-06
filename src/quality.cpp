// The quality of a grid's cells and of the connections between them.

#include "quality.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>

#include "connections.hpp"

namespace triangle_utils
{

namespace
{

constexpr double DEGREES = 180.0 / std::numbers::pi;
// how far past a face's end, as a fraction of its width, the line joining
// the centers must cross to miss it; a boundary cell's line meets the end
constexpr double MISS_FRACTION = 1e-9;

} // namespace

GridQuality grid_quality(const Grid & grid)
{
    check_grid(grid);
    GridQuality quality;
    const std::size_t cell_count = grid.cells.size();
    quality.smallest_angles.assign(cell_count, 0.0);
    quality.areas.assign(cell_count, 0.0);
    for (std::size_t cell = 0; cell < cell_count; cell++)
    {
        // the distinct corners, since a corner may repeat
        std::vector<Point> corners;
        for (const int vertex : grid.cells[cell])
        {
            const Point & point = grid.vertices[vertex];
            if (corners.empty() || point.x != corners.back().x || point.y != corners.back().y)
                corners.push_back(point);
        }
        while (corners.size() > 1 && corners.front().x == corners.back().x &&
               corners.front().y == corners.back().y)
            corners.pop_back();
        double twice_area = 0.0;
        for (std::size_t i = 0; i < corners.size(); i++)
        {
            const Point & a = corners[i];
            const Point & b = corners[(i + 1) % corners.size()];
            const Point & o = corners[0];
            twice_area += (a.x - o.x) * (b.y - o.y) - (b.x - o.x) * (a.y - o.y);
        }
        const double sign = twice_area > 0.0 ? 1.0 : -1.0;
        quality.areas[cell] = 0.5 * std::abs(twice_area);
        double smallest = 360.0;
        for (std::size_t i = 0; i < corners.size(); i++)
        {
            const Point & before = corners[(i + corners.size() - 1) % corners.size()];
            const Point & at = corners[i];
            const Point & after = corners[(i + 1) % corners.size()];
            const double ux = before.x - at.x, uy = before.y - at.y;
            const double vx = after.x - at.x, vy = after.y - at.y;
            // the angle from the next side to the previous one, inside the cell
            double angle = std::atan2(sign * (vx * uy - vy * ux), vx * ux + vy * uy) * DEGREES;
            if (angle < 0.0) angle += 360.0;
            smallest = std::min(smallest, angle);
        }
        quality.smallest_angles[cell] = smallest;
    }

    visit_faces(
        grid,
        [&](const Face & face)
        {
            const Point & here = grid.centers[face.cell];
            const Point & there = grid.centers[face.other];
            const double larger = std::max(quality.areas[face.cell], quality.areas[face.other]);
            const double smaller = std::min(quality.areas[face.cell], quality.areas[face.other]);
            quality.area_ratios.push_back(larger / smaller);
            const double dx = there.x - here.x, dy = there.y - here.y;
            const double along = dx * face.normal.x + dy * face.normal.y;
            const double across = dx * face.normal.y - dy * face.normal.x;
            quality.nonorthogonal_angles.push_back(std::atan2(std::abs(across), along) * DEGREES);
            // the fraction of the way from this center to the other where
            // the line joining them crosses the face, which must be between
            const double reach =
                (face.middle.x - here.x) * face.normal.x + (face.middle.y - here.y) * face.normal.y;
            const double t = reach / along;
            if (!(along > 0.0 && t > 0.0 && t < 1.0))
            {
                quality.face_offsets.push_back(std::numeric_limits<double>::infinity());
                return;
            }
            const double cross_x = here.x + t * dx - face.middle.x;
            const double cross_y = here.y + t * dy - face.middle.y;
            const double offset = std::abs(cross_x * face.normal.y - cross_y * face.normal.x);
            quality.face_offsets.push_back(offset / std::hypot(dx, dy));
            // counted from the lower cell only, so each face once
            if (face.cell < face.other && offset > (0.5 + MISS_FRACTION) * face.width)
                quality.missed_faces++;
        });
    return quality;
}

} // namespace triangle_utils
