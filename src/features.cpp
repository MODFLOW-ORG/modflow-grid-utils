// Points, lines, and marked segments mapped to the cells of a grid.

#include "features.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <iomanip>
#include <numbers>
#include <optional>
#include <sstream>
#include <string>
#include <set>
#include <utility>
#include <vector>

#include "error.hpp"

namespace mgu
{

namespace
{

// the offset from a line, as a fraction of the part's length, at which the
// cell beside a part along a face is found, and its least, as a number of
// rounding steps of the coordinates
constexpr double SIDE_FRACTION = 1e-6;
constexpr double SIDE_STEPS = 64.0;
// how much smaller each next offset is, where neither side is in a cell
constexpr double SIDE_SHRINK = 1e-3;
// breakpoints along a line segment closer than this fraction of its length
// are one
constexpr double SAME_FRACTION = 1e-12;
// points closer than this fraction of their largest coordinate are the same,
// the round-off of a vertex Triangle adds on a line
constexpr double COORDINATE_FRACTION = 1e-14;
// a center closer to a barrier line than this fraction of the largest
// coordinate or length is on it
constexpr double ON_LINE_FRACTION = 1e-9;

double cross(double ax, double ay, double bx, double by)
{
    return ax * by - ay * bx;
}

// A box around each cell, for finding the cells a point or segment may meet.
struct Box
{
    double xmin, ymin, xmax, ymax;
};

// Finds the cells a point or segment meets through a uniform grid of bins,
// each listing the cells whose boxes overlap it.
class CellFinder
{
public:
    explicit CellFinder(const Grid & grid) : m_grid(grid), m_seen(grid.cells.size(), 0)
    {
        for (const auto & cell : grid.cells)
        {
            const Point & first = grid.vertices[cell[0]];
            Box box{first.x, first.y, first.x, first.y};
            for (const int vertex : cell)
            {
                const Point & p = grid.vertices[vertex];
                box = {std::min(box.xmin, p.x), std::min(box.ymin, p.y), std::max(box.xmax, p.x),
                       std::max(box.ymax, p.y)};
            }
            m_boxes.push_back(box);
            m_extent = {std::min(m_extent.xmin, box.xmin), std::min(m_extent.ymin, box.ymin),
                        std::max(m_extent.xmax, box.xmax), std::max(m_extent.ymax, box.ymax)};
        }
        if (m_boxes.empty()) return;
        // about one cell per bin
        const double width = std::max(m_extent.xmax - m_extent.xmin, 1e-300);
        const double height = std::max(m_extent.ymax - m_extent.ymin, 1e-300);
        const double side = std::sqrt(width * height / static_cast<double>(m_boxes.size()));
        // clamped before the cast, which a very thin grid would overflow
        m_columns = static_cast<int>(std::clamp(width / side, 0.0, 4095.0)) + 1;
        m_rows = static_cast<int>(std::clamp(height / side, 0.0, 4095.0)) + 1;
        m_bins.resize(static_cast<std::size_t>(m_columns) * m_rows);
        for (std::size_t cell = 0; cell < m_boxes.size(); cell++)
        {
            const Box & box = m_boxes[cell];
            for (int row = row_of(box.ymin); row <= row_of(box.ymax); row++)
                for (int column = column_of(box.xmin); column <= column_of(box.xmax); column++)
                    m_bins[static_cast<std::size_t>(row) * m_columns + column].push_back(
                        static_cast<int>(cell));
        }
    }

    // The cell containing a point, or -1; the point must not be on a face.
    int cell_at(const Point & point) const
    {
        if (m_boxes.empty() || point.x < m_extent.xmin || point.x > m_extent.xmax ||
            point.y < m_extent.ymin || point.y > m_extent.ymax)
            return -1;
        for (const int cell :
             m_bins[static_cast<std::size_t>(row_of(point.y)) * m_columns + column_of(point.x)])
        {
            const Box & box = m_boxes[cell];
            if (point.x < box.xmin || point.x > box.xmax || point.y < box.ymin ||
                point.y > box.ymax)
                continue;
            if (contains(m_grid.cells[cell], point)) return cell;
        }
        return -1;
    }

    // The cell containing a point, or, for a point on a face or corner, the
    // cell there with the closest center, the lowest-numbered on a tie; -1
    // outside the grid.
    int closest_cell_at(const Point & point) const
    {
        if (m_boxes.empty() || point.x < m_extent.xmin || point.x > m_extent.xmax ||
            point.y < m_extent.ymin || point.y > m_extent.ymax)
            return -1;
        int closest = -1;
        double closest_distance = 0.0;
        for (const int cell :
             m_bins[static_cast<std::size_t>(row_of(point.y)) * m_columns + column_of(point.x)])
        {
            const Box & box = m_boxes[cell];
            if (point.x < box.xmin || point.x > box.xmax || point.y < box.ymin ||
                point.y > box.ymax)
                continue;
            if (!contains(m_grid.cells[cell], point) && !on_face(m_grid.cells[cell], point))
                continue;
            const Point & center = m_grid.centers[cell];
            const double distance = std::hypot(center.x - point.x, center.y - point.y);
            // centers equally far within the round-off of the coordinates are
            // a tie
            const double margin = SAME_FRACTION * std::max({distance, closest_distance,
                                                            std::abs(point.x), std::abs(point.y)});
            if (closest < 0 || distance < closest_distance - margin ||
                (distance <= closest_distance + margin && cell < closest))
            {
                closest = cell;
                closest_distance = distance;
            }
        }
        return closest;
    }

    // The parameters along the segment from p to q, between 0 and 1, where it
    // meets a face of a cell, in order.
    std::vector<double> breakpoints(const Point & p, const Point & q)
    {
        const double dx = q.x - p.x, dy = q.y - p.y;
        const double length2 = dx * dx + dy * dy;
        std::vector<double> at{0.0, 1.0};
        m_stamp++;
        for (const int cell : candidates(p, q))
        {
            const auto & corners = m_grid.cells[cell];
            for (std::size_t i = 0; i < corners.size(); i++)
            {
                const Point & a = m_grid.vertices[corners[i]];
                const Point & b = m_grid.vertices[corners[(i + 1) % corners.size()]];
                const double ex = b.x - a.x, ey = b.y - a.y;
                const double denominator = cross(dx, dy, ex, ey);
                const double apx = a.x - p.x, apy = a.y - p.y;
                if (std::abs(denominator) >
                    SAME_FRACTION * std::sqrt(length2 * (ex * ex + ey * ey)))
                {
                    const double t = cross(apx, apy, ex, ey) / denominator;
                    const double u = cross(apx, apy, dx, dy) / denominator;
                    if (u >= 0.0 && u <= 1.0 && t > 0.0 && t < 1.0) at.push_back(t);
                }
                else
                {
                    // a face along the segment: its ends are breakpoints
                    for (const Point & end : {a, b})
                    {
                        const double t = ((end.x - p.x) * dx + (end.y - p.y) * dy) / length2;
                        if (t > 0.0 && t < 1.0) at.push_back(t);
                    }
                }
            }
        }
        std::sort(at.begin(), at.end());
        const double same =
            std::max(SAME_FRACTION,
                     COORDINATE_FRACTION *
                         std::max({std::abs(p.x), std::abs(p.y), std::abs(q.x), std::abs(q.y)}) /
                         std::sqrt(length2));
        std::vector<double> unique{at.front()};
        for (const double t : at)
            if (t - unique.back() > same) unique.push_back(t);
        // a segment shorter than the round-off still has its ends
        if (unique.size() == 1)
            unique.push_back(1.0);
        else if (unique.back() < 1.0)
            unique.back() = 1.0;
        return unique;
    }

private:
    int column_of(double x) const
    {
        const double f = (x - m_extent.xmin) / (m_extent.xmax - m_extent.xmin);
        return std::clamp(static_cast<int>(f * m_columns), 0, m_columns - 1);
    }

    int row_of(double y) const
    {
        const double f = (y - m_extent.ymin) / (m_extent.ymax - m_extent.ymin);
        return std::clamp(static_cast<int>(f * m_rows), 0, m_rows - 1);
    }

    // The cells, each once, whose boxes overlap the bins the segment from p
    // to q passes through.
    std::vector<int> candidates(const Point & p, const Point & q)
    {
        std::vector<int> cells;
        if (m_boxes.empty()) return cells;
        const double xmin = std::min(p.x, q.x), xmax = std::max(p.x, q.x);
        const double ymin = std::min(p.y, q.y), ymax = std::max(p.y, q.y);
        if (xmax < m_extent.xmin || xmin > m_extent.xmax || ymax < m_extent.ymin ||
            ymin > m_extent.ymax)
            return cells;
        // the bins the segment's box covers; along a column of bins, only
        // those between the segment's heights at the column's sides
        const double bin_width = (m_extent.xmax - m_extent.xmin) / m_columns;
        // a margin for rounding at the bins' edges
        const double margin = 1e-9 * (m_extent.ymax - m_extent.ymin);
        for (int column = column_of(xmin); column <= column_of(xmax); column++)
        {
            double low = ymin, high = ymax;
            if (q.x != p.x)
            {
                const double column_left = m_extent.xmin + column * bin_width;
                const double left = std::max(xmin, column_left);
                const double right = std::min(xmax, column_left + bin_width);
                const double y_left = p.y + (left - p.x) * (q.y - p.y) / (q.x - p.x);
                const double y_right = p.y + (right - p.x) * (q.y - p.y) / (q.x - p.x);
                low = std::max(ymin, std::min(y_left, y_right) - margin);
                high = std::min(ymax, std::max(y_left, y_right) + margin);
            }
            for (int row = row_of(low); row <= row_of(high); row++)
                for (const int cell : m_bins[static_cast<std::size_t>(row) * m_columns + column])
                {
                    if (m_seen[cell] == m_stamp) continue;
                    m_seen[cell] = m_stamp;
                    const Box & box = m_boxes[cell];
                    if (xmax < box.xmin || xmin > box.xmax || ymax < box.ymin || ymin > box.ymax)
                        continue;
                    cells.push_back(cell);
                }
        }
        return cells;
    }

    // Whether a point is on a face of a polygon, within rounding.
    bool on_face(const std::vector<int> & corners, const Point & point) const
    {
        for (std::size_t i = 0; i < corners.size(); i++)
        {
            const Point & a = m_grid.vertices[corners[i]];
            const Point & b = m_grid.vertices[corners[(i + 1) % corners.size()]];
            const double ex = b.x - a.x, ey = b.y - a.y;
            const double px = point.x - a.x, py = point.y - a.y;
            const double length = std::hypot(ex, ey);
            const double off =
                std::max(SAME_FRACTION * length,
                         COORDINATE_FRACTION * std::max({std::abs(a.x), std::abs(a.y),
                                                         std::abs(b.x), std::abs(b.y)}));
            if (std::abs(cross(ex, ey, px, py)) <= off * length && px * ex + py * ey >= 0.0 &&
                px * ex + py * ey <= length * length)
                return true;
        }
        return false;
    }

    // Whether a polygon contains a point, by the crossings of a ray to +x.
    bool contains(const std::vector<int> & corners, const Point & point) const
    {
        bool inside = false;
        for (std::size_t i = 0, j = corners.size() - 1; i < corners.size(); j = i++)
        {
            const Point & a = m_grid.vertices[corners[i]];
            const Point & b = m_grid.vertices[corners[j]];
            if ((a.y > point.y) != (b.y > point.y) &&
                point.x < a.x + (point.y - a.y) * (b.x - a.x) / (b.y - a.y))
                inside = !inside;
        }
        return inside;
    }

    const Grid & m_grid;
    std::vector<Box> m_boxes;
    Box m_extent{HUGE_VAL, HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
    int m_columns = 1, m_rows = 1;
    std::vector<std::vector<int>> m_bins;
    // the last search each cell was found in, so it is listed once
    std::vector<unsigned> m_seen;
    unsigned m_stamp = 0;
};

// The cell the part of the segment from p to q between parameters a and b
// is in: the cell on its left, or on its right where none is on the left;
// -1 if neither.
int part_cell(const CellFinder & finder, const Point & p, const Point & q, double a, double b)
{
    const double length = std::hypot(q.x - p.x, q.y - p.y);
    // the unit normal to the segment's left
    const double nx = -(q.y - p.y) / length, ny = (q.x - p.x) / length;
    const double middle = 0.5 * (a + b);
    const Point m{p.x + middle * (q.x - p.x), p.y + middle * (q.y - p.y)};
    const double part = (b - a) * length;
    // the offset is a small fraction of the part, but more than rounding
    // of the coordinates; smaller in turn, for a cell thinner than it
    const double least = SIDE_STEPS * std::numeric_limits<double>::epsilon() *
                         std::max(std::abs(m.x), std::abs(m.y));
    int cell = -1;
    for (double offset = std::max(SIDE_FRACTION * part, least); cell < 0;
         offset = std::max(offset * SIDE_SHRINK, least))
    {
        cell = finder.cell_at({m.x + offset * nx, m.y + offset * ny});
        if (cell < 0) cell = finder.cell_at({m.x - offset * nx, m.y - offset * ny});
        if (offset == least) break;
    }
    return cell;
}

// The cell on one side of the part of the segment from p to q between
// parameters a and b, 1 for the left and -1 for the right; -1 if none.
int side_cell(const CellFinder & finder, const Point & p, const Point & q, double a, double b,
              double side)
{
    const double length = std::hypot(q.x - p.x, q.y - p.y);
    const double nx = -side * (q.y - p.y) / length, ny = side * (q.x - p.x) / length;
    const double middle = 0.5 * (a + b);
    const Point m{p.x + middle * (q.x - p.x), p.y + middle * (q.y - p.y)};
    const double least = SIDE_STEPS * std::numeric_limits<double>::epsilon() *
                         std::max(std::abs(m.x), std::abs(m.y));
    int cell = -1;
    for (double offset = std::max(SIDE_FRACTION * (b - a) * length, least); cell < 0;
         offset = std::max(offset * SIDE_SHRINK, least))
    {
        cell = finder.cell_at({m.x + offset * nx, m.y + offset * ny});
        if (offset == least) break;
    }
    return cell;
}

// Add the part to parts, joined to the one before if it is in the same cell,
// neither is shared, and none of the line between them is outside, which
// outside records.
void add_part(const CellLength & part, std::vector<CellLength> & parts, bool & outside)
{
    if (!parts.empty() && parts.back().cell == part.cell && !parts.back().shared && !part.shared &&
        !outside)
        parts.back().length += part.length;
    else
        parts.push_back(part);
    outside = false;
}

// Add a part along the face of the left and right cells to parts, as two
// shared parts, joined to the two before if they are along the same face.
void add_shared(int left, int right, double start, double length, std::vector<CellLength> & parts,
                bool & outside)
{
    const std::size_t n = parts.size();
    if (n >= 2 && !outside && parts[n - 2].shared && parts[n - 1].shared &&
        parts[n - 2].cell == left && parts[n - 1].cell == right)
    {
        parts[n - 2].length += length;
        parts[n - 1].length += length;
    }
    else
    {
        parts.push_back({left, start, length, true});
        parts.push_back({right, start, length, true});
    }
    outside = false;
}

// Add the parts of the segment from p to q, which starts at distance along
// the line, to parts; with both_sides, a part along a face is in both cells.
void add_parts(CellFinder & finder, const Point & p, const Point & q, double distance,
               std::vector<CellLength> & parts, bool & outside, bool both_sides)
{
    const double length = std::hypot(q.x - p.x, q.y - p.y);
    if (length == 0.0) return;
    const auto at = finder.breakpoints(p, q);
    for (std::size_t i = 0; i + 1 < at.size(); i++)
    {
        const double start = distance + at[i] * length;
        const double part = (at[i + 1] - at[i]) * length;
        if (both_sides)
        {
            const int left = side_cell(finder, p, q, at[i], at[i + 1], 1.0);
            const int right = side_cell(finder, p, q, at[i], at[i + 1], -1.0);
            if (left >= 0 && right >= 0 && left != right)
            {
                add_shared(left, right, start, part, parts, outside);
                continue;
            }
        }
        const int cell = part_cell(finder, p, q, at[i], at[i + 1]);
        if (cell < 0)
            outside = true;
        else
            add_part({cell, start, part}, parts, outside);
    }
}

// The layer of a cell that holds an elevation, the first with thickness
// whose top is not below it and whose bottom is not above it, or else the
// first without; -1 if none holds it.
int layer_at(const Layers & layers, int cell, double z)
{
    double top = layers.top[cell];
    int thin = -1;
    for (int layer = 0; layer < layers.layer_count; layer++)
    {
        const double bottom =
            layers.bottoms[static_cast<std::size_t>(layer) * layers.cell_count + cell];
        if (z <= top && z >= bottom)
        {
            if (bottom < top) return layer;
            if (thin < 0) thin = layer;
        }
        top = bottom;
    }
    return thin;
}

// Add the parts of a straight piece of line in a cell, from elevation za to
// zb, which starts at distance along the line, to parts, split where it
// crosses the top or a bottom of the cell.
void add_layer_parts(const Layers & layers, int cell, double za, double zb, double distance,
                     double length, std::vector<CellLength> & parts, bool & outside)
{
    std::vector<double> at{0.0, 1.0};
    if (za != zb)
    {
        const auto crossing = [&](double z)
        {
            const double t = (z - za) / (zb - za);
            if (t > 0.0 && t < 1.0) at.push_back(t);
        };
        crossing(layers.top[cell]);
        for (int layer = 0; layer < layers.layer_count; layer++)
            crossing(layers.bottoms[static_cast<std::size_t>(layer) * layers.cell_count + cell]);
        std::sort(at.begin(), at.end());
    }
    for (std::size_t i = 0; i + 1 < at.size(); i++)
    {
        // a bottom at the same elevation as the one before adds no part
        if (at[i + 1] - at[i] <= SAME_FRACTION) continue;
        const int layer = layer_at(layers, cell, za + 0.5 * (at[i] + at[i + 1]) * (zb - za));
        if (layer < 0)
            outside = true;
        else
            add_part({layer * layers.cell_count + cell, distance + at[i] * length,
                      (at[i + 1] - at[i]) * length},
                     parts, outside);
    }
}

// Throw Error if the line has fewer than 2 points or a point not finite.
void check_line(const std::vector<Point> & line)
{
    if (line.size() < 2)
        throw Error(message("the line has ", line.size(), " points, but it needs at least 2"));
    for (std::size_t point = 0; point < line.size(); point++)
        if (!std::isfinite(line[point].x) || !std::isfinite(line[point].y))
            throw Error(message("point ", point, " of the line is not finite"));
}

// Throw Error if the layers are not of the grid.
void check_layers(const Grid & grid, const Layers & layers)
{
    check_grid(grid);
    if (static_cast<std::size_t>(layers.cell_count) != grid.cells.size())
        throw Error(message("the layers have ", layers.cell_count, " cells, but the grid has ",
                            grid.cells.size()));
}

// A point as "(x, y)", with the digits that locate it in projected
// coordinates.
std::string located(const Point & point)
{
    std::ostringstream text;
    text << std::setprecision(12) << "(" << point.x << ", " << point.y << ")";
    return text.str();
}

// The parts of a line in the cells, as cells_along_line() without its
// warning.
std::vector<CellLength> parts_along(const Grid & grid, const std::vector<Point> & line,
                                    bool both_sides)
{
    check_grid(grid);
    check_line(line);
    CellFinder finder(grid);
    std::vector<CellLength> parts;
    double distance = 0.0;
    bool outside = true;
    for (std::size_t i = 0; i + 1 < line.size(); i++)
    {
        add_parts(finder, line[i], line[i + 1], distance, parts, outside, both_sides);
        distance += std::hypot(line[i + 1].x - line[i].x, line[i + 1].y - line[i].y);
    }
    return parts;
}

// Whether a line of one point repeated is in a cell, as a line of no
// length has no parts.
bool point_line_in(const Grid & grid, const std::vector<Point> & line)
{
    for (const Point & point : line)
        if (point.x != line.front().x || point.y != line.front().y) return false;
    return CellFinder(grid).closest_cell_at(line.front()) >= 0;
}

} // namespace

std::vector<CellLength> cells_along_line(const Grid & grid, const std::vector<Point> & line,
                                         bool both_sides)
{
    auto parts = parts_along(grid, line, both_sides);
    if (parts.empty() && !point_line_in(grid, line))
        warn("the line from ", located(line.front()), " meets no cell of the grid");
    return parts;
}

namespace
{

// The segments with a marker, joined end to end into chains of vertices,
// each run the way most of the input segments on it were digitized, or else
// the way most of its consecutive vertex numbers rise, from an end, or from
// its lowest vertex if closed, in the order of the chains' lowest vertices.
std::vector<std::vector<int>> chains_of(const Mesh & mesh, int marker)
{
    std::vector<std::array<int, 2>> segments;
    std::set<std::pair<int, int>> seen;
    for (std::size_t segment = 0; segment < mesh.segments.size(); segment++)
    {
        // a mesh without segment markers has marker 0 on every segment
        const int segment_marker = mesh.segment_markers.empty() ? 0 : mesh.segment_markers[segment];
        if (segment_marker != marker) continue;
        for (const int end : mesh.segments[segment])
            if (end < 0 || static_cast<std::size_t>(end) >= mesh.vertices.size())
                throw Error(message("segment ", segment, " refers to vertex ", end,
                                    ", but the mesh has ", mesh.vertices.size(), " vertices"));
        // a repeated segment is one
        const auto ends = std::minmax(mesh.segments[segment][0], mesh.segments[segment][1]);
        if (!seen.insert(ends).second) continue;
        segments.push_back(mesh.segments[segment]);
    }
    if (segments.empty()) throw Error(message("no segment of the mesh has marker ", marker));
    std::map<int, std::vector<int>> at;
    for (std::size_t segment = 0; segment < segments.size(); segment++)
        for (const int end : segments[segment]) at[end].push_back(static_cast<int>(segment));
    std::vector<bool> used(segments.size(), false);
    auto unused_at = [&](int vertex)
    {
        std::vector<int> found;
        for (const int segment : at[vertex])
            if (!used[segment]) found.push_back(segment);
        return found;
    };
    auto other_end = [&](int segment, int vertex)
    { return segments[segment][0] == vertex ? segments[segment][1] : segments[segment][0]; };
    // the vertices from a vertex along a segment, through vertices where the
    // chain does not branch, to an end, a branch, or the start again
    auto walk = [&](int start, int first)
    {
        std::vector<int> vertices{start};
        std::vector<int> taken{first};
        int segment = first, vertex = start;
        while (true)
        {
            vertex = other_end(segment, vertex);
            vertices.push_back(vertex);
            if (vertex == start) break;
            std::vector<int> next;
            for (const int candidate : unused_at(vertex))
                if (std::find(taken.begin(), taken.end(), candidate) == taken.end())
                    next.push_back(candidate);
            if (next.size() != 1 || at[vertex].size() != 2) break;
            segment = next[0];
            taken.push_back(segment);
        }
        return std::pair(vertices, taken);
    };

    std::vector<std::vector<int>> chains;
    while (std::find(used.begin(), used.end(), false) != used.end())
    {
        // an end or a branch, if any, otherwise the lowest vertex of a loop
        int start = -1;
        for (const auto & [vertex, segments_at] : at)
        {
            const auto free = unused_at(vertex);
            if (free.empty()) continue;
            if (start < 0) start = vertex;
            if (at[vertex].size() != 2)
            {
                start = vertex;
                break;
            }
        }
        auto choices = unused_at(start);
        // from an end or a branch, toward the lowest neighbor, or around a loop
        const int first = *std::min_element(choices.begin(), choices.end(), [&](int a, int b)
                                            { return other_end(a, start) < other_end(b, start); });
        auto [vertices, taken] = walk(start, first);
        for (const int segment : taken) used[segment] = true;
        // the way the input segments on the chain run along it, each from the
        // vertex it was digitized from, so neither the vertices' numbers nor
        // Triangle's added vertices count
        int rises = 0;
        {
            std::map<int, std::size_t> position;
            for (std::size_t i = 0; i < vertices.size(); i++) position.emplace(vertices[i], i);
            const bool closed = vertices.front() == vertices.back();
            // whether the step from a to the vertex beside it runs toward b
            auto toward = [&](int a, int beside, int b)
            {
                const Point & p = mesh.vertices[a];
                const Point & q = mesh.vertices[beside];
                const Point & r = mesh.vertices[b];
                const double ux = q.x - p.x, uy = q.y - p.y, wx = r.x - p.x, wy = r.y - p.y;
                return ux * wx + uy * wy > 0.0 &&
                       std::abs(ux * wy - uy * wx) <=
                           ON_LINE_FRACTION * std::hypot(ux, uy) * std::hypot(wx, wy);
            };
            // the step from an end of an input segment along the chain, which
            // a crossing Triangle split the chain at may have left alone on it
            const std::size_t last = vertices.size() - 1;
            auto vote = [&](int end, int other, int forward)
            {
                const auto found = position.find(end);
                if (found == position.end()) return false;
                const std::size_t i = found->second;
                const int next = i < last ? vertices[i + 1] : (closed ? vertices[1] : -1);
                const int before = i > 0 ? vertices[i - 1] : (closed ? vertices[last - 1] : -1);
                if (next >= 0 && toward(end, next, other))
                    rises += forward;
                else if (before >= 0 && toward(end, before, other))
                    rises -= forward;
                else
                    return false;
                return true;
            };
            for (const auto & [from, to] : mesh.input_segments)
                if (!vote(from, to, 1)) vote(to, from, -1);
            // a chain with no given end, between two crossings, runs the way
            // the input segment that holds its first step was digitized
            if (rises == 0 && vertices.size() > 1)
            {
                const Point & u = mesh.vertices[vertices[0]];
                const Point & w = mesh.vertices[vertices[1]];
                for (const auto & [from, to] : mesh.input_segments)
                {
                    const Point & a = mesh.vertices[from];
                    const Point & b = mesh.vertices[to];
                    const double dx = b.x - a.x, dy = b.y - a.y;
                    const double length = std::hypot(dx, dy);
                    // where a point is along the segment, from 0 to 1, or -1
                    // if it is off it
                    auto along = [&](const Point & p)
                    {
                        const double px = p.x - a.x, py = p.y - a.y;
                        if (std::abs(px * dy - py * dx) > ON_LINE_FRACTION * length * length)
                            return -1.0;
                        const double t = (px * dx + py * dy) / (length * length);
                        return t >= 0.0 && t <= 1.0 ? t : -1.0;
                    };
                    const double from_u = along(u), from_w = along(w);
                    if (length == 0.0 || from_u < 0.0 || from_w < 0.0) continue;
                    rises = from_w > from_u ? 1 : -1;
                    break;
                }
            }
        }
        // otherwise, the way most consecutive vertex numbers rise
        if (rises == 0)
            for (std::size_t i = 0; i + 1 < vertices.size(); i++)
                rises += vertices[i + 1] > vertices[i] ? 1 : -1;
        if (rises < 0) std::reverse(vertices.begin(), vertices.end());
        if (vertices.front() == vertices.back() && rises < 0)
        {
            // a reversed loop still starts at its lowest vertex
            vertices.pop_back();
            std::rotate(vertices.begin(), std::min_element(vertices.begin(), vertices.end()),
                        vertices.end());
            vertices.push_back(vertices.front());
        }
        chains.push_back(vertices);
    }
    // ends and branches were taken first; the chains follow their lowest
    // vertices
    std::stable_sort(
        chains.begin(), chains.end(), [](const std::vector<int> & a, const std::vector<int> & b)
        { return *std::min_element(a.begin(), a.end()) < *std::min_element(b.begin(), b.end()); });
    return chains;
}

} // namespace

std::vector<CellLength> cells_on_segments(const Grid & grid, const Mesh & mesh, int marker,
                                          bool both_sides)
{
    check_grid(grid);
    check_sizes(mesh);
    const auto chains = chains_of(mesh, marker);
    CellFinder finder(grid);
    std::vector<CellLength> parts;
    double distance = 0.0;
    for (const auto & chain : chains)
    {
        bool outside = true;
        for (std::size_t i = 0; i + 1 < chain.size(); i++)
        {
            const Point & p = mesh.vertices[chain[i]];
            const Point & q = mesh.vertices[chain[i + 1]];
            add_parts(finder, p, q, distance, parts, outside, both_sides);
            distance += std::hypot(q.x - p.x, q.y - p.y);
        }
    }
    // each cell once, or once shared and once not, with its parts' lengths
    // summed
    std::vector<CellLength> cells;
    std::map<std::pair<int, bool>, std::size_t> index;
    for (const CellLength & part : parts)
    {
        const auto [entry, added] = index.try_emplace({part.cell, part.shared}, cells.size());
        if (added)
            cells.push_back(part);
        else
            cells[entry->second].length += part.length;
    }
    return cells;
}

std::vector<int> cells_at_points(const Grid & grid, const std::vector<Point> & points)
{
    check_grid(grid);
    for (std::size_t point = 0; point < points.size(); point++)
        if (!std::isfinite(points[point].x) || !std::isfinite(points[point].y))
            throw Error(message("point ", point, " is not finite"));
    const CellFinder finder(grid);
    std::vector<int> cells;
    for (std::size_t point = 0; point < points.size(); point++)
    {
        cells.push_back(finder.closest_cell_at(points[point]));
        if (cells.back() < 0)
            warn("point ", point, " at ", located(points[point]), " is outside the grid");
    }
    return cells;
}

std::vector<int> layer_cells_at_points(const Grid & grid, const Layers & layers,
                                       const std::vector<Point3> & points)
{
    check_layers(grid, layers);
    for (std::size_t point = 0; point < points.size(); point++)
        if (!std::isfinite(points[point].x) || !std::isfinite(points[point].y) ||
            !std::isfinite(points[point].z))
            throw Error(message("point ", point, " is not finite"));
    const CellFinder finder(grid);
    std::vector<int> cells;
    for (const Point3 & point : points)
    {
        const int cell = finder.closest_cell_at({point.x, point.y});
        const int layer = cell < 0 ? -1 : layer_at(layers, cell, point.z);
        cells.push_back(layer < 0 ? -1 : layer * layers.cell_count + cell);
        if (cells.back() < 0)
            warn("point ", cells.size() - 1, " at ", located({point.x, point.y}), " and elevation ",
                 point.z, " is outside the grid or the layers");
    }
    return cells;
}

std::vector<CellLength> layer_cells_along_line(const Grid & grid, const Layers & layers,
                                               const std::vector<Point3> & line)
{
    check_layers(grid, layers);
    if (line.size() < 2)
        throw Error(message("the line has ", line.size(), " points, but it needs at least 2"));
    for (std::size_t point = 0; point < line.size(); point++)
        if (!std::isfinite(line[point].x) || !std::isfinite(line[point].y) ||
            !std::isfinite(line[point].z))
            throw Error(message("point ", point, " of the line is not finite"));
    CellFinder finder(grid);
    std::vector<CellLength> parts;
    double distance = 0.0;
    bool outside = true;
    // whether a point or part is in the grid
    bool met = false;
    for (std::size_t i = 0; i + 1 < line.size(); i++)
    {
        const Point3 & p = line[i];
        const Point3 & q = line[i + 1];
        const double dz = q.z - p.z;
        const double length = std::hypot(q.x - p.x, q.y - p.y, dz);
        if (std::hypot(q.x - p.x, q.y - p.y) == 0.0)
        {
            // vertical, such as a well screen
            const int cell = finder.closest_cell_at({p.x, p.y});
            met = met || cell >= 0;
            if (cell < 0)
                outside = true;
            else if (length > 0.0)
                add_layer_parts(layers, cell, p.z, q.z, distance, length, parts, outside);
        }
        else
        {
            const auto at = finder.breakpoints({p.x, p.y}, {q.x, q.y});
            for (std::size_t j = 0; j + 1 < at.size(); j++)
            {
                const int cell = part_cell(finder, {p.x, p.y}, {q.x, q.y}, at[j], at[j + 1]);
                met = met || cell >= 0;
                if (cell < 0)
                    outside = true;
                else
                    add_layer_parts(layers, cell, p.z + at[j] * dz, p.z + at[j + 1] * dz,
                                    distance + at[j] * length, (at[j + 1] - at[j]) * length, parts,
                                    outside);
            }
        }
        distance += length;
    }
    // a line in the grid but above or below the layers meets no cell of
    // them; one of no length, as a point, only if that point is outside them
    const int first = finder.closest_cell_at({line.front().x, line.front().y});
    if (parts.empty() && (!met || distance > 0.0 || layer_at(layers, first, line.front().z) < 0))
        warn("the line from ", located({line.front().x, line.front().y}),
             " meets no cell of the grid or the layers");
    return parts;
}

namespace
{

// Whether a point is on the left of a line that comes into a vertex along
// one direction and leaves along another: counterclockwise of the way out,
// before the way back in.
bool left_at_vertex(const Point & vertex, const Point & in, const Point & out, const Point & point)
{
    const double two_pi = 2.0 * std::numbers::pi;
    const double way_out = std::atan2(out.y, out.x);
    const double way_back = std::atan2(-in.y, -in.x);
    const double turn = std::remainder(way_back - way_out, two_pi);
    const double sweep = turn > 0.0 ? turn : turn + two_pi;
    const double at =
        std::remainder(std::atan2(point.y - vertex.y, point.x - vertex.x) - way_out, two_pi);
    return (at > 0.0 ? at : at + two_pi) < sweep;
}

// A pair of cells, the left one first, where the line first crosses their
// connection, how many times it does, and how far along the connection,
// from the first cell, the crossing nearest it is, which sets its side.
struct Crossings
{
    CellPair pair;
    int count = 0;
    double nearest = 0.0;
};

// Count a crossing of the connection of cells a and b, a fraction along it
// from a.
void add_crossing(std::map<std::pair<int, int>, Crossings> & crossings, std::size_t a,
                  std::size_t b, bool a_left, double start, double fraction)
{
    const int lower = static_cast<int>(a);
    const int higher = static_cast<int>(b);
    Crossings & found = crossings[{lower, higher}];
    if (found.count == 0 || fraction < found.nearest)
    {
        found.pair.left = a_left ? lower : higher;
        found.pair.right = a_left ? higher : lower;
        found.nearest = fraction;
    }
    if (found.count == 0 || start < found.pair.start) found.pair.start = start;
    found.count++;
}

[[noreturn]] void center_on_line(std::size_t cell, const Point & center)
{
    throw Error(message("the line passes through the center of cell ", cell, " near ",
                        located(center), ", so it does not separate the cells there"));
}

} // namespace

std::vector<CellPair> barrier_pairs(const Grid & grid, const Connections & connections,
                                    const std::vector<Point> & line)
{
    check_grid(grid);
    check_line(line);
    if (connections.offsets.size() != grid.cells.size() + 1)
        throw Error(message("the connections have ", connections.offsets.size() - 1,
                            " cells, but the grid has ", grid.cells.size()));
    // the line's points without repeats, where each starts along it, and
    // whether the line closes on its first point, as a polygon does
    std::vector<Point> points{line.front()};
    std::vector<double> starts{0.0};
    for (std::size_t i = 1; i < line.size(); i++)
    {
        const double length = std::hypot(line[i].x - points.back().x, line[i].y - points.back().y);
        if (length > 0.0)
        {
            starts.push_back(starts.back() + length);
            points.push_back(line[i]);
        }
    }
    const std::size_t last = points.size() - 1;
    const bool closed =
        last >= 2 && points.front().x == points.back().x && points.front().y == points.back().y;
    // the line's largest coordinate or piece, which scales the tolerance
    double line_scale = 0.0;
    for (std::size_t i = 0; i <= last; i++)
    {
        line_scale = std::max({line_scale, std::abs(points[i].x), std::abs(points[i].y)});
        if (i < last) line_scale = std::max(line_scale, starts[i + 1] - starts[i]);
    }
    // the grid corner at each end of an open line that is on the grid's outer
    // edge, where an edge belongs to one cell, or -1
    std::array<int, 2> boundary_end{-1, -1};
    if (!closed && last > 0)
    {
        std::map<std::pair<int, int>, int> edge_cells;
        for (const auto & cell : grid.cells)
            for (std::size_t k = 0; k < cell.size(); k++)
            {
                const int a = cell[k], b = cell[(k + 1) % cell.size()];
                edge_cells[{std::min(a, b), std::max(a, b)}]++;
            }
        for (std::size_t side = 0; side < 2; side++)
        {
            const Point & end = points[side == 0 ? 0 : last];
            const double near =
                ON_LINE_FRACTION * std::max({std::abs(end.x), std::abs(end.y), line_scale});
            for (const auto & [edge, count] : edge_cells)
                for (const int corner : {edge.first, edge.second})
                    if (count == 1 && std::hypot(grid.vertices[corner].x - end.x,
                                                 grid.vertices[corner].y - end.y) <= near)
                        boundary_end[side] = corner;
        }
    }
    // the crossings of each connection, keyed by its lower and higher cell
    std::map<std::pair<int, int>, Crossings> crossings;
    for (std::size_t a = 0; a < grid.cells.size(); a++)
        for (int k = connections.offsets[a]; k < connections.offsets[a + 1]; k++)
        {
            const auto b = static_cast<std::size_t>(connections.cells[k]);
            if (b <= a) continue;
            const Point & ca = grid.centers[a];
            const Point & cb = grid.centers[b];
            const double cx = cb.x - ca.x;
            const double cy = cb.y - ca.y;
            const double span = std::hypot(cx, cy);
            const double xmin = std::min(ca.x, cb.x), xmax = std::max(ca.x, cb.x);
            const double ymin = std::min(ca.y, cb.y), ymax = std::max(ca.y, cb.y);
            const double tolerance =
                ON_LINE_FRACTION * std::max({std::abs(ca.x), std::abs(ca.y), std::abs(cb.x),
                                             std::abs(cb.y), span, line_scale});
            for (std::size_t i = 0; i < last; i++)
            {
                const Point & p = points[i];
                const Point & q = points[i + 1];
                if (std::max(p.x, q.x) < xmin || std::min(p.x, q.x) > xmax ||
                    std::max(p.y, q.y) < ymin || std::min(p.y, q.y) > ymax)
                    continue;
                const double dx = q.x - p.x;
                const double dy = q.y - p.y;
                const double length = starts[i + 1] - starts[i];
                // the distance of each center to the left of the piece, and of
                // each end of the piece to the left of the connection
                const double side_a = cross(dx, dy, ca.x - p.x, ca.y - p.y) / length;
                const double side_b = cross(dx, dy, cb.x - p.x, cb.y - p.y) / length;
                const double side_p = cross(cx, cy, p.x - ca.x, p.y - ca.y) / span;
                const double side_q = cross(cx, cy, q.x - ca.x, q.y - ca.y) / span;
                if ((side_p > tolerance && side_q > tolerance) ||
                    (side_p < -tolerance && side_q < -tolerance) ||
                    (side_a > tolerance && side_b > tolerance) ||
                    (side_a < -tolerance && side_b < -tolerance))
                    continue;
                if (std::abs(side_a) <= tolerance && std::abs(side_b) <= tolerance)
                    throw Error(message("the line runs along the connection of cells ", a, " and ",
                                        b, " near ", located(p), ", so it does not separate them"));
                if (std::abs(side_a) <= tolerance) center_on_line(a, ca);
                if (std::abs(side_b) <= tolerance) center_on_line(b, cb);
                // a connection through a point of the line is found there
                if (std::abs(side_p) > tolerance && std::abs(side_q) > tolerance)
                {
                    const double t = side_a / (side_a - side_b);
                    const double along =
                        ((ca.x + t * cx - p.x) * dx + (ca.y + t * cy - p.y) * dy) / length;
                    add_crossing(crossings, a, b, side_a > 0.0, starts[i] + along, t);
                }
            }
            // the connections through the line's points, which separate their
            // cells where the line turns between them; an open line's ends
            // separate cells only on the grid's outer edge, below
            for (std::size_t i = 1; i < (closed ? last + 1 : last); i++)
            {
                const Point & vertex = points[i % last];
                if (std::abs(cross(cx, cy, vertex.x - ca.x, vertex.y - ca.y)) / span > tolerance)
                    continue;
                const double along = ((vertex.x - ca.x) * cx + (vertex.y - ca.y) * cy) / span;
                if (along < -tolerance || along > span + tolerance) continue;
                const Point & before = points[i - 1];
                const Point & after = points[i % last + 1];
                const Point in{vertex.x - before.x, vertex.y - before.y};
                const Point out{after.x - vertex.x, after.y - vertex.y};
                const bool a_left = left_at_vertex(vertex, in, out, ca);
                if (a_left != left_at_vertex(vertex, in, out, cb))
                    add_crossing(crossings, a, b, a_left, starts[i % last], along / span);
            }
            // an open line's end at a corner of both cells on the grid's
            // outer edge, as on the model boundary, separates them when they
            // are on either side of its last piece
            for (std::size_t i = 0; last > 0 && i <= last && !closed; i += last)
            {
                const int corner = boundary_end[i == 0 ? 0 : 1];
                const auto has = [&](std::size_t cell)
                {
                    return std::find(grid.cells[cell].begin(), grid.cells[cell].end(), corner) !=
                           grid.cells[cell].end();
                };
                if (corner < 0 || !has(a) || !has(b)) continue;
                const Point & end = points[i];
                if (std::abs(cross(cx, cy, end.x - ca.x, end.y - ca.y)) / span > tolerance)
                    continue;
                const double along = ((end.x - ca.x) * cx + (end.y - ca.y) * cy) / span;
                if (along < -tolerance || along > span + tolerance) continue;
                const Point & next = points[i == 0 ? 1 : last - 1];
                const double dx = next.x - end.x, dy = next.y - end.y;
                const double length = std::hypot(dx, dy);
                const double side_a = cross(dx, dy, ca.x - end.x, ca.y - end.y) / length;
                const double side_b = cross(dx, dy, cb.x - end.x, cb.y - end.y) / length;
                if ((side_a > tolerance && side_b < -tolerance) ||
                    (side_a < -tolerance && side_b > tolerance))
                    add_crossing(crossings, a, b, (side_a > 0.0) == (i == 0), starts[i],
                                 along / span);
            }
        }
    // cells a connection crosses the line between an even number of times
    // are on the same side, as where it cuts across a corner
    std::vector<CellPair> ordered;
    for (const auto & [key, found] : crossings)
        if (found.count % 2 == 1) ordered.push_back(found.pair);
    std::stable_sort(ordered.begin(), ordered.end(),
                     [](const CellPair & x, const CellPair & y) { return x.start < y.start; });
    if (ordered.empty() && parts_along(grid, line, false).empty() && !point_line_in(grid, line))
        warn("the line from ", located(line.front()), " meets no cell of the grid");
    return ordered;
}

std::vector<CellPair> layer_barrier_pairs(const Grid & grid, const Connections & connections,
                                          const Layers & layers, const std::vector<Point> & line)
{
    check_layers(grid, layers);
    const auto pairs = barrier_pairs(grid, connections, line);
    std::vector<CellPair> found;
    if (layers.full_connectivity)
    {
        // every active pair across the face whose elevations overlap, as
        // layer_disu() connects them
        const std::size_t cell_count = layers.cell_count;
        auto top_of = [&](std::size_t i)
        { return i < cell_count ? layers.top[i] : layers.bottoms[i - cell_count]; };
        for (const CellPair & pair : pairs)
            for (int a = 0; a < layers.layer_count; a++)
                for (int b = 0; b < layers.layer_count; b++)
                {
                    const std::size_t left = a * cell_count + pair.left;
                    const std::size_t right = b * cell_count + pair.right;
                    if (layers.idomain[left] > 0 && layers.idomain[right] > 0 &&
                        std::min(top_of(left), top_of(right)) >
                            std::max(layers.bottoms[left], layers.bottoms[right]))
                        found.push_back(
                            {static_cast<int>(left), static_cast<int>(right), pair.start});
                }
        return found;
    }
    for (int layer = 0; layer < layers.layer_count; layer++)
        for (const CellPair & pair : pairs)
        {
            const int left = layer * layers.cell_count + pair.left;
            const int right = layer * layers.cell_count + pair.right;
            // HFB is only between active cells
            if (layers.idomain[left] > 0 && layers.idomain[right] > 0)
                found.push_back({left, right, pair.start});
        }
    return found;
}

namespace
{

// a crossing closer to a center than this fraction of the connection's length
// is at the center, and one within this fraction of a panel's edge is on it
constexpr double FAULT_FRACTION = 1e-9;

struct Vector3
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

Vector3 minus(const Point3 & a, const Point3 & b)
{
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

Vector3 cross3(const Vector3 & a, const Vector3 & b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

double dot3(const Vector3 & a, const Vector3 & b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

// a triangle of a fault panel, its normal toward the fault's left, and the
// distance along the first trace at each corner
struct FaultTriangle
{
    std::array<Point3, 3> corners;
    std::array<double, 3> starts;
    Vector3 normal;
};

// a trace without repeated plan points and the plan length to each point
struct Trace
{
    std::vector<Point3> points;
    std::vector<double> lengths;
};

Trace plan_trace(const std::vector<Point3> & points, std::size_t index)
{
    if (points.size() < 2)
        throw Error(
            message("trace ", index, " has ", points.size(), " points, but it needs at least 2"));
    Trace trace{{points.front()}, {0.0}};
    for (std::size_t i = 0; i < points.size(); i++)
    {
        if (!std::isfinite(points[i].x) || !std::isfinite(points[i].y) ||
            !std::isfinite(points[i].z))
            throw Error(message("point ", i, " of trace ", index, " is not finite"));
        const double length =
            std::hypot(points[i].x - trace.points.back().x, points[i].y - trace.points.back().y);
        if (i > 0 && length == 0.0 && points[i].z != trace.points.back().z)
            throw Error(message("point ", i, " of trace ", index,
                                " is above or below the point before it"));
        if (i > 0 && length > 0.0)
        {
            trace.lengths.push_back(trace.lengths.back() + length);
            trace.points.push_back(points[i]);
        }
    }
    if (trace.points.size() < 2) throw Error(message("trace ", index, " has no plan length"));
    return trace;
}

// the point at a fraction of a trace's plan length
Point3 trace_at(const Trace & trace, double fraction)
{
    const double along = fraction * trace.lengths.back();
    std::size_t i = 1;
    while (i < trace.lengths.size() - 1 && trace.lengths[i] < along) i++;
    const double span = trace.lengths[i] - trace.lengths[i - 1];
    const double t = std::clamp((along - trace.lengths[i - 1]) / span, 0.0, 1.0);
    const Point3 & a = trace.points[i - 1];
    const Point3 & b = trace.points[i];
    return {a.x + t * (b.x - a.x), a.y + t * (b.y - a.y), a.z + t * (b.z - a.z)};
}

// whether segments ab and cd cross in plan view, each through the other
bool plan_cross(const Point3 & a, const Point3 & b, const Point3 & c, const Point3 & d,
                double tolerance)
{
    const double c_side = cross(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y);
    const double d_side = cross(b.x - a.x, b.y - a.y, d.x - a.x, d.y - a.y);
    const double a_side = cross(d.x - c.x, d.y - c.y, a.x - c.x, a.y - c.y);
    const double b_side = cross(d.x - c.x, d.y - c.y, b.x - c.x, b.y - c.y);
    return ((c_side > tolerance && d_side < -tolerance) ||
            (c_side < -tolerance && d_side > tolerance)) &&
           ((a_side > tolerance && b_side < -tolerance) ||
            (a_side < -tolerance && b_side > tolerance));
}

std::vector<FaultTriangle> fault_triangles(const std::vector<std::vector<Point3>> & given)
{
    if (given.size() < 2)
        throw Error(message("the fault has ", given.size(), " traces, but it needs at least 2"));
    std::vector<Trace> traces;
    double scale = 0.0;
    for (std::size_t k = 0; k < given.size(); k++)
    {
        traces.push_back(plan_trace(given[k], k));
        for (const Point3 & point : traces.back().points)
            scale = std::max({scale, std::abs(point.x), std::abs(point.y)});
    }
    // traces that cross in plan view, or a trace that crosses itself, fold the
    // fault over itself
    const double tolerance = COORDINATE_FRACTION * scale * scale;
    for (std::size_t k = 0; k < traces.size(); k++)
        for (std::size_t l = k; l < traces.size(); l++)
            for (std::size_t i = 1; i < traces[k].points.size(); i++)
                for (std::size_t j = l == k ? i + 2 : 1; j < traces[l].points.size(); j++)
                    if (plan_cross(traces[k].points[i - 1], traces[k].points[i],
                                   traces[l].points[j - 1], traces[l].points[j], tolerance))
                        throw Error(l == k
                                        ? message("trace ", k, " crosses itself in plan view")
                                        : message("traces ", k, " and ", l, " cross in plan view"));
    const double top_length = traces.front().lengths.back();
    std::vector<FaultTriangle> triangles;
    for (std::size_t k = 0; k + 1 < traces.size(); k++)
    {
        const Trace & upper = traces[k];
        const Trace & lower = traces[k + 1];
        // the fractions of length at the points of both traces
        std::vector<double> fractions;
        for (const double length : upper.lengths)
            fractions.push_back(length / upper.lengths.back());
        for (const double length : lower.lengths)
            fractions.push_back(length / lower.lengths.back());
        std::sort(fractions.begin(), fractions.end());
        std::vector<double> breaks{0.0};
        for (const double fraction : fractions)
            if (fraction - breaks.back() > SAME_FRACTION) breaks.push_back(fraction);
        breaks.back() = 1.0;
        std::vector<Point3> tops;
        std::vector<Point3> bottoms;
        for (const double fraction : breaks)
        {
            tops.push_back(trace_at(upper, fraction));
            bottoms.push_back(trace_at(lower, fraction));
            if (!(bottoms.back().z < tops.back().z))
                throw Error(message("trace ", k + 1, " is not below trace ", k, " at ",
                                    std::round(fraction * 1000.0) / 10.0,
                                    " percent of their lengths"));
        }
        // lines joining the traces that cross in plan view, or matched pieces
        // of the traces that run in opposite directions, twist the panel over
        // itself
        for (std::size_t i = 0; i + 1 < breaks.size(); i++)
            if (plan_cross(tops[i], bottoms[i], tops[i + 1], bottoms[i + 1], tolerance) ||
                (tops[i + 1].x - tops[i].x) * (bottoms[i + 1].x - bottoms[i].x) +
                        (tops[i + 1].y - tops[i].y) * (bottoms[i + 1].y - bottoms[i].y) <
                    -tolerance)
                throw Error(message("the panel between traces ", k, " and ", k + 1,
                                    " twists; do the traces run the same way?"));
        // where each break is along the first trace, the panels joined at
        // equal fractions of length all the way down
        auto start_of = [&](double fraction) { return fraction * top_length; };
        for (std::size_t i = 0; i + 1 < breaks.size(); i++)
        {
            const double s0 = start_of(breaks[i]);
            const double s1 = start_of(breaks[i + 1]);
            // both triangles with their normal toward the fault's left
            const std::array<std::pair<std::array<Point3, 3>, std::array<double, 3>>, 2> halves{{
                {{tops[i], tops[i + 1], bottoms[i]}, {s0, s1, s0}},
                {{bottoms[i + 1], bottoms[i], tops[i + 1]}, {s1, s0, s1}},
            }};
            for (const auto & [corners, starts] : halves)
            {
                const Vector3 normal =
                    cross3(minus(corners[1], corners[0]), minus(corners[2], corners[0]));
                if (dot3(normal, normal) > 0.0) triangles.push_back({corners, starts, normal});
            }
        }
    }
    return triangles;
}

// where segment ab crosses a triangle, as a fraction of ab, and the distance
// along the first trace there; nullopt if it does not
std::optional<std::pair<double, double>> triangle_crossing(const FaultTriangle & triangle,
                                                           const Point3 & a, const Point3 & b)
{
    const Vector3 direction = minus(b, a);
    const Vector3 edge1 = minus(triangle.corners[1], triangle.corners[0]);
    const Vector3 edge2 = minus(triangle.corners[2], triangle.corners[0]);
    const Vector3 p = cross3(direction, edge2);
    const double determinant = dot3(edge1, p);
    if (std::abs(determinant) <= FAULT_FRACTION * std::sqrt(dot3(direction, direction)) *
                                     std::sqrt(dot3(triangle.normal, triangle.normal)))
        return std::nullopt;
    const Vector3 offset = minus(a, triangle.corners[0]);
    const double u = dot3(offset, p) / determinant;
    const Vector3 q = cross3(offset, edge1);
    const double v = dot3(direction, q) / determinant;
    const double t = dot3(edge2, q) / determinant;
    if (u < -FAULT_FRACTION || v < -FAULT_FRACTION || u + v > 1.0 + FAULT_FRACTION ||
        t < -FAULT_FRACTION || t > 1.0 + FAULT_FRACTION)
        return std::nullopt;
    const double start =
        (1.0 - u - v) * triangle.starts[0] + u * triangle.starts[1] + v * triangle.starts[2];
    return std::make_pair(t, start);
}

} // namespace

std::vector<CellPair> layer_fault_pairs(const Grid & grid, const Connections & connections,
                                        const Layers & layers,
                                        const std::vector<std::vector<Point3>> & traces)
{
    check_layers(grid, layers);
    const auto triangles = fault_triangles(traces);
    const Disu disu = layer_disu(grid, connections, layers);
    const std::size_t node_count = disu.cells.size();
    std::vector<Point3> centers(node_count);
    for (std::size_t n = 0; n < node_count; n++)
    {
        const Point & center = grid.centers[disu.cells[n] % layers.cell_count];
        centers[n] = {center.x, center.y, 0.5 * (disu.top[n] + disu.bottom[n])};
    }
    std::vector<CellPair> found;
    std::vector<double> depths;
    for (std::size_t n = 0; n < node_count; n++)
        for (int i = disu.offsets[n] + 1; i < disu.offsets[n + 1]; i++)
        {
            const std::size_t m = static_cast<std::size_t>(disu.nodes[i]);
            if (m < n) continue;
            const Point3 & a = centers[n];
            const Point3 & b = centers[m];
            for (const FaultTriangle & triangle : triangles)
            {
                const auto crossing = triangle_crossing(triangle, a, b);
                if (!crossing) continue;
                const auto [t, start] = *crossing;
                if (t < FAULT_FRACTION || t > 1.0 - FAULT_FRACTION)
                {
                    const int cell = disu.cells[t < 0.5 ? n : m];
                    throw Error(message("the fault passes through the center of cell ",
                                        cell % layers.cell_count, " in layer ",
                                        cell / layers.cell_count));
                }
                // the cell b moves toward is on the left where the normal
                // points along ab
                const bool b_left = dot3(triangle.normal, minus(b, a)) > 0.0;
                const int left = disu.cells[b_left ? m : n];
                const int right = disu.cells[b_left ? n : m];
                found.push_back({left, right, start});
                depths.push_back(a.z + t * (b.z - a.z));
                break;
            }
        }
    // in order along the fault, and from the top down at each place along it
    std::vector<std::size_t> order(found.size());
    for (std::size_t i = 0; i < order.size(); i++) order[i] = i;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t x, std::size_t y)
                     {
                         if (found[x].start != found[y].start)
                             return found[x].start < found[y].start;
                         return depths[x] > depths[y];
                     });
    std::vector<CellPair> ordered;
    for (const std::size_t i : order) ordered.push_back(found[i]);
    if (ordered.empty()) warn("the fault separates no connected cells");
    return ordered;
}

} // namespace mgu
