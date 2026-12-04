// The quality of a grid's cells and of the connections between them.

#ifndef TRIANGLE_UTILS_QUALITY_HPP
#define TRIANGLE_UTILS_QUALITY_HPP

#include <vector>

#include "grid.hpp"

namespace triangle_utils
{

// The quality of each cell, and of each connection in the order of
// connect_cells.
struct GridQuality
{
    // the smallest angle inside each cell, in degrees
    std::vector<double> smallest_angles;
    // the area of each cell
    std::vector<double> areas;
    // the larger area of the two cells over the smaller
    std::vector<double> area_ratios;
    // the angle between the line joining the two centers and the face's
    // normal, in degrees; 0 where the line is perpendicular to the face
    std::vector<double> nonorthogonal_angles;
    // the distance from the face's midpoint to where the line joining the
    // centers crosses it, over the distance between the centers; 0 where the
    // line bisects the face, and infinity where the face is not between them
    std::vector<double> face_offsets;
    // the faces the line joining the centers crosses beyond an end
    int missed_faces = 0;
};

// The quality of a grid, also of one whose centers are on a face or beyond
// it. Throws Error as visit_faces does.
GridQuality grid_quality(const Grid & grid);

} // namespace triangle_utils

#endif
