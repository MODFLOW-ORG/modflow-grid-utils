// Points, lines, and marked segments mapped to the cells of a grid, for
// MODFLOW wells (WEL, MAW), stream reaches (SFR), boundaries (RIV, DRN,
// GHB, CHD), and barriers (HFB).

#ifndef MGU_FEATURES_HPP
#define MGU_FEATURES_HPP

#include <vector>

#include "connections.hpp"
#include "grid.hpp"
#include "layers.hpp"
#include "mesh.hpp"

namespace mgu
{

// A point with an elevation.
struct Point3
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

// The part of a line in one cell: where it starts along the line, its length,
// and whether it runs along a face it shares with the next or the previous
// part's cell.
struct CellLength
{
    int cell = 0;
    double start = 0.0;
    double length = 0.0;
    bool shared = false;
};

// The cells along a line, such as a river for SFR reaches or RIV, in order,
// with the length of line in each; a cell the line enters twice appears twice.
// A part along a face is in the cell on the line's left, or on its right where
// none is on the left, as along the boundary; a cell on the left thinner than
// a millionth of the part is passed over. With both_sides, a part along a face
// two cells share is in both, the left first, each with the part's length and
// marked shared, so a RIV, DRN, or GHB along a triangle's edge can be given to
// both cells; a part inside a cell that thin is shared by the cells on either
// side. Parts outside the grid are left out, with a warning if the line meets
// no cell. Throws Error if the line has fewer than 2 points or a point not
// finite.
std::vector<CellLength> cells_along_line(const Grid & grid, const std::vector<Point> & line,
                                         bool both_sides = false);

// The cells on the mesh's segments with a marker, such as a boundary for GHB
// or CHD, each once, in order of where they first meet the segments, with the
// length of segment in each, which sets a boundary's conductance; start is
// that distance along the segments. The segments are joined into chains, each
// run the way most of its vertex numbers rise, which in a mesh modflow-grid-utils
// generates is the order and direction they were digitized. A segment along a
// face two cells share, as inside a triangle grid, is in only one of them, or
// with both_sides in both, marked shared; a cell then appears once for its
// shared length and once for the rest. Segments without markers have marker
// 0. Throws Error if no segment has the marker.
std::vector<CellLength> cells_on_segments(const Grid & grid, const Mesh & mesh, int marker,
                                          bool both_sides = false);

// The cell containing each point, such as a WEL or MAW well, or -1 outside the
// grid, with a warning; a point on a face or corner is in the cell there with
// the closest center, the lowest-numbered on a tie. Throws Error if a point is
// not finite.
std::vector<int> cells_at_points(const Grid & grid, const std::vector<Point> & points);

// The cell in the layers (layer * cell_count + cell) containing each point
// with an elevation, such as the ends of a well screen, or -1 outside the grid
// or the layers; a point on a face or corner is in the cell there with the
// closest center, the lowest-numbered on a tie, and one on a bottom in the
// layer above it; a layer without thickness holds it only where no layer with
// thickness does. Throws Error if the layers are not of the grid or a point is
// not finite.
std::vector<int> layer_cells_at_points(const Grid & grid, const Layers & layers,
                                       const std::vector<Point3> & points);

// The cells in the layers (layer * cell_count + cell) along a line of points
// with elevations, such as a MAW screen or a horizontal well, in order, with
// where each part starts along the line and its length, both in three
// dimensions. A line crosses into the next layer at a bottom, and a vertical
// part on a face or corner is in the cell there with the closest center, the
// lowest-numbered on a tie; otherwise as cells_along_line(). Parts outside the
// grid or the layers are left out; a warning if the line meets no cell.
// Throws Error if the layers are not of the grid, or the line has fewer than
// 2 points or a point not finite.
std::vector<CellLength> layer_cells_along_line(const Grid & grid, const Layers & layers,
                                               const std::vector<Point3> & line);

// Two connected cells a line separates: the cell on the line's left and the
// one on its right, and where the line first crosses their connection.
struct CellPair
{
    int left = 0;
    int right = 0;
    double start = 0.0;
};

// The pairs of connected cells on opposite sides of a line, such as a fault
// for HFB: those whose connection, the segment between their centers, crosses
// it an odd number of times, each once, in order along the line, the cell on
// its left, where it crosses nearest that cell, first. A line that ends on its
// first point is closed, and an open line's ends separate no cells; a warning
// if the line meets no cell. Throws Error if the line has fewer than 2 points
// or a point not finite, runs along a connection or through the center of a
// cell with a connection it meets, as a line through the cells' centers in a
// Voronoi grid does, or the connections are not of the grid.
std::vector<CellPair> barrier_pairs(const Grid & grid, const Connections & connections,
                                    const std::vector<Point> & line);

// The pairs of active cells in the layers (layer * cell_count + cell) that a
// line separates, as barrier_pairs(), layer by layer; with full connectivity,
// every pair across a separated face whose elevations overlap. Throws Error as
// barrier_pairs() does, or if the layers are not of the grid.
std::vector<CellPair> layer_barrier_pairs(const Grid & grid, const Connections & connections,
                                          const Layers & layers, const std::vector<Point> & line);

// The pairs of active cells in the layers (layer * cell_count + cell) that a
// fault separates, for HFB: those whose DISU connection, the segment between
// their centers, crosses it, horizontal and vertical. The fault is given by
// two or more traces from top to bottom, each joined to the next at equal
// fractions of their plan lengths, and ends at its first and last traces. The
// cell on the fault's left, facing along the traces, is first; start is where
// the crossing is along the first trace. Throws Error if there are fewer than
// 2 traces, a trace has fewer than 2 points or no plan length, a point is not
// finite or is directly above or below the one before, a trace is not below
// the one above it, traces cross in plan view or run opposite ways, a
// connection crosses the fault at a center, or the layers are not of the
// grid.
std::vector<CellPair> layer_fault_pairs(const Grid & grid, const Connections & connections,
                                        const Layers & layers,
                                        const std::vector<std::vector<Point3>> & traces);

} // namespace mgu

#endif
