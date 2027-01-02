// Geometry to mesh: polygons, holes, regions, points, lines, and rings, and
// the triangular mesh Triangle builds from them.

#ifndef MGU_GEOMETRY_HPP
#define MGU_GEOMETRY_HPP

#include <string>
#include <vector>

#include "mesh.hpp"

namespace mgu
{

// A region: a point inside it, its attribute, and its maximum triangle area,
// or no limit if the area is not positive.
struct Region
{
    Point point;
    double attribute = 0.0;
    double area_limit = 0.0;
};

// A chain of points: a closed polygon (the last point joins the first) or an
// open line.
struct Chain
{
    std::vector<Point> points;
    // the longest distance between points along it, added evenly between
    // the given points; no points are added if it is not positive
    double spacing = 0.0;
    // the boundary marker of its segments
    int marker = 0;
};

// A ring of finer triangles around a point, such as a well: a vertex at the
// center, a polygon of point_count points at the radius, and a region inside
// it and the domain, even with the center on the boundary or a segment
// across it.
struct Ring
{
    Point center;
    double radius = 0.0;
    int point_count = 0;
    double attribute = 0.0;
    double area_limit = 0.0;
    int marker = 0;
};

// One basin's side of a divide whose faces a Voronoi grid follows, from
// basin_geometries(): the divide as placed, the radius of its vertex pairs,
// and the cell corners on it, each with the distance to its nearest vertices.
struct DivideFaces
{
    std::vector<Point> line;
    double radius = 0.0;
    std::vector<Point> corners;
    std::vector<double> corner_radii;
};

// What to mesh.
struct Geometry
{
    // boundaries and internal boundaries the mesh follows
    std::vector<Chain> polygons;
    // polygons whose inside is not meshed
    std::vector<Chain> hole_polygons;
    // points inside holes bounded by the polygons
    std::vector<Point> holes;
    std::vector<Region> regions;
    // vertices the mesh includes
    std::vector<Point> points;
    // open lines the mesh follows, such as rivers
    std::vector<Chain> lines;
    std::vector<Ring> rings;
    // open lines and polygons that the faces of a Voronoi grid of the mesh
    // follow, such as a fault for HFB or a lake's shore, from vertex pairs
    // mirrored across them about a spacing apart; they are not segments, and
    // meshing fails, saying where, if one leaves the faces, as where it comes
    // within about two spacings of another, a segment, or a point
    std::vector<Chain> face_lines;
    std::vector<Chain> face_polygons;
    // divides meshed as face lines are after meshing, without vertex pairs of
    // their own; meshing fails if a vertex comes nearer a corner than its
    // radius
    std::vector<DivideFaces> divide_faces;
};

// The kind of a feature read from a GIS.
enum class FeatureKind
{
    POLYGON,
    HOLE_POLYGON,
    LINE,
    POINT,
};

// One part of a feature: its points, the row of the source it came from, and
// its values; a polygon's points are counterclockwise.
struct Feature
{
    FeatureKind kind = FeatureKind::POINT;
    std::vector<Point> points;
    // the elevation of each point, or none if the shape has none
    std::vector<double> z;
    int row = 0;
    int marker = 0;
    double spacing = 0.0;
    double attribute = 0.0;
    double area_limit = 0.0;
};

// What point features add to geometry.
enum class PointsAs
{
    VERTICES,
    REGIONS,
    HOLES,
};

// Options for meshing.
struct MeshOptions
{
    // the largest triangle area, or no limit if not positive
    double maximum_area = 0.0;
    // the smallest angle in degrees, at most 34, or no quality limit if 0
    double minimum_angle = 0.0;
    // points closer than this, or than 1e-12 of the largest coordinate if
    // that is larger, are merged, and a point that close to a segment
    // splits it
    double merge_distance = 0.0;
    // whether every triangle is Delaunay (Triangle's D switch), as a Voronoi
    // grid needs
    bool conforming_delaunay = false;
    // whether Triangle may add points on the boundary; without them (its Y
    // switch) the boundary must be split as finely as the triangles need
    bool boundary_points = true;
};

// Mesh the geometry. With face lines or polygons, the free vertices near them
// are removed after meshing and the rest meshed again without refinement, so
// no other vertex pulls the faces off them. The mesh covers the polygons (or
// what the segments enclose, without polygons), less everything inside a hole
// polygon, and has only the vertices its triangles use. A region's attribute
// and limit spread only up to segments; a ring's fill the ring. A repeated segment
// keeps the first one's marker, and segments and vertices with marker 0 on the
// mesh's boundary get marker 1, as Triangle gives them. The mesh has neighbors
// and segments, and one triangle attribute, its region's, when there are
// regions or rings. Warns of each line, hole polygon, ring, and point the mesh
// leaves out, of each polygon inside a hole polygon, of each region and hole
// point ignored, of vertices nearer a segment than a thousandth of the spacing,
// of hole polygons that cross the boundary or each other or lie inside one
// another, and of face lines and polygons simplified. Throws Error
// if the geometry or options are not valid, Triangle cannot mesh them, or no
// triangle is left.
Mesh generate_mesh(const Geometry & geometry, const MeshOptions & options);

// A face line as placed: its points after simplification and turns at its
// ends, and the radius of its vertex pairs.
struct PlacedFaceLine
{
    std::vector<Point> points;
    double radius = 0.0;
};

// Mesh the geometry as generate_mesh() does, and give each face line as placed.
Mesh generate_mesh(const Geometry & geometry, const MeshOptions & options,
                   std::vector<PlacedFaceLine> & placed);

// Add features to geometry: polygons, hole polygons, and lines with their
// spacing and marker, and points as vertices, regions with their attribute
// and area limit, or holes; generate_mesh() checks them.
void add_features(Geometry & geometry, const std::vector<Feature> & features, PointsAs points);

// The points of a chain with points added so no step is longer than its
// spacing.
std::vector<Point> densify(const Chain & chain, bool closed);

// A point strictly inside a simple polygon, without regard to other geometry;
// throws Error if none is found.
Point point_inside(const std::vector<Point> & polygon);

} // namespace mgu

#endif
