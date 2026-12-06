// Features read from ESRI shapefiles with shapelib (src/shapelib/).

#include "shapefile.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <limits>
#include <locale>
#include <memory>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "error.hpp"
#include "shapelib/shapefil.h"

namespace triangle_utils
{

namespace
{

// shapelib's last message, which its hooks would otherwise print
std::string shapelib_message;

void keep_message(const char * text)
{
    shapelib_message = text;
}

// shapelib's file functions, keeping its messages
SAHooks hooks()
{
    SAHooks result;
    SASetupDefaultHooks(&result);
    result.Error = keep_message;
    return result;
}

struct ShapeFileClose
{
    void operator()(SHPInfo * file) const { SHPClose(file); }
};

struct DbfFileClose
{
    void operator()(DBFInfo * file) const { DBFClose(file); }
};

struct ShapeDestroy
{
    void operator()(SHPObject * shape) const { SHPDestroyObject(shape); }
};

// Error for a file that cannot be opened, with shapelib's reason.
Error open_error(const std::string & name)
{
    return Error(message("cannot open the shapefile ", name,
                         shapelib_message.empty() ? "" : ": " + shapelib_message));
}

// The keywords of the well-known text of a geographic coordinate system, in
// degrees: ESRI's and WKT 1's, and WKT 2's
const std::vector<std::string> GEOGRAPHIC_KEYWORDS{"GEOGCS", "GEOGCRS", "GEOGRAPHICCRS", "GEODCRS",
                                                   "GEODETICCRS"};
// those of a system that holds another first, the one checked: a compound
// system's horizontal part, and the source of a bound system
const std::vector<std::string> HOLDING_KEYWORDS{"COMPD_CS", "COMPOUNDCRS", "BOUNDCRS", "SOURCECRS"};

// those of a projected system, whose unit is checked
const std::vector<std::string> PROJECTED_KEYWORDS{"PROJCS", "PROJCRS", "PROJECTEDCRS"};
// the meters in a meter, an international foot, and a US survey foot, which
// a projected system's unit may be
constexpr double UNIT_METERS[]{1.0, 0.3048, 1200.0 / 3937.0};
// the fraction within which a unit's meters match
constexpr double UNIT_FRACTION = 1e-6;

// Whether a character is part of a keyword; ASCII only, since the locale
// may count the bytes of a byte-order mark as letters.
bool keyword_character(char c)
{
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

// The next keyword from a position in well-known text, upper case, and
// where it ends.
std::pair<std::string, std::size_t> keyword_from(const std::string & text, std::size_t at)
{
    while (at < text.size() && !keyword_character(text[at])) at++;
    std::string keyword;
    for (; at < text.size() && keyword_character(text[at]); at++)
        keyword +=
            static_cast<char>(text[at] >= 'a' && text[at] <= 'z' ? text[at] - 'a' + 'A' : text[at]);
    return {keyword, at};
}

// The name of the item whose keyword ends at a position, the quoted text
// that opens its brackets, or "" if it has none, and where the name ends.
std::pair<std::string, std::size_t> name_after(const std::string & text, std::size_t at)
{
    const std::size_t start = at;
    auto skip_spaces = [&]
    {
        while (at < text.size() && std::isspace(static_cast<unsigned char>(text[at]))) at++;
    };
    skip_spaces();
    if (at >= text.size() || (text[at] != '[' && text[at] != '(')) return {"", start};
    at++;
    skip_spaces();
    if (at >= text.size() || text[at] != '"') return {"", start};
    const std::size_t close = text.find('"', at + 1);
    if (close == std::string::npos) return {"", start};
    return {text.substr(at + 1, close - at - 1), close + 1};
}

// The name and meters of the unit of the projected system whose keyword
// ends at a position: its UNIT or LENGTHUNIT, or that of its first axis;
// a unit inside another item, such as a parameter's, is not its own. The
// meters are 0 if none is found.
std::pair<std::string, double> projected_unit(const std::string & text, std::size_t at)
{
    // the keywords of the items open around the position
    std::vector<std::string> open;
    std::string keyword;
    for (; at < text.size(); at++)
    {
        const char c = text[at];
        if (c == '"')
        {
            const std::size_t close = text.find('"', at + 1);
            if (close == std::string::npos) break;
            at = close;
            keyword.clear();
        }
        else if (keyword_character(c))
            keyword += static_cast<char>(c >= 'a' && c <= 'z' ? c - 'a' + 'A' : c);
        else if (c == '[' || c == '(')
        {
            const bool own = open.size() == 1 || (open.size() == 2 && open[1] == "AXIS");
            if (own && (keyword == "UNIT" || keyword == "LENGTHUNIT"))
            {
                const auto [unit, end] = name_after(text, at);
                std::size_t comma = text.find(',', end);
                if (comma == std::string::npos) break;
                // read in the classic locale, whatever the process's is
                std::istringstream number(text.substr(comma + 1));
                number.imbue(std::locale::classic());
                double meters = 0.0;
                if (!(number >> meters)) meters = 0.0;
                return {unit, meters};
            }
            open.push_back(keyword);
            keyword.clear();
        }
        else if (c == ']' || c == ')')
        {
            if (open.empty()) break;
            open.pop_back();
            if (open.empty()) break;
            keyword.clear();
        }
        else if (!std::isspace(static_cast<unsigned char>(c)))
            keyword.clear();
    }
    return {"", 0.0};
}

// Throw Error if the shapefile's .prj file, if it has one, gives a
// geographic coordinate system, since the mesh is in x and y, and warn if it
// gives a projected one in a unit other than feet or meters.
void check_projection(const std::string & name)
{
    // the name without its extension, as shapelib opens the files
    std::string base = name;
    const std::size_t dot = base.find_last_of('.');
    const std::size_t separator = base.find_last_of("/\\");
    if (dot != std::string::npos && (separator == std::string::npos || dot > separator))
        base.resize(dot);
    std::ifstream file(base + ".prj");
    if (!file) file.open(base + ".PRJ");
    if (!file) return;
    std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    // UTF-16 text, as some programs write, read as its ASCII characters
    text.erase(std::remove(text.begin(), text.end(), '\0'), text.end());
    auto [keyword, end] = keyword_from(text, 0);
    while (std::find(HOLDING_KEYWORDS.begin(), HOLDING_KEYWORDS.end(), keyword) !=
           HOLDING_KEYWORDS.end())
    {
        // past the holding system's name, if it has one, to what it holds
        std::tie(keyword, end) = keyword_from(text, name_after(text, end).second);
    }
    const std::string system = name_after(text, end).first;
    if (std::find(PROJECTED_KEYWORDS.begin(), PROJECTED_KEYWORDS.end(), keyword) !=
        PROJECTED_KEYWORDS.end())
    {
        const auto [unit, meters] = projected_unit(text, end);
        if (meters > 0.0 &&
            std::none_of(std::begin(UNIT_METERS), std::end(UNIT_METERS), [&](double known)
                         { return std::abs(meters - known) <= UNIT_FRACTION * known; }))
            warn("the coordinates of ", name, " are in ", unit.empty() ? "a unit" : unit, " (",
                 meters, " m), not feet or meters, so lengths and areas are in that unit");
        return;
    }
    if (std::find(GEOGRAPHIC_KEYWORDS.begin(), GEOGRAPHIC_KEYWORDS.end(), keyword) ==
        GEOGRAPHIC_KEYWORDS.end())
        return;
    throw Error(message("the coordinates of ", name, " are geographic (",
                        system.empty() ? keyword : system,
                        "), in degrees; project them to a coordinate system in feet or "
                        "meters"));
}

// Twice the signed area of a ring, positive if counterclockwise.
double twice_area(const std::vector<Point> & ring)
{
    // relative to the first point, so a small ring far from the origin keeps
    // its sign
    double sum = 0.0;
    for (std::size_t i = 1; i + 1 < ring.size(); i++)
        sum += (ring[i].x - ring[0].x) * (ring[i + 1].y - ring[0].y) -
               (ring[i + 1].x - ring[0].x) * (ring[i].y - ring[0].y);
    return sum;
}

// The points of a part of a shape, and their elevations if it has them.
struct Part
{
    FeatureKind kind = FeatureKind::POINT;
    std::vector<Point> points;
    std::vector<double> z;
};

// A ring's points counterclockwise from its first, without a last point
// that repeats the first.
void make_counterclockwise(Part & ring)
{
    auto & points = ring.points;
    if (points.size() > 1 && points.front().x == points.back().x &&
        points.front().y == points.back().y)
    {
        points.pop_back();
        if (!ring.z.empty()) ring.z.pop_back();
    }
    if (twice_area(points) < 0.0)
    {
        std::reverse(points.begin() + 1, points.end());
        if (!ring.z.empty()) std::reverse(ring.z.begin() + 1, ring.z.end());
    }
}

// Whether text, without its surrounding spaces, is wholly a number, read
// with a decimal point whatever the locale.
bool read_number(const std::string & text, double & number)
{
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) return false;
    std::istringstream stream(text.substr(first, text.find_last_not_of(' ') + 1 - first));
    stream.imbue(std::locale::classic());
    stream >> number;
    return !stream.fail() && stream.peek() == std::char_traits<char>::eof();
}

// The value of a feature from a row of the .dbf file.
class ValueReader
{
public:
    ValueReader(DBFInfo * dbf, const FeatureValue & value, const char * name, bool whole)
        : m_dbf(dbf), m_value(value), m_name(name), m_whole(whole)
    {
        if (value.field.empty())
        {
            check(value.number, name);
            return;
        }
        if (dbf == nullptr)
            throw Error(message("the ", name, " field ", value.field,
                                " cannot be read, since the shapefile has no .dbf file"));
        int found = 0;
        for (int field = 0; field < DBFGetFieldCount(dbf); field++)
        {
            char field_name[XBASE_FLDNAME_LEN_READ + 1] = {};
            DBFGetFieldInfo(dbf, field, field_name, nullptr, nullptr);
            if (value.field == field_name)
            {
                m_field = field;
                found++;
            }
        }
        if (found == 0)
            throw Error(message("the ", name, " field ", value.field, " is not in the .dbf file"));
        if (found > 1)
            throw Error(message("the ", name, " field ", value.field,
                                " is in the .dbf file more than once"));
        m_type = DBFGetFieldInfo(dbf, m_field, nullptr, nullptr, nullptr);
        if (m_type != FTString && m_type != FTInteger && m_type != FTDouble)
            throw Error(
                message("the ", name, " field ", value.field, " is not a number or text field"));
    }

    // The value of a row.
    double operator()(int row) const
    {
        if (m_field < 0) return m_value.number;
        const std::string where =
            message("the ", m_name, " field ", m_value.field, " in row ", row);
        if (DBFIsAttributeNULL(m_dbf, row, m_field)) throw Error(where + " has no value");
        // an integer field as a double too, as gridgen#188 found its values
        // need; shapelib's atof would read text that is not a number as 0
        double number = 0.0;
        const std::string text = DBFReadStringAttribute(m_dbf, row, m_field);
        if (!read_number(text, number))
            throw Error(message(where, " is \"", text, "\", not a number"));
        check(number, where.c_str());
        return number;
    }

private:
    void check(double number, const char * where) const
    {
        if (!std::isfinite(number)) throw Error(message(where, " is not a finite number"));
        if (m_whole && number != std::floor(number))
            throw Error(message(where, " is ", number, ", not a whole number"));
        if (m_whole && std::abs(number) > std::numeric_limits<int>::max())
            throw Error(message(where, " is ", number, ", outside the range of a marker, -",
                                std::numeric_limits<int>::max(), " to ",
                                std::numeric_limits<int>::max()));
    }

    DBFInfo * m_dbf;
    FeatureValue m_value;
    const char * m_name;
    bool m_whole;
    int m_field = -1;
    DBFFieldType m_type = FTInvalid;
};

} // namespace

std::vector<Feature> read_shapefile(const std::string & name, const FeatureValues & values)
{
    const SAHooks file_hooks = hooks();
    shapelib_message.clear();
    const std::unique_ptr<SHPInfo, ShapeFileClose> shapes(
        SHPOpenLL(name.c_str(), "rb", &file_hooks));
    if (!shapes) throw open_error(name);
    check_projection(name);
    int shape_count = 0, shape_type = 0;
    SHPGetInfo(shapes.get(), &shape_count, &shape_type, nullptr, nullptr);

    // the .dbf file only if a value comes from it
    std::unique_ptr<DBFInfo, DbfFileClose> dbf;
    for (const FeatureValue * value :
         {&values.marker, &values.spacing, &values.attribute, &values.area_limit})
        if (!value->field.empty() && !dbf)
        {
            shapelib_message.clear();
            dbf.reset(DBFOpenLL(name.c_str(), "rb", &file_hooks));
            if (!dbf)
                throw Error(message("cannot open the .dbf file of ", name,
                                    shapelib_message.empty() ? "" : ": " + shapelib_message));
            if (DBFGetRecordCount(dbf.get()) < shape_count)
                throw Error(message("the .dbf file of ", name, " has ",
                                    DBFGetRecordCount(dbf.get()), " rows, but the shapefile has ",
                                    shape_count, " shapes"));
        }
    const ValueReader marker(dbf.get(), values.marker, "marker", true);
    const ValueReader spacing(dbf.get(), values.spacing, "spacing", false);
    const ValueReader attribute(dbf.get(), values.attribute, "attribute", false);
    const ValueReader area_limit(dbf.get(), values.area_limit, "area limit", false);

    std::vector<Feature> features;
    for (int row = 0; row < shape_count; row++)
    {
        shapelib_message.clear();
        const std::unique_ptr<SHPObject, ShapeDestroy> shape(SHPReadObject(shapes.get(), row));
        if (!shape)
            throw Error(message("shape ", row, " of ", name, " cannot be read",
                                shapelib_message.empty() ? "" : ": " + shapelib_message));
        if (shape->nSHPType == SHPT_NULL || shape->nVertices == 0) continue;
        const int type = shape->nSHPType;
        const bool polygon = type == SHPT_POLYGON || type == SHPT_POLYGONZ || type == SHPT_POLYGONM;
        // a polygon's outer rings clockwise and its holes counterclockwise,
        // as a shapefile should have them
        if (polygon)
        {
            // as a plain polygon, since shapelib does not test a ring whose z
            // varies for being inside another, and the mesh is in x and y
            shape->nSHPType = SHPT_POLYGON;
            SHPRewindObject(shapes.get(), shape.get());
        }

        const bool has_z = type == SHPT_POINTZ || type == SHPT_MULTIPOINTZ || type == SHPT_ARCZ ||
                           type == SHPT_POLYGONZ || type == SHPT_MULTIPATCH;
        // the points of each part, or of each point
        std::vector<Part> parts;
        const auto points_of = [&](FeatureKind kind, int start, int end)
        {
            Part points{kind, {}, {}};
            for (int vertex = start; vertex < end; vertex++)
            {
                points.points.push_back({shape->padfX[vertex], shape->padfY[vertex]});
                if (has_z) points.z.push_back(shape->padfZ[vertex]);
            }
            return points;
        };
        const auto part_points = [&](FeatureKind kind, int part)
        {
            const int start = shape->nParts == 0 ? 0 : shape->panPartStart[part];
            const int end =
                part + 1 < shape->nParts ? shape->panPartStart[part + 1] : shape->nVertices;
            return points_of(kind, start, end);
        };
        if (type == SHPT_POINT || type == SHPT_POINTZ || type == SHPT_POINTM ||
            type == SHPT_MULTIPOINT || type == SHPT_MULTIPOINTZ || type == SHPT_MULTIPOINTM)
        {
            for (int vertex = 0; vertex < shape->nVertices; vertex++)
                parts.push_back(points_of(FeatureKind::POINT, vertex, vertex + 1));
        }
        else if (type == SHPT_ARC || type == SHPT_ARCZ || type == SHPT_ARCM)
        {
            for (int part = 0; part < std::max(shape->nParts, 1); part++)
                parts.push_back(part_points(FeatureKind::LINE, part));
        }
        else if (polygon)
        {
            for (int part = 0; part < std::max(shape->nParts, 1); part++)
            {
                Part ring = part_points(FeatureKind::POLYGON, part);
                if (twice_area(ring.points) > 0.0) ring.kind = FeatureKind::HOLE_POLYGON;
                make_counterclockwise(ring);
                parts.push_back(std::move(ring));
            }
        }
        else if (type == SHPT_MULTIPATCH)
        {
            bool after_first = false;
            for (int part = 0; part < shape->nParts; part++)
            {
                const int part_type = shape->panPartType[part];
                if (part_type == SHPP_TRISTRIP || part_type == SHPP_TRIFAN)
                    throw Error(message("shape ", row, " of ", name,
                                        " is a multipatch of triangles; convert it to polygons, "
                                        "for example with ogr2ogr -nlt MULTIPOLYGON"));
                // a first ring begins a polygon, and the rings after it are
                // its holes; rings after no first ring are polygons
                if (part_type == SHPP_FIRSTRING)
                    after_first = true;
                else if (part_type != SHPP_RING)
                    after_first = false;
                const bool polygon = part_type == SHPP_OUTERRING || part_type == SHPP_FIRSTRING ||
                                     (part_type == SHPP_RING && !after_first);
                const FeatureKind kind = polygon ? FeatureKind::POLYGON : FeatureKind::HOLE_POLYGON;
                Part ring = part_points(kind, part);
                make_counterclockwise(ring);
                parts.push_back(std::move(ring));
            }
        }
        else
            throw Error(message("shape ", row, " of ", name, " has shape type ", type,
                                ", which is not a point, line, polygon, or multipatch"));

        Feature feature;
        feature.row = row;
        feature.marker = static_cast<int>(marker(row));
        feature.spacing = spacing(row);
        feature.attribute = attribute(row);
        feature.area_limit = area_limit(row);
        for (Part & part : parts)
        {
            if (part.points.empty()) continue;
            feature.kind = part.kind;
            feature.points = std::move(part.points);
            feature.z = std::move(part.z);
            features.push_back(feature);
        }
    }
    return features;
}

} // namespace triangle_utils
