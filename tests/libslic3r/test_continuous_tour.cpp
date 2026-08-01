#include <catch2/catch_all.hpp>

#include <libslic3r/ContinuousTour.hpp>
#include <libslic3r/ClipperUtils.hpp>
#include <libslic3r/BoundingBox.hpp>

#include <cmath>
#include <string>

using namespace Slic3r;

namespace {

// A representative FDM setup: 0.4 nozzle, 0.42 line width, 0.2 layers.
constexpr double spacing_mm = 0.42;
constexpr double nozzle_mm  = 0.4;
constexpr double layer_h_mm = 0.2;

ContinuousTour::Params test_params()
{
    return ContinuousTour::Params::from_spacing(scale_(spacing_mm), layer_h_mm, nozzle_mm);
}

Polygon rectangle(double x0, double y0, double x1, double y1)
{
    Polygon p;
    p.points = { Point(scale_(x0), scale_(y0)), Point(scale_(x1), scale_(y0)), Point(scale_(x1), scale_(y1)),
                 Point(scale_(x0), scale_(y1)) };
    return p;
}

Polygon circle(double cx, double cy, double r, int n = 128)
{
    Polygon p;
    for (int i = 0; i < n; ++i) {
        const double a = 2. * M_PI * i / n;
        p.points.emplace_back(Point(scale_(cx + r * std::cos(a)), scale_(cy + r * std::sin(a))));
    }
    return p;
}

void add_hole(ExPolygon &ex, Polygon hole)
{
    hole.reverse();
    ex.holes.emplace_back(std::move(hole));
}

// Fraction of the island the tour actually covers, sweeping each segment by its own bead width.
double coverage(const ContinuousTour::Tour &tour, const ExPolygon &island)
{
    Polygons swept;
    for (size_t i = 0; i + 1 < tour.path.points.size(); ++i) {
        Polyline segment;
        segment.points.emplace_back(tour.path.points[i]);
        segment.points.emplace_back(tour.path.points[i + 1]);
        const float half = float(0.25 * (double(tour.widths[i]) + double(tour.widths[i + 1])));
        append(swept, offset(segment, half, ClipperLib::jtRound, 3.0));
    }
    return area(intersection(union_(swept), island)) / island.area();
}

// Total length of the tour that falls outside the island, in mm.
double excursion(const ContinuousTour::Tour &tour, const ExPolygon &island)
{
    double outside = 0.;
    for (const Polyline &pl : diff_pl(tour.path, island))
        outside += pl.length();
    return outside * SCALING_FACTOR;
}

// A shell of the given wall thickness, used to sweep thicknesses that divide the line width badly.
ExPolygon walled_shell(double wall)
{
    ExPolygon shell(rectangle(0, 0, 60, 40));
    add_hole(shell, rectangle(wall, wall, 60 - wall, 40 - wall));
    return shell;
}

struct NamedIsland
{
    const char *name;
    ExPolygon   island;
};

std::vector<NamedIsland> islands()
{
    ExPolygon annulus(circle(0, 0, 15));
    add_hole(annulus, circle(0, 0, 13.5));

    ExPolygon box_shell(rectangle(0, 0, 40, 40));
    add_hole(box_shell, rectangle(5, 5, 35, 35));

    ExPolygon ribbed(rectangle(0, 0, 40, 20));
    add_hole(ribbed, rectangle(2, 2, 12.5, 18));
    add_hole(ribbed, rectangle(14.5, 2, 25, 18));
    add_hole(ribbed, rectangle(27, 2, 38, 18));

    return { { "solid square", ExPolygon(rectangle(0, 0, 20, 20)) },
             { "solid disc", ExPolygon(circle(0, 0, 15)) },
             { "vase wall - 1.5 mm annulus", std::move(annulus) },
             { "box shell with a 5 mm wall", std::move(box_shell) },
             { "ribbed shell - the branching case", std::move(ribbed) } };
}

} // namespace

TEST_CASE("Continuous tour reduces a cross section to one closed path", "[ContinuousTour]")
{
    for (const NamedIsland &shape : islands()) {
        DYNAMIC_SECTION(shape.name)
        {
            const BoundingBox bbox = get_extents(shape.island);
            const Point       hint(bbox.center().x(), bbox.max.y());

            ContinuousTour::Tour tour;
            REQUIRE(ContinuousTour::generate(shape.island, test_params(), tour, &hint) == ContinuousTour::Result::Ok);

            REQUIRE(tour.path.points.size() > 3);
            REQUIRE(tour.path.points.front() == tour.path.points.back());
            REQUIRE(tour.widths.size() == tour.path.points.size());
            REQUIRE(tour.external.size() == tour.path.points.size());

            // Consecutive layers have to start in the same place, otherwise the travel the spiral
            // filter drops between them turns into a stray extrusion across the part.
            REQUIRE(tour.external.front() != 0);
            REQUIRE((tour.path.points.front() - hint).cast<double>().norm() * SCALING_FACTOR < 1.0);

            // A crossover must step across material, never jump a hole.
            REQUIRE(excursion(tour, shape.island) < 0.05);

            REQUIRE(coverage(tour, shape.island) > 0.98);
        }
    }
}

TEST_CASE("Continuous tour fills walls whose thickness does not divide by the line width", "[ContinuousTour]")
{
    // Fixed width concentric passes fall to around 70% here: the leftover core down the middle of the
    // wall is too narrow for another pass on each side, yet wider than the overlap can bridge. Arachne's
    // variable width beads are what hold this above 98% at every thickness.
    const double wall = GENERATE(0.9, 1.0, 1.2, 1.8, 2.0, 2.9, 3.6);

    DYNAMIC_SECTION("wall " << wall << " mm")
    {
        const ExPolygon      shell = walled_shell(wall);
        ContinuousTour::Tour tour;
        REQUIRE(ContinuousTour::generate(shell, test_params(), tour, nullptr) == ContinuousTour::Result::Ok);
        REQUIRE(coverage(tour, shell) > 0.98);
    }
}

TEST_CASE("Continuous tour refuses an island it cannot reduce to one path", "[ContinuousTour]")
{
    // A single ExPolygon is connected by definition, so Disconnected can only come from the passes:
    // this neck is far below one bead, Arachne drops it, and the two lobes end up with no crossover
    // between them. The tour has to refuse rather than jump the gap through open air.
    Polygon hourglass;
    for (const std::pair<double, double> &p :
         { std::make_pair(0., 0.), { 10., 0. }, { 10., 4.98 }, { 20., 4.98 }, { 20., 0. }, { 30., 0. }, { 30., 10. },
           { 20., 10. }, { 20., 5.02 }, { 10., 5.02 }, { 10., 10. }, { 0., 10. } })
        hourglass.points.emplace_back(Point(scale_(p.first), scale_(p.second)));

    ContinuousTour::Tour tour;
    REQUIRE(ContinuousTour::generate(ExPolygon(hourglass), test_params(), tour, nullptr) ==
            ContinuousTour::Result::Disconnected);
}

TEST_CASE("Continuous tour reports an island smaller than a single bead as empty", "[ContinuousTour]")
{
    ContinuousTour::Tour tour;
    REQUIRE(ContinuousTour::generate(ExPolygon(rectangle(0, 0, 0.05, 0.05)), test_params(), tour, nullptr) ==
            ContinuousTour::Result::Empty);
}
