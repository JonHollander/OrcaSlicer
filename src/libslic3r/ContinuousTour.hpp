#ifndef slic3r_ContinuousTour_hpp_
#define slic3r_ContinuousTour_hpp_

#include "ExPolygon.hpp"
#include "Polyline.hpp"

namespace Slic3r {

// Builds a single continuous closed toolpath that covers a whole layer cross section.
//
// The passes come from Arachne, the same variable width wall generator concentric infill uses, so a
// wall is filled exactly however its thickness happens to divide by the nozzle width - fixed width
// passes leave a bare stripe down the middle of anything that does not divide evenly. Passes that lie
// about one bead apart are neighbours; a minimum spanning tree over that neighbourhood is turned into
// one closed tour by splicing every pass into its parent where the two come closest.
//
// The result starts and ends at the same point on the outermost pass, so consecutive layers chain
// together with no travel between them - which is what lets the spiral vase Z ramp be applied to a
// fully filled cross section rather than to a single perimeter.
namespace ContinuousTour {

struct Params
{
    // Nominal bead width / spacing (scaled).
    coord_t  spacing = 0;
    // Layer height, needed by the Arachne bead distribution.
    coordf_t layer_height = 0.;
    // Smallest nozzle in use, which sets the minimum printable bead.
    double   min_nozzle_diameter = 0.;
    // Two passes closer than this may be linked by a crossover (scaled).
    coord_t  max_link_distance = 0;
    // Passes shorter than this cannot host a crossover and are discarded (scaled).
    coord_t  min_loop_length = 0;

    static Params from_spacing(coord_t spacing, coordf_t layer_height, double min_nozzle_diameter);
};

// A closed tour: path.front() == path.back(). widths[i] is the extrusion width at path[i], and
// external[i] marks path[i] as lying on an outermost pass, so the caller can give those stretches the
// external perimeter role.
struct Tour
{
    Polyline             path;
    std::vector<coord_t> widths;
    std::vector<char>    external;

    bool empty() const { return this->path.size() < 2; }
    void clear() { this->path.clear(); this->widths.clear(); this->external.clear(); }
};

enum class Result {
    Ok,
    // The island is too small to hold even one pass.
    Empty,
    // The passes fall into more than one group that cannot be linked without leaving the island.
    Disconnected,
};

// Builds a single closed tour covering `island` at ~100% density.
// When `start_hint` is given the tour is seeded at the point of the outermost pass closest to it,
// so that consecutive layers start near each other.
Result generate(const ExPolygon &island, const Params &params, Tour &out, const Point *start_hint = nullptr);

} // namespace ContinuousTour
} // namespace Slic3r

#endif // slic3r_ContinuousTour_hpp_
