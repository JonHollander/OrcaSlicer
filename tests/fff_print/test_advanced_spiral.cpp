#include <catch2/catch_all.hpp>

#include "libslic3r/Exception.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Print.hpp"
#include "test_helpers.hpp"

#include <cmath>
#include <set>
#include <string>
#include <vector>

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {

constexpr double layer_height = 0.2;
constexpr double cube_size    = 20.;

std::initializer_list<ConfigBase::SetDeserializeItem> advanced_spiral_config(const char *z_mode)
{
    return { { "spiral_mode_advanced", "1" },
             { "spiral_advanced_z_mode", z_mode },
             { "layer_height", "0.2" },
             { "initial_layer_print_height", "0.2" },
             { "skirt_loops", "0" },
             { "brim_type", "no_brim" },
             { "enable_support", "0" },
             { "use_relative_e_distances", "1" } };
}

struct Move
{
    double z          = 0.;
    double dist_xy    = 0.;
    bool   extruding  = false;
    bool   retracting = false;
};

std::vector<Move> parse_moves(const std::string &gcode)
{
    std::vector<Move> moves;
    GCodeReader       reader;
    reader.parse_buffer(gcode, [&moves](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (!line.cmd_is("G1"))
            return;
        moves.push_back(Move{ line.new_Z(self), line.dist_XY(self), line.extruding(self), line.retracting(self) });
    });
    return moves;
}

// The first layer is deliberately not spiralled - GCode::process_layer holds it back until the skirt
// height is cleared - so it still carries the approach travel. Everything above it is the mode proper.
bool above_first_layer(const Move &m) { return m.z > layer_height + EPSILON; }

double extruded_length(const std::string &gcode)
{
    double total = 0.;
    for (const Move &m : parse_moves(gcode))
        if (m.extruding)
            total += m.dist_xy;
    return total;
}

} // namespace

TEST_CASE("Advanced spiral is off by default and leaves slicing untouched", "[AdvancedSpiral][Regression]")
{
    REQUIRE(DynamicPrintConfig::full_print_config().opt_bool("spiral_mode_advanced") == false);

    // Setting the key to its default must produce exactly the G-code an unaware config produces,
    // which is what keeps existing projects and profiles reproducing byte for byte.
    const std::string untouched      = slice({ cube(cube_size) }, { { "layer_height", "0.3" } });
    const std::string explicitly_off = slice({ cube(cube_size) }, { { "layer_height", "0.3" }, { "spiral_mode_advanced", "0" } });
    REQUIRE(untouched == explicitly_off);
}

TEST_CASE("Advanced spiral prints without retracting", "[AdvancedSpiral]")
{
    const std::string gcode = slice({ cube(cube_size) }, advanced_spiral_config("continuous"));
    REQUIRE(!gcode.empty());

    int retractions = 0;
    for (const Move &m : parse_moves(gcode))
        if (above_first_layer(m) && m.retracting)
            ++retractions;

    REQUIRE(retractions == 0);
}

TEST_CASE("Advanced spiral prints each layer as one uninterrupted path", "[AdvancedSpiral]")
{
    const std::string gcode = slice({ cube(cube_size) }, advanced_spiral_config("continuous"));

    int travels = 0;
    for (const Move &m : parse_moves(gcode))
        if (above_first_layer(m) && !m.extruding && m.dist_xy > 0.1)
            ++travels;

    REQUIRE(travels == 0);
}

TEST_CASE("Advanced spiral in continuous Z ramps height along the path", "[AdvancedSpiral]")
{
    const std::vector<Move> moves = parse_moves(slice({ cube(cube_size) }, advanced_spiral_config("continuous")));
    REQUIRE(!moves.empty());

    SECTION("Z never steps back")
    {
        double highest = -1.;
        for (const Move &m : moves) {
            REQUIRE(m.z >= highest - EPSILON);
            highest = std::max(highest, m.z);
        }
    }

    SECTION("Z takes far more values than there are layers")
    {
        // A ramp gives a fresh Z on essentially every extruding move; flat layers give one each.
        std::set<double> zs;
        for (const Move &m : moves)
            zs.insert(std::round(m.z * 1000.) / 1000.);
        REQUIRE(zs.size() > 10 * size_t(cube_size / layer_height));
    }
}

TEST_CASE("Advanced spiral in planar Z keeps every layer flat", "[AdvancedSpiral]")
{
    const std::vector<Move> moves = parse_moves(slice({ cube(cube_size) }, advanced_spiral_config("planar")));
    REQUIRE(!moves.empty());

    std::set<double> extruding_zs;
    for (const Move &m : moves)
        if (m.extruding)
            extruding_zs.insert(std::round(m.z * 1000.) / 1000.);

    // 20 mm of cube in 0.2 mm layers, so one extrusion height per layer and no more.
    REQUIRE(extruding_zs.size() == size_t(cube_size / layer_height));
}

TEST_CASE("Advanced spiral fills the whole cross section, not just its outline", "[AdvancedSpiral]")
{
    // This is what separates the mode from classic spiral vase: a solid 20 mm layer takes hundreds of
    // millimetres of path, where the outline alone would take 80.
    const double outline_only = 4. * cube_size * (cube_size / layer_height);
    REQUIRE(extruded_length(slice({ cube(cube_size) }, advanced_spiral_config("planar"))) > 5. * outline_only);
}

TEST_CASE("Advanced spiral rejects a layer with more than one island", "[AdvancedSpiral]")
{
    Slic3r::Print print;
    Slic3r::Model model;
    init_print({ TestMesh::two_hollow_squares }, print, model, advanced_spiral_config("continuous"));

    // One object whose every layer holds two separate islands cannot be reduced to a single path.
    REQUIRE_THROWS_AS(print.process(), Slic3r::SlicingError);
}

TEST_CASE("Advanced spiral and spiral vase cannot both be enabled", "[AdvancedSpiral]")
{
    Slic3r::Print print;
    Slic3r::Model model;
    init_print({ cube(cube_size) }, print, model,
               { { "spiral_mode", "1" },
                 { "spiral_mode_advanced", "1" },
                 { "wall_loops", "1" },
                 { "top_shell_layers", "0" },
                 { "sparse_infill_density", "0" } });

    std::vector<StringObjectException> warnings;
    const StringObjectException        error = print.validate(&warnings);
    REQUIRE(!error.string.empty());
    REQUIRE(error.opt_key == "spiral_mode_advanced");
}
