#include "ContinuousTour.hpp"

#include "Arachne/WallToolPaths.hpp"
#include "BoundingBox.hpp"
#include "ClipperUtils.hpp"
#include "Polygon.hpp"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <unordered_map>

namespace Slic3r {
namespace ContinuousTour {

Params Params::from_spacing(coord_t spacing, coordf_t layer_height, double min_nozzle_diameter)
{
    Params p;
    p.spacing             = spacing;
    p.layer_height        = layer_height;
    p.min_nozzle_diameter = min_nozzle_diameter;
    // Neighbouring passes sit one bead apart; the two innermost passes of a wall can be up to two
    // beads apart where the thickness does not divide evenly. Anything beyond that is not a neighbour.
    p.max_link_distance   = coord_t(2.5 * double(spacing));
    p.min_loop_length     = 3 * spacing;
    return p;
}

namespace {

struct Pass
{
    // Closed: points.front() is not repeated at the end.
    Points               points;
    std::vector<coord_t> widths; // one per point
    int                  level = 0;
};

// A crossover candidate: vertex a_idx of pass a is the closest point to vertex b_idx of pass b.
struct Link
{
    uint32_t a = 0, b = 0;
    uint32_t a_idx = 0, b_idx = 0;
    coord_t  dist2 = 0;
};

class DisjointSet
{
public:
    explicit DisjointSet(size_t n) : m_parent(n) { std::iota(m_parent.begin(), m_parent.end(), uint32_t(0)); }
    uint32_t find(uint32_t x)
    {
        while (m_parent[x] != x) {
            m_parent[x] = m_parent[m_parent[x]];
            x           = m_parent[x];
        }
        return x;
    }
    bool merge(uint32_t a, uint32_t b)
    {
        a = this->find(a);
        b = this->find(b);
        if (a == b)
            return false;
        m_parent[b] = a;
        return true;
    }

private:
    std::vector<uint32_t> m_parent;
};

inline int64_t floor_div(coord_t v, coord_t d) { return v >= 0 ? int64_t(v / d) : -int64_t((-int64_t(v) + d - 1) / d); }

inline uint64_t cell_key(int64_t cx, int64_t cy) { return (uint64_t(uint32_t(int32_t(cx))) << 32) | uint64_t(uint32_t(int32_t(cy))); }

inline double pass_length(const Points &pts)
{
    double len = 0.;
    for (size_t i = 0; i < pts.size(); ++i)
        len += (pts[(i + 1) % pts.size()] - pts[i]).cast<double>().norm();
    return len;
}

// Subdivides so that no segment is longer than max_length, interpolating the width along the way.
// A crossover resumes on its parent at the next vertex, so long segments would make it cut a chord
// across the island instead of stepping across one bead.
void densify(Pass &pass, coord_t max_length)
{
    Points               pts;
    std::vector<coord_t> widths;
    const size_t         n = pass.points.size();
    pts.reserve(n);
    widths.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const Point  &a  = pass.points[i];
        const Point  &b  = pass.points[(i + 1) % n];
        const double  d  = (b - a).cast<double>().norm();
        const size_t  nc = (d > double(max_length)) ? size_t(d / double(max_length)) : 0;
        pts.emplace_back(a);
        widths.emplace_back(pass.widths[i]);
        for (size_t k = 1; k <= nc; ++k) {
            const double t = double(k) / double(nc + 1);
            pts.emplace_back(a + ((b - a).cast<double>() * t).cast<coord_t>());
            widths.emplace_back(coord_t(pass.widths[i] + t * (double(pass.widths[(i + 1) % n]) - double(pass.widths[i]))));
        }
    }
    pass.points = std::move(pts);
    pass.widths = std::move(widths);
}

// Turns an open bead - the one Arachne runs down the middle of a thin feature, with no companion
// coming back the other way - into a closed pass, by splitting it into two half width beads laid
// either side of its centreline and joined at the ends. The strip stays covered end to end, whereas
// simply dropping the bead leaves a bare stripe down the middle of every wall whose thickness needs
// an odd number of beads, and retracing it on the centreline would deposit the material twice over.
void split_odd_bead(Pass &pass)
{
    const size_t         m = pass.points.size();
    Points               out;
    std::vector<coord_t> widths;
    out.reserve(2 * m);
    widths.reserve(2 * m);

    std::vector<Vec2d> normals(m);
    for (size_t i = 0; i < m; ++i) {
        const Point &prev = pass.points[i == 0 ? 0 : i - 1];
        const Point &next = pass.points[i + 1 == m ? i : i + 1];
        Vec2d        dir  = (next - prev).cast<double>();
        const double len  = dir.norm();
        normals[i]        = len > 0. ? Vec2d(-dir.y() / len, dir.x() / len) : Vec2d(0., 0.);
    }

    for (size_t i = 0; i < m; ++i) {
        out.emplace_back(pass.points[i] + (normals[i] * (0.25 * double(pass.widths[i]))).cast<coord_t>());
        widths.emplace_back(pass.widths[i] / 2);
    }
    for (size_t i = m; i-- > 0;) {
        out.emplace_back(pass.points[i] - (normals[i] * (0.25 * double(pass.widths[i]))).cast<coord_t>());
        widths.emplace_back(pass.widths[i] / 2);
    }

    pass.points = std::move(out);
    pass.widths = std::move(widths);
}

// Runs Arachne over the island and turns every bead into a closed pass.
void build_passes(const ExPolygon &island, const Params &params, std::vector<Pass> &passes)
{
    const Point   bbox_size    = island.contour.bounding_box().size();
    const size_t  inset_count  = size_t(std::max(bbox_size.x(), bbox_size.y()) / params.spacing) + 1;
    const double  nozzle       = params.min_nozzle_diameter;

    Arachne::WallToolPathsParams input_params;
    input_params.min_bead_width                = 0.85 * nozzle;
    input_params.min_feature_size              = 0.25 * nozzle;
    input_params.wall_transition_length        = 1.0 * nozzle;
    input_params.wall_transition_angle         = 10.;
    input_params.wall_transition_filter_deviation = 0.25 * nozzle;
    input_params.wall_distribution_count       = 1;

    Polygons               outline = to_polygons(island);
    Arachne::WallToolPaths tool_paths(outline, params.spacing, params.spacing, inset_count, 0, params.layer_height, input_params);

    for (const Arachne::VariableWidthLines &group : tool_paths.getToolPaths())
        for (const Arachne::ExtrusionLine &line : group) {
            if (line.junctions.size() < 2)
                continue;
            Pass pass;
            pass.level = int(line.inset_idx);
            // Arachne repeats the first junction at the end of a closed line.
            const size_t n = line.junctions.size() - (line.junctions.front().p == line.junctions.back().p ? 1 : 0);
            pass.points.reserve(n);
            pass.widths.reserve(n);
            for (size_t i = 0; i < n; ++i) {
                pass.points.emplace_back(line.junctions[i].p);
                pass.widths.emplace_back(line.junctions[i].w);
            }
            if (!line.is_closed) {
                if (pass.points.size() < 2)
                    continue;
                split_odd_bead(pass);
            }
            if (pass.points.size() >= 3 && pass_length(pass.points) >= double(params.min_loop_length))
                passes.emplace_back(std::move(pass));
        }

    for (Pass &pass : passes)
        densify(pass, params.spacing);
}

// Finds, for every pair of passes that come within max_link_distance, the closest pair of vertices.
// A uniform grid keyed on max_link_distance keeps this near linear; passes more than one bead apart
// in depth can never touch, so they are skipped outright.
void collect_links(const std::vector<Pass> &passes, const Params &params, std::vector<Link> &links)
{
    const coord_t cell   = params.max_link_distance;
    const coord_t max_d2 = params.max_link_distance * params.max_link_distance;

    std::unordered_map<uint64_t, std::vector<std::pair<uint32_t, uint32_t>>> grid;
    for (uint32_t i = 0; i < uint32_t(passes.size()); ++i)
        for (uint32_t k = 0; k < uint32_t(passes[i].points.size()); ++k) {
            const Point &p = passes[i].points[k];
            grid[cell_key(floor_div(p.x(), cell), floor_div(p.y(), cell))].emplace_back(i, k);
        }

    std::unordered_map<uint64_t, Link> best;
    for (uint32_t i = 0; i < uint32_t(passes.size()); ++i)
        for (uint32_t k = 0; k < uint32_t(passes[i].points.size()); ++k) {
            const Point  &p  = passes[i].points[k];
            const int64_t cx = floor_div(p.x(), cell);
            const int64_t cy = floor_div(p.y(), cell);
            for (int dx = -1; dx <= 1; ++dx)
                for (int dy = -1; dy <= 1; ++dy) {
                    auto it = grid.find(cell_key(cx + dx, cy + dy));
                    if (it == grid.end())
                        continue;
                    for (const std::pair<uint32_t, uint32_t> &e : it->second) {
                        const uint32_t j = e.first;
                        // Each unordered pair is resolved from the lower-indexed pass only.
                        if (j <= i || std::abs(passes[i].level - passes[j].level) > 2)
                            continue;
                        const coord_t d2 = (passes[j].points[e.second] - p).squaredNorm();
                        if (d2 > max_d2)
                            continue;
                        const uint64_t key = (uint64_t(i) << 32) | uint64_t(j);
                        auto           bit = best.find(key);
                        if (bit == best.end())
                            best.emplace(key, Link{ i, j, k, e.second, d2 });
                        else if (d2 < bit->second.dist2)
                            bit->second = Link{ i, j, k, e.second, d2 };
                    }
                }
        }

    links.reserve(best.size());
    for (const std::pair<const uint64_t, Link> &kv : best)
        links.emplace_back(kv.second);
    std::sort(links.begin(), links.end(), [](const Link &l, const Link &r) {
        return l.dist2 != r.dist2 ? l.dist2 < r.dist2 : std::tie(l.a, l.b) < std::tie(r.a, r.b);
    });
}

// A crossover is only usable if the material it jumps across is actually there. A small tolerance
// absorbs the numerical noise Clipper leaves behind when a segment grazes the boundary.
bool crossover_inside(const Point &a, const Point &b, const ExPolygon &island, coord_t tolerance)
{
    Polyline connector;
    connector.points.emplace_back(a);
    connector.points.emplace_back(b);
    double outside = 0.;
    for (const Polyline &pl : diff_pl(connector, island))
        outside += pl.length();
    return outside <= double(tolerance);
}

// The tour is rooted at the island's own outer boundary, so it always starts on the visible surface.
uint32_t pick_root(const std::vector<Pass> &passes)
{
    uint32_t root      = 0;
    double   best_area = -std::numeric_limits<double>::max();
    for (uint32_t i = 0; i < uint32_t(passes.size()); ++i) {
        if (passes[i].level != 0)
            continue;
        Polygon poly;
        poly.points = passes[i].points;
        // Arachne does not give its beads a consistent winding, so compare enclosed area, not signed
        // area - the island's own boundary is simply the biggest of the outermost beads.
        const double area = std::abs(poly.area());
        if (area > best_area) {
            best_area = area;
            root      = i;
        }
    }
    return root;
}

} // namespace

Result generate(const ExPolygon &island, const Params &params, Tour &out, const Point *start_hint)
{
    out.clear();
    if (params.spacing <= 0)
        return Result::Empty;

    std::vector<Pass> passes;
    build_passes(island, params, passes);
    if (passes.empty())
        return Result::Empty;

    std::vector<Link> links;
    collect_links(passes, params, links);

    // Minimum spanning tree over the passes. A crossover that would leave the island is rejected as
    // it comes up, so Kruskal simply falls through to the next cheapest candidate.
    DisjointSet                    forest(passes.size());
    std::vector<std::vector<Link>> adjacency(passes.size());
    size_t                         accepted = 0;
    for (const Link &link : links) {
        if (accepted + 1 == passes.size())
            break;
        if (forest.find(link.a) == forest.find(link.b))
            continue;
        if (!crossover_inside(passes[link.a].points[link.a_idx], passes[link.b].points[link.b_idx], island, params.spacing / 20))
            continue;
        forest.merge(link.a, link.b);
        adjacency[link.a].push_back(link);
        adjacency[link.b].push_back(Link{ link.b, link.a, link.b_idx, link.a_idx, link.dist2 });
        ++accepted;
    }
    if (accepted + 1 != passes.size())
        return Result::Disconnected;

    const uint32_t root = pick_root(passes);

    // Root the tree and record, for every pass, where it attaches to its parent and where its parent
    // dives into it. Breadth first, so parents always precede their children.
    struct NodeInfo
    {
        uint32_t              entry_idx = 0; // vertex of this pass the parent jumps to
        std::vector<uint32_t> children;
        std::vector<uint32_t> child_attach; // vertex of this pass each child hangs off, same order
    };
    std::vector<NodeInfo> nodes(passes.size());
    std::vector<uint32_t> order;
    std::vector<char>     visited(passes.size(), 0);
    order.reserve(passes.size());
    order.push_back(root);
    visited[root] = 1;
    for (size_t head = 0; head < order.size(); ++head) {
        const uint32_t v = order[head];
        for (const Link &link : adjacency[v]) {
            if (visited[link.b])
                continue;
            visited[link.b]         = 1;
            nodes[link.b].entry_idx = link.b_idx;
            nodes[v].children.push_back(link.b);
            nodes[v].child_attach.push_back(link.a_idx);
            order.push_back(link.b);
        }
    }

    // Splice bottom up. Each pass is walked once from its entry vertex all the way round; wherever a
    // child hangs off it, the walk dives into that child's finished tour and comes straight back. The
    // two connector segments meet at the child's entry vertex, so they form a narrow V rather than
    // doubling back over each other, and no part of either pass is left uncovered.
    const uint32_t    root_entry = (start_hint != nullptr) ? uint32_t(start_hint->nearest_point_index(passes[root].points)) : 0u;
    std::vector<Tour> built(passes.size());
    for (size_t i = order.size(); i-- > 0;) {
        const uint32_t v     = order[i];
        const Pass    &pass  = passes[v];
        const size_t   n     = pass.points.size();
        const uint32_t entry = (v == root) ? root_entry : nodes[v].entry_idx;
        const char     ext   = pass.level == 0 ? 1 : 0;

        // Children keyed by the vertex they hang off, so one walk covers them all.
        std::vector<std::vector<uint32_t>> at_vertex(n);
        for (size_t c = 0; c < nodes[v].children.size(); ++c)
            at_vertex[nodes[v].child_attach[c] % n].push_back(nodes[v].children[c]);

        Tour tour;
        tour.path.points.reserve(n + 1);
        tour.widths.reserve(n + 1);
        tour.external.reserve(n + 1);
        for (size_t t = 0; t <= n; ++t) {
            const size_t k = (entry + t) % n;
            tour.path.points.emplace_back(pass.points[k]);
            tour.widths.push_back(pass.widths[k]);
            tour.external.push_back(ext);
            if (t == n)
                break; // the closing point repeats the entry vertex; its children were spliced already
            for (const uint32_t child : at_vertex[k]) {
                Tour &sub = built[child];
                append(tour.path.points, std::move(sub.path.points));
                tour.widths.insert(tour.widths.end(), sub.widths.begin(), sub.widths.end());
                tour.external.insert(tour.external.end(), sub.external.begin(), sub.external.end());
                sub.clear();
            }
        }
        built[v] = std::move(tour);
    }

    out = std::move(built[root]);

    // Drop duplicate consecutive points introduced by the crossovers. Douglas-Peucker runs later in
    // PrintObject::simplify_extrusion_path, so nothing more is needed here.
    size_t w = 1;
    for (size_t r = 1; r < out.path.points.size(); ++r)
        if (out.path.points[r] != out.path.points[w - 1]) {
            out.path.points[w] = out.path.points[r];
            out.widths[w]      = out.widths[r];
            out.external[w]    = out.external[r];
            ++w;
        }
    out.path.points.resize(w);
    out.widths.resize(w);
    out.external.resize(w);

    if (out.path.points.size() < 3)
        return Result::Empty;
    // Keep the tour explicitly closed for the caller.
    if (out.path.points.front() != out.path.points.back()) {
        out.path.points.emplace_back(out.path.points.front());
        out.widths.push_back(out.widths.front());
        out.external.push_back(out.external.front());
    }
    return Result::Ok;
}

} // namespace ContinuousTour
} // namespace Slic3r
