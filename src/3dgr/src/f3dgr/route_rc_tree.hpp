#pragma once

// Whole-net RC tree over a canonical global route, its Elmore delays, and the
// gradient of the net's timing loss with respect to every segment's R and C
// (timing TODO T1.2 and T2.3).  Plain data in and out: no ODB and no STA.
//
// Units: length um, resistance ohm, capacitance fF, delay ps.
// 1 ohm * 1 fF = 1e-15 s = 1e-3 ps (kPsPerOhmFf).  A driver resistance given
// in ps/fF is a kilo-ohm value and is used without conversion.
//
// Electrical model
//   Wire, planar PinStub: R = r * length, C = c * length, pi model (C/2 at
//     each end).  Length is the distance between GCell centres.
//   Via, vertical PinStub: one hop per adjacent layer pair, R = via_r_ohm[l],
//     C = via_c_ff[l] when supplied (effective metal landing capacitance).
//   HBT: R = hbt_r_ohm, C = hbt_c_ff, pi model.  A lateral offset between its
//     lower and upper GCell adds no wire: each die snaps the same physical
//     bonding site to its own nearest GCell (database.hpp), so the offset is
//     grid quantisation, not metal.
//   Pin: cap_ff lumped at the pin's node.
//
// Normalisation
//   * Inputs at the same (layer, x, y) are connected.
//   * Planar inputs collapse to the union of their line (layer, axis, fixed
//     coordinate): duplicates and overlaps count once.  The union is cut
//     wherever something else attaches: via and HBT landings, pins, endpoints
//     of wires on other lines and same-layer crossings.  It is not cut where
//     only collinear inputs meet; a uniform pi chain has the Elmore delay of
//     one pi section, so no delay depends on that choice.
//   * A vertical stack becomes one hop per layer pair.  The hop across a die
//     boundary is the HBT; every GCell the stack passes is a node.
//
// Gradient.  For sink weights w_p and driver resistance R_eff (ps/fF),
//   L = sum_p w_p * Elmore_p + R_eff * W_tot * C_total,  W_tot = sum_p w_p.
// An edge s is indexed by the node below it.  W(s) sums w_p below s,
// C_down(s) is all capacitance below s's lower node excluding C(s), and
// Q(s) = sum R(u) * W(u) over the edges u strictly above s.  With k =
// kPsPerOhmFf:
//   g_R(s) = dL/dR(s) = k * W(s) * (C(s)/2 + C_down(s))
//   g_C(s) = dL/dC(s) = k * (W(s) * R(s)/2 + Q(s)) + R_eff * W_tot
// Derivation: Elmore_p = k * sum_{e on path p} R(e) * (C(e)/2 + C_down(e)).
// R(s) enters every sink below s with the factor C(s)/2 + C_down(s).  A unit
// capacitance at node v costs k * sum_{e above v} R(e) * W(e); C(s) puts half
// on its upper node (k * Q(s)) and half on its lower node (k * (Q(s) +
// R(s) * W(s))).  Their sum is g_C without the driver term, which follows
// from C_total.  Q(s) must exclude s, or R(s) * W(s) would count 1.5 times.
// Both passes are O(nodes).

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <numeric>
#include <limits>
#include <map>
#include <functional>
#include <queue>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include "elmore_loop_break.hpp"
#include "elmore_loop_memo.hpp"

namespace f3dgr::timing {

constexpr double kPsPerOhmFf = 1.0e-3;

struct LayerRc {
    double r_ohm_per_um = 0.0;
    double c_ff_per_um = 0.0;
    int die = 0;
};

struct RcTechnology {
    std::vector<LayerRc> layers;  // Unified 3D stack, bottom to top.
    // via_r_ohm[l] joins layers l and l + 1 of one die.  An entry at a die
    // boundary is unused: the HBT values apply there.
    std::vector<double> via_r_ohm;
    double hbt_r_ohm = 3.0;
    double hbt_c_ff = 0.6;            // Total; half at each landing.
    std::vector<double> x_center_um;  // GCell column centres.
    std::vector<double> y_center_um;  // GCell row centres.
    std::vector<double> via_c_ff;     // Optional effective landing C per hop.
};

// GCell centres in um from DBU centres (db::x_grid_center, db::def_unit).
inline std::vector<double> centersUm(const std::vector<int>& center_dbu,
                                     double dbu_per_um) {
    if (!(dbu_per_um > 0.0))
        throw std::invalid_argument("DBU per micron must be positive");
    std::vector<double> result(center_dbu.size());
    for (std::size_t i = 0; i < center_dbu.size(); ++i)
        result[i] = double(center_dbu[i]) / dbu_per_um;
    return result;
}

struct GridNode {
    int layer = 0, x = 0, y = 0;
};

inline bool operator==(const GridNode& a, const GridNode& b) noexcept {
    return a.layer == b.layer && a.x == b.x && a.y == b.y;
}

enum class SegmentKind : unsigned char { Wire, Via, Hbt, PinStub };

// Wire: one layer, one axis, any number of GCells.  Via: one die, same
// (x, y), any number of layers.  Hbt: across one die boundary, either a
// vertical stack or one layer pair with a lateral offset.  PinStub: pin
// access, either shape of Wire or Via.  A zero-length segment is ignored.
struct RouteSegment {
    GridNode a, b;
    SegmentKind kind = SegmentKind::Wire;
};

struct RcPin {
    GridNode node;
    double cap_ff = 0.0;
    bool driver = false;  // Exactly one; it is the root.
};

enum class RcTreeStatus : unsigned char {
    Ok,
    InvalidInput,  // Bad shape, kind, coordinate or technology entry.
    BadDriver,     // Zero or several drivers.
    Cycle,
    Disconnected,  // A pin or a segment does not reach the driver.
};

// nodes[0] is the driver.  Every other node owns the edge from its parent,
// so "segment s" and "the node below s" share one index.  Parents precede
// children.
struct RcNode {
    GridNode at;
    int parent = -1;
    SegmentKind kind = SegmentKind::Wire;  // Edge from the parent.
    double r_ohm = 0.0;
    double c_ff = 0.0;       // Pi model: half at each end.
    double pin_c_ff = 0.0;   // Pins lumped here.
    double c_down_ff = 0.0;  // Below this node, excluding c_ff above it.
    double elmore_ps = 0.0;  // From the driver node.
};

struct RouteRcTree {
    std::vector<RcNode> nodes;
    std::vector<int> pin_node;  // Input pin -> node.
    int driver_pin = -1;
    int loops_broken = 0;  // Cycle rank removed by loop breaking.
};

inline void clearRouteRcTree(RouteRcTree& tree) {
    tree.nodes.clear();
    tree.pin_node.clear();
    tree.driver_pin = -1;
    tree.loops_broken = 0;
}

inline double totalCapFf(const RouteRcTree& tree) noexcept {
    return tree.nodes.empty() ? 0.0 : tree.nodes.front().c_down_ff;
}

inline double pinElmorePs(const RouteRcTree& tree, int pin) {
    return tree.nodes.at(tree.pin_node.at(pin)).elmore_ps;
}

// Recomputes c_down_ff and elmore_ps from r_ohm, c_ff and pin_c_ff.
inline void updateRcTiming(RouteRcTree& tree) {
    std::vector<RcNode>& nodes = tree.nodes;
    for (RcNode& node : nodes) node.c_down_ff = node.pin_c_ff;
    for (std::size_t v = nodes.size(); v-- > 1;)
        nodes[nodes[v].parent].c_down_ff += nodes[v].c_down_ff + nodes[v].c_ff;
    if (!nodes.empty()) nodes[0].elmore_ps = 0.0;
    for (std::size_t v = 1; v < nodes.size(); ++v) {
        RcNode& node = nodes[v];
        node.elmore_ps = nodes[node.parent].elmore_ps +
                         kPsPerOhmFf * node.r_ohm *
                             (0.5 * node.c_ff + node.c_down_ff);
    }
}

namespace detail {

using LineKey = std::array<int, 3>;  // Layer, axis (0 runs along x), fixed.

struct Span {
    int lo = 0, hi = 0;
    bool stub = false;
};

struct Line {
    std::vector<Span> spans;
    std::vector<std::pair<int, int>> parts;  // Union; touching spans join.
    std::vector<int> cuts;
};

struct Edge {
    int a = -1, b = -1;
    SegmentKind kind = SegmentKind::Wire;
    double r_ohm = 0.0, c_ff = 0.0;
};

inline std::uint64_t nodeKey(const GridNode& node) noexcept {
    return (std::uint64_t(node.layer) << 48) |
           (std::uint64_t(node.x) << 24) | std::uint64_t(node.y);
}

inline std::vector<std::pair<int, int>> unite(const std::vector<Span>& spans,
                                              bool with_stubs) {
    std::vector<std::pair<int, int>> sorted, parts;
    for (const Span& span : spans)
        if (with_stubs || !span.stub) sorted.emplace_back(span.lo, span.hi);
    std::sort(sorted.begin(), sorted.end());
    for (const auto& span : sorted) {
        if (!parts.empty() && span.first <= parts.back().second)
            parts.back().second = std::max(parts.back().second, span.second);
        else
            parts.push_back(span);
    }
    return parts;
}

inline bool covers(const std::vector<std::pair<int, int>>& parts, int at) {
    auto next = std::upper_bound(
        parts.begin(), parts.end(),
        std::make_pair(at, std::numeric_limits<int>::max()));
    return next != parts.begin() && std::prev(next)->second >= at;
}

}  // namespace detail

// MYGR_RC_LOOP_BREAK=0 keeps the old behaviour: a route union with a loop
// has no RC tree (status Cycle).
inline bool rcLoopBreakEnabled() {
    static const bool enabled = [] {
        const char* env = std::getenv("MYGR_RC_LOOP_BREAK");
        return env == nullptr || std::atoi(env) != 0;
    }();
    return enabled;
}

// On any status other than Ok the tree is left empty.  break_loops and
// driver_r_ohm: see the loop-breaking step below.
inline RcTreeStatus buildRouteRcTree(const RcTechnology& tech,
                                     const std::vector<RouteSegment>& segments,
                                     const std::vector<RcPin>& pins,
                                     RouteRcTree& tree,
                                     bool break_loops = rcLoopBreakEnabled(),
                                     double driver_r_ohm = 0.0) {
    using detail::LineKey;
    // Retain capacity across repeated builds; clear still constructs fresh
    // zero-initialized RcNodes when resize() publishes the next tree.
    clearRouteRcTree(tree);
    int driver = -1;
    for (int p = 0; p < int(pins.size()); ++p) {
        if (!pins[p].driver) continue;
        if (driver >= 0) return RcTreeStatus::BadDriver;
        driver = p;
    }
    if (driver < 0) return RcTreeStatus::BadDriver;

    const int layer_count = int(tech.layers.size());
    const int x_count = int(tech.x_center_um.size());
    const int y_count = int(tech.y_center_um.size());
    constexpr int coordinate_limit = 1 << 24;  // Fits nodeKey.
    auto inside = [&](const GridNode& node) {
        return node.layer >= 0 && node.layer < layer_count &&
               node.layer < (1 << 15) && node.x >= 0 && node.x < x_count &&
               node.x < coordinate_limit && node.y >= 0 && node.y < y_count &&
               node.y < coordinate_limit;
    };
    auto crosses_die = [&](int lower) {
        return tech.layers[lower].die != tech.layers[lower + 1].die;
    };
    for (const RcPin& pin : pins)
        if (!inside(pin.node) || !std::isfinite(pin.cap_ff))
            return RcTreeStatus::InvalidInput;

    std::map<LineKey, detail::Line> lines;
    std::map<std::array<int, 3>, bool> hops;  // (layer, x, y) -> stub only.
    std::set<std::array<int, 5>> offset_hbts;  // Lower (l, x, y), upper x, y.
    std::vector<std::pair<GridNode, LineKey>> anchors;
    const LineKey no_line{-1, -1, -1};
    for (const RouteSegment& segment : segments) {
        const GridNode& a = segment.a;
        const GridNode& b = segment.b;
        if (!inside(a) || !inside(b)) return RcTreeStatus::InvalidInput;
        if (a == b) continue;
        const bool stub = segment.kind == SegmentKind::PinStub;
        if (a.layer == b.layer) {
            if ((segment.kind != SegmentKind::Wire && !stub) ||
                (a.x != b.x && a.y != b.y))
                return RcTreeStatus::InvalidInput;
            const int axis = a.y == b.y ? 0 : 1;
            const LineKey key{a.layer, axis, axis == 0 ? a.y : a.x};
            const int u = axis == 0 ? a.x : a.y, v = axis == 0 ? b.x : b.y;
            lines[key].spans.push_back({std::min(u, v), std::max(u, v), stub});
            anchors.emplace_back(a, key);
            anchors.emplace_back(b, key);
            continue;
        }
        const GridNode& lower = a.layer < b.layer ? a : b;
        const GridNode& upper = a.layer < b.layer ? b : a;
        if (lower.x != upper.x || lower.y != upper.y) {
            if (segment.kind != SegmentKind::Hbt ||
                upper.layer != lower.layer + 1 || !crosses_die(lower.layer))
                return RcTreeStatus::InvalidInput;
            offset_hbts.insert(
                {lower.layer, lower.x, lower.y, upper.x, upper.y});
            anchors.emplace_back(lower, no_line);
            anchors.emplace_back(upper, no_line);
            continue;
        }
        if (segment.kind == SegmentKind::Wire) return RcTreeStatus::InvalidInput;
        bool crossed = false;
        for (int l = lower.layer; l < upper.layer; ++l) {
            const bool crossing = crosses_die(l);
            if (crossing ? segment.kind != SegmentKind::Hbt
                         : std::size_t(l) >= tech.via_r_ohm.size())
                return RcTreeStatus::InvalidInput;
            crossed = crossed || crossing;
            const auto entry =
                hops.emplace(std::array<int, 3>{l, lower.x, lower.y}, stub);
            entry.first->second = entry.first->second && stub;
        }
        if (segment.kind == SegmentKind::Hbt && !crossed)
            return RcTreeStatus::InvalidInput;
    }
    for (const auto& hop : hops) {
        anchors.emplace_back(GridNode{hop.first[0], hop.first[1], hop.first[2]},
                             no_line);
        anchors.emplace_back(
            GridNode{hop.first[0] + 1, hop.first[1], hop.first[2]}, no_line);
    }
    for (const RcPin& pin : pins) anchors.emplace_back(pin.node, no_line);

    // Cut every line where something else attaches.
    for (auto& line : lines) line.second.parts = detail::unite(line.second.spans, true);
    for (auto row = lines.begin(); row != lines.end(); ++row) {
        if (row->first[1] != 0) continue;
        const int layer = row->first[0], y = row->first[2];
        for (auto column = lines.lower_bound(
                 {layer, 1, std::numeric_limits<int>::min()});
             column != lines.end() && column->first[0] == layer; ++column) {
            const int x = column->first[2];
            if (detail::covers(row->second.parts, x) &&
                detail::covers(column->second.parts, y)) {
                row->second.cuts.push_back(x);
                column->second.cuts.push_back(y);
            }
        }
    }
    for (const auto& anchor : anchors) {
        const GridNode& node = anchor.first;
        for (int axis = 0; axis < 2; ++axis) {
            const LineKey key{node.layer, axis, axis == 0 ? node.y : node.x};
            if (key == anchor.second) continue;
            const auto line = lines.find(key);
            if (line != lines.end())
                line->second.cuts.push_back(axis == 0 ? node.x : node.y);
        }
    }

    std::unordered_map<std::uint64_t, int> node_id;
    std::vector<GridNode> node_at;
    auto id_of = [&](const GridNode& node) {
        const auto entry =
            node_id.emplace(detail::nodeKey(node), int(node_at.size()));
        if (entry.second) node_at.push_back(node);
        return entry.first->second;
    };
    for (const RcPin& pin : pins) id_of(pin.node);
    std::vector<detail::Edge> edges;
    for (auto& entry : lines) {
        const LineKey& key = entry.first;
        detail::Line& line = entry.second;
        const LayerRc& rc = tech.layers[key[0]];
        const std::vector<double>& center =
            key[1] == 0 ? tech.x_center_um : tech.y_center_um;
        auto at = [&](int position) {
            return key[1] == 0 ? GridNode{key[0], position, key[2]}
                               : GridNode{key[0], key[2], position};
        };
        for (const auto& part : line.parts) {
            line.cuts.push_back(part.first);
            line.cuts.push_back(part.second);
        }
        std::sort(line.cuts.begin(), line.cuts.end());
        line.cuts.erase(std::unique(line.cuts.begin(), line.cuts.end()),
                        line.cuts.end());
        const auto wires = detail::unite(line.spans, false);
        std::size_t wire = 0;
        for (const auto& part : line.parts) {
            auto cut = std::lower_bound(line.cuts.begin(), line.cuts.end(),
                                        part.first);
            for (; *cut < part.second; ++cut) {
                const int lo = cut[0], hi = cut[1];
                while (wire < wires.size() && wires[wire].second <= lo) ++wire;
                const bool stub_only =
                    wire == wires.size() || wires[wire].first >= hi;
                const double length = std::abs(center[hi] - center[lo]);
                edges.push_back({id_of(at(lo)), id_of(at(hi)),
                                 stub_only ? SegmentKind::PinStub
                                           : SegmentKind::Wire,
                                 rc.r_ohm_per_um * length,
                                 rc.c_ff_per_um * length});
            }
        }
    }
    for (const auto& hop : hops) {
        const int l = hop.first[0];
        const int lower = id_of({l, hop.first[1], hop.first[2]});
        const int upper = id_of({l + 1, hop.first[1], hop.first[2]});
        if (crosses_die(l))
            edges.push_back({lower, upper, SegmentKind::Hbt, tech.hbt_r_ohm,
                             tech.hbt_c_ff});
        else
            edges.push_back({lower, upper,
                             hop.second ? SegmentKind::PinStub
                                        : SegmentKind::Via,
                             tech.via_r_ohm[l],
                             l < int(tech.via_c_ff.size()) ? tech.via_c_ff[l]
                                                          : 0.0});
    }
    for (const auto& hbt : offset_hbts)
        edges.push_back({id_of({hbt[0], hbt[1], hbt[2]}),
                         id_of({hbt[0] + 1, hbt[3], hbt[4]}), SegmentKind::Hbt,
                         tech.hbt_r_ohm, tech.hbt_c_ff});

    // A route union with loops has no unique RC tree.  Failing left such
    // nets (bp_fe with SLT: 65, among them the 703-sink reset net) on the
    // placement-estimate parasitics in the reference STA and outside the fast
    // timer.  Instead take the spanning tree that minimises the sum of the
    // sinks' delays R_d * C_total + Elmore_k (driver_r_ohm = R_d; with 0 the
    // optimum can keep extra wire to split branches at the driver) and prune
    // pin-less dangling wire (model B, elmore_loop_break.hpp; exact for one
    // loop, 1-exchange local optimum otherwise).  Only deletions, so wire R
    // and C can only fall.
    int loops_broken = 0;
    if (break_loops && edges.size() >= node_at.size()) {
        namespace lb = ::f3dgr::elmore_loop_break;
        lb::Problem problem;
        problem.nodes.resize(node_at.size());
        std::vector<int> pin_id(pins.size());
        for (std::size_t p = 0; p < pins.size(); ++p) {
            pin_id[p] = node_id.at(detail::nodeKey(pins[p].node));
            lb::Node& node = problem.nodes[pin_id[p]];
            node.terminal = true;
            if (!pins[p].driver) {
                node.cap += pins[p].cap_ff;
                node.weight += 1.0;
            }
        }
        problem.root = pin_id[driver];
        problem.driver_r = std::max(0.0, driver_r_ohm);
        problem.edges.reserve(edges.size());
        for (const detail::Edge& edge : edges)
            problem.edges.push_back({edge.a, edge.b, edge.r_ohm, edge.c_ff,
                                     edge.kind == SegmentKind::Hbt});
        lb::Execution execution;
        const char* summary = std::getenv("MYGR_RC_CYCLE_SUMMARY");
        const char* check_summary = std::getenv("MYGR_RC_CYCLE_SUMMARY_CHECK");
        execution.cycle_summary = summary && std::atoi(summary) != 0;
        execution.check_cycle_summary = check_summary && std::atoi(check_summary) != 0;
        const char* memo_setting = std::getenv("MYGR_RC_CANONICAL_LOOP_MEMO");
        const char* memo_check = std::getenv("MYGR_RC_CANONICAL_LOOP_MEMO_CHECK");
        // Restrict retention to large graphs; small problems still take the
        // ordinary solver path. This threshold changes reuse only, never the
        // solver domain or its termination condition.
        const bool use_memo = memo_setting && std::atoi(memo_setting) != 0 &&
                              problem.nodes.size() >= 10000;
        bool memo_reused = false;
        static lb::LoopBreakMemo loop_memo;
        const auto solve = [&] { return lb::breakLoops(problem, execution); };
        const lb::Result result = use_memo
            ? loop_memo.get(problem, execution, memo_reused, solve) : solve();
        if (memo_reused && memo_check && std::atoi(memo_check) != 0) {
            const lb::Result expected = solve();
            if (result.status != expected.status || result.keep != expected.keep ||
                result.cycle_rank != expected.cycle_rank || result.exchanges != expected.exchanges ||
                result.pruned_edges != expected.pruned_edges ||
                std::memcmp(&result.initial_objective, &expected.initial_objective, sizeof(double)) != 0 ||
                std::memcmp(&result.objective, &expected.objective, sizeof(double)) != 0)
                throw std::runtime_error("canonical loop memo differs from fresh solve");
        }
        if (use_memo)
            std::printf("    [rc-exchange-memo] nodes=%zu edges=%zu reused=%d checked=%d key=ordered_complete_problem capacity=one_graph\n",
                        problem.nodes.size(), problem.edges.size(), memo_reused,
                        memo_reused && memo_check && std::atoi(memo_check) != 0);
        if (problem.nodes.size() >= 10000) {
            const char* profile = std::getenv("MYGR_V2_PROFILE");
            if (profile && std::atoi(profile) != 0)
                std::printf("    [rc-exchange-work] nodes=%zu edges=%zu candidates=%zu parallel_batches=%zu exchanges=%zu certified=%zu\n",
                            problem.nodes.size(), problem.edges.size(), memo_reused ? 0 : result.candidate_evaluations,
                            memo_reused ? 0 : result.parallel_batches, memo_reused ? 0 : result.exchanges,
                            memo_reused ? 0 : result.certified_candidates);
        }
        if (result.status != lb::Status::Ok) return RcTreeStatus::Cycle;
        std::vector<int> remap(node_at.size(), -1);
        std::vector<GridNode> kept_at;
        node_id.clear();
        auto keep = [&](int v) {
            if (remap[v] < 0) {
                remap[v] = int(kept_at.size());
                kept_at.push_back(node_at[v]);
                node_id.emplace(detail::nodeKey(node_at[v]), remap[v]);
            }
            return remap[v];
        };
        for (const int v : pin_id) keep(v);
        std::vector<detail::Edge> kept_edges;
        for (std::size_t e = 0; e < edges.size(); ++e) {
            if (!result.keep[e]) continue;
            detail::Edge edge = edges[e];
            edge.a = keep(edge.a);
            edge.b = keep(edge.b);
            kept_edges.push_back(edge);
        }
        node_at.swap(kept_at);
        edges.swap(kept_edges);
        loops_broken = int(result.cycle_rank);
    }

    // Breadth-first from the driver; a second way into a node is a cycle.
    const int count = int(node_at.size());
    std::vector<int> first(count + 1, 0), incident(2 * edges.size());
    for (const detail::Edge& edge : edges) {
        ++first[edge.a + 1];
        ++first[edge.b + 1];
    }
    for (int v = 0; v < count; ++v) first[v + 1] += first[v];
    std::vector<int> fill(first.begin(), first.end() - 1);
    for (int e = 0; e < int(edges.size()); ++e) {
        incident[fill[edges[e].a]++] = e;
        incident[fill[edges[e].b]++] = e;
    }
    const int root = node_id.at(detail::nodeKey(pins[driver].node));
    std::vector<int> order{root}, parent_edge(count, -1), index(count, -1);
    order.reserve(count);
    index[root] = 0;
    for (std::size_t head = 0; head < order.size(); ++head) {
        const int u = order[head];
        for (int k = first[u]; k < first[u + 1]; ++k) {
            const int e = incident[k];
            if (e == parent_edge[u]) continue;
            const int v = edges[e].a == u ? edges[e].b : edges[e].a;
            if (index[v] >= 0) return RcTreeStatus::Cycle;
            index[v] = int(order.size());
            parent_edge[v] = e;
            order.push_back(v);
        }
    }
    if (int(order.size()) != count) return RcTreeStatus::Disconnected;

    tree.nodes.resize(count);
    for (int i = 0; i < count; ++i) {
        const int u = order[i];
        RcNode& node = tree.nodes[i];
        node.at = node_at[u];
        if (i == 0) continue;
        const detail::Edge& edge = edges[parent_edge[u]];
        node.parent = index[edge.a == u ? edge.b : edge.a];
        node.kind = edge.kind;
        node.r_ohm = edge.r_ohm;
        node.c_ff = edge.c_ff;
    }
    tree.pin_node.resize(pins.size());
    for (std::size_t p = 0; p < pins.size(); ++p) {
        const int node = index[node_id.at(detail::nodeKey(pins[p].node))];
        tree.pin_node[p] = node;
        tree.nodes[node].pin_c_ff += pins[p].cap_ff;
    }
    tree.driver_pin = driver;
    tree.loops_broken = loops_broken;
    updateRcTiming(tree);
    return RcTreeStatus::Ok;
}

// Linear price of resistance and capacitance at a frozen tree position.
struct RcPrice {
    double ps_per_ohm = 0.0;
    double ps_per_ff = 0.0;

    double cost(double r_ohm, double c_ff) const noexcept {
        return ps_per_ohm * r_ohm + ps_per_ff * c_ff;
    }
};

// Price of R and C added along a frozen edge with weight w, upstream price
// q_ps_per_ff = k * Q, lower capacitance c_down_ff, own R and C (self_*), and
// driver_ps_per_ff = R_eff * W_tot.  With the edge's own self terms this is
// (g_R, g_C); with zero self terms it prices a lumped piece inserted at a
// point whose upstream price is q and whose downstream capacitance is c_down.
// The first-order error of a change (dR, dC) on one edge is k * w * dR * dC / 2.
inline RcPrice frozenRcPrice(double w, double q_ps_per_ff, double c_down_ff,
                             double driver_ps_per_ff, double self_r_ohm = 0.0,
                             double self_c_ff = 0.0) noexcept {
    return {kPsPerOhmFf * w * (0.5 * self_c_ff + c_down_ff),
            kPsPerOhmFf * w * 0.5 * self_r_ohm + q_ps_per_ff +
                driver_ps_per_ff};
}

struct RcGradient {
    double w_tot = 0.0;
    double driver_ps_per_ff = 0.0;       // R_eff * W_tot.
    std::vector<double> w;               // W(s); w[0] = W_tot.
    std::vector<double> q_ps_per_ff;     // k * Q(s); 0 at the root.
    std::vector<double> g_r_ps_per_ohm;  // dL/dR(s); 0 at the root.
    std::vector<double> g_c_ps_per_ff;   // dL/dC(s); 0 at the root.
};

inline void checkPinWeights(const RouteRcTree& tree,
                            const std::vector<double>& pin_weight) {
    if (pin_weight.size() != tree.pin_node.size())
        throw std::invalid_argument("one timing weight per pin is required");
}

// The driver's own weight is ignored.
inline double timingLossPs(const RouteRcTree& tree,
                           const std::vector<double>& pin_weight,
                           double r_eff_ps_per_ff) {
    checkPinWeights(tree, pin_weight);
    double loss = 0.0, w_tot = 0.0;
    for (std::size_t p = 0; p < pin_weight.size(); ++p) {
        if (int(p) == tree.driver_pin) continue;
        loss += pin_weight[p] * tree.nodes[tree.pin_node[p]].elmore_ps;
        w_tot += pin_weight[p];
    }
    return loss + r_eff_ps_per_ff * w_tot * totalCapFf(tree);
}

// Uses the tree's current c_down_ff; call updateRcTiming after editing R/C.
inline RcGradient rcGradient(const RouteRcTree& tree,
                             const std::vector<double>& pin_weight,
                             double r_eff_ps_per_ff) {
    checkPinWeights(tree, pin_weight);
    const std::vector<RcNode>& nodes = tree.nodes;
    const std::size_t count = nodes.size();
    RcGradient gradient;
    gradient.w.assign(count, 0.0);
    gradient.q_ps_per_ff.assign(count, 0.0);
    gradient.g_r_ps_per_ohm.assign(count, 0.0);
    gradient.g_c_ps_per_ff.assign(count, 0.0);
    std::vector<double>& w = gradient.w;
    for (std::size_t p = 0; p < pin_weight.size(); ++p)
        if (int(p) != tree.driver_pin) w[tree.pin_node[p]] += pin_weight[p];
    for (std::size_t v = count; v-- > 1;) w[nodes[v].parent] += w[v];
    gradient.w_tot = count == 0 ? 0.0 : w[0];
    gradient.driver_ps_per_ff = r_eff_ps_per_ff * gradient.w_tot;
    for (std::size_t v = 1; v < count; ++v) {
        const RcNode& node = nodes[v];
        const int parent = node.parent;  // The root's r_ohm is zero.
        gradient.q_ps_per_ff[v] =
            gradient.q_ps_per_ff[parent] +
            kPsPerOhmFf * nodes[parent].r_ohm * w[parent];
        const RcPrice price = frozenRcPrice(
            w[v], gradient.q_ps_per_ff[v], node.c_down_ff,
            gradient.driver_ps_per_ff, node.r_ohm, node.c_ff);
        gradient.g_r_ps_per_ohm[v] = price.ps_per_ohm;
        gradient.g_c_ps_per_ff[v] = price.ps_per_ff;
    }
    return gradient;
}

inline RcPrice edgeRcPrice(const RcGradient& gradient, int node) {
    return {gradient.g_r_ps_per_ohm.at(node), gradient.g_c_ps_per_ff.at(node)};
}

// Linearised cost of a wire of length_um on one layer: g_R * R_k + g_C * C_k.
inline double wireCostPs(const RcPrice& price, const RcTechnology& tech,
                         int layer, double length_um) {
    const LayerRc& rc = tech.layers.at(layer);
    return price.cost(rc.r_ohm_per_um * length_um, rc.c_ff_per_um * length_um);
}

// Linearised cost of the hop from lower_layer to lower_layer + 1: an
// ordinary via inside a die, the HBT across a die boundary.
inline double hopCostPs(const RcPrice& price, const RcTechnology& tech,
                        int lower_layer) {
    if (tech.layers.at(lower_layer).die != tech.layers.at(lower_layer + 1).die)
        return price.cost(tech.hbt_r_ohm, tech.hbt_c_ff);
    return price.cost(tech.via_r_ohm.at(lower_layer),
                      lower_layer < int(tech.via_c_ff.size())
                          ? tech.via_c_ff[lower_layer] : 0.0);
}

// A bridge reconnect is priced by the two retained RC components, rather
// than by the old edge's geometric bounding box.  Ports may lie inside a
// compressed wire; split at the requested ports before computing moments.
struct RcReconnectPort {
    double internal_ps = 0.0;       // B rerooted at this port.
    double constant_ps = 0.0;       // W_B * Elmore_A(port).
    double cap_ps_per_ff = 0.0;     // Driver + weighted upstream R.
};

struct RcReconnectModel {
    bool valid = false;
    bool first_is_upstream = true;
    double downstream_cap_ff = 0.0;
    double downstream_weight = 0.0;
    double reference_cap_ff = 0.0;
    double r_price_ps_per_ohm = 0.0, c_price_ps_per_ff = 0.0;
    std::vector<RcReconnectPort> first, second;
};

struct RcReconnectStep {
    int next = -1;
    double physical_cost = 0.0, r_ohm = 0.0, c_ff = 0.0;
    double self_ps = 0.0; // Ordered chain's own Elmore, without sink weight.
};

struct RcReconnectSearchResult {
    bool found = false, interrupted = false;
    std::vector<int> path;
    double cost = std::numeric_limits<double>::infinity();
    std::size_t expanded = 0, pushed = 0, pruned = 0;
};

// Frozen-gradient mode keeps one cheapest label per state for production.
// Nonlinear mode is a local reference: a prepended wire sees accumulated
// downstream C and uses C/G dominance. Both include retained-tree port fees;
// production whole-net J evaluates the full candidate before publication.
template<class Neighbors,class Heuristic,class Stop>
inline RcReconnectSearchResult searchRcReconnect(
    const RcReconnectModel& model,const std::vector<int>& first,
    const std::vector<int>& second,double timing_scale,
    Neighbors&& neighbors,Heuristic&& heuristic,Stop&& stop,
    const std::vector<std::vector<int>>& incumbents = {},
    bool frozen_gradient = false) {
    RcReconnectSearchResult out;
    if (!model.valid || first.size()!=model.first.size() || second.size()!=model.second.size() ||
        !(timing_scale>0.0)) return out;
    const auto& up=model.first_is_upstream?first:second;
    const auto& down=model.first_is_upstream?second:first;
    const auto& up_rc=model.first_is_upstream?model.first:model.second;
    const auto& down_rc=model.first_is_upstream?model.second:model.first;
    std::unordered_map<int,int> up_index,down_index;
    double min_cap_price=std::numeric_limits<double>::infinity();
    double min_constant=std::numeric_limits<double>::infinity();
    double min_internal=std::numeric_limits<double>::infinity();
    for (int i=0;i<int(up.size());++i) {
        up_index[up[i]]=i;
        min_cap_price=std::min(min_cap_price,frozen_gradient?0.0:up_rc[i].cap_ps_per_ff);
        min_constant=std::min(min_constant,up_rc[i].constant_ps+(frozen_gradient?
            up_rc[i].cap_ps_per_ff*(model.downstream_cap_ff+model.reference_cap_ff):0.0));
    }
    for (int i=0;i<int(down.size());++i) {
        down_index[down[i]]=i;min_internal=std::min(min_internal,down_rc[i].internal_ps);
    }
    if (!std::isfinite(min_cap_price) || min_cap_price<0.0 ||
        !std::isfinite(min_constant) || !std::isfinite(min_internal)) return out;
    auto finish_cost=[&](int at,double cap,double cost) {
        const auto& port=up_rc[up_index.at(at)];
        return cost+timing_scale*(port.constant_ps+port.cap_ps_per_ff*(frozen_gradient?
            model.downstream_cap_ff+model.reference_cap_ff:cap));
    };
    auto step_cost=[&](const RcReconnectStep& edge,double cap) {
        return edge.physical_cost+timing_scale*(frozen_gradient?
            model.r_price_ps_per_ohm*edge.r_ohm+model.c_price_ps_per_ff*edge.c_ff:
            model.downstream_weight*(kPsPerOhmFf*edge.r_ohm*cap+edge.self_ps));
    };
    for (auto path:incumbents) {
        if (path.size()<2) continue;
        if (up_index.count(path.front())) std::reverse(path.begin(),path.end());
        if (!down_index.count(path.front()) || !up_index.count(path.back())) continue;
        double cap=model.downstream_cap_ff;
        double cost=timing_scale*(down_rc[down_index.at(path.front())].internal_ps-min_internal);
        bool valid=true;
        for (std::size_t i=1;i<path.size();++i) {
            if (i+1<path.size() && (up_index.count(path[i]) || down_index.count(path[i]))) {
                valid=false;break;
            }
            bool found=false;
            neighbors(path[i-1],[&](const RcReconnectStep& edge) {
                if (edge.next!=path[i] || found) return;
                cost+=step_cost(edge,cap);
                cap+=edge.c_ff;found=true;
            });
            if (!found) { valid=false;break; }
        }
        if (!valid) continue;
        cost=finish_cost(path.back(),cap,cost);
        if (cost<out.cost) { out.cost=cost;out.path=std::move(path);out.found=true; }
    }
    struct Label { int state,parent;double cap,cost;bool active=true; };
    struct Item {
        double bound;int id;
        bool operator>(const Item& other) const {
            return bound!=other.bound ? bound>other.bound : id>other.id;
        }
    };
    std::vector<Label> labels;
    std::unordered_map<int,std::vector<int>> frontier;
    std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
    auto insert=[&](int state,double cap,double cost,int parent) {
        const double bound=cost+timing_scale*(min_constant+min_cap_price*cap)+heuristic(state);
        if (bound>=out.cost) { ++out.pruned;return; }
        auto& at=frontier[state];
        for (int id:at) if (labels[id].active && (frozen_gradient || labels[id].cap<=cap) && labels[id].cost<=cost) {
            ++out.pruned;return;
        }
        for (int id:at) if (labels[id].active && (frozen_gradient || cap<=labels[id].cap) && cost<=labels[id].cost)
            labels[id].active=false;
        at.erase(std::remove_if(at.begin(),at.end(),[&](int id){return !labels[id].active;}),at.end());
        const int id=int(labels.size());labels.push_back({state,parent,cap,cost,true});
        at.push_back(id);queue.push({bound,id});++out.pushed;
    };
    for (int i=0;i<int(down.size());++i)
        insert(down[i],model.downstream_cap_ff,timing_scale*(down_rc[i].internal_ps-min_internal),-1);
    while (!queue.empty()) {
        const Item item=queue.top();queue.pop();
        if (item.bound>=out.cost) break;
        if (!labels[item.id].active) continue;
        if (stop()) { out.interrupted=true;return out; }
        const Label current=labels[item.id];++out.expanded;
        if (up_index.count(current.state)) {
            const double cost=finish_cost(current.state,current.cap,current.cost);
            if (cost<out.cost) {
                out.cost=cost;out.found=true;out.path.clear();
                for (int id=item.id;id>=0;id=labels[id].parent) out.path.push_back(labels[id].state);
                std::reverse(out.path.begin(),out.path.end());
            }
            continue;
        }
        neighbors(current.state,[&](const RcReconnectStep& edge) {
            if (down_index.count(edge.next)) return;
            const double cost=current.cost+step_cost(edge,current.cap);
            insert(edge.next,current.cap+edge.c_ff,cost,item.id);
        });
    }
    if (out.found) {
        // The solver stores B -> A; the caller's source side need not be A.
        if (model.first_is_upstream) std::reverse(out.path.begin(),out.path.end());
        out.cost+=timing_scale*min_internal;
        if (frozen_gradient) out.cost-=timing_scale*model.c_price_ps_per_ff*model.reference_cap_ff;
    }
    return out;
}

inline RcReconnectModel buildRcReconnectModel(
    const RouteRcTree& tree, const std::vector<double>& pin_weight,
    double driver_ps_per_ff, const RcTechnology& tech,
    const GridNode& cut_first, const GridNode& cut_second,
    const std::vector<GridNode>& first_ports,
    const std::vector<GridNode>& second_ports) {
    RcReconnectModel result;
    if (tree.nodes.empty() || first_ports.empty() || second_ports.empty() ||
        pin_weight.size() != tree.pin_node.size() ||
        !std::isfinite(driver_ps_per_ff) || driver_ps_per_ff < 0.0)
        return result;
    auto line = [](const GridNode& a, const GridNode& b,
                   std::array<int,3>& key, int& axis) {
        if (a.layer == b.layer && a.y == b.y && a.x != b.x) {
            key = {a.layer,0,a.y}; axis = 0; return true;
        }
        if (a.layer == b.layer && a.x == b.x && a.y != b.y) {
            key = {a.layer,1,a.x}; axis = 1; return true;
        }
        if (a.x == b.x && a.y == b.y && a.layer != b.layer) {
            key = {-1,a.x,a.y}; axis = 2; return true;
        }
        return false;
    };
    auto coordinate = [](const GridNode& p, int axis) {
        return axis == 0 ? p.x : axis == 1 ? p.y : p.layer;
    };
    auto physical = [&](const GridNode& p, int axis) {
        return axis == 0 ? tech.x_center_um.at(p.x) :
               axis == 1 ? tech.y_center_um.at(p.y) : double(p.layer);
    };
    std::array<int,3> cut_line{}; int cut_axis = -1;
    if (!line(cut_first,cut_second,cut_line,cut_axis)) return result;
    const int cut_lo = std::min(coordinate(cut_first,cut_axis),coordinate(cut_second,cut_axis));
    const int cut_hi = std::max(coordinate(cut_first,cut_axis),coordinate(cut_second,cut_axis));
    struct Vertex { GridNode at; double cap=0.0, weight=0.0; bool pin=false; };
    struct Edge { int a,b; double r,c; };
    std::vector<Vertex> vertices;
    std::unordered_map<std::uint64_t,int> index;
    auto vertex = [&](const GridNode& p) {
        auto [it,inserted] = index.emplace(detail::nodeKey(p),int(vertices.size()));
        if (inserted) vertices.push_back({p,0.0,0.0,false});
        return it->second;
    };
    std::map<std::array<int,3>,std::vector<GridNode>> ports_on_line;
    auto add_port = [&](const GridNode& p) {
        ports_on_line[{p.layer,0,p.y}].push_back(p);
        ports_on_line[{p.layer,1,p.x}].push_back(p);
        ports_on_line[{-1,p.x,p.y}].push_back(p);
    };
    for (const auto& p:first_ports) add_port(p);
    for (const auto& p:second_ports) add_port(p);
    add_port(cut_first); add_port(cut_second);
    for (auto& [key,ports]:ports_on_line) {
        const int axis = key[0] == -1 ? 2 : key[1];
        std::sort(ports.begin(),ports.end(),[&](const GridNode& a,const GridNode& b) {
            return coordinate(a,axis)<coordinate(b,axis);
        });
        ports.erase(std::unique(ports.begin(),ports.end()),ports.end());
    }
    for (const auto& node:tree.nodes) {
        const int v=vertex(node.at); vertices[v].cap += node.pin_c_ff;
    }
    for (std::size_t p=0;p<tree.pin_node.size();++p) {
        if (!std::isfinite(pin_weight[p]) || pin_weight[p]<0.0) return result;
        const int v=vertex(tree.nodes.at(tree.pin_node[p]).at);
        vertices[v].pin=true;
        if (int(p)!=tree.driver_pin) vertices[v].weight += pin_weight[p];
    }
    std::vector<Edge> edges;
    bool removed=false;double removed_r=0.0,removed_c=0.0;
    for (std::size_t v=1;v<tree.nodes.size();++v) {
        const auto& node=tree.nodes[v]; const auto a=tree.nodes[node.parent].at,b=node.at;
        std::array<int,3> key{}; int axis=-1;
        if (!line(a,b,key,axis) || node.kind==SegmentKind::Hbt) {
            edges.push_back({vertex(a),vertex(b),node.r_ohm,node.c_ff}); continue;
        }
        std::vector<GridNode> points{a,b};
        const int lo=std::min(coordinate(a,axis),coordinate(b,axis));
        const int hi=std::max(coordinate(a,axis),coordinate(b,axis));
        auto found=ports_on_line.find(key);
        if (found!=ports_on_line.end()) {
            const auto& ports=found->second;
            auto it=std::upper_bound(ports.begin(),ports.end(),lo,[&](int x,const GridNode& p) {
                return x<coordinate(p,axis);
            });
            for (;it!=ports.end() && coordinate(*it,axis)<hi;++it) points.push_back(*it);
        }
        std::sort(points.begin(),points.end(),[&](const GridNode& x,const GridNode& y) {
            return coordinate(x,axis)<coordinate(y,axis);
        });
        points.erase(std::unique(points.begin(),points.end()),points.end());
        const double length=std::fabs(physical(b,axis)-physical(a,axis));
        if (!(length>0.0)) return result;
        for (std::size_t j=1;j<points.size();++j) {
            const auto x=points[j-1],y=points[j];
            const int x_id=vertex(x),y_id=vertex(y);
            const double ratio=std::fabs(physical(y,axis)-physical(x,axis))/length;
            if (key==cut_line && coordinate(x,axis)>=cut_lo && coordinate(y,axis)<=cut_hi) {
                removed_r+=node.r_ohm*ratio;removed_c+=node.c_ff*ratio;
                removed=true; continue;
            }
            edges.push_back({x_id,y_id,node.r_ohm*ratio,node.c_ff*ratio});
        }
    }
    if (!removed) return result;
    const int n=int(vertices.size());
    std::vector<std::vector<std::pair<int,int>>> adjacent(n);
    for (int e=0;e<int(edges.size());++e) {
        adjacent[edges[e].a].push_back({edges[e].b,e});
        adjacent[edges[e].b].push_back({edges[e].a,e});
    }
    const int driver=index.at(detail::nodeKey(tree.nodes.front().at));
    std::vector<int> component(n,-1),parent(n,-1),incoming(n,-1),order;
    std::vector<int> component_start;
    for (int pass=0;pass<n;++pass) {
        const int root=pass==0 ? driver : pass<=driver ? pass-1 : pass;
        if (component[root]>=0 || (root!=driver && adjacent[root].empty() && !vertices[root].pin)) continue;
        const int id=int(component_start.size()); component_start.push_back(int(order.size()));
        component[root]=id; const std::size_t begin=order.size(); order.push_back(root);
        for (std::size_t at=begin;at<order.size();++at) {
            const int u=order[at];
            for (auto [v,e]:adjacent[u]) {
                if (v==parent[u]) continue;
                if (component[v]>=0) return result;
                component[v]=id;parent[v]=u;incoming[v]=e;order.push_back(v);
            }
        }
    }
    if (component_start.size()!=2) return result;
    auto side = [&](const GridNode& p) {
        auto it=index.find(detail::nodeKey(p));
        return it==index.end() ? -1 : component[it->second];
    };
    const int first_side=side(first_ports.front()),second_side=side(second_ports.front());
    if (first_side<0 || second_side<0 || first_side==second_side) return result;
    for (const auto& p:first_ports) if (side(p)!=first_side) return result;
    for (const auto& p:second_ports) if (side(p)!=second_side) return result;
    std::vector<double> cap(n),weight(n),delay(n),r_up(n),q_up(n),reroot(n);
    for (int v:order) { cap[v]=vertices[v].cap;weight[v]=vertices[v].weight; }
    for (auto it=order.rbegin();it!=order.rend();++it) {
        const int v=*it;
        if (parent[v]>=0) { cap[parent[v]]+=cap[v]+edges[incoming[v]].c;weight[parent[v]]+=weight[v]; }
    }
    const int b_root=order[component_start[1]];
    result.downstream_cap_ff=cap[b_root];result.downstream_weight=weight[b_root];
    double b_loss=0.0;
    for (int v:order) if (parent[v]>=0) {
        const int u=parent[v];const auto& e=edges[incoming[v]];
        delay[v]=delay[u]+kPsPerOhmFf*e.r*(cap[v]+e.c/2.0);
        r_up[v]=r_up[u]+e.r;
        q_up[v]=q_up[u]+e.r*weight[v];
        if (component[v]==1) b_loss+=kPsPerOhmFf*e.r*weight[v]*(cap[v]+e.c/2.0);
    }
    reroot[b_root]=b_loss;
    for (int v:order) if (component[v]==1 && parent[v]>=0) {
        const auto& e=edges[incoming[v]];
        const double other_cap=result.downstream_cap_ff-cap[v]-e.c;
        reroot[v]=reroot[parent[v]]+kPsPerOhmFf*e.r*
            ((result.downstream_weight-weight[v])*(other_cap+e.c/2.0)-weight[v]*(cap[v]+e.c/2.0));
    }
    auto fill = [&](const std::vector<GridNode>& points,std::vector<RcReconnectPort>& ports) {
        for (const auto& p:points) {
            const int v=index.at(detail::nodeKey(p));
            if (component[v]==0) ports.push_back({0.0,result.downstream_weight*delay[v],
                driver_ps_per_ff+kPsPerOhmFf*(q_up[v]+result.downstream_weight*r_up[v])});
            else ports.push_back({std::max(0.0,reroot[v]),0.0,0.0});
        }
    };
    fill(first_ports,result.first);fill(second_ports,result.second);
    const auto old_up=index.find(detail::nodeKey(side(cut_first)==0?cut_first:cut_second));
    if (old_up==index.end() || component[old_up->second]!=0) return RcReconnectModel{};
    const int u=old_up->second;
    const double old_cap_price=driver_ps_per_ff+kPsPerOhmFf*(q_up[u]+result.downstream_weight*r_up[u]);
    result.reference_cap_ff=removed_c;
    const auto price=frozenRcPrice(result.downstream_weight,old_cap_price,
        result.downstream_cap_ff,0.0,removed_r,removed_c);
    result.r_price_ps_per_ohm=price.ps_per_ohm;result.c_price_ps_per_ff=price.ps_per_ff;
    result.first_is_upstream=first_side==0;
    result.valid=true;
    return result;
}


// A scoped, read-only electrical view for many single-bridge PALA queries.
// Subtree C/W/loss and root-path R/Q are computed once in two tree passes.
// A cut inside one canonical edge then has an exact pi-model closed form.
// General cuts still use buildRcReconnectModel (including its connectivity
// checks). Lifetime is one PALA tree preparation, so geometry and weights
// cannot silently become stale at a later timing checkpoint.
class RcPlanarReconnectIndex {
    const RouteRcTree& tree_;
    const std::vector<double>& weights_;
    const RcTechnology& tech_;
    double driver_;
    struct Interval {int lo,hi,layer,node;};
    struct Line {std::vector<Interval> intervals; std::vector<int> max_hi;};
    std::map<std::array<int,3>,Line> lines_; // die, axis, fixed grid coordinate
    std::vector<double> weight_,loss_,r_up_,q_up_;
    std::vector<char> pinned_,has_child_;
    bool valid_=false;
public:
    RcPlanarReconnectIndex(const RouteRcTree& tree,const std::vector<double>& weights,
                           double driver,const RcTechnology& tech)
        :tree_(tree),weights_(weights),tech_(tech),driver_(driver) {
        const int n=int(tree.nodes.size());
        if(n==0 || weights.size()!=tree.pin_node.size() || !std::isfinite(driver) || driver<0) return;
        weight_.assign(n,0);loss_.assign(n,0);r_up_.assign(n,0);q_up_.assign(n,0);
        pinned_.assign(n,0);has_child_.assign(n,0);
        for(size_t p=0;p<weights.size();++p) {
            if(!std::isfinite(weights[p]) || weights[p]<0) return;
            pinned_[tree.pin_node[p]]=1;
            if(int(p)!=tree.driver_pin) weight_[tree.pin_node[p]]+=weights[p];
        }
        for(int v=n-1;v>0;--v) {
            const auto& b=tree.nodes[v];const int u=b.parent;
            has_child_[u]=1;
            weight_[u]+=weight_[v];
            loss_[u]+=loss_[v]+kPsPerOhmFf*b.r_ohm*(b.c_down_ff+b.c_ff/2)*weight_[v];
        }
        for(int v=1;v<n;++v) {
            const auto& b=tree.nodes[v];const auto& a=tree.nodes[b.parent];
            r_up_[v]=r_up_[b.parent]+b.r_ohm;
            q_up_[v]=q_up_[b.parent]+b.r_ohm*weight_[v];
            if(a.at.layer!=b.at.layer || b.kind==SegmentKind::Hbt) continue;
            int axis=-1,fixed=0,lo=0,hi=0;
            if(a.at.y==b.at.y && a.at.x!=b.at.x) {axis=0;fixed=a.at.y;lo=a.at.x;hi=b.at.x;}
            if(a.at.x==b.at.x && a.at.y!=b.at.y) {axis=1;fixed=a.at.x;lo=a.at.y;hi=b.at.y;}
            if(axis<0)continue;
            if(lo>hi)std::swap(lo,hi);
            lines_[{tech.layers[a.at.layer].die,axis,fixed}].intervals.push_back({lo,hi,a.at.layer,v});
        }
        for(auto& entry:lines_) {
            auto& line=entry.second;
            std::sort(line.intervals.begin(),line.intervals.end(),[](const auto&a,const auto&b){return a.lo<b.lo;});
            int mx=-1;
            for(const auto& e:line.intervals) {mx=std::max(mx,e.hi);line.max_hi.push_back(mx);}
        }
        valid_=true;
    }
    RcReconnectModel model(int die,int x0,int y0,int x1,int y1) const {
        RcReconnectModel result;
        if(!valid_ || (x0!=x1 && y0!=y1) || (x0==x1 && y0==y1)) return result;
        const int axis=x0==x1?1:0,fixed=axis?x0:y0;
        const int lo=std::min(axis?y0:x0,axis?y1:x1),hi=std::max(axis?y0:x0,axis?y1:x1);
        const auto it=lines_.find({die,axis,fixed});if(it==lines_.end())return result;
        const auto& line=it->second;
        std::map<int,std::vector<int>> hits;
        size_t j=std::upper_bound(line.max_hi.begin(),line.max_hi.end(),lo)-line.max_hi.begin();
        for(;j<line.intervals.size() && line.intervals[j].lo<hi;++j) {
            const auto& e=line.intervals[j];if(e.hi>lo)hits[e.layer].push_back(e.node);
        }
        for(const auto& entry:hits) {
            const int layer=entry.first;
            const GridNode first{layer,x0,y0},second{layer,x1,y1};
            RcReconnectModel candidate;
            bool fast=false;
            if(entry.second.size()==1) {
                const int v=entry.second.front();const auto& b=tree_.nodes[v];const auto& a=tree_.nodes[b.parent];
                const int ai=axis?a.at.y:a.at.x,bi=axis?b.at.y:b.at.x;
                if(lo>=std::min(ai,bi) && hi<=std::max(ai,bi)) {
                    const auto& centers=axis?tech_.y_center_um:tech_.x_center_um;
                    const double length=std::abs(centers[bi]-centers[ai]);
                    if(length>0) {
                        const double t0=std::abs(centers[axis?y0:x0]-centers[ai])/length;
                        const double t1=std::abs(centers[axis?y1:x1]-centers[ai])/length;
                        const double alpha=std::min(t0,t1),beta=std::max(t0,t1);
                        // The general builder discards isolated non-pin vertices.
                        if(beta==1.0 && !pinned_[v] && !has_child_[v]) continue;
                        const double ru=b.r_ohm*alpha,cu=b.c_ff*alpha;
                        const double rd=b.r_ohm*(1-beta),cd=b.c_ff*(1-beta);
                        const double removed_r=b.r_ohm*(beta-alpha),removed_c=b.c_ff*(beta-alpha);
                        const double W=weight_[v],C=b.c_down_ff+cd;
                        const double delay=a.elmore_ps-kPsPerOhmFf*r_up_[b.parent]*(b.c_down_ff+b.c_ff*(1-alpha))
                                           +kPsPerOhmFf*ru*cu/2;
                        const double price=driver_+kPsPerOhmFf*(q_up_[b.parent]+W*ru);
                        RcReconnectPort up{0.0,W*delay,price};
                        RcReconnectPort down{std::max(0.0,loss_[v]+kPsPerOhmFf*rd*(b.c_down_ff+cd/2)*W),0.0,0.0};
                        candidate.downstream_cap_ff=C;candidate.downstream_weight=W;
                        candidate.first_is_upstream=t0<t1;
                        candidate.first={candidate.first_is_upstream?up:down};
                        candidate.second={candidate.first_is_upstream?down:up};
                        candidate.reference_cap_ff=removed_c;
                        const auto gradient=frozenRcPrice(W,price,C,0.0,removed_r,removed_c);
                        candidate.r_price_ps_per_ohm=gradient.ps_per_ohm;
                        candidate.c_price_ps_per_ff=gradient.ps_per_ff;
                        candidate.valid=true;fast=true;
                    }
                }
            }
            if(!fast)candidate=buildRcReconnectModel(tree_,weights_,driver_,tech_,first,second,{first},{second});
            if(!candidate.valid)continue;
            if(result.valid)return RcReconnectModel{};
            result=std::move(candidate);
        }
        return result;
    }
};


// ---------------------------------------------------------------------------
// Model I (V2_MATH_MODELS 模型 I, U5): the part of one net's guide that DRT
// keeps, and the Elmore delays on it. The original Model I approximation
// follows OpenROAD drt GuideProcessor (305d3ba) steps 1-6: joined track intervals,
// corner and touching-track bridges, split at adjacent-layer crossings and
// pins (metal1 as via-access points), graph on rect end points (pins as
// feed-through), repeated Dijkstra from the first pin with rect cost
// 1 + dx + dy, keep the path rects.  Ties pop in (cost, node, prev) order as
// in the original Model I heap. Search ties/physical realization are not an
// exact evaluator replay. Not modelled: FlexDR merging parallel branches (7).
//
// Layers are DRT layer numbers L = 2 * metal (metal1 = 2; horizontal when
// L % 4 == 2).  Boxes and pins are GCell coordinates, inclusive; pins sit in
// their metal1 GCell; pin 0 is the driver (start pin).
struct DrtGuideBox { int L, x1, y1, x2, y2; };
struct DrtGuidePin { int x, y; double cap_ff; int L = 2; };  // L: DRT layer of the pin cell (HBT pin: metal10 = 20)
struct DrtGuideRc {
    std::vector<double> r_ohm_per_um, c_ff_per_um;  // indexed by L
    double via_r_ohm = 5.0, via_c_ff = 0.0067;
    double gcell_um = 2.85;
};
struct DrtKeptGuide {
    bool ok = false;
    std::vector<DrtGuideBox> rects;  // split rects (x1 <= x2, y1 <= y2)
    std::vector<char> kept;          // per rect: on a kept path
    std::vector<double> sink_elmore_ps;  // per pin (0 for the driver), NaN if unreached
    int rank2 = 0;                   // xy cycle rank of the guide region
};

namespace drt_guide_detail {
inline bool isH(int L) { return L % 4 == 2; }
struct Intervals {  // joined closed integer intervals, sorted
    std::vector<std::pair<int, int>> iv;
    void insert(int lo, int hi) {
        std::vector<std::pair<int, int>> out;
        for (const auto &ab : iv) {
            if (ab.second + 1 < lo || hi + 1 < ab.first) out.push_back(ab);
            else { lo = std::min(lo, ab.first); hi = std::max(hi, ab.second); }
        }
        out.push_back({lo, hi});
        std::sort(out.begin(), out.end());
        iv.swap(out);
    }
    bool contains(int x) const {
        for (const auto &ab : iv) if (ab.first <= x && x <= ab.second) return true;
        return false;
    }
};
inline long long key3(int x, int y, int L) {
    return ((long long)(x + 4096) << 32) | ((long long)(y + 4096) << 12) | (long long)(L + 64);
}
}  // namespace drt_guide_detail

// Shared GuideProcessor prep: union covered track intervals and add its
// corner/touching-track bridges. No pin ordering or RC approximation here.
inline std::map<int, std::map<int, drt_guide_detail::Intervals>>
prepareDrtGuideIntervals(const std::vector<DrtGuideBox>& boxes,
                        int first_layer = 0, int last_layer = -1) {
    using namespace drt_guide_detail;
    std::map<int, std::map<int, Intervals>> intvs;
    for (const auto &b : boxes) {
        if (isH(b.L)) for (int t = b.y1; t <= b.y2; ++t) intvs[b.L][t].insert(b.x1, b.x2);
        else for (int t = b.x1; t <= b.x2; ++t) intvs[b.L][t].insert(b.y1, b.y2);
    }
    if (intvs.empty()) return intvs;
    // GuideProcessor allocates all technology layers through TOP_ROUTING_LAYER,
    // including empty layers above this particular net's highest guide. They
    // remain available to its upper-preferred touching-track bridge. A die-local
    // caller supplies its ordinary-metal window, including the pin-access layer.
    const int NL = (last_layer >= 0 ? last_layer : intvs.rbegin()->first) + 1;
    auto has_guide = [&](int pivot, int other, int cur_L) {
        if (cur_L % 4 == 2) std::swap(pivot, other);
        // Keep the technology's absolute parity when skipping empty layers
        // below this die; the coordinate swap advances once per metal layer.
        for (int L = 0; L < NL; L += 2) {
            auto it = intvs.find(L);
            if (L >= first_layer && it != intvs.end()) {
                auto jt = it->second.find(pivot);
                if (jt != it->second.end() && jt->second.contains(other)) return true;
            }
            if (cur_L % 2 == 0) std::swap(pivot, other);
        }
        return false;
    };
    auto has_interval = [&](int b, int e, int t1, int t2, int L) {
        if (L < first_layer || L >= NL) return false;
        auto it = intvs.find(L);
        if (it == intvs.end()) return false;
        for (auto ts = it->second.lower_bound(b); ts != it->second.end() && ts->first <= e; ++ts)
            if (ts->second.contains(t1) && ts->second.contains(t2)) return true;
        return false;
    };
    auto tracks = [&](int L) {
        std::vector<int> ts;
        auto it = intvs.find(L);
        if (it != intvs.end()) for (const auto &kv : it->second) ts.push_back(kv.first);
        return ts;
    };
    for (int L = NL - 1; L >= first_layer; --L) {  // corner bridges
        int prev = -2;
        for (int t : tracks(L)) {
            if (t == prev + 1) {
                // GuideProcessor traverses the live joined interval set. A
                // right extension can absorb its successor: that successor
                // must not subsequently be visited from a stale snapshot.
                // Copy only the current interval (as native's range-for does)
                // and advance its index in the updated maximal union.
                for (size_t i = 0; i < intvs[L][t].iv.size(); ++i) {
                    const auto c1 = intvs[L][t].iv[i];
                    for (size_t j = 0; j < intvs[L][prev].iv.size(); ++j) {
                        const auto c2 = intvs[L][prev].iv[j];
                        const int a1 = c1.first, b1 = c1.second, a2 = c2.first, b2 = c2.second;
                        if (!(b1 < a2 || b2 < a1)) continue;
                        if (b1 + 1 == a2 && !has_guide(t, b1 + 1, L) && !has_guide(prev, b1, L))
                            intvs[L][t].insert(b1, b1 + 1);
                        else if (b2 + 1 == a1 && !has_guide(prev, b2 + 1, L) && !has_guide(t, b2, L))
                            intvs[L][prev].insert(b2, b2 + 1);
                    }
                }
            }
            prev = t;
        }
    }
    struct Bridge { int lo, b, e, L; };
    std::vector<Bridge> bridges;
    for (int L = first_layer; L < NL; ++L) {  // touching-track bridges
        int prev = -2;
        for (int t : tracks(L)) {
            if (t == prev + 1) {
                for (const auto &c1 : intvs[L][t].iv)
                    for (const auto &c2 : intvs[L][prev].iv) {
                        const int lo = std::max(c1.first, c2.first), hi = std::min(c1.second, c2.second);
                        if (lo > hi) continue;
                        bool has = false; int bl = -1;
                        if (L - 2 >= first_layer) { bl = L - 2; has = has_interval(lo, hi, t, prev, bl); }
                        if (L + 2 < NL && !has) { bl = L + 2; has = has_interval(lo, hi, t, prev, bl); }
                        if (!has && bl >= 0) bridges.push_back({lo, prev, t, bl});
                    }
            }
            prev = t;
        }
    }
    for (const auto &br : bridges) intvs[br.L][br.lo].insert(std::min(br.b, br.e), std::max(br.b, br.e));

    return intvs;
}

// incremental=true keeps the multi-source Dijkstra labels across rounds and
// only adds the newly connected path as sources, instead of restarting from
// the whole tree for every pin (O(P N log N) -> about O(N log N)).  Every
// round sees the same distances as GuideProcessor (the first pin starts at
// the pin cost 2, a constant shift of round 0); only ties between
// equal-cost paths may resolve differently.
inline DrtKeptGuide drtKeptGuideRef(const std::vector<DrtGuideBox> &boxes,
                                    const std::vector<DrtGuidePin> &pins,
                                    const DrtGuideRc &rc, bool incremental = false,
                                    bool geometry_only = false) {
    // geometry_only: the kept rects only (drtSplitElmore builds its own
    // merged Elmore from them); the per-part Elmore and rank2 are skipped.
    using namespace drt_guide_detail;
    constexpr int kViaAccess = 2;
    DrtKeptGuide out;
    auto intvs = prepareDrtGuideIntervals(boxes);
    if (intvs.empty() || pins.empty()) return out;
    const int NL = intvs.rbegin()->first + 1;
    std::map<long long, std::vector<int>> gcell_pins;
    for (int k = 0; k < (int)pins.size(); ++k) gcell_pins[key3(pins[k].x, pins[k].y, pins[k].L)].push_back(k);
    std::vector<std::vector<long long>> pin_gcell(pins.size());
    auto &rects = out.rects;
    for (int L = 0; L < NL; ++L) {
        const bool h = isH(L);
        auto lit = intvs.find(L);
        if (lit == intvs.end()) continue;
        for (const auto &ts : lit->second) {
            const int t = ts.first;
            for (const auto &be : ts.second.iv) {
                const int b = be.first, e = be.second;
                std::set<int> split;
                for (int along = b; along <= e; ++along) {
                    const long long c = h ? key3(along, t, L) : key3(t, along, L);
                    auto pit = gcell_pins.find(c);
                    if (pit == gcell_pins.end()) continue;
                    split.insert(along);
                    for (int k : pit->second)
                        if (std::find(pin_gcell[k].begin(), pin_gcell[k].end(), c) == pin_gcell[k].end())
                            pin_gcell[k].push_back(c);
                }
                if (L <= kViaAccess) {
                    for (int along = b; along <= e; ++along)
                        rects.push_back(h ? DrtGuideBox{L, along, t, along, t} : DrtGuideBox{L, t, along, t, along});
                    continue;
                }
                for (int nl : {L - 2, L + 2}) {
                    auto nit = intvs.find(nl);
                    if (nit == intvs.end()) continue;
                    for (auto cs = nit->second.lower_bound(b); cs != nit->second.end() && cs->first <= e; ++cs)
                        if (cs->second.contains(t)) split.insert(cs->first);
                }
                if (split.empty()) continue;
                const std::vector<int> sp(split.begin(), split.end());
                auto mk = [&](int u, int v) {
                    return h ? DrtGuideBox{L, u, t, v, t} : DrtGuideBox{L, t, u, t, v};
                };
                rects.push_back(mk(sp[0], sp[0]));
                for (std::size_t i = 0; i + 1 < sp.size(); ++i) {
                    rects.push_back(mk(sp[i + 1], sp[i + 1]));
                    rects.push_back(mk(sp[i], sp[i + 1]));
                }
            }
        }
    }
    const int NG = (int)rects.size();
    std::map<long long, std::set<int>> node_map;
    for (int i = 0; i < NG; ++i) {
        node_map[key3(rects[i].x1, rects[i].y1, rects[i].L)].insert(i);
        node_map[key3(rects[i].x2, rects[i].y2, rects[i].L)].insert(i);
    }
    std::vector<int> pin_node(pins.size(), -1);
    int nid = NG;
    for (int k = 0; k < (int)pins.size(); ++k) {
        if (pin_gcell[k].empty()) continue;
        pin_node[k] = nid;
        for (long long c : pin_gcell[k]) node_map[c].insert(nid);
        ++nid;
    }
    const int NN = nid;
    int first = pin_node[0];
    if (first < 0)
        for (int v : pin_node) if (v >= 0 && (first < 0 || v < first)) first = v;
    if (first < 0) return out;
    std::vector<std::vector<int>> adj(NN);
    for (const auto &kv : node_map) {
        const long long key = kv.first;
        const int L = (int)(key & 0xfff) - 64;
        const std::vector<int> s(kv.second.begin(), kv.second.end());
        for (std::size_t a = 0; a < s.size(); ++a) {
            const int i1 = s[a];
            for (std::size_t b2 = a + 1; b2 < s.size(); ++b2) {
                const int i2 = s[b2];
                const bool p1 = i1 >= NG, p2 = i2 >= NG;
                if (p1 && p2) continue;
                if (!p1 && !p2) {
                    if (L > kViaAccess) { adj[i1].push_back(i2); adj[i2].push_back(i1); }
                } else { adj[i1].push_back(i2); adj[i2].push_back(i1); }
            }
            if (i1 < NG) {
                auto up = node_map.find(key + 2);  // same x, y; L + 2
                if (up != node_map.end())
                    for (int nb : up->second)
                        if (nb < NG) { adj[i1].push_back(nb); adj[nb].push_back(i1); }
            }
        }
    }
    auto cost = [&](int i) {
        return 1 + (rects[i].x2 - rects[i].x1) + (rects[i].y2 - rects[i].y1);
    };
    int pin_count = 0;
    for (int v : pin_node) if (v >= 0) ++pin_count;
    std::vector<char> on_path(NN, 0), visited(NN, 0);
    std::vector<int> prev_idx(NN, -1);
    using Item = std::tuple<int, int, int>;
    if (incremental) {
        std::vector<int> dist(NN, std::numeric_limits<int>::max());
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
        dist[first] = first >= NG ? 2 : 0;
        q.push({dist[first], first, -1});
        for (int round = 0; round + 1 < pin_count; ++round) {
            int got = -1;
            while (!q.empty()) {
                const auto [c0, n, pv] = q.top(); q.pop();
                if (c0 > dist[n]) continue;
                if (n > NG && !on_path[n]) { prev_idx[n] = pv; got = n; break; }
                for (int nb : adj[n]) {
                    if (on_path[nb]) continue;
                    const int c1 = c0 + (nb < NG ? cost(nb) : 1);
                    if (c1 < dist[nb]) { dist[nb] = c1; prev_idx[nb] = n; q.push({c1, nb, n}); }
                }
            }
            if (got < 0) break;
            std::vector<int> added;
            for (int k = got; k != -1 && !on_path[k]; k = prev_idx[k]) { on_path[k] = 1; added.push_back(k); }
            if (!on_path[first]) { on_path[first] = 1; added.push_back(first); }
            for (int v : added) {
                const int start = v >= NG ? 2 : 0;
                if (start <= dist[v]) { dist[v] = start; q.push({start, v, prev_idx[v]}); }
            }
        }
    }
    for (int round = 0; !incremental && round + 1 < pin_count; ++round) {
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
        if (!visited[first]) q.push({0, first, -1});
        else for (int i = 0; i < NN; ++i) if (on_path[i]) q.push({i >= NG ? 2 : 0, i, prev_idx[i]});
        int got = -1;
        while (!q.empty()) {
            const auto [c0, n, pv] = q.top(); q.pop();
            if (!on_path[n] && visited[n]) continue;
            if (n > NG && !visited[n]) { visited[n] = 1; prev_idx[n] = pv; got = n; break; }
            visited[n] = 1; prev_idx[n] = pv;
            for (int nb : adj[n])
                if (!visited[nb]) q.push({c0 + (nb < NG ? cost(nb) : 1), nb, n});
        }
        for (int k = got; k != -1 && !on_path[k]; k = prev_idx[k]) on_path[k] = 1;
        visited = on_path;
    }
    out.kept.assign(NG, 0);
    for (int i = 0; i < NG; ++i) out.kept[i] = on_path[i];
    if (geometry_only) { out.ok = true; return out; }

    // Elmore on the kept rects: unit GCell steps, vias between L and L + 2.
    auto rc_of = [&](int L, double &r, double &c) {
        r = L < (int)rc.r_ohm_per_um.size() ? rc.r_ohm_per_um[L] : 0.0;
        c = L < (int)rc.c_ff_per_um.size() ? rc.c_ff_per_um[L] : 0.0;
    };
    std::map<long long, std::map<long long, std::pair<double, double>>> g;
    auto link = [&](long long a, long long b, double r, double c) {
        g[a][b] = {r, c}; g[b][a] = {r, c};
    };
    for (int i = 0; i < NG; ++i) {
        if (!on_path[i]) continue;
        const auto &rt = rects[i];
        double r, c; rc_of(rt.L, r, c);
        if (rt.x1 != rt.x2)
            for (int x = rt.x1; x < rt.x2; ++x)
                link(key3(x, rt.y1, rt.L), key3(x + 1, rt.y1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
        else if (rt.y1 != rt.y2)
            for (int y = rt.y1; y < rt.y2; ++y)
                link(key3(rt.x1, y, rt.L), key3(rt.x1, y + 1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
        else g[key3(rt.x1, rt.y1, rt.L)];
    }
    std::vector<long long> keys;
    for (const auto &kv : g) keys.push_back(kv.first);
    for (long long k : keys) if (g.count(k + 2)) link(k, k + 2, rc.via_r_ohm, rc.via_c_ff);
    std::map<long long, double> pin_c;
    for (const auto &p : pins) pin_c[key3(p.x, p.y, p.L)] += p.cap_ff;
    const long long root = key3(pins[0].x, pins[0].y, pins[0].L);
    g[root];
    std::vector<long long> order{root};
    std::map<long long, long long> par{{root, -1}};
    for (std::size_t i = 0; i < order.size(); ++i)
        for (const auto &nb : g[order[i]])
            if (!par.count(nb.first)) { par[nb.first] = order[i]; order.push_back(nb.first); }
    std::map<long long, double> sub, el;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        sub[*it] += pin_c.count(*it) ? pin_c[*it] : 0.0;
        if (par[*it] != -1) sub[par[*it]] += sub[*it] + g[*it][par[*it]].second;
    }
    el[root] = 0.0;
    for (std::size_t i = 1; i < order.size(); ++i) {
        const long long u = order[i];
        const auto rcu = g[u][par[u]];
        el[u] = el[par[u]] + kPsPerOhmFf * rcu.first * (rcu.second / 2.0 + sub[u]);
    }
    out.sink_elmore_ps.assign(pins.size(), std::numeric_limits<double>::quiet_NaN());
    out.sink_elmore_ps[0] = 0.0;
    for (std::size_t k = 1; k < pins.size(); ++k) {
        auto it = el.find(key3(pins[k].x, pins[k].y, pins[k].L));
        if (it != el.end()) out.sink_elmore_ps[k] = it->second;
    }

    // xy cycle rank of the guide region.
    std::set<std::pair<int, int>> cells2;
    for (const auto &lv : intvs)
        for (const auto &ts : lv.second)
            for (const auto &be : ts.second.iv)
                for (int a = be.first; a <= be.second; ++a)
                    cells2.insert(isH(lv.first) ? std::make_pair(a, ts.first) : std::make_pair(ts.first, a));
    std::map<std::pair<int, int>, std::pair<int, int>> parent;
    std::function<std::pair<int, int>(std::pair<int, int>)> find = [&](std::pair<int, int> a) {
        if (!parent.count(a)) parent[a] = a;
        while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
        return a;
    };
    int e2 = 0;
    for (const auto &c : cells2)
        for (const auto &nb : {std::make_pair(c.first + 1, c.second), std::make_pair(c.first, c.second + 1)})
            if (cells2.count(nb)) { ++e2; parent[find(c)] = find(nb); }
    std::set<std::pair<int, int>> roots;
    for (const auto &c : cells2) roots.insert(find(c));
    out.rank2 = e2 - (int)cells2.size() + (int)roots.size();
    out.ok = true;
    return out;
}

// R1.11 (runtime plan; M2 scout): drtKeptGuide with the std::map / std::set
// containers replaced by flat sorted arrays.  Bitwise the same result as
// drtKeptGuideRef (MYGR_M2_GUIDE_CHECK=1 compares every field):
//  - Intervals: the sequential Intervals::insert results are the unique
//    maximal unions of touching integer runs, so the box intervals are
//    sorted and merged in bulk; the bridge phases keep the original
//    sequential order, visiting the live maximal unions after each insert.
//  - intvs[L][t] iteration: per layer a sorted track array (ascending t,
//    ascending intervals), lower_bound as std::map::lower_bound.
//  - gcell_pins: sorted (key, pin) pairs, pins of one key in ascending k.
//  - split set<int>: sorted unique vector.
//  - node_map map<key, set<int>>: sorted unique (key, id) pairs; groups are
//    visited in ascending key, ids ascending; adjacency lists are built from
//    the event sequence in the same order (counting sort by source node), so
//    adj[n] equals the push_back order of the reference; the priority queue,
//    tie-breaking tuples and relaxation code are the reference's own.
//  - Elmore graph: directed links stable-sorted by (src, dst), last write
//    wins (as g[a][b] = ...), neighbours ascending by key (inner std::map
//    order), BFS / reverse accumulation / el in the reference's order.
//  - rank2 depends only on the cell set (edge count, components).
// Inputs outside L in [0, 4000), 0 <= x, y < 2^19, x1<=x2, y1<=y2 fall back
// to the reference.
namespace drt_guide_detail {
struct FlatIntervals {
    struct Layer { std::vector<int> tr, off, len; };
    std::vector<Layer> layer;  // by L; empty = absent
    std::vector<std::pair<int, int>> pool;
    int NL = 0;
    static int lower(const Layer &ly, int t) {
        return int(std::lower_bound(ly.tr.begin(), ly.tr.end(), t) - ly.tr.begin());
    }
    static int find(const Layer &ly, int t) {
        const int i = lower(ly, t);
        return i < (int)ly.tr.size() && ly.tr[i] == t ? i : -1;
    }
    bool contains(const Layer &ly, int i, int x) const {
        for (int j = ly.off[i]; j < ly.off[i] + ly.len[i]; ++j)
            if (pool[j].first <= x && x <= pool[j].second) return true;
        return false;
    }
    std::vector<std::pair<int, int>> copy(const Layer &ly, int i) const {
        return std::vector<std::pair<int, int>>(pool.begin() + ly.off[i], pool.begin() + ly.off[i] + ly.len[i]);
    }
    void insert(int L, int i, int lo, int hi) {  // Intervals::insert
        Layer &ly = layer[L];
        std::vector<std::pair<int, int>> out;
        for (int j = ly.off[i]; j < ly.off[i] + ly.len[i]; ++j) {
            const auto ab = pool[j];
            if (ab.second + 1 < lo || hi + 1 < ab.first) out.push_back(ab);
            else { lo = std::min(lo, ab.first); hi = std::max(hi, ab.second); }
        }
        out.push_back({lo, hi});
        std::sort(out.begin(), out.end());
        ly.off[i] = (int)pool.size();
        ly.len[i] = (int)out.size();
        pool.insert(pool.end(), out.begin(), out.end());
    }
    void insert_new(int L, int t, int lo, int hi) {  // intvs[L][t].insert
        Layer &ly = layer[L];
        int i = find(ly, t);
        if (i < 0) {
            i = lower(ly, t);
            ly.tr.insert(ly.tr.begin() + i, t);
            ly.off.insert(ly.off.begin() + i, (int)pool.size());
            ly.len.insert(ly.len.begin() + i, 0);
        }
        insert(L, i, lo, hi);
    }
};

// false: no interval at all (reference returns an empty map) or an input
// the flat path does not take (*fallback = true).
inline bool prepareDrtGuideIntervalsFlat(const std::vector<DrtGuideBox> &boxes, FlatIntervals &fi,
                                         bool *fallback) {
    *fallback = false;
    struct Ent { int L, t, lo, hi; };
    std::vector<Ent> ents;
    int Lmax = -1;
    for (const auto &b : boxes) {
        if (b.L < 0 || b.L >= 4000 || b.x1 < 0 || b.y1 < 0 || b.x2 >= (1 << 19) || b.y2 >= (1 << 19) ||
            b.x1 > b.x2 || b.y1 > b.y2) { *fallback = true; return false; }
        if (isH(b.L)) for (int t = b.y1; t <= b.y2; ++t) ents.push_back({b.L, t, b.x1, b.x2});
        else for (int t = b.x1; t <= b.x2; ++t) ents.push_back({b.L, t, b.y1, b.y2});
        Lmax = std::max(Lmax, b.L);
    }
    if (ents.empty()) return false;
    std::sort(ents.begin(), ents.end(), [](const Ent &a, const Ent &b) {
        if (a.L != b.L) return a.L < b.L;
        if (a.t != b.t) return a.t < b.t;
        if (a.lo != b.lo) return a.lo < b.lo;
        return a.hi < b.hi;
    });
    const int NL = Lmax + 1;
    fi.NL = NL;
    fi.layer.assign(NL, {});
    fi.pool.reserve(ents.size() + 64);
    for (std::size_t i = 0; i < ents.size();) {
        std::size_t j = i;
        auto &ly = fi.layer[ents[i].L];
        ly.tr.push_back(ents[i].t);
        ly.off.push_back((int)fi.pool.size());
        int cl = ents[i].lo, ch = ents[i].hi;
        for (++j; j < ents.size() && ents[j].L == ents[i].L && ents[j].t == ents[i].t; ++j) {
            if (ents[j].lo <= ch + 1) ch = std::max(ch, ents[j].hi);
            else { fi.pool.push_back({cl, ch}); cl = ents[j].lo; ch = ents[j].hi; }
        }
        fi.pool.push_back({cl, ch});
        ly.len.push_back((int)fi.pool.size() - ly.off.back());
        i = j;
    }
    constexpr int first_layer = 0;
    auto has_guide = [&](int pivot, int other, int cur_L) {
        if (cur_L % 4 == 2) std::swap(pivot, other);
        for (int L = 0; L < NL; L += 2) {
            const auto &ly = fi.layer[L];
            if (L >= first_layer && !ly.tr.empty()) {
                const int jt = FlatIntervals::find(ly, pivot);
                if (jt >= 0 && fi.contains(ly, jt, other)) return true;
            }
            if (cur_L % 2 == 0) std::swap(pivot, other);
        }
        return false;
    };
    auto has_interval = [&](int b, int e, int t1, int t2, int L) {
        if (L < first_layer || L >= NL) return false;
        const auto &ly = fi.layer[L];
        for (int ts = FlatIntervals::lower(ly, b); ts < (int)ly.tr.size() && ly.tr[ts] <= e; ++ts)
            if (fi.contains(ly, ts, t1) && fi.contains(ly, ts, t2)) return true;
        return false;
    };
    for (int L = NL - 1; L >= first_layer; --L) {  // corner bridges
        const std::vector<int> tracks = fi.layer[L].tr;  // snapshot; inserts keep the track set
        int prev = -2;
        for (int ti = 0; ti < (int)tracks.size(); ++ti) {
            const int t = tracks[ti];
            if (t == prev + 1) {
                for (int i = 0; i < fi.layer[L].len[ti]; ++i) {
                    const auto c1 = fi.pool[fi.layer[L].off[ti] + i];
                    for (int j = 0; j < fi.layer[L].len[ti - 1]; ++j) {
                        const auto c2 = fi.pool[fi.layer[L].off[ti - 1] + j];
                        const int a1 = c1.first, b1 = c1.second, a2 = c2.first, b2 = c2.second;
                        if (!(b1 < a2 || b2 < a1)) continue;
                        if (b1 + 1 == a2 && !has_guide(t, b1 + 1, L) && !has_guide(prev, b1, L))
                            fi.insert(L, ti, b1, b1 + 1);
                        else if (b2 + 1 == a1 && !has_guide(prev, b2 + 1, L) && !has_guide(t, b2, L))
                            fi.insert(L, ti - 1, b2, b2 + 1);
                    }
                }
            }
            prev = t;
        }
    }
    struct Bridge { int lo, b, e, L; };
    std::vector<Bridge> bridges;
    for (int L = first_layer; L < NL; ++L) {  // touching-track bridges
        const std::vector<int> tracks = fi.layer[L].tr;
        int prev = -2;
        for (int ti = 0; ti < (int)tracks.size(); ++ti) {
            const int t = tracks[ti];
            if (t == prev + 1) {
                const auto &ly = fi.layer[L];
                for (int j1 = ly.off[ti]; j1 < ly.off[ti] + ly.len[ti]; ++j1)
                    for (int j2 = ly.off[ti - 1]; j2 < ly.off[ti - 1] + ly.len[ti - 1]; ++j2) {
                        const auto c1 = fi.pool[j1], c2 = fi.pool[j2];
                        const int lo = std::max(c1.first, c2.first), hi = std::min(c1.second, c2.second);
                        if (lo > hi) continue;
                        bool has = false; int bl = -1;
                        if (L - 2 >= first_layer) { bl = L - 2; has = has_interval(lo, hi, t, prev, bl); }
                        if (L + 2 < NL && !has) { bl = L + 2; has = has_interval(lo, hi, t, prev, bl); }
                        if (!has && bl >= 0) bridges.push_back({lo, prev, t, bl});
                    }
            }
            prev = t;
        }
    }
    for (const auto &br : bridges) fi.insert_new(br.L, br.lo, std::min(br.b, br.e), std::max(br.b, br.e));
    return true;
}
}  // namespace drt_guide_detail

inline DrtKeptGuide drtKeptGuideFlat(const std::vector<DrtGuideBox> &boxes,
                                     const std::vector<DrtGuidePin> &pins,
                                     const DrtGuideRc &rc, bool incremental,
                                     bool geometry_only) {
    using namespace drt_guide_detail;
    constexpr int kViaAccess = 2;
    DrtKeptGuide out;
    for (const auto &p : pins)
        if (p.L < 0 || p.L >= 4000 || p.x < 0 || p.y < 0 || p.x >= (1 << 19) || p.y >= (1 << 19))
            return drtKeptGuideRef(boxes, pins, rc, incremental, geometry_only);
    FlatIntervals fi;
    bool fallback = false;
    const bool have = prepareDrtGuideIntervalsFlat(boxes, fi, &fallback);
    if (fallback) return drtKeptGuideRef(boxes, pins, rc, incremental, geometry_only);
    if (!have || pins.empty()) return out;
    const int NL = fi.NL;
    std::vector<std::pair<long long, int>> gp;  // (cell key, pin) ascending
    for (int k = 0; k < (int)pins.size(); ++k) gp.push_back({key3(pins[k].x, pins[k].y, pins[k].L), k});
    std::sort(gp.begin(), gp.end());
    std::vector<std::vector<long long>> pin_gcell(pins.size());
    auto &rects = out.rects;
    std::vector<int> split;
    for (int L = 0; L < NL; ++L) {
        const bool h = isH(L);
        const auto &ly = fi.layer[L];
        for (int ti = 0; ti < (int)ly.tr.size(); ++ti) {
            const int t = ly.tr[ti];
            for (int bi = ly.off[ti]; bi < ly.off[ti] + ly.len[ti]; ++bi) {
                const int b = fi.pool[bi].first, e = fi.pool[bi].second;
                split.clear();
                for (int along = b; along <= e; ++along) {
                    const long long c = h ? key3(along, t, L) : key3(t, along, L);
                    auto pit = std::lower_bound(gp.begin(), gp.end(), std::make_pair(c, -1));
                    if (pit == gp.end() || pit->first != c) continue;
                    split.push_back(along);
                    for (; pit != gp.end() && pit->first == c; ++pit) {
                        const int k = pit->second;
                        if (std::find(pin_gcell[k].begin(), pin_gcell[k].end(), c) == pin_gcell[k].end())
                            pin_gcell[k].push_back(c);
                    }
                }
                if (L <= kViaAccess) {
                    for (int along = b; along <= e; ++along)
                        rects.push_back(h ? DrtGuideBox{L, along, t, along, t} : DrtGuideBox{L, t, along, t, along});
                    continue;
                }
                for (int nl : {L - 2, L + 2}) {
                    if (nl < 0 || nl >= NL) continue;
                    const auto &nly = fi.layer[nl];
                    for (int cs = FlatIntervals::lower(nly, b); cs < (int)nly.tr.size() && nly.tr[cs] <= e; ++cs)
                        if (fi.contains(nly, cs, t)) split.push_back(nly.tr[cs]);
                }
                std::sort(split.begin(), split.end());
                split.erase(std::unique(split.begin(), split.end()), split.end());
                if (split.empty()) continue;
                const std::vector<int> &sp = split;
                auto mk = [&](int u, int v) {
                    return h ? DrtGuideBox{L, u, t, v, t} : DrtGuideBox{L, t, u, t, v};
                };
                rects.push_back(mk(sp[0], sp[0]));
                for (std::size_t i = 0; i + 1 < sp.size(); ++i) {
                    rects.push_back(mk(sp[i + 1], sp[i + 1]));
                    rects.push_back(mk(sp[i], sp[i + 1]));
                }
            }
        }
    }
    const int NG = (int)rects.size();
    std::vector<std::pair<long long, int>> nm;  // node_map entries, (key, id)
    nm.reserve(2 * (std::size_t)NG + 2 * pins.size());
    for (int i = 0; i < NG; ++i) {
        nm.push_back({key3(rects[i].x1, rects[i].y1, rects[i].L), i});
        nm.push_back({key3(rects[i].x2, rects[i].y2, rects[i].L), i});
    }
    std::vector<int> pin_node(pins.size(), -1);
    int nid = NG;
    for (int k = 0; k < (int)pins.size(); ++k) {
        if (pin_gcell[k].empty()) continue;
        pin_node[k] = nid;
        for (long long c : pin_gcell[k]) nm.push_back({c, nid});
        ++nid;
    }
    const int NN = nid;
    int first = pin_node[0];
    if (first < 0)
        for (int v : pin_node) if (v >= 0 && (first < 0 || v < first)) first = v;
    if (first < 0) return out;
    std::sort(nm.begin(), nm.end());
    nm.erase(std::unique(nm.begin(), nm.end()), nm.end());
    std::vector<long long> gk;   // group keys, ascending
    std::vector<int> go;         // group start offsets into nm (+ end)
    for (std::size_t i = 0; i < nm.size(); ++i)
        if (i == 0 || nm[i].first != nm[i - 1].first) { gk.push_back(nm[i].first); go.push_back((int)i); }
    go.push_back((int)nm.size());
    std::vector<std::pair<int, int>> ev;  // (u, v): v appended to adj[u], in reference order
    for (std::size_t gi = 0; gi < gk.size(); ++gi) {
        const long long key = gk[gi];
        const int L = (int)(key & 0xfff) - 64;
        const int s0 = go[gi], s1 = go[gi + 1];
        for (int a = s0; a < s1; ++a) {
            const int i1 = nm[a].second;
            for (int b2 = a + 1; b2 < s1; ++b2) {
                const int i2 = nm[b2].second;
                const bool p1 = i1 >= NG, p2 = i2 >= NG;
                if (p1 && p2) continue;
                if (!p1 && !p2) {
                    if (L > kViaAccess) { ev.push_back({i1, i2}); ev.push_back({i2, i1}); }
                } else { ev.push_back({i1, i2}); ev.push_back({i2, i1}); }
            }
            if (i1 < NG) {
                auto up = std::lower_bound(gk.begin(), gk.end(), key + 2);  // same x, y; L + 1 layer pair
                if (up != gk.end() && *up == key + 2) {
                    const std::size_t ui = up - gk.begin();
                    for (int u = go[ui]; u < go[ui + 1]; ++u) {
                        const int nb = nm[u].second;
                        if (nb < NG) { ev.push_back({i1, nb}); ev.push_back({nb, i1}); }
                    }
                }
            }
        }
    }
    std::vector<int> aoff(NN + 1, 0), aval(ev.size());
    for (const auto &x : ev) ++aoff[x.first + 1];
    for (int i = 0; i < NN; ++i) aoff[i + 1] += aoff[i];
    {
        std::vector<int> pos(aoff.begin(), aoff.end() - 1);
        for (const auto &x : ev) aval[pos[x.first]++] = x.second;
    }
    auto cost = [&](int i) {
        return 1 + (rects[i].x2 - rects[i].x1) + (rects[i].y2 - rects[i].y1);
    };
    int pin_count = 0;
    for (int v : pin_node) if (v >= 0) ++pin_count;
    std::vector<char> on_path(NN, 0), visited(NN, 0);
    std::vector<int> prev_idx(NN, -1);
    using Item = std::tuple<int, int, int>;
    if (incremental) {
        std::vector<int> dist(NN, std::numeric_limits<int>::max());
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
        dist[first] = first >= NG ? 2 : 0;
        q.push({dist[first], first, -1});
        for (int round = 0; round + 1 < pin_count; ++round) {
            int got = -1;
            while (!q.empty()) {
                const auto [c0, n, pv] = q.top(); q.pop();
                if (c0 > dist[n]) continue;
                if (n > NG && !on_path[n]) { prev_idx[n] = pv; got = n; break; }
                for (int ai = aoff[n]; ai < aoff[n + 1]; ++ai) {
                    const int nb = aval[ai];
                    if (on_path[nb]) continue;
                    const int c1 = c0 + (nb < NG ? cost(nb) : 1);
                    if (c1 < dist[nb]) { dist[nb] = c1; prev_idx[nb] = n; q.push({c1, nb, n}); }
                }
            }
            if (got < 0) break;
            std::vector<int> added;
            for (int k = got; k != -1 && !on_path[k]; k = prev_idx[k]) { on_path[k] = 1; added.push_back(k); }
            if (!on_path[first]) { on_path[first] = 1; added.push_back(first); }
            for (int v : added) {
                const int start = v >= NG ? 2 : 0;
                if (start <= dist[v]) { dist[v] = start; q.push({start, v, prev_idx[v]}); }
            }
        }
    }
    for (int round = 0; !incremental && round + 1 < pin_count; ++round) {
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
        if (!visited[first]) q.push({0, first, -1});
        else for (int i = 0; i < NN; ++i) if (on_path[i]) q.push({i >= NG ? 2 : 0, i, prev_idx[i]});
        int got = -1;
        while (!q.empty()) {
            const auto [c0, n, pv] = q.top(); q.pop();
            if (!on_path[n] && visited[n]) continue;
            if (n > NG && !visited[n]) { visited[n] = 1; prev_idx[n] = pv; got = n; break; }
            visited[n] = 1; prev_idx[n] = pv;
            for (int ai = aoff[n]; ai < aoff[n + 1]; ++ai) {
                const int nb = aval[ai];
                if (!visited[nb]) q.push({c0 + (nb < NG ? cost(nb) : 1), nb, n});
            }
        }
        for (int k = got; k != -1 && !on_path[k]; k = prev_idx[k]) on_path[k] = 1;
        visited = on_path;
    }
    out.kept.assign(NG, 0);
    for (int i = 0; i < NG; ++i) out.kept[i] = on_path[i];
    if (geometry_only) { out.ok = true; return out; }

    // Elmore on the kept rects (reference order, flat graph).
    auto rc_of = [&](int L, double &r, double &c) {
        r = L < (int)rc.r_ohm_per_um.size() ? rc.r_ohm_per_um[L] : 0.0;
        c = L < (int)rc.c_ff_per_um.size() ? rc.c_ff_per_um[L] : 0.0;
    };
    struct Dl { long long a, b; double r, c; };
    std::vector<Dl> dl;
    std::vector<long long> nk;
    auto link = [&](long long a, long long b, double r, double c) {
        dl.push_back({a, b, r, c}); dl.push_back({b, a, r, c});
        nk.push_back(a); nk.push_back(b);
    };
    for (int i = 0; i < NG; ++i) {
        if (!on_path[i]) continue;
        const auto &rt = rects[i];
        double r, c; rc_of(rt.L, r, c);
        if (rt.x1 != rt.x2)
            for (int x = rt.x1; x < rt.x2; ++x)
                link(key3(x, rt.y1, rt.L), key3(x + 1, rt.y1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
        else if (rt.y1 != rt.y2)
            for (int y = rt.y1; y < rt.y2; ++y)
                link(key3(rt.x1, y, rt.L), key3(rt.x1, y + 1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
        else nk.push_back(key3(rt.x1, rt.y1, rt.L));
    }
    {
        std::vector<long long> keys = nk;
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        for (long long k : keys)
            if (std::binary_search(keys.begin(), keys.end(), k + 2)) link(k, k + 2, rc.via_r_ohm, rc.via_c_ff);
    }
    const long long root = key3(pins[0].x, pins[0].y, pins[0].L);
    nk.push_back(root);
    std::sort(nk.begin(), nk.end());
    nk.erase(std::unique(nk.begin(), nk.end()), nk.end());
    const int N = (int)nk.size();
    auto idx_of = [&](long long k) {
        const auto it = std::lower_bound(nk.begin(), nk.end(), k);
        return it != nk.end() && *it == k ? int(it - nk.begin()) : -1;
    };
    struct De { int a, b; double r, c; };
    std::vector<De> de(dl.size());
    for (std::size_t i = 0; i < dl.size(); ++i) de[i] = {idx_of(dl[i].a), idx_of(dl[i].b), dl[i].r, dl[i].c};
    std::stable_sort(de.begin(), de.end(), [](const De &x, const De &y) {
        return x.a != y.a ? x.a < y.a : x.b < y.b;
    });
    std::vector<De> ed;  // one edge per ordered pair, the last written
    for (std::size_t i = 0; i < de.size(); ++i)
        if (i + 1 == de.size() || de[i + 1].a != de[i].a || de[i + 1].b != de[i].b) ed.push_back(de[i]);
    std::vector<int> eoff(N + 1, 0);
    for (const auto &x : ed) ++eoff[x.a + 1];
    for (int i = 0; i < N; ++i) eoff[i + 1] += eoff[i];
    std::vector<double> pinc(N, 0.0);
    for (const auto &p : pins) {
        const int i = idx_of(key3(p.x, p.y, p.L));
        if (i >= 0) pinc[i] += p.cap_ff;
    }
    const int ri = idx_of(root);
    std::vector<int> order{ri}, par(N, -2);
    std::vector<double> pr(N, 0.0), pc(N, 0.0);
    par[ri] = -1;
    for (std::size_t i = 0; i < order.size(); ++i)
        for (int ei = eoff[order[i]]; ei < eoff[order[i] + 1]; ++ei)
            if (par[ed[ei].b] == -2) {
                par[ed[ei].b] = order[i]; pr[ed[ei].b] = ed[ei].r; pc[ed[ei].b] = ed[ei].c;
                order.push_back(ed[ei].b);
            }
    std::vector<double> sub(N, 0.0), el(N, 0.0);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        sub[*it] += pinc[*it];
        if (par[*it] != -1) sub[par[*it]] += sub[*it] + pc[*it];
    }
    el[ri] = 0.0;
    for (std::size_t i = 1; i < order.size(); ++i) {
        const int u = order[i];
        el[u] = el[par[u]] + kPsPerOhmFf * pr[u] * (pc[u] / 2.0 + sub[u]);
    }
    out.sink_elmore_ps.assign(pins.size(), std::numeric_limits<double>::quiet_NaN());
    out.sink_elmore_ps[0] = 0.0;
    for (std::size_t k = 1; k < pins.size(); ++k) {
        const int i = idx_of(key3(pins[k].x, pins[k].y, pins[k].L));
        if (i >= 0 && par[i] != -2) out.sink_elmore_ps[k] = el[i];
    }

    // xy cycle rank of the guide region: edges - cells + components.
    std::vector<long long> cells;
    for (int L = 0; L < NL; ++L) {
        const bool h = isH(L);
        const auto &ly = fi.layer[L];
        for (int ti = 0; ti < (int)ly.tr.size(); ++ti)
            for (int bi = ly.off[ti]; bi < ly.off[ti] + ly.len[ti]; ++bi)
                for (int a = fi.pool[bi].first; a <= fi.pool[bi].second; ++a)
                    cells.push_back(h ? ((long long)a << 32) | ly.tr[ti] : ((long long)ly.tr[ti] << 32) | a);
    }
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    const int NC = (int)cells.size();
    std::vector<int> dsu(NC);
    std::iota(dsu.begin(), dsu.end(), 0);
    auto dfind = [&](int a) {
        while (dsu[a] != a) { dsu[a] = dsu[dsu[a]]; a = dsu[a]; }
        return a;
    };
    int e2 = 0;
    for (int i = 0; i < NC; ++i)
        for (long long nb : {cells[i] + (1LL << 32), cells[i] + 1}) {
            const auto it = std::lower_bound(cells.begin(), cells.end(), nb);
            if (it == cells.end() || *it != nb) continue;
            ++e2;
            dsu[dfind(i)] = dfind(int(it - cells.begin()));
        }
    int roots = 0;
    for (int i = 0; i < NC; ++i) roots += dfind(i) == i;
    out.rank2 = e2 - NC + roots;
    out.ok = true;
    return out;
}

// MYGR_M2_GUIDE_CHECK=1 runs the reference too and compares every field
// bitwise (prints [m2-guide-check] at power-of-two call counts and on every
// mismatch); =2 runs the reference only.
inline DrtKeptGuide drtKeptGuide(const std::vector<DrtGuideBox> &boxes,
                                 const std::vector<DrtGuidePin> &pins,
                                 const DrtGuideRc &rc, bool incremental = false,
                                 bool geometry_only = false) {
    static const int mode = [] {
        const char *e = std::getenv("MYGR_M2_GUIDE_CHECK");
        return e ? std::atoi(e) : 0;
    }();
    if (mode == 2) return drtKeptGuideRef(boxes, pins, rc, incremental, geometry_only);
    DrtKeptGuide flat = drtKeptGuideFlat(boxes, pins, rc, incremental, geometry_only);
    if (mode == 1) {
        static std::atomic<long long> calls{0}, bad{0};
        const DrtKeptGuide ref = drtKeptGuideRef(boxes, pins, rc, incremental, geometry_only);
        bool same = ref.ok == flat.ok && ref.rank2 == flat.rank2 && ref.rects.size() == flat.rects.size() &&
                    ref.kept == flat.kept && ref.sink_elmore_ps.size() == flat.sink_elmore_ps.size();
        for (std::size_t i = 0; same && i < ref.rects.size(); ++i)
            same = ref.rects[i].L == flat.rects[i].L && ref.rects[i].x1 == flat.rects[i].x1 &&
                   ref.rects[i].y1 == flat.rects[i].y1 && ref.rects[i].x2 == flat.rects[i].x2 &&
                   ref.rects[i].y2 == flat.rects[i].y2;
        for (std::size_t k = 0; same && k < ref.sink_elmore_ps.size(); ++k)
            same = std::memcmp(&ref.sink_elmore_ps[k], &flat.sink_elmore_ps[k], sizeof(double)) == 0;
        const long long n = ++calls, b = bad += same ? 0 : 1;
        if (!same || (n & (n - 1)) == 0)
            std::printf("    [m2-guide-check] calls=%lld mismatches=%lld\n", n, b);
    }
    return flat;
}

// Model M2 (materials/timing_driven/2026-10-19-cugr2-mls-todo.md): split one
// net into the MLS chain SN0-HBT-SN1-HBT-SN2.  SN2 is the subtree of `tree`
// under node `cut`, SN0 the rest; SN1 is a top-die trunk along our tree's xy
// path from the driver to `cut`.  DRT runs GuideProcessor per frNet, so each
// bottom part is rebuilt alone (model I on its own guide); the top die is
// nearly empty, so SN1 is taken as routed.  The evaluator merges the family
// before RCX (convert_hbt_buffers_to_vias.tcl): a bond of bond_r_ohm with
// bond_c_ff on each side.  `pins` are the input pins (driver first) at their
// GCells; result.sink_elmore_ps is per input pin, NaN when unreached.
// Guide of the nodes of `tree` on side `side` of `in_cut` (unit GCells, their
// same-layer edges, via stacks), metal1 at the pins of that side (as
// reportModelIGap) and, when attach >= 0, a stack from the attach node up to
// hbt_L for the HBT pin.
inline std::vector<DrtGuideBox> drtPartBoxes(const RouteRcTree &tree,
                                             const std::vector<char> &in_cut, char side,
                                             const std::vector<DrtGuidePin> &pins,
                                             const std::vector<char> &pin_side,
                                             int attach, int hbt_L) {
    std::vector<DrtGuideBox> boxes;
    auto L_of = [&](int v) { return 2 * (tree.nodes[v].at.layer + 1); };
    for (int v = 0; v < (int)tree.nodes.size(); ++v) {
        if (in_cut[v] != side) continue;
        const auto &a = tree.nodes[v].at;
        boxes.push_back({L_of(v), a.x, a.y, a.x, a.y});
        const int p = tree.nodes[v].parent;
        if (p < 0 || in_cut[p] != side) continue;
        const auto &b = tree.nodes[p].at;
        if (a.layer == b.layer)
            boxes.push_back({L_of(v), std::min(a.x, b.x), std::min(a.y, b.y),
                             std::max(a.x, b.x), std::max(a.y, b.y)});
        else
            for (int L = std::min(L_of(v), L_of(p)); L <= std::max(L_of(v), L_of(p)); L += 2)
                boxes.push_back({L, a.x, a.y, a.x, a.y});
    }
    for (std::size_t k = 0; k < pins.size(); ++k)
        if (pin_side[k] == side) boxes.push_back({2, pins[k].x, pins[k].y, pins[k].x, pins[k].y});
    if (attach >= 0) {
        const auto &h = tree.nodes[attach].at;
        for (int L = L_of(attach); L <= hbt_L; L += 2) boxes.push_back({L, h.x, h.y, h.x, h.y});
    }
    return boxes;
}

// Model I sink Elmore of the unsplit tree on the same guide construction.
inline DrtKeptGuide drtTreeKeptGuide(const RouteRcTree &tree,
                                     const std::vector<DrtGuidePin> &pins,
                                     const DrtGuideRc &rc, bool incremental = false) {
    const std::vector<char> none(tree.nodes.size(), 0), pin_side(pins.size(), 0);
    return drtKeptGuide(drtPartBoxes(tree, none, 0, pins, pin_side, -1, 0), pins, rc, incremental);
}

struct DrtSplitResult {
    bool ok = false;
    std::vector<double> sink_elmore_ps;
    double trunk_um = 0.0;
};

inline DrtSplitResult drtSplitElmoreRef(const RouteRcTree &tree,
                                     const std::vector<DrtGuidePin> &pins,
                                     int cut, const DrtGuideRc &rc,
                                     double bond_r_ohm, double bond_c_ff,
                                     int hbt_L, int trunk_h_L, int trunk_v_L,
                                     bool incremental = false) {
    using namespace drt_guide_detail;
    DrtSplitResult out;
    const int nn = static_cast<int>(tree.nodes.size());
    if (nn == 0 || cut <= 0 || cut >= nn || pins.empty() ||
        pins.size() != tree.pin_node.size())
        return out;
    std::vector<std::vector<int>> children(nn);
    for (int v = 1; v < nn; ++v)
        if (tree.nodes[v].parent >= 0) children[tree.nodes[v].parent].push_back(v);
    std::vector<char> in_cut(nn, 0);
    for (std::vector<int> st{cut}; !st.empty();) {
        const int v = st.back(); st.pop_back();
        if (in_cut[v]) continue;
        in_cut[v] = 1;
        for (int c : children[v]) st.push_back(c);
    }
    const int root_node = tree.pin_node[0];
    if (root_node < 0 || in_cut[root_node]) return out;
    std::vector<char> pin_side(pins.size(), 0);
    for (std::size_t k = 0; k < pins.size(); ++k)
        pin_side[k] = tree.pin_node[k] >= 0 && in_cut[tree.pin_node[k]];
    // Merged graph over all parts; key = part tag in the high bits + key3.
    std::map<long long, std::map<long long, std::pair<double, double>>> g;
    std::map<long long, double> pin_c;
    auto link = [&](long long a, long long b, double r, double c) {
        g[a][b] = {r, c}; g[b][a] = {r, c};
    };
    auto tagged = [](long long tag, int x, int y, int L) { return (tag << 52) | key3(x, y, L); };
    std::vector<long long> pin_key(pins.size(), -1);
    auto add_part = [&](char side, int attach, long long tag) {
        std::vector<int> index;  // part pin -> input pin (-1: the HBT pin)
        std::vector<DrtGuidePin> part_pins;
        if (side == 0) { part_pins.push_back(pins[0]); index.push_back(0); }
        const auto &h = tree.nodes[attach].at;
        const DrtGuidePin bond{h.x, h.y, bond_c_ff, hbt_L};
        if (side == 1) { part_pins.push_back(bond); index.push_back(-1); }
        for (std::size_t k = 1; k < pins.size(); ++k)
            if (pin_side[k] == side) { part_pins.push_back(pins[k]); index.push_back(static_cast<int>(k)); }
        if (side == 0) { part_pins.push_back(bond); index.push_back(-1); }
        const DrtKeptGuide kept = drtKeptGuide(
            drtPartBoxes(tree, in_cut, side, pins, pin_side, attach, hbt_L), part_pins, rc, incremental,
            /*geometry_only=*/true);
        if (!kept.ok) return false;
        for (std::size_t i = 0; i < kept.rects.size(); ++i) {
            if (!kept.kept[i]) continue;
            const auto &rt = kept.rects[i];
            const double r = rt.L < (int)rc.r_ohm_per_um.size() ? rc.r_ohm_per_um[rt.L] : 0.0;
            const double c = rt.L < (int)rc.c_ff_per_um.size() ? rc.c_ff_per_um[rt.L] : 0.0;
            if (rt.x1 != rt.x2)
                for (int x = rt.x1; x < rt.x2; ++x)
                    link(tagged(tag, x, rt.y1, rt.L), tagged(tag, x + 1, rt.y1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
            else if (rt.y1 != rt.y2)
                for (int y = rt.y1; y < rt.y2; ++y)
                    link(tagged(tag, rt.x1, y, rt.L), tagged(tag, rt.x1, y + 1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
            else g[tagged(tag, rt.x1, rt.y1, rt.L)];
        }
        std::vector<long long> keys;
        for (const auto &kv : g) if ((kv.first >> 52) == tag) keys.push_back(kv.first);
        for (long long k : keys) if (g.count(k + 2)) link(k, k + 2, rc.via_r_ohm, rc.via_c_ff);
        // Pins sharing a tree node carry its pin_c once (the caller's caps).
        for (std::size_t i = 0; i < part_pins.size(); ++i) {
            const long long key = tagged(tag, part_pins[i].x, part_pins[i].y, part_pins[i].L);
            g[key];
            pin_c[key] += part_pins[i].cap_ff;
            if (index[i] >= 0) pin_key[index[i]] = key;
        }
        return true;
    };
    if (!add_part(0, root_node, 1) || !add_part(1, cut, 3)) return out;
    // SN1: our tree's xy path from the driver node to `cut`, on the top die.
    std::vector<std::pair<int, int>> path;
    for (int v = cut; v >= 0; v = tree.nodes[v].parent) {
        const std::pair<int, int> xy{tree.nodes[v].at.x, tree.nodes[v].at.y};
        if (path.empty() || path.back() != xy) path.push_back(xy);
        if (v == root_node) break;
    }
    std::reverse(path.begin(), path.end());
    const double gum = rc.gcell_um;
    auto rc_at = [&](int L, double &r, double &c) {
        r = L < (int)rc.r_ohm_per_um.size() ? rc.r_ohm_per_um[L] : 0.0;
        c = L < (int)rc.c_ff_per_um.size() ? rc.c_ff_per_um[L] : 0.0;
    };
    for (std::size_t i = 0; i + 1 < path.size(); ++i) {
        auto a = path[i];
        const auto b = path[i + 1];
        while (a != b) {
            auto n = a;
            const bool horizontal = a.first != b.first;
            if (horizontal) n.first += a.first < b.first ? 1 : -1;
            else n.second += a.second < b.second ? 1 : -1;
            double r, c; rc_at(horizontal ? trunk_h_L : trunk_v_L, r, c);
            link(tagged(2, a.first, a.second, 0), tagged(2, n.first, n.second, 0), r * gum, c * gum);
            out.trunk_um += gum;
            a = n;
        }
    }
    const auto &d = tree.nodes[root_node].at, &e = tree.nodes[cut].at;
    g[tagged(2, d.x, d.y, 0)];
    link(tagged(1, d.x, d.y, hbt_L), tagged(2, d.x, d.y, 0), bond_r_ohm, 0.0);
    link(tagged(2, e.x, e.y, 0), tagged(3, e.x, e.y, hbt_L), bond_r_ohm, 0.0);
    // Elmore from the driver pin.
    const long long root = pin_key[0];
    if (root < 0) return out;
    std::vector<long long> order{root};
    std::map<long long, long long> par{{root, -1}};
    for (std::size_t i = 0; i < order.size(); ++i)
        for (const auto &nb : g[order[i]])
            if (!par.count(nb.first)) { par[nb.first] = order[i]; order.push_back(nb.first); }
    std::map<long long, double> sub, el;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        sub[*it] += pin_c.count(*it) ? pin_c[*it] : 0.0;
        if (par[*it] != -1) sub[par[*it]] += sub[*it] + g[*it][par[*it]].second;
    }
    el[root] = 0.0;
    for (std::size_t i = 1; i < order.size(); ++i) {
        const long long u = order[i];
        const auto rcu = g[u][par[u]];
        el[u] = el[par[u]] + kPsPerOhmFf * rcu.first * (rcu.second / 2.0 + sub[u]);
    }
    out.sink_elmore_ps.assign(pins.size(), std::numeric_limits<double>::quiet_NaN());
    out.sink_elmore_ps[0] = 0.0;
    for (std::size_t k = 1; k < pins.size(); ++k) {
        auto it = pin_key[k] >= 0 ? el.find(pin_key[k]) : el.end();
        if (it != el.end()) out.sink_elmore_ps[k] = it->second;
    }
    out.ok = true;
    return out;
}


// R1.10 (runtime plan; M2 scout): drtSplitElmoreRef with the std::map graph
// replaced by flat arrays.  Bitwise the same result: every link keeps the
// last value written for its ordered pair, neighbours are visited in
// ascending key order (the inner std::map order), node creation, BFS order
// and every floating-point accumulation order are unchanged.
// MYGR_M2_SPLIT_CHECK=1 runs the reference too and counts differences.
inline DrtSplitResult drtSplitElmoreFlat(const RouteRcTree &tree,
                                         const std::vector<DrtGuidePin> &pins,
                                         int cut, const DrtGuideRc &rc,
                                         double bond_r_ohm, double bond_c_ff,
                                         int hbt_L, int trunk_h_L, int trunk_v_L,
                                         bool incremental) {
    using namespace drt_guide_detail;
    DrtSplitResult out;
    const int nn = static_cast<int>(tree.nodes.size());
    if (nn == 0 || cut <= 0 || cut >= nn || pins.empty() ||
        pins.size() != tree.pin_node.size())
        return out;
    std::vector<std::vector<int>> children(nn);
    for (int v = 1; v < nn; ++v)
        if (tree.nodes[v].parent >= 0) children[tree.nodes[v].parent].push_back(v);
    std::vector<char> in_cut(nn, 0);
    for (std::vector<int> st{cut}; !st.empty();) {
        const int v = st.back(); st.pop_back();
        if (in_cut[v]) continue;
        in_cut[v] = 1;
        for (int c : children[v]) st.push_back(c);
    }
    const int root_node = tree.pin_node[0];
    if (root_node < 0 || in_cut[root_node]) return out;
    std::vector<char> pin_side(pins.size(), 0);
    for (std::size_t k = 0; k < pins.size(); ++k)
        pin_side[k] = tree.pin_node[k] >= 0 && in_cut[tree.pin_node[k]];
    struct Link { long long a, b; double r, c; };
    std::vector<Link> links;        // directed, in write order
    std::vector<long long> nodes;   // every created key (unsorted, repeats)
    std::vector<std::pair<long long, double>> pin_caps;  // in += order
    auto link = [&](long long a, long long b, double r, double c) {
        links.push_back({a, b, r, c}); links.push_back({b, a, r, c});
        nodes.push_back(a); nodes.push_back(b);
    };
    auto tagged = [](long long tag, int x, int y, int L) { return (tag << 52) | key3(x, y, L); };
    std::vector<long long> pin_key(pins.size(), -1);
    auto add_part = [&](char side, int attach, long long tag) {
        std::vector<int> index;
        std::vector<DrtGuidePin> part_pins;
        if (side == 0) { part_pins.push_back(pins[0]); index.push_back(0); }
        const auto &h = tree.nodes[attach].at;
        const DrtGuidePin bond{h.x, h.y, bond_c_ff, hbt_L};
        if (side == 1) { part_pins.push_back(bond); index.push_back(-1); }
        for (std::size_t k = 1; k < pins.size(); ++k)
            if (pin_side[k] == side) { part_pins.push_back(pins[k]); index.push_back(static_cast<int>(k)); }
        if (side == 0) { part_pins.push_back(bond); index.push_back(-1); }
        const DrtKeptGuide kept = drtKeptGuide(
            drtPartBoxes(tree, in_cut, side, pins, pin_side, attach, hbt_L), part_pins, rc, incremental,
            /*geometry_only=*/true);
        if (!kept.ok) return false;
        for (std::size_t i = 0; i < kept.rects.size(); ++i) {
            if (!kept.kept[i]) continue;
            const auto &rt = kept.rects[i];
            const double r = rt.L < (int)rc.r_ohm_per_um.size() ? rc.r_ohm_per_um[rt.L] : 0.0;
            const double c = rt.L < (int)rc.c_ff_per_um.size() ? rc.c_ff_per_um[rt.L] : 0.0;
            if (rt.x1 != rt.x2)
                for (int x = rt.x1; x < rt.x2; ++x)
                    link(tagged(tag, x, rt.y1, rt.L), tagged(tag, x + 1, rt.y1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
            else if (rt.y1 != rt.y2)
                for (int y = rt.y1; y < rt.y2; ++y)
                    link(tagged(tag, rt.x1, y, rt.L), tagged(tag, rt.x1, y + 1, rt.L), r * rc.gcell_um, c * rc.gcell_um);
            else nodes.push_back(tagged(tag, rt.x1, rt.y1, rt.L));
        }
        // Via links between this part's keys k and k + 2, ascending k (the
        // reference walks the whole map and keeps this tag's keys).
        std::vector<long long> present(nodes);
        std::sort(present.begin(), present.end());
        present.erase(std::unique(present.begin(), present.end()), present.end());
        for (long long k : present)
            if ((k >> 52) == tag && std::binary_search(present.begin(), present.end(), k + 2))
                link(k, k + 2, rc.via_r_ohm, rc.via_c_ff);
        for (std::size_t i = 0; i < part_pins.size(); ++i) {
            const long long key = tagged(tag, part_pins[i].x, part_pins[i].y, part_pins[i].L);
            nodes.push_back(key);
            pin_caps.push_back({key, part_pins[i].cap_ff});
            if (index[i] >= 0) pin_key[index[i]] = key;
        }
        return true;
    };
    if (!add_part(0, root_node, 1) || !add_part(1, cut, 3)) return out;
    std::vector<std::pair<int, int>> path;
    for (int v = cut; v >= 0; v = tree.nodes[v].parent) {
        const std::pair<int, int> xy{tree.nodes[v].at.x, tree.nodes[v].at.y};
        if (path.empty() || path.back() != xy) path.push_back(xy);
        if (v == root_node) break;
    }
    std::reverse(path.begin(), path.end());
    const double gum = rc.gcell_um;
    auto rc_at = [&](int L, double &r, double &c) {
        r = L < (int)rc.r_ohm_per_um.size() ? rc.r_ohm_per_um[L] : 0.0;
        c = L < (int)rc.c_ff_per_um.size() ? rc.c_ff_per_um[L] : 0.0;
    };
    for (std::size_t i = 0; i + 1 < path.size(); ++i) {
        auto a = path[i];
        const auto b = path[i + 1];
        while (a != b) {
            auto n = a;
            const bool horizontal = a.first != b.first;
            if (horizontal) n.first += a.first < b.first ? 1 : -1;
            else n.second += a.second < b.second ? 1 : -1;
            double r, c; rc_at(horizontal ? trunk_h_L : trunk_v_L, r, c);
            link(tagged(2, a.first, a.second, 0), tagged(2, n.first, n.second, 0), r * gum, c * gum);
            out.trunk_um += gum;
            a = n;
        }
    }
    const auto &d = tree.nodes[root_node].at, &e = tree.nodes[cut].at;
    nodes.push_back(tagged(2, d.x, d.y, 0));
    link(tagged(1, d.x, d.y, hbt_L), tagged(2, d.x, d.y, 0), bond_r_ohm, 0.0);
    link(tagged(2, e.x, e.y, 0), tagged(3, e.x, e.y, hbt_L), bond_r_ohm, 0.0);
    const long long root = pin_key[0];
    if (root < 0) return out;
    // Index the keys; adjacency per node sorted by neighbour key, keeping
    // the last write of each ordered pair.
    std::sort(nodes.begin(), nodes.end());
    nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
    const int N = static_cast<int>(nodes.size());
    auto id_of = [&](long long k) {
        return static_cast<int>(std::lower_bound(nodes.begin(), nodes.end(), k) - nodes.begin());
    };
    struct Adj { int u, v; std::size_t seq; double r, c; };
    std::vector<Adj> adj; adj.reserve(links.size());
    for (std::size_t i = 0; i < links.size(); ++i)
        adj.push_back({id_of(links[i].a), id_of(links[i].b), i, links[i].r, links[i].c});
    std::sort(adj.begin(), adj.end(), [](const Adj &x, const Adj &y) {
        return x.u != y.u ? x.u < y.u : x.v != y.v ? x.v < y.v : x.seq < y.seq; });
    std::vector<int> first(N + 1, 0);
    {
        std::size_t w = 0;
        for (std::size_t i = 0; i < adj.size(); ++i) {
            if (i + 1 < adj.size() && adj[i + 1].u == adj[i].u && adj[i + 1].v == adj[i].v) continue;
            adj[w++] = adj[i];  // last write of (u, v)
        }
        adj.resize(w);
        for (const auto &x : adj) first[x.u + 1]++;
        for (int i = 0; i < N; ++i) first[i + 1] += first[i];
    }
    std::vector<double> pinc(N, 0.0);
    std::vector<char> has_pinc(N, 0);
    for (const auto &[k, cap] : pin_caps) { const int i = id_of(k); pinc[i] += cap; has_pinc[i] = 1; }
    const int r0 = id_of(root);
    std::vector<int> order{r0}, par(N, -2);
    std::vector<double> up_r(N, 0.0), up_c(N, 0.0);
    par[r0] = -1;
    for (std::size_t i = 0; i < order.size(); ++i) {
        const int u = order[i];
        for (int j = first[u]; j < first[u + 1]; ++j)
            if (par[adj[j].v] == -2) {
                par[adj[j].v] = u; up_r[adj[j].v] = adj[j].r; up_c[adj[j].v] = adj[j].c;
                order.push_back(adj[j].v);
            }
    }
    std::vector<double> sub(N, 0.0), el(N, 0.0);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        sub[*it] += has_pinc[*it] ? pinc[*it] : 0.0;
        if (par[*it] != -1) sub[par[*it]] += sub[*it] + up_c[*it];
    }
    el[r0] = 0.0;
    for (std::size_t i = 1; i < order.size(); ++i) {
        const int u = order[i];
        el[u] = el[par[u]] + kPsPerOhmFf * up_r[u] * (up_c[u] / 2.0 + sub[u]);
    }
    out.sink_elmore_ps.assign(pins.size(), std::numeric_limits<double>::quiet_NaN());
    out.sink_elmore_ps[0] = 0.0;
    for (std::size_t k = 1; k < pins.size(); ++k) {
        if (pin_key[k] < 0) continue;
        const auto f = std::lower_bound(nodes.begin(), nodes.end(), pin_key[k]);
        if (f == nodes.end() || *f != pin_key[k]) continue;
        const int i = static_cast<int>(f - nodes.begin());
        if (par[i] != -2) out.sink_elmore_ps[k] = el[i];
    }
    out.ok = true;
    return out;
}

inline DrtSplitResult drtSplitElmore(const RouteRcTree &tree,
                                     const std::vector<DrtGuidePin> &pins,
                                     int cut, const DrtGuideRc &rc,
                                     double bond_r_ohm, double bond_c_ff,
                                     int hbt_L, int trunk_h_L, int trunk_v_L,
                                     bool incremental = false) {
    static const int mode = [] {
        const char *e = std::getenv("MYGR_M2_SPLIT_CHECK");
        return e ? std::atoi(e) : 0;  // 1: compare, 2: reference only
    }();
    if (mode == 2)
        return drtSplitElmoreRef(tree, pins, cut, rc, bond_r_ohm, bond_c_ff, hbt_L, trunk_h_L, trunk_v_L, incremental);
    DrtSplitResult flat = drtSplitElmoreFlat(tree, pins, cut, rc, bond_r_ohm, bond_c_ff, hbt_L, trunk_h_L,
                                             trunk_v_L, incremental);
    if (mode == 1) {
        static std::atomic<long long> calls{0}, bad{0};
        const DrtSplitResult ref = drtSplitElmoreRef(tree, pins, cut, rc, bond_r_ohm, bond_c_ff, hbt_L,
                                                     trunk_h_L, trunk_v_L, incremental);
        bool same = ref.ok == flat.ok && ref.sink_elmore_ps.size() == flat.sink_elmore_ps.size() &&
                    std::memcmp(&ref.trunk_um, &flat.trunk_um, sizeof(double)) == 0;
        for (std::size_t k = 0; same && k < ref.sink_elmore_ps.size(); ++k)
            same = std::memcmp(&ref.sink_elmore_ps[k], &flat.sink_elmore_ps[k], sizeof(double)) == 0;
        const long long n = ++calls, b = bad += same ? 0 : 1;
        if (!same || (n & (n - 1)) == 0)
            std::printf("    [m2-split-check] calls=%lld mismatches=%lld\n", n, b);
    }
    return flat;
}

}  // namespace f3dgr::timing
