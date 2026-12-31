#pragma once

// Timing-driven Joint PALA price data (v1 TODO T3.3).  The timing owner
// fills this table before routing (imported-phase sink weights); the PALA
// segment scorer reads it.  Plain data so abstract_route.hpp can include it
// before the timing owner exists.
//
// Per solve, the seed tree is rooted at the driver pin and every node n gets
// W(n): sum of downstream sink weights (ps of loss per ps of Elmore),
// Cdown(n): estimated downstream capacitance (fF) and Q(n): upstream sum of
// R * W (ohm), with estimated per-die RC for the not yet assigned edges.
// A wire run of length l on layer k inside the edge u -> d, `before` um
// below u and `after` um above d, is priced with the linearized RC gradient
// of Gradient-Guided RC Weighting (03 Eq.22-26) plus the driver load term:
//   P = 1e-3 * [ W(d) * r_k * l * (Cdown(d) + c_est * after + c_k * l / 2)
//                + c_k * l * (Q(u) + r_est * W(d) * before) ]
//       + Reff_Wtot * c_k * l                                   (ps of loss)
// A via cut of resistance R_v at a bend or a seed node is priced
// 1e-3 * R_v * W * Cdown at that point.  Units: ohm * fF = 1e-3 ps.  The
// search adds gamma * P to the regularized scalar after exact TOF.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <queue>
#include <string>
#include <utility>
#include <unordered_map>
#include <vector>
#include "route_rc_tree.hpp"

namespace f3dgr::td {

// A finite change of the calibrated complete endpoint loss, in ps.  The
// physical publisher supplies both finalized whole-net geometries; resources
// and signed HBT site costs remain its responsibility. An unavailable model
// is explicit and never means zero timing cost.
struct PhysicalEndpointComparison {
    double loss_delta_ps = std::numeric_limits<double>::quiet_NaN();
    std::string reason = "unavailable";
    bool valid() const { return std::isfinite(loss_delta_ps); }
};

struct PalaNetWeights {
    bool active = false;
    // Pins as (die, x, y) GCells; driver first.
    std::array<int, 3> driver{-1, -1, -1};
    std::vector<std::array<int, 3>> sinks;
    std::vector<int> sink_terminal;    // problem terminal of each sink
    std::vector<double> sink_weight;   // ps of loss per ps of Elmore
    std::vector<double> sink_cap_ff;   // pin (or merged upper-side) load
    double reff_wtot = 0.0;            // ps of loss per fF of net load
    double q_root = 0.0;               // ohm, R * W above the driver pin
    // T7.1: planar segments only on the die's lowest-R layer per direction
    // (vertical drops at the pins), so the guide leaves DRT no lower-layer
    // links between sinks.
    bool trunk_only = false;
    // Other access GCells of each pin (pin 0 = driver, then the sinks);
    // a seed node on any of them is an exact match.
    std::vector<std::vector<std::array<int, 3>>> alternates;
};

struct PalaTimingConfig {
    bool enabled = false;
    double gamma = 0.1;                // regularized cost per ps of loss
    std::vector<double> layer_r;       // route layer, ohm / um
    std::vector<double> layer_c;       // route layer, fF / um
    std::vector<double> via_r;         // route layer l: cut l -> l + 1, ohm
    std::vector<double> via_c;         // effective landing capacitance, fF
    std::vector<int> layer_die;        // route layer
    std::array<double, 2> die_r_est{2.0, 2.0};
    std::array<double, 2> die_c_est{0.09, 0.09};
    double hbt_r = 3.0;
    double hbt_c = 0.6;
    std::vector<double> x_um, y_um;    // GCell centers
    std::vector<PalaNetWeights> nets;  // db net order
    // Route-bound refresh (set by the timing owner): refreshes `nets` from
    // the current PALA route and returns the db nets to re-solve.
    std::function<std::vector<int>()> route_refresh;
    std::function<void()> refresh_prices;
    // Serial publication gate. Call validate on a complete published batch
    // (original db net IDs), then finish after the existing route/resource
    // transaction commits or restores its before-image. Never on workers.
    std::function<bool()> reference_prepare;
    std::function<std::vector<int>(const std::vector<int>&)> reference_unmodelled;
    // overflow_delta is the complete aggregate after-minus-before TOF.
    std::function<bool(const std::vector<int>&, double overflow_delta,
                       double non_timing_delta_um)> reference_validate;
    std::function<void(bool)> reference_finish;
    // Physical Maze guard (CP6): change of weighted RC delay (ps of loss) of
    // a db net between two route images; accept-rule allowances.
    std::function<double(int, const std::vector<std::pair<int, int>> &,
                         const std::vector<std::pair<int, int>> &)>
        maze_delta_loss;
    std::function<double(int, const std::vector<std::pair<int,int>>&, bool)> route_loss_ps;
    // Serial only. Final route-layer IDX pairs include every optional HBT;
    // the owner adds fixed pin-access extras and all real pin loads. This is
    // independent of the frozen weighted-RC scorer above: replace its timing
    // term when comparing complete candidates, rather than adding both.
    std::function<PhysicalEndpointComparison(int,
        const std::vector<std::pair<int,int>>&,
        const std::vector<std::pair<int,int>>&)> physical_endpoint_delta;
    // Frozen dL/dR,dL/dC at the replaced physical connection. Evaluated once
    // per search; new paths are still rescored on complete RC after-images.
    std::function<std::array<double, 2>(int, int, int)> maze_rc_price;
    // Complete bridge boundary model; sources/sinks may reroot either retained
    // component. The old scalar RC price remains for other search contracts.
    std::function<timing::RcReconnectModel(int, int, int,
        const std::vector<int>&, const std::vector<int>&)> maze_reconnect_model;
    std::function<timing::RcReconnectModel(int,int,int,int,int,int)> pala_connection_model;
    using ConnectionQuery = std::function<timing::RcReconnectModel(int,int,int,int,int)>;
    std::function<ConnectionQuery(int)> prepare_pala_connections;
    double maze_kappa_ps = 100.0;  // allowed loss per unit of TOF gained
    double maze_theta_ps = 1.0;    // allowed loss without TOF gain
    mutable std::atomic<long long> maze_checked{0};
    mutable std::atomic<long long> maze_rejected{0};
    mutable std::atomic<long long> maze_rejected_tof_gain{0};
    mutable std::atomic<long long> maze_unbuilt{0};
    mutable std::atomic<long long> reconnect_modelled{0}, reconnect_unmodelled{0};
    mutable std::atomic<long long> reconnect_searches{0}, reconnect_labels{0};
    mutable std::atomic<long long> pala_route_boundaries{0};
    // Telemetry.
    mutable std::atomic<long long> solves{0};
    mutable std::atomic<long long> priced_solves{0};
    mutable std::atomic<long long> matched_pins{0};
    mutable std::atomic<long long> unmatched_pins{0};
    mutable std::atomic<long long> unmatched_distance{0};
};

// Reference RC depends on physical geometry, not serialization order or
// duplicate/reversed route-pair records. Journaled but unchanged nets must
// not be treated as candidate RC replacements (some incumbent trees may be
// unmodelled, which must only reject an actual change to those nets).
inline std::vector<std::pair<int, int>> timingGeometry(
    std::vector<std::pair<int, int>> pairs) {
    for (auto& p : pairs) if (p.first > p.second) std::swap(p.first, p.second);
    pairs.erase(std::remove_if(pairs.begin(), pairs.end(),
                              [](const auto& p) { return p.first == p.second; }), pairs.end());
    std::sort(pairs.begin(), pairs.end());
    pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
    return pairs;
}

// Same exchange rule as the existing Maze timing guard, using the complete
// finite reference loss instead of a frozen weighted RC delta. Resource
// legality and route quality remain prerequisites in the publishing caller.
inline bool referenceTimingAccept(double before_loss, double after_loss,
                                  double overflow_delta, double kappa, double theta) {
    return std::isfinite(before_loss) && std::isfinite(after_loss) &&
           std::isfinite(overflow_delta) && std::isfinite(kappa) && std::isfinite(theta) &&
           kappa >= 0.0 && theta >= 0.0 &&
           after_loss - before_loss <= kappa * std::max(0.0, -overflow_delta) + theta;
}

inline PalaTimingConfig &palaTiming() {
    static PalaTimingConfig config;
    return config;
}

// Driver-rooted timing view of one seed tree.
struct PalaTreeTiming {
    bool active = false;
    int net = -1;
    std::vector<int> up;               // timing parent, -1 at the driver
    std::vector<double> w, cdown, q;
    double reff_wtot = 0.0;
    std::map<std::array<int,5>,timing::RcReconnectModel> connection_cache;
};

inline double palaEdgeLengthUm(const PalaTimingConfig &cfg, int x0, int y0,
                               int x1, int y1) {
    if (x0 < 0 || x1 < 0 || y0 < 0 || y1 < 0 ||
        x0 >= (int)cfg.x_um.size() || x1 >= (int)cfg.x_um.size() ||
        y0 >= (int)cfg.y_um.size() || y1 >= (int)cfg.y_um.size())
        return 0.0;
    return std::fabs(cfg.x_um[x0] - cfg.x_um[x1]) +
           std::fabs(cfg.y_um[y0] - cfg.y_um[y1]);
}

// MYGR_PALA_MULTI_TIMING=1 (default off = unchanged): price subnets of a split db net (subnets>1) with the parent's tc / sink weights.
inline bool palaMultiTiming() {
    static const bool v = [] { const char* e = std::getenv("MYGR_PALA_MULTI_TIMING"); return e != nullptr && std::atoi(e) != 0; }();
    return v;
}

inline int palaDie(int die) { return die == 1 ? 1 : 0; }

// Nodes need die, x, y, is_pin; edges need a, b, fixed_hbt.
template <class Nodes, class Edges>
inline bool buildPalaTreeTiming(const PalaTimingConfig &cfg, int net,
                                const Nodes &nodes, const Edges &edges,
                                PalaTreeTiming &out, bool exact_only = false) {
    out.active = false;
    out.net = net;
    out.connection_cache.clear();
    if (!cfg.enabled || net < 0 || net >= (int)cfg.nets.size()) return false;
    const PalaNetWeights &weights = cfg.nets[net];
    if (!weights.active || nodes.empty()) return false;
    cfg.solves.fetch_add(1, std::memory_order_relaxed);
    const int n = (int)nodes.size();
    auto key = [](int die, int x, int y) {
        return (static_cast<std::int64_t>(die & 3) << 42) |
               (static_cast<std::int64_t>(x & 0x1fffff) << 21) |
               static_cast<std::int64_t>(y & 0x1fffff);
    };
    std::unordered_map<std::int64_t, int> at;
    at.reserve(n * 2);
    for (int v = 0; v < n; ++v) {
        const auto k = key(nodes[v].die, nodes[v].x, nodes[v].y);
        auto it = at.find(k);
        if (it == at.end() || (!nodes[it->second].is_pin && nodes[v].is_pin))
            at[k] = v;
    }
    auto locate = [&](const std::array<int, 3> &pin, int index) {
        auto it = at.find(key(pin[0], pin[1], pin[2]));
        if (it == at.end() && index < (int)weights.alternates.size())
            for (const auto &alt : weights.alternates[index]) {
                it = at.find(key(alt[0], alt[1], alt[2]));
                if (it != at.end()) break;
            }
        if (it != at.end()) {
            cfg.matched_pins.fetch_add(1, std::memory_order_relaxed);
            return it->second;
        }
        if (exact_only) return -1;  // MYGR_PALA_MULTI_TIMING: sink of another subnet of this db net, skip
        int best = -1, best_d = 0;
        for (int v = 0; v < n; ++v) {
            if (nodes[v].die != pin[0]) continue;
            const int d = std::abs(nodes[v].x - pin[1]) +
                          std::abs(nodes[v].y - pin[2]);
            if (best < 0 || d < best_d) best = v, best_d = d;
        }
        cfg.unmatched_pins.fetch_add(1, std::memory_order_relaxed);
        if (best >= 0)
            cfg.unmatched_distance.fetch_add(best_d,
                                             std::memory_order_relaxed);
        return best;
    };
    const int root = locate(weights.driver, 0);
    if (root < 0) return false;
    std::vector<double> sink_w(n, 0.0), sink_c(n, 0.0);
    for (std::size_t s = 0; s < weights.sinks.size(); ++s) {
        const int v = locate(weights.sinks[s], (int)s + 1);
        if (v < 0) continue;
        sink_w[v] += weights.sink_weight[s];
        sink_c[v] += weights.sink_cap_ff[s];
    }
    std::vector<std::vector<std::pair<int, int>>> adj(n);
    for (int e = 0; e < (int)edges.size(); ++e) {
        const int a = edges[e].a, b = edges[e].b;
        if (a < 0 || b < 0 || a >= n || b >= n) return false;
        adj[a].push_back({b, e});
        adj[b].push_back({a, e});
    }
    out.up.assign(n, -2);
    std::vector<int> up_edge(n, -1), order;
    order.reserve(n);
    out.up[root] = -1;
    order.push_back(root);
    for (std::size_t i = 0; i < order.size(); ++i) {
        const int v = order[i];
        for (const auto &[o, e] : adj[v]) {
            if (out.up[o] != -2) continue;
            out.up[o] = v;
            up_edge[o] = e;
            order.push_back(o);
        }
    }
    if ((int)order.size() != n) return false;
    std::vector<double> edge_r(n, 0.0), edge_c(n, 0.0);
    for (int v = 0; v < n; ++v) {
        if (up_edge[v] < 0) continue;
        if (edges[up_edge[v]].fixed_hbt) {
            edge_r[v] = cfg.hbt_r;
            edge_c[v] = cfg.hbt_c;
            continue;
        }
        const int u = out.up[v];
        const double len = palaEdgeLengthUm(cfg, nodes[u].x, nodes[u].y,
                                            nodes[v].x, nodes[v].y);
        const int die = palaDie(nodes[v].die);
        edge_r[v] = cfg.die_r_est[die] * len;
        edge_c[v] = cfg.die_c_est[die] * len;
    }
    out.w.assign(n, 0.0);
    out.cdown.assign(n, 0.0);
    out.q.assign(n, 0.0);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const int v = *it;
        out.w[v] += sink_w[v];
        out.cdown[v] += sink_c[v];
        if (out.up[v] >= 0) {
            out.w[out.up[v]] += out.w[v];
            out.cdown[out.up[v]] += out.cdown[v] + edge_c[v];
        }
    }
    for (const int v : order)
        out.q[v] = out.up[v] < 0 ? weights.q_root
                                 : out.q[out.up[v]] + edge_r[v] * out.w[v];
    out.reff_wtot = weights.reff_wtot;
    out.active = out.w[root] > 0.0 || out.reff_wtot > 0.0;
    // Prepare once before the intra-net worker team starts. Pattern workers
    // share this view, so their edge scorer must never insert into the map.
    if (out.active && cfg.pala_connection_model) {
        const auto prepared=cfg.prepare_pala_connections ? cfg.prepare_pala_connections(net) : PalaTimingConfig::ConnectionQuery{};
        for (const auto& edge:edges) {
            const auto& a=nodes[edge.a];const auto& b=nodes[edge.b];
            if (edge.fixed_hbt || a.die!=b.die || (a.x!=b.x && a.y!=b.y)) continue;
            const std::array<int,5> key{a.die,a.x,a.y,b.x,b.y};
            if (out.connection_cache.count(key)) continue;
            auto model=prepared ? prepared(a.die,a.x,a.y,b.x,b.y) : cfg.pala_connection_model(net,a.die,a.x,a.y,b.x,b.y);
            out.connection_cache.emplace(key,model);
            std::swap(model.first,model.second);model.first_is_upstream=!model.first_is_upstream;
            out.connection_cache.emplace(std::array<int,5>{b.die,b.x,b.y,a.x,a.y},std::move(model));
        }
    }
    if (out.active)
        cfg.priced_solves.fetch_add(1, std::memory_order_relaxed);
    return out.active;
}

// T7.1: regularized-cost penalty per planar segment of a trunk-only net off
// its trunk layer (large against wire / via terms, below exact TOF).
inline constexpr double kTrunkOffLayerCost = 1000.0;

// T7.1: keep only the lowest-R layer (then lowest C) of a same-direction
// layer domain.
inline void palaTrunkDomain(const PalaTimingConfig &cfg,
                            std::vector<int> &domain) {
    int best = -1;
    for (int layer : domain) {
        if (layer < 0 || layer >= (int)cfg.layer_r.size()) continue;
        if (best < 0 || cfg.layer_r[layer] < cfg.layer_r[best] ||
            (cfg.layer_r[layer] == cfg.layer_r[best] &&
             cfg.layer_c[layer] < cfg.layer_c[best]))
            best = layer;
    }
    if (best >= 0) domain.assign(1, best);
}

// Orientation and run positions of one candidate geometry of the tree edge
// a - b; points run from `first_node` to the other end.
struct PalaEdgeTiming {
    bool active = false;
    int down = -1;          // downstream node of the edge
    int upper = -1;         // upstream node
    int die = 0;
    bool forward = true;    // points run upstream -> downstream
    double total_um = 0.0;
    std::vector<double> prefix;  // distance from points[0] to points[i]
    bool physical_boundary = false;
    double weight = 0.0, cap_ff = 0.0, upstream_ps_per_ff = 0.0;
};

template <class Points>
inline void palaEdgeTiming(const PalaTimingConfig &cfg,
                           const PalaTreeTiming &tree, int a, int b,
                           int first_node, int die, const Points &points,
                           PalaEdgeTiming &out) {
    out.active = false;
    out.physical_boundary = false;
    if (!tree.active || a < 0 || b < 0 || a >= (int)tree.up.size() ||
        b >= (int)tree.up.size() || points.size() < 2)
        return;
    out.down = tree.up[b] == a ? b : a;
    out.upper = out.down == b ? a : b;
    if (tree.up[out.down] != out.upper) return;
    out.forward = first_node == out.upper;
    out.die = palaDie(die);
    out.prefix.assign(points.size(), 0.0);
    for (std::size_t i = 1; i < points.size(); ++i)
        out.prefix[i] = out.prefix[i - 1] +
                        palaEdgeLengthUm(cfg, points[i - 1].x,
                                         points[i - 1].y, points[i].x,
                                         points[i].y);
    out.total_um = out.prefix.back();
    if (cfg.pala_connection_model && tree.net>=0) {
        const std::array<int,5> key{die,points.front().x,points.front().y,points.back().x,points.back().y};
        const auto found=tree.connection_cache.find(key);
        if (found!=tree.connection_cache.end() && found->second.valid &&
            found->second.first_is_upstream==out.forward) {
            const auto& model=found->second;
            const auto& upstream=model.first_is_upstream?model.first.front():model.second.front();
            out.physical_boundary=true;out.weight=model.downstream_weight;
            out.cap_ff=model.downstream_cap_ff;out.upstream_ps_per_ff=upstream.cap_ps_per_ff;
            cfg.pala_route_boundaries.fetch_add(1,std::memory_order_relaxed);
        }
    }
    out.active = true;
}

// Price (ps of loss) of segment points[i] -> points[i + 1] on route layer k.
inline double palaSegmentPricePs(const PalaTimingConfig &cfg,
                                 const PalaTreeTiming &tree,
                                 const PalaEdgeTiming &edge, std::size_t i,
                                 int layer) {
    if (!edge.active || layer < 0 || layer >= (int)cfg.layer_r.size() ||
        i + 1 >= edge.prefix.size())
        return 0.0;
    const double len = edge.prefix[i + 1] - edge.prefix[i];
    if (!(len > 0.0)) return 0.0;
    const double before =
        edge.forward ? edge.prefix[i] : edge.total_um - edge.prefix[i + 1];
    const double after =
        edge.forward ? edge.total_um - edge.prefix[i + 1] : edge.prefix[i];
    const double r = cfg.layer_r[layer], c = cfg.layer_c[layer];
    if (edge.physical_boundary) {
        const double cd=edge.cap_ff+cfg.die_c_est[edge.die]*after;
        const double q=edge.upstream_ps_per_ff+1e-3*cfg.die_r_est[edge.die]*edge.weight*before;
        return 1e-3*edge.weight*r*len*(cd+c*len/2.0)+c*len*q;
    }
    const double w = tree.w[edge.down];
    const double cd = tree.cdown[edge.down] + cfg.die_c_est[edge.die] * after;
    const double q = tree.q[edge.upper] + cfg.die_r_est[edge.die] * w * before;
    return 1e-3 * (w * r * len * (cd + c * len / 2.0) + c * len * q) +
           tree.reff_wtot * c * len;
}

// Ordered pi chain at bend points[i]. The layer arguments follow the
// scaffold direction; edge.forward converts that to electrical direction.
// Different cuts need not have proportional R/C, so their internal Elmore
// term cannot in general be collapsed to R_sum*C_sum/2.
inline double palaBendViaStackPricePs(const PalaTimingConfig &cfg,
                                    const PalaTreeTiming &tree,
                                    const PalaEdgeTiming &edge, std::size_t i,
                                    int from_layer, int to_layer) {
    const int lo = std::min(from_layer, to_layer);
    const int hi = std::max(from_layer, to_layer);
    if (!edge.active || lo < 0 || hi > (int)cfg.via_r.size() || hi == lo ||
        i >= edge.prefix.size())
        return 0.0;
    double r = 0.0, c = 0.0;
    for (int lower = lo; lower < hi; ++lower) {
        r += cfg.via_r[lower];
        if (lower < int(cfg.via_c.size())) c += cfg.via_c[lower];
    }
    const int start = edge.forward ? from_layer : to_layer;
    const int end = edge.forward ? to_layer : from_layer;
    const int step = start < end ? 1 : -1;
    double suffix_c = c, self = 0.0;
    for (int layer = start; layer != end; layer += step) {
        const int lower = step > 0 ? layer : layer - 1;
        const double cut_c = lower < int(cfg.via_c.size())
            ? cfg.via_c[lower] : 0.0;
        suffix_c -= cut_c;
        self += cfg.via_r[lower] * (suffix_c + cut_c / 2.0);
    }
    const double after =
        edge.forward ? edge.total_um - edge.prefix[i] : edge.prefix[i];
    const double before = edge.total_um - after;
    if (edge.physical_boundary) {
        const double cd=edge.cap_ff+cfg.die_c_est[edge.die]*after;
        const double q=edge.upstream_ps_per_ff+1e-3*cfg.die_r_est[edge.die]*edge.weight*before;
        return 1e-3*edge.weight*(r*cd+self)+c*q;
    }
    const double w = tree.w[edge.down];
    const double cd = tree.cdown[edge.down] + cfg.die_c_est[edge.die] * after;
    const double q = tree.q[edge.upper] + cfg.die_r_est[edge.die] * w * before;
    return 1e-3 * (r * w * cd + c * q + w * self) +
           tree.reff_wtot * c;
}

// Single-cut callers use the same ordered-chain formula.
inline double palaBendViaPricePs(const PalaTimingConfig &cfg,
                                const PalaTreeTiming &tree,
                                const PalaEdgeTiming &edge, std::size_t i,
                                int lower) {
    return palaBendViaStackPricePs(cfg, tree, edge, i, lower, lower + 1);
}

// Price of the via stack lo..hi at seed node v.
inline double palaNodeStackPricePs(const PalaTimingConfig &cfg,
                                   const PalaTreeTiming &tree, int v, int lo,
                                   int hi) {
    if (!tree.active || v < 0 || v >= (int)tree.w.size()) return 0.0;
    double r = 0.0, c = 0.0;
    for (int l = std::max(0, lo); l < hi && l < (int)cfg.via_r.size(); ++l) {
        r += cfg.via_r[l];
        if (l < int(cfg.via_c.size())) c += cfg.via_c[l];
    }
    return 1e-3 * (r * tree.w[v] * (tree.cdown[v] + c / 2.0) + c * tree.q[v]) +
           tree.reff_wtot * c;
}

}  // namespace f3dgr::td
