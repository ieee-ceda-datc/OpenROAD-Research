#pragma once

// MYGR_LAYER_PLAN=1 (default off): congestion-aware layer planning, paper 02 (Layer-Aware Timing-Driven GR, ISCAS 2026)
// Sec. III-A, Eq. (5)-(7).  Decision unit: one critical db net -> one layer-level range L (a contiguous union of the
// Lower/Intermediate/Upper thirds of every die's metal stack).  Planar segments of that net may only use layers whose level
// is in L (the existing PALA / segment-domain search is unchanged; only its legal-layer domain shrinks, see
// abstract_route.hpp v2_edge_layer_domains).  Vias stay free, so pin access is untouched.
//   GainTiming(N,L) = (Dbase(N) - D(N,L)) / Dbase(N)                         Eq. (5), dimensionless
//   CostCong(N,L)   = Demand(N,L) / Capacity(L)                              Eq. (6), GCell-edge tracks / GCell-edge tracks
//     Demand = HPWL in GCell edges (one track per edge), Capacity(L) = sum over the layers of L of the router's own
//     capacity_cpu[IDX(l,x,y)] over the whole grid (same unit: tracks x GCell edges).  No free constant.
//   Benefit         = sum_i GainTiming(N_i,L_i) - alpha * CostCong(N_i,L_i)   Eq. (7); alpha = 1: both terms are unitless
//     fractions (delay saved, capacity share consumed), so equal weight is the only scale-free choice (paper gives no value).
//   D(N,L) = 1e-3*[ r*c*len^2/2 + r*len*Cload + Rvia(L)*(Cload + c*len) ]  ps; r (ohm/um), c (fF/um) = mean over layers of L,
//   len = HPWL (um), Cload = sum sink pin caps (fF), Rvia(L) = via-stack ohm from layer 0 to the first die-0 layer of L.
//   Dbase = D(N, Lower) (the paper's "reference delay on the lower layers").
// Greedy as in the paper: critical nets sorted by criticality kappa = sum sink_weight (ps loss / ps Elmore) descending, each takes
// argmax_L [Gain - alpha*Cong] given the running demand map, which is then updated.  Chosen L = all levels means "unconstrained".
// Env: MYGR_LAYER_PLAN_TOPN (fraction of active nets planned, default 0.2), MYGR_LAYER_PLAN_ALPHA (default 1.0),
// Plan is built once (std::call_once) from the initial sink weights; the paper's re-planning in Sec. III-D is not done here.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <mutex>
#include <numeric>
#include <cstdio>
#include <string>
#include <vector>
#include "td_pala.hpp"

namespace f3dgr::td {

inline bool layerPlanEnabled() {
    static const bool v = [] { const char* e = std::getenv("MYGR_LAYER_PLAN"); return e && std::atoi(e) != 0; }();
    return v;
}

struct LayerPlan {
    std::vector<signed char> lo, hi;       // per db net, level range; lo<0 = no constraint
    std::vector<signed char> level;        // per route layer, 0..2 (-1 = unusable)
    bool built_ok = false;
    std::atomic<long long> planned{0}, constrained{0}, domains_filtered{0}, layers_removed{0}, domains_fallback{0};
    std::array<std::atomic<long long>, 64> hist{};  // chosen-option layer histogram of planned segment domains
    std::once_flag once;
};

inline LayerPlan& layerPlan() { static LayerPlan p; return p; }

inline double layerPlanEnv(const char* name, double def) {
    const char* e = std::getenv(name);
    return (e && *e) ? std::atof(e) : def;
}

inline void buildLayerPlan(const PalaTimingConfig& cfg, const float* cap, const int* offset) {
    LayerPlan& plan = layerPlan();
    const int L = (int)cfg.layer_r.size();
    plan.level.assign(L, -1);
    for (int d = 0; d < 2; ++d) {
        std::vector<int> ls;
        for (int l = 0; l < L; ++l) if (cfg.layer_die[l] == d && cfg.layer_r[l] > 0.0) ls.push_back(l);
        for (int i = 0; i < (int)ls.size(); ++i) plan.level[ls[i]] = (signed char)(3 * i / (int)ls.size());
    }
    plan.lo.assign(cfg.nets.size(), -1);
    plan.hi.assign(cfg.nets.size(), -1);
    // candidate ranges: contiguous unions of the three levels
    const int ranges[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}};
    double r_mean[6], c_mean[6], rvia[6];
    double nlay[3] = {0, 0, 0};
    for (int l = 0; l < L; ++l) if (plan.level[l] >= 0) nlay[(int)plan.level[l]] += 1.0;
    for (int k = 0; k < 6; ++k) {
        double rs = 0, cs = 0; int n = 0, first0 = -1;
        for (int l = 0; l < L; ++l) {
            const int lv = plan.level[l];
            if (lv < ranges[k][0] || lv > ranges[k][1]) continue;
            rs += cfg.layer_r[l]; cs += cfg.layer_c[l]; ++n;
            if (cfg.layer_die[l] == 0 && first0 < 0) first0 = l;
        }
        r_mean[k] = n ? rs / n : 0.0; c_mean[k] = n ? cs / n : 0.0;
        rvia[k] = 0.0;
        for (int l = 0; l < first0 && l < (int)cfg.via_r.size(); ++l) rvia[k] += cfg.via_r[l];
    }
    const double alpha = layerPlanEnv("MYGR_LAYER_PLAN_ALPHA", 1.0);
    const double topn = layerPlanEnv("MYGR_LAYER_PLAN_TOPN", 0.2);
    if (cfg.x_um.empty() || cfg.y_um.empty() || cap == nullptr || offset == nullptr) return;
    // Capacity per level: sum of the router's wire capacity over all edges of the layers in the level (tracks x GCell edges).
    double level_cap[3] = {0, 0, 0};
    for (int l = 0; l < L; ++l)
        if (plan.level[l] >= 0)
            for (int i = offset[l]; i < offset[l + 1]; ++i) level_cap[(int)plan.level[l]] += std::max(0.0f, cap[i]);
    plan.built_ok = true;
    std::vector<int> order;
    std::vector<double> kappa(cfg.nets.size(), 0.0);
    for (int n = 0; n < (int)cfg.nets.size(); ++n) {
        const PalaNetWeights& w = cfg.nets[n];
        if (!w.active || w.sinks.empty()) continue;
        for (double s : w.sink_weight) kappa[n] += s;
        order.push_back(n);
    }
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return kappa[a] > kappa[b]; });
    const int take = std::min<int>((int)order.size(), (int)std::ceil(topn * order.size()));
    double acc[3] = {0, 0, 0};  // planned GCell edges per level
    for (int i = 0; i < take; ++i) {
        const int n = order[i];
        const PalaNetWeights& w = cfg.nets[n];
        std::vector<std::array<int, 3>> pins{w.driver};
        pins.insert(pins.end(), w.sinks.begin(), w.sinks.end());
        int x0 = 1 << 30, x1 = -1, y0 = 1 << 30, y1 = -1;
        for (const auto& p : pins) {
            if (p[1] < 0 || p[2] < 0 || p[1] >= (int)cfg.x_um.size() || p[2] >= (int)cfg.y_um.size()) continue;
            x0 = std::min(x0, p[1]); x1 = std::max(x1, p[1]); y0 = std::min(y0, p[2]); y1 = std::max(y1, p[2]);
        }
        if (x1 < 0) continue;
        const double len = std::fabs(cfg.x_um[x1] - cfg.x_um[x0]) + std::fabs(cfg.y_um[y1] - cfg.y_um[y0]);  // um (delay)
        const double len_edges = (double)((x1 - x0) + (y1 - y0));                                          // GCell edges (demand)
        double cload = 0.0;
        for (double c : w.sink_cap_ff) cload += c;
        auto delay = [&](int k) {
            return 1e-3 * (r_mean[k] * c_mean[k] * len * len * 0.5 + r_mean[k] * len * cload +
                           rvia[k] * (cload + c_mean[k] * len));
        };
        const double dbase = delay(0);
        if (!(dbase > 0.0) || !(len > 0.0)) continue;
        int best = 5; double best_b = -1e300;
        for (int k = 0; k < 6; ++k) {
            double demand_cap = 0.0, a = 0.0;
            for (int lv = ranges[k][0]; lv <= ranges[k][1]; ++lv) { demand_cap += level_cap[lv]; a += acc[lv]; }
            if (!(demand_cap > 0.0)) continue;
            const double gain = (dbase - delay(k)) / dbase;
            const double cong = (a + len_edges) / demand_cap;
            const double b = gain - alpha * cong;
            if (b > best_b) { best_b = b; best = k; }
        }
        const int span = ranges[best][1] - ranges[best][0] + 1;
        for (int lv = ranges[best][0]; lv <= ranges[best][1]; ++lv) acc[lv] += len_edges / span;
        plan.planned.fetch_add(1, std::memory_order_relaxed);
        if (best != 5) {
            plan.lo[n] = (signed char)ranges[best][0];
            plan.hi[n] = (signed char)ranges[best][1];
            plan.constrained.fetch_add(1, std::memory_order_relaxed);
        }
    }
}

// Splits `domain` (route layers) into the net's planned range `in` and the rest `out`.  Returns false (no constraint) when the net
// is not planned or `in` would be empty.  The caller scores `in` first and falls back to `out` only if `in` has no feasible
// option, so the plan never removes the last feasible layer (price/preference, not a filter).
inline bool splitLayerPlan(const PalaTimingConfig& cfg, int db_net, const std::vector<int>& domain, const float* cap,
                           const int* offset, std::vector<int>& in, std::vector<int>& out) {
    if (!layerPlanEnabled() || !cfg.enabled || db_net < 0 || cfg.layer_r.empty()) return false;
    LayerPlan& plan = layerPlan();
    std::call_once(plan.once, [&] { buildLayerPlan(cfg, cap, offset); });
    if (!plan.built_ok) return false;
    if (db_net >= (int)plan.lo.size() || plan.lo[db_net] < 0) return false;
    in.clear(); out.clear();
    for (int l : domain) {
        if (l >= 0 && l < (int)plan.level.size() && plan.level[l] >= plan.lo[db_net] && plan.level[l] <= plan.hi[db_net])
            in.push_back(l);
        else
            out.push_back(l);
    }
    if (in.empty()) { plan.domains_fallback.fetch_add(1, std::memory_order_relaxed); in.swap(out); out.clear(); return false; }
    return true;
}

template <class Options>
inline void layerPlanHist(const Options& opts) {
    LayerPlan& plan = layerPlan();
    for (const auto& o : opts)
        if (o.layer >= 0 && o.layer < 64) plan.hist[o.layer].fetch_add(1, std::memory_order_relaxed);
}

// MECH line, one per stage (stdout).  layer_hist = chosen-option count per route layer (index:count, nonzero only).
inline void printLayerPlanMech(const char* stage) {
    if (!layerPlanEnabled()) return;
    const LayerPlan& lp = layerPlan();
    std::string h;
    for (int l = 0; l < 64; ++l) {
        const long long v = lp.hist[l].load();
        if (v) h += (h.empty() ? "" : ",") + std::to_string(l) + ":" + std::to_string(v);
    }
    printf("    [layer-plan] stage=%s planned=%lld constrained=%lld domains_filtered=%lld domains_fallback=%lld layers_removed=%lld layer_hist=%s\n",
           stage, lp.planned.load(), lp.constrained.load(), lp.domains_filtered.load(), lp.domains_fallback.load(),
           lp.layers_removed.load(), h.empty() ? "-" : h.c_str());
    fflush(stdout);
}

}  // namespace f3dgr::td
