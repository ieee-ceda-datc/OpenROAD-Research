#pragma once

// Timing data exchanged between the OpenROAD adapter and the F3DGR core
// (v1 TODO T1.1 / T1.6).  Plain data only: the core stays free of ODB and
// OpenSTA types.  Units: picoseconds, femtofarads, ohms.
//
// A snapshot is one reference-STA view of the design: every timing pin with
// its reference slack, every propagated arc with its reference delay, and the
// mapping from adapter nets / terminals (embedded::Problem order) to pins.
// The imported snapshot is taken before routing with the flow's placement
// parasitics; route-bound snapshots come back from the reference callback
// after the route's own RC networks were injected.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "fast_timer.hpp"

namespace f3dgr::timing {

// Keep the producer of driver TNS and the initial-tree ranker on one policy.
// CoreFlow uses 1000 * driver WNS + driver TNS; WNS-only is an explicit ablation.
inline std::string initialCriticalityRankMode() {
    const char* value = std::getenv("MYGR_TC_RANK");
    const std::string mode = value ? value : "wnstns";
    if (mode != "wns" && mode != "wnstns" && mode != "wnstns_cone")
        throw std::invalid_argument("MYGR_TC_RANK must be wns, wnstns or wnstns_cone");
    return mode;
}

struct NetTimingMap {
    // Snapshot pin of each embedded::Net terminal (-1 when the terminal has
    // no timing vertex, e.g. an unconstrained port).
    std::vector<int> terminal_pin;
    // Terminal index of the driver (-1 when none) and the driver's load in
    // the reference parasitics (wire + pin capacitance).
    int driver_terminal = -1;
    double reference_load_ff = 0.0;
    bool clock = false;
};

// Initial-tree electrical inputs in embedded::Problem net / terminal order.
// This view needs only the imported STA snapshot, before route resources or
// pin-GCell mappings exist. Boundary terminals are still present; the logical
// 3D tree builder resolves the real driver and accounts for the HBT itself.
struct InitialNetTiming {
    std::vector<double> cap_ff;
    std::vector<double> sink_weight;
    std::vector<char> mapped;
    int driver_terminal = -1;
    double driver_slack_ps = kTimingInf;
    // CoreFlow Sec. 3.1 tns(n): total negative slack on the driver pin over the
    // worst path of every violating endpoint through it (ps, <= 0). Filled by
    // default (wnstns); wnstns_cone counts distinct violating fanout endpoints.
    // The explicit wns ablation does not request TNS.
    double driver_tns_ps = 0.0;
    bool driver_tns_valid = false;
    // Driver pin lies on the WNS endpoint's argmax chain (MYGR_TC_RANK=wnstns*, dump/counters only).
    bool driver_on_worst_path = false;
    double driver_load_price = 0.0;
    // Optional initial-tree model of the complete logical source. Mandatory
    // HBT partners keep this only on their real source, with both sides'
    // downstream slew price accumulated once in that source's slew units.
    std::vector<ceff::DriverArc> driver_arcs;
    double driver_slew_price = 0.0;
    bool driver_ceff = false;
    // First failed initial-model check; pin indices address snapshot.pins.
    // Reporting only: no decision reads these fields.
    std::string driver_ceff_status = "not_requested";
    int driver_ceff_failure_pin = -1;
    std::string driver_ceff_detail;
    bool valid = false;
    bool clock = false;
};

struct TimingSnapshot {
    bool valid = false;
    long long revision = 0;
    // "placement_estimate" (imported) or "route_injected" (route-bound).
    std::string source;
    std::string corner;
    double period_ps = 0.0;
    std::vector<TimingPin> pins;
    std::vector<TimingArc> arcs;
    std::vector<double> arc_reference_delay_ps;
    // Liberty input capacitance of each pin (load pins), fF.
    std::vector<double> pin_cap_ff;
    // Indexed like embedded::Problem::nets.
    std::vector<NetTimingMap> nets;
    // Slew thresholds (fractions) and derate of the default Liberty library;
    // the evaluator's dmp_ceff_elmore measures load slews between them.
    double slew_lower = 0.3;
    double slew_upper = 0.7;
    double slew_derate = 1.0;
    // Reference summary (same STA run).
    double wns_ps = 0.0;
    double tns_ps = 0.0;
    int setup_violations = 0;
    double hold_wns_ps = 0.0;
    int hold_violations = 0;
    // Wire RC per routing level (index = level - 1, metal1 = 0) from the
    // flow's set_layer_rc (setRC.tcl), and effective cut RC between level
    // l+1 and l+2 at index l (estimator override or LEF fallback).
    std::vector<double> layer_r_ohm_per_um;
    std::vector<double> layer_c_ff_per_um;
    std::vector<double> via_r_ohm;
    // Effective via/landing capacitance, fF; empty for legacy profiles.
    std::vector<double> via_c_ff;
    // Coverage.
    int endpoints = 0;
    int constrained_endpoints = 0;
    int unmapped_terminals = 0;
    int skipped_clock_arcs = 0;
    double export_seconds = 0.0;
    double sta_seconds = 0.0;
    // Explicit model identity. A passive snapshot must be paired with whole
    // logical RC delay/load updates; its values cannot calibrate split cells.
    bool passive_hbt = false;
};

// One net's RC network to inject into the reference STA.  Node 0 is the
// driver terminal's node.  Each node may carry a terminal index of the
// embedded::Net (the reference STA connects that pin there).
struct RcNetwork {
    int net = -1;
    std::vector<double> node_cap_ff;
    std::vector<int> node_terminal;
    struct Resistor {
        int a = -1;
        int b = -1;
        double ohm = 0.0;
    };
    std::vector<Resistor> resistors;
    // Optional cross-side pin identity for a passive logical net. Empty means
    // every terminal belongs to `net` (the original per-net convention). When
    // present it parallels node_terminal; internal nodes carry -1 in both.
    // `net` always identifies the side containing the actual source.
    std::vector<int> node_terminal_net;
};

// Keeps only the arcs `timer` kept when it was built from `snap` (cycle /
// startpoint drops), in the same order, so snapshot and timer arc indices
// agree.  A dropped arc never shares (from, to) with a kept one: both drop
// rules remove every arc into the affected pin.
inline void keepTimerArcs(const FastTimer &timer, TimingSnapshot &snap) {
    if (timer.arcCount() == static_cast<int>(snap.arcs.size())) return;
    std::vector<TimingArc> kept;
    std::vector<double> kept_delay;
    kept.reserve(timer.arcCount());
    kept_delay.reserve(timer.arcCount());
    int t = 0;
    for (int a = 0; a < static_cast<int>(snap.arcs.size()) && t < timer.arcCount(); ++a) {
        const TimingArc &arc = snap.arcs[a];
        if (arc.from == timer.arc(t).from && arc.to == timer.arc(t).to) {
            kept.push_back(arc);
            kept_delay.push_back(snap.arc_reference_delay_ps[a]);
            t++;
        }
    }
    snap.arcs = std::move(kept);
    snap.arc_reference_delay_ps = std::move(kept_delay);
}

// Endpoint objective of the reference snapshot, with the same TNS hinge (or
// its U6 expectation) and WNS log-sum-exp used by FastTimer. No graph rebuild or approximate RC weights.
inline double referenceSetupLossPs(const TimingSnapshot& snapshot,
                                   const TimingLossConfig& config) {
    const double tau = config.wns_temperature_ps > 0 ? config.wns_temperature_ps : 1.0;
    const double period = config.period_ps > 0 ? config.period_ps : 1.0;
    double loss = 0.0, largest = -kTimingInf, partition = 0.0;
    for (const auto& pin : snapshot.pins) {
        if (!pin.endpoint || !std::isfinite(pin.ref_slack_ps)) continue;
        if (config.tns_sigma_ps > 0.0) {
            double slope = 0.0;
            loss += expectedHinge(-pin.ref_slack_ps - config.slack_offset_ps,
                                  config.tns_sigma_ps, &slope);
        } else {
            loss += std::max(0.0, -pin.ref_slack_ps);
        }
        largest = std::max(largest, -pin.ref_slack_ps / tau);
    }
    if (std::isfinite(largest)) {
        for (const auto& pin : snapshot.pins)
            if (pin.endpoint && std::isfinite(pin.ref_slack_ps))
                partition += std::exp(-pin.ref_slack_ps / tau - largest);
        loss += config.wns_weight * tau * (largest + std::log(partition));
    }
    return loss / period;
}

// OpenSTA exports single-precision aggregate delays before conversion to ps.
// Compare at that precision, rather than requiring sub-ULP agreement of TNS
// after a long incremental add/remove sequence. Larger mismatches still fail.
inline bool referenceTimingRestored(double old_wns, double old_tns,
                                    double new_wns, double new_tns) {
    auto equal = [](double a, double b) {
        const double tolerance = std::max(1e-2, 8.0 * std::numeric_limits<float>::epsilon() *
                                                   std::max(std::fabs(a), std::fabs(b)));
        return std::isfinite(a) && std::isfinite(b) && std::fabs(a - b) <= tolerance;
    };
    return equal(old_wns, new_wns) && equal(old_tns, new_tns);
}

// Injects the networks (replacing the nets' existing parasitics), updates
// timing and fills a route-bound snapshot.  Returns false when the reference
// STA is unavailable; the caller then stays in congestion-only mode.
using ReferenceTimingCallback =
    std::function<bool(const std::vector<RcNetwork> &networks,
                       TimingSnapshot &snapshot)>;


// CoreFlow Sec. 3.1 per-pin tns: for every endpoint with negative reference
// slack, take its worst path (argmax-arrival fanin chain under the reference
// arc delays, ps) and add the endpoint slack (ps, < 0) to every pin on it.
// Pin wns is TimingPin::ref_slack_ps. Returns {} when the snapshot lacks the
// per-arc reference delays. Pure function; no statics.
inline std::vector<double> worstPathNegativeSlackTotals(const TimingSnapshot& snap) {
    const int n = static_cast<int>(snap.pins.size());
    const int m = static_cast<int>(snap.arcs.size());
    if (snap.arc_reference_delay_ps.size() != snap.arcs.size()) return {};
    std::vector<int> indegree(n, 0), pred(n, -1), order;
    std::vector<std::vector<int>> fanout(n);
    for (int a = 0; a < m; ++a) {
        const auto& arc = snap.arcs[a];
        if (arc.from < 0 || arc.from >= n || arc.to < 0 || arc.to >= n) continue;
        if (snap.pins[arc.to].startpoint) continue;  // incoming arcs ignored
        fanout[arc.from].push_back(a);
        ++indegree[arc.to];
    }
    std::vector<double> arrival(n, -kTimingInf);
    for (int v = 0; v < n; ++v) {
        if (snap.pins[v].startpoint) arrival[v] = snap.pins[v].start_arrival_ps;
        if (indegree[v] == 0) order.push_back(v);
    }
    for (std::size_t head = 0; head < order.size(); ++head) {
        const int u = order[head];
        for (int a : fanout[u]) {
            const int v = snap.arcs[a].to;
            const double candidate = arrival[u] + snap.arc_reference_delay_ps[a];
            if (candidate > arrival[v]) { arrival[v] = candidate; pred[v] = a; }
            if (--indegree[v] == 0) order.push_back(v);
        }
    }
    std::vector<double> total(n, 0.0);
    for (int e = 0; e < n; ++e) {
        const auto& pin = snap.pins[e];
        if (!pin.endpoint || !std::isfinite(pin.ref_slack_ps) || pin.ref_slack_ps >= 0.0) continue;
        int v = e;
        for (int step = 0; step <= n; ++step) {
            total[v] += pin.ref_slack_ps;
            if (pred[v] < 0) break;
            v = snap.arcs[pred[v]].from;
        }
    }
    return total;
}

// Shared graph prep for the cone / worst-path views: topological order over the
// same graph as worstPathNegativeSlackTotals (startpoint incoming arcs ignored),
// plus the argmax-arrival predecessor arc of every pin. Empty order on missing delays.
struct TimingOrder {
    std::vector<int> order, pred;
    std::vector<std::vector<int>> fanout;  // arc indices
};
inline TimingOrder timingOrder(const TimingSnapshot& snap) {
    TimingOrder t;
    const int n = static_cast<int>(snap.pins.size());
    const int m = static_cast<int>(snap.arcs.size());
    if (snap.arc_reference_delay_ps.size() != snap.arcs.size()) return t;
    std::vector<int> indegree(n, 0);
    t.pred.assign(n, -1);
    t.fanout.assign(n, {});
    for (int a = 0; a < m; ++a) {
        const auto& arc = snap.arcs[a];
        if (arc.from < 0 || arc.from >= n || arc.to < 0 || arc.to >= n) continue;
        if (snap.pins[arc.to].startpoint) continue;
        t.fanout[arc.from].push_back(a);
        ++indegree[arc.to];
    }
    std::vector<double> arrival(n, -kTimingInf);
    for (int v = 0; v < n; ++v) {
        if (snap.pins[v].startpoint) arrival[v] = snap.pins[v].start_arrival_ps;
        if (indegree[v] == 0) t.order.push_back(v);
    }
    for (std::size_t head = 0; head < t.order.size(); ++head) {
        const int u = t.order[head];
        for (int a : t.fanout[u]) {
            const int v = snap.arcs[a].to;
            const double candidate = arrival[u] + snap.arc_reference_delay_ps[a];
            if (candidate > arrival[v]) { arrival[v] = candidate; t.pred[v] = a; }
            if (--indegree[v] == 0) t.order.push_back(v);
        }
    }
    return t;
}

// MYGR_TC_RANK=wnstns_cone. CoreFlow Sec. 3.1: "the TNS of a pin is the total of the
// negative slack values on the pin", one slack value per timing path through it. The
// paper's slack report lists one slack per violating endpoint path, with no path
// multiplicity. So pin tns = sum of the slack (ps, < 0) of every DISTINCT violating
// endpoint in the pin's fanout cone (each endpoint once, however many paths reach it).
// Exact union via 64-endpoint bitmask chunks, one reverse-topological pass per chunk.
inline std::vector<double> coneNegativeSlackTotals(const TimingSnapshot& snap) {
    const int n = static_cast<int>(snap.pins.size());
    const TimingOrder t = timingOrder(snap);
    if (t.order.empty() && n > 0) return {};
    std::vector<int> ends;
    for (int e = 0; e < n; ++e) {
        const auto& pin = snap.pins[e];
        if (pin.endpoint && std::isfinite(pin.ref_slack_ps) && pin.ref_slack_ps < 0.0) ends.push_back(e);
    }
    std::vector<double> total(n, 0.0);
    std::vector<unsigned long long> mask(n);
    for (std::size_t base = 0; base < ends.size(); base += 64) {
        const std::size_t count = std::min<std::size_t>(64, ends.size() - base);
        std::fill(mask.begin(), mask.end(), 0ULL);
        for (std::size_t k = 0; k < count; ++k) mask[ends[base + k]] |= 1ULL << k;
        for (std::size_t i = t.order.size(); i-- > 0;) {
            const int u = t.order[i];
            for (int a : t.fanout[u]) mask[u] |= mask[snap.arcs[a].to];
        }
        for (int v = 0; v < n; ++v) {
            unsigned long long b = mask[v];
            while (b) {
                const int k = __builtin_ctzll(b);
                b &= b - 1;
                total[v] += snap.pins[ends[base + k]].ref_slack_ps;
            }
        }
    }
    return total;
}

// 1 for every pin on the argmax-arrival chain of the worst-slack endpoint
// (the design's WNS path); empty when the snapshot lacks arc delays.
inline std::vector<char> worstPathPins(const TimingSnapshot& snap) {
    const int n = static_cast<int>(snap.pins.size());
    const TimingOrder t = timingOrder(snap);
    if (t.order.empty() && n > 0) return {};
    int worst = -1;
    for (int e = 0; e < n; ++e) {
        const auto& pin = snap.pins[e];
        if (pin.endpoint && std::isfinite(pin.ref_slack_ps) &&
            (worst < 0 || pin.ref_slack_ps < snap.pins[worst].ref_slack_ps)) worst = e;
    }
    std::vector<char> on(n, 0);
    for (int v = worst, step = 0; v >= 0 && step <= n; ++step) {
        on[v] = 1;
        if (t.pred[v] < 0) break;
        v = snap.arcs[t.pred[v]].from;
    }
    return on;
}

}  // namespace f3dgr::timing
