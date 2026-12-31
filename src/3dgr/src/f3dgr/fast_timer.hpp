#pragma once

// Fast setup-timing graph for timing-driven routing (v1 TODO T1.3 / T2.2 /
// T2.4).  Pins are vertices, arcs are cell or net arcs with one merged
// (max rise/fall) delay.  Arrival times propagate forward from startpoints
// whose arrival is fixed (register clock pins, input ports); required times
// propagate backward from endpoint boundaries.  Calibration follows
// Calibration-Based Differentiable Timing Optimization (ISPD'24, Alg. 1,
// Eqn. 2-3): per-arc corrections make every pin slack equal the reference
// STA slack at the calibration point without moving arrival times.  The loss
// gradient is propagated endpoint -> arc in reverse topological order with
// hard-max fanin selection (ties split evenly).
//
// The timer owns no routing state.  The caller sets each arc's uncalibrated
// "fast" delay (net arcs: route Elmore; cell arcs: reference delay plus load
// slope times load change) and the timer keeps calibrated delay =
// fast + delta.  A trial (beginTrial / rollbackTrial / commitTrial) journals
// every changed value so a candidate can be evaluated exactly and undone.
//
// Units: picoseconds.  Unconstrained pins carry +inf slack and never enter
// the loss.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "ceff_driver_table.hpp"
#include "topological_bit_queue.hpp"

namespace f3dgr::timing {

constexpr double kTimingInf = std::numeric_limits<double>::infinity();

enum class ArcKind : unsigned char { Cell, Net };

struct TimingPin {
    std::string name;
    // Arrival fixed to start_arrival_ps; incoming arcs are ignored.
    bool startpoint = false;
    // Timing-check pin or output port: required time is a boundary.
    bool endpoint = false;
    double start_arrival_ps = 0.0;
    // Reference (setup) slack at the snapshot; +inf when unconstrained.
    double ref_slack_ps = kTimingInf;
    // Reference slew (max over rise / fall) at the snapshot, ps.
    double ref_slew_ps = 0.0;
    // Thresholds of that slew's transition in this pin's Liberty library.
    // Reported/table slew = threshold crossing interval / derate.
    double slew_lower = 0.3;
    double slew_upper = 0.7;
    double slew_derate = 1.0;
};

struct TimingArc {
    int from = -1;
    int to = -1;
    ArcKind kind = ArcKind::Cell;
    // Net arc: index of the routed net and of the sink within that net.
    // Cell arc: index of the net driven by `to` (load sensitivity) or -1.
    int net = -1;
    int sink = -1;
    // Cell arc: d delay / d load capacitance in ps/fF (driver R_eff).
    double load_slope_ps_per_ff = 0.0;
    // Cell arc: d delay / d input slew (ps/ps) at the reference input slew
    // and load, from the Liberty table (model G, V2_MATH_MODELS.md).
    double slew_slope = 0.0;
    // Cell arc: d output slew / d load capacitance (ps/fF) at the reference
    // point, from the Liberty output-slew table (model G.2, rho_d).
    double out_slew_load_slope_ps_per_ff = 0.0;
    // Optional raw NLDM curves at each real transition's own input slew.
    // Keep them on the arc so keepTimerArcs preserves their identity. These
    // are independent of the screened reference delay / graph slew above.
    std::vector<ceff::DriverTable> ceff_drivers;
};

struct CalibrationSlackAudit {
    int finite_reference=0,paired=0,missing_fast=0,unconstrained=0,endpoints=0;
    double mae_ps=0,p95_ps=0,max_error_ps=0;
    double paired_ref_tns_ps=0,paired_fast_tns_ps=0;
    double paired_ref_wns_ps=0,paired_fast_wns_ps=0;
};

struct TimingLossConfig {
    // Normalization (clock period, ps).  Must be positive.
    double period_ps = 1000.0;
    // WNS weight relative to TNS and the log-sum-exp temperature (ps).
    double wns_weight = 1.0;
    double wns_temperature_ps = 50.0;
    // Positive enables an anchored LSE arrival view for BOTH forward loss
    // and reverse derivatives. Hard STA summaries remain unchanged.
    double fanin_temperature_ps = 0.0;
    // U6 (V2_MATH_MODELS U.17 C): official slack = s + mu + xi, xi ~ N(0,
    // sigma^2).  Positive sigma replaces the TNS hinge by its expectation
    // sigma*(phi(z) + z*Phi(z)), z = (violation - mu)/sigma, whose endpoint
    // price is Phi(z) instead of 1[violation > 0].
    double tns_sigma_ps = 0.0;
    double slack_offset_ps = 0.0;
};

// Expected hinge E[max(0, x + xi)], xi ~ N(0, sigma^2), and its derivative.
inline double expectedHinge(double x, double sigma, double *slope) {
    const double z = x / sigma;
    const double cdf = 0.5 * std::erfc(-z / std::sqrt(2.0));
    const double pdf = std::exp(-0.5 * z * z) / std::sqrt(2.0 * 3.14159265358979323846);
    *slope = cdf;
    return sigma * (pdf + z * cdf);
}

struct TimingBuildStats {
    int pins = 0;
    int arcs = 0;
    int dropped_into_startpoint = 0;
    int dropped_cycle = 0;
    int endpoints = 0;
    int constrained_endpoints = 0;
};

class FastTimer {
public:
    // Builds the graph.  Arcs into startpoints are dropped (their arrival is
    // fixed); arcs that close a combinational cycle are dropped and counted.
    TimingBuildStats build(std::vector<TimingPin> pins,
                           std::vector<TimingArc> arcs) {
        pins_ = std::move(pins);
        TimingBuildStats stats;
        stats.pins = static_cast<int>(pins_.size());
        const int n = stats.pins;
        std::vector<TimingArc> kept;
        kept.reserve(arcs.size());
        for (const TimingArc &arc : arcs) {
            if (arc.from < 0 || arc.from >= n || arc.to < 0 || arc.to >= n)
                continue;
            if (pins_[arc.to].startpoint) {
                stats.dropped_into_startpoint++;
                continue;
            }
            kept.push_back(arc);
        }
        // Kahn order; arcs left inside a cycle are removed.
        std::vector<int> indegree(n, 0);
        std::vector<std::vector<int>> out(n);
        for (int a = 0; a < static_cast<int>(kept.size()); ++a) {
            out[kept[a].from].push_back(a);
            indegree[kept[a].to]++;
        }
        topo_.clear();
        topo_.reserve(n);
        std::vector<int> stack;
        for (int v = 0; v < n; ++v)
            if (indegree[v] == 0) stack.push_back(v);
        std::vector<char> arc_live(kept.size(), 1);
        std::vector<char> placed(n, 0);
        while (true) {
            while (!stack.empty()) {
                const int v = stack.back();
                stack.pop_back();
                placed[v] = 1;
                topo_.push_back(v);
                for (int a : out[v])
                    if (--indegree[kept[a].to] == 0)
                        stack.push_back(kept[a].to);
            }
            if (static_cast<int>(topo_.size()) == n) break;
            // Break one cycle deterministically: drop the live incoming
            // arcs of the smallest unplaced pin.
            int victim = -1;
            for (int v = 0; v < n && victim < 0; ++v)
                if (!placed[v]) victim = v;
            for (int a = 0; a < static_cast<int>(kept.size()); ++a) {
                if (arc_live[a] && kept[a].to == victim &&
                    !placed[kept[a].from]) {
                    arc_live[a] = 0;
                    stats.dropped_cycle++;
                    indegree[victim]--;
                }
            }
            if (indegree[victim] == 0) stack.push_back(victim);
        }
        arcs_.clear();
        for (int a = 0; a < static_cast<int>(kept.size()); ++a)
            if (arc_live[a]) arcs_.push_back(kept[a]);
        stats.arcs = static_cast<int>(arcs_.size());
        topo_index_.assign(n, 0);
        for (int i = 0; i < n; ++i) topo_index_[topo_[i]] = i;
        // CSR fanin / fanout.
        fanin_begin_.assign(n + 1, 0);
        fanout_begin_.assign(n + 1, 0);
        for (const TimingArc &arc : arcs_) {
            fanin_begin_[arc.to + 1]++;
            fanout_begin_[arc.from + 1]++;
        }
        for (int v = 0; v < n; ++v) {
            fanin_begin_[v + 1] += fanin_begin_[v];
            fanout_begin_[v + 1] += fanout_begin_[v];
        }
        fanin_.assign(arcs_.size(), 0);
        fanout_.assign(arcs_.size(), 0);
        std::vector<int> fi(fanin_begin_.begin(), fanin_begin_.end() - 1);
        std::vector<int> fo(fanout_begin_.begin(), fanout_begin_.end() - 1);
        for (int a = 0; a < static_cast<int>(arcs_.size()); ++a) {
            fanin_[fi[arcs_[a].to]++] = a;
            fanout_[fo[arcs_[a].from]++] = a;
        }
        fast_delay_.assign(arcs_.size(), 0.0);
        delta_.assign(arcs_.size(), 0.0);
        arrival_.assign(n, -kTimingInf);
        required_.assign(n, kTimingInf);
        boundary_.assign(n, kTimingInf);
        endpoints_.clear();
        endpoint_required_cone_.clear();
        loss_blocks_valid_ = false;
        touchSlack();  // a new graph: no cached loss applies
        for (int v = 0; v < n; ++v) {
            if (pins_[v].endpoint) {
                endpoints_.push_back(v);
                stats.endpoints++;
                if (std::isfinite(pins_[v].ref_slack_ps))
                    stats.constrained_endpoints++;
            }
        }
        journaling_ = false;
        journal_.clear();
        calibrated_ = false;
        anchor_arrival_.clear();
        anchor_delay_.clear();
        smooth_anchor_tau_ = 0.0;
        stats_ = stats;
        return stats;
    }

    const TimingBuildStats &stats() const { return stats_; }
    int pinCount() const { return static_cast<int>(pins_.size()); }
    int arcCount() const { return static_cast<int>(arcs_.size()); }
    const TimingArc &arc(int a) const { return arcs_[a]; }
    const TimingPin &pin(int v) const { return pins_[v]; }

    // Required times with only the endpoints of keep_endpoint as boundaries: MYGR_GREPAIR_KEEP_DATA ranks nets on data paths, recovery ends removed.
    std::vector<double> requiredOver(const std::vector<char> &keep_endpoint) const {
        std::vector<double> req(pins_.size(), kTimingInf);
        for (auto it = topo_.rbegin(); it != topo_.rend(); ++it) {
            const int v = *it;
            double best = pins_[v].endpoint && keep_endpoint[v] ? boundary_[v] : kTimingInf;
            for (int k = fanout_begin_[v]; k < fanout_begin_[v + 1]; ++k) {
                const int a = fanout_[k];
                best = std::min(best, req[arcs_[a].to] - delay(a));
            }
            req[v] = best;
        }
        return req;
    }
    double fastDelay(int a) const { return fast_delay_[a]; }
    double delta(int a) const { return delta_[a]; }
    double delay(int a) const { return fast_delay_[a] + delta_[a]; }
    double arrival(int v) const { return arrival_[v]; }
    double required(int v) const { return required_[v]; }
    double slack(int v) const {
        if (!std::isfinite(required_[v]) || !std::isfinite(arrival_[v]))
            return kTimingInf;
        return required_[v] - arrival_[v];
    }

    // Compare the same pins and constrained endpoint subset. Missing fast
    // arrivals are coverage gaps, never zero-error calibration samples.
    CalibrationSlackAudit calibrationSlackAudit() const {
        CalibrationSlackAudit out;
        std::vector<double> errors;
        for(int v=0;v<pinCount();++v) {
            const double reference=pins_[v].ref_slack_ps;
            if(!std::isfinite(reference)) {++out.unconstrained;continue;}
            ++out.finite_reference;
            const double fast=slack(v);
            if(!std::isfinite(fast)) {++out.missing_fast;continue;}
            ++out.paired;const double error=std::fabs(fast-reference);
            errors.push_back(error);out.mae_ps+=error;
            out.max_error_ps=std::max(out.max_error_ps,error);
            if(pins_[v].endpoint) {
                ++out.endpoints;
                out.paired_ref_tns_ps+=std::min(0.0,reference);
                out.paired_fast_tns_ps+=std::min(0.0,fast);
                out.paired_ref_wns_ps=std::min(out.paired_ref_wns_ps,reference);
                out.paired_fast_wns_ps=std::min(out.paired_fast_wns_ps,fast);
            }
        }
        if(!errors.empty()) {
            out.mae_ps/=errors.size();
            const auto rank=static_cast<std::size_t>(std::ceil(.95*errors.size()))-1;
            std::nth_element(errors.begin(),errors.begin()+rank,errors.end());out.p95_ps=errors[rank];
        }
        return out;
    }

    // Sets the uncalibrated delay of every arc (no propagation).
    void setFastDelays(const std::vector<double> &delays) {
        fast_delay_ = delays;
        fast_delay_.resize(arcs_.size(), 0.0);
    }

    // Full forward / backward propagation with calibrated delays.
    void propagate() {
        for (int v : topo_) arrival_[v] = forwardValue(v);
        for (auto it = topo_.rbegin(); it != topo_.rend(); ++it)
            required_[*it] = backwardValue(*it);
        rebuildEndpointSummary();
    }

    // Eqn. 2-3 of the calibration paper.  Uses the current fast delays and
    // each pin's ref_slack_ps.  After this call (and propagate()) every pin
    // slack equals its reference slack; arcs touching an unconstrained pin
    // get zero correction.
    void calibrate() {
        std::fill(delta_.begin(), delta_.end(), 0.0);
        std::vector<double> aat(pins_.size(), -kTimingInf);
        for (int v : topo_) {
            if (pins_[v].startpoint) {
                aat[v] = pins_[v].start_arrival_ps;
                continue;
            }
            double best = -kTimingInf;
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                const int a = fanin_[k];
                best = std::max(best, aat[arcs_[a].from] + fast_delay_[a]);
            }
            aat[v] = best;
        }
        for (int a = 0; a < static_cast<int>(arcs_.size()); ++a) {
            const int j = arcs_[a].from;
            const int i = arcs_[a].to;
            const double sj = pins_[j].ref_slack_ps;
            const double si = pins_[i].ref_slack_ps;
            if (!std::isfinite(sj) || !std::isfinite(si) ||
                !std::isfinite(aat[i]) || !std::isfinite(aat[j]))
                continue;
            const double rat_i = aat[i] + si;
            delta_[a] = rat_i - fast_delay_[a] - aat[j] - std::max(sj, si);
        }
        for (int v = 0; v < static_cast<int>(pins_.size()); ++v) {
            boundary_[v] = kTimingInf;
            if (pins_[v].endpoint && std::isfinite(pins_[v].ref_slack_ps) &&
                std::isfinite(aat[v]))
                boundary_[v] = aat[v] + pins_[v].ref_slack_ps;
        }
        calibrated_ = true;
        propagate();
        anchor_arrival_ = arrival_;
        anchor_delay_.resize(arcs_.size());
        for (int a = 0; a < arcCount(); ++a) anchor_delay_[a] = delay(a);
        smooth_anchor_tau_ = 0.0;
    }
    bool calibrated() const { return calibrated_; }

    // Endpoint summary (constrained endpoints only).
    double wns() const {
        return endpoint_slacks_.empty() ? kTimingInf
                                        : *endpoint_slacks_.begin();
    }
    double tns() const { return tns_; }
    int violations() const { return violations_; }

    // ---- incremental update with trial journal ----
    void beginTrial() {
        journaling_ = true;
        journal_.clear();
        trial_version_ = slack_version_;
        trial_rebuilt_ = false;
        trial_tns_ = tns_;
        trial_violations_ = violations_;
    }
    // Changes the fast delay of the listed arcs and repairs arrival /
    // required / endpoint summary incrementally.
    void updateArcDelays(const std::vector<std::pair<int, double>> &changes) {
        updateArcDelaysImpl(changes, false);
    }
private:
    // During a counterfactual only endpoint loss is consumed. Required times
    // outside the descendants of constrained endpoints cannot affect that
    // loss. All public updates still repair the complete timing graph.
    void updateArcDelaysImpl(const std::vector<std::pair<int, double>> &changes,
                            bool endpoint_only) {
        std::vector<int> forward_seed;
        std::vector<int> backward_seed;
        for (const auto &[a, value] : changes) {
            if (a < 0 || a >= static_cast<int>(arcs_.size())) continue;
            if (fast_delay_[a] == value) continue;
            record(Field::FastDelay, a, fast_delay_[a]);
            fast_delay_[a] = value;
            forward_seed.push_back(arcs_[a].to);
            if (!endpoint_only || endpoint_required_cone_[arcs_[a].from])
                backward_seed.push_back(arcs_[a].from);
        }
        std::vector<int> touched_endpoints;
        // Both queue implementations process the exact same topological
        // order. No propagation, endpoint or journal work is omitted.
        const char* queue_flag = std::getenv("MYGR_FAST_TIMER_BIT_QUEUE");
        const bool bit_queue = queue_flag && std::atoi(queue_flag) != 0;
        // Forward: increasing topological index.
        auto forward = [&](auto& heap) {
            // R1.5c (runtime plan): stamped marks instead of an O(pins) assign per call.
            if (scratch_stamp_.size() != pins_.size()) { scratch_stamp_.assign(pins_.size(), 0); scratch_epoch_ = 0; }
            if (++scratch_epoch_ == 0) { scratch_stamp_.assign(pins_.size(), 0); scratch_epoch_ = 1; }
            const unsigned fwd_stamp = scratch_epoch_;
            std::vector<unsigned> &queued_stamp = scratch_stamp_;
            for (int v : forward_seed)
                if (queued_stamp[v] != fwd_stamp) {
                    queued_stamp[v] = fwd_stamp;
                    heap.push(topo_index_[v]);
                }
            while (!heap.empty()) {
                const int v = topo_[heap.top()];
                heap.pop();
                queued_stamp[v] = 0;
                const double value = forwardValue(v);
                if (sameValue(value, arrival_[v])) continue;
                record(Field::Arrival, v, arrival_[v]);
                arrival_[v] = value;
                if (pins_[v].endpoint) touched_endpoints.push_back(v);
                for (int k = fanout_begin_[v]; k < fanout_begin_[v + 1]; ++k) {
                    const int w = arcs_[fanout_[k]].to;
                    if (queued_stamp[w] != fwd_stamp) {
                        queued_stamp[w] = fwd_stamp;
                        heap.push(topo_index_[w]);
                    }
                }
            }
        };
        if (bit_queue) {
            topological_queue_.reset(pins_.size(), false);
            forward(topological_queue_);
        } else {
            std::priority_queue<int, std::vector<int>, std::greater<int>> heap;
            forward(heap);
        }
        // Backward: decreasing topological index.
        auto backward = [&](auto& heap) {
            if (++scratch_epoch_ == 0) { scratch_stamp_.assign(pins_.size(), 0); scratch_epoch_ = 1; }
            const unsigned bwd_stamp = scratch_epoch_;
            std::vector<unsigned> &queued_stamp = scratch_stamp_;
            for (int v : backward_seed)
                if (queued_stamp[v] != bwd_stamp) {
                    queued_stamp[v] = bwd_stamp;
                    heap.push(topo_index_[v]);
                }
            while (!heap.empty()) {
                const int v = topo_[heap.top()];
                heap.pop();
                queued_stamp[v] = 0;
                const double value = backwardValue(v);
                if (sameValue(value, required_[v])) continue;
                record(Field::Required, v, required_[v]);
                required_[v] = value;
                if (pins_[v].endpoint) touched_endpoints.push_back(v);
                for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                    const int u = arcs_[fanin_[k]].from;
                    if (endpoint_only && !endpoint_required_cone_[u]) continue;
                    if (queued_stamp[u] != bwd_stamp) {
                        queued_stamp[u] = bwd_stamp;
                        heap.push(topo_index_[u]);
                    }
                }
            }
        };
        if (bit_queue) {
            topological_queue_.reset(pins_.size(), true);
            backward(topological_queue_);
        } else {
            std::priority_queue<int> heap;
            backward(heap);
        }
        std::sort(touched_endpoints.begin(), touched_endpoints.end());
        touched_endpoints.erase(
            std::unique(touched_endpoints.begin(), touched_endpoints.end()),
            touched_endpoints.end());
        for (int v : touched_endpoints) refreshEndpoint(v);
    }
public:
    void rollbackTrial() {
        for (auto it = journal_.rbegin(); it != journal_.rend(); ++it) {
            switch (it->field) {
            case Field::FastDelay: fast_delay_[it->index] = it->old_value; break;
            case Field::Arrival: arrival_[it->index] = it->old_value; break;
            case Field::Required: required_[it->index] = it->old_value; break;
            case Field::EndpointSlack: {
                const int v = it->index;
                const double now = endpoint_slack_[v];
                if (std::isfinite(now))
                    endpoint_slacks_.erase(endpoint_slacks_.find(now));
                endpoint_slack_[v] = it->old_value;
                dirtyLossBlock(v);
                if (std::isfinite(it->old_value))
                    endpoint_slacks_.insert(it->old_value);
                break;
            }
            }
        }
        tns_ = trial_tns_;
        violations_ = trial_violations_;
        journal_.clear();
        journaling_ = false;
        // The journal restored every endpoint slack of the pre-trial state.
        if (trial_rebuilt_) touchSlack();
        else slack_version_ = trial_version_;
    }
    void commitTrial() {
        journal_.clear();
        journaling_ = false;
    }

    // Endpoint loss on the current incrementally maintained timing graph.
    // No backward sweep is needed for accepting a complete route batch.
    // Exact: the endpoints are visited in pin order as before, and a loss is
    // reused only for the same endpoint slack state (slack_version_) and the
    // same configuration.  The committed state's loss is shared by every
    // gate trial between two commits (runtime, todo problem 3).
    double loss(const TimingLossConfig& config) const {
        if (loss_cache_version_ == slack_version_ && sameLossConfig(loss_cache_config_, config))
            return loss_cache_;
        loss_cache_ = endpointLossBlocksEnabled() ? lossBlocked(config) : lossUncached(config);
        loss_cache_version_ = slack_version_;
        loss_cache_config_ = config;
        return loss_cache_;
    }
    double lossUncached(const TimingLossConfig& config) const {
        const double period = config.period_ps > 0.0 ? config.period_ps : 1.0;
        const double tau = config.wns_temperature_ps > 0.0
            ? config.wns_temperature_ps : 1.0;
        double result = 0.0, best = -kTimingInf, partition = 0.0;
        for (int v : endpoints_) {
            if (!std::isfinite(endpoint_slack_[v])) continue;
            const double violation = -endpoint_slack_[v];
            if (config.tns_sigma_ps > 0.0) {
                double slope = 0.0;
                result += expectedHinge(violation - config.slack_offset_ps,
                                        config.tns_sigma_ps, &slope) / period;
            } else result += std::max(0.0, violation) / period;
            best = std::max(best, violation / tau);
        }
        if (!std::isfinite(best)) return result;
        for (int v : endpoints_)
            if (std::isfinite(endpoint_slack_[v]))
                partition += std::exp(-endpoint_slack_[v] / tau - best);
        return result + config.wns_weight * tau * (best + std::log(partition)) / period;
    }

    // Compare two complete replacements of the same arc set in the current
    // calibrated context. Neither image becomes the timer's live state.
    double counterfactualLossDelta(
        const std::vector<std::pair<int, double>>& before,
        const std::vector<std::pair<int, double>>& after,
        const TimingLossConfig& config) {
        if (journaling_) throw std::logic_error("nested counterfactual timing trial");
        const bool endpoint_only = endpointCounterfactualEnabled();
        if (endpoint_only) prepareEndpointRequiredCone();
        beginTrial();
        try {
            updateArcDelaysImpl(before, endpoint_only);
            const double baseline = loss(config);
            updateArcDelaysImpl(after, endpoint_only);
            const double result = loss(config) - baseline;
            rollbackTrial();
            return result;
        } catch (...) {
            rollbackTrial();
            throw;
        }
    }

    // Cell arcs leaving the flagged pins, indexed as arcs_. The bridge drops timing checks only (F3dgrTimingBridge.cpp:343), so
    // regSetClr arcs RN->Q stay in the graph although STA does not time through them by default.
    std::vector<char> cellArcsFrom(const std::vector<char> &pin_flag) const {
        std::vector<char> out(arcs_.size(), 0);
        for (std::size_t a = 0; a < arcs_.size(); ++a) {
            const int from = arcs_[a].from;
            if (arcs_[a].kind == ArcKind::Cell && from >= 0 &&
                from < static_cast<int>(pin_flag.size()) && pin_flag[from])
                out[a] = 1;
        }
        return out;
    }

        // ---- loss and gradient ----
    // L = sum_e max(0, -s_e) / T + w * tau * log sum_e exp(-s_e / tau) / T
    // over constrained endpoints.  Fills dL/d(delay) for every arc (>= 0)
    // and returns L.
    // endpoint_mask (MYGR_STA_AFTER_L_DATA, default null = all endpoints, unchanged): loss, softmax and seeds run only over
    // constrained endpoints v with (*endpoint_mask)[v] == keep. Not supported with fanin_temperature_ps > 0 (caller checks).
    // blocked_arc (default null = every arc, unchanged): arcs with (*blocked_arc)[a] != 0 are not fan-ins of the walk. See cellArcsFrom.
    double backprop(const TimingLossConfig &config,
                    std::vector<double> &arc_grad,
                    const std::vector<char> *endpoint_mask = nullptr,
                    char keep = 1,
                    const std::vector<char> *blocked_arc = nullptr) const {
        if (config.fanin_temperature_ps > 0.0)
            return smoothBackprop(config, arc_grad);
        auto seeded = [&](int v) {
            return pins_[v].endpoint && (endpoint_mask == nullptr || (*endpoint_mask)[v] == keep);
        };
        const int n = static_cast<int>(pins_.size());
        std::vector<double> grad_arrival(n, 0.0);
        const double period = config.period_ps > 0.0 ? config.period_ps : 1.0;
        const double tau = config.wns_temperature_ps > 0.0
                               ? config.wns_temperature_ps : 1.0;
        double loss = 0.0;
        double max_neg = -kTimingInf;
        for (int v = 0; v < n; ++v) {
            if (!seeded(v)) continue;
            const double s = endpoint_slack_.empty() ? kTimingInf
                                                     : endpoint_slack_[v];
            if (std::isfinite(s)) max_neg = std::max(max_neg, -s / tau);
        }
        double partition = 0.0;
        if (std::isfinite(max_neg)) {
            for (int v = 0; v < n; ++v) {
                if (!seeded(v)) continue;
                const double s = endpoint_slack_[v];
                if (std::isfinite(s)) partition += std::exp(-s / tau - max_neg);
            }
        }
        for (int v = 0; v < n; ++v) {
            if (!seeded(v) || endpoint_slack_.empty()) continue;
            const double s = endpoint_slack_[v];
            if (!std::isfinite(s)) continue;
            double g = 0.0;  // dL/dAAT_v = -dL/ds_v
            if (config.tns_sigma_ps > 0.0) {
                double slope = 0.0;
                loss += expectedHinge(-s - config.slack_offset_ps,
                                      config.tns_sigma_ps, &slope) / period;
                g += slope / period;
            } else if (s < 0.0) {
                loss += -s / period;
                g += 1.0 / period;
            }
            if (config.wns_weight != 0.0 && partition > 0.0) {
                g += config.wns_weight *
                     std::exp(-s / tau - max_neg) / partition / period;
            }
            grad_arrival[v] += g;
        }
        if (config.wns_weight != 0.0 && partition > 0.0)
            loss += config.wns_weight * tau *
                    (max_neg + std::log(partition)) / period;
        arc_grad.assign(arcs_.size(), 0.0);
        for (auto it = topo_.rbegin(); it != topo_.rend(); ++it) {
            const int v = *it;
            const double g = grad_arrival[v];
            if (g == 0.0 || pins_[v].startpoint) continue;
            // Critical fanin(s): ties split evenly.
            double best = -kTimingInf;
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                const int a = fanin_[k];
                if (blocked_arc != nullptr && (*blocked_arc)[a]) continue;
                best = std::max(best, arrival_[arcs_[a].from] + delay(a));
            }
            if (!std::isfinite(best)) continue;
            int ties = 0;
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                const int a = fanin_[k];
                if (blocked_arc != nullptr && (*blocked_arc)[a]) continue;
                if (sameValue(arrival_[arcs_[a].from] + delay(a), best)) ties++;
            }
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                const int a = fanin_[k];
                if (blocked_arc != nullptr && (*blocked_arc)[a]) continue;
                if (!sameValue(arrival_[arcs_[a].from] + delay(a), best))
                    continue;
                const double share = g / ties;
                arc_grad[a] += share;
                grad_arrival[arcs_[a].from] += share;
            }
        }
        return loss;
    }

private:
    // Node-wise anchors remove accumulated LSE bias at the calibration
    // route. They are fixed through candidate trials, including rollbacks.
    // Re-anchoring at a perturbed point would cancel the derivative being
    // evaluated. This view owns no second routing state.
    double smoothBackprop(const TimingLossConfig& config,
                          std::vector<double>& arc_grad) const {
        const int n = pinCount();
        const double tau = config.fanin_temperature_ps;
        if (!calibrated_ || !std::isfinite(tau) || tau <= 0.0)
            throw std::logic_error("smooth timing requires a calibrated graph and finite temperature");
        if (smooth_anchor_tau_ != tau) {
            smooth_bias_.assign(n, 0.0);
            for (int v : topo_) {
                if (pins_[v].startpoint || !std::isfinite(anchor_arrival_[v])) continue;
                double best = -kTimingInf;
                for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                    const int a = fanin_[k];
                    best = std::max(best, anchor_arrival_[arcs_[a].from] + anchor_delay_[a]);
                }
                if (!std::isfinite(best)) continue;
                double sum = 0.0;
                for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                    const int a = fanin_[k];
                    sum += std::exp((anchor_arrival_[arcs_[a].from] + anchor_delay_[a] - best) / tau);
                }
                smooth_bias_[v] = anchor_arrival_[v] - best - tau * std::log(sum);
            }
            smooth_anchor_tau_ = tau;
        }
        std::vector<double> aat(n, -kTimingInf), probability(arcs_.size(), 0.0);
        for (int v : topo_) {
            if (pins_[v].startpoint) { aat[v] = pins_[v].start_arrival_ps; continue; }
            double best = -kTimingInf;
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                const int a = fanin_[k];
                best = std::max(best, aat[arcs_[a].from] + delay(a));
            }
            if (!std::isfinite(best)) continue;
            double sum = 0.0;
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                const int a = fanin_[k];
                probability[a] = std::exp((aat[arcs_[a].from] + delay(a) - best) / tau);
                sum += probability[a];
            }
            aat[v] = best + tau * std::log(sum) + smooth_bias_[v];
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k)
                probability[fanin_[k]] /= sum;
        }
        const double period = config.period_ps > 0.0 ? config.period_ps : 1.0;
        const double endpoint_tau = config.wns_temperature_ps > 0.0
                                        ? config.wns_temperature_ps : 1.0;
        std::vector<double> gradient(n, 0.0);
        double loss = 0.0, best = -kTimingInf, partition = 0.0;
        for (int v = 0; v < n; ++v)
            if (pins_[v].endpoint && std::isfinite(boundary_[v]) && std::isfinite(aat[v]))
                best = std::max(best, (aat[v] - boundary_[v]) / endpoint_tau);
        if (std::isfinite(best))
            for (int v = 0; v < n; ++v)
                if (pins_[v].endpoint && std::isfinite(boundary_[v]) && std::isfinite(aat[v]))
                    partition += std::exp((aat[v] - boundary_[v]) / endpoint_tau - best);
        for (int v = 0; v < n; ++v) {
            if (!pins_[v].endpoint || !std::isfinite(boundary_[v]) || !std::isfinite(aat[v])) continue;
            const double violation = aat[v] - boundary_[v];
            if (config.tns_sigma_ps > 0.0) {
                double slope = 0.0;
                loss += expectedHinge(violation - config.slack_offset_ps,
                                      config.tns_sigma_ps, &slope) / period;
                gradient[v] += slope / period;
            } else if (violation > 0.0) { loss += violation / period; gradient[v] += 1.0 / period; }
            if (partition > 0.0)
                gradient[v] += config.wns_weight *
                    std::exp(violation / endpoint_tau - best) / partition / period;
        }
        if (partition > 0.0)
            loss += config.wns_weight * endpoint_tau * (best + std::log(partition)) / period;
        arc_grad.assign(arcs_.size(), 0.0);
        for (auto it = topo_.rbegin(); it != topo_.rend(); ++it) {
            const int v = *it;
            for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
                const int a = fanin_[k];
                const double g = gradient[v] * probability[a];
                arc_grad[a] += g; gradient[arcs_[a].from] += g;
            }
        }
        return loss;
    }

    enum class Field : unsigned char { FastDelay, Arrival, Required, EndpointSlack };
    struct JournalEntry {
        Field field;
        int index;
        double old_value;
    };

    static bool sameValue(double a, double b) {
        if (a == b) return true;
        if (!std::isfinite(a) || !std::isfinite(b)) return false;
        return std::fabs(a - b) <= 1e-9 * std::max(1.0, std::fabs(a));
    }

    double forwardValue(int v) const {
        if (pins_[v].startpoint) return pins_[v].start_arrival_ps;
        double best = -kTimingInf;
        for (int k = fanin_begin_[v]; k < fanin_begin_[v + 1]; ++k) {
            const int a = fanin_[k];
            best = std::max(best, arrival_[arcs_[a].from] + delay(a));
        }
        return best;
    }
    double backwardValue(int v) const {
        double best = boundary_[v];
        for (int k = fanout_begin_[v]; k < fanout_begin_[v + 1]; ++k) {
            const int a = fanout_[k];
            best = std::min(best, required_[arcs_[a].to] - delay(a));
        }
        return best;
    }
    static bool endpointCounterfactualEnabled() {
        static const bool enabled = [] {
            const char* value = std::getenv("MYGR_COUNTERFACTUAL_ENDPOINT_CONE");
            return value && std::atoi(value) != 0;
        }();
        return enabled;
    }
    void prepareEndpointRequiredCone() {
        if (endpoint_required_cone_.size() == pins_.size()) return;
        endpoint_required_cone_.assign(pins_.size(), 0);
        // An endpoint can have outgoing arcs (e.g. a recovery timing view).
        // Keep its entire descendant cone, not merely terminal endpoints.
        // This cone is forward-closed: every required-time dependency of a
        // retained vertex is retained too. The graph/ref-slack identities are
        // fixed by build(); calibration changes values but not this superset.
        for (int v : topo_) {
            bool retain = pins_[v].endpoint && std::isfinite(pins_[v].ref_slack_ps);
            for (int k = fanin_begin_[v]; !retain && k < fanin_begin_[v + 1]; ++k)
                retain = endpoint_required_cone_[arcs_[fanin_[k]].from];
            endpoint_required_cone_[v] = retain;
        }
    }
    void record(Field field, int index, double old_value) {
        if (journaling_) journal_.push_back({field, index, old_value});
    }
    double endpointSlackOf(int v) const {
        if (!pins_[v].endpoint || !std::isfinite(boundary_[v]))
            return kTimingInf;
        return slack(v);
    }
    static bool sameLossConfig(const TimingLossConfig &a, const TimingLossConfig &b) {
        return a.period_ps == b.period_ps && a.wns_weight == b.wns_weight &&
               a.wns_temperature_ps == b.wns_temperature_ps &&
               a.fanin_temperature_ps == b.fanin_temperature_ps &&
               a.tns_sigma_ps == b.tns_sigma_ps && a.slack_offset_ps == b.slack_offset_ps;
    }
    // A route trial usually changes a small fraction of the endpoints. Keep
    // the same hinge/LSE objective, recomputing only blocks whose slacks changed.
    // Full propagation or a configuration change rebuilds the block summaries.
    static bool endpointLossBlocksEnabled() {
        static const bool enabled=[] {
            const char* value=std::getenv("MYGR_FAST_ENDPOINT_LOSS_BLOCKS");
            return value && std::atoi(value)!=0;
        }();
        return enabled;
    }
    struct EndpointLossBlock {
        double hinge=0.0, best=-kTimingInf, partition=0.0;
        bool dirty=true;
    };
    static constexpr std::size_t kLossBlockSize=256;
    void dirtyLossBlock(int pin) {
        if (!loss_blocks_valid_) return;
        const int block=loss_block_of_pin_[pin];
        if (block>=0) loss_blocks_[block].dirty=true;
    }
    double lossBlocked(const TimingLossConfig& config) const {
        if (!loss_blocks_valid_ || !sameLossConfig(loss_blocks_config_,config)) {
            loss_blocks_.assign((endpoints_.size()+kLossBlockSize-1)/kLossBlockSize,{});
            loss_block_of_pin_.assign(pins_.size(),-1);
            for (std::size_t i=0;i<endpoints_.size();++i)
                loss_block_of_pin_[endpoints_[i]]=int(i/kLossBlockSize);
            loss_blocks_config_=config;
            loss_blocks_valid_=true;
        }
        const double period=config.period_ps>0.0?config.period_ps:1.0;
        const double tau=config.wns_temperature_ps>0.0?config.wns_temperature_ps:1.0;
        double result=0.0,best=-kTimingInf;
        for (std::size_t b=0;b<loss_blocks_.size();++b) {
            auto& block=loss_blocks_[b];
            if (block.dirty) {
                block={};
                const std::size_t begin=b*kLossBlockSize;
                const std::size_t end=std::min(endpoints_.size(),begin+kLossBlockSize);
                for (std::size_t i=begin;i<end;++i) {
                    const double slack=endpoint_slack_[endpoints_[i]];
                    if (!std::isfinite(slack)) continue;
                    const double violation=-slack;
                    if (config.tns_sigma_ps>0.0) {
                        double slope=0.0;
                        block.hinge+=expectedHinge(violation-config.slack_offset_ps,
                                                  config.tns_sigma_ps,&slope)/period;
                    } else block.hinge+=std::max(0.0,violation)/period;
                    block.best=std::max(block.best,violation/tau);
                }
                if (std::isfinite(block.best))
                    for (std::size_t i=begin;i<end;++i) {
                        const double slack=endpoint_slack_[endpoints_[i]];
                        if (std::isfinite(slack))
                            block.partition+=std::exp(-slack/tau-block.best);
                    }
                block.dirty=false;
            }
            result+=block.hinge;
            best=std::max(best,block.best);
        }
        if (!std::isfinite(best)) return result;
        double partition=0.0;
        for (const auto& block:loss_blocks_)
            if (std::isfinite(block.best))
                partition+=block.partition*std::exp(block.best-best);
        return result+config.wns_weight*tau*(best+std::log(partition))/period;
    }
    void touchSlack() { slack_version_ = ++version_counter_; }
    void rebuildEndpointSummary() {
        loss_blocks_valid_=false;
        touchSlack();
        if (journaling_) trial_rebuilt_ = true;
        endpoint_slack_.assign(pins_.size(), kTimingInf);
        endpoint_slacks_.clear();
        tns_ = 0.0;
        violations_ = 0;
        for (int v = 0; v < static_cast<int>(pins_.size()); ++v) {
            const double s = endpointSlackOf(v);
            endpoint_slack_[v] = s;
            if (!std::isfinite(s)) continue;
            endpoint_slacks_.insert(s);
            if (s < 0.0) {
                tns_ += s;
                violations_++;
            }
        }
    }
    void refreshEndpoint(int v) {
        const double old_value = endpoint_slack_[v];
        const double value = endpointSlackOf(v);
        if (old_value == value) return;
        touchSlack();
        record(Field::EndpointSlack, v, old_value);
        if (std::isfinite(old_value)) {
            endpoint_slacks_.erase(endpoint_slacks_.find(old_value));
            if (old_value < 0.0) {
                tns_ -= old_value;
                violations_--;
            }
        }
        endpoint_slack_[v] = value;
        dirtyLossBlock(v);
        if (std::isfinite(value)) {
            endpoint_slacks_.insert(value);
            if (value < 0.0) {
                tns_ += value;
                violations_++;
            }
        }
    }

    std::vector<TimingPin> pins_;
    std::vector<TimingArc> arcs_;
    std::vector<int> topo_;
    std::vector<int> topo_index_;
    std::vector<int> fanin_begin_, fanin_;
    std::vector<int> fanout_begin_, fanout_;
    std::vector<double> fast_delay_;
    std::vector<double> delta_;
    std::vector<double> arrival_;
    std::vector<double> required_;
    std::vector<double> boundary_;
    std::vector<double> anchor_arrival_, anchor_delay_;
    mutable double smooth_anchor_tau_ = 0.0;
    mutable std::vector<double> smooth_bias_;
    std::vector<double> endpoint_slack_;
    std::multiset<double> endpoint_slacks_;
    std::vector<int> endpoints_;  // pins with endpoint set, in pin order
    std::vector<char> endpoint_required_cone_;
    // Endpoint slack state id for the loss cache: a fresh id on every write,
    // the pre-trial id again after a journal rollback.
    std::uint64_t slack_version_ = 0, version_counter_ = 0, trial_version_ = 0;
    bool trial_rebuilt_ = false;
    mutable std::uint64_t loss_cache_version_ = ~std::uint64_t(0);
    mutable TimingLossConfig loss_cache_config_;
    mutable double loss_cache_ = 0.0;
    mutable bool loss_blocks_valid_=false;
    mutable TimingLossConfig loss_blocks_config_;
    mutable std::vector<EndpointLossBlock> loss_blocks_;
    mutable std::vector<int> loss_block_of_pin_;
    double tns_ = 0.0;
    int violations_ = 0;
    bool calibrated_ = false;
    bool journaling_ = false;
    std::vector<JournalEntry> journal_;
    double trial_tns_ = 0.0;
    int trial_violations_ = 0;
    std::vector<unsigned> scratch_stamp_;  // R1.5c: stamped heap-membership marks
    unsigned scratch_epoch_ = 0;
    TopologicalBitQueue topological_queue_;
    TimingBuildStats stats_;
};

}  // namespace f3dgr::timing
