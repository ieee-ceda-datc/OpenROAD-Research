// materialization 模块：实现片段按旧 aggregate 顺序组织。
// 这里只移动代码边界，不改变搜索顺序、资源语义或提交时机。
// 直接 include 时加载 model.hpp；aggregate 内部由 PART 宏精确选择片段。
#ifndef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "model.hpp"
#endif

#if defined(F3DGR_MATERIALIZATION_INITIAL_SWITCHES_PART)
// ---- moved source boundary: materialization/initial_policy_switches.hpp ----

static inline bool
rsmt_initial_materialization_shadow_overlay_score_enabled_cpu() {
    return [] { static const bool v = std::getenv("MYGR_ENABLE_INITIAL_MATERIALIZATION_SHADOW_OVERLAY_SCORE") != nullptr; return v; }();
}

static inline bool
rsmt_initial_materialization_overtarget_detour_enabled_cpu() {
    return [] { static const bool v = std::getenv("MYGR_ENABLE_INITIAL_MATERIALIZATION_OVERTARGET_DETOUR") != nullptr; return v; }();
}

static inline bool
rsmt_initial_materialization_overtarget_detour_audit_enabled_cpu() {
    return LOG &&
           [] { static const bool v = std::getenv("MYGR_AUDIT_INITIAL_MATERIALIZATION_OVERTARGET_DETOUR") != nullptr; return v; }();
}

#endif  // F3DGR_MATERIALIZATION_INITIAL_SWITCHES_PART

#if defined(F3DGR_MATERIALIZATION_PART_1)
// ---- moved source boundary: materialization/initial_route_materializer.hpp ----

#include <atomic>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>


namespace graph {

// ── P2: time-spatial dynamic resource model (paper Eq.3) ──
// w(u_ijk) = exp(-d²/(2·iter²)).  Early RRR iterations strongly prefer
// coarse-cell centers; later iterations relax to uniform spreading.
// Written from the serial round loop in main.cpp before each maze round;
// read-only during the parallel search (atomic → no data race).
static inline std::atomic<int>& stage3_maze_round_cpu() {
    static std::atomic<int> round{1};
    return round;
}

// Maze-stage gate: the time-spatial modulation only applies while the maze
// stage runs, so full-pattern / guide-cleanup acceptance scoring stays
// byte-identical to before.
static inline std::atomic<int>& stage3_maze_active_cpu() {
    static std::atomic<int> active{0};
    return active;
}

// ── P3: pin density pressure pointer ──
// Set once per maze stage from the serial setup (fixed_pin_access_pressure);
// read-only during the parallel search.  Never save/cleared like the VC
// pointer, so no TOCTOU race.
static inline const vector<double>*& stage3_pin_pressure_ptr_cpu() {
    static const vector<double>* ptr = nullptr;
    return ptr;
}

static inline bool add_ordinary_via_landing_shadow_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l,
    int x,
    int y,
    double demand_factor);

static inline bool build_ordinary_via_shadow_union_cpu(
    const vector<pair<int, double>>& complete_positive_cuts,
    const vector<float>& capacity_cpu,
    vector<pair<int, double>>& shadow);

static inline bool add_ordinary_via_fixed_track_shadow_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l,
    int x,
    int y,
    double track_demand);

static inline f3dgr::HbtUsageSnapshot current_hbt_usage_snapshot_cpu() {
    return f3dgr::makeHbtUsageSnapshot(three_d_hbt_resource_phase);
}

static inline void require_hbt_resource_phase_cpu(
    f3dgr::HbtResourcePhase expected,
    const char *context) {
    const f3dgr::HbtUsageSnapshot snapshot =
        current_hbt_usage_snapshot_cpu();
    if (snapshot.valid && snapshot.phase == expected) return;
    const std::string where = context != nullptr ? context : "HBT resource";
    const std::string actual = snapshot.valid
        ? f3dgr::hbtResourcePhaseName(snapshot.phase)
        : "invalid(" + std::to_string(three_d_hbt_resource_phase) + ")";
    throw std::logic_error(
        where + ": expected HBT phase " +
        f3dgr::hbtResourcePhaseName(expected) + ", got " + actual);
}

struct HbtSignedReplacementFeasibilityCpu {
    bool valid_input = true;
    bool feasible = true;
    int first_failed_site = -1;
    int touched_sites = 0;
    double units_delta = 0.0;
    f3dgr::HbtSignedSiteFeasibility first_failure;
};

// Aggregate signed deltas before checking sites.  The active phase determines
// which usage vector is authoritative; the inactive vector is deliberately
// ignored so stale state cannot consume capacity twice.
template <typename PlannedT, typename CommittedT, typename CapacityT>
static inline HbtSignedReplacementFeasibilityCpu
hbt_signed_replacement_feasibility_cpu(
    vector<pair<int, double>> deltas,
    const vector<PlannedT> &planned_usage,
    const vector<CommittedT> &committed_usage,
    const vector<CapacityT> &capacity,
    double tolerance = 1e-9) {
    HbtSignedReplacementFeasibilityCpu out;
    const f3dgr::HbtUsageSnapshot snapshot =
        current_hbt_usage_snapshot_cpu();
    if (!snapshot.valid || !std::isfinite(tolerance) || tolerance < 0.0) {
        out.valid_input = false;
        out.feasible = false;
        return out;
    }
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    for (size_t i = 0; i < deltas.size();) {
        const int idx = deltas[i].first;
        double site_delta = 0.0;
        bool finite_delta = true;
        while (i < deltas.size() && deltas[i].first == idx) {
            finite_delta = finite_delta && std::isfinite(deltas[i].second);
            site_delta += deltas[i].second;
            ++i;
        }
        const bool has_active_usage =
            snapshot.phase == f3dgr::HbtResourcePhase::Planning
                ? idx >= 0 && idx < (int)planned_usage.size()
                : idx >= 0 && idx < (int)committed_usage.size();
        if (!finite_delta || !std::isfinite(site_delta) ||
            idx < 0 || idx >= (int)capacity.size() || !has_active_usage) {
            out.valid_input = false;
            out.feasible = false;
            out.first_failed_site = idx;
            return out;
        }
        const double planned =
            snapshot.phase == f3dgr::HbtResourcePhase::Planning
                ? (double)planned_usage[idx] : 0.0;
        const double committed =
            snapshot.phase == f3dgr::HbtResourcePhase::Physical
                ? (double)committed_usage[idx] : 0.0;
        const auto site = f3dgr::evaluateHbtSignedSiteReplacement(
            snapshot, planned, committed, site_delta,
            (double)capacity[idx], tolerance);
        out.touched_sites++;
        out.units_delta += site.applied_delta;
        if (!site.valid_input || !site.feasible) {
            out.valid_input = out.valid_input && site.valid_input;
            out.feasible = false;
            out.first_failed_site = idx;
            out.first_failure = site;
            return out;
        }
    }
    return out;
}

// Current-router convenience wrapper for audit/guards.  It deliberately checks
// the authoritative HBT ledger view selected by `three_d_hbt_resource_phase`;
// callers must not add planned reservations to physical demand.
static inline HbtSignedReplacementFeasibilityCpu
hbt_signed_replacement_feasibility_current_cpu(
    vector<pair<int, double>> deltas,
    const vector<float> &committed_usage,
    double tolerance = 1e-9) {
    HbtSignedReplacementFeasibilityCpu out;
    const f3dgr::HbtUsageSnapshot snapshot =
        current_hbt_usage_snapshot_cpu();
    if (deltas.empty()) return out;
    if (!snapshot.valid || !std::isfinite(tolerance) || tolerance < 0.0 ||
        three_d_hbt_edge_capacity == nullptr || TOTAL_GRID_SIZE <= 0) {
        out.valid_input = false;
        out.feasible = false;
        return out;
    }
    if (snapshot.phase == f3dgr::HbtResourcePhase::Planning &&
        three_d_hbt_edge_reserved == nullptr) {
        out.valid_input = false;
        out.feasible = false;
        return out;
    }
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    for (size_t i = 0; i < deltas.size();) {
        const int idx = deltas[i].first;
        double site_delta = 0.0;
        bool finite_delta = true;
        while (i < deltas.size() && deltas[i].first == idx) {
            finite_delta = finite_delta && std::isfinite(deltas[i].second);
            site_delta += deltas[i].second;
            ++i;
        }
        const bool physical_usage_available =
            idx >= 0 && idx < (int)committed_usage.size();
        const bool active_usage_available =
            snapshot.phase == f3dgr::HbtResourcePhase::Planning
                ? idx >= 0 && idx < TOTAL_GRID_SIZE
                : physical_usage_available;
        if (!finite_delta || !std::isfinite(site_delta) ||
            idx < 0 || idx >= TOTAL_GRID_SIZE ||
            !active_usage_available) {
            out.valid_input = false;
            out.feasible = false;
            out.first_failed_site = idx;
            return out;
        }
        const double site_capacity = (double)three_d_hbt_edge_capacity[idx];
        if (!std::isfinite(site_capacity)) {
            out.valid_input = false;
            out.feasible = false;
            out.first_failed_site = idx;
            return out;
        }
        const double planned =
            snapshot.phase == f3dgr::HbtResourcePhase::Planning
                ? max(0.0, (double)three_d_hbt_edge_reserved[idx])
                : 0.0;
        const double committed =
            snapshot.phase == f3dgr::HbtResourcePhase::Physical &&
                    physical_usage_available
                ? max(0.0, (double)committed_usage[idx])
                : 0.0;
        const auto site = f3dgr::evaluateHbtSignedSiteReplacement(
            snapshot, planned, committed, site_delta,
            site_capacity, tolerance);
        out.touched_sites++;
        out.units_delta += site.applied_delta;
        if (!site.valid_input || !site.feasible) {
            out.valid_input = out.valid_input && site.valid_input;
            out.feasible = false;
            out.first_failed_site = idx;
            out.first_failure = site;
            return out;
        }
    }
    return out;
}

static inline double hbt_pending_reservation_cpu(int idx) {
    if (three_d_hbt_resource_phase !=
            (int)f3dgr::HbtResourcePhase::Planning ||
        three_d_hbt_edge_reserved == nullptr ||
        idx < 0 || idx >= TOTAL_GRID_SIZE)
        return 0.0;
    return max(0.0, (double)three_d_hbt_edge_reserved[idx]);
}

// Planning reservations and committed route demand are consecutive views of
// one HBT ledger.  Every reader must select the view for the active phase;
// adding them recreates the old double-counting bug during publication.
static inline double hbt_effective_usage_cpu(
    int idx,
    double committed_demand) {
    return current_hbt_usage_snapshot_cpu().usage(
        hbt_pending_reservation_cpu(idx), committed_demand);
}

static inline double hbt_effective_usage_cpu(int idx) {
    const double committed =
        three_d_hbt_edge_demand != nullptr &&
                idx >= 0 && idx < TOTAL_GRID_SIZE
            ? max(0.0, (double)three_d_hbt_edge_demand[idx])
            : 0.0;
    return hbt_effective_usage_cpu(idx, committed);
}

// Publish the physical ledger in one synchronized transition.  Demand may be
// prepared while Planning is active, but readers continue to see only planned
// usage until this function clears reservations and flips the phase.
static inline void publish_hbt_physical_demand_cpu(const char *phase) {
    const f3dgr::HbtUsageSnapshot snapshot =
        current_hbt_usage_snapshot_cpu();
    if (!snapshot.valid)
        require_hbt_resource_phase_cpu(
            f3dgr::HbtResourcePhase::Planning,
            "publish_hbt_physical_demand_cpu");
    if (snapshot.phase == f3dgr::HbtResourcePhase::Physical)
        return;
    require_hbt_resource_phase_cpu(
        f3dgr::HbtResourcePhase::Planning,
        "publish_hbt_physical_demand_cpu");
    if (!three_d_physical_demand_authoritative)
        throw std::runtime_error(
            "cannot publish HBT physical demand before authoritative rebuild");
    CHECK_HOST_RUNTIME(hostSynchronize());
    double released = three_d_hbt_edge_reserved_total;
    if (three_d_hbt_edge_reserved != nullptr && TOTAL_GRID_SIZE > 0)
        CHECK_HOST_RUNTIME(hostMemset(three_d_hbt_edge_reserved, 0,
                              sizeof(float) * TOTAL_GRID_SIZE));
    three_d_hbt_edge_reserved_total = 0.0;
    three_d_hbt_reservations_active = false;
    three_d_hbt_resource_phase =
        (int)f3dgr::HbtResourcePhase::Physical;
    CHECK_HOST_RUNTIME(hostSynchronize());
    if (LOG) {
        printf("    [hbt-resource-state] phase=%s planning_reservations_consumed=%.0f physical_demand_authoritative=%d ledger=physical\n",
               phase != nullptr ? phase : "unknown", released,
               three_d_physical_demand_authoritative ? 1 : 0);
        fflush(stdout);
    }
}

static inline double hbt_local_overflow_potential_cost_cpu(int idx, double dem) {
    if (idx < 0 || idx >= TOTAL_GRID_SIZE) return 0.0;
    GridCoord gc = IDX_decode(idx);
    if (!isLegalHBTEdge(gc.l, gc.x, gc.y))
        return dem > 0.0 ? 1.0e8 * dem : 0.0;
    double cap = (double)getHBTEdgeCapacity(gc.l, gc.x, gc.y);
    if (cap <= 0.001) return dem > 0.0 ? 1.0e7 * dem : 0.0;
    double overflow = max(0.0, dem - cap);
    // HBTs are an intentionally usable metal-sharing resource inside the
    // contest's 30% global free budget.  Local site feasibility is checked as a
    // hard constraint elsewhere, so this soft resource term must not penalize a
    // legal capacity-1 site merely because it becomes occupied.
    return 1000.0 * overflow;
}

static inline double hbt_local_potential_delta_cpu(
    vector<pair<int, double>> &deltas,
    const vector<float> &hbt_demand_cpu) {
    if (deltas.empty() || hbt_demand_cpu.empty()) return 0.0;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    double delta_cost = 0.0;
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (idx < 0 || idx >= (int)hbt_demand_cpu.size() ||
            fabs(delta) < 1e-12)
            continue;
        double before = max(0.0, (double)hbt_demand_cpu[idx]);
        double after = max(0.0, before + delta);
        delta_cost += hbt_local_overflow_potential_cost_cpu(idx, after) -
                      hbt_local_overflow_potential_cost_cpu(idx, before);
    }
    return delta_cost;
}

static inline bool add_hbt_transition_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l0,
    int l1,
    int x,
    int y,
    double delta,
    int &illegal_steps,
    int &zero_cap_steps) {
    int minl = min(l0, l1), maxl = max(l0, l1);
    if (minl < 0 || maxl >= L || minl == maxl) return false;
    if (!isLegalLayerIntervalUnified(minl, maxl)) return false;
    for (int l = minl; l <= maxl; ++l)
        if (!IDX_in_bounds(l, x, y)) return false;
    for (int l = minl; l < maxl; ++l) {
        if (!isDieCrossingAdjacent(l, l + 1)) continue;
        if (!isLegalHBTEdge(l, x, y)) {
            illegal_steps++;
            continue;
        }
        // A rip-up from a legacy zero-capacity site is always useful.  Only a
        // positive demand addition is forbidden by the zero-capacity gate.
        if (delta > 1e-12 &&
            getHBTEdgeCapacity(l, x, y) <= 0.001f)
            zero_cap_steps++;
        add_delta_cpu(deltas, IDX(l, x, y), delta);
    }
    return true;
}

static inline bool add_offset_hbt_local_potential_delta_cpu(
    vector<pair<int, double>> &deltas,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_x,
    int upper_y,
    double delta,
    int &illegal_steps,
    int &zero_cap_steps) {
    if (!isLegalOffsetHBTEdge(
            lower_l, lower_x, lower_y, upper_x, upper_y)) {
        illegal_steps++;
        return true;
    }
    if (delta > 1e-12 &&
        getHBTEdgeCapacity(lower_l, lower_x, lower_y) <= 0.001f)
        zero_cap_steps++;
    add_delta_cpu(deltas, IDX(lower_l, lower_x, lower_y), delta);
    return true;
}

static inline bool build_path_hbt_deltas_cpu(
    const vector<int> &path,
    double demand_factor,
    vector<pair<int, double>> &deltas,
    int &illegal_steps,
    int &zero_cap_steps,
    int net_id = -1) {
    deltas.clear();
    illegal_steps = 0;
    zero_cap_steps = 0;
    if (path.size() < 2 || fabs(demand_factor) <= 0.0) return false;
    for (size_t i = 1; i < path.size(); ++i) {
        int a = path[i - 1], b = path[i];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
            b >= TOTAL_GRID_SIZE)
            return false;
        GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
        if (ca.l == cb.l) continue;
        double step_demand = route_pair_openroad_signed_demand_delta_cpu(
            net_id, a, b, demand_factor);
        int lo = min(ca.l, cb.l), hi = max(ca.l, cb.l);
        if (hi == lo + 1 && isDieCrossingAdjacent(lo, hi)) {
            int lower_x = ca.l == lo ? ca.x : cb.x;
            int lower_y = ca.l == lo ? ca.y : cb.y;
            int upper_x = ca.l == lo ? cb.x : ca.x;
            int upper_y = ca.l == lo ? cb.y : ca.y;
            if (!add_offset_hbt_local_potential_delta_cpu(
                    deltas, lo, lower_x, lower_y, upper_x, upper_y,
                    step_demand, illegal_steps, zero_cap_steps))
                return false;
            continue;
        }
        if (ca.x != cb.x || ca.y != cb.y) return false;
        if (!add_hbt_transition_deltas_cpu(
                deltas, ca.l, cb.l, ca.x, ca.y, step_demand,
                illegal_steps, zero_cap_steps))
            return false;
    }
    return true;
}

// Build HBT demand deltas for an arbitrary route-edge set.  demand_factor is
// signed: positive values add the route, negative values rip it up.  Ordinary
// same-die vias intentionally contribute no HBT delta.
static inline bool build_route_pairs_hbt_deltas_cpu(
    const vector<pair<int, int>> &pairs,
    double demand_factor,
    vector<pair<int, double>> &deltas,
    int &illegal_add_steps,
    int &zero_capacity_add_steps,
    int net_id = -1) {
    deltas.clear();
    illegal_add_steps = 0;
    zero_capacity_add_steps = 0;
    if (fabs(demand_factor) <= 1e-12) return false;

    vector<int> pair_path(2);
    vector<pair<int, double>> pair_deltas;
    for (const auto &route_pair : pairs) {
        pair_path[0] = route_pair.first;
        pair_path[1] = route_pair.second;
        int pair_illegal = 0;
        int pair_zero_capacity = 0;
        if (!build_path_hbt_deltas_cpu(
                pair_path, demand_factor, pair_deltas,
                pair_illegal, pair_zero_capacity, net_id))
            return false;
        // Removal deltas may clean up a legacy illegal route.  They must not
        // make a legal replacement fail its positive-addition resource gate.
        if (demand_factor > 0.0) {
            illegal_add_steps += pair_illegal;
            zero_capacity_add_steps += pair_zero_capacity;
        }
        deltas.insert(deltas.end(), pair_deltas.begin(), pair_deltas.end());
    }
    return true;
}

// Exact HBT resource patch for an atomic route replacement: remove every old
// route edge first, then add every new edge.  Keeping both signs in one vector
// lets an unchanged or overlapping HBT site cancel before cost/capacity checks.
static inline bool build_hbt_replacement_resource_deltas_cpu(
    const vector<pair<int, int>> &old_pairs,
    const vector<pair<int, int>> &new_pairs,
    double demand_factor,
    vector<pair<int, double>> &deltas,
    int &illegal_add_steps,
    int &zero_capacity_add_steps,
    int net_id = -1) {
    deltas.clear();
    illegal_add_steps = 0;
    zero_capacity_add_steps = 0;
    if (demand_factor <= 1e-12) return false;

    vector<pair<int, double>> old_deltas;
    vector<pair<int, double>> new_deltas;
    int ignored_old_illegal = 0;
    int ignored_old_zero_capacity = 0;
    if (!build_route_pairs_hbt_deltas_cpu(
            old_pairs, -demand_factor, old_deltas,
            ignored_old_illegal, ignored_old_zero_capacity, net_id) ||
        !build_route_pairs_hbt_deltas_cpu(
            new_pairs, demand_factor, new_deltas,
            illegal_add_steps, zero_capacity_add_steps, net_id))
        return false;
    deltas.reserve(old_deltas.size() + new_deltas.size());
    deltas.insert(deltas.end(), old_deltas.begin(), old_deltas.end());
    deltas.insert(deltas.end(), new_deltas.begin(), new_deltas.end());
    return true;
}

// Return the change in globally consumed HBT units after aggregating all
// signed deltas per site.  Clamp at zero exactly as the demand commit does, so
// duplicate removals cannot create fictitious budget credit.
static inline double hbt_resource_units_delta_cpu(
    vector<pair<int, double>> deltas,
    const vector<float> &hbt_demand_cpu) {
    if (deltas.empty() || hbt_demand_cpu.empty()) return 0.0;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    double units_delta = 0.0;
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double site_delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            site_delta += deltas[i].second;
            ++i;
        }
        if (idx < 0 || idx >= (int)hbt_demand_cpu.size() ||
            fabs(site_delta) <= 1e-12)
            continue;
        double before = max(0.0, (double)hbt_demand_cpu[idx]);
        double after = max(0.0, before + site_delta);
        units_delta += after - before;
    }
    return units_delta;
}

static inline bool hbt_global_budget_allows_delta_cpu(
    int authoritative_used,
    double accepted_units_delta,
    double candidate_units_delta,
    int total_budget,
    double tolerance = 1e-9) {
    if (!std::isfinite(accepted_units_delta) ||
        !std::isfinite(candidate_units_delta))
        return false;
    if (total_budget <= 0) return true;
    double projected = max(0.0,
        (double)max(0, authoritative_used) + accepted_units_delta +
        candidate_units_delta);
    return projected <= (double)total_budget + max(0.0, tolerance);
}

static inline int ordinary_via_resource_index_cpu(
    int lower_l, int x, int y) {
    if (lower_l < 0 || lower_l + 1 >= L ||
        !IDX_in_bounds(lower_l, x, y) ||
        !IDX_in_bounds(lower_l + 1, x, y) ||
        isDieCrossingAdjacent(lower_l, lower_l + 1) ||
        !isLegalTransition(lower_l, lower_l + 1))
        return -1;
    return IDX(lower_l, x, y);
}

static inline bool add_ordinary_via_resource_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l0,
    int l1,
    int x,
    int y,
    double delta) {
    int lo = min(l0, l1), hi = max(l0, l1);
    if (lo < 0 || hi >= L || lo == hi) return false;
    if (!isLegalLayerIntervalUnified(lo, hi)) return false;
    for (int l = lo; l < hi; ++l) {
        if (isDieCrossingAdjacent(l, l + 1)) continue;
        int idx = ordinary_via_resource_index_cpu(l, x, y);
        if (idx < 0) return false;
        add_delta_cpu(deltas, idx, delta);
    }
    return true;
}

static inline bool build_path_ordinary_via_deltas_cpu(
    const vector<int> &path,
    double demand_factor,
    vector<pair<int, double>> &deltas,
    int net_id = -1) {
    deltas.clear();
    if (path.size() < 2 || fabs(demand_factor) <= 1e-12) return false;
    for (size_t i = 1; i < path.size(); ++i) {
        int a = path[i - 1], b = path[i];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
            b >= TOTAL_GRID_SIZE)
            return false;
        GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
        if (ca.l == cb.l) continue;
        double step_demand = route_pair_openroad_signed_demand_delta_cpu(
            net_id, a, b, demand_factor);
        if (ca.x != cb.x || ca.y != cb.y) {
            int lo = min(ca.l, cb.l), hi = max(ca.l, cb.l);
            if (hi == lo + 1 && isDieCrossingAdjacent(lo, hi)) continue;
            return false;
        }
        if (!add_ordinary_via_resource_deltas_cpu(
                deltas, ca.l, cb.l, ca.x, ca.y, step_demand))
            return false;
    }
    return true;
}

static inline bool build_route_pairs_ordinary_via_deltas_cpu(
    const vector<pair<int, int>> &pairs,
    double demand_factor,
    vector<pair<int, double>> &deltas,
    int net_id = -1) {
    deltas.clear();
    if (fabs(demand_factor) <= 1e-12) return false;
    vector<pair<int, double>> pair_deltas;
    vector<int> path(2);
    for (const auto &pair : pairs) {
        path[0] = pair.first;
        path[1] = pair.second;
        if (!build_path_ordinary_via_deltas_cpu(
                path, demand_factor, pair_deltas, net_id))
            return false;
        deltas.insert(deltas.end(), pair_deltas.begin(), pair_deltas.end());
    }
    return true;
}

static inline bool build_ordinary_via_replacement_resource_deltas_cpu(
    const vector<pair<int, int>> &old_pairs,
    const vector<pair<int, int>> &new_pairs,
    double demand_factor,
    vector<pair<int, double>> &deltas,
    int net_id = -1) {
    deltas.clear();
    if (demand_factor <= 1e-12) return false;
    vector<pair<int, double>> old_deltas;
    vector<pair<int, double>> new_deltas;
    if (!build_route_pairs_ordinary_via_deltas_cpu(
            old_pairs, -demand_factor, old_deltas, net_id) ||
        !build_route_pairs_ordinary_via_deltas_cpu(
            new_pairs, demand_factor, new_deltas, net_id))
        return false;
    deltas.reserve(old_deltas.size() + new_deltas.size());
    deltas.insert(deltas.end(), old_deltas.begin(), old_deltas.end());
    deltas.insert(deltas.end(), new_deltas.begin(), new_deltas.end());
    return true;
}

static inline bool add_ordinary_via_landing_shadow_by_side_cpu(
    vector<pair<int, double>> &lower_shadow_deltas,
    vector<pair<int, double>> &upper_shadow_deltas,
    int l0,
    int l1,
    int x,
    int y,
    double delta) {
    int lo = min(l0, l1), hi = max(l0, l1);
    if (lo < 0 || hi >= L || lo == hi) return false;
    if (!isLegalLayerIntervalUnified(lo, hi)) return false;
    for (int l = lo; l <= hi; ++l)
        if (!IDX_in_bounds(l, x, y)) return false;
    int transition = lo;
    while (transition < hi) {
        if (isDieCrossingAdjacent(transition, transition + 1)) {
            ++transition;
            continue;
        }
        const int run_lower = transition;
        while (transition < hi &&
               !isDieCrossingAdjacent(transition, transition + 1))
            ++transition;
        const int run_upper = transition;
        if (!add_ordinary_via_landing_shadow_deltas_cpu(
                lower_shadow_deltas, run_lower, x, y, delta) ||
            !add_ordinary_via_landing_shadow_deltas_cpu(
                upper_shadow_deltas, run_upper, x, y, delta) ||
            !f3dgr::visitOrdinaryViaStackInteriorLayers(
                run_lower, run_upper, delta,
                [&] (int layer, double track_demand) {
                    // Keep the existing lower/upper typed buckets symmetric;
                    // their sum is the requested fixed half-track.
                    return add_ordinary_via_fixed_track_shadow_deltas_cpu(
                               lower_shadow_deltas, layer, x, y,
                               0.5 * track_demand) &&
                           add_ordinary_via_fixed_track_shadow_deltas_cpu(
                               upper_shadow_deltas, layer, x, y,
                               0.5 * track_demand);
                }))
            return false;
    }
    return true;
}

static inline bool build_path_ordinary_via_landing_shadow_deltas_cpu(
    const vector<int> &path,
    double demand_factor,
    vector<pair<int, double>> &lower_shadow_deltas,
    vector<pair<int, double>> &upper_shadow_deltas,
    int net_id = -1) {
    lower_shadow_deltas.clear();
    upper_shadow_deltas.clear();
    if (path.size() < 2 || fabs(demand_factor) <= 1e-12) return false;
    for (size_t i = 1; i < path.size(); ++i) {
        int a = path[i - 1], b = path[i];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
            b >= TOTAL_GRID_SIZE)
            return false;
        GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
        if (ca.l == cb.l) continue;
        double step_demand = route_pair_openroad_signed_demand_delta_cpu(
            net_id, a, b, demand_factor);
        if (ca.x != cb.x || ca.y != cb.y) {
            int lo = min(ca.l, cb.l), hi = max(ca.l, cb.l);
            if (hi == lo + 1 && isDieCrossingAdjacent(lo, hi)) continue;
            return false;
        }
        if (!add_ordinary_via_landing_shadow_by_side_cpu(
                lower_shadow_deltas, upper_shadow_deltas,
                ca.l, cb.l, ca.x, ca.y, step_demand))
            return false;
    }
    return true;
}

static inline bool build_route_pairs_ordinary_via_landing_shadow_deltas_cpu(
    const vector<pair<int, int>> &pairs,
    double demand_factor,
    vector<pair<int, double>> &lower_shadow_deltas,
    vector<pair<int, double>> &upper_shadow_deltas,
    int net_id = -1) {
    lower_shadow_deltas.clear();
    upper_shadow_deltas.clear();
    if (fabs(demand_factor) <= 1e-12) return false;
    vector<pair<int, double>> pair_lower;
    vector<pair<int, double>> pair_upper;
    vector<int> path(2);
    for (const auto &pair : pairs) {
        path[0] = pair.first;
        path[1] = pair.second;
        if (!build_path_ordinary_via_landing_shadow_deltas_cpu(
                path, demand_factor, pair_lower, pair_upper, net_id))
            return false;
        lower_shadow_deltas.insert(lower_shadow_deltas.end(),
                                   pair_lower.begin(), pair_lower.end());
        upper_shadow_deltas.insert(upper_shadow_deltas.end(),
                                   pair_upper.begin(), pair_upper.end());
    }
    return true;
}

static inline bool build_ordinary_via_replacement_landing_shadow_deltas_cpu(
    const vector<pair<int, int>> &old_pairs,
    const vector<pair<int, int>> &new_pairs,
    double demand_factor,
    vector<pair<int, double>> &lower_shadow_deltas,
    vector<pair<int, double>> &upper_shadow_deltas,
    int net_id = -1) {
    lower_shadow_deltas.clear();
    upper_shadow_deltas.clear();
    if (demand_factor <= 1e-12) return false;
    vector<pair<int, double>> old_lower;
    vector<pair<int, double>> old_upper;
    vector<pair<int, double>> new_lower;
    vector<pair<int, double>> new_upper;
    if (!build_route_pairs_ordinary_via_landing_shadow_deltas_cpu(
            old_pairs, -demand_factor, old_lower, old_upper, net_id) ||
        !build_route_pairs_ordinary_via_landing_shadow_deltas_cpu(
            new_pairs, demand_factor, new_lower, new_upper, net_id))
        return false;
    lower_shadow_deltas.reserve(old_lower.size() + new_lower.size());
    upper_shadow_deltas.reserve(old_upper.size() + new_upper.size());
    lower_shadow_deltas.insert(lower_shadow_deltas.end(),
                               old_lower.begin(), old_lower.end());
    lower_shadow_deltas.insert(lower_shadow_deltas.end(),
                               new_lower.begin(), new_lower.end());
    upper_shadow_deltas.insert(upper_shadow_deltas.end(),
                               old_upper.begin(), old_upper.end());
    upper_shadow_deltas.insert(upper_shadow_deltas.end(),
                               new_upper.begin(), new_upper.end());
    return true;
}

struct OrdinaryViaResourceCostCpu {
    double linear = 0.0;
    double near_full = 0.0;
    double overflow = 0.0;
    double zero_proxy = 0.0;

    double total() const {
        return linear + near_full + overflow + zero_proxy;
    }
};

static inline OrdinaryViaResourceCostCpu
ordinary_via_resource_cost_breakdown_cpu(
    int idx,
    double demand,
    const vector<float> &capacity_cpu) {
    OrdinaryViaResourceCostCpu out;
    const double nonnegative_demand = max(0.0, demand);
    if (idx < 0 || idx >= (int)capacity_cpu.size()) {
        out.zero_proxy = 1.0e8 * nonnegative_demand;
        return out;
    }
    const double cap = max(0.0, (double)capacity_cpu[idx]);
    if (cap <= 0.001) {
        out.zero_proxy = 1.0e7 * nonnegative_demand;
        return out;
    }
    const double util = nonnegative_demand / cap;
    const double overflow = max(0.0, nonnegative_demand - cap);
    const double near_full = max(0.0, util - 0.70);
    // One unit per transition retains a via-count tie-break.  The nonlinear
    // terms discourage dense cut/enclosure clusters without imposing a fake
    // hard cut capacity that is absent from the contest input.
    out.linear = nonnegative_demand;
    if (!stage3_maze_active_cpu().load(std::memory_order_relaxed)) {
        // Original coefficients for non-maze stages (full-pattern,
        // guide-cleanup, reporting): byte-identical behavior to baseline.
        out.near_full = 40.0 * near_full * near_full;
        out.overflow = 1000.0 * overflow;
        return out;
    }
    out.near_full = 50.0 * near_full * near_full;
    out.overflow = 1200.0 * overflow;
    // P0: 1/R resource scarcity, modulated by the paper's time-spatial
    // weight w = exp(-d²/(2·iter²)) (Eq.3).  Peripheral sites of a 5×5
    // coarse cell have discounted capacity in early rounds → the search
    // prefers centers first, then spreads as rounds advance.
    {
        GridCoord gc = IDX_decode(idx);
        const int iter =
            max(1, stage3_maze_round_cpu().load(std::memory_order_relaxed));
        constexpr int VIA_SPREAD_CELL = 5;  // paper's s = 5
        const int xmid = (gc.x / VIA_SPREAD_CELL) * VIA_SPREAD_CELL +
                         VIA_SPREAD_CELL / 2;
        const int ymid = (gc.y / VIA_SPREAD_CELL) * VIA_SPREAD_CELL +
                         VIA_SPREAD_CELL / 2;
        const double dx = (double)(gc.x - xmid);
        const double dy = (double)(gc.y - ymid);
        const double spread_weight =
            exp(-(dx * dx + dy * dy) /
                (2.0 * (double)iter * (double)iter));
        const double weighted_cap = cap * spread_weight;
        double remaining = max(0.33, weighted_cap - nonnegative_demand);
        double scarcity = 1.0 / remaining;
        if (isfinite(scarcity)) out.overflow += scarcity;
    }
    return out;
}

static inline double ordinary_via_resource_cost_cpu(
    int idx,
    double demand,
    const vector<float> &capacity_cpu) {
    return ordinary_via_resource_cost_breakdown_cpu(
        idx, demand, capacity_cpu).total();
}

struct OrdinaryViaResourceDeltaCpu {
    double units = 0.0;
    double linear = 0.0;
    double near_full = 0.0;
    double overflow = 0.0;
    double zero_proxy = 0.0;
    int touched_sites = 0;
    int added_sites = 0;
    int released_sites = 0;
    double max_before_util = 0.0;
    double max_after_util = 0.0;

    double total() const {
        return linear + near_full + overflow + zero_proxy;
    }

    f3dgr::OrdinaryViaTypedDelta typed_delta(
        double lower_shadow_delta =
            std::numeric_limits<double>::quiet_NaN(),
        double upper_shadow_delta =
            std::numeric_limits<double>::quiet_NaN(),
        double drt_proxy_delta =
            std::numeric_limits<double>::quiet_NaN()) const {
        f3dgr::OrdinaryViaTypedDelta out;
        out.via_count_delta = units;
        out.via_count_available = true;
        out.via_shadow_lower_delta =
            std::isfinite(lower_shadow_delta) ? lower_shadow_delta : 0.0;
        out.via_shadow_lower_available =
            std::isfinite(lower_shadow_delta);
        out.via_shadow_upper_delta =
            std::isfinite(upper_shadow_delta) ? upper_shadow_delta : 0.0;
        out.via_shadow_upper_available =
            std::isfinite(upper_shadow_delta);
        out.via_soft_capacity_delta = total();
        out.via_soft_capacity_available = true;
        out.via_soft_linear_delta = linear;
        out.via_soft_linear_available = true;
        out.via_soft_near_full_delta = near_full;
        out.via_soft_near_full_available = true;
        out.via_soft_overflow_delta = overflow;
        out.via_soft_overflow_available = true;
        out.via_soft_zero_proxy_delta = zero_proxy;
        out.via_soft_zero_proxy_available = true;
        out.via_drt_proxy_delta =
            std::isfinite(drt_proxy_delta) ? drt_proxy_delta : 0.0;
        out.via_drt_proxy_available = std::isfinite(drt_proxy_delta);
        out.via_touched_sites = touched_sites;
        out.via_added_sites = added_sites;
        out.via_released_sites = released_sites;
        out.via_site_counts_available = true;
        return out;
    }
};

static inline OrdinaryViaResourceDeltaCpu
ordinary_via_resource_delta_breakdown_cpu(
    vector<pair<int, double>> &deltas,
    const vector<float> &via_demand_cpu,
    const vector<float> &via_capacity_cpu) {
    OrdinaryViaResourceDeltaCpu out;
    if (deltas.empty()) return out;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    for (size_t i = 0; i < deltas.size();) {
        const int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (idx < 0 || idx >= (int)via_demand_cpu.size() ||
            fabs(delta) < 1e-12)
            continue;
        const double before = max(0.0, (double)via_demand_cpu[idx]);
        const double after = max(0.0, before + delta);
        const OrdinaryViaResourceCostCpu before_cost =
            ordinary_via_resource_cost_breakdown_cpu(
                idx, before, via_capacity_cpu);
        const OrdinaryViaResourceCostCpu after_cost =
            ordinary_via_resource_cost_breakdown_cpu(
                idx, after, via_capacity_cpu);
        out.units += after - before;
        out.linear += after_cost.linear - before_cost.linear;
        out.near_full += after_cost.near_full - before_cost.near_full;
        out.overflow += after_cost.overflow - before_cost.overflow;
        out.zero_proxy += after_cost.zero_proxy - before_cost.zero_proxy;
        out.touched_sites++;
        if (after > before + 1e-12) out.added_sites++;
        if (after + 1e-12 < before) out.released_sites++;
        if (idx < (int)via_capacity_cpu.size()) {
            const double cap = max(0.0, (double)via_capacity_cpu[idx]);
            if (cap > 0.001) {
                out.max_before_util = max(out.max_before_util, before / cap);
                out.max_after_util = max(out.max_after_util, after / cap);
            }
        }
    }
    return out;
}

}  // namespace graph
#endif  // F3DGR_MATERIALIZATION_PART_1

#if defined(F3DGR_MATERIALIZATION_PART_2)
// ---- moved source boundary: materialization/post_initial_residual_topology_regeneration.hpp ----

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <utility>
#include <vector>

namespace f3dgr {
namespace revision_scoped_exact_route_dedup {

using EnvironmentRevision = std::uint64_t;
using RepresentativeId = std::uint64_t;
using PhysicalRoutePair = std::pair<int, int>;
using CompleteCanonicalRoute = std::vector<PhysicalRoutePair>;

// A successful physical conversion may present an undirected route pair in
// either endpoint order and may enumerate complete pairs in any order.  Those
// representation choices are normalized here.  Self pairs, negative encoded
// points and duplicates are not repaired: their presence means the purported
// complete canonical conversion is invalid and must not enter the seen set.
inline bool normalizeCompleteCanonicalRoute(
    const CompleteCanonicalRoute& input,
    CompleteCanonicalRoute& normalized) {
    if (input.empty()) {
        normalized.clear();
        return false;
    }
    CompleteCanonicalRoute result;
    result.reserve(input.size());
    bool valid = true;
    for (PhysicalRoutePair pair : input) {
        if (pair.first < 0 || pair.second < 0 ||
            pair.first == pair.second) {
            valid = false;
            break;
        }
        if (pair.second < pair.first) std::swap(pair.first, pair.second);
        result.push_back(pair);
    }
    if (!valid) {
        normalized.clear();
        return false;
    }
    std::sort(result.begin(), result.end());
    if (std::adjacent_find(result.begin(), result.end()) != result.end()) {
        normalized.clear();
        return false;
    }
    normalized = std::move(result);
    return true;
}

struct CompleteCanonicalRouteLess {
    bool operator()(const CompleteCanonicalRoute& lhs,
                    const CompleteCanonicalRoute& rhs) const noexcept {
        return std::lexicographical_compare(
            lhs.begin(), lhs.end(), rhs.begin(), rhs.end());
    }
};

enum class ScopeUpdate : unsigned char {
    Initialized = 0,
    Unchanged,
    Reset,
    InvalidRouteSnapshot,
    StaleRevision,
};

enum class ConversionOutcome : unsigned char {
    Complete = 0,
    Failed,
    Cancelled,
};

enum class ObservationKind : unsigned char {
    FirstSeen = 0,
    DuplicateUnchanged,
    DuplicateRepresentativeImproved,
    FailedNotInserted,
    CancelledNotInserted,
    InvalidCompleteRoute,
    NoActiveScope,
};

template <typename Representative>
struct Observation {
    ObservationKind kind = ObservationKind::NoActiveScope;
    std::optional<Representative> representative;

    bool inserted() const noexcept {
        return kind == ObservationKind::FirstSeen;
    }

    bool duplicate() const noexcept {
        return kind == ObservationKind::DuplicateUnchanged ||
            kind == ObservationKind::DuplicateRepresentativeImproved;
    }

    bool representativeImproved() const noexcept {
        return kind == ObservationKind::DuplicateRepresentativeImproved;
    }
};

// Exact semantic deduplication for one route snapshot under one search-
// environment revision.  The map owns every normalized complete pair vector;
// no digest or stable hash is accepted as identity.  A duplicate keeps the
// minimum complete representative under RepresentativeLess, so cursor order
// cannot replace an assignment-level deterministic tie-break with first-seen
// order.  Advancing the revision or changing the exact route snapshot starts
// a fresh domain.  A revision regression is rejected without changing the
// active domain.
template <typename Representative = RepresentativeId,
          typename RepresentativeLess = std::less<Representative>>
class Deduplicator {
 public:
    ScopeUpdate beginScope(
        EnvironmentRevision revision,
        const CompleteCanonicalRoute& route_snapshot) {
        if (scope_initialized_ && revision < revision_)
            return ScopeUpdate::StaleRevision;

        CompleteCanonicalRoute normalized_snapshot;
        if (!normalizeCompleteCanonicalRoute(
                route_snapshot, normalized_snapshot))
            return ScopeUpdate::InvalidRouteSnapshot;

        if (!scope_initialized_) {
            revision_ = revision;
            route_snapshot_ = std::move(normalized_snapshot);
            representatives_.clear();
            scope_initialized_ = true;
            return ScopeUpdate::Initialized;
        }

        if (revision == revision_ &&
            normalized_snapshot == route_snapshot_)
            return ScopeUpdate::Unchanged;

        revision_ = revision;
        route_snapshot_ = std::move(normalized_snapshot);
        representatives_.clear();
        return ScopeUpdate::Reset;
    }

    Observation<Representative> observe(
        ConversionOutcome outcome,
        const CompleteCanonicalRoute& converted_route,
        const Representative& representative) {
        // A cancelled or failed conversion can contain an arbitrary partial
        // prefix.  Ignore it before normalization or any map operation so it
        // cannot reserve the eventual complete route's first-seen slot.
        if (outcome == ConversionOutcome::Failed)
            return {ObservationKind::FailedNotInserted, std::nullopt};
        if (outcome == ConversionOutcome::Cancelled)
            return {ObservationKind::CancelledNotInserted, std::nullopt};
        if (!scope_initialized_)
            return {ObservationKind::NoActiveScope, std::nullopt};

        CompleteCanonicalRoute normalized;
        if (!normalizeCompleteCanonicalRoute(converted_route, normalized))
            return {ObservationKind::InvalidCompleteRoute, std::nullopt};

        const auto inserted = representatives_.emplace(
            std::move(normalized), representative);
        if (inserted.second)
            return {ObservationKind::FirstSeen, representative};
        if (representative_less_(representative,
                                 inserted.first->second)) {
            inserted.first->second = representative;
            return {ObservationKind::DuplicateRepresentativeImproved,
                    inserted.first->second};
        }
        return {ObservationKind::DuplicateUnchanged,
                inserted.first->second};
    }

    std::optional<Representative> representativeFor(
        const CompleteCanonicalRoute& complete_route) const {
        if (!scope_initialized_) return std::nullopt;
        CompleteCanonicalRoute normalized;
        if (!normalizeCompleteCanonicalRoute(complete_route, normalized))
            return std::nullopt;
        const auto found = representatives_.find(normalized);
        if (found == representatives_.end()) return std::nullopt;
        return found->second;
    }

    void reset() noexcept {
        representatives_.clear();
        route_snapshot_.clear();
        revision_ = 0;
        scope_initialized_ = false;
    }

    bool hasActiveScope() const noexcept { return scope_initialized_; }
    std::size_t size() const noexcept { return representatives_.size(); }

    std::optional<EnvironmentRevision> environmentRevision() const noexcept {
        if (!scope_initialized_) return std::nullopt;
        return revision_;
    }

    const CompleteCanonicalRoute* routeSnapshot() const noexcept {
        return scope_initialized_ ? &route_snapshot_ : nullptr;
    }

 private:
    std::map<CompleteCanonicalRoute, Representative,
             CompleteCanonicalRouteLess>
        representatives_;
    RepresentativeLess representative_less_;
    CompleteCanonicalRoute route_snapshot_;
    EnvironmentRevision revision_ = 0;
    bool scope_initialized_ = false;
};

}  // namespace revision_scoped_exact_route_dedup
}  // namespace f3dgr
#endif  // F3DGR_MATERIALIZATION_PART_2

#if defined(F3DGR_MATERIALIZATION_CANONICAL_CANDIDATE_PAIRS_PART)
// Included inside graph::physical_overflow_trunk_detail at the original call boundary.

inline bool canonicalizeMaterializedCandidatePairs(
    int net_id,
    std::vector<std::pair<int, int>>& pairs,
    unsigned long long* merged_wire_intervals_out = nullptr,
    unsigned long long* merged_via_intervals_out = nullptr) {
    if (net_id < 0 || net_id >= NET_NUM) return false;
    std::vector<MaterializedRoutePairCpu> raw;
    raw.reserve(pairs.size());
    std::set<unsigned long long> input_hbt_keys;
    for (const auto& pair : pairs) {
        if (pair.first < 0 || pair.second < 0 ||
            pair.first >= TOTAL_GRID_SIZE ||
            pair.second >= TOTAL_GRID_SIZE || pair.first == pair.second ||
            !route_pair_geometry_legal_cpu(pair.first, pair.second))
            return false;
        const bool hbt = canonical_route_graph_hbt_pair_cpu(
            net_id, pair.first, pair.second);
        raw.push_back({pair.first, pair.second, hbt});
        if (hbt)
            input_hbt_keys.insert(canonical_route_graph_pair_key_cpu(
                pair.first, pair.second));
    }

    std::vector<MaterializedRoutePairCpu> canonical;
    unsigned long long duplicate_skips = 0;
    unsigned long long merged_wire_intervals = 0;
    unsigned long long merged_via_intervals = 0;
    canonicalize_materialized_route_pairs_cpu(
        raw, canonical, duplicate_skips, merged_wire_intervals,
        merged_via_intervals);

    // The shared materializer intentionally preserves adjacent wire slot
    // boundaries for legacy in-place pattern edits.  This subpass replaces the
    // complete net, so finish the canonical union here: overlap, containment,
    // and adjacency all become one maximal ordinary interval.  Actual HBT
    // pairs bypass both interval groups and retain their exact endpoints.
    using Interval = f3dgr::route_interval::Interval;
    std::map<std::tuple<int, int, int>, std::vector<Interval>> wire_groups;
    std::map<std::tuple<int, int, int>, std::vector<Interval>> via_groups;
    std::vector<MaterializedRoutePairCpu> passthrough;
    for (const auto& pair : canonical) {
        if (pair.p0 < 0 || pair.p1 < 0 || pair.p0 >= TOTAL_GRID_SIZE ||
            pair.p1 >= TOTAL_GRID_SIZE || pair.p0 == pair.p1 ||
            !route_pair_geometry_legal_cpu(pair.p0, pair.p1))
            return false;
        const GridCoord first = IDX_decode(pair.p0);
        const GridCoord second = IDX_decode(pair.p1);
        if (pair.hbt_pair) {
            passthrough.push_back(pair);
            continue;
        }
        if (first.l == second.l &&
            (first.x == second.x || first.y == second.y)) {
            const int orientation = first.x != second.x ? 0 : 1;
            const int fixed = orientation == 0 ? first.y : first.x;
            const int low = orientation == 0
                ? std::min(first.x, second.x)
                : std::min(first.y, second.y);
            const int high = orientation == 0
                ? std::max(first.x, second.x)
                : std::max(first.y, second.y);
            wire_groups[{first.l, orientation, fixed}].push_back(
                {low, high});
            continue;
        }
        if (first.l != second.l && first.x == second.x &&
            first.y == second.y &&
            rsmt_route_node_die_cpu(pair.p0) ==
                rsmt_route_node_die_cpu(pair.p1)) {
            via_groups[{rsmt_route_node_die_cpu(pair.p0), first.x, first.y}]
                .push_back({std::min(first.l, second.l),
                            std::max(first.l, second.l)});
            continue;
        }
        passthrough.push_back(pair);
    }

    std::vector<MaterializedRoutePairCpu> complete = passthrough;
    for (auto& group : wire_groups) {
        const std::size_t raw_count = group.second.size();
        const auto intervals = f3dgr::physical_overflow_trunk::
            canonicalCompleteIntervalUnion(std::move(group.second));
        if (raw_count >= intervals.size())
            merged_wire_intervals +=
                static_cast<unsigned long long>(raw_count - intervals.size());
        const int layer = std::get<0>(group.first);
        const int orientation = std::get<1>(group.first);
        const int fixed = std::get<2>(group.first);
        for (const auto& interval : intervals) {
            int first = -1;
            int second = -1;
            if (orientation == 0) {
                if (!IDX_in_bounds(layer, interval.lo, fixed) ||
                    !IDX_in_bounds(layer, interval.hi, fixed))
                    return false;
                first = IDX(layer, interval.lo, fixed);
                second = IDX(layer, interval.hi, fixed);
            } else {
                if (!IDX_in_bounds(layer, fixed, interval.lo) ||
                    !IDX_in_bounds(layer, fixed, interval.hi))
                    return false;
                first = IDX(layer, fixed, interval.lo);
                second = IDX(layer, fixed, interval.hi);
            }
            if (!route_pair_geometry_legal_cpu(first, second)) return false;
            complete.push_back({first, second, false});
        }
    }
    for (auto& group : via_groups) {
        const std::size_t raw_count = group.second.size();
        const auto intervals = f3dgr::physical_overflow_trunk::
            canonicalCompleteIntervalUnion(std::move(group.second));
        if (raw_count >= intervals.size())
            merged_via_intervals +=
                static_cast<unsigned long long>(raw_count - intervals.size());
        const int x = std::get<1>(group.first);
        const int y = std::get<2>(group.first);
        for (const auto& interval : intervals) {
            if (!IDX_in_bounds(interval.lo, x, y) ||
                !IDX_in_bounds(interval.hi, x, y))
                return false;
            const int first = IDX(interval.lo, x, y);
            const int second = IDX(interval.hi, x, y);
            if (!route_pair_geometry_legal_cpu(first, second)) return false;
            complete.push_back({first, second, false});
        }
    }
    std::sort(complete.begin(), complete.end(),
              [](const MaterializedRoutePairCpu& lhs,
                 const MaterializedRoutePairCpu& rhs) {
                  const auto lhs_key = std::make_tuple(
                      std::min(lhs.p0, lhs.p1), std::max(lhs.p0, lhs.p1),
                      lhs.hbt_pair);
                  const auto rhs_key = std::make_tuple(
                      std::min(rhs.p0, rhs.p1), std::max(rhs.p0, rhs.p1),
                      rhs.hbt_pair);
                  return lhs_key < rhs_key;
              });
    for (std::size_t index = 1; index < complete.size(); ++index) {
        if (canonical_route_graph_pair_key_cpu(
                complete[index - 1].p0, complete[index - 1].p1) ==
            canonical_route_graph_pair_key_cpu(
                complete[index].p0, complete[index].p1))
            return false;
    }
    canonical.swap(complete);

    pairs.clear();
    pairs.reserve(canonical.size());
    std::set<unsigned long long> output_hbt_keys;
    for (const auto& pair : canonical) {
        if (pair.p0 < 0 || pair.p1 < 0 || pair.p0 >= TOTAL_GRID_SIZE ||
            pair.p1 >= TOTAL_GRID_SIZE || pair.p0 == pair.p1 ||
            !route_pair_geometry_legal_cpu(pair.p0, pair.p1))
            return false;
        const bool actual_hbt = canonical_route_graph_hbt_pair_cpu(
            net_id, pair.p0, pair.p1);
        if (actual_hbt != pair.hbt_pair) return false;
        if (actual_hbt)
            output_hbt_keys.insert(canonical_route_graph_pair_key_cpu(
                pair.p0, pair.p1));
        pairs.push_back({pair.p0, pair.p1});
    }
    if (input_hbt_keys != output_hbt_keys) return false;
    if (merged_wire_intervals_out != nullptr)
        *merged_wire_intervals_out = merged_wire_intervals;
    if (merged_via_intervals_out != nullptr)
        *merged_via_intervals_out = merged_via_intervals;
    return !pairs.empty();
}

// Decoded route-pair adapter kept with materialized candidate canonicalization.

inline bool decodedPairs(
    const std::vector<std::pair<int, int>>& pairs,
    std::vector<f3dgr::current_route_logical_tree::RoutePair>& decoded) {
    decoded.clear();
    decoded.reserve(pairs.size());
    for (const auto& pair : pairs) {
        const auto first = decodePoint(pair.first);
        const auto second = decodePoint(pair.second);
        if (first.die < 0 || second.die < 0) return false;
        decoded.push_back({first, second});
    }
    return true;
}
#endif  // F3DGR_MATERIALIZATION_CANONICAL_CANDIDATE_PAIRS_PART

#if defined(F3DGR_MATERIALIZATION_LAYER_COHERENCE_RANK_PART)
// Layer coherence ranking and soft via access contract.
// Pure ranking contract used by construction-time path selection.  Keeping
// this part independent from the routing database lets the fixture exercise
// the exact production tie-breaking rule without constructing an OpenROAD
// design or internal route grid.
static inline bool rsmt_layer_coherence_rank_better_cpu(
    const RsmtLayerCoherenceRankCpu &candidate,
    const RsmtLayerCoherenceRankCpu &best) {
    if (candidate.feasible != best.feasible) return candidate.feasible;
    if (!candidate.feasible) return false;
    if (!std::isfinite(candidate.official_total_overflow_delta)) return false;
    if (!std::isfinite(best.official_total_overflow_delta)) return true;
    const double tof_scale = std::max(
        1.0,
        std::max(std::fabs(candidate.official_total_overflow_delta),
                 std::fabs(best.official_total_overflow_delta)));
    const double tof_tolerance = 1.0e-9 * tof_scale;
    if (candidate.official_total_overflow_delta <
        best.official_total_overflow_delta - tof_tolerance)
        return true;
    if (candidate.official_total_overflow_delta >
        best.official_total_overflow_delta + tof_tolerance)
        return false;
    const double candidate_total =
        candidate.route_resource_cost + candidate.access_resource_cost;
    const double best_total =
        best.route_resource_cost + best.access_resource_cost;
    if (!std::isfinite(candidate_total)) return false;
    if (!std::isfinite(best_total)) return true;
    const double scale = std::max(
        1.0, std::max(std::fabs(candidate_total), std::fabs(best_total)));
    const double tolerance = 1.0e-9 * scale;
    if (candidate_total < best_total - tolerance) return true;
    if (candidate_total > best_total + tolerance) return false;
    if (candidate.access_span_increase != best.access_span_increase)
        return candidate.access_span_increase < best.access_span_increase;
    if (candidate.terminal_leaf_layer_sum !=
        best.terminal_leaf_layer_sum)
        return candidate.terminal_leaf_layer_sum <
               best.terminal_leaf_layer_sum;
    return candidate.stable_index < best.stable_index;
}

// Ordinary-via capacity in the contest input is a pressure proxy, not a
// physical cut-capacity legality map.  Once geometry is valid, a missing proxy
// therefore remains a finite but strongly discouraged resource cost.
static constexpr double kRsmtViaZeroProxyPenaltyCpu = 1.0e7;

static inline double rsmt_soft_via_access_resource_cost_cpu(
    double resource_cost,
    int layer_span) {
    if (layer_span <= 0) return 0.0;
    if (std::isfinite(resource_cost) && resource_cost < 1.0e90)
        return resource_cost;
    return kRsmtViaZeroProxyPenaltyCpu * (double)layer_span;
}

#endif  // F3DGR_MATERIALIZATION_LAYER_COHERENCE_RANK_PART

#if defined(F3DGR_MATERIALIZATION_ROUTE_PAIR_GEOMETRY_PART)
// Route pair accounting and geometry contract.
static inline int route_pair_count_for_net_cpu(int net_id) {
    if (net_id < 0 || net_id >= NET_NUM ||
        net_id + 1 >= (int)pin_cnt_sum_cpu.size() || routes == nullptr)
        return 0;
    int pin_begin = pin_cnt_sum_cpu[net_id];
    int pin_end = pin_cnt_sum_cpu[net_id + 1];
    int pin_cnt = pin_end - pin_begin;
    if (pin_cnt <= 0) return 0;
    int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
    int hi = clamp_route_head_cpu(net_routes, pin_cnt);
    return max(0, (hi - 1) / 2);
}

static inline bool high_fanout_simple_pattern_net_cpu(int net_id) {
    if (!ENABLE_HIGH_FANOUT_SIMPLE_PATTERN ||
        net_id < 0 || net_id >= NET_NUM || net_id >= (int)nets.size())
        return false;
    const auto &n = nets[net_id];
    int pin_threshold = max(2, HIGH_FANOUT_SIMPLE_PATTERN_PIN_THRESHOLD);
    int hbt_threshold = max(1, HIGH_FANOUT_SIMPLE_PATTERN_HBT_THRESHOLD);
    int route_pair_threshold =
        max(1, HIGH_FANOUT_SIMPLE_PATTERN_ROUTE_PAIR_THRESHOLD);
    if ((int)n.pins.size() >= pin_threshold) return true;
    if ((int)n.selected_hbt_edges.size() >= hbt_threshold) return true;
    if (n.original_net_id >= 0 && n.original_net_id < (int)db::nets.size() &&
        (int)db::nets[n.original_net_id].pins.size() >= pin_threshold)
        return true;
    return route_pair_count_for_net_cpu(net_id) >= route_pair_threshold;
}


#ifndef F3DGR_SPARSE_MSMD_ADAPTER_TEST_STUBS
static inline bool route_pair_geometry_legal_cpu(int a, int b) {
    if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE || b >= TOTAL_GRID_SIZE)
        return false;
    if (a == b) return true;
    GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
    if (ca.l == cb.l) {
        if (!IDX_in_bounds(ca.l, ca.x, ca.y) ||
            !IDX_in_bounds(cb.l, cb.x, cb.y))
            return false;
        if (ca.x != cb.x && ca.y != cb.y) return false;
        int dir = (ca.l & 1) ^ DIR;
        if (ca.x != cb.x) return dir == 0;
        if (ca.y != cb.y) return dir == 1;
        return true;
    }
    int lo = min(ca.l, cb.l), hi = max(ca.l, cb.l);
    if (!isLegalLayerIntervalUnified(lo, hi)) return false;
    if (ca.x == cb.x && ca.y == cb.y) {
        for (int l = lo; l < hi; ++l) {
            if (!IDX_in_bounds(l, ca.x, ca.y)) return false;
            if (isDieCrossingAdjacent(l, l + 1) &&
                !isLegalOffsetHBTEdge(l, ca.x, ca.y, ca.x, ca.y))
                return false;
        }
        return true;
    }
    if (hi != lo + 1 || !isDieCrossingAdjacent(lo, hi)) return false;
    int lower_x = ca.l == lo ? ca.x : cb.x;
    int lower_y = ca.l == lo ? ca.y : cb.y;
    int upper_x = ca.l == lo ? cb.x : ca.x;
    int upper_y = ca.l == lo ? cb.y : ca.y;
    return isLegalOffsetHBTEdge(lo, lower_x, lower_y, upper_x, upper_y);
}

#endif  // F3DGR_SPARSE_MSMD_ADAPTER_TEST_STUBS

#endif  // F3DGR_MATERIALIZATION_ROUTE_PAIR_GEOMETRY_PART

#if defined(F3DGR_MATERIALIZATION_ROUTE_SLOT_PUBLICATION_PART)
// Serialized route slot replacement and canonicalization.
static inline void append_compressed_path_pairs_cpu(
    const vector<int> &path,
    vector<pair<int, int>> &pairs) {
    if (path.size() < 2) return;
    auto can_extend = [] (int start, int prev, int next) {
        if (start == next ||
            !route_pair_geometry_legal_cpu(prev, next) ||
            !route_pair_geometry_legal_cpu(start, next))
            return false;
        GridCoord cs = IDX_decode(start);
        GridCoord cp = IDX_decode(prev);
        GridCoord cn = IDX_decode(next);
        if (cs.l == cp.l && cp.l == cn.l) {
            if (cs.y == cp.y && cp.y == cn.y && cs.x != cp.x &&
                cp.x != cn.x) {
                long long d0 = (long long)cp.x - cs.x;
                long long d1 = (long long)cn.x - cp.x;
                return (d0 > 0 && d1 > 0) || (d0 < 0 && d1 < 0);
            }
            if (cs.x == cp.x && cp.x == cn.x && cs.y != cp.y &&
                cp.y != cn.y) {
                long long d0 = (long long)cp.y - cs.y;
                long long d1 = (long long)cn.y - cp.y;
                return (d0 > 0 && d1 > 0) || (d0 < 0 && d1 < 0);
            }
            return false;
        }
        if (cs.x == cp.x && cp.x == cn.x &&
            cs.y == cp.y && cp.y == cn.y &&
            cs.l != cp.l && cp.l != cn.l) {
            long long d0 = (long long)cp.l - cs.l;
            long long d1 = (long long)cn.l - cp.l;
            return (d0 > 0 && d1 > 0) || (d0 < 0 && d1 < 0);
        }
        return false;
    };
    int run_start = -1;
    int run_prev = -1;
    auto flush_run = [&] () {
        if (run_start >= 0 && run_prev >= 0 && run_start != run_prev)
            pairs.push_back({run_start, run_prev});
        run_start = -1;
        run_prev = -1;
    };
    for (int i = 0; i + 1 < (int)path.size(); ++i) {
        int a = path[i], b = path[i + 1];
        if (a == b) continue;
        if (!route_pair_geometry_legal_cpu(a, b)) {
            flush_run();
            continue;
        }
        if (run_start < 0) {
            run_start = a;
            run_prev = b;
            continue;
        }
        if (run_prev == a && can_extend(run_start, run_prev, b)) {
            run_prev = b;
            continue;
        }
        flush_run();
        run_start = a;
        run_prev = b;
    }
    flush_run();
}

static inline bool replace_route_slot_with_pairs_cpu(
    int *net_routes,
    unsigned char *net_routes_demand,
    int cap,
    int &hi,
    int slot,
    int net_id,
    unsigned char demand_factor,
    const vector<pair<int, int>> &pairs) {
    if (slot < 1 || slot + 1 >= hi) return false;
    for (const auto &p : pairs)
        if (!route_pair_geometry_legal_cpu(p.first, p.second))
            return false;
    int extra_slots = (int)pairs.size() * 2 - 2;
    if (hi + extra_slots < 1 || hi + extra_slots > cap) {
        route_segment_append_fail_count++;
        return false;
    }
    if (extra_slots >= 0) {
        for (int k = hi - 1; k >= slot + 2; --k) {
            net_routes[k + extra_slots] = net_routes[k];
            net_routes_demand[k + extra_slots] = net_routes_demand[k];
        }
    } else {
        for (int k = slot + 2; k < hi; ++k) {
            net_routes[k + extra_slots] = net_routes[k];
            net_routes_demand[k + extra_slots] = net_routes_demand[k];
        }
    }
    for (int np = 0; np < (int)pairs.size(); ++np) {
        int out = slot + 2 * np;
        net_routes[out] = pairs[np].first;
        net_routes[out + 1] = pairs[np].second;
        net_routes_demand[out] = route_pair_openroad_demand_factor_cpu(
            net_id, pairs[np].first, pairs[np].second, demand_factor);
    }
    hi += extra_slots;
    net_routes[0] = hi;
    return true;
}

static inline bool build_route_slot_replaced_pairs_cpu(
    const int *net_routes,
    int cap,
    int hi,
    int slot,
    const vector<pair<int, int>> &replacement_pairs,
    vector<pair<int, int>> &route_pairs_after,
    bool record_capacity_failure = true) {
    route_pairs_after.clear();
    if (slot < 1 || slot + 1 >= hi) return false;
    int out_pairs = 0;
    route_pairs_after.reserve(max(0, (hi - 1) / 2 - 1 +
                                     (int)replacement_pairs.size()));
    for (int i = 1; i + 1 < hi; i += 2) {
        if (i == slot) {
            for (const auto &p : replacement_pairs) {
                if (!route_pair_geometry_legal_cpu(p.first, p.second))
                    return false;
                route_pairs_after.push_back(p);
                out_pairs++;
            }
        } else {
            int p0 = net_routes[i], p1 = net_routes[i + 1];
            if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
                p1 >= TOTAL_GRID_SIZE)
                continue;
            if (!route_pair_geometry_legal_cpu(p0, p1)) continue;
            route_pairs_after.push_back({p0, p1});
            out_pairs++;
        }
    }
    int new_hi = 1 + 2 * out_pairs;
    if (new_hi > cap) {
        if (record_capacity_failure) route_segment_append_fail_count++;
        route_pairs_after.clear();
        return false;
    }
    return !route_pairs_after.empty();
}

static inline bool build_route_slots_replaced_pairs_cpu(
    const int *net_routes,
    int cap,
    int hi,
    const vector<int> &replace_slots_in,
    const vector<pair<int, int>> &replacement_pairs,
    vector<pair<int, int>> &route_pairs_after,
    bool record_capacity_failure = true) {
    route_pairs_after.clear();
    if (hi < 1 || hi > cap || replace_slots_in.empty()) return false;
    vector<int> replace_slots = replace_slots_in;
    sort(replace_slots.begin(), replace_slots.end());
    replace_slots.erase(unique(replace_slots.begin(), replace_slots.end()),
                        replace_slots.end());
    for (int slot : replace_slots)
        if (slot < 1 || slot + 1 >= hi || ((slot - 1) & 1) != 0)
            return false;
    for (const auto &p : replacement_pairs)
        if (!route_pair_geometry_legal_cpu(p.first, p.second))
            return false;

    int replace_pos = 0;
    int out_pairs = 0;
    route_pairs_after.reserve(max(0, (hi - 1) / 2 -
                                     (int)replace_slots.size() +
                                     (int)replacement_pairs.size()));
    for (int i = 1; i + 1 < hi; i += 2) {
        while (replace_pos < (int)replace_slots.size() &&
               replace_slots[replace_pos] < i)
            replace_pos++;
        if (replace_pos < (int)replace_slots.size() &&
            replace_slots[replace_pos] == i)
            continue;
        int p0 = net_routes[i], p1 = net_routes[i + 1];
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
            p1 >= TOTAL_GRID_SIZE)
            continue;
        if (!route_pair_geometry_legal_cpu(p0, p1)) continue;
        route_pairs_after.push_back({p0, p1});
        out_pairs++;
    }
    for (const auto &p : replacement_pairs) {
        route_pairs_after.push_back(p);
        out_pairs++;
    }
    int new_hi = 1 + 2 * out_pairs;
    if (new_hi > cap) {
        if (record_capacity_failure) route_segment_append_fail_count++;
        route_pairs_after.clear();
        return false;
    }
    return !route_pairs_after.empty();
}

static inline bool replace_route_slots_with_pairs_cpu(
    int *net_routes,
    unsigned char *net_routes_demand,
    int cap,
    int &hi,
    const vector<int> &replace_slots_in,
    int net_id,
    unsigned char demand_factor,
    const vector<pair<int, int>> &replacement_pairs) {
    if (hi < 1 || hi > cap || replace_slots_in.empty()) return false;
    vector<int> replace_slots = replace_slots_in;
    sort(replace_slots.begin(), replace_slots.end());
    replace_slots.erase(unique(replace_slots.begin(), replace_slots.end()),
                        replace_slots.end());
    for (int slot : replace_slots)
        if (slot < 1 || slot + 1 >= hi || ((slot - 1) & 1) != 0)
            return false;
    for (const auto &p : replacement_pairs)
        if (!route_pair_geometry_legal_cpu(p.first, p.second))
            return false;

    vector<int> new_routes;
    vector<unsigned char> new_demands;
    new_routes.reserve(cap);
    new_demands.reserve(cap);
    new_routes.push_back(1);
    new_demands.push_back(0);

    int replace_pos = 0;
    for (int i = 1; i + 1 < hi; i += 2) {
        while (replace_pos < (int)replace_slots.size() &&
               replace_slots[replace_pos] < i)
            replace_pos++;
        if (replace_pos < (int)replace_slots.size() &&
            replace_slots[replace_pos] == i)
            continue;
        int p0 = net_routes[i], p1 = net_routes[i + 1];
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
            p1 >= TOTAL_GRID_SIZE)
            continue;
        if (!route_pair_geometry_legal_cpu(p0, p1)) continue;
        new_routes.push_back(p0);
        new_routes.push_back(p1);
        new_demands.push_back(route_pair_openroad_demand_factor_cpu(
            net_id, p0, p1, net_routes_demand[i]));
        new_demands.push_back(0);
    }
    for (const auto &p : replacement_pairs) {
        new_routes.push_back(p.first);
        new_routes.push_back(p.second);
        new_demands.push_back(route_pair_openroad_demand_factor_cpu(
            net_id, p.first, p.second, demand_factor));
        new_demands.push_back(0);
    }
    if ((int)new_routes.size() > cap) {
        route_segment_append_fail_count++;
        return false;
    }
    int new_hi = (int)new_routes.size();
    new_routes[0] = new_hi;
    for (int i = 0; i < new_hi; ++i) {
        net_routes[i] = new_routes[i];
        net_routes_demand[i] = new_demands[i];
    }
    for (int i = new_hi; i < hi && i < cap; ++i) {
        net_routes[i] = 0;
        net_routes_demand[i] = 0;
    }
    hi = new_hi;
    return true;
}

static inline bool append_route_pair_cpu(
    int *net_routes,
    unsigned char *net_routes_demand,
    int cap,
    int &hi,
    int net_id,
    unsigned char demand_factor,
    int p0,
    int p1) {
    if (!route_pair_geometry_legal_cpu(p0, p1)) return false;
    if (hi < 1) hi = 1;
    if (hi + 1 >= cap) {
        route_segment_append_fail_count++;
        return false;
    }
    net_routes[hi] = p0;
    net_routes[hi + 1] = p1;
    net_routes_demand[hi] = route_pair_openroad_demand_factor_cpu(
        net_id, p0, p1, demand_factor);
    net_routes_demand[hi + 1] = 0;
    hi += 2;
    net_routes[0] = hi;
    return true;
}

static inline int canonicalize_materialized_route_segments_cpu(
    bool verbose = true,
    bool rebuild_after = true) {
    if (NET_NUM <= 0 || routes == nullptr || routes_demand == nullptr)
        return 0;
    struct WireIntervalCpu {
        int pair_idx = -1;
        int lo = 0;
        int hi = 0;
        unsigned char demand = 0;
    };
    long long removed_total = 0;
    long long exact_total = 0;
    long long contained_total = 0;
    long long merged_total = 0;
    int changed_nets = 0;
    for (int net_id = 0; net_id < NET_NUM; ++net_id) {
        int pin_begin = pin_cnt_sum_cpu[net_id];
        int pin_end = pin_cnt_sum_cpu[net_id + 1];
        int pin_cnt = pin_end - pin_begin;
        if (pin_cnt <= 0) continue;
        int cap = max(1, pin_cnt * (int)ROUTE_PER_PIN);
        int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
        unsigned char *net_routes_demand =
            routes_demand + pin_begin * ROUTE_PER_PIN;
        int hi = clamp_route_head_cpu(net_routes, pin_cnt);
        if (hi <= 3) continue;

        unordered_map<long long, vector<WireIntervalCpu>> groups;
        groups.reserve(hi / 2 + 1);
        vector<unsigned char> remove_pair((hi + 1) / 2, 0);
        for (int i = 1; i + 1 < hi; i += 2) {
            int p0 = net_routes[i], p1 = net_routes[i + 1];
            if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
                p1 >= TOTAL_GRID_SIZE)
                continue;
            GridCoord c0 = IDX_decode(p0), c1 = IDX_decode(p1);
            if (c0.l != c1.l) continue;
            if (c0.x == c1.x && c0.y == c1.y) continue;
            if (c0.x != c1.x && c0.y != c1.y) continue;
            int axis = (c0.x != c1.x) ? 0 : 1;
            int fixed = axis == 0 ? c0.y : c0.x;
            int lo = axis == 0 ? min(c0.x, c1.x) : min(c0.y, c1.y);
            int seg_hi = axis == 0 ? max(c0.x, c1.x) : max(c0.y, c1.y);
            if (seg_hi <= lo) continue;
            long long key = (((long long)c0.l * 2LL + axis) << 32) |
                            (unsigned int)fixed;
            groups[key].push_back({(i - 1) / 2, lo, seg_hi,
                                   max<unsigned char>(1, net_routes_demand[i])});
        }

        long long removed_net = 0;
        long long exact_net = 0;
        long long contained_net = 0;
        long long merged_net = 0;
        for (auto &kv : groups) {
            vector<WireIntervalCpu> &v = kv.second;
            if (v.size() <= 1) continue;
            sort(v.begin(), v.end(), [] (const WireIntervalCpu &a,
                                          const WireIntervalCpu &b) {
                if (a.lo != b.lo) return a.lo < b.lo;
                if (a.hi != b.hi) return a.hi > b.hi;
                if (a.demand != b.demand) return a.demand > b.demand;
                return a.pair_idx < b.pair_idx;
            });
            vector<WireIntervalCpu> kept;
            kept.reserve(v.size());
            for (const WireIntervalCpu &cur : v) {
                bool redundant = false;
                bool exact = false;
                for (const WireIntervalCpu &prev : kept) {
                    if (prev.lo <= cur.lo && prev.hi >= cur.hi &&
                        prev.demand >= cur.demand) {
                        redundant = true;
                        exact = (prev.lo == cur.lo && prev.hi == cur.hi);
                        break;
                    }
                }
                if (redundant) {
                    if (cur.pair_idx >= 0 &&
                        cur.pair_idx < (int)remove_pair.size() &&
                        remove_pair[cur.pair_idx] == 0) {
                        remove_pair[cur.pair_idx] = 1;
                        removed_net++;
                        if (exact) exact_net++;
                        else contained_net++;
                    }
                } else {
                    kept.push_back(cur);
                }
            }
        }
        if (removed_net <= 0) continue;

        int out = 1;
        for (int i = 1; i + 1 < hi; i += 2) {
            int pair_idx = (i - 1) / 2;
            if (pair_idx >= 0 && pair_idx < (int)remove_pair.size() &&
                remove_pair[pair_idx])
                continue;
            if (out != i) {
                net_routes[out] = net_routes[i];
                net_routes[out + 1] = net_routes[i + 1];
                net_routes_demand[out] = net_routes_demand[i];
                net_routes_demand[out + 1] = net_routes_demand[i + 1];
            }
            out += 2;
        }
        for (int i = out; i < hi && i < cap; ++i) {
            net_routes[i] = 0;
            net_routes_demand[i] = 0;
        }
        net_routes[0] = out;
        canonical_route_graph_mark_dirty_net_cpu(net_id);
        if (net_id >= 0 && net_id < (int)nets.size())
            mark_three_d_route_state_dirty_db_net_cpu(nets[net_id].original_net_id);
        changed_nets++;
        removed_total += removed_net;
        exact_total += exact_net;
        contained_total += contained_net;
        merged_total += merged_net;
    }
    if (removed_total > 0) {
        hostSynchronize();
        mark_three_d_route_slots_mutated_cpu("route_tree_prune");
        if (rebuild_after)
            rebuild_authoritative_demand_from_current_routes();
    }
    if (verbose && removed_total > 0)
        printf("    [route-tree-prune] redundant_same_net_wires removed=%lld exact=%lld contained=%lld merged_adjacent=%lld changed_nets=%d\n",
               removed_total, exact_total, contained_total, merged_total,
               changed_nets);
    return (int)min<long long>(removed_total, INT_MAX);
}

static inline bool host_is_routable_edge(int l, int x, int y) {
    if (l < 0 || l >= L || !IDX_in_bounds(l, x, y)) return false;
    int dir = l & 1 ^ DIR;
    return (dir == 0 && x + 1 < layer_X[l]) || (dir == 1 && y + 1 < layer_Y[l]);
}

#endif  // F3DGR_MATERIALIZATION_ROUTE_SLOT_PUBLICATION_PART

#if defined(F3DGR_MATERIALIZATION_RSMT_LAYER_GEOMETRY_PART)
// RSMT physical layer direction and die interval geometry.
static inline int full_stack_layer_dir_cpu(int l) {
    return (l & 1) ^ DIR;
}

static inline bool full_stack_same_die_layer_cpu(int a, int b) {
    return three_d_enabled && three_d_layer_to_die != nullptr &&
           a >= 0 && b >= 0 && a < L && b < L &&
           three_d_layer_to_die[a] == three_d_layer_to_die[b];
}

static inline bool rsmt_same_die_layer_interval_cpu(int a, int b) {
    return full_stack_same_die_layer_cpu(a, b) &&
           hbtCostIfTraverseDie(a, b) == 0 &&
           isLegalLayerIntervalUnified(min(a, b), max(a, b));
}

static inline int rsmt_route_node_die_cpu(int node) {
    if (node < 0 || node >= TOTAL_GRID_SIZE ||
        three_d_layer_to_die == nullptr)
        return -1;
    GridCoord gc = IDX_decode(node);
    if (gc.l < 0 || gc.l >= L) return -1;
    return three_d_layer_to_die[gc.l];
}

#endif  // F3DGR_MATERIALIZATION_RSMT_LAYER_GEOMETRY_PART

#if defined(F3DGR_MATERIALIZATION_RSMT_PATH_GEOMETRY_PART)
// RSMT physical layer choice and L/Z detour paths.
static inline vector<int> rsmt_layers_for_dir_same_die_cpu(
    int seed_l,
    int dir) {
    vector<int> layers;
    if (seed_l < 0 || seed_l >= L || dir < 0 || dir > 1 ||
        three_d_layer_to_die == nullptr)
        return layers;
    for (int l = 0; l < L; ++l) {
        if (!full_stack_same_die_layer_cpu(seed_l, l)) continue;
        if (full_stack_layer_dir_cpu(l) != dir) continue;
        layers.push_back(l);
    }
    sort(layers.begin(), layers.end(), [seed_l] (int a, int b) {
        int da = abs(a - seed_l), db = abs(b - seed_l);
        if (da != db) return da < db;
        return a < b;
    });
    return layers;
}

static inline int choose_physical_layer_for_rsmt_dir_cpu(
    int seed_l,
    int dir,
    int x,
    int y) {
    if (seed_l < 0 || seed_l >= L || dir < 0 || dir > 1) return -1;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    auto usable = [&] (int l) {
        if (l < 0 || l >= L || full_stack_layer_dir_cpu(l) != dir ||
            !full_stack_same_die_layer_cpu(seed_l, l) ||
            !IDX_in_bounds(l, x, y))
            return false;
        int idx = IDX(l, x, y);
        return idx >= 0 && idx < TOTAL_GRID_SIZE && cache.routable[idx] != 0;
    };
    if (usable(seed_l)) return seed_l;
    for (int radius = 1; radius < L; ++radius) {
        int cands[2] = {seed_l - radius, seed_l + radius};
        for (int l : cands)
            if (usable(l)) return l;
    }
    return -1;
}

static inline int choose_congestion_aware_physical_layer_for_rsmt_dir_cpu(
    int seed_l,
    int dir,
    int x0,
    int y0,
    int x1,
    int y1,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx) {
    if (seed_l < 0 || seed_l >= L || dir < 0 || dir > 1)
        return -1;
    vector<int> layers = rsmt_layers_for_dir_same_die_cpu(seed_l, dir);
    if (layers.empty())
        return choose_physical_layer_for_rsmt_dir_cpu(seed_l, dir, x0, y0);
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    int best_l = -1;
    double best_score = 1.0e100;
    for (int l : layers) {
        if (!IDX_in_bounds(l, x0, y0) || !IDX_in_bounds(l, x1, y1))
            continue;
        int idx0 = IDX(l, x0, y0);
        if (idx0 < 0 || idx0 >= TOTAL_GRID_SIZE || !cache.routable[idx0])
            continue;
        double score = layer_ctx != nullptr && layer_ctx->ready()
            ? layer_ctx->segment_score(l, x0, y0, x1, y1, 1.0)
            : 0.0;
        // Match score_path(): promoting one layer creates one extra
        // via-access step at the segment endpoint.  The old 500-point term
        // was negligible next to the 1e6-scaled congestion score.
        score += rsmt_via_access_penalty_cpu() * (double)abs(l - seed_l);
        if (score < best_score - 1e-9 ||
            (fabs(score - best_score) <= 1e-9 &&
             (best_l < 0 || abs(l - seed_l) < abs(best_l - seed_l)))) {
            best_score = score;
            best_l = l;
        }
    }
    return best_l;
}

static inline bool rsmt_compact_and_validate_path_cpu(vector<int> &path) {
    path.erase(unique(path.begin(), path.end()), path.end());
    if (path.size() < 2) return false;
    for (size_t i = 1; i < path.size(); ++i) {
        int a = path[i - 1], b = path[i];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE || b >= TOTAL_GRID_SIZE)
            return false;
        if (!route_pair_geometry_legal_cpu(a, b)) return false;
        if (rsmt_route_node_die_cpu(a) != rsmt_route_node_die_cpu(b))
            return false;
    }
    return true;
}

static inline bool build_rsmt_z_detour_path_cpu(
    int main_l,
    int perp_l,
    int x0,
    int y0,
    int x1,
    int y1,
    int offset,
    vector<int> &path) {
    path.clear();
    if (main_l < 0 || main_l >= L || perp_l < 0 || perp_l >= L ||
        !rsmt_same_die_layer_interval_cpu(main_l, perp_l))
        return false;
    bool horizontal = x0 != x1 && y0 == y1;
    bool vertical = y0 != y1 && x0 == x1;
    if (!horizontal && !vertical) return false;
    if (horizontal) {
        int detour_y = y0 + offset;
        if (!IDX_in_bounds(main_l, x0, y0) ||
            !IDX_in_bounds(perp_l, x0, y0) ||
            !IDX_in_bounds(perp_l, x0, detour_y) ||
            !IDX_in_bounds(main_l, x0, detour_y) ||
            !IDX_in_bounds(main_l, x1, detour_y) ||
            !IDX_in_bounds(perp_l, x1, detour_y) ||
            !IDX_in_bounds(perp_l, x1, y1) ||
            !IDX_in_bounds(main_l, x1, y1))
            return false;
        path = {
            IDX(main_l, x0, y0),
            IDX(perp_l, x0, y0),
            IDX(perp_l, x0, detour_y),
            IDX(main_l, x0, detour_y),
            IDX(main_l, x1, detour_y),
            IDX(perp_l, x1, detour_y),
            IDX(perp_l, x1, y1),
            IDX(main_l, x1, y1)
        };
    } else {
        int detour_x = x0 + offset;
        if (!IDX_in_bounds(main_l, x0, y0) ||
            !IDX_in_bounds(perp_l, x0, y0) ||
            !IDX_in_bounds(perp_l, detour_x, y0) ||
            !IDX_in_bounds(main_l, detour_x, y0) ||
            !IDX_in_bounds(main_l, detour_x, y1) ||
            !IDX_in_bounds(perp_l, detour_x, y1) ||
            !IDX_in_bounds(perp_l, x1, y1) ||
            !IDX_in_bounds(main_l, x1, y1))
            return false;
        path = {
            IDX(main_l, x0, y0),
            IDX(perp_l, x0, y0),
            IDX(perp_l, detour_x, y0),
            IDX(main_l, detour_x, y0),
            IDX(main_l, detour_x, y1),
            IDX(perp_l, detour_x, y1),
            IDX(perp_l, x1, y1),
            IDX(main_l, x1, y1)
        };
    }
    return rsmt_compact_and_validate_path_cpu(path);
}

static inline bool build_rsmt_shifted_z_detour_path_cpu(
    int main_l,
    int perp_l,
    int x0,
    int y0,
    int x1,
    int y1,
    int offset,
    int access,
    vector<int> &path) {
    path.clear();
    if (main_l < 0 || main_l >= L || perp_l < 0 || perp_l >= L ||
        access <= 0 || !rsmt_same_die_layer_interval_cpu(main_l, perp_l))
        return false;
    bool horizontal = x0 != x1 && y0 == y1;
    bool vertical = y0 != y1 && x0 == x1;
    if (!horizontal && !vertical) return false;
    if (horizontal) {
        int len = abs(x1 - x0);
        if (2 * access >= len) return false;
        int sx = x1 >= x0 ? 1 : -1;
        int enter_x = x0 + sx * access;
        int exit_x = x1 - sx * access;
        int detour_y = y0 + offset;
        if ((sx > 0 && enter_x >= exit_x) ||
            (sx < 0 && enter_x <= exit_x))
            return false;
        if (!IDX_in_bounds(main_l, x0, y0) ||
            !IDX_in_bounds(main_l, enter_x, y0) ||
            !IDX_in_bounds(perp_l, enter_x, y0) ||
            !IDX_in_bounds(perp_l, enter_x, detour_y) ||
            !IDX_in_bounds(main_l, enter_x, detour_y) ||
            !IDX_in_bounds(main_l, exit_x, detour_y) ||
            !IDX_in_bounds(perp_l, exit_x, detour_y) ||
            !IDX_in_bounds(perp_l, exit_x, y1) ||
            !IDX_in_bounds(main_l, exit_x, y1) ||
            !IDX_in_bounds(main_l, x1, y1))
            return false;
        path = {
            IDX(main_l, x0, y0),
            IDX(main_l, enter_x, y0),
            IDX(perp_l, enter_x, y0),
            IDX(perp_l, enter_x, detour_y),
            IDX(main_l, enter_x, detour_y),
            IDX(main_l, exit_x, detour_y),
            IDX(perp_l, exit_x, detour_y),
            IDX(perp_l, exit_x, y1),
            IDX(main_l, exit_x, y1),
            IDX(main_l, x1, y1)
        };
    } else {
        int len = abs(y1 - y0);
        if (2 * access >= len) return false;
        int sy = y1 >= y0 ? 1 : -1;
        int enter_y = y0 + sy * access;
        int exit_y = y1 - sy * access;
        int detour_x = x0 + offset;
        if ((sy > 0 && enter_y >= exit_y) ||
            (sy < 0 && enter_y <= exit_y))
            return false;
        if (!IDX_in_bounds(main_l, x0, y0) ||
            !IDX_in_bounds(main_l, x0, enter_y) ||
            !IDX_in_bounds(perp_l, x0, enter_y) ||
            !IDX_in_bounds(perp_l, detour_x, enter_y) ||
            !IDX_in_bounds(main_l, detour_x, enter_y) ||
            !IDX_in_bounds(main_l, detour_x, exit_y) ||
            !IDX_in_bounds(perp_l, detour_x, exit_y) ||
            !IDX_in_bounds(perp_l, x1, exit_y) ||
            !IDX_in_bounds(main_l, x1, exit_y) ||
            !IDX_in_bounds(main_l, x1, y1))
            return false;
        path = {
            IDX(main_l, x0, y0),
            IDX(main_l, x0, enter_y),
            IDX(perp_l, x0, enter_y),
            IDX(perp_l, detour_x, enter_y),
            IDX(main_l, detour_x, enter_y),
            IDX(main_l, detour_x, exit_y),
            IDX(perp_l, detour_x, exit_y),
            IDX(perp_l, x1, exit_y),
            IDX(main_l, x1, exit_y),
            IDX(main_l, x1, y1)
        };
    }
    return rsmt_compact_and_validate_path_cpu(path);
}

static inline bool build_rsmt_l_path_cpu(
    int first_l,
    int second_l,
    int x0,
    int y0,
    int x1,
    int y1,
    int first_dir,
    vector<int> &path) {
    path.clear();
    if (first_l < 0 || first_l >= L || second_l < 0 || second_l >= L ||
        !rsmt_same_die_layer_interval_cpu(first_l, second_l))
        return false;
    int bx = first_dir == 0 ? x1 : x0;
    int by = first_dir == 0 ? y0 : y1;
    if (!IDX_in_bounds(first_l, x0, y0) ||
        !IDX_in_bounds(first_l, bx, by) ||
        !IDX_in_bounds(second_l, bx, by) ||
        !IDX_in_bounds(second_l, x1, y1))
        return false;
    path = {
        IDX(first_l, x0, y0),
        IDX(first_l, bx, by),
        IDX(second_l, bx, by),
        IDX(second_l, x1, y1)
    };
    return rsmt_compact_and_validate_path_cpu(path);
}

static constexpr int kRsmtInitialMaterializationAuditTopKCpu = 4;

static inline bool rsmt_initial_materialization_candidate_trace_enabled_cpu() {
    return LOG &&
           [] { static const bool v = std::getenv("MYGR_TRACE_INITIAL_MATERIALIZATION_CANDIDATES") != nullptr; return v; }();
}

static inline bool rsmt_initial_materialization_topk_audit_enabled_cpu() {
    return LOG &&
           [] { static const bool v = std::getenv("MYGR_AUDIT_INITIAL_MATERIALIZATION_TOPK") != nullptr; return v; }();
}

#endif  // F3DGR_MATERIALIZATION_RSMT_PATH_GEOMETRY_PART

#if defined(F3DGR_MATERIALIZATION_RSMT_PATH_SELECTION_PART)
// RSMT complete-path scoring, candidate ranking and oracle switches.
static inline bool rsmt_initial_materialization_layer_oracle_enabled_cpu() {
    return LOG &&
           [] { static const bool v = std::getenv("MYGR_AUDIT_INITIAL_MATERIALIZATION_LAYER_ORACLE") != nullptr; return v; }();
}

static inline bool rsmt_initial_materialization_small_tree_oracle_enabled_cpu() {
    return LOG &&
           [] { static const bool v = std::getenv("MYGR_AUDIT_INITIAL_MATERIALIZATION_SMALL_TREE_ORACLE") != nullptr; return v; }();
}

static inline bool rsmt_initial_materialization_edge_order_oracle_enabled_cpu() {
    return LOG &&
           [] { static const bool v = std::getenv("MYGR_AUDIT_INITIAL_MATERIALIZATION_EDGE_ORDER_ORACLE") != nullptr; return v; }();
}

static inline bool rsmt_initial_materialization_fallback_oracle_enabled_cpu() {
    return LOG &&
           [] { static const bool v = std::getenv("MYGR_AUDIT_INITIAL_MATERIALIZATION_FALLBACK_ORACLE") != nullptr; return v; }();
}

static inline bool choose_congestion_aware_rsmt_path_cpu(
    int seed_l,
    int u2d,
    int v2d,
    vector<int> &path,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    RsmtPhysicalPathModeCpu path_mode =
        RsmtPhysicalPathModeCpu::ReliefFallback,
    const RsmtPathEndpointAccessCostFnCpu *endpoint_access_cost = nullptr,
    const RsmtPathEndpointLayerHintsCpu *endpoint_layer_hints = nullptr,
    const RsmtInitialMaterializationCandidateTraceContextCpu *trace_ctx =
        nullptr) {
    path.clear();
    if (!three_d_enabled || three_d_layer_to_die == nullptr ||
        seed_l < 0 || seed_l >= L || u2d < 0 || v2d < 0)
        return false;
    int x0 = XY_KEY_x(u2d), y0 = XY_KEY_y(u2d);
    int x1 = XY_KEY_x(v2d), y1 = XY_KEY_y(v2d);
    if (!IDX_in_bounds(seed_l, x0, y0) ||
        !IDX_in_bounds(seed_l, x1, y1) ||
        (x0 == x1 && y0 == y1))
        return false;

    vector<vector<int>> compact_candidates;
    vector<vector<int>> relief_candidates;
    vector<vector<int>> compact_overtarget_audit_detours;
    vector<RsmtPhysicalCandidateSourceCpu> compact_candidate_sources;
    vector<RsmtPhysicalCandidateSourceCpu> relief_candidate_sources;
    vector<int> tmp;
    auto add_candidate = [&] (
        vector<vector<int>> &bucket,
        vector<RsmtPhysicalCandidateSourceCpu> &bucket_sources,
        RsmtPhysicalCandidateSourceCpu source,
        vector<int> cand) -> bool {
        if (!rsmt_compact_and_validate_path_cpu(cand)) return false;
        if (layer_ctx != nullptr && layer_ctx->ready() &&
            !layer_ctx->path_has_positive_capacity(cand))
            return false;
        if (find(bucket.begin(), bucket.end(), cand) != bucket.end())
            return false;
        bucket.push_back(std::move(cand));
        bucket_sources.push_back(source);
        if (layer_ctx != nullptr)
            layer_ctx->record_candidate_source(source);
        return true;
    };
    auto direct_layer_candidates = [&] (
        int dir,
        int sx,
        int sy,
        int ex,
        int ey,
        bool use_start_hints,
        bool use_end_hints) {
        vector<int> layers;
        auto add_layer = [&] (int l) {
            if (l < 0 || l >= L ||
                full_stack_layer_dir_cpu(l) != dir ||
                !full_stack_same_die_layer_cpu(seed_l, l) ||
                !IDX_in_bounds(l, sx, sy) ||
                !IDX_in_bounds(l, ex, ey) ||
                find(layers.begin(), layers.end(), l) != layers.end())
                return;
            layers.push_back(l);
        };
        add_layer(choose_congestion_aware_physical_layer_for_rsmt_dir_cpu(
            seed_l, dir, sx, sy, ex, ey, layer_ctx));
        bool prefer_lowest = false;
        if (endpoint_layer_hints != nullptr) {
            if (use_start_hints) {
                for (int l : endpoint_layer_hints->start_layers)
                    add_layer(l);
                prefer_lowest = prefer_lowest ||
                    endpoint_layer_hints->start_terminal_leaf;
            }
            if (use_end_hints) {
                for (int l : endpoint_layer_hints->end_layers)
                    add_layer(l);
                prefer_lowest = prefer_lowest ||
                    endpoint_layer_hints->end_terminal_leaf;
            }
        }
        // Candidate generation must not pre-decide the routing layer.  The
        // preferred layer and endpoint hints only establish deterministic
        // tie order; the complete legal same-die/direction set must reach the
        // authoritative path + endpoint-access evaluator.  Otherwise no cost
        // function can select a better layer that was omitted here.
        for (int l : rsmt_layers_for_dir_same_die_cpu(seed_l, dir))
            add_layer(l);
        if (prefer_lowest) {
            vector<int> legal = rsmt_layers_for_dir_same_die_cpu(seed_l, dir);
            if (!legal.empty())
                add_layer(*min_element(legal.begin(), legal.end()));
        }
        return layers;
    };
    if (x0 == x1 || y0 == y1) {
        int dir = (x0 != x1) ? 0 : 1;
        int main_l = choose_congestion_aware_physical_layer_for_rsmt_dir_cpu(
            seed_l, dir, x0, y0, x1, y1, layer_ctx);
        double direct_score = 1.0e100;
        bool consider_detours = false;
        vector<int> direct_layers = direct_layer_candidates(
            dir, x0, y0, x1, y1, true, true);
        for (int direct_l : direct_layers) {
            if (!IDX_in_bounds(direct_l, x0, y0) ||
                !IDX_in_bounds(direct_l, x1, y1))
                continue;
            add_candidate(compact_candidates, compact_candidate_sources,
                          RsmtPhysicalCandidateSourceCpu::CompactStraight,
                          {IDX(direct_l, x0, y0),
                           IDX(direct_l, x1, y1)});
        }
        if (main_l >= 0) {
            direct_score = layer_ctx != nullptr && layer_ctx->ready()
                ? layer_ctx->segment_score(main_l, x0, y0, x1, y1, 1.0)
                : 0.0;
            consider_detours = direct_score >
                1000000.0 *
                    max(1.05, p1_max_gcell_target_ratio_cpu() + 0.20);
        }
        bool allow_relief_candidates =
            main_l >= 0 && consider_detours &&
            path_mode == RsmtPhysicalPathModeCpu::ReliefFallback &&
            compact_candidates.empty();
        if (allow_relief_candidates) {
            if (layer_ctx != nullptr)
                layer_ctx->bump(layer_ctx->straight_relief_considered);
            vector<int> perp_layers =
                rsmt_layers_for_dir_same_die_cpu(seed_l, 1 - dir);
            int len = abs(x1 - x0) + abs(y1 - y0);
            int base = max(4, min(96, len / 6));
            int offsets[8] = {base, -base, base * 2, -base * 2,
                              base * 4, -base * 4, 64, -64};
            int access_values[6] = {1, 2, 4, 8, 16, 32};
            int probes = 0;
            const int probe_limit = 64;
            for (int perp_l : perp_layers) {
                if (probes >= probe_limit) break;
                for (int off : offsets) {
                    if (probes >= probe_limit) break;
                    if (off == 0) continue;
                    probes++;
                    if (build_rsmt_z_detour_path_cpu(
                            main_l, perp_l, x0, y0, x1, y1, off, tmp)) {
                        size_t before = relief_candidates.size();
                        add_candidate(
                            relief_candidates, relief_candidate_sources,
                            RsmtPhysicalCandidateSourceCpu::StraightRelief,
                            tmp);
                        if (layer_ctx != nullptr &&
                            relief_candidates.size() > before)
                            layer_ctx->bump(layer_ctx->straight_relief_candidates);
                    }
                    for (int access : access_values) {
                        if (probes >= probe_limit) break;
                        if (2 * access >= len) continue;
                        probes++;
                        if (build_rsmt_shifted_z_detour_path_cpu(
                                main_l, perp_l, x0, y0, x1, y1, off,
                                access, tmp)) {
                            size_t before = relief_candidates.size();
                            add_candidate(
                                relief_candidates, relief_candidate_sources,
                                RsmtPhysicalCandidateSourceCpu::StraightRelief,
                                tmp);
                            if (layer_ctx != nullptr &&
                                relief_candidates.size() > before)
                                layer_ctx->bump(layer_ctx->straight_relief_candidates);
                        }
                    }
                }
            }
        }
        bool compact_crosses_overtarget = false;
        const bool can_audit_overtarget_detour =
            layer_ctx != nullptr && layer_ctx->ready() &&
            main_l >= 0 && !compact_candidates.empty();
        const bool enable_overtarget_detour_competition =
            can_audit_overtarget_detour &&
            rsmt_initial_materialization_overtarget_detour_enabled_cpu();
        const bool enable_overtarget_detour_counterfactual =
            enable_overtarget_detour_competition ||
            (can_audit_overtarget_detour &&
             rsmt_initial_materialization_overtarget_detour_audit_enabled_cpu());
        if (enable_overtarget_detour_counterfactual) {
            for (const auto &candidate : compact_candidates) {
                const RsmtPathScoreBreakdownCpu breakdown =
                    layer_ctx->score_path_breakdown(candidate, 1.0);
                if (breakdown.feasible &&
                    breakdown.over_target_charge > 1.0e-9) {
                    compact_crosses_overtarget = true;
                    break;
                }
            }
        }
        if (compact_crosses_overtarget) {
            layer_ctx->bump(layer_ctx->compact_overtarget_detour_audit_edges);
            vector<int> perp_layers =
                rsmt_layers_for_dir_same_die_cpu(seed_l, 1 - dir);
            int len = abs(x1 - x0) + abs(y1 - y0);
            int base = max(4, min(96, len / 6));
            int offsets[8] = {base, -base, base * 2, -base * 2,
                              base * 4, -base * 4, 64, -64};
            int access_values[6] = {1, 2, 4, 8, 16, 32};
            int probes = 0;
            const int probe_limit = 64;
            auto add_overtarget_detour = [&] (vector<int> cand) {
                if (!rsmt_compact_and_validate_path_cpu(cand)) return;
                if (!layer_ctx->path_has_positive_capacity(cand)) return;
                if (find(compact_candidates.begin(),
                         compact_candidates.end(), cand) !=
                    compact_candidates.end())
                    return;
                if (find(compact_overtarget_audit_detours.begin(),
                         compact_overtarget_audit_detours.end(), cand) !=
                    compact_overtarget_audit_detours.end())
                    return;
                vector<int> audit_copy = cand;
                if (enable_overtarget_detour_competition) {
                    if (!add_candidate(
                            compact_candidates, compact_candidate_sources,
                            RsmtPhysicalCandidateSourceCpu::StraightRelief,
                            std::move(cand)))
                        return;
                    if (layer_ctx != nullptr)
                        layer_ctx->bump(layer_ctx->straight_relief_candidates);
                }
                compact_overtarget_audit_detours.push_back(
                    std::move(audit_copy));
            };
            for (int perp_l : perp_layers) {
                if (probes >= probe_limit) break;
                for (int off : offsets) {
                    if (probes >= probe_limit) break;
                    if (off == 0) continue;
                    probes++;
                    if (build_rsmt_z_detour_path_cpu(
                            main_l, perp_l, x0, y0, x1, y1, off, tmp))
                        add_overtarget_detour(tmp);
                    for (int access : access_values) {
                        if (probes >= probe_limit) break;
                        if (2 * access >= len) continue;
                        probes++;
                        if (build_rsmt_shifted_z_detour_path_cpu(
                                main_l, perp_l, x0, y0, x1, y1, off,
                                access, tmp))
                            add_overtarget_detour(tmp);
                    }
                }
            }
            layer_ctx->bump(layer_ctx->compact_overtarget_detour_audit_candidates, (unsigned long long)compact_overtarget_audit_detours.size());
        }
    } else {
        // Enumerate the small same-die H/V layer product instead of fixing
        // each segment layer independently before the junction cost is known.
        // The final rank below can then account for the access-span increase
        // at both endpoints as well as the path's wire/via resource cost.
        vector<int> horizontal_first_layers = direct_layer_candidates(
            0, x0, y0, x1, y0, true, false);
        vector<int> vertical_second_layers = direct_layer_candidates(
            1, x1, y0, x1, y1, false, true);
        for (int h_l : horizontal_first_layers) {
            for (int v_l : vertical_second_layers) {
                if (build_rsmt_l_path_cpu(
                        h_l, v_l, x0, y0, x1, y1, 0, tmp))
                    add_candidate(
                        compact_candidates, compact_candidate_sources,
                        RsmtPhysicalCandidateSourceCpu::CompactDogleg, tmp);
            }
        }
        vector<int> vertical_first_layers = direct_layer_candidates(
            1, x0, y0, x0, y1, true, false);
        vector<int> horizontal_second_layers = direct_layer_candidates(
            0, x0, y1, x1, y1, false, true);
        for (int v_l : vertical_first_layers) {
            for (int h_l : horizontal_second_layers) {
                if (build_rsmt_l_path_cpu(
                        v_l, h_l, x0, y0, x1, y1, 1, tmp))
                    add_candidate(
                        compact_candidates, compact_candidate_sources,
                        RsmtPhysicalCandidateSourceCpu::CompactDogleg, tmp);
            }
        }
    }

    if (path_mode == RsmtPhysicalPathModeCpu::ReliefFallback &&
        compact_candidates.empty() && relief_candidates.empty() &&
        layer_ctx != nullptr && layer_ctx->ready()) {
        if (layer_ctx->find_same_die_capacity_path(
                seed_l, x0, y0, x1, y1, tmp, 1.0))
            add_candidate(relief_candidates, relief_candidate_sources,
                          RsmtPhysicalCandidateSourceCpu::MazeFallback,
                          tmp);
    }

    const vector<vector<int>> *candidates = &compact_candidates;
    const vector<RsmtPhysicalCandidateSourceCpu> *candidate_sources =
        &compact_candidate_sources;
    bool selected_relief_bucket = false;
    if (candidates->empty()) {
        candidates = &relief_candidates;
        candidate_sources = &relief_candidate_sources;
        selected_relief_bucket = true;
    }
    if (candidates->empty()) return false;
    if (layer_ctx != nullptr) {
        layer_ctx->bump(layer_ctx->candidate_trace_edges);
        layer_ctx->bump(layer_ctx->candidate_trace_rows, (unsigned long long)candidates->size());
    }
    const bool trace_candidate_rows =
        layer_ctx != nullptr && layer_ctx->ready() &&
        rsmt_initial_materialization_candidate_trace_enabled_cpu();
    // Runtime plan (input-HBT scout A): the top-k / shadow-overlay audit only
    // feeds log counters; MYGR_PATH_AUDIT=1 turns it back on.
    static const bool path_audit_enabled = [] {
        const char *e = std::getenv("MYGR_PATH_AUDIT");
        return e != nullptr && std::atoi(e) != 0;
    }();
    const bool audit_candidate_support =
        LOG && path_audit_enabled && layer_ctx != nullptr && layer_ctx->ready();
    const bool use_shadow_overlay_score =
        layer_ctx != nullptr && layer_ctx->ready() &&
        rsmt_initial_materialization_shadow_overlay_score_enabled_cpu();
    const bool need_shadow_overlay_breakdown =
        use_shadow_overlay_score || audit_candidate_support ||
        trace_candidate_rows;
    vector<RsmtPathScoreBreakdownCpu> candidate_path_breakdowns;
    vector<RsmtShadowOverlayScoreBreakdownCpu> candidate_overlay_breakdowns;
    vector<RsmtPathEndpointAccessCostCpu> candidate_endpoint_costs;
    vector<RsmtLayerCoherenceRankCpu> candidate_ranks;
    if (audit_candidate_support || trace_candidate_rows ||
        use_shadow_overlay_score) {
        candidate_path_breakdowns.resize(candidates->size());
        candidate_overlay_breakdowns.resize(candidates->size());
        candidate_endpoint_costs.resize(candidates->size());
        candidate_ranks.resize(candidates->size());
    }
    int best_idx = -1;
    RsmtLayerCoherenceRankCpu best_rank;
    for (int i = 0; i < (int)candidates->size(); ++i) {
        double route_score = (double)(*candidates)[i].size();
        RsmtPathScoreBreakdownCpu route_breakdown;
        RsmtShadowOverlayScoreBreakdownCpu overlay_breakdown;
        if (layer_ctx != nullptr && layer_ctx->ready()) {
            route_breakdown =
                layer_ctx->score_path_breakdown((*candidates)[i], 1.0);
            layer_ctx->record_path_score_breakdown(route_breakdown);
            if (need_shadow_overlay_breakdown) {
                overlay_breakdown =
                    layer_ctx->score_path_shadow_overlay_breakdown(
                        (*candidates)[i], 1.0);
            }
            if (audit_candidate_support) {
                layer_ctx->record_path_shadow_overlay_audit(
                    route_breakdown, overlay_breakdown);
            }
            if (use_shadow_overlay_score && overlay_breakdown.feasible)
                route_score = overlay_breakdown.total;
            else
                route_score = route_breakdown.feasible
                    ? route_breakdown.total : 1.0e100;
        }
        route_score +=
            500.0 * max(0, (int)(*candidates)[i].size() - 2);
        RsmtPathEndpointAccessCostCpu endpoint_cost;
        if (endpoint_access_cost != nullptr)
            endpoint_cost = (*endpoint_access_cost)((*candidates)[i]);
        RsmtLayerCoherenceRankCpu rank;
        rank.official_total_overflow_delta =
            layer_ctx != nullptr && layer_ctx->ready()
                ? layer_ctx->path_wire_total_overflow_delta(
                      (*candidates)[i], 1.0)
                : 0.0;
        rank.feasible = route_score < 1.0e90 &&
                        std::isfinite(
                            rank.official_total_overflow_delta) &&
                        endpoint_cost.feasible &&
                        std::isfinite(endpoint_cost.resource_cost) &&
                        endpoint_cost.resource_cost < 1.0e90;
        rank.route_resource_cost = route_score;
        rank.access_resource_cost = endpoint_cost.resource_cost;
        rank.access_span_increase = endpoint_cost.span_increase;
        rank.terminal_leaf_layer_sum =
            endpoint_cost.terminal_leaf_layer_sum;
        rank.stable_index = (size_t)i;
        if (best_idx < 0 ||
            rsmt_layer_coherence_rank_better_cpu(rank, best_rank)) {
            best_rank = rank;
            best_idx = i;
        }
        if (audit_candidate_support || trace_candidate_rows ||
            use_shadow_overlay_score) {
            candidate_path_breakdowns[i] = route_breakdown;
            candidate_overlay_breakdowns[i] = overlay_breakdown;
            candidate_endpoint_costs[i] = endpoint_cost;
            candidate_ranks[i] = rank;
        }
    }
    if (best_idx < 0 || !best_rank.feasible) return false;
    if (layer_ctx != nullptr) layer_ctx->bump(layer_ctx->candidate_trace_selected_rows);
    if (audit_candidate_support) {
        vector<int> feasible_order;
        feasible_order.reserve(candidates->size());
        for (int i = 0; i < (int)candidates->size(); ++i) {
            if (candidate_ranks[i].feasible)
                feasible_order.push_back(i);
        }
        sort(feasible_order.begin(), feasible_order.end(),
             [&] (int a, int b) {
                 return rsmt_layer_coherence_rank_better_cpu(
                     candidate_ranks[a], candidate_ranks[b]);
             });
        const int kept = min(
            kRsmtInitialMaterializationAuditTopKCpu,
            (int)feasible_order.size());
        layer_ctx->bump(layer_ctx->candidate_topk_edges);
        layer_ctx->bump(layer_ctx->candidate_topk_rows, (unsigned long long)candidates->size());
        layer_ctx->bump(layer_ctx->candidate_topk_feasible_rows, (unsigned long long)feasible_order.size());
        layer_ctx->bump(layer_ctx->candidate_topk_kept_rows, (unsigned long long)kept);

        auto rank_total = [] (const RsmtLayerCoherenceRankCpu &rank) {
            return rank.route_resource_cost + rank.access_resource_cost;
        };
        auto overlay_rank_for = [&] (int idx) {
            RsmtLayerCoherenceRankCpu rank;
            if (idx < 0 || idx >= (int)candidates->size())
                return rank;
            const RsmtShadowOverlayScoreBreakdownCpu &overlay =
                candidate_overlay_breakdowns[idx];
            const RsmtPathEndpointAccessCostCpu &endpoint =
                candidate_endpoint_costs[idx];
            double route_score = overlay.feasible
                ? overlay.total : 1.0e100;
            route_score +=
                500.0 * max(0, (int)(*candidates)[idx].size() - 2);
            rank.official_total_overflow_delta =
                layer_ctx->path_wire_total_overflow_delta(
                    (*candidates)[idx], 1.0);
            rank.feasible = route_score < 1.0e90 &&
                            std::isfinite(
                                rank.official_total_overflow_delta) &&
                            endpoint.feasible &&
                            std::isfinite(endpoint.resource_cost) &&
                            endpoint.resource_cost < 1.0e90;
            rank.route_resource_cost = route_score;
            rank.access_resource_cost = endpoint.resource_cost;
            rank.access_span_increase = endpoint.span_increase;
            rank.terminal_leaf_layer_sum =
                endpoint.terminal_leaf_layer_sum;
            rank.stable_index = (size_t)idx;
            return rank;
        };
        int best_overlay_idx = -1;
        RsmtLayerCoherenceRankCpu best_overlay_rank;
        for (int idx : feasible_order) {
            RsmtLayerCoherenceRankCpu rank = overlay_rank_for(idx);
            if (!rank.feasible) continue;
            if (best_overlay_idx < 0 ||
                rsmt_layer_coherence_rank_better_cpu(
                    rank, best_overlay_rank)) {
                best_overlay_idx = idx;
                best_overlay_rank = rank;
            }
        }
        const RsmtLayerCoherenceRankCpu selected_overlay_rank =
            overlay_rank_for(best_idx);
        if (best_overlay_idx >= 0 && selected_overlay_rank.feasible &&
            best_overlay_idx != best_idx &&
            rsmt_layer_coherence_rank_better_cpu(
                best_overlay_rank, selected_overlay_rank)) {
            const double selected_total = rank_total(selected_overlay_rank);
            const double overlay_total = rank_total(best_overlay_rank);
            const double regret = max(0.0, selected_total - overlay_total);
            layer_ctx->bump(layer_ctx->candidate_topk_overlay_better_edges);
            layer_ctx->bump(layer_ctx->candidate_topk_regret_sum, regret);
            layer_ctx->candidate_topk_max_regret =
                max(layer_ctx->candidate_topk_max_regret, regret);
            bool best_inside_topk = false;
            for (int k = 0; k < kept; ++k) {
                if (feasible_order[k] == best_overlay_idx) {
                    best_inside_topk = true;
                    break;
                }
            }
            if (!best_inside_topk)
                layer_ctx->bump(layer_ctx->candidate_topk_overlay_best_outside_topk);
            if (rsmt_initial_materialization_topk_audit_enabled_cpu()) {
                const int trace_net_id =
                    trace_ctx != nullptr ? trace_ctx->net_id : -1;
                const int trace_db_net_id =
                    trace_ctx != nullptr ? trace_ctx->db_net_id : -1;
                const char *trace_builder =
                    trace_ctx != nullptr ? trace_ctx->builder : "unknown";
                const int trace_edge_id =
                    trace_ctx != nullptr ? trace_ctx->edge_id : -1;
                printf("    [3d-init-candidate-topk] net=%d db_net=%d builder=%s mode=%s edge=%d candidates=%zu feasible=%zu topk=%d selected=%d overlay_best=%d overlay_best_inside_topk=%d selected_overlay=%.6g best_overlay=%.6g regret=%.6g\n",
                       trace_net_id, trace_db_net_id, trace_builder,
                       rsmt_physical_path_mode_name_cpu(path_mode),
                       trace_edge_id, candidates->size(),
                       feasible_order.size(), kept, best_idx,
                       best_overlay_idx, best_inside_topk ? 1 : 0,
                       selected_total, overlay_total, regret);
                fflush(stdout);
            }
        }
    }
    if (trace_candidate_rows) {
        auto same_die_via_steps = [&] (const vector<int> &candidate) {
            int steps = 0;
            for (int i = 0; i + 1 < (int)candidate.size(); ++i) {
                GridCoord a = IDX_decode(candidate[i]);
                GridCoord b = IDX_decode(candidate[i + 1]);
                if (a.x == b.x && a.y == b.y && a.l != b.l &&
                    a.l >= 0 && a.l < L && b.l >= 0 && b.l < L &&
                    three_d_layer_to_die != nullptr &&
                    three_d_layer_to_die[a.l] == three_d_layer_to_die[b.l])
                    steps++;
            }
            return steps;
        };
        const int trace_net_id =
            trace_ctx != nullptr ? trace_ctx->net_id : -1;
        const int trace_db_net_id =
            trace_ctx != nullptr ? trace_ctx->db_net_id : -1;
        const char *trace_builder =
            trace_ctx != nullptr ? trace_ctx->builder : "unknown";
        const int trace_edge_id =
            trace_ctx != nullptr ? trace_ctx->edge_id : -1;
        const int trace_tree_u =
            trace_ctx != nullptr ? trace_ctx->tree_u : -1;
        const int trace_tree_v =
            trace_ctx != nullptr ? trace_ctx->tree_v : -1;
        const int trace_seed_layer =
            trace_ctx != nullptr ? trace_ctx->seed_layer : seed_l;
        for (int i = 0; i < (int)candidates->size(); ++i) {
            const auto &candidate = (*candidates)[i];
            if (candidate.empty()) continue;
            const GridCoord start = IDX_decode(candidate.front());
            const GridCoord finish = IDX_decode(candidate.back());
            const RsmtPhysicalCandidateSourceCpu source =
                candidate_sources != nullptr &&
                        i < (int)candidate_sources->size()
                    ? (*candidate_sources)[i]
                    : RsmtPhysicalCandidateSourceCpu::CompactStraight;
            const char *source_name =
                candidate_sources != nullptr &&
                        i < (int)candidate_sources->size()
                    ? rsmt_physical_candidate_source_name_cpu(source)
                    : "unknown";
            const RsmtPathScoreBreakdownCpu &score =
                candidate_path_breakdowns[i];
            const RsmtShadowOverlayScoreBreakdownCpu &overlay =
                candidate_overlay_breakdowns[i];
            const RsmtPathEndpointAccessCostCpu &endpoint =
                candidate_endpoint_costs[i];
            const RsmtLayerCoherenceRankCpu &rank = candidate_ranks[i];
            const double rank_total =
                rank.route_resource_cost + rank.access_resource_cost;
            printf("    [3d-init-candidate] net=%d db_net=%d builder=%s mode=%s edge=%d tree=(u=%d,v=%d) seed_layer=%d candidate=%d selected=%d source=%s geometry=(%d,%d)->(%d,%d) endpoints=(l%d,x%d,y%d)->(l%d,x%d,y%d) nodes=%zu segment_count=%d wire_hops=%d same_die_via_steps=%d same_die_via_span=%d endpoint_access=(feasible=%d,span=%d,cost=%.6g,terminal_leaf_layer_sum=%d) rank=(feasible=%d,tof_delta=%.6g,route=%.6g,access=%.6g,total=%.6g) score=(feasible=%d,total=%.6g,pressure_total=%.6g,wire_bottleneck=%.6g,wire_bg=%.6g,wire_marg=%.6g,via_bottleneck=%.6g,via_bg=%.6g,via_marg=%.6g,over_target=%.6g,over_edge=%.6g,fixed_via=%.6g,fixed_wire=%.6g) shadow_overlay=(feasible=%d,total=%.6g,pressure_total=%.6g,bottleneck=%.6g,bg=%.6g,marg=%.6g,over_target=%.6g,over_edge=%.6g,zero_proxy=%.6g,fixed_via=%.6g,fixed_wire=%.6g) layer_seq=",
                   trace_net_id, trace_db_net_id, trace_builder,
                   rsmt_physical_path_mode_name_cpu(path_mode),
                   trace_edge_id, trace_tree_u, trace_tree_v,
                   trace_seed_layer, i, i == best_idx ? 1 : 0,
                   source_name, x0, y0, x1, y1,
                   start.l, start.x, start.y, finish.l, finish.x, finish.y,
                   candidate.size(), score.wire_segments, score.wire_hops,
                   same_die_via_steps(candidate),
                   score.same_die_via_layer_span,
                   endpoint.feasible ? 1 : 0, endpoint.span_increase,
                   endpoint.resource_cost,
                   endpoint.terminal_leaf_layer_sum,
                   rank.feasible ? 1 : 0,
                   rank.official_total_overflow_delta,
                   rank.route_resource_cost,
                   rank.access_resource_cost,
                   rank_total,
                   score.feasible ? 1 : 0, score.total,
                   score.pressure_total,
                   score.wire_bottleneck_charge,
                   score.wire_background_bottleneck_charge,
                   score.wire_marginal_bottleneck_charge,
                   score.via_bottleneck_charge,
                   score.via_background_bottleneck_charge,
                   score.via_marginal_bottleneck_charge,
                   score.over_target_charge,
                   score.over_edge_charge,
                   score.fixed_via_charge,
                   score.fixed_wire_hop_charge,
                   overlay.feasible ? 1 : 0, overlay.total,
                   overlay.pressure_total,
                   overlay.bottleneck_charge,
                   overlay.background_bottleneck_charge,
                   overlay.marginal_bottleneck_charge,
                   overlay.over_target_charge,
                   overlay.over_edge_charge,
                   overlay.zero_proxy_charge,
                   overlay.fixed_via_charge,
                   overlay.fixed_wire_hop_charge);
            for (int j = 0; j < (int)candidate.size(); ++j) {
                GridCoord node = IDX_decode(candidate[j]);
                printf("%s%d", j == 0 ? "" : ",", node.l);
            }
            printf(" path=");
            for (int j = 0; j < (int)candidate.size(); ++j) {
                GridCoord node = IDX_decode(candidate[j]);
                printf("%s(l%d,x%d,y%d)", j == 0 ? "" : "->",
                       node.l, node.x, node.y);
            }
            printf("\n");
            layer_ctx->bump(layer_ctx->candidate_trace_detail_rows);
        }
        fflush(stdout);
    }
    if (layer_ctx != nullptr && layer_ctx->ready() &&
        rsmt_initial_materialization_layer_oracle_enabled_cpu()) {
        vector<vector<int>> oracle_candidates;
        auto add_oracle_candidate = [&] (vector<int> cand) {
            if (!rsmt_compact_and_validate_path_cpu(cand)) return;
            if (!layer_ctx->path_has_positive_capacity(cand)) return;
            if (find(oracle_candidates.begin(),
                     oracle_candidates.end(), cand) !=
                oracle_candidates.end())
                return;
            oracle_candidates.push_back(std::move(cand));
        };
        if (x0 == x1 || y0 == y1) {
            const int dir = (x0 != x1) ? 0 : 1;
            for (int l : rsmt_layers_for_dir_same_die_cpu(seed_l, dir)) {
                if (!IDX_in_bounds(l, x0, y0) ||
                    !IDX_in_bounds(l, x1, y1))
                    continue;
                add_oracle_candidate(
                    {IDX(l, x0, y0), IDX(l, x1, y1)});
            }
        } else {
            vector<int> h_layers =
                rsmt_layers_for_dir_same_die_cpu(seed_l, 0);
            vector<int> v_layers =
                rsmt_layers_for_dir_same_die_cpu(seed_l, 1);
            for (int h_l : h_layers) {
                for (int v_l : v_layers) {
                    if (build_rsmt_l_path_cpu(
                            h_l, v_l, x0, y0, x1, y1, 0, tmp))
                        add_oracle_candidate(tmp);
                    if (build_rsmt_l_path_cpu(
                            v_l, h_l, x0, y0, x1, y1, 1, tmp))
                        add_oracle_candidate(tmp);
                }
            }
        }
        layer_ctx->bump(layer_ctx->layer_oracle_edges);
        layer_ctx->bump(layer_ctx->layer_oracle_candidates, (unsigned long long)oracle_candidates.size());
        auto independent_rank_for = [&] (
            const vector<int> &candidate,
            size_t stable_index) {
            RsmtLayerCoherenceRankCpu rank;
            const RsmtPathScoreBreakdownCpu score =
                layer_ctx->score_path_breakdown(candidate, 1.0);
            double route_score = score.feasible ? score.total : 1.0e100;
            route_score += 500.0 * max(0, (int)candidate.size() - 2);
            RsmtPathEndpointAccessCostCpu endpoint_cost;
            if (endpoint_access_cost != nullptr)
                endpoint_cost = (*endpoint_access_cost)(candidate);
            rank.official_total_overflow_delta =
                layer_ctx->path_wire_total_overflow_delta(
                    candidate, 1.0);
            rank.feasible = route_score < 1.0e90 &&
                            std::isfinite(
                                rank.official_total_overflow_delta) &&
                            endpoint_cost.feasible &&
                            std::isfinite(endpoint_cost.resource_cost) &&
                            endpoint_cost.resource_cost < 1.0e90;
            rank.route_resource_cost = route_score;
            rank.access_resource_cost = endpoint_cost.resource_cost;
            rank.access_span_increase = endpoint_cost.span_increase;
            rank.terminal_leaf_layer_sum =
                endpoint_cost.terminal_leaf_layer_sum;
            rank.stable_index = stable_index;
            return rank;
        };
        auto total_rank_cost = [] (
            const RsmtLayerCoherenceRankCpu &rank) {
            return rank.route_resource_cost + rank.access_resource_cost;
        };
        auto rank_better_ignoring_stable = [&] (
            const RsmtLayerCoherenceRankCpu &candidate,
            const RsmtLayerCoherenceRankCpu &current) {
            if (!candidate.feasible || !current.feasible) return false;
            const double tof_scale = max(
                1.0,
                max(fabs(candidate.official_total_overflow_delta),
                    fabs(current.official_total_overflow_delta)));
            const double tof_tolerance = 1.0e-9 * tof_scale;
            if (candidate.official_total_overflow_delta <
                current.official_total_overflow_delta - tof_tolerance)
                return true;
            if (candidate.official_total_overflow_delta >
                current.official_total_overflow_delta + tof_tolerance)
                return false;
            const double candidate_total = total_rank_cost(candidate);
            const double current_total = total_rank_cost(current);
            if (!std::isfinite(candidate_total)) return false;
            if (!std::isfinite(current_total)) return true;
            const double scale = max(
                1.0, max(fabs(candidate_total), fabs(current_total)));
            const double tolerance = 1.0e-9 * scale;
            if (candidate_total < current_total - tolerance) return true;
            if (candidate_total > current_total + tolerance) return false;
            if (candidate.access_span_increase !=
                current.access_span_increase)
                return candidate.access_span_increase <
                       current.access_span_increase;
            if (candidate.terminal_leaf_layer_sum !=
                current.terminal_leaf_layer_sum)
                return candidate.terminal_leaf_layer_sum <
                       current.terminal_leaf_layer_sum;
            return false;
        };
        RsmtLayerCoherenceRankCpu best_oracle_rank;
        vector<int> best_oracle_path;
        bool have_oracle_rank = false;
        for (int i = 0; i < (int)oracle_candidates.size(); ++i) {
            RsmtLayerCoherenceRankCpu rank =
                independent_rank_for(oracle_candidates[i], (size_t)i);
            if (!rank.feasible) continue;
            if (!have_oracle_rank ||
                rsmt_layer_coherence_rank_better_cpu(
                    rank, best_oracle_rank)) {
                best_oracle_rank = rank;
                best_oracle_path = oracle_candidates[i];
                have_oracle_rank = true;
            }
        }
        if (have_oracle_rank &&
            rank_better_ignoring_stable(best_oracle_rank, best_rank)) {
            const double current_total = total_rank_cost(best_rank);
            const double oracle_total = total_rank_cost(best_oracle_rank);
            const double regret = max(0.0, current_total - oracle_total);
            const bool oracle_in_production =
                find(candidates->begin(), candidates->end(),
                     best_oracle_path) != candidates->end();
            layer_ctx->bump(layer_ctx->layer_oracle_better_edges);
            if (!oracle_in_production)
                layer_ctx->bump(layer_ctx->layer_oracle_missing_best_edges);
            layer_ctx->bump(layer_ctx->layer_oracle_regret_sum, regret);
            layer_ctx->layer_oracle_max_regret =
                max(layer_ctx->layer_oracle_max_regret, regret);
            const int trace_net_id =
                trace_ctx != nullptr ? trace_ctx->net_id : -1;
            const int trace_db_net_id =
                trace_ctx != nullptr ? trace_ctx->db_net_id : -1;
            const char *trace_builder =
                trace_ctx != nullptr ? trace_ctx->builder : "unknown";
            const int trace_edge_id =
                trace_ctx != nullptr ? trace_ctx->edge_id : -1;
            printf("    [3d-init-layer-oracle] net=%d db_net=%d builder=%s mode=%s edge=%d production_candidates=%zu oracle_candidates=%zu oracle_in_production=%d current_total=%.6g oracle_total=%.6g regret=%.6g current_span=%d oracle_span=%d current_leaf_layer_sum=%d oracle_leaf_layer_sum=%d\n",
                   trace_net_id, trace_db_net_id, trace_builder,
                   rsmt_physical_path_mode_name_cpu(path_mode),
                   trace_edge_id, candidates->size(),
                   oracle_candidates.size(), oracle_in_production ? 1 : 0,
                   current_total, oracle_total, regret,
                   best_rank.access_span_increase,
                   best_oracle_rank.access_span_increase,
                   best_rank.terminal_leaf_layer_sum,
                   best_oracle_rank.terminal_leaf_layer_sum);
            fflush(stdout);
        }
    }
    if (LOG && layer_ctx != nullptr && layer_ctx->ready() &&
        !compact_overtarget_audit_detours.empty()) {
        auto overlay_rank_for = [&] (
            const vector<int> &candidate,
            size_t stable_index) {
            RsmtLayerCoherenceRankCpu rank;
            const RsmtShadowOverlayScoreBreakdownCpu overlay =
                layer_ctx->score_path_shadow_overlay_breakdown(
                    candidate, 1.0);
            double route_score = overlay.feasible
                ? overlay.total : 1.0e100;
            route_score += 500.0 * max(0, (int)candidate.size() - 2);
            RsmtPathEndpointAccessCostCpu endpoint_cost;
            if (endpoint_access_cost != nullptr)
                endpoint_cost = (*endpoint_access_cost)(candidate);
            rank.official_total_overflow_delta =
                layer_ctx->path_wire_total_overflow_delta(
                    candidate, 1.0);
            rank.feasible = route_score < 1.0e90 &&
                            std::isfinite(
                                rank.official_total_overflow_delta) &&
                            endpoint_cost.feasible &&
                            std::isfinite(endpoint_cost.resource_cost) &&
                            endpoint_cost.resource_cost < 1.0e90;
            rank.route_resource_cost = route_score;
            rank.access_resource_cost = endpoint_cost.resource_cost;
            rank.access_span_increase = endpoint_cost.span_increase;
            rank.terminal_leaf_layer_sum =
                endpoint_cost.terminal_leaf_layer_sum;
            rank.stable_index = stable_index;
            return rank;
        };
        const RsmtLayerCoherenceRankCpu current_overlay_rank =
            overlay_rank_for((*candidates)[best_idx], 0);
        RsmtLayerCoherenceRankCpu best_detour_overlay_rank;
        bool have_detour_rank = false;
        for (int i = 0; i < (int)compact_overtarget_audit_detours.size(); ++i) {
            RsmtLayerCoherenceRankCpu rank = overlay_rank_for(
                compact_overtarget_audit_detours[i], (size_t)i + 1);
            if (!rank.feasible) continue;
            if (!have_detour_rank ||
                rsmt_layer_coherence_rank_better_cpu(
                    rank, best_detour_overlay_rank)) {
                best_detour_overlay_rank = rank;
                have_detour_rank = true;
            }
        }
        if (current_overlay_rank.feasible && have_detour_rank) {
            layer_ctx->bump(layer_ctx->compact_overtarget_detour_current_overlay_sum, current_overlay_rank.route_resource_cost +
                current_overlay_rank.access_resource_cost);
            layer_ctx->bump(layer_ctx->compact_overtarget_detour_best_overlay_sum, best_detour_overlay_rank.route_resource_cost +
                best_detour_overlay_rank.access_resource_cost);
            if (rsmt_layer_coherence_rank_better_cpu(
                    best_detour_overlay_rank, current_overlay_rank))
                layer_ctx->bump(layer_ctx->compact_overtarget_detour_audit_better);
        }
    }
    path = (*candidates)[best_idx];
    if (layer_ctx != nullptr &&
        candidate_sources != nullptr &&
        best_idx < (int)candidate_sources->size())
        layer_ctx->record_selected_candidate_source(
            (*candidate_sources)[best_idx]);
    const bool straight_relief_source =
        candidate_sources != nullptr &&
        best_idx < (int)candidate_sources->size() &&
        (*candidate_sources)[best_idx] ==
            RsmtPhysicalCandidateSourceCpu::StraightRelief;
    bool selected_relief = selected_relief_bucket || straight_relief_source;
    if ((selected_relief || best_idx > 0) && layer_ctx != nullptr)
        layer_ctx->bump(layer_ctx->detoured_paths);
    if (selected_relief && layer_ctx != nullptr) {
        if (straight_relief_source)
            layer_ctx->bump(layer_ctx->straight_relief_selected);
        else if (x0 != x1 && y0 != y1)
            layer_ctx->bump(layer_ctx->dogleg_relief_selected);
    }
    return true;
}

#endif  // F3DGR_MATERIALIZATION_RSMT_PATH_SELECTION_PART

#if defined(F3DGR_MATERIALIZATION_COMPLETE_ROUTE_SLOTS_PART)
// Complete route-slot materialization wrapper.
static inline int build_complete_3d_cgr_route_slots_cpu(
    ThreeDMaterializationStatsCpu *out_stats = nullptr) {
    ThreeDMaterializationStatsCpu stats;
    int appended = build_complete_3d_cgr_route_slots_cpu_impl(stats);
    if (out_stats != nullptr) *out_stats = stats;
    return appended;
}

#endif  // F3DGR_MATERIALIZATION_COMPLETE_ROUTE_SLOTS_PART
