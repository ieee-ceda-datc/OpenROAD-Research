#ifndef F3DGR_REPORTING_HEADER_SEEN
#define F3DGR_REPORTING_HEADER_SEEN

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace f3dgr::routing_clip {

struct Key {
    int x = 0;
    int y = 0;

    bool operator==(const Key& other) const {
        return x == other.x && y == other.y;
    }

    bool operator!=(const Key& other) const { return !(*this == other); }

    bool operator<(const Key& other) const {
        return std::tie(x, y) < std::tie(other.x, other.y);
    }
};

class Grid {
  public:
    static Grid forRound(int x_size, int y_size, int worker_count,
                         int round) {
        const long double area = static_cast<long double>(
            std::max(1, x_size)) * std::max(1, y_size);
        const int target_clips = 128 * std::max(1, worker_count);
        const int clip_size = std::clamp(
            static_cast<int>(std::ceil(
                std::sqrt(area / static_cast<long double>(target_clips)))),
            4, 6);
        const int phase = std::max(0, round - 1);
        const int x_step = std::max(1, clip_size / 3);
        const int y_step = std::max(1, (2 * clip_size) / 3);
        return Grid(clip_size, (phase * x_step) % clip_size,
                    (phase * y_step) % clip_size);
    }

    Key locate(int x, int y) const {
        return {(std::max(0, x) + offset_x_) / clip_size_,
                (std::max(0, y) + offset_y_) / clip_size_};
    }

    int color(const Key& key) const {
        return ((key.x & 1) << 1) | (key.y & 1);
    }

    int clipSize() const { return clip_size_; }
    int offsetX() const { return offset_x_; }
    int offsetY() const { return offset_y_; }

  private:
    Grid(int clip_size, int offset_x, int offset_y)
        : clip_size_(clip_size), offset_x_(offset_x), offset_y_(offset_y) {}

    int clip_size_ = 4;
    int offset_x_ = 0;
    int offset_y_ = 0;
};

}  // namespace f3dgr::routing_clip

// ---- moved source boundary: reporting/routing_stop_policy.hpp ----

#include <algorithm>
#include <cmath>

namespace f3dgr {

enum class RoutingTerminationReason {
    None,
    Policy,
    SafetyCap,
    Deadline,
    EmptyCandidates,
    DiminishingReturns,
    InvalidState,
};

inline const char* routingTerminationReasonName(
    RoutingTerminationReason reason) {
    switch (reason) {
        case RoutingTerminationReason::Policy:
            return "policy";
        case RoutingTerminationReason::SafetyCap:
            return "safety_cap";
        case RoutingTerminationReason::Deadline:
            return "deadline";
        case RoutingTerminationReason::EmptyCandidates:
            return "empty_candidates";
        case RoutingTerminationReason::DiminishingReturns:
            return "diminishing_returns";
        case RoutingTerminationReason::InvalidState:
            return "invalid_state";
        case RoutingTerminationReason::None:
        default:
            return "none";
    }
}

// A compact, replayable quality snapshot.  Deliberately no timestamp or
// duration appears here: machine load must not change pass/round decisions.
struct RoutingQualitySnapshot {
    double total_overflow = 0.0;
    double zero_capacity_overflow = 0.0;
    double max_gcell_percent = 0.0;
    int over_target_gcell_count = 0;
    double over_target_excess_demand = 0.0;
};

// Public name used by the cost-model contract: round checkpoints compare
// complete replayed routing states, not per-edge search distances or local
// replacement deltas.
using RoundQualitySnapshot = RoutingQualitySnapshot;

struct RoutingStopPolicy {
    double target_max_gcell_percent = 80.0;
    // Max-GCell is an auxiliary routability diagnostic by default.  It becomes
    // a stop target or low-gain progress owner only in explicit ablation runs.
    bool enable_max_gcell_target_gate = false;
    bool enable_max_gcell_progress_for_stop = false;
    double comparison_tolerance = 1.0e-9;
    double meaningful_max_gcell_drop = 0.25;
    double meaningful_overflow_relative_drop = 0.0025;
    double meaningful_overflow_absolute_drop = 64.0;
    double meaningful_plateau_relative_drop = 0.005;
    int meaningful_plateau_count_drop = 2;
    double meaningful_plateau_excess_drop = 2.0;
    int low_gain_rounds_outside_target = 2;
    int low_gain_rounds_at_or_below_target = 1;
};

struct RoutingStopDecision {
    bool target_reached = false;
    bool at_or_below_max_target = false;
    bool zero_capacity_non_regression = false;
    bool overflow_progress = false;
    bool max_gcell_progress = false;
    bool plateau_progress = false;
    bool candidate_activity = false;
    bool meaningful_progress = false;
    int consecutive_low_gain_rounds = 0;
    bool should_stop = false;
};

// Pattern and Maze are two search operators over one committed routing state,
// so their low-gain history must not be restarted at the handoff.  A stage may
// reset only its reporting reason; the quality streak remains shared.
struct RoutingStopState {
    int consecutive_low_gain_rounds = 0;
    int completed_rounds = 0;
    RoutingTerminationReason termination_reason =
        RoutingTerminationReason::None;

    void beginStage() {
        termination_reason = RoutingTerminationReason::None;
    }
};

enum class RoutingRoundOutcome {
    Completed,
    DeadlineInterrupted,
    Invalid,
};

// Stage-local reporting counters.  "Completed" means the search domain for
// that round was fully processed; an attempted deadline prefix and an invalid
// or rolled-back checkpoint remain observable without inflating the legacy
// completed_rounds field.
struct RoutingRoundAccounting {
    int attempted_rounds = 0;
    int completed_rounds = 0;
    int interrupted_rounds = 0;
    int invalid_rounds = 0;

    constexpr void record(RoutingRoundOutcome outcome) {
        ++attempted_rounds;
        switch (outcome) {
        case RoutingRoundOutcome::Completed:
            ++completed_rounds;
            break;
        case RoutingRoundOutcome::DeadlineInterrupted:
            ++interrupted_rounds;
            break;
        case RoutingRoundOutcome::Invalid:
            ++invalid_rounds;
            break;
        }
    }

    constexpr bool closed() const {
        return attempted_rounds ==
            completed_rounds + interrupted_rounds + invalid_rounds;
    }
};

inline bool routingQualityTargetReached(
    const RoutingQualitySnapshot &snapshot,
    const RoutingStopPolicy &policy = {}) {
    if (snapshot.total_overflow > policy.comparison_tolerance)
        return false;
    if (!policy.enable_max_gcell_target_gate)
        return true;
    return snapshot.max_gcell_percent <=
           policy.target_max_gcell_percent + policy.comparison_tolerance;
}

inline RoutingStopDecision evaluateRoutingStop(
    const RoutingQualitySnapshot &before,
    const RoutingQualitySnapshot &after,
    int accepted_candidates,
    int previous_low_gain_rounds,
    const RoutingStopPolicy &policy = {}) {
    RoutingStopDecision decision;
    decision.target_reached = routingQualityTargetReached(after, policy);
    decision.at_or_below_max_target =
        policy.enable_max_gcell_target_gate &&
        after.max_gcell_percent <=
        policy.target_max_gcell_percent + policy.comparison_tolerance;
    decision.zero_capacity_non_regression =
        after.zero_capacity_overflow <=
        before.zero_capacity_overflow + policy.comparison_tolerance;

    const double overflow_drop =
        before.total_overflow - after.total_overflow;
    const double relative_overflow_drop =
        overflow_drop / std::max(1.0, before.total_overflow);
    decision.overflow_progress =
        overflow_drop >= policy.meaningful_overflow_absolute_drop -
                             policy.comparison_tolerance ||
        relative_overflow_drop >=
            policy.meaningful_overflow_relative_drop -
                policy.comparison_tolerance;

    const double overflow_non_regression_slack =
        std::max(1.0, 0.001 * std::max(0.0, before.total_overflow));
    const bool overflow_non_regression =
        after.total_overflow <= before.total_overflow +
                                    overflow_non_regression_slack +
                                    policy.comparison_tolerance;
    decision.max_gcell_progress =
        before.max_gcell_percent - after.max_gcell_percent >=
            policy.meaningful_max_gcell_drop -
                policy.comparison_tolerance &&
        overflow_non_regression;

    const int count_drop = before.over_target_gcell_count -
                           after.over_target_gcell_count;
    const double required_count_drop = std::max(
        static_cast<double>(policy.meaningful_plateau_count_drop),
        policy.meaningful_plateau_relative_drop *
            std::max(0, before.over_target_gcell_count));
    const double excess_drop = before.over_target_excess_demand -
                               after.over_target_excess_demand;
    const double required_excess_drop = std::max(
        policy.meaningful_plateau_excess_drop,
        policy.meaningful_plateau_relative_drop *
            std::max(0.0, before.over_target_excess_demand));
    decision.plateau_progress = overflow_non_regression &&
        (static_cast<double>(count_drop) + policy.comparison_tolerance >=
             required_count_drop ||
         excess_drop + policy.comparison_tolerance >=
             required_excess_drop);
    decision.candidate_activity = accepted_candidates > 0;

    // An accepted candidate is only activity, not evidence that the routed
    // state improved.  In particular, several mutually cancelling edits can
    // be accepted from a stale snapshot while the authoritative replay leaves
    // TOF/max-GCell/plateau unchanged.  Keep the counter for diagnostics, but
    // never let it reset the low-gain streak by itself.
    decision.meaningful_progress =
        decision.zero_capacity_non_regression &&
        (decision.overflow_progress ||
         (policy.enable_max_gcell_progress_for_stop &&
          (decision.max_gcell_progress || decision.plateau_progress)));
    decision.consecutive_low_gain_rounds = decision.meaningful_progress
        ? 0
        : std::max(0, previous_low_gain_rounds) + 1;

    const int low_gain_limit =
        (policy.enable_max_gcell_target_gate &&
         decision.at_or_below_max_target)
        ? std::max(1, policy.low_gain_rounds_at_or_below_target)
        : std::max(1, policy.low_gain_rounds_outside_target);
    decision.should_stop = decision.target_reached ||
        decision.consecutive_low_gain_rounds >= low_gain_limit;
    return decision;
}

inline RoutingStopDecision advanceRoutingStopState(
    const RoutingQualitySnapshot &before,
    const RoutingQualitySnapshot &after,
    int accepted_candidates,
    RoutingStopState &state,
    const RoutingStopPolicy &policy = {}) {
    RoutingStopDecision decision = evaluateRoutingStop(
        before, after, accepted_candidates,
        state.consecutive_low_gain_rounds, policy);
    state.consecutive_low_gain_rounds =
        decision.consecutive_low_gain_rounds;
    ++state.completed_rounds;
    if (decision.should_stop)
        state.termination_reason = RoutingTerminationReason::Policy;
    return decision;
}

// Observe a checkpoint produced by a round whose search was interrupted
// before its candidate domain was complete.  A committed authoritative
// improvement is real evidence and may clear an older low-gain streak, but an
// interrupted no-progress prefix is not a completed low-gain round and must
// not increase that streak or the completed-round count.  This keeps a
// Physical deadline from changing the following Maze cost schedule merely
// because the clock expired.
inline RoutingStopDecision observeInterruptedRoutingCheckpoint(
    const RoutingQualitySnapshot &before,
    const RoutingQualitySnapshot &after,
    int accepted_candidates,
    RoutingStopState &state,
    const RoutingStopPolicy &policy = {}) {
    RoutingStopDecision decision = evaluateRoutingStop(
        before, after, accepted_candidates,
        state.consecutive_low_gain_rounds, policy);
    if (decision.meaningful_progress)
        state.consecutive_low_gain_rounds = 0;
    decision.consecutive_low_gain_rounds =
        state.consecutive_low_gain_rounds;
    decision.should_stop = false;
    return decision;
}

}  // namespace f3dgr


namespace f3dgr {

// The two terms are a reporting partition of the same official edge-overflow
// formula, max(0, demand - capacity).  Zero-capacity resources are kept rather
// than dropped because legacy demand on them must remain visible to repair.
struct RoutingOfficialOverflowTerms {
    double positive_capacity_excess = 0.0;
    double zero_capacity_excess = 0.0;

    double total() const {
        return positive_capacity_excess + zero_capacity_excess;
    }
};


}  // namespace f3dgr

// reporting 模块：只拥有统计值类型；路由实现仍由 model.hpp 兼容入口提供。
namespace graph {

// 物理 materialization 的统计值。该结构不拥有路由或资源状态，计数更新
// 仍在原 routing owner 中进行；移动声明不会改变统计顺序或输出格式。
struct ThreeDMaterializationStatsCpu {
    int eligible_nets = 0;
    int materialized_nets = 0;
    int skipped_capacity = 0;
    int skipped_illegal = 0;
    int skipped_paired_hbt = 0;
    unsigned long long duplicate_skips = 0;
    unsigned long long wire_pairs = 0;
    unsigned long long hbt_via_pairs = 0;
    unsigned long long merged_wire_intervals = 0;
    unsigned long long merged_via_intervals = 0;
    unsigned long long replaced_existing_route_pairs = 0;
    unsigned long long compact_attempt_nets = 0;
    unsigned long long compact_success_nets = 0;
    unsigned long long compact_failed_nets = 0;
    unsigned long long relief_attempt_nets = 0;
    unsigned long long relief_success_nets = 0;
    unsigned long long relief_failed_nets = 0;
    unsigned long long whole_net_dp_attempt_nets = 0;
    unsigned long long whole_net_dp_success_nets = 0;
    unsigned long long whole_net_dp_failed_nets = 0;
    unsigned long long whole_net_dp_assigned_nets = 0;
    unsigned long long whole_net_dp_layer_fallback_nets = 0;
    unsigned long long whole_net_dp_contracted_nodes = 0;
    unsigned long long whole_net_dp_tree_edges = 0;
    unsigned long long whole_net_dp_candidate_arcs = 0;
    unsigned long long whole_net_dp_selected_arcs = 0;
    unsigned long long rich_refinement_attempted_nets = 0;
    unsigned long long rich_refinement_completed_nets = 0;
    unsigned long long rich_refinement_incomplete_nets = 0;
    unsigned long long rich_refinement_fallback_nets = 0;
    unsigned long long rich_refinement_cancelled_nets = 0;
    // Working-state Physical Pattern EvidenceDag epoch. Compact
    // materialization is the Initial handoff; every eligible net is then
    // self-ripped, solved, exactly compared, and atomically committed before
    // the next net observes the ledger.
    unsigned long long rich_epoch_eligible_nets = 0;
    unsigned long long rich_epoch_registered_tasks = 0;
    unsigned long long rich_epoch_services = 0;
    unsigned long long rich_epoch_first_services = 0;
    unsigned long long rich_epoch_completed_tasks = 0;
    unsigned long long rich_epoch_pending_tasks = 0;
    unsigned long long rich_epoch_work_units = 0;
    unsigned long long rich_epoch_complete_proposals = 0;
    unsigned long long rich_epoch_revalidated = 0;
    unsigned long long rich_epoch_committed = 0;
    unsigned long long rich_epoch_stale_reject = 0;
    unsigned long long rich_epoch_preflight_reject = 0;
    unsigned long long rich_epoch_resource_image_mismatch = 0;
    unsigned long long rich_epoch_rollbacks = 0;
    bool rich_epoch_deadline_hit = false;
    bool rich_epoch_working_state = false;
    bool rich_epoch_accounting_ok = false;
    double compact_handoff_tof = 0.0;
    double rich_epoch_finish_tof = 0.0;
    double rich_epoch_wall_sec = 0.0;
    unsigned long long path_objective_cache_hits = 0;
    unsigned long long path_objective_cache_misses = 0;
    unsigned long long path_objective_cache_entries = 0;
    unsigned long long path_objective_direct_evaluations = 0;
    bool path_objective_cache_bypassed = false;
    bool path_objective_cache_counter_saturated = false;
    unsigned long long scaffold_geometry_straight = 0;
    unsigned long long scaffold_geometry_l = 0;
    unsigned long long scaffold_geometry_z = 0;
    unsigned long long scaffold_geometry_three_bend = 0;
    unsigned long long scaffold_geometry_monotonic = 0;
    unsigned long long scaffold_geometry_dogleg = 0;
    unsigned long long scaffold_arcs_straight = 0;
    unsigned long long scaffold_arcs_l = 0;
    unsigned long long scaffold_arcs_z = 0;
    unsigned long long scaffold_arcs_three_bend = 0;
    unsigned long long scaffold_arcs_monotonic = 0;
    unsigned long long scaffold_arcs_dogleg = 0;
    unsigned long long scaffold_selected_straight = 0;
    unsigned long long scaffold_selected_l = 0;
    unsigned long long scaffold_selected_z = 0;
    unsigned long long scaffold_selected_three_bend = 0;
    unsigned long long scaffold_selected_monotonic = 0;
    unsigned long long scaffold_selected_dogleg = 0;
    unsigned long long scaffold_materialized_straight = 0;
    unsigned long long scaffold_materialized_l = 0;
    unsigned long long scaffold_materialized_z = 0;
    unsigned long long scaffold_materialized_three_bend = 0;
    unsigned long long scaffold_materialized_monotonic = 0;
    unsigned long long scaffold_materialized_dogleg = 0;
    unsigned long long complete_net_coupled_evidence_points = 0;
    unsigned long long coupled_z_templates = 0;
    unsigned long long coupled_three_bend_templates = 0;
    unsigned long long axis_aligned_source_edges = 0;
    unsigned long long
        axis_aligned_edges_with_orthogonal_hanan_evidence = 0;
    unsigned long long
        axis_aligned_edges_without_orthogonal_hanan_evidence = 0;
    unsigned long long axis_aligned_edges_with_nonstraight_geometry = 0;
    unsigned long long
        axis_aligned_edges_without_alternative_evidence = 0;
    unsigned long long
        nonstraight_exact_feasible_arcs_on_axis_edges = 0;
    unsigned long long nonstraight_selected_on_axis_edges = 0;
    unsigned long long factorized_segment_score_evaluations = 0;
    unsigned long long factorized_segment_options = 0;
    unsigned long long factorized_transition_options = 0;
    unsigned long long factorized_states = 0;
    unsigned long long max_factorized_frontier = 0;
    unsigned long long represented_cartesian_assignments = 0;
    unsigned long long published_endpoint_arcs = 0;
    unsigned long long factorized_endpoint_frontier_submissions = 0;
    unsigned long long factorized_endpoint_frontier_unique = 0;
    unsigned long long factorized_endpoint_frontier_replacements = 0;
    unsigned long long factorized_endpoint_frontier_dominated = 0;
    unsigned long long factorized_endpoint_closure_replays = 0;
    bool factorized_endpoint_frontier_counter_saturated = false;
    unsigned long long factorized_solved_geometries = 0;
    unsigned long long factorized_infeasible_geometries = 0;
    unsigned long long factorized_objective_closure_pass = 0;
    unsigned long long factorized_objective_closure_reject = 0;
    bool factorized_counter_saturated = false;
    unsigned long long frozen_unit_step_runs = 0;
    unsigned long long frozen_unit_wire_steps = 0;
    unsigned long long frozen_runs_with_interior_layer_change = 0;
    unsigned long long frozen_interior_layer_transitions = 0;
    unsigned long long terminal_access_cleanup_candidates = 0;
    unsigned long long terminal_access_cleanup_commits = 0;
    unsigned long long terminal_access_cleanup_removed_pairs = 0;
    unsigned long long whole_net_dp_additive_wire_edges = 0;
    unsigned long long whole_net_dp_canonical_wire_edges = 0;
    unsigned long long whole_net_dp_collapsed_wire_multiplicity = 0;
    unsigned long long abstract_path_candidates = 0;
    unsigned long long abstract_path_vertices = 0;
    unsigned long long abstract_path_matched = 0;
    unsigned long long abstract_path_unmatched = 0;
    unsigned long long abstract_path_topology_variants = 0;
    unsigned long long abstract_path_feasible_variants = 0;
    unsigned long long abstract_path_overlay_built = 0;
    unsigned long long abstract_path_overlay_reject = 0;
    unsigned long long abstract_path_dp_solved = 0;
    unsigned long long abstract_path_dp_reject = 0;
    unsigned long long abstract_path_physical_coverage_pass = 0;
    unsigned long long abstract_path_physical_coverage_reject = 0;
    unsigned long long abstract_path_selected_nets = 0;
    unsigned long long abstract_path_selected_planar_edges = 0;
    unsigned long long abstract_path_selected_l = 0;
    unsigned long long abstract_path_selected_z = 0;
    unsigned long long abstract_path_selected_three_bend = 0;
    double whole_net_dp_additive_tof = 0.0;
    double whole_net_dp_exact_tof = 0.0;
    double whole_net_dp_additive_wirelength = 0.0;
    double whole_net_dp_exact_wirelength = 0.0;
    double whole_net_dp_additive_quadratic = 0.0;
    double whole_net_dp_exact_quadratic = 0.0;
    double whole_net_dp_additive_access = 0.0;
    double whole_net_dp_exact_access = 0.0;
    double whole_net_dp_additive_via_shadow = 0.0;
    double whole_net_dp_exact_via_shadow = 0.0;
    unsigned long long whole_net_dp_additive_via_span = 0;
    unsigned long long whole_net_dp_exact_via_span = 0;
    unsigned long long borrowed_scaffold_eligible_nets = 0;
    unsigned long long borrowed_scaffold_target_edges = 0;
    unsigned long long borrowed_scaffold_candidate_pairs = 0;
    unsigned long long borrowed_scaffold_valid_topologies = 0;
    unsigned long long borrowed_scaffold_feasible_candidates = 0;
    unsigned long long borrowed_scaffold_strict_tof_improvements = 0;
    unsigned long long borrowed_scaffold_selected_nets = 0;
    unsigned long long borrowed_scaffold_committed_hbts = 0;
    double borrowed_scaffold_native_exact_tof = 0.0;
    double borrowed_scaffold_selected_exact_tof = 0.0;
    // Exact post-materialization residual epochs.  These are intentionally
    // separate from the sequential first-pass statistics above: a move is
    // counted here only after the complete current net has been ripped up,
    // rescored against the final authoritative demand, and atomically
    // replaced with a strict total-overflow improvement.
    unsigned long long residual_epochs = 0;
    unsigned long long residual_indexed_nets = 0;
    unsigned long long residual_trials = 0;
    unsigned long long residual_feasible_trials = 0;
    unsigned long long residual_target_edges = 0;
    unsigned long long residual_candidate_pairs = 0;
    unsigned long long residual_valid_topologies = 0;
    unsigned long long residual_feasible_candidates = 0;
    unsigned long long residual_commits = 0;
    unsigned long long residual_native_commits = 0;
    unsigned long long residual_borrowed_hbt_commits = 0;
    unsigned long long residual_committed_hbts = 0;
    unsigned long long residual_rollbacks = 0;
    unsigned long long residual_preflight_rejects = 0;
    unsigned long long residual_resource_image_mismatches = 0;
    bool residual_deadline_hit = false;
    double residual_tof_before = 0.0;
    double residual_tof_after = 0.0;
    double residual_tof_drop = 0.0;
    std::vector<double> residual_tof_before_by_die;
    std::vector<double> residual_tof_after_by_die;
    std::vector<double> residual_wire_demand_before_by_die;
    std::vector<double> residual_wire_demand_after_by_die;
    std::vector<double> residual_wire_capacity_by_die;
    unsigned long long compact_straight_candidates = 0;
    unsigned long long compact_dogleg_candidates = 0;
    unsigned long long straight_relief_path_candidates = 0;
    unsigned long long maze_fallback_candidates = 0;
    unsigned long long compact_straight_selected = 0;
    unsigned long long compact_dogleg_selected = 0;
    unsigned long long straight_relief_path_selected = 0;
    unsigned long long maze_fallback_selected = 0;
    unsigned long long candidate_trace_edges = 0;
    unsigned long long candidate_trace_rows = 0;
    unsigned long long candidate_trace_selected_rows = 0;
    unsigned long long candidate_trace_detail_rows = 0;
    unsigned long long candidate_topk_edges = 0;
    unsigned long long candidate_topk_rows = 0;
    unsigned long long candidate_topk_feasible_rows = 0;
    unsigned long long candidate_topk_kept_rows = 0;
    unsigned long long candidate_topk_overlay_better_edges = 0;
    unsigned long long candidate_topk_overlay_best_outside_topk = 0;
    double candidate_topk_regret_sum = 0.0;
    double candidate_topk_max_regret = 0.0;
    unsigned long long layer_oracle_edges = 0;
    unsigned long long layer_oracle_candidates = 0;
    unsigned long long layer_oracle_better_edges = 0;
    unsigned long long layer_oracle_missing_best_edges = 0;
    double layer_oracle_regret_sum = 0.0;
    double layer_oracle_max_regret = 0.0;
    unsigned long long small_tree_oracle_trees = 0;
    unsigned long long small_tree_oracle_skipped_trees = 0;
    unsigned long long small_tree_oracle_combinations = 0;
    unsigned long long small_tree_oracle_better_trees = 0;
    double small_tree_oracle_regret_sum = 0.0;
    double small_tree_oracle_max_regret = 0.0;
    unsigned long long edge_order_oracle_trees = 0;
    unsigned long long edge_order_oracle_skipped_trees = 0;
    unsigned long long edge_order_oracle_permutations = 0;
    unsigned long long edge_order_oracle_sensitive_trees = 0;
    double edge_order_oracle_objective_spread_sum = 0.0;
    double edge_order_oracle_max_objective_spread = 0.0;
    double edge_order_oracle_access_span_spread_sum = 0.0;
    double edge_order_oracle_via_span_spread_sum = 0.0;
    unsigned long long score_breakdown_samples = 0;
    double score_breakdown_pressure_total_sum = 0.0;
    double score_breakdown_wire_bottleneck_sum = 0.0;
    double score_breakdown_wire_background_bottleneck_sum = 0.0;
    double score_breakdown_wire_marginal_bottleneck_sum = 0.0;
    double score_breakdown_via_bottleneck_sum = 0.0;
    double score_breakdown_via_background_bottleneck_sum = 0.0;
    double score_breakdown_via_marginal_bottleneck_sum = 0.0;
    double score_breakdown_over_target_sum = 0.0;
    double score_breakdown_over_edge_sum = 0.0;
    double score_breakdown_fixed_via_sum = 0.0;
    double score_breakdown_fixed_wire_sum = 0.0;
    unsigned long long path_shadow_overlay_samples = 0;
    unsigned long long path_shadow_overlay_infeasible = 0;
    double path_shadow_overlay_independent_total_sum = 0.0;
    double path_shadow_overlay_total_sum = 0.0;
    double path_shadow_overlay_abs_delta_sum = 0.0;
    double path_shadow_overlay_max_abs_delta = 0.0;
    unsigned long long tree_shadow_overlay_samples = 0;
    unsigned long long tree_shadow_overlay_infeasible = 0;
    double tree_shadow_overlay_independent_total_sum = 0.0;
    double tree_shadow_overlay_total_sum = 0.0;
    double tree_shadow_overlay_abs_delta_sum = 0.0;
    double tree_shadow_overlay_max_abs_delta = 0.0;
    unsigned long long canonical_shadow_compare_nets = 0;
    unsigned long long canonical_shadow_compare_failed_nets = 0;
    unsigned long long canonical_shadow_compare_mismatch_nets = 0;
    unsigned long long canonical_shadow_compare_edges = 0;
    unsigned long long canonical_shadow_compare_mismatch_edges = 0;
    double canonical_shadow_compare_abs_delta_sum = 0.0;
    double canonical_shadow_compare_max_abs_delta = 0.0;
    unsigned long long canonical_shadow_overlap_overcount_edges = 0;
    unsigned long long canonical_shadow_missing_closure_edges = 0;
    double canonical_shadow_overlap_overcount_abs_delta_sum = 0.0;
    double canonical_shadow_missing_closure_abs_delta_sum = 0.0;
    unsigned long long canonical_shadow_append_rejected_pairs = 0;
    unsigned long long canonical_shadow_repaired_nets = 0;
    unsigned long long canonical_shadow_repaired_edges = 0;
    double canonical_shadow_repair_abs_delta_sum = 0.0;
    unsigned long long compact_overtarget_detour_audit_edges = 0;
    unsigned long long compact_overtarget_detour_audit_candidates = 0;
    unsigned long long compact_overtarget_detour_audit_better = 0;
    double compact_overtarget_detour_current_overlay_sum = 0.0;
    double compact_overtarget_detour_best_overlay_sum = 0.0;
    unsigned long long detoured_paths = 0;
    unsigned long long straight_relief_considered = 0;
    unsigned long long straight_relief_candidates = 0;
    unsigned long long straight_relief_selected = 0;
    unsigned long long dogleg_relief_selected = 0;
    unsigned long long maze_detoured_paths = 0;
    unsigned long long maze_failed_paths = 0;
    unsigned long long maze_expanded_nodes = 0;
    unsigned long long maze_search_audit_paths = 0;
    unsigned long long maze_search_audit_disagreement_paths = 0;
    double maze_search_cost_sum = 0.0;
    double maze_evaluator_cost_sum = 0.0;
    double maze_search_via_like_cost_sum = 0.0;
    double maze_evaluator_fixed_via_cost_sum = 0.0;
    unsigned long long fallback_oracle_searches = 0;
    unsigned long long fallback_oracle_margin_winners = 0;
    unsigned long long fallback_oracle_later_better = 0;
    double fallback_oracle_regret_sum = 0.0;
    double fallback_oracle_max_regret = 0.0;
    unsigned long long shadow_wire_units = 0;
    int connectivity_checked_nets = 0;
    int connectivity_disconnected_nets = 0;
    int connectivity_closed_nets = 0;
    int connectivity_failed_nets = 0;
    int connectivity_pruned_nets = 0;
    int connectivity_layer_reassigned_nets = 0;
    unsigned long long connectivity_layer_reassignment_attempts = 0;
    unsigned long long connectivity_raw_components = 0;
    unsigned long long connectivity_initial_components = 0;
    unsigned long long connectivity_pruned_pairs = 0;
    unsigned long long connectivity_paths = 0;
    unsigned long long connectivity_pairs = 0;
    unsigned long long hbt_attachment_rejects = 0;
    unsigned long long hbt_pin_only_fallbacks = 0;
    unsigned long long hbt_pin_only_fallback_failures = 0;
    // Physical HBT materialization failures are classified at the transaction
    // boundary.  A candidate is rejected as one unit; these counters make it
    // possible to distinguish a missing endpoint attachment from a later
    // canonicalization/connectivity failure without guessing from the final
    // route image.
    unsigned long long hbt_phys_fail_home_attachment_missing = 0;
    unsigned long long hbt_phys_fail_borrowed_attachment_missing = 0;
    unsigned long long hbt_phys_fail_empty_layer_profile = 0;
    unsigned long long hbt_phys_fail_endpoint_mismatch = 0;
    unsigned long long hbt_phys_fail_cycle_pruned = 0;
    unsigned long long hbt_phys_fail_disconnected_pin_component = 0;
    unsigned long long hbt_phys_fail_pair_incomplete = 0;
    unsigned long long hbt_phys_transaction_rollbacks = 0;
    unsigned long long assigned_tree_edge_paths = 0;
    unsigned long long assigned_node_access_pairs = 0;
    unsigned long long assigned_cross_die_edges_deferred = 0;
    unsigned long long fallback_tree_edge_paths = 0;
    unsigned long long fallback_node_access_pairs = 0;
};

// Stage 3 publishes this value object after layer assignment and physical
// materialization; the transaction itself remains owned by the routing code.
struct InitialThreeDRouteBuildResultCpu {
    ThreeDMaterializationStatsCpu stats;
    int appended_route_pairs = 0;
    int appended_hbt_pairs = 0;
};

struct HotspotCongestionEdge {
    double ratio = 0.0;
    int layer = -1;
    int x = -1;
    int y = -1;
    double demand = 0.0;
    double capacity = 0.0;
    double aggregate_ratio = 0.0;
    double die_ratio = 0.0;
    double die_direction_ratio = 0.0;
    int worst_die = -1;
    int worst_direction = -1;
    double die_demand = 0.0;
    double die_capacity = 0.0;
};

// Snapshot values are owned by reporting; congestion calculation and cache
// lifetime remain in the routing runtime.
struct AceCongestionSnapshot {
    double ace1 = 0.0;
    double ace2 = 0.0;
    double ace5 = 0.0;
    double threshold1 = 0.0;
    double threshold2 = 0.0;
    double threshold5 = 0.0;
    int count1 = 0;
    int count2 = 0;
    int count5 = 0;
    std::vector<unsigned char> edge_class;
};

struct AceRatioEntry {
    double ratio = 0.0;
    int idx = -1;
};

struct MaxGcellCongestionSnapshot {
    double max_ratio = 0.0;
    double die_local_max_ratio = 0.0;
    double die_direction_max_ratio = 0.0;
    double effective_max_ratio = 0.0;
    int max_idx = -1;
    int die_local_max_idx = -1;
    int die_direction_max_idx = -1;
    int die_direction_max_die = -1;
    int die_direction_max_dir = -1;
    int effective_max_idx = -1;
    int gcell_y = 0;
    int die_count = 0;
    std::vector<double> gcell_demand;
    std::vector<double> gcell_capacity;
    std::vector<double> die_gcell_demand;
    std::vector<double> die_gcell_capacity;
    std::vector<double> gcell_die_max_ratio;
    std::vector<double> die_direction_gcell_demand;
    std::vector<double> die_direction_gcell_capacity;
    std::vector<double> gcell_die_direction_max_ratio;
    std::vector<AceRatioEntry> top_edges;
    std::vector<AceRatioEntry> effective_top_edges;
};


struct RoutingOverflowSummary {
    double ace1_congestion_percent = 0.0;
    double ace2_congestion_percent = 0.0;
    double ace5_congestion_percent = 0.0;
    int ace1_edge_count = 0;
    int ace2_edge_count = 0;
    int ace5_edge_count = 0;
    double max_gcell_congestion_percent = 0.0;
    double aggregate_max_gcell_congestion_percent = 0.0;
    double die_local_max_gcell_congestion_percent = 0.0;
    double die_direction_max_gcell_congestion_percent = 0.0;
    double average_gcell_congestion_percent = 0.0;
    int p1_effective_over_target_gcell_count = 0;
    double p1_effective_over_target_excess_demand = 0.0;
    int positive_capacity_edge_count = 0;
    int positive_capacity_gcell_count = 0;
    std::array<HotspotCongestionEdge, 5> top_gcell_congestion_edges;
    int top_gcell_congestion_edge_count = 0;
    int routable_edge_count = 0;
    int overfull_edge_count = 0;
    int zero_capacity_overflow_edge_count = 0;
    double total_overflow = 0.0;
    double max_overflow = 0.0;
    double zero_capacity_overflow = 0.0;
    double zero_capacity_max_overflow = 0.0;
    double positive_capacity_total_overflow = 0.0;
    double positive_capacity_max_overflow = 0.0;
    double total_capacity = 0.0;
    bool per_die_overflow_valid = false;
    std::vector<f3dgr::RoutingOfficialOverflowTerms> per_die_overflow;
    f3dgr::RoutingOfficialOverflowTerms per_die_overflow_global;
    int max_overflow_edge_layer = -1;
    int max_overflow_edge_x = -1;
    int max_overflow_edge_y = -1;
};




// Congestion-delta values are immutable handoff objects. Their computation
// remains in the graph routing owner; this boundary only owns their layout.
struct MaxGcellDelta {
    double before_max_ratio = 0.0;
    double after_max_ratio = 0.0;
    double pressure_delta = 0.0;
    double current_max_delta = 0.0;
    double over_target_pressure_delta = 0.0;
    double over_target_demand_delta = 0.0;
    double plateau_pressure_delta = 0.0;
    double plateau_demand_delta = 0.0;
    int touched_over_target_count = 0;
    int relieved_over_target_count = 0;
    int touched_plateau_count = 0;
    int relieved_plateau_count = 0;
    bool touched_current_max = false;
    bool relieved_extreme_edge = false;
    bool creates_worse_than_before = false;
};

struct InternalEdgeOverflowDelta {
    double linear_delta = 0.0;
    double zero_capacity_delta = 0.0;
    double overfull_demand_delta = 0.0;
    double overfull_capacity_delta = 0.0;
    int touched_edges = 0;
};

struct InternalEdgeOverflowSnapshot {
    double linear_excess = 0.0;
    double zero_capacity_excess = 0.0;
    double overfull_demand = 0.0;
    double overfull_capacity = 0.0;
    double total_capacity = 0.0;
};

struct InternalEdgeMetricImprovement {
    double overfull_demand_capacity_percent = 0.0;
    double total_overflow_capacity_percent = 0.0;
    double total_overflow = 0.0;
    double linear_excess = 0.0;
    double zero_capacity_overflow = 0.0;
};

struct P1GcellTargetProgressCpu {
    int over_target_count = 0;
    double over_target_demand = 0.0;
    double over_target_pressure = 0.0;
};

}  // namespace graph

#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_ROUTE_JOURNAL_CONTRACT_PART
#include "database.hpp"
#undef F3DGR_DATABASE_ROUTE_JOURNAL_CONTRACT_PART
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

namespace graph {

// Reporting value objects. Runtime counters and summarization remain owned by graph.
struct HBTResourceSummary {
    int legal_edges = 0;
    int overfull_edges = 0;
    int illegal_edges = 0;
    double total_demand = 0.0;
    double total_capacity = 0.0;
    double total_reserved = 0.0;
    double overfull_demand = 0.0;
    double overfull_capacity = 0.0;
    double total_overflow = 0.0;
    double max_overflow = 0.0;
    double max_overflow_capacity_percent = 0.0;
    double linear_excess = 0.0;
    double zero_capacity_overflow = 0.0;
    double illegal_demand = 0.0;
    double illegal_reserved = 0.0;
    double total_demand_capacity_percent = 0.0;
    double overfull_demand_capacity_percent = 0.0;
    double total_overflow_capacity_percent = 0.0;
    int worst_l = -1;
    int worst_x = -1;
    int worst_y = -1;
    double worst_percent = 0.0;
};
struct RouteCostSummary {
    double wirelength_dbu = 0.0;
    double wirelength_um = 0.0;
    int via_count = 0;
    int ordinary_via_count = 0;
    int hbt_count = 0;
    unsigned long long active_demand_edges = 0;
    unsigned long long wire_edges = 0;
    unsigned long long via_edges = 0;
    unsigned long long hbt_edges = 0;
};
struct OrdinaryViaResourceSummary {
    int capacity_sites = 0;
    int active_sites = 0;
    int overfull_sites = 0;
    int zero_capacity_active_sites = 0;
    int ace1_site_count = 0;
    int ace2_site_count = 0;
    int ace5_site_count = 0;
    double total_units = 0.0;
    double total_capacity = 0.0;
    double total_overflow = 0.0;
    double zero_capacity_units = 0.0;
    double soft_linear_cost = 0.0;
    double soft_near_full_cost = 0.0;
    double soft_overflow_cost = 0.0;
    double soft_zero_proxy_cost = 0.0;
    double soft_total_cost = 0.0;
    double max_utilization_percent = 0.0;
    double ace1_utilization_percent = 0.0;
    double ace2_utilization_percent = 0.0;
    double ace5_utilization_percent = 0.0;
    int worst_l = -1;
    int worst_x = -1;
    int worst_y = -1;
};
struct WireCongestionLayerSnapshotCpu {
    double resource = 0.0;
    double demand = 0.0;
    double total_overflow = 0.0;
    double max_overflow = 0.0;
    int overfull_edges = 0;
};

struct WireCongestionSnapshotCpu {
    std::vector<WireCongestionLayerSnapshotCpu> layers;
    double total_resource = 0.0;
    double total_demand = 0.0;
    double total_overflow = 0.0;
    int total_overfull_edges = 0;
};

struct CurrentTreeResidualEvidenceStatsCpu {
    bool feasible = false;
    std::size_t evidence_edges = 0;
    std::size_t breakpoints = 0;
};

}  // namespace graph

#define F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_PART

namespace graph {

// Epoch-entry wirelength is reporting state; route mutation remains owned by
// model.hpp and records each net before its first serialized change.
namespace physical_overflow_trunk_detail {

struct ResidualEpochMetricCheckpointCpu {
    std::map<int, double> entry_wirelength_by_net;

    void reset() { entry_wirelength_by_net.clear(); }
};

}  // namespace physical_overflow_trunk_detail

}  // namespace graph


// Maze RF 的输入行和模型接口是只读 reporting 边界。模型实现不拥有 Maze
// 队列、拥塞账本或 HBT 占用；这些可变状态仍由 topology/maze owner 管理。
namespace f3dgr::maze_rf {

struct FeatureRow {
    std::uint64_t sample_id = 0;
    int net_id = -1;
    int round = 0;
    int phase = 0;
    std::uint64_t baseline_order = 0;
    unsigned int retry_count = 0;
    double global_overflow = 0.0;
    double total_pressure = 0.0;
    double strongest_overflow = 0.0;
    int strongest_resource_kind = 0;
    std::uint64_t overfull_step_count = 0;
    double sum_tree_excess = 0.0;
    double max_tree_excess = 0.0;
    std::uint64_t route_step_count = 0;
    std::uint64_t tree_edge_count = 0;
    std::uint64_t tree_node_count = 0;
    std::uint64_t required_node_count = 0;
    double bbox_width_normalized = 0.0;
    double bbox_height_normalized = 0.0;
    std::uint64_t portal_step_count = 0;
    int has_paired_hbt = 0;
    int allow_metal_sharing = 0;
    std::uint64_t previous_expanded = 0;
    double window_expansion_normalized = 0.0;
    std::uint64_t contributor_run_count = 0;
    double ripup_overflow_relief = 0.0;
    std::uint64_t fully_relieved_step_count = 0;
    double strongest_route_demand = 0.0;
    double strongest_capacity = 0.0;
    double strongest_utilization = 0.0;
    std::uint64_t strongest_owner_count = 0;
    std::uint64_t local_legal_escape_count = 0;
    std::uint64_t local_zero_overflow_escape_count = 0;
    double local_escape_spare_capacity = 0.0;
    std::uint64_t local_legal_detour_count = 0;
    std::uint64_t local_zero_overflow_detour_count = 0;
    double local_best_detour_added_overflow = -1.0;
    std::uint64_t nearby_portal_count = 0;
    std::uint64_t nearby_usable_portal_count = 0;
    double nearby_portal_free_fraction = 0.0;
};

class ForestBundle {
  public:
    ForestBundle();
    ~ForestBundle();
    ForestBundle(const ForestBundle&) = delete;
    ForestBundle& operator=(const ForestBundle&) = delete;

    bool load(const std::string& path);
    bool ready() const noexcept;
    double score(const FeatureRow& row, int phase) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace f3dgr::maze_rf

namespace f3dgr::maze_rf {

struct FractionPolicy {
    double initial_fraction = 1.0;
    double minimum_fraction = 1.0;
    double decay = 1.0;
};

enum class ConvergenceReason {
    Continue,
    OverflowZero,
    ConfiguredTarget,
    CompleteWorklistExhausted,
    TraceRoundLimit,
    LowBenefit,
};

struct ConvergencePolicy {
    double target_overflow = 0.0;
    double comparison_tolerance = 1.0e-9;
    double minimum_useful_drop_per_second = 1.0;
    double best_rate_fraction = 0.10;
    int first_low_gain_round = 2;
    int low_gain_patience = 2;
};

struct ConvergenceObservation {
    double overflow_before = 0.0;
    double overflow_after = 0.0;
    double elapsed_seconds = 0.0;
    bool retained_improvement = false;
    bool trace_round_limit = false;
    bool ranking_active = false;
    int round = 1;
};

struct ConvergenceState {
    double best_drop_per_second = 0.0;
    int consecutive_low_gain_rounds = 0;
};

struct ConvergenceDecision {
    double overflow_drop = 0.0;
    double drop_per_second = 0.0;
    double useful_rate_floor = 0.0;
    bool low_gain = false;
    int consecutive_low_gain_rounds = 0;
    bool should_stop = false;
    bool stop_is_exact = false;
    ConvergenceReason reason = ConvergenceReason::Continue;
};

double topFractionForRound(const FractionPolicy& policy, int round);

const char* convergenceReasonName(ConvergenceReason reason);

ConvergenceDecision evaluateConvergence(
    const ConvergenceObservation& observation,
    ConvergenceState& state,
    const ConvergencePolicy& policy = {});

}  // namespace f3dgr::maze_rf


#ifndef F3DGR_MODEL_BUILD
#include "model.hpp"
#endif

#endif  // F3DGR_REPORTING_HEADER_SEEN

#if defined(F3DGR_REPORTING_PHYSICAL_TRUNK_TELEMETRY_PART)
// Expanded inside graph at the original aggregate position.
inline bool physicalOverflowTrunkTelemetryClosureValid(
    const PhysicalOverflowTrunkRouteStatsCpu& stats) noexcept {
    const bool residual_closed =
        f3dgr::physical_overflow_trunk::residualTelemetryClosureValid({
        stats.proposals_materialized,
        stats.proposal_resume_attempts,
        stats.proposals_evaluated,
        stats.proposals_acknowledged,
        stats.proposal_deadline_deferred,
        stats.scaffold_placements_materialized,
        stats.multi_scaffold_proposals,
        stats.sparse_candidates_materialized,
        stats.semantic_route_unique_evaluations,
        stats.semantic_route_duplicates,
        stats.semantic_representative_updates,
        stats.incomplete_net_searches,
        stats.pending_domain_refreshes,
        stats.pending_revision_refreshes,
        stats.frontier_nets_started,
        stats.frontier_nets_served,
        stats.frontier_requeues,
        stats.frontier_retired,
        stats.hbt_services,
        stats.cycle_normalization_attempts,
        stats.cycle_normalization_successes,
        stats.cycle_normalization_failures,
        stats.cycle_normalization_cancelled,
        stats.cycle_normalization_removed_unit_edges,
        stats.cycle_normalization_post_gate_failures,
        stats.cycle_normalization_multi_cycle_rejects,
        stats.cycle_normalization_exact_tree_trials,
        stats.cycle_normalization_exact_tree_feasible,
        stats.residual_epochs_started,
        stats.residual_epochs_published,
        stats.negotiated_history_updates,
        stats.history_bootstrap_attempts,
        stats.history_bootstrap_applied,
        stats.history_bootstrap_consumed,
        stats.strict_frontier_partitioned,
        stats.additional_contributor_sweeps});
    using Count = PhysicalOverflowTrunkRouteStatsCpu::Count;
    const Count maximum = std::numeric_limits<Count>::max();
    const bool cache_sum_fits =
        stats.sparse_hot_baseline_cache_misses <=
            maximum - stats.sparse_hot_baseline_cache_hits;
    const Count cache_lookups = cache_sum_fits
        ? stats.sparse_hot_baseline_cache_hits +
              stats.sparse_hot_baseline_cache_misses
        : maximum;
    Count hbt_evaluated = 0;
    Count hbt_incumbents = 0;
    Count hbt_committed = 0;
    bool hbt_flow_sums_fit = true;
    for (std::size_t flow = 0;
         flow < stats.hbt_evaluated_by_flow.size(); ++flow) {
        hbt_flow_sums_fit =
            f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                hbt_evaluated,
                stats.hbt_evaluated_by_flow[flow]) &&
            hbt_flow_sums_fit;
        hbt_flow_sums_fit =
            f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                hbt_incumbents,
                stats.hbt_incumbent_by_flow[flow]) &&
            hbt_flow_sums_fit;
        hbt_flow_sums_fit =
            f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                hbt_committed,
                stats.hbt_committed_by_flow[flow]) &&
            hbt_flow_sums_fit;
    }
    Count hbt_search_identity_checks =
        stats.hbt_signed_identity_search_passes;
    const bool hbt_search_identity_sum_fits =
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            hbt_search_identity_checks,
            stats.hbt_signed_identity_search_mismatches);
    Count hbt_revalidation_identity_checks =
        stats.hbt_signed_identity_revalidation_passes;
    const bool hbt_revalidation_identity_sum_fits =
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            hbt_revalidation_identity_checks,
            stats.hbt_signed_identity_revalidation_mismatches);
    Count hbt_whole_tree_closure_failures = 0;
    const bool hbt_whole_tree_failure_sum_fits =
        f3dgr::physical_overflow_trunk::checkedTelemetryArraySum(
            stats.hbt_whole_tree_closure_failures,
            hbt_whole_tree_closure_failures);
    Count hbt_whole_tree_closure_partition =
        stats.hbt_whole_tree_closure_passes;
    const bool hbt_whole_tree_partition_fits =
        hbt_whole_tree_failure_sum_fits &&
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            hbt_whole_tree_closure_partition,
            hbt_whole_tree_closure_failures);
    const bool hbt_closed = hbt_flow_sums_fit &&
        hbt_search_identity_sum_fits &&
        hbt_revalidation_identity_sum_fits &&
        hbt_whole_tree_partition_fits &&
        hbt_whole_tree_closure_partition ==
            stats.hbt_whole_tree_closure_checks &&
        stats.hbt_complete_site_pool_scopes ==
            stats.hbt_scopes_built &&
        stats.hbt_complete_site_pool_scopes <=
            stats.hbt_complete_site_pool_memberships &&
        hbt_evaluated <= stats.hbt_services &&
        hbt_incumbents <= stats.hbt_whole_tree_closure_passes &&
        stats.hbt_whole_tree_closure_checks <= hbt_evaluated &&
        hbt_committed == stats.hbt_committed &&
        stats.hbt_committed <= stats.accepted &&
        stats.hbt_committed <=
            stats.hbt_signed_identity_revalidation_passes &&
        stats.hbt_peeks <= stats.hbt_services &&
        stats.hbt_deadline_defers <= stats.hbt_services &&
        stats.hbt_capacity_rejects <= stats.hbt_exact_rejects &&
        stats.hbt_signed_identity_search_mismatches <=
            stats.hbt_exact_rejects &&
        hbt_search_identity_checks <= hbt_evaluated &&
        hbt_revalidation_identity_checks <=
            stats.lazy_revalidation_attempts &&
        stats.hbt_signed_identity_revalidation_mismatches <=
            stats.lazy_revalidation_rejected;
    Count capture_failure_buckets = 0;
    Count mark_failure_buckets = 0;
    Count residual_trunk_partitions = 0;
    Count movable_trunk_partitions = 0;
    Count family_materialized = 0;
    Count family_evaluated = 0;
    const bool regeneration_sums_fit =
        f3dgr::physical_overflow_trunk::checkedTelemetryArraySum(
            stats.regeneration_capture_failure_by_reason,
            capture_failure_buckets) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryArraySum(
            stats.regeneration_mark_failure_by_reason,
            mark_failure_buckets) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            residual_trunk_partitions,
            stats.regenerated_bases_residual_trunks_zero) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            residual_trunk_partitions,
            stats.regenerated_bases_residual_trunks_one) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            residual_trunk_partitions,
            stats.regenerated_bases_residual_trunks_multiple) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            movable_trunk_partitions,
            stats.regenerated_bases_movable_trunks_zero) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            movable_trunk_partitions,
            stats.regenerated_bases_movable_trunks_one) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            movable_trunk_partitions,
            stats.regenerated_bases_movable_trunks_multiple) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryArraySum(
            stats.proposal_family_materialized, family_materialized) &&
        f3dgr::physical_overflow_trunk::checkedTelemetryArraySum(
            stats.proposal_family_evaluated, family_evaluated);
    bool family_rejections_closed = true;
    for (std::size_t family = 0;
         family < stats.proposal_family_evaluated.size(); ++family) {
        const Count evaluated = stats.proposal_family_evaluated[family];
        family_rejections_closed = family_rejections_closed &&
            stats.proposal_family_seed_rejects[family] <= evaluated &&
            stats.proposal_family_dp_rejects[family] <= evaluated &&
            stats.proposal_family_topology_rejects[family] <= evaluated &&
            stats.proposal_family_exact_rejects[family] <= evaluated &&
            stats.proposal_family_working_rejects[family] <= evaluated;
    }
    const auto sparse_family = static_cast<std::size_t>(
        f3dgr::physical_overflow_trunk::
            ResidualCandidateTelemetryClass::SparseBase);
    const auto single_family = static_cast<std::size_t>(
        f3dgr::physical_overflow_trunk::
            ResidualCandidateTelemetryClass::SingleScaffold);
    const auto multi_family = static_cast<std::size_t>(
        f3dgr::physical_overflow_trunk::
            ResidualCandidateTelemetryClass::MultiScaffold);
    return residual_closed && cache_sum_fits && hbt_closed &&
        regeneration_sums_fit && family_rejections_closed &&
        capture_failure_buckets == stats.regeneration_capture_failures &&
        mark_failure_buckets == stats.regeneration_mark_failures &&
        residual_trunk_partitions == stats.regenerated_bases_marked &&
        movable_trunk_partitions == stats.regeneration_line_domains_built &&
        family_materialized == stats.proposals_materialized &&
        family_evaluated == stats.proposals_evaluated &&
        stats.proposal_family_materialized[sparse_family] ==
            stats.sparse_candidates_materialized &&
        stats.proposal_family_materialized[multi_family] ==
            stats.multi_scaffold_proposals &&
        stats.proposal_family_evaluated[multi_family] ==
            stats.multi_scaffold_candidates_evaluated &&
        stats.regenerated_base_acknowledged <=
            stats.sparse_source_services &&
        stats.shifted_singleton_acknowledged <=
            stats.proposal_family_evaluated[single_family] &&
        stats.multi_scaffold_acknowledged <=
            stats.proposal_family_evaluated[multi_family] &&
        stats.regenerated_empty_line_trunks <= stats.trunks &&
        cache_lookups <= stats.regeneration_captures &&
        (stats.sparse_hot_baseline_cache_misses != 0 ||
         stats.sparse_full_planar_units_scanned == 0) &&
        stats.sparse_event_graph_vertices_max <=
            stats.sparse_event_graph_vertices_total &&
        stats.sparse_event_graph_edges_max <=
            stats.sparse_event_graph_edges_total &&
        stats.sparse_dijkstra_roots >=
            stats.sparse_candidates_materialized &&
        stats.sparse_dijkstra_visited_states >=
            stats.sparse_dijkstra_searches &&
        stats.shifted_candidates_evaluated <=
            stats.proposals_evaluated &&
        stats.shifted_candidates_exact_feasible <=
            stats.shifted_candidates_evaluated &&
        stats.shifted_candidates_working_admissible <=
            stats.shifted_candidates_exact_feasible &&
        stats.shifted_candidates_accepted <=
            stats.accepted &&
        stats.multi_scaffold_candidates_evaluated <=
            stats.shifted_candidates_evaluated &&
        stats.multi_scaffold_candidates_exact_feasible <=
            stats.multi_scaffold_candidates_evaluated &&
        stats.multi_scaffold_candidates_working_admissible <=
            stats.multi_scaffold_candidates_exact_feasible &&
        stats.multi_scaffold_candidates_accepted <=
            stats.shifted_candidates_accepted &&
        stats.residual_dag_candidates_materialized <=
            stats.proposals_materialized &&
        stats.residual_dag_candidates_evaluated <=
            stats.residual_dag_candidates_materialized &&
        stats.residual_dag_candidates_dp_feasible <=
            stats.residual_dag_candidates_evaluated &&
        stats.residual_dag_candidates_exact_feasible <=
            stats.residual_dag_candidates_dp_feasible &&
        stats.residual_dag_candidates_working_admissible <=
            stats.residual_dag_candidates_exact_feasible &&
        stats.residual_dag_candidates_accepted <=
            stats.residual_dag_candidates_working_admissible &&
        stats.residual_dag_candidates_accepted <= stats.accepted &&
        stats.residual_dag_multi_selected_dp <=
            stats.residual_dag_selected_detour_edges / 2 &&
        stats.residual_dag_multi_selected_dp <=
            stats.residual_dag_candidates_dp_feasible &&
        stats.residual_dag_multi_exact_feasible <=
            stats.residual_dag_multi_selected_dp &&
        stats.residual_dag_multi_working_admissible <=
            stats.residual_dag_multi_exact_feasible &&
        stats.residual_dag_multi_accepted <=
            stats.residual_dag_multi_working_admissible &&
        stats.residual_dag_multi_accepted <=
            stats.residual_dag_candidates_accepted;
}

inline bool recordPhysicalOverflowTrunkCount(
    PhysicalOverflowTrunkRouteStatsCpu& stats,
    PhysicalOverflowTrunkRouteStatsCpu::Count& counter,
    PhysicalOverflowTrunkRouteStatsCpu::Count increment = 1) noexcept {
    if (f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            counter, increment))
        return true;
    stats.telemetry_saturated = true;
    stats.initial_state_invalid = true;
    return false;
}

template <std::size_t Size>
inline bool recordPostInitialRegenerationFailure(
    PhysicalOverflowTrunkRouteStatsCpu& stats,
    PhysicalOverflowTrunkRouteStatsCpu::Count& aggregate,
    std::array<PhysicalOverflowTrunkRouteStatsCpu::Count, Size>& buckets,
    f3dgr::post_initial_regeneration::Failure failure) noexcept {
    const std::size_t index = f3dgr::physical_overflow_trunk::
        postInitialRegenerationFailureIndex(failure);
    if (index >= buckets.size()) {
        stats.initial_state_invalid = true;
        return false;
    }
    // Keep the aggregate and its reason partition transactional.  Saturation
    // invalidates the pass either way; recording both attempts preserves the
    // strongest available diagnostic without hiding the failure reason.
    const bool aggregate_ok = recordPhysicalOverflowTrunkCount(
        stats, aggregate);
    const bool bucket_ok = recordPhysicalOverflowTrunkCount(
        stats, buckets[index]);
    return aggregate_ok && bucket_ok;
}

template <std::size_t Size>
inline bool recordResidualCandidateFamilyCount(
    PhysicalOverflowTrunkRouteStatsCpu& stats,
    std::array<PhysicalOverflowTrunkRouteStatsCpu::Count, Size>& counters,
    f3dgr::physical_overflow_trunk::ResidualCandidateTelemetryClass family)
    noexcept {
    const std::size_t index = static_cast<std::size_t>(family);
    if (index >= counters.size()) {
        stats.initial_state_invalid = true;
        return false;
    }
    return recordPhysicalOverflowTrunkCount(stats, counters[index]);
}

inline void printPhysicalResidualRegenerationDiagnostics(
    const PhysicalOverflowTrunkRouteStatsCpu& stats,
    const char* scope) {
    using Family = f3dgr::physical_overflow_trunk::
        ResidualCandidateTelemetryClass;
    const auto ull = [](PhysicalOverflowTrunkRouteStatsCpu::Count value) {
        return static_cast<unsigned long long>(value);
    };
    const auto family = [&](const auto& counters, Family which) {
        return ull(counters[static_cast<std::size_t>(which)]);
    };
    std::printf(
        "    [physical-overflow-trunk-regeneration-diagnostics] scope=%s "
        "bases=(marked=%llu,residual_trunks=(zero=%llu,one=%llu,multiple=%llu),"
        "line_domains=%llu,empty_line_trunks=%llu,"
        "movable_trunks=(zero=%llu,one=%llu,multiple=%llu)) "
        "ack=(base=%llu,single=%llu,multi=%llu) "
        "deadline=(multi_pending_before_materialization=%llu) "
        "construction_reject=(capture=%llu,mark=%llu,line_domain=%llu,"
        "cursor=%llu) "
        "family=(materialized=%llu/%llu/%llu,evaluated=%llu/%llu/%llu,"
        "seed_reject=%llu/%llu/%llu,dp_reject=%llu/%llu/%llu,"
        "topology_reject=%llu/%llu/%llu,exact_reject=%llu/%llu/%llu,"
        "working_reject=%llu/%llu/%llu) "
        "family_start=worklist_stratified_support_cardinality "
        "family_cycle=single_scaffold/multi_scaffold/sparse_base\n",
        scope,
        ull(stats.regenerated_bases_marked),
        ull(stats.regenerated_bases_residual_trunks_zero),
        ull(stats.regenerated_bases_residual_trunks_one),
        ull(stats.regenerated_bases_residual_trunks_multiple),
        ull(stats.regeneration_line_domains_built),
        ull(stats.regenerated_empty_line_trunks),
        ull(stats.regenerated_bases_movable_trunks_zero),
        ull(stats.regenerated_bases_movable_trunks_one),
        ull(stats.regenerated_bases_movable_trunks_multiple),
        ull(stats.regenerated_base_acknowledged),
        ull(stats.shifted_singleton_acknowledged),
        ull(stats.multi_scaffold_acknowledged),
        ull(stats.multi_scaffold_pending_before_materialization_at_deadline),
        ull(stats.regeneration_capture_failures),
        ull(stats.regeneration_mark_failures),
        ull(stats.regeneration_shift_domain_failures),
        ull(stats.regeneration_shift_cursor_failures),
        family(stats.proposal_family_materialized, Family::SparseBase),
        family(stats.proposal_family_materialized, Family::SingleScaffold),
        family(stats.proposal_family_materialized, Family::MultiScaffold),
        family(stats.proposal_family_evaluated, Family::SparseBase),
        family(stats.proposal_family_evaluated, Family::SingleScaffold),
        family(stats.proposal_family_evaluated, Family::MultiScaffold),
        family(stats.proposal_family_seed_rejects, Family::SparseBase),
        family(stats.proposal_family_seed_rejects, Family::SingleScaffold),
        family(stats.proposal_family_seed_rejects, Family::MultiScaffold),
        family(stats.proposal_family_dp_rejects, Family::SparseBase),
        family(stats.proposal_family_dp_rejects, Family::SingleScaffold),
        family(stats.proposal_family_dp_rejects, Family::MultiScaffold),
        family(stats.proposal_family_topology_rejects, Family::SparseBase),
        family(stats.proposal_family_topology_rejects,
               Family::SingleScaffold),
        family(stats.proposal_family_topology_rejects, Family::MultiScaffold),
        family(stats.proposal_family_exact_rejects, Family::SparseBase),
        family(stats.proposal_family_exact_rejects, Family::SingleScaffold),
        family(stats.proposal_family_exact_rejects, Family::MultiScaffold),
        family(stats.proposal_family_working_rejects, Family::SparseBase),
        family(stats.proposal_family_working_rejects,
               Family::SingleScaffold),
        family(stats.proposal_family_working_rejects,
               Family::MultiScaffold));

    std::printf(
        "    [physical-overflow-trunk-regeneration-failure-buckets] "
        "scope=%s order=Failure-enum capture=", scope);
    for (std::size_t index = 0;
         index < stats.regeneration_capture_failure_by_reason.size();
         ++index) {
        std::printf("%s%llu", index == 0 ? "" : "/",
                    ull(stats.regeneration_capture_failure_by_reason[index]));
    }
    std::printf(" mark=");
    for (std::size_t index = 0;
         index < stats.regeneration_mark_failure_by_reason.size(); ++index) {
        std::printf("%s%llu", index == 0 ? "" : "/",
                    ull(stats.regeneration_mark_failure_by_reason[index]));
    }
    std::printf("\n");
}

inline void printPhysicalResidualDagDiagnostics(
    const PhysicalOverflowTrunkRouteStatsCpu& stats,
    const char* scope) {
    const auto ull = [](PhysicalOverflowTrunkRouteStatsCpu::Count value) {
        return static_cast<unsigned long long>(value);
    };
    std::printf(
        "    [physical-overflow-trunk-residual-dag] scope=%s "
        "candidates=(materialized=%llu,evaluated=%llu,dp_feasible=%llu,"
        "exact_feasible=%llu,working_admissible=%llu,committed=%llu) "
        "evidence=(edges=%llu,breakpoints=%llu) "
        "traceback=(selected_detour_edges=%llu,"
        "multi=(dp=%llu,exact=%llu,working_admissible=%llu,"
        "committed=%llu))\n",
        scope,
        ull(stats.residual_dag_candidates_materialized),
        ull(stats.residual_dag_candidates_evaluated),
        ull(stats.residual_dag_candidates_dp_feasible),
        ull(stats.residual_dag_candidates_exact_feasible),
        ull(stats.residual_dag_candidates_working_admissible),
        ull(stats.residual_dag_candidates_accepted),
        ull(stats.residual_dag_evidence_edges),
        ull(stats.residual_dag_breakpoints),
        ull(stats.residual_dag_selected_detour_edges),
        ull(stats.residual_dag_multi_selected_dp),
        ull(stats.residual_dag_multi_exact_feasible),
        ull(stats.residual_dag_multi_working_admissible),
        ull(stats.residual_dag_multi_accepted));
    std::fflush(stdout);
}

inline bool assignPhysicalOverflowTrunkSize(
    PhysicalOverflowTrunkRouteStatsCpu& stats,
    PhysicalOverflowTrunkRouteStatsCpu::Count& counter,
    std::size_t value) noexcept {
    using Count = PhysicalOverflowTrunkRouteStatsCpu::Count;
    if constexpr (sizeof(std::size_t) > sizeof(Count)) {
        if (value > static_cast<std::size_t>(
                        std::numeric_limits<Count>::max())) {
            counter = std::numeric_limits<Count>::max();
            stats.telemetry_saturated = true;
            stats.initial_state_invalid = true;
            return false;
        }
    }
    counter = static_cast<Count>(value);
    return true;
}

inline bool recordPhysicalOverflowTrunkSize(
    PhysicalOverflowTrunkRouteStatsCpu& stats,
    PhysicalOverflowTrunkRouteStatsCpu::Count& counter,
    std::size_t increment) noexcept {
    using Count = PhysicalOverflowTrunkRouteStatsCpu::Count;
    if constexpr (sizeof(std::size_t) > sizeof(Count)) {
        if (increment > static_cast<std::size_t>(
                            std::numeric_limits<Count>::max())) {
            counter = std::numeric_limits<Count>::max();
            stats.telemetry_saturated = true;
            stats.initial_state_invalid = true;
            return false;
        }
    }
    return recordPhysicalOverflowTrunkCount(
        stats, counter, static_cast<Count>(increment));
}

inline bool recordPhysicalOverflowTrunkCountPair(
    PhysicalOverflowTrunkRouteStatsCpu& stats,
    PhysicalOverflowTrunkRouteStatsCpu::Count& first,
    PhysicalOverflowTrunkRouteStatsCpu::Count& second) noexcept {
    using Count = PhysicalOverflowTrunkRouteStatsCpu::Count;
    const Count maximum = std::numeric_limits<Count>::max();
    if (first == maximum || second == maximum) {
        stats.telemetry_saturated = true;
        stats.initial_state_invalid = true;
        return false;
    }
    ++first;
    ++second;
    return true;
}

inline bool mergePhysicalOverflowTrunkStats(
    PhysicalOverflowTrunkRouteStatsCpu& total,
    const PhysicalOverflowTrunkRouteStatsCpu& epoch,
    bool first_epoch) {
    using Count = PhysicalOverflowTrunkRouteStatsCpu::Count;
    auto add = [&](Count& destination, Count source) {
        return recordPhysicalOverflowTrunkCount(total, destination, source);
    };
    bool ok = true;
    total.ran = total.ran || epoch.ran;
    total.rolled_back = total.rolled_back || epoch.rolled_back;
    total.initial_state_invalid =
        total.initial_state_invalid || epoch.initial_state_invalid;
    total.deadline_hit = total.deadline_hit || epoch.deadline_hit;
    total.closure_deadline_hit =
        total.closure_deadline_hit || epoch.closure_deadline_hit;
    total.telemetry_saturated =
        total.telemetry_saturated || epoch.telemetry_saturated;
    total.published_prefix_retained =
        total.published_prefix_retained || epoch.published_prefix_retained;
    total.contributor_sweep_pending =
        total.contributor_sweep_pending || epoch.contributor_sweep_pending;
    total.strict_frontier_partitioned =
        total.strict_frontier_partitioned ||
        epoch.strict_frontier_partitioned;
    if (first_epoch)
        total.lazy_revalidation_accounting_closed =
            epoch.lazy_revalidation_accounting_closed;
    else
        total.lazy_revalidation_accounting_closed =
            total.lazy_revalidation_accounting_closed &&
            epoch.lazy_revalidation_accounting_closed;

#define F3DGR_MERGE_TRUNK_COUNT(field) \
    ok = add(total.field, epoch.field) && ok
    F3DGR_MERGE_TRUNK_COUNT(residual_epochs_started);
    F3DGR_MERGE_TRUNK_COUNT(residual_epochs_published);
    F3DGR_MERGE_TRUNK_COUNT(residual_epochs_rolled_back);
    F3DGR_MERGE_TRUNK_COUNT(authoritative_overfull_edges);
    F3DGR_MERGE_TRUNK_COUNT(worklist_nets);
    F3DGR_MERGE_TRUNK_COUNT(logical_trees);
    F3DGR_MERGE_TRUNK_COUNT(trunks);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_captures);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_capture_failures);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_mark_failures);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_domain_resources);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_pre_rip_trunks);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_bases_marked);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_bases_residual_trunks_zero);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_bases_residual_trunks_one);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_bases_residual_trunks_multiple);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_line_domains_built);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_empty_line_trunks);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_bases_movable_trunks_zero);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_bases_movable_trunks_one);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_bases_movable_trunks_multiple);
    F3DGR_MERGE_TRUNK_COUNT(regenerated_base_acknowledged);
    F3DGR_MERGE_TRUNK_COUNT(shifted_singleton_acknowledged);
    F3DGR_MERGE_TRUNK_COUNT(multi_scaffold_acknowledged);
    F3DGR_MERGE_TRUNK_COUNT(
        multi_scaffold_pending_before_materialization_at_deadline);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_shift_domain_failures);
    F3DGR_MERGE_TRUNK_COUNT(regeneration_shift_cursor_failures);
    F3DGR_MERGE_TRUNK_COUNT(shifted_line_domain_lines);
    F3DGR_MERGE_TRUNK_COUNT(shifted_line_domain_hanan_lines);
    F3DGR_MERGE_TRUNK_COUNT(
        shifted_line_domain_residual_breakpoint_lines);
    F3DGR_MERGE_TRUNK_COUNT(systematic_zero_wl_shift_trunks);
    F3DGR_MERGE_TRUNK_COUNT(systematic_zero_wl_shift_interval_lines);
    F3DGR_MERGE_TRUNK_COUNT(systematic_zero_wl_shift_lines);
    F3DGR_MERGE_TRUNK_COUNT(systematic_zero_wl_shift_proposals);
    F3DGR_MERGE_TRUNK_COUNT(shifted_detour_scaffold_proposals);
    F3DGR_MERGE_TRUNK_COUNT(shifted_source_services);
    F3DGR_MERGE_TRUNK_COUNT(sparse_source_services);
    F3DGR_MERGE_TRUNK_COUNT(proposal_source_alternations);
    F3DGR_MERGE_TRUNK_COUNT(sparse_root_assignments);
    F3DGR_MERGE_TRUNK_COUNT(sparse_candidates_materialized);
    F3DGR_MERGE_TRUNK_COUNT(sparse_candidates_evaluated);
    F3DGR_MERGE_TRUNK_COUNT(sparse_candidates_exact_feasible);
    F3DGR_MERGE_TRUNK_COUNT(sparse_candidates_strict_improving);
    F3DGR_MERGE_TRUNK_COUNT(sparse_candidates_working_admissible);
    F3DGR_MERGE_TRUNK_COUNT(sparse_candidates_accepted);
    F3DGR_MERGE_TRUNK_COUNT(sparse_unreachable_assignments);
    F3DGR_MERGE_TRUNK_COUNT(sparse_generated_cycle_rejects);
    F3DGR_MERGE_TRUNK_COUNT(sparse_generated_disconnected_rejects);
    F3DGR_MERGE_TRUNK_COUNT(sparse_hot_baseline_cache_hits);
    F3DGR_MERGE_TRUNK_COUNT(sparse_hot_baseline_cache_misses);
    F3DGR_MERGE_TRUNK_COUNT(sparse_full_planar_units_scanned);
    F3DGR_MERGE_TRUNK_COUNT(sparse_old_image_planar_units_recomputed);
    F3DGR_MERGE_TRUNK_COUNT(sparse_residual_components);
    F3DGR_MERGE_TRUNK_COUNT(sparse_residual_boundary_points);
    F3DGR_MERGE_TRUNK_COUNT(sparse_event_graph_vertices_total);
    F3DGR_MERGE_TRUNK_COUNT(sparse_event_graph_edges_total);
    F3DGR_MERGE_TRUNK_COUNT(sparse_dijkstra_roots);
    F3DGR_MERGE_TRUNK_COUNT(sparse_dijkstra_searches);
    F3DGR_MERGE_TRUNK_COUNT(sparse_dijkstra_visited_states);
    F3DGR_MERGE_TRUNK_COUNT(proposals_materialized);
    F3DGR_MERGE_TRUNK_COUNT(proposal_resume_attempts);
    F3DGR_MERGE_TRUNK_COUNT(proposals_evaluated);
    F3DGR_MERGE_TRUNK_COUNT(proposals_acknowledged);
    F3DGR_MERGE_TRUNK_COUNT(proposal_deadline_deferred);
    F3DGR_MERGE_TRUNK_COUNT(scaffold_placements_materialized);
    F3DGR_MERGE_TRUNK_COUNT(multi_scaffold_proposals);
    for (std::size_t reason = 0;
         reason < total.regeneration_capture_failure_by_reason.size();
         ++reason) {
        ok = add(total.regeneration_capture_failure_by_reason[reason],
                 epoch.regeneration_capture_failure_by_reason[reason]) && ok;
        ok = add(total.regeneration_mark_failure_by_reason[reason],
                 epoch.regeneration_mark_failure_by_reason[reason]) && ok;
    }
    for (std::size_t family = 0;
         family < total.proposal_family_materialized.size(); ++family) {
        ok = add(total.proposal_family_materialized[family],
                 epoch.proposal_family_materialized[family]) && ok;
        ok = add(total.proposal_family_evaluated[family],
                 epoch.proposal_family_evaluated[family]) && ok;
        ok = add(total.proposal_family_seed_rejects[family],
                 epoch.proposal_family_seed_rejects[family]) && ok;
        ok = add(total.proposal_family_dp_rejects[family],
                 epoch.proposal_family_dp_rejects[family]) && ok;
        ok = add(total.proposal_family_topology_rejects[family],
                 epoch.proposal_family_topology_rejects[family]) && ok;
        ok = add(total.proposal_family_exact_rejects[family],
                 epoch.proposal_family_exact_rejects[family]) && ok;
        ok = add(total.proposal_family_working_rejects[family],
                 epoch.proposal_family_working_rejects[family]) && ok;
    }
    F3DGR_MERGE_TRUNK_COUNT(shifted_candidates_evaluated);
    F3DGR_MERGE_TRUNK_COUNT(shifted_candidates_exact_feasible);
    F3DGR_MERGE_TRUNK_COUNT(shifted_candidates_working_admissible);
    F3DGR_MERGE_TRUNK_COUNT(shifted_candidates_accepted);
    F3DGR_MERGE_TRUNK_COUNT(multi_scaffold_candidates_evaluated);
    F3DGR_MERGE_TRUNK_COUNT(multi_scaffold_candidates_exact_feasible);
    F3DGR_MERGE_TRUNK_COUNT(
        multi_scaffold_candidates_working_admissible);
    F3DGR_MERGE_TRUNK_COUNT(multi_scaffold_candidates_accepted);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_candidates_materialized);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_candidates_evaluated);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_candidates_dp_feasible);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_candidates_exact_feasible);
    F3DGR_MERGE_TRUNK_COUNT(
        residual_dag_candidates_working_admissible);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_candidates_accepted);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_evidence_edges);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_breakpoints);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_selected_detour_edges);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_multi_selected_dp);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_multi_exact_feasible);
    F3DGR_MERGE_TRUNK_COUNT(
        residual_dag_multi_working_admissible);
    F3DGR_MERGE_TRUNK_COUNT(residual_dag_multi_accepted);
    F3DGR_MERGE_TRUNK_COUNT(hbt_scopes_built);
    F3DGR_MERGE_TRUNK_COUNT(hbt_finite_directed_pairs);
    F3DGR_MERGE_TRUNK_COUNT(hbt_complete_site_pool_scopes);
    F3DGR_MERGE_TRUNK_COUNT(hbt_complete_site_pool_memberships);
    F3DGR_MERGE_TRUNK_COUNT(hbt_services);
    F3DGR_MERGE_TRUNK_COUNT(hbt_peeks);
    F3DGR_MERGE_TRUNK_COUNT(hbt_capacity_rejects);
    F3DGR_MERGE_TRUNK_COUNT(hbt_exact_rejects);
    F3DGR_MERGE_TRUNK_COUNT(hbt_publication_losers);
    F3DGR_MERGE_TRUNK_COUNT(hbt_deadline_defers);
    F3DGR_MERGE_TRUNK_COUNT(hbt_signed_identity_search_passes);
    F3DGR_MERGE_TRUNK_COUNT(hbt_signed_identity_search_mismatches);
    F3DGR_MERGE_TRUNK_COUNT(hbt_signed_identity_revalidation_passes);
    F3DGR_MERGE_TRUNK_COUNT(
        hbt_signed_identity_revalidation_mismatches);
    F3DGR_MERGE_TRUNK_COUNT(hbt_whole_tree_closure_checks);
    F3DGR_MERGE_TRUNK_COUNT(hbt_whole_tree_closure_passes);
    for (std::size_t error = 0;
         error < total.hbt_whole_tree_closure_failures.size(); ++error) {
        ok = add(total.hbt_whole_tree_closure_failures[error],
                 epoch.hbt_whole_tree_closure_failures[error]) && ok;
    }
    F3DGR_MERGE_TRUNK_COUNT(hbt_committed);
    for (std::size_t flow = 0;
         flow < total.hbt_evaluated_by_flow.size(); ++flow) {
        ok = add(total.hbt_evaluated_by_flow[flow],
                 epoch.hbt_evaluated_by_flow[flow]) && ok;
        ok = add(total.hbt_incumbent_by_flow[flow],
                 epoch.hbt_incumbent_by_flow[flow]) && ok;
        ok = add(total.hbt_committed_by_flow[flow],
                 epoch.hbt_committed_by_flow[flow]) && ok;
    }
    F3DGR_MERGE_TRUNK_COUNT(semantic_route_unique_evaluations);
    F3DGR_MERGE_TRUNK_COUNT(semantic_route_duplicates);
    F3DGR_MERGE_TRUNK_COUNT(semantic_representative_updates);
    F3DGR_MERGE_TRUNK_COUNT(incomplete_net_searches);
    F3DGR_MERGE_TRUNK_COUNT(pending_domain_refreshes);
    F3DGR_MERGE_TRUNK_COUNT(pending_revision_refreshes);
    F3DGR_MERGE_TRUNK_COUNT(partial_proposals_discarded);
    F3DGR_MERGE_TRUNK_COUNT(interrupted_nets_restored);
    F3DGR_MERGE_TRUNK_COUNT(deadline_prefix_commits);
    F3DGR_MERGE_TRUNK_COUNT(frontier_nets_started);
    F3DGR_MERGE_TRUNK_COUNT(frontier_nets_served);
    F3DGR_MERGE_TRUNK_COUNT(frontier_requeues);
    F3DGR_MERGE_TRUNK_COUNT(frontier_retired);
    F3DGR_MERGE_TRUNK_COUNT(frontier_incumbent_nets);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_attempts);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_precheck_skipped);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_rejected);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_deadline_interrupted);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_fatal_aborted);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_deadline_deferred);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_fatal_unprocessed);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_stale);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_accepted);
    F3DGR_MERGE_TRUNK_COUNT(lazy_revalidation_rolled_back);
    F3DGR_MERGE_TRUNK_COUNT(frontier_service_units);
    F3DGR_MERGE_TRUNK_COUNT(frontier_saturated_updates);
    F3DGR_MERGE_TRUNK_COUNT(dp_feasible);
    F3DGR_MERGE_TRUNK_COUNT(exact_feasible);
    F3DGR_MERGE_TRUNK_COUNT(strict_improving_candidates);
    F3DGR_MERGE_TRUNK_COUNT(
        negotiated_plateau_history_relief_candidates);
    F3DGR_MERGE_TRUNK_COUNT(
        negotiated_worsening_history_relief_candidates);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_working_strict_candidates);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_working_plateau_candidates);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_working_bridge_candidates);
    F3DGR_MERGE_TRUNK_COUNT(physical_access_candidates_evaluated);
    F3DGR_MERGE_TRUNK_COUNT(physical_access_candidate_invalid);
    F3DGR_MERGE_TRUNK_COUNT(physical_access_candidate_rejected);
    F3DGR_MERGE_TRUNK_COUNT(physical_access_candidate_improved);
    F3DGR_MERGE_TRUNK_COUNT(physical_access_checkpoint_rejected);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_working_strict_commits);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_working_plateau_commits);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_working_bridge_commits);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_checkpoint_new_best);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_checkpoint_current_only);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_best_restore_attempts);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_best_restore_successes);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_best_restore_mismatches);
    F3DGR_MERGE_TRUNK_COUNT(negotiated_corridor_ledger_rebuilds);
    F3DGR_MERGE_TRUNK_COUNT(accepted);
    F3DGR_MERGE_TRUNK_COUNT(reject_tree);
    F3DGR_MERGE_TRUNK_COUNT(reject_seed);
    F3DGR_MERGE_TRUNK_COUNT(reject_dp);
    F3DGR_MERGE_TRUNK_COUNT(reject_capacity);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_attempts);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_successes);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_failures);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_cancelled);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_removed_unit_edges);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_post_gate_failures);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_multi_cycle_rejects);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_exact_tree_trials);
    F3DGR_MERGE_TRUNK_COUNT(cycle_normalization_exact_tree_feasible);
    F3DGR_MERGE_TRUNK_COUNT(reject_canonical);
    F3DGR_MERGE_TRUNK_COUNT(reject_exact);
    F3DGR_MERGE_TRUNK_COUNT(reject_no_improvement);
    F3DGR_MERGE_TRUNK_COUNT(authoritative_rebuild_checks);
    F3DGR_MERGE_TRUNK_COUNT(authoritative_rebuild_mismatches);
    F3DGR_MERGE_TRUNK_COUNT(rollback_rebuild_checks);
    F3DGR_MERGE_TRUNK_COUNT(rollback_rebuild_mismatches);
#undef F3DGR_MERGE_TRUNK_COUNT
    total.max_scaffold_cardinality_served = std::max(
        total.max_scaffold_cardinality_served,
        epoch.max_scaffold_cardinality_served);
    total.sparse_event_graph_vertices_max = std::max(
        total.sparse_event_graph_vertices_max,
        epoch.sparse_event_graph_vertices_max);
    total.sparse_event_graph_edges_max = std::max(
        total.sparse_event_graph_edges_max,
        epoch.sparse_event_graph_edges_max);

    ok = add(total.connectivity_rejects.original_net_route,
             epoch.connectivity_rejects.original_net_route) && ok;
    ok = add(total.connectivity_rejects.contest_hbt_contract,
             epoch.connectivity_rejects.contest_hbt_contract) && ok;
    ok = add(total.connectivity_rejects.candidate_pair_decode,
             epoch.connectivity_rejects.candidate_pair_decode) && ok;
    for (std::size_t index = 0;
         index < total.connectivity_rejects.after_logical_tree.size();
         ++index) {
        ok = add(total.connectivity_rejects.after_logical_tree[index],
                 epoch.connectivity_rejects.after_logical_tree[index]) && ok;
    }
    total.connectivity_rejects.saturated =
        total.connectivity_rejects.saturated ||
        epoch.connectivity_rejects.saturated;

    total.accepted_total_overflow_delta +=
        epoch.accepted_total_overflow_delta;
    total.accepted_wirelength_delta += epoch.accepted_wirelength_delta;
    total.accepted_quadratic_congestion_delta +=
        epoch.accepted_quadratic_congestion_delta;
    total.accepted_via_landing_shadow_delta +=
        epoch.accepted_via_landing_shadow_delta;
    total.accepted_via_demand_delta +=
        epoch.accepted_via_demand_delta;
    total.worklist_total_exact_ripup_relief +=
        epoch.worklist_total_exact_ripup_relief;
    if (!std::isfinite(total.accepted_total_overflow_delta) ||
        !std::isfinite(total.accepted_wirelength_delta) ||
        !std::isfinite(total.accepted_quadratic_congestion_delta) ||
        !std::isfinite(total.accepted_via_landing_shadow_delta) ||
        !std::isfinite(total.accepted_via_demand_delta) ||
        !std::isfinite(total.worklist_total_exact_ripup_relief)) {
        total.initial_state_invalid = true;
        ok = false;
    }
    if (!ok) {
        total.telemetry_saturated = true;
        total.initial_state_invalid = true;
    }
    return ok;
}

#endif  // F3DGR_REPORTING_PHYSICAL_TRUNK_TELEMETRY_PART

#if defined(F3DGR_REPORTING_RUNTIME_PART)
#ifndef F3DGR_REPORTING_RUNTIME_EMITTED
#define F3DGR_REPORTING_RUNTIME_EMITTED
#include <cstdlib>

namespace graph {

static inline void print_stage_commit_contract_manifest(
    f3dgr::CandidateStage stage) {
    const f3dgr::RoutingStageCommitContract &contract =
        f3dgr::routingStageCommitContract(stage);
    printf("    [cost-manifest] stage=%s contract=%s public_stage=%s hard_commit_owners=%s primary_commit_owner=%s bounded_secondary_commit_owners=%s opt_in_commit_owners=%s ranking_only_signals=%s search_distance_commit_owner=%d ordinary_via_soft_commit_owner=%d hbt_local_proxy_commit_owner=%d max_gcell_default_commit_owner=%d\n",
           contract.manifest_stage_name,
           f3dgr::costEvaluationContractName(contract.contract),
           contract.public_stage_name,
           contract.hard_commit_owners,
           contract.primary_commit_owner,
           contract.bounded_secondary_commit_owners,
           contract.opt_in_commit_owners,
           contract.ranking_only_signals,
           contract.search_distance_can_own_commit ? 1 : 0,
           contract.ordinary_via_soft_proxy_can_own_commit ? 1 : 0,
           contract.hbt_local_proxy_can_own_commit ? 1 : 0,
           contract.max_gcell_default_can_own_commit ? 1 : 0);
}

void print_cost_model_manifest(
    const f3dgr::RoutingStopPolicy &routing_stop_policy) {
    if (!LOG) return;
    const bool ca_rsmt_restore_wl_guard =
        std::getenv("MYGR_CA_RSMT_RESTORE_5PCT_WL_GUARD") != nullptr;
    const bool init_shadow_overlay =
        std::getenv(
            "MYGR_ENABLE_INITIAL_MATERIALIZATION_SHADOW_OVERLAY_SCORE") !=
        nullptr;
    const bool init_overtarget_detour =
        std::getenv(
            "MYGR_ENABLE_INITIAL_MATERIALIZATION_OVERTARGET_DETOUR") !=
        nullptr;
    const bool init_overtarget_detour_audit =
        std::getenv(
            "MYGR_AUDIT_INITIAL_MATERIALIZATION_OVERTARGET_DETOUR") !=
        nullptr;
    printf("    [cost-manifest] stage=ca_rsmt contract=SearchGuidance formula=ca_rsmt_projected_min_beta_one_plus_alpha_u2 enabled=%d alpha=%.6g beta=%.6g tau=%.6g enhanced_aggregate_direction_layer_default=0 raw_5pct_wirelength_hard_guard=%d restore_guard_env=MYGR_CA_RSMT_RESTORE_5PCT_WL_GUARD\n",
           ENABLE_CONGESTION_AWARE_RSMT ? 1 : 0,
           CONGESTION_AWARE_RSMT_ALPHA,
           CONGESTION_AWARE_RSMT_MAX_SCALE,
           CONGESTION_AWARE_RSMT_TAU,
           ca_rsmt_restore_wl_guard ? 1 : 0);
    printf("    [cost-manifest] metric=max_gcell role=auxiliary_by_default resource_key=die_direction_x_y bounded_secondary_commit_owner=1 priority_mode=%d stop_gate=%d stop_progress=%d target_percent=%.6g stage3_max_gcell_rrr_rounds=%d\n",
           P1_MAX_GCELL_PRIORITY_MODE ? 1 : 0,
           routing_stop_policy.enable_max_gcell_target_gate ? 1 : 0,
           routing_stop_policy.enable_max_gcell_progress_for_stop ? 1 : 0,
           routing_stop_policy.target_max_gcell_percent,
           STAGE3_MAX_GCELL_RRR_ROUNDS);
    printf("    [cost-manifest] metric=ordinary_via role=typed_soft_proxy capacity_model=adjacent_gcell_track_proxy capacity_is_lef_cut_capacity=0 hard_guard_default=0 shadow=stack_endpoints_plus_fixed_interior_track interior_track_fraction=0.5 drt_proxy=unavailable_until_correlation unit_count=ordinary_via_unit search_scales=(wire=%.6g,via=%.6g,hbt=%.6g)\n",
           ROUTING_WIRE_COST_SCALE,
           ROUTING_VIA_COST_SCALE,
           ROUTING_HBT_COST_SCALE);
    printf("    [cost-manifest] adaptive_schedule contract=RoundCheckpoint phase_rule=gross_overflow_if_total_or_zero_capacity_overflow_positive congestion_scale=1_plus_low_gain_streak_in_gross_overflow post_overflow_scale=1 gross_overflow_acceptance_owners=(total_overflow=1,ACE=1,max_gcell_bounded=1,stage_cost=0,history=0,via_soft_hard_guard=0) post_overflow_quality_owners=(stage_cost=1,history=1) timing_owner=0\n");
    printf("    [cost-manifest] frozen_layer_assignment ranking=exact_tof_then_regularized_cost via_span_cost_scale=%.6g wire_energy_weight=1 access_energy_weight=1 via_landing_weight=1 raw_via_span_units=unchanged\n",
           f3dgr::initial_route::frozenLayerAssignmentViaSpanCostScale);
    printf("    [cost-manifest] stage=initial_materialization contract=SearchGuidance layer_candidates=complete_same_die_direction_set ranking=official_incremental_tof_first_then_resource_cost score=score_path_breakdown shadow_overlay_score_opt_in=%d experimental_score=score_path_shadow_overlay_breakdown overtarget_detour_competition=%d overtarget_detour_audit=%d enable_shadow_overlay_env=MYGR_ENABLE_INITIAL_MATERIALIZATION_SHADOW_OVERLAY_SCORE enable_overtarget_detour_env=MYGR_ENABLE_INITIAL_MATERIALIZATION_OVERTARGET_DETOUR audit_overtarget_detour_env=MYGR_AUDIT_INITIAL_MATERIALIZATION_OVERTARGET_DETOUR bottleneck_per_ratio=1e6 bottleneck_per_percent=10000 over_target_per_ratio=2500 over_edge_per_ratio=2500 average_ratio_weight=250 touched_edge_weight=0.01 fixed_wire_hop=%.6g fixed_via_layer=%.6g zero_via_proxy_layer=%.6g exchange_rate=(one_percent_bottleneck_wire_hops=%.6g,fixed_via_wire_hops=%.6g,zero_via_proxy_wire_hops=%.6g) component_log=pressure_total,wire_bottleneck,wire_bg,wire_marg,via_bottleneck,via_bg,via_marg,over_target,over_edge,fixed_via,fixed_wire\n",
           init_shadow_overlay ? 1 : 0,
           init_overtarget_detour ? 1 : 0,
           init_overtarget_detour_audit ? 1 : 0,
           rsmt_wire_hop_penalty_cpu(),
           rsmt_via_access_penalty_cpu(),
           kRsmtViaZeroProxyPenaltyCpu,
           10000.0 / rsmt_wire_hop_penalty_cpu(),
           rsmt_via_access_penalty_cpu() / rsmt_wire_hop_penalty_cpu(),
           kRsmtViaZeroProxyPenaltyCpu / rsmt_wire_hop_penalty_cpu());
    printf("    [cost-manifest] metric=hbt hard_site_legality=1 global_score=official_excess_hinge hbt_free_threshold=0.3_global_capacity budget_target_util=%.6g pattern_hbt_soft_slack=%.6g maze_hbt_soft_slack=%.6g below_threshold_raw_count_penalty=0 standalone_reward=0 opportunity_components=access_wire,ordinary_via_shadow,ordinary_via_soft,site_scarcity,timing,drt\n",
           (double)HBT_BUDGET_TARGET_UTIL,
           FULL_PATTERN_HBT_COST_SLACK,
           EXPANDED_SOURCE_MAZE_HBT_COST_SLACK);
    print_stage_commit_contract_manifest(
        f3dgr::CandidateStage::PhysicalPattern);
    print_stage_commit_contract_manifest(f3dgr::CandidateStage::Maze);
    printf("    [cost-manifest] stage=physical_pattern ranking=RoutingCandidateRankingMode::PhysicalMazeTofFirst contract=ReplacementAcceptance order=total_overflow,ACE,backend_congestion_potential,hbt_official_excess,ordinary_via_proxy,hbt_local_proxy,progress,max_gcell,overflow_percent,history exchange_rate=(tof_unit=1_grt_overflow,ace_unit=1_soft_ace_proxy,backend_congestion_potential_unit=1_soft_potential_tiebreak_when_post_overflow,hbt_official_unit=1_hbt_over_30pct,ordinary_via_proxy_unit=1_soft_potential_ranking_audit_only,hbt_local_proxy_unit=1_soft_potential_ranking_audit_only,max_gcell_tiebreak=1e-6_quantized) adaptive_owner_gate=gross_overflow_disables_stage_cost_history_via_soft_guard component_audit=cost-audit-components wirelength_authoritative=optional_unavailable_if_not_supplied timing_owner=0\n");
    printf("    [cost-manifest] stage=maze ranking=RoutingCandidateRankingMode::PhysicalMazeTofFirst contract=ReplacementAcceptance order=total_overflow,ACE,physical_wirelength_or_backend_congestion_potential,hbt_official_excess,ordinary_via_proxy,hbt_local_proxy,progress,max_gcell,overflow_percent,history exchange_rate=(tof_unit=1_grt_overflow,ace_unit=1_soft_ace_proxy,wirelength_unit=1_dbu_when_available_post_overflow_tiebreak,backend_congestion_potential_unit=1_soft_potential_post_overflow_tiebreak,hbt_official_unit=1_hbt_over_30pct,ordinary_via_proxy_unit=1_soft_potential_ranking_audit_only,hbt_local_proxy_unit=1_soft_potential_ranking_audit_only,max_gcell_tiebreak=1e-6_quantized) adaptive_owner_gate=gross_overflow_disables_stage_cost_history_via_soft_guard component_audit=cost-audit-components wirelength_authoritative=optional_unavailable_if_not_supplied timing_owner=0\n");
    printf("    [cost-exchange-rate] stage=physical_pattern canonical_units=(total_overflow=grt_overflow_unit,ACE=soft_ace_proxy,stage_cost=soft_congestion_potential,HBT_official=hbt_units_above_30pct,ordinary_via=soft_proxy_audit_only,local_HBT=soft_proxy_audit_only) owner_in_gross_overflow=(total_overflow=1,ACE=1,stage_cost=0,history=0,ordinary_via=0,local_HBT=0)\n");
    printf("    [cost-exchange-rate] stage=maze canonical_units=(total_overflow=grt_overflow_unit,ACE=soft_ace_proxy,wirelength=dbu_when_available,backend_congestion=soft_congestion_potential,HBT_official=hbt_units_above_30pct,ordinary_via=soft_proxy_audit_only,local_HBT=soft_proxy_audit_only) owner_in_gross_overflow=(total_overflow=1,ACE=1,wirelength=0,backend_congestion=0,history=0,ordinary_via=0,local_HBT=0)\n");
    printf("    [cost-manifest] metric=history role=negotiated_congestion legacy_paths=(enabled=%d,full_pattern_additive_weight=%.6g,maze_additive_weight=%.6g,hbt_history_bias=stage3_site_history) overflow_trunk_dag=(activation=router_selection,epoch0=positive_residual_fraction_bootstrap,update=positive_residual_fraction_after_publication,handoff=applied_update_requires_entered_residual_epoch,objective_order=authoritative_tof_then_reduced_cost_fallback,typed_history_blocks=wire_then_access_then_via,aggregate_reduced_cost_for_plateau_or_bridge_admission,quadratic_congestion,physical_wirelength,ordinary_via_landing_shadow,ordinary_via_demand,physical_access=touched_cell_marginal_soft_telemetry,history_exchange_rate=none,history_commit_owner=plateau_or_bridge_only)\n",
           NEGOTIATED_CONGESTION_ENABLED ? 1 : 0,
           (double)FULL_STACK_PATTERN_HISTORY_WEIGHT,
           (double)EXPANDED_SOURCE_MAZE_HISTORY_WEIGHT);
    printf("    [cost-manifest] scheduling route_completion=natural pala_completion=initial_rrr_refinement transaction_nets=%d maze_completion=complete_configured_rounds stage3_rounds=%d maze_rounds_env=MYGR_STAGE3_MAZE_RRR_ROUNDS maze_candidates=%d maze_trials=%d maze_accepts=%d diagnostic_route_deadline_enabled=%d diagnostic_stage3_budget_sec=%.6g\n",
           PHYSICAL_PATTERN_TRANSACTION_NETS,
           EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS,
           EXPANDED_SOURCE_MAZE_MAX_CANDIDATES,
           EXPANDED_SOURCE_MAZE_MAX_TRIALS,
           EXPANDED_SOURCE_MAZE_MAX_ACCEPTS,
           route_deadline_enabled() ? 1 : 0,
           STAGE3_TIME_BUDGET_SEC);
    fflush(stdout);
}

HBTResourceSummary summarize_hbt_resources() {
    HBTResourceSummary s;
    if (!three_d_enabled || three_d_hbt_edge_legal == nullptr ||
        three_d_hbt_edge_capacity == nullptr || three_d_hbt_edge_demand == nullptr)
        return s;
    hostSynchronize();
    for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
        double cap = (double)three_d_hbt_edge_capacity[idx];
        double dem = (double)three_d_hbt_edge_demand[idx];
        double res = hbt_pending_reservation_cpu(idx);
        double used = hbt_effective_usage_cpu(idx, dem);
        if (!three_d_hbt_edge_legal[idx]) {
            if (used > 0.0) {
                s.illegal_edges++;
                if (three_d_hbt_resource_phase ==
                    (int)f3dgr::HbtResourcePhase::Physical)
                    s.illegal_demand += used;
                else
                    s.illegal_reserved += used;
            }
            continue;
        }
        GridCoord gc = IDX_decode(idx);
        s.legal_edges++;
        s.total_capacity += cap;
        s.total_demand += used;
        s.total_reserved += res;
        double pct = cap > 0.001 ? 100.0 * used / cap : (used > 0.0 ? std::numeric_limits<double>::infinity() : 0.0);
        if (pct > s.worst_percent) {
            s.worst_percent = pct;
            s.worst_l = gc.l;
            s.worst_x = gc.x;
            s.worst_y = gc.y;
        }
        if (used > cap) {
            double ov = used - cap;
            s.overfull_edges++;
            s.total_overflow += ov;
            if (ov > s.max_overflow) {
                s.max_overflow = ov;
                s.max_overflow_capacity_percent =
                    cap > 0.001 ? 100.0 * ov / cap : std::numeric_limits<double>::infinity();
            }
            if (cap > 0.001) {
                s.overfull_demand += used;
                s.overfull_capacity += cap;
                s.linear_excess += ov;
            } else {
                s.zero_capacity_overflow += ov;
            }
        }
    }
    if (s.overfull_capacity > 0.0)
        s.overfull_demand_capacity_percent = 100.0 * s.overfull_demand / s.overfull_capacity;
    if (s.total_capacity > 0.0)
        s.total_demand_capacity_percent = 100.0 * s.total_demand / s.total_capacity;
    if (s.total_capacity > 0.0)
        s.total_overflow_capacity_percent = 100.0 * s.total_overflow / s.total_capacity;
    return s;
}

// Raw ordinary-via resource telemetry.  This is deliberately not a production
// objective: the capacity is not LEF cut capacity; it is an adjacent-GCell
// soft capacity proxy, so it must be logged and correlated with TritonRoute
// Cut/Short violations before it can own an acceptance verdict.
OrdinaryViaResourceSummary summarize_ordinary_via_resources() {
    OrdinaryViaResourceSummary s;
    if (!three_d_enabled || three_d_via_edge_demand == nullptr ||
        three_d_via_edge_capacity == nullptr || TOTAL_GRID_SIZE <= 0)
        return s;

    static vector<float> via_demand_cpu;
    static vector<float> via_capacity_cpu;
    static vector<double> positive_capacity_utilization;
    if ((int)via_demand_cpu.size() != TOTAL_GRID_SIZE) {
        via_demand_cpu.assign(TOTAL_GRID_SIZE, 0.0f);
        via_capacity_cpu.assign(TOTAL_GRID_SIZE, 0.0f);
    }
    positive_capacity_utilization.clear();
    positive_capacity_utilization.reserve(TOTAL_GRID_SIZE);

    hostSynchronize();
    hostCopy(via_demand_cpu.data(), three_d_via_edge_demand,
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(via_capacity_cpu.data(), three_d_via_edge_capacity,
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_RUNTIME_TO_HOST);

    for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
        const double cap = max(0.0, (double)via_capacity_cpu[idx]);
        const double dem = max(0.0, (double)via_demand_cpu[idx]);
        if (dem <= 1e-9 && cap <= 0.001) continue;
        const OrdinaryViaResourceCostCpu cost =
            ordinary_via_resource_cost_breakdown_cpu(
                idx, dem, via_capacity_cpu);
        s.soft_linear_cost += cost.linear;
        s.soft_near_full_cost += cost.near_full;
        s.soft_overflow_cost += cost.overflow;
        s.soft_zero_proxy_cost += cost.zero_proxy;
        s.soft_total_cost += cost.total();
        s.total_units += dem;
        if (dem > 1e-9) s.active_sites++;
        if (cap <= 0.001) {
            if (dem > 1e-9) {
                s.zero_capacity_active_sites++;
                s.zero_capacity_units += dem;
            }
            continue;
        }

        s.capacity_sites++;
        s.total_capacity += cap;
        const double util = dem / cap;
        positive_capacity_utilization.push_back(util);
        if (dem > cap + 1e-9) {
            s.overfull_sites++;
            s.total_overflow += dem - cap;
        }
        if (100.0 * util > s.max_utilization_percent) {
            GridCoord gc = IDX_decode(idx);
            s.max_utilization_percent = 100.0 * util;
            s.worst_l = gc.l;
            s.worst_x = gc.x;
            s.worst_y = gc.y;
        }
    }

    if (!positive_capacity_utilization.empty()) {
        auto top_count = [&] (double top_percent) -> int {
            const double fraction = max(0.0001, min(1.0, top_percent / 100.0));
            const int k = max(1, (int)ceil(
                (double)positive_capacity_utilization.size() * fraction));
            return min(k, (int)positive_capacity_utilization.size());
        };
        const int k1 = top_count(1.0);
        const int k2 = top_count(2.0);
        const int k5 = top_count(5.0);
        auto better = [] (double a, double b) { return a > b; };
        if (k5 < (int)positive_capacity_utilization.size())
            nth_element(positive_capacity_utilization.begin(),
                        positive_capacity_utilization.begin() + k5,
                        positive_capacity_utilization.end(), better);
        if (k2 < k5)
            nth_element(positive_capacity_utilization.begin(),
                        positive_capacity_utilization.begin() + k2,
                        positive_capacity_utilization.begin() + k5, better);
        if (k1 < k2)
            nth_element(positive_capacity_utilization.begin(),
                        positive_capacity_utilization.begin() + k1,
                        positive_capacity_utilization.begin() + k2, better);
        auto ace_percent = [&] (int k, int &site_count) -> double {
            double sum = 0.0;
            for (int i = 0; i < k; ++i)
                sum += positive_capacity_utilization[i];
            site_count = k;
            return 100.0 * sum / (double)k;
        };
        s.ace1_utilization_percent = ace_percent(k1, s.ace1_site_count);
        s.ace2_utilization_percent = ace_percent(k2, s.ace2_site_count);
        s.ace5_utilization_percent = ace_percent(k5, s.ace5_site_count);
    }
    return s;
}

RouteCostSummary summarize_route_costs() {
    RouteCostSummary s;
    s.wirelength_dbu = total_wirelength;
    s.wirelength_um = db::def_unit > 0
        ? total_wirelength / (double)db::def_unit : total_wirelength;
    s.via_count = total_via_count;
    s.hbt_count = three_d_enabled ? three_d_hbt_used_count : 0;

    if (!three_d_enabled || !canonical_route_graph_cpu.initialized)
        return s;
    const CanonicalRouteGraphCpu &graph = canonical_route_graph_cpu;
    double ordinary_via_units = 0.0;
    for (const auto &edge : graph.edges) {
        if (!edge.active || !edge.demand_bearing ||
            edge.demand_factor == 0 ||
            edge.p0 < 0 || edge.p1 < 0 ||
            edge.p0 >= TOTAL_GRID_SIZE || edge.p1 >= TOTAL_GRID_SIZE)
            continue;
        s.active_demand_edges++;
        switch (edge.kind) {
        case CanonicalRouteGraphEdgeKindCpu::Wire:
            s.wire_edges++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::Via: {
            s.via_edges++;
            GridCoord c0 = IDX_decode(edge.p0);
            GridCoord c1 = IDX_decode(edge.p1);
            ordinary_via_units +=
                (double)abs(c0.l - c1.l) * (double)edge.demand_factor;
            break;
        }
        case CanonicalRouteGraphEdgeKindCpu::Hbt:
            s.hbt_edges++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::PinAccessStub:
        default:
            break;
        }
    }
    s.ordinary_via_count = (int)llround(ordinary_via_units);
    return s;
}

// capacity_override (report-only callers): full-grid capacity used instead of the runtime array, same formulas (MYGR_PIN_SOFTCAP hard-cap overflow).
RoutingOverflowSummary summarize_routing_overflow(const float *capacity_override = nullptr) {
    RoutingOverflowSummary s;
    static vector<float> demand_cpu;
    static vector<float> capacity_cpu;
    int n = TOTAL_GRID_SIZE;
    if ((int)demand_cpu.size() != n) {
        demand_cpu.assign(n, 0.0f);
        capacity_cpu.assign(n, 0.0f);
    }
    hostSynchronize();
    hostCopy(demand_cpu.data(), demand, sizeof(float) * (size_t)n, HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(capacity_cpu.data(), capacity, sizeof(float) * (size_t)n, HOST_COPY_RUNTIME_TO_HOST);
    if (capacity_override != nullptr)
        std::copy(capacity_override, capacity_override + n, capacity_cpu.begin());

    int die_count = 1;
    if (three_d_enabled && three_d_layer_to_die != nullptr) {
        int max_die = -1;
        for (int l = 0; l < L; ++l)
            max_die = max(max_die, three_d_layer_to_die[l]);
        die_count = max(1, max_die + 1);
    }
    s.per_die_overflow.assign(
        static_cast<size_t>(die_count),
        f3dgr::RoutingOfficialOverflowTerms{});
    s.per_die_overflow_valid = true;

    static vector<HotspotCongestionEdge> hotspot_edges;
    hotspot_edges.clear();
    auto insert_top_edge = [&] (const HotspotCongestionEdge &edge) {
        int pos = s.top_gcell_congestion_edge_count;
        if (pos < (int)s.top_gcell_congestion_edges.size()) {
            s.top_gcell_congestion_edges[pos] = edge;
            s.top_gcell_congestion_edge_count++;
        } else if (edge.ratio <= s.top_gcell_congestion_edges.back().ratio) {
            return;
        } else {
            pos = (int)s.top_gcell_congestion_edges.size() - 1;
            s.top_gcell_congestion_edges[pos] = edge;
        }
        while (pos > 0 &&
               s.top_gcell_congestion_edges[pos].ratio >
               s.top_gcell_congestion_edges[pos - 1].ratio) {
            swap(s.top_gcell_congestion_edges[pos],
                 s.top_gcell_congestion_edges[pos - 1]);
            pos--;
        }
    };
    for (int idx = 0; idx < n; ++idx) {
        GridCoord gc = IDX_decode(idx);
        int dir = (gc.l & 1) ^ DIR;
        bool routable = (dir == 0 && gc.x + 1 < layer_X[gc.l]) ||
                        (dir == 1 && gc.y + 1 < layer_Y[gc.l]);
        if (!routable) continue;
        s.routable_edge_count++;
        double cap = (double)capacity_cpu[idx];
        double dem = (double)demand_cpu[idx];
        int die = 0;
        if (three_d_enabled && three_d_layer_to_die != nullptr &&
            gc.l >= 0 && gc.l < L)
            die = three_d_layer_to_die[gc.l];
        f3dgr::RoutingOfficialOverflowTerms edge_terms;
        if (die < 0 || die >= die_count ||
            !f3dgr::computeRoutingOfficialOverflowTerms(
                dem, cap, edge_terms)) {
            s.per_die_overflow_valid = false;
            continue;
        } else {
            auto &die_terms = s.per_die_overflow[static_cast<size_t>(die)];
            die_terms.positive_capacity_excess +=
                edge_terms.positive_capacity_excess;
            die_terms.zero_capacity_excess +=
                edge_terms.zero_capacity_excess;
            s.per_die_overflow_global.positive_capacity_excess +=
                edge_terms.positive_capacity_excess;
            s.per_die_overflow_global.zero_capacity_excess +=
                edge_terms.zero_capacity_excess;
        }
        if (cap > 0.001) {
            double ratio = dem / cap;
            s.total_capacity += cap;
            s.positive_capacity_edge_count++;
            hotspot_edges.push_back({ratio, gc.l, gc.x, gc.y, dem, cap,
                                     ratio, 0.0, 0.0, -1, -1, 0.0,
                                     0.0});
        }
        const double ov = edge_terms.total();
        if (ov <= 0.0) continue;
        s.overfull_edge_count++;
        s.total_overflow += ov;
        if (edge_terms.positive_capacity_excess > 0.0) {
            s.positive_capacity_total_overflow +=
                edge_terms.positive_capacity_excess;
            s.positive_capacity_max_overflow =
                max(s.positive_capacity_max_overflow,
                    edge_terms.positive_capacity_excess);
        } else {
            s.zero_capacity_overflow += edge_terms.zero_capacity_excess;
            s.zero_capacity_max_overflow =
                max(s.zero_capacity_max_overflow,
                    edge_terms.zero_capacity_excess);
            s.zero_capacity_overflow_edge_count++;
        }
        if (ov > s.max_overflow) {
            s.max_overflow = ov;
            s.max_overflow_edge_layer = gc.l;
            s.max_overflow_edge_x = gc.x;
            s.max_overflow_edge_y = gc.y;
        }
    }

    if (!hotspot_edges.empty()) {
        auto top_count = [&] (double top_percent) -> int {
            double fraction = max(0.0001, min(1.0, top_percent / 100.0));
            int k = max(1, (int)ceil((double)hotspot_edges.size() * fraction));
            return min(k, (int)hotspot_edges.size());
        };
        auto better_ratio = [] (const HotspotCongestionEdge &a,
                                const HotspotCongestionEdge &b) {
            return a.ratio > b.ratio;
        };
        int k1 = top_count(1.0);
        int k2 = top_count(2.0);
        int k5 = top_count(5.0);
        if (k5 < (int)hotspot_edges.size())
            nth_element(hotspot_edges.begin(), hotspot_edges.begin() + k5,
                        hotspot_edges.end(), better_ratio);
        if (k2 < k5)
            nth_element(hotspot_edges.begin(), hotspot_edges.begin() + k2,
                        hotspot_edges.begin() + k5, better_ratio);
        if (k1 < k2)
            nth_element(hotspot_edges.begin(), hotspot_edges.begin() + k1,
                        hotspot_edges.begin() + k2, better_ratio);
        auto ace_percent = [&] (int k, int &edge_count) -> double {
            double ratio_sum = 0.0;
            for (int i = 0; i < k; ++i) ratio_sum += hotspot_edges[i].ratio;
            edge_count = k;
            return 100.0 * ratio_sum / (double)k;
        };
        s.ace1_congestion_percent = ace_percent(k1, s.ace1_edge_count);
        s.ace2_congestion_percent = ace_percent(k2, s.ace2_edge_count);
            s.ace5_congestion_percent = ace_percent(k5, s.ace5_edge_count);
    }
    double p1_target_ratio =
        max(0.05, min(2.0, P1_MAX_GCELL_TARGET_PERCENT / 100.0));
    MaxGcellCongestionSnapshot max_state =
        compute_max_gcell_congestion_snapshot_cpu(demand_cpu, capacity_cpu,
            (int)s.top_gcell_congestion_edges.size());
    int gcell_y = max(1, max_state.gcell_y);
    int gcell_count = (int)max_state.gcell_capacity.size();
    for (int gidx = 0; gidx < gcell_count; ++gidx) {
        double cap = max_state.gcell_capacity[gidx];
        if (cap <= 0.001) continue;
        double dem = max(0.0, max_state.gcell_demand[gidx]);
        double aggregate_ratio =
            p1_aggregate_gcell_ratio_cpu(max_state, gidx);
        double die_ratio = p1_gcell_max_die_ratio_cpu(max_state, gidx);
        double die_direction_ratio =
            p1_gcell_max_die_direction_ratio_cpu(max_state, gidx);
        double effective_ratio =
            p1_effective_gcell_ratio_cpu(max_state, gidx);
        s.average_gcell_congestion_percent += 100.0 * aggregate_ratio;
        s.positive_capacity_gcell_count++;
        s.aggregate_max_gcell_congestion_percent = max(
            s.aggregate_max_gcell_congestion_percent,
            100.0 * aggregate_ratio);
        s.die_local_max_gcell_congestion_percent = max(
            s.die_local_max_gcell_congestion_percent,
            100.0 * die_ratio);
        s.die_direction_max_gcell_congestion_percent = max(
            s.die_direction_max_gcell_congestion_percent,
            100.0 * die_direction_ratio);
        if (effective_ratio > p1_target_ratio + 1e-9) {
            s.p1_effective_over_target_gcell_count++;
            s.p1_effective_over_target_excess_demand +=
                p1_effective_gcell_excess_demand_cpu(max_state, gidx, p1_target_ratio);
        }
        int x = gidx / gcell_y;
        int y = gidx % gcell_y;
        HotspotCongestionEdge edge{
            die_direction_ratio > 0.0 ? die_direction_ratio : aggregate_ratio,
            -1, x, y, dem, cap, aggregate_ratio, die_ratio,
            die_direction_ratio, -1, -1, 0.0, 0.0};
        if (max_state.die_count > 0 &&
            (!max_state.die_direction_gcell_capacity.empty() ||
             !max_state.die_gcell_capacity.empty())) {
            for (int die = 0; die < max_state.die_count; ++die) {
                if (!max_state.die_direction_gcell_capacity.empty() &&
                    !max_state.die_direction_gcell_demand.empty()) {
                    for (int dir = 0; dir < 2; ++dir) {
                        int dd_gidx = (die * 2 + dir) * gcell_count + gidx;
                        if (dd_gidx < 0 ||
                            dd_gidx >=
                                (int)max_state
                                    .die_direction_gcell_capacity.size() ||
                            dd_gidx >=
                                (int)max_state
                                    .die_direction_gcell_demand.size())
                            continue;
                        double dd_cap =
                            max_state.die_direction_gcell_capacity[dd_gidx];
                        if (dd_cap <= 0.001) continue;
                        double dd_dem = max(
                            0.0,
                            max_state.die_direction_gcell_demand[dd_gidx]);
                        double this_ratio = dd_dem / dd_cap;
                        if (edge.worst_die < 0 ||
                            this_ratio > edge.die_direction_ratio - 1e-12) {
                            edge.worst_die = die;
                            edge.worst_direction = dir;
                            edge.die_demand = dd_dem;
                            edge.die_capacity = dd_cap;
                        }
                    }
                    continue;
                }
                if (!max_state.die_gcell_capacity.empty() &&
                    !max_state.die_gcell_demand.empty()) {
                    int die_gidx = die * gcell_count + gidx;
                    if (die_gidx < 0 ||
                        die_gidx >=
                            (int)max_state.die_gcell_capacity.size() ||
                        die_gidx >=
                            (int)max_state.die_gcell_demand.size())
                        continue;
                    double die_cap = max_state.die_gcell_capacity[die_gidx];
                    if (die_cap <= 0.001) continue;
                    double die_dem =
                        max(0.0, max_state.die_gcell_demand[die_gidx]);
                    double this_die_ratio = die_dem / die_cap;
                    if (edge.worst_die < 0 ||
                        this_die_ratio > edge.die_ratio - 1e-12) {
                        edge.worst_die = die;
                        edge.die_demand = die_dem;
                        edge.die_capacity = die_cap;
                    }
                }
            }
        }
        insert_top_edge(edge);
    }
    s.max_gcell_congestion_percent =
        s.die_direction_max_gcell_congestion_percent > 0.0
            ? s.die_direction_max_gcell_congestion_percent
            : s.aggregate_max_gcell_congestion_percent;
    if (s.positive_capacity_gcell_count > 0)
        s.average_gcell_congestion_percent /= (double)s.positive_capacity_gcell_count;
    double per_die_sum = 0.0;
    for (const auto &terms : s.per_die_overflow)
        per_die_sum += terms.total();
    const double per_die_scale = max(
        1.0, max(fabs(per_die_sum), fabs(s.total_overflow)));
    if (!std::isfinite(per_die_sum) ||
        !std::isfinite(s.per_die_overflow_global.total()) ||
        fabs(per_die_sum - s.per_die_overflow_global.total()) >
            1e-9 * per_die_scale ||
        fabs(s.per_die_overflow_global.total() - s.total_overflow) >
            1e-9 * per_die_scale)
        s.per_die_overflow_valid = false;
    return s;
}

// MYGR_CLIP_PROXY_REPORT=1 (report only, default off): GRT-side proxy of DRT's "unmarked clip" skip (FlexDR.cpp:221), notes/investigate/inv-10261056-03.md item 5.
// 7x7-GCell windows with origin offsets 0/-2/-5 (window i starts at off+7*i, clipped to the grid).  A window is risk0 when no m2-m4 route edge
// (route layers 0..2) inside it has official overflow > 0 AND its pin density (pins per GCell, all nets' preferred pin access cells, any layer)
// is <= MYGR_CLIP_PROXY_PIN_MAX (default 1.0 pins/GCell, an assumption: the note's "cap'" is undefined).  Per-window dump: MYGR_CLIP_PROXY_DUMP (default ./clip_proxy.tsv).
void report_clip_proxy() {
    const char *e = std::getenv("MYGR_CLIP_PROXY_REPORT");
    if (!e || std::atoi(e) < 1 || TOTAL_GRID_SIZE <= 0 || L <= 0) return;
    const int n = TOTAL_GRID_SIZE;
    vector<float> dem_h(n, 0.0f), cap_h(n, 0.0f);
    hostSynchronize();
    hostCopy(dem_h.data(), demand, sizeof(float) * (size_t)n, HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(cap_h.data(), capacity, sizeof(float) * (size_t)n, HOST_COPY_RUNTIME_TO_HOST);
    vector<int> of_cell((size_t)X * Y, 0), pin_cell((size_t)X * Y, 0);
    const int lmax = std::min(L, 3);
    for (int l = 0; l < lmax; ++l)
        for (int y = 0; y < layer_Y[l]; ++y)
            for (int x = 0; x < layer_X[l]; ++x) {
                if (x >= X || y >= Y) continue;
                f3dgr::RoutingOfficialOverflowTerms terms;
                const int idx = IDX(l, x, y);
                if (!f3dgr::computeRoutingOfficialOverflowTerms((double)dem_h[idx], (double)cap_h[idx], terms)) continue;
                if (terms.total() > 0.0) of_cell[(size_t)y * X + x] = 1;
            }
    for (const auto &net : db::nets) {
        if (net.pin_access_groups.size() < 2) continue;
        for (size_t k = 0; k < net.pin_access_groups.size(); ++k) {
            int enc = k < net.preferred_pin_access.size() ? net.preferred_pin_access[k] : -1;
            if (enc < 0 && !net.pin_access_groups[k].empty()) enc = net.pin_access_groups[k].front();
            if (enc < 0) continue;
            const auto node = layer_index::decode_node(enc, X, Y);
            if (node.x >= 0 && node.x < X && node.y >= 0 && node.y < Y) ++pin_cell[(size_t)node.y * X + node.x];
        }
    }
    double pin_max = 1.0;
    if (const char *t = std::getenv("MYGR_CLIP_PROXY_PIN_MAX")) pin_max = std::atof(t);
    const char *dump = std::getenv("MYGR_CLIP_PROXY_DUMP");
    const string path = dump && *dump ? dump : "clip_proxy.tsv";
    FILE *f = std::fopen(path.c_str(), "w");
    if (f) fprintf(f, "off\tx0\ty0\tx1\ty1\tgcells\tpins\tpin_density\tof_cells_m2m4\trisk0\n");
    for (int off : {0, -2, -5}) {
        long long windows = 0, risk0 = 0;  // windows == windows_total (AUROC denominator)
        for (int y0 = off; y0 < Y; y0 += 7)
            for (int x0 = off; x0 < X; x0 += 7) {
                const int xa = std::max(0, x0), xb = std::min(X - 1, x0 + 6), ya = std::max(0, y0), yb = std::min(Y - 1, y0 + 6);
                if (xa > xb || ya > yb) continue;
                long long pins = 0, ofc = 0;
                for (int y = ya; y <= yb; ++y)
                    for (int x = xa; x <= xb; ++x) { pins += pin_cell[(size_t)y * X + x]; ofc += of_cell[(size_t)y * X + x]; }
                const int cells = (xb - xa + 1) * (yb - ya + 1);
                const double dens = (double)pins / cells;
                const bool r0 = ofc == 0 && dens <= pin_max;
                ++windows; risk0 += r0;
                if (f) fprintf(f, "%d\t%d\t%d\t%d\t%d\t%d\t%lld\t%.6g\t%lld\t%d\n", off, xa, ya, xb, yb, cells, pins, dens, ofc, r0 ? 1 : 0);
            }
        printf("    [clip-proxy] off=%d windows=%lld windows_total=%lld win_risk0=%lld threshold_pin_density_max=%.4g threshold_of_cells_max=0 dump=%s\n", off, windows, windows, risk0, pin_max, path.c_str());
    }
    if (f) std::fclose(f);
    fflush(stdout);
}

// V9 probe (MYGR_PROBE_PR=1, report only): physical overflow on die-0 layers whose same (x,y) on die-1 same-direction layers has spare >= overflow.
void report_probe_pr(const char *stage) {
    const char *e = std::getenv("MYGR_PROBE_PR");
    if (!e || std::atoi(e) < 1 || TOTAL_GRID_SIZE <= 0 || L <= 0) return;
    if (!three_d_enabled || three_d_layer_to_die == nullptr) return;
    int n = TOTAL_GRID_SIZE;
    vector<float> dem_h(n, 0.0f), cap_h(n, 0.0f);
    hostSynchronize();
    hostCopy(dem_h.data(), demand, sizeof(float) * (size_t)n, HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(cap_h.data(), capacity, sizeof(float) * (size_t)n, HOST_COPY_RUNTIME_TO_HOST);
    double tot = 0.0, rel = 0.0;
    int edges = 0;
    for (int l = 0; l < L; ++l) {
        if (three_d_layer_to_die[l] != 0) continue;
        const int dir = (l & 1) ^ DIR;
        for (int y = 0; y < layer_Y[l]; ++y) {
            for (int x = 0; x < layer_X[l]; ++x) {
                bool routable = (dir == 0 && x + 1 < layer_X[l]) ||
                                (dir == 1 && y + 1 < layer_Y[l]);
                if (!routable) continue;
                int idx = IDX(l, x, y);
                f3dgr::RoutingOfficialOverflowTerms terms;
                if (!f3dgr::computeRoutingOfficialOverflowTerms(
                        (double)dem_h[idx], (double)cap_h[idx], terms)) continue;
                const double ov = terms.total();
                if (ov <= 0.0) continue;
                tot += ov; ++edges;
                double spare = 0.0;
                for (int k = 0; k < L; ++k) {
                    if (three_d_layer_to_die[k] != 1 || ((k & 1) ^ DIR) != dir) continue;
                    if (x >= layer_X[k] || y >= layer_Y[k]) continue;
                    const int j = IDX(k, x, y);
                    spare += max(0.0, (double)cap_h[j] - (double)dem_h[j]);
                }
                if (spare >= ov) rel += ov;
            }
        }
    }
    printf("    [probe-pr] stage=%s of_total=%.6g of_relievable=%.6g frac=%.4f edges=%d\n",
           stage, tot, rel, tot > 0.0 ? rel / tot : 0.0, edges);
    fflush(stdout);
}

void report_internal_global_route_congestion_by_layer(const char *phase) {
    if (TOTAL_GRID_SIZE <= 0 || L <= 0) return;
    static vector<float> demand_cpu;
    static vector<float> capacity_cpu;
    int n = TOTAL_GRID_SIZE;
    if ((int)demand_cpu.size() != n) {
        demand_cpu.assign(n, 0.0f);
        capacity_cpu.assign(n, 0.0f);
    }
    hostSynchronize();
    hostCopy(demand_cpu.data(), demand, sizeof(float) * (size_t)n,
               HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(capacity_cpu.data(), capacity, sizeof(float) * (size_t)n,
               HOST_COPY_RUNTIME_TO_HOST);

    double total_resource = 0.0;
    double total_demand = 0.0;
    double total_overflow = 0.0;
    int total_overfull_edges = 0;
    printf("    [internal-grt-congestion] phase=%s contract=fastroute_same_layer_wire_edges\n",
           phase ? phase : "");
    for (int l = 0; l < L; ++l) {
        const int dir = (l & 1) ^ DIR;
        double layer_resource = 0.0;
        double layer_demand = 0.0;
        double layer_overflow = 0.0;
        double layer_max_overflow = 0.0;
        int layer_overfull_edges = 0;
        for (int y = 0; y < layer_Y[l]; ++y) {
            for (int x = 0; x < layer_X[l]; ++x) {
                bool routable = (dir == 0 && x + 1 < layer_X[l]) ||
                                (dir == 1 && y + 1 < layer_Y[l]);
                if (!routable) continue;
                int idx = IDX(l, x, y);
                double cap = (double)capacity_cpu[idx];
                double dem = (double)demand_cpu[idx];
                layer_resource += cap;
                layer_demand += dem;
                f3dgr::RoutingOfficialOverflowTerms terms;
                if (!f3dgr::computeRoutingOfficialOverflowTerms(
                        dem, cap, terms))
                    continue;
                const double ov = terms.total();
                if (ov > 0.0) {
                    layer_overflow += ov;
                    layer_max_overflow = max(layer_max_overflow, ov);
                    layer_overfull_edges++;
                }
            }
        }
        total_resource += layer_resource;
        total_demand += layer_demand;
        total_overflow += layer_overflow;
        total_overfull_edges += layer_overfull_edges;
        double usage = layer_resource > 0.001
            ? 100.0 * layer_demand / layer_resource : 0.0;
        double max_h = dir == 0 ? layer_max_overflow : 0.0;
        double max_v = dir == 1 ? layer_max_overflow : 0.0;
        // internal route layer l consumes db::capacity[l + 1].  In the contest LEF this
        // corresponds to the report's routed metal layers after metal1.
        printf("    [internal-grt-congestion-layer] phase=%s route_layer=%d db_layer_index=%d resource=%.0f demand=%.0f usage_percent=%.2f max_h=%.0f max_v=%.0f total_overflow=%.0f overfull_edges=%d\n",
               phase ? phase : "", l, l + 1, layer_resource, layer_demand,
               usage, max_h, max_v, layer_overflow, layer_overfull_edges);
    }
    double total_usage = total_resource > 0.001
        ? 100.0 * total_demand / total_resource : 0.0;
    printf("    [internal-grt-congestion-total] phase=%s resource=%.0f demand=%.0f usage_percent=%.2f total_overflow=%.0f overfull_edges=%d\n",
           phase ? phase : "", total_resource, total_demand, total_usage,
           total_overflow, total_overfull_edges);
    fflush(stdout);
}

static inline WireCongestionSnapshotCpu summarize_wire_congestion_from_demand_cpu(
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu) {
    WireCongestionSnapshotCpu summary;
    summary.layers.assign(max(0, L), {});
    for (int l = 0; l < L; ++l) {
        const int dir = (l & 1) ^ DIR;
        auto &layer = summary.layers[l];
        for (int y = 0; y < layer_Y[l]; ++y) {
            for (int x = 0; x < layer_X[l]; ++x) {
                bool routable = (dir == 0 && x + 1 < layer_X[l]) ||
                                (dir == 1 && y + 1 < layer_Y[l]);
                if (!routable) continue;
                int idx = IDX(l, x, y);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    idx >= (int)demand_cpu.size() ||
                    idx >= (int)capacity_cpu.size())
                    continue;
                double cap = (double)capacity_cpu[idx];
                double dem = (double)demand_cpu[idx];
                layer.resource += cap;
                layer.demand += dem;
                f3dgr::RoutingOfficialOverflowTerms terms;
                if (!f3dgr::computeRoutingOfficialOverflowTerms(
                        dem, cap, terms))
                    continue;
                const double ov = terms.total();
                if (ov > 0.0) {
                    layer.total_overflow += ov;
                    layer.max_overflow = max(layer.max_overflow, ov);
                    layer.overfull_edges++;
                }
            }
        }
        summary.total_resource += layer.resource;
        summary.total_demand += layer.demand;
        summary.total_overflow += layer.total_overflow;
        summary.total_overfull_edges += layer.overfull_edges;
    }
    return summary;
}

static inline bool add_openroad_solution_wire_segment_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int original_db_net_id,
    const f3dgr::api::RouteSegment &segment,
    unsigned long long &skipped_segments) {
    if (segment.begin.layer != segment.end.layer)
        return true;
    if (segment.kind == f3dgr::api::SegmentKind::Via)
        return true;
    // OpenROAD routing levels are one-based and include metal1.  F3DGR's
    // ordinary capacity graph starts at metal2, so same-layer metal1 segments
    // cannot be projected onto route layer 0.
    if (segment.begin.layer <= 1) {
        if (segment.begin.x != segment.end.x ||
            segment.begin.y != segment.end.y)
            skipped_segments++;
        return true;
    }
    int db_layer = segment.begin.layer - 1;
    if (db_layer < 0 || db_layer >= db::L) {
        skipped_segments++;
        return false;
    }
    int l = map_db_layer_to_route_layer(db_layer);
    if (!IDX_in_bounds(l, segment.begin.x, segment.begin.y) ||
        !IDX_in_bounds(l, segment.end.x, segment.end.y)) {
        skipped_segments++;
        return false;
    }
    int p0 = IDX(l, segment.begin.x, segment.begin.y);
    int p1 = IDX(l, segment.end.x, segment.end.y);
    if (p0 == p1) return true;
    unsigned char demand_factor = db_net_layer_edge_cost_cpu(
        original_db_net_id, db_layer, 1);
    if (!route_pair_geometry_legal_cpu(p0, p1) ||
        !add_route_step_deltas_cpu(
            deltas, p0, p1, (double)demand_factor)) {
        skipped_segments++;
        return false;
    }
    return true;
}

void report_openroad_solution_congestion_by_layer(
    const f3dgr::api::Solution &solution,
    const char *phase) {
    if (solution.nets.empty() || TOTAL_GRID_SIZE <= 0 || L <= 0)
        return;
    hostSynchronize();
    vector<float> internal_demand_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    vector<float> solution_demand_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    vector<float> capacity_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    hostCopy(internal_demand_cpu.data(), demand,
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(capacity_cpu.data(), capacity,
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_RUNTIME_TO_HOST);

    vector<pair<int, double>> deltas;
    deltas.reserve(solution.nets.size() * 8);
    unsigned long long wire_segments = 0;
    unsigned long long via_segments = 0;
    unsigned long long skipped_segments = 0;
    for (const auto &net : solution.nets) {
        for (const auto &subnet : net.subnets) {
            for (const auto &segment : subnet.segments) {
                if (segment.begin.layer == segment.end.layer &&
                    segment.kind != f3dgr::api::SegmentKind::Via)
                    wire_segments++;
                else
                    via_segments++;
                add_openroad_solution_wire_segment_deltas_cpu(
                    deltas, net.original_net_id, segment, skipped_segments);
            }
        }
    }
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    if (!apply_deltas_cpu(deltas, solution_demand_cpu)) {
        fprintf(stderr,
                "[openroad-solution-congestion] fail_closed=1 reason=invalid_sorted_wire_after_image\n");
        fflush(stderr);
        exit(2);
    }

    WireCongestionSnapshotCpu internal_summary =
        summarize_wire_congestion_from_demand_cpu(
            internal_demand_cpu, capacity_cpu);
    WireCongestionSnapshotCpu solution_summary =
        summarize_wire_congestion_from_demand_cpu(
            solution_demand_cpu, capacity_cpu);

    printf("    [openroad-solution-congestion] phase=%s contract=fastroute_same_layer_wire_edges source=typed_solution nets=%zu wire_segments=%llu via_or_hbt_segments=%llu skipped_same_layer_segments=%llu\n",
           phase ? phase : "", solution.nets.size(),
           wire_segments, via_segments, skipped_segments);
    for (int l = 0; l < L; ++l) {
        const auto &sol = solution_summary.layers[l];
        const auto &in = internal_summary.layers[l];
        double usage = sol.resource > 0.001
            ? 100.0 * sol.demand / sol.resource : 0.0;
        double demand_delta = sol.demand - in.demand;
        double overflow_delta = sol.total_overflow - in.total_overflow;
        printf("    [openroad-solution-congestion-layer] phase=%s route_layer=%d openroad_layer=%d resource=%.0f demand=%.0f usage_percent=%.2f max_overflow=%.0f total_overflow=%.0f overfull_edges=%d internal_demand=%.0f internal_total_overflow=%.0f demand_delta=%.0f overflow_delta=%.0f\n",
               phase ? phase : "", l, l + 2, sol.resource, sol.demand,
               usage, sol.max_overflow, sol.total_overflow,
               sol.overfull_edges, in.demand, in.total_overflow,
               demand_delta, overflow_delta);
    }
    double total_usage = solution_summary.total_resource > 0.001
        ? 100.0 * solution_summary.total_demand /
              solution_summary.total_resource
        : 0.0;
    printf("    [openroad-solution-congestion-total] phase=%s resource=%.0f demand=%.0f usage_percent=%.2f total_overflow=%.0f overfull_edges=%d internal_demand=%.0f internal_total_overflow=%.0f demand_delta=%.0f overflow_delta=%.0f\n",
           phase ? phase : "", solution_summary.total_resource,
           solution_summary.total_demand, total_usage,
           solution_summary.total_overflow,
           solution_summary.total_overfull_edges,
           internal_summary.total_demand,
           internal_summary.total_overflow,
           solution_summary.total_demand - internal_summary.total_demand,
           solution_summary.total_overflow - internal_summary.total_overflow);
    fflush(stdout);
}

// Fine-grained per-gcell official-overflow spatial dump.  Enabled with
// MYGR_DUMP_GCELL_OVERFLOW=1.  Uses the exact official edge formula
// max(0, demand-capacity) over the authoritative demand/capacity image at the
// current phase, aggregated on the max-gcell (x,y) resolution
// (MAX_X x canonical_grid_y) per (die,x,y) and per (layer,x,y).  Writes two
// CSVs (cells with positive overflow only) and prints a per-die bounding box,
// a per-cell overflow histogram and a top-20 list so the spatial clustering
// of the overflow grids can be inspected directly from the internal image,
// without the external NVR/ISPD evaluator and without its
// demand=2*wire+via convention.
void dump_gcell_overflow_distribution(const char *phase) {
    const char *dump_env = std::getenv("MYGR_DUMP_GCELL_OVERFLOW");
    if (dump_env == nullptr || TOTAL_GRID_SIZE <= 0 || L <= 0)
        return;
    // CSV destination: if MYGR_DUMP_GCELL_OVERFLOW carries an explicit path
    // prefix (starts with '/' or '.'), use it directly; otherwise write into
    // RESULTS_DIR (the contest runner output dir) or the current directory.
    string csv1_path;
    string csv2_path;
    if (dump_env[0] == '/' || dump_env[0] == '.') {
        csv1_path = string(dump_env) + ".gcell_overflow.csv";
        csv2_path = string(dump_env) + ".gcell_overflow_by_layer.csv";
    } else {
        const char *rd = std::getenv("RESULTS_DIR");
        string dir = (rd != nullptr && *rd) ? string(rd) : ".";
        csv1_path = dir + "/gcell_overflow.csv";
        csv2_path = dir + "/gcell_overflow_by_layer.csv";
    }
    hostSynchronize();
    vector<float> demand_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    vector<float> capacity_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    hostCopy(demand_cpu.data(), demand,
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(capacity_cpu.data(), capacity,
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_RUNTIME_TO_HOST);

    vector<float> via_demand_cpu;
    vector<float> via_capacity_cpu;
    if (three_d_enabled && three_d_via_edge_demand != nullptr &&
        three_d_via_edge_capacity != nullptr) {
        via_demand_cpu.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
        via_capacity_cpu.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
        hostCopy(via_demand_cpu.data(), three_d_via_edge_demand,
                   sizeof(float) * (size_t)TOTAL_GRID_SIZE,
                   HOST_COPY_RUNTIME_TO_HOST);
        hostCopy(via_capacity_cpu.data(), three_d_via_edge_capacity,
                   sizeof(float) * (size_t)TOTAL_GRID_SIZE,
                   HOST_COPY_RUNTIME_TO_HOST);
    }

    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    const int gcell_y = max(1, canonical_grid_y());
    const int gcell_x = max(1, MAX_X);
    const int gcell_count = max(1, gcell_x * gcell_y);
    int max_die = 0;
    if (three_d_enabled && three_d_layer_to_die != nullptr) {
        for (int l = 0; l < L; ++l)
            max_die = max(max_die, three_d_layer_to_die[l]);
    }
    const int die_count = max(1, max_die + 1);

    struct CellAgg {
        double demand = 0.0;
        double capacity = 0.0;
        double overflow = 0.0;
        int overfull_edges = 0;
        int top_l = -1;
        double top_l_overflow = 0.0;
    };
    struct LayerAgg {
        double demand = 0.0;
        double capacity = 0.0;
        double overflow = 0.0;
        int overfull_edges = 0;
    };
    vector<CellAgg> die_cell((size_t)die_count * (size_t)gcell_count);
    vector<LayerAgg> layer_cell((size_t)L * (size_t)gcell_count);

    for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
        if (!cache.routable[idx]) continue;
        GridCoord gc = IDX_decode(idx);
        if (gc.x < 0 || gc.x >= gcell_x || gc.y < 0 || gc.y >= gcell_y)
            continue;
        double cap = (double)capacity_cpu[idx];
        double dem = max(0.0, (double)demand_cpu[idx]);
        f3dgr::RoutingOfficialOverflowTerms terms;
        if (!f3dgr::computeRoutingOfficialOverflowTerms(dem, cap, terms))
            continue;
        const double ov = terms.total();
        int die = (three_d_enabled && three_d_layer_to_die != nullptr &&
                   gc.l >= 0 && gc.l < L)
            ? three_d_layer_to_die[gc.l] : 0;
        if (die < 0 || die >= die_count) continue;
        int gidx = gc.x * gcell_y + gc.y;
        size_t dkey = (size_t)die * (size_t)gcell_count + (size_t)gidx;
        CellAgg &dc = die_cell[dkey];
        dc.demand += dem;
        dc.capacity += cap;
        if (ov > 0.0) {
            dc.overflow += ov;
            dc.overfull_edges++;
            if (ov > dc.top_l_overflow) {
                dc.top_l_overflow = ov;
                dc.top_l = gc.l;
            }
        }
        size_t lkey = (size_t)gc.l * (size_t)gcell_count + (size_t)gidx;
        LayerAgg &lc = layer_cell[lkey];
        lc.demand += dem;
        lc.capacity += cap;
        if (ov > 0.0) {
            lc.overflow += ov;
            lc.overfull_edges++;
        }
    }

    struct DieCellRef {
        double overflow = 0.0;
        int die = -1;
        int x = -1;
        int y = -1;
        int dkey = -1;
    };
    vector<DieCellRef> die_refs;
    die_refs.reserve(die_cell.size());
    for (int dkey = 0; dkey < (int)die_cell.size(); ++dkey) {
        const CellAgg &c = die_cell[(size_t)dkey];
        if (c.overflow <= 1.0e-9) continue;
        int die = dkey / gcell_count;
        int gidx = dkey % gcell_count;
        die_refs.push_back({c.overflow, die, gidx / gcell_y,
                            gidx % gcell_y, dkey});
    }
    sort(die_refs.begin(), die_refs.end(),
         [] (const DieCellRef &a, const DieCellRef &b) {
             if (fabs(a.overflow - b.overflow) > 1.0e-12)
                 return a.overflow > b.overflow;
             if (a.die != b.die) return a.die < b.die;
             if (a.x != b.x) return a.x < b.x;
             return a.y < b.y;
         });

    struct LayerCellRef {
        double overflow = 0.0;
        int l = -1;
        int x = -1;
        int y = -1;
        int lkey = -1;
    };
    vector<LayerCellRef> layer_refs;
    layer_refs.reserve(layer_cell.size());
    for (int lkey = 0; lkey < (int)layer_cell.size(); ++lkey) {
        const LayerAgg &c = layer_cell[(size_t)lkey];
        if (c.overflow <= 1.0e-9) continue;
        int l = lkey / gcell_count;
        int gidx = lkey % gcell_count;
        layer_refs.push_back({c.overflow, l, gidx / gcell_y,
                              gidx % gcell_y, lkey});
    }
    sort(layer_refs.begin(), layer_refs.end(),
         [] (const LayerCellRef &a, const LayerCellRef &b) {
             if (fabs(a.overflow - b.overflow) > 1.0e-12)
                 return a.overflow > b.overflow;
             if (a.l != b.l) return a.l < b.l;
             if (a.x != b.x) return a.x < b.x;
             return a.y < b.y;
         });

    // CSV 1: per (die,x,y), positive overflow only, sorted by overflow desc.
    {
        ofstream out(csv1_path.c_str(), ios::out);
        if (out.good()) {
            out << "die,x,y,demand,capacity,overflow,overfull_edges,"
                   "top_layer,top_layer_overflow\n";
            for (const auto &r : die_refs) {
                const CellAgg &c = die_cell[(size_t)r.dkey];
                out << r.die << ',' << r.x << ',' << r.y << ','
                    << c.demand << ',' << c.capacity << ',' << c.overflow
                    << ',' << c.overfull_edges << ',' << c.top_l << ','
                    << c.top_l_overflow << '\n';
            }
        }
    }
    // CSV 2: per (layer,x,y), positive overflow only.
    {
        ofstream out(csv2_path.c_str(), ios::out);
        if (out.good()) {
            out << "layer,db_layer,die,x,y,demand,capacity,overflow,"
                   "overfull_edges\n";
            for (const auto &r : layer_refs) {
                const LayerAgg &c = layer_cell[(size_t)r.lkey];
                int die = (three_d_enabled && three_d_layer_to_die != nullptr &&
                           r.l >= 0 && r.l < L) ? three_d_layer_to_die[r.l] : 0;
                out << r.l << ',' << (r.l + 1) << ',' << die << ',' << r.x
                    << ',' << r.y << ',' << c.demand << ',' << c.capacity
                    << ',' << c.overflow << ',' << c.overfull_edges << '\n';
            }
        }
    }

    // CSV 3: full-wire grid — every (layer,x,y,die) with demand, capacity,
    // regardless of overflow.
    {
        string full_wire_path = csv2_path;
        size_t pos = full_wire_path.rfind("_by_layer.csv");
        if (pos != string::npos)
            full_wire_path.replace(pos, 13, "_full_wire.csv");
        ofstream out(full_wire_path.c_str(), ios::out);
        if (out.good()) {
            out << "layer,db_layer,die,x,y,demand,capacity\n";
            for (int lkey = 0; lkey < (int)layer_cell.size(); ++lkey) {
                const LayerAgg &c = layer_cell[(size_t)lkey];
                if (c.capacity <= 0.001 && c.demand <= 0.001) continue;
                int l = lkey / gcell_count;
                int gidx = lkey % gcell_count;
                int die = (three_d_enabled &&
                           three_d_layer_to_die != nullptr &&
                           l >= 0 && l < L) ? three_d_layer_to_die[l] : 0;
                out << l << ',' << (l + 1) << ',' << die << ','
                    << (gidx / gcell_y) << ',' << (gidx % gcell_y) << ','
                    << c.demand << ',' << c.capacity << '\n';
            }
        }
    }

    // CSV 4: via sites — every (lower_layer,x,y,die) with via demand, capacity.
    {
        string via_path = csv2_path;
        size_t pos = via_path.rfind("_by_layer.csv");
        if (pos != string::npos)
            via_path.replace(pos, 13, "_via_sites.csv");
        ofstream out(via_path.c_str(), ios::out);
        if (out.good() && !via_demand_cpu.empty() &&
            !via_capacity_cpu.empty()) {
            out << "lower_layer,db_lower,db_upper,die,x,y,demand,capacity\n";
            for (int l = 0; l + 1 < L; ++l) {
                if (isDieCrossingAdjacent(l, l + 1)) continue;
                int die = (three_d_enabled &&
                           three_d_layer_to_die != nullptr &&
                           l >= 0 && l < L) ? three_d_layer_to_die[l] : 0;
                for (int y = 0; y < gcell_y; ++y) {
                    for (int x = 0; x < gcell_x; ++x) {
                        int via_idx = IDX(l, x, y);
                        if (via_idx < 0 || via_idx >= TOTAL_GRID_SIZE)
                            continue;
                        double vdem = max(0.0, (double)via_demand_cpu[via_idx]);
                        double vcap = max(0.0, (double)via_capacity_cpu[via_idx]);
                        if (vcap <= 0.001 && vdem <= 0.001) continue;
                        out << l << ',' << (l + 1) << ',' << (l + 2) << ','
                            << die << ',' << x << ',' << y << ','
                            << vdem << ',' << vcap << '\n';
                    }
                }
            }
        }
    }

    double total_overflow = 0.0;
    for (const auto &r : die_refs) total_overflow += r.overflow;
    {
        string fw_path = csv2_path;
        size_t p = fw_path.rfind("_by_layer.csv");
        if (p != string::npos) fw_path.replace(p, 13, "_full_wire.csv");
        string vs_path = csv2_path;
        p = vs_path.rfind("_by_layer.csv");
        if (p != string::npos) vs_path.replace(p, 13, "_via_sites.csv");
        printf("    [gcell-overflow-dump] phase=%s contract=official_edge_sum "
               "grid=(x=%d,y=%d) dies=%d total_overflow=%.6g overflow_cells=%d "
               "csv1=%s csv2=%s full_wire=%s via_sites=%s\n",
               phase ? phase : "unknown", gcell_x, gcell_y, die_count,
               total_overflow, (int)die_refs.size(), csv1_path.c_str(),
               csv2_path.c_str(), fw_path.c_str(), vs_path.c_str());
    }

    for (int die = 0; die < die_count; ++die) {
        int n = 0;
        int xmin = 1 << 30, xmax = -1, ymin = 1 << 30, ymax = -1;
        double die_ovf = 0.0;
        vector<double> ovfs;
        for (const auto &r : die_refs) {
            if (r.die != die) continue;
            n++;
            die_ovf += r.overflow;
            xmin = min(xmin, r.x); xmax = max(xmax, r.x);
            ymin = min(ymin, r.y); ymax = max(ymax, r.y);
            ovfs.push_back(r.overflow);
        }
        if (n <= 0) continue;
        sort(ovfs.begin(), ovfs.end());
        auto percentile = [&] (double p) {
            if (ovfs.empty()) return 0.0;
            int k = max(0, min((int)ovfs.size() - 1,
                               (int)floor(p * (double)(ovfs.size() - 1))));
            return ovfs[(size_t)k];
        };
        const DieCellRef *top = nullptr;
        for (const auto &r : die_refs)
            if (r.die == die) { top = &r; break; }
        double top_ratio = 0.0;
        double top_share = 0.0;
        if (top != nullptr) {
            const CellAgg &tc = die_cell[(size_t)top->dkey];
            top_ratio = tc.capacity > 0.001
                ? 100.0 * top->overflow / tc.capacity : 0.0;
            top_share = total_overflow > 1e-9
                ? 100.0 * top->overflow / total_overflow : 0.0;
        }
        printf("    [gcell-overflow-dump] die=%d overflow_cells=%d "
               "overflow=%.6g bbox=(x:[%d,%d],y:[%d,%d]) median=%.6g p90=%.6g "
               "top1=(x=%d,y=%d,ovf=%.6g,ratio=%.6g%%) top1_share=%.3g%%\n",
               die, n, die_ovf, xmin, xmax, ymin, ymax,
               percentile(0.5), percentile(0.9),
               top != nullptr ? top->x : -1, top != nullptr ? top->y : -1,
               top != nullptr ? top->overflow : 0.0, top_ratio, top_share);
    }

    int b0 = 0, b1 = 0, b2 = 0, b4 = 0, b8 = 0, b16 = 0;
    for (const auto &r : die_refs) {
        if (r.overflow <= 1.0) b0++;
        else if (r.overflow <= 2.0) b1++;
        else if (r.overflow <= 4.0) b2++;
        else if (r.overflow <= 8.0) b4++;
        else if (r.overflow <= 16.0) b8++;
        else b16++;
    }
    printf("    [gcell-overflow-histogram] phase=%s bucket=(0,1]=%d "
           "(1,2]=%d (2,4]=%d (4,8]=%d (8,16]=%d (16,inf]=%d\n",
           phase ? phase : "unknown", b0, b1, b2, b4, b8, b16);

    int top_n = min(20, (int)die_refs.size());
    for (int i = 0; i < top_n; ++i) {
        const auto &r = die_refs[(size_t)i];
        const CellAgg &c = die_cell[(size_t)r.dkey];
        double ratio = c.capacity > 0.001
            ? 100.0 * r.overflow / c.capacity : 0.0;
        printf("    [gcell-overflow-top] #%d=(die=%d,x=%d,y=%d,overflow=%.6g,"
               "demand=%.6g,cap=%.6g,ratio=%.6g%%,edges=%d,top_layer=%d)\n",
               i + 1, r.die, r.x, r.y, r.overflow, c.demand, c.capacity,
               ratio, c.overfull_edges, c.top_l);
    }
    fflush(stdout);
}

static inline string phase_summary_csv_cell(const string &value) {
    bool quote = value.empty();
    for (char ch : value) {
        if (ch == ',' || ch == '"' || ch == '\n' || ch == '\r') {
            quote = true;
            break;
        }
    }
    if (!quote) return value;
    string out = "\"";
    for (char ch : value) {
        if (ch == '"') out += "\"\"";
        else out.push_back(ch);
    }
    out.push_back('"');
    return out;
}

void dump_phase_summary_csv(const char *phase) {
    if (OUTPUT_FILE_PATH.empty() || NET_NUM <= 0 || TOTAL_GRID_SIZE <= 0)
        return;
    RoutingOverflowSummary routing = summarize_routing_overflow();
    RouteCostSummary route_cost = summarize_route_costs();
    OrdinaryViaResourceSummary via_resource =
        summarize_ordinary_via_resources();
    HBTResourceSummary hbt = summarize_hbt_resources();
    long long selected_hbt_total = 0;
    long long selected_hbt_invalid = 0;
    if (three_d_enabled) {
        int net_limit = min(NET_NUM, (int)nets.size());
        for (int net_id = 0; net_id < net_limit; ++net_id) {
            for (const auto &cand : nets[net_id].selected_hbt_edges) {
                selected_hbt_total++;
                if (cand.lower_l < 0 || cand.lower_l + 1 >= L ||
                    !isLegalOffsetHBTEdge(
                        cand.lower_l, cand.x, cand.y,
                        cand.upper_x >= 0
                            ? cand.upper_x
                            : getHBTEdgeUpperX(cand.lower_l, cand.x, cand.y),
                        cand.upper_y >= 0
                            ? cand.upper_y
                            : getHBTEdgeUpperY(cand.lower_l, cand.x, cand.y)))
                    selected_hbt_invalid++;
            }
        }
    }

    string path = OUTPUT_FILE_PATH + ".phase_summary.csv";
    bool write_header = false;
    {
        ifstream in(path);
        write_header = !in.good() || in.peek() == ifstream::traits_type::eof();
    }
    ofstream out(path, ios::app);
    if (!out.good()) return;
    if (write_header) {
        out << "phase,elapsed_sec,net_count,total_grid_size,"
            << "db_layers,route_layers,"
            << "ace1_percent,ace2_percent,ace5_percent,"
            << "max_gcell_percent,aggregate_max_gcell_percent,"
            << "die_local_max_gcell_percent,die_direction_max_gcell_percent,"
            << "avg_gcell_percent,total_overflow,max_overflow,"
            << "zero_capacity_overflow,zero_capacity_max_overflow,"
            << "zero_capacity_overflow_edges,positive_capacity_total_overflow,"
            << "positive_capacity_max_overflow,overfull_edges,routable_edges,"
            << "wirelength_dbu,wirelength_um,via_count,ordinary_via_count,hbt_count,"
            << "ordinary_via_resource_units,ordinary_via_resource_capacity,"
            << "ordinary_via_soft_capacity_proxy,"
            << "ordinary_via_soft_linear_cost,"
            << "ordinary_via_soft_near_full_cost,"
            << "ordinary_via_soft_overflow_cost,"
            << "ordinary_via_soft_zero_proxy_cost,"
            << "ordinary_via_soft_total_cost,"
            << "ordinary_via_resource_overflow,ordinary_via_resource_overfull_sites,"
            << "ordinary_via_resource_active_sites,ordinary_via_resource_capacity_sites,"
            << "ordinary_via_resource_zero_capacity_units,"
            << "ordinary_via_resource_zero_capacity_sites,"
            << "ordinary_via_resource_max_util_percent,"
            << "ordinary_via_resource_worst_l,ordinary_via_resource_worst_x,"
            << "ordinary_via_resource_worst_y,"
            << "ordinary_via_resource_ace1_percent,"
            << "ordinary_via_resource_ace2_percent,"
            << "ordinary_via_resource_ace5_percent,"
            << "ordinary_via_resource_ace1_sites,"
            << "ordinary_via_resource_ace2_sites,"
            << "ordinary_via_resource_ace5_sites,"
            << "route_active_edges,route_wire_edges,route_via_edges,route_hbt_edges,"
            << "hbt_total_overflow,hbt_max_overflow,hbt_illegal_edges,"
            << "hbt_worst_percent,hbt_worst_l,hbt_worst_x,hbt_worst_y,"
            << "selected_hbt_total,selected_hbt_invalid,"
            << "paired_hbt_entries,site_table_entries,"
            << "die_local_assignment_nets,die_local_assignment_fallback,"
            << "layer_assignment_nets,layer_assignment_fallback\n";
    }
    out << phase_summary_csv_cell(phase != nullptr ? phase : "unknown")
        << ',' << elapsed_time()
        << ',' << NET_NUM
        << ',' << TOTAL_GRID_SIZE
        << ',' << db::L
        << ',' << L
        << ',' << routing.ace1_congestion_percent
        << ',' << routing.ace2_congestion_percent
        << ',' << routing.ace5_congestion_percent
        << ',' << routing.max_gcell_congestion_percent
        << ',' << routing.aggregate_max_gcell_congestion_percent
        << ',' << routing.die_local_max_gcell_congestion_percent
        << ',' << routing.die_direction_max_gcell_congestion_percent
        << ',' << routing.average_gcell_congestion_percent
        << ',' << routing.total_overflow
        << ',' << routing.max_overflow
        << ',' << routing.zero_capacity_overflow
        << ',' << routing.zero_capacity_max_overflow
        << ',' << routing.zero_capacity_overflow_edge_count
        << ',' << routing.positive_capacity_total_overflow
        << ',' << routing.positive_capacity_max_overflow
        << ',' << routing.overfull_edge_count
        << ',' << routing.routable_edge_count
        << ',' << route_cost.wirelength_dbu
        << ',' << route_cost.wirelength_um
        << ',' << route_cost.via_count
        << ',' << route_cost.ordinary_via_count
        << ',' << route_cost.hbt_count
        << ',' << via_resource.total_units
        << ',' << via_resource.total_capacity
        << ',' << via_resource.total_capacity
        << ',' << via_resource.soft_linear_cost
        << ',' << via_resource.soft_near_full_cost
        << ',' << via_resource.soft_overflow_cost
        << ',' << via_resource.soft_zero_proxy_cost
        << ',' << via_resource.soft_total_cost
        << ',' << via_resource.total_overflow
        << ',' << via_resource.overfull_sites
        << ',' << via_resource.active_sites
        << ',' << via_resource.capacity_sites
        << ',' << via_resource.zero_capacity_units
        << ',' << via_resource.zero_capacity_active_sites
        << ',' << via_resource.max_utilization_percent
        << ',' << via_resource.worst_l
        << ',' << via_resource.worst_x
        << ',' << via_resource.worst_y
        << ',' << via_resource.ace1_utilization_percent
        << ',' << via_resource.ace2_utilization_percent
        << ',' << via_resource.ace5_utilization_percent
        << ',' << via_resource.ace1_site_count
        << ',' << via_resource.ace2_site_count
        << ',' << via_resource.ace5_site_count
        << ',' << route_cost.active_demand_edges
        << ',' << route_cost.wire_edges
        << ',' << route_cost.via_edges
        << ',' << route_cost.hbt_edges
        << ',' << hbt.total_overflow
        << ',' << hbt.max_overflow
        << ',' << hbt.illegal_edges
        << ',' << hbt.worst_percent
        << ',' << hbt.worst_l
        << ',' << hbt.worst_x
        << ',' << hbt.worst_y
        << ',' << selected_hbt_total
        << ',' << selected_hbt_invalid
        << ',' << three_d_paired_hbt_assignment_total
        << ',' << three_d_hbt_site_assignment_total
        << ',' << three_d_die_local_assignment_net_count
        << ',' << three_d_die_local_assignment_fallback_count
        << ',' << three_d_layer_assignment_net_count
        << ',' << three_d_layer_assignment_fallback_count
        << '\n';
}

void report_top_gcell_die_breakdown(const RoutingOverflowSummary &routing) {
    if (routing.top_gcell_congestion_edge_count <= 0 || TOTAL_GRID_SIZE <= 0)
        return;
    static vector<float> demand_cpu;
    static vector<float> capacity_cpu;
    int n = TOTAL_GRID_SIZE;
    if ((int)demand_cpu.size() != n) {
        demand_cpu.assign(n, 0.0f);
        capacity_cpu.assign(n, 0.0f);
    }
    hostSynchronize();
    hostCopy(demand_cpu.data(), demand, sizeof(float) * (size_t)n,
               HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(capacity_cpu.data(), capacity, sizeof(float) * (size_t)n,
               HOST_COPY_RUNTIME_TO_HOST);

    int max_die = 0;
    if (three_d_enabled && three_d_layer_to_die != nullptr) {
        for (int l = 0; l < L; ++l)
            max_die = max(max_die, three_d_layer_to_die[l]);
    }
    vector<double> die_demand(max_die + 1, 0.0);
    vector<double> die_capacity(max_die + 1, 0.0);
    int limit = min(routing.top_gcell_congestion_edge_count, 3);
    printf("    [top gcell die breakdown]");
    for (int i = 0; i < limit; ++i) {
        const auto &top = routing.top_gcell_congestion_edges[i];
        fill(die_demand.begin(), die_demand.end(), 0.0);
        fill(die_capacity.begin(), die_capacity.end(), 0.0);
        for (int l = 0; l < L; ++l) {
            if (!IDX_in_bounds(l, top.x, top.y)) continue;
            int dir = (l & 1) ^ DIR;
            bool routable = (dir == 0 && top.x + 1 < layer_X[l]) ||
                            (dir == 1 && top.y + 1 < layer_Y[l]);
            if (!routable) continue;
            int idx = IDX(l, top.x, top.y);
            double cap = (double)capacity_cpu[idx];
            if (cap <= 0.001) continue;
            double dem = max(0.0, (double)demand_cpu[idx]);
            int die = 0;
            if (three_d_enabled && three_d_layer_to_die != nullptr)
                die = three_d_layer_to_die[l];
            if (die < 0) continue;
            if (die >= (int)die_demand.size()) {
                die_demand.resize(die + 1, 0.0);
                die_capacity.resize(die + 1, 0.0);
            }
            die_demand[die] += dem;
            die_capacity[die] += cap;
        }
        printf(" #%d=(x=%d,y=%d", i + 1, top.x, top.y);
        for (int die = 0; die < (int)die_demand.size(); ++die) {
            double ratio = die_capacity[die] > 0.001
                ? 100.0 * die_demand[die] / die_capacity[die] : 0.0;
            printf(",die%d:d=%.6g,c=%.6g,r=%.6g%%",
                   die, die_demand[die], die_capacity[die], ratio);
        }
        printf(")");
    }
    printf("\n");
}

void report_top_gcell_net_contributors(const RoutingOverflowSummary &routing) {
    if (std::getenv("MYGR_DUMP_TOP_GCELL_CONTRIB") == nullptr ||
        routing.top_gcell_congestion_edge_count <= 0 || NET_NUM <= 0)
        return;

    struct NetContribution {
        int original_net_id = -1;
        double demand = 0.0;
        int segments = 0;
        int subnets = 0;
        int first_l = -1;
        int first_x0 = -1;
        int first_y0 = -1;
        int first_x1 = -1;
        int first_y1 = -1;
    };

    auto net_display_name = [] (int original_net_id) {
        if (original_net_id >= 0 && original_net_id < (int)db::nets.size())
            return db::nets[original_net_id].name;
        return string("unknown");
    };

    auto clean_log_name = [] (string name) {
        for (char &ch : name) {
            if (ch == ' ' || ch == '\t' || ch == ',' || ch == '\n' || ch == '\r')
                ch = '_';
        }
        if (name.size() > 64) name = name.substr(0, 64);
        return name;
    };

    int limit = min(routing.top_gcell_congestion_edge_count, 3);
    for (int rank = 0; rank < limit; ++rank) {
        const auto &top = routing.top_gcell_congestion_edges[rank];
        unordered_map<int, NetContribution> by_original_net;
        by_original_net.reserve(256);

        for (int net_id = 0; net_id < NET_NUM; ++net_id) {
            int pin_begin = pin_cnt_sum_cpu[net_id];
            int pin_end = pin_cnt_sum_cpu[net_id + 1];
            int pin_cnt = pin_end - pin_begin;
            if (pin_cnt <= 0) continue;
            int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
            unsigned char *net_routes_demand =
                routes_demand + pin_begin * ROUTE_PER_PIN;
            int hi = clamp_route_head_cpu(net_routes, pin_cnt);
            double hit_demand = 0.0;
            int hit_segments = 0;
            for (int i = 1; i + 1 < hi; i += 2) {
                int p0 = net_routes[i], p1 = net_routes[i + 1];
                if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
                    p1 >= TOTAL_GRID_SIZE)
                    continue;
                double demand_factor = (double)net_routes_demand[i];
                if (demand_factor <= 0.0) continue;
                GridCoord c0 = IDX_decode(p0), c1 = IDX_decode(p1);
                if (c0.l != c1.l) continue;
                if (c0.x != c1.x && c0.y != c1.y) continue;
                bool touches = false;
                if (c0.x != c1.x && c0.y == top.y) {
                    int lo = min(c0.x, c1.x), hi_x = max(c0.x, c1.x);
                    touches = top.x >= lo && top.x < hi_x;
                } else if (c0.y != c1.y && c0.x == top.x) {
                    int lo = min(c0.y, c1.y), hi_y = max(c0.y, c1.y);
                    touches = top.y >= lo && top.y < hi_y;
                }
                if (!touches) continue;
                hit_demand += demand_factor;
                hit_segments++;
            }
            if (hit_demand <= 0.0) continue;
            int original_net_id = net_id;
            if (net_id >= 0 && net_id < (int)nets.size())
                original_net_id = nets[net_id].original_net_id;
            NetContribution &entry = by_original_net[original_net_id];
            entry.original_net_id = original_net_id;
            entry.demand += hit_demand;
            entry.segments += hit_segments;
            entry.subnets++;
            if (entry.first_l < 0) {
                for (int i = 1; i + 1 < hi; i += 2) {
                    int p0 = net_routes[i], p1 = net_routes[i + 1];
                    if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
                        p1 >= TOTAL_GRID_SIZE)
                        continue;
                    double demand_factor = (double)net_routes_demand[i];
                    if (demand_factor <= 0.0) continue;
                    GridCoord c0 = IDX_decode(p0), c1 = IDX_decode(p1);
                    if (c0.l != c1.l) continue;
                    if (c0.x != c1.x && c0.y != c1.y) continue;
                    bool touches = false;
                    if (c0.x != c1.x && c0.y == top.y) {
                        int lo = min(c0.x, c1.x), hi_x = max(c0.x, c1.x);
                        touches = top.x >= lo && top.x < hi_x;
                    } else if (c0.y != c1.y && c0.x == top.x) {
                        int lo = min(c0.y, c1.y), hi_y = max(c0.y, c1.y);
                        touches = top.y >= lo && top.y < hi_y;
                    }
                    if (!touches) continue;
                    entry.first_l = c0.l;
                    entry.first_x0 = c0.x;
                    entry.first_y0 = c0.y;
                    entry.first_x1 = c1.x;
                    entry.first_y1 = c1.y;
                    break;
                }
            }
        }

        vector<NetContribution> entries;
        entries.reserve(by_original_net.size());
        for (const auto &kv : by_original_net) entries.push_back(kv.second);
        sort(entries.begin(), entries.end(),
             [] (const NetContribution &a, const NetContribution &b) {
                 if (fabs(a.demand - b.demand) > 1e-9)
                     return a.demand > b.demand;
                 return a.segments > b.segments;
             });
        int keep = min(8, (int)entries.size());
        printf("    [top gcell net contributors] #%d=(gcell=(x=%d,y=%d),ratio=%.6g%%,d=%.6g,c=%.6g,contributors=%d",
               rank + 1, top.x, top.y, 100.0 * top.ratio, top.demand,
               top.capacity, (int)entries.size());
        for (int i = 0; i < keep; ++i) {
            const auto &entry = entries[i];
            double share = top.demand > 1e-9
                ? 100.0 * entry.demand / top.demand : 0.0;
            string name = clean_log_name(net_display_name(entry.original_net_id));
            printf(",net%d=(orig=%d,name=%s,d=%.6g,share=%.3g%%,segments=%d,subnets=%d,first_seg=(l=%d,%d,%d->%d,%d))",
                   i + 1, entry.original_net_id, name.c_str(), entry.demand,
                   share, entry.segments, entry.subnets, entry.first_l,
                   entry.first_x0, entry.first_y0, entry.first_x1,
                   entry.first_y1);
        }
        printf(")\n");
    }
}

void report_score() {
    RoutingOverflowSummary routing = summarize_routing_overflow();
    RouteCostSummary route_cost = summarize_route_costs();
    if (three_d_enabled) {
        HBTResourceSummary hbt = summarize_hbt_resources();
        OrdinaryViaResourceSummary via_resource =
            summarize_ordinary_via_resources();
        double hbt_usage_percent = three_d_hbt_total > 0
            ? 100.0 * (double)three_d_hbt_used_count / (double)three_d_hbt_total
            : 0.0;
        const int hbt_dynamic_count = max(
            0, three_d_hbt_used_count - three_d_hbt_fixed_count);
        const double hbt_free_threshold =
            f3dgr::routingHbtOfficialFreeThresholdUnits(
                static_cast<double>(three_d_hbt_total));
        const double hbt_official_excess =
            f3dgr::routingHbtOfficialExcessUnits(
                static_cast<double>(three_d_hbt_used_count),
                static_cast<double>(three_d_hbt_total));
        printf("    [hbt-official-accounting] hbt_fixed=%d hbt_dynamic=%d hbt_used_total=%d hbt_global_capacity=%d hbt_free_threshold=%.0f hbt_official_excess=%.0f hbt_addable_capacity=%.6g\n",
               three_d_hbt_fixed_count, hbt_dynamic_count,
               three_d_hbt_used_count, three_d_hbt_total,
               hbt_free_threshold, hbt_official_excess,
               three_d_hbt_edge_capacity_total);
        printf("    [phase metrics] ace1_congestion_percent=%.6g%% ace2_congestion_percent=%.6g%% ace5_congestion_percent=%.6g%% ace_edges=(%d,%d,%d) max_gcell_congestion_percent=%.6g%% aggregate_max_gcell_congestion_percent=%.6g%% die_local_max_gcell_congestion_percent=%.6g%% die_direction_max_gcell_congestion_percent=%.6g%% avg_gcell_congestion_percent=%.6g%% p1_effective_over_gcells=%d p1_effective_excess_demand=%.6g positive_capacity_gcells=%d total_overflow=%.6g max_overflow=%.6g max_overflow_edge=(l=%d,x=%d,y=%d) zero_capacity_overflow=%.6g zero_capacity_max_overflow=%.6g zero_capacity_overflow_edges=%d positive_capacity_total_overflow=%.6g positive_capacity_max_overflow=%.6g overfull_edges=%d routable_edges=%d wirelength_dbu=%.6g wirelength_um=%.6g via_count=%d ordinary_via_count=%d hbt_count=%d ordinary_via_resource_units=%.6g ordinary_via_resource_capacity=%.6g ordinary_via_soft_capacity_proxy=%.6g ordinary_via_capacity_model=adjacent_gcell_track_proxy ordinary_via_resource_overflow=%.6g ordinary_via_resource_overfull_sites=%d ordinary_via_resource_active_sites=%d ordinary_via_resource_capacity_sites=%d ordinary_via_resource_zero_capacity_units=%.6g ordinary_via_resource_zero_capacity_sites=%d ordinary_via_resource_max_util_percent=%.6g%% ordinary_via_resource_worst=(l=%d,x=%d,y=%d) ordinary_via_resource_ace_percent=(%.6g%%,%.6g%%,%.6g%%) ordinary_via_resource_ace_sites=(%d,%d,%d) route_active_edges=%llu route_wire_edges=%llu route_via_edges=%llu route_hbt_edges=%llu hbt_usage_percent=%.6g%% hbt_used=%d hbt_total=%d hbt_total_overflow=%.6g hbt_max_overflow=%.6g hbt_illegal_edges=%d\n",
               routing.ace1_congestion_percent, routing.ace2_congestion_percent,
               routing.ace5_congestion_percent, routing.ace1_edge_count,
               routing.ace2_edge_count, routing.ace5_edge_count,
               routing.max_gcell_congestion_percent,
               routing.aggregate_max_gcell_congestion_percent,
               routing.die_local_max_gcell_congestion_percent,
               routing.die_direction_max_gcell_congestion_percent,
               routing.average_gcell_congestion_percent,
               routing.p1_effective_over_target_gcell_count,
               routing.p1_effective_over_target_excess_demand,
               routing.positive_capacity_gcell_count, routing.total_overflow,
               routing.max_overflow, routing.max_overflow_edge_layer,
               routing.max_overflow_edge_x, routing.max_overflow_edge_y,
               routing.zero_capacity_overflow,
               routing.zero_capacity_max_overflow,
               routing.zero_capacity_overflow_edge_count,
               routing.positive_capacity_total_overflow,
               routing.positive_capacity_max_overflow,
               routing.overfull_edge_count,
               routing.routable_edge_count,
               route_cost.wirelength_dbu,
               route_cost.wirelength_um,
               route_cost.via_count,
               route_cost.ordinary_via_count,
               route_cost.hbt_count,
               via_resource.total_units,
               via_resource.total_capacity,
               via_resource.total_capacity,
               via_resource.total_overflow,
               via_resource.overfull_sites,
               via_resource.active_sites,
               via_resource.capacity_sites,
               via_resource.zero_capacity_units,
               via_resource.zero_capacity_active_sites,
               via_resource.max_utilization_percent,
               via_resource.worst_l,
               via_resource.worst_x,
               via_resource.worst_y,
               via_resource.ace1_utilization_percent,
               via_resource.ace2_utilization_percent,
               via_resource.ace5_utilization_percent,
               via_resource.ace1_site_count,
               via_resource.ace2_site_count,
               via_resource.ace5_site_count,
               route_cost.active_demand_edges,
               route_cost.wire_edges,
               route_cost.via_edges,
               route_cost.hbt_edges,
               hbt_usage_percent, three_d_hbt_used_count, three_d_hbt_total,
               hbt.total_overflow, hbt.max_overflow, hbt.illegal_edges);
        printf("    [phase metrics] ordinary_via_soft_cost linear=%.6g near_full=%.6g overflow=%.6g zero_proxy=%.6g total=%.6g zero_proxy_active_sites=%d model=adjacent_gcell_track_proxy audit_only=1\n",
               via_resource.soft_linear_cost,
               via_resource.soft_near_full_cost,
               via_resource.soft_overflow_cost,
               via_resource.soft_zero_proxy_cost,
               via_resource.soft_total_cost,
               via_resource.zero_capacity_active_sites);
    } else {
        printf("    [phase metrics] ace1_congestion_percent=%.6g%% ace2_congestion_percent=%.6g%% ace5_congestion_percent=%.6g%% ace_edges=(%d,%d,%d) max_gcell_congestion_percent=%.6g%% aggregate_max_gcell_congestion_percent=%.6g%% die_local_max_gcell_congestion_percent=%.6g%% die_direction_max_gcell_congestion_percent=%.6g%% avg_gcell_congestion_percent=%.6g%% p1_effective_over_gcells=%d p1_effective_excess_demand=%.6g positive_capacity_gcells=%d total_overflow=%.6g max_overflow=%.6g max_overflow_edge=(l=%d,x=%d,y=%d) zero_capacity_overflow=%.6g zero_capacity_max_overflow=%.6g zero_capacity_overflow_edges=%d positive_capacity_total_overflow=%.6g positive_capacity_max_overflow=%.6g overfull_edges=%d routable_edges=%d wirelength_dbu=%.6g wirelength_um=%.6g via_count=%d ordinary_via_count=%d route_active_edges=%llu route_wire_edges=%llu route_via_edges=%llu route_hbt_edges=%llu\n",
               routing.ace1_congestion_percent, routing.ace2_congestion_percent,
               routing.ace5_congestion_percent, routing.ace1_edge_count,
               routing.ace2_edge_count, routing.ace5_edge_count,
               routing.max_gcell_congestion_percent,
               routing.aggregate_max_gcell_congestion_percent,
               routing.die_local_max_gcell_congestion_percent,
               routing.die_direction_max_gcell_congestion_percent,
               routing.average_gcell_congestion_percent,
               routing.p1_effective_over_target_gcell_count,
               routing.p1_effective_over_target_excess_demand,
               routing.positive_capacity_gcell_count, routing.total_overflow,
               routing.max_overflow, routing.max_overflow_edge_layer,
               routing.max_overflow_edge_x, routing.max_overflow_edge_y,
               routing.zero_capacity_overflow,
               routing.zero_capacity_max_overflow,
               routing.zero_capacity_overflow_edge_count,
               routing.positive_capacity_total_overflow,
               routing.positive_capacity_max_overflow,
               routing.overfull_edge_count,
               routing.routable_edge_count,
               route_cost.wirelength_dbu,
               route_cost.wirelength_um,
               route_cost.via_count,
               route_cost.ordinary_via_count,
               route_cost.active_demand_edges,
               route_cost.wire_edges,
               route_cost.via_edges,
               route_cost.hbt_edges);
    }
    printf("    [phase metrics per-die-overflow] contract=official_edge_sum valid=%d",
           routing.per_die_overflow_valid ? 1 : 0);
    for (size_t die = 0; die < routing.per_die_overflow.size(); ++die) {
        const auto &terms = routing.per_die_overflow[die];
        const double share = routing.per_die_overflow_global.total() > 1e-12
            ? 100.0 * terms.total() /
                  routing.per_die_overflow_global.total()
            : 0.0;
        printf(" die%zu=(positive=%.6g,zero=%.6g,total=%.6g,share=%.6g%%)",
               die, terms.positive_capacity_excess,
               terms.zero_capacity_excess, terms.total(), share);
    }
    printf(" global=(positive=%.6g,zero=%.6g,total=%.6g) closure_delta=%.6g\n",
           routing.per_die_overflow_global.positive_capacity_excess,
           routing.per_die_overflow_global.zero_capacity_excess,
           routing.per_die_overflow_global.total(),
           routing.per_die_overflow_global.total() - routing.total_overflow);
    if (routing.top_gcell_congestion_edge_count > 0) {
        printf("    [top gcell congestion]");
        for (int i = 0; i < routing.top_gcell_congestion_edge_count; ++i) {
            const auto &e = routing.top_gcell_congestion_edges[i];
            printf(" #%d=(%.6g%%,gcell=(x=%d,y=%d),d=%.6g,c=%.6g",
                   i + 1, 100.0 * e.ratio, e.x, e.y, e.demand, e.capacity);
            if (e.layer < 0) {
                printf(",agg=%.6g%%,die=%.6g%%,die_dir=%.6g%%",
                       100.0 * e.aggregate_ratio, 100.0 * e.die_ratio,
                       100.0 * e.die_direction_ratio);
                if (e.worst_die >= 0)
                    printf(",worst_die=%d,worst_dir=%s,die_dir_d=%.6g,die_dir_c=%.6g",
                           e.worst_die,
                           e.worst_direction == 0 ? "H" :
                               (e.worst_direction == 1 ? "V" : "NA"),
                           e.die_demand, e.die_capacity);
            }
            printf(")");
        }
        printf("\n");
        report_top_gcell_die_breakdown(routing);
        report_top_gcell_net_contributors(routing);
    }
    if (route_segment_append_fail_count > 0)
        printf("    [warn] route segment append failures=%llu\n", route_segment_append_fail_count);
    fflush(stdout);
}

void finish_nets(vector<int> &finished_nets) {
    for(auto _net_id : finished_nets) {
        int _ = nets[_net_id].original_net_id;
        if(--db::nets[_].unfinished_subnet_count == 0) nets2output.push(_);

    }
}

void report_hybrid_abstract_status(const char *phase) {
    if (!three_d_enabled || three_d_layer_to_die == nullptr || NET_NUM <= 0)
        return;
    hostSynchronize();

    struct AbstractLayerAgg {
        double demand = 0.0;
        double capacity = 0.0;
        double total_overflow = 0.0;
        double max_overflow = 0.0;
        int edges = 0;
    };
    int max_die = 0;
    for (int l = 0; l < L; ++l) max_die = max(max_die, three_d_layer_to_die[l]);
    vector<AbstractLayerAgg> die_agg(max_die + 1);

    vector<float> demand_cpu(TOTAL_GRID_SIZE, 0.0f);
    vector<float> capacity_cpu(TOTAL_GRID_SIZE, 0.0f);
    hostCopy(demand_cpu.data(), demand, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(capacity_cpu.data(), capacity, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
        GridCoord gc = IDX_decode(idx);
        if (gc.l < 0 || gc.l >= L) continue;
        int die = three_d_layer_to_die[gc.l];
        if (die < 0 || die >= (int)die_agg.size()) continue;
        double cap = (double)capacity_cpu[idx];
        if (cap <= 0.001) continue;
        double dem = max(0.0, (double)demand_cpu[idx]);
        double ov = max(0.0, dem - cap);
        die_agg[die].demand += dem;
        die_agg[die].capacity += cap;
        die_agg[die].total_overflow += ov;
        die_agg[die].max_overflow = max(die_agg[die].max_overflow, ov);
        die_agg[die].edges++;
    }

    AbstractLayerAgg hbt_agg;
    double hbt_reserved = 0.0;
    double hbt_selected = 0.0;
    int hbt_overfull_sites = 0;
    int hbt_active_sites = 0;
    int hbt_under_target_sites = 0;
    int hbt_in_target_sites = 0;
    int hbt_over_target_sites = 0;
    int hbt_max_site_occupancy = 0;
    if (three_d_hbt_edge_legal != nullptr && three_d_hbt_edge_capacity != nullptr) {
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            if (!three_d_hbt_edge_legal[idx]) continue;
            double cap = (double)three_d_hbt_edge_capacity[idx];
            double dem = three_d_hbt_edge_demand != nullptr
                       ? max(0.0, (double)three_d_hbt_edge_demand[idx]) : 0.0;
            double res = hbt_pending_reservation_cpu(idx);
            int selected_count = three_d_hbt_site_net_count != nullptr
                               ? max(0, three_d_hbt_site_net_count[idx]) : 0;
            double used = hbt_effective_usage_cpu(idx, dem);
            double ov = max(0.0, used - cap);
            hbt_agg.demand += used;
            hbt_agg.capacity += cap;
            hbt_agg.total_overflow += ov;
            hbt_agg.max_overflow = max(hbt_agg.max_overflow, ov);
            hbt_reserved += res;
            hbt_selected += (double)selected_count;
            hbt_agg.edges++;
            if (ov > 1e-9) hbt_overfull_sites++;
            if (selected_count > 0) {
                hbt_active_sites++;
                hbt_max_site_occupancy = max(hbt_max_site_occupancy, selected_count);
                double util = cap > 0.001 ? (double)selected_count / cap : 1.0e100;
                if (util < (double)HBT_SITE_TARGET_UTIL_LOW - 1e-9)
                    hbt_under_target_sites++;
                else if (util <= (double)HBT_SITE_TARGET_UTIL_HIGH + 1e-9)
                    hbt_in_target_sites++;
                else
                    hbt_over_target_sites++;
            }
        }
    }

    long long abstract_nets = 0;
    long long multi_die_nets = 0;
    long long abstract_terminals = 0;
    long long abstract_intra_edges = 0;
    long long abstract_hbt_edges = 0;
    long long hbt_candidates = 0;
    long long selected_hbt = 0;
    long long selected_l = 0, selected_z = 0, selected_3bend = 0;
    double selected_cost = 0.0;
    for (const auto &net : nets) {
        if (net.hybrid_abstract_terminals.empty() && net.hbt_edge_candidates.empty())
            continue;
        abstract_nets++;
        if (net.hybrid_abstract_active_die_count > 1) multi_die_nets++;
        abstract_terminals += (long long)net.hybrid_abstract_terminals.size();
        for (const auto &edge : net.hybrid_abstract_edges) {
            if (edge.kind == 1) abstract_hbt_edges++;
            else abstract_intra_edges++;
        }
        hbt_candidates += (long long)net.hybrid_abstract_candidate_count;
        selected_hbt += (long long)net.hybrid_abstract_selected_hbt_count;
        selected_l += net.hybrid_abstract_selected_pattern_count[0];
        selected_z += net.hybrid_abstract_selected_pattern_count[1];
        selected_3bend += net.hybrid_abstract_selected_pattern_count[2];
        selected_cost += net.hybrid_abstract_selected_cost;
    }

    printf("    [3d-abstract] phase=%s nets=%lld multi_die_nets=%lld terminals=%lld abstract_edges=(intra=%lld,hbt=%lld) hbt_candidates=%lld selected_hbt=%lld selected_pattern=(L=%lld,Z=%lld,bend3=%lld) avg_selected_cost=%.6g\n",
           phase != nullptr ? phase : "unknown",
           abstract_nets, multi_die_nets, abstract_terminals,
           abstract_intra_edges, abstract_hbt_edges, hbt_candidates,
           selected_hbt, selected_l, selected_z, selected_3bend,
           selected_hbt > 0 ? selected_cost / (double)selected_hbt : 0.0);
    if (three_d_abstract_die_count > 0) {
        printf("    [3d-abstract-reserve] abstract_layers=(dies=%d,HBT=1,total=%d) reserved_paths=%llu reserved_segments=%llu selected_attach_pattern=(L=%llu,Z=%llu,bend3=%llu) rsmt_edges=%llu attach_edges=%llu detour_edges=%llu reserve_cost=(rsmt=%.6g,attach=%.6g,detour=%.6g)\n",
               three_d_abstract_die_count,
               three_d_abstract_die_count + 1,
               (unsigned long long)three_d_abstract_reserved_paths,
               (unsigned long long)three_d_abstract_reserved_segments,
               (unsigned long long)three_d_abstract_selected_l,
               (unsigned long long)three_d_abstract_selected_z,
               (unsigned long long)three_d_abstract_selected_3bend,
               (unsigned long long)three_d_abstract_rsmt_edges,
               (unsigned long long)three_d_abstract_hbt_attach_edges,
               (unsigned long long)three_d_abstract_hbt_detour_edges,
               three_d_abstract_rsmt_cost,
               three_d_abstract_hbt_attach_cost,
               three_d_abstract_hbt_detour_cost);
    }
    printf("    [3d-pre-abstract-layer-seed] nets=%llu feasible=%llu fallback=%llu assigned_nodes=%llu paired_hbt_nodes=%llu die_nodes=(bottom=%llu,top=%llu)\n",
           (unsigned long long)three_d_layer_assignment_net_count,
           (unsigned long long)three_d_layer_assignment_feasible_count,
           (unsigned long long)three_d_layer_assignment_fallback_count,
           (unsigned long long)three_d_layer_assignment_assigned_nodes,
           (unsigned long long)three_d_layer_assignment_paired_hbt_nodes,
           (unsigned long long)three_d_layer_assignment_bottom_nodes,
           (unsigned long long)three_d_layer_assignment_top_nodes);
    printf("    [3d-die-local-assign] nets=%llu feasible=%llu fallback=%llu components=%llu boundary_stitches=%llu\n",
           (unsigned long long)three_d_die_local_assignment_net_count,
           (unsigned long long)three_d_die_local_assignment_feasible_count,
           (unsigned long long)three_d_die_local_assignment_fallback_count,
           (unsigned long long)three_d_die_local_assignment_components,
           (unsigned long long)three_d_die_local_assignment_boundary_stitches);
    printf("    [3d-die-local] nets=%llu terminals=(bottom=%llu,top=%llu) hbt_boundaries=(bottom=%llu,top=%llu) rsmt_edges=(bottom=%llu,top=%llu)\n",
           (unsigned long long)three_d_die_local_problem_net_count,
           (unsigned long long)three_d_die_local_problem_bottom_terminals,
           (unsigned long long)three_d_die_local_problem_top_terminals,
           (unsigned long long)three_d_die_local_problem_bottom_hbt_boundaries,
           (unsigned long long)three_d_die_local_problem_top_hbt_boundaries,
           (unsigned long long)three_d_die_local_problem_bottom_edges,
           (unsigned long long)three_d_die_local_problem_top_edges);
    for (int die = 0; die < (int)die_agg.size(); ++die) {
        const auto &a = die_agg[die];
        double cong = a.capacity > 0.0 ? 100.0 * a.demand / a.capacity : 0.0;
        printf("    [3d-abstract-map] layer=%s die=%d edges=%d demand=%.6g capacity=%.6g congestion_percent=%.6g total_overflow=%.6g max_overflow=%.6g\n",
               die == 0 ? "bottom" : (die == 1 ? "top" : "die"),
               die, a.edges, a.demand, a.capacity, cong,
               a.total_overflow, a.max_overflow);
    }
    double hbt_cong = hbt_agg.capacity > 0.0 ? 100.0 * hbt_agg.demand / hbt_agg.capacity : 0.0;
    double hbt_underuse = hbt_agg.capacity > 0.0
        ? max(0.0, (double)HBT_BUDGET_TARGET_UTIL * hbt_agg.capacity - hbt_agg.demand)
        : 0.0;
    printf("    [3d-abstract-map] layer=HBT edges=%d occupancy=%.6g pending_reservation=%.6g selected=%.6g capacity=%.6g congestion_percent=%.6g total_overflow=%.6g max_overflow=%.6g overfull_sites=%d active_sites=%d target_sites=(under=%d,in=%d,over=%d) max_site_occupancy=%d target_band=[%.2f,%.2f] target_underuse=%.6g\n",
           hbt_agg.edges, hbt_agg.demand, hbt_reserved, hbt_selected, hbt_agg.capacity,
           hbt_cong, hbt_agg.total_overflow, hbt_agg.max_overflow,
           hbt_overfull_sites, hbt_active_sites, hbt_under_target_sites,
           hbt_in_target_sites, hbt_over_target_sites, hbt_max_site_occupancy,
           HBT_SITE_TARGET_UTIL_LOW, HBT_SITE_TARGET_UTIL_HIGH, hbt_underuse);
    fflush(stdout);
}

void report_paired_hbt_assignment_consistency(const char *phase,
                                             bool include_route_observed) {
    if (!three_d_enabled || NET_NUM <= 0 || TOTAL_GRID_SIZE <= 0)
        return;
    hostSynchronize();
    long long selected_total = 0;
    long long selected_legal = 0;
    long long selected_invalid = 0;
    unordered_set<string> selected_keys;
    bool compare_initial_hbt_to_route =
        include_route_observed && !three_d_backend_hbt_reselection_active;
    if (include_route_observed)
        selected_keys.reserve((size_t)max(0, three_d_paired_hbt_assignment_total) * 2 + 1024);
    int net_limit = min(NET_NUM, (int)nets.size());
    for (int net_id = 0; net_id < net_limit; ++net_id) {
        for (const auto &cand : nets[net_id].selected_hbt_edges) {
            selected_total++;
            if (cand.lower_l < 0 || cand.lower_l + 1 >= L) {
                selected_invalid++;
                continue;
            }
            int ux = cand.upper_x >= 0 ? cand.upper_x
                                       : getHBTEdgeUpperX(cand.lower_l, cand.x, cand.y);
            int uy = cand.upper_y >= 0 ? cand.upper_y
                                       : getHBTEdgeUpperY(cand.lower_l, cand.x, cand.y);
            if (!isLegalOffsetHBTEdge(cand.lower_l, cand.x, cand.y, ux, uy)) {
                selected_invalid++;
                continue;
            }
            selected_legal++;
            if (compare_initial_hbt_to_route) {
                selected_keys.insert(hbt_assignment_key_string(
                    paired_hbt_scope_net_id_cpu(net_id),
                    cand.lower_l, cand.x, cand.y,
                    cand.lower_l + 1, ux, uy));
            }
        }
    }

    long long route_observed = 0;
    long long route_observed_extra = 0;
    long long route_missing_selected = 0;
    if (include_route_observed) {
        unordered_set<string> observed_keys;
        observed_keys.reserve(selected_keys.size() * 2 + 1024);
        for (int net_id = 0; net_id < net_limit; ++net_id) {
            int pin_begin = pin_cnt_sum_cpu[net_id];
            int pin_end = pin_cnt_sum_cpu[net_id + 1];
            int pin_cnt = pin_end - pin_begin;
            if (pin_cnt <= 0) continue;
            int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
            int hi = clamp_route_head_cpu(net_routes, pin_cnt);
            for (int i = 1; i + 1 < hi; i += 2) {
                observe_paired_hbt_crossings_for_route_pair_cpu(
                    net_id, net_routes[i], net_routes[i + 1], observed_keys);
            }
        }
        route_observed = (long long)observed_keys.size();
        if (compare_initial_hbt_to_route) {
            for (const auto &key : observed_keys)
                if (!selected_keys.count(key)) route_observed_extra++;
            for (const auto &key : selected_keys)
                if (!observed_keys.count(key)) route_missing_selected++;
        }
    }

    printf("    [3d-paired-hbt-consistency] phase=%s selected_total=%lld selected_legal=%lld selected_invalid=%lld paired_table_entries=%d site_table_entries=%d route_observed=%lld missing_selected=%lld extra_observed=%lld include_routes=%d backend_movable=%d\n",
           phase != nullptr ? phase : "unknown",
           selected_total,
           selected_legal,
           selected_invalid,
           three_d_paired_hbt_assignment_total,
           three_d_hbt_site_assignment_total,
           route_observed,
           route_missing_selected,
           route_observed_extra,
           include_route_observed ? 1 : 0,
           three_d_backend_hbt_reselection_active ? 1 : 0);
    fflush(stdout);
}

static inline string csv_quote_string(const string &value) {
    bool quote = false;
    for (char ch : value) {
        if (ch == ',' || ch == '"' || ch == '\n' || ch == '\r') {
            quote = true;
            break;
        }
    }
    if (!quote) return value;
    string out = "\"";
    for (char ch : value) {
        if (ch == '"') out += "\"\"";
        else out.push_back(ch);
    }
    out.push_back('"');
    return out;
}


static inline const char *hybrid_pattern_name_cpu(int pattern_kind) {
    if (pattern_kind == 0) return "L";
    if (pattern_kind == 1) return "Z";
    if (pattern_kind == 2) return "bend3";
    return "unknown";
}

static inline string int_list_to_csv_cell_cpu(const vector<int> &values,
                                              bool db_layer_output = false) {
    std::ostringstream oss;
    for (int i = 0; i < (int)values.size(); ++i) {
        if (i) oss << ';';
        oss << (db_layer_output ? values[i] + 1 : values[i]);
    }
    return oss.str();
}

void dump_framework_flow_state(const string &output_prefix) {
    if (!three_d_enabled || NET_NUM <= 0)
        return;
    hostSynchronize();

    const string hbt_path = output_prefix + ".framework_hbt_plan.csv";
    const string die_path = output_prefix + ".framework_die_local.csv";
    const string abstract_path = output_prefix + ".framework_abstract_edges.csv";
    ofstream hbt_out(hbt_path);
    ofstream die_out(die_path);
    ofstream abstract_out(abstract_path);
    if (!hbt_out.good() || !die_out.good() || !abstract_out.good()) {
        fprintf(stderr,
                "[3d-framework-dump] failed to open csv outputs: %s %s %s\n",
                hbt_path.c_str(), die_path.c_str(), abstract_path.c_str());
        return;
    }

    auto net_display_name = [] (int net_id) {
        if (net_id < 0 || net_id >= (int)nets.size()) return string("net_") + to_string(net_id);
        int original_net_id = nets[net_id].original_net_id;
        return (original_net_id >= 0 && original_net_id < (int)db::nets.size())
            ? db::nets[original_net_id].name : string("subnet_") + to_string(net_id);
    };
    auto original_id = [] (int net_id) {
        return (net_id >= 0 && net_id < (int)nets.size())
            ? nets[net_id].original_net_id : -1;
    };
    auto pos_x = [] (int pos2D) {
        return pos2D >= 0 ? XY_KEY_x(pos2D) : -1;
    };
    auto pos_y = [] (int pos2D) {
        return pos2D >= 0 ? XY_KEY_y(pos2D) : -1;
    };

    hbt_out
        << "net_id,original_net_id,net_name,hbt_index,"
        << "lower_layer,lower_x,lower_y,upper_layer,upper_x,upper_y,"
        << "pattern_kind,pattern_name,cost,intra_cost,hbt_cost,congestion_cost,"
        << "hbt_opportunity_cost,hbt_search_hint,"
        << "hbt_access_wire_cost,hbt_access_wire_available,"
        << "hbt_site_scarcity_cost,hbt_site_scarcity_available,"
        << "hbt_ordinary_via_shadow_cost,hbt_ordinary_via_shadow_available,"
        << "hbt_timing_cost,hbt_timing_available,"
        << "hbt_drt_proxy_cost,hbt_drt_proxy_available,"
        << "materialize\n";
    die_out
        << "net_id,original_net_id,net_name,die,layers,"
        << "terminal_count,hbt_boundary_count,rsmt_edge_count,assigned_node_count,"
        << "terminals,hbt_boundaries,layer_assignment_ready\n";
    abstract_out
        << "net_id,original_net_id,net_name,edge_index,kind,pattern_kind,pattern_name,cost,"
        << "from_terminal,from_abstract_layer,from_die,from_full_layer,from_x,from_y,from_is_pin,from_is_hbt,"
        << "to_terminal,to_abstract_layer,to_die,to_full_layer,to_x,to_y,to_is_pin,to_is_hbt\n";

    long long hbt_rows = 0;
    long long die_rows = 0;
    long long abstract_rows = 0;
    const int net_limit = min(NET_NUM, (int)nets.size());
    for (int net_id = 0; net_id < net_limit; ++net_id) {
        const auto &net = nets[net_id];
        string name = net_display_name(net_id);
        int orig = original_id(net_id);

        for (int i = 0; i < (int)net.selected_hbt_edges.size(); ++i) {
            const auto &cand = net.selected_hbt_edges[i];
            int upper_x = cand.upper_x >= 0 ? cand.upper_x
                                            : getHBTEdgeUpperX(cand.lower_l, cand.x, cand.y);
            int upper_y = cand.upper_y >= 0 ? cand.upper_y
                                            : getHBTEdgeUpperY(cand.lower_l, cand.x, cand.y);
            hbt_out << net_id << ',' << orig << ',' << csv_quote_string(name) << ','
                    << i << ','
                    << cand.lower_l + 1 << ',' << cand.x << ',' << cand.y << ','
                    << cand.upper_l + 1 << ',' << upper_x << ',' << upper_y << ','
                    << cand.abstract_pattern_kind << ','
                    << hybrid_pattern_name_cpu(cand.abstract_pattern_kind) << ','
                    << cand.cost << ',' << cand.abstract_intra_cost << ','
                    << cand.abstract_hbt_cost << ',' << cand.abstract_congestion_cost << ','
                    << cand.abstract_hbt_opportunity_cost << ','
                    << cand.abstract_hbt_search_hint << ','
                    << cand.abstract_hbt_access_wire_cost << ','
                    << (cand.abstract_hbt_access_wire_available ? 1 : 0) << ','
                    << cand.abstract_hbt_site_scarcity_cost << ','
                    << (cand.abstract_hbt_site_scarcity_available ? 1 : 0) << ','
                    << cand.abstract_hbt_ordinary_via_shadow_cost << ','
                    << (cand.abstract_hbt_ordinary_via_shadow_available ? 1 : 0) << ','
                    << cand.abstract_hbt_timing_cost << ','
                    << (cand.abstract_hbt_timing_available ? 1 : 0) << ','
                    << cand.abstract_hbt_drt_proxy_cost << ','
                    << (cand.abstract_hbt_drt_proxy_available ? 1 : 0) << ','
                    << (cand.materialize ? 1 : 0) << '\n';
            hbt_rows++;
        }

        for (const auto &problem : net.die_local_problems) {
            die_out << net_id << ',' << orig << ',' << csv_quote_string(name) << ','
                    << problem.die << ','
                    << csv_quote_string(int_list_to_csv_cell_cpu(problem.layers, true)) << ','
                    << problem.terminal_pos2d.size() << ','
                    << problem.hbt_boundary_pos2d.size() << ','
                    << problem.rsmt_edges.size() << ','
                    << problem.assigned_skeleton_nodes.size() << ','
                    << csv_quote_string(int_list_to_csv_cell_cpu(problem.terminal_pos2d)) << ','
                    << csv_quote_string(int_list_to_csv_cell_cpu(problem.hbt_boundary_pos2d)) << ','
                    << (problem.layer_assignment_ready ? 1 : 0) << '\n';
            die_rows++;
        }

        for (int edge_idx = 0; edge_idx < (int)net.hybrid_abstract_edges.size(); ++edge_idx) {
            const auto &edge = net.hybrid_abstract_edges[edge_idx];
            auto write_terminal = [&] (int terminal_idx) {
                if (terminal_idx < 0 ||
                    terminal_idx >= (int)net.hybrid_abstract_terminals.size()) {
                    abstract_out << terminal_idx << ",-1,-1,-1,-1,-1,0,0";
                    return;
                }
                const auto &t = net.hybrid_abstract_terminals[terminal_idx];
                abstract_out << terminal_idx << ','
                             << t.abstract_layer << ','
                             << t.die << ','
                             << (t.full_l >= 0 ? t.full_l + 1 : -1) << ','
                             << pos_x(t.pos2D) << ','
                             << pos_y(t.pos2D) << ','
                             << (t.is_pin ? 1 : 0) << ','
                             << (t.is_paired_hbt ? 1 : 0);
            };
            abstract_out << net_id << ',' << orig << ',' << csv_quote_string(name) << ','
                         << edge_idx << ',' << edge.kind << ','
                         << edge.pattern_kind << ','
                         << hybrid_pattern_name_cpu(edge.pattern_kind) << ','
                         << edge.cost << ',';
            write_terminal(edge.from_terminal);
            abstract_out << ',';
            write_terminal(edge.to_terminal);
            abstract_out << '\n';
            abstract_rows++;
        }
    }

    printf("    [3d-framework-dump] hbt_rows=%lld die_rows=%lld abstract_edge_rows=%lld prefix=%s\n",
           hbt_rows, die_rows, abstract_rows, output_prefix.c_str());
}

void output_nets() {
    auto route_output_env = [] (const char *name) -> string {
        const char *value = getenv(name);
        return value == nullptr ? string() : string(value);
    };
    auto lowercase_ascii = [] (string value) {
        for (char &ch : value) {
            if (ch >= 'A' && ch <= 'Z') ch = char(ch - 'A' + 'a');
        }
        return value;
    };
    auto ends_with_case_insensitive = [&] (const string &value, const string &suffix) {
        if (value.size() < suffix.size()) return false;
        string tail = value.substr(value.size() - suffix.size());
        return lowercase_ascii(tail) == lowercase_ascii(suffix);
    };
    string route_guide_format = lowercase_ascii(route_output_env("MYGR_ROUTE_GUIDE_FORMAT"));
    bool output_openroad_guide =
        route_guide_format == "openroad" ||
        route_guide_format == "openroad-guide" ||
        route_guide_format == "taiwei" ||
        route_guide_format == "taiwei3d" ||
        route_guide_format == "taiwei-openroad" ||
        route_guide_format == "guide" ||
        route_guide_format == "route.guide" ||
        (route_guide_format.empty() &&
         (ends_with_case_insensitive(OUTPUT_FILE_PATH, ".guide") ||
          ends_with_case_insensitive(OUTPUT_FILE_PATH, ".route.guide")));
    // Embedded flow (OUTPUT_FILE_PATH cleared, sink = /dev/null): the guide OpenROAD writes comes from F3dgrCommitter -> GlobalRouter::saveGuides,
    // so this function never builds guide boxes.  When a task-3 REPORT switch is set, build them anyway (output goes to /dev/null) so the
    // counters see the boxes graph::coalesceGuideBoxes would give (approximation of the live guide).  All switches off: unchanged.
    if (!output_openroad_guide && OUTPUT_FILE_PATH.empty()) {
        auto on = [] (const char *n) { const char *e = getenv(n); return e != nullptr && atoi(e) > 0; };
        if (on("MYGR_GUIDE_PINCOVER_REPORT") || on("MYGR_PASS_REPORT") || on("MYGR_CLIP_PROXY_REPORT"))
            output_openroad_guide = true;
    }
    if (route_guide_format == "segment" ||
        route_guide_format == "segments" ||
        route_guide_format == "mygr") {
        output_openroad_guide = false;
    }
    string route_guide_layer_map = lowercase_ascii(route_output_env("MYGR_ROUTE_GUIDE_LAYER_MAP"));
    auto parse_route_guide_origin = [&] (const char *name) {
        string value = route_output_env(name);
        if (value.empty()) return 0;
        try {
            size_t consumed = 0;
            long long parsed = stoll(value, &consumed);
            if (consumed != value.size() || parsed < INT_MIN || parsed > INT_MAX)
                throw out_of_range("guide origin");
            return (int)parsed;
        } catch (...) {
            throw runtime_error(string("invalid ") + name + "='" + value + "'");
        }
    };
    const int route_guide_origin_x = parse_route_guide_origin("MYGR_ROUTE_GUIDE_ORIGIN_X");
    const int route_guide_origin_y = parse_route_guide_origin("MYGR_ROUTE_GUIDE_ORIGIN_Y");
    string route_segment_sidecar_path = route_output_env("MYGR_ROUTE_SEGMENT_SIDECAR");
    FILE *route_segment_sidecar = nullptr;
    if (!route_segment_sidecar_path.empty()) {
        route_segment_sidecar = fopen(route_segment_sidecar_path.c_str(), "w");
        if (route_segment_sidecar == nullptr)
            throw runtime_error("failed to open MYGR_ROUTE_SEGMENT_SIDECAR='" +
                                route_segment_sidecar_path + "'");
    }
    int serialized_output_db_net_id = -1;
    const string openroad_solution_path =
        route_output_env("MYGR_OPENROAD_SOLUTION");
    const bool capture_openroad_solution =
        f3dgr::api::solutionCaptureEnabled();
    const bool build_openroad_solution =
        capture_openroad_solution || !openroad_solution_path.empty();
    static string openroad_solution_accumulator_path;
    static f3dgr::api::Solution openroad_solution_accumulator;
    f3dgr::api::Solution openroad_solution;
    f3dgr::api::ValidationContext openroad_solution_context;
    int openroad_solution_sharing_nets = 0;
    int openroad_solution_negative_slack_sharing_nets = 0;
    if (build_openroad_solution) {
        if (capture_openroad_solution) {
            openroad_solution = f3dgr::api::takeCapturedSolution();
        } else if (openroad_solution_accumulator_path != openroad_solution_path) {
            openroad_solution_accumulator_path = openroad_solution_path;
            openroad_solution_accumulator = {};
        } else {
            openroad_solution = std::move(openroad_solution_accumulator);
        }
        openroad_solution_context.layer_to_die.assign(db::L + 1, -1);
        const auto &cfg = threed::g_three_d_config;
        for (int db_layer = 0; db_layer < db::L; ++db_layer) {
            int die = 0;
            if (cfg.enabled &&
                db_layer < (int)cfg.layer_to_die.size())
                die = cfg.layer_to_die[db_layer];
            openroad_solution_context.layer_to_die[db_layer + 1] = die;
        }
    }
    unordered_map<int, unordered_set<int>> serialized_hbt_site_net_owners;
    if (route_guide_layer_map.empty()) {
        if (route_guide_format == "taiwei" ||
            route_guide_format == "taiwei3d" ||
            route_guide_format == "taiwei-openroad")
            route_guide_layer_map = "taiwei3d";
        else if (route_guide_format.empty() && output_openroad_guide &&
                 three_d_enabled && three_d_layer_to_die != nullptr)
            route_guide_layer_map = "taiwei3d";
        else
            route_guide_layer_map = output_openroad_guide ? "openroad" : "db";
    }
    vector<string> explicit_route_guide_layer_names;
    {
        string explicit_names = route_output_env("MYGR_ROUTE_GUIDE_LAYER_NAMES");
        if (!explicit_names.empty()) {
            stringstream ss(explicit_names);
            string item;
            while (getline(ss, item, ',')) explicit_route_guide_layer_names.push_back(item);
        }
    }
    auto write_int_segment = [&] (int num) {
        if(num == 0) {
            putc_unlocked('0', out_segments_file);
        } else {
            static char temp[20];
            int len = 0;
            while(num) temp[len++] = num % 10, num /= 10;
            for(int i = len - 1; i >= 0; i--) putc_unlocked('0' + temp[i], out_segments_file);
        }
    };
    auto write_string_segment = [&] (const string &value) {
        for (char e : value) putc_unlocked(e, out_segments_file);
    };
    auto metal_name_as_openroad = [&] (const string &name) {
        string lower = lowercase_ascii(name);
        const string metal_prefix = "metal";
        if (lower.rfind(metal_prefix, 0) == 0 &&
            lower.size() > metal_prefix.size()) {
            bool all_digits = true;
            for (size_t i = metal_prefix.size(); i < lower.size(); ++i) {
                if (lower[i] < '0' || lower[i] > '9') {
                    all_digits = false;
                    break;
                }
            }
            if (all_digits)
                return string("M") + name.substr(metal_prefix.size());
        }
        return name;
    };
    auto taiwei3d_layer_name = [&] (int l) {
        if (l <= 0) return string("M1");
        int route_l = l - 1;
        if (!three_d_enabled || three_d_layer_to_die == nullptr ||
            route_l < 0 || route_l >= L) {
            return string("M") + to_string(l + 1);
        }
        int die = three_d_layer_to_die[route_l];
        int die_layer_ordinal = 0;
        for (int prev = 0; prev < route_l; ++prev)
            if (three_d_layer_to_die[prev] == die) die_layer_ordinal++;
        if (die <= 0)
            return string("M") + to_string(die_layer_ordinal + 2);
        return string("M") + to_string(die_layer_ordinal + 1) + "_m";
    };
    auto output_layer_name = [&] (int l) {
        if (l >= 0 && l < (int)explicit_route_guide_layer_names.size() &&
            !explicit_route_guide_layer_names[l].empty())
            return explicit_route_guide_layer_names[l];
        if (route_guide_layer_map == "taiwei3d")
            return taiwei3d_layer_name(l);
        if (l < 0 || l >= (int)db::layers.size())
            return string("M") + to_string(max(0, l) + 1);
        if (route_guide_layer_map == "db" ||
            route_guide_layer_map == "none")
            return db::layers[l].name;
        return metal_name_as_openroad(db::layers[l].name);
    };
    auto grid_len_at = [] (const vector<int> &grid_len,
                           const vector<int> &edge_len,
                           int idx) {
        if (idx >= 0 && idx < (int)grid_len.size() && grid_len[idx] > 0)
            return grid_len[idx];
        if (idx >= 0 && idx < (int)edge_len.size() && edge_len[idx] > 0)
            return edge_len[idx];
        if (!edge_len.empty()) return edge_len.back();
        return db::max_grid_len > 0 ? db::max_grid_len : 1;
    };
    auto grid_box_low = [&] (bool is_x, int idx) {
        const auto &centers = is_x ? db::x_grid_center : db::y_grid_center;
        const auto &grid_len = is_x ? db::x_grid_len : db::y_grid_len;
        const auto &edge_len = is_x ? db::x_edge_len : db::y_edge_len;
        if (idx < 0 || idx >= (int)centers.size()) return 0;
        int len = grid_len_at(grid_len, edge_len, idx);
            return (is_x ? route_guide_origin_x : route_guide_origin_y) +
                   centers[idx] - len / 2;
    };
    auto grid_box_high = [&] (bool is_x, int idx) {
        return grid_box_low(is_x, idx) +
               grid_len_at(is_x ? db::x_grid_len : db::y_grid_len,
                           is_x ? db::x_edge_len : db::y_edge_len,
                           idx);
    };
    vector<f3dgr::GuideBox> pending_openroad_guide_boxes;
    // Report-only counters (default off): MYGR_GUIDE_PINCOVER_REPORT=1 -> [pin-cover], MYGR_PASS_REPORT=1 -> [pass-report] (inv-10261056-03 items 2, 7).
    const bool rep_pincover = std::getenv("MYGR_GUIDE_PINCOVER_REPORT") && std::atoi(std::getenv("MYGR_GUIDE_PINCOVER_REPORT")) > 0;
    const bool rep_pass = std::getenv("MYGR_PASS_REPORT") && std::atoi(std::getenv("MYGR_PASS_REPORT")) > 0;
    long long pc_pins = 0, pc_uncovered = 0, pc_cells = 0, pc_cells_uncovered = 0, pc_boxes_total = 0;
    // metal1-3 EXACT by layer name (db layer index is 0-based into db::layers; map_db_layer_to_route_layer maps db 0 and 1 both to route 0, so
    // "index <= 2" is only right if db::layers[0..2] are metal1..3 -- check the names instead of assuming).
    vector<char> pc_is_m13((size_t)db::L + 1, 0);
    for (int dl = 0; dl < (int)db::layers.size() && dl <= db::L; ++dl) {
        const string nm = lowercase_ascii(db::layers[dl].name);
        if (nm.size() > 5 && nm.rfind("metal", 0) == 0) { const int k = atoi(nm.c_str() + 5); pc_is_m13[(size_t)dl] = (k >= 1 && k <= 3); }
    }
    vector<long long> pass_rects((size_t)db::L + 1, 0), pass_hbt((size_t)db::L + 1, 0);
    vector<array<int, 4>> net_hbt_pts;  // x, y, lower db layer, upper db layer of every die-crossing via of the current net
    long long openroad_guide_boxes_before_coalesce = 0;
    long long openroad_guide_boxes_after_coalesce = 0;
    const bool guide_layer_cons = [] {
        const char *e = std::getenv("MYGR_GUIDE_LAYER_CONS");
        return e != nullptr && std::atoi(e) != 0;
    }();
    long long guide_layer_cons_joints = 0, guide_layer_cons_fixed = 0, guide_layer_cons_skipped = 0;
    auto emit_openroad_guide_box = [&] (
        int x0, int y0, int x1, int y1, int l) {
        int xl = min(x0, x1);
        int xh = max(x0, x1);
        int yl = min(y0, y1);
        int yh = max(y0, y1);
        write_int_segment(grid_box_low(true, xl));
        putc_unlocked(' ', out_segments_file);
        write_int_segment(grid_box_low(false, yl));
        putc_unlocked(' ', out_segments_file);
        write_int_segment(grid_box_high(true, xh));
        putc_unlocked(' ', out_segments_file);
        write_int_segment(grid_box_high(false, yh));
        putc_unlocked(' ', out_segments_file);
        write_string_segment(output_layer_name(l));
        putc_unlocked('\n', out_segments_file);
    };
    auto write_openroad_guide_box = [&] (
        int x0, int y0, int x1, int y1, int l) {
        pending_openroad_guide_boxes.push_back(
            {min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), l});
    };
    vector<f3dgr::api::GraphEdgeInput> *openroad_solution_edges = nullptr;
    auto write_single_segment = [&] (int x0, int y0, int l0, int x1, int y1, int l1) {
        if (l0 >= 0 && l0 < db::L && l1 >= 0 && l1 < db::L) {
            int route_l0 = map_db_layer_to_route_layer(l0);
            int route_l1 = map_db_layer_to_route_layer(l1);
            if (IDX_in_bounds(route_l0, x0, y0) &&
                IDX_in_bounds(route_l1, x1, y1)) {
                int p0 = IDX(route_l0, x0, y0);
                int p1 = IDX(route_l1, x1, y1);
                if (p0 != p1 && route_pair_geometry_legal_cpu(p0, p1)) {
                    if (serialized_output_db_net_id >= 0) {
                        vector<pair<int, double>> hbt_deltas;
                        int illegal_hbt_steps = 0;
                        int zero_cap_hbt_steps = 0;
                        vector<int> segment_path = {p0, p1};
                        if (build_path_hbt_deltas_cpu(
                                segment_path, 1.0, hbt_deltas,
                                illegal_hbt_steps, zero_cap_hbt_steps)) {
                            for (const auto &delta : hbt_deltas) {
                                if (delta.first >= 0 &&
                                    delta.first < TOTAL_GRID_SIZE &&
                                    delta.second > 1e-12)
                                    serialized_hbt_site_net_owners[
                                        delta.first].insert(
                                            serialized_output_db_net_id);
                            }
                        }
                    }
                }
            }
        }
        if (route_segment_sidecar != nullptr) {
            string layer0 = output_layer_name(l0);
            string layer1 = output_layer_name(l1);
            fprintf(route_segment_sidecar, "%d %d %s %d %d %s\n",
                    route_guide_origin_x + db::x_grid_center[x0],
                    route_guide_origin_y + db::y_grid_center[y0],
                    layer0.c_str(),
                    route_guide_origin_x + db::x_grid_center[x1],
                    route_guide_origin_y + db::y_grid_center[y1],
                    layer1.c_str());
        }
        if (openroad_solution_edges != nullptr) {
            f3dgr::api::GraphEdgeKind kind =
                l0 == l1 ? f3dgr::api::GraphEdgeKind::Wire
                         : f3dgr::api::GraphEdgeKind::Via;
            int hbt_site_id = -1;
            if (l0 != l1 && abs(l0 - l1) == 1) {
                const int lower_db_layer = min(l0, l1);
                const int lower_route_layer = lower_db_layer - 1;
                if (lower_route_layer >= 0 &&
                    lower_route_layer + 1 < L &&
                    isDieCrossingAdjacent(lower_route_layer,
                                          lower_route_layer + 1)) {
                    kind = f3dgr::api::GraphEdgeKind::Hbt;
                    const int lower_x = l0 == lower_db_layer ? x0 : x1;
                    const int lower_y = l0 == lower_db_layer ? y0 : y1;
                    if (IDX_in_bounds(lower_route_layer, lower_x, lower_y))
                        hbt_site_id =
                            IDX(lower_route_layer, lower_x, lower_y);
                }
            }
            openroad_solution_edges->push_back(
                {{l0 + 1, x0, y0},
                 {l1 + 1, x1, y1},
                 kind,
                 hbt_site_id,
                 ""});
        }
        if (output_openroad_guide) {
            if (rep_pass && l0 != l1 && abs(l0 - l1) == 1) {
                const int lower_db = min(l0, l1), lower_route = lower_db - 1;
                if (lower_route >= 0 && lower_route + 1 < L && isDieCrossingAdjacent(lower_route, lower_route + 1))
                    net_hbt_pts.push_back({x0, y0, lower_db, lower_db + 1});
            }
            if (l0 == l1) {
                write_openroad_guide_box(x0, y0, x1, y1, l0);
                return;
            }
            int step = l1 >= l0 ? 1 : -1;
            for (int l = l0; l != l1 + step; l += step) {
                if (l == l0)
                    write_openroad_guide_box(x0, y0, x0, y0, l);
                else if (l == l1)
                    write_openroad_guide_box(x1, y1, x1, y1, l);
                else
                    write_openroad_guide_box(x0, y0, x0, y0, l);
            }
            return;
        }
        write_int_segment(db::x_grid_center[x0]);
        putc_unlocked(' ', out_segments_file);
        write_int_segment(db::y_grid_center[y0]);
        putc_unlocked(' ', out_segments_file);
        for(auto e : db::layers[l0].name) putc_unlocked(e, out_segments_file);
        putc_unlocked(' ', out_segments_file);
        write_int_segment(db::x_grid_center[x1]);
        putc_unlocked(' ', out_segments_file);
        write_int_segment(db::y_grid_center[y1]);
        putc_unlocked(' ', out_segments_file);
        for(auto e : db::layers[l1].name) putc_unlocked(e, out_segments_file);
        putc_unlocked('\n', out_segments_file);
    };
    if (LOG) {
        printf("    [route-output-format] format=%s layer_map=%s path=%s\n",
               output_openroad_guide ? "openroad-guide" : "mygr-segment",
               route_guide_layer_map.c_str(),
               OUTPUT_FILE_PATH.c_str());
        fflush(stdout);
    }

    unordered_map<string, int> output_paired_hbt_remaining;
    long long output_suppressed_unselected_hbt = 0;
    long long output_suppressed_duplicate_hbt = 0;
    long long output_suppressed_capacity_hbt = 0;
    int output_last_hbt_filter_reason = 0;
    // 0=none/allowed, 1=unselected/illegal, 2=duplicate, 3=site capacity
    vector<unsigned char> output_allowed_die;
    auto output_hbt_edge_key = [] (
        int lower_l,
        int lower_x,
        int lower_y,
        int upper_x,
        int upper_y) {
        return to_string(lower_l) + "," + to_string(lower_x) + "," +
               to_string(lower_y) + "," + to_string(upper_x) + "," +
               to_string(upper_y);
    };
    auto output_layer_allowed = [&] (int route_l) {
        if (!three_d_enabled || !ENABLE_3D_PAIRED_HBT_ASSIGNMENT)
            return true;
        if (three_d_backend_hbt_reselection_active) return true;
        if (three_d_layer_to_die == nullptr || route_l < 0 || route_l >= L)
            return false;
        int die = three_d_layer_to_die[route_l];
        if (die < 0 || die >= (int)output_allowed_die.size()) return true;
        return output_allowed_die.empty() || output_allowed_die[die] != 0;
    };
    auto output_consume_paired_hbt = [&] (
        int lower_l,
        int lower_x,
        int lower_y,
        int upper_x,
        int upper_y) {
        output_last_hbt_filter_reason = 0;
        if (!three_d_enabled)
            return true;
        if (!isDieCrossingAdjacent(lower_l, lower_l + 1))
            return true;
        if (!isLegalOffsetHBTEdge(lower_l, lower_x, lower_y, upper_x, upper_y)) {
            output_suppressed_unselected_hbt++;
            output_last_hbt_filter_reason = 1;
            return false;
        }
        unordered_map<string, int>::iterator fixed_it =
            output_paired_hbt_remaining.end();
        if (ENABLE_3D_PAIRED_HBT_ASSIGNMENT &&
            !three_d_backend_hbt_reselection_active) {
            string key = output_hbt_edge_key(lower_l, lower_x, lower_y,
                                             upper_x, upper_y);
            fixed_it = output_paired_hbt_remaining.find(key);
            if (fixed_it == output_paired_hbt_remaining.end()) {
                output_suppressed_unselected_hbt++;
                output_last_hbt_filter_reason = 1;
                return false;
            }
            if (fixed_it->second <= 0) {
                output_suppressed_duplicate_hbt++;
                output_last_hbt_filter_reason = 2;
                return false;
            }
        }
        int site_idx = IDX(lower_l, lower_x, lower_y);
        double site_capacity = site_idx >= 0 && site_idx < TOTAL_GRID_SIZE &&
                               three_d_hbt_edge_capacity != nullptr
            ? max(0.0, (double)three_d_hbt_edge_capacity[site_idx])
            : 0.0;
        auto owner_it = serialized_hbt_site_net_owners.find(site_idx);
        bool already_owned_by_net =
            owner_it != serialized_hbt_site_net_owners.end() &&
            serialized_output_db_net_id >= 0 &&
            owner_it->second.count(serialized_output_db_net_id) > 0;
        size_t distinct_owners = owner_it != serialized_hbt_site_net_owners.end()
            ? owner_it->second.size() : 0;
        if (!already_owned_by_net &&
            distinct_owners + 1 >
                (size_t)max(0, (int)floor(site_capacity + 1e-9))) {
            output_suppressed_capacity_hbt++;
            output_last_hbt_filter_reason = 3;
            return false;
        }
        if (fixed_it != output_paired_hbt_remaining.end()) fixed_it->second--;
        return true;
    };
    auto write_checked_same_xy_via_segment = [&] (
        int x,
        int y,
        int l0,
        int l1) -> bool {
        int lower_arg = min(l0, l1);
        int lower_l = lower_arg - 1;
        int l0_route = l0 - 1;
        int l1_route = l1 - 1;
        if ((l0_route >= 0 && l0_route < L && !output_layer_allowed(l0_route)) ||
            (l1_route >= 0 && l1_route < L && !output_layer_allowed(l1_route))) {
            output_last_hbt_filter_reason = 1;
            return false;
        }
        if (lower_l >= 0 && lower_l + 1 < L &&
            isDieCrossingAdjacent(lower_l, lower_l + 1) &&
            !output_consume_paired_hbt(lower_l, x, y, x, y))
            return false;
        write_single_segment(x, y, l0, x, y, l1);
        return true;
    };

    auto write_route = [&] (int pos0, int pos1) {
        if(pos0 > pos1) swap(pos0, pos1);
        if(pos0 == pos1) return; // Skip degenerate zero-length wire segments.
        GridCoord _gc0 = IDX_decode(pos0), _gc1 = IDX_decode(pos1);
        int x0 = _gc0.x, y0 = _gc0.y, z0 = _gc0.l + 1;
        int x1 = _gc1.x, y1 = _gc1.y, z1 = _gc1.l + 1;
        auto fail_illegal_segment = [&] (const char *why) {
            fprintf(stderr,
                    "[route-output-check] illegal segment: %s | (%d,%d,%d)->(%d,%d,%d) pos=(%d,%d)\n",
                    why, x0, y0, z0, x1, y1, z1, pos0, pos1);
            assert(0);
        };
        if(z1 != z0){
            if (x0 != x1 || y0 != y1) {
                bool offset_hbt = (_gc1.l == _gc0.l + 1) &&
                    isDieCrossingAdjacent(_gc0.l, _gc1.l) &&
                    isLegalOffsetHBTEdge(_gc0.l, x0, y0, x1, y1);
                if (!offset_hbt) fail_illegal_segment("non-vertical via shape");
                int lower_l = min(_gc0.l, _gc1.l);
                int lower_x = (_gc0.l == lower_l) ? x0 : x1;
                int lower_y = (_gc0.l == lower_l) ? y0 : y1;
                int upper_x = (_gc0.l == lower_l) ? x1 : x0;
                int upper_y = (_gc0.l == lower_l) ? y1 : y0;
                if (!output_consume_paired_hbt(lower_l, lower_x, lower_y,
                                              upper_x, upper_y))
                    return;
                write_single_segment(x0, y0, z0, x1, y1, z1);
                return;
            }
            for(int i = z0; i < z1; i++){
                if (!write_checked_same_xy_via_segment(x0, y0, i, i + 1) &&
                    output_last_hbt_filter_reason != 0)
                    break;
            }
        }
        else{
            if (!output_layer_allowed(_gc0.l)) return;
            int dx = abs(x1 - x0), dy = abs(y1 - y0);
            if (dx > 0 && dy > 0) fail_illegal_segment("non-manhattan same-layer segment");
            int layer_dir = db::layers[z0].dir;
            bool horizontal = (dy == 0 && dx > 0);
            bool vertical = (dx == 0 && dy > 0);
            bool dir_ok = (layer_dir == 0 && horizontal) || (layer_dir == 1 && vertical);
            if (!dir_ok) fail_illegal_segment("layer direction mismatch");
            { GridCoord _a = IDX_decode(pos0), _b = IDX_decode(pos1);
            write_single_segment(_a.x, _a.y, _a.l + 1, _b.x, _b.y, _b.l + 1); }
        }
    };
    auto write_db_route = [&] (int pos0, int pos1) {
        if(pos0 > pos1) swap(pos0, pos1);
        if(pos0 == pos1) return;
        auto d0 = layer_index::decode_node(pos0, X, Y);
        auto d1 = layer_index::decode_node(pos1, X, Y);
        if(d0.z != d1.z) {
            if (d0.x != d1.x || d0.y != d1.y) return;
            for(int l = min(d0.z, d1.z); l < max(d0.z, d1.z); ++l) {
                if (!write_checked_same_xy_via_segment(d0.x, d0.y, l, l + 1) &&
                    output_last_hbt_filter_reason != 0)
                    break;
            }
        } else {
            int l0_route = d0.z - 1;
            if (l0_route >= 0 && l0_route < L && !output_layer_allowed(l0_route))
                return;
            write_single_segment(d0.x, d0.y, d0.z, d1.x, d1.y, d1.z);
        }
    };
    while(!nets2output.empty()) {
        int _ = nets2output.front();
        nets2output.pop();
        serialized_output_db_net_id = _;
        pending_openroad_guide_boxes.clear();
        net_hbt_pts.clear();
        vector<f3dgr::api::GraphEdgeInput> net_openroad_solution_edges;
        if (build_openroad_solution) {
            net_openroad_solution_edges.reserve(256);
            openroad_solution_edges = &net_openroad_solution_edges;
        }
        output_paired_hbt_remaining.clear();
        int output_max_die = 0;
        if (three_d_enabled && three_d_layer_to_die != nullptr) {
            for (int l = 0; l < L; ++l)
                output_max_die = max(output_max_die, three_d_layer_to_die[l]);
        }
        output_allowed_die.assign(max(1, output_max_die + 1), 0);
        bool output_has_allowed_die = false;
        auto mark_output_die = [&] (int route_l) {
            if (!three_d_enabled || three_d_layer_to_die == nullptr ||
                route_l < 0 || route_l >= L)
                return;
            int die = three_d_layer_to_die[route_l];
            if (die < 0) return;
            if (die >= (int)output_allowed_die.size())
                output_allowed_die.resize(die + 1, 0);
            output_allowed_die[die] = 1;
            output_has_allowed_die = true;
        };
        auto for_each_output_db_pin = [&] (auto &&fn) {
            unordered_set<int> seen_pin_db;
            seen_pin_db.reserve(
                (db::nets[_].pins.size() +
                 db::nets[_].validation_pins.size()) * 2 + 1);
            for (auto pin_db_encoded : db::nets[_].pins)
                if (seen_pin_db.insert(pin_db_encoded).second)
                    fn(pin_db_encoded);
            for (auto pin_db_encoded : db::nets[_].validation_pins)
                if (seen_pin_db.insert(pin_db_encoded).second)
                    fn(pin_db_encoded);
        };
        for_each_output_db_pin([&] (int pin_db_encoded) {
            if (pin_db_encoded < 0) return;
            auto pd = layer_index::decode_node(pin_db_encoded, X, Y);
            mark_output_die(map_db_layer_to_route_layer(pd.z));
        });
        if (ENABLE_3D_PAIRED_HBT_ASSIGNMENT && three_d_enabled &&
            !three_d_backend_hbt_reselection_active) {
            for (auto net_id : db::nets[_].subnets) {
                if (net_id < 0 || net_id >= (int)nets.size()) continue;
                for (const auto &cand : nets[net_id].selected_hbt_edges) {
                    if (cand.lower_l < 0 || cand.lower_l + 1 >= L) continue;
                    int upper_x = cand.upper_x >= 0
                        ? cand.upper_x
                        : getHBTEdgeUpperX(cand.lower_l, cand.x, cand.y);
                    int upper_y = cand.upper_y >= 0
                        ? cand.upper_y
                        : getHBTEdgeUpperY(cand.lower_l, cand.x, cand.y);
                    if (!isLegalOffsetHBTEdge(cand.lower_l, cand.x, cand.y,
                                              upper_x, upper_y))
                        continue;
                    string key = output_hbt_edge_key(cand.lower_l, cand.x,
                                                     cand.y, upper_x, upper_y);
                    output_paired_hbt_remaining[key]++;
                    mark_output_die(cand.lower_l);
                    mark_output_die(cand.lower_l + 1);
                }
            }
        }
        if (!output_has_allowed_die)
            fill(output_allowed_die.begin(), output_allowed_die.end(), 1);
        for(auto e : db::nets[_].name) putc_unlocked(e, out_segments_file);
        putc_unlocked('\n', out_segments_file);
        putc_unlocked('(', out_segments_file);
        putc_unlocked('\n', out_segments_file);
        if (route_segment_sidecar != nullptr) {
            fprintf(route_segment_sidecar, "%s\n(\n", db::nets[_].name.c_str());
        }
        // Serialization is a pure projection of the committed routing state.
        // It must not add pin stubs, HBT access vias or connectivity segments.
        for (int i = 0; i + 1 < (int)db::nets[_].extra_routes.size(); i += 2) {
            write_db_route(db::nets[_].extra_routes[i],
                           db::nets[_].extra_routes[i + 1]);
        }
        for (auto net_id : db::nets[_].subnets) {
            int *net_routes =
                routes + pin_cnt_sum_cpu[net_id] * ROUTE_PER_PIN;
            assert(net_routes[0] <
                   ROUTE_PER_PIN *
                       (pin_cnt_sum_cpu[net_id + 1] -
                        pin_cnt_sum_cpu[net_id]));
            for (int j = 1; j + 1 < net_routes[0]; j += 2) {
                int pos0 = min(net_routes[j], net_routes[j + 1]);
                int pos1 = max(net_routes[j], net_routes[j + 1]);
                write_route(pos0, pos1);
            }
        }
        if (build_openroad_solution &&
            !net_openroad_solution_edges.empty()) {
            f3dgr::api::NetGraphInput solution_input;
            solution_input.original_net_id = _;
            solution_input.original_net_name = db::nets[_].name;
            solution_input.input_is_presplit =
                db::nets[_].input_is_presplit;
            const auto &dbnet = db::nets[_];
            const auto &pin_names = dbnet.pin_names;
            const auto &pin_groups = dbnet.pin_access_groups;
            const auto &preferred_access = dbnet.preferred_pin_access;
            const auto &committed_access = dbnet.committed_pin_access;
            if (pin_names.size() != pin_groups.size()) {
                throw runtime_error(
                    "F3DGR OpenROAD solution requires terminal names aligned "
                    "with pin access groups for net '" + db::nets[_].name +
                    "'");
            }
            if ((!preferred_access.empty() &&
                 preferred_access.size() != pin_groups.size()) ||
                (!committed_access.empty() &&
                 committed_access.size() != pin_groups.size())) {
                throw runtime_error(
                    "F3DGR OpenROAD solution requires preferred/committed "
                    "access metadata aligned with pin access groups for net '" +
                    dbnet.name + "'");
            }
            auto decode_terminal_access = [&] (
                int encoded,
                const char *kind) -> f3dgr::api::GridPoint {
                const long long encoded_limit =
                    (long long)db::L * (long long)X * (long long)Y;
                if (encoded < 0 || encoded >= encoded_limit) {
                    throw runtime_error(
                        "F3DGR OpenROAD solution has an invalid " +
                        string(kind) + " access point for net '" +
                        dbnet.name + "'");
                }
                auto point = layer_index::decode_node(encoded, X, Y);
                return {point.z + 1, point.x, point.y};
            };
            auto has_m1_m2_boundary_extra_route = [&] (
                int m1_access) {
                const auto m1 = layer_index::decode_node(m1_access, X, Y);
                if (m1.z != 0 || db::L < 2) return true;
                const int m2_access =
                    layer_index::encode_node(1, m1.pos2D, X, Y);
                for (size_t route = 0;
                     route + 1 < dbnet.extra_routes.size(); route += 2) {
                    const int first = dbnet.extra_routes[route];
                    const int second = dbnet.extra_routes[route + 1];
                    if ((first == m1_access && second == m2_access) ||
                        (first == m2_access && second == m1_access))
                        return true;
                }
                return false;
            };
            solution_input.terminals.reserve(pin_names.size());
            for (size_t pin_index = 0;
                 pin_index < pin_names.size(); ++pin_index) {
                f3dgr::api::TerminalInput terminal;
                terminal.name = pin_names[pin_index];
                terminal.is_driver = pin_index == 0;
                for (int encoded : pin_groups[pin_index]) {
                    terminal.access_points.push_back(
                        decode_terminal_access(encoded, "candidate"));
                }
                auto assign_access_metadata = [&] (
                    const vector<int> &metadata,
                    const char *kind,
                    std::optional<f3dgr::api::GridPoint> &destination) {
                    if (metadata.empty() || metadata[pin_index] < 0)
                        return;
                    const int encoded = metadata[pin_index];
                    if (find(pin_groups[pin_index].begin(),
                             pin_groups[pin_index].end(), encoded) ==
                        pin_groups[pin_index].end()) {
                        throw runtime_error(
                            "F3DGR OpenROAD solution " + string(kind) +
                            " access point is outside terminal AP group for "
                            "net '" + dbnet.name + "' terminal '" +
                            terminal.name + "'");
                    }
                    destination = decode_terminal_access(encoded, kind);
                };
                assign_access_metadata(
                    preferred_access, "preferred",
                    terminal.preferred_access_point);
                assign_access_metadata(
                    committed_access, "committed",
                    terminal.committed_access_point);
                if (!committed_access.empty() &&
                    committed_access[pin_index] >= 0) {
                    const auto committed_db = layer_index::decode_node(
                        committed_access[pin_index], X, Y);
                    if (committed_db.z == 0 &&
                        !has_m1_m2_boundary_extra_route(
                            committed_access[pin_index])) {
                        throw runtime_error(
                            "F3DGR OpenROAD solution committed M1 access has "
                            "no matching M1-to-M2 extra route for net '" +
                            dbnet.name + "' terminal '" + terminal.name +
                            "'");
                    }
                }
                solution_input.terminals.push_back(std::move(terminal));
            }
            solution_input.edges = std::move(net_openroad_solution_edges);
            f3dgr::api::BuildResult built =
                f3dgr::api::buildNetSolution(
                    solution_input, openroad_solution_context);
            if (!built.issues.empty() || !built.net.has_value()) {
                // Fail closed, but leave enough generic evidence to diagnose
                // AP/serialization mismatches without rerunning under a
                // testcase-specific debugger.  This is intentionally emitted
                // only on a typed-solution failure.
                auto edge_contains_point = [] (
                    const f3dgr::api::GraphEdgeInput &edge,
                    const f3dgr::api::GridPoint &point) {
                    if (edge.kind == f3dgr::api::GraphEdgeKind::Hbt)
                        return point == edge.begin || point == edge.end;
                    const int dl = edge.end.layer - edge.begin.layer;
                    const int dx = edge.end.x - edge.begin.x;
                    const int dy = edge.end.y - edge.begin.y;
                    const int dimensions =
                        (dl != 0) + (dx != 0) + (dy != 0);
                    if (dimensions != 1) return false;
                    return point.layer >= min(edge.begin.layer,
                                              edge.end.layer) &&
                           point.layer <= max(edge.begin.layer,
                                              edge.end.layer) &&
                           point.x >= min(edge.begin.x, edge.end.x) &&
                           point.x <= max(edge.begin.x, edge.end.x) &&
                           point.y >= min(edge.begin.y, edge.end.y) &&
                           point.y <= max(edge.begin.y, edge.end.y);
                };
                fprintf(stderr,
                        "[openroad-solution-diagnostic] net=%s terminals=%zu edges=%zu\n",
                        solution_input.original_net_name.c_str(),
                        solution_input.terminals.size(),
                        solution_input.edges.size());
                const size_t terminal_limit =
                    min<size_t>(solution_input.terminals.size(), 32);
                for (size_t ti = 0; ti < terminal_limit; ++ti) {
                    const auto &terminal = solution_input.terminals[ti];
                    bool terminal_covered = false;
                    long long nearest_endpoint_distance = LLONG_MAX;
                    f3dgr::api::GridPoint nearest_begin;
                    f3dgr::api::GridPoint nearest_end;
                    for (const auto &access : terminal.access_points) {
                        for (const auto &edge : solution_input.edges) {
                            terminal_covered = terminal_covered ||
                                edge_contains_point(edge, access);
                            auto endpoint_distance = [&] (
                                const f3dgr::api::GridPoint &endpoint) {
                                return llabs((long long)access.layer -
                                             endpoint.layer) +
                                       llabs((long long)access.x - endpoint.x) +
                                       llabs((long long)access.y - endpoint.y);
                            };
                            long long distance = min(
                                endpoint_distance(edge.begin),
                                endpoint_distance(edge.end));
                            if (distance < nearest_endpoint_distance) {
                                nearest_endpoint_distance = distance;
                                nearest_begin = edge.begin;
                                nearest_end = edge.end;
                            }
                        }
                    }
                    if (terminal_covered) continue;
                    fprintf(stderr,
                            "[openroad-solution-diagnostic] uncovered terminal_index=%zu name=%s aps=",
                            ti, terminal.name.c_str());
                    for (const auto &access : terminal.access_points)
                        fprintf(stderr, "(%d,%d,%d)", access.layer,
                                access.x, access.y);
                    fprintf(stderr,
                            " nearest_endpoint_distance=%lld nearest_edge=(%d,%d,%d)->(%d,%d,%d)\n",
                            nearest_endpoint_distance,
                            nearest_begin.layer, nearest_begin.x,
                            nearest_begin.y, nearest_end.layer,
                            nearest_end.x, nearest_end.y);
                }
                string message = "cannot build typed OpenROAD solution for net '" +
                    db::nets[_].name + "'";
                for (size_t issue_index = 0;
                     issue_index < built.issues.size() && issue_index < 4;
                     ++issue_index) {
                    message += " | " + built.issues[issue_index].code + ": " +
                        built.issues[issue_index].message;
                }
                throw runtime_error(message);
            }
            if (built.net->sharing_mode ==
                f3dgr::api::SharingMode::BorrowOtherDie) {
                openroad_solution_sharing_nets++;
                if (db::nets[_].wns < 0.0 || db::nets[_].tns < 0.0)
                    openroad_solution_negative_slack_sharing_nets++;
            }
            openroad_solution.nets.push_back(std::move(*built.net));
        }
        openroad_solution_edges = nullptr;
        if (output_openroad_guide) {
            openroad_guide_boxes_before_coalesce +=
                (long long)pending_openroad_guide_boxes.size();
            vector<f3dgr::GuideBox> merged_boxes =
                f3dgr::coalesceGuideBoxes(pending_openroad_guide_boxes);
            pc_boxes_total += (long long)merged_boxes.size();
            if (guide_layer_cons) {
                // T3-3 MYGR_GUIDE_LAYER_CONS=1 (DRT GuideProcessor.cpp:521/344
                // behaviour). Joint = two guides of one net on the same die whose
                // rectangles overlap in 2D, layers >= 2 apart, and some layer in
                // between has no guide on the joint cell: DRT would add that
                // stack itself. Add the missing 1x1 guides on those layers.
                vector<f3dgr::GuideBox> extra;
                if (merged_boxes.size() <= 2000) {
                    auto die_of = [&] (int l) {
                        const int rl = map_db_layer_to_route_layer(l);
                        return (rl >= 0 && three_d_layer_to_die != nullptr) ? three_d_layer_to_die[rl] : 0;
                    };
                    for (size_t a = 0; a < merged_boxes.size(); ++a)
                        for (size_t b = a + 1; b < merged_boxes.size(); ++b) {
                            const auto &A = merged_boxes[a], &B = merged_boxes[b];
                            if (std::abs(A.layer - B.layer) < 2 || die_of(A.layer) != die_of(B.layer)) continue;
                            const int xl = max(A.x_lo, B.x_lo), xh = min(A.x_hi, B.x_hi);
                            const int yl = max(A.y_lo, B.y_lo), yh = min(A.y_hi, B.y_hi);
                            if (xl > xh || yl > yh) continue;
                            bool missing = false;
                            for (int l = min(A.layer, B.layer) + 1; l < max(A.layer, B.layer); ++l) {
                                bool covered = false;
                                for (const auto &C : merged_boxes)
                                    if (C.layer == l && C.x_lo <= xl && xl <= C.x_hi &&
                                        C.y_lo <= yl && yl <= C.y_hi) { covered = true; break; }
                                for (const auto &C : extra)
                                    if (C.layer == l && C.x_lo == xl && C.y_lo == yl) covered = true;
                                if (!covered) { extra.push_back({xl, yl, xl, yl, l}); missing = true; }
                            }
                            if (missing) { ++guide_layer_cons_joints; ++guide_layer_cons_fixed; }
                        }
                } else ++guide_layer_cons_skipped;
                if (!extra.empty()) {
                    merged_boxes.insert(merged_boxes.end(), extra.begin(), extra.end());
                    merged_boxes = f3dgr::coalesceGuideBoxes(merged_boxes);
                }
            }
            openroad_guide_boxes_after_coalesce +=
                (long long)merged_boxes.size();
            for (const auto &box : merged_boxes)
                emit_openroad_guide_box(
                    box.x_lo, box.y_lo, box.x_hi, box.y_hi, box.layer);
            if (rep_pass)
                for (const auto &box : merged_boxes) {
                    if (box.layer < 0 || box.layer > db::L) continue;
                    ++pass_rects[(size_t)box.layer];
                    for (const auto &h : net_hbt_pts)
                        if ((box.layer == h[2] || box.layer == h[3]) && h[0] >= box.x_lo && h[0] <= box.x_hi &&
                            h[1] >= box.y_lo && h[1] <= box.y_hi) { ++pass_hbt[(size_t)box.layer]; break; }
                }
            if (rep_pincover && db::nets[_].pin_access_groups.size() >= 2) {
                const auto &groups = db::nets[_].pin_access_groups;
                for (size_t k = 0; k < groups.size(); ++k) {
                    if (groups[k].empty()) continue;
                    ++pc_pins;
                    // GRT has no pin access points (pin access runs after GRT, ignores guides): the pin-shape GCells are the router's
                    // encoded pin cells (any pin-layer rect overlapping the GCell).  Covered = some such GCell holds a guide rect on metal1-3.
                    bool covered = false;
                    for (int enc : groups[k]) {
                        const auto node = layer_index::decode_node(enc, X, Y);
                        bool cell_covered = false;
                        for (const auto &box : merged_boxes)
                            if (box.layer >= 0 && box.layer < (int)pc_is_m13.size() && pc_is_m13[(size_t)box.layer] && node.x >= box.x_lo && node.x <= box.x_hi &&
                                node.y >= box.y_lo && node.y <= box.y_hi) { cell_covered = true; break; }
                        ++pc_cells;
                        if (!cell_covered) ++pc_cells_uncovered;
                        covered = covered || cell_covered;
                    }
                    if (!covered) ++pc_uncovered;
                }
            }
        }
        putc_unlocked(')', out_segments_file);
        putc_unlocked('\n', out_segments_file);
        if (route_segment_sidecar != nullptr)
            fprintf(route_segment_sidecar, ")\n");
    }
    serialized_output_db_net_id = -1;
    if (output_openroad_guide) {
        if (rep_pincover)
            printf("    [pin-cover] stage=output_nets boxes_total=%lld pins=%lld pins_uncovered=%lld pin_gcells=%lld pin_gcells_uncovered=%lld def=pin_shape_gcell_without_metal1-3_guide_rect(by layer name)\n", pc_boxes_total, pc_pins, pc_uncovered, pc_cells, pc_cells_uncovered);
        if (rep_pass)
            for (int dbl = 0; dbl <= db::L; ++dbl) {
                if (!pass_rects[(size_t)dbl]) continue;
                const int rl = dbl - 1;
                const int die = rl >= 0 && rl < L && three_d_layer_to_die != nullptr ? three_d_layer_to_die[rl] : 0;
                printf("    [pass-report] die=%d layer=%d guide_rects=%lld hbt_adjacent=%lld\n", die, dbl, pass_rects[(size_t)dbl], pass_hbt[(size_t)dbl]);
            }
        report_clip_proxy();
        fflush(stdout);
    }
    if (LOG && output_openroad_guide) {
        printf("    [route-output-guide-coalesce] before=%lld after=%lld removed=%lld\n",
               openroad_guide_boxes_before_coalesce,
               openroad_guide_boxes_after_coalesce,
               openroad_guide_boxes_before_coalesce -
                   openroad_guide_boxes_after_coalesce);
        if (guide_layer_cons)
            printf("    [guide-layer-cons] joints=%lld fixed=%lld skipped_nets=%lld\n",
                   guide_layer_cons_joints, guide_layer_cons_fixed, guide_layer_cons_skipped);
        fflush(stdout);
    }
    if (build_openroad_solution) {
        const auto issues = f3dgr::api::validateSolution(
            openroad_solution, openroad_solution_context);
        if (!issues.empty()) {
            string message = "typed OpenROAD solution failed global validation";
            for (size_t issue_index = 0;
                 issue_index < issues.size() && issue_index < 8;
                 ++issue_index) {
                message += " | " + issues[issue_index].net_name + "/" +
                    issues[issue_index].code + ": " + issues[issue_index].message;
            }
            throw runtime_error(message);
        }
        if (LOG) {
            report_openroad_solution_congestion_by_layer(
                openroad_solution, "final_typed_solution_before_commit");
        }
        if (!openroad_solution_path.empty()) {
            f3dgr::api::writeSolution(openroad_solution,
                                      openroad_solution_path);
        }
        if (LOG) {
            printf("    [openroad-solution] nets=%zu sharing_nets=%d negative_slack_sharing_nets=%d path=%s\n",
                   openroad_solution.nets.size(),
                   openroad_solution_sharing_nets,
                   openroad_solution_negative_slack_sharing_nets,
                   openroad_solution_path.c_str());
            fflush(stdout);
        }
        if (capture_openroad_solution)
            f3dgr::api::storeCapturedSolution(std::move(openroad_solution));
        else
            openroad_solution_accumulator = std::move(openroad_solution);
    }
    if (route_segment_sidecar != nullptr) {
        fclose(route_segment_sidecar);
        route_segment_sidecar = nullptr;
    }
    if (LOG && three_d_enabled &&
        (output_suppressed_unselected_hbt > 0 ||
         output_suppressed_duplicate_hbt > 0 ||
         output_suppressed_capacity_hbt > 0)) {
        printf("    [route-output-hbt-filter] suppressed_unselected=%lld suppressed_duplicate=%lld suppressed_capacity=%lld\n",
               output_suppressed_unselected_hbt,
               output_suppressed_duplicate_hbt,
               output_suppressed_capacity_hbt);
        fflush(stdout);
    }
    size_t output_hbt_site_net_assignments = 0;
    int output_hbt_overfull_sites = 0;
    long long output_hbt_total_overflow = 0;
    int output_hbt_max_site_demand = 0;
    for (const auto &entry : serialized_hbt_site_net_owners) {
        int site_idx = entry.first;
        int site_demand = (int)entry.second.size();
        output_hbt_site_net_assignments += entry.second.size();
        double site_capacity = site_idx >= 0 &&
                               site_idx < TOTAL_GRID_SIZE &&
                               three_d_hbt_edge_capacity != nullptr
            ? max(0.0, (double)three_d_hbt_edge_capacity[site_idx])
            : 0.0;
        output_hbt_max_site_demand =
            max(output_hbt_max_site_demand, site_demand);
        int overflow = max(
            0, site_demand - (int)floor(site_capacity + 1e-9));
        if (overflow <= 0) continue;
        output_hbt_overfull_sites++;
        output_hbt_total_overflow += overflow;
    }
    if (LOG || output_hbt_overfull_sites > 0) {
        printf("    [route-output-hbt-capacity] distinct_sites=%zu assignments=%zu overfull_sites=%d total_overflow=%lld max_site_demand=%d\n",
               serialized_hbt_site_net_owners.size(),
               output_hbt_site_net_assignments,
               output_hbt_overfull_sites, output_hbt_total_overflow,
               output_hbt_max_site_demand);
        fflush(stdout);
    }
    if (output_hbt_overfull_sites > 0) {
        if (out_segments_file != nullptr) fflush(out_segments_file);
        fprintf(stderr,
                "[route-output-hbt-capacity] hard failure: overfull_sites=%d total_overflow=%lld max_site_demand=%d\n",
                output_hbt_overfull_sites, output_hbt_total_overflow,
                output_hbt_max_site_demand);
        fflush(stderr);
        exit(2);
    }
}

} // namespace graph
#endif  // F3DGR_REPORTING_RUNTIME_EMITTED
#endif  // F3DGR_REPORTING_RUNTIME_PART

#if defined(F3DGR_REPORTING_CANDIDATE_AUDIT_RUNTIME_PART)
// Candidate audit counters, snapshots and summaries.
inline int routingCandidateAuditStageIndex(CandidateStage stage) {
    return static_cast<int>(stage);
}

inline RoutingCandidateAuditCounters* routingCandidateAuditCounterStorage() {
    static RoutingCandidateAuditCounters counters[4];
    return counters;
}

inline void routingCandidateAuditAtomicAdd(
    std::atomic<double>& target,
    double value) {
    double current = target.load(std::memory_order_relaxed);
    while (!target.compare_exchange_weak(
        current, current + value,
        std::memory_order_relaxed, std::memory_order_relaxed)) {}
}

inline void routingCandidateAuditRecordMagnitude(
    std::array<
        std::array<std::atomic<std::uint64_t>,
                   kRoutingCandidateAuditMagnitudeBucketCount>,
        kRoutingCandidateAuditComponentCount>& hist,
    RoutingCandidateAuditComponent component,
    double value,
    std::memory_order order) {
    const std::size_t bucket = routingCandidateAuditMagnitudeBucket(value);
    if (bucket >= kRoutingCandidateAuditMagnitudeBucketCount) return;
    hist[static_cast<std::size_t>(component)][bucket].fetch_add(1, order);
}

inline void recordRoutingCandidateAudit(
    CandidateStage stage,
    const RoutingCandidateDecision& production,
    const RoutingCandidateAuditInput& input,
    const RoutingCandidateAuditResult& audit,
    std::uint64_t audit_cpu_nanoseconds = 0) {
    const int index = routingCandidateAuditStageIndex(stage);
    if (index < 0 || index >= 4) return;
    RoutingCandidateAuditCounters& counters =
        routingCandidateAuditCounterStorage()[index];
    const auto relaxed = std::memory_order_relaxed;
    counters.candidates.fetch_add(1, relaxed);
    const double component_values[] = {
        input.current_delta.total_overflow_delta,
        input.current_delta.ace_delta,
        routingCandidateCostDeltaForStage(input.current_delta, stage),
        input.current_delta.hbt_official_excess_delta,
        input.current_delta.via_resource_delta,
        input.current_delta.local_hbt_potential_delta,
        input.current_delta.max_ratio_delta,
        input.current_delta.max_pressure_delta,
        routingCandidateHistoryDeltaForStage(input.current_delta, stage),
        input.search.available() ? input.search.total()
                                 : std::numeric_limits<double>::quiet_NaN(),
    };
    for (std::size_t component = 0;
         component < kRoutingCandidateAuditComponentCount; ++component) {
        routingCandidateAuditRecordMagnitude(
            counters.component_magnitude,
            static_cast<RoutingCandidateAuditComponent>(component),
            component_values[component], relaxed);
    }
    if (production.accepted)
        counters.current_accepted.fetch_add(1, relaxed);
    if (!routingCandidateDecisionsEqual(
            production, audit.verdicts.current))
        counters.current_mismatch.fetch_add(1, relaxed);
    if (production.accepted !=
        audit.verdicts.total_overflow_first_epsilon.accepted)
        counters.tof_first_disagreement.fetch_add(1, relaxed);
    if (production.accepted != audit.verdicts.no_max_gcell_gate.accepted)
        counters.no_max_disagreement.fetch_add(1, relaxed);
    if (production.accepted !=
        audit.verdicts.no_repeated_via_mixing.accepted)
        counters.no_via_mix_disagreement.fetch_add(1, relaxed);
    if (production.accepted != audit.verdicts.hard_hbt_only.accepted)
        counters.hard_hbt_disagreement.fetch_add(1, relaxed);
    if (audit.search_distance_available) {
        counters.search_distance_available.fetch_add(1, relaxed);
        routingCandidateAuditAtomicAdd(
            counters.search_distance_sum, input.search.total());
    }
    if (audit.hbt_search_hint_available) {
        counters.hbt_search_hint_available.fetch_add(1, relaxed);
        routingCandidateAuditAtomicAdd(
            counters.hbt_search_hint_sum,
            input.search.hbt_search_hint.value);
    }
    if (audit.via_units_available)
        counters.via_units_available.fetch_add(1, relaxed);
    if (audit.hbt_units_available)
        counters.hbt_units_available.fetch_add(1, relaxed);
    if (audit.hbt_site_feasibility_known)
        counters.hbt_site_feasibility_known.fetch_add(1, relaxed);
    if (input.replacement.total_overflow.available)
        counters.replacement_total_overflow_available.fetch_add(1, relaxed);
    if (input.replacement.max_gcell.available)
        counters.replacement_max_gcell_available.fetch_add(1, relaxed);
    if (input.replacement.ace.available)
        counters.replacement_ace_available.fetch_add(1, relaxed);
    if (input.replacement.wirelength.available)
        counters.replacement_wirelength_available.fetch_add(1, relaxed);
    const std::size_t reason_index =
        static_cast<std::size_t>(production.reason);
    if (!production.accepted && reason_index < kCandidateRejectReasonCount)
        counters.current_reject_reasons[reason_index].fetch_add(1, relaxed);
    // Break down AccessRisk into the exact sub-condition(s) that fired.
    // `input.current_delta` is the same delta production evaluated, so this
    // classification matches the gate in evaluateRoutingCandidate().
    if (!production.accepted &&
        production.reason == CandidateRejectReason::AccessRisk) {
        const RoutingCandidateDelta& d = input.current_delta;
        const double tol = 1.0e-9;
        std::uint64_t fired = 0;
        if (!d.physical_access_delta_available) {
            counters.access_risk_unavailable.fetch_add(1, relaxed);
            ++fired;
        }
        if (d.physical_access_new_overfull_cells > 0) {
            counters.access_risk_new_overfull.fetch_add(1, relaxed);
            ++fired;
        }
        if (d.physical_access_worst_utilization_delta > tol) {
            counters.access_risk_worst_utilization.fetch_add(1, relaxed);
            ++fired;
        }
        if (d.physical_access_total_excess_delta > tol) {
            counters.access_risk_total_excess.fetch_add(1, relaxed);
            ++fired;
        }
        if (d.physical_access_convex_energy_delta > tol) {
            counters.access_risk_convex_energy.fetch_add(1, relaxed);
            ++fired;
        }
        if (fired > 1)
            counters.access_risk_multiple.fetch_add(1, relaxed);
    }
    if (production.max_progress) {
        counters.max_progress_candidates.fetch_add(1, relaxed);
        routingCandidateAuditAtomicAdd(
            counters.max_progress_ratio_delta_sum,
            input.current_delta.max_ratio_delta);
        routingCandidateAuditAtomicAdd(
            counters.max_progress_pressure_delta_sum,
            input.current_delta.max_pressure_delta);
        if (input.current_delta.max_ratio_delta < -1.0e-9)
            counters.max_progress_ratio_improved.fetch_add(1, relaxed);
        if (input.current_delta.max_pressure_delta < -1.0e-9)
            counters.max_progress_pressure_improved.fetch_add(1, relaxed);
    }
    if (production.accepted_by_max_gcell)
        counters.accepted_by_max_gcell.fetch_add(1, relaxed);
    if (production.accepted_by_ace)
        counters.accepted_by_ace.fetch_add(1, relaxed);
    if (production.accepted_by_overflow)
        counters.accepted_by_overflow.fetch_add(1, relaxed);
    if (production.accepted_by_wire)
        counters.accepted_by_wire.fetch_add(1, relaxed);
    if (production.accepted_by_history)
        counters.accepted_by_history.fetch_add(1, relaxed);
    if (!production.accepted &&
        production.reason == CandidateRejectReason::ViaRisk &&
        input.replacement.ordinary_via_soft_zero_proxy.available &&
        input.replacement.ordinary_via_soft_zero_proxy.value > 1.0e-9)
        counters.via_zero_proxy_risk_rejects.fetch_add(1, relaxed);
    if (input.ordinary_via_site_counts_available) {
        counters.via_site_counts_available.fetch_add(1, relaxed);
        counters.via_touched_sites_sum.fetch_add(
            static_cast<std::uint64_t>(
                std::max(0, input.ordinary_via_touched_sites)),
            relaxed);
    }
    if (production.accepted) {
        for (std::size_t component = 0;
             component < kRoutingCandidateAuditComponentCount; ++component) {
            routingCandidateAuditRecordMagnitude(
                counters.accepted_component_magnitude,
                static_cast<RoutingCandidateAuditComponent>(component),
                component_values[component], relaxed);
        }
        if (input.replacement.total_overflow.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_total_overflow_delta,
                input.replacement.total_overflow.value);
        if (input.replacement.max_gcell.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_max_gcell_delta,
                input.replacement.max_gcell.value);
        if (input.replacement.ace.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_ace_delta,
                input.replacement.ace.value);
        if (input.replacement.wirelength.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_wirelength_delta,
                input.replacement.wirelength.value);
        if (input.replacement.wire_marginal_proxy.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_wire_marginal_proxy_delta,
                input.replacement.wire_marginal_proxy.value);
        if (input.replacement.ordinary_via_units.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_units_delta,
                input.replacement.ordinary_via_units.value);
        if (input.replacement.ordinary_via_shadow_lower.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_shadow_lower_delta,
                input.replacement.ordinary_via_shadow_lower.value);
        if (input.replacement.ordinary_via_shadow_upper.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_shadow_upper_delta,
                input.replacement.ordinary_via_shadow_upper.value);
        if (input.replacement.ordinary_via_soft_capacity.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_soft_capacity_delta,
                input.replacement.ordinary_via_soft_capacity.value);
        if (input.replacement.ordinary_via_soft_linear.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_soft_linear_delta,
                input.replacement.ordinary_via_soft_linear.value);
        if (input.replacement.ordinary_via_soft_near_full.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_soft_near_full_delta,
                input.replacement.ordinary_via_soft_near_full.value);
        if (input.replacement.ordinary_via_soft_overflow.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_soft_overflow_delta,
                input.replacement.ordinary_via_soft_overflow.value);
        if (input.replacement.ordinary_via_soft_zero_proxy.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_soft_zero_proxy_delta,
                input.replacement.ordinary_via_soft_zero_proxy.value);
        if (input.replacement.ordinary_via_drt_proxy.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_drt_proxy_delta,
                input.replacement.ordinary_via_drt_proxy.value);
        if (input.replacement.ordinary_via_proxy.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_via_proxy_delta,
                input.replacement.ordinary_via_proxy.value);
        if (input.ordinary_via_site_counts_available) {
            counters.accepted_via_touched_sites_sum.fetch_add(
                static_cast<std::uint64_t>(
                    std::max(0, input.ordinary_via_touched_sites)),
                relaxed);
            counters.accepted_via_added_sites_sum.fetch_add(
                static_cast<std::uint64_t>(
                    std::max(0, input.ordinary_via_added_sites)),
                relaxed);
            counters.accepted_via_released_sites_sum.fetch_add(
                static_cast<std::uint64_t>(
                    std::max(0, input.ordinary_via_released_sites)),
                relaxed);
        }
        if (input.replacement.hbt_units.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_units_delta,
                input.replacement.hbt_units.value);
        if (input.replacement.hbt_over_30_percent.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_official_excess_delta,
                input.replacement.hbt_over_30_percent.value);
        if (input.replacement.hbt_local_proxy.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_local_proxy_delta,
                input.replacement.hbt_local_proxy.value);
        if (input.replacement.hbt_opportunity_delta.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_opportunity_delta,
                input.replacement.hbt_opportunity_delta.value);
        if (input.replacement.hbt_access_wire_delta.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_access_wire_delta,
                input.replacement.hbt_access_wire_delta.value);
        if (input.replacement.hbt_ordinary_via_shadow_delta.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_ordinary_via_shadow_delta,
                input.replacement.hbt_ordinary_via_shadow_delta.value);
        if (input.replacement.hbt_ordinary_via_soft_delta.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_ordinary_via_soft_delta,
                input.replacement.hbt_ordinary_via_soft_delta.value);
        if (input.replacement.hbt_site_scarcity_delta.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_site_scarcity_delta,
                input.replacement.hbt_site_scarcity_delta.value);
        if (input.replacement.hbt_timing_delta.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_timing_delta,
                input.replacement.hbt_timing_delta.value);
        if (input.replacement.hbt_drt_proxy_delta.available)
            routingCandidateAuditAtomicAdd(
                counters.accepted_hbt_drt_proxy_delta,
                input.replacement.hbt_drt_proxy_delta.value);
    }
    counters.audit_cpu_nanoseconds.fetch_add(
        audit_cpu_nanoseconds, relaxed);
}

inline RoutingCandidateAuditSnapshot routingCandidateAuditSnapshot(
    CandidateStage stage) {
    RoutingCandidateAuditSnapshot out;
    const int index = routingCandidateAuditStageIndex(stage);
    if (index < 0 || index >= 4) return out;
    RoutingCandidateAuditCounters& counters =
        routingCandidateAuditCounterStorage()[index];
    const auto relaxed = std::memory_order_relaxed;
    out.candidates = counters.candidates.load(relaxed);
    out.current_accepted = counters.current_accepted.load(relaxed);
    out.current_mismatch = counters.current_mismatch.load(relaxed);
    out.tof_first_disagreement =
        counters.tof_first_disagreement.load(relaxed);
    out.no_max_disagreement = counters.no_max_disagreement.load(relaxed);
    out.no_via_mix_disagreement =
        counters.no_via_mix_disagreement.load(relaxed);
    out.hard_hbt_disagreement =
        counters.hard_hbt_disagreement.load(relaxed);
    out.search_distance_available =
        counters.search_distance_available.load(relaxed);
    out.via_units_available = counters.via_units_available.load(relaxed);
    out.hbt_units_available = counters.hbt_units_available.load(relaxed);
    out.hbt_site_feasibility_known =
        counters.hbt_site_feasibility_known.load(relaxed);
    out.replacement_total_overflow_available =
        counters.replacement_total_overflow_available.load(relaxed);
    out.replacement_max_gcell_available =
        counters.replacement_max_gcell_available.load(relaxed);
    out.replacement_ace_available =
        counters.replacement_ace_available.load(relaxed);
    out.replacement_wirelength_available =
        counters.replacement_wirelength_available.load(relaxed);
    for (std::size_t i = 0; i < kCandidateRejectReasonCount; ++i)
        out.current_reject_reasons[i] =
            counters.current_reject_reasons[i].load(relaxed);
    out.access_risk_unavailable =
        counters.access_risk_unavailable.load(relaxed);
    out.access_risk_new_overfull =
        counters.access_risk_new_overfull.load(relaxed);
    out.access_risk_worst_utilization =
        counters.access_risk_worst_utilization.load(relaxed);
    out.access_risk_total_excess =
        counters.access_risk_total_excess.load(relaxed);
    out.access_risk_convex_energy =
        counters.access_risk_convex_energy.load(relaxed);
    out.access_risk_multiple =
        counters.access_risk_multiple.load(relaxed);
    for (std::size_t component = 0;
         component < kRoutingCandidateAuditComponentCount; ++component) {
        for (std::size_t bucket = 0;
             bucket < kRoutingCandidateAuditMagnitudeBucketCount; ++bucket) {
            out.component_magnitude[component][bucket] =
                counters.component_magnitude[component][bucket].load(relaxed);
            out.accepted_component_magnitude[component][bucket] =
                counters.accepted_component_magnitude[component][bucket].load(
                    relaxed);
        }
    }
    out.max_progress_candidates =
        counters.max_progress_candidates.load(relaxed);
    out.max_progress_ratio_improved =
        counters.max_progress_ratio_improved.load(relaxed);
    out.max_progress_pressure_improved =
        counters.max_progress_pressure_improved.load(relaxed);
    out.max_progress_ratio_delta_sum =
        counters.max_progress_ratio_delta_sum.load(relaxed);
    out.max_progress_pressure_delta_sum =
        counters.max_progress_pressure_delta_sum.load(relaxed);
    out.accepted_by_max_gcell =
        counters.accepted_by_max_gcell.load(relaxed);
    out.accepted_by_ace = counters.accepted_by_ace.load(relaxed);
    out.accepted_by_overflow =
        counters.accepted_by_overflow.load(relaxed);
    out.accepted_by_wire = counters.accepted_by_wire.load(relaxed);
    out.accepted_by_history =
        counters.accepted_by_history.load(relaxed);
    out.accepted_total_overflow_delta =
        counters.accepted_total_overflow_delta.load(relaxed);
    out.accepted_max_gcell_delta =
        counters.accepted_max_gcell_delta.load(relaxed);
    out.accepted_ace_delta =
        counters.accepted_ace_delta.load(relaxed);
    out.accepted_wirelength_delta =
        counters.accepted_wirelength_delta.load(relaxed);
    out.accepted_wire_marginal_proxy_delta =
        counters.accepted_wire_marginal_proxy_delta.load(relaxed);
    out.accepted_via_units_delta =
        counters.accepted_via_units_delta.load(relaxed);
    out.accepted_via_shadow_lower_delta =
        counters.accepted_via_shadow_lower_delta.load(relaxed);
    out.accepted_via_shadow_upper_delta =
        counters.accepted_via_shadow_upper_delta.load(relaxed);
    out.accepted_via_soft_capacity_delta =
        counters.accepted_via_soft_capacity_delta.load(relaxed);
    out.accepted_via_soft_linear_delta =
        counters.accepted_via_soft_linear_delta.load(relaxed);
    out.accepted_via_soft_near_full_delta =
        counters.accepted_via_soft_near_full_delta.load(relaxed);
    out.accepted_via_soft_overflow_delta =
        counters.accepted_via_soft_overflow_delta.load(relaxed);
    out.accepted_via_soft_zero_proxy_delta =
        counters.accepted_via_soft_zero_proxy_delta.load(relaxed);
    out.accepted_via_drt_proxy_delta =
        counters.accepted_via_drt_proxy_delta.load(relaxed);
    out.accepted_via_proxy_delta =
        counters.accepted_via_proxy_delta.load(relaxed);
    out.via_zero_proxy_risk_rejects =
        counters.via_zero_proxy_risk_rejects.load(relaxed);
    out.via_site_counts_available =
        counters.via_site_counts_available.load(relaxed);
    out.via_touched_sites_sum =
        counters.via_touched_sites_sum.load(relaxed);
    out.accepted_via_touched_sites_sum =
        counters.accepted_via_touched_sites_sum.load(relaxed);
    out.accepted_via_added_sites_sum =
        counters.accepted_via_added_sites_sum.load(relaxed);
    out.accepted_via_released_sites_sum =
        counters.accepted_via_released_sites_sum.load(relaxed);
    out.accepted_hbt_units_delta =
        counters.accepted_hbt_units_delta.load(relaxed);
    out.accepted_hbt_official_excess_delta =
        counters.accepted_hbt_official_excess_delta.load(relaxed);
    out.accepted_hbt_local_proxy_delta =
        counters.accepted_hbt_local_proxy_delta.load(relaxed);
    out.accepted_hbt_opportunity_delta =
        counters.accepted_hbt_opportunity_delta.load(relaxed);
    out.accepted_hbt_access_wire_delta =
        counters.accepted_hbt_access_wire_delta.load(relaxed);
    out.accepted_hbt_ordinary_via_shadow_delta =
        counters.accepted_hbt_ordinary_via_shadow_delta.load(relaxed);
    out.accepted_hbt_ordinary_via_soft_delta =
        counters.accepted_hbt_ordinary_via_soft_delta.load(relaxed);
    out.accepted_hbt_site_scarcity_delta =
        counters.accepted_hbt_site_scarcity_delta.load(relaxed);
    out.accepted_hbt_timing_delta =
        counters.accepted_hbt_timing_delta.load(relaxed);
    out.accepted_hbt_drt_proxy_delta =
        counters.accepted_hbt_drt_proxy_delta.load(relaxed);
    out.search_distance_sum = counters.search_distance_sum.load(relaxed);
    out.hbt_search_hint_available =
        counters.hbt_search_hint_available.load(relaxed);
    out.hbt_search_hint_sum = counters.hbt_search_hint_sum.load(relaxed);
    out.audit_cpu_nanoseconds =
        counters.audit_cpu_nanoseconds.load(relaxed);
    return out;
}

inline void resetRoutingCandidateAuditCounters(CandidateStage stage) {
    const int index = routingCandidateAuditStageIndex(stage);
    if (index < 0 || index >= 4) return;
    RoutingCandidateAuditCounters& counters =
        routingCandidateAuditCounterStorage()[index];
    const auto relaxed = std::memory_order_relaxed;
    counters.candidates.store(0, relaxed);
    counters.current_accepted.store(0, relaxed);
    counters.current_mismatch.store(0, relaxed);
    counters.tof_first_disagreement.store(0, relaxed);
    counters.no_max_disagreement.store(0, relaxed);
    counters.no_via_mix_disagreement.store(0, relaxed);
    counters.hard_hbt_disagreement.store(0, relaxed);
    counters.search_distance_available.store(0, relaxed);
    counters.via_units_available.store(0, relaxed);
    counters.hbt_units_available.store(0, relaxed);
    counters.hbt_site_feasibility_known.store(0, relaxed);
    counters.replacement_total_overflow_available.store(0, relaxed);
    counters.replacement_max_gcell_available.store(0, relaxed);
    counters.replacement_ace_available.store(0, relaxed);
    counters.replacement_wirelength_available.store(0, relaxed);
    for (auto& reason : counters.current_reject_reasons)
        reason.store(0, relaxed);
    counters.access_risk_unavailable.store(0, relaxed);
    counters.access_risk_new_overfull.store(0, relaxed);
    counters.access_risk_worst_utilization.store(0, relaxed);
    counters.access_risk_total_excess.store(0, relaxed);
    counters.access_risk_convex_energy.store(0, relaxed);
    counters.access_risk_multiple.store(0, relaxed);
    for (auto& component : counters.component_magnitude)
        for (auto& bucket : component) bucket.store(0, relaxed);
    for (auto& component : counters.accepted_component_magnitude)
        for (auto& bucket : component) bucket.store(0, relaxed);
    counters.max_progress_candidates.store(0, relaxed);
    counters.max_progress_ratio_improved.store(0, relaxed);
    counters.max_progress_pressure_improved.store(0, relaxed);
    counters.max_progress_ratio_delta_sum.store(0.0, relaxed);
    counters.max_progress_pressure_delta_sum.store(0.0, relaxed);
    counters.accepted_by_max_gcell.store(0, relaxed);
    counters.accepted_by_ace.store(0, relaxed);
    counters.accepted_by_overflow.store(0, relaxed);
    counters.accepted_by_wire.store(0, relaxed);
    counters.accepted_by_history.store(0, relaxed);
    counters.accepted_total_overflow_delta.store(0.0, relaxed);
    counters.accepted_max_gcell_delta.store(0.0, relaxed);
    counters.accepted_ace_delta.store(0.0, relaxed);
    counters.accepted_wirelength_delta.store(0.0, relaxed);
    counters.accepted_wire_marginal_proxy_delta.store(0.0, relaxed);
    counters.accepted_via_units_delta.store(0.0, relaxed);
    counters.accepted_via_shadow_lower_delta.store(0.0, relaxed);
    counters.accepted_via_shadow_upper_delta.store(0.0, relaxed);
    counters.accepted_via_soft_capacity_delta.store(0.0, relaxed);
    counters.accepted_via_soft_linear_delta.store(0.0, relaxed);
    counters.accepted_via_soft_near_full_delta.store(0.0, relaxed);
    counters.accepted_via_soft_overflow_delta.store(0.0, relaxed);
    counters.accepted_via_soft_zero_proxy_delta.store(0.0, relaxed);
    counters.accepted_via_drt_proxy_delta.store(0.0, relaxed);
    counters.accepted_via_proxy_delta.store(0.0, relaxed);
    counters.via_zero_proxy_risk_rejects.store(0, relaxed);
    counters.via_site_counts_available.store(0, relaxed);
    counters.via_touched_sites_sum.store(0, relaxed);
    counters.accepted_via_touched_sites_sum.store(0, relaxed);
    counters.accepted_via_added_sites_sum.store(0, relaxed);
    counters.accepted_via_released_sites_sum.store(0, relaxed);
    counters.accepted_hbt_units_delta.store(0.0, relaxed);
    counters.accepted_hbt_official_excess_delta.store(0.0, relaxed);
    counters.accepted_hbt_local_proxy_delta.store(0.0, relaxed);
    counters.accepted_hbt_opportunity_delta.store(0.0, relaxed);
    counters.accepted_hbt_access_wire_delta.store(0.0, relaxed);
    counters.accepted_hbt_ordinary_via_shadow_delta.store(0.0, relaxed);
    counters.accepted_hbt_ordinary_via_soft_delta.store(0.0, relaxed);
    counters.accepted_hbt_site_scarcity_delta.store(0.0, relaxed);
    counters.accepted_hbt_timing_delta.store(0.0, relaxed);
    counters.accepted_hbt_drt_proxy_delta.store(0.0, relaxed);
    counters.search_distance_sum.store(0.0, relaxed);
    counters.hbt_search_hint_available.store(0, relaxed);
    counters.hbt_search_hint_sum.store(0.0, relaxed);
    counters.audit_cpu_nanoseconds.store(0, relaxed);
}

inline const char* candidateRejectReasonName(CandidateRejectReason reason) {
    switch (reason) {
    case CandidateRejectReason::None: return "none";
    case CandidateRejectReason::InvalidNumber: return "invalid_number";
    case CandidateRejectReason::IllegalGeometry: return "illegal_geometry";
    case CandidateRejectReason::ConnectivityIncomplete:
        return "connectivity_incomplete";
    case CandidateRejectReason::ZeroCapacity: return "zero_capacity";
    case CandidateRejectReason::HbtCapacity: return "hbt_capacity";
    case CandidateRejectReason::ViaRisk: return "via_risk";
    case CandidateRejectReason::AccessRisk: return "access_risk";
    case CandidateRejectReason::MaxRegression: return "max_regression";
    case CandidateRejectReason::TargetNotTouched: return "target_not_touched";
    case CandidateRejectReason::NewHotspot: return "new_hotspot";
    case CandidateRejectReason::TotalOverflowRegression:
        return "total_overflow_regression";
    case CandidateRejectReason::NoObjectiveProgress:
        return "no_objective_progress";
    }
    return "unknown";
}

inline const char* candidateStageName(CandidateStage stage) {
    switch (stage) {
    case CandidateStage::CaRsmt: return "ca_rsmt";
    case CandidateStage::AbstractPattern: return "abstract_pattern";
    case CandidateStage::PhysicalPattern: return "physical_pattern";
    case CandidateStage::Maze: return "maze";
    }
    return "unknown";
}

inline std::uint64_t routingCandidateAuditHistogramTotal(
    const std::array<std::uint64_t,
                     kRoutingCandidateAuditMagnitudeBucketCount>& hist) {
    std::uint64_t total = 0;
    for (std::uint64_t count : hist) total += count;
    return total;
}

inline double routingCandidateAuditHistogramPercentileUpperBound(
    const std::array<std::uint64_t,
                     kRoutingCandidateAuditMagnitudeBucketCount>& hist,
    double percentile) {
    const std::uint64_t total = routingCandidateAuditHistogramTotal(hist);
    if (total == 0) return 0.0;
    percentile = std::max(0.0, std::min(1.0, percentile));
    const std::uint64_t target = std::max<std::uint64_t>(
        1, static_cast<std::uint64_t>(std::ceil(percentile * total)));
    std::uint64_t cumulative = 0;
    const auto& bounds = routingCandidateAuditMagnitudeBucketUpperBounds();
    for (std::size_t i = 0; i < hist.size(); ++i) {
        cumulative += hist[i];
        if (cumulative >= target) return bounds[i];
    }
    return bounds.back();
}

inline void printRoutingCandidateAuditComponentHistogram(
    CandidateStage stage,
    const char* label,
    const RoutingCandidateAuditSnapshot& snapshot,
    bool accepted_only) {
    std::printf("    [cost-audit-components] stage=%s label=%s sample=%s",
                candidateStageName(stage),
                label != nullptr ? label : candidateStageName(stage),
                accepted_only ? "accepted" : "all");
    const auto& histograms = accepted_only
        ? snapshot.accepted_component_magnitude
        : snapshot.component_magnitude;
    for (std::size_t component = 0;
         component < kRoutingCandidateAuditComponentCount; ++component) {
        const auto& hist = histograms[component];
        const std::uint64_t total =
            routingCandidateAuditHistogramTotal(hist);
        std::printf(" %s=(n=%llu,p50<=%.6g,p90<=%.6g,p99<=%.6g)",
                    routingCandidateAuditComponentName(
                        static_cast<RoutingCandidateAuditComponent>(
                            component)),
                    static_cast<unsigned long long>(total),
                    routingCandidateAuditHistogramPercentileUpperBound(
                        hist, 0.50),
                    routingCandidateAuditHistogramPercentileUpperBound(
                        hist, 0.90),
                    routingCandidateAuditHistogramPercentileUpperBound(
                        hist, 0.99));
    }
    std::printf("\n");
}

inline void printRoutingCandidateAuditSummary(
    CandidateStage stage,
    const char* label = nullptr) {
    if (!f3dgr::diagnostics::runtimeChecks()) return;
    const RoutingCandidateAuditSnapshot snapshot =
        routingCandidateAuditSnapshot(stage);
    std::size_t top_reject_index = 0;
    std::uint64_t top_reject_count = 0;
    for (std::size_t i = 0; i < kCandidateRejectReasonCount; ++i) {
        if (snapshot.current_reject_reasons[i] > top_reject_count) {
            top_reject_count = snapshot.current_reject_reasons[i];
            top_reject_index = i;
        }
    }
    const CandidateRejectReason top_reject =
        static_cast<CandidateRejectReason>(top_reject_index);
    std::printf(
        "    [cost-audit] stage=%s label=%s candidates=%llu "
        "accepted=%llu current_mismatch=%llu "
        "disagree=(tof_first=%llu,no_max=%llu,no_via_mix=%llu,"
        "hard_hbt=%llu) availability=(search=%llu,via_units=%llu,"
        "hbt_units=%llu,hbt_site=%llu) "
        "replacement_availability=(tof=%llu,max=%llu,ace=%llu,"
        "wirelength=%llu) "
        "accept_owner=(max=%llu,ace=%llu,overflow=%llu,wire=%llu,"
        "history=%llu) "
        "max_progress=(count=%llu,ratio_improved=%llu,"
        "pressure_improved=%llu,ratio_delta_sum=%.6g,"
        "pressure_delta_sum=%.6g) accepted_delta=(tof=%.6g,"
        "max=%.6g,ace=%.6g,wirelength=%.6g,wire_proxy=%.6g,"
        "via_units=%.6g,"
        "via_shadow=(lower=%.6g,upper=%.6g),"
        "via_soft_capacity=%.6g,"
        "via_soft_breakdown=(linear=%.6g,near_full=%.6g,"
        "overflow=%.6g,zero_proxy=%.6g),"
        "via_drt_proxy=%.6g,via_proxy=%.6g,"
        "hbt_units=%.6g,hbt_official=%.6g,hbt_proxy=%.6g,"
        "hbt_opportunity=%.6g) "
        "hbt_opportunity_breakdown=(access_wire=%.6g,"
        "ordinary_via_shadow=%.6g,ordinary_via_soft=%.6g,"
        "site_scarcity=%.6g,timing=%.6g,drt=%.6g) "
        "top_reject=(%s,%llu) "
        "access_risk=(unavail=%llu,new_over=%llu,worst_util=%llu,"
        "excess=%llu,energy=%llu,multi=%llu) "
        "via_zero_proxy_rejects=%llu "
        "via_sites=(available=%llu,touched=%llu,"
        "accepted_touched=%llu,accepted_added=%llu,"
        "accepted_released=%llu) "
        "search_distance_sum=%.6g "
        "search_units=(wire=%s,congestion=%s,history=%s,via=%s,"
        "hbt=%s,hbt_hint=%s,gcell_dual=%s,total=%s) "
        "hbt_search_hint=(available=%llu,sum=%.6g) "
        "audit_cpu_ms=%.3f\n",
        candidateStageName(stage),
        label != nullptr ? label : candidateStageName(stage),
        static_cast<unsigned long long>(snapshot.candidates),
        static_cast<unsigned long long>(snapshot.current_accepted),
        static_cast<unsigned long long>(snapshot.current_mismatch),
        static_cast<unsigned long long>(snapshot.tof_first_disagreement),
        static_cast<unsigned long long>(snapshot.no_max_disagreement),
        static_cast<unsigned long long>(snapshot.no_via_mix_disagreement),
        static_cast<unsigned long long>(snapshot.hard_hbt_disagreement),
        static_cast<unsigned long long>(snapshot.search_distance_available),
        static_cast<unsigned long long>(snapshot.via_units_available),
        static_cast<unsigned long long>(snapshot.hbt_units_available),
        static_cast<unsigned long long>(
            snapshot.hbt_site_feasibility_known),
        static_cast<unsigned long long>(
            snapshot.replacement_total_overflow_available),
        static_cast<unsigned long long>(
            snapshot.replacement_max_gcell_available),
        static_cast<unsigned long long>(
            snapshot.replacement_ace_available),
        static_cast<unsigned long long>(
            snapshot.replacement_wirelength_available),
        static_cast<unsigned long long>(snapshot.accepted_by_max_gcell),
        static_cast<unsigned long long>(snapshot.accepted_by_ace),
        static_cast<unsigned long long>(snapshot.accepted_by_overflow),
        static_cast<unsigned long long>(snapshot.accepted_by_wire),
        static_cast<unsigned long long>(snapshot.accepted_by_history),
        static_cast<unsigned long long>(snapshot.max_progress_candidates),
        static_cast<unsigned long long>(
            snapshot.max_progress_ratio_improved),
        static_cast<unsigned long long>(
            snapshot.max_progress_pressure_improved),
        snapshot.max_progress_ratio_delta_sum,
        snapshot.max_progress_pressure_delta_sum,
        snapshot.accepted_total_overflow_delta,
        snapshot.accepted_max_gcell_delta,
        snapshot.accepted_ace_delta,
        snapshot.accepted_wirelength_delta,
        snapshot.accepted_wire_marginal_proxy_delta,
        snapshot.accepted_via_units_delta,
        snapshot.accepted_via_shadow_lower_delta,
        snapshot.accepted_via_shadow_upper_delta,
        snapshot.accepted_via_soft_capacity_delta,
        snapshot.accepted_via_soft_linear_delta,
        snapshot.accepted_via_soft_near_full_delta,
        snapshot.accepted_via_soft_overflow_delta,
        snapshot.accepted_via_soft_zero_proxy_delta,
        snapshot.accepted_via_drt_proxy_delta,
        snapshot.accepted_via_proxy_delta,
        snapshot.accepted_hbt_units_delta,
        snapshot.accepted_hbt_official_excess_delta,
        snapshot.accepted_hbt_local_proxy_delta,
        snapshot.accepted_hbt_opportunity_delta,
        snapshot.accepted_hbt_access_wire_delta,
        snapshot.accepted_hbt_ordinary_via_shadow_delta,
        snapshot.accepted_hbt_ordinary_via_soft_delta,
        snapshot.accepted_hbt_site_scarcity_delta,
        snapshot.accepted_hbt_timing_delta,
        snapshot.accepted_hbt_drt_proxy_delta,
        candidateRejectReasonName(top_reject),
        static_cast<unsigned long long>(top_reject_count),
        static_cast<unsigned long long>(snapshot.access_risk_unavailable),
        static_cast<unsigned long long>(snapshot.access_risk_new_overfull),
        static_cast<unsigned long long>(
            snapshot.access_risk_worst_utilization),
        static_cast<unsigned long long>(
            snapshot.access_risk_total_excess),
        static_cast<unsigned long long>(
            snapshot.access_risk_convex_energy),
        static_cast<unsigned long long>(snapshot.access_risk_multiple),
        static_cast<unsigned long long>(
            snapshot.via_zero_proxy_risk_rejects),
        static_cast<unsigned long long>(
            snapshot.via_site_counts_available),
        static_cast<unsigned long long>(snapshot.via_touched_sites_sum),
        static_cast<unsigned long long>(
            snapshot.accepted_via_touched_sites_sum),
        static_cast<unsigned long long>(
            snapshot.accepted_via_added_sites_sum),
        static_cast<unsigned long long>(
            snapshot.accepted_via_released_sites_sum),
        snapshot.search_distance_sum,
        metricUnitName(MetricUnit::SearchWireLength),
        metricUnitName(MetricUnit::SearchCongestionPotential),
        metricUnitName(MetricUnit::SearchHistoryPotential),
        metricUnitName(MetricUnit::SearchOrdinaryViaPotential),
        metricUnitName(MetricUnit::SearchHbtPotential),
        metricUnitName(MetricUnit::SearchHbtOpportunityHint),
        metricUnitName(MetricUnit::SearchGcellDualPotential),
        metricUnitName(MetricUnit::SearchTotalDistance),
        static_cast<unsigned long long>(
            snapshot.hbt_search_hint_available),
        snapshot.hbt_search_hint_sum,
        static_cast<double>(snapshot.audit_cpu_nanoseconds) / 1.0e6);
    printRoutingCandidateAuditComponentHistogram(
        stage, label, snapshot, false);
    printRoutingCandidateAuditComponentHistogram(
        stage, label, snapshot, true);
}

#endif  // F3DGR_REPORTING_CANDIDATE_AUDIT_RUNTIME_PART
