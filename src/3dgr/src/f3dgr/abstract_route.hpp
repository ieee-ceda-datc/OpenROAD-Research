// abstract_route 模块：实现片段按旧 aggregate 顺序组织。
// 这里只移动代码边界，不改变搜索顺序、资源语义或提交时机。
// 直接 include 时加载 model.hpp；aggregate 内部由 PART 宏精确选择片段。
#ifndef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#include "model.hpp"
#endif

#if defined(F3DGR_ABSTRACT_ROUTE_PART_0)
// ---- moved source boundary: abstract_route/routing_policy_values.hpp ----

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <tuple>

// RSMT search inputs are a value contract; congestion sampling and snapshot
// ownership remain in model.hpp.
struct CongestionAwareSteinerContext {
    int die = -1;
    int layer = -1;
    int root_pos2d = -1;
    bool use_abstract_pressure = true;
    bool allow_topology_ca = true;
    bool commit_snapshot_delta = true;
};

// Deterministic RSMT overlay writes are exchanged as values; the capture
// guard and merge logic remain owned by model.hpp.
enum class RsmtOverlayKind : unsigned char {
    Aggregate,
    Horizontal,
    Vertical,
    LayerHorizontal,
    LayerVertical,
};

struct RsmtOverlayDeltaEvent {
    RsmtOverlayKind kind = RsmtOverlayKind::Aggregate;
    int index = -1;
    int delta = 0;
};

struct RsmtOverlayDeltaBuffer {
    std::vector<RsmtOverlayDeltaEvent> events;
    // Optional immutable -compact reference for replacing an adopted initial
    // tree. These events are metadata and are never merged with .events.
    bool keep_reference = false;
    std::vector<RsmtOverlayDeltaEvent> reference_events;
    int reference_count = 0;
    int reference_layer = -1;
};

enum class CandidateStage {
    CaRsmt,
    AbstractPattern,
    PhysicalPattern,
    Maze,
};

// A required connection is allowed to be cost-neutral (and, when the caller
// chooses, congestion-regressive) because leaving the routing graph
// disconnected is not a valid alternative.  Every other candidate must prove
// numerical improvement in one of the objectives enabled by its policy.
enum class CandidateIntent {
    RequiredConnectivity,
    Improvement,
};

enum class RoutingCandidateRankingMode {
    SearchProgressFirst,
    PhysicalMazeTofFirst,
};

enum class CostEvaluationContract {
    SearchGuidance,
    ReplacementAcceptance,
    RoundCheckpoint,
    FinalScoreEvaluation,
};

enum class RoutingAdaptivePhase {
    GrossOverflow,
    PostOverflowQuality,
};

inline const char* routingAdaptivePhaseName(RoutingAdaptivePhase phase) {
    switch (phase) {
    case RoutingAdaptivePhase::GrossOverflow:
        return "gross_overflow";
    case RoutingAdaptivePhase::PostOverflowQuality:
        return "post_overflow_quality";
    }
    return "unknown";
}

// FastRoute-style scheduling is a round policy, not an edge-cost term.  During
// gross overflow, local wirelength/history/via proxies may rank candidates but
// must not own acceptance.  Congestion pressure is escalated only from
// authoritative round snapshots through the shared overflow-loss scale.
struct RoutingAdaptiveCostSchedule {
    CandidateStage stage = CandidateStage::Maze;
    CostEvaluationContract contract = CostEvaluationContract::RoundCheckpoint;
    int round = 0;
    double before_total_overflow = 0.0;
    double before_zero_capacity_overflow = 0.0;
    int low_gain_streak = 0;
    RoutingAdaptivePhase phase = RoutingAdaptivePhase::GrossOverflow;
    bool total_overflow_owner_enabled = true;
    bool ace_owner_enabled = true;
    bool max_gcell_owner_enabled = true;
    bool stage_cost_owner_enabled = false;
    bool history_owner_enabled = false;
    bool via_soft_hard_guard_enabled = false;
    double congestion_price_scale = 1.0;

    bool gross_overflow() const {
        return phase == RoutingAdaptivePhase::GrossOverflow;
    }
};

inline RoutingAdaptiveCostSchedule makeRoutingAdaptiveCostSchedule(
    CandidateStage stage,
    int round,
    double before_total_overflow,
    double before_zero_capacity_overflow,
    int low_gain_streak) {
    RoutingAdaptiveCostSchedule out;
    out.stage = stage;
    out.round = std::max(0, round);
    out.before_total_overflow =
        std::isfinite(before_total_overflow)
            ? std::max(0.0, before_total_overflow) : 0.0;
    out.before_zero_capacity_overflow =
        std::isfinite(before_zero_capacity_overflow)
            ? std::max(0.0, before_zero_capacity_overflow) : 0.0;
    out.low_gain_streak = std::max(0, low_gain_streak);
    out.phase = (out.before_total_overflow > 0.0 ||
                 out.before_zero_capacity_overflow > 0.0)
        ? RoutingAdaptivePhase::GrossOverflow
        : RoutingAdaptivePhase::PostOverflowQuality;
    out.stage_cost_owner_enabled =
        out.phase == RoutingAdaptivePhase::PostOverflowQuality;
    out.history_owner_enabled =
        out.phase == RoutingAdaptivePhase::PostOverflowQuality;
    out.via_soft_hard_guard_enabled = false;
    out.congestion_price_scale =
        out.phase == RoutingAdaptivePhase::GrossOverflow
            ? 1.0 + static_cast<double>(out.low_gain_streak)
            : 1.0;
    return out;
}


enum class CandidateRejectReason {
    None,
    InvalidNumber,
    IllegalGeometry,
    ConnectivityIncomplete,
    ZeroCapacity,
    HbtCapacity,
    ViaRisk,
    AccessRisk,
    MaxRegression,
    TargetNotTouched,
    NewHotspot,
    TotalOverflowRegression,
    NoObjectiveProgress,
};

// Numerical changes are always "after - before", so a negative value is an
// improvement.  Stage adapters provide measurements only; they must not turn a
// local accept/reject decision into a boolean field in this vocabulary.
struct RoutingCandidateDelta {
    bool legal = true;
    double zero_capacity_delta = 0.0;
    double total_overflow_delta = 0.0;
    double overflow_percent_delta = 0.0;
    double max_ratio_delta = 0.0;
    double max_pressure_delta = 0.0;
    double ace_delta = 0.0;
    double ca_rsmt_projected_cost_delta = 0.0;
    double abstract_route_cost_delta = 0.0;
    double backend_congestion_potential_delta = 0.0;
    double physical_wirelength_delta = 0.0;
    bool backend_congestion_potential_delta_available = false;
    bool physical_wirelength_delta_available = false;
    double via_resource_delta = 0.0;
    double local_hbt_potential_delta = 0.0;
    double hbt_official_excess_delta = 0.0;
    double hbt_opportunity_delta = 0.0;
    double negotiated_history_price_delta = 0.0;
    double guide_fragmentation_price_delta = 0.0;
    bool negotiated_history_price_delta_available = false;
    bool guide_fragmentation_price_delta_available = false;
    double physical_access_worst_utilization_delta = 0.0;
    double physical_access_overfull_cell_delta = 0.0;
    double physical_access_total_excess_delta = 0.0;
    double physical_access_convex_energy_delta = 0.0;
    int physical_access_new_overfull_cells = 0;
    int physical_access_regressed_buckets = 0;
    int physical_access_improved_buckets = 0;
    bool physical_access_delta_available = false;

    // Source-compatibility only for callers being migrated independently.  The
    // evaluator never treats these booleans as proof of improvement.  The
    // two-argument compatibility overload may use max_progress only as the raw
    // "touched required target" evidence when such evidence is mandatory.
    bool max_progress = false;
    bool ace_progress = false;
    bool overflow_progress = false;
    bool creates_worse_max_pressure = false;
};

// Facts that cannot be reconstructed from scalar objective deltas.  These are
// observations about the candidate, not stage-local acceptance decisions.
struct RoutingCandidateEvidence {
    bool touches_target = false;
    bool creates_new_hotspot = false;
    bool creates_worse_max_pressure = false;
    bool connectivity_satisfied = true;
    bool hbt_site_feasibility_known = false;
    bool hbt_site_feasible = true;
};

struct RoutingCandidatePolicy {
    CandidateStage stage = CandidateStage::PhysicalPattern;
    CandidateIntent intent = CandidateIntent::Improvement;
    bool require_target_touch = false;
    bool require_max_non_regression = false;
    // Some realization classes (notably a paired-HBT whole replacement) are
    // useful only when the authoritative complete transaction strictly lowers
    // total overflow.  This epsilon-constraint is intentionally separate from
    // the generic Physical/Maze policy, which may accept TOF-neutral cleanup by
    // a bounded secondary owner.
    bool require_strict_total_overflow_improvement = false;
    bool allow_max_gcell_improvement = false;
    bool allow_ace_improvement = true;
    bool allow_overflow_improvement = true;
    bool allow_stage_cost_improvement = true;
    bool allow_history_improvement = true;
    bool reject_new_hotspot_for_secondary = true;
    bool gate_max_improvement_by_ace = false;
    double max_improvement_ace_slack =
        std::numeric_limits<double>::infinity();
    double total_overflow_slack = 0.0;
    double ace_total_overflow_slack = 0.0;
    double hbt_resource_slack = 0.0;
    double via_resource_slack = 0.0;
    bool enforce_hbt_resource_slack = true;
    bool enforce_via_resource_slack = true;
    bool require_physical_access_non_regression = false;
    bool allow_physical_access_improvement = false;

    // Legacy compatibility field for callers that still populate a via-risk
    // scale.  Production replacement acceptance does not add this soft proxy to
    // max/ACE/overflow/wire/history progress predicates; ordinary-via risk must
    // remain a hard slack check above or a ranking/audit field until calibrated.
    double via_resource_weight = 0.0;

    // CA-RSMT uses the paper's symmetric epsilon rule: pressure improvement may
    // spend bounded wire cost, and wire-cost improvement may spend bounded
    // pressure.  Other stages leave this disabled.
    bool ca_rsmt_symmetric_bounds = false;
    double max_pressure_slack = 0.0;
    double wire_cost_slack = 0.0;
};

// Cost-model audit vocabulary.  These classes are deliberately not implicitly
// convertible: a hard feasibility fact must never be added to a soft price,
// and a search distance must never masquerade as an after-before replacement
// delta.  The production evaluator above remains unchanged while callers are
// migrated to this typed, read-only view.
enum class MetricClass {
    HardFeasibility,
    AuthoritativeGrtDelta,
    SoftProxyDelta,
    SearchDistance,
};

// Units are part of the metric contract.  A scalar without a unit is not a
// tunable cost term; it is an unknown number.  Replacement metrics may continue
// to migrate gradually, but search-distance fields must declare one of the
// search units below before they are accepted by the audit path.
enum class MetricUnit {
    Unspecified,
    Unitless,
    GrtOverflowUnit,
    DbUnitLength,
    OrdinaryViaUnit,
    HbtUnit,
    SoftCostPotential,
    SearchWireLength,
    SearchCongestionPotential,
    SearchHistoryPotential,
    SearchOrdinaryViaPotential,
    SearchHbtPotential,
    SearchHbtOpportunityHint,
    SearchGcellDualPotential,
    SearchTotalDistance,
};

enum class MetricSign {
    HardBoolean,
    AfterMinusBefore,
    AbsoluteNonnegative,
};

enum class MetricScope {
    Edge,
    GCell,
    Net,
    Design,
    PostDrt,
};

enum class MetricDemandSource {
    None,
    CurrentRouteDemand,
    OpenRoadResourceGraph,
    OrdinaryViaProxy,
    HbtSiteLedger,
    TimingDatabase,
    TritonRouteMarkers,
    SearchQueueState,
};

struct AuditedMetric {
    double value = 0.0;
    MetricClass metric_class = MetricClass::SoftProxyDelta;
    bool available = false;
    MetricUnit unit = MetricUnit::Unspecified;

    static AuditedMetric authoritative(
        double value,
        MetricUnit unit = MetricUnit::Unitless) {
        return {value, MetricClass::AuthoritativeGrtDelta, true, unit};
    }
    static AuditedMetric softProxy(
        double value,
        MetricUnit unit = MetricUnit::SoftCostPotential) {
        return {value, MetricClass::SoftProxyDelta, true, unit};
    }
    static AuditedMetric searchDistance(
        double value,
        MetricUnit unit = MetricUnit::Unspecified) {
        return {value, MetricClass::SearchDistance, true, unit};
    }
};

inline const char* metricUnitName(MetricUnit unit) {
    switch (unit) {
    case MetricUnit::Unspecified: return "unspecified";
    case MetricUnit::Unitless: return "unitless";
    case MetricUnit::GrtOverflowUnit: return "grt_overflow_unit";
    case MetricUnit::DbUnitLength: return "dbu_length";
    case MetricUnit::OrdinaryViaUnit: return "ordinary_via_unit";
    case MetricUnit::HbtUnit: return "hbt_unit";
    case MetricUnit::SoftCostPotential: return "soft_cost_potential";
    case MetricUnit::SearchWireLength: return "search_wire_length";
    case MetricUnit::SearchCongestionPotential:
        return "search_congestion_potential";
    case MetricUnit::SearchHistoryPotential:
        return "search_history_potential";
    case MetricUnit::SearchOrdinaryViaPotential:
        return "search_ordinary_via_potential";
    case MetricUnit::SearchHbtPotential: return "search_hbt_potential";
    case MetricUnit::SearchHbtOpportunityHint:
        return "search_hbt_opportunity_hint";
    case MetricUnit::SearchGcellDualPotential:
        return "search_gcell_dual_potential";
    case MetricUnit::SearchTotalDistance: return "search_total_distance";
    }
    return "unknown";
}

inline const char* metricSignName(MetricSign sign) {
    switch (sign) {
    case MetricSign::HardBoolean: return "hard_boolean";
    case MetricSign::AfterMinusBefore: return "after_minus_before";
    case MetricSign::AbsoluteNonnegative: return "absolute_nonnegative";
    }
    return "unknown";
}

inline const char* metricScopeName(MetricScope scope) {
    switch (scope) {
    case MetricScope::Edge: return "edge";
    case MetricScope::GCell: return "gcell";
    case MetricScope::Net: return "net";
    case MetricScope::Design: return "design";
    case MetricScope::PostDrt: return "post_drt";
    }
    return "unknown";
}

inline const char* metricDemandSourceName(MetricDemandSource source) {
    switch (source) {
    case MetricDemandSource::None: return "none";
    case MetricDemandSource::CurrentRouteDemand:
        return "current_route_demand";
    case MetricDemandSource::OpenRoadResourceGraph:
        return "openroad_resource_graph";
    case MetricDemandSource::OrdinaryViaProxy:
        return "ordinary_via_proxy";
    case MetricDemandSource::HbtSiteLedger: return "hbt_site_ledger";
    case MetricDemandSource::TimingDatabase: return "timing_database";
    case MetricDemandSource::TritonRouteMarkers:
        return "tritonroute_markers";
    case MetricDemandSource::SearchQueueState:
        return "search_queue_state";
    }
    return "unknown";
}

struct MetricDictionaryEntry {
    const char* name = "";
    MetricClass metric_class = MetricClass::SoftProxyDelta;
    MetricUnit unit = MetricUnit::Unspecified;
    MetricSign sign = MetricSign::AfterMinusBefore;
    MetricScope scope = MetricScope::Net;
    MetricDemandSource source = MetricDemandSource::None;
    bool additive = false;
};

inline const std::array<MetricDictionaryEntry, 24>& routingMetricDictionary() {
    static const std::array<MetricDictionaryEntry, 24> entries = {{
        {"hard.legal_geometry", MetricClass::HardFeasibility,
         MetricUnit::Unitless, MetricSign::HardBoolean, MetricScope::Net,
         MetricDemandSource::None, false},
        {"hard.connected", MetricClass::HardFeasibility,
         MetricUnit::Unitless, MetricSign::HardBoolean, MetricScope::Net,
         MetricDemandSource::None, false},
        {"hard.zero_capacity_addition", MetricClass::HardFeasibility,
         MetricUnit::GrtOverflowUnit, MetricSign::HardBoolean,
         MetricScope::Edge, MetricDemandSource::OpenRoadResourceGraph,
         false},
        {"hard.hbt_site_overflow", MetricClass::HardFeasibility,
         MetricUnit::HbtUnit, MetricSign::HardBoolean, MetricScope::Edge,
         MetricDemandSource::HbtSiteLedger, false},
        {"replacement.total_overflow", MetricClass::AuthoritativeGrtDelta,
         MetricUnit::GrtOverflowUnit, MetricSign::AfterMinusBefore,
         MetricScope::Design, MetricDemandSource::OpenRoadResourceGraph,
         false},
        {"replacement.max_gcell", MetricClass::AuthoritativeGrtDelta,
         MetricUnit::Unitless, MetricSign::AfterMinusBefore,
         MetricScope::GCell, MetricDemandSource::OpenRoadResourceGraph,
         false},
        {"replacement.wirelength", MetricClass::AuthoritativeGrtDelta,
         MetricUnit::DbUnitLength, MetricSign::AfterMinusBefore,
         MetricScope::Net, MetricDemandSource::CurrentRouteDemand, true},
        {"replacement.ordinary_via_count",
         MetricClass::AuthoritativeGrtDelta, MetricUnit::OrdinaryViaUnit,
         MetricSign::AfterMinusBefore, MetricScope::Net,
         MetricDemandSource::OrdinaryViaProxy, true},
        {"replacement.ordinary_via_shadow_lower",
         MetricClass::SoftProxyDelta, MetricUnit::SoftCostPotential,
         MetricSign::AfterMinusBefore, MetricScope::Edge,
         MetricDemandSource::OrdinaryViaProxy, true},
        {"replacement.ordinary_via_shadow_upper",
         MetricClass::SoftProxyDelta, MetricUnit::SoftCostPotential,
         MetricSign::AfterMinusBefore, MetricScope::Edge,
         MetricDemandSource::OrdinaryViaProxy, true},
        {"replacement.hbt_over_30_percent",
         MetricClass::AuthoritativeGrtDelta, MetricUnit::HbtUnit,
         MetricSign::AfterMinusBefore, MetricScope::Design,
         MetricDemandSource::HbtSiteLedger, false},
        {"replacement.hbt_local_proxy", MetricClass::SoftProxyDelta,
         MetricUnit::SoftCostPotential, MetricSign::AfterMinusBefore,
         MetricScope::Edge, MetricDemandSource::HbtSiteLedger, false},
        {"replacement.hbt_opportunity_delta", MetricClass::SoftProxyDelta,
         MetricUnit::SoftCostPotential, MetricSign::AfterMinusBefore,
         MetricScope::Net, MetricDemandSource::HbtSiteLedger, false},
        {"replacement.timing_proxy", MetricClass::SoftProxyDelta,
         MetricUnit::SoftCostPotential, MetricSign::AfterMinusBefore,
         MetricScope::Net, MetricDemandSource::TimingDatabase, false},
        {"replacement.drt_proxy", MetricClass::SoftProxyDelta,
         MetricUnit::SoftCostPotential, MetricSign::AfterMinusBefore,
         MetricScope::PostDrt, MetricDemandSource::TritonRouteMarkers,
         false},
        {"search.wire", MetricClass::SearchDistance,
         MetricUnit::SearchWireLength, MetricSign::AbsoluteNonnegative,
         MetricScope::Edge, MetricDemandSource::SearchQueueState, true},
        {"search.congestion_price", MetricClass::SearchDistance,
         MetricUnit::SearchCongestionPotential,
         MetricSign::AbsoluteNonnegative, MetricScope::Edge,
         MetricDemandSource::OpenRoadResourceGraph, true},
        {"search.history_price", MetricClass::SearchDistance,
         MetricUnit::SearchHistoryPotential,
         MetricSign::AbsoluteNonnegative, MetricScope::Edge,
         MetricDemandSource::CurrentRouteDemand, true},
        {"search.via_price", MetricClass::SearchDistance,
         MetricUnit::SearchOrdinaryViaPotential,
         MetricSign::AbsoluteNonnegative, MetricScope::Edge,
         MetricDemandSource::OrdinaryViaProxy, true},
        {"search.hbt_price", MetricClass::SearchDistance,
         MetricUnit::SearchHbtPotential, MetricSign::AbsoluteNonnegative,
         MetricScope::Edge, MetricDemandSource::HbtSiteLedger, true},
        {"search.hbt_search_hint", MetricClass::SearchDistance,
         MetricUnit::SearchHbtOpportunityHint,
         MetricSign::AbsoluteNonnegative, MetricScope::Net,
         MetricDemandSource::HbtSiteLedger, true},
        {"search.gcell_dual_price", MetricClass::SearchDistance,
         MetricUnit::SearchGcellDualPotential,
         MetricSign::AbsoluteNonnegative, MetricScope::GCell,
         MetricDemandSource::OpenRoadResourceGraph, true},
        {"search.total_distance", MetricClass::SearchDistance,
         MetricUnit::SearchTotalDistance, MetricSign::AbsoluteNonnegative,
         MetricScope::Edge, MetricDemandSource::SearchQueueState, true},
        {"final.drt_markers", MetricClass::SoftProxyDelta,
         MetricUnit::Unitless, MetricSign::AfterMinusBefore,
         MetricScope::PostDrt, MetricDemandSource::TritonRouteMarkers,
         false},
    }};
    return entries;
}

inline bool validRoutingMetricDictionary() {
    const auto& entries = routingMetricDictionary();
    for (std::size_t i = 0; i < entries.size(); ++i) {
        const MetricDictionaryEntry& entry = entries[i];
        if (entry.name == nullptr || entry.name[0] == '\0' ||
            entry.unit == MetricUnit::Unspecified)
            return false;
        if (entry.metric_class == MetricClass::SearchDistance) {
            if (entry.sign != MetricSign::AbsoluteNonnegative ||
                !entry.additive)
                return false;
        }
        if (entry.metric_class == MetricClass::HardFeasibility) {
            if (entry.sign != MetricSign::HardBoolean ||
                entry.additive)
                return false;
        }
        if ((entry.metric_class == MetricClass::AuthoritativeGrtDelta ||
             entry.metric_class == MetricClass::SoftProxyDelta) &&
            entry.sign != MetricSign::AfterMinusBefore)
            return false;
        for (std::size_t j = i + 1; j < entries.size(); ++j) {
            if (std::strcmp(entry.name, entries[j].name) == 0)
                return false;
        }
    }
    return true;
}

struct HardFeasibilityResult {
    bool legal_geometry = true;
    bool connected = true;
    bool zero_capacity_addition = false;
    bool hbt_site_overflow = false;
    bool hbt_site_feasibility_known = false;
};

// Every value is an after-before delta.  Exact GRT resource counts and official
// GRT metrics are kept separate from heuristic local potentials.  An unavailable
// field is not silently filled with a different proxy.
struct ReplacementMetricDelta {
    AuditedMetric total_overflow =
        {0.0, MetricClass::AuthoritativeGrtDelta, false};
    AuditedMetric max_gcell =
        {0.0, MetricClass::AuthoritativeGrtDelta, false};
    AuditedMetric ace = {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric wirelength =
        {0.0, MetricClass::AuthoritativeGrtDelta, false};
    AuditedMetric wire_marginal_proxy =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_count =
        {0.0, MetricClass::AuthoritativeGrtDelta, false};
    AuditedMetric ordinary_via_shadow_lower =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_shadow_upper =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_soft_capacity =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_soft_linear =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_soft_near_full =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_soft_overflow =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_soft_zero_proxy =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_drt_proxy =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric ordinary_via_units =
        {0.0, MetricClass::AuthoritativeGrtDelta, false};
    AuditedMetric ordinary_via_proxy =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_units =
        {0.0, MetricClass::AuthoritativeGrtDelta, false};
    AuditedMetric hbt_local_proxy =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_over_30_percent =
        {0.0, MetricClass::AuthoritativeGrtDelta, false};
    AuditedMetric hbt_opportunity_delta =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_access_wire_delta =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_ordinary_via_shadow_delta =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_ordinary_via_soft_delta =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_site_scarcity_delta =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_timing_delta =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric hbt_drt_proxy_delta =
        {0.0, MetricClass::SoftProxyDelta, false};
    AuditedMetric timing_proxy =
        {0.0, MetricClass::SoftProxyDelta, false};
};

struct SignedResourceDelta {
    CostEvaluationContract contract =
        CostEvaluationContract::ReplacementAcceptance;
    HardFeasibilityResult hard;
    ReplacementMetricDelta replacement;
};

struct SearchCostContext {
    CostEvaluationContract contract = CostEvaluationContract::SearchGuidance;
    CandidateStage stage = CandidateStage::PhysicalPattern;
    int ripup_round = 0;
    bool high_overflow_phase = false;
    bool final_quality_phase = false;

    bool valid() const {
        return contract == CostEvaluationContract::SearchGuidance &&
               ripup_round >= 0 &&
               !(high_overflow_phase && final_quality_phase);
    }
};

// Search costs are absolute, additive, and nonnegative.  They are intentionally
// not deltas.  Missing components stay unavailable instead of being inferred
// from the exact replacement evaluator.
struct SearchCostBreakdown {
    AuditedMetric wire = {0.0, MetricClass::SearchDistance, false,
                          MetricUnit::SearchWireLength};
    AuditedMetric congestion_price =
        {0.0, MetricClass::SearchDistance, false,
         MetricUnit::SearchCongestionPotential};
    AuditedMetric history_price =
        {0.0, MetricClass::SearchDistance, false,
         MetricUnit::SearchHistoryPotential};
    AuditedMetric via_price =
        {0.0, MetricClass::SearchDistance, false,
         MetricUnit::SearchOrdinaryViaPotential};
    AuditedMetric hbt_price =
        {0.0, MetricClass::SearchDistance, false,
         MetricUnit::SearchHbtPotential};
    AuditedMetric hbt_search_hint =
        {0.0, MetricClass::SearchDistance, false,
         MetricUnit::SearchHbtOpportunityHint};
    AuditedMetric gcell_dual_price =
        {0.0, MetricClass::SearchDistance, false,
         MetricUnit::SearchGcellDualPotential};
    AuditedMetric total_distance =
        {0.0, MetricClass::SearchDistance, false,
         MetricUnit::SearchTotalDistance};

    bool valid() const {
        struct Field {
            const AuditedMetric& metric;
            MetricUnit expected_unit;
        };
        const Field fields[] = {
            {wire, MetricUnit::SearchWireLength},
            {congestion_price, MetricUnit::SearchCongestionPotential},
            {history_price, MetricUnit::SearchHistoryPotential},
            {via_price, MetricUnit::SearchOrdinaryViaPotential},
            {hbt_price, MetricUnit::SearchHbtPotential},
            {hbt_search_hint, MetricUnit::SearchHbtOpportunityHint},
            {gcell_dual_price, MetricUnit::SearchGcellDualPotential},
            {total_distance, MetricUnit::SearchTotalDistance},
        };
        for (const Field& field : fields) {
            if (!field.metric.available) continue;
            if (field.metric.metric_class != MetricClass::SearchDistance ||
                field.metric.unit != field.expected_unit ||
                !std::isfinite(field.metric.value) ||
                field.metric.value < 0.0)
                return false;
        }
        return true;
    }

    bool available() const {
        return wire.available || congestion_price.available ||
               history_price.available || via_price.available ||
               hbt_price.available || hbt_search_hint.available ||
               gcell_dual_price.available ||
               total_distance.available;
    }

    double total() const {
        if (total_distance.available) return total_distance.value;
        double sum = 0.0;
        const AuditedMetric fields[] = {wire, congestion_price, history_price,
                                        via_price, hbt_price,
                                        hbt_search_hint, gcell_dual_price};
        for (const AuditedMetric& field : fields)
            if (field.available) sum += field.value;
        return sum;
    }
};

struct SearchEdgeCostBreakdown {
    SearchCostContext context;
    SearchCostBreakdown components;

    bool valid() const {
        return context.valid() && components.valid();
    }

    double total() const {
        return components.total();
    }
};

struct RoutingCandidateAuditInput {
    RoutingCandidateDelta current_delta;
    RoutingCandidateEvidence current_evidence;
    RoutingCandidatePolicy current_policy;
    HardFeasibilityResult hard;
    ReplacementMetricDelta replacement;
    SearchCostBreakdown search;
    double total_overflow_epsilon = 0.0;
    bool ordinary_via_site_counts_available = false;
    int ordinary_via_touched_sites = 0;
    int ordinary_via_added_sites = 0;
    int ordinary_via_released_sites = 0;
};

inline std::int64_t quantizeRoutingRankingMetric(
    double value,
    double scale = 1.0e6) {
    if (!std::isfinite(value)) {
        return value < 0.0 ? std::numeric_limits<std::int64_t>::min()
                           : std::numeric_limits<std::int64_t>::max();
    }
    const long double scaled =
        static_cast<long double>(value) * static_cast<long double>(scale);
    const long double lo = static_cast<long double>(
        std::numeric_limits<std::int64_t>::min() + 1);
    const long double hi = static_cast<long double>(
        std::numeric_limits<std::int64_t>::max() - 1);
    if (scaled <= lo) return std::numeric_limits<std::int64_t>::min() + 1;
    if (scaled >= hi) return std::numeric_limits<std::int64_t>::max() - 1;
    return static_cast<std::int64_t>(std::llround(scaled));
}

// This key contains quantized measurements only.  A router adds its stable
// candidate identity as the final tie-break, making ranking independent of
// worker completion order and insignificant floating-point noise.
struct RoutingCandidateRankingKey {
    RoutingCandidateRankingMode mode =
        RoutingCandidateRankingMode::PhysicalMazeTofFirst;
    int intent_priority = 1;
    int progress_priority = 5;
    std::int64_t max_ratio = 0;
    std::int64_t max_pressure = 0;
    std::int64_t ace = 0;
    std::int64_t overflow_percent = 0;
    std::int64_t overflow = 0;
    std::int64_t access_worst = 0;
    std::int64_t access_hotspots = 0;
    std::int64_t access_excess = 0;
    std::int64_t access_energy = 0;
    std::int64_t wire = 0;
    std::int64_t history = 0;
    std::int64_t hbt_official = 0;
    std::int64_t via = 0;
    std::int64_t hbt = 0;

    friend bool operator<(const RoutingCandidateRankingKey& lhs,
                          const RoutingCandidateRankingKey& rhs) {
        if (lhs.intent_priority != rhs.intent_priority)
            return lhs.intent_priority < rhs.intent_priority;
        if (lhs.mode != rhs.mode)
            return static_cast<int>(lhs.mode) < static_cast<int>(rhs.mode);
        if (lhs.mode == RoutingCandidateRankingMode::PhysicalMazeTofFirst) {
            return std::tie(lhs.overflow, lhs.access_worst,
                            lhs.access_hotspots, lhs.access_excess,
                            lhs.access_energy, lhs.ace, lhs.wire,
                            lhs.hbt_official, lhs.via, lhs.hbt,
                            lhs.progress_priority, lhs.max_ratio,
                            lhs.max_pressure, lhs.overflow_percent,
                            lhs.history) <
                   std::tie(rhs.overflow, rhs.access_worst,
                            rhs.access_hotspots, rhs.access_excess,
                            rhs.access_energy, rhs.ace, rhs.wire,
                            rhs.hbt_official, rhs.via, rhs.hbt,
                            rhs.progress_priority, rhs.max_ratio,
                            rhs.max_pressure, rhs.overflow_percent,
                            rhs.history);
        }
        return std::tie(lhs.progress_priority, lhs.max_ratio,
                        lhs.max_pressure, lhs.ace, lhs.overflow_percent,
                        lhs.overflow, lhs.access_worst,
                        lhs.access_hotspots, lhs.access_excess,
                        lhs.access_energy, lhs.wire, lhs.history,
                        lhs.hbt_official, lhs.via, lhs.hbt) <
               std::tie(rhs.progress_priority, rhs.max_ratio,
                        rhs.max_pressure, rhs.ace, rhs.overflow_percent,
                        rhs.overflow, rhs.access_worst,
                        rhs.access_hotspots, rhs.access_excess,
                        rhs.access_energy, rhs.wire, rhs.history,
                        rhs.hbt_official, rhs.via, rhs.hbt);
    }

    friend bool operator==(const RoutingCandidateRankingKey& lhs,
                           const RoutingCandidateRankingKey& rhs) {
        return !(lhs < rhs) && !(rhs < lhs);
    }
};

struct RoutingCandidateDecision {
    bool accepted = false;
    CandidateRejectReason reason = CandidateRejectReason::NoObjectiveProgress;
    bool max_progress = false;
    bool ace_progress = false;
    bool overflow_progress = false;
    bool wire_progress = false;
    bool history_progress = false;
    bool physical_access_progress = false;
    bool accepted_by_max_gcell = false;
    bool accepted_by_ace = false;
    bool accepted_by_overflow = false;
    bool accepted_by_wire = false;
    bool accepted_by_history = false;
    bool accepted_by_physical_access = false;
    RoutingCandidateRankingKey ranking_key;
};

struct RoutingCandidateCounterfactualVerdicts {
    RoutingCandidateDecision current;
    RoutingCandidateDecision total_overflow_first_epsilon;
    RoutingCandidateDecision no_max_gcell_gate;
    RoutingCandidateDecision no_repeated_via_mixing;
    RoutingCandidateDecision hard_hbt_only;
};

struct RoutingCandidateAuditResult {
    RoutingCandidateCounterfactualVerdicts verdicts;
    bool search_distance_available = false;
    bool via_units_available = false;
    bool hbt_units_available = false;
    bool hbt_site_feasibility_known = false;
    bool hbt_search_hint_available = false;
};

enum class RoutingCandidateAuditComponent : std::uint8_t {
    TotalOverflow = 0,
    Ace,
    StageCost,
    HbtOfficial,
    ViaProxy,
    HbtLocal,
    MaxRatio,
    MaxPressure,
    History,
    SearchDistance,
    Count,
};

constexpr std::size_t kRoutingCandidateAuditComponentCount =
    static_cast<std::size_t>(RoutingCandidateAuditComponent::Count);
constexpr std::size_t kRoutingCandidateAuditMagnitudeBucketCount = 12;

inline const std::array<double, kRoutingCandidateAuditMagnitudeBucketCount>&
routingCandidateAuditMagnitudeBucketUpperBounds() {
    static const std::array<double, kRoutingCandidateAuditMagnitudeBucketCount>
        bounds{{0.0, 1.0e-6, 1.0e-3, 1.0e-1, 1.0, 10.0, 100.0,
                1.0e3, 1.0e4, 1.0e5, 1.0e6,
                std::numeric_limits<double>::infinity()}};
    return bounds;
}

inline const char* routingCandidateAuditComponentName(
    RoutingCandidateAuditComponent component) {
    switch (component) {
    case RoutingCandidateAuditComponent::TotalOverflow:
        return "tof";
    case RoutingCandidateAuditComponent::Ace:
        return "ace";
    case RoutingCandidateAuditComponent::StageCost:
        return "stage_cost";
    case RoutingCandidateAuditComponent::HbtOfficial:
        return "hbt_official";
    case RoutingCandidateAuditComponent::ViaProxy:
        return "via_proxy";
    case RoutingCandidateAuditComponent::HbtLocal:
        return "hbt_local";
    case RoutingCandidateAuditComponent::MaxRatio:
        return "max_ratio";
    case RoutingCandidateAuditComponent::MaxPressure:
        return "max_pressure";
    case RoutingCandidateAuditComponent::History:
        return "history";
    case RoutingCandidateAuditComponent::SearchDistance:
        return "search_distance";
    case RoutingCandidateAuditComponent::Count:
        break;
    }
    return "unknown";
}

inline std::size_t routingCandidateAuditMagnitudeBucket(double value) {
    if (!std::isfinite(value)) return kRoutingCandidateAuditMagnitudeBucketCount;
    const double magnitude = std::fabs(value);
    const auto& bounds = routingCandidateAuditMagnitudeBucketUpperBounds();
    for (std::size_t i = 0; i < bounds.size(); ++i)
        if (magnitude <= bounds[i]) return i;
    return bounds.size() - 1;
}


constexpr std::size_t kCandidateRejectReasonCount =
    static_cast<std::size_t>(CandidateRejectReason::NoObjectiveProgress) + 1;

struct RoutingCandidateAuditCounters {
    std::atomic<std::uint64_t> candidates{0};
    std::atomic<std::uint64_t> current_accepted{0};
    std::atomic<std::uint64_t> current_mismatch{0};
    std::atomic<std::uint64_t> tof_first_disagreement{0};
    std::atomic<std::uint64_t> no_max_disagreement{0};
    std::atomic<std::uint64_t> no_via_mix_disagreement{0};
    std::atomic<std::uint64_t> hard_hbt_disagreement{0};
    std::atomic<std::uint64_t> search_distance_available{0};
    std::atomic<std::uint64_t> via_units_available{0};
    std::atomic<std::uint64_t> hbt_units_available{0};
    std::atomic<std::uint64_t> hbt_site_feasibility_known{0};
    std::atomic<std::uint64_t> replacement_total_overflow_available{0};
    std::atomic<std::uint64_t> replacement_max_gcell_available{0};
    std::atomic<std::uint64_t> replacement_ace_available{0};
    std::atomic<std::uint64_t> replacement_wirelength_available{0};
    std::array<std::atomic<std::uint64_t>, kCandidateRejectReasonCount>
        current_reject_reasons{};
    // Per-sub-condition breakdown of AccessRisk rejections.  Each sub-condition
    // is counted independently (a candidate may fire several), plus a
    // `multiple` counter for candidates that tripped more than one.
    std::atomic<std::uint64_t> access_risk_unavailable{0};
    std::atomic<std::uint64_t> access_risk_new_overfull{0};
    std::atomic<std::uint64_t> access_risk_worst_utilization{0};
    std::atomic<std::uint64_t> access_risk_total_excess{0};
    std::atomic<std::uint64_t> access_risk_convex_energy{0};
    std::atomic<std::uint64_t> access_risk_multiple{0};
    std::array<
        std::array<std::atomic<std::uint64_t>,
                   kRoutingCandidateAuditMagnitudeBucketCount>,
        kRoutingCandidateAuditComponentCount> component_magnitude{};
    std::array<
        std::array<std::atomic<std::uint64_t>,
                   kRoutingCandidateAuditMagnitudeBucketCount>,
        kRoutingCandidateAuditComponentCount> accepted_component_magnitude{};
    std::atomic<std::uint64_t> max_progress_candidates{0};
    std::atomic<std::uint64_t> max_progress_ratio_improved{0};
    std::atomic<std::uint64_t> max_progress_pressure_improved{0};
    std::atomic<double> max_progress_ratio_delta_sum{0.0};
    std::atomic<double> max_progress_pressure_delta_sum{0.0};
    std::atomic<std::uint64_t> accepted_by_max_gcell{0};
    std::atomic<std::uint64_t> accepted_by_ace{0};
    std::atomic<std::uint64_t> accepted_by_overflow{0};
    std::atomic<std::uint64_t> accepted_by_wire{0};
    std::atomic<std::uint64_t> accepted_by_history{0};
    std::atomic<double> accepted_total_overflow_delta{0.0};
    std::atomic<double> accepted_max_gcell_delta{0.0};
    std::atomic<double> accepted_ace_delta{0.0};
    std::atomic<double> accepted_wirelength_delta{0.0};
    std::atomic<double> accepted_wire_marginal_proxy_delta{0.0};
    std::atomic<double> accepted_via_units_delta{0.0};
    std::atomic<double> accepted_via_shadow_lower_delta{0.0};
    std::atomic<double> accepted_via_shadow_upper_delta{0.0};
    std::atomic<double> accepted_via_soft_capacity_delta{0.0};
    std::atomic<double> accepted_via_soft_linear_delta{0.0};
    std::atomic<double> accepted_via_soft_near_full_delta{0.0};
    std::atomic<double> accepted_via_soft_overflow_delta{0.0};
    std::atomic<double> accepted_via_soft_zero_proxy_delta{0.0};
    std::atomic<double> accepted_via_drt_proxy_delta{0.0};
    std::atomic<double> accepted_via_proxy_delta{0.0};
    std::atomic<std::uint64_t> via_zero_proxy_risk_rejects{0};
    std::atomic<std::uint64_t> via_site_counts_available{0};
    std::atomic<std::uint64_t> via_touched_sites_sum{0};
    std::atomic<std::uint64_t> accepted_via_touched_sites_sum{0};
    std::atomic<std::uint64_t> accepted_via_added_sites_sum{0};
    std::atomic<std::uint64_t> accepted_via_released_sites_sum{0};
    std::atomic<double> accepted_hbt_units_delta{0.0};
    std::atomic<double> accepted_hbt_official_excess_delta{0.0};
    std::atomic<double> accepted_hbt_local_proxy_delta{0.0};
    std::atomic<double> accepted_hbt_opportunity_delta{0.0};
    std::atomic<double> accepted_hbt_access_wire_delta{0.0};
    std::atomic<double> accepted_hbt_ordinary_via_shadow_delta{0.0};
    std::atomic<double> accepted_hbt_ordinary_via_soft_delta{0.0};
    std::atomic<double> accepted_hbt_site_scarcity_delta{0.0};
    std::atomic<double> accepted_hbt_timing_delta{0.0};
    std::atomic<double> accepted_hbt_drt_proxy_delta{0.0};
    std::atomic<double> search_distance_sum{0.0};
    std::atomic<std::uint64_t> hbt_search_hint_available{0};
    std::atomic<double> hbt_search_hint_sum{0.0};
    std::atomic<std::uint64_t> audit_cpu_nanoseconds{0};
};

struct RoutingCandidateAuditSnapshot {
    std::uint64_t candidates = 0;
    std::uint64_t current_accepted = 0;
    std::uint64_t current_mismatch = 0;
    std::uint64_t tof_first_disagreement = 0;
    std::uint64_t no_max_disagreement = 0;
    std::uint64_t no_via_mix_disagreement = 0;
    std::uint64_t hard_hbt_disagreement = 0;
    std::uint64_t search_distance_available = 0;
    std::uint64_t via_units_available = 0;
    std::uint64_t hbt_units_available = 0;
    std::uint64_t hbt_site_feasibility_known = 0;
    std::uint64_t replacement_total_overflow_available = 0;
    std::uint64_t replacement_max_gcell_available = 0;
    std::uint64_t replacement_ace_available = 0;
    std::uint64_t replacement_wirelength_available = 0;
    std::array<std::uint64_t, kCandidateRejectReasonCount>
        current_reject_reasons{};
    std::uint64_t access_risk_unavailable = 0;
    std::uint64_t access_risk_new_overfull = 0;
    std::uint64_t access_risk_worst_utilization = 0;
    std::uint64_t access_risk_total_excess = 0;
    std::uint64_t access_risk_convex_energy = 0;
    std::uint64_t access_risk_multiple = 0;
    std::array<
        std::array<std::uint64_t,
                   kRoutingCandidateAuditMagnitudeBucketCount>,
        kRoutingCandidateAuditComponentCount> component_magnitude{};
    std::array<
        std::array<std::uint64_t,
                   kRoutingCandidateAuditMagnitudeBucketCount>,
        kRoutingCandidateAuditComponentCount> accepted_component_magnitude{};
    std::uint64_t max_progress_candidates = 0;
    std::uint64_t max_progress_ratio_improved = 0;
    std::uint64_t max_progress_pressure_improved = 0;
    double max_progress_ratio_delta_sum = 0.0;
    double max_progress_pressure_delta_sum = 0.0;
    std::uint64_t accepted_by_max_gcell = 0;
    std::uint64_t accepted_by_ace = 0;
    std::uint64_t accepted_by_overflow = 0;
    std::uint64_t accepted_by_wire = 0;
    std::uint64_t accepted_by_history = 0;
    double accepted_total_overflow_delta = 0.0;
    double accepted_max_gcell_delta = 0.0;
    double accepted_ace_delta = 0.0;
    double accepted_wirelength_delta = 0.0;
    double accepted_wire_marginal_proxy_delta = 0.0;
    double accepted_via_units_delta = 0.0;
    double accepted_via_shadow_lower_delta = 0.0;
    double accepted_via_shadow_upper_delta = 0.0;
    double accepted_via_soft_capacity_delta = 0.0;
    double accepted_via_soft_linear_delta = 0.0;
    double accepted_via_soft_near_full_delta = 0.0;
    double accepted_via_soft_overflow_delta = 0.0;
    double accepted_via_soft_zero_proxy_delta = 0.0;
    double accepted_via_drt_proxy_delta = 0.0;
    double accepted_via_proxy_delta = 0.0;
    std::uint64_t via_zero_proxy_risk_rejects = 0;
    std::uint64_t via_site_counts_available = 0;
    std::uint64_t via_touched_sites_sum = 0;
    std::uint64_t accepted_via_touched_sites_sum = 0;
    std::uint64_t accepted_via_added_sites_sum = 0;
    std::uint64_t accepted_via_released_sites_sum = 0;
    double accepted_hbt_units_delta = 0.0;
    double accepted_hbt_official_excess_delta = 0.0;
    double accepted_hbt_local_proxy_delta = 0.0;
    double accepted_hbt_opportunity_delta = 0.0;
    double accepted_hbt_access_wire_delta = 0.0;
    double accepted_hbt_ordinary_via_shadow_delta = 0.0;
    double accepted_hbt_ordinary_via_soft_delta = 0.0;
    double accepted_hbt_site_scarcity_delta = 0.0;
    double accepted_hbt_timing_delta = 0.0;
    double accepted_hbt_drt_proxy_delta = 0.0;
    double search_distance_sum = 0.0;
    std::uint64_t hbt_search_hint_available = 0;
    double hbt_search_hint_sum = 0.0;
    std::uint64_t audit_cpu_nanoseconds = 0;
};

// Stage-level commit ownership contract. Search prices may rank candidates,
// but only declared hard facts and replacement deltas may own a commit verdict.
struct RoutingStageCommitContract {
    CandidateStage stage = CandidateStage::PhysicalPattern;
    CostEvaluationContract contract =
        CostEvaluationContract::ReplacementAcceptance;
    const char* manifest_stage_name = "physical_pattern";
    const char* public_stage_name = "Physical_Pattern_Routing";
    const char* hard_commit_owners =
        "legal_geometry,connected,zero_capacity_addition,hbt_site_feasibility";
    const char* primary_commit_owner = "total_overflow_non_regression";
    const char* bounded_secondary_commit_owners = "none";
    const char* opt_in_commit_owners = "none";
    const char* ranking_only_signals =
        "search_distance,ordinary_via_soft_proxy,hbt_local_proxy";
    bool search_distance_can_own_commit = false;
    bool ordinary_via_soft_proxy_can_own_commit = false;
    bool hbt_local_proxy_can_own_commit = false;
    bool max_gcell_default_can_own_commit = false;
};

inline const std::array<RoutingStageCommitContract, 4>&
routingStageCommitContracts() {
    static const std::array<RoutingStageCommitContract, 4> contracts = {{
        {CandidateStage::CaRsmt,
         CostEvaluationContract::ReplacementAcceptance,
         "ca_rsmt",
         "RSMT_Topology_Construction",
         "finite_inputs,edge_budget_guard",
         "projected_die_direction_pressure_or_projected_wire_cost_under_symmetric_epsilon",
         "none",
         "none",
         "search_distance,ordinary_via_soft_proxy,hbt_local_proxy,max_gcell_default",
         false, false, false, false},
        {CandidateStage::AbstractPattern,
         CostEvaluationContract::ReplacementAcceptance,
         "abstract_pattern",
         "Abstract_Pattern_Routing",
         "legal_geometry,connected,zero_capacity_addition,hbt_site_feasibility",
         "abstract_route_cost_or_projected_pressure_progress",
         "hbt_over_30_percent_as_score_aware_delta_only",
         "none",
         "search_distance,ordinary_via_soft_proxy,hbt_local_proxy,hbt_opportunity_hint,max_gcell_default",
         false, false, false, false},
        {CandidateStage::PhysicalPattern,
         CostEvaluationContract::ReplacementAcceptance,
         "physical_pattern",
         "Physical_Pattern_Routing",
         "legal_geometry,connected,zero_capacity_addition,hbt_site_feasibility",
         "total_overflow_non_regression_then_total_overflow_or_overflow_percent_progress",
         "max_gcell_pressure,ACE,backend_congestion_potential,negotiated_history_under_no_TOF_regression_and_no_new_hotspot",
         "P1_MAX_GCELL_PRIORITY_MODE_escalates_max_gcell_from_secondary_to_targeted_priority",
         "search_distance,ordinary_via_soft_proxy,hbt_local_proxy,hbt_opportunity_hint",
         false, false, false, true},
        {CandidateStage::Maze,
         CostEvaluationContract::ReplacementAcceptance,
         "maze",
         "Maze_Routing",
         "legal_geometry,connected,zero_capacity_addition,hbt_site_feasibility",
         "total_overflow_non_regression_then_total_overflow_or_overflow_percent_progress",
         "max_gcell_pressure,ACE,physical_wirelength_or_backend_congestion_potential,negotiated_history_or_fragmentation_under_no_TOF_regression_and_no_new_hotspot",
         "P1_MAX_GCELL_PRIORITY_MODE_escalates_max_gcell_from_secondary_to_targeted_priority",
         "search_distance,ordinary_via_soft_proxy,hbt_local_proxy,hbt_opportunity_hint",
         false, false, false, true},
    }};
    return contracts;
}

inline const RoutingStageCommitContract& routingStageCommitContract(
    CandidateStage stage) {
    const auto& contracts = routingStageCommitContracts();
    return contracts[static_cast<std::size_t>(stage)];
}

inline bool routingStageCommitContractValid() {
    const auto& contracts = routingStageCommitContracts();
    if (contracts.size() != 4) return false;
    for (std::size_t i = 0; i < contracts.size(); ++i) {
        const RoutingStageCommitContract& contract = contracts[i];
        if (static_cast<std::size_t>(contract.stage) != i)
            return false;
        if (contract.contract !=
            CostEvaluationContract::ReplacementAcceptance)
            return false;
        if (contract.search_distance_can_own_commit ||
            contract.ordinary_via_soft_proxy_can_own_commit ||
            contract.hbt_local_proxy_can_own_commit)
            return false;
        if (contract.manifest_stage_name == nullptr ||
            contract.manifest_stage_name[0] == '\0' ||
            contract.public_stage_name == nullptr ||
            contract.public_stage_name[0] == '\0' ||
            contract.hard_commit_owners == nullptr ||
            contract.hard_commit_owners[0] == '\0' ||
            contract.primary_commit_owner == nullptr ||
            contract.primary_commit_owner[0] == '\0' ||
            contract.ranking_only_signals == nullptr ||
            contract.ranking_only_signals[0] == '\0')
            return false;
    }
    return true;
}

inline RoutingAdaptiveCostSchedule activeRoutingAdaptiveCostSchedule;

inline void setActiveRoutingAdaptiveCostSchedule(
    const RoutingAdaptiveCostSchedule& schedule) {
    activeRoutingAdaptiveCostSchedule = schedule;
}

inline const RoutingAdaptiveCostSchedule&
getActiveRoutingAdaptiveCostSchedule() {
    return activeRoutingAdaptiveCostSchedule;
}

inline const char* costEvaluationContractName(
    CostEvaluationContract contract) {
    switch (contract) {
    case CostEvaluationContract::SearchGuidance:
        return "SearchGuidance";
    case CostEvaluationContract::ReplacementAcceptance:
        return "ReplacementAcceptance";
    case CostEvaluationContract::RoundCheckpoint:
        return "RoundCheckpoint";
    case CostEvaluationContract::FinalScoreEvaluation:
        return "FinalScoreEvaluation";
    }
    return "Unknown";
}

// Round checkpoints use a lexicographic congestion contract.  Official GRT
// Total-OF is the primary optimization objective: a material TOF improvement
// may trade a secondary ACE proxy, while a TOF tie must not worsen ACE.  A
// zero-capacity regression remains a hard failure in every case.
inline bool routingTofFirstRoundCheckpointAccepts(
    double total_overflow_improvement,
    double zero_capacity_overflow_improvement,
    double ace_improvement,
    double tolerance = 1.0e-6) {
    tolerance = std::max(0.0, tolerance);
    if (!std::isfinite(total_overflow_improvement) ||
        !std::isfinite(zero_capacity_overflow_improvement) ||
        !std::isfinite(ace_improvement))
        return false;
    if (zero_capacity_overflow_improvement < -tolerance)
        return false;
    if (total_overflow_improvement > tolerance)
        return true;
    if (total_overflow_improvement < -tolerance)
        return false;
    return ace_improvement >= -tolerance;
}

#endif  // F3DGR_ABSTRACT_ROUTE_PART_0

#if defined(F3DGR_ABSTRACT_ROUTE_PART_1)
// ---- moved source boundary: abstract_route/routing_candidate_evaluator.hpp ----


#include <algorithm>
#include <cmath>
#include <climits>
#include <limits>

namespace f3dgr::ch_rsmt {

// Lexicographic fixed-topology die-label objective.  Feasibility and the
// mandatory HBT count are discrete routing contracts, not large weighted
// penalties.  Projected pressure and route cost only break ties after those
// contracts agree, so changing the physical cost scale cannot change the
// minimum-HBT solution.
struct LabelCost {
    bool feasible = false;
    int hbt_count = INT_MAX / 4;
    double projected_pressure = std::numeric_limits<double>::infinity();
    double route_cost = std::numeric_limits<double>::infinity();
};

inline LabelCost zeroLabelCost() {
    return {true, 0, 0.0, 0.0};
}

inline bool betterLabelCost(const LabelCost& lhs, const LabelCost& rhs) {
    if (lhs.feasible != rhs.feasible) return lhs.feasible;
    if (!lhs.feasible) return false;
    if (lhs.hbt_count != rhs.hbt_count)
        return lhs.hbt_count < rhs.hbt_count;

    const double pressure_scale = std::max(
        1.0, std::max(std::fabs(lhs.projected_pressure),
                      std::fabs(rhs.projected_pressure)));
    if (lhs.projected_pressure <
        rhs.projected_pressure - 1.0e-12 * pressure_scale)
        return true;
    if (lhs.projected_pressure >
        rhs.projected_pressure + 1.0e-12 * pressure_scale)
        return false;

    const double cost_scale = std::max(
        1.0, std::max(std::fabs(lhs.route_cost),
                      std::fabs(rhs.route_cost)));
    return lhs.route_cost < rhs.route_cost - 1.0e-12 * cost_scale;
}

inline LabelCost extendLabelCost(const LabelCost& child,
                                 const LabelCost& edge,
                                 bool changes_die) {
    if (!child.feasible || !edge.feasible) return {};
    return {
        true,
        child.hbt_count + edge.hbt_count + (changes_die ? 1 : 0),
        child.projected_pressure + edge.projected_pressure,
        child.route_cost + edge.route_cost,
    };
}

inline bool accumulateLabelCost(LabelCost& total,
                                const LabelCost& contribution) {
    if (!total.feasible || !contribution.feasible) {
        total = {};
        return false;
    }
    total.hbt_count += contribution.hbt_count;
    total.projected_pressure += contribution.projected_pressure;
    total.route_cost += contribution.route_cost;
    return true;
}

}  // namespace f3dgr::ch_rsmt
#endif  // F3DGR_ABSTRACT_ROUTE_PART_1

#if defined(F3DGR_ABSTRACT_ROUTE_PART_2)
// Initial-route objective and solver contract precede the layer DAG,
// matching the original aggregate definition order.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <unordered_map>
#include <type_traits>
#include <utility>
#include <vector>

// Initial-route materialization chooses among explicit domains.  The enum is
// a value contract; solving and publication remain owned by model.hpp.
enum class InitialPlanarScaffoldDomainCpu {
    FrozenAbstractLayerAssignment,
    Compact,
    EvidenceDag,
    ResidualEvidenceDag,
};

namespace f3dgr {
namespace initial_route {

// Lexicographic objective for the basic route-slot builder used by 3D Layer
// Assignment.
//
// Most orders deliberately give the fields no exchange rate.  Their ordering
// is explicit in ObjectiveOrder below; the frozen Layer Assignment order is
// the one named exception and exposes its normalized weights here.
struct Objective {
    bool feasible = false;
    double total_overflow_delta = 0.0;
    // Additive search image of typed physical-access pressure.  These terms
    // are evaluated against the net-ripped cell ledger and break ties only
    // after authoritative TOF and negotiated history.  They are not a commit
    // gate; geometry, connectivity, zero-capacity demand and HBT capacity own
    // feasibility.
    std::int64_t physical_access_new_overfull_cells = 0;
    double physical_access_excess_delta = 0.0;
    double physical_access_energy_delta = 0.0;
    // The aggregate is retained for closure tests and telemetry.  Physical
    // Pattern compares the typed blocks lexicographically: summing unrelated
    // resource families would silently assert a one-to-one exchange rate
    // between an official wire edge, a derived access cell, and an ordinary
    // via site.  Each dimensionless multiplier is charged only to occupancy
    // of the same resource type.
    double negotiated_history_load = 0.0;
    double negotiated_wire_history_load = 0.0;
    double negotiated_access_history_load = 0.0;
    double negotiated_via_history_load = 0.0;
    double wirelength = 0.0;
    double quadratic_energy_delta = 0.0;
    // Common physical-edge energy in microns; legacy diagnostic fields stay
    // in their original units. Full unions merge wire and via shadows first.
    double resource_cost_um = 0.0;
    // Candidate-wide contest hinge.  It is zero below the official free-use
    // threshold and must never be charged on individual HBT arcs.
    double hbt_official_excess_delta = 0.0;
    double via_landing_shadow_delta = 0.0;
    std::int64_t ordinary_via_span = 0;
    // v1 timing-driven PALA (td_pala.hpp): gamma-scaled linearized RC
    // price in regularized-cost units.  Zero unless MYGR_TD_PALA prices
    // the net, so every other order and caller is unchanged.
    double timing_cost = 0.0;
};

inline double objectiveCostUm(const Objective& objective) noexcept {
    if (!objective.feasible) return std::numeric_limits<double>::infinity();
    const auto& c = f3dgr::routing_objective::config();
    const double timing_ps = c.timing_um_per_ps > 0.0
        ? objective.timing_cost / (c.pala_cost_per_um * c.timing_um_per_ps) : 0.0;
    return f3dgr::routing_objective::candidateCostUm(
        objective.wirelength, static_cast<double>(objective.ordinary_via_span),
        objective.resource_cost_um, timing_ps, objective.hbt_official_excess_delta);
}

// Search uses the frozen tangent of the same physical-edge potential;
// complete replacements retain the finite nonlinear energy difference.
inline double resourceAdditionCostUm(double capacity, double before,
                                     double added, bool linearized) noexcept {
    return linearized
        ? f3dgr::routing_objective::config().congestion_um *
              f3dgr::routing_objective::edgeGradient(capacity, before) * added
        : f3dgr::routing_objective::resourceDeltaUm(capacity, before, added);
}

inline constexpr double kFrozenLayerAssignmentWireEnergyWeight = 1.0;
inline constexpr double kFrozenLayerAssignmentAccessEnergyWeight = 1.0;
inline constexpr double kFrozenLayerAssignmentViaLandingWeight = 1.0;
inline constexpr double kFrozenLayerAssignmentViaSpanWeight = 1.0;

// Configure once before routing workers start. Keep the observed via span in
// raw cut units; only the frozen-LA search regularizer gets this multiplier.
// Exact TOF remains the first comparison and all other objective orders keep
// their existing typed-resource ordering.
inline double frozenLayerAssignmentViaSpanCostScale = 1.0;

inline double frozenLayerAssignmentRegularizedCost(
    const Objective& objective) noexcept {
    return kFrozenLayerAssignmentWireEnergyWeight *
               objective.quadratic_energy_delta +
           kFrozenLayerAssignmentAccessEnergyWeight *
               objective.physical_access_energy_delta +
           kFrozenLayerAssignmentViaLandingWeight *
               objective.via_landing_shadow_delta +
           kFrozenLayerAssignmentViaSpanWeight *
               frozenLayerAssignmentViaSpanCostScale *
               static_cast<double>(objective.ordinary_via_span) +
           objective.timing_cost;
}

enum class ObjectiveOrder : unsigned char {
    // T0G0 control: retain the historical Initial decision order so the
    // geometry ablation changes only the advertised G bit.
    CompactWireBeforeConvex = 0,
    // T0G1/T1G1: after exact TOF and raw negotiated-history load tie, prefer
    // the smaller convex residual potential before spending wirelength.  This
    // is what lets an evidence-derived shifted path spread capacity instead of
    // being discarded merely because it is longer.
    EvidenceConvexBeforeWire = 1,
    // Physical Pattern is an authoritative 3D RRR stage.  CUGR-style
    // remaining-resource/access prices guide the search, but they must not
    // hide an immediately available official-overflow descent.  Pathfinder
    // history comes next so a TOF plateau can still move away from persistent
    // congestion.  Wire, access, and via history blocks are compared in that
    // order without a mixed-unit sum; physical access is then a continuous
    // detailed-routability price before convex spreading and wirelength.
    PhysicalTofHistoryAccessBeforeConvexWire = 2,
    // Second traceback used by Physical Pattern after the authoritative
    // TOF-first traceback has no admissible replacement.  The Pathfinder
    // reduced cost has one demand unit on both sides:
    //
    //   total overflow + sum_r history[r] * demand[r].
    //
    // Keeping this order in the same complete Pattern DAG lets a net cross a
    // TOF plateau without opening a Maze search.  The outer authoritative
    // checkpoint remains responsible for the route image that leaves the
    // Physical stage.
    PhysicalReducedCostAccessBeforeConvexWire = 3,
    // Frozen XY/die/HBT topology: preserve exact wire-overflow priority, then
    // trade capacity-normalized wire and landing energy against via span.
    FrozenLayerAssignmentViaRegularized = 4,
};

inline bool validObjectiveOrder(ObjectiveOrder order) noexcept {
    return order == ObjectiveOrder::CompactWireBeforeConvex ||
           order == ObjectiveOrder::EvidenceConvexBeforeWire ||
           order ==
               ObjectiveOrder::PhysicalTofHistoryAccessBeforeConvexWire ||
           order ==
               ObjectiveOrder::PhysicalReducedCostAccessBeforeConvexWire ||
           order ==
               ObjectiveOrder::FrozenLayerAssignmentViaRegularized;
}

inline Objective zeroObjective() {
    Objective value;
    value.feasible = true;
    return value;
}

inline Objective addObjectives(const Objective& lhs, const Objective& rhs) {
    if (!lhs.feasible || !rhs.feasible) return {};
    Objective sum;
    sum.feasible = true;
    sum.total_overflow_delta =
        lhs.total_overflow_delta + rhs.total_overflow_delta;
    sum.physical_access_new_overfull_cells =
        lhs.physical_access_new_overfull_cells +
        rhs.physical_access_new_overfull_cells;
    sum.physical_access_excess_delta =
        lhs.physical_access_excess_delta +
        rhs.physical_access_excess_delta;
    sum.physical_access_energy_delta =
        lhs.physical_access_energy_delta +
        rhs.physical_access_energy_delta;
    sum.negotiated_history_load =
        lhs.negotiated_history_load + rhs.negotiated_history_load;
    sum.negotiated_wire_history_load =
        lhs.negotiated_wire_history_load +
        rhs.negotiated_wire_history_load;
    sum.negotiated_access_history_load =
        lhs.negotiated_access_history_load +
        rhs.negotiated_access_history_load;
    sum.negotiated_via_history_load =
        lhs.negotiated_via_history_load +
        rhs.negotiated_via_history_load;
    sum.wirelength = lhs.wirelength + rhs.wirelength;
    sum.quadratic_energy_delta =
        lhs.quadratic_energy_delta + rhs.quadratic_energy_delta;
    sum.resource_cost_um = lhs.resource_cost_um + rhs.resource_cost_um;
    sum.hbt_official_excess_delta =
        lhs.hbt_official_excess_delta + rhs.hbt_official_excess_delta;
    sum.via_landing_shadow_delta =
        lhs.via_landing_shadow_delta + rhs.via_landing_shadow_delta;
    sum.ordinary_via_span =
        lhs.ordinary_via_span + rhs.ordinary_via_span;
    sum.timing_cost = lhs.timing_cost + rhs.timing_cost;
    return sum;
}

inline Objective subtractObjectives(const Objective& lhs,
                                    const Objective& rhs) {
    if (!lhs.feasible || !rhs.feasible) return {};
    Objective difference;
    difference.feasible = true;
    difference.total_overflow_delta =
        lhs.total_overflow_delta - rhs.total_overflow_delta;
    difference.physical_access_new_overfull_cells =
        lhs.physical_access_new_overfull_cells -
        rhs.physical_access_new_overfull_cells;
    difference.physical_access_excess_delta =
        lhs.physical_access_excess_delta -
        rhs.physical_access_excess_delta;
    difference.physical_access_energy_delta =
        lhs.physical_access_energy_delta -
        rhs.physical_access_energy_delta;
    difference.negotiated_history_load =
        lhs.negotiated_history_load - rhs.negotiated_history_load;
    difference.negotiated_wire_history_load =
        lhs.negotiated_wire_history_load -
        rhs.negotiated_wire_history_load;
    difference.negotiated_access_history_load =
        lhs.negotiated_access_history_load -
        rhs.negotiated_access_history_load;
    difference.negotiated_via_history_load =
        lhs.negotiated_via_history_load -
        rhs.negotiated_via_history_load;
    difference.wirelength = lhs.wirelength - rhs.wirelength;
    difference.quadratic_energy_delta =
        lhs.quadratic_energy_delta - rhs.quadratic_energy_delta;
    difference.resource_cost_um = lhs.resource_cost_um - rhs.resource_cost_um;
    difference.hbt_official_excess_delta =
        lhs.hbt_official_excess_delta - rhs.hbt_official_excess_delta;
    difference.via_landing_shadow_delta =
        lhs.via_landing_shadow_delta - rhs.via_landing_shadow_delta;
    difference.ordinary_via_span =
        lhs.ordinary_via_span - rhs.ordinary_via_span;
    difference.timing_cost = lhs.timing_cost - rhs.timing_cost;
    return difference;
}

inline int compareScalar(double lhs, double rhs) {
    if (!std::isfinite(lhs)) return std::isfinite(rhs) ? 1 : 0;
    if (!std::isfinite(rhs)) return -1;
    const double scale = std::max(1.0, std::max(std::fabs(lhs),
                                                std::fabs(rhs)));
    const double tolerance = 1.0e-12 * scale;
    if (lhs < rhs - tolerance) return -1;
    if (lhs > rhs + tolerance) return 1;
    return 0;
}

// v2 LA-RRR negotiated congestion: while set, the frozen/v2 via-regularized
// order compares TOF + negotiated wire history first (PathFinder-style).
// Toggled only between LA-RRR passes; read-only during parallel solves.
inline bool& laRrrHistoryFirst() {
    static bool enabled = false;
    return enabled;
}

// v2 LA-RRR soft negotiation (PathFinder): while enabled, the frozen/v2
// via-regularized order ranks by one additive scalar
//   tof_weight * TOF + regularized cost + history_weight * wire history,
// which keeps the per-segment layer DAG exact (linear in additive fields).
// Set only between passes; read-only during parallel solves.
struct LaRrrSoftCost {
    bool enabled = false;
    double tof_weight = 1.0;
    double history_weight = 1.0;
    double wirelength_weight_per_dbu = 0.0;   // detour price in soft passes
};
inline LaRrrSoftCost& laRrrSoftCost() {
    static LaRrrSoftCost state;
    return state;
}

inline int compareObjectives(
    const Objective& lhs,
    const Objective& rhs,
    ObjectiveOrder order = ObjectiveOrder::CompactWireBeforeConvex) {
    if (lhs.feasible != rhs.feasible) return lhs.feasible ? -1 : 1;
    if (!lhs.feasible) return 0;
    int comparison = 0;
    if (f3dgr::routing_objective::config().enabled) {
        comparison = compareScalar(objectiveCostUm(lhs), objectiveCostUm(rhs));
        if (comparison != 0) return comparison;
        // Deterministic tie only; overflow is already priced per edge in J.
        return compareScalar(lhs.wirelength, rhs.wirelength);
    }
    if (order == ObjectiveOrder::FrozenLayerAssignmentViaRegularized &&
        laRrrSoftCost().enabled) {
        const LaRrrSoftCost& soft = laRrrSoftCost();
        const double lhs_soft =
            soft.tof_weight * lhs.total_overflow_delta +
            frozenLayerAssignmentRegularizedCost(lhs) +
            soft.history_weight * lhs.negotiated_wire_history_load +
            soft.wirelength_weight_per_dbu * lhs.wirelength;
        const double rhs_soft =
            soft.tof_weight * rhs.total_overflow_delta +
            frozenLayerAssignmentRegularizedCost(rhs) +
            soft.history_weight * rhs.negotiated_wire_history_load +
            soft.wirelength_weight_per_dbu * rhs.wirelength;
        comparison = compareScalar(lhs_soft, rhs_soft);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.total_overflow_delta,
                                   rhs.total_overflow_delta);
        if (comparison != 0) return comparison;
        if (lhs.ordinary_via_span != rhs.ordinary_via_span)
            return lhs.ordinary_via_span < rhs.ordinary_via_span ? -1 : 1;
        comparison = compareScalar(lhs.wirelength, rhs.wirelength);
        if (comparison != 0) return comparison;
        return compareScalar(lhs.hbt_official_excess_delta,
                             rhs.hbt_official_excess_delta);
    }
    if (order ==
            ObjectiveOrder::PhysicalReducedCostAccessBeforeConvexWire ||
        (order == ObjectiveOrder::FrozenLayerAssignmentViaRegularized &&
         laRrrHistoryFirst())) {
        comparison = compareScalar(
            lhs.total_overflow_delta + lhs.negotiated_history_load,
            rhs.total_overflow_delta + rhs.negotiated_history_load);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.total_overflow_delta,
                                   rhs.total_overflow_delta);
    } else {
        comparison = compareScalar(lhs.total_overflow_delta,
                                   rhs.total_overflow_delta);
    }
    if (comparison != 0) return comparison;
    if (order == ObjectiveOrder::FrozenLayerAssignmentViaRegularized) {
        const double lhs_quality =
            frozenLayerAssignmentRegularizedCost(lhs);
        const double rhs_quality =
            frozenLayerAssignmentRegularizedCost(rhs);
        comparison = compareScalar(lhs_quality, rhs_quality);
        if (comparison != 0) return comparison;
        if (lhs.ordinary_via_span != rhs.ordinary_via_span)
            return lhs.ordinary_via_span < rhs.ordinary_via_span ? -1 : 1;
        comparison = compareScalar(lhs.via_landing_shadow_delta,
                                   rhs.via_landing_shadow_delta);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.quadratic_energy_delta,
                                   rhs.quadratic_energy_delta);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.wirelength, rhs.wirelength);
        if (comparison != 0) return comparison;
        return compareScalar(lhs.hbt_official_excess_delta,
                             rhs.hbt_official_excess_delta);
    }
    if (order ==
            ObjectiveOrder::PhysicalTofHistoryAccessBeforeConvexWire ||
        order ==
            ObjectiveOrder::PhysicalReducedCostAccessBeforeConvexWire) {
        comparison = compareScalar(lhs.negotiated_wire_history_load,
                                   rhs.negotiated_wire_history_load);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.negotiated_access_history_load,
                                   rhs.negotiated_access_history_load);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.negotiated_via_history_load,
                                   rhs.negotiated_via_history_load);
        if (comparison != 0) return comparison;
        if (lhs.physical_access_new_overfull_cells !=
            rhs.physical_access_new_overfull_cells)
            return lhs.physical_access_new_overfull_cells <
                    rhs.physical_access_new_overfull_cells
                ? -1 : 1;
        int access_comparison = compareScalar(
            lhs.physical_access_excess_delta,
            rhs.physical_access_excess_delta);
        if (access_comparison != 0) return access_comparison;
        access_comparison = compareScalar(
            lhs.physical_access_energy_delta,
            rhs.physical_access_energy_delta);
        if (access_comparison != 0) return access_comparison;
    } else {
        comparison = compareScalar(lhs.negotiated_history_load,
                                   rhs.negotiated_history_load);
        if (comparison != 0) return comparison;
    }
    if (order == ObjectiveOrder::EvidenceConvexBeforeWire ||
        order ==
            ObjectiveOrder::PhysicalTofHistoryAccessBeforeConvexWire ||
        order ==
            ObjectiveOrder::PhysicalReducedCostAccessBeforeConvexWire) {
        comparison = compareScalar(lhs.quadratic_energy_delta,
                                   rhs.quadratic_energy_delta);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.wirelength, rhs.wirelength);
        if (comparison != 0) return comparison;
    } else {
        comparison = compareScalar(lhs.wirelength, rhs.wirelength);
        if (comparison != 0) return comparison;
        comparison = compareScalar(lhs.quadratic_energy_delta,
                                   rhs.quadratic_energy_delta);
        if (comparison != 0) return comparison;
    }
    comparison = compareScalar(lhs.hbt_official_excess_delta,
                               rhs.hbt_official_excess_delta);
    if (comparison != 0) return comparison;
    comparison = compareScalar(lhs.via_landing_shadow_delta,
                               rhs.via_landing_shadow_delta);
    if (comparison != 0) return comparison;
    if (lhs.ordinary_via_span != rhs.ordinary_via_span)
        return lhs.ordinary_via_span < rhs.ordinary_via_span ? -1 : 1;
    return 0;
}

struct Arc {
    // Stable structural identity, independent of insertion or traversal order.
    std::uint64_t stable_id = 0;
    int parent_layer = -1;
    int child_layer = -1;
    Objective intrinsic;
    // Opaque production payload (normally an index into a physical path pool).
    int payload_index = -1;
};

struct TreeEdge {
    std::uint64_t stable_id = 0;
    int parent = -1;
    int child = -1;
    mutable std::vector<Arc> arcs;
    // A compressed run can consume the already solved child message and
    // publish only one exact winner for each parent layer.  The callback is
    // evaluated once, lazily, during the postorder whole-tree recurrence.
    std::function<std::vector<Arc>(
        const std::vector<Objective>&,
        const std::vector<std::uint64_t>&)> implicit_arc_builder;
};

struct TreeNode {
    std::uint64_t stable_id = 0;
    std::vector<int> hard_anchor_layers;
    // Edge indices, sorted by the child's structural key before solve().
    std::vector<int> child_edges;
};

struct Problem {
    int layer_count = 0;
    int root = -1;
    ObjectiveOrder objective_order =
        ObjectiveOrder::CompactWireBeforeConvex;
    std::vector<TreeNode> nodes;
    std::vector<TreeEdge> edges;
    // Cost of one shared same-die junction interval.  Endpoint stacks are not
    // charged on individual incident arcs.
    std::function<Objective(int node, int lo, int hi)> interval_cost;
    // When true, an interval is the exact sum of its adjacent layer steps.
    // This enables the two-sweep distance transform on degree-1 chains.
    // Rich access rules with cross-step aliases leave this false and retain
    // the exhaustive recurrence.
    bool additive_interval_chain = false;
    // A non-empty interval may also be endpoint-separable without being the
    // sum of adjacent intervals.  This is the ordinary-via stack case:
    // extending a stack replaces the old endpoint landing by an interior
    // fixed-track reservation and adds the new endpoint landing.  For spans
    // of at least two layers the extension marginal therefore depends only
    // on the extended boundary, not on the opposite endpoint.  The chain
    // recurrence can retain a running minimum in O(L), while publication
    // still charges interval_cost(lo, hi) once for the selected exact hull.
    // Anchored chain nodes retain the general recurrence because the fixed
    // anchor interval couples both sides.
    bool endpoint_separable_interval_chain = false;
};

// Optional cooperative stop hook.  An empty callback disables cancellation;
// otherwise returning true asks the exact solver to discard the entire solve.
using CancellationCallback = std::function<bool()>;

// Counts deterministic solver operations that actually occurred.  These are
// deliberately not inferred from static graph size and contain no wall-clock,
// fitted allowance, or testcase-specific quantity.  The categories are
// disjoint operation classes: interval callbacks are not also counted as
// objective algebra, for example.  A cancelled or infeasible solve still
// publishes its completed work so a resumable outer scheduler cannot mistake
// an expensive failed attempt for a cheap one.
struct WorkStats {
    // Structural records actually inspected: problem header, nodes, anchors,
    // child-edge references, and candidate arcs.
    std::uint64_t validation_steps = 0;
    // Previously uncached (node, incoming-layer) memo states whose recurrence
    // body actually began.
    std::uint64_t state_expansions = 0;
    // Actual (fold-frontier state, child-edge arc) relaxation attempts.
    std::uint64_t arc_relaxations = 0;
    // Calls actually made to Problem::interval_cost.
    std::uint64_t interval_evaluations = 0;
    // Objective additions or comparisons actually executed by the recurrence.
    std::uint64_t objective_evaluations = 0;
    // Valid traceback nodes and child choices actually visited.
    std::uint64_t traceback_steps = 0;
    // Set if any individual category would otherwise wrap.
    bool saturated = false;
};

inline void recordDeterministicWork(std::uint64_t& counter,
                                    bool& saturated) noexcept {
    if (counter == std::numeric_limits<std::uint64_t>::max()) {
        saturated = true;
        return;
    }
    ++counter;
}

// Shared by the production materializer's add-arc boundary and its focused
// cancellation test.  A score is charged immediately before the scoring call;
// if cancellation arrives after that call, the completed work remains visible
// even though the candidate objective itself is discarded transactionally.
struct CandidateArcObjectiveEvaluation {
    bool cancelled = false;
    Objective objective;
};

template <typename CancellationRequested, typename ScoreObjective>
CandidateArcObjectiveEvaluation evaluateCandidateArcObjective(
    std::uint64_t& score_evaluations,
    bool& saturated,
    bool collect_work_stats,
    CancellationRequested&& cancellation_requested,
    ScoreObjective&& score_objective) {
    if (cancellation_requested()) return {true, {}};
    if (collect_work_stats)
        recordDeterministicWork(score_evaluations, saturated);
    Objective objective = score_objective();
    if (cancellation_requested()) return {true, {}};
    return {false, objective};
}

struct Solution {
    bool feasible = false;
    // Cancellation is deliberately distinct from mathematical infeasibility.
    // A cancelled solution never exposes a partially materialized traceback.
    bool cancelled = false;
    Objective additive_objective;
    std::uint64_t stable_signature = 0;
    std::vector<int> selected_arc_by_edge;
    std::vector<int> junction_lo;
    std::vector<int> junction_hi;
    WorkStats work_stats;
};

namespace detail {

inline std::uint64_t mixStable(std::uint64_t state, std::uint64_t value) {
    // 64-bit FNV-1a over already canonical structural words.  Cost equality is
    // resolved by this signature only; it never changes a physical objective.
    state ^= value;
    state *= UINT64_C(1099511628211);
    return state;
}

struct ChildChoice {
    int edge = -1;
    int arc = -1;
};

struct NodeSolution {
    bool computed = false;
    bool active = false;
    bool feasible = false;
    Objective objective;
    std::uint64_t signature = UINT64_C(1469598103934665603);
    int lo = -1;
    int hi = -1;
    std::vector<ChildChoice> choices;
};

struct FoldState {
    bool feasible = false;
    Objective objective;
    std::uint64_t signature = UINT64_C(1469598103934665603);
    std::vector<ChildChoice> choices;
};

inline bool stateBetter(const Objective& candidate,
                        std::uint64_t candidate_signature,
                        const Objective& current,
                        std::uint64_t current_signature,
                        ObjectiveOrder order) {
    const int objective_comparison =
        compareObjectives(candidate, current, order);
    if (objective_comparison != 0) return objective_comparison < 0;
    return candidate_signature < current_signature;
}

struct DisabledWorkStats {};

template <bool CollectWorkStats>
class Solver {
  public:
    explicit Solver(const Problem& problem,
                    CancellationCallback should_cancel)
        : problem_(problem), should_cancel_(std::move(should_cancel)) {
        const int state_count = std::max(0, problem_.layer_count) + 1;
        memo_.assign(problem_.nodes.size(),
                     std::vector<NodeSolution>(state_count));
        node_computed_.assign(problem_.nodes.size(), 0);
        node_active_.assign(problem_.nodes.size(), 0);
        const std::size_t layer_count = static_cast<std::size_t>(
            std::max(0, problem_.layer_count));
        interval_count_per_node_ = layer_count * (layer_count + 1) / 2;
        // The postorder walk finishes every child before computing its
        // parent. Interval prices are read only inside computeNodeMessages;
        // parent messages and traceback use copied objectives, never these
        // slots. Keep one triangular node-local workspace instead of an
        // O(nodes * L^2) cache. Entries remain lazily constructed and are
        // invalidated before each node, including equal-layer intervals.
        interval_cost_cache_.reset(
            new IntervalCostSlot[interval_count_per_node_]);
        interval_cost_computed_.assign(interval_count_per_node_, 0);
        child_objective_scratch_.resize(
            static_cast<std::size_t>(std::max(0, problem_.layer_count)));
        child_signature_scratch_.resize(
            static_cast<std::size_t>(std::max(0, problem_.layer_count)));
    }

    Solution run() {
        Solution result;
        if (pollCancellation()) return cancelledSolution();
        if (!validateProblem())
            return cancelled_ ? cancelledSolution() : incompleteSolution();
        if (!solveNodeMessages(problem_.root))
            return cancelled_ ? cancelledSolution() : incompleteSolution();
        const NodeSolution& root_solution = memo_[problem_.root][0];
        if (cancelled_) return cancelledSolution();
        if (!root_solution.feasible) return incompleteSolution();
        result.feasible = true;
        result.additive_objective = root_solution.objective;
        result.stable_signature = root_solution.signature;
        result.selected_arc_by_edge.assign(problem_.edges.size(), -1);
        result.junction_lo.assign(problem_.nodes.size(), -1);
        result.junction_hi.assign(problem_.nodes.size(), -1);
        if (!trace(problem_.root, -1, result))
            return cancelled_ ? cancelledSolution() : incompleteSolution();
        if (pollCancellation()) return cancelledSolution();
        if constexpr (CollectWorkStats)
            result.work_stats = work_stats_;
        return result;
    }

  private:
    const Problem& problem_;
    CancellationCallback should_cancel_;
    std::vector<std::vector<NodeSolution>> memo_;
    std::vector<unsigned char> node_computed_;
    std::vector<unsigned char> node_active_;
    struct IntervalCostSlot {
        alignas(Objective) unsigned char bytes[sizeof(Objective)];
    };
    static_assert(std::is_trivially_destructible<Objective>::value,
                  "interval cost slots are never destroyed");
    std::unique_ptr<IntervalCostSlot[]> interval_cost_cache_;
    std::vector<unsigned char> interval_cost_computed_;
    std::size_t interval_count_per_node_ = 0;
    int interval_cost_node_ = -1;
    // An implicit edge builder is synchronous and invoked once per edge.
    // Reuse these fixed-L buffers instead of allocating two vectors for every
    // run in the whole-tree postorder recurrence.
    std::vector<Objective> child_objective_scratch_;
    std::vector<std::uint64_t> child_signature_scratch_;
    // Single-child (chain) recurrence state per layer; the buffers are
    // reused across nodes instead of allocating five vectors per node.
    struct ChainChoice {
        bool feasible = false;
        Objective objective;
        std::uint64_t signature = 0;
        int arc = -1;
    };
    std::vector<ChainChoice> chain_up_, chain_down_, chain_below_,
        chain_above_, chain_inside_;
    bool structural_error_ = false;
    bool cancelled_ = false;
    using StoredWorkStats = std::conditional_t<
        CollectWorkStats, WorkStats, DisabledWorkStats>;
    StoredWorkStats work_stats_;

    using WorkCounter = std::uint64_t WorkStats::*;

    void recordWork(WorkCounter counter) noexcept {
        if constexpr (CollectWorkStats) {
            std::uint64_t& value = work_stats_.*counter;
            recordDeterministicWork(value, work_stats_.saturated);
        } else {
            (void)counter;
        }
    }

    Solution incompleteSolution() const {
        Solution result;
        if constexpr (CollectWorkStats)
            result.work_stats = work_stats_;
        return result;
    }

    Solution cancelledSolution() const {
        Solution result;
        result.cancelled = true;
        if constexpr (CollectWorkStats)
            result.work_stats = work_stats_;
        return result;
    }

    Objective addObjectivesCounted(const Objective& lhs,
                                   const Objective& rhs) {
        recordWork(&WorkStats::objective_evaluations);
        return addObjectives(lhs, rhs);
    }

    bool stateBetterCounted(const Objective& candidate,
                            std::uint64_t candidate_signature,
                            const Objective& current,
                            std::uint64_t current_signature) {
        recordWork(&WorkStats::objective_evaluations);
        return stateBetter(candidate, candidate_signature,
                           current, current_signature,
                           problem_.objective_order);
    }

    bool pollCancellation() {
        if (cancelled_) return true;
        if (should_cancel_ && should_cancel_()) cancelled_ = true;
        return cancelled_;
    }

    bool validateProblem() {
        if (pollCancellation()) return false;
        recordWork(&WorkStats::validation_steps);
        if (problem_.layer_count <= 0 || problem_.nodes.empty() ||
            problem_.root < 0 ||
            problem_.root >= static_cast<int>(problem_.nodes.size()) ||
            !problem_.interval_cost ||
            !validObjectiveOrder(problem_.objective_order))
            return false;
        for (int node = 0; node < static_cast<int>(problem_.nodes.size());
             ++node) {
            if (pollCancellation()) return false;
            recordWork(&WorkStats::validation_steps);
            for (int layer : problem_.nodes[node].hard_anchor_layers) {
                if (pollCancellation()) return false;
                recordWork(&WorkStats::validation_steps);
                if (layer < 0 || layer >= problem_.layer_count) return false;
            }
            for (int edge_id : problem_.nodes[node].child_edges) {
                if (pollCancellation()) return false;
                recordWork(&WorkStats::validation_steps);
                if (edge_id < 0 ||
                    edge_id >= static_cast<int>(problem_.edges.size()))
                    return false;
                const TreeEdge& edge = problem_.edges[edge_id];
                if (edge.parent != node || edge.child < 0 ||
                    edge.child >= static_cast<int>(problem_.nodes.size()) ||
                    (edge.arcs.empty() && !edge.implicit_arc_builder))
                    return false;
                for (const Arc& arc : edge.arcs) {
                    if (pollCancellation()) return false;
                    recordWork(&WorkStats::validation_steps);
                    if (arc.parent_layer < 0 ||
                        arc.parent_layer >= problem_.layer_count ||
                        arc.child_layer < 0 ||
                        arc.child_layer >= problem_.layer_count ||
                        !arc.intrinsic.feasible)
                        return false;
                }
            }
        }
        return !pollCancellation();
    }

    static void extendInterval(int layer, int& lo, int& hi) {
        if (lo < 0) {
            lo = hi = layer;
            return;
        }
        lo = std::min(lo, layer);
        hi = std::max(hi, layer);
    }

    const Objective& intervalCost(int node, int lo, int hi) {
        static const Objective invalid;
        if (node != interval_cost_node_ || node < 0 ||
            node >= static_cast<int>(problem_.nodes.size()) ||
            lo < 0 || hi < lo || hi >= problem_.layer_count)
            return invalid;
        const std::size_t layer_count =
            static_cast<std::size_t>(problem_.layer_count);
        const std::size_t triangular_index =
            static_cast<std::size_t>(lo) * layer_count -
            static_cast<std::size_t>(lo) *
                static_cast<std::size_t>(lo - 1) / 2 +
            static_cast<std::size_t>(hi - lo);
        const std::size_t index = triangular_index;
        Objective* const slot =
            reinterpret_cast<Objective*>(interval_cost_cache_[index].bytes);
        if (!interval_cost_computed_[index]) {
            recordWork(&WorkStats::interval_evaluations);
            ::new (static_cast<void*>(slot))
                Objective(problem_.interval_cost(node, lo, hi));
            interval_cost_computed_[index] = 1;
        }
        return *std::launder(slot);
    }

    bool ensureEdgeArcs(int edge_id) {
        if (edge_id < 0 ||
            edge_id >= static_cast<int>(problem_.edges.size()))
            return false;
        const TreeEdge& edge = problem_.edges[edge_id];
        if (!edge.arcs.empty()) return true;
        if (!edge.implicit_arc_builder) return false;
        std::fill(child_objective_scratch_.begin(),
                  child_objective_scratch_.end(), Objective{});
        std::fill(child_signature_scratch_.begin(),
                  child_signature_scratch_.end(), 0);
        for (int layer = 0; layer < problem_.layer_count; ++layer) {
            const NodeSolution& child = memo_[edge.child][layer + 1];
            if (!child.feasible) continue;
            child_objective_scratch_[layer] = child.objective;
            child_signature_scratch_[layer] = child.signature;
        }
        edge.arcs = edge.implicit_arc_builder(
            child_objective_scratch_, child_signature_scratch_);
        if (edge.arcs.empty()) return false;
        for (const Arc& arc : edge.arcs) {
            if (arc.parent_layer < 0 ||
                arc.parent_layer >= problem_.layer_count ||
                arc.child_layer < 0 ||
                arc.child_layer >= problem_.layer_count ||
                !arc.intrinsic.feasible)
                return false;
        }
        return true;
    }

    struct EdgeLayerChoice {
        bool feasible = false;
        Objective objective;
        std::uint64_t signature = 0;
        int arc = -1;
    };
    std::vector<EdgeLayerChoice> edge_messages_;

    bool solveNodeMessages(int root) {
        // A legal Steiner tree can be much deeper than an OpenMP worker's
        // native stack. Keep the DFS continuations on the heap, including
        // the point immediately after each child solve: implicit arcs must
        // still be built before visiting the next sibling.
        struct Frame {
            int node;
            std::size_t next_child = 0;
            bool child_started = false;
            std::vector<int> sorted_child_edges;
        };
        std::vector<Frame> frames;
        auto enter = [&](int node) {
            if (pollCancellation() || node < 0 ||
                node >= static_cast<int>(problem_.nodes.size()))
                return false;
            if (node_computed_[node]) return true;
            if (node_active_[node]) {
                structural_error_ = true;
                return false;
            }
            node_active_[node] = 1;
            for (int incoming = -1;
                 incoming < problem_.layer_count; ++incoming)
                recordWork(&WorkStats::state_expansions);

            Frame frame{node, 0, false, {}};
            const auto& children = problem_.nodes[node].child_edges;
            if (children.size() > 1) {
                frame.sorted_child_edges = children;
                std::sort(frame.sorted_child_edges.begin(),
                          frame.sorted_child_edges.end(),
                          [&](int lhs, int rhs) {
                              const TreeEdge& left = problem_.edges[lhs];
                              const TreeEdge& right = problem_.edges[rhs];
                              if (problem_.nodes[left.child].stable_id !=
                                  problem_.nodes[right.child].stable_id)
                                  return problem_.nodes[left.child].stable_id <
                                         problem_.nodes[right.child].stable_id;
                              return left.stable_id < right.stable_id;
                          });
            }
            if (pollCancellation()) return false;
            frames.push_back(std::move(frame));
            return true;
        };
        if (!enter(root)) return false;
        while (!frames.empty()) {
            Frame& frame = frames.back();
            const auto& children = frame.sorted_child_edges.empty()
                ? problem_.nodes[frame.node].child_edges
                : frame.sorted_child_edges;
            if (frame.next_child < children.size()) {
                const int edge_id = children[frame.next_child];
                if (!frame.child_started) {
                    if (pollCancellation()) return false;
                    frame.child_started = true;
                    if (!enter(problem_.edges[edge_id].child)) return false;
                    // enter() can reallocate frames; reacquire its back on
                    // the next iteration rather than retain a reference.
                    continue;
                }
                if (!ensureEdgeArcs(edge_id)) {
                    if (!cancelled_) structural_error_ = true;
                    return false;
                }
                ++frame.next_child;
                frame.child_started = false;
                continue;
            }
            if (!computeNodeMessages(frame.node, children)) return false;
            frames.pop_back();
        }
        return true;
    }

    bool computeNodeMessages(int node,
                             const std::vector<int>& ordered_child_edges) {
        // No recursive child solve or deferred arc builder runs inside this
        // method. Their continuations have already completed in the outer
        // postorder walk, so previous-node interval references are dead.
        interval_cost_node_ = node;
        std::fill(interval_cost_computed_.begin(),
                  interval_cost_computed_.end(), 0);
        const int layer_count = problem_.layer_count;
        // Reused solver buffer (children are solved above, so no recursion
        // touches it while this node is being processed).
        std::vector<EdgeLayerChoice>& edge_messages = edge_messages_;
        edge_messages.assign(
            ordered_child_edges.size() *
                static_cast<std::size_t>(layer_count),
            EdgeLayerChoice{});
        auto edge_message = [&](std::size_t child_index, int layer)
            -> EdgeLayerChoice& {
            return edge_messages[child_index * layer_count + layer];
        };
        for (std::size_t child_index = 0;
             child_index < ordered_child_edges.size(); ++child_index) {
            const int edge_id = ordered_child_edges[child_index];
            const TreeEdge& edge = problem_.edges[edge_id];
            for (int arc_index = 0;
                 arc_index < static_cast<int>(edge.arcs.size());
                 ++arc_index) {
                if (pollCancellation()) return false;
                recordWork(&WorkStats::arc_relaxations);
                const Arc& arc = edge.arcs[arc_index];
                const NodeSolution& child =
                    memo_[edge.child][arc.child_layer + 1];
                if (!child.feasible) continue;
                EdgeLayerChoice candidate;
                candidate.feasible = true;
                candidate.objective = addObjectivesCounted(
                    arc.intrinsic, child.objective);
                if (!candidate.objective.feasible) continue;
                candidate.signature = UINT64_C(1469598103934665603);
                candidate.signature = mixStable(candidate.signature,
                                                edge.stable_id);
                candidate.signature = mixStable(candidate.signature,
                                                arc.stable_id);
                candidate.signature = mixStable(candidate.signature,
                                                child.signature);
                candidate.arc = arc_index;
                EdgeLayerChoice& current =
                    edge_message(child_index, arc.parent_layer);
                if (!current.feasible ||
                    stateBetterCounted(candidate.objective,
                                       candidate.signature,
                                       current.objective,
                                       current.signature))
                    current = std::move(candidate);
            }
        }

        int anchor_lo = layer_count;
        int anchor_hi = -1;
        for (int layer : problem_.nodes[node].hard_anchor_layers) {
            anchor_lo = std::min(anchor_lo, layer);
            anchor_hi = std::max(anchor_hi, layer);
        }

        auto finish_node = [&]() {
            for (NodeSolution& message : memo_[node]) {
                message.active = false;
                message.computed = true;
                if (structural_error_) message.feasible = false;
            }
            node_active_[node] = 0;
            node_computed_[node] = 1;
            return !structural_error_ && !pollCancellation();
        };

        auto publish_direct = [&](int incoming_layer,
                                  int lo,
                                  int hi,
                                  const Objective& child_objective,
                                  std::uint64_t child_signature,
                                  std::initializer_list<ChildChoice> choices) {
            const Objective& interval = intervalCost(node, lo, hi);
            if (!interval.feasible) return;
            const Objective completed = addObjectivesCounted(
                child_objective, interval);
            if (!completed.feasible) return;
            std::uint64_t signature = child_signature;
            signature = mixStable(signature,
                                  static_cast<std::uint64_t>(lo + 1));
            signature = mixStable(signature,
                                  static_cast<std::uint64_t>(hi + 1));
            NodeSolution& current = memo_[node][incoming_layer + 1];
            if (!current.feasible ||
                stateBetterCounted(completed, signature,
                                   current.objective,
                                   current.signature)) {
                current.feasible = true;
                current.objective = completed;
                current.signature = signature;
                current.lo = lo;
                current.hi = hi;
                current.choices.assign(choices.begin(), choices.end());
            }
        };

        // Most Steiner trees are leaves or chains.  Their exact recurrence
        // has no sibling coupling, so solve it directly instead of building
        // every junction interval and a four-state boundary automaton.
        if (ordered_child_edges.size() <= 1) {
            const std::uint64_t node_signature = mixStable(
                UINT64_C(1469598103934665603),
                problem_.nodes[node].stable_id);
            if (ordered_child_edges.empty()) {
                if (anchor_hi < 0) {
                    if (node == problem_.root) {
                        NodeSolution& root = memo_[node][0];
                        root.feasible = true;
                        root.objective = zeroObjective();
                        root.signature = node_signature;
                        root.lo = root.hi = -1;
                    }
                } else if (node == problem_.root) {
                    publish_direct(-1, anchor_lo, anchor_hi,
                                   zeroObjective(), node_signature, {});
                }
                for (int incoming = 0; incoming < layer_count; ++incoming) {
                    const int lo = anchor_hi < 0
                        ? incoming : std::min(anchor_lo, incoming);
                    const int hi = anchor_hi < 0
                        ? incoming : std::max(anchor_hi, incoming);
                    publish_direct(incoming, lo, hi,
                                   zeroObjective(), node_signature, {});
                    if (pollCancellation()) return false;
                }
                return finish_node();
            }

            const int edge_id = ordered_child_edges.front();
            const TreeEdge& edge = problem_.edges[edge_id];
            if (problem_.additive_interval_chain ||
                (problem_.endpoint_separable_interval_chain &&
                 anchor_hi < 0)) {
                auto from_edge = [&](int layer) {
                    ChainChoice choice;
                    const EdgeLayerChoice& source = edge_message(0, layer);
                    if (!source.feasible) return choice;
                    choice.feasible = true;
                    choice.objective = source.objective;
                    choice.signature = source.signature;
                    choice.arc = source.arc;
                    return choice;
                };
                auto retain_better = [&](ChainChoice& current,
                                         ChainChoice candidate) {
                    if (!candidate.feasible) return;
                    if (!current.feasible ||
                        stateBetterCounted(candidate.objective,
                                           candidate.signature,
                                           current.objective,
                                           current.signature))
                        current = std::move(candidate);
                };

                // up[k] is the best child attachment at or below k, already
                // charged through the exact interval ending at k.  down[k]
                // is the symmetric message from above.  With endpoint-
                // separable stacks, `below`/`above` keep non-empty spans
                // separate because the first extension charges both endpoint
                // landings while later extensions replace one endpoint by an
                // interior reservation.
                // Reused per-solver buffers, reset to default choices exactly
                // like freshly constructed vectors.
                std::vector<ChainChoice>& up = chain_up_;
                std::vector<ChainChoice>& down = chain_down_;
                up.assign(layer_count, ChainChoice{});
                down.assign(layer_count, ChainChoice{});
                if (problem_.additive_interval_chain) {
                    for (int layer = 0; layer < layer_count; ++layer) {
                        retain_better(up[layer], from_edge(layer));
                        if (layer == 0 || !up[layer - 1].feasible) continue;
                        const Objective& step = intervalCost(
                            node, layer - 1, layer);
                        if (!step.feasible) continue;
                        ChainChoice propagated = up[layer - 1];
                        propagated.objective = addObjectivesCounted(
                            propagated.objective, step);
                        retain_better(up[layer], std::move(propagated));
                    }
                    for (int layer = layer_count - 1; layer >= 0; --layer) {
                        retain_better(down[layer], from_edge(layer));
                        if (layer + 1 >= layer_count ||
                            !down[layer + 1].feasible)
                            continue;
                        const Objective& step = intervalCost(
                            node, layer, layer + 1);
                        if (!step.feasible) continue;
                        ChainChoice propagated = down[layer + 1];
                        propagated.objective = addObjectivesCounted(
                            propagated.objective, step);
                        retain_better(down[layer], std::move(propagated));
                    }
                } else {
                    std::vector<ChainChoice>& below = chain_below_;
                    std::vector<ChainChoice>& above = chain_above_;
                    below.assign(layer_count, ChainChoice{});
                    above.assign(layer_count, ChainChoice{});
                    for (int layer = 0; layer < layer_count; ++layer) {
                        retain_better(up[layer], from_edge(layer));
                        if (layer > 0) {
                            const Objective& adjacent = intervalCost(
                                node, layer - 1, layer);
                            ChainChoice fresh = from_edge(layer - 1);
                            if (fresh.feasible && adjacent.feasible) {
                                fresh.objective = addObjectivesCounted(
                                    fresh.objective, adjacent);
                                retain_better(below[layer], std::move(fresh));
                            }
                        }
                        if (layer > 1 && below[layer - 1].feasible) {
                            const Objective& wider = intervalCost(
                                node, layer - 2, layer);
                            const Objective& narrower = intervalCost(
                                node, layer - 2, layer - 1);
                            if (wider.feasible && narrower.feasible) {
                                ChainChoice propagated = below[layer - 1];
                                propagated.objective = addObjectivesCounted(
                                    propagated.objective,
                                    subtractObjectives(wider, narrower));
                                retain_better(below[layer],
                                              std::move(propagated));
                            }
                        }
                        retain_better(up[layer], below[layer]);
                    }
                    for (int layer = layer_count - 1; layer >= 0; --layer) {
                        retain_better(down[layer], from_edge(layer));
                        if (layer + 1 < layer_count) {
                            const Objective& adjacent = intervalCost(
                                node, layer, layer + 1);
                            ChainChoice fresh = from_edge(layer + 1);
                            if (fresh.feasible && adjacent.feasible) {
                                fresh.objective = addObjectivesCounted(
                                    fresh.objective, adjacent);
                                retain_better(above[layer], std::move(fresh));
                            }
                        }
                        if (layer + 2 < layer_count &&
                            above[layer + 1].feasible) {
                            const Objective& wider = intervalCost(
                                node, layer, layer + 2);
                            const Objective& narrower = intervalCost(
                                node, layer + 1, layer + 2);
                            if (wider.feasible && narrower.feasible) {
                                ChainChoice propagated = above[layer + 1];
                                propagated.objective = addObjectivesCounted(
                                    propagated.objective,
                                    subtractObjectives(wider, narrower));
                                retain_better(above[layer],
                                              std::move(propagated));
                            }
                        }
                        retain_better(down[layer], above[layer]);
                    }
                }

                // For an anchored node, the interval containing the anchors
                // and an incoming layer has one fixed endpoint on each side.
                // Prefix/suffix minima provide its best child layer in O(L)
                // total.  Without anchors the interior contains only the
                // incoming layer.
                std::vector<ChainChoice>& inside = chain_inside_;
                inside.assign(layer_count, ChainChoice{});
                ChainChoice root_choice;
                if (anchor_hi < 0) {
                    for (int layer = 0; layer < layer_count; ++layer) {
                        inside[layer] = from_edge(layer);
                        retain_better(root_choice, from_edge(layer));
                    }
                } else {
                    ChainChoice fixed_best;
                    for (int layer = anchor_lo; layer <= anchor_hi; ++layer)
                        retain_better(fixed_best, from_edge(layer));
                    for (int incoming = anchor_lo;
                         incoming <= anchor_hi; ++incoming)
                        inside[incoming] = fixed_best;
                    ChainChoice prefix = fixed_best;
                    for (int incoming = anchor_lo - 1;
                         incoming >= 0; --incoming) {
                        retain_better(prefix, from_edge(incoming));
                        inside[incoming] = prefix;
                    }
                    ChainChoice suffix = fixed_best;
                    for (int incoming = anchor_hi + 1;
                         incoming < layer_count; ++incoming) {
                        retain_better(suffix, from_edge(incoming));
                        inside[incoming] = suffix;
                    }
                    root_choice = fixed_best;
                }

                auto publish_chain = [&](int incoming) {
                    int lo = incoming;
                    int hi = incoming;
                    if (incoming < 0) {
                        if (anchor_hi >= 0) {
                            lo = anchor_lo;
                            hi = anchor_hi;
                        } else if (root_choice.feasible) {
                            const Arc& root_arc = edge.arcs[root_choice.arc];
                            lo = hi = root_arc.parent_layer;
                        }
                    } else if (anchor_hi >= 0) {
                        lo = std::min(incoming, anchor_lo);
                        hi = std::max(incoming, anchor_hi);
                    }
                    if (lo < 0 || hi < lo) return;
                    ChainChoice best;
                    if (incoming < 0) {
                        if (anchor_hi < 0) {
                            best = root_choice;
                        } else {
                            retain_better(best, inside[anchor_lo]);
                            retain_better(best, up[anchor_lo]);
                            retain_better(best, down[anchor_hi]);
                        }
                    } else {
                        retain_better(best, inside[incoming]);
                        retain_better(best, up[lo]);
                        retain_better(best, down[hi]);
                    }
                    if (!best.feasible) return;
                    const Arc& selected_arc = edge.arcs[best.arc];
                    lo = std::min(lo, selected_arc.parent_layer);
                    hi = std::max(hi, selected_arc.parent_layer);
                    std::uint64_t selected_signature = node_signature;
                    selected_signature = mixStable(
                        selected_signature, edge.stable_id);
                    selected_signature = mixStable(
                        selected_signature, selected_arc.stable_id);
                    selected_signature = mixStable(
                        selected_signature,
                        memo_[edge.child]
                             [selected_arc.child_layer + 1].signature);
                    publish_direct(incoming, lo, hi,
                                   edge_message(
                                       0, selected_arc.parent_layer).objective,
                                   selected_signature,
                                   {{edge_id, best.arc}});
                };
                if (node == problem_.root) publish_chain(-1);
                for (int incoming = 0; incoming < layer_count; ++incoming) {
                    publish_chain(incoming);
                    if (pollCancellation()) return false;
                }
                return finish_node();
            }
            std::vector<int> feasible_edge_layers;
            feasible_edge_layers.reserve(layer_count);
            std::vector<int> feasible_incoming_layers;
            feasible_incoming_layers.reserve(layer_count);
            for (int layer = 0; layer < layer_count; ++layer) {
                if (edge_message(0, layer).feasible)
                    feasible_edge_layers.push_back(layer);
                if (intervalCost(node, layer, layer).feasible)
                    feasible_incoming_layers.push_back(layer);
            }
            auto solve_incoming = [&](int incoming) {
                for (int layer : feasible_edge_layers) {
                    const EdgeLayerChoice& edge_choice =
                        edge_message(0, layer);
                    int lo = layer;
                    int hi = layer;
                    if (anchor_hi >= 0) {
                        lo = std::min(lo, anchor_lo);
                        hi = std::max(hi, anchor_hi);
                    }
                    if (incoming >= 0) {
                        lo = std::min(lo, incoming);
                        hi = std::max(hi, incoming);
                    }
                    const Arc& arc = edge.arcs[edge_choice.arc];
                    std::uint64_t signature = node_signature;
                    signature = mixStable(signature, edge.stable_id);
                    signature = mixStable(signature, arc.stable_id);
                    signature = mixStable(
                        signature,
                        memo_[edge.child][arc.child_layer + 1].signature);
                    publish_direct(
                        incoming, lo, hi, edge_choice.objective,
                        signature, {{edge_id, edge_choice.arc}});
                    if (pollCancellation()) return;
                }
            };
            if (node == problem_.root) {
                solve_incoming(-1);
                if (cancelled_) return false;
            }
            for (int incoming : feasible_incoming_layers) {
                solve_incoming(incoming);
                if (cancelled_) return false;
            }
            return finish_node();
        }

        // Exact range minima for each child endpoint message.  A junction
        // interval needs only three representatives from one child: its best
        // layer anywhere in the interval and the two boundary layers.  Those
        // are sufficient for both objective optimality and the exact-hull
        // boundary proof below.  Building the table incrementally makes the
        // whole node O(degree * L^2), rather than rescanning O(L) layers for
        // every interval.
        const std::size_t range_stride =
            static_cast<std::size_t>(layer_count) *
            static_cast<std::size_t>(layer_count);
        std::vector<int> edge_range_best(
            ordered_child_edges.size() * range_stride, -1);
        for (std::size_t child_index = 0;
             child_index < ordered_child_edges.size(); ++child_index) {
            for (int lo = 0; lo < layer_count; ++lo) {
                int best_layer = -1;
                for (int hi = lo; hi < layer_count; ++hi) {
                    const EdgeLayerChoice& candidate =
                        edge_message(child_index, hi);
                    if (candidate.feasible &&
                        (best_layer < 0 ||
                         stateBetterCounted(
                             candidate.objective,
                             candidate.signature,
                             edge_message(child_index, best_layer).objective,
                             edge_message(child_index, best_layer).signature)))
                        best_layer = hi;
                    edge_range_best[child_index * range_stride +
                                    static_cast<std::size_t>(lo) * layer_count +
                                    hi] = best_layer;
                }
            }
        }

        // Speed: a fold state keeps its child choices as a link into
        // fold_links (predecessor + choice) instead of copying a vector at
        // every candidate; a published state materializes them in the same
        // child order.  Comparisons never look at the choices, so objectives,
        // signatures and the selected states are unchanged.
        struct FoldLink {
            int prev;
            ChildChoice choice;
        };
        struct FoldTip {
            bool feasible = false;
            Objective objective;
            std::uint64_t signature = UINT64_C(1469598103934665603);
            int link = -1;
        };
        std::vector<FoldLink> fold_links;
        auto publish = [&](int incoming_layer,
                           int lo,
                           int hi,
                           const FoldTip& state,
                           const Objective& interval) {
            NodeSolution& current = memo_[node][incoming_layer + 1];
            const Objective completed = addObjectivesCounted(
                state.objective, interval);
            if (!completed.feasible) return;
            std::uint64_t signature = state.signature;
            signature = mixStable(signature,
                                  static_cast<std::uint64_t>(lo + 1));
            signature = mixStable(signature,
                                  static_cast<std::uint64_t>(hi + 1));
            if (!current.feasible ||
                stateBetterCounted(completed, signature,
                                   current.objective,
                                   current.signature)) {
                current.feasible = true;
                current.objective = completed;
                current.signature = signature;
                current.lo = lo;
                current.hi = hi;
                current.choices.clear();
                for (int at = state.link; at >= 0; at = fold_links[at].prev)
                    current.choices.push_back(fold_links[at].choice);
                std::reverse(current.choices.begin(), current.choices.end());
            }
        };

        for (int lo = 0; lo < layer_count; ++lo) {
            for (int hi = lo; hi < layer_count; ++hi) {
                if (pollCancellation()) return false;
                if (anchor_hi >= 0 &&
                    (anchor_lo < lo || anchor_hi > hi))
                    continue;
                const Objective& interval = intervalCost(node, lo, hi);
                if (!interval.feasible) continue;

                // The two bits prove that [lo,hi] is the exact hull of the
                // incident layers, rather than a wider interval that happens
                // to contain them.  Anchors establish the bits they touch;
                // child endpoint messages add the remaining boundary bits.
                unsigned anchor_mask = 0;
                for (int layer : problem_.nodes[node].hard_anchor_layers) {
                    if (layer == lo) anchor_mask |= 1U;
                    if (layer == hi) anchor_mask |= 2U;
                }
                fold_links.clear();
                std::array<FoldTip, 4> child_frontier{};
                child_frontier[0].feasible = true;
                child_frontier[0].objective = zeroObjective();
                child_frontier[0].signature = mixStable(
                    UINT64_C(1469598103934665603),
                    problem_.nodes[node].stable_id);

                for (std::size_t child_index = 0;
                     child_index < ordered_child_edges.size();
                     ++child_index) {
                    std::array<FoldTip, 4> next{};
                    for (unsigned mask = 0; mask < 4; ++mask) {
                        if (!child_frontier[mask].feasible) continue;
                        const int best_layer = edge_range_best[
                            child_index * range_stride +
                            static_cast<std::size_t>(lo) * layer_count + hi];
                        const int candidate_layers[3] = {best_layer, lo, hi};
                        for (int candidate_index = 0;
                             candidate_index < 3; ++candidate_index) {
                            const int layer = candidate_layers[candidate_index];
                            if (layer < 0) continue;
                            bool duplicate = false;
                            for (int previous = 0;
                                 previous < candidate_index; ++previous)
                                duplicate = duplicate ||
                                    candidate_layers[previous] == layer;
                            if (duplicate) continue;
                            const EdgeLayerChoice& edge_choice =
                                edge_message(child_index, layer);
                            if (!edge_choice.feasible) continue;
                            unsigned next_mask = mask;
                            if (layer == lo) next_mask |= 1U;
                            if (layer == hi) next_mask |= 2U;
                            FoldTip candidate = child_frontier[mask];
                            candidate.objective = addObjectivesCounted(
                                candidate.objective,
                                edge_choice.objective);
                            if (!candidate.objective.feasible) continue;
                            const TreeEdge& edge = problem_.edges[
                                ordered_child_edges[child_index]];
                            const Arc& arc = edge.arcs[edge_choice.arc];
                            candidate.signature = mixStable(
                                candidate.signature, edge.stable_id);
                            candidate.signature = mixStable(
                                candidate.signature, arc.stable_id);
                            candidate.signature = mixStable(
                                candidate.signature,
                                memo_[edge.child]
                                     [arc.child_layer + 1].signature);
                            if (!next[next_mask].feasible ||
                                stateBetterCounted(
                                    candidate.objective,
                                    candidate.signature,
                                    next[next_mask].objective,
                                    next[next_mask].signature)) {
                                fold_links.push_back(
                                    {child_frontier[mask].link,
                                     {ordered_child_edges[child_index],
                                      edge_choice.arc}});
                                candidate.link =
                                    static_cast<int>(fold_links.size()) - 1;
                                candidate.feasible = true;
                                next[next_mask] = candidate;
                            }
                        }
                    }
                    child_frontier = next;
                }

                auto best_for_initial_mask = [&](unsigned initial_mask)
                    -> const FoldTip* {
                    const FoldTip* best = nullptr;
                    for (unsigned child_mask = 0;
                         child_mask < 4; ++child_mask) {
                        const FoldTip& candidate =
                            child_frontier[child_mask];
                        if (!candidate.feasible ||
                            ((child_mask | initial_mask) != 3U))
                            continue;
                        if (best == nullptr ||
                            stateBetterCounted(
                                candidate.objective,
                                candidate.signature,
                                best->objective,
                                best->signature))
                            best = &candidate;
                    }
                    return best;
                };

                const FoldTip* best_by_initial_mask[4] = {};
                for (unsigned initial_mask = 0;
                     initial_mask < 4; ++initial_mask)
                    best_by_initial_mask[initial_mask] =
                        best_for_initial_mask(initial_mask);
                if (node == problem_.root) {
                    if (const FoldTip* root_state =
                            best_by_initial_mask[anchor_mask])
                        publish(-1, lo, hi, *root_state, interval);
                }
                for (int incoming = lo; incoming <= hi; ++incoming) {
                    unsigned initial_mask = anchor_mask;
                    if (incoming == lo) initial_mask |= 1U;
                    if (incoming == hi) initial_mask |= 2U;
                    if (const FoldTip* state =
                            best_by_initial_mask[initial_mask])
                        publish(incoming, lo, hi, *state, interval);
                }
            }
        }

        return finish_node();
    }

    bool trace(int node, int incoming_layer, Solution& result) {
        struct Frame {
            int node;
            int incoming_layer;
            std::size_t next_child = 0;
        };
        std::vector<Frame> frames;
        auto enter = [&](int next_node, int next_layer) {
            if (pollCancellation()) return false;
            if (next_node < 0 || next_node >= static_cast<int>(memo_.size()) ||
                next_layer < -1 || next_layer >= problem_.layer_count)
                return false;
            const NodeSolution& selected = memo_[next_node][next_layer + 1];
            if (!selected.computed || !selected.feasible) return false;
            recordWork(&WorkStats::traceback_steps);
            result.junction_lo[next_node] = selected.lo;
            result.junction_hi[next_node] = selected.hi;
            frames.push_back({next_node, next_layer, 0});
            return true;
        };
        if (!enter(node, incoming_layer)) return false;
        while (!frames.empty()) {
            Frame& frame = frames.back();
            const NodeSolution& selected =
                memo_[frame.node][frame.incoming_layer + 1];
            if (frame.next_child == selected.choices.size()) {
                if (pollCancellation()) return false;
                frames.pop_back();
                continue;
            }
            if (pollCancellation()) return false;
            const ChildChoice& choice = selected.choices[frame.next_child++];
            if (choice.edge < 0 ||
                choice.edge >= static_cast<int>(problem_.edges.size()))
                return false;
            const TreeEdge& edge = problem_.edges[choice.edge];
            if (choice.arc < 0 ||
                choice.arc >= static_cast<int>(edge.arcs.size()) ||
                result.selected_arc_by_edge[choice.edge] >= 0)
                return false;
            recordWork(&WorkStats::traceback_steps);
            result.selected_arc_by_edge[choice.edge] = choice.arc;
            if (!enter(edge.child, edge.arcs[choice.arc].child_layer))
                return false;
        }
        return true;
    }
};

}  // namespace detail

inline Solution solve(const Problem& problem,
                      CancellationCallback should_cancel = {},
                      bool collect_work_stats = false) {
    // Collection is an explicit policy choice, independent of cancellation.
    // The default specialization compiles all hot-loop counter updates out.
    if (collect_work_stats)
        return detail::Solver<true>(
            problem, std::move(should_cancel)).run();
    return detail::Solver<false>(
        problem, std::move(should_cancel)).run();
}

}  // namespace initial_route
}  // namespace f3dgr

// ---- moved source boundary: abstract_route/initial_route_dag.hpp ----

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>


namespace f3dgr {
namespace initial_planar_scaffold {
namespace layer_dag {

using Objective = f3dgr::initial_route::Objective;

// The layer-assignment hot path carries only a handful of live landing-shadow
// resources (five at most on bp_fe), but std::vector used to allocate for every
// transition and every retained DP label.  This container keeps the common
// image inline and spills to an ordinary vector when a technology rule creates
// a larger exact footprint.  The spill is deliberately unbounded: the inline
// capacity is a storage optimization, not a routing-domain limit.
template <typename T, std::size_t InlineCapacity>
class InlineVector {
  public:
    using value_type = T;
    using iterator = T*;
    using const_iterator = const T*;

    InlineVector() = default;

    InlineVector(const InlineVector& other) { assign(other.begin(), other.end()); }
    InlineVector& operator=(const InlineVector& other) {
        if (this != &other) assign(other.begin(), other.end());
        return *this;
    }
    InlineVector(InlineVector&& other) noexcept
        : inline_(std::move(other.inline_)), spill_(std::move(other.spill_)),
          size_(other.size_) {
        other.size_ = 0;
        other.spill_.clear();
    }
    InlineVector& operator=(InlineVector&& other) noexcept {
        if (this == &other) return *this;
        inline_ = std::move(other.inline_);
        spill_ = std::move(other.spill_);
        size_ = other.size_;
        other.size_ = 0;
        other.spill_.clear();
        return *this;
    }

    std::size_t size() const noexcept { return size_; }
    bool empty() const noexcept { return size_ == 0; }
    T* data() noexcept { return spilled() ? spill_.data() : inline_.data(); }
    const T* data() const noexcept {
        return spilled() ? spill_.data() : inline_.data();
    }
    iterator begin() noexcept { return data(); }
    iterator end() noexcept { return data() + size_; }
    const_iterator begin() const noexcept { return data(); }
    const_iterator end() const noexcept { return data() + size_; }
    T& operator[](std::size_t index) noexcept { return data()[index]; }
    const T& operator[](std::size_t index) const noexcept {
        return data()[index];
    }
    T& back() noexcept { return (*this)[size_ - 1]; }
    const T& back() const noexcept { return (*this)[size_ - 1]; }

    void clear() noexcept {
        size_ = 0;
        spill_.clear();
    }

    void reserve(std::size_t requested) {
        if (requested <= InlineCapacity) return;
        ensureSpill(requested);
    }

    void push_back(const T& value) {
        ensureCapacityForOne();
        if (spilled()) spill_.push_back(value);
        else inline_[size_] = value;
        ++size_;
    }

    void push_back(T&& value) {
        ensureCapacityForOne();
        if (spilled()) spill_.push_back(std::move(value));
        else inline_[size_] = std::move(value);
        ++size_;
    }

    template <typename InputIt>
    void append(InputIt first, InputIt last) {
        for (; first != last; ++first) push_back(*first);
    }

    template <std::size_t OtherCapacity>
    bool operator==(const InlineVector<T, OtherCapacity>& other) const {
        return size_ == other.size() &&
               std::equal(begin(), end(), other.begin());
    }

  private:
    bool spilled() const noexcept { return !spill_.empty() || size_ > InlineCapacity; }

    void ensureSpill(std::size_t requested) {
        if (!spilled()) {
            spill_.reserve(std::max(requested, InlineCapacity * 2));
            for (std::size_t i = 0; i < size_; ++i)
                spill_.push_back(std::move(inline_[i]));
        } else {
            spill_.reserve(requested);
        }
    }

    void ensureCapacityForOne() {
        if (size_ < InlineCapacity && !spilled()) return;
        if (!spilled()) ensureSpill(InlineCapacity + 1);
    }

    template <typename InputIt>
    void assign(InputIt first, InputIt last) {
        clear();
        const auto count = static_cast<std::size_t>(std::distance(first, last));
        reserve(count);
        append(first, last);
    }

    std::array<T, InlineCapacity> inline_{};
    std::vector<T> spill_;
    std::size_t size_ = 0;
};

// One exact same-layer choice for one geometric segment.  The production
// adapter builds its wire and typed-access objective from the same canonical
// OpenROAD resource evaluator used to verify the completed physical path.
struct SegmentOption {
    int layer = -1;
    Objective objective;
};

struct ShadowDelta {
    int resource = -1;
    double demand = 0.0;
};

struct CanonicalShadowDelta {
    int resource = -1;
    double demand = 0.0;
    std::size_t last_junction = 0;

    bool operator==(const CanonicalShadowDelta& other) const noexcept {
        return resource == other.resource && demand == other.demand &&
               last_junction == other.last_junction;
    }
};

// One exact ordinary-via stack between adjacent geometric segments.
// via_landing_shadow_delta must remain zero in `additive`: the raw shadow
// image below is deliberately retained until the last junction that can touch
// each resource, where its convex cost is evaluated exactly once.
struct TransitionOption {
    bool feasible = false;
    Objective additive;
    InlineVector<ShadowDelta, 16> shadow;
};

// Single-cut shadows of one bend stack share the same original net and
// landing center. Their overlapping metal on each physical layer/edge is a
// union, so retain its maximum footprint before applying the frozen price.
inline void unionCoLocatedViaLandingShadows(TransitionOption& transition) {
    std::sort(transition.shadow.begin(), transition.shadow.end(),
        [](const ShadowDelta& a, const ShadowDelta& b) {
            return a.resource < b.resource;
        });
    InlineVector<ShadowDelta, 16> united;
    for (const auto& entry : transition.shadow) {
        if (united.empty() || united.back().resource != entry.resource)
            united.push_back(entry);
        else
            united.back().demand = std::max(united.back().demand, entry.demand);
    }
    transition.shadow = std::move(united);
}

enum class Failure : unsigned char {
    None = 0,
    Cancelled,
    InvalidSegmentDomain,
    InvalidSegmentObjective,
    InvalidTransition,
    InvalidShadowCost,
    NoFeasibleAssignment,
    InternalInvariant,
};

struct Stats {
    std::uint64_t segment_options = 0;
    std::uint64_t transition_options = 0;
    std::uint64_t states_visited = 0;
    std::uint64_t max_frontier_states = 0;
    std::uint64_t represented_cartesian_assignments = 0;
    std::uint64_t published_endpoint_arcs = 0;
    // Exact labels removed because another label at the same current layer
    // is already strictly better in an objective component that precedes
    // every landing-shadow-dependent component.  Such a label cannot recover
    // under any common suffix, regardless of its active shadow image.
    std::uint64_t prefix_dominated_states = 0;
    std::uint64_t shadow_dominated_states = 0;
    bool counter_saturated = false;
};

struct Assignment {
    int start_layer = -1;
    int end_layer = -1;
    std::vector<int> segment_layers;
    Objective objective;
    std::uint64_t stable_signature = 0;
};

struct Result {
    bool feasible = false;
    bool cancelled = false;
    Failure failure = Failure::None;
    std::vector<Assignment> assignments;
    Stats stats;
};

struct Profile {
    std::uint64_t solves = 0;
    std::uint64_t structural_states = 0;
    std::uint64_t structural_arcs = 0;
    std::uint64_t max_structural_frontier = 0;
    std::uint64_t max_active_shadow_ids = 0;
    std::uint64_t prefix_dominated_states = 0;
    std::uint64_t shadow_dominated_states = 0;
    double transition_build_sec = 0.0;
    double structural_build_sec = 0.0;
    double endpoint_recurrence_sec = 0.0;
    double traceback_sec = 0.0;
    double materializer_setup_sec = 0.0;
    double materializer_edge_build_sec = 0.0;
    double materializer_tree_solve_sec = 0.0;
    double materializer_whole_tree_recurrence_sec = 0.0;
    double materializer_winner_materialization_sec = 0.0;
    double materializer_terminal_cleanup_sec = 0.0;
    double materializer_closure_sec = 0.0;
};

inline Profile& mutableProfile() {
    // LA solves for different logical nets observe one frozen physical-price
    // epoch and are independent.  Keep profiling local to the worker; the
    // deterministic coordinator merges completed net profiles in net-id
    // order.
    static thread_local Profile profile;
    return profile;
}

inline void resetProfile() { mutableProfile() = {}; }
inline const Profile& profile() { return mutableProfile(); }

inline void mergeProfile(const Profile& value) {
    Profile& target = mutableProfile();
    target.solves += value.solves;
    target.structural_states += value.structural_states;
    target.structural_arcs += value.structural_arcs;
    target.max_structural_frontier = std::max(
        target.max_structural_frontier, value.max_structural_frontier);
    target.max_active_shadow_ids = std::max(
        target.max_active_shadow_ids, value.max_active_shadow_ids);
    target.prefix_dominated_states += value.prefix_dominated_states;
    target.shadow_dominated_states += value.shadow_dominated_states;
    target.transition_build_sec += value.transition_build_sec;
    target.structural_build_sec += value.structural_build_sec;
    target.endpoint_recurrence_sec += value.endpoint_recurrence_sec;
    target.traceback_sec += value.traceback_sec;
    target.materializer_setup_sec += value.materializer_setup_sec;
    target.materializer_edge_build_sec += value.materializer_edge_build_sec;
    target.materializer_tree_solve_sec += value.materializer_tree_solve_sec;
    target.materializer_whole_tree_recurrence_sec +=
        value.materializer_whole_tree_recurrence_sec;
    target.materializer_winner_materialization_sec +=
        value.materializer_winner_materialization_sec;
    target.materializer_terminal_cleanup_sec +=
        value.materializer_terminal_cleanup_sec;
    target.materializer_closure_sec += value.materializer_closure_sec;
}

using TransitionBuilder =
    std::function<TransitionOption(std::size_t, int, int)>;
using ShadowCost = std::function<double(int, double)>;
using CancellationCallback = std::function<bool()>;

namespace detail {

inline void record(std::uint64_t& counter, bool& saturated) noexcept {
    if (counter == std::numeric_limits<std::uint64_t>::max()) {
        saturated = true;
        return;
    }
    ++counter;
}

inline void addCount(std::uint64_t& counter,
                     std::uint64_t added,
                     bool& saturated) noexcept {
    if (added > std::numeric_limits<std::uint64_t>::max() - counter) {
        counter = std::numeric_limits<std::uint64_t>::max();
        saturated = true;
        return;
    }
    counter += added;
}

inline void multiplyCount(std::uint64_t& product,
                          std::uint64_t factor,
                          bool& saturated) noexcept {
    if (factor != 0 &&
        product > std::numeric_limits<std::uint64_t>::max() / factor) {
        product = std::numeric_limits<std::uint64_t>::max();
        saturated = true;
        return;
    }
    product *= factor;
}

inline bool finiteObjective(const Objective& objective) noexcept {
    return objective.feasible &&
           std::isfinite(objective.total_overflow_delta) &&
           objective.physical_access_new_overfull_cells >= 0 &&
           std::isfinite(objective.physical_access_excess_delta) &&
           std::isfinite(objective.physical_access_energy_delta) &&
           std::isfinite(objective.negotiated_history_load) &&
           std::isfinite(objective.negotiated_wire_history_load) &&
           std::isfinite(objective.negotiated_access_history_load) &&
           std::isfinite(objective.negotiated_via_history_load) &&
           std::isfinite(objective.wirelength) &&
           std::isfinite(objective.quadratic_energy_delta) &&
           std::isfinite(objective.resource_cost_um) &&
           std::isfinite(objective.hbt_official_excess_delta) &&
           std::isfinite(objective.via_landing_shadow_delta) &&
           std::isfinite(objective.timing_cost) &&
           objective.ordinary_via_span >= 0;
}

inline bool exactlySameObjective(const Objective& lhs,
                                 const Objective& rhs) noexcept {
    return lhs.feasible == rhs.feasible &&
           lhs.total_overflow_delta == rhs.total_overflow_delta &&
           lhs.physical_access_new_overfull_cells ==
               rhs.physical_access_new_overfull_cells &&
           lhs.physical_access_excess_delta ==
               rhs.physical_access_excess_delta &&
           lhs.physical_access_energy_delta ==
               rhs.physical_access_energy_delta &&
           lhs.negotiated_history_load == rhs.negotiated_history_load &&
           lhs.negotiated_wire_history_load ==
               rhs.negotiated_wire_history_load &&
           lhs.negotiated_access_history_load ==
               rhs.negotiated_access_history_load &&
           lhs.negotiated_via_history_load ==
               rhs.negotiated_via_history_load &&
           lhs.wirelength == rhs.wirelength &&
           lhs.quadratic_energy_delta == rhs.quadratic_energy_delta &&
           lhs.resource_cost_um == rhs.resource_cost_um &&
           lhs.hbt_official_excess_delta ==
               rhs.hbt_official_excess_delta &&
           lhs.via_landing_shadow_delta ==
               rhs.via_landing_shadow_delta &&
           lhs.ordinary_via_span == rhs.ordinary_via_span &&
           lhs.timing_cost == rhs.timing_cost;
}

// Compare only the prefix of ObjectiveOrder that is independent of the
// active landing-shadow image.  For the via-regularized order this prefix ends
// at exact overflow because its next scalar couples wire, landing, and span.
// A strict result is an exact dominance proof for two labels at the same
// spatial/layer state under every common legal suffix.
inline int compareBeforeViaLanding(
    const Objective& lhs,
    const Objective& rhs,
    f3dgr::initial_route::ObjectiveOrder order) {
    if (lhs.feasible != rhs.feasible) return lhs.feasible ? -1 : 1;
    if (!lhs.feasible) return 0;
    // Pending generic shadow images still carry an unpriced suffix. The
    // common scalar has no lexicographic TOF prefix that can dominate it.
    if (f3dgr::routing_objective::config().enabled) return 0;
    int comparison = 0;
    if (order == f3dgr::initial_route::ObjectiveOrder::
                     PhysicalReducedCostAccessBeforeConvexWire) {
        comparison = f3dgr::initial_route::compareScalar(
            lhs.total_overflow_delta + lhs.negotiated_history_load,
            rhs.total_overflow_delta + rhs.negotiated_history_load);
        if (comparison != 0) return comparison;
        comparison = f3dgr::initial_route::compareScalar(
            lhs.total_overflow_delta, rhs.total_overflow_delta);
    } else {
        comparison = f3dgr::initial_route::compareScalar(
            lhs.total_overflow_delta, rhs.total_overflow_delta);
    }
    if (comparison != 0) return comparison;
    if (order == f3dgr::initial_route::ObjectiveOrder::
                     FrozenLayerAssignmentViaRegularized)
        return 0;
    if (order == f3dgr::initial_route::ObjectiveOrder::
                     PhysicalTofHistoryAccessBeforeConvexWire ||
        order == f3dgr::initial_route::ObjectiveOrder::
                     PhysicalReducedCostAccessBeforeConvexWire) {
        comparison = f3dgr::initial_route::compareScalar(
            lhs.negotiated_wire_history_load,
            rhs.negotiated_wire_history_load);
        if (comparison != 0) return comparison;
        comparison = f3dgr::initial_route::compareScalar(
            lhs.negotiated_access_history_load,
            rhs.negotiated_access_history_load);
        if (comparison != 0) return comparison;
        comparison = f3dgr::initial_route::compareScalar(
            lhs.negotiated_via_history_load,
            rhs.negotiated_via_history_load);
        if (comparison != 0) return comparison;
        if (lhs.physical_access_new_overfull_cells !=
            rhs.physical_access_new_overfull_cells)
            return lhs.physical_access_new_overfull_cells <
                           rhs.physical_access_new_overfull_cells
                       ? -1
                       : 1;
        comparison = f3dgr::initial_route::compareScalar(
            lhs.physical_access_excess_delta,
            rhs.physical_access_excess_delta);
        if (comparison != 0) return comparison;
        comparison = f3dgr::initial_route::compareScalar(
            lhs.physical_access_energy_delta,
            rhs.physical_access_energy_delta);
        if (comparison != 0) return comparison;
    } else {
        comparison = f3dgr::initial_route::compareScalar(
            lhs.negotiated_history_load, rhs.negotiated_history_load);
        if (comparison != 0) return comparison;
    }
    if (order == f3dgr::initial_route::ObjectiveOrder::
                     EvidenceConvexBeforeWire ||
        order == f3dgr::initial_route::ObjectiveOrder::
                     PhysicalTofHistoryAccessBeforeConvexWire ||
        order == f3dgr::initial_route::ObjectiveOrder::
                     PhysicalReducedCostAccessBeforeConvexWire) {
        comparison = f3dgr::initial_route::compareScalar(
            lhs.quadratic_energy_delta, rhs.quadratic_energy_delta);
        if (comparison != 0) return comparison;
        comparison = f3dgr::initial_route::compareScalar(
            lhs.wirelength, rhs.wirelength);
    } else {
        comparison = f3dgr::initial_route::compareScalar(
            lhs.wirelength, rhs.wirelength);
        if (comparison != 0) return comparison;
        comparison = f3dgr::initial_route::compareScalar(
            lhs.quadratic_energy_delta, rhs.quadratic_energy_delta);
    }
    if (comparison != 0) return comparison;
    return f3dgr::initial_route::compareScalar(
        lhs.hbt_official_excess_delta,
        rhs.hbt_official_excess_delta);
}

template <std::size_t LhsCapacity, std::size_t RhsCapacity>
inline bool shadowComponentwiseNoGreater(
    const InlineVector<CanonicalShadowDelta, LhsCapacity>& lhs,
    const InlineVector<CanonicalShadowDelta, RhsCapacity>& rhs) {
    std::size_t left = 0;
    std::size_t right = 0;
    while (left < lhs.size() || right < rhs.size()) {
        if (right == rhs.size() ||
            (left < lhs.size() &&
             lhs[left].resource < rhs[right].resource))
            return false;
        if (left == lhs.size() ||
            rhs[right].resource < lhs[left].resource) {
            ++right;
            continue;
        }
        if (lhs[left].demand > rhs[right].demand) return false;
        ++left;
        ++right;
    }
    return true;
}

inline std::uint64_t layerSignature(const std::vector<int>& layers) noexcept {
    std::uint64_t signature = UINT64_C(1469598103934665603);
    for (int layer : layers) {
        signature ^= static_cast<std::uint64_t>(layer + 1);
        signature *= UINT64_C(1099511628211);
    }
    return signature;
}

inline bool assignmentLess(const Assignment& lhs,
                           const Assignment& rhs) {
    return std::tie(lhs.start_layer, lhs.end_layer, lhs.segment_layers) <
           std::tie(rhs.start_layer, rhs.end_layer, rhs.segment_layers);
}

struct CanonicalTransition {
    bool feasible = false;
    Objective additive;
    InlineVector<CanonicalShadowDelta, 16> shadow;
};

struct State {
    int start_layer = -1;
    int current_layer = -1;
    Objective objective;
    std::size_t trace_node = std::numeric_limits<std::size_t>::max();
    std::uint64_t lex_rank = 0;
    std::size_t start_domain_index = 0;
    std::size_t current_domain_index = 0;
    std::size_t structural_state_index = 0;
    InlineVector<CanonicalShadowDelta, 8> active_shadow;
};

struct TraceNode {
    std::size_t previous = std::numeric_limits<std::size_t>::max();
    int layer = -1;
};

template <std::size_t Capacity>
inline std::size_t stateKeyHash(
    int start_layer,
    int current_layer,
    const InlineVector<CanonicalShadowDelta, Capacity>& active_shadow) noexcept {
    std::size_t value = std::hash<int>{}(start_layer);
    auto mix = [&](std::size_t word) {
        value ^= word + static_cast<std::size_t>(0x9e3779b9U) +
                 (value << 6) + (value >> 2);
    };
    mix(std::hash<int>{}(current_layer));
    for (const auto& entry : active_shadow) {
        mix(std::hash<int>{}(entry.resource));
        mix(std::hash<double>{}(entry.demand));
    }
    return value;
}

template <typename StateLike>
inline bool stateBetter(
    const Objective& candidate_objective,
    std::uint64_t candidate_predecessor_lex_rank,
    const StateLike& current,
    f3dgr::initial_route::ObjectiveOrder objective_order) {
    const int comparison = f3dgr::initial_route::compareObjectives(
        candidate_objective, current.objective, objective_order);
    if (comparison != 0) return comparison < 0;
    // All candidates for one next-state key have the same appended layer.
    // Their full layer traces therefore have the same lexicographic order as
    // their predecessor traces.  Keeping a rank avoids copying an O(S) layer
    // vector on every one of the O(S*F*L) relaxations.
    return candidate_predecessor_lex_rank < current.lex_rank;
}

template <std::size_t LhsCapacity, std::size_t RhsCapacity,
          std::size_t OutputCapacity>
inline bool mergeSortedShadow(
    const InlineVector<CanonicalShadowDelta, LhsCapacity>& lhs,
    const InlineVector<CanonicalShadowDelta, RhsCapacity>& rhs,
    InlineVector<CanonicalShadowDelta, OutputCapacity>& output) {
    output.clear();
    output.reserve(lhs.size() + rhs.size());
    std::size_t left = 0;
    std::size_t right = 0;
    while (left < lhs.size() || right < rhs.size()) {
        if (right == rhs.size() ||
            (left < lhs.size() &&
             lhs[left].resource < rhs[right].resource)) {
            output.push_back(lhs[left++]);
            continue;
        }
        if (left == lhs.size() ||
            rhs[right].resource < lhs[left].resource) {
            output.push_back(rhs[right++]);
            continue;
        }
        const double demand = lhs[left].demand + rhs[right].demand;
        if (!std::isfinite(demand)) return false;
        if (lhs[left].last_junction != rhs[right].last_junction)
            return false;
        output.push_back(
            {lhs[left].resource, demand, lhs[left].last_junction});
        ++left;
        ++right;
    }
    return true;
}

}  // namespace detail

// Exact factorized solver for one complete rectilinear scaffold.
//
// The Cartesian assignment is a chain: segment wire costs are unary terms and
// bend-via stacks are pairwise terms.  Ordinary-via landing shadows are the
// only non-additive term.  A shadow resource is kept in the state only while a
// later bend can still touch it; after its last possible occurrence the exact
// convex resource cost is finalized and the resource is eliminated.  Thus no
// top-K, score threshold, fixed frontier cap, or testcase-specific prune is
// used.  With disjoint bend shadows the state immediately reduces to
// (start_layer, current_layer), while overlapping shadows remain exact.
inline Result solve(
    std::vector<std::vector<SegmentOption>> segment_domains,
    const TransitionBuilder& build_transition,
    const ShadowCost& shadow_cost,
    const CancellationCallback& should_cancel = {},
    f3dgr::initial_route::ObjectiveOrder objective_order =
        f3dgr::initial_route::ObjectiveOrder::CompactWireBeforeConvex,
    bool preserve_start_layer = true,
    const std::vector<f3dgr::initial_route::Objective>*
        initial_layer_messages = nullptr,
    bool linearized_shadow = false) {
    Result result;
    using ProfileClock = std::chrono::steady_clock;
    Profile& aggregate_profile = mutableProfile();
    ++aggregate_profile.solves;
    auto cancelled = [&]() {
        return should_cancel && should_cancel();
    };
    auto fail_cancelled = [&]() {
        result.feasible = false;
        result.cancelled = true;
        result.failure = Failure::Cancelled;
        result.assignments.clear();
        return result;
    };

    if (cancelled()) return fail_cancelled();
    if (segment_domains.empty() || !build_transition || !shadow_cost ||
        !f3dgr::initial_route::validObjectiveOrder(objective_order)) {
        result.failure = Failure::InvalidSegmentDomain;
        return result;
    }

    result.stats.represented_cartesian_assignments = 1;
    for (std::vector<SegmentOption>& domain : segment_domains) {
        if (cancelled()) return fail_cancelled();
        std::sort(domain.begin(), domain.end(),
                  [](const SegmentOption& lhs, const SegmentOption& rhs) {
                      return lhs.layer < rhs.layer;
                  });
        if (domain.empty()) {
            result.failure = Failure::InvalidSegmentDomain;
            return result;
        }
        int previous_layer = -1;
        bool have_previous = false;
        for (const SegmentOption& option : domain) {
            detail::record(result.stats.segment_options,
                           result.stats.counter_saturated);
            if (option.layer < 0 ||
                (have_previous && option.layer == previous_layer)) {
                result.failure = Failure::InvalidSegmentDomain;
                return result;
            }
            if (!detail::finiteObjective(option.objective) ||
                option.objective.via_landing_shadow_delta != 0.0 ||
                option.objective.ordinary_via_span != 0) {
                result.failure = Failure::InvalidSegmentObjective;
                return result;
            }
            previous_layer = option.layer;
            have_previous = true;
        }
        detail::multiplyCount(
            result.stats.represented_cartesian_assignments,
            static_cast<std::uint64_t>(domain.size()),
            result.stats.counter_saturated);
    }

    const std::size_t junction_count = segment_domains.size() - 1;
    const auto transition_build_begin = ProfileClock::now();
    struct TransitionMatrix {
        std::size_t offset = 0;
        std::size_t next_count = 0;
    };
    std::vector<TransitionMatrix> transitions(junction_count);
    std::size_t transition_entry_count = 0;
    for (std::size_t junction = 0; junction < junction_count; ++junction) {
        TransitionMatrix& matrix = transitions[junction];
        matrix.offset = transition_entry_count;
        matrix.next_count = segment_domains[junction + 1].size();
        transition_entry_count +=
            segment_domains[junction].size() * matrix.next_count;
    }
    // A run owns one contiguous transition image.  The former vector per
    // junction performed hundreds of thousands of allocator round trips on
    // large designs even though all matrices have the same lifetime.
    std::vector<detail::CanonicalTransition> transition_entries(
        transition_entry_count);
    auto transition_at = [&](std::size_t junction,
                             std::size_t previous,
                             std::size_t next)
        -> detail::CanonicalTransition& {
        const TransitionMatrix& matrix = transitions[junction];
        return transition_entries[
            matrix.offset + previous * matrix.next_count + next];
    };
    std::unordered_map<int, std::size_t> last_resource_junction;

    for (std::size_t junction = 0; junction < junction_count; ++junction) {
        for (std::size_t previous_index = 0;
             previous_index < segment_domains[junction].size();
             ++previous_index) {
            const SegmentOption& previous =
                segment_domains[junction][previous_index];
            for (std::size_t next_index = 0;
                 next_index < segment_domains[junction + 1].size();
                 ++next_index) {
                const SegmentOption& next =
                    segment_domains[junction + 1][next_index];
                if (cancelled()) return fail_cancelled();
                detail::record(result.stats.transition_options,
                               result.stats.counter_saturated);
                TransitionOption raw =
                    build_transition(junction, previous.layer, next.layer);
                detail::CanonicalTransition& canonical =
                    transition_at(junction, previous_index, next_index);
                canonical.feasible = raw.feasible;
                if (!raw.feasible) continue;
                if (!detail::finiteObjective(raw.additive) ||
                    raw.additive.via_landing_shadow_delta != 0.0) {
                    result.failure = Failure::InvalidTransition;
                    return result;
                }
                canonical.additive = raw.additive;
                std::sort(raw.shadow.begin(), raw.shadow.end(),
                          [](const ShadowDelta& lhs,
                             const ShadowDelta& rhs) {
                              return lhs.resource < rhs.resource;
                          });
                for (const ShadowDelta& delta : raw.shadow) {
                    if (delta.resource < 0 || !std::isfinite(delta.demand) ||
                        delta.demand < 0.0) {
                        result.failure = Failure::InvalidTransition;
                        return result;
                    }
                    if (delta.demand == 0.0) continue;
                    if (!canonical.shadow.empty() &&
                        canonical.shadow.back().resource == delta.resource) {
                        canonical.shadow.back().demand += delta.demand;
                        if (!std::isfinite(canonical.shadow.back().demand)) {
                            result.failure = Failure::InvalidTransition;
                            return result;
                        }
                    } else {
                        canonical.shadow.push_back(
                            {delta.resource, delta.demand, junction});
                    }
                    if (!linearized_shadow)
                        last_resource_junction[delta.resource] = junction;
                }
                if (linearized_shadow) {
                    // Pi is frozen and linear: price each transition now.
                    // Shared shadow resources then need no pending state.
                    for (const auto& delta : canonical.shadow) {
                        const double price = shadow_cost(delta.resource,
                                                         delta.demand);
                        if (!std::isfinite(price) || price < 0.0 ||
                            !std::isfinite(canonical.additive.resource_cost_um + price)) {
                            result.failure = Failure::InvalidShadowCost;
                            return result;
                        }
                        canonical.additive.resource_cost_um += price;
                    }
                    canonical.shadow.clear();
                }
            }
        }
    }
    for (detail::CanonicalTransition& transition : transition_entries) {
        for (CanonicalShadowDelta& delta : transition.shadow) {
            const auto last = last_resource_junction.find(delta.resource);
            if (last == last_resource_junction.end()) {
                result.failure = Failure::InternalInvariant;
                return result;
            }
            delta.last_junction = last->second;
        }
    }
    const auto transition_build_end = ProfileClock::now();
    aggregate_profile.transition_build_sec +=
        std::chrono::duration<double>(transition_build_end -
                                      transition_build_begin).count();

    // Retained states own only a backpointer.  The old implementation copied
    // the complete prefix layer vector on every relaxation and rebuilt two
    // ordered maps for every shadow merge.  That changed the practical cost
    // from the intended chain DP into allocator-bound O(S*F*L*S) work on long
    // unit-step runs.  A flat frontier plus trace nodes is the same exact
    // state graph without per-relaxation prefix copies.
    const std::size_t no_trace =
        std::numeric_limits<std::size_t>::max();
    std::vector<detail::TraceNode> trace_nodes;
    trace_nodes.reserve(segment_domains.front().size() *
                        std::max<std::size_t>(1, segment_domains.size()));
    std::vector<detail::State> frontier;
    frontier.reserve(segment_domains.front().size());
    std::uint64_t initial_rank = 0;
    for (std::size_t option_index = 0;
         option_index < segment_domains.front().size(); ++option_index) {
        const SegmentOption& option =
            segment_domains.front()[option_index];
        Objective initial_objective = option.objective;
        if (initial_layer_messages != nullptr) {
            if (option.layer < 0 ||
                option.layer >= static_cast<int>(
                    initial_layer_messages->size())) {
                result.failure = Failure::InvalidSegmentDomain;
                return result;
            }
            const Objective& message =
                (*initial_layer_messages)[option.layer];
            if (!message.feasible) continue;
            if (!detail::finiteObjective(message)) {
                result.failure = Failure::InvalidSegmentObjective;
                return result;
            }
            initial_objective =
                f3dgr::initial_route::addObjectives(
                    initial_objective, message);
        }
        detail::State state;
        state.start_layer = option.layer;
        state.current_layer = option.layer;
        state.objective = initial_objective;
        state.lex_rank = initial_rank++;
        state.start_domain_index = option_index;
        state.current_domain_index = option_index;
        state.structural_state_index = option_index;
        state.trace_node = trace_nodes.size();
        trace_nodes.push_back({no_trace, option.layer});
        frontier.push_back(std::move(state));
        detail::record(result.stats.states_visited,
                       result.stats.counter_saturated);
    }
    if (frontier.empty()) {
        result.failure = Failure::NoFeasibleAssignment;
        return result;
    }
    result.stats.max_frontier_states = frontier.size();

    // A child-message run does not publish the start-layer dimension.  Fold
    // the objective directly into the exact active-shadow state graph so the
    // structural automaton is neither materialized nor traversed a second
    // time.  This is the bottom-up min-plus message used by whole-tree LA.
    if (!preserve_start_layer) {
        using ShadowImage = InlineVector<CanonicalShadowDelta, 8>;
        struct CompactState {
            int start_layer = -1;
            int current_layer = -1;
            Objective objective;
            std::size_t trace_node = no_trace;
            std::uint64_t lex_rank = 0;
            std::size_t start_domain_index = 0;
            std::size_t current_domain_index = 0;
            std::size_t shadow_image = 0;
        };
        std::vector<CompactState> compact_frontier;
        compact_frontier.reserve(frontier.size());
        for (const detail::State& state : frontier) {
            compact_frontier.push_back(
                {state.start_layer, state.current_layer, state.objective,
                 state.trace_node, state.lex_rank, state.start_domain_index,
                 state.current_domain_index, 0});
        }
        std::vector<ShadowImage> shadow_images(1);
        std::vector<CompactState> next_frontier;
        std::vector<ShadowImage> next_shadow_images;
        std::vector<std::size_t> best_prefix;
        std::vector<unsigned char> shadow_alive;
        std::vector<std::size_t> lexicographic_order;
        const auto recurrence_begin = ProfileClock::now();
        for (std::size_t junction = 0; junction < junction_count;
             ++junction) {
            next_frontier.clear();
            next_shadow_images.clear();
            const std::size_t next_layer_count =
                segment_domains[junction + 1].size();
            next_frontier.reserve(compact_frontier.size() * next_layer_count);
            next_shadow_images.reserve(compact_frontier.size());
            InlineVector<CanonicalShadowDelta, 24> combined_shadow;
            ShadowImage active_shadow;
            for (const CompactState& old_state : compact_frontier) {
                if (cancelled()) return fail_cancelled();
                if (old_state.current_domain_index >=
                        segment_domains[junction].size() ||
                    old_state.shadow_image >= shadow_images.size()) {
                    result.failure = Failure::InternalInvariant;
                    return result;
                }
                    for (std::size_t next_option_index = 0;
                     next_option_index < next_layer_count;
                     ++next_option_index) {
                    const detail::CanonicalTransition& transition =
                        transition_at(junction,
                                      old_state.current_domain_index,
                                      next_option_index);
                    if (!transition.feasible) continue;
                    ++aggregate_profile.structural_arcs;
                    if (!detail::mergeSortedShadow(
                            shadow_images[old_state.shadow_image],
                            transition.shadow,
                            combined_shadow)) {
                        result.failure = Failure::InvalidTransition;
                        return result;
                    }
                    active_shadow.clear();
                    active_shadow.reserve(combined_shadow.size());
                    double finalized_shadow_cost = 0.0;
                    for (const auto& entry : combined_shadow) {
                        if (entry.last_junction > junction) {
                            active_shadow.push_back(entry);
                            continue;
                        }
                        const double cost =
                            shadow_cost(entry.resource, entry.demand);
                        if (!std::isfinite(cost) || cost < 0.0 ||
                            !std::isfinite(finalized_shadow_cost + cost)) {
                            result.failure = Failure::InvalidShadowCost;
                            return result;
                        }
                        finalized_shadow_cost += cost;
                    }
                    Objective increment =
                        f3dgr::initial_route::addObjectives(
                            transition.additive,
                            segment_domains[junction + 1]
                                           [next_option_index].objective);
                    if (f3dgr::routing_objective::config().enabled)
                        increment.resource_cost_um += finalized_shadow_cost;
                    else
                        increment.via_landing_shadow_delta += finalized_shadow_cost;
                    const Objective candidate_objective =
                        f3dgr::initial_route::addObjectives(
                            old_state.objective, increment);
                    if (!detail::finiteObjective(candidate_objective)) {
                        result.failure = Failure::InvalidTransition;
                        return result;
                    }
                    detail::record(result.stats.states_visited,
                                   result.stats.counter_saturated);
                    const int next_layer =
                        segment_domains[junction + 1]
                                       [next_option_index].layer;
                    std::size_t next_shadow_image = no_trace;
                    for (std::size_t image = 0;
                         image < next_shadow_images.size(); ++image) {
                        if (next_shadow_images[image] == active_shadow) {
                            next_shadow_image = image;
                            break;
                        }
                    }
                    if (next_shadow_image == no_trace) {
                        next_shadow_image = next_shadow_images.size();
                        next_shadow_images.push_back(active_shadow);
                        aggregate_profile.max_active_shadow_ids =
                            std::max<std::uint64_t>(
                                aggregate_profile.max_active_shadow_ids,
                                static_cast<std::uint64_t>(
                                    active_shadow.size()));
                    }
                    std::size_t matched = no_trace;
                    for (std::size_t candidate_index = 0;
                         candidate_index < next_frontier.size();
                         ++candidate_index) {
                        const CompactState& candidate =
                            next_frontier[candidate_index];
                        if (candidate.current_domain_index ==
                                next_option_index &&
                            candidate.shadow_image == next_shadow_image) {
                            matched = candidate_index;
                            break;
                        }
                    }
                    if (matched == no_trace) {
                        CompactState candidate;
                        candidate.start_layer = old_state.start_layer;
                        candidate.current_layer = next_layer;
                        candidate.objective = candidate_objective;
                        candidate.trace_node = old_state.trace_node;
                        candidate.lex_rank = old_state.lex_rank;
                        candidate.start_domain_index =
                            old_state.start_domain_index;
                        candidate.current_domain_index = next_option_index;
                        candidate.shadow_image = next_shadow_image;
                        matched = next_frontier.size();
                        next_frontier.push_back(std::move(candidate));
                        ++aggregate_profile.structural_states;
                    } else if (detail::stateBetter(
                                   candidate_objective,
                                   old_state.lex_rank,
                                   next_frontier[matched],
                                   objective_order)) {
                        next_frontier[matched].start_layer =
                            old_state.start_layer;
                        next_frontier[matched].start_domain_index =
                            old_state.start_domain_index;
                        next_frontier[matched].objective =
                            candidate_objective;
                        next_frontier[matched].trace_node =
                            old_state.trace_node;
                        next_frontier[matched].lex_rank =
                            old_state.lex_rank;
                    }
                }
            }
            if (next_frontier.empty()) {
                result.failure = Failure::NoFeasibleAssignment;
                return result;
            }
            // All labels in one bucket stop on the same segment layer, so
            // every legal suffix has identical wire/via choices from here.
            // The active image can change only the two trailing via fields.
            // Retain every prefix-tied image, but remove labels already
            // strictly worse before those fields.  This is the same
            // label-setting dominance used by negotiated routers, applied to
            // the exact bounded shadow signature rather than a score cap.
            best_prefix.assign(next_layer_count, no_trace);
            for (std::size_t state_index = 0;
                 state_index < next_frontier.size(); ++state_index) {
                const std::size_t layer_index =
                    next_frontier[state_index].current_domain_index;
                if (layer_index >= next_layer_count) {
                    result.failure = Failure::InternalInvariant;
                    return result;
                }
                const std::size_t current = best_prefix[layer_index];
                if (current == no_trace ||
                    detail::compareBeforeViaLanding(
                        next_frontier[state_index].objective,
                        next_frontier[current].objective,
                        objective_order) < 0)
                    best_prefix[layer_index] = state_index;
            }
            std::size_t write = 0;
            for (std::size_t state_index = 0;
                 state_index < next_frontier.size(); ++state_index) {
                const std::size_t layer_index =
                    next_frontier[state_index].current_domain_index;
                const std::size_t best = best_prefix[layer_index];
                if (best == no_trace ||
                    detail::compareBeforeViaLanding(
                        next_frontier[state_index].objective,
                        next_frontier[best].objective,
                        objective_order) > 0) {
                    detail::record(result.stats.prefix_dominated_states,
                                   result.stats.counter_saturated);
                    ++aggregate_profile.prefix_dominated_states;
                    continue;
                }
                if (write != state_index)
                    next_frontier[write] =
                        std::move(next_frontier[state_index]);
                ++write;
            }
            next_frontier.resize(write);
            shadow_alive.assign(next_frontier.size(), 1);
            for (std::size_t dominated = 0;
                 dominated < next_frontier.size(); ++dominated) {
                for (std::size_t candidate = 0;
                     candidate < next_frontier.size(); ++candidate) {
                    if (candidate == dominated ||
                        next_frontier[candidate].current_domain_index !=
                            next_frontier[dominated].current_domain_index ||
                        detail::compareBeforeViaLanding(
                            next_frontier[candidate].objective,
                            next_frontier[dominated].objective,
                            objective_order) != 0)
                        continue;
                    const bool via_regularized =
                        f3dgr::routing_objective::config().enabled ||
                        objective_order ==
                        f3dgr::initial_route::ObjectiveOrder::
                            FrozenLayerAssignmentViaRegularized;
                    int objective_comparison = 0;
                    int shadow_comparison = 0;
                    if (via_regularized) {
                        objective_comparison =
                            f3dgr::initial_route::compareObjectives(
                                next_frontier[candidate].objective,
                                next_frontier[dominated].objective,
                                objective_order);
                        if (objective_comparison > 0) continue;
                    } else {
                        shadow_comparison =
                            f3dgr::initial_route::compareScalar(
                                next_frontier[candidate].objective
                                    .via_landing_shadow_delta,
                                next_frontier[dominated].objective
                                    .via_landing_shadow_delta);
                        if (shadow_comparison > 0 ||
                            (shadow_comparison == 0 &&
                             next_frontier[candidate].objective
                                     .ordinary_via_span >
                                 next_frontier[dominated].objective
                                     .ordinary_via_span))
                            continue;
                    }
                    const std::size_t candidate_image =
                        next_frontier[candidate].shadow_image;
                    const std::size_t dominated_image =
                        next_frontier[dominated].shadow_image;
                    if (candidate_image >= next_shadow_images.size() ||
                        dominated_image >= next_shadow_images.size()) {
                        result.failure = Failure::InternalInvariant;
                        return result;
                    }
                    if (!detail::shadowComponentwiseNoGreater(
                            next_shadow_images[candidate_image],
                            next_shadow_images[dominated_image]))
                        continue;
                    const bool strict =
                        (via_regularized && objective_comparison < 0) ||
                        (!via_regularized &&
                         (shadow_comparison < 0 ||
                          next_frontier[candidate].objective
                                  .ordinary_via_span <
                              next_frontier[dominated].objective
                                  .ordinary_via_span)) ||
                        (!f3dgr::routing_objective::config().enabled &&
                         !(next_shadow_images[candidate_image] ==
                           next_shadow_images[dominated_image]));
                    if (!strict &&
                        next_frontier[candidate].lex_rank >=
                            next_frontier[dominated].lex_rank)
                        continue;
                    shadow_alive[dominated] = 0;
                    detail::record(result.stats.shadow_dominated_states,
                                   result.stats.counter_saturated);
                    ++aggregate_profile.shadow_dominated_states;
                    break;
                }
            }
            write = 0;
            for (std::size_t state_index = 0;
                 state_index < next_frontier.size(); ++state_index) {
                if (!shadow_alive[state_index]) continue;
                if (write != state_index)
                    next_frontier[write] =
                        std::move(next_frontier[state_index]);
                ++write;
            }
            next_frontier.resize(write);
            lexicographic_order.resize(next_frontier.size());
            for (std::size_t index = 0;
                 index < lexicographic_order.size(); ++index)
                lexicographic_order[index] = index;
            std::sort(
                lexicographic_order.begin(), lexicographic_order.end(),
                [&](std::size_t lhs, std::size_t rhs) {
                    return std::tie(next_frontier[lhs].lex_rank,
                                    next_frontier[lhs].current_layer) <
                           std::tie(next_frontier[rhs].lex_rank,
                                    next_frontier[rhs].current_layer);
                });
            std::uint64_t next_rank = 0;
            std::pair<std::uint64_t, int> previous_prefix{0, 0};
            bool have_previous_prefix = false;
            for (std::size_t state_index : lexicographic_order) {
                CompactState& state = next_frontier[state_index];
                const std::pair<std::uint64_t, int> prefix{
                    state.lex_rank, state.current_layer};
                if (have_previous_prefix && prefix != previous_prefix)
                    ++next_rank;
                const std::size_t previous_trace = state.trace_node;
                state.lex_rank = next_rank;
                state.trace_node = trace_nodes.size();
                trace_nodes.push_back(
                    {previous_trace, state.current_layer});
                previous_prefix = prefix;
                have_previous_prefix = true;
            }
            compact_frontier.swap(next_frontier);
            shadow_images.swap(next_shadow_images);
            result.stats.max_frontier_states =
                std::max<std::uint64_t>(
                    result.stats.max_frontier_states,
                    static_cast<std::uint64_t>(compact_frontier.size()));
            aggregate_profile.max_structural_frontier =
                std::max<std::uint64_t>(
                    aggregate_profile.max_structural_frontier,
                    static_cast<std::uint64_t>(compact_frontier.size()));
        }
        aggregate_profile.endpoint_recurrence_sec +=
            std::chrono::duration<double>(ProfileClock::now() -
                                          recurrence_begin).count();

        const auto traceback_begin = ProfileClock::now();
        result.assignments.reserve(compact_frontier.size());
        for (const CompactState& state : compact_frontier) {
            if (cancelled()) return fail_cancelled();
            if (state.shadow_image >= shadow_images.size() ||
                !shadow_images[state.shadow_image].empty()) {
                result.failure = Failure::InternalInvariant;
                result.assignments.clear();
                return result;
            }
            Assignment assignment;
            assignment.start_layer = state.start_layer;
            assignment.end_layer = state.current_layer;
            assignment.objective = state.objective;
            assignment.segment_layers.resize(segment_domains.size());
            std::size_t trace = state.trace_node;
            for (std::size_t reverse = segment_domains.size();
                 reverse > 0; --reverse) {
                if (trace == no_trace || trace >= trace_nodes.size()) {
                    result.failure = Failure::InternalInvariant;
                    result.assignments.clear();
                    return result;
                }
                assignment.segment_layers[reverse - 1] =
                    trace_nodes[trace].layer;
                trace = trace_nodes[trace].previous;
            }
            if (trace != no_trace) {
                result.failure = Failure::InternalInvariant;
                result.assignments.clear();
                return result;
            }
            assignment.stable_signature =
                detail::layerSignature(assignment.segment_layers);
            result.assignments.push_back(std::move(assignment));
        }
        std::sort(result.assignments.begin(), result.assignments.end(),
                  detail::assignmentLess);
        detail::addCount(
            result.stats.published_endpoint_arcs,
            static_cast<std::uint64_t>(result.assignments.size()),
            result.stats.counter_saturated);
        result.feasible = !result.assignments.empty();
        result.failure = result.feasible ? Failure::None
                                         : Failure::NoFeasibleAssignment;
        aggregate_profile.traceback_sec +=
            std::chrono::duration<double>(ProfileClock::now() -
                                          traceback_begin).count();
        return result;
    }

    // The active shadow image depends on the layer trace but not on the
    // published start layer or on the accumulated routing objective.  Build
    // that finite-state automaton once per scaffold, then reuse its exact
    // transitions for every start-layer endpoint recurrence.  This removes
    // repeated vector merges and hash lookups without merging or discarding
    // any physical-layer assignment.
    struct StructuralState {
        std::size_t current_domain_index = 0;
        InlineVector<CanonicalShadowDelta, 8> active_shadow;
    };
    struct StructuralArc {
        std::size_t next_state = 0;
        std::size_t next_domain_index = 0;
        Objective incremental_objective;
    };
    std::vector<std::vector<std::vector<StructuralArc>>> automaton(
        junction_count);
    std::vector<std::size_t> structural_state_counts(
        segment_domains.size(), 0);
    std::vector<StructuralState> structural_frontier;
    structural_frontier.reserve(segment_domains.front().size());
    for (std::size_t layer_index = 0;
         layer_index < segment_domains.front().size(); ++layer_index)
        structural_frontier.push_back({layer_index, {}});
    structural_state_counts[0] = structural_frontier.size();

    const auto structural_build_begin = ProfileClock::now();
    for (std::size_t junction = 0; junction < junction_count; ++junction) {
        std::vector<StructuralState> next_structural_frontier;
        std::unordered_multimap<std::size_t, std::size_t> next_index;
        const std::size_t next_layer_count =
            segment_domains[junction + 1].size();
        next_structural_frontier.reserve(
            structural_frontier.size() * next_layer_count);
        next_index.reserve(structural_frontier.size() * next_layer_count);
        automaton[junction].resize(structural_frontier.size());
    InlineVector<CanonicalShadowDelta, 24> combined_shadow;
    InlineVector<CanonicalShadowDelta, 8> active_shadow;
        for (std::size_t structural_index = 0;
             structural_index < structural_frontier.size();
             ++structural_index) {
            if (cancelled()) return fail_cancelled();
            const StructuralState& old =
                structural_frontier[structural_index];
            if (old.current_domain_index >=
                segment_domains[junction].size()) {
                result.failure = Failure::InternalInvariant;
                return result;
            }
            std::vector<StructuralArc>& outgoing =
                automaton[junction][structural_index];
            outgoing.reserve(next_layer_count);
            for (std::size_t next_option_index = 0;
                 next_option_index < next_layer_count;
                 ++next_option_index) {
                if (cancelled()) return fail_cancelled();
                const detail::CanonicalTransition& transition =
                    transition_at(junction, old.current_domain_index,
                                  next_option_index);
                if (!transition.feasible) continue;
                if (!detail::mergeSortedShadow(
                        old.active_shadow, transition.shadow,
                        combined_shadow)) {
                    result.failure = Failure::InvalidTransition;
                    return result;
                }
                active_shadow.clear();
                active_shadow.reserve(combined_shadow.size());
                double finalized_shadow_cost = 0.0;
                for (const auto& entry : combined_shadow) {
                    if (entry.last_junction > junction) {
                        active_shadow.push_back(entry);
                        continue;
                    }
                    const double cost =
                        shadow_cost(entry.resource, entry.demand);
                    if (!std::isfinite(cost) || cost < 0.0 ||
                        !std::isfinite(finalized_shadow_cost + cost)) {
                        result.failure = Failure::InvalidShadowCost;
                        return result;
                    }
                    finalized_shadow_cost += cost;
                }
                const int next_layer =
                    segment_domains[junction + 1][next_option_index].layer;
                const std::size_t key_hash = detail::stateKeyHash(
                    0, next_layer, active_shadow);
                std::size_t next_state = no_trace;
                const auto range = next_index.equal_range(key_hash);
                for (auto found = range.first; found != range.second;
                     ++found) {
                    const StructuralState& candidate =
                        next_structural_frontier[found->second];
                    if (candidate.current_domain_index == next_option_index &&
                        candidate.active_shadow == active_shadow) {
                        next_state = found->second;
                        break;
                    }
                }
                if (next_state == no_trace) {
                    next_state = next_structural_frontier.size();
                    next_structural_frontier.push_back(
                        {next_option_index, active_shadow});
                    next_index.emplace(key_hash, next_state);
                    aggregate_profile.max_active_shadow_ids =
                        std::max<std::uint64_t>(
                            aggregate_profile.max_active_shadow_ids,
                            static_cast<std::uint64_t>(active_shadow.size()));
                }
                Objective incremental_objective =
                    f3dgr::initial_route::addObjectives(
                        transition.additive,
                        segment_domains[junction + 1]
                                       [next_option_index].objective);
                double& shadow_field = f3dgr::routing_objective::config().enabled
                    ? incremental_objective.resource_cost_um
                    : incremental_objective.via_landing_shadow_delta;
                if (!std::isfinite(shadow_field + finalized_shadow_cost)) {
                    result.failure = Failure::InvalidShadowCost;
                    return result;
                }
                shadow_field += finalized_shadow_cost;
                if (!detail::finiteObjective(incremental_objective)) {
                    result.failure = Failure::InvalidTransition;
                    return result;
                }
                // The increment depends on the structural shadow state and
                // next layer, but never on the published start layer.  Build
                // it once here instead of repeating the same objective
                // algebra for every start-layer recurrence state.
                outgoing.push_back(
                    {next_state, next_option_index,
                     incremental_objective});
                ++aggregate_profile.structural_arcs;
            }
        }
        if (next_structural_frontier.empty()) {
            result.failure = Failure::NoFeasibleAssignment;
            return result;
        }
        structural_state_counts[junction + 1] =
            next_structural_frontier.size();
        aggregate_profile.structural_states +=
            static_cast<std::uint64_t>(next_structural_frontier.size());
        aggregate_profile.max_structural_frontier =
            std::max<std::uint64_t>(
                aggregate_profile.max_structural_frontier,
                static_cast<std::uint64_t>(
                    next_structural_frontier.size()));
        structural_frontier = std::move(next_structural_frontier);
    }
    const auto structural_build_end = ProfileClock::now();
    aggregate_profile.structural_build_sec +=
        std::chrono::duration<double>(structural_build_end -
                                      structural_build_begin).count();

    const std::size_t start_count = segment_domains.front().size();
    const auto endpoint_recurrence_begin = ProfileClock::now();
    for (std::size_t junction = 0; junction < junction_count; ++junction) {
        const std::size_t next_structural_count =
            structural_state_counts[junction + 1];
        std::vector<detail::State> next_frontier;
        next_frontier.reserve(
            (preserve_start_layer ? start_count : 1) *
            next_structural_count);
        std::vector<std::size_t> next_slot(
            (preserve_start_layer ? start_count : 1) *
                next_structural_count,
            no_trace);
        for (const detail::State& old_state : frontier) {
            if (cancelled()) return fail_cancelled();
            if (old_state.structural_state_index >=
                automaton[junction].size()) {
                result.failure = Failure::InternalInvariant;
                return result;
            }
            for (const StructuralArc& arc :
                 automaton[junction][old_state.structural_state_index]) {
                if (cancelled()) return fail_cancelled();
                Objective candidate_objective =
                    f3dgr::initial_route::addObjectives(
                        old_state.objective,
                        arc.incremental_objective);
                if (!detail::finiteObjective(candidate_objective)) {
                    result.failure = Failure::InvalidTransition;
                    return result;
                }
                detail::record(result.stats.states_visited,
                               result.stats.counter_saturated);
                const std::size_t slot =
                    (preserve_start_layer
                         ? old_state.start_domain_index *
                               next_structural_count
                         : 0) +
                    arc.next_state;
                std::size_t& matched = next_slot[slot];
                const int next_layer =
                    segment_domains[junction + 1]
                                   [arc.next_domain_index].layer;
                if (matched == no_trace) {
                    detail::State candidate;
                    candidate.start_layer = old_state.start_layer;
                    candidate.current_layer = next_layer;
                    candidate.objective = candidate_objective;
                    candidate.trace_node = old_state.trace_node;
                    candidate.lex_rank = old_state.lex_rank;
                    candidate.start_domain_index =
                        old_state.start_domain_index;
                    candidate.current_domain_index =
                        arc.next_domain_index;
                    candidate.structural_state_index = arc.next_state;
                    matched = next_frontier.size();
                    next_frontier.push_back(std::move(candidate));
                } else if (detail::stateBetter(
                               candidate_objective,
                               old_state.lex_rank,
                               next_frontier[matched],
                               objective_order)) {
                    next_frontier[matched].objective = candidate_objective;
                    next_frontier[matched].trace_node = old_state.trace_node;
                    next_frontier[matched].lex_rank = old_state.lex_rank;
                }
            }
        }
        if (next_frontier.empty()) {
            result.failure = Failure::NoFeasibleAssignment;
            return result;
        }
        std::vector<std::size_t> lexicographic_order(
            next_frontier.size());
        for (std::size_t index = 0;
             index < lexicographic_order.size(); ++index)
            lexicographic_order[index] = index;
        std::sort(
            lexicographic_order.begin(), lexicographic_order.end(),
            [&](std::size_t lhs, std::size_t rhs) {
                return std::tie(next_frontier[lhs].lex_rank,
                                next_frontier[lhs].current_layer) <
                       std::tie(next_frontier[rhs].lex_rank,
                                next_frontier[rhs].current_layer);
            });
        std::uint64_t next_rank = 0;
        std::pair<std::uint64_t, int> previous_prefix{0, 0};
        bool have_previous_prefix = false;
        for (std::size_t state_index : lexicographic_order) {
            detail::State& state = next_frontier[state_index];
            const std::pair<std::uint64_t, int> prefix{
                state.lex_rank, state.current_layer};
            if (have_previous_prefix && prefix != previous_prefix)
                ++next_rank;
            const std::size_t previous_trace = state.trace_node;
            state.lex_rank = next_rank;
            state.trace_node = trace_nodes.size();
            trace_nodes.push_back(
                {previous_trace, state.current_layer});
            previous_prefix = prefix;
            have_previous_prefix = true;
        }
        frontier = std::move(next_frontier);
        result.stats.max_frontier_states = std::max<std::uint64_t>(
            result.stats.max_frontier_states,
            static_cast<std::uint64_t>(frontier.size()));
    }
    const auto endpoint_recurrence_end = ProfileClock::now();
    aggregate_profile.endpoint_recurrence_sec +=
        std::chrono::duration<double>(endpoint_recurrence_end -
                                      endpoint_recurrence_begin).count();

    const auto traceback_begin = ProfileClock::now();
    result.assignments.reserve(frontier.size());
    for (const detail::State& state : frontier) {
        if (cancelled()) return fail_cancelled();
        if (state.structural_state_index >= structural_frontier.size() ||
            !structural_frontier[state.structural_state_index]
                 .active_shadow.empty()) {
            result.failure = Failure::InternalInvariant;
            result.assignments.clear();
            return result;
        }
        Assignment assignment;
        assignment.start_layer = state.start_layer;
        assignment.end_layer = state.current_layer;
        assignment.segment_layers.resize(segment_domains.size());
        std::size_t trace = state.trace_node;
        for (std::size_t reverse = segment_domains.size();
             reverse > 0; --reverse) {
            if (trace == no_trace || trace >= trace_nodes.size()) {
                result.failure = Failure::InternalInvariant;
                result.assignments.clear();
                return result;
            }
            assignment.segment_layers[reverse - 1] =
                trace_nodes[trace].layer;
            trace = trace_nodes[trace].previous;
        }
        if (trace != no_trace) {
            result.failure = Failure::InternalInvariant;
            result.assignments.clear();
            return result;
        }
        assignment.objective = state.objective;
        assignment.stable_signature =
            detail::layerSignature(assignment.segment_layers);
        result.assignments.push_back(std::move(assignment));
    }
    std::sort(result.assignments.begin(), result.assignments.end(),
              detail::assignmentLess);
    detail::addCount(result.stats.published_endpoint_arcs,
                     static_cast<std::uint64_t>(result.assignments.size()),
                     result.stats.counter_saturated);
    result.feasible = !result.assignments.empty();
    result.failure = result.feasible ? Failure::None
                                     : Failure::NoFeasibleAssignment;
    aggregate_profile.traceback_sec +=
        std::chrono::duration<double>(ProfileClock::now() -
                                      traceback_begin).count();
    return result;
}

}  // namespace layer_dag
}  // namespace initial_planar_scaffold
}  // namespace f3dgr

namespace graph {
namespace initial_route_detail {
inline bool laFinalResourceReuseEnabledCpu() {
    const char* value = std::getenv("MYGR_LA_FINAL_RESOURCE_REUSE");
    return value != nullptr && std::atoi(value) != 0;
}
}  // namespace initial_route_detail

struct WholeNetInitialRouteBuildStatsCpu {
    // Actual deterministic operations performed by the production adapter
    // around the exact interval-DP solve.  These counters survive cooperative
    // cancellation and mathematical infeasibility; route-result statistics
    // below remain transactional.  Saturation is explicit so a fair outer
    // scheduler never mistakes unsigned wraparound for a cheap attempt.
    // Input/tree/candidate-domain records or deterministic sort calls actually
    // inspected/executed before the exact solve.
    std::uint64_t materializer_validation_steps = 0;
    // Calls actually made to score one candidate arc with evaluatePaths().
    std::uint64_t candidate_arc_score_evaluations = 0;
    // Selected edge/junction/path records actually replayed after the solve.
    std::uint64_t materializer_traceback_steps = 0;
    bool materializer_work_saturated = false;
    // Actual deterministic operations observed inside the interval-DP solver.
    // Unlike the static topology sizes below, this remains populated when the
    // solve is infeasible or cooperatively cancelled so an outer fair scheduler
    // can charge the work that really occurred.
    f3dgr::initial_route::WorkStats solver_work;
    // In evidence-DAG mode every net first publishes a complete compact
    // incumbent into private storage.  Rich-domain work is a transactional
    // refinement: a deadline may discard it, but may never erase or partially
    // overwrite that incumbent.  These are per-net 0/1 counters so the outer
    // Initial telemetry can prove that production actually exercised the
    // intended control path.
    unsigned long long rich_refinement_attempted = 0;
    unsigned long long rich_refinement_completed = 0;
    unsigned long long rich_refinement_incomplete = 0;
    unsigned long long rich_refinement_fallback = 0;
    unsigned long long rich_refinement_cancelled = 0;
    unsigned long long path_objective_cache_hits = 0;
    unsigned long long path_objective_cache_misses = 0;
    unsigned long long path_objective_cache_entries = 0;
    unsigned long long path_objective_direct_evaluations = 0;
    bool path_objective_cache_bypassed = false;
    bool path_objective_cache_counter_saturated = false;
    unsigned long long contracted_nodes = 0;
    unsigned long long tree_edges = 0;
    unsigned long long candidate_arcs = 0;
    unsigned long long selected_arcs = 0;
    // Fixed-topology planar scaffold domain.  Geometry counts are complete
    // 2D polylines; arc counts are exact-feasible whole-polyline physical
    // layer/via assignments admitted to the DP; selected counts are DP
    // traceback results.  Monotonic and dogleg partition every kind total.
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
    // Evidence-DAG coverage and exact factorization telemetry.  These count
    // real production work; represented_cartesian_assignments is the complete
    // product compressed by the layer-state DAG, never a sampled/top-K set.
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
    // Exact quotient by the only two boundary variables visible to the
    // whole-tree DP.  Every factorized assignment is submitted; only the best
    // objective for each (parent layer, child layer) is replayed through the
    // full physical evaluator.  This is dominance, never top-K truncation.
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
    unsigned long long additive_wire_edges = 0;
    unsigned long long canonical_wire_edges = 0;
    unsigned long long collapsed_wire_multiplicity = 0;
    f3dgr::initial_route::Objective additive_objective;
    f3dgr::initial_route::Objective exact_union_objective;
    // Abstract Pattern -> Initial hand-off.  These counters distinguish
    // merely carrying a label from actually rebuilding and solving a seed
    // topology that contains the complete selected planar polyline.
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
    bool borrowed_scaffold_eligible = false;
    bool borrowed_scaffold_selected = false;
    unsigned long long borrowed_scaffold_target_edges = 0;
    unsigned long long borrowed_scaffold_candidate_pairs = 0;
    unsigned long long borrowed_scaffold_valid_topologies = 0;
    unsigned long long borrowed_scaffold_feasible_candidates = 0;
    unsigned long long borrowed_scaffold_strict_tof_improvements = 0;
    double borrowed_scaffold_native_exact_tof = 0.0;
    std::uint64_t borrowed_scaffold_selected_signature = 0;
};

// Initial workers retain the losing complete route as well as the winner.
// The serial publisher re-prices only the signed global HBT hinge at the
// current occupancy; it never repeats layer assignment or appends a new pair.
struct InitialHbtRouteAlternativeCpu {
    bool available = false;
    vector<pair<int, int>> pairs;
    vector<vector<int>> paths;
    vector<net::HBTEdgeCandidate> hbts;
    WholeNetInitialRouteBuildStatsCpu stats;
};

static inline bool select_initial_hbt_route_alternative_cpu(
    std::size_t old_hbt_count, double used_units, double total_units,
    vector<pair<int, int>>& pairs, vector<vector<int>>& paths,
    vector<net::HBTEdgeCandidate>& hbts,
    WholeNetInitialRouteBuildStatsCpu& stats,
    InitialHbtRouteAlternativeCpu& alternative) {
    if (!alternative.available) return true;
    auto reprice = [&](WholeNetInitialRouteBuildStatsCpu& value,
                       std::size_t count) {
        const double hinge = f3dgr::routingHbtOfficialExcessDelta(
            used_units, total_units,
            static_cast<double>(count) - static_cast<double>(old_hbt_count));
        if (!std::isfinite(hinge)) return false;
        value.additive_objective.hbt_official_excess_delta = hinge;
        value.exact_union_objective.hbt_official_excess_delta = hinge;
        return true;
    };
    if (!reprice(stats, hbts.size()) ||
        !reprice(alternative.stats, alternative.hbts.size()))
        return false;
    if (f3dgr::initial_route::compareObjectives(
            alternative.stats.exact_union_objective,
            stats.exact_union_objective) < 0) {
        pairs.swap(alternative.pairs);
        paths.swap(alternative.paths);
        hbts.swap(alternative.hbts);
        std::swap(stats, alternative.stats);
    }
    stats.borrowed_scaffold_eligible = true;
    stats.borrowed_scaffold_selected = hbts.size() == 2;
    return true;
}

struct WholeNetInitialRouteForecastBuildStatsCpu {
    unsigned long long planar_relations = 0;
    unsigned long long straight_relations = 0;
    unsigned long long diagonal_relations = 0;
    unsigned long long supported_orientations = 0;
    unsigned long long suppressed_orientations = 0;
    unsigned long long supported_layer_legs = 0;
    unsigned long long joint_pair_candidates = 0;
    unsigned long long joint_complete_supports = 0;
    unsigned long long joint_incomplete_supports = 0;
    unsigned long long joint_solver_iterations = 0;
    unsigned long long joint_solver_max_iterations = 0;
    unsigned long long physical_edge_contributions = 0;
    unsigned long long canonical_edges = 0;
    unsigned long long fractional_overlap_edges = 0;
    long double marginal_demand_sum = 0.0L;
    long double canonical_union_demand_sum = 0.0L;
};


struct RsmtLayerCoherenceRankCpu {
    bool feasible = false;
    double official_total_overflow_delta = 0.0;
    double route_resource_cost = std::numeric_limits<double>::infinity();
    double access_resource_cost = 0.0;
    int access_span_increase = 0;
    int terminal_leaf_layer_sum = 0;
    std::size_t stable_index = 0;
};

struct InitialMaterializationAttemptContractCpu {
    int required_tree_edges = 0;
    int completed_tree_edges = 0;
    int unresolved_pin_owners = 0;
    int unresolved_hbt_owners = 0;
    int invalid_access_spans = 0;
    bool emitted_pairs = false;

    bool complete() const;
};

inline bool InitialMaterializationAttemptContractCpu::complete() const {
    return required_tree_edges == completed_tree_edges &&
           unresolved_pin_owners == 0 &&
           unresolved_hbt_owners == 0 &&
           invalid_access_spans == 0 && emitted_pairs;
}

struct ThreeDInitialRouteSlotWorkingSetCpu {
    int skeleton_nets = 0;
    int paired_hbt_scope_nets = 0;
    int ordinary_scope_nets = 0;
    unsigned long long estimated_rsmt_edges = 0;
};

enum class RsmtPhysicalCandidateSourceCpu {
    CompactStraight,
    CompactDogleg,
    StraightRelief,
    MazeFallback,
};

static inline const char *rsmt_physical_candidate_source_name_cpu(
    RsmtPhysicalCandidateSourceCpu source) {
    switch (source) {
    case RsmtPhysicalCandidateSourceCpu::CompactStraight:
        return "compact_straight";
    case RsmtPhysicalCandidateSourceCpu::CompactDogleg:
        return "compact_dogleg";
    case RsmtPhysicalCandidateSourceCpu::StraightRelief:
        return "straight_relief";
    case RsmtPhysicalCandidateSourceCpu::MazeFallback:
        return "maze_fallback";
    }
    return "unknown";
}

struct RsmtPressureScoreBreakdownCpu {
    bool feasible = false;
    double total = 1.0e100;
    double bottleneck_charge = 0.0;
    double background_bottleneck_charge = 0.0;
    double marginal_bottleneck_charge = 0.0;
    double over_target_charge = 0.0;
    double over_edge_charge = 0.0;
    double average_ratio_charge = 0.0;
    double touched_edge_charge = 0.0;
    int touched_edges = 0;
};

struct RsmtPathScoreBreakdownCpu {
    bool feasible = false;
    double total = 1.0e100;
    double pressure_total = 0.0;
    double wire_bottleneck_charge = 0.0;
    double wire_background_bottleneck_charge = 0.0;
    double wire_marginal_bottleneck_charge = 0.0;
    double via_bottleneck_charge = 0.0;
    double via_background_bottleneck_charge = 0.0;
    double via_marginal_bottleneck_charge = 0.0;
    double over_target_charge = 0.0;
    double over_edge_charge = 0.0;
    double average_ratio_charge = 0.0;
    double touched_edge_charge = 0.0;
    double fixed_via_charge = 0.0;
    double fixed_wire_hop_charge = 0.0;
    int wire_segments = 0;
    int wire_hops = 0;
    int same_die_via_layer_span = 0;
};

struct RsmtShadowOverlayScoreBreakdownCpu {
    bool feasible = false;
    double total = 1.0e100;
    double pressure_total = 0.0;
    double bottleneck_charge = 0.0;
    double background_bottleneck_charge = 0.0;
    double marginal_bottleneck_charge = 0.0;
    double over_target_charge = 0.0;
    double over_edge_charge = 0.0;
    double average_ratio_charge = 0.0;
    double touched_edge_charge = 0.0;
    double zero_proxy_charge = 0.0;
    double fixed_via_charge = 0.0;
    double fixed_wire_hop_charge = 0.0;
    int touched_edges = 0;
    int path_count = 0;
    int wire_hops = 0;
    int same_die_via_layer_span = 0;
};

enum class RsmtPhysicalPathModeCpu {
    CompactOnly,
    ReliefFallback
};

static inline const char *rsmt_physical_path_mode_name_cpu(
    RsmtPhysicalPathModeCpu mode) {
    switch (mode) {
    case RsmtPhysicalPathModeCpu::CompactOnly:
        return "compact_only";
    case RsmtPhysicalPathModeCpu::ReliefFallback:
        return "relief_fallback";
    }
    return "unknown";
}

struct RsmtPathEndpointAccessCostCpu {
    bool feasible = true;
    double resource_cost = 0.0;
    int span_increase = 0;
    int terminal_leaf_layer_sum = 0;
};

using RsmtPathEndpointAccessCostFnCpu =
    function<RsmtPathEndpointAccessCostCpu(const vector<int> &)>;

struct RsmtPathEndpointLayerHintsCpu {
    vector<int> start_layers;
    vector<int> end_layers;
    bool start_terminal_leaf = false;
    bool end_terminal_leaf = false;
};

struct RsmtInitialMaterializationCandidateTraceContextCpu {
    int net_id = -1;
    int db_net_id = -1;
    const char *builder = "unknown";
    int edge_id = -1;
    int tree_u = -1;
    int tree_v = -1;
    int seed_layer = -1;
};

// ---- moved source boundary: abstract_route/canonical_route_graph_values.hpp ----

enum class CanonicalRouteGraphEdgeKindCpu : unsigned char {
    Wire = 0,
    Via = 1,
    Hbt = 2,
    PinAccessStub = 3
};

struct CanonicalRouteGraphEdgeCpu {
    int edge_id = -1;
    int net_id = -1;
    int db_net_id = -1;
    int slot = -1;
    int p0 = -1;
    int p1 = -1;
    int l = -1;
    int x0 = 0;
    int y0 = 0;
    int x1 = 0;
    int y1 = 0;
    unsigned char demand_factor = 0;
    CanonicalRouteGraphEdgeKindCpu kind =
        CanonicalRouteGraphEdgeKindCpu::Wire;
    bool active = false;
    bool demand_bearing = true;
    vector<int> gcell_indices;
};

struct CanonicalRouteGraphCpu {
    bool initialized = false;
    bool full_rebuild_required = true;
    bool dirty_all = false;
    int gcell_y = 0;
    long long epoch = 0;
    long long full_rebuilds = 0;
    long long dirty_refreshes = 0;
    long long inactive_edges = 0;
    vector<CanonicalRouteGraphEdgeCpu> edges;
    vector<vector<int>> net_to_edges;
    vector<vector<int>> gcell_to_edges;
    vector<int> reroutable_edge_ids;
    vector<int> dirty_nets;
    vector<unsigned char> dirty_net_mark;
};
struct CanonicalOutputConnectivityDsuCpu {
    unordered_map<int, int> id_of;
    vector<int> parent;
    vector<unsigned char> rank;
    vector<int> node_of;

    int add(int node) {
        if (node < 0 || node >= TOTAL_GRID_SIZE) return -1;
        auto it = id_of.find(node);
        if (it != id_of.end()) return it->second;
        int id = (int)parent.size();
        id_of.emplace(node, id);
        parent.push_back(id);
        rank.push_back(0);
        node_of.push_back(node);
        return id;
    }

    int find_id(int id) {
        if (id < 0 || id >= (int)parent.size()) return -1;
        if (parent[id] == id) return id;
        parent[id] = find_id(parent[id]);
        return parent[id];
    }

    void unite_ids(int a, int b) {
        int ra = find_id(a);
        int rb = find_id(b);
        if (ra < 0 || rb < 0 || ra == rb) return;
        if (rank[ra] < rank[rb]) swap(ra, rb);
        parent[rb] = ra;
        if (rank[ra] == rank[rb]) rank[ra]++;
    }

    void unite_nodes(int a, int b) {
        int ia = add(a);
        int ib = add(b);
        if (ia >= 0 && ib >= 0) unite_ids(ia, ib);
    }

    bool contains(int node) const {
        return id_of.find(node) != id_of.end();
    }
};


// ---- moved source boundary: abstract_route/rsmt_layer_demand_telemetry.hpp ----

struct RsmtPhysicalLayerDemandTelemetryCheckpointCpu {
    unsigned long long wire_units_added = 0;
    unsigned long long detoured_paths = 0;
    unsigned long long straight_relief_considered = 0;
    unsigned long long straight_relief_candidates = 0;
    unsigned long long straight_relief_selected = 0;
    unsigned long long dogleg_relief_selected = 0;
    unsigned long long maze_detoured_paths = 0;
    unsigned long long maze_failed_paths = 0;
    unsigned long long maze_expanded_nodes = 0;
};

// Abstract Pattern candidate values are shared by the abstract-route and
// topology owners; ranking and runtime evaluation remain in model.hpp.
// Abstract Pattern candidate values belong to the Pattern/RRR boundary;
// ranking and runtime evaluation remain owned by model.hpp.
struct AbstractPatternCandidateEval {
    bool valid = false;
    net::HBTEdgeCandidate cand;
    int site_idx = -1;
    int pattern_kind = 0;
    double score = INF;
    double intra_cost = 0.0;
    double hbt_cost = 0.0;
    double congestion_cost = 0.0;
    double route_cost = 0.0;
    double hbt_opportunity_cost = 0.0;
    double hbt_search_hint = 0.0;
    f3dgr::HbtOpportunityTypedDelta hbt_opportunity_breakdown;
    bool hbt_site_feasibility_known = false;
    bool hbt_site_feasible = false;
    double hbt_site_overflow_delta = 0.0;
    double hbt_physical_capacity_delta = 0.0;
    double hbt_global_units_delta = 0.0;
    double hbt_official_excess_delta = 0.0;
    // Legacy alias retained while Abstract Pattern call sites migrate to typed
    // HBT fields.  It has the same value as hbt_physical_capacity_delta.
    double hbt_capacity_delta = 0.0;
    f3dgr::RoutingCandidateDecision routing_decision;
};

}  // namespace graph
#endif  // F3DGR_ABSTRACT_ROUTE_PART_2

#if defined(F3DGR_ABSTRACT_ROUTE_PART_3)
// ---- moved source boundary: abstract_route/initial_planar_scaffold_layer_dag.hpp ----

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

namespace f3dgr {
namespace initial_route_forecast {

// One physically parallel layer for a complete planar leg.  Its effective
// capacity is the harmonic path capacity
//
//   K_l = 1 / sum_{edge r in leg}(1 / C_{l,r}).
//
// Selecting this layer consumes demand_factor units on every edge of the leg.
struct ParallelResource {
    int edge_index = -1;
    double effective_capacity = 0.0;
    double demand_factor = 0.0;
};

struct AllocationEntry {
    int edge_index = -1;
    double probability = 0.0;
    double expected_demand = 0.0;
    double demand_factor = 0.0;
};

struct AllocationResult {
    bool feasible = false;
    std::vector<AllocationEntry> entries;
    long double probability_sum = 0.0L;
    long double expected_demand_sum = 0.0L;
};

// One legal coupling between a layer choice for the first and second leg of
// an L route.  The identifiers refer to ParallelResource::edge_index; in the
// production adapter they are physical routing-layer ids.
struct JointPairSupport {
    int first_edge_index = -1;
    int second_edge_index = -1;
};

struct JointPairAllocationEntry {
    int first_edge_index = -1;
    int second_edge_index = -1;
    double probability = 0.0;
};

struct JointAllocationResult {
    bool feasible = false;
    bool converged = false;
    bool complete_bipartite_support = false;
    std::size_t iterations = 0;
    std::vector<AllocationEntry> first_marginals;
    std::vector<AllocationEntry> second_marginals;
    std::vector<JointPairAllocationEntry> pair_entries;
    long double probability_sum = 0.0L;
    long double quadratic_energy = 0.0L;
    long double optimality_gap = 0.0L;
};

inline long double roundoffTolerance(long double scale) {
    return 128.0L * std::numeric_limits<long double>::epsilon() *
           std::max(1.0L, std::fabs(scale));
}

inline long double ledgerEdgeRoundoffTolerance(long double scale) {
    return 128.0L * std::numeric_limits<double>::epsilon() *
           std::max(1.0L, std::fabs(scale));
}

// Solve the leg-local convex relaxation
//
//   min sum_l p_l^2 * w_l^2 / K_l
//   s.t. sum_l f_l / w_l = probability_mass,
//
// where p_l is fractional route occupancy, f_l = p_l*w_l is expected
// resource demand, w_l is the exact demand factor, and K_l is harmonic path
// capacity.  Therefore
//
//   p_l = probability_mass * (K_l / w_l^2) / sum_k(K_k / w_k^2),
//   f_l = p_l * w_l.
//
// For unit-width nets this reduces to harmonic-capacity-proportional route
// occupancy; for a one-edge leg it further reduces to ordinary
// capacity-proportional occupancy.  One p_l is used along the complete leg, so
// the relaxation never obtains a free mid-leg layer change.
inline AllocationResult allocateCapacityOptimal(
    std::vector<ParallelResource> resources,
    double probability_mass) {
    AllocationResult result;
    if (!std::isfinite(probability_mass) || probability_mass < 0.0)
        return result;
    std::sort(resources.begin(), resources.end(),
              [](const ParallelResource& lhs,
                 const ParallelResource& rhs) {
                  return lhs.edge_index < rhs.edge_index;
              });
    if (resources.empty()) return result;

    long double denominator = 0.0L;
    int previous_edge = -1;
    for (const ParallelResource& resource : resources) {
        if (resource.edge_index < 0 ||
            resource.edge_index == previous_edge ||
            !std::isfinite(resource.effective_capacity) ||
            !std::isfinite(resource.demand_factor) ||
            resource.effective_capacity <= 0.0 ||
            resource.demand_factor <= 0.0)
            return result;
        previous_edge = resource.edge_index;
        const long double capacity = resource.effective_capacity;
        const long double demand_factor = resource.demand_factor;
        denominator += capacity / (demand_factor * demand_factor);
    }
    if (!(denominator > 0.0L) || !std::isfinite(denominator))
        return result;

    result.entries.reserve(resources.size());
    for (const ParallelResource& resource : resources) {
        const long double weight =
            static_cast<long double>(resource.effective_capacity) /
            (static_cast<long double>(resource.demand_factor) *
             static_cast<long double>(resource.demand_factor));
        const long double probability =
            static_cast<long double>(probability_mass) * weight /
            denominator;
        const long double expected_demand =
            probability * resource.demand_factor;
        if (probability < 0.0L || expected_demand < 0.0L ||
            !std::isfinite(probability) ||
            !std::isfinite(expected_demand))
            return AllocationResult{};
        result.entries.push_back(
            {resource.edge_index,
             static_cast<double>(probability),
             static_cast<double>(expected_demand),
             resource.demand_factor});
        result.probability_sum += probability;
        result.expected_demand_sum += expected_demand;
    }
    const long double mass_error = std::fabs(
        result.probability_sum -
        static_cast<long double>(probability_mass));
    if (mass_error > roundoffTolerance(probability_mass) *
                         std::max<std::size_t>(1, resources.size()))
        return AllocationResult{};
    result.feasible = true;
    return result;
}

// Solve the legal-pair relaxation for a diagonal L route.  If x_ij is the
// mass assigned to legal pair (i,j), its two leg marginals are
//
//   r_i = sum_j x_ij,  s_j = sum_i x_ij.
//
// The capacity-weighted energy is
//
//   F(x) = sum_i (q_i^2/K_i) r_i^2
//        + sum_j (q_j^2/K_j) s_j^2,
//
// subject to x >= 0 and sum x = probability_mass.  Keeping the squares on
// marginals is essential: sum_ij (a_i+b_j)x_ij^2 would drop the cross terms
// between legal pairs that share a physical leg.
//
// Complete bipartite support has a closed-form solution: solve the two leg
// marginals independently and couple them by their product distribution.  An
// incomplete support is solved by deterministic pairwise conditional-gradient
// steps.  Each step transfers mass from the largest-gradient active pair to
// the smallest-gradient legal pair and uses the exact quadratic line minimum.
// The reported KKT gap, rather than an empirical iteration score, owns
// convergence.
inline JointAllocationResult allocateJointCapacityOptimal(
    std::vector<ParallelResource> first_resources,
    std::vector<ParallelResource> second_resources,
    std::vector<JointPairSupport> legal_pairs,
    double probability_mass) {
    JointAllocationResult result;
    if (!std::isfinite(probability_mass) || probability_mass < 0.0)
        return result;

    auto resource_order = [](const ParallelResource& lhs,
                             const ParallelResource& rhs) {
        return lhs.edge_index < rhs.edge_index;
    };
    std::sort(first_resources.begin(), first_resources.end(), resource_order);
    std::sort(second_resources.begin(), second_resources.end(), resource_order);
    std::sort(legal_pairs.begin(), legal_pairs.end(),
              [](const JointPairSupport& lhs,
                 const JointPairSupport& rhs) {
                  if (lhs.first_edge_index != rhs.first_edge_index)
                      return lhs.first_edge_index < rhs.first_edge_index;
                  return lhs.second_edge_index < rhs.second_edge_index;
              });
    if (first_resources.empty() || second_resources.empty() ||
        legal_pairs.empty())
        return result;

    auto valid_resources = [](const std::vector<ParallelResource>& resources) {
        int previous_edge = -1;
        for (const ParallelResource& resource : resources) {
            if (resource.edge_index < 0 ||
                resource.edge_index == previous_edge ||
                !std::isfinite(resource.effective_capacity) ||
                !std::isfinite(resource.demand_factor) ||
                resource.effective_capacity <= 0.0 ||
                resource.demand_factor <= 0.0)
                return false;
            previous_edge = resource.edge_index;
        }
        return true;
    };
    if (!valid_resources(first_resources) ||
        !valid_resources(second_resources))
        return result;

    auto resource_index = [](const std::vector<ParallelResource>& resources,
                             int edge_index) -> std::size_t {
        const auto found = std::lower_bound(
            resources.begin(), resources.end(), edge_index,
            [](const ParallelResource& resource, int value) {
                return resource.edge_index < value;
            });
        return found != resources.end() && found->edge_index == edge_index
            ? static_cast<std::size_t>(found - resources.begin())
            : resources.size();
    };

    std::vector<std::pair<std::size_t, std::size_t>> pair_indices;
    pair_indices.reserve(legal_pairs.size());
    JointPairSupport previous_pair;
    bool have_previous_pair = false;
    for (const JointPairSupport& pair : legal_pairs) {
        if (have_previous_pair &&
            pair.first_edge_index == previous_pair.first_edge_index &&
            pair.second_edge_index == previous_pair.second_edge_index)
            return result;
        const std::size_t first = resource_index(
            first_resources, pair.first_edge_index);
        const std::size_t second = resource_index(
            second_resources, pair.second_edge_index);
        if (first == first_resources.size() ||
            second == second_resources.size())
            return result;
        pair_indices.push_back({first, second});
        previous_pair = pair;
        have_previous_pair = true;
    }

    const std::size_t complete_pair_count =
        first_resources.size() >
                std::numeric_limits<std::size_t>::max() /
                    second_resources.size()
            ? std::numeric_limits<std::size_t>::max()
            : first_resources.size() * second_resources.size();
    result.complete_bipartite_support =
        legal_pairs.size() == complete_pair_count;
    if (result.complete_bipartite_support) {
        std::size_t pair = 0;
        for (std::size_t first = 0; first < first_resources.size(); ++first) {
            for (std::size_t second = 0;
                 second < second_resources.size(); ++second, ++pair) {
                if (pair_indices[pair].first != first ||
                    pair_indices[pair].second != second)
                    return JointAllocationResult{};
            }
        }
    }

    std::vector<long double> first_coefficient(first_resources.size());
    std::vector<long double> second_coefficient(second_resources.size());
    long double coefficient_scale = 0.0L;
    auto fill_coefficients = [&](const std::vector<ParallelResource>& resources,
                                 std::vector<long double>& coefficients) {
        for (std::size_t i = 0; i < resources.size(); ++i) {
            const long double demand = resources[i].demand_factor;
            coefficients[i] = demand * demand /
                static_cast<long double>(resources[i].effective_capacity);
            if (!(coefficients[i] > 0.0L) ||
                !std::isfinite(coefficients[i]))
                return false;
            coefficient_scale = std::max(coefficient_scale, coefficients[i]);
        }
        return true;
    };
    if (!fill_coefficients(first_resources, first_coefficient) ||
        !fill_coefficients(second_resources, second_coefficient) ||
        !(coefficient_scale > 0.0L) || !std::isfinite(coefficient_scale))
        return result;
    for (long double& coefficient : first_coefficient)
        coefficient /= coefficient_scale;
    for (long double& coefficient : second_coefficient)
        coefficient /= coefficient_scale;

    const long double mass = probability_mass;
    std::vector<long double> pair_mass(legal_pairs.size(), 0.0L);
    std::vector<long double> first_marginal(first_resources.size(), 0.0L);
    std::vector<long double> second_marginal(second_resources.size(), 0.0L);

    if (mass == 0.0L) {
        result.converged = true;
    } else if (result.complete_bipartite_support) {
        long double first_denominator = 0.0L;
        long double second_denominator = 0.0L;
        for (long double coefficient : first_coefficient)
            first_denominator += 1.0L / coefficient;
        for (long double coefficient : second_coefficient)
            second_denominator += 1.0L / coefficient;
        if (!(first_denominator > 0.0L) ||
            !(second_denominator > 0.0L) ||
            !std::isfinite(first_denominator) ||
            !std::isfinite(second_denominator))
            return JointAllocationResult{};
        for (std::size_t i = 0; i < first_marginal.size(); ++i)
            first_marginal[i] = mass /
                (first_coefficient[i] * first_denominator);
        for (std::size_t j = 0; j < second_marginal.size(); ++j)
            second_marginal[j] = mass /
                (second_coefficient[j] * second_denominator);
        for (std::size_t pair = 0; pair < pair_mass.size(); ++pair) {
            const auto indices = pair_indices[pair];
            pair_mass[pair] =
                first_marginal[indices.first] *
                second_marginal[indices.second] / mass;
        }
        result.converged = true;
    } else {
        // The stable lexicographically first legal pair is the deterministic
        // feasible starting vertex.
        pair_mass.front() = mass;
        constexpr std::size_t kMaximumIterations = 65536;
        // Marginals are published as double.  A normalized KKT gap below the
        // square root of double epsilon bounds the convex primal error below
        // the precision at which this forecast can influence the downstream
        // double-valued objective, without pretending that long-double
        // arithmetic makes the stored result more accurate.
        const long double numerical_gap_factor =
            std::sqrt(std::numeric_limits<double>::epsilon());
        for (std::size_t iteration = 0;
             iteration < kMaximumIterations; ++iteration) {
            std::fill(first_marginal.begin(), first_marginal.end(), 0.0L);
            std::fill(second_marginal.begin(), second_marginal.end(), 0.0L);
            for (std::size_t pair = 0; pair < pair_mass.size(); ++pair) {
                first_marginal[pair_indices[pair].first] += pair_mass[pair];
                second_marginal[pair_indices[pair].second] += pair_mass[pair];
            }

            std::vector<long double> gradient(pair_mass.size(), 0.0L);
            std::size_t enter = 0;
            std::size_t leave = pair_mass.size();
            for (std::size_t pair = 0; pair < pair_mass.size(); ++pair) {
                const auto indices = pair_indices[pair];
                gradient[pair] = 2.0L * (
                    first_coefficient[indices.first] *
                        first_marginal[indices.first] +
                    second_coefficient[indices.second] *
                        second_marginal[indices.second]);
                if (!std::isfinite(gradient[pair]))
                    return JointAllocationResult{};
                if (gradient[pair] < gradient[enter]) enter = pair;
                if (pair_mass[pair] > 0.0L &&
                    (leave == pair_mass.size() ||
                     gradient[pair] > gradient[leave]))
                    leave = pair;
            }
            if (leave == pair_mass.size())
                return JointAllocationResult{};
            result.iterations = iteration + 1;
            result.optimality_gap =
                std::max(0.0L, gradient[leave] - gradient[enter]);
            const long double gradient_scale = std::max(
                1.0L, std::max(std::fabs(gradient[leave]),
                               std::fabs(gradient[enter])));
            if (result.optimality_gap <=
                numerical_gap_factor * gradient_scale) {
                result.converged = true;
                break;
            }

            const auto enter_indices = pair_indices[enter];
            const auto leave_indices = pair_indices[leave];
            long double curvature = 0.0L;
            if (enter_indices.first != leave_indices.first)
                curvature += first_coefficient[enter_indices.first] +
                    first_coefficient[leave_indices.first];
            if (enter_indices.second != leave_indices.second)
                curvature += second_coefficient[enter_indices.second] +
                    second_coefficient[leave_indices.second];
            if (!(curvature > 0.0L) || !std::isfinite(curvature))
                return JointAllocationResult{};
            long double transfer =
                result.optimality_gap / (2.0L * curvature);
            transfer = std::min(pair_mass[leave],
                                std::max(0.0L, transfer));
            if (!(transfer > 0.0L))
                return JointAllocationResult{};
            pair_mass[enter] += transfer;
            pair_mass[leave] -= transfer;
            if (pair_mass[leave] <= roundoffTolerance(mass)) {
                pair_mass[enter] += pair_mass[leave];
                pair_mass[leave] = 0.0L;
            }
        }
        if (!result.converged) return result;

        // Recompute projections after the final transfer/KKT check.
        std::fill(first_marginal.begin(), first_marginal.end(), 0.0L);
        std::fill(second_marginal.begin(), second_marginal.end(), 0.0L);
        for (std::size_t pair = 0; pair < pair_mass.size(); ++pair) {
            first_marginal[pair_indices[pair].first] += pair_mass[pair];
            second_marginal[pair_indices[pair].second] += pair_mass[pair];
        }
    }

    auto append_marginals = [](const std::vector<ParallelResource>& resources,
                               const std::vector<long double>& marginals,
                               std::vector<AllocationEntry>& output) {
        output.reserve(resources.size());
        for (std::size_t i = 0; i < resources.size(); ++i) {
            const long double expected_demand =
                marginals[i] * resources[i].demand_factor;
            if (marginals[i] < 0.0L || !std::isfinite(marginals[i]) ||
                expected_demand < 0.0L || !std::isfinite(expected_demand))
                return false;
            output.push_back({resources[i].edge_index,
                              static_cast<double>(marginals[i]),
                              static_cast<double>(expected_demand),
                              resources[i].demand_factor});
        }
        return true;
    };
    if (!append_marginals(first_resources, first_marginal,
                          result.first_marginals) ||
        !append_marginals(second_resources, second_marginal,
                          result.second_marginals))
        return JointAllocationResult{};

    result.pair_entries.reserve(legal_pairs.size());
    for (std::size_t pair = 0; pair < legal_pairs.size(); ++pair) {
        if (pair_mass[pair] < 0.0L || !std::isfinite(pair_mass[pair]))
            return JointAllocationResult{};
        result.pair_entries.push_back(
            {legal_pairs[pair].first_edge_index,
             legal_pairs[pair].second_edge_index,
             static_cast<double>(pair_mass[pair])});
        result.probability_sum += pair_mass[pair];
    }
    for (std::size_t i = 0; i < first_marginal.size(); ++i)
        result.quadratic_energy += coefficient_scale *
            first_coefficient[i] * first_marginal[i] * first_marginal[i];
    for (std::size_t j = 0; j < second_marginal.size(); ++j)
        result.quadratic_energy += coefficient_scale *
            second_coefficient[j] * second_marginal[j] * second_marginal[j];
    const long double mass_error = std::fabs(result.probability_sum - mass);
    if (mass_error > roundoffTolerance(mass) *
                         std::max<std::size_t>(1, legal_pairs.size()) ||
        !std::isfinite(result.quadratic_energy))
        return JointAllocationResult{};
    result.feasible = result.converged;
    return result;
}

struct EdgeContribution {
    int edge_index = -1;
    double fractional_occupancy = 0.0;
    double demand_factor = 0.0;
};

struct SparseForecast {
    bool feasible = false;
    std::vector<std::pair<int, double>> edge_demand;
    long double marginal_demand_sum = 0.0L;
    long double union_demand_sum = 0.0L;
    std::size_t fractional_overlap_edges = 0;
};

// Official replay charges a physical edge at most once per net.  Introduce a
// whole-net fractional union variable z_e constrained by
//
//   z_e >= y_{a,e}
//
// for every logical relation a.  Any monotone resource objective chooses the
// minimum feasible z_e = max_a y_{a,e}.  This exactly reduces to Boolean OR for
// deterministic 0/1 routes, does not assume sibling independence, and never
// double-charges a net.  It is a planar fractional canonical-union relaxation,
// not the literal expectation of a joint whole-tree route distribution.
inline SparseForecast canonicalMaxUnion(
    std::vector<EdgeContribution> contributions) {
    SparseForecast result;
    std::sort(contributions.begin(), contributions.end(),
              [](const EdgeContribution& lhs,
                 const EdgeContribution& rhs) {
                  if (lhs.edge_index != rhs.edge_index)
                      return lhs.edge_index < rhs.edge_index;
                  if (lhs.demand_factor != rhs.demand_factor)
                      return lhs.demand_factor < rhs.demand_factor;
                  return lhs.fractional_occupancy <
                         rhs.fractional_occupancy;
              });
    std::size_t begin = 0;
    while (begin < contributions.size()) {
        const int edge_index = contributions[begin].edge_index;
        const double demand_factor = contributions[begin].demand_factor;
        if (edge_index < 0 || !std::isfinite(demand_factor) ||
            demand_factor <= 0.0)
            return result;
        long double maximum_occupancy = 0.0L;
        long double marginal_demand = 0.0L;
        std::size_t end = begin;
        for (; end < contributions.size() &&
               contributions[end].edge_index == edge_index; ++end) {
            const EdgeContribution& contribution = contributions[end];
            if (!std::isfinite(contribution.fractional_occupancy) ||
                contribution.fractional_occupancy < 0.0 ||
                contribution.fractional_occupancy >
                    1.0 + static_cast<double>(roundoffTolerance(1.0L)) ||
                !std::isfinite(contribution.demand_factor) ||
                std::fabs(static_cast<long double>(
                              contribution.demand_factor) - demand_factor) >
                    roundoffTolerance(demand_factor))
                return SparseForecast{};
            maximum_occupancy = std::max(
                maximum_occupancy,
                static_cast<long double>(
                    contribution.fractional_occupancy));
            marginal_demand +=
                static_cast<long double>(
                    contribution.fractional_occupancy) * demand_factor;
        }
        result.marginal_demand_sum += marginal_demand;
        const long double union_demand =
            maximum_occupancy * demand_factor;
        if (marginal_demand > union_demand +
                                  roundoffTolerance(marginal_demand))
            result.fractional_overlap_edges++;
        if (union_demand > roundoffTolerance(demand_factor)) {
            result.edge_demand.push_back(
                {edge_index, static_cast<double>(union_demand)});
            result.union_demand_sum += union_demand;
        }
        begin = end;
    }
    result.feasible = true;
    return result;
}

// Audit an exhausted ledger with two independent conservation checks.  Each
// edge is scaled only by the demand ever added to that edge; using the global
// entry count times the global demand scale would admit an O(N^2 epsilon)
// residual.  The scalar ledger must also conserve the total amount added and
// removed, even when every individual edge happens to be within roundoff.
inline bool ledgerResidualsWithinRoundoff(
    const std::vector<double>& edge_residual,
    const std::vector<double>& edge_added,
    long double total_added,
    long double total_removed) {
    if (edge_residual.size() != edge_added.size() ||
        !std::isfinite(total_added) || !std::isfinite(total_removed) ||
        total_added < 0.0L || total_removed < 0.0L)
        return false;
    for (std::size_t edge = 0; edge < edge_residual.size(); ++edge) {
        if (!std::isfinite(edge_residual[edge]) ||
            !std::isfinite(edge_added[edge]) || edge_added[edge] < 0.0L ||
            std::fabs(edge_residual[edge]) >
                ledgerEdgeRoundoffTolerance(edge_added[edge]))
            return false;
    }
    const long double total_scale = std::max(
        std::fabs(total_added), std::fabs(total_removed));
    const long double total_delta = total_added - total_removed;
    return std::isfinite(total_delta) &&
           std::fabs(total_delta) <= roundoffTolerance(total_scale);
}

// Separate expected-demand ledger.  It never mutates committed route demand;
// a caller removes one net atomically before scoring and exact-committing it.
class Ledger {
  public:
    Ledger() = default;
    Ledger(std::size_t edge_count, std::size_t net_count) {
        reset(edge_count, net_count);
    }

    void reset(std::size_t edge_count, std::size_t net_count) {
        if (edge_count == 0) {
            std::vector<double>().swap(demand_);
            std::vector<double>().swap(edge_added_);
        } else {
            demand_.assign(edge_count, 0.0);
            edge_added_.assign(edge_count, 0.0);
        }
        if (net_count == 0)
            std::vector<NetRecord>().swap(net_record_);
        else
            net_record_.assign(net_count, NetRecord{});
        active_nets_ = 0;
        entries_added_ = 0;
        total_added_ = 0.0L;
        total_removed_ = 0.0L;
    }

    bool addNet(int net_id, const SparseForecast& forecast) {
        if (net_id < 0 ||
            static_cast<std::size_t>(net_id) >= net_record_.size() ||
            net_record_[net_id].active)
            return false;

        ForecastSummary summary;
        if (!summarize(forecast, summary) ||
            summary.entry_count >
                std::numeric_limits<std::size_t>::max() - entries_added_ ||
            active_nets_ == std::numeric_limits<std::size_t>::max())
            return false;
        const long double next_total_added = total_added_ + summary.total;
        if (!std::isfinite(next_total_added)) return false;
        for (const auto& entry : forecast.edge_demand) {
            const double amount = entry.second;
            if (!std::isfinite(demand_[entry.first] + amount) ||
                !std::isfinite(edge_added_[entry.first] + amount))
                return false;
        }

        for (const auto& entry : forecast.edge_demand) {
            demand_[entry.first] += entry.second;
            edge_added_[entry.first] += entry.second;
        }
        total_added_ = next_total_added;
        entries_added_ += summary.entry_count;
        net_record_[net_id] = {
            true, summary.digest, summary.total, summary.entry_count};
        active_nets_++;
        return true;
    }

    bool removeNet(int net_id, const SparseForecast& forecast) {
        if (net_id < 0 ||
            static_cast<std::size_t>(net_id) >= net_record_.size() ||
            !net_record_[net_id].active)
            return false;

        // Complete validation precedes every mutation.  In particular, a
        // caller cannot remove a different net's forecast, a modified copy,
        // or a non-canonical (unsorted/duplicate) sparse representation.
        ForecastSummary summary;
        if (!summarize(forecast, summary)) return false;
        const NetRecord& record = net_record_[net_id];
        if (summary.digest != record.digest ||
            summary.total != record.total ||
            summary.entry_count != record.entry_count)
            return false;
        const long double next_total_removed =
            total_removed_ + record.total;
        if (!std::isfinite(next_total_removed)) return false;
        for (const auto& entry : forecast.edge_demand) {
            const double after =
                demand_[entry.first] - entry.second;
            const long double scale = std::max(
                static_cast<long double>(edge_added_[entry.first]),
                std::max(
                    std::fabs(static_cast<long double>(
                        demand_[entry.first])),
                    std::fabs(static_cast<long double>(entry.second))));
            if (!std::isfinite(after) ||
                static_cast<long double>(after) <
                    -ledgerEdgeRoundoffTolerance(scale))
                return false;
        }

        for (const auto& entry : forecast.edge_demand) {
            demand_[entry.first] -= entry.second;
        }
        total_removed_ = next_total_removed;
        net_record_[net_id] = NetRecord{};
        active_nets_--;
        return true;
    }

    double demand(int edge_index) const {
        if (edge_index < 0 ||
            static_cast<std::size_t>(edge_index) >= demand_.size())
            return 0.0;
        return std::max(0.0, demand_[edge_index]);
    }

    bool active(int net_id) const {
        return net_id >= 0 &&
               static_cast<std::size_t>(net_id) < net_record_.size() &&
               net_record_[net_id].active;
    }

    std::size_t activeNets() const { return active_nets_; }
    std::size_t entriesAdded() const { return entries_added_; }
    long double totalAdded() const { return total_added_; }
    long double totalRemoved() const { return total_removed_; }

    long double residualL1() const {
        long double residual = 0.0L;
        for (double value : demand_) residual += std::fabs(value);
        return residual;
    }

    bool emptyWithinRoundoff() const {
        return active_nets_ == 0 &&
               ledgerResidualsWithinRoundoff(
                   demand_, edge_added_, total_added_, total_removed_);
    }

    bool clearRemovedRoundoff() {
        if (!emptyWithinRoundoff()) return false;
        std::fill(demand_.begin(), demand_.end(), 0.0);
        return true;
    }

  private:
    struct ForecastSummary {
        std::uint64_t digest = 0;
        long double total = 0.0L;
        std::size_t entry_count = 0;
    };

    struct NetRecord {
        bool active = false;
        std::uint64_t digest = 0;
        long double total = 0.0L;
        std::size_t entry_count = 0;
    };

    static std::uint64_t appendDigestWord(std::uint64_t digest,
                                          std::uint64_t word) {
        // FNV-1a over an explicitly little-endian word representation.  This
        // is independent of host byte order and of implementation-defined
        // std::hash behavior.
        for (int byte = 0; byte < 8; ++byte) {
            digest ^= word & 0xffU;
            digest *= 1099511628211ULL;
            word >>= 8;
        }
        return digest;
    }

    bool summarize(const SparseForecast& forecast,
                   ForecastSummary& summary) const {
        summary = ForecastSummary{};
        if (!forecast.feasible) return false;
        std::uint64_t digest = 14695981039346656037ULL;
        long double total = 0.0L;
        int previous_edge = -1;
        for (const auto& entry : forecast.edge_demand) {
            if (entry.first < 0 ||
                static_cast<std::size_t>(entry.first) >= demand_.size() ||
                entry.first <= previous_edge ||
                !std::isfinite(entry.second) || entry.second <= 0.0)
                return false;
            previous_edge = entry.first;
            const long double next_total = total + entry.second;
            if (!std::isfinite(next_total)) return false;
            total = next_total;

            std::uint64_t demand_bits = 0;
            static_assert(sizeof(demand_bits) == sizeof(entry.second),
                          "double digest requires a 64-bit representation");
            std::memcpy(&demand_bits, &entry.second, sizeof(demand_bits));
            digest = appendDigestWord(
                digest, static_cast<std::uint64_t>(entry.first));
            digest = appendDigestWord(digest, demand_bits);
        }
        digest = appendDigestWord(
            digest,
            static_cast<std::uint64_t>(forecast.edge_demand.size()));
        summary.digest = digest;
        summary.total = total;
        summary.entry_count = forecast.edge_demand.size();
        return true;
    }

    std::vector<double> demand_;
    std::vector<double> edge_added_;
    std::vector<NetRecord> net_record_;
    std::size_t active_nets_ = 0;
    std::size_t entries_added_ = 0;
    long double total_added_ = 0.0L;
    long double total_removed_ = 0.0L;
};

}  // namespace initial_route_forecast
}  // namespace f3dgr
#endif  // F3DGR_ABSTRACT_ROUTE_PART_3

#if defined(F3DGR_ABSTRACT_ROUTE_PART_4)
// ---- moved source boundary: abstract_route/initial_route_forecast.hpp ----

#include <algorithm>
#include <cmath>
#include <set>
#include <vector>

namespace f3dgr {
namespace route_interval {

struct Interval {
    int lo = 0;
    int hi = 0;
};

inline std::vector<Interval> canonicalUnion(std::vector<Interval> intervals,
                                            bool merge_adjacent) {
    intervals.erase(
        std::remove_if(intervals.begin(), intervals.end(),
                       [](const Interval& interval) {
                           return interval.hi <= interval.lo;
                       }),
        intervals.end());
    std::sort(intervals.begin(), intervals.end(),
              [](const Interval& lhs, const Interval& rhs) {
                  if (lhs.lo != rhs.lo) return lhs.lo < rhs.lo;
                  return lhs.hi < rhs.hi;
              });
    std::vector<Interval> result;
    for (const Interval& interval : intervals) {
        if (result.empty() || interval.lo > result.back().hi ||
            (!merge_adjacent && interval.lo == result.back().hi)) {
            result.push_back(interval);
            continue;
        }
        result.back().hi = std::max(result.back().hi, interval.hi);
    }
    return result;
}

// One contribution to a physical wire line.  `reroutable=false` represents
// fixed geometry such as db::net::extra_routes.  Contributions belonging to
// one serialized physical net are max-unioned, including contributions with
// different NDR demand factors; they are never partitioned by factor and
// summed afterward.
struct DemandInterval {
    int lo = 0;
    int hi = 0;
    double demand = 0.0;
    bool reroutable = false;
};

struct DemandSpan {
    int lo = 0;
    int hi = 0;
    double demand = 0.0;
    // Demand that disappears if every reroutable contribution of this
    // physical net is removed while its fixed geometry remains.
    double reroutable_demand = 0.0;
};

struct DemandUnionResult {
    bool valid = false;
    std::vector<DemandSpan> spans;
};

inline DemandUnionResult canonicalMaxDemandUnion(
    const std::vector<DemandInterval>& intervals) {
    struct Event {
        int pos = 0;
        double demand = 0.0;
        bool reroutable = false;
        bool add = false;
    };

    DemandUnionResult result;
    if (intervals.size() == 1) {
        const auto& interval = intervals.front();
        if (interval.hi <= interval.lo || !std::isfinite(interval.demand)
            || interval.demand <= 0.0)
            return result;
        result.spans.push_back({interval.lo, interval.hi, interval.demand,
                               interval.reroutable ? interval.demand : 0.0});
        result.valid = true;
        return result;
    }
    std::vector<Event> events;
    events.reserve(intervals.size() * 2);
    for (const DemandInterval& interval : intervals) {
        if (interval.hi <= interval.lo || !std::isfinite(interval.demand)
            || interval.demand <= 0.0) {
            return result;
        }
        events.push_back(
            {interval.lo, interval.demand, interval.reroutable, true});
        events.push_back(
            {interval.hi, interval.demand, interval.reroutable, false});
    }
    std::sort(events.begin(), events.end(), [](const Event& lhs,
                                                const Event& rhs) {
        if (lhs.pos != rhs.pos) return lhs.pos < rhs.pos;
        if (lhs.add != rhs.add) return lhs.add < rhs.add;
        if (lhs.reroutable != rhs.reroutable)
            return lhs.reroutable < rhs.reroutable;
        return lhs.demand < rhs.demand;
    });

    std::multiset<double> fixed;
    std::multiset<double> reroutable;
    auto eraseOne = [](std::multiset<double>& active, double demand) {
        const auto found = active.find(demand);
        if (found == active.end()) return false;
        active.erase(found);
        return true;
    };
    auto appendSpan = [&result](int lo,
                                int hi,
                                double demand,
                                double reroutable_demand) {
        if (hi <= lo || demand <= 0.0) return;
        if (!result.spans.empty()
            && result.spans.back().hi == lo
            && result.spans.back().demand == demand
            && result.spans.back().reroutable_demand
                   == reroutable_demand) {
            result.spans.back().hi = hi;
            return;
        }
        result.spans.push_back({lo, hi, demand, reroutable_demand});
    };

    std::size_t event_index = 0;
    while (event_index < events.size()) {
        const int pos = events[event_index].pos;
        while (event_index < events.size()
               && events[event_index].pos == pos) {
            const Event& event = events[event_index];
            std::multiset<double>& active
                = event.reroutable ? reroutable : fixed;
            if (event.add) {
                active.insert(event.demand);
            } else if (!eraseOne(active, event.demand)) {
                return result;
            }
            ++event_index;
        }
        if (event_index >= events.size()) break;
        const int next_pos = events[event_index].pos;
        const double fixed_max = fixed.empty() ? 0.0 : *fixed.rbegin();
        const double reroutable_max
            = reroutable.empty() ? 0.0 : *reroutable.rbegin();
        const double demand = std::max(fixed_max, reroutable_max);
        const double releasable
            = std::max(0.0, reroutable_max - fixed_max);
        appendSpan(pos, next_pos, demand, releasable);
    }
    if (!fixed.empty() || !reroutable.empty()) return result;
    result.valid = true;
    return result;
}

}  // namespace route_interval
}  // namespace f3dgr

// Stable key used by the graph-side wirelength interval merger. The merger
// remains in its runtime owner; this declaration only owns the value layout.
namespace graph {
struct RoutePairWirelengthIntervalKeyCpu {
    int l = -1;
    int orient = 0;  // 0: x interval at fixed y, 1: y interval at fixed x
    int fixed = 0;

    bool operator<(const RoutePairWirelengthIntervalKeyCpu &other) const {
        return std::tie(l, orient, fixed) <
               std::tie(other.l, other.orient, other.fixed);
    }
};
}  // namespace graph
#endif  // F3DGR_ABSTRACT_ROUTE_PART_4

#if defined(F3DGR_ABSTRACT_ROUTE_PART_5)
// Initial abstract-path topology overlay, followed by its endpoint frontier.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr {
namespace initial_topology_overlay {

using StableId = std::uint64_t;

struct Point {
    int x = 0;
    int y = 0;
};

inline bool operator==(const Point& lhs, const Point& rhs) {
    return lhs.x == rhs.x && lhs.y == rhs.y;
}

inline bool operator!=(const Point& lhs, const Point& rhs) {
    return !(lhs == rhs);
}

inline bool operator<(const Point& lhs, const Point& rhs) {
    return std::tie(lhs.x, lhs.y) < std::tie(rhs.x, rhs.y);
}

struct Node {
    StableId stable_id = 0;
    int die = -1;
    int x = 0;
    int y = 0;
    bool hard_anchor = false;
    // Original nodes retain their own id as provenance.  A subdivision or
    // projection node created by the overlay has no source id.
    std::optional<StableId> source_stable_id;
};

enum class EdgeKind : unsigned char {
    Preserved = 0,
    Polyline,
    Connector,
};

struct Edge {
    StableId stable_id = 0;
    StableId first = 0;
    StableId second = 0;
    bool fixed_hbt = false;
    EdgeKind kind = EdgeKind::Preserved;
    // A preserved edge names its source edge.  A connector names the retained
    // old-chain node that owns the single reattachment.  Polyline edges have
    // no source id because they may span several removed source edges.
    std::optional<StableId> source_stable_id;
};

// Reorient metadata whose two values belong to an edge's endpoints.  The
// overlay canonicalizes edge endpoints by stable id for deterministic output;
// callers converting a preserved edge must therefore canonicalize endpoint
// payloads (for example fixed-HBT layers) at the same time.  Fail closed when
// the output endpoints are not the same unordered pair as the source.
template <typename Payload>
inline bool reorientEndpointPayload(StableId source_first,
                                    StableId source_second,
                                    StableId output_first,
                                    StableId output_second,
                                    Payload& payload_at_first,
                                    Payload& payload_at_second) {
    if (source_first == output_first && source_second == output_second)
        return true;
    if (source_first == output_second && source_second == output_first) {
        std::swap(payload_at_first, payload_at_second);
        return true;
    }
    return false;
}

struct Tree {
    std::vector<Node> nodes;
    std::vector<Edge> edges;
};

enum class Failure : unsigned char {
    None = 0,
    EmptyTree,
    DuplicateNodeStableId,
    DuplicateEdgeStableId,
    DuplicateNodeCoordinate,
    MissingEdgeEndpoint,
    SelfLoop,
    InputCyclic,
    InputDisconnected,
    InputDisconnectedCyclic,
    InvalidEndpoint,
    EndpointAmbiguous,
    InvalidPolyline,
    PolylineSelfIntersection,
    ChainContainsFixedHbt,
    ChainCrossesDie,
    PolylineTouchesOffChainNode,
    StableIdExhausted,
    OutputInvalid,
};

struct BuildStats {
    std::size_t input_nodes = 0;
    std::size_t input_edges = 0;
    std::size_t old_chain_nodes = 0;
    std::size_t old_chain_edges = 0;
    std::size_t removed_degree_two_nodes = 0;
    std::size_t retained_chain_nodes = 0;
    std::size_t polyline_segments = 0;
    std::size_t embedded_polyline_edges = 0;
    std::size_t connector_edges = 0;
};

struct BuildResult {
    bool feasible = false;
    Failure failure = Failure::None;
    Tree tree;
    BuildStats stats;
    std::vector<StableId> removed_node_ids;
};

inline bool operator==(const Node& lhs, const Node& rhs) {
    return std::tie(lhs.stable_id, lhs.die, lhs.x, lhs.y,
                    lhs.hard_anchor, lhs.source_stable_id) ==
           std::tie(rhs.stable_id, rhs.die, rhs.x, rhs.y,
                    rhs.hard_anchor, rhs.source_stable_id);
}

inline bool operator==(const Edge& lhs, const Edge& rhs) {
    return std::tie(lhs.stable_id, lhs.first, lhs.second, lhs.fixed_hbt,
                    lhs.kind, lhs.source_stable_id) ==
           std::tie(rhs.stable_id, rhs.first, rhs.second, rhs.fixed_hbt,
                    rhs.kind, rhs.source_stable_id);
}

inline bool operator==(const Tree& lhs, const Tree& rhs) {
    return lhs.nodes == rhs.nodes && lhs.edges == rhs.edges;
}

inline bool operator==(const BuildStats& lhs, const BuildStats& rhs) {
    return std::tie(lhs.input_nodes, lhs.input_edges,
                    lhs.old_chain_nodes, lhs.old_chain_edges,
                    lhs.removed_degree_two_nodes,
                    lhs.retained_chain_nodes, lhs.polyline_segments,
                    lhs.embedded_polyline_edges, lhs.connector_edges) ==
           std::tie(rhs.input_nodes, rhs.input_edges,
                    rhs.old_chain_nodes, rhs.old_chain_edges,
                    rhs.removed_degree_two_nodes,
                    rhs.retained_chain_nodes, rhs.polyline_segments,
                    rhs.embedded_polyline_edges, rhs.connector_edges);
}

inline bool operator==(const BuildResult& lhs, const BuildResult& rhs) {
    return lhs.feasible == rhs.feasible && lhs.failure == rhs.failure &&
           lhs.tree == rhs.tree && lhs.stats == rhs.stats &&
           lhs.removed_node_ids == rhs.removed_node_ids;
}

namespace detail {

class Dsu {
  public:
    explicit Dsu(std::size_t size) : parent_(size), rank_(size, 0) {
        std::iota(parent_.begin(), parent_.end(), std::size_t{0});
    }

    std::size_t find(std::size_t value) {
        if (parent_[value] != value) parent_[value] = find(parent_[value]);
        return parent_[value];
    }

    bool unite(std::size_t lhs, std::size_t rhs) {
        lhs = find(lhs);
        rhs = find(rhs);
        if (lhs == rhs) return false;
        if (rank_[lhs] < rank_[rhs]) std::swap(lhs, rhs);
        parent_[rhs] = lhs;
        if (rank_[lhs] == rank_[rhs]) ++rank_[lhs];
        return true;
    }

  private:
    std::vector<std::size_t> parent_;
    std::vector<unsigned char> rank_;
};

class StableIdAllocator {
  public:
    explicit StableIdAllocator(std::set<StableId> reserved)
        : reserved_(std::move(reserved)) {}

    std::optional<StableId> allocate() {
        while (reserved_.count(next_) != 0) {
            if (next_ == std::numeric_limits<StableId>::max())
                return std::nullopt;
            ++next_;
        }
        const StableId result = next_;
        reserved_.insert(result);
        if (next_ != std::numeric_limits<StableId>::max()) ++next_;
        return result;
    }

  private:
    std::set<StableId> reserved_;
    StableId next_ = 0;
};

struct Segment {
    Point first;
    Point second;

    bool horizontal() const { return first.y == second.y; }
    bool vertical() const { return first.x == second.x; }
};

enum class IntersectionKind : unsigned char {
    None = 0,
    Point,
    Overlap,
};

struct Intersection {
    IntersectionKind kind = IntersectionKind::None;
    Point point;
};

inline int lo(int a, int b) { return std::min(a, b); }
inline int hi(int a, int b) { return std::max(a, b); }

inline bool pointOnSegment(const Point& point, const Segment& segment) {
    if (segment.horizontal()) {
        return point.y == segment.first.y &&
               point.x >= lo(segment.first.x, segment.second.x) &&
               point.x <= hi(segment.first.x, segment.second.x);
    }
    if (segment.vertical()) {
        return point.x == segment.first.x &&
               point.y >= lo(segment.first.y, segment.second.y) &&
               point.y <= hi(segment.first.y, segment.second.y);
    }
    return false;
}

inline Intersection intersect(const Segment& lhs, const Segment& rhs) {
    if (lhs.horizontal() && rhs.horizontal()) {
        if (lhs.first.y != rhs.first.y) return {};
        const int begin = std::max(lo(lhs.first.x, lhs.second.x),
                                   lo(rhs.first.x, rhs.second.x));
        const int end = std::min(hi(lhs.first.x, lhs.second.x),
                                 hi(rhs.first.x, rhs.second.x));
        if (begin > end) return {};
        if (begin == end)
            return {IntersectionKind::Point, {begin, lhs.first.y}};
        return {IntersectionKind::Overlap, {}};
    }
    if (lhs.vertical() && rhs.vertical()) {
        if (lhs.first.x != rhs.first.x) return {};
        const int begin = std::max(lo(lhs.first.y, lhs.second.y),
                                   lo(rhs.first.y, rhs.second.y));
        const int end = std::min(hi(lhs.first.y, lhs.second.y),
                                 hi(rhs.first.y, rhs.second.y));
        if (begin > end) return {};
        if (begin == end)
            return {IntersectionKind::Point, {lhs.first.x, begin}};
        return {IntersectionKind::Overlap, {}};
    }

    const Segment& horizontal = lhs.horizontal() ? lhs : rhs;
    const Segment& vertical = lhs.horizontal() ? rhs : lhs;
    const Point crossing{vertical.first.x, horizontal.first.y};
    return pointOnSegment(crossing, horizontal) &&
                   pointOnSegment(crossing, vertical)
               ? Intersection{IntersectionKind::Point, crossing}
               : Intersection{};
}

inline bool buildPolylineSegments(const std::vector<Point>& polyline,
                                  std::vector<Segment>& segments,
                                  Failure& failure) {
    segments.clear();
    failure = Failure::None;
    if (polyline.size() < 2 || polyline.front() == polyline.back()) {
        failure = Failure::InvalidPolyline;
        return false;
    }
    segments.reserve(polyline.size() - 1);
    for (std::size_t index = 0; index + 1 < polyline.size(); ++index) {
        const Point first = polyline[index];
        const Point second = polyline[index + 1];
        if (first == second ||
            (first.x != second.x && first.y != second.y)) {
            failure = Failure::InvalidPolyline;
            return false;
        }
        segments.push_back({first, second});
    }

    for (std::size_t lhs = 0; lhs < segments.size(); ++lhs) {
        for (std::size_t rhs = lhs + 1; rhs < segments.size(); ++rhs) {
            const Intersection intersection =
                intersect(segments[lhs], segments[rhs]);
            if (rhs == lhs + 1) {
                if (intersection.kind != IntersectionKind::Point ||
                    intersection.point != polyline[rhs]) {
                    failure = Failure::PolylineSelfIntersection;
                    return false;
                }
            } else if (intersection.kind != IntersectionKind::None) {
                failure = Failure::PolylineSelfIntersection;
                return false;
            }
        }
    }
    return true;
}

inline bool pointOnPolyline(const Point& point,
                            const std::vector<Segment>& segments) {
    return std::any_of(segments.begin(), segments.end(),
                       [&point](const Segment& segment) {
                           return pointOnSegment(point, segment);
                       });
}

inline long long manhattanDistance(const Point& lhs, const Point& rhs) {
    return static_cast<long long>(std::max(lhs.x, rhs.x)) -
               static_cast<long long>(std::min(lhs.x, rhs.x)) +
           static_cast<long long>(std::max(lhs.y, rhs.y)) -
               static_cast<long long>(std::min(lhs.y, rhs.y));
}

inline Point closestPoint(const Point& point, const Segment& segment) {
    if (segment.horizontal()) {
        return {std::max(lo(segment.first.x, segment.second.x),
                         std::min(point.x,
                                  hi(segment.first.x, segment.second.x))),
                segment.first.y};
    }
    return {segment.first.x,
            std::max(lo(segment.first.y, segment.second.y),
                     std::min(point.y,
                              hi(segment.first.y, segment.second.y)))};
}

inline Point nearestProjection(const Point& point,
                               const std::vector<Segment>& segments) {
    Point best;
    long long best_distance = std::numeric_limits<long long>::max();
    bool best_is_endpoint = true;
    std::size_t best_segment = std::numeric_limits<std::size_t>::max();
    const Point first_endpoint = segments.front().first;
    const Point second_endpoint = segments.back().second;
    for (std::size_t index = 0; index < segments.size(); ++index) {
        const Point candidate = closestPoint(point, segments[index]);
        const long long distance = manhattanDistance(point, candidate);
        const bool is_endpoint = candidate == first_endpoint ||
                                 candidate == second_endpoint;
        // The L1 closest-point set is often non-unique at a bend.  Prefer an
        // interior attachment when distance ties so a retained branch does
        // not needlessly increase endpoint degree; coordinates and source
        // segment then make the remaining tie deterministic.
        if (std::tie(distance, is_endpoint, candidate.x, candidate.y, index) <
            std::tie(best_distance, best_is_endpoint, best.x, best.y,
                     best_segment)) {
            best = candidate;
            best_distance = distance;
            best_is_endpoint = is_endpoint;
            best_segment = index;
        }
    }
    return best;
}

inline long long segmentParameter(const Point& point,
                                  const Segment& segment) {
    return manhattanDistance(segment.first, point);
}

struct Validation {
    bool valid = false;
    Failure failure = Failure::None;
    std::map<StableId, std::size_t> node_index;
    std::map<std::tuple<int, int, int>, StableId> node_at_coordinate;
    std::vector<std::vector<std::size_t>> adjacency;
};

inline Validation validateTree(const Tree& tree, bool output) {
    Validation result;
    const auto choose_failure = [output](Failure input_failure) {
        return output ? Failure::OutputInvalid : input_failure;
    };
    if (tree.nodes.empty()) {
        result.failure = choose_failure(Failure::EmptyTree);
        return result;
    }
    result.adjacency.assign(tree.nodes.size(), {});
    for (std::size_t index = 0; index < tree.nodes.size(); ++index) {
        const Node& node = tree.nodes[index];
        if (!result.node_index.emplace(node.stable_id, index).second) {
            result.failure =
                choose_failure(Failure::DuplicateNodeStableId);
            return result;
        }
        if (!result.node_at_coordinate
                 .emplace(std::make_tuple(node.die, node.x, node.y),
                          node.stable_id)
                 .second) {
            result.failure =
                choose_failure(Failure::DuplicateNodeCoordinate);
            return result;
        }
    }

    std::set<StableId> edge_ids;
    Dsu dsu(tree.nodes.size());
    bool cyclic = false;
    for (std::size_t edge_index = 0; edge_index < tree.edges.size();
         ++edge_index) {
        const Edge& edge = tree.edges[edge_index];
        if (!edge_ids.insert(edge.stable_id).second) {
            result.failure =
                choose_failure(Failure::DuplicateEdgeStableId);
            return result;
        }
        const auto first = result.node_index.find(edge.first);
        const auto second = result.node_index.find(edge.second);
        if (first == result.node_index.end() ||
            second == result.node_index.end()) {
            result.failure = choose_failure(Failure::MissingEdgeEndpoint);
            return result;
        }
        if (edge.first == edge.second) {
            result.failure = choose_failure(Failure::SelfLoop);
            return result;
        }
        result.adjacency[first->second].push_back(edge_index);
        result.adjacency[second->second].push_back(edge_index);
        if (!dsu.unite(first->second, second->second)) cyclic = true;
    }

    const std::size_t root = dsu.find(0);
    bool disconnected = false;
    for (std::size_t index = 1; index < tree.nodes.size(); ++index)
        disconnected = disconnected || dsu.find(index) != root;
    if (cyclic || disconnected ||
        tree.edges.size() + 1 != tree.nodes.size()) {
        if (output) {
            result.failure = Failure::OutputInvalid;
        } else if (cyclic && disconnected) {
            result.failure = Failure::InputDisconnectedCyclic;
        } else if (cyclic) {
            result.failure = Failure::InputCyclic;
        } else {
            result.failure = Failure::InputDisconnected;
        }
        return result;
    }

    for (std::size_t node = 0; node < result.adjacency.size(); ++node) {
        std::sort(result.adjacency[node].begin(),
                  result.adjacency[node].end(),
                  [&tree, node](std::size_t lhs, std::size_t rhs) {
                      const Edge& left = tree.edges[lhs];
                      const Edge& right = tree.edges[rhs];
                      const StableId node_id = tree.nodes[node].stable_id;
                      const StableId left_other =
                          left.first == node_id ? left.second : left.first;
                      const StableId right_other =
                          right.first == node_id ? right.second : right.first;
                      return std::tie(left_other, left.stable_id) <
                             std::tie(right_other, right.stable_id);
                  });
    }
    result.valid = true;
    return result;
}

inline Point nodePoint(const Node& node) { return {node.x, node.y}; }

}  // namespace detail

// Replace the unique old-tree chain between endpoint_a and endpoint_b with a
// complete same-die rectilinear polyline.  The routine is deliberately pure:
// it reads one value tree and returns another, without consulting or mutating
// routing demand, HBT ledgers, global snapshots, or route slots.
//
// Internal old-chain nodes are removed only when they are unanchored degree-2
// transit nodes.  A hard anchor or a node with any off-chain branch retains its
// stable identity.  If it lies on the polyline it subdivides the polyline;
// otherwise exactly one logical connector joins it to the deterministic
// nearest L1 projection on the polyline.  Connector geometry is intentionally
// left abstract for the downstream physical path materializer.
inline BuildResult overlayRectilinearPath(
    const Tree& input,
    StableId endpoint_a,
    StableId endpoint_b,
    std::vector<Point> polyline) {
    BuildResult result;
    result.stats.input_nodes = input.nodes.size();
    result.stats.input_edges = input.edges.size();
    auto fail = [&result](Failure failure) {
        BuildResult failed;
        failed.failure = failure;
        failed.stats = result.stats;
        return failed;
    };

    const detail::Validation input_validation =
        detail::validateTree(input, false);
    if (!input_validation.valid) return fail(input_validation.failure);
    const auto endpoint_a_it = input_validation.node_index.find(endpoint_a);
    const auto endpoint_b_it = input_validation.node_index.find(endpoint_b);
    if (endpoint_a == endpoint_b ||
        endpoint_a_it == input_validation.node_index.end() ||
        endpoint_b_it == input_validation.node_index.end())
        return fail(Failure::InvalidEndpoint);

    const Node& node_a = input.nodes[endpoint_a_it->second];
    const Node& node_b = input.nodes[endpoint_b_it->second];
    if (node_a.die != node_b.die ||
        detail::nodePoint(node_a) == detail::nodePoint(node_b))
        return fail(Failure::EndpointAmbiguous);
    if (polyline.size() < 2)
        return fail(Failure::InvalidPolyline);

    const bool forward = polyline.front() == detail::nodePoint(node_a) &&
                         polyline.back() == detail::nodePoint(node_b);
    const bool reverse = polyline.front() == detail::nodePoint(node_b) &&
                         polyline.back() == detail::nodePoint(node_a);
    if (forward == reverse) return fail(Failure::EndpointAmbiguous);
    if (reverse) std::reverse(polyline.begin(), polyline.end());

    std::vector<detail::Segment> segments;
    Failure polyline_failure = Failure::None;
    if (!detail::buildPolylineSegments(polyline, segments,
                                       polyline_failure))
        return fail(polyline_failure);
    result.stats.polyline_segments = segments.size();

    // Extract the unique old chain.  Input tree validation guarantees that a
    // path exists and that parent discovery cannot encounter two parents.
    const std::size_t start = endpoint_a_it->second;
    const std::size_t target = endpoint_b_it->second;
    const std::size_t absent = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> parent_node(input.nodes.size(), absent);
    std::vector<std::size_t> parent_edge(input.nodes.size(), absent);
    std::queue<std::size_t> pending;
    parent_node[start] = start;
    pending.push(start);
    while (!pending.empty() && parent_node[target] == absent) {
        const std::size_t current = pending.front();
        pending.pop();
        for (const std::size_t edge_index :
             input_validation.adjacency[current]) {
            const Edge& edge = input.edges[edge_index];
            const StableId current_id = input.nodes[current].stable_id;
            const StableId other_id = edge.first == current_id
                                          ? edge.second
                                          : edge.first;
            const std::size_t other =
                input_validation.node_index.at(other_id);
            if (parent_node[other] != absent) continue;
            parent_node[other] = current;
            parent_edge[other] = edge_index;
            pending.push(other);
        }
    }
    if (parent_node[target] == absent)
        return fail(Failure::InputDisconnected);

    std::vector<std::size_t> chain_nodes_reverse;
    std::vector<std::size_t> chain_edges_reverse;
    for (std::size_t current = target; current != start;
         current = parent_node[current]) {
        chain_nodes_reverse.push_back(current);
        chain_edges_reverse.push_back(parent_edge[current]);
    }
    chain_nodes_reverse.push_back(start);
    std::vector<std::size_t> chain_nodes(chain_nodes_reverse.rbegin(),
                                         chain_nodes_reverse.rend());
    std::vector<std::size_t> chain_edges(chain_edges_reverse.rbegin(),
                                         chain_edges_reverse.rend());
    result.stats.old_chain_nodes = chain_nodes.size();
    result.stats.old_chain_edges = chain_edges.size();

    std::set<std::size_t> chain_edge_set(chain_edges.begin(),
                                         chain_edges.end());
    for (const std::size_t node_index : chain_nodes)
        if (input.nodes[node_index].die != node_a.die)
            return fail(Failure::ChainCrossesDie);
    for (const std::size_t edge_index : chain_edges)
        if (input.edges[edge_index].fixed_hbt)
            return fail(Failure::ChainContainsFixedHbt);

    std::set<StableId> retained_chain_nodes{endpoint_a, endpoint_b};
    std::set<StableId> removed_chain_nodes;
    for (std::size_t offset = 1; offset + 1 < chain_nodes.size(); ++offset) {
        const std::size_t node_index = chain_nodes[offset];
        const Node& node = input.nodes[node_index];
        const bool off_chain_branch = std::any_of(
            input_validation.adjacency[node_index].begin(),
            input_validation.adjacency[node_index].end(),
            [&chain_edge_set](std::size_t edge_index) {
                return chain_edge_set.count(edge_index) == 0;
            });
        if (node.hard_anchor || off_chain_branch) {
            retained_chain_nodes.insert(node.stable_id);
        } else {
            removed_chain_nodes.insert(node.stable_id);
        }
    }
    result.stats.retained_chain_nodes = retained_chain_nodes.size() - 2;
    result.stats.removed_degree_two_nodes = removed_chain_nodes.size();
    result.removed_node_ids.assign(removed_chain_nodes.begin(),
                                   removed_chain_nodes.end());

    // A node outside the replaced chain may not be silently absorbed by the
    // new route.  It is still connected through a preserved component, so a
    // second geometric attachment would create a cycle in the physical image.
    for (const Node& node : input.nodes) {
        if (removed_chain_nodes.count(node.stable_id) != 0 ||
            retained_chain_nodes.count(node.stable_id) != 0)
            continue;
        if (node.die == node_a.die &&
            detail::pointOnPolyline(detail::nodePoint(node), segments))
            return fail(Failure::PolylineTouchesOffChainNode);
    }

    struct Attachment {
        StableId source = 0;
        Point projection;
        bool needs_connector = false;
    };
    std::vector<Attachment> attachments;
    std::set<Point> split_points(polyline.begin(), polyline.end());
    for (const StableId retained_id : retained_chain_nodes) {
        if (retained_id == endpoint_a || retained_id == endpoint_b) continue;
        const Node& node =
            input.nodes[input_validation.node_index.at(retained_id)];
        const Point point = detail::nodePoint(node);
        if (detail::pointOnPolyline(point, segments)) {
            split_points.insert(point);
            attachments.push_back({retained_id, point, false});
        } else {
            const Point projection =
                detail::nearestProjection(point, segments);
            split_points.insert(projection);
            attachments.push_back({retained_id, projection, true});
        }
    }
    std::sort(attachments.begin(), attachments.end(),
              [](const Attachment& lhs, const Attachment& rhs) {
                  return std::tie(lhs.source, lhs.projection.x,
                                  lhs.projection.y, lhs.needs_connector) <
                         std::tie(rhs.source, rhs.projection.x,
                                  rhs.projection.y, rhs.needs_connector);
              });

    std::set<StableId> reserved_node_ids;
    std::set<StableId> reserved_edge_ids;
    for (const Node& node : input.nodes)
        reserved_node_ids.insert(node.stable_id);
    for (const Edge& edge : input.edges)
        reserved_edge_ids.insert(edge.stable_id);
    detail::StableIdAllocator node_ids(std::move(reserved_node_ids));
    detail::StableIdAllocator edge_ids(std::move(reserved_edge_ids));

    Tree output;
    std::map<std::tuple<int, int, int>, StableId> node_at_coordinate;
    for (const Node& source : input.nodes) {
        if (removed_chain_nodes.count(source.stable_id) != 0) continue;
        Node retained = source;
        retained.source_stable_id = source.stable_id;
        output.nodes.push_back(retained);
        node_at_coordinate.emplace(
            std::make_tuple(retained.die, retained.x, retained.y),
            retained.stable_id);
    }

    bool id_exhausted = false;
    auto node_for_point = [&](const Point& point) -> StableId {
        const auto key = std::make_tuple(node_a.die, point.x, point.y);
        const auto found = node_at_coordinate.find(key);
        if (found != node_at_coordinate.end()) return found->second;
        const std::optional<StableId> id = node_ids.allocate();
        if (!id.has_value()) {
            id_exhausted = true;
            return 0;
        }
        output.nodes.push_back(
            Node{*id, node_a.die, point.x, point.y, false, std::nullopt});
        node_at_coordinate.emplace(key, *id);
        return *id;
    };
    auto append_new_edge = [&](StableId first,
                               StableId second,
                               EdgeKind kind,
                               std::optional<StableId> source) {
        const std::optional<StableId> id = edge_ids.allocate();
        if (!id.has_value()) {
            id_exhausted = true;
            return;
        }
        if (second < first) std::swap(first, second);
        output.edges.push_back(
            Edge{*id, first, second, false, kind, source});
    };

    for (std::size_t edge_index = 0; edge_index < input.edges.size();
         ++edge_index) {
        if (chain_edge_set.count(edge_index) != 0) continue;
        Edge preserved = input.edges[edge_index];
        if (preserved.second < preserved.first)
            std::swap(preserved.first, preserved.second);
        preserved.kind = EdgeKind::Preserved;
        preserved.source_stable_id = input.edges[edge_index].stable_id;
        output.edges.push_back(preserved);
    }

    for (std::size_t segment_index = 0;
         segment_index < segments.size(); ++segment_index) {
        const detail::Segment& segment = segments[segment_index];
        std::vector<Point> subdivisions;
        for (const Point& point : split_points)
            if (detail::pointOnSegment(point, segment))
                subdivisions.push_back(point);
        std::sort(subdivisions.begin(), subdivisions.end(),
                  [&segment](const Point& lhs, const Point& rhs) {
                      const long long left =
                          detail::segmentParameter(lhs, segment);
                      const long long right =
                          detail::segmentParameter(rhs, segment);
                      return std::tie(left, lhs.x, lhs.y) <
                             std::tie(right, rhs.x, rhs.y);
                  });
        subdivisions.erase(
            std::unique(subdivisions.begin(), subdivisions.end()),
            subdivisions.end());
        if (subdivisions.size() < 2 ||
            subdivisions.front() != segment.first ||
            subdivisions.back() != segment.second)
            return fail(Failure::OutputInvalid);
        for (std::size_t offset = 0; offset + 1 < subdivisions.size();
             ++offset) {
            const StableId first = node_for_point(subdivisions[offset]);
            const StableId second = node_for_point(subdivisions[offset + 1]);
            if (id_exhausted) return fail(Failure::StableIdExhausted);
            append_new_edge(first, second, EdgeKind::Polyline, std::nullopt);
            if (id_exhausted) return fail(Failure::StableIdExhausted);
            ++result.stats.embedded_polyline_edges;
        }
    }

    for (const Attachment& attachment : attachments) {
        if (!attachment.needs_connector) continue;
        const StableId projection = node_for_point(attachment.projection);
        if (id_exhausted) return fail(Failure::StableIdExhausted);
        append_new_edge(attachment.source, projection,
                        EdgeKind::Connector, attachment.source);
        if (id_exhausted) return fail(Failure::StableIdExhausted);
        ++result.stats.connector_edges;
    }

    std::sort(output.nodes.begin(), output.nodes.end(),
              [](const Node& lhs, const Node& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });
    std::sort(output.edges.begin(), output.edges.end(),
              [](const Edge& lhs, const Edge& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });

    const detail::Validation output_validation =
        detail::validateTree(output, true);
    if (!output_validation.valid) return fail(output_validation.failure);

    // The final audit is intentionally redundant with construction.  It makes
    // preservation a checked contract rather than an assumption embedded in
    // the builder's control flow.
    std::map<StableId, const Edge*> output_edges_by_source;
    for (const Edge& edge : output.edges)
        if (edge.kind == EdgeKind::Preserved &&
            edge.source_stable_id.has_value())
            output_edges_by_source.emplace(*edge.source_stable_id, &edge);
    for (std::size_t edge_index = 0; edge_index < input.edges.size();
         ++edge_index) {
        if (chain_edge_set.count(edge_index) != 0) continue;
        const Edge& source = input.edges[edge_index];
        const auto found = output_edges_by_source.find(source.stable_id);
        if (found == output_edges_by_source.end())
            return fail(Failure::OutputInvalid);
        StableId first = source.first;
        StableId second = source.second;
        if (second < first) std::swap(first, second);
        if (found->second->first != first ||
            found->second->second != second ||
            found->second->fixed_hbt != source.fixed_hbt)
            return fail(Failure::OutputInvalid);
    }

    result.feasible = true;
    result.failure = Failure::None;
    result.tree = std::move(output);
    return result;
}

}  // namespace initial_topology_overlay
}  // namespace f3dgr

// ---- moved source boundary: abstract_route/initial_abstract_path_topology_overlay.hpp ----

#include <cstddef>
#include <cstdint>
#include <limits>
#include <algorithm>
#include <tuple>
#include <utility>
#include <vector>


namespace f3dgr {
namespace initial_factorized_endpoint_frontier {

// A whole-tree Initial DP observes a planar edge arc through exactly two
// boundary variables: the layer at each endpoint.  Consequently, among arcs
// with an identical (parent_layer, child_layer), every arc except the best
// intrinsic objective is dominated for every possible parent junction and
// child subtree state.  This frontier performs that exact quotient before the
// production adapter replays a physical path for objective closure.
//
// It is deliberately not a candidate cap: every submitted assignment is
// compared, no endpoint state is removed, and no score threshold is present.
// If A assignments cover K endpoint pairs, storage and closure replays become
// O(K), K <= L_parent * L_child, instead of O(A).

struct Endpoint {
    int parent_layer = -1;
    int child_layer = -1;

    bool operator<(const Endpoint& rhs) const noexcept {
        return std::tie(parent_layer, child_layer) <
               std::tie(rhs.parent_layer, rhs.child_layer);
    }
};

enum class SubmitResult : unsigned char {
    Inserted = 0,
    Replaced,
    Dominated,
    Invalid,
};

struct Stats {
    std::uint64_t submissions = 0;
    std::uint64_t inserted = 0;
    std::uint64_t replacements = 0;
    std::uint64_t dominated = 0;
    bool counter_saturated = false;

    bool accountingValid(std::size_t unique_endpoints) const noexcept {
        if (counter_saturated) return false;
        return submissions == inserted + replacements + dominated &&
               inserted == static_cast<std::uint64_t>(unique_endpoints);
    }
};

namespace detail {

inline void record(std::uint64_t& value, bool& saturated) noexcept {
    if (value == std::numeric_limits<std::uint64_t>::max()) {
        saturated = true;
        return;
    }
    ++value;
}

}  // namespace detail

template <typename Payload, typename StructuralKey = std::vector<int>>
class Frontier {
  public:
    struct Entry {
        Endpoint endpoint;
        f3dgr::initial_route::Objective objective;
        std::uint64_t stable_id = 0;
        StructuralKey structural_key;
        Payload payload;
    };

    explicit Frontier(
        f3dgr::initial_route::ObjectiveOrder objective_order,
        int layer_count = 0)
        : objective_order_(objective_order),
          layer_count_(layer_count) {
        if (layer_count_ > 0)
            endpoint_slots_.assign(
                static_cast<std::size_t>(layer_count_) *
                    static_cast<std::size_t>(layer_count_),
                no_entry_);
    }

    SubmitResult submit(Endpoint endpoint,
                        f3dgr::initial_route::Objective objective,
                        std::uint64_t stable_id,
                        StructuralKey structural_key,
                        Payload payload) {
        if (endpoint.parent_layer < 0 || endpoint.child_layer < 0 ||
            !objective.feasible ||
            !f3dgr::initial_route::validObjectiveOrder(objective_order_) ||
            (layer_count_ > 0 &&
             (endpoint.parent_layer >= layer_count_ ||
              endpoint.child_layer >= layer_count_)))
            return SubmitResult::Invalid;

        detail::record(stats_.submissions, stats_.counter_saturated);
        Entry candidate{endpoint, objective, stable_id,
                        std::move(structural_key), std::move(payload)};
        std::size_t found = no_entry_;
        if (layer_count_ > 0) {
            const std::size_t slot =
                static_cast<std::size_t>(endpoint.parent_layer) *
                    static_cast<std::size_t>(layer_count_) +
                static_cast<std::size_t>(endpoint.child_layer);
            found = endpoint_slots_[slot];
            if (found == no_entry_)
                endpoint_slots_[slot] = entries_.size();
        } else {
            for (std::size_t index = 0; index < entries_.size(); ++index) {
                if (!(entries_[index].endpoint < endpoint) &&
                    !(endpoint < entries_[index].endpoint)) {
                    found = index;
                    break;
                }
            }
        }
        if (found == no_entry_) {
            entries_.push_back(std::move(candidate));
            detail::record(stats_.inserted, stats_.counter_saturated);
            return SubmitResult::Inserted;
        }

        Entry& incumbent = entries_[found];
        const int comparison = f3dgr::initial_route::compareObjectives(
            objective, incumbent.objective, objective_order_);
        const bool better = comparison < 0 ||
            (comparison == 0 &&
             std::tie(candidate.stable_id, candidate.structural_key) <
                 std::tie(incumbent.stable_id,
                          incumbent.structural_key));
        if (!better) {
            detail::record(stats_.dominated, stats_.counter_saturated);
            return SubmitResult::Dominated;
        }
        incumbent = std::move(candidate);
        detail::record(stats_.replacements, stats_.counter_saturated);
        return SubmitResult::Replaced;
    }

    std::size_t size() const noexcept { return entries_.size(); }
    bool empty() const noexcept { return entries_.empty(); }
    const Stats& stats() const noexcept { return stats_; }

    std::vector<Entry> release() {
        std::sort(entries_.begin(), entries_.end(),
                  [](const Entry& lhs, const Entry& rhs) {
                      return lhs.endpoint < rhs.endpoint;
                  });
        std::vector<Entry> result = std::move(entries_);
        endpoint_slots_.clear();
        return result;
    }

  private:
    static constexpr std::size_t no_entry_ =
        std::numeric_limits<std::size_t>::max();
    f3dgr::initial_route::ObjectiveOrder objective_order_;
    int layer_count_ = 0;
    std::vector<std::size_t> endpoint_slots_;
    std::vector<Entry> entries_;
    Stats stats_;
};

}  // namespace initial_factorized_endpoint_frontier
}  // namespace f3dgr
#endif  // F3DGR_ABSTRACT_ROUTE_PART_5

#if defined(F3DGR_ABSTRACT_ROUTE_PART_6)
// ---- moved source boundary: abstract_route/initial_factorized_endpoint_frontier.hpp ----

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr {
namespace initial_planar_scaffold {

using StableId = std::uint64_t;
using CoordinateSourceMask = std::uint32_t;

struct Point {
    int x = 0;
    int y = 0;
};

inline bool operator==(const Point& lhs, const Point& rhs) {
    return lhs.x == rhs.x && lhs.y == rhs.y;
}

inline bool operator!=(const Point& lhs, const Point& rhs) {
    return !(lhs == rhs);
}

inline bool operator<(const Point& lhs, const Point& rhs) {
    return std::tie(lhs.x, lhs.y) < std::tie(rhs.x, rhs.y);
}

enum class TopologyPointRole : unsigned char {
    Pin = 0,
    Steiner,
};

struct TopologyPoint {
    StableId stable_id = 0;
    Point point;
    TopologyPointRole role = TopologyPointRole::Steiner;
};

struct SparseBreakpoint {
    StableId stable_id = 0;
    Point point;
};

enum class Direction : unsigned char {
    Horizontal = 0,
    Vertical,
};

// This is deliberately not a guessed search window.  The production adapter
// must construct each value from one maximal connected component of exact
// residual-overfull planar resources incident to the fixed-topology edge.
// The non-empty source-edge image makes an accidental coordinate-only proxy
// fail closed at this boundary.
struct ResidualOverfullTrunk {
    StableId stable_id = 0;
    Direction direction = Direction::Horizontal;
    // Horizontal: y coordinate.  Vertical: x coordinate.
    int line = 0;
    // Horizontal: inclusive x span.  Vertical: inclusive y span.
    int min_along = 0;
    int max_along = -1;
    std::vector<StableId> source_edge_ids;
};

enum class CoordinateSource : CoordinateSourceMask {
    Endpoint = CoordinateSourceMask{1} << 0,
    Pin = CoordinateSourceMask{1} << 1,
    Steiner = CoordinateSourceMask{1} << 2,
    ResidualOverfullTrunk = CoordinateSourceMask{1} << 3,
    SparseBreakpoint = CoordinateSourceMask{1} << 4,
};

constexpr CoordinateSourceMask sourceMask(CoordinateSource source) noexcept {
    return static_cast<CoordinateSourceMask>(source);
}

constexpr bool hasSource(CoordinateSourceMask mask,
                         CoordinateSource source) noexcept {
    return (mask & sourceMask(source)) != 0;
}

struct BendProvenance {
    Point point;
    CoordinateSourceMask x_sources = 0;
    CoordinateSourceMask y_sources = 0;
};

inline bool operator==(const BendProvenance& lhs,
                       const BendProvenance& rhs) {
    return lhs.point == rhs.point && lhs.x_sources == rhs.x_sources &&
           lhs.y_sources == rhs.y_sources;
}

enum class ScaffoldKind : unsigned char {
    Straight = 0,
    L,
    Z,
    ThreeBend,
};

struct Candidate {
    // Complete source-to-target polyline.  Consecutive segments are non-zero,
    // rectilinear, and the path has no repeated point, crossing, or overlap.
    std::vector<Point> points;
    std::vector<BendProvenance> bends;
    ScaffoldKind kind = ScaffoldKind::Straight;
    std::int64_t manhattan_length = 0;
    // A rectilinear path is monotonic exactly when its length equals the
    // endpoint Manhattan lower bound.  A non-monotonic candidate is a dogleg.
    bool monotonic = false;
};

inline bool operator==(const Candidate& lhs, const Candidate& rhs) {
    return lhs.points == rhs.points && lhs.bends == rhs.bends &&
           lhs.kind == rhs.kind &&
           lhs.manhattan_length == rhs.manhattan_length &&
           lhs.monotonic == rhs.monotonic;
}

enum class Failure : unsigned char {
    None = 0,
    CoincidentEndpoints,
    InvalidTopologyPointRole,
    InvalidResidualOverfullTrunk,
    InternalCoordinateProvenanceMissing,
    NoSimpleCandidate,
};

struct GenerationInput {
    Point source;
    Point target;
    // Sparse/Hanan points whose x/y coordinates must remain coupled.  Each
    // point contributes its own Z and <=3-bend scaffold family, but x from one
    // point is never crossed with y from another point.  This is the production
    // domain for complete-net topology evidence: it is exhaustive over the
    // supplied sparse graph without turning N topology vertices into an N^2
    // artificial Cartesian candidate set.
    std::vector<TopologyPoint> coupled_topology_points;
    // Uncoupled scalar coordinate evidence.  This preserves the original
    // exhaustive X-by-Y contract for small, explicitly local domains.
    std::vector<TopologyPoint> topology_points;
    std::vector<ResidualOverfullTrunk> residual_overfull_trunks;
    std::vector<SparseBreakpoint> sparse_breakpoints;
    // Exact shifted-line evidence for an axis-aligned source edge.  Unlike a
    // general sparse breakpoint, this contributes only the one parallel Z
    // corridor named by its orthogonal coordinate; it must not be crossed
    // with unrelated x/y evidence into an artificial three-bend Cartesian
    // family.  This is the compact arc domain used by residual whole-tree DP.
    std::vector<SparseBreakpoint> exact_parallel_detour_breakpoints;
    // v2 LA-RRR: extra Z-only intermediate lines (never crossed into a
    // Cartesian three-bend family).  For a diagonal edge they produce HVH/VHV
    // Z shapes; for an axis-aligned edge they produce a shifted parallel
    // detour through the given orthogonal line.
    std::vector<int> rrr_z_x;
    std::vector<int> rrr_z_y;
};

struct GenerationStats {
    std::size_t unique_x_coordinates = 0;
    std::size_t unique_y_coordinates = 0;
    std::size_t straight_templates = 0;
    std::size_t l_templates = 0;
    std::size_t z_templates = 0;
    std::size_t three_bend_templates = 0;
    std::size_t coupled_topology_points = 0;
    std::size_t coupled_z_templates = 0;
    std::size_t coupled_three_bend_templates = 0;
    std::size_t rejected_non_simple = 0;
    std::size_t collapsed_duplicates = 0;
    std::size_t straight_candidates = 0;
    std::size_t l_candidates = 0;
    std::size_t z_candidates = 0;
    std::size_t three_bend_candidates = 0;
    std::size_t dogleg_candidates = 0;
    bool counter_saturated = false;
};

inline bool operator==(const GenerationStats& lhs,
                       const GenerationStats& rhs) {
    return std::tie(lhs.unique_x_coordinates, lhs.unique_y_coordinates,
                    lhs.straight_templates, lhs.l_templates,
                    lhs.z_templates, lhs.three_bend_templates,
                    lhs.coupled_topology_points,
                    lhs.coupled_z_templates,
                    lhs.coupled_three_bend_templates,
                    lhs.rejected_non_simple, lhs.collapsed_duplicates,
                    lhs.straight_candidates, lhs.l_candidates,
                    lhs.z_candidates, lhs.three_bend_candidates,
                    lhs.dogleg_candidates, lhs.counter_saturated) ==
           std::tie(rhs.unique_x_coordinates, rhs.unique_y_coordinates,
                    rhs.straight_templates, rhs.l_templates,
                    rhs.z_templates, rhs.three_bend_templates,
                    rhs.coupled_topology_points,
                    rhs.coupled_z_templates,
                    rhs.coupled_three_bend_templates,
                    rhs.rejected_non_simple, rhs.collapsed_duplicates,
                    rhs.straight_candidates, rhs.l_candidates,
                    rhs.z_candidates, rhs.three_bend_candidates,
                    rhs.dogleg_candidates, rhs.counter_saturated);
}

struct GenerationResult {
    bool feasible = false;
    Failure failure = Failure::None;
    std::vector<Candidate> candidates;
    GenerationStats stats;
};

enum class LayerAssignmentFailure : unsigned char {
    None = 0,
    InvalidCandidate,
    InvalidLayerDomain,
    MissingDirectionLayer,
};

struct LayerAssignmentEnumeration {
    bool feasible = false;
    bool completed = false;
    bool stopped_by_visitor = false;
    LayerAssignmentFailure failure = LayerAssignmentFailure::None;
    std::size_t assignments_visited = 0;
    bool counter_saturated = false;
};

inline bool operator==(const GenerationResult& lhs,
                       const GenerationResult& rhs) {
    return lhs.feasible == rhs.feasible && lhs.failure == rhs.failure &&
           lhs.candidates == rhs.candidates && lhs.stats == rhs.stats;
}

namespace detail {

inline void record(std::size_t& counter, bool& saturated) noexcept {
    if (counter == std::numeric_limits<std::size_t>::max()) {
        saturated = true;
        return;
    }
    ++counter;
}

inline bool betweenInclusive(int value, int first, int second) noexcept {
    return value >= std::min(first, second) &&
           value <= std::max(first, second);
}

inline bool canMergeCollinear(const Point& first,
                              const Point& middle,
                              const Point& last) noexcept {
    if (first.x == middle.x && middle.x == last.x)
        return betweenInclusive(middle.y, first.y, last.y);
    if (first.y == middle.y && middle.y == last.y)
        return betweenInclusive(middle.x, first.x, last.x);
    return false;
}

inline std::vector<Point> compactPolyline(std::vector<Point> points) {
    points.erase(std::unique(points.begin(), points.end()), points.end());
    bool changed = true;
    while (changed && points.size() >= 3) {
        changed = false;
        std::vector<Point> compact;
        compact.reserve(points.size());
        compact.push_back(points.front());
        for (std::size_t index = 1; index + 1 < points.size(); ++index) {
            if (canMergeCollinear(compact.back(), points[index],
                                  points[index + 1])) {
                changed = true;
                continue;
            }
            compact.push_back(points[index]);
        }
        compact.push_back(points.back());
        points = std::move(compact);
        points.erase(std::unique(points.begin(), points.end()), points.end());
    }
    return points;
}

struct Segment {
    Point first;
    Point second;

    bool horizontal() const noexcept { return first.y == second.y; }
    bool vertical() const noexcept { return first.x == second.x; }
};

enum class IntersectionKind : unsigned char {
    None = 0,
    Point,
    Overlap,
};

struct Intersection {
    IntersectionKind kind = IntersectionKind::None;
    Point point;
};

inline Intersection intersect(const Segment& lhs,
                              const Segment& rhs) noexcept {
    if (lhs.horizontal() && rhs.horizontal()) {
        if (lhs.first.y != rhs.first.y) return {};
        const int begin = std::max(std::min(lhs.first.x, lhs.second.x),
                                   std::min(rhs.first.x, rhs.second.x));
        const int end = std::min(std::max(lhs.first.x, lhs.second.x),
                                 std::max(rhs.first.x, rhs.second.x));
        if (begin > end) return {};
        if (begin == end)
            return {IntersectionKind::Point, {begin, lhs.first.y}};
        return {IntersectionKind::Overlap, {}};
    }
    if (lhs.vertical() && rhs.vertical()) {
        if (lhs.first.x != rhs.first.x) return {};
        const int begin = std::max(std::min(lhs.first.y, lhs.second.y),
                                   std::min(rhs.first.y, rhs.second.y));
        const int end = std::min(std::max(lhs.first.y, lhs.second.y),
                                 std::max(rhs.first.y, rhs.second.y));
        if (begin > end) return {};
        if (begin == end)
            return {IntersectionKind::Point, {lhs.first.x, begin}};
        return {IntersectionKind::Overlap, {}};
    }

    const Segment& horizontal = lhs.horizontal() ? lhs : rhs;
    const Segment& vertical = lhs.horizontal() ? rhs : lhs;
    const Point crossing{vertical.first.x, horizontal.first.y};
    if (betweenInclusive(crossing.x, horizontal.first.x,
                         horizontal.second.x) &&
        betweenInclusive(crossing.y, vertical.first.y,
                         vertical.second.y))
        return {IntersectionKind::Point, crossing};
    return {};
}

inline std::int64_t absoluteDifference(int lhs, int rhs) noexcept {
    const std::int64_t difference = static_cast<std::int64_t>(lhs) -
                                    static_cast<std::int64_t>(rhs);
    return difference < 0 ? -difference : difference;
}

inline std::int64_t routeLength(const std::vector<Point>& points) noexcept {
    std::int64_t length = 0;
    for (std::size_t index = 1; index < points.size(); ++index) {
        length += absoluteDifference(points[index - 1].x, points[index].x);
        length += absoluteDifference(points[index - 1].y, points[index].y);
    }
    return length;
}

inline bool pathLess(const Candidate& lhs, const Candidate& rhs) {
    const std::size_t lhs_segments = lhs.points.size() - 1;
    const std::size_t rhs_segments = rhs.points.size() - 1;
    if (lhs_segments != rhs_segments) return lhs_segments < rhs_segments;
    return lhs.points < rhs.points;
}

}  // namespace detail

// This public predicate is intentionally independent of the generator.  It is
// also the integration-side guard before a scaffold becomes a physical path.
inline bool isSimpleRectilinearPath(const std::vector<Point>& points) {
    if (points.size() < 2 || points.front() == points.back()) return false;
    std::vector<detail::Segment> segments;
    segments.reserve(points.size() - 1);
    for (std::size_t index = 1; index < points.size(); ++index) {
        if (points[index - 1] == points[index] ||
            (points[index - 1].x != points[index].x &&
             points[index - 1].y != points[index].y))
            return false;
        segments.push_back({points[index - 1], points[index]});
    }
    for (std::size_t first = 0; first < segments.size(); ++first) {
        for (std::size_t second = first + 1; second < segments.size();
             ++second) {
            const detail::Intersection intersection =
                detail::intersect(segments[first], segments[second]);
            if (second == first + 1) {
                if (intersection.kind != detail::IntersectionKind::Point ||
                    intersection.point != segments[first].second ||
                    intersection.point != segments[second].first)
                    return false;
            } else if (intersection.kind !=
                       detail::IntersectionKind::None) {
                return false;
            }
        }
    }
    return true;
}

// Exhaustively enumerates every simple rectilinear scaffold with at most three
// bends whose scalar x/y bend coordinates belong to the supplied evidence
// domain.  It visits 2*X*Y + X + Y + O(1) templates; ordered geometric
// deduplication makes runtime O((X*Y + X + Y)*log U) and storage O(U), where
// U is the number of unique simple candidates.  There is deliberately no
// fixed offset, candidate cap, top-K truncation, score, or testcase-dependent
// branch.
inline GenerationResult generate(const GenerationInput& input) {
    GenerationResult result;
    if (input.source == input.target) {
        result.failure = Failure::CoincidentEndpoints;
        return result;
    }

    // x_coordinates/y_coordinates own provenance for every published bend.
    // cartesian_* is deliberately smaller: coupled sparse points contribute
    // only their own (x,y) pair and are never combined with one another.
    std::map<int, CoordinateSourceMask> x_coordinates;
    std::map<int, CoordinateSourceMask> y_coordinates;
    std::map<int, CoordinateSourceMask> cartesian_x_coordinates;
    std::map<int, CoordinateSourceMask> cartesian_y_coordinates;
    auto add_coordinate = [](std::map<int, CoordinateSourceMask>& domain,
                             int value,
                             CoordinateSource source) {
        domain[value] |= sourceMask(source);
    };
    auto add_cartesian_coordinate = [&] (
        std::map<int, CoordinateSourceMask>& provenance,
        std::map<int, CoordinateSourceMask>& cartesian,
        int value,
        CoordinateSource source) {
        add_coordinate(provenance, value, source);
        add_coordinate(cartesian, value, source);
    };
    add_cartesian_coordinate(x_coordinates, cartesian_x_coordinates,
                             input.source.x, CoordinateSource::Endpoint);
    add_cartesian_coordinate(x_coordinates, cartesian_x_coordinates,
                             input.target.x, CoordinateSource::Endpoint);
    add_cartesian_coordinate(y_coordinates, cartesian_y_coordinates,
                             input.source.y, CoordinateSource::Endpoint);
    add_cartesian_coordinate(y_coordinates, cartesian_y_coordinates,
                             input.target.y, CoordinateSource::Endpoint);

    auto topology_source = [] (const TopologyPoint& topology_point,
                               CoordinateSource& source) {
        if (topology_point.role == TopologyPointRole::Pin)
            source = CoordinateSource::Pin;
        else if (topology_point.role == TopologyPointRole::Steiner)
            source = CoordinateSource::Steiner;
        else {
            return false;
        }
        return true;
    };
    for (const TopologyPoint& topology_point : input.topology_points) {
        CoordinateSource source;
        if (!topology_source(topology_point, source)) {
            result.failure = Failure::InvalidTopologyPointRole;
            return result;
        }
        add_cartesian_coordinate(
            x_coordinates, cartesian_x_coordinates,
            topology_point.point.x, source);
        add_cartesian_coordinate(
            y_coordinates, cartesian_y_coordinates,
            topology_point.point.y, source);
    }
    std::map<Point, CoordinateSourceMask> coupled_points;
    for (const TopologyPoint& topology_point :
         input.coupled_topology_points) {
        CoordinateSource source;
        if (!topology_source(topology_point, source)) {
            result.failure = Failure::InvalidTopologyPointRole;
            return result;
        }
        add_coordinate(x_coordinates, topology_point.point.x, source);
        add_coordinate(y_coordinates, topology_point.point.y, source);
        coupled_points[topology_point.point] |= sourceMask(source);
    }
    for (const SparseBreakpoint& breakpoint : input.sparse_breakpoints) {
        add_cartesian_coordinate(
            x_coordinates, cartesian_x_coordinates,
            breakpoint.point.x, CoordinateSource::SparseBreakpoint);
        add_cartesian_coordinate(
            y_coordinates, cartesian_y_coordinates,
            breakpoint.point.y, CoordinateSource::SparseBreakpoint);
    }
    for (const SparseBreakpoint& breakpoint :
         input.exact_parallel_detour_breakpoints) {
        add_coordinate(x_coordinates, breakpoint.point.x,
                       CoordinateSource::SparseBreakpoint);
        add_coordinate(y_coordinates, breakpoint.point.y,
                       CoordinateSource::SparseBreakpoint);
    }
    for (int value : input.rrr_z_x)
        add_coordinate(x_coordinates, value,
                       CoordinateSource::SparseBreakpoint);
    for (int value : input.rrr_z_y)
        add_coordinate(y_coordinates, value,
                       CoordinateSource::SparseBreakpoint);
    for (const ResidualOverfullTrunk& trunk :
         input.residual_overfull_trunks) {
        if (trunk.min_along >= trunk.max_along ||
            trunk.source_edge_ids.empty() ||
            (trunk.direction != Direction::Horizontal &&
             trunk.direction != Direction::Vertical)) {
            result.failure = Failure::InvalidResidualOverfullTrunk;
            return result;
        }
        if (trunk.direction == Direction::Horizontal) {
            add_cartesian_coordinate(
                y_coordinates, cartesian_y_coordinates, trunk.line,
                CoordinateSource::ResidualOverfullTrunk);
            add_cartesian_coordinate(
                x_coordinates, cartesian_x_coordinates, trunk.min_along,
                CoordinateSource::ResidualOverfullTrunk);
            add_cartesian_coordinate(
                x_coordinates, cartesian_x_coordinates, trunk.max_along,
                CoordinateSource::ResidualOverfullTrunk);
        } else {
            add_cartesian_coordinate(
                x_coordinates, cartesian_x_coordinates, trunk.line,
                CoordinateSource::ResidualOverfullTrunk);
            add_cartesian_coordinate(
                y_coordinates, cartesian_y_coordinates, trunk.min_along,
                CoordinateSource::ResidualOverfullTrunk);
            add_cartesian_coordinate(
                y_coordinates, cartesian_y_coordinates, trunk.max_along,
                CoordinateSource::ResidualOverfullTrunk);
        }
    }

    result.stats.unique_x_coordinates = x_coordinates.size();
    result.stats.unique_y_coordinates = y_coordinates.size();
    result.stats.coupled_topology_points = coupled_points.size();

    std::map<std::vector<Point>, Candidate> unique;
    bool internal_failure = false;
    auto consider = [&](std::vector<Point> raw) {
        std::vector<Point> points = detail::compactPolyline(std::move(raw));
        if (!isSimpleRectilinearPath(points) || points.size() > 5) {
            detail::record(result.stats.rejected_non_simple,
                           result.stats.counter_saturated);
            return;
        }
        Candidate candidate;
        candidate.points = std::move(points);
        const std::size_t bends = candidate.points.size() - 2;
        if (bends == 0)
            candidate.kind = ScaffoldKind::Straight;
        else if (bends == 1)
            candidate.kind = ScaffoldKind::L;
        else if (bends == 2)
            candidate.kind = ScaffoldKind::Z;
        else
            candidate.kind = ScaffoldKind::ThreeBend;
        candidate.manhattan_length = detail::routeLength(candidate.points);
        const std::int64_t lower_bound =
            detail::absoluteDifference(input.source.x, input.target.x) +
            detail::absoluteDifference(input.source.y, input.target.y);
        candidate.monotonic = candidate.manhattan_length == lower_bound;
        candidate.bends.reserve(bends);
        for (std::size_t index = 1; index + 1 < candidate.points.size();
             ++index) {
            const auto x_found = x_coordinates.find(candidate.points[index].x);
            const auto y_found = y_coordinates.find(candidate.points[index].y);
            if (x_found == x_coordinates.end() ||
                y_found == y_coordinates.end()) {
                internal_failure = true;
                return;
            }
            candidate.bends.push_back(
                {candidate.points[index], x_found->second, y_found->second});
        }
        const auto inserted = unique.emplace(candidate.points, candidate);
        if (!inserted.second)
            detail::record(result.stats.collapsed_duplicates,
                           result.stats.counter_saturated);
    };

    if (input.source.x == input.target.x ||
        input.source.y == input.target.y) {
        detail::record(result.stats.straight_templates,
                       result.stats.counter_saturated);
        consider({input.source, input.target});
    } else {
        detail::record(result.stats.l_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {input.target.x, input.source.y},
                  input.target});
        detail::record(result.stats.l_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {input.source.x, input.target.y},
                  input.target});
    }

    // A residual shifted-line point is already a complete geometric
    // certificate: for a horizontal source edge only its y coordinate is
    // free (and symmetrically only x for a vertical edge).  Enumerating the
    // general X-by-Y three-bend domain here would repeat the same corridor
    // with every unrelated local Hanan coordinate and turn a linear domain
    // into a Cartesian one without adding a new shifted line.
    if (!input.exact_parallel_detour_breakpoints.empty()) {
        const bool horizontal = input.source.y == input.target.y &&
            input.source.x != input.target.x;
        const bool vertical = input.source.x == input.target.x &&
            input.source.y != input.target.y;
        if (!horizontal && !vertical) {
            result.failure = Failure::InternalCoordinateProvenanceMissing;
            return result;
        }
        for (const SparseBreakpoint& breakpoint :
             input.exact_parallel_detour_breakpoints) {
            if (horizontal) {
                if (breakpoint.point.y == input.source.y) continue;
                detail::record(result.stats.z_templates,
                               result.stats.counter_saturated);
                consider({input.source,
                          {input.source.x, breakpoint.point.y},
                          {input.target.x, breakpoint.point.y},
                          input.target});
            } else {
                if (breakpoint.point.x == input.source.x) continue;
                detail::record(result.stats.z_templates,
                               result.stats.counter_saturated);
                consider({input.source,
                          {breakpoint.point.x, input.source.y},
                          {breakpoint.point.x, input.target.y},
                          input.target});
            }
        }
    }

    // v2 LA-RRR Z-only lines (see GenerationInput::rrr_z_x/rrr_z_y).
    {
        const bool horizontal_edge = input.source.y == input.target.y;
        const bool vertical_edge = input.source.x == input.target.x;
        for (int x : input.rrr_z_x) {
            if (horizontal_edge) continue;
            if (vertical_edge && x == input.source.x) continue;
            detail::record(result.stats.z_templates,
                           result.stats.counter_saturated);
            consider({input.source,
                      {x, input.source.y},
                      {x, input.target.y},
                      input.target});
        }
        for (int y : input.rrr_z_y) {
            if (vertical_edge) continue;
            if (horizontal_edge && y == input.source.y) continue;
            detail::record(result.stats.z_templates,
                           result.stats.counter_saturated);
            consider({input.source,
                      {input.source.x, y},
                      {input.target.x, y},
                      input.target});
        }
    }

    // H-V-H and V-H-V Z templates.  Endpoint-valued intermediate lines are
    // retained in the exhaustive loop and collapse deterministically to L.
    for (const auto& x_entry : cartesian_x_coordinates) {
        detail::record(result.stats.z_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {x_entry.first, input.source.y},
                  {x_entry.first, input.target.y},
                  input.target});
    }
    for (const auto& y_entry : cartesian_y_coordinates) {
        detail::record(result.stats.z_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {input.source.x, y_entry.first},
                  {input.target.x, y_entry.first},
                  input.target});
    }

    // H-V-H-V and V-H-V-H.  Iterating the complete Cartesian coordinate
    // domain is the contract: callers may stream or pre-filter evidence before
    // this boundary, but this generator never hides a top-K truncation.
    for (const auto& x_entry : cartesian_x_coordinates) {
        for (const auto& y_entry : cartesian_y_coordinates) {
            detail::record(result.stats.three_bend_templates,
                           result.stats.counter_saturated);
            consider({input.source,
                      {x_entry.first, input.source.y},
                      {x_entry.first, y_entry.first},
                      {input.target.x, y_entry.first},
                      input.target});
            detail::record(result.stats.three_bend_templates,
                           result.stats.counter_saturated);
            consider({input.source,
                      {input.source.x, y_entry.first},
                      {x_entry.first, y_entry.first},
                      {x_entry.first, input.target.y},
                      input.target});
        }
    }

    // A complete sparse topology is a set of actual Hanan vertices, not a
    // license to cross x from vertex i with y from vertex j.  Enumerate the
    // same two Z and two <=3-bend orientations for each coupled vertex.  This
    // includes a parallel Z corridor for an axis-aligned source edge whenever
    // the net topology supplies a distinct orthogonal Hanan coordinate.
    for (const auto& point_entry : coupled_points) {
        const Point& point = point_entry.first;
        detail::record(result.stats.z_templates,
                       result.stats.counter_saturated);
        detail::record(result.stats.coupled_z_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {point.x, input.source.y},
                  {point.x, input.target.y},
                  input.target});
        detail::record(result.stats.z_templates,
                       result.stats.counter_saturated);
        detail::record(result.stats.coupled_z_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {input.source.x, point.y},
                  {input.target.x, point.y},
                  input.target});

        detail::record(result.stats.three_bend_templates,
                       result.stats.counter_saturated);
        detail::record(result.stats.coupled_three_bend_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {point.x, input.source.y},
                  {point.x, point.y},
                  {input.target.x, point.y},
                  input.target});
        detail::record(result.stats.three_bend_templates,
                       result.stats.counter_saturated);
        detail::record(result.stats.coupled_three_bend_templates,
                       result.stats.counter_saturated);
        consider({input.source,
                  {input.source.x, point.y},
                  {point.x, point.y},
                  {point.x, input.target.y},
                  input.target});
    }

    if (internal_failure) {
        result.failure = Failure::InternalCoordinateProvenanceMissing;
        return result;
    }
    result.candidates.reserve(unique.size());
    for (auto& entry : unique)
        result.candidates.push_back(std::move(entry.second));
    std::sort(result.candidates.begin(), result.candidates.end(),
              detail::pathLess);
    for (const Candidate& candidate : result.candidates) {
        if (candidate.kind == ScaffoldKind::Straight)
            detail::record(result.stats.straight_candidates,
                           result.stats.counter_saturated);
        else if (candidate.kind == ScaffoldKind::L)
            detail::record(result.stats.l_candidates,
                           result.stats.counter_saturated);
        else if (candidate.kind == ScaffoldKind::Z)
            detail::record(result.stats.z_candidates,
                           result.stats.counter_saturated);
        else
            detail::record(result.stats.three_bend_candidates,
                           result.stats.counter_saturated);
        if (!candidate.monotonic)
            detail::record(result.stats.dogleg_candidates,
                           result.stats.counter_saturated);
    }
    if (result.candidates.empty()) {
        result.failure = Failure::NoSimpleCandidate;
        return result;
    }
    result.feasible = true;
    result.failure = Failure::None;
    return result;
}

// Streams the complete Cartesian product of physical layers for every segment
// of one complete scaffold.  The callback observes one assignment for the
// *whole* polyline, in source-to-target segment order; returning false stops
// the stream transactionally.  This boundary intentionally performs no
// per-segment scoring, top-K truncation, candidate cap, or layer preference.
// The production materializer uses each callback invocation to build all wire
// legs and all bend vias before exact scoring one atomic routing arc.
template <typename Visitor>
LayerAssignmentEnumeration enumerateSegmentLayerAssignments(
    const Candidate& candidate,
    std::vector<int> horizontal_layers,
    std::vector<int> vertical_layers,
    Visitor&& visitor) {
    LayerAssignmentEnumeration result;
    if (!isSimpleRectilinearPath(candidate.points) ||
        candidate.points.size() > 5) {
        result.failure = LayerAssignmentFailure::InvalidCandidate;
        return result;
    }

    auto canonicalize = [](std::vector<int>& layers) {
        if (std::any_of(layers.begin(), layers.end(),
                        [](int layer) { return layer < 0; }))
            return false;
        std::sort(layers.begin(), layers.end());
        layers.erase(std::unique(layers.begin(), layers.end()),
                     layers.end());
        return true;
    };
    if (!canonicalize(horizontal_layers) ||
        !canonicalize(vertical_layers)) {
        result.failure = LayerAssignmentFailure::InvalidLayerDomain;
        return result;
    }

    const std::size_t segment_count = candidate.points.size() - 1;
    for (std::size_t segment = 0; segment < segment_count; ++segment) {
        const bool horizontal =
            candidate.points[segment].y ==
            candidate.points[segment + 1].y;
        const std::vector<int>& domain =
            horizontal ? horizontal_layers : vertical_layers;
        if (domain.empty()) {
            result.failure = LayerAssignmentFailure::MissingDirectionLayer;
            return result;
        }
    }

    result.feasible = true;
    std::vector<int> assignment(segment_count, -1);
    auto visit = [&](auto&& self, std::size_t segment) -> bool {
        if (segment == segment_count) {
            detail::record(result.assignments_visited,
                           result.counter_saturated);
            if (!visitor(assignment)) {
                result.stopped_by_visitor = true;
                return false;
            }
            return true;
        }
        const bool horizontal =
            candidate.points[segment].y ==
            candidate.points[segment + 1].y;
        const std::vector<int>& domain =
            horizontal ? horizontal_layers : vertical_layers;
        for (int layer : domain) {
            assignment[segment] = layer;
            if (!self(self, segment + 1)) return false;
        }
        return true;
    };
    result.completed = visit(visit, 0);
    result.failure = LayerAssignmentFailure::None;
    return result;
}

}  // namespace initial_planar_scaffold
}  // namespace f3dgr
#endif  // F3DGR_ABSTRACT_ROUTE_PART_6

#if defined(F3DGR_ABSTRACT_ROUTE_PART_7)
// ---- moved source boundary: abstract_route/initial_planar_scaffold_candidates.hpp ----

#include <cstdint>
#include <functional>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>


namespace f3dgr::initial_route {

// Exact, solve-local memoization for an immutable routing-resource snapshot.
// The key is the complete ordered encoded path; no geometric approximation,
// canonicalization, candidate cap, or top-K policy is involved.  Construct one
// cache per (net, layer-context revision) and discard it before either changes.
class ExactPathObjectiveCache {
public:
    ExactPathObjectiveCache() {
        two_node_objectives_.reserve(256);
        objectives_.reserve(64);
    }

    template <typename Evaluator>
    Objective evaluate(const std::vector<int>& encoded_path,
                       Evaluator&& evaluator) {
        // LA scores millions of unit wire steps and later replays many of the
        // same two-node paths during exact endpoint closure.  Their complete
        // ordered identity fits losslessly in one 64-bit word, avoiding a
        // heap allocation for every tiny vector key.  Longer paths keep the
        // original full-vector equality contract below.
        if (encoded_path.size() == 2) {
            const std::uint64_t key =
                (static_cast<std::uint64_t>(
                     static_cast<std::uint32_t>(encoded_path[0])) << 32) |
                static_cast<std::uint32_t>(encoded_path[1]);
            const auto found = two_node_objectives_.find(key);
            if (found != two_node_objectives_.end()) {
                increment(hits_);
                return found->second;
            }
            increment(misses_);
            Objective objective = std::forward<Evaluator>(evaluator)();
            two_node_objectives_.emplace(key, objective);
            return objective;
        }
        const auto found = objectives_.find(encoded_path);
        if (found != objectives_.end()) {
            increment(hits_);
            return found->second;
        }
        increment(misses_);
        Objective objective = std::forward<Evaluator>(evaluator)();
        objectives_.emplace(encoded_path, objective);
        return objective;
    }

    std::uint64_t hits() const { return hits_; }
    std::uint64_t misses() const { return misses_; }
    std::size_t entries() const {
        return two_node_objectives_.size() + objectives_.size();
    }
    bool counterSaturated() const { return counter_saturated_; }

private:
    struct OrderedPathHash {
        std::size_t operator()(
            const std::vector<int>& encoded_path) const noexcept {
            std::size_t value =
                static_cast<std::size_t>(UINT64_C(1469598103934665603));
            for (int node : encoded_path) {
                value ^= std::hash<int>{}(node);
                value *= static_cast<std::size_t>(
                    UINT64_C(1099511628211));
            }
            return value;
        }
    };

    void increment(std::uint64_t& value) {
        if (value == std::numeric_limits<std::uint64_t>::max()) {
            counter_saturated_ = true;
            return;
        }
        ++value;
    }

    // Equality still compares the complete ordered encoded path, so replacing
    // the allocator-heavy tree with a hash table changes lookup complexity,
    // not cache identity or the candidate domain.
    std::unordered_map<std::uint64_t, Objective> two_node_objectives_;
    std::unordered_map<std::vector<int>, Objective, OrderedPathHash>
        objectives_;
    std::uint64_t hits_ = 0;
    std::uint64_t misses_ = 0;
    bool counter_saturated_ = false;
};

}  // namespace f3dgr::initial_route
#endif  // F3DGR_ABSTRACT_ROUTE_PART_7

#if defined(F3DGR_ABSTRACT_ROUTE_PART_8)
// ---- moved source boundary: abstract_route/initial_route_path_objective_cache.hpp ----

namespace graph {
namespace initial_route_detail {

struct SeedNodeCpu {
    int die = -1;
    int x = -1;
    int y = -1;
    int seed_layer = -1;
    std::uint64_t stable_id = 0;
    std::vector<int> hard_anchor_layers;
    bool is_pin = false;
};

struct SeedEdgeCpu {
    bool fixed_hbt = false;
    int a = -1;
    int b = -1;
    int seed_layer = -1;
    int layer_at_a = -1;
    int layer_at_b = -1;
    std::uint64_t stable_id = 0;
    bool abstract_path_edge = false;
    bool abstract_connector_edge = false;
    std::uint64_t abstract_handoff_id = 0;
    int abstract_pattern_kind = -1;
    // Stage-2 LayerSupplyProfile mask.  When present, Layer Assignment may
    // choose only one of these physical routing layers; an empty mask means
    // that this edge came from a legacy/non-coarse caller.
    std::vector<unsigned char> feasible_layers;
    // Ordered, authoritative unit-GCell realization of a frozen Stage-2
    // planar run.  It is oriented from a to b.  Layer Assignment may change
    // layer at every interior point, but may not replace these XY resources.
    net::CoarseLayerSupplyProfile::UnitSteps coarse_route_steps;
    // Optional typed breakpoints supplied by a sparse-topology adapter.  The
    // ordinary Initial pass currently leaves this empty; residual-overfull
    // trunks are intentionally not represented here and belong to the
    // post-Initial selective refinement.
    std::vector<f3dgr::initial_planar_scaffold::SparseBreakpoint>
        sparse_breakpoints;
};

struct PhysicalPathCpu {
    std::vector<int> nodes;
    std::uint64_t stable_id = 0;
    f3dgr::initial_planar_scaffold::ScaffoldKind scaffold_kind =
        f3dgr::initial_planar_scaffold::ScaffoldKind::Straight;
    bool scaffold_monotonic = true;
    bool axis_aligned_source_edge = false;
    // True only for a no-evidence Compact planar relation on an unchanged
    // native tree edge.  Rich Initial keeps these paths in the whole-tree DP
    // as fallbacks, but an all-Compact solution is not a publishable G1 move.
    bool incumbent_equivalent = false;
    // Factorized layer-DAG arcs keep only their compact planar geometry and
    // per-segment layer labels until the whole-tree DP selects a winner.  This
    // avoids building and exact-replaying every endpoint-frontier arc even
    // though only one arc per tree edge can survive traceback.
    std::vector<f3dgr::initial_planar_scaffold::Point> deferred_points;
    std::vector<int> deferred_segment_layers;
    bool deferred_factorized = false;
};

struct BorrowedScaffoldCpu {
    bool valid = false;
    std::vector<SeedNodeCpu> nodes;
    std::vector<SeedEdgeCpu> edges;
    std::vector<net::HBTEdgeCandidate> hbt_edges;
    std::uint64_t stable_id = 0;
};

struct CutComponentAttachmentRegionsCpu {
    bool valid = false;
    f3dgr::ManhattanOptimalRegion first;
    f3dgr::ManhattanOptimalRegion second;
    std::vector<int> first_component;
    std::vector<int> second_component;
};

struct InitialBorrowedHbtEdgeSweepCpu {
    std::uint64_t edge_stable_id = 0;
    int route_die = -1;
    int borrowed_die = -1;
    f3dgr::metal_sharing::CompleteHbtPairSweep sweep;
};

// Persistent state for the opt-in post-Initial HBT search.  One call leases at
// most one directed pair from one tree-edge scope.  The outer residual epoch
// gives each eligible net one such service per wave, so a large Cartesian HBT
// domain cannot monopolize the deadline.  peek() is retained across a deadline
// and finishOutstandingService() is the only operation that advances it.
struct InitialBorrowedHbtSearchStateCpu {
    bool initialized = false;
    bool failed = false;
    bool domain_exhausted = false;
    bool service_leased = false;
    bool service_exact_complete = false;
    bool leased_candidate_selected = false;
    std::uint64_t topology_signature = 0;
    std::uint64_t environment_revision = 0;
    std::size_t next_scope = 0;
    std::size_t leased_scope = std::numeric_limits<std::size_t>::max();
    std::vector<InitialBorrowedHbtEdgeSweepCpu> scopes;
    std::uint64_t services = 0;
    std::uint64_t acknowledged = 0;
    std::uint64_t capacity_rejects = 0;
    std::uint64_t exact_rejects = 0;
    std::uint64_t accepted = 0;

    bool observeEnvironmentRevision(std::uint64_t revision) {
        if (failed || revision < environment_revision) {
            failed = true;
            return false;
        }
        environment_revision = revision;
        for (auto& scope : scopes) {
            if (!scope.sweep.observeEnvironmentRevision(revision)) {
                failed = true;
                return false;
            }
        }
        return true;
    }

    bool finishOutstandingService(
        f3dgr::metal_sharing::CompleteHbtPairEvaluationOutcome outcome) {
        if (failed || !service_leased ||
            leased_scope >= scopes.size()) {
            failed = true;
            return false;
        }
        if (!scopes[leased_scope].sweep.finishCurrentPair(outcome)) {
            failed = true;
            return false;
        }
        if (outcome ==
                f3dgr::metal_sharing::CompleteHbtPairEvaluationOutcome::
                    Deadline ||
            outcome ==
                f3dgr::metal_sharing::CompleteHbtPairEvaluationOutcome::
                    Cancelled) {
            service_exact_complete = false;
            return true;
        }
        service_leased = false;
        service_exact_complete = false;
        leased_candidate_selected = false;
        acknowledged++;
        if (outcome ==
            f3dgr::metal_sharing::CompleteHbtPairEvaluationOutcome::Accepted)
            accepted++;
        else
            exact_rejects++;
        next_scope = scopes.empty() ? 0 :
            (leased_scope + 1) % scopes.size();
        leased_scope = std::numeric_limits<std::size_t>::max();
        return true;
    }
};

inline std::uint64_t stableMix(std::uint64_t state, std::uint64_t word) {
    state ^= word;
    state *= UINT64_C(1099511628211);
    return state;
}

inline std::uint64_t stableWords(
    std::initializer_list<std::uint64_t> words) {
    std::uint64_t state = UINT64_C(1469598103934665603);
    for (std::uint64_t word : words) state = stableMix(state, word);
    return state;
}

inline std::uint64_t coordinateKey(int die, int x, int y) {
    return stableWords({UINT64_C(0x4e4f4445),
                        static_cast<std::uint64_t>(die + 1),
                        static_cast<std::uint64_t>(x + 1),
                        static_cast<std::uint64_t>(y + 1)});
}

inline std::uint64_t physicalViaStepKey(int lower_l, int x, int y) {
    return stableWords({UINT64_C(0x564941),
                        static_cast<std::uint64_t>(lower_l + 1),
                        static_cast<std::uint64_t>(x + 1),
                        static_cast<std::uint64_t>(y + 1)});
}

enum AbstractPlanarHandoffRoleCpu : unsigned int {
    AbstractLowerAttach = 1U << 0,
    AbstractUpperAttach = 1U << 1,
    AbstractPairDetour = 1U << 2,
    AbstractHybridFallback = 1U << 3,
};

struct AbstractPlanarHandoffCpu {
    int die = -1;
    int pattern_kind = -1;
    unsigned int role_mask = 0;
    std::vector<std::pair<int, int>> points;
    std::uint64_t stable_id = 0;
};

// Collect the complete frozen planar part of the Abstract Pattern result.
// Initial may assign physical layers to this plan, but it may not compare the
// plan with a newly invented XY topology.  Duplicate storage on the two
// members of an HBT pair is coalesced without losing the claiming roles.
inline std::vector<AbstractPlanarHandoffCpu>
collectAbstractPlanarHandoffs(const net& n) {
    using Point = std::pair<int, int>;
    using Key = std::pair<int, std::vector<Point>>;
    std::map<Key, AbstractPlanarHandoffCpu> unique;

    auto append = [&](int die,
                      int pattern_kind,
                      unsigned int role,
                      std::vector<Point> points) {
        if (die < 0 || role == 0 || points.size() < 2 ||
            three_d_layer_to_die == nullptr)
            return;
        std::vector<Point> compact;
        compact.reserve(points.size());
        for (const Point& point : points) {
            if (point.first < 0 || point.second < 0 ||
                point.first >= MAX_X || point.second >= MAX_Y)
                return;
            if (compact.empty() || compact.back() != point)
                compact.push_back(point);
        }
        if (compact.size() < 2 || compact.front() == compact.back()) return;
        for (std::size_t i = 1; i < compact.size(); ++i) {
            if (compact[i - 1].first != compact[i].first &&
                compact[i - 1].second != compact[i].second)
                return;
        }
        const std::vector<Point> reversed(compact.rbegin(), compact.rend());
        if (reversed < compact) compact = reversed;
        const Key key{die, compact};
        auto found = unique.find(key);
        if (found != unique.end()) {
            found->second.role_mask |= role;
            if (pattern_kind >= 0 && pattern_kind < 3)
                found->second.pattern_kind = std::max(
                    found->second.pattern_kind, pattern_kind);
            return;
        }
        AbstractPlanarHandoffCpu handoff;
        handoff.die = die;
        handoff.pattern_kind = pattern_kind >= 0 && pattern_kind < 3
            ? pattern_kind : static_cast<int>(
                  std::min<std::size_t>(2, compact.size() - 2));
        handoff.role_mask = role;
        handoff.points = std::move(compact);
        handoff.stable_id = stableWords(
            {UINT64_C(0x41425350415448),
             static_cast<std::uint64_t>(die + 1)});
        for (const Point& point : handoff.points) {
            handoff.stable_id = stableMix(
                handoff.stable_id,
                static_cast<std::uint64_t>(point.first + 1));
            handoff.stable_id = stableMix(
                handoff.stable_id,
                static_cast<std::uint64_t>(point.second + 1));
        }
        unique.emplace(key, std::move(handoff));
    };

    for (const net::HBTEdgeCandidate& candidate : n.selected_hbt_edges) {
        const int lower_die = candidate.lower_l >= 0 &&
                candidate.lower_l < L
            ? three_d_layer_to_die[candidate.lower_l] : -1;
        const int upper_die = candidate.upper_l >= 0 &&
                candidate.upper_l < L
            ? three_d_layer_to_die[candidate.upper_l] : -1;
        append(lower_die, candidate.abstract_lower_pattern_kind,
               AbstractLowerAttach,
               candidate.abstract_lower_attach_path);
        append(upper_die, candidate.abstract_upper_pattern_kind,
               AbstractUpperAttach,
               candidate.abstract_upper_attach_path);
        append(candidate.abstract_pair_detour_die,
               candidate.abstract_pair_detour_pattern_kind,
               AbstractPairDetour,
               candidate.abstract_pair_detour_path);
    }

    // These records are Abstract congestion-reservation evidence, not the
    // final frozen tree.  Only HBT attachment/detour payloads are useful as
    // post-Initial Physical Pattern candidates.  reserve_class 0 may refer to
    // a pre-legalization forecast edge whose Steiner endpoint no longer
    // exists in the published Abstract skeleton and must not rewrite it.
    for (const net::HybridAbstractEdge& edge : n.hybrid_abstract_edges) {
        if ((edge.reserve_class != 1 && edge.reserve_class != 2) ||
            edge.abstract_path.size() < 2 || edge.from_terminal < 0 ||
            edge.to_terminal < 0 ||
            edge.from_terminal >=
                static_cast<int>(n.hybrid_abstract_terminals.size()) ||
            edge.to_terminal >=
                static_cast<int>(n.hybrid_abstract_terminals.size()))
            continue;
        const auto& from = n.hybrid_abstract_terminals[edge.from_terminal];
        const auto& to = n.hybrid_abstract_terminals[edge.to_terminal];
        if (from.die < 0 || from.die != to.die) continue;
        unsigned int role = AbstractHybridFallback |
            (edge.reserve_class == 1
                ? (AbstractLowerAttach | AbstractUpperAttach)
                : AbstractPairDetour);
        append(from.die, edge.pattern_kind, role,
               edge.abstract_path);
    }

    std::vector<AbstractPlanarHandoffCpu> out;
    out.reserve(unique.size());
    for (auto& entry : unique) out.push_back(std::move(entry.second));
    std::sort(out.begin(), out.end(), [] (const auto& lhs, const auto& rhs) {
        return std::tie(lhs.die, lhs.stable_id, lhs.points) <
               std::tie(rhs.die, rhs.stable_id, rhs.points);
    });
    return out;
}

inline bool physicalPathsCoverPlanarPolyline(
    const std::vector<std::vector<int>>& physical_paths,
    int die,
    const std::vector<std::pair<int, int>>& points) {
    if (die < 0 || points.size() < 2 ||
        three_d_layer_to_die == nullptr)
        return false;
    using UnitEdge = std::tuple<int, int, int, int>;
    std::set<UnitEdge> covered;
    for (const std::vector<int>& path : physical_paths) {
        for (std::size_t i = 1; i < path.size(); ++i) {
            if (path[i - 1] < 0 || path[i] < 0 ||
                path[i - 1] >= TOTAL_GRID_SIZE ||
                path[i] >= TOTAL_GRID_SIZE)
                return false;
            const GridCoord first = IDX_decode(path[i - 1]);
            const GridCoord second = IDX_decode(path[i]);
            if (first.l != second.l) continue;
            const int path_die = three_d_layer_to_die[first.l];
            if (path_die != die) continue;
            if (first.x != second.x && first.y != second.y) return false;
            if (first.x != second.x) {
                for (int x = std::min(first.x, second.x);
                     x < std::max(first.x, second.x); ++x)
                    covered.emplace(path_die, 0, x, first.y);
            } else {
                for (int y = std::min(first.y, second.y);
                     y < std::max(first.y, second.y); ++y)
                    covered.emplace(path_die, 1, first.x, y);
            }
        }
    }
    for (std::size_t i = 1; i < points.size(); ++i) {
        const auto& first = points[i - 1];
        const auto& second = points[i];
        if (first.first != second.first &&
            first.second != second.second)
            return false;
        if (first.first != second.first) {
            for (int x = std::min(first.first, second.first);
                 x < std::max(first.first, second.first); ++x) {
                if (!covered.count(
                        UnitEdge{die, 0, x, first.second}))
                    return false;
            }
        } else {
            for (int y = std::min(first.second, second.second);
                 y < std::max(first.second, second.second); ++y) {
                if (!covered.count(
                        UnitEdge{die, 1, first.first, y}))
                    return false;
            }
        }
    }
    return true;
}

inline bool seedTopologyCoversPlanarPolyline(
    const std::vector<SeedNodeCpu>& nodes,
    const std::vector<SeedEdgeCpu>& edges,
    int die,
    const std::vector<std::pair<int, int>>& points) {
    if (die < 0 || points.size() < 2) return false;
    using UnitEdge = std::tuple<int, int, int, int>;
    std::set<UnitEdge> covered;
    for (const SeedEdgeCpu& edge : edges) {
        if (edge.fixed_hbt || edge.a < 0 || edge.b < 0 ||
            edge.a >= static_cast<int>(nodes.size()) ||
            edge.b >= static_cast<int>(nodes.size()))
            continue;
        const SeedNodeCpu& first = nodes[edge.a];
        const SeedNodeCpu& second = nodes[edge.b];
        if (first.die != die || second.die != die ||
            (first.x != second.x && first.y != second.y))
            continue;
        if (first.x != second.x) {
            for (int x = std::min(first.x, second.x);
                 x < std::max(first.x, second.x); ++x)
                covered.emplace(die, 0, x, first.y);
        } else {
            for (int y = std::min(first.y, second.y);
                 y < std::max(first.y, second.y); ++y)
                covered.emplace(die, 1, first.x, y);
        }
    }
    for (std::size_t segment = 1; segment < points.size(); ++segment) {
        const auto& first = points[segment - 1];
        const auto& second = points[segment];
        if (first.first != second.first &&
            first.second != second.second)
            return false;
        if (first.first != second.first) {
            for (int x = std::min(first.first, second.first);
                 x < std::max(first.first, second.first); ++x)
                if (!covered.count(
                        UnitEdge{die, 0, x, first.second}))
                    return false;
        } else {
            for (int y = std::min(first.second, second.second);
                 y < std::max(first.second, second.second); ++y)
                if (!covered.count(
                        UnitEdge{die, 1, first.first, y}))
                    return false;
        }
    }
    return true;
}

struct AbstractSeedTopologyOverlayCpu {
    bool feasible = false;
    f3dgr::initial_topology_overlay::Failure failure =
        f3dgr::initial_topology_overlay::Failure::None;
    std::vector<SeedNodeCpu> nodes;
    std::vector<SeedEdgeCpu> edges;
    f3dgr::initial_topology_overlay::BuildStats stats;
};

inline int representativeLayerForDieGeometry(
    int die,
    int x0,
    int y0,
    int x1,
    int y1) {
    if (die < 0 || three_d_layer_to_die == nullptr) return -1;
    for (int layer = 0; layer < L; ++layer) {
        if (three_d_layer_to_die[layer] == die &&
            IDX_in_bounds(layer, x0, y0) &&
            IDX_in_bounds(layer, x1, y1))
            return layer;
    }
    return -1;
}

inline AbstractSeedTopologyOverlayCpu buildAbstractSeedTopologyOverlay(
    const std::vector<SeedNodeCpu>& seed_nodes,
    const std::vector<SeedEdgeCpu>& seed_edges,
    const AbstractPlanarHandoffCpu& handoff) {
    namespace overlay = f3dgr::initial_topology_overlay;
    AbstractSeedTopologyOverlayCpu out;
    overlay::Tree input;
    input.nodes.reserve(seed_nodes.size());
    input.edges.reserve(seed_edges.size());
    std::map<std::uint64_t, const SeedNodeCpu*> source_node;
    std::map<std::uint64_t, const SeedEdgeCpu*> source_edge;
    std::vector<std::uint64_t> endpoints;
    for (const SeedNodeCpu& node : seed_nodes) {
        if (!source_node.emplace(node.stable_id, &node).second) {
            out.failure = overlay::Failure::DuplicateNodeStableId;
            return out;
        }
        input.nodes.push_back(
            {node.stable_id, node.die, node.x, node.y,
             !node.hard_anchor_layers.empty(), node.stable_id});
        if (handoff.points.size() >= 2 && node.die == handoff.die &&
            ((node.x == handoff.points.front().first &&
              node.y == handoff.points.front().second) ||
             (node.x == handoff.points.back().first &&
              node.y == handoff.points.back().second)))
            endpoints.push_back(node.stable_id);
    }
    if (endpoints.size() != 2 || endpoints[0] == endpoints[1]) {
        out.failure = overlay::Failure::EndpointAmbiguous;
        return out;
    }
    for (const SeedEdgeCpu& edge : seed_edges) {
        if (edge.a < 0 || edge.b < 0 || edge.a == edge.b ||
            edge.a >= static_cast<int>(seed_nodes.size()) ||
            edge.b >= static_cast<int>(seed_nodes.size()) ||
            !source_edge.emplace(edge.stable_id, &edge).second) {
            out.failure = overlay::Failure::MissingEdgeEndpoint;
            return out;
        }
        input.edges.push_back(
            {edge.stable_id, seed_nodes[edge.a].stable_id,
             seed_nodes[edge.b].stable_id, edge.fixed_hbt,
             overlay::EdgeKind::Preserved, edge.stable_id});
    }
    std::vector<overlay::Point> polyline;
    polyline.reserve(handoff.points.size());
    for (const auto& point : handoff.points)
        polyline.push_back({point.first, point.second});
    const overlay::BuildResult built = overlay::overlayRectilinearPath(
        input, endpoints[0], endpoints[1], std::move(polyline));
    out.failure = built.failure;
    out.stats = built.stats;
    if (!built.feasible) return out;

    std::map<std::uint64_t, int> output_node_index;
    out.nodes.reserve(built.tree.nodes.size());
    for (const overlay::Node& node : built.tree.nodes) {
        SeedNodeCpu converted;
        if (node.source_stable_id.has_value()) {
            const auto found = source_node.find(*node.source_stable_id);
            if (found == source_node.end()) {
                out.failure = overlay::Failure::OutputInvalid;
                out.nodes.clear();
                return out;
            }
            converted = *found->second;
            if (converted.die != node.die || converted.x != node.x ||
                converted.y != node.y) {
                out.failure = overlay::Failure::OutputInvalid;
                out.nodes.clear();
                return out;
            }
        } else {
            converted.die = node.die;
            converted.x = node.x;
            converted.y = node.y;
            converted.seed_layer = representativeLayerForDieGeometry(
                node.die, node.x, node.y, node.x, node.y);
            if (converted.seed_layer < 0) {
                out.failure = overlay::Failure::OutputInvalid;
                out.nodes.clear();
                return out;
            }
        }
        converted.stable_id = node.stable_id;
        const int index = static_cast<int>(out.nodes.size());
        if (!output_node_index.emplace(node.stable_id, index).second) {
            out.failure = overlay::Failure::OutputInvalid;
            out.nodes.clear();
            return out;
        }
        out.nodes.push_back(std::move(converted));
    }

    out.edges.reserve(built.tree.edges.size());
    for (const overlay::Edge& edge : built.tree.edges) {
        const auto first = output_node_index.find(edge.first);
        const auto second = output_node_index.find(edge.second);
        if (first == output_node_index.end() ||
            second == output_node_index.end() ||
            first->second == second->second) {
            out.failure = overlay::Failure::OutputInvalid;
            out.nodes.clear();
            out.edges.clear();
            return out;
        }
        SeedEdgeCpu converted;
        if (edge.kind == overlay::EdgeKind::Preserved &&
            edge.source_stable_id.has_value()) {
            const auto found = source_edge.find(*edge.source_stable_id);
            if (found == source_edge.end()) {
                out.failure = overlay::Failure::OutputInvalid;
                out.nodes.clear();
                out.edges.clear();
                return out;
            }
            converted = *found->second;
            const std::uint64_t source_first =
                seed_nodes[converted.a].stable_id;
            const std::uint64_t source_second =
                seed_nodes[converted.b].stable_id;
            if (!overlay::reorientEndpointPayload(
                    source_first, source_second, edge.first, edge.second,
                    converted.layer_at_a, converted.layer_at_b)) {
                out.failure = overlay::Failure::OutputInvalid;
                out.nodes.clear();
                out.edges.clear();
                return out;
            }
        } else {
            const SeedNodeCpu& first_node = out.nodes[first->second];
            const SeedNodeCpu& second_node = out.nodes[second->second];
            if (first_node.die != second_node.die ||
                (first_node.x != second_node.x &&
                 first_node.y != second_node.y)) {
                out.failure = overlay::Failure::OutputInvalid;
                out.nodes.clear();
                out.edges.clear();
                return out;
            }
            converted.seed_layer = representativeLayerForDieGeometry(
                first_node.die, first_node.x, first_node.y,
                second_node.x, second_node.y);
            if (converted.seed_layer < 0) {
                out.failure = overlay::Failure::OutputInvalid;
                out.nodes.clear();
                out.edges.clear();
                return out;
            }
            converted.abstract_path_edge =
                edge.kind == overlay::EdgeKind::Polyline;
            converted.abstract_connector_edge =
                edge.kind == overlay::EdgeKind::Connector;
            converted.abstract_handoff_id = handoff.stable_id;
            converted.abstract_pattern_kind = handoff.pattern_kind;
        }
        converted.a = first->second;
        converted.b = second->second;
        converted.stable_id = edge.stable_id;
        out.edges.push_back(std::move(converted));
    }
    if (out.nodes.empty() || out.edges.size() + 1 != out.nodes.size()) {
        out.failure = overlay::Failure::OutputInvalid;
        out.nodes.clear();
        out.edges.clear();
        return out;
    }
    out.feasible = true;
    out.failure = overlay::Failure::None;
    return out;
}

// Removing one seed-tree edge creates two components.  H3D Equation (6) is
// evaluated independently at the two cut endpoints so each HBT attachment is
// supported by the complete component topology, not just by the old edge's
// endpoint coordinate.  The helper proves that the cut is a bridge and that
// the two components form an exact partition before exposing either region.
inline CutComponentAttachmentRegionsCpu cutComponentAttachmentRegions(
    const std::vector<SeedNodeCpu>& nodes,
    const std::vector<SeedEdgeCpu>& edges,
    int cut_edge_id) {
    CutComponentAttachmentRegionsCpu out;
    if (cut_edge_id < 0 ||
        cut_edge_id >= static_cast<int>(edges.size()) || nodes.empty() ||
        edges.size() + 1 != nodes.size())
        return out;
    const SeedEdgeCpu& cut = edges[cut_edge_id];
    if (cut.fixed_hbt || cut.a < 0 || cut.b < 0 || cut.a == cut.b ||
        cut.a >= static_cast<int>(nodes.size()) ||
        cut.b >= static_cast<int>(nodes.size()))
        return out;

    std::vector<std::vector<std::pair<int, int>>> adjacency(nodes.size());
    for (int edge_id = 0; edge_id < static_cast<int>(edges.size());
         ++edge_id) {
        const SeedEdgeCpu& edge = edges[edge_id];
        if (edge.a < 0 || edge.b < 0 || edge.a == edge.b ||
            edge.a >= static_cast<int>(nodes.size()) ||
            edge.b >= static_cast<int>(nodes.size()))
            return out;
        adjacency[edge.a].push_back({edge.b, edge_id});
        adjacency[edge.b].push_back({edge.a, edge_id});
    }

    auto collect_component = [&](int root, std::vector<int>& component) {
        std::vector<unsigned char> seen(nodes.size(), 0);
        std::queue<int> pending;
        seen[root] = 1;
        pending.push(root);
        while (!pending.empty()) {
            const int node = pending.front();
            pending.pop();
            component.push_back(node);
            for (const auto& step : adjacency[node]) {
                if (step.second == cut_edge_id || seen[step.first]) continue;
                seen[step.first] = 1;
                pending.push(step.first);
            }
        }
        std::sort(component.begin(), component.end());
    };
    collect_component(cut.a, out.first_component);
    collect_component(cut.b, out.second_component);
    if (out.first_component.empty() || out.second_component.empty())
        return {};
    std::vector<unsigned char> membership(nodes.size(), 0);
    for (int node : out.first_component) membership[node] |= 1;
    for (int node : out.second_component) membership[node] |= 2;
    if (std::any_of(membership.begin(), membership.end(),
                    [](unsigned char value) { return value != 1 && value != 2; }))
        return {};

    auto build_region = [&](const std::vector<int>& component,
                            int root,
                            f3dgr::ManhattanOptimalRegion& region) {
        std::unordered_map<int, int> local;
        local.reserve(component.size() * 2 + 1);
        for (int i = 0; i < static_cast<int>(component.size()); ++i)
            local.emplace(component[i], i);
        const auto root_it = local.find(root);
        if (root_it == local.end()) return false;

        f3dgr::H3dTreeOptimalRegionInput input;
        const int physical_node_count = static_cast<int>(component.size());
        input.adjacency.resize(physical_node_count);
        input.node_points.resize(physical_node_count);
        input.fixed.assign(physical_node_count, 0);
        input.root = root_it->second;
        for (int i = 0; i < physical_node_count; ++i) {
            const SeedNodeCpu& node = nodes[component[i]];
            input.node_points[i] = {node.x, node.y};
            for (const auto& step : adjacency[component[i]]) {
                if (step.second == cut_edge_id) continue;
                const auto found = local.find(step.first);
                if (found != local.end())
                    input.adjacency[i].push_back(found->second);
            }
            std::sort(input.adjacency[i].begin(),
                      input.adjacency[i].end());
            input.adjacency[i].erase(
                std::unique(input.adjacency[i].begin(),
                            input.adjacency[i].end()),
                input.adjacency[i].end());
        }

        // H3D requires fixed nodes to be leaves.  Preserve every physical hard
        // anchor by attaching a zero-wirelength virtual leaf when that anchor
        // lies inside the component.  Structural leaves are fixed as required
        // by the rooted optimal-region recurrence.
        for (int i = 0; i < physical_node_count; ++i) {
            const bool structural_leaf =
                i != input.root && input.adjacency[i].size() <= 1;
            const bool hard_anchor =
                !nodes[component[i]].hard_anchor_layers.empty();
            if (structural_leaf) {
                input.fixed[i] = 1;
            } else if (hard_anchor) {
                const int virtual_leaf =
                    static_cast<int>(input.adjacency.size());
                input.adjacency.push_back({i});
                input.adjacency[i].push_back(virtual_leaf);
                input.node_points.push_back(input.node_points[i]);
                input.fixed.push_back(1);
            }
        }
        if (physical_node_count == 1 && input.adjacency[0].empty())
            input.fixed[0] = 1;

        const f3dgr::H3dTreeOptimalRegionResult result =
            f3dgr::computeH3dTreeOptimalRegions(input);
        if (!result.valid || input.root < 0 ||
            input.root >= static_cast<int>(result.regions.size()) ||
            !result.regions[input.root].valid)
            return false;
        region = result.regions[input.root];
        return true;
    };

    if (!build_region(out.first_component, cut.a, out.first) ||
        !build_region(out.second_component, cut.b, out.second))
        return {};
    out.valid = true;
    return out;
}

struct ResourceUnionCpu {
    bool feasible = true;
    int original_net_id = -1;
    std::unordered_map<int, double> wire_demand;
    std::map<std::tuple<int, int, int>, int> via_steps;
    unsigned long long wire_occurrences = 0;
};

// Captured while building the exact union, before resource pricing. A pricing
// failure still has complete geometry counts; a path-replay failure does not.
struct ResourceUnionReplayCountsCpu {
    bool complete = false;
    unsigned long long wire_occurrences = 0;
};

inline bool buildResourceUnionPhysicalDeltas(
    const ResourceUnionCpu& current,
    const ResourceUnionCpu& candidate,
    std::vector<std::pair<int, double>>& wire_deltas,
    std::vector<std::pair<int, double>>& via_deltas) {
    if (!current.feasible || !candidate.feasible) return false;
    std::map<int, double> wire;
    for (const auto& entry : current.wire_demand) {
        if (entry.first < 0 || entry.first >= TOTAL_GRID_SIZE ||
            !std::isfinite(entry.second) || entry.second < 0.0)
            return false;
        wire[entry.first] -= entry.second;
    }
    for (const auto& entry : candidate.wire_demand) {
        if (entry.first < 0 || entry.first >= TOTAL_GRID_SIZE ||
            !std::isfinite(entry.second) || entry.second < 0.0)
            return false;
        wire[entry.first] += entry.second;
    }
    wire_deltas.clear();
    for (const auto& entry : wire)
        if (std::fabs(entry.second) > 1.0e-12)
            wire_deltas.push_back(entry);

    std::map<int, double> via;
    for (const auto& entry : current.via_steps) {
        const int index = ordinary_via_resource_index_cpu(
            std::get<0>(entry.first), std::get<1>(entry.first),
            std::get<2>(entry.first));
        if (index < 0 || entry.second < 0) return false;
        via[index] -= static_cast<double>(entry.second);
    }
    for (const auto& entry : candidate.via_steps) {
        const int index = ordinary_via_resource_index_cpu(
            std::get<0>(entry.first), std::get<1>(entry.first),
            std::get<2>(entry.first));
        if (index < 0 || entry.second < 0) return false;
        via[index] += static_cast<double>(entry.second);
    }
    via_deltas.clear();
    for (const auto& entry : via)
        if (std::fabs(entry.second) > 1.0e-12)
            via_deltas.push_back(entry);
    return true;
}

inline bool applyPhysicalDeltasToWorkingLedgers(
    const std::vector<std::pair<int, double>>& wire_deltas,
    const std::vector<std::pair<int, double>>& via_deltas,
    std::vector<float>& wire_demand,
    std::vector<float>& via_demand) {
    auto apply = [](const std::vector<std::pair<int, double>>& deltas,
                    std::vector<float>& ledger) {
        std::vector<std::pair<int, float>> updates;
        updates.reserve(deltas.size());
        for (const auto& entry : deltas) {
            if (entry.first < 0 ||
                entry.first >= static_cast<int>(ledger.size()) ||
                !std::isfinite(entry.second))
                return false;
            const double before = ledger[entry.first];
            double after = before + entry.second;
            const double tolerance =
                256.0 * std::numeric_limits<float>::epsilon() *
                std::max(1.0, std::max(std::fabs(before),
                                       std::fabs(entry.second)));
            if (after < 0.0 && after >= -tolerance) after = 0.0;
            if (!std::isfinite(after) || after < 0.0) return false;
            updates.push_back(
                {entry.first, static_cast<float>(after)});
        }
        for (const auto& update : updates)
            ledger[update.first] = update.second;
        return true;
    };
    return apply(wire_deltas, wire_demand) &&
        apply(via_deltas, via_demand);
}

class PhysicalAccessBackgroundOverlayGuardCpu {
  public:
    PhysicalAccessBackgroundOverlayGuardCpu(
        RsmtPhysicalLayerDemandContextCpu& context,
        const std::map<int, double>& overlay)
        : context_(context), previous_(context.physical_access_background_overlay) {
        context_.physical_access_background_overlay = &overlay;
    }

    PhysicalAccessBackgroundOverlayGuardCpu(
        const PhysicalAccessBackgroundOverlayGuardCpu&) = delete;
    PhysicalAccessBackgroundOverlayGuardCpu& operator=(
        const PhysicalAccessBackgroundOverlayGuardCpu&) = delete;

    ~PhysicalAccessBackgroundOverlayGuardCpu() {
        context_.physical_access_background_overlay = previous_;
    }

  private:
    RsmtPhysicalLayerDemandContextCpu& context_;
    const std::map<int, double>* previous_ = nullptr;
};

inline bool buildResourceUnionViaShadowDemand(
    const ResourceUnionCpu& resources,
    const RsmtPhysicalLayerDemandContextCpu& context,
    std::map<int, double>& via_shadow_delta,
    bool retain_original_credit = true) {
    via_shadow_delta.clear();
    if (!resources.feasible) return false;
    if (f3dgr::routing_objective::config().enabled) {
        std::vector<std::pair<int, double>> cuts, shadow;
        for (const auto& via : resources.via_steps)
            cuts.push_back({IDX(std::get<0>(via.first),std::get<1>(via.first),std::get<2>(via.first)),
                            double(via.second)});
        if (context.capacity_cpu == nullptr ||
            !build_ordinary_via_shadow_union_cpu(cuts, *context.capacity_cpu, shadow))
            return false;
        if (retain_original_credit && context.initial_via_cut_images != nullptr && resources.original_net_id >= 0) {
            std::map<int,double> retained;
            if (resources.original_net_id < int(db::nets.size())) {
                std::vector<std::pair<int,double>> fixed_cuts;
                if (!collect_original_fixed_ordinary_via_cuts_cpu(resources.original_net_id,fixed_cuts))
                    return false;
                for (const auto& cut : fixed_cuts) retained[cut.first] = cut.second;
                for (int subnet : db::nets[resources.original_net_id].subnets) {
                    const auto net = context.initial_via_cut_images->find(subnet);
                    if (net == context.initial_via_cut_images->end()) continue;
                    for (const auto& cut : net->second)
                        retained[cut.first] = std::max(retained[cut.first],cut.second);
                }
            }
            const std::vector<std::pair<int,double>> retained_cuts(retained.begin(),retained.end());
            std::vector<std::pair<int,double>> retained_shadow;
            if (!build_ordinary_via_shadow_union_cpu(retained_cuts,*context.capacity_cpu,retained_shadow))
                return false;
            for (const auto& cut : cuts) retained[cut.first] = std::max(retained[cut.first],cut.second);
            if (!build_ordinary_via_shadow_union_cpu(
                    std::vector<std::pair<int,double>>(retained.begin(),retained.end()),
                    *context.capacity_cpu,shadow)) return false;
            for (const auto& edge : retained_shadow) via_shadow_delta[edge.first] -= edge.second;
        }
        for (const auto& edge : shadow) via_shadow_delta[edge.first] += edge.second;
        return true;
    }
    for (const auto& entry : resources.via_steps) {
        const int lower_l = std::get<0>(entry.first);
        const int x = std::get<1>(entry.first);
        const int y = std::get<2>(entry.first);
        const int multiplicity = entry.second;
        if (multiplicity <= 0 || lower_l < 0 || lower_l + 1 >= L ||
            !full_stack_same_die_layer_cpu(lower_l, lower_l + 1))
            return false;
        std::vector<std::pair<int, double>> raw;
        if (!context.available_via_step_area_deltas(
                lower_l, lower_l + 1, x, y, raw,
                static_cast<double>(multiplicity)))
            return false;
        for (const auto& delta : raw) {
            if (delta.first < 0 || delta.first >= TOTAL_GRID_SIZE ||
                !std::isfinite(delta.second) || delta.second < 0.0)
                return false;
            if (delta.second > 0.0)
                via_shadow_delta[delta.first] += delta.second;
        }
    }
    return true;
}

inline bool addPathToResourceUnion(
    const std::vector<int>& path,
    int net_id,
    const RsmtPhysicalLayerDemandContextCpu& context,
    ResourceUnionCpu& resources,
    bool canonical_union) {
    if (net_id >= 0 && net_id < static_cast<int>(nets.size()))
        resources.original_net_id = nets[net_id].original_net_id;
    if (path.size() < 2) return false;
    for (std::size_t segment = 1; segment < path.size(); ++segment) {
        const int a = path[segment - 1];
        const int b = path[segment];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
            b >= TOTAL_GRID_SIZE || !route_pair_geometry_legal_cpu(a, b))
            return false;
        if (a == b) continue;
        const GridCoord ca = IDX_decode(a);
        const GridCoord cb = IDX_decode(b);
        if (ca.l == cb.l) {
            if (ca.x != cb.x && ca.y != cb.y) return false;
            const double demand_factor =
                static_cast<double>(route_pair_openroad_demand_factor_cpu(
                    net_id, a, b, 1));
            auto add_wire = [&](int x, int y) {
                const int idx = context.route_edge_idx(ca.l, x, y);
                if (!context.route_edge_has_positive_capacity(idx))
                    return false;
                resources.wire_occurrences++;
                if (canonical_union) {
                    auto inserted = resources.wire_demand.emplace(
                        idx, demand_factor);
                    if (!inserted.second)
                        inserted.first->second =
                            std::max(inserted.first->second, demand_factor);
                } else {
                    resources.wire_demand[idx] += demand_factor;
                }
                return true;
            };
            if (ca.x != cb.x) {
                for (int x = std::min(ca.x, cb.x);
                     x < std::max(ca.x, cb.x); ++x)
                    if (!add_wire(x, ca.y)) return false;
            } else {
                for (int y = std::min(ca.y, cb.y);
                     y < std::max(ca.y, cb.y); ++y)
                    if (!add_wire(ca.x, y)) return false;
            }
            continue;
        }
        if (ca.x != cb.x || ca.y != cb.y ||
            rsmt_route_node_die_cpu(a) != rsmt_route_node_die_cpu(b) ||
            !rsmt_same_die_layer_interval_cpu(ca.l, cb.l))
            return false;
        for (int layer = std::min(ca.l, cb.l);
             layer < std::max(ca.l, cb.l); ++layer) {
            const auto key = std::make_tuple(layer, ca.x, ca.y);
            if (canonical_union)
                resources.via_steps.emplace(key, 1);
            else
                resources.via_steps[key] += 1;
        }
    }
    return true;
}

// MYGR_LA_PINVIA: via-stack price of the cuts lo..hi at (x,y), the same term
// evaluateResourceUnion adds per via step.  The factorized layer DAG prices
// node stacks (base_interval_cost fast path) and bend transitions without a
// ResourceUnion, so they call this to stay equal to the score_path replay
// (factorized_objective_closure) and to the general-evaluator fallback.
inline void addPinViaStackPrice(f3dgr::initial_route::Objective& result,
                                int lo, int hi, int x, int y) {
    const auto& pv = f3dgr::routing_congestion_potential::pinViaPrice();
    if (!pv.enabled) return;
    for (int lower = lo; lower < hi; ++lower) {
        if (lower < 0 || lower + 1 >= L ||
            !full_stack_same_die_layer_cpu(lower, lower + 1))
            continue;
        const double price =
            f3dgr::routing_congestion_potential::pinViaViaPrice(
                pv, IDX(lower, x, y), IDX(lower + 1, x, y));
        if (f3dgr::routing_objective::config().enabled)
            result.resource_cost_um += price / pv.pala_per_um;
        else
            result.quadratic_energy_delta += price;
    }
}

inline f3dgr::initial_route::Objective evaluateResourceUnion(
    const ResourceUnionCpu& resources,
    const RsmtPhysicalLayerDemandContextCpu& context,
    bool linearized = false) {
    using f3dgr::initial_route::Objective;
    if (!resources.feasible || context.capacity_cpu == nullptr) return {};
    Objective result = f3dgr::initial_route::zeroObjective();
    for (const auto& entry : resources.wire_demand) {
        const int idx = entry.first;
        const double added = entry.second;
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || added <= 0.0 ||
            idx >= static_cast<int>(context.capacity_cpu->size()) ||
            idx >= static_cast<int>(context.official_wire_edge_demand.size()))
            return {};
        if (context.negotiated_history != nullptr) {
            if (!std::isfinite(added) ||
                idx >= static_cast<int>(
                    context.negotiated_history->size()))
                return {};
            const double history = (*context.negotiated_history)[idx];
            if (!std::isfinite(history) || history < 0.0) return {};
            const double contribution = added * history;
            if (!std::isfinite(contribution) ||
                !std::isfinite(result.negotiated_history_load +
                               contribution))
                return {};
            result.negotiated_history_load += contribution;
            result.negotiated_wire_history_load += contribution;
        }
        const double capacity =
            std::max(0.0, static_cast<double>((*context.capacity_cpu)[idx]));
        if (capacity <= 0.001) return {};
        const double before = context.official_wire_background_demand(idx);
        f3dgr::RoutingOfficialOverflowTerms overflow_delta;
        if (!f3dgr::computeRoutingOfficialOverflowDelta(
                before, added, capacity, overflow_delta))
            return {};
        result.total_overflow_delta += overflow_delta.total();
        result.quadratic_energy_delta +=
            ((before + added) * (before + added) - before * before) /
            capacity;
        const GridCoord edge = IDX_decode(idx);
        {
            // U1: DRC potential joins the convex energy (same units as R).
            const auto& drc =
                f3dgr::routing_congestion_potential::drcPotential();
            if (drc.enabled && edge.l <= 2)
                result.quadratic_energy_delta += drc.pala_per_marker *
                    f3dgr::routing_congestion_potential::drcMarkersDelta(
                        drc, edge.l, capacity,
                        before + f3dgr::routing_congestion_potential::
                                     drcPinDemand(drc, idx),
                        added);
        }
        const int direction = full_stack_layer_dir_cpu(edge.l);
        {
            // MYGR_LA_PINVIA: low-layer metal at pin GCells (maze_rrr.hpp).
            const auto& pv = f3dgr::routing_congestion_potential::pinViaPrice();
            if (pv.enabled) {
                const double price = added *
                    f3dgr::routing_congestion_potential::pinViaWirePrice(
                        pv, IDX(edge.l, edge.x, edge.y),
                        direction == 0 ? IDX(edge.l, edge.x + 1, edge.y)
                                       : IDX(edge.l, edge.x, edge.y + 1));
                if (f3dgr::routing_objective::config().enabled)
                    result.resource_cost_um += price / pv.pala_per_um;
                else
                    result.quadratic_energy_delta += price;
            }
        }
        if (direction == 0) {
            if (edge.x < 0 ||
                edge.x >= static_cast<int>(db::x_edge_len.size()))
                return {};
            result.wirelength += static_cast<double>(db::x_edge_len[edge.x]);
        } else {
            if (edge.y < 0 ||
                edge.y >= static_cast<int>(db::y_edge_len.size()))
                return {};
            result.wirelength += static_cast<double>(db::y_edge_len[edge.y]);
        }
    }

    std::map<int, double> via_shadow_delta;
    for (const auto& entry : resources.via_steps) {
        const int lower_l = std::get<0>(entry.first);
        const int via_x = std::get<1>(entry.first);
        const int via_y = std::get<2>(entry.first);
        const int multiplicity = entry.second;
        if (multiplicity <= 0 || lower_l < 0 || lower_l + 1 >= L ||
            !full_stack_same_die_layer_cpu(lower_l, lower_l + 1))
            return {};
        result.ordinary_via_span += multiplicity;
        {
            // MYGR_LA_PINVIA: via stack through low layers at pin GCells.
            const auto& pv = f3dgr::routing_congestion_potential::pinViaPrice();
            if (pv.enabled) {
                const double price =
                    static_cast<double>(multiplicity) *
                    f3dgr::routing_congestion_potential::pinViaViaPrice(
                        pv, IDX(lower_l, via_x, via_y),
                        IDX(lower_l + 1, via_x, via_y));
                if (f3dgr::routing_objective::config().enabled)
                    result.resource_cost_um += price / pv.pala_per_um;
                else
                    result.quadratic_energy_delta += price;
            }
        }
        if (context.ordinary_via_negotiated_history != nullptr) {
            const int via_index = ordinary_via_resource_index_cpu(
                lower_l, via_x, via_y);
            if (via_index < 0 || via_index >= static_cast<int>(
                    context.ordinary_via_negotiated_history->size()))
                return {};
            const double history =
                (*context.ordinary_via_negotiated_history)[via_index];
            const double contribution =
                history * static_cast<double>(multiplicity);
            if (!std::isfinite(history) || history < 0.0 ||
                !std::isfinite(contribution) ||
                !std::isfinite(result.negotiated_history_load +
                               contribution))
                return {};
            result.negotiated_history_load += contribution;
            result.negotiated_via_history_load += contribution;
        }
    }
    // A frozen DP arc has standalone stack prices, so its replay uses the
    // same local union. Complete candidates also credit retained siblings.
    if (!buildResourceUnionViaShadowDemand(
            resources, context, via_shadow_delta, !linearized))
        return {};

    for (const auto& entry : via_shadow_delta) {
        const int idx = entry.first;
        const double added = entry.second;
        if (idx < 0 || idx >= static_cast<int>(
                context.ordinary_via_shadow_edge_demand.size()) ||
            context.capacity_cpu == nullptr ||
            idx >= static_cast<int>(context.capacity_cpu->size()))
            continue;
        const double capacity =
            std::max(0.0, static_cast<double>((*context.capacity_cpu)[idx]));
        if (capacity <= 0.001) continue;
        const double before = std::max(
            0.0, context.ordinary_via_shadow_edge_demand[idx]);
        result.via_landing_shadow_delta +=
            ((before + added) * (before + added) - before * before) /
            capacity;
    }

    if (f3dgr::routing_objective::config().enabled) {
        std::map<int, double> track_delta = via_shadow_delta;
        for (const auto& entry : resources.wire_demand)
            track_delta[entry.first] += entry.second;
        for (const auto& entry : track_delta) {
            const int idx = entry.first;
            if (idx < 0 || idx >= static_cast<int>(context.capacity_cpu->size()))
                return {};
            const double cap = std::max(0.0, double((*context.capacity_cpu)[idx]));
            const double before = context.official_wire_background_demand(idx) +
                (idx < static_cast<int>(context.ordinary_via_shadow_edge_demand.size())
                     ? std::max(0.0, context.ordinary_via_shadow_edge_demand[idx]) : 0.0);
            const double energy = f3dgr::initial_route::resourceAdditionCostUm(
                cap, before, entry.second, linearized);
            if (!std::isfinite(energy)) return {};
            result.resource_cost_um += energy;
        }
    }

    if (context.physical_access_search_enabled) {
        const auto& access_demand =
            context.physical_access_demand_for_read();
        const auto& access_capacity =
            context.physical_access_capacity_for_read();
        if (access_demand.size() !=
                static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
            access_capacity.size() !=
                static_cast<std::size_t>(TOTAL_GRID_SIZE))
            return {};
        ResourceUnionCpu empty;
        std::vector<std::pair<int, double>> access_wire_additions;
        std::vector<std::pair<int, double>> access_via_additions;
        std::map<int, double> access_cell_additions;
        if (!buildResourceUnionPhysicalDeltas(
                empty, resources, access_wire_additions,
                access_via_additions) ||
            !build_physical_access_cell_deltas_cpu(
                access_wire_additions, access_via_additions,
                access_cell_additions))
            return {};
        for (const auto& entry : access_cell_additions) {
            if (entry.first < 0 || entry.first >= TOTAL_GRID_SIZE ||
                !std::isfinite(entry.second) || entry.second < 0.0)
                return {};
            double before = access_demand[entry.first];
            if (context.physical_access_background_overlay != nullptr) {
                const auto overlay =
                    context.physical_access_background_overlay->find(
                        entry.first);
                if (overlay !=
                    context.physical_access_background_overlay->end())
                    before += overlay->second;
            }
            const double capacity = access_capacity[entry.first];
            const double tolerance = 1.0e-9 * std::max(
                1.0, std::max(std::fabs(before),
                              std::fabs(entry.second)));
            if (before < 0.0 && before >= -tolerance) before = 0.0;
            const double after = before + entry.second;
            if (!std::isfinite(before) || before < 0.0 ||
                !std::isfinite(after) || after < 0.0 ||
                !std::isfinite(capacity) || capacity < 0.0)
                return {};
            // Search uses one frozen, net-ripped gradient.  New-hotspot and
            // exact-excess ownership stay in the complete-candidate commit
            // gate because either quantity is non-additive when several
            // segments jointly touch one cell.
            const double price =
                f3dgr::physicalAccessLinearizedAdditionPrice(
                    before, entry.second, capacity);
            if (!std::isfinite(price)) return {};
            result.physical_access_energy_delta += price;
            if (context.physical_access_negotiated_history != nullptr) {
                if (entry.first >= static_cast<int>(
                        context.physical_access_negotiated_history->size()))
                    return {};
                const double history =
                    (*context.physical_access_negotiated_history)[entry.first];
                const double history_contribution = history * entry.second;
                if (!std::isfinite(history) || history < 0.0 ||
                    !std::isfinite(history_contribution) ||
                    !std::isfinite(result.negotiated_history_load +
                                   history_contribution))
                    return {};
                result.negotiated_history_load += history_contribution;
                result.negotiated_access_history_load +=
                    history_contribution;
            }
        }
        if (!std::isfinite(result.physical_access_excess_delta) ||
            !std::isfinite(result.physical_access_energy_delta))
            return {};
    }
    return result;
}

inline f3dgr::initial_route::Objective evaluatePaths(
    const std::vector<std::vector<int>>& paths,
    int net_id,
    const RsmtPhysicalLayerDemandContextCpu& context,
    bool canonical_union,
    unsigned long long* wire_edges = nullptr,
    std::uint64_t* replayed_paths = nullptr,
    bool* work_saturated = nullptr,
    bool linearized = false,
    ResourceUnionReplayCountsCpu* replay_counts = nullptr) {
    if (replay_counts != nullptr) *replay_counts = {};
    ResourceUnionCpu resources;
    for (const auto& path : paths) {
        if (replayed_paths != nullptr && work_saturated != nullptr)
            f3dgr::initial_route::recordDeterministicWork(
                *replayed_paths, *work_saturated);
        if (!addPathToResourceUnion(path, net_id, context,
                                    resources, canonical_union))
            return {};
    }
    if (wire_edges != nullptr)
        *wire_edges = static_cast<unsigned long long>(
            resources.wire_demand.size());
    if (replay_counts != nullptr) {
        replay_counts->wire_occurrences = resources.wire_occurrences;
        replay_counts->complete = true;
    }
    return evaluateResourceUnion(resources, context, linearized);
}

// Complete alternatives use the same net-ripped wire/via-track background.
// This is available to Physical Pattern before the Maze global shadow cache
// exists, and preserves same-net canonical unions on both sides.
inline double canonicalReplacementCostUm(
    const f3dgr::canonical_net::CanonicalNetResourceImage& before,
    const f3dgr::canonical_net::CanonicalNetResourceImage& after,
    const RsmtPhysicalLayerDemandContextCpu& net_ripped_context,
    double hbt_hinge_delta, double timing_delta_ps = 0.0) {
    auto objective = [&](const auto& image) {
        ResourceUnionCpu resources;
        if (!image.valid()) return f3dgr::initial_route::Objective{};
        for (const auto& wire : image.wireDemand()) {
            const int idx = net_ripped_context.route_edge_idx(
                wire.first.layer, wire.first.x, wire.first.y);
            if (idx < 0) return f3dgr::initial_route::Objective{};
            resources.wire_demand.emplace(idx, wire.second);
        }
        for (const auto& via : image.ordinaryViaDemand()) {
            const double count = via.second;
            if (!std::isfinite(count) || count < 0.0 ||
                count > INT_MAX || std::fabs(count - std::round(count)) > 1.0e-9)
                return f3dgr::initial_route::Objective{};
            resources.via_steps.emplace(
                std::make_tuple(via.first.lower_layer, via.first.x, via.first.y),
                static_cast<int>(std::llround(count)));
        }
        return evaluateResourceUnion(resources, net_ripped_context);
    };
    const auto old = objective(before), next = objective(after);
    if (!old.feasible || !next.feasible)
        return std::numeric_limits<double>::quiet_NaN();
    return f3dgr::routing_objective::candidateCostUm(
        next.wirelength - old.wirelength,
        double(next.ordinary_via_span - old.ordinary_via_span),
        next.resource_cost_um - old.resource_cost_um,
        timing_delta_ps, hbt_hinge_delta);
}

inline void appendPathPairs(const std::vector<int>& path,
                            std::vector<std::pair<int, int>>& pairs) {
    for (std::size_t i = 1; i < path.size(); ++i) {
        if (path[i - 1] == path[i]) continue;
        pairs.push_back({path[i - 1], path[i]});
    }
}

inline bool appendHardAnchor(SeedNodeCpu& node, int layer) {
    if (layer < 0 || layer >= L || three_d_layer_to_die == nullptr ||
        three_d_layer_to_die[layer] != node.die)
        return false;
    node.hard_anchor_layers.push_back(layer);
    std::sort(node.hard_anchor_layers.begin(),
              node.hard_anchor_layers.end());
    node.hard_anchor_layers.erase(
        std::unique(node.hard_anchor_layers.begin(),
                    node.hard_anchor_layers.end()),
        node.hard_anchor_layers.end());
    return true;
}

inline bool hbtCandidateFromTransferAnchor(
    const Stage3PairedHbtTransferAnchorCpu& anchor,
    net::HBTEdgeCandidate& candidate) {
    if (anchor.lower < 0 || anchor.upper < 0 ||
        anchor.lower >= TOTAL_GRID_SIZE ||
        anchor.upper >= TOTAL_GRID_SIZE)
        return false;
    const GridCoord lower = IDX_decode(anchor.lower);
    const GridCoord upper = IDX_decode(anchor.upper);
    if (lower.l + 1 != upper.l ||
        !isDieCrossingAdjacent(lower.l, upper.l))
        return false;
    candidate = {};
    candidate.lower_l = lower.l;
    candidate.upper_l = upper.l;
    candidate.x = lower.x;
    candidate.y = lower.y;
    candidate.upper_x = upper.x;
    candidate.upper_y = upper.y;
    candidate.pos2D = XY_KEY(lower.x, lower.y);
    candidate.upper_pos2D = XY_KEY(upper.x, upper.y);
    candidate.cost = anchor.placement_score;
    candidate.materialize = true;
    return normalize_hbt_candidate_cpu(candidate);
}

// Replace one same-die seed-tree edge by the exact five-part metal-sharing
// chain
//
//   route endpoint -> HBT -> borrowed-die wire -> HBT -> route endpoint.
//
// The four HBT endpoints are hard layer anchors.  The returned object is only
// a candidate topology: solve_whole_net_seed_topology_cpu() still assigns all
// physical wire/via paths and the caller compares complete canonical resource
// images.  This helper therefore never accepts a candidate using the H3D
// placement score itself.
inline BorrowedScaffoldCpu buildBorrowedScaffold(
    const std::vector<SeedNodeCpu>& base_nodes,
    const std::vector<SeedEdgeCpu>& base_edges,
    int replaced_edge_id,
    const Stage3PairedHbtTransferAnchorCpu& enter,
    const Stage3PairedHbtTransferAnchorCpu& leave) {
    BorrowedScaffoldCpu out;
    if (three_d_layer_to_die == nullptr || replaced_edge_id < 0 ||
        replaced_edge_id >= static_cast<int>(base_edges.size()) ||
        enter.optimal_pair_id < 0 ||
        enter.optimal_pair_id != leave.optimal_pair_id ||
        enter.optimal_region_role != 0 ||
        leave.optimal_region_role != 1)
        return out;
    const SeedEdgeCpu& replaced = base_edges[replaced_edge_id];
    if (replaced.fixed_hbt || replaced.a < 0 || replaced.b < 0 ||
        replaced.a >= static_cast<int>(base_nodes.size()) ||
        replaced.b >= static_cast<int>(base_nodes.size()))
        return out;
    const int route_die = base_nodes[replaced.a].die;
    if (route_die < 0 || base_nodes[replaced.b].die != route_die)
        return out;

    const int enter_route =
        stage3_transfer_anchor_node_for_die_cpu(enter, route_die);
    const int enter_borrowed =
        stage3_transfer_anchor_other_node_for_die_cpu(enter, route_die);
    const int leave_route =
        stage3_transfer_anchor_node_for_die_cpu(leave, route_die);
    const int leave_borrowed =
        stage3_transfer_anchor_other_node_for_die_cpu(leave, route_die);
    if (enter_route < 0 || enter_borrowed < 0 || leave_route < 0 ||
        leave_borrowed < 0 || enter_route == leave_route ||
        enter_borrowed == leave_borrowed)
        return out;
    const GridCoord enter_route_gc = IDX_decode(enter_route);
    const GridCoord enter_borrowed_gc = IDX_decode(enter_borrowed);
    const GridCoord leave_route_gc = IDX_decode(leave_route);
    const GridCoord leave_borrowed_gc = IDX_decode(leave_borrowed);
    const int borrowed_die = three_d_layer_to_die[enter_borrowed_gc.l];
    if (three_d_layer_to_die[enter_route_gc.l] != route_die ||
        three_d_layer_to_die[leave_route_gc.l] != route_die ||
        borrowed_die < 0 || borrowed_die == route_die ||
        three_d_layer_to_die[leave_borrowed_gc.l] != borrowed_die)
        return out;

    out.nodes = base_nodes;
    out.edges.reserve(base_edges.size() + 4);
    for (int edge_id = 0; edge_id < static_cast<int>(base_edges.size());
         ++edge_id) {
        if (edge_id != replaced_edge_id)
            out.edges.push_back(base_edges[edge_id]);
    }

    std::map<std::tuple<int, int, int>, int> node_by_coordinate;
    for (int node_id = 0; node_id < static_cast<int>(out.nodes.size());
         ++node_id) {
        const SeedNodeCpu& node = out.nodes[node_id];
        if (!node_by_coordinate.emplace(
                std::make_tuple(node.die, node.x, node.y), node_id).second)
            return {};
    }
    auto add_scaffold_node = [&](int encoded,
                                 int permitted_existing) -> int {
        if (encoded < 0 || encoded >= TOTAL_GRID_SIZE) return -1;
        const GridCoord gc = IDX_decode(encoded);
        const int die = three_d_layer_to_die[gc.l];
        const auto key = std::make_tuple(die, gc.x, gc.y);
        const auto found = node_by_coordinate.find(key);
        if (found != node_by_coordinate.end()) {
            if (found->second != permitted_existing) return -1;
            return appendHardAnchor(out.nodes[found->second], gc.l)
                ? found->second : -1;
        }
        SeedNodeCpu node;
        node.die = die;
        node.x = gc.x;
        node.y = gc.y;
        node.seed_layer = gc.l;
        node.stable_id = coordinateKey(die, gc.x, gc.y);
        if (!appendHardAnchor(node, gc.l)) return -1;
        const int node_id = static_cast<int>(out.nodes.size());
        out.nodes.push_back(std::move(node));
        node_by_coordinate.emplace(key, node_id);
        return node_id;
    };

    const int enter_route_node =
        add_scaffold_node(enter_route, replaced.a);
    const int enter_borrowed_node =
        add_scaffold_node(enter_borrowed, -1);
    const int leave_borrowed_node =
        add_scaffold_node(leave_borrowed, -1);
    const int leave_route_node =
        add_scaffold_node(leave_route, replaced.b);
    if (enter_route_node < 0 || enter_borrowed_node < 0 ||
        leave_borrowed_node < 0 || leave_route_node < 0 ||
        enter_route_node == leave_route_node ||
        enter_borrowed_node == leave_borrowed_node)
        return {};

    const std::uint64_t pair_signature = stableWords(
        {UINT64_C(0x42525257), replaced.stable_id,
         static_cast<std::uint64_t>(enter.optimal_pair_id + 1),
         static_cast<std::uint64_t>(enter.lower + 1),
         static_cast<std::uint64_t>(leave.lower + 1)});
    auto append_planar = [&](int a, int b, int seed_layer,
                             std::uint64_t role) -> bool {
        if (a == b) return true;
        if (a < 0 || b < 0 || a >= static_cast<int>(out.nodes.size()) ||
            b >= static_cast<int>(out.nodes.size()) ||
            out.nodes[a].die != out.nodes[b].die)
            return false;
        SeedEdgeCpu edge;
        edge.a = a;
        edge.b = b;
        edge.seed_layer = seed_layer;
        edge.stable_id = stableWords(
            {pair_signature, UINT64_C(0x504c414e), role,
             std::min(out.nodes[a].stable_id, out.nodes[b].stable_id),
             std::max(out.nodes[a].stable_id, out.nodes[b].stable_id)});
        out.edges.push_back(edge);
        return true;
    };
    auto append_hbt = [&](int a, int b, int encoded_a, int encoded_b,
                          std::uint64_t role) -> bool {
        if (a < 0 || b < 0 || a == b ||
            a >= static_cast<int>(out.nodes.size()) ||
            b >= static_cast<int>(out.nodes.size()))
            return false;
        const GridCoord ca = IDX_decode(encoded_a);
        const GridCoord cb = IDX_decode(encoded_b);
        SeedEdgeCpu edge;
        edge.fixed_hbt = true;
        edge.a = a;
        edge.b = b;
        edge.layer_at_a = ca.l;
        edge.layer_at_b = cb.l;
        edge.stable_id = stableWords(
            {pair_signature, UINT64_C(0x484254), role,
             static_cast<std::uint64_t>(std::min(encoded_a, encoded_b) + 1),
             static_cast<std::uint64_t>(std::max(encoded_a, encoded_b) + 1)});
        out.edges.push_back(edge);
        return true;
    };
    if (!append_planar(replaced.a, enter_route_node,
                       replaced.seed_layer, UINT64_C(0)) ||
        !append_hbt(enter_route_node, enter_borrowed_node,
                    enter_route, enter_borrowed, UINT64_C(1)) ||
        !append_planar(enter_borrowed_node, leave_borrowed_node,
                       enter_borrowed_gc.l, UINT64_C(2)) ||
        !append_hbt(leave_borrowed_node, leave_route_node,
                    leave_borrowed, leave_route, UINT64_C(3)) ||
        !append_planar(leave_route_node, replaced.b,
                       replaced.seed_layer, UINT64_C(4)))
        return {};
    if (out.edges.size() + 1 != out.nodes.size()) return {};

    net::HBTEdgeCandidate enter_hbt;
    net::HBTEdgeCandidate leave_hbt;
    if (!hbtCandidateFromTransferAnchor(enter, enter_hbt) ||
        !hbtCandidateFromTransferAnchor(leave, leave_hbt) ||
        hbt_candidate_site_idx_cpu(enter_hbt) ==
            hbt_candidate_site_idx_cpu(leave_hbt))
        return {};
    out.hbt_edges = {enter_hbt, leave_hbt};
    out.stable_id = pair_signature;
    out.valid = true;
    return out;
}

// Recover the optional same-die base tree underlying a previously selected
// two-HBT metal-sharing detour.  The transformation is intentionally strict:
// exactly two fixed HBT edges must bound one pin-free borrowed-die component,
// and deleting that component plus reconnecting the two route-die endpoints
// must still produce a tree.  Mandatory multi-die nets therefore fail closed
// instead of being mistaken for a removable 2-to-0 candidate.
inline bool collapseOptionalBorrowedScaffold(
    const std::vector<SeedNodeCpu>& input_nodes,
    const std::vector<SeedEdgeCpu>& input_edges,
    std::vector<SeedNodeCpu>& output_nodes,
    std::vector<SeedEdgeCpu>& output_edges) {
    output_nodes.clear();
    output_edges.clear();
    if (three_d_layer_to_die == nullptr || input_nodes.empty()) return false;

    int route_die = -1;
    for (const SeedNodeCpu& node : input_nodes) {
        if (!node.is_pin) continue;
        if (route_die < 0) route_die = node.die;
        if (node.die != route_die) return false;
    }
    if (route_die < 0) return false;

    std::vector<int> hbt_edges;
    std::vector<int> route_endpoints;
    for (int edge_id = 0; edge_id < static_cast<int>(input_edges.size());
         ++edge_id) {
        const SeedEdgeCpu& edge = input_edges[edge_id];
        if (!edge.fixed_hbt) continue;
        if (edge.a < 0 || edge.b < 0 ||
            edge.a >= static_cast<int>(input_nodes.size()) ||
            edge.b >= static_cast<int>(input_nodes.size()))
            return false;
        const bool a_route = input_nodes[edge.a].die == route_die;
        const bool b_route = input_nodes[edge.b].die == route_die;
        if (a_route == b_route) return false;
        hbt_edges.push_back(edge_id);
        route_endpoints.push_back(a_route ? edge.a : edge.b);
    }
    if (hbt_edges.size() != 2 || route_endpoints[0] == route_endpoints[1])
        return false;
    for (const SeedNodeCpu& node : input_nodes)
        if (node.die != route_die && node.is_pin) return false;

    std::vector<int> remap(input_nodes.size(), -1);
    for (int old = 0; old < static_cast<int>(input_nodes.size()); ++old) {
        if (input_nodes[old].die != route_die) continue;
        remap[old] = static_cast<int>(output_nodes.size());
        output_nodes.push_back(input_nodes[old]);
    }
    if (output_nodes.size() < 2) return false;
    // The route-side layers of the removed HBTs were legalization anchors,
    // not physical terminals.  Keeping them would make 2->0 and 2->2 solve a
    // fictitious fixed-layer problem.  A coincident real pin still owns its
    // anchor and is therefore preserved.
    for (int ordinal = 0; ordinal < 2; ++ordinal) {
        const SeedEdgeCpu& hbt = input_edges[hbt_edges[ordinal]];
        const int endpoint = route_endpoints[ordinal];
        const int mapped = endpoint >= 0 &&
                endpoint < static_cast<int>(remap.size())
            ? remap[endpoint] : -1;
        if (mapped < 0 || mapped >= static_cast<int>(output_nodes.size()))
            return false;
        if (output_nodes[mapped].is_pin) continue;
        const int removed_layer = hbt.a == endpoint
            ? hbt.layer_at_a : hbt.layer_at_b;
        auto& anchors = output_nodes[mapped].hard_anchor_layers;
        anchors.erase(std::remove(anchors.begin(), anchors.end(),
                                  removed_layer),
                      anchors.end());
    }
    for (const SeedEdgeCpu& edge : input_edges) {
        if (edge.fixed_hbt) continue;
        const bool keep_a = edge.a >= 0 &&
            edge.a < static_cast<int>(remap.size()) && remap[edge.a] >= 0;
        const bool keep_b = edge.b >= 0 &&
            edge.b < static_cast<int>(remap.size()) && remap[edge.b] >= 0;
        if (keep_a != keep_b) return false;
        if (!keep_a) continue;
        SeedEdgeCpu kept = edge;
        kept.a = remap[edge.a];
        kept.b = remap[edge.b];
        output_edges.push_back(std::move(kept));
    }

    SeedEdgeCpu replacement;
    replacement.a = remap[route_endpoints[0]];
    replacement.b = remap[route_endpoints[1]];
    if (replacement.a < 0 || replacement.b < 0 ||
        replacement.a == replacement.b)
        return false;
    const SeedEdgeCpu& first_hbt = input_edges[hbt_edges[0]];
    const SeedEdgeCpu& second_hbt = input_edges[hbt_edges[1]];
    replacement.seed_layer = first_hbt.a == route_endpoints[0]
        ? first_hbt.layer_at_a : first_hbt.layer_at_b;
    replacement.stable_id = stableWords(
        {UINT64_C(0x434f4c4c41505345), first_hbt.stable_id,
         second_hbt.stable_id,
         std::min(input_nodes[route_endpoints[0]].stable_id,
                  input_nodes[route_endpoints[1]].stable_id),
         std::max(input_nodes[route_endpoints[0]].stable_id,
                  input_nodes[route_endpoints[1]].stable_id)});
    output_edges.push_back(replacement);
    if (output_edges.size() + 1 != output_nodes.size()) {
        output_nodes.clear();
        output_edges.clear();
        return false;
    }
    return true;
}

struct ForecastPlanarRelationCpu {
    int die = -1;
    int x0 = -1;
    int y0 = -1;
    int x1 = -1;
    int y1 = -1;
    int seed_layer = -1;
};

struct ForecastLegLayerCpu {
    int layer = -1;
    double harmonic_capacity = 0.0;
    double demand_factor = 0.0;
    std::vector<int> physical_edges;
};

struct ForecastLegSupportCpu {
    std::vector<ForecastLegLayerCpu> layers;
};

inline ForecastLegSupportCpu buildForecastLegSupport(
    int seed_layer,
    int direction,
    int x0,
    int y0,
    int x1,
    int y1,
    int net_id,
    const RsmtPhysicalLayerDemandContextCpu& context) {
    ForecastLegSupportCpu result;
    if (seed_layer < 0 || seed_layer >= L || direction < 0 ||
        direction > 1 || net_id < 0 ||
        (direction == 0 && (y0 != y1 || x0 == x1)) ||
        (direction == 1 && (x0 != x1 || y0 == y1)))
        return result;
    const std::vector<int> layers =
        rsmt_layers_for_dir_same_die_cpu(seed_layer, direction);
    for (int layer : layers) {
        if (!IDX_in_bounds(layer, x0, y0) ||
            !IDX_in_bounds(layer, x1, y1))
            continue;
        ForecastLegLayerCpu candidate;
        candidate.layer = layer;
        long double inverse_capacity_sum = 0.0L;
        int exact_demand_factor = -1;
        bool supported = true;
        auto add_edge = [&](int x, int y, int nx, int ny) {
            const int idx = context.route_edge_idx(layer, x, y);
            if (!context.route_edge_has_positive_capacity(idx) ||
                context.capacity_cpu == nullptr || idx < 0 ||
                idx >= static_cast<int>(context.capacity_cpu->size())) {
                supported = false;
                return;
            }
            const double capacity =
                static_cast<double>((*context.capacity_cpu)[idx]);
            if (!(capacity > 0.0) || !std::isfinite(capacity)) {
                supported = false;
                return;
            }
            const int a = IDX(layer, x, y);
            const int b = IDX(layer, nx, ny);
            const int factor = static_cast<int>(
                route_pair_openroad_demand_factor_cpu(
                    net_id, a, b, 1));
            if (factor <= 0 ||
                (exact_demand_factor >= 0 &&
                 factor != exact_demand_factor)) {
                supported = false;
                return;
            }
            exact_demand_factor = factor;
            inverse_capacity_sum += 1.0L / capacity;
            candidate.physical_edges.push_back(idx);
        };
        if (direction == 0) {
            const int lo = std::min(x0, x1);
            const int hi = std::max(x0, x1);
            for (int x = lo; x < hi && supported; ++x)
                add_edge(x, y0, x + 1, y0);
        } else {
            const int lo = std::min(y0, y1);
            const int hi = std::max(y0, y1);
            for (int y = lo; y < hi && supported; ++y)
                add_edge(x0, y, x0, y + 1);
        }
        if (!supported || candidate.physical_edges.empty() ||
            exact_demand_factor <= 0 ||
            !(inverse_capacity_sum > 0.0L) ||
            !std::isfinite(inverse_capacity_sum))
            continue;
        candidate.harmonic_capacity =
            static_cast<double>(1.0L / inverse_capacity_sum);
        candidate.demand_factor =
            static_cast<double>(exact_demand_factor);
        if (!(candidate.harmonic_capacity > 0.0) ||
            !std::isfinite(candidate.harmonic_capacity))
            continue;
        result.layers.push_back(std::move(candidate));
    }
    std::sort(result.layers.begin(), result.layers.end(),
              [](const ForecastLegLayerCpu& lhs,
                 const ForecastLegLayerCpu& rhs) {
                  return lhs.layer < rhs.layer;
              });
    return result;
}

inline std::vector<f3dgr::initial_route_forecast::ParallelResource>
forecastParallelResources(const ForecastLegSupportCpu& support) {
    using f3dgr::initial_route_forecast::ParallelResource;
    std::vector<ParallelResource> resources;
    resources.reserve(support.layers.size());
    for (const ForecastLegLayerCpu& layer : support.layers) {
        resources.push_back({layer.layer, layer.harmonic_capacity,
                             layer.demand_factor});
    }
    return resources;
}

inline std::vector<f3dgr::initial_route_forecast::JointPairSupport>
buildForecastJointPairSupport(
    const ForecastLegSupportCpu& first,
    const ForecastLegSupportCpu& second,
    int x0,
    int y0,
    int x1,
    int y1,
    int first_direction,
    int net_id,
    const RsmtPhysicalLayerDemandContextCpu& context) {
    using f3dgr::initial_route_forecast::JointPairSupport;
    std::vector<JointPairSupport> result;
    if (first.layers.empty() || second.layers.empty() ||
        first_direction < 0 || first_direction > 1)
        return result;
    std::vector<int> path;
    for (const ForecastLegLayerCpu& lhs : first.layers) {
        for (const ForecastLegLayerCpu& rhs : second.layers) {
            if (!build_rsmt_l_path_cpu(
                    lhs.layer, rhs.layer, x0, y0, x1, y1,
                    first_direction, path))
                continue;
            // Reuse the exact materializer's path feasibility authority.  In
            // addition to L geometry and same-die interval legality this
            // checks every physical wire edge and the bend via landing shadow.
            // Endpoint/sibling intervals remain a documented tree-edge
            // relaxation and are not claimed to be a whole-tree expectation.
            const std::vector<std::vector<int>> one_path = {path};
            if (!evaluatePaths(one_path, net_id, context, true, nullptr)
                     .feasible)
                continue;
            result.push_back({lhs.layer, rhs.layer});
        }
    }
    return result;
}

inline bool appendForecastLegMarginals(
    const ForecastLegSupportCpu& support,
    const std::vector<f3dgr::initial_route_forecast::AllocationEntry>&
        marginals,
    std::vector<f3dgr::initial_route_forecast::EdgeContribution>&
        contributions,
    WholeNetInitialRouteForecastBuildStatsCpu& stats) {
    if (marginals.size() != support.layers.size())
        return false;
    for (const auto& entry : marginals) {
        auto found = std::lower_bound(
            support.layers.begin(), support.layers.end(), entry.edge_index,
            [](const ForecastLegLayerCpu& layer, int value) {
                return layer.layer < value;
            });
        if (found == support.layers.end() ||
            found->layer != entry.edge_index ||
            std::fabs(found->demand_factor - entry.demand_factor) >
                static_cast<double>(
                    f3dgr::initial_route_forecast::roundoffTolerance(
                        entry.demand_factor)))
            return false;
        if (entry.probability == 0.0) continue;
        if (!std::isfinite(entry.probability) ||
            entry.probability < 0.0 ||
            entry.probability >
                1.0 + static_cast<double>(
                    f3dgr::initial_route_forecast::roundoffTolerance(1.0L)))
            return false;
        stats.supported_layer_legs++;
        for (int edge_index : found->physical_edges) {
            contributions.push_back(
                {edge_index, entry.probability, entry.demand_factor});
            stats.physical_edge_contributions++;
        }
    }
    return true;
}

inline bool appendForecastLegContributions(
    const ForecastLegSupportCpu& support,
    double probability_mass,
    std::vector<f3dgr::initial_route_forecast::EdgeContribution>&
        contributions,
    WholeNetInitialRouteForecastBuildStatsCpu& stats) {
    const auto allocation =
        f3dgr::initial_route_forecast::allocateCapacityOptimal(
            forecastParallelResources(support), probability_mass);
    return allocation.feasible && appendForecastLegMarginals(
        support, allocation.entries, contributions, stats);
}

inline bool appendForecastJointContributions(
    const ForecastLegSupportCpu& first,
    const ForecastLegSupportCpu& second,
    const std::vector<f3dgr::initial_route_forecast::JointPairSupport>&
        legal_pairs,
    double probability_mass,
    std::vector<f3dgr::initial_route_forecast::EdgeContribution>&
        contributions,
    WholeNetInitialRouteForecastBuildStatsCpu& stats) {
    const auto allocation =
        f3dgr::initial_route_forecast::allocateJointCapacityOptimal(
            forecastParallelResources(first),
            forecastParallelResources(second), legal_pairs,
            probability_mass);
    if (!allocation.feasible || !allocation.converged) {
        std::fprintf(
            stderr,
            "[3d-initial-wire-forecast] fail_closed=1 reason=joint_solver pairs=%zu mass=%.12g iterations=%zu normalized_kkt_gap=%.12Lg\n",
            legal_pairs.size(), probability_mass,
            allocation.iterations, allocation.optimality_gap);
        return false;
    }
    stats.joint_pair_candidates += legal_pairs.size();
    stats.joint_solver_iterations += allocation.iterations;
    stats.joint_solver_max_iterations = std::max(
        stats.joint_solver_max_iterations,
        static_cast<unsigned long long>(allocation.iterations));
    if (allocation.complete_bipartite_support)
        stats.joint_complete_supports++;
    else
        stats.joint_incomplete_supports++;
    return appendForecastLegMarginals(
               first, allocation.first_marginals,
               contributions, stats) &&
           appendForecastLegMarginals(
               second, allocation.second_marginals,
               contributions, stats);
}

}  // namespace initial_route_detail

namespace initial_scaffold_layer_dag =
    f3dgr::initial_planar_scaffold::layer_dag;

static inline bool build_whole_net_initial_wire_forecast_cpu(
    const net &n,
    int assigned_node_count,
    bool use_assigned_tree,
    const RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    int net_id,
    f3dgr::initial_route_forecast::SparseForecast &forecast,
    WholeNetInitialRouteForecastBuildStatsCpu &build_stats) {
    using namespace initial_route_detail;
    using f3dgr::initial_route_forecast::EdgeContribution;
    forecast = {};
    build_stats = {};
    if (layer_ctx == nullptr || !layer_ctx->ready() ||
        layer_ctx->capacity_cpu == nullptr ||
        three_d_layer_to_die == nullptr || net_id < 0)
        return false;

    std::map<std::tuple<int, int, int, int, int>,
             ForecastPlanarRelationCpu> relations;
    auto add_relation = [&](int seed_layer,
                            int x0,
                            int y0,
                            int x1,
                            int y1) {
        if (seed_layer < 0 || seed_layer >= L ||
            !IDX_in_bounds(seed_layer, x0, y0) ||
            !IDX_in_bounds(seed_layer, x1, y1))
            return false;
        if (x0 == x1 && y0 == y1) return true;
        const int die = three_d_layer_to_die[seed_layer];
        if (std::tie(x1, y1) < std::tie(x0, y0)) {
            std::swap(x0, x1);
            std::swap(y0, y1);
        }
        const auto key = std::make_tuple(die, x0, y0, x1, y1);
        auto inserted = relations.emplace(
            key, ForecastPlanarRelationCpu{
                     die, x0, y0, x1, y1, seed_layer});
        if (!inserted.second)
            inserted.first->second.seed_layer = std::min(
                inserted.first->second.seed_layer, seed_layer);
        return true;
    };

    if (use_assigned_tree) {
        if (assigned_node_count <= 0 ||
            static_cast<int>(n.rsmt.size()) <= assigned_node_count ||
            static_cast<int>(n.rsmt.back().size()) != assigned_node_count)
            return false;
        for (int u = 0; u < assigned_node_count; ++u) {
            const int source_node = n.rsmt.back()[u];
            if (source_node < 0 || source_node >= TOTAL_GRID_SIZE)
                return false;
            const GridCoord source = IDX_decode(source_node);
            for (int v : n.rsmt[u]) {
                if (v <= u || v < 0 || v >= assigned_node_count)
                    continue;
                const int target_node = n.rsmt.back()[v];
                if (target_node < 0 || target_node >= TOTAL_GRID_SIZE)
                    return false;
                const GridCoord target = IDX_decode(target_node);
                if (three_d_layer_to_die[source.l] !=
                    three_d_layer_to_die[target.l])
                    continue;
                if (!add_relation(std::min(source.l, target.l),
                                  source.x, source.y,
                                  target.x, target.y))
                    return false;
            }
        }
    } else {
        for (const auto& layer_edges : n.layer_rsmt_edges) {
            for (const auto& edge : layer_edges) {
                if (!add_relation(edge.route_l,
                                  XY_KEY_x(edge.u2d),
                                  XY_KEY_y(edge.u2d),
                                  XY_KEY_x(edge.v2d),
                                  XY_KEY_y(edge.v2d)))
                    return false;
            }
        }
    }

    std::vector<EdgeContribution> contributions;
    for (const auto& relation_entry : relations) {
        const ForecastPlanarRelationCpu& relation = relation_entry.second;
        build_stats.planar_relations++;
        if (relation.x0 == relation.x1 || relation.y0 == relation.y1) {
            build_stats.straight_relations++;
            const int direction = relation.x0 != relation.x1 ? 0 : 1;
            const ForecastLegSupportCpu support = buildForecastLegSupport(
                relation.seed_layer, direction,
                relation.x0, relation.y0,
                relation.x1, relation.y1,
                net_id, *layer_ctx);
            if (support.layers.empty() ||
                !appendForecastLegContributions(
                    support, 1.0, contributions, build_stats))
                return false;
            build_stats.supported_orientations++;
            continue;
        }

        build_stats.diagonal_relations++;
        struct OrientationSupportCpu {
            ForecastLegSupportCpu first;
            ForecastLegSupportCpu second;
            std::vector<
                f3dgr::initial_route_forecast::JointPairSupport>
                legal_pairs;
            bool feasible = false;
        } orientation[2];

        // Horizontal then vertical.
        orientation[0].first = buildForecastLegSupport(
            relation.seed_layer, 0,
            relation.x0, relation.y0,
            relation.x1, relation.y0,
            net_id, *layer_ctx);
        orientation[0].second = buildForecastLegSupport(
            relation.seed_layer, 1,
            relation.x1, relation.y0,
            relation.x1, relation.y1,
            net_id, *layer_ctx);
        orientation[0].legal_pairs = buildForecastJointPairSupport(
            orientation[0].first, orientation[0].second,
            relation.x0, relation.y0, relation.x1, relation.y1,
            0, net_id, *layer_ctx);
        orientation[0].feasible =
            !orientation[0].legal_pairs.empty();

        // Vertical then horizontal.
        orientation[1].first = buildForecastLegSupport(
            relation.seed_layer, 1,
            relation.x0, relation.y0,
            relation.x0, relation.y1,
            net_id, *layer_ctx);
        orientation[1].second = buildForecastLegSupport(
            relation.seed_layer, 0,
            relation.x0, relation.y1,
            relation.x1, relation.y1,
            net_id, *layer_ctx);
        orientation[1].legal_pairs = buildForecastJointPairSupport(
            orientation[1].first, orientation[1].second,
            relation.x0, relation.y0, relation.x1, relation.y1,
            1, net_id, *layer_ctx);
        orientation[1].feasible =
            !orientation[1].legal_pairs.empty();

        const int feasible_orientations =
            static_cast<int>(orientation[0].feasible) +
            static_cast<int>(orientation[1].feasible);
        if (feasible_orientations == 0) return false;
        build_stats.supported_orientations += feasible_orientations;
        build_stats.suppressed_orientations +=
            2 - feasible_orientations;
        const double orientation_mass =
            1.0 / static_cast<double>(feasible_orientations);
        for (const OrientationSupportCpu& candidate : orientation) {
            if (!candidate.feasible) continue;
            if (!appendForecastJointContributions(
                    candidate.first, candidate.second,
                    candidate.legal_pairs, orientation_mass,
                    contributions, build_stats))
                return false;
        }
    }

    if (relations.empty()) {
        forecast.feasible = true;
        return true;
    }
    if (contributions.empty()) return false;
    forecast = f3dgr::initial_route_forecast::canonicalMaxUnion(
        std::move(contributions));
    if (!forecast.feasible) return false;
    build_stats.canonical_edges = forecast.edge_demand.size();
    build_stats.fractional_overlap_edges =
        forecast.fractional_overlap_edges;
    build_stats.marginal_demand_sum = forecast.marginal_demand_sum;
    build_stats.canonical_union_demand_sum = forecast.union_demand_sum;
    return true;
}

// A2 planar incumbents (MYGR_V2_LA_RRR_PATH_HOT).  Written by the serial
// PALA commit, read by the parallel solve of the same net only.
static inline std::tuple<int, std::pair<int, int>, std::pair<int, int>>
v2_incumbent_key_cpu(const V2IncumbentPathCpu &path) {
    return std::make_tuple(path.die, path.points.front(), path.points.back());
}

// Incumbent of the tree edge (sx,sy)-(tx,ty) on `die`; `reversed` tells that
// the stored points run from (tx,ty) to (sx,sy).
static inline const V2IncumbentPathCpu *v2_find_incumbent_cpu(
    int net_id, int die, int sx, int sy, int tx, int ty, bool &reversed) {
    reversed = false;
    if (net_id < 0 || net_id >= static_cast<int>(V2_INCUMBENT_PATHS.size()))
        return nullptr;
    const auto &paths = V2_INCUMBENT_PATHS[net_id];
    std::pair<int, int> first{sx, sy}, last{tx, ty};
    if (last < first) { std::swap(first, last); reversed = true; }
    const auto key = std::make_tuple(die, first, last);
    const auto it = std::lower_bound(
        paths.begin(), paths.end(), key,
        [](const V2IncumbentPathCpu &path, const decltype(key) &value) {
            return v2_incumbent_key_cpu(path) < value;
        });
    if (it == paths.end() || v2_incumbent_key_cpu(*it) != key) return nullptr;
    return &*it;
}

// True if any segment of the incumbent passes a GCell of this pass's hot map.
static inline bool v2_incumbent_path_hot_cpu(const V2IncumbentPathCpu &path) {
    for (std::size_t i = 0; i + 1 < path.points.size(); ++i) {
        const auto &p = path.points[i];
        const auto &q = path.points[i + 1];
        if (V2_LA_RRR_HOT.any(path.die, std::min(p.first, q.first),
                              std::min(p.second, q.second),
                              std::max(p.first, q.first),
                              std::max(p.second, q.second)))
            return true;
    }
    return false;
}

// Replace a net's incumbents by the planar projections of its committed
// tree-edge paths (3D node sequences).  Paths that change die are skipped.
static inline void v2_store_incumbents_cpu(
    int net_id, int net_count, const std::vector<std::vector<int>> &paths) {
    if (net_id < 0 || net_id >= net_count) return;
    if (static_cast<int>(V2_INCUMBENT_PATHS.size()) < net_count)
        V2_INCUMBENT_PATHS.resize(static_cast<std::size_t>(net_count));
    auto &out = V2_INCUMBENT_PATHS[net_id];
    out.clear();
    std::vector<std::pair<int, int>> cells;
    for (const auto &nodes : paths) {
        V2IncumbentPathCpu path;
        cells.clear();
        bool single_die = true;
        for (int node : nodes) {
            const GridCoord c = IDX_decode(node);
            const int die = three_d_layer_to_die != nullptr
                ? three_d_layer_to_die[c.l] : 0;
            if (path.die < 0) path.die = die;
            else if (die != path.die) { single_die = false; break; }
            if (!cells.empty() && cells.back().first == c.x &&
                cells.back().second == c.y)
                continue;
            cells.push_back({c.x, c.y});
        }
        if (!single_die || cells.size() < 2) continue;
        path.points.push_back(cells.front());
        for (std::size_t i = 1; i + 1 < cells.size(); ++i) {
            const bool horizontal_in = cells[i].second == cells[i - 1].second;
            const bool horizontal_out = cells[i + 1].second == cells[i].second;
            if (horizontal_in != horizontal_out) path.points.push_back(cells[i]);
        }
        path.points.push_back(cells.back());
        if (path.points.back() < path.points.front())
            std::reverse(path.points.begin(), path.points.end());
        out.push_back(std::move(path));
    }
    std::sort(out.begin(), out.end(),
              [](const V2IncumbentPathCpu &lhs, const V2IncumbentPathCpu &rhs) {
                  return v2_incumbent_key_cpu(lhs) < v2_incumbent_key_cpu(rhs);
              });
}

// R3.6 merged 2D wire state of one die and direction (capacity, demand and
// negotiated history summed over the same-direction layers) for the LA-RRR 2D
// costs: K screening, the A* detour, ranking and the lazy A* test.  While the
// parallel PALA solve runs the ledger is read-only, so each thread caches the
// sums per (die, direction, x, y) until the next batch bumps the epoch.
struct V2Merged2DCellCpu {
    double cap = 0.0, dem = 0.0, hist = 0.0;
    int counted = 0;
    unsigned stamp = 0;
};
thread_local std::vector<V2Merged2DCellCpu> V2_MERGED_2D_CACHE;
thread_local int V2_MERGED_2D_DIES = 0, V2_MERGED_2D_W = 0, V2_MERGED_2D_H = 0;

static inline V2Merged2DCellCpu v2_merged_2d_cell_cpu(
    const RsmtPhysicalLayerDemandContextCpu *ctx,
    const std::vector<int> &layers, int die, int dir, int x, int y) {
    auto compute = [&]() {
        V2Merged2DCellCpu cell;
        const int cap_size = static_cast<int>(ctx->capacity_cpu->size());
        const std::vector<double> *history = ctx->negotiated_history;
        for (int layer : layers) {
            const int idx = ctx->route_edge_idx(layer, x, y);
            if (idx < 0 || idx >= cap_size) continue;
            cell.cap += std::max(0.0, (double)(*ctx->capacity_cpu)[idx]);
            cell.dem += ctx->official_wire_background_demand(idx);
            if (history != nullptr &&
                idx < static_cast<int>(history->size()))
                cell.hist += (*history)[idx];
            ++cell.counted;
        }
        return cell;
    };
    if (!V2_MERGED_2D_CACHE_ON || !V2_LA_PAR_SOLVING || die < 0 ||
        dir < 0 || dir > 1 || x < 0 || y < 0)
        return compute();
    if (V2_MERGED_2D_W == 0) {
        for (int l = 0; l < L; ++l) {
            V2_MERGED_2D_W = std::max(V2_MERGED_2D_W, layer_X[l]);
            V2_MERGED_2D_H = std::max(V2_MERGED_2D_H, layer_Y[l]);
            V2_MERGED_2D_DIES = std::max(
                V2_MERGED_2D_DIES,
                three_d_layer_to_die != nullptr ? three_d_layer_to_die[l] + 1
                                                : 1);
        }
        V2_MERGED_2D_CACHE.assign((size_t)V2_MERGED_2D_DIES * 2 *
                                      V2_MERGED_2D_W * V2_MERGED_2D_H,
                                  V2Merged2DCellCpu{});
    }
    if (die >= V2_MERGED_2D_DIES || x >= V2_MERGED_2D_W ||
        y >= V2_MERGED_2D_H)
        return compute();
    V2Merged2DCellCpu &slot = V2_MERGED_2D_CACHE[
        (((size_t)die * 2 + dir) * V2_MERGED_2D_W + x) * V2_MERGED_2D_H + y];
    const unsigned epoch = V2_MERGED_2D_EPOCH.load(std::memory_order_relaxed);
    if (slot.stamp != epoch) {
        slot = compute();
        slot.stamp = epoch;
    }
    return slot;
}

// Segment scoring and eager layer DAG of one candidate geometry, computed
// ahead by an intra-net job (MYGR_V2_LA_INTRA_NET_ARCS).  dag_profile is the
// worker-local layer-DAG profile of this solve, merged into the net when the
// main loop consumes the candidate.
struct V2CandDagCpu {
    bool missing_segment_domain = false;
    unsigned long long segment_score_evaluations = 0;
    f3dgr::initial_planar_scaffold::layer_dag::Result factorized;
    f3dgr::initial_planar_scaffold::layer_dag::Profile dag_profile;
};

// Candidate generation result of one tree edge in the whole-net solve
// (MYGR_V2_LA_INTRA_NET may compute it ahead in a helper-pool job).
struct V2EdgeGenCpu {
    bool done = false;
    bool hot = false;
    int seed_layer = -1;
    const char* fail_stage = nullptr;
    const char* fail_reason = nullptr;
    unsigned long long astar_expansions = 0;
    long long gen_ns = 0;
    int thread = -1;
    f3dgr::initial_planar_scaffold::GenerationInput input;
    f3dgr::initial_planar_scaffold::GenerationResult generated;
    // Per generated candidate (MYGR_V2_LA_INTRA_NET_ARCS), valid if dags_done.
    bool dags_done = false;
    std::vector<V2CandDagCpu> dags;
};

template <typename FailureReporter>
static inline bool solve_whole_net_seed_topology_cpu(
    const std::vector<initial_route_detail::SeedNodeCpu> &seed_nodes_in,
    const std::vector<initial_route_detail::SeedEdgeCpu> &seed_edges_in,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    int net_id,
    std::vector<std::pair<int, int>> &pairs,
    std::vector<std::vector<int>> &selected_paths,
    WholeNetInitialRouteBuildStatsCpu &build_stats,
    FailureReporter &&fail_build,
    InitialPlanarScaffoldDomainCpu scaffold_domain,
    f3dgr::initial_route::CancellationCallback should_cancel = {},
    bool collect_work_stats = false,
    initial_route_detail::ResourceUnionCpu* observed_search_resources =
        nullptr,
    bool physical_reduced_cost_traceback = false) {
    // The ordinary all-net materializer deliberately keeps collection off;
    // the resumable fair frontier opts in explicitly at its call site.
    using namespace initial_route_detail;
    using f3dgr::initial_route::Arc;
    using f3dgr::initial_route::Objective;
    using f3dgr::initial_route::Problem;
    using f3dgr::initial_route::Solution;
    using f3dgr::initial_route::TreeEdge;
    using f3dgr::initial_route::TreeNode;
    using MaterializerClock = std::chrono::steady_clock;
    auto materializer_phase_begin = MaterializerClock::now();
    auto& materializer_profile =
        f3dgr::initial_planar_scaffold::layer_dag::mutableProfile();

    pairs.clear();
    selected_paths.clear();
    build_stats = {};
    V2_SEED_EDGE_BOXES.clear();
    auto cancellation_requested = [&]() {
        return should_cancel && should_cancel();
    };
    auto record_materializer_validation = [&]() {
        if (!collect_work_stats) return;
        f3dgr::initial_route::recordDeterministicWork(
            build_stats.materializer_validation_steps,
            build_stats.materializer_work_saturated);
    };
    auto record_materializer_traceback = [&]() {
        if (!collect_work_stats) return;
        f3dgr::initial_route::recordDeterministicWork(
            build_stats.materializer_traceback_steps,
            build_stats.materializer_work_saturated);
    };
    auto discard_candidate_result_preserving_work = [&]() {
        const f3dgr::initial_route::WorkStats solver_work =
            build_stats.solver_work;
        const std::uint64_t materializer_validation_steps =
            build_stats.materializer_validation_steps;
        const std::uint64_t candidate_arc_score_evaluations =
            build_stats.candidate_arc_score_evaluations;
        const std::uint64_t materializer_traceback_steps =
            build_stats.materializer_traceback_steps;
        const bool materializer_work_saturated =
            build_stats.materializer_work_saturated;
        const unsigned long long factorized_segment_score_evaluations =
            build_stats.factorized_segment_score_evaluations;
        const unsigned long long factorized_segment_options =
            build_stats.factorized_segment_options;
        const unsigned long long factorized_transition_options =
            build_stats.factorized_transition_options;
        const unsigned long long factorized_states =
            build_stats.factorized_states;
        const unsigned long long max_factorized_frontier =
            build_stats.max_factorized_frontier;
        const unsigned long long represented_cartesian_assignments =
            build_stats.represented_cartesian_assignments;
        const unsigned long long published_endpoint_arcs =
            build_stats.published_endpoint_arcs;
        const unsigned long long factorized_endpoint_frontier_submissions =
            build_stats.factorized_endpoint_frontier_submissions;
        const unsigned long long factorized_endpoint_frontier_unique =
            build_stats.factorized_endpoint_frontier_unique;
        const unsigned long long factorized_endpoint_frontier_replacements =
            build_stats.factorized_endpoint_frontier_replacements;
        const unsigned long long factorized_endpoint_frontier_dominated =
            build_stats.factorized_endpoint_frontier_dominated;
        const unsigned long long factorized_endpoint_closure_replays =
            build_stats.factorized_endpoint_closure_replays;
        const bool factorized_endpoint_frontier_counter_saturated =
            build_stats.factorized_endpoint_frontier_counter_saturated;
        const unsigned long long factorized_objective_closure_pass =
            build_stats.factorized_objective_closure_pass;
        const unsigned long long factorized_objective_closure_reject =
            build_stats.factorized_objective_closure_reject;
        const bool factorized_counter_saturated =
            build_stats.factorized_counter_saturated;
        const unsigned long long path_objective_cache_hits =
            build_stats.path_objective_cache_hits;
        const unsigned long long path_objective_cache_misses =
            build_stats.path_objective_cache_misses;
        const unsigned long long path_objective_cache_entries =
            build_stats.path_objective_cache_entries;
        const unsigned long long path_objective_direct_evaluations =
            build_stats.path_objective_direct_evaluations;
        const bool path_objective_cache_bypassed =
            build_stats.path_objective_cache_bypassed;
        const bool path_objective_cache_counter_saturated =
            build_stats.path_objective_cache_counter_saturated;
        pairs.clear();
        selected_paths.clear();
        build_stats = {};
        build_stats.solver_work = solver_work;
        build_stats.materializer_validation_steps =
            materializer_validation_steps;
        build_stats.candidate_arc_score_evaluations =
            candidate_arc_score_evaluations;
        build_stats.materializer_traceback_steps =
            materializer_traceback_steps;
        build_stats.materializer_work_saturated =
            materializer_work_saturated;
        build_stats.factorized_segment_score_evaluations =
            factorized_segment_score_evaluations;
        build_stats.factorized_segment_options =
            factorized_segment_options;
        build_stats.factorized_transition_options =
            factorized_transition_options;
        build_stats.factorized_states = factorized_states;
        build_stats.max_factorized_frontier =
            max_factorized_frontier;
        build_stats.represented_cartesian_assignments =
            represented_cartesian_assignments;
        build_stats.published_endpoint_arcs = published_endpoint_arcs;
        build_stats.factorized_endpoint_frontier_submissions =
            factorized_endpoint_frontier_submissions;
        build_stats.factorized_endpoint_frontier_unique =
            factorized_endpoint_frontier_unique;
        build_stats.factorized_endpoint_frontier_replacements =
            factorized_endpoint_frontier_replacements;
        build_stats.factorized_endpoint_frontier_dominated =
            factorized_endpoint_frontier_dominated;
        build_stats.factorized_endpoint_closure_replays =
            factorized_endpoint_closure_replays;
        build_stats.factorized_endpoint_frontier_counter_saturated =
            factorized_endpoint_frontier_counter_saturated;
        build_stats.factorized_objective_closure_pass =
            factorized_objective_closure_pass;
        build_stats.factorized_objective_closure_reject =
            factorized_objective_closure_reject;
        build_stats.factorized_counter_saturated =
            factorized_counter_saturated;
        build_stats.path_objective_cache_hits =
            path_objective_cache_hits;
        build_stats.path_objective_cache_misses =
            path_objective_cache_misses;
        build_stats.path_objective_cache_entries =
            path_objective_cache_entries;
        build_stats.path_objective_direct_evaluations =
            path_objective_direct_evaluations;
        build_stats.path_objective_cache_bypassed =
            path_objective_cache_bypassed;
        build_stats.path_objective_cache_counter_saturated =
            path_objective_cache_counter_saturated;
    };
    auto fail_cancelled = [&]() -> bool {
        // Cancellation is transactional at this boundary: callers must never
        // observe a prefix of the candidate or partially accumulated route
        // statistics.  Work is observational telemetry, not candidate state,
        // and survives so the outer scheduler charges completed operations.
        discard_candidate_result_preserving_work();
        (void)fail_build("cancel", "cancelled");
        return false;
    };
    auto fail_published_candidate = [&](const char* stage,
                                        const char* reason) -> bool {
        discard_candidate_result_preserving_work();
        (void)fail_build(stage, reason);
        return false;
    };
    auto discard_invalid_published_candidate = [&]() -> bool {
        discard_candidate_result_preserving_work();
        return false;
    };
    if (cancellation_requested()) return fail_cancelled();
    record_materializer_validation();
    if (layer_ctx == nullptr || !layer_ctx->ready() ||
        three_d_layer_to_die == nullptr || net_id < 0)
        return false;
    record_materializer_validation();
    // MYGR_INITIAL_FOREST_JOIN=1 (default off): a 2-component forest whose
    // components lie on different dies (cross-die net that reached the build
    // with no HBT; ariane133 nets 142660/142784) is joined by the min-cost
    // HBT, cost = getHBTEdgeCost (the same price the whole-net DP uses,
    // abstract_route.hpp:18145) + Manhattan access wire on both dies.  All
    // other non-tree graphs still fail via fail_build below.
    std::vector<initial_route_detail::SeedNodeCpu> forest_join_nodes;
    std::vector<initial_route_detail::SeedEdgeCpu> forest_join_edges;
    bool forest_joined = false;
    {
        static const bool join_on = [] {
            const char* e = std::getenv("MYGR_INITIAL_FOREST_JOIN");
            return e != nullptr && e[0] == '1';
        }();
        const int nn = static_cast<int>(seed_nodes_in.size());
        if (join_on && nn >= 2 &&
            seed_edges_in.size() + 2 == seed_nodes_in.size() &&
            three_d_layer_to_die != nullptr) {
            std::vector<int> uf(nn);
            std::iota(uf.begin(), uf.end(), 0);
            auto uroot = [&](int v) {
                while (uf[v] != v) v = uf[v] = uf[uf[v]];
                return v;
            };
            bool ok = true;
            for (const auto& e : seed_edges_in) {
                if (e.a < 0 || e.b < 0 || e.a >= nn || e.b >= nn) {
                    ok = false;
                    break;
                }
                uf[uroot(e.a)] = uroot(e.b);
            }
            std::vector<int> comp_of(nn, 0);
            std::vector<int> roots;
            if (ok)
                for (int v = 0; v < nn; ++v) {
                    const int r = uroot(v);
                    if (std::find(roots.begin(), roots.end(), r) ==
                        roots.end())
                        roots.push_back(r);
                    comp_of[v] = static_cast<int>(
                        std::find(roots.begin(), roots.end(), r) -
                        roots.begin());
                }
            if (ok && roots.size() == 2) {
                // Components on different dies: every node of component 0
                // on one die and every node of component 1 on the other.
                int die_of_comp[2] = {-1, -1};
                bool pure = true;
                for (int v = 0; v < nn && pure; ++v) {
                    int& d = die_of_comp[comp_of[v]];
                    if (d < 0) d = seed_nodes_in[v].die;
                    else if (d != seed_nodes_in[v].die) pure = false;
                }
                if (pure && die_of_comp[0] != die_of_comp[1]) {
                    double best = 1e300;
                    int bu = -1, bv = -1, bl = -1, bx = 0, by = 0, bux = 0,
                        buy = 0;
                    for (int l = 0; l + 1 < L; ++l) {
                        if (!isDieCrossingAdjacent(l, l + 1)) continue;
                        const int lo_die = three_d_layer_to_die[l];
                        for (int u = 0; u < nn; ++u) {
                            if (seed_nodes_in[u].die != lo_die) continue;
                            for (int v = 0; v < nn; ++v) {
                                if (comp_of[v] == comp_of[u] ||
                                    seed_nodes_in[v].die ==
                                        seed_nodes_in[u].die)
                                    continue;
                                const auto& nu = seed_nodes_in[u];
                                const auto& nv = seed_nodes_in[v];
                                const int sx[4] = {nu.x, nv.x, nu.x, nv.x};
                                const int sy[4] = {nu.y, nv.y, nv.y, nu.y};
                                for (int k = 0; k < 4; ++k) {
                                    const int x = sx[k], y = sy[k];
                                    if (x != nu.x && y != nu.y) continue;
                                    if (!isLegalHBTEdge(l, x, y)) continue;
                                    const int ux = getHBTEdgeUpperX(l, x, y);
                                    const int uy = getHBTEdgeUpperY(l, x, y);
                                    if (ux != nv.x && uy != nv.y) continue;
                                    const double c =
                                        (double)getHBTEdgeCost(l, x, y, 1.0f) +
                                        std::abs(nu.x - x) +
                                        std::abs(nu.y - y) +
                                        std::abs(nv.x - ux) +
                                        std::abs(nv.y - uy);
                                    if (c < best) {
                                        best = c; bu = u; bv = v; bl = l;
                                        bx = x; by = y; bux = ux; buy = uy;
                                    }
                                }
                            }
                        }
                    }
                    if (bu >= 0 && best < 1e8) {
                        forest_join_nodes = seed_nodes_in;
                        forest_join_edges = seed_edges_in;
                        auto site_node = [&](int base, int x, int y,
                                             int layer) {
                            auto& nodes = forest_join_nodes;
                            int id = base;
                            if (nodes[base].x != x || nodes[base].y != y) {
                                SeedNodeCpu nd;
                                nd.die = nodes[base].die;
                                nd.x = x;
                                nd.y = y;
                                nd.seed_layer = nodes[base].seed_layer;
                                nd.stable_id = stableWords(
                                    {UINT64_C(0x464a4f494e),
                                     nodes[base].stable_id,
                                     static_cast<std::uint64_t>(x + 1),
                                     static_cast<std::uint64_t>(y + 1)});
                                nodes.push_back(nd);
                                id = static_cast<int>(nodes.size()) - 1;
                                SeedEdgeCpu pe;
                                pe.a = base;
                                pe.b = id;
                                pe.seed_layer = nodes[base].seed_layer;
                                pe.stable_id = stableWords(
                                    {UINT64_C(0x464a504c),
                                     nodes[base].stable_id,
                                     nodes[id].stable_id});
                                forest_join_edges.push_back(pe);
                            }
                            nodes[id].hard_anchor_layers.push_back(layer);
                            std::sort(nodes[id].hard_anchor_layers.begin(),
                                      nodes[id].hard_anchor_layers.end());
                            nodes[id].hard_anchor_layers.erase(
                                std::unique(
                                    nodes[id].hard_anchor_layers.begin(),
                                    nodes[id].hard_anchor_layers.end()),
                                nodes[id].hard_anchor_layers.end());
                            return id;
                        };
                        const int hl = site_node(bu, bx, by, bl);
                        const int hu = site_node(bv, bux, buy, bl + 1);
                        SeedEdgeCpu he;
                        he.fixed_hbt = true;
                        he.a = hl;
                        he.b = hu;
                        he.layer_at_a = bl;
                        he.layer_at_b = bl + 1;
                        he.stable_id = stableWords(
                            {UINT64_C(0x484254),
                             forest_join_nodes[hl].stable_id,
                             forest_join_nodes[hu].stable_id,
                             static_cast<std::uint64_t>(bl + 1),
                             static_cast<std::uint64_t>(bl + 2)});
                        forest_join_edges.push_back(he);
                        forest_joined = true;
                        std::fprintf(stderr,
                                     "[3d-initial-forest-join] net=%d comps=2 "
                                     "hbt=(%d,%d) cost=%.3f\n",
                                     net_id, bx, by, best);
                    }
                }
            }
        }
    }
    const std::vector<initial_route_detail::SeedNodeCpu>& seed_nodes =
        forest_joined ? forest_join_nodes : seed_nodes_in;
    const std::vector<initial_route_detail::SeedEdgeCpu>& seed_edges =
        forest_joined ? forest_join_edges : seed_edges_in;

    if (seed_nodes.empty()) return fail_build("seed", "empty_graph");

    std::vector<std::vector<int>> adjacency(seed_nodes.size());
    for (int edge_id = 0; edge_id < static_cast<int>(seed_edges.size());
         ++edge_id) {
        if (cancellation_requested()) return fail_cancelled();
        const SeedEdgeCpu& edge = seed_edges[edge_id];
        record_materializer_validation();
        if (edge.a < 0 || edge.b < 0 || edge.a == edge.b ||
            edge.a >= static_cast<int>(seed_nodes.size()) ||
            edge.b >= static_cast<int>(seed_nodes.size()))
            return false;
        adjacency[edge.a].push_back(edge_id);
        adjacency[edge.b].push_back(edge_id);
    }
    // The recurrence is exact on a routing tree.  Do not silently pick a
    // spanning tree from a cyclic or disconnected topology.
    record_materializer_validation();
    if (seed_edges.size() + 1 != seed_nodes.size()) {
        if (seed_edges.size() + 1 < seed_nodes.size()) {
            // Forest diagnostic (ariane133 nets 142660/142784): count the
            // components and per-die nodes/edges; a 2-component forest with
            // all nodes of one component on the other die means a cross-die
            // net reached the build with no HBT edge.
            vector<int> comp(seed_nodes.size());
            std::iota(comp.begin(), comp.end(), 0);
            auto root_of = [&](int v) {
                while (comp[v] != v) v = comp[v] = comp[comp[v]];
                return v;
            };
            for (const SeedEdgeCpu& e : seed_edges)
                comp[root_of(e.a)] = root_of(e.b);
            std::map<int, std::array<int, 3>> info;  // root -> n_die0, n_die1, pins
            for (int v = 0; v < static_cast<int>(seed_nodes.size()); ++v) {
                auto& r = info[root_of(v)];
                r[seed_nodes[v].die ? 1 : 0]++;
                if (seed_nodes[v].is_pin) r[2]++;
            }
            std::fprintf(stderr,
                         "[3d-initial-whole-net-forest] net=%d components=%zu",
                         net_id, info.size());
            for (const auto& kv : info)
                std::fprintf(stderr, " (d0=%d,d1=%d,pins=%d)", kv.second[0],
                             kv.second[1], kv.second[2]);
            std::fprintf(stderr, "\n");
        }
        return fail_build("topology", "not_tree_by_edge_count");
    }
    int root = 0;
    for (int node = 1; node < static_cast<int>(seed_nodes.size()); ++node) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        if (std::tie(seed_nodes[node].die, seed_nodes[node].x,
                     seed_nodes[node].y, seed_nodes[node].stable_id) <
            std::tie(seed_nodes[root].die, seed_nodes[root].x,
                     seed_nodes[root].y, seed_nodes[root].stable_id))
            root = node;
    }
    std::vector<int> parent(seed_nodes.size(), -2);
    std::vector<int> parent_seed_edge(seed_nodes.size(), -1);
    std::queue<int> pending;
    parent[root] = -1;
    pending.push(root);
    while (!pending.empty()) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        const int node = pending.front();
        pending.pop();
        std::vector<std::pair<
            std::tuple<int, int, int, std::uint64_t, std::uint64_t>, int>>
            ordered;
        ordered.reserve(adjacency[node].size());
        for (int edge_id : adjacency[node]) {
            if (cancellation_requested()) return fail_cancelled();
            record_materializer_validation();
            const SeedEdgeCpu& edge = seed_edges[edge_id];
            const int other = edge.a == node ? edge.b : edge.a;
            ordered.push_back(
                {std::make_tuple(seed_nodes[other].die,
                                 seed_nodes[other].x,
                                 seed_nodes[other].y,
                                 seed_nodes[other].stable_id,
                                 edge.stable_id), edge_id});
        }
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        std::sort(ordered.begin(), ordered.end());
        if (cancellation_requested()) return fail_cancelled();
        for (const auto& entry : ordered) {
            if (cancellation_requested()) return fail_cancelled();
            record_materializer_validation();
            const SeedEdgeCpu& edge = seed_edges[entry.second];
            const int other = edge.a == node ? edge.b : edge.a;
            if (other == parent[node]) continue;
            if (parent[other] != -2)
                return fail_build("topology", "cycle", entry.second);
            parent[other] = node;
            parent_seed_edge[other] = entry.second;
            pending.push(other);
        }
    }
    for (int value : parent) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        if (value == -2)
            return fail_build("topology", "disconnected");
    }

    Problem problem;
    problem.layer_count = L;
    problem.root = root;
    problem.nodes.resize(seed_nodes.size());
    std::vector<PhysicalPathCpu> path_pool;
    // v1 timing-driven PALA (MYGR_TD_PALA): driver-rooted W / Cdown / Q of
    // this seed tree; inactive nets keep timing_cost == 0 everywhere.
    const ::f3dgr::td::PalaTimingConfig& td_cfg = ::f3dgr::td::palaTiming();
    ::f3dgr::td::PalaTreeTiming td_tree;
    bool td_trunk_only = false;
    // The weight table is in db net order; net_id is a routing net.
    if (td_cfg.enabled && net_id >= 0 &&
        net_id < static_cast<int>(nets.size()) &&
        nets[net_id].original_net_id >= 0 &&
        nets[net_id].original_net_id < static_cast<int>(db::nets.size()) &&
        (db::nets[nets[net_id].original_net_id].subnets.size() == 1 ||
         (db::nets[nets[net_id].original_net_id].subnets.size() > 1 && ::f3dgr::td::palaMultiTiming())))
        ::f3dgr::td::buildPalaTreeTiming(td_cfg,
                                         nets[net_id].original_net_id,
                                         seed_nodes, seed_edges, td_tree,
                                         db::nets[nets[net_id].original_net_id].subnets.size() > 1);
    if (td_tree.active)
        td_trunk_only =
            td_cfg.nets[nets[net_id].original_net_id].trunk_only;
    // v1 T7.1: db net of a clustered-trunk net, -1 otherwise.
    const int trunk_db_net =
        net_id >= 0 && net_id < static_cast<int>(nets.size()) &&
                ::f3dgr::td::trunkNet(nets[net_id].original_net_id)
            ? nets[net_id].original_net_id
            : -1;
    for (int node = 0; node < static_cast<int>(seed_nodes.size()); ++node) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        problem.nodes[node].stable_id = seed_nodes[node].stable_id;
        problem.nodes[node].hard_anchor_layers =
            seed_nodes[node].hard_anchor_layers;
    }

    const bool frozen_abstract_layer_assignment =
        scaffold_domain == InitialPlanarScaffoldDomainCpu::
            FrozenAbstractLayerAssignment;
    std::unique_ptr<f3dgr::initial_route::ExactPathObjectiveCache>
        path_objective_cache;
    if (!frozen_abstract_layer_assignment)
        path_objective_cache = std::make_unique<
            f3dgr::initial_route::ExactPathObjectiveCache>();
    build_stats.path_objective_cache_bypassed =
        frozen_abstract_layer_assignment;
    auto evaluate_path = [&](const std::vector<int>& path) {
        // Physical Pattern's incremental closure depends on every
        // resource read while comparing the complete arc domain, not
        // only on the final traceback.  Otherwise a signed update can
        // improve an unchosen arc without waking this net.
        if (observed_search_resources != nullptr &&
            !addPathToResourceUnion(
                path, net_id, *layer_ctx,
                *observed_search_resources, true))
            return Objective{};
        std::vector<std::vector<int>> one_path(1, path);
        return evaluatePaths(
            one_path, net_id, *layer_ctx, true, nullptr, nullptr, nullptr, true);
    };
    auto score_path = [&](const std::vector<int>& path) {
        auto evaluate = [&]() { return evaluate_path(path); };
        Objective objective;
        if (path_objective_cache) {
            objective = path_objective_cache->evaluate(path, evaluate);
            build_stats.path_objective_cache_hits =
                path_objective_cache->hits();
            build_stats.path_objective_cache_misses =
                path_objective_cache->misses();
            build_stats.path_objective_cache_entries =
                path_objective_cache->entries();
            build_stats.path_objective_cache_counter_saturated =
                path_objective_cache->counterSaturated();
        } else {
            objective = evaluate();
            if (build_stats.path_objective_direct_evaluations ==
                std::numeric_limits<unsigned long long>::max()) {
                build_stats.path_objective_cache_counter_saturated = true;
            } else {
                ++build_stats.path_objective_direct_evaluations;
            }
        }
        return objective;
    };
    // The frozen Stage-2 handoff consists of unit planar steps.  Pricing one
    // such step through ResourceUnionCpu used to allocate an unordered_map, a
    // map, two nested vectors, and a path-cache key for every legal layer.
    // This is the same exact resource marginal specialized to its one-resource
    // domain.  Rich Physical-Pattern callers that enable access overlays keep
    // the general evaluator below.
    auto score_unit_wire = [&](int layer,
                               int x0,
                               int y0,
                               int x1,
                               int y1) {
        if (observed_search_resources != nullptr ||
            std::abs(x0 - x1) + std::abs(y0 - y1) != 1)
            return score_path({IDX(layer, x0, y0),
                               IDX(layer, x1, y1)});
        Objective result = f3dgr::initial_route::zeroObjective();
        const int edge_x = std::min(x0, x1);
        const int edge_y = std::min(y0, y1);
        const int idx = layer_ctx->route_edge_idx(layer, edge_x, edge_y);
        if (!layer_ctx->route_edge_has_positive_capacity(idx) ||
            layer_ctx->capacity_cpu == nullptr || idx < 0 ||
            idx >= static_cast<int>(layer_ctx->capacity_cpu->size()) ||
            idx >= static_cast<int>(
                       layer_ctx->official_wire_edge_demand.size()))
            return Objective{};
        const int first_node = IDX(layer, x0, y0);
        const int second_node = IDX(layer, x1, y1);
        const double added = static_cast<double>(
            route_pair_openroad_demand_factor_cpu(
                net_id, first_node, second_node, 1));
        if (!std::isfinite(added) || added <= 0.0) return Objective{};
        if (layer_ctx->negotiated_history != nullptr) {
            if (idx >= static_cast<int>(
                           layer_ctx->negotiated_history->size()))
                return Objective{};
            const double history = (*layer_ctx->negotiated_history)[idx];
            if (!std::isfinite(history) || history < 0.0)
                return Objective{};
            result.negotiated_history_load = added * history;
            result.negotiated_wire_history_load = added * history;
        }
        const double capacity = std::max(
            0.0, static_cast<double>((*layer_ctx->capacity_cpu)[idx]));
        const double before =
            layer_ctx->official_wire_background_demand(idx);
        f3dgr::RoutingOfficialOverflowTerms overflow_delta;
        if (capacity <= 0.001 ||
            !f3dgr::computeRoutingOfficialOverflowDelta(
                before, added, capacity, overflow_delta))
            return Objective{};
        result.total_overflow_delta = overflow_delta.total();
        result.quadratic_energy_delta =
            ((before + added) * (before + added) - before * before) /
            capacity;
        if (f3dgr::routing_objective::config().enabled) {
            const double shadow = idx < static_cast<int>(
                layer_ctx->ordinary_via_shadow_edge_demand.size())
                ? std::max(0.0, layer_ctx->ordinary_via_shadow_edge_demand[idx]) : 0.0;
            result.resource_cost_um = f3dgr::initial_route::resourceAdditionCostUm(
                capacity, before + shadow, added, true);
        }
        {
            // U1: DRC potential, same term as evaluateResourceUnion.
            const auto& drc =
                f3dgr::routing_congestion_potential::drcPotential();
            if (drc.enabled && layer <= 2)
                result.quadratic_energy_delta += drc.pala_per_marker *
                    f3dgr::routing_congestion_potential::drcMarkersDelta(
                        drc, layer, capacity,
                        before + f3dgr::routing_congestion_potential::
                                     drcPinDemand(drc, idx),
                        added);
        }
        {
            // MYGR_LA_PINVIA: same wire term as evaluateResourceUnion.
            const auto& pv = f3dgr::routing_congestion_potential::pinViaPrice();
            if (pv.enabled) {
                const double price = added *
                    f3dgr::routing_congestion_potential::pinViaWirePrice(
                        pv, first_node, second_node);
                if (f3dgr::routing_objective::config().enabled)
                    result.resource_cost_um += price / pv.pala_per_um;
                else
                    result.quadratic_energy_delta += price;
            }
        }
        if (x0 != x1) {
            if (edge_x < 0 ||
                edge_x >= static_cast<int>(db::x_edge_len.size()))
                return Objective{};
            result.wirelength = static_cast<double>(db::x_edge_len[edge_x]);
        } else {
            if (edge_y < 0 ||
                edge_y >= static_cast<int>(db::y_edge_len.size()))
                return Objective{};
            result.wirelength = static_cast<double>(db::y_edge_len[edge_y]);
        }
        if (layer_ctx->physical_access_search_enabled) {
            const auto& access_demand =
                layer_ctx->physical_access_demand_for_read();
            const auto& access_capacity =
                layer_ctx->physical_access_capacity_for_read();
            const int access_cells[2] = {
                IDX(layer, x0, y0), IDX(layer, x1, y1)};
            for (int access_cell : access_cells) {
                if (access_cell < 0 ||
                    access_cell >= static_cast<int>(access_demand.size()) ||
                    access_cell >= static_cast<int>(access_capacity.size()))
                    return Objective{};
                double before = access_demand[access_cell];
                if (layer_ctx->physical_access_background_overlay != nullptr) {
                    const auto overlay =
                        layer_ctx->physical_access_background_overlay->find(
                            access_cell);
                    if (overlay !=
                        layer_ctx->physical_access_background_overlay->end())
                        before += overlay->second;
                }
                const double cell_added = 0.5 * added;
                const double price =
                    f3dgr::physicalAccessLinearizedAdditionPrice(
                        before, cell_added, access_capacity[access_cell]);
                if (!std::isfinite(price)) return Objective{};
                result.physical_access_energy_delta += price;
            }
        }
        return result;
    };
    using ScaffoldCandidate =
        f3dgr::initial_planar_scaffold::Candidate;
    using ScaffoldKind =
        f3dgr::initial_planar_scaffold::ScaffoldKind;
    auto record_scaffold_kind = [](
        ScaffoldKind kind,
        bool monotonic,
        unsigned long long& straight,
        unsigned long long& l_shape,
        unsigned long long& z_shape,
        unsigned long long& three_bend,
        unsigned long long& monotonic_count,
        unsigned long long& dogleg_count) {
        if (kind == ScaffoldKind::Straight)
            ++straight;
        else if (kind == ScaffoldKind::L)
            ++l_shape;
        else if (kind == ScaffoldKind::Z)
            ++z_shape;
        else
            ++three_bend;
        if (monotonic)
            ++monotonic_count;
        else
            ++dogleg_count;
    };
    bool factorized_objective_mismatch = false;
    auto record_factorized_closure_replay = [&]() {
        if (build_stats.factorized_endpoint_closure_replays ==
            std::numeric_limits<unsigned long long>::max()) {
            build_stats.factorized_endpoint_frontier_counter_saturated =
                true;
            return;
        }
        ++build_stats.factorized_endpoint_closure_replays;
    };
    auto add_arc = [&](TreeEdge& output_edge,
                       std::vector<int> path,
                       std::uint64_t stable_id,
                       ScaffoldKind scaffold_kind,
                       bool scaffold_monotonic,
                       bool axis_aligned_source_edge,
                       const Objective* factorized_objective,
                       bool record_arc_kind,
                       double frozen_timing_cost) -> bool {
        const auto scored =
            f3dgr::initial_route::evaluateCandidateArcObjective(
                build_stats.candidate_arc_score_evaluations,
                build_stats.materializer_work_saturated,
                collect_work_stats,
                cancellation_requested,
                [&]() { return score_path(path); });
        if (scored.cancelled) return false;
        Objective objective = scored.objective;
        objective.timing_cost = frozen_timing_cost;
        if (!std::isfinite(frozen_timing_cost)) objective.feasible = false;
        if (!objective.feasible) {
            if (factorized_objective != nullptr) {
                factorized_objective_mismatch = true;
                build_stats.factorized_objective_closure_reject++;
                return false;
            }
            return true;
        }
        if (factorized_objective != nullptr) {
            if (f3dgr::initial_route::compareObjectives(
                    objective, *factorized_objective) != 0) {
                factorized_objective_mismatch = true;
                build_stats.factorized_objective_closure_reject++;
                return false;
            }
            build_stats.factorized_objective_closure_pass++;
        }
        Arc arc;
        arc.stable_id = stable_id;
        arc.parent_layer = IDX_decode(path.front()).l;
        arc.child_layer = IDX_decode(path.back()).l;
        arc.intrinsic = objective;
        arc.payload_index = static_cast<int>(path_pool.size());
        PhysicalPathCpu payload;
        payload.nodes = std::move(path);
        payload.stable_id = stable_id;
        payload.scaffold_kind = scaffold_kind;
        payload.scaffold_monotonic = scaffold_monotonic;
        payload.axis_aligned_source_edge = axis_aligned_source_edge;
        path_pool.push_back(std::move(payload));
        output_edge.arcs.push_back(arc);
        if (record_arc_kind) {
            record_scaffold_kind(
                scaffold_kind, scaffold_monotonic,
                build_stats.scaffold_arcs_straight,
                build_stats.scaffold_arcs_l,
                build_stats.scaffold_arcs_z,
                build_stats.scaffold_arcs_three_bend,
                build_stats.scaffold_arcs_monotonic,
                build_stats.scaffold_arcs_dogleg);
            if (axis_aligned_source_edge &&
                scaffold_kind != ScaffoldKind::Straight)
                build_stats
                    .nonstraight_exact_feasible_arcs_on_axis_edges++;
        }
        return true;
    };

    const bool evidence_scaffold_domain =
        scaffold_domain == InitialPlanarScaffoldDomainCpu::EvidenceDag ||
        scaffold_domain ==
            InitialPlanarScaffoldDomainCpu::ResidualEvidenceDag;
    // v2: score compact candidates per segment/layer and solve the layer
    // DAG (as evidence/frozen do) instead of enumerating every Cartesian
    // layer assignment of every scaffold.
    const bool factorized_edge_domain =
        evidence_scaffold_domain || frozen_abstract_layer_assignment ||
        (V2_COMPACT_FACTORIZED &&
         scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact);
    // v2 initial joint LA ranks compact pattern/layer arcs with the same
    // via-regularized objective as frozen LA (see V2_INITIAL_VIA_REGULARIZED).
    const bool v2_via_regularized_compact =
        V2_INITIAL_VIA_REGULARIZED &&
        scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact;
    problem.objective_order =
        frozen_abstract_layer_assignment || v2_via_regularized_compact
        ? f3dgr::initial_route::ObjectiveOrder::
              FrozenLayerAssignmentViaRegularized
        : factorized_edge_domain
        ? (layer_ctx->negotiated_history != nullptr
               ? f3dgr::initial_route::ObjectiveOrder::
                     PhysicalTofHistoryAccessBeforeConvexWire
               : f3dgr::initial_route::ObjectiveOrder::
                     EvidenceConvexBeforeWire)
        : f3dgr::initial_route::ObjectiveOrder::CompactWireBeforeConvex;
    if (physical_reduced_cost_traceback) {
        if (!evidence_scaffold_domain ||
            layer_ctx->negotiated_history == nullptr)
            return fail_build("objective", "missing_negotiated_history");
        problem.objective_order = f3dgr::initial_route::ObjectiveOrder::
            PhysicalReducedCostAccessBeforeConvexWire;
    }
    auto build_physical_scaffold_path = [](
        const ScaffoldCandidate& candidate,
        const std::vector<int>& segment_layers,
        std::vector<int>& path) {
        path.clear();
        if (candidate.points.size() < 2 ||
            segment_layers.size() + 1 != candidate.points.size())
            return false;
        for (std::size_t segment = 0;
             segment < segment_layers.size(); ++segment) {
            const int layer = segment_layers[segment];
            const auto& first = candidate.points[segment];
            const auto& second = candidate.points[segment + 1];
            if (!IDX_in_bounds(layer, first.x, first.y) ||
                !IDX_in_bounds(layer, second.x, second.y))
                return false;
            const int first_node = IDX(layer, first.x, first.y);
            const int second_node = IDX(layer, second.x, second.y);
            if (path.empty() || path.back() != first_node)
                path.push_back(first_node);
            if (path.back() != second_node)
                path.push_back(second_node);
        }
        return rsmt_compact_and_validate_path_cpu(path);
    };
    auto scaffold_arc_stable_id = [](
        const SeedEdgeCpu& edge,
        const ScaffoldCandidate& candidate,
        const std::vector<int>& segment_layers) {
        if (candidate.kind == ScaffoldKind::Straight &&
            segment_layers.size() == 1) {
            return stableWords(
                {edge.stable_id, UINT64_C(0x535452),
                 static_cast<std::uint64_t>(segment_layers[0] + 1)});
        }
        if (candidate.kind == ScaffoldKind::L &&
            candidate.points.size() == 3 &&
            segment_layers.size() == 2) {
            const bool horizontal_first =
                candidate.points[0].y == candidate.points[1].y;
            return stableWords(
                {edge.stable_id,
                 horizontal_first ? UINT64_C(0x4c48)
                                  : UINT64_C(0x4c56),
                 static_cast<std::uint64_t>(segment_layers[0] + 1),
                 static_cast<std::uint64_t>(segment_layers[1] + 1)});
        }
        std::uint64_t state = stableWords(
            {edge.stable_id, UINT64_C(0x53434146464f4c44),
             static_cast<std::uint64_t>(candidate.kind),
             static_cast<std::uint64_t>(candidate.monotonic)});
        for (const auto& point : candidate.points) {
            state = stableMix(
                state, static_cast<std::uint64_t>(point.x + 1));
            state = stableMix(
                state, static_cast<std::uint64_t>(point.y + 1));
        }
        for (int layer : segment_layers)
            state = stableMix(
                state, static_cast<std::uint64_t>(layer + 1));
        return state;
    };

    std::vector<std::function<int(int)>> selected_payload_builders;
    selected_payload_builders.reserve(seed_edges.size());
    materializer_profile.materializer_setup_sec +=
        std::chrono::duration<double>(MaterializerClock::now() -
                                      materializer_phase_begin).count();
    materializer_phase_begin = MaterializerClock::now();

    // Candidate generation of one tree edge (setup, then generate, screen,
    // A* and 2D rank).  Pure apart from statistics: reads the frozen ledger
    // of the batch and the net's own data, so it can run inline or ahead in
    // a helper-pool job (MYGR_V2_LA_INTRA_NET) with identical results.
    auto v2_edge_generate = [&](int child, V2EdgeGenCpu &g) {
        const int parent_node = parent[child];
        const SeedEdgeCpu& seed_edge = seed_edges[parent_seed_edge[child]];
        const bool evidence_edge_domain =
            scaffold_domain == InitialPlanarScaffoldDomainCpu::EvidenceDag ||
            (scaffold_domain ==
                 InitialPlanarScaffoldDomainCpu::ResidualEvidenceDag &&
             !seed_edge.sparse_breakpoints.empty());
        const SeedNodeCpu& source = seed_nodes[parent_node];
        const SeedNodeCpu& target = seed_nodes[child];
        bool v2_edge_hot = false;
        const int seed_layer = seed_edge.seed_layer >= 0
            ? seed_edge.seed_layer : source.seed_layer;
        const int merged_die =
            (three_d_layer_to_die != nullptr && seed_layer >= 0 &&
             seed_layer < L) ? three_d_layer_to_die[seed_layer] : -1;
        f3dgr::initial_planar_scaffold::GenerationInput &input = g.input;
        input.source = {source.x, source.y};
        input.target = {target.x, target.y};
        // A2: the edge's planar incumbent and whether it passes a hot
        // GCell; an edge whose incumbent stays clear gets no new planar
        // candidates even if its bounding box holds a hotspot.
        const V2IncumbentPathCpu *v2_incumbent = nullptr;
        bool v2_incumbent_reversed = false;
        bool v2_path_cold = false;
        if (V2_LA_RRR_PATH_HOT > 0 && V2_LA_RRR_Z_ACTIVE &&
            scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact &&
            !frozen_abstract_layer_assignment &&
            !seed_edge.abstract_path_edge &&
            source.die == target.die &&
            (source.x != target.x || source.y != target.y)) {
            v2_incumbent = v2_find_incumbent_cpu(
                net_id, source.die, source.x, source.y, target.x,
                target.y, v2_incumbent_reversed);
            if (v2_incumbent == nullptr)
                V2_LA_RRR_INCUMBENT_MISSES.fetch_add(
                    1, std::memory_order_relaxed);
            else
                v2_path_cold = !v2_incumbent_path_hot_cpu(*v2_incumbent);
        }
        const bool v2_bbox_hot =
            V2_LA_RRR_Z_ACTIVE && V2_LA_RRR_Z > 0 &&
            scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact &&
            !frozen_abstract_layer_assignment &&
            !seed_edge.abstract_path_edge &&
            V2_LA_RRR_HOT.any(source.die,
                              std::min(source.x, target.x) - 1,
                              std::min(source.y, target.y) - 1,
                              std::max(source.x, target.x) + 1,
                              std::max(source.y, target.y) + 1);
        if (v2_bbox_hot && V2_LA_RRR_PATH_HOT > 0)
            (v2_path_cold ? V2_LA_RRR_PATH_COLD_EDGES
                          : V2_LA_RRR_PATH_HOT_EDGES)
                .fetch_add(1, std::memory_order_relaxed);
        if (v2_bbox_hot && !v2_path_cold) {
            v2_edge_hot = true;
            const int budget = V2_LA_RRR_Z;
            auto interior = [&](int a, int b, std::vector<int>& out) {
                const int lo = std::min(a, b), hi = std::max(a, b);
                const int span = hi - lo - 1;
                if (span <= 0) return;
                const int count = std::min(span, budget);
                for (int k = 1; k <= count; ++k)
                    out.push_back(lo + (int)((long long)k * (span + 1) /
                                             (count + 1)));
            };
            auto shifted = [&](int line, bool along_y,
                               std::vector<int>& out) {
                const int reach = std::max(1, budget / 2);
                for (int d = 1; d <= reach; ++d) {
                    for (int sign : {-1, 1}) {
                        const int value = line + sign * d;
                        const bool in_bounds = along_y
                            ? IDX_in_bounds(seed_layer, source.x, value) &&
                                  IDX_in_bounds(seed_layer, target.x, value)
                            : IDX_in_bounds(seed_layer, value, source.y) &&
                                  IDX_in_bounds(seed_layer, value, target.y);
                        if (in_bounds) out.push_back(value);
                    }
                }
            };
            if (source.x != target.x && source.y != target.y) {
                interior(source.x, target.x, input.rrr_z_x);
                interior(source.y, target.y, input.rrr_z_y);
                // P1.9: U-shaped detours through lines just outside the
                // bounding box (escape a congested box interior).
                for (int d = 1; d <= V2_LA_RRR_UDETOUR; ++d) {
                    const int x_lo = std::min(source.x, target.x) - d;
                    const int x_hi = std::max(source.x, target.x) + d;
                    const int y_lo = std::min(source.y, target.y) - d;
                    const int y_hi = std::max(source.y, target.y) + d;
                    if (IDX_in_bounds(seed_layer, x_lo, source.y) &&
                        IDX_in_bounds(seed_layer, x_lo, target.y))
                        input.rrr_z_x.push_back(x_lo);
                    if (IDX_in_bounds(seed_layer, x_hi, source.y) &&
                        IDX_in_bounds(seed_layer, x_hi, target.y))
                        input.rrr_z_x.push_back(x_hi);
                    if (IDX_in_bounds(seed_layer, source.x, y_lo) &&
                        IDX_in_bounds(seed_layer, target.x, y_lo))
                        input.rrr_z_y.push_back(y_lo);
                    if (IDX_in_bounds(seed_layer, source.x, y_hi) &&
                        IDX_in_bounds(seed_layer, target.x, y_hi))
                        input.rrr_z_y.push_back(y_hi);
                }
            } else if (source.y == target.y && source.x != target.x) {
                shifted(source.y, true, input.rrr_z_y);
            } else if (source.x == target.x && source.y != target.y) {
                shifted(source.x, false, input.rrr_z_x);
            }
        }

        // Initial G1 is a fixed-topology materializer.  Only branches
        // incident to this edge's endpoints are structural evidence for a
        // local Z/three-bend replacement.  Importing every unrelated net
        // vertex here recreates the old O(E*N) Hanan expansion and spends
        // the Initial window on routes that cannot change topology.
        // Global topology changes belong to post-Initial regeneration.
        // An Abstract path edge remains exact so its coverage contract
        // cannot be optimized away inside its own topology variant.
        if (evidence_edge_domain &&
            !seed_edge.abstract_path_edge) {
            const bool exact_residual_edge =
                scaffold_domain ==
                    InitialPlanarScaffoldDomainCpu::ResidualEvidenceDag;
            if (!exact_residual_edge) {
                std::set<int> local_evidence_nodes;
                auto collect_adjacent = [&](int endpoint) {
                    for (int incident_edge_id : adjacency[endpoint]) {
                        if (incident_edge_id < 0 ||
                            incident_edge_id >=
                                static_cast<int>(seed_edges.size()))
                            continue;
                        const SeedEdgeCpu& incident =
                            seed_edges[incident_edge_id];
                        const int other = incident.a == endpoint
                            ? incident.b : incident.a;
                        if (other < 0 ||
                            other >=
                                static_cast<int>(seed_nodes.size()) ||
                            other == parent_node || other == child ||
                            seed_nodes[other].die != source.die)
                            continue;
                        local_evidence_nodes.insert(other);
                    }
                };
                collect_adjacent(parent_node);
                collect_adjacent(child);
                for (int evidence_node : local_evidence_nodes) {
                    const SeedNodeCpu& node = seed_nodes[evidence_node];
                    input.topology_points.push_back(
                        {node.stable_id,
                         {node.x, node.y},
                         node.is_pin
                             ? f3dgr::initial_planar_scaffold::
                                   TopologyPointRole::Pin
                             : f3dgr::initial_planar_scaffold::
                                   TopologyPointRole::Steiner});
                }
            }
            if (exact_residual_edge)
                input.exact_parallel_detour_breakpoints =
                    seed_edge.sparse_breakpoints;
            else
                input.sparse_breakpoints = seed_edge.sparse_breakpoints;
        }
        // Deliberately empty in Initial: only a post-Initial pass may
        // derive residual-overfull trunks after exact demand rebuild and
        // net rip-up.
        input.residual_overfull_trunks.clear();

        f3dgr::initial_planar_scaffold::GenerationResult &generated = g.generated;
        if (frozen_abstract_layer_assignment) {
            // Abstract Pattern has already selected the XY topology and
            // the overlay has split every selected polyline at its bends
            // and intersections.  A Layer Assignment edge is therefore
            // exactly one axis-aligned segment.  Publishing any local
            // L/Z/three-bend alternative here would silently perform a
            // second Pattern Routing pass before the Initial checkpoint.
            if (source.die != target.die ||
                (source.x != target.x && source.y != target.y))
                { g.fail_stage = "frozen_abstract"; g.fail_reason = "non_axis_aligned_segment"; return; }
            if (seed_edge.coarse_route_steps.empty())
                { g.fail_stage = "frozen_abstract"; g.fail_reason = "missing_unit_steps"; return; }
            const bool forward = seed_edge.a == parent_node &&
                                 seed_edge.b == child;
            const bool reverse = seed_edge.b == parent_node &&
                                 seed_edge.a == child;
            if (!forward && !reverse)
                { g.fail_stage = "frozen_abstract"; g.fail_reason = "unit_step_orientation"; return; }
            ScaffoldCandidate exact;
            exact.points.reserve(seed_edge.coarse_route_steps.size() + 1);
            if (forward) {
                exact.points.push_back({
                    seed_edge.coarse_route_steps.front().from_x,
                    seed_edge.coarse_route_steps.front().from_y});
                for (const auto& step : seed_edge.coarse_route_steps)
                    exact.points.push_back({step.to_x, step.to_y});
            } else {
                exact.points.push_back({
                    seed_edge.coarse_route_steps.back().to_x,
                    seed_edge.coarse_route_steps.back().to_y});
                for (auto step = seed_edge.coarse_route_steps.rbegin();
                     step != seed_edge.coarse_route_steps.rend(); ++step)
                    exact.points.push_back(
                        {step->from_x, step->from_y});
            }
            if (exact.points.front().x != source.x ||
                exact.points.front().y != source.y ||
                exact.points.back().x != target.x ||
                exact.points.back().y != target.y)
                { g.fail_stage = "frozen_abstract"; g.fail_reason = "unit_step_endpoint_mismatch"; return; }
            exact.kind = ScaffoldKind::Straight;
            exact.manhattan_length = static_cast<std::int64_t>(
                seed_edge.coarse_route_steps.size());
            exact.monotonic = true;
            generated.candidates.push_back(std::move(exact));
            generated.stats.straight_templates = 1;
            generated.stats.straight_candidates = 1;
            generated.feasible = true;
        } else {
            // A2: the incumbent planar path as a candidate (oriented
            // source -> target); the layer DAG re-assigns its layers.
            auto v2_incumbent_candidate = [&]() {
                ScaffoldCandidate kept;
                for (const auto &p : v2_incumbent->points)
                    kept.points.push_back({p.first, p.second});
                if (v2_incumbent_reversed)
                    std::reverse(kept.points.begin(), kept.points.end());
                const std::size_t bends = kept.points.size() - 2;
                kept.kind = bends == 0 ? ScaffoldKind::Straight
                    : bends == 1 ? ScaffoldKind::L
                    : bends == 2 ? ScaffoldKind::Z
                                 : ScaffoldKind::ThreeBend;
                std::int64_t length = 0;
                for (std::size_t i = 0; i + 1 < kept.points.size(); ++i)
                    length += std::abs(kept.points[i + 1].x - kept.points[i].x) +
                              std::abs(kept.points[i + 1].y - kept.points[i].y);
                kept.manhattan_length = length;
                kept.monotonic = length == std::abs(source.x - target.x) +
                                               std::abs(source.y - target.y);
                for (std::size_t i = 1; i + 1 < kept.points.size(); ++i)
                    kept.bends.push_back({kept.points[i], 0, 0});
                return kept;
            };
            const auto prof_gen_begin = V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
            if (v2_path_cold && V2_LA_RRR_PATH_HOT == 1) {
                generated.candidates.push_back(v2_incumbent_candidate());
                generated.feasible = true;
            } else {
                generated =
                    f3dgr::initial_planar_scaffold::generate(input);
                if (v2_path_cold && V2_LA_RRR_PATH_HOT == 2 &&
                    generated.feasible) {
                    ScaffoldCandidate kept = v2_incumbent_candidate();
                    bool duplicate = false;
                    for (const auto &existing : generated.candidates)
                        if (existing.points == kept.points) duplicate = true;
                    if (!duplicate)
                        generated.candidates.push_back(std::move(kept));
                }
            }
            if (V2_PROFILE) {
                const long long v2_ns = std::chrono::duration_cast<
                    std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - prof_gen_begin).count();
                V2_PROF_GEN_NS += v2_ns;
                V2_NET_GEN_NS += v2_ns;
            }
        }
        if (!generated.feasible)
            { g.fail_stage = "candidate"; g.fail_reason = "scaffold_generation"; return; }
        const auto prof_screen_begin = V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
        // Speed: LA-RRR screens Z/U candidates by a 2D projected cost
        // (wirelength + projected overflow/utilisation over the die's
        // same-direction layers) and hands only Straight/L plus the K
        // best to the layer DAG (MYGR_V2_LA_RRR_SCREEN_K, 0 = off).
        if (!f3dgr::routing_objective::config().enabled &&
            V2_LA_RRR_Z_ACTIVE && V2_LA_RRR_SCREEN_K > 0 &&
            scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact &&
            !frozen_abstract_layer_assignment &&
            layer_ctx != nullptr && layer_ctx->capacity_cpu != nullptr &&
            static_cast<int>(generated.candidates.size()) >
                V2_LA_RRR_SCREEN_K + 3) {
            const std::vector<int> screen_layers[2] = {
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 0),
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 1)};
            auto projected_step = [&](int x, int y, int dir) {
                const V2Merged2DCellCpu m = v2_merged_2d_cell_cpu(
                    layer_ctx, screen_layers[dir], merged_die, dir, x, y);
                const double cap = m.cap, dem = m.dem;
                if (cap <= 0.001) return 1.0e3;
                const double after = dem + 1.0;
                const double util = after / cap;
                return 1.0 + 8.0 * std::max(0.0, after - cap) +
                       util * util;
            };
            auto projected_cost = [&](const ScaffoldCandidate &c) {
                double cost = 0.0;
                for (std::size_t i = 0; i + 1 < c.points.size(); ++i) {
                    const auto &p = c.points[i];
                    const auto &q = c.points[i + 1];
                    if (p.y == q.y)
                        for (int x = std::min(p.x, q.x);
                             x < std::max(p.x, q.x); ++x)
                            cost += projected_step(x, p.y, 0);
                    else
                        for (int y = std::min(p.y, q.y);
                             y < std::max(p.y, q.y); ++y)
                            cost += projected_step(p.x, y, 1);
                }
                return cost;
            };
            std::vector<std::pair<double, int>> ranked;
            std::vector<ScaffoldCandidate> kept;
            for (int ci = 0;
                 ci < static_cast<int>(generated.candidates.size()); ++ci) {
                const auto &c = generated.candidates[ci];
                if (c.kind == ScaffoldKind::Straight ||
                    c.kind == ScaffoldKind::L)
                    kept.push_back(c);
                else
                    ranked.push_back({projected_cost(c), ci});
            }
            std::stable_sort(ranked.begin(), ranked.end(),
                             [](const auto &lhs, const auto &rhs) {
                                 return lhs.first < rhs.first;
                             });
            const int keep = std::min(
                static_cast<int>(ranked.size()), V2_LA_RRR_SCREEN_K);
            for (int r = 0; r < keep; ++r)
                kept.push_back(generated.candidates[ranked[r].second]);
            V2_LA_RRR_SCREEN_DROPPED.fetch_add(
                generated.candidates.size() - kept.size(),
                std::memory_order_relaxed);
            generated.candidates = std::move(kept);
        }
        if (V2_PROFILE) {
            const long long v2_ns = std::chrono::duration_cast<
                std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - prof_screen_begin).count();
            V2_PROF_SCREEN_NS += v2_ns;
            V2_NET_GEN_NS += v2_ns;
        }
        const auto prof_astar_begin = V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
        // Lazy A* (MYGR_V2_LA_RRR_ASTAR_LAZY): an existing candidate whose
        // every step stays within the die's merged 2D capacity makes the
        // region-escape search unnecessary.
        auto overflow_free_candidate_exists = [&]() {
            const std::vector<int> lazy_layers[2] = {
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 0),
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 1)};
            auto overflows = [&](int x, int y, int dir) {
                const V2Merged2DCellCpu m = v2_merged_2d_cell_cpu(
                    layer_ctx, lazy_layers[dir], merged_die, dir, x, y);
                return m.cap <= 0.001 || m.dem + 1.0 > m.cap;
            };
            for (const auto &c : generated.candidates) {
                bool clean = true;
                for (std::size_t i = 0; clean && i + 1 < c.points.size();
                     ++i) {
                    const auto &p = c.points[i];
                    const auto &q = c.points[i + 1];
                    if (p.y == q.y) {
                        for (int x = std::min(p.x, q.x);
                             clean && x < std::max(p.x, q.x); ++x)
                            clean = !overflows(x, p.y, 0);
                    } else {
                        for (int y = std::min(p.y, q.y);
                             clean && y < std::max(p.y, q.y); ++y)
                            clean = !overflows(p.x, y, 1);
                    }
                }
                if (clean) return true;
            }
            return false;
        };
        // R2.4 region-escape detour (2b coarse-maze capability inside the
        // physical pattern RRR): for a hot edge, a windowed A* over the
        // die's merged 2D capacity (projected cost of the screen plus a
        // bend penalty) gives one multi-bend planar candidate that can
        // leave a congested region; the layer DAG then assigns its layers
        // and vias jointly with the other candidates.
        if (V2_LA_RRR_Z_ACTIVE && V2_LA_RRR_ASTAR_MARGIN > 0 && v2_edge_hot &&
            (V2_LA_RRR_ASTAR_SCOPE >= 2 || V2_REFINE_ACTIVE) &&
            scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact &&
            !frozen_abstract_layer_assignment &&
            layer_ctx != nullptr && layer_ctx->capacity_cpu != nullptr &&
            source.die == target.die &&
            (source.x != target.x || source.y != target.y) &&
            !(!f3dgr::routing_objective::config().enabled &&
              (V2_LA_RRR_ASTAR_LAZY == 1 ||
               (V2_LA_RRR_ASTAR_LAZY == 2 && V2_LA_RRR_SOFT_ACTIVE)) &&
              overflow_free_candidate_exists() &&
              (V2_LA_RRR_ASTAR_SKIPPED.fetch_add(
                   1, std::memory_order_relaxed), true))) {
            const std::vector<int> astar_layers[2] = {
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 0),
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 1)};
            // Cost of the unit edge leaving (x,y) in +x (dir 0) / +y (1).
            auto unit_cost = [&](int x, int y, int dir) -> double {
                if (f3dgr::routing_objective::config().enabled) {
                    // Each legal physical layer is a separate resource.
                    // Ignoring timing/vias gives a proposal lower bound;
                    // unused capacity on another layer cannot cancel it.
                    double best = std::numeric_limits<double>::infinity();
                    for (int layer : astar_layers[dir]) {
                        const Objective step = score_unit_wire(
                            layer, x, y, x + (dir == 0), y + (dir == 1));
                        if (step.feasible)
                            best = std::min(best,
                                f3dgr::initial_route::objectiveCostUm(step));
                    }
                    return std::isfinite(best) ? best : -1.0;
                }
                const V2Merged2DCellCpu m = v2_merged_2d_cell_cpu(
                    layer_ctx, astar_layers[dir], merged_die, dir, x, y);
                const double cap = m.cap, dem = m.dem;
                if (cap <= 0.001) return -1.0;
                const double after = dem + 1.0;
                const double util = after / cap;
                return 1.0 + 8.0 * std::max(0.0, after - cap) + util * util;
            };
            const int margin = V2_LA_RRR_ASTAR_MARGIN;
            const int wx0 = std::max(0, std::min(source.x, target.x) - margin);
            const int wy0 = std::max(0, std::min(source.y, target.y) - margin);
            const int wx1 = std::min(layer_X[seed_layer] - 1,
                                     std::max(source.x, target.x) + margin);
            const int wy1 = std::min(layer_Y[seed_layer] - 1,
                                     std::max(source.y, target.y) + margin);
            const int ww = wx1 - wx0 + 1, wh = wy1 - wy0 + 1;
            const double bend_penalty = f3dgr::routing_objective::config().enabled
                ? f3dgr::routing_objective::config().via_um : 2.0;
            const double inf = std::numeric_limits<double>::infinity();
            // state = ((y - wy0) * ww + (x - wx0)) * 3 + arrival dir (2: start)
            // Thread-local search state reused across searches: an entry
            // is valid only while its stamp equals this search's
            // generation, so a search costs what it visits rather than
            // the window area.  The heap keeps priority_queue's order.
            using QItem = std::pair<double, int>;
            thread_local std::vector<double> astar_g;
            thread_local std::vector<int> astar_prev;
            thread_local std::vector<unsigned> astar_seen;
            thread_local std::vector<QItem> astar_open;
            // Unit-edge costs of this search, [cell * 2 + dir], valid while
            // their stamp equals the search generation.
            thread_local std::vector<double> astar_cost;
            thread_local std::vector<unsigned> astar_cost_seen;
            thread_local unsigned astar_gen = 0;
            const size_t astar_states = (size_t)ww * wh * 3;
            if (astar_seen.size() < astar_states) {
                astar_g.resize(astar_states);
                astar_prev.resize(astar_states);
                astar_seen.assign(astar_states, 0u);
            }
            const size_t astar_edges = (size_t)ww * wh * 2;
            if (astar_cost_seen.size() < astar_edges) {
                astar_cost.resize(astar_edges);
                astar_cost_seen.assign(astar_edges, 0u);
            }
            if (++astar_gen == 0) {
                std::fill(astar_seen.begin(), astar_seen.end(), 0u);
                std::fill(astar_cost_seen.begin(), astar_cost_seen.end(), 0u);
                astar_gen = 1;
            }
            auto g_of = [&](int st) {
                return astar_seen[st] == astar_gen ? astar_g[st] : inf;
            };
            auto set_g = [&](int st, double value, int from) {
                astar_seen[st] = astar_gen;
                astar_g[st] = value;
                astar_prev[st] = from;
            };
            // Speed: a 4-ary min-heap on (f, state).  It pops the same
            // smallest pair as the binary std::push_heap / pop_heap heap it
            // replaces, so the expansion order is unchanged.
            astar_open.clear();
            auto push_open = [&](QItem item) {
                astar_open.push_back(item);
                size_t i = astar_open.size() - 1;
                while (i > 0) {
                    const size_t parent = (i - 1) >> 2;
                    if (!(item < astar_open[parent])) break;
                    astar_open[i] = astar_open[parent];
                    i = parent;
                }
                astar_open[i] = item;
            };
            auto pop_open = [&]() {
                const QItem top = astar_open.front();
                const QItem last = astar_open.back();
                astar_open.pop_back();
                const size_t n = astar_open.size();
                if (n > 0) {
                    size_t i = 0;
                    for (;;) {
                        const size_t first_child = (i << 2) + 1;
                        if (first_child >= n) break;
                        size_t best = first_child;
                        const size_t end_child = std::min(first_child + 4, n);
                        for (size_t c = first_child + 1; c < end_child; ++c)
                            if (astar_open[c] < astar_open[best]) best = c;
                        if (!(astar_open[best] < last)) break;
                        astar_open[i] = astar_open[best];
                        i = best;
                    }
                    astar_open[i] = last;
                }
                return top;
            };
            // Each unit edge is priced once per search instead of from every
            // expanded state touching it (same value: the ledger is frozen).
            auto edge_cost = [&](int x, int y, int dir) {
                const size_t idx =
                    ((size_t)((y - wy0) * ww + (x - wx0)) << 1) | (size_t)dir;
                if (astar_cost_seen[idx] != astar_gen) {
                    astar_cost_seen[idx] = astar_gen;
                    astar_cost[idx] = unit_cost(x, y, dir);
                }
                return astar_cost[idx];
            };
            auto state_of = [&](int x, int y, int d) {
                return ((y - wy0) * ww + (x - wx0)) * 3 + d;
            };
            const double astar_hw =
                (V2_LA_RRR_ASTAR_HW_SCOPE >= 2 && !V2_LA_RRR_SOFT_ACTIVE)
                    ? 1.0 : V2_LA_RRR_ASTAR_HW_X10 / 10.0;
            double min_step_um[2] = {
                std::numeric_limits<double>::infinity(),
                std::numeric_limits<double>::infinity()};
            if (f3dgr::routing_objective::config().enabled) {
                const auto& common = f3dgr::routing_objective::config();
                for (int x = wx0; x < wx1 && x < (int)db::x_edge_len.size(); ++x)
                    min_step_um[0] = std::min(min_step_um[0],
                        double(db::x_edge_len[x]) / common.dbu_per_um);
                for (int y = wy0; y < wy1 && y < (int)db::y_edge_len.size(); ++y)
                    min_step_um[1] = std::min(min_step_um[1],
                        double(db::y_edge_len[y]) / common.dbu_per_um);
                for (double& step : min_step_um)
                    if (!std::isfinite(step)) step = 0.0;
            }
            auto heuristic = [&](int x, int y) {
                if (f3dgr::routing_objective::config().enabled)
                    return min_step_um[0] * std::abs(x - target.x) +
                           min_step_um[1] * std::abs(y - target.y);
                return astar_hw *
                    (double)(std::abs(x - target.x) + std::abs(y - target.y));
            };
            const int start = state_of(source.x, source.y, 2);
            set_g(start, 0.0, -1);
            push_open({heuristic(source.x, source.y), start});
            int goal = -1;
            long long expansions = 0;
            while (!astar_open.empty() && expansions < 400000) {
                const QItem top = pop_open();
                const int st = top.second;
                const int d = st % 3, cell = st / 3;
                const int x = wx0 + cell % ww, y = wy0 + cell / ww;
                const double g_st = g_of(st);
                if (top.first > g_st + heuristic(x, y) + 1e-9) continue;
                ++expansions;
                if (x == target.x && y == target.y) { goal = st; break; }
                static const int mdx[4] = {1, -1, 0, 0};
                static const int mdy[4] = {0, 0, 1, -1};
                for (int m = 0; m < 4; ++m) {
                    const int nx = x + mdx[m], ny = y + mdy[m];
                    if (nx < wx0 || nx > wx1 || ny < wy0 || ny > wy1) continue;
                    const int md = m < 2 ? 0 : 1;
                    const double c = edge_cost(std::min(x, nx), std::min(y, ny), md);
                    if (c < 0.0) continue;
                    const double ng = g_st + c +
                        ((d != 2 && d != md) ? bend_penalty : 0.0);
                    const int ns = state_of(nx, ny, md);
                    if (ng + 1e-12 < g_of(ns)) {
                        set_g(ns, ng, st);
                        push_open({ng + heuristic(nx, ny), ns});
                    }
                }
            }
            V2_LA_RRR_ASTAR_CALLS.fetch_add(1, std::memory_order_relaxed);
            V2_LA_RRR_ASTAR_EXPANSIONS.fetch_add(
                (unsigned long long)expansions, std::memory_order_relaxed);
            V2_ASTAR_EXPANSIONS_TLS += (unsigned long long)expansions;
            if (goal >= 0) {
                std::vector<std::pair<int, int>> cells;
                for (int st = goal; st >= 0; st = astar_prev[st]) {
                    const int cell = st / 3;
                    cells.push_back({wx0 + cell % ww, wy0 + cell / ww});
                }
                std::reverse(cells.begin(), cells.end());
                ScaffoldCandidate detour;
                detour.points.push_back({cells.front().first, cells.front().second});
                for (size_t i = 1; i + 1 < cells.size(); ++i) {
                    const bool horizontal_in = cells[i].second == cells[i - 1].second;
                    const bool horizontal_out = cells[i + 1].second == cells[i].second;
                    if (horizontal_in != horizontal_out)
                        detour.points.push_back({cells[i].first, cells[i].second});
                }
                detour.points.push_back({cells.back().first, cells.back().second});
                const size_t bends = detour.points.size() - 2;
                bool duplicate = detour.points.size() > 10;
                for (const auto &existing : generated.candidates)
                    if (existing.points == detour.points) duplicate = true;
                if (!duplicate) {
                    detour.kind = bends == 0 ? ScaffoldKind::Straight
                        : bends == 1 ? ScaffoldKind::L
                        : bends == 2 ? ScaffoldKind::Z : ScaffoldKind::ThreeBend;
                    detour.manhattan_length = (std::int64_t)cells.size() - 1;
                    detour.monotonic = detour.manhattan_length ==
                        std::abs(source.x - target.x) + std::abs(source.y - target.y);
                    for (size_t i = 1; i + 1 < detour.points.size(); ++i)
                        detour.bends.push_back({detour.points[i], 0, 0});
                    generated.candidates.push_back(std::move(detour));
                    V2_LA_RRR_ASTAR_ADDED.fetch_add(1, std::memory_order_relaxed);
                }
            }
        }
        if (V2_PROFILE) {
            const long long v2_ns = std::chrono::duration_cast<
                std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - prof_astar_begin).count();
            V2_PROF_ASTAR_NS += v2_ns;
            V2_NET_GEN_NS += v2_ns;
        }
        const auto prof_rank_begin = V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
        // R3.2 "2D ranking, 3D commit": outside Refinement a hot edge
        // ranks every candidate (Straight/L, Z/U, the A* detour) by the 2D
        // projected cost plus negotiated history and a bend penalty, and
        // only the N best reach the layer DAG.  Layers and vias are still
        // chosen by the joint DP, so the committed route is a full 3D
        // route; Refinement passes keep the full candidate set.
        // A2 mode 2: a bbox-hot edge whose incumbent is clear chooses
        // between the incumbent and its L/straight shapes by the same 2D
        // rank as a hot edge.
        // MYGR_V2_REFINE_RANK_N: Refinement passes rank too, keeping
        // their own (larger) N.
        const int v2_rank_n = V2_REFINE_ACTIVE && V2_REFINE_RANK_N > 0
            ? V2_REFINE_RANK_N : V2_LA_RRR_RANK_N;
        if (!f3dgr::routing_objective::config().enabled &&
            V2_LA_RRR_Z_ACTIVE && v2_rank_n > 0 &&
            (v2_edge_hot ||
             (v2_bbox_hot && v2_path_cold && V2_LA_RRR_PATH_HOT == 2)) &&
            (!V2_REFINE_ACTIVE || V2_REFINE_RANK || V2_REFINE_RANK_N > 0) &&
            scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact &&
            !frozen_abstract_layer_assignment &&
            layer_ctx != nullptr && layer_ctx->capacity_cpu != nullptr &&
            static_cast<int>(generated.candidates.size()) >
                v2_rank_n) {
            const std::vector<int> rank_layers[2] = {
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 0),
                rsmt_layers_for_dir_same_die_cpu(seed_layer, 1)};
            auto rank_step = [&](int x, int y, int dir) {
                const V2Merged2DCellCpu m = v2_merged_2d_cell_cpu(
                    layer_ctx, rank_layers[dir], merged_die, dir, x, y);
                const double cap = m.cap, dem = m.dem, hist = m.hist;
                const int counted = m.counted;
                if (cap <= 0.001) return 1.0e3;
                const double after = dem + 1.0;
                const double util = after / cap;
                return 1.0 + 8.0 * std::max(0.0, after - cap) +
                       util * util + (counted > 0 ? hist / counted : 0.0);
            };
            auto rank_cost = [&](const ScaffoldCandidate &c) {
                double cost = 2.0 * static_cast<double>(
                    c.points.size() > 2 ? c.points.size() - 2 : 0);
                for (std::size_t i = 0; i + 1 < c.points.size(); ++i) {
                    const auto &p = c.points[i];
                    const auto &q = c.points[i + 1];
                    if (p.y == q.y)
                        for (int x = std::min(p.x, q.x);
                             x < std::max(p.x, q.x); ++x)
                            cost += rank_step(x, p.y, 0);
                    else
                        for (int y = std::min(p.y, q.y);
                             y < std::max(p.y, q.y); ++y)
                            cost += rank_step(p.x, y, 1);
                }
                return cost;
            };
            std::vector<std::pair<double, int>> ranked;
            ranked.reserve(generated.candidates.size());
            for (int ci = 0;
                 ci < static_cast<int>(generated.candidates.size()); ++ci)
                ranked.push_back({rank_cost(generated.candidates[ci]), ci});
            std::stable_sort(ranked.begin(), ranked.end(),
                             [](const auto &lhs, const auto &rhs) {
                                 return lhs.first < rhs.first;
                             });
            std::vector<char> keep(generated.candidates.size(), 0);
            for (int r = 0; r < v2_rank_n; ++r)
                keep[ranked[r].second] = 1;
            std::vector<ScaffoldCandidate> kept;
            kept.reserve(v2_rank_n);
            for (int ci = 0;
                 ci < static_cast<int>(generated.candidates.size()); ++ci)
                if (keep[ci])
                    kept.push_back(std::move(generated.candidates[ci]));
            V2_LA_RRR_RANK_DROPPED.fetch_add(
                generated.candidates.size() - kept.size(),
                std::memory_order_relaxed);
            generated.candidates = std::move(kept);
        }
        if (V2_PROFILE) {
            const long long v2_ns = std::chrono::duration_cast<
                std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - prof_rank_begin).count();
            V2_PROF_RANK_NS += v2_ns;
            V2_NET_GEN_NS += v2_ns;
        }
        g.hot = v2_edge_hot;
        g.seed_layer = seed_layer;
    };
    // Legal layers of a tree edge's horizontal and vertical segments.
    auto v2_edge_layer_domains = [&](const SeedEdgeCpu& seed_edge,
                                     int seed_layer,
                                     std::vector<int>& horizontal,
                                     std::vector<int>& vertical) {
        horizontal = rsmt_layers_for_dir_same_die_cpu(seed_layer, 0);
        vertical = rsmt_layers_for_dir_same_die_cpu(seed_layer, 1);

        if (!frozen_abstract_layer_assignment &&
            !seed_edge.feasible_layers.empty()) {
            auto apply_profile = [&](std::vector<int>& domain) {
                domain.erase(
                    std::remove_if(
                        domain.begin(), domain.end(),
                        [&](int layer) {
                            return layer < 0 ||
                                layer >= static_cast<int>(
                                    seed_edge.feasible_layers.size()) ||
                                !seed_edge.feasible_layers[layer];
                        }),
                    domain.end());
            };
            apply_profile(horizontal);
            apply_profile(vertical);
        }
    };
    // Segment scoring of one candidate geometry: the legal layers of every
    // segment with their exact objectives, score(layer, first, second).
    // Returns false when cancelled or when a frozen unit step is missing
    // (frozen_mismatch); `evaluations` counts the score calls.
    auto v2_score_segments = [&](
        const SeedEdgeCpu& seed_edge,
        int parent_node,
        const ScaffoldCandidate& candidate,
        const std::vector<int>& horizontal,
        const std::vector<int>& vertical,
        auto&& score,
        std::vector<std::vector<initial_scaffold_layer_dag::SegmentOption>>&
            segment_domains,
        bool& missing_segment_domain,
        unsigned long long& evaluations,
        bool& frozen_mismatch) -> bool {
        segment_domains.assign(candidate.points.size() - 1, {});
        missing_segment_domain = false;
        ::f3dgr::td::PalaEdgeTiming td_edge;
        if (td_tree.active)
            ::f3dgr::td::palaEdgeTiming(td_cfg, td_tree, seed_edge.a, seed_edge.b,
                               parent_node, seed_nodes[parent_node].die,
                               candidate.points, td_edge);
        // MYGR_TD_TRUNK_TOPO: trunk edge of a clustered-trunk net.
        const bool trunk_edge = trunk_db_net >= 0 &&
            ::f3dgr::td::trunkEdge(trunk_db_net,
                                   seed_nodes[seed_edge.a].x, seed_nodes[seed_edge.a].y,
                                   seed_nodes[seed_edge.b].x, seed_nodes[seed_edge.b].y);
        if (trunk_edge)
            ::f3dgr::td::trunkTopology().trunk_edges.fetch_add(
                1, std::memory_order_relaxed);
        for (std::size_t segment = 0;
             segment < segment_domains.size(); ++segment) {
            const auto& first = candidate.points[segment];
            const auto& second = candidate.points[segment + 1];
            const bool is_horizontal = first.y == second.y;
            const std::vector<int>& domain =
                is_horizontal ? horizontal : vertical;
            // T7.1 trunk-only nets: a soft (feasibility-preserving) penalty
            // on every planar layer except the die's lowest-R one.  Trunk
            // edges of clustered-trunk nets grade it by R, so a full trunk
            // layer falls back to the next lowest-R layer, not the bottom.
            int td_trunk_layer = -1;
            double trunk_r_best = 0.0, trunk_r_span = 0.0;
            if (td_trunk_only || trunk_edge) {
                std::vector<int> trunk = domain;
                ::f3dgr::td::palaTrunkDomain(td_cfg, trunk);
                if (trunk.size() == 1) td_trunk_layer = trunk.front();
                if (trunk_edge && td_trunk_layer >= 0) {
                    trunk_r_best = td_cfg.layer_r[td_trunk_layer];
                    for (int layer : domain)
                        if (layer >= 0 &&
                            layer < static_cast<int>(td_cfg.layer_r.size()))
                            trunk_r_span = std::max(
                                trunk_r_span, td_cfg.layer_r[layer] - trunk_r_best);
                }
            }
            // MYGR_LAYER_PLAN=1 (td_layer_plan.hpp): the plan is a preference, not a filter.  Pass 0 scores only the planned
            // levels; pass 1 (the remaining layers) runs only when pass 0 left no feasible option, so the last feasible layer
            // is never removed.  Off: pass 0 = whole domain, pass 1 never runs (identical to the old single loop).
            std::vector<int> lp_in, lp_out;
            bool lp_active = false;
            if (::f3dgr::td::layerPlanEnabled() && net_id >= 0 &&
                net_id < static_cast<int>(nets.size()) &&
                nets[net_id].original_net_id >= 0 &&
                layer_ctx != nullptr && layer_ctx->capacity_cpu != nullptr)
                lp_active = ::f3dgr::td::splitLayerPlan(
                    td_cfg, nets[net_id].original_net_id, domain,
                    layer_ctx->capacity_cpu->data(), layer_offset, lp_in, lp_out);
            for (int lp_pass = 0; lp_pass < 2; ++lp_pass) {
            if (lp_pass == 1) {
                if (!lp_active || !segment_domains[segment].empty() || lp_out.empty()) break;
                ::f3dgr::td::layerPlan().domains_fallback.fetch_add(1, std::memory_order_relaxed);
            }
            const std::vector<int>& pass_domain =
                !lp_active ? domain : (lp_pass == 0 ? lp_in : lp_out);
            for (int layer : pass_domain) {
                if (cancellation_requested()) return false;
                record_materializer_validation();
                if (!IDX_in_bounds(layer, first.x, first.y) ||
                    !IDX_in_bounds(layer, second.x, second.y))
                    continue;
                if (frozen_abstract_layer_assignment) {
                    if (segment >= seed_edge.coarse_route_steps.size()) {
                        frozen_mismatch = true;
                        return false;
                    }
                    const bool forward = seed_edge.a == parent_node;
                    const std::size_t step_index = forward
                        ? segment
                        : seed_edge.coarse_route_steps.size() - 1 - segment;
                    const auto& step =
                        seed_edge.coarse_route_steps[step_index];
                    if (layer < 0 || layer >= static_cast<int>(
                            step.feasible_layers.size()) ||
                        !step.feasible_layers[layer])
                        continue;
                }
                ++evaluations;
                Objective objective = score(layer, first, second);
                if (cancellation_requested()) return false;
                if (!objective.feasible) continue;
                if (td_edge.active)
                    objective.timing_cost += td_cfg.gamma *
                        ::f3dgr::td::palaSegmentPricePs(td_cfg, td_tree, td_edge,
                                               segment, layer);
                if (td_trunk_layer >= 0 && layer != td_trunk_layer)
                    objective.timing_cost +=
                        trunk_r_span > 0.0 &&
                            layer < static_cast<int>(td_cfg.layer_r.size())
                        ? ::f3dgr::td::kTrunkOffLayerCost *
                              (td_cfg.layer_r[layer] - trunk_r_best) / trunk_r_span
                        : ::f3dgr::td::kTrunkOffLayerCost;
                segment_domains[segment].push_back({layer, objective});
            }
            if (lp_active && lp_pass == 0 && !segment_domains[segment].empty()) {
                ::f3dgr::td::layerPlan().domains_filtered.fetch_add(1, std::memory_order_relaxed);
                ::f3dgr::td::layerPlan().layers_removed.fetch_add(
                    static_cast<long long>(lp_out.size()), std::memory_order_relaxed);
                ::f3dgr::td::layerPlanHist(segment_domains[segment]);
            }
            }
            if (segment_domains[segment].empty()) {
                missing_segment_domain = true;
                break;
            }
        }
        return true;
    };
    // Reconstruct the exact frozen timing price used by this geometry's
    // layer DAG. Generic physical replay has no seed-edge orientation and
    // therefore cannot supply its segment/bend adjoint or trunk penalty.
    auto replay_scaffold_timing_cost = [&](
        int child, const ScaffoldCandidate& candidate,
        const std::vector<int>& segment_layers) -> double {
        if (!td_tree.active && !td_trunk_only && trunk_db_net < 0) return 0.0;
        const int parent_node = parent[child];
        const SeedEdgeCpu& edge = seed_edges[parent_seed_edge[child]];
        const int seed_layer = edge.seed_layer >= 0
            ? edge.seed_layer : seed_nodes[parent_node].seed_layer;
        std::vector<int> horizontal, vertical;
        v2_edge_layer_domains(edge, seed_layer, horizontal, vertical);
        std::vector<std::vector<initial_scaffold_layer_dag::SegmentOption>> domains;
        bool missing = false, frozen_mismatch = false;
        unsigned long long evaluations = 0;
        if (!v2_score_segments(
                edge, parent_node, candidate, horizontal, vertical,
                [](int, const auto&, const auto&) {
                    return f3dgr::initial_route::zeroObjective();
                }, domains, missing, evaluations, frozen_mismatch) || missing ||
            domains.size() != segment_layers.size())
            return std::numeric_limits<double>::quiet_NaN();
        double price = 0.0;
        for (std::size_t i = 0; i < domains.size(); ++i) {
            const auto option = std::find_if(domains[i].begin(), domains[i].end(),
                [&](const auto& value) { return value.layer == segment_layers[i]; });
            if (option == domains[i].end())
                return std::numeric_limits<double>::quiet_NaN();
            price += option->objective.timing_cost;
        }
        ::f3dgr::td::PalaEdgeTiming timing_edge;
        if (td_tree.active)
            ::f3dgr::td::palaEdgeTiming(td_cfg, td_tree, edge.a, edge.b,
                parent_node, seed_nodes[parent_node].die,
                candidate.points, timing_edge);
        if (timing_edge.active)
            for (std::size_t i = 1; i < segment_layers.size(); ++i)
                price += td_cfg.gamma * ::f3dgr::td::palaBendViaStackPricePs(
                    td_cfg, td_tree, timing_edge, i,
                    segment_layers[i - 1], segment_layers[i]);
        return price;
    };
    // Eager layer DAG of one scored candidate geometry (non-frozen domains).
    auto v2_solve_dag = [&](
        int child,
        const ScaffoldCandidate& candidate,
        std::vector<std::vector<initial_scaffold_layer_dag::SegmentOption>>
            segment_domains) {
        ::f3dgr::td::PalaEdgeTiming td_edge;
        if (td_tree.active) {
            const SeedEdgeCpu& td_seed_edge =
                seed_edges[parent_seed_edge[child]];
            ::f3dgr::td::palaEdgeTiming(td_cfg, td_tree, td_seed_edge.a,
                               td_seed_edge.b, parent[child],
                               seed_nodes[parent[child]].die,
                               candidate.points, td_edge);
        }
        // solve() takes segment_domains by value and the eager call
        // moves it; build_transition must not read the moved-from
        // vector (every layer-changing bend became infeasible).
        const std::size_t segment_count = segment_domains.size();

        struct CachedAdjacentViaStep {
            bool computed = false;
            bool feasible = false;
            Objective additive;
            initial_scaffold_layer_dag::InlineVector<
                initial_scaffold_layer_dag::ShadowDelta, 16> shadow;
        };
        // Frozen-LA edges defer this recurrence until the child
        // message is known.  Allocate the eager cache only if this
        // transition builder is actually called; constructing a
        // nested vector here used to perform several allocations for
        // every one of the 143k deferred bp_fe runs.
        std::vector<CachedAdjacentViaStep>
            adjacent_via_step_cache;
        std::vector<std::pair<int, double>> via_step_area_scratch;
        const auto build_transition = [&] (
            std::size_t junction,
            int from_layer,
            int to_layer) {
            initial_scaffold_layer_dag::TransitionOption transition;
            transition.additive =
                f3dgr::initial_route::zeroObjective();
            if (junction + 1 >= candidate.points.size() - 1)
                return transition;
            const auto& bend = candidate.points[junction + 1];
            if (from_layer == to_layer) {
                transition.feasible = true;
                return transition;
            }
            if (!rsmt_same_die_layer_interval_cpu(
                    from_layer, to_layer))
                return transition;
            if (adjacent_via_step_cache.empty())
                adjacent_via_step_cache.resize(
                    (segment_count > 1 ? segment_count - 1 : 0) *
                    static_cast<std::size_t>(problem.layer_count));
            if (observed_search_resources != nullptr &&
                !addPathToResourceUnion(
                    {IDX(from_layer, bend.x, bend.y),
                     IDX(to_layer, bend.x, bend.y)},
                    net_id, *layer_ctx,
                    *observed_search_resources, true))
                return transition;
            for (int lower = std::min(from_layer, to_layer);
                 lower < std::max(from_layer, to_layer); ++lower) {
                if (junction + 1 >= segment_count ||
                    lower < 0 || lower >= problem.layer_count)
                    return initial_scaffold_layer_dag::
                        TransitionOption{};
                CachedAdjacentViaStep& cached =
                    adjacent_via_step_cache[
                        junction * problem.layer_count + lower];
                if (!cached.computed) {
                    cached.computed = true;
                    cached.additive =
                        f3dgr::initial_route::zeroObjective();
                    if (full_stack_same_die_layer_cpu(
                            lower, lower + 1)) {
                        via_step_area_scratch.clear();
                        if (layer_ctx->available_via_step_area_deltas(
                                lower, lower + 1,
                                bend.x, bend.y,
                                via_step_area_scratch, 1.0)) {
                            cached.additive.ordinary_via_span = 1;
                            bool access_feasible = true;
                            if (layer_ctx
                                    ->physical_access_search_enabled) {
                                ResourceUnionCpu via_resource;
                                via_resource.via_steps.emplace(
                                    std::make_tuple(
                                        lower, bend.x, bend.y),
                                    1);
                                const Objective via_access =
                                    evaluateResourceUnion(
                                        via_resource, *layer_ctx);
                                access_feasible = via_access.feasible;
                                if (access_feasible) {
                                    cached.additive.
                                        physical_access_new_overfull_cells =
                                            via_access.
                                                physical_access_new_overfull_cells;
                                    cached.additive.
                                        physical_access_excess_delta =
                                            via_access.
                                                physical_access_excess_delta;
                                    cached.additive.
                                        physical_access_energy_delta =
                                            via_access.
                                                physical_access_energy_delta;
                                    cached.additive.
                                        negotiated_history_load =
                                            via_access.
                                                negotiated_history_load;
                                    cached.additive.
                                        negotiated_wire_history_load =
                                            via_access.
                                                negotiated_wire_history_load;
                                    cached.additive.
                                        negotiated_access_history_load =
                                            via_access.
                                                negotiated_access_history_load;
                                    cached.additive.
                                        negotiated_via_history_load =
                                            via_access.
                                                negotiated_via_history_load;
                                }
                            }
                            if (access_feasible) {
                                addPinViaStackPrice(
                                    cached.additive, lower, lower + 1,
                                    bend.x, bend.y);
                                cached.shadow.reserve(
                                    via_step_area_scratch.size());
                                for (const auto& delta :
                                     via_step_area_scratch)
                                    cached.shadow.push_back(
                                        {delta.first, delta.second});
                                cached.feasible = true;
                            }
                        }
                    }
                }
                if (!cached.feasible)
                    return initial_scaffold_layer_dag::
                        TransitionOption{};
                transition.additive =
                    f3dgr::initial_route::addObjectives(
                        transition.additive, cached.additive);
                transition.shadow.append(
                    cached.shadow.begin(), cached.shadow.end());
            }
            if (f3dgr::routing_objective::config().enabled)
                initial_scaffold_layer_dag::unionCoLocatedViaLandingShadows(
                    transition);
            if (td_edge.active)
                transition.additive.timing_cost += td_cfg.gamma *
                    ::f3dgr::td::palaBendViaStackPricePs(
                        td_cfg, td_tree, td_edge, junction + 1,
                        from_layer, to_layer);
            transition.feasible = true;
            return transition;
        };
        const auto shadow_cost = [&] (int idx, double added) {
            if (idx < 0 || !std::isfinite(added) || added < 0.0 ||
                idx >= static_cast<int>(
                    layer_ctx->ordinary_via_shadow_edge_demand
                        .size()) ||
                layer_ctx->capacity_cpu == nullptr ||
                idx >= static_cast<int>(
                    layer_ctx->capacity_cpu->size()))
                return std::numeric_limits<double>::quiet_NaN();
            const double capacity = std::max(
                0.0, static_cast<double>(
                    (*layer_ctx->capacity_cpu)[idx]));
            if (f3dgr::routing_objective::config().enabled)
                return f3dgr::initial_route::resourceAdditionCostUm(
                    capacity, layer_ctx->official_wire_background_demand(idx) +
                        std::max(0.0, layer_ctx->ordinary_via_shadow_edge_demand[idx]),
                    added, true);
            if (capacity <= 0.001) return 0.0;
            const double before = std::max(
                0.0,
                layer_ctx->ordinary_via_shadow_edge_demand[idx]);
            return ((before + added) * (before + added) -
                    before * before) /
                   capacity;
        };
        // The mandatory all-net LA pass has no cancellation callback.
        // Preserve that fact across this adapter boundary: an empty
        // callback stays empty (no indirect call per DP relaxation).
        f3dgr::initial_route::CancellationCallback factorized_should_cancel;
        if (should_cancel)
            factorized_should_cancel = cancellation_requested;
        const auto prof_dag_begin = V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
        initial_scaffold_layer_dag::Result factorized =
            initial_scaffold_layer_dag::solve(
            std::move(segment_domains), build_transition,
            shadow_cost, factorized_should_cancel,
            problem.objective_order, true, nullptr,
            f3dgr::routing_objective::config().enabled);
        if (V2_PROFILE)
            V2_PROF_DAG_NS += std::chrono::duration_cast<
                std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - prof_dag_begin).count();
        return factorized;
    };
    // Arc construction of a hot edge ahead of the main loop, in its intra-net
    // job (MYGR_V2_LA_INTRA_NET_ARCS): segment scoring with a job-local
    // exact objective cache (same objectives as the net's cache) and the
    // eager layer DAG of every generated candidate.  The main loop replays
    // the statistics, frontier and payloads in order; the layer-DAG profile
    // of each solve is kept per candidate and merged when it is consumed.
    auto v2_edge_dags = [&](int child, V2EdgeGenCpu& g) {
        const SeedEdgeCpu& seed_edge = seed_edges[parent_seed_edge[child]];
        std::vector<int> horizontal;
        std::vector<int> vertical;
        v2_edge_layer_domains(seed_edge, g.seed_layer, horizontal, vertical);
        f3dgr::initial_route::ExactPathObjectiveCache cache;
        auto score = [&](int layer, const auto& first, const auto& second) {
            const std::vector<int> path{IDX(layer, first.x, first.y),
                                        IDX(layer, second.x, second.y)};
            return cache.evaluate(path, [&]() { return evaluate_path(path); });
        };
        const initial_scaffold_layer_dag::Profile saved_profile =
            initial_scaffold_layer_dag::profile();
        g.dags.assign(g.generated.candidates.size(), V2CandDagCpu{});
        bool complete = true;
        for (std::size_t ci = 0; ci < g.generated.candidates.size(); ++ci) {
            const ScaffoldCandidate& candidate = g.generated.candidates[ci];
            V2CandDagCpu& d = g.dags[ci];
            std::vector<std::vector<initial_scaffold_layer_dag::SegmentOption>>
                segment_domains;
            bool frozen_mismatch = false;
            const auto prof_seg_begin = V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
            if (!v2_score_segments(seed_edge, parent[child], candidate,
                                   horizontal, vertical, score,
                                   segment_domains, d.missing_segment_domain,
                                   d.segment_score_evaluations,
                                   frozen_mismatch)) {
                complete = false;
                break;
            }
            if (V2_PROFILE)
                V2_PROF_SEG_NS += std::chrono::duration_cast<
                    std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - prof_seg_begin).count();
            if (d.missing_segment_domain) continue;
            initial_scaffold_layer_dag::resetProfile();
            d.factorized = v2_solve_dag(child, candidate,
                                        std::move(segment_domains));
            d.dag_profile = initial_scaffold_layer_dag::profile();
        }
        initial_scaffold_layer_dag::mutableProfile() = saved_profile;
        g.dags_done = complete;
        if (!complete) g.dags.clear();
    };
    // Speed (MYGR_V2_LA_INTRA_NET = minimum hot edges, 0 = off): inside a
    // parallel PALA batch, a net with enough hot tree edges publishes them as
    // jobs of the intra-net helper pool (candidate generation, and with
    // MYGR_V2_LA_INTRA_NET_ARCS the arcs' segment scoring and layer DAG), so
    // threads that finish their own nets help the slowest nets.  Per-thread
    // counters touched by a job (A* expansions, profile time, layer-DAG
    // profile) are moved to the net and re-added when the main loop consumes
    // the edge, so the net's deterministic work is unchanged.
    // MYGR_V2_LA_INTRA_NET_ARCS=2: every non-HBT tree edge becomes a job,
    // also in pass 0 (no hotspot table yet), not only the hot edges.
    const bool v2_jobs_all_edges =
        V2_LA_INTRA_NET_ARCS >= 2 && factorized_edge_domain;
    std::vector<V2EdgeGenCpu> v2_pre_gen;
    if (V2_LA_INTRA_NET > 0 && omp_in_parallel() &&
        (v2_jobs_all_edges || (V2_LA_RRR_Z_ACTIVE && V2_LA_RRR_Z > 0)) &&
        scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact &&
        !frozen_abstract_layer_assignment && layer_ctx != nullptr &&
        observed_search_resources == nullptr && !collect_work_stats) {
        std::vector<int> hot_children;
        for (int child = 0; child < static_cast<int>(seed_nodes.size());
             ++child) {
            if (parent[child] < 0) continue;
            const SeedEdgeCpu& edge = seed_edges[parent_seed_edge[child]];
            if (edge.fixed_hbt) continue;
            if (v2_jobs_all_edges) {
                hot_children.push_back(child);
                continue;
            }
            if (edge.abstract_path_edge) continue;
            const SeedNodeCpu& s = seed_nodes[parent[child]];
            const SeedNodeCpu& t = seed_nodes[child];
            if (V2_LA_RRR_HOT.any(s.die, std::min(s.x, t.x) - 1,
                                  std::min(s.y, t.y) - 1,
                                  std::max(s.x, t.x) + 1,
                                  std::max(s.y, t.y) + 1))
                hot_children.push_back(child);
        }
        if (static_cast<int>(hot_children.size()) >= V2_LA_INTRA_NET) {
            const auto prepass_begin = V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
            const int owner_thread = omp_get_thread_num();
            // Longest edges first: the A* window and the candidate count
            // grow with the edge span.
            auto edge_span = [&](int c) {
                const SeedNodeCpu& s = seed_nodes[parent[c]];
                const SeedNodeCpu& t = seed_nodes[c];
                return std::abs(s.x - t.x) + std::abs(s.y - t.y);
            };
            std::stable_sort(hot_children.begin(), hot_children.end(),
                             [&](int lhs, int rhs) {
                                 return edge_span(lhs) > edge_span(rhs);
                             });
            v2_pre_gen.resize(seed_nodes.size());
            V2JobGroup group;
            group.n = static_cast<int>(hot_children.size());
            group.run = [&](int job) {
                const int child = hot_children[job];
                V2EdgeGenCpu &g = v2_pre_gen[child];
                g.thread = omp_get_thread_num();
                const unsigned long long expansions_before =
                    V2_ASTAR_EXPANSIONS_TLS;
                const long long gen_ns_before = V2_NET_GEN_NS;
                v2_edge_generate(child, g);
                if (V2_LA_INTRA_NET_ARCS > 0 && factorized_edge_domain &&
                    g.fail_reason == nullptr)
                    v2_edge_dags(child, g);
                g.astar_expansions =
                    V2_ASTAR_EXPANSIONS_TLS - expansions_before;
                g.gen_ns = V2_NET_GEN_NS - gen_ns_before;
                V2_ASTAR_EXPANSIONS_TLS = expansions_before;
                V2_NET_GEN_NS = gen_ns_before;
                g.done = true;
            };
            v2_job_pool_run(group);
            if (V2_PROFILE) {
                // V2_PROFILE: pre-pass wall time and tasks run by helpers.
                V2_NET_PREPASS_NS += std::chrono::duration_cast<
                    std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - prepass_begin).count();
                V2_NET_PREPASS_TASKS += hot_children.size();
                for (int child : hot_children)
                    if (v2_pre_gen[child].thread != owner_thread)
                        V2_NET_PREPASS_STOLEN++;
            }
        }
    }

    for (int child = 0; child < static_cast<int>(seed_nodes.size()); ++child) {
        // V2_PROFILE: per-edge time in LA-RRR split by hot (Z/U candidates)
        // vs cold (L/straight only) edges.
        bool v2_edge_hot = false;
        struct V2EdgeTimer {
            std::chrono::steady_clock::time_point begin;
            const bool &hot;
            ~V2EdgeTimer() {
                if (!V2_PROFILE || !V2_LA_RRR_Z_ACTIVE) return;
                const long long ns = std::chrono::duration_cast<
                    std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - begin).count();
                (hot ? V2_PROF_HOT_NS : V2_PROF_COLD_NS) += ns;
                (hot ? V2_PROF_HOT_EDGES : V2_PROF_COLD_EDGES) += 1;
            }
        } v2_edge_timer{V2_PROFILE && V2_LA_RRR_Z_ACTIVE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{}, v2_edge_hot};
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        if (parent[child] < 0) continue;
        const int parent_node = parent[child];
        const SeedEdgeCpu& seed_edge =
            seed_edges[parent_seed_edge[child]];
        const bool evidence_edge_domain =
            scaffold_domain == InitialPlanarScaffoldDomainCpu::EvidenceDag ||
            (scaffold_domain ==
                 InitialPlanarScaffoldDomainCpu::ResidualEvidenceDag &&
             !seed_edge.sparse_breakpoints.empty());
        TreeEdge output_edge;
        output_edge.parent = parent_node;
        output_edge.child = child;
        output_edge.stable_id = seed_edge.stable_id;
        std::function<int(int)> selected_payload_builder;
        if (seed_edge.fixed_hbt) {
            Arc arc;
            arc.stable_id = stableWords(
                {seed_edge.stable_id, UINT64_C(0x4649584544)});
            arc.parent_layer = seed_edge.a == parent_node
                ? seed_edge.layer_at_a : seed_edge.layer_at_b;
            arc.child_layer = seed_edge.a == child
                ? seed_edge.layer_at_a : seed_edge.layer_at_b;
            arc.intrinsic = f3dgr::initial_route::zeroObjective();
            output_edge.arcs.push_back(arc);
        } else {
            const SeedNodeCpu& source = seed_nodes[parent_node];
            const SeedNodeCpu& target = seed_nodes[child];
            V2_SEED_EDGE_BOXES.push_back(
                {source.die, std::min(source.x, target.x),
                 std::min(source.y, target.y), std::max(source.x, target.x),
                 std::max(source.y, target.y)});
            if (target.die != source.die)
                V2_SEED_EDGE_BOXES.push_back(
                    {target.die, std::min(source.x, target.x),
                     std::min(source.y, target.y),
                     std::max(source.x, target.x),
                     std::max(source.y, target.y)});
            // Candidate generation (see v2_edge_generate): precomputed by
            // the intra-net jobs for hot edges, otherwise inline.
            V2EdgeGenCpu v2_gen_inline;
            V2EdgeGenCpu *v2_gen = &v2_gen_inline;
            if (child < static_cast<int>(v2_pre_gen.size()) &&
                v2_pre_gen[child].done) {
                v2_gen = &v2_pre_gen[child];
                V2_ASTAR_EXPANSIONS_TLS += v2_gen->astar_expansions;
                V2_NET_GEN_NS += v2_gen->gen_ns;
            } else {
                v2_edge_generate(child, v2_gen_inline);
            }
            if (v2_gen->fail_reason != nullptr)
                return fail_build(v2_gen->fail_stage, v2_gen->fail_reason,
                                  parent_seed_edge[child]);
            v2_edge_hot = v2_gen->hot;
            const int seed_layer = v2_gen->seed_layer;
            f3dgr::initial_planar_scaffold::GenerationInput &input =
                v2_gen->input;
            f3dgr::initial_planar_scaffold::GenerationResult &generated =
                v2_gen->generated;
            build_stats.complete_net_coupled_evidence_points +=
                generated.stats.coupled_topology_points;
            build_stats.coupled_z_templates +=
                generated.stats.coupled_z_templates;
            build_stats.coupled_three_bend_templates +=
                generated.stats.coupled_three_bend_templates;
            for (const ScaffoldCandidate& candidate :
                 generated.candidates) {
                record_scaffold_kind(
                    candidate.kind, candidate.monotonic,
                    build_stats.scaffold_geometry_straight,
                    build_stats.scaffold_geometry_l,
                    build_stats.scaffold_geometry_z,
                    build_stats.scaffold_geometry_three_bend,
                    build_stats.scaffold_geometry_monotonic,
                    build_stats.scaffold_geometry_dogleg);
            }

            const bool axis_aligned_source_edge =
                source.x == target.x || source.y == target.y;
            if (axis_aligned_source_edge) {
                build_stats.axis_aligned_source_edges++;
                const bool horizontal_axis = source.y == target.y;
                const bool has_orthogonal_hanan_evidence = std::any_of(
                    input.coupled_topology_points.begin(),
                    input.coupled_topology_points.end(),
                    [&](const auto& point) {
                        return horizontal_axis
                            ? point.point.y != source.y
                            : point.point.x != source.x;
                    });
                if (has_orthogonal_hanan_evidence)
                    build_stats
                        .axis_aligned_edges_with_orthogonal_hanan_evidence++;
                else
                    build_stats
                        .axis_aligned_edges_without_orthogonal_hanan_evidence++;
                const bool has_nonstraight_geometry = std::any_of(
                    generated.candidates.begin(),
                    generated.candidates.end(),
                    [](const ScaffoldCandidate& candidate) {
                        return candidate.kind != ScaffoldKind::Straight;
                    });
                if (has_nonstraight_geometry)
                    build_stats
                        .axis_aligned_edges_with_nonstraight_geometry++;
                else
                    build_stats
                        .axis_aligned_edges_without_alternative_evidence++;
            }

            std::vector<int> horizontal;
            std::vector<int> vertical;
            v2_edge_layer_domains(seed_edge, seed_layer, horizontal, vertical);
            using EndpointFrontier =
                f3dgr::initial_factorized_endpoint_frontier::Frontier<
                    PhysicalPathCpu>;
            EndpointFrontier endpoint_frontier(
                problem.objective_order, problem.layer_count);
            auto add_frontier_count = [&] (
                unsigned long long& destination,
                std::uint64_t added) {
                if (added >
                    std::numeric_limits<unsigned long long>::max() -
                        destination) {
                    destination =
                        std::numeric_limits<unsigned long long>::max();
                    build_stats
                        .factorized_endpoint_frontier_counter_saturated =
                            true;
                } else {
                    destination += static_cast<unsigned long long>(added);
                }
            };
            for (std::size_t v2_ci = 0; v2_ci < generated.candidates.size();
                 ++v2_ci) {
                const ScaffoldCandidate& candidate =
                    generated.candidates[v2_ci];
                if (cancellation_requested()) return fail_cancelled();
                if (!factorized_edge_domain) {
                    const auto enumeration =
                        f3dgr::initial_planar_scaffold::
                            enumerateSegmentLayerAssignments(
                                candidate, horizontal, vertical,
                                [&](const std::vector<int>& segment_layers) {
                                    if (cancellation_requested())
                                        return false;
                                    // LA-RRR Z/detour: keep both parallel
                                    // legs on one layer (pattern-routing
                                    // convention) to bound layer combos.
                                    if (V2_LA_RRR_Z_ACTIVE &&
                                        V2_LA_RRR_Z_SAME_LAYER &&
                                        segment_layers.size() == 3 &&
                                        segment_layers[0] !=
                                            segment_layers[2])
                                        return true;
                                    record_materializer_validation();
                                    std::vector<int> path;
                                    if (!build_physical_scaffold_path(
                                            candidate, segment_layers,
                                            path))
                                        return true;
                                    return add_arc(
                                        output_edge, std::move(path),
                                        scaffold_arc_stable_id(
                                            seed_edge, candidate,
                                            segment_layers),
                                        candidate.kind,
                                        candidate.monotonic,
                                        axis_aligned_source_edge, nullptr,
                                        true, replay_scaffold_timing_cost(
                                            child, candidate, segment_layers));
                                });
                    if (enumeration.stopped_by_visitor)
                        return fail_cancelled();
                    if (!enumeration.feasible &&
                        enumeration.failure !=
                            f3dgr::initial_planar_scaffold::
                                LayerAssignmentFailure::
                                    MissingDirectionLayer)
                        return fail_build(
                            "candidate", "scaffold_layer_assignment",
                            parent_seed_edge[child]);
                    continue;
                }

                // Scored ahead by the intra-net job (MYGR_V2_LA_INTRA_NET_ARCS)?
                V2CandDagCpu* v2_pre_dag =
                    v2_gen->dags_done && v2_ci < v2_gen->dags.size()
                        ? &v2_gen->dags[v2_ci] : nullptr;
                std::vector<std::vector<
                    initial_scaffold_layer_dag::SegmentOption>>
                    segment_domains;
                bool missing_segment_domain = false;
                if (v2_pre_dag != nullptr) {
                    build_stats.factorized_segment_score_evaluations +=
                        v2_pre_dag->segment_score_evaluations;
                    missing_segment_domain =
                        v2_pre_dag->missing_segment_domain;
                } else {
                    const auto prof_seg_begin =
                        V2_PROFILE ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
                    unsigned long long evaluations = 0;
                    bool frozen_mismatch = false;
                    const bool scored = v2_score_segments(
                        seed_edge, parent_node, candidate, horizontal,
                        vertical,
                        [&](int layer, const auto& first, const auto& second) {
                            return frozen_abstract_layer_assignment
                                ? score_unit_wire(
                                      layer, first.x, first.y,
                                      second.x, second.y)
                                : score_path(
                                      {IDX(layer, first.x, first.y),
                                       IDX(layer, second.x, second.y)});
                        },
                        segment_domains, missing_segment_domain, evaluations,
                        frozen_mismatch);
                    build_stats.factorized_segment_score_evaluations +=
                        evaluations;
                    if (!scored)
                        return frozen_mismatch
                            ? fail_build("frozen_abstract",
                                         "unit_step_count_mismatch",
                                         parent_seed_edge[child])
                            : fail_cancelled();
                    if (V2_PROFILE)
                        V2_PROF_SEG_NS += std::chrono::duration_cast<
                            std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() -
                            prof_seg_begin).count();
                }
                if (missing_segment_domain) {
                    build_stats.factorized_infeasible_geometries++;
                    continue;
                }
                // The mandatory all-net LA pass has no cancellation callback.
                // Preserve that fact across this adapter boundary: wrapping
                // an empty callback in a non-empty lambda made every one of
                // the exact DP relaxations execute an unnecessary indirect
                // call.  Resumable callers still retain their callback.
                f3dgr::initial_route::CancellationCallback
                    factorized_should_cancel;
                if (should_cancel)
                    factorized_should_cancel = cancellation_requested;
                if (frozen_abstract_layer_assignment) {
                    auto deferred_domains = std::move(segment_domains);
                    auto deferred_points = candidate.points;
                    auto deferred_layer_choices = std::make_shared<
                        std::vector<std::vector<int>>>();
                    const SeedEdgeCpu deferred_seed_edge = seed_edge;
                    const ScaffoldKind deferred_kind = candidate.kind;
                    const bool deferred_monotonic = candidate.monotonic;
                    const bool deferred_axis_aligned =
                        axis_aligned_source_edge;
                    ::f3dgr::td::PalaEdgeTiming deferred_timing_edge;
                    if (td_tree.active)
                        ::f3dgr::td::palaEdgeTiming(td_cfg, td_tree,
                            seed_edge.a, seed_edge.b, parent_node,
                            seed_nodes[parent_node].die, candidate.points,
                            deferred_timing_edge);
                    output_edge.implicit_arc_builder =
                        [deferred_domains = std::move(deferred_domains),
                         deferred_points = std::move(deferred_points),
                         deferred_seed_edge, deferred_kind,
                         deferred_monotonic, deferred_axis_aligned,
                         deferred_timing_edge, &td_cfg, &td_tree,
                         deferred_layer_choices,
                         layer_ctx, net_id, &build_stats,
                         scaffold_arc_stable_id, record_scaffold_kind,
                         factorized_should_cancel,
                         objective_order = problem.objective_order]
                        (const std::vector<Objective>& child_objectives,
                         const std::vector<std::uint64_t>&) mutable {
                        // The builder is invoked exactly once by the
                        // postorder tree recurrence.  Consume its captured
                        // domains in place instead of copying a vector of
                        // vectors (and all segment-option buffers) per run.
                        std::reverse(deferred_domains.begin(),
                                     deferred_domains.end());
                        std::reverse(deferred_points.begin(),
                                     deferred_points.end());
                        auto& terminal_domain = deferred_domains.front();
                        terminal_domain.erase(
                            std::remove_if(
                                terminal_domain.begin(),
                                terminal_domain.end(),
                                [&](auto& option) {
                                    if (option.layer < 0 ||
                                        option.layer >= static_cast<int>(
                                            child_objectives.size()) ||
                                        !child_objectives[option.layer].feasible)
                                        return true;
                                    return false;
                                }),
                            terminal_domain.end());
                        if (terminal_domain.empty()) return std::vector<Arc>{};
                        const std::size_t deferred_segment_count =
                            deferred_domains.size();

                        struct CachedStep {
                            bool computed = false;
                            bool feasible = false;
                            Objective additive;
                            initial_scaffold_layer_dag::InlineVector<
                                initial_scaffold_layer_dag::ShadowDelta, 16>
                                shadow;
                        };
                        std::vector<CachedStep> step_cache(
                            (deferred_domains.size() > 1
                                 ? deferred_domains.size() - 1 : 0) *
                            static_cast<std::size_t>(L));
                        std::vector<std::pair<int, double>>
                            via_step_area_scratch;
                        const auto reversed_transition =
                            [&](std::size_t junction,
                                int from_layer,
                                int to_layer) {
                                initial_scaffold_layer_dag::TransitionOption out;
                                out.additive =
                                    f3dgr::initial_route::zeroObjective();
                                if (junction + 1 >=
                                    deferred_points.size() - 1)
                                    return out;
                                const auto& bend =
                                    deferred_points[junction + 1];
                                if (from_layer == to_layer) {
                                    out.feasible = true;
                                    return out;
                                }
                                if (!rsmt_same_die_layer_interval_cpu(
                                        from_layer, to_layer))
                                    return out;
                                for (int lower =
                                         std::min(from_layer, to_layer);
                                     lower < std::max(from_layer, to_layer);
                                     ++lower) {
                                    if (junction + 1 >=
                                            deferred_segment_count ||
                                        lower < 0 || lower >= L)
                                        return initial_scaffold_layer_dag::
                                            TransitionOption{};
                                    CachedStep& cached = step_cache[
                                        junction * L + lower];
                                    if (!cached.computed) {
                                        cached.computed = true;
                                        cached.additive =
                                            f3dgr::initial_route::zeroObjective();
                                        if (full_stack_same_die_layer_cpu(
                                                lower, lower + 1)) {
                                            via_step_area_scratch.clear();
                                            if (layer_ctx
                                                    ->available_via_step_area_deltas(
                                                        lower, lower + 1,
                                                        bend.x, bend.y,
                                                        via_step_area_scratch,
                                                        1.0)) {
                                                cached.additive.
                                                    ordinary_via_span = 1;
                                                bool access_feasible = true;
                                                if (layer_ctx
                                                        ->physical_access_search_enabled) {
                                                    ResourceUnionCpu via_resource;
                                                    via_resource.via_steps.emplace(
                                                        std::make_tuple(
                                                            lower, bend.x,
                                                            bend.y),
                                                        1);
                                                    const Objective via_access =
                                                        evaluateResourceUnion(
                                                            via_resource,
                                                            *layer_ctx);
                                                    access_feasible =
                                                        via_access.feasible;
                                                    if (access_feasible) {
                                                        cached.additive.
                                                            physical_access_energy_delta =
                                                                via_access.
                                                                    physical_access_energy_delta;
                                                    }
                                                }
                                                if (access_feasible) {
                                                    addPinViaStackPrice(
                                                        cached.additive,
                                                        lower, lower + 1,
                                                        bend.x, bend.y);
                                                    cached.shadow.reserve(
                                                        via_step_area_scratch.size());
                                                    for (const auto& delta :
                                                         via_step_area_scratch)
                                                        cached.shadow.push_back(
                                                            {delta.first,
                                                             delta.second});
                                                    cached.feasible = true;
                                                }
                                            }
                                        }
                                    }
                                    if (!cached.feasible)
                                        return initial_scaffold_layer_dag::
                                            TransitionOption{};
                                    out.additive =
                                        f3dgr::initial_route::addObjectives(
                                            out.additive, cached.additive);
                                    out.shadow.append(
                                        cached.shadow.begin(),
                                        cached.shadow.end());
                                }
                                if (f3dgr::routing_objective::config().enabled)
                                    initial_scaffold_layer_dag::
                                        unionCoLocatedViaLandingShadows(out);
                                if (deferred_timing_edge.active)
                                    out.additive.timing_cost += td_cfg.gamma *
                                        ::f3dgr::td::palaBendViaStackPricePs(
                                            td_cfg, td_tree, deferred_timing_edge,
                                            deferred_segment_count - junction - 1,
                                            to_layer, from_layer);
                                out.feasible = true;
                                return out;
                            };
                        const auto deferred_shadow_cost =
                            [layer_ctx](int idx, double added) {
                                if (idx < 0 || !std::isfinite(added) ||
                                    added < 0.0 ||
                                    idx >= static_cast<int>(
                                        layer_ctx
                                            ->ordinary_via_shadow_edge_demand
                                            .size()) ||
                                    layer_ctx->capacity_cpu == nullptr ||
                                    idx >= static_cast<int>(
                                        layer_ctx->capacity_cpu->size()))
                                    return std::numeric_limits<double>::quiet_NaN();
                                const double capacity = std::max(
                                    0.0, static_cast<double>(
                                        (*layer_ctx->capacity_cpu)[idx]));
                                if (f3dgr::routing_objective::config().enabled)
                                    return f3dgr::initial_route::resourceAdditionCostUm(
                                        capacity, layer_ctx->official_wire_background_demand(idx) +
                                            std::max(0.0, layer_ctx->ordinary_via_shadow_edge_demand[idx]),
                                        added, true);
                                if (capacity <= 0.001) return 0.0;
                                const double before = std::max(
                                    0.0,
                                    layer_ctx
                                        ->ordinary_via_shadow_edge_demand[idx]);
                                return ((before + added) *
                                            (before + added) -
                                        before * before) /
                                       capacity;
                            };
                        const auto factorized =
                            initial_scaffold_layer_dag::solve(
                                std::move(deferred_domains),
                                reversed_transition,
                                deferred_shadow_cost,
                                factorized_should_cancel,
                                objective_order,
                                false,
                                &child_objectives,
                                f3dgr::routing_objective::config().enabled);
                        // Restore the original parent-to-child orientation
                        // needed by stable IDs and winner materialization.
                        std::reverse(deferred_points.begin(),
                                     deferred_points.end());
                        auto add_count = [&](unsigned long long& destination,
                                             std::uint64_t added) {
                            if (added >
                                std::numeric_limits<unsigned long long>::max() -
                                    destination) {
                                destination = std::numeric_limits<
                                    unsigned long long>::max();
                                build_stats.factorized_counter_saturated = true;
                            } else {
                                destination += static_cast<unsigned long long>(
                                    added);
                            }
                        };
                        add_count(build_stats.factorized_segment_options,
                                  factorized.stats.segment_options);
                        add_count(build_stats.factorized_transition_options,
                                  factorized.stats.transition_options);
                        add_count(build_stats.factorized_states,
                                  factorized.stats.states_visited);
                        add_count(build_stats.represented_cartesian_assignments,
                                  factorized.stats
                                      .represented_cartesian_assignments);
                        add_count(build_stats.published_endpoint_arcs,
                                  factorized.stats.published_endpoint_arcs);
                        build_stats.max_factorized_frontier = std::max(
                            build_stats.max_factorized_frontier,
                            static_cast<unsigned long long>(
                                factorized.stats.max_frontier_states));
                        build_stats.factorized_counter_saturated =
                            build_stats.factorized_counter_saturated ||
                            factorized.stats.counter_saturated;
                        if (!factorized.feasible) return std::vector<Arc>{};
                        ++build_stats.factorized_solved_geometries;
                        std::vector<Arc> arcs;
                        arcs.reserve(factorized.assignments.size());
                        deferred_layer_choices->clear();
                        deferred_layer_choices->reserve(
                            factorized.assignments.size());
                        for (const auto& assignment :
                             factorized.assignments) {
                            std::vector<int> original_layers(
                                assignment.segment_layers.rbegin(),
                                assignment.segment_layers.rend());
                            if (original_layers.empty())
                                return std::vector<Arc>{};
                            const int child_layer = original_layers.back();
                            if (child_layer < 0 ||
                                child_layer >= static_cast<int>(
                                    child_objectives.size()) ||
                                !child_objectives[child_layer].feasible)
                                return std::vector<Arc>{};
                            ScaffoldCandidate deferred_candidate;
                            deferred_candidate.points = deferred_points;
                            deferred_candidate.kind = deferred_kind;
                            deferred_candidate.monotonic =
                                deferred_monotonic;
                            const std::uint64_t stable_id =
                                scaffold_arc_stable_id(
                                    deferred_seed_edge,
                                    deferred_candidate,
                                    original_layers);
                            Arc arc;
                            arc.stable_id = stable_id;
                            arc.parent_layer = original_layers.front();
                            arc.child_layer = child_layer;
                            arc.intrinsic =
                                f3dgr::initial_route::subtractObjectives(
                                    assignment.objective,
                                    child_objectives[child_layer]);
                            arc.payload_index = -1;
                            arcs.push_back(std::move(arc));
                            deferred_layer_choices->push_back(
                                std::move(original_layers));
                            record_scaffold_kind(
                                deferred_kind, deferred_monotonic,
                                build_stats.scaffold_arcs_straight,
                                build_stats.scaffold_arcs_l,
                                build_stats.scaffold_arcs_z,
                                build_stats.scaffold_arcs_three_bend,
                                build_stats.scaffold_arcs_monotonic,
                                build_stats.scaffold_arcs_dogleg);
                        }
                        return arcs;
                    };
                    selected_payload_builder =
                        [deferred_layer_choices,
                         deferred_points = candidate.points,
                         deferred_seed_edge, deferred_kind,
                         deferred_monotonic, deferred_axis_aligned,
                         &path_pool, scaffold_arc_stable_id]
                        (int arc_index) {
                            if (arc_index < 0 ||
                                arc_index >= static_cast<int>(
                                    deferred_layer_choices->size()))
                                return -1;
                            PhysicalPathCpu payload;
                            payload.scaffold_kind = deferred_kind;
                            payload.scaffold_monotonic = deferred_monotonic;
                            payload.axis_aligned_source_edge =
                                deferred_axis_aligned;
                            payload.deferred_points = deferred_points;
                            payload.deferred_segment_layers =
                                (*deferred_layer_choices)[arc_index];
                            payload.deferred_factorized = true;
                            ScaffoldCandidate deferred_candidate;
                            deferred_candidate.points = deferred_points;
                            deferred_candidate.kind = deferred_kind;
                            deferred_candidate.monotonic =
                                deferred_monotonic;
                            payload.stable_id = scaffold_arc_stable_id(
                                deferred_seed_edge, deferred_candidate,
                                payload.deferred_segment_layers);
                            const int payload_index =
                                static_cast<int>(path_pool.size());
                            path_pool.push_back(std::move(payload));
                            return payload_index;
                        };
                    continue;
                }
                if (v2_pre_dag != nullptr)
                    initial_scaffold_layer_dag::mergeProfile(
                        v2_pre_dag->dag_profile);
                const initial_scaffold_layer_dag::Result factorized =
                    v2_pre_dag != nullptr
                        ? std::move(v2_pre_dag->factorized)
                        : v2_solve_dag(child, candidate,
                                       std::move(segment_domains));
                auto add_factorized_count = [&] (
                    unsigned long long& destination,
                    std::uint64_t added) {
                    if (added >
                        std::numeric_limits<unsigned long long>::max() -
                            destination) {
                        destination =
                            std::numeric_limits<unsigned long long>::max();
                        build_stats.factorized_counter_saturated = true;
                    } else {
                        destination +=
                            static_cast<unsigned long long>(added);
                    }
                };
                add_factorized_count(
                    build_stats.factorized_segment_options,
                    factorized.stats.segment_options);
                add_factorized_count(
                    build_stats.factorized_transition_options,
                    factorized.stats.transition_options);
                add_factorized_count(
                    build_stats.factorized_states,
                    factorized.stats.states_visited);
                add_factorized_count(
                    build_stats.represented_cartesian_assignments,
                    factorized.stats.represented_cartesian_assignments);
                add_factorized_count(
                    build_stats.published_endpoint_arcs,
                    factorized.stats.published_endpoint_arcs);
                build_stats.max_factorized_frontier = std::max(
                    build_stats.max_factorized_frontier,
                    static_cast<unsigned long long>(
                        factorized.stats.max_frontier_states));
                build_stats.factorized_counter_saturated =
                    build_stats.factorized_counter_saturated ||
                    factorized.stats.counter_saturated;
                if (factorized.cancelled) return fail_cancelled();
                if (!factorized.feasible) {
                    if (factorized.failure ==
                        initial_scaffold_layer_dag::Failure::
                            NoFeasibleAssignment) {
                        build_stats.factorized_infeasible_geometries++;
                        continue;
                    }
                    return fail_build(
                        "candidate", "factorized_layer_dag",
                        parent_seed_edge[child]);
                }
                build_stats.factorized_solved_geometries++;
                for (const initial_scaffold_layer_dag::Assignment& assignment :
                     factorized.assignments) {
                    if (cancellation_requested())
                        return fail_cancelled();
                    if (candidate.points.size() < 2 ||
                        assignment.segment_layers.size() + 1 !=
                            candidate.points.size())
                        return fail_build(
                            "candidate", "factorized_deferred_payload",
                            parent_seed_edge[child]);
                    // The factorized solver has already proved this complete
                    // geometry/layer assignment feasible.  Count every such
                    // arc in domain telemetry, then quotient only by the two
                    // endpoint layers visible to the whole-tree recurrence.
                    // No geometry is skipped and no endpoint state is capped.
                    record_scaffold_kind(
                        candidate.kind, candidate.monotonic,
                        build_stats.scaffold_arcs_straight,
                        build_stats.scaffold_arcs_l,
                        build_stats.scaffold_arcs_z,
                        build_stats.scaffold_arcs_three_bend,
                        build_stats.scaffold_arcs_monotonic,
                        build_stats.scaffold_arcs_dogleg);
                    if (axis_aligned_source_edge &&
                        candidate.kind != ScaffoldKind::Straight)
                        build_stats
                            .nonstraight_exact_feasible_arcs_on_axis_edges++;
                    const std::uint64_t stable_id =
                        scaffold_arc_stable_id(
                            seed_edge, candidate,
                            assignment.segment_layers);
                    PhysicalPathCpu payload;
                    payload.stable_id = stable_id;
                    payload.scaffold_kind = candidate.kind;
                    payload.scaffold_monotonic = candidate.monotonic;
                    payload.axis_aligned_source_edge =
                        axis_aligned_source_edge;
                    payload.deferred_points = candidate.points;
                    payload.deferred_segment_layers =
                        assignment.segment_layers;
                    payload.deferred_factorized = true;
                    const auto submit = endpoint_frontier.submit(
                        {assignment.start_layer, assignment.end_layer},
                        assignment.objective, stable_id,
                        assignment.segment_layers,
                        std::move(payload));
                    if (submit == f3dgr::
                            initial_factorized_endpoint_frontier::
                                SubmitResult::Invalid)
                        return fail_build(
                            "candidate", "factorized_endpoint_frontier",
                            parent_seed_edge[child]);
                    add_frontier_count(
                        build_stats
                            .factorized_endpoint_frontier_submissions,
                        1);
                    if (submit == f3dgr::
                            initial_factorized_endpoint_frontier::
                                SubmitResult::Inserted)
                        add_frontier_count(
                            build_stats
                                .factorized_endpoint_frontier_unique,
                            1);
                    else if (submit == f3dgr::
                                 initial_factorized_endpoint_frontier::
                                     SubmitResult::Replaced)
                        add_frontier_count(
                            build_stats
                                .factorized_endpoint_frontier_replacements,
                            1);
                    else
                        add_frontier_count(
                            build_stats
                                .factorized_endpoint_frontier_dominated,
                            1);
                }
            }

            if (factorized_edge_domain &&
                !frozen_abstract_layer_assignment) {
                const auto& frontier_stats = endpoint_frontier.stats();
                build_stats
                    .factorized_endpoint_frontier_counter_saturated =
                        build_stats
                            .factorized_endpoint_frontier_counter_saturated ||
                        frontier_stats.counter_saturated;
                if (!frontier_stats.accountingValid(
                        endpoint_frontier.size()))
                    return fail_build(
                        "candidate",
                        "factorized_endpoint_frontier_accounting",
                        parent_seed_edge[child]);

                auto retained = endpoint_frontier.release();
                for (auto& entry : retained) {
                    if (cancellation_requested()) return fail_cancelled();
                    Arc arc;
                    arc.stable_id = entry.stable_id;
                    arc.parent_layer = entry.endpoint.parent_layer;
                    arc.child_layer = entry.endpoint.child_layer;
                    arc.intrinsic = entry.objective;
                    arc.payload_index =
                        static_cast<int>(path_pool.size());
                    path_pool.push_back(std::move(entry.payload));
                    output_edge.arcs.push_back(std::move(arc));
                }
            }
        }
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        std::sort(output_edge.arcs.begin(), output_edge.arcs.end(),
                  [](const Arc& lhs, const Arc& rhs) {
                      if (lhs.stable_id != rhs.stable_id)
                          return lhs.stable_id < rhs.stable_id;
                      if (lhs.parent_layer != rhs.parent_layer)
                          return lhs.parent_layer < rhs.parent_layer;
                      return lhs.child_layer < rhs.child_layer;
                  });
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        if (output_edge.arcs.empty() &&
            !output_edge.implicit_arc_builder)
            return fail_build("candidate", "empty_arc_domain",
                              parent_seed_edge[child]);
        const int output_edge_id = static_cast<int>(problem.edges.size());
        problem.edges.push_back(std::move(output_edge));
        selected_payload_builders.push_back(
            std::move(selected_payload_builder));
        problem.nodes[parent_node].child_edges.push_back(output_edge_id);
    }
    for (TreeNode& node : problem.nodes) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_validation();
        std::sort(node.child_edges.begin(), node.child_edges.end(),
                  [&](int lhs, int rhs) {
                      const TreeEdge& left = problem.edges[lhs];
                      const TreeEdge& right = problem.edges[rhs];
                      if (problem.nodes[left.child].stable_id !=
                          problem.nodes[right.child].stable_id)
                          return problem.nodes[left.child].stable_id <
                                 problem.nodes[right.child].stable_id;
                      return left.stable_id < right.stable_id;
                  });
        if (cancellation_requested()) return fail_cancelled();
    }
    std::vector<std::pair<int, double>> interval_shadow_scratch;
    std::vector<std::pair<int, double>> interval_step_scratch;
    auto base_interval_cost = [&](int node, int lo, int hi) {
        if (node < 0 || node >= static_cast<int>(seed_nodes.size()) ||
            lo < 0 || hi < lo || hi >= L ||
            three_d_layer_to_die[lo] != seed_nodes[node].die ||
            three_d_layer_to_die[hi] != seed_nodes[node].die ||
            !rsmt_same_die_layer_interval_cpu(lo, hi))
            return Objective{};
        if (lo == hi) return f3dgr::initial_route::zeroObjective();
        // A junction interval contains only the adjacent ordinary-via cuts at
        // one GCell.  Price that typed footprint directly instead of building
        // a ResourceUnion (unordered_map + map) and hashing a two-node path for
        // every DP state.  The fallback retains the general evaluator for the
        // richer Physical-Pattern access/observation modes.
        if (layer_ctx->physical_access_search_enabled ||
            observed_search_resources != nullptr)
            return score_path({
                IDX(lo, seed_nodes[node].x, seed_nodes[node].y),
                IDX(hi, seed_nodes[node].x, seed_nodes[node].y)});

        Objective result = f3dgr::initial_route::zeroObjective();
        interval_shadow_scratch.clear();
        const int x = seed_nodes[node].x;
        const int y = seed_nodes[node].y;
        for (int lower = lo; lower < hi; ++lower) {
            if (!full_stack_same_die_layer_cpu(lower, lower + 1))
                return Objective{};
            result.ordinary_via_span++;
            if (layer_ctx->ordinary_via_negotiated_history != nullptr) {
                const int via_index = ordinary_via_resource_index_cpu(
                    lower, x, y);
                if (via_index < 0 || via_index >= static_cast<int>(
                        layer_ctx->ordinary_via_negotiated_history->size()))
                    return Objective{};
                const double history =
                    (*layer_ctx->ordinary_via_negotiated_history)[via_index];
                if (!std::isfinite(history) || history < 0.0)
                    return Objective{};
                result.negotiated_history_load += history;
                result.negotiated_via_history_load += history;
            }
        }
        // Price the complete stack as one typed footprint.  Its two outer
        // layers use the technology landing model; every strict interior
        // layer uses the fixed half-track model.  Decomposing it into
        // adjacent two-layer stacks would turn every interior layer into two
        // endpoint landings and would not match canonical replay.
        interval_step_scratch.clear();
        if (!layer_ctx->available_via_step_area_deltas(
                lo, hi, x, y, interval_step_scratch, 1.0))
            return Objective{};
        interval_shadow_scratch.insert(
            interval_shadow_scratch.end(),
            interval_step_scratch.begin(),
            interval_step_scratch.end());
        std::sort(interval_shadow_scratch.begin(),
                  interval_shadow_scratch.end(),
                  [](const auto& lhs, const auto& rhs) {
                      return lhs.first < rhs.first;
                  });
        for (std::size_t first = 0;
             first < interval_shadow_scratch.size();) {
            const int resource = interval_shadow_scratch[first].first;
            double added = 0.0;
            std::size_t next = first;
            while (next < interval_shadow_scratch.size() &&
                   interval_shadow_scratch[next].first == resource) {
                added += interval_shadow_scratch[next].second;
                ++next;
            }
            if (resource < 0 || !std::isfinite(added) || added < 0.0 ||
                resource >= static_cast<int>(
                    layer_ctx->ordinary_via_shadow_edge_demand.size()) ||
                layer_ctx->capacity_cpu == nullptr ||
                resource >= static_cast<int>(
                    layer_ctx->capacity_cpu->size()))
                return Objective{};
            const double capacity = std::max(
                0.0, static_cast<double>(
                    (*layer_ctx->capacity_cpu)[resource]));
            if (capacity > 0.001) {
                const double before = std::max(
                    0.0,
                    layer_ctx->ordinary_via_shadow_edge_demand[resource]);
                result.via_landing_shadow_delta +=
                    ((before + added) * (before + added) - before * before) /
                    capacity;
            }
            if (f3dgr::routing_objective::config().enabled) {
                const double before = layer_ctx->official_wire_background_demand(resource) +
                    std::max(0.0, layer_ctx->ordinary_via_shadow_edge_demand[resource]);
                result.resource_cost_um += f3dgr::initial_route::resourceAdditionCostUm(
                    capacity, before, added, true);
            }
            first = next;
        }
        if (!std::isfinite(result.negotiated_history_load) ||
            !std::isfinite(result.negotiated_via_history_load) ||
            !std::isfinite(result.via_landing_shadow_delta))
            return Objective{};
        addPinViaStackPrice(result, lo, hi, x, y);
        return result;
    };
    // Timing retains the complete stack R*C cross term.
    problem.interval_cost = [&](int node, int lo, int hi) {
        Objective result = base_interval_cost(node, lo, hi);
        if (td_tree.active && result.feasible && hi > lo)
            result.timing_cost += td_cfg.gamma *
                ::f3dgr::td::palaNodeStackPricePs(td_cfg, td_tree, node, lo, hi);
        return result;
    };
    // Frozen Pi makes the common resource-only stack additive by cut. The
    // legacy footprint has separate endpoint/interior terms. Active timing
    // contains R_stack*C_stack/2, so neither shortcut applies; use the
    // existing general interval recurrence for that case.
    problem.additive_interval_chain =
        f3dgr::routing_objective::config().enabled && !td_tree.active;
    problem.endpoint_separable_interval_chain =
        !f3dgr::routing_objective::config().enabled && !td_tree.active;

    materializer_profile.materializer_edge_build_sec +=
        std::chrono::duration<double>(MaterializerClock::now() -
                                      materializer_phase_begin).count();
    materializer_phase_begin = MaterializerClock::now();
    const auto whole_tree_recurrence_begin = materializer_phase_begin;
    const Solution solution =
        f3dgr::initial_route::solve(
            problem, should_cancel, collect_work_stats);
    materializer_profile.materializer_whole_tree_recurrence_sec +=
        std::chrono::duration<double>(MaterializerClock::now() -
                                      whole_tree_recurrence_begin).count();
    const auto winner_materialization_begin = MaterializerClock::now();
    build_stats.solver_work = solution.work_stats;
    if (solution.cancelled) return fail_cancelled();
    if (!solution.feasible ||
        solution.selected_arc_by_edge.size() != problem.edges.size())
        return fail_build("dp", "infeasible");
    for (int edge_id = 0; edge_id < static_cast<int>(problem.edges.size());
         ++edge_id) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_traceback();
        const int arc_id = solution.selected_arc_by_edge[edge_id];
        if (arc_id < 0 ||
            arc_id >= static_cast<int>(problem.edges[edge_id].arcs.size()))
            return discard_invalid_published_candidate();
        const Arc& arc = problem.edges[edge_id].arcs[arc_id];
        int payload_index = arc.payload_index;
        if (payload_index < 0 &&
            edge_id < static_cast<int>(selected_payload_builders.size()) &&
            selected_payload_builders[edge_id])
            payload_index = selected_payload_builders[edge_id](arc_id);
        if (payload_index < 0) continue;  // fixed legalized HBT
        if (payload_index >= static_cast<int>(path_pool.size()))
            return discard_invalid_published_candidate();
        PhysicalPathCpu& selected = path_pool[payload_index];
        if (selected.deferred_factorized) {
            ScaffoldCandidate deferred_candidate;
            deferred_candidate.points = selected.deferred_points;
            if (!build_physical_scaffold_path(
                    deferred_candidate,
                    selected.deferred_segment_layers,
                    selected.nodes))
                return fail_build(
                    "traceback", "factorized_winner_materialization",
                    edge_id);
            if (!frozen_abstract_layer_assignment) {
                record_factorized_closure_replay();
                const auto scored =
                    f3dgr::initial_route::evaluateCandidateArcObjective(
                        build_stats.candidate_arc_score_evaluations,
                        build_stats.materializer_work_saturated,
                        collect_work_stats, cancellation_requested,
                        [&]() { return score_path(selected.nodes); });
                if (scored.cancelled) return fail_cancelled();
                Objective replayed = scored.objective;
                replayed.timing_cost = replay_scaffold_timing_cost(
                    problem.edges[edge_id].child, deferred_candidate,
                    selected.deferred_segment_layers);
                if (!replayed.feasible || !std::isfinite(replayed.timing_cost) ||
                    f3dgr::initial_route::compareObjectives(
                        replayed, arc.intrinsic) != 0) {
                    factorized_objective_mismatch = true;
                    build_stats.factorized_objective_closure_reject++;
                    return fail_build(
                        "traceback", "factorized_objective_closure",
                        edge_id);
                }
                build_stats.factorized_objective_closure_pass++;
            }
            selected.deferred_points.clear();
            selected.deferred_segment_layers.clear();
            selected.deferred_factorized = false;
        }
        selected_paths.push_back(selected.nodes);
        if (frozen_abstract_layer_assignment) {
            build_stats.frozen_unit_step_runs++;
            bool changed_layer = false;
            for (std::size_t point = 1;
                 point < selected.nodes.size(); ++point) {
                const GridCoord previous =
                    IDX_decode(selected.nodes[point - 1]);
                const GridCoord current = IDX_decode(selected.nodes[point]);
                if (previous.l == current.l) {
                    build_stats.frozen_unit_wire_steps +=
                        static_cast<unsigned long long>(
                            std::abs(previous.x - current.x) +
                            std::abs(previous.y - current.y));
                } else {
                    changed_layer = true;
                    build_stats.frozen_interior_layer_transitions++;
                }
            }
            if (changed_layer)
                build_stats.frozen_runs_with_interior_layer_change++;
        }
        record_scaffold_kind(
            selected.scaffold_kind, selected.scaffold_monotonic,
            build_stats.scaffold_selected_straight,
            build_stats.scaffold_selected_l,
            build_stats.scaffold_selected_z,
            build_stats.scaffold_selected_three_bend,
            build_stats.scaffold_selected_monotonic,
            build_stats.scaffold_selected_dogleg);
        if (selected.axis_aligned_source_edge &&
            selected.scaffold_kind != ScaffoldKind::Straight)
            build_stats.nonstraight_selected_on_axis_edges++;
    }
    for (int node = 0; node < static_cast<int>(seed_nodes.size()); ++node) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_traceback();
        const int lo = solution.junction_lo[node];
        const int hi = solution.junction_hi[node];
        if (lo < 0 || hi <= lo) continue;
        if (!rsmt_same_die_layer_interval_cpu(lo, hi) ||
            !IDX_in_bounds(lo, seed_nodes[node].x, seed_nodes[node].y) ||
            !IDX_in_bounds(hi, seed_nodes[node].x, seed_nodes[node].y))
            return discard_invalid_published_candidate();
        selected_paths.push_back({
            IDX(lo, seed_nodes[node].x, seed_nodes[node].y),
            IDX(hi, seed_nodes[node].x, seed_nodes[node].y)});
    }
    materializer_profile.materializer_winner_materialization_sec +=
        std::chrono::duration<double>(MaterializerClock::now() -
                                      winner_materialization_begin).count();

    materializer_profile.materializer_tree_solve_sec +=
        std::chrono::duration<double>(MaterializerClock::now() -
                                      materializer_phase_begin).count();
    materializer_phase_begin = MaterializerClock::now();

    // The selected paths already carry the exact terminal access and
    // canonical physical resource image.  Representation-only collinear
    // merging is performed once by final guide normalization, so Layer
    // Assignment proceeds directly to canonical pair emission.

    materializer_profile.materializer_terminal_cleanup_sec +=
        std::chrono::duration<double>(MaterializerClock::now() -
                                      materializer_phase_begin).count();
    materializer_phase_begin = MaterializerClock::now();

    for (const auto& path : selected_paths) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_traceback();
        appendPathPairs(path, pairs);
    }

    if (cancellation_requested()) return fail_cancelled();
    build_stats.contracted_nodes = seed_nodes.size();
    build_stats.tree_edges = problem.edges.size();
    for (const TreeEdge& edge : problem.edges) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_traceback();
        build_stats.candidate_arcs += edge.arcs.size();
    }
    build_stats.selected_arcs = problem.edges.size();
    build_stats.additive_objective = solution.additive_objective;
    ResourceUnionReplayCountsCpu union_replay_counts;
    const bool reuse_final_resources = laFinalResourceReuseEnabledCpu();
    build_stats.exact_union_objective = evaluatePaths(
        selected_paths, net_id, *layer_ctx, true,
        &build_stats.canonical_wire_edges,
        collect_work_stats
            ? &build_stats.materializer_traceback_steps : nullptr,
        collect_work_stats
            ? &build_stats.materializer_work_saturated : nullptr,
        false, reuse_final_resources ? &union_replay_counts : nullptr);
    if (f3dgr::routing_objective::config().enabled && td_cfg.route_loss_ps &&
        net_id >= 0 && net_id < static_cast<int>(nets.size())) {
        // Ordinary pairs exclude fixed HBT payloads: the publisher owns those
        // cuts separately. Electrical replay needs the complete *candidate*
        // tree, including its actual offset endpoints, before that publication.
        auto timing_pairs = pairs;
        for (const auto& edge : seed_edges) if (edge.fixed_hbt) {
            const auto& a = seed_nodes[edge.a];
            const auto& b = seed_nodes[edge.b];
            timing_pairs.emplace_back(IDX(edge.layer_at_a, a.x, a.y),
                                      IDX(edge.layer_at_b, b.x, b.y));
        }
        const double loss_ps = td_cfg.route_loss_ps(
            nets[net_id].original_net_id, timing_pairs, true);
        if (std::isfinite(loss_ps)) build_stats.exact_union_objective.timing_cost = td_cfg.gamma * loss_ps;
        else build_stats.exact_union_objective.feasible = false;
    }
    if (cancellation_requested()) return fail_cancelled();
    ResourceUnionCpu additive_resources;
    for (const auto& path : selected_paths) {
        if (cancellation_requested()) return fail_cancelled();
        record_materializer_traceback();
        // The exact replay above already counted every wire occurrence before
        // deduplication. Keep cooperative cancellation and fair-work accounting
        // at the same boundaries, without allocating a second resource map.
        if (!union_replay_counts.complete &&
            !addPathToResourceUnion(path, net_id, *layer_ctx,
                                    additive_resources, false))
            return discard_invalid_published_candidate();
    }
    build_stats.additive_wire_edges = union_replay_counts.complete
        ? union_replay_counts.wire_occurrences
        : additive_resources.wire_occurrences;
    build_stats.collapsed_wire_multiplicity =
        build_stats.additive_wire_edges >= build_stats.canonical_wire_edges
            ? build_stats.additive_wire_edges -
                  build_stats.canonical_wire_edges
            : 0;
    if (!build_stats.exact_union_objective.feasible)
        return fail_published_candidate(
            "traceback", "exact_union_infeasible");
    const bool has_fixed_hbt_payload = std::any_of(
        seed_edges.begin(), seed_edges.end(),
        [](const SeedEdgeCpu& edge) { return edge.fixed_hbt; });
    if (pairs.empty() && !has_fixed_hbt_payload)
        return fail_published_candidate("traceback", "empty_route");
    if (cancellation_requested()) return fail_cancelled();
    materializer_profile.materializer_closure_sec +=
        std::chrono::duration<double>(MaterializerClock::now() -
                                      materializer_phase_begin).count();
    return true;
}

#include "grouped_physical_handoff.hpp"

static inline bool build_whole_net_initial_route_materialization_for_domain_cpu(
    const net &n,
    int assigned_node_count,
    bool use_assigned_tree,
    bool allow_borrowed_scaffold_search,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    int net_id,
    const vector<float> *hbt_planning_usage_cpu,
    double hbt_planning_used_units,
    double hbt_total_capacity_units,
    vector<pair<int, int>> &pairs,
    vector<vector<int>> &selected_paths,
    vector<net::HBTEdgeCandidate> &selected_scaffold_hbts,
    WholeNetInitialRouteBuildStatsCpu &build_stats,
    InitialPlanarScaffoldDomainCpu scaffold_domain,
    f3dgr::initial_route::CancellationCallback should_cancel,
    initial_route_detail::InitialBorrowedHbtSearchStateCpu
        *borrowed_search_state,
    InitialHbtRouteAlternativeCpu* initial_hbt_alternative) {
    using namespace initial_route_detail;
    if (initial_hbt_alternative != nullptr) *initial_hbt_alternative = {};

    const f3dgr::initial_route::ObjectiveOrder objective_order =
        scaffold_domain == InitialPlanarScaffoldDomainCpu::EvidenceDag
            ? (layer_ctx != nullptr &&
                       layer_ctx->negotiated_history != nullptr
                   ? f3dgr::initial_route::ObjectiveOrder::
                          PhysicalTofHistoryAccessBeforeConvexWire
                   : f3dgr::initial_route::ObjectiveOrder::
                         EvidenceConvexBeforeWire)
            // v2 initial joint LA: once exact TOF ties, trade normalized
            // wire/access/landing energy against via span as frozen LA does,
            // instead of letting wirelength buy arbitrary layer changes.
            : (V2_INITIAL_VIA_REGULARIZED &&
                       scaffold_domain ==
                           InitialPlanarScaffoldDomainCpu::Compact
                   ? f3dgr::initial_route::ObjectiveOrder::
                         FrozenLayerAssignmentViaRegularized
                   : f3dgr::initial_route::ObjectiveOrder::
                         CompactWireBeforeConvex);

    pairs.clear();
    selected_paths.clear();
    selected_scaffold_hbts.clear();
    build_stats = {};
    auto cancellation_requested = [&]() {
        return should_cancel && should_cancel();
    };
    if (cancellation_requested()) return false;
    if (layer_ctx == nullptr || !layer_ctx->ready() ||
        three_d_layer_to_die == nullptr || net_id < 0)
        return false;

    const bool frozen_abstract_layer_assignment =
        scaffold_domain == InitialPlanarScaffoldDomainCpu::
            FrozenAbstractLayerAssignment;

    if(frozen_abstract_layer_assignment && direct_group_la_enabled_cpu() && n.grouped_physical_handoff) {
        const auto& image=*n.grouped_physical_handoff;
        if(groupPhysicalSourceMatches(n,image)) {
            ++grouped_physical_handoff_stats.consumed;
            auto failed=[&](const char* stage,const char* reason,int focus=-1) {
                std::fprintf(stderr,"[grouped-physical-handoff] net=%d stage=%s reason=%s focus=%d\n",net_id,stage,reason,focus);
                return false;
            };
            return solve_frozen_group_physical_graph_cpu(image.nodes,image.edges,layer_ctx,net_id,
                pairs,selected_paths,build_stats,failed,should_cancel);
        }
        ++grouped_physical_handoff_stats.stale;
    }

    FrozenGroupPhysicalGraphCpu local_seed_graph;
    auto& seed_nodes=local_seed_graph.nodes;
    auto& seed_edges=local_seed_graph.edges;
    auto fail_build = [&](const char* stage,
                          const char* reason,
                          int focus = -1) -> bool {
        std::size_t raw_node_entries = 0;
        std::size_t raw_edge_entries = 0;
        for (const auto& layer_nodes : n.layer_rsmt_nodes)
            raw_node_entries += layer_nodes.size();
        for (const auto& layer_edges : n.layer_rsmt_edges)
            raw_edge_entries += layer_edges.size();
        if (const char* e = std::getenv("MYGR_SEED_EDGE_FIX");
            e != nullptr && e[0] == '1') {
            // report-only: dump the checkpoint graph this net was seeded from
            std::fprintf(stderr,
                "[seed-edge-diag] net=%d stage=%s reason=%s terms=%zu "
                "edges=%zu sel_hbt=%zu\n",
                net_id, stage, reason, n.hybrid_abstract_terminals.size(),
                n.hybrid_abstract_edges.size(), n.selected_hbt_edges.size());
            std::vector<int> deg(n.hybrid_abstract_terminals.size(), 0);
            for (const auto& he : n.hybrid_abstract_edges) {
                if (he.from_terminal >= 0 &&
                    he.from_terminal < static_cast<int>(deg.size()))
                    ++deg[he.from_terminal];
                if (he.to_terminal >= 0 &&
                    he.to_terminal < static_cast<int>(deg.size()))
                    ++deg[he.to_terminal];
            }
            for (std::size_t ti = 0; ti < n.hybrid_abstract_terminals.size();
                 ++ti) {
                const auto& ht = n.hybrid_abstract_terminals[ti];
                std::fprintf(stderr,
                    "[seed-edge-diag] net=%d term=%zu die=%d al=%d full_l=%d "
                    "pos2D=%d pin=%d hbt=%d deg=%d%s\n",
                    net_id, ti, ht.die, ht.abstract_layer, ht.full_l,
                    ht.pos2D, (int)ht.is_pin,
                    (int)ht.is_paired_hbt, deg[ti],
                    deg[ti] == 0 ? " ISOLATED" : "");
            }
            for (std::size_t ei = 0; ei < n.hybrid_abstract_edges.size();
                 ++ei) {
                const auto& he = n.hybrid_abstract_edges[ei];
                std::fprintf(stderr,
                    "[seed-edge-diag] net=%d edge=%zu %d->%d kind=%d "
                    "pat=%d rc=%d path=%zu\n",
                    net_id, ei, he.from_terminal, he.to_terminal, he.kind,
                    he.pattern_kind, he.reserve_class,
                    he.abstract_path.size());
            }
            // report-only (F1e): the seed graph the tree check sees -- nodes vs terminals (pin / duplicate coordinate / Steiner), degree in seed_edges
            std::fprintf(stderr,
                "[seed-edge-diag] net=%d seed_nodes=%zu seed_edges=%zu terms=%zu\n",
                net_id, seed_nodes.size(), seed_edges.size(),
                n.hybrid_abstract_terminals.size());
            std::vector<int> sdeg(seed_nodes.size(), 0);
            for (const auto& se : seed_edges) {
                if (se.a >= 0 && se.a < static_cast<int>(sdeg.size())) ++sdeg[se.a];
                if (se.b >= 0 && se.b < static_cast<int>(sdeg.size())) ++sdeg[se.b];
            }
            for (std::size_t si = 0; si < seed_nodes.size(); ++si) {
                const auto& sn = seed_nodes[si];
                int dup = 0;
                for (std::size_t sj = 0; sj < seed_nodes.size(); ++sj)
                    if (sj != si && seed_nodes[sj].die == sn.die &&
                        seed_nodes[sj].x == sn.x && seed_nodes[sj].y == sn.y)
                        ++dup;
                std::fprintf(stderr,
                    "[seed-edge-diag] net=%d seed_node=%zu die=%d x=%d y=%d "
                    "layer=%d pin=%d kind=%s same_xy_other_nodes=%d sdeg=%d%s\n",
                    net_id, si, sn.die, sn.x, sn.y, sn.seed_layer,
                    (int)sn.is_pin, sn.is_pin ? "terminal" : (dup ? "duplicate_xy" : "steiner"),
                    dup, sdeg[si], sdeg[si] == 0 ? " ISOLATED" : "");
            }
        }
        std::fprintf(
            stderr,
            "[3d-initial-whole-net-dp-detail] net=%d stage=%s reason=%s "
            "focus=%d source=%s assigned_nodes=%d raw=(nodes=%zu,edges=%zu) "
            "contracted=(nodes=%zu,edges=%zu) terminals=(pins=%zu,access=%zu) "
            "hbt=(selected=%zu,legacy_via_endpoints=%zu)\n",
            net_id, stage, reason, focus,
            frozen_abstract_layer_assignment
                ? "coarse_checkpoint"
                : (use_assigned_tree ? "assigned" : "layer_fallback"),
            assigned_node_count, raw_node_entries, raw_edge_entries,
            seed_nodes.size(), seed_edges.size(), n.pins.size(),
            n.pin_access_endpoints.size(), n.selected_hbt_edges.size(),
            n.rsmt_via_endpoints_encoded.size());
        const std::size_t node_limit = std::min<std::size_t>(
            seed_nodes.size(), 64);
        for (std::size_t node_id = 0; node_id < node_limit; ++node_id) {
            const SeedNodeCpu& node = seed_nodes[node_id];
            std::fprintf(
                stderr,
                "[3d-initial-whole-net-dp-node] net=%d id=%zu die=%d "
                "xy=(%d,%d) seed_layer=%d anchors=",
                net_id, node_id, node.die, node.x, node.y,
                node.seed_layer);
            if (node.hard_anchor_layers.empty()) {
                std::fprintf(stderr, "none");
            } else {
                for (std::size_t i = 0;
                     i < node.hard_anchor_layers.size(); ++i)
                    std::fprintf(stderr, "%s%d", i == 0 ? "" : ",",
                                 node.hard_anchor_layers[i]);
            }
            std::fprintf(stderr, "\n");
        }
        if (node_limit < seed_nodes.size())
            std::fprintf(stderr,
                         "[3d-initial-whole-net-dp-node] net=%d omitted=%zu\n",
                         net_id, seed_nodes.size() - node_limit);
        const std::size_t edge_limit = std::min<std::size_t>(
            seed_edges.size(), 64);
        for (std::size_t edge_id = 0; edge_id < edge_limit; ++edge_id) {
            const SeedEdgeCpu& edge = seed_edges[edge_id];
            std::fprintf(
                stderr,
                "[3d-initial-whole-net-dp-edge] net=%d id=%zu kind=%s "
                "uv=(%d,%d) seed_layer=%d endpoint_layers=(%d,%d)\n",
                net_id, edge_id, edge.fixed_hbt ? "hbt" : "planar",
                edge.a, edge.b, edge.seed_layer,
                edge.layer_at_a, edge.layer_at_b);
        }
        if (edge_limit < seed_edges.size())
            std::fprintf(stderr,
                         "[3d-initial-whole-net-dp-edge] net=%d omitted=%zu\n",
                         net_id, seed_edges.size() - edge_limit);
        if (frozen_abstract_layer_assignment && focus >= 0 &&
            focus < static_cast<int>(n.hybrid_abstract_edges.size())) {
            const auto& edge = n.hybrid_abstract_edges[focus];
            std::fprintf(
                stderr,
                "[3d-initial-whole-net-dp-coarse-edge] net=%d id=%d "
                "kind=%d terminals=(%d,%d) pattern=%d reserve=%d "
                "path_points=%zu path=",
                net_id, focus, edge.kind, edge.from_terminal,
                edge.to_terminal, edge.pattern_kind, edge.reserve_class,
                edge.abstract_path.size());
            for (std::size_t point = 0;
                 point < edge.abstract_path.size(); ++point)
                std::fprintf(stderr, "%s(%d,%d)", point == 0 ? "" : "->",
                             edge.abstract_path[point].first,
                             edge.abstract_path[point].second);
            if (focus < static_cast<int>(
                            n.hybrid_abstract_layer_supply_profiles.size())) {
                const auto& profile =
                    n.hybrid_abstract_layer_supply_profiles[focus];
                std::fprintf(stderr,
                             " profile=(dir=%d,mask=",
                             profile.preferred_direction);
                for (std::size_t layer = 0;
                     layer < profile.feasible_layers.size(); ++layer)
                    if (profile.feasible_layers[layer])
                        std::fprintf(stderr, "%s%zu", layer == 0 ? "" : ",",
                                     layer);
                std::fprintf(stderr, ",steps=%zu)",
                             profile.route_step_demands.size());
            }
            std::fprintf(stderr, "\n");
        }
        return false;
    };
    SeedGraphBuilderCpu seed_builder(local_seed_graph);
    auto ensure_node=[&](int l,int x,int y){return seed_builder.ensure_node(l,x,y);};
    auto add_planar_edge=[&](int a,int b,int l){return seed_builder.add_planar_edge(a,b,l);};
    auto add_anchor=[&](int a,int l){return seed_builder.add_anchor(a,l);};

    if (frozen_abstract_layer_assignment) {
        if(!buildFrozenGroupPhysicalGraph(n,net_id,local_seed_graph,fail_build,should_cancel))return false;
        ++grouped_physical_handoff_stats.legacy;
        return solve_frozen_group_physical_graph_cpu(seed_nodes,seed_edges,layer_ctx,net_id,
            pairs,selected_paths,build_stats,fail_build,should_cancel);
    } else if (use_assigned_tree) {
        if (assigned_node_count <= 0 ||
            static_cast<int>(n.rsmt.size()) <= assigned_node_count ||
            static_cast<int>(n.rsmt.back().size()) != assigned_node_count)
            return false;
        vector<int> assigned_to_seed(assigned_node_count, -1);
        // v2 joint pattern-aware LA: the assigned tree carries the Abstract
        // L-pattern bends as degree-2 nodes, which pins every edge to one
        // straight segment.  Optionally contract those pass-through nodes so
        // the DP chooses the planar pattern (L orientation) together with
        // the layers.  Pins, HBT anchors, branch points and die-crossing
        // nodes are kept; HBT nets are left unchanged.
        const bool collapse_bends =
            V2_COLLAPSE_BENDS &&
            scaffold_domain == InitialPlanarScaffoldDomainCpu::Compact &&
            (n.selected_hbt_edges.empty() || V2_HBT_NETS_IN_PALA) &&
            n.forced_hbt_escape_pairs.empty() &&
            static_cast<int>(n.skeleton_nodes.size()) == assigned_node_count;
        vector<char> keep_node(assigned_node_count, 1);
        vector<vector<int>> assigned_adjacency;
        if (collapse_bends) {
            assigned_adjacency.assign(assigned_node_count, {});
            for (int u = 0; u < assigned_node_count; ++u) {
                for (int v : n.rsmt[u]) {
                    if (v < 0 || v >= assigned_node_count || v == u)
                        continue;
                    assigned_adjacency[u].push_back(v);
                    assigned_adjacency[v].push_back(u);
                }
            }
            set<tuple<int, int, int>> terminal_keys;
            for (int pin : n.pins) {
                if (pin < 0 || pin >= TOTAL_GRID_SIZE) return false;
                const GridCoord c = IDX_decode(pin);
                terminal_keys.emplace(three_d_layer_to_die[c.l], c.x, c.y);
            }
            for (const auto& endpoint : n.pin_access_endpoints) {
                if (endpoint.pin_route_encoded < 0 ||
                    endpoint.pin_route_encoded >= TOTAL_GRID_SIZE)
                    return false;
                const GridCoord c = IDX_decode(endpoint.pin_route_encoded);
                terminal_keys.emplace(three_d_layer_to_die[c.l], c.x, c.y);
            }
            // P2.1: fixed Mandatory HBT endpoints are hard terminals.
            for (const auto& hbt : n.selected_hbt_edges) {
                if (hbt.lower_l >= 0 && hbt.lower_l < L)
                    terminal_keys.emplace(three_d_layer_to_die[hbt.lower_l],
                                          hbt.x, hbt.y);
                if (hbt.upper_l >= 0 && hbt.upper_l < L)
                    terminal_keys.emplace(three_d_layer_to_die[hbt.upper_l],
                                          hbt.upper_x, hbt.upper_y);
            }
            for (int u = 0; u < assigned_node_count; ++u) {
                auto& adjacent = assigned_adjacency[u];
                sort(adjacent.begin(), adjacent.end());
                adjacent.erase(unique(adjacent.begin(), adjacent.end()),
                               adjacent.end());
                const int encoded = n.rsmt.back()[u];
                if (encoded < 0 || encoded >= TOTAL_GRID_SIZE) return false;
                const GridCoord c = IDX_decode(encoded);
                const int die = three_d_layer_to_die[c.l];
                bool keep = adjacent.size() != 2 ||
                    n.skeleton_nodes[u].is_pin ||
                    n.skeleton_nodes[u].is_paired_hbt ||
                    terminal_keys.count(make_tuple(die, c.x, c.y)) != 0;
                for (int v : adjacent) {
                    const int other = n.rsmt.back()[v];
                    if (other < 0 || other >= TOTAL_GRID_SIZE) return false;
                    if (three_d_layer_to_die[IDX_decode(other).l] != die)
                        keep = true;
                }
                keep_node[u] = keep ? 1 : 0;
            }
        }
        for (int node = 0; node < assigned_node_count; ++node) {
            if (cancellation_requested()) return false;
            const int encoded = n.rsmt.back()[node];
            if (encoded < 0 || encoded >= TOTAL_GRID_SIZE) return false;
            if (!keep_node[node]) continue;
            const GridCoord coordinate = IDX_decode(encoded);
            assigned_to_seed[node] = ensure_node(
                coordinate.l, coordinate.x, coordinate.y);
            if (assigned_to_seed[node] < 0) return false;
            if (static_cast<int>(n.skeleton_nodes.size()) ==
                    assigned_node_count &&
                n.skeleton_nodes[node].is_pin)
                seed_nodes[assigned_to_seed[node]].is_pin = true;
            if (static_cast<int>(n.skeleton_nodes.size()) ==
                    assigned_node_count &&
                n.skeleton_nodes[node].is_paired_hbt &&
                !add_anchor(assigned_to_seed[node], coordinate.l))
                return false;
        }
        if (collapse_bends) {
            // Walk every chain of contracted nodes between two kept nodes
            // and publish it as one planar edge between its kept endpoints.
            for (int u = 0; u < assigned_node_count; ++u) {
                if (cancellation_requested()) return false;
                if (!keep_node[u]) continue;
                const GridCoord source = IDX_decode(n.rsmt.back()[u]);
                for (int first : assigned_adjacency[u]) {
                    int previous = u;
                    int current = first;
                    int min_layer = source.l;
                    int guard = 0;
                    while (!keep_node[current]) {
                        min_layer = min(
                            min_layer, IDX_decode(n.rsmt.back()[current]).l);
                        const auto& adjacent = assigned_adjacency[current];
                        const int next = adjacent[0] == previous
                            ? adjacent[1] : adjacent[0];
                        previous = current;
                        current = next;
                        if (++guard > assigned_node_count) return false;
                    }
                    if (current <= u) continue;
                    const GridCoord target =
                        IDX_decode(n.rsmt.back()[current]);
                    if (three_d_layer_to_die[source.l] !=
                        three_d_layer_to_die[target.l])
                        continue;
                    min_layer = min(min_layer, target.l);
                    if (!add_planar_edge(assigned_to_seed[u],
                                         assigned_to_seed[current],
                                         min_layer))
                        return false;
                }
            }
        }
        for (int u = 0; !collapse_bends && u < assigned_node_count; ++u) {
            if (cancellation_requested()) return false;
            const GridCoord source = IDX_decode(n.rsmt.back()[u]);
            for (int v : n.rsmt[u]) {
                if (v <= u || v < 0 || v >= assigned_node_count)
                    continue;
                const GridCoord target = IDX_decode(n.rsmt.back()[v]);
                if (three_d_layer_to_die[source.l] !=
                    three_d_layer_to_die[target.l])
                    continue;
                if (!add_planar_edge(assigned_to_seed[u],
                                     assigned_to_seed[v],
                                     min(source.l, target.l)))
                    return false;
            }
        }
    } else {
        // layer_rsmt_nodes is construction metadata and incremental edits can
        // leave an unreferenced record behind.  A physical routing graph owns
        // edge endpoints and hard terminals, not isolated bookkeeping nodes.
        for (const auto& layer_edges : n.layer_rsmt_edges) {
            if (cancellation_requested()) return false;
            for (const auto& edge : layer_edges) {
                const int a = ensure_node(edge.route_l,
                                          XY_KEY_x(edge.u2d),
                                          XY_KEY_y(edge.u2d));
                const int b = ensure_node(edge.route_l,
                                          XY_KEY_x(edge.v2d),
                                          XY_KEY_y(edge.v2d));
                if (a < 0 || b < 0 ||
                    !add_planar_edge(a, b, edge.route_l))
                    return fail_build("seed", "invalid_layer_edge");
            }
        }
    }

    // Physical pins and legalized HBT endpoints are hard terminals.  Creating
    // a missing coordinate is allowed only for a single-coordinate net; if it
    // has no logical attachment the tree check below rejects it fail-closed.
    if(!appendSeedAnchors(n,seed_builder,fail_build,should_cancel))return false;

    const vector<AbstractPlanarHandoffCpu> abstract_handoffs =
        collectAbstractPlanarHandoffs(n);
    unsigned long long abstract_vertices = 0;
    for (const auto& handoff : abstract_handoffs)
        abstract_vertices += handoff.points.size();


    // Merging tree nodes that share a (die, x, y) or collapsing bend runs
    // can close a cycle (ariane133: three 83-86 pin nets failed the whole run
    // with not_tree_by_edge_count).  The tree recurrence needs a tree, so keep
    // a spanning tree -- edges in build order through a union-find, the
    // cycle-closing ones dropped -- for nets without fixed HBT edges and only
    // when it spans every node.  Graphs that are trees are left untouched.
    if (seed_edges.size() + 1 > seed_nodes.size()) {
        V2_SEED_CYCLIC.fetch_add(1, std::memory_order_relaxed);
        if (std::any_of(seed_edges.begin(), seed_edges.end(),
                        [](const SeedEdgeCpu& edge) { return edge.fixed_hbt; }))
            V2_SEED_CYCLE_HBT_SKIP.fetch_add(1, std::memory_order_relaxed);
    }
    if (seed_edges.size() + 1 > seed_nodes.size() &&
        std::none_of(seed_edges.begin(), seed_edges.end(),
                     [](const SeedEdgeCpu& edge) { return edge.fixed_hbt; })) {
        vector<int> component(seed_nodes.size());
        std::iota(component.begin(), component.end(), 0);
        auto find_root = [&](int v) {
            while (component[v] != v) {
                component[v] = component[component[v]];
                v = component[v];
            }
            return v;
        };
        vector<SeedEdgeCpu> spanning;
        spanning.reserve(seed_nodes.size());
        bool valid = true;
        for (const SeedEdgeCpu& edge : seed_edges) {
            if (edge.a < 0 || edge.b < 0 ||
                edge.a >= static_cast<int>(seed_nodes.size()) ||
                edge.b >= static_cast<int>(seed_nodes.size())) {
                valid = false;
                break;
            }
            const int ra = find_root(edge.a);
            const int rb = find_root(edge.b);
            if (ra == rb) continue;
            component[ra] = rb;
            spanning.push_back(edge);
        }
        if (valid && spanning.size() + 1 == seed_nodes.size()) {
            seed_edges = std::move(spanning);
            V2_SEED_CYCLE_REPAIRS.fetch_add(1, std::memory_order_relaxed);
        }
    }

    vector<pair<int, int>> native_pairs;
    vector<vector<int>> native_paths;
    WholeNetInitialRouteBuildStatsCpu native_stats;
    if (!solve_whole_net_seed_topology_cpu(
            seed_nodes, seed_edges, layer_ctx, net_id,
            native_pairs, native_paths, native_stats, fail_build,
            scaffold_domain, should_cancel))
        return false;

    unsigned long long abstract_matched = 0;
    unsigned long long abstract_overlay_built = 0;
    unsigned long long abstract_overlay_reject = 0;
    unsigned long long abstract_dp_solved = 0;
    unsigned long long abstract_dp_reject = 0;
    unsigned long long abstract_physical_coverage_pass = 0;
    unsigned long long abstract_physical_coverage_reject = 0;

    vector<pair<int, int>> abstract_best_pairs = native_pairs;
    vector<vector<int>> abstract_best_paths = native_paths;
    WholeNetInitialRouteBuildStatsCpu abstract_best_stats = native_stats;
    vector<const AbstractPlanarHandoffCpu*> abstract_best_claims;
    unsigned long long abstract_best_planar_edges = 0;

    auto consider_abstract_topology = [&] (
        const vector<SeedNodeCpu>& candidate_nodes,
        const vector<SeedEdgeCpu>& candidate_edges,
        const vector<const AbstractPlanarHandoffCpu*>& claims,
        unsigned long long embedded_planar_edges) -> bool {
        vector<pair<int, int>> candidate_pairs;
        vector<vector<int>> candidate_paths;
        WholeNetInitialRouteBuildStatsCpu candidate_stats;
        auto quiet_candidate_failure = [] (
            const char*, const char*, int = -1) { return false; };
        if (!solve_whole_net_seed_topology_cpu(
                candidate_nodes, candidate_edges, layer_ctx, net_id,
                candidate_pairs, candidate_paths, candidate_stats,
                quiet_candidate_failure, scaffold_domain, should_cancel)) {
            if (cancellation_requested()) return false;
            abstract_dp_reject++;
            return true;
        }
        abstract_dp_solved++;
        bool physical_coverage_pass = true;
        for (const AbstractPlanarHandoffCpu* claim : claims) {
            if (claim == nullptr ||
                !physicalPathsCoverPlanarPolyline(
                    candidate_paths, claim->die, claim->points)) {
                physical_coverage_pass = false;
                break;
            }
        }
        if (!physical_coverage_pass) {
            abstract_physical_coverage_reject++;
            return true;
        }
        abstract_physical_coverage_pass++;
        if (f3dgr::initial_route::compareObjectives(
                candidate_stats.exact_union_objective,
                abstract_best_stats.exact_union_objective,
                objective_order) >= 0)
            return true;
        abstract_best_pairs = std::move(candidate_pairs);
        abstract_best_paths = std::move(candidate_paths);
        abstract_best_stats = candidate_stats;
        abstract_best_claims = claims;
        abstract_best_planar_edges = embedded_planar_edges;
        return true;
    };

    // Every hand-off is independently represented so one invalid/overlapping
    // Abstract suggestion cannot erase another candidate.  A cumulative
    // variant is also solved when multiple polylines can coexist; publication
    // still uses the exact whole-net physical objective.
    for (const AbstractPlanarHandoffCpu& handoff : abstract_handoffs) {
        if (cancellation_requested()) return false;
        AbstractSeedTopologyOverlayCpu overlay =
            buildAbstractSeedTopologyOverlay(
                seed_nodes, seed_edges, handoff);
        if (!overlay.feasible) {
            abstract_overlay_reject++;
            continue;
        }
        abstract_overlay_built++;
        abstract_matched++;
        if (!consider_abstract_topology(
                overlay.nodes, overlay.edges, {&handoff},
                overlay.stats.embedded_polyline_edges))
            return false;
    }
    if (abstract_handoffs.size() > 1 &&
        abstract_matched == abstract_handoffs.size()) {
        vector<SeedNodeCpu> joint_nodes = seed_nodes;
        vector<SeedEdgeCpu> joint_edges = seed_edges;
        vector<const AbstractPlanarHandoffCpu*> joint_claims;
        bool joint_valid = true;
        for (const AbstractPlanarHandoffCpu& handoff : abstract_handoffs) {
            AbstractSeedTopologyOverlayCpu overlay =
                buildAbstractSeedTopologyOverlay(
                    joint_nodes, joint_edges, handoff);
            if (!overlay.feasible) {
                joint_valid = false;
                break;
            }
            joint_nodes = std::move(overlay.nodes);
            joint_edges = std::move(overlay.edges);
            joint_claims.push_back(&handoff);
        }
        if (joint_valid) {
            abstract_overlay_built++;
            const unsigned long long joint_path_edges =
                static_cast<unsigned long long>(std::count_if(
                    joint_edges.begin(), joint_edges.end(),
                    [] (const SeedEdgeCpu& edge) {
                        return edge.abstract_path_edge;
                    }));
            if (!consider_abstract_topology(
                    joint_nodes, joint_edges, joint_claims,
                    joint_path_edges))
                return false;
        } else {
            abstract_overlay_reject++;
        }
    }

    // A completed (non-cancelled) candidate pipeline has one outcome at every
    // stage it reaches.  Keep these identities explicit so an overlay reject,
    // an infeasible DP, and a physical-coverage reject cannot collapse into a
    // single ambiguous "feasible=0" bucket.
    if (abstract_overlay_built != abstract_dp_solved + abstract_dp_reject ||
        abstract_dp_solved != abstract_physical_coverage_pass +
                                  abstract_physical_coverage_reject)
        return fail_build("abstract_handoff", "stage_accounting");

    pairs = std::move(abstract_best_pairs);
    selected_paths = std::move(abstract_best_paths);
    build_stats = abstract_best_stats;
    build_stats.abstract_path_candidates = abstract_handoffs.size();
    build_stats.abstract_path_vertices = abstract_vertices;
    build_stats.abstract_path_matched = abstract_matched;
    build_stats.abstract_path_unmatched =
        abstract_handoffs.size() - abstract_matched;
    build_stats.abstract_path_topology_variants =
        abstract_overlay_built;
    build_stats.abstract_path_feasible_variants =
        abstract_physical_coverage_pass;
    build_stats.abstract_path_overlay_built = abstract_overlay_built;
    build_stats.abstract_path_overlay_reject = abstract_overlay_reject;
    build_stats.abstract_path_dp_solved = abstract_dp_solved;
    build_stats.abstract_path_dp_reject = abstract_dp_reject;
    build_stats.abstract_path_physical_coverage_pass =
        abstract_physical_coverage_pass;
    build_stats.abstract_path_physical_coverage_reject =
        abstract_physical_coverage_reject;
    build_stats.abstract_path_selected_nets =
        abstract_best_claims.empty() ? 0 : 1;
    build_stats.abstract_path_selected_planar_edges =
        abstract_best_planar_edges;
    for (const AbstractPlanarHandoffCpu* claim : abstract_best_claims) {
        if (claim == nullptr) continue;
        if (claim->pattern_kind == 0)
            build_stats.abstract_path_selected_l++;
        else if (claim->pattern_kind == 1)
            build_stats.abstract_path_selected_z++;
        else if (claim->pattern_kind == 2)
            build_stats.abstract_path_selected_three_bend++;
    }
    build_stats.borrowed_scaffold_native_exact_tof =
        native_stats.exact_union_objective.total_overflow_delta;

    // Search every ordinary unsplit single-die net.  A zero *current marginal*
    // TOF is not a safe prune in a sequential materializer: demand committed by
    // later nets can make this net part of the final overflow, and a TOF tie may
    // still improve the convex/history keys that anticipate that contention.
    // The opt-in residual caller must provide persistent state; otherwise this
    // boundary would have no place to retain an unacknowledged deadline lease.
    int original_net_id = n.original_net_id;
    const bool compare_existing_scaffold =
        f3dgr::routing_objective::config().enabled &&
        n.selected_hbt_edges.size() == 2;
    if ((!compare_existing_scaffold &&
         (!allow_borrowed_scaffold_search || borrowed_search_state == nullptr)) ||
        !ENABLE_CONTEST_METAL_SHARING_CONTRACT ||
        !three_d_enabled || three_d_layer_to_die == nullptr ||
        three_d_hbt_edge_legal == nullptr ||
        three_d_hbt_edge_capacity == nullptr ||
        hbt_planning_usage_cpu == nullptr ||
        static_cast<int>(hbt_planning_usage_cpu->size()) < TOTAL_GRID_SIZE ||
        !std::isfinite(hbt_planning_used_units) ||
        !std::isfinite(hbt_total_capacity_units) ||
        (three_d_hbt_resource_phase !=
             static_cast<int>(f3dgr::HbtResourcePhase::Planning) &&
         three_d_hbt_resource_phase !=
             static_cast<int>(f3dgr::HbtResourcePhase::Physical)) ||
        (three_d_hbt_resource_phase ==
             static_cast<int>(f3dgr::HbtResourcePhase::Planning) &&
         three_d_hbt_edge_reserved == nullptr) ||
        (three_d_hbt_resource_phase ==
             static_cast<int>(f3dgr::HbtResourcePhase::Physical) &&
         three_d_hbt_edge_demand == nullptr) ||
        contest_presplit_2d_net_cpu(net_id) ||
        original_net_id < 0 ||
        original_net_id >= static_cast<int>(db::nets.size()) ||
        db::nets[original_net_id].subnets.size() != 1 ||
        !native_stats.exact_union_objective.feasible)
        return true;

    // The same complete HBT domain is used on both sides of the Initial
    // checkpoint.  Before publication the supplied working ledger mirrors
    // planning reservations; afterwards it mirrors authoritative physical
    // demand.  The signed replacement preflight below checks that mirror
    // before any route or HBT state is changed.  Restricting this search to
    // Planning would therefore silently disable the formal Physical Pattern
    // HBT service after the checkpoint switches the authoritative phase.

    vector<SeedNodeCpu> search_nodes = seed_nodes;
    vector<SeedEdgeCpu> search_edges = seed_edges;
    const std::size_t old_hbt_count = n.selected_hbt_edges.size();
    if (old_hbt_count != 0 && old_hbt_count != 2) return true;
    if (old_hbt_count == 2 &&
        !collapseOptionalBorrowedScaffold(
            seed_nodes, seed_edges, search_nodes, search_edges))
        return true;

    const int route_die = search_nodes.front().die;
    if (route_die < 0 || std::any_of(
            search_nodes.begin(), search_nodes.end(), [&](const SeedNodeCpu& node) {
                return node.die != route_die;
            }))
        return true;
    build_stats.borrowed_scaffold_eligible = true;

    vector<pair<int, int>> best_pairs = pairs;
    vector<vector<int>> best_paths = selected_paths;
    vector<net::HBTEdgeCandidate> best_hbts = n.selected_hbt_edges;
    for (auto& candidate : best_hbts)
        if (!normalize_hbt_candidate_cpu(candidate)) return true;
    WholeNetInitialRouteBuildStatsCpu best_stats = build_stats;
    std::uint64_t best_scaffold_signature = 0;
    unsigned long long target_edges = 0;
    unsigned long long generated_pairs = 0;
    unsigned long long valid_topologies = 0;
    unsigned long long feasible_candidates = 0;
    unsigned long long strict_tof_improvements = 0;

    auto apply_hbt_hinge = [&](WholeNetInitialRouteBuildStatsCpu& candidate,
                               double hbt_delta) {
        const double hinge = f3dgr::routingHbtOfficialExcessDelta(
            hbt_planning_used_units, hbt_total_capacity_units, hbt_delta);
        if (!std::isfinite(hinge)) return false;
        candidate.additive_objective.hbt_official_excess_delta = hinge;
        candidate.exact_union_objective.hbt_official_excess_delta = hinge;
        return true;
    };
    auto consider_candidate = [&] (
        vector<pair<int, int>> candidate_pairs,
        vector<vector<int>> candidate_paths,
        vector<net::HBTEdgeCandidate> candidate_hbts,
        WholeNetInitialRouteBuildStatsCpu candidate_stats,
        std::uint64_t signature) {
        if (!apply_hbt_hinge(
                candidate_stats,
                static_cast<double>(candidate_hbts.size()) -
                    static_cast<double>(old_hbt_count)))
            return false;
        if (f3dgr::initial_route::compareObjectives(
                candidate_stats.exact_union_objective,
                best_stats.exact_union_objective,
                objective_order) >= 0)
            return false;
        if (candidate_stats.exact_union_objective.total_overflow_delta <
            best_stats.exact_union_objective.total_overflow_delta - 1.0e-12)
            strict_tof_improvements++;
        best_pairs = std::move(candidate_pairs);
        best_paths = std::move(candidate_paths);
        best_hbts = std::move(candidate_hbts);
        best_stats = std::move(candidate_stats);
        best_scaffold_signature = signature;
        return true;
    };

    // Existing optional 2-HBT routes get an explicit 2-to-0 candidate before
    // the new-pair cursor.  This is one deterministic structural alternative,
    // not a hidden HBT-pair prefix.
    if (old_hbt_count == 2) {
        vector<pair<int, int>> zero_pairs;
        vector<vector<int>> zero_paths;
        WholeNetInitialRouteBuildStatsCpu zero_stats;
        auto quiet = [] (const char*, const char*, int = -1) {
            return false;
        };
        if (solve_whole_net_seed_topology_cpu(
                search_nodes, search_edges, layer_ctx, net_id,
                zero_pairs, zero_paths, zero_stats, quiet,
                scaffold_domain, should_cancel)) {
            if (initial_hbt_alternative != nullptr) {
                initial_hbt_alternative->available = true;
                initial_hbt_alternative->pairs = best_pairs;
                initial_hbt_alternative->paths = best_paths;
                initial_hbt_alternative->hbts = best_hbts;
                initial_hbt_alternative->stats = best_stats;
            }
            const bool selected = consider_candidate(
                zero_pairs, zero_paths, {}, zero_stats,
                UINT64_C(0x32485442544f30));
            if (!selected && initial_hbt_alternative != nullptr) {
                initial_hbt_alternative->pairs = std::move(zero_pairs);
                initial_hbt_alternative->paths = std::move(zero_paths);
                initial_hbt_alternative->hbts.clear();
                initial_hbt_alternative->stats = std::move(zero_stats);
            }
        } else if (cancellation_requested())
            return false;
    }

    // Initial compares the complete seeded borrowed route against its direct
    // alternative.  Exhaustive new-pair services remain owned by the residual
    // caller with a persistent cursor; do not open that domain for all nets.
    if (!allow_borrowed_scaffold_search || borrowed_search_state == nullptr) {
        pairs = std::move(best_pairs);
        selected_paths = std::move(best_paths);
        selected_scaffold_hbts = std::move(best_hbts);
        build_stats = std::move(best_stats);
        build_stats.borrowed_scaffold_eligible = true;
        build_stats.borrowed_scaffold_selected = selected_scaffold_hbts.size() == 2;
        return true;
    }

    std::vector<pair<int, double>> release_overlay;
    release_overlay.reserve(n.selected_hbt_edges.size());
    for (const auto& candidate : n.selected_hbt_edges) {
        const int site = hbt_candidate_site_idx_cpu(candidate);
        if (site < 0) return true;
        release_overlay.push_back({site, -1.0});
    }
    std::sort(release_overlay.begin(), release_overlay.end());

    auto topology_signature = [&]() {
        std::uint64_t signature = UINT64_C(1469598103934665603);
        for (const SeedNodeCpu& node : search_nodes)
            signature = stableMix(signature, node.stable_id);
        for (const SeedEdgeCpu& edge : search_edges)
            signature = stableMix(signature, edge.stable_id);
        return signature;
    }();
    auto find_edge_id = [&](std::uint64_t stable_id) {
        for (int edge_id = 0;
             edge_id < static_cast<int>(search_edges.size()); ++edge_id)
            if (search_edges[edge_id].stable_id == stable_id)
                return edge_id;
        return -1;
    };
    auto build_complete_cursor = [&](
        int edge_id, int borrowed_die) {
        Stage3CompleteHbtPairCursorBuildCpu result;
        if (edge_id < 0 ||
            edge_id >= static_cast<int>(search_edges.size()))
            return result;
        const SeedEdgeCpu& edge = search_edges[edge_id];
        if (edge.fixed_hbt || edge.a < 0 || edge.b < 0 ||
            edge.a >= static_cast<int>(search_nodes.size()) ||
            edge.b >= static_cast<int>(search_nodes.size()))
            return result;
        const SeedNodeCpu& first = search_nodes[edge.a];
        const SeedNodeCpu& second = search_nodes[edge.b];
        if (first.die != route_die || second.die != route_die ||
            !IDX_in_bounds(first.seed_layer, first.x, first.y) ||
            !IDX_in_bounds(second.seed_layer, second.x, second.y))
            return result;
        const CutComponentAttachmentRegionsCpu regions =
            cutComponentAttachmentRegions(search_nodes, search_edges, edge_id);
        if (!regions.valid) return result;
        return stage3_build_complete_optimal_region_hbt_pair_cursor_cpu(
            {IDX(first.seed_layer, first.x, first.y)},
            {IDX(second.seed_layer, second.x, second.y)},
            route_die, borrowed_die, *hbt_planning_usage_cpu,
            &regions.first, &regions.second,
            release_overlay.empty() ? nullptr : &release_overlay,
            1.0, false);
    };

    InitialBorrowedHbtSearchStateCpu& search = *borrowed_search_state;
    if (!search.initialized) {
        search.topology_signature = topology_signature;
        std::set<int> die_domain;
        for (int layer = 0; layer < L; ++layer)
            if (three_d_layer_to_die[layer] >= 0)
                die_domain.insert(three_d_layer_to_die[layer]);
        for (int edge_id = 0;
             edge_id < static_cast<int>(search_edges.size()); ++edge_id) {
            const SeedEdgeCpu& edge = search_edges[edge_id];
            if (edge.fixed_hbt) continue;
            target_edges++;
            for (int borrowed_die : die_domain) {
                if (borrowed_die == route_die) continue;
                auto built = build_complete_cursor(edge_id, borrowed_die);
                if (!built.valid()) continue;
                InitialBorrowedHbtEdgeSweepCpu scope;
                scope.edge_stable_id = edge.stable_id;
                scope.route_die = route_die;
                scope.borrowed_die = borrowed_die;
                scope.sweep = f3dgr::metal_sharing::CompleteHbtPairSweep(
                    std::move(built.cursor), search.environment_revision);
                if (!scope.sweep.valid()) {
                    search.failed = true;
                    return false;
                }
                search.scopes.push_back(std::move(scope));
            }
        }
        std::sort(search.scopes.begin(), search.scopes.end(),
                  [](const auto& lhs, const auto& rhs) {
                      return std::tie(lhs.edge_stable_id,
                                      lhs.borrowed_die) <
                             std::tie(rhs.edge_stable_id,
                                      rhs.borrowed_die);
                  });
        search.initialized = true;
    } else if (search.topology_signature != topology_signature) {
        search.failed = true;
        return false;
    }
    if (search.failed || !search.observeEnvironmentRevision(
            search.environment_revision))
        return false;

    auto refresh_scope = [&](std::size_t scope_id) {
        auto& scope = search.scopes[scope_id];
        if (!scope.sweep.needsRevisionRefresh()) return true;
        const int edge_id = find_edge_id(scope.edge_stable_id);
        auto rebuilt = build_complete_cursor(edge_id, scope.borrowed_die);
        return rebuilt.valid() && scope.sweep.refreshExhaustedRevisionDomain(
            std::move(rebuilt.cursor), search.environment_revision);
    };
    if (!search.service_leased && !search.scopes.empty()) {
        for (std::size_t offset = 0; offset < search.scopes.size(); ++offset) {
            const std::size_t scope_id =
                (search.next_scope + offset) % search.scopes.size();
            if (!refresh_scope(scope_id)) {
                search.failed = true;
                return false;
            }
            if (!search.scopes[scope_id].sweep.hasNext()) continue;
            search.leased_scope = scope_id;
            search.service_leased = true;
            search.service_exact_complete = false;
            search.leased_candidate_selected = false;
            search.services++;
            break;
        }
    }
    if (!search.service_leased) {
        search.domain_exhausted = std::all_of(
            search.scopes.begin(), search.scopes.end(),
            [](const auto& scope) { return scope.sweep.stableComplete(); });
    } else {
        auto& scope = search.scopes[search.leased_scope];
        const auto identity = scope.sweep.peek();
        if (!identity.has_value()) {
            search.failed = true;
            return false;
        }
        generated_pairs++;

        std::map<int, double> hbt_site_delta;
        for (const auto& old : n.selected_hbt_edges)
            hbt_site_delta[hbt_candidate_site_idx_cpu(old)] -= 1.0;
        for (const auto* site : {&identity->entry_site,
                                 &identity->exit_site}) {
            if (site->stable_site_id == 0 ||
                site->stable_site_id >
                    static_cast<std::uint64_t>(TOTAL_GRID_SIZE)) {
                search.failed = true;
                return false;
            }
            hbt_site_delta[static_cast<int>(site->stable_site_id - 1)] += 1.0;
        }
        bool capacity_feasible = true;
        for (const auto& delta : hbt_site_delta) {
            const int site = delta.first;
            if (site < 0 || site >= TOTAL_GRID_SIZE ||
                !three_d_hbt_edge_legal[site] ||
                !std::isfinite((*hbt_planning_usage_cpu)[site]) ||
                !std::isfinite(three_d_hbt_edge_capacity[site]) ||
                static_cast<double>((*hbt_planning_usage_cpu)[site]) +
                        delta.second >
                    static_cast<double>(three_d_hbt_edge_capacity[site]) +
                        64.0 * static_cast<double>(
                            std::numeric_limits<float>::epsilon()) *
                            std::max(
                                1.0, std::max(
                                    std::fabs(static_cast<double>(
                                        (*hbt_planning_usage_cpu)[site])),
                                    std::fabs(delta.second))) ||
                static_cast<double>((*hbt_planning_usage_cpu)[site]) +
                        delta.second <
                    -64.0 * static_cast<double>(
                        std::numeric_limits<float>::epsilon()) *
                        std::max(
                            1.0, std::max(
                                std::fabs(static_cast<double>(
                                    (*hbt_planning_usage_cpu)[site])),
                                std::fabs(delta.second)))) {
                capacity_feasible = false;
                break;
            }
        }
        if (!capacity_feasible) {
            search.capacity_rejects++;
            search.service_exact_complete = true;
        } else {
            vector<Stage3PairedHbtTransferAnchorCpu> anchors;
            if (!stage3_complete_hbt_pair_to_bound_anchors_cpu(
                    *identity, scope.route_die, scope.borrowed_die, anchors) ||
                anchors.size() != 2) {
                search.service_exact_complete = true;
            } else {
                const int edge_id = find_edge_id(scope.edge_stable_id);
                BorrowedScaffoldCpu scaffold = buildBorrowedScaffold(
                    search_nodes, search_edges, edge_id,
                    anchors[0], anchors[1]);
                if (!scaffold.valid) {
                    search.service_exact_complete = true;
                } else {
                    valid_topologies++;
                    vector<pair<int, int>> candidate_pairs;
                    vector<vector<int>> candidate_paths;
                    WholeNetInitialRouteBuildStatsCpu candidate_stats;
                    auto quiet = [] (const char*, const char*, int = -1) {
                        return false;
                    };
                    if (!solve_whole_net_seed_topology_cpu(
                            scaffold.nodes, scaffold.edges, layer_ctx, net_id,
                            candidate_pairs, candidate_paths, candidate_stats,
                            quiet, scaffold_domain, should_cancel)) {
                        if (cancellation_requested()) return false;
                        search.service_exact_complete = true;
                    } else {
                        feasible_candidates++;
                        search.service_exact_complete = true;
                        search.leased_candidate_selected =
                            consider_candidate(
                            std::move(candidate_pairs),
                            std::move(candidate_paths),
                            std::move(scaffold.hbt_edges),
                            std::move(candidate_stats), scaffold.stable_id);
                    }
                }
            }
        }
    }

    pairs = std::move(best_pairs);
    selected_paths = std::move(best_paths);
    selected_scaffold_hbts = std::move(best_hbts);
    build_stats = best_stats;
    build_stats.borrowed_scaffold_eligible = true;
    build_stats.borrowed_scaffold_selected =
        selected_scaffold_hbts.size() == 2;
    build_stats.borrowed_scaffold_target_edges = target_edges;
    build_stats.borrowed_scaffold_candidate_pairs = generated_pairs;
    build_stats.borrowed_scaffold_valid_topologies = valid_topologies;
    build_stats.borrowed_scaffold_feasible_candidates = feasible_candidates;
    build_stats.borrowed_scaffold_strict_tof_improvements =
        strict_tof_improvements;
    build_stats.borrowed_scaffold_native_exact_tof =
        native_stats.exact_union_objective.total_overflow_delta;
    build_stats.borrowed_scaffold_selected_signature =
        best_scaffold_signature;
    return true;
}

// Evidence geometry is an optional refinement of a complete compact route, not
// the only way to obtain an Initial route.  Keep the two solves in disjoint
// storage: cancellation can therefore discard the entire rich transaction and
// publish the already-complete incumbent without observing a partial DAG,
// re-running compact work after the deadline, or advancing an HBT cursor.
static inline bool build_whole_net_initial_route_materialization_cpu(
    const net &n,
    int assigned_node_count,
    bool use_assigned_tree,
    bool allow_borrowed_scaffold_search,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    int net_id,
    const vector<float> *hbt_planning_usage_cpu,
    double hbt_planning_used_units,
    double hbt_total_capacity_units,
    vector<pair<int, int>> &pairs,
    vector<vector<int>> &selected_paths,
    vector<net::HBTEdgeCandidate> &selected_scaffold_hbts,
    WholeNetInitialRouteBuildStatsCpu &build_stats,
    f3dgr::initial_route::CancellationCallback should_cancel,
    initial_route_detail::InitialBorrowedHbtSearchStateCpu
        *borrowed_search_state) {
    const bool evidence_requested =
        initial_planar_scaffold_mode_cpu() == "evidence_dag";

    // A residual HBT service already has a committed current route as its
    // incumbent and owns a persistent peek/ack cursor.  It must execute exactly
    // one requested-domain transaction so a deadline leaves that peek pending.
    if (!evidence_requested || allow_borrowed_scaffold_search) {
        return build_whole_net_initial_route_materialization_for_domain_cpu(
            n, assigned_node_count, use_assigned_tree,
            allow_borrowed_scaffold_search, layer_ctx, net_id,
            hbt_planning_usage_cpu, hbt_planning_used_units,
            hbt_total_capacity_units, pairs, selected_paths,
            selected_scaffold_hbts, build_stats,
            evidence_requested
                ? InitialPlanarScaffoldDomainCpu::EvidenceDag
                : InitialPlanarScaffoldDomainCpu::Compact,
            std::move(should_cancel), borrowed_search_state);
    }

    vector<pair<int, int>> compact_pairs;
    vector<vector<int>> compact_paths;
    vector<net::HBTEdgeCandidate> compact_hbts;
    WholeNetInitialRouteBuildStatsCpu compact_stats;
    if (!build_whole_net_initial_route_materialization_for_domain_cpu(
            n, assigned_node_count, use_assigned_tree, false,
            layer_ctx, net_id, hbt_planning_usage_cpu,
            hbt_planning_used_units, hbt_total_capacity_units,
            compact_pairs, compact_paths, compact_hbts, compact_stats,
            InitialPlanarScaffoldDomainCpu::Compact,
            f3dgr::initial_route::CancellationCallback{}, nullptr))
        return false;

    auto publish_compact_fallback = [&](
        bool attempted,
        const WholeNetInitialRouteBuildStatsCpu* incomplete_rich_stats) {
        pairs = std::move(compact_pairs);
        selected_paths = std::move(compact_paths);
        selected_scaffold_hbts = std::move(compact_hbts);
        build_stats = std::move(compact_stats);
        build_stats.rich_refinement_attempted = attempted ? 1 : 0;
        build_stats.rich_refinement_completed = 0;
        build_stats.rich_refinement_incomplete = 1;
        build_stats.rich_refinement_fallback = 1;
        build_stats.rich_refinement_cancelled = 1;
        if (incomplete_rich_stats != nullptr) {
            auto add_saturating = [&](unsigned long long& destination,
                                      unsigned long long source,
                                      bool& saturated) {
                if (source >
                    std::numeric_limits<unsigned long long>::max() -
                        destination) {
                    destination =
                        std::numeric_limits<unsigned long long>::max();
                    saturated = true;
                } else {
                    destination += source;
                }
            };
            add_saturating(
                build_stats.path_objective_cache_hits,
                incomplete_rich_stats->path_objective_cache_hits,
                build_stats.path_objective_cache_counter_saturated);
            add_saturating(
                build_stats.path_objective_cache_misses,
                incomplete_rich_stats->path_objective_cache_misses,
                build_stats.path_objective_cache_counter_saturated);
            add_saturating(
                build_stats.path_objective_cache_entries,
                incomplete_rich_stats->path_objective_cache_entries,
                build_stats.path_objective_cache_counter_saturated);
            add_saturating(
                build_stats.factorized_endpoint_frontier_submissions,
                incomplete_rich_stats
                    ->factorized_endpoint_frontier_submissions,
                build_stats
                    .factorized_endpoint_frontier_counter_saturated);
            add_saturating(
                build_stats.factorized_endpoint_frontier_unique,
                incomplete_rich_stats
                    ->factorized_endpoint_frontier_unique,
                build_stats
                    .factorized_endpoint_frontier_counter_saturated);
            add_saturating(
                build_stats.factorized_endpoint_frontier_replacements,
                incomplete_rich_stats
                    ->factorized_endpoint_frontier_replacements,
                build_stats
                    .factorized_endpoint_frontier_counter_saturated);
            add_saturating(
                build_stats.factorized_endpoint_frontier_dominated,
                incomplete_rich_stats
                    ->factorized_endpoint_frontier_dominated,
                build_stats
                    .factorized_endpoint_frontier_counter_saturated);
            add_saturating(
                build_stats.factorized_endpoint_closure_replays,
                incomplete_rich_stats
                    ->factorized_endpoint_closure_replays,
                build_stats
                    .factorized_endpoint_frontier_counter_saturated);
            build_stats.path_objective_cache_counter_saturated =
                build_stats.path_objective_cache_counter_saturated ||
                incomplete_rich_stats
                    ->path_objective_cache_counter_saturated;
            build_stats.factorized_endpoint_frontier_counter_saturated =
                build_stats
                    .factorized_endpoint_frontier_counter_saturated ||
                incomplete_rich_stats
                    ->factorized_endpoint_frontier_counter_saturated;
        }
        return true;
    };

    // Query the deadline only after the incumbent is complete.  If an earlier
    // net exhausted the rich budget, this net still gets its compact route but
    // performs no doomed rich-domain work.
    if (should_cancel && should_cancel())
        return publish_compact_fallback(false, nullptr);

    bool rich_cancelled = false;
    f3dgr::initial_route::CancellationCallback rich_should_cancel = [&]() {
        const bool cancelled = should_cancel && should_cancel();
        rich_cancelled = rich_cancelled || cancelled;
        return cancelled;
    };
    vector<pair<int, int>> rich_pairs;
    vector<vector<int>> rich_paths;
    vector<net::HBTEdgeCandidate> rich_hbts;
    WholeNetInitialRouteBuildStatsCpu rich_stats;
    const bool rich_complete =
        build_whole_net_initial_route_materialization_for_domain_cpu(
            n, assigned_node_count, use_assigned_tree, false,
            layer_ctx, net_id, hbt_planning_usage_cpu,
            hbt_planning_used_units, hbt_total_capacity_units,
            rich_pairs, rich_paths, rich_hbts, rich_stats,
            InitialPlanarScaffoldDomainCpu::EvidenceDag,
            rich_should_cancel, nullptr);
    if (rich_complete) {
        pairs = std::move(rich_pairs);
        selected_paths = std::move(rich_paths);
        selected_scaffold_hbts = std::move(rich_hbts);
        build_stats = std::move(rich_stats);
        build_stats.rich_refinement_attempted = 1;
        build_stats.rich_refinement_completed = 1;
        build_stats.rich_refinement_incomplete = 0;
        build_stats.rich_refinement_fallback = 0;
        build_stats.rich_refinement_cancelled = 0;
        return true;
    }
    if (rich_cancelled)
        return publish_compact_fallback(true, &rich_stats);

    // A non-cancellation failure is a structural contract violation.  Do not
    // hide it behind the incumbent: only cooperative deadline cancellation is
    // permitted to downgrade evidence_dag to compact.
    return false;
}

namespace initial_route_detail {


// Sparse typed image used by the post-Initial residual transaction.  Wire
// demand is the official FastRoute/OpenROAD demand.  Ordinary-via landing
// shadow remains a separate proxy and is never allowed to enter official TOF.
struct ResidualContextPatchCpu {
    bool valid = false;
    std::map<int, double> wire;
    std::map<int, double> via_shadow;
    std::map<int, double> combined;
};

struct ResidualContextSnapshotCpu {
    struct EdgeState {
        int idx = -1;
        float edge_demand = 0.0f;
        double official_wire = 0.0;
        double via_shadow = 0.0;
        float external_demand = 0.0f;
        bool has_external_demand = false;
    };
    std::vector<EdgeState> edges;
    std::vector<std::pair<int, double>> gcells;
    std::vector<std::pair<int, double>> die_gcells;
};

inline double residualRoundoffTolerance(double current, double delta) {
    const double scale = std::max(
        1.0, std::max(std::fabs(current), std::fabs(delta)));
    return 64.0 * static_cast<double>(
        std::numeric_limits<float>::epsilon()) * scale;
}

inline bool buildResidualContextPatch(
    const ResourceUnionCpu& resources,
    const RsmtPhysicalLayerDemandContextCpu& context,
    ResidualContextPatchCpu& patch) {
    patch = {};
    if (!resources.feasible || !context.ready()) return false;
    for (const auto& entry : resources.wire_demand) {
        if (entry.first < 0 || entry.first >= TOTAL_GRID_SIZE ||
            !std::isfinite(entry.second) || entry.second <= 0.0 ||
            !context.route_edge_has_positive_capacity(entry.first))
            return false;
        patch.wire[entry.first] = entry.second;
        patch.combined[entry.first] += entry.second;
    }
    if (!buildResourceUnionViaShadowDemand(resources, context, patch.via_shadow))
        return false;
    for (const auto& delta : patch.via_shadow)
        patch.combined[delta.first] += delta.second;
    patch.valid = true;
    return true;
}

inline bool captureResidualContextSnapshot(
    const ResidualContextPatchCpu& patch,
    const RsmtPhysicalLayerDemandContextCpu& context,
    ResidualContextSnapshotCpu& snapshot) {
    snapshot = {};
    if (!patch.valid) return false;
    std::set<int> gcell_ids;
    std::set<int> die_gcell_ids;
    snapshot.edges.reserve(patch.combined.size());
    for (const auto& entry : patch.combined) {
        const int idx = entry.first;
        if (idx < 0 || idx >= static_cast<int>(context.edge_demand.size()) ||
            idx >= static_cast<int>(context.official_wire_edge_demand.size()) ||
            idx >= static_cast<int>(
                context.ordinary_via_shadow_edge_demand.size()))
            return false;
        ResidualContextSnapshotCpu::EdgeState state;
        state.idx = idx;
        state.edge_demand = context.edge_demand[idx];
        state.official_wire = context.official_wire_edge_demand[idx];
        state.via_shadow = context.ordinary_via_shadow_edge_demand[idx];
        if (context.demand_cpu != nullptr) {
            if (idx >= static_cast<int>(context.demand_cpu->size()))
                return false;
            state.external_demand = (*context.demand_cpu)[idx];
            state.has_external_demand = true;
        }
        if (!std::isfinite(state.edge_demand) ||
            !std::isfinite(state.official_wire) ||
            !std::isfinite(state.via_shadow) ||
            (state.has_external_demand &&
             !std::isfinite(state.external_demand)))
            return false;
        snapshot.edges.push_back(state);
        const int gcell = context.gcell_idx_for_edge(idx);
        if (gcell >= 0) gcell_ids.insert(gcell);
        const int die_gcell = context.die_gcell_idx_for_edge(idx);
        if (die_gcell >= 0) die_gcell_ids.insert(die_gcell);
    }
    for (int idx : gcell_ids) {
        if (idx >= static_cast<int>(context.gcell_demand.size()))
            return false;
        snapshot.gcells.push_back({idx, context.gcell_demand[idx]});
    }
    for (int idx : die_gcell_ids) {
        if (idx >= static_cast<int>(context.die_gcell_demand.size()))
            return false;
        snapshot.die_gcells.push_back(
            {idx, context.die_gcell_demand[idx]});
    }
    return true;
}

inline void restoreResidualContextSnapshot(
    const ResidualContextSnapshotCpu& snapshot,
    RsmtPhysicalLayerDemandContextCpu& context) {
    for (const auto& state : snapshot.edges) {
        context.edge_demand[state.idx] = state.edge_demand;
        context.official_wire_edge_demand[state.idx] = state.official_wire;
        context.ordinary_via_shadow_edge_demand[state.idx] =
            state.via_shadow;
        if (state.has_external_demand && context.demand_cpu != nullptr)
            (*context.demand_cpu)[state.idx] = state.external_demand;
    }
    for (const auto& entry : snapshot.gcells)
        context.gcell_demand[entry.first] = entry.second;
    for (const auto& entry : snapshot.die_gcells)
        context.die_gcell_demand[entry.first] = entry.second;
}

inline bool preflightResidualContextPatch(
    const ResidualContextPatchCpu& patch,
    const RsmtPhysicalLayerDemandContextCpu& context,
    double sign) {
    if (!patch.valid || (sign != -1.0 && sign != 1.0)) return false;
    auto nonnegative_after = [&](double current, double delta) {
        if (!std::isfinite(current) || current < 0.0 ||
            !std::isfinite(delta))
            return false;
        return current + delta >=
               -residualRoundoffTolerance(current, delta);
    };
    for (const auto& entry : patch.wire) {
        if (entry.first < 0 || entry.first >= static_cast<int>(
                context.official_wire_edge_demand.size()) ||
            !nonnegative_after(
                context.official_wire_edge_demand[entry.first],
                sign * entry.second))
            return false;
    }
    for (const auto& entry : patch.via_shadow) {
        if (entry.first < 0 || entry.first >= static_cast<int>(
                context.ordinary_via_shadow_edge_demand.size()) ||
            !nonnegative_after(
                context.ordinary_via_shadow_edge_demand[entry.first],
                sign * entry.second))
            return false;
    }
    std::map<int, double> gcell_delta;
    std::map<int, double> die_gcell_delta;
    for (const auto& entry : patch.combined) {
        const int idx = entry.first;
        const double delta = sign * entry.second;
        if (idx < 0 || idx >= static_cast<int>(context.edge_demand.size()) ||
            !nonnegative_after(context.edge_demand[idx], delta))
            return false;
        if (context.demand_cpu != nullptr &&
            (idx >= static_cast<int>(context.demand_cpu->size()) ||
             !nonnegative_after((*context.demand_cpu)[idx], delta)))
            return false;
        const int gcell = context.gcell_idx_for_edge(idx);
        if (gcell >= 0) gcell_delta[gcell] += delta;
        const int die_gcell = context.die_gcell_idx_for_edge(idx);
        if (die_gcell >= 0) die_gcell_delta[die_gcell] += delta;
    }
    for (const auto& entry : gcell_delta) {
        if (entry.first >= static_cast<int>(context.gcell_demand.size()) ||
            !nonnegative_after(context.gcell_demand[entry.first],
                               entry.second))
            return false;
    }
    for (const auto& entry : die_gcell_delta) {
        if (entry.first >= static_cast<int>(
                context.die_gcell_demand.size()) ||
            !nonnegative_after(context.die_gcell_demand[entry.first],
                               entry.second))
            return false;
    }
    return true;
}

inline void applyResidualContextPatchNoFail(
    const ResidualContextPatchCpu& patch,
    RsmtPhysicalLayerDemandContextCpu& context,
    double sign) {
    auto exact_nonnegative_update = [](double current, double delta) {
        const double updated = current + delta;
        // Preflight has already proved non-negativity.  Only a negative value
        // inside the scale-aware floating roundoff envelope may be mapped to
        // exact zero; a material underflow is a contract violation, not a
        // value to hide with a general max(0, ...).
        if (updated < 0.0) {
            const double tolerance =
                residualRoundoffTolerance(current, delta);
            if (updated >= -tolerance) return 0.0;
            std::fprintf(stderr,
                         "[3d-initial-residual] invariant_failed=typed_demand_underflow current=%.17g delta=%.17g updated=%.17g\n",
                         current, delta, updated);
            std::fflush(stderr);
            std::abort();
        }
        return updated;
    };
    for (const auto& entry : patch.wire) {
        double& value = context.official_wire_edge_demand[entry.first];
        value = exact_nonnegative_update(value, sign * entry.second);
    }
    for (const auto& entry : patch.via_shadow) {
        double& value =
            context.ordinary_via_shadow_edge_demand[entry.first];
        value = exact_nonnegative_update(value, sign * entry.second);
    }
    std::map<int, double> gcell_delta;
    std::map<int, double> die_gcell_delta;
    for (const auto& entry : patch.combined) {
        const int idx = entry.first;
        const double delta = sign * entry.second;
        context.edge_demand[idx] = static_cast<float>(
            exact_nonnegative_update(context.edge_demand[idx], delta));
        if (context.demand_cpu != nullptr)
            (*context.demand_cpu)[idx] = static_cast<float>(
                exact_nonnegative_update(
                    (*context.demand_cpu)[idx], delta));
        const int gcell = context.gcell_idx_for_edge(idx);
        if (gcell >= 0) gcell_delta[gcell] += delta;
        const int die_gcell = context.die_gcell_idx_for_edge(idx);
        if (die_gcell >= 0) die_gcell_delta[die_gcell] += delta;
    }
    for (const auto& entry : gcell_delta)
        context.gcell_demand[entry.first] = exact_nonnegative_update(
            context.gcell_demand[entry.first], entry.second);
    for (const auto& entry : die_gcell_delta)
        context.die_gcell_demand[entry.first] = exact_nonnegative_update(
            context.die_gcell_demand[entry.first], entry.second);
}

inline bool routePairRespectsProposedHbts(
    int a,
    int b,
    const std::vector<net::HBTEdgeCandidate>& selected_hbts);

inline bool serializedRouteResourceUnion(
    int net_id,
    const RsmtPhysicalLayerDemandContextCpu& context,
    std::vector<std::pair<int, int>>& route_pairs,
    ResourceUnionCpu& resources) {
    route_pairs.clear();
    resources = {};
    if (net_id < 0 || net_id >= NET_NUM ||
        net_id + 1 >= static_cast<int>(pin_cnt_sum_cpu.size()) ||
        routes == nullptr)
        return false;
    const int pin_begin = pin_cnt_sum_cpu[net_id];
    const int pin_count = pin_cnt_sum_cpu[net_id + 1] - pin_begin;
    if (pin_count <= 0) return false;
    int* net_routes = routes + pin_begin * ROUTE_PER_PIN;
    const int hi = clamp_route_head_cpu(net_routes, pin_count);
    if (hi <= 1 || ((hi - 1) & 1) != 0) return false;
    route_pairs.reserve(static_cast<std::size_t>((hi - 1) / 2));
    for (int slot = 1; slot + 1 < hi; slot += 2) {
        const int a = net_routes[slot];
        const int b = net_routes[slot + 1];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
            b >= TOTAL_GRID_SIZE || !route_pair_geometry_legal_cpu(a, b))
            return false;
        if (rsmt_route_node_die_cpu(a) != rsmt_route_node_die_cpu(b)) {
            if (!routePairRespectsProposedHbts(
                    a, b, nets[net_id].selected_hbt_edges))
                return false;
            route_pairs.push_back({a, b});
            continue;
        }
        route_pairs.push_back({a, b});
        if (!addPathToResourceUnion(
                std::vector<int>{a, b}, net_id, context,
                resources, true))
            return false;
    }
    return !route_pairs.empty();
}

inline double residualCurrentTofRelief(
    const ResourceUnionCpu& resources,
    const RsmtPhysicalLayerDemandContextCpu& context) {
    if (!resources.feasible || context.capacity_cpu == nullptr)
        return -1.0;
    double relief = 0.0;
    for (const auto& entry : resources.wire_demand) {
        const int idx = entry.first;
        if (idx < 0 || idx >= static_cast<int>(
                context.official_wire_edge_demand.size()) ||
            idx >= static_cast<int>(context.capacity_cpu->size()))
            return -1.0;
        const double demand = context.official_wire_edge_demand[idx];
        const double capacity = std::max(
            0.0, static_cast<double>((*context.capacity_cpu)[idx]));
        if (!std::isfinite(demand) || !std::isfinite(capacity) ||
            demand + residualRoundoffTolerance(demand, entry.second) <
                entry.second)
            return -1.0;
        f3dgr::RoutingOfficialOverflowTerms removal_delta;
        if (!f3dgr::computeRoutingOfficialOverflowDelta(
                demand, -entry.second, capacity, removal_delta,
                0.001, residualRoundoffTolerance(demand, entry.second)))
            return -1.0;
        relief -= removal_delta.total();
    }
    return relief;
}

inline double residualTotalWireTof(
    const RsmtPhysicalLayerDemandContextCpu& context) {
    if (context.capacity_cpu == nullptr)
        return std::numeric_limits<double>::quiet_NaN();
    const int count = std::min(
        static_cast<int>(context.official_wire_edge_demand.size()),
        static_cast<int>(context.capacity_cpu->size()));
    double tof = 0.0;
    for (int idx = 0; idx < count; ++idx) {
        if (context.cache != nullptr &&
            !context.cache->routable[static_cast<std::size_t>(idx)])
            continue;
        const double demand = context.official_wire_edge_demand[idx];
        const double capacity = std::max(
            0.0, static_cast<double>((*context.capacity_cpu)[idx]));
        if (!std::isfinite(demand) || !std::isfinite(capacity))
            return std::numeric_limits<double>::quiet_NaN();
        f3dgr::RoutingOfficialOverflowTerms terms;
        if (!f3dgr::computeRoutingOfficialOverflowTerms(
                demand, capacity, terms))
            return std::numeric_limits<double>::quiet_NaN();
        tof += terms.total();
    }
    return tof;
}

struct ResidualPerDieWireSummaryCpu {
    bool valid = false;
    std::vector<double> demand;
    std::vector<double> capacity;
    std::vector<double> tof;
};

inline ResidualPerDieWireSummaryCpu residualPerDieWireSummary(
    const RsmtPhysicalLayerDemandContextCpu& context) {
    ResidualPerDieWireSummaryCpu summary;
    if (context.capacity_cpu == nullptr || context.die_count <= 0 ||
        three_d_layer_to_die == nullptr)
        return summary;
    summary.demand.assign(context.die_count, 0.0);
    summary.capacity.assign(context.die_count, 0.0);
    summary.tof.assign(context.die_count, 0.0);
    const int count = std::min(
        static_cast<int>(context.official_wire_edge_demand.size()),
        static_cast<int>(context.capacity_cpu->size()));
    for (int idx = 0; idx < count; ++idx) {
        if (context.cache == nullptr ||
            !context.cache->routable[static_cast<std::size_t>(idx)])
            continue;
        const GridCoord edge = IDX_decode(idx);
        if (edge.l < 0 || edge.l >= L) return {};
        const int die = three_d_layer_to_die[edge.l];
        if (die < 0 || die >= context.die_count) return {};
        const double demand = context.official_wire_edge_demand[idx];
        const double capacity = std::max(
            0.0, static_cast<double>((*context.capacity_cpu)[idx]));
        if (!std::isfinite(demand) || demand < 0.0 ||
            !std::isfinite(capacity))
            return {};
        f3dgr::RoutingOfficialOverflowTerms terms;
        if (!f3dgr::computeRoutingOfficialOverflowTerms(
                demand, capacity, terms))
            return {};
        summary.demand[die] += demand;
        summary.capacity[die] += capacity;
        summary.tof[die] += terms.total();
    }
    summary.valid = true;
    return summary;
}

inline bool hbtCandidateMatchesCrossing(
    const std::vector<net::HBTEdgeCandidate>& selected_hbts,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_x,
    int upper_y) {
    for (auto candidate : selected_hbts) {
        if (!normalize_hbt_candidate_cpu(candidate)) continue;
        if (candidate.lower_l == lower_l && candidate.x == lower_x &&
            candidate.y == lower_y && candidate.upper_x == upper_x &&
            candidate.upper_y == upper_y)
            return true;
    }
    return false;
}

inline bool routePairRespectsProposedHbts(
    int a,
    int b,
    const std::vector<net::HBTEdgeCandidate>& selected_hbts) {
    if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE || b >= TOTAL_GRID_SIZE ||
        !route_pair_geometry_legal_cpu(a, b))
        return false;
    const GridCoord ca = IDX_decode(a);
    const GridCoord cb = IDX_decode(b);
    if (ca.l == cb.l) return true;
    const int lo = std::min(ca.l, cb.l);
    const int hi = std::max(ca.l, cb.l);
    if (hi == lo + 1 && isDieCrossingAdjacent(lo, hi)) {
        const bool a_is_lower = ca.l == lo;
        return hbtCandidateMatchesCrossing(
            selected_hbts, lo,
            a_is_lower ? ca.x : cb.x,
            a_is_lower ? ca.y : cb.y,
            a_is_lower ? cb.x : ca.x,
            a_is_lower ? cb.y : ca.y);
    }
    if (ca.x != cb.x || ca.y != cb.y) return false;
    for (int layer = lo; layer < hi; ++layer) {
        if (!isDieCrossingAdjacent(layer, layer + 1)) continue;
        const int upper_x = getHBTEdgeUpperX(layer, ca.x, ca.y);
        const int upper_y = getHBTEdgeUpperY(layer, ca.x, ca.y);
        if (!hbtCandidateMatchesCrossing(
                selected_hbts, layer, ca.x, ca.y,
                upper_x, upper_y))
            return false;
    }
    return true;
}

struct ResidualPreparedRouteCpu {
    bool valid = false;
    int pin_begin = 0;
    int capacity = 0;
    int old_hi = 1;
    std::vector<MaterializedRoutePairCpu> pairs;
    std::vector<unsigned char> demands;
    std::array<int, 2> old_hbt_sites{{-1, -1}};
    std::array<int, 2> new_hbt_sites{{-1, -1}};
    int hbt_unit_delta = 0;
};

inline float* residualActiveHbtUsageLedgerCpu() {
    if (three_d_hbt_resource_phase ==
        static_cast<int>(f3dgr::HbtResourcePhase::Physical))
        return three_d_hbt_edge_demand;
    if (three_d_hbt_resource_phase ==
        static_cast<int>(f3dgr::HbtResourcePhase::Planning))
        return three_d_hbt_edge_reserved;
    return nullptr;
}

inline bool prepareResidualRouteCommit(
    int net_id,
    const std::vector<std::pair<int, int>>& candidate_pairs,
    std::vector<net::HBTEdgeCandidate>& proposed_hbts,
    const std::vector<float>& hbt_planning_usage_cpu,
    ResidualPreparedRouteCpu& prepared) {
    prepared = {};
    if (net_id < 0 || net_id >= NET_NUM ||
        net_id >= static_cast<int>(nets.size()) ||
        net_id + 1 >= static_cast<int>(pin_cnt_sum_cpu.size()) ||
        routes == nullptr || routes_demand == nullptr ||
        (proposed_hbts.size() != 0 && proposed_hbts.size() != 2))
        return false;
    for (auto& candidate : proposed_hbts)
        if (!normalize_hbt_candidate_cpu(candidate)) return false;

    std::vector<MaterializedRoutePairCpu> raw;
    raw.reserve(candidate_pairs.size() + proposed_hbts.size());
    for (const auto& pair : candidate_pairs) {
        if (!routePairRespectsProposedHbts(
                pair.first, pair.second, proposed_hbts))
            return false;
        raw.push_back({pair.first, pair.second, false});
    }
    for (const auto& candidate : proposed_hbts) {
        const int lower = IDX(
            candidate.lower_l, candidate.x, candidate.y);
        const int upper = IDX(
            candidate.upper_l, candidate.upper_x, candidate.upper_y);
        if (!routePairRespectsProposedHbts(lower, upper, proposed_hbts))
            return false;
        raw.push_back({lower, upper, true,
                       MaterializedRouteRoleCpu::HbtEdge,
                       -1});
    }
    unsigned long long duplicate_skips = 0;
    unsigned long long merged_wire = 0;
    unsigned long long merged_via = 0;
    canonicalize_materialized_route_pairs_cpu(
        raw, prepared.pairs, duplicate_skips, merged_wire, merged_via);
    if (prepared.pairs.empty() ||
        !verify_materialized_route_tree_connected_cpu(
            net_id, prepared.pairs, &proposed_hbts))
        return false;

    prepared.pin_begin = pin_cnt_sum_cpu[net_id];
    const int pin_count = pin_cnt_sum_cpu[net_id + 1] - prepared.pin_begin;
    if (pin_count <= 0) return false;
    prepared.capacity = std::max(1, pin_count * static_cast<int>(
                                      ROUTE_PER_PIN));
    int* net_routes = routes + prepared.pin_begin * ROUTE_PER_PIN;
    prepared.old_hi = clamp_route_head_cpu(net_routes, pin_count);
    const std::size_t required = 1 + 2 * prepared.pairs.size();
    if (required > static_cast<std::size_t>(prepared.capacity))
        return false;
    prepared.demands.reserve(prepared.pairs.size());
    for (const auto& pair : prepared.pairs) {
        const unsigned char demand = route_pair_openroad_demand_factor_cpu(
            net_id, pair.p0, pair.p1, 1);
        if (demand == 0) return false;
        prepared.demands.push_back(demand);
    }

    std::vector<net::HBTEdgeCandidate> old_hbts =
        nets[net_id].selected_hbt_edges;
    if ((old_hbts.size() != 0 && old_hbts.size() != 2) ||
        (proposed_hbts.size() != 0 && proposed_hbts.size() != 2))
        return false;
    for (auto& candidate : old_hbts)
        if (!normalize_hbt_candidate_cpu(candidate)) return false;
    if (!old_hbts.empty() || !proposed_hbts.empty()) {
        float* active_hbt_usage = residualActiveHbtUsageLedgerCpu();
        if (three_d_hbt_edge_capacity == nullptr ||
            active_hbt_usage == nullptr ||
            hbt_planning_usage_cpu.size() <
                static_cast<std::size_t>(TOTAL_GRID_SIZE))
            return false;
        std::map<int, double> signed_site_delta;
        for (std::size_t i = 0; i < old_hbts.size(); ++i) {
            const int site = hbt_candidate_site_idx_cpu(old_hbts[i]);
            prepared.old_hbt_sites[i] = site;
            if (site < 0 || site >= TOTAL_GRID_SIZE) return false;
            signed_site_delta[site] -= 1.0;
        }
        for (std::size_t i = 0; i < proposed_hbts.size(); ++i) {
            const int site = hbt_candidate_site_idx_cpu(proposed_hbts[i]);
            prepared.new_hbt_sites[i] = site;
            if (site < 0 || site >= TOTAL_GRID_SIZE)
                return false;
            signed_site_delta[site] += 1.0;
        }
        if (!proposed_hbts.empty() &&
            prepared.new_hbt_sites[0] == prepared.new_hbt_sites[1])
            return false;
        for (const auto& entry : signed_site_delta) {
            const int site = entry.first;
            const double delta = entry.second;
            if (site < 0 || site >= TOTAL_GRID_SIZE ||
                !std::isfinite(hbt_planning_usage_cpu[site]) ||
                !std::isfinite(active_hbt_usage[site]) ||
                !std::isfinite(three_d_hbt_edge_capacity[site]) ||
                std::fabs(static_cast<double>(
                    hbt_planning_usage_cpu[site]) -
                    static_cast<double>(active_hbt_usage[site])) >
                    residualRoundoffTolerance(
                        hbt_planning_usage_cpu[site],
                        active_hbt_usage[site]) ||
                static_cast<double>(hbt_planning_usage_cpu[site]) + delta <
                    -residualRoundoffTolerance(
                        hbt_planning_usage_cpu[site], delta) ||
                static_cast<double>(hbt_planning_usage_cpu[site]) + delta >
                    static_cast<double>(three_d_hbt_edge_capacity[site]) +
                        residualRoundoffTolerance(
                            hbt_planning_usage_cpu[site], delta))
                return false;
        }
    }
    prepared.hbt_unit_delta = static_cast<int>(proposed_hbts.size()) -
                              static_cast<int>(old_hbts.size());
    prepared.valid = true;
    return true;
}

inline bool materializedRouteResourceUnion(
    int net_id,
    const std::vector<MaterializedRoutePairCpu>& route_pairs,
    const RsmtPhysicalLayerDemandContextCpu& context,
    ResourceUnionCpu& resources) {
    resources = {};
    bool has_physical_route = false;
    for (const auto& pair : route_pairs) {
        if (pair.p0 < 0 || pair.p1 < 0 ||
            pair.p0 >= TOTAL_GRID_SIZE || pair.p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(pair.p0, pair.p1))
            return false;
        if (pair.hbt_pair) continue;
        if (rsmt_route_node_die_cpu(pair.p0) !=
            rsmt_route_node_die_cpu(pair.p1))
            return false;
        if (!addPathToResourceUnion(
                std::vector<int>{pair.p0, pair.p1}, net_id,
                context, resources, true))
            return false;
        has_physical_route = true;
    }
    return has_physical_route;
}

inline void commitResidualRouteNoFail(
    int net_id,
    ResidualPreparedRouteCpu& prepared,
    std::vector<net::HBTEdgeCandidate>& proposed_hbts,
    std::vector<float>& hbt_planning_usage_cpu,
    double& hbt_planning_used_units) {
    int* net_routes = routes + prepared.pin_begin * ROUTE_PER_PIN;
    unsigned char* net_demands =
        routes_demand + prepared.pin_begin * ROUTE_PER_PIN;
    int out = 1;
    for (std::size_t i = 0; i < prepared.pairs.size(); ++i) {
        net_routes[out] = prepared.pairs[i].p0;
        net_routes[out + 1] = prepared.pairs[i].p1;
        net_demands[out] = prepared.demands[i];
        net_demands[out + 1] = 0;
        out += 2;
    }
    net_routes[0] = out;
    for (int slot = out; slot < prepared.old_hi &&
         slot < prepared.capacity; ++slot) {
        net_routes[slot] = 0;
        net_demands[slot] = 0;
    }
    std::map<int, float> hbt_delta;
    for (int site : prepared.old_hbt_sites)
        if (site >= 0) hbt_delta[site] -= 1.0f;
    for (int site : prepared.new_hbt_sites)
        if (site >= 0) hbt_delta[site] += 1.0f;
    float* active_hbt_usage = residualActiveHbtUsageLedgerCpu();
    for (const auto& entry : hbt_delta) {
        hbt_planning_usage_cpu[entry.first] += entry.second;
        if (active_hbt_usage != nullptr)
            active_hbt_usage[entry.first] += entry.second;
    }
    nets[net_id].selected_hbt_edges.swap(proposed_hbts);
    hbt_planning_used_units += prepared.hbt_unit_delta;
    if (three_d_hbt_resource_phase ==
        static_cast<int>(f3dgr::HbtResourcePhase::Planning))
        three_d_hbt_edge_reserved_total += prepared.hbt_unit_delta;
    three_d_hbt_candidate_selected_count += prepared.hbt_unit_delta;
    canonical_route_graph_mark_dirty_net_cpu(net_id);
    mark_three_d_route_state_dirty_db_net_cpu(
        nets[net_id].original_net_id);
}

}  // namespace initial_route_detail

// Working-state Physical Pattern rich epoch.
//
// The retired R0 batch path solved every Z/three-bend proposal against one
// immutable image and published only after the global search barrier.  On
// bp_fe, 2704 of 4392 fully solved proposals then lost revalidation.  This
// path instead orders the exact R0 contributors by removable TOF, rechecks the
// contribution immediately before service, solves one complete local evidence
// domain against the current ledger minus that net, and publishes atomically
// before advancing.  A late net whose current route no longer relieves any
// overflow retires before candidate generation.
static inline void run_3d_physical_pattern_basic_rich_working_epoch_cpu(
    const vector<int> &net_list,
    RsmtPhysicalLayerDemandContextCpu &layer_ctx,
    vector<float> &hbt_planning_usage_cpu,
    double &hbt_planning_used_units,
    ThreeDMaterializationStatsCpu &stats) {
    using namespace initial_route_detail;
    using Objective = f3dgr::initial_route::Objective;

    if (!three_d_enabled || !layer_ctx.ready() ||
        initial_planar_scaffold_mode_cpu() != "evidence_dag")
        return;

    struct EligibleNet {
        int net_id = -1;
        double removable_tof = 0.0;
    };
    std::vector<EligibleNet> eligible;
    eligible.reserve(net_list.size());
    for (int net_id : net_list) {
        if (net_id < 0 || net_id >= static_cast<int>(nets.size())) continue;
        std::vector<std::pair<int, int>> current_pairs;
        ResourceUnionCpu current_resources;
        if (!serializedRouteResourceUnion(
                net_id, layer_ctx, current_pairs, current_resources))
            continue;
        const double removable =
            residualCurrentTofRelief(current_resources, layer_ctx);
        if (std::isfinite(removable) && removable > 1.0e-12)
            eligible.push_back({net_id, removable});
    }
    std::sort(eligible.begin(), eligible.end(),
              [](const EligibleNet& lhs, const EligibleNet& rhs) {
                  // Exact comparison is required for a strict weak order;
                  // tolerance-based sort predicates can be non-transitive.
                  if (lhs.removable_tof != rhs.removable_tof)
                      return lhs.removable_tof > rhs.removable_tof;
                  return lhs.net_id < rhs.net_id;
              });

    stats.rich_epoch_eligible_nets = eligible.size();
    const double start_tof = residualTotalWireTof(layer_ctx);
    const double start_time = elapsed_time();
    unsigned long long attempted = 0;
    unsigned long long completed = 0;
    unsigned long long visited = 0;
    unsigned long long retired_noncontributor = 0;
    unsigned long long preflight_reject = 0;
    unsigned long long solve_reject = 0;
    unsigned long long working_reject = 0;
    unsigned long long resource_image_mismatch = 0;
    unsigned long long rollbacks = 0;
    unsigned long long committed = 0;
    unsigned long long candidate_arcs = 0;
    unsigned long long selected_straight = 0;
    unsigned long long selected_l = 0;
    unsigned long long selected_z = 0;
    unsigned long long selected_three_bend = 0;

    auto deadline_reached = []() {
        return route_deadline_reached(
            ROUTE_STAGE3_RESERVE_SEC + ROUTE_FINALIZE_RESERVE_SEC);
    };

    for (const EligibleNet& entry : eligible) {
        if (deadline_reached()) {
            stats.rich_epoch_deadline_hit = true;
            break;
        }
        visited++;
        const int net_id = entry.net_id;
        std::vector<std::pair<int, int>> current_pairs;
        ResourceUnionCpu current_resources;
        if (!serializedRouteResourceUnion(
                net_id, layer_ctx, current_pairs, current_resources)) {
            preflight_reject++;
            continue;
        }
        const double current_relief =
            residualCurrentTofRelief(current_resources, layer_ctx);
        if (!std::isfinite(current_relief) || current_relief <= 1.0e-12) {
            retired_noncontributor++;
            continue;
        }

        ResidualContextPatchCpu current_patch;
        ResidualContextSnapshotCpu current_snapshot;
        if (!buildResidualContextPatch(
                current_resources, layer_ctx, current_patch) ||
            !captureResidualContextSnapshot(
                current_patch, layer_ctx, current_snapshot) ||
            !preflightResidualContextPatch(
                current_patch, layer_ctx, -1.0)) {
            preflight_reject++;
            continue;
        }
        applyResidualContextPatchNoFail(current_patch, layer_ctx, -1.0);
        const Objective current_objective =
            evaluateResourceUnion(current_resources, layer_ctx);
        if (!current_objective.feasible) {
            restoreResidualContextSnapshot(current_snapshot, layer_ctx);
            solve_reject++;
            rollbacks++;
            continue;
        }

        attempted++;
        int assigned_node_count = 0;
        const bool use_assigned_tree =
            stage3_assigned_tree_nodes_available_cpu(
                nets[net_id], assigned_node_count);
        std::vector<std::pair<int, int>> candidate_pairs;
        std::vector<std::vector<int>> candidate_paths;
        std::vector<net::HBTEdgeCandidate> unused_scaffold_hbts;
        WholeNetInitialRouteBuildStatsCpu build_stats;
        const bool built =
            build_whole_net_initial_route_materialization_for_domain_cpu(
                nets[net_id], assigned_node_count, use_assigned_tree, false,
                &layer_ctx, net_id, &hbt_planning_usage_cpu,
                hbt_planning_used_units,
                static_cast<double>(three_d_hbt_total),
                candidate_pairs, candidate_paths, unused_scaffold_hbts,
                build_stats, InitialPlanarScaffoldDomainCpu::EvidenceDag,
                deadline_reached, nullptr);
        if (!built || !build_stats.exact_union_objective.feasible) {
            restoreResidualContextSnapshot(current_snapshot, layer_ctx);
            rollbacks++;
            if (deadline_reached()) {
                stats.rich_epoch_deadline_hit = true;
                break;
            }
            solve_reject++;
            continue;
        }
        completed++;
        candidate_arcs += build_stats.candidate_arcs;
        selected_straight += build_stats.scaffold_selected_straight;
        selected_l += build_stats.scaffold_selected_l;
        selected_z += build_stats.scaffold_selected_z;
        selected_three_bend += build_stats.scaffold_selected_three_bend;

        // The ordinary Initial geometry solve preserves the net's existing
        // HBT topology.  HBT insertion/removal has its own residual epoch.
        std::vector<net::HBTEdgeCandidate> proposed_hbts =
            nets[net_id].selected_hbt_edges;
        ResidualPreparedRouteCpu prepared;
        if (!prepareResidualRouteCommit(
                net_id, candidate_pairs, proposed_hbts,
                hbt_planning_usage_cpu, prepared)) {
            restoreResidualContextSnapshot(current_snapshot, layer_ctx);
            preflight_reject++;
            rollbacks++;
            continue;
        }
        ResourceUnionCpu candidate_resources;
        if (!materializedRouteResourceUnion(
                net_id, prepared.pairs, layer_ctx, candidate_resources))
            candidate_resources.feasible = false;
        const Objective candidate_objective =
            evaluateResourceUnion(candidate_resources, layer_ctx);
        stats.rich_epoch_revalidated++;
        const double closure_scale = std::max(
            1.0, std::max(
                std::fabs(candidate_objective.total_overflow_delta),
                std::fabs(
                    build_stats.exact_union_objective
                        .total_overflow_delta)));
        if (!candidate_objective.feasible ||
            std::fabs(
                candidate_objective.total_overflow_delta -
                build_stats.exact_union_objective
                    .total_overflow_delta) >
                1.0e-9 * closure_scale) {
            restoreResidualContextSnapshot(current_snapshot, layer_ctx);
            resource_image_mismatch++;
            rollbacks++;
            continue;
        }
        if (f3dgr::initial_route::compareObjectives(
                candidate_objective, current_objective,
                f3dgr::initial_route::ObjectiveOrder::
                    PhysicalTofHistoryAccessBeforeConvexWire) >= 0) {
            restoreResidualContextSnapshot(current_snapshot, layer_ctx);
            working_reject++;
            rollbacks++;
            continue;
        }
        ResidualContextPatchCpu candidate_patch;
        if (!buildResidualContextPatch(
                candidate_resources, layer_ctx, candidate_patch) ||
            !preflightResidualContextPatch(
                candidate_patch, layer_ctx, 1.0)) {
            restoreResidualContextSnapshot(current_snapshot, layer_ctx);
            preflight_reject++;
            rollbacks++;
            continue;
        }
        applyResidualContextPatchNoFail(candidate_patch, layer_ctx, 1.0);
        commitResidualRouteNoFail(
            net_id, prepared, proposed_hbts,
            hbt_planning_usage_cpu, hbt_planning_used_units);
        committed++;
    }

    stats.rich_refinement_attempted_nets += attempted;
    stats.rich_refinement_completed_nets += completed;
    stats.rich_epoch_complete_proposals += completed;
    stats.rich_epoch_committed += committed;
    stats.rich_epoch_stale_reject = 0;
    stats.rich_epoch_preflight_reject += preflight_reject;
    stats.rich_epoch_resource_image_mismatch += resource_image_mismatch;
    stats.rich_epoch_rollbacks += rollbacks;
    stats.rich_epoch_registered_tasks = eligible.size();
    stats.rich_epoch_services = attempted;
    stats.rich_epoch_first_services = attempted;
    const unsigned long long terminal_tasks =
        stats.rich_epoch_deadline_hit && visited > 0
            ? visited - 1 : visited;
    stats.rich_epoch_completed_tasks = terminal_tasks;
    stats.rich_epoch_pending_tasks =
        eligible.size() >= terminal_tasks
            ? eligible.size() - terminal_tasks : 0;
    stats.rich_epoch_work_units = candidate_arcs;
    stats.rich_epoch_working_state = true;
    const unsigned long long fallback =
        eligible.size() >= completed ? eligible.size() - completed : 0;
    stats.rich_refinement_incomplete_nets += fallback;
    stats.rich_refinement_fallback_nets += fallback;
    stats.rich_refinement_cancelled_nets += fallback;
    stats.rich_epoch_accounting_ok =
        completed + fallback == eligible.size() &&
        completed <= attempted && attempted <= eligible.size() &&
        terminal_tasks + stats.rich_epoch_pending_tasks == eligible.size();
    if (committed > 0) {
        CHECK_HOST_RUNTIME(hostSynchronize());
        mark_three_d_route_slots_mutated_cpu(
            "physical_pattern_rich_working_epoch");
    }
    const double finish_tof = residualTotalWireTof(layer_ctx);
    const double tof_scale = std::max(
        1.0, std::max(std::fabs(start_tof), std::fabs(finish_tof)));
    if (!std::isfinite(start_tof) || !std::isfinite(finish_tof) ||
        finish_tof > start_tof + 1.0e-9 * tof_scale ||
        !stats.rich_epoch_accounting_ok) {
        std::fprintf(
            stderr,
            "[3d-physical-pattern-rich-working] fail_closed=1 reason=%s tof=(before=%.17g,after=%.17g) accounting_ok=%d\n",
            !stats.rich_epoch_accounting_ok
                ? "accounting" : "working_tof_regression",
            start_tof, finish_tof,
            stats.rich_epoch_accounting_ok ? 1 : 0);
        std::fflush(stderr);
        std::exit(2);
    }
    if (LOG) {
        std::printf(
            "    [3d-physical-pattern-rich-working] policy=current_tof_relief_desc_then_net_id ledger=working_state_atomic eligible=%zu visited=%llu attempted=%llu completed=%llu retired_noncontributor=%llu reject=(preflight=%llu,solve=%llu,working=%llu,resource_image=%llu) committed=%llu stale_reject=0 rollbacks=%llu candidate_arcs=%llu selected=(straight=%llu,L=%llu,Z=%llu,three_bend=%llu) tof=(before=%.12g,after=%.12g,drop=%.12g) deadline_hit=%d pending=%llu accounting_ok=%d wall=%.3fs\n",
            eligible.size(), visited, attempted, completed,
            retired_noncontributor, preflight_reject, solve_reject,
            working_reject, resource_image_mismatch, committed, rollbacks,
            candidate_arcs,
            selected_straight, selected_l, selected_z,
            selected_three_bend, start_tof, finish_tof,
            start_tof - finish_tof,
            stats.rich_epoch_deadline_hit ? 1 : 0,
            stats.rich_epoch_pending_tasks,
            stats.rich_epoch_accounting_ok ? 1 : 0,
            elapsed_time() - start_time);
        std::fflush(stdout);
    }
}

// Formal Physical Pattern engine.  Unlike the retained compatibility helper
// below, this path jointly serves basic/rich planar alternatives and complete
// 0<->2 / 2->2 HBT transitions in deterministic fair waves.  Pathfinder
// history is dimensionless excess ratio, bootstrapped from the Initial
// checkpoint and refreshed after every published wave.  It is a secondary
// key only: no committed move may increase authoritative total overflow.
static inline void
run_3d_physical_pattern_negotiated_basic_rich_and_hbt_epochs_cpu(
    const vector<int> &net_list,
    RsmtPhysicalLayerDemandContextCpu &layer_ctx,
    vector<float> &hbt_planning_usage_cpu,
    double &hbt_planning_used_units,
    ThreeDMaterializationStatsCpu &stats) {
    using namespace initial_route_detail;
    using Objective = f3dgr::initial_route::Objective;
    using HbtOutcome =
        f3dgr::metal_sharing::CompleteHbtPairEvaluationOutcome;

    if (!three_d_enabled || !layer_ctx.ready() ||
        initial_planar_scaffold_mode_cpu() != "evidence_dag")
        return;

    const double start_tof = residualTotalWireTof(layer_ctx);
    if (!std::isfinite(start_tof)) return;
    if (layer_ctx.capacity_cpu == nullptr || demand == nullptr ||
        three_d_via_edge_demand == nullptr ||
        layer_ctx.capacity_cpu->size() !=
            static_cast<std::size_t>(TOTAL_GRID_SIZE)) {
        std::fprintf(stderr,
                     "[3d-physical-pattern-negotiated] fail_closed=1 reason=missing_typed_access_ledger\n");
        std::exit(2);
    }
    std::vector<float> access_wire_demand(
        static_cast<std::size_t>(TOTAL_GRID_SIZE), 0.0f);
    std::vector<float> access_via_demand(
        static_cast<std::size_t>(TOTAL_GRID_SIZE), 0.0f);
    std::vector<float> access_via_capacity(
        static_cast<std::size_t>(TOTAL_GRID_SIZE), 0.0f);
    CHECK_HOST_RUNTIME(hostSynchronize());
    hostCopy(access_wire_demand.data(), demand,
             sizeof(float) * static_cast<std::size_t>(TOTAL_GRID_SIZE),
             HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(access_via_demand.data(), three_d_via_edge_demand,
             sizeof(float) * static_cast<std::size_t>(TOTAL_GRID_SIZE),
             HOST_COPY_RUNTIME_TO_HOST);
    if (three_d_via_edge_capacity == nullptr) {
        std::fprintf(stderr,
                     "[3d-physical-pattern-negotiated] fail_closed=1 reason=missing_typed_via_capacity\n");
        std::exit(2);
    }
    hostCopy(access_via_capacity.data(), three_d_via_edge_capacity,
             sizeof(float) * static_cast<std::size_t>(TOTAL_GRID_SIZE),
             HOST_COPY_RUNTIME_TO_HOST);
    std::vector<double> fixed_pin_access_pressure;
    if (!build_physical_pin_access_pressure_cpu(
            fixed_pin_access_pressure)) {
        std::fprintf(stderr,
                     "[3d-physical-pattern-negotiated] fail_closed=1 reason=invalid_fixed_pin_access\n");
        std::exit(2);
    }
    if (!build_physical_access_cell_ledger_cpu(
            access_wire_demand, *layer_ctx.capacity_cpu,
            access_via_demand, fixed_pin_access_pressure,
            layer_ctx.physical_access_cell_demand,
            layer_ctx.physical_access_cell_capacity)) {
        std::fprintf(stderr,
                     "[3d-physical-pattern-negotiated] fail_closed=1 reason=invalid_typed_access_search_ledger\n");
        std::exit(2);
    }
    layer_ctx.physical_access_background_overlay = nullptr;
    layer_ctx.physical_access_search_enabled = true;
    for (int index = 0; index < TOTAL_GRID_SIZE; ++index) {
        const double working =
            layer_ctx.official_wire_edge_demand[index];
        const double authoritative = access_wire_demand[index];
        const double tolerance = 256.0 *
            std::numeric_limits<float>::epsilon() *
            std::max(1.0, std::max(std::fabs(working),
                                   std::fabs(authoritative)));
        if (!std::isfinite(working) ||
            std::fabs(working - authoritative) > tolerance) {
            std::fprintf(stderr,
                         "[3d-physical-pattern-negotiated] fail_closed=1 reason=typed_access_wire_handoff_mismatch edge=%d working=%.17g authoritative=%.17g\n",
                         index, working, authoritative);
            std::exit(2);
        }
    }
    const double start_time = elapsed_time();
    auto deadline_reached = []() {
        return route_deadline_reached(
            ROUTE_STAGE3_RESERVE_SEC + ROUTE_FINALIZE_RESERVE_SEC);
    };

    std::vector<double> wire_history(TOTAL_GRID_SIZE, 0.0);
    std::vector<double> access_history(TOTAL_GRID_SIZE, 0.0);
    std::vector<double> via_history(TOTAL_GRID_SIZE, 0.0);
    unsigned long long history_updates = 0;
    unsigned long long wire_history_resources = 0;
    unsigned long long access_history_resources = 0;
    unsigned long long via_history_resources = 0;
    long double wire_history_mass = 0.0L;
    long double access_history_mass = 0.0L;
    long double via_history_mass = 0.0L;
    auto update_history_from_working_congestion = [&]() {
        if (layer_ctx.capacity_cpu == nullptr ||
            layer_ctx.official_wire_edge_demand.size() <
                static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
            layer_ctx.capacity_cpu->size() <
                static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
            layer_ctx.physical_access_cell_demand.size() <
                static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
            layer_ctx.physical_access_cell_capacity.size() <
                static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
            access_via_demand.size() <
                static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
            access_via_capacity.size() <
                static_cast<std::size_t>(TOTAL_GRID_SIZE))
            return false;
        unsigned long long updated_wire = 0;
        unsigned long long updated_access = 0;
        unsigned long long updated_via = 0;
        long double added_wire_mass = 0.0L;
        long double added_access_mass = 0.0L;
        long double added_via_mass = 0.0L;
        auto update_one = [](
            double demand_value, double capacity_value,
            double& history_value, unsigned long long& updated,
            long double& added_mass) {
            if (!std::isfinite(demand_value) || demand_value < 0.0 ||
                !std::isfinite(capacity_value) || capacity_value < 0.0 ||
                !std::isfinite(history_value) || history_value < 0.0)
                return false;
            if (demand_value <= capacity_value) return true;
            const double denominator = std::max(
                demand_value, capacity_value);
            if (!(denominator > 0.0) || !std::isfinite(denominator))
                return false;
            const double increment =
                (demand_value - capacity_value) / denominator;
            if (!(increment > 0.0) || !std::isfinite(increment) ||
                !std::isfinite(history_value + increment) ||
                updated == std::numeric_limits<unsigned long long>::max())
                return false;
            history_value += increment;
            ++updated;
            added_mass += static_cast<long double>(increment);
            return std::isfinite(added_mass);
        };
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            const double wire_capacity = static_cast<double>(
                (*layer_ctx.capacity_cpu)[idx]);
            const double wire_demand =
                layer_ctx.official_wire_edge_demand[idx];
            if (!update_one(
                    wire_demand, wire_capacity, wire_history[idx],
                    updated_wire, added_wire_mass))
                return false;

            const double cell_demand =
                layer_ctx.physical_access_cell_demand[idx];
            const double cell_capacity =
                layer_ctx.physical_access_cell_capacity[idx];
            if (!update_one(
                    cell_demand, cell_capacity, access_history[idx],
                    updated_access, added_access_mass))
                return false;

            const GridCoord via = IDX_decode(idx);
            if (ordinary_via_resource_index_cpu(
                    via.l, via.x, via.y) == idx &&
                !update_one(
                    static_cast<double>(access_via_demand[idx]),
                    static_cast<double>(access_via_capacity[idx]),
                    via_history[idx], updated_via, added_via_mass))
                return false;
        }
        history_updates++;
        wire_history_resources += updated_wire;
        access_history_resources += updated_access;
        via_history_resources += updated_via;
        wire_history_mass += added_wire_mass;
        access_history_mass += added_access_mass;
        via_history_mass += added_via_mass;
        return true;
    };
    if (!update_history_from_working_congestion()) return;
    const std::vector<double>* previous_history =
        layer_ctx.negotiated_history;
    const std::vector<double>* previous_access_history =
        layer_ctx.physical_access_negotiated_history;
    const std::vector<double>* previous_via_history =
        layer_ctx.ordinary_via_negotiated_history;
    layer_ctx.negotiated_history = &wire_history;
    layer_ctx.physical_access_negotiated_history = &access_history;
    layer_ctx.ordinary_via_negotiated_history = &via_history;

    struct Contributor {
        int net_id = -1;
        double removable_tof = 0.0;
        double history_exposure = 0.0;
    };
    std::set<int> hbt_topology_settled_nets;
    auto collect_contributors = [&]() {
        std::vector<Contributor> contributors;
        contributors.reserve(net_list.size());
        for (int net_id : net_list) {
            if (net_id < 0 ||
                net_id >= static_cast<int>(nets.size()) ||
                hbt_topology_settled_nets.count(net_id) != 0)
                continue;
            std::vector<std::pair<int, int>> current_pairs;
            ResourceUnionCpu resources;
            if (!serializedRouteResourceUnion(
                    net_id, layer_ctx, current_pairs, resources))
                continue;
            const double relief =
                residualCurrentTofRelief(resources, layer_ctx);
            if (!std::isfinite(relief) || relief <= 1.0e-12)
                continue;
            const Objective priced = evaluateResourceUnion(
                resources, layer_ctx);
            if (!priced.feasible ||
                !std::isfinite(priced.negotiated_history_load) ||
                priced.negotiated_history_load < 0.0)
                continue;
            contributors.push_back(
                {net_id, relief, priced.negotiated_history_load});
        }
        std::sort(
            contributors.begin(), contributors.end(),
            [](const Contributor& lhs, const Contributor& rhs) {
                if (lhs.removable_tof != rhs.removable_tof)
                    return lhs.removable_tof > rhs.removable_tof;
                if (lhs.history_exposure != rhs.history_exposure)
                    return lhs.history_exposure > rhs.history_exposure;
                return lhs.net_id < rhs.net_id;
            });
        return contributors;
    };

    std::map<int, InitialBorrowedHbtSearchStateCpu> hbt_search;
    std::uint64_t environment_revision = 0;
    unsigned long long waves = 0;
    unsigned long long registered = 0;
    unsigned long long visited = 0;
    unsigned long long attempted = 0;
    unsigned long long completed = 0;
    unsigned long long committed = 0;
    unsigned long long strict_tof_commits = 0;
    unsigned long long history_tie_commits = 0;
    unsigned long long hbt_service_slots = 0;
    unsigned long long hbt_services = 0;
    unsigned long long hbt_commits = 0;
    unsigned long long preflight_reject = 0;
    unsigned long long solve_reject = 0;
    unsigned long long working_reject = 0;
    unsigned long long access_evaluated = 0;
    unsigned long long access_invalid = 0;
    unsigned long long access_improving_commits = 0;
    unsigned long long access_regressing_commits = 0;
    unsigned long long access_new_hotspot_commits = 0;
    unsigned long long resource_image_mismatch = 0;
    unsigned long long rollbacks = 0;
    unsigned long long candidate_arcs = 0;
    unsigned long long selected_straight = 0;
    unsigned long long selected_l = 0;
    unsigned long long selected_z = 0;
    unsigned long long selected_three_bend = 0;

    bool stop = false;
    while (!stop && !deadline_reached()) {
        std::vector<Contributor> contributors = collect_contributors();
        if (contributors.empty()) break;
        if (waves == 0)
            stats.rich_epoch_eligible_nets = contributors.size();
        waves++;
        registered += contributors.size();
        unsigned long long wave_commits = 0;
        unsigned long long wave_hbt_service_slots = 0;
        unsigned long long wave_hbt_services = 0;

        for (const Contributor& contributor : contributors) {
            if (deadline_reached()) {
                stats.rich_epoch_deadline_hit = true;
                stop = true;
                break;
            }
            visited++;
            const int net_id = contributor.net_id;
            std::vector<std::pair<int, int>> current_pairs;
            ResourceUnionCpu current_resources;
            if (!serializedRouteResourceUnion(
                    net_id, layer_ctx, current_pairs,
                    current_resources)) {
                preflight_reject++;
                continue;
            }
            if (residualCurrentTofRelief(
                    current_resources, layer_ctx) <= 1.0e-12)
                continue;

            ResourceUnionCpu empty_resources;
            std::vector<std::pair<int, double>>
                current_access_wire_removal;
            std::vector<std::pair<int, double>>
                current_access_via_removal;
            std::map<int, double> current_access_cell_removal;
            if (!buildResourceUnionPhysicalDeltas(
                    current_resources, empty_resources,
                    current_access_wire_removal,
                    current_access_via_removal) ||
                !build_physical_access_cell_deltas_cpu(
                    current_access_wire_removal,
                    current_access_via_removal,
                    current_access_cell_removal)) {
                preflight_reject++;
                continue;
            }

            ResidualContextPatchCpu current_patch;
            ResidualContextSnapshotCpu current_snapshot;
            if (!buildResidualContextPatch(
                    current_resources, layer_ctx, current_patch) ||
                !captureResidualContextSnapshot(
                    current_patch, layer_ctx, current_snapshot) ||
                !preflightResidualContextPatch(
                    current_patch, layer_ctx, -1.0)) {
                preflight_reject++;
                continue;
            }
            applyResidualContextPatchNoFail(
                current_patch, layer_ctx, -1.0);
            PhysicalAccessBackgroundOverlayGuardCpu access_search_overlay(
                layer_ctx, current_access_cell_removal);
            const Objective current_objective =
                evaluateResourceUnion(current_resources, layer_ctx);
            if (!current_objective.feasible) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                solve_reject++;
                rollbacks++;
                continue;
            }

            int assigned_node_count = 0;
            const bool use_assigned_tree =
                stage3_assigned_tree_nodes_available_cpu(
                    nets[net_id], assigned_node_count);
            std::vector<std::pair<int, int>> candidate_pairs;
            std::vector<std::vector<int>> candidate_paths;
            std::vector<net::HBTEdgeCandidate> proposed_hbts;
            WholeNetInitialRouteBuildStatsCpu build_stats;
            attempted++;

            // A complete HBT cursor is much heavier than one ordinary
            // basic/rich solve: its directed pair domain can be quadratic in
            // the legal site pool.  Scheduling one cursor for every ordinary
            // service therefore starves the primary pattern domain.  Admit
            // the k-th HBT slot only after k^2 ordinary services.  This gives
            // unbounded deterministic HBT progress, O(sqrt(N)) expensive
            // services for N ordinary services, and no testcase-specific cap
            // or potential threshold.  The division form avoids k*k overflow.
            const unsigned long long next_hbt_service_ordinal =
                hbt_service_slots + 1;
            const bool schedule_hbt_service =
                next_hbt_service_ordinal != 0 &&
                next_hbt_service_ordinal <=
                    attempted / next_hbt_service_ordinal;
            InitialBorrowedHbtSearchStateCpu* search = nullptr;
            if (schedule_hbt_service) {
                hbt_service_slots++;
                wave_hbt_service_slots++;
                search = &hbt_search[net_id];
                if (!search->observeEnvironmentRevision(
                        environment_revision)) {
                    restoreResidualContextSnapshot(
                        current_snapshot, layer_ctx);
                    solve_reject++;
                    rollbacks++;
                    continue;
                }
            }
            const std::uint64_t services_before =
                search == nullptr ? 0 : search->services;
            const bool built =
                build_whole_net_initial_route_materialization_cpu(
                    nets[net_id], assigned_node_count,
                    use_assigned_tree, true, &layer_ctx, net_id,
                    &hbt_planning_usage_cpu,
                    hbt_planning_used_units,
                    static_cast<double>(three_d_hbt_total),
                    candidate_pairs, candidate_paths,
                    proposed_hbts, build_stats,
                    deadline_reached, search);
            if (search != nullptr &&
                search->services > services_before) {
                wave_hbt_services++;
                hbt_services++;
            }
            auto finish_hbt_service = [&](HbtOutcome outcome) {
                if (search == nullptr || !search->service_leased ||
                    !search->service_exact_complete)
                    return true;
                return search->finishOutstandingService(outcome);
            };
            if (!built || !build_stats.exact_union_objective.feasible) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                rollbacks++;
                if (deadline_reached()) {
                    stats.rich_epoch_deadline_hit = true;
                    stop = true;
                } else {
                    solve_reject++;
                    if (!finish_hbt_service(HbtOutcome::Rejected))
                        stop = true;
                }
                if (stop) break;
                continue;
            }
            completed++;
            candidate_arcs += build_stats.candidate_arcs;
            selected_straight +=
                build_stats.scaffold_selected_straight;
            selected_l += build_stats.scaffold_selected_l;
            selected_z += build_stats.scaffold_selected_z;
            selected_three_bend +=
                build_stats.scaffold_selected_three_bend;

            // An ineligible HBT search returns no replacement payload.  That
            // means "preserve current HBTs", not an implicit 2->0 move.  Once
            // the complete cursor is eligible, an empty payload is the
            // explicit and fully evaluated 2->0 candidate.
            if (!build_stats.borrowed_scaffold_eligible)
                proposed_hbts = nets[net_id].selected_hbt_edges;
            ResidualPreparedRouteCpu prepared;
            if (!prepareResidualRouteCommit(
                    net_id, candidate_pairs, proposed_hbts,
                    hbt_planning_usage_cpu, prepared)) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                preflight_reject++;
                rollbacks++;
                if (!finish_hbt_service(HbtOutcome::Rejected))
                    stop = true;
                if (stop) break;
                continue;
            }
            ResourceUnionCpu candidate_resources;
            if (!materializedRouteResourceUnion(
                    net_id, prepared.pairs, layer_ctx,
                    candidate_resources))
                candidate_resources.feasible = false;
            const Objective candidate_objective =
                evaluateResourceUnion(candidate_resources, layer_ctx);
            stats.rich_epoch_revalidated++;
            const double closure_scale = std::max(
                1.0, std::max(
                    std::fabs(candidate_objective.total_overflow_delta),
                    std::fabs(build_stats.exact_union_objective
                                  .total_overflow_delta)));
            if (!candidate_objective.feasible ||
                std::fabs(
                    candidate_objective.total_overflow_delta -
                    build_stats.exact_union_objective
                        .total_overflow_delta) >
                    1.0e-9 * closure_scale) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                resource_image_mismatch++;
                rollbacks++;
                if (!finish_hbt_service(HbtOutcome::Rejected))
                    stop = true;
                if (stop) break;
                continue;
            }
            std::vector<std::pair<int, double>> access_wire_deltas;
            std::vector<std::pair<int, double>> access_via_deltas;
            const bool access_delta_built =
                buildResourceUnionPhysicalDeltas(
                    current_resources, candidate_resources,
                    access_wire_deltas, access_via_deltas);
            const f3dgr::PhysicalAccessTypedDelta access_delta =
                access_delta_built
                ? evaluate_physical_access_marginal_delta_cpu(
                      access_wire_deltas, access_via_deltas,
                      access_wire_demand, *layer_ctx.capacity_cpu,
                      access_via_demand, fixed_pin_access_pressure)
                : f3dgr::PhysicalAccessTypedDelta{};
            access_evaluated++;
            if (!access_delta.valid) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                access_invalid++;
                resource_image_mismatch++;
                rollbacks++;
                if (!finish_hbt_service(HbtOutcome::Rejected))
                    stop = true;
                if (stop) break;
                continue;
            }
            const int comparison =
                f3dgr::initial_route::compareObjectives(
                    candidate_objective, current_objective,
                    f3dgr::initial_route::ObjectiveOrder::
                        PhysicalTofHistoryAccessBeforeConvexWire);
            const double tof_delta =
                candidate_objective.total_overflow_delta -
                current_objective.total_overflow_delta;
            const double tof_tolerance =
                f3dgr::negotiated_routing::roundoffTolerance(
                    candidate_objective.total_overflow_delta,
                    current_objective.total_overflow_delta);
            if (tof_delta > tof_tolerance) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                working_reject++;
                rollbacks++;
                if (!finish_hbt_service(HbtOutcome::Rejected))
                    stop = true;
                if (stop) break;
                continue;
            }
            const bool access_improves =
                f3dgr::physicalAccessStrictlyImproves(access_delta);
            if (comparison >= 0 && !access_improves) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                working_reject++;
                rollbacks++;
                if (!finish_hbt_service(HbtOutcome::Rejected))
                    stop = true;
                if (stop) break;
                continue;
            }

            ResidualContextPatchCpu candidate_patch;
            if (!buildResidualContextPatch(
                    candidate_resources, layer_ctx, candidate_patch) ||
                !preflightResidualContextPatch(
                    candidate_patch, layer_ctx, 1.0)) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                preflight_reject++;
                rollbacks++;
                if (!finish_hbt_service(HbtOutcome::Rejected))
                    stop = true;
                if (stop) break;
                continue;
            }
            if (!applyPhysicalDeltasToWorkingLedgers(
                    access_wire_deltas, access_via_deltas,
                    access_wire_demand, access_via_demand)) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                resource_image_mismatch++;
                rollbacks++;
                if (!finish_hbt_service(HbtOutcome::Rejected))
                    stop = true;
                if (stop) break;
                continue;
            }
            std::map<int, double> committed_access_cell_deltas;
            if (!build_physical_access_cell_deltas_cpu(
                    access_wire_deltas, access_via_deltas,
                    committed_access_cell_deltas) ||
                !apply_physical_access_cell_deltas_cpu(
                    committed_access_cell_deltas,
                    layer_ctx.physical_access_cell_demand)) {
                std::fprintf(stderr,
                             "[3d-physical-pattern-negotiated] fail_closed=1 reason=typed_access_search_commit_mismatch net=%d\n",
                             net_id);
                std::fflush(stderr);
                std::exit(2);
            }

            const bool hbt_changed =
                proposed_hbts.size() !=
                    nets[net_id].selected_hbt_edges.size() ||
                build_stats.borrowed_scaffold_selected_signature != 0;
            applyResidualContextPatchNoFail(
                candidate_patch, layer_ctx, 1.0);
            commitResidualRouteNoFail(
                net_id, prepared, proposed_hbts,
                hbt_planning_usage_cpu, hbt_planning_used_units);
            const bool accepted_leased_hbt =
                search != nullptr && search->service_leased &&
                search->service_exact_complete &&
                search->leased_candidate_selected;
            if (!finish_hbt_service(
                    accepted_leased_hbt
                        ? HbtOutcome::Accepted
                        : HbtOutcome::Rejected))
                stop = true;
            if (environment_revision ==
                std::numeric_limits<std::uint64_t>::max()) {
                stop = true;
            } else {
                ++environment_revision;
            }
            committed++;
            wave_commits++;
            access_improving_commits += access_improves ? 1 : 0;
            access_regressing_commits +=
                f3dgr::physicalAccessNonRegressing(access_delta) ? 0 : 1;
            access_new_hotspot_commits +=
                access_delta.new_overfull_cells > 0 ? 1 : 0;
            if (tof_delta < -tof_tolerance)
                strict_tof_commits++;
            else
                history_tie_commits++;
            if (hbt_changed) hbt_commits++;
            if (hbt_changed) {
                // This service was built from the frozen Initial assigned
                // skeleton, but its accepted HBT replacement publishes a new
                // whole-net topology.  Do not feed that net back through the
                // now-stale Initial skeleton in a later basic/rich wave.
                // Residual-expanded Pattern and Maze consume the canonical
                // committed route and remain free to change it again.
                hbt_topology_settled_nets.insert(net_id);
            }
            if (stop) break;
        }

        if (!update_history_from_working_congestion()) {
            stop = true;
            break;
        }
        if (LOG) {
            std::printf(
                "    [3d-physical-pattern-negotiated-wave] wave=%llu "
                "contributors=%zu commits=%llu hbt_slots=%llu hbt_services=%llu "
                "history_updates=%llu tof=%.12g deadline_hit=%d\n",
                waves, contributors.size(), wave_commits,
                wave_hbt_service_slots, wave_hbt_services, history_updates,
                residualTotalWireTof(layer_ctx),
                stats.rich_epoch_deadline_hit ? 1 : 0);
            std::fflush(stdout);
        }
        if (wave_commits == 0 && wave_hbt_services == 0) break;
    }

    layer_ctx.negotiated_history = previous_history;
    layer_ctx.physical_access_negotiated_history =
        previous_access_history;
    layer_ctx.ordinary_via_negotiated_history = previous_via_history;
    layer_ctx.physical_access_background_overlay = nullptr;
    layer_ctx.physical_access_search_enabled = false;
    stats.rich_refinement_attempted_nets += attempted;
    stats.rich_refinement_completed_nets += completed;
    stats.rich_epoch_complete_proposals += completed;
    stats.rich_epoch_committed += committed;
    stats.rich_epoch_preflight_reject += preflight_reject;
    stats.rich_epoch_resource_image_mismatch += resource_image_mismatch;
    stats.rich_epoch_rollbacks += rollbacks;
    stats.rich_epoch_registered_tasks = registered;
    stats.rich_epoch_services = attempted;
    stats.rich_epoch_first_services =
        std::min<unsigned long long>(
            attempted, stats.rich_epoch_eligible_nets);
    stats.rich_epoch_completed_tasks = visited;
    stats.rich_epoch_pending_tasks =
        stats.rich_epoch_deadline_hit && registered > visited
            ? registered - visited : 0;
    stats.rich_epoch_work_units = candidate_arcs;
    stats.rich_epoch_working_state = true;
    stats.rich_epoch_accounting_ok = completed <= attempted &&
        committed <= completed && visited <= registered;

    unsigned long long hbt_initialized = 0;
    unsigned long long hbt_scope_less = 0;
    unsigned long long hbt_domains_exhausted = 0;
    unsigned long long hbt_scopes = 0;
    unsigned long long hbt_finite_pairs = 0;
    unsigned long long hbt_acknowledged = 0;
    unsigned long long hbt_pending = 0;
    unsigned long long hbt_capacity_rejects = 0;
    unsigned long long hbt_exact_rejects = 0;
    unsigned long long hbt_accepts = 0;
    for (const auto& entry : hbt_search) {
        const InitialBorrowedHbtSearchStateCpu& search = entry.second;
        if (!search.initialized) continue;
        hbt_initialized++;
        if (search.scopes.empty()) hbt_scope_less++;
        if (search.domain_exhausted) hbt_domains_exhausted++;
        if (search.service_leased) hbt_pending++;
        hbt_acknowledged += search.acknowledged;
        hbt_capacity_rejects += search.capacity_rejects;
        hbt_exact_rejects += search.exact_rejects;
        hbt_accepts += search.accepted;
        hbt_scopes += search.scopes.size();
        for (const auto& scope : search.scopes)
            hbt_finite_pairs += scope.sweep.pairCount();
    }
    if (committed > 0) {
        CHECK_HOST_RUNTIME(hostSynchronize());
        mark_three_d_route_slots_mutated_cpu(
            "physical_pattern_negotiated_basic_rich_hbt");
    }
    const double finish_tof = residualTotalWireTof(layer_ctx);
    const double tof_scale = std::max(
        1.0, std::max(std::fabs(start_tof), std::fabs(finish_tof)));
    if (!std::isfinite(finish_tof) ||
        finish_tof > start_tof + 1.0e-9 * tof_scale ||
        !stats.rich_epoch_accounting_ok) {
        std::fprintf(
            stderr,
            "[3d-physical-pattern-negotiated] fail_closed=1 "
            "reason=%s tof=(before=%.17g,after=%.17g) accounting_ok=%d\n",
            !stats.rich_epoch_accounting_ok
                ? "accounting" : "working_tof_regression",
            start_tof, finish_tof,
            stats.rich_epoch_accounting_ok ? 1 : 0);
        std::fflush(stderr);
        std::exit(2);
    }
    if (LOG) {
        std::printf(
            "    [3d-physical-pattern-negotiated] "
            "policy=tof_first_then_dimensionless_pathfinder_history "
            "waves=%llu registered=%llu visited=%llu attempted=%llu "
            "completed=%llu commits=(total=%llu,strict_tof=%llu,history_tie=%llu,hbt=%llu) "
            "hbt=(schedule=sqrt_ordinary_services,slots=%llu,initialized=%llu,scope_less=%llu,domains_exhausted=%llu,scopes=%llu,finite_pairs=%llu,services=%llu,acks=%llu,pending=%llu,capacity_rejects=%llu,exact_rejects=%llu,accepts=%llu,topology_settled=%zu) "
            "history=(updates=%llu,wire=(resources=%llu,mass=%.12Lg),access=(resources=%llu,mass=%.12Lg),via=(resources=%llu,mass=%.12Lg)) "
            "typed_access=(scope=touched_die_layer_gcell_marginal,hard_gate=0,evaluated=%llu,invalid=%llu,improving_commits=%llu,regressing_commits=%llu,new_hotspot_commits=%llu) "
            "reject=(preflight=%llu,solve=%llu,working=%llu,resource_image=%llu) "
            "rollbacks=%llu candidate_arcs=%llu selected=(straight=%llu,L=%llu,Z=%llu,three_bend=%llu) "
            "tof=(before=%.12g,after=%.12g,drop=%.12g) deadline_hit=%d wall=%.3fs\n",
            waves, registered, visited, attempted, completed,
            committed, strict_tof_commits, history_tie_commits,
            hbt_commits, hbt_service_slots, hbt_initialized, hbt_scope_less,
            hbt_domains_exhausted, hbt_scopes, hbt_finite_pairs,
            hbt_services, hbt_acknowledged, hbt_pending,
            hbt_capacity_rejects, hbt_exact_rejects, hbt_accepts,
            hbt_topology_settled_nets.size(),
            history_updates, wire_history_resources, wire_history_mass,
            access_history_resources, access_history_mass,
            via_history_resources, via_history_mass,
            access_evaluated, access_invalid,
            access_improving_commits, access_regressing_commits,
            access_new_hotspot_commits,
            preflight_reject, solve_reject,
            working_reject, resource_image_mismatch, rollbacks,
            candidate_arcs, selected_straight, selected_l,
            selected_z, selected_three_bend, start_tof, finish_tof,
            start_tof - finish_tof,
            stats.rich_epoch_deadline_hit ? 1 : 0,
            elapsed_time() - start_time);
        std::fflush(stdout);
    }
}

// Retained only as a compatibility implementation for old experiments.  The
// production Physical Pattern flow above already owns complete HBT search.
static inline void run_3d_physical_pattern_hbt_transition_epochs_cpu(
    const vector<int> &net_list,
    RsmtPhysicalLayerDemandContextCpu &layer_ctx,
    vector<float> &hbt_planning_usage_cpu,
    double &hbt_planning_used_units,
    ThreeDMaterializationStatsCpu &stats) {
    using namespace initial_route_detail;
    if (!ENABLE_CONTEST_METAL_SHARING_CONTRACT || !three_d_enabled ||
        (three_d_hbt_resource_phase !=
             static_cast<int>(f3dgr::HbtResourcePhase::Planning) &&
         three_d_hbt_resource_phase !=
             static_cast<int>(f3dgr::HbtResourcePhase::Physical)) ||
        !layer_ctx.ready())
        return;

    const double start_tof = residualTotalWireTof(layer_ctx);
    if (!std::isfinite(start_tof)) return;
    const ResidualPerDieWireSummaryCpu start_per_die =
        residualPerDieWireSummary(layer_ctx);
    if (!start_per_die.valid) return;
    const double hbt_used_before = hbt_planning_used_units;
    stats.residual_tof_before = start_tof;
    stats.residual_tof_before_by_die = start_per_die.tof;
    stats.residual_wire_demand_before_by_die = start_per_die.demand;
    stats.residual_wire_capacity_by_die = start_per_die.capacity;
    bool stop = false;
    std::uint64_t environment_revision = 0;
    std::map<int, InitialBorrowedHbtSearchStateCpu> search_states;
    std::set<int> settled_nets;
    while (!stop) {
        if (route_deadline_reached(
                ROUTE_STAGE3_RESERVE_SEC + ROUTE_FINALIZE_RESERVE_SEC +
                2.0)) {
            stats.residual_deadline_hit = true;
            break;
        }
        struct Contributor {
            int net_id = -1;
            double removable_tof = 0.0;
        };
        std::vector<Contributor> contributors;
        contributors.reserve(net_list.size());
        for (int net_id : net_list) {
            if (net_id < 0 || net_id >= static_cast<int>(nets.size()) ||
                settled_nets.count(net_id) != 0 ||
                contest_presplit_2d_net_cpu(net_id))
                continue;
            std::vector<std::pair<int, int>> current_pairs;
            ResourceUnionCpu current_resources;
            if (!serializedRouteResourceUnion(
                    net_id, layer_ctx, current_pairs, current_resources))
                continue;
            const double relief = residualCurrentTofRelief(
                current_resources, layer_ctx);
            if (relief > 1.0e-12)
                contributors.push_back({net_id, relief});
        }
        std::sort(contributors.begin(), contributors.end(),
                  [](const Contributor& lhs, const Contributor& rhs) {
                      // Exact descending key is a strict weak order.  A
                      // tolerance-based comparator can be non-transitive and
                      // makes std::sort behaviour undefined.
                      if (lhs.removable_tof != rhs.removable_tof)
                          return lhs.removable_tof > rhs.removable_tof;
                      return lhs.net_id < rhs.net_id;
                  });
        stats.residual_epochs++;
        stats.residual_indexed_nets += contributors.size();
        unsigned long long epoch_commits = 0;
        unsigned long long epoch_services = 0;
        for (const Contributor& contributor : contributors) {
            if (route_deadline_reached(
                    ROUTE_STAGE3_RESERVE_SEC +
                    ROUTE_FINALIZE_RESERVE_SEC + 2.0)) {
                stats.residual_deadline_hit = true;
                stop = true;
                break;
            }
            const int net_id = contributor.net_id;
            std::vector<std::pair<int, int>> current_pairs;
            ResourceUnionCpu current_resources;
            if (!serializedRouteResourceUnion(
                    net_id, layer_ctx, current_pairs, current_resources))
                continue;
            if (residualCurrentTofRelief(current_resources, layer_ctx) <=
                1.0e-12)
                continue;

            ResidualContextPatchCpu current_patch;
            ResidualContextSnapshotCpu current_snapshot;
            if (!buildResidualContextPatch(
                    current_resources, layer_ctx, current_patch) ||
                !captureResidualContextSnapshot(
                    current_patch, layer_ctx, current_snapshot) ||
                !preflightResidualContextPatch(
                    current_patch, layer_ctx, -1.0)) {
                stats.residual_preflight_rejects++;
                continue;
            }
            applyResidualContextPatchNoFail(
                current_patch, layer_ctx, -1.0);
            const f3dgr::initial_route::Objective current_objective =
                evaluateResourceUnion(current_resources, layer_ctx);
            if (!current_objective.feasible) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                stats.residual_rollbacks++;
                continue;
            }

            int assigned_node_count = 0;
            const bool use_assigned_tree =
                stage3_assigned_tree_nodes_available_cpu(
                    nets[net_id], assigned_node_count);
            std::vector<std::pair<int, int>> candidate_pairs;
            std::vector<std::vector<int>> candidate_paths;
            std::vector<net::HBTEdgeCandidate> proposed_hbts;
            WholeNetInitialRouteBuildStatsCpu build_stats;
            InitialBorrowedHbtSearchStateCpu& search_state =
                search_states[net_id];
            if (!search_state.observeEnvironmentRevision(
                    environment_revision)) {
                stop = true;
                break;
            }
            const std::uint64_t services_before = search_state.services;
            stats.residual_trials++;
            const bool built =
                build_whole_net_initial_route_materialization_cpu(
                    nets[net_id], assigned_node_count,
                    use_assigned_tree, true, &layer_ctx, net_id,
                    &hbt_planning_usage_cpu, hbt_planning_used_units,
                    static_cast<double>(three_d_hbt_total),
                    candidate_pairs, candidate_paths,
                    proposed_hbts, build_stats,
                    []() {
                        return route_deadline_reached(
                            ROUTE_STAGE3_RESERVE_SEC +
                            ROUTE_FINALIZE_RESERVE_SEC + 2.0);
                    }, &search_state);
            if (search_state.services > services_before)
                epoch_services++;
            stats.residual_target_edges +=
                build_stats.borrowed_scaffold_target_edges;
            stats.residual_candidate_pairs +=
                build_stats.borrowed_scaffold_candidate_pairs;
            stats.residual_valid_topologies +=
                build_stats.borrowed_scaffold_valid_topologies;
            stats.residual_feasible_candidates +=
                build_stats.borrowed_scaffold_feasible_candidates;
            if (!built || !build_stats.exact_union_objective.feasible) {
                if (route_deadline_reached(
                        ROUTE_STAGE3_RESERVE_SEC +
                        ROUTE_FINALIZE_RESERVE_SEC + 2.0)) {
                    stats.residual_deadline_hit = true;
                    stop = true;
                    if (search_state.service_leased)
                        (void)search_state.finishOutstandingService(
                            f3dgr::metal_sharing::
                                CompleteHbtPairEvaluationOutcome::Deadline);
                } else if (search_state.service_leased &&
                           search_state.service_exact_complete) {
                    (void)search_state.finishOutstandingService(
                        f3dgr::metal_sharing::
                            CompleteHbtPairEvaluationOutcome::Rejected);
                }
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                stats.residual_rollbacks++;
                continue;
            }
            auto finish_rejected_pair = [&]() {
                if (!search_state.service_leased ||
                    !search_state.service_exact_complete)
                    return true;
                return search_state.finishOutstandingService(
                    f3dgr::metal_sharing::
                        CompleteHbtPairEvaluationOutcome::Rejected);
            };
            stats.residual_feasible_trials++;
            ResidualPreparedRouteCpu prepared_route;
            if (!prepareResidualRouteCommit(
                    net_id, candidate_pairs, proposed_hbts,
                    hbt_planning_usage_cpu, prepared_route)) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                stats.residual_preflight_rejects++;
                stats.residual_rollbacks++;
                if (!finish_rejected_pair()) stop = true;
                continue;
            }
            ResourceUnionCpu candidate_resources;
            if (!materializedRouteResourceUnion(
                    net_id, prepared_route.pairs, layer_ctx,
                    candidate_resources))
                candidate_resources.feasible = false;
            const f3dgr::initial_route::Objective candidate_objective =
                evaluateResourceUnion(candidate_resources, layer_ctx);
            const double before_marginal =
                current_objective.total_overflow_delta;
            const double after_marginal =
                candidate_objective.total_overflow_delta;
            const double proposal_marginal =
                build_stats.exact_union_objective.total_overflow_delta;
            const double closure_scale = std::max(
                1.0, std::max(std::fabs(after_marginal),
                              std::fabs(proposal_marginal)));
            if (!candidate_objective.feasible ||
                std::fabs(after_marginal - proposal_marginal) >
                    1.0e-9 * closure_scale) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                stats.residual_resource_image_mismatches++;
                stats.residual_rollbacks++;
                if (!finish_rejected_pair()) stop = true;
                continue;
            }
            if (!(after_marginal < before_marginal - 1.0e-12)) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                stats.residual_rollbacks++;
                if (!finish_rejected_pair()) stop = true;
                continue;
            }

            ResidualContextPatchCpu candidate_patch;
            if (!candidate_resources.feasible ||
                !buildResidualContextPatch(
                    candidate_resources, layer_ctx, candidate_patch) ||
                !preflightResidualContextPatch(
                    candidate_patch, layer_ctx, 1.0)) {
                restoreResidualContextSnapshot(
                    current_snapshot, layer_ctx);
                stats.residual_preflight_rejects++;
                stats.residual_rollbacks++;
                if (!finish_rejected_pair()) stop = true;
                continue;
            }

            const bool borrowed = proposed_hbts.size() == 2;
            applyResidualContextPatchNoFail(
                candidate_patch, layer_ctx, 1.0);
            commitResidualRouteNoFail(
                net_id, prepared_route, proposed_hbts,
                hbt_planning_usage_cpu, hbt_planning_used_units);
            const bool committed_leased_pair =
                search_state.service_leased &&
                search_state.service_exact_complete &&
                search_state.leased_candidate_selected;
            if (search_state.service_leased &&
                search_state.service_exact_complete &&
                !search_state.finishOutstandingService(
                    committed_leased_pair
                        ? f3dgr::metal_sharing::
                              CompleteHbtPairEvaluationOutcome::Accepted
                        : f3dgr::metal_sharing::
                              CompleteHbtPairEvaluationOutcome::Rejected)) {
                stop = true;
            }
            if (environment_revision ==
                std::numeric_limits<std::uint64_t>::max()) {
                stop = true;
                break;
            }
            ++environment_revision;
            settled_nets.insert(net_id);
            stats.residual_commits++;
            epoch_commits++;
            if (borrowed) {
                stats.residual_borrowed_hbt_commits++;
                stats.residual_committed_hbts += 2;
            } else {
                stats.residual_native_commits++;
            }
        }
        if (stop) break;
        if (epoch_services == 0 && epoch_commits == 0) break;
    }

    const double final_tof = residualTotalWireTof(layer_ctx);
    const ResidualPerDieWireSummaryCpu final_per_die =
        residualPerDieWireSummary(layer_ctx);
    stats.residual_tof_after = final_tof;
    stats.residual_tof_drop = start_tof - final_tof;
    if (final_per_die.valid) {
        stats.residual_tof_after_by_die = final_per_die.tof;
        stats.residual_wire_demand_after_by_die = final_per_die.demand;
    }
    if (stats.residual_commits > 0) {
        CHECK_HOST_RUNTIME(hostSynchronize());
        mark_three_d_route_slots_mutated_cpu(
            "initial_residual_epoch");
    }
    std::uint64_t complete_scopes = 0;
    std::uint64_t complete_pairs = 0;
    std::uint64_t cursor_services = 0;
    std::uint64_t cursor_acknowledged = 0;
    std::uint64_t cursor_capacity_rejects = 0;
    std::uint64_t cursor_exact_rejects = 0;
    std::uint64_t cursor_accepts = 0;
    std::uint64_t cursor_pending = 0;
    for (const auto& entry : search_states) {
        const InitialBorrowedHbtSearchStateCpu& search = entry.second;
        cursor_services += search.services;
        cursor_acknowledged += search.acknowledged;
        cursor_capacity_rejects += search.capacity_rejects;
        cursor_exact_rejects += search.exact_rejects;
        cursor_accepts += search.accepted;
        if (search.service_leased) cursor_pending++;
        for (const auto& scope : search.scopes) {
            complete_scopes++;
            complete_pairs += scope.sweep.pairCount();
        }
    }
    if (LOG) {
        printf("    [3d-initial-residual-epoch] scope=exact_overflow_contributors acceptance=strict_whole_net_tof proposal_domain=complete_directed_hbt_pair_cursor fairness=one_pair_per_net_per_wave membership=immutable_legal_single_use occupancy_check=post_peek_signed_revalidation transitions=0to2,2to2,2to0 epochs=%llu indexed_nets=%llu trials=%llu feasible_trials=%llu cursor=(scopes=%llu,finite_pairs=%llu,services=%llu,acks=%llu,pending=%llu,capacity_rejects=%llu,exact_rejects=%llu,accepts=%llu) candidates=(target_edges=%llu,pairs=%llu,valid_topologies=%llu,dp_feasible=%llu) commits=(total=%llu,native=%llu,borrowed_hbt=%llu,hbts=%llu) transaction=(rollbacks=%llu,preflight_rejects=%llu,resource_image_mismatches=%llu) tof=(before=%.12g,after=%.12g,drop=%.12g) deadline_hit=%d\n",
               stats.residual_epochs,
               stats.residual_indexed_nets,
               stats.residual_trials,
               stats.residual_feasible_trials,
               static_cast<unsigned long long>(complete_scopes),
               static_cast<unsigned long long>(complete_pairs),
               static_cast<unsigned long long>(cursor_services),
               static_cast<unsigned long long>(cursor_acknowledged),
               static_cast<unsigned long long>(cursor_pending),
               static_cast<unsigned long long>(cursor_capacity_rejects),
               static_cast<unsigned long long>(cursor_exact_rejects),
               static_cast<unsigned long long>(cursor_accepts),
               stats.residual_target_edges,
               stats.residual_candidate_pairs,
               stats.residual_valid_topologies,
               stats.residual_feasible_candidates,
               stats.residual_commits,
               stats.residual_native_commits,
               stats.residual_borrowed_hbt_commits,
               stats.residual_committed_hbts,
               stats.residual_rollbacks,
               stats.residual_preflight_rejects,
               stats.residual_resource_image_mismatches,
               stats.residual_tof_before,
               stats.residual_tof_after,
               stats.residual_tof_drop,
               stats.residual_deadline_hit ? 1 : 0);
        fflush(stdout);
        if (final_per_die.valid &&
            final_per_die.tof.size() == start_per_die.tof.size()) {
            double per_die_tof_before_sum = 0.0;
            double per_die_tof_after_sum = 0.0;
            for (std::size_t die = 0;
                 die < final_per_die.tof.size(); ++die) {
                per_die_tof_before_sum += start_per_die.tof[die];
                per_die_tof_after_sum += final_per_die.tof[die];
                printf("    [3d-initial-residual-per-die] die=%zu capacity=%.12g demand=(before=%.12g,after=%.12g,delta=%.12g) tof=(before=%.12g,after=%.12g,drop=%.12g)\n",
                       die,
                       start_per_die.capacity[die],
                       start_per_die.demand[die],
                       final_per_die.demand[die],
                       final_per_die.demand[die] -
                           start_per_die.demand[die],
                       start_per_die.tof[die],
                       final_per_die.tof[die],
                       start_per_die.tof[die] -
                           final_per_die.tof[die]);
            }
            printf("    [3d-initial-residual-per-die-closure] tof_before_sum=%.12g global_before=%.12g tof_after_sum=%.12g global_after=%.12g hbt=(used_before=%.12g,used_after=%.12g,official_free_limit=%.12g,free_units_before=%.12g,free_units_after=%.12g)\n",
                   per_die_tof_before_sum, start_tof,
                   per_die_tof_after_sum, final_tof,
                   hbt_used_before, hbt_planning_used_units,
                   f3dgr::routingHbtOfficialFreeThresholdUnits(
                       static_cast<double>(three_d_hbt_total)),
                   std::max(0.0,
                            f3dgr::routingHbtOfficialFreeThresholdUnits(
                                static_cast<double>(three_d_hbt_total)) -
                                hbt_used_before),
                   std::max(0.0,
                            f3dgr::routingHbtOfficialFreeThresholdUnits(
                                static_cast<double>(three_d_hbt_total)) -
                                hbt_planning_used_units));
            fflush(stdout);
        }
    }
}

// Consume the validated Initial checkpoint as the basic/rich subdomain of
// 3D Physical Pattern RRR.  The handoff owns the exact Layer Assignment
// resource image, while
// the canonical graph/HBT physical ledger built by the caller is the
// authoritative checkpoint.  HBT closure below proves that both views agree
// before any rich transaction is allowed to publish.
static inline void run_3d_physical_pattern_basic_rich_domain_cpu() {
    PhysicalPatternRichHandoffCpu& handoff =
        pending_physical_pattern_rich_handoff_cpu;
    if (!handoff.ready) {
        if (initial_planar_scaffold_mode_cpu() == "evidence_dag" ||
            initial_route_residual_mode_cpu() == "exact_0to2_tof") {
            std::fprintf(
                stderr,
                "[routing-stage-boundary] fail_closed=1 stage=physical_pattern_basic_rich_domain reason=missing_initial_handoff\n");
            std::fflush(stderr);
            std::exit(2);
        }
        return;
    }
    if (!three_d_physical_demand_authoritative ||
        three_d_hbt_resource_phase !=
            static_cast<int>(f3dgr::HbtResourcePhase::Physical) ||
        three_d_hbt_edge_demand == nullptr) {
        std::fprintf(
            stderr,
            "[routing-stage-boundary] fail_closed=1 stage=physical_pattern_basic_rich_domain reason=initial_checkpoint_not_authoritative physical_demand=%d hbt_phase=%d\n",
            three_d_physical_demand_authoritative ? 1 : 0,
            three_d_hbt_resource_phase);
        std::fflush(stderr);
        std::exit(2);
    }
    unsigned long long hbt_mismatches = 0;
    for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
        const double handoff_usage = idx < static_cast<int>(
                handoff.hbt_working_usage_cpu.size())
            ? static_cast<double>(handoff.hbt_working_usage_cpu[idx])
            : 0.0;
        const double physical_usage =
            static_cast<double>(three_d_hbt_edge_demand[idx]);
        if (!std::isfinite(handoff_usage) ||
            !std::isfinite(physical_usage) ||
            std::fabs(handoff_usage - physical_usage) >
                initial_route_detail::residualRoundoffTolerance(
                    handoff_usage, physical_usage))
            hbt_mismatches++;
    }
    if (hbt_mismatches != 0) {
        std::fprintf(
            stderr,
            "[routing-stage-boundary] fail_closed=1 stage=physical_pattern_basic_rich_domain reason=hbt_handoff_mismatch mismatches=%llu\n",
            hbt_mismatches);
        std::fflush(stderr);
        std::exit(2);
    }

    const double rich_start_time = elapsed_time();
    if (initial_planar_scaffold_mode_cpu() == "evidence_dag") {
        run_3d_physical_pattern_negotiated_basic_rich_and_hbt_epochs_cpu(
            handoff.net_list, handoff.layer_ctx,
            handoff.hbt_working_usage_cpu,
            handoff.hbt_working_used_units, handoff.stats);
    }
    handoff.stats.rich_epoch_wall_sec = elapsed_time() - rich_start_time;
    handoff.stats.rich_epoch_finish_tof =
        initial_route_detail::residualTotalWireTof(handoff.layer_ctx);
    if (LOG) {
        std::printf(
            "    [routing-stage-boundary] completed=physical_pattern_basic_rich_domain next=physical_pattern_residual_expanded_domain tof=(before=%.12g,after=%.12g,drop=%.12g) wall=%.3fs hbt_handoff_mismatches=0\n",
            handoff.stats.compact_handoff_tof,
            handoff.stats.rich_epoch_finish_tof,
            handoff.stats.compact_handoff_tof -
                handoff.stats.rich_epoch_finish_tof,
            handoff.stats.rich_epoch_wall_sec);
        std::fflush(stdout);
    }
    handoff.ready = false;
}

static inline SharedPhysicalCompetitionCpu choose_shared_physical_candidate_cpu(
    int net_id, const net& saved_seed, net& current_metadata,
    vector<MaterializedRoutePairCpu>& current_pairs,
    RsmtPhysicalLayerDemandContextCpu& context,
    const vector<float>& hbt_usage, double hbt_used, double hbt_total,
    const vector<net::HBTEdgeCandidate>& live_before_hbts, int route_capacity,
    ThreeDMaterializationStatsCpu& current_stats,
    const ThreeDMaterializationStatsCpu& before_finalization_stats,
    WholeNetInitialRouteBuildStatsCpu& selected_build_stats) {
    SharedPhysicalCompetitionCpu result;
    const auto& cfg=f3dgr::td::palaTiming();
    const auto& objective_cfg=f3dgr::routing_objective::config();
    auto fail=[&](const char* reason) {result.reason=reason;return result;};
    if (!objective_cfg.enabled || !cfg.physical_endpoint_delta)
        return fail("finite_callback_unavailable");
    if (!saved_seed.grouped_physical_handoff ||
        saved_seed.original_net_id!=current_metadata.original_net_id ||
        saved_seed.pins!=current_metadata.pins ||
        saved_seed.pins_db_encoded!=current_metadata.pins_db_encoded ||
        saved_seed.input_die!=current_metadata.input_die ||
        saved_seed.layer_edge_costs!=current_metadata.layer_edge_costs ||
        saved_seed.pin_access_endpoints.size()!=current_metadata.pin_access_endpoints.size() ||
        !saved_seed.forced_hbt_escape_pairs.empty() ||
        !initial_route_detail::groupPhysicalSourceMatches(
            saved_seed,*saved_seed.grouped_physical_handoff))
        return fail("saved_identity");
    for (std::size_t p=0;p<saved_seed.pin_access_endpoints.size();++p) {
        const auto& a=saved_seed.pin_access_endpoints[p];
        const auto& b=current_metadata.pin_access_endpoints[p];
        if (std::tie(a.pin_db_encoded,a.pin_route_encoded,a.native_db_layer,a.native_route_layer)!=
            std::tie(b.pin_db_encoded,b.pin_route_encoded,b.native_db_layer,b.native_route_layer))
            return fail("saved_pin_access");
    }
    if (!shared_physical_materializable_cpu(net_id,current_metadata,
                                            current_pairs,context,route_capacity))
        return fail("current_materialization");
    net alternate=saved_seed;
    vector<pair<int,int>> ordinary;
    vector<vector<int>> paths;
    WholeNetInitialRouteBuildStatsCpu alternate_build;
    const double solve_start=elapsed_time();
    const auto& graph=*alternate.grouped_physical_handoff;
    const bool complete=solve_frozen_group_physical_graph_cpu(
        graph.nodes,graph.edges,&context,net_id,ordinary,paths,alternate_build,
        [&](const char*,const char* why,auto...) {result.reason=why;return false;});
    result.solve_sec=elapsed_time()-solve_start;
    if (!complete) return result;
    result.solved=true;
    vector<MaterializedRoutePairCpu> raw, candidate;
    raw.reserve(ordinary.size()+alternate.selected_hbt_edges.size());
    for (const auto& pair:ordinary)
        raw.push_back({pair.first,pair.second,false,MaterializedRouteRoleCpu::Ordinary,-1});
    // Fixed HBT edges are deliberately absent from solve()'s ordinary pairs.
    for (auto hbt:alternate.selected_hbt_edges) {
        if (!normalize_hbt_candidate_cpu(hbt)) return fail("saved_hbt_geometry");
        raw.push_back({IDX(hbt.lower_l,hbt.x,hbt.y),
                       IDX(hbt.upper_l,hbt.upper_x,hbt.upper_y),true,
                       MaterializedRouteRoleCpu::HbtEdge,-1});
    }
    auto alternate_stats=before_finalization_stats;
    canonicalize_materialized_route_pairs_cpu(raw,candidate,
        alternate_stats.duplicate_skips,alternate_stats.merged_wire_intervals,
        alternate_stats.merged_via_intervals);
    if (!canonicalize_materialized_physical_tree_preserving_hbt_cpu(
            net_id,candidate,alternate_stats,context,true,&alternate) ||
        !shared_physical_materializable_cpu(net_id,alternate,candidate,
                                            context,route_capacity))
        return fail("saved_finalization");

    // Both images are priced against this same live, not-yet-published net
    // background. Retain the real route id for fixed/sibling via credit.
    auto resource_cost=[&](const net& metadata,
                           const vector<MaterializedRoutePairCpu>& image) {
        vector<vector<int>> ordinary_paths;
        for (const auto& pair:image) if (!pair.hbt_pair)
            ordinary_paths.push_back({pair.p0,pair.p1});
        auto score=initial_route_detail::evaluatePaths(
            ordinary_paths,net_id,context,true);
        score.timing_cost=0.0;
        score.hbt_official_excess_delta=f3dgr::routingHbtOfficialExcessDelta(
            hbt_used,hbt_total,double(metadata.selected_hbt_edges.size())-
                                  double(live_before_hbts.size()));
        return f3dgr::initial_route::objectiveCostUm(score);
    };
    auto hbt_fits=[&](const net& metadata) {
        if (initial_hbt_selection_geometry_equal_cpu(
                live_before_hbts,metadata.selected_hbt_edges)) return true;
        net before=metadata;before.selected_hbt_edges=live_before_hbts;
        std::map<int,double> after;double delta=0;
        return stage_initial_hbt_selection_replacement_cpu(before,
            metadata.selected_hbt_edges,hbt_usage,hbt_used,hbt_total,after,delta);
    };
    if (!hbt_fits(current_metadata) || !hbt_fits(alternate))
        return fail("hbt_capacity");
    const double before_resource=resource_cost(current_metadata,current_pairs);
    const double after_resource=resource_cost(alternate,candidate);
    if (!std::isfinite(before_resource) || !std::isfinite(after_resource))
        return fail("resource_cost");
    vector<pair<int,int>> before_physical,after_physical;
    for (const auto& p:current_pairs) before_physical.emplace_back(p.p0,p.p1);
    for (const auto& p:candidate) after_physical.emplace_back(p.p0,p.p1);
    const double finite_start=elapsed_time();
    const auto finite=cfg.physical_endpoint_delta(
        current_metadata.original_net_id,before_physical,after_physical);
    result.finite_sec=elapsed_time()-finite_start;
    if (!finite.valid()) {result.reason=finite.reason;return result;}
    result.reason="compared";
    result.resource_delta_um=after_resource-before_resource;
    result.timing_delta_ps=finite.loss_delta_ps;
    result.delta_um=result.resource_delta_um+
        objective_cfg.timing_um_per_ps*result.timing_delta_ps;
    if (std::isfinite(result.delta_um) && result.delta_um<0.0) {
        current_metadata=std::move(alternate);
        current_pairs=std::move(candidate);
        current_stats=std::move(alternate_stats);
        selected_build_stats=std::move(alternate_build);
        result.selected=true;
    }
    return result;
}

}  // namespace graph
#endif  // F3DGR_ABSTRACT_ROUTE_PART_8

#if defined(F3DGR_ABSTRACT_ROUTE_PART_9)
// Residual resource math precedes its route adapter at the original boundary.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr {
namespace initial_route_residual_math {

using ResourceId = std::int64_t;
using DieId = std::int32_t;
using ResidualRevision = std::uint64_t;

struct DemandEntry {
    ResourceId resource_id = -1;
    double demand = 0.0;
};

// A complete net image uses max-union semantics: repeated traversal of the
// same physical resource by one net does not consume the resource repeatedly.
class CanonicalDemandImage {
  public:
    using DemandMap = std::map<ResourceId, double>;

    bool valid() const noexcept { return valid_; }
    const DemandMap& demand() const noexcept { return demand_; }

  private:
    bool valid_ = true;
    DemandMap demand_;

    friend CanonicalDemandImage canonicalizeDemandImage(
        const std::vector<DemandEntry>&);
};

inline CanonicalDemandImage canonicalizeDemandImage(
    const std::vector<DemandEntry>& entries) {
    CanonicalDemandImage image;
    for (const DemandEntry& entry : entries) {
        if (entry.resource_id < 0 || !std::isfinite(entry.demand) ||
            entry.demand < 0.0) {
            image.valid_ = false;
            image.demand_.clear();
            return image;
        }
        if (entry.demand == 0.0) continue;
        const auto inserted =
            image.demand_.emplace(entry.resource_id, entry.demand);
        if (!inserted.second)
            inserted.first->second =
                std::max(inserted.first->second, entry.demand);
    }
    return image;
}

struct ResidualEdgeState {
    ResourceId resource_id = -1;
    DieId die_id = -1;
    // Authoritative demand before the net replacement.  It includes the
    // complete old image of the net being considered.
    double demand = 0.0;
    double capacity = 0.0;
};

class CanonicalResidualSnapshot {
  public:
    using StateMap = std::map<ResourceId, ResidualEdgeState>;

    bool valid() const noexcept { return valid_; }
    ResidualRevision revision() const noexcept { return revision_; }
    const StateMap& edges() const noexcept { return *edges_; }

    // Opaque identity is intentionally stronger than a revision number.  A
    // zero-relief certificate may only screen candidates on the exact immutable
    // snapshot from which it was proved.
    const void* identityToken() const noexcept { return edges_.get(); }
    std::shared_ptr<const void> identityHandle() const noexcept {
        return std::static_pointer_cast<const void>(edges_);
    }

  private:
    bool valid_ = false;
    ResidualRevision revision_ = 0;
    std::shared_ptr<const StateMap> edges_ =
        std::make_shared<const StateMap>();

    friend CanonicalResidualSnapshot canonicalizeResidualSnapshot(
        const std::vector<ResidualEdgeState>&, ResidualRevision);
    friend struct OldRemovalReliefCertificate;
};

inline CanonicalResidualSnapshot canonicalizeResidualSnapshot(
    const std::vector<ResidualEdgeState>& entries,
    ResidualRevision revision) {
    CanonicalResidualSnapshot snapshot;
    CanonicalResidualSnapshot::StateMap states;
    for (const ResidualEdgeState& entry : entries) {
        if (entry.resource_id < 0 || entry.die_id < 0 ||
            !std::isfinite(entry.demand) || entry.demand < 0.0 ||
            !std::isfinite(entry.capacity) || entry.capacity < 0.0 ||
            !states.emplace(entry.resource_id, entry).second) {
            return snapshot;
        }
    }
    snapshot.valid_ = true;
    snapshot.revision_ = revision;
    snapshot.edges_ = std::make_shared<const CanonicalResidualSnapshot::StateMap>(
        std::move(states));
    return snapshot;
}

enum class ResidualMathError : unsigned char {
    None = 0,
    InvalidSnapshot,
    InvalidOldImage,
    InvalidAfterImage,
    MissingResource,
    OldDemandNotContained,
    InvalidArithmetic,
    ClosureFailure,
};

struct TofTotals {
    long double demand = 0.0L;
    long double capacity = 0.0L;
    long double total_overflow = 0.0L;
};

struct TofSummary {
    TofTotals global;
    std::map<DieId, TofTotals> per_die;
};

namespace detail {

inline long double overflow(long double demand, long double capacity) {
    return std::max(0.0L, demand - capacity);
}

inline bool finiteNonnegative(long double value) {
    return std::isfinite(value) && value >= 0.0L;
}

inline long double containmentTolerance(double total, double part) {
    const long double scale = std::max(
        1.0L, std::max(std::fabs(static_cast<long double>(total)),
                       std::fabs(static_cast<long double>(part))));
    return 64.0L *
           static_cast<long double>(std::numeric_limits<double>::epsilon()) *
           scale;
}

inline bool subtractContainedDemand(double total, double part,
                                    long double& remainder) {
    const long double exact = static_cast<long double>(total) -
                              static_cast<long double>(part);
    if (exact < -containmentTolerance(total, part)) return false;
    remainder = exact < 0.0L ? 0.0L : exact;
    return true;
}

inline void addToSummary(TofSummary& summary, DieId die,
                         long double demand, long double capacity) {
    const long double tof = overflow(demand, capacity);
    summary.global.demand += demand;
    summary.global.capacity += capacity;
    summary.global.total_overflow += tof;
    TofTotals& die_totals = summary.per_die[die];
    die_totals.demand += demand;
    die_totals.capacity += capacity;
    die_totals.total_overflow += tof;
}

inline bool roundoffEqual(long double lhs, long double rhs) {
    if (!std::isfinite(lhs) || !std::isfinite(rhs)) return false;
    const long double scale =
        std::max(1.0L, std::max(std::fabs(lhs), std::fabs(rhs)));
    return std::fabs(lhs - rhs) <=
           128.0L * std::numeric_limits<long double>::epsilon() * scale;
}

inline double demandAt(const CanonicalDemandImage& image,
                       ResourceId resource_id) {
    const auto found = image.demand().find(resource_id);
    return found == image.demand().end() ? 0.0 : found->second;
}

}  // namespace detail

inline bool summaryClosureValid(const TofSummary& summary) {
    if (!detail::finiteNonnegative(summary.global.demand) ||
        !detail::finiteNonnegative(summary.global.capacity) ||
        !detail::finiteNonnegative(summary.global.total_overflow))
        return false;
    TofTotals sum;
    for (const auto& entry : summary.per_die) {
        const TofTotals& die = entry.second;
        if (entry.first < 0 || !detail::finiteNonnegative(die.demand) ||
            !detail::finiteNonnegative(die.capacity) ||
            !detail::finiteNonnegative(die.total_overflow))
            return false;
        sum.demand += die.demand;
        sum.capacity += die.capacity;
        sum.total_overflow += die.total_overflow;
    }
    return detail::roundoffEqual(sum.demand, summary.global.demand) &&
           detail::roundoffEqual(sum.capacity, summary.global.capacity) &&
           detail::roundoffEqual(sum.total_overflow,
                                 summary.global.total_overflow);
}

struct OldRemovalReliefCertificate {
    ResidualMathError error = ResidualMathError::None;
    ResidualRevision revision = 0;
    // R_n = TOF(D) - TOF(D - r_old).  Because every legal replacement has
    // nonnegative demand, no replacement can improve TOF by more than R_n.
    long double relief = 0.0L;
    TofSummary before;
    TofSummary background;
    std::map<DieId, long double> relief_by_die;

    bool valid() const noexcept {
        return error == ResidualMathError::None;
    }

    bool provesNoStrictTofImprovementFor(
        const CanonicalResidualSnapshot& snapshot) const noexcept {
        return valid() && snapshot.valid() && relief == 0.0L &&
               revision == snapshot.revision() &&
               snapshot_identity_ != nullptr &&
               snapshot_identity_.get() == snapshot.identityToken();
    }

  private:
    std::shared_ptr<const void> snapshot_identity_;

    friend OldRemovalReliefCertificate canonicalOldRemovalRelief(
        const CanonicalResidualSnapshot&, const CanonicalDemandImage&);
};

// The old image must be the complete canonical image of one net.  The result
// is an epoch-scoped proof, not a permanent property of that net.
inline OldRemovalReliefCertificate canonicalOldRemovalRelief(
    const CanonicalResidualSnapshot& snapshot,
    const CanonicalDemandImage& old_image) {
    OldRemovalReliefCertificate result;
    result.revision = snapshot.revision();
    if (!snapshot.valid()) {
        result.error = ResidualMathError::InvalidSnapshot;
        return result;
    }
    if (!old_image.valid()) {
        result.error = ResidualMathError::InvalidOldImage;
        return result;
    }
    for (const auto& demand : old_image.demand()) {
        const auto state = snapshot.edges().find(demand.first);
        if (state == snapshot.edges().end()) {
            result.error = ResidualMathError::MissingResource;
            return result;
        }
        long double unused = 0.0L;
        if (!detail::subtractContainedDemand(
                state->second.demand, demand.second, unused)) {
            result.error = ResidualMathError::OldDemandNotContained;
            return result;
        }
    }

    for (const auto& entry : snapshot.edges()) {
        const ResidualEdgeState& state = entry.second;
        const double old_demand =
            detail::demandAt(old_image, state.resource_id);
        long double background_demand = 0.0L;
        if (!detail::subtractContainedDemand(
                state.demand, old_demand, background_demand)) {
            result.error = ResidualMathError::OldDemandNotContained;
            return result;
        }
        detail::addToSummary(
            result.before, state.die_id,
            static_cast<long double>(state.demand),
            static_cast<long double>(state.capacity));
        detail::addToSummary(
            result.background, state.die_id, background_demand,
            static_cast<long double>(state.capacity));
    }
    if (!summaryClosureValid(result.before) ||
        !summaryClosureValid(result.background)) {
        result.error = ResidualMathError::ClosureFailure;
        return result;
    }
    result.relief = result.before.global.total_overflow -
                    result.background.global.total_overflow;
    if (!std::isfinite(result.relief) || result.relief < 0.0L) {
        result.error = ResidualMathError::InvalidArithmetic;
        return result;
    }
    for (const auto& entry : result.before.per_die) {
        const auto background = result.background.per_die.find(entry.first);
        if (background == result.background.per_die.end()) {
            result.error = ResidualMathError::ClosureFailure;
            return result;
        }
        result.relief_by_die[entry.first] =
            entry.second.total_overflow -
            background->second.total_overflow;
    }
    result.snapshot_identity_ = snapshot.identityHandle();
    return result;
}

struct PerDieReplacementDelta {
    long double demand = 0.0L;
    long double total_overflow = 0.0L;
};

struct ExactReplacementEvaluation {
    ResidualMathError error = ResidualMathError::None;
    OldRemovalReliefCertificate old_removal;
    TofSummary before;
    TofSummary background;
    TofSummary after;
    std::map<DieId, PerDieReplacementDelta> per_die_delta;
    long double wire_demand_delta = 0.0L;
    // after minus before; strictly negative is a strict TOF improvement.
    long double total_overflow_delta = 0.0L;

    bool valid() const noexcept {
        return error == ResidualMathError::None;
    }
    bool strictlyImprovesTof() const noexcept {
        return valid() && total_overflow_delta < 0.0L;
    }
};

inline bool replacementClosureValid(
    const ExactReplacementEvaluation& evaluation) {
    if (!evaluation.valid() || !evaluation.old_removal.valid() ||
        !summaryClosureValid(evaluation.before) ||
        !summaryClosureValid(evaluation.background) ||
        !summaryClosureValid(evaluation.after))
        return false;
    if (!detail::roundoffEqual(
            evaluation.total_overflow_delta,
            evaluation.after.global.total_overflow -
                evaluation.before.global.total_overflow) ||
        !detail::roundoffEqual(
            evaluation.wire_demand_delta,
            evaluation.after.global.demand -
                evaluation.before.global.demand) ||
        !detail::roundoffEqual(
            evaluation.old_removal.relief,
            evaluation.before.global.total_overflow -
                evaluation.background.global.total_overflow))
        return false;

    long double die_demand_delta = 0.0L;
    long double die_tof_delta = 0.0L;
    for (const auto& entry : evaluation.per_die_delta) {
        if (!std::isfinite(entry.second.demand) ||
            !std::isfinite(entry.second.total_overflow))
            return false;
        die_demand_delta += entry.second.demand;
        die_tof_delta += entry.second.total_overflow;
    }
    return detail::roundoffEqual(
               die_demand_delta, evaluation.wire_demand_delta) &&
           detail::roundoffEqual(
               die_tof_delta, evaluation.total_overflow_delta);
}

// Evaluate old and replacement images on one common residual background
// B = D - r_old.  This is deliberately different from comparing two
// independently constructed marginal costs.
inline ExactReplacementEvaluation evaluateExactReplacement(
    const CanonicalResidualSnapshot& snapshot,
    const CanonicalDemandImage& old_image,
    const CanonicalDemandImage& after_image) {
    ExactReplacementEvaluation result;
    result.old_removal = canonicalOldRemovalRelief(snapshot, old_image);
    if (!result.old_removal.valid()) {
        result.error = result.old_removal.error;
        return result;
    }
    if (!after_image.valid()) {
        result.error = ResidualMathError::InvalidAfterImage;
        return result;
    }
    for (const auto& demand : after_image.demand()) {
        if (snapshot.edges().find(demand.first) == snapshot.edges().end()) {
            result.error = ResidualMathError::MissingResource;
            return result;
        }
    }

    result.before = result.old_removal.before;
    result.background = result.old_removal.background;
    for (const auto& entry : snapshot.edges()) {
        const ResidualEdgeState& state = entry.second;
        const double old_demand =
            detail::demandAt(old_image, state.resource_id);
        long double background_demand = 0.0L;
        if (!detail::subtractContainedDemand(
                state.demand, old_demand, background_demand)) {
            result.error = ResidualMathError::OldDemandNotContained;
            return result;
        }
        const long double after_demand =
            background_demand + static_cast<long double>(
                detail::demandAt(after_image, state.resource_id));
        if (!detail::finiteNonnegative(after_demand)) {
            result.error = ResidualMathError::InvalidArithmetic;
            return result;
        }
        detail::addToSummary(
            result.after, state.die_id, after_demand,
            static_cast<long double>(state.capacity));
    }

    result.wire_demand_delta =
        result.after.global.demand - result.before.global.demand;
    result.total_overflow_delta =
        result.after.global.total_overflow -
        result.before.global.total_overflow;
    for (const auto& entry : result.before.per_die) {
        const auto after = result.after.per_die.find(entry.first);
        if (after == result.after.per_die.end()) {
            result.error = ResidualMathError::ClosureFailure;
            return result;
        }
        result.per_die_delta[entry.first] = {
            after->second.demand - entry.second.demand,
            after->second.total_overflow -
                entry.second.total_overflow};
    }
    if (!replacementClosureValid(result))
        result.error = ResidualMathError::ClosureFailure;
    return result;
}

// Exact, epsilon-free lexicographic key.  Canonical summation above and the
// canonical after-image make the ordering independent of candidate insertion
// or worker completion order.  stable_candidate_id closes a complete tie.
struct ResidualCandidateRankingKey {
    bool valid = false;
    long double total_overflow_delta = 0.0L;
    long double wire_demand_delta = 0.0L;
    std::vector<std::pair<ResourceId, double>> canonical_after_image;
    std::uint64_t stable_candidate_id = 0;

    friend bool operator<(const ResidualCandidateRankingKey& lhs,
                          const ResidualCandidateRankingKey& rhs) {
        if (lhs.valid != rhs.valid) return lhs.valid && !rhs.valid;
        if (!lhs.valid)
            return lhs.stable_candidate_id < rhs.stable_candidate_id;
        return std::tie(lhs.total_overflow_delta,
                        lhs.wire_demand_delta,
                        lhs.canonical_after_image,
                        lhs.stable_candidate_id) <
               std::tie(rhs.total_overflow_delta,
                        rhs.wire_demand_delta,
                        rhs.canonical_after_image,
                        rhs.stable_candidate_id);
    }

    friend bool operator==(const ResidualCandidateRankingKey& lhs,
                           const ResidualCandidateRankingKey& rhs) {
        return !(lhs < rhs) && !(rhs < lhs);
    }
};

inline ResidualCandidateRankingKey makeResidualCandidateRankingKey(
    long double total_overflow_delta,
    long double wire_demand_delta,
    const CanonicalDemandImage& after_image,
    std::uint64_t stable_candidate_id) {
    ResidualCandidateRankingKey key;
    key.stable_candidate_id = stable_candidate_id;
    if (!after_image.valid() || !std::isfinite(total_overflow_delta) ||
        !std::isfinite(wire_demand_delta))
        return key;
    key.valid = true;
    key.total_overflow_delta = total_overflow_delta;
    key.wire_demand_delta = wire_demand_delta;
    key.canonical_after_image.assign(
        after_image.demand().begin(), after_image.demand().end());
    return key;
}

inline ResidualCandidateRankingKey makeResidualCandidateRankingKey(
    const ExactReplacementEvaluation& evaluation,
    const CanonicalDemandImage& after_image,
    std::uint64_t stable_candidate_id) {
    if (!evaluation.valid())
        return makeResidualCandidateRankingKey(
            std::numeric_limits<long double>::quiet_NaN(), 0.0L,
            after_image, stable_candidate_id);
    return makeResidualCandidateRankingKey(
        evaluation.total_overflow_delta,
        evaluation.wire_demand_delta,
        after_image, stable_candidate_id);
}

}  // namespace initial_route_residual_math
}  // namespace f3dgr

// ---- moved source boundary: abstract_route/initial_route_residual_math.hpp ----

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <queue>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr {
namespace residual_event_hanan {

enum class Direction : unsigned char { Horizontal = 0, Vertical = 1 };

struct Point {
    int x = 0;
    int y = 0;

    friend bool operator<(const Point& lhs, const Point& rhs) noexcept {
        return std::tie(lhs.x, lhs.y) < std::tie(rhs.x, rhs.y);
    }
    friend bool operator==(const Point& lhs, const Point& rhs) noexcept {
        return lhs.x == rhs.x && lhs.y == rhs.y;
    }
};

struct PlanarUnitKey {
    int die = -1;
    Direction direction = Direction::Horizontal;
    int x = 0;
    int y = 0;

    friend bool operator<(const PlanarUnitKey& lhs,
                          const PlanarUnitKey& rhs) noexcept {
        return std::tie(lhs.die, lhs.direction, lhs.x, lhs.y) <
               std::tie(rhs.die, rhs.direction, rhs.x, rhs.y);
    }
};

struct GridRange {
    int min_x = 0;
    int max_x = -1;
    int min_y = 0;
    int max_y = -1;
};

enum class Failure : unsigned char {
    None = 0,
    InvalidRange,
    MissingTerminal,
    InvalidAnchor,
    InvalidResidualUnit,
    SizeOverflow,
    EmptyGraph,
};

struct BuildInput {
    int die = -1;
    GridRange range;
    std::vector<Point> terminal_points;
    // Every current-tree Steiner, branch, and hard attachment point belongs
    // here.  These are evidence coordinates, not a bounding-box expansion.
    std::vector<Point> current_tree_points;
    // Unit edges for which adding this net after exact rip-up has positive
    // marginal overflow.  The caller owns layer/resource aggregation.
    std::vector<PlanarUnitKey> residual_overflow_units;
};

struct BuildTelemetry {
    std::uint64_t terminal_points = 0;
    std::uint64_t current_tree_points = 0;
    std::uint64_t residual_overflow_units = 0;
    std::uint64_t residual_overflow_components = 0;
    std::uint64_t residual_boundary_points = 0;
    std::uint64_t vertices = 0;
    std::uint64_t undirected_edges = 0;
};

namespace detail {

inline std::pair<Point, Point> endpoints(const PlanarUnitKey& unit) {
    const Point first{unit.x, unit.y};
    const Point second = unit.direction == Direction::Horizontal
                             ? Point{unit.x + 1, unit.y}
                             : Point{unit.x, unit.y + 1};
    return {first, second};
}

inline bool checkedAdd(std::uint64_t lhs,
                       std::uint64_t rhs,
                       std::uint64_t& output) noexcept {
    if (rhs > std::numeric_limits<std::uint64_t>::max() - lhs)
        return false;
    output = lhs + rhs;
    return true;
}

inline bool checkedMultiply(std::uint64_t lhs,
                            std::uint64_t rhs,
                            std::uint64_t& output) noexcept {
    if (lhs != 0 &&
        rhs > std::numeric_limits<std::uint64_t>::max() / lhs)
        return false;
    output = lhs * rhs;
    return true;
}

inline bool pointInRange(const Point& point, const GridRange& range) noexcept {
    return point.x >= range.min_x && point.x <= range.max_x &&
           point.y >= range.min_y && point.y <= range.max_y;
}

inline bool unitInRange(const PlanarUnitKey& unit,
                        int die,
                        const GridRange& range) noexcept {
    if (unit.die != die) return false;
    const auto points = endpoints(unit);
    return pointInRange(points.first, range) &&
           pointInRange(points.second, range);
}

}  // namespace detail

struct Graph {
    bool feasible = false;
    Failure failure = Failure::None;
    int die = -1;
    GridRange range;
    std::vector<int> xs;
    std::vector<int> ys;
    BuildTelemetry telemetry;

    std::size_t vertexCount() const noexcept {
        if (xs.empty() || ys.empty() ||
            xs.size() > std::numeric_limits<std::size_t>::max() / ys.size())
            return 0;
        return xs.size() * ys.size();
    }

    std::size_t vertex(std::size_t xi, std::size_t yi) const noexcept {
        return yi * xs.size() + xi;
    }

    std::pair<std::size_t, std::size_t> indices(
        std::size_t vertex_id) const noexcept {
        if (xs.empty()) return {0, 0};
        return {vertex_id % xs.size(), vertex_id / xs.size()};
    }

    Point point(std::size_t vertex_id) const noexcept {
        const auto index = indices(vertex_id);
        if (index.first >= xs.size() || index.second >= ys.size()) return {};
        return {xs[index.first], ys[index.second]};
    }

    std::optional<std::size_t> vertexAt(int x, int y) const {
        const auto xi = std::lower_bound(xs.begin(), xs.end(), x);
        const auto yi = std::lower_bound(ys.begin(), ys.end(), y);
        if (xi == xs.end() || *xi != x || yi == ys.end() || *yi != y)
            return std::nullopt;
        return vertex(static_cast<std::size_t>(xi - xs.begin()),
                      static_cast<std::size_t>(yi - ys.begin()));
    }

    std::vector<std::size_t> neighbors(std::size_t vertex_id) const {
        std::vector<std::size_t> result;
        if (!feasible || vertex_id >= vertexCount()) return result;
        const auto index = indices(vertex_id);
        if (index.first > 0)
            result.push_back(vertex(index.first - 1, index.second));
        if (index.first + 1 < xs.size())
            result.push_back(vertex(index.first + 1, index.second));
        if (index.second > 0)
            result.push_back(vertex(index.first, index.second - 1));
        if (index.second + 1 < ys.size())
            result.push_back(vertex(index.first, index.second + 1));
        std::sort(result.begin(), result.end());
        return result;
    }
};

// Construct a compressed Hanan graph from structural and congestion events.
// The graph never imports the full resource-grid coordinate arrays.  A
// residual-overflow component contributes only entry/exit, bend, and branch
// boundary points; straight-run interior coordinates and degree-four interior
// points are deliberately absent.  No radius, top-K, or candidate cap is used.
inline Graph buildResidualCongestionEventHananGraph(BuildInput input) {
    Graph result;
    result.die = input.die;
    result.range = input.range;
    if (input.die < 0 || input.range.min_x < 0 || input.range.min_y < 0 ||
        input.range.min_x > input.range.max_x ||
        input.range.min_y > input.range.max_y) {
        result.failure = Failure::InvalidRange;
        return result;
    }
    if (input.terminal_points.empty()) {
        result.failure = Failure::MissingTerminal;
        return result;
    }

    const auto canonicalize_points = [](std::vector<Point>& points) {
        std::sort(points.begin(), points.end());
        points.erase(std::unique(points.begin(), points.end()), points.end());
    };
    canonicalize_points(input.terminal_points);
    canonicalize_points(input.current_tree_points);
    for (const Point& point : input.terminal_points) {
        if (!detail::pointInRange(point, input.range)) {
            result.failure = Failure::InvalidAnchor;
            return result;
        }
    }
    for (const Point& point : input.current_tree_points) {
        if (!detail::pointInRange(point, input.range)) {
            result.failure = Failure::InvalidAnchor;
            return result;
        }
    }

    std::sort(input.residual_overflow_units.begin(),
              input.residual_overflow_units.end());
    input.residual_overflow_units.erase(
        std::unique(input.residual_overflow_units.begin(),
                    input.residual_overflow_units.end(),
                    [](const auto& lhs, const auto& rhs) {
                        return !(lhs < rhs) && !(rhs < lhs);
                    }),
        input.residual_overflow_units.end());
    for (const PlanarUnitKey& unit : input.residual_overflow_units) {
        if (!detail::unitInRange(unit, input.die, input.range)) {
            result.failure = Failure::InvalidResidualUnit;
            return result;
        }
    }

    result.telemetry.terminal_points = input.terminal_points.size();
    result.telemetry.current_tree_points = input.current_tree_points.size();
    result.telemetry.residual_overflow_units =
        input.residual_overflow_units.size();

    std::set<Point> event_points(input.terminal_points.begin(),
                                 input.terminal_points.end());
    event_points.insert(input.current_tree_points.begin(),
                        input.current_tree_points.end());

    // Unit components are connected exactly by shared planar endpoints.
    std::map<Point, std::vector<std::size_t>> incident_units;
    for (std::size_t index = 0;
         index < input.residual_overflow_units.size(); ++index) {
        const auto points = detail::endpoints(
            input.residual_overflow_units[index]);
        incident_units[points.first].push_back(index);
        incident_units[points.second].push_back(index);
    }
    std::vector<unsigned char> visited(input.residual_overflow_units.size(), 0);
    std::uint64_t boundary_count = 0;
    for (std::size_t seed = 0;
         seed < input.residual_overflow_units.size(); ++seed) {
        if (visited[seed] != 0) continue;
        ++result.telemetry.residual_overflow_components;
        std::queue<std::size_t> queue;
        queue.push(seed);
        visited[seed] = 1;
        std::map<Point, std::pair<unsigned, unsigned char>> degree_and_axis;
        while (!queue.empty()) {
            const std::size_t current = queue.front();
            queue.pop();
            const PlanarUnitKey& unit =
                input.residual_overflow_units[current];
            const unsigned char axis = unit.direction == Direction::Horizontal
                                           ? 1u
                                           : 2u;
            const auto points = detail::endpoints(unit);
            for (const Point& point : {points.first, points.second}) {
                auto& evidence = degree_and_axis[point];
                ++evidence.first;
                evidence.second = static_cast<unsigned char>(
                    evidence.second | axis);
                for (std::size_t adjacent : incident_units[point]) {
                    if (visited[adjacent] == 0) {
                        visited[adjacent] = 1;
                        queue.push(adjacent);
                    }
                }
            }
        }

        std::vector<Point> component_boundary;
        for (const auto& entry : degree_and_axis) {
            const unsigned degree = entry.second.first;
            const unsigned char axes = entry.second.second;
            // Degree-one endpoints are entry/exit events; degree-two turns
            // are geometric events; degree-three vertices are boundary/
            // branch events.  Collinear degree-two and degree-four interior
            // points add no new turn freedom and remain compressed away.
            if (degree == 1 || degree == 3 ||
                (degree == 2 && axes == 3u))
                component_boundary.push_back(entry.first);
        }
        if (component_boundary.empty() && !degree_and_axis.empty()) {
            component_boundary.push_back(degree_and_axis.begin()->first);
            const Point last = degree_and_axis.rbegin()->first;
            if (!(last == component_boundary.front()))
                component_boundary.push_back(last);
        }
        canonicalize_points(component_boundary);
        for (const Point& point : component_boundary)
            event_points.insert(point);
        if (!detail::checkedAdd(
                boundary_count,
                static_cast<std::uint64_t>(component_boundary.size()),
                boundary_count)) {
            result.failure = Failure::SizeOverflow;
            return result;
        }
    }
    result.telemetry.residual_boundary_points = boundary_count;

    for (const Point& point : event_points) {
        result.xs.push_back(point.x);
        result.ys.push_back(point.y);
    }
    std::sort(result.xs.begin(), result.xs.end());
    result.xs.erase(std::unique(result.xs.begin(), result.xs.end()),
                    result.xs.end());
    std::sort(result.ys.begin(), result.ys.end());
    result.ys.erase(std::unique(result.ys.begin(), result.ys.end()),
                    result.ys.end());
    if (result.xs.empty() || result.ys.empty()) {
        result.failure = Failure::EmptyGraph;
        return result;
    }

    const std::uint64_t x_count = result.xs.size();
    const std::uint64_t y_count = result.ys.size();
    if (!detail::checkedMultiply(
            x_count, y_count, result.telemetry.vertices)) {
        result.failure = Failure::SizeOverflow;
        return result;
    }
    std::uint64_t horizontal_edges = 0;
    std::uint64_t vertical_edges = 0;
    if (!detail::checkedMultiply(
            x_count > 0 ? x_count - 1 : 0, y_count,
            horizontal_edges) ||
        !detail::checkedMultiply(
            y_count > 0 ? y_count - 1 : 0, x_count,
            vertical_edges) ||
        !detail::checkedAdd(horizontal_edges, vertical_edges,
                            result.telemetry.undirected_edges)) {
        result.failure = Failure::SizeOverflow;
        return result;
    }
    if (result.telemetry.vertices == 0 || result.vertexCount() == 0) {
        result.failure = Failure::EmptyGraph;
        return result;
    }
    result.feasible = true;
    result.failure = Failure::None;
    return result;
}

// Integrate a compressed graph arc on the authoritative unit grid.  No
// endpoint-only approximation is permitted: the visitor observes every unit
// edge in deterministic order and may accumulate residual, history, wire, or
// resource-provenance terms.  Returning false aborts the integration.
template <typename UnitVisitor>
bool visitExactPlanarUnitsBetween(const Graph& graph,
                                  std::size_t first_vertex,
                                  std::size_t second_vertex,
                                  UnitVisitor&& visitor) {
    if (!graph.feasible || first_vertex >= graph.vertexCount() ||
        second_vertex >= graph.vertexCount() ||
        first_vertex == second_vertex)
        return false;
    Point first = graph.point(first_vertex);
    Point second = graph.point(second_vertex);
    if (first.x != second.x && first.y != second.y) return false;
    if (second < first) std::swap(first, second);
    const Direction direction = first.y == second.y
                                    ? Direction::Horizontal
                                    : Direction::Vertical;
    const int begin = direction == Direction::Horizontal ? first.x : first.y;
    const int end = direction == Direction::Horizontal ? second.x : second.y;
    for (int along = begin; along < end; ++along) {
        const PlanarUnitKey unit{
            graph.die, direction,
            direction == Direction::Horizontal ? along : first.x,
            direction == Direction::Horizontal ? first.y : along};
        if (!visitor(unit)) return false;
    }
    return true;
}

}  // namespace residual_event_hanan
}  // namespace f3dgr

namespace graph {

// Residual marginal objective values are immutable comparison data; the
// runtime evaluator remains owned by model.hpp.
struct ResidualMarginalSignatureCpu {
    bool feasible = false;
    long double overflow_increment = 0.0L;
    long double convex_increment = 0.0L;

    friend bool operator==(const ResidualMarginalSignatureCpu& lhs,
                           const ResidualMarginalSignatureCpu& rhs) {
        return lhs.feasible == rhs.feasible &&
            (!lhs.feasible ||
             (lhs.overflow_increment == rhs.overflow_increment &&
              lhs.convex_increment == rhs.convex_increment));
    }
};

}  // namespace graph
#endif  // F3DGR_ABSTRACT_ROUTE_PART_9

#if defined(F3DGR_ABSTRACT_ROUTE_PART_10)
// ---- moved source boundary: abstract_route/graph_3d_pattern_common.hpp ----


#include <cstddef>

namespace f3dgr {
namespace pattern_joint_transaction {

// Pattern routing is allowed to rank a candidate only after topology, layer
// assignment, wire demand, ordinary-via demand and HBT demand describe one
// complete physical after-image.  These are availability/correctness facts;
// none of them is a tunable score or an exchange rate.
enum class Phase : unsigned char {
    CandidateEvaluation = 0,
    PrePublication,
};

enum class Error : unsigned char {
    None = 0,
    InvalidPhase,
    MissingCompletePhysicalGeometry,
    MissingLayerAssignment,
    MissingLogicalTree,
    MissingCanonicalWireImage,
    MissingCanonicalOrdinaryViaImage,
    MissingCanonicalHbtImage,
    MissingSingleCanonicalDifference,
    ContestHbtContractFailure,
    WireAfterImagePreflightFailure,
    OrdinaryViaAfterImagePreflightFailure,
    HbtAfterImagePreflightFailure,
    MissingSemanticIdentity,
    MissingPublicationRebuild,
    PublicationIdentityMismatch,
};

constexpr std::size_t errorCount() noexcept {
    return static_cast<std::size_t>(Error::PublicationIdentityMismatch) + 1;
}

struct Evidence {
    Phase phase = Phase::CandidateEvaluation;
    std::size_t complete_route_pair_count = 0;
    std::size_t logical_node_count = 0;
    std::size_t logical_edge_count = 0;
    bool complete_physical_geometry = false;
    bool layer_assignment_materialized = false;
    bool connected_acyclic_logical_tree = false;
    bool canonical_wire_image_available = false;
    bool canonical_ordinary_via_image_available = false;
    bool canonical_hbt_image_available = false;
    // True only when all three signed resource patches were derived from the
    // same complete-net before/after canonical images.
    bool single_canonical_difference_available = false;
    bool contest_hbt_contract_satisfied = false;
    bool wire_after_image_preflight = false;
    bool ordinary_via_after_image_preflight = false;
    bool hbt_after_image_preflight = false;
    bool semantic_identity_available = false;
    // Required only at the final route publication boundary.
    bool publication_rebuild_performed = false;
    bool publication_identity_matches = false;
};

struct Closure {
    bool closed = false;
    Error error = Error::InvalidPhase;
};

inline Closure close(const Evidence& evidence) noexcept {
    const auto reject = [](Error error) { return Closure{false, error}; };
    if (evidence.phase != Phase::CandidateEvaluation &&
        evidence.phase != Phase::PrePublication)
        return reject(Error::InvalidPhase);
    if (!evidence.complete_physical_geometry ||
        evidence.complete_route_pair_count == 0)
        return reject(Error::MissingCompletePhysicalGeometry);
    if (!evidence.layer_assignment_materialized)
        return reject(Error::MissingLayerAssignment);
    if (!evidence.connected_acyclic_logical_tree ||
        evidence.logical_node_count == 0 ||
        evidence.logical_edge_count + 1 != evidence.logical_node_count)
        return reject(Error::MissingLogicalTree);
    if (!evidence.canonical_wire_image_available)
        return reject(Error::MissingCanonicalWireImage);
    if (!evidence.canonical_ordinary_via_image_available)
        return reject(Error::MissingCanonicalOrdinaryViaImage);
    if (!evidence.canonical_hbt_image_available)
        return reject(Error::MissingCanonicalHbtImage);
    if (!evidence.single_canonical_difference_available)
        return reject(Error::MissingSingleCanonicalDifference);
    if (!evidence.contest_hbt_contract_satisfied)
        return reject(Error::ContestHbtContractFailure);
    if (!evidence.wire_after_image_preflight)
        return reject(Error::WireAfterImagePreflightFailure);
    if (!evidence.ordinary_via_after_image_preflight)
        return reject(Error::OrdinaryViaAfterImagePreflightFailure);
    if (!evidence.hbt_after_image_preflight)
        return reject(Error::HbtAfterImagePreflightFailure);
    if (!evidence.semantic_identity_available)
        return reject(Error::MissingSemanticIdentity);
    if (evidence.phase == Phase::PrePublication) {
        if (!evidence.publication_rebuild_performed)
            return reject(Error::MissingPublicationRebuild);
        if (!evidence.publication_identity_matches)
            return reject(Error::PublicationIdentityMismatch);
    }
    return {true, Error::None};
}

}  // namespace pattern_joint_transaction
}  // namespace f3dgr
#endif  // F3DGR_ABSTRACT_ROUTE_PART_10

#if defined(F3DGR_ABSTRACT_ROUTE_HBT_CANDIDATE_EVALUATION_PART)
// Expanded inside graph after HBT assignment/candidate helpers.
static inline bool abstract_net_has_die_pin_cpu(const net &n, int die) {
    for (const auto &t : n.hybrid_abstract_terminals)
        if (t.die == die && t.is_pin && t.pos2D >= 0)
            return true;
    return false;
}

static inline bool abstract_anchor_for_die_cpu(const net &n,
                                               int die,
                                               int fallback_pos2d,
                                               int &anchor_pos2d) {
    vector<int> terms;
    terms.reserve(n.hybrid_abstract_terminals.size());
    int minx = MAX_X, maxx = -1, miny = canonical_grid_y(), maxy = -1;
    for (const auto &t : n.hybrid_abstract_terminals) {
        if (t.die != die || t.pos2D < 0 || t.is_paired_hbt) continue;
        if (!t.is_pin) continue;
        int x = XY_KEY_x(t.pos2D);
        int y = XY_KEY_y(t.pos2D);
        terms.push_back(t.pos2D);
        minx = min(minx, x);
        maxx = max(maxx, x);
        miny = min(miny, y);
        maxy = max(maxy, y);
    }
    if (terms.empty()) {
        for (const auto &t : n.hybrid_abstract_terminals) {
            if (t.die != die || t.pos2D < 0 || t.is_paired_hbt) continue;
            int x = XY_KEY_x(t.pos2D);
            int y = XY_KEY_y(t.pos2D);
            terms.push_back(t.pos2D);
            minx = min(minx, x);
            maxx = max(maxx, x);
            miny = min(miny, y);
            maxy = max(maxy, y);
        }
    }
    if (terms.empty()) {
        anchor_pos2d = fallback_pos2d;
        return false;
    }
    int cx = (minx + maxx) / 2;
    int cy = (miny + maxy) / 2;
    int fx = fallback_pos2d >= 0 ? XY_KEY_x(fallback_pos2d) : cx;
    int fy = fallback_pos2d >= 0 ? XY_KEY_y(fallback_pos2d) : cy;
    int best = terms.front();
    long long best_score = LLONG_MAX;
    sort(terms.begin(), terms.end());
    terms.erase(unique(terms.begin(), terms.end()), terms.end());
    for (int p : terms) {
        int x = XY_KEY_x(p);
        int y = XY_KEY_y(p);
        long long score =
            3LL * (abs(x - cx) + abs(y - cy)) +
            1LL * (abs(x - fx) + abs(y - fy));
        if (score < best_score || (score == best_score && p < best)) {
            best_score = score;
            best = p;
        }
    }
    anchor_pos2d = best;
    return true;
}

static inline bool better_abstract_hbt_candidate_cpu(
    const AbstractPatternCandidateEval &a,
    const AbstractPatternCandidateEval &b) {
    if (a.routing_decision.accepted != b.routing_decision.accepted)
        return a.routing_decision.accepted;
    if (a.routing_decision.accepted) {
        if (a.routing_decision.ranking_key < b.routing_decision.ranking_key)
            return true;
        if (b.routing_decision.ranking_key < a.routing_decision.ranking_key)
            return false;
        if (a.pattern_kind != b.pattern_kind)
            return a.pattern_kind < b.pattern_kind;
        if (a.cand.lower_l != b.cand.lower_l)
            return a.cand.lower_l < b.cand.lower_l;
        if (a.cand.x != b.cand.x) return a.cand.x < b.cand.x;
        if (a.cand.y != b.cand.y) return a.cand.y < b.cand.y;
        if (a.cand.upper_x != b.cand.upper_x)
            return a.cand.upper_x < b.cand.upper_x;
        return a.cand.upper_y < b.cand.upper_y;
    }
    if (a.valid != b.valid) return a.valid;
    if (fabs(a.score - b.score) > 1e-9) return a.score < b.score;
    if (a.pattern_kind != b.pattern_kind) return a.pattern_kind < b.pattern_kind;
    if (a.cand.lower_l != b.cand.lower_l) return a.cand.lower_l < b.cand.lower_l;
    if (a.cand.x != b.cand.x) return a.cand.x < b.cand.x;
    if (a.cand.y != b.cand.y) return a.cand.y < b.cand.y;
    if (a.cand.upper_x != b.cand.upper_x) return a.cand.upper_x < b.cand.upper_x;
    return a.cand.upper_y < b.cand.upper_y;
}

static inline f3dgr::RoutingCandidateDecision
evaluate_abstract_pattern_routing_decision_cpu(
    const AbstractPatternCandidateEval &candidate,
    const AbstractPatternCandidateEval *baseline,
    f3dgr::CandidateIntent intent,
    bool connectivity_satisfied) {
    f3dgr::RoutingCandidateDelta delta;
    delta.legal = candidate.valid;
    if (intent == f3dgr::CandidateIntent::Improvement) {
        delta.legal = delta.legal && baseline != nullptr && baseline->valid;
        if (baseline != nullptr) {
            delta.max_pressure_delta =
                candidate.congestion_cost - baseline->congestion_cost;
            delta.abstract_route_cost_delta =
                candidate.route_cost - baseline->route_cost;
        }
    } else {
        // A required connection may be objective-neutral, but absolute raw
        // values still produce a deterministic ranking among feasible HBTs.
        delta.max_pressure_delta = candidate.congestion_cost;
        delta.abstract_route_cost_delta = candidate.route_cost;
    }
    delta.hbt_opportunity_delta =
        (baseline != nullptr && baseline->valid)
            ? candidate.hbt_opportunity_cost - baseline->hbt_opportunity_cost
            : candidate.hbt_opportunity_cost;
    // Signed headroom is kept as a ranking/audit number.  When the candidate
    // also carries exact site feasibility, the hard capacity verdict below must
    // come from that typed evidence rather than this scalar proxy.
    delta.local_hbt_potential_delta = candidate.hbt_site_feasibility_known
        ? candidate.hbt_physical_capacity_delta
        : candidate.hbt_capacity_delta;
    if (std::isfinite(candidate.hbt_official_excess_delta))
        delta.hbt_official_excess_delta =
            candidate.hbt_official_excess_delta;

    f3dgr::RoutingCandidateEvidence evidence;
    evidence.touches_target = delta.max_pressure_delta < -1e-9;
    evidence.creates_new_hotspot =
        intent == f3dgr::CandidateIntent::Improvement &&
        delta.max_pressure_delta > 1e-9;
    evidence.creates_worse_max_pressure = evidence.creates_new_hotspot;
    evidence.connectivity_satisfied = connectivity_satisfied;
    evidence.hbt_site_feasibility_known =
        candidate.hbt_site_feasibility_known;
    evidence.hbt_site_feasible = candidate.hbt_site_feasible;

    f3dgr::RoutingCandidatePolicy policy;
    policy.stage = f3dgr::CandidateStage::AbstractPattern;
    policy.intent = intent;
    policy.allow_ace_improvement = false;
    // Abstract Pattern has no physical OF snapshot.  This flag enables the
    // raw route-cost objective; its OF fields remain exactly zero.
    policy.allow_overflow_improvement = true;
    policy.allow_history_improvement = false;
    policy.reject_new_hotspot_for_secondary = true;
    policy.total_overflow_slack = 0.0;
    policy.hbt_resource_slack = 0.0;
    policy.enforce_hbt_resource_slack =
        !candidate.hbt_site_feasibility_known;
    policy.enforce_via_resource_slack = false;
    return f3dgr::evaluateRoutingCandidate(delta, evidence, policy);
}

static inline AbstractPatternCandidateEval evaluate_3d_abstract_hbt_candidate_cpu(
    const net &n,
    net::HBTEdgeCandidate cand,
    int old_site_idx,
    const vector<int> &site_count,
    double current_hbt_units) {
    AbstractPatternCandidateEval out;
    if (!normalize_hbt_candidate_cpu(cand)) return out;
    if (three_d_layer_to_die == nullptr || three_d_hbt_edge_capacity == nullptr)
        return out;
    int lower_die = three_d_layer_to_die[cand.lower_l];
    int upper_die = three_d_layer_to_die[cand.upper_l];
    if (lower_die < 0 || upper_die < 0) return out;
    int site_idx = hbt_candidate_site_idx_cpu(cand);
    if (site_idx < 0 || site_idx >= TOTAL_GRID_SIZE) return out;

    double cap = max(0.0, (double)three_d_hbt_edge_capacity[site_idx]);
    if (cap <= 0.001) return out;
    const double committed = (three_d_hbt_edge_demand != nullptr)
        ? max(0.0, (double)three_d_hbt_edge_demand[site_idx])
        : 0.0;
    const double planned = (site_idx < (int)site_count.size())
        ? (double)site_count[site_idx] : 0.0;
    const double signed_delta =
        site_idx == old_site_idx && planned > 0.0 ? 0.0 : 1.0;
    const auto site_usage = f3dgr::evaluateHbtSignedSiteReplacement(
        f3dgr::makeHbtUsageSnapshot(three_d_hbt_resource_phase),
        planned, committed, signed_delta, cap);
    if (!site_usage.valid_input) return out;

    int lower_anchor = cand.pos2D;
    int upper_anchor = cand.upper_pos2D;
    bool has_lower_anchor =
        abstract_anchor_for_die_cpu(n, lower_die, cand.pos2D, lower_anchor);
    bool has_upper_anchor =
        abstract_anchor_for_die_cpu(n, upper_die, cand.upper_pos2D, upper_anchor);

    int lower_kind = 0;
    int upper_kind = 0;
    double lower_cost = 0.0;
    double upper_cost = 0.0;
    vector<pair<int, int>> lower_path;
    vector<pair<int, int>> upper_path;
    if (has_lower_anchor) {
        lower_cost = three_d_abstract_best_pattern_cost_host(
            lower_die,
            XY_KEY_x(lower_anchor), XY_KEY_y(lower_anchor),
            cand.x, cand.y, 1.0, false, &lower_kind, &lower_path);
    }
    if (has_upper_anchor) {
        upper_cost = three_d_abstract_best_pattern_cost_host(
            upper_die,
            XY_KEY_x(upper_anchor), XY_KEY_y(upper_anchor),
            cand.upper_x, cand.upper_y, 1.0, false, &upper_kind,
            &upper_path);
    }

    int pattern_kind = max(lower_kind, upper_kind);
    double hbt_cost = (double)getHBTEdgeCost(cand.lower_l, cand.x, cand.y, 1.0f);
    double util_after = site_usage.after / cap;
    double overflow_after = max(0.0, site_usage.after - cap);
    double target_after = cap * (double)HBT_SITE_TARGET_UTIL_HIGH;
    double target_penalty =
        site_usage.after > target_after + 1e-9 ? 3000.0 : 0.0;
    double site_pressure =
        40.0 * util_after * util_after +
        1200.0 * overflow_after * overflow_after + target_penalty;
    double pattern_penalty = pattern_kind == 0 ? 0.0 :
        (pattern_kind == 1 ? 4.0 : 9.0);
    double locality_tiebreak = 0.001 * (double)(
        abs(XY_KEY_x(lower_anchor) - cand.x) +
        abs(XY_KEY_y(lower_anchor) - cand.y) +
        abs(XY_KEY_x(upper_anchor) - cand.upper_x) +
        abs(XY_KEY_y(upper_anchor) - cand.upper_y));

    out.valid = true;
    out.cand = cand;
    out.site_idx = site_idx;
    out.pattern_kind = pattern_kind;
    out.intra_cost = lower_cost + upper_cost;
    out.hbt_cost = hbt_cost;
    out.congestion_cost = site_pressure;
    out.route_cost =
        out.intra_cost + hbt_cost + pattern_penalty + locality_tiebreak;
    // Explicit HBT opportunity cost contains only currently measurable
    // physical effects: abstract access/attach wire, base HBT site/access cost,
    // and local HBT-site scarcity pressure.  Timing, DRT risk, and ordinary-via
    // effects remain unavailable here until separately calibrated.
    out.hbt_opportunity_cost =
        out.intra_cost + hbt_cost + site_pressure;
    out.hbt_opportunity_breakdown.access_wire_delta = out.intra_cost + hbt_cost;
    out.hbt_opportunity_breakdown.access_wire_available = true;
    out.hbt_opportunity_breakdown.site_scarcity_delta = site_pressure;
    out.hbt_opportunity_breakdown.site_scarcity_available = true;
    out.hbt_site_feasibility_known = true;
    out.hbt_site_feasible = site_usage.feasible;
    out.hbt_site_overflow_delta =
        max(0.0, site_usage.after - cap) -
        max(0.0, site_usage.before - cap);
    out.hbt_physical_capacity_delta = site_usage.after - cap;
    out.hbt_global_units_delta = site_usage.applied_delta;
    if (old_site_idx >= 0 && old_site_idx != site_idx &&
        old_site_idx < (int)site_count.size() &&
        site_count[old_site_idx] > 0) {
        out.hbt_global_units_delta -= 1.0;
    }
    out.hbt_official_excess_delta =
        f3dgr::routingHbtOfficialExcessDelta(
            max(0.0, current_hbt_units),
            (double)three_d_hbt_total,
            out.hbt_global_units_delta);
    out.hbt_capacity_delta = out.hbt_physical_capacity_delta;
    out.score = out.route_cost + site_pressure;
    // Search hint is an absolute nonnegative candidate-ordering distance.  It
    // is not an after-before replacement delta and must not own commit.
    out.hbt_search_hint = out.score;
    out.cand.abstract_pattern_kind = pattern_kind;
    out.cand.abstract_lower_pattern_kind =
        has_lower_anchor ? lower_kind : -1;
    out.cand.abstract_upper_pattern_kind =
        has_upper_anchor ? upper_kind : -1;
    out.cand.abstract_lower_attach_path = std::move(lower_path);
    out.cand.abstract_upper_attach_path = std::move(upper_path);
    out.cand.abstract_intra_cost = out.intra_cost;
    out.cand.abstract_hbt_cost = hbt_cost;
    out.cand.abstract_congestion_cost = site_pressure;
    out.cand.abstract_hbt_opportunity_cost = out.hbt_opportunity_cost;
    out.cand.abstract_hbt_search_hint = out.hbt_search_hint;
    out.cand.abstract_hbt_access_wire_cost =
        out.hbt_opportunity_breakdown.access_wire_delta;
    out.cand.abstract_hbt_site_scarcity_cost =
        out.hbt_opportunity_breakdown.site_scarcity_delta;
    out.cand.abstract_hbt_ordinary_via_shadow_cost = 0.0;
    out.cand.abstract_hbt_timing_cost = 0.0;
    out.cand.abstract_hbt_drt_proxy_cost = 0.0;
    out.cand.abstract_hbt_access_wire_available = true;
    out.cand.abstract_hbt_site_scarcity_available = true;
    out.cand.abstract_hbt_ordinary_via_shadow_available = false;
    out.cand.abstract_hbt_timing_available = false;
    out.cand.abstract_hbt_drt_proxy_available = false;
    out.cand.cost = out.score;
    return out;
}

static inline bool abstract_single_die_escape_pair_ok_cpu(
    const net &n,
    int edge_idx,
    const net::HBTEdgeCandidate &cand) {
    if (n.hybrid_abstract_active_die_count != 1 ||
        n.selected_hbt_edges.size() < 2 ||
        three_d_layer_to_die == nullptr)
        return true;
    int other_idx = -1;
    for (int i = 0; i < (int)n.selected_hbt_edges.size(); ++i) {
        if (i == edge_idx) continue;
        other_idx = i;
        break;
    }
    if (other_idx < 0) return true;
    auto other = n.selected_hbt_edges[other_idx];
    auto trial = cand;
    if (!normalize_hbt_candidate_cpu(other) ||
        !normalize_hbt_candidate_cpu(trial))
        return false;
    int lower_die = three_d_layer_to_die[trial.lower_l];
    int upper_die = three_d_layer_to_die[trial.upper_l];
    bool lower_has_pin = abstract_net_has_die_pin_cpu(n, lower_die);
    bool upper_has_pin = abstract_net_has_die_pin_cpu(n, upper_die);
    if (lower_has_pin == upper_has_pin) return true;
    bool active_is_lower = lower_has_pin;
    int active_a = active_is_lower ? trial.pos2D : trial.upper_pos2D;
    int active_b = active_is_lower ? other.pos2D : other.upper_pos2D;
    int detour_a = active_is_lower ? trial.upper_pos2D : trial.pos2D;
    int detour_b = active_is_lower ? other.upper_pos2D : other.pos2D;
    int active_span = abs(XY_KEY_x(active_a) - XY_KEY_x(active_b)) +
                      abs(XY_KEY_y(active_a) - XY_KEY_y(active_b));
    int detour_span = abs(XY_KEY_x(detour_a) - XY_KEY_x(detour_b)) +
                      abs(XY_KEY_y(detour_a) - XY_KEY_y(detour_b));
    int min_span = max(8, min(96, max(1, n.hpwl) / 8));
    for (const auto &meta : n.forced_hbt_escape_pairs) {
        bool touches_pair =
            (meta.first_edge == edge_idx && meta.second_edge == other_idx) ||
            (meta.first_edge == other_idx && meta.second_edge == edge_idx);
        if (!touches_pair || meta.hotspot_die < 0 ||
            meta.hotspot_pos2D < 0 || meta.hotspot_axis < 0)
            continue;
        int active_die = active_is_lower ? lower_die : upper_die;
        if (active_die != meta.hotspot_die) return false;
        int hx = XY_KEY_x(meta.hotspot_pos2D);
        int hy = XY_KEY_y(meta.hotspot_pos2D);
        auto interval_contains = [] (int a, int b, int p) {
            if (a > b) swap(a, b);
            return p >= a && p <= b;
        };
        bool brackets_hotspot = meta.hotspot_axis == 0
            ? interval_contains(XY_KEY_x(active_a), XY_KEY_x(active_b), hx)
            : interval_contains(XY_KEY_y(active_a), XY_KEY_y(active_b), hy);
        int perpendicular_gap = meta.hotspot_axis == 0
            ? min(abs(XY_KEY_y(active_a) - hy), abs(XY_KEY_y(active_b) - hy))
            : min(abs(XY_KEY_x(active_a) - hx), abs(XY_KEY_x(active_b) - hx));
        if (!brackets_hotspot || perpendicular_gap > 1) return false;
    }
    return max(active_span, detour_span) >= min_span;
}

static inline void refresh_net_selected_hbt_abstract_stats_cpu(net &n) {
    n.hybrid_abstract_selected_hbt_count = (int)n.selected_hbt_edges.size();
    n.hybrid_abstract_selected_cost = 0.0;
    n.hybrid_abstract_selected_pattern_count = {0, 0, 0};
    for (auto &cand : n.selected_hbt_edges) {
        normalize_hbt_candidate_cpu(cand);
        n.hybrid_abstract_selected_cost += cand.cost;
        if (cand.abstract_pattern_kind >= 0 && cand.abstract_pattern_kind < 3)
            n.hybrid_abstract_selected_pattern_count[cand.abstract_pattern_kind]++;
    }
}

#endif  // F3DGR_ABSTRACT_ROUTE_HBT_CANDIDATE_EVALUATION_PART

#if defined(F3DGR_ABSTRACT_ROUTE_PART_11)
#ifndef F3DGR_ABSTRACT_ROUTE_PART_11_EMITTED
#define F3DGR_ABSTRACT_ROUTE_PART_11_EMITTED

// Initial physical materialization owns conversion from assigned RSMT edges
// to connected route pairs and shared same-die access spans. Whole-net
// handoff and transaction publication remain in their original callers.
static inline bool build_rsmt_edge_physical_pairs_cpu(
    int seed_l,
    int u2d,
    int v2d,
    vector<pair<int, int>> &pairs,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx = nullptr,
    RsmtPhysicalPathModeCpu path_mode =
        RsmtPhysicalPathModeCpu::ReliefFallback,
    bool commit_layer_context = true,
    vector<int> *physical_path_out = nullptr,
    const RsmtInitialMaterializationCandidateTraceContextCpu *trace_ctx =
        nullptr) {
    pairs.clear();
    if (physical_path_out != nullptr) physical_path_out->clear();
    vector<int> path;
    if (!choose_congestion_aware_rsmt_path_cpu(
            seed_l, u2d, v2d, path, layer_ctx, path_mode,
            nullptr, nullptr, trace_ctx))
        return false;
    pairs.reserve(path.size());
    for (int i = 0; i + 1 < (int)path.size(); ++i) {
        if (path[i] == path[i + 1]) continue;
        if (!route_pair_geometry_legal_cpu(path[i], path[i + 1]))
            return false;
        pairs.push_back({path[i], path[i + 1]});
    }
    if (physical_path_out != nullptr) *physical_path_out = path;
    if (commit_layer_context && layer_ctx != nullptr)
        layer_ctx->add_path(path, 1.0);
    return !pairs.empty();
}

// Defined in initial_route_materializer.hpp after graph_3d_shared.hpp has
// supplied the physical-grid helpers used by the production adapter.
static inline bool build_whole_net_initial_route_materialization_cpu(
    const net &n,
    int assigned_node_count,
    bool use_assigned_tree,
    bool allow_borrowed_scaffold_search,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    int net_id,
    const vector<float> *hbt_planning_usage_cpu,
    double hbt_planning_used_units,
    double hbt_total_capacity_units,
    vector<pair<int, int>> &pairs,
    vector<vector<int>> &selected_paths,
    vector<net::HBTEdgeCandidate> &selected_scaffold_hbts,
    WholeNetInitialRouteBuildStatsCpu &build_stats,
    f3dgr::initial_route::CancellationCallback should_cancel = {},
    initial_route_detail::InitialBorrowedHbtSearchStateCpu
        *borrowed_search_state = nullptr);

// Production Initial uses the domain-specific entry point directly for its
// first phase: every eligible net must publish Compact before any EvidenceDag
// work is allowed to observe the authoritative R0 ledger.
static inline bool build_whole_net_initial_route_materialization_for_domain_cpu(
    const net &n,
    int assigned_node_count,
    bool use_assigned_tree,
    bool allow_borrowed_scaffold_search,
    RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    int net_id,
    const vector<float> *hbt_planning_usage_cpu,
    double hbt_planning_used_units,
    double hbt_total_capacity_units,
    vector<pair<int, int>> &pairs,
    vector<vector<int>> &selected_paths,
    vector<net::HBTEdgeCandidate> &selected_scaffold_hbts,
    WholeNetInitialRouteBuildStatsCpu &build_stats,
    InitialPlanarScaffoldDomainCpu scaffold_domain,
    f3dgr::initial_route::CancellationCallback should_cancel = {},
    initial_route_detail::InitialBorrowedHbtSearchStateCpu
        *borrowed_search_state = nullptr,
    InitialHbtRouteAlternativeCpu* initial_hbt_alternative = nullptr);

static inline bool build_whole_net_initial_wire_forecast_cpu(
    const net &n,
    int assigned_node_count,
    bool use_assigned_tree,
    const RsmtPhysicalLayerDemandContextCpu *layer_ctx,
    int net_id,
    f3dgr::initial_route_forecast::SparseForecast &forecast,
    WholeNetInitialRouteForecastBuildStatsCpu &build_stats);

static inline string initial_route_materializer_mode_cpu() {
    const char *raw = std::getenv("MYGR_INITIAL_ROUTE_MATERIALIZER");
    if (raw == nullptr || string(raw) == "whole_net_dp") return "whole_net_dp";
    fprintf(stderr, "[3d-initial-route-profile] expected whole_net_dp, got %s\n", raw);
    exit(2);
}

static inline string initial_route_forecast_mode_cpu() {
    const char *raw = std::getenv("MYGR_INITIAL_ROUTE_FORECAST");
    // Frozen Layer Assignment consumes the Stage-2 unit-step tree directly.
    // The old RSMT-derived forecast remains available only for explicit
    // non-frozen diagnostic experiments.
    if (raw == nullptr) return "disabled";
    const string mode(raw);
    if (mode == "disabled" ||
        mode == "planar_fractional_canonical_union") {
        return mode;
    }
    fprintf(stderr,
            "[3d-initial-route-profile] fail_closed=1 reason=invalid_forecast value=%s\n",
            raw);
    fflush(stderr);
    exit(2);
}

static inline string initial_planar_scaffold_mode_cpu() {
    const char *raw = std::getenv("MYGR_INITIAL_PLANAR_SCAFFOLDS");
    if (raw == nullptr) return "compact";
    const string mode(raw);
    if (mode == "compact" || mode == "evidence_dag") return mode;
    fprintf(stderr, "[3d-initial-route-profile] expected compact or evidence_dag, got %s\n", raw);
    exit(2);
}

static inline string initial_route_residual_mode_cpu() {
    const char *raw = std::getenv("MYGR_INITIAL_ROUTE_RESIDUAL");
    if (raw == nullptr) return "disabled";
    const string mode(raw);
    if (mode == "disabled" || mode == "exact_0to2_tof") return mode;
    fprintf(stderr,
            "[3d-initial-route-profile] fail_closed=1 reason=invalid_residual value=%s\n",
            raw);
    fflush(stderr);
    exit(2);
}

static inline unsigned long long
initial_route_materialization_order_hash_cpu(int net_id) {
    unsigned long long value =
        (unsigned long long)(unsigned int)net_id +
        0x9e3779b97f4a7c15ULL;
    value ^= value >> 30;
    value *= 0xbf58476d1ce4e5b9ULL;
    value ^= value >> 27;
    value *= 0x94d049bb133111ebULL;
    value ^= value >> 31;
    return value;
}

static inline string apply_initial_route_materialization_order_cpu(
    vector<int> &net_list) {
    const char *env = std::getenv("MYGR_INITIAL_ROUTE_NET_ORDER");
    const string requested = env != nullptr ? string(env) : string("original");
    string applied = requested;
    if (requested == "original") {
        // Preserve caller order.
    } else if (requested == "reverse") {
        reverse(net_list.begin(), net_list.end());
    } else if (requested == "decorrelated") {
        stable_sort(net_list.begin(), net_list.end(), [] (int lhs, int rhs) {
            const unsigned long long left =
                initial_route_materialization_order_hash_cpu(lhs);
            const unsigned long long right =
                initial_route_materialization_order_hash_cpu(rhs);
            if (left != right) return left < right;
            return lhs < rhs;
        });
    } else if (requested == "hpwl_asc" || requested == "hpwl_desc") {
        // Pin-box half perimeter (GCells); ties keep net id order.
        vector<long long> hpwl(NET_NUM, 0);
        for (int id : net_list) {
            if (id < 0 || id >= NET_NUM) continue;
            int x0 = INT_MAX, y0 = INT_MAX, x1 = INT_MIN, y1 = INT_MIN;
            for (int pin : nets[id].pins) {
                if (pin < 0 || pin >= TOTAL_GRID_SIZE) continue;
                const GridCoord c = IDX_decode(pin);
                x0 = min(x0, c.x); y0 = min(y0, c.y);
                x1 = max(x1, c.x); y1 = max(y1, c.y);
            }
            hpwl[id] = x0 <= x1 ? (long long)(x1 - x0) + (y1 - y0) : 0;
        }
        const bool ascending = requested == "hpwl_asc";
        stable_sort(net_list.begin(), net_list.end(), [&] (int lhs, int rhs) {
            const long long l = lhs >= 0 && lhs < NET_NUM ? hpwl[lhs] : 0;
            const long long r = rhs >= 0 && rhs < NET_NUM ? hpwl[rhs] : 0;
            return ascending ? l < r : l > r;
        });
    } else {
        applied = "invalid";
    }
    return applied;
}

static inline bool stage3_assigned_tree_nodes_available_cpu(
    const net &n,
    int &node_count) {
    node_count = 0;
    if (!n.skeleton_dp_feasible || n.rsmt.empty()) return false;
    node_count = (int)n.rsmt.size() - 1;
    if (node_count <= 0 || (int)n.rsmt.back().size() != node_count)
        return false;
    for (int u = 0; u < node_count; ++u) {
        int enc = n.rsmt.back()[u];
        if (enc < 0 || enc >= TOTAL_GRID_SIZE) return false;
        GridCoord gc = IDX_decode(enc);
        if (!IDX_in_bounds(gc.l, gc.x, gc.y)) return false;
    }
    return true;
}

static inline void rebuild_three_d_report_counters_from_nets_cpu() {
    three_d_layer_assignment_net_count = 0;
    three_d_layer_assignment_feasible_count = 0;
    three_d_layer_assignment_fallback_count = 0;
    three_d_layer_assignment_assigned_nodes = 0;
    three_d_layer_assignment_paired_hbt_nodes = 0;
    three_d_layer_assignment_bottom_nodes = 0;
    three_d_layer_assignment_top_nodes = 0;
    three_d_die_local_assignment_net_count = 0;
    three_d_die_local_assignment_feasible_count = 0;
    three_d_die_local_assignment_fallback_count = 0;
    three_d_die_local_assignment_components = 0;
    three_d_die_local_assignment_boundary_stitches = 0;
    three_d_die_local_problem_net_count = 0;
    three_d_die_local_problem_bottom_terminals = 0;
    three_d_die_local_problem_top_terminals = 0;
    three_d_die_local_problem_bottom_hbt_boundaries = 0;
    three_d_die_local_problem_top_hbt_boundaries = 0;
    three_d_die_local_problem_bottom_edges = 0;
    three_d_die_local_problem_top_edges = 0;

    if (!three_d_enabled || NET_NUM <= 0) return;
    int net_limit = min(NET_NUM, (int)nets.size());
    for (int net_id = 0; net_id < net_limit; ++net_id) {
        const auto &n = nets[net_id];
        if (!n.skeleton_nodes.empty() ||
            !n.skeleton_dp_assigned_layer.empty()) {
            three_d_layer_assignment_net_count++;
            if (n.skeleton_dp_feasible)
                three_d_layer_assignment_feasible_count++;
            else
                three_d_layer_assignment_fallback_count++;
            if (n.skeleton_dp_feasible) {
                for (int node_id = 0;
                     node_id < (int)n.skeleton_nodes.size();
                     ++node_id) {
                    if (node_id >= (int)n.skeleton_dp_assigned_layer.size())
                        continue;
                    int assigned_l = n.skeleton_dp_assigned_layer[node_id];
                    if (assigned_l < 0 || assigned_l >= L) continue;
                    three_d_layer_assignment_assigned_nodes++;
                    if (n.skeleton_nodes[node_id].is_paired_hbt)
                        three_d_layer_assignment_paired_hbt_nodes++;
                    int die = (three_d_layer_to_die != nullptr)
                            ? three_d_layer_to_die[assigned_l] : -1;
                    if (die == 0) three_d_layer_assignment_bottom_nodes++;
                    else if (die > 0) three_d_layer_assignment_top_nodes++;
                }
            }
        }

        if (n.die_local_problems.empty()) continue;
        three_d_die_local_assignment_net_count++;
        if (n.skeleton_dp_feasible)
            three_d_die_local_assignment_feasible_count++;
        else
            three_d_die_local_assignment_fallback_count++;
        three_d_die_local_assignment_components +=
            (unsigned long long)n.die_local_problems.size();
        three_d_die_local_assignment_boundary_stitches +=
            (unsigned long long)n.selected_hbt_edges.size();
        three_d_die_local_problem_net_count++;
        for (const auto &problem : n.die_local_problems) {
            unsigned long long terminals =
                (unsigned long long)problem.terminal_pos2d.size();
            unsigned long long hbts =
                (unsigned long long)problem.hbt_boundary_pos2d.size();
            unsigned long long edges =
                (unsigned long long)problem.rsmt_edges.size();
            if (problem.die == 0) {
                three_d_die_local_problem_bottom_terminals += terminals;
                three_d_die_local_problem_bottom_hbt_boundaries += hbts;
                three_d_die_local_problem_bottom_edges += edges;
            } else if (problem.die > 0) {
                three_d_die_local_problem_top_terminals += terminals;
                three_d_die_local_problem_top_hbt_boundaries += hbts;
                three_d_die_local_problem_top_edges += edges;
            }
        }
    }
}

template <typename DeadlineReachedFn>
static inline P1RouteSegmentIndexCpu build_route_segment_index_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    DeadlineReachedFn deadline_reached,
    size_t reserve_hint = 320000,
    const char *reason = "route_segment_index") {
    P1RouteSegmentIndexCpu index;
    if (NET_NUM <= 0 || max_state.gcell_capacity.empty())
        return index;
    const CanonicalRouteGraphCpu &graph =
        ensure_canonical_route_graph_current_cpu(reason);
    index.gcell_y = max_state.gcell_y > 0 ? max_state.gcell_y
                                          : max(1, canonical_grid_y());
    int gcell_count = (int)max_state.gcell_capacity.size();
    if (gcell_count <= 0) return index;
    index.gcell_to_segments.assign(gcell_count, {});
    index.segments.reserve(min(reserve_hint, graph.reroutable_edge_ids.size()));
    auto count_source_kind = [&] (CanonicalRouteGraphEdgeKindCpu kind) {
        switch (kind) {
        case CanonicalRouteGraphEdgeKindCpu::Wire:
            index.source_wire_segments++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::Via:
            index.source_via_segments++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::Hbt:
            index.source_hbt_segments++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::PinAccessStub:
            index.source_pin_stub_segments++;
            break;
        }
    };
    int visited = 0;
    for (int edge_id : graph.reroutable_edge_ids) {
        if ((visited++ & 4095) == 0 && deadline_reached()) {
            index.deadline_hit = true;
            break;
        }
        if (edge_id < 0 || edge_id >= (int)graph.edges.size())
            continue;
        const auto &edge = graph.edges[edge_id];
        if (!edge.active || !edge.demand_bearing ||
            edge.l < 0 || (edge.x0 == edge.x1 && edge.y0 == edge.y1) ||
            (edge.x0 != edge.x1 && edge.y0 != edge.y1))
            continue;
        count_source_kind(edge.kind);
        if (!canonical_route_graph_edge_reroutable_by_rrr_cpu(edge)) {
            index.source_non_reroutable_segments++;
            continue;
        }
        int seg_id = (int)index.segments.size();
        index.segments.push_back({edge.net_id, edge.slot, edge.edge_id,
                                  edge.p0, edge.p1, edge.l, edge.x0,
                                  edge.y0, edge.x1, edge.y1,
                                  edge.demand_factor});
        for (int gidx : edge.gcell_indices) {
            if (gidx < 0 || gidx >= (int)index.gcell_to_segments.size())
                continue;
            auto &bucket = index.gcell_to_segments[gidx];
            if (bucket.empty() || bucket.back() != seg_id)
                bucket.push_back(seg_id);
        }
    }
    return index;
}

template <typename DeadlineReachedFn>
static inline P1RouteSegmentIndexCpu build_p1_route_segment_index_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    DeadlineReachedFn deadline_reached,
    size_t reserve_hint = 320000) {
    if (!P1_MAX_GCELL_PRIORITY_MODE) return P1RouteSegmentIndexCpu();
    return build_route_segment_index_cpu(
        max_state, deadline_reached, reserve_hint, "p1_index_full");
}

template <typename DeadlineReachedFn>
static inline P1RouteSegmentIndexCpu build_p1_route_segment_index_for_nets_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    const vector<int> &candidate_nets,
    DeadlineReachedFn deadline_reached,
    size_t reserve_hint = 320000) {
    P1RouteSegmentIndexCpu index;
    if (!P1_MAX_GCELL_PRIORITY_MODE || NET_NUM <= 0 ||
        max_state.gcell_capacity.empty() || candidate_nets.empty())
        return index;
    const CanonicalRouteGraphCpu &graph =
        ensure_canonical_route_graph_current_cpu("p1_index_nets");
    index.gcell_y = max_state.gcell_y > 0 ? max_state.gcell_y
                                          : max(1, canonical_grid_y());
    int gcell_count = (int)max_state.gcell_capacity.size();
    if (gcell_count <= 0) return index;
    index.gcell_to_segments.assign(gcell_count, {});
    index.segments.reserve(reserve_hint);
    vector<unsigned char> candidate_net_allowed(max(0, NET_NUM), 0);
    auto count_source_kind = [&] (CanonicalRouteGraphEdgeKindCpu kind) {
        switch (kind) {
        case CanonicalRouteGraphEdgeKindCpu::Wire:
            index.source_wire_segments++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::Via:
            index.source_via_segments++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::Hbt:
            index.source_hbt_segments++;
            break;
        case CanonicalRouteGraphEdgeKindCpu::PinAccessStub:
            index.source_pin_stub_segments++;
            break;
        }
    };
    for (int net_id : candidate_nets) {
        if (net_id < 0 || net_id >= NET_NUM || net_id >= (int)nets.size())
            continue;
        candidate_net_allowed[net_id] = 1;
    }
    int visited = 0;
    for (int edge_id : graph.reroutable_edge_ids) {
        if ((visited++ & 4095) == 0 && deadline_reached()) {
            index.deadline_hit = true;
            break;
        }
        if (edge_id < 0 || edge_id >= (int)graph.edges.size())
            continue;
        const auto &edge = graph.edges[edge_id];
        if (edge.net_id < 0 ||
            edge.net_id >= (int)candidate_net_allowed.size() ||
            !candidate_net_allowed[edge.net_id])
            continue;
        if (!edge.active || !edge.demand_bearing ||
            edge.l < 0 || (edge.x0 == edge.x1 && edge.y0 == edge.y1) ||
            (edge.x0 != edge.x1 && edge.y0 != edge.y1))
            continue;
        count_source_kind(edge.kind);
        if (!canonical_route_graph_edge_reroutable_by_rrr_cpu(edge)) {
            index.source_non_reroutable_segments++;
            continue;
        }
        int seg_id = (int)index.segments.size();
        index.segments.push_back({edge.net_id, edge.slot, edge.edge_id,
                                  edge.p0, edge.p1, edge.l, edge.x0,
                                  edge.y0, edge.x1, edge.y1,
                                  edge.demand_factor});
        for (int gidx : edge.gcell_indices) {
            if (gidx < 0 ||
                gidx >= (int)index.gcell_to_segments.size())
                continue;
            auto &bucket = index.gcell_to_segments[gidx];
            if (bucket.empty() || bucket.back() != seg_id)
                bucket.push_back(seg_id);
        }
    }
    return index;
}

inline bool P1DifficultNetFilterCpu::allows_net(int net_id) const {
    if (!active) return true;
    return net_id >= 0 && net_id < (int)net_allowed.size() &&
           net_allowed[net_id] != 0;
}

inline bool P1DifficultNetFilterCpu::segment_touches(
    int l, int x0, int y0, int x1, int y1) const {
    if (!active) return true;
    if (l < 0 || l >= L || (x0 != x1 && y0 != y1)) return false;
    if (!IDX_in_bounds(l, x0, y0) || !IDX_in_bounds(l, x1, y1))
        return false;
    int gy = gcell_y > 0 ? gcell_y : max(1, canonical_grid_y());
    auto coord_marked = [&] (int x, int y) {
        if (x < 0 || x >= MAX_X || y < 0 || y >= gy) return false;
        int gidx = x * gy + y;
        return gidx >= 0 && gidx < (int)gcell_mark.size() &&
               gcell_mark[gidx] != 0;
    };
    if (x0 != x1) {
        int lo = min(x0, x1), hi = max(x0, x1);
        for (int x = lo; x < hi; ++x)
            if (coord_marked(x, y0)) return true;
    } else {
        int lo = min(y0, y1), hi = max(y0, y1);
        for (int y = lo; y < hi; ++y)
            if (coord_marked(x0, y)) return true;
    }
    return false;
}

static inline void sort_filter_segments_by_violation_score_cpu(
    P1DifficultNetFilterCpu &filter) {
    if (filter.allowed_segments.empty() ||
        filter.allowed_segments.size() != filter.allowed_segment_gcells.size())
        return;
    const bool exact_segment_scores =
        filter.allowed_segment_scores.size() ==
        filter.allowed_segments.size();
    vector<int> order(filter.allowed_segments.size());
    for (int i = 0; i < (int)order.size(); ++i) order[i] = i;
    stable_sort(order.begin(), order.end(), [&] (int a, int b) {
        int ga = filter.allowed_segment_gcells[a];
        int gb = filter.allowed_segment_gcells[b];
        double sa = exact_segment_scores
            ? (double)filter.allowed_segment_scores[a]
            : (ga >= 0 && ga < (int)filter.gcell_score.size()
                   ? (double)filter.gcell_score[ga] : 0.0);
        double sb = exact_segment_scores
            ? (double)filter.allowed_segment_scores[b]
            : (gb >= 0 && gb < (int)filter.gcell_score.size()
                   ? (double)filter.gcell_score[gb] : 0.0);
        if (fabs(sa - sb) > 1.0e-12) return sa > sb;
        if (ga != gb) return ga < gb;
        return filter.allowed_segments[a] < filter.allowed_segments[b];
    });
    vector<int> sorted_segments;
    vector<int> sorted_gcells;
    vector<float> sorted_scores;
    sorted_segments.reserve(filter.allowed_segments.size());
    sorted_gcells.reserve(filter.allowed_segment_gcells.size());
    if (exact_segment_scores)
        sorted_scores.reserve(filter.allowed_segment_scores.size());
    for (int pos : order) {
        sorted_segments.push_back(filter.allowed_segments[pos]);
        sorted_gcells.push_back(filter.allowed_segment_gcells[pos]);
        if (exact_segment_scores)
            sorted_scores.push_back(filter.allowed_segment_scores[pos]);
    }
    filter.allowed_segments.swap(sorted_segments);
    filter.allowed_segment_gcells.swap(sorted_gcells);
    if (exact_segment_scores)
        filter.allowed_segment_scores.swap(sorted_scores);
}

static inline void populate_p1_filter_from_route_segment_index_cpu(
    P1DifficultNetFilterCpu &filter,
    const P1RouteSegmentIndexCpu &index) {
    if (filter.gcell_mark.empty() || index.segments.empty() ||
        index.gcell_to_segments.empty() || NET_NUM <= 0)
        return;
    filter.active = true;
    vector<unsigned char> segment_seen(index.segments.size(), 0);
    for (int gidx = 0; gidx < (int)filter.gcell_mark.size(); ++gidx) {
        if (filter.gcell_mark[gidx] == 0 ||
            gidx >= (int)index.gcell_to_segments.size())
            continue;
        for (int seg_id : index.gcell_to_segments[gidx]) {
            if (seg_id < 0 || seg_id >= (int)index.segments.size() ||
                segment_seen[seg_id])
                continue;
            segment_seen[seg_id] = 1;
            filter.scanned_segments++;
            const auto &seg = index.segments[seg_id];
            if (!filter.segment_touches(seg.l, seg.x0, seg.y0,
                                        seg.x1, seg.y1))
                continue;
            filter.marked_segments++;
            filter.allowed_segments.push_back(seg_id);
            filter.allowed_segment_gcells.push_back(gidx);
            if (seg.net_id >= 0 && seg.net_id < NET_NUM &&
                filter.net_allowed[seg.net_id] == 0) {
                filter.net_allowed[seg.net_id] = 1;
                filter.allowed_nets.push_back(seg.net_id);
                filter.marked_nets++;
            }
        }
    }
    if (filter.marked_nets <= 0) filter.active = false;
}

static inline void official_edge_terms_cpu(
    int idx,
    double dem,
    const vector<float> &capacity_cpu,
    double &linear_excess,
    double &zero_capacity_excess,
    double &overfull_demand,
    double &overfull_capacity);

template <typename DeadlineReachedFn>
static inline P1DifficultNetFilterCpu build_total_overflow_difficult_net_filter_cpu(
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu,
    const MaxGcellCongestionSnapshot &max_state,
    const P1RouteSegmentIndexCpu &index,
    int top_gcell_limit,
    int expand_gcell_radius,
    DeadlineReachedFn deadline_reached) {
    P1DifficultNetFilterCpu filter;
    if (NET_NUM <= 0 || demand_cpu.empty() || capacity_cpu.empty() ||
        max_state.gcell_capacity.empty() || index.segments.empty() ||
        index.gcell_to_segments.empty())
        return filter;

    filter.gcell_y = max_state.gcell_y > 0
        ? max_state.gcell_y
        : (index.gcell_y > 0 ? index.gcell_y : max(1, canonical_grid_y()));
    int gcell_count = (int)max_state.gcell_capacity.size();
    if (gcell_count <= 0 || filter.gcell_y <= 0) return filter;
    filter.gcell_mark.assign(gcell_count, 0);
    filter.gcell_score.assign(gcell_count, 0.0f);
    filter.net_allowed.assign(NET_NUM, 0);

    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    int n = min((int)demand_cpu.size(), (int)capacity_cpu.size());
    vector<float> edge_overflow(n, 0.0f);
    // Serial edge TOF scan — kept deterministic.  The dirty-flag
    // optimisation already skips this in most micro-rounds.
    for (int idx = 0; idx < n; ++idx) {
        if ((idx & 4095) == 0 && deadline_reached()) {
            filter.deadline_hit = true;
            break;
        }
        if (!cache.routable[idx]) continue;
        double linear = 0.0;
        double zero = 0.0;
        double overfull_demand = 0.0;
        double overfull_capacity = 0.0;
        official_edge_terms_cpu(idx, (double)demand_cpu[idx], capacity_cpu,
                                linear, zero, overfull_demand,
                                overfull_capacity);
        double tof = linear + zero;
        if (tof <= 1.0e-12) continue;
        edge_overflow[idx] = (float)tof;
        filter.overfull_edge_count++;
        filter.total_overflow += tof;
        filter.positive_capacity_total_overflow += linear;
        filter.zero_capacity_overflow += zero;
        int gidx = gcell_idx_for_route_edge_cpu(idx, cache, filter.gcell_y);
        if (gidx < 0 || gidx >= gcell_count) continue;
        filter.gcell_score[gidx] =
            (float)min(1.0e30, (double)filter.gcell_score[gidx] + tof);
    }
    if (filter.overfull_edge_count <= 0 || filter.total_overflow <= 1.0e-12)
        return filter;

    struct OverflowGcellEntry {
        int gidx = -1;
        double score = 0.0;
    };
    vector<OverflowGcellEntry> entries;
    entries.reserve(gcell_count);
    for (int gidx = 0; gidx < gcell_count; ++gidx) {
        double score = (double)filter.gcell_score[gidx];
        if (score <= 1.0e-12) continue;
        entries.push_back({gidx, score});
    }
    if (entries.empty()) return filter;
    sort(entries.begin(), entries.end(),
         [] (const OverflowGcellEntry &a, const OverflowGcellEntry &b) {
             if (fabs(a.score - b.score) > 1.0e-12) return a.score > b.score;
             return a.gidx < b.gidx;
         });

    const int gcell_x = max(1, (int)filter.gcell_mark.size() / filter.gcell_y);
    const int expand = max(0, expand_gcell_radius);
    auto mark_gcell_region = [&] (int gidx, double score) {
        if (gidx < 0 || gidx >= (int)filter.gcell_mark.size()) return;
        int cx = gidx / filter.gcell_y;
        int cy = gidx % filter.gcell_y;
        if (cx < 0 || cx >= gcell_x || cy < 0 || cy >= filter.gcell_y)
            return;
        int x0 = max(0, cx - expand);
        int x1 = min(gcell_x - 1, cx + expand);
        int y0 = max(0, cy - expand);
        int y1 = min(filter.gcell_y - 1, cy + expand);
        for (int x = x0; x <= x1; ++x) {
            for (int y = y0; y <= y1; ++y) {
                int marked_idx = x * filter.gcell_y + y;
                if (marked_idx < 0 ||
                    marked_idx >= (int)filter.gcell_mark.size())
                    continue;
                if (filter.gcell_mark[marked_idx] == 0) {
                    filter.gcell_mark[marked_idx] = 1;
                    filter.marked_gcells++;
                }
                filter.gcell_score[marked_idx] =
                    (float)max((double)filter.gcell_score[marked_idx], score);
            }
        }
    };

    int keep = (int)entries.size();
    if (top_gcell_limit > 0) keep = min(keep, top_gcell_limit);
    for (int i = 0; i < keep; ++i)
        mark_gcell_region(entries[i].gidx, entries[i].score);
    if (filter.marked_gcells <= 0) return filter;

    // Compute the marked violation mass from the actual layer/direction edge
    // IDs.  Summing the aggregate GCell score would double-count expanded
    // regions and, more importantly, cannot identify which routed segment
    // owns the violated physical edge.
    for (int idx = 0; idx < n; ++idx) {
        double tof = (double)edge_overflow[idx];
        if (tof <= 1.0e-12) continue;
        int gidx = gcell_idx_for_route_edge_cpu(idx, cache, filter.gcell_y);
        if (gidx < 0 || gidx >= (int)filter.gcell_mark.size() ||
            filter.gcell_mark[gidx] == 0)
            continue;
        filter.marked_overfull_edges++;
        filter.marked_total_overflow += tof;
    }

    // Build the violation worklist by exact physical-edge overlap.  The old
    // implementation went through gcell_to_segments, which aliases all layers
    // and both routing directions at (x,y).  On bp_fe that admitted about 68%
    // Serial segment scan — kept deterministic.
    filter.active = true;
    for (int seg_id = 0; seg_id < (int)index.segments.size(); ++seg_id) {
        if ((seg_id & 4095) == 0 && deadline_reached()) {
            filter.deadline_hit = true;
            break;
        }
        filter.scanned_segments++;
        const auto &seg = index.segments[seg_id];
        if (seg.net_id < 0 || seg.net_id >= NET_NUM || seg.l < 0 ||
            !IDX_in_bounds(seg.l, seg.x0, seg.y0) ||
            !IDX_in_bounds(seg.l, seg.x1, seg.y1) ||
            (seg.x0 != seg.x1 && seg.y0 != seg.y1))
            continue;

        double segment_exact_tof = 0.0;
        double best_edge_tof = -1.0;
        int best_gidx = -1;
        auto accumulate_edge = [&] (int idx) {
            if (idx < 0 || idx >= n) return;
            double tof_before = (double)edge_overflow[idx];
            if (tof_before <= 1.0e-12) return;
            int gidx = gcell_idx_for_route_edge_cpu(
                idx, cache, filter.gcell_y);
            if (gidx < 0 || gidx >= (int)filter.gcell_mark.size() ||
                filter.gcell_mark[gidx] == 0)
                return;
            double after_linear = 0.0;
            double after_zero = 0.0;
            double after_overfull_demand = 0.0;
            double after_overfull_capacity = 0.0;
            official_edge_terms_cpu(
                idx,
                max(0.0, (double)demand_cpu[idx] -
                             (double)seg.demand_factor),
                capacity_cpu, after_linear, after_zero,
                after_overfull_demand, after_overfull_capacity);
            double marginal_relief = max(
                0.0, tof_before - after_linear - after_zero);
            if (marginal_relief <= 1.0e-12) return;
            segment_exact_tof += marginal_relief;
            if (marginal_relief > best_edge_tof + 1.0e-12 ||
                (fabs(marginal_relief - best_edge_tof) <= 1.0e-12 &&
                 (best_gidx < 0 || gidx < best_gidx))) {
                best_edge_tof = marginal_relief;
                best_gidx = gidx;
            }
        };
        if (seg.x0 != seg.x1) {
            int lo = min(seg.x0, seg.x1);
            int hi = max(seg.x0, seg.x1);
            for (int x = lo; x < hi; ++x)
                accumulate_edge(IDX(seg.l, x, seg.y0));
        } else if (seg.y0 != seg.y1) {
            int lo = min(seg.y0, seg.y1);
            int hi = max(seg.y0, seg.y1);
            for (int y = lo; y < hi; ++y)
                accumulate_edge(IDX(seg.l, seg.x0, y));
        }
        if (segment_exact_tof <= 1.0e-12 || best_gidx < 0)
            continue;

        filter.marked_segments++;
        filter.allowed_segments.push_back(seg_id);
        filter.allowed_segment_gcells.push_back(best_gidx);
        filter.allowed_segment_scores.push_back(
            (float)min(1.0e30, segment_exact_tof));
        if (filter.net_allowed[seg.net_id] == 0) {
            filter.net_allowed[seg.net_id] = 1;
            filter.allowed_nets.push_back(seg.net_id);
            filter.marked_nets++;
        }
    }
    sort_filter_segments_by_violation_score_cpu(filter);
    if (filter.marked_nets <= 0) filter.active = false;
    return filter;
}

static inline P1DifficultNetFilterCpu build_total_overflow_difficult_net_filter_cpu(
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu,
    const MaxGcellCongestionSnapshot &max_state,
    const P1RouteSegmentIndexCpu &index,
    int top_gcell_limit = -1,
    int expand_gcell_radius = 0) {
    return build_total_overflow_difficult_net_filter_cpu(
        demand_cpu, capacity_cpu, max_state, index, top_gcell_limit,
        expand_gcell_radius, [] () { return false; });
}

template <typename DeadlineReachedFn>
static inline void populate_p1_filter_from_rsmt_edges_cpu(
    P1DifficultNetFilterCpu &filter,
    DeadlineReachedFn deadline_reached) {
    if (filter.gcell_mark.empty() || NET_NUM <= 0 || L <= 0)
        return;
    filter.active = true;
    if ((int)filter.net_allowed.size() != NET_NUM)
        filter.net_allowed.assign(NET_NUM, 0);
    vector<pair<int, int>> pairs;
    auto rsmt_deadline_reached = [&] () {
        if (!deadline_reached()) return false;
        filter.deadline_hit = true;
        return true;
    };
    int scan_checks = 0;
    for (int net_id = 0; net_id < NET_NUM && net_id < (int)nets.size();
         ++net_id) {
        if ((scan_checks++ & 4095) == 0 && rsmt_deadline_reached())
            break;
        const auto &n = nets[net_id];
        bool net_hit = false;
        bool stop_net_scan = false;
        auto scan_physical_pairs = [&] () {
            filter.scanned_segments += (int)pairs.size();
            for (const auto &p : pairs) {
                GridCoord a = IDX_decode(p.first);
                GridCoord b = IDX_decode(p.second);
                if (a.l != b.l) continue;
                if (filter.segment_touches(a.l, a.x, a.y, b.x, b.y)) {
                    filter.marked_segments++;
                    net_hit = true;
                    break;
                }
            }
        };
        int assigned_node_count = 0;
        bool used_assigned_tree =
            stage3_assigned_tree_nodes_available_cpu(n, assigned_node_count);
        if (used_assigned_tree) {
            for (int u = 0; u < assigned_node_count && !net_hit; ++u) {
                if ((scan_checks++ & 4095) == 0 &&
                    rsmt_deadline_reached()) {
                    stop_net_scan = true;
                    break;
                }
                int enc_u = n.rsmt.back()[u];
                GridCoord gu = IDX_decode(enc_u);
                for (int v : n.rsmt[u]) {
                    if ((scan_checks++ & 4095) == 0 &&
                        rsmt_deadline_reached()) {
                        stop_net_scan = true;
                        break;
                    }
                    if (v <= u || v < 0 || v >= assigned_node_count)
                        continue;
                    int enc_v = n.rsmt.back()[v];
                    GridCoord gv = IDX_decode(enc_v);
                    if (gu.l != gv.l) continue;
                    if (!build_rsmt_edge_physical_pairs_cpu(
                            gu.l, XY_KEY(gu.x, gu.y),
                            XY_KEY(gv.x, gv.y), pairs))
                        continue;
                    scan_physical_pairs();
                    if (net_hit) break;
                }
                if (stop_net_scan) break;
            }
        }
        if (stop_net_scan) break;
        if (!used_assigned_tree) {
            for (int l = 0; l < (int)n.layer_rsmt_edges.size() && !net_hit; ++l) {
                if ((scan_checks++ & 4095) == 0 &&
                    rsmt_deadline_reached()) {
                    stop_net_scan = true;
                    break;
                }
                if (l < 0 || l >= L) continue;
                for (const auto &edge : n.layer_rsmt_edges[l]) {
                    if ((scan_checks++ & 4095) == 0 &&
                        rsmt_deadline_reached()) {
                        stop_net_scan = true;
                        break;
                    }
                    if (!build_rsmt_edge_physical_pairs_cpu(l, edge.u2d, edge.v2d,
                                                            pairs))
                        continue;
                    scan_physical_pairs();
                    if (net_hit) break;
                }
                if (stop_net_scan) break;
            }
        }
        if (stop_net_scan) break;
        if (net_hit && filter.net_allowed[net_id] == 0) {
            filter.net_allowed[net_id] = 1;
            filter.allowed_nets.push_back(net_id);
            filter.marked_nets++;
        }
    }
    if (filter.marked_nets <= 0 && !filter.deadline_hit) filter.active = false;
}

static inline void populate_p1_filter_from_rsmt_edges_cpu(
    P1DifficultNetFilterCpu &filter) {
    populate_p1_filter_from_rsmt_edges_cpu(filter, [] () { return false; });
}

static inline P1DifficultNetFilterCpu
rebuild_p1_filter_with_existing_hotspot_marks_index_only_cpu(
    const P1DifficultNetFilterCpu &hotspot_marks,
    const P1RouteSegmentIndexCpu &index) {
    P1DifficultNetFilterCpu filter;
    if (!P1_MAX_GCELL_PRIORITY_MODE || NET_NUM <= 0 ||
        hotspot_marks.gcell_mark.empty())
        return filter;

    filter.gcell_y = hotspot_marks.gcell_y > 0
        ? hotspot_marks.gcell_y
        : (index.gcell_y > 0 ? index.gcell_y : max(1, canonical_grid_y()));
    filter.gcell_mark = hotspot_marks.gcell_mark;
    filter.marked_gcells = 0;
    for (unsigned char mark : filter.gcell_mark)
        if (mark != 0) filter.marked_gcells++;
    if (filter.marked_gcells <= 0) return filter;

    filter.active = true;
    filter.net_allowed.assign(NET_NUM, 0);
    populate_p1_filter_from_route_segment_index_cpu(filter, index);
    if (filter.marked_nets <= 0) filter.active = false;
    return filter;
}

template <typename DeadlineReachedFn>
static inline P1DifficultNetFilterCpu
rebuild_p1_filter_with_existing_hotspot_marks_cpu(
    const P1DifficultNetFilterCpu &hotspot_marks,
    const P1RouteSegmentIndexCpu &index,
    DeadlineReachedFn deadline_reached) {
    P1DifficultNetFilterCpu filter;
    if (!P1_MAX_GCELL_PRIORITY_MODE || NET_NUM <= 0 ||
        hotspot_marks.gcell_mark.empty())
        return filter;

    filter.gcell_y = hotspot_marks.gcell_y > 0
        ? hotspot_marks.gcell_y
        : (index.gcell_y > 0 ? index.gcell_y : max(1, canonical_grid_y()));
    filter.gcell_mark = hotspot_marks.gcell_mark;
    filter.marked_gcells = 0;
    for (unsigned char mark : filter.gcell_mark)
        if (mark != 0) filter.marked_gcells++;
    if (filter.marked_gcells <= 0) return filter;

    filter.active = true;
    filter.net_allowed.assign(NET_NUM, 0);
    populate_p1_filter_from_route_segment_index_cpu(filter, index);
    populate_p1_filter_from_rsmt_edges_cpu(filter, deadline_reached);
    if (filter.marked_nets <= 0 && !filter.deadline_hit) filter.active = false;
    return filter;
}

static inline P1DifficultNetFilterCpu
rebuild_p1_filter_with_existing_hotspot_marks_cpu(
    const P1DifficultNetFilterCpu &hotspot_marks,
    const P1RouteSegmentIndexCpu &index) {
    return rebuild_p1_filter_with_existing_hotspot_marks_cpu(
        hotspot_marks, index, [] () { return false; });
}

static inline void audit_three_d_route_state_alignment_cpu(
    const char *phase) {
    if (!three_d_enabled || NET_NUM <= 0 || routes == nullptr)
        return;
    int skeleton_nets = 0;
    int route_slot_nets = 0;
    int missing_route_slot_nets = 0;
    int paired_hbt_scope_nets = 0;
    int ordinary_scope_nets = 0;
    int ordinary_missing_route_slot_nets = 0;
    unsigned long long estimated_rsmt_edges = 0;
    unsigned long long materialized_route_pairs = 0;

    int net_limit = min(NET_NUM, (int)nets.size());
    for (int net_id = 0; net_id < net_limit; ++net_id) {
        const auto &n = nets[net_id];
        bool has_skeleton = false;
        int assigned_node_count = 0;
        if (stage3_assigned_tree_nodes_available_cpu(n, assigned_node_count)) {
            for (int u = 0; u < assigned_node_count; ++u) {
                for (int v : n.rsmt[u]) {
                    if (v <= u || v < 0 || v >= assigned_node_count)
                        continue;
                    has_skeleton = true;
                    estimated_rsmt_edges++;
                }
            }
        } else {
            for (const auto &layer_edges : n.layer_rsmt_edges) {
                if (!layer_edges.empty()) has_skeleton = true;
                estimated_rsmt_edges +=
                    (unsigned long long)layer_edges.size();
            }
        }
        bool paired_scope = !n.selected_hbt_edges.empty() ||
                           !n.forced_hbt_escape_pairs.empty() ||
                           !n.rsmt_via_endpoints_encoded.empty();
        if (!has_skeleton && !paired_scope) continue;
        skeleton_nets++;
        if (paired_scope) paired_hbt_scope_nets++;
        else ordinary_scope_nets++;

        int pin_begin = pin_cnt_sum_cpu[net_id];
        int pin_end = pin_cnt_sum_cpu[net_id + 1];
        int pin_cnt = pin_end - pin_begin;
        int hi = 0;
        if (pin_cnt > 0) {
            int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
            hi = clamp_route_head_cpu(net_routes, pin_cnt);
        }
        bool has_route_slots = hi > 1;
        if (has_route_slots) {
            route_slot_nets++;
            materialized_route_pairs +=
                (unsigned long long)((hi - 1) / 2);
        } else {
            missing_route_slot_nets++;
            if (!paired_scope) ordinary_missing_route_slot_nets++;
        }
    }
    if (LOG) {
        printf("    [3d-route-state-audit] phase=%s skeleton_nets=%d route_slot_nets=%d missing_route_slot_nets=%d ordinary_missing=%d paired_scope=%d ordinary_scope=%d estimated_rsmt_edges=%llu materialized_route_pairs=%llu physical_authoritative=%d\n",
               phase != nullptr ? phase : "unknown",
               skeleton_nets, route_slot_nets, missing_route_slot_nets,
               ordinary_missing_route_slot_nets, paired_hbt_scope_nets,
               ordinary_scope_nets, estimated_rsmt_edges,
               materialized_route_pairs,
               three_d_physical_demand_authoritative ? 1 : 0);
        fflush(stdout);
    }
}

static inline ThreeDInitialRouteSlotWorkingSetCpu
estimate_initial_route_slot_working_set_cpu() {
    ThreeDInitialRouteSlotWorkingSetCpu result;
    if (!three_d_enabled || NET_NUM <= 0)
        return result;

    int net_limit = min(NET_NUM, (int)nets.size());
    for (int net_id = 0; net_id < net_limit; ++net_id) {
        const auto &n = nets[net_id];
        bool has_skeleton = false;
        int assigned_node_count = 0;
        if (stage3_assigned_tree_nodes_available_cpu(n, assigned_node_count)) {
            for (int u = 0; u < assigned_node_count; ++u) {
                for (int v : n.rsmt[u]) {
                    if (v <= u || v < 0 || v >= assigned_node_count)
                        continue;
                    has_skeleton = true;
                    result.estimated_rsmt_edges++;
                }
            }
        } else {
            for (const auto &layer_edges : n.layer_rsmt_edges) {
                if (!layer_edges.empty()) has_skeleton = true;
                result.estimated_rsmt_edges +=
                    (unsigned long long)layer_edges.size();
            }
        }

        bool paired_scope = !n.selected_hbt_edges.empty() ||
                           !n.forced_hbt_escape_pairs.empty() ||
                           !n.rsmt_via_endpoints_encoded.empty();
        if (!has_skeleton && !paired_scope) continue;
        result.skeleton_nets++;
        if (paired_scope) result.paired_hbt_scope_nets++;
        else result.ordinary_scope_nets++;
    }
    return result;
}



static inline void record_hbt_physical_failure_cpu(
    ThreeDMaterializationStatsCpu &stats, const char *reason) {
    switch (classify_hbt_physical_failure(reason)) {
    case HbtPhysicalFailureReason::HomeAttachmentMissing:
        stats.hbt_phys_fail_home_attachment_missing++;
        break;
    case HbtPhysicalFailureReason::BorrowedAttachmentMissing:
        stats.hbt_phys_fail_borrowed_attachment_missing++;
        break;
    case HbtPhysicalFailureReason::EmptyLayerProfile:
        stats.hbt_phys_fail_empty_layer_profile++;
        break;
    case HbtPhysicalFailureReason::EndpointMismatch:
        stats.hbt_phys_fail_endpoint_mismatch++;
        break;
    case HbtPhysicalFailureReason::CyclePruned:
        stats.hbt_phys_fail_cycle_pruned++;
        break;
    case HbtPhysicalFailureReason::DisconnectedPinComponent:
        stats.hbt_phys_fail_disconnected_pin_component++;
        break;
    case HbtPhysicalFailureReason::PairIncomplete:
        stats.hbt_phys_fail_pair_incomplete++;
        break;
    }
}

// New whole-net traceback must already own one connected physical tree.  This
// verifier never appends, removes, or reroutes a pair; a failure is therefore
// visible at the transaction boundary instead of being hidden by closure.
static inline bool verify_materialized_route_tree_connected_cpu(
    int net_id,
    const vector<MaterializedRoutePairCpu> &route_pairs,
    const vector<net::HBTEdgeCandidate> *selected_hbt_override = nullptr) {
    if (net_id < 0 || net_id >= NET_NUM || route_pairs.empty())
        return false;
    CanonicalOutputConnectivityDsuCpu dsu;
    dsu.id_of.reserve(route_pairs.size() * 3 + 16);
    for (const auto &pair : route_pairs) {
        if (pair.p0 < 0 || pair.p1 < 0 ||
            pair.p0 >= TOTAL_GRID_SIZE || pair.p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(pair.p0, pair.p1))
            return false;
        canonical_output_add_expanded_pair_to_dsu_cpu(
            dsu, pair.p0, pair.p1);
    }
    vector<int> required;
    const vector<net::HBTEdgeCandidate> &selected_hbts =
        selected_hbt_override != nullptr
            ? *selected_hbt_override : nets[net_id].selected_hbt_edges;
    required.reserve(nets[net_id].pins.size() +
                     2 * selected_hbts.size());
    for (int pin : nets[net_id].pins) {
        if (pin < 0 || pin >= TOTAL_GRID_SIZE) return false;
        required.push_back(pin);
    }
    for (auto candidate : selected_hbts) {
        if (!normalize_hbt_candidate_cpu(candidate)) return false;
        required.push_back(
            IDX(candidate.lower_l, candidate.x, candidate.y));
        required.push_back(
            IDX(candidate.upper_l, candidate.upper_x, candidate.upper_y));
    }
    int root = -1;
    for (int node : required) {
        auto found = dsu.id_of.find(node);
        if (found == dsu.id_of.end()) return false;
        const int node_root = dsu.find_id(found->second);
        if (root < 0) root = node_root;
        else if (root != node_root) return false;
    }
    if (root < 0 && !dsu.node_of.empty()) root = dsu.find_id(0);
    if (root < 0) return false;
    for (int id = 0; id < (int)dsu.node_of.size(); ++id)
        if (dsu.find_id(id) != root) return false;
    return true;
}

// Materialization is the boundary where the assigned skeleton becomes the
// physical route tree owned by Pattern/Maze routing.  Close any same-die gaps
// here, while skeleton identity and paired-HBT ownership are still explicit,
// instead of letting final guide export discover and patch thousands of
// disconnected route-slot components.
static inline bool close_materialized_route_tree_components_cpu(
    int net_id,
    vector<MaterializedRoutePairCpu> &route_pairs,
    ThreeDMaterializationStatsCpu &stats,
    const vector<net::HBTEdgeCandidate> *selected_hbt_override = nullptr) {
    if (net_id < 0 || net_id >= NET_NUM || route_pairs.empty()) return true;
    stats.connectivity_checked_nets++;

    CanonicalOutputConnectivityDsuCpu dsu;
    dsu.id_of.reserve(route_pairs.size() * 4 + 16);
    for (const auto &pair : route_pairs)
        canonical_output_add_expanded_pair_to_dsu_cpu(
            dsu, pair.p0, pair.p1);

    // A route tree is connected only if its required terminals are part of
    // the tree.  The previous construction guard considered only nodes that
    // already appeared in generated route pairs.  A missing pin was therefore
    // invisible here and was discovered much later by the all-net final
    // post-processing.  Make every selected pin and paired HBT endpoint an explicit DSU
    // node now; an absent terminal becomes a one-node component that the local
    // construction bridge below must attach.
    for (int pin : nets[net_id].pins)
        if (pin >= 0 && pin < TOTAL_GRID_SIZE)
            dsu.add(pin);
    const vector<net::HBTEdgeCandidate> &selected_hbts =
        selected_hbt_override != nullptr
            ? *selected_hbt_override : nets[net_id].selected_hbt_edges;
    for (auto cand : selected_hbts) {
        if (!normalize_hbt_candidate_cpu(cand)) continue;
        int lower = IDX(cand.lower_l, cand.x, cand.y);
        int upper = IDX(cand.upper_l, cand.upper_x, cand.upper_y);
        if (lower >= 0 && lower < TOTAL_GRID_SIZE) dsu.add(lower);
        if (upper >= 0 && upper < TOTAL_GRID_SIZE) dsu.add(upper);
    }
    if (dsu.node_of.empty()) return true;

    auto node_die = [] (int node) {
        if (node < 0 || node >= TOTAL_GRID_SIZE) return -1;
        GridCoord gc = IDX_decode(node);
        if (gc.l < 0 || gc.l >= L) return -1;
        return three_d_layer_to_die != nullptr
            ? three_d_layer_to_die[gc.l] : 0;
    };
    auto collect_components = [&] () {
        unordered_map<int, vector<int>> by_root;
        by_root.reserve(dsu.node_of.size());
        for (int id = 0; id < (int)dsu.node_of.size(); ++id) {
            int root = dsu.find_id(id);
            if (root >= 0) by_root[root].push_back(dsu.node_of[id]);
        }
        vector<vector<int>> components;
        components.reserve(by_root.size());
        for (auto &kv : by_root) {
            sort(kv.second.begin(), kv.second.end());
            components.push_back(std::move(kv.second));
        }
        sort(components.begin(), components.end(),
             [] (const vector<int> &a, const vector<int> &b) {
                 if (a.size() != b.size()) return a.size() > b.size();
                 return !a.empty() && !b.empty() && a.front() < b.front();
             });
        return components;
    };

    // The assigned layer representation may contain route fragments that do
    // not touch any pin or selected HBT endpoint.  They cannot contribute to
    // the output tree and the old flow discarded them only in the final
    // component-prune pass.  Drop them before adding connectivity bridges so
    // construction does not turn stale fragments into real guide demand.
    vector<vector<int>> raw_components = collect_components();
    stats.connectivity_raw_components += raw_components.size();
    unordered_set<int> required_roots;
    required_roots.reserve(nets[net_id].pins.size() * 2 +
                           selected_hbts.size() * 4 + 8);
    auto mark_required_node = [&] (int node) {
        auto it = dsu.id_of.find(node);
        if (it == dsu.id_of.end()) return;
        int root = dsu.find_id(it->second);
        if (root >= 0) required_roots.insert(root);
    };
    for (int pin : nets[net_id].pins) {
        if (pin < 0 || pin >= TOTAL_GRID_SIZE) continue;
        GridCoord pc = IDX_decode(pin);
        int pin_die = node_die(pin);
        for (int l = 0; l < L; ++l) {
            if (three_d_layer_to_die != nullptr &&
                three_d_layer_to_die[l] != pin_die)
                continue;
            if (IDX_in_bounds(l, pc.x, pc.y))
                mark_required_node(IDX(l, pc.x, pc.y));
        }
    }
    for (auto cand : selected_hbts) {
        if (!normalize_hbt_candidate_cpu(cand)) continue;
        mark_required_node(IDX(cand.lower_l, cand.x, cand.y));
        mark_required_node(
            IDX(cand.upper_l, cand.upper_x, cand.upper_y));
    }
    if (!required_roots.empty() &&
        required_roots.size() < raw_components.size()) {
        vector<MaterializedRoutePairCpu> kept_pairs;
        kept_pairs.reserve(route_pairs.size());
        for (const auto &pair : route_pairs) {
            auto it = dsu.id_of.find(pair.p0);
            if (it == dsu.id_of.end()) continue;
            int root = dsu.find_id(it->second);
            if (root >= 0 && required_roots.count(root))
                kept_pairs.push_back(pair);
        }
        if (!kept_pairs.empty() && kept_pairs.size() < route_pairs.size()) {
            stats.connectivity_pruned_nets++;
            stats.connectivity_pruned_pairs +=
                route_pairs.size() - kept_pairs.size();
            route_pairs.swap(kept_pairs);
            CanonicalOutputConnectivityDsuCpu kept_dsu;
            kept_dsu.id_of.reserve(route_pairs.size() * 4 + 16);
            for (const auto &pair : route_pairs)
                canonical_output_add_expanded_pair_to_dsu_cpu(
                    kept_dsu, pair.p0, pair.p1);
            dsu = std::move(kept_dsu);
            // Replacing the DSU with the pruned tree must not erase required
            // terminals that were isolated before construction-time closure.
            // Otherwise collect_components() can report a connected tree while
            // a pin or selected HBT endpoint is absent from that tree.
            for (int pin : nets[net_id].pins)
                if (pin >= 0 && pin < TOTAL_GRID_SIZE)
                    dsu.add(pin);
            for (auto cand : selected_hbts) {
                if (!normalize_hbt_candidate_cpu(cand)) continue;
                int lower = IDX(cand.lower_l, cand.x, cand.y);
                int upper = IDX(cand.upper_l, cand.upper_x, cand.upper_y);
                if (lower >= 0 && lower < TOTAL_GRID_SIZE) dsu.add(lower);
                if (upper >= 0 && upper < TOTAL_GRID_SIZE) dsu.add(upper);
            }
        }
    }
    auto sample_nodes = [] (const vector<int> &nodes, int limit) {
        if ((int)nodes.size() <= limit) return nodes;
        vector<int> sample;
        sample.reserve(limit);
        int stride = max(1, (int)nodes.size() / limit);
        for (int i = 0; i < (int)nodes.size() &&
                        (int)sample.size() < limit; i += stride)
            sample.push_back(nodes[i]);
        if (!sample.empty() && sample.back() != nodes.back() &&
            (int)sample.size() < limit)
            sample.push_back(nodes.back());
        return sample;
    };
    auto path_to_pairs = [] (
        const vector<int> &path,
        vector<pair<int, int>> &pairs) {
        pairs.clear();
        for (int i = 0; i + 1 < (int)path.size(); ++i) {
            if (path[i] == path[i + 1]) continue;
            if (!route_pair_geometry_legal_cpu(path[i], path[i + 1]))
                return false;
            pairs.push_back({path[i], path[i + 1]});
        }
        return !pairs.empty();
    };
    auto build_bridge = [&] (
        const vector<int> &main_component,
        const vector<int> &other_component,
        vector<pair<int, int>> &best_pairs) {
        struct AnchorPair {
            int a = -1;
            int b = -1;
            long long score = LLONG_MAX;
        };
        vector<AnchorPair> anchors;
        // Most gaps are layer-assignment discontinuities at one RSMT vertex.
        // Find those exact same-(x,y), same-die stitches before sampling more
        // general L-shaped bridges.
        unordered_map<unsigned long long, int> colocated_main;
        colocated_main.reserve(main_component.size() * 2 + 1);
        auto colocated_key = [&] (int node) {
            GridCoord c = IDX_decode(node);
            return ((unsigned long long)(unsigned int)node_die(node) << 56) |
                   ((unsigned long long)(unsigned int)c.x << 28) |
                   (unsigned long long)(unsigned int)c.y;
        };
        for (int node : main_component) {
            if (node_die(node) < 0) continue;
            unsigned long long key = colocated_key(node);
            auto it = colocated_main.find(key);
            if (it == colocated_main.end()) {
                colocated_main.emplace(key, node);
                continue;
            }
            GridCoord old_c = IDX_decode(it->second);
            GridCoord new_c = IDX_decode(node);
            if (new_c.l < old_c.l) it->second = node;
        }
        AnchorPair best_colocated;
        for (int node : other_component) {
            if (node_die(node) < 0) continue;
            auto it = colocated_main.find(colocated_key(node));
            if (it == colocated_main.end()) continue;
            GridCoord ca = IDX_decode(it->second);
            GridCoord cb = IDX_decode(node);
            long long score = llabs((long long)ca.l - cb.l);
            if (score < best_colocated.score)
                best_colocated = {it->second, node, score};
        }
        if (best_colocated.a >= 0 && best_colocated.b >= 0 &&
            best_colocated.a != best_colocated.b &&
            route_pair_geometry_legal_cpu(
                best_colocated.a, best_colocated.b)) {
            vector<pair<int, int>> colocated_pair = {
                {best_colocated.a, best_colocated.b}};
            if (route_pairs_respect_paired_hbt_assignment_cpu(
                    net_id, colocated_pair)) {
                best_pairs = std::move(colocated_pair);
                return true;
            }
        }
        vector<int> main_sample = sample_nodes(main_component, 48);
        vector<int> other_sample = sample_nodes(other_component, 48);
        anchors.reserve(main_sample.size() * other_sample.size());
        for (int a : main_sample) {
            int die = node_die(a);
            if (die < 0) continue;
            GridCoord ca = IDX_decode(a);
            for (int b : other_sample) {
                if (node_die(b) != die) continue;
                GridCoord cb = IDX_decode(b);
                long long score =
                    llabs((long long)ca.x - cb.x) +
                    llabs((long long)ca.y - cb.y) +
                    4LL * llabs((long long)ca.l - cb.l);
                anchors.push_back({a, b, score});
            }
        }
        sort(anchors.begin(), anchors.end(),
             [] (const AnchorPair &a, const AnchorPair &b) {
                 if (a.score != b.score) return a.score < b.score;
                 if (a.a != b.a) return a.a < b.a;
                 return a.b < b.b;
             });
        if ((int)anchors.size() > 96) anchors.resize(96);

        vector<int> trial;
        vector<pair<int, int>> trial_pairs;
        for (const auto &anchor : anchors) {
            if (route_pair_geometry_legal_cpu(anchor.a, anchor.b)) {
                trial_pairs = {{anchor.a, anchor.b}};
                if (route_pairs_respect_paired_hbt_assignment_cpu(
                        net_id, trial_pairs)) {
                    best_pairs = trial_pairs;
                    return true;
                }
            }
            GridCoord ca = IDX_decode(anchor.a);
            GridCoord cb = IDX_decode(anchor.b);
            int die = node_die(anchor.a);
            vector<int> dir_layers[2];
            for (int l = 0; l < L; ++l) {
                if (three_d_layer_to_die != nullptr &&
                    three_d_layer_to_die[l] != die)
                    continue;
                if (!IDX_in_bounds(l, ca.x, ca.y) ||
                    !IDX_in_bounds(l, cb.x, cb.y))
                    continue;
                int dir = (l & 1) ^ DIR;
                if (dir == 0 || dir == 1) dir_layers[dir].push_back(l);
            }
            auto layer_score = [&] (int l) {
                return min(abs(l - ca.l), abs(l - cb.l));
            };
            for (int dir = 0; dir <= 1; ++dir)
                sort(dir_layers[dir].begin(), dir_layers[dir].end(),
                     [&] (int x, int y) {
                         int sx = layer_score(x), sy = layer_score(y);
                         if (sx != sy) return sx < sy;
                         return x < y;
                     });
            for (int first_dir = 0; first_dir <= 1; ++first_dir) {
                int first_limit = min(3, (int)dir_layers[first_dir].size());
                int second_limit =
                    min(3, (int)dir_layers[1 - first_dir].size());
                for (int fi = 0; fi < first_limit; ++fi) {
                    for (int si = 0; si < second_limit; ++si) {
                        if (!build_l_pattern_between_points_cpu(
                                anchor.a, anchor.b, first_dir,
                                dir_layers[first_dir][fi],
                                dir_layers[1 - first_dir][si], trial))
                            continue;
                        if (!path_to_pairs(trial, trial_pairs) ||
                            !route_pairs_respect_paired_hbt_assignment_cpu(
                                net_id, trial_pairs))
                            continue;
                        best_pairs = trial_pairs;
                        return true;
                    }
                }
            }
        }
        return false;
    };

    vector<vector<int>> components = collect_components();
    int initial_components = (int)components.size();
    stats.connectivity_initial_components += initial_components;
    if (initial_components <= 1) return true;
    stats.connectivity_disconnected_nets++;

    // Opt-in deterministic diagnostics for construction gaps.  Keep this at
    // the materialization boundary: here both the logical skeleton and the
    // exact physical terminals are still available, so a split can be
    // classified without guessing from the later serialized guide.
    if (std::getenv("MYGR_TRACE_INITIAL_MATERIALIZATION_CONNECTIVITY") !=
        nullptr) {
        auto component_root_for_node = [&] (int node) {
            auto it = dsu.id_of.find(node);
            return it == dsu.id_of.end() ? -1 : dsu.find_id(it->second);
        };
        auto coordinate_roots = [&] (int x, int y, int die) {
            vector<int> roots;
            for (int l = 0; l < L; ++l) {
                if (three_d_layer_to_die != nullptr &&
                    three_d_layer_to_die[l] != die)
                    continue;
                if (!IDX_in_bounds(l, x, y)) continue;
                int root = component_root_for_node(IDX(l, x, y));
                if (root >= 0) roots.push_back(root);
            }
            sort(roots.begin(), roots.end());
            roots.erase(unique(roots.begin(), roots.end()), roots.end());
            return roots;
        };
        auto roots_intersect = [] (const vector<int> &a,
                                   const vector<int> &b) {
            size_t i = 0, j = 0;
            while (i < a.size() && j < b.size()) {
                if (a[i] == b[j]) return true;
                if (a[i] < b[j]) ++i;
                else ++j;
            }
            return false;
        };

        int singleton_pins = 0;
        int singleton_hbt_endpoints = 0;
        for (int pin : nets[net_id].pins) {
            int root = component_root_for_node(pin);
            if (root < 0) continue;
            auto size_it = find_if(
                components.begin(), components.end(), [&] (const auto &nodes) {
                    return !nodes.empty() &&
                           component_root_for_node(nodes.front()) == root;
                });
            if (size_it != components.end() && size_it->size() == 1)
                singleton_pins++;
        }
        for (auto cand : nets[net_id].selected_hbt_edges) {
            if (!normalize_hbt_candidate_cpu(cand)) continue;
            int endpoints[2] = {
                IDX(cand.lower_l, cand.x, cand.y),
                IDX(cand.upper_l, cand.upper_x, cand.upper_y)};
            for (int endpoint : endpoints) {
                int root = component_root_for_node(endpoint);
                if (root < 0) continue;
                auto size_it = find_if(
                    components.begin(), components.end(),
                    [&] (const auto &nodes) {
                        return !nodes.empty() &&
                               component_root_for_node(nodes.front()) == root;
                    });
                if (size_it != components.end() && size_it->size() == 1)
                    singleton_hbt_endpoints++;
            }
        }

        int assigned_node_count = 0;
        bool assigned = stage3_assigned_tree_nodes_available_cpu(
            nets[net_id], assigned_node_count);
        int skeleton_edges = 0;
        int skeleton_split_edges = 0;
        int skeleton_missing_endpoint_edges = 0;
        if (assigned) {
            for (int u = 0; u < assigned_node_count; ++u) {
                GridCoord cu = IDX_decode(nets[net_id].rsmt.back()[u]);
                int die_u = three_d_layer_to_die != nullptr
                    ? three_d_layer_to_die[cu.l] : 0;
                vector<int> roots_u = coordinate_roots(cu.x, cu.y, die_u);
                for (int v : nets[net_id].rsmt[u]) {
                    if (v <= u || v < 0 || v >= assigned_node_count) continue;
                    skeleton_edges++;
                    GridCoord cv = IDX_decode(nets[net_id].rsmt.back()[v]);
                    int die_v = three_d_layer_to_die != nullptr
                        ? three_d_layer_to_die[cv.l] : 0;
                    vector<int> roots_v =
                        coordinate_roots(cv.x, cv.y, die_v);
                    if (roots_u.empty() || roots_v.empty()) {
                        skeleton_missing_endpoint_edges++;
                    } else if (!roots_intersect(roots_u, roots_v)) {
                        skeleton_split_edges++;
                    }
                }
            }
        } else {
            for (int l = 0; l < (int)nets[net_id].layer_rsmt_edges.size();
                 ++l) {
                if (l < 0 || l >= L) continue;
                int die = three_d_layer_to_die != nullptr
                    ? three_d_layer_to_die[l] : 0;
                for (const auto &edge : nets[net_id].layer_rsmt_edges[l]) {
                    skeleton_edges++;
                    vector<int> roots_u = coordinate_roots(
                        XY_KEY_x(edge.u2d), XY_KEY_y(edge.u2d), die);
                    vector<int> roots_v = coordinate_roots(
                        XY_KEY_x(edge.v2d), XY_KEY_y(edge.v2d), die);
                    if (roots_u.empty() || roots_v.empty()) {
                        skeleton_missing_endpoint_edges++;
                    } else if (!roots_intersect(roots_u, roots_v)) {
                        skeleton_split_edges++;
                    }
                }
            }
        }

        int unmatched_pin_access_owner = 0;
        if (assigned) {
            for (const auto &ep : nets[net_id].pin_access_endpoints) {
                if (ep.pin_route_encoded < 0 ||
                    ep.pin_route_encoded >= TOTAL_GRID_SIZE ||
                    ep.native_route_layer < 0 || ep.native_route_layer >= L) {
                    unmatched_pin_access_owner++;
                    continue;
                }
                GridCoord pin = IDX_decode(ep.pin_route_encoded);
                int pin_die = three_d_layer_to_die != nullptr
                    ? three_d_layer_to_die[ep.native_route_layer] : 0;
                bool matched = false;
                for (int u = 0; u < assigned_node_count; ++u) {
                    GridCoord node = IDX_decode(nets[net_id].rsmt.back()[u]);
                    int node_die = three_d_layer_to_die != nullptr
                        ? three_d_layer_to_die[node.l] : 0;
                    if (node.x == pin.x && node.y == pin.y &&
                        node_die == pin_die) {
                        matched = true;
                        break;
                    }
                }
                if (!matched) unmatched_pin_access_owner++;
            }
        }

        printf("    [3d-materialization-connectivity-gap] net=%d db_net=%d builder=%s components=%d pairs=%zu pins=%zu pin_access=%zu selected_hbt=%zu singleton_pins=%d singleton_hbt_endpoints=%d skeleton=(edges=%d,split=%d,missing_endpoint=%d) unmatched_pin_access_owner=%d component_sizes=",
               net_id, nets[net_id].original_net_id,
               assigned ? "assigned" : "fallback", initial_components,
               route_pairs.size(), nets[net_id].pins.size(),
               nets[net_id].pin_access_endpoints.size(),
               nets[net_id].selected_hbt_edges.size(), singleton_pins,
               singleton_hbt_endpoints, skeleton_edges,
               skeleton_split_edges, skeleton_missing_endpoint_edges,
               unmatched_pin_access_owner);
        const int component_print_limit = min(12, initial_components);
        for (int ci = 0; ci < component_print_limit; ++ci)
            printf("%s%zu", ci == 0 ? "" : ",", components[ci].size());
        if (initial_components > component_print_limit) printf(",...");
        printf("\n");
        fflush(stdout);
    }

    int path_limit = min(4096, max(1, initial_components * 2));
    int added_paths = 0;
    vector<pair<int, int>> bridge_pairs;
    while ((int)components.size() > 1 && added_paths < path_limit) {
        bool merged = false;
        for (int ci = 1; ci < (int)components.size(); ++ci) {
            if (!build_bridge(components.front(), components[ci],
                              bridge_pairs))
                continue;
            for (const auto &pair : bridge_pairs) {
                route_pairs.push_back({pair.first, pair.second, false});
                canonical_output_add_expanded_pair_to_dsu_cpu(
                    dsu, pair.first, pair.second);
            }
            stats.connectivity_paths++;
            stats.connectivity_pairs += bridge_pairs.size();
            added_paths++;
            merged = true;
            break;
        }
        if (!merged) break;
        components = collect_components();
    }
    if (components.size() == 1) {
        stats.connectivity_closed_nets++;
        return true;
    }
    stats.connectivity_failed_nets++;
    return false;
}

static inline void canonicalize_materialized_route_pairs_cpu(
    const vector<MaterializedRoutePairCpu> &raw_pairs,
    vector<MaterializedRoutePairCpu> &out_pairs,
    unsigned long long &duplicate_skips,
    unsigned long long &merged_wire_intervals,
    unsigned long long &merged_via_intervals) {
    out_pairs.clear();
    if (raw_pairs.empty()) return;

    map<unsigned long long,
        vector<f3dgr::route_interval::Interval>> wire_groups;
    map<tuple<int, int, int>,
        vector<f3dgr::route_interval::Interval>> via_groups;
    unordered_set<unsigned long long> exact_keys;
    exact_keys.reserve(raw_pairs.size() * 2 + 1);

    auto pair_key = [] (int a, int b) {
        unsigned int lo = (unsigned int)min(a, b);
        unsigned int hi = (unsigned int)max(a, b);
        return ((unsigned long long)lo << 32) | (unsigned long long)hi;
    };
    auto wire_key = [] (int l, int orient, int fixed_coord) {
        return ((unsigned long long)(unsigned int)l << 33) |
               ((unsigned long long)(unsigned int)orient << 32) |
               (unsigned int)fixed_coord;
    };

    for (const auto &pair : raw_pairs) {
        int p0 = pair.p0;
        int p1 = pair.p1;
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
            p1 >= TOTAL_GRID_SIZE || p0 == p1 ||
            !route_pair_geometry_legal_cpu(p0, p1))
            continue;
        unsigned long long key = pair_key(p0, p1);
        if (!exact_keys.insert(key).second) {
            duplicate_skips++;
            continue;
        }
        GridCoord c0 = IDX_decode(p0);
        GridCoord c1 = IDX_decode(p1);
        if (pair.role == MaterializedRouteRoleCpu::Ordinary &&
            !pair.hbt_pair && c0.l == c1.l &&
            (c0.x == c1.x || c0.y == c1.y)) {
            if (c0.x == c1.x) {
                int lo = min(c0.y, c1.y);
                int hi = max(c0.y, c1.y);
                if (hi > lo)
                    wire_groups[wire_key(c0.l, 1, c0.x)].push_back({lo, hi});
            } else {
                int lo = min(c0.x, c1.x);
                int hi = max(c0.x, c1.x);
                if (hi > lo)
                    wire_groups[wire_key(c0.l, 0, c0.y)].push_back({lo, hi});
            }
        } else if (pair.role == MaterializedRouteRoleCpu::Ordinary &&
                   !pair.hbt_pair && c0.l != c1.l &&
                   c0.x == c1.x && c0.y == c1.y &&
                   rsmt_route_node_die_cpu(p0) ==
                       rsmt_route_node_die_cpu(p1)) {
            const int die = rsmt_route_node_die_cpu(p0);
            via_groups[make_tuple(die, c0.x, c0.y)].push_back(
                {min(c0.l, c1.l), max(c0.l, c1.l)});
        } else {
            out_pairs.push_back(pair);
        }
    }

    for (auto &kv : wire_groups) {
        const size_t raw_count = kv.second.size();
        const auto intervals = f3dgr::route_interval::canonicalUnion(
            std::move(kv.second), false);
        if (intervals.empty()) continue;
        merged_wire_intervals += raw_count >= intervals.size()
            ? raw_count - intervals.size() : 0;
        unsigned long long key = kv.first;
        int l = (int)((key >> 33) & 0x7fffffffU);
        int orient = (int)((key >> 32) & 1U);
        int fixed_coord = (int)(key & 0xffffffffU);
        auto emit_wire = [&] (int lo, int hi) {
            if (hi <= lo) return;
            int a = -1, b = -1;
            if (orient == 1) {
                if (!IDX_in_bounds(l, fixed_coord, lo) ||
                    !IDX_in_bounds(l, fixed_coord, hi))
                    return;
                a = IDX(l, fixed_coord, lo);
                b = IDX(l, fixed_coord, hi);
            } else {
                if (!IDX_in_bounds(l, lo, fixed_coord) ||
                    !IDX_in_bounds(l, hi, fixed_coord))
                    return;
                a = IDX(l, lo, fixed_coord);
                b = IDX(l, hi, fixed_coord);
            }
            if (route_pair_geometry_legal_cpu(a, b))
                out_pairs.push_back({a, b, false});
        };
        for (const auto &interval : intervals)
            emit_wire(interval.lo, interval.hi);
    }

    for (auto &kv : via_groups) {
        const size_t raw_count = kv.second.size();
        const auto intervals = f3dgr::route_interval::canonicalUnion(
            std::move(kv.second), true);
        merged_via_intervals += raw_count >= intervals.size()
            ? raw_count - intervals.size() : 0;
        const int x = get<1>(kv.first);
        const int y = get<2>(kv.first);
        for (const auto &interval : intervals) {
            if (!IDX_in_bounds(interval.lo, x, y) ||
                !IDX_in_bounds(interval.hi, x, y))
                continue;
            const int a = IDX(interval.lo, x, y);
            const int b = IDX(interval.hi, x, y);
            if (route_pair_geometry_legal_cpu(a, b))
                out_pairs.push_back({a, b, false});
        }
    }
}

// Layer assignment may map two logically distinct Abstract branches onto the
// same physical wire/via resources.  Their union stays connected but can gain
// a cycle that bypasses the required HBT chain.  Canonicalize the exact unit
// resource graph while making every HBT edge mandatory, then compress the
// selected physical tree back into route pairs.  This removes only redundant
// physical overlap; it never changes the frozen Abstract XY/HBT plan.
static inline bool canonicalize_materialized_physical_tree_preserving_hbt_cpu(
    int net_id,
    vector<MaterializedRoutePairCpu> &route_pairs,
    ThreeDMaterializationStatsCpu &stats,
    RsmtPhysicalLayerDemandContextCpu &layer_ctx,
    bool allow_layer_reassignment = true,
    net* candidate_metadata = nullptr) {
    if (net_id < 0 || net_id >= (int)nets.size() || route_pairs.empty())
        return false;
    net& metadata = candidate_metadata != nullptr ? *candidate_metadata : nets[net_id];
    const bool has_hbt = any_of(
        route_pairs.begin(), route_pairs.end(),
        [](const MaterializedRoutePairCpu &pair) {
            return pair.hbt_pair;
        });
    if (!has_hbt) return true;

    using NodeKey = f3dgr::escape_lift::NodeKey;
    vector<NodeKey> required_nodes;
    required_nodes.reserve(metadata.pins.size() +
                           2 * metadata.selected_hbt_edges.size());
    for (int pin : metadata.pins) {
        if (pin < 0 || pin >= TOTAL_GRID_SIZE) return false;
        required_nodes.push_back(static_cast<NodeKey>(pin));
    }
    vector<NodeKey> terminal_nodes = required_nodes;
    // Layer Assignment may legally connect a logical pin through a native
    // access layer before entering the frozen tree.  The HBT selector must
    // classify those access anchors as terminals as well; using only the
    // logical pin layer can make both endpoints of a valid HBT pair appear in
    // a terminal-free optional component.
    for (const auto &access : metadata.pin_access_endpoints) {
        if (access.pin_route_encoded < 0 ||
            access.pin_route_encoded >= TOTAL_GRID_SIZE ||
            access.native_route_layer < 0 ||
            access.native_route_layer >= L)
            continue;
        const GridCoord coordinate = IDX_decode(access.pin_route_encoded);
        if (!IDX_in_bounds(access.native_route_layer,
                           coordinate.x, coordinate.y))
            continue;
        terminal_nodes.push_back(static_cast<NodeKey>(IDX(
            access.native_route_layer, coordinate.x, coordinate.y)));
    }
    sort(terminal_nodes.begin(), terminal_nodes.end());
    terminal_nodes.erase(unique(terminal_nodes.begin(), terminal_nodes.end()),
                         terminal_nodes.end());

    vector<pair<NodeKey, NodeKey>> required_edges;
    vector<pair<NodeKey, NodeKey>> optional_edges;
    vector<MaterializedRoutePairCpu> required_units;
    vector<MaterializedRoutePairCpu> optional_units;
    auto append_unit = [&] (int first, int second, bool required) {
        if (first < 0 || second < 0 || first >= TOTAL_GRID_SIZE ||
            second >= TOTAL_GRID_SIZE || first == second ||
            !route_pair_geometry_legal_cpu(first, second))
            return false;
        const pair<NodeKey, NodeKey> edge{
            static_cast<NodeKey>(first), static_cast<NodeKey>(second)};
        if (required) {
            required_edges.push_back(edge);
            required_units.push_back({first, second, true,
                                      MaterializedRouteRoleCpu::HbtEdge,
                                      static_cast<int>(required_units.size() / 2)});
        } else {
            optional_edges.push_back(edge);
            optional_units.push_back({first, second, false});
        }
        return true;
    };

    for (const auto &pair : route_pairs) {
        if (pair.p0 < 0 || pair.p1 < 0 ||
            pair.p0 >= TOTAL_GRID_SIZE || pair.p1 >= TOTAL_GRID_SIZE ||
            pair.p0 == pair.p1 ||
            !route_pair_geometry_legal_cpu(pair.p0, pair.p1))
            return false;
        GridCoord first = IDX_decode(pair.p0);
        GridCoord second = IDX_decode(pair.p1);
        if (pair.hbt_pair) {
            if (!append_unit(pair.p0, pair.p1, true)) return false;
            required_nodes.push_back(static_cast<NodeKey>(pair.p0));
            required_nodes.push_back(static_cast<NodeKey>(pair.p1));
            continue;
        }
        if (first.l == second.l) {
            const int dx = (second.x > first.x) - (second.x < first.x);
            const int dy = (second.y > first.y) - (second.y < first.y);
            if ((dx != 0) == (dy != 0)) return false;
            int x = first.x;
            int y = first.y;
            while (x != second.x || y != second.y) {
                const int nx = x + dx;
                const int ny = y + dy;
                if (!append_unit(IDX(first.l, x, y),
                                 IDX(first.l, nx, ny), false))
                    return false;
                x = nx;
                y = ny;
            }
            continue;
        }
        if (first.x != second.x || first.y != second.y ||
            rsmt_route_node_die_cpu(pair.p0) !=
                rsmt_route_node_die_cpu(pair.p1))
            return false;
        const int dl = second.l > first.l ? 1 : -1;
        for (int l = first.l; l != second.l; l += dl) {
            const int next_l = l + dl;
            if (!append_unit(IDX(l, first.x, first.y),
                             IDX(next_l, first.x, first.y), false))
                return false;
        }
    }

    auto selected =
        f3dgr::escape_lift::selectTerminalEndedHbtTree(
            required_nodes, terminal_nodes, required_edges, optional_edges);
    // An HBT edge is never valid merely because the site and a spanning-tree
    // path exist.  The physical tree must contain an actual planar unit edge
    // incident to each endpoint after selector pruning.  Validate that
    // attachment contract before compressing the tree, and carry the role on
    // the surviving unit so later canonicalization cannot treat it as an
    // anonymous optional edge.
    auto validate_and_tag_hbt_attachments = [&] (
        const vector<size_t> &selected_optional,
        const char *&failure_reason) {
        failure_reason = nullptr;
        const int hbt_count = static_cast<int>(required_units.size() / 2);
        for (int hbt_id = 0; hbt_id < hbt_count; ++hbt_id) {
            const auto &hbt = required_units[2 * hbt_id];
            const int endpoints[2] = {hbt.p0, hbt.p1};
            for (int endpoint_index = 0; endpoint_index < 2;
                 ++endpoint_index) {
                const int endpoint = endpoints[endpoint_index];
                size_t chosen = optional_units.size();
                for (size_t index : selected_optional) {
                    if (index >= optional_units.size()) continue;
                    const auto &unit = optional_units[index];
                    if (unit.p0 == endpoint || unit.p1 == endpoint) {
                        chosen = index;
                        break;
                    }
                }
                if (chosen == optional_units.size()) {
                    const GridCoord coordinate = IDX_decode(endpoint);
                    const bool home = three_d_layer_to_die != nullptr &&
                        coordinate.l >= 0 && coordinate.l < L &&
                        three_d_layer_to_die[coordinate.l] ==
                            metadata.input_die;
                    failure_reason = home ? "home_attachment_missing"
                                          : "borrowed_attachment_missing";
                    return false;
                }
                auto &unit = optional_units[chosen];
                unit.role = MaterializedRouteRoleCpu::HbtAttachment;
                unit.hbt_transaction_id = hbt_id / 2;
            }
        }
        return true;
    };
    const char *attachment_failure_reason = nullptr;
    bool attachment_contract_ok = selected.feasible &&
        validate_and_tag_hbt_attachments(
            selected.selected_optional_edges, attachment_failure_reason);
    if (!attachment_contract_ok) {
        if (attachment_failure_reason != nullptr) {
            record_hbt_physical_failure_cpu(stats, attachment_failure_reason);
        } else if (hbt_selector_failure_is_disconnected_component(
                       selected.failure)) {
            record_hbt_physical_failure_cpu(
                stats, "disconnected_pin_component");
        } else {
            record_hbt_physical_failure_cpu(stats, "pair_incomplete");
        }
    }
    if (!attachment_contract_ok) {
        // Preserve the selector's detailed failure for diagnostics while
        // forcing the transaction through the same rollback/fallback path as
        // any other incomplete HBT pair.
        selected.feasible = false;
    }
    if (!selected.feasible) {
        if (attachment_contract_ok) {
            if (hbt_selector_failure_is_borrowed_component(
                    selected.failure))
                record_hbt_physical_failure_cpu(
                    stats, "borrowed_attachment_missing");
            else if (hbt_selector_failure_is_disconnected_component(
                         selected.failure))
                record_hbt_physical_failure_cpu(
                    stats, "disconnected_pin_component");
            else
                record_hbt_physical_failure_cpu(stats, "pair_incomplete");
        }
        const char *trace_net = std::getenv("MYGR_TRACE_HBT_TREE_NET");
        if (trace_net != nullptr && std::atoi(trace_net) == net_id) {
            std::fprintf(stderr,
                         "[3d-hbt-tree-trace] net=%d pins=%zu terminals=%zu "
                         "route_pairs=%zu required_nodes=%zu required_hbt=%zu "
                         "optional_units=%zu failure=%s detail=(%d,%d)\n",
                         net_id, metadata.pins.size(), terminal_nodes.size(),
                         route_pairs.size(), required_nodes.size(),
                         required_edges.size(), optional_edges.size(),
                         selected.failure, selected.failure_detail_a,
                         selected.failure_detail_b);
            for (std::size_t i = 0; i < metadata.selected_hbt_edges.size();
                 ++i) {
                auto candidate = metadata.selected_hbt_edges[i];
                if (!normalize_hbt_candidate_cpu(candidate)) continue;
                std::fprintf(stderr,
                             "[3d-hbt-tree-trace] net=%d hbt=%zu "
                             "lower=(%d,%d,%d) upper=(%d,%d,%d) "
                             "attach=(lower:%zu,upper:%zu,detour:%zu)\n",
                             net_id, i, candidate.lower_l, candidate.x,
                             candidate.y, candidate.upper_l,
                             candidate.upper_x, candidate.upper_y,
                             candidate.abstract_lower_attach_path.size(),
                             candidate.abstract_upper_attach_path.size(),
                             candidate.abstract_pair_detour_path.size());
            }
            for (std::size_t i = 0; i < terminal_nodes.size(); ++i)
                std::fprintf(stderr,
                             "[3d-hbt-tree-trace] net=%d terminal[%zu]=%llu\n",
                             net_id, i,
                             static_cast<unsigned long long>(terminal_nodes[i]));
            const std::size_t limit = std::min<std::size_t>(optional_edges.size(), 512);
            for (std::size_t i = 0; i < limit; ++i)
                std::fprintf(stderr,
                             "[3d-hbt-tree-trace] net=%d optional[%zu]=%llu-%llu\n",
                             net_id, i,
                             static_cast<unsigned long long>(optional_edges[i].first),
                             static_cast<unsigned long long>(optional_edges[i].second));
            if (limit < optional_edges.size())
                std::fprintf(stderr,
                             "[3d-hbt-tree-trace] net=%d optional_omitted=%zu\n",
                             net_id, optional_edges.size() - limit);
            std::fflush(stderr);
        }
    }
    if (!selected.feasible && allow_layer_reassignment) {
        const unsigned long long attempts_before =
            stats.connectivity_layer_reassignment_attempts;
        std::fprintf(
            stderr,
            "[3d-physical-tree-selection] net=%d failure=%s "
            "detail=(%d,%d) required_nodes=%zu terminals=%zu "
            "hbt_edges=%zu optional_unit_edges=%zu\n",
            net_id, selected.failure, selected.failure_detail_a,
            selected.failure_detail_b, required_nodes.size(),
            terminal_nodes.size(), required_edges.size(),
            optional_edges.size());
        // A same-layer wire crossing an ordinary-via stack can merge two
        // distinct frozen Abstract branches into a four-way physical node.
        // No spanning-tree edge deletion can recover the intended pairing in
        // that case.  Layer Assignment still owns the physical layer choice,
        // so move one complete wire segment to another legal same-direction
        // layer on the same die and add only ordinary endpoint vias.  XY and
        // both HBT sites remain unchanged.  Accept the first deterministic
        // candidate that restores the exact terminal-ended HBT tree contract.
        const vector<MaterializedRoutePairCpu> original_pairs = route_pairs;
        for (size_t pair_index = 0;
             pair_index < original_pairs.size(); ++pair_index) {
            const auto &wire = original_pairs[pair_index];
            if (wire.hbt_pair) continue;
            const GridCoord first = IDX_decode(wire.p0);
            const GridCoord second = IDX_decode(wire.p1);
            if (first.l != second.l ||
                (first.x == second.x) == (first.y == second.y))
                continue;
            const int direction = first.x != second.x ? 0 : 1;
            for (int layer : rsmt_layers_for_dir_same_die_cpu(
                     first.l, direction)) {
                if (layer == first.l ||
                    !rsmt_same_die_layer_interval_cpu(first.l, layer) ||
                    !IDX_in_bounds(layer, first.x, first.y) ||
                    !IDX_in_bounds(layer, second.x, second.y) ||
                    !layer_ctx.segment_has_positive_capacity(
                        layer, first.x, first.y, second.x, second.y))
                    continue;
                bool via_feasible = true;
                const int step = layer > first.l ? 1 : -1;
                for (int l = first.l; l != layer; l += step) {
                    if (!layer_ctx.via_step_has_positive_capacity(
                            l, l + step, first.x, first.y) ||
                        !layer_ctx.via_step_has_positive_capacity(
                            l, l + step, second.x, second.y)) {
                        via_feasible = false;
                        break;
                    }
                }
                if (!via_feasible) continue;

                stats.connectivity_layer_reassignment_attempts++;
                vector<MaterializedRoutePairCpu> candidate = original_pairs;
                const int moved_first =
                    IDX(layer, first.x, first.y);
                const int moved_second =
                    IDX(layer, second.x, second.y);
                candidate[pair_index] =
                    {moved_first, moved_second, false};
                candidate.push_back({wire.p0, moved_first, false});
                candidate.push_back({wire.p1, moved_second, false});
                if (!canonicalize_materialized_physical_tree_preserving_hbt_cpu(
                        net_id, candidate, stats, layer_ctx, false, &metadata))
                    continue;
                route_pairs.swap(candidate);
                stats.connectivity_layer_reassigned_nets++;
                return true;
            }
        }
        std::fprintf(
            stderr,
            "[3d-physical-tree-layer-reassignment] net=%d status=exhausted "
            "attempts=%llu\n",
            net_id,
            stats.connectivity_layer_reassignment_attempts -
                attempts_before);
    }
    if (!selected.feasible && allow_layer_reassignment) {
        // A coarse HBT candidate is optional.  If its physical endpoint
        // components cannot be attached to any logical terminal after the
        // complete layer-assignment search, reject that sharing transaction
        // and keep a legal pin-only tree.  Leaving an isolated HBT edge in the
        // route image would make the whole-net connectivity verifier fail and
        // would resurrect the old fail-closed 2-HBT assumption.
        stats.hbt_attachment_rejects++;
        const auto old_selected_hbt_edges = metadata.selected_hbt_edges;
        const auto old_forced_hbt_edges = metadata.forced_hbt_edges;
        const auto old_forced_hbt_escape_pairs =
            metadata.forced_hbt_escape_pairs;
        const bool old_has_forced_hbt_edges =
            metadata.has_forced_hbt_edges;
        vector<MaterializedRoutePairCpu> pin_only;
        pin_only.reserve(route_pairs.size());
        for (const auto &pair : route_pairs)
            if (!pair.hbt_pair) pin_only.push_back(pair);
        if (!pin_only.empty()) {
            const vector<net::HBTEdgeCandidate> no_hbt;
            if (close_materialized_route_tree_components_cpu(
                    net_id, pin_only, stats, &no_hbt) &&
                verify_materialized_route_tree_connected_cpu(
                    net_id, pin_only, &no_hbt)) {
                metadata.selected_hbt_edges.clear();
                metadata.forced_hbt_edges.clear();
                metadata.forced_hbt_escape_pairs.clear();
                metadata.has_forced_hbt_edges = false;
                stats.hbt_pin_only_fallbacks++;
                stats.hbt_phys_transaction_rollbacks++;
                route_pairs.swap(pin_only);
                return true;
            }
        }
        metadata.selected_hbt_edges = old_selected_hbt_edges;
        metadata.forced_hbt_edges = old_forced_hbt_edges;
        metadata.forced_hbt_escape_pairs = old_forced_hbt_escape_pairs;
        metadata.has_forced_hbt_edges = old_has_forced_hbt_edges;
        stats.hbt_pin_only_fallback_failures++;
        return false;
    }
    if (!selected.feasible) return false;
    vector<MaterializedRoutePairCpu> tree_units = required_units;
    tree_units.reserve(required_units.size() +
                       selected.selected_optional_edges.size());
    for (size_t index : selected.selected_optional_edges) {
        if (index >= optional_units.size()) return false;
        tree_units.push_back(optional_units[index]);
    }

    const size_t raw_unit_count = required_units.size() +
                                  optional_units.size();
    if (tree_units.size() < raw_unit_count) {
        stats.connectivity_pruned_nets++;
        stats.connectivity_pruned_pairs +=
            raw_unit_count - tree_units.size();
    }
    vector<MaterializedRoutePairCpu> compressed;
    unsigned long long duplicate_skips = 0;
    unsigned long long merged_wire_intervals = 0;
    unsigned long long merged_via_intervals = 0;
    canonicalize_materialized_route_pairs_cpu(
        tree_units, compressed, duplicate_skips,
        merged_wire_intervals, merged_via_intervals);
    if (compressed.empty()) return false;
    route_pairs.swap(compressed);
    return true;
}

// Defined in initial_route_materializer.hpp.  The implementation lives next
// to the whole-net DP and its canonical resource evaluator, while this call
// site deliberately stays inside the lifetime of Initial's exact demand and
// HBT Planning ledgers.
static inline void run_3d_physical_pattern_hbt_transition_epochs_cpu(
    const vector<int> &net_list,
    RsmtPhysicalLayerDemandContextCpu &layer_ctx,
    vector<float> &hbt_planning_usage_cpu,
    double &hbt_planning_used_units,
    ThreeDMaterializationStatsCpu &stats);

static inline void run_3d_physical_pattern_basic_rich_working_epoch_cpu(
    const vector<int> &net_list,
    RsmtPhysicalLayerDemandContextCpu &layer_ctx,
    vector<float> &hbt_planning_usage_cpu,
    double &hbt_planning_used_units,
    ThreeDMaterializationStatsCpu &stats);

static inline void
run_3d_physical_pattern_negotiated_basic_rich_and_hbt_epochs_cpu(
    const vector<int> &net_list,
    RsmtPhysicalLayerDemandContextCpu &layer_ctx,
    vector<float> &hbt_planning_usage_cpu,
    double &hbt_planning_used_units,
    ThreeDMaterializationStatsCpu &stats);

namespace initial_route_detail {
inline double residualTotalWireTof(
    const RsmtPhysicalLayerDemandContextCpu &context);
}

}  // namespace graph

#endif  // F3DGR_ABSTRACT_ROUTE_PART_11_EMITTED
#endif  // F3DGR_ABSTRACT_ROUTE_PART_11

#if defined(F3DGR_ABSTRACT_ROUTE_CANDIDATE_EVALUATION_PART)
// Candidate ranking, feasibility and audit verdicts.
inline const char* candidateStageManifestName(CandidateStage stage) {
    switch (stage) {
    case CandidateStage::CaRsmt:
        return "ca_rsmt";
    case CandidateStage::AbstractPattern:
        return "abstract_pattern";
    case CandidateStage::PhysicalPattern:
        return "physical_pattern";
    case CandidateStage::Maze:
        return "maze";
    }
    return "unknown";
}

inline const char* candidateStagePublicName(CandidateStage stage) {
    switch (stage) {
    case CandidateStage::CaRsmt:
        return "RSMT_Topology_Construction";
    case CandidateStage::AbstractPattern:
        return "Abstract_Pattern_Routing";
    case CandidateStage::PhysicalPattern:
        return "Physical_Pattern_Routing";
    case CandidateStage::Maze:
        return "Maze_Routing";
    }
    return "Unknown";
}

inline bool physicalReplacementStage(CandidateStage stage) {
    return stage == CandidateStage::PhysicalPattern ||
           stage == CandidateStage::Maze;
}

inline RoutingCandidateRankingMode routingCandidateRankingModeForStage(
    CandidateStage stage) {
    return physicalReplacementStage(stage)
        ? RoutingCandidateRankingMode::PhysicalMazeTofFirst
        : RoutingCandidateRankingMode::SearchProgressFirst;
}

inline double routingCandidateCostDeltaForStage(
    const RoutingCandidateDelta& delta,
    CandidateStage stage) {
    switch (stage) {
    case CandidateStage::CaRsmt:
        return delta.ca_rsmt_projected_cost_delta;
    case CandidateStage::AbstractPattern:
        return delta.abstract_route_cost_delta;
    case CandidateStage::PhysicalPattern:
        return delta.backend_congestion_potential_delta_available
            ? delta.backend_congestion_potential_delta
            : 0.0;
    case CandidateStage::Maze:
        if (delta.physical_wirelength_delta_available)
            return delta.physical_wirelength_delta;
        if (delta.backend_congestion_potential_delta_available)
            return delta.backend_congestion_potential_delta;
        return 0.0;
    }
    return 0.0;
}

inline double routingCandidateHistoryDeltaForStage(
    const RoutingCandidateDelta& delta,
    CandidateStage stage) {
    (void)stage;
    if (delta.guide_fragmentation_price_delta_available)
        return delta.guide_fragmentation_price_delta;
    if (delta.negotiated_history_price_delta_available)
        return delta.negotiated_history_price_delta;
    return 0.0;
}

inline bool finiteCandidateDelta(const RoutingCandidateDelta& delta) {
    return std::isfinite(delta.zero_capacity_delta) &&
           std::isfinite(delta.total_overflow_delta) &&
           std::isfinite(delta.overflow_percent_delta) &&
           std::isfinite(delta.max_ratio_delta) &&
           std::isfinite(delta.max_pressure_delta) &&
           std::isfinite(delta.ace_delta) &&
           std::isfinite(delta.ca_rsmt_projected_cost_delta) &&
           std::isfinite(delta.abstract_route_cost_delta) &&
           std::isfinite(delta.backend_congestion_potential_delta) &&
           std::isfinite(delta.physical_wirelength_delta) &&
           std::isfinite(delta.via_resource_delta) &&
           std::isfinite(delta.local_hbt_potential_delta) &&
           std::isfinite(delta.hbt_official_excess_delta) &&
           std::isfinite(delta.hbt_opportunity_delta) &&
           std::isfinite(delta.negotiated_history_price_delta) &&
           std::isfinite(delta.guide_fragmentation_price_delta) &&
           std::isfinite(delta.physical_access_worst_utilization_delta) &&
           std::isfinite(delta.physical_access_overfull_cell_delta) &&
           std::isfinite(delta.physical_access_total_excess_delta) &&
           std::isfinite(delta.physical_access_convex_energy_delta) &&
           delta.physical_access_new_overfull_cells >= 0 &&
           delta.physical_access_regressed_buckets >= 0 &&
           delta.physical_access_improved_buckets >= 0;
}

inline RoutingCandidateRankingKey makeRoutingCandidateRankingKey(
    const RoutingCandidateDelta& delta,
    CandidateStage stage,
    CandidateIntent intent,
    bool max_progress,
    bool ace_progress,
    bool overflow_progress,
    bool wire_progress,
    bool history_progress) {
    RoutingCandidateRankingKey key;
    key.mode = routingCandidateRankingModeForStage(stage);
    key.intent_priority =
        intent == CandidateIntent::RequiredConnectivity ? 0 : 1;
    if (max_progress) key.progress_priority = 0;
    else if (ace_progress) key.progress_priority = 1;
    else if (overflow_progress) key.progress_priority = 2;
    else if (wire_progress) key.progress_priority = 3;
    else if (history_progress) key.progress_priority = 4;
    key.max_ratio = quantizeRoutingRankingMetric(delta.max_ratio_delta);
    key.max_pressure =
        quantizeRoutingRankingMetric(delta.max_pressure_delta);
    key.ace = quantizeRoutingRankingMetric(delta.ace_delta);
    key.overflow_percent =
        quantizeRoutingRankingMetric(delta.overflow_percent_delta);
    key.overflow =
        quantizeRoutingRankingMetric(delta.total_overflow_delta);
    key.access_worst = quantizeRoutingRankingMetric(
        delta.physical_access_worst_utilization_delta);
    key.access_hotspots = quantizeRoutingRankingMetric(
        delta.physical_access_overfull_cell_delta);
    key.access_excess = quantizeRoutingRankingMetric(
        delta.physical_access_total_excess_delta);
    key.access_energy = quantizeRoutingRankingMetric(
        delta.physical_access_convex_energy_delta);
    key.wire = quantizeRoutingRankingMetric(
        routingCandidateCostDeltaForStage(delta, stage));
    key.history = quantizeRoutingRankingMetric(
        routingCandidateHistoryDeltaForStage(delta, stage));
    key.hbt_official =
        quantizeRoutingRankingMetric(delta.hbt_official_excess_delta);
    key.via = quantizeRoutingRankingMetric(delta.via_resource_delta);
    key.hbt = quantizeRoutingRankingMetric(
        delta.local_hbt_potential_delta);
    return key;
}

inline RoutingCandidateDecision evaluateRoutingCandidate(
    const RoutingCandidateDelta& delta,
    const RoutingCandidateEvidence& evidence,
    const RoutingCandidatePolicy& policy,
    double tolerance = 1.0e-9) {
    RoutingCandidateDecision out;
    tolerance = std::max(0.0, tolerance);
    out.ranking_key = makeRoutingCandidateRankingKey(
        delta, policy.stage, policy.intent,
        false, false, false, false, false);
    if (!finiteCandidateDelta(delta)) {
        out.reason = CandidateRejectReason::InvalidNumber;
        return out;
    }
    if (!delta.legal) {
        out.reason = CandidateRejectReason::IllegalGeometry;
        return out;
    }
    if (!evidence.connectivity_satisfied) {
        out.reason = CandidateRejectReason::ConnectivityIncomplete;
        return out;
    }
    if (delta.zero_capacity_delta > tolerance) {
        out.reason = CandidateRejectReason::ZeroCapacity;
        return out;
    }
    if (evidence.hbt_site_feasibility_known &&
        !evidence.hbt_site_feasible) {
        out.reason = CandidateRejectReason::HbtCapacity;
        return out;
    }
    if (policy.enforce_hbt_resource_slack &&
        delta.local_hbt_potential_delta >
            policy.hbt_resource_slack + tolerance) {
        out.reason = CandidateRejectReason::HbtCapacity;
        return out;
    }
    if (policy.enforce_via_resource_slack &&
        delta.via_resource_delta > policy.via_resource_slack + tolerance) {
        out.reason = CandidateRejectReason::ViaRisk;
        return out;
    }
    if (policy.require_physical_access_non_regression &&
        (!delta.physical_access_delta_available ||
         delta.physical_access_new_overfull_cells > 0 ||
         delta.physical_access_worst_utilization_delta > tolerance ||
         delta.physical_access_total_excess_delta > tolerance ||
         delta.physical_access_convex_energy_delta > tolerance)) {
        out.reason = CandidateRejectReason::AccessRisk;
        return out;
    }

    // Connectivity is a feasibility intent, not an optimization loophole: all
    // legality and hard-resource checks above still apply.  Objective guards
    // are intentionally skipped because a disconnected before-image is not a
    // valid result to preserve.
    if (policy.intent == CandidateIntent::RequiredConnectivity) {
        out.accepted = true;
        out.reason = CandidateRejectReason::None;
        out.ranking_key = makeRoutingCandidateRankingKey(
            delta, policy.stage, policy.intent,
            false, false, false, false, false);
        return out;
    }

    if (delta.total_overflow_delta >
        policy.total_overflow_slack + tolerance) {
        out.reason = CandidateRejectReason::TotalOverflowRegression;
        return out;
    }
    if (policy.require_strict_total_overflow_improvement &&
        !(delta.total_overflow_delta < -tolerance)) {
        out.reason = CandidateRejectReason::NoObjectiveProgress;
        return out;
    }
    if (policy.require_max_non_regression &&
        (delta.max_ratio_delta > tolerance ||
         evidence.creates_worse_max_pressure)) {
        out.reason = CandidateRejectReason::MaxRegression;
        return out;
    }

    if (policy.stage == CandidateStage::CaRsmt &&
        policy.ca_rsmt_symmetric_bounds) {
        const double ca_cost_delta =
            routingCandidateCostDeltaForStage(delta, policy.stage);
        out.max_progress =
            delta.max_pressure_delta < -tolerance &&
            ca_cost_delta <= policy.wire_cost_slack + tolerance;
        out.wire_progress =
            ca_cost_delta < -tolerance &&
            delta.max_pressure_delta <= policy.max_pressure_slack + tolerance;
    } else {
        const double stage_cost_delta =
            routingCandidateCostDeltaForStage(delta, policy.stage);
        const double stage_history_price_delta =
            routingCandidateHistoryDeltaForStage(delta, policy.stage);
        out.max_progress =
            (delta.max_ratio_delta < -tolerance ||
             delta.max_pressure_delta < -tolerance) &&
            (!policy.require_target_touch || evidence.touches_target) &&
            (!policy.gate_max_improvement_by_ace ||
             delta.ace_delta <=
                 policy.max_improvement_ace_slack + tolerance);

        const bool secondary_evidence_ok =
            !policy.reject_new_hotspot_for_secondary ||
            !evidence.creates_new_hotspot;
        const bool physical_ace_available =
            policy.stage == CandidateStage::PhysicalPattern ||
            policy.stage == CandidateStage::Maze;
        out.ace_progress = policy.allow_ace_improvement &&
            physical_ace_available && secondary_evidence_ok &&
            delta.ace_delta < -tolerance &&
            delta.total_overflow_delta <=
                policy.ace_total_overflow_slack + tolerance;
        out.overflow_progress = policy.allow_overflow_improvement &&
            secondary_evidence_ok &&
            (delta.total_overflow_delta < -tolerance ||
             delta.overflow_percent_delta < -tolerance);
        out.wire_progress = policy.allow_stage_cost_improvement &&
            secondary_evidence_ok &&
            stage_cost_delta < -tolerance;
        out.history_progress = policy.allow_history_improvement &&
            policy.stage != CandidateStage::CaRsmt &&
            secondary_evidence_ok &&
            stage_history_price_delta < -tolerance;
        out.physical_access_progress =
            policy.allow_physical_access_improvement &&
            delta.physical_access_delta_available &&
            delta.physical_access_new_overfull_cells == 0 &&
            delta.physical_access_worst_utilization_delta <= tolerance &&
            delta.physical_access_total_excess_delta <= tolerance &&
            delta.physical_access_convex_energy_delta <= tolerance &&
            (delta.physical_access_total_excess_delta < -tolerance ||
             delta.physical_access_convex_energy_delta < -tolerance ||
             delta.physical_access_improved_buckets > 0);
    }

    if (policy.stage == CandidateStage::CaRsmt ||
        policy.stage == CandidateStage::AbstractPattern) {
        out.ace_progress = false;
    }

    out.ranking_key = makeRoutingCandidateRankingKey(
        delta, policy.stage, policy.intent, out.max_progress,
        out.ace_progress, out.overflow_progress, out.wire_progress,
        out.history_progress);

    const bool max_progress_can_accept =
        (!physicalReplacementStage(policy.stage) ||
         policy.allow_max_gcell_improvement) &&
        out.max_progress;
    if (policy.require_target_touch) {
        if (!evidence.touches_target) {
            out.reason = CandidateRejectReason::TargetNotTouched;
            return out;
        }
        out.accepted_by_max_gcell = max_progress_can_accept;
        out.accepted = out.accepted_by_max_gcell;
    } else {
        out.accepted_by_max_gcell = max_progress_can_accept;
        out.accepted_by_ace = out.ace_progress;
        out.accepted_by_overflow = out.overflow_progress;
        out.accepted_by_wire = out.wire_progress;
        out.accepted_by_history = out.history_progress;
        out.accepted_by_physical_access = out.physical_access_progress;
        out.accepted = out.accepted_by_max_gcell || out.accepted_by_ace ||
                       out.accepted_by_overflow || out.accepted_by_wire ||
                       out.accepted_by_history ||
                       out.accepted_by_physical_access;
    }
    if (out.accepted) {
        out.reason = CandidateRejectReason::None;
    } else if (evidence.creates_new_hotspot &&
               policy.reject_new_hotspot_for_secondary) {
        out.reason = CandidateRejectReason::NewHotspot;
    } else {
        out.reason = CandidateRejectReason::NoObjectiveProgress;
    }
    return out;
}

// Transitional overload for Maze/cleanup callers that have not yet split raw
// evidence from numerical deltas.  Legacy progress booleans cannot accept a
// candidate; max_progress is translated only into target-touch evidence.
inline RoutingCandidateDecision evaluateRoutingCandidate(
    const RoutingCandidateDelta& delta,
    const RoutingCandidatePolicy& policy,
    double tolerance = 1.0e-9) {
    RoutingCandidateEvidence evidence;
    evidence.touches_target = delta.max_progress;
    evidence.creates_worse_max_pressure =
        delta.creates_worse_max_pressure;
    return evaluateRoutingCandidate(delta, evidence, policy, tolerance);
}

inline bool routingCandidateDecisionsEqual(
    const RoutingCandidateDecision& lhs,
    const RoutingCandidateDecision& rhs) {
    return lhs.accepted == rhs.accepted && lhs.reason == rhs.reason &&
           lhs.max_progress == rhs.max_progress &&
           lhs.ace_progress == rhs.ace_progress &&
           lhs.overflow_progress == rhs.overflow_progress &&
           lhs.wire_progress == rhs.wire_progress &&
           lhs.history_progress == rhs.history_progress &&
           lhs.accepted_by_max_gcell == rhs.accepted_by_max_gcell &&
           lhs.accepted_by_ace == rhs.accepted_by_ace &&
           lhs.accepted_by_overflow == rhs.accepted_by_overflow &&
           lhs.accepted_by_wire == rhs.accepted_by_wire &&
           lhs.accepted_by_history == rhs.accepted_by_history &&
           lhs.ranking_key == rhs.ranking_key;
}

inline bool auditedMetricHasClass(
    const AuditedMetric& metric,
    MetricClass expected) {
    return metric.metric_class == expected &&
           (!metric.available || std::isfinite(metric.value));
}

inline bool validReplacementMetricProvenance(
    const ReplacementMetricDelta& delta) {
    return auditedMetricHasClass(
               delta.total_overflow, MetricClass::AuthoritativeGrtDelta) &&
           auditedMetricHasClass(
               delta.max_gcell, MetricClass::AuthoritativeGrtDelta) &&
           auditedMetricHasClass(delta.ace, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.wirelength, MetricClass::AuthoritativeGrtDelta) &&
           auditedMetricHasClass(
               delta.wire_marginal_proxy, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.ordinary_via_count,
               MetricClass::AuthoritativeGrtDelta) &&
           auditedMetricHasClass(
               delta.ordinary_via_shadow_lower,
               MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.ordinary_via_shadow_upper,
               MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.ordinary_via_soft_capacity,
               MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.ordinary_via_drt_proxy,
               MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.ordinary_via_units,
               MetricClass::AuthoritativeGrtDelta) &&
           auditedMetricHasClass(
               delta.ordinary_via_proxy, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_units, MetricClass::AuthoritativeGrtDelta) &&
           auditedMetricHasClass(
               delta.hbt_local_proxy, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_over_30_percent,
               MetricClass::AuthoritativeGrtDelta) &&
           auditedMetricHasClass(
               delta.hbt_opportunity_delta, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_access_wire_delta, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_ordinary_via_shadow_delta,
               MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_ordinary_via_soft_delta,
               MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_site_scarcity_delta, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_timing_delta, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.hbt_drt_proxy_delta, MetricClass::SoftProxyDelta) &&
           auditedMetricHasClass(
               delta.timing_proxy, MetricClass::SoftProxyDelta);
}

inline RoutingCandidateDecision makeAuditRejection(
    const RoutingCandidateAuditInput& input,
    CandidateRejectReason reason) {
    RoutingCandidateDecision out;
    out.reason = reason;
    out.ranking_key = makeRoutingCandidateRankingKey(
        input.current_delta, input.current_policy.stage,
        input.current_policy.intent,
        false, false, false, false, false);
    return out;
}

inline CandidateRejectReason typedHardFeasibilityRejectReason(
    const RoutingCandidateAuditInput& input,
    double tolerance) {
    if (!finiteCandidateDelta(input.current_delta) ||
        !validReplacementMetricProvenance(input.replacement) ||
        !input.search.valid())
        return CandidateRejectReason::InvalidNumber;
    if (!input.current_delta.legal || !input.hard.legal_geometry)
        return CandidateRejectReason::IllegalGeometry;
    if (!input.current_evidence.connectivity_satisfied ||
        !input.hard.connected)
        return CandidateRejectReason::ConnectivityIncomplete;
    if (input.current_delta.zero_capacity_delta > tolerance ||
        input.hard.zero_capacity_addition)
        return CandidateRejectReason::ZeroCapacity;
    if (input.hard.hbt_site_feasibility_known &&
        input.hard.hbt_site_overflow)
        return CandidateRejectReason::HbtCapacity;
    if (input.current_policy.enforce_via_resource_slack &&
        input.current_delta.via_resource_delta >
            input.current_policy.via_resource_slack + tolerance)
        return CandidateRejectReason::ViaRisk;
    return CandidateRejectReason::None;
}

// Counterfactual only: authoritative total overflow owns the first comparison.
// Other exact GRT fields break an epsilon tie lexicographically.  Soft proxies
// and search distance never create acceptance in this policy.
inline RoutingCandidateDecision evaluateTotalOverflowFirstCounterfactual(
    const RoutingCandidateAuditInput& input,
    double tolerance = 1.0e-9) {
    tolerance = std::max(0.0, tolerance);
    const CandidateRejectReason hard_reason =
        typedHardFeasibilityRejectReason(input, tolerance);
    if (hard_reason != CandidateRejectReason::None)
        return makeAuditRejection(input, hard_reason);

    RoutingCandidateDecision out;
    out.ranking_key = makeRoutingCandidateRankingKey(
        input.current_delta, input.current_policy.stage,
        input.current_policy.intent,
        false, false, false, false, false);
    if (input.current_policy.intent == CandidateIntent::RequiredConnectivity) {
        out.accepted = true;
        out.reason = CandidateRejectReason::None;
        return out;
    }

    const double tof = input.replacement.total_overflow.available
        ? input.replacement.total_overflow.value
        : input.current_delta.total_overflow_delta;
    const double epsilon = std::max(0.0, input.total_overflow_epsilon);
    if (tof > epsilon + tolerance) {
        out.reason = CandidateRejectReason::TotalOverflowRegression;
        return out;
    }
    if (tof < -tolerance) {
        out.accepted = true;
        out.overflow_progress = true;
        out.reason = CandidateRejectReason::None;
        return out;
    }

    struct ExactTieMetric {
        const AuditedMetric* metric;
        CandidateRejectReason regression_reason;
        int progress_kind;
    };
    const ExactTieMetric tie_metrics[] = {
        {&input.replacement.max_gcell,
         CandidateRejectReason::MaxRegression, 0},
        {&input.replacement.wirelength,
         CandidateRejectReason::NoObjectiveProgress, 1},
        {&input.replacement.ordinary_via_units,
         CandidateRejectReason::NoObjectiveProgress, 2},
        {&input.replacement.hbt_over_30_percent,
         CandidateRejectReason::NoObjectiveProgress, 2},
    };
    for (const ExactTieMetric& entry : tie_metrics) {
        if (!entry.metric->available) continue;
        if (entry.metric->value < -tolerance) {
            out.accepted = true;
            out.max_progress = entry.progress_kind == 0;
            out.wire_progress = entry.progress_kind == 1;
            out.history_progress = entry.progress_kind == 2;
            out.reason = CandidateRejectReason::None;
            return out;
        }
        if (entry.metric->value > tolerance) {
            out.reason = entry.regression_reason;
            return out;
        }
    }
    out.reason = CandidateRejectReason::NoObjectiveProgress;
    return out;
}

inline RoutingCandidateAuditResult evaluateRoutingCandidateAudit(
    const RoutingCandidateAuditInput& input,
    double tolerance = 1.0e-9) {
    RoutingCandidateAuditResult out;
    out.verdicts.current = evaluateRoutingCandidate(
        input.current_delta, input.current_evidence,
        input.current_policy, tolerance);

    RoutingCandidatePolicy no_max_policy = input.current_policy;
    no_max_policy.require_target_touch = false;
    no_max_policy.require_max_non_regression = false;
    no_max_policy.allow_max_gcell_improvement = false;
    out.verdicts.no_max_gcell_gate = evaluateRoutingCandidate(
        input.current_delta, input.current_evidence,
        no_max_policy, tolerance);

    RoutingCandidatePolicy no_via_mix_policy = input.current_policy;
    no_via_mix_policy.via_resource_weight = 0.0;
    out.verdicts.no_repeated_via_mixing = evaluateRoutingCandidate(
        input.current_delta, input.current_evidence,
        no_via_mix_policy, tolerance);

    RoutingCandidateDelta hard_hbt_delta = input.current_delta;
    hard_hbt_delta.local_hbt_potential_delta = 0.0;
    if (input.hard.hbt_site_feasibility_known &&
        input.hard.hbt_site_overflow) {
        out.verdicts.hard_hbt_only =
            makeAuditRejection(input, CandidateRejectReason::HbtCapacity);
    } else {
        out.verdicts.hard_hbt_only = evaluateRoutingCandidate(
            hard_hbt_delta, input.current_evidence,
            input.current_policy, tolerance);
    }

    out.verdicts.total_overflow_first_epsilon =
        evaluateTotalOverflowFirstCounterfactual(input, tolerance);
    out.search_distance_available = input.search.available();
    out.via_units_available = input.replacement.ordinary_via_units.available;
    out.hbt_units_available = input.replacement.hbt_units.available;
    out.hbt_site_feasibility_known =
        input.hard.hbt_site_feasibility_known;
    out.hbt_search_hint_available = input.search.hbt_search_hint.available;
    return out;
}

#endif  // F3DGR_ABSTRACT_ROUTE_CANDIDATE_EVALUATION_PART

#if defined(F3DGR_ABSTRACT_ROUTE_CA_RSMT_ACCEPTANCE_PART)
// CA-RSMT symmetric acceptance adapter.
// Section 3.1 CA-RSMT adapter.  The evaluator owns the numerical verdict while
// these policy bounds preserve the paper's symmetric epsilon semantics.
inline bool caRsmtAcceptsCandidate(
    double seed_pressure,
    double candidate_pressure,
    double seed_cost,
    double candidate_cost,
    double epsilon_pressure = 0.02,
    double epsilon_cost = 0.05,
    double comparison_tolerance = 1.0e-6) {
    RoutingCandidateDelta delta;
    delta.legal = std::isfinite(seed_pressure) &&
                  std::isfinite(candidate_pressure) &&
                  std::isfinite(seed_cost) &&
                  std::isfinite(candidate_cost) &&
                  seed_pressure >= 0.0 && candidate_pressure >= 0.0 &&
                  seed_cost >= 0.0 && candidate_cost >= 0.0 &&
                  epsilon_pressure >= 0.0 && epsilon_cost >= 0.0;
    delta.max_pressure_delta = candidate_pressure - seed_pressure;
    delta.ca_rsmt_projected_cost_delta = candidate_cost - seed_cost;

    RoutingCandidateEvidence evidence;
    evidence.touches_target = true;
    RoutingCandidatePolicy policy;
    policy.stage = CandidateStage::CaRsmt;
    policy.intent = CandidateIntent::Improvement;
    policy.allow_ace_improvement = false;
    policy.allow_overflow_improvement = false;
    policy.allow_history_improvement = false;
    policy.ca_rsmt_symmetric_bounds = true;
    policy.max_pressure_slack = epsilon_pressure * seed_pressure;
    policy.wire_cost_slack = epsilon_cost * seed_cost;
    return evaluateRoutingCandidate(
               delta, evidence, policy, comparison_tolerance).accepted;
}

#endif  // F3DGR_ABSTRACT_ROUTE_CA_RSMT_ACCEPTANCE_PART

#if defined(F3DGR_ABSTRACT_ROUTE_HOST_CONSTRUCTION_MAPS_PART)
// Construction counters and abstract die resource maps.
static inline int three_d_abstract_gidx_host(int die, int x, int y) {
    if (die < 0 || die >= three_d_abstract_die_count) return -1;
    if (x < 0 || x >= MAX_X || y < 0 || y >= three_d_abstract_gcell_y) return -1;
    return die * MAX_X * three_d_abstract_gcell_y + x * three_d_abstract_gcell_y + y;
}

static inline void reset_three_d_construction_counters_host() {
    three_d_hbt_edge_reserved_total = 0.0;
    three_d_hbt_candidate_net_count = 0;
    three_d_hbt_candidate_selected_count = 0;
    three_d_decomp_net_count = 0;
    three_d_decomp_multi_die_net_count = 0;
    three_d_decomp_single_die_escape_net_count = 0;
    three_d_decomp_single_die_lifted_edge_count = 0;
    three_d_decomp_die_local_tree_count = 0;
    three_d_decomp_hbt_bridge_plan_count = 0;
    ch_rsmt_topology_candidate_count = 0;
    ch_rsmt_ca_selected_net_count = 0;
    three_d_abstract_reserved_segments = 0;
    three_d_abstract_reserved_paths = 0;
    three_d_abstract_selected_l = 0;
    three_d_abstract_selected_z = 0;
    three_d_abstract_selected_3bend = 0;
    three_d_abstract_rsmt_edges = 0;
    three_d_abstract_hbt_attach_edges = 0;
    three_d_abstract_hbt_detour_edges = 0;
    three_d_abstract_rsmt_cost = 0.0;
    three_d_abstract_hbt_attach_cost = 0.0;
    three_d_abstract_hbt_detour_cost = 0.0;
    three_d_layer_assignment_net_count = 0;
    three_d_layer_assignment_feasible_count = 0;
    three_d_layer_assignment_fallback_count = 0;
    three_d_layer_assignment_assigned_nodes = 0;
    three_d_layer_assignment_paired_hbt_nodes = 0;
    three_d_layer_assignment_bottom_nodes = 0;
    three_d_layer_assignment_top_nodes = 0;
    three_d_die_local_assignment_net_count = 0;
    three_d_die_local_assignment_feasible_count = 0;
    three_d_die_local_assignment_fallback_count = 0;
    three_d_die_local_assignment_components = 0;
    three_d_die_local_assignment_boundary_stitches = 0;
    three_d_die_local_problem_net_count = 0;
    three_d_die_local_problem_bottom_terminals = 0;
    three_d_die_local_problem_top_terminals = 0;
    three_d_die_local_problem_bottom_hbt_boundaries = 0;
    three_d_die_local_problem_top_hbt_boundaries = 0;
    three_d_die_local_problem_bottom_edges = 0;
    three_d_die_local_problem_top_edges = 0;
    three_d_abstract_rsmt_edges = 0;
    three_d_abstract_hbt_attach_edges = 0;
    three_d_abstract_hbt_detour_edges = 0;
    three_d_abstract_rsmt_cost = 0.0;
    three_d_abstract_hbt_attach_cost = 0.0;
    three_d_abstract_hbt_detour_cost = 0.0;
    three_d_layer_assignment_net_count = 0;
    three_d_layer_assignment_feasible_count = 0;
    three_d_layer_assignment_fallback_count = 0;
    three_d_layer_assignment_assigned_nodes = 0;
    three_d_layer_assignment_paired_hbt_nodes = 0;
    three_d_layer_assignment_bottom_nodes = 0;
    three_d_layer_assignment_top_nodes = 0;
    three_d_die_local_assignment_net_count = 0;
    three_d_die_local_assignment_feasible_count = 0;
    three_d_die_local_assignment_fallback_count = 0;
    three_d_die_local_assignment_components = 0;
    three_d_die_local_assignment_boundary_stitches = 0;
    three_d_die_local_problem_net_count = 0;
    three_d_die_local_problem_bottom_terminals = 0;
    three_d_die_local_problem_top_terminals = 0;
    three_d_die_local_problem_bottom_hbt_boundaries = 0;
    three_d_die_local_problem_top_hbt_boundaries = 0;
    three_d_die_local_problem_bottom_edges = 0;
    three_d_die_local_problem_top_edges = 0;
}

static inline void ensure_three_d_abstract_maps_host() {
    if (!three_d_enabled || three_d_layer_to_die == nullptr || L <= 0 ||
        MAX_X <= 0 || MAX_Y <= 0)
        return;
    int max_die = 0;
    for (int l = 0; l < L; ++l) max_die = max(max_die, three_d_layer_to_die[l]);
    int die_count = max_die + 1;
    int gcell_y = max(1, canonical_grid_y());
    size_t want = (size_t)die_count * (size_t)MAX_X * (size_t)gcell_y;
    if ((int)three_d_abstract_die_count == die_count &&
        three_d_abstract_gcell_y == gcell_y &&
        three_d_abstract_die_capacity.size() == want &&
        three_d_abstract_die_demand.size() == want)
        return;

    three_d_abstract_die_count = die_count;
    three_d_abstract_gcell_y = gcell_y;
    three_d_abstract_die_capacity.assign(want, 0.0);
    three_d_abstract_die_demand.assign(want, 0.0);
    three_d_abstract_reserved_segments = 0;
    three_d_abstract_reserved_paths = 0;
    three_d_abstract_selected_l = 0;
    three_d_abstract_selected_z = 0;
    three_d_abstract_selected_3bend = 0;
    three_d_abstract_rsmt_edges = 0;
    three_d_abstract_hbt_attach_edges = 0;
    three_d_abstract_hbt_detour_edges = 0;
    three_d_abstract_rsmt_cost = 0.0;
    three_d_abstract_hbt_attach_cost = 0.0;
    three_d_abstract_hbt_detour_cost = 0.0;
    three_d_layer_assignment_net_count = 0;
    three_d_layer_assignment_feasible_count = 0;
    three_d_layer_assignment_fallback_count = 0;
    three_d_layer_assignment_assigned_nodes = 0;
    three_d_layer_assignment_paired_hbt_nodes = 0;
    three_d_layer_assignment_bottom_nodes = 0;
    three_d_layer_assignment_top_nodes = 0;
    three_d_die_local_assignment_net_count = 0;
    three_d_die_local_assignment_feasible_count = 0;
    three_d_die_local_assignment_fallback_count = 0;
    three_d_die_local_assignment_components = 0;
    three_d_die_local_assignment_boundary_stitches = 0;
    three_d_die_local_problem_net_count = 0;
    three_d_die_local_problem_bottom_terminals = 0;
    three_d_die_local_problem_top_terminals = 0;
    three_d_die_local_problem_bottom_hbt_boundaries = 0;
    three_d_die_local_problem_top_hbt_boundaries = 0;
    three_d_die_local_problem_bottom_edges = 0;
    three_d_die_local_problem_top_edges = 0;
    for (int l = 0; l < L; ++l) {
        int die = three_d_layer_to_die[l];
        if (die < 0 || die >= die_count) continue;
        int l_db = l + 1;
        for (int x = 0; x < layer_X[l]; ++x) {
            for (int y = 0; y < layer_Y[l]; ++y) {
                int gidx = three_d_abstract_gidx_host(die, x, y);
                if (gidx < 0 || gidx >= (int)three_d_abstract_die_capacity.size())
                    continue;
                double cap = 0.0;
                if (l_db >= 0 && l_db < (int)db::capacity.size() &&
                    x < (int)db::capacity[l_db].size() &&
                    y < (int)db::capacity[l_db][x].size())
                    cap = max(0.0, (double)db::capacity[l_db][x][y]);
                three_d_abstract_die_capacity[gidx] += cap;
	        }
	    }
		}
	}

#endif  // F3DGR_ABSTRACT_ROUTE_HOST_CONSTRUCTION_MAPS_PART

#if defined(F3DGR_ABSTRACT_ROUTE_HOST_PATTERN_COSTS_PART)
// Construction reset and abstract pattern cost evaluation.
static inline void reset_three_d_construction_state_host() {
    reset_three_d_construction_counters_host();
    if (three_d_hbt_edge_reserved != nullptr && TOTAL_GRID_SIZE > 0) {
        hostMemset(three_d_hbt_edge_reserved, 0, sizeof(float) * TOTAL_GRID_SIZE);
        hostSynchronize();
    }
    ensure_three_d_abstract_maps_host();
    if (!three_d_abstract_die_demand.empty())
        fill(three_d_abstract_die_demand.begin(), three_d_abstract_die_demand.end(), 0.0);
}

static inline double three_d_abstract_cell_pressure_host(int die, int x, int y,
                                                        double extra_demand) {
    ensure_three_d_abstract_maps_host();
    int gidx = three_d_abstract_gidx_host(die, x, y);
    if (gidx < 0 || gidx >= (int)three_d_abstract_die_capacity.size())
        return 1000.0;
    double cap = three_d_abstract_die_capacity[gidx];
    if (cap <= 0.001) return 1000.0 + 50.0 * max(0.0, extra_demand);
    double before = max(0.0, three_d_abstract_die_demand[gidx]);
    double after = before + max(0.0, extra_demand);
    double util = after / cap;
    double over = max(0.0, after - cap);
    return 1.0 + 2.0 * util * util + 25.0 * over * over;
}

static inline double three_d_abstract_fast_connection_cost_host(
    int die,
    int x0,
    int y0,
    int x1,
    int y1,
    double demand_units) {
    if (die < 0) return 0.0;
    int len = abs(x1 - x0) + abs(y1 - y0);
    if (len <= 0) return 0.0;
    int mx = (x0 + x1) / 2;
    int my = (y0 + y1) / 2;
    double p0 = three_d_abstract_cell_pressure_host(die, x0, y0, demand_units);
    double p1 = three_d_abstract_cell_pressure_host(die, x1, y1, demand_units);
    double pm = three_d_abstract_cell_pressure_host(die, mx, my, demand_units);
    return (double)len * (p0 + p1 + pm) / 3.0;
}

static inline double three_d_abstract_segment_cost_host(
    int die,
    int x0,
    int y0,
    int x1,
    int y1,
    double demand_units,
    bool reserve) {
    if (die < 0) return 0.0;
    if (x0 == x1 && y0 == y1) return 0.0;
    if (x0 != x1 && y0 != y1) return 1.0e9;
    int len = abs(x1 - x0) + abs(y1 - y0);
    if (len <= 0) return 0.0;
    double cost = 0.0;
    if (x0 != x1) {
        int step = x1 > x0 ? 1 : -1;
        // A committed coarse path publishes every unit edge exactly once.
        // Sampling remains a search-cost acceleration only; using weighted
        // samples in the authoritative reserve image changes which resource
        // owns demand and breaks signed replay.
        int sample_stride = reserve ? 1 : max(1, len / 32);
        double sampled_pressure = 0.0;
        for (int off = 0; off < len; off += sample_stride) {
            int cx = step > 0 ? x0 + off : x0 - off - 1;
            double weight = (double)min(sample_stride, len - off);
            if (cx < 0 || cx >= MAX_X || y0 < 0 || y0 >= three_d_abstract_gcell_y)
                continue;
            if (reserve) {
                int gidx = three_d_abstract_gidx_host(die, cx, y0);
                if (gidx >= 0 && gidx < (int)three_d_abstract_die_demand.size())
                    three_d_abstract_die_demand[gidx] += demand_units * weight;
                three_d_abstract_reserved_segments += (unsigned long long)weight;
            } else {
                sampled_pressure +=
                    weight * three_d_abstract_cell_pressure_host(die, cx, y0, demand_units);
            }
        }
        if (!reserve) cost += sampled_pressure;
    } else {
        int step = y1 > y0 ? 1 : -1;
        int sample_stride = reserve ? 1 : max(1, len / 32);
        double sampled_pressure = 0.0;
        for (int off = 0; off < len; off += sample_stride) {
            int cy = step > 0 ? y0 + off : y0 - off - 1;
            double weight = (double)min(sample_stride, len - off);
            if (x0 < 0 || x0 >= MAX_X || cy < 0 || cy >= three_d_abstract_gcell_y)
                continue;
            if (reserve) {
                int gidx = three_d_abstract_gidx_host(die, x0, cy);
                if (gidx >= 0 && gidx < (int)three_d_abstract_die_demand.size())
                    three_d_abstract_die_demand[gidx] += demand_units * weight;
                three_d_abstract_reserved_segments += (unsigned long long)weight;
            } else {
                sampled_pressure +=
                    weight * three_d_abstract_cell_pressure_host(die, x0, cy, demand_units);
            }
        }
        if (!reserve) cost += sampled_pressure;
    }
    return reserve ? (double)len : cost;
}

static inline double three_d_abstract_polyline_cost_host(
    int die,
    const vector<pair<int, int>> &points,
    double demand_units,
    bool reserve) {
    double cost = 0.0;
    for (int i = 0; i + 1 < (int)points.size(); ++i) {
        cost += three_d_abstract_segment_cost_host(
            die, points[i].first, points[i].second,
            points[i + 1].first, points[i + 1].second,
            demand_units, reserve);
    }
    if (reserve && points.size() > 1) three_d_abstract_reserved_paths++;
    return cost;
}

static inline void three_d_abstract_add_candidate_path_host(
    vector<vector<pair<int, int>>> &paths,
    vector<pair<int, int>> path,
    int die) {
    if (path.size() < 2) return;
    for (auto &p : path) {
        p.first = max(0, min(MAX_X - 1, p.first));
        p.second = max(0, min(three_d_abstract_gcell_y - 1, p.second));
    }
    bool changed = false;
    vector<pair<int, int>> compact;
    compact.reserve(path.size());
    for (const auto &p : path) {
        if (compact.empty() || compact.back() != p)
            compact.push_back(p);
    }
    if (compact.size() < 2) return;
    for (int i = 0; i + 1 < (int)compact.size(); ++i) {
        if (compact[i].first != compact[i + 1].first &&
            compact[i].second != compact[i + 1].second) {
            changed = true;
            break;
        }
    }
    if (changed) return;
    for (const auto &old : paths)
        if (old == compact) return;
    (void)die;
    paths.push_back(std::move(compact));
}

static inline double three_d_abstract_best_pattern_cost_host(
    int die,
    int x0,
    int y0,
    int x1,
    int y1,
    double demand_units,
    bool reserve,
    int *pattern_kind,
    vector<pair<int, int>> *selected_path = nullptr) {
    ensure_three_d_abstract_maps_host();
    if (pattern_kind != nullptr) *pattern_kind = 0;
    if (selected_path != nullptr) selected_path->clear();
    if (die < 0 || (x0 == x1 && y0 == y1)) return 0.0;
    vector<vector<pair<int, int>>> paths[3];
    three_d_abstract_add_candidate_path_host(paths[0], {{x0, y0}, {x1, y0}, {x1, y1}}, die);
    three_d_abstract_add_candidate_path_host(paths[0], {{x0, y0}, {x0, y1}, {x1, y1}}, die);

    const int offsets[] = {-48, -24, -12, 12, 24, 48};
    int midx = (x0 + x1) / 2;
    int midy = (y0 + y1) / 2;
    three_d_abstract_add_candidate_path_host(paths[1], {{x0, y0}, {midx, y0}, {midx, y1}, {x1, y1}}, die);
    three_d_abstract_add_candidate_path_host(paths[1], {{x0, y0}, {x0, midy}, {x1, midy}, {x1, y1}}, die);
    for (int off : offsets) {
        three_d_abstract_add_candidate_path_host(paths[1], {{x0, y0}, {midx + off, y0}, {midx + off, y1}, {x1, y1}}, die);
        three_d_abstract_add_candidate_path_host(paths[1], {{x0, y0}, {x0, midy + off}, {x1, midy + off}, {x1, y1}}, die);
        three_d_abstract_add_candidate_path_host(paths[2], {{x0, y0}, {midx + off, y0}, {midx + off, midy}, {x1, midy}, {x1, y1}}, die);
        three_d_abstract_add_candidate_path_host(paths[2], {{x0, y0}, {midx, y0}, {midx, midy + off}, {x1, midy + off}, {x1, y1}}, die);
    }

    double best_cost = 1.0e100;
    int best_kind = 0;
    int best_idx = -1;
    for (int kind = 0; kind < 3; ++kind) {
        double complexity = kind == 0 ? 0.0 : (kind == 1 ? 3.0 : 7.0);
        for (int i = 0; i < (int)paths[kind].size(); ++i) {
            double cost = three_d_abstract_polyline_cost_host(
                die, paths[kind][i], demand_units, false) + complexity;
            if (cost < best_cost) {
                best_cost = cost;
                best_kind = kind;
                best_idx = i;
            }
        }
    }
    if (reserve && best_kind >= 0 && best_idx >= 0) {
        three_d_abstract_polyline_cost_host(
            die, paths[best_kind][best_idx], demand_units, true);
        if (best_kind == 0) three_d_abstract_selected_l++;
        else if (best_kind == 1) three_d_abstract_selected_z++;
        else three_d_abstract_selected_3bend++;
    }
    if (selected_path != nullptr && best_kind >= 0 && best_idx >= 0)
        *selected_path = paths[best_kind][best_idx];
    if (pattern_kind != nullptr) *pattern_kind = best_kind;
    return best_cost >= 1.0e90 ? 0.0 : best_cost;
}


#endif  // F3DGR_ABSTRACT_ROUTE_HOST_PATTERN_COSTS_PART
