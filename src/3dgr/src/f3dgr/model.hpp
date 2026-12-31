#pragma once

#include "frozen_route_footprint.hpp"
#include "runtime_diagnostics.hpp"

// FLUTE 的拓扑值类型和公共函数声明。实现位于 model.cpp；路由主体只依赖
// 这些稳定声明，不再在每个包含 model.hpp 的翻译单元中重新解析 FLUTE。
namespace flute {
using DType = int;
struct Branch {
  DType x, y;
  int n;
};
struct Tree {
  int deg;
  DType length;
  Branch* branch;
};
void readLUT(const char* powv, const char* post);
Tree flute(int d, DType* x, DType* y, int acc);
Tree flutes_LD(int d, DType* xs, DType* ys, int* s);
Tree flutes_MD(int d, DType* xs, DType* ys, int* s, int acc);
Tree flutes_RDP(int d, DType* xs, DType* ys, int* s, int acc);
}  // namespace flute

// 只读几何值接口；实现位于 model.cpp，不拥有任何路由资源状态。
namespace f3dgr::route_geometry {
struct Coordinate {
  int layer = -1;
  int x = -1;
  int y = -1;
};
bool coversNode(const Coordinate& a,
                const Coordinate& b,
                const Coordinate& node);
}  // namespace f3dgr::route_geometry

#ifdef F3DGR_MODEL_FLUTE_IMPLEMENTATION
// model.cpp 只需要上面的 FLUTE API，不展开其余路由聚合实现。
#else

// Host-runtime timing and diagnostics are implemented by integration.hpp.
// Keep declarations here because reporting.hpp is expanded before the
// historical integration include below.
double elapsed_time();
int mygr_cpu_worker_count(int requested = 0);
bool route_deadline_enabled();
double route_time_remaining_sec(double reserve_sec = 0.0);
bool route_deadline_reached(double reserve_sec = 0.0);
void print_host_memory_usage();

// model 模块：按旧版 include 顺序承载基础数据和路由实现；本轮只改变文件边界。
#define F3DGR_MODEL_BUILD
#include "reporting.hpp"
#undef F3DGR_MODEL_BUILD
// 聚合头保留旧代码的诊断级别，避免测试目标的 -Werror 把历史警告当成重构错误。
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-compare"
#pragma GCC diagnostic ignored "-Wparentheses"
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#pragma GCC diagnostic ignored "-Wunused-variable"
#pragma GCC diagnostic ignored "-Wunused-function"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wmisleading-indentation"
#endif



#define F3DGR_APP_HOST_STATE_PART
#include "app.hpp"
#undef F3DGR_APP_HOST_STATE_PART

// ---- flattened source boundary: model/global.h ----

#include "contest_hbt_contract.hpp"
#include "maze_regions.hpp"
#include "maze_planar_heuristic.hpp"
#include "td_pala.hpp"
#include "td_layer_plan.hpp"
#include "td_trunk_topology.hpp"
#include "shallow_light_tree.hpp"
#include "delay_driven_steiner.hpp"
#include "maze_demand_lookup.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

// ---- flattened source boundary: maze_rrr/routing_congestion_potential.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_1
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_1
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: integration/f3dgr_solution.hpp ----
#include "integration.hpp"

// ---- flattened source boundary: app/three_d_config.hpp ----
// Definition moved to integration.hpp; this marker preserves the
// historical aggregate expansion position.

// ---- flattened source boundary: app/f3dgr_embedded_api.hpp ----
#include <string>
#include <vector>

// Embedded input types and run declaration are defined in integration.hpp.


// ---- flattened source boundary: hbt/fixed_hbt_connectivity.hpp ----
#define F3DGR_HBT_INTERNAL_INCLUDE
#define F3DGR_HBT_FIXED_CONNECTIVITY_PART
#include "hbt.hpp"
#undef F3DGR_HBT_FIXED_CONNECTIVITY_PART
#undef F3DGR_HBT_INTERNAL_INCLUDE

// ---- flattened source boundary: model/flute.hpp ----
// 保留旧代码在 FLUTE source boundary 之后使用未限定类型的语义；这不是
// 新的全局状态，也不会改变前置模块的名称查找范围。
using namespace flute;

#include <algorithm>
#include<numeric>
using namespace flute;

#define F3DGR_DATABASE_INPUT_DATABASE_PART
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#include "database.hpp"
#undef F3DGR_DATABASE_INTERNAL_INCLUDE
#undef F3DGR_DATABASE_INPUT_DATABASE_PART

// ---- flattened source boundary: database/database.hpp ----
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_PART_1
#include "database.hpp"
#undef F3DGR_DATABASE_PART_1
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

// ---- flattened source boundary: resources/physical_access_resource.hpp ----
#define F3DGR_RESOURCES_PART_1
#include "resources.hpp"
#undef F3DGR_RESOURCES_PART_1

// ---- flattened source boundary: resources/routing_resource_objectives.hpp ----

namespace f3dgr {

#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_0
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_0
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

#define F3DGR_ABSTRACT_ROUTE_CANDIDATE_EVALUATION_PART
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#undef F3DGR_ABSTRACT_ROUTE_CANDIDATE_EVALUATION_PART

#define F3DGR_REPORTING_CANDIDATE_AUDIT_RUNTIME_PART
#include "reporting.hpp"
#undef F3DGR_REPORTING_CANDIDATE_AUDIT_RUNTIME_PART

#define F3DGR_ABSTRACT_ROUTE_CA_RSMT_ACCEPTANCE_PART
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#undef F3DGR_ABSTRACT_ROUTE_CA_RSMT_ACCEPTANCE_PART

}  // namespace f3dgr

// Keep the historical unqualified RSMT call-site spelling while the value
// contract is owned by abstract_route.hpp.
using f3dgr::CongestionAwareSteinerContext;
using f3dgr::RsmtOverlayKind;
using f3dgr::RsmtOverlayDeltaEvent;
using f3dgr::RsmtOverlayDeltaBuffer;

// ---- flattened source boundary: abstract_route/routing_candidate_evaluator.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_1
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_1
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/ch_rsmt_label_cost.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_1
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_1
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/ch_rsmt_die_label_dp.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_2
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_2
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/ch_rsmt_plan.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_3
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_3
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/ch_rsmt_hbt_location_dp.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_4
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_4
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/ch_rsmt_topology_selector.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_5
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_5
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/h3d_terminal_leaf.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_6
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_6
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: hbt/hbt_resource_ledger.hpp ----
#include <queue>
#include <mutex>
#include <atomic>
#include <algorithm>
#include <cmath>
#include <climits>
#include <cstdlib>
#include <iterator>
#include <random>

namespace routedb {

#define F3DGR_DATABASE_ROUTING_STATE_PART
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#include "database.hpp"
#undef F3DGR_DATABASE_INTERNAL_INCLUDE
#undef F3DGR_DATABASE_ROUTING_STATE_PART

#define F3DGR_HBT_GRID_TRANSITION_PART
#define F3DGR_HBT_INTERNAL_INCLUDE
#include "hbt.hpp"
#undef F3DGR_HBT_INTERNAL_INCLUDE
#undef F3DGR_HBT_GRID_TRANSITION_PART

#define F3DGR_DATABASE_LAYER_INDEX_MAPPING_PART
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#include "database.hpp"
#undef F3DGR_DATABASE_INTERNAL_INCLUDE
#undef F3DGR_DATABASE_LAYER_INDEX_MAPPING_PART

#define F3DGR_ABSTRACT_ROUTE_HOST_CONSTRUCTION_MAPS_PART
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#undef F3DGR_ABSTRACT_ROUTE_HOST_CONSTRUCTION_MAPS_PART

#define F3DGR_RESOURCES_RSMT_SNAPSHOT_PREPARATION_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_RSMT_SNAPSHOT_PREPARATION_PART

#define F3DGR_ABSTRACT_ROUTE_HOST_PATTERN_COSTS_PART
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#undef F3DGR_ABSTRACT_ROUTE_HOST_PATTERN_COSTS_PART

#define F3DGR_DATABASE_ROUTING_NET_VALUES_PART
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#include "database.hpp"
#undef F3DGR_DATABASE_INTERNAL_INCLUDE
#undef F3DGR_DATABASE_ROUTING_NET_VALUES_PART

// ---- flattened source boundary: database/net_value_helpers.hpp ----
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_NET_VALUE_PART
#include "database.hpp"
#undef F3DGR_DATABASE_NET_VALUE_PART
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

#define F3DGR_TOPOLOGY_RSMT_BATCH_SCHEDULE_PART
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#undef F3DGR_TOPOLOGY_RSMT_BATCH_SCHEDULE_PART

#define F3DGR_TOPOLOGY_HOST_FLUTE_ADAPTER_PART
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#undef F3DGR_TOPOLOGY_HOST_FLUTE_ADAPTER_PART

#define F3DGR_RESOURCES_RSMT_SNAPSHOT_OVERLAY_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_RSMT_SNAPSHOT_OVERLAY_PART

#define F3DGR_TOPOLOGY_RSMT_GRAPH_OBJECTIVES_PART
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#undef F3DGR_TOPOLOGY_RSMT_GRAPH_OBJECTIVES_PART

#define F3DGR_TOPOLOGY_CA_RSMT_GRAPH_CONSTRUCTION_PART
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#undef F3DGR_TOPOLOGY_CA_RSMT_GRAPH_CONSTRUCTION_PART

// ---- flattened source boundary: topology/congestion_aware_rsmt_construction.hpp ----
}  // namespace routedb
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_17
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_17
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE
namespace routedb {



// Runtime boundary: routing_database_initialization.
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_ROUTING_DATABASE_INITIALIZATION_PART
#include "database.hpp"
#undef F3DGR_DATABASE_ROUTING_DATABASE_INITIALIZATION_PART
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

}

using namespace routedb;

// ---- flattened source boundary: database/routing_database.hpp ----
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_PART_2
#include "database.hpp"
#undef F3DGR_DATABASE_PART_2
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/h3d_optimal_region.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_7
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_7
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: maze_rrr/negotiated_routing_state.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_2
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_2
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- resource boundary: corridor ledger and per-die objectives ----
#define F3DGR_RESOURCES_PART_2
#include "resources.hpp"
#undef F3DGR_RESOURCES_PART_2


// ---- flattened source boundary: resources/canonical_net_resource_image.hpp ----
#define F3DGR_MODEL_BUILD
#include "resources.hpp"
#undef F3DGR_MODEL_BUILD


#include <vector>

// ---- HBT proposal/pair cursors and role-site domain ----
#define F3DGR_HBT_INTERNAL_INCLUDE
#define F3DGR_HBT_CURSORS_PART
#include "hbt.hpp"
#undef F3DGR_HBT_CURSORS_PART
#undef F3DGR_HBT_INTERNAL_INCLUDE

// ---- flattened source boundary: validation.hpp ----
// validation.hpp owns the read-only escape-lift topology validators and
// selectors.  This internal include keeps legacy aggregate users compatible.
#define F3DGR_VALIDATION_INTERNAL_INCLUDE
#include "validation.hpp"
#undef F3DGR_VALIDATION_INTERNAL_INCLUDE


// ---- initial-route objective, solver, and layer DAG boundary ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_2
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_2
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: abstract_route/initial_planar_scaffold_layer_dag.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_3
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_3
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: abstract_route/initial_route_forecast.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_4
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_4
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: model/route_interval_union.hpp ----
// route_geometry::Coordinate/coversNode 的声明位于 model.hpp 顶部；实现
// 在 model.cpp，保留这里的 source boundary 作为旧 aggregate 的顺序标记。

// ---- flattened source boundary: model/route_segment_coverage.hpp ----

// ---- flattened source boundary: hbt/contest_hbt_contract.hpp ----
#define F3DGR_HBT_INTERNAL_INCLUDE
#include "hbt.hpp"
#undef F3DGR_HBT_INTERNAL_INCLUDE

// ---- flattened source boundary: hbt/materialized_route_contract.hpp ----

namespace graph {

// Defined by graph_3d_abstract.hpp (included after this header).  The
// declaration lets the physical materializer reject a stale sharing
// checkpoint before Layer Assignment consumes it.
static bool coarse_hbt_layer_attachment_contract_cpu(const net &);
static inline bool build_contest_single_die_escape_hybrid_handoff_cpu(
    const net &, const vector<vector<net::LayerLocalEdge>> &,
    const vector<net::HBTEdgeCandidate> &,
    vector<net::HybridAbstractTerminal> &,
    vector<net::HybridAbstractEdge> &);
static bool build_pin_only_hybrid_handoff_cpu(
    const net &, vector<net::HybridAbstractTerminal> &,
    vector<net::HybridAbstractEdge> &);
static bool rebuild_hybrid_abstract_layer_supply_profiles_cpu(
    int, net &);
#ifdef F3DGR_PHYSICAL_OVERFLOW_TRUNK_CORE_ONLY
// 仅编译物理 Pattern 核心契约测试时，后置的完整图层实现不会被聚合头
// 带入；这些路径在 core-only 测试中不可达，提供保守的失败桩以保持
// 旧版单头文件的可编译边界。
static bool coarse_hbt_layer_attachment_contract_cpu(const net &) {
    return false;
}
static bool build_pin_only_hybrid_handoff_cpu(
    const net &, vector<net::HybridAbstractTerminal> &,
    vector<net::HybridAbstractEdge> &) {
    return false;
}
static bool rebuild_hybrid_abstract_layer_supply_profiles_cpu(int, net &) {
    return false;
}
#endif
static inline void refresh_net_selected_hbt_abstract_stats_cpu(net &);
// A2 planar incumbents: defined in abstract_route.hpp, used by the PALA
// commit and batch planner in pattern_rrr.hpp.
static inline const V2IncumbentPathCpu *v2_find_incumbent_cpu(
    int net_id, int die, int sx, int sy, int tx, int ty, bool &reversed);
static inline bool v2_incumbent_path_hot_cpu(const V2IncumbentPathCpu &path);
static inline void v2_store_incumbents_cpu(
    int net_id, int net_count, const vector<vector<int>> &paths);

namespace initial_route_detail {
struct InitialBorrowedHbtSearchStateCpu;
}

static inline bool build_physical_pin_access_pressure_cpu(
    vector<double>& pressure);
static inline bool build_physical_access_cell_ledger_cpu(
    const vector<float>& wire_demand,
    const vector<float>& wire_capacity,
    const vector<float>& via_demand,
    const vector<double>& fixed_pin_pressure,
    vector<double>& cell_demand,
    vector<double>& cell_capacity);

#define F3DGR_MATERIALIZATION_LAYER_COHERENCE_RANK_PART
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#undef F3DGR_MATERIALIZATION_LAYER_COHERENCE_RANK_PART

// Small, dependency-free construction contract shared by production builders
// and the executable fixture.  A builder is successful only when every
// required planar tree edge was built and every physical terminal/HBT anchor
// was owned by the tree.  In particular, "some pairs were emitted" is not a
// valid substitute for a complete tree.
#ifndef F3DGR_RSMT_LAYER_COHERENCE_CONTRACT_ONLY

void rebuild_all_demand_from_routes();
void rebuild_authoritative_demand_from_current_routes();
void rebuild_demand_for_current_3d_flow();
static inline int ordinary_via_resource_index_cpu(
    int lower_l, int x, int y);
static inline int hbt_candidate_site_idx_cpu(
    const net::HBTEdgeCandidate &cand);

static inline void canonical_route_graph_mark_dirty_net_cpu(int net_id);
static inline void canonical_route_graph_mark_dirty_db_net_cpu(int db_net_id);
static inline void canonical_route_graph_mark_full_rebuild_required_cpu(
    const char *reason);
#define F3DGR_DATABASE_ROUTE_STATE_AUTHORITY_PART
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#include "database.hpp"
#undef F3DGR_DATABASE_INTERNAL_INCLUDE
#undef F3DGR_DATABASE_ROUTE_STATE_AUTHORITY_PART

#define F3DGR_HBT_ASSIGNMENT_SCOPE_OBSERVATION_PART
#define F3DGR_HBT_INTERNAL_INCLUDE
#include "hbt.hpp"
#undef F3DGR_HBT_INTERNAL_INCLUDE
#undef F3DGR_HBT_ASSIGNMENT_SCOPE_OBSERVATION_PART

#define F3DGR_MATERIALIZATION_ROUTE_PAIR_GEOMETRY_PART
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#undef F3DGR_MATERIALIZATION_ROUTE_PAIR_GEOMETRY_PART

#define F3DGR_RESOURCES_OPENROAD_WIRE_DEMAND_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_OPENROAD_WIRE_DEMAND_PART

#define F3DGR_MATERIALIZATION_ROUTE_SLOT_PUBLICATION_PART
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#undef F3DGR_MATERIALIZATION_ROUTE_SLOT_PUBLICATION_PART

static inline bool path_respects_paired_hbt_assignment_cpu(
    int net_id,
    const vector<int> &path);
static inline bool route_pairs_respect_paired_hbt_assignment_cpu(
    int net_id,
    const vector<pair<int, int>> &pairs);
static inline bool build_l_pattern_between_points_cpu(
    int start,
    int target,
    int first_dir,
    int first_l,
    int second_l,
    vector<int> &path);
static inline bool normalize_hbt_candidate_cpu(net::HBTEdgeCandidate &cand);
static inline bool paired_hbt_assignment_matches_cpu(
    int net_id,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_x,
    int upper_y);

#define F3DGR_TOPOLOGY_STAGE3_SUBNET_CONSTRUCTION_PART
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#undef F3DGR_TOPOLOGY_STAGE3_SUBNET_CONSTRUCTION_PART

#define F3DGR_HBT_STAGE3_PAIR_SCOPE_PART
#define F3DGR_HBT_INTERNAL_INCLUDE
#include "hbt.hpp"
#undef F3DGR_HBT_INTERNAL_INCLUDE
#undef F3DGR_HBT_STAGE3_PAIR_SCOPE_PART

#define F3DGR_TOPOLOGY_STAGE3_SUBNET_LOOKUP_PART
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#undef F3DGR_TOPOLOGY_STAGE3_SUBNET_LOOKUP_PART

}  // namespace graph

// Runtime boundary: resource_cost_cache.
#define F3DGR_RESOURCES_RESOURCE_COST_CACHE_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_RESOURCE_COST_CACHE_PART

namespace graph {

#define F3DGR_DATABASE_CANONICAL_ROUTE_GRAPH_RUNTIME_PART
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#include "database.hpp"
#undef F3DGR_DATABASE_INTERNAL_INCLUDE
#undef F3DGR_DATABASE_CANONICAL_ROUTE_GRAPH_RUNTIME_PART

#define F3DGR_MATERIALIZATION_RSMT_LAYER_GEOMETRY_PART
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#undef F3DGR_MATERIALIZATION_RSMT_LAYER_GEOMETRY_PART

static inline bool add_via_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l0,
    int l1,
    int x,
    int y,
    double delta);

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

static inline bool collect_original_fixed_ordinary_via_cuts_cpu(
    int original, vector<pair<int, double>>& cuts);

static inline bool add_ordinary_via_fixed_track_shadow_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l,
    int x,
    int y,
    double track_demand);

// Layer selection and complete-path scoring must price the same physical
// via-access step identically.
static constexpr double kRsmtViaAccessPenaltyCpu = 25000.0;

static inline double rsmt_via_access_penalty_cpu() {
    return kRsmtViaAccessPenaltyCpu * ROUTING_VIA_COST_SCALE;
}

static inline double rsmt_wire_hop_penalty_cpu() {
    return 10.0 * ROUTING_WIRE_COST_SCALE;
}

static inline bool rsmt_initial_materialization_fallback_oracle_enabled_cpu();

}  // namespace graph

// Runtime boundary: layer_demand_context.
#define F3DGR_RESOURCES_LAYER_DEMAND_CONTEXT_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_LAYER_DEMAND_CONTEXT_PART

namespace graph {

#define F3DGR_MATERIALIZATION_RSMT_PATH_GEOMETRY_PART
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#undef F3DGR_MATERIALIZATION_RSMT_PATH_GEOMETRY_PART

// ---- materialization initial policy switch boundary ----
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#define F3DGR_MATERIALIZATION_INITIAL_SWITCHES_PART
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INITIAL_SWITCHES_PART
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#define F3DGR_MATERIALIZATION_RSMT_PATH_SELECTION_PART
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#undef F3DGR_MATERIALIZATION_RSMT_PATH_SELECTION_PART

// ---- flattened source boundary: abstract_route/initial_materialization.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_11
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_11
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
// Runtime boundary: initial_handoff.
namespace graph {
inline bool frozen_group_physical_footprint_cpu(
    const net& n, int width, int height,
    std::vector<f3dgr::scheduling::FrozenRouteBox>& boxes);
} // namespace graph
#define F3DGR_PATTERN_RRR_INITIAL_HANDOFF_PART
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#undef F3DGR_PATTERN_RRR_INITIAL_HANDOFF_PART

namespace graph {

#define F3DGR_MATERIALIZATION_COMPLETE_ROUTE_SLOTS_PART
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#undef F3DGR_MATERIALIZATION_COMPLETE_ROUTE_SLOTS_PART

int materialize_missing_paired_hbt_coverage_cpu();

#define F3DGR_PATTERN_RRR_P1_NET_FILTER_PART
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#undef F3DGR_PATTERN_RRR_P1_NET_FILTER_PART

#define F3DGR_RESOURCES_P1_GCELL_OBJECTIVES_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_P1_GCELL_OBJECTIVES_PART

#define F3DGR_RESOURCES_ACE_HISTORY_OBJECTIVES_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_ACE_HISTORY_OBJECTIVES_PART

// ---- route resource delta and wirelength boundary ----
#define F3DGR_RESOURCES_ROUTE_DELTA_GEOMETRY_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_ROUTE_DELTA_GEOMETRY_PART

// ---- pattern congestion subsegment selection boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_CONGESTION_SUBSEGMENT_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_CONGESTION_SUBSEGMENT_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: resources/internal_edge_metrics.hpp ----
#define F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_PART


}  // namespace graph

#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_ROUTE_JOURNAL_RUNTIME_PART
#include "database.hpp"
#undef F3DGR_DATABASE_ROUTE_JOURNAL_RUNTIME_PART
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

namespace graph {

#define F3DGR_RESOURCES_ROUTE_IMPROVEMENT_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_ROUTE_IMPROVEMENT_PART

// Runtime boundary: demand_rebuild.
#define F3DGR_RESOURCES_DEMAND_REBUILD_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_DEMAND_REBUILD_PART

// ---- pattern path geometry boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PATH_GEOMETRY_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PATH_GEOMETRY_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

#define F3DGR_RESOURCES_PATH_DELTA_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_PATH_DELTA_PART

// ---- HBT assignment and candidate helper boundary ----
#define F3DGR_HBT_INTERNAL_INCLUDE
#define F3DGR_HBT_ASSIGNMENT_CANDIDATE_HELPERS_PART
#include "hbt.hpp"
#undef F3DGR_HBT_ASSIGNMENT_CANDIDATE_HELPERS_PART
#undef F3DGR_HBT_INTERNAL_INCLUDE

// ---- abstract HBT candidate evaluation boundary ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_HBT_CANDIDATE_EVALUATION_PART
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_HBT_CANDIDATE_EVALUATION_PART
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

#endif  // F3DGR_RSMT_LAYER_COHERENCE_CONTRACT_ONLY

} // namespace graph

// ---- flattened source boundary: database/graph_3d_shared.hpp ----
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_PART_3
#include "database.hpp"
#undef F3DGR_DATABASE_PART_3
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

// ---- flattened source boundary: resources/graph_3d_access_resource.hpp ----

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>



#include <cstddef>
#include <cstdint>
#include <limits>

// ---- flattened source boundary: maze_rrr/residual_fair_wave.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_3
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_3
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: abstract_route/initial_abstract_path_topology_overlay.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_5
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_5
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: abstract_route/initial_factorized_endpoint_frontier.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_6
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_6
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: abstract_route/initial_planar_scaffold_candidates.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_7
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_7
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: abstract_route/initial_route_path_objective_cache.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_8
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_8
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: materialization/initial_route_materializer.hpp ----
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#define F3DGR_MATERIALIZATION_PART_1
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_PART_1
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE

// ---- flattened source boundary: resources/graph_3d_transition_resource.hpp ----

// canonical_net_resource_adapter 已归入 resources 模块；此处只在所有 graph
// 依赖完成后展开，保持原来的声明/查找顺序。
#define F3DGR_RESOURCES_ADAPTER_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_ADAPTER_PART

// ---- flattened source boundary: resources/canonical_net_resource_adapter.hpp ----

// ---- flattened source boundary: pattern_rrr/overflow_trunk_topology.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_1
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_1
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: model/current_route_logical_tree.hpp ----
// ---- flattened source boundary: pattern_rrr/overflow_trunk_seed_adapter.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_2
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_2
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: validation/connected_cycle_normalizer.hpp ----
// ---- flattened source boundary: pattern_rrr/connected_cycle_route_adapter.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_3
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_3
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: maze_rrr/deterministic_fair_frontier.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_4
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_4
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: maze_rrr/incremental_physical_resource_frontier.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_5
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_5
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: hbt/physical_hbt_replacement.hpp ----

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <queue>
#include <set>
#include <tuple>
#include <utility>
#include <vector>


// ---- initial-route residual math and route adapter boundary ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_9
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_9
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: maze_rrr/residual_congestion_event_hanan_graph.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_6
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_6
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: materialization/post_initial_residual_topology_regeneration.hpp ----
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#define F3DGR_MATERIALIZATION_PART_2
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_PART_2
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE

// ---- physical overflow trunk value and search contracts ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_11
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_11
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

#ifndef F3DGR_PHYSICAL_OVERFLOW_TRUNK_CORE_ONLY


#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>

namespace graph {

// graph_3d_routing.hpp intentionally includes this subpass before the paired
// HBT implementation that defines these checks.  Exact forward declarations
// keep the production template valid at its definition point; calls below pass
// the fourth argument explicitly and do not depend on a later default.
static inline bool original_net_route_tree_connected_with_override_cpu(
    int db_net_id,
    int override_net_id,
    const std::vector<std::pair<int, int>>* override_pairs,
    const CanonicalRouteGraphCpu* route_graph_snapshot);
static inline bool
original_net_route_respects_contest_hbt_contract_with_override_cpu(
    int db_net_id,
    int override_net_id,
    const std::vector<std::pair<int, int>>* override_pairs,
    const CanonicalRouteGraphCpu* route_graph_snapshot);

// Defined by graph_3d_maze_common.hpp later in the routing umbrella header.
// Physical changes serialized routes before Maze owns this derived ledger, so
// every final publish/restore refreshes it from authoritative wire demand.
static inline void rebuild_stage3_corridor_resource_ledger_cpu(
    const std::vector<float>& demand_cpu,
    const std::vector<float>& capacity_cpu,
    bool update_history);
#if defined(F3DGR_EXPANDED_SOURCE_3D_MAZE_STATUS_CONTRACT_ONLY)
// 状态 contract-only 测试不进入物理 Pattern；这些桩只满足旧聚合头的
// 前置声明，真实路由构建时仍由后续实现提供定义。
static inline bool original_net_route_tree_connected_with_override_cpu(
    int, int, const std::vector<std::pair<int, int>>*,
    const CanonicalRouteGraphCpu*) { return false; }
static inline bool
original_net_route_respects_contest_hbt_contract_with_override_cpu(
    int, int, const std::vector<std::pair<int, int>>*,
    const CanonicalRouteGraphCpu*) { return false; }
static inline void rebuild_stage3_corridor_resource_ledger_cpu(
    const std::vector<float>&, const std::vector<float>&, bool) {}
#endif

// ---- physical overflow trunk telemetry accounting boundary ----
#define F3DGR_REPORTING_PHYSICAL_TRUNK_TELEMETRY_PART
#include "reporting.hpp"
#undef F3DGR_REPORTING_PHYSICAL_TRUNK_TELEMETRY_PART

// ---- physical overflow trunk telemetry accessor boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PHYSICAL_STATS_ACCESSOR_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PHYSICAL_STATS_ACCESSOR_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PHYSICAL_ROUTER_SWITCHES_PART
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#undef F3DGR_PATTERN_RRR_PHYSICAL_ROUTER_SWITCHES_PART

// ---- physical pattern fair-search domain boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PHYSICAL_FAIR_SEARCH_DOMAIN_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PHYSICAL_FAIR_SEARCH_DOMAIN_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
// ---- physical pattern fair-search domain helper boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_FAIR_DOMAIN_HELPERS_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_FAIR_DOMAIN_HELPERS_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- physical pattern current route image adapter boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_CURRENT_ROUTE_IMAGE_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_CURRENT_ROUTE_IMAGE_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- physical pattern overfull resource adapter boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_OVERFULL_RESOURCE_ADAPTER_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_OVERFULL_RESOURCE_ADAPTER_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- physical pattern route seed authority boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PHYSICAL_ROUTE_SEED_AUTHORITY_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PHYSICAL_ROUTE_SEED_AUTHORITY_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
// ---- physical pattern logical-tree seed adapter boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_LOGICAL_SEED_TOPOLOGY_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_LOGICAL_SEED_TOPOLOGY_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

#define F3DGR_PATTERN_RRR_RESIDUAL_BREAKPOINTS_PART
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#undef F3DGR_PATTERN_RRR_RESIDUAL_BREAKPOINTS_PART

// ---- physical pattern seed HBT/signature adapter boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_SEED_HBT_SIGNATURE_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_SEED_HBT_SIGNATURE_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- physical pattern shared residual authority boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_SHARED_RESIDUAL_AUTHORITY_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_SHARED_RESIDUAL_AUTHORITY_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// Build only the net-local part of a T1 capture.  The O(grid) authoritative
// resource/sparse-planar index is shared by every net in this environment
// revision; this function owns O(tree edges + old net image + layers).
// ---- physical pattern regeneration capture input boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_REGENERATION_CAPTURE_INPUT_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_REGENERATION_CAPTURE_INPUT_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- physical pattern sparse regeneration seed conversion boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_SPARSE_SEED_CONVERSION_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_SPARSE_SEED_CONVERSION_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

}  // namespace physical_overflow_trunk_detail
}  // namespace graph

// Runtime boundary: layer_context_replay.
#define F3DGR_RESOURCES_LAYER_CONTEXT_REPLAY_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_LAYER_CONTEXT_REPLAY_PART

namespace graph {
namespace physical_overflow_trunk_detail {

// ---- physical pattern fixed-HBT pair adapter boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_FIXED_HBT_PAIR_ADAPTER_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_FIXED_HBT_PAIR_ADAPTER_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- materialization canonical candidate pair boundary
#define F3DGR_MATERIALIZATION_INTERNAL_INCLUDE
#define F3DGR_MATERIALIZATION_CANONICAL_CANDIDATE_PAIRS_PART
#include "materialization.hpp"
#undef F3DGR_MATERIALIZATION_CANONICAL_CANDIDATE_PAIRS_PART
#undef F3DGR_MATERIALIZATION_INTERNAL_INCLUDE

// ---- physical pattern candidate topology normalization boundary ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_CANDIDATE_TOPOLOGY_NORMALIZATION_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_CANDIDATE_TOPOLOGY_NORMALIZATION_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

inline int canonicalHbtResourceIndex(
    const f3dgr::canonical_net::HbtResourceKey& key);

// ---- physical pattern parallel residual frontier boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PARALLEL_RESIDUAL_FRONTIER_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PARALLEL_RESIDUAL_FRONTIER_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE


}  // namespace physical_overflow_trunk_detail
}  // namespace graph

#define F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_PART

#define F3DGR_HBT_INTERNAL_INCLUDE
#define F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_PART
#include "hbt.hpp"
#undef F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_PART
#undef F3DGR_HBT_INTERNAL_INCLUDE

#define F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_PART

#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_ROUTE_JOURNAL_OVERLAY_PART
#include "database.hpp"
#undef F3DGR_DATABASE_ROUTE_JOURNAL_OVERLAY_PART
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

#define F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_PART
#include "resources.hpp"
#undef F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_PART

// ---- physical pattern DAG runtime boundary
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PHYSICAL_OVERFLOW_DAG_RUNTIME_PART
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PHYSICAL_OVERFLOW_DAG_RUNTIME_PART
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

#endif  // F3DGR_PHYSICAL_OVERFLOW_TRUNK_CORE_ONLY

// ---- flattened source boundary: pattern_rrr/physical_overflow_trunk_router.hpp ----
// CORE_ONLY 需要同时排除该实现及其后续依赖片段；保留原聚合头的宏语义。
#ifndef F3DGR_PHYSICAL_OVERFLOW_TRUNK_CORE_ONLY
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_10
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_10
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#endif

#ifndef F3DGR_PHYSICAL_OVERFLOW_TRUNK_CORE_ONLY

// ---- flattened source boundary: topology/abstract_planar_lem.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_8
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_8
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/coarse_msmd_router.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_9
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_9
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: reporting/maze_rf_trace.hpp ----
// ForestBundle 的公共声明位于 reporting.hpp；实现位于 model.cpp。

// ---- flattened source boundary: reporting/maze_rf_model.hpp ----
// Convergence value types and implementation are owned by reporting/model.cpp.

// ---- flattened source boundary: reporting/maze_rf_policy.hpp ----

// Definitions are provided by maze_rrr.hpp PART_8; keep this include at the
// historical aggregate position for downstream users.

// ---- flattened source boundary: maze_rrr/routing_clip_scheduler.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_7
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_7
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/whole_net_sparse_router.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_10
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_10
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/graph_3d_abstract.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_11
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_11
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// Contract-only status tests只需要 PART_11 的枚举和状态值；其余依赖后续
// topology/maze 实现的聚合片段保持旧版条件编译下不可见。
#ifndef F3DGR_EXPANDED_SOURCE_3D_MAZE_STATUS_CONTRACT_ONLY

// ---- flattened source boundary: maze_rrr/graph_3d_maze_common.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_8
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_8
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/sparse_subtree_msmd.hpp (core) ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_12
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_12
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/sparse_subtree_msmd.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_13
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_13
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: topology/graph_3d_sparse_subtree_msmd_adapter.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_14
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_14
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- paired-HBT route materialization and topology helpers ----
// ---- flattened source boundary: topology/graph_3d_paired_hbt.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_15
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_15
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: abstract_route/graph_3d_pattern_common.hpp ----
#define F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE
#define F3DGR_ABSTRACT_ROUTE_PART_10
#include "abstract_route.hpp"
#undef F3DGR_ABSTRACT_ROUTE_PART_10
#undef F3DGR_ABSTRACT_ROUTE_INTERNAL_INCLUDE

// ---- flattened source boundary: pattern_rrr/pattern_joint_transaction.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_4
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_4
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: pattern_rrr/physical_pattern_hbt_pair_move.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_5
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_5
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: pattern_rrr/graph_3d_full_pattern.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_6
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_6
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: pattern_rrr/physical_long_line_pattern_oracle.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_7
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_7
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: maze_rrr/complete_hbt_maze_service_state.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_9
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_9
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- HBT hotspot trunk extraction boundary ----
#define F3DGR_HBT_INTERNAL_INCLUDE
#define F3DGR_HBT_HOTSPOT_TRUNK_PART
#include "hbt.hpp"
#undef F3DGR_HBT_HOTSPOT_TRUNK_PART
#undef F3DGR_HBT_INTERNAL_INCLUDE

// ---- flattened source boundary: hbt/paired_hbt_hotspot_trunk.hpp ----

// ---- flattened source boundary: maze_rrr/residual_overflow_event_index.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_10
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_10
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: resources/routing_candidate_transaction.hpp ----

// Definitions are provided by topology.hpp PART_16; keep this include at the
// historical aggregate position for downstream users.

// ---- flattened source boundary: topology/sparse_msmd_service_state.hpp ----
#define F3DGR_TOPOLOGY_INTERNAL_INCLUDE
#define F3DGR_TOPOLOGY_PART_16
#include "topology.hpp"
#undef F3DGR_TOPOLOGY_PART_16
#undef F3DGR_TOPOLOGY_INTERNAL_INCLUDE

// ---- flattened source boundary: maze_rrr/graph_3d_maze.hpp ----
#define F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#define F3DGR_MAZE_RRR_PART_11
#include "maze_rrr.hpp"
#undef F3DGR_MAZE_RRR_PART_11
#undef F3DGR_MAZE_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: pattern_rrr/graph_3d_guide_cleanup.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_8
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_8
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: pattern_rrr/graph_3d_guide_cleanup_adapter.hpp ----

// ---- flattened source boundary: database/graph_3d_routing.hpp ----
#define F3DGR_DATABASE_INTERNAL_INCLUDE
#define F3DGR_DATABASE_PART_4
#include "database.hpp"
#undef F3DGR_DATABASE_PART_4
#undef F3DGR_DATABASE_INTERNAL_INCLUDE

// ---- flattened source boundary: pattern_rrr/guide_box_coalescer.hpp ----
#define F3DGR_PATTERN_RRR_INTERNAL_INCLUDE
#define F3DGR_PATTERN_RRR_PART_9
#include "pattern_rrr.hpp"
#undef F3DGR_PATTERN_RRR_PART_9
#undef F3DGR_PATTERN_RRR_INTERNAL_INCLUDE

// ---- flattened source boundary: integration/f3dgr_solution_builder.hpp ----
// Definitions are provided by integration.hpp; this marker keeps the
// historical aggregate position for downstream users.

// ---- flattened source boundary: integration/f3dgr_solution_io.hpp ----
// Routing stop value contracts are owned by reporting.hpp.

// ---- flattened source boundary: app/routing_stop_policy.hpp ----

// ---- flattened source boundary: reporting/graph_reporting_output.hpp ----
#define F3DGR_REPORTING_INTERNAL_INCLUDE
#define F3DGR_REPORTING_RUNTIME_PART
#include "reporting.hpp"
#undef F3DGR_REPORTING_RUNTIME_PART
#undef F3DGR_REPORTING_INTERNAL_INCLUDE

// ---- flattened source boundary: reporting/graph_reporting_output.hpp ----

namespace graph {



}

#endif  // F3DGR_PHYSICAL_OVERFLOW_TRUNK_CORE_ONLY

#endif  // F3DGR_EXPANDED_SOURCE_3D_MAZE_STATUS_CONTRACT_ONLY

#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

#endif  // F3DGR_MODEL_FLUTE_IMPLEMENTATION
