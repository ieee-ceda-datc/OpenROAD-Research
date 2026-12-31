#define F3DGR_APP_IMPLEMENTATION
#include <omp.h>
#include "model.hpp"
#include "app.hpp"
#include "timing_owner.hpp"
#include "routing_replay.hpp"
#include "hbt_relocation.hpp"
#include "initial_tree_seed.hpp"
#include "initial_pin_access.hpp"
#include "local_access.hpp"
#include "routing_flow.hpp"
#include "coreflow_initial_tree.hpp"
#include "initial_tree_replay.hpp"
#include "initial_tree_congestion.hpp"
#include "rsmt_overlay_journal.hpp"
#include "grouped_route.hpp"
#include "grouped_hbt_publication.hpp"
#include "timing_track_adapter.hpp"
#include "timing_track_guide.hpp"
#include "physical_checkpoint_reuse.hpp"
#undef F3DGR_APP_IMPLEMENTATION

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <iomanip>

class ScopedRoutingRoundDeadlineDeferral {
 public:
    ScopedRoutingRoundDeadlineDeferral()
        : saved_(ROUTE_DEFER_DEADLINE_UNTIL_ROUND_BOUNDARY) {
        ROUTE_DEFER_DEADLINE_UNTIL_ROUND_BOUNDARY = true;
    }
    ~ScopedRoutingRoundDeadlineDeferral() {
        ROUTE_DEFER_DEADLINE_UNTIL_ROUND_BOUNDARY = saved_;
    }

    ScopedRoutingRoundDeadlineDeferral(
        const ScopedRoutingRoundDeadlineDeferral &) = delete;
    ScopedRoutingRoundDeadlineDeferral &operator=(
        const ScopedRoutingRoundDeadlineDeferral &) = delete;

 private:
    bool saved_;
};

static bool mygr_env_flag_enabled(const char *name) {
    const char *value = std::getenv(name);
    if(value == nullptr || value[0] == '\0') return false;
    std::string text(value);
    return !(text == "0" || text == "false" || text == "FALSE" ||
             text == "off" || text == "OFF" ||
             text == "no" || text == "NO");
}

// Guide-only patches per db net, as extra_routes pairs of encoded db nodes
// (z*X*Y + x*Y + y). Appended after the final-output guards, before
// serialization. Filled only by MYGR_GREPAIR. Empty (default) = output unchanged.
static std::vector<std::pair<int, std::vector<int>>> g_guide_td_patches;

static bool parse_mygr_env_double(const char *name, double *out) {
    const char *value = std::getenv(name);
    if(value == nullptr || value[0] == '\0') return false;
    char *end = nullptr;
    errno = 0;
    double parsed = std::strtod(value, &end);
    if(end == value || *end != '\0' || errno == ERANGE) {
        printf("[%5.1f] Ignore invalid %s=%s\n", elapsed_time(), name, value);
        fflush(stdout);
        return false;
    }
    *out = parsed;
    return true;
}

static bool parse_mygr_env_int(const char *name, int *out) {
    const char *value = std::getenv(name);
    if(value == nullptr || value[0] == '\0') return false;
    char *end = nullptr;
    errno = 0;
    long parsed = std::strtol(value, &end, 10);
    if(end == value || *end != '\0' || errno == ERANGE ||
       parsed < INT_MIN || parsed > INT_MAX) {
        printf("[%5.1f] Ignore invalid %s=%s\n", elapsed_time(), name, value);
        fflush(stdout);
        return false;
    }
    *out = static_cast<int>(parsed);
    return true;
}

static void apply_mygr_route_cost_runtime_knobs() {
    auto apply_scale = [] (const char *name, double &scale) {
        double candidate = scale;
        if (!parse_mygr_env_double(name, &candidate)) return;
        if (!std::isfinite(candidate) || candidate <= 0.0 || candidate > 100.0) {
            printf("[%5.1f] Ignore out-of-range %s=%.6g (expected (0, 100])\n",
                   elapsed_time(), name, candidate);
            fflush(stdout);
            return;
        }
        scale = candidate;
        if (LOG) {
            printf("[%5.1f] %s override: %.6g\n",
                   elapsed_time(), name, scale);
            fflush(stdout);
        }
    };

    apply_scale("MYGR_WIRE_COST_SCALE", ROUTING_WIRE_COST_SCALE);
    apply_scale("MYGR_VIA_COST_SCALE", ROUTING_VIA_COST_SCALE);
    apply_scale("MYGR_HBT_COST_SCALE", ROUTING_HBT_COST_SCALE);
    f3dgr::initial_route::frozenLayerAssignmentViaSpanCostScale =
        ROUTING_VIA_COST_SCALE;

    if (!std::isfinite(db::unit_length_wire_cost) ||
        db::unit_length_wire_cost <= 0.0 ||
        !std::isfinite(db::unit_via_cost) || db::unit_via_cost <= 0.0) {
        throw std::runtime_error("invalid base wire/via cost in routing database");
    }
    db::unit_length_wire_cost *= ROUTING_WIRE_COST_SCALE;
    db::unit_via_cost *= ROUTING_VIA_COST_SCALE;
    if (LOG) {
        printf("    [cost-tuning] search_scales=(wire=%.6g,via=%.6g,hbt=%.6g) effective_base=(wire=%.12g,via=%.12g)\n",
               ROUTING_WIRE_COST_SCALE,
               ROUTING_VIA_COST_SCALE,
               ROUTING_HBT_COST_SCALE,
               db::unit_length_wire_cost,
               db::unit_via_cost);
        fflush(stdout);
    }
}

// T3-1: MYGR_PIN_SOFTCAP=1 turns the per-edge pin load into a capacity-type
// derating (SPRoute2 soft capacity); MYGR_PIN_SOFTCAP_REPORT=1 only reports.
static bool pin_softcap_on() {
    const char *e = std::getenv("MYGR_PIN_SOFTCAP");
    return e != nullptr && std::atoi(e) != 0;
}
static bool pin_softcap_requested() {
    const char *r = std::getenv("MYGR_PIN_SOFTCAP_REPORT");
    return pin_softcap_on() || (r != nullptr && std::atoi(r) != 0);
}

static void configure_unified_drc_potential() {
    // Freeze one physical objective in micrometres. Search engines convert
    // its marginal prices to their local scalar units; full replacements use J.
    auto &drc = f3dgr::routing_congestion_potential::drcPotential();
    const char *on = std::getenv("MYGR_UNIFIED_COST");
    auto& objective = f3dgr::routing_objective::config();
    objective = {};
    objective.enabled = on != nullptr && std::atoi(on) != 0;
    drc.enabled = false;
    if (!objective.enabled) return;
    double price_um = drc.price_um;
    if (parse_mygr_env_double("MYGR_DRC_PRICE_UM", &price_um) &&
        std::isfinite(price_um) && price_um >= 0.0)
        drc.price_um = price_um;
    double length_sum = 0.0;
    long long length_count = 0;
    for (int len : db::x_edge_len) { length_sum += len; length_count++; }
    for (int len : db::y_edge_len) { length_sum += len; length_count++; }
    const double dbu_per_um = (double)db::def_unit;
    const double mean_edge_dbu =
        length_count > 0 ? length_sum / (double)length_count : 0.0;
    const double maze_per_um =
        db::unit_length_wire_cost * 0.001 * dbu_per_um;
    const double soft_wl = V2_LA_RRR_SOFT_WL_X100 > 0
        ? V2_LA_RRR_SOFT_WL_X100 / 100.0 : 2.0;
    const double pala_per_um =
        mean_edge_dbu > 0.0 ? soft_wl * dbu_per_um / mean_edge_dbu : 0.0;
    objective.dbu_per_um = dbu_per_um;
    objective.congestion_um = mean_edge_dbu / dbu_per_um;
    objective.via_um = db::unit_via_cost /
        (db::unit_length_wire_cost * dbu_per_um);
    objective.pala_cost_per_um = pala_per_um;
    objective.maze_cost_per_um = maze_per_um;
    // The non-timing flow has the same HBT normalization even without STA.
    for (const auto& net : db::nets) {
        double minx = std::numeric_limits<double>::infinity(), miny = minx;
        double maxx = -minx, maxy = -minx;
        for (std::size_t k = 0; k < net.pin_access_groups.size(); ++k) {
            const int encoded = k < net.preferred_pin_access.size() ? net.preferred_pin_access[k]
                : net.pin_access_groups[k].empty() ? -1 : net.pin_access_groups[k].front();
            if (encoded < 0) continue;
            const auto at = layer_index::decode_node(encoded,X,Y);
            if (at.x < 0 || at.y < 0 || at.x >= static_cast<int>(db::x_grid_center.size()) ||
                at.y >= static_cast<int>(db::y_grid_center.size())) continue;
            minx = std::min(minx,double(db::x_grid_center[at.x]));
            maxx = std::max(maxx,double(db::x_grid_center[at.x]));
            miny = std::min(miny,double(db::y_grid_center[at.y]));
            maxy = std::max(maxy,double(db::y_grid_center[at.y]));
        }
        if (maxx >= minx) objective.reference_wire_um += (maxx-minx+maxy-miny)/dbu_per_um;
    }
    f3dgr::timing::timingOwner().configureRoutingObjective();
    if (objective.enabled) {
        MAZE_STRICT_TOF_ONLY = false;
        V2_LA_RRR_KEEP_BEST = false;
    }
    const double free_hbt = std::floor(f3dgr::routingHbtFreeFraction() * std::max(0, three_d_hbt_total));
    // Finite project normalization, not a claim about an undocumented contest
    // score formula: exhausting one free HBT budget costs one reference HPWL.
    objective.hbt_excess_um = free_hbt > 0.0 && objective.reference_wire_um > 0.0
        ? objective.reference_wire_um / free_hbt : objective.congestion_um;
    if (LOG)
        printf("    [routing-objective] currency=um edge=%.9g via=%.9g hbt_excess=%.9g "
               "timing_um_per_ps=%.9g wns_weight=%.9g reference_hpwl=%.9g\n",
               objective.congestion_um, objective.via_um, objective.hbt_excess_um,
               objective.timing_um_per_ps, objective.wns_weight, objective.reference_wire_um);
    drc.maze_per_um = maze_per_um;
    drc.pala_per_um = pala_per_um;
    drc.maze_per_marker = drc.price_um * maze_per_um;
    drc.pala_per_marker = drc.price_um * pala_per_um;
    // U1p: pin load per route edge, by the MYGR_PIN_RESERVE rule of the
    // OpenROAD adapter (multi-pin nets; layer above a bottom-die pin, below a
    // top-die pin; the two edges at the pin's GCell), route layers 0-2 =
    // metal2-4 only.
    double pin_beta = 0.0;
    parse_mygr_env_double("MYGR_DRC_PIN_BETA", &pin_beta);
    const char *pin_dump = std::getenv("MYGR_DUMP_PIN_LOAD");
    if ((std::isfinite(pin_beta) && pin_beta > 0.0) || pin_dump != nullptr ||
        pin_softcap_requested()) {
        drc.pin_beta = std::isfinite(pin_beta) && pin_beta > 0.0 ? pin_beta : 0.0;
        drc.pin_load.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
        long long charged = 0;
        for (const auto &net : db::nets) {
            if (net.pin_access_groups.size() < 2) continue;
            for (size_t k = 0; k < net.pin_access_groups.size(); ++k) {
                int encoded = k < net.preferred_pin_access.size()
                    ? net.preferred_pin_access[k] : -1;
                if (encoded < 0 && !net.pin_access_groups[k].empty())
                    encoded = net.pin_access_groups[k].front();
                if (encoded < 0) continue;
                // node.z is the db layer (0 = metal1); route layer = db - 1.
                const auto node = layer_index::decode_node(encoded, X, Y);
                if (node.z < 0 || node.z > L) continue;
                const int die = three_d_layer_to_die != nullptr
                    ? three_d_layer_to_die[std::max(0, node.z - 1)] : 0;
                const int target_db = die == 0 ? node.z + 1 : node.z - 1;
                const int lc = target_db - 1;
                if (lc < 0 || lc > 2) continue;
                if (target_db >= db::L || lc >= L) continue;
                const int target_die = three_d_layer_to_die != nullptr
                    ? three_d_layer_to_die[lc] : 0;
                const auto projection = f3dgr::embedded::projectPinReservationEdges(
                    {node.z, node.x, node.y}, target_db, db::L,
                    db::layers[target_db].dir, die, target_die,
                    layer_X[lc], layer_Y[lc]);
                for (int e = 0; e < projection.count; ++e) {
                    const auto& edge = projection.edges[e];
                    drc.pin_load[(size_t)IDX(edge.layer - 1, edge.x, edge.y)] += 1.0f;
                    ++charged;
                }
            }
        }
        printf("    [unified-cost] pin_beta=%.6g pin_charges=%lld\n",
               drc.pin_beta, charged);
        if (pin_dump != nullptr) {
            // 12-byte records: int16 l, x, y, pad; float32 pins.
            if (FILE *f = std::fopen(pin_dump, "wb")) {
                for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
                    if (drc.pin_load[(size_t)idx] <= 0.0f) continue;
                    const GridCoord gc = IDX_decode(idx);
                    struct { int16_t l, x, y, pad; float pins; } rec{
                        (int16_t)gc.l, (int16_t)gc.x, (int16_t)gc.y, 0,
                        drc.pin_load[(size_t)idx]};
                    std::fwrite(&rec, sizeof(rec), 1, f);
                }
                std::fclose(f);
            }
        }
    }
    printf("    [unified-cost] legacy_fitted_drc_enabled=%d "
           "maze_per_um=%.6g pala_per_um=%.6g\n",
           drc.enabled ? 1 : 0, maze_per_um, pala_per_um);
    fflush(stdout);
}

static void configure_cpu_threads() {
    // Validate diagnostic options on the coordinator, before parallel work.
    (void)f3dgr::diagnostics::runtimeChecks();
    (void)f3dgr::diagnostics::componentProfile();
    int requested_limit = MYGR_CPU_THREAD_LIMIT;
    if(parse_mygr_env_int("MYGR_MAX_CPU_THREADS", &requested_limit)) {
        if(requested_limit <= 0) {
            printf("[%5.1f] Ignore non-positive MYGR_MAX_CPU_THREADS=%d\n",
                   elapsed_time(), requested_limit);
            requested_limit = MYGR_CPU_THREAD_LIMIT;
        }
    }
    MYGR_CPU_THREAD_LIMIT = max(1, min(32, requested_limit));

#if defined(_OPENMP)
    omp_set_dynamic(0);
    omp_set_num_threads(MYGR_CPU_THREAD_LIMIT);
#endif

    int requested_rsmt_threads = MYGR_CPU_THREAD_LIMIT;
    if(parse_mygr_env_int("MYGR_RSMT_THREADS", &requested_rsmt_threads)) {
        if(requested_rsmt_threads <= 0) {
            printf("[%5.1f] Ignore non-positive MYGR_RSMT_THREADS=%d\n",
                   elapsed_time(), requested_rsmt_threads);
            requested_rsmt_threads = MYGR_CPU_THREAD_LIMIT;
        }
    }
    RSMT_CONSTRUCTION_THREADS =
        mygr_cpu_worker_count(requested_rsmt_threads);

    printf("[cpu] host-only backend, max_threads=%d rsmt_threads=%d (contest maximum=32)\n",
           MYGR_CPU_THREAD_LIMIT, RSMT_CONSTRUCTION_THREADS);
    fflush(stdout);
}

// R2.5 / R3.4: MYGR_PHYSICAL_ARCH=v2 defaults to the validated pure v2
// configuration (bp_fe and bp_be quality gates, 10-13): Joint PALA with the
// factorized layer DAG and bend contraction, PathFinder soft negotiation, U /
// A* detour candidates ranked in 2D (rank 1: "2D ranking, 3D commit"), HBT and
// fallback nets inside PALA, deterministic per-die tree-edge batches,
// Refinement, and a TOF-only residual Maze with a WL budget and a search
// window.  Every MYGR_* variable still overrides its knob; the per-pass
// ledger rebuild check stays a verification option (MYGR_V2_LEDGER_CHECK).
static void apply_v2_default_profile() {
    V2_COMPACT_FACTORIZED = true;
    V2_COLLAPSE_BENDS = true;
    V2_INITIAL_ACCESS_LEDGER = false;
    V2_HBT_NETS_IN_PALA = true;
    V2_FALLBACK_NETS_IN_RRR = true;
    V2_LA_PARALLEL_CHUNK = 1000000;
    V2_LA_PAR_PER_DIE = true;
    V2_LA_PAR_EDGE_BOXES = true;
    V2_LA_RRR_PASSES = 12;
    V2_LA_RRR_SOFT_PASSES = 4;
    V2_LA_RRR_SOFT_WL_X100 = 200;
    V2_LA_RRR_HISTORY_X10 = 5;
    V2_LA_RRR_KEEP_BEST = true;
    V2_LA_RRR_Z = 4;
    V2_LA_RRR_UDETOUR = 6;
    V2_LA_RRR_SCREEN_K = 8;
    V2_LA_RRR_ASTAR_MARGIN = 24;
    V2_LA_RRR_ASTAR_SCOPE = 2;
    V2_LA_RRR_RANK_N = 1;
    V2_RRR_EVALUATOR = 2;
    // D2: precanonicalized commits (bit-identical to the plain commit, q92).
    V2_LA_PRECANON = true;
    // 10-13 speed profile (q105-q107, clean timing ~1.0x geomean vs
    // baseline04 at --threads 32; bp_fe TOF 1 / WL +0.074%, bp_be TOF 76):
    // weighted A* 1.5, leave the main RRR at < 10% gain, 2 Refinement passes,
    // 2-GCell conflict tiles with a 1-GCell margin, heaviest nets first in the
    // RRR batches, PALA batch solve on 8 threads (hybrid CPU: fewer, faster
    // threads finish straggler-bound batches sooner; results do not depend on
    // the thread count), residual Maze window 8.
    V2_LA_RRR_ASTAR_HW_X10 = 15;
    V2_LA_RRR_MIN_GAIN_PCT = 10;
    V2_REFINE_PASSES = 2;
    V2_LA_PAR_TILE = 2;
    V2_LA_PAR_MARGIN = 1;
    V2_LA_PAR_ORDER = 1;
    V2_LA_THREADS = 8;
    MAZE_STRICT_TOF_ONLY = true;
    EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS = 3;
    MAZE_WL_DBU_PER_TOF = 120000.0;
    MAZE_WINDOW_MARGIN = 8;
    // Refinement ranks hot edges in 2D and 3D-commits the best 3 (q110:
    // geomean 1.00x; bp_fe TOF 0 / WL +0.078%, bp_be TOF 84 vs 76, -9% time).
    V2_REFINE_RANK_N = 3;
    // q124: indexed die-local subnet construction in the residual Maze (same
    // subnets, checked against the pairwise version; bp_be Maze 9.0 -> 7.2 s).
    MAZE_SUBNET_INDEX = 1;
}

static void apply_mygr_pala_runtime_knobs() {
    for (const char *name : {"MYGR_V2_KEEP_COARSE", "MYGR_V2_FROZEN_CANDIDATE",
                             "MYGR_V2_FROZEN_FIRST", "MYGR_V2_RRR_FROZEN",
                             "MYGR_V2_FROZEN_ONLY_IF_OVERFLOW"}) {
        if (std::getenv(name) != nullptr) {
            fprintf(stderr, "[physical-arch] %s belongs to a removed routing flow\n", name);
            exit(2);
        }
    }
    if (const char *passes = std::getenv("MYGR_FULL_STACK_PATTERN_PASSES")) {
        if (std::string(passes) != "0") {
            fprintf(stderr, "[physical-arch] the independent post-LA Pattern flow has been removed\n");
            exit(2);
        }
    }
    if (const char *router = std::getenv("MYGR_PHYSICAL_PATTERN_ROUTER")) {
        if (std::string(router) != "overflow_trunk_dag") {
            fprintf(stderr, "[physical-arch] invalid MYGR_PHYSICAL_PATTERN_ROUTER\n");
            exit(2);
        }
    }
    if(const char *arch = std::getenv("MYGR_PHYSICAL_ARCH")) {
        if(std::string(arch) != "v2") {
            fprintf(stderr, "[physical-arch] expected v2, got %s\n", arch);
            exit(2);
        }
    }
    apply_v2_default_profile();
    int via_regularized = V2_INITIAL_VIA_REGULARIZED ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_VIA_REGULARIZED", &via_regularized))
        V2_INITIAL_VIA_REGULARIZED = via_regularized != 0;
    int la_rrr_passes = V2_LA_RRR_PASSES;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_PASSES", &la_rrr_passes))
        V2_LA_RRR_PASSES = std::max(0, std::min(64, la_rrr_passes));
    int la_rrr_z = V2_LA_RRR_Z;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_Z", &la_rrr_z))
        V2_LA_RRR_Z = std::max(0, std::min(32, la_rrr_z));
    int la_rrr_z_same = V2_LA_RRR_Z_SAME_LAYER ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_Z_SAME_LAYER", &la_rrr_z_same))
        V2_LA_RRR_Z_SAME_LAYER = la_rrr_z_same != 0;
    int la_parallel_chunk = V2_LA_PARALLEL_CHUNK;
    if(parse_mygr_env_int("MYGR_V2_LA_PARALLEL_CHUNK", &la_parallel_chunk))
        V2_LA_PARALLEL_CHUNK = std::max(0, std::min(1 << 24, la_parallel_chunk));
    int la_rrr_history = V2_LA_RRR_HISTORY_X10;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_HISTORY_X10", &la_rrr_history))
        V2_LA_RRR_HISTORY_X10 = std::max(0, std::min(1000, la_rrr_history));
    int la_rrr_min_gain = V2_LA_RRR_MIN_GAIN_PCT;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_MIN_GAIN_PCT", &la_rrr_min_gain))
        V2_LA_RRR_MIN_GAIN_PCT = std::max(0, std::min(100, la_rrr_min_gain));
    int fallback_in_rrr = V2_FALLBACK_NETS_IN_RRR ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_FALLBACK_NETS_IN_RRR", &fallback_in_rrr))
        V2_FALLBACK_NETS_IN_RRR = fallback_in_rrr != 0;
    int rrr_evaluator = V2_RRR_EVALUATOR;
    if(parse_mygr_env_int("MYGR_V2_RRR_EVALUATOR", &rrr_evaluator))
        V2_RRR_EVALUATOR = std::max(0, std::min(2, rrr_evaluator));
    int optimistic_window = V2_LA_OPTIMISTIC_WINDOW;
    if(parse_mygr_env_int("MYGR_V2_LA_OPTIMISTIC_WINDOW", &optimistic_window))
        V2_LA_OPTIMISTIC_WINDOW = std::max(0, std::min(65536, optimistic_window));
    int relaxed_window = V2_LA_RELAXED_WINDOW;
    if(parse_mygr_env_int("MYGR_V2_LA_RELAXED_WINDOW", &relaxed_window))
        V2_LA_RELAXED_WINDOW = std::max(0, std::min(65536, relaxed_window));
    int relaxed_scope = V2_LA_RELAXED_SCOPE;
    if(parse_mygr_env_int("MYGR_V2_LA_RELAXED_SCOPE", &relaxed_scope))
        V2_LA_RELAXED_SCOPE = std::max(1, std::min(5, relaxed_scope));
    int optimistic_scope = V2_LA_OPTIMISTIC_SCOPE;
    if(parse_mygr_env_int("MYGR_V2_LA_OPTIMISTIC_SCOPE", &optimistic_scope))
        V2_LA_OPTIMISTIC_SCOPE = std::max(0, std::min(5, optimistic_scope));
    int optimistic_overflow = V2_LA_OPTIMISTIC_OVERFLOW ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_OPTIMISTIC_OVERFLOW", &optimistic_overflow))
        V2_LA_OPTIMISTIC_OVERFLOW = optimistic_overflow != 0;
    int precanon = V2_LA_PRECANON ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_PRECANON", &precanon))
        V2_LA_PRECANON = precanon != 0;
    int par_tile = V2_LA_PAR_TILE;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_TILE", &par_tile))
        V2_LA_PAR_TILE = std::max(1, std::min(16, par_tile));
    int par_margin = V2_LA_PAR_MARGIN;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_MARGIN", &par_margin))
        V2_LA_PAR_MARGIN = std::max(-1, std::min(64, par_margin));
    int refine_rank_n = V2_REFINE_RANK_N;
    if(parse_mygr_env_int("MYGR_V2_REFINE_RANK_N", &refine_rank_n))
        V2_REFINE_RANK_N = std::max(0, std::min(16, refine_rank_n));
    int refine_rank = V2_REFINE_RANK ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_REFINE_RANK", &refine_rank))
        V2_REFINE_RANK = refine_rank != 0;
    int par_order = V2_LA_PAR_ORDER;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_ORDER", &par_order))
        V2_LA_PAR_ORDER = std::max(0, std::min(3, par_order));
    int la_threads = V2_LA_THREADS;
    if(parse_mygr_env_int("MYGR_V2_LA_THREADS", &la_threads))
        V2_LA_THREADS = std::max(0, std::min(1024, la_threads));
    int la_intra_net = V2_LA_INTRA_NET;
    if(parse_mygr_env_int("MYGR_V2_LA_INTRA_NET", &la_intra_net))
        V2_LA_INTRA_NET = std::max(0, std::min(1000000, la_intra_net));
    int la_intra_net_arcs = V2_LA_INTRA_NET_ARCS;
    if(parse_mygr_env_int("MYGR_V2_LA_INTRA_NET_ARCS", &la_intra_net_arcs))
        V2_LA_INTRA_NET_ARCS = std::max(0, std::min(2, la_intra_net_arcs));
    int par_line_boxes = V2_LA_PAR_LINE_BOXES ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_LINE_BOXES", &par_line_boxes))
        V2_LA_PAR_LINE_BOXES = par_line_boxes != 0;
    int par_path_boxes = V2_LA_PAR_PATH_BOXES ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_PATH_BOXES", &par_path_boxes))
        V2_LA_PAR_PATH_BOXES = par_path_boxes != 0;
    int v2_profile = V2_PROFILE ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_PROFILE", &v2_profile))
        V2_PROFILE = v2_profile != 0;
    int soft_wl = V2_LA_RRR_SOFT_WL_X100;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_SOFT_WL_X100", &soft_wl))
        V2_LA_RRR_SOFT_WL_X100 = std::max(0, std::min(100000, soft_wl));
    int hbt_in_pala = V2_HBT_NETS_IN_PALA ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_HBT_NETS_IN_PALA", &hbt_in_pala))
        V2_HBT_NETS_IN_PALA = hbt_in_pala != 0;
    int refine_passes = V2_REFINE_PASSES;
    if(parse_mygr_env_int("MYGR_V2_REFINE_PASSES", &refine_passes))
        V2_REFINE_PASSES = std::max(0, std::min(16, refine_passes));
    int refine_u = V2_REFINE_UDETOUR;
    if(parse_mygr_env_int("MYGR_V2_REFINE_UDETOUR", &refine_u))
        V2_REFINE_UDETOUR = std::max(0, std::min(32, refine_u));
    int refine_z = V2_REFINE_Z;
    if(parse_mygr_env_int("MYGR_V2_REFINE_Z", &refine_z))
        V2_REFINE_Z = std::max(0, std::min(32, refine_z));
    int astar_margin = V2_LA_RRR_ASTAR_MARGIN;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_ASTAR", &astar_margin))
        V2_LA_RRR_ASTAR_MARGIN = std::max(0, std::min(128, astar_margin));
    int rank_n = V2_LA_RRR_RANK_N;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_RANK_N", &rank_n))
        V2_LA_RRR_RANK_N = std::max(0, std::min(16, rank_n));
    int path_hot = V2_LA_RRR_PATH_HOT;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_PATH_HOT", &path_hot))
        V2_LA_RRR_PATH_HOT = std::max(0, std::min(2, path_hot));
    int astar_lazy = V2_LA_RRR_ASTAR_LAZY;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_ASTAR_LAZY", &astar_lazy))
        V2_LA_RRR_ASTAR_LAZY = std::max(0, std::min(2, astar_lazy));
    int merged_cache = V2_MERGED_2D_CACHE_ON ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_MERGED_2D_CACHE", &merged_cache))
        V2_MERGED_2D_CACHE_ON = merged_cache != 0;
    int astar_hw = V2_LA_RRR_ASTAR_HW_X10;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_ASTAR_HW_X10", &astar_hw))
        V2_LA_RRR_ASTAR_HW_X10 = std::max(10, std::min(50, astar_hw));
    int astar_hw_scope = V2_LA_RRR_ASTAR_HW_SCOPE;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_ASTAR_HW_SCOPE", &astar_hw_scope))
        V2_LA_RRR_ASTAR_HW_SCOPE = std::max(1, std::min(2, astar_hw_scope));
    int astar_scope = V2_LA_RRR_ASTAR_SCOPE;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_ASTAR_SCOPE", &astar_scope))
        V2_LA_RRR_ASTAR_SCOPE = std::max(1, std::min(2, astar_scope));
    int par_edge_boxes = V2_LA_PAR_EDGE_BOXES ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_EDGE_BOXES", &par_edge_boxes))
        V2_LA_PAR_EDGE_BOXES = par_edge_boxes != 0;
    int par_umargin = V2_LA_PAR_UMARGIN ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_UMARGIN", &par_umargin))
        V2_LA_PAR_UMARGIN = par_umargin != 0;
    int par_per_die = V2_LA_PAR_PER_DIE ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_PAR_PER_DIE", &par_per_die))
        V2_LA_PAR_PER_DIE = par_per_die != 0;
    int cover_x10 = V2_LA_RRR_COVER_X10;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_COVER_X10", &cover_x10))
        V2_LA_RRR_COVER_X10 = std::max(0, std::min(1000, cover_x10));
    int screen_k = V2_LA_RRR_SCREEN_K;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_SCREEN_K", &screen_k))
        V2_LA_RRR_SCREEN_K = std::max(0, std::min(64, screen_k));
    int udetour = V2_LA_RRR_UDETOUR;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_UDETOUR", &udetour))
        V2_LA_RRR_UDETOUR = std::max(0, std::min(16, udetour));
    int keep_best = V2_LA_RRR_KEEP_BEST ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_KEEP_BEST", &keep_best))
        V2_LA_RRR_KEEP_BEST = keep_best != 0;
    int ledger_check = V2_LEDGER_CHECK;
    if(parse_mygr_env_int("MYGR_V2_LEDGER_CHECK", &ledger_check))
        V2_LEDGER_CHECK = std::max(0, std::min(2, ledger_check));
    int soft_passes = V2_LA_RRR_SOFT_PASSES;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_SOFT_PASSES", &soft_passes))
        V2_LA_RRR_SOFT_PASSES = std::max(0, std::min(64, soft_passes));
    int soft_tof = V2_LA_RRR_SOFT_TOF_X10;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_SOFT_TOF_X10", &soft_tof))
        V2_LA_RRR_SOFT_TOF_X10 = std::max(1, std::min(100000, soft_tof));
    int soft_growth = V2_LA_RRR_SOFT_GROWTH_X10;
    if(parse_mygr_env_int("MYGR_V2_LA_RRR_SOFT_GROWTH_X10", &soft_growth))
        V2_LA_RRR_SOFT_GROWTH_X10 = std::max(10, std::min(1000, soft_growth));
    int compact_factorized = V2_COMPACT_FACTORIZED ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_COMPACT_FACTORIZED", &compact_factorized))
        V2_COMPACT_FACTORIZED = compact_factorized != 0;
    int collapse_bends = V2_COLLAPSE_BENDS ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_COLLAPSE_BENDS", &collapse_bends))
        V2_COLLAPSE_BENDS = collapse_bends != 0;
    int access_ledger = V2_INITIAL_ACCESS_LEDGER ? 1 : 0;
    if(parse_mygr_env_int("MYGR_V2_ACCESS_LEDGER", &access_ledger))
        V2_INITIAL_ACCESS_LEDGER = access_ledger != 0;
    if(LOG) {
        printf("[%5.1f] Physical architecture: v2 (HBT seed -> Joint PALA -> Refinement -> Maze)\n", elapsed_time());
        fflush(stdout);
    }
}

static void apply_mygr_pattern_runtime_knobs() {
    int transaction_nets = PHYSICAL_PATTERN_TRANSACTION_NETS;
    if(parse_mygr_env_int("MYGR_PHYSICAL_PATTERN_TRANSACTION_NETS",
                          &transaction_nets)) {
        if(transaction_nets >= 1 && transaction_nets <= 1048576) {
            PHYSICAL_PATTERN_TRANSACTION_NETS = transaction_nets;
            if(LOG) {
                printf("[%5.1f] MYGR_PHYSICAL_PATTERN_TRANSACTION_NETS override: %d\n",
                       elapsed_time(), PHYSICAL_PATTERN_TRANSACTION_NETS);
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore out-of-range MYGR_PHYSICAL_PATTERN_TRANSACTION_NETS=%d (expected [1, 1048576])\n",
                   elapsed_time(), transaction_nets);
            fflush(stdout);
        }
    }

    int max_sweeps = PHYSICAL_PATTERN_MAX_SWEEPS;
    if(parse_mygr_env_int("MYGR_PHYSICAL_PATTERN_MAX_SWEEPS", &max_sweeps)) {
        if(max_sweeps >= 1 && max_sweeps <= 64) {
            PHYSICAL_PATTERN_MAX_SWEEPS = max_sweeps;
            if(LOG) {
                printf("[%5.1f] MYGR_PHYSICAL_PATTERN_MAX_SWEEPS override: %d\n",
                       elapsed_time(), PHYSICAL_PATTERN_MAX_SWEEPS);
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore out-of-range MYGR_PHYSICAL_PATTERN_MAX_SWEEPS=%d (expected [1, 64])\n",
                   elapsed_time(), max_sweeps);
            fflush(stdout);
        }
    }
    int history_to_dp = PHYSICAL_PATTERN_HISTORY_TO_DP ? 1 : 0;
    if(parse_mygr_env_int("MYGR_PHYSICAL_PATTERN_HISTORY_TO_DP",
                          &history_to_dp)) {
        if(history_to_dp == 0 || history_to_dp == 1) {
            PHYSICAL_PATTERN_HISTORY_TO_DP = history_to_dp != 0;
            if(LOG) {
                printf("[%5.1f] MYGR_PHYSICAL_PATTERN_HISTORY_TO_DP override: %d\n",
                       elapsed_time(), history_to_dp);
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore invalid MYGR_PHYSICAL_PATTERN_HISTORY_TO_DP=%d (expected 0 or 1)\n",
                   elapsed_time(), history_to_dp);
            fflush(stdout);
        }
    }


}

static void apply_mygr_stage3_runtime_knobs() {
    int maze_strict = MAZE_STRICT_TOF_ONLY ? 1 : 0;
    if(parse_mygr_env_int("MYGR_MAZE_STRICT_TOF_ONLY", &maze_strict))
        MAZE_STRICT_TOF_ONLY = maze_strict != 0;
    int maze_overflow_only = MAZE_OVERFLOW_ONLY ? 1 : 0;
    if(parse_mygr_env_int("MYGR_MAZE_OVERFLOW_ONLY", &maze_overflow_only))
        MAZE_OVERFLOW_ONLY = maze_overflow_only != 0;
    int grouped_routing = f3dgr::routing_flow::timing3d() ? 1 : 0;
    parse_mygr_env_int("MYGR_GROUPED_ROUTING", &grouped_routing);
    GROUPED_ROUTING = grouped_routing != 0;
    double maze_wl_per_tof = MAZE_WL_DBU_PER_TOF;
    if(parse_mygr_env_double("MYGR_MAZE_WL_DBU_PER_TOF", &maze_wl_per_tof))
        MAZE_WL_DBU_PER_TOF = std::max(0.0, maze_wl_per_tof);
    double maze_wl_scale = MAZE_WL_SEARCH_SCALE;
    if(parse_mygr_env_double("MYGR_MAZE_WL_SEARCH_SCALE", &maze_wl_scale) &&
       maze_wl_scale >= 1.0 && maze_wl_scale <= 1.0e6)
        MAZE_WL_SEARCH_SCALE = maze_wl_scale;
    int maze_window = MAZE_WINDOW_MARGIN;
    if(parse_mygr_env_int("MYGR_MAZE_WINDOW_MARGIN", &maze_window))
        MAZE_WINDOW_MARGIN = std::max(0, std::min(4096, maze_window));
    parse_mygr_env_int("MYGR_MAZE_REGION_PARALLEL", &MAZE_REGION_PARALLEL);
    parse_mygr_env_int("MYGR_MAZE_DEMAND_LOOKUP", &MAZE_DEMAND_LOOKUP);
    parse_mygr_env_int("MYGR_MAZE_DIE_LOCAL_ASTAR", &MAZE_DIE_LOCAL_ASTAR);
    int region_size = MAZE_REGION_SIZE;
    if (parse_mygr_env_int("MYGR_MAZE_REGION_SIZE", &region_size))
        MAZE_REGION_SIZE = std::clamp(region_size, 4, 4096);
    int local_iterations = MAZE_REGION_LOCAL_ITERATIONS;
    if (parse_mygr_env_int("MYGR_MAZE_REGION_LOCAL_ITERATIONS", &local_iterations))
        MAZE_REGION_LOCAL_ITERATIONS = std::clamp(local_iterations, 1, 16);
    int maze_micro_limit = MAZE_MICRO_ROUND_LIMIT;
    if(parse_mygr_env_int("MYGR_MAZE_MICRO_ROUND_LIMIT", &maze_micro_limit))
        MAZE_MICRO_ROUND_LIMIT = std::max(0, std::min(1000, maze_micro_limit));
    int maze_threads = EXPANDED_SOURCE_MAZE_CPU_THREADS;
    if(parse_mygr_env_int("MYGR_MAZE_THREADS", &maze_threads))
        EXPANDED_SOURCE_MAZE_CPU_THREADS = std::max(0, std::min(1024, maze_threads));
    int maze_prebuild_subnets = MAZE_PREBUILD_SUBNETS;
    if(parse_mygr_env_int("MYGR_MAZE_PREBUILD_SUBNETS", &maze_prebuild_subnets))
        MAZE_PREBUILD_SUBNETS = maze_prebuild_subnets != 0 ? 1 : 0;
    int maze_subnet_index = MAZE_SUBNET_INDEX;
    if(parse_mygr_env_int("MYGR_MAZE_SUBNET_INDEX", &maze_subnet_index))
        MAZE_SUBNET_INDEX = maze_subnet_index != 0 ? 1 : 0;
    int maze_subnet_check = MAZE_SUBNET_CHECK;
    if(parse_mygr_env_int("MYGR_MAZE_SUBNET_CHECK", &maze_subnet_check))
        MAZE_SUBNET_CHECK = maze_subnet_check != 0 ? 1 : 0;
    int maze_astar_hw = MAZE_ASTAR_HW_X10;
    if(parse_mygr_env_int("MYGR_MAZE_ASTAR_HW_X10", &maze_astar_hw))
        MAZE_ASTAR_HW_X10 = std::max(10, std::min(50, maze_astar_hw));
    int maze_micro_min = MAZE_MICRO_MIN_ACCEPT;
    if(parse_mygr_env_int("MYGR_MAZE_MICRO_MIN_ACCEPT", &maze_micro_min))
        MAZE_MICRO_MIN_ACCEPT = std::max(0, std::min(100000, maze_micro_min));
    int maze_no_ace = MAZE_NO_ACE_SEARCH ? 1 : 0;
    if(parse_mygr_env_int("MYGR_MAZE_NO_ACE_SEARCH", &maze_no_ace))
        MAZE_NO_ACE_SEARCH = maze_no_ace != 0;
    if(LOG && (MAZE_STRICT_TOF_ONLY || MAZE_WL_DBU_PER_TOF > 0.0 ||
               MAZE_WL_SEARCH_SCALE != 1.0 || MAZE_NO_ACE_SEARCH)) {
        printf("[%5.1f] v2 residual Maze: strict_tof_only=%d wl_dbu_per_tof=%.6g wl_search_scale=%.6g no_ace_search=%d\n",
               elapsed_time(), MAZE_STRICT_TOF_ONLY ? 1 : 0,
               MAZE_WL_DBU_PER_TOF, MAZE_WL_SEARCH_SCALE,
               MAZE_NO_ACE_SEARCH ? 1 : 0);
        fflush(stdout);
    }
    double stage3_budget = STAGE3_TIME_BUDGET_SEC;
    if(parse_mygr_env_double("MYGR_STAGE3_TIME_BUDGET_SEC", &stage3_budget)) {
        if(stage3_budget >= 0.0) {
            STAGE3_TIME_BUDGET_SEC = stage3_budget;
            if(LOG) {
                printf("[%5.1f] MYGR_STAGE3_TIME_BUDGET_SEC override: %.1fs\n",
                       elapsed_time(), STAGE3_TIME_BUDGET_SEC);
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore negative MYGR_STAGE3_TIME_BUDGET_SEC=%.6g\n",
                   elapsed_time(), stage3_budget);
            fflush(stdout);
        }
    }

    if(mygr_env_flag_enabled("MYGR_DISABLE_STAGE3_BUDGET")) {
        QUALITY_FIRST_DISABLE_STAGE3_BUDGET = true;
        if(LOG) {
                printf("[%5.1f] MYGR_DISABLE_STAGE3_BUDGET set: Maze Routing deadline disabled (legacy Stage3 env)\n",
                       elapsed_time());
                fflush(stdout);
            }
        }

    int stage3_maze_rounds = EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS;
    bool stage3_maze_rounds_overridden =
        parse_mygr_env_int("MYGR_STAGE3_MAZE_RRR_ROUNDS",
                           &stage3_maze_rounds);
    if(stage3_maze_rounds_overridden) {
        if(stage3_maze_rounds >= 0) {
            EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS = stage3_maze_rounds;
            if(LOG) {
                printf("[%5.1f] MYGR_STAGE3_MAZE_RRR_ROUNDS override: %d%s\n",
                       elapsed_time(), EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS,
                       EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS == 0
                           ? " (Physical 3D Maze disabled)" : "");
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore negative MYGR_STAGE3_MAZE_RRR_ROUNDS=%d\n",
                   elapsed_time(), stage3_maze_rounds);
            fflush(stdout);
        }
    }

    int stage3_max_gcell_rounds = STAGE3_MAX_GCELL_RRR_ROUNDS;
    bool stage3_rounds_overridden =
        parse_mygr_env_int("MYGR_STAGE3_MAX_GCELL_RRR_ROUNDS",
                           &stage3_max_gcell_rounds);
    if(stage3_rounds_overridden) {
        if(stage3_max_gcell_rounds > 0) {
            STAGE3_MAX_GCELL_RRR_ROUNDS = stage3_max_gcell_rounds;
            if(LOG) {
                printf("[%5.1f] STAGE3_MAX_GCELL_RRR_ROUNDS override: %d\n",
                       elapsed_time(), STAGE3_MAX_GCELL_RRR_ROUNDS);
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore non-positive STAGE3_MAX_GCELL_RRR_ROUNDS=%d\n",
                   elapsed_time(), stage3_max_gcell_rounds);
            fflush(stdout);
        }
    }
}

static void apply_mygr_max_gcell_policy_knobs(
    bool three_d_enabled,
    f3dgr::RoutingStopPolicy &routing_stop_policy) {
    double target_percent = P1_MAX_GCELL_TARGET_PERCENT;
    if(parse_mygr_env_double("MYGR_MAX_GCELL_TARGET_PERCENT",
                             &target_percent)) {
        if(target_percent > 0.0) {
            P1_MAX_GCELL_TARGET_PERCENT = target_percent;
            if(LOG) {
                printf("[%5.1f] MYGR_MAX_GCELL_TARGET_PERCENT override: %.6g%%\n",
                       elapsed_time(), P1_MAX_GCELL_TARGET_PERCENT);
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore nonpositive MYGR_MAX_GCELL_TARGET_PERCENT=%.6g\n",
                   elapsed_time(), target_percent);
            fflush(stdout);
        }
    }
    routing_stop_policy.target_max_gcell_percent =
        P1_MAX_GCELL_TARGET_PERCENT;

    P1_MAX_GCELL_PRIORITY_MODE = three_d_enabled &&
        mygr_env_flag_enabled("MYGR_ENABLE_MAX_GCELL_PRIORITY_MODE");
    routing_stop_policy.enable_max_gcell_target_gate = three_d_enabled &&
        mygr_env_flag_enabled("MYGR_ENABLE_MAX_GCELL_STOP_GATE");
    routing_stop_policy.enable_max_gcell_progress_for_stop = three_d_enabled &&
        mygr_env_flag_enabled("MYGR_ENABLE_MAX_GCELL_STOP_PROGRESS");
    if(LOG) {
        printf("[%5.1f] Max-GCell policy: diagnostic=enabled priority=%d stop_gate=%d stop_progress=%d target=%.6g%%\n",
               elapsed_time(),
               P1_MAX_GCELL_PRIORITY_MODE ? 1 : 0,
               routing_stop_policy.enable_max_gcell_target_gate ? 1 : 0,
               routing_stop_policy.enable_max_gcell_progress_for_stop ? 1 : 0,
               P1_MAX_GCELL_TARGET_PERCENT);
        fflush(stdout);
    }
}

static void apply_mygr_route_deadline_runtime_knobs() {
    double route_total_budget = ROUTE_TOTAL_TIME_BUDGET_SEC;
    if(parse_mygr_env_double("MYGR_ROUTE_TOTAL_TIME_BUDGET_SEC",
                             &route_total_budget)) {
        if(route_total_budget >= 0.0) {
            ROUTE_TOTAL_TIME_BUDGET_SEC = route_total_budget;
            if(LOG) {
                printf("[%5.1f] MYGR_ROUTE_TOTAL_TIME_BUDGET_SEC override: %.1fs\n",
                       elapsed_time(), ROUTE_TOTAL_TIME_BUDGET_SEC);
                fflush(stdout);
            }
        } else {
            printf("[%5.1f] Ignore negative MYGR_ROUTE_TOTAL_TIME_BUDGET_SEC=%.6g\n",
                   elapsed_time(), route_total_budget);
            fflush(stdout);
        }
    }

    if(mygr_env_flag_enabled("MYGR_DISABLE_ROUTE_DEADLINE")) {
        ROUTE_TOTAL_TIME_BUDGET_SEC = 0.0;
        ROUTE_DEADLINE_SEC = 0.0;
        if(LOG) {
            printf("[%5.1f] MYGR_DISABLE_ROUTE_DEADLINE set: route hard deadline disabled\n",
                   elapsed_time());
            fflush(stdout);
        }
    }
}

static graph::RoutingOverflowSummary close_3d_route_checkpoint_or_exit(
    const char *phase,
    const char *stage_name,
    bool canonicalize_metal_sharing) {
    const double cs_t0 = elapsed_time();
    graph::canonical_route_graph_refresh_dirty_cpu(phase);
    if(canonicalize_metal_sharing)
        graph::canonicalize_initial_redundant_metal_sharing_cpu();
    const double cs_t1 = elapsed_time();
    int issues = graph::canonical_route_graph_validate_final_output_cpu(phase);
    const double cs_t2 = elapsed_time();
    issues += graph::validate_original_net_contest_topology_final_output_cpu(
        phase);
    const double cs_t3 = elapsed_time();
    if(issues > 0) {
        fprintf(stderr,
                "[routing-checkpoint] fail_closed=1 stage=%s issues=%d\n",
                stage_name, issues);
        exit(2);
    }
    // Route mutations explicitly invalidate the authoritative ledger.  If the
    // caller has already rebuilt it for this unchanged canonical graph, keep
    // that exact replay instead of scanning every route a second time.
    graph::rebuild_demand_for_current_3d_flow();
    const double cs_t4 = elapsed_time();
    graph::audit_three_d_route_state_alignment_cpu(phase);
    const double cs_t5 = elapsed_time();
    if(LOG)
        graph::report_paired_hbt_assignment_consistency(phase, true);
    const double cs_t6 = elapsed_time();
    const auto cs_summary = graph::summarize_routing_overflow();
    if(LOG)
        printf("    [ckpt-split] close phase=%s refresh=%.3f validate_graph=%.3f validate_topology=%.3f rebuild_demand=%.3f audit=%.3f hbt_report=%.3f summarize=%.3f\n",
               phase, cs_t1 - cs_t0, cs_t2 - cs_t1, cs_t3 - cs_t2, cs_t4 - cs_t3, cs_t5 - cs_t4, cs_t6 - cs_t5,
               elapsed_time() - cs_t6);
    return cs_summary;
}

static f3dgr::hbt_relocation::Plan* active_input_hbt_plan = nullptr;
static const f3dgr::embedded::Problem* pin3d_problem = nullptr;
// Installed by the embedded entry point; refine the retained production trees
// and their resource journals before HBT seeding and PALA.
static std::function<void(std::vector<RsmtOverlayDeltaBuffer>&)> active_initial_tree_planner;
static std::function<void(const std::vector<int>&)> active_initial_tree_constructor;

// One side of an input HBT bond: the die-local subnet of a presplit net and
// its HBT boundary terminal, before and after a site move.
struct InputHbtSide {
    int original=-1, net=-1, terminal=-1;
    int old_db=-1,new_db=-1,old_route=-1,new_route=-1;
    // R1.5c (runtime plan): Side is copied per candidate inside the OMP region, so it
    // carries only the db::net fields assign(true) changes (no unordered_map/strings).
    // MYGR_IHBT_FIX=0 keeps the old whole-net snapshot in db_before.
    std::shared_ptr<const db::net> db_before;
    std::vector<int> db_pins, db_validation_pins, db_group;
    int db_pref=-1, db_comm=-1, db_driver=-1;
    std::vector<int> route_pins, route_db_pins;
    std::vector<routedb::net::PinAccessEndpoint> access;
    int driver=-1, driver_db=-1;
    graph::PhysicalRouteCandidateCpu candidate;
};
static bool input_hbt_fix_enabled() {
    static const bool on=[]{const char* e=std::getenv("MYGR_IHBT_FIX");return !(e&&std::atoi(e)==0);}();
    return on;
}
static void save_input_hbt_side(InputHbtSide& side,const db::net& d) {
    if(!input_hbt_fix_enabled()) {side.db_before=std::make_shared<const db::net>(d);return;}
    side.db_pins=d.pins;side.db_validation_pins=d.validation_pins;side.db_group=d.pin_access_groups[side.terminal];
    side.db_pref=d.preferred_pin_access[side.terminal];side.db_comm=d.committed_pin_access[side.terminal];
    side.db_driver=d.driver_pin;
}
static void assign_input_hbt_side(InputHbtSide& side,bool after) {
    auto& d=db::nets[side.original];auto& n=routedb::nets[side.net];
    if(!after) {
        if(side.db_before) d=*side.db_before;
        else {  // exactly the fields the after branch below changes
            d.pins=side.db_pins;d.validation_pins=side.db_validation_pins;d.pin_access_groups[side.terminal]=side.db_group;
            d.preferred_pin_access[side.terminal]=side.db_pref;d.committed_pin_access[side.terminal]=side.db_comm;
            d.driver_pin=side.db_driver;
        }
        n.pins=side.route_pins;n.pins_db_encoded=side.route_db_pins;
        n.pin_access_endpoints=side.access;n.driver_pin=side.driver;n.driver_pin_db_encoded=side.driver_db;
    } else {
        const auto replace=[](auto& values,int old,int now){for(auto& v:values)if(v==old)v=now;};
        replace(d.pins,side.old_db,side.new_db);replace(d.validation_pins,side.old_db,side.new_db);
        d.pin_access_groups[side.terminal]={side.new_db};
        d.preferred_pin_access[side.terminal]=side.new_db;d.committed_pin_access[side.terminal]=side.new_db;
        if(d.driver_pin==side.old_db)d.driver_pin=side.new_db;
        replace(n.pins,side.old_route,side.new_route);replace(n.pins_db_encoded,side.old_db,side.new_db);
        if(n.driver_pin==side.old_route)n.driver_pin=side.new_route;
        if(n.driver_pin_db_encoded==side.old_db)n.driver_pin_db_encoded=side.new_db;
        for(auto& ap:n.pin_access_endpoints) if(ap.pin_db_encoded==side.old_db) {
            ap.pin_db_encoded=side.new_db;ap.pin_route_encoded=side.new_route;
            ap.assigned_tree_encoded=side.new_route;
        }
    }
    n.calc_hpwl();
    for(int i=0;i<int(n.pins.size());++i) pins[pin_cnt_sum_cpu[side.net]+i]=n.pins[i];
}


// Commit an input HBT to site (x, y): the plan, the per-GCell HBT legality
// (old site freed, new one taken) and the fixed-HBT connectivity record.
static void move_input_hbt_site(f3dgr::hbt_relocation::Plan* plan,f3dgr::hbt_relocation::Bond& bond,
                                int x,int y,const std::array<InputHbtSide,2>& sides) {
    const auto& br=plan->problem->three_d.bonding_resources[bond.original.resource];
    const auto old=plan->problem->three_d.bondingSitePhysicalLocation(bond.original.resource,bond.bx,bond.by);
    const auto old_low=plan->problem->three_d.nearestGridFromPhysical(br.lower_tier,br.lower_access_layer,old);
    const auto old_up=plan->problem->three_d.nearestGridFromPhysical(br.upper_tier,br.upper_access_layer,old);
    const int layer=map_db_layer_to_route_layer(br.lower_access_layer);
    const int old_idx=IDX(layer,old_low.x,old_low.y);
    plan->move(bond,x,y);
    const auto now=plan->problem->three_d.bondingSitePhysicalLocation(bond.original.resource,bond.bx,bond.by);
    const auto new_low=plan->problem->three_d.nearestGridFromPhysical(br.lower_tier,br.lower_access_layer,now);
    const int new_idx=IDX(layer,new_low.x,new_low.y);
    if (!f3dgr::pin3dMode()) {
        three_d_hbt_edge_legal[old_idx]=1;three_d_hbt_edge_capacity[old_idx]=1;
        three_d_hbt_edge_upper_x[old_idx]=old_up.x;three_d_hbt_edge_upper_y[old_idx]=old_up.y;
        three_d_hbt_edge_cost[old_idx]=three_d_hbt_edge_cost[new_idx];
        three_d_hbt_edge_legal[new_idx]=0;three_d_hbt_edge_capacity[new_idx]=0;
    }
    threed::g_three_d_config.bonding_resources[bond.original.resource].blocked_sites=
        plan->problem->three_d.bonding_resources[bond.original.resource].blocked_sites;
    for(auto& c:db::fixed_hbt_connectivity.connections) if(c.instance_name==bond.original.instance_name)
        for(int k=0;k<2;++k) {
            auto& endpoint=c.endpoints[k];
            for(const auto& s:sides) if(endpoint.input_net_index==s.original) {
                const auto n=layer_index::decode_node(s.new_db,X,Y);endpoint.access={n.z,n.x,n.y};
            }
        }
}

// MYGR_LOOP_FIX=1 (N5): remove route cycles (loop-audit F335/F337: 1 net after
// layer assignment, 6 after the pattern hand-off, 8 before the MLS split on
// bp_fe).  Per net the route union is split into unit wire / via steps; HBT and
// other cross-die pairs are fixed edges.  Kruskal in ascending cost (wire um,
// via = routing_objective via_um) keeps a minimum spanning forest, so each
// cycle loses its most expensive removable edge; pins stay connected because
// evaluate_physical_route_candidate_cpu rejects a disconnected candidate.
// Not used: critical-path weights (edge choice is cost only).
static void loop_fix_routes(const char* stage) {
    static const bool on=[]{const char* e=std::getenv("MYGR_LOOP_FIX");return e&&std::atoi(e)!=0;}();
    if(!on) return;
    std::vector<float> wire,via,hbt,cap(TOTAL_GRID_SIZE);
    if(!graph::physical_overflow_trunk_detail::copyPhysicalResourceLedgers(wire,via,hbt)) return;
    hostCopy(cap.data(),capacity,sizeof(float)*TOTAL_GRID_SIZE,HOST_COPY_RUNTIME_TO_HOST);
    std::vector<float> mixed=wire;
    graph::RsmtPhysicalLayerDemandContextCpu ledger;ledger.initialize(&mixed,&cap);
    if(!ledger.ready() || !graph::seed_current_original_via_layer_context_cpu(cap,ledger)) return;
    ledger.stats_enabled=false;
    const double dbu=(double)db::def_unit;
    const double via_um=f3dgr::routing_objective::config().via_um;
    auto center_x=[&](int i){return i>=0&&i<(int)db::x_grid_center.size()?double(db::x_grid_center[i]):double(i);};
    auto center_y=[&](int i){return i>=0&&i<(int)db::y_grid_center.size()?double(db::y_grid_center[i]):double(i);};
    struct UE{int a,b;double cost;bool is_wire;};
    long long fixed_nets=0,removed=0,failed=0;double saved_um=0;
    for(int net=0;net<NET_NUM;++net) {
        const auto pairs=graph::physical_route_pairs_from_slots_cpu(net);
        if(pairs.size()<3) continue;
        std::vector<graph::MaterializedRoutePairCpu> fixed_pairs;
        std::vector<UE> units;std::set<std::pair<int,int>> seen;
        std::vector<std::pair<int,int>> fixed_ends;
        auto add_unit=[&](int l0,int x0,int y0,int l1,int x1,int y1,double cost,bool w){
            int a=IDX(l0,x0,y0),b=IDX(l1,x1,y1);if(a>b)std::swap(a,b);
            if(a!=b && seen.insert({a,b}).second) units.push_back({a,b,cost,w});
        };
        for(const auto& p:pairs) {
            const auto ca=IDX_decode(p.p0),cb=IDX_decode(p.p1);
            const bool ordinary=!p.hbt_pair && p.role==graph::MaterializedRouteRoleCpu::Ordinary;
            if(ordinary && ca.l==cb.l && (ca.x==cb.x || ca.y==cb.y)) {
                const int dx=(cb.x>ca.x)-(cb.x<ca.x),dy=(cb.y>ca.y)-(cb.y<ca.y);
                int x=ca.x,y=ca.y;
                while(x!=cb.x||y!=cb.y) {
                    const int nx=x+dx,ny=y+dy;
                    add_unit(ca.l,x,y,ca.l,nx,ny,(std::fabs(center_x(nx)-center_x(x))+std::fabs(center_y(ny)-center_y(y)))/dbu,true);
                    x=nx;y=ny;
                }
            } else if(ordinary && ca.x==cb.x && ca.y==cb.y) {
                const int dl=(cb.l>ca.l)-(cb.l<ca.l);
                for(int l=ca.l;l!=cb.l;l+=dl) add_unit(l,ca.x,ca.y,l+dl,ca.x,ca.y,via_um,false);
            } else {
                fixed_pairs.push_back(p);fixed_ends.push_back({p.p0,p.p1});
            }
        }
        std::map<int,int> parent;
        std::function<int(int)> find=[&](int v){auto it=parent.find(v);if(it==parent.end()){parent[v]=v;return v;}
            int r=v;while(parent[r]!=r)r=parent[r];while(parent[v]!=r){int n=parent[v];parent[v]=r;v=n;}return r;};
        for(const auto& e:fixed_ends){int ra=find(e.first),rb=find(e.second);if(ra!=rb)parent[ra]=rb;}
        std::stable_sort(units.begin(),units.end(),[](const UE& a,const UE& b){return a.cost<b.cost;});
        std::vector<graph::MaterializedRoutePairCpu> kept=fixed_pairs;
        long long net_removed=0;double net_um=0;
        for(const auto& u:units) {
            const int ra=find(u.a),rb=find(u.b);
            if(ra==rb){++net_removed;if(u.is_wire)net_um+=u.cost;continue;}
            parent[ra]=rb;
            graph::MaterializedRoutePairCpu q;q.p0=u.a;q.p1=u.b;kept.push_back(q);
        }
        if(net_removed==0) continue;
        graph::PhysicalRouteCandidateCpu cand;cand.net_id=net;
        unsigned long long dupe=0,w=0,v=0;
        graph::canonicalize_materialized_route_pairs_cpu(kept,cand.pairs,dupe,w,v);
        cand.hbt_edges=nets[net].selected_hbt_edges;
        graph::LaRouteTransactionCpu tx(ledger);
        if(cand.pairs.empty() || !graph::evaluate_physical_route_candidate_cpu(cand,ledger).legal || !tx.commit(cand)) {
            tx.rollback();++failed;continue;
        }
        tx.clear_journal();
        ++fixed_nets;removed+=net_removed;saved_um+=net_um;
    }
    if(fixed_nets>0) {
        graph::rebuild_authoritative_demand_from_current_routes();
        graph::canonical_route_graph_refresh_dirty_cpu("loop_fix");
    }
    printf("[%5.1f] [loop-fix] stage=%s nets=%lld edges_removed=%lld wire_um_saved=%.3f rejected_nets=%lld\n",
           elapsed_time(),stage,fixed_nets,removed,saved_um,failed);
    fflush(stdout);
}

// One boundary move updates the two die-local route transactions together.
// Keep the rest of each tree; replace only the pin-to-first-branch stem.
static int refine_input_hbt_positions(const char* phase) {
    if (f3dgr::routing_flow::timing3d()) return 0;
    using namespace f3dgr::hbt_relocation;
    auto* plan=active_input_hbt_plan;
    if(!plan || !plan->refine_after_routing ||
       !f3dgr::routing_objective::config().enabled) return 0;
    auto& timing=f3dgr::td::palaTiming();
    if(timing.reference_prepare && !timing.reference_prepare()) return 0;
    std::vector<float> wire,via,hbt,cap(TOTAL_GRID_SIZE);
    if(!graph::physical_overflow_trunk_detail::copyPhysicalResourceLedgers(wire,via,hbt)) return 0;
    hostCopy(cap.data(),capacity,sizeof(float)*TOTAL_GRID_SIZE,HOST_COPY_RUNTIME_TO_HOST);
    std::vector<float> mixed=wire;
    graph::RsmtPhysicalLayerDemandContextCpu ledger;ledger.initialize(&mixed,&cap);
    if(!ledger.ready() || !graph::seed_current_original_via_layer_context_cpu(cap,ledger))
        throw std::runtime_error("input HBT relocation cannot seed resources");
    // Nobody reads this ledger's statistics; with them off the path queries
    // of one bond's sites are read-only and run on threads (R1.5).
    ledger.stats_enabled=false;
    const double start=elapsed_time();int moved=0,attempts=0,unsupported=0;
    using Side=InputHbtSide;
    const auto assign=assign_input_hbt_side;
    for(auto& bond:plan->bonds) {
        std::array<Side,2> base;
        std::array<Stem,2> stems;
        bool supported=true;
        for(int k=0;k<2;++k) {
            const auto e=bond.ends[k];auto& s=base[k];s.original=e.net;
            auto& d=db::nets[e.net];
            const auto& name=plan->problem->nets[e.net].terminals[e.terminal].name;
            const auto pin=std::find(d.pin_names.begin(),d.pin_names.end(),name);
            if(d.subnets.size()!=1 || pin==d.pin_names.end()) {supported=false;break;}
            s.terminal=int(pin-d.pin_names.begin());s.net=d.subnets.front();
            if(!routedb::nets[s.net].selected_hbt_edges.empty()) {supported=false;break;}
            s.old_db=d.preferred_pin_access[s.terminal];
            s.old_route=map_db_encoded_pin_to_route_encoded(s.old_db);
            if(std::find(d.extra_routes.begin(),d.extra_routes.end(),s.old_db)!=d.extra_routes.end()) {supported=false;break;}
            save_input_hbt_side(s,d);auto& n=routedb::nets[s.net];
            s.route_pins=n.pins;s.route_db_pins=n.pins_db_encoded;s.access=n.pin_access_endpoints;
            s.driver=n.driver_pin;s.driver_db=n.driver_pin_db_encoded;
            std::set<Node> protected_pins;
            for(int t=0;t<int(d.pin_access_groups.size());++t) if(t!=s.terminal) {
                const auto p=layer_index::decode_node(d.preferred_pin_access[t],X,Y);
                protected_pins.insert({p.z,p.x,p.y});
            }
            std::vector<Edge> edges;
            for(const auto& p:graph::physical_route_pairs_from_slots_cpu(s.net)) {
                const auto a=IDX_decode(p.p0),b=IDX_decode(p.p1);
                edges.push_back({{a.l+1,a.x,a.y},{b.l+1,b.x,b.y}});
            }
            const auto p=layer_index::decode_node(s.old_db,X,Y);
            stems[k]=detachStem(edges,{p.z,p.x,p.y},protected_pins);
            if(!stems[k].valid) {supported=false;break;}
        }
        if(!supported) {++unsupported;continue;}
        const auto& br=plan->problem->three_d.bonding_resources[bond.original.resource];
        auto route_site=[&](int x,int y,std::array<Side,2>& sides) {
            sides=base;
            for(int k=0;k<2;++k) {
                auto& s=sides[k];const auto a=plan->access(bond,x,y,bond.ends[k]);
                if(a[0]<=0 || !IDX_in_bounds(a[0]-1,a[1],a[2])) return false;
                s.new_db=layer_index::encode_node(a[0],a[1]*Y+a[2],X,Y);
                s.new_route=IDX(a[0]-1,a[1],a[2]);
                std::vector<int> path;
                const auto z=stems[k].attachment;
                if(a[1]==z[1]&&a[2]==z[2]) {
                    path={s.new_route,IDX(z[0]-1,z[1],z[2])};
                } else {
                    if(!graph::choose_congestion_aware_rsmt_path_cpu(a[0]-1,
                        XY_KEY(a[1],a[2]),XY_KEY(z[1],z[2]),path,&ledger,
                        graph::RsmtPhysicalPathModeCpu::ReliefFallback)) return false;
                    path.insert(path.begin(),s.new_route);path.push_back(IDX(z[0]-1,z[1],z[2]));
                }
                auto& c=s.candidate;c.net_id=s.net;
                for(const auto& edge:stems[k].retained)
                    c.pairs.push_back({IDX(edge.first[0]-1,edge.first[1],edge.first[2]),IDX(edge.second[0]-1,edge.second[1],edge.second[2]),false});
                for(std::size_t j=1;j<path.size();++j) if(path[j-1]!=path[j]) c.pairs.push_back({path[j-1],path[j],false});
                std::vector<graph::MaterializedRoutePairCpu> canonical;
                unsigned long long dupe=0,w=0,v=0;
                graph::canonicalize_materialized_route_pairs_cpu(c.pairs,canonical,dupe,w,v);
                if(canonical.empty())return false;
                c.pairs=std::move(canonical);
            }
            return true;
        };
        double best=0;std::pair<int,int> best_site{bond.bx,bond.by};
        std::array<Side,2> best_sides;
        // R1.5c (runtime plan): every trial of this bond starts from the same (exactly
        // rolled back) route slots, so the before-image of nonTimingDeltaUm is shared.
        graph::NonTimingBeforeCacheCpu before_cache;
        graph::NonTimingBeforeCacheCpu* const before_cache_ptr=input_hbt_fix_enabled()?&before_cache:nullptr;
        auto trial=[&](std::array<Side,2>& sides,bool publish) {
            for(auto& s:sides) assign(s,true);
            graph::LaRouteTransactionCpu tx(ledger);
            bool ok=true;
            for(auto& s:sides) {
                if(!graph::evaluate_physical_route_candidate_cpu(s.candidate,ledger).legal || !tx.commit(s.candidate)) {ok=false;break;}
            }
            double delta=std::numeric_limits<double>::infinity();
            if(ok) {
                delta=tx.nonTimingDeltaUm(publish?nullptr:before_cache_ptr);
                if(timing.reference_validate) {
                    ok=timing.reference_validate({sides[0].original,sides[1].original},0.0,delta);
                    delta=f3dgr::timing::timingOwner().lastPublishedObjectiveDeltaUm();
                } else ok=std::isfinite(delta)&&delta<-1e-9;
            }
            const bool commit=publish&&ok;
            if(!commit) {tx.rollback();for(auto& s:sides)assign(s,false);}
            else tx.clear_journal();
            if(timing.reference_finish)timing.reference_finish(commit);
            return ok?delta:std::numeric_limits<double>::infinity();
        };
        // R1.5 (runtime plan): the site filter reads HBT demand that trial()
        // changes, so it stays serial; the attachment paths of all sites are
        // routed in parallel on the bond's starting ledger (no commit happens
        // until the trials), then the trials run serially in site order.
        // Serial before: each path saw the ledger after the earlier trials'
        // commit+rollback (ulp drift in via-shadow doubles only).
        struct SiteRoute { int x, y; bool ok=false; std::array<Side,2> sides; };
        std::vector<SiteRoute> sites;
        for(auto [x,y]:plan->candidates(bond)) {
            if(x==bond.bx&&y==bond.by) continue;
            const auto loc=plan->problem->three_d.bondingSitePhysicalLocation(bond.original.resource,x,y);
            const auto low=plan->problem->three_d.nearestGridFromPhysical(br.lower_tier,br.lower_access_layer,loc);
            const int l=map_db_layer_to_route_layer(br.lower_access_layer);
            if(!IDX_in_bounds(l,low.x,low.y))continue;
            const int index=IDX(l,low.x,low.y);
            if(!three_d_hbt_edge_legal[index]||three_d_hbt_edge_demand[index]>.001f)continue;
            sites.push_back({x,y});
        }
        static const bool serial_sites=[]{const char* e=std::getenv("MYGR_IHBT_SERIAL");return e&&std::atoi(e)!=0;}();
        if(serial_sites) {
            for(auto& site:sites) {
                site.ok=route_site(site.x,site.y,site.sides);
                if(!site.ok)continue;
                ++attempts;const double value=trial(site.sides,false);
                if(value<best-1e-9) {best=value;best_site={site.x,site.y};best_sides=std::move(site.sides);}
            }
        } else {
            std::vector<std::exception_ptr> failure(sites.size());
            #pragma omp parallel for schedule(dynamic,1) if(sites.size()>1)
            for(int i=0;i<(int)sites.size();++i) {
                try { sites[i].ok=route_site(sites[i].x,sites[i].y,sites[i].sides); }
                catch(...) { failure[i]=std::current_exception(); }
            }
            for(std::size_t i=0;i<sites.size();++i) {
                if(failure[i]) std::rethrow_exception(failure[i]);  // as the serial loop at site i
                auto& site=sites[i];
                if(!site.ok)continue;
                ++attempts;const double value=trial(site.sides,false);
                if(value<best-1e-9) {best=value;best_site={site.x,site.y};best_sides=std::move(site.sides);}
            }
        }
        if(best_site==std::make_pair(bond.bx,bond.by) || !std::isfinite(trial(best_sides,true))) continue;
        move_input_hbt_site(plan,bond,best_site.first,best_site.second,best_sides);
        ++moved;
        if(LOG)printf("    [input-hbt-move] phase=%s instance=%s site=(%d,%d) delta_J_um=%.9g count_delta=0\n",phase,bond.original.instance_name.c_str(),bond.bx,bond.by,best);
    }
    if(moved) ++f3dgr::hbt_site_topology_revision;
    graph::rebuild_authoritative_demand_from_current_routes();
    graph::canonical_route_graph_refresh_dirty_cpu("input_hbt_relocation");
    printf("    [input-hbt] stage=%s bonds=%zu candidates=%d moved=%d unsupported_stems=%d seconds=%.3f count_delta=0\n",phase,plan->bonds.size(),attempts,moved,unsupported,elapsed_time()-start);
    return moved;
}

// M1 step 1 (materials/timing_driven/2026-10-19-cugr2-mls-todo.md): move the
// input cut-net HBTs inside the grouped search, after its first pattern pass,
// with the group costs of CUGR2's aggregated layer view (ShareRoute3D eq. 6:
// a site h is priced by the two subnets' attachment paths C_B(h) + C_T(h)).
// Candidates are plan->candidates (8 octants around the pin boxes, the
// incumbent) plus the sites nearest each side's stem attachment: moving the
// HBT onto the bottom attachment hands the stem to the nearly empty top die
// at no HBT cost.  Each subnet keeps its tree; only the HBT stem (terminal to
// first branch or pin) is replaced by the cheaper of the two L paths.  The
// later complete-J refinements (after PALA / Maze) still run on top.
static int relocate_input_hbts_grouped(f3dgr::grouped_route::Model& m,
                                       std::vector<f3dgr::grouped_route::Tree>& trees) {
    namespace gr = f3dgr::grouped_route;
    namespace hc = f3dgr::heterogeneous_coarse;
    if (f3dgr::routing_flow::timing3d()) return 0;
    auto* plan = active_input_hbt_plan;
    if (plan == nullptr || !plan->refine_after_routing) return 0;
    const double start = elapsed_time();
    const double turn = f3dgr::routing_objective::config().via_um;
    int moved = 0, tried = 0, unsupported = 0;
    double gain_um = 0.0;
    auto price = [&](int net, const hc::Path& path, const gr::Evaluation& base) {
        double cost = 0.0; int previous = -1;
        for (const auto& step : path.steps) {
            cost += gr::searchPrice(m, net, step.resource, base);
            const int d = gr::Model::direction(step.resource);
            if (previous >= 0 && previous != d) cost += turn;
            previous = d;
        }
        return cost;
    };
    for (auto& bond : plan->bonds) {
        std::array<InputHbtSide, 2> sides;
        std::array<int, 2> term{{-1, -1}}, attach{{-1, -1}};
        std::array<std::vector<int>, 2> stem;
        bool ok = true;
        for (int k = 0; k < 2 && ok; ++k) {
            const auto e = bond.ends[k];
            auto& s = sides[k];
            s.original = e.net;
            auto& d = db::nets[e.net];
            const auto& name = plan->problem->nets[e.net].terminals[e.terminal].name;
            const auto pin = std::find(d.pin_names.begin(), d.pin_names.end(), name);
            if (d.subnets.size() != 1 || pin == d.pin_names.end()) { ok = false; break; }
            s.terminal = int(pin - d.pin_names.begin());
            s.net = d.subnets.front();
            if (s.net < 0 || s.net >= (int)GROUPED_ROUTE_READY.size() || !GROUPED_ROUTE_READY[s.net]) { ok = false; break; }
            s.old_db = d.preferred_pin_access[s.terminal];
            s.old_route = map_db_encoded_pin_to_route_encoded(s.old_db);
            save_input_hbt_side(s, d);
            const auto& n = routedb::nets[s.net];
            s.route_pins = n.pins; s.route_db_pins = n.pins_db_encoded; s.access = n.pin_access_endpoints;
            s.driver = n.driver_pin; s.driver_db = n.driver_pin_db_encoded;
            const auto p = layer_index::decode_node(s.old_db, X, Y);
            const auto& t = trees[s.net];
            // The boundary terminal: required, at the access GCell and on its
            // access layer (an ordinary pin may share the GCell).
            for (int v = 0; v < (int)t.nodes.size(); ++v)
                if (t.nodes[v].required && t.nodes[v].vertex.point.x == p.x && t.nodes[v].vertex.point.y == p.y &&
                    t.nodes[v].tag == p.z - 1) {
                    if (term[k] >= 0) { term[k] = -1; break; }  // ambiguous
                    term[k] = v;
                }
            if (term[k] < 0) { ok = false; break; }
            std::vector<std::vector<int>> inc(t.nodes.size());
            for (int ei = 0; ei < (int)t.edges.size(); ++ei) {
                inc[t.edges[ei].first].push_back(ei); inc[t.edges[ei].second].push_back(ei);
            }
            if (inc[term[k]].size() != 1) { ok = false; break; }
            int u = term[k], came = -1;
            for (;;) {
                int next = -1;
                for (int ei : inc[u]) if (ei != came) { next = ei; break; }
                if (next < 0) break;
                stem[k].push_back(next);
                u = t.edges[next].first == u ? t.edges[next].second : t.edges[next].first;
                came = next;
                if (t.nodes[u].required || inc[u].size() != 2) break;
            }
            attach[k] = u;
            if (u == term[k] || stem[k].empty()) ok = false;
        }
        if (!ok) { ++unsupported; continue; }
        // Price on the background without the two subnets (only the
        // connection's own resources are released).
        std::array<gr::Usage, 2> usage;
        std::array<gr::Evaluation, 2> base;
        std::array<double, 2> old_cost{};
        for (int k = 0; k < 2; ++k) {
            const int net = sides[k].net;
            usage[k] = m.usage(net, trees[net]);
            m.add(usage[k], -1);
        }
        for (int k = 0; k < 2; ++k) {
            const int net = sides[k].net;
            base[k] = gr::evaluate(m, net, trees[net]);
            for (int ei : stem[k]) old_cost[k] += price(net, trees[net].edges[ei].path, base[k]);
        }
        const auto& br = plan->problem->three_d.bonding_resources[bond.original.resource];
        const int lower_route = map_db_layer_to_route_layer(br.lower_access_layer);
        std::set<std::pair<int, int>> candidates;
        for (const auto& c : plan->candidates(bond)) candidates.insert(c);
        const auto here = plan->problem->three_d.bondingSitePhysicalLocation(bond.original.resource, bond.bx, bond.by);
        const double pitch = std::max(1.0, (double)plan->problem->hbt_pitch_dbu);
        for (int k = 0; k < 2; ++k) {
            const auto& a = trees[sides[k].net].nodes[attach[k]].vertex.point;
            const int gx = bond.bx + (int)std::lround((db::x_grid_center[a.x] - here.x) / pitch);
            const int gy = bond.by + (int)std::lround((db::y_grid_center[a.y] - here.y) / pitch);
            for (int dx = -1; dx <= 1; ++dx)
                for (int dy = -1; dy <= 1; ++dy)
                    if (plan->available(bond, gx + dx, gy + dy)) candidates.insert({gx + dx, gy + dy});
        }
        double best = -1e-9;
        std::pair<int, int> best_site{bond.bx, bond.by};
        std::array<hc::Path, 2> best_path;
        std::array<f3dgr::hbt_relocation::Node, 2> best_access{};
        for (const auto& [x, y] : candidates) {
            if (x == bond.bx && y == bond.by) continue;
            if (x < 0 || y < 0 || x >= br.num_x || y >= br.num_y || !plan->available(bond, x, y)) continue;
            const auto loc = plan->problem->three_d.bondingSitePhysicalLocation(bond.original.resource, x, y);
            const auto low = plan->problem->three_d.nearestGridFromPhysical(br.lower_tier, br.lower_access_layer, loc);
            if (!IDX_in_bounds(lower_route, low.x, low.y)) continue;
            const int index = IDX(lower_route, low.x, low.y);
            if (!three_d_hbt_edge_legal[index] || three_d_hbt_edge_demand[index] > .001f) continue;
            const auto portal=m.portal_of_site.find(index);
            if(portal!=m.portal_of_site.end()) {
                const hc::ResourceRef r{hc::ResourceKind::Portal,portal->second};
                if(gr::gdemand(m,r)+1.0>m.resources.capacity(r)+1e-9) continue;
            }
            ++tried;
            double delta = 0.0;
            std::array<hc::Path, 2> paths;
            std::array<f3dgr::hbt_relocation::Node, 2> access{};
            bool feasible = true;
            for (int k = 0; k < 2 && feasible; ++k) {
                const int net = sides[k].net;
                const auto q = plan->access(bond, x, y, bond.ends[k]);
                access[k] = q;
                if (q[0] <= 0 || !IDX_in_bounds(q[0] - 1, q[1], q[2])) { feasible = false; break; }
                const auto& a = trees[net].nodes[attach[k]].vertex;
                const hc::Point qp{q[1], q[2]};
                double best_k = std::numeric_limits<double>::infinity();
                // On the attachment itself the two nodes merge; a pin there
                // cannot merge with the boundary terminal.
                if (qp == a.point) {
                    if (trees[net].nodes[attach[k]].required) { feasible = false; break; }
                    best_k = 0.0;
                }
                for (const auto& corner : {hc::Point{a.point.x, qp.y}, hc::Point{qp.x, a.point.y}}) {
                    if (qp == a.point) break;
                    std::vector<hc::Point> corners{qp};
                    if (corner != qp && corner != a.point) corners.push_back(corner);
                    corners.push_back(a.point);
                    hc::Path path;
                    if (!gr::makePath(m, a.die, corners, path)) continue;
                    const double c = price(net, path, base[k]);
                    if (c < best_k) { best_k = c; paths[k] = path; }
                }
                if (!std::isfinite(best_k)) feasible = false;
                else delta += best_k - old_cost[k];
            }
            if (feasible && delta < best) {
                best = delta; best_site = {x, y}; best_path = paths; best_access = access;
            }
        }
        if (best_site != std::make_pair(bond.bx, bond.by)) {
            // Build both new trees first; commit only if both are trees.
            std::array<gr::Tree, 2> next;
            bool valid = true;
            for (int k = 0; k < 2 && valid; ++k) {
                gr::Tree t = trees[sides[k].net];
                std::set<int> drop(stem[k].begin(), stem[k].end());
                std::vector<hc::TreeEdge> edges;
                for (int ei = 0; ei < (int)t.edges.size(); ++ei) if (!drop.count(ei)) edges.push_back(t.edges[ei]);
                const auto q = best_access[k];
                t.nodes[term[k]].vertex.point = {q[1], q[2]};
                t.nodes[term[k]].tag = q[0] - 1;
                if (!best_path[k].steps.empty()) edges.emplace_back(term[k], attach[k], best_path[k], 1);
                else {  // the new site sits on the attachment: merge the two nodes
                    for (auto& e : edges) {
                        if (e.first == attach[k]) e.first = term[k];
                        if (e.second == attach[k]) e.second = term[k];
                    }
                }
                // Drop nodes left without edges (the old stem interior).
                std::vector<int> degree(t.nodes.size(), 0), remap(t.nodes.size(), -1);
                for (const auto& e : edges) { ++degree[e.first]; ++degree[e.second]; }
                std::vector<hc::TreeNode> nodes;
                for (int v = 0; v < (int)t.nodes.size(); ++v)
                    if (degree[v] > 0 || t.nodes[v].required) { remap[v] = (int)nodes.size(); nodes.push_back(t.nodes[v]); }
                for (auto& e : edges) { e.first = remap[e.first]; e.second = remap[e.second]; }
                t.nodes = std::move(nodes); t.edges = std::move(edges);
                // Connected tree check, then the same canonical form as load().
                valid = t.edges.size() + 1 == t.nodes.size();
                if (valid) {
                    std::vector<std::vector<int>> adj(t.nodes.size());
                    for (const auto& e : t.edges) { adj[e.first].push_back(e.second); adj[e.second].push_back(e.first); }
                    std::vector<char> seen(t.nodes.size(), 0);
                    std::vector<int> st{0}; seen[0] = 1; std::size_t reached = 1;
                    while (!st.empty()) {
                        const int v = st.back(); st.pop_back();
                        for (int w : adj[v]) if (!seen[w]) { seen[w] = 1; ++reached; st.push_back(w); }
                    }
                    valid = reached == t.nodes.size() && hc::canonicalizeGeometricResourceTree(m.resources, t);
                }
                next[k] = std::move(t);
            }
            if (valid) {
                for (int k = 0; k < 2; ++k) {
                    auto& s = sides[k];
                    trees[s.net] = std::move(next[k]);
                    const auto q = best_access[k];
                    s.new_db = layer_index::encode_node(q[0], q[1] * Y + q[2], X, Y);
                    s.new_route = IDX(q[0] - 1, q[1], q[2]);
                    assign_input_hbt_side(s, true);
                }
                move_input_hbt_site(plan, bond, best_site.first, best_site.second, sides);
                gain_um += -best;
                ++moved;
            } else ++unsupported;
        }
        for (int k = 0; k < 2; ++k) m.add(m.usage(sides[k].net, trees[sides[k].net]), 1);
    }
    if (moved) ++f3dgr::hbt_site_topology_revision;
    printf("    [grouped-hbt] bonds=%zu candidates=%d moved=%d unsupported_stems=%d group_gain_um=%.1f seconds=%.3f count_delta=0\n",
           plan->bonds.size(), tried, moved, unsupported, gain_um, elapsed_time() - start);
    fflush(stdout);
    return moved;
}

// todo section 2 M1: the cross-die via count n_via is a bonding-face lower
// bound (0 or 1 turn via per HBT end); it is checked after PALA against the
// vias placed at each HBT GCell.
struct ExcursionViaCheck { int net, x, y, ux, uy, lower_bound, upper_bound; };
static std::vector<ExcursionViaCheck> excursion_via_checks;
// (grouped J advantage, route net) of every committed excursion; M2 trades
// the free HBT budget against them (todo section 8, mu_H across stages).
static std::vector<std::pair<double, int>> excursion_values;
static std::map<int,std::string> grouped_mls_publication_reason;

// M1 (materials/timing_driven/2026-10-19-cugr2-mls-todo.md section 2 M1 and
// section 8): the grouped Pattern passes add metal-sharing excursions to the
// trees themselves (grouped_route.hpp pattern(): two unit portals per net,
// HBT budget by shadow price, complete grouped J).  Commit each pair to the
// abstract HBT plan with a compatibility view written from the same tree:
// the fields the contest escape lift publishes (topology.hpp
// apply_contest_single_die_escape_incremental_lift_cpu), with every straight
// run on its die/direction group's representative layer.  The PALA HBT
// attachment contract reads that view, so it is checked here; a net that
// fails it gets back its last portal-free tree.  Then replay the Planning
// reservation ledger as run_initial_hbt_seed_cpu does.  The net stays in the
// grouped publish, so the Frozen LA materializes the tree that was priced.
static int commit_grouped_mls_excursions(f3dgr::grouped_route::Model& m,
                                         std::vector<f3dgr::grouped_route::Tree>& trees) {
    namespace gr = f3dgr::grouped_route;
    namespace hc = f3dgr::heterogeneous_coarse;
    if (m.planar_fallback.empty()) return 0;
    const double start = elapsed_time();
    auto restore = [&](int id) {
        m.add(m.usage(id, trees[id]), -1);
        trees[id] = m.planar_fallback.at(id);
        m.add(m.usage(id, trees[id]), 1);
    };
    int committed = 0, invalid = 0, contract = 0, expanded_nets = 0, expanded_macros = 0;
    grouped_mls_publication_reason.clear();
    for (const auto& [id, fallback] : m.planar_fallback) {
        auto& t = trees[id];
        auto& n = routedb::nets[id];
        gr::Tree serialized;
        routedb::net prepared;
        gr::HbtPublicationDiagnostic diagnostic;
        if (!gr::prepareHbtPublication(m,id,t,serialized,prepared,diagnostic)) {
            const char* name=n.original_net_id>=0?db::nets[n.original_net_id].name.c_str():"?";
            grouped_mls_publication_reason[id]=diagnostic.reason;
            printf("    [grouped-mls-reject] net=%s route=%d p1=%d phase=before_publish reason=%s edge=%d "
                   "portal_steps=%d unit_portal_edges=%d mixed_portal_edges=%d parsed_hbts=%d action=restore_planar\n",
                name,id,int(gr::p1_cluster_selected.count(id)),diagnostic.reason,diagnostic.edge,
                diagnostic.portal_steps,diagnostic.unit_portal_edges,diagnostic.mixed_portal_edges,diagnostic.pairs);
            restore(id);
            if(std::strcmp(diagnostic.reason,"layer_attachment_contract")==0) ++contract;
            else ++invalid;
            continue;
        }
        if(diagnostic.mixed_portal_edges>0) {
            ++expanded_nets;expanded_macros+=diagnostic.mixed_portal_edges;
            printf("    [grouped-mls-expand] net=%s route=%d p1=%d macro_edges=%d portal_steps=%d added_edges=%d "
                   "resource_image=unchanged phase=before_publish\n",
                n.original_net_id>=0?db::nets[n.original_net_id].name.c_str():"?",id,
                int(gr::p1_cluster_selected.count(id)),diagnostic.mixed_portal_edges,
                diagnostic.portal_steps,diagnostic.expanded_edges);
        }
        // Representation-only expansion has exactly the incumbent demand;
        // publish its physical compatibility view and explicit HBT endpoints.
        n=std::move(prepared);t=std::move(serialized);
        const auto& pair=n.selected_hbt_edges;
        ++committed;
        if(gr::p1_cluster_selected.count(id))
            printf("    [p1-cluster-publish] net=%s selected_hbts=2 stage=pre_pala contract=valid physical_materialized=pending\n",
                n.original_net_id>=0?db::nets[n.original_net_id].name.c_str():"?");
        const auto gain = m.excursion_gain.find(id);
        excursion_values.push_back({gain != m.excursion_gain.end() ? gain->second
                                                                   : std::numeric_limits<double>::infinity(), id});
        // The lower bound of each end: a turn via when the wire there runs
        // across the landing direction (metal10 V below, metal11 H above).
        auto turn_bound = [&](const hc::Vertex& v, int landing_direction) {
            bool same = false, other = false;
            for (const auto& e : t.edges) {
                const auto& st = e.path.steps;
                if (st.empty() || st.front().resource.kind == hc::ResourceKind::Portal) continue;
                for (const auto& [at, step] : {std::make_pair(e.path.vertices.front(), st.front()),
                                               std::make_pair(e.path.vertices.back(), st.back())})
                    if (at == v) (gr::Model::direction(step.resource) == landing_direction ? same : other) = true;
            }
            return other && !same ? 1 : 0;
        };
        for (const auto& h : pair)
            excursion_via_checks.push_back({id, h.x, h.y, h.upper_x, h.upper_y,
                                            turn_bound({0, {h.x, h.y}}, 1), turn_bound({1, {h.upper_x, h.upper_y}}, 0)});
        if (LOG)
            printf("    [grouped-mls-net] net=%d name=%s hbt=(%d,%d)-(%d,%d)\n", id,
                   n.original_net_id >= 0 && n.original_net_id < (int)db::nets.size()
                       ? db::nets[n.original_net_id].name.c_str() : "?",
                   pair[0].x, pair[0].y, pair[1].x, pair[1].y);
    }
    if (committed > 0) {
        // Same tail as run_initial_hbt_seed_cpu (app.hpp): the Planning HBT
        // reservation ledger read by PALA was replayed before the grouped
        // search, so replay it with the new pairs before materialization.
        std::vector<int> unused_nets;
        Lshape_route::validate_abstract_hbt_seed_plan_for_initial(unused_nets);
        Lshape_route::rebuild_paired_hbt_assignment_table_for_lshape();
    }
    printf("    [grouped-mls] borrowed=%zu committed=%d invalid=%d contract_rejects=%d budget_pairs=%d seconds=%.3f expanded_nets=%d expanded_macros=%d\n",
           m.planar_fallback.size(), committed, invalid, contract, f3dgr::grouped_route::excursion_budget_pairs,
           elapsed_time() - start,expanded_nets,expanded_macros);
    fflush(stdout);
    return committed;
}

// R2.1 diagnostic: MYGR_DUMP_DEMAND=<path> writes every routable wire
// edge as a 16-byte record (int16 l,x,y; int8 die,dir; float32 demand,
// capacity) so baseline and v2 congestion maps can be compared offline;
// MYGR_DUMP_DEMAND_PRE_MAZE=<path> writes the same image before physical
// Maze (the PALA result).
static void dump_demand_file(const char* dump_path) {
    hostSynchronize();
    vector<float> dump_d(TOTAL_GRID_SIZE), dump_c(TOTAL_GRID_SIZE);
    hostCopy(dump_d.data(), demand, sizeof(float) * (size_t)TOTAL_GRID_SIZE,
             HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(dump_c.data(), capacity, sizeof(float) * (size_t)TOTAL_GRID_SIZE,
             HOST_COPY_RUNTIME_TO_HOST);
    FILE *dump_file = std::fopen(dump_path, "wb");
    size_t dump_records = 0;
    if(dump_file != nullptr) {
        for(int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            const GridCoord gc = IDX_decode(idx);
            const int dir = (gc.l & 1) ^ DIR;
            const bool routable = (dir == 0 && gc.x + 1 < layer_X[gc.l]) ||
                                  (dir == 1 && gc.y + 1 < layer_Y[gc.l]);
            if(!routable) continue;
            if(dump_d[idx] <= 0.0f && dump_c[idx] <= 0.0f) continue;
            struct { int16_t l, x, y; int8_t die, dir; float dem, cap; } rec;
            rec.l = (int16_t)gc.l; rec.x = (int16_t)gc.x; rec.y = (int16_t)gc.y;
            rec.die = (int8_t)((three_d_enabled && three_d_layer_to_die != nullptr)
                                   ? three_d_layer_to_die[gc.l] : 0);
            rec.dir = (int8_t)dir;
            rec.dem = dump_d[idx]; rec.cap = dump_c[idx];
            std::fwrite(&rec, sizeof(rec), 1, dump_file);
            dump_records++;
        }
        std::fclose(dump_file);
    }
    if(LOG) {
        printf("[%5.1f] Demand dump: %s records=%zu\n", elapsed_time(),
               dump_path, dump_records);
        fflush(stdout);
    }
}

// T3-1 state. hard cap of every pin-load edge before the derating (equal to the
// current capacity when the switch is off), and the setup counters.
static std::vector<float> g_pin_hard_cap;
static long long g_pin_edges_derated = 0;
static double g_pin_ratio_sum = 0.0;

// cap'_e = cap_e * r(x), x = cong_e / cap_e, cong_e = pin_load_e + w * RUDY_e
// (all tracks), r(x) = rmin + (1 - rmin) * (1 + e^{-k mid}) / (1 + e^{k (x - mid)}),
// r(0) = 1, r -> rmin for x >> mid (SPRoute2 eq 3-5 shape; per-layer parameters
// collapsed to one set). Route layers 0-2 only (metal2-4); at least one track (or
// the original capacity when smaller) stays. Capacity enters overflow and the
// RRR termination everywhere because db::capacity and the runtime array change.
static void apply_pin_softcap() {
    const auto &drc = f3dgr::routing_congestion_potential::drcPotential();
    if (drc.pin_load.empty()) return;
    hostSynchronize();
    std::vector<float> cap((size_t)TOTAL_GRID_SIZE);
    hostCopy(cap.data(), capacity, sizeof(float) * (size_t)TOTAL_GRID_SIZE,
             HOST_COPY_RUNTIME_TO_HOST);
    g_pin_hard_cap.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
    for (int i = 0; i < TOTAL_GRID_SIZE; ++i)
        if (drc.pin_load[(size_t)i] > 0.0f) g_pin_hard_cap[(size_t)i] = cap[(size_t)i];
    if (!pin_softcap_on()) return;
    double rmin = 0.5, mid = 1.0, k = 4.0, w = 1.0;
    parse_mygr_env_double("MYGR_PIN_SOFTCAP_RMIN", &rmin);
    parse_mygr_env_double("MYGR_PIN_SOFTCAP_MID", &mid);
    parse_mygr_env_double("MYGR_PIN_SOFTCAP_K", &k);
    parse_mygr_env_double("MYGR_PIN_SOFTCAP_W", &w);
    rmin = std::min(1.0, std::max(0.0, rmin));
    // RUDY: per multi-pin net with bounding box bw x bh gcells, horizontal wire
    // 1/bh and vertical wire 1/bw tracks per covered gcell (difference arrays).
    const int W = X + 2, H = Y + 2;
    std::vector<double> dh((size_t)W * H, 0.0), dv((size_t)W * H, 0.0);
    auto box_add = [&](std::vector<double>& a, int x0, int y0, int x1, int y1, double v) {
        a[(size_t)x0 * H + y0] += v; a[(size_t)(x1 + 1) * H + y0] -= v;
        a[(size_t)x0 * H + y1 + 1] -= v; a[(size_t)(x1 + 1) * H + y1 + 1] += v;
    };
    for (const auto &net : db::nets) {
        if (net.pin_access_groups.size() < 2) continue;
        int x0 = X, y0 = Y, x1 = -1, y1 = -1;
        for (size_t q = 0; q < net.pin_access_groups.size(); ++q) {
            int enc = q < net.preferred_pin_access.size() ? net.preferred_pin_access[q] : -1;
            if (enc < 0 && !net.pin_access_groups[q].empty()) enc = net.pin_access_groups[q].front();
            if (enc < 0) continue;
            const auto node = layer_index::decode_node(enc, X, Y);
            if (node.x < 0 || node.x >= X || node.y < 0 || node.y >= Y) continue;
            x0 = std::min(x0, node.x); x1 = std::max(x1, node.x);
            y0 = std::min(y0, node.y); y1 = std::max(y1, node.y);
        }
        if (x1 < x0) continue;
        box_add(dh, x0, y0, x1, y1, 1.0 / (y1 - y0 + 1));
        box_add(dv, x0, y0, x1, y1, 1.0 / (x1 - x0 + 1));
    }
    for (int x = 0; x < X; ++x)
        for (int y = 0; y < Y; ++y) {
            auto at = [&](std::vector<double>& a, int xx, int yy) -> double& { return a[(size_t)xx * H + yy]; };
            if (x) { at(dh, x, y) += at(dh, x - 1, y); at(dv, x, y) += at(dv, x - 1, y); }
            if (y) { at(dh, x, y) += at(dh, x, y - 1); at(dv, x, y) += at(dv, x, y - 1);
                     if (x) { at(dh, x, y) -= at(dh, x - 1, y - 1); at(dv, x, y) -= at(dv, x - 1, y - 1); } }
        }
    // same-direction layers per die share the net-level RUDY equally
    std::vector<int> same(L, 1);
    for (int l = 0; l < L; ++l) {
        int n = 0;
        for (int m = 0; m < L; ++m)
            if (((m & 1) ^ DIR) == ((l & 1) ^ DIR) &&
                (three_d_layer_to_die == nullptr || three_d_layer_to_die[m] == three_d_layer_to_die[l])) ++n;
        same[l] = std::max(1, n);
    }
    const double e0 = std::exp(-k * mid);
    for (int l = 0; l <= 2 && l < L; ++l)
        for (int x = 0; x < layer_X[l]; ++x)
            for (int y = 0; y < layer_Y[l]; ++y) {
                const int idx = IDX(l, x, y);
                const double c = cap[(size_t)idx];
                if (!(c > 1e-9)) continue;
                const bool horiz = ((l & 1) ^ DIR) == 0;
                const double rudy = (horiz ? dh : dv)[(size_t)x * H + y] / same[l];
                const double cong = drc.pin_load[(size_t)idx] + w * rudy;
                if (!(cong > 0.0)) continue;
                double r = rmin + (1.0 - rmin) * (1.0 + e0) / (1.0 + std::exp(k * (cong / c - mid)));
                r = std::min(1.0, std::max(rmin, r));
                double nc = std::max(std::min(c, 1.0), c * r);
                if (!(nc < c - 1e-9)) continue;
                cap[(size_t)idx] = (float)nc;
                db::capacity[l + 1][x][y] = nc;
                ++g_pin_edges_derated; g_pin_ratio_sum += nc / c;
            }
    hostCopy(capacity, cap.data(), sizeof(float) * (size_t)TOTAL_GRID_SIZE, HOST_COPY_HOST_TO_RUNTIME);
    refresh_ordinary_via_capacity_from_tracks_cpu();
    hostSynchronize();
}

// Final report: overflow of the pin-load edges against the hard (pre-derating)
// capacity and against the current (soft) capacity.
static void report_pin_softcap(const char *stage) {
    const auto &drc = f3dgr::routing_congestion_potential::drcPotential();
    if (!pin_softcap_requested() || drc.pin_load.empty() || g_pin_hard_cap.empty()) return;
    hostSynchronize();
    std::vector<float> d((size_t)TOTAL_GRID_SIZE), c((size_t)TOTAL_GRID_SIZE);
    hostCopy(d.data(), demand, sizeof(float) * (size_t)TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(c.data(), capacity, sizeof(float) * (size_t)TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    double of_hard = 0.0, of_soft = 0.0, total_l02 = 0.0; long long cells = 0, over_hard = 0;
    for (int i = 0; i < TOTAL_GRID_SIZE; ++i) {
        const GridCoord gc = IDX_decode(i);
        if (gc.l < 0 || gc.l > 2) continue;
        const bool pin = drc.pin_load[(size_t)i] > 0.0f;
        const double hard = pin ? (double)g_pin_hard_cap[(size_t)i] : (double)c[(size_t)i];
        const double oh = std::max(0.0, (double)d[(size_t)i] - hard);
        total_l02 += oh;
        if (!pin) continue;
        ++cells;
        of_hard += oh; over_hard += oh > 0.0;
        of_soft += std::max(0.0, (double)d[(size_t)i] - c[(size_t)i]);
    }
    printf("    [pin-softcap] stage=%s active=%d edges_derated=%lld mean_ratio=%.4f "
           "pin_cell_of_hard=%.1f pin_cell_of_soft=%.1f pin_cell_edges=%lld pin_cells_over_hard=%lld total_of_l02=%.1f\n",
           stage, pin_softcap_on() ? 1 : 0, g_pin_edges_derated,
           g_pin_edges_derated ? g_pin_ratio_sum / (double)g_pin_edges_derated : 1.0,
           of_hard, of_soft, cells, over_hard, total_l02);
    if (pin_softcap_on()) {
        // [final-of-hard]: whole-grid total overflow on the hard (pre-derating) capacity vs the derated one,
        // same summarize_routing_overflow formula (report-only; nothing reads it).
        std::vector<float> hard_all(c);
        for (int i = 0; i < TOTAL_GRID_SIZE; ++i)
            if (drc.pin_load[(size_t)i] > 0.0f) hard_all[(size_t)i] = g_pin_hard_cap[(size_t)i];
        const double of_hard_all = graph::summarize_routing_overflow(hard_all.data()).total_overflow;
        const double of_soft_all = graph::summarize_routing_overflow().total_overflow;
        printf("    [final-of-hard] stage=%s final_of_hard=%.6g final_of_soft=%.6g\n", stage, of_hard_all, of_soft_all);
    }
    fflush(stdout);
}

// Probe B (todo section 11, problem 1): MYGR_PROBE_DEMAND_DIR=<dir> writes
// the demand image (dump_demand_file format) at each stage as <dir>/<stage>.bin;
// the grouped model writes its column prediction as <dir>/grouped.bin.
static void probe_demand(const char* stage) {
    const char* dir = std::getenv("MYGR_PROBE_DEMAND_DIR");
    if (dir == nullptr || *dir == '\0') return;
    dump_demand_file((std::string(dir) + "/" + stage + ".bin").c_str());
}

// Probe D (todo section 11, problem 1): pin access GCells, one row per db
// pin (net, pin index, route layer, x, y, die) at the given stage, to relate
// metal2 OF and DRC to pin density.  <dir>/pins_<stage>.tsv.
static void probe_pins(const char* stage) {
    const char* dir = std::getenv("MYGR_PROBE_DEMAND_DIR");
    if (dir == nullptr || *dir == '\0') return;
    FILE* f = std::fopen((std::string(dir) + "/pins_" + stage + ".tsv").c_str(), "w");
    if (f == nullptr) return;
    std::fprintf(f, "net\tpin\tl\tx\ty\tdie\n");
    for (int n = 0; n < (int)db::nets.size(); ++n) {
        const auto& d = db::nets[n];
        for (int k = 0; k < (int)d.preferred_pin_access.size(); ++k) {
            const auto p = layer_index::decode_node(d.preferred_pin_access[k], X, Y);
            const int l = p.z - 1;
            const int die = (three_d_enabled && three_d_layer_to_die != nullptr && l >= 0 && l < L)
                                ? three_d_layer_to_die[l] : 0;
            std::fprintf(f, "%d\t%d\t%d\t%d\t%d\t%d\n", n, k, l, p.x, p.y, die);
        }
    }
    std::fclose(f);
}

static void report_excursion_vias() {
    if (excursion_via_checks.empty()) return;
    long long ends = 0, bound = 0, actual = 0, above = 0;
    int worst = 0;
    std::map<int, int> excess;
    for (const auto& c : excursion_via_checks) {
        std::set<int> lower, upper;
        for (const auto& p : graph::physical_route_pairs_from_slots_cpu(c.net)) {
            if (p.hbt_pair || p.p0 < 0 || p.p1 < 0) continue;
            const auto a = IDX_decode(p.p0), b = IDX_decode(p.p1);
            if (a.x != b.x || a.y != b.y || std::abs(a.l - b.l) != 1) continue;
            const int lo = std::min(a.l, b.l);
            if (three_d_layer_to_die[lo] != three_d_layer_to_die[lo + 1]) continue;
            if (three_d_layer_to_die[lo] == 0 && a.x == c.x && a.y == c.y) lower.insert(lo);
            if (three_d_layer_to_die[lo] == 1 && a.x == c.ux && a.y == c.uy) upper.insert(lo);
        }
        for (const auto& [b, cuts] : {std::make_pair(c.lower_bound, (int)lower.size()),
                                      std::make_pair(c.upper_bound, (int)upper.size())}) {
            ++ends; bound += b; actual += cuts; above += cuts > b;
            worst = std::max(worst, cuts - b); ++excess[cuts - b];
        }
    }
    printf("    [grouped-mls-vias] hbt_ends=%lld bound_cuts=%lld actual_cuts=%lld ends_above_bound=%lld worst_excess=%d excess=",
           ends, bound, actual, above, worst);
    for (const auto& [k, v] : excess) printf("%d:%d,", k, v);
    printf("\n");
    fflush(stdout);
}

// MYGR_LA_PINVIA=1 (notes/struct_la_pinvia.md): price low-layer metal at pin
// GCells during physical LA only.  MYGR_LA_PINVIA_REPORT=1 prints the MECH
// counters without pricing.  Both unset = no table, no output.
static bool la_pinvia_on() {
    const char *e = std::getenv("MYGR_LA_PINVIA");
    return e != nullptr && std::atoi(e) != 0;
}
static bool la_pinvia_report() {
    const char *e = std::getenv("MYGR_LA_PINVIA_REPORT");
    return la_pinvia_on() || (e != nullptr && std::atoi(e) != 0);
}

// Pins per cell on the two route layers next to each pin's layer (same die).
static void build_la_pinvia_table(bool price) {
    auto &pv = f3dgr::routing_congestion_potential::pinViaPrice();
    pv.pin_conflict.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
    pv.conflict_k.assign((size_t)TOTAL_GRID_SIZE, (signed char)-1);
    long long pins = 0, charges = 0;
    for (const auto &net : db::nets) {
        for (size_t k = 0; k < net.pin_access_groups.size(); ++k) {
            int encoded = k < net.preferred_pin_access.size()
                ? net.preferred_pin_access[k] : -1;
            if (encoded < 0 && !net.pin_access_groups[k].empty())
                encoded = net.pin_access_groups[k].front();
            if (encoded < 0) continue;
            const auto node = layer_index::decode_node(encoded, X, Y);
            if (node.z < 0 || node.z > L) continue;
            const int die = three_d_layer_to_die != nullptr
                ? three_d_layer_to_die[std::max(0, std::min(L - 1, node.z - 1))] : 0;
            ++pins;
            for (int kk = 0; kk < 2; ++kk) {
                // db layer z = route layer z - 1; die 0 goes up, die 1 down.
                const int lc = die == 0 ? node.z + kk : node.z - 2 - kk;
                if (lc < 0 || lc >= L) continue;
                if (three_d_layer_to_die != nullptr && three_d_layer_to_die[lc] != die) continue;
                if (node.x < 0 || node.y < 0 || node.x >= layer_X[lc] || node.y >= layer_Y[lc]) continue;
                const int cell = IDX(lc, node.x, node.y);
                pv.pin_conflict[(size_t)cell] += 1.0f;
                pv.conflict_k[(size_t)cell] = (signed char)kk;
                ++charges;
            }
        }
    }
    // Calibration (memory drc-mechanism / V2_MATH_MODELS U.20 cont.):
    // 31.3 m2 markers per 1000 (m2 through-cell x pin), 4.3 per 1000
    // (low stack x pin); m3 wire scaled by the bp_be m3/m2 Short ratio
    // 1227/3294 (round-20 violation source).  Marker -> um by
    // MYGR_LA_PINVIA_PRICE_UM (default 300 = E27 DRC price), um -> frozen-LA
    // regularized unit by pala_per_um = 2 * dbu / mean_edge_dbu (app.cpp U1).
    double price_um = 300.0;
    parse_mygr_env_double("MYGR_LA_PINVIA_PRICE_UM", &price_um);
    if (!std::isfinite(price_um) || price_um < 0.0) price_um = 300.0;
    double length_sum = 0.0; long long length_count = 0;
    for (int len : db::x_edge_len) { length_sum += len; length_count++; }
    for (int len : db::y_edge_len) { length_sum += len; length_count++; }
    const double mean_edge_dbu = length_count > 0 ? length_sum / (double)length_count : 0.0;
    const double soft_wl = V2_LA_RRR_SOFT_WL_X100 > 0 ? V2_LA_RRR_SOFT_WL_X100 / 100.0 : 2.0;
    const double pala_per_um = mean_edge_dbu > 0.0 ? soft_wl * (double)db::def_unit / mean_edge_dbu : 0.0;
    const double per_marker = price_um * pala_per_um;
    pv.wire_per_pin[0] = per_marker * 0.0313;
    pv.wire_per_pin[1] = per_marker * 0.0313 * (1227.0 / 3294.0);
    pv.via_per_pin = per_marker * 0.0043;
    pv.pala_per_um = pala_per_um > 0.0 ? pala_per_um : 1.0;
    pv.enabled = price;
    printf("    [la-pinvia] table on=%d pins=%lld charges=%lld price_um=%.6g pala_per_um=%.6g "
           "wire_per_pin=(%.6g,%.6g) via_per_pin=%.6g\n",
           price ? 1 : 0, pins, charges, price_um, pala_per_um,
           pv.wire_per_pin[0], pv.wire_per_pin[1], pv.via_per_pin);
    fflush(stdout);
}

// MECH counters on the current route image (decision unit = route step).
static void report_la_pinvia(const char *stage) {
    const auto &pv = f3dgr::routing_congestion_potential::pinViaPrice();
    if (pv.pin_conflict.empty()) return;
    double thru[2] = {0.0, 0.0};        // sum over wire steps of P/2 per end, by k
    long long wire_steps[2] = {0, 0};   // wire steps on k-layers touching P>0
    double via_pin = 0.0;               // sum over low via steps of (P_lo+P_hi)/2
    long long via_low = 0, via_bottom = 0, via_pin_steps = 0;
    for (int net_id = 0; net_id < NET_NUM; ++net_id) {
        for (const auto &p : graph::physical_route_pairs_from_slots_cpu(net_id)) {
            if (p.hbt_pair || p.p0 < 0 || p.p1 < 0) continue;
            const auto a = IDX_decode(p.p0), b = IDX_decode(p.p1);
            if (a.l == b.l) {
                if (a.x != b.x && a.y != b.y) continue;
                const int n = std::abs(a.x - b.x) + std::abs(a.y - b.y);
                const int dx = (b.x > a.x) - (b.x < a.x), dy = (b.y > a.y) - (b.y < a.y);
                for (int s = 0; s < n; ++s) {
                    const int c0 = IDX(a.l, a.x + s * dx, a.y + s * dy);
                    const int c1 = IDX(a.l, a.x + (s + 1) * dx, a.y + (s + 1) * dy);
                    for (int c : {c0, c1}) {
                        const int k = pv.conflict_k[(size_t)c];
                        const double pc = pv.pin_conflict[(size_t)c];
                        if (k < 0 || pc <= 0.0) continue;
                        thru[k] += 0.5 * pc;
                    }
                    const int k0 = pv.conflict_k[(size_t)c0], k1 = pv.conflict_k[(size_t)c1];
                    const int k = k0 >= 0 ? k0 : k1;
                    if (k >= 0) ++wire_steps[k];
                }
            } else if (a.x == b.x && a.y == b.y) {
                for (int l = std::min(a.l, b.l); l < std::max(a.l, b.l); ++l) {
                    if (three_d_layer_to_die != nullptr &&
                        three_d_layer_to_die[l] != three_d_layer_to_die[l + 1]) continue;
                    if (three_d_layer_to_die == nullptr || three_d_layer_to_die[l] == 0) ++via_bottom;
                    const int lo = IDX(l, a.x, a.y), hi = IDX(l + 1, a.x, a.y);
                    if (pv.conflict_k[(size_t)lo] < 0 && pv.conflict_k[(size_t)hi] < 0) continue;
                    ++via_low;
                    const double pp = 0.5 * (pv.pin_conflict[(size_t)lo] + pv.pin_conflict[(size_t)hi]);
                    if (pp > 0.0) { via_pin += pp; ++via_pin_steps; }
                }
            }
        }
    }
    printf("    [la-pinvia] stage=%s on=%d wire_thru_pin_k0=%.1f wire_thru_pin_k1=%.1f "
           "wire_steps_k0=%lld wire_steps_k1=%lld via_low=%lld via_pin_steps=%lld via_pin=%.1f "
           "bottom_die_vias=%lld\n",
           stage, pv.enabled ? 1 : 0, thru[0], thru[1], wire_steps[0], wire_steps[1],
           via_low, via_pin_steps, via_pin, via_bottom);
    fflush(stdout);
}

// mu_H exchange (todo section 8): an excursion gives its HBT pair back to the
// free budget.  Without the two HBTs and the top-die run its route falls into
// two bottom-die parts, one at each HBT; the nearest node pair of the parts is
// joined by the congestion-aware pattern path on the current ledger (the
// router of the input HBT stems), and stubs that no longer lead to a pin GCell
// are dropped.  The caller judges the result by the complete J.
static bool excursion_revoke_candidate(int rnet, graph::RsmtPhysicalLayerDemandContextCpu& ledger,
                                       graph::PhysicalRouteCandidateCpu& out) {
    const auto& hbts = routedb::nets[rnet].selected_hbt_edges;
    const int db_net = routedb::nets[rnet].original_net_id;
    if (hbts.size() != 2 || db_net < 0 || db_net >= (int)db::nets.size()) return false;
    std::map<int, std::set<int>> adj;
    auto add_units = [&](int p0, int p1) {
        GridCoord a = IDX_decode(p0); const GridCoord b = IDX_decode(p1);
        if (a.l != b.l && (a.x != b.x || a.y != b.y)) return false;
        while (a.l != b.l || a.x != b.x || a.y != b.y) {
            GridCoord n = a;
            if (a.l != b.l) n.l += a.l < b.l ? 1 : -1;
            else if (a.x != b.x) n.x += a.x < b.x ? 1 : -1;
            else n.y += a.y < b.y ? 1 : -1;
            const int u = IDX(a.l, a.x, a.y), v = IDX(n.l, n.x, n.y);
            adj[u].insert(v); adj[v].insert(u);
            a = n;
        }
        return true;
    };
    for (const auto& p : graph::physical_route_pairs_from_slots_cpu(rnet)) {
        if (p.hbt_pair) continue;
        const GridCoord a = IDX_decode(p.p0), b = IDX_decode(p.p1);
        if (three_d_layer_to_die[a.l] != 0 || three_d_layer_to_die[b.l] != 0) continue;
        if (!add_units(p.p0, p.p1)) return false;
    }
    auto part_of = [&](int root) {
        std::set<int> seen;
        for (std::vector<int> st{root}; !st.empty();) {
            const int v = st.back(); st.pop_back();
            if (!seen.insert(v).second) continue;
            for (int nb : adj[v]) st.push_back(nb);
        }
        return seen;
    };
    const int r0 = IDX(hbts[0].lower_l, hbts[0].x, hbts[0].y), r1 = IDX(hbts[1].lower_l, hbts[1].x, hbts[1].y);
    if (!adj.count(r0) || !adj.count(r1)) return false;
    const auto first = part_of(r0), second = part_of(r1);
    if (first.count(r1) || first.size() + second.size() != adj.size()) return false;
    // Shortest planar join first, fewest vias among those.
    int best_a = -1, best_b = -1;
    std::pair<int, int> best{std::numeric_limits<int>::max(), 0};
    for (int a : first) {
        const GridCoord ga = IDX_decode(a);
        for (int b : second) {
            const GridCoord gb = IDX_decode(b);
            const std::pair<int, int> d{std::abs(ga.x - gb.x) + std::abs(ga.y - gb.y), std::abs(ga.l - gb.l)};
            if (d < best) { best = d; best_a = a; best_b = b; }
        }
    }
    const GridCoord ga = IDX_decode(best_a), gb = IDX_decode(best_b);
    std::vector<int> path;
    if ((ga.x != gb.x || ga.y != gb.y) &&
        !graph::choose_congestion_aware_rsmt_path_cpu(ga.l, XY_KEY(ga.x, ga.y), XY_KEY(gb.x, gb.y), path, &ledger,
                                                      graph::RsmtPhysicalPathModeCpu::ReliefFallback))
        return false;
    path.insert(path.begin(), best_a); path.push_back(best_b);
    for (std::size_t j = 1; j < path.size(); ++j)
        if (path[j - 1] != path[j] && !add_units(path[j - 1], path[j])) return false;
    std::set<std::pair<int, int>> pin_xy;
    const auto& d = db::nets[db_net];
    for (int k = 0; k < (int)d.pin_access_groups.size(); ++k) {
        int access = k < (int)d.committed_pin_access.size() ? d.committed_pin_access[k] : -1;
        if (access < 0 && k < (int)d.preferred_pin_access.size()) access = d.preferred_pin_access[k];
        if (access < 0) return false;
        const auto p = layer_index::decode_node(access, X, Y);
        pin_xy.insert({p.x, p.y});
    }
    for (bool again = true; again;) {
        again = false;
        for (auto& [v, nbs] : adj) {
            if (nbs.size() != 1) continue;
            const GridCoord g = IDX_decode(v);
            if (pin_xy.count({g.x, g.y})) continue;
            const int nb = *nbs.begin();
            nbs.clear(); adj[nb].erase(v); again = true;
        }
    }
    std::vector<graph::MaterializedRoutePairCpu> raw;
    for (const auto& [a, nbs] : adj)
        for (int b : nbs)
            if (a < b) raw.push_back({a, b, false, graph::MaterializedRouteRoleCpu::Ordinary, -1});
    out = {};
    out.net_id = rnet;
    unsigned long long duplicate = 0, wire_merges = 0, via_merges = 0;
    graph::canonicalize_materialized_route_pairs_cpu(raw, out.pairs, duplicate, wire_merges, via_merges);
    return !out.pairs.empty();
}

// Model M2 (materials/timing_driven/2026-10-19-cugr2-mls-todo.md): DRT runs
// GuideProcessor per frNet and rebuilds each net as a min-length tree inside
// its guide (model I).  Every negative-slack net may be split into one MLS
// chain SN0-HBT-SN1-HBT-SN2 (timing_owner mlsSplitPlan, G2-b): candidate
// subtrees are ranked by weighted Elmore mass (paper 02; Pathak & Lim 2009),
// the subtree becomes its own bottom subnet fed by a top-die trunk along our
// tree's path from the driver, so DRT cannot shortcut across the parts.  HBT
// sites are searched over the whole free set, not a fixed radius.  The
// evaluator merges the family before RCX, so the score sees our tree.
// Accepted only when model I's dJ < 0 and the complete-J gate (whole-graph
// fast timer plus the transaction's non-timing delta) also falls, and the HBT
// count stays within the free 30% (the score has no finite price above it).
// Model M2 (todo section 2 M2, section 11 plan check A, approved 10-19):
// `before_maze` runs the same split model and complete-J gate on the
// layer-assignment tree, before physical Maze, so a split cluster is a
// separate DRT net while Maze and guide refine route it (probe F2: net1194
// 7.06M -> 2.88M ps with model I gap 0 at LA, vs 2.82M with gap 1665 ps
// after Maze).  The post-guide call splits only nets left unsplit (nets with
// selected HBT edges are skipped).
// PT probe helper (MYGR_PROBE_TRAJ): physical total overflow.  Level 1 passes
// only values the stage already computed; level 2 also pays one
// summarize_routing_overflow() (full-grid host copy + scan, cost not measured).
static double probe_traj_layer_of() {
    const char* e = std::getenv("MYGR_PROBE_TRAJ");
    if (e != nullptr && std::atoi(e) >= 2) return graph::summarize_routing_overflow().total_overflow;
    return std::nan("");
}
static std::atomic<long> g_am_hook_calls{0}, g_am_hook_nonzero{0}, g_am_hook_layer_miss{0};  // split_cong_fn_ debug counters
// Q2-M2 (notes/struct_share_gate.md, MYGR_SHARE_EXACT_GATE=1, default off): exact check of
// main-new's own metal-sharing commits.  The Pattern/Maze DP accepts a share on the model-RC
// dJ < 0 (grouped_route.hpp); after physical LA each shared net (excursion_values: the nets
// commit_grouped_mls_excursions published) is re-judged with the reference gate of
// run_mls_timing_split (reference_validate: the whole-graph fast timer, model-I capable, plus
// the transaction's non-timing delta and the HBT excess term, all in um of J).  The revert
// (excursion_revoke_candidate: HBT pair and top-die run given back) is committed iff its
// exact dJ_revert < 0, i.e. the share's exact dJ > 0.  Same J as the DP and M2; no new term.
static int share_exact_gate(const char* phase) {
    if (!f3dgr::share_gate::enabled()) return 0;
    // Fail closed: a set switch that does not reach the check says so (once per phase).
    static std::set<std::string> not_reached_printed;
    auto not_reached = [&](const char* why) {
        if (not_reached_printed.insert(phase).second)
            printf("    [share-gate] status=not_reached phase=%s reason=%s\n", phase, why);
        fflush(stdout);
        return 0;
    };
    if (!f3dgr::routing_flow::timing3d()) return not_reached("not_timing3d");
    auto& owner = f3dgr::timing::timingOwner();
    const auto& objective = f3dgr::routing_objective::config();
    auto& td_timing = f3dgr::td::palaTiming();
    if (!objective.enabled) return not_reached("objective_off");
    if (!owner.configured()) return not_reached("owner_not_configured");
    if (!ENABLE_3D_PAIRED_HBT_ASSIGNMENT || !three_d_enabled) return not_reached("no_3d_hbt");
    if (excursion_values.empty()) return not_reached("no_shared_nets");
    // app.cpp clears the PALA gate before Maze: install the route-bound one for this check.
    const bool installed_gate = owner.ensureReferenceGateForShareCheck();
    struct GateRestore {
        bool on;
        ~GateRestore() {
            if (!on) return;
            auto& c = f3dgr::td::palaTiming();
            c.reference_prepare = {}; c.reference_validate = {}; c.reference_unmodelled = {}; c.reference_finish = {};
        }
    } gate_restore{installed_gate};
    if (!td_timing.reference_validate) return not_reached("no_reference_gate");
    const double started = elapsed_time();
    owner.refreshRoutingPrices();
    if (td_timing.reference_prepare && !td_timing.reference_prepare()) return not_reached("reference_prepare_failed");
    std::vector<float> wire, via, hbt, cap(TOTAL_GRID_SIZE);
    if (!graph::physical_overflow_trunk_detail::copyPhysicalResourceLedgers(wire, via, hbt)) return not_reached("ledger_copy");
    hostCopy(cap.data(), capacity, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    std::vector<float> mixed = wire;
    graph::RsmtPhysicalLayerDemandContextCpu ledger; ledger.initialize(&mixed, &cap);
    if (!ledger.ready() || !graph::seed_current_original_via_layer_context_cpu(cap, ledger)) return not_reached("ledger_seed");
    // Lowest grouped-J advantage first (the marginal shares), each net once.
    std::vector<std::pair<double, int>> order = excursion_values;
    std::stable_sort(order.begin(), order.end());
    std::set<int> seen;
    f3dgr::share_gate::Stats st;
    std::set<int> reverted_nets;
    for (const auto& [gain, rnet] : order) {
        if (!seen.insert(rnet).second) continue;
        if (rnet < 0 || rnet >= NET_NUM || routedb::nets[rnet].selected_hbt_edges.size() != 2) {
            ++st.skipped; continue;  // already given back (or never a pair): nothing to check
        }
        const int db_net = routedb::nets[rnet].original_net_id;
        graph::LaRouteTransactionCpu tx(ledger);
        graph::PhysicalRouteCandidateCpu back;
        bool built = excursion_revoke_candidate(rnet, ledger, back);
        if (built) {
            std::vector<std::pair<int, int>> back_pairs;
            for (const auto& p : back.pairs) back_pairs.emplace_back(p.p0, p.p1);
            graph::ContestHbtTopologyDiagnosticsCpu diag;  // the exact contest guard, as run_mls_timing_split
            built = graph::original_net_route_tree_connected_with_override_cpu(db_net, rnet, &back_pairs) &&
                    graph::diagnose_original_net_contest_hbt_contract_cpu(db_net, rnet, &back_pairs, nullptr, &diag);
        }
        if (!built || !tx.commit(back)) {
            if (built) tx.rollback();
            ++st.skipped; continue;
        }
        const double d_hbt_um = objective.hbt_excess_um *
            f3dgr::routingHbtOfficialExcessDelta(three_d_hbt_used_count, (double)three_d_hbt_total, -2.0);
        const bool ok = td_timing.reference_validate({db_net}, 0.0, tx.nonTimingDeltaUm() + d_hbt_um);
        const double dj_revert = owner.lastPublishedObjectiveDeltaUm();
        const bool revert = ok && f3dgr::share_gate::reverts(dj_revert);
        if (revert) tx.clear_journal(); else tx.rollback();
        if (td_timing.reference_finish) td_timing.reference_finish(revert);
        st.note(revert, dj_revert);
        if (revert) {
            three_d_hbt_used_count -= 2;
            reverted_nets.insert(rnet);
        }
        if (LOG)
            printf("    [share-gate-net] phase=%s net=%s dj_share_um=%.3f grouped_gain_um=%.3f result=%s\n", phase,
                   db_net >= 0 ? db::nets[db_net].name.c_str() : "?", std::isfinite(dj_revert) ? -dj_revert : dj_revert,
                   gain, revert ? "reverted" : "kept");
    }
    if (st.reverted > 0) {
        // Same tail as run_mls_timing_split: demand, canonical graph, checkpoint, timer.
        excursion_values.erase(std::remove_if(excursion_values.begin(), excursion_values.end(),
            [&](const auto& v) { return reverted_nets.count(v.second) != 0; }), excursion_values.end());
        excursion_via_checks.erase(std::remove_if(excursion_via_checks.begin(), excursion_via_checks.end(),
            [&](const auto& c) { return reverted_nets.count(c.net) != 0; }), excursion_via_checks.end());
        ++f3dgr::hbt_site_topology_revision;
        graph::rebuild_authoritative_demand_from_current_routes();
        graph::canonical_route_graph_refresh_dirty_cpu("share_exact_gate");
        graph::mark_three_d_route_slots_mutated_cpu("share_exact_gate");
        close_3d_route_checkpoint_or_exit("share_exact_gate", "share_exact_gate", false);
        owner.bind("share_exact_gate");  // later gates (Maze, guide refine) read the timer
    }
    printf("    [MECH] [share-gate] phase=%s checked=%d reverted=%d skipped=%d dJ_sum=%.3f hbt_used=%d sec=%.3f\n", phase,
           st.checked, st.reverted, st.skipped, st.dj_sum, three_d_hbt_used_count, elapsed_time() - started);
    fflush(stdout);
    return st.reverted;
}

static int run_mls_timing_split(bool before_maze = false) {
    if (f3dgr::pin3dNoSharing() || f3dgr::routing_flow::timing3d()) return 0;
    auto& owner = f3dgr::timing::timingOwner();
    const auto& objective = f3dgr::routing_objective::config();
    const auto& weights = f3dgr::td::palaTiming().nets;
    if (!objective.enabled || !owner.configured() || !ENABLE_3D_PAIRED_HBT_ASSIGNMENT ||
        !three_d_enabled || three_d_hbt_edge_legal == nullptr)
        return 0;
    if (f3dgr::grouped_route::shareOnlyDJ() && !f3dgr::grouped_route::shareOnlyDJKeepSplit() && !f3dgr::grouped_route::splitDJ() && !f3dgr::grouped_route::splitDJFull()) return 0;  // M6: M2 split is a second sharing mechanism
    const double started = elapsed_time();
    owner.refreshRoutingPrices();
    owner.reportModelITns(before_maze ? "before_mls_split_la" : "before_mls_split");
    const char* model_i_gate_env = std::getenv("MYGR_M2_MODEL_I_GATE");
    const bool model_i_gate = model_i_gate_env != nullptr && std::atoi(model_i_gate_env) != 0;
    auto& td_timing = f3dgr::td::palaTiming();
    const bool gate_ready = td_timing.reference_validate &&
                            (!td_timing.reference_prepare || td_timing.reference_prepare());
    using HbtEdge = std::decay_t<decltype(routedb::nets[0].selected_hbt_edges)>::value_type;
    constexpr int kLower = 8, kUpper = 9, kTopV = 10, kBottomH = 7;  // route layers metal10/11/12/9
    std::set<int> used_sites;
    for (int n = 0; n < NET_NUM; ++n)
        for (const auto& h : routedb::nets[n].selected_hbt_edges)
            if (h.lower_l >= 0) used_sites.insert(IDX(h.lower_l, h.x, h.y));
    // Excursions in increasing grouped J advantage: the first intact one is
    // the marginal pair of the free HBT budget.
    std::vector<std::pair<double, int>> marginal = excursion_values;
    std::stable_sort(marginal.begin(), marginal.end());
    std::size_t next_revoke = 0;
    int exchanged = 0, exchange_tried = 0;
    long long hsd_cuts = 0, hsd_alt_better = 0, hsd_chosen_alt = 0;  // N7 counters (MYGR_HBT_SITE_DJ)
    std::vector<std::pair<double, int>> todo;
    for (int db_net = 0; db_net < (int)db::nets.size() && db_net < (int)weights.size(); ++db_net) {
        const auto& d = db::nets[db_net];
        if (!weights[db_net].active || d.subnets.size() != 1 || d.pin_access_groups.size() < 3) continue;
        if (f3dgr::grouped_route::splitDJ() && d.pin_access_groups.size() < 100) continue;  // V-S1: high-fanout nets only
        const int rnet = d.subnets.front();
        if (rnet < 0 || rnet >= NET_NUM || !routedb::nets[rnet].selected_hbt_edges.empty()) continue;
        const double slack = owner.driverSlackPs(db_net);
        if (std::isfinite(slack) && slack < 0.0) todo.push_back({slack, db_net});
    }
    std::sort(todo.begin(), todo.end());
    owner.probeCritIds(before_maze ? "m2_todo_la" : "m2_todo", todo);  // PC probe, report only
    // MYGR_DIAG_DRIVER=<substring>: report-only [net-diag] line for every net whose driver
    // terminal name (first pin) contains the substring.  portal_sel = selected HBT edges of
    // its route net (a shared-HBT portal exists iff > 0); the tree-level hasPortal of the
    // grouped stage is not visible here.  Default unset: no output.
    if (const char* dd = std::getenv("MYGR_DIAG_DRIVER"); dd != nullptr && *dd != 0) {
        for (int db_net = 0; db_net < (int)db::nets.size(); ++db_net) {
            const auto& d = db::nets[db_net];
            if (d.pin_names.empty() || d.pin_names.front().find(dd) == std::string::npos) continue;
            const int rn = d.subnets.empty() ? -1 : d.subnets.front();
            std::string dies;
            for (std::size_t k2 = 0; k2 < d.preferred_pin_access.size(); ++k2) {
                const int enc = d.preferred_pin_access[k2];
                int die = -1;
                if (enc >= 0) {
                    const auto node = layer_index::decode_node(enc, X, Y);
                    if (node.z >= 1 && node.z <= L && three_d_layer_to_die != nullptr)
                        die = three_d_layer_to_die[node.z - 1];
                }
                dies += (k2 ? "," : "") + std::to_string(die);
            }
            printf("    [net-diag] phase=%s driver=%s net=%s pins=%zu subnets=%zu portal_sel=%zu pin_dies=%s\n",
                   before_maze ? "before_maze" : "post_guide", d.pin_names.front().c_str(), d.name.c_str(),
                   d.pin_access_groups.size(), d.subnets.size(),
                   rn >= 0 && rn < NET_NUM ? routedb::nets[rn].selected_hbt_edges.size() : (size_t)0, dies.c_str());
        }
        fflush(stdout);
    }
    if (LOG) {  // Diagnostic: the heaviest timing nets that cannot be split at all.
        std::vector<std::pair<double, int>> heavy;
        for (int db_net = 0; db_net < (int)db::nets.size() && db_net < (int)weights.size(); ++db_net)
            if (weights[db_net].active) heavy.push_back({-weights[db_net].reff_wtot, db_net});
        std::sort(heavy.begin(), heavy.end());
        for (std::size_t i = 0; i < heavy.size() && i < 5; ++i) {
            const auto& d = db::nets[heavy[i].second];
            const int rn = d.subnets.empty() ? -1 : d.subnets.front();
            printf("    [mls-split-heavy] net=%s subnets=%zu pins=%zu selected_hbt=%zu slack_ps=%.1f\n",
                   d.name.c_str(), d.subnets.size(), d.pin_access_groups.size(),
                   rn >= 0 && rn < NET_NUM ? routedb::nets[rn].selected_hbt_edges.size() : (size_t)0,
                   owner.driverSlackPs(heavy[i].second));
        }
    }
    std::vector<float> wire, via, hbt, cap(TOTAL_GRID_SIZE);
    if (!graph::physical_overflow_trunk_detail::copyPhysicalResourceLedgers(wire, via, hbt)) return 0;
    hostCopy(cap.data(), capacity, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    std::vector<float> mixed = wire;
    graph::RsmtPhysicalLayerDemandContextCpu ledger; ledger.initialize(&mixed, &cap);
    if (!ledger.ready() || !graph::seed_current_original_via_layer_context_cpu(cap, ledger)) return 0;
    auto um_of = [&](int a, int b) {  // length of one unit step between GCells
        const GridCoord ga = IDX_decode(a), gb = IDX_decode(b);
        if (ga.l != gb.l) return 0.0;
        return std::fabs((double)(db::x_grid_center[ga.x] - db::x_grid_center[gb.x]) +
                         (double)(db::y_grid_center[ga.y] - db::y_grid_center[gb.y])) / db::def_unit;
    };
    // R1.8: weight-independent split evaluations of every todo net, in
    // parallel across nets; the serial loop below reuses them (exact).
    {
        const double pre_started = elapsed_time();
        std::vector<int> pre_nets;
        for (const auto& t : todo) pre_nets.push_back(t.second);
        owner.mlsSplitPrecompute(pre_nets);
        if (LOG) printf("    [mls-split-precompute] nets=%zu sec=%.3f\n", pre_nets.size(), elapsed_time() - pre_started);
    }
    int planned = 0, committed = 0, evaluated = 0;
    int am_nets = 0, am_differs = 0;  // MYGR_SPLIT_ARGMIN_DJ probe counters
    if (f3dgr::timing::TimingOwner::splitArgminDj()) {
        // 2D congestion hook (um of J): resourceDeltaUm of +-1 wire unit on the edge (l,x0,y0)-(l,x1,y1); edge index = lower-coordinate
        // node [H: same convention as official_wire_edge_demand], demand = wire + via shadow as in the Guide-layer refinement gate.
        // Trunk layer (l<0) = first layer from kUpper (horizontal) / kTopV (vertical) in steps of 2 on the top die with cap>0 on the edge:
        // the same rule as the gate's run_layer (below, "l = horizontal ? kUpper : kTopV; l < L; l += 2").
        owner.split_cong_fn_ = [&ledger, &cap](int l, int x0, int y0, int x1, int y1, double sign) {
            const int ax = std::min(x0, x1), ay = std::min(y0, y1);
            if (l < 0) {
                const int base = l == -1 ? 9 : 10;  // kUpper / kTopV
                int pick = -1;
                for (int ll = base; ll < L; ll += 2) {
                    if (three_d_layer_to_die[ll] != 1) break;
                    if (IDX_in_bounds(ll, ax, ay) && cap[IDX(ll, ax, ay)] > 0.0f) { pick = ll; break; }
                }
                if (pick < 0) { g_am_hook_layer_miss.fetch_add(1, std::memory_order_relaxed); return 0.0; }
                l = pick;
            }
            if (!IDX_in_bounds(l, ax, ay)) return 0.0;
            const int idx = IDX(l, ax, ay);
            const double before = ledger.official_wire_edge_demand[idx] + ledger.ordinary_via_shadow_edge_demand[idx];
            if (before + sign < 0.0) sign = -before;  // float demand accumulation: never below 0 (as physicalResourceDeltaUm)
            if (sign == 0.0) return 0.0;
            const double v = f3dgr::routing_objective::resourceDeltaUm((double)cap[idx], before, sign);
            g_am_hook_calls.fetch_add(1, std::memory_order_relaxed);
            if (v != 0.0) g_am_hook_nonzero.fetch_add(1, std::memory_order_relaxed);
            return std::isfinite(v) ? v : 0.0;
        };
    }
    // C3 (MYGR_PROBE_SINK_W=1, report only): distribution of J's sink weights w_s (td_pala.hpp PalaNetWeights::sink_weight,
    // ps of loss per ps of Elmore; the same w_s that timing_owner.hpp mlsSplitPlan sums as value += weight[k]*sink_elmore).
    // Nets: MYGR_PROBE_SUBSET_NET (default net1194) and the 10 active nets with most sinks.  gini in [0,1] (0 = equal weights);
    // top10_share = weight share of the 10 largest sinks; max_w in ps/ps.
    if (f3dgr::grouped_route::probeSinkW()) {
        const char* nn = std::getenv("MYGR_PROBE_SUBSET_NET");
        const std::string want = (nn != nullptr && *nn) ? nn : "net1194";
        std::vector<std::pair<std::size_t, int>> by_n;
        std::set<int> pick;
        for (int i = 0; i < (int)db::nets.size() && i < (int)weights.size(); ++i) {
            if (!weights[i].active) continue;
            by_n.push_back({weights[i].sink_weight.size(), i});
            if (db::nets[i].name == want) pick.insert(i);
        }
        std::sort(by_n.begin(), by_n.end(), std::greater<>());
        for (std::size_t j = 0; j < by_n.size() && j < 10; ++j) pick.insert(by_n[j].second);
        for (int i : pick) {
            std::vector<double> w = weights[i].sink_weight;
            std::sort(w.begin(), w.end());
            const std::size_t n = w.size();
            double tot = 0.0, wi = 0.0, top = 0.0;
            for (std::size_t k = 0; k < n; ++k) { tot += w[k]; wi += (double)(k + 1) * w[k]; }
            for (std::size_t k = n > 10 ? n - 10 : 0; k < n; ++k) top += w[k];
            const double gini = (n > 0 && tot > 0.0) ? 2.0 * wi / ((double)n * tot) - (double)(n + 1) / (double)n : 0.0;
            printf("    [sink-w] net=%s n=%zu gini=%.4f top10_share=%.4f max_w=%.6g\n", db::nets[i].name.c_str(), n, gini,
                   tot > 0.0 ? top / tot : 0.0, n > 0 ? w.back() : 0.0);
        }
        fflush(stdout);
    }
    // C1 (MYGR_SPLIT_DJ=1): per-net full dJ of the split, um of J: timing_um_per_ps*sum_s w_s*dE^I_s + dwire + dHBT + dcong + dvia.
    int sdj_eval = 0, sdj_acc = 0;
    double sdj_sum_acc = 0.0, sdj_sum_all = 0.0;
    double plan_total_sec = 0.0, planned_sec = 0.0;
    int rank = 0;
    for (const auto& [slack, db_net] : todo) {
        f3dgr::timing::TimingOwner::MlsSplitPlan plan;
        const double plan_started = elapsed_time();
        const bool has_plan = owner.mlsSplitPlan(db_net, plan);
        const double plan_sec = elapsed_time() - plan_started;
        if (has_plan) owner.probeSplitCf(db_net, plan);  // T1 probe, report only (MYGR_PROBE_M2_CF)
        if (has_plan && plan.cut >= 0 && !plan.am_on) owner.rerankSplitTrue(db_net, plan);  // argmin dJ replaces the T2 ranking (else it overrides v*)  // T2 (MYGR_M2_TRUE_RANK)
        plan_total_sec += plan_sec;
        ++rank;
        if (!has_plan) {
            // Diagnostic only: why one of the most critical nets got no plan.
            if (LOG && rank <= 20)
                printf("    [mls-split-skip] net=%s rank=%d reason=%s\n", db::nets[db_net].name.c_str(), rank,
                       plan.skip != nullptr ? plan.skip : "unknown");
            continue;
        }
        if (plan.cut >= 0) planned_sec += plan_sec;
        else if (LOG && rank <= 20)
            printf("    [mls-split-skip] net=%s rank=%d reason=no_gain worst_gap_ps=%.1f unreached=%d candidates=%d\n",
                   db::nets[db_net].name.c_str(), rank, plan.worst_gap_before_ps, plan.unreached, plan.candidates);
        evaluated += plan.evaluated;
        if (plan.cut < 0 && plan.am_on) {  // argmin found no dJ_est<0 cut: report, no split
            ++am_nets; am_differs += plan.am_loss_cut >= 0;
            printf("    [split-argmin] net=%s pins=%zu cand=%d cut_loss=%d cut_dj=%d plan_cut_final=-1 dj_loss_cut=%.3f dj_argmin=%.3f differs=%d w_est=nan w_exact=nan cong_est=nan cong_exact=nan\n",
                   db::nets[db_net].name.c_str(), db::nets[db_net].pin_access_groups.size(), plan.am_n, plan.am_loss_cut, plan.am_cut_dj,
                   plan.am_dj_loss_cut, plan.am_dj_argmin, plan.am_loss_cut >= 0 ? 1 : 0);
        }
        if (plan.cut < 0) continue;
        ++planned;
        const int rnet = db::nets[db_net].subnets.front();
        const auto& tree = plan.tree;
        auto node_idx = [&](int v) {  // tree node -> route grid node (metal1 has none)
            const auto& a = tree.nodes[v].at;
            return a.layer >= 1 && IDX_in_bounds(a.layer - 1, a.x, a.y) ? IDX(a.layer - 1, a.x, a.y) : -1;
        };
        const int parent = tree.nodes[plan.cut].parent;
        const int g_cut = node_idx(plan.cut), g_par = parent >= 0 ? node_idx(parent) : -1;
        const char* reject = nullptr;
        // Unit-step image of the current route.
        std::map<int, std::set<int>> adj;
        auto add_unit = [&](int a, int b) { adj[a].insert(b); adj[b].insert(a); };
        const auto old_pairs = graph::physical_route_pairs_from_slots_cpu(rnet);
        double old_um = 0.0; long long old_vias = 0;
        for (const auto& p : old_pairs) {
            GridCoord a = IDX_decode(p.p0); const GridCoord b = IDX_decode(p.p1);
            if (p.hbt_pair) { reject = "hbt_pair"; break; }
            if (a.l != b.l && (a.x != b.x || a.y != b.y)) { reject = "oblique_pair"; break; }
            while (a.l != b.l || a.x != b.x || a.y != b.y) {
                GridCoord n = a;
                if (a.l != b.l) n.l += a.l < b.l ? 1 : -1;
                else if (a.x != b.x) n.x += a.x < b.x ? 1 : -1;
                else n.y += a.y < b.y ? 1 : -1;
                add_unit(IDX(a.l, a.x, a.y), IDX(n.l, n.x, n.y));
                a = n;
            }
        }
        for (const auto& [a, nbs] : adj)
            for (int b : nbs) if (a < b) { old_um += um_of(a, b); old_vias += IDX_decode(a).l != IDX_decode(b).l; }
        if (!reject && (g_cut < 0 || g_par < 0 || !adj.count(g_cut) || !adj.count(g_par))) reject = "cut_not_routed";
        // Cut the first unit step from the cut node towards its parent.
        if (!reject) {
            const GridCoord c = IDX_decode(g_cut), q = IDX_decode(g_par);
            GridCoord n = c;
            if (c.l != q.l) n.l += c.l < q.l ? 1 : -1;
            else if (c.x != q.x) n.x += c.x < q.x ? 1 : -1;
            else n.y += c.y < q.y ? 1 : -1;
            const int g_next = IDX(n.l, n.x, n.y);
            if (!adj[g_cut].count(g_next)) reject = "cut_edge_missing";
            else { adj[g_cut].erase(g_next); adj[g_next].erase(g_cut); }
        }
        std::set<int> side2;
        if (!reject) {
            for (std::vector<int> st{g_cut}; !st.empty();) {
                const int v = st.back(); st.pop_back();
                if (!side2.insert(v).second) continue;
                for (int nb : adj[v]) st.push_back(nb);
            }
            if (side2.count(g_par)) reject = "route_cycle";
        }
        // Pins must fall on the sides the plan assumed.
        std::set<std::pair<int, int>> pin_xy;
        int cluster_pins = 0;
        if (!reject) {
            std::vector<char> in_cut(tree.nodes.size(), 0);
            for (int v = 0; v < (int)tree.nodes.size(); ++v)
                for (int u = v; u >= 0; u = tree.nodes[u].parent)
                    if (u == plan.cut) { in_cut[v] = 1; break; }
            const auto& dbn = db::nets[db_net];
            static const bool tree_side = [] { const char* e = std::getenv("MYGR_M2_TREE_SIDE"); return e && std::atoi(e) != 0; }();
            for (int k = 0; k < (int)tree.pin_node.size() && !reject; ++k) {
                const auto& a = tree.nodes[tree.pin_node[k]].at;
                pin_xy.insert({a.x, a.y});
                int side = -1;
                if (tree_side) {
                    // Bug fix (todo section 13, scout 10-19): a leaf cut node's
                    // only unit step is the erased one, so the column scan below
                    // skipped the pin's own node and read the parent's side.  The
                    // side is the model's: the first routed tree node at or above
                    // the pin (an emptied cut node still counts as routed); the
                    // whole-partition check after this loop rejects images that
                    // disagree with the tree anywhere.
                    // The driver (pin 0, the tree root) stays in SN0 by
                    // construction (F29: its metal1 stub has no routed node
                    // above it, which rejected every split).
                    if (k == 0) side = 0;
                    for (int v = tree.pin_node[k]; v >= 0 && side < 0; v = tree.nodes[v].parent) {
                        const int g = node_idx(v);
                        if (g >= 0 && adj.count(g)) side = side2.count(g) ? 1 : 0;
                    }
                } else {
                    // The pin's own access node (or the first routed node above
                    // it) decides its side; other wires may cross its GCell.
                    int access = k < (int)dbn.committed_pin_access.size() ? dbn.committed_pin_access[k] : -1;
                    if (access < 0 && k < (int)dbn.preferred_pin_access.size()) access = dbn.preferred_pin_access[k];
                    if (access < 0) { reject = "pin_access"; break; }
                    const auto p = layer_index::decode_node(access, X, Y);
                    for (int l = std::max(0, p.z - 1); l < L && side < 0; ++l) {
                        if (!IDX_in_bounds(l, p.x, p.y)) continue;
                        const int g = IDX(l, p.x, p.y);
                        if (adj.count(g) && !adj[g].empty()) side = side2.count(g) ? 1 : 0;
                    }
                }
                if (side < 0 || side != (in_cut[tree.pin_node[k]] ? 1 : 0)) reject = "pin_side";
                if (side == 1) ++cluster_pins;
            }
            if (tree_side && !reject)
                for (int v = 0; v < (int)tree.nodes.size() && !reject; ++v) {
                    const int g = node_idx(v);
                    if (g >= 0 && adj.count(g) && (side2.count(g) > 0) != (in_cut[v] != 0)) reject = "tree_side";
                }
        }
        // Drop SN0 branches that no longer lead to a pin.
        if (!reject) {
            for (bool again = true; again;) {
                again = false;
                for (auto it = adj.begin(); it != adj.end(); ++it) {
                    const int v = it->first;
                    if (side2.count(v) || it->second.size() != 1) continue;
                    const GridCoord g = IDX_decode(v);
                    if (pin_xy.count({g.x, g.y})) continue;
                    const int nb = *it->second.begin();
                    it->second.clear(); adj[nb].erase(v); again = true;
                }
            }
        }
        // HBT sites: the nearest legal free site to each attach GCell, at any
        // distance (excursions and input HBTs may occupy the nearby ones);
        // the stem it needs is priced by the complete J gate below.
        // N7 (MYGR_HBT_SITE_DJ=1): the first K=8 legal free sites in ring order are candidates; the ring order is Chebyshev, but the
        // split's own dJ terms (stub um up + trunk um back, both on the sink path, R/C per um equal) are linear in the Manhattan
        // distance attach->site, so the minimum-Manhattan candidate is the dJ-optimal site (ties keep the ring-first site).
        static const bool site_dj = [] { const char* e = std::getenv("MYGR_HBT_SITE_DJ"); return e && std::atoi(e) != 0; }();
        auto site_near = [&](int x, int y, HbtEdge& out, int exclude_idx = -1) {
            const int reach = std::max(X, Y);
            int found = 0, best_d = 1 << 30; HbtEdge first_h; bool have_first = false;
            for (int r = 0; r <= reach; ++r) {
                for (int dx = -r; dx <= r; ++dx)
                    for (int dy = -r; dy <= r; ++dy) {
                        if (std::max(std::abs(dx), std::abs(dy)) != r) continue;
                        const int sx = x + dx, sy = y + dy;
                        if (!IDX_in_bounds(kLower, sx, sy)) continue;
                        const int idx = IDX(kLower, sx, sy);
                        if (!three_d_hbt_edge_legal[idx] || used_sites.count(idx) || (site_dj && idx == exclude_idx) ||
                            (three_d_hbt_edge_demand != nullptr && three_d_hbt_edge_demand[idx] > 0.001f))
                            continue;
                        HbtEdge h; h.lower_l = kLower; h.x = sx; h.y = sy;
                        if (!graph::normalize_hbt_candidate_cpu(h)) continue;
                        if (!site_dj) { out = h; return true; }
                        if (!have_first) { first_h = h; have_first = true; }
                        const int md = std::abs(dx) + std::abs(dy);
                        if (md < best_d) { best_d = md; out = h; }
                        if (++found >= 8) break;
                    }
                if (site_dj && (found >= 8 || (found > 0 && r > 0 && r >= best_d))) break;  // farther rings cannot beat best_d (Manhattan >= Chebyshev)
            }
            if (!site_dj || !have_first) return have_first;
            ++hsd_cuts; if (!(out.x == first_h.x && out.y == first_h.y)) { ++hsd_alt_better; ++hsd_chosen_alt; }
            return true;
        };
        auto d0 = tree.nodes[tree.pin_node[0]].at;
        const auto& d2 = tree.nodes[plan.cut].at;
        // N9c (MYGR_TREE3D_DIE=1): the joint tree chose the other-die trunk p->q; HBT1 goes to p (instead of the driver)
        // when the cut is at q and the route has a side-0 node at p.  Otherwise the old driver-side HBT1.
        if (!reject) {
            const auto& labels = f3dgr::td::tree3dDieLabels();
            const auto lf = labels.find(db_net);
            if (lf != labels.end() && d2.x == lf->second.qx && d2.y == lf->second.qy) {
                bool side0_at_p = false;
                for (int l = 0; l < L && !side0_at_p; ++l) {
                    if (!IDX_in_bounds(l, lf->second.px, lf->second.py)) continue;
                    const int g = IDX(l, lf->second.px, lf->second.py);
                    side0_at_p = adj.count(g) && !adj[g].empty() && !side2.count(g);
                }
                if (side0_at_p) { d0.x = lf->second.px; d0.y = lf->second.py; }
                if (LOG) printf("    [tree3d-die-split] net=%s cut=%d hbt1_at_p=%d\n", db::nets[db_net].name.c_str(), plan.cut, side0_at_p ? 1 : 0);
            }
        }
        HbtEdge h0, h2;
        if (!reject && (!site_near(d0.x, d0.y, h0) || !site_near(d2.x, d2.y, h2, IDX(kLower, h0.x, h0.y)) ||
                        IDX(kLower, h0.x, h0.y) == IDX(kLower, h2.x, h2.y)))
            reject = "no_free_site";
        // With the free HBT budget spent, the split may take the pair of the
        // marginal excursion (mu_H across stages); the complete J decides.
        int revoke = -1;
        bool pay_excess = false;  // MYGR_HBT_SOFT_EXCESS: two HBTs above the free 30%
        if (!reject && f3dgr::routingHbtOfficialExcessUnits(three_d_hbt_used_count + 2.0,
                                                            (double)three_d_hbt_total) > 0.0) {
            while (next_revoke < marginal.size() &&
                   routedb::nets[marginal[next_revoke].second].selected_hbt_edges.size() != 2)
                ++next_revoke;
            if (gate_ready && next_revoke < marginal.size()) revoke = marginal[next_revoke].second;
            else if (f3dgr::routing_objective::hbtSoftExcess()) pay_excess = true;  // priced below
            else reject = "hbt_budget";
        }
        std::vector<graph::MaterializedRoutePairCpu> raw;
        auto unit = [&](int l0, int x0, int y0, int l1, int x1, int y1) {
            raw.push_back({IDX(l0, x0, y0), IDX(l1, x1, y1), false,
                           graph::MaterializedRouteRoleCpu::Ordinary, -1});
        };
        // Bottom stub: from an attach node of the side up to metal10 at the
        // site (metal9 for x, metal10 for y), then the HBT itself.
        auto bottom_stub = [&](int attach, const HbtEdge& h) {
            GridCoord a = IDX_decode(attach);
            for (; a.l < kBottomH; ++a.l) unit(a.l, a.x, a.y, a.l + 1, a.x, a.y);
            for (; a.l > kBottomH && a.x != h.x; --a.l) unit(a.l, a.x, a.y, a.l - 1, a.x, a.y);
            for (; a.x != h.x; a.x += a.x < h.x ? 1 : -1)
                unit(a.l, a.x, a.y, a.l, a.x + (a.x < h.x ? 1 : -1), a.y);
            for (; a.l < kLower; ++a.l) unit(a.l, a.x, a.y, a.l + 1, a.x, a.y);
            for (; a.y != h.y; a.y += a.y < h.y ? 1 : -1)
                unit(a.l, a.x, a.y, a.l, a.x, a.y + (a.y < h.y ? 1 : -1));
            raw.push_back({IDX(h.lower_l, h.x, h.y), IDX(h.upper_l, h.upper_x, h.upper_y), true,
                           graph::MaterializedRouteRoleCpu::HbtEdge, -1});
        };
        auto attach_of = [&](const auto& at, bool second) {  // highest node of the side at (x, y)
            for (int l = L - 1; l >= 0; --l) {
                if (!IDX_in_bounds(l, at.x, at.y)) continue;
                const int g = IDX(l, at.x, at.y);
                static const bool tree_side = [] { const char* e = std::getenv("MYGR_M2_TREE_SIDE"); return e && std::atoi(e) != 0; }();
                if (adj.count(g) && (!adj[g].empty() || (tree_side && g == g_cut)) && (side2.count(g) > 0) == second) return g;
            }
            return -1;
        };
        if (!reject) {
            for (const auto& [a, nbs] : adj)
                for (int b : nbs)
                    if (a < b) {
                        const GridCoord ga = IDX_decode(a), gb = IDX_decode(b);
                        unit(ga.l, ga.x, ga.y, gb.l, gb.x, gb.y);
                    }
            const int a0 = attach_of(d0, false), a2 = attach_of(d2, true);
            if (a0 < 0 || a2 < 0) reject = "attach";
            else { bottom_stub(a0, h0); bottom_stub(a2, h2); }
        }
        // SN1: top trunk from h0 to h2 along our tree's xy path.
        if (!reject) {
            std::vector<std::pair<int, int>> path{{h0.upper_x, h0.upper_y}};
            std::vector<std::pair<int, int>> tree_path;
            for (int v = plan.cut; v >= 0; v = tree.nodes[v].parent) {
                tree_path.push_back({tree.nodes[v].at.x, tree.nodes[v].at.y});
                if (v == tree.pin_node[0]) break;
            }
            for (auto it = tree_path.rbegin(); it != tree_path.rend(); ++it) path.push_back(*it);
            path.push_back({h2.upper_x, h2.upper_y});
            // Each straight run takes the top-die layer of its direction
            // nearest the bond whose edges all have capacity (macros on the
            // top die block some layers); the official RC is the same on all
            // layers of a direction, so only vias change.
            auto run_layer = [&](bool horizontal, int x0, int y0, int x1, int y1) {
                for (int l = horizontal ? kUpper : kTopV; l < L; l += 2) {
                    if (three_d_layer_to_die[l] != 1) break;
                    bool open = true;
                    for (int x = std::min(x0, x1), y = std::min(y0, y1);
                         open && (horizontal ? x < std::max(x0, x1) : y < std::max(y0, y1));
                         horizontal ? ++x : ++y)
                        open = IDX_in_bounds(l, x, y) && cap[IDX(l, x, y)] > 0.0f;
                    if (open) return l;
                }
                return -1;
            };
            auto move_to = [&](int& l, int target, int x, int y) {
                for (; l < target; ++l) unit(l, x, y, l + 1, x, y);
                for (; l > target; --l) unit(l, x, y, l - 1, x, y);
            };
            int l = kUpper, x = path.front().first, y = path.front().second;
            for (const auto& [tx, ty] : path) {
                if (reject) break;
                if (x != tx) {
                    const int lh = run_layer(true, x, y, tx, y);
                    if (lh < 0) { reject = "trunk_blocked"; break; }
                    move_to(l, lh, x, y);
                    for (; x != tx; x += x < tx ? 1 : -1) unit(l, x, y, l, x + (x < tx ? 1 : -1), y);
                }
                if (y != ty) {
                    const int lv = run_layer(false, x, y, x, ty);
                    if (lv < 0) { reject = "trunk_blocked"; break; }
                    move_to(l, lv, x, y);
                    for (; y != ty; y += y < ty ? 1 : -1) unit(l, x, y, l, x, y + (y < ty ? 1 : -1));
                }
            }
            move_to(l, kUpper, x, y);
        }
        graph::PhysicalRouteCandidateCpu candidate;
        candidate.net_id = rnet;
        candidate.hbt_edges = {h0, h2};
        // Only a built candidate has new_um / new_vias (rejected plans used to
        // print d_wire = -old_um).
        double new_um = reject ? std::numeric_limits<double>::quiet_NaN() : 0.0; long long new_vias = 0;
        if (!reject) {
            std::set<std::pair<int, int>> seen;
            std::vector<graph::MaterializedRoutePairCpu> uniq;
            for (const auto& p : raw) {
                if (!seen.insert(std::minmax(p.p0, p.p1)).second) continue;
                uniq.push_back(p);
                if (!p.hbt_pair) { new_um += um_of(p.p0, p.p1); new_vias += IDX_decode(p.p0).l != IDX_decode(p.p1).l; }
            }
            unsigned long long duplicate = 0, wire_merges = 0, via_merges = 0;
            graph::canonicalize_materialized_route_pairs_cpu(uniq, candidate.pairs, duplicate, wire_merges, via_merges);
            // Every pin must reach the driver through the new pairs and HBTs.
            std::map<int, std::vector<int>> g;
            for (const auto& p : uniq) { g[p.p0].push_back(p.p1); g[p.p1].push_back(p.p0); }
            std::set<int> seen_nodes;
            const int start = attach_of(d0, false);
            for (std::vector<int> st{start}; !st.empty();) {
                const int v = st.back(); st.pop_back();
                if (!seen_nodes.insert(v).second) continue;
                for (int nb : g[v]) st.push_back(nb);
            }
            for (const auto& [px, py] : pin_xy) {
                bool hit = false;
                for (int l = 0; l < L && !hit; ++l)
                    hit = IDX_in_bounds(l, px, py) && seen_nodes.count(IDX(l, px, py));
                if (!hit) { reject = "disconnected"; break; }
            }
            // Without the two HBTs the route must fall into exactly three
            // parts (SN0 with the driver, SN1 on the top die, SN2 with the
            // cluster): a stub touching the other bottom part would merge
            // them and undo the split (contest topology guard).
            if (!reject) {
                std::map<int, int> parent;
                std::function<int(int)> find = [&](int v) {
                    auto it = parent.find(v);
                    if (it == parent.end()) { parent[v] = v; return v; }
                    while (parent[v] != v) { parent[v] = parent[parent[v]]; v = parent[v]; }
                    return v;
                };
                for (const auto& p : uniq) if (!p.hbt_pair) parent[find(p.p0)] = find(p.p1);
                std::set<int> roots;
                for (const auto& kv : parent) roots.insert(find(kv.first));
                const int c0 = find(attach_of(d0, false)), c2 = find(attach_of(d2, true));
                const int t0 = find(IDX(kUpper, h0.upper_x, h0.upper_y)), t2 = find(IDX(kUpper, h2.upper_x, h2.upper_y));
                if (roots.size() != 3 || c0 == c2 || t0 != t2 || t0 == c0 || t0 == c2) reject = "parts_merged";
            }
        }
        // The exact contest topology guard of the final typed output (pin
        // access groups included) must accept the candidate before commit.
        if (!reject) {
            std::vector<std::pair<int, int>> override_pairs;
            for (const auto& p : candidate.pairs) override_pairs.emplace_back(p.p0, p.p1);
            graph::ContestHbtTopologyDiagnosticsCpu diag;
            if (!graph::diagnose_original_net_contest_hbt_contract_cpu(db_net, rnet, &override_pairs, nullptr, &diag))
                reject = diag.reason != nullptr ? diag.reason : "topology_guard";
        }
        const double d_timing_um = objective.timing_um_per_ps * (plan.loss_after_ps - plan.loss_before_ps);
        const double d_wire_um = new_um - old_um;
        const double d_via_um = objective.via_um * (double)(new_vias - old_vias);
        const double d_hbt_um = pay_excess
            ? objective.hbt_excess_um * f3dgr::routingHbtOfficialExcessDelta(
                  three_d_hbt_used_count, (double)three_d_hbt_total, 2.0)
            : 0.0;
        const double d_j = d_timing_um + d_wire_um + d_via_um + d_hbt_um;
        if (!reject && !(d_j < 0.0)) reject = "delta_j";
        bool done = false;
        double gate_j = std::numeric_limits<double>::quiet_NaN();
        double sdj_nt_um = std::numeric_limits<double>::quiet_NaN(), sdj_cong_um = sdj_nt_um;  // C1
        bool split_dj_reject = false;
        if (!reject) {
            // Model I prices the DRT rebuild; the complete J of the routes
            // actually built (stems, congestion, the calibrated fast timer on
            // the whole graph, as Maze and the input HBT refinement use) must
            // fall as well.
            graph::LaRouteTransactionCpu split_tx(ledger);
            std::vector<HbtEdge> freed;
            if (revoke >= 0) {
                ++exchange_tried;
                graph::PhysicalRouteCandidateCpu back;
                std::vector<std::pair<int, int>> back_pairs;
                bool built = excursion_revoke_candidate(revoke, ledger, back);
                for (const auto& p : back.pairs) back_pairs.emplace_back(p.p0, p.p1);
                built = built && graph::original_net_route_tree_connected_with_override_cpu(
                                     routedb::nets[revoke].original_net_id, revoke, &back_pairs);
                freed = routedb::nets[revoke].selected_hbt_edges;
                if (!built || !split_tx.commit(back)) { reject = "revoke_route"; ++next_revoke; }
            }
            done = !reject && split_tx.commit(candidate);
            if (!reject && !done) {
                split_tx.rollback();
                int* slots = nullptr; unsigned char* demand = nullptr; int cap = 0;
                graph::physical_route_slot_range_cpu(rnet, slots, demand, cap);
                reject = 1 + 2 * (long long)candidate.pairs.size() >= cap ? "commit_slot_capacity" : "commit_ledger";
            } else if (done && gate_ready) {
                std::vector<int> changed{db_net};
                if (revoke >= 0) changed.push_back(routedb::nets[revoke].original_net_id);
                // T1 (MYGR_M2_MODEL_I_GATE=1): time the split net on the trees
                // DRT is predicted to build (model I before / after the split).
                // An exchange keeps the RC-tree gate (no model I of the revoke).
                if (model_i_gate && revoke < 0)
                    owner.setGateModelI(db_net, plan.sink_elmore_before, plan.sink_elmore_after);
                const bool ok = td_timing.reference_validate(changed, 0.0, split_tx.nonTimingDeltaUm() + d_hbt_um);
                gate_j = owner.lastPublishedObjectiveDeltaUm();
                // C1: nonTimingDeltaUm() = wire + via + cong of the built routes (HBT is passed separately above), so the
                // congestion term is the residual after the planned wire and via terms (um).
                if (f3dgr::grouped_route::splitDJFull()) {
                    sdj_nt_um = split_tx.nonTimingDeltaUm();
                    sdj_cong_um = sdj_nt_um - d_wire_um - d_via_um;
                    if (ok && !(d_j + sdj_cong_um < 0.0)) { reject = "dj_full"; split_dj_reject = true; }
                }
                if (split_dj_reject) { split_tx.rollback(); done = false; }
                else if (!ok) { split_tx.rollback(); done = false; reject = revoke >= 0 ? "exchange_gate" : "gate_j"; }
                else split_tx.clear_journal();
                if (td_timing.reference_finish) td_timing.reference_finish(done);
            } else if (done) split_tx.clear_journal();
            if (done && revoke >= 0) {
                for (const auto& h : freed) used_sites.erase(IDX(h.lower_l, h.x, h.y));
                three_d_hbt_used_count -= 2;
                ++next_revoke; ++exchanged;
                if (LOG)
                    printf("    [mls-exchange] net=%s revoked=%s grouped_gain_um=%.1f gate_j_um=%.1f\n",
                           db::nets[db_net].name.c_str(),
                           db::nets[routedb::nets[revoke].original_net_id].name.c_str(),
                           marginal[next_revoke - 1].first, gate_j);
            }
        }
        if (done) {
            owner.recordSplitModelI(db_net, plan.sink_elmore_after);
            used_sites.insert(IDX(kLower, h0.x, h0.y)); used_sites.insert(IDX(kLower, h2.x, h2.y));
            three_d_hbt_used_count += 2;
            ++committed;
        }
        if (f3dgr::grouped_route::splitDJFull()) {
            const double dj_full = d_j + (std::isfinite(sdj_cong_um) ? sdj_cong_um : 0.0);
            ++sdj_eval; sdj_sum_all += dj_full;
            if (done) { ++sdj_acc; sdj_sum_acc += dj_full; }
            printf("    [split-dj] net=%s cut=%d dJ_um=%.3f timing_um=%.3f wire_um=%.3f hbt_um=%.3f cong_um=%.3f via_um=%.3f accepted=%d reason=%s\n",
                   db::nets[db_net].name.c_str(), plan.cut, dj_full, d_timing_um, d_wire_um, d_hbt_um, sdj_cong_um, d_via_um,
                   done ? 1 : 0, done ? "committed" : (reject ? reject : "none"));
        }
        f3dgr::grouped_route::djAvailNote(4, d_timing_um != 0.0);  // C2
        if (plan.am_on) {
            ++am_nets; const bool differs = plan.am_cut_dj != plan.am_loss_cut; am_differs += differs;
            printf("    [split-argmin] net=%s pins=%zu cand=%d cut_loss=%d cut_dj=%d plan_cut_final=%d dj_loss_cut=%.3f dj_argmin=%.3f differs=%d w_est=%.3f w_exact=%.3f cong_est=%.3f cong_exact=%.3f\n",
                   db::nets[db_net].name.c_str(), db::nets[db_net].pin_access_groups.size(), plan.am_n, plan.am_loss_cut, plan.am_cut_dj, plan.cut,
                   plan.am_dj_loss_cut, plan.am_dj_argmin, differs ? 1 : 0, plan.am_w_est, d_wire_um, plan.am_cong_est, sdj_cong_um);
        }
        if (LOG)
            printf("    [mls-split] net=%s cut=%d cluster_pins=%d worst_gap_ps=%.1f->%.1f loss_ps=%.1f->%.1f "
                   "trunk_um=%.1f d_wire_um=%.1f d_via_um=%.1f d_timing_um=%.1f d_j_um=%.1f gate_j_um=%.1f hbt=(%d,%d)-(%d,%d) "
                   "candidates=%d evaluated=%d plan_sec=%.3f result=%s\n",
                   db::nets[db_net].name.c_str(), plan.cut, cluster_pins, plan.worst_gap_before_ps,
                   plan.worst_gap_after_ps, plan.loss_before_ps, plan.loss_after_ps, plan.trunk_um, d_wire_um,
                   d_via_um, d_timing_um, d_j, gate_j, h0.x, h0.y, h2.x, h2.y, plan.candidates, plan.evaluated,
                   plan_sec, done ? "committed" : reject);
    }
    if (f3dgr::timing::TimingOwner::splitArgminDj())
        printf("    [split-argmin] GLOBAL phase=%s nets=%d differs_sum=%d cong_hook_calls=%ld cong_hook_nonzero=%ld trunk_layer_miss=%ld\n", before_maze ? "before_maze" : "post_guide", am_nets, am_differs,
               g_am_hook_calls.load(), g_am_hook_nonzero.load(), g_am_hook_layer_miss.load());
    if (f3dgr::grouped_route::splitDJFull())
        printf("    [split-dj] GLOBAL phase=%s evaluated=%d accepted=%d sum_dJ_accepted_um=%.3f sum_dJ_all_um=%.3f\n",
               before_maze ? "before_maze" : "post_guide", sdj_eval, sdj_acc, sdj_sum_acc, sdj_sum_all);
    f3dgr::grouped_route::djAvailPrint(before_maze ? "mls_split_before_maze" : "mls_split_post_guide");
    if (committed) {
        ++f3dgr::hbt_site_topology_revision;
        graph::rebuild_authoritative_demand_from_current_routes();
        graph::canonical_route_graph_refresh_dirty_cpu("mls_timing_split");
        graph::mark_three_d_route_slots_mutated_cpu("mls_timing_split");
        close_3d_route_checkpoint_or_exit("mls_timing_split", "mls_timing_split", false);
        // The rebind is a full reference STA (bp_fe 2.0 s, bp_be 4.4 s; board
        // F9) whose only readers after M2 are the final timing reports: guide
        // output does not read the timer.  Rebind only when a report asks.
        // Before Maze the timer is read by every later gate: always rebind.
        const char* mi = std::getenv("MYGR_MODEL_I_TNS");
        const char* fr = std::getenv("MYGR_FINAL_TIMING_REPORT");
        if (before_maze || (mi != nullptr && std::atoi(mi) > 0) || (fr != nullptr && std::atoi(fr) != 0))
            owner.bind(before_maze ? "mls_timing_split_la" : "mls_timing_split");
    }
    if (before_maze) owner.reportModelITns("after_mls_split_la");
    else {
        owner.reportModelITns("final");
        probe_demand("final");
        // L2d: MYGR_TREE_DEF=<path> writes the final model I trees as a DEF (default off).
        if (static const char* tree_def = std::getenv("MYGR_TREE_DEF"); tree_def != nullptr && *tree_def != 0)
            owner.writeModelITreeDef(tree_def);
    }
    owner.probeCrit(before_maze ? "m2_done_la" : "m2_done");  // PC probe
    owner.probeTraj(before_maze ? "m2_la" : "m2", before_maze ? "after_mls_split_la" : "final",
                    probe_traj_layer_of(), std::nan(""), (double)three_d_hbt_used_count);  // PT probe
    printf("    [mls-split-phase] phase=%s committed=%d\n", before_maze ? "before_maze" : "post_guide", committed);
    if (hsd_cuts) printf("    [hbt-site-dj] cuts=%lld alt_better=%lld chosen_alt=%lld\n", hsd_cuts, hsd_alt_better, hsd_chosen_alt);
    printf("    [mls-split] nets=%zu planned=%d committed=%d exchanged=%d exchange_tried=%d candidates_evaluated=%d plan_sec=%.3f planned_net_sec=%.3f threads=%d seconds=%.3f\n",
           todo.size(), planned, committed, exchanged, exchange_tried, evaluated, plan_total_sec, planned_sec,
           omp_get_max_threads(), elapsed_time() - started);
    fflush(stdout);
    owner.mlsSplitCacheClear();
    return committed;
}

// M3 probe (report only): net pairs joined by one input HBT, filled before route().
static std::vector<std::pair<int,int>> g_probe_bond_nets;
void route() {
    // 3D GR naming contract:
    // 1. CH-RSMT / Topology Planning：构造 whole-net tree 与合法 HBT plan。
    // 2. 3D-CGR：在真实金属层上联合选择 physical pattern、layer、
    //    ordinary via 并原子发布 whole-net route。
    // 3. Initial Checkpoint：发布 canonical graph / physical demand 并验证完整性。
    // 4. 3D Physical Pattern RRR：按 overflow contributor 顺序建立一张
    //    physical L/Z/3-bend/layer/via DAG，执行 exact replacement 和原子提交。
    // 5. Physical Checkpoint：验证并发布最终物理状态。
    // 6. Maze Routing：协商式 true-3D congestion maze/RRR；旧代码符号里的 Stage3/P1
    //    指的就是这一步。
    // 7. Final Route Guide Export：输出最终真实 route，检查 HBT 合法性和 original-net 连通。
    // Apply cost scales after input loading but before the routing database
    // copies costs into its host-side resource tables.
    apply_mygr_route_cost_runtime_knobs();
    build_routing_database();
    if(!three_d_enabled) {
        fprintf(stderr, "F3DGR requires a 3D routing database\n");
        exit(2);
    }
    printf("Build routing database done.\n");
    if(std::getenv("MYGR_STOP_AFTER_BUILD_DB") != nullptr) {
        printf("[%5.1f] MYGR_STOP_AFTER_BUILD_DB set: stop after database/resource initialization\n",
               elapsed_time());
        fflush(stdout);
        return;
    }

    apply_mygr_pala_runtime_knobs();
    apply_mygr_pattern_runtime_knobs();
    apply_mygr_stage3_runtime_knobs();
    apply_mygr_route_deadline_runtime_knobs();
    f3dgr::RoutingStopPolicy routing_stop_policy;
    apply_mygr_max_gcell_policy_knobs(three_d_enabled, routing_stop_policy);
    // After the PALA knobs: the DRC potential converts its price through the
    // soft-pass wire weight V2_LA_RRR_SOFT_WL_X100 set there.
    configure_unified_drc_potential();
    if (pin_softcap_requested()) apply_pin_softcap();
    f3dgr::RoutingStopState routing_stop_state;
    const auto routing_quality_snapshot = [] (
        const graph::RoutingOverflowSummary &summary) {
        return f3dgr::RoutingQualitySnapshot{
            summary.total_overflow,
            summary.zero_capacity_overflow,
            summary.max_gcell_congestion_percent,
            summary.p1_effective_over_target_gcell_count,
            summary.p1_effective_over_target_excess_demand};
    };
    auto apply_adaptive_cost_schedule = [&] (
        f3dgr::CandidateStage stage,
        int round,
        const graph::RoutingOverflowSummary &before) {
        const f3dgr::RoutingAdaptiveCostSchedule schedule =
            f3dgr::makeRoutingAdaptiveCostSchedule(
                stage, round, before.total_overflow,
                before.zero_capacity_overflow,
                routing_stop_state.consecutive_low_gain_rounds);
        f3dgr::setActiveRoutingAdaptiveCostSchedule(schedule);
        of_cost_scale = schedule.congestion_price_scale;
        if(LOG) {
            if (f3dgr::routing_objective::config().enabled) {
                printf("    [cost-schedule] stage=%s contract=RoundCheckpoint round=%d objective=common_J before=(tof=%.6g,zero=%.6g) acceptance=complete_candidate_and_batch_J timing_um_per_ps=%.9g\n",
                       f3dgr::candidateStageManifestName(stage), round,
                       before.total_overflow, before.zero_capacity_overflow,
                       f3dgr::routing_objective::config().timing_um_per_ps);
            } else {
                printf("    [cost-schedule] stage=%s contract=RoundCheckpoint round=%d phase=%s before=(tof=%.6g,zero=%.6g) low_gain_streak=%d congestion_scale=%.6g owners=(tof=%d,ace=%d,max=%d,stage_cost=%d,history=%d,via_soft_guard=%d) timing_owner=0\n",
                       f3dgr::candidateStageManifestName(stage),
                       round,
                       f3dgr::routingAdaptivePhaseName(schedule.phase),
                       before.total_overflow,
                       before.zero_capacity_overflow,
                       schedule.low_gain_streak,
                       schedule.congestion_price_scale,
                       schedule.total_overflow_owner_enabled ? 1 : 0,
                       schedule.ace_owner_enabled ? 1 : 0,
                       schedule.max_gcell_owner_enabled ? 1 : 0,
                       schedule.stage_cost_owner_enabled ? 1 : 0,
                       schedule.history_owner_enabled ? 1 : 0,
                       schedule.via_soft_hard_guard_enabled ? 1 : 0);
            }
            fflush(stdout);
        }
    };
    struct MazeRrrBudgetSnapshot {
        int candidates = 0;
        int trials = 0;
        int accepts = 0;
    };
    auto save_maze_rrr_budget = [] () {
        return MazeRrrBudgetSnapshot{
            EXPANDED_SOURCE_MAZE_MAX_CANDIDATES,
            EXPANDED_SOURCE_MAZE_MAX_TRIALS,
            EXPANDED_SOURCE_MAZE_MAX_ACCEPTS};
    };
    auto restore_maze_rrr_budget = [] (
        const MazeRrrBudgetSnapshot &snapshot) {
        EXPANDED_SOURCE_MAZE_MAX_CANDIDATES = snapshot.candidates;
        EXPANDED_SOURCE_MAZE_MAX_TRIALS = snapshot.trials;
        EXPANDED_SOURCE_MAZE_MAX_ACCEPTS = snapshot.accepts;
    };
    auto apply_total_overflow_maze_rrr_budget = [&] (
        int round,
        const graph::RoutingOverflowSummary &before) {
        if(before.total_overflow <= 0.0 &&
           before.zero_capacity_overflow <= 0.0)
            return;
        const int base_candidates =
            std::max(1, EXPANDED_SOURCE_MAZE_MAX_CANDIDATES);
        const int base_trials =
            std::max(1, EXPANDED_SOURCE_MAZE_MAX_TRIALS);
        const int base_accepts =
            std::max(1, EXPANDED_SOURCE_MAZE_MAX_ACCEPTS);
        // FastRoute/InstantGR both spend more RRR effort only while violations
        // remain.  Use authoritative total overflow to size candidate support;
        // max-GCell is intentionally not part of this budget rule.
        const double tof =
            std::max({0.0,
                      before.total_overflow,
                      before.positive_capacity_total_overflow});
        const double overfull_edges =
            static_cast<double>(std::max(0, before.overfull_edge_count));
        const int tof_support =
            static_cast<int>(std::ceil(std::sqrt(tof)));
        const int edge_support =
            static_cast<int>(std::ceil(overfull_edges / 1024.0));
        const int adaptive_accepts =
            std::min(512,
                     std::max(base_accepts,
                              std::max(tof_support, edge_support)));
        const int adaptive_trials =
            std::min(4096,
                     std::max(base_trials, 6 * adaptive_accepts));
        const int adaptive_candidates =
            std::min(32768,
                     std::max(base_candidates, 2 * adaptive_trials));
        EXPANDED_SOURCE_MAZE_MAX_ACCEPTS = adaptive_accepts;
        EXPANDED_SOURCE_MAZE_MAX_TRIALS = adaptive_trials;
        EXPANDED_SOURCE_MAZE_MAX_CANDIDATES = adaptive_candidates;
        if(LOG) {
            printf("    [maze-rrr-budget] policy=total_overflow_scaled_support round=%d before=(tof=%.6g,zero=%.6g,overfull_edges=%d) base=(candidates=%d,trials=%d,accepts=%d) active=(candidates=%d,trials=%d,accepts=%d) max_gcell_owner=0\n",
                   round,
                   before.total_overflow,
                   before.zero_capacity_overflow,
                   before.overfull_edge_count,
                   base_candidates,
                   base_trials,
                   base_accepts,
                   EXPANDED_SOURCE_MAZE_MAX_CANDIDATES,
                   EXPANDED_SOURCE_MAZE_MAX_TRIALS,
                   EXPANDED_SOURCE_MAZE_MAX_ACCEPTS);
            fflush(stdout);
        }
    };
    ENABLE_CONTEST_METAL_SHARING_CONTRACT =
        mygr_env_flag_enabled("MYGR_CONTEST_METAL_SHARING_CONTRACT");
    if(LOG) {
            printf("[%5.1f] Contest Metal Sharing contract: %s (movable HBT count=0_or_2; input-presplit nets retain fixed boundaries)\n",
               elapsed_time(),
               ENABLE_CONTEST_METAL_SHARING_CONTRACT ? "enabled" : "disabled");
        fflush(stdout);
    }
    // route() can be invoked more than once through the embedded API.  Reset
    // the effective absolute deadline before deriving it from this invocation's
    // runtime knobs so a prior enabled run cannot leak into a disabled run.
    ROUTE_DEADLINE_SEC = 0.0;
    if(three_d_enabled && ROUTE_TOTAL_TIME_BUDGET_SEC > 0.0) {
        ROUTE_DEADLINE_SEC = ROUTE_TOTAL_TIME_BUDGET_SEC;
        if(LOG) {
            printf("[%5.1f] 3D route hard deadline enabled: total_budget=%.1fs maze_reserve=%.1fs finalize_reserve=%.1fs\n",
                   elapsed_time(), ROUTE_TOTAL_TIME_BUDGET_SEC,
                   ROUTE_STAGE3_RESERVE_SEC, ROUTE_FINALIZE_RESERVE_SEC);
            fflush(stdout);
        }
    }
    const double hard_deadline_finalize_reserve_sec =
        ROUTE_FINALIZE_RESERVE_SEC;
    ROUTE_EFFECTIVE_FINALIZE_RESERVE_SEC =
        route_deadline_enabled()
            ? hard_deadline_finalize_reserve_sec
            : ROUTE_FINALIZE_RESERVE_SEC;
    if(three_d_enabled && route_deadline_enabled() && LOG) {
        printf("[%5.1f] 3D route hard deadline effective reserves: maze=%.1fs finalize=%.1fs\n",
               elapsed_time(), ROUTE_STAGE3_RESERVE_SEC,
               hard_deadline_finalize_reserve_sec);
        fflush(stdout);
    }
    // The manifest is an observation of the effective runtime state.  Print it
    // only after ROUTE_DEADLINE_SEC and its reserves have been initialized.
    if (f3dgr::routing_objective::config().enabled) {
        printf("    [cost-manifest] objective=J_um terms=physical_wirelength,ordinary_cut_count,per_physical_edge_Phi,timing_loss,global_HBT_excess\n");
        printf("    [cost-manifest] physical_route_search=frozen_resource_and_RC_marginals complete_candidate=canonical_original_net_replacement timing_acceptance=incremental_current_endpoint_loss\n");
        printf("    [cost-manifest] topology_proposals=pre_layer_RC_and_wire_surrogate physical_resources_evaluated_after_layer_assignment=1\n");
        printf("    [cost-manifest] capacity=actual_layer_after_unmodeled_pin_cut_reserve ordinary_via_count=each_cut ordinary_via_shadow=original_net_metal_landing_union\n");
        printf("    [cost-manifest] hard_constraints=geometry,connectivity,wire_zero_capacity,HBT_site_and_physical_total HBT_30pct=finite_global_hinge\n");
        printf("    [cost-manifest] pala_and_maze_accept=delta_J_negative physical_pattern_accept=delta_J_negative guide_accept=delta_physical_J_plus_guide_RC_proxy_negative\n");
        printf("    [cost-manifest] completion=natural configured_maze_rounds=%d guide_proxy=TR_preprocessing final_quality=fixed_DRT_RCX_STA\n", EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS);
    } else {
        graph::print_cost_model_manifest(routing_stop_policy);
    }
    PROFILE_RSMT_BUILDER = std::getenv("MYGR_PROFILE_RSMT") != nullptr;
    if(three_d_enabled && LOG) {
        if (f3dgr::routing_flow::timing3d())
            printf("[%5.1f] Routing flow: Initial topology + mandatory HBT -> Grouped timing Pattern -> Density repair -> Residual sparse Maze -> Group-wise physical LA -> Route Guide Export\n", elapsed_time());
        else
            printf("[%5.1f] Routing flow: CA-RSMT + HBT Seed -> Joint PALA -> Refinement -> Maze -> Route Guide Export\n", elapsed_time());
        fflush(stdout);
    }

    for(int i = 0; i < db::nets.size(); i++)
        if(db::nets[i].pins.size() == 1 && db::nets[i].subnets.empty())
            nets2output.push(i);
    thread output_thread1(graph::output_nets);
    output_thread1.join();

    vector<int> nets2route_all(nets.size());
    for(int i = 0; i < nets.size(); i++) nets2route_all[i] = i;
    // v1 T7.1 (MYGR_TD_TRUNK_TOPO=<min sinks>): single-die nets with more
    // sinks get the clustered-trunk topology (construct_rsmt), trunk edges on
    // the lowest-R layers (Joint PALA domains) and no Pattern / Maze rip-up.
    // Needs the timing owner for clock flags and the layer RC table.
    // MYGR_SLT_MAX_SLACK=<ps>: the shallow-light tree (MYGR_SLT_EPS) only for
    // timing-critical nets, i.e. whose driver's imported slack is below <ps>;
    // clock and untimed nets never qualify.  Needs the timing owner.
    // MYGR_SLT_SELECT is read only inside this block: without MAX_SLACK it is
    // silently ignored (F84), so say so.
    if (std::getenv("MYGR_SLT_SELECT") != nullptr && std::getenv("MYGR_SLT_MAX_SLACK") == nullptr &&
        shallow_light_eps_host() > 0.0)
        printf("    [slt] WARNING MYGR_SLT_SELECT ignored: needs MYGR_SLT_MAX_SLACK\n");
    if (const char* slt_slack_env = std::getenv("MYGR_SLT_MAX_SLACK");
        slt_slack_env != nullptr && shallow_light_eps_host() > 0.0) {
        auto& owner = f3dgr::timing::timingOwner();
        const std::vector<char> clock = owner.clockNets();
        const double max_slack = std::atof(slt_slack_env);
        auto& selected = shallow_light_selected_host();
        selected.assign(db::nets.size(), 0);
        long long count = 0;
        for (size_t n = 0; n < db::nets.size() && n < clock.size(); ++n) {
            selected[n] = !clock[n] &&
                owner.driverSlackPs(static_cast<int>(n)) < max_slack;
            count += selected[n];
        }
        printf("    [slt] critical selection max_slack_ps=%.1f nets=%lld timing_owner=%d\n",
               max_slack, count, owner.configured() ? 1 : 0);
        // MYGR_SLT_SELECT=1: per-net tree choice by whole-tree weighted
        // Elmore needs each selected net's electrical input (criticality
        // weights from the fast timer's loss gradient, pin caps, calibrated
        // directional RC, driver load price).
        const char* select_env = std::getenv("MYGR_SLT_SELECT");
        if (select_env != nullptr && std::atoi(select_env) != 0 &&
            owner.prepareTrunkTech(true)) {
            const double start = elapsed_time();
            std::vector<int> nets;
            for (size_t n = 0; n < selected.size(); ++n)
                if (selected[n]) nets.push_back(static_cast<int>(n));
            shallow_light_electrical_host() = owner.trunkElectricalInputs(nets);
            // E26 (MYGR_SLT_SCORE=1): the score's wire price joins the choice.
            shallow_light_score_rho_host() = owner.scoreWirePricePsPerUm();
            printf("    [slt] electrical inputs=%zu of %zu selected nets, %.2fs wire_price_ps_per_um=%.4g\n",
                   shallow_light_electrical_host().size(), nets.size(),
                   elapsed_time() - start, shallow_light_score_rho_host());
        }
    }
    // MYGR_PD_ALPHA=cf / MYGR_CD_TREE=1 (topology.hpp tree_timing_*): timing-aware
    // tree candidates for every non-clock net (or, with MYGR_SLT_MAX_SLACK, only
    // nets whose driver slack is below it).  Needs the timing owner; say so loudly
    // when it is missing so the switches cannot become silent no-ops (F84).
    if (slt_graded_host() && shallow_light_eps_host() <= 0.0)
        printf("    [slt-v2] WARNING MYGR_SLT_GRADED ignored: needs MYGR_SLT_EPS > 0\n");
    if (slt_cong_host() && shallow_light_eps_host() <= 0.0)
        printf("    [slt-v2] WARNING MYGR_SLT_CONG ignored: needs MYGR_SLT_EPS > 0\n");
    if (slt_graded_host() && tree_timing_select_host())
        printf("    [slt-v2] NOTE MYGR_SLT_GRADED bypasses MYGR_SLT_SELECT candidates\n");
    if (tree_pd_alpha_host() || tree_cd_host() || tree3d_joint_host() || rsmt_tc_host() || (slt_graded_host() && shallow_light_eps_host() > 0.0)) {
        auto& owner = f3dgr::timing::timingOwner();
        const std::vector<char> clock = owner.clockNets();
        if (!owner.configured() || clock.empty()) {
            printf("    [tree-timing] WARNING MYGR_PD_ALPHA / MYGR_CD_TREE inactive: timing owner not configured\n");
        } else if (!owner.prepareTrunkTech(true)) {
            printf("    [tree-timing] WARNING MYGR_PD_ALPHA / MYGR_CD_TREE inactive: prepareTrunkTech failed\n");
        } else {
            const char* slack_env = std::getenv("MYGR_SLT_MAX_SLACK");
            const double max_slack = slack_env != nullptr ? std::atof(slack_env) : 0.0;
            const double start = elapsed_time();
            std::vector<int> nets;
            for (size_t n = 0; n < db::nets.size() && n < clock.size(); ++n)
                if (!clock[n] && (slack_env == nullptr ||
                                  owner.driverSlackPs(static_cast<int>(n)) < max_slack))
                    nets.push_back(static_cast<int>(n));
            tree_timing_electrical_host() = owner.trunkElectricalInputs(nets);
            auto& tc = tree_timing_tc_host();
            tc.assign(db::nets.size(), -1.0);
            double tc_max = 0.0;
            for (const auto& [n, input] : tree_timing_electrical_host()) {
                double w = 0.0;
                for (const auto& pin : input.pins) w = std::max(w, pin.weight);
                tc[n] = w;
                tc_max = std::max(tc_max, w);
            }
            slt_j_wmax_host() = tc_max;
            slt_j_um_per_ps_host() = f3dgr::routing_objective::config().timing_um_per_ps;
            for (double& v : tc)
                if (v >= 0.0) v = tc_max > 0.0 ? v / tc_max : 0.0;
            if (slt_graded_host()) {
                std::vector<double> timed;
                for (double v : tc) if (v >= 0.0) timed.push_back(v);
                if (!timed.empty()) {
                    std::nth_element(timed.begin(), timed.begin() + timed.size() / 2, timed.end());
                    tree_timing_tc_thr_host() = timed[timed.size() / 2];
                }
                printf("    [slt-v2] graded tc median threshold=%.6g over %zu timed nets\n",
                       tree_timing_tc_thr_host(), timed.size());
            }
            tree_timing_rho_host() = owner.scoreWirePricePsPerUm();
            if (tree3d_topn_host() > 0.0) {   // R1 gate: same rank key as coreflow::rankInitialCriticalities (wns mode), per db net
                std::vector<std::pair<double, int>> q;   // (driver slack ps, net): negative-slack nets only
                for (int n : nets) { const double sl = owner.driverSlackPs(n); if (sl < 0.0) q.emplace_back(sl, n); }
                std::stable_sort(q.begin(), q.end(), [](const auto& a, const auto& b) { return a.first < b.first; });   // most critical first
                auto& gate = tree3d_gate_host();
                gate.assign(db::nets.size(), 0);
                const std::size_t keep = static_cast<std::size_t>(std::ceil(tree3d_topn_host() * q.size()));
                for (std::size_t i = 0; i < q.size(); ++i)   // a tie group at the cut is kept whole (equal slack = equal rank)
                    if (i < keep || q[i].first == q[keep - 1].first) gate[q[i].second] = 1;
                std::size_t ng = 0; for (char c : gate) ng += c != 0;
                printf("    [tree3d-gate] topn=%.4g negative_slack_nets=%zu gate_nets=%zu\n", tree3d_topn_host(), q.size(), ng);
            }
            if (rsmt_tc_host()) {   // MYGR_RSMT_TC gate: CoreFlow wns rank, tc=(pos/|Q|)^2 (rankInitialCriticalities), top MYGR_RSMT_TC_TOPN
                std::vector<std::pair<double, int>> q;
                for (int n : nets) { const double sl = owner.driverSlackPs(n); if (sl < 0.0) q.emplace_back(sl, n); }
                std::stable_sort(q.begin(), q.end(), [](const auto& a, const auto& b) { return a.first > b.first; });   // least critical first
                auto& g = rsmt_tc_gate_host();
                g.assign(db::nets.size(), -1.0);
                const double cut = 1.0 - rsmt_tc_topn_host();   // keep pos/|Q| > 1 - topn (ties share the group's last pos)
                std::size_t ng = 0;
                for (std::size_t i = 0; i < q.size();) {
                    std::size_t e = i + 1; while (e < q.size() && q[e].first == q[i].first) ++e;
                    const double r = double(e) / double(q.size());
                    for (; i < e; ++i) if (r > cut) { g[q[i].second] = r * r; ++ng; }
                }
                printf("    [rsmt-tc-gate] topn=%.4g negative_slack_nets=%zu gate_nets=%zu\n", rsmt_tc_topn_host(), q.size(), ng);
            }
            printf("    [tree-timing] pd_alpha=%d cd_tree=%d select=%d electrical inputs=%zu of %zu nets, "
                   "max_W=%.4g rho=%.4g, %.2fs\n",
                   tree_pd_alpha_host() ? 1 : 0, tree_cd_host() ? 1 : 0,
                   tree_timing_select_host() ? 1 : 0, tree_timing_electrical_host().size(),
                   nets.size(), tc_max, tree_timing_rho_host(), elapsed_time() - start);
            if (tree_timing_electrical_host().empty() || tc_max <= 0.0)
                printf("    [tree-timing] WARNING no net has a positive sink weight: switches are no-ops\n");
        }
    }
    if (rsmt_tc_host() && rsmt_tc_gate_host().empty())   // fail-closed, as TREE3D_TOPN below
        throw std::runtime_error("MYGR_RSMT_TC set but the tc gate was not built (timing owner not configured or prepareTrunkTech failed)");
    if (tree3d_topn_host() > 0.0 && tree3d_gate_host().empty())   // fail-closed: a skipped tree-timing block must not gate every net out silently
        throw std::runtime_error("MYGR_TREE3D_TOPN set but the top-N% gate was not built (timing owner not configured or prepareTrunkTech failed)");
    if (const char* ddes_env = std::getenv("MYGR_RSMT_DELAY_DRIVEN");
        ddes_env != nullptr && std::atoi(ddes_env) != 0) {
        if (f3dgr::routing_flow::timing3d())
            throw std::runtime_error("MYGR_RSMT_DELAY_DRIVEN is a legacy initial-tree alternative; disable it for timing3d");
        namespace ddes = f3dgr::td::delay_steiner;
        auto& cfg = ddes::configuration();
        if (shallow_light_eps_host() > 0.0 || std::getenv("MYGR_TD_TRUNK_TOPO") != nullptr)
            throw std::runtime_error("RSLT-ER+DDES requires SLT and clustered-trunk alternatives disabled");
        if (const char* value = std::getenv("MYGR_RSLT_ALPHA")) cfg.options.alpha = std::atof(value);
        if (const char* value = std::getenv("MYGR_DDES_ROUNDS")) cfg.options.rounds = std::atoi(value);
        if (const char* value = std::getenv("MYGR_DDES_CANDIDATE_EDGES")) cfg.options.candidate_edges = std::atoi(value);
        const char* min_env = std::getenv("MYGR_DDES_MIN_SINKS");
        const char* max_env = std::getenv("MYGR_DDES_MAX_NETS");
        const char* slack_env = std::getenv("MYGR_DDES_MAX_SLACK");
        const int min_sinks = min_env ? std::atoi(min_env) : 4;
        const int max_nets = max_env ? std::atoi(max_env) : 64;
        const double max_slack = slack_env ? std::atof(slack_env) : 0.0;
        if (!std::isfinite(cfg.options.alpha) || cfg.options.alpha < 1.0 ||
            cfg.options.rounds < 0 || cfg.options.candidate_edges < 0 || min_sinks < 1 ||
            max_nets < 1 || !std::isfinite(max_slack))
            throw std::runtime_error("Invalid RSLT-ER+DDES experiment parameters");
        auto& owner = f3dgr::timing::timingOwner();
        if (!owner.prepareTrunkTech(true))
            throw std::runtime_error("RSLT-ER+DDES requires a configured timing owner and complete RC inputs");
        const auto clock = owner.clockNets();
        std::vector<std::pair<double, int>> eligible;
        for (int n = 0; n < static_cast<int>(db::nets.size()) && n < static_cast<int>(clock.size()); ++n)
            if (!clock[n] && static_cast<int>(db::nets[n].pins.size()) > min_sinks &&
                owner.driverSlackPs(n) < max_slack)
                eligible.emplace_back(owner.driverSlackPs(n), n);
        std::sort(eligible.begin(), eligible.end());
        std::vector<int> selected;
        for (const auto& item : eligible) {
            if (static_cast<int>(selected.size()) >= max_nets) break;
            selected.push_back(item.second);
        }
        cfg.electrical = owner.trunkElectricalInputs(selected);
        cfg.enabled = true;
        printf("    [rslt-ddes] selected=%zu complete_inputs=%zu alpha=%.6g rounds=%d candidate_edges=%d min_sinks=%d max_slack_ps=%.6g\n",
               selected.size(), cfg.electrical.size(), cfg.options.alpha, cfg.options.rounds,
               cfg.options.candidate_edges, min_sinks, max_slack);
    }
    if (const char* trunk_env = std::getenv("MYGR_TD_TRUNK_TOPO");
        trunk_env != nullptr && std::atoi(trunk_env) > 0) {
        auto& owner = f3dgr::timing::timingOwner();
        auto& trunk = ::f3dgr::td::trunkTopology();
        const char* refine_env = std::getenv("MYGR_TD_TRUNK_RC_REFINE");
        trunk.rc_refine = refine_env != nullptr && std::atoi(refine_env) != 0;
        const std::vector<char> clock = owner.clockNets();
        if (!clock.empty() && owner.prepareTrunkTech(trunk.rc_refine)) {
            trunk.min_sinks = std::atoi(trunk_env);
            if (const char* tile = std::getenv("MYGR_TD_TRUNK_TILE"))
                trunk.tile = std::max(1, std::atoi(tile));
            // MYGR_TD_TRUNK_MAX_SLACK=<ps> (default 0): only nets whose
            // driver's imported slack is below it, i.e. timing-critical nets;
            // untimed nets (reset / constant, slack unknown) never qualify.
            const char* max_slack_env = std::getenv("MYGR_TD_TRUNK_MAX_SLACK");
            const double max_slack =
                max_slack_env != nullptr ? std::atof(max_slack_env) : 0.0;
            trunk.excluded.assign(db::nets.size(), 1);
            for (size_t n = 0; n < db::nets.size() && n < clock.size(); ++n)
                trunk.excluded[n] = clock[n] ||
                    !(owner.driverSlackPs(static_cast<int>(n)) < max_slack);
            // MYGR_TD_TRUNK_ROOT_FRAC (default 0.002): the cluster roots (one
            // via stack each, ~7 vias) of all trunk nets together may number
            // at most this fraction of all net pins (~1.3% of the vias: the
            // part of the fixed 3% via budget left after PALA).  Candidates
            // are taken in driver-slack order until it is spent.
            const char* frac_env = std::getenv("MYGR_TD_TRUNK_ROOT_FRAC");
            const double root_frac = frac_env != nullptr ? std::atof(frac_env) : 0.002;
            long long total_pins = 0;
            for (const auto& db_net : db::nets) total_pins += (long long)db_net.pins.size();
            const long long root_budget = (long long)(root_frac * (double)total_pins);
            struct TrunkCandidate { double slack; int net; long long roots; };
            std::vector<TrunkCandidate> candidates;
            for (int n = 0; n < (int)db::nets.size(); ++n) {
                const auto& db_net = db::nets[n];
                if (trunk.excluded[n] || db_net.subnets.size() != 1 ||
                    (int)db_net.pins.size() <= trunk.min_sinks)
                    continue;
                std::set<std::pair<int, int>> gcells, tiles;
                for (int pin : db_net.pins) {
                    const int x = pin / db::Y % db::X, y = pin % db::Y;
                    gcells.insert({x, y});
                    tiles.insert({x / trunk.tile, y / trunk.tile});
                }
                if ((int)gcells.size() <= trunk.min_sinks) continue;
                candidates.push_back({owner.driverSlackPs(n), n, (long long)tiles.size()});
            }
            std::sort(candidates.begin(), candidates.end(),
                      [](const TrunkCandidate& a, const TrunkCandidate& b) {
                          return a.slack != b.slack ? a.slack < b.slack : a.net < b.net;
                      });
            long long roots_used = 0;
            int selected = 0;
            for (const TrunkCandidate& c : candidates) {
                if (roots_used + c.roots <= root_budget) {
                    roots_used += c.roots;
                    selected++;
                } else {
                    trunk.excluded[c.net] = 1;
                }
            }
            printf("    [td-trunk] candidates=%zu selected=%d roots=%lld root_budget=%lld (frac=%.4f of %lld pins)\n",
                   candidates.size(), selected, roots_used, root_budget, root_frac, total_pins);
            trunk.flagged.assign(db::nets.size(), 0);
            trunk.roots.assign(db::nets.size(), {});
            trunk.refinement.assign(db::nets.size(), {});
            trunk.electrical.clear();
            if (trunk.rc_refine)
                for (const TrunkCandidate& c : candidates)
                    if (!trunk.excluded[c.net]) {
                        auto input = owner.trunkElectricalInput(c.net);
                        double cap = 0.0, weight = 0.0;
                        for (const auto& pin : input.pins) {
                            cap += pin.cap_ff; weight += pin.weight;
                        }
                        printf("    [td-trunk-model] net=%s terminals=%zu cap_ff=%.6f sum_weight=%.6f driver_load_price=%.6f directional_rc=(%.9g,%.9g,%.9g,%.9g)\n",
                               db::nets[c.net].name.c_str(), input.pins.size(), cap, weight,
                               input.driver_load_price, input.horizontal_r, input.horizontal_c,
                               input.vertical_r, input.vertical_c);
                        // Optional complete input for replaying individual
                        // sink predictions outside a full routing experiment.
                        if (const char* dump = std::getenv("MYGR_TD_TRUNK_MODEL_DUMP");
                            dump != nullptr && dump[0] != '\0') {
                            std::filesystem::create_directories(dump);
                            const auto file = std::filesystem::path(dump) /
                                              (std::to_string(c.net) + ".txt");
                            FILE* fp = std::fopen(file.c_str(), "w");
                            if (fp == nullptr)
                                throw std::runtime_error("cannot open trunk model dump");
                            std::fprintf(fp, "%zu %zu %zu %d\n%.17g %.17g %.17g %.17g %.17g\n",
                                         input.x_um.size(), input.y_um.size(),
                                         input.pins.size(), trunk.tile,
                                         input.horizontal_r, input.horizontal_c,
                                         input.vertical_r, input.vertical_c,
                                         input.driver_load_price);
                            for (double x : input.x_um) std::fprintf(fp, "%.17g ", x);
                            std::fprintf(fp, "\n");
                            for (double y : input.y_um) std::fprintf(fp, "%.17g ", y);
                            std::fprintf(fp, "\n");
                            for (const auto& pin : input.pins)
                                std::fprintf(fp, "%d %d %.17g %.17g\n", pin.at.first,
                                             pin.at.second, pin.cap_ff, pin.weight);
                            if (std::fclose(fp) != 0)
                                throw std::runtime_error("cannot close trunk model dump");
                        }
                        trunk.electrical.emplace(c.net, std::move(input));
                    }
            trunk.enabled = true;
        }
        printf("    [td-trunk] %s min_sinks=%d tile=%d\n",
               trunk.enabled ? "enabled" : "disabled (no timing owner)",
               trunk.min_sinks, trunk.tile);
    }
    // Stage 1 preserves input ownership. The timing3d factory compares the
    // component's unpublished CA/SLT and timing candidates before construction.
    Lshape_route::run_die_local_ca_rsmt_cpu(
        nets2route_all, active_initial_tree_planner, active_initial_tree_constructor);
    if (rsmt_tc_host()) rsmt_tc_report_host();
    active_initial_tree_planner = {};
    active_initial_tree_constructor = {};
    if(!f3dgr::td::initialTreeSeeds().empty())
        std::printf("    [input-hbt-dp-handoff] planned_seeds=%zu applied=%zu\n",
            f3dgr::td::initialTreeSeeds().size(),f3dgr::td::initialTreeSeedUses().load());
    // Optional visualization only: record the actual unlayered tree before
    // PALA. Diagonal tree edges describe connectivity, not routed wires.
    if (const char* path = std::getenv("MYGR_DUMP_RSMT")) {
        FILE* out = std::fopen(path, "w");
        if (!out) throw std::runtime_error("cannot open RSMT visualization output");
        std::fprintf(out, "net\tdie\tx1_um\ty1_um\tx2_um\ty2_um\n");
        for (const auto& net : routedb::nets)
            for (const auto& problem : net.die_local_problems)
                for (const auto& edge : problem.rsmt_edges) {
                    const int ax = XY_KEY_x(edge.u2d);
                    const int ay = XY_KEY_y(edge.u2d);
                    const int bx = XY_KEY_x(edge.v2d);
                    const int by = XY_KEY_y(edge.v2d);
                    std::fprintf(out, "%s\t%d\t%.6f\t%.6f\t%.6f\t%.6f\n",
                        db::nets[net.original_net_id].name.c_str(), problem.die,
                        double(db::x_grid_center.at(ax)) / db::def_unit,
                        double(db::y_grid_center.at(ay)) / db::def_unit,
                        double(db::x_grid_center.at(bx)) / db::def_unit,
                        double(db::y_grid_center.at(by)) / db::def_unit);
                }
        if (std::fclose(out)) throw std::runtime_error("cannot close RSMT visualization output");
    }
    if (const auto& cfg = ::f3dgr::td::delay_steiner::configuration(); cfg.enabled) {
        printf("    [rslt-ddes] nets=%lld kept_original=%lld replacements=%lld shifts=%lld candidates=%lld accepted_loss_ps=%.6f->%.6f wire_um=%.3f->%.3f\n",
               cfg.nets.load(), cfg.rejected.load(), cfg.replacements.load(), cfg.shifts.load(), cfg.candidates.load(),
               cfg.loss_before_milli.load() * 1e-3, cfg.loss_after_milli.load() * 1e-3,
               cfg.wire_before_milli.load() * 1e-3, cfg.wire_after_milli.load() * 1e-3);
    }
    if (shallow_light_eps_host() > 0.0) {
        const auto &slt = shallow_light_stats_host();
        // With MYGR_SLT_SELECT these counts cover every candidate tree built
        // (one per eps of the set per net); [slt-select] has the choices.
        printf("    [slt] %s eps=%.3f min_sinks=%d nets=%lld changed=%lld shortcuts=%lld length=%lld->%lld\n",
               shallow_light_select_stats_host().nets.load() > 0 ? "candidates" : "applied",
               shallow_light_eps_host(), shallow_light_min_sinks_host(),
               slt.nets.load(), slt.changed.load(), slt.shortcuts.load(),
               slt.length_before.load(), slt.length_after.load());
        const auto &sel = shallow_light_select_stats_host();
        if (sel.nets.load() > 0 || sel.incomplete.load() > 0) {
            std::string chose;
            const auto &eps_set = shallow_light_eps_set_host();
            for (std::size_t k = 0; k < eps_set.size() && k < sel.chose_eps.size(); ++k)
                chose += " eps" + std::to_string(eps_set[k]).substr(0, 4) + "=" +
                         std::to_string(sel.chose_eps[k].load());
            printf("    [slt-select] nets=%lld incomplete=%lld kept_rsmt=%lld%s loss_ps=%.3f->%.3f wire_um=%lld->%lld\n",
                   sel.nets.load(), sel.incomplete.load(), sel.kept_rsmt.load(),
                   chose.c_str(), sel.loss_rsmt_milli_ps.load() * 1e-3,
                   sel.loss_chosen_milli_ps.load() * 1e-3, sel.wire_rsmt_um.load(),
                   sel.wire_chosen_um.load());
        }
    }
    if (slt_graded_host() || slt_cong_host()) {
        const auto& ts = tree_timing_stats_host();
        printf("    [slt-v2] graded nets=%lld changed=%lld cong_rejected=%lld length %lld->%lld (changed nets, gcells) graded=%d cong=%d\n",
               ts.gr_nets.load(), ts.gr_changed.load(),
               shallow_light_stats_host().cong_rejected.load(),
               ts.gr_len_before.load(), ts.gr_len_after.load(),
               slt_graded_host() ? 1 : 0, slt_cong_host() ? 1 : 0);
    }
    if (tree3d_joint_host()) {   // always printed when the switch is on (atexit summaries can be lost)
        auto& js = tree3d_joint_stats_host();
        std::lock_guard<std::mutex> lk(js.m);
        printf("    [tree3d-joint] calls=%lld skipped=%lld nets=%lld changed=%lld wire_um before=%.1f after=%.1f\n",
               js.calls.load(), js.skipped.load(), js.nets, js.changed, js.wire_before, js.wire_after);
        if (tree3d_topn_host() > 0.0)   // R1 gate MECH: nets = joint ran, gated = passed the top-N% gate, rejected_worst_sink = J improved but worst sink worsened
            printf("    [tree3d-joint] nets=%lld gated=%lld changed=%lld rejected_worst_sink=%lld\n",
                   js.nets, tree3d_gated_host().load(), js.changed, tree3d_accept_stats_host().rejected_worst.load());
        if (tree3d_postp1_level_host() == 1) {   // P1-aware order, fallback form: postp1=1, no post-P1 rebuild (postp1_changed=0), P1-chain candidates excluded from the gate
            printf("    [tree3d-joint] postp1=1 postp1_changed=0 p1_chain_excluded=%lld\n", tree3d_p1_excluded_host().load());
            auto& a = tree3d_accept_stats_host();
            std::lock_guard<std::mutex> lk2(a.m);
            std::vector<size_t> ix(a.recs.size()); for (size_t i = 0; i < ix.size(); ++i) ix[i] = i;
            auto dj = [&](size_t i) { return std::fabs(a.recs[i].dloss + a.recs[i].dwl + a.recs[i].dcong); };
            std::sort(ix.begin(), ix.end(), [&](size_t x, size_t y) { return dj(x) > dj(y); });
            for (size_t k = 0; k < ix.size() && k < 3; ++k) {
                const auto& r = a.recs[ix[k]];
                printf("    [tree3d-joint] top_dJ%zu net=%s dJ=%.3f hbt_sites_before=n/a hbt_sites_after=n/a (P1 runs later: compare [p1cluster] hbt= lines)\n",
                       k + 1, r.name.c_str(), r.dloss + r.dwl + r.dcong);
            }
        }
        {   // tj8: global ratio_worst summary (per-net line only prints for audit nets; atexit lost to quick_exit)
            std::vector<double> rv = js.ratios;
            std::sort(rv.begin(), rv.end());
            printf("    [tree3d-joint-sum] nets=%lld changed=%lld ratio_worst_max=%.3f ratio_worst_p90=%.3f\n",
                   js.nets, js.changed, rv.empty() ? 0.0 : rv.back(),
                   rv.empty() ? 0.0 : rv[std::min(rv.size() - 1, (size_t)(0.9 * (double)rv.size()))]);
        }
        if (tree3d_accept_host()) {   // tj5: the atexit copies are lost to quick_exit
            auto& a = tree3d_accept_stats_host();
            printf("    [tree3d-accept] nets_tried=%lld accepted=%lld rejected=%lld dJ_sum_accepted=%.3f dJ_sum_rejected=%.3f\n",
                   a.tried.load(), a.accepted.load(), a.rejected.load(), a.dj_sum_accepted, a.dj_sum_rejected);
            // N9e report-only: per-net terms for the top-20 nets by |dJ| and net1194; dmaxElmore in ps, others um of J
            std::lock_guard<std::mutex> lk(a.m);
            std::vector<size_t> ix(a.recs.size()); for (size_t i = 0; i < ix.size(); ++i) ix[i] = i;
            auto dj = [&](size_t i) { return std::fabs(a.recs[i].dloss + a.recs[i].dwl + a.recs[i].dcong); };
            std::sort(ix.begin(), ix.end(), [&](size_t x, size_t y) { return dj(x) > dj(y); });
            for (size_t k = 0; k < ix.size(); ++k) {
                const auto& r = a.recs[ix[k]];
                if (k < 20 || r.name == "net1194")
                    printf("    [tree3d-accept] net=%s dJ_loss=%.3f dJ_wl=%.3f dJ_cong=%.3f dmaxElmore=%.3f accepted=%d\n", r.name.c_str(), r.dloss, r.dwl, r.dcong, r.dmax, r.acc);
            }
            printf("    [tree3d-accept] summary accepted=%lld rejected_worst=%lld\n", a.accepted.load(), a.rejected_worst.load());
        }
        if (tree3d_die_host())
            printf("    [tree3d-die] nets=%lld other_die_attach=%lld rejected_chain=%lld die_off=%lld dj2_better=%lld\n",
                   js.die_nets.load(), js.other_die_attach.load(), js.rejected_chain.load(), js.die_off.load(), js.dj2_better.load());
    }
    if (tree_pd_alpha_host() || tree_cd_host()) {
        const auto& ts = tree_timing_stats_host();
        if (tree_pd_alpha_host())
            printf("    [pd-alpha] nets=%lld changed=%lld length %lld->%lld (changed nets, gcells) kept=%lld missing=%lld invalid=%lld\n",
                   ts.pd_nets.load(), ts.pd_changed.load(), ts.pd_len_before.load(),
                   ts.pd_len_after.load(), ts.kept.load(), ts.missing.load(), ts.invalid.load());
        if (tree_cd_host())
            printf("    [cd-tree] nets=%lld changed=%lld (chat=C/2:%lld C:%lld) length %lld->%lld (changed nets, gcells) loss_ps=%.3f->%.3f (all changed) select=%d\n",
                   ts.cd_nets.load(), ts.cd_changed.load(), ts.cd_half.load(), ts.cd_full.load(),
                   ts.cd_len_before.load(), ts.cd_len_after.load(),
                   ts.loss_before_milli.load() * 1e-3, ts.loss_after_milli.load() * 1e-3,
                   tree_timing_select_host() ? 1 : 0);
    }
    if (::f3dgr::td::trunkTopology().enabled) {
        const auto& trunk = ::f3dgr::td::trunkTopology();
        printf("    [td-trunk] trees=%lld\n", trunk.built.load());
        for (size_t n = 0; n < trunk.flagged.size(); ++n)
            if (trunk.flagged[n]) {
                printf("    [td-trunk] net=%s sinks=%zu roots=%zu driver_slack_ps=%.1f\n",
                       db::nets[n].name.c_str(), db::nets[n].pins.size() - 1,
                       trunk.roots[n].size(),
                       f3dgr::timing::timingOwner().driverSlackPs(static_cast<int>(n)));
                const auto& r = trunk.refinement[n];
                if (trunk.rc_refine)
                    printf("    [td-trunk-rc] net=%s valid=%d candidates=%llu moves=%llu loss_ps=(%.6f,%.6f) wire_um=(%.3f,%.3f) max_stretch=(%.3f,%.3f)\n",
                           db::nets[n].name.c_str(), r.valid ? 1 : 0,
                           static_cast<unsigned long long>(r.candidates),
                           static_cast<unsigned long long>(r.moves),
                           r.loss_before, r.loss_after, r.wire_before_um,
                           r.wire_after_um, r.max_stretch_before, r.max_stretch_after);
            }
    }

    if(three_d_enabled) {
        // Seed HBT connections for the joint path/layer solve.
        (void)Lshape_route::run_initial_hbt_seed_cpu(
            nets2route_all);
        if(std::getenv("MYGR_STOP_AFTER_RSMT_PLAN") != nullptr) {
            printf("[%5.1f] MYGR_STOP_AFTER_RSMT_PLAN set: stop after CA-RSMT and HBT seed\n",
                   elapsed_time());
            fflush(stdout);
            std::exit(0);
        }
    }

    auto finalize_and_output_route_guides = []() {
        if(LOG) {
            printf("[%5.1f] Finalize route guide begin\n", elapsed_time());
            fflush(stdout);
        }
        vector<int> all_nets(routedb::NET_NUM);
        for(int i = 0; i < NET_NUM; i++) all_nets[i] = i;
        if(three_d_enabled) {
            graph::audit_three_d_route_state_alignment_cpu("final_output_guard");
            // Construction, Physical Pattern and Maze own all routing changes.
            // Finalization only verifies the route-slot state and serializes it.
            int final_output_issues = 0;
            vector<int> full_original_disconnected_db_nets;
            int full_original_issues =
                graph::validate_original_net_route_tree_final_output_cpu(
                    "final_output_original_full_guard",
                    &full_original_disconnected_db_nets,
                    nullptr);
            bool final_original_guard_proven =
                full_original_issues == 0 &&
                full_original_disconnected_db_nets.empty();
            final_output_issues += full_original_issues;
            final_output_issues +=
                graph::canonical_route_graph_validate_route_slot_output_connectivity_cpu(
                    "final_output_guard");
            final_output_issues += graph::canonical_route_graph_validate_final_output_cpu(
                "final_output_guard");
            final_output_issues +=
                graph::validate_original_net_contest_topology_final_output_cpu(
                    "final_output_contest_topology_guard");
            if(final_original_guard_proven) {
                if(LOG) {
                    printf("    [canonical-route-graph-original-guard] phase=final_output_guard skipped=1 proven_by_full_pin_guard=1\n");
                    fflush(stdout);
                }
            } else if(LOG) {
                printf("    [canonical-route-graph-original-guard] phase=final_output_guard fail_closed=1 disconnected=%d verify_only=1\n",
                       full_original_issues);
                fflush(stdout);
            }
            if(LOG)
                graph::report_paired_hbt_assignment_consistency(
                    "final_output_guard", true);
            if(final_output_issues > 0) {
                fprintf(stderr,
                        "[final-output-guard] canonical route graph failed with %d issue(s)\n",
                        final_output_issues);
                exit(2);
            }
        }
        if(LOG) {
            printf("[%5.1f] Finalize finish_nets begin\n", elapsed_time());
            fflush(stdout);
        }
        graph::finish_nets(all_nets);
        if(!g_guide_td_patches.empty()) {  // MYGR_GREPAIR only; guide-only cells, no demand
            long long patch_pairs = 0;
            for(const auto& patch : g_guide_td_patches) {
                auto& extra = db::nets[patch.first].extra_routes;
                extra.insert(extra.end(), patch.second.begin(), patch.second.end());
                patch_pairs += static_cast<long long>(patch.second.size() / 2);
            }
            printf("    [guide-patch-apply] nets=%zu edges=%lld\n", g_guide_td_patches.size(), patch_pairs);
            fflush(stdout);
        }
        if(LOG) {
            printf("[%5.1f] Finalize output_nets begin\n", elapsed_time());
            fflush(stdout);
        }
        graph::output_nets();
        if(out_segments_file != nullptr) fflush(out_segments_file);
        if(LOG) {
            printf("[%5.1f] Finalize route guide done\n", elapsed_time());
            fflush(stdout);
        }
    };

    // MYGR_LOOP_AUDIT=1: census of every net's physical route union by cycle
    // rank |E| - |V| + c at the stage boundaries; MYGR_LOOP_AUDIT_NETS=a,b
    // also prints every routed subnet of those db nets at each stage.
    auto loop_audit = [](const char* stage) {
        const char* env = std::getenv("MYGR_LOOP_AUDIT");
        if (env == nullptr || std::atoi(env) == 0) return;
        std::set<std::string> traced;
        if (const char* names = std::getenv("MYGR_LOOP_AUDIT_NETS")) {
            std::string list(names), name;
            for (char ch : list + ",") {
                if (ch != ',') { name.push_back(ch); continue; }
                if (!name.empty()) traced.insert(name);
                name.clear();
            }
        }
        using f3dgr::current_route_logical_tree::Failure;
        long long no_image = 0, trees = 0, cyclic = 0, disconnected = 0;
        long long disconnected_cyclic = 0, other = 0, rank_sum = 0;
        long long wire_all = 0, wire_cyclic = 0;
        std::vector<std::pair<std::size_t, int>> worst;
        for (int net = 0; net < NET_NUM; ++net) {
            const auto r =
                graph::physical_overflow_trunk_detail::auditRouteLoopNet(net);
            const int db_net = routedb::nets[net].original_net_id;
            const char* name =
                db_net >= 0 && db_net < static_cast<int>(db::nets.size())
                    ? db::nets[db_net].name.c_str() : "?";
            if (!r.image) {
                ++no_image;
            } else {
                wire_all += static_cast<long long>(r.wire_units);
                if (r.failure == Failure::None) ++trees;
                else if (r.failure == Failure::PhysicalConnectedCyclic) ++cyclic;
                else if (r.failure == Failure::PhysicalDisconnectedAcyclic) ++disconnected;
                else if (r.failure == Failure::PhysicalDisconnectedCyclic) ++disconnected_cyclic;
                else ++other;
                if (r.cycle_rank > 0) {
                    rank_sum += static_cast<long long>(r.cycle_rank);
                    wire_cyclic += static_cast<long long>(r.wire_units);
                    worst.emplace_back(r.cycle_rank, net);
                }
            }
            if (traced.count(name))
                printf("    [loop-audit-net] stage=%s net=%s subnet=%d image=%d failure=%d cycle_rank=%zu components=%zu wire_units=%zu via_units=%zu\n",
                       stage, name, net, r.image ? 1 : 0, static_cast<int>(r.failure),
                       r.cycle_rank, r.components, r.wire_units, r.via_units);
        }
        std::sort(worst.begin(), worst.end(), [](const auto& x, const auto& y) {
            return x.first != y.first ? x.first > y.first : x.second < y.second;
        });
        printf("[%5.1f] [loop-audit] stage=%s nets=%d no_image=%lld trees=%lld cyclic=%lld disconnected=%lld disconnected_cyclic=%lld other_failure=%lld cycle_rank_sum=%lld wire_units=%lld wire_units_in_cyclic_nets=%lld nets_with_cycle=%lld seed_cyclic=%llu seed_cycle_repairs=%llu hbt_skip=%llu grouped_load_cycles=%llu\n",
               elapsed_time(), stage, NET_NUM, no_image, trees, cyclic, disconnected,
               disconnected_cyclic, other, rank_sum, wire_all, wire_cyclic,
               cyclic + disconnected_cyclic,
               (unsigned long long)V2_SEED_CYCLIC.load(),
               (unsigned long long)V2_SEED_CYCLE_REPAIRS.load(),
               (unsigned long long)V2_SEED_CYCLE_HBT_SKIP.load(),
               (unsigned long long)f3dgr::grouped_route::load_cycle_nets.load());
        f3dgr::timing::timingOwner().auditRcTrees(stage, traced);
        for (std::size_t i = 0; i < worst.size() && i < 10; ++i) {
            const int db_net = routedb::nets[worst[i].second].original_net_id;
            printf("    [loop-audit-top] stage=%s rank=%zu net=%s subnet=%d\n", stage,
                   worst[i].first,
                   db_net >= 0 && db_net < static_cast<int>(db::nets.size())
                       ? db::nets[db_net].name.c_str() : "?",
                   worst[i].second);
        }
        fflush(stdout);
    };

    // Counters-only audit for stages before physical routes exist.
    auto loop_counters = [](const char* stage) {
        const char* env = std::getenv("MYGR_LOOP_AUDIT");
        if (env == nullptr || std::atoi(env) == 0) return;
        printf("[%5.1f] [loop-audit-counters] stage=%s seed_cyclic=%llu seed_cycle_repairs=%llu hbt_skip=%llu grouped_load_cycles=%llu\n",
               elapsed_time(), stage,
               (unsigned long long)V2_SEED_CYCLIC.load(),
               (unsigned long long)V2_SEED_CYCLE_REPAIRS.load(),
               (unsigned long long)V2_SEED_CYCLE_HBT_SKIP.load(),
               (unsigned long long)f3dgr::grouped_route::load_cycle_nets.load());
        fflush(stdout);
    };

    // v1 T3.3: timing price weights for Joint PALA (imported phase).
    // MYGR_TDLA_OFF=1 (ablation, default off): keep the whole block below (grouped routing needs its calibrated RC) but set
    // palaTiming().gamma = 0, so every PALA layer-assignment timing_cost term (abstract_route.hpp td_cfg.gamma * ...) is zero.
    const bool tdla_off = [] { const char* e = std::getenv("MYGR_TDLA_OFF"); return e != nullptr && std::atoi(e) != 0; }();
    if (tdla_off) { printf("[%5.1f] [tdla-off] MYGR_TDLA_OFF=1: PALA timing term gamma -> 0 after preparePala\n", elapsed_time()); fflush(stdout); }
    if (f3dgr::timing::timingOwner().configured()) {
        const char* td_pala = std::getenv("MYGR_TD_PALA");
        if (f3dgr::routing_objective::config().enabled ||
            (td_pala != nullptr && std::atoi(td_pala) != 0)) {
            const char* gamma = std::getenv("MYGR_TD_PALA_GAMMA");
            const char* wns = std::getenv("MYGR_TD_WNS_WEIGHT");
            if (const char* frac = std::getenv("MYGR_TD_PALA_TOP_FRAC"))
                f3dgr::timing::timingOwner().setPalaTopFraction(std::atof(frac));
            if (const char* fanout = std::getenv("MYGR_TD_PALA_MAX_FANOUT"))
                f3dgr::timing::timingOwner().setPalaMaxFanout(std::atoi(fanout));
            if (const char* trunk = std::getenv("MYGR_TD_TRUNK_FANOUT"))
                f3dgr::timing::timingOwner().setPalaTrunkFanout(std::atoi(trunk));
            const bool prepared = f3dgr::timing::timingOwner().preparePala(
                gamma ? std::atof(gamma) : 0.1, wns ? std::atof(wns) : 1.0);
            if (tdla_off && prepared) f3dgr::td::palaTiming().gamma = 0.0;
            // NOTE (t1 r7): MAX_PIN_SIZE=200000 (database.hpp:2617) so the high-pin split never fires: subnets.empty() (single-pin db nets, skipped at
            // database.hpp:2622, never routed) is the ONLY non-"single" case. "multi" below = unrouted, so multi_* count nets PALA never sees.
            // Every routed multi-pin net has subnets.size()==1 = "single", priced by abstract_route.hpp:10634. routed_active_W>0 added for that.
            // [pala-timing-scope] (log only): which db nets get a PALA timing price. abstract_route.hpp prices a routing net only when
            // db::nets[original].subnets.size()==1; subnets>1 is the MAX_PIN_SIZE high-pin split (database.hpp:2617,2623), not the HBT presplit.
            if (prepared && f3dgr::routing_flow::timing3d()) {
                const auto& pc = f3dgr::td::palaTiming();
                long long multi_zero = 0, multi_split = 0, multi_priced = 0, single = 0, multi = 0, multi_w = 0, multi_crit = 0, presplit_active = 0, routed_w = 0, routed_crit = 0;
                std::vector<double> wsum;
                for (std::size_t n = 0; n < db::nets.size() && n < pc.nets.size(); ++n) {
                    const bool one = db::nets[n].subnets.size() == 1;
                    (one ? single : multi)++;
                    if (db::nets[n].subnets.empty()) multi_zero++;
                    else if (!one) multi_split++;
                    double w = 0.0;
                    for (double v : pc.nets[n].sink_weight) w += v;
                    if (pc.nets[n].active && w > 0.0) wsum.push_back(w);
                    if (pc.nets[n].active && db::nets[n].input_is_presplit) presplit_active++;
                    if (!one && pc.nets[n].active && w > 0.0) multi_w++;
                    if (one && pc.nets[n].active && w > 0.0) routed_w++;
                    if (db::nets[n].subnets.size() > 1 && pc.nets[n].active && w > 0.0 && f3dgr::td::palaMultiTiming()) multi_priced++;
                }
                std::sort(wsum.rbegin(), wsum.rend());
                const double cut = wsum.empty() ? 0.0 : wsum[wsum.size() / 10];  // top 10% of W>0 nets by sum W
                for (std::size_t n = 0; n < db::nets.size() && n < pc.nets.size(); ++n) {
                    double w = 0.0;
                    for (double v : pc.nets[n].sink_weight) w += v;
                    if (db::nets[n].subnets.size() != 1 && pc.nets[n].active && w > 0.0 && w >= cut) multi_crit++;
                    if (db::nets[n].subnets.size() == 1 && pc.nets[n].active && w > 0.0 && w >= cut) routed_crit++;
                }
                printf("[%5.1f] [pala-timing-scope] nets=%zu single=%lld multi=%lld multi_with_W>0=%lld multi_critical_top10pct=%lld presplit_active_priced=%lld multi_zero_subnet=%lld multi_split=%lld multi_priced=%lld routed_active_W>0=%lld routed_crit_top10pct=%lld\n",
                       elapsed_time(), db::nets.size(), single, multi, multi_w, multi_crit, presplit_active, multi_zero, multi_split, multi_priced, routed_w, routed_crit);
                fflush(stdout);
            }
            // MYGR_TDLA_GAMMA=<x> (ablation, unset = unchanged): override the PALA timing_cost weight after preparePala (wins over MYGR_TDLA_OFF).
            if (prepared) {
                if (const char* tg = std::getenv("MYGR_TDLA_GAMMA")) {
                    f3dgr::td::palaTiming().gamma = std::atof(tg);
                    printf("[%5.1f] [tdla-gamma] gamma=%g\n", elapsed_time(), f3dgr::td::palaTiming().gamma); fflush(stdout);
                }
            }
            // Route-bound refresh before PALA pass 1 (top-K nets re-solved).
            const char* refresh = std::getenv("MYGR_TD_PALA_REFRESH");
            const int top_k = refresh ? std::atoi(refresh) :
                (f3dgr::routing_objective::config().enabled ? static_cast<int>(db::nets.size()) : 0);
            printf("[pala-refresh-cfg] top_k=%d prepared=%d objective=%d\n", top_k, (int)prepared, (int)f3dgr::routing_objective::config().enabled); fflush(stdout);
            if (prepared && top_k > 0)
                f3dgr::td::palaTiming().route_refresh = [top_k]() {
                    return f3dgr::timing::timingOwner().refreshPalaFromRoute(top_k);
                };
        }
    }
    if (GROUPED_ROUTING) {
        // Excursion pairs within the free HBT allowance, one pair kept for M2.
        f3dgr::grouped_route::excursion_budget_pairs =
            three_d_enabled && three_d_hbt_edge_legal != nullptr && ENABLE_3D_ABSTRACT_PATTERN_ROUTING
                ? std::max(0, (int)std::floor((f3dgr::routingHbtOfficialFreeThresholdUnits(
                                                   (double)three_d_hbt_total) - three_d_hbt_used_count) / 2.0) - 1)
                : 0;
        // E0.5 diagnostic: MYGR_EXCURSION_BUDGET_PAIRS=<n> overrides the formula
        // (0 = no sharing anchor; the M2 split keeps its own pair).
        if (const char* eb = std::getenv("MYGR_EXCURSION_BUDGET_PAIRS"); eb && *eb)
            f3dgr::grouped_route::excursion_budget_pairs = std::max(0, std::atoi(eb));
        // M6: no pair quota; offers are limited by free bonding sites and delta J.
        if (f3dgr::routing_flow::timing3d())
            f3dgr::grouped_route::excursion_budget_pairs = std::numeric_limits<int>::max() / 4;
        if (f3dgr::grouped_route::shareOnlyDJ() && f3dgr::grouped_route::excursion_budget_pairs > 0)
            f3dgr::grouped_route::excursion_budget_pairs = 1 << 28;
        if (f3dgr::pin3dNoSharing()) f3dgr::grouped_route::excursion_budget_pairs = 0;
        if (pin3d_problem) {
            // Only now is the initial-tree HBT occupancy final. Keep one
            // optional use per free portal, independent of mandatory bonds.
            if (!ENABLE_CONTEST_METAL_SHARING_CONTRACT || !three_d_hbt_edge_legal)
                throw std::logic_error("Pin3D sharing requires the two-HBT contract");
            const auto& br=pin3d_problem->three_d.bonding_resources.at(0);
            const int l=map_db_layer_to_route_layer(br.lower_access_layer);
            if (l<0 || l+1>=L || !isDieCrossingAdjacent(l,l+1) ||
                map_db_layer_to_route_layer(br.upper_access_layer)!=l+1)
                throw std::logic_error("Invalid Pin3D sharing boundary");
            const auto portals=f3dgr::embedded::pin3dPortals(*pin3d_problem);
            for(const auto& [xy,site] : portals) {
                const auto [x,y]=xy;
                if (!IDX_in_bounds(l,x,y) || !IDX_in_bounds(l+1,x,y))
                    throw std::logic_error("Invalid Pin3D portal");
                const int idx=IDX(l,x,y);
                three_d_hbt_edge_legal[idx]=1;
                three_d_hbt_edge_upper_x[idx]=x;
                three_d_hbt_edge_upper_y[idx]=y;
                three_d_hbt_edge_capacity[idx]=1.0f;
                three_d_hbt_edge_cost[idx]=std::max(0.0f,float(ROUTING_HBT_COST_SCALE)) *
                    std::max(1.0f, three_d_hbt_via_penalty+float(br.delay+0.001*(br.resistance+br.capacitance)));
            }
            ++f3dgr::hbt_site_topology_revision;
            three_d_hbt_edge_legal_count=int(portals.size());
            three_d_hbt_edge_capacity_total=portals.size();
            f3dgr::grouped_route::excursion_budget_pairs=int(portals.size()/2);
            std::printf("    [pin3d-portals] free_cells=%zu mandatory=%d contract=two_hbts\n",
                        portals.size(),three_d_hbt_fixed_count);
        }
        f3dgr::grouped_route::run(relocate_input_hbts_grouped, commit_grouped_mls_excursions);
        loop_counters("after_grouped");
        // M3 probe (report only): MYGR_HBT_PROBE=1.  Per cut net (input pins on
        // both dies) count the HBTs of the stage-one 3D tree (hybrid abstract
        // edges of kind 1; selected_hbt_edges when no hybrid tree is kept) and
        // compare with the lower bound 1: a tree whose pins are split over two
        // dies needs one die change when each die's pins form one cluster
        // (H3D III-B min-HBT).  Runs right after the grouped stage (terminals are published there).  Extra = count - 1.
        if (const char* hp = std::getenv("MYGR_HBT_PROBE"); hp && std::atoi(hp) != 0) {
            // Input nets are presplit per die (input_die >= 0, pins on one die);
            // a cut net is a group of db nets joined by input HBT bonds (measured:
            // pins-on-both-dies gave nets=0).  Count bonds + stage-one hybrid HBTs per group.
            const int N = (int)db::nets.size();
            std::vector<int> par(N);
            for (int i = 0; i < N; ++i) par[i] = i;
            std::function<int(int)> fp = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
            for (const auto& b : g_probe_bond_nets)
                if (b.first >= 0 && b.second >= 0 && b.first < N && b.second < N) par[fp(b.first)] = fp(b.second);
            std::vector<long long> hb(N, 0);
            std::vector<char> has(N, 0);
            for (const auto& b : g_probe_bond_nets)
                if (b.first >= 0 && b.first < N) { int r = fp(b.first); ++hb[r]; has[r] = 1; }
            for (int ni = 0; ni < NET_NUM; ++ni) {
                const auto& net = routedb::nets[ni];
                const int o = net.original_net_id;
                if (o < 0 || o >= N) continue;
                long long h = 0;
                for (const auto& e : net.hybrid_abstract_edges) if (e.kind == 1) ++h;
                if (net.hybrid_abstract_edges.empty()) h = (long long)net.selected_hbt_edges.size();
                hb[fp(o)] += h;
            }
            long long cut = 0, extra_nets = 0, extra_hbts = 0, ref_cut = 0;
            for (int i = 0; i < N; ++i) {
                if (db::nets[i].input_is_presplit) ++ref_cut;
                if (!has[i]) continue;
                ++cut;
                if (hb[i] > 1) { ++extra_nets; extra_hbts += hb[i] - 1; }
            }
            ref_cut /= 2;  // independent source: presplit input nets, two per cut net
            printf("    HBT_PROBE nets=%lld extra_nets=%lld extra_frac=%.5f extra_hbts=%lld ref_cut=%lld bonds=%zu\n",
                   cut, extra_nets, cut ? (double)extra_nets / cut : 0.0, extra_hbts, ref_cut, g_probe_bond_nets.size());
            fflush(stdout);
        }
        // Runtime plan R0.6: MYGR_STOP_AFTER=grouped ends the process after the
        // grouped stage (its [grouped-hash] is printed), for grouped-stage
        // exactness and timing tests; no outputs are written.
        if (const char* stop = std::getenv("MYGR_STOP_AFTER"); stop && std::string(stop) == "grouped") {
            printf("[%5.1f] [stop-after] stage=grouped\n", elapsed_time());
            fflush(stdout); fflush(stderr);
            std::_Exit(0);
        }
        MAZE_OVERFLOW_ONLY = true;
    }
    // Joint PALA constructs the complete physical routes, runs congestion
    // negotiation, and applies the extra Refinement candidates.
    const double layer_assignment_start_time = elapsed_time();
    if (la_pinvia_report()) build_la_pinvia_table(la_pinvia_on());
    const graph::InitialThreeDRouteBuildResultCpu initial_route_build =
        graph::run_layer_assignment_and_physical_materialization_cpu();
    // MYGR_LA_PINVIA prices physical LA only; later stages (Maze, RESID_OF) unchanged.
    f3dgr::routing_congestion_potential::pinViaPrice().enabled = false;
    const double layer_assignment_materialization_end_time = elapsed_time();
    loop_audit("after_layer_assignment");
    // Pin-access closure is part of the physical LA image.  Publish it before
    // the one canonical graph/demand rebuild so the checkpoint never has to
    // replay a pre-stub state and then replay the same all-net state again.
    graph::materialize_original_net_pin_access_stubs_cpu(
        nullptr, "canonical_route_graph_init");
    const double layer_assignment_pin_access_end_time = elapsed_time();
    loop_audit("after_pin_access");
    if (la_pinvia_report()) report_la_pinvia("after_la_pin_access");
    // The current basic route-slot builder may choose a legal 0->2 borrowed-die
    // scaffold for an ordinary single-die net.  Rebuild the assignment
    // and site inverse index once after all serial trial-local commits and before
    // the authoritative replay consumes the selected-HBT contract.  Rebuilding
    // it per net would add no correctness and would dominate Initial runtime.
    Lshape_route::rebuild_paired_hbt_assignment_table_for_lshape();
    const double layer_assignment_hbt_replay_end_time = elapsed_time();
    graph::build_3d_initial_checkpoint_state_cpu(
        initial_route_build, "initial_checkpoint_state_build");
    const double layer_assignment_state_build_end_time = elapsed_time();
    // HBT Seed Validation populated the Planning reservation ledger.  The
    // canonical 3D-CGR route image is now complete, so consume those seeds
    // into physical demand; all later HBT transactions read/write this ledger.
    graph::publish_hbt_physical_demand_cpu(
        "initial_checkpoint_hbt_publish");
    if(f3dgr::grouped_route::p1ClusterEnabled()) {
        int materialized=0,withdrawn=0;
        for(int id:f3dgr::grouped_route::p1_cluster_selected) {
            const auto& n=routedb::nets[id];
            const char* name=n.original_net_id>=0?db::nets[n.original_net_id].name.c_str():"?";
            if(n.selected_hbt_edges.empty()) {
                ++withdrawn;
                const auto reason=grouped_mls_publication_reason.find(id);
                printf("    [p1-cluster-physical] net=%s physical_materialized=0 reason=withdrawn detail=%s\n",
                    name,reason==grouped_mls_publication_reason.end()?"no_selected_hbt_at_checkpoint":reason->second.c_str());
                continue;
            }
            const auto route=graph::physical_route_pairs_from_slots_cpu(id);
            bool valid=n.selected_hbt_edges.size()==2 &&
                graph::physical_route_hbt_selection_matches_cpu(id,route,n.selected_hbt_edges);
            for(const auto& h:n.selected_hbt_edges) {
                const int index=IDX(h.lower_l,h.x,h.y);
                valid=valid && three_d_hbt_edge_legal[index] &&
                    three_d_hbt_edge_capacity[index]>0.0f &&
                    three_d_hbt_edge_demand[index]>.001f;
            }
            printf("    [p1-cluster-physical] net=%s selected_hbts=%zu physical_materialized=%d route_matches_selected=%d stage=initial_checkpoint\n",
                name,n.selected_hbt_edges.size(),int(valid),int(valid));
            if(!valid) throw std::logic_error("P1 cluster physical HBT publication mismatch");
            ++materialized;
        }
        printf("    [p1-cluster-physical-summary] plan_accepted=%zu materialized=%d withdrawn=%d\n",
            f3dgr::grouped_route::p1_cluster_selected.size(),materialized,withdrawn);
        fflush(stdout);
    }
    three_d_backend_hbt_reselection_active = true;
    CHECK_HOST_RUNTIME(hostSynchronize());
    const double layer_assignment_hbt_publish_end_time = elapsed_time();
    double ck_t = elapsed_time();   // [ckpt-split] lap timer (logging only)
    auto ck_lap = [&](const char* name) {
        const double t = elapsed_time();
        if (LOG) { printf("    [ckpt-split] %s=%.3f\n", name, t - ck_t); fflush(stdout); }
        ck_t = t;
    };
    if(LOG) {
        printf("[%5.1f] Physical routing owns HBT state: selected HBTs are seeds; legal paired-HBT sites may be moved or replaced\n",
               elapsed_time());
        fflush(stdout);
    }
    // MYGR_PIN_RESERVE_RESTORE=1: the pin-access reservation steered topology
    // and layer assignment away from pin-dense GCells; give the reserved
    // tracks back before Maze so it does not chase overflow that only the
    // reservation created.  The checkpoint below replays every ledger
    // against the restored capacity.
    if (!db::capacity_before_reserve.empty()) {
        std::vector<float> runtime_capacity((size_t)TOTAL_GRID_SIZE, 0.0f);
        hostSynchronize();
        hostCopy(runtime_capacity.data(), capacity,
                 sizeof(float) * (size_t)TOTAL_GRID_SIZE,
                 HOST_COPY_RUNTIME_TO_HOST);
        long long restored_edges = 0;
        double restored_tracks = 0.0;
        for (int l = 0; l < L; ++l)
            for (int x = 0; x < layer_X[l]; ++x)
                for (int y = 0; y < layer_Y[l]; ++y) {
                    const double before = db::capacity_before_reserve[l + 1][x][y];
                    const double now = db::capacity[l + 1][x][y];
                    if (!(before > now)) continue;
                    db::capacity[l + 1][x][y] = before;
                    runtime_capacity[IDX(l, x, y)] = static_cast<float>(before);
                    ++restored_edges;
                    restored_tracks += before - now;
                }
        hostCopy(capacity, runtime_capacity.data(),
                 sizeof(float) * (size_t)TOTAL_GRID_SIZE,
                 HOST_COPY_HOST_TO_RUNTIME);
        const auto [via_sites, via_capacity_total] =
            refresh_ordinary_via_capacity_from_tracks_cpu();
        hostSynchronize();
        printf("[%5.1f] Pin-access reservation restored before Maze: edges=%lld tracks=%.1f via_sites=%d via_soft_capacity=%.6g\n",
               elapsed_time(), restored_edges, restored_tracks,
               via_sites, via_capacity_total);
        fflush(stdout);
    }
    ck_lap("pin_reserve_restore");
    // Validate the complete PALA/Refinement routes, close pin access, and
    // independently replay every resource ledger before entering Maze.
    const graph::RoutingOverflowSummary initial_checkpoint_summary =
        close_3d_route_checkpoint_or_exit(
            "layer_assignment_checkpoint", "layer_assignment_checkpoint", false);
    ck_lap("close_checkpoint_total");
    // Resolve the physical schedule once before deciding which checkpoint
    // artifacts it needs. timing3d performs its Maze on groups before LA.
    int integrated_stage3_rounds = EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS;
    const bool resid_of_on = f3dgr::routing_flow::timing3d() && mygr_env_flag_enabled("MYGR_RESID_OF");
    if (P1_MAX_GCELL_PRIORITY_MODE)
        integrated_stage3_rounds =
            max(integrated_stage3_rounds, STAGE3_MAX_GCELL_RRR_ROUNDS);
    if (GROUPED_ROUTING) {
        const char* pc = std::getenv("MYGR_PLAN_C");
        integrated_stage3_rounds = f3dgr::routing_flow::timing3d() ||
            (pc != nullptr && std::atoi(pc) != 0) ? 0 : 1;
        // MYGR_RESID_OF=1 (timing3d, default off): residual-overflow repair after physical LA = physical Maze enabled (<=6 one-round calls below).
        if (resid_of_on) integrated_stage3_rounds = 1;
    }
    const char* guide_refine_env = std::getenv("MYGR_GUIDE_REFINE");
    const bool guide_refine_enabled = mygr_env_flag_enabled("MYGR_GUIDE_REFINE");
    f3dgr::routing_flow::PostRouteTimingPolicy post_route_timing;
    post_route_timing.mainline = three_d_enabled && GROUPED_ROUTING &&
        f3dgr::routing_flow::timing3d();
    post_route_timing.physical_maze_rounds = integrated_stage3_rounds;
    post_route_timing.guide_refinement = guide_refine_enabled;
    auto positive_probe = [](const char* name) {
        const char* value=std::getenv(name);return value && std::atoi(value)>0;
    };
    post_route_timing.diagnostics =
        f3dgr::timing::TimingOwner::postRouteDiagnosticsRequested() ||
        positive_probe("MYGR_TIMING_PROBE") || positive_probe("MYGR_TIMING_PERTURB") ||
        positive_probe("MYGR_PROBE_M2_LA") || mygr_env_flag_enabled("MYGR_PROBE_LAYERPLAN");
    const char* post_route_hook = std::getenv("F3DGR_POST_ROUTE_TCL");
    post_route_timing.external_hook = post_route_hook && *post_route_hook;
    // These optional post-LA route writers retain their historical reference
    // behavior. timing3d's independent HBT and M2 routines already return.
    post_route_timing.route_repair = mygr_env_flag_enabled("MYGR_LOOP_FIX") ||
        mygr_env_flag_enabled("MYGR_ROUTE_LOOP_BREAK");
    const bool defer_post_route_reference = post_route_timing.deferReference();
    bool post_route_bind_attempted=false, post_route_bind_succeeded=false;
    bool post_route_checkpoint_called=false, post_route_maze_guard_prepared=false;
    // Only this narrow mainline interval has no route/AP/capacity writer:
    // pin closure and capacity restoration are already complete; input-HBT
    // refinement returns immediately in timing3d; M2/loop/probe overrides
    // below conservatively retain the original snapshot and replay path.
    auto physical_checkpoint_stamp = []() {
        f3dgr::physical_checkpoint::Stamp state;
        const auto& graph_state = graph::canonical_route_graph_cpu;
        state.initialized = graph_state.initialized;
        state.full_rebuild_required = graph_state.full_rebuild_required;
        state.dirty_all = graph_state.dirty_all;
        state.dirty_nets = graph_state.dirty_nets.size();
        state.demand_authoritative = graph::three_d_physical_demand_authoritative;
        state.canonical_epoch = graph_state.epoch;
        state.hbt_topology_revision = f3dgr::hbt_site_topology_revision;
        state.net_count = NET_NUM; state.grid_size = TOTAL_GRID_SIZE; state.layers = L;
        if (NET_NUM >= 0 && std::size_t(NET_NUM) < pin_cnt_sum_cpu.size())
            state.route_slots = std::size_t(pin_cnt_sum_cpu[NET_NUM]) * ROUTE_PER_PIN;
        state.routes = reinterpret_cast<std::uintptr_t>(routes);
        state.demand = reinterpret_cast<std::uintptr_t>(routes_demand);
        state.capacity = reinterpret_cast<std::uintptr_t>(capacity);
        state.pin_counts = reinterpret_cast<std::uintptr_t>(pin_cnt_sum_cpu.data());
        return state;
    };
    f3dgr::physical_checkpoint::ReuseProof physical_checkpoint_reuse;
    auto& reuse_policy = physical_checkpoint_reuse.policy;
    reuse_policy.three_d = three_d_enabled;
    reuse_policy.timing3d = f3dgr::routing_flow::timing3d();
    reuse_policy.grouped = GROUPED_ROUTING;
    reuse_policy.physical_maze_rounds = integrated_stage3_rounds;
    reuse_policy.m2_before_maze = mygr_env_flag_enabled("MYGR_M2_BEFORE_MAZE");
    reuse_policy.loop_fix = mygr_env_flag_enabled("MYGR_LOOP_FIX");
    reuse_policy.reference_probe = mygr_env_flag_enabled("MYGR_TIMING_PROBE") ||
        mygr_env_flag_enabled("MYGR_TIMING_PERTURB") ||
        mygr_env_flag_enabled("MYGR_PROBE_M2_LA");
    // Explicit per-checkpoint dumps/probes must retain their original side
    // effects. No synthetic STA call or fresh timing measurement is reported.
    for (const char* name : {"MYGR_RC_DUMP_NETS", "MYGR_TD_DUMP_SLACK", "MYGR_TD_LIN_FROM"})
        reuse_policy.checkpoint_diagnostics = reuse_policy.checkpoint_diagnostics ||
            std::getenv(name) != nullptr;
    for (const char* name : {"MYGR_MODEL_I_GAP", "MYGR_MODEL_I_TNS", "MYGR_PROBE_CRIT", "MYGR_PROBE_TRAJ", "MYGR_STA_SEND_ALL"})
        reuse_policy.checkpoint_diagnostics = reuse_policy.checkpoint_diagnostics ||
            mygr_env_flag_enabled(name);
    reuse_policy.checkpoint_diagnostics = reuse_policy.checkpoint_diagnostics ||
        post_route_timing.diagnostics;
    physical_checkpoint_reuse.at_close = physical_checkpoint_stamp();
    const bool omit_pre_maze_snapshot = physical_checkpoint_reuse.mayOmitRepairSnapshot();
    bool reused_post_maze_demand = false, reused_post_maze_timing = false;

    // Pre-Maze route snapshot for the pin-connectivity repair before
    // finalize (MYGR_MAZE_PIN_REPAIR, default on).  A Maze replacement has
    // been seen to leave a pin unconnected (bp_be be_calculator/_01008_,
    // SLT + pin reserve 0.1), which the final output guard then rejects.
    const char* maze_pin_repair_env = std::getenv("MYGR_MAZE_PIN_REPAIR");
    std::vector<int> pre_maze_routes;
    std::vector<unsigned char> pre_maze_demand;
    if (!omit_pre_maze_snapshot && three_d_enabled && (maze_pin_repair_env == nullptr ||
                            std::atoi(maze_pin_repair_env) != 0)) {
        CHECK_HOST_RUNTIME(hostSynchronize());
        const std::size_t slots =
            static_cast<std::size_t>(pin_cnt_sum_cpu[NET_NUM]) * ROUTE_PER_PIN;
        pre_maze_routes.assign(routes, routes + slots);
        pre_maze_demand.assign(routes_demand, routes_demand + slots);
    }
    ck_lap("pre_maze_snapshot");
    // PALA used synthesized pin-access stubs. Maze must install its own
    // gate on the now closed physical route only when TD_MAZE is enabled.
    f3dgr::td::palaTiming().reference_prepare = {};
    f3dgr::td::palaTiming().reference_validate = {};
    f3dgr::td::palaTiming().reference_unmodelled = {};
    f3dgr::td::palaTiming().reference_finish = {};
    // MYGR_TD_REPORT=0 skips the route-bound reference STA runs that only
    // report timing (the trunk topology needs none of them); the Maze timing
    // guard still binds because it calibrates against that reference.
    const char* td_report_env = std::getenv("MYGR_TD_REPORT");
    const char* td_maze_env = std::getenv("MYGR_TD_MAZE");
    const bool td_reports = f3dgr::routing_objective::config().enabled || td_report_env == nullptr
                            || std::atoi(td_report_env) != 0
                            || (td_maze_env != nullptr && std::atoi(td_maze_env) != 0);
    probe_demand("layer_assignment");
    graph::report_probe_pr("la");
    probe_pins("layer_assignment");
    ck_lap("probes_demand_pr_pins");
    if(const char* audit=std::getenv("MYGR_CALIBRATION_AUDIT");audit && *audit) {
        const auto before=physical_checkpoint_stamp();
        const bool measured=f3dgr::timing::timingOwner().auditPhysicalCalibration(audit);
        const auto after=physical_checkpoint_stamp();
        if(before.canonical_epoch!=after.canonical_epoch || before.hbt_topology_revision!=after.hbt_topology_revision)
            throw std::runtime_error("calibration audit changed the physical route epoch");
        if(!measured)throw std::runtime_error("physical calibration audit failed");
        ck_lap("calibration_audit");
    }
    if (f3dgr::timing::timingOwner().configured() && !defer_post_route_reference &&
        (td_reports || post_route_timing.mainline)) {
        f3dgr::timing::timingOwner().reportPala("after_pala");
        ck_lap("reportPala");
        post_route_bind_attempted=true;
        const bool bound = f3dgr::timing::timingOwner().bind("layer_assignment_checkpoint");
        post_route_bind_succeeded=bound;
        physical_checkpoint_reuse.captureReference(bound, physical_checkpoint_stamp());
        ck_lap("bind_sta");
        f3dgr::timing::timingOwner().critRefresh("la");
        ck_lap("critRefresh");
        f3dgr::timing::timingOwner().reportModelITns("layer_assignment_checkpoint");
        ck_lap("reportModelITns");
        f3dgr::timing::timingOwner().probeTraj("pala_la_checkpoint", "layer_assignment_checkpoint",
            initial_checkpoint_summary.total_overflow, std::nan(""), (double)three_d_hbt_used_count);  // PT probe
        // MYGR_PROBE_LAYERPLAN=1 (report only; LATD layer-range planning, Eq. 5 idea): for the top-200 nets by summed sink weight, the
        // band (route-layer index thirds) minimising the lumped distributed-RC delay 0.5*r*c*L^2 of the net's current planar length L
        // (mean r, c of the band's layers from PalaTimingConfig) vs the band holding most of the net's PALA wire. Via/HBT delay ignored.
        if (const char* lp = std::getenv("MYGR_PROBE_LAYERPLAN"); lp && std::atoi(lp) != 0) {
            const auto& pc = f3dgr::td::palaTiming();
            const int NL = (int)pc.layer_r.size();
            std::vector<std::pair<double,int>> rank;
            for (int n = 0; n < (int)pc.nets.size() && n < (int)db::nets.size(); ++n) {
                if (!pc.nets[n].active) continue;
                double w = 0; for (double x : pc.nets[n].sink_weight) w += x;
                rank.push_back({w, n});
            }
            std::sort(rank.begin(), rank.end(), [](const auto& a, const auto& b){ return a.first > b.first; });
            if (rank.size() > 200) rank.resize(200);
            int mism = 0, cnt = 0; double gap = 0;
            for (const auto& [w, n] : rank) {
                std::vector<double> len(NL, 0.0);
                for (int sub : db::nets[n].subnets) {
                    const int* nr = routes + pin_cnt_sum_cpu[sub] * ROUTE_PER_PIN;
                    for (int j = 1; j + 1 < nr[0]; j += 2) {
                        if (nr[j] == nr[j + 1] || nr[j] < 0 || nr[j + 1] < 0) continue;
                        const auto g0 = IDX_decode(nr[j]), g1 = IDX_decode(nr[j + 1]);
                        if (g0.l != g1.l || g0.l < 0 || g0.l >= NL || g0.x >= (int)pc.x_um.size() || g1.x >= (int)pc.x_um.size()
                            || g0.y >= (int)pc.y_um.size() || g1.y >= (int)pc.y_um.size()) continue;
                        len[g0.l] += std::fabs(pc.x_um[g0.x] - pc.x_um[g1.x]) + std::fabs(pc.y_um[g0.y] - pc.y_um[g1.y]);
                    }
                }
                double L = 0; double bl[3] = {0, 0, 0}, br[3] = {0, 0, 0}, bc[3] = {0, 0, 0}; int bn[3] = {0, 0, 0};
                for (int l = 0; l < NL; ++l) {
                    const int b = std::min(2, l * 3 / NL);
                    L += len[l]; bl[b] += len[l];
                    if (pc.layer_r[l] > 0 && l < (int)pc.layer_c.size()) { br[b] += pc.layer_r[l]; bc[b] += pc.layer_c[l]; ++bn[b]; }
                }
                if (L <= 0) continue;
                double d[3]; int best = -1, asg = 0;
                for (int b = 0; b < 3; ++b) {
                    d[b] = bn[b] ? 0.5 * (br[b] / bn[b]) * (bc[b] / bn[b]) * L * L * f3dgr::timing::kPsPerOhmFf : 1e30;
                    if (best < 0 || d[b] < d[best]) best = b;
                    if (bl[b] > bl[asg]) asg = b;
                }
                ++cnt; if (best != asg) ++mism; gap += d[asg] - d[best];
            }
            printf("    [probe-layerplan] nets=%d mismatch_frac=%.4f mean_delay_gap_ps=%.4f\n", cnt, cnt ? (double)mism / cnt : 0.0, cnt ? gap / cnt : 0.0);
            fflush(stdout);
        }
        // Probe F2 (problem 2): MYGR_PROBE_M2_LA=N plans the M2 split of every
        // net with >= N pins on the pre-Maze tree (report only), to compare
        // with the split M2 finds after Maze (does the order matter?).
        if (const char* pl = std::getenv("MYGR_PROBE_M2_LA"); pl && std::atoi(pl) > 0) {
            const int min_pins = std::atoi(pl);
            for (int n = 0; n < (int)db::nets.size(); ++n) {
                if ((int)db::nets[n].pin_access_groups.size() < min_pins) continue;
                f3dgr::timing::TimingOwner::MlsSplitPlan plan;
                const bool ok = f3dgr::timing::timingOwner().mlsSplitPlan(n, plan);
                printf("    [probe-m2-la] net=%s ok=%d skip=%s cut=%d loss_ps=%.1f->%.1f worst_gap_ps=%.1f->%.1f trunk_um=%.1f candidates=%d\n",
                       db::nets[n].name.c_str(), ok, plan.skip ? plan.skip : "-", plan.cut, plan.loss_before_ps,
                       plan.loss_after_ps, plan.worst_gap_before_ps, plan.worst_gap_after_ps, plan.trunk_um, plan.candidates);
            }
            fflush(stdout);
        }
        ck_lap("probeTraj_layerplan_m2la_probes");
        if (const char* probe = std::getenv("MYGR_TIMING_PROBE"))
            f3dgr::timing::timingOwner().probe(std::atoi(probe));
        if (const char* perturb = std::getenv("MYGR_TIMING_PERTURB"))
            f3dgr::timing::timingOwner().perturbationCheck(std::atoi(perturb), 1);
        // v1 CP6: timing guard of Physical Maze (MYGR_TD_MAZE=1).
        if (const char* td_maze = std::getenv("MYGR_TD_MAZE");
            f3dgr::routing_objective::config().enabled ||
            (td_maze != nullptr && std::atoi(td_maze) != 0)) {
            const char* kappa = std::getenv("MYGR_TD_MAZE_KAPPA");
            const char* theta = std::getenv("MYGR_TD_MAZE_THETA");
            post_route_maze_guard_prepared=f3dgr::timing::timingOwner().prepareMazeGuard(
                kappa ? std::atof(kappa) : 100.0, theta ? std::atof(theta) : 1.0);
        }
    }
    ck_lap("timing_misc_prepareMazeGuard");
    if (LOG) report_excursion_vias();
    ck_lap("report_excursion_vias");
    const int ck_refine_moved = refine_input_hbt_positions("after_pala");
    ck_lap("refine_input_hbt_positions");
    if (ck_refine_moved > 0 && !pre_maze_routes.empty()) {
        const std::size_t size=std::size_t(pin_cnt_sum_cpu[NET_NUM])*ROUTE_PER_PIN;
        pre_maze_routes.assign(routes,routes+size);
        pre_maze_demand.assign(routes_demand,routes_demand+size);
    }
    // Plan check A (todo section 11): M2 before Maze, switch MYGR_M2_BEFORE_MAZE.
    if (const char* m2la = std::getenv("MYGR_M2_BEFORE_MAZE"); m2la && std::atoi(m2la) != 0 &&
        run_mls_timing_split(true) > 0 && !pre_maze_routes.empty()) {
        const std::size_t size=std::size_t(pin_cnt_sum_cpu[NET_NUM])*ROUTE_PER_PIN;
        pre_maze_routes.assign(routes,routes+size);
        pre_maze_demand.assign(routes_demand,routes_demand+size);
    }
    if (share_exact_gate("pre_maze") > 0 && !pre_maze_routes.empty()) {  // Q2-M2, MYGR_SHARE_EXACT_GATE
        const std::size_t size=std::size_t(pin_cnt_sum_cpu[NET_NUM])*ROUTE_PER_PIN;
        pre_maze_routes.assign(routes,routes+size);
        pre_maze_demand.assign(routes_demand,routes_demand+size);
    }
    ck_lap("m2_before_maze_and_snapshot");
    const double layer_assignment_checkpoint_end_time = elapsed_time();
    const double compact_handoff_tof =
        graph::physical_pattern_rich_handoff_compact_tof_cpu();
    const double initial_tof_scale = max(
        1.0, max(fabs(initial_checkpoint_summary.total_overflow),
                 fabs(compact_handoff_tof)));
    if(graph::physical_pattern_rich_handoff_pending_cpu() &&
       (!isfinite(compact_handoff_tof) ||
        fabs(initial_checkpoint_summary.total_overflow -
             compact_handoff_tof) > 1.0e-9 * initial_tof_scale)) {
        fprintf(stderr,
                "[routing-stage-boundary] fail_closed=1 stage=layer_assignment_checkpoint reason=authoritative_tof_mismatch handoff=%.17g authoritative=%.17g\n",
                compact_handoff_tof,
                initial_checkpoint_summary.total_overflow);
        exit(2);
    }
    if(LOG) {
        graph::report_grouped_physical_handoff_cpu();
        if (f3dgr::diagnostics::componentProfile() &&
            (f3dgr::pin_touch_index::enabled() || f3dgr::topology_node_index::enabled()))
            printf("    [pat-index] pin_touch_queries=%lld candidates=%lld pins_not_scanned=%lld pin_touch_sec=%.3f node_lookups=%lld\n",
                f3dgr::pin_touch_index::g_queries.load(), f3dgr::pin_touch_index::g_candidates.load(),
                f3dgr::pin_touch_index::g_avoided.load(), f3dgr::pin_touch_index::g_nanos.load() * 1e-9,
                f3dgr::pin_touch_index::g_lookups.load());
        printf("    [3d-layer-assignment-timing] materialization_sec=%.3f pin_access_sec=%.3f state_build_sec=%.3f hbt_replay_sec=%.3f hbt_publish_sec=%.3f checkpoint_closure_sec=%.3f checkpoint_sec=%.3f total_sec=%.3f completion=natural candidate_domain=complete\n",
               layer_assignment_materialization_end_time -
                   layer_assignment_start_time,
               layer_assignment_pin_access_end_time -
                   layer_assignment_materialization_end_time,
               layer_assignment_state_build_end_time -
                   layer_assignment_hbt_replay_end_time,
               layer_assignment_hbt_replay_end_time -
                   layer_assignment_pin_access_end_time,
               layer_assignment_hbt_publish_end_time -
                   layer_assignment_state_build_end_time,
               layer_assignment_checkpoint_end_time -
                   layer_assignment_hbt_publish_end_time,
               layer_assignment_checkpoint_end_time -
                   layer_assignment_materialization_end_time,
               layer_assignment_checkpoint_end_time -
                   layer_assignment_start_time);
        printf("    [routing-stage-boundary] completed=layer_assignment_checkpoint next=%s tof=%.12g canonical_graph=valid hbt_ledger=physical pin_access=closed contest_topology=valid authoritative_demand=1\n",
               integrated_stage3_rounds > 0
                   ? "physical_maze" : "final_cleanup",
               initial_checkpoint_summary.total_overflow);
        fflush(stdout);
    }

    // E0.5: MYGR_STOP_AFTER=la ends the process at the layer-assignment
    // checkpoint (PALA + materialization + pin access + checkpoint closure):
    // prints the score report and writes MYGR_DUMP_DEMAND, no outputs.
    if (const char* stop = std::getenv("MYGR_STOP_AFTER"); stop && std::string(stop) == "la") {
        graph::rebuild_authoritative_demand_from_current_routes();
        if (const char* dump_path = std::getenv("MYGR_DUMP_DEMAND")) dump_demand_file(dump_path);
        if (LOG) {
            graph::report_score();
            graph::report_internal_global_route_congestion_by_layer("after_layer_assignment");
        }
        printf("[%5.1f] [stop-after] stage=la\n", elapsed_time());
        fflush(stdout); fflush(stderr);
        std::_Exit(0);
    }
    graph::consume_physical_pattern_initial_handoff_cpu();
    loop_fix_routes("after_pattern_handoff");
    loop_audit("after_pattern_handoff");

    // Stage 4 Physical Maze runs after the physical checkpoint.  Testcase HBT
    // boundaries may be relocated together with both die-local access routes.
    // HBT_ESCAPE_BONUS stays off so movement is driven by congestion/resource
    // cost instead of blindly creating extra cross-die escapes.
    HBT_ESCAPE_BONUS_ENABLED = false;
    double stage3_start_time = elapsed_time();
    // Maze Routing 是 todolist 的 multilevel maze / negotiated RRR：
    // 用 CUGR/InstantGR 风格的 coarse-to-fine window、history cost 和批量候选
    // acceptance 去修局部热点；预算从 Maze Routing 开始单独计时，避免前面 RSMT /
    // pattern 的耗时挤掉 maze 时间。
    const bool stage3_quality_first_unbounded =
        P1_MAX_GCELL_PRIORITY_MODE && QUALITY_FIRST_DISABLE_STAGE3_BUDGET;
    double route_stage3_remaining =
        route_time_remaining_sec(hard_deadline_finalize_reserve_sec);
    const double stage3_time_budget_sec =
        route_deadline_enabled()
            ? max(0.0, route_stage3_remaining)
            : (stage3_quality_first_unbounded ? 0.0 : STAGE3_TIME_BUDGET_SEC);
    const double stage3_maze_budget_sec = stage3_time_budget_sec > 0.0
        ? max(0.0, stage3_time_budget_sec - 6.0) : 0.0;
    STAGE3_DEADLINE_SEC = stage3_maze_budget_sec > 0.0
        ? stage3_start_time + stage3_maze_budget_sec : 0.0;

    auto route_hard_deadline_stop = [&] (const char *phase,
                                         double guard_sec = 8.0) -> bool {
        if(route_deadline_reached(hard_deadline_finalize_reserve_sec +
                                  guard_sec)) {
            if(LOG) printf("[%5.1f] Route hard deadline reached before %s (remaining=%.2fs reserve=%.2fs)\n",
                           elapsed_time(), phase,
                           route_time_remaining_sec(),
                           hard_deadline_finalize_reserve_sec + guard_sec);
            return true;
        }
        return false;
    };
    auto stage3_budget_reached = [&] (const char *phase,
                                      double guard_sec = 8.0) -> bool {
        if(route_hard_deadline_stop(phase, guard_sec))
            return true;
        if(stage3_time_budget_sec <= 0.0) return false;
        double deadline = STAGE3_DEADLINE_SEC > 0.0
            ? STAGE3_DEADLINE_SEC
            : stage3_start_time + stage3_time_budget_sec;
        if(elapsed_time() + guard_sec < deadline) return false;
        if(LOG) printf("[%5.1f] Maze Routing time budget reached before %s (budget=%.1fs; checked at complete-round boundary)\n",
                       elapsed_time(), phase, stage3_time_budget_sec);
        return true;
    };
    auto update_negotiated_history = [] (bool demand_already_current = false) {
        if(!NEGOTIATED_CONGESTION_ENABLED || history_cost == nullptr) return;
        if(!demand_already_current) graph::rebuild_demand_for_current_3d_flow();
        hostLaunch1D(static_cast<size_t>(TOTAL_GRID_SIZE),
                           graph::update_negotiated_history_cost);
        CHECK_HOST_RUNTIME(hostSynchronize());
    };
    auto run_expanded_source_maze = [&] (const char *phase,
                                         int max_rounds,
                                         double guard_sec,
                                         bool ignore_budget = false,
                                         bool demand_current = false,
                                         int round_offset = 0) -> int {   // MYGR_RESID_OF: round index offset so repeated 1-round calls keep the radius schedule
        // expanded-source maze 是唯一的 Maze Routing 主路径：每一轮都同时带
        // max-gcell cost、shared-hotspot batch acceptance、paired-HBT transfer
        // 和 negotiated/history cost，不再分两套外层模式。
        const double round_start_guard_sec = guard_sec;
        routing_stop_state.beginStage();
        if(!ENABLE_3D_EXPANDED_SOURCE_MAZE_ROUTING) {
            routing_stop_state.termination_reason =
                f3dgr::RoutingTerminationReason::EmptyCandidates;
            printf("[%5.1f] Routing stop: stage=maze termination_reason=%s completed_rounds=0 shared_low_gain_streak=%d\n",
                   elapsed_time(),
                   f3dgr::routingTerminationReasonName(
                       routing_stop_state.termination_reason),
                   routing_stop_state.consecutive_low_gain_rounds);
            fflush(stdout);
            return 0;
        }
        if(route_hard_deadline_stop(phase, round_start_guard_sec) ||
           (!ignore_budget &&
            stage3_budget_reached(phase, round_start_guard_sec))) {
            routing_stop_state.termination_reason =
                f3dgr::RoutingTerminationReason::Deadline;
            printf("[%5.1f] Routing stop: stage=maze termination_reason=%s completed_rounds=0 shared_low_gain_streak=%d\n",
                   elapsed_time(),
                   f3dgr::routingTerminationReasonName(
                       routing_stop_state.termination_reason),
                   routing_stop_state.consecutive_low_gain_rounds);
            fflush(stdout);
            return 0;
        }
        int accepted_total = 0;
        int completed_maze_rounds = 0;
        const int bounded_round_cap = std::clamp(max_rounds, 1, 3);
        f3dgr::RoutingStopPolicy maze_stop_policy = routing_stop_policy;
        {
            // V2 targets zero total overflow and shares the low-gain stop rule.
            maze_stop_policy.enable_max_gcell_target_gate = false;
        }
        const double saved_stage3_deadline_global = STAGE3_DEADLINE_SEC;
        for(int round = 1; round <= bounded_round_cap; ++round) {
            // ── Per-round time budget ──
            // When multiple rounds are configured, give each round a fair
            // share of the remaining deadline so round 1 doesn't consume it
            // all.  Uses remaining_time / remaining_rounds, minimum 10s.
            if (saved_stage3_deadline_global > 0.0 &&
                bounded_round_cap > 1) {
                double remaining =
                    route_time_remaining_sec(
                        hard_deadline_finalize_reserve_sec +
                        round_start_guard_sec);
                int remaining_rounds = bounded_round_cap - round + 1;
                double fair_share = remaining / max(1, remaining_rounds);
                STAGE3_DEADLINE_SEC =
                    elapsed_time() + max(10.0, fair_share);
            }
            if(route_hard_deadline_stop("expanded-source maze round",
                                        round_start_guard_sec) ||
               (!ignore_budget &&
                stage3_budget_reached("expanded-source maze round",
                                      round_start_guard_sec))) {
                routing_stop_state.termination_reason =
                    f3dgr::RoutingTerminationReason::Deadline;
                break;
            }
            if (f3dgr::td::palaTiming().refresh_prices)
                f3dgr::td::palaTiming().refresh_prices();
            graph::RoutingOverflowSummary before = graph::summarize_routing_overflow();
            if (LOG && round == 1)
                graph::report_internal_global_route_congestion_by_layer(
                    "before_physical_maze");
            if (const char* pre_maze = std::getenv("MYGR_DUMP_DEMAND_PRE_MAZE"); pre_maze && round == 1)
                dump_demand_file(pre_maze);
            if (round == 1) probe_demand("pre_maze");
            apply_adaptive_cost_schedule(
                f3dgr::CandidateStage::Maze, round + round_offset, before);
            MazeRrrBudgetSnapshot maze_budget_snapshot =
                save_maze_rrr_budget();
            apply_total_overflow_maze_rrr_budget(round + round_offset, before);
            if(!f3dgr::routing_objective::config().enabled &&
               f3dgr::routingQualityTargetReached(
                    routing_quality_snapshot(before), maze_stop_policy)) {
                restore_maze_rrr_budget(maze_budget_snapshot);
                routing_stop_state.termination_reason =
                    f3dgr::RoutingTerminationReason::Policy;
                break;
            }
            int pruned = 0;
            if(LOG && round == 1) {
                printf("[%5.1f] Maze Routing uses transactional replacements verified before commit\n",
                       elapsed_time());
                fflush(stdout);
            }
            // Per-round search radius: round1=small, round2=medium, round3=large
            const int maze_radius_by_round[] = {0, 12, 24, 80};
            const int radius_index =
                min(max(0, round + round_offset), (int)(sizeof(maze_radius_by_round) /
                                         sizeof(maze_radius_by_round[0])) - 1);
            EXPANDED_SOURCE_MAZE_ACTIVE_RADIUS =
                maze_radius_by_round[radius_index];
            if(LOG) {
                printf("[%5.1f] %s round %d/%d radius=%d start_max=%.6g%% prune=%d\n",
                       elapsed_time(), phase, round, bounded_round_cap,
                       EXPANDED_SOURCE_MAZE_ACTIVE_RADIUS,
                       before.max_gcell_congestion_percent, pruned);
                fflush(stdout);
            }
            update_negotiated_history(demand_current);
            demand_current = true;
            // P2: publish the current RRR round for the time-spatial
            // via spread model (paper Eq.3).
            graph::stage3_maze_round_cpu().store(
                round + round_offset, std::memory_order_relaxed);
            // Maze owns cooperative cancellation internally.  Its absolute
            // batch-start gate stops admitting work at the deadline, then the
            // active batch joins and closes its transaction/leases before this
            // call returns.  Deferring the whole round would disable both the
            // callbacks and that gate.
            int round_accepted =
                graph::run_3d_expanded_source_maze_routing();
            restore_maze_rrr_budget(maze_budget_snapshot);
            if(round_accepted > 0) {
                if(LOG) {
                    printf("[%5.1f] Maze Routing round committed connected replacements; authoritative demand checkpoint follows\n",
                           elapsed_time());
                    fflush(stdout);
                }
            }
            // Maze closes each published transaction with authoritative replay.
            // The mutation flag invalidates that image when another edit occurs.
            graph::rebuild_demand_for_current_3d_flow();
            demand_current = true;
            graph::RoutingOverflowSummary after =
                graph::summarize_routing_overflow();
            if (LOG) {
                const std::string layer_phase =
                    "after_physical_maze_round_" + std::to_string(round);
                graph::report_internal_global_route_congestion_by_layer(
                    layer_phase.c_str());
            }
            loop_audit(("after_maze_round_" + std::to_string(round)).c_str());
            ++completed_maze_rounds;
            accepted_total += round_accepted;
            f3dgr::timing::timingOwner().critRefresh("maze");  // MYGR_CRIT_REFRESH=maze: STA on this round's route (default off)
            f3dgr::RoutingStopDecision maze_stop =
                f3dgr::advanceRoutingStopState(
                    routing_quality_snapshot(before),
                    routing_quality_snapshot(after),
                    round_accepted,
                    routing_stop_state,
                    maze_stop_policy);
            if (f3dgr::routing_objective::config().enabled) {
                // TOF is diagnostic under J: an accepted current-timing
                // transaction can improve J with unchanged TOF. The configured
                // rounds have different search radii, so exhausting one radius
                // also does not prove that the next one has no improvement.
                maze_stop.should_stop = false;
                maze_stop.target_reached = false;
                maze_stop.meaningful_progress = round_accepted > 0;
                if (round_accepted > 0)
                    routing_stop_state.consecutive_low_gain_rounds = 0;
                routing_stop_state.termination_reason =
                    f3dgr::RoutingTerminationReason::None;
            }
            if(LOG) {
                printf("[%5.1f] Maze deterministic stop: round=%d tof %.6g->%.6g max %.6g%%->%.6g%% over_target=(count %d->%d,excess %.6g->%.6g) progress=(tof=%d,max=%d,plateau=%d,activity=%d,zero_cap_safe=%d) target_reached=%d low_gain_streak=%d stop=%d\n",
                       elapsed_time(), round,
                       before.total_overflow, after.total_overflow,
                       before.max_gcell_congestion_percent,
                       after.max_gcell_congestion_percent,
                       before.p1_effective_over_target_gcell_count,
                       after.p1_effective_over_target_gcell_count,
                       before.p1_effective_over_target_excess_demand,
                       after.p1_effective_over_target_excess_demand,
                       maze_stop.overflow_progress ? 1 : 0,
                       maze_stop.max_gcell_progress ? 1 : 0,
                       maze_stop.plateau_progress ? 1 : 0,
                       maze_stop.candidate_activity ? 1 : 0,
                       maze_stop.zero_capacity_non_regression ? 1 : 0,
                       maze_stop.target_reached ? 1 : 0,
                       routing_stop_state.consecutive_low_gain_rounds,
                       maze_stop.should_stop ? 1 : 0);
            }
            // Per-round STAGE3_DEADLINE_SEC only gates Maze's internal
            // batch admission; the outer round loop must use the GLOBAL
            // ROUTE deadline to decide whether to start round 2/3.
            // Using maze_round_deadline_reached here would conflate the
            // two and break after round 1.
            if(route_hard_deadline_stop("expanded-source maze round end",
                                        round_start_guard_sec)) {
                routing_stop_state.termination_reason =
                    f3dgr::RoutingTerminationReason::Deadline;
                break;
            }
            if(maze_stop.should_stop)
                break;
        }
        if(routing_stop_state.termination_reason ==
               f3dgr::RoutingTerminationReason::None) {
            routing_stop_state.termination_reason =
                f3dgr::RoutingTerminationReason::SafetyCap;
        }
        printf("[%5.1f] Routing stop: stage=maze termination_reason=%s completed_rounds=%d shared_low_gain_streak=%d\n",
               elapsed_time(),
               f3dgr::routingTerminationReasonName(
                   routing_stop_state.termination_reason),
               completed_maze_rounds,
               routing_stop_state.consecutive_low_gain_rounds);
        fflush(stdout);
        return accepted_total;
    };

    if(stage3_quality_first_unbounded && LOG) {
        printf("[%5.1f] Maze Routing quality-first policy: local Maze budget disabled; route hard deadline still active=%d\n",
               elapsed_time(), route_deadline_enabled() ? 1 : 0);
    }
    if(LOG)
        printf("[%5.1f] Maze Routing: unified expanded-source routing\n",
               elapsed_time());
    double saved_deadline = STAGE3_DEADLINE_SEC;
    if(stage3_quality_first_unbounded && !route_deadline_enabled())
        STAGE3_DEADLINE_SEC = 0.0;
    if(resid_of_on && integrated_stage3_rounds > 0) {
        // Residual-overflow repair (paper Sec. E: <=6 rounds): each call rips the nets on overflowed edges (maze admission =
        // overflow contributors + timing competitors, unified cost J incl. the timing term, HBT legality via the transactional
        // replace) and reroutes them; stop as soon as the whole-grid TOF (summarize_routing_overflow capacity) does not decrease.
        constexpr int kResidRounds = 6;
        const double of_start = graph::summarize_routing_overflow().total_overflow;
        double of_cur = of_start; int done = 0; bool dc = false;
        for (int r = 1; r <= kResidRounds; ++r) {
            const double of_before = of_cur;
            const int accepted = run_expanded_source_maze("resid-of Maze", 1, 8.0, true, dc, r - 1);
            dc = true;
            of_cur = graph::summarize_routing_overflow().total_overflow;
            ++done;
            printf("[resid-of] round=%d nets_ripped=%d of_before=%.6g of_after=%.6g\n", r, accepted, of_before, of_cur);
            fflush(stdout);
            if (!(of_cur < of_before)) break;   // hard OF did not decrease
        }
        printf("[resid-of] done rounds=%d of_start=%.6g of_end=%.6g\n", done, of_start, of_cur);
        fflush(stdout);
    } else if(integrated_stage3_rounds > 0) {
        run_expanded_source_maze("integrated max-gcell Maze Routing",
                                 integrated_stage3_rounds,
                                 8.0,
                                 stage3_quality_first_unbounded,
                                 false);
    } else {
        routing_stop_state.beginStage();
        routing_stop_state.termination_reason =
            f3dgr::RoutingTerminationReason::Policy;
        if(LOG) {
f3dgr::timing::TimingOwner::critRefreshNotReached("maze", "physical_maze_disabled_configured_rounds_0");
                        printf("[%5.1f] Physical 3D Maze disabled: configured_rounds=0\n",
                   elapsed_time());
            printf("[%5.1f] Routing stop: stage=maze termination_reason=%s completed_rounds=0 shared_low_gain_streak=%d\n",
                   elapsed_time(),
                   f3dgr::routingTerminationReasonName(
                       routing_stop_state.termination_reason),
                   routing_stop_state.consecutive_low_gain_rounds);
            fflush(stdout);
        }
    }
    STAGE3_DEADLINE_SEC = saved_deadline;

    if(LOG) {
        printf("[%5.1f] Maze Routing complete; final output will validate without adding routing\n",
               elapsed_time());
        fflush(stdout);
    }

    stage3_maze_time = integrated_stage3_rounds > 0
        ? elapsed_time() - stage3_start_time : 0.0;
    if(!graph::three_d_physical_demand_authoritative)
        graph::rebuild_authoritative_demand_from_current_routes();
    if(!route_deadline_enabled())
        graph::audit_three_d_route_state_alignment_cpu("maze_rrr_complete");
    if(LOG) {
        printf("[%5.1f] Phase report: after full 3D Maze Routing flow\n",
               elapsed_time());
        graph::report_score();
        if(!route_deadline_enabled()) {
            graph::report_hybrid_abstract_status("maze_rrr_complete");
            graph::report_paired_hbt_assignment_consistency(
                "maze_rrr_complete", true);
        }
    }
    if(!route_deadline_enabled())
        graph::dump_phase_summary_csv("maze_rrr_complete");

    // Terminal leaf/access normalization was already committed inside each
    // private Layer Assignment transaction.  There is no post-Maze cleanup
    // pass or all-design rescan here. The unchanged closed LA image already
    // owns exactly this ledger; a changed epoch or dirty state forces replay.
    reused_post_maze_demand = physical_checkpoint_reuse.mayReuseDemand(
        physical_checkpoint_stamp());
    if (!reused_post_maze_demand)
        graph::rebuild_authoritative_demand_from_current_routes();
    if(const char *dump_path = std::getenv("MYGR_DUMP_DEMAND")) dump_demand_file(dump_path);
    probe_demand("after_maze");
    report_pin_softcap("after_maze");
    refine_input_hbt_positions("after_maze");
    if(LOG) {
        printf("[%5.1f] Phase report: after Physical Maze / before Finalize\n",
               elapsed_time());
        graph::report_score();
        graph::report_internal_global_route_congestion_by_layer(
            "after_physical_maze");
    }
    graph::dump_phase_summary_csv("after_physical_maze");
    graph::dump_gcell_overflow_distribution("after_physical_maze");

    if(std::getenv("MYGR_STOP_AFTER_STAGE3_NO_OUTPUT") != nullptr) {
        printf("[%5.1f] MYGR_STOP_AFTER_STAGE3_NO_OUTPUT set: stop before route guide finalize\n",
               elapsed_time());
        fflush(stdout);
        return;
    }

    if(std::getenv("MYGR_STOP_AFTER_STAGE3") != nullptr) {
        printf("[%5.1f] MYGR_STOP_AFTER_STAGE3 set (legacy name): finalize full 3D route guide after Maze Routing\n",
               elapsed_time());
        finalize_and_output_route_guides();
        fflush(stdout);
        return;
    }

    if (!defer_post_route_reference && f3dgr::timing::timingOwner().configured()
        && (post_route_timing.mainline || post_route_timing.diagnostics ||
            !(std::getenv("MYGR_TD_REPORT") != nullptr
              && std::atoi(std::getenv("MYGR_TD_REPORT")) == 0))) {
        f3dgr::timing::timingOwner().reportMaze("after_physical_maze");
        reused_post_maze_timing = physical_checkpoint_reuse.mayReuseReference(
            physical_checkpoint_stamp());
        if (!reused_post_maze_timing) {
            post_route_checkpoint_called=true;
            f3dgr::timing::timingOwner().checkpoint("after_physical_maze");
        }
        f3dgr::timing::timingOwner().reportModelITns("after_physical_maze");
        f3dgr::timing::timingOwner().probeTraj("physical_maze", "after_physical_maze",
            probe_traj_layer_of(), std::nan(""), (double)three_d_hbt_used_count);  // PT probe
        f3dgr::timing::timingOwner().reportPala("after_maze");
    }
    if (LOG) {
        const auto state = physical_checkpoint_stamp();
        printf("    [physical-checkpoint-reuse] eligible=%d physical_maze_rounds=%d snapshot_elided=%d demand_reused=%d timing_reused=%d first_bind_succeeded=%d checkpoint_diagnostics=%d closed_epoch=%lld current_epoch=%lld hbt_revision=%llu reference_source=%s final_validation=required\n",
               reuse_policy.noWriterWindow(), integrated_stage3_rounds,
               omit_pre_maze_snapshot, reused_post_maze_demand, reused_post_maze_timing,
               physical_checkpoint_reuse.reference_bound, reuse_policy.checkpoint_diagnostics,
               physical_checkpoint_reuse.at_close.canonical_epoch, state.canonical_epoch,
               static_cast<unsigned long long>(state.hbt_topology_revision),
               physical_checkpoint_reuse.reference_bound ? "layer_assignment_checkpoint" : "none");
        fflush(stdout);
    }
    printf("    [post-route-timing-policy] schema=1 mainline=%d physical_maze_rounds=%d guide_refine=%d diagnostics=%d external_hook=%d route_repair=%d required=%d deferred=%d bind_attempted=%d bind_succeeded=%d after_checkpoint_called=%d maze_guard_prepared=%d reference_state=%s quality_reference=fixed_backend initial_timing=retained physical_closure=retained\n",
        post_route_timing.mainline,post_route_timing.physical_maze_rounds,
        post_route_timing.guide_refinement,post_route_timing.diagnostics,
        post_route_timing.external_hook,post_route_timing.route_repair,
        !defer_post_route_reference,defer_post_route_reference,
        post_route_bind_attempted,post_route_bind_succeeded,post_route_checkpoint_called,
        post_route_maze_guard_prepared,defer_post_route_reference ? "deferred" :
            (post_route_bind_succeeded ? "bound" : (post_route_bind_attempted ? "failed" : "not_requested")));
    fflush(stdout);
    ::f3dgr::td::printLayerPlanMech("post_physical_maze");  // MECH counter of MYGR_LAYER_PLAN (no-op when off)
    if (::f3dgr::td::trunkTopology().enabled) {
        const auto& trunk = ::f3dgr::td::trunkTopology();
        printf("    [td-trunk] after_physical_maze trees=%lld trunk_domain_calls=%lld frozen_skips=%lld\n",
               trunk.built.load(), trunk.trunk_edges.load(), trunk.frozen_skips.load());
    }
    // Maze pin-connectivity repair: a single-die net whose route no longer
    // reaches every pin (or splits) after Maze gets its pre-Maze route back,
    // which passed the layer-assignment checkpoint; then every ledger is
    // replayed.  Only nets whose route slots changed are examined.
    if (!pre_maze_routes.empty()) {
        using f3dgr::current_route_logical_tree::Failure;
        CHECK_HOST_RUNTIME(hostSynchronize());
        long long changed = 0, broken = 0, repaired = 0;
        for (int net = 0; net < NET_NUM; ++net) {
            const std::size_t begin =
                static_cast<std::size_t>(pin_cnt_sum_cpu[net]) * ROUTE_PER_PIN;
            const std::size_t end =
                static_cast<std::size_t>(pin_cnt_sum_cpu[net + 1]) * ROUTE_PER_PIN;
            if (std::equal(pre_maze_routes.begin() + begin,
                           pre_maze_routes.begin() + end, routes + begin))
                continue;
            ++changed;
            const auto r =
                graph::physical_overflow_trunk_detail::auditRouteLoopNet(net);
            const bool pin_lost = r.image &&
                (r.failure == Failure::MissingAnchor ||
                 r.failure == Failure::PhysicalDisconnectedAcyclic ||
                 r.failure == Failure::PhysicalDisconnectedCyclic);
            if (!pin_lost) continue;
            ++broken;
            const int db_net = routedb::nets[net].original_net_id;
            const bool single_die = db_net >= 0 &&
                db_net < static_cast<int>(db::nets.size()) &&
                db::nets[db_net].subnets.size() == 1;
            printf("    [maze-pin-repair] net=%s subnet=%d failure=%d components=%zu single_die=%d\n",
                   db_net >= 0 && db_net < static_cast<int>(db::nets.size())
                       ? db::nets[db_net].name.c_str() : "?",
                   net, static_cast<int>(r.failure), r.components,
                   single_die ? 1 : 0);
            if (!single_die) continue;
            std::copy(pre_maze_routes.begin() + begin,
                      pre_maze_routes.begin() + end, routes + begin);
            std::copy(pre_maze_demand.begin() + begin,
                      pre_maze_demand.begin() + end, routes_demand + begin);
            graph::mark_three_d_route_state_dirty_db_net_cpu(db_net);
            ++repaired;
        }
        if (repaired > 0) {
            graph::mark_three_d_route_slots_mutated_cpu("maze_pin_repair");
            close_3d_route_checkpoint_or_exit("maze_pin_repair", "maze_pin_repair", false);
        }
        printf("[%5.1f] Maze pin-connectivity repair: changed_nets=%lld broken=%lld repaired=%lld\n",
               elapsed_time(), changed, broken, repaired);
        fflush(stdout);
    }
    // MYGR_ROUTE_LOOP_BREAK=1 (timing owner): a single-die net whose route
    // union has a loop keeps only its model-B RC tree (EXPERIMENTS E13): the
    // loop edge that costs the most delay and pin-less dangling wire are
    // deleted from the native route union. Guide rectangle processing and
    // detailed routing can still introduce branch connections; native
    // acyclicity does not guarantee preservation of the timing topology.
    // Deletions only, so native wirelength and resource usage can only fall.
    // Each rewritten net must audit as one loop-free component, else its
    // route is restored.
    if (const char* lb_env = std::getenv("MYGR_ROUTE_LOOP_BREAK");
        lb_env != nullptr && std::atoi(lb_env) != 0 &&
        f3dgr::timing::timingOwner().ensureTechnology()) {
        using f3dgr::current_route_logical_tree::Failure;
        CHECK_HOST_RUNTIME(hostSynchronize());
        const auto& owner = f3dgr::timing::timingOwner();
        long long cyclic = 0, rewritten = 0, no_tree = 0, no_room = 0;
        long long failed_audit = 0, loops = 0, pairs_before = 0, pairs_after = 0;
        std::vector<std::pair<int, int>> pairs;
        for (int net = 0; net < NET_NUM; ++net) {
            const int db_net = routedb::nets[net].original_net_id;
            if (db_net < 0 || db_net >= static_cast<int>(db::nets.size()) ||
                db::nets[db_net].subnets.size() != 1)
                continue;
            const auto before =
                graph::physical_overflow_trunk_detail::auditRouteLoopNet(net);
            if (!before.image || before.cycle_rank == 0) continue;
            ++cyclic;
            int broken = 0;
            if (!owner.loopFreeRoutePairs(db_net, pairs, broken)) { ++no_tree; continue; }
            const std::size_t begin =
                static_cast<std::size_t>(pin_cnt_sum_cpu[net]) * ROUTE_PER_PIN;
            const std::size_t end =
                static_cast<std::size_t>(pin_cnt_sum_cpu[net + 1]) * ROUTE_PER_PIN;
            if (1 + 2 * pairs.size() > end - begin) { ++no_room; continue; }
            const std::vector<int> old_routes(routes + begin, routes + end);
            const std::vector<unsigned char> old_demand(routes_demand + begin,
                                                        routes_demand + end);
            int* net_routes = routes + begin;
            unsigned char* net_demand = routes_demand + begin;
            const int old_pairs = (net_routes[0] - 1) / 2;
            int slot = 1;
            for (const auto& [p0, p1] : pairs) {
                net_routes[slot] = p0;
                net_routes[slot + 1] = p1;
                net_demand[slot] = net_demand[slot + 1] =
                    graph::route_pair_openroad_demand_factor_cpu(net, p0, p1, 1);
                slot += 2;
            }
            net_routes[0] = slot;
            const auto after =
                graph::physical_overflow_trunk_detail::auditRouteLoopNet(net);
            if (!after.image || after.cycle_rank != 0 || after.components != 1 ||
                after.failure != Failure::None) {
                std::copy(old_routes.begin(), old_routes.end(), routes + begin);
                std::copy(old_demand.begin(), old_demand.end(), routes_demand + begin);
                ++failed_audit;
                continue;
            }
            graph::mark_three_d_route_state_dirty_db_net_cpu(db_net);
            ++rewritten;
            loops += broken;
            pairs_before += old_pairs;
            pairs_after += static_cast<long long>(pairs.size());
        }
        if (rewritten > 0) {
            graph::mark_three_d_route_slots_mutated_cpu("route_loop_break");
            close_3d_route_checkpoint_or_exit("route_loop_break", "route_loop_break", false);
        }
        printf("[%5.1f] Route loop break: cyclic_single_die=%lld rewritten=%lld loops=%lld "
               "no_tree=%lld no_room=%lld failed_audit=%lld pairs=%lld->%lld\n",
               elapsed_time(), cyclic, rewritten, loops, no_tree, no_room,
               failed_audit, pairs_before, pairs_after);
        fflush(stdout);
    }
    // Recover timing intent lost when guide coverage supplies an unintended
    // connection. This changes real routes through the existing physical
    // transaction; guide serialization remains an image of those routes.
    // Optional late refinement. The mainline keeps this off while upstream
    // topology and route candidates carry the timing optimization.
    printf("    [guide-refine-config] enabled=%d source=%s\n", guide_refine_enabled,
        guide_refine_env != nullptr && guide_refine_env[0] != '\0' ? "environment" : "default");
    if (!(f3dgr::routing_objective::config().enabled && f3dgr::timing::timingOwner().configured() && guide_refine_enabled))
        f3dgr::timing::TimingOwner::critRefreshNotReached("guide", "guide_refine_not_run_needs_MYGR_GUIDE_REFINE_and_routing_objective");
    if (f3dgr::routing_objective::config().enabled &&
        f3dgr::timing::timingOwner().configured() && guide_refine_enabled) {
        namespace replay = f3dgr::replay;
        const double guide_started = elapsed_time();
        auto& owner = f3dgr::timing::timingOwner();
        owner.critRefresh("guide");  // MYGR_CRIT_REFRESH=guide: re-bind if the route moved since the checkpoint, re-run the adjoint, then the consumers below read it (default off)
        owner.refreshRoutingPrices();
        const auto& objective = f3dgr::routing_objective::config();
        const auto& weights = f3dgr::td::palaTiming().nets;
        std::vector<int> critical;
        for (int db_net = 0; db_net < static_cast<int>(db::nets.size()) &&
                             db_net < static_cast<int>(weights.size()); ++db_net)
            if (weights[db_net].active && db::nets[db_net].subnets.size() == 1 &&
                db::nets[db_net].pin_access_groups.size() >= 3)
                critical.push_back(db_net);
        // Larger endpoint adjoints first; this is service order only, not a
        // fixed top-K truncation of the active critical worklist.
        std::stable_sort(critical.begin(), critical.end(), [&](int a, int b) {
            const auto importance = [&](int n) {
                double total = weights[n].reff_wtot;
                for (double w : weights[n].sink_weight) total += w;
                return total;
            };
            return importance(a) > importance(b);
        });
        std::vector<float> guide_wire, guide_via, guide_hbt, guide_capacity(TOTAL_GRID_SIZE);
        if (!critical.empty() && graph::physical_overflow_trunk_detail::copyPhysicalResourceLedgers(
                guide_wire, guide_via, guide_hbt)) {
            CHECK_HOST_RUNTIME(hostCopy(guide_capacity.data(), capacity,
                sizeof(float) * static_cast<std::size_t>(TOTAL_GRID_SIZE), HOST_COPY_RUNTIME_TO_HOST));
            std::vector<float> guide_mixed = guide_wire;
            graph::RsmtPhysicalLayerDemandContextCpu ledger;
            ledger.initialize(&guide_mixed, &guide_capacity);
            if (!ledger.ready() || !graph::seed_current_original_via_layer_context_cpu(
                    guide_capacity, ledger))
                throw std::runtime_error("guide refinement could not seed the current physical ledger");
            graph::LaRouteTransactionCpu transaction(ledger);
            struct GuideBatchImage {
                int net;
                f3dgr::timing::RouteRcTree before, after;
            };
            std::vector<GuideBatchImage> batch_images;
            std::vector<graph::physical_overflow_trunk_detail::LayerContextSparseSnapshotCpu> batch_ledger_before;
            long long supported = 0, attempted = 0, rc_evaluated = 0, proposed = 0, committed = 0;
            long long joint_candidates = 0, joint_proposed = 0;
            double batch_physical = 0.0, batch_timing_ps = 0.0, batch_delta_j = 0.0;
            // Probe H (todo section 11, problem 3): where guide refine time goes
            // (setup before the net loop, per-net time, chooseGuideLayerRefinement).
            const char* probe_gref = std::getenv("MYGR_PROBE_GREF");
            const bool profile_gref = f3dgr::diagnostics::componentProfile() || (probe_gref && *probe_gref == '1');
            const double gref_loop_started = profile_gref ? elapsed_time() : 0.0;
            double gref_choose_sec = 0.0;
            std::vector<std::tuple<double, int, int>> gref_net_sec;  // sec, db net, pins
            struct GrefNetTimer {
                std::vector<std::tuple<double, int, int>>& out; int db_net; bool enabled;
                double t0 = enabled ? elapsed_time() : 0.0;
                ~GrefNetTimer() { if (enabled) out.emplace_back(elapsed_time() - t0, db_net,
                    (int)db::nets[db_net].pin_access_groups.size()); }
            };
            // R1.11 (runtime plan): the per-net guide input, shared by the parallel prefix stage and the
            // serial loop. Reads the owner timer state (unchanged until the final bind), db, and the net's
            // own route slots; the loop's commits write only the committed net's own slots.
            auto build_gref_input = [&](int db_net, replay::GuideRefinementInput& input) -> bool {
                const int net = db::nets[db_net].subnets.front();
                if (!owner.guideElectricalInput(db_net, input.technology, input.pins,
                        input.electrical.weights, input.electrical.driver_load_price,
                        &input.pin_search_order)) return false;
                input.electrical.pin_names.assign(input.pins.size(), "pin");
                input.timing_um_per_ps = objective.timing_um_per_ps;
                input.die_layers = std::max(1, static_cast<int>(input.technology.layers.size()) / 2);
                const auto old = graph::physical_route_pairs_from_slots_cpu(net);
                bool supported_geometry = true;
                for (const auto& p : old) {
                    const auto a = IDX_decode(p.p0), b = IDX_decode(p.p1);
                    if (p.hbt_pair || (a.l != b.l && (a.x != b.x || a.y != b.y))) {
                        supported_geometry = false; break;
                    }
                    input.segments.push_back({{a.l + 1, a.x, a.y}, {b.l + 1, b.x, b.y}});
                }
                if (!supported_geometry) return false;
                const auto& extra = db::nets[db_net].extra_routes;
                for (std::size_t i = 0; i + 1 < extra.size(); i += 2) {
                    const auto a = layer_index::decode_node(extra[i], X, Y);
                    const auto b = layer_index::decode_node(extra[i + 1], X, Y);
                    if ((a.z != b.z) + (a.x != b.x) + (a.y != b.y) > 1) {
                        supported_geometry = false; break;
                    }
                    replay::addGuideLine(input.fixed_edges, {a.z, a.x, a.y}, {b.z, b.x, b.y});
                }
                if (!supported_geometry) return false;
                return true;
            };
            // R1.11 (runtime plan): pure prefix of chooseGuideLayerRefinement for all critical nets in one
            // omp loop (MYGR_GREF_SERIAL=1 restores the old serial path). The prefix reads only its own
            // GuideRefinementInput, which depends on (a) owner state, frozen until the final bind, (b) db
            // net fields, frozen, (c) the net's own route slots (critical nets have one subnet; commit()
            // writes slots/selected_hbt of candidate.net_id only). Exactness is still enforced: the serial
            // loop rebuilds the input and uses the prefix only if an exact key matches, else recomputes.
            struct GrefPre {
                bool built = false;
                std::vector<replay::GuideGridSegment> segments; replay::GuideEdges fixed;
                std::vector<f3dgr::timing::RcPin> pins; std::vector<int> order; std::vector<double> weights;
                double price = 0.0; replay::GuideRefinementPrefix prefix;
            };
            std::vector<GrefPre> gref_pre;
            if (static const bool serial = [] { const char* e = std::getenv("MYGR_GREF_SERIAL"); return e && *e == '1'; }();
                !serial && critical.size() > 1) {
                gref_pre.resize(critical.size());
                const int gref_count = static_cast<int>(critical.size());
                #pragma omp parallel for schedule(dynamic, 1)
                for (int i = 0; i < gref_count; ++i) {
                    auto& g = gref_pre[i];
                    try {
                        replay::GuideRefinementInput in;
                        if (!build_gref_input(critical[i], in)) continue;
                        g.prefix = replay::guideRefinementPrefix(in);
                        g.segments = in.segments; g.fixed = in.fixed_edges; g.pins = in.pins;
                        g.order = in.pin_search_order; g.weights = in.electrical.weights;
                        g.price = in.electrical.driver_load_price; g.built = true;
                    } catch (...) { g.built = false; }  // serial path recomputes (and rethrows) in order
                }
            }
            std::size_t gref_k = 0;
            for (int db_net : critical) {
                GrefNetTimer gref_timer{gref_net_sec, db_net, profile_gref};
                const int net = db::nets[db_net].subnets.front();
                GrefPre* gref_hit = gref_pre.empty() ? nullptr : &gref_pre[gref_k];
                ++gref_k;
                replay::GuideRefinementInput input;
                if (!build_gref_input(db_net, input)) continue;
                if (gref_hit != nullptr && gref_hit->built) {  // exact key of everything the prefix reads
                    const auto& g = *gref_hit;
                    bool same = g.segments.size() == input.segments.size() && g.pins.size() == input.pins.size() &&
                        g.fixed == input.fixed_edges && g.order == input.pin_search_order &&
                        g.weights == input.electrical.weights && g.price == input.electrical.driver_load_price;
                    for (std::size_t i = 0; same && i < g.segments.size(); ++i)
                        same = g.segments[i].a == input.segments[i].a && g.segments[i].b == input.segments[i].b;
                    for (std::size_t i = 0; same && i < g.pins.size(); ++i)
                        same = g.pins[i].node.layer == input.pins[i].node.layer && g.pins[i].node.x == input.pins[i].node.x &&
                            g.pins[i].node.y == input.pins[i].node.y && g.pins[i].cap_ff == input.pins[i].cap_ff &&
                            g.pins[i].driver == input.pins[i].driver;
                    if (!same) gref_hit = nullptr;
                } else gref_hit = nullptr;
                auto physical_candidate = [&](const std::vector<replay::GuideGridSegment>& segments) {
                    graph::PhysicalRouteCandidateCpu c;
                    c.net_id = net; c.hbt_edges = routedb::nets[net].selected_hbt_edges;
                    std::set<std::pair<int, int>> unique;
                    for (const auto& segment : segments) {
                        const auto& a = segment.a; const auto& b = segment.b;
                        if (!IDX_in_bounds(a[0] - 1, a[1], a[2]) ||
                            !IDX_in_bounds(b[0] - 1, b[1], b[2])) { c.pairs.clear(); return c; }
                        const int p0 = IDX(a[0] - 1, a[1], a[2]);
                        const int p1 = IDX(b[0] - 1, b[1], b[2]);
                        const auto key = std::minmax(p0, p1);
                        if (p0 != p1 && unique.insert(key).second)
                            c.pairs.push_back({p0, p1, false, graph::MaterializedRouteRoleCpu::Ordinary, -1});
                    }
                    std::vector<graph::MaterializedRoutePairCpu> canonical;
                    unsigned long long duplicate = 0, wire_merges = 0, via_merges = 0;
                    graph::canonicalize_materialized_route_pairs_cpu(
                        c.pairs, canonical, duplicate, wire_merges, via_merges);
                    c.pairs = std::move(canonical);
                    return c;
                };
                f3dgr::canonical_net::CanonicalNetResourceImage before_image;
                if (!graph::build_canonical_current_original_net_resource_image_with_overrides_cpu(
                        db_net, {}, before_image)) continue;
                auto resource_delta = [&](const std::vector<replay::GuideGridSegment>& segments,
                                          f3dgr::canonical_net::CanonicalNetResourceImage* saved_after = nullptr) {
                    const auto candidate = physical_candidate(segments);
                    const auto legal = graph::evaluate_physical_route_candidate_cpu(candidate, ledger);
                    if (!legal.legal) return std::numeric_limits<double>::infinity();
                    std::vector<std::pair<int, int>> after_pairs;
                    for (const auto& p : candidate.pairs) after_pairs.emplace_back(p.p0, p.p1);
                    std::vector<unsigned char> after_factors;
                    graph::CanonicalSerializedNetResourcePatchCpu patch;
                    f3dgr::canonical_net::CanonicalNetResourceImage after_image;
                    if (!graph::build_canonical_route_pair_demand_factors_cpu(after_pairs, net, after_factors) ||
                        !graph::build_canonical_current_original_net_resource_image_with_overrides_cpu(
                            db_net, {{net, after_pairs, after_factors}}, after_image) ||
                        !graph::append_canonical_net_resource_replacement_deltas_cpu(before_image, after_image, patch) ||
                        !patch.hbt_deltas.empty()) return std::numeric_limits<double>::infinity();
                    std::vector<std::pair<int, double>> lower, upper;
                    if (!graph::build_canonical_ordinary_via_shadow_replacement_cpu(
                            before_image, after_image, guide_capacity, lower, upper))
                        return std::numeric_limits<double>::infinity();
                    const double phi = f3dgr::routing_objective::physicalResourceDeltaUm(
                        patch.wire_deltas, lower, upper,
                        [&](int idx) { return ledger.official_wire_edge_demand[idx] + ledger.ordinary_via_shadow_edge_demand[idx]; },
                        [&](int idx) { return double(guide_capacity[idx]); });
                    double vias = 0.0;
                    for (const auto& p : patch.ordinary_via_deltas) vias += p.second;
                    const double value = f3dgr::routing_objective::candidateCostUm(
                        patch.wirelength_delta_dbu, vias, phi, 0.0, 0.0);
                    if (saved_after != nullptr) *saved_after = std::move(after_image);
                    return value;
                };
                const double gref_choose_t0 = profile_gref ? elapsed_time() : 0.0;
                auto chosen = replay::chooseGuideLayerRefinement(input,
                    [&](const auto& segments) { return resource_delta(segments); },
                    [&](const auto& before, const auto& after) {
                        return owner.guideEndpointLossDeltaPs(db_net, before, after);
                    }, gref_hit != nullptr ? &gref_hit->prefix : nullptr);
                if (profile_gref) gref_choose_sec += elapsed_time() - gref_choose_t0;
                supported += chosen.supported; attempted += chosen.attempted; rc_evaluated += chosen.rc_evaluated;
                joint_candidates += chosen.joint_candidates;
                if (const char* pj = std::getenv("MYGR_PROBE_JOINT"); pj && *pj == '1')
                    for (const auto& line : chosen.joint_log)
                        printf("    [probe-joint] net=%s %s\n", db::nets[db_net].name.c_str(), line.c_str());
                if (chosen.best.segment_index < 0) continue;
                f3dgr::canonical_net::CanonicalNetResourceImage after_image;
                const double physical = resource_delta(chosen.best.segments, &after_image);
                const double delta_j = physical + objective.timing_um_per_ps * chosen.best.timing_delta_ps;
                f3dgr::grouped_route::djAvailNote(3, chosen.best.timing_delta_ps != 0.0);  // C2
                if (!std::isfinite(delta_j) || delta_j >= -1e-9) continue;
                auto touched_image = before_image;
                if (!touched_image.mergeMaxFrom(after_image)) continue;
                graph::physical_overflow_trunk_detail::LayerContextSparseSnapshotCpu context_before;
                if (!context_before.capture(touched_image, ledger)) continue;
                const auto checkpoint = transaction.size();
                if (!transaction.commit(physical_candidate(chosen.best.segments))) {
                    if (!context_before.restore(ledger)) throw std::runtime_error("guide ledger restore failed");
                    continue;
                }
                // The slot transaction's legacy ledger is pair-based. Restore
                // just its touched resources, then apply the exact original-
                // net union replacement, including retained fixed access.
                if (!context_before.restore(ledger) ||
                    !graph::physical_overflow_trunk_detail::applyCanonicalReplacementToLayerContext(
                        before_image, after_image, ledger)) {
                    transaction.rollback_to(checkpoint);
                    if (!context_before.restore(ledger)) throw std::runtime_error("guide canonical ledger rollback failed");
                    continue;
                }
                const auto audit = graph::physical_overflow_trunk_detail::auditRouteLoopNet(net);
                if (!audit.image || audit.components != 1 || audit.cycle_rank != 0 ||
                    audit.failure != f3dgr::current_route_logical_tree::Failure::None) {
                    transaction.rollback_to(checkpoint);
                    if (!context_before.restore(ledger)) throw std::runtime_error("guide pin-connectivity ledger rollback failed");
                    continue;
                }
                batch_images.push_back({db_net, std::move(chosen.preprocessed_tree.rc),
                    std::move(chosen.best.preprocessed_tree.rc)});
                batch_ledger_before.push_back(std::move(context_before));
                ++proposed;
                joint_proposed += chosen.best_joint;
                if (LOG && chosen.best_joint)
                    printf("    [guide-refine-joint-proposal] net=%s removed=%d extra=%d timing_delta_ps=%.6g physical_um=%.6g\n",
                           db::nets[db_net].name.c_str(), chosen.best.removed_connections,
                           chosen.best.remaining_extra_connections, chosen.best.timing_delta_ps, physical);
                if (LOG) printf("    [guide-refine-proposal] net=%s segment=%d span_grid=(metal%d,%d,%d)-(metal%d,%d,%d) target_metal=%d track_offset=%d extra=%d->%d local_endpoint_delta_ps=%.6g physical_delta_um=%.6g local_delta_j_um=%.6g\n",
                    db::nets[db_net].name.c_str(), chosen.best.segment_index, chosen.best.source_span.a[0] + 1,
                    chosen.best.source_span.a[1], chosen.best.source_span.a[2],
                    chosen.best.source_span.b[0] + 1, chosen.best.source_span.b[1], chosen.best.source_span.b[2],
                    chosen.best.target_layer + 1, chosen.best.track_shift,
                    chosen.extra_connections, chosen.best.remaining_extra_connections,
                    chosen.best.timing_delta_ps, physical, delta_j);
            }
            if (profile_gref) {
                const double loop_sec = elapsed_time() - gref_loop_started;
                std::sort(gref_net_sec.rbegin(), gref_net_sec.rend());
                double top10 = 0.0;
                for (std::size_t i = 0; i < gref_net_sec.size() && i < 10; ++i) top10 += std::get<0>(gref_net_sec[i]);
                printf("    [probe-gref] setup_sec=%.3f loop_sec=%.3f choose_sec=%.3f nets=%zu top10_sec=%.3f\n",
                       gref_loop_started - guide_started, loop_sec, gref_choose_sec, gref_net_sec.size(), top10);
                for (std::size_t i = 0; i < gref_net_sec.size() && i < 10; ++i)
                    printf("    [probe-gref] net=%s pins=%d sec=%.4f\n", db::nets[std::get<1>(gref_net_sec[i])].name.c_str(),
                           std::get<2>(gref_net_sec[i]), std::get<0>(gref_net_sec[i]));
                fflush(stdout);
            }
            if (proposed > 0) {
                std::vector<f3dgr::timing::GuideRcReplacement> changes;
                changes.reserve(batch_images.size());
                for (const auto& image : batch_images)
                    changes.push_back({image.net, &image.before, &image.after});
                batch_physical = transaction.nonTimingDeltaUm();
                batch_timing_ps = owner.guideEndpointLossDeltaPs(changes);
                batch_delta_j = batch_physical + objective.timing_um_per_ps * batch_timing_ps;
                const bool accepted = std::isfinite(batch_delta_j) && batch_delta_j < -1e-9;
                if (accepted) {
                    transaction.clear_journal();
                    committed = proposed;
                } else {
                    transaction.rollback();
                    for (auto it=batch_ledger_before.rbegin();it!=batch_ledger_before.rend();++it)
                        if (!it->restore(ledger)) throw std::runtime_error("guide batch canonical ledger rollback failed");
                }
                printf("    [guide-refine-batch] proposed=%lld committed=%lld accept=%d non_timing_delta_um=%.9g timing_delta_ps=%.9g delta_j_um=%.9g\n",
                    proposed, committed, accepted, batch_physical, batch_timing_ps, batch_delta_j);
                const char* phase = accepted ? "guide_timing_refinement" : "guide_timing_refinement_rollback";
                graph::mark_three_d_route_slots_mutated_cpu(phase);
                close_3d_route_checkpoint_or_exit(phase, phase, false);
                if (accepted) owner.bind("guide_timing_refinement");
            }
            printf("    [guide-refine-joint] candidates=%lld proposed=%lld\n", joint_candidates, joint_proposed);
            printf("    [guide-refine] active=%zu supported=%lld tried=%lld rc_evaluated=%lld proposed=%lld committed=%lld batch_timing_delta_ps=%.6g batch_delta_j_um=%.6g sec=%.3f\n",
                critical.size(), supported, attempted, rc_evaluated, proposed, committed,
                batch_timing_ps, batch_delta_j, elapsed_time() - guide_started);
            fflush(stdout);
        }
    }
    f3dgr::timing::timingOwner().probeTraj("guide_refine", nullptr, probe_traj_layer_of(), std::nan(""),
                                           (double)three_d_hbt_used_count);  // PT probe (timer = last bind)
    share_exact_gate("post_guide");  // Q2-M2: sharing committed during Maze / guide refinement
    loop_fix_routes("before_mls_split");
    loop_audit("before_mls_split");
    f3dgr::timing::timingOwner().probePath("before_mls_split");
    run_mls_timing_split();
    loop_audit("after_mls_split");
    f3dgr::timing::timingOwner().probePath("after_mls_split");
    loop_audit("before_finalize");
    if (la_pinvia_report()) report_la_pinvia("before_finalize");
    f3dgr::timing::timingOwner().probePath("before_finalize");
    f3dgr::timing::timingOwner().probeTraj("final", "final", probe_traj_layer_of(), std::nan(""),
                                           (double)three_d_hbt_used_count);  // PT probe
    // Pin3D consumes the final *physical* RC even without guide refinement.
    // The default timing3d path defers this and leaves an earlier proxy in STA.
    if (f3dgr::pin3dMode()) {
        auto& owner = f3dgr::timing::timingOwner();
        if (!owner.bindPin3dFinal())
            throw std::runtime_error("Incomplete physical route RC for Pin3D");
    }
    // Guide-stage consumers need the bound owner, but the timing3d mainline defers the post-route reference
    // ([post-route-timing-policy] deferred=1 bind_attempted=0). Bind here on the final route: nothing below writes routes
    // before finalize_and_output_route_guides (patches are guide-only extra_routes). Default off: only getenv reads run.
    if (mygr_env_flag_enabled("MYGR_GREPAIR") || mygr_env_flag_enabled("MYGR_GREPAIR_KEEP") || mygr_env_flag_enabled("MYGR_TA1D") || mygr_env_flag_enabled("MYGR_TA_CF2") ||
        mygr_env_flag_enabled("MYGR_TA_CF2_R2") || mygr_env_flag_enabled("MYGR_TA_PANEL") || mygr_env_flag_enabled("MYGR_TA_CF3")) {  // MYGR_TA_CF2 prices like TA1D
        auto& owner = f3dgr::timing::timingOwner();
        const double bind_t0 = elapsed_time();
        const int was_bound = owner.bound() ? 1 : 0;
        f3dgr::physical_checkpoint::GuideReusePolicy guide_reuse;
        guide_reuse.enabled = mygr_env_flag_enabled("MYGR_GUIDE_REFERENCE_REUSE");
        guide_reuse.post_maze_reference_reused = reused_post_maze_timing;
        guide_reuse.pin_repair_pending = !pre_maze_routes.empty();
        guide_reuse.route_loop_break = mygr_env_flag_enabled("MYGR_ROUTE_LOOP_BREAK");
        guide_reuse.guide_refinement = guide_refine_enabled;
        guide_reuse.share_gate = f3dgr::share_gate::enabled();
        const bool reuse_reference = guide_reuse.mayReuse(
            physical_checkpoint_reuse, physical_checkpoint_stamp());
        const bool ok = owner.bindForGuideStages("guide_stage_final", reuse_reference);
        printf("    [guide-stage-bind] configured=%d was_bound=%d bind_ok=%d bound=%d elec_ok=%d rc_priced=%d epoch=%lld sec=%.3f\n",
            owner.configured() ? 1 : 0, was_bound, ok ? 1 : 0, owner.bound() ? 1 : 0, owner.electricalOkNets(),
            owner.rcPricedNets(), static_cast<long long>(graph::canonical_route_graph_cpu.epoch), elapsed_time() - bind_t0);
        fflush(stdout);
    }
    // MYGR_GREPAIR=1 (10-29, default off; notes/gap_guide_repair_1029.md; user action 1 "guide repair on critical paths,
    // toward guides DRT accepts"). Targets = nets in MYGR_DOMINANT_NETS + the MYGR_GREPAIR_TOPN worst refreshed driver
    // slacks (< 0; STA_AFTER_L snapshot when it ran, else imported). Unlike MYGR_GUIDE_TD (single-die only, so it never
    // reached net1194), each die of a multi-die net is checked on its own: that die's route lines, its pins, and the HBT
    // landing GCells as fixed pseudo-pins go through the DRT GuideProcessor mirror (preparedGuideCells ->
    // retainedGuideTree, the S1 guide_eq_tree check). A die whose mirror is disconnected ("real bridge/patch required",
    // i.e. a guide DRT does not accept as is) gets pin-region patches (same (P) shape as GUIDE_TD) until the mirror
    // connects; patches are guide-only (g_guide_td_patches -> extra_routes, no demand). HBT sites are never moved and a
    // connected die is never changed. Off: one getenv, nothing else runs.
    if (mygr_env_flag_enabled("MYGR_GREPAIR")) {
        namespace replay = f3dgr::replay;
        auto& owner = f3dgr::timing::timingOwner();
        const char* topn_env = std::getenv("MYGR_GREPAIR_TOPN");
        const int topn = topn_env != nullptr && *topn_env ? std::max(0, std::atoi(topn_env)) : 5;   // user spec top 5 (as S1)
        const char* maxc_env = std::getenv("MYGR_GREPAIR_MAXC");
        const int maxc = maxc_env != nullptr && *maxc_env ? std::max(1, std::atoi(maxc_env)) : 16;  // [H] as GUIDE_TD MAXC
        // GREPAIR r2 (notes/gap_guide_repair_1029.md "r2"): the mirror is blind to what DRT really rejects -> read the DRT markers of an
        // earlier DRT (MYGR_GREPAIR_DRT = 5_route_drc.rpt: "srcs: net:A net:B" + "bbox = (x0, y0) - (x1, y1) on Layer metalN", um) and,
        // for target nets with markers, ADD guide cells over each marker bbox +-K GCells on that layer (never removes). Off: one getenv.
        const bool r2 = mygr_env_flag_enabled("MYGR_GREPAIR_R2");
        const char* r2k_env = std::getenv("MYGR_GREPAIR_R2_K");
        const int r2k = r2k_env != nullptr && *r2k_env ? std::max(0, std::atoi(r2k_env)) : 1;   // [H] user brief default 1
        struct DrtMarker { std::string layer; double x0, y0, x1, y1; };
        std::map<std::string, std::vector<DrtMarker>> drt_by_net;
        long long r2_markers_read = 0;
        bool r2_file_ok = false;
        if (r2) {
            const char* fp = std::getenv("MYGR_GREPAIR_DRT");
            std::ifstream in(fp != nullptr ? fp : "");
            r2_file_ok = static_cast<bool>(in);
            std::string line; std::vector<std::string> srcs;
            auto unesc = [](const std::string& t) { std::string o; for (char ch : t) if (ch != '\\') o += ch; return o; };
            while (r2_file_ok && std::getline(in, line)) {
                const auto sp = line.find("srcs:");
                if (sp != std::string::npos) {
                    srcs.clear(); std::size_t q = sp;
                    while ((q = line.find("net:", q)) != std::string::npos) {
                        q += 4; std::size_t e = q; while (e < line.size() && line[e] != ' ' && line[e] != '\t') ++e;
                        srcs.push_back(unesc(line.substr(q, e - q))); q = e;
                    }
                    continue;
                }
                const auto bp = line.find("bbox = (");
                if (bp == std::string::npos || srcs.empty()) continue;
                DrtMarker m{}; char lay[64] = {0};
                if (std::sscanf(line.c_str() + bp, "bbox = (%lf, %lf) - (%lf, %lf) on Layer %63s", &m.x0, &m.y0, &m.x1, &m.y1, lay) != 5) continue;
                m.layer = lay; ++r2_markers_read;
                for (const auto& n : srcs) drt_by_net[n].push_back(m);
            }
        }
        std::vector<std::string> dom;
        if (const char* d = std::getenv("MYGR_DOMINANT_NETS"); d != nullptr) {
            std::string s(d), t;
            for (char ch : s + ",") { if (ch == ',') { if (!t.empty()) dom.push_back(t); t.clear(); } else if (ch != ' ') t += ch; }
        }
        auto is_dom = [&](int db_net) {
            const std::string& nm = db::nets[db_net].name;
            for (const auto& tok : dom)
                if (nm == tok || (nm.size() > tok.size() && nm.compare(nm.size() - tok.size(), tok.size(), tok) == 0 &&
                                  (nm[nm.size() - tok.size() - 1] == '.' || nm[nm.size() - tok.size() - 1] == '/'))) return true;
            return false;
        };
        std::vector<std::pair<double, int>> by_slack;
        std::vector<int> targets;
        for (int n = 0; n < static_cast<int>(db::nets.size()); ++n) {
            if (is_dom(n)) { targets.push_back(n); continue; }
            const double sl = owner.refreshedDriverSlackPs(n);
            if (std::isfinite(sl) && sl < 0.0) by_slack.push_back({sl, n});
        }
        std::stable_sort(by_slack.begin(), by_slack.end());
        for (int k = 0; k < static_cast<int>(by_slack.size()) && k < topn; ++k) targets.push_back(by_slack[k].second);
        long long gr_nets = 0, gr_repaired = 0, gr_dom = 0, gr_mirror_ok = 0, gr_skipped = 0, gr_patches = 0;
        long long dies_checked = 0, dies_eq = 0, dies_fixed = 0, dies_unfixed = 0, dies_few_pins = 0;
        long long gr_widened = 0;
        for (int db_net : targets) {
            f3dgr::timing::RcTechnology tech; std::vector<f3dgr::timing::RcPin> pins; std::vector<double> w; double dlp = 0.0;
            if (!owner.guideElectricalInput(db_net, tech, pins, w, dlp) || pins.size() < 2) { ++gr_skipped; continue; }
            const int L_tech = static_cast<int>(tech.layers.size());
            const int die_layers = std::max(1, L_tech / 2);   // 015a835 mirror: retainedGuideTree takes a uniform die height
            auto die_of = [&](int z) { return z >= 0 && z < L_tech ? tech.layers[z].die : -1; };
            std::map<int, replay::GuideEdges> native;                       // die -> route lines (guide layer = route layer + 1)
            std::map<int, std::vector<f3dgr::timing::RcPin>> die_pins;      // die -> pins + HBT landing pseudo-pins
            bool ok = true;
            for (int sn : db::nets[db_net].subnets) {
                for (const auto& p : graph::physical_route_pairs_from_slots_cpu(sn)) {
                    const auto a = IDX_decode(p.p0), b = IDX_decode(p.p1);
                    if (p.hbt_pair) {
                        for (const auto& c : {a, b}) {
                            const int d = die_of(c.l + 1);
                            if (d < 0) { ok = false; break; }
                            f3dgr::timing::RcPin hp; hp.node = pins.front().node;
                            hp.node.layer = c.l + 1; hp.node.x = c.x; hp.node.y = c.y; hp.cap_ff = 0.0; hp.driver = false;
                            die_pins[d].push_back(hp);
                            native[d];
                        }
                        continue;
                    }
                    const int d = die_of(a.l + 1);
                    if (d < 0 || die_of(b.l + 1) != d || (a.l != b.l && (a.x != b.x || a.y != b.y))) { ok = false; break; }
                    replay::addGuideLine(native[d], {a.l + 1, a.x, a.y}, {b.l + 1, b.x, b.y});
                }
                if (!ok) break;
            }
            const auto& extra = db::nets[db_net].extra_routes;   // patches already taken (MYGR_GUIDE_TD) stay in the mirror
            for (std::size_t i = 0; ok && i + 1 < extra.size(); i += 2) {
                const auto a = layer_index::decode_node(extra[i], X, Y), b = layer_index::decode_node(extra[i + 1], X, Y);
                const int d = die_of(a.z);
                if (d < 0 || die_of(b.z) != d || (a.z != b.z) + (a.x != b.x) + (a.y != b.y) > 1) { ok = false; break; }
                replay::addGuideLine(native[d], {a.z, a.x, a.y}, {b.z, b.x, b.y});
            }
            for (const auto& pin : pins) {
                const int d = die_of(pin.node.layer);
                if (d < 0) { ok = false; break; }
                die_pins[d].push_back(pin);
            }
            if (!ok || native.empty()) { ++gr_skipped; continue; }
            ++gr_nets;
            if (is_dom(db_net)) ++gr_dom;
            bool all_ok = true;
            replay::GuideEdges taken;
            for (auto& [die, edges] : native) {
                auto& dp = die_pins[die];
                if (dp.size() < 2) { ++dies_few_pins; continue; }
                int first = L_tech, last = -1;
                for (int l = 0; l < L_tech; ++l) if (tech.layers[l].die == die) { first = std::min(first, l); last = l; }
                ++dies_checked;
                auto mirror = [&](const replay::GuideEdges& e, bool& eq) {
                    try {
                        const auto cells = replay::preparedGuideCells(replay::guideEdgeCells(e), first, last);
                        eq = replay::guideEdgeCells(replay::retainedGuideTree(cells, dp, die_layers)) == cells;
                        return true;
                    } catch (const std::runtime_error&) { return false; }
                };
                bool eq = false;
                if (mirror(edges, eq)) {
                    if (eq) ++dies_eq;
                    if (r2) printf("    [grepair-net] net=%s die=%d tried=0 fixed=mirror_ok drt_markers=%zu widened=-\n", db::nets[db_net].name.c_str(), die,
                                   drt_by_net.count(db::nets[db_net].name) ? drt_by_net[db::nets[db_net].name].size() : std::size_t(0));
                    continue;
                }
                const auto axis = [](int l) { return l % 2 == 0 ? 1 : 2; };
                const auto usable = [&](const replay::GuidePoint& p) {
                    return p[0] >= first && p[0] <= last && p[1] >= 0 && p[1] < X && p[2] >= 0 && p[2] < Y;
                };
                replay::GuideEdges current = edges, die_taken;
                bool fixed = false;
                int tried = 0;
                for (const auto& pin : dp) {
                    const replay::GuidePoint p{pin.node.layer, pin.node.x, pin.node.y};
                    replay::GuidePoint q = p; q[0] += 1;
                    for (int side : {-1, 1}) {
                        if (fixed || tried >= maxc) break;
                        auto r = q; r[axis(q[0])] += side;
                        if (!usable(p) || !usable(q) || !usable(r)) continue;
                        replay::GuideEdges c;
                        replay::addGuideLine(c, p, q); replay::addGuideLine(c, q, r);
                        for (auto it = c.begin(); it != c.end();) it = current.count(*it) ? c.erase(it) : std::next(it);
                        if (c.empty()) continue;
                        ++tried;
                        current.insert(c.begin(), c.end());
                        die_taken.insert(c.begin(), c.end());
                        bool e2 = false;
                        if (mirror(current, e2)) fixed = true;   // cumulative: pin-region room until the mirror connects
                    }
                    if (fixed || tried >= maxc) break;
                }
                if (fixed) { ++dies_fixed; taken.insert(die_taken.begin(), die_taken.end()); }
                else { ++dies_unfixed; all_ok = false; }
                if (r2) printf("    [grepair-net] net=%s die=%d tried=%d fixed=%d drt_markers=%zu widened=-\n", db::nets[db_net].name.c_str(), die, tried, fixed ? 1 : 0,
                               drt_by_net.count(db::nets[db_net].name) ? drt_by_net[db::nets[db_net].name].size() : std::size_t(0));
            }
            if (r2 && drt_by_net.count(db::nets[db_net].name)) {   // r2 (b): add guide cells over DRT markers +-K GCells, layer of the marker
                const auto& xs = tech.x_center_um; const auto& ys = tech.y_center_um;
                auto cell_of = [](const std::vector<double>& c, double v) {
                    if (c.empty()) return -1;
                    auto it = std::lower_bound(c.begin(), c.end(), v);
                    int i = static_cast<int>(it - c.begin());
                    if (i > 0 && (i == static_cast<int>(c.size()) || v - c[i - 1] < c[i] - v)) --i;
                    return i;
                };
                long long widened = 0; int mk = 0;
                for (const auto& m : drt_by_net[db::nets[db_net].name]) {
                    int z = -1;
                    for (int li = 0; li < static_cast<int>(db::layers.size()); ++li) if (db::layers[li].name == m.layer) { z = li + 1; break; }   // guide layer = route layer + 1 (as native above) [H]
                    const int d = die_of(z);
                    if (d < 0 || xs.empty() || ys.empty()) continue;
                    ++mk;
                    const int xa = std::max(0, cell_of(xs, m.x0) - r2k), xb = std::min(X - 1, cell_of(xs, m.x1) + r2k);
                    const int ya = std::max(0, cell_of(ys, m.y0) - r2k), yb = std::min(Y - 1, cell_of(ys, m.y1) + r2k);
                    replay::GuideEdges c;
                    for (int y = ya; y <= yb; ++y) replay::addGuideLine(c, {z, xa, y}, {z, xb, y});   // rows
                    replay::addGuideLine(c, {z, xa, ya}, {z, xa, yb});                               // one column joins the rows
                    const auto nit = native.find(d);
                    // b6 crash 10-29 (notes/gap_b6_crash_1029.md): a rectangle that shares no same-layer node with the net's own route (or an earlier patch) is a floating
                    // component; the typed solution of a Metal Sharing net then has >3 components (net1194: terminal_counts=169,535,0,0,0,0,0) and the build throws.
                    // Add the rectangle only when it touches the existing guide of this net on layer z.
                    bool touches = false;
                    auto in_rect = [&](const std::array<int, 3>& n) { return n[0] == z && n[1] >= xa && n[1] <= xb && n[2] >= ya && n[2] <= yb; };
                    if (nit != native.end()) for (const auto& e : nit->second) if (in_rect(e.first) || in_rect(e.second)) { touches = true; break; }
                    if (!touches) for (const auto& e : taken) if (in_rect(e.first) || in_rect(e.second)) { touches = true; break; }
                    if (!touches) continue;
                    for (const auto& e : c)
                        if ((nit == native.end() || !nit->second.count(e)) && taken.insert(e).second) ++widened;
                }
                printf("    [grepair-net] net=%s die=all tried=- fixed=- drt_markers=%d widened=%lld k=%d\n", db::nets[db_net].name.c_str(), mk, widened, r2k);
                gr_widened += widened;
            }
            if (all_ok) ++gr_mirror_ok;
            if (taken.empty()) continue;
            ++gr_repaired; gr_patches += static_cast<long long>(taken.size());
            std::vector<int> encoded;
            for (const auto& e : taken)
                for (const auto& p : {e.first, e.second})
                    encoded.push_back(p[0] * X * Y + p[1] * Y + p[2]);
            g_guide_td_patches.emplace_back(db_net, std::move(encoded));
        }
        printf("    [grepair] nets=%lld repaired=%lld dominant_hit=%lld drc_mirror_ok=%lld targets=%zu skipped=%lld patch_edges=%lld dies_checked=%lld dies_eq=%lld dies_fixed=%lld dies_unfixed=%lld dies_few_pins=%lld topn=%d maxc=%d dominant_names=%zu\n",
            gr_nets, gr_repaired, gr_dom, gr_mirror_ok, targets.size(), gr_skipped, gr_patches, dies_checked, dies_eq,
            dies_fixed, dies_unfixed, dies_few_pins, topn, maxc, dom.size());
        if (r2) printf("    [grepair-r2] drt_file_ok=%d markers_read=%lld nets_with_markers=%zu widened=%lld k=%d maxc=%d\n", r2_file_ok ? 1 : 0, r2_markers_read, drt_by_net.size(), gr_widened, r2k, maxc);
        fflush(stdout);
    }
    // MYGR_GREPAIR_KEEP=1 (10-30, default off; notes/investigate/inv-10301010-51_guide_tree.md, change 1). The guide form
    // needs the split-net pins of 5_1_grt.def, so run() only names the targets; contest/run_f3dgr_grt.sh rewrites the
    // guide after readback. TOPN 200 [M]: 197 nets with fanout >= 30 within 50% of WNS, bp_fe 10-26. 8 terminals [M]: below
    // it the replay gain was < 0.1 ps. Routes and demand are untouched. Off: one getenv.
    // MYGR_TA_CF3=1 (change 2, notes/investigate/inv-10301010-51_change2_coreflow_ta.md) reads the same plan; contest/scripts/ta_cf3_guide.py.
    if (mygr_env_flag_enabled("MYGR_GREPAIR_KEEP") || mygr_env_flag_enabled("MYGR_TA_CF3")) {
        const char* keep_path = std::getenv("MYGR_GREPAIR_KEEP_PLAN");
        const char* keep_topn = std::getenv("MYGR_GREPAIR_KEEP_TOPN");
        const int topn = keep_topn != nullptr ? std::atoi(keep_topn) : 200;
        std::vector<std::string> names;
        names.reserve(db::nets.size());
        for (const auto& net : db::nets) names.push_back(net.name);
        int rows = 0;
        if (f3dgr::api::solutionCaptureEnabled()) {
            auto plan = f3dgr::timing::timingOwner().guideKeepPlan(names, topn, 8);
            for (const auto& target : plan.targets) rows += target.pins.size();
            f3dgr::api::guidePlanCaptureStorage() = std::move(plan);
        } else if (keep_path != nullptr) {
            rows = f3dgr::timing::timingOwner().writeGuideKeepPlan(keep_path, names, topn, 8);
        } else throw std::runtime_error("guide refinement requires an in-memory consumer or an explicit plan output");
        printf("    [grepair-keep] plan=%s rows=%d topn=%d\n", f3dgr::api::solutionCaptureEnabled() ? "memory" : keep_path, rows, topn);
        fflush(stdout);
    }
    finalize_and_output_route_guides();
}

void runtime_breakdown() {
    const int width = 20;
    double total_time = elapsed_time();
    cout << fixed << setprecision(4);
    cout << endl << setw(width * 3) << setfill('-') << "-" << setfill(' ') << endl;
    cout << setw(width) << "Procedure" << setw(width) << "time (s)" << setw(width) << "percent (%)" << endl;
    cout << setw(width * 3) << setfill('.') << "." << setfill(' ') << endl;
    cout << setw(width) << "input" << setw(width) << input_time << setw(width) << input_time / total_time * 100 << endl;
    cout << setw(width) << (three_d_enabled ? "RSMT/Abstract" : "Lshape Route")
         << setw(width) << Lshape_time
         << setw(width) << Lshape_time / total_time * 100 << endl;
    if(stage3_maze_time > 0.0)
        cout << setw(width) << "Maze Routing" << setw(width) << stage3_maze_time << setw(width) << stage3_maze_time / total_time * 100 << endl;
    cout << setw(width) << "total" << setw(width) << total_time << setw(width) << total_time / total_time * 100 << endl;
    cout << setw(width * 3) << setfill('-') << "-" << setfill(' ') << endl << endl;
}

namespace f3dgr::embedded {
namespace {

void loadProblemIntoRoutingDatabase(const Problem& problem) {
    const int layer_count = static_cast<int>(problem.layers.size());
    if (layer_count < 2 || problem.x_grids < 2 || problem.y_grids < 2) {
        throw std::invalid_argument(
            "F3DGR embedded problem requires at least 2 layers and a 2x2 grid");
    }
    if (static_cast<int>(problem.x_edge_lengths.size())
            != problem.x_grids - 1
        || static_cast<int>(problem.y_edge_lengths.size())
               != problem.y_grids - 1) {
        throw std::invalid_argument(
            "F3DGR embedded edge-length dimensions do not match the grid");
    }

    db::L = layer_count;
    db::X = problem.x_grids;
    db::Y = problem.y_grids;
    db::lef_unit = problem.db_units_per_micron > 0
                       ? problem.db_units_per_micron
                       : 2000;
    db::def_unit = db::lef_unit;
    // Embedded edge lengths arrive in database units, while the historical
    // standalone problem expresses routing costs in physical-length units.
    // Normalize to microns so a 5700-DBU GCell edge is not 5700x more
    // expensive than a unit via.  Keeping wire and via costs in one unit is
    // essential for meaningful layer assignment and via-stack control.
    db::unit_length_wire_cost
        = 1.0 / static_cast<double>(std::max(1, db::def_unit));
    db::unit_via_cost = 1.0;
    db::unit_length_short_costs.assign(layer_count, 1.0);
    db::wns_weight = 0.0;
    db::tns_weight = 0.0;
    db::power_weight = 0.0;
    db::overflow_weight = 1.0;
    db::worst_wns = -1.0e-30;
    db::worst_tns = -1.0e-30;
    db::worst_wns_std = 1.0;
    db::worst_tns_std = 1.0;
    db::unit_len_r = 1.0;
    db::unit_len_c = 1.0;
    db::def_instance_die.clear();

    db::x_edge_len = problem.x_edge_lengths;
    db::y_edge_len = problem.y_edge_lengths;
    for (int length : db::x_edge_len) {
        if (length <= 0)
            throw std::invalid_argument(
                "F3DGR embedded x edge lengths must be positive");
    }
    for (int length : db::y_edge_len) {
        if (length <= 0)
            throw std::invalid_argument(
                "F3DGR embedded y edge lengths must be positive");
    }
    db::dr_x.assign(db::X, 0);
    db::dr_y.assign(db::Y, 0);
    for (int x = 0; x + 1 < db::X; ++x)
        db::dr_x[x + 1] = db::dr_x[x] + db::x_edge_len[x];
    for (int y = 0; y + 1 < db::Y; ++y)
        db::dr_y[y + 1] = db::dr_y[y] + db::y_edge_len[y];
    db::dr2gr_x.assign(db::dr_x.back() + 1, -1);
    db::dr2gr_y.assign(db::dr_y.back() + 1, -1);
    for (int x = 0; x < db::X; ++x) db::dr2gr_x[db::dr_x[x]] = x;
    for (int y = 0; y < db::Y; ++y) db::dr2gr_y[db::dr_y[y]] = y;

    db::x_grid_len.resize(db::X);
    db::y_grid_len.resize(db::Y);
    for (int x = 0; x < db::X; ++x)
        db::x_grid_len[x]
            = db::x_edge_len[std::min(x, db::X - 2)];
    for (int y = 0; y < db::Y; ++y)
        db::y_grid_len[y]
            = db::y_edge_len[std::min(y, db::Y - 2)];
    db::max_grid_len = 1;
    for (int length : db::x_grid_len)
        db::max_grid_len = std::max(db::max_grid_len, length);
    for (int length : db::y_grid_len)
        db::max_grid_len = std::max(db::max_grid_len, length);
    db::x_grid_center.resize(db::X);
    db::y_grid_center.resize(db::Y);
    int offset = 0;
    for (int x = 0; x < db::X; ++x) {
        db::x_grid_center[x] = offset + db::x_grid_len[x] / 2;
        offset += db::x_grid_len[x];
    }
    offset = 0;
    for (int y = 0; y < db::Y; ++y) {
        db::y_grid_center[y] = offset + db::y_grid_len[y] / 2;
        offset += db::y_grid_len[y];
    }

    db::layers.assign(layer_count, db::layer{});
    db::capacity.assign(
        layer_count,
        std::vector<std::vector<double>>(
            db::X, std::vector<double>(db::Y, 0.0)));
    const std::size_t cells
        = static_cast<std::size_t>(db::X) * db::Y;
    for (int layer = 0; layer < layer_count; ++layer) {
        const Layer& input = problem.layers[layer];
        if (input.capacity.size() != cells) {
            throw std::invalid_argument(
                "F3DGR embedded capacity dimensions do not match the grid");
        }
        db::layers[layer].name = input.name;
        db::layers[layer].dir = input.direction;
        db::layers[layer].min_len = input.minimum_length;
        db::layers[layer].via_landing_length_below = input.via_landing_length_below;
        db::layers[layer].via_landing_length_above = input.via_landing_length_above;
        db::layers[layer].rpersq
            = std::max(1.0e-12, input.resistance_per_square);
        db::layers[layer].cpersqdist
            = std::max(1.0e-12,
                       input.capacitance_per_square_distance);
        db::layers[layer].width = std::max(1.0e-12, input.width);
        for (int x = 0; x < db::X; ++x) {
            for (int y = 0; y < db::Y; ++y) {
                db::capacity[layer][x][y]
                    = std::max(0.0,
                               input.capacity[static_cast<std::size_t>(x)
                                                  * db::Y
                                              + y]);
            }
        }
    }

    db::capacity_before_reserve.clear();
    bool reserve_restorable = true;
    for (const Layer& input : problem.layers)
        reserve_restorable = reserve_restorable &&
            input.capacity_before_reserve.size() == cells;
    if (reserve_restorable && layer_count > 0) {
        db::capacity_before_reserve = db::capacity;
        for (int layer = 0; layer < layer_count; ++layer)
            for (int x = 0; x < db::X; ++x)
                for (int y = 0; y < db::Y; ++y)
                    db::capacity_before_reserve[layer][x][y] = std::max(
                        0.0, problem.layers[layer].capacity_before_reserve
                                 [static_cast<std::size_t>(x) * db::Y + y]);
    }

    db::resistance.assign(
        layer_count,
        std::vector<std::vector<double>>(
            db::X, std::vector<double>(db::Y, 0.0)));
    db::capacitance.assign(
        layer_count,
        std::vector<std::vector<double>>(
            db::X, std::vector<double>(db::Y, 0.0)));
    for (int layer = 0; layer < layer_count; ++layer) {
        const db::layer& routing_layer = db::layers[layer];
        for (int x = 0; x < db::X; ++x) {
            for (int y = 0; y < db::Y; ++y) {
                const double length_dbu = routing_layer.dir
                                              ? db::y_grid_len[y]
                                              : db::x_grid_len[x];
                const double length_micron
                    = length_dbu / static_cast<double>(db::def_unit);
                db::resistance[layer][x][y]
                    = routing_layer.rpersq * length_micron
                      / routing_layer.width;
                db::capacitance[layer][x][y]
                    = routing_layer.cpersqdist * routing_layer.width
                      * length_micron;
            }
        }
    }
    db::unit_len_r = db::layers.front().rpersq / db::def_unit
                     / db::layers.front().width;
    db::unit_len_c = db::layers.front().cpersqdist
                     * db::layers.front().width / db::def_unit;
    db::nets.clear();
    db::nets.reserve(problem.nets.size());
    const bool classify_local = f3dgr::pin3dMode() && f3dgr::routing_flow::timing3d();
    size_t local_stacks = 0, local_m1_m2 = 0;
    for (const Net& input_net : problem.nets) {
        if (input_net.name.empty() || input_net.terminals.empty()) {
            throw std::invalid_argument(
                "F3DGR embedded nets require a name and at least one terminal");
        }

        std::vector<const Terminal*> ordered_terminals;
        ordered_terminals.reserve(input_net.terminals.size());
        for (const Terminal& terminal : input_net.terminals) {
            if (terminal.is_driver) ordered_terminals.push_back(&terminal);
        }
        if (ordered_terminals.size() > 1) {
            throw std::invalid_argument(
                "F3DGR embedded net has more than one driver: "
                + input_net.name);
        }
        for (const Terminal& terminal : input_net.terminals) {
            if (!terminal.is_driver) ordered_terminals.push_back(&terminal);
        }

        std::vector<std::vector<int>> access_points(
            ordered_terminals.size());
        std::vector<std::string> pin_names;
        std::vector<double> pin_slacks;
        std::vector<int> preferred_access;
        pin_names.reserve(ordered_terminals.size());
        pin_slacks.reserve(ordered_terminals.size());
        preferred_access.reserve(ordered_terminals.size());
        int min_x = db::X;
        int max_x = 0;
        int min_y = db::Y;
        int max_y = 0;
        for (std::size_t pin = 0; pin < ordered_terminals.size(); ++pin) {
            const Terminal& terminal = *ordered_terminals[pin];
            if (terminal.name.empty() || terminal.access_points.empty()) {
                throw std::invalid_argument(
                    "F3DGR embedded terminal requires a name and access point");
            }
            pin_names.push_back(terminal.name);
            pin_slacks.push_back(terminal.slack);
            access_points[pin].push_back(
                static_cast<int>(terminal.access_points.size()));
            int preferred_encoded = -1;
            for (const AccessPoint& point : terminal.access_points) {
                if (point.layer < 0 || point.layer >= db::L || point.x < 0
                    || point.x >= db::X || point.y < 0
                    || point.y >= db::Y) {
                    throw std::invalid_argument(
                        "F3DGR embedded terminal access point is outside the grid");
                }
                min_x = std::min(min_x, point.x);
                max_x = std::max(max_x, point.x);
                min_y = std::min(min_y, point.y);
                max_y = std::max(max_y, point.y);
                const int encoded =
                    point.layer * db::X * db::Y + point.x * db::Y
                    + point.y;
                access_points[pin].push_back(encoded);
                const int access_index =
                    static_cast<int>(access_points[pin].size()) - 2;
                if (access_index == terminal.preferred_access_point)
                    preferred_encoded = encoded;
            }
            if (preferred_encoded < 0)
                preferred_encoded = access_points[pin][1];
            preferred_access.push_back(preferred_encoded);
        }

        db::nets.emplace_back(db::net{});
        db::net& net = db::nets.back();
        net.name = input_net.name;
        net.input_is_presplit = input_net.input_is_presplit;
        net.input_die = input_net.input_die;
        net.layer_edge_costs.assign(db::L, 1);
        for (size_t layer = 0;
             layer < input_net.layer_edge_costs.size() &&
             layer < net.layer_edge_costs.size();
             ++layer) {
            int cost = input_net.layer_edge_costs[layer];
            net.layer_edge_costs[layer] =
                (unsigned char)std::max(1, std::min(255, cost));
        }
        net.init_with_name_slack(
            static_cast<int>(ordered_terminals.size()),
            access_points,
            pin_names,
            pin_slacks,
            min_x,
            max_x,
            min_y,
            max_y,
            &preferred_access);
        if (classify_local && net.pins.size() == 1 && !net.extra_routes.empty()
            && buildLocalViaStack(input_net, problem.three_d.layer_to_die,
                                  db::X * db::Y, net.preferred_pin_access,
                                  net.extra_routes)) {
            net.local_via_stack = true;
            net.committed_pin_access = net.preferred_pin_access;
            ++local_stacks;
            if (net.extra_routes.back() / (db::X * db::Y) == 1) ++local_m1_m2;
        }
        if (!TIMING_ENABLED) {
            net.std_wns = 0.0f;
            net.std_tns = 0.0f;
        }
    }
    if (classify_local)
        printf("    [pin3d-local] via_stacks=%zu m1_m2=%zu\n", local_stacks, local_m1_m2);
    db::fixed_hbt_connectivity =
        f3dgr::input::buildFixedHbtConnectivityIndex(problem.nets);
    db::worst_wns = std::min(-1.0e-30, db::worst_wns);
    db::worst_tns = std::min(-1.0e-30, db::worst_tns);
    if (TIMING_ENABLED) {
        parallelStandardize(db::nets);
    } else {
        db::worst_wns_std = 1.0;
        db::worst_tns_std = 1.0;
        for (db::net& net : db::nets) {
            net.std_wns = 0.0f;
            net.std_tns = 0.0f;
        }
    }
    threed::g_three_d_config = problem.three_d;
    input_time = 0.0;
}

}  // namespace

api::Solution run(const Problem& input_problem, const RunOptions& options) {
    Problem problem = input_problem;
    static bool invoked = false;
    if (invoked) {
        throw std::runtime_error(
            "F3DGR embedded routing currently supports one run per process");
    }
    invoked = true;
    program_start = std::chrono::steady_clock::now();
    MYGR_CPU_THREAD_LIMIT = std::max(1, std::min(32, options.max_threads));
    configure_cpu_threads();
    TIMING_ENABLED = options.timing_enabled;
    GLOBAL_PARAM2 = options.timing_enabled
                        ? static_cast<float>(options.timing_parameter)
                        : 0.0f;
    if (f3dgr::routing_flow::timing3d()) {
        const int selected = f3dgr::td::selectInitialPinAccess(problem);
        printf("    [timing3d-flow] stages=initial_tree,rc_groups,pattern,sparse_maze,physical_la,track_plan,guide_output initial_access_changed=%d backend=fixed\n", selected);
    }
    std::unique_ptr<f3dgr::hbt_relocation::Plan> hbt_plan;
    const bool initial_hbt_dp=mygr_env_flag_enabled("MYGR_INITIAL_HBT_DP");
    const char* initial_tree_mode=std::getenv("MYGR_INITIAL_TREE");
    const bool coreflow_initial_tree=f3dgr::routing_flow::timing3d() ||
        (initial_tree_mode && std::string(initial_tree_mode)=="coreflow3d");
    if(coreflow_initial_tree && initial_hbt_dp)
        throw std::invalid_argument("select one initial tree mode: coreflow3d or the geometric HBT DP");
    const char* move_hbt=std::getenv("MYGR_MOVE_INPUT_HBT");
    if ((coreflow_initial_tree || !move_hbt || std::atoi(move_hbt)!=0) && !problem.existing_hbts.empty()) {
        // 0: retain input sites; 1 (default): legacy initial + route refinement;
        // 2: initial placement only, for a controlled initialization experiment.
        const bool refine_after_routing = !coreflow_initial_tree && !initial_hbt_dp && (!move_hbt || std::atoi(move_hbt)!=2);
        hbt_plan=std::make_unique<f3dgr::hbt_relocation::Plan>(problem,refine_after_routing);
        if(!initial_hbt_dp && (!coreflow_initial_tree || !move_hbt || std::atoi(move_hbt)!=0)) {
            const int moved=hbt_plan->initializePositions();
            std::printf("    [input-hbt] stage=initial bonds=%zu moved=%d objective=two_subnet_hpwl_seed count_delta=0\n",hbt_plan->bonds.size(),moved);
        }
        std::printf("    [input-hbt] refine_after_routing=%d\n",int(refine_after_routing));
        active_input_hbt_plan=hbt_plan.get();
    }
    loadProblemIntoRoutingDatabase(problem);
    if (f3dgr::crit_real_len::enabled()) {
        // MYGR_CRIT_REAL_LEN=1 (default off): pin offset o = pin reference point - GCell centre, in um.
        // reference_x_dbu is absolute OpenROAD DBU; db::x_grid_center is local DBU (grid origin 0) -> subtract grid_origin; / def_unit (DBU/um).
        // db net index == problem net index (loadProblemIntoRoutingDatabase keeps the order 1:1).
        int used = 0, skipped = 0;
        for (const auto& fp : problem.pin_access_footprints) {
            if (!fp.reference_available || fp.original_net_id < 0 || fp.original_net_id >= (int)db::nets.size() ||
                fp.pin.x < 0 || fp.pin.x >= db::X || fp.pin.y < 0 || fp.pin.y >= db::Y) { ++skipped; continue; }
            const double ox = double(fp.reference_x_dbu - problem.grid_origin_x_dbu - db::x_grid_center[fp.pin.x]) / db::def_unit;
            const double oy = double(fp.reference_y_dbu - problem.grid_origin_y_dbu - db::y_grid_center[fp.pin.y]) / db::def_unit;
            f3dgr::crit_real_len::addPin(fp.original_net_id, fp.pin.x, fp.pin.y, ox, oy);
            ++used;
        }
        printf("    [crit-reallen] stage=build footprints=%zu used=%d skipped=%d gcell_pins=%zu\n",
               problem.pin_access_footprints.size(), used, skipped, f3dgr::crit_real_len::table().size());
        fflush(stdout);
    }
    if (const char* hp = std::getenv("MYGR_HBT_PROBE"); hp && std::atoi(hp) != 0) {
        std::map<std::string, std::vector<int>> by_inst;
        for (int n = 0; n < (int)problem.nets.size(); ++n)
            for (const auto& t : problem.nets[n].terminals)
                if (t.is_hbt_boundary) by_inst[t.hbt_instance_name].push_back(n);
        for (const auto& kv : by_inst)
            if (kv.second.size() == 2) g_probe_bond_nets.push_back({kv.second[0], kv.second[1]});
    }
    if (options.reference_timing && problem.timing.valid) {
        // Timing owner (observation only): terminal order of each db net is
        // drivers first (loadProblemIntoRoutingDatabase).
        std::vector<f3dgr::timing::OwnerNetInput> owner_nets(problem.nets.size());
        for (std::size_t i = 0; i < problem.nets.size(); ++i) {
            const Net& input_net = problem.nets[i];
            f3dgr::timing::OwnerNetInput& owner = owner_nets[i];
            for (int pass = 0; pass < 2; ++pass)
                for (int j = 0; j < (int)input_net.terminals.size(); ++j)
                    if (input_net.terminals[j].is_driver == (pass == 0))
                        owner.db_to_problem.push_back(j);
            owner.problem_to_db.assign(input_net.terminals.size(), -1);
            for (int k = 0; k < (int)owner.db_to_problem.size(); ++k)
                owner.problem_to_db[owner.db_to_problem[k]] = k;
            for (int j = 0; j < (int)input_net.terminals.size(); ++j) {
                const Terminal& terminal = input_net.terminals[j];
                if (!terminal.is_hbt_boundary) continue;
                owner.hbt_boundaries.push_back({j, terminal.is_driver, terminal.hbt_instance_name});
                owner.hbt_terminal = j;
                owner.hbt_terminal_is_driver = terminal.is_driver;
                owner.hbt_instance = terminal.hbt_instance_name;
            }
        }
        double hbt_r = 3.0;
        double hbt_c = 0.6;
        if (!problem.three_d.bonding_resources.empty()) {
            hbt_r = problem.three_d.bonding_resources.front().resistance;
            hbt_c = problem.three_d.bonding_resources.front().capacitance;
        }
        int bottom_layers = 0;
        for (const auto& layer_die : problem.three_d.layer_to_die)
            if (layer_die == 0) bottom_layers++;
        f3dgr::timing::timingOwner().configure(
            problem.timing, options.reference_timing, std::move(owner_nets),
            bottom_layers > 0 ? bottom_layers + 1 : 10, hbt_r, hbt_c);
    }

    std::string lut_directory = options.flute_lut_directory;
    if (lut_directory.empty()) lut_directory = "./run";
    const std::string powv = lut_directory + "/POWV9.dat";
    const std::string post = lut_directory + "/POST9.dat";
    readLUT(powv.c_str(), post.c_str());

    if(coreflow_initial_tree) {
        const double started=elapsed_time();
        if(!f3dgr::timing::timingOwner().configured() || !mygr_env_flag_enabled("MYGR_UNIFIED_COST"))
            throw std::invalid_argument("coreflow3d initial tree requires the timing owner and MYGR_UNIFIED_COST=1");
        routedb::X=problem.x_grids; routedb::Y=problem.y_grids;
        routedb::MAX_Y=f3dgr::hbt_relocation::initialTreeGridStride(problem);
        const auto xs=f3dgr::timing::centersUm(db::x_grid_center,db::def_unit);
        const auto ys=f3dgr::timing::centersUm(db::y_grid_center,db::def_unit);
        double input_hpwl=0.0;
        for (const auto& [lo,hi] : problem.pin3d_retained_boxes)
            input_hpwl+=xs.at(hi.x)-xs.at(lo.x)+ys.at(hi.y)-ys.at(lo.y);
        for(const auto& net:problem.nets) {
            double lx=std::numeric_limits<double>::infinity(),ly=lx,hx=-lx,hy=-lx;
            for(const auto& t:net.terminals) {
                const auto& a=t.access_points.at(std::max(0,t.preferred_access_point));
                lx=std::min(lx,xs.at(a.x));hx=std::max(hx,xs.at(a.x));
                ly=std::min(ly,ys.at(a.y));hy=std::max(hy,ys.at(a.y));
            }
            if(hx>=lx)input_hpwl+=hx-lx+hy-ly;
        }
        const auto* frozen_electrical=&f3dgr::timing::timingOwner().initialTreeInputs(input_hpwl);
        const double timing_price=f3dgr::routing_objective::config().timing_um_per_ps;
        const bool first_publication = f3dgr::routing_flow::timing3d();
        auto initial_tree_stage = [&, xs, ys, frozen_electrical, timing_price, first_publication, input_hpwl,
                                  can_move = !move_hbt || std::atoi(move_hbt) != 0]
                                 (std::vector<RsmtOverlayDeltaBuffer>& journals,
                                  const std::vector<int>* first_schedule) {
        const double planner_started = elapsed_time();
        const auto& electrical=*frozen_electrical;
        std::map<int, f3dgr::td::InitialTree> incumbents;
        std::map<int, std::vector<f3dgr::td::InitialXY>> original_points;
        auto build_baseline = [&](int net, const std::vector<f3dgr::td::InitialXY>& points,
                                  f3dgr::td::InitialXY root) {
            if (points == original_points.at(net)) return incumbents.at(net);
            // Stage1's actual CA/SLT incumbent is retained above. Moved APs
            // use an independent length-oriented CoreFlow candidate; the same
            // unit also generates its criticality-oriented PD alternative.
            // This pure constructor never reads production resource snapshots,
            // globals or CA workspaces during the parallel generation phase.
            const auto tree = f3dgr::coreflow::build(points, root, xs, ys, 0.0);
            return f3dgr::td::InitialTree{tree.tree.nodes, tree.tree.edges};
        };
        // Moving a boundary must preserve the allocated pin-buffer cardinality
        // and every real terminal. Coincident AP groups keep the original site.
        auto boundary_sides = [&](const f3dgr::td::InitialTreeProposal& proposal,
                                  std::vector<InputHbtSide>& sides) {
            sides.clear(); sides.reserve(proposal.boundaries.size());
            for (const auto& endpoint : proposal.boundaries) {
                if (endpoint.net < 0 || endpoint.net >= int(db::nets.size())) return false;
                InputHbtSide side; side.original = endpoint.net;
                const auto* identity = f3dgr::timing::timingOwner().initialTreeNetIdentity(endpoint.net);
                if (!identity || endpoint.terminal < 0 ||
                    endpoint.terminal >= int(identity->problem_to_db.size())) return false;
                side.terminal = identity->problem_to_db[endpoint.terminal];
                auto& d = db::nets[side.original];
                if (side.terminal < 0 || side.terminal >= int(d.preferred_pin_access.size())) return false;
                side.old_db = d.preferred_pin_access[side.terminal];
                const auto& a = endpoint.access;
                if (a.layer <= 0 || !IDX_in_bounds(map_db_layer_to_route_layer(a.layer), a.x, a.y)) return false;
                side.new_db = layer_index::encode_node(a.layer, a.x * Y + a.y, X, Y);
                if (d.subnets.size() != 1) return false;
                side.net = d.subnets.front();
                side.old_route = map_db_encoded_pin_to_route_encoded(side.old_db);
                side.new_route = map_db_encoded_pin_to_route_encoded(side.new_db);
                if (side.old_db != side.new_db) {
                    if (std::count(d.pins.begin(), d.pins.end(), side.old_db) != 1 ||
                        std::find(d.extra_routes.begin(), d.extra_routes.end(), side.old_db) != d.extra_routes.end()) return false;
                    for (int t = 0; t < int(d.pin_access_groups.size()); ++t) if (t != side.terminal)
                        for (int pin : d.pin_access_groups[t]) if (pin == side.old_db || pin == side.new_db) return false;
                    const auto& n = routedb::nets[side.net];
                    if (std::count(n.pins.begin(), n.pins.end(), side.old_route) != 1) return false;
                }
                sides.push_back(std::move(side));
            }
            return true;
        };
        const char* initial_congestion_env=std::getenv("MYGR_INITIAL_CONGESTION");
        const std::string initial_congestion=initial_congestion_env?initial_congestion_env:"soft_delta";
        if (initial_congestion!="soft_delta" && initial_congestion!="hard")
            throw std::invalid_argument("MYGR_INITIAL_CONGESTION must be soft_delta or hard");
        const bool soft_initial_congestion=initial_congestion=="soft_delta";
        auto initial_resource = [&](int die,int x,int y,bool horizontal,double& cap,double& use) {
            CongestionAwareSteinerContext ctx;
            ctx.die=die; ctx.use_abstract_pressure=true;
            return rsmt_topology_projected_direction_resource_host(ctx,x,y,horizontal,cap,use);
        };
        auto initial_dies = [&](const std::vector<int>& unit_nets) {
            std::vector<int> dies;
            for (int net:unit_nets) {
                const auto& terminal=problem.nets[net].terminals.front();
                const auto& ap=terminal.access_points.at(std::max(0,terminal.preferred_access_point));
                dies.push_back(problem.three_d.layer_to_die.at(ap.layer));
            }
            return dies;
        };
        auto resource_cost = [&](const std::vector<int>& unit_nets,
                                 const std::vector<f3dgr::td::InitialTree>& incumbent,
                                 const std::vector<f3dgr::td::InitialTree>& proposed,
                                 const f3dgr::td::InitialTreeProposal&) {
            if (!soft_initial_congestion) return 0.0;
            return f3dgr::td::initialTreeCongestionDelta(initial_dies(unit_nets),incumbent,proposed,
                MAX_X,MAX_Y,CONGESTION_AWARE_RSMT_ALPHA,std::max(1.0,CONGESTION_AWARE_RSMT_MAX_SCALE),
                initial_resource,[&](int x,int y,bool horizontal) {
                    return horizontal?std::abs(xs.at(x+1)-xs.at(x)):std::abs(ys.at(y+1)-ys.at(y));
                });
        };
        std::printf("    [initial-tree-congestion] mode=%s alpha=%.6g max_scale=%.6g units=um background=component_seed_released hard_hbt_legality=1 hard_new_zero_capacity=1\n",
            initial_congestion.c_str(),CONGESTION_AWARE_RSMT_ALPHA,CONGESTION_AWARE_RSMT_MAX_SCALE);
        auto admissible = [&](const std::vector<int>& unit_nets,
                              const std::vector<f3dgr::td::InitialTree>& incumbent,
                              const std::vector<f3dgr::td::InitialTree>& proposed,
                              const f3dgr::td::InitialTreeProposal& proposal) {
            int source = -1;
            for (int n : unit_nets) {
                for (const auto& t : problem.nets[n].terminals)
                    if (t.is_driver && !t.is_hbt_boundary) source = n;
            }
            const auto& tc = tree_timing_tc_host();
            if (source < 0 || (!f3dgr::routing_flow::timing3d() &&
                (!tree_net_only_host(source) || !shallow_light_net_selected_host(source) ||
                 (slt_graded_host() && (source >= int(tc.size()) || tc[source] < tree_timing_tc_thr_host()))))) return false;
            std::vector<InputHbtSide> sides;
            if (!boundary_sides(proposal, sides)) return false;
            std::set<int> selected_sites;
            std::set<std::tuple<int,int,int>> selected_bonds;
            for (const auto& site : proposal.sites) {
                if (!hbt_plan || site.bond_index < 0) return false;
                const auto& bond = hbt_plan->bonds.at(site.bond_index);
                const auto& br = problem.three_d.bonding_resources.at(bond.original.resource);
                int lower = -1, upper = -1;
                for (int k = 0; k < int(proposal.boundaries.size()); ++k) {
                    const auto& endpoint = proposal.boundaries[k];
                    if (endpoint.bond_index != site.bond_index) continue;
                    if (endpoint.access.layer == br.lower_access_layer) lower = k;
                    if (endpoint.access.layer == br.upper_access_layer) upper = k;
                }
                if (f3dgr::pin3dMode()) {
                    // Serial recheck after parallel proposal generation. GCell
                    // portals price optional borrowing, not mandatory bonds.
                    if (lower < 0 || upper < 0 ||
                        !hbt_plan->available(bond, site.bx, site.by) ||
                        !selected_bonds.emplace(bond.original.resource, site.bx, site.by).second)
                        return false;
                    for (int k : {lower, upper}) {
                        const auto& ep = proposal.boundaries[k];
                        const auto ap = hbt_plan->access(bond, site.bx, site.by, {ep.net, ep.terminal});
                        if (ap[0] != ep.access.layer || ap[1] != ep.access.x || ap[2] != ep.access.y)
                            return false;
                    }
                    continue;
                }
                if (lower < 0 || upper < 0 || !three_d_hbt_edge_legal ||
                    !three_d_hbt_edge_capacity || !three_d_hbt_edge_upper_x || !three_d_hbt_edge_upper_y) return false;
                const int old_idx = sides[lower].old_route, new_idx = sides[lower].new_route;
                if (!selected_sites.insert(new_idx).second) return false;
                if (new_idx != old_idx && (!three_d_hbt_edge_legal[new_idx] ||
                    three_d_hbt_edge_capacity[new_idx] <= 0.0f ||
                    (three_d_hbt_edge_demand && three_d_hbt_edge_demand[new_idx] > .001f) ||
                    (three_d_hbt_edge_reserved && three_d_hbt_edge_reserved[new_idx] > 0))) return false;
                if (three_d_hbt_edge_upper_x[new_idx] != proposal.boundaries[upper].access.x ||
                    three_d_hbt_edge_upper_y[new_idx] != proposal.boundaries[upper].access.y) return false;
            }
            // In soft mode the immediately following resource-cost callback
            // checks new-edge legality while pricing it, without a second scan.
            return soft_initial_congestion || f3dgr::td::initialTreeCongestionAdmissible(
                initial_dies(unit_nets),incumbent,proposed,MAX_X,MAX_Y,initial_resource);
        };
        auto commit = [&](const f3dgr::td::InitialTreeProposal& proposal) {
            std::vector<InputHbtSide> sides;
            if (!boundary_sides(proposal, sides))
                throw std::logic_error("initial HBT component changed after validation");
            // The complete component has passed admission. Preserve every
            // terminal identity while applying each site's paired access move.
            for (auto& side : sides) if (side.old_db != side.new_db) {
                const auto& d = db::nets[side.original];
                const auto& n = routedb::nets[side.net];
                save_input_hbt_side(side, d);
                side.route_pins = n.pins; side.route_db_pins = n.pins_db_encoded;
                side.access = n.pin_access_endpoints; side.driver = n.driver_pin;
                side.driver_db = n.driver_pin_db_encoded;
                assign_input_hbt_side(side, true);
            }
            for (const auto& site : proposal.sites) {
                auto& bond = hbt_plan->bonds.at(site.bond_index);
                if (site.bx == bond.bx && site.by == bond.by) continue;
                std::array<InputHbtSide, 2> pair;
                int count = 0;
                for (int k = 0; k < int(proposal.boundaries.size()); ++k)
                    if (proposal.boundaries[k].bond_index == site.bond_index) {
                        if (count == 2) throw std::logic_error("initial HBT has more than two endpoints");
                        pair[count++] = sides[k];
                    }
                if (count != 2) throw std::logic_error("initial HBT has missing endpoint");
                move_input_hbt_site(hbt_plan.get(), bond, site.bx, site.by, pair);
            }
        };
        using PlanarTree = f3dgr::td::InitialTree;
        using TreeImage = std::vector<std::array<int, 3>>;
        auto image = [](const routedb::net& n) {
            TreeImage out{{-2, n.driver_pin, n.driver_pin_db_encoded}};
            for (const auto& local : n.die_local_problems) {
                for (int pin : local.terminal_pos2d) out.push_back({local.die, pin, pin});
                for (const auto& e : local.rsmt_edges)
                    out.push_back({local.die, std::min(e.u2d, e.v2d), std::max(e.u2d, e.v2d)});
            }
            std::sort(out.begin(), out.end());
            return out;
        };
        auto read_tree = [](const routedb::net& n) {
            PlanarTree out;
            std::map<int, int> index;
            auto vertex = [&](int xy) {
                const auto [it, inserted] = index.emplace(xy, int(out.nodes.size()));
                if (inserted) out.nodes.push_back({XY_KEY_x(xy), XY_KEY_y(xy)});
                return it->second;
            };
            for (const auto& local : n.die_local_problems) {
                for (int pin : local.terminal_pos2d) vertex(pin);
                for (const auto& e : local.rsmt_edges) {
                    const int u = vertex(e.u2d), v = vertex(e.v2d);
                    if (u != v) out.edges.emplace_back(std::min(u, v), std::max(u, v));
                }
            }
            std::sort(out.edges.begin(), out.edges.end());
            out.edges.erase(std::unique(out.edges.begin(), out.edges.end()), out.edges.end());
            return out;
        };
        auto encode_tree = [](const PlanarTree& tree) {
            std::vector<std::vector<int>> graph(tree.nodes.size() + 1);
            for (auto [v, w] : tree.edges) { graph[v].push_back(w); graph[w].push_back(v); }
            for (auto xy : tree.nodes) graph.back().push_back(XY_KEY(xy[0], xy[1]));
            return graph;
        };
        auto image_hash = [](const TreeImage& tree) {
            std::uint64_t value = 1469598103934665603ULL;
            for (const auto& edge : tree) for (int x : edge)
                value = (value ^ static_cast<std::uint64_t>(x)) * 1099511628211ULL;
            return value;
        };
        const bool runtime_checks = f3dgr::diagnostics::runtimeChecks();
        const bool tree_report = std::getenv("MYGR_INITIAL_TREE_REPORT") != nullptr;
        std::set<std::string> trace_initial_nets;
        if (const char* names = std::getenv("MYGR_INITIAL_TRACE_NETS")) {
            std::istringstream list(names);
            std::string name;
            while (std::getline(list,name,',')) if (!name.empty()) trace_initial_nets.insert(name);
        }
        auto trace_initial_unit = [&](const std::vector<int>& net_ids) {
            if (trace_initial_nets.empty()) return false;
            for (int net : net_ids)
                if (trace_initial_nets.count(problem.nets.at(net).name)) return true;
            return false;
        };
        auto trace_initial_pool = [&](const f3dgr::td::InitialTreeCandidatePool& pool) {
            const auto& record = pool.work.record;
            if (!trace_initial_unit(record.nets)) return;
            std::printf("    [initial-candidate-unit] driver_net=%d name=%s tc=%.12g alpha=%.12g timing_um_per_ps=%.12g scored=%d ceff_failed_baseline=%d candidates=%zu\n",
                record.driver_net,problem.nets.at(record.driver_net).name.c_str(),
                record.criticality,record.alpha,pool.timing_um_per_ps,pool.work.scored,
                pool.work.ceff_failed_baseline,pool.candidates.size());
            for (std::size_t i=0;i<pool.candidates.size();++i) {
                const auto& candidate=pool.candidates[i]; const auto& score=candidate.score;
                std::printf("    [initial-candidate-score] driver_net=%d index=%zu pd_sides=%zu valid=%d wire_um=%.12g loss_ps=%.12g J_um=%.12g driver_loss_ps=%.12g ceff_ff=%.12g driver_delay_ps=%.12g driver_slew_ps=%.12g max_delay_ps=%.12g max_stretch=%.12g\n",
                    record.driver_net,i,std::size_t(std::count(candidate.pd.begin(),candidate.pd.end(),true)),
                    score.valid,score.wire,score.loss,score.objective(pool.timing_um_per_ps),
                    score.driver.loss_ps,score.driver.response.ceff,score.driver.response.delay_ps,
                    score.driver.output_slew_ps,score.max_delay,score.max_stretch);
            }
        };
        const bool capture_images = runtime_checks || tree_report;
        std::printf("    [runtime-diagnostics] checks=%d component_profile=%d tree_report=%d final_output_validation=required\n",
            runtime_checks, f3dgr::diagnostics::componentProfile(), tree_report);
        std::vector<TreeImage> before_images(capture_images ? routedb::nets.size() : 0);
        if (capture_images)
            for (std::size_t i = 0; i < routedb::nets.size(); ++i) before_images[i] = image(routedb::nets[i]);
        std::vector<char> replaced(routedb::nets.size(), false);
        std::map<int, std::pair<std::uint64_t, std::uint64_t>> publication_hashes;
        f3dgr::td::InitialTreeContext context(problem, hbt_plan.get(), electrical,
                                             xs, ys, timing_price, can_move,
                                             f3dgr::pin3dMode() ? input_hpwl : 0.0);
        if (timing_price == 0.0)
            std::printf("    [pin3d-initial-tree] zero_setup_loss=1 timing_um_per_ps=0 constrained=%d reference_hpwl=%.9g\n",
                        problem.timing.constrained_endpoints, input_hpwl);
        auto prepared = f3dgr::td::prepareInitialTreeUnits(context);
        auto result = std::move(prepared.skipped);
        int rejected_restored = 0, rebuilt_sides = 0, verified_sides = 0;
        // Fixed component batch boundaries are independent of thread count.
        // Generation reads an immutable problem/plan and retained incumbents;
        // only the following serial admission/publication loop mutates them.
        constexpr std::size_t initial_batch_size = 128;
        double initial_generate_sec = 0.0, initial_admit_sec = 0.0;
        std::size_t initial_batches = 0, initial_candidates = 0, initial_peak_candidates = 0;
        int initial_workers = 1;
        std::size_t first_units = 0, first_routes = 0, first_fallbacks = 0;
        std::size_t first_donors = 0, first_legacy_fallbacks = 0;
        std::size_t first_rectilinear_checks = 0, first_diagonal_checks = 0;
        std::size_t first_typed_handoffs = 0;
        int first_diagonal_route = -1;
        double first_donor_sec = 0.0, first_materialize_sec = 0.0;
        std::size_t first_feedback_routes = 32;
        if (first_publication && std::getenv("MYGR_INITIAL_FEEDBACK_ROUTES")) {
            int requested = 0;
            if (!parse_mygr_env_int("MYGR_INITIAL_FEEDBACK_ROUTES", &requested) || requested <= 0)
                throw std::invalid_argument("MYGR_INITIAL_FEEDBACK_ROUTES must be a positive integer");
            first_feedback_routes = static_cast<std::size_t>(requested);
        }
        if (first_publication) {
            if (!first_schedule) throw std::logic_error("initial factory has no route schedule");
            // Fixed independently of worker count. A larger block changes the
            // frozen congestion image used for donor generation; every unit's
            // complete candidate pool and current-resource admission remain.
            const std::size_t feedback_routes = first_feedback_routes;
            const int threads = Lshape_route::rsmt_construction_thread_count();
            const char* team_setting=std::getenv("MYGR_INITIAL_PERSISTENT_TEAM");
            const bool persistent_team=team_setting && std::atoi(team_setting)!=0;
            const char* profile_setting=std::getenv("MYGR_INITIAL_WORK_PROFILE");
            const bool profile_work=profile_setting && std::atoi(profile_setting)!=0;
            struct PhaseWork {
                double task_sum=0,batch_longest_sum=0,longest=0;
                int longest_route=-1;
                void add(int route,double seconds,double& batch_longest) {
                    task_sum+=seconds;batch_longest=std::max(batch_longest,seconds);
                    if(seconds>longest){longest=seconds;longest_route=route;}
                }
                void report(const char* phase) const {
                    std::printf("    [initial-work-profile] phase=%s task_wall_sum_sec=%.6f batch_longest_sum_sec=%.6f slowest_route=%d slowest_sec=%.6f\n",
                        phase,task_sum,batch_longest_sum,longest_route,longest);
                }
            } donor_work,publish_work,candidate_work;
            f3dgr::JoinedTaskTeam initial_team;
            auto first_stage=[&] {
            std::vector<unsigned char> scheduled(routedb::nets.size(), 0), done(scheduled.size(), 0);
            for (int id : *first_schedule) {
                if (id < 0 || id >= int(scheduled.size()) || scheduled[id])
                    throw std::logic_error("initial factory route schedule is invalid");
                scheduled[id] = 1;
            }
            struct FirstJob {
                int route = -1;
                routedb::ProductionInitialTreeDonor donor;
                std::vector<std::vector<int>> selected;
                std::unique_ptr<routedb::net> staged;
                RsmtOverlayDeltaBuffer layer_delta;
                routedb::ProductionInitialTreeGeometryCheck geometry_check;
                std::exception_ptr failure;
                bool legacy = false;
                bool completed_geometry = false;
                double donor_seconds=0,publish_seconds=0;
            };
            auto donor_tree = [&](const routedb::ProductionInitialTreeDonor& donor) {
                PlanarTree tree;std::map<int,int> index;
                auto vertex = [&](int xy) {
                    const auto [it, inserted] = index.emplace(xy, int(tree.nodes.size()));
                    if (inserted) tree.nodes.push_back({XY_KEY_x(xy), XY_KEY_y(xy)});
                    return it->second;
                };
                for (int xy : donor.legal_pins) vertex(xy);
                for (int u=0;u+1<int(donor.graph.size());++u)
                    for (int v : donor.graph[u]) if (u<v) {
                        int a=vertex(donor.graph.back()[u]),b=vertex(donor.graph.back()[v]);
                        tree.edges.emplace_back(std::min(a,b),std::max(a,b));
                    }
                std::sort(tree.edges.begin(),tree.edges.end());
                return tree;
            };
            auto donor_image = [&](int route, const routedb::ProductionInitialTreeDonor& donor) {
                const auto& net=routedb::nets[route];
                TreeImage out{{-2,net.driver_pin,net.driver_pin_db_encoded}};
                for (int xy : donor.legal_pins) out.push_back({donor.context.die,xy,xy});
                for (int u=0;u+1<int(donor.graph.size());++u)
                    for (int v : donor.graph[u]) if (u<v) {
                        const int a=donor.graph.back()[u],b=donor.graph.back()[v];
                        out.push_back({donor.context.die,std::min(a,b),std::max(a,b)});
                    }
                std::sort(out.begin(),out.end());return out;
            };
            auto generate_donors = [&](std::vector<FirstJob>& jobs) {
                const double begin=elapsed_time();
                auto work=[&](std::size_t k) {
                    const double started=profile_work?elapsed_time():0;
                    try {
                        auto& job = jobs[k];
                        routedb::generateProductionInitialTreeDonor(routedb::nets[job.route],job.donor);
                        bool diagonal = false;
                        if (job.donor.valid) {
                            const auto& graph = job.donor.graph;
                            for (int u=0; !diagonal && u+1<int(graph.size()); ++u)
                                for (int v : graph[u]) if (u<v) {
                                    const int a=graph.back()[u], b=graph.back()[v];
                                    if (XY_KEY_x(a)!=XY_KEY_x(b) && XY_KEY_y(a)!=XY_KEY_y(b)) {
                                        diagonal=true; break;
                                    }
                                }
                        }
                        if (diagonal && job.donor.context.root_pos2d >= 0) {
                            auto tree = donor_tree(job.donor);
                            std::vector<f3dgr::td::InitialXY> pins;
                            for (int xy : job.donor.legal_pins)
                                pins.push_back({XY_KEY_x(xy),XY_KEY_y(xy)});
                            const int root = job.donor.context.root_pos2d;
                            job.completed_geometry = f3dgr::td::completeInitialIncumbentGeometry(
                                tree,pins,{XY_KEY_x(root),XY_KEY_y(root)},xs,ys);
                            if (job.completed_geometry) {
                                // Match the publisher's collinear representation
                                // before retaining/scoring/reporting the baseline.
                                const auto graph = encode_tree(tree);
                                if (!routedb::normalizeProductionInitialTreeGraph(
                                        graph,job.donor.legal_pins,job.donor.graph))
                                    throw std::logic_error("completed initial geometry is not a valid production tree");
                            }
                        }
                    }
                    catch (...) {jobs[k].failure=std::current_exception();}
                    if(profile_work) jobs[k].donor_seconds=elapsed_time()-started;
                };
                if(persistent_team) initial_team.forEach(jobs.size(),work);
                else {
#pragma omp parallel for schedule(dynamic) num_threads(threads) if(threads>1)
                    for (int k=0;k<int(jobs.size());++k) work(k);
                }
                for (const auto& job : jobs) if (job.failure) std::rethrow_exception(job.failure);
                for (const auto& job : jobs) first_donors+=job.donor.valid;
                for (const auto& job : jobs) if (job.completed_geometry)
                    std::printf("    [initial-incumbent-geometry] route=%d original=%d net=%s pins=%zu completion=coreflow_L_flip source=ca_slt scoring_and_publication=same_geometry\n",
                        job.route,job.donor.original_net_id,
                        db::nets.at(job.donor.original_net_id).name.c_str(),job.donor.legal_pins.size());
                if(profile_work) {
                    double longest=0;
                    for(const auto& job:jobs)donor_work.add(job.route,job.donor_seconds,longest);
                    donor_work.batch_longest_sum+=longest;
                }
                first_donor_sec+=elapsed_time()-begin;
            };
            auto prepare_and_publish = [&](std::vector<FirstJob>& jobs) {
                const double begin=elapsed_time();
                // Geometry/AP decisions are provisional until every metadata
                // slot succeeds. A failure aborts the epoch before any formal
                // route is installed or any Solution can be returned.
                auto work=[&](std::size_t k) {
                    auto& job=jobs[k];
                    const double started=profile_work?elapsed_time():0;
                    try {
                        job.staged=std::make_unique<routedb::net>(routedb::nets[job.route]);
                        ThreeDConstructionGlobalAccumulationGuard suppress_global(true);
                        if (job.legacy) {
                            ScopedRsmtOverlayDeltaCapture capture(&job.layer_delta);
                            job.staged->construct_rsmt();
                        } else {
                            if (!routedb::publishProductionInitialTree(*job.staged,job.donor,
                                    job.selected,job.layer_delta,false,
                                    routedb::ProductionInitialTreePublicationKind::GroupedHandoff))
                                throw std::logic_error("selected initial tree cannot be materialized");
                            if (runtime_checks && !routedb::validateProductionInitialTreePublication(routedb::nets[job.route],
                                    job.selected,*job.staged,job.geometry_check))
                                throw std::logic_error("initial publication mismatch: route="+std::to_string(job.route)+
                                    " original="+std::to_string(job.donor.original_net_id)+
                                    " mode="+job.geometry_check.mode+" failure="+job.geometry_check.failure+
                                    " selected_edges="+std::to_string(job.geometry_check.selected_edges)+
                                    " published_edges="+std::to_string(job.geometry_check.published_edges)+
                                    " diagonal_edges="+std::to_string(job.geometry_check.diagonal_edges));
                        }
                    } catch (...) {job.failure=std::current_exception();}
                    if(profile_work) job.publish_seconds=elapsed_time()-started;
                };
                if(persistent_team) initial_team.forEach(jobs.size(),work);
                else {
#pragma omp parallel for schedule(dynamic) num_threads(threads) if(threads>1)
                    for (int k=0;k<int(jobs.size());++k) work(k);
                }
                for (const auto& job : jobs) if(job.failure) std::rethrow_exception(job.failure);
                if(profile_work) {
                    double longest=0;
                    for(const auto& job:jobs)publish_work.add(job.route,job.publish_seconds,longest);
                    publish_work.batch_longest_sum+=longest;
                }
                // All candidate construction has joined. Physical-layer feedback
                // becomes visible only at this fixed route-feedback boundary.
                for (auto& job : jobs) {
                    if(runtime_checks && !job.legacy) {
                        if(job.geometry_check.diagonal_edges) {
                            ++first_diagonal_checks;
                            if(first_diagonal_route<0) {
                                first_diagonal_route=job.route;
                                std::printf("    [initial-tree-diagonal-check] route=%d original=%d selected_edges=%zu published_edges=%zu diagonal_edges=%zu mode=%s status=equal\n",
                                    job.route,job.donor.original_net_id,job.geometry_check.selected_edges,
                                    job.geometry_check.published_edges,job.geometry_check.diagonal_edges,job.geometry_check.mode);
                            }
                        } else ++first_rectilinear_checks;
                    }
                    routedb::nets[job.route]=std::move(*job.staged);
                    first_typed_handoffs += routedb::nets[job.route].initial_grouped_handoff_ready;
                    rsmt_merge_overlay_delta_host(job.layer_delta);
                    if(done[job.route]) throw std::logic_error("initial route published twice");
                    done[job.route]=1;++first_routes;
                    if(runtime_checks && !job.legacy) ++verified_sides;
                    if (capture_images && job.legacy) before_images[job.route]=image(routedb::nets[job.route]);
                    if (tree_report) {
                        const int original=routedb::nets[job.route].original_net_id;
                        publication_hashes[original]={image_hash(before_images[job.route]),
                                                     image_hash(image(routedb::nets[job.route]))};
                    }
                }
                first_materialize_sec+=elapsed_time()-begin;
            };
            auto install_geometry = [&](FirstJob& job) {
                RsmtOverlayDeltaBuffer addition;
                auto context=job.donor.context;context.layer=-1;
                {
                    ScopedRsmtOverlayDeltaCapture capture(&addition);
                    rsmt_snapshot_apply_topology_graph_delta_host(job.selected,context,1.0);
                }
                rsmt_merge_overlay_delta_host(addition);
            };
            std::size_t ordinal=0;
            while (ordinal<prepared.priority_order.size()) {
                struct UnitJobs {const f3dgr::td::InitialTreeUnit* unit;std::vector<int> slots;};
                std::vector<UnitJobs> plans;std::vector<FirstJob> jobs;
                while(ordinal<prepared.priority_order.size()) {
                    const auto& unit=prepared.units[prepared.priority_order[ordinal]];
                    std::vector<int> routes;bool supported=true;
                    for(int net : unit.record.nets) {
                        const auto& dbnet=db::nets[net];
                        if(dbnet.subnets.size()!=1) {supported=false;break;}
                        const int route=dbnet.subnets.front();
                        if(route<0 || route>=int(scheduled.size()) || !scheduled[route] || done[route] ||
                           Lshape_route::rsmt_net_needs_serial_resource_planning(route)) {supported=false;break;}
                        routes.push_back(route);
                    }
                    if(!supported) {++ordinal;++result.unsupported;continue;}
                    if(!jobs.empty() && jobs.size()+routes.size()>feedback_routes) break;
                    ++ordinal;UnitJobs plan{&unit,{}};
                    for(int route : routes) {plan.slots.push_back(int(jobs.size()));jobs.emplace_back();jobs.back().route=route;}
                    plans.push_back(std::move(plan));
                    if(jobs.size()>=feedback_routes) break;
                }
                if(jobs.empty()) continue;
                generate_donors(jobs);
                incumbents.clear();original_points.clear();
                std::vector<const f3dgr::td::InitialTreeUnit*> units;
                std::vector<UnitJobs> supported;
                for(auto& plan : plans) {
                    bool valid=true;for(int slot : plan.slots) valid=valid && jobs[slot].donor.valid;
                    for(int k=0;valid && k<int(plan.slots.size());++k) {
                        std::set<int> expected;
                        for(const auto& terminal : problem.nets[plan.unit->record.nets[k]].terminals) {
                            const auto& ap=terminal.access_points.at(std::max(0,terminal.preferred_access_point));
                            expected.insert(XY_KEY(ap.x,ap.y));
                        }
                        const auto& actual=jobs[plan.slots[k]].donor.legal_pins;
                        valid=expected==std::set<int>(actual.begin(),actual.end());
                    }
                    if(!valid) {++result.unsupported;continue;}
                    for(int k=0;k<int(plan.slots.size());++k) {
                        const int net=plan.unit->record.nets[k];auto& job=jobs[plan.slots[k]];
                        incumbents[net]=donor_tree(job.donor);
                        if(capture_images) before_images[job.route]=donor_image(job.route,job.donor);
                        for(const auto& terminal : problem.nets[net].terminals) {
                            const auto& ap=terminal.access_points.at(std::max(0,terminal.preferred_access_point));
                            original_points[net].push_back({ap.x,ap.y});
                        }
                    }
                    units.push_back(plan.unit);supported.push_back(std::move(plan));
                }
                const double generation_start=elapsed_time();int workers=1;
                auto pools=f3dgr::td::generateInitialTreeBatch(context,units,build_baseline,threads,&workers,
                    persistent_team?&initial_team:nullptr);
                initial_generate_sec+=elapsed_time()-generation_start;initial_workers=std::max(initial_workers,workers);
                if(profile_work) {
                    double longest=0;
                    for(std::size_t k=0;k<pools.size();++k)
                        candidate_work.add(units[k]->record.driver_net,pools[k].generation_wall_seconds,longest);
                    candidate_work.batch_longest_sum+=longest;
                }
                ++initial_batches;std::size_t candidates=0;
                for(const auto& pool : pools) candidates+=pool.candidates.size();
                initial_candidates+=candidates;initial_peak_candidates=std::max(initial_peak_candidates,candidates);
                const double admission_start=elapsed_time();
                for(int job_index=0;job_index<int(supported.size());++job_index) {
                    const auto& plan=supported[job_index];
                    std::vector<RsmtOverlayDeltaBuffer> restore;
                    for(int slot : plan.slots) restore.push_back(f3dgr::rsmt::inverseOverlayJournal(jobs[slot].donor.compact_reference));
                    struct SeedRestore {
                        std::vector<RsmtOverlayDeltaBuffer>& inverse;bool active=true;
                        ~SeedRestore(){if(active) for(const auto& delta:inverse) rsmt_merge_overlay_delta_host(delta);}
                    } seed_restore{restore};
                    for(int slot : plan.slots) rsmt_merge_overlay_delta_host(jobs[slot].donor.compact_reference);
                    trace_initial_pool(pools[job_index]);
                    const bool traced=trace_initial_unit(plan.unit->record.nets);
                    if (traced) if (const char* directory=std::getenv("MYGR_INITIAL_REPLAY_DIR")) {
                        std::filesystem::create_directories(directory);
                        const auto file=std::filesystem::path(directory)/
                            (std::to_string(plan.unit->record.driver_net)+".txt");
                        const bool written=f3dgr::td::writeInitialTreeReplay(
                            file.string(),context,pools[job_index]);
                        std::printf("    [initial-electrical-replay] driver_net=%d written=%d file=%s scope=ordinary_net\n",
                            plan.unit->record.driver_net,written,file.c_str());
                    }
                    auto decision=f3dgr::td::selectInitialTreeCandidates(std::move(pools[job_index]),
                        [&](const auto& net_ids,const auto& before,const auto& after,const auto& proposal) {
                            const bool accepted=admissible(net_ids,before,after,proposal);
                            if (traced) std::printf("    [initial-candidate-resource] driver_net=%d accepted=%d hbt_sites=%zu\n",
                                plan.unit->record.driver_net,accepted,proposal.sites.size());
                            return accepted;
                        },[&](const auto& net_ids,const auto& before,const auto& after,const auto& proposal) {
                            const double delta=resource_cost(net_ids,before,after,proposal);
                            if (traced) std::printf("    [initial-candidate-congestion] driver_net=%d delta_um=%.12g mode=%s\n",
                                plan.unit->record.driver_net,delta,initial_congestion.c_str());
                            return delta;
                        });
                    if (traced) std::printf("    [initial-candidate-selection] driver_net=%d accepted=%d pd_sides=%d resource_rejected=%d\n",
                        decision.record.driver_net,decision.record.accepted,decision.record.pd_sides,
                        decision.congestion_rejected);
                    if(decision.selected.size()!=plan.slots.size()) {
                        // Early boundary resolution failure is not a skipped net.
                        decision.selected.clear();decision.record.accepted=false;
                        for(int net : plan.unit->record.nets) decision.selected.push_back(incumbents.at(net));
                    }
                    if(decision.record.accepted) commit(decision.proposal);
                    for(int k=0;k<int(plan.slots.size());++k) {
                        auto& job=jobs[plan.slots[k]];job.selected=encode_tree(decision.selected[k]);
                        install_geometry(job);
                        if(decision.record.accepted) {replaced[job.route]=1;++rebuilt_sides;}
                    }
                    seed_restore.active=false;++first_units;
                    if(!decision.record.accepted) ++rejected_restored;
                    f3dgr::td::accumulateInitialTreeDecision(result,std::move(decision));
                }
                initial_admit_sec+=elapsed_time()-admission_start;
                std::vector<FirstJob> ready;
                for(auto& job : jobs) if(!job.selected.empty()) ready.push_back(std::move(job));
                prepare_and_publish(ready);
            }
            // Nets outside the scored component domain still receive exactly
            // one production construction. Ordinary die-local inputs reuse the
            // same pure CA/SLT donor; specialized legacy planners stay explicit.
            for(std::size_t begin=0;begin<first_schedule->size();begin+=feedback_routes) {
                std::vector<FirstJob> jobs;std::vector<int> serial;
                for(std::size_t i=begin;i<std::min(first_schedule->size(),begin+feedback_routes);++i) {
                    const int id=(*first_schedule)[i];if(done[id]) continue;
                    if(Lshape_route::rsmt_net_needs_serial_resource_planning(id)) {serial.push_back(id);continue;}
                    jobs.emplace_back();jobs.back().route=id;
                }
                generate_donors(jobs);
                for(auto& job : jobs) {
                    ++first_fallbacks;
                    if(job.donor.valid) {
                        if(capture_images) before_images[job.route]=donor_image(job.route,job.donor);
                        job.selected=job.donor.graph;
                        rsmt_merge_overlay_delta_host(job.donor.compact_reference);install_geometry(job);
                    } else {job.legacy=true;++first_legacy_fallbacks;}
                }
                prepare_and_publish(jobs);
                for(int id : serial) {
                    routedb::nets[id].construct_rsmt();done[id]=1;
                    ++first_routes;++first_fallbacks;++first_legacy_fallbacks;
                    if(capture_images) before_images[id]=image(routedb::nets[id]);
                }
            }
            for(int id : *first_schedule) if(!done[id]) throw std::logic_error("initial factory left an unpublished route");
            std::printf("    [initial-tree-once] schema=1 scheduled_routes=%zu published_routes=%zu production_constructs=%zu units=%zu fallback_routes=%zu legacy_fallback_routes=%zu donor_builds=%zu duplicate_publications=0 post_stage_refine=0 geometry_feedback=actual_seed_replaced layer_feedback=typed_deferred_full_fallback_once feedback_routes=%zu metadata=parallel_prepare_ordered_publish rectilinear_checks=%zu diagonal_checks=%zu donor_sec=%.6f materialize_sec=%.6f\n",
                first_schedule->size(),first_routes,first_routes,first_units,first_fallbacks,
                first_legacy_fallbacks,first_donors,feedback_routes,first_rectilinear_checks,first_diagonal_checks,
                first_donor_sec,first_materialize_sec);
            std::printf("    [initial-grouped-handoff] requested=%zu prepared=%zu full_initial=%zu prephysical_dp_skipped=%zu typed_layer_feedback=none paths=inherited_hybrid selected_topology=saved_for_explicit_fallback\n",
                first_schedule->size(),first_typed_handoffs,first_routes-first_typed_handoffs,
                first_typed_handoffs);
            };
            initial_team.run(persistent_team?threads:1,first_stage);
            if(profile_work) {
                donor_work.report("donor");publish_work.report("publication");
                candidate_work.report("candidate_driver_net");
            }
            std::printf("    [initial-task-team] enabled=%d workers=%d feedback_routes=%zu publication=caller_ordered batch_completion=joined\n",
                persistent_team,initial_team.workers(),feedback_routes);
        } else for (std::size_t batch = 0; batch < prepared.priority_order.size(); batch += initial_batch_size) {
            incumbents.clear(); original_points.clear();
            std::vector<const f3dgr::td::InitialTreeUnit*> batch_units;
            std::vector<std::vector<int>> batch_routes;
            const std::size_t end = std::min(batch + initial_batch_size, prepared.priority_order.size());
            for (std::size_t ordinal = batch; ordinal < end; ++ordinal) {
                const int unit_id = prepared.priority_order[ordinal];
                const auto& unit = prepared.units[unit_id];
                std::vector<int> route_ids;
                bool supported = true;
                for (int net : unit.record.nets) {
                    const auto& d = db::nets[net];
                    if (d.subnets.size() != 1) { supported = false; break; }
                    const int route_id = d.subnets.front();
                    const auto& n = routedb::nets[route_id];
                    // Serial/HBT-planning constructors have online side effects
                    // and do not own a deferred journal in the ordinary scheduler.
                    if (Lshape_route::rsmt_net_needs_serial_resource_planning(route_id) ||
                        n.die_local_problems.size() != 1 || !n.selected_hbt_edges.empty() ||
                        route_id >= int(journals.size()) || journals[route_id].reference_count > 1) {
                        supported = false; break;
                    }
                    std::set<int> expected, actual;
                    for (const auto& t : problem.nets[net].terminals) {
                        if (t.access_points.empty()) { supported = false; break; }
                        const auto& a = t.access_points.at(std::max(0,t.preferred_access_point));
                        original_points[net].push_back({a.x, a.y});
                        expected.insert(XY_KEY(a.x, a.y));
                    }
                    for (int encoded : n.pins) {
                        const auto a = IDX_decode(encoded);
                        actual.insert(XY_KEY(a.x, a.y));
                    }
                    if (!supported || actual != expected) { supported = false; break; }
                    auto baseline = read_tree(n);
                    if (baseline.nodes.empty() ||
                        (journals[route_id].reference_count == 0 && !baseline.edges.empty())) {
                        supported = false; break;
                    }
                    incumbents[net] = std::move(baseline);
                    route_ids.push_back(route_id);
                }
                if (!supported) { ++result.unsupported; continue; }
                batch_units.push_back(&unit); batch_routes.push_back(std::move(route_ids));
            }
            const double generation_start = elapsed_time();
            int workers = 1;
            auto pools = f3dgr::td::generateInitialTreeBatch(context, batch_units, build_baseline,
                Lshape_route::rsmt_construction_thread_count(), &workers);
            initial_generate_sec += elapsed_time() - generation_start;
            initial_workers = std::max(initial_workers, workers);
            ++initial_batches;
            std::size_t batch_candidates = 0;
            for (const auto& pool : pools) batch_candidates += pool.candidates.size();
            initial_candidates += batch_candidates;
            initial_peak_candidates = std::max(initial_peak_candidates, batch_candidates);
            const double admission_start = elapsed_time();
            for (std::size_t job = 0; job < batch_units.size(); ++job) {
                const auto& unit = *batch_units[job];
                const auto& route_ids = batch_routes[job];
                // Invert the complete, actually committed journals. Do not infer
                // old CA feedback from the final SLT geometry or rechoose its Ls.
                std::vector<RsmtOverlayDeltaBuffer> inverse;
                std::vector<std::vector<int>> original_overlay;
                for (int route_id : route_ids) {
                    inverse.push_back(f3dgr::rsmt::inverseOverlayJournal(journals[route_id]));
                    std::vector<int> values;
                    for (const auto& event : journals[route_id].events)
                        values.push_back(rsmt_overlay_values_for_kind_host(event.kind).at(event.index));
                    original_overlay.push_back(std::move(values));
                }
                for (const auto& delta : inverse) rsmt_merge_overlay_delta_host(delta);
                auto decision = f3dgr::td::admitInitialTreeCandidates(
                    std::move(pools[job]), admissible, commit, resource_cost);
                if (!decision.record.accepted) {
                    for (int route_id : route_ids) rsmt_merge_overlay_delta_host(journals[route_id]);
                    for (int k = 0; k < int(route_ids.size()); ++k) {
                        const auto& events = journals[route_ids[k]].events;
                        for (int i = 0; i < int(events.size()); ++i)
                            if (rsmt_overlay_values_for_kind_host(events[i].kind).at(events[i].index) != original_overlay[k][i])
                                throw std::logic_error("initial-tree rejection changed resource feedback");
                    }
                    ++rejected_restored;
                } else {
                    std::vector<RsmtOverlayDeltaBuffer> replacement(route_ids.size());
                    for (int k = 0; k < int(route_ids.size()); ++k) {
                        const int net = unit.record.nets[k], route_id = route_ids[k];
                        auto graph = encode_tree(decision.selected[k]);
                        f3dgr::td::initialTreeSeeds()[net] = graph;
                        {
                            ScopedRsmtOverlayDeltaCapture capture(&replacement[k]);
                            // The original compact reference was captured while
                            // production CA read its own frozen background. Keep
                            // those exact signed events, including diagonal Ls.
                            replacement[k].events = journals[route_id].reference_events;
                            CongestionAwareSteinerContext ctx;
                            ctx.die = routedb::nets[route_id].die_local_problems.front().die;
                            ctx.layer = journals[route_id].reference_layer;
                            if (ctx.layer < 0) {
                                std::map<int, std::set<int>> pins_by_layer;
                                for (int encoded : routedb::nets[route_id].pins) {
                                    const auto pin = IDX_decode(encoded);
                                    pins_by_layer[pin.l].insert(XY_KEY(pin.x, pin.y));
                                }
                                std::size_t best_count = 0;
                                for (const auto& [layer, points] : pins_by_layer)
                                    if (points.size() >= best_count) {
                                        ctx.layer = layer; best_count = points.size();
                                    }
                            }
                            ctx.use_abstract_pressure = true;
                            rsmt_snapshot_apply_topology_graph_delta_host(graph, ctx, 1.0);
                            ThreeDConstructionGlobalAccumulationGuard suppress_global(true);
                            routedb::nets[route_id].construct_rsmt();
                        }
                        replacement[k].reference_events = journals[route_id].reference_events;
                        replacement[k].reference_count = journals[route_id].reference_count;
                        replacement[k].reference_layer = journals[route_id].reference_layer;
                        if (runtime_checks) {
                            const auto actual = read_tree(routedb::nets[route_id]);
                            using namespace f3dgr::td::initial_tree_congestion_detail;
                            Union selected_union, published_union;
                            const int die = routedb::nets[route_id].die_local_problems.front().die;
                            if (!collect({die}, {decision.selected[k]}, MAX_X, MAX_Y, selected_union) ||
                                !collect({die}, {actual}, MAX_X, MAX_Y, published_union) || selected_union != published_union)
                                throw std::logic_error("initial-tree publication differs from evaluated geometry");
                            ++verified_sides;
                        }
                        replaced[route_id] = true;
                        ++rebuilt_sides;
                    }
                    // Both sides read the same released background. Publish their
                    // new topology and layer journals only after both are built.
                    for (int k = 0; k < int(route_ids.size()); ++k) {
                        rsmt_merge_overlay_delta_host(replacement[k]);
                        journals[route_ids[k]] = std::move(replacement[k]);
                    }
                }
                if (tree_report) for (int k = 0; k < int(route_ids.size()); ++k) {
                    const int id = route_ids[k];
                    publication_hashes[unit.record.nets[k]] =
                        {image_hash(before_images[id]), image_hash(image(routedb::nets[id]))};
                }
                f3dgr::td::accumulateInitialTreeDecision(result, std::move(decision));
            }
            initial_admit_sec += elapsed_time() - admission_start;
        }
        std::printf("    [initial-tree-parallel] batch_size=%zu batches=%zu workers=%d candidates=%zu peak_batch_candidates=%zu generation_sec=%.6f admission_publication_sec=%.6f serial_score_evaluations=0 moved_baseline=coreflow_alpha0 retained_baseline=%s schedule=frozen_generation_serial_current_resource_commit\n",
            first_publication?first_feedback_routes:initial_batch_size, initial_batches, initial_workers, initial_candidates,
            initial_peak_candidates, initial_generate_sec, initial_admit_sec,
            first_publication?"unpublished_ca_slt":"production_ca_slt");
        int preserved = 0;
        for (int i = 0; i < int(routedb::nets.size()); ++i) if (!replaced[i]) {
            if (runtime_checks && image(routedb::nets[i]) != before_images[i])
                throw std::logic_error("unselected production initial tree changed");
            ++preserved;
        }
        if (rsmt_tc_host()) {   // reshaped trees are incumbents: this says how many gated routes kept theirs vs took a coreflow tree
            const auto& gate = rsmt_tc_gate_host();
            long long kept = 0, swapped = 0;
            for (int i = 0; i < int(routedb::nets.size()); ++i) {
                const int o = routedb::nets[i].original_net_id;
                if (o < 0 || o >= int(gate.size()) || !(gate[o] > 0.0)) continue;
                ++(replaced[i] ? swapped : kept);
            }
            std::printf("    [rsmt-tc-keep] gated_routes_incumbent_kept=%lld gated_routes_replaced=%lld\n", kept, swapped);
        }
        graph::rebuild_three_d_report_counters_from_nets_cpu();
        std::printf("    [initial-tree-publication] baseline=%s background=%s preserved_sides=%d rebuilt_sides=%d verified_sides=%d rejected_units_restored=%d checks=%s\n",
                    first_publication?"unpublished_ca_slt":"retained_stage1_tree",
                    first_publication?"actual_component_seed_released":"unit_old_journal_released",
                    preserved, rebuilt_sides, verified_sides, rejected_restored, runtime_checks ? "passed" : "disabled");
        double wire0=0.0,wire1=0.0,loss0=0.0,loss1=0.0;
        for(const auto& r:result.records) {wire0+=r.wire_before;wire1+=r.wire_after;loss0+=r.loss_before;loss1+=r.loss_after;}
        std::printf("    [initial-tree-criticality] mode=%s key=%s normalization=negative_net_rank_squared\n",
                    f3dgr::timing::initialCriticalityRankMode().c_str(),
                    f3dgr::timing::initialCriticalityRankMode()=="wns" ? "driver_wns" : "1000*driver_wns+driver_tns");
        std::printf("    [initial-tree-coreflow3d] local=%d cut=%d missing_timing=%d unsupported=%d failed=%d moved=%d pd_sides=%d seeds=%zu wire_before_um=%.6f wire_after_um=%.6f loss_before_ps=%.6f loss_after_ps=%.6f timing_um_per_ps=%.9g seconds=%.3f criticality=configured_driver_rank_squared objective=whole_logical_net_wire_plus_weighted_rc count_delta=0\n",
            result.local,result.cut,result.missing_timing,result.unsupported,result.failed,result.moved,result.pd_sides,result.seeds.size(),
            wire0,wire1,loss0,loss1,timing_price,elapsed_time()-planner_started);
        std::printf("    [initial-tree-incumbent] baseline=%s snapshot=%s congestion=%s accepted_units=%d rejected_proposals=%d accepted_seeds=%zu\n",
            first_publication?"unpublished_production_ca_rsmt_slt":"retained_production_ca_rsmt_slt",
            first_publication?"actual_component_seed_released":"unit_old_journal_released",
            initial_congestion.c_str(),
            result.accepted, result.congestion_rejected, result.seeds.size());
        std::printf("    [initial-tree-ceff] modelled_units=%d linear_units=%d failed_baselines=%d failed_candidates=%d model=real_source_cell_arc_RF_max slew_price=whole_logical_net_once candidate_fallback=0 baseline_failure=retain_production_seed\n",
            result.ceff_units,result.linear_units,result.ceff_failed_baselines,result.ceff_failed_candidates);
        long long score_evaluations = 0, score_cache_hits = 0;
        long long pd_builds = 0, pd_cache_hits = 0;
        long long baseline_builds = 0, baseline_cache_hits = 0;
        long long ceff_alternative_builds = 0;
        int reduced_search_units=0;
        for (const auto& record : result.records) {
            reduced_search_units+=record.reduced_search;
            score_evaluations += record.score_evaluations;
            score_cache_hits += record.score_cache_hits;
            pd_builds += record.pd_builds;
            pd_cache_hits += record.pd_cache_hits;
            baseline_builds += record.baseline_builds;
            baseline_cache_hits += record.baseline_cache_hits;
            ceff_alternative_builds += record.ceff_alternative_builds;
        }
        if (f3dgr::td::treeCacheOn() && f3dgr::diagnostics::componentProfile())
            std::printf("    [tree-cache] lookups=%lld hits=%lld builds=%lld build_sec=%.3f scope=shared_pd_across_units key=alpha+refine+root+pins\n",
                f3dgr::td::tree_cache_lookups.load(), f3dgr::td::tree_cache_hits.load(),
                f3dgr::td::tree_cache_builds.load(), f3dgr::td::tree_cache_build_ns.load() * 1e-9);
        std::printf("    [initial-tree-work] score_evaluations=%lld score_cache_hits=%lld pd_builds=%lld pd_cache_hits=%lld baseline_builds=%lld baseline_cache_hits=%lld scope=unit_frozen_inputs\n",
            score_evaluations, score_cache_hits, pd_builds, pd_cache_hits, baseline_builds, baseline_cache_hits);
        if(f3dgr::td::initialCeffAlternativeEnabled())
            std::printf("    [initial-tree-ceff-alternative] builds=%lld alpha=0.01 trigger=valid_incumbent_primary_solve_nonconverged scope=ordinary_net acceptance=unchanged_complete_J\n",ceff_alternative_builds);
        if(f3dgr::search_budget::enabled())
            std::printf("    [selective-initial] rich_units=%zu reduced_units=%d electrical_acceptance=complete_logical_net high_fanout_and_mandatory_hbt=full_domain\n",
                        result.records.size()-reduced_search_units,reduced_search_units);
        std::map<std::string,int> export_status;
        for(const auto& r:result.records) ++export_status[electrical.at(r.driver_net).driver_ceff_status];
        for(const auto& [status,count]:export_status)
            std::printf("    [initial-tree-model-export] status=%s units=%d\n",status.c_str(),count);
        if(const char* path=std::getenv("MYGR_INITIAL_TREE_REPORT")) {
            std::ofstream report(path);
            if(!report)throw std::runtime_error("cannot write initial-tree report");
            report<<"nets\tdriver_net\tdriver_terminal\ttc\talpha\tsites\tcandidates\tpd_sides\tmoved\twire_before_um\twire_after_um\tloss_before_ps\tloss_after_ps\tmax_delay_before_ps\tmax_delay_after_ps\tmax_stretch_before\tmax_stretch_after\taccepted\tnet_names\tincumbent_hashes\tpublished_hashes\tdriver_model\tceff_failed_candidates\tceff_before_ff\tceff_after_ff\tdriver_loss_before_ps\tdriver_loss_after_ps\tdriver_slew_before_ps\tdriver_slew_after_ps\tdriver_ceff_status\tdriver_ceff_failure_pin\tdriver_ceff_failure_pin_name\tdriver_ceff_detail\n";
            report<<std::setprecision(12);
            const auto tsv_field=[](std::string value) {
                for(char& c:value) if(c=='\t' || c=='\r' || c=='\n') c=' ';
                return value;
            };
            for(const auto& r:result.records) {
                for(int k=0;k<int(r.nets.size());++k)report<<(k?",":"")<<r.nets[k];
                report<<'\t'<<r.driver_net<<'\t'<<r.driver_terminal<<'\t'<<r.criticality<<'\t'<<r.alpha<<'\t'<<r.sites<<'\t'<<r.candidates<<'\t'<<r.pd_sides<<'\t'<<r.moved
                    <<'\t'<<r.wire_before<<'\t'<<r.wire_after<<'\t'<<r.loss_before<<'\t'<<r.loss_after<<'\t'<<r.max_delay_before<<'\t'<<r.max_delay_after<<'\t'<<r.max_stretch_before<<'\t'<<r.max_stretch_after<<'\t'<<r.accepted<<'\t';
                for (int k=0;k<int(r.nets.size());++k) report<<(k?",":"")<<problem.nets[r.nets[k]].name;
                report<<'\t';
                for (int k=0;k<int(r.nets.size());++k) report<<(k?",":"")<<publication_hashes.at(r.nets[k]).first;
                report<<'\t';
                for (int k=0;k<int(r.nets.size());++k) report<<(k?",":"")<<publication_hashes.at(r.nets[k]).second;
                report<<'\t'<<(r.driver_ceff?"ceff_nldm":"linear")<<'\t'<<r.ceff_failed_candidates
                    <<'\t'<<r.ceff_before<<'\t'<<r.ceff_after
                    <<'\t'<<r.driver_loss_before<<'\t'<<r.driver_loss_after
                    <<'\t'<<r.driver_slew_before<<'\t'<<r.driver_slew_after;
                const auto& diagnostic=electrical.at(r.driver_net);
                const int pin=diagnostic.driver_ceff_failure_pin;
                report<<'\t'<<tsv_field(diagnostic.driver_ceff_status)<<'\t'<<pin<<'\t'
                    <<(pin>=0 && pin<int(problem.timing.pins.size())?
                        tsv_field(problem.timing.pins[pin].name):std::string{})
                    <<'\t'<<tsv_field(diagnostic.driver_ceff_detail)<<'\n';
            }
        }
        };
        if(first_publication) {
            active_initial_tree_constructor=[initial_tree_stage](const std::vector<int>& schedule) mutable {
                std::vector<RsmtOverlayDeltaBuffer> unused;
                initial_tree_stage(unused,&schedule);
            };
        } else {
            active_initial_tree_planner=[initial_tree_stage](std::vector<RsmtOverlayDeltaBuffer>& journals) mutable {
                initial_tree_stage(journals,nullptr);
            };
        }
        std::printf("    [initial-tree-coreflow3d] deferred_until=%s setup_seconds=%.3f\n",
            first_publication?"seeded_resource_snapshot_before_first_construction":"production_stage1_trees_and_journals",
            elapsed_time()-started);
    }

    if(initial_hbt_dp && hbt_plan) {
        const double started=elapsed_time();
        // my_flute uses canonical XY encoding even for a pre-route tree.
        // Establish its scalar grid dimensions before the first encode or
        // decode; resource arrays are still built later by the normal flow.
        routedb::X=problem.x_grids;
        routedb::Y=problem.y_grids;
        routedb::MAX_Y=f3dgr::hbt_relocation::initialTreeGridStride(problem);
        const auto result=hbt_plan->initializeTreePositions([&](int net) {
            f3dgr::hbt_relocation::InitialPlanarTree out;
            std::unordered_set<int> terminals;
            for(const auto& t:problem.nets[net].terminals) {
                const auto& a=t.access_points.at(t.preferred_access_point>=0?t.preferred_access_point:0);
                terminals.insert(XY_KEY(a.x,a.y));
            }
            if(terminals.size()==1) {
                const int p=*terminals.begin();out.nodes.push_back({XY_KEY_x(p),XY_KEY_y(p)});return out;
            }
            if(terminals.empty())return out;
            const auto graph=my_flute(terminals);
            for(int p:graph.back())out.nodes.push_back({XY_KEY_x(p),XY_KEY_y(p)});
            for(int v=0;v+1<int(graph.size());++v)for(int w:graph[v])if(v<w)out.edges.emplace_back(v,w);
            return out;
        });
        for(const auto& [net,tree]:result.seeds) {
            std::vector<std::vector<int>> graph(tree.nodes.size()+1);
            for(auto [v,w]:tree.edges) {graph[v].push_back(w);graph[w].push_back(v);}
            for(auto p:tree.nodes)graph.back().push_back(XY_KEY(p[0],p[1]));
            f3dgr::td::initialTreeSeeds()[net]=std::move(graph);
        }
        // No routing resources exist yet. Reload both boundary APs and the
        // occupancy image once, before the usual build_routing_database().
        if(result.moved)loadProblemIntoRoutingDatabase(problem);
        std::printf("    [input-hbt-dp] supported=%d unsupported=%d optimized=%d moved=%d seeds=%zu pairs=%zu wire_before_um=%.6f wire_after_um=%.6f seconds=%.3f objective=two_side_tree_wirelength count_delta=0\n",
            result.supported,result.unsupported,result.optimized,result.moved,result.seeds.size(),result.pairs,
            result.wire_before_um,result.wire_after_um,elapsed_time()-started);
    }

    OUTPUT_FILE_PATH.clear();
    out_segments_file = std::fopen("/dev/null", "w");
    if (out_segments_file == nullptr) {
        throw std::runtime_error("cannot open the embedded route sink");
    }
    api::beginSolutionCapture();
    try {
        if (f3dgr::pin3dMode() && !f3dgr::pin3dNoSharing()) pin3d_problem=&problem;
        route();
        pin3d_problem=nullptr;
        std::fclose(out_segments_file);
        out_segments_file = nullptr;
        api::Solution solution = api::endSolutionCapture();
        if (f3dgr::pin3dMode() && f3dgr::routing_flow::timing3d()) {
            for (size_t i = 0; i < db::nets.size(); ++i) {
                const auto& net = db::nets[i];
                if (!net.isLocal() || !net.extra_routes.empty() || net.input_is_presplit)
                    continue;
                const auto& terminals = problem.nets.at(i).terminals;
                if (std::any_of(terminals.begin(), terminals.end(),
                                [](const Terminal& t) { return t.is_hbt_boundary; }))
                    continue;
                const auto ap = layer_index::decode_node(net.pins.front(), db::X, db::Y);
                solution.local_points.emplace_back(
                    static_cast<int>(i), api::GridPoint{ap.z + 1, ap.x, ap.y});
            }
        }
        if (hbt_plan) solution.existing_hbt_moves=hbt_plan->moves();
        if (f3dgr::pin3dNoSharing()) {
            for (const auto& net : solution.nets)
                if (!net.hbts.empty() || net.sharing_mode != api::SharingMode::SameDie)
                    throw std::logic_error("Pin3D forbids extra HBTs and metal sharing");
            std::printf("    [pin3d-hbt] mandatory=%zu moved=%zu added=0 sharing=off\n",
                        problem.existing_hbts.size(), solution.existing_hbt_moves.size());
        }
        if (f3dgr::stage_trace::trace.active()) {
            std::map<int,f3dgr::stage_trace::Image> images;
            for(const auto& net:solution.nets)for(const auto& subnet:net.subnets)
                for(const auto& segment:subnet.segments) {
                    const auto& a=segment.begin;const auto& b=segment.end;
                    if(a.layer!=b.layer || a.layer<1 ||
                       a.layer>int(problem.three_d.layer_to_die.size()))continue;
                    f3dgr::stage_trace::add(images[net.original_net_id],
                        problem.three_d.layer_to_die[a.layer-1],a.x,a.y,b.x,b.y);
                }
            f3dgr::stage_trace::trace.record("physical",std::move(images));
        }
        // MYGR_TA_CF2=1 (10-29, notes/gap_ta_coreflow_1029.md): TA1D pricing + priority nets + guide runs keyed on the
        // routed trunk cells (fix: TA1D keyed them on the planned track, so every moved trunk was dropped as no_match).
        const bool ta_cf2_r2 = mygr_env_flag_enabled("MYGR_TA_CF2_R2");  // r2 = CF2 + value/window/congestion filters
        // MYGR_TA_PANEL=1 (10-30, notes/investigate/change2_ta_1030.md; implies CF2 pricing, no narrowing): CoreFlow 3.5
        // panel-relaxed re-assignment, the one TA output DRT keeps, for every data-negative net ranked on data sinks.
        const bool ta_panel = mygr_env_flag_enabled("MYGR_TA_PANEL");
        const bool ta_cf2 = mygr_env_flag_enabled("MYGR_TA_CF2") || ta_cf2_r2 || ta_panel;
        const bool ta1d_enabled = mygr_env_flag_enabled("MYGR_TA1D") || ta_cf2;
        const char* track_report = std::getenv("MYGR_TRACK_PLAN_REPORT");
        const char* track_input_report = std::getenv("MYGR_TRACK_PLAN_INPUT_REPORT");
        const char* ta_guide_requested = std::getenv("MYGR_TA_GUIDE");
        const bool track_solve_requested = ta1d_enabled ||
            (ta_guide_requested && ta_guide_requested[0] == '1') ||
            (track_report && *track_report) ||
            mygr_env_flag_enabled("MYGR_TRACK_PLAN_STATS");
        const bool track_input_requested = track_solve_requested ||
            (track_input_report && *track_input_report);
        if (f3dgr::routing_flow::timing3d() && !track_input_requested)
            printf("    [timing3d-track-plan] skipped=no_consumer\n");
        if (f3dgr::routing_flow::timing3d() && track_input_requested) {
            const double started = elapsed_time();
            auto bundle = f3dgr::track_plan::makeTrackPlanningInput(
                problem, solution, db::x_grid_center, db::y_grid_center,
                db::x_grid_len, db::y_grid_len);
            const double input_finished = elapsed_time();
            f3dgr::track_plan::Config config;
            config.via_cost_um = f3dgr::routing_objective::config().via_um;
            // GCell geometry exactly as the guide writer (reporting.hpp grid_box_low/high).
            auto make_guide_ctx = [&problem]() {
                f3dgr::GuideWriteContext gctx;
                for (const auto& layer : problem.layers) gctx.layer_names.push_back(layer.name);
                auto edges = [](const std::vector<int>& centers, const std::vector<int>& len,
                                const std::vector<int>& edge_len, int origin,
                                std::vector<int>& lo, std::vector<int>& hi, std::vector<int>& mid) {
                    for (int i = 0; i < static_cast<int>(centers.size()); ++i) {
                        int l = i < static_cast<int>(len.size()) && len[i] > 0 ? len[i]
                              : (i < static_cast<int>(edge_len.size()) && edge_len[i] > 0 ? edge_len[i]
                              : (!edge_len.empty() ? edge_len.back() : 1));
                        lo.push_back(origin + centers[i] - l / 2); hi.push_back(lo.back() + l);
                        mid.push_back(origin + centers[i]);
                    }
                };
                edges(db::x_grid_center, db::x_grid_len, db::x_edge_len, problem.grid_origin_x_dbu,
                      gctx.x_lo, gctx.x_hi, gctx.x_center);
                edges(db::y_grid_center, db::y_grid_len, db::y_edge_len, problem.grid_origin_y_dbu,
                      gctx.y_lo, gctx.y_hi, gctx.y_center);
                gctx.valid = true;
                return gctx;
            };
            // MYGR_TA1D=1 (10-29; notes/today_code_guide_ta_1029.md): CoreFlow sec 3.5 1D track
            // assignment (per panel, nets by criticality high->low, trunks in reverse BFS sink->driver,
            // all inside track_plan::plan) with Eq.(3)'s connector wirelength replaced, for the top-tc
            // nets, by the whole-net Elmore change of the realised trial connectors:
            //   dE_ps = dE/dR [ps/ohm] * R_conn [ohm] + dE/dC [ps/fF] * C_conn [fF]
            // with the sensitivities of the trunk's routed edge in the owner's full RC tree (so a long
            // jog on a shared trunk costs more than on a leaf branch). Coupling C = 0 (probe_ta_coupling),
            // so a same-layer track move changes only connectors (length, vias, layer of the jogs).
            // Usage keeps usage_weight dominance. Default off: config unchanged.
            std::set<int> ta1d_nets;
            long long ta1d_unpriced = 0;
            const f3dgr::GuideWriteContext ta1d_ctx = ta1d_enabled ? make_guide_ctx() : f3dgr::GuideWriteContext{};
            if (ta1d_enabled) {  // entry counter (MYGR_TA1D only): rc_priced=0 means every trunk is unpriced (no-op)
                const auto& o = f3dgr::timing::timingOwner();
                printf("    [ta1d-entry] bound=%d elec_ok=%d rc_priced=%d bundle_nets=%zu bundle_reason=%s\n",
                    o.bound() ? 1 : 0, o.electricalOkNets(), o.rcPricedNets(), bundle.input.nets.size(),
                    bundle.reason.empty() ? "ok" : bundle.reason.c_str());
                fflush(stdout);
            }
            // MYGR_TA_CF2 priority nets: names in MYGR_DOMINANT_NETS (same match as the S1 [touch] line). Their plan criticality is raised to max+1 so CoreFlow's tc order visits them first in every panel and
            // the top-tc cut always keeps them (side effect: their occupancy weight (1+tc) rises by <= 1). Off: no change.
            std::vector<std::string> cf2_dom;
            if (const char* d = std::getenv("MYGR_DOMINANT_NETS"); ta_cf2 && d != nullptr) {
                std::string t;
                for (char ch : std::string(d) + ",") { if (ch == ',') { if (!t.empty()) cf2_dom.push_back(t); t.clear(); } else if (ch != ' ') t += ch; }
            }
            const auto cf2_is_dominant = [&cf2_dom](const std::string& nm) {
                for (const auto& tok : cf2_dom)
                    if (nm == tok || (nm.size() > tok.size() && nm.compare(nm.size() - tok.size(), tok.size(), tok) == 0 &&
                                      (nm[nm.size() - tok.size() - 1] == '.' || nm[nm.size() - tok.size() - 1] == '/'))) return true;
                return false;
            };
            std::set<std::string> cf2_priority;  // net names
            if (ta_cf2 && bundle.reason.empty()) {
                double max_crit = 0.0;
                for (const auto& n : bundle.input.nets) max_crit = std::max(max_crit, n.criticality);
                std::set<int> bump;
                for (const auto& id : bundle.identities)
                    if (cf2_is_dominant(id.name)) { bump.insert(id.plan_net); cf2_priority.insert(id.name); }
                for (auto& n : bundle.input.nets) if (bump.count(n.id)) n.criticality = max_crit + 1.0;
            }
            // MYGR_TA_PANEL: criticality = CoreFlow rank over sink pins only, recovery pins out (U1, U9). Driver slack is not
            // read: it carries the worst path through the net, recovery included. 0 for nets with no negative data sink.
            long long panel_ranked = 0, panel_async = 0;
            if (ta_panel && bundle.reason.empty()) {
                namespace gw = f3dgr::track_plan::guide_writeback;
                std::vector<double> sev(problem.nets.size(), 0.0), ranks;
                for (std::size_t i = 0; i < problem.nets.size(); ++i) {
                    for (const auto& t : problem.nets[i].terminals) {
                        if (t.is_driver || t.is_hbt_boundary || !std::isfinite(t.slack)) continue;
                        if (gw::asyncSinkName(t.name)) { panel_async += t.slack < 0.0 ? 1 : 0; continue; }
                        sev[i] = std::max(sev[i], -t.slack);
                    }
                    if (sev[i] > 0.0) ranks.push_back(sev[i]);
                }
                std::sort(ranks.begin(), ranks.end());
                panel_ranked = static_cast<long long>(ranks.size());
                std::map<int, int> orig;
                for (const auto& id : bundle.identities) orig[id.plan_net] = id.original_net;
                for (auto& n : bundle.input.nets) {
                    const double s = sev[orig.at(n.id)];
                    const double r = s > 0.0 ? static_cast<double>(std::upper_bound(ranks.begin(), ranks.end(), s) - ranks.begin()) / ranks.size() : 0.0;
                    n.criticality = r * r;
                }
            }
            if (ta1d_enabled && bundle.reason.empty()) {
                const char* top_env = std::getenv("MYGR_TA1D_TOP");
                // MYGR_TA_PANEL 1.0: a kept move only shortens wire on a free track, so no rank cut [M U shapes spread: top 1% of nets hold 7%].
                const double top = ta_panel ? 1.0 : top_env && *top_env ? std::atof(top_env) : 0.05;  // guessed, flagged in note
                std::vector<std::pair<double, int>> ranked;
                for (const auto& n : bundle.input.nets) if (n.criticality > 0.0) ranked.push_back({n.criticality, n.id});
                std::stable_sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
                ranked.resize(std::min(ranked.size(), static_cast<std::size_t>(
                    std::ceil(std::max(0.0, std::min(1.0, top)) * ranked.size()))));
                std::map<int, int> original;
                for (const auto& id : bundle.identities) original[id.plan_net] = id.original_net;
                const auto index_of = [](const std::vector<int>& centers, int v) {
                    const auto it = std::lower_bound(centers.begin(), centers.end(), v);
                    return it != centers.end() && *it == v ? static_cast<int>(it - centers.begin()) : -1;
                };
                std::map<int, const f3dgr::track_plan::Net*> by_id;
                for (const auto& n : bundle.input.nets) by_id[n.id] = &n;
                const auto& owner = f3dgr::timing::timingOwner();
                for (const auto& [crit, id] : ranked) {
                    const auto o = original.find(id);
                    if (o == original.end()) continue;
                    ta1d_nets.insert(id);
                    for (const auto& t : by_id[id]->trunks) {
                        const int x0 = index_of(ta1d_ctx.x_center, t.from.x_dbu), x1 = index_of(ta1d_ctx.x_center, t.to.x_dbu);
                        const int y0 = index_of(ta1d_ctx.y_center, t.from.y_dbu), y1 = index_of(ta1d_ctx.y_center, t.to.y_dbu);
                        double r = 0.0, c = 0.0;
                        if (x0 < 0 || x1 < 0 || y0 < 0 || y1 < 0 ||
                            !owner.trunkElmorePrices(o->second, t.layer, x0, y0, x1, y1, r, c)) { ++ta1d_unpriced; continue; }
                        config.trunk_prices[{id, t.id}] = {r, c};
                    }
                }
            }
            // Input-only archives need the input and pricing configuration,
            // but do not consume an assignment. CF3 uses its own native plan.
            if (track_solve_requested) {
                auto planned = bundle.reason.empty()
                    ? f3dgr::track_plan::plan(bundle.input, config)
                    : f3dgr::track_plan::Result{};
                const double planning_finished = elapsed_time();
                int supported = 0, unsupported = static_cast<int>(bundle.skipped.size());
                long long vias = 0;
                double wire_um = 0.0, access_um = 0.0, overlap_um = 0.0;
                for (const auto& net : planned.nets) {
                    if (!net.valid) { ++unsupported; continue; }
                    ++supported; vias += net.via_count;
                    wire_um += net.wire_um; access_um += net.access_wire_um;
                    overlap_um += net.overlap_um;
                }
                const char* report = std::getenv("MYGR_TRACK_PLAN_REPORT");
                const double reporting_started = elapsed_time();
                if (report != nullptr && *report != '\0' &&
                    !f3dgr::track_plan::writeTrackPlanReport(bundle, planned, report))
                    throw std::runtime_error("cannot write timing3d track planning report");
                printf("    [timing3d-track-plan] valid=%d subnets=%d unsupported=%d trunks=%zu connections=%zu wire_um=%.6f access_wire_um=%.6f vias=%lld overlap_um=%.6f seconds=%.3f reason=%s scope=grt_track_and_connector_estimate report=%s\n",
                    planned.valid && bundle.reason.empty(), supported, unsupported,
                    planned.assignments.size(), planned.connections.size(), wire_um,
                    access_um, vias, overlap_um, elapsed_time()-started,
                    bundle.reason.empty() ? planned.reason.c_str() : bundle.reason.c_str(),
                    report && *report ? report : "none");
                printf("    [timing3d-track-runtime] input_seconds=%.6f planning_seconds=%.6f summary_seconds=%.6f report_seconds=%.6f\n",
                    input_finished-started, planning_finished-input_finished,
                    reporting_started-planning_finished, elapsed_time()-reporting_started);
                // MYGR_TA_GUIDE=1: write the planned track windows to the sidecar
                // MYGR_TA_GUIDE_PLAN; contest/scripts/ta_guide_apply.py applies it to
                // route.guide (written later by OpenROAD write_guides). Default off.
                if (const char* ta_guide = std::getenv("MYGR_TA_GUIDE"); !ta_cf2 && ta_guide != nullptr && ta_guide[0] == '1') {
                    namespace gw = f3dgr::track_plan::guide_writeback;
                    gw::Stats gs;
                    std::string guide_error = bundle.reason.empty() && planned.valid ? "" : "plan_invalid";
                    const char* plan_path = std::getenv("MYGR_TA_GUIDE_PLAN");
                    if (guide_error.empty() && (plan_path == nullptr || *plan_path == '\0')) guide_error = "no_plan_path";
                    size_t runs = 0;
                    if (guide_error.empty()) {
                        const f3dgr::GuideWriteContext gctx = make_guide_ctx();
                        int win = 1;
                        if (const char* w = std::getenv("MYGR_TA_GUIDE_WIN")) win = std::max(1, std::atoi(w));
                        const auto planned_runs = gw::collectRuns(bundle, planned, solution, gctx, win, gs);
                        runs = planned_runs.size();
                        gw::writeRuns(plan_path, planned_runs, &guide_error);
                    }
                    printf("    [ta-guide] segments=%lld relayered=%lld runs=%zu trunks_narrowed=%lld cells_narrowed=%lld cells_shared=%lld no_interior=%lld no_match=%lld outside_cell=%lld plan=%s status=%s (boxes_changed/disconnected: see ta_guide_apply.py)\n",
                        gs.segments, gs.relayered, runs, gs.trunks_narrowed, gs.cells_narrowed, gs.cells_shared,
                        gs.no_interior, gs.no_match, gs.outside_cell, plan_path ? plan_path : "none",
                        guide_error.empty() ? "ok" : guide_error.c_str());
                }
                if (ta1d_enabled) {  // MYGR_TA1D output: narrowed guide windows of the priced nets only
                    namespace gw = f3dgr::track_plan::guide_writeback;
                    gw::Stats gs;
                    f3dgr::track_plan::Result kept;
                    kept.valid = planned.valid;
                    std::set<std::tuple<int, int, int>> panels;
                    long long moved = 0, priced = 0;
                    double de_sum = 0.0;
                    std::map<int, const f3dgr::track_plan::Net*> by_id;
                    for (const auto& n : bundle.input.nets) by_id[n.id] = &n;
                    // MYGR_TA_CF2_R2=1 (10-29, notes/gap_ta_coreflow_1029.md "r2"; implies MYGR_TA_CF2): narrow only where the
                    // plan has value. Priority nets (MYGR_DOMINANT_NETS, HF_CRIT kept) keep every run; other nets only if in the
                    // top MYGR_TA_CF2_TOP tc fraction AND the trunk moved AND the planner's connector dE < 0 (an unmoved or
                    // dE >= 0 trunk gives DRT no information, only a narrower guide). Off: kept set unchanged.
                    std::set<int> r2_top;
                    std::map<int, std::string> r2_name;
                    long long r2_dropped = 0;
                    if (ta_cf2_r2) {
                        for (const auto& id : bundle.identities) r2_name[id.plan_net] = id.name;
                        const char* t_env = std::getenv("MYGR_TA_CF2_TOP");
                        const double r2_frac = t_env && *t_env ? std::atof(t_env) : 0.01;  // [H] guessed, flagged in note
                        std::vector<std::pair<double, int>> rk;
                        for (const auto& n : bundle.input.nets) if (n.criticality > 0.0) rk.push_back({n.criticality, n.id});
                        std::stable_sort(rk.begin(), rk.end(), [](const auto& x, const auto& y) { return x.first > y.first; });
                        rk.resize(std::min(rk.size(), static_cast<std::size_t>(
                            std::ceil(std::max(0.0, std::min(1.0, r2_frac)) * rk.size()))));
                        for (const auto& e : rk) r2_top.insert(e.second);
                    }
                    for (const auto& a : planned.assignments) {
                        if (!a.priced || !ta1d_nets.count(a.net) || !by_id.count(a.net) || a.trunk < 0 ||
                            a.trunk >= static_cast<int>(by_id[a.net]->trunks.size())) continue;
                        if (ta_panel && (!a.relaxed || !(a.connector_ps - a.routed_connector_ps < 0.0))) continue;  // relaxed and cheaper only
                        if (ta_cf2_r2 && !ta_panel) {
                            const auto& tr = by_id[a.net]->trunks[a.trunk];
                            const int routed_at = bundle.input.layers[tr.layer].direction == 0 ? tr.from.y_dbu : tr.from.x_dbu;
                            const auto nm = r2_name.find(a.net);
                            const bool prio = nm != r2_name.end() && cf2_priority.count(nm->second);
                            const bool value = r2_top.count(a.net) && a.track_dbu != routed_at &&
                                               a.connector_ps - a.routed_connector_ps < 0.0;
                            if (!prio && !value) { ++r2_dropped; continue; }
                        }
                        ++priced; kept.assignments.push_back(a);
                        const auto& t = by_id[a.net]->trunks[a.trunk];
                        panels.insert({t.layer, t.panel_low_dbu, t.panel_high_dbu});
                        const int routed = bundle.input.layers[t.layer].direction == 0 ? t.from.y_dbu : t.from.x_dbu;
                        if (a.track_dbu != routed) ++moved;
                        de_sum += a.connector_ps - a.routed_connector_ps;  // ps, chosen minus routed track
                    }
                    std::string status = bundle.reason.empty() && planned.valid ? "" : "plan_invalid";
                    const char* plan_path = std::getenv("MYGR_TA1D_PLAN");
                    // MYGR_TA_CF2: the runner applies only MYGR_TA_GUIDE_PLAN (TA_GUIDE block skipped above), so fall back to it.
                    if (ta_cf2 && (plan_path == nullptr || *plan_path == '\0')) plan_path = std::getenv("MYGR_TA_GUIDE_PLAN");
                    if (status.empty() && (plan_path == nullptr || *plan_path == '\0')) status = "no_plan_path";
                    std::size_t runs = 0;
                    int r2_win_used = 0; double r2_cong_used = 0.0;
                    std::set<std::string> cf2_nets;
                    std::set<std::pair<std::string, std::string>> cf2_layers;
                    if (status.empty()) {
                        int win = 1;
                        if (const char* w = std::getenv("MYGR_TA_GUIDE_WIN")) win = std::max(1, std::atoi(w));
                        // MYGR_TA_CF2_R2: window +-MYGR_TA_CF2_WIN tracks (default 1 = old width; note: data points at 3) and
                        // interior cells whose GRT edge demand/capacity >= MYGR_TA_CF2_CONG keep their full box.
                        std::vector<float> r2_dem, r2_cap;
                        double r2_cong = 0.8;  // [M] bp_fe CF2 log: markers/window 0.007 below util 0.7, 0.04-0.18 at >= 0.7 (n small)
                        std::function<bool(int, int, int)> r2_congested = [&](int l, int x, int y) {
                            if (l < 0 || l >= L || x < 0 || y < 0 || x >= layer_X[l] || y >= layer_Y[l]) return false;
                            const int idx = IDX(l, x, y);
                            return r2_cap[idx] > 0.0f && r2_dem[idx] >= r2_cong * r2_cap[idx];
                        };
                        if (ta_cf2_r2) {
                            if (const char* w = std::getenv("MYGR_TA_CF2_WIN"); w && *w) win = std::max(1, std::atoi(w));
                            if (const char* c = std::getenv("MYGR_TA_CF2_CONG"); c && *c) r2_cong = std::atof(c);
                            hostSynchronize();
                            r2_dem.resize(TOTAL_GRID_SIZE); r2_cap.resize(TOTAL_GRID_SIZE);
                            hostCopy(r2_dem.data(), demand, sizeof(float) * (size_t)TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
                            hostCopy(r2_cap.data(), capacity, sizeof(float) * (size_t)TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
                            r2_win_used = win; r2_cong_used = r2_cong;
                        }
                        const auto planned_runs = gw::collectRuns(bundle, kept, solution, ta1d_ctx, win, gs, ta_cf2,
                                                                  ta_cf2_r2 ? &r2_congested : nullptr, ta_panel);
                        runs = planned_runs.size();
                        gw::writeRuns(plan_path, planned_runs, &status);
                        for (const auto& r : planned_runs) { cf2_nets.insert(r.net); cf2_layers.insert({r.net, r.layer_name}); }
                    }
                    if (ta_panel)  // moves applied/reverted: see [ta-guide-apply]
                        printf("    [ta-panel] ranked_data_nets=%lld async_negative_sinks=%lld relaxed_cheaper=%lld moves=%lld refused=%lld no_interior=%lld status=%s\n",
                            panel_ranked, panel_async, priced, gs.panel_moves, gs.panel_refused, gs.no_interior,
                            status.empty() ? "ok" : status.c_str());
                    if (ta_cf2) {  // n = nets with >= 1 narrowed run; crit_hit = of those, priority nets; dominant_hit = MYGR_DOMINANT_NETS only
                        long long crit_hit = 0, dom_hit = 0;
                        for (const auto& nm : cf2_nets) { crit_hit += cf2_priority.count(nm) ? 1 : 0; dom_hit += cf2_is_dominant(nm) ? 1 : 0; }
                        printf("    [ta-cf2] nets=%zu moved=%lld guide_layers_narrowed=%zu crit_hit=%lld priority_nets=%zu trunks_narrowed=%lld cells_narrowed=%lld cells_shared=%lld no_interior=%lld no_match=%lld outside_cell=%lld status=%s\n",
                            cf2_nets.size(), gs.moved_runs, cf2_layers.size(), crit_hit, cf2_priority.size(), gs.trunks_narrowed,
                            gs.cells_narrowed, gs.cells_shared, gs.no_interior, gs.no_match, gs.outside_cell,
                            status.empty() ? "ok" : status.c_str());
                        if (ta_cf2_r2)
                            printf("    [ta-cf2-r2] kept_assignments=%lld dropped_no_value=%lld top_nets=%zu win=%d cong=%.3f cong_skipped=%lld\n",
                                priced, r2_dropped, r2_top.size(), r2_win_used, r2_cong_used, gs.cong_skipped);
                        if (cf2_dom.empty()) printf("    [touch] nets=%zu\n", cf2_nets.size());
                        else printf("    [touch] nets=%zu dominant_hit=%lld\n", cf2_nets.size(), dom_hit);
                    }
                    printf("    [ta1d] panels=%zu nets=%zu moved=%lld dE_sum_ps=%.6g priced_trunks=%lld unpriced_trunks=%lld runs=%zu cells_narrowed=%lld outside_cell=%lld plan=%s status=%s\n",
                        panels.size(), ta1d_nets.size(), moved, de_sum, priced, ta1d_unpriced, runs,
                        gs.cells_narrowed, gs.outside_cell, plan_path ? plan_path : "none",
                        status.empty() ? "ok" : status.c_str());
                }
            }  // track_solve_requested
            const char* input_report = track_input_report;
            if (input_report != nullptr && *input_report != '\0') {
                const double archive_started = elapsed_time();
                std::string error;
                if (!f3dgr::track_plan::writeTrackPlanningInput(bundle.input, config, input_report, &error))
                    throw std::runtime_error("cannot write timing3d track input: " + error);
                printf("    [timing3d-track-input] seconds=%.6f report=%s scope=standalone_planner_replay\n",
                    elapsed_time()-archive_started, input_report);
            }
        }
        pin3d_problem=nullptr;
        active_input_hbt_plan=nullptr;
        active_initial_tree_planner = {};
        active_initial_tree_constructor = {};
        if (LOG) runtime_breakdown();
        return solution;
    } catch (...) {
        if (out_segments_file != nullptr) std::fclose(out_segments_file);
        out_segments_file = nullptr;
        (void) api::endSolutionCapture();
        pin3d_problem=nullptr;
        active_input_hbt_plan=nullptr;
        active_initial_tree_planner = {};
        active_initial_tree_constructor = {};
        throw;
    }
}

}  // namespace f3dgr::embedded



#ifndef F3DGR_EMBEDDED_LIBRARY
int main(int argc, char *argv[]) {
    program_start = std::chrono::steady_clock::now();

    // 用于存储解析后的参数
    std::unordered_map<std::string, std::string> params;

    // 遍历所有命令行参数
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];

        // 检查是否是选项（以"-"开头）
        if (arg[0] == '-') {
            // 检查是否有对应的值
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                params[arg] = argv[i + 1];
                ++i; // 跳过下一个参数，因为它已经被作为值处理
            } else {
                // 如果没有值，可能是可选参数（如"-p param"）
                params[arg] = ""; // 或者你可以选择忽略它
            }
        }
    }

    // 获取并打印解析后的参数
    std::string library_path = params["-library"];
    std::string def_path = params["-def"];
    std::string v_path = params["-v"];
    std::string sdc_path = params["-sdc"];
    std::string cap_path = params["-cap"];
    std::string net_path = params["-net"];
    std::string output_file = params["-output"];
    OUTPUT_FILE_PATH = output_file;
    std::string three_d_config_path = params["-3d"];
    std::string param1 = params["-p1"]; // 可选参数，如果没有则为空
    std::string param2 = params["-p2"]; // 可选参数，如果没有则为空
    std::string cong_file_path = params["-c"]; // 可选参数，如果没有则为空
    std::string lef_path = library_path + "/lef/NangateOpenCellLibrary.tech.lef";
    if (three_d_config_path.empty()) {
        std::filesystem::path p(cap_path);
        if (p.extension() == ".cap") {
            p.replace_extension(".3d.json");
            three_d_config_path = p.string();
        }
    }

    // [TIMING DISABLED] -p1/-p2 are timing tuning knobs; skip when timing is off
    // if(!param1.empty()) GLOBAL_PARAM1 = std::stof(param1);
    // if(!param2.empty()) GLOBAL_PARAM2 = std::stof(param2);
    if(TIMING_ENABLED) {
        if(!param1.empty()) GLOBAL_PARAM1 = std::stof(param1);
        if(!param2.empty()) GLOBAL_PARAM2 = std::stof(param2);
    }
    // Configure the process-wide CPU ceiling before input parsing: db::read()
    // performs explicit threaded statistics work and must obey the contest cap.
    configure_cpu_threads();
    db::read(cap_path.c_str(), net_path.c_str(), def_path.c_str(), lef_path.c_str(), cong_file_path, three_d_config_path);
    if (!three_d_config_path.empty()) {
        try {
            std::string msg;
            // num_layers == db::L (cap metal count). The internal route grid
            // uses L_route = db::L - 1; keep mapping explicit
            // (docs/20260521_layer_index_contract.md).
            threed::loadThreeDConfigIfExists(three_d_config_path, db::L, threed::g_three_d_config, msg);
            std::cout << msg << std::endl;
        } catch (const std::exception& e) {
            std::cerr << "Invalid 3D config: " << e.what() << std::endl;
            return 1;
        }
    }
    // 检查目录是否存在，如果不存在则创建
    // 获取目录路径
    std::filesystem::path dir_path = std::filesystem::path(output_file).parent_path();
    // 创建目录（如果不存在）
    if (!std::filesystem::exists(dir_path)) {
        if (!std::filesystem::create_directories(dir_path)) {
            std::cerr << "Failed to create directory: " << dir_path << std::endl;
            return 1;
        }
    }
    out_segments_file = fopen(output_file.c_str(), "w");
    // Local LUT files (used by flute L-shape router). Keep paths relative so "route" can be run anywhere.
    readLUT("./run/POWV9.dat", "./run/POST9.dat");
    route();
    fclose(out_segments_file);
    if(LOG) runtime_breakdown();
    quick_exit(0);
}
#endif
