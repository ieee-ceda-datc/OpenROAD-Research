#pragma once
#include "rc_groups.hpp"
#include "p1_cut_hierarchy.hpp"

#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <cmath>
#include "timing_owner.hpp"

#include <functional>
#include <exception>
#include <queue>
#include <optional>
#include <cstring>
#include <unordered_set>
#include <omp.h>
#include <atomic>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <memory>
#include <utility>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include "ceff_driver_cost.hpp"
#include "grouped_logical_rc.hpp"
#include "electrical_lock_retry.hpp"
#include "grouped_sparse_portal.hpp"
#include "routing_flow.hpp"
#include "ordered_frozen_team.hpp"
#include "tree_leaf_prune.hpp"
#include "frozen_timing_trials.hpp"
#include "routing_search_budget.hpp"
#include "crit_real_len.hpp"
#include "crit_path_len.hpp"
#include "routing_stage_trace.hpp"
#include "shared_physical_candidate.hpp"

// Coarse H/V search on each die, followed by the existing frozen physical LA.
// The group RC/via model is a search surrogate. Physical LA and residual Maze
// retain the calibrated physical RC, landing union and complete physical J.
namespace f3dgr::grouped_route {
using namespace routedb;
namespace hc = heterogeneous_coarse;
using Tree = hc::RouteTree;
using Ref = hc::ResourceRef;
using Vertex = hc::Vertex;

// Resource feedback cadence is independent of the worker count. All jobs in
// a wave retain logical-unit exclusivity and current-state ordered admission.
// Changing this window may change routing choices, so keep the default 128
// until a matched downstream evaluation validates a different configuration.
inline std::size_t groupedResourceWindow() {
    const char* text = std::getenv("MYGR_GROUPED_RESOURCE_WINDOW");
    if (text == nullptr) return 128;
    std::size_t value = 0;
    if (*text == '\0')
        throw std::runtime_error("MYGR_GROUPED_RESOURCE_WINDOW must be a positive integer");
    for (const char* p = text; *p; ++p) {
        if (*p < '0' || *p > '9' ||
            value > (static_cast<std::size_t>(std::numeric_limits<int>::max()) -
                     static_cast<std::size_t>(*p - '0')) / 10)
            throw std::runtime_error("MYGR_GROUPED_RESOURCE_WINDOW must fit a positive int");
        value = value * 10 + static_cast<std::size_t>(*p - '0');
    }
    if (value == 0)
        throw std::runtime_error("MYGR_GROUPED_RESOURCE_WINDOW must be positive");
    return value;
}
using Point = hc::Point;

// HBT pairs the grouped Pattern passes may add as metal-sharing excursions
// (set by the caller from the free HBT allowance; 0 disables them).
inline int excursion_budget_pairs=0;
// Explicit Ceff experiments keep a frozen driver model per original net.
// Search derivatives remain the existing linear ranking proxy; every complete
// candidate for a modelled net is accepted with the same Ceff whole-tree J.
inline std::map<int,td::TrunkElectricalInput> ceff_driver_inputs;
// Initial planning and grouped refinement share one frozen electrical input.
// These tables contain membership only; `trees` remains the route authority.
inline std::vector<grouped_logical_rc::LogicalUnit> initial_logical_units;
inline std::vector<std::vector<int>> initial_logical_routes;
inline std::vector<int> initial_unit_of_route;
inline std::vector<char> initial_unit_locked;
inline const std::vector<Tree>* initial_current_trees=nullptr;
inline int initialUnit(int id) {
    return id>=0 && id<(int)initial_unit_of_route.size()?initial_unit_of_route[id]:-1;
}
inline bool initialTimingLocked(int id) {
    const int unit=initialUnit(id);return unit>=0 && initial_unit_locked[unit];
}
inline void prepareInitialLogicalUnits(const std::vector<Tree>& trees) {
    initial_current_trees=&trees;
    initial_logical_units.clear();initial_logical_routes.clear();
    initial_unit_locked.clear();
    initial_unit_of_route.assign(NET_NUM,-1);
    const auto& electrical=timing::timingOwner().initialTreeElectricalInputs();
    if(electrical.empty()) return;
    const auto& fixed=db::fixed_hbt_connectivity;
    std::vector<char> seen(electrical.size(),0);
    int ceff_count=0,linear_count=0,unsupported=0;
    for(int original=0;original<(int)electrical.size();++original) {
        if(seen[original]) continue;
        grouped_logical_rc::LogicalUnit u;
        std::set<int> component{original},connections;
        std::vector<int> pending{original};
        for(std::size_t k=0;k<pending.size();++k) {
            const int net=pending[k];
            if(net<0 || net>=(int)fixed.connection_ids_by_input_net.size()) continue;
            for(int connection:fixed.connection_ids_by_input_net[net]) {
                if(connection<0 || connection>=(int)fixed.connections.size()) continue;
                connections.insert(connection);
                for(const auto& endpoint:fixed.connections[connection].endpoints)
                    if(component.insert(endpoint.input_net_index).second)
                        pending.push_back(endpoint.input_net_index);
            }
        }
        u.original_nets.assign(component.begin(),component.end());
        u.side_count=int(u.original_nets.size());
        u.boundary_terminals.resize(u.side_count);
        std::map<int,int> side_of;
        for(int side=0;side<u.side_count;++side) side_of[u.original_nets[side]]=side;
        for(int connection:connections) {
            const auto& bond=fixed.connections[connection];
            grouped_logical_rc::MandatoryBond joined;
            joined.connection=connection;
            for(int end=0;end<2;++end) {
                const auto& endpoint=bond.endpoints[end];
                joined.side_indices[end]=side_of.at(endpoint.input_net_index);
                joined.terminals[end]=endpoint.terminal_index;
                u.boundary_terminals[joined.side_indices[end]].push_back(endpoint.terminal_index);
            }
            u.mandatory_bonds.push_back(joined);
        }
        bool valid=true;int sources=0;std::vector<int> routes(u.side_count,-1);
        for(int side=0;side<u.side_count;++side) {
            const int net=u.original_nets[side];
            if(net<0 || net>=(int)electrical.size()) {valid=false;continue;}
            seen[net]=1;
            if(!electrical[net].valid || net>=(int)db::nets.size() ||
               db::nets[net].subnets.size()!=1) {valid=false;continue;}
            routes[side]=db::nets[net].subnets.front();
            if(routes[side]<0 || routes[side]>=NET_NUM) {valid=false;continue;}
            const int driver=electrical[net].driver_terminal;
            const auto& boundaries=u.boundary_terminals[side];
            if(driver>=0 && std::find(boundaries.begin(),boundaries.end(),driver)==boundaries.end()) {
                ++sources;u.source_net=net;u.source_terminal=driver;
            }
        }
        if(!valid || sources!=1) {++unsupported;continue;}
        const auto& source=electrical[u.source_net];
        u.mode=source.driver_ceff?grouped_logical_rc::TimingMode::Ceff:
                                  grouped_logical_rc::TimingMode::Linear;
        u.bond_r_ohm=td::palaTiming().hbt_r;u.bond_c_ff=td::palaTiming().hbt_c;
        const int index=(int)initial_logical_units.size();
        initial_logical_units.push_back(std::move(u));initial_logical_routes.push_back(routes);
        initial_unit_locked.push_back(0);
        for(int side=0;side<initial_logical_units.back().side_count;++side)
            initial_unit_of_route[routes[side]]=index;
        source.driver_ceff?++ceff_count:++linear_count;
    }
    printf("    [grouped-initial-timing] units=%zu ceff=%d linear=%d unsupported=%d inputs=frozen_initial scope=whole_logical_net\n",
        initial_logical_units.size(),ceff_count,linear_count,unsupported);
}
inline bool p1ClusterEnabled() {
    static const bool v=[] {const char* e=std::getenv("MYGR_P17_P1CLUSTER");return e?std::atoi(e)!=0:routing_flow::timing3d();}();
    return v;
}
inline bool ceffEnabled() {
    static const bool v=routing_flow::envOrFlow(
        {"MYGR_P17_CEFF","MYGR_P17_CEFF2","MYGR_P17_P1CLUSTER"},
        {"MYGR_P17_CEFF","MYGR_P17_CEFF2","MYGR_P17_P1CLUSTER"});
    return v;
}
// Report-only (explains MYGR_MAZE_BOTH_HOME no-op): nets the home_die gate skips; *_elig = would pass every other condition.
inline std::atomic<long long> hg_work_skip{0},hg_work_skip_elig{0},hg_share_skip{0},hg_share_skip_elig{0};
// S2 switch (see excursionSearch): metal sharing in the grouped maze only.
inline bool timingRejudge() {
    static const bool on=[]{const char* e=std::getenv("MYGR_TIMING_REJUDGE");return e && std::atoi(e)!=0;}();
    return on;
}
// M6 (todolist 2026-10-21): MYGR_SHARE_ONLY_DJ=1 leaves only the delta-J
// decisions of the Pattern/GA lift and the sparse maze.  Off: unchanged.
// Switched off: L-step lift (shareL), HBT exchange, the maze overflow
// worklist fraction and hot-edge gate, the pair quota (app.cpp), the 30% HBT
// free fraction (resources.hpp) and the M2 split (app.cpp).
inline bool shareOnlyDJ() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_ONLY_DJ");return e && std::atoi(e)!=0;}();
    return on;
}
// M5 (todolist 2026-10-21): MYGR_PATTERN_DJ=1 decides the Pattern/GA-stage
// lift (use of the other die's metal) by cost competition alone: the lift is a
// candidate arc of the 4-group DP (die x H/V, the HBT pair = die change) priced
// with the same searchPrice as the maze; the offer is committed iff
// dJ = d(wl+via+HBT+timing+Phi_bot+Phi_top) < 0 (evaluate() of the full tree),
// with the HBT scarcity price (pair_excess_um) charged past the free pairs.
// No pair budget/quota/exchange gate, and eligibility is symmetric (top-home
// nets lift onto the bottom die).  Off: unchanged.
inline bool patternDJ() {
    static const bool on=[]{const char* e=std::getenv("MYGR_PATTERN_DJ");return e && std::atoi(e)!=0;}();
    return on;
}
// M6b: MYGR_SHARE_ONLY_DJ_KEEP_SPLIT=1 (with SHARE_ONLY_DJ=1) keeps the M2
// timing split active (app.cpp run_mls_timing_split); everything else that
// SHARE_ONLY_DJ switches off stays off.  Off: unchanged.
inline bool shareOnlyDJKeepSplit() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_ONLY_DJ_KEEP_SPLIT");return e && std::atoi(e)!=0;}();
    return on;
}
// V-S1 (m5m6_why S1): MYGR_SPLIT_DJ=1 under SHARE_ONLY_DJ re-introduces the M2
// sink-subset split (move a sink subset to the other die through a new HBT pair)
// as a dJ candidate for nets with >=100 pins only.  Acceptance is the existing
// split gate: d_j = timing_um_per_ps*dLoss + dWire + dVia + dHbt < 0 AND the
// full-J reference validation (app.cpp run_mls_timing_split).  Off: unchanged.
inline bool splitDJ() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SPLIT_DJ");return e && std::atoi(e)!=0;}();
    return on;
}
// C1 (review_1021): MYGR_SPLIT_DJ_FULL=1 keeps the stage-6 split running under SHARE_ONLY_DJ (all nets, no 100-pin limit) and adds the
// congestion term to its acceptance (app.cpp run_mls_timing_split: d_j + cong < 0), with [split-dj] logs.  MYGR_SPLIT_DJ is unchanged.
inline bool splitDJFull() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SPLIT_DJ_FULL");return e && std::atoi(e)!=0;}();
    return on;
}
// C2 (review_1021): MYGR_PROBE_DJ_AVAIL=1 (report-only) counts, per decision point, how often the timing term of that point's dJ
// is nonzero (um of J = timing_um_per_ps*ps).  Stages: 0 pattern, 1 maze repairCost, 2 subset-die, 3 PALA guide layer, 4 MLS split.
// Printed as [dj-avail] by djAvailPrint() (cumulative).  Changes no decision.
inline bool probeDjAvail() {
    static const bool on=[]{const char* e=std::getenv("MYGR_PROBE_DJ_AVAIL");return e && std::atoi(e)!=0;}();
    return on;
}
// C3 (review_1021): MYGR_PROBE_SINK_W=1 (report-only): [sink-w] distribution of J's sink weights (td_pala.hpp PalaNetWeights::sink_weight, ps/ps).
inline bool probeSinkW() {
    static const bool on=[]{const char* e=std::getenv("MYGR_PROBE_SINK_W");return e && std::atoi(e)!=0;}();
    return on;
}
struct DjAvailTab {std::atomic<long> n[5],nz[5];DjAvailTab() {for(int i=0;i<5;++i) {n[i]=0;nz[i]=0;}}};
inline DjAvailTab& djAvailTab() {static DjAvailTab t;return t;}
inline void djAvailNote(int stage,bool timing_nonzero) {
    if(!probeDjAvail()) return;
    auto& t=djAvailTab();t.n[stage].fetch_add(1,std::memory_order_relaxed);if(timing_nonzero) t.nz[stage].fetch_add(1,std::memory_order_relaxed);
}
inline void djAvailPrint(const char* when) {
    if(!probeDjAvail()) return;
    static const char* names[5]={"pattern","maze_repairCost","subset_die","pala_guide","mls_split"};
    auto& t=djAvailTab();
    for(int i=0;i<5;++i) {
        const long n=t.n[i].load(),z=t.nz[i].load();
        printf("[dj-avail] when=%s stage=%s decisions=%ld timing_term_nonzero_frac=%.4f terms_available=wire,via,hbt,cong%s\n",when,names[i],n,n>0?(double)z/n:0.0,z>0?",timing":"");
    }
    fflush(stdout);
}
// V-S3 (m5m6_why S3): MYGR_PORTAL_REPAIR=1 lets Maze and density reroute
// re-route nets that carry a shared-HBT portal; the portal steps (HBT
// positions) stay fixed, only the die-local planar components are re-routed.
inline bool portalRepair() {
    static const bool on=[]{const char* e=std::getenv("MYGR_PORTAL_REPAIR");return e && std::atoi(e)!=0;}();
    return routing_flow::timing3d() || on;
}
// V-S2 (todolist Part 1, model-code-table M4 gap 2): MYGR_HBT_SCARCITY=1 adds a
// local HBT-site scarcity price to c_H (hbtPriceUm), hence to every decision that
// prices an HBT hop: Pattern/GA DP (price_path), sparse maze (excursionSearch) and
// the full-J acceptance (evaluate).  Off: hbtPriceUm is bit-identical to before.
inline bool hbtScarcity() {
    static const bool on=[]{const char* e=std::getenv("MYGR_HBT_SCARCITY");return e && std::atoi(e)!=0;}();
    return on;
}
// [hbt-scarcity] log-only counters (MYGR_HBT_SCARCITY=1): every hbtPriceUm call, those with a scarcity charge > 0, their sum and max (um). No effect on the price.
inline std::atomic<unsigned long long> hbt_scar_calls{0},hbt_scar_nonzero{0},hbt_scar_sum_nanoum{0},hbt_scar_max_nanoum{0};
// MYGR_SHARE_NEG_ONLY=1 (notes/struct_hbt_count_gap.md): a maze/early share is allowed only on timed non-clock nets whose driver slack is < 0
// (comp early_share_policy critical-only gate).  Default off: shareNegOk returns true without touching state.
inline bool shareNegOnly() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_NEG_ONLY");return e!=nullptr && e[0]!='\0' && e[0]!='0';}();
    return on;
}
inline std::mutex share_neg_mu;inline std::set<int> share_neg_considered,share_neg_blocked,share_neg_kept;
inline bool shareNegOk(int orig) {
    if(!shareNegOnly()) return true;
    const auto& ow=timing::timingOwner();
    const bool ok=!ow.configured() || ow.driverSlackPs(orig)<0.0;
    std::lock_guard<std::mutex> g(share_neg_mu);
    share_neg_considered.insert(orig);(ok?share_neg_kept:share_neg_blocked).insert(orig);
    return ok;
}
// MYGR_PORTAL_MOVE=1 (target model Part 1 section 3, needs MYGR_PORTAL_REPAIR=1): in the maze
// repair of a net with exactly one HBT the HBT site is part of the search: free sites in a
// window around the current one are candidates, both die components are re-routed to the
// candidate's ends, the best candidate by route price + hbtPriceUm goes to the usual full-J
// acceptance (evaluate, so HBT scarcity, Phi_bot+Phi_top and timing decide).  Off: unchanged.
inline bool portalMove() {
    static const bool on=[]{const char* e=std::getenv("MYGR_PORTAL_MOVE");return e && std::atoi(e)!=0;}();
    return on;
}
// MYGR_SUBSET_DIE=1 (target model: split as an endogenous dJ candidate): maze stage, nets without
// HBT: subsetDieCandidates() offers "sink subtree fed by a trunk on the other die" (the M2 split
// move), accepted by the full J.  Also prints [subset-die-diag] for MYGR_DIAG_DRIVER nets.
inline bool subsetDie() {
    if (f3dgr::pin3dNoSharing()) return false;
    static const bool on=[]{const char* e=std::getenv("MYGR_SUBSET_DIE");return e?std::atoi(e)!=0:routing_flow::timing3d();}();
    return on;
}
// MYGR_PROBE_SUBSET=1 (report-only, notes/why_m56s.md): per-net gate counters of the SUBSET_DIE candidate path, printed as
// [probe-subset] lines after [grouped-search]; changes no decision (counters only, plain ints: one net is handled by one thread).
// MYGR_SUBSET_DJ_GUARD=1 (target model §3, accept by dJ): SUBSET_DIE candidates skip the per-sink Pareto guardOk and are accepted by the same
// full J as now (evaluate valid, hfShareOk, repairCost < base).  Only the subset-die call site; every other guardOk caller is unchanged.
inline bool subsetDjGuard() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SUBSET_DJ_GUARD");return e && std::atoi(e)!=0;}();
    return on;
}
inline bool probeSubset() {
    static const bool on=[]{const char* e=std::getenv("MYGR_PROBE_SUBSET");return e && std::atoi(e)!=0;}();
    return on;
}
// MYGR_PROBE_REPAIRCOST=1 (report-only): per subset-die candidate, new-old of every repairCost term (um; timing = timing_um_per_ps*loss_ps in um,
// 0 when searchNoTiming), sum/max of per-sink delay change (ps), printed as [probe-repaircost] for MYGR_PROBE_SUBSET_NET (default net1194) + GLOBAL mean.
inline bool probeRepairCost() {
    static const bool on=[]{const char* e=std::getenv("MYGR_PROBE_REPAIRCOST");return e && std::atoi(e)!=0;}();
    return on;
}
// MYGR_SUBSET_MI_TIMING=1 (target model §3, notes/why_m56su.md): repairCost runs searchNoTiming(), so a SUBSET_DIE candidate's dJ has no timing term.
// With this switch (and MYGR_SUBSET_DJ_GUARD=1) the candidate's own timing term is added back: timing_term = timing_um_per_ps[um/ps]*(loss_ps(cand)-loss_ps(base))[ps],
// loss_ps = timing::timingLossPs(rc,sink_weight,driver) = sum_s w_s*Elmore_s of THIS candidate's grouped RC tree (weights = cfg.nets[].sink_weight, the J
// criticality weights, evaluate() ~:950).  Negative = candidate faster (sum over weighted, i.e. critical, sinks).  Per candidate, not per net.
inline bool subsetMiTiming() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SUBSET_MI_TIMING");return e && std::atoi(e)!=0;}();
    return on;
}
// MYGR_SUBSET_OF_CHECK=1 (notes/why_sd2.md, class B): the SUBSET_DIE step has an overflow gate (ovf(new)>ovf(old) rejects) only in the dens phase;
// with the switch the same gate runs in every phase.  Off: unchanged.  Prints inline [subset-of] checked/rejected_of/accepted (quick_exit drops atexit).
inline bool subsetOfCheck() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SUBSET_OF_CHECK");return e && std::atoi(e)!=0;}();
    return on;
}
struct SubsetOfCnt {std::atomic<long> checked{0},rejected{0},accepted{0};};
inline SubsetOfCnt& subsetOfCnt() {static SubsetOfCnt c;return c;}
// MYGR_SPLIT_INLINE=1 (notes/model_split_inline.md): the HBT-hop timing price u*(g_r*R_hbt+g_c*C_hbt) is also charged where searchNoTiming()
// zeroes it (repair phase), at the Pattern portal (price_path) and the Maze excursion hop_price, so the cross-die candidate competes under one J.
// Off: unchanged.  Counters per stage 0 = pattern portal, 1 = maze excursion; [split-inline] printed inline after [grouped-search].
inline bool splitInline() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SPLIT_INLINE");return e && std::atoi(e)!=0;}();
    return on;
}
struct SplitInlineCnt {std::atomic<long> cand[2],chosen[2],net1194_cand[2];std::atomic<long long> tim_nano[2],nt_nano[2];
    SplitInlineCnt() {for(int i=0;i<2;++i) {cand[i]=0;chosen[i]=0;net1194_cand[i]=0;tim_nano[i]=0;nt_nano[i]=0;}}};
inline SplitInlineCnt& splitInlineCnt() {static SplitInlineCnt c;return c;}
inline void splitInlineNote(int stage,double tim_um,double nt_um,bool net1194) {
    auto& c=splitInlineCnt();c.cand[stage]++;c.tim_nano[stage]+=(long long)std::llround(tim_um*1e9);c.nt_nano[stage]+=(long long)std::llround(nt_um*1e9);
    if(net1194) c.net1194_cand[stage]++;
}
// MYGR_SPLIT_INLINE_SUB=1 (needs MYGR_SPLIT_INLINE=1; notes/model_split_inline.md dJ_sub): in the subset-die cut loop the candidate's timing term is
// u*sum_s w_s*(Elmore_s(new)-Elmore_s(base)) over ALL sinks of the net (Evaluation::loss_ps, the grouped RC tree helper; the same quantity as
// MYGR_SUBSET_MI_TIMING's mi_term), also when searchNoTiming().  The same quantity in ps is printed as model_i_dTNS_ps (grouped RC, not drtSplitElmore:
// that needs the DRT-side RouteRcTree which is not available in the grouped search).  Off: unchanged.
inline bool splitInlineSub() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SPLIT_INLINE_SUB");return e && std::atoi(e)!=0;}();
    return on && splitInline();
}
struct SplitInlineSubCnt {std::atomic<long> cand{0},chosen{0},chosen_neg{0};std::atomic<long long> dj_chosen_nano{0},dtns_chosen_nano{0},dj_cand_nano{0};};
inline SplitInlineSubCnt& splitInlineSubCnt() {static SplitInlineSubCnt c;return c;}
struct RepairProbeG {std::mutex mu;long n=0;double t=0,w=0,h=0,c=0,v=0,ds=0,dm=0;};
inline RepairProbeG& repairProbeG() {static RepairProbeG g;return g;}
struct SubsetProbe {int skipped_has_portal=0,root_off_home_die=0,cuts0=0,cand=0,rej_canon=0,rej_repair=0,rej_eval=0,rej_guard=0,rej_hf=0,rej_dens=0,acc=0,tried=0;};
inline std::vector<SubsetProbe>& subsetProbeTab() {static std::vector<SubsetProbe> t;return t;}
// MYGR_GROUPED_VIA=1 (target-model gap 10): the ordinary-via track footprint
// (physical shadow, resources.hpp visit_ordinary_via_landing_shadow_edges_cpu: landing
// length of the cut's two metal layers spread over the adjacent preferred-direction
// edges, in tracks) is added to the grouped ledger Model::usage, hence to gdemand, the
// full-J congestion term of evaluate() and the Pattern DP turn price.  Off: unchanged.
inline bool groupedVia() {
    static const bool on=[]{const char* e=std::getenv("MYGR_GROUPED_VIA");return e?std::atoi(e)!=0:routing_flow::timing3d();}();
    return on;
}
// MYGR_MAZE_BOTH_HOME=1 (target-model gap 4): top-home nets may also share in the
// maze (excursionSearch mirrored: home die = top, away die = bottom), same dJ test.
inline bool mazeBothHome() {
    static const bool on=[]{const char* e=std::getenv("MYGR_MAZE_BOTH_HOME");return e && std::atoi(e)!=0;}();
    return routing_flow::timing3d() || on;
}
inline bool mazeShare() {
    if (f3dgr::pin3dNoSharing()) return false;
    static const bool on=[]{const char* e=std::getenv("MYGR_MAZE_SHARE");return e && std::atoi(e)!=0;}();
    return routing_flow::timing3d() || on;
}
// E0.4: the Pattern-pass lift (excursions) is independent of maze sharing.
// MYGR_SHARE_PATTERN unset: 1 unless MYGR_MAZE_SHARE=1 (the old exclusion,
// so X2 and Y2a reproduce exactly); set: its value.
inline bool sharePattern() {
    if (f3dgr::pin3dNoSharing()) return false;
    static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_PATTERN");
        return e?std::atoi(e)!=0:!mazeShare();}();
    return routing_flow::timing3d() || on;
}


inline bool hasPortal(const Tree& t) {
    for(const auto& e:t.edges) for(const auto& s:e.path.steps)
        if(s.resource.kind==hc::ResourceKind::Portal) return true;
    return false;
}

// S4 (todo section 13.10; CoDES section 3.2; board F19): MYGR_GROUP_LEVELS=3
// splits each die and direction into 3 height-contiguous capacity levels, so
// a die has 6 groups.  Without it: the 4 die x direction groups.
inline bool groupedSpeculative() {  // R2.1s; MYGR_GROUPED_SPEC=0: serial loop
    static const bool v=[]{const char* e=std::getenv("MYGR_GROUPED_SPEC");return !(e && std::atoi(e)==0);}();
    return v;
}
inline int groupedSpecBatch() {  // nets per batch per thread
    static const int v=[]{const char* e=std::getenv("MYGR_GROUPED_SPEC_BATCH");return e && std::atoi(e)>0?std::atoi(e):4;}();
    return v;
}
inline int groupLevels() {
    static const int v=[]{const char* e=std::getenv("MYGR_GROUP_LEVELS");
        const int n=e?std::atoi(e):1;return n==2 || n==3?n:1;}();
    return v;
}
// Architecture check E1 (materials/timing_driven/2026-10-20-experiment-plan.md,
// V1): MYGR_GROUP_MODE=dir (default) keeps S4 (every run of a path picks its
// level freely, the via stack between runs is priced); pos makes the groups
// positional: inside one die the consecutive H/V runs of a connection stay on
// one level (an L stays in one level; a level change is a via stack at a
// Steiner node or a portal); posla is pos plus a coarse layer assignment: in
// pattern pass 0 every net, in criticality order (sum of sink weights, LATD
// layer planning order), takes the level of least grouped J on its home die
// and keeps it for the later passes and the grouped maze.  Needs levels > 1.
inline int groupMode() {
    static const int v=[]{const char* e=std::getenv("MYGR_GROUP_MODE");
        if(!e || !*e || std::string(e)=="dir") return 0;
        if(std::string(e)=="pos") return 1;
        if(std::string(e)=="posla") return 2;
        throw std::runtime_error("MYGR_GROUP_MODE must be dir, pos or posla");}();
    return v;
}
// Architecture check E2 (V5/V6; V2_MATH_MODELS.md A.2/A.3).  MYGR_L_STEP=t:
// pattern pass 0 offers both L shapes plus the inherited connection, priced by
// length, timing and vias without the congestion term; =rc includes
// congestion. Complete-J acceptance preserves a better initial route.
// MYGR_REPAIR_GUARD=1 explicitly adds a per-sink ceiling to repair acceptance:
// d_s(new)-d_s(ref) <= max(0,S_s). The default uses complete differentiable J.
// Legacy non-timing3d repair also omits its timing price when this guard is on.
inline int lStep() {
    static const int v=[]{const char* e=std::getenv("MYGR_L_STEP");
        if(!e || !*e) return routing_flow::timing3d()?2:0;
        if(std::string(e)=="0") return 0;
        if(std::string(e)=="t") return 1;
        if(std::string(e)=="rc") return 2;
        if(std::string(e)=="cf") return 3;  // rc + CoreFlow criticality-weighted demand in the L-step price (V2 A.2)
        throw std::runtime_error("MYGR_L_STEP must be 0, t, rc or cf");}();
    return v;
}
inline bool repairGuard() {
    static const bool v=[]{const char* e=std::getenv("MYGR_REPAIR_GUARD");return e && std::atoi(e)!=0;}();
    return v;
}
// Architecture check E3 (V3): three sharing forms with independent switches.
// SH_P = MYGR_SHARE_PATTERN (lift in the repair passes 1-3, existing);
// SH_L = MYGR_SHARE_L: lift offered in the L step (pattern pass 0; needs
// MYGR_L_STEP) -- an L leg on the other die, still an L, two HBTs;
// SH_LA = MYGR_SHARE_LA: lift offered by the coarse LA (posla pass 0, at the
// net's chosen level, criticality order).  All forms share the lift move,
// the full-J offer test and the per-pass budget commit, so they differ only
// in the stage (and the prices) at which the excursion is decided.
inline bool shareL() {
    if (f3dgr::pin3dNoSharing()) return false;
    static const bool v=[]{const char* e=std::getenv("MYGR_SHARE_L");return !shareOnlyDJ() && e && std::atoi(e)!=0;}();
    return v;
}
inline bool shareLA() {
    if (f3dgr::pin3dNoSharing()) return false;
    static const bool v=[]{const char* e=std::getenv("MYGR_SHARE_LA");return e && std::atoi(e)!=0;}();
    return v;
}
inline bool shareForPass(int pass) {
    return !f3dgr::pin3dNoSharing() &&
        (routing_flow::timing3d() || (pass>0?sharePattern():(shareL() || shareLA())));
}
// E4: MYGR_SHARE_QUOTA = greedy (default, unset) | prop | dual.  Per-pass
// commit rule for the offers of the sharing passes; see run().  quotaSet()
// is true when the variable is present (enables the report lines only).
inline int shareQuota() {  // 0 greedy, 1 prop, 2 dual
    static const int v=[]{const char* e=std::getenv("MYGR_SHARE_QUOTA");
        return e && std::string(e)=="prop"?1:e && std::string(e)=="dual"?2:0;}();
    return v;
}
inline bool quotaSet() {
    static const bool v=[]{const char* e=std::getenv("MYGR_SHARE_QUOTA");return e && *e;}();
    return v;
}
// MYGR_DENS_TD0=<td0> (CoreFlow 3.3.2-3.3.3 density-driven reroute inside the existing grouped maze rounds): -1 = off.
inline double densTd0() {
    static const double v=[]{const char* e=std::getenv("MYGR_DENS_TD0");if(!e || !*e) return -1.0;
        const double x=std::atof(e);if(!(x>0.0 && x<=1.0)) throw std::runtime_error("MYGR_DENS_TD0 must be in (0,1]");return x;}();
    return v;
}
// MYGR_DENS_REROUTE=1 (CoreFlow 3.3.2-3.3.3, V2 model I accept rule): after the grouped maze rounds, up to 16 density rounds
// with TD = 0.70, 0.72, ..., 1.00; violation = demand > TD*capacity, per-gcell top-5 = ascending lexicographic (vc, t_c): fewest visits first, ties lowest criticality t_c, rip-up + the existing
// sparse maze; accepted only by repairCost + guardOk (needs MYGR_REPAIR_GUARD=1 for the sink-slack guard) and no overflow growth.
inline bool densReroute() {
    static const bool v=[]{const char* e=std::getenv("MYGR_DENS_REROUTE");return e?std::atoi(e)!=0:routing_flow::timing3d();}();
    return v;
}
// MYGR_DENS_PAR=1 (F119 a+c): the DENS_REROUTE victims run through forNets tile batches in dens_order (conflicting nets keep
// the serial order), and on_h/on_v persist across TD steps, updated only for the previous step's victims. Goal: results identical
// to serial MYGR_DENS_REROUTE (verify by md5). Only meaningful with MYGR_DENS_REROUTE=1 (or DENS_TD0, where only (a) applies).
inline bool densPar() {
    static const bool v=[]{const char* e=std::getenv("MYGR_DENS_PAR");return e?std::atoi(e)!=0:routing_flow::timing3d();}();
    return v;
}
// MYGR_DENS_EARLYSTOP=1 (CoreFlow 3.3.3): per violated edge, stop rerouting its victims (at most 5) once the edge meets TD
// (demand <= TD*cap). Sequential, edge by edge; changes results vs plain DENS_REROUTE; takes precedence over MYGR_DENS_PAR.
inline bool densEarlyStop() {
    static const bool v=[]{const char* e=std::getenv("MYGR_DENS_EARLYSTOP");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_PROBE_SHARE_WHY=1 (V9, F122, report only): for every overflowed die-0 edge after the grouped maze, why no sharing happened.
inline bool probeShareWhy() {
    static const bool v=[]{const char* e=std::getenv("MYGR_PROBE_SHARE_WHY");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_L_SNAPSHOT=1 (user architecture step 4, board F135): pass 0 prices every net's L candidates against the FROZEN loaded
// demand (CA-RSMT + HBT map just before pass 0), all nets decide in parallel (Jacobi, no tile ordering), then all demand changes
// are committed at once. Price unchanged (MYGR_L_STEP=rc); needs MYGR_L_STEP=t or rc (not cf).
inline bool lSnapshot() {
    static const bool v=[]{const char* e=std::getenv("MYGR_L_SNAPSHOT");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_PROBE_HBT_CLUSTER=1 (report only): HBT/portal sites in use, pairs of different nets within Chebyshev 0 / 1 GCell, GCells with >=2 HBTs.
inline bool probeHbtCluster() {
    static const bool v=[]{const char* e=std::getenv("MYGR_PROBE_HBT_CLUSTER");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_PROBE_DETOUR=1 (report only; LATD Eq. 8-10, timing-constrained maze: PL <= (1+eps) PL_mht): per timed sink, tree path length from the
// driver along the final tree vs the Manhattan driver-sink distance, ranked by sink_weight.
inline bool probeDetour() {
    static const bool v=[]{const char* e=std::getenv("MYGR_PROBE_DETOUR");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_DENS_MEMO=1 (P2a): in the DENS_REROUTE phase a victim whose last attempt was rejected (candidate built, refused by the guard or
// the no-OF-growth test) is skipped while the summed demand over its own tree's resources (own use removed) is unchanged.
// NOT exact by construction: the maze also reads demand outside the tree and its start offset depends on the round.
inline bool densMemo() {
    static const bool v=[]{const char* e=std::getenv("MYGR_DENS_MEMO");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_DENS_SLACKSKIP=1 (P2b): skip a DENS victim whose every sink has known guard slack <= 0 and whose current sink delays are
// already <= the guard reference (no room beyond zero change). Changes results (it also drops pure-improvement reroutes).
inline bool densSlackSkip() {
    static const bool v=[]{const char* e=std::getenv("MYGR_DENS_SLACKSKIP");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_HF_GUARD=1 (P1, our own guard extension, no paper): under MYGR_REPAIR_GUARD, nets with >=100 pins accept a reroute only if
// every sink delay stays <= its guard reference (no slack allowance) and the upper-layer (route layer >=2 = m4+) share of the
// planar steps does not drop. Share is group-level: sum over steps of (member layers >=2)/(member layers) of the step's group.
inline bool hfGuard() {
    static const bool v=[]{const char* e=std::getenv("MYGR_HF_GUARD");return e && std::atoi(e)!=0;}();
    return v;
}
inline std::atomic<long> hf_rejects{0};
// MYGR_RC_CAP=1 (CoreFlow 3.3.1 rc_cap = sum over layers of tracks * pitch/min_pitch): the congestion price of searchPrice
// reads this weighted capacity; the OF ledger, feasibility tests and evaluate() keep the plain capacity. Pitch proxy: db::layers[l+1].width.
inline bool rcCap() {
    static const bool v=[]{const char* e=std::getenv("MYGR_RC_CAP");return e && std::atoi(e)!=0;}();
    return v;
}
inline std::vector<double> rc_cap_h,rc_cap_v;
inline double rcCapOf(const Ref& r,double plain) {
    if(!rcCap()) return plain;
    if(r.kind!=hc::ResourceKind::Horizontal && r.kind!=hc::ResourceKind::Vertical) return plain;
    const auto& v=r.kind==hc::ResourceKind::Horizontal?rc_cap_h:rc_cap_v;
    return r.index>=0 && r.index<(int)v.size()?v[r.index]:plain;
}
// MYGR_PROBE_ORDER=1: report only, [probe-order] Spearman(batch position, per-net sum of sink weights).
inline bool probeOrder() {
    static const bool v=[]{const char* e=std::getenv("MYGR_PROBE_ORDER");return e && std::atoi(e)!=0;}();
    return v;
}
inline int grouped_phase=0;  // 0 = pattern pass 0, 1 = repair (passes 1-3, grouped maze); written serially
inline bool searchNoCongestion() {return lStep()==1 && grouped_phase==0;}
// MYGR_L_STEP=cf (CoreFlow 3.3.1, rc_dem = nt*(1+tc)): extra planar demand tc(n)*use(n,r) of every ready net,
// read ONLY by searchPrice in pass 0; the OF ledger, feasibility tests and evaluate() keep the real demand.
// tc(n) = W(n)/max_m W(m), W = sum of td::palaTiming().nets[original].sink_weight (same key as the posla order).
inline bool lcf_active=false;
inline std::vector<double> lcf_tc,lcf_extra_h,lcf_extra_v;
inline double lcfExtra(const Ref& r) {
    if(!lcf_active || r.index<0) return 0.0;
    const auto& v=r.kind==hc::ResourceKind::Horizontal?lcf_extra_h:lcf_extra_v;
    if(r.kind!=hc::ResourceKind::Horizontal && r.kind!=hc::ResourceKind::Vertical) return 0.0;
    return r.index<(int)v.size()?v[r.index]:0.0;
}
inline bool searchNoTiming() {return !routing_flow::timing3d() && repairGuard() && grouped_phase==1;}
inline std::vector<std::vector<double>> guard_ref_ps,guard_slack_ps;  // per net, per td sink
inline std::vector<int> pos_net_level,pos_net_home;  // posla: level / home die per net (-1 unset)
inline thread_local int pattern_fail=0;  // F53 probe: 1 edge without arcs, 2 solve infeasible, 3 build/canonicalize
inline int pos_force_level=-1;  // posla pass 0: the level being tried (written serially, read inside pattern's OpenMP loop)

// R1.9 (runtime plan; grouped profile: std::map/set 26 pct, malloc 36 pct of
// the stage): a net's resource use as one sorted vector, unique by Ref and
// iterated in the same ascending Ref order as the std::map it replaces.
struct Usage {
    std::vector<std::pair<Ref,double>> items;
    using const_iterator=std::vector<std::pair<Ref,double>>::const_iterator;
    const_iterator begin() const {return items.begin();}
    const_iterator end() const {return items.end();}
    std::size_t size() const {return items.size();}
    bool empty() const {return items.empty();}
    const_iterator find(const Ref& r) const {
        auto it=std::lower_bound(items.begin(),items.end(),r,
            [](const std::pair<Ref,double>& a,const Ref& b){return a.first<b;});
        return it!=items.end() && !(r<it->first) ? it : items.end();
    }
};

inline bool preparedRouteUsage() {
    const char* value=std::getenv("MYGR_PREPARED_ROUTE_USAGE");
    return value ? std::strcmp(value,"1")==0 : routing_flow::timing3d();
}
struct RouteUsageWork {
    std::uint64_t builds=0,steps=0,reuses=0,keys=0;
    std::uint64_t price_requests=0,price_evaluations=0;
    RouteUsageWork& operator+=(const RouteUsageWork& other) {
        builds+=other.builds;steps+=other.steps;reuses+=other.reuses;keys+=other.keys;
        price_requests+=other.price_requests;price_evaluations+=other.price_evaluations;return *this;
    }
};
inline thread_local RouteUsageWork route_usage_work;
struct RouteUsageWorkScope {
    RouteUsageWork& total;
    RouteUsageWork before=route_usage_work;
    ~RouteUsageWorkScope() {
        total+={route_usage_work.builds-before.builds,
                route_usage_work.steps-before.steps,
                route_usage_work.reuses-before.reuses,
                route_usage_work.keys-before.keys,
                route_usage_work.price_requests-before.price_requests,
                route_usage_work.price_evaluations-before.price_evaluations};
    }
};

// MYGR_MLS_DRTILE=1 (default off; notes/struct_mls_drtile.md): occupied TritonRoute DR worker table
// (7x7 GCell tiles per die, offset 0), shared by the three excursion commit paths: the deferred offer loop
// (path offer), commitPatternProposal portal candidates (path pattern) and commitLocalEpochProposal /
// repairLocalSparse add_pair candidates (path maze).  An excursion pays tile_fee_um = (a/b)*WL_ref/I_ref per
// away-die worker no net occupies yet (a/b = 101.6, T_it = a*W + b*I fit); commits enter the table.
struct MlsDrTile {
    static bool enabled() {
        static const bool on=[]{const char* e=std::getenv("MYGR_MLS_DRTILE");return e && std::atoi(e)!=0;}();
        return on;
    }
    enum Path {OFFER=0,PATTERN=1,MAZE=2};
    std::unordered_map<long long,int> occ;double price_um=0.0;long long inc=0;
    long long offers[3]{},priced[3]{},opened_offered[3]{},committed[3]{},opened_committed[3]{};
    double fee_sum[3]{};
    static long long key(int die,int x,int y) {return ((long long)(die+1)<<42)^((long long)(x/7)<<21)^(long long)(y/7);}
    static int home(const Tree& t) {return t.nodes.empty()?-1:t.nodes[0].vertex.die;}
    static void keys(const Tree& t,int skip_die,std::vector<long long>& out) {
        out.clear();
        for(const auto& e:t.edges) for(const auto& st:e.path.steps) {
            if(st.resource.kind==hc::ResourceKind::Portal) continue;
            for(const auto* v:{&st.from,&st.to}) if(v->die!=skip_die) out.push_back(key(v->die,v->point.x,v->point.y));
        }
        std::sort(out.begin(),out.end());out.erase(std::unique(out.begin(),out.end()),out.end());
    }
    // Recount occupancy and incidences I_ref from the current trees; price = (a/b)*WL_ref/I_ref.
    void rebuild(const std::vector<Tree>& trees,double wl_ref) {
        occ.clear();inc=0;std::vector<long long> ks;
        for(const auto& t:trees) {keys(t,-2,ks);inc+=(long long)ks.size();for(auto k:ks) ++occ[k];}
        price_um=inc>0?101.6*wl_ref/double(inc):0.0;
    }
    // Fee (um) of replacing a planar tree whose home die is home_die by the excursion `lifted`.
    double fee(int path,int home_die,const Tree& lifted,long long* opened) {
        ++offers[path];if(opened) *opened=0;
        if(price_um<=0.0) return 0.0;
        std::vector<long long> ks;keys(lifted,home_die,ks);
        long long n=0;for(auto k:ks){auto f=occ.find(k);if(f==occ.end()||f->second<=0) ++n;}
        if(opened) *opened=n;
        ++priced[path];opened_offered[path]+=n;fee_sum[path]+=price_um*double(n);
        return price_um*double(n);
    }
    void commit(int path,int home_die,const Tree& lifted,long long opened) {
        std::vector<long long> ks;keys(lifted,home_die,ks);for(auto k:ks) ++occ[k];
        ++committed[path];opened_committed[path]+=opened;
    }
    // Cumulative since start; totals over the three paths, then per path offers/priced/opened_offered/committed.
    void print(const char* stage,int index) const {
        long long o=0,k=0,oo=0,c=0,oc=0;double f=0;
        for(int p=0;p<3;++p) {o+=offers[p];k+=priced[p];oo+=opened_offered[p];c+=committed[p];oc+=opened_committed[p];f+=fee_sum[p];}
        printf("    [mls-drtile] %s=%d scope=cum offers=%lld priced=%lld opened_offered=%lld committed=%lld opened_committed=%lld "
               "fee_um_sum=%.3f price_um_per_tile=%.4f incidences=%lld occupied_tiles=%zu tile=7 ratio_a_b=101.6 "
               "offer=%lld/%lld/%lld/%lld pattern=%lld/%lld/%lld/%lld maze=%lld/%lld/%lld/%lld\n",
               stage,index,o,k,oo,c,oc,f,price_um,inc,occ.size(),
               offers[0],priced[0],opened_offered[0],committed[0],offers[1],priced[1],opened_offered[1],committed[1],
               offers[2],priced[2],opened_offered[2],committed[2]);
        fflush(stdout);
    }
};

struct Model {
    hc::ResourceGraph resources;
    timing::RcTechnology rc;
    // Groups are numbered die-major and, inside a die, by height (with one
    // level: 2*die+dir as before).  gid[die][dir][level] -> group.
    int levels=1, G=4;
    std::vector<std::vector<int>> members;
    std::vector<int> representative;
    std::vector<int> g_die,g_dir,g_level,g_lo,g_hi,group_of_layer;
    std::array<std::array<std::vector<int>,2>,2> gid{};
    bool physical_groups=false;
    int gL=1,gU=2;  // groups of the HBT landing layers (lower die, upper die)
    // In Pin3D each die can have a different number of physical layers.
    int groupBase(int die) const {return die==0?0:gU;}
    int groupCount(int die) const {return die==0?gU:G-gU;}
    int local(int g) const {return g-groupBase(g_die[g]);}
    // Physical vias of a stack joining groups a and b of one die: the
    // distance between their nearest member layers (at least one).
    int hops(int a,int b) const {
        if(a==b) return 0;
        int best=1<<30;
        for(int x:members[a]) for(int y:members[b]) best=std::min(best,std::abs(x-y));
        return std::max(1,best);
    }
    std::vector<float> physical_capacity;
    int hbt_landing=-1;
    double hbt_price_um=0;  // c_H, see initialize()
    // MYGR_HBT_PRICE=derived (V2_MATH_MODELS A.7): c_H = c_via + c_track(s) + c_time(i).
    bool hbt_derived=false,hbt_tc=false;  // hbt_tc: MYGR_HBT_PRICE=derived_tc
    double hbt_c_via_um=0,hbt_stack_r_ohm=0,hbt_stack_c_ff=0;
    // One unit portal per legal HBT site free of input HBTs; site exclusivity
    // is its unit capacity in the shared demand ledger (usage() below).
    std::map<int,int> portal_of_site;
    // V-S2: HBT sites bucketed in square tiles of hbt_tile_edge G-cells (rebuilt by syncPortals).
    std::vector<std::vector<int>> hbt_tiles;int hbt_tile_edge=1,hbt_tiles_y=0;
    int excursion_pairs=0;
    std::uint64_t reconsidered_pairs=0,withdrawn_pairs=0;
    MlsDrTile drtile;  // MYGR_MLS_DRTILE=1 only; untouched when off
    // Clock nets (reference STA): J has no clock latency/skew term, so an
    // excursion of a clock net cannot be judged and is not offered.
    std::vector<char> clock_nets;
    // The last portal-free tree of every net that borrowed, restored when the
    // pair cannot be committed to the abstract HBT plan.
    std::map<int,Tree> planar_fallback;
    // Grouped J advantage of each committed excursion over its portal-free
    // tree: the marginal pair of the free HBT budget is the smallest one.
    std::map<int,double> excursion_gain;

    void syncPortals() {
        if((excursion_budget_pairs<=0 && !p1ClusterEnabled() && !routing_flow::timing3d()) || hbt_landing<0 || three_d_hbt_edge_legal==nullptr) return;
        for(int x=0;x<X;++x) for(int y=0;y<Y;++y) {
            if(!IDX_in_bounds(hbt_landing,x,y)) continue;
            const int idx=IDX(hbt_landing,x,y);
            const bool legal=three_d_hbt_edge_legal[idx] &&
                (three_d_hbt_edge_demand==nullptr || three_d_hbt_edge_demand[idx]<=0.001f);
            auto found=portal_of_site.find(idx);
            if(found!=portal_of_site.end()) {resources.portals[found->second].capacity=legal?1.0:0.0;continue;}
            const int ux=three_d_hbt_edge_upper_x[idx], uy=three_d_hbt_edge_upper_y[idx];
            if(!legal || ux<0 || ux>=X || uy<0 || uy>=Y) continue;
            hc::PortalResource p;p.external_id=idx;p.lower={0,{x,y}};p.upper={1,{ux,uy}};
            p.lower_layer=hbt_landing;p.upper_layer=hbt_landing+1;p.capacity=1.0;
            portal_of_site[idx]=(int)resources.portals.size();resources.portals.push_back(p);
        }
        resources.rebuildPortalAdjacency();
        if(hbtScarcity()) {
            // Tile edge = side of a window that holds ~9 sites at the mean site density
            // (3 x lattice spacing), derived from the bond pitch, not a free constant.
            const double n_sites=std::max<double>(1.0,(double)portal_of_site.size());
            hbt_tile_edge=std::max(1,(int)std::ceil(3.0*std::sqrt((double)X*(double)Y/n_sites)));
            const int tx=(X+hbt_tile_edge-1)/hbt_tile_edge;hbt_tiles_y=(Y+hbt_tile_edge-1)/hbt_tile_edge;
            hbt_tiles.assign((size_t)tx*hbt_tiles_y,{});
            for(const auto& kv:portal_of_site) {
                const auto& pr=resources.portals[kv.second];
                const int ix=pr.lower.point.x/hbt_tile_edge,iy=pr.lower.point.y/hbt_tile_edge;
                if(ix>=0 && ix<tx && iy>=0 && iy<hbt_tiles_y) hbt_tiles[(size_t)ix*hbt_tiles_y+iy].push_back(kv.second);
            }
        }
    }

    static int direction(const Ref& r) { return r.kind == hc::ResourceKind::Horizontal ? 0 : 1; }
    int group(const Ref& r) const {
        if (levels>1) return gid[resources.planarDie(r)][direction(r)][resources.planarLevel(r)];
        if (r.kind == hc::ResourceKind::Horizontal)
            return 2 * (r.index / (std::max(1, X-1) * Y));
        return 2 * (r.index / (X * std::max(1, Y-1))) + 1;
    }
    // The same edge as r on another level.
    Ref atLevel(const Ref& r,int level) const {
        if(r.kind==hc::ResourceKind::Portal || levels<=1) return r;
        Ref out=r;resources.resourceBetween(first(r),second(r),out,level);return out;
    }
    double length(Vertex a, Vertex b) const {
        return std::fabs(rc.x_center_um[a.point.x]-rc.x_center_um[b.point.x]) +
               std::fabs(rc.y_center_um[a.point.y]-rc.y_center_um[b.point.y]);
    }
    Vertex first(const Ref& r) const {
        if (r.kind == hc::ResourceKind::Horizontal) {
            int i=r.index, y=i%Y; i/=Y;
            return {(i/std::max(1,X-1))%resources.dies, {i%std::max(1,X-1),y}};
        }
        int i=r.index, y=i%std::max(1,Y-1); i/=std::max(1,Y-1);
        return {(i/X)%resources.dies,{i%X,y}};
    }
    Vertex second(const Ref& r) const {
        Vertex b=first(r); if (direction(r)==0) ++b.point.x; else ++b.point.y; return b;
    }
    // Runtime plan R1.4 (profiler: Model::use 25 pct of the Pattern passes):
    // a net whose per-layer edge cost is 1 on every routing layer has use 1
    // on every planar resource (min over member layers of 1, or the fallback
    // 1), so the per-call layer scan is skipped for it.  Exact.
    std::vector<char> unit_use;
    double use(int net_id, const Ref& r) const {
        if (r.kind == hc::ResourceKind::Portal) return 1.0;
        if (net_id >= 0 && net_id < (int)unit_use.size() && unit_use[net_id]) return 1.0;
        const Vertex a=first(r), b=second(r);
        double units=std::numeric_limits<double>::infinity();
        for (int l:members[group(r)]) {
            if (!IDX_in_bounds(l,a.point.x,a.point.y) || !IDX_in_bounds(l,b.point.x,b.point.y)) continue;
            if (physical_capacity[IDX(l,a.point.x,a.point.y)]<=1e-9) continue;
            units=std::min(units, (double)graph::route_pair_openroad_demand_factor_cpu(
                net_id,IDX(l,a.point.x,a.point.y),IDX(l,b.point.x,b.point.y),1));
        }
        // A zero-supply seed can be removed, but cannot be selected anew.
        return std::isfinite(units) && units>0 ? units : 1.0;
    }
    void initialize() {
        if (!routing_objective::config().enabled)
            throw std::runtime_error("grouped routing requires unified cost");
        levels=groupLevels();G=4*levels;
        physical_groups=f3dgr::pin3dMode();
        if(physical_groups) {
            // RC is layer-specific. Never group unlike wires by direction or
            // substitute a cheapest-turn via for a different physical cut.
            if(groupMode()!=0 || rcgroups::viastack())
                throw std::runtime_error("Pin3D requires physical groups, not pos/posla or viastack partitioning");
            int count[2][2]{};
            G=L;levels=2; // level 1 uses the legacy fixed H,V ordering
            for(int l=0;l<L;++l) {
                const int die=three_d_layer_to_die[l],dir=db::layers[l+1].dir;
                if(die<0 || die>1 || dir<0 || dir>1 || (l && die<three_d_layer_to_die[l-1]))
                    throw std::runtime_error("Pin3D invalid die stack or layer direction");
                levels=std::max(levels,++count[die][dir]);
            }
            for(int d=0;d<2;++d)
                if(!count[d][0] || !count[d][1] || count[d][0]+count[d][1]>32)
                    throw std::runtime_error("Pin3D requires H and V layers within a 32-bit per-die port mask");
        }
        // The resource graph has a rectangular stride. Missing direction/level
        // slots have zero supply and no group, RC, or layer of their own.
        for(auto& die:gid) for(auto& dir:die) dir.assign(levels,-1);
        if(rcgroups::viastack() && levels<2) throw std::runtime_error("MYGR_RC_GROUPS=viastack needs MYGR_GROUP_LEVELS=2 or 3");
        if(groupMode()!=0 && levels<2) throw std::runtime_error("MYGR_GROUP_MODE=pos/posla needs MYGR_GROUP_LEVELS=2 or 3");
        if(shareL() && lStep()==0) throw std::runtime_error("MYGR_SHARE_L needs MYGR_L_STEP=t or rc");
        if(shareLA() && groupMode()!=2) throw std::runtime_error("MYGR_SHARE_LA needs MYGR_GROUP_MODE=posla");
        if(shareL() && shareLA()) throw std::runtime_error("MYGR_SHARE_L and MYGR_SHARE_LA both decide in pass 0; use one");
        // review_b2: the F23 re-judgement takes its decisions with
        // congestion-free prices; refuse the combination.  HBT_EXCHANGE acts
        // in passes > 0 only and commits through guardOk, so it may combine.
        if((repairGuard() || lStep()!=0) && timingRejudge())
            throw std::runtime_error("MYGR_REPAIR_GUARD / MYGR_L_STEP cannot be combined with MYGR_TIMING_REJUDGE");
        pos_net_level.assign(NET_NUM,-1);pos_net_home.assign(NET_NUM,-1);
        unit_use.assign(NET_NUM,0);
        for (int id=0;id<NET_NUM;++id) {
            bool one=true;
            for (int l=0;l<L && one;++l) one=graph::net_layer_edge_cost_cpu(id,l+1,1)==1;
            unit_use[id]=one;
        }
        resources.dies=2; resources.x_size=X; resources.y_size=Y; resources.levels=levels;
        resources.horizontal.resize(levels*2*std::max(0,X-1)*Y);
        resources.vertical.resize(levels*2*X*std::max(0,Y-1));
        physical_capacity.resize(TOTAL_GRID_SIZE);
        hostCopy(physical_capacity.data(),capacity,sizeof(float)*TOTAL_GRID_SIZE,HOST_COPY_RUNTIME_TO_HOST);
        members.assign(G,{});representative.assign(G,-1);
        g_die.assign(G,0);g_dir.assign(G,0);g_level.assign(G,0);g_lo.assign(G,1<<30);g_hi.assign(G,-1);
        group_of_layer.assign(L,-1);
        rc.x_center_um=timing::centersUm(db::x_grid_center, db::def_unit);
        rc.y_center_um=timing::centersUm(db::y_grid_center, db::def_unit);
        rc.layers.resize(G); rc.via_r_ohm.resize(G-1); rc.via_c_ff.resize(G-1);
        const auto& cfg=td::palaTiming();
        if (!cfg.enabled || cfg.layer_r.size()!=(size_t)L || cfg.layer_c.size()!=(size_t)L)
            throw std::runtime_error("grouped routing requires calibrated timing RC");
        if(physical_groups) {
            int next[2][2]{};
            for(int l=0;l<L;++l) {
                const int die=three_d_layer_to_die[l],dir=db::layers[l+1].dir;
                const int level=next[die][dir]++;
                gid[die][dir][level]=l;
                members[l].push_back(l);
                representative[l]=g_lo[l]=g_hi[l]=group_of_layer[l]=l;
                g_die[l]=die;g_dir[l]=dir;g_level[l]=level;
                if(l>=(int)cfg.layer_die.size() || cfg.layer_die[l]!=die ||
                   !std::isfinite(cfg.layer_r[l]) || !std::isfinite(cfg.layer_c[l]) ||
                   cfg.layer_r[l]<=0 || cfg.layer_c[l]<=0)
                    throw std::runtime_error("Pin3D missing calibrated metal RC or inconsistent die at route layer "+std::to_string(l));
                rc.layers[l].die=die;
                rc.layers[l].r_ohm_per_um=cfg.layer_r[l];
                rc.layers[l].c_ff_per_um=cfg.layer_c[l];
                printf("    [grouped-layer] group=%d die=%d direction=%c level=%d members=1 r=%.12g c=%.12g\n",
                       l,die,dir?'V':'H',level,cfg.layer_r[l],cfg.layer_c[l]);
                if(l+1==L || three_d_layer_to_die[l+1]!=die) continue;
                if(l>=(int)cfg.via_r.size() || l>=(int)cfg.via_c.size() ||
                   !std::isfinite(cfg.via_r[l]) || !std::isfinite(cfg.via_c[l]) ||
                   cfg.via_r[l]<0 || cfg.via_c[l]<0)
                    throw std::runtime_error("Pin3D missing calibrated via RC at route layer "+std::to_string(l));
                rc.via_r_ohm[l]=cfg.via_r[l];rc.via_c_ff[l]=cfg.via_c[l];
                printf("    [pin3d-group-via] lower=%d upper=%d r=%.12g c=%.12g\n",
                       l,l+1,cfg.via_r[l],cfg.via_c[l]);
            }
        } else {
        // Level of every layer: per die and direction, the height-ordered
        // layers cut into `levels` contiguous runs of least within-run
        // variance of the mean layer capacity (S4; offline check
        // runs/mls/exp/probe_bucket2.py: 3.9-6.4 pct group OF error).
        std::vector<int> layer_level(L,0);
        if(levels>1) {
            std::vector<double> mean(L,0.0);
            for(int l=0;l<L;++l) {double sum=0;int n=0;
                for(int x=0;x<X;++x) for(int y=0;y<Y;++y) if(IDX_in_bounds(l,x,y)) {sum+=physical_capacity[IDX(l,x,y)];++n;}
                mean[l]=n?sum/n:0;}
            for(int die=0;die<2;++die) for(int d=0;d<2;++d) {
                std::vector<int> ls;
                for(int l=0;l<L;++l) if(three_d_layer_to_die[l]==die && db::layers[l+1].dir==d) ls.push_back(l);
                if((int)ls.size()<levels) throw std::runtime_error("too few layers for grouped levels");
                if(rcgroups::viastack()) {  // f5: (via-stack R/C from the pin side, capacity) partition
                    int pin=-1;for(int l=0;l<L;++l) if(three_d_layer_to_die[l]==die) {pin=l;break;}  // router pin anchor = first_layer_for_die (database.hpp:3317)  // die's pin-side layer (all directions)
                    std::vector<rcgroups::LayerStat> st;
                    for(int l:ls) st.push_back(rcgroups::stackOf(cfg.via_r,cfg.via_c,l,pin,mean[l]));
                    const auto lv=rcgroups::cutLevels(st,levels);
                    for(int i=0;i<(int)ls.size();++i) layer_level[ls[i]]=lv[i];
                    continue;
                }
                auto sse=[&](int a,int b){double m=0;for(int i=a;i<b;++i) m+=mean[ls[i]];m/=(b-a);
                    double v=0;for(int i=a;i<b;++i) v+=(mean[ls[i]]-m)*(mean[ls[i]]-m);return v;};
                double best=1e300;int ba=1,bb=2;const int n=ls.size();
                if(levels==2) {  // one cut, same rule (least within-run variance)
                    for(int a=1;a<n;++a) {const double c=sse(0,a)+sse(a,n);if(c<best-1e-12) {best=c;ba=a;}}
                    for(int i=0;i<n;++i) layer_level[ls[i]]=i<ba?0:1;
                    continue;
                }
                for(int a=1;a<n-1;++a) for(int b=a+1;b<n;++b) {const double c=sse(0,a)+sse(a,b)+sse(b,n);
                    if(c<best-1e-12) {best=c;ba=a;bb=b;}}
                for(int i=0;i<n;++i) layer_level[ls[i]]=i<ba?0:i<bb?1:2;
            }
        }
        // Order the groups of a die by mean member height (ties: H first).
        for(int die=0;die<2;++die) {
            std::vector<std::tuple<double,int,int>> order;
            for(int d=0;d<2;++d) for(int lv=0;lv<levels;++lv) {
                double sum=0;int n=0;
                for(int l=0;l<L;++l) if(three_d_layer_to_die[l]==die && db::layers[l+1].dir==d && layer_level[l]==lv) {sum+=l;++n;}
                order.push_back({levels>1 && n?sum/n:0.0,d,lv});
            }
            std::stable_sort(order.begin(),order.end());
            for(int k=0;k<(int)order.size();++k) {
                const int g=die*2*levels+k;
                gid[die][std::get<1>(order[k])][std::get<2>(order[k])]=g;
                g_die[g]=die;g_dir[g]=std::get<1>(order[k]);g_level[g]=std::get<2>(order[k]);
            }
        }
        for (int l=0;l<L;++l) {
            int die=three_d_layer_to_die[l], d=db::layers[l+1].dir;
            if (die<0 || die>1 || d<0 || d>1) continue;
            const int g=gid[die][d][layer_level[l]]; members[g].push_back(l);group_of_layer[l]=g;
            if (representative[g]<0) representative[g]=l;
            g_lo[g]=std::min(g_lo[g],l);g_hi[g]=std::max(g_hi[g],l);
            rc.layers[g].die=die;
            rc.layers[g].r_ohm_per_um+=cfg.layer_r[l];
            rc.layers[g].c_ff_per_um+=cfg.layer_c[l];
        }
        for (int g=0;g<G;++g) {
            if (members[g].empty()) throw std::runtime_error("missing direction group");
            rc.layers[g].r_ohm_per_um/=members[g].size();
            rc.layers[g].c_ff_per_um/=members[g].size();
            double rlo=1e100,rhi=0,clo=1e100,chi=0;
            for(int l:members[g]) { rlo=std::min(rlo,cfg.layer_r[l]);rhi=std::max(rhi,cfg.layer_r[l]);
                clo=std::min(clo,cfg.layer_c[l]);chi=std::max(chi,cfg.layer_c[l]); }
            // This first grouping is appropriate to the supplied calibrated
            // stack; reject it on technologies with materially different RC.
            if (rhi>rlo*1.05+1e-12 || chi>clo*1.05+1e-12)
                throw std::runtime_error("direction group RC spread exceeds 5 percent");
            printf("    [grouped-layer] group=%d die=%d direction=%c level=%d members=%zu r=%.8g c=%.8g\n",
                g,g_die[g],g_dir[g]?'V':'H',g_level[g],members[g].size(),rc.layers[g].r_ohm_per_um,rc.layers[g].c_ff_per_um);
        }
        for(int die=0;die<2;++die) {
            double best=1e100,best_c=0;
            for(int l=0;l+1<L;++l) {
                if(three_d_layer_to_die[l]!=die || three_d_layer_to_die[l+1]!=die ||
                   db::layers[l+1].dir==db::layers[l+2].dir || l>=(int)cfg.via_r.size()) continue;
                if(cfg.via_r[l]<best) { best=cfg.via_r[l];best_c=l<(int)cfg.via_c.size()?cfg.via_c[l]:0; }
            }
            if(best==1e100) throw std::runtime_error("group turn has no physical via");
            if(levels==1) {rc.via_r_ohm[2*die]=best;rc.via_c_ff[2*die]=best_c;}
            // With levels, consecutive groups of a die join through hops(g,g+1)
            // physical vias of the cheapest turn via (hop g of the RC stack).
            else for(int g=die*2*levels;g+1<(die+1)*2*levels;++g) {rc.via_r_ohm[g]=best*hops(g,g+1);rc.via_c_ff[g]=best_c*hops(g,g+1);}
        }
        if(rcgroups::viastack()) {
            // f5: the stack between consecutive groups of a die = |mean stack(g+1) - mean stack(g)| from the real
            // per-cut via R/C (calibrated), replacing cheapest-turn-via * hops; floored at the cheapest-turn-via x hops already in rc.via_*: groups alternate H/V, so a mean-stack difference can be below one turn via.
            int used=0;
            for(int die=0;die<2;++die) {
                int pin=-1;for(int l=0;l<L;++l) if(three_d_layer_to_die[l]==die) {pin=l;break;}  // router pin anchor = first_layer_for_die (database.hpp:3317)
                auto meanStack=[&](int g,bool c) {double s=0;for(int l:members[g]) {const auto st=rcgroups::stackOf(cfg.via_r,cfg.via_c,l,pin,0.0);s+=c?st.c_stack:st.r_stack;}return s/members[g].size();};
                for(int g=die*2*levels;g+1<(die+1)*2*levels;++g) {
                    const double dr=std::fabs(meanStack(g+1,false)-meanStack(g,false)),dc=std::fabs(meanStack(g+1,true)-meanStack(g,true));
                    if(dr>rc.via_r_ohm[g] || dc>rc.via_c_ff[g]) {rc.via_r_ohm[g]=std::max(dr,rc.via_r_ohm[g]);rc.via_c_ff[g]=std::max(dc,rc.via_c_ff[g]);++used;}
                }
            }
            printf("    [rc-groups] groups=%d via_rc_used=%d levels=%d\n",G,used,levels);
            for(int g=0;g<G;++g) printf("    [rc-groups] g=%d die=%d dir=%c layers=%d..%d\n",g,g_die[g],g_dir[g]?'V':'H',g_lo[g],g_hi[g]);
        }
        } // legacy grouped RC
        // Cross-die cost c_X = c_H + nu*n_via (todo section 2 M1).  The HBT
        // hop is the crossing hop between groups 1 and 2 (route_rc_tree.hpp)
        // with the bonding R/C.  The HBT lands on metal10 (lower die V) and
        // metal11 (upper die H), so n_via takes the bonding-face lower bound:
        // a wire of the other direction at either end pays one turn via
        // through the port rule of evaluate() (B-H -> M9, T-V -> M12), and
        // nothing else; the actual vias are checked after PALA.  c_H is the
        // flat HBT price below the 30% free allowance, L_ref = 8 GCells
        // (ShareRoute3D eq. 5); the budget keeps every pair inside it.
        int landing=-1;
        for(int l=0;l+1<L;++l) if(three_d_layer_to_die[l]==0 && three_d_layer_to_die[l+1]==1) {landing=l;break;}
        if(landing<0) throw std::runtime_error("no HBT landing layer");
        rc.hbt_r_ohm=cfg.hbt_r;rc.hbt_c_ff=cfg.hbt_c;
        hbt_landing=landing;
        gL=group_of_layer[landing];gU=group_of_layer[landing+1];
        if(gU!=gL+1 || g_die[gL]!=0 || g_die[gU]!=1 ||
           (!physical_groups && (gL!=2*levels-1 || gU!=2*levels)))
            throw std::runtime_error("grouped levels: HBT landing groups are not adjacent in the RC stack");
        hbt_price_um=8.0*routing_objective::config().congestion_um;
        printf("    [grouped-hbt-hop] landing=%d c_H_um=%.6g bond_r=%.6g bond_c=%.6g\n",
            landing,hbt_price_um,rc.hbt_r_ohm,rc.hbt_c_ff);
        if(!physical_groups) {   // A.7 derived c_H (default flat: nothing below runs, same price and same prints)
            const char* e=std::getenv("MYGR_HBT_PRICE");
            if(e!=nullptr && (std::string(e)=="derived" || std::string(e)=="derived_tc")) {
                hbt_tc=std::string(e)=="derived_tc";
                const double nbar=4.2;
                // n_priced: the DP/evaluate stack charge at the bonding face is the
                // lower bound of one turn via per side (comment above), for every levels value.
                const double n_priced=2.0;
                hbt_derived=true;
                hbt_c_via_um=routing_objective::config().via_um*std::max(0.0,nbar-n_priced);
                double r_sum=0,c_sum=0;  // per-physical-via R/C of each die, n_bar/2 vias per side
                for(int die=0;die<2;++die) {
                    const int g0=die*2*levels, nh=levels==1?1:std::max(1,hops(g0,g0+1));
                    r_sum+=rc.via_r_ohm[g0]/nh;c_sum+=rc.via_c_ff[g0]/nh;
                }
                hbt_stack_r_ohm=0.5*nbar*r_sum;hbt_stack_c_ff=0.5*nbar*c_sum;
                // c_time: the via stack enters the grouped RC tree on the HBT segment
                // (evaluate loss_ps, RcGradient price at route_rc_tree.hpp:642 and the
                // existing hop terms all read m.rc.hbt_r_ohm/hbt_c_ff): one R/C, no double count.
                // derived_tc: R_H/C_H = the bond R/C already in rc (3 ohm / 0.6 fF): notes/struct_hbt_rc_price.md ## 校准 -- the cut-net
                // sink delays of the default run match OpenSTA to 2.0-2.4% median (scale 0.97-1.00), so the uncalibrated +stack inflation is NOT added.
                if(!hbt_tc) {rc.hbt_r_ohm+=hbt_stack_r_ohm;rc.hbt_c_ff+=hbt_stack_c_ff;}
                printf("    [grouped-hbt-price] mode=%s c_via=%.6g d=1 nbar=%.3g n_priced=%.3g R_stack=%.6g C_stack=%.6g%s\n",
                    hbt_tc?"derived_tc":"derived",hbt_c_via_um,nbar,n_priced,hbt_stack_r_ohm,hbt_stack_c_ff,hbt_tc?(" R_H="+std::to_string(rc.hbt_r_ohm)+" C_H="+std::to_string(rc.hbt_c_ff)).c_str():"");
            }
        }
        auto supply=[&](std::vector<hc::PlanarResource>& rr, hc::ResourceKind kind) {
            for(int i=0;i<(int)rr.size();++i) {
                Ref r{kind,i}; Vertex a=first(r); int g=group(r); if(g<0) continue;
                for(int l:members[g]) if (IDX_in_bounds(l,a.point.x,a.point.y) &&
                    IDX_in_bounds(l,second(r).point.x,second(r).point.y))
                    rr[i].capacity+=std::max(0.0f,physical_capacity[IDX(l,a.point.x,a.point.y)]);
            }
        };
        supply(resources.horizontal,hc::ResourceKind::Horizontal);
        supply(resources.vertical,hc::ResourceKind::Vertical);
        if(rcCap()) {  // CoreFlow rc_cap: tracks weighted by pitch/min_pitch (pitch proxy = default wire width of the layer)
            double wmin=std::numeric_limits<double>::infinity();
            for(int l=0;l<L;++l) if(db::layers[l+1].width>1e-12) wmin=std::min(wmin,db::layers[l+1].width);
            auto rcsupply=[&](const std::vector<hc::PlanarResource>& rr, hc::ResourceKind kind, std::vector<double>& out) {
                out.assign(rr.size(),0.0);
                for(int i=0;i<(int)rr.size();++i) {
                    Ref r{kind,i}; Vertex a=first(r); int g=group(r); if(g<0) continue;
                    for(int l:members[g]) if (IDX_in_bounds(l,a.point.x,a.point.y) &&
                        IDX_in_bounds(l,second(r).point.x,second(r).point.y)) {
                        const double wl=std::isfinite(wmin) && db::layers[l+1].width>1e-12?db::layers[l+1].width/wmin:1.0;
                        out[i]+=wl*std::max(0.0f,physical_capacity[IDX(l,a.point.x,a.point.y)]);
                    }
                }
            };
            rcsupply(resources.horizontal,hc::ResourceKind::Horizontal,rc_cap_h);
            rcsupply(resources.vertical,hc::ResourceKind::Vertical,rc_cap_v);
            printf("    [grouped-rc-cap] weights pitch/min_pitch (width proxy) min_width=%.6g\n",wmin);
        }
        clock_nets=timing::timingOwner().clockNets();
        syncPortals();
    }
    // G10: footprint (tracks) of the via stack at vertex v joining groups glo..ghi of v's die,
    // visit(Ref,tracks).  One cut between the nearest member layers of the two groups, each
    // side landing on its metal layer and spread over the two adjacent edges of that layer's
    // direction by edge length (as the physical shadow).  Edges without supply are skipped.
    template<typename F> void viaFootprint(const Vertex& v,int glo,int ghi,F visit) const {
        if(glo==ghi) return;
        if(physical_groups && ghi>glo+1) {
            for(int g=glo;g<ghi;++g) viaFootprint(v,g,g+1,visit);
            return;
        }
        int la=-1,lb=-1,best=1<<30;
        for(int x:members[glo]) for(int y:members[ghi]) if(std::abs(x-y)<best) {best=std::abs(x-y);la=x;lb=y;}
        if(la<0 || la==lb) return;
        const int lower=std::min(la,lb),upper=std::max(la,lb);
        const int groups[2]={group_of_layer[lower],group_of_layer[upper]};
        const int layers[2]={lower,upper};
        for(int k=0;k<2;++k) {
            const int g=groups[k];
            const double landing=graph::ordinary_via_side_landing_length_microns_cpu(layers[k],k==0);
            if(!std::isfinite(landing) || landing<=0.0) continue;
            Vertex nb[2]={v,v};
            (g_dir[g]==0?nb[0].point.x:nb[0].point.y)-=1;
            (g_dir[g]==0?nb[1].point.x:nb[1].point.y)+=1;
            Ref rr[2];bool ok[2];double len[2]={0,0};
            for(int j=0;j<2;++j) {
                ok[j]=resources.resourceBetween(v,nb[j],rr[j],g_level[g]);
                if(ok[j]) len[j]=length(v,nb[j]);
            }
            const double total=len[0]+len[1];
            if(!(total>0.0)) continue;
            for(int j=0;j<2;++j) if(ok[j] && len[j]>0.0 && resources.capacity(rr[j])>1e-9) visit(rr[j],landing/total);
        }
    }
    // The via-stack vertices of a tree: (vertex, mask of local groups) as evaluate() builds them.
    void viaStacks(const Tree& t,std::vector<std::pair<Vertex,unsigned>>& ports) const {
        for(const auto& e:t.edges) for(const auto& s:e.path.steps) {
            if(s.resource.kind==hc::ResourceKind::Portal) {
                const Vertex& lo=s.from.die<s.to.die?s.from:s.to;
                const Vertex& hi=s.from.die<s.to.die?s.to:s.from;
                ports.push_back({lo,1U<<local(gL)});ports.push_back({hi,1U<<local(gU)});
                continue;
            }
            const unsigned bit=1U<<local(group(s.resource));
            ports.push_back({s.from,bit});ports.push_back({s.to,bit});
        }
        std::sort(ports.begin(),ports.end(),[](const auto& a,const auto& b){return a.first<b.first;});
        std::size_t w=0;
        for(std::size_t i=0;i<ports.size();++i) {
            if(w>0 && !(ports[w-1].first<ports[i].first)) ports[w-1].second|=ports[i].second;
            else ports[w++]=ports[i];
        }
        ports.resize(w);
    }
    Usage usage(int id,const Tree& t) const {
        Usage u;std::size_t n=0;
        for(const auto& e:t.edges) n+=e.path.steps.size();
        ++route_usage_work.builds;route_usage_work.steps+=n;
        u.items.reserve(n);
        // use(id,r) depends on (id,r) only, so a repeated resource carries
        // the same value whichever occurrence is kept.
        for(const auto& e:t.edges) for(const auto& s:e.path.steps) u.items.push_back({s.resource,0.0});
        std::sort(u.items.begin(),u.items.end(),[](const auto& a,const auto& b){return a.first<b.first;});
        u.items.erase(std::unique(u.items.begin(),u.items.end(),
            [](const auto& a,const auto& b){return !(a.first<b.first) && !(b.first<a.first);}),u.items.end());
        for(auto& [r,v]:u.items) v=use(id,r);
        if(groupedVia()) {  // G10: add the via-stack track footprint, merged per resource
            std::vector<std::pair<Vertex,unsigned>> ports;viaStacks(t,ports);
            const std::size_t n0=u.items.size();
            for(const auto& [v,mask]:ports) if(mask&(mask-1)) {
                const int base=groupBase(v.die),lo=base+__builtin_ctz(mask),hi=base+31-__builtin_clz(mask);
                viaFootprint(v,lo,hi,[&](const Ref& r,double d){u.items.push_back({r,d});});
            }
            if(u.items.size()>n0) {
                std::stable_sort(u.items.begin(),u.items.end(),[](const auto& a,const auto& b){return a.first<b.first;});
                std::size_t w=0;
                for(std::size_t i=0;i<u.items.size();++i) {
                    if(w>0 && !(u.items[w-1].first<u.items[i].first)) u.items[w-1].second+=u.items[i].second;
                    else u.items[w++]=u.items[i];
                }
                u.items.resize(w);
            }
        }
        return u;
    }
    void add(const Usage& u,double sign) {
        for(const auto& [r,v]:u) resources.addDemand(r,sign*v);
    }
};

// R2.1s (runtime plan): speculative batches of the pattern pass.  A net is
// evaluated on a thread against the ledger as it stands, seen through a
// view that removes the net's own use (exactly as m.add(use,-1) would:
// max(0, d + -1*v)) and records every resource whose demand it reads.  The
// results are committed in net order; a net whose read set contains a
// resource whose demand changed bitwise since the batch began is evaluated
// again serially.  Hence every net decides on the very demands the serial
// loop would show it: the same output for any thread count.
struct DemandView {
    const Usage* minus=nullptr;
    std::vector<Ref>* reads=nullptr;
};
inline thread_local DemandView* demand_view=nullptr;
inline double gdemand(const Model& m,const Ref& r) {
    double d=m.resources.demand(r);
    if(DemandView* v=demand_view) {
        if(v->reads) v->reads->push_back(r);
        if(v->minus) {
            const auto f=v->minus->find(r);
            if(f!=v->minus->end()) d=std::max(0.0,d+(-1.0)*f->second);
        }
    }
    return d;
}
// c_H of one HBT between lower vertex lo and upper vertex hi (c_via + c_track).
// flat: the constant m.hbt_price_um (same value, same use order as before).
// V-S2: marginal price of occupying one more HBT site of the tile around lo, from the
// same C1 energy as the planar edges: congestion_um * dPhi/dd(capacity = legal free
// sites in the tile, demand = sites taken by other nets).  Below 82 pct occupancy it
// is ~0; at 100 pct it is of the order of c_H; beyond it the over-capacity wall.
inline double hbtScarcityUm(const Model& m,const Vertex& lo) {
    if(m.hbt_tiles.empty() || lo.point.x<0 || lo.point.y<0) return 0.0;
    const int ix=lo.point.x/m.hbt_tile_edge,iy=lo.point.y/m.hbt_tile_edge;
    if(iy>=m.hbt_tiles_y) return 0.0;
    const size_t t=(size_t)ix*m.hbt_tiles_y+iy;
    if(t>=m.hbt_tiles.size()) return 0.0;
    double cap=0,dem=0;
    for(int pi:m.hbt_tiles[t]) {Ref r;r.kind=hc::ResourceKind::Portal;r.index=pi;cap+=m.resources.capacity(r);dem+=gdemand(m,r);}
    if(!(cap>0.0)) return 0.0;
    const double g=routing_objective::edgeGradient(cap,dem);
    return std::isfinite(g)?routing_objective::config().congestion_um*g:0.0;
}
// G10: congestion price (um) of the via-stack footprint at v joining local groups a..b of
// v.die: congestion_um * sum edgeGradient(cap,demand) * tracks, the same C1 gradient as steps.
inline double viaFootprintPriceUm(const Model& m,const Vertex& v,int a,int b) {
    if(a==b) return 0.0;
    const int base=m.groupBase(v.die);
    double price=0;
    m.viaFootprint(v,base+std::min(a,b),base+std::max(a,b),[&](const Ref& r,double tracks) {
        const double g=routing_objective::edgeGradient(m.resources.capacity(r),gdemand(m,r));
        if(std::isfinite(g)) price+=g*tracks;
    });
    return routing_objective::config().congestion_um*price;
}
inline double hbtBasePriceUm(const Model& m,const Vertex& lo,const Vertex& hi);
// MYGR_SHARE_PRICE=1 (notes/struct_hbt_gap2.md): budget-pacing price of the free HBT budget.  The pair fee is max(hinge, ramp),
// ramp = 2 * hbt_excess_um * min(1, used / free_hbt): it rises linearly while the free budget is consumed and equals the hinge price at the threshold.
// Default off: sharingPairExcessFee is the hinge only.  Counter [share-price]: fee calls, calls where ramp > hinge, sum of the added um.
inline bool sharePrice() {static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_PRICE");return e!=nullptr && e[0]!='\0' && e[0]!='0';}();return on;}
// MYGR_SHARE_PRICE=2: as =1, but nets with tc>0 (sum of sink weights > 0) or inside the TOPN gate pay the hinge only (no ramp). Counter exempt.
inline bool sharePriceExempt() {static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_PRICE");return e!=nullptr && e[0]=='2' && e[1]=='\0';}();return on;}
inline std::atomic<unsigned long long> share_price_exempt{0};
// MYGR_SHARE_PRICE=3 (notes/struct_share_site.md): site-level exemption.  No ramp (hinge only) for a new pair whose portal lies in the candidate window
// (pin bbox of a critical net +-8 GCells, the same margin as sparseSharingPath) of a TOPN-gate net (all tc>0 nets when no gate was built). Counter site_exempt.
inline bool sharePriceSite() {static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_PRICE");return e!=nullptr && e[0]=='3' && e[1]=='\0';}();return on;}
inline std::atomic<unsigned long long> share_price_site_exempt{0};
inline bool sharePriceWindowHit(const Tree& t);
inline bool sharePriceExemptNet(int id);
inline std::atomic<unsigned long long> share_price_calls{0},share_price_raised{0},share_price_added_nanoum{0};
inline double sharingPairFeeAtUsed(double used,int id=-1,const Tree* cand=nullptr) {
    const double total=static_cast<double>(three_d_hbt_total);
    const double hinge=routing_objective::config().hbt_excess_um*
        (f3dgr::routingHbtOfficialExcessUnits(used+2.0,total)-
         f3dgr::routingHbtOfficialExcessUnits(used,total));
    if(!sharePrice()) return hinge;
    const double free_hbt=std::floor(f3dgr::routingHbtFreeFraction()*std::max(0.0,total));
    const double ramp=free_hbt>0.0?2.0*routing_objective::config().hbt_excess_um*std::min(1.0,used/free_hbt):0.0;
    share_price_calls.fetch_add(1);
    if(sharePriceExempt() && id>=0 && sharePriceExemptNet(id)) {share_price_exempt.fetch_add(1);return hinge;}
    if(sharePriceSite() && cand!=nullptr && sharePriceWindowHit(*cand)) {share_price_site_exempt.fetch_add(1);return hinge;}
    if(ramp>hinge) {share_price_raised.fetch_add(1);share_price_added_nanoum.fetch_add((unsigned long long)((ramp-hinge)*1e9));return ramp;}
    return hinge;
}
inline double sharingPairExcessFee(const Model& m,int id=-1,const Tree* cand=nullptr) {
    return sharingPairFeeAtUsed(static_cast<double>(three_d_hbt_used_count)+
                               2.0*m.excursion_pairs,id,cand);
}
// Current count includes the incumbent pair. A 2->0 replacement earns the
// exact inverse of adding that pair to the released-count background.
inline double sharingPairTransitionFee(const Model& m,int id,const Tree& old,const Tree& next) {
    const bool before=hasPortal(old),after=hasPortal(next);
    if(before==after) return 0.0;
    if(after) return sharingPairExcessFee(m,id,&next);
    if(!m.planar_fallback.count(id) || m.excursion_pairs<=0)
        return std::numeric_limits<double>::infinity();
    const double released=static_cast<double>(three_d_hbt_used_count)+2.0*(m.excursion_pairs-1);
    return -sharingPairFeeAtUsed(released,id,&old);
}
inline bool reconsiderSharing() {
    static const bool on=[]{const char* e=std::getenv("MYGR_HBT_RECONSIDER");
        return e?std::atoi(e)!=0:routing_flow::timing3d();}();
    return on;
}

inline bool sharePriceExemptNet(int id) {
    const int o=nets[id].original_net_id;if(o<0) return false;
    const auto& gate=tree3d_gate_host();
    if(o<(int)gate.size() && gate[o]) return true;
    const auto& w=td::palaTiming().nets;
    if(o<(int)w.size()) for(double x:w[o].sink_weight) if(x>0.0) return true;
    return false;
}
inline bool sharePriceWindowHit(const Tree& t) {
    // built once at first use (after the tree build, so the TOPN gate and the PALA weights are final): 2D difference array over the GCell grid
    static const std::vector<unsigned char> mask=[]{
        std::vector<int> d((X+1)*(Y+1),0);
        const auto& gate=tree3d_gate_host();const auto& w=td::palaTiming().nets;
        for(std::size_t o=0;o<w.size();++o) {
            bool crit=false;
            if(!gate.empty()) crit=o<gate.size() && gate[o];
            else for(double x:w[o].sink_weight) if(x>0.0) {crit=true;break;}
            if(!crit || w[o].sinks.empty() || w[o].driver[0]<0) continue;
            int x0=w[o].driver[1],x1=x0,y0=w[o].driver[2],y1=y0;
            for(const auto& k:w[o].sinks) {x0=std::min(x0,k[1]);x1=std::max(x1,k[1]);y0=std::min(y0,k[2]);y1=std::max(y1,k[2]);}
            x0=std::max(0,x0-8);y0=std::max(0,y0-8);x1=std::min(X-1,x1+8);y1=std::min(Y-1,y1+8);
            if(x0>x1 || y0>y1) continue;
            ++d[x0*(Y+1)+y0];--d[(x1+1)*(Y+1)+y0];--d[x0*(Y+1)+y1+1];++d[(x1+1)*(Y+1)+y1+1];
        }
        for(int x=0;x<=X;++x) for(int y=0;y<=Y;++y) {
            int v=d[x*(Y+1)+y];
            if(x>0) v+=d[(x-1)*(Y+1)+y];
            if(y>0) v+=d[x*(Y+1)+y-1];
            if(x>0 && y>0) v-=d[(x-1)*(Y+1)+y-1];
            d[x*(Y+1)+y]=v;
        }
        std::vector<unsigned char> m((std::size_t)X*Y,0);
        for(int x=0;x<X;++x) for(int y=0;y<Y;++y) m[(std::size_t)x*Y+y]=d[x*(Y+1)+y]>0;
        return m;
    }();
    for(const auto& e:t.edges) for(const auto& st:e.path.steps)
        if(st.resource.kind==hc::ResourceKind::Portal) {
            const int x=st.from.point.x,y=st.from.point.y;
            if(x>=0 && x<X && y>=0 && y<Y && mask[(std::size_t)x*Y+y]) return true;
        }
    return false;
}
inline double hbtPriceUm(const Model& m,const Vertex& lo,const Vertex& hi) {
    const double base=hbtBasePriceUm(m,lo,hi);
    if(!hbtScarcity()) return base;
    const double sc=hbtScarcityUm(m,lo);
    hbt_scar_calls.fetch_add(1);
    if(sc>0.0) {
        const unsigned long long q=(unsigned long long)(sc*1e9);
        hbt_scar_nonzero.fetch_add(1);hbt_scar_sum_nanoum.fetch_add(q);
        unsigned long long cur=hbt_scar_max_nanoum.load();while(q>cur && !hbt_scar_max_nanoum.compare_exchange_weak(cur,q)){}
    }
    return base+sc;
}
inline double hbtBasePriceUm(const Model& m,const Vertex& lo,const Vertex& hi) {
    if(!m.hbt_derived) return m.hbt_price_um;
    double track=0;
    const Vertex* sides[2]={&lo,&hi};const int groups[2]={m.gL,m.gU};
    for(int k=0;k<2;++k) {  // d=1 track per side, same edgeGradient as planar steps
        const Vertex& v=*sides[k];const int g=groups[k];
        double sum=0;int n=0;
        for(int sgn=-1;sgn<=1;sgn+=2) {
            Vertex u=v;(m.g_dir[g]==0?u.point.x:u.point.y)+=sgn;
            Ref r;if(!m.resources.resourceBetween(v,u,r,m.g_level[g])) continue;
            const double gr=routing_objective::edgeGradient(m.resources.capacity(r),gdemand(m,r));
            if(std::isfinite(gr)) {sum+=gr;++n;}
        }
        if(n>0) track+=sum/n;
    }
    return m.hbt_c_via_um+routing_objective::config().congestion_um*track;
}
// The own route has been ripped up when a sharing candidate is generated.
// Density victims use the same threshold as their sparse Maze worklist.
inline bool sharingResourceHot(const Model& m,int id,const Ref& resource,double threshold=1.0) {
    return resource.kind!=hc::ResourceKind::Portal &&
        gdemand(m,resource)+m.use(id,resource)>threshold*m.resources.capacity(resource)+1e-9;
}
inline bool overflowContributor(const Model& m,const Tree& t) {  // hc::treeHasOverflowContributor via the view
    for(const auto& e:t.edges) for(const auto& s:e.path.steps)
        if(gdemand(m,s.resource)>m.resources.capacity(s.resource)+1.0e-9) return true;
    return false;
}

inline bool endpointResponseReuseEnabled() {
    static const bool enabled=[] {
        const char* flag=std::getenv("MYGR_ENDPOINT_RESPONSE_REUSE");
        return flag && std::atoi(flag)!=0;
    }();
    return enabled;
}
inline thread_local bool endpoint_response_requested=false;
// Only repair/critical candidate scopes retain RC responses. Initial/P1 and
// reporting batches keep their existing storage footprint.
struct ScopedEndpointResponseRetention {
    bool previous=endpoint_response_requested;
    ScopedEndpointResponseRetention() {endpoint_response_requested=endpointResponseReuseEnabled();}
    ~ScopedEndpointResponseRetention() {endpoint_response_requested=previous;}
};

struct Evaluation {
    bool valid=false;
    double cost=0,loss_ps=0;
    bool initial_logical_timing=false;
    bool ceff_used=false;
    ceff::Result ceff_result;
    ceff::DriverCost ceff_pricing;
    const char* failure_stage="none";
    int rc_status=-1, failed_pin=-1;
    bool ceff_attempted=false;
    std::size_t ceff_arc_count=0;
    double ceff_delay_adjoint_sum=0.0, ceff_slew_price=0.0;
    double removed_linear_driver_loss_ps=0.0;
    double pt_hbt_um=0,pt_wire_um=0,pt_via_um=0,pt_time_um=0,pt_cong_um=0;
    double timing_price_um=-1;  // MYGR_TIMING_PRICE_SCOPE: price actually applied to this net (-1 = config(), off)  // MYGR_PROBE_REPAIRCOST: cost split (um), never read by a decision
    std::vector<double> wire_price;  // per group
    double turn_price=0;
    std::map<Ref,timing::RcPrice> rc_prices;
    std::vector<double> sink_ps;  // E2 guard: grouped Elmore of each td sink (cfg.nets[original].sinks order)
    std::vector<std::pair<int,std::vector<double>>> peer_sink_ps;
    int logical_pins=0,logical_hbts=0;
    double logical_cap_ff=0.0;
    // Part of the immutable electrical image, owned by the same exact
    // geometry/AP/peer key and frozen model lifetime as this Evaluation.
    // Resource pricing may change cost/validity but never this response.
    std::shared_ptr<const grouped_logical_rc::LogicalTimingEvaluation> logical_response;
    const Model* response_model=nullptr;
    int response_route=-1;
};

// Call only with a fresh Evaluation or one returned by the existing checked
// electrical-cache/admission path. No routing or STA mutation intervenes.
inline const grouped_logical_rc::LogicalTimingEvaluation* retainedGroupedResponse(
        const Model& model,int id,const Evaluation* score) {
    return endpointResponseReuseEnabled() && score && score->valid &&
        score->initial_logical_timing && score->ceff_used &&
        score->response_model==&model && score->response_route==id &&
        score->logical_response && score->logical_response->valid?
        score->logical_response.get():nullptr;
}

// Derive a side image from the current grouped tree. Terminal identity and
// access layers come from the input mapping, so colocated terminals retain
// their own loads and pin layers. Electrical values are assigned by the
// complete-logical-net kernel, never by PALA's folded boundary capacitance.
// MYGR_TIMING_PRICE_SCOPE=topn (default off: timingUm == config().timing_um_per_ps bit-for-bit): the timing price of nets inside the
// MYGR_TREE3D_TOPN gate (tree3d_gate_host, db net id) is multiplied by k = MYGR_TIMING_PRICE_MULT (value derived per case in
// notes/struct_timing_scope.md); every other net keeps k=1.  Replaces the global MYGR_TIMING_PRICE_MULT (timing_owner.hpp skips it).
// Scoped readers: initialSideImage, evaluateLegacyElectrical, evaluateElectrical, searchPrice, hbtSiteTc; not app.cpp split dJ / CoreFlow tree.
inline bool timingScopeOn() {
    static const bool v=[]{const char* e=std::getenv("MYGR_TIMING_PRICE_SCOPE");return e && std::string(e)=="topn";}();
    return v;
}
inline double timingScopeK() {
    static const double k=[]{const char* e=std::getenv("MYGR_TIMING_PRICE_MULT");const double x=e?std::atof(e):0.0;
        if(!(x>0.0)) throw std::runtime_error("MYGR_TIMING_PRICE_SCOPE=topn needs MYGR_TIMING_PRICE_MULT=k>0");return x;}();
    return k;
}
inline bool timingScoped(int id) {
    if(!timingScopeOn()) return false;
    const int o=nets[id].original_net_id;const auto& gate=tree3d_gate_host();
    return o>=0 && o<(int)gate.size() && gate[o];
}
inline double timingUm(int id) {
    const double base=routing_objective::config().timing_um_per_ps;
    return timingScoped(id)?base*timingScopeK():base;
}
inline bool initialSideImage(const Model& m,int id,const Tree& t,
                             grouped_logical_rc::SideRcImage& image,Evaluation& out) {
    const int original=nets[id].original_net_id;
    image.original_net=original;
    const auto* identity=timing::timingOwner().initialTreeNetIdentity(original);
    if(!identity || original<0 || original>=(int)db::nets.size()) {
        out.failure_stage="initial_terminal_identity";return false;
    }
    std::map<Vertex,unsigned> ports;
    for(const auto& n:t.nodes) if(n.required) ports.emplace(n.vertex,0);
    const auto& c=routing_objective::config();
    for(const auto& e:t.edges) for(const auto& s:e.path.steps) {
        if(s.resource.kind==hc::ResourceKind::Portal) {
            const auto& lo=s.from.die<s.to.die?s.from:s.to;
            const auto& hi=s.from.die<s.to.die?s.to:s.from;
            ports[lo]|=1U<<m.local(m.gL);ports[hi]|=1U<<m.local(m.gU);
            image.segments.push_back({{m.gL,lo.point.x,lo.point.y},
                {m.gU,hi.point.x,hi.point.y},timing::SegmentKind::Hbt});
            // HBT electrical R/C stays in the image; its dynamic landing
            // and scarcity fees are added only by current resource pricing.
        } else {
            const int g=m.group(s.resource);
            ports[s.from]|=1U<<m.local(g);ports[s.to]|=1U<<m.local(g);
            image.segments.push_back({{g,s.from.point.x,s.from.point.y},
                {g,s.to.point.x,s.to.point.y},timing::SegmentKind::Wire});
            const double length=m.length(s.from,s.to);out.pt_wire_um+=length;out.cost+=length;
        }
    }
    const auto& dbnet=db::nets[original];
    for(int k=0;k<(int)identity->db_to_problem.size();++k) {
        std::vector<int> access;
        auto add=[&](int encoded) {
            if(encoded>=0 && std::find(access.begin(),access.end(),encoded)==access.end())
                access.push_back(encoded);
        };
        if(k<(int)dbnet.committed_pin_access.size()) add(dbnet.committed_pin_access[k]);
        if(k<(int)dbnet.preferred_pin_access.size()) add(dbnet.preferred_pin_access[k]);
        if(k<(int)dbnet.pin_access_groups.size()) for(int encoded:dbnet.pin_access_groups[k]) add(encoded);
        bool found=false;
        for(int encoded:access) {
            if(encoded<0 || encoded>=db::L*X*Y) continue;
            const auto a=IDX_decode(map_db_encoded_pin_to_route_encoded(encoded));
            const int l=a.l;
            if(l<0 || l>=(int)m.group_of_layer.size()) continue;
            const int g=m.group_of_layer[l];
            if(g<0 || g>=m.G) continue;
            const Vertex v{m.g_die[g],{a.x,a.y}};
            const auto p=ports.find(v);if(p==ports.end()) continue;
            p->second|=1U<<m.local(g);
            image.pins.push_back({{g,a.x,a.y},0.0,false});
            image.terminal_id.push_back(identity->db_to_problem[k]);found=true;break;
        }
        if(!found) {out.failure_stage="initial_pin_access";out.failed_pin=k;return false;}
    }
    for(const auto& [v,mask]:ports) if(mask&(mask-1)) {
        const int base=m.groupBase(v.die);
        const int lo=base+__builtin_ctz(mask),hi=base+31-__builtin_clz(mask);
        image.segments.push_back({{lo,v.point.x,v.point.y},{hi,v.point.x,v.point.y},timing::SegmentKind::Via});
        const double price=c.via_um*m.hops(lo,hi);out.pt_via_um+=price;out.cost+=price;
    }
    return true;
}

// These are search prices only. The final candidate cost below always uses
// Ceff (or the unit's fixed linear mode). Extract prices on this side's own
// resources from the joined tree, including the peer's upstream/downstream RC.
inline void initialRcSearchPrices(const Model& m,int id,const Tree& t,
                                 const grouped_logical_rc::LogicalTimingEvaluation& joined,
                                 Evaluation& out) {
    const auto& rc=joined.tree;const auto& c=routing_objective::config();
    const int unit=initialUnit(id);
    const auto& electrical=timing::timingOwner().initialTreeElectricalInputs();
    const double driver_price=electrical[initial_logical_units[unit].source_net].driver_load_price;
    double wsum=0;for(double w:joined.pin_weights) wsum+=w;
    const auto grad=timing::rcGradient(rc,joined.pin_weights,wsum>0?driver_price/wsum:0.0);
    const auto own=m.usage(id,t);std::vector<double> lengths(m.G,0.0);double via_count=0;
    std::set<Vertex> own_points;
    for(const auto& p:t.nodes) own_points.insert(p.vertex);
    for(const auto& e:t.edges) for(const auto& s:e.path.steps) {
        own_points.insert(s.from);own_points.insert(s.to);
    }
    for(std::size_t i=1;i<rc.nodes.size();++i) {
        const auto& n=rc.nodes[i];const int g=n.at.layer;
        const double price=timingUm(id)*(grad.g_r_ps_per_ohm[i]*n.r_ohm+grad.g_c_ps_per_ff[i]*n.c_ff);
        if(n.kind==timing::SegmentKind::Wire) {
            const auto& a=rc.nodes[n.parent].at;
            const double len=m.length({m.g_die[g],{a.x,a.y}},{m.g_die[g],{n.at.x,n.at.y}});
            Vertex at{m.g_die[g],{a.x,a.y}},end{m.g_die[g],{n.at.x,n.at.y}};double prefix=0;
            while(at!=end) {
                Vertex next=at;
                if(at.point.x!=end.point.x) next.point.x+=at.point.x<end.point.x?1:-1;
                else next.point.y+=at.point.y<end.point.y?1:-1;
                Ref resource;m.resources.resourceBetween(at,next,resource,m.g_level[g]);
                const double step=m.length(at,next);
                if(own.find(resource)!=own.end()) {
                    const double fraction=(prefix+step*.5)/len;
                    out.rc_prices[resource]={timing::kPsPerOhmFf*grad.w[i]*(n.c_down_ff+n.c_ff*(1-fraction)),
                        grad.driver_ps_per_ff+grad.q_ps_per_ff[i]+timing::kPsPerOhmFf*grad.w[i]*n.r_ohm*fraction};
                    lengths[g]+=step;out.wire_price[g]+=price*step/len;
                }
                prefix+=step;at=next;
            }
        } else if(n.kind!=timing::SegmentKind::Hbt) {
            const Vertex at{m.g_die[g],{n.at.x,n.at.y}};
            if(own_points.count(at)) {
                out.turn_price+=price;++via_count;
            }
        }
    }
    for(int g=0;g<m.G;++g) if(lengths[g]>0) out.wire_price[g]/=lengths[g];
    if(via_count>0) out.turn_price/=via_count;
}

// MYGR_CRIT_REALLEN_J=1 (default off): sum over wires of corr_um*(1+price per um) for the listed db nets of one route/unit.
// Same term as searchPrice's end-segment block, here for J because the unified pattern repair reads no search price.
inline double critRealLenJ(const Model& m,int id,const timing::RouteRcTree& rc,const timing::RcGradient& grad,const std::vector<int>& db_nets) {
    double um=0;
    for(std::size_t i=1;i<rc.nodes.size();++i) {
        const auto& n=rc.nodes[i];
        if(n.kind!=timing::SegmentKind::Wire) continue;
        const auto& a=rc.nodes[n.parent].at;
        const int g=n.at.layer;
        const double len=m.length({m.g_die[g],{a.x,a.y}},{m.g_die[g],{n.at.x,n.at.y}});
        if(!(len>0)) continue;
        const bool x=a.x!=n.at.x;
        const bool up=x?a.x<n.at.x:a.y<n.at.y;
        const int fx=up?a.x:n.at.x,fy=up?a.y:n.at.y,sx=up?n.at.x:a.x,sy=up?n.at.y:a.y;
        double corr=0;
        for(int o:db_nets) corr+=crit_real_len::edgeCorrUm(o,x?0:1,fx,fy,sx,sy);
        if(corr==0.0) continue;
        corr=std::max(corr,-len);
        const double price=timingUm(id)*(grad.g_r_ps_per_ohm[i]*n.r_ohm+grad.g_c_ps_per_ff[i]*n.c_ff)/len;
        um+=corr*(1+price);
    }
    return um;
}
inline bool critRealLenJOn(const std::vector<int>& db_nets) {
    if(!crit_real_len::inJ()) return false;
    for(int o:db_nets) if(crit_real_len::critical(o)) return true;
    return false;
}

// Build the H/V-port RC tree with the production pi-tree/gradient kernel.
// A junction using both orientations has one via edge; shared branches do
// not each pay for a copy of that edge.
inline Evaluation evaluateLegacyElectrical(const Model& m,int net_id,const Tree& t,
                                           bool need_search_prices) {
    Evaluation out;out.wire_price.assign(m.G,0.0);
    // R1.9: ports as a vector sorted by Vertex with OR-merged masks (the
    // std::map it replaces had the same keys and iteration order).
    std::vector<std::pair<Vertex,unsigned>> ports;
    std::vector<timing::RouteSegment> segments;
    {std::size_t n=0;for(const auto& e:t.edges) n+=e.path.steps.size();ports.reserve(2*n);segments.reserve(n);}
    auto add_port=[&](const Vertex& v,unsigned bit) {ports.push_back({v,bit});};
    const auto& cfg=td::palaTiming(); const auto& c=routing_objective::config();
    for(const auto& e:t.edges) for(const auto& s:e.path.steps) {
        if(s.resource.kind==hc::ResourceKind::Portal) {
            // A metal-sharing HBT: lower die V group to upper die H group; a
            // wire of the other direction at either end adds its turn via.
            const Vertex& lo=s.from.die<s.to.die?s.from:s.to;
            const Vertex& hi=s.from.die<s.to.die?s.to:s.from;
            add_port(lo,1U<<m.local(m.gL));add_port(hi,1U<<m.local(m.gU));
            segments.push_back({{m.gL,lo.point.x,lo.point.y},{m.gU,hi.point.x,hi.point.y},
                timing::SegmentKind::Hbt});
            // Current HBT landing/scarcity fees belong to priceEvaluationInPlace;
            // the complete HBT R/C remains in the electrical tree.
            continue;
        }
        int g=m.group(s.resource), d=m.local(g);
        add_port(s.from,1U<<d);add_port(s.to,1U<<d);
        segments.push_back({{g,s.from.point.x,s.from.point.y},{g,s.to.point.x,s.to.point.y},timing::SegmentKind::Wire});
        out.pt_wire_um+=m.length(s.from,s.to);out.cost+=m.length(s.from,s.to);
    }
    std::sort(ports.begin(),ports.end(),[](const auto& a,const auto& b){return a.first<b.first;});
    {std::size_t w=0;
     for(std::size_t i=0;i<ports.size();++i) {
         if(w>0 && !(ports[w-1].first<ports[i].first)) ports[w-1].second|=ports[i].second;
         else ports[w++]=ports[i];
     }
     ports.resize(w);}
    auto port_mask=[&](const Vertex& v)->unsigned* {
        auto it=std::lower_bound(ports.begin(),ports.end(),v,[](const auto& a,const Vertex& b){return a.first<b;});
        return it!=ports.end() && !(v<it->first) ? &it->second : nullptr;
    };
    const int original=nets[net_id].original_net_id;
    const auto drv=ceff_driver_inputs.find(original);
    if(drv!=ceff_driver_inputs.end()) {
        const auto& d=drv->second;
        out.ceff_arc_count=d.drv_arcs.size();
        for(const auto& arc:d.drv_arcs) out.ceff_delay_adjoint_sum+=arc.delay_adjoint;
        out.ceff_slew_price=d.drv_ceff2?d.drv_slew_price:0.0;
    }
    const td::PalaNetWeights* weights=original>=0 && original<(int)cfg.nets.size() && cfg.nets[original].active?
        &cfg.nets[original]:nullptr;
    std::vector<timing::RcPin> pins;std::vector<double> pin_weights;
    auto locate=[&](const std::array<int,3>& p,int index,Vertex& v) {
        v={p[0],{p[1],p[2]}};
        if(port_mask(v)) return true;
        if(weights && index<(int)weights->alternates.size()) for(const auto& a:weights->alternates[index]) {
            v={a[0],{a[1],a[2]}};if(port_mask(v)) return true;
        }
        return false;
    };
    auto pin_group=[&](Vertex v) {
        // The lowest group the tree uses here, unless a pin fixes it.
        unsigned& slot=*port_mask(v);  // v came from locate(): present
        const unsigned mask=slot;
        int g=m.groupBase(v.die)+(mask?__builtin_ctz(mask):m.groupCount(v.die)-1);
        if(m.levels==1) g=2*v.die+((mask&1)?0:1);
        for(int p:nets[net_id].pins) { auto q=IDX_decode(p);
            if(q.x==v.point.x && q.y==v.point.y && three_d_layer_to_die[q.l]==v.die) {
                g=m.levels==1?2*v.die+db::layers[q.l+1].dir:m.group_of_layer[q.l]; break;
            }
        }
        slot|=1U<<m.local(g);return g;
    };
    if(weights && !t.edges.empty()) {
        Vertex v;
        if(weights->sink_cap_ff.size()!=weights->sinks.size() ||
           weights->sink_weight.size()!=weights->sinks.size()) {
            out.failure_stage="pinweights";return out;
        }
        if(!locate(weights->driver,0,v)) {
            out.failure_stage="pinlocate_driver";out.failed_pin=0;return out;
        }
        pins.push_back({{pin_group(v),v.point.x,v.point.y},0,true});pin_weights.push_back(0);
        for(size_t i=0;i<weights->sinks.size();++i) {
            if(!locate(weights->sinks[i],i+1,v)) {
                out.failure_stage="pinlocate_sink";out.failed_pin=static_cast<int>(i)+1;return out;
            }
            pins.push_back({{pin_group(v),v.point.x,v.point.y},weights->sink_cap_ff[i],false});
            pin_weights.push_back(weights->sink_weight[i]);
        }
    }
    for(const auto& [v,mask]:ports) if(mask&(mask-1)) {
        // One via stack from the lowest to the highest group used here.
        const int base=m.groupBase(v.die),lo=base+__builtin_ctz(mask),hi=base+31-__builtin_clz(mask);
        segments.push_back({{lo,v.point.x,v.point.y},{hi,v.point.x,v.point.y},timing::SegmentKind::Via});
        out.pt_via_um+=c.via_um*m.hops(lo,hi);out.cost+=c.via_um*m.hops(lo,hi);
    }
    if(weights && !segments.empty()) {
        timing::RouteRcTree rc;
        const auto status=timing::buildRouteRcTree(m.rc,segments,pins,rc,false);
        out.rc_status=static_cast<int>(status);
        if(status!=timing::RcTreeStatus::Ok) {out.failure_stage="rcbuild";return out;}
        double wsum=0;for(double w:pin_weights) wsum+=w;
        const double driver=wsum>0?weights->reff_wtot/wsum:0;
        out.loss_ps=timing::timingLossPs(rc,pin_weights,driver);
        if(drv!=ceff_driver_inputs.end() && drv->second.drv_ok) {
            const auto& d=drv->second;
            out.ceff_attempted=true;
            ceff::DriverCost priced;
            try {
                priced=ceff::driverCost(rc,d.drv_arcs,out.ceff_slew_price);
                // Failed prechecks have no solve response. Complete their
                // diagnostics only; successful candidates reduce RC once.
                if(!priced.valid && !priced.solve_attempted) {
                    priced.response.y=ceff::routeMoments(rc);
                    priced.response.pi=ceff::piFromMoments(priced.response.y);
                }
            } catch(const std::overflow_error&) {
                out.failure_stage="ceff_moment_overflow";return out;
            } catch(const std::invalid_argument&) {
                out.failure_stage="ceff_rc_invalid";return out;
            }
            out.ceff_pricing=priced;out.ceff_result=priced.response;
            // Copy the actual failed waveform before rejecting it. Only the
            // serial baseline prepass may choose a whole-net linear mode;
            // individual candidates never switch models after a solve failure.
            if(!priced.valid) {
                if(std::strcmp(priced.failure_reason,"model_invalid")==0)
                    out.failure_stage="ceff_model_unavailable";
                else if(std::strcmp(priced.failure_reason,"price_precheck")==0)
                    out.failure_stage="price_precheck";
                else if(std::strcmp(priced.failure_reason,"solve_nonconverged")==0)
                    out.failure_stage="ceff_nonconverged";
                else if(std::strcmp(priced.failure_reason,"empty_tree")==0)
                    out.failure_stage="ceff_rc_invalid";
                else out.failure_stage="ceff_nonfinite";
                return out;
            }
            // timingLossPs contains exactly this old driver-load term. The
            // new term is sum_arc adjoint*max_RF delay + Ps*max_all_RF slew;
            // neither load slope nor its model-G slew duplicate remains.
            out.removed_linear_driver_loss_ps=driver*wsum*timing::totalCapFf(rc);
            out.loss_ps-=out.removed_linear_driver_loss_ps;
            out.loss_ps+=priced.loss_ps;
            out.ceff_used=true;
        }
        if(repairGuard()) {out.sink_ps.resize(pins.size()-1);
            for(size_t i=0;i+1<pins.size();++i) out.sink_ps[i]=timing::pinElmorePs(rc,(int)i+1);}
        if(need_search_prices) {
        const auto grad=timing::rcGradient(rc,pin_weights,driver);
        std::vector<double> lengths(m.G,0.0);
        double via_count=0;
        for(size_t i=1;i<rc.nodes.size();++i) {
            const auto& n=rc.nodes[i];int g=n.at.layer;
            const double price=timingUm(net_id)*(grad.g_r_ps_per_ohm[i]*n.r_ohm+grad.g_c_ps_per_ff[i]*n.c_ff);
            if(n.kind==timing::SegmentKind::Wire) {
                const auto& a=rc.nodes[n.parent].at;
                double len=m.length({m.g_die[g],{a.x,a.y}},{m.g_die[g],{n.at.x,n.at.y}});
                lengths[g]+=len;out.wire_price[g]+=price;
                Vertex at{m.g_die[g],{a.x,a.y}}, end{m.g_die[g],{n.at.x,n.at.y}};
                double prefix=0;
                while(at!=end) {
                    Vertex next=at;
                    if(at.point.x!=end.point.x) next.point.x+=at.point.x<end.point.x?1:-1;
                    else next.point.y+=at.point.y<end.point.y?1:-1;
                    Ref resource;m.resources.resourceBetween(at,next,resource,m.g_level[g]);
                    const double step=m.length(at,next), fraction=(prefix+step*.5)/len;
                    out.rc_prices[resource]={timing::kPsPerOhmFf*grad.w[i]*(n.c_down_ff+n.c_ff*(1-fraction)),
                        grad.driver_ps_per_ff+grad.q_ps_per_ff[i]+timing::kPsPerOhmFf*grad.w[i]*n.r_ohm*fraction};
                    prefix+=step;at=next;
                }
            } else if(n.kind!=timing::SegmentKind::Hbt) { out.turn_price+=price;via_count+=1; }
        }
        for(int g=0;g<m.G;++g) if(lengths[g]>0) out.wire_price[g]/=lengths[g];
        if(via_count>0) out.turn_price/=via_count;
        }
        out.pt_time_um=timingUm(net_id)*out.loss_ps;out.cost+=timingUm(net_id)*out.loss_ps;if(timingScopeOn()) out.timing_price_um=timingUm(net_id);
        if(crit_real_len::inJ() && critRealLenJOn({original})) {
            const double um=critRealLenJ(m,net_id,rc,timing::rcGradient(rc,pin_weights,driver),{original});
            out.pt_wire_um+=um;out.cost+=um;
        }
    }
    // This result contains complete electrical/geometry terms, before the
    // current ledger's hard capacity checks and congestion potential.
    out.valid=true;
    return out;
}

inline Evaluation evaluateElectrical(const Model& m,int id,const Tree& t,
                                     bool need_search_prices,bool retry_initial_lock=false) {
    const int index=initialUnit(id);
    if(index<0) return evaluateLegacyElectrical(m,id,t,need_search_prices);
    Evaluation out;out.initial_logical_timing=true;out.wire_price.assign(m.G,0.0);
    if(initial_unit_locked[index] && !retry_initial_lock) {out.failure_stage="initial_baseline_unscorable";return out;}
    if(!initial_current_trees) {out.failure_stage="initial_peer_unavailable";return out;}
    const auto& unit=initial_logical_units[index];
    std::vector<grouped_logical_rc::SideRcImage> sides;
    for(int side=0;side<unit.side_count;++side) {
        const int route=initial_logical_routes[index][side];
        const Tree& tree=route==id?t:initial_current_trees->at(route);
        grouped_logical_rc::SideRcImage image;Evaluation ignored;
        auto& detail=route==id?out:ignored;
        if(!initialSideImage(m,route,tree,image,detail)) {
            if(route!=id) {out.failure_stage=ignored.failure_stage;out.failed_pin=ignored.failed_pin;}
            return out;
        }
        sides.push_back(std::move(image));
    }
    const auto& electrical=timing::timingOwner().initialTreeElectricalInputs();
    const bool retain=endpoint_response_requested && unit.side_count==1 &&
        unit.mode==grouped_logical_rc::TimingMode::Ceff;
    auto joined=grouped_logical_rc::evaluate(m.rc,unit,sides,{&electrical},retain);
    out.rc_status=(int)joined.rc_status;
    out.logical_pins=(int)joined.tree.pin_node.size();
    out.logical_cap_ff=timing::totalCapFf(joined.tree);
    for(const auto& n:joined.tree.nodes) out.logical_hbts+=n.kind==timing::SegmentKind::Hbt;
    out.ceff_attempted=unit.mode==grouped_logical_rc::TimingMode::Ceff &&
        joined.rc_status==timing::RcTreeStatus::Ok;
    out.ceff_pricing=joined.driver;out.ceff_result=joined.driver.response;
    out.ceff_arc_count=electrical[unit.source_net].driver_arcs.size();
    for(const auto& arc:electrical[unit.source_net].driver_arcs)
        out.ceff_delay_adjoint_sum+=arc.delay_adjoint;
    out.ceff_slew_price=electrical[unit.source_net].driver_slew_price;
    if(!joined.valid) {out.failure_stage=joined.failure;return out;}
    out.loss_ps=joined.loss_ps;out.ceff_used=unit.mode==grouped_logical_rc::TimingMode::Ceff;
    if(repairGuard()) {
        const auto& cfg=td::palaTiming();
        std::map<std::tuple<int,int,int>,double> node_delay;
        for(const auto& node:joined.tree.nodes)
            node_delay.emplace(std::make_tuple(node.at.layer,node.at.x,node.at.y),node.elmore_ps);
        for(int side=0;side<unit.side_count;++side) {
            const int route=initial_logical_routes[index][side];
            const int original=nets[route].original_net_id;
            if(original<0 || original>=(int)cfg.nets.size()) {
                out.failure_stage="initial_guard_mapping";return out;
            }
            const auto& w=cfg.nets[original];const auto& own=sides[side];
            std::vector<double> delays;
            std::unordered_map<int,std::size_t> terminal_pin;
            terminal_pin.reserve(own.terminal_id.size());
            for(std::size_t pin=0;pin<own.terminal_id.size();++pin)
                terminal_pin.emplace(own.terminal_id[pin],pin);
            for(int terminal:w.sink_terminal) {
                const auto pin=terminal_pin.find(terminal);
                if(pin==terminal_pin.end()) {out.failure_stage="initial_guard_terminal";return out;}
                const auto& at=own.pins[pin->second].node;
                const auto node=node_delay.find(std::make_tuple(at.layer,at.x,at.y));
                if(node==node_delay.end()) {out.failure_stage="initial_guard_node";return out;}
                delays.push_back(node->second);
            }
            if(route==id) out.sink_ps=std::move(delays);
            else out.peer_sink_ps.emplace_back(route,std::move(delays));
        }
    }
    if(need_search_prices) initialRcSearchPrices(m,id,t,joined,out);
    if(crit_real_len::inJ() && critRealLenJOn(unit.original_nets)) {
        double wsum=0;for(double w:joined.pin_weights) wsum+=w;
        const double um=critRealLenJ(m,id,joined.tree,timing::rcGradient(joined.tree,joined.pin_weights,wsum>0?electrical[unit.source_net].driver_load_price/wsum:0.0),unit.original_nets);
        out.pt_wire_um+=um;out.cost+=um;
    }
    const auto& c=routing_objective::config();
    out.pt_time_um=timingUm(id)*out.loss_ps;out.cost+=out.pt_time_um;if(timingScopeOn()) out.timing_price_um=timingUm(id);
    if(retain) {
        out.logical_response=std::make_shared<const grouped_logical_rc::LogicalTimingEvaluation>(std::move(joined));
        out.response_model=&m;out.response_route=id;
    }
    out.valid=true;
    return out;
}

// Always reprice against the current removed-incumbent resource background.
// Electrical caches never own capacity, demand, via footprint or HBT fees.
inline void priceEvaluationInPlace(const Model& m,int id,const Tree& t,Evaluation& out,
                                   const Usage* prepared_usage=nullptr) {
    if(!out.valid) return;
    out.valid=false;
    // Frozen electrical results contain no demand-dependent HBT fee. Charge
    // each original portal step now, against the same own-removed background
    // as capacity/congestion. Do not replace this by a cached total or a
    // unique-site sum: preserve the original per-step accounting.
    out.pt_hbt_um=0;
    for(const auto& e:t.edges) for(const auto& step:e.path.steps)
        if(step.resource.kind==hc::ResourceKind::Portal) {
            const auto& lo=step.from.die<step.to.die?step.from:step.to;
            const auto& hi=step.from.die<step.to.die?step.to:step.from;
            const double fee=hbtPriceUm(m,lo,hi);
            out.pt_hbt_um+=fee;out.cost+=fee;
        }
    Usage current_usage;
    if(!preparedRouteUsage() || !prepared_usage) {
        current_usage=m.usage(id,t);prepared_usage=&current_usage;
    } else ++route_usage_work.reuses;
    for(const auto& [r,v]:*prepared_usage) {
        const double cap=m.resources.capacity(r),before=gdemand(m,r);
        if(r.kind==hc::ResourceKind::Portal) {
            if(before+v>cap+1e-9) {out.failure_stage="portal_capacity";return;}
        } else {
            if(cap<=1e-9) {out.failure_stage="resource_capacity";return;}
            const double price=routing_objective::resourceDeltaUm(cap,before,v);
            out.pt_cong_um+=price;out.cost+=price;
        }
    }
    out.valid=std::isfinite(out.cost);
    if(!out.valid) out.failure_stage="cost_nonfinite";
    return;
}

inline Evaluation priceEvaluation(const Model& m,int id,const Tree& t,Evaluation out,
                                  const Usage* prepared_usage=nullptr) {
    priceEvaluationInPlace(m,id,t,out,prepared_usage);return out;
}

// Search incumbents need RC gradient maps. A final candidate comparison
// needs the same whole-logical RC/Ceff and sink guards, but no search map.
inline Evaluation evaluate(const Model& m,int id,const Tree& t,bool need_search_prices=true,
                           const Usage* prepared_usage=nullptr) {
    return priceEvaluation(m,id,t,evaluateElectrical(m,id,t,need_search_prices),prepared_usage);
}
inline Evaluation evaluateLegacy(const Model& m,int id,const Tree& t,bool need_search_prices=true) {
    return priceEvaluation(m,id,t,evaluateLegacyElectrical(m,id,t,need_search_prices));
}

// One cache belongs to one serial density phase. Source/Liberty inputs,
// timing weights, model technology, group mapping and objective scales are
// frozen for that phase; destroy/clear this cache before any timing bind or
// technology/model change. Routes, AP choices and mandatory topology are
// explicitly keyed below. Demand/capacity are deliberately not keys.
class FrozenElectricalCache {
    struct Entry {
        std::vector<std::uint64_t> key;
        Evaluation score;
        double electrical_cost=0;
        bool electrical_valid=false;
        const char* electrical_failure="none";
        std::uint64_t revision=0;
    };
    const Model& model;
    const bool allow_legacy_keys;
    std::map<int,Entry> entries;
    std::set<int> reviewed_fallbacks;
    Evaluation uncached;
    std::uint64_t next_revision=0;
    static void integer(std::vector<std::uint64_t>& key,long long value) {
        key.push_back(static_cast<std::uint64_t>(value));
    }
    static void real(std::vector<std::uint64_t>& key,double value) {
        std::uint64_t bits;std::memcpy(&bits,&value,sizeof(bits));key.push_back(bits);
    }
    static void vertex(std::vector<std::uint64_t>& key,const Vertex& v) {
        integer(key,v.die);integer(key,v.point.x);integer(key,v.point.y);
    }
    static void vector(std::vector<std::uint64_t>& key,const std::vector<int>& values) {
        integer(key,values.size());for(int value:values) integer(key,value);
    }
    static void tree(std::vector<std::uint64_t>& key,const Tree& t) {
        integer(key,t.home_die);integer(key,t.allow_metal_sharing);
        integer(key,t.paired_hbt_macro_contracted);integer(key,t.single_hbt_pair_only);
        integer(key,t.nodes.size());
        for(const auto& n:t.nodes) {vertex(key,n.vertex);integer(key,n.tag);integer(key,n.required);}
        integer(key,t.edges.size());
        for(const auto& e:t.edges) {
            integer(key,e.first);integer(key,e.second);real(key,e.demand);
            integer(key,e.step_demands.size());for(double d:e.step_demands) real(key,d);
            integer(key,e.path.vertices.size());for(const auto& v:e.path.vertices) vertex(key,v);
            integer(key,e.path.steps.size());
            for(const auto& s:e.path.steps) {
                vertex(key,s.from);vertex(key,s.to);
                integer(key,static_cast<int>(s.resource.kind));integer(key,s.resource.index);
            }
        }
    }
 public:
    // Exact route/AP identity within a frozen electrical-model epoch. The
    // caller must end that epoch before a timing bind or criticality refresh.
    static bool inputKey(int id,const Tree& own,std::vector<std::uint64_t>& key) {
        ++route_usage_work.keys;
        const int index=initialUnit(id);
        if(index<0 || index>=int(initial_logical_units.size()) || !initial_current_trees) return false;
        const auto& unit=initial_logical_units[index];
        integer(key,id);integer(key,index);integer(key,initial_unit_locked[index]);
        integer(key,f3dgr::hbt_site_topology_revision);
        integer(key,unit.source_net);integer(key,unit.source_terminal);integer(key,unit.side_count);
        integer(key,static_cast<int>(unit.mode));real(key,unit.bond_r_ohm);real(key,unit.bond_c_ff);
        vector(key,unit.original_nets);integer(key,unit.boundary_terminals.size());
        for(const auto& boundary:unit.boundary_terminals) vector(key,boundary);
        integer(key,unit.mandatory_bonds.size());
        for(const auto& bond:unit.mandatory_bonds) {
            integer(key,bond.connection);
            for(int side:bond.side_indices) integer(key,side);
            for(int terminal:bond.terminals) integer(key,terminal);
        }
        const auto& routes=initial_logical_routes[index];vector(key,routes);
        for(int route:routes) {
            if(route<0 || route>=int(initial_current_trees->size()) || route>=int(nets.size())) return false;
            tree(key,route==id?own:initial_current_trees->at(route));
            const int original=nets[route].original_net_id;integer(key,original);
            if(original<0 || original>=int(db::nets.size())) return false;
            const auto* identity=timing::timingOwner().initialTreeNetIdentity(original);
            if(!identity) return false;
            vector(key,identity->db_to_problem);
            const auto& n=db::nets[original];
            vector(key,n.committed_pin_access);vector(key,n.preferred_pin_access);
            integer(key,n.pin_access_groups.size());
            for(const auto& group:n.pin_access_groups) vector(key,group);
        }
        return true;
    }
    static bool patternKey(int id,const Tree& own,std::vector<std::uint64_t>& key) {
        if(initialUnit(id)>=0) return inputKey(id,own,key);
        ++route_usage_work.keys;
        if(id<0 || id>=int(nets.size())) return false;
        integer(key,id);integer(key,-1);integer(key,f3dgr::hbt_site_topology_revision);
        tree(key,own);vector(key,nets[id].pins);
        const int original=nets[id].original_net_id;integer(key,original);
        if(original>=0 && original<int(db::nets.size())) {
            const auto& n=db::nets[original];
            vector(key,n.committed_pin_access);vector(key,n.preferred_pin_access);
            integer(key,n.pin_access_groups.size());
            for(const auto& group:n.pin_access_groups) vector(key,group);
        }
        return true;
    }
 public:
    // Valid only while the caller owns an exclusive logical-unit wave. The
    // scheduler freezes peer trees, APs and electrical models through commit;
    // resources remain live and are always repriced at consumption.
    struct PreparedIncumbent {
        const FrozenElectricalCache* owner=nullptr;
        int route=-1,unit=-1;
        std::uint64_t revision=0,topology_revision=0;
    };
    PreparedIncumbent preparedIncumbent(int id) const {
        const auto found=entries.find(id);
        if(found==entries.end()) return {};
        return {this,id,initialUnit(id),found->second.revision,
                f3dgr::hbt_site_topology_revision};
    }
    bool matchesPreparedIncumbent(int id,const PreparedIncumbent& token) const {
        if(token.owner!=this || token.route!=id || token.unit!=initialUnit(id) ||
           token.topology_revision!=f3dgr::hbt_site_topology_revision) return false;
        const auto found=entries.find(id);
        return found!=entries.end() && found->second.revision==token.revision;
    }
    const Evaluation& repricePreparedIncumbent(int id,const Tree& own,
                                              const Usage* prepared_usage) {
        auto& entry=entries.at(id);
        ++hits;
        auto& score=entry.score;
        score.cost=entry.electrical_cost;score.pt_cong_um=0;score.pt_hbt_um=0;
        score.valid=entry.electrical_valid;score.failure_stage=entry.electrical_failure;
        priceEvaluationInPlace(model,id,own,score,prepared_usage);
        return score;
    }
    std::uint64_t hits=0,misses=0,bypassed=0,invalidations=0;
    explicit FrozenElectricalCache(const Model& m,bool legacy_keys=false):model(m),allow_legacy_keys(legacy_keys) {}
    FrozenElectricalCache(const FrozenElectricalCache&)=delete;
    FrozenElectricalCache& operator=(const FrozenElectricalCache&)=delete;
    void clear() {entries.clear();reviewed_fallbacks.clear();}
    bool fallbackReviewPending(int id) const {return reviewed_fallbacks.count(id)==0;}
    void markFallbackReviewed(int id) {reviewed_fallbacks.insert(id);}
    void invalidate(int id) {
        const int unit=initialUnit(id);
        if(unit>=0 && unit<int(initial_logical_routes.size()))
            for(int route:initial_logical_routes[unit]) invalidations+=entries.erase(route);
        else invalidations+=entries.erase(id);
    }
    // Reference remains valid until this entry is queried again/invalidated.
    // Callers use it synchronously, before committing the proposed route.
    const Evaluation& incumbent(int id,const Tree& own,bool need_search_prices=true,
                                const Usage* prepared_usage=nullptr) {
        std::vector<std::uint64_t> key;
        if(!(allow_legacy_keys?patternKey(id,own,key):inputKey(id,own,key))) {
            ++bypassed;uncached=evaluate(model,id,own,need_search_prices,prepared_usage);return uncached;
        }
        auto& entry=entries[id];
        if(entry.key!=key) {
            ++misses;entry.key=std::move(key);
            entry.revision=++next_revision;
            entry.score=evaluateElectrical(model,id,own,true);
            entry.electrical_cost=entry.score.cost;
            entry.electrical_valid=entry.score.valid;
            entry.electrical_failure=entry.score.failure_stage;
        } else ++hits;
        auto& score=entry.score;
        score.cost=entry.electrical_cost;score.pt_cong_um=0;score.pt_hbt_um=0;
        score.valid=entry.electrical_valid;score.failure_stage=entry.electrical_failure;
        priceEvaluationInPlace(model,id,own,score,prepared_usage);
        return score;
    }
};

// Offer the retained no-sharing tree once per route per frozen timing epoch,
// inside existing local repair. No independent routing pass is added. Only
// optional pairs owned by this model qualify; input HBT boundaries stay fixed.
inline const Tree* sharingFallback(const Model& m,int id,const Tree& old,
                                   const FrozenElectricalCache* cache) {
    if(!reconsiderSharing() || MlsDrTile::enabled() || !hasPortal(old) ||
       (cache && !cache->fallbackReviewPending(id))) return nullptr;
    const auto it=m.planar_fallback.find(id);
    if(it==m.planar_fallback.end() || hasPortal(it->second) ||
       !nets[id].selected_hbt_edges.empty()) return nullptr;
    return &it->second;
}

// These three reporting/reference phases freeze trees, peer topology, APs,
// source models, technology and the real demand ledger until workers join.
// Each evaluator sees exactly its own use removed, without changing shared
// demand or the ResourceGraph overflow cache. Per-worker TLS is always restored.
struct FrozenReadEvaluations {
    std::vector<Evaluation> values;
    int workers=1;
    double seconds=0;
};
template<class EvaluateOne>
inline FrozenReadEvaluations evaluateFrozenReadBatch(
    const Model& m,const std::vector<Tree>& trees,const std::vector<int>& ids,
    int threads,EvaluateOne&& evaluate_one) {
    FrozenReadEvaluations batch;batch.values.resize(ids.size());
    std::vector<std::exception_ptr> failures(ids.size());
    const double begin=elapsed_time();
    auto work=[&](std::size_t ordinal) {
        DemandView* previous=demand_view;
        struct Restore {DemandView* old;~Restore(){demand_view=old;}} restore{previous};
        // Do not inherit a stale DemandView from a reused OpenMP worker.
        demand_view=nullptr;
        try {
            const int id=ids[ordinal];const auto& tree=trees.at(id);
            const Usage own=m.usage(id,tree);DemandView view{&own,nullptr};demand_view=&view;
            batch.values[ordinal]=evaluate_one(id,tree);
        } catch(...) {failures[ordinal]=std::current_exception();}
        demand_view=nullptr;
    };
    const int count=threads>0?threads:omp_get_max_threads();
    if(count>1 && ids.size()>1 && !omp_in_parallel()) {
#pragma omp parallel num_threads(count)
        {
#pragma omp single
            batch.workers=omp_get_num_threads();
#pragma omp for schedule(dynamic,1)
            for(int ordinal=0;ordinal<int(ids.size());++ordinal) work(ordinal);
        }
    } else for(std::size_t ordinal=0;ordinal<ids.size();++ordinal) work(ordinal);
    batch.seconds=elapsed_time()-begin;
    // No lock flags, guard references or report rows have been published.
    // Preserve the first exception in original order, after all workers join.
    for(const auto& failure:failures) if(failure) std::rethrow_exception(failure);
    return batch;
}
inline FrozenReadEvaluations evaluateFrozenReadBatch(
    const Model& m,const std::vector<Tree>& trees,const std::vector<int>& ids,int threads=0) {
    return evaluateFrozenReadBatch(m,trees,ids,threads,
        [&](int id,const Tree& tree) {return evaluate(m,id,tree,false);});
}
inline void reportFrozenReadPhase(const char* phase,const FrozenReadEvaluations& batch,
                                 double publish_begin,double begin) {
    const double end=elapsed_time();
    printf("    [grouped-read-phase] phase=%s jobs=%zu workers=%d evaluation_sec=%.6f publish_sec=%.6f total_sec=%.6f gradient=0 ledger=frozen_own_removed\n",
        phase,batch.values.size(),batch.workers,batch.seconds,end-publish_begin,end-begin);
}

inline void initialTimingReportRow(std::ostream& stream,const char* phase,int unit,const Evaluation& e) {
    const auto& u=initial_logical_units[unit];
    stream<<phase<<'\t'<<unit<<'\t'<<u.source_net<<'\t'<<db::nets[u.source_net].name
          <<'\t'<<u.side_count<<'\t'<<initial_logical_routes[unit][0]
          <<'\t'<<(u.side_count>1?initial_logical_routes[unit][1]:-1)<<'\t'
          <<(u.mode==grouped_logical_rc::TimingMode::Ceff?"ceff_nldm":"linear")
          <<'\t'<<(int)initial_unit_locked[unit]<<'\t'<<e.valid<<'\t'<<e.failure_stage
          <<'\t'<<e.logical_pins<<'\t'<<e.logical_hbts<<'\t'<<e.logical_cap_ff
          <<'\t'<<e.ceff_result.ceff<<'\t'<<e.ceff_pricing.loss_ps
          <<'\t'<<e.ceff_pricing.output_slew_ps<<'\t'<<e.loss_ps<<'\t'<<e.cost<<'\n';
}

inline void validateInitialLogicalBaselines(Model& m,const std::vector<Tree>& trees,int threads=0) {
    const double begin=elapsed_time();
    std::ofstream report;
    if(!initial_logical_units.empty()) if(const char* path=std::getenv("MYGR_INITIAL_TREE_REPORT");path && *path) {
        report.open(std::string(path)+".grouped.tsv");
        if(!report) throw std::runtime_error("cannot open grouped initial timing report");
        report<<std::setprecision(17)<<"phase\tunit\tsource_net\tsource_name\tsides\troute0\troute1\tmodel\tlocked\tvalid\tfailure\tpins\thbts\ttotal_cap_ff\tmax_delay_rf_ceff_ff\tdriver_loss_ps\tmax_output_slew_ps\tfull_logical_loss_ps\tside_full_cost_um\n";
    }
    std::vector<int> ids;ids.reserve(initial_logical_units.size());
    for(const auto& routes:initial_logical_routes) ids.push_back(routes[0]);
    const auto batch=evaluateFrozenReadBatch(m,trees,ids,threads);
    const double publish_begin=elapsed_time();
    std::map<std::string,int> failures;int locked=0;
    for(int unit=0;unit<(int)initial_logical_units.size();++unit) {
        const auto& baseline=batch.values[unit];
        // Resource-infeasible incumbents still need the existing recovery
        // path. Only an unscorable electrical baseline freezes topology.
        const bool resource_failure=std::strcmp(baseline.failure_stage,"resource_capacity")==0 ||
            std::strcmp(baseline.failure_stage,"portal_capacity")==0;
        if(!baseline.valid && !resource_failure) {
            initial_unit_locked[unit]=1;++locked;++failures[baseline.failure_stage];
        }
        if(report) initialTimingReportRow(report,"load",unit,baseline);
    }
    if(report) report.flush();
    reportFrozenReadPhase("initial_baseline",batch,publish_begin,begin);
    printf("    [grouped-initial-baselines] units=%zu locked=%d candidate_fallback=0\n",
        initial_logical_units.size(),locked);
    for(const auto& [reason,count]:failures)
        printf("    [grouped-initial-baselines] failure=%s units=%d\n",reason.c_str(),count);
}

inline void reportInitialLogicalFinal(Model& m,const std::vector<Tree>& trees,int threads=0) {
    const char* path=std::getenv("MYGR_INITIAL_TREE_REPORT");
    if(initial_logical_units.empty() || !path || !*path) return;
    const double begin=elapsed_time();
    std::ofstream report(std::string(path)+".grouped.tsv",std::ios::app);
    if(!report) throw std::runtime_error("cannot append grouped initial timing report");
    report<<std::setprecision(17);
    std::vector<int> ids;ids.reserve(initial_logical_units.size());
    for(const auto& routes:initial_logical_routes) ids.push_back(routes[0]);
    const auto batch=evaluateFrozenReadBatch(m,trees,ids,threads);
    const double publish_begin=elapsed_time();
    for(int unit=0;unit<(int)initial_logical_units.size();++unit)
        initialTimingReportRow(report,"final",unit,batch.values[unit]);
    report.flush();
    reportFrozenReadPhase("final_report",batch,publish_begin,begin);
}

inline void buildGroupedGuardReferences(const Model& m,const std::vector<Tree>& trees,int threads=0) {
    const double begin=elapsed_time();
    std::vector<int> ids;
    for(int id=0;id<NET_NUM;++id)
        if(GROUPED_ROUTE_READY[id] && !trees[id].edges.empty()) ids.push_back(id);
    const auto batch=evaluateFrozenReadBatch(m,trees,ids,threads);
    const double publish_begin=elapsed_time();
    guard_ref_ps.assign(NET_NUM,{});guard_slack_ps.assign(NET_NUM,{});
    const auto& cfg=td::palaTiming();int with=0,critical=0;
    for(std::size_t ordinal=0;ordinal<ids.size();++ordinal) {
        const int id=ids[ordinal],o=nets[id].original_net_id;
        const auto& ev=batch.values[ordinal];
        if(!ev.valid || ev.sink_ps.empty() || o<0 || o>=(int)cfg.nets.size()) continue;
        std::vector<double> sl(ev.sink_ps.size(),std::numeric_limits<double>::infinity());
        for(size_t i=0;i<sl.size() && i<cfg.nets[o].sink_terminal.size();++i) {
            sl[i]=timing::timingOwner().terminalSlackPs(o,cfg.nets[o].sink_terminal[i]);
            critical+=std::fabs(sl[i])<1e20 && sl[i]<0;
        }
        guard_ref_ps[id]=ev.sink_ps;guard_slack_ps[id]=std::move(sl);++with;
    }
    reportFrozenReadPhase("guard_reference",batch,publish_begin,begin);
    printf("    [grouped-guard] reference nets=%d negative_slack_sinks=%d\n",with,critical);fflush(stdout);
}

// Speculation records an exact peer image instead of a hash: resource demand
// alone cannot reveal a peer topology change that alters electrical shielding.
// It is temporary dependency data; current grouped trees remain authoritative.
inline std::vector<std::uint64_t> initialLogicalReadSignature(int id) {
    std::vector<std::uint64_t> out;const int unit=initialUnit(id);
    if(unit<0 || initial_logical_units[unit].side_count<2 || !initial_current_trees) return out;
    auto add=[&](auto value){out.push_back(static_cast<std::uint64_t>(value));};
    add(f3dgr::hbt_site_topology_revision);
    for(int side=0;side<initial_logical_units[unit].side_count;++side) {
        const int peer=initial_logical_routes[unit][side];if(peer==id) continue;
        const auto& tree=initial_current_trees->at(peer);
        add(peer);add(tree.nodes.size());
        for(const auto& n:tree.nodes) {
            add(n.vertex.die);add(n.vertex.point.x);add(n.vertex.point.y);add(n.required);
        }
        add(tree.edges.size());
        for(const auto& e:tree.edges) {
            add(e.path.steps.size());
            for(const auto& s:e.path.steps) {
                add(s.from.die);add(s.from.point.x);add(s.from.point.y);
                add(s.to.die);add(s.to.point.x);add(s.to.point.y);
                add(s.resource.kind);add(s.resource.index);
            }
        }
        const auto& dbnet=db::nets[nets[peer].original_net_id];
        add(dbnet.committed_pin_access.size());for(int a:dbnet.committed_pin_access) add(a);
        add(dbnet.preferred_pin_access.size());for(int a:dbnet.preferred_pin_access) add(a);
        add(dbnet.pin_access_groups.size());for(const auto& group:dbnet.pin_access_groups) {
            add(group.size());for(int a:group) add(a);
        }
    }
    return out;
}

// Only unsupported electrical models get a whole-net linear mode. Geometry,
// pin mapping, RC construction and real-resource errors keep their rejection.
inline bool ceffBaselineMayUseLinear(const Evaluation& e) {
    if(!e.ceff_attempted || e.rc_status!=static_cast<int>(timing::RcTreeStatus::Ok)) return false;
    for(const char* stage:{"ceff_model_unavailable","price_precheck",
                           "ceff_nonconverged","ceff_nonfinite","ceff_moment_overflow"})
        if(std::strcmp(e.failure_stage,stage)==0) return true;
    return false;
}

inline void printCeffEvaluationDiagnostic(const Evaluation& e) {
    const auto& p=e.ceff_pricing;const auto& r=e.ceff_result;
    const char* rc_name="not_built";
    switch(e.rc_status) {
        case int(timing::RcTreeStatus::Ok):rc_name="ok";break;
        case int(timing::RcTreeStatus::InvalidInput):rc_name="invalid_input";break;
        case int(timing::RcTreeStatus::BadDriver):rc_name="bad_driver";break;
        case int(timing::RcTreeStatus::Cycle):rc_name="cycle";break;
        case int(timing::RcTreeStatus::Disconnected):rc_name="disconnected";break;
    }
    const bool moments_available=e.ceff_attempted &&
        e.rc_status==int(timing::RcTreeStatus::Ok) &&
        std::strcmp(e.failure_stage,"ceff_moment_overflow")!=0 &&
        std::strcmp(e.failure_stage,"ceff_rc_invalid")!=0;
    const char* scope=!moments_available?"unavailable_before_solve":
        p.valid?"max_delay_RF":p.solve_attempted?"failed_RF":"precheck_moments_only";
    printf(" failure_stage=%s rc_status=%d failed_pin=%d ceff_attempted=%d "
           "solve_attempted=%d solve_converged=%d waveform_ceff_used=%d "
           "price_failure=%s arcs=%zu delay_adjoint_sum=%.9g P_s=%.9g "
           "input_rf=%d output_rf=%d arc=%d transition=%d "
           "rc_status_name=%s moments_available=%d response_scope=%s "
           "max_slew_scope=all_arc_all_RF max_slew_valid=%d "
           "y1=%.12g y2=%.12g y3=%.12g near=%.12g rpi=%.12g far=%.12g "
           "ceff=%.12g driver_ps=%.12g response_slew_ps=%.12g max_slew_ps=%.12g "
           "new_driver_loss_ps=%.12g removed_linear_driver_loss_ps=%.12g",
           e.failure_stage,e.rc_status,e.failed_pin,int(e.ceff_attempted),
           int(p.solve_attempted),int(r.converged),int(r.ceff_used),
           p.failure_reason,e.ceff_arc_count,e.ceff_delay_adjoint_sum,e.ceff_slew_price,
           p.input_rf,p.output_rf,p.arc_index,p.transition_index,
           rc_name,int(moments_available),scope,int(p.valid),
           r.y.y1,r.y.y2,r.y.y3,r.pi.c_near,r.pi.rpi,r.pi.c_far,r.ceff,
           r.delay_ps,r.slew_ps,p.output_slew_ps,p.loss_ps,e.removed_linear_driver_loss_ps);
}

// Diagnostics are retained for P1's explicit skip record after the model has
// been removed. Do not retain the per-edge search-gradient maps here.
inline std::map<int,Evaluation> ceff_baseline_linear_fallback;
inline void prepareGroupedCeffBaselines(Model& m,const std::vector<Tree>& trees) {
    ceff_baseline_linear_fallback.clear();
    if(ceff_driver_inputs.empty()) return;
    int checked=0,modelled=0,linear=0,invalid=0;
    for(int id=0;id<(int)trees.size() && id<(int)GROUPED_ROUTE_READY.size();++id) {
        if(!GROUPED_ROUTE_READY[id]) continue;
        if(initialUnit(id)>=0) continue;  // Its initial electrical mode is immutable.
        const int original=nets[id].original_net_id;
        if(ceff_driver_inputs.count(original)==0) continue;
        ++checked;
        const auto use=m.usage(id,trees[id]);m.add(use,-1.0);
        auto base=evaluate(m,id,trees[id]);
        const bool unavailable=base.valid && !base.ceff_used;
        if(unavailable || ceffBaselineMayUseLinear(base)) {
            auto model=ceff_driver_inputs.extract(original);
            const auto old_mode=evaluate(m,id,trees[id]);
            if(old_mode.valid) {
                if(unavailable) base.failure_stage="ceff_model_unavailable";
                ++linear;
                const char* name=original>=0 && original<(int)db::nets.size()?
                    db::nets[original].name.c_str():"?";
                printf("    [p1-ceff-baseline] net=%s id=%d mode=linear_whole_net "
                       "reason=baseline_model_unsupported linear_baseline_valid=1",name,id);
                printCeffEvaluationDiagnostic(base);printf("\n");
                base.wire_price.clear();base.rc_prices.clear();base.sink_ps.clear();
                ceff_baseline_linear_fallback.emplace(original,std::move(base));
            } else {
                ceff_driver_inputs.insert(std::move(model));
                ++invalid;
                printf("    [p1-ceff-baseline] net=%s id=%d mode=invalid "
                       "reason=linear_baseline_also_invalid linear_failure_stage=%s",
                       original>=0 && original<(int)db::nets.size()?db::nets[original].name.c_str():"?",
                       id,old_mode.failure_stage);
                printCeffEvaluationDiagnostic(base);printf("\n");
            }
        } else if(!base.valid) {
            ++invalid;
            printf("    [p1-ceff-baseline] net=%s id=%d mode=invalid "
                   "reason=geometry_RC_or_resource_invalid",
                   original>=0 && original<(int)db::nets.size()?db::nets[original].name.c_str():"?",id);
            printCeffEvaluationDiagnostic(base);printf("\n");
        } else ++modelled;
        m.add(use,1.0);
    }
    printf("    [p1-ceff-baseline-summary] checked=%d modelled=%d "
           "linear_whole_net=%d invalid=%d retained_models=%zu candidate_fallback=0\n",
           checked,modelled,linear,invalid,ceff_driver_inputs.size());
    fflush(stdout);
}

inline bool makePath(const Model& m,int die,const std::vector<Point>& corners,hc::Path& path) {
    path={}; if(corners.empty()) return false;
    Vertex at{die,corners.front()};path.vertices.push_back(at);
    for(size_t i=1;i<corners.size();++i) {
        Vertex end{die,corners[i]};
        if(at.point.x!=end.point.x && at.point.y!=end.point.y) return false;
        while(at!=end) {
            Vertex next=at;
            if(at.point.x!=end.point.x) next.point.x+=at.point.x<end.point.x?1:-1;
            else next.point.y+=at.point.y<end.point.y?1:-1;
            Ref r;
            if(!m.resources.resourceBetween(at,next,r)) return false;
            path.steps.push_back({at,next,r});path.vertices.push_back(next);at=next;
        }
    }
    return !path.steps.empty();
}

// Log-only (MYGR_CONN_PRICE_SEARCH=1): relative difference |exact-avg|/avg of the timing price multiplier of every
// priced step, exact = connection RcPrice, avg = frozen.wire_price[g]; 0.001-wide bins on [0,10), bin 10000 = overflow.
// MYGR_CONN_PRICE_FLIP_AUDIT=1 (log-only, needs CONN_PRICE_SEARCH=1): thread-local switches used only while the audit re-prices an already chosen path.
inline thread_local bool conn_audit_active=false,conn_audit_notiming=false;
inline std::atomic<unsigned long long> conn_diff_bins[10001]{};
inline std::atomic<unsigned long long> conn_diff_n{0},conn_diff_gt1pct{0},conn_diff_zero_avg{0};
inline std::atomic<double> conn_diff_max{0.0};
inline bool connPriceSearch();
inline void connDiffAdd(double exact,double avg) {
    if(!(avg>0) || !std::isfinite(exact) || !std::isfinite(avg)) {++conn_diff_zero_avg;return;}
    const double d=std::fabs(exact-avg)/avg;
    ++conn_diff_n;if(d>0.01) ++conn_diff_gt1pct;
    ++conn_diff_bins[d>=10.0?10000:(int)(d*1000.0)];
    double cur=conn_diff_max.load();while(d>cur && !conn_diff_max.compare_exchange_weak(cur,d)) {}
}
inline void connDiffPrint() {
    const unsigned long long n=conn_diff_n.load();
    auto pct=[&](double q) {unsigned long long need=(unsigned long long)std::ceil(q*n),acc=0;
        for(int b=0;b<=10000;++b) {acc+=conn_diff_bins[b].load();if(acc>=need && need>0) return b/1000.0;}return 0.0;};
    printf("    [conn-price-diff] n=%llu p50=%.4g p90=%.4g p99=%.4g max=%.6g frac_gt1pct=%.4g zero_avg=%llu\n",
        n,pct(.5),pct(.9),pct(.99),conn_diff_max.load(),n?(double)conn_diff_gt1pct.load()/n:0.0,conn_diff_zero_avg.load());
}
inline double searchPrice(const Model& m,int id,const Ref& r,const Evaluation& frozen,
                          const timing::RcPrice* connection_price=nullptr) {
    if(m.resources.capacity(r)<=1e-9) return std::numeric_limits<double>::infinity();
    const int g=m.group(r);
    double timing_price=frozen.wire_price[g];
    if(connection_price) {timing_price=timingUm(id)*
        (connection_price->ps_per_ohm*m.rc.layers[g].r_ohm_per_um+
         connection_price->ps_per_ff*m.rc.layers[g].c_ff_per_um);
        // The histogram is reported only by MYGR_CONN_PRICE_SEARCH. Critical
        // connection pricing also reaches this path with that diagnostic off.
        if(!conn_audit_active && connPriceSearch()) connDiffAdd(timing_price,frozen.wire_price[g]);}
    if(crit_real_len::reallen() && !connection_price && r.kind!=hc::ResourceKind::Portal && id>=0 && id<NET_NUM &&
       crit_real_len::critical(nets[id].original_net_id)) {
        // MYGR_CRIT_REALLEN=1 (default off): top-N critical net, edge on its frozen tree -> exact Elmore price of that edge [um of J]
        // = timing_um_per_ps * (ps_per_ohm [ps/ohm] * r_g [ohm/um] + ps_per_ff [ps/fF] * c_g [fF/um]); off-tree edges keep the average.
        const auto it=frozen.rc_prices.find(r);
        if(it!=frozen.rc_prices.end()) {
            timing_price=timingUm(id)*(it->second.ps_per_ohm*m.rc.layers[g].r_ohm_per_um+it->second.ps_per_ff*m.rc.layers[g].c_ff_per_um);
            crit_real_len::exactEdges().fetch_add(1,std::memory_order_relaxed);
        } else crit_real_len::avgEdges().fetch_add(1,std::memory_order_relaxed);
    }
    if(searchNoTiming() || conn_audit_notiming) timing_price=0;  // E2 repair: timing is a constraint, not a price
    double length=m.length(m.first(r),m.second(r))*(1+timing_price);  // um of J: GCell-centre um * (1 + timing_um_per_ps*dE/dL)
    if(crit_real_len::enabled() && r.kind!=hc::ResourceKind::Portal && id>=0 && id<NET_NUM) {
        // MYGR_CRIT_REAL_LEN=1 (default off): critical nets price the real end-segment length, corr_um = pin offset along the edge
        // axis (crit_real_len.hpp); same (1+timing_price) Elmore weight, so the added term is corr_um*(1+timing_um_per_ps*dE/dL) in um.
        const int o=nets[id].original_net_id;
        if(crit_real_len::critical(o)) {
            const Vertex a=m.first(r),b=m.second(r);
            const double corr=crit_real_len::edgeCorrUm(o,Model::direction(r),a.point.x,a.point.y,b.point.x,b.point.y);
            crit_real_len::appliedEdges().fetch_add(1,std::memory_order_relaxed);
            if(corr!=0.0) {
                crit_real_len::appliedNonzero().fetch_add(1,std::memory_order_relaxed);
                length=std::max(0.0,m.length(a,b)+corr)*(1+timing_price);
            }
        }
    }
    if(searchNoCongestion()) return length;  // E2 L step t: no congestion term
    return length +
        routing_objective::config().congestion_um * routing_objective::edgeGradient(
            rcCapOf(r,m.resources.capacity(r)),gdemand(m,r)+lcfExtra(r))*m.use(id,r);
}
inline void lcfAdd(const Model& m,int id,const Usage& u,double sign) {
    (void)m;
    for(const auto& [r,v]:u) {
        if(r.index<0) continue;
        if(r.kind==hc::ResourceKind::Horizontal && r.index<(int)lcf_extra_h.size()) lcf_extra_h[r.index]+=sign*lcf_tc[id]*v;
        else if(r.kind==hc::ResourceKind::Vertical && r.index<(int)lcf_extra_v.size()) lcf_extra_v[r.index]+=sign*lcf_tc[id]*v;
    }
}

// S4: the maze and the excursion search route on the planar grid at the
// cheapest level of every edge (CUGR 2.0 sparse maze on the 2D grid); the
// levels are then chosen by the Pattern DP on the found tree (levelize).
// MYGR_CONN_PRICE_SEARCH=1 (default off: connection_price stays nullptr everywhere, byte-identical):
// the local sparse Maze / density repair / share search of ONE cut connection prices every edge with that
// connection's exact RcPrice (frozen.rc_prices at the cut's midpoint step, the rule sparseSharingPath already
// uses) instead of the net's length-averaged wire_price[g].  Edges off the old tree inherit the cut price
// (modelling choice).  notes/struct_conn_price.md.  MYGR_CONN_PRICE_SHADOW=1 (report-only) re-runs each priced
// search with the group-average price to count conn_price_flips.
inline bool connPriceSearch() {
    static const bool on=[]{const char* e=std::getenv("MYGR_CONN_PRICE_SEARCH");return e && std::atoi(e)!=0;}();
    return on;
}
inline bool connPriceShadow() {
    static const bool on=[]{const char* e=std::getenv("MYGR_CONN_PRICE_SHADOW");return e && std::atoi(e)!=0;}();
    return on;
}
inline std::atomic<unsigned long long> conn_priced_searches{0},conn_price_flips{0},conn_price_shadow_searches{0};
inline bool connPriceFlipAudit() {
    static const bool on=[]{const char* e=std::getenv("MYGR_CONN_PRICE_FLIP_AUDIT");return e && std::atoi(e)!=0;}();
    return on && connPriceSearch();
}
// Flip audit: a decision = one priced local sparse search; flip = exact-price path differs from the group-average-price path;
// timing share = (path cost with timing price - same path with timing price 0) / path cost, summed over the winning path's edge prices
// (turn/via cost not included), 0.001-wide bins on [0,1].
inline std::atomic<unsigned long long> flip_decisions{0},flip_flips{0},flip_share_n{0},flip_share_bins[1002]{};
inline std::mutex flip_rows_mutex;
inline std::vector<std::pair<int,float>> flip_rows;  // (db net, timing share) per decision, for the W-ranked report
inline void flipShareAdd(double full,double no_timing,int db_net=-1) {
    if(!(full>0) || !std::isfinite(full) || !std::isfinite(no_timing)) return;
    double share=(full-no_timing)/full;share=share<0?0:(share>1?1:share);
    {std::lock_guard<std::mutex> lk(flip_rows_mutex);flip_rows.emplace_back(db_net,(float)share);}
    ++flip_share_n;++flip_share_bins[(int)(share*1000.0)];
}
inline void flipAuditPrint() {
    const unsigned long long n=flip_share_n.load();
    auto pct=[&](double q) {unsigned long long need=(unsigned long long)std::ceil(q*n),acc=0;
        for(int b=0;b<=1000;++b) {acc+=flip_share_bins[b].load();if(acc>=need && need>0) return b/1000.0;}return 0.0;};
    printf("    [conn-price-flip] decisions=%llu flips=%llu timing_share_p50=%.4g timing_share_p90=%.4g\n",
        flip_decisions.load(),flip_flips.load(),pct(.5),pct(.9));
    // Split by W = sum of sink weights of the db net (same tc proxy as lcf_tc = W/Wmax); top1 = decisions on the top 1% of active W>0 nets.
    const auto& cfg=td::palaTiming();std::vector<double> ws;
    auto wOf=[&](int o){double w=0;if(o>=0 && o<(int)cfg.nets.size()) for(double x:cfg.nets[o].sink_weight) w+=x;return w;};
    for(std::size_t o=0;o<cfg.nets.size();++o){const double w=wOf((int)o);if(cfg.nets[o].active && w>0) ws.push_back(w);}
    std::sort(ws.rbegin(),ws.rend());const double cut1=ws.empty()?1e300:ws[ws.size()/100];
    std::vector<float> all_pos,top1;std::size_t w0=0;
    {std::lock_guard<std::mutex> lk(flip_rows_mutex);
     for(const auto& [o,sh]:flip_rows){const double w=wOf(o);if(!(w>0)) {++w0;continue;}all_pos.push_back(sh);if(w>=cut1) top1.push_back(sh);}}
    auto q=[&](std::vector<float>& v,double f){if(v.empty()) return 0.0;std::sort(v.begin(),v.end());return (double)v[std::min(v.size()-1,(std::size_t)(f*v.size()))];};
    unsigned long long top1_nonzero=0;for(float x:top1) if(x>0) ++top1_nonzero;
    printf("    [conn-price-flip-W] decisions_W0=%zu decisions_Wpos=%zu Wpos_p50=%.4g Wpos_p90=%.4g top1pct_nets=%zu top1pct_decisions=%zu top1pct_p50=%.4g top1pct_p90=%.4g top1pct_max=%.4g top1pct_frac_gt0=%.4g\n",
        w0,all_pos.size(),q(all_pos,.5),q(all_pos,.9),ws.size()/100+1,top1.size(),q(top1,.5),q(top1,.9),q(top1,1.0),top1.empty()?0.0:(double)top1_nonzero/top1.size());
}
inline double cheapestPrice(const Model& m,int id,const Ref& r,const Evaluation& frozen,
                            const timing::RcPrice* connection_price=nullptr) {
    if(m.levels==1 || r.kind==hc::ResourceKind::Portal) return searchPrice(m,id,r,frozen,connection_price);
    if(groupMode()==2 && id>=0 && id<(int)pos_net_level.size() && pos_net_level[id]>=0 &&
       m.resources.planarDie(r)==pos_net_home[id]) return searchPrice(m,id,m.atLevel(r,pos_net_level[id]),frozen,connection_price);
    double best=std::numeric_limits<double>::infinity();
    for(int k=0;k<m.levels;++k) best=std::min(best,searchPrice(m,id,m.atLevel(r,k),frozen,connection_price));
    return best;
}

inline bool frozenSearchPrices() {
    const char* value=std::getenv("MYGR_FROZEN_SEARCH_PRICES");
    return value?std::strcmp(value,"1")==0:routing_flow::timing3d();
}
struct SearchPriceWorkspace {
    std::vector<double> values;
    std::vector<std::uint64_t> stamps;
    std::uint64_t generation=0;
};
inline thread_local SearchPriceWorkspace search_price_workspace;
// One connection's read-only search transaction. Local and two-portal graphs
// share unit prices, not live admission prices. Every transaction gets a new
// generation, including after a commit, own-ripup change or model refresh.
class FrozenSearchPriceView {
    const Model& model;
    int id;
    const Evaluation& electrical;
    const timing::RcPrice* connection=nullptr;  // null = net group-average price (default)
    const DemandView* background=demand_view;
    std::size_t horizontal,vertical;
    std::uint64_t generation=0;
    SearchPriceWorkspace* workspace;
public:
    FrozenSearchPriceView(const Model& m,int net,const Evaluation& score,bool reusable=true,
                          const timing::RcPrice* connection_price=nullptr,
                          SearchPriceWorkspace* private_workspace=nullptr)
        :model(m),id(net),electrical(score),connection(connection_price),horizontal(m.resources.horizontal.size()),
         vertical(m.resources.vertical.size()),workspace(private_workspace?private_workspace:&search_price_workspace) {
        if(!reusable || !frozenSearchPrices())return;
        auto& w=*workspace;
        w.values.resize(std::max(w.values.size(),horizontal+vertical));
        w.stamps.resize(std::max(w.stamps.size(),horizontal+vertical),0);
        if(++w.generation==0) {std::fill(w.stamps.begin(),w.stamps.end(),0);++w.generation;}
        generation=w.generation;
    }
    FrozenSearchPriceView(const FrozenSearchPriceView&)=delete;
    FrozenSearchPriceView& operator=(const FrozenSearchPriceView&)=delete;
    double operator()(const Ref& resource) const {
        ++route_usage_work.price_requests;
        auto calculate=[&] {++route_usage_work.price_evaluations;
            return cheapestPrice(model,id,resource,electrical,connection);};
        if(!generation || background!=demand_view || resource.index<0 ||
           horizontal!=model.resources.horizontal.size() || vertical!=model.resources.vertical.size())
            return calculate();
        std::size_t index=resource.index;
        if(resource.kind==hc::ResourceKind::Horizontal) {
            if(index>=horizontal)return calculate();
        } else if(resource.kind==hc::ResourceKind::Vertical) {
            if(index>=vertical)return calculate();
            index+=horizontal;
        } else return calculate();
        auto& w=*workspace;
        if(w.stamps[index]!=generation) {
            const double value=calculate();
            w.values[index]=value;w.stamps[index]=generation;
        }
        return w.values[index];
    }
};

// Metal-sharing excursions (M1; materials/timing_driven/2026-10-19-cugr2-
// mls-todo.md section 2 M1 and section 8; CUGR2 stage-2 DAG, ShareRoute3D
// Fig. 5): from pass 1 on, a connection of a bottom-die metal-sharing net
// whose candidate path would overflow a bottom group edge may lift each hot
// stretch to the top die between the nearest free HBT portals (on the run, or
// one GCell across it), as one macro path bottom -> portal -> top L -> portal
// -> bottom. A portal costs c_H plus the timing price of the HBT hop R/C at
// that point of the connection (paper 03); its turn vias are the bonding-
// face lower bound n_via (Model::initialize). The contest
// contract (at most one pair per net) is exact by enumeration: the DP without
// excursion arcs, and once per connection with only that connection's
// excursion arcs. The best excursion tree is returned in *lifted_out; the
// caller accepts by the complete grouped J. Existing portals stay fixed.
inline hc::Path reversedPath(const hc::Path& path) {
    hc::Path r;r.vertices.assign(path.vertices.rbegin(),path.vertices.rend());
    for(auto it=path.steps.rbegin();it!=path.steps.rend();++it) r.steps.push_back({it->to,it->from,it->resource});
    return r;
}

// Any-shape top stretch of a Pattern lift (ShareRoute3D Alg. 1: the
// excursion's route on the other die is a free search; user 10-20 "上方任意
// 形状"): MYGR_LIFT_MAZE=1 adds, next to the two L walks, the cheapest
// top-die path between the two portal upper ends inside their box widened by
// the maze window (8), priced as the maze (edge price + via/turn price).
inline bool liftMaze() {
    static const bool on=[]{const char* e=std::getenv("MYGR_LIFT_MAZE");return e && std::atoi(e)!=0;}();
    return on;
}
inline std::atomic<unsigned long long> sparse_top_searches{0},sparse_top_expanded{0};
inline bool topPath(const Model& m,int id,const Evaluation& frozen,double turn,Vertex s,Vertex t,std::vector<Vertex>& out,int die=1) {
    out.clear();if(s==t) {out.push_back(s);return true;}
    hc::DieLocalSparseMaze maze(m.resources,4,id%4,turn,8);
    std::vector<hc::DieLocalSparseMaze::UnitSegment> segments;
    hc::DieLocalSparseMaze::Stats stats;
    ++sparse_top_searches;
    const bool routed=maze.route(die,{s,t},[&](const Ref& r){return cheapestPrice(m,id,r,frozen);},segments,stats);
    sparse_top_expanded+=stats.expanded;
    if(!routed) return false;
    std::map<Vertex,std::vector<Vertex>> adjacent;
    for(const auto& edge:segments) {
        adjacent[edge.first].push_back(edge.second);adjacent[edge.second].push_back(edge.first);
    }
    std::map<Vertex,Vertex> parent;std::vector<Vertex> queue{s};parent.emplace(s,s);
    for(std::size_t i=0;i<queue.size() && !parent.count(t);++i)
        for(const auto& v:adjacent[queue[i]]) if(parent.emplace(v,queue[i]).second) queue.push_back(v);
    if(!parent.count(t)) return false;
    for(Vertex v=t;;v=parent[v]) {out.push_back(v);if(v==s) break;}
    std::reverse(out.begin(),out.end());return true;
}

inline std::atomic<unsigned long long> sparse_pair_searches{0},sparse_pair_expanded{0},sparse_pair_candidates{0};
struct SparseSharingSnapshot {
    unsigned long long pairs=0,candidates=0,expanded=0,top=0,top_expanded=0;
};
// [hbt-price] mode=derived_tc statistics (diagnostic, never read by a decision): every sparse HBT-site search of a net that has an RcPrice.
// rc_um = timing_um_per_ps[um/ps] * (ps_per_ohm*R_H[ohm] + ps_per_ff*C_H[fF])[ps] = tc(n) * (R_H*C_down + R_up*C_H) in um.
inline std::atomic<unsigned long long> hbt_tc_priced{0},hbt_tc_weighted{0},hbt_tc_sum_nanoum{0},hbt_tc_max_nanoum{0};
inline void hbtTcNote(double rc_um) {
    const unsigned long long q=(unsigned long long)std::llround(std::max(0.0,rc_um)*1e9);
    hbt_tc_priced.fetch_add(1);if(q>0) hbt_tc_weighted.fetch_add(1);hbt_tc_sum_nanoum.fetch_add(q);
    unsigned long long cur=hbt_tc_max_nanoum.load();while(q>cur && !hbt_tc_max_nanoum.compare_exchange_weak(cur,q)){}
}
// MYGR_HBT_SITE_TC=1: site-dependent tc charge on the HBT portal choice (notes/struct_hbt_site_tc.md). Default off: nothing below runs.
inline bool hbtSiteTc() {static const bool on=[]{const char* e=std::getenv("MYGR_HBT_SITE_TC");return e!=nullptr && e[0]!='\0' && e[0]!='0' && !(e[0]=='2' && e[1]=='\0');}();return on;}
// MYGR_HBT_SITE_TC=2: per-site Elmore from each candidate site to the net's weighted sinks (notes/struct_hbt_site_tc2.md). Default off: nothing runs.
inline bool hbtSiteTc2() {static const bool on=[]{const char* e=std::getenv("MYGR_HBT_SITE_TC");return e!=nullptr && e[0]=='2' && e[1]=='\0';}();return on;}
inline std::atomic<unsigned long long> hbt_site2_searches{0},hbt_site2_changed{0},hbt_site2_applied{0},hbt_site2_offered{0};
// TC=2 Pattern-DP counters: portal steps priced with a nonzero site_charge2 (offered); committed new shares whose portal carries one (applied).
inline std::atomic<unsigned long long> hbt_site2_pattern_offered{0},hbt_site2_pattern_applied{0};
// TC=2 diagnostic (commitLocalEpochProposal): exclusive reasons the offered changed-site share candidate is not the winner; cost margin = sum of (cost+fee-best) over cost rejects.
inline std::atomic<unsigned long long> hbt_site2_rej_overflow{0},hbt_site2_rej_invalid{0},hbt_site2_rej_cost{0},hbt_site2_rej_cost_nanoum{0},hbt_site2_rej_guard{0},hbt_site2_rej_hf{0};
// set by the last sparseSharingPath of this thread: its portal set differs from the no-charge shadow; read by the maze-repair accept loop (applied counter).
inline thread_local bool hbt_site2_last_changed=false;
inline std::atomic<unsigned long long> hbt_site_searches{0},hbt_site_changed{0},hbt_site_dcost_n{0},hbt_site_dcost_sum_nano{0},hbt_site_dcost_max_nano{0};
inline std::mutex hbt_site_mu;inline std::set<int> hbt_site_nets;
// tc(net) = W_n / max_m W_m, W_n = sum of sink weights (CoreFlow rank-normalised criticality in [0,1]); max refreshed every 4096 queries.
inline double hbtSiteTcOf(int id) {
    static std::mutex mu;static double maxw=0.0;static unsigned long long calls=0;
    const auto& weights=td::palaTiming().nets;
    {std::lock_guard<std::mutex> g(mu);
     if(maxw<=0.0 || (++calls&4095ULL)==0) {maxw=0.0;for(const auto& n:weights){double w=0;for(double x:n.sink_weight) w+=x;maxw=std::max(maxw,w);}}}
    const int o=nets[id].original_net_id;
    if(o<0 || o>=(int)weights.size() || maxw<=0.0) return 0.0;
    double w=0;for(double x:weights[o].sink_weight) w+=x;
    return std::min(1.0,w/maxw);
}
inline SparseSharingSnapshot sparseSharingSnapshot() {
    return {sparse_pair_searches.load(),sparse_pair_candidates.load(),sparse_pair_expanded.load(),
            sparse_top_searches.load(),sparse_top_expanded.load()};
}
// Read at serial stage boundaries, after all edge/net workers have joined.
// Ordinary planar residual searches have their own grouped-local-sparse stats.
inline void reportSparseSharingStage(const char* stage,int index,const SparseSharingSnapshot& before) {
    const auto now=sparseSharingSnapshot();
    printf("    [grouped-sparse-stage] stage=%s index=%d pair_queries=%llu pair_candidates=%llu pair_expanded=%llu top_queries=%llu top_expanded=%llu\n",
        stage,index,now.pairs-before.pairs,now.candidates-before.candidates,now.expanded-before.expanded,
        now.top-before.top,now.top_expanded-before.top_expanded);
}
// TC=2 shared site price (um): ONE function for every stage that prices an HBT site (sparse maze, Pattern DP price_path,
// PORTAL_MOVE rank), CoreFlow eq.1 cross-stage consistency.  q-dependent part of sum_k w_k*(R_up*C_down) over the weighted sinks
// on the away die; a = home-die start of the connection.  Empty ctx (no weighted away sink) charges 0.
struct HbtSite2Ctx {
    struct S {Vertex v;double w,cap;};
    std::vector<S> s;double wsum=0.0,k=0,rh=0,ch=0,ra=0,ca=0;
    bool active() const {return !s.empty();}
    double charge(const Model& m,int q,const Vertex& a) const {
        if(s.empty()) return 0.0;
        const auto& p=m.resources.portals[q];
        const Vertex h=p.lower.die==a.die?p.lower:p.upper,f=p.lower.die==a.die?p.upper:p.lower;
        const double laq=m.length(a,h);double cdown=0,sum_l=0,own=0;
        for(const auto& t:s) {const double l=m.length(f,t.v);cdown+=ca*l+t.cap;sum_l+=l;own+=t.w*ra*l*(0.5*ca*l+t.cap);}
        const double home=rh*laq*(0.5*ch*laq+m.rc.hbt_c_ff+cdown)+m.rc.hbt_r_ohm*ca*sum_l;
        return k*(wsum*home+own);
    }
};
inline HbtSite2Ctx makeHbtSite2Ctx(const Model& m,int id,int home_die,int away_die) {
    HbtSite2Ctx c;
    const int o=nets[id].original_net_id;const auto& wts=td::palaTiming().nets;
    if(o>=0 && o<(int)wts.size()) {
        const auto& wn=wts[o];
        for(std::size_t i=0;i<wn.sinks.size() && i<wn.sink_weight.size();++i)
            if(wn.sinks[i][0]==away_die && wn.sink_weight[i]>0.0) {
                c.s.push_back({Vertex{wn.sinks[i][0],{wn.sinks[i][1],wn.sinks[i][2]}},wn.sink_weight[i],i<wn.sink_cap_ff.size()?wn.sink_cap_ff[i]:0.0});
                c.wsum+=wn.sink_weight[i];
            }
    }
    const int home_group=home_die==0?m.gL:m.gU,away_group=home_die==0?m.gU:m.gL;
    const int gh=home_group<(int)m.rc.layers.size()?home_group:0,ga=away_group<(int)m.rc.layers.size()?away_group:0;
    c.rh=m.rc.layers[gh].r_ohm_per_um;c.ch=m.rc.layers[gh].c_ff_per_um;c.ra=m.rc.layers[ga].r_ohm_per_um;c.ca=m.rc.layers[ga].c_ff_per_um;
    c.k=routing_objective::config().timing_um_per_ps*timing::kPsPerOhmFf;
    return c;
}
// Sum of site_charge2 over the portal steps of a tree (a = first vertex of each edge path; home die = that vertex's die).
inline double treeSite2Charge(const Model& m,int id,const Tree& t) {
    double sum=0;
    for(const auto& e:t.edges) {
        if(e.path.steps.empty()) continue;
        bool has=false;for(const auto& st:e.path.steps) if(st.resource.kind==hc::ResourceKind::Portal) has=true;
        if(!has) continue;
        const Vertex a=e.path.vertices.empty()?e.path.steps.front().from:e.path.vertices.front();
        const auto c=makeHbtSite2Ctx(m,id,a.die,1-a.die);
        for(const auto& st:e.path.steps) if(st.resource.kind==hc::ResourceKind::Portal) sum+=c.charge(m,st.resource.index,a);
    }
    return sum;
}
inline bool sparseSharingPath(const Model& m,int id,Vertex a,Vertex b,
                              const Evaluation& base,const timing::RcPrice* price,
                              hc::Path& path,FrozenSearchPriceView* wire_prices=nullptr) {
    const auto& objective=routing_objective::config();
    const double turn=objective.via_um+(searchNoTiming()?0.0:base.turn_price);
    const double hop=price && (!searchNoTiming() || splitInline())?
        timingUm(id)*(price->ps_per_ohm*m.rc.hbt_r_ohm+price->ps_per_ff*m.rc.hbt_c_ff):0.0;
    if(m.hbt_tc && price) hbtTcNote(hop);
    const int x0=std::max(0,std::min(a.point.x,b.point.x)-8),x1=std::min(X-1,std::max(a.point.x,b.point.x)+8);
    const int y0=std::max(0,std::min(a.point.y,b.point.y)-8),y1=std::min(Y-1,std::max(a.point.y,b.point.y)+8);
    auto inside=[&](const Vertex& v){return v.point.x>=x0 && v.point.x<=x1 && v.point.y>=y0 && v.point.y<=y1;};
    std::vector<int> sites;
    auto consider=[&](int q) {
        const auto& portal=m.resources.portals[q];
        if(!inside(portal.lower) || !inside(portal.upper)) return;
        const Ref resource{hc::ResourceKind::Portal,q};
        if(gdemand(m,resource)+1.0<=m.resources.capacity(resource)+1e-9) sites.push_back(q);
    };
    // Most queries cover one local connection. Reuse the graph's spatial
    // portal index instead of scanning the whole chip for every connection.
    if(static_cast<std::size_t>(x1-x0+1)*(y1-y0+1)<m.resources.portals.size()) {
        for(int x=x0;x<=x1;++x) for(int y=y0;y<=y1;++y)
            for(int q:m.resources.incidentPortals({a.die,{x,y}})) consider(q);
        std::sort(sites.begin(),sites.end());
        sites.erase(std::unique(sites.begin(),sites.end()),sites.end());
    } else {
        sites.reserve(m.resources.portals.size());
        for(int q=0;q<(int)m.resources.portals.size();++q) consider(q);
    }
    hc::SparsePortalPairMaze::Stats stats;
    ++sparse_pair_searches;
    const int home_group=a.die==0?m.gL:m.gU,away_group=a.die==0?m.gU:m.gL;
    const int home_dir=home_group<(int)m.g_dir.size()?m.g_dir[home_group]:(a.die==0?1:0);
    const int away_dir=away_group<(int)m.g_dir.size()?m.g_dir[away_group]:(a.die==0?0:1);
    // Site charge (um) = k_t * kPs * tc_n * (r_um*C_H + R_H*c_um) * (d(a,q)+d(q,b))/2: the q-dependent part of
    // sum_k tc_k*(R_H*C_down,k(s)+R_up(s)*C_H) (R_up grows by r*d(a,q), C_down by c*d(q,b)); q-independent part omitted (constant per search).
    double site_tc=0.0,site_k=0.0;
    if(hbtSiteTc() && price) {
        const int g=home_group<(int)m.rc.layers.size()?home_group:0;
        site_tc=hbtSiteTcOf(id);
        site_k=timingUm(id)*timing::kPsPerOhmFf*site_tc*(m.rc.layers[g].r_ohm_per_um*m.rc.hbt_c_ff+m.rc.hbt_r_ohm*m.rc.layers[g].c_ff_per_um);
    }
    // TC=2 (struct_hbt_site_tc2.md): shared HbtSite2Ctx (same price as the Pattern DP and PORTAL_MOVE).
    HbtSite2Ctx s2ctx;
    if(hbtSiteTc2() && price) s2ctx=makeHbtSite2Ctx(m,id,a.die,b.die);
    const bool s2_on=s2ctx.active();
    auto site_charge2=[&](int q){return s2ctx.charge(m,q,a);};
    auto site_charge=[&](int q){
        if(site_k<=0.0) return 0.0;
        const auto& p=m.resources.portals[q];const Vertex h=p.lower.die==a.die?p.lower:p.upper;
        return site_k*0.5*(m.length(a,h)+m.length(h,b));
    };
    const bool ok=hc::SparsePortalPairMaze::route(m.resources,a,b,sites,
        [&](const Ref& r){return wire_prices?(*wire_prices)(r):cheapestPrice(m,id,r,base);},
        [&](int q){const auto& p=m.resources.portals[q];return hbtPriceUm(m,p.lower,p.upper)+hop+site_charge(q)+site_charge2(q);},
        turn,home_dir,away_dir,path,stats,4,id%4,8);
    hbt_site2_last_changed=false;
    if(ok && s2_on) {   // TC=2 MECH: re-route without the per-site charge, compare the chosen portal set
        hc::Path ref;hc::SparsePortalPairMaze::Stats st2;
        const bool ok2=hc::SparsePortalPairMaze::route(m.resources,a,b,sites,
            [&](const Ref& r){return wire_prices?(*wire_prices)(r):cheapestPrice(m,id,r,base);},
            [&](int q){const auto& p=m.resources.portals[q];return hbtPriceUm(m,p.lower,p.upper)+hop+site_charge(q);},
            turn,home_dir,away_dir,ref,st2,4,id%4,8);
        std::set<int> sa,sb;
        for(const auto& st:path.steps) if(st.resource.kind==hc::ResourceKind::Portal) sa.insert(st.resource.index);
        if(ok2) for(const auto& st:ref.steps) if(st.resource.kind==hc::ResourceKind::Portal) sb.insert(st.resource.index);
        ++hbt_site2_searches;if(ok2 && sa!=sb) {++hbt_site2_changed;hbt_site2_last_changed=true;}
    }
    if(ok && site_k>0.0) {   // MECH: re-route without the charge, compare the chosen portal set
        hc::Path ref;hc::SparsePortalPairMaze::Stats st2;
        const bool ok2=hc::SparsePortalPairMaze::route(m.resources,a,b,sites,
            [&](const Ref& r){return wire_prices?(*wire_prices)(r):cheapestPrice(m,id,r,base);},
            [&](int q){const auto& p=m.resources.portals[q];return hbtPriceUm(m,p.lower,p.upper)+hop;},
            turn,home_dir,away_dir,ref,st2,4,id%4,8);
        std::set<int> sa,sb;double dc=0;
        for(const auto& st:path.steps) if(st.resource.kind==hc::ResourceKind::Portal) {sa.insert(st.resource.index);dc+=site_charge(st.resource.index);}
        if(ok2) for(const auto& st:ref.steps) if(st.resource.kind==hc::ResourceKind::Portal) sb.insert(st.resource.index);
        ++hbt_site_searches;
        const unsigned long long qn=(unsigned long long)std::llround(dc*1e9);
        hbt_site_dcost_n.fetch_add(1);hbt_site_dcost_sum_nano.fetch_add(qn);
        unsigned long long cur=hbt_site_dcost_max_nano.load();while(qn>cur && !hbt_site_dcost_max_nano.compare_exchange_weak(cur,qn)){}
        if(ok2 && sa!=sb) {++hbt_site_changed;std::lock_guard<std::mutex> g(hbt_site_mu);hbt_site_nets.insert(id);}
    }
    sparse_pair_expanded+=stats.expanded;if(ok) ++sparse_pair_candidates;
    return ok;
}

#include "grouped_hbt_expansion.hpp"
#include "grouped_hbt_publication_impl.hpp"

inline bool pattern(const Model& m,int id,const Tree& old,int pass,const Evaluation& frozen,Tree& out,
                    Tree* lifted_out=nullptr,bool own_only=false,bool density_local=false,
                    const std::vector<unsigned char>* active_edges=nullptr,
                    const search_budget::Budget* budget=nullptr) {
    using namespace initial_route;
    // Pattern stages use a finite path family. Free portal/away-die searches
    // belong to the residual sparse Maze; P1 keeps its separate subtree search.
    const bool finite_pattern=routing_flow::timing3d() || density_local;
    if(old.edges.empty()) {out=old;return true;}
    if(active_edges && active_edges->size()!=old.edges.size()) return false;
    Problem p;p.layer_count=m.groupCount(old.home_die);p.root=0;p.nodes.resize(old.nodes.size());
    // The DP uses a single stride for the whole tree. An excursion can
    // traverse a die with more (or fewer) routing layers than its source.
    if (m.physical_groups)
        for (const auto& node:old.nodes)
            p.layer_count=std::max(p.layer_count,m.groupCount(node.vertex.die));
    std::vector<int> parent(old.nodes.size(),-2),order{0};parent[0]=-1;
    std::vector<std::vector<int>> adj(old.nodes.size());
    for(int e=0;e<(int)old.edges.size();++e) {adj[old.edges[e].first].push_back(e);adj[old.edges[e].second].push_back(e);}
    for(size_t k=0;k<order.size();++k) {
        int u=order[k];p.nodes[u].stable_id=u+1;
        for(int pin:nets[id].pins) {auto q=IDX_decode(pin);const auto& v=old.nodes[u].vertex;
            if(q.x==v.point.x && q.y==v.point.y && three_d_layer_to_die[q.l]==v.die)
                p.nodes[u].hard_anchor_layers.push_back(m.levels==1?db::layers[q.l+1].dir:m.local(m.group_of_layer[q.l]));
        }
        for(int e:adj[u]) {int v=old.edges[e].first==u?old.edges[e].second:old.edges[e].first;
            if(v==parent[u]) continue;if(parent[v]!=-2) return false;
            parent[v]=u;order.push_back(v);
        }
    }
    if(order.size()!=old.nodes.size()) return false;
    std::vector<hc::Path> pool;
    const auto& objective=routing_objective::config();
    const double turn=objective.via_um+(searchNoTiming()?0.0:frozen.turn_price);
    // A via stack joining local groups lo..hi of a node's die: one turn
    // price per physical via (S4; one level: one via between H and V).
    p.interval_cost=[&m,&old,turn](int node,int lo,int hi) {Objective o;
        // Reject padding levels before indexing members or pricing a via.
        if (hi>=m.groupCount(old.nodes[node].vertex.die)) return o;
        o.feasible=true;
        const int base=m.groupBase(old.nodes[node].vertex.die);o.resource_cost_um=turn*m.hops(base+lo,base+hi)+(groupedVia()?viaFootprintPriceUm(m,old.nodes[node].vertex,lo,hi):0.0);return o;};
    const double inf=std::numeric_limits<double>::infinity();
    auto portal=[](const hc::PathStep& s) {return s.resource.kind==hc::ResourceKind::Portal;};
    // A portal attaches to the landing groups gL (lower die) and gU (upper
    // die); with one level these are the lower V and upper H groups.  The
    // DP layer of a step is its group's index inside its die.
    auto enter_dir=[&](const hc::PathStep& s) {
        return portal(s)?m.local(s.from.die<s.to.die?m.gL:m.gU):m.local(m.group(s.resource));};
    auto exit_dir=[&](const hc::PathStep& s) {
        return portal(s)?m.local(s.from.die<s.to.die?m.gU:m.gL):m.local(m.group(s.resource));};
    auto stack=[&](int die,int a,int b) {return a==b?0.0:turn*m.hops(m.groupBase(die)+a,m.groupBase(die)+b);};
    auto stack_at=[&](const Vertex& at,int a,int b) {return stack(at.die,a,b)+(groupedVia()?viaFootprintPriceUm(m,at,a,b):0.0);};
    auto price_path=[&](const hc::Path& path,const std::vector<timing::RcPrice>& prices) {
        double cost=0;int previous=-1;
        for(size_t i=0;i<path.steps.size();++i) {const auto& s=path.steps[i];
            // Freeze the retained tree's R/C derivatives along this
            // connection, rather than assigning one net-wide timing
            // multiplier to every branch. Large geometry changes still
            // pass the complete coarse RC/energy comparison in run().
            const timing::RcPrice* price=prices.empty()?nullptr:
                &prices[std::min(prices.size()-1,(size_t)((i+.5)*prices.size()/path.steps.size()))];
            if(previous>=0) cost+=stack_at(s.from,previous,enter_dir(s));
            if(portal(s)) {
                if(gdemand(m,s.resource)+1>m.resources.capacity(s.resource)+1e-9) return inf;
                const double nt_um=hbtPriceUm(m,s.from.die<s.to.die?s.from:s.to,s.from.die<s.to.die?s.to:s.from);
                cost+=nt_um;
                if(hbtSiteTc2() && price) {   // TC=2: the sparse-maze site price in the Pattern DP lifted portal choice
                    const Vertex a0=path.vertices.empty()?path.steps.front().from:path.vertices.front();
                    const auto c2=makeHbtSite2Ctx(m,id,a0.die,1-a0.die);
                    const double ch2=c2.charge(m,s.resource.index,a0);
                    if(ch2>0.0) {cost+=ch2;++hbt_site2_pattern_offered;}
                }
                if(price && (!searchNoTiming() || splitInline())) {
                    const double tim_um=timingUm(id)*(price->ps_per_ohm*m.rc.hbt_r_ohm+price->ps_per_ff*m.rc.hbt_c_ff);
                    cost+=tim_um;
                    if(splitInline()) splitInlineNote(0,tim_um,nt_um,id>=0 && id<(int)nets.size() && nets[id].original_net_id>=0 && db::nets[nets[id].original_net_id].name=="net1194");
                }
            } else cost+=searchPrice(m,id,s.resource,frozen,price);
            previous=exit_dir(s);
        }
        return cost;
    };
    // R1.4b (runtime plan; InstantGR p.450 node-level parallelism): the arcs
    // of each tree edge are built into that edge's own work record (local
    // paths, creation order), possibly by several threads for a big net, and
    // merged in edge order afterwards, giving the same pool indices and
    // stable ids as the serial build.
    struct EdgeWork {
        initial_route::TreeEdge e;std::vector<Arc> lift_arcs;std::vector<hc::Path> paths;int original=-1;
        std::vector<std::pair<bool,int>> seq;bool ok=false;
    };
    std::vector<EdgeWork*> current(std::max(1,omp_get_max_threads()),nullptr);
    auto add_arc=[&](hc::Path path,double cost,std::vector<Arc>& arcs) {
        EdgeWork& w=*current[omp_get_thread_num()];
        Arc arc;arc.stable_id=0;arc.parent_layer=enter_dir(path.steps.front());
        arc.child_layer=exit_dir(path.steps.back());
        arc.intrinsic.feasible=true;arc.intrinsic.resource_cost_um=cost;
        arc.payload_index=w.paths.size();w.paths.push_back(std::move(path));arcs.push_back(arc);
        w.seq.push_back({&arcs==&w.lift_arcs,(int)arcs.size()-1});
    };
    // S4 level choice (CUGR 2.0 PatternRoute DP, costs[node][layer]): the
    // path's maximal same-direction planar runs each take one level, portal
    // steps stay on gL/gU; a DP over the runs with the stack price between
    // consecutive runs gives the cheapest assignment per (entry level, exit
    // level), one arc each.  One level: the path as given.
    auto add_levels=[&](const hc::Path& path,const std::vector<timing::RcPrice>& prices,std::vector<Arc>& arcs) {
        if(m.levels==1) {const double cost=price_path(path,prices);if(std::isfinite(cost)) add_arc(path,cost,arcs);return;}
        struct Run {int b,e;bool fixed;};std::vector<Run> runs;
        for(int i=0;i<(int)path.steps.size();++i) {const auto& s=path.steps[i];
            if(!portal(s) && !runs.empty() && !runs.back().fixed &&
               Model::direction(path.steps[runs.back().b].resource)==Model::direction(s.resource)) runs.back().e=i+1;
            else runs.push_back({i,i+1,portal(s)});}
        const int R=runs.size(),K=m.levels;
        // Per run and level: the step resources at that level and their price.
        std::vector<std::vector<hc::Path>> piece(R,std::vector<hc::Path>(K));
        std::vector<std::vector<double>> c(R,std::vector<double>(K,inf));
        // E1 posla: on the home die only the net's level (or the level tried).
        const int la_level=groupMode()!=2?-1:pos_force_level>=0?pos_force_level:
            (id>=0 && id<(int)pos_net_level.size()?pos_net_level[id]:-1);
        for(int r=0;r<R;++r) for(int k=0;k<(runs[r].fixed?1:K);++k) {
            if(la_level>=0 && !runs[r].fixed && k!=la_level &&
               path.steps[runs[r].b].from.die==(pos_force_level>=0?old.home_die:pos_net_home[id])) continue;
            if(!runs[r].fixed && m.group(m.atLevel(path.steps[runs[r].b].resource,k))<0) continue;
            hc::Path q;for(int i=runs[r].b;i<runs[r].e;++i) {auto s=path.steps[i];s.resource=m.atLevel(s.resource,k);q.steps.push_back(s);}
            q.vertices.assign(path.vertices.begin()+runs[r].b,path.vertices.begin()+runs[r].e+1);
            std::vector<timing::RcPrice> sub;
            if(!prices.empty()) for(int i=runs[r].b;i<runs[r].e;++i)
                sub.push_back(prices[std::min(prices.size()-1,(size_t)((i+.5)*prices.size()/path.steps.size()))]);
            // price_path spreads its prices over the steps given; a run gets
            // exactly the prices of its own steps.
            c[r][k]=price_path(q,sub);piece[r][k]=std::move(q);
        }
        auto grp=[&](int r,int k,bool exit) {const auto& s=exit?piece[r][k].steps.back():piece[r][k].steps.front();
            return exit?exit_dir(s):enter_dir(s);};
        for(int k0=0;k0<(runs[0].fixed?1:K);++k0) {
            std::vector<std::vector<double>> best(R,std::vector<double>(K,inf));
            std::vector<std::vector<int>> from(R,std::vector<int>(K,-1));
            best[0][k0]=c[0][k0];
            for(int r=1;r<R;++r) for(int k=0;k<(runs[r].fixed?1:K);++k) for(int j=0;j<K;++j) {
                if(!std::isfinite(best[r-1][j]) || !std::isfinite(c[r][k])) continue;
                // E1 pos/posla: consecutive planar runs keep one level.
                if(groupMode()!=0 && !runs[r].fixed && !runs[r-1].fixed && j!=k) continue;
                const double v=best[r-1][j]+stack_at(piece[r][k].steps.front().from,grp(r-1,j,true),grp(r,k,false))+c[r][k];
                if(v<best[r][k]) {best[r][k]=v;from[r][k]=j;}
            }
            for(int k=0;k<K;++k) if(std::isfinite(best[R-1][k])) {
                std::vector<int> pick(R);pick[R-1]=k;for(int r=R-1;r>0;--r) pick[r-1]=from[r][pick[r]];
                hc::Path out;out.vertices=path.vertices;
                for(int r=0;r<R;++r) out.steps.insert(out.steps.end(),piece[r][pick[r]].steps.begin(),piece[r][pick[r]].steps.end());
                add_arc(std::move(out),best[R-1][k],arcs);
            }
        }
    };
    const bool borrow=lifted_out!=nullptr && (excursion_budget_pairs>0 || patternDJ() || routing_flow::timing3d()) && shareForPass(pass) &&
        (patternDJ() || routing_flow::timing3d() || m.excursion_pairs<excursion_budget_pairs || routing_objective::hbtSoftExcess()) &&
        (old.home_die==0 || patternDJ() || routing_flow::timing3d()) && !hasPortal(old) &&
        graph::contest_single_die_metal_sharing_net_cpu(id) && nets[id].selected_hbt_edges.empty() &&
        !(nets[id].original_net_id>=0 && nets[id].original_net_id<(int)m.clock_nets.size() &&
          m.clock_nets[nets[id].original_net_id]) && shareNegOk(nets[id].original_net_id);
    std::set<std::pair<int,int>> on_tree;
    if(borrow) for(const auto& e:old.edges) for(const auto& v:e.path.vertices) on_tree.insert({v.point.x,v.point.y});
    auto hot=[&](const Ref& r) {
        return r.kind!=hc::ResourceKind::Portal && m.g_die[m.group(r)]==old.home_die &&
               gdemand(m,r)+m.use(id,r)>(density_local?0.70:1.0)*m.resources.capacity(r)+1e-9;
    };
    auto free_portal=[&](int x,int y) {
        if(routing_flow::timing3d()) {
            // Select by this die's actual landing, including offset portals.
            // The lower-die encoded site is not an upper-die coordinate key.
            for(int q:m.resources.incidentPortals({old.home_die,{x,y}})) {
                const auto& p=m.resources.portals[q];
                if(!p.available_for_new_routes) continue;
                const Ref r{hc::ResourceKind::Portal,q};
                if(gdemand(m,r)+1<=m.resources.capacity(r)+1e-9) return q;
            }
            return -1;
        }
        if(!IDX_in_bounds(m.hbt_landing,x,y)) return -1;
        const auto found=m.portal_of_site.find(IDX(m.hbt_landing,x,y));
        if(found==m.portal_of_site.end()) return -1;
        const Ref r{hc::ResourceKind::Portal,found->second};
        return gdemand(m,r)+1>m.resources.capacity(r)+1e-9?-1:found->second;
    };
    // Lift run P[i1..i2] through portals q1 (at or beside P[i1]) and q2.
    auto lift=[&](const hc::Path& P,int i1,int q1,int i2,int q2,int mode,hc::Path& macro) {
        const auto& a=m.resources.portals[q1];const auto& b=m.resources.portals[q2];
        // M5: the away die is 1-home (home 0: lower->upper as before).
        const int home=old.home_die,away=1-home;
        const Vertex aH=home==0?a.lower:a.upper,aA=home==0?a.upper:a.lower;
        const Vertex bH=home==0?b.lower:b.upper,bA=home==0?b.upper:b.lower;
        std::vector<Vertex> v(P.vertices.begin(),P.vertices.begin()+i1+1);
        auto walk=[&](Vertex to) {
            while(v.back()!=to) {Vertex next=v.back();
                if(next.point.x!=to.point.x) next.point.x+=next.point.x<to.point.x?1:-1;
                else next.point.y+=next.point.y<to.point.y?1:-1;
                v.push_back(next);}
        };
        if(v.back()!=aH) v.push_back(aH);
        v.push_back(aA);
        if(mode<2) {
            const bool x_first=mode==0;
            walk(x_first?Vertex{away,{bA.point.x,aA.point.y}}:Vertex{away,{aA.point.x,bA.point.y}});
            walk(bA);
        } else {
            std::vector<Vertex> top;
            if(!topPath(m,id,frozen,turn,aA,bA,top,away)) return false;
            v.insert(v.end(),top.begin()+1,top.end());
        }
        v.push_back(bH);
        if(bH!=P.vertices[i2]) v.push_back(P.vertices[i2]);
        v.insert(v.end(),P.vertices.begin()+i2+1,P.vertices.end());
        std::set<std::tuple<int,int,int>> seen;
        macro={};macro.vertices=v;
        for(size_t i=0;i<v.size();++i) {
            if(!seen.insert({v[i].die,v[i].point.x,v[i].point.y}).second) return false;
            if(i==0) continue;Ref r;
            if(!m.resources.resourceBetween(v[i-1],v[i],r)) return false;
            macro.steps.push_back({v[i-1],v[i],r});
        }
        return true;
    };
    auto build_edge=[&](int v,EdgeWork& w)->bool {
        int u=parent[v];const auto a=old.nodes[u].vertex,b=old.nodes[v].vertex;
        initial_route::TreeEdge& e=w.e;e.parent=u;e.child=v;e.stable_id=v+1;
        std::vector<Arc>& lift_arcs=w.lift_arcs;
        // Active masks define one joint repair problem. Every cold connection
        // remains an exact arc, including its layer resources and multiplicity.
        for(int edge:adj[v]) if(old.edges[edge].first==u || old.edges[edge].second==u) {w.original=edge;break;}
        if(w.original<0) return false;
        if(active_edges && !(*active_edges)[w.original]) {
            const auto& original=old.edges[w.original];
            const auto path=original.first==u?original.path:reversedPath(original.path);
            const double cost=price_path(path,{});
            if(!std::isfinite(cost)) return false;
            add_arc(path,cost,e.arcs);return true;
        }
        if(a.die!=b.die) {  // a fixed portal of an earlier excursion
            const hc::Path* fixed=nullptr;bool forward=true;
            for(int old_e:adj[v]) if(old.edges[old_e].first==u || old.edges[old_e].second==u) {
                fixed=&old.edges[old_e].path;forward=old.edges[old_e].first==u;break;}
            if(fixed==nullptr || fixed->steps.size()!=1 || !portal(fixed->steps.front())) return false;
            hc::Path path=forward?*fixed:reversedPath(*fixed);
            const double cost=price_path(path,{});
            if(!std::isfinite(cost)) return false;
            add_arc(std::move(path),cost,e.arcs);
            return true;
        }
        // own_only (S4 levelize): the tree's own geometry, levels only.
        std::vector<std::vector<Point>> paths;
        if(!own_only) paths={{a.point,{b.point.x,a.point.y},b.point},{a.point,{a.point.x,b.point.y},b.point}};
        std::vector<timing::RcPrice> connection_prices;
        for(int old_e:adj[v]) if((old.edges[old_e].first==u || old.edges[old_e].second==u)) {
            std::vector<Point> points;
            for(const auto& x:old.edges[old_e].path.vertices) points.push_back(x.point);
            for(const auto& s:old.edges[old_e].path.steps) {
                auto price=frozen.rc_prices.find(s.resource);
                connection_prices.push_back(price==frozen.rc_prices.end()?timing::RcPrice{}:price->second);
            }
            if(old.edges[old_e].first!=u) {std::reverse(points.begin(),points.end());
                std::reverse(connection_prices.begin(),connection_prices.end());}
            // own_only keeps the path itself (it may pass portals).
            if(own_only) {hc::Path own=old.edges[old_e].first==u?old.edges[old_e].path:reversedPath(old.edges[old_e].path);
                add_levels(own,connection_prices,e.arcs);break;}
            // Group assignment refines the initial tree. Keep its polyline
            // alongside L/Z alternatives, including on the first pass.
            paths.push_back(std::move(points));
            break;
        }
        if(pass>0 && !own_only) {
            // Unified repair exposes the union of the former three pass
            // domains in one graph, not three sequential Pattern invocations.
            for(int delta=active_edges?1:pass;
                delta<=(active_edges?(budget?budget->pattern_offset:3):pass);++delta) {
            for(int x:{std::max(0,std::min(a.point.x,b.point.x)-delta),
                       std::min(X-1,std::max(a.point.x,b.point.x)+delta),(a.point.x+b.point.x)/2})
                paths.push_back({a.point,{x,a.point.y},{x,b.point.y},b.point});
            for(int y:{std::max(0,std::min(a.point.y,b.point.y)-delta),
                       std::min(Y-1,std::max(a.point.y,b.point.y)+delta),(a.point.y+b.point.y)/2})
                paths.push_back({a.point,{a.point.x,y},{b.point.x,y},b.point});
            }
        }
        if(density_local && !own_only && (!budget || budget->three_bend)) {
            const int mx=(a.point.x+b.point.x)/2,my=(a.point.y+b.point.y)/2;
            for(int y:{std::max(0,std::min(a.point.y,b.point.y)-3),
                       std::min(Y-1,std::max(a.point.y,b.point.y)+3)})
                paths.push_back({a.point,{mx,a.point.y},{mx,y},{b.point.x,y},b.point});
            for(int x:{std::max(0,std::min(a.point.x,b.point.x)-3),
                       std::min(X-1,std::max(a.point.x,b.point.x)+3)})
                paths.push_back({a.point,{a.point.x,my},{x,my},{x,b.point.y},b.point});
        }
        // R1.9: a handful of candidates per edge; a linear "seen before"
        // test answers exactly what the std::set insert did.
        std::vector<std::vector<std::pair<int,int>>> seen;
        std::vector<std::vector<std::tuple<int,int,int>>> seen_lift;
        auto first_time=[](auto& list,auto&& key) {
            if(std::find(list.begin(),list.end(),key)!=list.end()) return false;
            list.push_back(std::move(key));return true;
        };
        for(const auto& points:paths) {
            hc::Path path;if(!makePath(m,a.die,points,path)) continue;
            std::vector<std::pair<int,int>> key;
            for(const auto& x:path.vertices) key.push_back({x.point.x,x.point.y});
            if(!first_time(seen,std::move(key))) continue;
            double cost=0;
            if(m.levels==1) {
                cost=price_path(path,connection_prices);
                // A blocked home segment may still have a legal finite lift.
                // It must not enter the planar DP as a feasible home arc.
                if(!std::isfinite(cost) && !(routing_flow::timing3d() && borrow)) continue;
            }
            if(borrow && a.die==old.home_die) {
                // Hot stretches of this candidate: each maximal run, and the
                // span of all of them when there are several.
                std::vector<std::pair<int,int>> runs;
                for(int i=0;i<(int)path.steps.size();++i) if(hot(path.steps[i].resource)) {
                    if(!runs.empty() && runs.back().second==i-1) runs.back().second=i;
                    else runs.push_back({i,i});
                }
                if(runs.size()>1) runs.push_back({runs.front().first,runs.back().second});
                std::set<std::pair<int,int>> on_path;
                for(const auto& x:path.vertices) on_path.insert({x.point.x,x.point.y});
                auto site=[&](int from,int dir,int& index,int& q) {
                    for(int j=from;j>=0 && j<(int)path.vertices.size();j+=dir) {
                        const Point o=path.vertices[j].point;
                        const int d=Model::direction(path.steps[std::min(j,(int)path.steps.size()-1)].resource);
                        for(int off:{0,-1,1}) {
                            const Point s=d==0?Point{o.x,o.y+off}:Point{o.x+off,o.y};
                            if(off!=0 && (on_tree.count({s.x,s.y}) || on_path.count({s.x,s.y}))) continue;
                            if((q=free_portal(s.x,s.y))>=0) {index=j;return true;}
                        }
                    }
                    return false;
                };
                for(const auto& [h0,h1]:runs) {
                    int i1,i2,q1,q2;
                    if(!site(h0,-1,i1,q1) || !site(h1+1,+1,i2,q2) || q1==q2) continue;
                    for(int mode=0;mode<(!finite_pattern && liftMaze()?3:2);++mode) {
                        hc::Path macro;if(!lift(path,i1,q1,i2,q2,mode,macro)) continue;
                        std::vector<std::tuple<int,int,int>> lift_key;
                        for(const auto& x:macro.vertices) lift_key.push_back({x.die,x.point.x,x.point.y});
                        if(!first_time(seen_lift,std::move(lift_key))) continue;
                        add_levels(macro,connection_prices,lift_arcs);
                    }
                }
            }
            if(m.levels==1) {
                if(std::isfinite(cost)) add_arc(std::move(path),cost,e.arcs);
            } else add_levels(path,connection_prices,e.arcs);
        }
        return !e.arcs.empty() || !lift_arcs.empty();
    };
    std::vector<int> edge_nodes;
    for(int v:order) if(parent[v]>=0) edge_nodes.push_back(v);
    std::vector<EdgeWork> work(edge_nodes.size());
    // Big nets only (the Pattern passes are dominated by them, F37); a net's
    // work is independent per edge (reads only the frozen ledger and prices).
    const bool edge_parallel=edge_nodes.size()>=48 && !omp_in_parallel() &&
        demand_view==nullptr && omp_get_max_threads()>1;
    #pragma omp parallel for schedule(dynamic,4) if(edge_parallel)
    for(int k=0;k<(int)edge_nodes.size();++k) {
        current[omp_get_thread_num()]=&work[k];
        work[k].ok=build_edge(edge_nodes[k],work[k]);
    }
    std::vector<std::vector<Arc>> lifted;
    for(int k=0;k<(int)edge_nodes.size();++k) {
        EdgeWork& w=work[k];
        if(!w.ok) {pattern_fail=1;return false;}
        for(const auto& [is_lift,i]:w.seq) {
            Arc& arc=is_lift?w.lift_arcs[i]:w.e.arcs[i];
            const int local=arc.payload_index;
            arc.stable_id=pool.size()+1;arc.payload_index=pool.size();pool.push_back(std::move(w.paths[local]));
        }
        const int u=parent[edge_nodes[k]];
        p.nodes[u].child_edges.push_back(p.edges.size());p.edges.push_back(std::move(w.e));
        lifted.push_back(std::move(w.lift_arcs));
    }
    auto build=[&](const Problem& q,const Solution& solved,Tree& tree) {
        tree=old;tree.edges.clear();
        for(size_t i=0;i<q.edges.size();++i) {
            const auto& e=q.edges[i];const auto& arc=e.arcs[solved.selected_arc_by_edge[i]];
            if(active_edges) {
                const auto& prior=old.edges[work[i].original];
                if(!(*active_edges)[work[i].original]) tree.edges.push_back(prior);
                else {
                    const auto& selected=pool[arc.payload_index];
                    const auto inherited=prior.first==e.parent?prior.path:reversedPath(prior.path);
                    const bool same=selected.steps.size()==inherited.steps.size() &&
                        std::equal(selected.steps.begin(),selected.steps.end(),inherited.steps.begin(),
                            [](const auto& a,const auto& b){return a.from==b.from && a.to==b.to && a.resource==b.resource;});
                    if(same) tree.edges.push_back(prior);
                    else tree.edges.emplace_back(e.parent,e.child,selected,prior.demand);
                }
            } else tree.edges.emplace_back(e.parent,e.child,pool[arc.payload_index],1);
        }
        hc::GeometricCanonicalizationStats canonical;
        if(!hc::canonicalizeGeometricResourceTree(m.resources,tree,&canonical)) return false;
        if(active_edges) {
            if(canonical.cycle_resources) return false;
            // Model::usage is the per-net track ledger, not the geometric
            // step multiplicity. Compare the canonical tree's own metadata.
            std::map<Ref,double> retained;
            for(const auto& edge:tree.edges) for(std::size_t k=0;k<edge.path.steps.size();++k) {
                auto& amount=retained[edge.path.steps[k].resource];
                amount=std::max(amount,hc::treeEdgeStepDemand(edge,k));
            }
            for(std::size_t edge=0;edge<old.edges.size();++edge) if(!(*active_edges)[edge])
                for(std::size_t k=0;k<old.edges[edge].path.steps.size();++k) {
                    const auto found=retained.find(old.edges[edge].path.steps[k].resource);
                    if(found==retained.end() || found->second+1e-9<hc::treeEdgeStepDemand(old.edges[edge],k)) return false;
                }
        }
        return true;
    };
    if(lifted_out!=nullptr) {
        lifted_out->edges.clear();lifted_out->nodes.clear();
        double best=inf;
        for(size_t i=0;i<lifted.size();++i) if(!lifted[i].empty()) {
            Problem q=p;q.edges[i].arcs=lifted[i];
            const auto solved=solve(q);
            if(!solved.feasible || !(solved.additive_objective.resource_cost_um<best)) continue;
            Tree tree;
            if(build(q,solved,tree) && hasPortal(tree)) {best=solved.additive_objective.resource_cost_um;*lifted_out=std::move(tree);}
        }
    }
    const auto solved=solve(p);if(!solved.feasible) {pattern_fail=2;return false;}
    if(!build(p,solved,out)) {pattern_fail=3;return false;}
    return true;
}

// S4 levelize: the levels of a tree found on the planar grid (maze,
// excursion search), by the Pattern DP over its own paths.  One level: as is.
inline bool levelize(const Model& m,int id,Tree& t,const Evaluation& frozen) {
    if(m.levels==1 || t.edges.empty()) return true;
    Tree out;if(!pattern(m,id,t,0,frozen,out,nullptr,true)) return false;
    t=std::move(out);return true;
}

// Joint legal portal selection and all three planar pieces on the shared
// sparse graph. Search prices rank candidates only; a candidate is not pruned
// merely because its linear estimate exceeds the incumbent. The caller's
// complete logical RC/Ceff comparison owns final acceptance.
inline bool excursionSearch(const Model& m,int id,const Tree& old,int edge,const Evaluation& base,Tree& out) {
    if(edge<0 || edge>=(int)old.edges.size() || hasPortal(old)) return false;
    const auto& e=old.edges[edge];
    const Vertex a=old.nodes[e.first].vertex,b=old.nodes[e.second].vertex;
    if(old.home_die<0 || a.die!=old.home_die || b.die!=old.home_die || e.path.steps.empty()) return false;
    const auto found=base.rc_prices.find(e.path.steps[e.path.steps.size()/2].resource);
    hc::Path path;
    if(!sparseSharingPath(m,id,a,b,base,found==base.rc_prices.end()?nullptr:&found->second,path)) return false;
    out=old;out.edges[edge].path=std::move(path);
    hc::GeometricCanonicalizationStats stats;
    return hc::canonicalizeGeometricResourceTree(m.resources,out,&stats) &&
           stats.cycle_resources==0 && hasPortal(out);
}

struct LocalSparseConnection {
    int edge=-1,begin=0,end=0;
    Vertex source{},target{};
};
// A compressed tree connection is bounded by required pins, branch points,
// or fixed portal landings. Keep every other connection unchanged.
inline bool localSparseConnection(const Tree& tree,const Ref& hot,LocalSparseConnection& cut) {
    for(int e=0;e<(int)tree.edges.size();++e) {
        const auto& steps=tree.edges[e].path.steps;
        for(int i=0;i<(int)steps.size();++i) if(steps[i].resource==hot) {
            if(hot.kind==hc::ResourceKind::Portal) return false;
            int lo=i,hi=i+1;
            while(lo>0 && steps[lo-1].resource.kind!=hc::ResourceKind::Portal) --lo;
            while(hi<(int)steps.size() && steps[hi].resource.kind!=hc::ResourceKind::Portal) ++hi;
            cut={e,lo,hi,steps[lo].from,steps[hi-1].to};return true;
        }
    }
    return false;
}
struct LocalSparseStats {std::uint64_t searched=0,expanded=0,candidates=0,unchanged=0;};
inline void appendLocalConnection(const Model& m,int id,const Tree& old,
        const Evaluation& base,const LocalSparseConnection& cut,const hc::Path& replacement,
        LocalSparseStats& stats,std::vector<Tree>& result) {
        if(replacement.steps.empty()) return;
        const auto& original=old.edges[cut.edge].path.steps;
        if(replacement.steps.front().from!=cut.source || replacement.steps.back().to!=cut.target) return;
        if((int)replacement.steps.size()==cut.end-cut.begin &&
           std::equal(replacement.steps.begin(),replacement.steps.end(),original.begin()+cut.begin,
             [](const auto& a,const auto& b){return a.from==b.from && a.to==b.to && a.resource==b.resource;})) {
            ++stats.unchanged;return;
        }
        Tree next=old;auto& path=next.edges[cut.edge].path;
        path.steps.clear();path.vertices.clear();
        path.steps.insert(path.steps.end(),original.begin(),original.begin()+cut.begin);
        path.steps.insert(path.steps.end(),replacement.steps.begin(),replacement.steps.end());
        path.steps.insert(path.steps.end(),original.begin()+cut.end,original.end());
        path.vertices.push_back(path.steps.front().from);
        for(const auto& step:path.steps) path.vertices.push_back(step.to);
        // Preserve the untouched prefix/suffix multiplicities. Newly routed
        // steps inherit this connection's demand, including its NDR width.
        const auto& demand=old.edges[cut.edge].step_demands;
        auto& next_demand=next.edges[cut.edge].step_demands;next_demand.clear();
        if(demand.size()==original.size()) {
            next_demand.insert(next_demand.end(),demand.begin(),demand.begin()+cut.begin);
            next_demand.insert(next_demand.end(),replacement.steps.size(),old.edges[cut.edge].demand);
            next_demand.insert(next_demand.end(),demand.begin()+cut.end,demand.end());
        }
        hc::GeometricCanonicalizationStats canonical;
        if(hc::canonicalizeGeometricResourceTree(m.resources,next,&canonical) &&
           canonical.cycle_resources==0 && levelize(m,id,next,base)) {
            ++stats.candidates;result.push_back(std::move(next));
        }
}

inline std::vector<Tree> localSparseCandidates(const Model& m,int id,const Tree& old,
        const Evaluation& base,const LocalSparseConnection& cut,int offset,
        bool allow_sharing,LocalSparseStats& stats) {
    std::vector<Tree> result;
    if(cut.edge<0 || cut.edge>=(int)old.edges.size() || cut.source.die!=cut.target.die ||
       cut.begin<0 || cut.end<=cut.begin || cut.end>(int)old.edges[cut.edge].path.steps.size()) return result;
    auto append=[&](const hc::Path& replacement) {
        appendLocalConnection(m,id,old,base,cut,replacement,stats,result);
    };
    double turn=routing_objective::config().via_um+(searchNoTiming()?0.0:base.turn_price);
    // The cut connection's exact RcPrice (midpoint step); also used by the share search below.
    const timing::RcPrice* conn_price=nullptr;
    const bool crit_conn=crit_real_len::conn() && crit_real_len::critical(nets[id].original_net_id);  // MYGR_CRIT_REALLEN_CONN (default off: false)
    if(connPriceSearch() || crit_conn) {
        const auto& cut_steps=old.edges[cut.edge].path.steps;
        const Ref& mid=cut_steps[(cut.begin+cut.end)/2].resource;
        const auto found=base.rc_prices.find(mid);
        if(found!=base.rc_prices.end()) conn_price=&found->second;
        if(crit_conn) {
            (conn_price?crit_real_len::connExactCuts():crit_real_len::connMissCuts()).fetch_add(1,std::memory_order_relaxed);
            const int g=m.group(mid);   // turn at this connection's own R, C_down instead of the net mean: via_um + lambda*(P_r R_via + P_c C_via)
            const int base=m.groupBase(m.g_die[g]);
            const int v=m.physical_groups?std::min(g,base+m.groupCount(m.g_die[g])-2):base;  // via_r_ohm[v] joins groups v,v+1 of one die; the entry at a die boundary is not a via
            if(conn_price && !searchNoTiming() && v>=0 && v<(int)m.rc.via_r_ohm.size())
                turn=routing_objective::config().via_um+timingUm(id)*(conn_price->ps_per_ohm*m.rc.via_r_ohm[v]+
                     conn_price->ps_per_ff*(v<(int)m.rc.via_c_ff.size()?m.rc.via_c_ff[v]:0.0));
        }
    }
    const timing::RcPrice* search_price=conn_price;
    if(search_price) ++conn_priced_searches;
    FrozenSearchPriceView wire_prices(m,id,base,allow_sharing && !hasPortal(old),search_price);
    hc::DieLocalSparseMaze maze(m.resources,4,offset,turn,8);
    std::vector<hc::DieLocalSparseMaze::UnitSegment> segments;hc::DieLocalSparseMaze::Stats sparse;
    std::vector<std::pair<int,int>> primary_resources;  // sorted (kind,index) of the priced path, shadow comparison only
    ++stats.searched;
    if(maze.route(cut.source.die,{cut.source,cut.target},
        [&](const Ref& r){return wire_prices(r);},segments,sparse)) {
        // Shadow comparison uses the same representation on both sides: sorted (kind,index) of the raw maze segments.
        if(search_price && (connPriceShadow() || connPriceFlipAudit()))
            for(const auto& edge:segments) primary_resources.push_back({(int)edge.resource.kind,edge.resource.index});
        std::sort(primary_resources.begin(),primary_resources.end());
        std::map<Vertex,std::vector<std::pair<Vertex,Ref>>> adjacent;
        for(const auto& edge:segments) {
            adjacent[edge.first].push_back({edge.second,edge.resource});
            adjacent[edge.second].push_back({edge.first,edge.resource});
        }
        std::map<Vertex,std::pair<Vertex,Ref>> parent;
        std::vector<Vertex> queue{cut.source};parent.emplace(cut.source,std::make_pair(cut.source,Ref{}));
        for(std::size_t i=0;i<queue.size() && !parent.count(cut.target);++i)
            for(const auto& [to,resource]:adjacent[queue[i]])
                if(parent.emplace(to,std::make_pair(queue[i],resource)).second) queue.push_back(to);
        if(parent.count(cut.target)) {
            hc::Path path;
            for(Vertex at=cut.target;at!=cut.source;at=parent.at(at).first) {
                const auto& [from,resource]=parent.at(at);path.steps.push_back({from,at,resource});
            }
            std::reverse(path.steps.begin(),path.steps.end());
            append(path);
        }
    }
    stats.expanded+=sparse.expanded;
    if(search_price && (connPriceShadow() || connPriceFlipAudit())) {
        // Report-only shadow: the path the net group-average price would choose (reusable=false: no shared workspace).
        ++conn_price_shadow_searches;
        FrozenSearchPriceView shadow_prices(m,id,base,false,nullptr);
        hc::DieLocalSparseMaze shadow_maze(m.resources,4,offset,turn,8);
        std::vector<hc::DieLocalSparseMaze::UnitSegment> shadow_segments;hc::DieLocalSparseMaze::Stats shadow_stats;
        std::vector<std::pair<int,int>> shadow_resources;
        if(shadow_maze.route(cut.source.die,{cut.source,cut.target},
            [&](const Ref& r){return shadow_prices(r);},shadow_segments,shadow_stats)) {
            for(const auto& edge:shadow_segments) shadow_resources.push_back({(int)edge.resource.kind,edge.resource.index});
            std::sort(shadow_resources.begin(),shadow_resources.end());
        }
        if(shadow_resources!=primary_resources) ++conn_price_flips;
        if(connPriceFlipAudit() && !primary_resources.empty() && !shadow_resources.empty()) {
            ++flip_decisions;if(shadow_resources!=primary_resources) ++flip_flips;
            // timing share of the winning (exact-price) path; fresh non-reusable views, counters/diff stats untouched by the flags
            double full=0.0,no_timing=0.0;
            FrozenSearchPriceView audit_full(m,id,base,false,search_price);
            conn_audit_active=true;
            for(const auto& edge:segments) full+=audit_full(edge.resource);
            conn_audit_notiming=true;
            FrozenSearchPriceView audit_nt(m,id,base,false,search_price);
            for(const auto& edge:segments) no_timing+=audit_nt(edge.resource);
            conn_audit_notiming=false;conn_audit_active=false;
            flipShareAdd(full,no_timing,nets[id].original_net_id);
        }
    }
    if(allow_sharing && !hasPortal(old)) {
        const auto& steps=old.edges[cut.edge].path.steps;
        const auto price=base.rc_prices.find(steps[(cut.begin+cut.end)/2].resource);
        hc::Path path;
        if(sparseSharingPath(m,id,cut.source,cut.target,base,
                price==base.rc_prices.end()?nullptr:&price->second,path,&wire_prices)) append(path);
    }
    return result;
}

// Finite L/Z/three-bend candidates use the same four-group Pattern DP.
// Its existing short lifted patterns retain real two-portal choices; unrestricted
// sparse sharing belongs to the subsequent actual-overflow repair stage.
inline std::vector<Tree> localDensityPatternCandidates(const Model& m,int id,const Tree& old,
        const Evaluation& base,const LocalSparseConnection& cut,bool allow_sharing,LocalSparseStats& stats) {
    std::vector<Tree> result;
    if(cut.edge<0 || cut.edge>=(int)old.edges.size() || cut.source.die!=cut.target.die ||
       cut.begin<0 || cut.end<=cut.begin || cut.end>(int)old.edges[cut.edge].path.steps.size()) return result;
    Tree connection;connection.home_die=cut.source.die;
    connection.nodes={{{cut.source},-1,true},{{cut.target},-1,true}};
    hc::Path own;const auto& steps=old.edges[cut.edge].path.steps;
    own.steps.assign(steps.begin()+cut.begin,steps.begin()+cut.end);
    own.vertices.push_back(cut.source);for(const auto& step:own.steps) own.vertices.push_back(step.to);
    connection.edges.emplace_back(0,1,std::move(own),old.edges[cut.edge].demand);
    Tree planar,lifted;++stats.searched;
    pattern(m,id,connection,3,base,planar,allow_sharing && !hasPortal(old)?&lifted:nullptr,false,true);
    for(const Tree* candidate:{&planar,&lifted}) {
        if(candidate->edges.empty()) continue;
        std::map<Vertex,std::vector<std::pair<Vertex,Ref>>> adjacent;
        for(const auto& e:candidate->edges) for(const auto& step:e.path.steps) {
            adjacent[step.from].push_back({step.to,step.resource});
            adjacent[step.to].push_back({step.from,step.resource});
        }
        std::map<Vertex,std::pair<Vertex,Ref>> parent;
        std::vector<Vertex> queue{cut.source};parent.emplace(cut.source,std::make_pair(cut.source,Ref{}));
        for(std::size_t i=0;i<queue.size() && !parent.count(cut.target);++i)
            for(const auto& [next,r]:adjacent[queue[i]])
                if(parent.emplace(next,std::make_pair(queue[i],r)).second) queue.push_back(next);
        if(!parent.count(cut.target)) continue;
        hc::Path path;
        for(Vertex at=cut.target;at!=cut.source;at=parent.at(at).first) {
            const auto& [from,r]=parent.at(at);path.steps.push_back({from,at,r});
        }
        std::reverse(path.steps.begin(),path.steps.end());
        appendLocalConnection(m,id,old,base,cut,path,stats,result);
    }
    return result;
}

inline std::atomic<unsigned long long> load_cycle_nets{0};  // MYGR_LOOP_AUDIT, report only
inline bool load(const Model& m,int id,Tree& t,bool* needs_physical_pattern=nullptr,
                 Usage* original_usage=nullptr) {
    if(id<0 || id>=int(nets.size())) return false;
    const auto& n=nets[id];
    if(!n.selected_hbt_edges.empty()) return false; // retain their physical seed
    std::vector<net::HybridAbstractTerminal> legacy_terms;
    std::vector<net::HybridAbstractEdge> legacy_edges;
    if(!n.initial_grouped_handoff_ready &&
       !graph::build_pin_only_hybrid_handoff_cpu(n,legacy_terms,legacy_edges)) return false;
    // The typed constructor already preserved and split the chosen geometry.
    // Rebuilding it through the legacy pin-only/star path would discard that
    // contract and repeat work. Invalid typed data goes to explicit full
    // selected-graph materialization at the caller's serial boundary.
    const auto& terms=n.initial_grouped_handoff_ready?n.hybrid_abstract_terminals:legacy_terms;
    const auto& edges=n.initial_grouped_handoff_ready?n.hybrid_abstract_edges:legacy_edges;
    if(terms.empty()) return false;
    Tree candidate;
    std::set<Vertex> required;
    int home=-1;
    for(const auto& a:terms) {
        if(n.initial_grouped_handoff_ready &&
           (a.die<0 || a.die>=m.resources.dies || a.full_l<0 || a.full_l>=L ||
            !three_d_layer_to_die || three_d_layer_to_die[a.full_l]!=a.die ||
            a.pos2D<0 || !IDX_in_bounds(a.full_l,XY_KEY_x(a.pos2D),XY_KEY_y(a.pos2D)))) return false;
        if(home<0) home=a.die;if(a.die!=home) return false;
        const Vertex vertex{a.die,{XY_KEY_x(a.pos2D),XY_KEY_y(a.pos2D)}};
        candidate.nodes.push_back({vertex,a.full_l,a.is_pin||a.is_paired_hbt});
        if(a.is_pin||a.is_paired_hbt) required.insert(vertex);
    }
    if(n.initial_grouped_handoff_ready) {
        if(n.input_die>=0 && home!=n.input_die) return false;
        for(int pin:n.pins) {
            if(pin<0 || pin>=TOTAL_GRID_SIZE) return false;
            const auto a=IDX_decode(pin);
            if(!IDX_in_bounds(a.l,a.x,a.y) ||
               !required.count({three_d_layer_to_die[a.l],{a.x,a.y}})) return false;
        }
        for(const auto& endpoint:n.pin_access_endpoints) {
            if(endpoint.pin_route_encoded<0 || endpoint.pin_route_encoded>=TOTAL_GRID_SIZE ||
               endpoint.native_route_layer<0 || endpoint.native_route_layer>=L) return false;
            const auto a=IDX_decode(endpoint.pin_route_encoded);
            if(!IDX_in_bounds(endpoint.native_route_layer,a.x,a.y) ||
               !required.count({three_d_layer_to_die[endpoint.native_route_layer],{a.x,a.y}})) return false;
        }
    }
    candidate.home_die=home;
    for(const auto& e:edges) {
        if(e.kind!=0 || e.from_terminal<0 || e.to_terminal<0 ||
           e.from_terminal>=int(terms.size()) || e.to_terminal>=int(terms.size()) ||
           e.abstract_path.empty()) return false;
        if(n.initial_grouped_handoff_ready) {
            const auto& from=candidate.nodes[e.from_terminal].vertex.point;
            const auto& to=candidate.nodes[e.to_terminal].vertex.point;
            if(e.abstract_path.front()!=std::make_pair(from.x,from.y) ||
               e.abstract_path.back()!=std::make_pair(to.x,to.y)) return false;
        }
        std::vector<Point> corners;for(const auto& p:e.abstract_path) corners.push_back({p.first,p.second});
        hc::Path path;if(!makePath(m,home,corners,path)) return false;
        candidate.edges.emplace_back(e.from_terminal,e.to_terminal,std::move(path),1);
    }
    Usage usage;if(original_usage) usage=m.usage(id,candidate);
    hc::GeometricCanonicalizationStats stats;
    const bool ok=hc::canonicalizeGeometricResourceTree(m.resources,candidate,&stats);
    if(!ok) return false;
    t=std::move(candidate);
    if(original_usage) *original_usage=std::move(usage);
    // Collapsing a logical crossing onto one group coordinate can create a
    // cycle. The geometric DSU's arbitrary deletion must not silently define
    // the timing incumbent. Keep its union only as frozen background demand;
    // the existing physical Pattern DP retains that net's logical topology.
    if(needs_physical_pattern) *needs_physical_pattern=stats.cycle_resources>0;
    if(stats.cycle_resources>0) load_cycle_nets.fetch_add(1,std::memory_order_relaxed);
    if(stats.cycle_resources>0 && nets[id].original_net_id>=0 &&
       nets[id].original_net_id<(int)db::nets.size() &&
       db::nets[nets[id].original_net_id].name=="net1194")
        printf("    [grouped-tree-fallback] net=net1194 cycles=%llu duplicate_steps=%llu merged_nodes=%llu\n",
            (unsigned long long)stats.cycle_resources,(unsigned long long)stats.duplicate_resources,
            (unsigned long long)stats.merged_coordinate_nodes);
    return true;
}

// MYGR_SUBSET_DIE=1: the die choice of a sink subset as a search candidate (what the M2 split
// does outside the search, app.cpp run_mls_timing_split: the subtree below a cut node is fed by
// a trunk on the other die, driver -> HBT -> top-die path -> HBT -> cut node, and the bottom
// route of the cut edge is dropped).  Pins stay on their native die; no pin-access alternates are
// needed.  Up to 4 cuts by subtree sink count; sites = nearest free portal to the driver / to the
// cut node (window 2 lattice spacings); both die-local paths by topPath at the maze price.  The
// caller accepts by the same full J (evaluate, repairCost, guard) as every maze candidate.
// Optional cut evidence for offline search-domain studies. Candidate identities
// survive failed generation and streaming; workers never mutate this record.
struct P1CutTrace {
    using Cut=::f3dgr::P1CutDescriptor;
    std::vector<Cut> cuts;
    std::vector<std::size_t> generated;
};

struct P1CandidateEvaluation {
    bool canonical = false;
    Evaluation score;
    std::exception_ptr error;
};
inline P1CandidateEvaluation p1ClusterEvaluateOne(
    const Model&,int,const Tree&,Tree&);

struct P1CandidateRanking {
    bool canonical=false,valid=false,ceff_used=false,linear=false;
    double cost=0;
    const char* failure_stage="none";
};
inline P1CandidateRanking p1CandidateRanking(const P1CandidateEvaluation& v) {
    return {v.canonical,v.score.valid,v.score.ceff_used,
            ceffBaselineMayUseLinear(v.score),v.score.cost,v.score.failure_stage};
}
struct P1CandidateSelection {
    long long invalid=0,model=0,price=0;
    double best_cost=std::numeric_limits<double>::infinity();
    int best_index=-1;
    std::map<std::string,long long> failure_counts;
};
inline void p1ClusterAccumulateRanking(P1CandidateSelection& result,
        const P1CandidateRanking& ev,double incumbent_cost,double fee,std::size_t ordinal) {
    if(!ev.canonical) {
        ++result.invalid;++result.failure_counts["geometry_or_capacity"];return;
    }
    if(!ev.valid || !std::isfinite(ev.cost) || !std::isfinite(fee) ||
       fee<0.0 || !std::isfinite(ev.cost+fee)) {
        if(ev.linear)++result.model;else ++result.invalid;
        ++result.failure_counts[ev.valid?"price_nonfinite":ev.failure_stage];return;
    }
    if(!ev.ceff_used) {
        ++result.model;++result.failure_counts["ceff_unavailable"];return;
    }
    const double cost=ev.cost+fee;
    if(!(cost<incumbent_cost-1.0e-8))++result.price;
    if(cost<result.best_cost-1.0e-8) {result.best_cost=cost;result.best_index=int(ordinal);}
}
struct P1CompactPipeline {
    double fee=0;
    P1CandidateSelection selection;
    std::vector<P1CandidateRanking> ranks;
    std::vector<std::size_t> generated;
    Tree best;
    Evaluation best_eval;
};

inline bool p1FusedPipelineSupported() {
    const char* probe=std::getenv("MYGR_PROBE_LVL");
    return routing_flow::timing3d() && demand_view==nullptr && !omp_in_parallel() &&
        !(probe && std::atoi(probe)>0);
}

inline std::vector<Tree> subsetDieCandidates(const Model& m,int id,const Tree& old,const Evaluation& frozen,SubsetProbe* pr=nullptr,bool all_cuts=false,int* worker_count=nullptr,
        std::size_t batch_size=0,const std::function<void(std::vector<Tree>&)>* consume=nullptr,
        P1CutTrace* trace=nullptr,std::vector<P1CandidateEvaluation>* fused_scores=nullptr,
        P1CompactPipeline* compact=nullptr) {
    std::vector<Tree> result;
    if(trace) *trace={};
    if(consume && batch_size==0) throw std::invalid_argument("P1 streaming requires a positive batch size");
    if(fused_scores) {
        if(!consume || !all_cuts || pr || !p1FusedPipelineSupported())
            throw std::invalid_argument("P1 fused evaluation requires an immutable streaming background");
        fused_scores->clear();
    }
    if(compact) {
        if(consume || batch_size || fused_scores || !all_cuts || pr || !p1FusedPipelineSupported())
            throw std::invalid_argument("P1 compact pipeline requires one immutable whole-net work queue");
        const double fee=compact->fee;*compact={};compact->fee=fee;
    }
    if(worker_count) *worker_count=1;
    const auto& cfg=td::palaTiming();
    const int original=nets[id].original_net_id;
    if(original<0 || original>=(int)cfg.nets.size() || !cfg.nets[original].active ||
       old.home_die<0 || m.portal_of_site.empty()) return result;
    const auto& w=cfg.nets[original];
    const int N=(int)old.nodes.size();
    int root=-1;
    for(int i=0;i<N;++i) if(old.nodes[i].vertex==Vertex{w.driver[0],{w.driver[1],w.driver[2]}}) {root=i;break;}
    if(root<0 || old.nodes[root].vertex.die!=old.home_die) {if(pr) ++pr->root_off_home_die;return result;}
    std::vector<std::vector<std::pair<int,int>>> adj(N);  // (neighbour, edge)
    for(int e=0;e<(int)old.edges.size();++e) {
        adj[old.edges[e].first].push_back({old.edges[e].second,e});
        adj[old.edges[e].second].push_back({old.edges[e].first,e});
    }
    std::vector<int> parent(N,-2),order;parent[root]=-1;order.push_back(root);
    for(size_t k=0;k<order.size();++k) for(const auto& nb:adj[order[k]]) if(parent[nb.first]==-2) {parent[nb.first]=order[k];order.push_back(nb.first);}
    if((int)order.size()!=N) return result;
    std::vector<int> sub(N,0);
    if(all_cuts) {
        // Count actual sinks, including multiple terminals on one GCell.
        // Required vertices also include the driver and are not fanout.
        std::map<Vertex,int> node;
        for(int u=0;u<N;++u) node[old.nodes[u].vertex]=u;
        for(const auto& s:w.sinks) {
            const auto it=node.find(Vertex{s[0],{s[1],s[2]}});
            if(it==node.end()) return result;
            ++sub[it->second];
        }
    } else for(int u=0;u<N;++u) sub[u]=old.nodes[u].required?1:0;
    for(int k=N-1;k>=0;--k) {const int u=order[k];if(parent[u]>=0) sub[parent[u]]+=sub[u];}
    std::vector<std::pair<int,int>> cuts;  // (-sub, node)
    for(int u=0;u<N;++u) if(u!=root && parent[u]>=0 &&
        (all_cuts ? (sub[u]>=1 && sub[u]<sub[root]) : (parent[u]!=root && sub[u]>=1)))
        cuts.push_back({-sub[u],u});
    if(pr && cuts.empty()) ++pr->cuts0;
    std::sort(cuts.begin(),cuts.end());if(!all_cuts && cuts.size()>4) cuts.resize(4);
    const char* hierarchy_flag=std::getenv("MYGR_P1_CUT_HIERARCHY");
    const char* region_flag=std::getenv("MYGR_P1_REGION_CANDIDATES");
    const bool hierarchy=all_cuts && hierarchy_flag && std::atoi(hierarchy_flag)!=0 && w.sinks.size()>=4096;
    const bool region=all_cuts && region_flag && std::atoi(region_flag)!=0 && w.sinks.size()>=4096;
    std::vector<P1CutTrace::Cut> descriptors;
    if(trace || hierarchy || region) {
        std::map<Vertex,int> node;
        for(int u=0;u<N;++u) node[old.nodes[u].vertex]=u;
        std::vector<double> cap(N,0),weight(N,0),maximum(N,0);
        for(std::size_t p=0;p<w.sinks.size();++p) {
            const auto& s=w.sinks[p];
            const int u=node.at(Vertex{s[0],{s[1],s[2]}});
            cap[u]+=w.sink_cap_ff.at(p);weight[u]+=w.sink_weight.at(p);
            maximum[u]=std::max(maximum[u],w.sink_weight.at(p));
        }
        for(int k=N-1;k>=0;--k) {
            const int u=order[k],p=parent[u];
            if(p>=0) {cap[p]+=cap[u];weight[p]+=weight[u];maximum[p]=std::max(maximum[p],maximum[u]);}
        }
        for(auto [negative,u]:cuts) {
            const auto at=old.nodes[u].vertex.point,r=old.nodes[root].vertex.point;
            descriptors.push_back({u,parent[u],-negative,at.x,at.y,r.x,r.y,cap[u],weight[u],maximum[u]});
        }
    }
    std::vector<std::size_t> search_cuts;
    if(region) {
        search_cuts=::f3dgr::p1ElectricalRegionCutIndices(descriptors);
        printf("    [p1-region-candidates] net=%d sinks=%zu total=%zu selected=%zu region_cells=32\n",
               original,w.sinks.size(),cuts.size(),search_cuts.size());
    } else if(hierarchy) {
        search_cuts=::f3dgr::p1HierarchyCutIndices(descriptors);
        printf("    [p1-cut-hierarchy] net=%d sinks=%zu total=%zu selected=%zu cap_ratio=2 stride=8\n",
               original,w.sinks.size(),cuts.size(),search_cuts.size());
    } else {
        search_cuts.resize(cuts.size());std::iota(search_cuts.begin(),search_cuts.end(),0);
    }
    if(trace)trace->cuts=std::move(descriptors);
    const int home=old.home_die,away=1-home;
    const double turn=routing_objective::config().via_um+(searchNoTiming()?0.0:frozen.turn_price);
    const int spacing=std::max(1,(int)std::ceil(std::sqrt((double)X*(double)Y/(double)m.portal_of_site.size())));
    const int rad=2*spacing;
    auto home_end=[&](const hc::PortalResource& p)->Vertex {return home==0?p.lower:p.upper;};
    auto away_end=[&](const hc::PortalResource& p)->Vertex {return home==0?p.upper:p.lower;};
    auto nearest=[&](const Vertex& v,int avoid)->int {
        int best=-1,bd=1<<30;
        for(int x=std::max(0,v.point.x-rad);x<=std::min(X-1,v.point.x+rad);++x)
            for(int y=std::max(0,v.point.y-rad);y<=std::min(Y-1,v.point.y+rad);++y)
                for(int q:m.resources.incidentPortals({home,{x,y}})) {
                    const auto& p=m.resources.portals[q];
                    if(q==avoid || home_end(p)!=Vertex{home,{x,y}}) continue;
                    const Ref r{hc::ResourceKind::Portal,q};
                    if(gdemand(m,r)+1>m.resources.capacity(r)+1e-9) continue;
                    const int d=std::abs(x-v.point.x)+std::abs(y-v.point.y);
                    if(d<bd) {bd=d;best=q;}
                }
        return best;
    };
    // Every P1 cut uses the same ripped-up demand and frozen net electrical
    // prices. Reuse unit prices across cuts/batches, keeping each worker's
    // workspace independent of TLS used by the scoring callback. Geometry,
    // search domains, candidate order and full electrical scores stay intact.
    const char* price_reuse_flag=std::getenv("MYGR_P1_PRICE_REUSE");
    const bool price_reuse=price_reuse_flag && std::atoi(price_reuse_flag)!=0 &&
        routing_flow::timing3d() && all_cuts && pr==nullptr &&
        demand_view==nullptr && !omp_in_parallel() && frozenSearchPrices();
    std::vector<SearchPriceWorkspace> price_workspaces(price_reuse?std::max(1,omp_get_max_threads()):0);
    std::vector<std::unique_ptr<FrozenSearchPriceView>> price_views(price_workspaces.size());
    auto prices_for_worker=[&]()->FrozenSearchPriceView* {
        if(!price_reuse)return nullptr;
        const std::size_t worker=omp_in_parallel()?omp_get_thread_num():0;
        if(worker>=price_views.size())return nullptr;
        auto& view=price_views[worker];
        if(!view)view=std::make_unique<FrozenSearchPriceView>(m,id,frozen,true,nullptr,&price_workspaces[worker]);
        return view.get();
    };
    auto generate_cut=[&](std::size_t cut_index)->std::optional<Tree> {
        const auto [neg,u]=cuts[cut_index];
        (void)neg;
        Tree t=old;
        int ei=-1;
        for(int e=0;e<(int)t.edges.size();++e)
            if((t.edges[e].first==parent[u] && t.edges[e].second==u) || (t.edges[e].first==u && t.edges[e].second==parent[u])) {ei=e;break;}
        if(ei<0) return std::nullopt;
        t.edges.erase(t.edges.begin()+ei);
        if(routing_flow::timing3d()) {
            hc::Path joint;
            if(!sparseSharingPath(m,id,t.nodes[root].vertex,t.nodes[u].vertex,frozen,nullptr,joint,prices_for_worker())) return std::nullopt;
            t.edges.emplace_back(root,u,std::move(joint),1);
        } else {
        const int q0=nearest(old.nodes[root].vertex,-1);
        const int q2=q0<0?-1:nearest(old.nodes[u].vertex,q0);
        if(q0<0 || q2<0) return std::nullopt;
        auto add_node=[&](const Vertex& v)->int {
            for(int i=0;i<(int)t.nodes.size();++i) if(t.nodes[i].vertex==v) return i;
            t.nodes.push_back({v,-1,false});return (int)t.nodes.size()-1;};
        auto connect=[&](int a,int b,int die)->bool {
            if(t.nodes[a].vertex==t.nodes[b].vertex) return true;
            std::vector<Vertex> vs;
            if(!topPath(m,id,frozen,turn,t.nodes[a].vertex,t.nodes[b].vertex,vs,die)) return false;
            hc::Path path;path.vertices=vs;
            for(size_t i=1;i<vs.size();++i) {
                Ref r;if(!m.resources.resourceBetween(vs[i-1],vs[i],r)) return false;
                path.steps.push_back({vs[i-1],vs[i],r});
            }
            t.edges.emplace_back(a,b,std::move(path),1);return true;};
        auto hop=[&](int a,int b,int q) {
            hc::Path path;path.vertices={t.nodes[a].vertex,t.nodes[b].vertex};
            path.steps.push_back({t.nodes[a].vertex,t.nodes[b].vertex,Ref{hc::ResourceKind::Portal,q}});
            t.edges.emplace_back(a,b,std::move(path),1);};
        const auto& P0=m.resources.portals[q0];const auto& P2=m.resources.portals[q2];
        const int n0lo=add_node(home_end(P0)),n0hi=add_node(away_end(P0));
        const int n2hi=add_node(away_end(P2)),n2lo=add_node(home_end(P2));
        if(!connect(root,n0lo,home)) return std::nullopt;
        hop(n0lo,n0hi,q0);
        if(!connect(n0hi,n2hi,away)) return std::nullopt;
        hop(n2hi,n2lo,q2);
        if(!connect(n2lo,u,home)) return std::nullopt;
        }
        // Drop what the removed cut edge left behind, preserving edge order.
        static const bool queue_prune=[] {
            const char* flag=std::getenv("MYGR_P1_QUEUE_PRUNE");
            return flag && std::atoi(flag)!=0;
        }();
        if(queue_prune) f3dgr::pruneNonterminalLeaves(t);
        else for(bool again=true;again;) {
            again=false;
            std::vector<int> deg(t.nodes.size(),0);
            for(const auto& e:t.edges) {++deg[e.first];++deg[e.second];}
            for(int e=0;e<(int)t.edges.size();++e) {
                const int a=t.edges[e].first,b=t.edges[e].second;
                if((deg[a]==1 && !t.nodes[a].required) || (deg[b]==1 && !t.nodes[b].required)) {
                    t.edges.erase(t.edges.begin()+e);again=true;break;}
            }
        }
        // Pruned Steiner leaves must leave the logical node table too.
        // The geometric canonicalizer requires E+1=V before expanding paths.
        std::vector<int> remap(t.nodes.size(),-1);
        for(const auto& e:t.edges) {remap[e.first]=0;remap[e.second]=0;}
        std::vector<hc::TreeNode> retained;
        for(int i=0;i<(int)t.nodes.size();++i) if(remap[i]>=0 || t.nodes[i].required) {
            remap[i]=(int)retained.size();retained.push_back(t.nodes[i]);
        }
        for(auto& e:t.edges) {e.first=remap[e.first];e.second=remap[e.second];}
        t.nodes=std::move(retained);
        return t;
    };
    // P1 alone requests every cut against one already-ripped-up background.
    // Query graphs/queues are local; only the existing sparse counters are shared
    // atomics. Keep slots in sorted cut order, including failed cuts, then flatten.
    const bool parallel=routing_flow::timing3d() && all_cuts && pr==nullptr &&
        demand_view==nullptr && !omp_in_parallel() && omp_get_max_threads()>1 && cuts.size()>1;
    if(compact) {
        // Every worker releases its tree and full response before taking the
        // next cut. Keep all scalar scores: per-worker minima would change
        // the original non-transitive epsilon reduction across ordinals.
        std::vector<std::optional<P1CandidateRanking>> slots(search_cuts.size());
        std::vector<std::exception_ptr> errors(search_cuts.size());
        #pragma omp parallel if(parallel)
        {
            struct RestoreView {DemandView* previous;~RestoreView(){demand_view=previous;}} restore{demand_view};
            demand_view=nullptr;
            #pragma omp single
            {if(worker_count)*worker_count=omp_get_num_threads();}
            #pragma omp for schedule(dynamic,1)
            for(std::size_t i=0;i<search_cuts.size();++i) {
                try {
                    auto candidate=generate_cut(search_cuts[i]);
                    if(candidate)slots[i]=p1CandidateRanking(p1ClusterEvaluateOne(m,id,old,*candidate));
                } catch(...) {errors[i]=std::current_exception();}
            }
        }
        for(std::size_t i=0;i<search_cuts.size();++i) {
            if(errors[i])std::rethrow_exception(errors[i]);
            if(!slots[i])continue;
            const auto ordinal=compact->ranks.size();
            compact->ranks.push_back(*slots[i]);compact->generated.push_back(search_cuts[i]);
            if(trace)trace->generated.push_back(search_cuts[i]);
            p1ClusterAccumulateRanking(compact->selection,*slots[i],frozen.cost,compact->fee,ordinal);
        }
        if(compact->selection.best_index>=0) {
            const auto index=std::size_t(compact->selection.best_index);
            auto winner=generate_cut(compact->generated.at(index));
            if(!winner)throw std::logic_error("P1 winner replay failed generation");
            auto evaluated=p1ClusterEvaluateOne(m,id,old,*winner);
            const auto rank=p1CandidateRanking(evaluated);
            const auto& expected=compact->ranks.at(index);
            if(!rank.canonical || !rank.valid || !rank.ceff_used || rank.cost!=expected.cost)
                throw std::logic_error("P1 winner replay changed its full electrical objective");
            compact->best=std::move(*winner);compact->best_eval=std::move(evaluated.score);
        }
        return result;
    }
    const std::size_t stride=consume?batch_size:std::max<std::size_t>(1,search_cuts.size());
    for(std::size_t begin=0;begin<search_cuts.size();begin+=std::min(stride,search_cuts.size()-begin)) {
      const std::size_t count=std::min(stride,search_cuts.size()-begin);
      if(parallel) {
        std::vector<std::optional<Tree>> slots(count);
        std::vector<P1CandidateEvaluation> scores(fused_scores?count:0);
        std::vector<std::exception_ptr> errors(count);
        #pragma omp parallel
        {
            struct RestoreView {DemandView* previous; ~RestoreView(){demand_view=previous;}} restore{demand_view};
            demand_view=nullptr;
            #pragma omp single
            {if(worker_count) *worker_count=omp_get_num_threads();}
            #pragma omp for schedule(dynamic,1)
            for(std::size_t index=0;index<count;++index) {
                try {
                    slots[index]=generate_cut(search_cuts[begin+index]);
                    if(fused_scores && slots[index])
                        scores[index]=p1ClusterEvaluateOne(m,id,old,*slots[index]);
                }
                catch(...) {errors[index]=std::current_exception();}
            }
        }
        for(std::size_t index=0;index<count;++index) {
            if(errors[index]) std::rethrow_exception(errors[index]);
            if(slots[index]) {
                result.push_back(std::move(*slots[index]));
                if(fused_scores) fused_scores->push_back(std::move(scores[index]));
                if(trace) trace->generated.push_back(search_cuts[begin+index]);
            }
        }
      } else {
        for(std::size_t index=0;index<count;++index) {
            auto candidate=generate_cut(search_cuts[begin+index]);
            if(candidate) {
                if(fused_scores) fused_scores->push_back(p1ClusterEvaluateOne(m,id,old,*candidate));
                result.push_back(std::move(*candidate));
                if(trace) trace->generated.push_back(search_cuts[begin+index]);
            }
        }
      }
      if(consume) {
          (*consume)(result);
          result.clear();
          if(fused_scores) fused_scores->clear();
          if(trace) trace->generated.clear();
      }
    }
    return result;
}

#include "grouped_p1_cluster.hpp"

inline void retryInitialAfterElectricalRefresh(Model& m,std::vector<Tree>& trees,
                                              int reweighted,const char* stage,
                                              bool offer_p1=true) {
    const char* flag=std::getenv("MYGR_INITIAL_RETRY_AFTER_REFRESH");
    if(!flag || std::atoi(flag)==0 || reweighted<0 ||
       !timing::TimingOwner::staPushEnabled() ||
       !timing::TimingOwner::staElectricalRefreshEnabled()) return;
    const double begin=elapsed_time();
    int attempted=0;
    const auto recovered=electrical_lock_retry::recover(initial_unit_locked,[&](int unit) {
        ++attempted;
        const int id=initial_logical_routes.at(unit).at(0);
        const auto score=evaluateElectrical(m,id,trees.at(id),false,true);
        printf("    [initial-lock-retry-net] stage=%s source_net=%d route=%d valid=%d failure=%s "
               "loss_ps=%.9g source_delay_ps=%.9g slew_ps=%.9g input_rf=%d output_rf=%d\n",
               stage,initial_logical_units.at(unit).source_net,id,int(score.valid),score.failure_stage,
               score.loss_ps,score.ceff_result.delay_ps,score.ceff_pricing.output_slew_ps,
               score.ceff_pricing.input_rf,score.ceff_pricing.output_rf);
        if(!score.valid && score.ceff_pricing.arc_index>=0 && score.ceff_pricing.transition_index>=0) {
            const int source=initial_logical_units.at(unit).source_net;
            const auto& arcs=timing::timingOwner().initialTreeElectricalInputs().at(source).driver_arcs;
            const int a=score.ceff_pricing.arc_index,t=score.ceff_pricing.transition_index;
            if(a<int(arcs.size()) && t<int(arcs[a].transitions.size())) {
                const auto& curve=arcs[a].transitions[t];
                printf("    [initial-lock-retry-curve] stage=%s source_net=%d arc=%d transition=%d input_slew_ps=%.12g",
                       stage,source,a,t,curve.input_slew_ps);
                for(const auto& column:std::vector<std::pair<const char*,const std::vector<double>*>>{
                    {"cap_ff",&curve.cap_ff},{"delay_ps",&curve.delay_ps},{"slew_ps",&curve.slew_ps}}) {
                    printf(" %s=",column.first);
                    for(double value:*column.second) printf("%.12g,",value);
                }
                printf("\n");
            }
        }
        return score.valid;
    });
    std::vector<int> routes;
    for(int unit:recovered)
        routes.insert(routes.end(),initial_logical_routes[unit].begin(),initial_logical_routes[unit].end());
    std::sort(routes.begin(),routes.end());
    routes.erase(std::unique(routes.begin(),routes.end()),routes.end());
    printf("    [initial-lock-retry] stage=%s attempted=%d recovered=%zu routes=%zu "
           "reference=existing_refresh acceptance=unchanged_complete_J seconds=%.6f\n",
           stage,attempted,recovered.size(),routes.size(),elapsed_time()-begin);
    if(offer_p1 && !routes.empty()) {
        runP1Clusters(m,trees,&routes);
        m.syncPortals();
    }
}

// An electrically unscoreable incumbent still needs the complete Frozen LA
// contract. Preserve its incoming geometry rather than serializing the grouped
// projection (which may have merged coordinates or chosen default groups).
inline bool retainInitialHandoff(int id) {
    auto& n=nets[id];
    const auto old_physical=n.grouped_physical_handoff;
    n.grouped_physical_handoff.reset();
    auto old_terms=n.hybrid_abstract_terminals;
    auto old_edges=n.hybrid_abstract_edges;
    auto old_profiles=n.hybrid_abstract_layer_supply_profiles;
    auto restore=[&]() {
        n.hybrid_abstract_terminals.swap(old_terms);
        n.hybrid_abstract_edges.swap(old_edges);
        n.hybrid_abstract_layer_supply_profiles.swap(old_profiles);
        n.grouped_physical_handoff=old_physical;
        return false;
    };
    using StepKey=std::tuple<int,int,int,int,int>;
    std::map<StepKey,std::vector<unsigned char>> masks;
    auto keep_mask=[&](int die,int x0,int y0,int x1,int y1,
                       const std::vector<unsigned char>& mask) {
        if(mask.empty()) return true;
        if(mask.size()!=static_cast<std::size_t>(L)) return false;
        const StepKey key{die,std::min(x0,x1),std::min(y0,y1),
                              std::max(x0,x1),std::max(y0,y1)};
        auto [it,added]=masks.emplace(key,mask);
        if(!added) for(int l=0;l<L;++l) it->second[l]&=mask[l];
        return true;
    };
    for(std::size_t e=0;e<old_profiles.size();++e) {
        if(e>=old_edges.size()) return restore();
        const auto& profile=old_profiles[e];
        if(!profile.route_steps.empty()) {
            for(const auto& s:profile.route_steps)
                if(!keep_mask(s.die,s.from_x,s.from_y,s.to_x,s.to_y,s.feasible_layers))
                    return restore();
        } else if(!profile.feasible_layers.empty() && old_edges[e].kind==0) {
            // A partial certificate may only contain the edge's layer range.
            // Carry that range across every unit step when filling the rest.
            const auto& edge=old_edges[e];
            if(edge.from_terminal<0 || edge.from_terminal>=(int)old_terms.size())
                return restore();
            const int die=old_terms[edge.from_terminal].die;
            for(std::size_t p=1;p<edge.abstract_path.size();++p) {
                auto a=edge.abstract_path[p-1];const auto b=edge.abstract_path[p];
                if(a.first!=b.first && a.second!=b.second) return restore();
                while(a!=b) {
                    auto next=a;
                    if(a.first!=b.first) next.first+=a.first<b.first?1:-1;
                    else next.second+=a.second<b.second?1:-1;
                    if(!keep_mask(die,a.first,a.second,next.first,next.second,profile.feasible_layers))
                        return restore();
                    a=next;
                }
            }
        }
    }
    if(n.hybrid_abstract_terminals.empty() && n.hybrid_abstract_edges.empty()) {
        if(!graph::build_pin_only_hybrid_handoff_cpu(
                n,n.hybrid_abstract_terminals,n.hybrid_abstract_edges)) return restore();
    } else if(!graph::split_pin_only_hybrid_planar_runs_cpu(
                  n.hybrid_abstract_terminals,n.hybrid_abstract_edges)) return restore();
    // Rebuild supply for the retained path, then intersect the original masks.
    // Profiles may have been absent, partial, or split into straight LA runs.
    n.hybrid_abstract_layer_supply_profiles.clear();
    if(!graph::rebuild_hybrid_abstract_layer_supply_profiles_cpu(id,n)) return restore();
    for(auto& profile:n.hybrid_abstract_layer_supply_profiles) {
        if(profile.route_steps.empty()) continue; // Portal or colocated pins.
        auto restricted_steps=profile.route_steps.copy();
        for(auto& s:restricted_steps) {
            const StepKey key{s.die,std::min(s.from_x,s.to_x),std::min(s.from_y,s.to_y),
                                  std::max(s.from_x,s.to_x),std::max(s.from_y,s.to_y)};
            const auto mask=masks.find(key);
            if(mask!=masks.end()) for(int l=0;l<L;++l)
                s.feasible_layers[l]&=mask->second[l];
            if(std::none_of(s.feasible_layers.begin(),s.feasible_layers.end(),
                            [](unsigned char allowed){return allowed!=0;})) return restore();
        }
        profile.route_steps=std::move(restricted_steps);
        profile.feasible_layers=profile.route_steps.front().feasible_layers;
        for(const auto& s:profile.route_steps) for(int l=0;l<L;++l)
            profile.feasible_layers[l]&=s.feasible_layers[l];
        for(int l=0;l<L;++l) if(!profile.feasible_layers[l]) profile.capacity_by_layer[l]=0.0;
    }
    if(n.hybrid_abstract_terminals.empty()) return restore();
    if(!graph::prepare_grouped_physical_handoff_cpu(id,n)) return restore();
    return true;
}

// MYGR_CRIT_REFRESH=p0: route-layer IDX pairs per db net of the grouped trees (wire steps on the representative layer of their group,
// collinear steps merged, via between consecutive steps on different layers, portal = HBT between the two landing layers).
// Approximation of the later LA: layers are the group representatives, not the final assignment.
// MYGR_STA_AFTER_L_TREEFIX=1 (default off): a net's pairs gain a {-1,-1} marker, then one via stack per vertex where layers of its tree
// meet: tree nodes, and portal landings inside an edge. Same junction as evaluateLegacyElectrical (lowest to highest group at a port), and
// LA output also keeps via intervals at one (x,y) (topology.hpp:16674). Vertices where two edges only cross are not joined. Nets the
// projection left not ready are taken from their background tree, all after the marker, so the old image of those nets stays empty.
// The owner skips the marker (p0<0) and reads the pairs before it as the old image.
inline std::vector<std::vector<std::pair<int,int>>> groupedRoutePairs(const Model& m,const std::vector<Tree>& trees) {
    std::vector<std::vector<std::pair<int,int>>> out(db::nets.size());
    const bool treefix=timing::TimingOwner::staTreefixEnabled();
    std::vector<std::vector<std::pair<int,int>>> links(treefix?out.size():0);
    for(int id=0;id<NET_NUM && id<(int)trees.size();++id) {
        if(!GROUPED_ROUTE_READY[id] && !(treefix && !trees[id].edges.empty())) continue;
        const int o=nets[id].original_net_id;if(o<0 || o>=(int)out.size()) continue;
        auto& P=treefix && !GROUPED_ROUTE_READY[id]?links[o]:out[o];
        if(treefix) {
            std::map<std::array<int,3>,std::pair<int,int>> column;  // (die,x,y) -> lowest, highest layer met
            auto touch=[&](const Vertex& v,int l) {
                const std::array<int,3> key{v.die,v.point.x,v.point.y};
                auto found=column.find(key);
                if(found==column.end()) column.emplace(key,std::make_pair(l,l));
                else {found->second.first=std::min(found->second.first,l);found->second.second=std::max(found->second.second,l);}
            };
            for(const auto& e:trees[id].edges) {
                bool first=true;int tail=-1;Vertex last{};
                for(const auto& s:e.path.steps) {
                    int from_layer=-1,to_layer=-1;
                    if(s.resource.kind==hc::ResourceKind::Portal) {from_layer=m.hbt_landing+s.from.die;to_layer=m.hbt_landing+s.to.die;}
                    else if(s.resource.kind==hc::ResourceKind::Horizontal || s.resource.kind==hc::ResourceKind::Vertical) {
                        const int g=m.group(s.resource);
                        if(g<0 || g>=(int)m.representative.size()) continue;
                        from_layer=to_layer=m.representative[g];
                    } else continue;
                    if(first || tail!=from_layer) {touch(s.from,from_layer);if(!first) touch(s.from,tail);}
                    first=false;tail=to_layer;last=s.to;
                }
                if(!first) touch(last,tail);
            }
            for(const auto& [at,span]:column) if(span.first<span.second)
                links[o].push_back({IDX(span.first,at[1],at[2]),IDX(span.second,at[1],at[2])});
        }
        for(const auto& e:trees[id].edges) {
            bool have=false;int cl=-1,ck=-1,sx=0,sy=0,ex=0,ey=0,prev_layer=-1,px=-1,py=-1,pd=-1;
            auto flush=[&]{if(have) P.push_back({IDX(cl,sx,sy),IDX(cl,ex,ey)});have=false;};
            for(const auto& s:e.path.steps) {
                const Vertex a=s.from,b=s.to;
                if(s.resource.kind==hc::ResourceKind::Portal) {
                    flush();const Vertex lo=a.die==0?a:b,up=a.die==0?b:a;
                    P.push_back({IDX(m.hbt_landing,lo.point.x,lo.point.y),IDX(m.hbt_landing+1,up.point.x,up.point.y)});prev_layer=-1;continue;
                }
                if(s.resource.kind!=hc::ResourceKind::Horizontal && s.resource.kind!=hc::ResourceKind::Vertical) continue;
                const int g=m.group(s.resource);
                if(g<0 || g>=(int)m.representative.size()) continue;
                const int L=m.representative[g],k=(int)s.resource.kind;
                if(have && cl==L && ck==k && ex==a.point.x && ey==a.point.y) {ex=b.point.x;ey=b.point.y;}
                else {
                    flush();
                    if(prev_layer>=0 && prev_layer!=L && px==a.point.x && py==a.point.y && pd==a.die)
                        P.push_back({IDX(prev_layer,a.point.x,a.point.y),IDX(L,a.point.x,a.point.y)});
                    have=true;cl=L;ck=k;sx=a.point.x;sy=a.point.y;ex=b.point.x;ey=b.point.y;
                }
                prev_layer=L;px=b.point.x;py=b.point.y;pd=b.die;
            }
            flush();
        }
    }
    if(treefix) for(std::size_t o=0;o<out.size();++o) if(!links[o].empty()) {
        out[o].push_back({-1,-1});
        out[o].insert(out[o].end(),links[o].begin(),links[o].end());
    }
    return out;
}
// MYGR_STA_REPEAT=N (10-29 gap action 3, default 0 = never runs; notes/gap_reallen_sta_1029.md): after every later grouped
// pass (pattern pass >= 1, each maze rip-up round) one forced timing refresh on the current routed geometry (same
// critRefresh as MYGR_STA_AFTER_L / hfcrit: RC trees from route pairs, reference STA, adjoint -> new w_s), at most N in total.
// The next pass reads the new w_s through evaluate() (wire_price, rc_prices, turn_price) and the crit_real_len set.
// MYGR_STA_BEFORE_P0=1 (default off; needs MYGR_STA_AFTER_L_PUSH or _DATA): one more staAfterL on the initial trees, before P1 and pass 0, so the
// largest move stage (bp_fe 5106, ariane136 28602) and the P1 chains read a routed-tree view, not placement. Round 0 in [sta-L].
// Runs before density_electrical exists, so no electrical cache holds the old weights (CR1). notes/investigate/inv-10301010-51_prepass_reach.md.
inline bool staBeforeP0() {
    static const bool on=[] {const char* e=std::getenv("MYGR_STA_BEFORE_P0");return e!=nullptr && std::atoi(e)!=0;}();
    return on;
}
// CR1: a switch whose prerequisite is missing does nothing and says nothing else. One line per switch, once; prints nothing when none is set.
inline void warnStaSwitches() {
    static bool done=false;
    if(done) return;
    done=true;
    const auto on=[](const char* name) {const char* e=std::getenv(name);return e!=nullptr && *e!='\0' && std::atof(e)!=0.0;};
    const bool l=timing::TimingOwner::staAfterLEnabled(),d=timing::TimingOwner::staDataEnabled(),r=crit_real_len::reallen();
    if(on("MYGR_STA_AFTER_L_PUSH") && !l) printf("    [sta-switch] WARNING MYGR_STA_AFTER_L_PUSH is a no-op: needs MYGR_STA_AFTER_L=1\n");
    if(on("MYGR_STA_AFTER_L_DATA") && !l) printf("    [sta-switch] WARNING MYGR_STA_AFTER_L_DATA is a no-op: needs MYGR_STA_AFTER_L=1\n");
    if(on("MYGR_STA_BEFORE_P0") && !timing::TimingOwner::staPushEnabled()) printf("    [sta-switch] WARNING MYGR_STA_BEFORE_P0 is a no-op: needs MYGR_STA_AFTER_L=1 and MYGR_STA_AFTER_L_PUSH=1 or MYGR_STA_AFTER_L_DATA=1\n");
    if(timing::TimingOwner::staTreefixEnabled() && !l) printf("    [sta-switch] WARNING MYGR_STA_AFTER_L_TREEFIX has no sta_after_l bind: needs MYGR_STA_AFTER_L=1\n");
    if(on("MYGR_STA_AFTER_L_REROUTE") && !(d && r)) printf("    [sta-switch] WARNING MYGR_STA_AFTER_L_REROUTE is a no-op: needs MYGR_STA_AFTER_L=1, MYGR_STA_AFTER_L_DATA=1, MYGR_CRIT_REALLEN=1\n");
    if(on("MYGR_CRIT_PATHLEN") && !r) printf("    [sta-switch] WARNING MYGR_CRIT_PATHLEN is a no-op: needs MYGR_CRIT_REALLEN=1\n");
    if(on("MYGR_CRIT_PATHLEN") && on("MYGR_MAZE_DETOUR")) printf("    [sta-switch] WARNING MYGR_CRIT_PATHLEN with MYGR_MAZE_DETOUR: two per-sink path levers in one row, their effects cannot be told apart\n");
    if(on("MYGR_CRIT_REALLEN_CROSS") && !(d && r)) printf("    [sta-switch] WARNING MYGR_CRIT_REALLEN_CROSS is a no-op: needs MYGR_STA_AFTER_L=1, MYGR_STA_AFTER_L_DATA=1, MYGR_CRIT_REALLEN=1\n");
    fflush(stdout);
}
inline int staRepeatN() {
    static const int n=[]{const char* e=std::getenv("MYGR_STA_REPEAT");return e && *e ? std::max(0,std::atoi(e)) : 0;}();
    return n;
}
inline bool staRepeatAfterCoarse() {
    static const bool enabled=[] {
        const char* e=std::getenv("MYGR_STA_REPEAT_AFTER_COARSE");
        return e && std::atoi(e)!=0;
    }();
    // Relocate the existing single refresh, without adding reference calls or
    // changing the legacy multi-refresh schedule. The deferred tree pass then
    // sees calibration and electrical inputs from the completed coarse route.
    return enabled && routing_flow::timing3d() && staRepeatN()==1 &&
           timing::TimingOwner::staAfterLRounds()==1;
}
inline int& staRepeatDone() {static int done=0;return done;}
inline void staRepeat(Model& m,std::vector<Tree>& trees,const char* stage) {
    int& done=staRepeatDone();
    if(staRepeatN()<=0 || done>=staRepeatN()) return;
    const int round=++done;
    const auto pairs=groupedRoutePairs(m,trees);
    auto& owner=timing::timingOwner();
    // With MYGR_STA_AFTER_L_PUSH/_DATA a plain refresh would undo the split and leave evaluate() on the older inputs.
    const int reweighted=timing::TimingOwner::staPushEnabled()?owner.staAfterL(round+1,pairs):owner.critRefresh("sta_repeat",&pairs,true);
    retryInitialAfterElectricalRefresh(m,trees,reweighted,stage);
    const auto& cfg=td::palaTiming();
    int crit_nets=0;
    for(const auto& n:cfg.nets) {double w=0.0;for(double x:n.sink_weight) w+=x;crit_nets+=(n.active && w>0.0)?1:0;}
    printf("    [sta-rep] round=%d stage=%s crit_nets=%d wns_ps=%.3f tns_ps=%.3f nets_reweighted=%d max=%d\n",
           round,stage,crit_nets,owner.lastWnsPs(),owner.lastTnsPs(),reweighted,staRepeatN());
    fflush(stdout);
    crit_real_len::setCrit(stage);
}

inline bool serializeGroupedHandoff(const Model& m,int id,const Tree& t,routedb::net& n) {
    auto old_terms=n.hybrid_abstract_terminals;
    const auto old_physical=n.grouped_physical_handoff;
    n.grouped_physical_handoff.reset();
    auto old_edges=n.hybrid_abstract_edges;auto old_profiles=n.hybrid_abstract_layer_supply_profiles;
    n.hybrid_abstract_terminals.clear();n.hybrid_abstract_edges.clear();n.hybrid_abstract_layer_supply_profiles.clear();
    // A metal-sharing excursion carries one unit portal step per selected
    // HBT. Serialize it like the contest escape handoff (topology.hpp):
    // paired-HBT terminals on the HBT layers plus a kind-1 portal edge.
    auto portal=[](const hc::TreeEdge& e) {
        return e.path.steps.size()==1 && e.path.steps[0].resource.kind==hc::ResourceKind::Portal;
    };
    std::set<int> paired;
    for(const auto& e:t.edges) if(portal(e)) {paired.insert(e.first);paired.insert(e.second);}
    std::set<std::pair<int,int>> pin_at;
    if(!paired.empty()) {
        for(int pin:n.pins) if(pin>=0 && pin<TOTAL_GRID_SIZE) {
            const auto c=IDX_decode(pin);pin_at.insert({three_d_layer_to_die[c.l],XY_KEY(c.x,c.y)});}
        for(const auto& ap:n.pin_access_endpoints) if(ap.pin_route_encoded>=0 && ap.pin_route_encoded<TOTAL_GRID_SIZE) {
            const auto c=IDX_decode(ap.pin_route_encoded);pin_at.insert({three_d_layer_to_die[c.l],XY_KEY(c.x,c.y)});}
    }
    for(int i=0;i<(int)t.nodes.size();++i) {
        const auto& a=t.nodes[i];const bool hbt=paired.count(i)>0;
        int layer=hbt?m.hbt_landing+a.vertex.die:a.tag;
        if(layer<0 || layer>=L || three_d_layer_to_die[layer]!=a.vertex.die) layer=m.representative[m.groupBase(a.vertex.die)];
        const int pos=XY_KEY(a.vertex.point.x,a.vertex.point.y);
        n.hybrid_abstract_terminals.push_back({hbt?1:(a.vertex.die?2:0),a.vertex.die,layer,pos,
            a.required && (!hbt || pin_at.count({a.vertex.die,pos})>0),hbt});
    }
    int portals=0;bool matched=true;
    for(const auto& e:t.edges) {
        if(portal(e)) {
            const auto& s=e.path.steps[0];
            const Vertex lower=s.from.die==0?s.from:s.to, upper=s.from.die==0?s.to:s.from;
            const int lt=s.from.die==0?e.first:e.second, ut=s.from.die==0?e.second:e.first;
            auto c=std::find_if(n.selected_hbt_edges.begin(),n.selected_hbt_edges.end(),[&](const auto& h) {
                return h.x==lower.point.x && h.y==lower.point.y && h.upper_x==upper.point.x && h.upper_y==upper.point.y;});
            if(c==n.selected_hbt_edges.end()) {matched=false;break;}
            n.hybrid_abstract_edges.push_back({lt,ut,1,c->abstract_pattern_kind,c->cost,3,{}});++portals;
            continue;
        }
        std::vector<std::pair<int,int>> points;for(const auto& v:e.path.vertices) points.push_back({v.point.x,v.point.y});
        n.hybrid_abstract_edges.push_back({e.first,e.second,0,0,0,3,std::move(points)});
    }
    const bool ok=matched && portals==(int)n.selected_hbt_edges.size() &&
        graph::split_pin_only_hybrid_planar_runs_cpu(n.hybrid_abstract_terminals,n.hybrid_abstract_edges) &&
        graph::rebuild_hybrid_abstract_layer_supply_profiles_cpu(id,n);
    if(!ok) {n.hybrid_abstract_terminals.swap(old_terms);n.hybrid_abstract_edges.swap(old_edges);
        n.hybrid_abstract_layer_supply_profiles.swap(old_profiles);n.grouped_physical_handoff=old_physical;}
    // S4: PALA keeps every unit step on the layers of its grouped level
    // (feasible_layers mask; a step the tree does not name stays open).
    if(ok && m.levels>1) {
        std::map<std::tuple<int,int,int,int,int>,int> level_of;
        for(const auto& e:t.edges) for(const auto& st:e.path.steps) if(st.resource.kind!=hc::ResourceKind::Portal) {
            const Vertex a=m.first(st.resource),b=m.second(st.resource);
            level_of[{a.die,a.point.x,a.point.y,b.point.x,b.point.y}]=m.group(st.resource);
        }
        for(auto& prof:n.hybrid_abstract_layer_supply_profiles) {
          auto restricted_steps=prof.route_steps.copy();
          for(auto& u:restricted_steps) {
            auto key=std::make_tuple(u.die,std::min(u.from_x,u.to_x),std::min(u.from_y,u.to_y),std::max(u.from_x,u.to_x),std::max(u.from_y,u.to_y));
            auto f=level_of.find(key);if(f==level_of.end()) continue;
            std::vector<unsigned char> mask(u.feasible_layers.size(),0);bool any=false;
            for(int l:m.members[f->second]) if(l<(int)mask.size() && u.feasible_layers[l]) {mask[l]=1;any=true;}
            if(any) u.feasible_layers.swap(mask);
          }
          prof.route_steps=std::move(restricted_steps);
        }
    }
    if(ok && !graph::prepare_grouped_physical_handoff_cpu(id,n)) {
        n.hybrid_abstract_terminals.swap(old_terms);n.hybrid_abstract_edges.swap(old_edges);
        n.hybrid_abstract_layer_supply_profiles.swap(old_profiles);
        n.grouped_physical_handoff=old_physical;return false;
    }
    return ok;
}

// Serialize into caller-owned metadata; no live route or HBT publication.
inline bool prepareSharedPhysicalCandidate(const Model& m,int id,const Tree& source,
        routedb::net& prepared,HbtPublicationDiagnostic& info) {
    if(id<0 || id>=int(nets.size())) {info.reason="route_id";return false;}
    Tree serialized;
    routedb::net next;
    if(hasPortal(source)) {
        if(!prepareHbtPublicationFrom(m,id,source,nets[id],serialized,next,info,true)) return false;
    } else {
        if(!expandHbtPublicationEdges(m,source,serialized,info)) return false;
        next=nets[id];next.selected_hbt_edges.clear();next.forced_hbt_edges.clear();
        next.forced_hbt_escape_pairs.clear();next.has_forced_hbt_edges=false;
        next.hybrid_abstract_active_die_count=1;
        graph::refresh_net_selected_hbt_abstract_stats_cpu(next);
    }
    if(!serializeGroupedHandoff(m,id,serialized,next)) {info.reason="typed_handoff";return false;}
    // The candidate owns a frozen graph even when direct handoff reuse is off.
    if(!next.grouped_physical_handoff) {
        auto image=std::make_shared<graph::initial_route_detail::FrozenGroupPhysicalGraphCpu>();
        auto fail=[&](const char*,const char* reason,auto...) {info.reason=reason;return false;};
        if(!graph::initial_route_detail::buildFrozenGroupPhysicalGraph(next,id,*image,fail)) return false;
        next.grouped_physical_handoff=std::move(image);
    }
    prepared=std::move(next);return true;
}
inline bool publish(const Model& m,int id,const Tree& t) {
    if(initialTimingLocked(id)) return retainInitialHandoff(id);
    return serializeGroupedHandoff(m,id,t,nets[id]);
}

// P1 (todo section 13.11, approved 10-20): exact parallel per-net loops.
// A net's turn (remove its demand, evaluate, search, re-add) reads and
// writes only resources inside its box: pins, current tree and portal ends
// widened by the search reach (maze / excursion window 8, Pattern detour
// `pass`, a lift's walk to the portal's upper end, one GCell beside a run).
// Net i runs at level 1 + the highest level of the lower-numbered nets whose
// boxes share a tile with its box; nets of one level are disjoint, so the
// levels in order give exactly the serial result in net order (CUGR 2.0
// schedules disjoint boxes in parallel; we keep the net order instead of
// reordering).  MYGR_GROUPED_PARALLEL=1; off: the plain serial loop.
inline bool groupedParallel() {
    static const bool on=[]{const char* e=std::getenv("MYGR_GROUPED_PARALLEL");return e && std::atoi(e)!=0;}();
    return on;
}
inline bool groupedParallelLog() {
    static const bool on=[]{const char* e=std::getenv("MYGR_GROUPED_PARALLEL");return e && std::atoi(e)>=2;}();
    return on;
}
inline void inc(int& x) {
    #pragma omp atomic
    ++x;
}
// R2.1 probe (runtime plan 10-20 §10-11, report only): MYGR_GROUPED_BATCH_PROBE=1.
// Footprints per the R2.1 design, in 4-GCell tiles per die:
//  - Pattern pass p: every tree edge's box (endpoints and path) +- (p+1) on
//    its die; a lift-capable net (the static part of pattern()'s borrow test)
//    adds, on die 1, the upper ends of portals whose lower site is in its
//    die-0 tiles, +- 1 (+- 9 with MYGR_LIFT_MAZE).
//  - Maze: the required pins' box +- 8 on the home die plus the old tree
//    (both dies with S2 maze sharing).
// Before a pass it plans (a) the net-ordered DAG (last net per tile;
// InstantGR keeps the net order, p.446) and (b) capacity-capped greedy
// batches over the pass worklist (CUGR 1.0 Scheduler / la_par: huge nets
// first, then id order, lowest batch without a tile clash, size < S).  After
// the serial pass it predicts both from the measured turn times.  The route,
// ledger and order are untouched.
inline bool groupedBatchProbe() {
    static const bool on=[]{const char* e=std::getenv("MYGR_GROUPED_BATCH_PROBE");return e && std::atoi(e)!=0;}();
    return on;
}
inline std::vector<double>* grouped_turn_time=nullptr;  // set by the probe around a serial loop
struct BatchProbePlan {
    const char* stage="";int pass=0;
    std::vector<int> ready,work;                  // READY nets; the pass worklist
    std::vector<std::vector<int>> tiles;          // footprint tiles per net id
    int tiles_per_die=0;
};
inline BatchProbePlan batchProbePlan(const Model& m,const std::vector<Tree>& trees,const char* stage,int pass,bool maze) {
    BatchProbePlan P;P.stage=stage;P.pass=pass;
    constexpr int T=4;const int TX=(X+T-1)/T,TY=(Y+T-1)/T;P.tiles_per_die=TX*TY;
    // per die-0 tile: box of the upper ends of portals whose lower site lies in it
    std::vector<std::array<int,4>> upper(TX*TY,{X,Y,-1,-1});
    for(const auto& q:m.resources.portals) if(q.lower.die==0) {
        auto& u=upper[(q.lower.point.x/T)*TY+q.lower.point.y/T];
        u={std::min(u[0],q.upper.point.x),std::min(u[1],q.upper.point.y),std::max(u[2],q.upper.point.x),std::max(u[3],q.upper.point.y)};
    }
    const int up=liftMaze()?9:1;
    P.tiles.assign(NET_NUM,{});
    std::vector<char> mark(2*TX*TY,0);
    for(int id=0;id<NET_NUM;++id) {
        if(!GROUPED_ROUTE_READY[id]) continue;
        const Tree& t=trees[id];
        std::vector<int>& fp=P.tiles[id];
        auto stamp=[&](int die,int x0,int y0,int x1,int y1) {
            x0=std::max(0,x0);y0=std::max(0,y0);x1=std::min(X-1,x1);y1=std::min(Y-1,y1);
            for(int x=x0/T;x<=x1/T;++x) for(int y=y0/T;y<=y1/T;++y) {const int k=(die*TX+x)*TY+y;if(!mark[k]) {mark[k]=1;fp.push_back(k);}}
        };
        if(!maze) {
            const int r=routing_flow::timing3d()?std::max(8,pass+1):pass+1;
            for(const auto& e:t.edges) {
                int b[2][4]={{X,Y,-1,-1},{X,Y,-1,-1}};
                for(const auto& v:e.path.vertices) {auto& q=b[v.die];
                    q[0]=std::min(q[0],v.point.x);q[1]=std::min(q[1],v.point.y);q[2]=std::max(q[2],v.point.x);q[3]=std::max(q[3],v.point.y);}
                for(int d=0;d<2;++d) if(b[d][2]>=0) stamp(d,b[d][0]-r,b[d][1]-r,b[d][2]+r,b[d][3]+r);
            }
            const bool lift_capable=(excursion_budget_pairs>0 || patternDJ() || routing_flow::timing3d()) && shareForPass(pass) &&
                (patternDJ() || routing_flow::timing3d() || m.excursion_pairs<excursion_budget_pairs || routing_objective::hbtSoftExcess()) &&
                (t.home_die==0 || patternDJ() || routing_flow::timing3d()) && !hasPortal(t) &&
                graph::contest_single_die_metal_sharing_net_cpu(id) && nets[id].selected_hbt_edges.empty() &&
                !(nets[id].original_net_id>=0 && nets[id].original_net_id<(int)m.clock_nets.size() &&
                  m.clock_nets[nets[id].original_net_id]) && shareNegOk(nets[id].original_net_id);
            if(lift_capable) {
                const std::size_t n0=fp.size();
                for(std::size_t i=0;i<n0;++i) {const int k=fp[i];
                    if(t.home_die==1) {  // M5 symmetric: away die 0, same tile widened by up
                        if(k<TX*TY) continue;
                        const int kk=k-TX*TY,tx=kk/TY,ty=kk%TY;
                        stamp(0,tx*T-up,ty*T-up,tx*T+T-1+up,ty*T+T-1+up);continue;}
                    if(k>=TX*TY) continue;
                    const auto& u=upper[k];if(u[2]>=0) stamp(1,u[0]-up,u[1]-up,u[2]+up,u[3]+up);}
            }
        } else {
            int x0=X,y0=Y,x1=-1,y1=-1;
            for(const auto& n:t.nodes) if(n.required) {x0=std::min(x0,n.vertex.point.x);y0=std::min(y0,n.vertex.point.y);
                x1=std::max(x1,n.vertex.point.x);y1=std::max(y1,n.vertex.point.y);}
            if(x1>=0) {stamp(t.home_die,x0-8,y0-8,x1+8,y1+8);if(mazeShare()) stamp(1-t.home_die,x0-8,y0-8,x1+8,y1+8);}
            for(const auto& e:t.edges) for(const auto& v:e.path.vertices) stamp(v.die,v.point.x,v.point.y,v.point.x,v.point.y);
        }
        for(int k:fp) mark[k]=0;
        P.ready.push_back(id);
        const bool contributor=hc::treeHasOverflowContributor(m.resources,t);
        if(!maze ? (pass==0 || contributor) : ((portalRepair() || !hasPortal(t)) && contributor)) P.work.push_back(id);
    }
    return P;
}
inline void batchProbeReport(const BatchProbePlan& P,const std::vector<double>& turn) {
    const int threads=16;
    // (a) net-ordered DAG over all READY nets (their contributor test runs at the turn)
    std::vector<int> last(2*P.tiles_per_die,-1);std::vector<double> finish(NET_NUM,0.0);std::vector<int> depth(NET_NUM,0);
    double crit=0,sum_ready=0;int maxd=0;
    for(int id:P.ready) {
        double start=0;int d=0;
        for(int k:P.tiles[id]) {const int q=last[k];if(q>=0) {start=std::max(start,finish[q]);d=std::max(d,depth[q]+1);} last[k]=id;}
        finish[id]=start+turn[id];depth[id]=d;crit=std::max(crit,finish[id]);maxd=std::max(maxd,d);sum_ready+=turn[id];
    }
    // (b) capped greedy batches over the worklist
    std::vector<int> cover(2*P.tiles_per_die,0);int H=1;
    for(int id:P.work) for(int k:P.tiles[id]) H=std::max(H,++cover[k]);
    const int S=std::max(64,(int)std::ceil(1.25*P.work.size()/H));
    std::vector<int> order;std::vector<int> huge;
    for(int id:P.work) if((int)P.tiles[id].size()*16>=P.tiles_per_die) huge.push_back(id);else order.push_back(id);
    order.insert(order.begin(),huge.begin(),huge.end());
    std::vector<std::vector<uint64_t>> used(2*P.tiles_per_die);std::vector<int> size;std::vector<double> bmax,bsum;
    double sum_work=0,huge_time=0;
    for(int id:order) {
        std::vector<uint64_t> busy;
        for(int k:P.tiles[id]) {const auto& u=used[k];if(busy.size()<u.size()) busy.resize(u.size(),0);for(std::size_t w=0;w<u.size();++w) busy[w]|=u[w];}
        int b=0;
        for(;;++b) {const std::size_t w=b/64;const bool clash=w<busy.size() && (busy[w]>>(b%64)&1ULL);
            if(!clash && (b>=(int)size.size() || size[b]<S)) break;}
        if(b>=(int)size.size()) {size.resize(b+1,0);bmax.resize(b+1,0.0);bsum.resize(b+1,0.0);}
        ++size[b];bmax[b]=std::max(bmax[b],turn[id]);bsum[b]+=turn[id];sum_work+=turn[id];
        for(int k:P.tiles[id]) {auto& u=used[k];if(u.size()<=(std::size_t)(b/64)) u.resize(b/64+1,0);u[b/64]|=1ULL<<(b%64);}
    }
    for(int id:huge) huge_time+=turn[id];
    double pred=0;int small=0;std::vector<int> sz=size;
    for(std::size_t b=0;b<size.size();++b) {pred+=std::max(bmax[b],bsum[b]/threads);if(size[b]<threads) ++small;}
    std::sort(sz.begin(),sz.end());
    auto pct=[&](double f){return sz.empty()?0:sz[std::min(sz.size()-1,(std::size_t)(f*sz.size()))];};
    printf("    [probe-batch] stage=%s pass=%d ready=%zu work=%zu serial_loop=%.3f dag_depth=%d dag_critical=%.3f dag_pred=%.3f "
           "batches=%zu H=%d S=%d small=%d size_q50=%d q90=%d max=%d huge=%zu huge_sec=%.3f batch_pred=%.3f\n",
           P.stage,P.pass,P.ready.size(),P.work.size(),sum_ready,maxd+1,crit,std::max(crit,sum_ready/threads),
           size.size(),H,S,small,pct(0.5),pct(0.9),sz.empty()?0:sz.back(),huge.size(),huge_time,pred+(sum_ready-sum_work));
    fflush(stdout);
}

// MYGR_PROBE_ORDER=1 (report only; CoreFlow 3.4/3.3.3: nets are processed critical-first): Spearman correlation between
// the position in the processing order and -W(n), W = sum of td::palaTiming() sink weights (the posla key); +1 = most critical first.
inline void probeOrderReport(const char* stage,const std::vector<int>& order) {
    const auto& cfg=td::palaTiming();std::vector<double> pos,key;
    for(int id:order) {
        if(id<0 || id>=NET_NUM || !GROUPED_ROUTE_READY[id]) continue;
        const int o=nets[id].original_net_id;double w=0;
        if(o>=0 && o<(int)cfg.nets.size()) for(double x:cfg.nets[o].sink_weight) w+=x;
        pos.push_back((double)pos.size());key.push_back(-w);
    }
    auto ranks=[](const std::vector<double>& v) {
        std::vector<int> idx(v.size());std::iota(idx.begin(),idx.end(),0);
        std::stable_sort(idx.begin(),idx.end(),[&](int a,int b){return v[a]<v[b];});
        std::vector<double> rk(v.size());
        for(size_t i=0;i<idx.size();) {size_t j=i;while(j<idx.size() && v[idx[j]]==v[idx[i]]) ++j;
            for(size_t k=i;k<j;++k) rk[idx[k]]=0.5*(double)(i+j-1);i=j;}
        return rk;};
    const auto ra=ranks(pos),rb=ranks(key);const size_t n=pos.size();
    double ma=0,mb=0;for(size_t i=0;i<n;++i) {ma+=ra[i];mb+=rb[i];}
    if(n) {ma/=n;mb/=n;}
    double sab=0,saa=0,sbb=0;
    for(size_t i=0;i<n;++i) {sab+=(ra[i]-ma)*(rb[i]-mb);saa+=(ra[i]-ma)*(ra[i]-ma);sbb+=(rb[i]-mb)*(rb[i]-mb);}
    printf("    [probe-order] stage=%s nets=%zu spearman_pos_vs_criticality=%.4f (1 = most critical first)\n",
           stage,n,(saa>0 && sbb>0)?sab/std::sqrt(saa*sbb):0.0);fflush(stdout);
}
template <typename Work>
inline void forNets(const Model& m,const std::vector<Tree>& trees,int reach,Work work,const char* tag="",const std::vector<int>* subset=nullptr) {
    if(!groupedParallel() || omp_get_max_threads()<2) {
        if(subset) {for(int id:*subset) work(id);return;}  // MYGR_DENS_PAR: the given order
        if(grouped_turn_time) {
            for(int id=0;id<NET_NUM;++id) {const double t0=elapsed_time();work(id);(*grouped_turn_time)[id]=elapsed_time()-t0;}
        } else for(int id=0;id<NET_NUM;++id) work(id);
        return;
    }
    const double t0=elapsed_time();
    const int margin=std::max(8,reach)+2,T=8,tx=(X+T-1)/T,ty=(Y+T-1)/T;
    // A lift walks to the upper end of a portal whose lower site is on (or
    // one GCell beside) its path: per tile, the box of those upper ends.
    std::vector<std::array<int,4>> upper(tx*ty,{X,Y,-1,-1});
    for(const auto& q:m.resources.portals) {
        auto& u=upper[(q.lower.point.x/T)*ty+q.lower.point.y/T];
        u={std::min(u[0],q.upper.point.x),std::min(u[1],q.upper.point.y),std::max(u[2],q.upper.point.x),std::max(u[3],q.upper.point.y)};
    }
    // Dependencies: the last net of every tile of the box (net order kept on
    // every shared tile, hence on every shared resource).
    std::vector<int> last(tx*ty,-1),last_unit(initial_logical_units.size(),-1),indeg(NET_NUM,0),order;
    std::vector<std::vector<int>> succ(NET_NUM);
    std::vector<int> depth(NET_NUM,0);int max_depth=0;long long edges=0;
    std::vector<int> all_ids;
    if(!subset) {all_ids.resize(NET_NUM);std::iota(all_ids.begin(),all_ids.end(),0);}
    for(int id:(subset?*subset:all_ids)) {  // subset: dependency order = the caller's order
        if(!GROUPED_ROUTE_READY[id]) continue;  // work() returns at once for these
        int x0=X,y0=Y,x1=-1,y1=-1;
        auto cover=[&](int x,int y) {x0=std::min(x0,x);y0=std::min(y0,y);x1=std::max(x1,x);y1=std::max(y1,y);};
        for(int pin:nets[id].pins) {const auto q=IDX_decode(pin);cover(q.x,q.y);}
        for(const auto& n:trees[id].nodes) cover(n.vertex.point.x,n.vertex.point.y);
        for(const auto& e:trees[id].edges) for(const auto& v:e.path.vertices) cover(v.point.x,v.point.y);
        if(x1<0) continue;
        int a=std::max(0,x0-margin)/T,b=std::min(X-1,x1+margin)/T,c=std::max(0,y0-margin)/T,d=std::min(Y-1,y1+margin)/T;
        int ux0=X,uy0=Y,ux1=-1,uy1=-1;
        for(int i=a;i<=b;++i) for(int j=c;j<=d;++j) {const auto& u=upper[i*ty+j];
            if(u[2]>=0) {ux0=std::min(ux0,u[0]);uy0=std::min(uy0,u[1]);ux1=std::max(ux1,u[2]);uy1=std::max(uy1,u[3]);}}
        const int up=liftMaze()?9:1;  // the any-shape top stretch reaches 8 beyond the upper ends
        if(ux1>=0) {a=std::min(a,std::max(0,ux0-up)/T);c=std::min(c,std::max(0,uy0-up)/T);
                    b=std::max(b,std::min(X-1,ux1+up)/T);d=std::max(d,std::min(Y-1,uy1+up)/T);}
        std::vector<int> pre;
        for(int i=a;i<=b;++i) for(int j=c;j<=d;++j) {int& l=last[i*ty+j];if(l>=0) pre.push_back(l);l=id;}
        const int unit=initialUnit(id);
        if(unit>=0) {if(last_unit[unit]>=0) pre.push_back(last_unit[unit]);last_unit[unit]=id;}
        std::sort(pre.begin(),pre.end());pre.erase(std::unique(pre.begin(),pre.end()),pre.end());
        for(int p:pre) {succ[p].push_back(id);++indeg[id];depth[id]=std::max(depth[id],depth[p]+1);}
        edges+=pre.size();max_depth=std::max(max_depth,depth[id]);order.push_back(id);
    }
    // Ready nets run as soon as their predecessors are done (no level barriers).
    std::vector<std::atomic<int>> left(NET_NUM);
    for(int id:order) left[id].store(indeg[id],std::memory_order_relaxed);
    std::mutex mu;std::condition_variable cv;std::deque<int> ready;std::size_t done=0;
    for(int id:order) if(indeg[id]==0) ready.push_back(id);
    #pragma omp parallel
    {
        for(;;) {
            int id=-1;
            {std::unique_lock<std::mutex> lock(mu);
             cv.wait(lock,[&]{return !ready.empty() || done==order.size();});
             if(ready.empty()) break;
             id=ready.front();ready.pop_front();}
            work(id);
            std::vector<int> now;
            for(int s:succ[id]) if(left[s].fetch_sub(1,std::memory_order_acq_rel)==1) now.push_back(s);
            {std::lock_guard<std::mutex> lock(mu);
             for(int s:now) ready.push_back(s);++done;}
            cv.notify_all();
        }
    }
    if(groupedParallelLog())
        printf("    [grouped-par] %s nets=%zu deps=%lld depth=%d sec=%.3f\n",tag,order.size(),edges,max_depth+1,elapsed_time()-t0);
}

// after_first_pass (optional) may edit trees and the model's demand after
// pattern pass 0, e.g. to move input HBT boundaries (app.cpp M1 step 1).
// before_publish (optional) runs after the grouped Maze, e.g. to commit the
// Pattern excursions (unit portal steps, published as HBT edges) to the
// abstract HBT plan, restoring trees or withdrawing nets it cannot commit.
// E2 (V2_MATH_MODELS.md A.3): the repair compares J without the timing term
// (timing is the guard), and a reroute must keep every sink within its slack.
inline std::atomic<long> guard_rejects{0};
inline double repairCost(const Evaluation& e) {
    const bool keep_timing=e.initial_logical_timing || !searchNoTiming();
    if(probeDjAvail()) djAvailNote(1,keep_timing && e.loss_ps!=0.0);
    return keep_timing?e.cost:e.cost-(e.timing_price_um>=0?e.timing_price_um:routing_objective::config().timing_um_per_ps)*e.loss_ps;
}
// Opt-in serial evidence for sharing decisions. Reuse scores already consumed
// by admission; never trigger another RC/Ceff solve or change candidate order.
// Value "1" traces all routes; otherwise match one comma-separated substring.
inline bool sharingDecisionTrace(int id) {
    static const std::string filter=[] {
        const char* value=std::getenv("MYGR_HBT_DECISION_TRACE");
        return value?std::string(value):std::string{};
    }();
    if(filter.empty() || filter=="0") return false;
    if(filter=="1") return true;
    if(id<0 || id>=(int)nets.size()) return false;
    const int original=nets[id].original_net_id;
    if(original<0 || original>=(int)db::nets.size()) return false;
    const std::string& name=db::nets[original].name;
    std::size_t begin=0;
    while(begin<filter.size()) {
        const auto end=filter.find(',',begin);
        const auto part=filter.substr(begin,end==std::string::npos?end:end-begin);
        if(!part.empty() && name.find(part)!=std::string::npos) return true;
        if(end==std::string::npos) break;
        begin=end+1;
    }
    return false;
}
inline const char* sharingDecisionName(int id) {
    const int original=id>=0 && id<(int)nets.size()?nets[id].original_net_id:-1;
    return original>=0 && original<(int)db::nets.size()?db::nets[original].name.c_str():"unmapped";
}
inline void traceSharingDecision(const char* stage,int id,int index,bool fallback,
        const Tree& old,const Tree& next,const Evaluation& base,const Evaluation& candidate,
        double fee,double previous_best,bool eligible) {
    if(!sharingDecisionTrace(id)) return;
    const auto cap=[](const Evaluation& e) {
        return e.ceff_used?e.ceff_result.y.y1:e.initial_logical_timing?e.logical_cap_ff:
            std::numeric_limits<double>::quiet_NaN();
    };
    printf("    [hbt-decision-candidate] stage=%s net=%s route=%d candidate=%d fallback=%d "
           "portal=%d->%d valid=%d reason=%s eligible=%d previous_best_um=%.12g "
           "base_J_um=%.12g candidate_J_um=%.12g count_delta_um=%.12g "
           "delta_J_um=%.12g delta_terms_um=(wire=%.12g,via=%.12g,local_hbt=%.12g,timing=%.12g,congestion=%.12g) "
           "loss_ps=%.12g->%.12g C_ff=%.12g->%.12g "
           "ceff_used=%d->%d driver_ps=%.12g->%.12g source_slew_ps=%.12g->%.12g source_slew_price=%.12g->%.12g\n",
           stage,sharingDecisionName(id),id,index,int(fallback),int(hasPortal(old)),int(hasPortal(next)),
           int(candidate.valid),candidate.failure_stage,int(eligible),previous_best,
           repairCost(base),repairCost(candidate),fee,repairCost(candidate)+fee-repairCost(base),
           candidate.pt_wire_um-base.pt_wire_um,candidate.pt_via_um-base.pt_via_um,
           candidate.pt_hbt_um-base.pt_hbt_um,candidate.pt_time_um-base.pt_time_um,
           candidate.pt_cong_um-base.pt_cong_um,base.loss_ps,candidate.loss_ps,
           cap(base),cap(candidate),int(base.ceff_used),int(candidate.ceff_used),
           base.ceff_result.delay_ps,candidate.ceff_result.delay_ps,
           base.ceff_result.slew_ps,candidate.ceff_result.slew_ps,base.ceff_slew_price,candidate.ceff_slew_price);
}
// MYGR_HF_GUARD part 2: the upper-layer share of a high-fanout net may not drop (see hfGuard).
inline double upperShare(const Model& m,const Tree& t) {
    std::vector<double> up(m.G,0.0);std::vector<int> cnt(m.G,0);
    for(size_t l=0;l<m.group_of_layer.size();++l) {const int g=m.group_of_layer[l];if(g<0) continue;++cnt[g];if(l>=2) up[g]+=1.0;}
    double sum=0;int n=0;
    for(const auto& e:t.edges) for(const auto& st:e.path.steps)
        if(st.resource.kind!=hc::ResourceKind::Portal) {const int g=m.group(st.resource);if(g>=0 && g<m.G && cnt[g]) {sum+=up[g]/cnt[g];++n;}}
    return n?sum/n:0.0;
}
inline bool hfShareOk(const Model& m,int id,const Tree& old,const Tree& next) {
    if(!hfGuard() || !repairGuard() || grouped_phase!=1 || nets[id].pins.size()<100) return true;
    if(upperShare(m,next)<upperShare(m,old)-1e-9) {hf_rejects.fetch_add(1,std::memory_order_relaxed);return false;}
    return true;
}
inline bool guardSinkOk(int id,const std::vector<double>& sink_ps) {
    if(!repairGuard() || grouped_phase!=1 || id<0 || id>=(int)guard_ref_ps.size()) return true;
    const auto& ref=guard_ref_ps[id];const auto& sl=guard_slack_ps[id];
    if(ref.empty() || sink_ps.size()!=ref.size()) return true;
    if(hfGuard() && nets[id].pins.size()>=100)
        for(size_t i=0;i<ref.size();++i) if(sink_ps[i]-ref[i]>1e-6) {hf_rejects.fetch_add(1,std::memory_order_relaxed);guard_rejects.fetch_add(1,std::memory_order_relaxed);return false;}
    for(size_t i=0;i<ref.size();++i) {
        const double slack=i<sl.size()?sl[i]:std::numeric_limits<double>::infinity();
        if(!(std::fabs(slack)<1e20)) continue;  // unknown slack: no constraint
        if(sink_ps[i]-ref[i]>std::max(0.0,slack)+1e-6) {guard_rejects.fetch_add(1,std::memory_order_relaxed);return false;}
    }
    return true;
}
inline bool guardOk(int id,const Evaluation& e) {
    if(!guardSinkOk(id,e.sink_ps)) return false;
    for(const auto& [peer,delays]:e.peer_sink_ps) if(!guardSinkOk(peer,delays)) return false;
    return true;
}

// One Pattern epoch owns one fixed net-ID segment. Geometry, timing inputs,
// technology and the ledger are read-only until every worker has finished.
// Raw electrical results are consumed once, under the current serial ledger;
// they never survive a timing bind, after_first_pass, or critRefresh.
struct PatternElectrical {
    std::vector<std::uint64_t> key;
    Evaluation raw;
    bool reusable=false;
    // This image owns resource amounts, never live demand/capacity or prices.
    // The exact route/AP/peer key and the originating frozen model guard reuse.
    std::shared_ptr<const Usage> prepared_usage;
    const Model* usage_model=nullptr;
};
struct PatternCandidate {
    Tree tree;
    PatternElectrical electrical;
};
struct PatternProposal {
    int id=-1;
    PatternElectrical incumbent;
    std::vector<PatternCandidate> candidates;  // planar then lifted; stable ties
    int duplicate_electrical=0;
    std::exception_ptr exception;
};
struct PatternEpochStats {
    std::uint64_t segments=0,proposals=0,candidates=0,electrical_reused=0;
    std::uint64_t key_mismatch=0,portal_fresh=0,portal_electrical_reused=0,uncached_fresh=0,skipped_current=0;
    std::uint64_t duplicate_electrical=0,parallel_regions=0;
    bool persistent_team=false;
    int workers=1;
    double generate_sec=0,commit_sec=0;
};
inline void discardPatternSearchPrices(Evaluation& score) {
    score.rc_prices.clear();score.wire_price.clear();score.turn_price=0;
}
inline PatternElectrical freezePatternElectrical(const Model& m,int id,const Tree& tree,
                                                 bool search_prices=false,bool prepare_usage=false) {
    PatternElectrical saved;
    saved.reusable=FrozenElectricalCache::patternKey(id,tree,saved.key);
    // Portal R/C is frozen with geometry, peers, APs and the source model.
    // Its dynamic landing/scarcity fee is excluded from raw and recomputed
    // at consumption, alongside the current capacity/congestion checks.
    if(saved.reusable || search_prices)
        saved.raw=evaluateElectrical(m,id,tree,search_prices);
    if(prepare_usage && saved.reusable && preparedRouteUsage()) {
        saved.prepared_usage=std::make_shared<const Usage>(m.usage(id,tree));
        saved.usage_model=&m;
    }
    return saved;
}
// A scoped read/score transaction. Its geometry and model stay read-only from
// construction through score(); current ledger prices are read only at score().
// Overflow rejection still precedes fresh electrical evaluation.
class PatternResourceAdmission {
    const Model& model;
    int id;
    const Tree& tree;
    PatternElectrical& saved;
    Usage rebuilt;
    const Usage* image=nullptr;
    bool checked=false,matched=false;
    void checkIdentity() {
        if(checked)return;
        checked=true;
        if(saved.reusable) {
            std::vector<std::uint64_t> current;
            matched=FrozenElectricalCache::patternKey(id,tree,current) && current==saved.key;
        }
    }
public:
    PatternResourceAdmission(const Model& m,int net_id,const Tree& candidate,PatternElectrical& raw,
                             bool exclusive_unit_identity=false)
        :model(m),id(net_id),tree(candidate),saved(raw) {
        // Only unit-exclusive Local/Unified proposals can prove this identity
        // by ownership. Ordinary Pattern segments still compare full keys.
        if(exclusive_unit_identity) {checked=true;matched=saved.reusable;}
        if(preparedRouteUsage() && saved.prepared_usage && saved.usage_model==&model) {
            checkIdentity();
            if(matched) {image=saved.prepared_usage.get();++route_usage_work.reuses;}
        }
        if(!image) {rebuilt=model.usage(id,tree);image=&rebuilt;}
    }
    const Usage& usage() const {return *image;}
    bool matchesPreparedElectrical() {checkIdentity();return matched;}
    std::shared_ptr<const Usage> retainedUsage() const {
        return image==saved.prepared_usage.get()?saved.prepared_usage:nullptr;
    }
    Evaluation score(PatternEpochStats& stats) {
        checkIdentity();
        if(matched) {
            ++stats.electrical_reused;
            if(hasPortal(tree))++stats.portal_electrical_reused;
            saved.reusable=false;
            return priceEvaluation(model,id,tree,std::move(saved.raw),image);
        }
        if(saved.reusable)++stats.key_mismatch;
        else if(hasPortal(tree))++stats.portal_fresh;
        else ++stats.uncached_fresh;
        return evaluate(model,id,tree,false,image);
    }
};
inline Evaluation consumePatternElectrical(const Model& m,int id,const Tree& tree,
                                           PatternElectrical& saved,PatternEpochStats& stats) {
    if(saved.reusable) {
        std::vector<std::uint64_t> current;
        if(FrozenElectricalCache::patternKey(id,tree,current) && current==saved.key) {
            ++stats.electrical_reused;
            if(hasPortal(tree)) ++stats.portal_electrical_reused;
            saved.reusable=false;
            return priceEvaluation(m,id,tree,std::move(saved.raw));
        }
        ++stats.key_mismatch;
    } else if(hasPortal(tree)) ++stats.portal_fresh;
    else ++stats.uncached_fresh;
    return evaluate(m,id,tree,false);
}
inline bool groupedFrozenTeamSafe() {
    const char* probe=std::getenv("MYGR_PROBE_LVL");
    return !omp_in_parallel() && demand_view==nullptr && !(probe && std::atoi(probe)>0);
}
inline void generatePatternProposal(const Model& m,const std::vector<Tree>& trees,
        PatternProposal& proposal,int pass) {
    DemandView* previous=demand_view;
    struct Restore {DemandView* old;~Restore(){demand_view=old;}} restore{previous};
    try {
        const auto& old=trees[proposal.id];
        const Usage use=m.usage(proposal.id,old);
        DemandView view{&use,nullptr};demand_view=&view;
        proposal.incumbent=freezePatternElectrical(m,proposal.id,old,true);
        Tree planar,lifted;
        const bool planar_ok=pattern(m,proposal.id,old,pass,
            proposal.incumbent.raw,planar,&lifted);
        discardPatternSearchPrices(proposal.incumbent.raw);
        auto keep=[&](Tree&& candidate) {
            PatternCandidate out;out.tree=std::move(candidate);
            auto& score=out.electrical;
            score.reusable=FrozenElectricalCache::patternKey(proposal.id,out.tree,score.key);
            if(score.reusable && proposal.incumbent.reusable && score.key==proposal.incumbent.key) {
                score.raw=proposal.incumbent.raw;++proposal.duplicate_electrical;
            } else if(score.reusable) score.raw=evaluateElectrical(m,proposal.id,out.tree,false);
            proposal.candidates.push_back(std::move(out));
        };
        if(planar_ok) keep(std::move(planar));
        if(!lifted.edges.empty()) keep(std::move(lifted));
        // No frozen J/guard rejection: earlier serial commits may
        // make either geometry preferable, or change a logical peer.
    } catch(...) {proposal.exception=std::current_exception();}
}
inline std::vector<PatternProposal> generatePatternSegment(const Model& m,
        const std::vector<Tree>& trees,const std::vector<int>& ids,int pass,int* workers=nullptr) {
    std::vector<PatternProposal> result(ids.size());
    for(std::size_t i=0;i<ids.size();++i) result[i].id=ids[i];
    bool prepared=false;
    const int threads=groupedFrozenTeamSafe()?omp_get_max_threads():1;
    const auto team=runOrderedFrozenTeam(threads,false,[&](std::size_t& count) {
        count=result.size();return !std::exchange(prepared,true);
    },[&](std::size_t i) {generatePatternProposal(m,trees,result[i],pass);},[] {});
    if(workers) *workers=team.workers;
    return result;
}
inline bool commitPatternProposal(Model& m,std::vector<Tree>& trees,PatternProposal& proposal,
                                  PatternEpochStats& stats,bool& borrowed) {
    if(proposal.exception) std::rethrow_exception(proposal.exception);
    borrowed=false;
    const int id=proposal.id;auto& old=trees[id];
    const Usage old_use=m.usage(id,old);m.add(old_use,-1);
    // Nothing is published until all current electrical/resource/guard checks
    // finish. Exceptions restore the incumbent demand as well.
    struct Rollback {
        Model& m;const Usage& use;bool active=true;
        ~Rollback(){if(active) m.add(use,1);}
    } rollback{m,old_use};
    const bool old_portal=hasPortal(old);
    const auto base=consumePatternElectrical(m,id,old,proposal.incumbent,stats);
    double best=base.valid?repairCost(base):std::numeric_limits<double>::infinity();
    int winner=-1,planar=-1;
    double planar_cost=old_portal?std::numeric_limits<double>::infinity():best;
    double winner_raw=best,winner_fee=0;
    const bool drtile=MlsDrTile::enabled();long long winner_opened=0;
    for(int i=0;i<int(proposal.candidates.size());++i) {
        auto& candidate=proposal.candidates[i];
        const auto ev=consumePatternElectrical(m,id,candidate.tree,candidate.electrical,stats);
        const bool portal=hasPortal(candidate.tree);
        double fee=sharingPairTransitionFee(m,id,old,candidate.tree);
        if(!ev.valid) continue;
        long long opened=0;  // MYGR_MLS_DRTILE: away-die DR workers this excursion alone opens
        if(drtile && portal && !old_portal) fee+=m.drtile.fee(MlsDrTile::PATTERN,MlsDrTile::home(old),candidate.tree,&opened);
        const double raw=repairCost(ev),cost=raw+fee;
        if(!(cost<best-1e-8) && (portal || !(raw<planar_cost-1e-8))) continue;
        if(!guardOk(id,ev) || !hfShareOk(m,id,old,candidate.tree)) continue;
        if(!portal && raw<planar_cost-1e-8) {planar_cost=raw;planar=i;}
        if(cost<best-1e-8) {best=cost;winner=i;winner_raw=raw;winner_fee=fee;winner_opened=opened;}
    }
    if(winner<0) return false;
    auto& next=proposal.candidates[winner].tree;
    const bool next_portal=hasPortal(next);
    const Usage next_use=m.usage(id,next);
    if(next_portal && !old_portal) {
        if(drtile) m.drtile.commit(MlsDrTile::PATTERN,MlsDrTile::home(old),next,winner_opened);
        m.planar_fallback[id]=planar>=0?proposal.candidates[planar].tree:old;
        m.excursion_gain[id]=std::isfinite(planar_cost)?planar_cost-winner_raw-winner_fee:
            std::numeric_limits<double>::infinity();
        ++m.excursion_pairs;borrowed=true;
        if(hbtSiteTc2() && treeSite2Charge(m,id,next)>0.0) ++hbt_site2_pattern_applied;
    } else if(old_portal && !next_portal) {
        m.planar_fallback.erase(id);m.excursion_gain.erase(id);--m.excursion_pairs;
        p1_cluster_selected.erase(id);++m.withdrawn_pairs;
    }
    old=std::move(next);m.add(next_use,1);rollback.active=false;
    return true;
}
inline void commitPatternSegment(Model& m,std::vector<Tree>& trees,
        std::vector<PatternProposal>& proposals,int pass,PatternEpochStats& stats,
        int& tried,int& accepted,int& borrowed,int& changed) {
    // Generation failure is a segment-wide failure: inspect every slot in
    // stable order before publishing even the first proposal.
    for(const auto& proposal:proposals)
        if(proposal.exception) std::rethrow_exception(proposal.exception);
    for(auto& proposal:proposals) {
        stats.candidates+=proposal.candidates.size();
        stats.duplicate_electrical+=proposal.duplicate_electrical;
        if(pass>0 && !hc::treeHasOverflowContributor(m.resources,trees[proposal.id])) {
            ++stats.skipped_current;continue;
        }
        ++tried;bool added_pair=false;
        if(commitPatternProposal(m,trees,proposal,stats,added_pair)) {
            ++accepted;++changed;if(added_pair) ++borrowed;
        }
    }
}
inline PatternEpochStats runPatternEpochs(Model& m,std::vector<Tree>& trees,int pass,
                                          int& tried,int& accepted,int& borrowed,int& changed) {
    constexpr int segment_size=128;  // independent of worker count
    PatternEpochStats stats;int begin=0;
    std::vector<PatternProposal> proposals;
    double generating=0;
    const int threads=groupedFrozenTeamSafe()?omp_get_max_threads():1;
    const auto team=runOrderedFrozenTeam(threads,routing_flow::timing3d(),[&](std::size_t& count) {
        // Destruction and next-segment discovery happen only after publication.
        proposals.clear();
        while(begin<NET_NUM) {
            std::vector<int> ids;
            const int end=std::min(NET_NUM,begin+segment_size);
            for(int id=begin;id<end;++id) {
                if(!GROUPED_ROUTE_READY[id] || initialTimingLocked(id) ||
                   (pass==0 && p1_cluster_selected.count(id))) continue;
                if(pass>0 && !hc::treeHasOverflowContributor(m.resources,trees[id])) continue;
                ids.push_back(id);
            }
            begin=end;if(ids.empty()) continue;
            generating=elapsed_time();proposals.resize(ids.size());
            for(std::size_t i=0;i<ids.size();++i) proposals[i].id=ids[i];
            count=proposals.size();return true;
        }
        return false;
    },[&](std::size_t index) {generatePatternProposal(m,trees,proposals[index],pass);},[&] {
        const double generated=elapsed_time();
        ++stats.segments;stats.proposals+=proposals.size();stats.generate_sec+=generated-generating;
        commitPatternSegment(m,trees,proposals,pass,stats,tried,accepted,borrowed,changed);
        stats.commit_sec+=elapsed_time()-generated;
    });
    stats.workers=team.workers;stats.parallel_regions=team.parallel_regions;
    stats.persistent_team=team.persistent;
    return stats;
}

// On the common rip-up background, compare the additional overflow caused
// by each route. Absolute sums over different route supports include different
// pre-existing overflow and cannot establish a no-growth condition.
inline double localOverflowDelta(const Model& m,const Usage& image) {
    double total=0;
    for(const auto& [r,amount]:image) if(r.kind!=hc::ResourceKind::Portal) {
        const double excess=gdemand(m,r)-m.resources.capacity(r);
        total+=std::max(0.0,excess+amount)-std::max(0.0,excess);
    }
    return total;
}

// One serial planar net owns this transaction. Other routes, electrical
// inputs, APs and objective scales stay fixed until it closes. Rejected
// connections therefore leave both the full incumbent score and the ripped-up
// background unchanged. Accepted trees replace the usage/score together.
class SerialPlanarRepairContext {
    Model& model;
    int id;
    Tree& tree;
    Usage usage_;
    std::optional<Evaluation> score_;
    bool active_=false;
public:
    std::uint64_t score_builds=0,score_reuses=0,usage_builds=0;
    SerialPlanarRepairContext(Model& m,int net,Tree& old):model(m),id(net),tree(old) {
        if(!routing_flow::timing3d() || omp_in_parallel() || demand_view ||
           hasPortal(old) || m.planar_fallback.count(net))
            throw std::logic_error("serial planar repair requires an exclusive planar net");
        usage_=model.usage(id,tree);++usage_builds;
        model.add(usage_,-1);active_=true;
    }
    SerialPlanarRepairContext(const SerialPlanarRepairContext&)=delete;
    SerialPlanarRepairContext& operator=(const SerialPlanarRepairContext&)=delete;
    ~SerialPlanarRepairContext() {finish();}
    bool matches(int net,const Tree& old) const {return active_ && net==id && &old==&tree;}
    const Usage& usage() const {return usage_;}
    const Evaluation& incumbent() {
        if(!score_) {score_=evaluate(model,id,tree,true,&usage_);++score_builds;}
        else ++score_reuses;
        return *score_;
    }
    void accept(Tree&& next) {
        if(hasPortal(next))throw std::logic_error("planar repair introduced a portal");
        auto next_usage=model.usage(id,next);++usage_builds;
        tree=std::move(next);usage_=std::move(next_usage);score_.reset();
    }
    void finish() {if(active_) {model.add(usage_,1);active_=false;}}
};

// The resource transaction is serial and evaluates the entire current
// logical net, including its peer sides, for both incumbent and candidate.
inline bool repairLocalSparse(Model& m,int id,Tree& old,const LocalSparseConnection& cut,
        int offset,bool allow_sharing,LocalSparseStats& stats,bool& borrowed,bool density_pattern=false,
        FrozenElectricalCache* cache=nullptr,SerialPlanarRepairContext* held=nullptr) {
    borrowed=false;bool accepted=false;
    if(held && (!held->matches(id,old) || allow_sharing || cache))
        throw std::logic_error("invalid held planar repair context");
    Usage local_use;
    if(!held) {local_use=m.usage(id,old);m.add(local_use,-1);}
    const Usage& use=held?held->usage():local_use;
    Evaluation uncached;
    const Evaluation& base=held?held->incumbent():
        cache?cache->incumbent(id,old):(uncached=evaluate(m,id,old));
    if(!base.valid && std::strcmp(base.failure_stage,"resource_capacity")!=0 &&
       std::strcmp(base.failure_stage,"portal_capacity")!=0) {if(!held)m.add(use,1);return false;}
    const bool share=allow_sharing && mazeShare() && !hasPortal(old) &&
        (old.home_die==0 || mazeBothHome()) &&
        graph::contest_single_die_metal_sharing_net_cpu(id) && nets[id].selected_hbt_edges.empty() &&
        !(nets[id].original_net_id>=0 && nets[id].original_net_id<(int)m.clock_nets.size() &&
          m.clock_nets[nets[id].original_net_id]) && shareNegOk(nets[id].original_net_id);
    const double old_overflow=routing_flow::timing3d()?0.0:localOverflowDelta(m,use);
    double best=base.valid?repairCost(base):std::numeric_limits<double>::infinity();
    Tree selected;bool selected_share=false;
    hbt_site2_last_changed=false;
    auto candidates=density_pattern?localDensityPatternCandidates(m,id,old,base,cut,share,stats):
        localSparseCandidates(m,id,old,base,cut,offset,share,stats);
    if(const Tree* fallback=sharingFallback(m,id,old,cache)) {
        candidates.push_back(*fallback);++m.reconsidered_pairs;
        if(cache) cache->markFallbackReviewed(id);
    }
    const bool site2_changed=hbt_site2_last_changed;
    const bool drtile=MlsDrTile::enabled();long long selected_opened=0;
    for(auto& candidate:candidates) {
        const bool add_pair=!hasPortal(old) && hasPortal(candidate);
        double fee=sharingPairTransitionFee(m,id,old,candidate);
        if(!routing_flow::timing3d() &&
           localOverflowDelta(m,m.usage(id,candidate))>old_overflow+1e-9) continue;
        long long opened=0;  // MYGR_MLS_DRTILE: away-die DR workers this excursion alone opens
        if(drtile && add_pair) fee+=m.drtile.fee(MlsDrTile::MAZE,MlsDrTile::home(old),candidate,&opened);
        const auto ev=evaluate(m,id,candidate,false);
        if(ev.valid && repairCost(ev)+fee<best-1e-8 && guardOk(id,ev) && hfShareOk(m,id,old,candidate)) {
            best=repairCost(ev)+fee;selected=std::move(candidate);selected_share=add_pair;selected_opened=opened;
        }
    }
    if(!selected.edges.empty()) {
        if(selected_share) {
            if(drtile) m.drtile.commit(MlsDrTile::MAZE,MlsDrTile::home(old),selected,selected_opened);
            m.planar_fallback[id]=old;m.excursion_gain[id]=repairCost(base)-best;
            ++m.excursion_pairs;borrowed=true;
            if(site2_changed) hbt_site2_applied.fetch_add(1);   // TC=2: an accepted new share whose search chose a different site than the no-charge shadow
        } else if(hasPortal(old) && !hasPortal(selected)) {
            m.planar_fallback.erase(id);m.excursion_gain.erase(id);--m.excursion_pairs;
            p1_cluster_selected.erase(id);++m.withdrawn_pairs;
        }
        if(held)held->accept(std::move(selected));else old=std::move(selected);
        accepted=true;
    }
    if(!held)m.add(m.usage(id,old),1);
    if(accepted && cache) cache->invalidate(id);
    return accepted;
}

#include "grouped_tree_cost.hpp"
#include "grouped_local_epoch.hpp"
#include "grouped_unified_repair.hpp"

// C2 (MYGR_MAZE_DETOUR=eps, default off; LATD 02 Eq. 8-10): per-sink detour bound PL_max(s,t) = (1+eps)*PL_mht (Eq. 8) with a detour
// penalty in the cost, Cost(p) = Cost_cong(p) + lambda*Cost_detour(p) (Eq. 10), Cost_detour = max(0, PL - PL_max).  Differences from the
// paper (see notes/c2_detour.md): eps_i is flat (Eq. 9 with gamma=0, W_i=1); the weight is a per-sink multiplier kappa_s updated each maze
// round by a projected subgradient step (our dual step, not in the paper); critical sinks = top 5% by sink_weight (as probeDetour); the
// penalty enters the tree-level accept test of the maze (a path-length excess of a sink is a property of the whole tree, not additive
// per edge), not the single-source path search.  Units: PL in um (Model::length), cost is in um (timing_um_per_ps*ps), so 1 um of
// excess = 1 cost unit times kappa (dimensionless).
inline int mazeDetourMode() {
    static const int v=[]{const char* e=std::getenv("MYGR_MAZE_DETOUR_MODE");return e?std::atoi(e):0;}();
    return v;
}
inline std::atomic<long> detour2_tried{0},detour2_accepted{0};
inline double mazeDetourEps() {
    static const double v=[]{const char* e=std::getenv("MYGR_MAZE_DETOUR");return e?std::atof(e):0.0;}();
    return v;
}
inline double mazeDetourKappa0() {
    static const double v=[]{const char* e=std::getenv("MYGR_MAZE_DETOUR_KAPPA0");return e?std::atof(e):1.0;}();
    return v;
}
inline std::vector<std::vector<double>> detour_kappa;  // per net, per sink (empty = no critical sink)
inline double detour_w_thr=std::numeric_limits<double>::infinity();
// Tree path length from the driver and Manhattan distance per sink (probeDetour's metric); -1 = not available.
inline void sinkPathLens(const Model& m,int id,const Tree& t,std::vector<double>& d,std::vector<double>& mht,std::vector<Vertex>* sv_out=nullptr) {
    const auto& wn=td::palaTiming().nets[nets[id].original_net_id];
    d.assign(wn.sinks.size(),-1.0);mht.assign(wn.sinks.size(),-1.0);
    if(sv_out) sv_out->assign(wn.sinks.size(),Vertex{});
    std::map<Vertex,std::vector<std::pair<Vertex,double>>> adj;
    for(const auto& e:t.edges) for(const auto& st:e.path.steps) {
        const double len=st.resource.kind==hc::ResourceKind::Portal?0.0:m.length(st.from,st.to);
        adj[st.from].push_back({st.to,len});adj[st.to].push_back({st.from,len});
    }
    const Vertex drv{wn.driver[0],{wn.driver[1],wn.driver[2]}};
    if(!adj.count(drv)) return;
    std::map<Vertex,double> dist;dist[drv]=0;std::vector<Vertex> q{drv};
    for(size_t h=0;h<q.size();++h) for(const auto& [nx,len]:adj[q[h]]) if(!dist.count(nx)) {dist[nx]=dist[q[h]]+len;q.push_back(nx);}
    for(size_t i=0;i<wn.sinks.size();++i) {
        Vertex sv{wn.sinks[i][0],{wn.sinks[i][1],wn.sinks[i][2]}};
        auto it=dist.find(sv);
        if(it==dist.end() && i+1<wn.alternates.size()) for(const auto& a:wn.alternates[i+1]) {
            Vertex av{a[0],{a[1],a[2]}};it=dist.find(av);if(it!=dist.end()) {sv=av;break;}}
        const double mm=m.length(drv,sv);
        if(it==dist.end() || mm<=1e-9) continue;
        d[i]=it->second;mht[i]=mm;if(sv_out) (*sv_out)[i]=sv;
    }
}
// lambda*Cost_detour of a tree (Eq. 10): sum over critical sinks of kappa_s*max(0, PL_s - (1+eps)*PL_mht_s).
inline double detourPenalty(const Model& m,int id,const Tree& t) {
    if(mazeDetourEps()<=0 || id>=(int)detour_kappa.size() || detour_kappa[id].empty() || t.edges.empty()) return 0.0;
    std::vector<double> d,mm;sinkPathLens(m,id,t,d,mm);
    double pen=0;
    for(size_t i=0;i<d.size() && i<detour_kappa[id].size();++i)
        if(d[i]>=0 && detour_kappa[id][i]>0) pen+=detour_kappa[id][i]*std::max(0.0,d[i]-(1.0+mazeDetourEps())*mm[i]);
    return pen;
}
// Dual step at the start of a maze round: kappa_s <- max(0, kappa_s + kappa0*(PL_s-(1+eps)PL_mht_s)/PL_mht_s) on the current trees
// (relative violation, so kappa0 is net-size independent); raises kappa while the bound is violated, decays it when slack.
inline void detourRound(const Model& m,const std::vector<Tree>& trees,int round) {
    const auto& cfg=td::palaTiming();
    if(detour_kappa.empty()) {
        std::vector<double> ws;
        for(int id=0;id<NET_NUM;++id) {
            if(!GROUPED_ROUTE_READY[id]) continue;
            const int o=nets[id].original_net_id;
            if(o<0 || o>=(int)cfg.nets.size() || !cfg.nets[o].active || trees[id].edges.empty()) continue;
            for(double w:cfg.nets[o].sink_weight) ws.push_back(w);
        }
        std::sort(ws.begin(),ws.end(),std::greater<double>());
        if(!ws.empty()) detour_w_thr=ws[std::max<size_t>(1,ws.size()/20)-1];
        detour_kappa.assign(NET_NUM,{});
    }
    long viol=0,crit=0;double ksum=0;
    for(int id=0;id<NET_NUM;++id) {
        if(!GROUPED_ROUTE_READY[id]) continue;
        const int o=nets[id].original_net_id;
        if(o<0 || o>=(int)cfg.nets.size() || !cfg.nets[o].active || trees[id].edges.empty()) continue;
        const auto& wn=cfg.nets[o];
        std::vector<double> d,mm;sinkPathLens(m,id,trees[id],d,mm);
        auto& kap=detour_kappa[id];
        for(size_t i=0;i<d.size() && i<wn.sink_weight.size();++i) {
            if(!(wn.sink_weight[i]>=detour_w_thr) || !(wn.sink_weight[i]>0) || d[i]<0) continue;
            if(kap.empty()) kap.assign(wn.sinks.size(),0.0);
            const double excess=d[i]-(1.0+mazeDetourEps())*mm[i];
            kap[i]=std::max(0.0,kap[i]+mazeDetourKappa0()*excess/mm[i]);
            ++crit;ksum+=kap[i];viol+=excess>0;
        }
    }
    printf("    [maze-detour] round=%d viol_sinks=%ld kappa_mean=%.6f crit_sinks=%ld eps=%.3f kappa0=%.3f\n",
           round,viol,crit?ksum/crit:0.0,crit,mazeDetourEps(),mazeDetourKappa0());
    if(mazeDetourMode()==2) printf("    [maze-detour2] round=%d tried_total=%ld accepted_total=%ld\n",round,detour2_tried.load(),detour2_accepted.load());
    fflush(stdout);
}

// C2b (MYGR_MAZE_DETOUR_MODE=2, needs MYGR_MAZE_DETOUR=eps; modes 0/1 are the accept-test penalty above, unchanged).  LATD Eq. 8-10:
// (a) a critical net with a sink above PL_max = (1+eps)*PL_mht is offered to the maze even without an overflow / density reason;
// (b) for each violating sink s the driver->s path is searched with the detour penalty in the search cost: Cost(p) = Cost_cong(p) +
//     kappa_s*max(0, PL(p)-PL_max) is linearised to kappa_s per um of path length (exact above the bound, a shortness bias below it),
//     i.e. price(r)+kappa_s*length(r) (um) on every resource; the new paths join the old tree's edges and the shortest-path tree (by um)
//     of that union from the driver, pruned to the pins, is the candidate (the Steiner-tree maze cannot hold a per-sink bound: PL_s is a
//     property of the whole tree);
// (c) accepted only if the grouped timing loss (Evaluation::loss_ps) and the net's own overflow do not increase, the detour penalty
//     falls, and guardOk / hfShareOk hold.  Wire cost may rise (judged by F78 afterwards).
inline bool detour2On() {return mazeDetourEps()>0 && mazeDetourMode()==2;}
// Critical sinks (kappa_s>0) of tree t whose path exceeds (1+eps)*PL_mht; sv = the sink vertices on the tree.
inline std::vector<int> detourViolators(const Model& m,int id,const Tree& t,std::vector<Vertex>* sv=nullptr) {
    std::vector<int> out;
    if(id>=(int)detour_kappa.size() || detour_kappa[id].empty() || t.edges.empty()) return out;
    std::vector<double> d,mm;std::vector<Vertex> v;sinkPathLens(m,id,t,d,mm,&v);
    for(size_t i=0;i<d.size() && i<detour_kappa[id].size();++i)
        if(detour_kappa[id][i]>0 && d[i]>=0 && d[i]>(1.0+mazeDetourEps())*mm[i]) out.push_back((int)i);
    if(sv) *sv=std::move(v);
    return out;
}
inline bool detourReroute(const Model& m,int id,const Tree& old,const Evaluation& base,int round,const std::vector<int>& viol,
                          const std::vector<Vertex>& sv,Tree& next) {
    const auto& wn=td::palaTiming().nets[nets[id].original_net_id];
    struct E {Vertex a,b;Ref r;};
    std::vector<E> edges;
    for(const auto& e:old.edges) for(const auto& st:e.path.steps) edges.push_back({st.from,st.to,st.resource});
    const Vertex drv{wn.driver[0],{wn.driver[1],wn.driver[2]}};
    for(int i:viol) {
        const double kap=detour_kappa[id][i];
        hc::DieLocalSparseMaze maze(m.resources,4,(id+round)%4,routing_objective::config().via_um+(searchNoTiming()?0.0:base.turn_price),8);
        std::vector<hc::DieLocalSparseMaze::UnitSegment> segs;hc::DieLocalSparseMaze::Stats stats;
        std::vector<Vertex> pins{drv,sv[i]};
        if(!maze.route(old.home_die,pins,[&](const Ref& r){
               const double p=cheapestPrice(m,id,r,base);
               return r.kind==hc::ResourceKind::Portal?p:p+kap*m.length(m.first(r),m.second(r));},segs,stats)) continue;
        for(const auto& s:segs) edges.push_back({s.first,s.second,s.resource});
    }
    // Shortest-path tree (um) of the union from the driver; ties keep the first edge (old tree first).
    std::map<Vertex,std::vector<int>> inc;
    for(int k=0;k<(int)edges.size();++k) {inc[edges[k].a].push_back(k);inc[edges[k].b].push_back(k);}
    if(!inc.count(drv)) return false;
    std::map<Vertex,double> dist;std::map<Vertex,int> par;std::set<std::pair<double,Vertex>> pq;
    dist[drv]=0.0;pq.insert({0.0,drv});
    while(!pq.empty()) {
        const auto [dv,v]=*pq.begin();pq.erase(pq.begin());
        if(dv>dist[v]) continue;
        for(int k:inc[v]) {
            const Vertex u=edges[k].a==v?edges[k].b:edges[k].a;
            const double nd=dv+m.length(edges[k].a,edges[k].b);
            auto f=dist.find(u);
            if(f==dist.end() || nd<f->second-1e-9) {
                if(f!=dist.end()) pq.erase({f->second,u});
                dist[u]=nd;par[u]=k;pq.insert({nd,u});
            }
        }
    }
    std::set<int> keep;
    for(const auto& n:old.nodes) if(n.required) {
        for(Vertex v=n.vertex;!(v==drv);) {
            auto f=par.find(v);if(f==par.end()) return false;
            keep.insert(f->second);v=edges[f->second].a==v?edges[f->second].b:edges[f->second].a;
        }
    }
    next=Tree{};next.home_die=old.home_die;std::map<Vertex,int> nodes;
    auto ensure=[&](Vertex v) {auto [it,inserted]=nodes.emplace(v,nodes.size());
        if(inserted) next.nodes.push_back({v,-1,false});return it->second;};
    for(int k:keep) {
        int a=ensure(edges[k].a),b=ensure(edges[k].b);hc::Path path;
        path.vertices={edges[k].a,edges[k].b};path.steps={{edges[k].a,edges[k].b,edges[k].r}};
        next.edges.emplace_back(a,b,std::move(path),1);
    }
    for(const auto& n:old.nodes) if(n.required) {
        auto it=nodes.find(n.vertex);if(it!=nodes.end()) next.nodes[it->second]=n;
    }
    return !next.edges.empty();
}

#include "grouped_stage_audit.hpp"
#include "grouped_tree_dump.hpp"
#include "grouped_crit_path_len.hpp"

inline void run(const std::function<int(Model&,std::vector<Tree>&)>& after_first_pass={},
                const std::function<int(Model&,std::vector<Tree>&)>& before_publish={}) {
    const double begin=elapsed_time();Model m;m.initialize();
    shared_physical_candidate::reset();
    graph::grouped_physical_handoff_stats.reset();
    stage_trace::trace.reset();stage_trace::Ledger resource_audit;
    sparse_pair_searches=0;sparse_pair_expanded=0;sparse_pair_candidates=0;
    conn_priced_searches=0;conn_price_flips=0;conn_price_shadow_searches=0;
    sparse_top_searches=0;sparse_top_expanded=0;
    ceff_driver_inputs.clear();
    if(ceffEnabled()) {
        std::vector<int> ids;
        const char* fanout_env=std::getenv("MYGR_P17_P1CLUSTER_MIN_FANOUT");
        const int min_fanout=fanout_env?std::max(1,std::atoi(fanout_env)):200;
        const auto& cfg=td::palaTiming();
        for(int original=0;original<(int)cfg.nets.size();++original)
            if(cfg.nets[original].active &&
               cfg.nets[original].sinks.size()>=static_cast<std::size_t>(min_fanout))
                ids.push_back(original);
        // Ceff must also work when no earlier SLT/initial-tree experiment
        // requested the shared adjoints. This keeps PALA's technology and
        // weights intact and prepares only the existing trunk/driver view.
        if(timing::timingOwner().prepareTrunkWeights())
            ceff_driver_inputs=timing::timingOwner().trunkElectricalInputs(ids);
        int valid=0;for(const auto& entry:ceff_driver_inputs)
            valid+=entry.second.drv_ok && !entry.second.drv_arcs.empty();
        printf("    [p1-ceff-models] requested=%zu mapped=%zu valid=%d scope=high_fanout_real_source frozen=source_slew_RF_tables model=per_cell_arc_RF_max\n",
            ids.size(),ceff_driver_inputs.size(),valid);
    }
    GROUPED_ROUTE_READY.assign(NET_NUM,0);
    std::vector<Tree> trees(NET_NUM);int loaded=0,changed=0,projection_fallbacks=0;
    int typed_inputs=0,typed_loaded=0,deferred_materializations=0;
    int fallback_load=0,fallback_projection=0,fallback_publish=0;
    int background_refreshed=0,background_unrepresented=0;
    double fallback_seconds=0.0;
    auto materialize_deferred=[&](int id,int& reason_count,const char* reason) {
        if(!nets[id].initial_grouped_handoff_ready) return false;
        const double started=elapsed_time();
        RsmtOverlayDeltaBuffer layer_delta;
        // The fallback prepares private full metadata from the retained winner
        // and installs it only on success. It adds no geometry and performs no
        // CA search; only its physical-layer feedback enters this serial epoch.
        if(!routedb::materializeProductionInitialTreeFallback(nets[id],layer_delta))
            throw std::runtime_error("typed initial handoff fallback failed: net="+
                                     std::to_string(id)+" reason="+reason);
        rsmt_merge_overlay_delta_host(layer_delta);
        ++deferred_materializations;++reason_count;
        fallback_seconds+=elapsed_time()-started;
        return true;
    };
    auto add_materialized_background=[&](int id,bool required=false) {
        Tree physical;Usage use;bool needs_physical=false;
        // Full materialization can choose a different physical L on the current
        // snapshot. Only this route is reprojected, and its original union is
        // background demand; it remains outside grouped candidate generation.
        if(load(m,id,physical,&needs_physical,&use)) {
            trees[id]=std::move(physical);m.add(use,1);++background_refreshed;
        } else {
            trees[id]={};++background_unrepresented;
            if(required) throw std::runtime_error("typed publication fallback has no grouped background: net="+
                                                  std::to_string(id));
        }
    };
    struct ResetInitialView {~ResetInitialView(){initial_current_trees=nullptr;}} reset_initial_view;
    for(int id=0;id<NET_NUM;++id) {
        bool needs_physical=false;
        Usage original_usage;
        const bool typed=nets[id].initial_grouped_handoff_ready;
        typed_inputs+=typed;
        if(!load(m,id,trees[id],&needs_physical,&original_usage)) {
            if(materialize_deferred(id,fallback_load,"load")) add_materialized_background(id);
            continue;
        }
        typed_loaded+=typed;
        GROUPED_ROUTE_READY[id]=!needs_physical;
        if(needs_physical) {
            ++projection_fallbacks;
            if(materialize_deferred(id,fallback_projection,"projection_cycle")) {
                add_materialized_background(id);
                continue;
            }
        } else ++loaded;
        m.add(needs_physical?original_usage:m.usage(id,trees[id]),1);
    }
    if(subsetDie()) {
        const char* dd=std::getenv("MYGR_DIAG_DRIVER");
        const auto& wcfg=td::palaTiming().nets;
        for(int id=0;dd && *dd && id<NET_NUM;++id) {
            const int on=nets[id].original_net_id;
            if(on<0 || on>=(int)db::nets.size() || db::nets[on].pin_names.empty() ||
               db::nets[on].pin_names.front().find(dd)==std::string::npos) continue;
            int sinks=0,alt_other=0,alt_any=0;
            if(on<(int)wcfg.size() && wcfg[on].active) {
                sinks=(int)wcfg[on].sinks.size();
                for(int i=0;i<sinks;++i) {
                    const int pin_die=wcfg[on].sinks[i][0];bool other=false,any=false;
                    if(i+1<(int)wcfg[on].alternates.size()) for(const auto& al:wcfg[on].alternates[i+1]) {any=true;if(al[0]!=pin_die) other=true;}
                    alt_any+=any;alt_other+=other;
                }
            }
            int req=0;for(const auto& nd:trees[id].nodes) req+=nd.required;
            printf("    [subset-die-diag] net=%s id=%d sinks=%d sinks_with_alternate=%d sinks_with_other_die_alternate=%d tree_nodes=%zu required=%d has_portal=%d home_die=%d\n",
                db::nets[on].name.c_str(),id,sinks,alt_any,alt_other,trees[id].nodes.size(),req,(int)hasPortal(trees[id]),trees[id].home_die);
        }
        fflush(stdout);
    }
    printf("[%5.1f] [grouped-search] groups=%d loaded=%d fallback=%d projection_cycle_fallbacks=%d physical_la_passes=1 physical_repair_rounds=1\n",
        elapsed_time(),m.G,loaded,NET_NUM-loaded,projection_fallbacks);fflush(stdout);
    prepareInitialLogicalUnits(trees);
    recordGroupedStage("initial",trees);
    auditGroupedStage(resource_audit,"initial",m,trees,true);
    validateInitialLogicalBaselines(m,trees);
    prepareGroupedCeffBaselines(m,trees);
    if(staBeforeP0() && timing::TimingOwner::staPushEnabled()) {
        const auto tree_pairs=groupedRoutePairs(m,trees);
        const int reweighted=timing::timingOwner().staAfterL(0,tree_pairs);
        retryInitialAfterElectricalRefresh(m,trees,reweighted,"before_pattern",false);
    }
    const auto p1_sparse_before=sparseSharingSnapshot();
    runP1Clusters(m,trees);
    runPostP1Tree3d(m,trees);
    if(routing_flow::timing3d()) reportSparseSharingStage("p1",0,p1_sparse_before);
    // Probe I (todo section 13, S2 diagnosis): MYGR_PROBE_HEAVY=K follows the
    // grouped timing loss, wire length and overflow contribution of the K
    // loaded nets with the most pins after every Pattern pass and every maze
    // round.  Report only.
    std::vector<int> heavy;
    if(const char* ph=std::getenv("MYGR_PROBE_HEAVY"); ph && std::atoi(ph)>0) {
        for(int id=0;id<NET_NUM;++id) if(GROUPED_ROUTE_READY[id]) heavy.push_back(id);
        std::sort(heavy.begin(),heavy.end(),[](int a,int b){return nets[a].pins.size()>nets[b].pins.size();});
        if((int)heavy.size()>std::atoi(ph)) heavy.resize(std::atoi(ph));
    }
    auto probe_heavy=[&](const char* stage,int k) {
        for(int id:heavy) {
            const auto use=m.usage(id,trees[id]);m.add(use,-1);
            const auto e=evaluate(m,id,trees[id]);
            m.add(use,1);
            double wl=0;for(const auto& ed:trees[id].edges) for(const auto& st:ed.path.steps)
                if(st.resource.kind!=hc::ResourceKind::Portal) wl+=m.length(st.from,st.to);
            const int orig=nets[id].original_net_id;
            printf("    [probe-heavy] stage=%s%d net=%s pins=%zu loss_ps=%.1f wl_um=%.1f contributor=%d portal=%d\n",stage,k,
                orig>=0 && orig<(int)db::nets.size()?db::nets[orig].name.c_str():"?",nets[id].pins.size(),e.loss_ps,wl,
                (int)hc::treeHasOverflowContributor(m.resources,trees[id]),(int)hasPortal(trees[id]));
        }
        if(!heavy.empty()) fflush(stdout);
    };
    probe_heavy("load",0);
    // PT level 2 (E2, V5): the grouped surrogate timing of every loaded net
    // (sum of evaluate().loss_ps on its own-use-removed view) and planar wire
    // length, so the grouped stage has a timing trajectory.  Report only.
    auto probe_grouped_loss=[&](const char* stage) {
        const char* e=std::getenv("MYGR_PROBE_TRAJ");if(!e || std::atoi(e)<2) return;
        double loss=0,wl=0;int n=0;std::set<int> seen_units;
        for(int id=0;id<NET_NUM;++id) {
            if(!GROUPED_ROUTE_READY[id] || trees[id].edges.empty()) continue;
            const auto use=m.usage(id,trees[id]);m.add(use,-1);
            const auto ev=evaluate(m,id,trees[id]);m.add(use,1);
            const int unit=initialUnit(id);
            if(ev.valid && (unit<0 || seen_units.insert(unit).second)) {loss+=ev.loss_ps;++n;}
            for(const auto& ed:trees[id].edges) for(const auto& st:ed.path.steps)
                if(st.resource.kind!=hc::ResourceKind::Portal) wl+=m.length(st.from,st.to);
        }
        printf("    [probe-traj-grouped] stage=%s loss_ps_sum=%.1f nets=%d wl_um=%.1f group_of=%.6g\n",
            stage,loss,n,wl,m.resources.totalOverflow());fflush(stdout);
    };
    probe_grouped_loss("load");
    // V9 probe (MYGR_PROBE_PR=1, report only): overflow on die-0 planar edges that the same position on die 1 could absorb.
    auto probe_pr=[&](const char* stage) {
        const char* e=std::getenv("MYGR_PROBE_PR");if(!e || std::atoi(e)<1) return;
        double tot=0,rel=0;int edges=0;
        for(int kind=0;kind<2;++kind) {
            const int n=kind==0?(int)m.resources.horizontal.size():(int)m.resources.vertical.size();
            for(int i=0;i<n;++i) {
                Ref r;r.kind=kind==0?hc::ResourceKind::Horizontal:hc::ResourceKind::Vertical;r.index=i;
                if(m.resources.planarDie(r)!=0) continue;
                const double ov=std::max(0.0,m.resources.demand(r)-m.resources.capacity(r));
                if(ov<=1e-9) continue;
                tot+=ov;++edges;
                Ref ro;const Vertex a=m.first(r),b=m.second(r);
                if(!m.resources.resourceBetween(Vertex{1,a.point},Vertex{1,b.point},ro,0)) continue;
                double spare=0;
                for(int k=0;k<m.levels;++k) {const Ref q=m.atLevel(ro,k);spare+=std::max(0.0,m.resources.capacity(q)-m.resources.demand(q));}
                if(spare>=ov-1e-9) rel+=ov;
            }
        }
        printf("    [probe-pr] stage=%s of_total=%.6g of_relievable=%.6g frac=%.4f edges=%d\n",stage,tot,rel,tot>0?rel/tot:0.0,edges);fflush(stdout);
    };
    // E1 posla: coarse layer assignment order = criticality (sum of sink
    // weights of the original net, heaviest first), then net id.
    std::vector<int> la_order;
    if(groupMode()==2) {
        const auto& cfg=td::palaTiming();std::vector<std::pair<double,int>> key;
        for(int id=0;id<NET_NUM;++id) {
            double w=0;const int o=nets[id].original_net_id;
            if(o>=0 && o<(int)cfg.nets.size()) for(double x:cfg.nets[o].sink_weight) w+=x;
            key.push_back({-w,id});
        }
        std::stable_sort(key.begin(),key.end());
        int weighted=0;for(const auto& k:key) {la_order.push_back(k.second);weighted+=k.first<0;}
        printf("    [grouped-posla] order=criticality weighted_nets=%d of %d\n",weighted,NET_NUM);
    }
    // F23 re-judgement (MYGR_TIMING_REJUDGE): the pass-0 trees and their
    // grouped timing loss, kept to re-judge later congestion detours.
    std::vector<Tree> pass0_tree;std::vector<double> pass0_loss;
    // E2: the guard reference = every net's grouped sink Elmore after pass 0,
    // with the imported reference slack of each sink.
    double quota_lambda_prev=0.0;  // E4 dual: max lambda over earlier passes
    crit_real_len::setCrit("before_pattern");  // MYGR_CRIT_REAL_LEN=1: critical set from the initial weights (off: returns)
    for(int pass=0;pass<4;++pass) {
        const auto pattern_sparse_before=sparseSharingSnapshot();
        grouped_phase=pass==0?0:1;
        if(pass==1 && repairGuard()) buildGroupedGuardReferences(m,trees);
        int tried=0,accepted=0,borrowed=0;double before=m.resources.totalOverflow();
        // Excursion offers of this pass: J advantage over the net's best
        // portal-free tree, and the excursion tree.
        std::vector<std::tuple<double,int,Tree>> offers;
        std::vector<std::optional<std::tuple<double,int,Tree>>> offer_of(NET_NUM);
        BatchProbePlan probe_plan;std::vector<double> probe_turn;
        if(groupedBatchProbe()) {probe_plan=batchProbePlan(m,trees,"pattern",pass,false);probe_turn.assign(NET_NUM,0.0);grouped_turn_time=&probe_turn;}
        lcf_active=false;
        if(lStep()==3 && pass==0) {  // CoreFlow rc_dem: weighted extra demand, local to pass 0
            const auto& cfg=td::palaTiming();std::vector<double> w(NET_NUM,0.0);double wmax=0;
            for(int id=0;id<NET_NUM;++id) {const int o=nets[id].original_net_id;
                if(o>=0 && o<(int)cfg.nets.size()) for(double x:cfg.nets[o].sink_weight) w[id]+=x;
                wmax=std::max(wmax,w[id]);}
            lcf_tc.assign(NET_NUM,0.0);if(wmax>0) for(int id=0;id<NET_NUM;++id) lcf_tc[id]=w[id]/wmax;
            lcf_extra_h.assign(m.resources.horizontal.size(),0.0);lcf_extra_v.assign(m.resources.vertical.size(),0.0);
            for(int id=0;id<NET_NUM;++id) if(GROUPED_ROUTE_READY[id]) lcfAdd(m,id,m.usage(id,trees[id]),1.0);
            lcf_active=true;printf("    [grouped-lcf] tc=W/Wmax Wmax=%.6g\n",wmax);
        }
        auto pattern_net=[&](int id) {
            if(!GROUPED_ROUTE_READY[id] || initialTimingLocked(id)) return;
            // The complete Ceff-priced cluster is the pass-zero incumbent.
            // Later repairs still compete with it under the full objective.
            if(pass==0 && p1_cluster_selected.count(id)) return;
            auto& old=trees[id];
            if(pass>0 && !hc::treeHasOverflowContributor(m.resources,old)) return;
            inc(tried);const auto use=m.usage(id,old);m.add(use,-1);
            if(lcf_active) lcfAdd(m,id,use,-1.0);
            const auto base=evaluate(m,id,old);Tree next,lifted;
            if(groupMode()==2 && pass==0) {
                // Coarse LA requires one home-die level. First normalize the
                // initial geometry to that same constraint; a new L-shaped
                // geometry competes with this feasible incumbent in full J.
                Tree best_t;double best_c=std::numeric_limits<double>::infinity();int best_k=-1;
                Tree inherited_t;double inherited_c=std::numeric_limits<double>::infinity();int inherited_k=-1;
                // F53 probe (MYGR_PROBE_LVL=N): per level, did pattern() return a tree, is it valid, its J
                // vs the loaded tree, for the first N nets (this loop is serial: pos_force_level is global).
                static const int probe_lvl=[]{const char* e=std::getenv("MYGR_PROBE_LVL");return e?std::atoi(e):0;}();
                static int probe_lvl_n=0;const bool plv=probe_lvl_n<probe_lvl;
                if(plv) {++probe_lvl_n;printf("    [probe-lvl] net=%d base_valid=%d base=%.6g",id,(int)base.valid,base.cost);}
                for(int k=0;k<m.levels;++k) {
                    pos_force_level=k;
                    Tree inherited;
                    if(pattern(m,id,old,pass,base,inherited,nullptr,true)) {
                        const auto ev=evaluate(m,id,inherited);
                        if(ev.valid && ev.cost<inherited_c-1e-8) {
                            inherited_c=ev.cost;inherited_t=std::move(inherited);inherited_k=k;
                        }
                    }
                    Tree cand;pattern_fail=0;
                    const bool got=pattern(m,id,old,pass,base,cand,nullptr);
                    if(got) {
                        const auto ev=evaluate(m,id,cand);
                        if(plv) printf(" k%d=got valid=%d J=%.6g turn=%.6g",k,(int)ev.valid,ev.cost,ev.turn_price);
                        if(ev.valid && ev.cost<best_c-1e-8) {best_c=ev.cost;best_t=std::move(cand);best_k=k;}
                    } else if(plv) printf(" k%d=none(f=%d)",k,pattern_fail);
                }
                if(inherited_k>=0 && !(best_k>=0 && best_c<inherited_c-1e-8 &&
                    guardOk(id,evaluate(m,id,best_t)) && hfShareOk(m,id,inherited_t,best_t))) {
                    best_c=inherited_c;best_t=std::move(inherited_t);best_k=inherited_k;
                }
                if(plv) printf("\n");
                // E3 SH_LA: at the chosen level, the lift is offered against
                // the level tree (committed with the budget after the pass).
                Tree la_lifted;
                if(best_k>=0 && shareLA()) {pos_force_level=best_k;Tree dummy;pattern(m,id,old,pass,base,dummy,&la_lifted);}
                pos_force_level=-1;
                if(best_k>=0) {pos_net_level[id]=best_k;pos_net_home[id]=old.home_die;old=std::move(best_t);inc(accepted);inc(changed);}
                if(!la_lifted.edges.empty()) {
                    const auto candidate=evaluate(m,id,la_lifted);
                    if(candidate.valid && candidate.cost<best_c-1e-8) offer_of[id].emplace(best_c-candidate.cost,id,std::move(la_lifted));
                }
                {const auto u2=m.usage(id,old);m.add(u2,1);if(lcf_active) lcfAdd(m,id,u2,1.0);}
                return;
            }
            const bool planar_ok=pattern(m,id,old,pass,base,next,&lifted);
            double best=base.valid?repairCost(base):std::numeric_limits<double>::infinity();
            if(planar_ok) {
                const auto candidate=evaluate(m,id,next,false);
                // A valid loaded initial route is the incumbent, including
                // pass zero. Legality alone cannot justify replacing it.
                const bool take=candidate.valid && repairCost(candidate)<best-1e-8 &&
                    guardOk(id,candidate) && hfShareOk(m,id,old,next);
                if(take) {best=repairCost(candidate);old=std::move(next);inc(accepted);inc(changed);}
            }
            if(!lifted.edges.empty()) {
                const auto candidate=evaluate(m,id,lifted,false);
                if(candidate.valid && repairCost(candidate)<best-1e-8 && guardOk(id,candidate))
                    offer_of[id].emplace(best-repairCost(candidate),id,std::move(lifted));
            }
            {const auto u2=m.usage(id,old);m.add(u2,1);if(lcf_active) lcfAdd(m,id,u2,1.0);}
        };
        if(probeOrder() && pass==0) {  // report only
            if(groupMode()==2) probeOrderReport("grouped_pass0_L_posla",la_order);
            else {std::vector<int> ord(NET_NUM);std::iota(ord.begin(),ord.end(),0);probeOrderReport("grouped_pass0_L_netid",ord);}
        }
        if(MlsDrTile::enabled()) m.drtile.rebuild(trees,routing_objective::config().reference_wire_um);
        const bool pattern_epochs=routing_flow::timing3d() && groupMode()==0 &&
            lStep()==2 && !lcf_active && demand_view==nullptr;
        if(routing_flow::timing3d() && !pattern_epochs)
            printf("    [grouped-pattern-epoch] pass=%d dispatch=legacy reason=incompatible_mode "
                   "group_mode=%d l_step=%d lcf_active=%d demand_view=%d\n",pass,groupMode(),
                   lStep(),int(lcf_active),int(demand_view!=nullptr));
        if(pattern_epochs) {
            const auto work=runPatternEpochs(m,trees,pass,tried,accepted,borrowed,changed);
            printf("    [grouped-pattern-epoch] pass=%d segment_size=128 segments=%llu workers=%d "
                   "proposals=%llu candidates=%llu generate_sec=%.6f commit_sec=%.6f "
                   "electrical_reused=%llu key_mismatch=%llu portal_fresh=%llu uncached_fresh=%llu "
                   "skipped_current=%llu duplicate_electrical=%llu portal_electrical_reused=%llu "
                   "hbt_pricing=current dispatch=frozen_generate_ordered_commit parallel_regions=%llu team=%s\n",pass,
                (unsigned long long)work.segments,work.workers,(unsigned long long)work.proposals,
                (unsigned long long)work.candidates,work.generate_sec,work.commit_sec,
                (unsigned long long)work.electrical_reused,(unsigned long long)work.key_mismatch,
                (unsigned long long)work.portal_fresh,(unsigned long long)work.uncached_fresh,
                (unsigned long long)work.skipped_current,(unsigned long long)work.duplicate_electrical,
                (unsigned long long)work.portal_electrical_reused,(unsigned long long)work.parallel_regions,
                work.persistent_team?"persistent":"per_wave_or_serial");
        }
        else if(groupMode()==2 && pass==0) {
            for(int id:la_order) pattern_net(id);
            std::array<int,3> per{};int unset=0;
            for(int id=0;id<NET_NUM;++id) if(GROUPED_ROUTE_READY[id]) {if(pos_net_level[id]>=0) ++per[pos_net_level[id]];else ++unset;}
            printf("    [grouped-posla] levels=%d level0=%d level1=%d level2=%d unset=%d\n",m.levels,per[0],per[1],per[2],unset);
        }
        else if(lSnapshot() && pass==0) {
            // Jacobi: the ledger is not touched during the decisions; the DemandView removes only the net's own use (the same view
            // the speculative path uses), so every net sees the loaded map minus itself. Commit after all decisions, in net order.
            if(lcf_active || lStep()==0) throw std::runtime_error("MYGR_L_SNAPSHOT needs MYGR_L_STEP=t or rc");
            const double t0=elapsed_time();
            std::vector<Tree> picked(NET_NUM);std::vector<char> took(NET_NUM,0);
            std::vector<int> ids;for(int id=0;id<NET_NUM;++id) if(GROUPED_ROUTE_READY[id]) ids.push_back(id);
            #pragma omp parallel for schedule(dynamic,1)
            for(int i=0;i<(int)ids.size();++i) {
                const int id=ids[i];const Tree& old=trees[id];
                if(p1_cluster_selected.count(id) || initialTimingLocked(id)) continue;
                const Usage use=m.usage(id,old);DemandView view;view.minus=&use;demand_view=&view;
                inc(tried);
                const auto base=evaluate(m,id,old);Tree next,lifted;
                const bool planar_ok=pattern(m,id,old,pass,base,next,&lifted);
                double best=base.valid?repairCost(base):std::numeric_limits<double>::infinity();
                if(planar_ok) {
                    const auto candidate=evaluate(m,id,next);
                    if(candidate.valid && repairCost(candidate)<best-1e-8 &&
                       guardOk(id,candidate) && hfShareOk(m,id,old,next)) {
                        best=repairCost(candidate);picked[id]=std::move(next);took[id]=1;
                    }
                }
                if(!lifted.edges.empty()) {
                    const auto candidate=evaluate(m,id,lifted);
                    if(candidate.valid && repairCost(candidate)<best-1e-8 && guardOk(id,candidate))
                        offer_of[id].emplace(best-repairCost(candidate),id,std::move(lifted));
                }
                demand_view=nullptr;
            }
            int n_changed=0;
            for(int id:ids) if(took[id]) {
                const Usage u0=m.usage(id,trees[id]);m.add(u0,-1);
                if(initialUnit(id)>=0) {
                    // Both sides may have proposed against the old peer.
                    // Recheck in publication order against one current ledger
                    // and current peer, including local units' full objective.
                    const auto base=evaluate(m,id,trees[id]),candidate=evaluate(m,id,picked[id]);
                    if(!candidate.valid || (base.valid && !(repairCost(candidate)<repairCost(base)-1e-8)) ||
                       !guardOk(id,candidate) || !hfShareOk(m,id,trees[id],picked[id])) {
                        m.add(u0,1);continue;
                    }
                }
                trees[id]=std::move(picked[id]);
                m.add(m.usage(id,trees[id]),1);inc(accepted);inc(changed);++n_changed;
            }
            printf("    [l-snapshot] nets=%zu changed_vs_load=%d sec=%.3f\n",ids.size(),n_changed,elapsed_time()-t0);fflush(stdout);
        }
        else if(!groupedSpeculative() || lStep()!=0 || repairGuard() || grouped_turn_time || omp_get_max_threads()<2) forNets(m,trees,pass,pattern_net);
        else {
            // R2.1s: the same decisions as pattern_net, taken on threads
            // through the demand view, committed in net order.
            struct Spec {
                bool skip=false,accepted=false,has_offer=false;
                Usage use;std::vector<Ref> reads;Tree next;std::tuple<double,int,Tree> offer;
                std::vector<std::uint64_t> logical_read;
            };
            auto speculate=[&](int id,Spec& sp) {
                const Tree& old=trees[id];
                DemandView view;view.reads=&sp.reads;demand_view=&view;
                sp.logical_read=initialLogicalReadSignature(id);
                if(initialTimingLocked(id) || (pass==0 && p1_cluster_selected.count(id))) {sp.skip=true;demand_view=nullptr;return;}
                if(pass>0 && !overflowContributor(m,old)) {sp.skip=true;demand_view=nullptr;return;}
                sp.use=m.usage(id,old);view.minus=&sp.use;
                const auto base=evaluate(m,id,old);Tree next,lifted;
                const bool planar_ok=pattern(m,id,old,pass,base,next,&lifted);
                double best=base.valid?base.cost:std::numeric_limits<double>::infinity();
                if(planar_ok) {
                    const auto candidate=evaluate(m,id,next);
                    if(candidate.valid && candidate.cost<best-1e-8) {best=candidate.cost;sp.next=std::move(next);sp.accepted=true;}
                }
                if(!lifted.edges.empty()) {
                    const auto candidate=evaluate(m,id,lifted);
                    if(candidate.valid && candidate.cost<best-1e-8) {sp.offer={best-candidate.cost,id,std::move(lifted)};sp.has_offer=true;}
                }
                demand_view=nullptr;
            };
            auto ref_key=[](const Ref& r) {return (static_cast<unsigned long long>(r.kind)<<40)^static_cast<unsigned long long>(static_cast<unsigned int>(r.index));};
            std::vector<int> ids;for(int id=0;id<NET_NUM;++id) if(GROUPED_ROUTE_READY[id]) ids.push_back(id);
            const int B=std::max(8,groupedSpecBatch()*omp_get_max_threads());
            long long spec_ok=0,spec_redo=0;
            std::unordered_set<unsigned long long> dirty;
            for(std::size_t start=0;start<ids.size();start+=B) {
                const int n=(int)std::min<std::size_t>(B,ids.size()-start);
                std::vector<Spec> sp(n);
                #pragma omp parallel for schedule(dynamic,1)
                for(int i=0;i<n;++i) speculate(ids[start+i],sp[i]);
                dirty.clear();
                for(int i=0;i<n;++i) {
                    const int id=ids[start+i];
                    bool valid=true;
                    for(const Ref& r:sp[i].reads) if(dirty.count(ref_key(r))) {valid=false;break;}
                    if(sp[i].logical_read!=initialLogicalReadSignature(id)) valid=false;
                    // Resources this commit may change: the old and the new use.
                    Usage before_use=m.usage(id,trees[id]);
                    std::vector<double> before;before.reserve(before_use.size());
                    for(const auto& [r,v]:before_use) before.push_back(m.resources.demand(r));
                    if(!valid) {++spec_redo;pattern_net(id);}
                    else {
                        ++spec_ok;
                        if(sp[i].skip) continue;
                        auto& old=trees[id];
                        inc(tried);m.add(sp[i].use,-1);
                        if(sp[i].accepted) {old=std::move(sp[i].next);inc(accepted);inc(changed);}
                        if(sp[i].has_offer) offer_of[id].emplace(std::move(sp[i].offer));
                        m.add(m.usage(id,old),1);
                    }
                    std::size_t k=0;
                    for(const auto& [r,v]:before_use) {
                        const double now=m.resources.demand(r),was=before[k++];
                        if(std::memcmp(&now,&was,sizeof(double))!=0) dirty.insert(ref_key(r));
                    }
                    for(const auto& [r,v]:m.usage(id,trees[id]))
                        if(before_use.find(r)==before_use.end()) dirty.insert(ref_key(r));
                }
            }
            printf("    [grouped-spec] pass=%d batch=%d nets=%zu speculative_ok=%lld redone=%lld\n",pass,B,ids.size(),spec_ok,spec_redo);
        }
        if(grouped_turn_time) {grouped_turn_time=nullptr;batchProbeReport(probe_plan,probe_turn);}
        for(auto& o:offer_of) if(o) offers.push_back(std::move(*o));
        // HBT budget by its shadow price (section 2 M1): commit excursions in
        // decreasing J advantage, each re-judged by the complete grouped J
        // against the current ledger (sites taken meanwhile are infeasible).
        std::stable_sort(offers.begin(),offers.end(),[](const auto& a,const auto& b) {return std::get<0>(a)>std::get<0>(b);});
        // MYGR_MLS_DRTILE=1 (default off; notes/struct_mls_drtile.md): an excursion (MLS lift to the away die)
        // that opens TritonRoute DR workers no other net occupies on that die pays tile_fee_um per opened
        // worker.  Worker = 7x7 GCell tile (FlexDR.cpp strategy rows 0-2, offset 0); a net enters every worker
        // its guides touch (FlexDR_init.cpp:264), empty workers are skipped (FlexDR_init.cpp:3214).
        // Per-iteration DR wall T = a*W + b*I (W workers, I net-worker incidences; inv-10261056-03 round 24),
        // so one opened worker costs as much DR time as a/b incidences, and an incidence carries WL_ref/I_ref um
        // of wire: tile_fee_um = (a/b) * WL_ref / I_ref, a/b = 101.6 (measured two-point fit, bp_fe t17phk).
        // Table and counters live in Model::drtile (MlsDrTile), shared with the pattern and maze commits.
        const bool mls_drtile=MlsDrTile::enabled();
        if(mls_drtile && !offers.empty()) m.drtile.rebuild(trees,routing_objective::config().reference_wire_um);
        // Fee of lifting id to `lifted`: workers of the away die that only this candidate would occupy.
        const auto drtile_fee=[&](int id,const Tree& lifted,long long* opened)->double {
            if(!mls_drtile) return 0.0;
            return m.drtile.fee(MlsDrTile::OFFER,MlsDrTile::home(trees[id]),lifted,opened);
        };
        const auto drtile_commit=[&](int id,const Tree& lifted,long long opened) {
            if(!mls_drtile) return;
            m.drtile.commit(MlsDrTile::OFFER,MlsDrTile::home(trees[id]),lifted,opened);
        };
        std::size_t reached=0;
        // HBT budget exchange across passes (todo section 11 F8, approved
        // 10-19): once the free pairs are used, an offer whose pass-time J
        // advantage exceeds the current advantage of the weakest committed
        // excursion replaces it, judged by the complete grouped J of the
        // revoke plus the commit; excursions whose current advantage is not
        // positive are revoked when that lowers J.  Offers are in decreasing
        // and victims in increasing advantage, so the scan stops at the first
        // pair that cannot gain.
        static const bool exchange_enabled=[]{const char* e=std::getenv("MYGR_HBT_EXCHANGE");return !shareOnlyDJ() && e && std::atoi(e)!=0;}();
        std::vector<std::pair<double,int>> victims;bool victims_ready=false;std::size_t vi=0;
        int exchanged=0,exchange_tried=0,revoked=0;
        auto revoke_trial=[&](int vid,bool commit_if_better)->double {
            auto& vt=trees[vid];const auto vuse=m.usage(vid,vt);m.add(vuse,-1);
            const auto a=evaluate(m,vid,vt);const Tree fb=m.planar_fallback[vid];const auto b=evaluate(m,vid,fb);
            const double fee=sharingPairTransitionFee(m,vid,vt,fb);
            const double value=a.valid&&b.valid?b.cost+fee-a.cost:std::numeric_limits<double>::infinity();
            if(commit_if_better && a.valid && b.valid && value<-1e-8 && guardOk(vid,b)) {
                vt=fb;m.planar_fallback.erase(vid);m.excursion_gain.erase(vid);--m.excursion_pairs;++revoked;
                p1_cluster_selected.erase(vid);++m.withdrawn_pairs;
                m.add(m.usage(vid,vt),1);
            } else m.add(vuse,1);
            return value;
        };
        // MYGR_HBT_SOFT_EXCESS: past the free pairs an offer is committed when
        // its advantage pays the excess price of its two HBTs.
        const double pair_excess_um=2.0*routing_objective::config().hbt_excess_um;
        const bool soft_excess=routing_objective::hbtSoftExcess();
        int soft_committed=0;
        auto soft_commit=[&](int id,Tree& lifted) {
            auto& old=trees[id];
            const auto use=m.usage(id,old);m.add(use,-1);
            const auto base=evaluate(m,id,old),candidate=evaluate(m,id,lifted);
            long long opened=0;const double tile_fee=drtile_fee(id,lifted,&opened);
            if(candidate.valid && (!base.valid || candidate.cost+pair_excess_um+tile_fee<base.cost-1e-8) && guardOk(id,candidate)) {
                drtile_commit(id,lifted,opened);
                m.planar_fallback[id]=old;++m.excursion_pairs;++borrowed;++soft_committed;
                m.excursion_gain[id]=base.valid?base.cost-candidate.cost-pair_excess_um:std::numeric_limits<double>::infinity();
                old=std::move(lifted);++accepted;++changed;
            }
            m.add(m.usage(id,old),1);
        };
        // E4 per-pass quota (MYGR_SHARE_QUOTA; greedy = none of this runs).
        //  prop: cap_t = ceil(R_t / (n_after + 1)), R_t = remaining pairs,
        //        n_after = offer-producing passes after t (shareForPass, <4).
        //        This is b_t = ceil(R_t*OF_t/(OF_t+OF_rest)) with OF_rest =
        //        n_after*OF_t, i.e. OF_t cancels: an equal share per remaining
        //        pass; the last offer-producing pass gets all of R_t.
        //  dual: lambda_t = gain of the R_t-th best offer if there are more
        //        than R_t offers, else 0; commit only gain > max lambda of the
        //        earlier passes (offers are sorted by decreasing gain).
        int quota_cap=std::numeric_limits<int>::max(),quota_committed=0;
        const int quota_remaining=std::max(0,excursion_budget_pairs-m.excursion_pairs);
        double quota_lambda=0.0;
        if(shareQuota()==1) {
            int n_after=0;for(int u=pass+1;u<4;++u) if(shareForPass(u)) ++n_after;
            quota_cap=(quota_remaining+n_after)/(n_after+1);  // ceil(R/(n+1))
        } else if(shareQuota()==2) {
            if(quota_remaining>0 && (int)offers.size()>quota_remaining) quota_lambda=std::get<0>(offers[quota_remaining-1]);
        }
        for(auto& [gain,id,lifted]:offers) {
            if(patternDJ() || routing_flow::timing3d()) {  // M5: dJ<0 only; HBT scarcity = excess price of the pair past the free pairs
                const double fee=routing_flow::timing3d()?sharingPairExcessFee(m,id,&lifted):
                    (m.excursion_pairs>=excursion_budget_pairs?pair_excess_um:0.0);
                if(!routing_flow::timing3d() && !(gain>fee)) break;  // mainline rechecks current peers/resources
                ++reached;
                auto& old=trees[id];
                const auto use=m.usage(id,old);m.add(use,-1);
                const auto base=evaluate(m,id,old,false),candidate=evaluate(m,id,lifted,false);
                if(probeDjAvail() && base.valid && candidate.valid) djAvailNote(0,candidate.pt_time_um!=base.pt_time_um);  // C2
                long long opened=0;const double tile_fee=drtile_fee(id,lifted,&opened);
                if(candidate.valid && (!base.valid || candidate.cost+fee+tile_fee<base.cost-1e-8) && guardOk(id,candidate)) {
                    drtile_commit(id,lifted,opened);
                    m.planar_fallback[id]=old;++m.excursion_pairs;++borrowed;
                    m.excursion_gain[id]=base.valid?base.cost-candidate.cost-fee:std::numeric_limits<double>::infinity();
                    old=std::move(lifted);++accepted;++changed;
                }
                m.add(m.usage(id,old),1);
                continue;
            }
            if(shareQuota()==1 && quota_committed>=quota_cap) break;
            if(shareQuota()==2 && !(gain>quota_lambda_prev)) break;
            if(m.excursion_pairs>=excursion_budget_pairs && soft_excess && !(exchange_enabled && pass>0)) {
                if(!(gain>pair_excess_um)) break;
                soft_commit(id,lifted);
                continue;
            }
            if(m.excursion_pairs>=excursion_budget_pairs) {
                if(!exchange_enabled || pass==0) break;
                if(!victims_ready) {
                    victims_ready=true;
                    std::vector<int> ids;
                    for(const auto& [vid,fb]:m.planar_fallback) if(hasPortal(trees[vid])) ids.push_back(vid);
                    for(int vid:ids) victims.push_back({revoke_trial(vid,false),vid});
                    std::stable_sort(victims.begin(),victims.end());
                    while(vi<victims.size() && victims[vi].first<=0.0) {revoke_trial(victims[vi].second,true);++vi;}
                }
                if(m.excursion_pairs>=excursion_budget_pairs) {
                    if(vi>=victims.size() || !(gain>victims[vi].first)) {
                        if(soft_excess && gain>pair_excess_um) {soft_commit(id,lifted);continue;}
                        break;
                    }
                    const int vid=victims[vi++].second;
                    if(!m.planar_fallback.count(vid) || !hasPortal(trees[vid])) continue;
                    ++exchange_tried;
                    auto& vt=trees[vid];const auto vuse=m.usage(vid,vt);m.add(vuse,-1);
                    const auto a=evaluate(m,vid,vt);const Tree fb=m.planar_fallback[vid];const auto b=evaluate(m,vid,fb);
                    if(!a.valid || !b.valid) {m.add(vuse,1);continue;}
                    const auto fbuse=m.usage(vid,fb);m.add(fbuse,1);
                    auto& old=trees[id];const auto ouse=m.usage(id,old);m.add(ouse,-1);
                    const auto c=evaluate(m,id,old),d=evaluate(m,id,lifted);
                    const double delta=d.valid?(b.cost-a.cost)+(c.valid?d.cost-c.cost:-std::numeric_limits<double>::infinity())
                                              :std::numeric_limits<double>::infinity();
                    if(delta<-1e-8 && guardOk(vid,b) && guardOk(id,d)) {
                        vt=fb;m.planar_fallback.erase(vid);m.excursion_gain.erase(vid);
                        m.planar_fallback[id]=old;++borrowed;++exchanged;
                        m.excursion_gain[id]=c.valid?c.cost-d.cost:std::numeric_limits<double>::infinity();
                        old=std::move(lifted);++accepted;++changed;
                        m.add(m.usage(id,old),1);
                    } else {
                        m.add(ouse,1);m.add(fbuse,-1);m.add(vuse,1);
                        // The exchange did not pay; past the free pairs the
                        // offer may still buy its own pair at the excess price.
                        if(soft_excess && gain>pair_excess_um) soft_commit(id,lifted);
                    }
                    continue;
                }
            }
            ++reached;
            auto& old=trees[id];
            const auto use=m.usage(id,old);m.add(use,-1);
            const auto base=evaluate(m,id,old),candidate=evaluate(m,id,lifted);
            long long opened=0;const double tile_fee=drtile_fee(id,lifted,&opened);
            if(candidate.valid && (!base.valid || repairCost(candidate)+tile_fee<repairCost(base)-1e-8) && guardOk(id,candidate)) {
                drtile_commit(id,lifted,opened);
                m.planar_fallback[id]=old;++m.excursion_pairs;++borrowed;++quota_committed;
                m.excursion_gain[id]=base.valid?base.cost-candidate.cost:std::numeric_limits<double>::infinity();
                old=std::move(lifted);++accepted;++changed;
            }
            m.add(m.usage(id,old),1);
        }
        if(mls_drtile) m.drtile.print("pass",pass);  // before [grouped-pattern] pass= (watchdog marker)
        if(quotaSet()) {
            printf("    [grouped-quota] pass=%d policy=%s cap=%d lambda=%.6f committed=%d remaining=%d\n",pass,
                   shareQuota()==1?"prop":shareQuota()==2?"dual":"greedy",
                   shareQuota()==1?quota_cap:quota_remaining,quota_lambda,quota_committed,
                   std::max(0,excursion_budget_pairs-m.excursion_pairs));
            fflush(stdout);
        }
        if(shareQuota()==2) quota_lambda_prev=std::max(quota_lambda_prev,quota_lambda);
        // Probe C (todo section 11, problem 1): when the HBT budget binds, the
        // offers the budget blocked (pass-time J advantage) against the current
        // J advantage of every committed excursion over its portal-free tree.
        // Report only: the resource ledger is restored bit for bit.
        if(const char* probe=std::getenv("MYGR_PROBE_HBT"); probe && *probe=='1' && reached<offers.size()) {
            std::vector<double> blocked,current;
            for(std::size_t i=reached;i<offers.size();++i) blocked.push_back(std::get<0>(offers[i]));
            const hc::ResourceGraph saved=m.resources;
            // Probe E (problem 1, "metal sharing should move load up"): per
            // pair, the grouped column OF the excursion avoids against the
            // net's planar alternative (both on the ledger without the net),
            // and its top-die length in resource units.
            auto of_added=[&](const Usage& u) {
                double v=0;
                for(const auto& [r,x]:u) {
                    if(r.kind==hc::ResourceKind::Portal) continue;
                    const auto& res=r.kind==hc::ResourceKind::Horizontal?m.resources.horizontal[r.index]:m.resources.vertical[r.index];
                    v+=std::max(0.0,res.demand+x-res.capacity)-std::max(0.0,res.demand-res.capacity);
                }
                return v;
            };
            auto top_len=[&](const Usage& u) {
                double v=0;for(const auto& [r,x]:u) if(r.kind!=hc::ResourceKind::Portal && m.g_die[m.group(r)]==1) v+=x;return v;
            };
            std::vector<double> avoided,top_units,blocked_avoided;
            for(const auto& [id,fallback]:m.planar_fallback) {
                if(!hasPortal(trees[id])) continue;
                const auto use=m.usage(id,trees[id]);m.add(use,-1);
                const auto a=evaluate(m,id,trees[id]),b=evaluate(m,id,fallback);
                avoided.push_back(of_added(m.usage(id,fallback))-of_added(use));top_units.push_back(top_len(use));
                m.add(use,1);
                current.push_back(a.valid&&b.valid?b.cost-a.cost:std::numeric_limits<double>::infinity());
            }
            // Probe G: upper bound per eligible net - the bottom-die column OF
            // its planar tree causes now (resources over capacity, its own use
            // capped by the excess), i.e. what one pair could avoid if it
            // lifted every hot part; summed over the best `budget` nets.
            std::vector<double> hot_bound;
            // Edge-restricted bound: the best single tree edge (one 2-pin
            // connection) of the planar tree, which is what one current lift
            // can reach; and the same two bounds for the committed excursions.
            std::vector<double> edge_bound;double exc_tree_bound=0,exc_edge_bound=0;
            for(int id=0;id<NET_NUM;++id) {
                if(!GROUPED_ROUTE_READY[id]) continue;
                const bool exc=hasPortal(trees[id]);
                if(!exc && (trees[id].home_die!=0 || !graph::contest_single_die_metal_sharing_net_cpu(id) ||
                            !nets[id].selected_hbt_edges.empty())) continue;
                const Tree& planar=exc&&m.planar_fallback.count(id)?m.planar_fallback.at(id):trees[id];
                const auto use=m.usage(id,trees[id]);m.add(use,-1);
                auto hot_of=[&](const auto& u) {
                    double v=0;
                    for(const auto& [r,x]:u) {
                        if(r.kind==hc::ResourceKind::Portal || m.g_die[m.group(r)]!=0) continue;
                        const auto& res=r.kind==hc::ResourceKind::Horizontal?m.resources.horizontal[r.index]:m.resources.vertical[r.index];
                        v+=std::max(0.0,res.demand+x-res.capacity)-std::max(0.0,res.demand-res.capacity);
                    }
                    return v;
                };
                const auto planar_use=m.usage(id,planar);
                const double v=hot_of(planar_use);
                double best_edge=0;
                for(const auto& e:planar.edges) {
                    std::map<Ref,double> eu;
                    for(const auto& st:e.path.steps) {auto f=planar_use.find(st.resource);if(f!=planar_use.end()) eu[st.resource]=f->second;}
                    best_edge=std::max(best_edge,hot_of(eu));
                }
                m.add(use,1);
                if(v>0) {hot_bound.push_back(v);edge_bound.push_back(best_edge);}
                if(exc) {exc_tree_bound+=v;exc_edge_bound+=best_edge;}
            }
            std::sort(hot_bound.rbegin(),hot_bound.rend());
            double hb=0;for(std::size_t i=0;i<hot_bound.size()&&i<(std::size_t)excursion_budget_pairs;++i) hb+=hot_bound[i];
            {
                std::vector<double> eb=edge_bound;std::sort(eb.rbegin(),eb.rend());double ebs=0;
                for(std::size_t i=0;i<eb.size()&&i<(std::size_t)excursion_budget_pairs;++i) ebs+=eb[i];
                printf("    [probe-hbt-bound-edge] pass=%d best_budget_edge_sum=%.1f committed_tree_bound=%.1f committed_edge_bound=%.1f\n",
                       pass,ebs,exc_tree_bound,exc_edge_bound);
            }
            printf("    [probe-hbt-bound] pass=%d eligible_hot_nets=%zu best_budget_sum=%.1f bound_q50_of_best=%.2f budget=%d\n",
                   pass,hot_bound.size(),hb,
                   hot_bound.empty()?0.0:hot_bound[std::min(hot_bound.size(),(std::size_t)excursion_budget_pairs)/2],excursion_budget_pairs);
            for(std::size_t i=reached;i<offers.size();++i) {
                const int id=std::get<1>(offers[i]);const auto use=m.usage(id,trees[id]);m.add(use,-1);
                blocked_avoided.push_back(of_added(use)-of_added(m.usage(id,std::get<2>(offers[i]))));
                m.add(use,1);
            }
            m.resources=saved;
            {
                auto qq=[](std::vector<double> v,double f){if(v.empty())return 0.0;std::sort(v.begin(),v.end());return v[std::min(v.size()-1,(std::size_t)(f*v.size()))];};
                double sa=0,sb=0,st=0;for(double x:avoided) sa+=x;for(double x:blocked_avoided) sb+=x;for(double x:top_units) st+=x;
                std::vector<double> bsorted=blocked_avoided;std::sort(bsorted.rbegin(),bsorted.rend());
                double btop=0;for(std::size_t i=0;i<bsorted.size()&&i<avoided.size();++i) btop+=bsorted[i];
                printf("    [probe-hbt-of] pass=%d excursions=%zu of_avoided_sum=%.1f q10=%.2f q50=%.2f q90=%.2f zero_or_less=%d "
                       "top_units_sum=%.0f top_q50=%.0f blocked=%zu blocked_of_sum=%.1f blocked_q50=%.2f blocked_q90=%.2f "
                       "best_blocked_same_count_sum=%.1f group_of_now=%.1f\n",
                       pass,avoided.size(),sa,qq(avoided,0.1),qq(avoided,0.5),qq(avoided,0.9),
                       (int)std::count_if(avoided.begin(),avoided.end(),[](double x){return x<=1e-9;}),
                       st,qq(top_units,0.5),blocked_avoided.size(),sb,qq(blocked_avoided,0.5),qq(blocked_avoided,0.9),btop,
                       m.resources.totalOverflow());
            }
            auto q=[](std::vector<double> v,double f){if(v.empty())return 0.0;std::sort(v.begin(),v.end());return v[std::min(v.size()-1,(std::size_t)(f*v.size()))];};
            double bsum=0;for(double g:blocked) bsum+=g;
            int exceed=0;const double cmin=q(current,0.0);
            for(double g:blocked) exceed+=g>cmin;
            printf("    [probe-hbt] pass=%d blocked_offers=%zu blocked_gain_sum=%.3f blocked_q50=%.3f blocked_q90=%.3f blocked_max=%.3f "
                   "excursions=%zu current_min=%.3f current_q10=%.3f current_q50=%.3f current_le0=%d blocked_above_current_min=%d\n",
                   pass,blocked.size(),bsum,q(blocked,0.5),q(blocked,0.9),q(blocked,0.999999),current.size(),cmin,q(current,0.1),q(current,0.5),
                   (int)std::count_if(current.begin(),current.end(),[](double g){return g<=0.0;}),exceed);
            fflush(stdout);
        }
        if(soft_excess)
            printf("    [grouped-soft-excess] pass=%d committed_over_free=%d pair_excess_um=%.3f pairs=%d/%d\n",
                   pass,soft_committed,pair_excess_um,m.excursion_pairs,excursion_budget_pairs);
        if(exchange_enabled && victims_ready)
            printf("    [grouped-exchange] pass=%d victims=%zu revoked=%d exchange_tried=%d exchanged=%d pairs=%d/%d\n",
                   pass,victims.size(),revoked,exchange_tried,exchanged,m.excursion_pairs,excursion_budget_pairs);
        if(timingScopeOn()) {
            static std::atomic<bool> scope_printed{false};
            if(!scope_printed.exchange(true)) {
                if(tree3d_gate_host().empty()) throw std::runtime_error("MYGR_TIMING_PRICE_SCOPE=topn needs the MYGR_TREE3D_TOPN gate");
                int scaled=0;for(int i=0;i<(int)nets.size();++i) if(timingScoped(i)) ++scaled;
                printf("    [timing-price-scope] nets_scaled=%d k=%.4g\n",scaled,timingScopeK());
            }
        }
        tree_midnet_report_before_pattern();
        printf("[%5.1f] [grouped-pattern] pass=%d tried=%d accepted=%d borrowed=%d pairs=%d/%d of_before=%.6f of_after=%.6f\n",
            elapsed_time(),pass,tried,accepted,borrowed,m.excursion_pairs,excursion_budget_pairs,before,
            m.resources.totalOverflow());fflush(stdout);
        {   // PT probe: no physical routes / timer state yet -> tns,wns NA; group overflow only
            char st[32];snprintf(st,sizeof st,"grouped_pattern_%d",pass);
            timing::timingOwner().probeTraj(st,nullptr,std::nan(""),m.resources.totalOverflow(),std::nan(""));
            probe_grouped_loss(st);
        }
        probe_heavy("pattern",pass);
        if(routing_flow::timing3d()) reportSparseSharingStage("pattern",pass,pattern_sparse_before);
        if(pass==0 && after_first_pass) {after_first_pass(m,trees);m.syncPortals();}
        if(pass==0) timing::timingOwner().critRefresh("grouped_p0");  // serial point, outside forNets
        if(pass==0) {   // MYGR_CRIT_REFRESH=p0 (default off): STA on the pass-0 route, before pass 1+ density/posla/detour orders read tc
            const char* cr=std::getenv("MYGR_CRIT_REFRESH");
            if(cr && (std::string(",")+cr+",").find(",p0,")!=std::string::npos) {
                const auto p0_pairs=groupedRoutePairs(m,trees);
                timing::timingOwner().critRefresh("p0",&p0_pairs);
            }
        }
        if(pass==0) warnStaSwitches();
        if(pass==0 && timing::TimingOwner::staAfterLEnabled()) {   // MYGR_STA_AFTER_L=1 (default off): round 1, STA on the routed L/Z geometry
            const auto l_pairs=groupedRoutePairs(m,trees);
            const int reweighted=timing::timingOwner().staAfterL(1,l_pairs);
            retryInitialAfterElectricalRefresh(m,trees,reweighted,"after_pattern");
        }
        if(pass==0) crit_real_len::setCrit("after_pattern");  // MYGR_CRIT_REAL_LEN=1: critical set for the maze searches (off: returns)
        if(pass==0 && timingRejudge()) {
            pass0_tree=trees;pass0_loss.assign(NET_NUM,std::numeric_limits<double>::infinity());
            forNets(m,trees,0,[&](int id) {if(!GROUPED_ROUTE_READY[id]) return;
                const auto use=m.usage(id,trees[id]);m.add(use,-1);
                pass0_loss[id]=evaluate(m,id,trees[id]).loss_ps;m.add(use,1);
            });
        }
        if(routing_flow::timing3d() || (pass>0 && accepted==0)) break;
    }
    if(routing_flow::timing3d()) {
        grouped_phase=1;
        if(repairGuard()) buildGroupedGuardReferences(m,trees);
    }
    if(quotaSet()) {
        // Current gain of every committed pair (fallback J minus excursion J),
        // read through the demand view so the ledger is not touched.
        double sum=0;int pairs=0;
        for(const auto& [vid,fb]:m.planar_fallback) if(hasPortal(trees[vid])) {
            const Usage u=m.usage(vid,trees[vid]);DemandView view;view.minus=&u;demand_view=&view;
            const auto a=evaluate(m,vid,trees[vid]),b=evaluate(m,vid,fb);
            demand_view=nullptr;
            ++pairs;if(a.valid && b.valid) sum+=b.cost-a.cost;
        }
        printf("    [grouped-quota] final pairs=%d sum_gain_committed=%.6f policy=%s\n",pairs,sum,
               shareQuota()==1?"prop":shareQuota()==2?"dual":"greedy");fflush(stdout);
    }
    int maze_tried=0,maze_accepted=0,maze_rounds=0;
    if(probeSubset() && subsetDie()) subsetProbeTab().assign(trees.size(),SubsetProbe());
    recordGroupedStage("pattern",trees);
    auditGroupedStage(resource_audit,"pattern",m,trees);
    const double maze_begin=elapsed_time();
    // Plan C (todo section 12, user notes "以 group 单位做 maze routing ... 再在
    // group 上做 layer assignment"; CUGR 2.0 section 5.2): MYGR_PLAN_C=1 repeats
    // the group sparse maze over the overflow contributors, rotating the
    // sparse-grid offset each round (CUGR 2.0 x <- (x+1) mod X), until a round
    // no longer lowers the grouped column OF.  Without the switch: one round.
    // S6 (todo section 13, approved 10-19): the rounds stop by ShareRoute3D's
    // rule (section III-E): at most six rounds, earlier when the overflow is
    // zero, a round accepts no replacement, or two consecutive rounds fail to
    // lower it.
    const bool plan_c=routing_flow::timing3d() || []{const char* e=std::getenv("MYGR_PLAN_C");return e && std::atoi(e)!=0;}();
    int rounds_without_gain=0,maze_borrowed=0;
    // MYGR_PROBE_HBT_CLUSTER (report only): Portal steps of the trees = HBT sites in use (site = lower point of the portal).
    auto probe_hbt_cluster=[&](const char* stage) {
        if(!probeHbtCluster()) return;
        std::unordered_map<long long,std::vector<int>> cell;  // GCell -> nets with an HBT there (one entry per net and site)
        std::vector<std::tuple<int,int,int>> hb;
        for(int id=0;id<NET_NUM;++id) {
            if(!GROUPED_ROUTE_READY[id]) continue;
            std::set<int> seen;
            for(const auto& e:trees[id].edges) for(const auto& st:e.path.steps)
                if(st.resource.kind==hc::ResourceKind::Portal && st.resource.index>=0 && st.resource.index<(int)m.resources.portals.size() && seen.insert(st.resource.index).second) {
                    const auto& pt=m.resources.portals[st.resource.index].lower.point;
                    hb.push_back({pt.x,pt.y,id});cell[(long long)pt.x*(Y+2)+pt.y].push_back(id);
                }
        }
        long long d0=0,d1=0;int with_nb=0,ge2=0;
        for(const auto& [c,v]:cell) if(v.size()>=2) ++ge2;
        for(const auto& [x,y,id] : hb) {
            bool nb=false;
            for(int dx=-1;dx<=1;++dx) for(int dy=-1;dy<=1;++dy) {
                const auto it=cell.find((long long)(x+dx)*(Y+2)+(y+dy));if(it==cell.end()) continue;
                for(int o:it->second) if(o!=id) {nb=true;++d1;if(dx==0 && dy==0) ++d0;}
            }
            if(nb) ++with_nb;
        }
        // d0/d1 count ordered pairs once per direction: halve (d1 is cumulative, includes d0)
        printf("    [probe-hbt-cluster] stage=%s hbts=%zu pairs_d0=%lld pairs_d1=%lld frac_hbt_with_neighbor_d1=%.4f gcells_ge2=%d\n",
               stage,hb.size(),d0/2,d1/2,hb.empty()?0.0:(double)with_nb/hb.size(),ge2);fflush(stdout);
    };
    // MYGR_PROBE_DETOUR (report only): PL = path length (um, GCell-center metric of Model::length) along the tree from the driver, HBT
    // steps count 0; PLmht = Manhattan driver-sink distance; sinks with PLmht<=0 or not on the tree are skipped (counted as skipped).
    auto probe_detour=[&](const char* stage) {
        if(!probeDetour()) return;
        const auto& cfgp=td::palaTiming();
        struct Sk {double w,ratio;};std::vector<Sk> all;long long skipped=0;
        for(int id=0;id<NET_NUM;++id) {
            if(!GROUPED_ROUTE_READY[id]) continue;
            const int o=nets[id].original_net_id;
            if(o<0 || o>=(int)cfgp.nets.size() || !cfgp.nets[o].active || trees[id].edges.empty()) continue;
            const auto& wn=cfgp.nets[o];
            std::map<Vertex,std::vector<std::pair<Vertex,double>>> adj;
            for(const auto& e:trees[id].edges) for(const auto& st:e.path.steps) {
                const double len=st.resource.kind==hc::ResourceKind::Portal?0.0:m.length(st.from,st.to);
                adj[st.from].push_back({st.to,len});adj[st.to].push_back({st.from,len});
            }
            const Vertex drv{wn.driver[0],{wn.driver[1],wn.driver[2]}};
            if(!adj.count(drv)) {skipped+=(long long)wn.sinks.size();continue;}
            std::map<Vertex,double> dist;dist[drv]=0;std::vector<Vertex> q{drv};
            for(size_t h=0;h<q.size();++h) for(const auto& [nx,len]:adj[q[h]]) if(!dist.count(nx)) {dist[nx]=dist[q[h]]+len;q.push_back(nx);}
            for(size_t i=0;i<wn.sinks.size();++i) {
                Vertex sv{wn.sinks[i][0],{wn.sinks[i][1],wn.sinks[i][2]}};
                auto it=dist.find(sv);
                if(it==dist.end() && i+1<wn.alternates.size()) for(const auto& a:wn.alternates[i+1]) {
                    Vertex av{a[0],{a[1],a[2]}};it=dist.find(av);if(it!=dist.end()) {sv=av;break;}}
                const double mht=m.length(drv,sv);
                if(it==dist.end() || mht<=1e-9) {++skipped;continue;}
                all.push_back({i<wn.sink_weight.size()?wn.sink_weight[i]:0.0,it->second/mht});
            }
        }
        std::sort(all.begin(),all.end(),[](const Sk& a,const Sk& b){return a.w>b.w;});
        const size_t top=all.empty()?0:std::max<size_t>(1,all.size()/20);
        auto frac=[&](size_t n,double th){if(!n) return 0.0;size_t k=0;for(size_t i=0;i<n;++i) if(all[i].ratio>th) ++k;return (double)k/n;};
        printf("    [probe-detour] stage=%s sinks=%zu top5pct=%zu skipped=%lld frac_gt_1.1=%.4f/%.4f frac_gt_1.25=%.4f/%.4f frac_gt_1.5=%.4f/%.4f (all/top5pct)\n",
               stage,all.size(),top,skipped,frac(all.size(),1.1),frac(top,1.1),frac(all.size(),1.25),frac(top,1.25),frac(all.size(),1.5),frac(top,1.5));fflush(stdout);
    };
    probe_hbt_cluster("grouped_pattern");
    std::vector<int> dens_vc((densTd0()>0 || densReroute())?NET_NUM:0,0);  // CoreFlow visit counter vc(w), per net
    // MYGR_DENS_REROUTE: once the ordinary rounds stop, the density phase runs TD=0.70+0.02*k, k=0..15 (CoreFlow 3.3.2).
    // The mainline smooths dense connections once with finite L/Z/three-bend
    // candidates, then searches only remaining true overflow with sparse Maze.
    // Legacy experiments retain their original density threshold progression.
    bool dens_phase=routing_flow::timing3d() && densReroute();int dens_k=0;
    LocalSparseStats local_sparse_stats,local_density_stats;
    LocalElectricalCaches density_electrical(m);
    CritPathLenRun crit_path_len_run;
    std::vector<double> dens_criticality(NET_NUM,0.0);
    if(routing_flow::timing3d()) {
        const auto& weights=td::palaTiming().nets;
        for(int id=0;id<NET_NUM;++id) {const int original=nets[id].original_net_id;
            if(original>=0 && original<(int)weights.size())
                for(double w:weights[original].sink_weight) dens_criticality[id]+=w;
        }
    }
    // MYGR_DENS_PAR (c): membership lists per resource, ascending net id (= the order a rebuild produces), kept across steps.
    std::vector<std::vector<int>> dens_pon_h,dens_pon_v;std::vector<std::vector<std::pair<char,int>>> dens_res_of;
    std::vector<int> dens_prev_order;bool dens_pon_built=false;
    std::vector<double> dens_memo((densMemo() && densReroute())?NET_NUM:0,std::numeric_limits<double>::quiet_NaN());  // P2a stamp of the last rejection
    int dens_skipped=0;
    if(densReroute()) {
        printf("    [grouped-repair-objective] acceptance=%s sink_ceiling=%d\n",
               routing_flow::timing3d()?"complete_J":"legacy_repair",int(repairGuard()));
        fflush(stdout);
    }
    for(int round=0;;++round) {
    const auto round_sparse_before=sparseSharingSnapshot();
    const double of_round_before=m.resources.totalOverflow();
    int round_accepted=0,round_borrowed=0;std::vector<int> round_changed;
    if(mazeDetourEps()>0) detourRound(m,trees,round);  // C2: dual step of the per-sink detour multipliers
    // Density-driven victims (CoreFlow 3.3.3): TD_r ramps linearly td0 -> 1 over the configured rounds (6 with
    // MYGR_PLAN_C, else 1 round = td0); violated edges (demand > TD_r*cap) densest first; per edge the nets with the
    // fewest visits then the lowest criticality t_c, at most k=5; acceptance stays the maze's own (repairCost + guardOk).
    const bool dens_on=densTd0()>0 || dens_phase;
    std::vector<char> dens_victim;std::vector<int> dens_order;double dens_td=1.0;int dens_viol=0;
    std::vector<std::pair<Ref,std::vector<int>>> dens_edges;double dens_build_sec=0.0,dens_step_t0=0.0;size_t dens_called=0;
    if(dens_on) {
        const int R=plan_c?6:1;
        if(routing_flow::timing3d()) dens_td=round==0?(densTd0()>0.0?densTd0():0.70):1.0;
        else if(dens_phase) dens_td=std::min(1.0,0.70+0.02*dens_k);
        else dens_td=R>1?densTd0()+(1.0-densTd0())*std::min(round,R-1)/(R-1):densTd0();
        std::vector<double> w(NET_NUM,0.0);double wmax=0;const auto& cfgd=td::palaTiming();
        for(int id=0;id<NET_NUM;++id) {const int o=nets[id].original_net_id;
            if(o>=0 && o<(int)cfgd.nets.size()) for(double x:cfgd.nets[o].sink_weight) w[id]+=x;
            wmax=std::max(wmax,w[id]);}
        const double dens_t0=elapsed_time();
        std::vector<std::vector<int>> on_h_local,on_v_local;
        const bool persist=densPar() && dens_phase;
        if(persist && dens_pon_built) {
            // only the previous step's victims can have changed their trees (maze_net skips every other net; no share offers in the phase)
            for(int id:dens_prev_order) {
                for(const auto& [k,i]:dens_res_of[id]) {auto& l=k==0?dens_pon_h[i]:dens_pon_v[i];
                    auto it=std::lower_bound(l.begin(),l.end(),id);if(it!=l.end() && *it==id) l.erase(it);}
                dens_res_of[id].clear();
                if(!GROUPED_ROUTE_READY[id] || (hasPortal(trees[id]) && !portalRepair())) continue;
                for(const auto& [r,v]:m.usage(id,trees[id])) {
                    if(r.kind==hc::ResourceKind::Horizontal && r.index>=0 && r.index<(int)dens_pon_h.size()) {auto& l=dens_pon_h[r.index];l.insert(std::lower_bound(l.begin(),l.end(),id),id);dens_res_of[id].push_back({0,r.index});}
                    else if(r.kind==hc::ResourceKind::Vertical && r.index>=0 && r.index<(int)dens_pon_v.size()) {auto& l=dens_pon_v[r.index];l.insert(std::lower_bound(l.begin(),l.end(),id),id);dens_res_of[id].push_back({1,r.index});}
                }
            }
        } else {
            auto& oh=persist?dens_pon_h:on_h_local;auto& ov=persist?dens_pon_v:on_v_local;
            oh.assign(m.resources.horizontal.size(),{});ov.assign(m.resources.vertical.size(),{});
            if(persist) dens_res_of.assign(NET_NUM,{});
            for(int id=0;id<NET_NUM;++id) {
                if(!GROUPED_ROUTE_READY[id] || (hasPortal(trees[id]) && !portalRepair())) continue;
                for(const auto& [r,v]:m.usage(id,trees[id])) {
                    if(r.kind==hc::ResourceKind::Horizontal && r.index>=0 && r.index<(int)oh.size()) {oh[r.index].push_back(id);if(persist) dens_res_of[id].push_back({0,r.index});}
                    else if(r.kind==hc::ResourceKind::Vertical && r.index>=0 && r.index<(int)ov.size()) {ov[r.index].push_back(id);if(persist) dens_res_of[id].push_back({1,r.index});}
                }
            }
            if(persist) dens_pon_built=true;
        }
        const auto& on_h=persist?dens_pon_h:on_h_local;const auto& on_v=persist?dens_pon_v:on_v_local;
        std::vector<std::pair<double,Ref>> viol;
        for(int kind=0;kind<2;++kind) {
            const int n=kind==0?(int)on_h.size():(int)on_v.size();
            for(int i=0;i<n;++i) {
                Ref r;r.kind=kind==0?hc::ResourceKind::Horizontal:hc::ResourceKind::Vertical;r.index=i;
                const double cap=m.resources.capacity(r);
                if(cap>1e-9 && m.resources.demand(r)>dens_td*cap+1e-9) viol.push_back({-m.resources.demand(r)/cap,r});
            }
        }
        std::stable_sort(viol.begin(),viol.end(),[](const auto& x,const auto& y) {return x.first<y.first;});
        dens_viol=(int)viol.size();dens_victim.assign(NET_NUM,0);
        for(const auto& [d,r] : viol) {
            std::vector<int> ids=r.kind==hc::ResourceKind::Horizontal?on_h[r.index]:on_v[r.index];  // copy: the sort is per step
            if(!routing_flow::timing3d()) for(int id:ids) ++dens_vc[id];
            std::stable_sort(ids.begin(),ids.end(),[&](int a,int b) {
                if(dens_vc[a]!=dens_vc[b]) return dens_vc[a]<dens_vc[b];
                const double ta=wmax>0?w[a]/wmax:0.0,tb=wmax>0?w[b]/wmax:0.0;return ta<tb;});
            for(size_t i=0;i<ids.size() && i<5;++i) if(!dens_victim[ids[i]]) {dens_victim[ids[i]]=1;dens_order.push_back(ids[i]);}
            if(routing_flow::timing3d()) dens_edges.push_back({r,std::move(ids)});
            else if(densEarlyStop()) dens_edges.push_back({r,std::vector<int>(ids.begin(),ids.begin()+std::min<size_t>(5,ids.size()))});
        }
        dens_build_sec=elapsed_time()-dens_t0;
    }
    // S2 offers of this round: (J advantage, net, excursion tree).
    std::vector<std::tuple<double,int,Tree>> maze_offers;
    // S2 worklist (ShareRoute3D eq. 7): of the M_r eligible nets on overflowed
    // resources, only the first ceil(gamma_r M_r) by score are searched,
    // gamma_r = max(0.10, 0.35 * 0.70^r) (the paper's fixed defaults; its
    // RF-disabled variant keeps the same fractions).  Score: the route
    // overflow of the net on bottom-die resources, one of the paper's RF
    // features (we have no RF model); ties by net id.
    std::vector<char> share_allowed;
    if(mazeShare() && !routing_flow::timing3d()) {
        std::vector<std::pair<double,int>> work;
        for(int id=0;id<NET_NUM;++id) {
            const auto& t=trees[id];
            if(t.home_die!=0 && !mazeBothHome() && GROUPED_ROUTE_READY[id]) {
                hg_work_skip.fetch_add(1,std::memory_order_relaxed);
                if(!hasPortal(t) && graph::contest_single_die_metal_sharing_net_cpu(id) && nets[id].selected_hbt_edges.empty() &&
                   (shareOnlyDJ() || hc::treeHasOverflowContributor(m.resources,t))) hg_work_skip_elig.fetch_add(1,std::memory_order_relaxed);
            }
            if(!GROUPED_ROUTE_READY[id] || hasPortal(t) || (t.home_die!=0 && !mazeBothHome()) ||
               !graph::contest_single_die_metal_sharing_net_cpu(id) || !nets[id].selected_hbt_edges.empty() ||
               (!shareOnlyDJ() && !(routing_flow::timing3d() && dens_on?
                   dens_victim[id]:hc::treeHasOverflowContributor(m.resources,t)))) continue;
            double over=0;
            for(const auto& [r,v]:m.usage(id,t)) if(r.kind!=hc::ResourceKind::Portal && m.g_die[m.group(r)]==t.home_die)
                over+=std::max(0.0,m.resources.demand(r)-
                    (routing_flow::timing3d() && dens_on?dens_td:1.0)*m.resources.capacity(r));
            work.push_back({-over,id});
        }
        std::sort(work.begin(),work.end());
        const double gamma=(shareOnlyDJ() || routing_flow::timing3d())?1.0:std::max(0.10,0.35*std::pow(0.70,round));
        const std::size_t take=(std::size_t)std::ceil(gamma*work.size());
        share_allowed.assign(NET_NUM,0);
        for(std::size_t i=0;i<work.size() && i<take;++i) share_allowed[work[i].second]=1;
    }
    std::vector<std::optional<std::tuple<double,int,Tree>>> maze_offer_of(NET_NUM);
    BatchProbePlan probe_plan;std::vector<double> probe_turn;
    if(groupedBatchProbe()) {probe_plan=batchProbePlan(m,trees,"maze",round,true);probe_turn.assign(NET_NUM,0.0);grouped_turn_time=&probe_turn;}
    // V-S3: re-route a net that carries portals, portals fixed.  Planar steps of
    // each die form components (union-find over step vertices); the terminals of a
    // component are its required pins plus the vertices of portal steps it touches.
    // Each component with >=2 terminals is re-routed die-locally between exactly
    // those terminals (connectivity of the whole tree is therefore preserved);
    // portal steps are copied unchanged, so HBT sites/demand stay identical.
    auto portal_reroute=[&](const Tree& old,const Evaluation& base,int id,const hc::DieLocalSparseMaze& maze,
                            std::vector<hc::DieLocalSparseMaze::UnitSegment>& out,hc::DieLocalSparseMaze::Stats& stats,
                            int override_q=-1,double* cost_out=nullptr)->bool {
        using Seg=hc::DieLocalSparseMaze::UnitSegment;
        out.clear();stats={};
        std::map<Vertex,Vertex> parent;
        std::function<Vertex(Vertex)> find=[&](Vertex v)->Vertex {
            auto it=parent.find(v);if(it==parent.end()) {parent[v]=v;return v;}
            if(it->second==v) return v;
            const Vertex r=find(it->second);parent[v]=r;return r;};
        std::vector<Seg> planar;std::vector<Vertex> portal_ends;
        std::vector<std::pair<Vertex,Vertex>> moved;  // (old end, candidate end)
        for(const auto& e:old.edges) for(const auto& s:e.path.steps) {
            if(s.resource.kind==hc::ResourceKind::Portal) {
                if(override_q>=0) {  // PORTAL_MOVE: same hop, candidate site; ends resolved after the components are known
                    const auto& pq=m.resources.portals[override_q];
                    const bool lower_first=s.from.die<s.to.die;
                    const Vertex nf=lower_first?pq.lower:pq.upper,nt=lower_first?pq.upper:pq.lower;
                    out.push_back({nf,nt,Ref{hc::ResourceKind::Portal,override_q}});
                    moved.push_back({s.from,nf});moved.push_back({s.to,nt});
                    continue;
                }
                out.push_back({s.from,s.to,s.resource});portal_ends.push_back(s.from);portal_ends.push_back(s.to);}
            else {planar.push_back({s.from,s.to,s.resource});const Vertex a=find(s.from),b=find(s.to);if(!(a==b)) parent[a]=b;}
        }
        std::map<Vertex,std::vector<Vertex>> terms;
        auto add_term=[&](const Vertex& v) {if(parent.count(v)) terms[find(v)].push_back(v);};
        for(const auto& n:old.nodes) if(n.required) add_term(n.vertex);
        for(const auto& v:portal_ends) add_term(v);
        for(const auto& mv:moved) {  // the candidate end joins the component of the old end on the same die
            if(!parent.count(mv.first)) return false;
            terms[find(mv.first)].push_back(mv.second);
        }
        for(auto& kv:terms) {std::sort(kv.second.begin(),kv.second.end());kv.second.erase(std::unique(kv.second.begin(),kv.second.end()),kv.second.end());}
        std::set<Vertex> routed;
        for(const auto& [root,tv]:terms) {
            if(tv.size()<2) continue;
            std::vector<Seg> part;hc::DieLocalSparseMaze::Stats st;
            if(!maze.route(tv.front().die,tv,[&](const Ref& r){return cheapestPrice(m,id,r,base);},part,st)) return false;
            stats.vertices+=st.vertices;stats.arcs+=st.arcs;stats.expanded+=st.expanded;
            out.insert(out.end(),part.begin(),part.end());routed.insert(root);
        }
        for(const auto& sg:planar) if(!routed.count(find(sg.first))) out.push_back(sg);  // components not re-routed keep their steps
        if(cost_out) {  // PORTAL_MOVE ranking: the price the maze minimised, plus c_H of the hop
            double c=0;
            for(const auto& sg:out) {
                if(sg.resource.kind==hc::ResourceKind::Portal) {
                    const Vertex& lo=sg.first.die<sg.second.die?sg.first:sg.second;
                    const Vertex& hi=sg.first.die<sg.second.die?sg.second:sg.first;
                    c+=hbtPriceUm(m,lo,hi);
                    if(hbtSiteTc2()) {   // TC=2: same site price as the Pattern DP / sparse maze, a = the driver when on the home die
                        const int o=nets[id].original_net_id;const auto& wts=td::palaTiming().nets;
                        if(o>=0 && o<(int)wts.size() && wts[o].driver[0]==old.home_die) {
                            const Vertex drv{wts[o].driver[0],{wts[o].driver[1],wts[o].driver[2]}};
                            c+=makeHbtSite2Ctx(m,id,old.home_die,1-old.home_die).charge(m,sg.resource.index,drv);
                        }
                    }
                } else c+=cheapestPrice(m,id,sg.resource,base);
            }
            *cost_out=c;
        }
        return true;
    };
    // PORTAL_MOVE: a tree with exactly one HBT tries the free sites around it (nearest first, at
    // most 8, window = 2 lattice spacings derived from the site count); the current site is the
    // first candidate and wins ties.  The demand ledger moves with the tree: Model::usage carries
    // the Portal Ref, so m.add(use,-1) released the old site and the acceptance path claims the new.
    auto portal_move=[&](const Tree& old,const Evaluation& base,int id,const hc::DieLocalSparseMaze& maze,
                         std::vector<hc::DieLocalSparseMaze::UnitSegment>& out,hc::DieLocalSparseMaze::Stats& stats)->bool {
        int cur=-1,count=0;Vertex lower_end{};
        for(const auto& e:old.edges) for(const auto& s:e.path.steps) if(s.resource.kind==hc::ResourceKind::Portal) {
            ++count;cur=s.resource.index;lower_end=s.from.die<s.to.die?s.from:s.to;}
        if(count!=1 || cur<0 || m.portal_of_site.empty()) return portal_reroute(old,base,id,maze,out,stats);
        const int spacing=std::max(1,(int)std::ceil(std::sqrt((double)X*(double)Y/(double)m.portal_of_site.size())));
        const int rad=2*spacing;
        std::vector<std::pair<int,int>> cand;  // (distance, portal)
        for(int x=std::max(0,lower_end.point.x-rad);x<=std::min(X-1,lower_end.point.x+rad);++x)
            for(int y=std::max(0,lower_end.point.y-rad);y<=std::min(Y-1,lower_end.point.y+rad);++y)
                for(int q:m.resources.incidentPortals({0,{x,y}})) {
                    const auto& pq=m.resources.portals[q];
                    if(q==cur || pq.lower!=Vertex{0,{x,y}}) continue;
                    const Ref r{hc::ResourceKind::Portal,q};
                    if(gdemand(m,r)+1>m.resources.capacity(r)+1e-9) continue;
                    cand.push_back({std::abs(x-lower_end.point.x)+std::abs(y-lower_end.point.y),q});
                }
        std::sort(cand.begin(),cand.end());if(cand.size()>8) cand.resize(8);
        double best=std::numeric_limits<double>::infinity();bool have=false;
        std::vector<hc::DieLocalSparseMaze::UnitSegment> tmp,keep;hc::DieLocalSparseMaze::Stats st,keep_st;
        auto attempt=[&](int q) {
            double c=0;
            if(!portal_reroute(old,base,id,maze,tmp,st,q,&c)) return;
            if(!have || c<best-1e-9) {best=c;have=true;keep=tmp;keep_st=st;}
        };
        attempt(cur);
        for(const auto& kv:cand) attempt(kv.second);
        if(!have) return false;
        out=keep;stats=keep_st;return true;
    };
    auto maze_net=[&](int id) {
        if(initialTimingLocked(id)) return;
        // The sparse maze is die-local; an excursion keeps its route.
        if(!GROUPED_ROUTE_READY[id] || (hasPortal(trees[id]) && !portalRepair())) {if(probeSubset() && subsetDie() && GROUPED_ROUTE_READY[id] && id<(int)subsetProbeTab().size()) ++subsetProbeTab()[id].skipped_has_portal;return;}
        const bool normal=dens_on?dens_victim[id]:hc::treeHasOverflowContributor(m.resources,trees[id]);
        if(!normal && !(detour2On() && !hasPortal(trees[id]) && !detourViolators(m,id,trees[id]).empty()) && !(subsetDie() && !routing_flow::timing3d() && !hasPortal(trees[id]))) return;  // C2b (a): violating critical nets are offered too
        auto& old=trees[id];inc(maze_tried);auto use=m.usage(id,old);m.add(use,-1);
        const auto base=evaluate(m,id,old);
        double memo_stamp=0;bool rejected=false;
        if(normal && dens_phase && !dens_memo.empty()) {
            for(const auto& [r2,v2]:use) memo_stamp+=m.resources.demand(r2);
            if(dens_memo[id]==memo_stamp) {inc(dens_skipped);m.add(use,1);return;}  // NaN never equals
        }
        if(normal && dens_phase && densSlackSkip() && id<(int)guard_ref_ps.size() && !guard_ref_ps[id].empty() &&
           base.sink_ps.size()==guard_ref_ps[id].size()) {
            bool all=true;
            for(size_t i=0;i<base.sink_ps.size() && all;++i) {
                const double sl=i<guard_slack_ps[id].size()?guard_slack_ps[id][i]:std::numeric_limits<double>::infinity();
                if(!(std::fabs(sl)<1e20 && sl<=0.0 && base.sink_ps[i]<=guard_ref_ps[id][i]+1e-6)) all=false;
            }
            if(all) {inc(dens_skipped);m.add(use,1);return;}
        }
        bool subset_done=false;  // MYGR_SUBSET_DIE: die choice of a sink subset as a candidate, same full-J acceptance
        SubsetProbe* spr=(probeSubset() && subsetDie() && id<(int)subsetProbeTab().size())?&subsetProbeTab()[id]:nullptr;
        if(spr && subsetDie() && hasPortal(old)) ++spr->skipped_has_portal;
        if(subsetDie() && !hasPortal(old) && base.valid &&
           (!routing_flow::timing3d() || (normal && graph::contest_single_die_metal_sharing_net_cpu(id) &&
            nets[id].selected_hbt_edges.empty() &&
            !(nets[id].original_net_id>=0 && nets[id].original_net_id<(int)m.clock_nets.size() &&
              m.clock_nets[nets[id].original_net_id])))) {
            Tree best;double best_cost=repairCost(base)-1e-8;bool have=false;
            double best_dj_sub=0,best_dtns=0;
            if(spr) ++spr->tried;
            int rc_k=0;
            const bool rc_probe=probeRepairCost();
            const bool rc_print=rc_probe && [&]{const char* nn=std::getenv("MYGR_PROBE_SUBSET_NET");const std::string want=(nn&&*nn)?nn:"net1194";
                return nets[id].original_net_id>=0 && db::nets[nets[id].original_net_id].name==want;}();
            const bool mi_on=subsetMiTiming() && subsetDjGuard() && searchNoTiming();
            const bool sub_on=splitInlineSub() && searchNoTiming();  // MYGR_SPLIT_INLINE_SUB: dJ_sub = same loss delta
            auto mi_term=[&](const Evaluation& e)->double {  // um; 0 when the switch is off
                return (mi_on||sub_on) && !e.initial_logical_timing?
                    (e.timing_price_um>=0?e.timing_price_um:routing_objective::config().timing_um_per_ps)*(e.loss_ps-base.loss_ps):0.0;};
            auto rc_emit=[&](const char* decision,const Evaluation* e,const Tree& cd) {  // report only; mi_on: timing term = loss_ps delta (um) added to repairCost
                if(!rc_probe) return;
                const int k=rc_k++;
                const bool nt=searchNoTiming();
                const double o_tot=repairCost(base);
                double n_tot=std::nan(""),dt=std::nan(""),dw=dt,dh=dt,dc=dt,dv=dt,dsum=dt,dmax=dt;int pm=-1;
                if(e) {
                    n_tot=repairCost(*e)+mi_term(*e);
                    dt=(nt?0.0:e->pt_time_um-base.pt_time_um)+mi_term(*e);dw=e->pt_wire_um-base.pt_wire_um;dh=e->pt_hbt_um-base.pt_hbt_um;dc=e->pt_cong_um-base.pt_cong_um;dv=e->pt_via_um-base.pt_via_um;
                    if(e->sink_ps.size()==base.sink_ps.size()) {
                        dsum=0;dmax=-std::numeric_limits<double>::infinity();pm=0;
                        for(size_t i=0;i<e->sink_ps.size();++i) {const double d=e->sink_ps[i]-base.sink_ps[i];dsum+=d;dmax=std::max(dmax,d);if(std::fabs(d)>1e-6) ++pm;}
                        if(e->sink_ps.empty()) dmax=0;
                    }
                }
                (void)cd;
                if(rc_print)
                    printf("[probe-repaircost] net=%s cand=%d pins_moved=%d old_total=%.4f new_total=%.4f timing_term=%.4f wire_term=%.4f hbt_term=%.4f cong_term=%.4f via_term=%.4f dsink_sum_ps=%.4f dsink_max_ps=%.4f dJ_um=%.4f decision=%s mi_on=%d units=um(terms,totals);ps(dsink);pins_moved=sinks_with_|dsink|>1e-6ps\n",
                        db::nets[nets[id].original_net_id].name.c_str(),k,pm,o_tot,n_tot,dt,dw,dh,dc,dv,dsum,dmax,n_tot-o_tot,decision,(int)mi_on);
                if(e && std::string(decision)=="reject_repairCost") {
                    auto& g=repairProbeG();std::lock_guard<std::mutex> lk(g.mu);
                    ++g.n;g.t+=dt;g.w+=dw;g.h+=dh;g.c+=dc;g.v+=dv;if(std::isfinite(dsum)) g.ds+=dsum;if(std::isfinite(dmax)) g.dm+=dmax;
                }
            };
            for(auto& cand:subsetDieCandidates(m,id,old,base,spr)) {
                if(spr) ++spr->cand;
                if(!hc::canonicalizeGeometricResourceTree(m.resources,cand) || !levelize(m,id,cand,base)) {if(spr) ++spr->rej_canon;rc_emit("reject_canon",nullptr,cand);continue;}
                const auto ev=evaluate(m,id,cand);
                if(!ev.valid) {if(spr) ++spr->rej_eval;rc_emit("reject_evaluate",nullptr,cand);continue;}
                if(!subsetDjGuard() && !guardOk(id,ev)) {if(spr) ++spr->rej_guard;rc_emit("reject_guardOk",&ev,cand);continue;}
                if(!hfShareOk(m,id,old,cand)) {if(spr) ++spr->rej_hf;rc_emit("reject_hfShareOk",&ev,cand);continue;}
                if(dens_phase || subsetOfCheck()) {  // MYGR_SUBSET_OF_CHECK: same gate in every phase
                    auto ovf=[&](const Usage& u2) {double o=0;for(const auto& [r2,v2]:u2) if(r2.kind!=hc::ResourceKind::Portal)
                        o+=std::max(0.0,m.resources.demand(r2)+v2-m.resources.capacity(r2));return o;};
                    if(subsetOfCheck()) subsetOfCnt().checked++;
                    if(ovf(m.usage(id,cand))>ovf(use)+1e-9) {if(subsetOfCheck()) subsetOfCnt().rejected++;if(spr) ++spr->rej_dens;rc_emit("reject_dens",&ev,cand);continue;}
                }
                const double c=repairCost(ev)+mi_term(ev);
                if(sub_on) {auto& sc=splitInlineSubCnt();sc.cand++;sc.dj_cand_nano+=(long long)std::llround(mi_term(ev)*1e9);}
                if(probeDjAvail()) djAvailNote(2,((searchNoTiming()?0.0:ev.pt_time_um-base.pt_time_um)+mi_term(ev))!=0.0);  // C2
                if(c<best_cost) {rc_emit("accept",&ev,cand);best_cost=c;best=std::move(cand);have=true;if(sub_on) {best_dj_sub=mi_term(ev);best_dtns=base.loss_ps-ev.loss_ps;}} else {if(spr) ++spr->rej_repair;rc_emit("reject_repairCost",&ev,cand);}
            }
            if(have) {
                if(const char* dd=std::getenv("MYGR_DIAG_DRIVER"); dd && *dd && nets[id].original_net_id>=0 &&
                   db::nets[nets[id].original_net_id].pin_names.front().find(dd)!=std::string::npos)
                    printf("    [subset-die-accept] net=%s id=%d cost %.4f -> %.4f\n",db::nets[nets[id].original_net_id].name.c_str(),id,repairCost(base),best_cost);
                if(spr) ++spr->acc;
                if(subsetOfCheck()) subsetOfCnt().accepted++;
                if(sub_on) {auto& sc=splitInlineSubCnt();sc.chosen++;if(best_dj_sub<0) sc.chosen_neg++;sc.dj_chosen_nano+=(long long)std::llround(best_dj_sub*1e9);sc.dtns_chosen_nano+=(long long)std::llround(best_dtns*1e9);}
                if(routing_flow::timing3d()) {
                    // All new pairs commit serially after current peer/resource
                    // rechecks, including subset trunks discovered in parallel.
                    maze_offer_of[id].emplace(repairCost(base)-best_cost,id,std::move(best));
                } else {old=std::move(best);subset_done=true;inc(maze_accepted);inc(round_accepted);}
            }
        }
        std::vector<Vertex> pins;for(const auto& n:old.nodes) if(n.required) pins.push_back(n.vertex);
        hc::DieLocalSparseMaze maze(m.resources,4,(id+round)%4,routing_objective::config().via_um+(searchNoTiming()?0.0:base.turn_price),8);
        std::vector<hc::DieLocalSparseMaze::UnitSegment> segments;hc::DieLocalSparseMaze::Stats stats;
        const bool portal_net=portalRepair() && hasPortal(old);
        if(!subset_done && normal && (portal_net ? (portalMove() ? portal_move(old,base,id,maze,segments,stats) : portal_reroute(old,base,id,maze,segments,stats))
                                 : maze.route(old.home_die,pins,[&](const Ref& r){return cheapestPrice(m,id,r,base);},segments,stats))) {
            Tree next;next.home_die=old.home_die;std::map<Vertex,int> nodes;
            auto ensure=[&](Vertex v) {auto [it,inserted]=nodes.emplace(v,nodes.size());
                if(inserted) next.nodes.push_back({v,-1,false});return it->second;};
            for(const auto& s:segments) {int a=ensure(s.first),b=ensure(s.second);hc::Path path;
                path.vertices={s.first,s.second};path.steps={{s.first,s.second,s.resource}};
                next.edges.emplace_back(a,b,std::move(path),1);}
            for(const auto& n:old.nodes) if(n.required) {
                auto it=nodes.find(n.vertex);if(it!=nodes.end()) next.nodes[it->second]=n;
            }
            if(hc::canonicalizeGeometricResourceTree(m.resources,next) && levelize(m,id,next,base)) {
                const auto candidate=evaluate(m,id,next);
                // dens phase: overflow on the net's own resources may not grow (own demand is out of the ledger here).
                bool of_ok=true;
                if(dens_phase) {
                    auto ovf=[&](const Usage& u2) {double o=0;for(const auto& [r2,v2]:u2) if(r2.kind!=hc::ResourceKind::Portal)
                        o+=std::max(0.0,m.resources.demand(r2)+v2-m.resources.capacity(r2));return o;};
                    of_ok=ovf(m.usage(id,next))<=ovf(use)+1e-9;
                }
                // C2 (Eq. 10): + detour penalty of the old / new tree; both 0 when MYGR_MAZE_DETOUR is off (terms skipped, not added).
                const bool det=mazeDetourEps()>0;
                const double pen_old=det?detourPenalty(m,id,old):0.0,pen_new=det?detourPenalty(m,id,next):0.0;
                if(of_ok && candidate.valid && (!base.valid || (det?repairCost(candidate)+pen_new<repairCost(base)+pen_old-1e-8:repairCost(candidate)<repairCost(base)-1e-8)) && guardOk(id,candidate) && hfShareOk(m,id,old,next)) {old=std::move(next);inc(maze_accepted);inc(round_accepted);}
                else rejected=true;
            }
        }
        if(dens_phase && !dens_memo.empty()) dens_memo[id]=rejected?memo_stamp:std::numeric_limits<double>::quiet_NaN();
        if(detour2On() && !hasPortal(old)) {  // C2b (b),(c): see detourReroute
            std::vector<Vertex> sv;const auto viol=detourViolators(m,id,old,&sv);
            if(!viol.empty()) {
                Tree cand;
                if(detourReroute(m,id,old,base,round,viol,sv,cand) && hc::canonicalizeGeometricResourceTree(m.resources,cand) && levelize(m,id,cand,base)) {
                    const auto cur=evaluate(m,id,old),c=evaluate(m,id,cand);
                    auto ovf=[&](const Usage& u2) {double o=0;for(const auto& [r2,v2]:u2) if(r2.kind!=hc::ResourceKind::Portal)
                        o+=std::max(0.0,m.resources.demand(r2)+v2-m.resources.capacity(r2));return o;};
                    detour2_tried.fetch_add(1,std::memory_order_relaxed);
                    if(c.valid && (!c.initial_logical_timing || !cur.valid || repairCost(c)<repairCost(cur)-1e-8) &&
                       (!cur.valid || (c.loss_ps<=cur.loss_ps+1e-6 && ovf(m.usage(id,cand))<=ovf(m.usage(id,old))+1e-9)) &&
                       detourPenalty(m,id,cand)<detourPenalty(m,id,old)-1e-9 && guardOk(id,c) && hfShareOk(m,id,old,cand)) {
                        old=std::move(cand);detour2_accepted.fetch_add(1,std::memory_order_relaxed);inc(maze_accepted);inc(round_accepted);
                    }
                }
            }
        }
        // S2: the eligibility of the Pattern lift (one pair per net, bottom-
        // die single-die metal-sharing nets, no clock nets), now in the maze.
        if(mazeShare() && (!dens_phase || routing_flow::timing3d()) && share_allowed[id] && !hasPortal(old) &&
           (routing_flow::timing3d() || (excursion_budget_pairs>0 && m.excursion_pairs<excursion_budget_pairs)) &&
           old.home_die!=0 && !mazeBothHome()) {
            hg_share_skip.fetch_add(1,std::memory_order_relaxed);
            if(graph::contest_single_die_metal_sharing_net_cpu(id) && nets[id].selected_hbt_edges.empty()) hg_share_skip_elig.fetch_add(1,std::memory_order_relaxed);
        }
        if(mazeShare() && (!dens_phase || routing_flow::timing3d()) && share_allowed[id] && !hasPortal(old) &&
           (routing_flow::timing3d() || (excursion_budget_pairs>0 && m.excursion_pairs<excursion_budget_pairs)) &&
           (old.home_die==0 || mazeBothHome()) && graph::contest_single_die_metal_sharing_net_cpu(id) &&
           nets[id].selected_hbt_edges.empty() &&
           !(nets[id].original_net_id>=0 && nets[id].original_net_id<(int)m.clock_nets.size() &&
             m.clock_nets[nets[id].original_net_id])) {
            const auto now=evaluate(m,id,old);
            Tree best_tree;double best=now.valid?now.cost:std::numeric_limits<double>::infinity();
            for(int e=0;e<(int)old.edges.size();++e) {
                bool hot=false;
                for(const auto& s:old.edges[e].path.steps)
                    if(s.resource.kind!=hc::ResourceKind::Portal && m.g_die[m.group(s.resource)]==old.home_die &&
                       sharingResourceHot(m,id,s.resource,routing_flow::timing3d() && dens_on?dens_td:1.0)) {hot=true;break;}
                if(!hot && !shareOnlyDJ()) continue;
                Tree lifted;
                if(!excursionSearch(m,id,old,e,now,lifted) || !levelize(m,id,lifted,now)) continue;
                const auto candidate=evaluate(m,id,lifted);
                if(candidate.valid && candidate.cost<best-1e-8) {best=candidate.cost;best_tree=std::move(lifted);}
            }
            if(!best_tree.edges.empty()) {
                auto& prior=maze_offer_of[id];
                const auto previous=prior?evaluate(m,id,std::get<2>(*prior)):Evaluation{};
                if(!previous.valid || best<previous.cost-1e-8)
                    prior.emplace(now.cost-best,id,std::move(best_tree));
            }
        }
        m.add(m.usage(id,old),1);
    };
    // The maze tree of a net, the decision of maze_net without S2 (on
    // threads through the demand view in speculative batches).
    auto maze_search=[&](int id,const Tree& old,const Evaluation& base,Tree& out,
                         double* accepted_cost=nullptr)->bool {
        std::vector<Vertex> pins;for(const auto& n:old.nodes) if(n.required) pins.push_back(n.vertex);
        hc::DieLocalSparseMaze maze(m.resources,4,(id+round)%4,routing_objective::config().via_um+(searchNoTiming()?0.0:base.turn_price),8);
        std::vector<hc::DieLocalSparseMaze::UnitSegment> segments;hc::DieLocalSparseMaze::Stats stats;
        if(!maze.route(old.home_die,pins,[&](const Ref& r){return cheapestPrice(m,id,r,base);},segments,stats)) return false;
        Tree next;next.home_die=old.home_die;std::map<Vertex,int> nodes;
        auto ensure=[&](Vertex v) {auto [it,inserted]=nodes.emplace(v,nodes.size());
            if(inserted) next.nodes.push_back({v,-1,false});return it->second;};
        for(const auto& sg:segments) {int a=ensure(sg.first),b=ensure(sg.second);hc::Path path;
            path.vertices={sg.first,sg.second};path.steps={{sg.first,sg.second,sg.resource}};
            next.edges.emplace_back(a,b,std::move(path),1);}
        for(const auto& n:old.nodes) if(n.required) {
            auto it=nodes.find(n.vertex);if(it!=nodes.end()) next.nodes[it->second]=n;
        }
        if(!hc::canonicalizeGeometricResourceTree(m.resources,next) || !levelize(m,id,next,base)) return false;
        const auto candidate=evaluate(m,id,next);
        if(candidate.valid && (!base.valid || repairCost(candidate)<repairCost(base)-1e-8) && guardOk(id,candidate) && hfShareOk(m,id,old,next)) {
            if(accepted_cost) *accepted_cost=repairCost(candidate);
            out=std::move(next);return true;
        }
        return false;
    };
    grouped_phase=1;
    dens_step_t0=elapsed_time();dens_skipped=0;
    if(MlsDrTile::enabled()) m.drtile.rebuild(trees,routing_objective::config().reference_wire_um);
    if(round==0 && critPathLenRound(m,trees,round,crit_path_len_run)) density_electrical.clear();  // MYGR_CRIT_PATHLEN (default off: false)
    if(round==0 && crit_real_len::reroute() && !crit_real_len::netScore().empty()) {
        // MYGR_STA_AFTER_L_REROUTE=1 (default off). Rip-up here is otherwise overflow-led and takes the least critical first, so a critical
        // net may never see its refreshed price. One offer per net: whole-net maze (new topology), then each connection (repairLocalSparse).
        // Accept = lower repairCost (J with congestion) and explicit guards;
        // legacy mode additionally limits overflow. No new HBT pair or portal net. Serial and
        // ordered by (-p_n, id), so the result does not depend on the thread count. Round 0's victim lists predate it; stale ones are skipped.
        const double t0=elapsed_time(),of0=m.resources.totalOverflow();
        std::vector<std::pair<double,int>> order;
        const auto& score=crit_real_len::netScore();
        int skipped=0,no_score=0,over_cap=0,tree_acc=0,conn_acc=0,searched=0;double gain=0;
        for(int id=0;id<NET_NUM;++id) {
            const int o=nets[id].original_net_id;
            if(!crit_real_len::critical(o) || o>=(int)score.size()) continue;
            if(score[o]<=0.0) {++no_score;continue;}  // no data gradient: nothing for J to buy (top-N set without CROSS)
            if((int)nets[id].pins.size()>crit_real_len::reroutePinCap()) {++over_cap;continue;}
            if(!GROUPED_ROUTE_READY[id] || initialTimingLocked(id) || hasPortal(trees[id]) || trees[id].edges.empty()) {++skipped;continue;}
            order.push_back({-score[o],id});
        }
        std::sort(order.begin(),order.end());
        LocalSparseStats stats;
        // The electrical epoch is fixed throughout this serial sweep. Each
        // net's rejected connection offers reuse its complete logical RC and
        // gradient; current resource prices are still evaluated on every call.
        // The cache is scoped to one net and invalidated by accepted repairs.
        const char* reuse_env=std::getenv("MYGR_STA_REROUTE_REUSE");
        const bool reuse=reuse_env && std::atoi(reuse_env)!=0;
        const char* transaction_env=std::getenv("MYGR_STA_REROUTE_TRANSACTION");
        const bool transaction=transaction_env && std::atoi(transaction_env)!=0 &&
            routing_flow::timing3d() && !omp_in_parallel() && !demand_view;
        std::uint64_t rc_hits=0,rc_misses=0,rc_bypassed=0,rc_invalidations=0;
        std::uint64_t held_nets=0,held_builds=0,held_reuses=0,held_usage=0;
        for(const auto& [key,id]:order) {
            (void)key;
            auto& old=trees[id];
            auto use=m.usage(id,old);m.add(use,-1);
            const auto base=evaluate(m,id,old);
            const double before=base.valid?repairCost(base):std::numeric_limits<double>::infinity();
            Tree next;double accepted_cost=0;
            if(base.valid && maze_search(id,old,base,next,&accepted_cost) &&
               (routing_flow::timing3d() || localOverflowDelta(m,m.usage(id,next))<=localOverflowDelta(m,use)+1e-9)) {
                gain+=before-accepted_cost;old=std::move(next);++tree_acc;
            }
            m.add(m.usage(id,old),1);
            FrozenElectricalCache reroute_electrical(m,true);
            std::optional<SerialPlanarRepairContext> held;
            if(transaction && !hasPortal(old) && !m.planar_fallback.count(id))held.emplace(m,id,old);
            std::vector<Ref> mids;
            for(const auto& e:old.edges) if(!e.path.steps.empty()) mids.push_back(e.path.steps[e.path.steps.size()/2].resource);
            for(const Ref& r:mids) {
                LocalSparseConnection cut;bool borrowed=false;
                if(!localSparseConnection(old,r,cut)) continue;
                ++searched;
                if(repairLocalSparse(m,id,old,cut,id%4,false,stats,borrowed,false,
                                     reuse && !held?&reroute_electrical:nullptr,held?&*held:nullptr)) ++conn_acc;
            }
            if(held) {
                ++held_nets;held_builds+=held->score_builds;held_reuses+=held->score_reuses;held_usage+=held->usage_builds;
                held->finish();
            }
            rc_hits+=reroute_electrical.hits;rc_misses+=reroute_electrical.misses;
            rc_bypassed+=reroute_electrical.bypassed;
            rc_invalidations+=reroute_electrical.invalidations;
        }
        m.syncPortals();
        printf("    [sta-reroute] offered=%zu skipped=%d no_score=%d over_cap=%d tree_accepted=%d conn_searched=%d conn_accepted=%d tree_gain_um=%.1f of=%.3f->%.3f sec=%.3f\n",
               order.size(),skipped,no_score,over_cap,tree_acc,searched,conn_acc,gain,of0,m.resources.totalOverflow(),elapsed_time()-t0);
        if(transaction) printf("    [sta-reroute-transaction] nets=%llu score_builds=%llu score_reuses=%llu usage_builds=%llu scope=serial_planar_net unchanged_candidates=1\n",
            (unsigned long long)held_nets,(unsigned long long)held_builds,(unsigned long long)held_reuses,(unsigned long long)held_usage);
        if(reuse) printf("    [sta-reroute-reuse] hits=%llu misses=%llu bypassed=%llu invalidations=%llu scope=net_frozen_electrical_epoch resource_prices=current\n",
                        (unsigned long long)rc_hits,(unsigned long long)rc_misses,
                        (unsigned long long)rc_bypassed,(unsigned long long)rc_invalidations);
        fflush(stdout);
    }
    if(dens_on && routing_flow::timing3d()) {
        LocalEpochStats work;
        if(round==0) {
            const auto unified=runUnifiedRepairEpochs(m,trees,dens_edges,dens_td,dens_vc,
                dens_criticality,density_electrical,round_changed);
            work=unified;
            printf("    [grouped-unified-repair] schema=1 initial_passes=1 whole_tree_repair_passes=0 "
                   "queries=%llu unique_routes=%llu active_edges=%llu joint_subtree_queries=%llu max_subtree_edges=%llu "
                   "candidates=%llu accepted=%llu guard_phase=%d guard_reference=post_initial_callback "
                   "family=L_Z1_Z2_Z3_3bend sparse_searches=0\n",
                (unsigned long long)work.jobs,(unsigned long long)work.jobs,
                (unsigned long long)unified.active_edges,(unsigned long long)unified.joint_subtree_queries,
                (unsigned long long)unified.max_subtree_edges,(unsigned long long)work.search.candidates,
                (unsigned long long)work.accepted,grouped_phase);
        } else work=runLocalEpochs(m,trees,dens_edges,dens_td,round,dens_vc,
            dens_criticality,density_electrical,round_changed);
        reportSharedEndpointRoutes(round==0?"unified":"local",work);
        dens_called=work.jobs;maze_tried+=work.jobs;maze_accepted+=work.accepted;
        round_accepted+=work.accepted;round_borrowed+=work.borrowed;
        dens_skipped=work.skipped_current;
        auto& search=round==0?local_density_stats:local_sparse_stats;
        search.searched+=work.search.searched;search.expanded+=work.search.expanded;
        search.candidates+=work.search.candidates;search.unchanged+=work.search.unchanged;
        const auto cache=density_electrical.counts();
        printf("    [%s] family=%s resource_window=%zu waves=%llu workers=%d jobs=%llu "
               "attempted=%llu accepted=%llu skipped_current=%llu empty_candidates=%llu deferred_units=%llu "
               "unique_connections=%llu max_resource_attempts=%llu max_wave_jobs=%llu "
               "plan_sec=%.6f generate_sec=%.6f commit_sec=%.6f current_score_sec=%.6f "
               "baseline_worker_sec=%.6f search_worker_sec=%.6f candidate_electrical_worker_sec=%.6f "
               "candidate_reused=%llu key_mismatch=%llu portal_fresh=%llu overflow_rejects=%llu "
               "cache_hits=%llu cache_misses=%llu cache_bypassed=%llu cache_invalidations=%llu "
               "portal_electrical_reused=%llu shared_endpoint_jobs=%llu shared_endpoint_priced=%llu hbt_pricing=current "
               "dispatch=unit_exclusive_frozen_wave cache_scope=generation_and_commit parallel_regions=%llu team=%s\n",
            round==0?"grouped-unified-epoch":"grouped-local-epoch",
            round==0?"unified_pattern":"sparse_maze",groupedResourceWindow(),
            (unsigned long long)work.waves,work.workers,
            (unsigned long long)work.jobs,(unsigned long long)work.attempted,(unsigned long long)work.accepted,
            (unsigned long long)work.skipped_current,(unsigned long long)work.empty_candidates,
            (unsigned long long)work.deferred_units,(unsigned long long)work.unique_connections,
            (unsigned long long)work.max_resource_attempts,(unsigned long long)work.max_wave_jobs,
            work.plan_sec,work.generate_sec,work.commit_sec,work.current_score_sec,
            work.baseline_worker_sec,work.search_worker_sec,work.electrical_worker_sec,
            (unsigned long long)work.electrical.electrical_reused,(unsigned long long)work.electrical.key_mismatch,
            (unsigned long long)work.electrical.portal_fresh,(unsigned long long)work.overflow_rejects,
            (unsigned long long)cache.hits,(unsigned long long)cache.misses,
            (unsigned long long)cache.bypassed,(unsigned long long)cache.invalidations,
            (unsigned long long)work.electrical.portal_electrical_reused,
            (unsigned long long)work.shared_endpoint_jobs,(unsigned long long)work.shared_endpoint_priced,
            (unsigned long long)work.parallel_regions,
            work.persistent_team?"persistent":"per_wave_or_serial");
        if(shareEndpointCostEnabled()) {
            printf("    [share-endpoint-cost] stage=%s priced=%llu unavailable=%llu objective=current_complete_J reference_calls=0\n",
                round==0?"unified_pattern":"sparse_maze",
                (unsigned long long)work.endpoint_priced,(unsigned long long)work.endpoint_unavailable);
            for(const auto& [reason,count]:work.endpoint_failures)
                printf("    [share-endpoint-unavailable] stage=%s reason=%s count=%llu\n",
                    round==0?"unified_pattern":"sparse_maze",reason.c_str(),(unsigned long long)count);
        }
        printf("    [grouped-route-usage] family=%s prepared=%d builds=%llu step_occurrences=%llu "
               "reuses=%llu key_builds=%llu scope=generation_and_commit\n",
            round==0?"unified_pattern":"sparse_maze",int(preparedRouteUsage()),
            (unsigned long long)work.usage_work.builds,(unsigned long long)work.usage_work.steps,
            (unsigned long long)work.usage_work.reuses,(unsigned long long)work.usage_work.keys);
        printf("    [grouped-search-prices] family=%s frozen=%d requests=%llu evaluations=%llu hits=%llu scope=connection_search\n",
            round==0?"unified_pattern":"sparse_maze",int(frozenSearchPrices()),
            (unsigned long long)work.usage_work.price_requests,(unsigned long long)work.usage_work.price_evaluations,
            (unsigned long long)(work.usage_work.price_requests-work.usage_work.price_evaluations));
    }
    else if(dens_on && densEarlyStop()) {
        // CoreFlow 3.3.3: per edge, the (vc,t_c)-ordered victims (<=5) until the edge meets TD; a net rerouted for an earlier edge uses up its slot.
        std::vector<char> done(NET_NUM,0);
        for(const auto& [r,vs]:dens_edges) for(int id:vs) {
            if(m.resources.demand(r)<=dens_td*m.resources.capacity(r)+1e-9) break;
            if(done[id]) continue;
            done[id]=1;maze_net(id);++dens_called;
        }
    }
    else if(dens_on && densPar()) {forNets(m,trees,8,maze_net,"dens",&dens_order);dens_called=dens_order.size();}  // dens_order kept on shared tiles
    else if(dens_on) {for(int id:dens_order) maze_net(id);dens_called=dens_order.size();}  // victims in CoreFlow order (serial)
    else if(!groupedSpeculative() || mazeShare() || repairGuard() || portalRepair() || grouped_turn_time || omp_get_max_threads()<2) forNets(m,trees,8,maze_net);
    else {
        struct Spec {bool skip=false,accepted=false;Usage use;std::vector<Ref> reads;Tree next;
            std::vector<std::uint64_t> logical_read;};
        auto speculate=[&](int id,Spec& sp) {
            const Tree& old=trees[id];
            DemandView view;view.reads=&sp.reads;demand_view=&view;
            sp.logical_read=initialLogicalReadSignature(id);
            if(initialTimingLocked(id) || hasPortal(old) || !overflowContributor(m,old)) {sp.skip=true;demand_view=nullptr;return;}
            sp.use=m.usage(id,old);view.minus=&sp.use;
            const auto base=evaluate(m,id,old);
            sp.accepted=maze_search(id,old,base,sp.next);
            demand_view=nullptr;
        };
        auto ref_key=[](const Ref& r) {return (static_cast<unsigned long long>(r.kind)<<40)^static_cast<unsigned long long>(static_cast<unsigned int>(r.index));};
        std::vector<int> ids;for(int id=0;id<NET_NUM;++id) if(GROUPED_ROUTE_READY[id]) ids.push_back(id);
        const int B=std::max(8,groupedSpecBatch()*omp_get_max_threads());
        long long spec_ok=0,spec_redo=0;
        std::unordered_set<unsigned long long> dirty;
        for(std::size_t start=0;start<ids.size();start+=B) {
            const int n=(int)std::min<std::size_t>(B,ids.size()-start);
            std::vector<Spec> sp(n);
            #pragma omp parallel for schedule(dynamic,1)
            for(int i=0;i<n;++i) speculate(ids[start+i],sp[i]);
            dirty.clear();
            for(int i=0;i<n;++i) {
                const int id=ids[start+i];
                bool valid=true;
                for(const Ref& r:sp[i].reads) if(dirty.count(ref_key(r))) {valid=false;break;}
                if(sp[i].logical_read!=initialLogicalReadSignature(id)) valid=false;
                if(valid && sp[i].skip) {++spec_ok;continue;}
                Usage before_use=m.usage(id,trees[id]);
                std::vector<double> before;before.reserve(before_use.size());
                for(const auto& [r,v]:before_use) before.push_back(m.resources.demand(r));
                if(!valid) {++spec_redo;maze_net(id);}
                else {
                    ++spec_ok;
                    auto& old=trees[id];
                    inc(maze_tried);m.add(sp[i].use,-1);
                    if(sp[i].accepted) {old=std::move(sp[i].next);inc(maze_accepted);inc(round_accepted);}
                    m.add(m.usage(id,old),1);
                }
                std::size_t k=0;
                for(const auto& [r,v]:before_use) {
                    const double now=m.resources.demand(r),was=before[k++];
                    if(std::memcmp(&now,&was,sizeof(double))!=0) dirty.insert(ref_key(r));
                }
                for(const auto& [r,v]:m.usage(id,trees[id]))
                    if(before_use.find(r)==before_use.end()) dirty.insert(ref_key(r));
            }
        }
        printf("    [grouped-spec] maze_round=%d batch=%d nets=%zu speculative_ok=%lld redone=%lld\n",round,B,ids.size(),spec_ok,spec_redo);
    }
    if(grouped_turn_time) {grouped_turn_time=nullptr;batchProbeReport(probe_plan,probe_turn);}
    for(auto& o:maze_offer_of) if(o) maze_offers.push_back(std::move(*o));
    // S2 commit: the HBT budget by its shadow price, as the Pattern offers -
    // decreasing J advantage, each re-judged by the complete grouped J
    // against the current ledger.
    std::stable_sort(maze_offers.begin(),maze_offers.end(),[](const auto& x,const auto& y) {return std::get<0>(x)>std::get<0>(y);});
    for(auto& [gain,id,lifted]:maze_offers) {
        if(!routing_flow::timing3d() && m.excursion_pairs>=excursion_budget_pairs) break;
        auto& old=trees[id];
        const auto use=m.usage(id,old);m.add(use,-1);
        const auto base=evaluate(m,id,old),candidate=evaluate(m,id,lifted);
        const double fee=routing_flow::timing3d()?sharingPairExcessFee(m,id,&lifted):0.0;
        if(candidate.valid && (!base.valid || repairCost(candidate)+fee<repairCost(base)-1e-8) && guardOk(id,candidate)) {
            m.planar_fallback[id]=old;++m.excursion_pairs;++round_borrowed;++round_accepted;
            m.excursion_gain[id]=base.valid?base.cost-candidate.cost-fee:std::numeric_limits<double>::infinity();
            old=std::move(lifted);
        }
        m.add(m.usage(id,old),1);
    }
    maze_borrowed+=round_borrowed;
    if(routing_flow::timing3d()) reportSparseSharingStage(round==0?"unified_pattern":"residual_maze",round,round_sparse_before);
    probe_heavy("maze",round);
    if(dens_on) {printf("    [grouped-dens] round=%d td=%.3f viol_edges=%d rerouted=%zu accepted=%d skipped=%d step_sec=%.3f build_sec=%.3f family=%s\n",round,dens_td,dens_viol,dens_called,round_accepted,dens_skipped,elapsed_time()-dens_step_t0+dens_build_sec,dens_build_sec,routing_flow::timing3d() && round==0?"unified_pattern":"sparse_maze");fflush(stdout);}
    if(dens_on) {
        if(routing_flow::timing3d()) {
            std::sort(round_changed.begin(),round_changed.end());
            round_changed.erase(std::unique(round_changed.begin(),round_changed.end()),round_changed.end());
            dens_prev_order=std::move(round_changed);
        } else dens_prev_order=dens_order;
    }
    ++maze_rounds;
    const int sta_rep_before=staRepeatDone();
    if(!staRepeatAfterCoarse()) staRepeat(m,trees,"after_maze_round");
    if(staRepeatDone()!=sta_rep_before) density_electrical.clear();  // CR1: the cache key holds no weights, class comment above FrozenElectricalCache
    if(timing::TimingOwner::staAfterLEnabled() && maze_rounds<timing::TimingOwner::staAfterLRounds()) {  // rounds 2..N between rip-up rounds
        const auto l_pairs=groupedRoutePairs(m,trees);
        const int reweighted=timing::timingOwner().staAfterL(maze_rounds+1,l_pairs);
        retryInitialAfterElectricalRefresh(m,trees,reweighted,"between_maze_rounds");
        crit_real_len::setCrit("after_maze_round");
        density_electrical.clear();  // CR1: same reason as after staRepeat
    }
    timing::timingOwner().critRefresh("maze");  // MYGR_CRIT_REFRESH=maze: grouped Maze is the only Maze under timing3d; owner unbound here -> prints status=skipped (default off: returns first)
    const double of_round_after=m.resources.totalOverflow();
    if(MlsDrTile::enabled()) m.drtile.print("maze_round",round);
    if(plan_c) printf("    [grouped-maze-round] round=%d accepted=%d borrowed=%d offers=%zu pairs=%d/%d of=%.3f->%.3f sec=%.3f\n",
                      round,round_accepted,round_borrowed,maze_offers.size(),m.excursion_pairs,excursion_budget_pairs,
                      of_round_before,of_round_after,elapsed_time()-maze_begin);
    rounds_without_gain=of_round_after<of_round_before-1e-9?0:rounds_without_gain+1;
    if(routing_flow::timing3d()) {
        // Each stage has a defined candidate family and worklist, rather than
        // restarting sparse search at every density threshold. Stage zero
        // smooths dense local paths with finite Pattern candidates. The next
        // stage selects only the remaining actual-overflow resources.
        if(round==0) continue;
        break;
    }
    if(dens_phase) {if(dens_viol==0 || dens_k>=15) break;++dens_k;continue;}
    if(densReroute() && (!plan_c || round_accepted==0 || of_round_after<=1e-9 || rounds_without_gain>=2 || maze_rounds>=6)) {dens_phase=true;dens_k=0;continue;}
    if(!plan_c || round_accepted==0 || of_round_after<=1e-9 || rounds_without_gain>=2 || maze_rounds>=6) break;
    }
    if(staRepeatAfterCoarse()) {
        const int before=staRepeatDone();
        staRepeat(m,trees,"before_deferred_critical");
        if(staRepeatDone()!=before) density_electrical.clear();
    }
    if(critPathLenRound(m,trees,maze_rounds,crit_path_len_run,true)) {
        density_electrical.clear();
        m.syncPortals();
    }
    critPathLenFinal(m,trees,crit_path_len_run);
    if(crit_real_len::conn()) {printf("    [crit-reallen-conn] cuts_exact=%llu cuts_avg=%llu\n",crit_real_len::connExactCuts().load(),crit_real_len::connMissCuts().load());fflush(stdout);}
    if(staRepeatN()>0) {  // MYGR_STA_REPEAT: proves how many refreshes ran (timing3d has exactly 2 maze rounds, so at most 2)
        printf("    [sta-rep-summary] requested=%d fired=%d maze_rounds=%d\n",staRepeatN(),staRepeatDone(),maze_rounds);
        if(staRepeatN()>staRepeatDone()) printf("    [sta-rep-summary] WARNING requested>fired: only the refresh after maze round 0 reaches a later maze search\n");
        fflush(stdout);
    }
    // F23 (todo section 13; board F23): a net detoured under congestion that
    // the later sharing removed is never an overflow contributor again, so no
    // pass re-judges it.  PathFinder's principle - every decision is re-judged
    // against the current prices - applied once: every net whose grouped
    // timing loss is above its pass-0 loss is offered its pass-0 tree and a
    // Pattern solve on the current ledger, accepted by the complete grouped J.
    if(timingRejudge() && !pass0_tree.empty()) {
        const double t0=elapsed_time(),of0=m.resources.totalOverflow();int tried=0,taken=0;
        // The pass-0 tree joins the box: forNets sees the current tree only,
        // so the re-judgement stays serial unless both trees are covered.
        for(int id=0;id<NET_NUM;++id) {
            if(!GROUPED_ROUTE_READY[id] || hasPortal(trees[id]) || pass0_tree[id].edges.empty() || hasPortal(pass0_tree[id])) continue;
            auto& old=trees[id];const auto use=m.usage(id,old);m.add(use,-1);
            const auto base=evaluate(m,id,old);
            if(base.valid && base.loss_ps>pass0_loss[id]+1e-6) {
                ++tried;double best=base.cost;Tree pick;
                const auto first=evaluate(m,id,pass0_tree[id]);
                if(first.valid && first.cost<best-1e-8 && guardOk(id,first)) {best=first.cost;pick=pass0_tree[id];}
                Tree next;
                if(pattern(m,id,old,1,base,next)) {
                    const auto c=evaluate(m,id,next);
                    if(c.valid && c.cost<best-1e-8 && guardOk(id,c)) {best=c.cost;pick=std::move(next);}
                }
                if(!pick.edges.empty()) {old=std::move(pick);++taken;}
            }
            m.add(m.usage(id,old),1);
        }
        printf("    [grouped-timing-rejudge] tried=%d accepted=%d of=%.3f->%.3f sec=%.3f\n",
               tried,taken,of0,m.resources.totalOverflow(),elapsed_time()-t0);
        probe_heavy("rejudge",0);
    }
    const double maze_end=elapsed_time();
    if(routing_flow::timing3d()) {
        const auto cache=density_electrical.counts();
        printf("    [grouped-local-electrical] hits=%llu misses=%llu bypassed=%llu invalidations=%llu scope=generation_and_commit\n",
            (unsigned long long)cache.hits,(unsigned long long)cache.misses,
            (unsigned long long)cache.bypassed,(unsigned long long)cache.invalidations);
    }
    if(routing_flow::timing3d())
        printf("    [grouped-local-density] queries=%llu candidates=%llu unchanged=%llu family=L_Z1_Z2_Z3_3bend scope=hot_subtree sparse_searches=0\n",
            (unsigned long long)local_density_stats.searched,(unsigned long long)local_density_stats.candidates,
            (unsigned long long)local_density_stats.unchanged);
    if(routing_flow::timing3d())
        printf("    [grouped-local-sparse] searches=%llu candidates=%llu expanded=%llu unchanged=%llu scope=hot_resource_connection exact_commit=whole_logical_net\n",
            (unsigned long long)local_sparse_stats.searched,(unsigned long long)local_sparse_stats.candidates,
            (unsigned long long)local_sparse_stats.expanded,(unsigned long long)local_sparse_stats.unchanged);
    if(connPriceSearch()) connDiffPrint();
    if(connPriceFlipAudit()) flipAuditPrint();
    if(connPriceSearch()) printf("    [conn-price] conn_priced_searches=%llu conn_price_flips=%llu shadow_searches=%llu local_searches=%llu\n",
        conn_priced_searches.load(),conn_price_flips.load(),conn_price_shadow_searches.load(),(unsigned long long)local_sparse_stats.searched);
    printf("    [grouped-sparse-sharing] searches=%llu candidates=%llu expanded=%llu topology=two_portal_sparse_hv\n",
        sparse_pair_searches.load(),sparse_pair_candidates.load(),sparse_pair_expanded.load());
    if(m.hbt_tc) {
        const unsigned long long n=hbt_tc_priced.load();
        printf("    [hbt-price] mode=derived_tc nets_priced=%llu mean_rc_um=%.6g max_rc_um=%.6g tc_weighted_frac=%.4f\n",n,
            n?hbt_tc_sum_nanoum.load()*1e-9/n:0.0,hbt_tc_max_nanoum.load()*1e-9,n?(double)hbt_tc_weighted.load()/n:0.0);
    }
    if(hbtScarcity()) printf("    [hbt-scarcity] calls=%llu nonzero=%llu sum_um=%.6g max_um=%.6g\n",hbt_scar_calls.load(),hbt_scar_nonzero.load(),
        hbt_scar_sum_nanoum.load()*1e-9,hbt_scar_max_nanoum.load()*1e-9);
    if(shareNegOnly()) printf("    [share-neg-only] considered=%zu blocked=%zu kept=%zu\n",share_neg_considered.size(),share_neg_blocked.size(),share_neg_kept.size());
    if(sharePrice()) printf("    [share-price] calls=%llu raised=%llu mean_added_um=%.6g pairs=%d exempt=%llu site_exempt=%llu\n",share_price_calls.load(),share_price_raised.load(),
        share_price_raised.load()?share_price_added_nanoum.load()*1e-9/share_price_raised.load():0.0,m.excursion_pairs,share_price_exempt.load(),share_price_site_exempt.load());
    if(hbtSiteTc2()) printf("    [hbt-site-tc2] searches=%llu site_choice_changed=%llu applied=%llu offered=%llu pattern_offered=%llu pattern_applied=%llu\n",hbt_site2_searches.load(),hbt_site2_changed.load(),hbt_site2_applied.load(),hbt_site2_offered.load(),hbt_site2_pattern_offered.load(),hbt_site2_pattern_applied.load());
    if(hbtSiteTc2()) printf("    [hbt-site-tc2-reject] overflow=%llu invalid=%llu cost=%llu mean_cost_margin_um=%.6g guard=%llu hf=%llu\n",hbt_site2_rej_overflow.load(),hbt_site2_rej_invalid.load(),hbt_site2_rej_cost.load(),hbt_site2_rej_cost.load()?hbt_site2_rej_cost_nanoum.load()*1e-9/hbt_site2_rej_cost.load():0.0,hbt_site2_rej_guard.load(),hbt_site2_rej_hf.load());
    if(hbtSiteTc()) printf("    [hbt-site-tc] searches=%llu site_choice_changed=%llu nets_changed=%zu mean_dcost_um=%.6g max_dcost_um=%.6g\n",
        hbt_site_searches.load(),hbt_site_changed.load(),hbt_site_nets.size(),
        hbt_site_dcost_n.load()?hbt_site_dcost_sum_nano.load()*1e-9/hbt_site_dcost_n.load():0.0,hbt_site_dcost_max_nano.load()*1e-9);
    if(mazeShare()) printf("    [grouped-maze-share] borrowed=%d pairs=%d/%d rounds=%d\n",
                           maze_borrowed,m.excursion_pairs,excursion_budget_pairs,maze_rounds);
    if(reconsiderSharing()) printf("    [grouped-share-reconsider] compared=%llu withdrawn=%llu remaining_pairs=%d\n",
        (unsigned long long)m.reconsidered_pairs,(unsigned long long)m.withdrawn_pairs,m.excursion_pairs);
    dumpGroupedTrees(m,trees,"before_publish");
    if(before_publish) before_publish(m,trees);
    dumpGroupedTrees(m,trees,"after_publish_callback");
    recordGroupedStage("grouped",trees);
    auditGroupedStage(resource_audit,"grouped",m,trees);
    reportInitialLogicalFinal(m,trees);
    int published=0;
    for(int id=0;id<NET_NUM;++id) if(GROUPED_ROUTE_READY[id]) {
        if(publish(m,id,trees[id])) ++published;
        else {
            if(initialTimingLocked(id))
                throw std::runtime_error("locked initial route has no liftable hybrid handoff: net="+
                                         std::to_string(id));
            GROUPED_ROUTE_READY[id]=0;
            if(nets[id].initial_grouped_handoff_ready) {
                m.add(m.usage(id,trees[id]),-1);
                if(materialize_deferred(id,fallback_publish,"publish")) add_materialized_background(id,true);
            }
        }
    }
    std::vector<double> of(m.G,0.0);
    auto count=[&](const std::vector<hc::PlanarResource>& rr,hc::ResourceKind kind) {
        for(int i=0;i<(int)rr.size();++i) {
            const int g=m.group({kind,i});
            if(g<0) {
                if(rr[i].capacity!=0.0 || rr[i].demand!=0.0)
                    throw std::runtime_error("invalid Pin3D level acquired supply or demand");
                continue;
            }
            of[g]+=std::max(0.0,rr[i].demand-rr[i].capacity);
        }
    };
    count(m.resources.horizontal,hc::ResourceKind::Horizontal);count(m.resources.vertical,hc::ResourceKind::Vertical);
    for(int g=0;g<m.G;++g) printf("    [grouped-overflow] group=%d of=%.6f\n",g,of[g]);
    // Probe B (todo section 11, problem 1): the grouped column prediction in
    // the dump_demand_file record format (layer -1, dir 0 = horizontal).
    if(const char* dir=std::getenv("MYGR_PROBE_DEMAND_DIR"); dir && *dir) {
        if(FILE* f=std::fopen((std::string(dir)+"/grouped.bin").c_str(),"wb")) {
            struct { int16_t l,x,y; int8_t die,dir; float dem,cap; } rec;
            for(int die=0;die<2;++die) for(int x=0;x<X;++x) for(int y=0;y<Y;++y) for(int d=0;d<2;++d) {
                // S4: the levels of a column summed (the record stays the column).
                double dem=0,cap=0;bool found=false;
                for(int lv=0;lv<m.levels;++lv) {
                    const int i=d==0?m.resources.horizontalIndex(die,x,y,lv):m.resources.verticalIndex(die,x,y,lv);
                    if(i<0) continue;found=true;
                    const auto& r=d==0?m.resources.horizontal[i]:m.resources.vertical[i];dem+=r.demand;cap+=r.capacity;
                }
                if(!found || (dem<=0.0 && cap<=0.0)) continue;
                rec.l=-1;rec.x=(int16_t)x;rec.y=(int16_t)y;rec.die=(int8_t)die;rec.dir=(int8_t)d;
                rec.dem=(float)dem;rec.cap=(float)cap;std::fwrite(&rec,sizeof(rec),1,f);
            }
            std::fclose(f);
        }
    }
    printf("[%5.1f] [grouped-search] pattern_changes=%d maze_tried=%d maze_accepted=%d maze_sec=%.6f handoff_sec=%.6f published=%d fallback=%d final_group_of=%.6f total_sec=%.6f\n",
        elapsed_time(),changed,maze_tried,maze_accepted,maze_end-maze_begin,elapsed_time()-maze_end,published,NET_NUM-published,m.resources.totalOverflow(),elapsed_time()-begin);
    printf("    [grouped-typed-handoff] schema=1 typed_inputs=%d typed_loaded=%d deferred_materializations=%d fallback_load=%d fallback_projection=%d fallback_publish=%d background_refreshed=%d background_unrepresented=%d fallback_seconds=%.6f geometry=retained_selected_graph layer_feedback=deferred_once\n",
        typed_inputs,typed_loaded,deferred_materializations,fallback_load,
        fallback_projection,fallback_publish,background_refreshed,background_unrepresented,fallback_seconds);
    printf("[%5.1f] [grouped-home-gate] mazeBothHome=%d work_skip=%lld work_skip_eligible=%lld share_skip=%lld share_skip_eligible=%lld (counts over all rounds; eligible = passes every other condition)\n",
        elapsed_time(),(int)mazeBothHome(),hg_work_skip.load(),hg_work_skip_elig.load(),hg_share_skip.load(),hg_share_skip_elig.load());fflush(stdout);
    if(probeSubset() && subsetDie()) {  // report-only: per-net gate counters (net1194 + top-20 nets by sinks) and a global sum
        const auto& tab=subsetProbeTab();SubsetProbe g;int nn=0;
        std::vector<std::pair<int,int>> bysinks;
        for(int id=0;id<(int)tab.size();++id) {
            const auto& t=tab[id];
            g.skipped_has_portal+=t.skipped_has_portal;g.root_off_home_die+=t.root_off_home_die;g.cuts0+=t.cuts0;g.cand+=t.cand;g.rej_canon+=t.rej_canon;g.rej_repair+=t.rej_repair;g.rej_eval+=t.rej_eval;g.rej_guard+=t.rej_guard;g.rej_hf+=t.rej_hf;g.rej_dens+=t.rej_dens;g.acc+=t.acc;g.tried+=t.tried;
            if(nets[id].original_net_id>=0) {++nn;bysinks.push_back({-(int)db::nets[nets[id].original_net_id].pin_names.size(),id});}
        }
        std::sort(bysinks.begin(),bysinks.end());
        auto line=[&](int id) {
            const auto& t=tab[id];const int o=nets[id].original_net_id;
            printf("[probe-subset] net=%s id=%d sinks=%d has_portal_now=%d tried=%d skipped_has_portal=%d root_off_home_die=%d cuts0=%d candidates_generated=%d rejected_canon=%d rejected_repairCost=%d rejected_evaluate=%d rejected_guardOk=%d rejected_hfShareOk=%d rejected_dens=%d accepted=%d\n",
                db::nets[o].name.c_str(),id,(int)db::nets[o].pin_names.size()-1,(int)hasPortal(trees[id]),t.tried,t.skipped_has_portal,t.root_off_home_die,t.cuts0,t.cand,t.rej_canon,t.rej_repair,t.rej_eval,t.rej_guard,t.rej_hf,t.rej_dens,t.acc);
        };
        std::vector<int> shown;
        for(int id=0;id<(int)tab.size();++id) if(nets[id].original_net_id>=0 && db::nets[nets[id].original_net_id].name=="net1194") {line(id);shown.push_back(id);}
        for(size_t k=0;k<bysinks.size() && k<20;++k) if(std::find(shown.begin(),shown.end(),bysinks[k].second)==shown.end()) line(bysinks[k].second);
        printf("[probe-subset] GLOBAL nets=%d tried=%d skipped_has_portal=%d root_off_home_die=%d cuts0=%d candidates_generated=%d rejected_canon=%d rejected_repairCost=%d rejected_evaluate=%d rejected_guardOk=%d rejected_hfShareOk=%d rejected_dens=%d accepted=%d\n",
            nn,g.tried,g.skipped_has_portal,g.root_off_home_die,g.cuts0,g.cand,g.rej_canon,g.rej_repair,g.rej_eval,g.rej_guard,g.rej_hf,g.rej_dens,g.acc);
    }
    if(subsetOfCheck()) {auto& c=subsetOfCnt();printf("[subset-of] checked=%ld rejected_of=%ld accepted=%ld\n",c.checked.load(),c.rejected.load(),c.accepted.load());fflush(stdout);}
    if(splitInline()) {
        auto& c=splitInlineCnt();
        for(int i=0;i<2;++i) {const double n=c.cand[i]?(double)c.cand[i]:1.0;
            printf("[split-inline] stage=%s cand=%ld cand_net1194=%ld chosen=%ld dj_timing_um=%.4f dj_nt_um=%.4f model_i_dTNS_ps=nan(stage has no subtree term)\n",
                i==0?"pattern":"maze",c.cand[i].load(),c.net1194_cand[i].load(),c.chosen[i].load(),c.tim_nano[i].load()*1e-9/n,c.nt_nano[i].load()*1e-9/n);}
        if(splitInlineSub()) {auto& sc=splitInlineSubCnt();const double nc=sc.cand?(double)sc.cand:1.0,nh=sc.chosen?(double)sc.chosen:1.0;
            printf("[split-inline] stage=subset-die cand=%ld chosen=%ld chosen_dj_sub_neg=%ld dj_sub_um(cand mean)=%.4f dj_sub_um(chosen mean)=%.4f model_i_dTNS_ps(chosen sum)=%.4f src=grouped_rc_loss(drtSplitElmore not available here) AGREE=%.3f\n",
                sc.cand.load(),sc.chosen.load(),sc.chosen_neg.load(),sc.dj_cand_nano.load()*1e-9/nc,sc.dj_chosen_nano.load()*1e-9/nh,sc.dtns_chosen_nano.load()*1e-9,(double)sc.chosen_neg.load()/nh);}
        fflush(stdout);
    }
    if(probeRepairCost() && subsetDie()) {
        auto& g=repairProbeG();const double n=g.n?(double)g.n:1.0;
        printf("[probe-repaircost] GLOBAL rejected_repairCost_n=%ld mean_timing_term=%.4f mean_wire_term=%.4f mean_hbt_term=%.4f mean_cong_term=%.4f mean_via_term=%.4f mean_dsink_sum_ps=%.4f mean_dsink_max_ps=%.4f units=um(terms);ps(dsink)\n",
            g.n,g.t/n,g.w/n,g.h/n,g.c/n,g.v/n,g.ds/n,g.dm/n);
    }
    timing::timingOwner().probeTraj("grouped_maze",nullptr,std::nan(""),m.resources.totalOverflow(),std::nan(""));  // PT probe
    probe_grouped_loss("grouped_maze");probe_pr("grouped_maze");probe_hbt_cluster("grouped_maze");probe_detour("grouped_maze");
    if(probeShareWhy()) {
        // F122/V9 report only. Per overflowed die-0 planar edge: take the strongest outcome over the share-eligible nets crossing it,
        // re-running the maze's own offer path (excursionSearch + levelize + evaluate + repairCost + guardOk) on the final ledger.
        // ok > guard > priced_out > infeasible > no_offer; ok = would be accepted now (blocked only by share_allowed/budget).
        // The ledger is temporarily edited (add -1/+1) and restored.
        int n_edges=0,no_offer=0,priced=0,guard=0,infeas=0,ok=0;
        std::vector<std::vector<int>> pon_h(m.resources.horizontal.size()),pon_v(m.resources.vertical.size());
        for(int id=0;id<NET_NUM;++id) {
            const auto& t=trees[id];
            if(!GROUPED_ROUTE_READY[id] || hasPortal(t) || t.home_die!=0 || !graph::contest_single_die_metal_sharing_net_cpu(id) ||
               !nets[id].selected_hbt_edges.empty() ||
               (nets[id].original_net_id>=0 && nets[id].original_net_id<(int)m.clock_nets.size() && m.clock_nets[nets[id].original_net_id])) continue;
            for(const auto& [r,v]:m.usage(id,t)) {
                if(r.kind==hc::ResourceKind::Horizontal && r.index>=0 && r.index<(int)pon_h.size()) pon_h[r.index].push_back(id);
                else if(r.kind==hc::ResourceKind::Vertical && r.index>=0 && r.index<(int)pon_v.size()) pon_v[r.index].push_back(id);
            }
        }
        for(int kind=0;kind<2;++kind) {
            const int n=kind==0?(int)m.resources.horizontal.size():(int)m.resources.vertical.size();
            for(int i=0;i<n;++i) {
                Ref r;r.kind=kind==0?hc::ResourceKind::Horizontal:hc::ResourceKind::Vertical;r.index=i;
                if(m.resources.planarDie(r)!=0 || m.resources.demand(r)-m.resources.capacity(r)<=1e-9) continue;
                ++n_edges;
                int best=0;  // 0 no_offer, 1 infeasible, 2 priced_out, 3 guard, 4 ok
                for(int id:(kind==0?pon_h[i]:pon_v[i])) {
                    auto& old=trees[id];const auto use=m.usage(id,old);m.add(use,-1);
                    const auto now=evaluate(m,id,old);
                    int got=1;
                    for(int e=0;e<(int)old.edges.size();++e) {
                        bool on=false;for(const auto& s2:old.edges[e].path.steps) if(s2.resource.kind==r.kind && s2.resource.index==r.index) {on=true;break;}
                        if(!on) continue;
                        Tree lifted;
                        if(!excursionSearch(m,id,old,e,now,lifted) || !levelize(m,id,lifted,now)) continue;
                        const auto cand=evaluate(m,id,lifted);
                        if(!(cand.valid && cand.cost<(now.valid?now.cost:std::numeric_limits<double>::infinity())-1e-8)) {got=std::max(got,2);continue;}
                        if(!(!now.valid || repairCost(cand)<repairCost(now)-1e-8)) {got=std::max(got,2);continue;}
                        got=std::max(got,guardOk(id,cand)?4:3);
                    }
                    m.add(use,1);
                    best=std::max(best,got);
                }
                ++(best==0?no_offer:best==1?infeas:best==2?priced:best==3?guard:ok);
            }
        }
        printf("    [probe-share-why] stage=grouped_maze edges=%d no_offer=%d priced_out=%d guard=%d infeasible=%d ok_blocked_by_quota_or_budget=%d\n",n_edges,no_offer,priced,guard,infeas,ok);fflush(stdout);
    }
    if(repairGuard()) printf("    [grouped-guard] rejects=%ld\n",guard_rejects.load());
    if(hfGuard() && repairGuard()) {int hf=0;for(int id=0;id<NET_NUM;++id) if(nets[id].pins.size()>=100 && id<(int)guard_ref_ps.size() && !guard_ref_ps[id].empty()) ++hf;
        printf("    [hf-guard] nets=%d rejects=%ld\n",hf,hf_rejects.load());}
    grouped_phase=0;
    // Runtime plan R0.6: hash of the grouped result (trees in net order, the
    // published flags and the excursion count) so a grouped-stage change can
    // be checked for exactness without running the later stages.
    {
        unsigned long long h=1469598103934665603ULL;
        auto mix=[&](long long v){for(int b=0;b<8;++b){h^=(unsigned long long)((v>>(8*b))&0xff);h*=1099511628211ULL;}};
        for(int id=0;id<NET_NUM;++id) {
            mix(id);mix(GROUPED_ROUTE_READY[id]);const Tree& t=trees[id];mix(t.home_die);
            for(const auto& n:t.nodes) {mix(n.vertex.die);mix(n.vertex.point.x);mix(n.vertex.point.y);mix(n.required);}
            for(const auto& e:t.edges) {mix(e.first);mix(e.second);
                for(const auto& st:e.path.steps) {mix((int)st.resource.kind);mix(st.resource.index);}}
        }
        mix(m.excursion_pairs);
        printf("    [grouped-hash] hash=%016llx\n",h);
    }
    fflush(stdout);
}
} // namespace f3dgr::grouped_route
