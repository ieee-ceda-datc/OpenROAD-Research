#pragma once
#include "routing_flow.hpp"
#include <cmath>
#include <cstdlib>
#include <cstring>

namespace f3dgr::search_budget {
// A timing3d mainline search-domain policy. Electrical acceptance and resource
// legality are deliberately outside this policy and are never bypassed.
inline bool enabled() {
    const char* value=std::getenv("MYGR_SELECTIVE_ROUTING");
    return value ? std::strcmp(value,"1")==0 : routing_flow::timing3d();
}
struct Budget {
    bool rich=true;
    bool ancestor_refinement=true;
    int topology_sweeps=2;
    int hbt_sweeps=2;
    int pattern_offset=3;
    bool three_bend=true;
};
inline Budget choose(bool selective,double criticality,int sinks,int mandatory_hbts,
                     bool timing_known=true) {
    Budget b;
    // Missing inputs keep the full domain. High-fanout and native cross-die
    // components also retain it: one branch's importance is not sufficient
    // to bound their complete driver/load response.
    b.rich=!selective || !timing_known || !std::isfinite(criticality) ||
           criticality>=0.5 || sinks>=200 || mandatory_hbts>0;
    if(!b.rich) {
        b.ancestor_refinement=false;
        b.topology_sweeps=1;
        b.pattern_offset=1;
        b.three_bend=false;
    }
    return b;
}
} // namespace f3dgr::search_budget

// Q2-M2 (notes/struct_share_gate.md): MYGR_SHARE_EXACT_GATE=1 re-judges every
// committed metal-sharing excursion after physical LA with the exact gate
// (timing_owner reference_validate, the same J as the DP and M2) and gives back
// the shares whose exact dJ > 0.  Off: unchanged.
namespace f3dgr::share_gate {
inline bool enabled() {
    static const bool on=[]{const char* e=std::getenv("MYGR_SHARE_EXACT_GATE");return e && std::atoi(e)!=0;}();
    return on;
}
// dj_revert = exact J change (um) of giving the share back.  Revert iff it falls
// strictly (share had exact dJ = -dj_revert > 0; 1e-9 um as validatePublishedTiming).
inline bool reverts(double dj_revert) {return std::isfinite(dj_revert) && dj_revert<-1e-9;}
struct Stats {
    int checked=0,reverted=0,skipped=0;double dj_sum=0.0;  // dj_sum = sum of exact dJ_share (um) of reverted shares
    void note(bool rev,double dj_revert) {++checked;if(rev){++reverted;dj_sum+=-dj_revert;}}
};
} // namespace f3dgr::share_gate
