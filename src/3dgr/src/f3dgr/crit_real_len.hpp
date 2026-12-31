#pragma once
// MYGR_CRIT_REAL_LEN=1 (default off: critRealLen()==false, no table is built, searchPrice is bit-identical).
// Real-length wire cost for timing-critical nets only (notes/today_coreflow_math_1029.md section C; user spec
// materials/kb/01_longtexts/2026-10-29_1858: whole-net Elmore sensitivities).
//
// Geometry [um]: grouped Model::length(a,b) is the GCell-centre metric |xc_b-xc_a|+|yc_b-yc_a| (um).  A real pin sits at
// centre + o, o = (ox,oy) um (pin reference point from the adapter footprint minus the GCell centre, both local DBU / def_unit).
// For one planar unit edge (a -> b = a+1 along axis k) the real wire length is
//   pin in a:  (c_b - c_a) - o_k(a)      pin in b:  (c_b - c_a) + o_k(b)
// so corr_um(edge) = -o_k(first) [if net has a pin in first] + o_k(second) [if net has a pin in second].
// A path passing straight through a pin GCell gets -o_k + o_k = 0 (pitch in between, as specified); only end segments move.
// Not modelled (limits): the orthogonal offset |o_perp| (stub from the pin row/column to the wire), via stacks, DRT detour,
// pins of the same net on different dies sharing (x,y) (keyed by net,x,y only), and nets with both pins in one GCell (no edges).
//
// Weight [dimensionless]: the caller multiplies (length_um + corr_um) by (1 + timing_price), timing_price = timing_um_per_ps [um/ps]
// * (ps_per_ohm*r [ps/ohm * ohm/um] + ps_per_ff*c [ps/fF * fF/um]) = timing_um_per_ps * dE/dL, i.e. the net's whole-net Elmore
// sensitivity (dE/dR_e, dE/dC_e with B_e folded in by evaluate()) from the latest STA refresh (MYGR_STA_AFTER_L).  Result in um of J.
// Critical set: td::palaTiming().nets[o].active && sum_s w_s > 0 (w_s: ps of loss per ps of Elmore), refreshed by critRealLenSetCrit().
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>
#include "td_pala.hpp"

namespace f3dgr::crit_real_len {

// MYGR_CRIT_REALLEN=1 (10-29 gap action 3, default off; notes/gap_reallen_sta_1029.md): implies the pin-offset table above and
// restricts the critical set to the top MYGR_CRIT_REALLEN_TOPN (default 5, [H] same N as S1/GREPAIR) nets by sum_s w_s; for those
// nets searchPrice also replaces the group-average wire price by the exact per-edge Elmore price of the frozen tree
// (Evaluation::rc_prices: ps/ohm x ohm/um + ps/fF x fF/um of that edge's group, downstream cap at that position).
inline bool reallen() {
    static const bool on=[]{const char* e=std::getenv("MYGR_CRIT_REALLEN");return e && std::atoi(e)!=0;}();
    return on;
}
inline int reallenTopN() {
    static const int n=[]{const char* e=std::getenv("MYGR_CRIT_REALLEN_TOPN");return e && *e ? std::max(1,std::atoi(e)) : 5;}();
    return n;
}
inline bool enabled() {
    static const bool on=[]{const char* e=std::getenv("MYGR_CRIT_REAL_LEN");return (e && std::atoi(e)!=0) || reallen();}();
    return on;
}
// MYGR_CRIT_REALLEN_CONN=1 (default off, needs CRIT_REALLEN; notes/investigate/change3_cost_1030.md): a critical net's local sparse
// search prices EVERY edge and every turn with the cut connection's exact RcPrice, off-tree edges included (existing connection_price path).
inline bool conn() {
    static const bool on=[]{const char* e=std::getenv("MYGR_CRIT_REALLEN_CONN");return e && std::atoi(e)!=0;}();
    return on && reallen();
}
// MYGR_CRIT_REALLEN_J=1 (default off, needs CRIT_REALLEN): the end-segment correction also enters J in evaluate(), which is the only
// price the unified pattern repair reads ([grouped-search-prices] family=unified_pattern requests=0).
inline bool inJ() {
    static const bool on=[]{const char* e=std::getenv("MYGR_CRIT_REALLEN_J");return e && std::atoi(e)!=0;}();
    return on && reallen();
}
// MYGR_STA_AFTER_L_REROUTE=1 (default off, needs CRIT_REALLEN and a score): after the STA after L every
// critical net is offered one J-accepted re-search regardless of overflow, serial, rank order (grouped_route.hpp, before round 0 runs).
inline bool reroute() {
    static const bool on=[]{const char* e=std::getenv("MYGR_STA_AFTER_L_REROUTE");return e && std::atoi(e)!=0;}();
    return on && reallen();
}
// MYGR_STA_AFTER_L_REROUTE_MAXPINS=N (default 4096): units above N pins are not offered. Serial whole-net maze, and without CROSS the
// 21405-sink reset net can be top-N. Data nets stop at 704 pins on bp_fe, 719 on ariane136 [M, 5_1_grt.def]; 4096 = guide_keep_apply.py MAX_PINS.
inline int reroutePinCap() {
    static const int n=[]{const char* e=std::getenv("MYGR_STA_AFTER_L_REROUTE_MAXPINS");return e && *e ? std::max(1,std::atoi(e)) : 4096;}();
    return n;
}
// MYGR_CRIT_REALLEN_CROSS=theta (default unset = 0 = top-N rule): critical set = data nets ranked by netScore() with score >= theta.
// theta=1 [D]: per um of net, the timing term equals the wire term. Needs a score, so MYGR_STA_AFTER_L_DATA=1.
inline double crossTheta() {
    static const double t=[]{const char* e=std::getenv("MYGR_CRIT_REALLEN_CROSS");return e && *e ? std::max(0.0,std::atof(e)) : 0.0;}();
    return t;
}
inline std::atomic<unsigned long long>& exactEdges() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& avgEdges() {static std::atomic<unsigned long long> a{0};return a;}

struct Offset { double ox_um=0.0, oy_um=0.0; int n=0; };
inline std::unordered_map<long long,Offset>& table() {static std::unordered_map<long long,Offset> t;return t;}
inline std::vector<char>& crit() {static std::vector<char> c;return c;}       // db net -> critical
inline std::vector<char>& hasPin() {static std::vector<char> h;return h;}     // db net -> any offset known
inline std::atomic<unsigned long long>& appliedEdges() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& appliedNonzero() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& connExactCuts() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& connMissCuts() {static std::atomic<unsigned long long> a{0};return a;}
// db net -> p_n [um of J per um of wire, dimensionless]: timing_um_per_ps * data-only d(loss)/dL estimate. Written by the owner at the
// STA after L, data endpoints only, so a reset net scores 0 without any name rule. Empty = no data view yet.
inline std::vector<double>& netScore() {static std::vector<double> s;return s;}

inline long long key(int net,int x,int y) {return ((long long)net<<32) ^ ((long long)(x&0xFFFF)<<16) ^ (long long)(y&0xFFFF);}

// Build phase (serial, before routing): one call per pin reference; offsets of several references in one GCell are averaged.
inline void addPin(int net,int gx,int gy,double ox_um,double oy_um) {
    if(net<0 || !std::isfinite(ox_um) || !std::isfinite(oy_um)) return;
    auto& o=table()[key(net,gx,gy)];
    o.ox_um=(o.ox_um*o.n+ox_um)/(o.n+1);o.oy_um=(o.oy_um*o.n+oy_um)/(o.n+1);++o.n;
    if((int)hasPin().size()<=net) hasPin().resize(net+1,0);
    hasPin()[net]=1;
}
// Serial: recompute the critical set from the PALA weights (call after every timing refresh). Prints [crit-reallen].
inline void setCrit(const char* stage) {
    if(!enabled()) return;
    const auto& cfg=td::palaTiming();
    auto& c=crit();c.assign(cfg.nets.size(),0);
    int nets=0;double sum_abs=0.0;long long pins=0;
    std::vector<char> seen(cfg.nets.size(),0);
    for(std::size_t i=0;i<cfg.nets.size();++i) {
        double w=0.0;for(double x:cfg.nets[i].sink_weight) w+=x;
        c[i]=cfg.nets[i].active && w>0.0;
    }
    if(reallen()) {   // MYGR_CRIT_REALLEN: keep only the top-N by sum_s w_s (ties: lower net id)
        std::vector<std::pair<double,int>> ws;
        for(std::size_t i=0;i<cfg.nets.size();++i) if(c[i]) {double w=0.0;for(double x:cfg.nets[i].sink_weight) w+=x;ws.push_back({-w,(int)i});}
        std::sort(ws.begin(),ws.end());
        std::fill(c.begin(),c.end(),0);
        for(int k=0;k<(int)ws.size() && k<reallenTopN();++k) c[ws[k].second]=1;
        printf("    [crit-reallen-top] stage=%s top_nets=%d topn=%d w_cut=%.6g exact_edges=%llu avg_edges=%llu\n",stage,
               std::min((int)ws.size(),reallenTopN()),reallenTopN(),ws.empty()?0.0:-ws[std::min((int)ws.size(),reallenTopN())-1].first,
               exactEdges().load(),avgEdges().load());
    }
    if(reallen() && crossTheta()>0.0 && !netScore().empty()) {
        // Rank tc = (pos/|Q|)^2 over Q = {p_n>0} (CoreFlow eq.1/2, no W/Wmax); the cut is the crossover p_n >= theta, not a count.
        std::vector<std::pair<double,int>> q;
        for(std::size_t i=0;i<netScore().size() && i<c.size();++i) if(netScore()[i]>0.0) q.push_back({-netScore()[i],(int)i});
        std::sort(q.begin(),q.end());
        std::fill(c.begin(),c.end(),0);
        std::size_t kept=0;
        for(;kept<q.size() && -q[kept].first>=crossTheta();++kept) c[q[kept].second]=1;
        const double r=q.empty()?0.0:1.0-double(kept)/q.size();
        printf("    [crit-reallen-rank] stage=%s Q=%zu kept=%zu theta=%.4g tc_cut=%.6g p_top=%.6g p_median=%.6g\n",stage,q.size(),kept,crossTheta(),r*r,
               q.empty()?0.0:-q.front().first,q.empty()?0.0:-q[q.size()/2].first);
    }
    for(const auto& [k,o]:table()) {
        const int net=(int)(k>>32);
        if(net<0 || net>=(int)c.size() || !c[net]) continue;
        sum_abs+=std::fabs(o.ox_um)+std::fabs(o.oy_um);++pins;
        if(!seen[net]) {seen[net]=1;++nets;}
    }
    // mean_abs_corr_um = mean over critical-net pin GCells of |ox|+|oy| (um): the largest end-segment correction an L/Z path sees.
    printf("    [crit-reallen] stage=%s nets=%d pins=%lld mean_abs_corr_um=%.4f table_pins=%zu applied_edges=%llu applied_nonzero=%llu\n",
           stage,nets,pins,pins?sum_abs/pins:0.0,table().size(),appliedEdges().load(),appliedNonzero().load());
    fflush(stdout);
}

inline bool critical(int db_net) {
    const auto& c=crit();return db_net>=0 && db_net<(int)c.size() && c[db_net];
}

// corr_um of one planar unit edge first -> second (second = first + 1 along axis: 0 = x, 1 = y). Thread-safe read.
inline double edgeCorrUm(int db_net,int axis,int fx,int fy,int sx,int sy) {
    if(db_net<0 || db_net>=(int)hasPin().size() || !hasPin()[db_net]) return 0.0;
    const auto& t=table();double corr=0.0;
    if(const auto it=t.find(key(db_net,fx,fy));it!=t.end()) corr-=axis==0?it->second.ox_um:it->second.oy_um;
    if(const auto it=t.find(key(db_net,sx,sy));it!=t.end()) corr+=axis==0?it->second.ox_um:it->second.oy_um;
    return corr;
}

}  // namespace f3dgr::crit_real_len
