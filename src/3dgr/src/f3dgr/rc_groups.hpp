#pragma once
// MYGR_RC_GROUPS=viastack (checklist f5, notes/struct_rc_groups.md; rules_1022 R3).
// Plain data, no router dependency.  Wire RC is flat per direction (official RCX,
// nangate45_3D.rules), so layers of one (die, direction) differ only by
//   (a) via-stack R/C from the die's pin-side layer (delay price of reaching the layer),
//   (b) capacity ~ 1/pitch (congestion price),
// and the partition into contiguous runs minimises the within-run variance of these
// three normalised statistics.  Route layer l = metal(l+2); via_r[l] is the cut l -> l+1.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

namespace f3dgr::rcgroups {

inline bool viastack() {
    static const bool v=[]{const char* e=std::getenv("MYGR_RC_GROUPS");return e && std::string(e)=="viastack";}();
    return v;
}

struct LayerStat {double r_stack=0,c_stack=0,cap=0;};

// Via-stack R (ohm) and C (fF) of route layer l counted from pin_layer (the die's pin-side
// route layer: lowest route layer of each die, where the router anchors pins: database.hpp first_layer_for_die): sum of the cuts between the two layers.
inline LayerStat stackOf(const std::vector<double>& via_r,const std::vector<double>& via_c,
                         int l,int pin_layer,double cap) {
    LayerStat s;s.cap=cap;
    const int lo=std::min(l,pin_layer),hi=std::max(l,pin_layer);
    for(int k=lo;k<hi;++k) {
        if(k<(int)via_r.size()) s.r_stack+=via_r[k];
        if(k<(int)via_c.size()) s.c_stack+=via_c[k];
    }
    return s;
}

// Contiguous cut of `st` (layers of one die and direction, ordered by height) into `levels`
// runs with least total within-run SSE of the range-normalised (r_stack, c_stack, cap).
// A feature with zero range contributes nothing.  Ties keep the earliest cut.
inline std::vector<int> cutLevels(const std::vector<LayerStat>& st,int levels) {
    const int n=(int)st.size();
    std::vector<int> out(n,0);
    if(levels<2 || n<levels) return out;
    if(n>64) throw std::length_error("rcgroups::cutLevels: more than 64 layers in one die/direction");
    double f[3][64];
    for(int j=0;j<3;++j) {
        double lo=1e300,hi=-1e300;
        for(int i=0;i<n;++i) {const double v=j==0?st[i].r_stack:j==1?st[i].c_stack:st[i].cap;lo=std::min(lo,v);hi=std::max(hi,v);}
        for(int i=0;i<n;++i) {const double v=j==0?st[i].r_stack:j==1?st[i].c_stack:st[i].cap;f[j][i]=hi>lo?(v-lo)/(hi-lo):0.0;}
    }
    auto sse=[&](int a,int b){double s=0;for(int j=0;j<3;++j){double m=0;for(int i=a;i<b;++i) m+=f[j][i];m/=(b-a);
        for(int i=a;i<b;++i) s+=(f[j][i]-m)*(f[j][i]-m);}return s;};
    // dp[k][i]: best cost of the first i layers in k runs
    std::vector<std::vector<double>> dp(levels+1,std::vector<double>(n+1,1e300));
    std::vector<std::vector<int>> cut(levels+1,std::vector<int>(n+1,0));
    dp[0][0]=0;
    for(int k=1;k<=levels;++k) for(int i=k;i<=n;++i) for(int a=k-1;a<i;++a) {
        if(dp[k-1][a]>=1e299) continue;
        const double c=dp[k-1][a]+sse(a,i);
        if(c<dp[k][i]-1e-12) {dp[k][i]=c;cut[k][i]=a;}
    }
    int i=n;
    for(int k=levels;k>=1;--k) {const int a=cut[k][i];for(int x=a;x<i;++x) out[x]=k-1;i=a;}
    return out;
}

}  // namespace f3dgr::rcgroups
