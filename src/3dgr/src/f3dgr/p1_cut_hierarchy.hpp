#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace f3dgr {
struct P1CutDescriptor {
    int node=-1,parent=-1,sinks=0,x=0,y=0,root_x=0,root_y=0;
    double sink_cap_ff=0,sink_weight=0,max_sink_weight=0;
};

// A proposal domain, not a replacement electrical objective. Preserve every
// timing branch/terminal boundary, sample the intervening chains when load
// doubles or the entry moves eight GCells, and retain every zero-price side
// branch root for its source-load effect. Each returned cut still constructs
// and scores the entire net, with all loads and the actual resource fees.
inline std::vector<std::size_t> p1HierarchyCutIndices(
        const std::vector<P1CutDescriptor>& cuts,double cap_ratio=2,int stride=8) {
    const std::size_t n=cuts.size();
    std::unordered_map<int,int> index;index.reserve(n);
    for(std::size_t i=0;i<n;++i)index.emplace(cuts[i].node,int(i));
    std::vector<int> parent(n,-1),active_children(n,0);
    std::vector<double> child_weight(n,0);
    std::vector<char> positive(n,0),boundary(n,0),selected(n,0);
    for(std::size_t i=0;i<n;++i)positive[i]=cuts[i].sink_weight>0;
    for(std::size_t i=0;i<n;++i) {
        auto found=index.find(cuts[i].parent);
        if(found==index.end())continue;
        const int p=parent[i]=found->second;
        if(positive[i]) {++active_children[p];child_weight[p]+=cuts[i].sink_weight;}
    }
    for(std::size_t i=0;i<n;++i) {
        boundary[i]=positive[i] && (active_children[i]!=1 ||
            cuts[i].sink_weight-child_weight[i]>1e-9*std::max(1.,cuts[i].sink_weight));
        selected[i]=boundary[i] || (!positive[i] && (parent[i]<0 || positive[parent[i]]));
    }
    for(std::size_t i=0;i<n;++i)if(boundary[i]) {
        int last=int(i),v=parent[i];
        while(v>=0 && positive[v] && !boundary[v]) {
            const auto& c=cuts[v];const auto& a=cuts[last];
            if(c.sink_cap_ff>=cap_ratio*std::max(a.sink_cap_ff,1e-12) ||
               std::abs(c.x-a.x)+std::abs(c.y-a.y)>=stride) {
                selected[v]=1;last=v;
            }
            const int p=parent[v];
            if(p<0 || !positive[p] || boundary[p])selected[v]=1;
            v=p;
        }
    }
    std::vector<std::size_t> out;
    for(std::size_t i=0;i<n;++i)if(selected[i])out.push_back(i);
    return out; // Original cut order preserves deterministic candidate ties.
}

// Dense timing support needs compatible groups, rather than declaring every
// positive-weight sink a separate boundary. Group cuts at a similar load
// scale and physical entry region. Preserve representatives for per-load
// criticality, total criticality and short source-to-entry distance. This
// function never sees candidate J; the complete router scores its proposals.
inline std::vector<std::size_t> p1ElectricalRegionCutIndices(
        const std::vector<P1CutDescriptor>& cuts,int region_cells=32) {
    using Key=std::tuple<int,int,int>;
    std::map<Key,std::array<std::size_t,3>> groups;
    const auto density=[&](std::size_t i) {return cuts[i].sink_weight/std::max(cuts[i].sink_cap_ff,1e-12);};
    const auto distance=[&](std::size_t i) {return std::abs(cuts[i].x-cuts[i].root_x)+std::abs(cuts[i].y-cuts[i].root_y);};
    for(std::size_t i=0;i<cuts.size();++i) {
        const auto& c=cuts[i];
        const Key key{int(std::floor(std::log2(std::max(c.sink_cap_ff,1e-12)))),
                      c.x/region_cells,c.y/region_cells};
        auto [it,inserted]=groups.emplace(key,std::array<std::size_t,3>{i,i,i});
        if(inserted)continue;
        auto& r=it->second;
        if(density(i)>density(r[0]))r[0]=i;
        if(distance(i)<distance(r[1]))r[1]=i;
        if(c.sink_weight>cuts[r[2]].sink_weight)r[2]=i;
    }
    std::vector<char> chosen(cuts.size(),0);
    for(const auto& [key,reps]:groups)for(auto i:reps)chosen[i]=1;
    std::vector<std::size_t> out;
    for(std::size_t i=0;i<cuts.size();++i)if(chosen[i])out.push_back(i);
    return out;
}
} // namespace f3dgr
