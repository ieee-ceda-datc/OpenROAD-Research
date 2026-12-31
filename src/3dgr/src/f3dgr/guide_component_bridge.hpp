#pragma once
#include "guide_post_core.hpp"
#include "guide_explicit_support.hpp"

namespace f3dgr::guide_post {
struct GuideComponentBridge {
    bool complete=false, changed=false;
    size_t terminal_components=0, projected_sites=0, candidates=0,
           selected=0, materialized_supports=0;
    std::vector<Box> boxes;
};
// Propose short preferred-direction links between terminal-bearing components
// of the native first-stage graph. Project existing cells onto the same or an
// adjacent routing layer, enumerate neighboring component sites on each track,
// then form a deterministic spanning forest. The caller supplies resource
// legality; this is a connectivity heuristic, not an optimal timing solver.
// No names, benchmark dimensions or privileged endpoint coordinates are used.
template<class Allowed>
GuideComponentBridge bridgeGuideComponents(const std::vector<Box>& base,
                                           const Pins& pins,int lo,int hi,
                                           Allowed allowed) {
    GuideComponentBridge out;out.boxes=base;
    Components c;std::vector<Box> unused;
    if(!kept_rects_stage(base,pins,lo,hi,unused,true,&c))return out;
    for(const auto& p:c.covered)if(p.empty())return out;
    for(const auto& g:c.groups)out.terminal_components+=!g.empty();
    if(out.terminal_components<=1){out.complete=true;return out;}
    // (layer, track, along, component, source layer), sorted geometry order.
    std::vector<std::array<int,5>> sites;sites.reserve(3*c.cells.size());
    for(auto [cell,id]:c.cells)if(!c.groups[id].empty())
        for(int L:{cell[2]-2,cell[2],cell[2]+2})if(L>=std::max(lo,4)&&L<=hi)
            sites.push_back({L,horizontal(L)?cell[1]:cell[0],
                               horizontal(L)?cell[0]:cell[1],id,cell[2]});
    std::sort(sites.begin(),sites.end());sites.erase(std::unique(sites.begin(),sites.end()),sites.end());
    out.projected_sites=sites.size();
    struct Edge{int length,via,a,b;Box box;};std::vector<Edge> edges;
    for(size_t i=1;i<sites.size();++i){auto a=sites[i-1],b=sites[i];
        if(a[0]!=b[0]||a[1]!=b[1]||a[3]==b[3])continue;
        int L=a[0],t=a[1];const Box box=horizontal(L)?Box{L,a[2],t,b[2],t}:Box{L,t,a[2],t,b[2]};
        ++out.candidates;if(!allowed(box))continue;
        edges.push_back({b[2]-a[2],(a[4]!=L)+(b[4]!=L),a[3],b[3],box});
    }
    auto order=[](const Edge& e){return std::tuple{e.length,e.via,-e.box.L,
        e.box.x1,e.box.y1,e.box.x2,e.box.y2,e.a,e.b};};
    std::sort(edges.begin(),edges.end(),[&](auto& a,auto& b){return order(a)<order(b);});
    std::vector<int> parent(c.groups.size());std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int a){while(a!=parent[a]){parent[a]=parent[parent[a]];a=parent[a];}return a;};
    std::vector<Box> additions;
    for(const auto& e:edges){int a=root(e.a),b=root(e.b);if(a==b)continue;
        parent[a]=b;additions.push_back(e.box);}
    out.selected=additions.size();
    if(out.selected+1!=out.terminal_components)return out;
    auto supported=preservePreparedGuideSupport(base,additions,lo,hi);
    // The closure can materialize additional intervals; these also require
    // the caller's resource check. A failure publishes no partial rewrite.
    for(size_t i=base.size();i<supported.boxes.size();++i)
        if(!allowed(supported.boxes[i]))return out;
    unused.clear();
    if(!kept_rects_stage(supported.boxes,pins,lo,hi,unused,true))return out;
    out.materialized_supports=supported.materialized_intervals;
    out.boxes=std::move(supported.boxes);out.complete=out.changed=true;
    return out;
}
} // namespace f3dgr::guide_post
