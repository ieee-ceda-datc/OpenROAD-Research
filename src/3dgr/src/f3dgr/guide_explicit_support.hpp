#pragma once
#include "route_rc_tree.hpp"
#include <stdexcept>

namespace f3dgr::guide_post {
// Adding a guide can suppress a native automatically generated corner bridge.
// Materialize only the original prepared intervals lost after the addition.
// An explicit input interval cannot be removed by preparation (which starts
// with its union). Thus every nonterminal pass permanently fixes at least one
// original interval; termination is bounded by the number of those intervals.
// This preserves the old prepared geometry, not its Dijkstra search tree.
struct ExplicitGuideSupport {
    std::vector<timing::DrtGuideBox> boxes;
    size_t prepared_intervals=0, materialized_intervals=0, passes=0;
};
inline ExplicitGuideSupport preservePreparedGuideSupport(
        const std::vector<timing::DrtGuideBox>& base,
        const std::vector<timing::DrtGuideBox>& additions,
        int first_layer, int last_layer) {
    using namespace timing;
    const auto before=prepareDrtGuideIntervals(base,first_layer,last_layer);
    struct Required {int L,t,lo,hi;bool explicit_input=false;};
    std::vector<Required> required;
    for(const auto& [L,tracks]:before)
        for(const auto& [t,ranges]:tracks)
            for(auto [a,b]:ranges.iv)required.push_back({L,t,a,b});
    ExplicitGuideSupport out;
    out.prepared_intervals=required.size();out.boxes=base;
    out.boxes.insert(out.boxes.end(),additions.begin(),additions.end());
    for(;;){
        const auto after=prepareDrtGuideIntervals(out.boxes,first_layer,last_layer);
        bool changed=false;++out.passes;
        for(auto& r:required){
            bool covered=false;auto layer=after.find(r.L);
            if(layer!=after.end()){
                auto track=layer->second.find(r.t);
                if(track!=layer->second.end()){
                    const auto& ranges=track->second.iv;
                    auto it=std::lower_bound(ranges.begin(),ranges.end(),r.lo,
                        [](const auto& interval,int x){return interval.second<x;});
                    covered=it!=ranges.end()&&it->first<=r.lo&&it->second>=r.hi;
                }
            }
            if(covered)continue;
            if(r.explicit_input)throw std::logic_error("guide preparation removed an explicit interval");
            out.boxes.push_back(drt_guide_detail::isH(r.L)
                ?DrtGuideBox{r.L,r.lo,r.t,r.hi,r.t}:DrtGuideBox{r.L,r.t,r.lo,r.t,r.hi});
            r.explicit_input=true;++out.materialized_intervals;changed=true;
        }
        if(!changed)return out;
    }
}
} // namespace f3dgr::guide_post
