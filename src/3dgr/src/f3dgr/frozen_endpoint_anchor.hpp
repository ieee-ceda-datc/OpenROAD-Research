#pragma once
#include "calibrated_tree_cost.hpp"
#include <cstdint>
#include <optional>

namespace f3dgr::timing {
// A routing epoch owns one slot per logical unit. The reference STA graph,
// source tables, RC reference trees and calibration stay frozen for its whole
// lifetime. Route candidates and resource demand may change. This stores only
// the reference anchor, never a candidate response, cost or admission result.
class FrozenEndpointAnchor {
    int net_=-1;
    std::vector<int> terminals_;
    std::optional<CalibratedTreeAnchor> anchor_;
public:
    std::uint64_t builds=0,hits=0;
    FrozenEndpointAnchor()=default;
    FrozenEndpointAnchor(const FrozenEndpointAnchor&)=delete;
    FrozenEndpointAnchor& operator=(const FrozenEndpointAnchor&)=delete;

    template<class Builder>
    const CalibratedTreeAnchor* get(int net,const std::vector<int>& terminals,
                                   Builder&& build,const char*& reason) {
        if(anchor_ && net_==net && terminals_==terminals) {
            ++hits;reason="none";return &*anchor_;
        }
        ++builds;
        CalibratedTreeAnchor next;
        if(!build(next,reason))return nullptr;
        net_=net;terminals_=terminals;anchor_=std::move(next);
        reason="none";return &*anchor_;
    }
};
} // namespace f3dgr::timing
