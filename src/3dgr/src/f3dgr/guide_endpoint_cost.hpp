#pragma once

#include "calibrated_tree_cost.hpp"
#include "fast_timer.hpp"
#include "guide_refinement_types.hpp"
#include <memory>
#include <unordered_map>

namespace f3dgr::timing {
inline std::string guideEndpointPinName(std::string name) {
    name.erase(std::remove(name.begin(),name.end(),'\\'),name.end());
    return name;
}

// A guide plan outlives the embedded router. Own both the source tables and
// anchor here; never retain TimingOwner, db arrays or original model pointers.
// One timer snapshot is shared by serial probes, whose trials always roll back.
inline guide::EndpointProbe makeGuideEndpointProbe(
        const CalibratedTreeAnchor& reference,
        const std::vector<std::string>& pin_names,int driver_pin,
        std::shared_ptr<FastTimer> timer,TimingLossConfig loss) {
    if(!reference.models || !timer || driver_pin<0 || driver_pin>=int(pin_names.size()))
        throw std::invalid_argument("guide endpoint probe: invalid reference");
    struct Context {
        std::vector<ceff::DriverArc> models;
        CalibratedTreeAnchor anchor;
        std::unordered_map<std::string,int> pins;
        int driver=-1;
    };
    auto context=std::make_shared<Context>();
    context->models=*reference.models;
    context->anchor=reference;
    context->anchor.models=&context->models;
    context->driver=driver_pin;
    for(int p=0;p<int(pin_names.size());++p)
        if(!context->pins.emplace(guideEndpointPinName(pin_names[p]),p).second)
            throw std::invalid_argument("guide endpoint probe: duplicate reference pin");
    return [context,timer,loss](const RouteRcTree& before,const RouteRcTree& after,
                              const std::vector<std::string>& names) {
        guide::EndpointDiagnostic result;
        const auto invalid=[&](const char* reason) {result.reason=reason;return result;};
        if(names.size()!=context->pins.size() || before.pin_node.size()!=names.size() ||
           after.pin_node.size()!=names.size()) return invalid("pin_count");
        std::vector<int> permutation(names.size(),-1);
        for(int p=0;p<int(names.size());++p) {
            auto found=context->pins.find(guideEndpointPinName(names[p]));
            if(found==context->pins.end() || permutation[found->second]>=0)
                return invalid("pin_identity");
            permutation[found->second]=p;
        }
        if(before.driver_pin!=permutation[context->driver] ||
           after.driver_pin!=permutation[context->driver]) return invalid("driver_identity");
        const auto reorder=[&](const RouteRcTree& input) {
            auto tree=input;
            for(int p=0;p<int(permutation.size());++p) tree.pin_node[p]=input.pin_node[permutation[p]];
            tree.driver_pin=context->driver;
            return tree;
        };
        for(const auto* tree:{&before,&after}) for(int p:tree->pin_node)
            if(p<0 || p>=int(tree->nodes.size())) return invalid("unreachable_pin");
        const auto left=calibratedTreeArcImage(context->anchor,reorder(before));
        const auto right=calibratedTreeArcImage(context->anchor,reorder(after));
        if(!left.valid || !right.valid) return invalid("candidate_response");
        result.loss_delta_ps=timer->counterfactualLossDelta(left.delays,right.delays,loss);
        result.reason=std::isfinite(result.loss_delta_ps)?"none":"nonfinite_loss";
        return result;
    };
}
} // namespace f3dgr::timing
