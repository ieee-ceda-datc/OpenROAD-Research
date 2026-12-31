#pragma once

// Included inside grouped_route after timing_owner.hpp. This policy consumes
// the existing refreshed electrical image; it performs no timing propagation.
// The input arrays use problem-terminal order, while pin names use db order.
template<class ElectricalInput, class PinIdentity, class PinNames, class ReverseWeights>
inline bool sharedDataEndpointInfluence(const ElectricalInput& input,
        const PinIdentity& identity,const PinNames& names,const ReverseWeights& reverse,
        bool constrained_source,double* influence=nullptr) {
    if(influence) *influence=0;
    if(!constrained_source || !input.valid || input.clock || !input.driver_ceff ||
       input.driver_terminal<0 || input.driver_terminal>=int(input.cap_ff.size()) ||
       input.cap_ff.size()<101 || input.cap_ff.size()>4096 ||
       input.mapped.size()!=input.cap_ff.size() ||
       identity.problem_to_db.size()!=input.cap_ff.size() ||
       reverse.sink_terminal.size()!=reverse.sink_weight.size()) return false;
    ::f3dgr::guide::CandidateFeatures features(
        ::f3dgr::guide::sharedBranchGroupEnabled());
    features.loads=input.cap_ff.size()-1;
    for(std::size_t s=0;s<reverse.sink_terminal.size();++s) {
        const int terminal=reverse.sink_terminal[s];
        if(terminal<0 || terminal>=int(input.cap_ff.size())) return false;
        if(terminal==input.driver_terminal) continue;
        const int db_pin=identity.problem_to_db[terminal];
        if(db_pin<0 || db_pin>=int(names.size())) return false;
        const double weight=input.mapped[terminal]?reverse.sink_weight[s]:0.0;
        // Positive reverse influence is produced by the constrained endpoint
        // loss. Unmapped/unconstrained loads still count in the real fanout.
        if(!std::isfinite(weight) || weight<=0) continue;
        features.addWeight(weight);
        const auto& name=names[db_pin];
        const auto tail=name.substr(name.rfind('/')+1);
        features.constrained_recovery+=tail=="RN" || tail=="SN";
    }
    if(!features.sharedData()) return false;
    if(influence) *influence=features.endpoint_weight;
    return true;
}
