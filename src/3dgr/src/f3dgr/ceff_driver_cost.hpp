#pragma once

#include "ceff.hpp"
#include "ceff_driver_table.hpp"
#include "route_rc_tree.hpp"
#include <cstdlib>

namespace f3dgr::ceff {

// One reduction at the real source of the complete tree, including every
// ordinary via and HBT pi edge. RcNode::pin_c_ff already aggregates colocated
// real pins; c_down_ff must not be added a second time.
inline Moments routeMoments(const timing::RouteRcTree& tree) {
    const std::size_t size=tree.nodes.size();
    if (size==0) return {};
    // RouteRcTree already stores parent-before-child order. Reduce directly
    // instead of copying five arrays, allocating an order mask, then reducing
    // the identical tree again in rootMoments. Keep its validation and exact
    // reverse-node arithmetic order, including the ohm -> kohm conversion.
    std::vector<Moments> y(size);
    int roots=0, root=-1;
    for (std::size_t i=0;i<size;++i) {
        const auto& node=tree.nodes[i];
        const double r=1e-3*node.r_ohm;
        if (!std::isfinite(node.pin_c_ff) || node.pin_c_ff<0.0 ||
            !std::isfinite(r) || r<0.0 || !std::isfinite(node.c_ff) || node.c_ff<0.0)
            throw std::invalid_argument("Ceff moments: invalid node, order, or RC");
        if (node.parent==-1) {++roots;root=static_cast<int>(i);}
        else if (node.parent<0 || static_cast<std::size_t>(node.parent)>=i)
            throw std::invalid_argument("Ceff moments: parent must precede child");
        y[i].y1=node.pin_c_ff;
    }
    if (roots!=1) throw std::invalid_argument("Ceff moments: expected one root");
    for (std::size_t i=size;i-- >0;) {
        const auto& node=tree.nodes[i];
        if (node.parent<0) continue;
        Moments m=y[i];m.y1+=0.5*node.c_ff;
        const double r=1e-3*node.r_ohm;
        Moments u;
        u.y1=m.y1;u.y2=m.y2-r*m.y1*m.y1;
        u.y3=m.y3-2.0*r*m.y1*m.y2+r*r*m.y1*m.y1*m.y1;
        auto& parent=y[node.parent];
        parent.y1+=u.y1+0.5*node.c_ff;parent.y2+=u.y2;parent.y3+=u.y3;
    }
    const auto result=y[root];
    if (!std::isfinite(result.y1) || !std::isfinite(result.y2) || !std::isfinite(result.y3))
        throw std::overflow_error("Ceff moments: RC moments overflow");
    return result;
}

struct DriverCost {
    Result response;
    bool valid = false;
    double loss_ps = 0.0;
    double output_slew_ps = 0.0;
    int input_rf = -1;
    int output_rf = -1;
    int arc_index = -1;
    int transition_index = -1;
    bool solve_attempted = false;
    int reference_dominated_failures = 0;
    const char* failure_reason = "none";
};

inline bool referenceDominatedRfEnabled() {
    static const bool enabled=[] {
        const char* value=std::getenv("MYGR_CEFF_REFERENCE_DOMINATED_RF");
        return value && std::atoi(value)!=0;
    }();
    return enabled;
}

// A local Liberty driver model and frozen loss prices, reused for both trees
// of one net. The old model-G slew/load contribution is removed by the caller
// from delay_load_price before adding the downstream slew term here.
inline DriverCost driverCost(const timing::RouteRcTree& tree,
                             const DriverLin& model,
                             double delay_load_price,
                             double slew_price = 0.0) {
    DriverCost out;
    if (tree.nodes.empty()) { out.failure_reason="empty_tree"; return out; }
    if (!model.ok) { out.failure_reason="model_invalid"; return out; }
    if (!std::isfinite(delay_load_price) || delay_load_price < 0.0 ||
        !std::isfinite(slew_price) || slew_price < 0.0) {
        out.failure_reason="price_precheck"; return out;
    }
    out.solve_attempted=true;
    out.response = solve(routeMoments(tree), model);
    out.output_slew_ps=out.response.slew_ps;
    if (!out.response.converged) { out.failure_reason="solve_nonconverged"; return out; }
    if (!std::isfinite(out.response.ceff) || !std::isfinite(out.response.slew_ps)) {
        out.failure_reason="solve_nonfinite"; return out;
    }
    out.loss_ps = delay_load_price * out.response.ceff +
                  slew_price * out.response.slew_ps;
    out.valid = std::isfinite(out.loss_ps) && out.loss_ps >= 0.0;
    if (!out.valid) out.failure_reason="loss_nonfinite";
    return out;
}

// A fixed-input-slew Liberty curve is priced by its actual gate delay, with
// one frozen adjoint per imported cell edge. Unlike the legacy load price,
// this includes the table's intrinsic delay and permits finite negative
// delay values produced by Liberty extrapolation.
inline DriverCost driverCost(const timing::RouteRcTree& tree,
                             const DriverTable& model,
                             double delay_adjoint,
                             double slew_price = 0.0) {
    DriverCost out;
    if (tree.nodes.empty()) { out.failure_reason="empty_tree"; return out; }
    if (!validDriverTable(model)) { out.failure_reason="model_invalid"; return out; }
    if (!std::isfinite(delay_adjoint) || delay_adjoint < 0.0 ||
        !std::isfinite(slew_price) || slew_price < 0.0) {
        out.failure_reason="price_precheck"; return out;
    }
    out.input_rf=model.input_rf; out.output_rf=model.output_rf;
    out.arc_index=0; out.transition_index=0; out.solve_attempted=true;
    out.response = solve(routeMoments(tree), model);
    out.output_slew_ps=out.response.slew_ps;
    if (!out.response.converged) { out.failure_reason="solve_nonconverged"; return out; }
    if (!std::isfinite(out.response.ceff) ||
        !std::isfinite(out.response.delay_ps) ||
        !std::isfinite(out.response.slew_ps)) {
        out.failure_reason="solve_nonfinite"; return out;
    }
    out.loss_ps = delay_adjoint * out.response.delay_ps +
                  slew_price * out.response.slew_ps;
    out.valid = std::isfinite(out.loss_ps);
    if (!out.valid) out.failure_reason="loss_nonfinite";
    return out;
}

// The imported graph owns one adjoint per cell edge, after merging its rise
// and fall timing arcs. Maximize those transitions within each edge before
// applying that edge's adjoint; price the downstream maximum slew once.
inline DriverCost driverCost(const timing::RouteRcTree& tree,
                             const std::vector<DriverArc>& arcs,
                             double slew_price = 0.0,
                             bool reference_dominated_rf = referenceDominatedRfEnabled(),
                             std::vector<double>* priced_arc_delays = nullptr) {
    DriverCost out;
    if(priced_arc_delays) priced_arc_delays->clear();
    if (tree.nodes.empty()) { out.failure_reason="empty_tree"; return out; }
    if (arcs.empty()) { out.failure_reason="model_invalid"; return out; }
    if (!std::isfinite(slew_price) || slew_price < 0.0) {
        out.failure_reason="price_precheck"; return out;
    }
    for (std::size_t a=0; a<arcs.size(); ++a) {
        const auto& arc=arcs[a];
        if (!std::isfinite(arc.delay_adjoint) || arc.delay_adjoint < 0.0) {
            out.arc_index=static_cast<int>(a);
            out.failure_reason="price_precheck"; return out;
        }
        if (arc.transitions.empty()) {
            out.arc_index=static_cast<int>(a);
            out.failure_reason="model_invalid"; return out;
        }
        for (std::size_t t=0; t<arc.transitions.size(); ++t) {
            if (!validDriverTable(arc.transitions[t])) {
                out.arc_index=static_cast<int>(a); out.transition_index=static_cast<int>(t);
                out.input_rf=arc.transitions[t].input_rf;
                out.output_rf=arc.transitions[t].output_rf;
                out.failure_reason="model_invalid"; return out;
            }
        }
    }
    const auto moments=routeMoments(tree);
    struct FailedRf {
        Result response;
        int arc,transition;
        double table_delay,table_slew;
    };
    std::vector<FailedRf> failed_rf;
    const auto fail=[&](const Result& response,int a,int t) {
        out.response=response;
        out.arc_index=a;out.transition_index=t;
        out.input_rf=arcs[a].transitions[t].input_rf;
        out.output_rf=arcs[a].transitions[t].output_rf;
        out.failure_reason=response.converged?"solve_nonfinite":"solve_nonconverged";
        return out;
    };
    std::vector<double> arc_delays;
    if(priced_arc_delays) arc_delays.reserve(arcs.size());
    bool have_response=false;
    for (std::size_t a=0; a<arcs.size(); ++a) {
        const auto& arc=arcs[a];
        const auto failures_before=failed_rf.size();
        double arc_delay=0.0;
        bool have_arc_delay=false;
        for (std::size_t t=0; t<arc.transitions.size(); ++t) {
            const auto& model=arc.transitions[t];
            out.solve_attempted=true;
            const auto response=solve(moments,model);
            if (!response.converged || !std::isfinite(response.ceff) ||
                !std::isfinite(response.delay_ps) || !std::isfinite(response.slew_ps)) {
                // OpenSTA DmpPi::gateDelaySlew uses the NLDM Ctotal response
                // after a failed driver solve. Only use that rule to prove a
                // transition cannot change either maximum: every priced delay
                // and the output slew must still come from converged Ceff.
                // No convergence flag, table value or physical RC is changed.
                if(reference_dominated_rf && !response.converged &&
                   response.pi.c_near>0 && response.pi.c_far>0 && response.pi.rpi>0) {
                    const double d=driverTableValue(model.cap_ff,model.delay_ps,moments.y1);
                    const double s=driverTableValue(model.cap_ff,model.slew_ps,moments.y1);
                    if(std::isfinite(d) && std::isfinite(s)) {
                        failed_rf.push_back({response,int(a),int(t),d,std::max(0.,s)});
                        continue;
                    }
                }
                return fail(response,int(a),int(t));
            }
            if (!have_arc_delay || response.delay_ps > arc_delay) {
                arc_delay=response.delay_ps; have_arc_delay=true;
            }
            out.output_slew_ps=std::max(out.output_slew_ps,response.slew_ps);
            if (!have_response || response.delay_ps > out.response.delay_ps) {
                out.response=response; have_response=true;
                out.arc_index=static_cast<int>(a); out.transition_index=static_cast<int>(t);
                out.input_rf=model.input_rf; out.output_rf=model.output_rf;
            }
        }
        for(std::size_t i=failures_before;i<failed_rf.size();++i) {
            const auto& f=failed_rf[i];
            if(!have_arc_delay || f.table_delay>arc_delay)
                return fail(f.response,f.arc,f.transition);
        }
        out.loss_ps+=arc.delay_adjoint*arc_delay;
        if(priced_arc_delays) arc_delays.push_back(arc_delay);
    }
    for(const auto& f:failed_rf)
        if(f.table_slew>out.output_slew_ps) return fail(f.response,f.arc,f.transition);
    out.reference_dominated_failures=int(failed_rf.size());
    out.loss_ps+=slew_price*out.output_slew_ps;
    out.valid=std::isfinite(out.loss_ps);
    if (!out.valid) out.failure_reason="loss_nonfinite";
    if(out.valid && priced_arc_delays) *priced_arc_delays=std::move(arc_delays);
    return out;
}

} // namespace f3dgr::ceff
