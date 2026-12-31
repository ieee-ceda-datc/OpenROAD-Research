#pragma once

// Finite whole-tree responses in a fixed calibrated timing graph. The same
// Ceff source and ramp/pole load-slew models used for differentiated prices
// are evaluated at the candidate, rather than holding their adjoints fixed.
// Calibration offsets belong to graph delays, never to physical R/C.
#include "ceff_driver_cost.hpp"
#include "ramp_pole_slew.hpp"

namespace f3dgr::timing {
struct CalibratedTreeSourceArc { int arc=-1;double raw_delay_ps=0; };
struct CalibratedTreeCellArc { int arc=-1;double raw_delay_ps=0,slew_slope=0; };
struct CalibratedTreeSinkArc {
    int arc=-1,pin=-1;
    double raw_delay_ps=0,elmore_ps=0,reference_slew_ps=0,scale=1,tau_ps=0;
    std::vector<CalibratedTreeCellArc> cells;
};
struct CalibratedTreeAnchor {
    const std::vector<ceff::DriverArc>* models=nullptr;
    std::vector<CalibratedTreeSourceArc> source_arcs;
    std::vector<double> source_delay_ps;
    double source_slew_ps=0,reference_source_slew_ps=0;
    ramp_pole::Thresholds thresholds;
    std::vector<CalibratedTreeSinkArc> sinks;
};
struct CalibratedTreeArcImage {
    bool valid=false;
    std::vector<std::pair<int,double>> delays;
};

// Borrowed only during one complete logical-tree evaluation. Identity checks
// bind the response to this exact RC tree, source models and RF policy.
// Source delay/slew solves do not depend on the downstream slew price.
struct CalibratedTreeDriverImage {
    const RouteRcTree* tree=nullptr;
    const std::vector<ceff::DriverArc>* models=nullptr;
    const ceff::DriverCost* response=nullptr;
    const std::vector<double>* arc_delays=nullptr;
    bool reference_dominated_rf=false;
};

inline CalibratedTreeArcImage calibratedTreeArcImage(
        const CalibratedTreeAnchor& anchor,const RouteRcTree& tree,
        const CalibratedTreeDriverImage* evaluated=nullptr) {
    CalibratedTreeArcImage out;
    if(!anchor.models || anchor.models->size()!=anchor.source_arcs.size() ||
       anchor.source_delay_ps.size()!=anchor.source_arcs.size()) return out;
    std::vector<double> fresh_delays;
    ceff::DriverCost fresh_source;
    const bool reuse=evaluated && evaluated->tree==&tree && evaluated->models==anchor.models &&
        evaluated->response && evaluated->response->valid && evaluated->arc_delays &&
        evaluated->arc_delays->size()==anchor.models->size() &&
        evaluated->reference_dominated_rf==ceff::referenceDominatedRfEnabled();
    if(!reuse) fresh_source=ceff::driverCost(tree,*anchor.models,0,
        ceff::referenceDominatedRfEnabled(),&fresh_delays);
    const auto& source=reuse?*evaluated->response:fresh_source;
    const auto& source_delays=reuse?*evaluated->arc_delays:fresh_delays;
    if(!source.valid) return out;
    const double sd=std::max(1e-9,anchor.reference_source_slew_ps+
                             source.output_slew_ps-anchor.source_slew_ps);
    for(std::size_t a=0;a<anchor.source_arcs.size();++a)
        out.delays.emplace_back(anchor.source_arcs[a].arc,anchor.source_arcs[a].raw_delay_ps+
                                source_delays[a]-anchor.source_delay_ps[a]);
    for(const auto& sink:anchor.sinks) {
        if(sink.pin<0 || sink.pin>=int(tree.pin_node.size())) return {};
        const double delta=pinElmorePs(tree,sink.pin)-sink.elmore_ps;
        out.delays.emplace_back(sink.arc,sink.raw_delay_ps+delta);
        const double tau=std::max(0.,sink.tau_ps+delta);
        const double ds=sink.scale*(ramp_pole::sinkSlew(sd,tau,anchor.thresholds)-
            ramp_pole::sinkSlew(anchor.reference_source_slew_ps,sink.tau_ps,anchor.thresholds));
        const double sink_slew=std::max(0.,sink.reference_slew_ps+ds);
        for(const auto& cell:sink.cells)
            out.delays.emplace_back(cell.arc,cell.raw_delay_ps+
                                    cell.slew_slope*(sink_slew-sink.reference_slew_ps));
    }
    for(const auto& [arc,delay]:out.delays)
        if(arc<0 || !std::isfinite(delay)) return {};
    out.valid=true;
    return out;
}

// One immutable baseline for one candidate pool. The caller ends its lifetime
// before modifying the source models, calibration, net mapping or incumbent.
// Candidate responses remain complete Ceff/RC/slew evaluations.
class CalibratedTreeBaseline {
    CalibratedTreeAnchor anchor_;
    CalibratedTreeArcImage image_;
    std::size_t pin_count_=0;
public:
    bool ready() const {return image_.valid;}
    void bind(const CalibratedTreeAnchor& anchor,const CalibratedTreeArcImage& image,
              std::size_t pin_count) {
        anchor_=anchor;image_=image;pin_count_=pin_count;
    }
    const auto& delays() const {return image_.delays;}
    CalibratedTreeArcImage candidate(const RouteRcTree& tree,
                                   const CalibratedTreeDriverImage* evaluated=nullptr) const {
        if(!ready() || tree.pin_node.size()!=pin_count_) return {};
        return calibratedTreeArcImage(anchor_,tree,evaluated);
    }
};
} // namespace f3dgr::timing
