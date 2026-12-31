#pragma once
// Included inside grouped_route after Model and Usage are defined.
inline void recordGroupedStage(const char* phase,const std::vector<Tree>& trees) {
    if(!stage_trace::trace.active())return;
    std::map<int,stage_trace::Image> image;
    for(int id=0;id<int(trees.size());++id) {
        auto& spans=image[nets[id].original_net_id];
        for(const auto& edge:trees[id].edges)for(const auto& step:edge.path.steps)
            if(step.resource.kind!=hc::ResourceKind::Portal)
                stage_trace::add(spans,step.from.die,step.from.point.x,step.from.point.y,
                                 step.to.point.x,step.to.point.y);
    }
    stage_trace::trace.record(phase,std::move(image));
}
inline void groupedResourceImage(const Model& m,const std::vector<Tree>& trees,
                                std::vector<double>& capacity,std::vector<double>& demand,
                                std::vector<double>& routed) {
    capacity.clear();demand.clear();
    auto append=[&](const auto& resources) {for(const auto& r:resources) {
        capacity.push_back(r.capacity);demand.push_back(r.demand);
    }};
    append(m.resources.horizontal);append(m.resources.vertical);append(m.resources.portals);
    routed.assign(capacity.size(),0.0);
    for(int id=0;id<int(trees.size());++id)for(const auto& [r,use]:m.usage(id,trees[id])) {
        const std::size_t offset=r.kind==hc::ResourceKind::Horizontal?0:
            r.kind==hc::ResourceKind::Vertical?m.resources.horizontal.size():
            m.resources.horizontal.size()+m.resources.vertical.size();
        routed.at(offset+r.index)+=use;
    }
}
inline void auditGroupedStage(stage_trace::Ledger& ledger,const char* phase,
                              const Model& m,const std::vector<Tree>& trees,bool capture=false) {
    const char* value=std::getenv("MYGR_RESOURCE_AUDIT");
    if(!value || std::strcmp(value,"1")!=0)return;
    const double begin=elapsed_time();std::vector<double> capacity,demand,routed;
    groupedResourceImage(m,trees,capacity,demand,routed);
    if(capture)ledger.capture(capacity,demand,routed);else ledger.verify(capacity,demand,routed);
    printf("    [grouped-resource-audit] stage=%s resources=%zu capacity_unchanged=1 demand_conserved=1 seconds=%.6f\n",
           phase,capacity.size(),elapsed_time()-begin);
}
