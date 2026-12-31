#pragma once
// Included in grouped_route after Model is defined. Shared, representation-only portal expansion.
struct HbtPublicationDiagnostic {
    const char* reason="none";
    int edge=-1,portal_steps=0,unit_portal_edges=0,mixed_portal_edges=0;
    int expanded_edges=0,pairs=0;
};

// Canonical search may contract a legal pair into one path containing wire,
// portal, wire, portal, wire. Publication needs explicit HBT endpoints. Split
// only at those endpoints: keep the exact ordered resources and step demands,
// without recanonicalizing, choosing a new route or touching the ledger.
inline bool expandHbtPublicationEdges(const Model& m,const Tree& source,
                                      Tree& output,HbtPublicationDiagnostic& info) {
    Tree result=source;result.edges.clear();
    auto fail=[&](const char* reason,int edge) {info.reason=reason;info.edge=edge;return false;};
    if(source.nodes.empty() || source.edges.size()+1!=source.nodes.size())
        return fail("logical_tree_shape",-1);
    for(int ei=0;ei<int(source.edges.size());++ei) {
        const auto& e=source.edges[ei];const auto& p=e.path;
        if(e.first<0 || e.second<0 || e.first>=int(source.nodes.size()) ||
           e.second>=int(source.nodes.size()) || e.first==e.second || p.steps.empty() ||
           p.vertices.size()!=p.steps.size()+1 ||
           p.vertices.front()!=source.nodes[e.first].vertex ||
           p.vertices.back()!=source.nodes[e.second].vertex ||
           (!e.step_demands.empty() && e.step_demands.size()!=p.steps.size()))
            return fail("path_shape",ei);
        int portals=0;
        for(std::size_t k=0;k<p.steps.size();++k) {
            const auto& s=p.steps[k];const auto& r=s.resource;
            if(s.from!=p.vertices[k] || s.to!=p.vertices[k+1]) return fail("path_endpoint",ei);
            const auto count=r.kind==hc::ResourceKind::Horizontal?m.resources.horizontal.size():
                r.kind==hc::ResourceKind::Vertical?m.resources.vertical.size():m.resources.portals.size();
            if(r.index<0 || std::size_t(r.index)>=count) return fail("resource_index",ei);
            Ref actual;
            if(!m.resources.resourceBetween(s.from,s.to,actual,m.resources.planarLevel(r)) || !(actual==r))
                return fail("resource_endpoint",ei);
            const double demand=hc::treeEdgeStepDemand(e,k);
            if(!std::isfinite(demand) || demand<=0) return fail("step_demand",ei);
            portals+=r.kind==hc::ResourceKind::Portal;
        }
        info.portal_steps+=portals;
        if(portals==0 || p.steps.size()==1) {
            result.edges.push_back(e);info.unit_portal_edges+=portals;continue;
        }
        ++info.mixed_portal_edges;
        std::size_t begin=0;int first=e.first;
        auto emit=[&](std::size_t end) {
            if(end==begin) return;
            int second=e.second;
            if(end<p.steps.size()) {
                second=int(result.nodes.size());
                result.nodes.push_back({p.vertices[end],-1,false});
            }
            hc::Path path;path.vertices.assign(p.vertices.begin()+begin,p.vertices.begin()+end+1);
            path.steps.assign(p.steps.begin()+begin,p.steps.begin()+end);
            std::vector<double> demand;
            if(!e.step_demands.empty()) demand.assign(e.step_demands.begin()+begin,e.step_demands.begin()+end);
            result.edges.emplace_back(first,second,std::move(path),e.demand,std::move(demand));
            first=second;begin=end;
        };
        for(std::size_t k=0;k<p.steps.size();++k) if(p.steps[k].resource.kind==hc::ResourceKind::Portal) {
            emit(k);emit(k+1);
        }
        emit(p.steps.size());
    }
    info.expanded_edges=int(result.edges.size())-int(source.edges.size());
    if(result.edges.size()+1!=result.nodes.size()) return fail("expanded_tree_shape",-1);
    result.paired_hbt_macro_contracted=false;
    output=std::move(result);return true;
}
