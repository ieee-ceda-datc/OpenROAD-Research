#pragma once
// Included inside grouped_route after Model and portal expansion.

// Build the same layer-local compatibility view as the existing publication
// bridge. All physical HBT normalization and attachment checks remain active.
// The caller publishes both outputs only after success.
inline bool prepareHbtPublicationFrom(const Model& m,int id,const Tree& source,
        const routedb::net& old,Tree& serialized,routedb::net& prepared,
        HbtPublicationDiagnostic& info,bool candidate_only=false) {
    info={};
    if(id<0 || id>=int(routedb::nets.size())) {info.reason="route_id";return false;}
    if(!candidate_only && !old.selected_hbt_edges.empty()) {info.reason="existing_selected_hbt";return false;}
    Tree tree;
    if(!expandHbtPublicationEdges(m,source,tree,info)) return false;
    if(info.portal_steps!=2) {info.reason=info.portal_steps==0?"no_portal_after_search":"portal_count";return false;}
    if(m.usage(id,source).items!=m.usage(id,tree).items) {info.reason="resource_image_changed";return false;}
    auto next=old;
    std::vector<routedb::net::HBTEdgeCandidate> pair;
    std::vector<std::vector<routedb::net::LayerLocalEdge>> layers(
        candidate_only?std::max(old.layer_rsmt_edges.size(),std::size_t(L)):old.layer_rsmt_edges.size());
    std::set<int> sites;
    for(int ei=0;ei<int(tree.edges.size());++ei) {
        const auto& e=tree.edges[ei];const auto& steps=e.path.steps;
        if(steps.size()==1 && steps[0].resource.kind==hc::ResourceKind::Portal) {
            const auto& s=steps[0];const auto lower=s.from.die==0?s.from:s.to;
            const auto upper=s.from.die==0?s.to:s.from;
            routedb::net::HBTEdgeCandidate h;h.lower_l=m.hbt_landing;
            h.x=lower.point.x;h.y=lower.point.y;
            if(!graph::normalize_hbt_candidate_cpu(h) || h.upper_x!=upper.point.x || h.upper_y!=upper.point.y) {
                info.reason="physical_hbt_endpoint";info.edge=ei;return false;
            }
            if(!sites.insert(s.resource.index).second) {info.reason="duplicate_portal_site";info.edge=ei;return false;}
            if(!(m.resources.capacity(s.resource)>0.0) ||
               (!candidate_only && m.resources.demand(s.resource)>m.resources.capacity(s.resource)+1e-9)) {
                info.reason="portal_capacity";info.edge=ei;return false;
            }
            pair.push_back(h);++info.pairs;continue;
        }
        for(std::size_t first=0,k=1;k<=steps.size();++k) {
            if(k<steps.size() && m.group(steps[k].resource)==m.group(steps[k-1].resource)) continue;
            const auto& a=e.path.vertices[first];const auto& b=e.path.vertices[k];
            const int group=m.group(steps[k-1].resource);
            if(group<0 || group>=int(m.representative.size())) {info.reason="planar_group";info.edge=ei;return false;}
            const int layer=m.representative[group];
            if(layer<0 || layer>=int(layers.size()) || a.die!=b.die ||
               routedb::three_d_layer_to_die[layer]!=a.die) {info.reason="planar_layer";info.edge=ei;return false;}
            layers[layer].push_back({layer,routedb::XY_KEY(a.point.x,a.point.y),routedb::XY_KEY(b.point.x,b.point.y),false});
            first=k;
        }
    }
    next.selected_hbt_edges=pair;next.forced_hbt_edges.clear();next.forced_hbt_escape_pairs.clear();
    next.has_forced_hbt_edges=false;next.layer_rsmt_edges=std::move(layers);
    if(candidate_only) {next.layer_has_tree.resize(L);next.layer_rsmt_nodes.resize(L);}
    std::fill(next.layer_has_tree.begin(),next.layer_has_tree.end(),0);
    for(auto& nodes:next.layer_rsmt_nodes) nodes.clear();
    for(int l=0;l<int(next.layer_rsmt_edges.size()) && l<int(next.layer_has_tree.size());++l) {
        for(const auto& edge:next.layer_rsmt_edges[l]) {
            if(l>=int(next.layer_rsmt_nodes.size())) break;
            next.layer_rsmt_nodes[l].push_back({l,edge.u2d,false});
            next.layer_rsmt_nodes[l].push_back({l,edge.v2d,false});
        }
        if(!next.layer_rsmt_edges[l].empty()) next.layer_has_tree[l]=1;
    }
    next.hybrid_abstract_active_die_count=2;next.skeleton_dp_feasible=false;next.rsmt_via_endpoints_encoded.clear();
    graph::refresh_net_selected_hbt_abstract_stats_cpu(next);
    if(!graph::coarse_hbt_layer_attachment_contract_cpu(next)) {info.reason="layer_attachment_contract";return false;}
    serialized=std::move(tree);prepared=std::move(next);return true;
}

inline bool prepareHbtPublication(const Model& m,int id,const Tree& source,
        Tree& serialized,routedb::net& prepared,HbtPublicationDiagnostic& info) {
    if(id<0 || id>=int(routedb::nets.size())) {info={};info.reason="route_id";return false;}
    return prepareHbtPublicationFrom(m,id,source,routedb::nets[id],serialized,prepared,info);
}
