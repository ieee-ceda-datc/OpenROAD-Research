// Included inside grouped_route. Opt-in snapshots of selected logical nets;
// no route, resource, cache, or timer state is changed by this diagnostic.
inline void dumpGroupedTree(const Model& m,int id,const Tree& tree,const char* stage) {
    const char* directory=std::getenv("MYGR_GROUPED_TREE_DUMP");
    if(!directory || !*directory || !sharingDecisionTrace(id)) return;
    const int index=initialUnit(id);
    if(index<0 || !initial_current_trees) return;
    const auto& unit=initial_logical_units[index];
    std::vector<grouped_logical_rc::SideRcImage> sides;
    for(int side=0;side<unit.side_count;++side) {
        const int route=initial_logical_routes[index][side];
        grouped_logical_rc::SideRcImage image;Evaluation detail;
        if(!initialSideImage(m,route,route==id?tree:initial_current_trees->at(route),image,detail)) {
            printf("    [grouped-tree-dump] stage=%s route=%d skipped=%s\n",stage,id,detail.failure_stage);
            return;
        }
        sides.push_back(std::move(image));
    }
    const auto& electrical=timing::timingOwner().initialTreeElectricalInputs();
    const auto joined=grouped_logical_rc::evaluate(m.rc,unit,sides,{&electrical});
    if(joined.rc_status!=timing::RcTreeStatus::Ok) {
        printf("    [grouped-tree-dump] stage=%s route=%d skipped=%s\n",stage,id,joined.failure);
        return;
    }
    const std::string prefix=std::string(directory)+"/"+stage+"_"+std::to_string(id);
    std::ofstream out(prefix+".rc.txt"),weights(prefix+".weights.tsv");
    if(!out || !weights) throw std::runtime_error("cannot open grouped tree diagnostic");
    out<<std::setprecision(17);weights<<std::setprecision(17);
    weights<<"pin\toriginal_net\tterminal\tweight\telmore_ps\n";
    for(std::size_t v=0;v<joined.tree.nodes.size();++v) {
        const auto& n=joined.tree.nodes[v];
        out<<"N "<<v<<' '<<n.at.layer<<' '<<m.rc.x_center_um.at(n.at.x)<<' '
           <<m.rc.y_center_um.at(n.at.y)<<' '<<n.parent<<' '<<int(n.kind)<<' '
           <<n.r_ohm<<' '<<n.c_ff<<' '<<n.pin_c_ff<<' '<<n.elmore_ps<<'\n';
    }
    for(std::size_t k=0;k<joined.tree.pin_node.size();++k) {
        const auto& ref=joined.pin_refs.at(k);
        const auto* identity=timing::timingOwner().initialTreeNetIdentity(ref.original_net);
        const int dbpin=identity->problem_to_db.at(ref.terminal);
        const auto& name=db::nets.at(ref.original_net).pin_names.at(dbpin);
        out<<"P "<<k<<' '<<joined.tree.pin_node[k]<<' '<<name<<'\n';
        weights<<name<<'\t'<<ref.original_net<<'\t'<<ref.terminal<<'\t'
               <<joined.pin_weights.at(k)<<'\t'
               <<joined.tree.nodes.at(joined.tree.pin_node[k]).elmore_ps<<'\n';
    }
    if(!out || !weights) throw std::runtime_error("grouped tree diagnostic write failed");
    const auto& source=electrical.at(unit.source_net);
    double sum=0;for(double w:joined.pin_weights) sum+=w;
    printf("    [grouped-tree-dump] stage=%s route=%d source=%d valid=%d failure=%s "
           "loss_ps=%.17g driver_loss_ps=%.17g source_slew_price=%.17g sink_weight_sum=%.17g "
           "nodes=%zu pins=%zu file=%s.rc.txt\n",stage,id,unit.source_net,int(joined.valid),
           joined.failure,joined.loss_ps,joined.driver.loss_ps,source.driver_slew_price,
           sum,joined.tree.nodes.size(),joined.tree.pin_node.size(),prefix.c_str());
}

inline void dumpGroupedTrees(const Model& m,const std::vector<Tree>& trees,const char* stage) {
    const char* directory=std::getenv("MYGR_GROUPED_TREE_DUMP");
    if(!directory || !*directory) return;
    for(int id=0;id<NET_NUM;++id)
        if(GROUPED_ROUTE_READY[id] && sharingDecisionTrace(id)) dumpGroupedTree(m,id,trees[id],stage);
}
