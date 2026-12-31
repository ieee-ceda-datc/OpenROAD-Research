// Included inside grouped_route. Keep differentiated search prices; evaluate
// the finite endpoint response for the completed critical-tree proposal.
inline bool critEndpointCostEnabled() {
    static const bool enabled=[] {
        const char* value=std::getenv("MYGR_CRIT_ENDPOINT_COST");
        return value && std::atoi(value)!=0;
    }();
    return enabled && routing_flow::timing3d();
}

// Local repair can replace an entire shared tree with its home scaffold.
// Compare every alternative in that transaction with the same finite loss.
inline bool shareEndpointCostEnabled() {
    static const bool enabled=[] {
        const char* value=std::getenv("MYGR_SHARE_ENDPOINT_COST");
        return value && std::atoi(value)!=0;
    }();
    return enabled && routing_flow::timing3d();
}

inline bool endpointAnchorReuseEnabled() {
    static const bool enabled=[] {
        const char* flag=std::getenv("MYGR_ENDPOINT_ANCHOR_REUSE");
        return flag && std::atoi(flag)!=0;
    }();
    return enabled && shareEndpointCostEnabled();
}

struct GroupedEndpointPoolMemo {
    std::optional<grouped_logical_rc::LogicalTimingEvaluation> before;
    timing::CalibratedTreeBaseline calibrated;
};

inline bool endpointDriverReuseEnabled() {
    static const bool enabled=[] {
        const char* flag=std::getenv("MYGR_ENDPOINT_DRIVER_REUSE");
        return flag && std::atoi(flag)!=0;
    }();
    return enabled;
}

inline double groupedFiniteEndpointDeltaImpl(const Model& m,int id,const Tree& before,
                                        const Tree& after,const char*& reason,
                                        timing::FastTimer* worker_timer,
                                        GroupedEndpointPoolMemo* memo,
                                        timing::FrozenEndpointAnchor* anchor=nullptr,
                                        const Evaluation* before_score=nullptr,
                                        const Evaluation* after_score=nullptr) {
    const auto fail=[&](const char* why) {
        reason=why;return std::numeric_limits<double>::quiet_NaN();
    };
    const int index=initialUnit(id);
    if(index<0) return fail("legacy_unit");
    const auto& unit=initial_logical_units[index];
    if(unit.side_count!=1 || unit.mode!=grouped_logical_rc::TimingMode::Ceff)
        return fail("logical_unit_mode");
    const auto* retained_left=retainedGroupedResponse(m,id,before_score);
    const auto* retained_right=retainedGroupedResponse(m,id,after_score);
    grouped_logical_rc::SideRcImage a,b;Evaluation detail;
    const bool build_before=!retained_left && (!memo || !memo->before);
    if((build_before && !initialSideImage(m,id,before,a,detail)) ||
       (!retained_right && !initialSideImage(m,id,after,b,detail)))
        return fail("side_image");
    const auto& electrical=timing::timingOwner().initialTreeElectricalInputs();
    const bool reuse_driver=endpointDriverReuseEnabled();
    grouped_logical_rc::LogicalTimingEvaluation local_before;
    if(build_before) {
        auto result=grouped_logical_rc::evaluate(m.rc,unit,{a},{&electrical},reuse_driver);
        if(memo) memo->before=std::move(result);
        else local_before=std::move(result);
    }
    const auto& left=retained_left?*retained_left:(memo?*memo->before:local_before);
    grouped_logical_rc::LogicalTimingEvaluation local_after;
    if(!retained_right) local_after=grouped_logical_rc::evaluate(m.rc,unit,{b},{&electrical},reuse_driver);
    const auto& right=retained_right?*retained_right:local_after;
    if(!left.valid || !right.valid || left.pin_refs.size()!=right.pin_refs.size())
        return fail("logical_response");
    std::vector<int> terminals;
    for(std::size_t p=0;p<left.pin_refs.size();++p) {
        if(left.pin_refs[p].original_net!=unit.source_net ||
           right.pin_refs[p].original_net!=unit.source_net ||
           left.pin_refs[p].terminal!=right.pin_refs[p].terminal) return fail("pin_order");
        terminals.push_back(left.pin_refs[p].terminal);
    }
    const auto* models=&electrical.at(unit.source_net).driver_arcs;
    const timing::CalibratedTreeDriverImage left_driver{
        &left.tree,models,&left.driver,&left.driver_arc_delays,ceff::referenceDominatedRfEnabled()};
    const timing::CalibratedTreeDriverImage right_driver{
        &right.tree,models,&right.driver,&right.driver_arc_delays,ceff::referenceDominatedRfEnabled()};
    return timing::timingOwner().groupedEndpointLossDeltaPs(
        unit.source_net,left.tree,right.tree,terminals,reason,worker_timer,
        memo?&memo->calibrated:nullptr,anchor,
        reuse_driver?&left_driver:nullptr,reuse_driver?&right_driver:nullptr);
}

inline double groupedFiniteEndpointDelta(const Model& m,int id,const Tree& before,
        const Tree& after,const char*& reason,timing::FastTimer* worker_timer=nullptr,
        const Evaluation* before_score=nullptr,const Evaluation* after_score=nullptr) {
    return groupedFiniteEndpointDeltaImpl(m,id,before,after,reason,worker_timer,nullptr,
        nullptr,before_score,after_score);
}

inline bool endpointBaseReuseEnabled() {
    static const bool enabled=[] {
        const char* flag=std::getenv("MYGR_ENDPOINT_BASE_REUSE");
        return flag && std::atoi(flag)!=0;
    }();
    return enabled;
}

// Fixed references enforce one net/incumbent per pool. This object is local to
// a worker preparation or ordered commit; never stored in a job, epoch or net.
class ScopedGroupedEndpointComparison {
    const Model& model_;
    const int id_;
    const Tree& before_;
    timing::FrozenEndpointAnchor* anchor_;
    const Evaluation* before_score_;
    GroupedEndpointPoolMemo memo_;
public:
    ScopedGroupedEndpointComparison(const Model& m,int id,const Tree& before,
                                    timing::FrozenEndpointAnchor* anchor=nullptr,
                                    const Evaluation* before_score=nullptr)
        :model_(m),id_(id),before_(before),anchor_(anchor),before_score_(before_score) {}
    ScopedGroupedEndpointComparison(const ScopedGroupedEndpointComparison&)=delete;
    ScopedGroupedEndpointComparison& operator=(const ScopedGroupedEndpointComparison&)=delete;
    double delta(const Tree& after,const char*& reason,timing::FastTimer* worker_timer=nullptr,
                 const Evaluation* after_score=nullptr) {
        return groupedFiniteEndpointDeltaImpl(model_,id_,before_,after,reason,worker_timer,
            endpointBaseReuseEnabled()?&memo_:nullptr,anchor_,before_score_,after_score);
    }
};
