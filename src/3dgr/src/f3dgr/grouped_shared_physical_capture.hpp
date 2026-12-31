#pragma once
// Included inside grouped_route after sharedLocalEndpointRoute. The run-local
// planner owns first-accept state; only immutable, owned payloads cross to LA.
class SharedPhysicalCapture {
    struct Slot {shared_physical_candidate::Rank rank;bool attempted=false;};
    std::map<int,Slot> selected;
 public:
    void plan(const std::vector<Tree>& trees) {
        selected.clear();
        if(!shared_physical_candidate::enabled()) return;
        std::vector<shared_physical_candidate::Rank> eligible;
        for(int id=0;id<int(trees.size()) && id<int(nets.size());++id) {
            if(id>=int(GROUPED_ROUTE_READY.size()) || !GROUPED_ROUTE_READY[id] ||
               initialTimingLocked(id) || trees[id].edges.empty()) continue;
            double influence=0;
            if(!sharedLocalEndpointRoute(id,&influence)) continue;
            const int unit=initialUnit(id),source=initial_logical_units[unit].source_net;
            if(source<0 || source>=int(db::nets.size()) ||
               db::nets[source].subnets.size()!=1 || db::nets[source].subnets.front()!=id ||
               nets[id].original_net_id!=source) continue;
            eligible.push_back({id,source,influence});
        }
        admit(std::move(eligible));
    }
    void admit(std::vector<shared_physical_candidate::Rank> eligible) {
        selected.clear();
        if(!shared_physical_candidate::enabled()) return;
        for(const auto& rank:shared_physical_candidate::strongest(std::move(eligible))) {
            selected.emplace(rank.route_id,Slot{rank,false});
            std::printf("    [shared-physical-plan] route=%d net=%s influence=%.9g slots=4 scope=complete_single_original\n",
                rank.route_id,sharingDecisionName(rank.route_id),rank.influence);
        }
    }
    void capture(const Model& m,int id,const Tree& before) {
        auto found=selected.find(id);
        if(found==selected.end() || found->second.attempted) return;
        // Even a serialization failure consumes first-accept provenance: a
        // later incumbent is no longer the saved pre-unified topology.
        auto& slot=found->second;slot.attempted=true;
        routedb::net seed;HbtPublicationDiagnostic info;
        if(!prepareSharedPhysicalCandidate(m,id,before,seed,info)) {
            std::printf("    [shared-physical-capture] route=%d net=%s saved=0 reason=%s\n",
                id,sharingDecisionName(id),info.reason);return;
        }
        shared_physical_candidate::Payload payload;
        payload.route_id=id;payload.source_net=slot.rank.source_net;payload.influence=slot.rank.influence;
        const auto nodes=seed.grouped_physical_handoff->nodes.size();
        const auto edges=seed.grouped_physical_handoff->edges.size();
        const auto hbts=seed.selected_hbt_edges.size();
        payload.seed=std::make_shared<const routedb::net>(std::move(seed));
        const bool saved=shared_physical_candidate::retain(std::move(payload));
        std::printf("    [shared-physical-capture] route=%d net=%s saved=%d reason=%s nodes=%zu edges=%zu hbts=%zu influence=%.9g\n",
            id,sharingDecisionName(id),int(saved),saved?"none":"already_retained",nodes,edges,hbts,slot.rank.influence);
    }
};
