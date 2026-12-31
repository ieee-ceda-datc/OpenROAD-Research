#pragma once

// Included inside grouped_route. One finite repair graph owns all currently
// hot connections of a route. Logical peers stay read-only during generation.
struct UnifiedRepairJob {
    search_budget::Budget budget;
    LocalEpochProposal transaction;
    std::vector<Ref> hot;
    std::size_t active_edges=0;
    std::size_t companion_active_edges=0,companion_candidates=0;
    int companion_first=-1;
};
struct UnifiedRepairStats : LocalEpochStats {
    std::uint64_t rich_jobs=0,reduced_jobs=0;
    std::uint64_t active_edges=0,joint_subtree_queries=0,max_subtree_edges=0;
    std::uint64_t companion_jobs=0,companion_candidates=0,companion_selected=0;
};
inline bool sharedDensityCompanionEnabled() {
    const char* value=std::getenv("MYGR_SHARED_DENSITY_COMPANION");
    return value && std::atoi(value)!=0;
}
struct UnifiedDensityMasks {
    std::vector<unsigned char> active,companion;
    std::size_t active_edges=0,companion_edges=0;
};
// The worklist and commit eligibility keep the original threshold. Only the
// already scheduled shared bottleneck gets a second joint-pattern domain.
// Both masks read the authoritative image including this net; search still
// prices the own-removed DemandView. No second resource or tree traversal.
inline UnifiedDensityMasks unifiedDensityMasks(const Model& m,const Tree& tree,
        double threshold,bool companion,std::vector<Ref>& hot) {
    UnifiedDensityMasks result;result.active.assign(tree.edges.size(),0);
    companion=companion && threshold>0.7;
    if(companion) result.companion.assign(tree.edges.size(),0);
    for(std::size_t e=0;e<tree.edges.size();++e) {
        for(const auto& step:tree.edges[e].path.steps) {
            const auto& r=step.resource;
            if(r.kind==hc::ResourceKind::Portal) continue;
            const double demand=m.resources.demand(r),capacity=m.resources.capacity(r);
            if(demand>threshold*capacity+1e-9) {
                result.active[e]=1;hot.push_back(r);
            }
            if(companion && demand>0.7*capacity+1e-9) result.companion[e]=1;
        }
        result.active_edges+=result.active[e]!=0;
        result.companion_edges+=companion && result.companion[e]!=0;
    }
    // Equal masks offer no additional geometry. Empty normal masks do not
    // create a new worklist entry or revive a no-longer-hot transaction.
    if(!result.active_edges || result.companion==result.active) {
        result.companion.clear();result.companion_edges=0;
    }
    return result;
}
inline std::vector<Tree> unifiedPatternCandidates(const Model& m,int id,const Tree& tree,
        const Evaluation& base,const std::vector<unsigned char>& active,
        const search_budget::Budget& budget) {
    Tree planar,lifted;std::vector<Tree> candidates;
    const bool planar_ok=pattern(m,id,tree,3,base,planar,&lifted,false,true,&active,&budget);
    // build() can reject after populating an output. Its bool is authoritative;
    // the independently built lifted solution remains valid if home fails.
    if(planar_ok) candidates.push_back(std::move(planar));
    if(!lifted.edges.empty()) candidates.push_back(std::move(lifted));
    return candidates;
}
inline void generateUnifiedRepairProposal(const Model& m,const std::vector<Tree>& trees,
        UnifiedRepairJob& job,double threshold,timing::FrozenTimingTrials* endpoint_workers=nullptr) {
    ScopedEndpointResponseRetention retain_response;
    auto& transaction=job.transaction;
    RouteUsageWorkScope usage_scope{transaction.usage_work};
    DemandView* previous=demand_view;
    struct Restore {DemandView* old;~Restore(){demand_view=old;}} restore{previous};
    try {
        const auto& old=trees[transaction.id];const Usage use=m.usage(transaction.id,old);
        DemandView view{&use,nullptr};demand_view=&view;
        const double begin=elapsed_time();
        const auto& base=transaction.cache->incumbent(transaction.id,old,true,&use);
        if(transaction.exclusive_unit_wave)
            transaction.prepared_incumbent=transaction.cache->preparedIncumbent(transaction.id);
        const double priced=elapsed_time();transaction.baseline_worker_sec+=priced-begin;
        if(!base.valid && std::strcmp(base.failure_stage,"resource_capacity")!=0 &&
           std::strcmp(base.failure_stage,"portal_capacity")!=0) return;
        Tree expanded;HbtPublicationDiagnostic diagnostic;
        if(!expandHbtPublicationEdges(m,old,expanded,diagnostic)) return;
        if(m.usage(transaction.id,expanded).items!=use.items)
            throw std::runtime_error("unified repair portal expansion changed resource image");
        bool companion=false;
        if(sharedDensityCompanionEnabled() && threshold>0.7 && sharedEndpointCostEnabled()) {
            if(!transaction.shared_endpoint_ready) {
                transaction.shared_endpoint=sharedLocalEndpointRoute(transaction.id);
                transaction.shared_endpoint_ready=true;
            }
            companion=transaction.shared_endpoint;
        }
        auto masks=unifiedDensityMasks(m,expanded,threshold,companion,job.hot);
        job.active_edges=masks.active_edges;job.companion_active_edges=masks.companion_edges;
        std::sort(job.hot.begin(),job.hot.end());
        job.hot.erase(std::unique(job.hot.begin(),job.hot.end()),job.hot.end());
        if(!job.active_edges) return;
        ++transaction.search.searched;
        auto candidates=unifiedPatternCandidates(m,transaction.id,expanded,base,masks.active,job.budget);
        const std::size_t normal_candidates=candidates.size();
        if(!masks.companion.empty()) {
            auto extra=unifiedPatternCandidates(m,transaction.id,expanded,base,masks.companion,job.budget);
            for(auto& tree:extra) candidates.push_back(std::move(tree));
        }
        const double searched=elapsed_time();transaction.search_worker_sec+=searched-priced;
        std::vector<std::uint64_t> own_key;
        const bool own_key_valid=FrozenElectricalCache::patternKey(transaction.id,old,own_key);
        std::vector<std::vector<std::uint64_t>> candidate_keys;
        for(std::size_t i=0;i<candidates.size();++i) {
            auto& tree=candidates[i];
            std::vector<std::uint64_t> key;
            const bool key_valid=own_key_valid && FrozenElectricalCache::patternKey(transaction.id,tree,key);
            if(key_valid && key==own_key) {
                ++transaction.search.unchanged;continue;
            }
            const bool extra=i>=normal_candidates;
            if(extra && key_valid && std::find(candidate_keys.begin(),candidate_keys.end(),key)!=candidate_keys.end())
                continue;
            if(!masks.companion.empty() && key_valid) candidate_keys.push_back(std::move(key));
            if(extra) {
                if(job.companion_first<0) job.companion_first=int(transaction.candidates.size());
                ++job.companion_candidates;
            }
            PatternCandidate candidate;candidate.tree=std::move(tree);
            candidate.electrical=freezePatternElectrical(m,transaction.id,candidate.tree,false,true);
            transaction.candidates.push_back(std::move(candidate));++transaction.search.candidates;
        }
        prepareLocalEndpointCosts(m,old,transaction,endpoint_workers,&base);
        transaction.electrical_worker_sec+=elapsed_time()-searched;
    } catch(...) {transaction.exception=std::current_exception();}
}
inline void commitUnifiedRepairWave(Model& m,std::vector<Tree>& trees,
        std::vector<UnifiedRepairJob>& jobs,double threshold,UnifiedRepairStats& stats,
        std::vector<int>& changed,SharedPhysicalCapture* physical_capture=nullptr) {
    for(const auto& job:jobs) if(job.transaction.exception)
        std::rethrow_exception(job.transaction.exception);
    for(auto& job:jobs) {
        auto& transaction=job.transaction;
        bool hot=false;
        for(const auto& r:job.hot)
            hot=hot || m.resources.demand(r)>threshold*m.resources.capacity(r)+1e-9;
        if(!hot) {++stats.skipped_current;continue;}
        ++stats.attempted;bool borrowed=false;
        if(commitLocalEpochProposal(m,trees,transaction,stats,borrowed,physical_capture)) {
            ++stats.accepted;if(borrowed) ++stats.borrowed;changed.push_back(transaction.id);
        }
        if(job.companion_active_edges) {
            const bool selected=job.companion_first>=0 && transaction.accepted_candidate>=job.companion_first;
            stats.companion_selected+=selected;
            printf("    [shared-density-companion] route=%d net=%s active_edges=%zu companion_edges=%zu "
                   "added_candidates=%zu selected=%s original_threshold=%.3f companion_threshold=0.700 objective=current_complete_J\n",
                   transaction.id,sharingDecisionName(transaction.id),job.active_edges,job.companion_active_edges,
                   job.companion_candidates,transaction.accepted_candidate<0?"incumbent":(selected?"companion":"current"),threshold);
        }
    }
}
inline UnifiedRepairStats runUnifiedRepairEpochs(Model& m,std::vector<Tree>& trees,
        std::vector<std::pair<Ref,std::vector<int>>>& resources,double threshold,
        std::vector<int>& visits,const std::vector<double>& criticality,LocalElectricalCaches& caches,
        std::vector<int>& changed) {
    const std::size_t resource_window=groupedResourceWindow();
    const bool prepared_identity=localPreparedIdentityEnabled();
    UnifiedRepairStats stats;
    SharedPhysicalCapture physical_capture;physical_capture.plan(trees);
    std::vector<unsigned char> visited(trees.size(),0);
    struct Cursor {std::size_t next=0;int attempted=0;bool sorted=false,done=false;};
    std::size_t first=0;bool window_active=false;
    std::vector<Cursor> cursors;std::vector<UnifiedRepairJob> jobs;
    std::map<LocalUnitKey,timing::FrozenEndpointAnchor> endpoint_anchors;
    double generating=0;
    const int threads=groupedFrozenTeamSafe()?omp_get_max_threads():1;
    std::unique_ptr<timing::FrozenTimingTrials> endpoint_workers;
    if(parallelEndpointCostEnabled()) endpoint_workers=std::make_unique<timing::FrozenTimingTrials>(
        timing::timingOwner().frozenGroupedEndpointTimer(),threads);
    const auto team=runOrderedFrozenTeam(threads,routing_flow::timing3d(),[&](std::size_t& size) {
        jobs.clear();
        while(first<resources.size()) {
            const auto count=std::min(resource_window,resources.size()-first);
            if(!window_active) {cursors.assign(count,{});window_active=true;}
            const double planning=elapsed_time();std::set<LocalUnitKey> busy;
            for(std::size_t slot=0;slot<count;++slot) {
                auto& cursor=cursors[slot];if(cursor.done) continue;
                auto& resource=resources[first+slot].first;auto& victims=resources[first+slot].second;
                if(cursor.attempted>=5 || m.resources.demand(resource)<=threshold*m.resources.capacity(resource)+1e-9) {
                    cursor.done=true;continue;
                }
                if(!cursor.sorted) {
                    std::stable_sort(victims.begin(),victims.end(),[&](int a,int b) {
                        if(visits[a]!=visits[b]) return visits[a]<visits[b];
                        return criticality[a]<criticality[b];
                    });cursor.sorted=true;
                }
                while(cursor.next<victims.size()) {
                    const int id=victims[cursor.next];
                    if(!GROUPED_ROUTE_READY[id] || initialTimingLocked(id) || visited[id]) {++cursor.next;continue;}
                    const auto unit=localUnitKey(id);
                    if(busy.count(unit)) {++stats.deferred_units;break;}
                    // Membership lists describe stage entry. A prior accepted
                    // route may have left this resource; never reroute it for a
                    // stale membership or remove another unit's demand.
                    const auto image=m.usage(id,trees[id]);
                    if(image.find(resource)==image.end()) {++cursor.next;continue;}
                    ++cursor.next;++cursor.attempted;++visits[id];visited[id]=1;busy.insert(unit);
                    UnifiedRepairJob job;job.transaction.id=id;job.transaction.hot=resource;
                    job.transaction.exclusive_unit_wave=prepared_identity;
                    if(endpointAnchorReuseEnabled())job.transaction.endpoint_anchor=&endpoint_anchors[unit];
                    const int timing_unit=initialUnit(id);
                    int sinks=std::max(0,int(nets[id].pins.size())-1),bonds=hasPortal(trees[id])?1:0;
                    if(timing_unit>=0) {
                        bonds+=int(initial_logical_units[timing_unit].mandatory_bonds.size());
                        for(int peer:initial_logical_routes[timing_unit]) if(peer!=id)
                            sinks+=std::max(0,int(nets[peer].pins.size())-1);
                    }
                    job.budget=search_budget::choose(search_budget::enabled(),criticality[id],
                                                     sinks,bonds,timing_unit>=0);
                    job.transaction.cache=&caches.forRoute(id);jobs.push_back(std::move(job));
                    stats.max_resource_attempts=std::max(stats.max_resource_attempts,std::uint64_t(cursor.attempted));
                    break;
                }
                if(cursor.next>=victims.size()) cursor.done=true;
            }
            stats.plan_sec+=elapsed_time()-planning;
            if(jobs.empty()) {first+=resource_window;window_active=false;continue;}
            ++stats.waves;stats.jobs+=jobs.size();stats.max_wave_jobs=std::max(stats.max_wave_jobs,std::uint64_t(jobs.size()));
            generating=elapsed_time();size=jobs.size();return true;
        }
        return false;
    },[&](std::size_t index) {generateUnifiedRepairProposal(m,trees,jobs[index],threshold,endpoint_workers.get());},[&] {
        stats.generate_sec+=elapsed_time()-generating;
        for(const auto& job:jobs) {
            const auto& proposal=job.transaction;
            stats.usage_work+=proposal.usage_work;
            if(job.budget.rich)++stats.rich_jobs;else ++stats.reduced_jobs;
            stats.active_edges+=job.active_edges;
            stats.joint_subtree_queries+=job.active_edges>1;
            stats.max_subtree_edges=std::max(stats.max_subtree_edges,std::uint64_t(job.active_edges));
            stats.companion_jobs+=job.companion_active_edges!=0;
            stats.companion_candidates+=job.companion_candidates;
            stats.baseline_worker_sec+=proposal.baseline_worker_sec;stats.search_worker_sec+=proposal.search_worker_sec;
            stats.electrical_worker_sec+=proposal.electrical_worker_sec;
            stats.search.searched+=proposal.search.searched;stats.search.expanded+=proposal.search.expanded;
            stats.search.candidates+=proposal.search.candidates;stats.search.unchanged+=proposal.search.unchanged;
        }
        const double committing=elapsed_time();
        commitUnifiedRepairWave(m,trees,jobs,threshold,stats,changed,
            shared_physical_candidate::enabled()?&physical_capture:nullptr);
        stats.commit_sec+=elapsed_time()-committing;
    });
    stats.workers=team.workers;stats.parallel_regions=team.parallel_regions;stats.persistent_team=team.persistent;
    if(sharedDensityCompanionEnabled())
        printf("    [shared-density-companion-summary] jobs=%llu added_candidates=%llu selected=%llu worklist=unchanged\n",
               (unsigned long long)stats.companion_jobs,(unsigned long long)stats.companion_candidates,
               (unsigned long long)stats.companion_selected);
    if(endpointAnchorReuseEnabled()) {
        std::uint64_t builds=0,hits=0;
        for(const auto& [unit,a]:endpoint_anchors){builds+=a.builds;hits+=a.hits;}
        printf("    [endpoint-anchor-reuse] stage=unified slots=%zu builds=%llu hits=%llu lifetime=frozen_epoch\n",
               endpoint_anchors.size(),(unsigned long long)builds,(unsigned long long)hits);
    }
    if(endpoint_workers)
        printf("    [parallel-endpoint-cost] stage=unified workers=%d reused=%llu stale=%llu scope=frozen_repair_epoch\n",
               endpoint_workers->instantiated(),(unsigned long long)stats.endpoint_prepared_reused,
               (unsigned long long)stats.endpoint_prepared_stale);
    if(search_budget::enabled())
        printf("    [selective-grouped] rich_jobs=%llu reduced_jobs=%llu ordinary_offsets=1 sensitive_offsets=3 complete_electrical_acceptance=1\n",
               (unsigned long long)stats.rich_jobs,(unsigned long long)stats.reduced_jobs);
    if(prepared_identity)
        printf("    [local-prepared-identity] stage=unified hits=%llu stale=%llu scope=exclusive_unit_wave resource_pricing=current\n",
               (unsigned long long)stats.prepared_incumbent_hits,
               (unsigned long long)stats.prepared_incumbent_stale);
    return stats;
}
