#pragma once

#include "shared_endpoint_policy.hpp"

// Included inside grouped_route after repairLocalSparse. A mandatory logical
// unit owns one electrical workspace and at most one in-flight connection.
using LocalUnitKey=std::pair<bool,int>;
inline LocalUnitKey localUnitKey(int id) {
    const int unit=initialUnit(id);return {unit>=0,unit>=0?unit:id};
}
class LocalElectricalCaches {
    const Model& model;
    std::map<LocalUnitKey,std::unique_ptr<FrozenElectricalCache>> units;
 public:
    struct Counts {std::uint64_t hits=0,misses=0,bypassed=0,invalidations=0;};
    explicit LocalElectricalCaches(const Model& m):model(m) {}
    // Planner only. Each worker later mutates only its unit's private map.
    FrozenElectricalCache& forRoute(int id) {
        auto& cache=units[localUnitKey(id)];
        if(!cache) cache=std::make_unique<FrozenElectricalCache>(model,true);
        return *cache;
    }
    // A timing refresh between rounds moves w, rate and the critical set, none of them keys. Counts stay cumulative.
    void clear() {for(auto& item:units) item.second->clear();}
    Counts counts() const {
        Counts total;
        for(const auto& item:units) {
            total.hits+=item.second->hits;total.misses+=item.second->misses;
            total.bypassed+=item.second->bypassed;total.invalidations+=item.second->invalidations;
        }
        return total;
    }
};
struct LocalEpochVisit {
    int wave=0,id=-1,edge=-1;
    Ref hot;Vertex source{},target{};LocalUnitKey unit;
    bool accepted=false,skipped_current=false;
};
struct LocalEpochProposal {
    int id=-1,offset=0;
    Ref hot;LocalSparseConnection cut;FrozenElectricalCache* cache=nullptr;
    std::vector<PatternCandidate> candidates;
    LocalSparseStats search;std::exception_ptr exception;
    bool site2_changed=false;   // TC=2: set on the worker that ran the search (hbt_site2_last_changed is thread_local), consumed by the serial commit
    bool shared_endpoint_ready=false,shared_endpoint=false;
    int fallback_index=-1;
    int accepted_candidate=-1; // provenance only; current complete-J selects it
    double baseline_worker_sec=0,search_worker_sec=0,electrical_worker_sec=0;
    RouteUsageWork usage_work;
    bool exclusive_unit_wave=false;
    FrozenElectricalCache::PreparedIncumbent prepared_incumbent;
    timing::FrozenEndpointAnchor* endpoint_anchor=nullptr;
    struct EndpointDelta {
        double value=std::numeric_limits<double>::quiet_NaN();
        const char* reason="not_prepared";
        bool prepared=false;
    };
    std::vector<std::uint64_t> endpoint_before_key;
    std::vector<EndpointDelta> endpoint_deltas;
};
struct LocalEpochStats {
    std::uint64_t waves=0,jobs=0,attempted=0,accepted=0,borrowed=0;
    std::uint64_t deferred_units=0,skipped_current=0,empty_candidates=0,overflow_rejects=0;
    std::uint64_t unique_connections=0,max_resource_attempts=0,max_wave_jobs=0;
    std::uint64_t parallel_regions=0;
    bool persistent_team=false;
    int workers=1;
    double plan_sec=0,generate_sec=0,commit_sec=0,current_score_sec=0;
    double baseline_worker_sec=0,search_worker_sec=0,electrical_worker_sec=0;
    PatternEpochStats electrical;LocalSparseStats search;
    RouteUsageWork usage_work;
    std::uint64_t endpoint_priced=0,endpoint_unavailable=0;
    std::uint64_t shared_endpoint_jobs=0,shared_endpoint_priced=0;
    std::map<int,std::pair<std::uint64_t,std::uint64_t>> shared_endpoint_routes;
    std::uint64_t endpoint_prepared_reused=0,endpoint_prepared_stale=0;
    std::map<std::string,std::uint64_t> endpoint_failures;
    std::uint64_t prepared_incumbent_hits=0,prepared_incumbent_stale=0;
};
inline bool localPreparedIdentityEnabled() {
    const char* value=std::getenv("MYGR_LOCAL_PREPARED_IDENTITY");
    return value && std::atoi(value)!=0;
}
inline void reportSharedEndpointRoutes(const char* stage,const LocalEpochStats& stats) {
    for(const auto& [id,counts]:stats.shared_endpoint_routes)
        printf("    [shared-endpoint-route] stage=%s route=%d net=%s jobs=%llu priced=%llu\n",
               stage,id,sharingDecisionName(id),(unsigned long long)counts.first,
               (unsigned long long)counts.second);
}
inline bool parallelEndpointCostEnabled() {
    static const bool enabled=[] {
        const char* value=std::getenv("MYGR_PARALLEL_ENDPOINT_COST");
        return value && std::atoi(value)!=0;
    }();
    return enabled && shareEndpointCostEnabled();
}
inline bool sharedEndpointCostEnabled() {
    static const bool enabled=[] {
        const char* value=std::getenv("MYGR_SHARED_ENDPOINT_COST");
        return value && std::atoi(value)!=0;
    }();
    return enabled && shareEndpointCostEnabled();
}
inline bool sharedLocalEndpointRoute(int id,double* influence=nullptr) {
    if(influence) *influence=0;
    const int index=initialUnit(id);
    if(index<0 || index>=int(initial_logical_units.size())) return false;
    const auto& unit=initial_logical_units[index];
    // Match the existing complete finite-response evaluator's supported domain.
    if(unit.side_count!=1 || unit.mode!=grouped_logical_rc::TimingMode::Ceff) return false;
    const int net=unit.source_net;
    const auto& owner=timing::timingOwner();
    const auto& inputs=owner.initialTreeElectricalInputs();
    const auto& reverse=td::palaTiming().nets;
    if(net<0 || net>=int(inputs.size()) || net>=int(db::nets.size()) ||
       net>=int(reverse.size())) return false;
    const auto* identity=owner.initialTreeNetIdentity(net);
    if(!identity) return false;
    const double slack=owner.refreshedDriverSlackPs(net);
    // PALA uses T_clk=1 ps (TimingOwner::preparePala/refresh) and direct net-arc
    // adjoints. These have the same dimensionless scale as guide features;
    // InitialNetTiming weights additionally contain slew prices, so do not use
    // them to estimate downstream endpoint influence.
    return sharedDataEndpointInfluence(inputs[net],*identity,db::nets[net].pin_names,reverse[net],
        std::isfinite(slack) && slack<0 && std::abs(slack)<timing::kTimingInf/2,influence);
}
#include "grouped_shared_physical_capture.hpp"

// Both worker preparation and serial admission use this gate. A proposal is
// confined to one frozen timing epoch; compute its cheap feature summary once.
inline bool localEndpointPoolEligible(LocalEpochProposal& job,const Tree& old) {
    if(!shareEndpointCostEnabled()) return false;
    if(!job.shared_endpoint_ready) {
        job.shared_endpoint=sharedEndpointCostEnabled() && sharedLocalEndpointRoute(job.id);
        job.shared_endpoint_ready=true;
    }
    return job.shared_endpoint ||
        std::any_of(job.candidates.begin(),job.candidates.end(),[&](const auto& candidate) {
            return hasPortal(candidate.tree)!=hasPortal(old);
        });
}
// Only the timer journal is mutable during a finite comparison. Each worker
// owns a private timer for this complete repair epoch; shared RC, source/sink
// models and calibration are read-only until ordered routing commits finish.
inline void prepareLocalEndpointCosts(const Model& m,const Tree& old,
        LocalEpochProposal& job,timing::FrozenTimingTrials* workers,const Evaluation* base=nullptr) {
    const bool eligible=localEndpointPoolEligible(job,old);
    if(!workers || !eligible) return;
    if(!FrozenElectricalCache::patternKey(job.id,old,job.endpoint_before_key)) return;
    job.endpoint_deltas.resize(job.candidates.size());
    timing::FastTimer* timer=nullptr;
    ScopedGroupedEndpointComparison endpoint_pool(m,job.id,old,job.endpoint_anchor,base);
    for(std::size_t i=0;i<job.candidates.size();++i) {
        const auto& candidate=job.candidates[i];
        if(!candidate.electrical.reusable || !candidate.electrical.raw.valid) continue;
        if(!timer) timer=&workers->worker(omp_get_thread_num());
        auto& prepared=job.endpoint_deltas[i];
        prepared.value=endpoint_pool.delta(candidate.tree,prepared.reason,timer,&candidate.electrical.raw);
        prepared.prepared=true;
    }
}
inline void generateLocalEpochProposal(const Model& m,const std::vector<Tree>& trees,
        LocalEpochProposal& job,bool density_pattern,timing::FrozenTimingTrials* endpoint_workers=nullptr) {
    ScopedEndpointResponseRetention retain_response;
    RouteUsageWorkScope usage_scope{job.usage_work};
    DemandView* previous=demand_view;
    struct Restore {DemandView* old;~Restore(){demand_view=old;}} restore{previous};
    try {
        const auto& old=trees[job.id];const Usage use=m.usage(job.id,old);
        DemandView view{&use,nullptr};demand_view=&view;
        const double begin=elapsed_time();
        const auto& base=job.cache->incumbent(job.id,old,true,&use);
        if(job.exclusive_unit_wave)
            job.prepared_incumbent=job.cache->preparedIncumbent(job.id);
        const double priced=elapsed_time();job.baseline_worker_sec+=priced-begin;
        if(!base.valid && std::strcmp(base.failure_stage,"resource_capacity")!=0 &&
           std::strcmp(base.failure_stage,"portal_capacity")!=0) return;
        const bool share=mazeShare() && !hasPortal(old) &&
            (old.home_die==0 || mazeBothHome()) &&
            graph::contest_single_die_metal_sharing_net_cpu(job.id) &&
            nets[job.id].selected_hbt_edges.empty() &&
            !(nets[job.id].original_net_id>=0 && nets[job.id].original_net_id<int(m.clock_nets.size()) &&
              m.clock_nets[nets[job.id].original_net_id]);
        hbt_site2_last_changed=false;
        auto candidates=density_pattern?
            localDensityPatternCandidates(m,job.id,old,base,job.cut,share,job.search):
            localSparseCandidates(m,job.id,old,base,job.cut,job.offset,share,job.search);
        job.site2_changed=hbt_site2_last_changed;
        if(const Tree* fallback=sharingFallback(m,job.id,old,job.cache)) {
            job.fallback_index=int(candidates.size());candidates.push_back(*fallback);
        }
        const double searched=elapsed_time();job.search_worker_sec+=searched-priced;
        for(auto& tree:candidates) {
            PatternCandidate candidate;candidate.tree=std::move(tree);
            candidate.electrical=freezePatternElectrical(m,job.id,candidate.tree,false,true);
            job.candidates.push_back(std::move(candidate));
        }
        prepareLocalEndpointCosts(m,old,job,endpoint_workers,&base);
        job.electrical_worker_sec+=elapsed_time()-searched;
        // Snapshot J/OF never discard a geometry: an earlier commit
        // by another unit can change its current admission.
    } catch(...) {job.exception=std::current_exception();}
}
inline void generateLocalEpoch(const Model& m,const std::vector<Tree>& trees,
        std::vector<LocalEpochProposal>& jobs,bool density_pattern,int* workers=nullptr) {
    bool prepared=false;
    const int threads=groupedFrozenTeamSafe()?omp_get_max_threads():1;
    const auto team=runOrderedFrozenTeam(threads,false,[&](std::size_t& count) {
        count=jobs.size();return !std::exchange(prepared,true);
    },[&](std::size_t i) {generateLocalEpochProposal(m,trees,jobs[i],density_pattern);},[] {});
    if(workers) *workers=team.workers;
}
inline bool commitLocalEpochProposal(Model& m,std::vector<Tree>& trees,
        LocalEpochProposal& job,LocalEpochStats& stats,bool& borrowed,
        SharedPhysicalCapture* physical_capture=nullptr) {
    ScopedEndpointResponseRetention retain_response;
    RouteUsageWorkScope usage_scope{stats.usage_work};
    if(job.exception) std::rethrow_exception(job.exception);
    borrowed=false;job.accepted_candidate=-1;
    if(job.candidates.empty()) {++stats.empty_candidates;return false;}
    auto& old=trees[job.id];const Usage use=m.usage(job.id,old);m.add(use,-1);
    struct Rollback {Model& m;const Usage& use;bool active=true;~Rollback(){if(active)m.add(use,1);}} rollback{m,use};
    double scored_at=elapsed_time();
    const bool prepared_identity=job.exclusive_unit_wave &&
        job.cache->matchesPreparedIncumbent(job.id,job.prepared_incumbent);
    stats.prepared_incumbent_hits+=prepared_identity;
    stats.prepared_incumbent_stale+=job.exclusive_unit_wave && !prepared_identity;
    const auto& base=prepared_identity?
        job.cache->repricePreparedIncumbent(job.id,old,&use):
        job.cache->incumbent(job.id,old,false,&use);
    stats.current_score_sec+=elapsed_time()-scored_at;
    if(!base.valid && std::strcmp(base.failure_stage,"resource_capacity")!=0 &&
       std::strcmp(base.failure_stage,"portal_capacity")!=0) return false;
    const double old_overflow=routing_flow::timing3d()?0.0:localOverflowDelta(m,use);
    const bool old_portal=hasPortal(old);
    const bool finite_pool=base.valid && localEndpointPoolEligible(job,old);
    std::pair<std::uint64_t,std::uint64_t>* shared_counts=nullptr;
    if(finite_pool && job.shared_endpoint) {
        ++stats.shared_endpoint_jobs;
        shared_counts=&stats.shared_endpoint_routes[job.id];++shared_counts->first;
    }
    bool endpoint_before_matches=false;
    if(finite_pool && !job.endpoint_deltas.empty()) {
        if(prepared_identity) endpoint_before_matches=true;
        else {
            std::vector<std::uint64_t> current;
            endpoint_before_matches=FrozenElectricalCache::patternKey(job.id,old,current) &&
                                    current==job.endpoint_before_key;
        }
    }
    if(job.site2_changed) hbt_site2_offered.fetch_add(1);
    double best=base.valid?repairCost(base):std::numeric_limits<double>::infinity();int winner=-1;
    std::shared_ptr<const Usage> winner_usage;
    const bool drtile=MlsDrTile::enabled();long long winner_opened=0;
    ScopedGroupedEndpointComparison endpoint_pool(m,job.id,old,job.endpoint_anchor,&base);
    for(int i=0;i<int(job.candidates.size());++i) {
        auto& candidate=job.candidates[i];
        if(i==job.fallback_index) {
            job.cache->markFallbackReviewed(job.id);++m.reconsidered_pairs;
        }
        PatternResourceAdmission admission(m,job.id,candidate.tree,candidate.electrical,prepared_identity);
        const bool s2_share=job.site2_changed && !old_portal && hasPortal(candidate.tree);   // TC=2 diagnostic: the changed-site share candidate
        if(!routing_flow::timing3d() &&
           localOverflowDelta(m,admission.usage())>old_overflow+1e-9) {
            ++stats.overflow_rejects;if(s2_share) hbt_site2_rej_overflow.fetch_add(1);continue;
        }
        const bool add_pair=!old_portal && hasPortal(candidate.tree);
        double fee=sharingPairTransitionFee(m,job.id,old,candidate.tree);
        long long opened=0;  // MYGR_MLS_DRTILE: away-die DR workers this excursion alone opens
        if(drtile && add_pair) fee+=m.drtile.fee(MlsDrTile::MAZE,MlsDrTile::home(old),candidate.tree,&opened);
        scored_at=elapsed_time();
        auto score=admission.score(stats.electrical);
        if(finite_pool && score.valid) {
            const char* reason="none";
            const double local=repairCost(score),local_delta=score.loss_ps-base.loss_ps;
            double delta;
            const bool prepared=i<int(job.endpoint_deltas.size()) && job.endpoint_deltas[i].prepared;
            if(prepared && endpoint_before_matches && admission.matchesPreparedElectrical()) {
                delta=job.endpoint_deltas[i].value;reason=job.endpoint_deltas[i].reason;
                ++stats.endpoint_prepared_reused;
            } else {
                stats.endpoint_prepared_stale+=prepared;
                delta=endpoint_pool.delta(candidate.tree,reason,nullptr,&score);
            }
            if(std::isfinite(delta)) {
                const double correction=timingUm(job.id)*delta-(score.pt_time_um-base.pt_time_um);
                score.cost+=correction;score.pt_time_um+=correction;
                ++stats.endpoint_priced;
                stats.shared_endpoint_priced+=job.shared_endpoint;
                if(shared_counts) ++shared_counts->second;
            } else {++stats.endpoint_unavailable;++stats.endpoint_failures[reason];}
            if(sharingDecisionTrace(job.id))
                printf("    [share-endpoint-cost] route=%d candidate=%d portal=%d->%d available=%d reason=%s "
                       "local_delta_ps=%.17g endpoint_delta_ps=%.17g J_before=%.17g J_local=%.17g J_endpoint=%.17g\n",
                       job.id,i,int(old_portal),int(hasPortal(candidate.tree)),int(std::isfinite(delta)),reason,
                       local_delta,delta,repairCost(base),local,repairCost(score));
        }
        stats.current_score_sec+=elapsed_time()-scored_at;
        if(s2_share) {   // TC=2 diagnostic: why the changed-site candidate does not win (exclusive reasons, in test order)
            if(!score.valid) hbt_site2_rej_invalid.fetch_add(1);
            else if(!(repairCost(score)+fee<best-1e-8)) {hbt_site2_rej_cost.fetch_add(1);hbt_site2_rej_cost_nanoum.fetch_add((unsigned long long)std::max(0.0,(repairCost(score)+fee-best)*1e9));}
            else if(!guardOk(job.id,score)) hbt_site2_rej_guard.fetch_add(1);
            else if(!hfShareOk(m,job.id,old,candidate.tree)) hbt_site2_rej_hf.fetch_add(1);
        }
        const bool eligible=score.valid && repairCost(score)+fee<best-1e-8 &&
           guardOk(job.id,score) && hfShareOk(m,job.id,old,candidate.tree);
        traceSharingDecision("local",job.id,i,i==job.fallback_index,old,candidate.tree,
                             base,score,fee,best,eligible);
        if(eligible) {
            best=repairCost(score)+fee;winner=i;winner_usage=admission.retainedUsage();winner_opened=opened;
        }
    }
    if(sharingDecisionTrace(job.id))
        printf("    [hbt-decision-selected] stage=local net=%s route=%d candidate=%d fallback=%d "
               "base_J_um=%.12g selected_J_um=%.12g pairs_before=%d p1_before=%d\n",
               sharingDecisionName(job.id),job.id,winner,int(winner>=0 && winner==job.fallback_index),
               repairCost(base),best,m.excursion_pairs,int(p1_cluster_selected.count(job.id)!=0));
    if(winner<0) return false;
    auto& next=job.candidates[winner].tree;
    Usage rebuilt_use;
    if(!winner_usage)rebuilt_use=m.usage(job.id,next);
    else ++route_usage_work.reuses;
    const Usage& next_use=winner_usage?*winner_usage:rebuilt_use;
    if(!old_portal && hasPortal(next)) {
        if(drtile) m.drtile.commit(MlsDrTile::MAZE,MlsDrTile::home(old),next,winner_opened);
        m.planar_fallback[job.id]=old;m.excursion_gain[job.id]=repairCost(base)-best;
        ++m.excursion_pairs;borrowed=true;
        if(job.site2_changed) hbt_site2_applied.fetch_add(1);   // TC=2: the share candidate came from a search whose site set differs from the no-charge shadow
    } else if(old_portal && !hasPortal(next)) {
        m.planar_fallback.erase(job.id);m.excursion_gain.erase(job.id);--m.excursion_pairs;
        p1_cluster_selected.erase(job.id);++m.withdrawn_pairs;
    }
    if(physical_capture) physical_capture->capture(m,job.id,old);
    old=std::move(next);m.add(next_use,1);rollback.active=false;
    job.accepted_candidate=winner;
    job.cache->invalidate(job.id); // after the last use of the baseline reference
    return true;
}
inline void commitLocalEpoch(Model& m,std::vector<Tree>& trees,std::vector<LocalEpochProposal>& jobs,
        double threshold,LocalEpochStats& stats,std::vector<int>& changed,
        std::vector<LocalEpochVisit>* trace=nullptr) {
    for(const auto& job:jobs) if(job.exception) std::rethrow_exception(job.exception);
    for(auto& job:jobs) {
        LocalEpochVisit visit;visit.wave=stats.waves;visit.id=job.id;visit.edge=job.cut.edge;
        visit.hot=job.hot;visit.source=job.cut.source;visit.target=job.cut.target;visit.unit=localUnitKey(job.id);
        if(m.resources.demand(job.hot)<=threshold*m.resources.capacity(job.hot)+1e-9) {
            ++stats.skipped_current;visit.skipped_current=true;
        } else {
            ++stats.attempted;bool borrowed=false;
            if(commitLocalEpochProposal(m,trees,job,stats,borrowed)) {
                ++stats.accepted;if(borrowed) ++stats.borrowed;
                changed.push_back(job.id);visit.accepted=true;
            }
        }
        if(trace) trace->push_back(visit);
    }
}
inline LocalEpochStats runLocalEpochs(Model& m,std::vector<Tree>& trees,
        std::vector<std::pair<Ref,std::vector<int>>>& resources,double threshold,int round,
        std::vector<int>& visits,const std::vector<double>& criticality,LocalElectricalCaches& caches,
        std::vector<int>& changed,std::vector<LocalEpochVisit>* trace=nullptr) {
    const std::size_t resource_window=groupedResourceWindow();
    const bool prepared_identity=localPreparedIdentityEnabled();
    LocalEpochStats stats;std::set<std::tuple<int,Vertex,Vertex>> visited;
    struct Cursor {std::size_t next=0;int attempted=0;bool sorted=false,done=false;};
    std::size_t first=0;bool window_active=false;
    std::vector<Cursor> cursors;std::vector<LocalEpochProposal> jobs;
    // Ends before the caller can refresh STA/calibration between rounds.
    std::map<LocalUnitKey,timing::FrozenEndpointAnchor> endpoint_anchors;
    double generating=0;
    const int threads=groupedFrozenTeamSafe()?omp_get_max_threads():1;
    std::unique_ptr<timing::FrozenTimingTrials> endpoint_workers;
    if(parallelEndpointCostEnabled()) endpoint_workers=std::make_unique<timing::FrozenTimingTrials>(
        timing::timingOwner().frozenGroupedEndpointTimer(),threads);
    const auto team=runOrderedFrozenTeam(threads,routing_flow::timing3d(),[&](std::size_t& size) {
        jobs.clear();
        // Only the caller advances cursors. Exhaust the same finite resource
        // window before advancing; every new wave sees all previous commits.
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
                    if(!GROUPED_ROUTE_READY[id] || initialTimingLocked(id)) {++cursor.next;continue;}
                    const auto unit=localUnitKey(id);
                    if(busy.count(unit)) {++stats.deferred_units;break;}
                    LocalSparseConnection cut;
                    if(!localSparseConnection(trees[id],resource,cut)) {++cursor.next;continue;}
                    const auto ends=std::minmax(cut.source,cut.target);
                    if(!visited.emplace(id,ends.first,ends.second).second) {++cursor.next;continue;}
                    ++cursor.next;++cursor.attempted;++visits[id];busy.insert(unit);
                    LocalEpochProposal job;job.id=id;job.hot=resource;job.cut=cut;
                    job.exclusive_unit_wave=prepared_identity;
                    if(endpointAnchorReuseEnabled())job.endpoint_anchor=&endpoint_anchors[unit];
                    job.offset=(id+round)%4;job.cache=&caches.forRoute(id);jobs.push_back(std::move(job));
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
    },[&](std::size_t index) {generateLocalEpochProposal(m,trees,jobs[index],round==0,endpoint_workers.get());},[&] {
        stats.generate_sec+=elapsed_time()-generating;
    for(const auto& job:jobs) {
        stats.usage_work+=job.usage_work;
        stats.baseline_worker_sec+=job.baseline_worker_sec;stats.search_worker_sec+=job.search_worker_sec;
        stats.electrical_worker_sec+=job.electrical_worker_sec;
        stats.search.searched+=job.search.searched;stats.search.expanded+=job.search.expanded;
        stats.search.candidates+=job.search.candidates;stats.search.unchanged+=job.search.unchanged;
    }
    const double committing=elapsed_time();
    commitLocalEpoch(m,trees,jobs,threshold,stats,changed,trace);
    stats.commit_sec+=elapsed_time()-committing;
    });
    stats.workers=team.workers;stats.parallel_regions=team.parallel_regions;
    stats.persistent_team=team.persistent;
    if(endpointAnchorReuseEnabled()) {
        std::uint64_t builds=0,hits=0;
        for(const auto& [unit,a]:endpoint_anchors){builds+=a.builds;hits+=a.hits;}
        printf("    [endpoint-anchor-reuse] stage=local slots=%zu builds=%llu hits=%llu lifetime=frozen_epoch\n",
               endpoint_anchors.size(),(unsigned long long)builds,(unsigned long long)hits);
    }
    if(endpoint_workers)
        printf("    [parallel-endpoint-cost] stage=local workers=%d reused=%llu stale=%llu scope=frozen_repair_epoch\n",
               endpoint_workers->instantiated(),(unsigned long long)stats.endpoint_prepared_reused,
               (unsigned long long)stats.endpoint_prepared_stale);
    if(prepared_identity)
        printf("    [local-prepared-identity] stage=local hits=%llu stale=%llu scope=exclusive_unit_wave resource_pricing=current\n",
               (unsigned long long)stats.prepared_incumbent_hits,
               (unsigned long long)stats.prepared_incumbent_stale);
    stats.unique_connections=visited.size();return stats;
}
