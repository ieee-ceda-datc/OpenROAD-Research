#pragma once

// Included inside f3dgr::grouped_route, after subsetDieCandidates().  A P1
// decision changes the complete coarse tree and its real portal demand.
// The existing grouped publication bridge subsequently owns HBT planning
// and physical materialization; acceptance here is not a physical commit.
inline std::set<int> p1_cluster_selected;

inline bool p1ClustersEnabled() {
    return p1ClusterEnabled();
}

inline int p1ClusterMinFanout() {
    const char* value = std::getenv("MYGR_P17_P1CLUSTER_MIN_FANOUT");
    return value != nullptr ? std::max(1, std::atoi(value)) : 200;
}

inline bool p1DirectPairCheckEnabled() {
    static const bool enabled=[] {
        const char* flag=std::getenv("MYGR_P1_DIRECT_PAIR_CHECK");
        return flag && std::atoi(flag)!=0;
    }();
    return enabled;
}

// Precondition: the geometric canonicalizer has produced a connected tree,
// with exactly two distinct, unit portal edges and valid resource paths.
// The old copy-and-contract check succeeds iff the borrowed component is a
// nonempty degree-two chain. Its two home components must each contain a pin
// (the terminal-ended check). Work on logical nodes rather than expanding all
// resource vertices again; the serialized candidate itself stays unchanged.
inline bool p1CanonicalPairContract(const Tree& tree) {
    const int count=int(tree.nodes.size());
    if(count==0 || tree.edges.size()+1!=tree.nodes.size()) return false;
    std::vector<int> component(count,-1),degree(count,0);
    auto root=[&](int node) {
        int r=node;
        while(component[r]>=0)r=component[r];
        while(component[node]>=0) {const int next=component[node];component[node]=r;node=next;}
        return r;
    };
    std::vector<int> home_ends;
    int borrowed_edges=0;
    for(const auto& edge:tree.edges) {
        const int a=edge.first,b=edge.second;
        if(a<0 || b<0 || a>=count || b>=count || a==b || edge.path.steps.empty())return false;
        ++degree[a];++degree[b];
        const int da=tree.nodes[a].vertex.die,db=tree.nodes[b].vertex.die;
        const bool portal=edge.path.steps.front().resource.kind==hc::ResourceKind::Portal;
        if(portal) {
            if(edge.path.steps.size()!=1 || (da==tree.home_die)==(db==tree.home_die))return false;
            home_ends.push_back(da==tree.home_die?a:b);
        } else {
            if(da!=db)return false;
            if(da==tree.home_die) {
                int ra=root(a),rb=root(b);
                if(ra!=rb) {
                    if(component[ra]>component[rb])std::swap(ra,rb);
                    component[ra]+=component[rb];component[rb]=ra;
                }
            }
            else ++borrowed_edges;
        }
    }
    if(home_ends.size()!=2 || borrowed_edges==0)return false;
    for(int u=0;u<count;++u)
        if(tree.nodes[u].vertex.die!=tree.home_die && degree[u]!=2)return false;
    const int left=root(home_ends[0]),right=root(home_ends[1]);
    if(left==right)return false;
    bool left_pin=false,right_pin=false;
    for(int u=0;u<count && !(left_pin && right_pin);++u)
        if(tree.nodes[u].required && tree.nodes[u].vertex.die==tree.home_die) {
            const int r=root(u);left_pin|=r==left;right_pin|=r==right;
        }
    return left_pin && right_pin;
}

// Keep the serialized representation expected by commit_grouped_mls_excursions:
// each HBT is its own unit portal edge.  The macro contraction is useful as a
// validation on a copy, but must not replace this publishable representation.
inline bool p1ClusterCanonicalCandidate(const Model& m, const Tree& old,
                                        Tree& candidate) {
    if (old.home_die < 0 || old.home_die >= m.resources.dies ||
        candidate.home_die != old.home_die)
        return false;
    candidate.allow_metal_sharing = false;
    candidate.single_hbt_pair_only = true;
    candidate.paired_hbt_macro_contracted = false;
    // The cut generator prunes obsolete leaf edges.  Remove their now-unused
    // Steiner nodes before the canonicalizer's logical E=N-1 preflight.
    std::vector<int> degree(candidate.nodes.size(), 0);
    for (const auto& edge : candidate.edges) {
        if (edge.first < 0 || edge.second < 0 ||
            edge.first >= static_cast<int>(degree.size()) ||
            edge.second >= static_cast<int>(degree.size()))
            return false;
        ++degree[edge.first];
        ++degree[edge.second];
    }
    std::vector<int> remap(candidate.nodes.size(), -1);
    std::vector<hc::TreeNode> nodes;
    for (std::size_t index = 0; index < candidate.nodes.size(); ++index) {
        if (degree[index] == 0) {
            if (candidate.nodes[index].required) return false;
            continue;
        }
        remap[index] = static_cast<int>(nodes.size());
        nodes.push_back(candidate.nodes[index]);
    }
    for (auto& edge : candidate.edges) {
        edge.first = remap[edge.first];
        edge.second = remap[edge.second];
    }
    candidate.nodes.swap(nodes);
    hc::GeometricCanonicalizationStats stats;
    if (!hc::canonicalizeGeometricResourceTree(m.resources, candidate, &stats) ||
        stats.cycle_resources != 0)
        return false;

    std::set<Vertex> required;
    for (const auto& node : candidate.nodes)
        if (node.required) required.insert(node.vertex);
    for (const auto& node : old.nodes)
        if (node.required && required.count(node.vertex) == 0) return false;

    std::set<int> sites;
    int portals = 0;
    for (const auto& edge : candidate.edges) {
        for (const auto& step : edge.path.steps) {
            const double cap = m.resources.capacity(step.resource);
            const double use = gdemand(m, step.resource);
            if (!std::isfinite(cap) || !std::isfinite(use) ||
                cap <= 0.0 || use < -1.0e-9)
                return false;
            if (step.resource.kind != hc::ResourceKind::Portal) continue;
            // Distinct, actually available sites; never a free-fraction gate.
            if (edge.path.steps.size() != 1 || use + 1.0 > cap + 1.0e-9 ||
                !sites.insert(step.resource.index).second)
                return false;
            ++portals;
        }
    }
    if (portals != 2 || sites.size() != 2) return false;
    candidate.allow_metal_sharing = true;
    candidate.single_hbt_pair_only = true;
    if(p1DirectPairCheckEnabled()) {
        const bool valid=p1CanonicalPairContract(candidate);
        if(diagnostics::runtimeChecks()) {
            Tree contracted=candidate;
            const bool checked=hc::terminalEndedMetalSharingTreeContract(candidate) &&
                hc::contractMetalSharingPair(m.resources,contracted);
            if(valid!=checked)throw std::logic_error("P1 direct pair contract disagrees with expanded check");
        }
        return valid;
    }
    if (!hc::terminalEndedMetalSharingTreeContract(candidate)) return false;
    Tree contracted = candidate;
    return hc::contractMetalSharingPair(m.resources, contracted);
}

// Each worker owns one candidate and result slot. The caller has already
// released the incumbent; resource demand/capacity, peers, AP and electrical
// inputs remain unchanged until this entire batch joins and reduces serially.
inline P1CandidateEvaluation p1ClusterEvaluateOne(
        const Model& m,int id,const Tree& old,Tree& candidate) {
    P1CandidateEvaluation scored;
    scored.canonical=p1ClusterCanonicalCandidate(m,old,candidate);
    if(scored.canonical) scored.score=evaluate(m,id,candidate,false);
    return scored;
}

inline std::vector<P1CandidateEvaluation> p1ClusterEvaluateCandidates(
        const Model& m, int id, const Tree& old, std::vector<Tree>& offers,
        int* worker_count = nullptr) {
    std::vector<P1CandidateEvaluation> result(offers.size());
    if (worker_count) *worker_count = 1;
    const char* probe = std::getenv("MYGR_PROBE_LVL");
    // The legacy level diagnostic has a non-atomic static shown counter.
    // Existing caller-local DemandView state cannot be inherited by workers.
    const bool parallel = offers.size() > 1 && !omp_in_parallel() &&
        demand_view == nullptr && omp_get_max_threads() > 1 &&
        !(probe && std::atoi(probe) > 0);
    #pragma omp parallel if(parallel)
    {
        struct RestoreView {DemandView* previous; ~RestoreView(){demand_view=previous;}} restore{demand_view};
        if (parallel) demand_view=nullptr;
        #pragma omp single
        { if (worker_count) *worker_count = omp_get_num_threads(); }
        #pragma omp for schedule(dynamic,1)
        for (std::size_t index = 0; index < offers.size(); ++index) {
            try {
                result[index]=p1ClusterEvaluateOne(m,id,old,offers[index]);
            } catch (...) {
                result[index].error = std::current_exception();
            }
        }
    }
    // Exceptions cannot leave an OpenMP worker; preserve original index order
    // and let the serial caller restore the ripped-up incumbent before failing.
    for (const auto& scored : result)
        if (scored.error) std::rethrow_exception(scored.error);
    return result;
}

inline void p1ClusterAccumulateCandidates(P1CandidateSelection& result,
        const std::vector<P1CandidateEvaluation>& scored,
        double incumbent_cost,double fee,std::size_t ordinal_offset=0) {
    for(std::size_t i=0;i<scored.size();++i)
        p1ClusterAccumulateRanking(result,p1CandidateRanking(scored[i]),
                                   incumbent_cost,fee,ordinal_offset+i);
}

inline P1CandidateSelection p1ClusterSelectCandidate(
        const std::vector<P1CandidateEvaluation>& scored,
        double incumbent_cost, double fee) {
    P1CandidateSelection result;
    p1ClusterAccumulateCandidates(result,scored,incumbent_cost,fee);
    return result;
}

inline int p1ClusterStreamBatchSize() {
    const char* value=std::getenv("MYGR_P1_STREAM_BATCH");
    return value?std::max(0,std::atoi(value)):0;
}

// MYGR_CEFF_DECISION_AUDIT=1 (log only, default off): at each P1 decision also score the old tree and every
// canonical candidate with the plain-Elmore evaluator (evaluateLegacy, no Ceff) and count the decisions that differ.
inline bool ceffDecisionAudit() {
    static const bool v=[]{const char* e=std::getenv("MYGR_CEFF_DECISION_AUDIT");return e && std::atoi(e)!=0;}();
    return v;
}
inline long long ceff_audit_nets=0,ceff_audit_eval=0,ceff_audit_changed=0;
inline std::vector<double> ceff_audit_dj;
inline void runP1Clusters(Model& m, std::vector<Tree>& trees,
                          const std::vector<int>* retry_routes=nullptr) {
    if(!retry_routes) p1_cluster_selected.clear();
    if (!p1ClustersEnabled()) return;
    const double start = elapsed_time();
    const int min_fanout = p1ClusterMinFanout();
    const auto& cfg = td::palaTiming();
    long long eligible = 0, candidates = 0, invalid = 0, model_rejects = 0;
    long long price_rejects = 0, selected = 0, empty = 0;
    long long skipped_home = 0, skipped_hbt = 0, skipped_clock = 0;
    long long skipped_fanout = 0, skipped_model = 0;
    double generation_seconds = 0, evaluation_seconds = 0, reduction_seconds = 0;
    double fused_seconds=0,compact_seconds=0;
    const int count = std::min({static_cast<int>(trees.size()),
                                static_cast<int>(nets.size()),
                                static_cast<int>(GROUPED_ROUTE_READY.size())});
    const int work_count=retry_routes?int(retry_routes->size()):count;
    for (int work = 0; work < work_count; ++work) {
        const int id=retry_routes?retry_routes->at(work):work;
        if(id<0 || id>=count) throw std::out_of_range("P1 retry route outside current tree domain");
        if (!GROUPED_ROUTE_READY[id]) continue;
        Tree& old = trees[id];
        const int original = nets[id].original_net_id;
        if (original < 0 || original >= static_cast<int>(cfg.nets.size()) ||
            !cfg.nets[original].active)
            continue;
        const auto& weights = cfg.nets[original];
        if (static_cast<int>(weights.sinks.size()) < min_fanout) {
            ++skipped_fanout;
            continue;
        }
        if (original < static_cast<int>(m.clock_nets.size()) &&
            m.clock_nets[original]) {
            ++skipped_clock;
            continue;
        }
        if (!nets[id].selected_hbt_edges.empty() || hasPortal(old) ||
            m.planar_fallback.count(id) != 0) {
            ++skipped_hbt;
            continue;
        }
        bool single_home = old.home_die >= 0 &&
                           old.home_die < m.resources.dies &&
                           m.resources.dies == 2 && !old.edges.empty();
        for (const auto& node : old.nodes)
            single_home = single_home && node.vertex.die == old.home_die;
        for (const auto& edge : old.edges)
            for (const auto& vertex : edge.path.vertices)
                single_home = single_home && vertex.die == old.home_die;
        if (!single_home) {
            ++skipped_home;
            continue;
        }
        ++eligible;
        const char* name = original < static_cast<int>(db::nets.size())
            ? db::nets[original].name.c_str() : "?";
        const auto old_use = m.usage(id, old);
        m.add(old_use, -1.0);
        const auto base = evaluate(m, id, old);
        if (!base.valid || !std::isfinite(base.cost) || !base.ceff_used) {
            ++skipped_model;
            m.add(old_use, 1.0);
            const auto fallback=ceff_baseline_linear_fallback.find(original);
            const Evaluation& diagnostic=fallback!=ceff_baseline_linear_fallback.end()?
                fallback->second:base;
            const char* mode=fallback!=ceff_baseline_linear_fallback.end()?"linear_whole_net":
                base.valid?"linear_unmodelled":"invalid";
            printf("    [p1cluster] net=%s id=%d sinks=%zu chosen=home "
                   "reason=%s candidates=0 ceff_used=%d baseline_valid=%d "
                   "baseline_mode=%s J_home=%.9g",
                   name, id, weights.sinks.size(),
                   !base.valid || !std::isfinite(base.cost)
                       ? "invalid_baseline" : fallback!=ceff_baseline_linear_fallback.end()?
                           "ceff_baseline_unsupported":"ceff_unavailable",
                   static_cast<int>(base.ceff_used),int(base.valid),mode,
                   base.valid?base.cost:std::numeric_limits<double>::quiet_NaN());
            printCeffEvaluationDiagnostic(diagnostic);printf("\n");
            continue;
        }

        // Price the actual signed occupancy change, including previously
        // accepted coarse pairs.  The historical pair quota reserves an M2
        // pair and therefore is not the official excess-price boundary.
        const double used_before = static_cast<double>(three_d_hbt_used_count) +
                                   2.0 * m.excursion_pairs;
        const double fee = routing_objective::config().hbt_excess_um *
            (f3dgr::routingHbtOfficialExcessUnits(
                 used_before + 2.0, static_cast<double>(three_d_hbt_total)) -
             f3dgr::routingHbtOfficialExcessUnits(
                 used_before, static_cast<double>(three_d_hbt_total)));
        int generation_workers = 1, evaluation_workers = 1;
        const double generation_start = elapsed_time();
        std::vector<Tree> offers;
        std::vector<P1CandidateEvaluation> scored;
        P1CandidateSelection selection;
        Evaluation best_eval;
        Tree best;
        std::size_t candidate_count=0,peak_batch=0;
        double net_generation=0,net_evaluation=0,net_reduction=0;
        double net_fused=0,net_compact=0;
        P1CutTrace cut_trace;
        std::ofstream cut_scores;
        std::string cut_prefix;
        if(const char* directory=std::getenv("MYGR_P1_CUT_TRACE_DIR"); directory && *directory) {
            const char* threshold=std::getenv("MYGR_P1_CUT_TRACE_MIN_SINKS");
            const int minimum=threshold?std::max(1,std::atoi(threshold)):10000;
            if(int(weights.sinks.size())>=minimum) {
                static std::map<int,int> visits;
                cut_prefix=std::string(directory)+"/net_"+std::to_string(original)+
                    "_visit_"+std::to_string(visits[original]++);
                if(std::ifstream(cut_prefix+".scores.tsv"))
                    throw std::runtime_error("P1 cut trace refuses to overwrite evidence");
                cut_scores.open(cut_prefix+".scores.tsv");
                cut_scores.exceptions(std::ios::badbit|std::ios::failbit);
                cut_scores<<std::setprecision(17)<<"# net="<<name<<" route="<<id
                    <<" J_home="<<base.cost<<" fee="<<fee<<'\n'
                    <<"ordinal\tcut\tcanonical\tvalid\tceff_used\tJ\tloss_ps\twire_um\tvia_um\thbt_um\tceff_ff\tsource_delay_ps\tsource_slew_ps\tfailure\n";
            }
        }
        auto trace_scores=[&](const std::vector<P1CandidateEvaluation>& values,std::size_t offset) {
            if(cut_prefix.empty())return;
            if(values.size()!=cut_trace.generated.size())
                throw std::logic_error("P1 cut trace candidate identity mismatch");
            for(std::size_t i=0;i<values.size();++i) {
                const auto& v=values[i];const auto& e=v.score;
                cut_scores<<offset+i<<'\t'<<cut_trace.generated[i]<<'\t'<<v.canonical<<'\t'
                    <<e.valid<<'\t'<<e.ceff_used<<'\t'<<e.cost+fee<<'\t'<<e.loss_ps<<'\t'
                    <<e.pt_wire_um<<'\t'<<e.pt_via_um<<'\t'<<e.pt_hbt_um<<'\t'
                    <<e.ceff_result.ceff<<'\t'<<e.ceff_result.delay_ps<<'\t'
                    <<e.ceff_pricing.output_slew_ps<<'\t'<<e.failure_stage<<'\n';
            }
        };
        // Audit mode deliberately keeps all trees for its second evaluator.
        const int stream_batch=ceffDecisionAudit()?0:p1ClusterStreamBatchSize();
        const char* fused_flag=std::getenv("MYGR_P1_FUSED_PIPELINE");
        const bool fused=stream_batch>0 && fused_flag && std::atoi(fused_flag)!=0 &&
            p1FusedPipelineSupported();
        const char* compact_flag=std::getenv("MYGR_P1_COMPACT_PIPELINE");
        const bool compact=compact_flag && std::atoi(compact_flag)!=0 &&
            !ceffDecisionAudit() && cut_prefix.empty() && p1FusedPipelineSupported();
        try {
            if(compact) {
                P1CompactPipeline pipeline;pipeline.fee=fee;
                subsetDieCandidates(m,id,old,base,nullptr,true,&generation_workers,
                                    0,nullptr,nullptr,nullptr,&pipeline);
                candidate_count=pipeline.ranks.size();
                peak_batch=candidate_count?std::min(candidate_count,std::size_t(generation_workers)):0;
                selection=std::move(pipeline.selection);best=std::move(pipeline.best);
                best_eval=std::move(pipeline.best_eval);
                evaluation_workers=generation_workers;
                net_compact=elapsed_time()-generation_start;
            } else if(stream_batch>0) {
                std::vector<P1CandidateEvaluation> fused_batch_scores;
                const std::function<void(std::vector<Tree>&)> consume=[&](std::vector<Tree>& batch) {
                    const double evaluation_start=elapsed_time();
                    auto batch_scores=fused?std::move(fused_batch_scores):
                        p1ClusterEvaluateCandidates(m,id,old,batch,&evaluation_workers);
                    const double reduction_start=elapsed_time();
                    if(!fused) net_evaluation+=reduction_start-evaluation_start;
                    trace_scores(batch_scores,candidate_count);
                    // Feed EVERY ordinal into the same running selection. A
                    // per-batch argmin would change non-transitive 1e-8 ties.
                    p1ClusterAccumulateCandidates(selection,batch_scores,base.cost,fee,candidate_count);
                    if(selection.best_index>=static_cast<int>(candidate_count)) {
                        const auto local=selection.best_index-candidate_count;
                        best_eval=std::move(batch_scores.at(local).score);
                        best=std::move(batch.at(local));
                    }
                    candidate_count+=batch.size();
                    peak_batch=std::max(peak_batch,batch.size());
                    net_reduction+=elapsed_time()-reduction_start;
                };
                subsetDieCandidates(m,id,old,base,nullptr,true,&generation_workers,stream_batch,&consume,
                                    cut_prefix.empty()?nullptr:&cut_trace,fused?&fused_batch_scores:nullptr);
                if(fused) {
                    net_fused=elapsed_time()-generation_start-net_reduction;
                    evaluation_workers=generation_workers;
                } else net_generation=elapsed_time()-generation_start-net_evaluation-net_reduction;
            } else {
                offers = subsetDieCandidates(m, id, old, base, nullptr, true, &generation_workers,
                                             0,nullptr,cut_prefix.empty()?nullptr:&cut_trace);
                const double generated_at=elapsed_time();
                scored = p1ClusterEvaluateCandidates(m, id, old, offers, &evaluation_workers);
                trace_scores(scored,0);
                const double evaluated_at=elapsed_time();
                candidate_count=peak_batch=offers.size();
                selection=p1ClusterSelectCandidate(scored,base.cost,fee);
                net_generation=generated_at-generation_start;
                net_evaluation=evaluated_at-generated_at;
                net_reduction=elapsed_time()-evaluated_at;
            }
        } catch (...) {
            m.add(old_use, 1.0);
            throw;
        }
        if(!cut_prefix.empty()) {
            std::ofstream cuts(cut_prefix+".cuts.tsv");
            cuts.exceptions(std::ios::badbit|std::ios::failbit);
            cuts<<std::setprecision(17)<<"cut\tnode\tparent\tsinks\tx\ty\troot_x\troot_y\tsink_cap_ff\tsink_weight\tmax_sink_weight\n";
            for(std::size_t i=0;i<cut_trace.cuts.size();++i) {
                const auto& c=cut_trace.cuts[i];
                cuts<<i<<'\t'<<c.node<<'\t'<<c.parent<<'\t'<<c.sinks<<'\t'<<c.x<<'\t'
                    <<c.y<<'\t'<<c.root_x<<'\t'<<c.root_y<<'\t'<<c.sink_cap_ff<<'\t'
                    <<c.sink_weight<<'\t'<<c.max_sink_weight<<'\n';
            }
            cut_scores<<"# best_ordinal="<<selection.best_index<<" J_best="<<selection.best_cost<<'\n';
        }
        candidates += static_cast<long long>(candidate_count);
        if (candidate_count==0) ++empty;
        const double audit_start=elapsed_time();
        if (ceffDecisionAudit()) {
            ++ceff_audit_nets;
            try {
                const auto base_e = evaluateLegacy(m, id, old, false);
                if (base_e.valid && std::isfinite(base_e.cost)) {
                    double best_e = std::numeric_limits<double>::infinity();int idx_e = -1;
                    std::vector<double> cost_e(offers.size(), std::numeric_limits<double>::quiet_NaN());
                    for (std::size_t i = 0; i < offers.size(); ++i) {
                        if (!scored[i].canonical) continue;
                        const auto ev = evaluateLegacy(m, id, offers[i], false);
                        if (!ev.valid || !std::isfinite(ev.cost + fee)) continue;
                        cost_e[i] = ev.cost + fee;
                        if (cost_e[i] < best_e - 1.0e-8) {best_e = cost_e[i];idx_e = (int)i;}
                    }
                    const bool take_c = selection.best_index >= 0 && selection.best_cost < base.cost - 1.0e-8;
                    const bool take_e = idx_e >= 0 && best_e < base_e.cost - 1.0e-8;
                    ++ceff_audit_eval;
                    if (take_c != take_e || (take_c && selection.best_index != idx_e)) ++ceff_audit_changed;
                    if (take_c && std::isfinite(cost_e[selection.best_index]))  // gain of the Ceff choice: Ceff J minus Elmore J
                        ceff_audit_dj.push_back((base.cost - selection.best_cost) - (base_e.cost - cost_e[selection.best_index]));
                }
            } catch (...) {}
        }
        net_reduction+=elapsed_time()-audit_start;
        generation_seconds += net_generation;
        evaluation_seconds += net_evaluation;
        reduction_seconds += net_reduction;
        fused_seconds+=net_fused;compact_seconds+=net_compact;
        const auto net_invalid = selection.invalid, net_model = selection.model,
                   net_price = selection.price;
        const double best_cost = selection.best_cost;
        const int best_index = selection.best_index;
        const auto& failure_counts = selection.failure_counts;
        if (!compact && stream_batch==0 && best_index >= 0) {
            best_eval = std::move(scored[best_index].score);
            best = std::move(offers[best_index]);
        }
        printf("    [p1cluster-work] net=%s id=%d candidates=%zu "
               "generation_sec=%.6f evaluation_sec=%.6f reduction_sec=%.6f "
               "generation_workers=%d evaluation_workers=%d stream_batch=%d peak_batch=%zu fused=%d fused_sec=%.6f compact=%d compact_sec=%.6f\n",
               name, id, candidate_count,net_generation,net_evaluation,net_reduction,
               generation_workers, evaluation_workers,stream_batch,peak_batch,int(fused && !compact),net_fused,int(compact),net_compact);
        invalid += net_invalid;
        model_rejects += net_model;
        price_rejects += net_price;
        const bool take = best_index >= 0 && best_cost < base.cost - 1.0e-8;
        if (take) {
            m.planar_fallback[id] = old;
            m.excursion_gain[id] = base.cost - best_cost;
            old = std::move(best);
            ++m.excursion_pairs;
            p1_cluster_selected.insert(id);
            ++selected;
            m.add(m.usage(id, old), 1.0);
        } else {
            m.add(old_use, 1.0);
        }
        const auto& before = base.ceff_result;
        const auto& after = best_eval.ceff_result;
        const double missing = std::numeric_limits<double>::quiet_NaN();
        printf("    [p1cluster] net=%s id=%d sinks=%zu chosen=%s "
               "candidate=%d candidates=%zu invalid=%lld model_rejects=%lld "
               "price_rejects=%lld J_home=%.9g J_chain=%.9g dJ=%.9g "
               "excess_fee_um=%.9g C_home=%.9g C_chain=%.9g "
               "near_home=%.9g near_chain=%.9g rpi_home=%.9g rpi_chain=%.9g "
               "far_home=%.9g far_chain=%.9g ceff_home=%.9g ceff_chain=%.9g "
               "driver_home_ps=%.9g driver_chain_ps=%.9g "
               "slew_home_ps=%.9g slew_chain_ps=%.9g "
               "max_slew_home_ps=%.9g max_slew_chain_ps=%.9g "
               "input_rf_home=%d output_rf_home=%d input_rf_chain=%d output_rf_chain=%d "
               "response_scope=max_delay_RF max_slew_scope=all_arc_all_RF\n",
               name, id, weights.sinks.size(), take ? "chain" : "home",
               best_index, candidate_count, net_invalid, net_model, net_price,
               base.cost, best_index >= 0 ? best_cost : missing,
               best_index >= 0 ? best_cost - base.cost : missing, fee,
               before.y.y1, best_index >= 0 ? after.y.y1 : missing,
               before.pi.c_near, best_index >= 0 ? after.pi.c_near : missing,
               before.pi.rpi, best_index >= 0 ? after.pi.rpi : missing,
               before.pi.c_far, best_index >= 0 ? after.pi.c_far : missing,
               before.ceff, best_index >= 0 ? after.ceff : missing,
               before.delay_ps, best_index >= 0 ? after.delay_ps : missing,
               before.slew_ps, best_index >= 0 ? after.slew_ps : missing,
               base.ceff_pricing.output_slew_ps,
               best_index >= 0 ? best_eval.ceff_pricing.output_slew_ps : missing,
               base.ceff_pricing.input_rf,base.ceff_pricing.output_rf,
               best_index >= 0 ? best_eval.ceff_pricing.input_rf : -1,
               best_index >= 0 ? best_eval.ceff_pricing.output_rf : -1);
        for(const auto& [stage,count]:failure_counts)
            printf("    [p1cluster-failures] net=%s id=%d failure_stage=%s "
                   "candidates=%lld candidate_fallback=0\n",name,id,stage.c_str(),count);
    }
    if (ceffDecisionAudit()) {
        std::sort(ceff_audit_dj.begin(), ceff_audit_dj.end());
        printf("    [ceff-decisions] nets=%lld evaluated=%lld argmin_changed=%lld dJ_ceff_vs_elmore_p50=%.6g n_dJ=%zu\n",
               ceff_audit_nets, ceff_audit_eval, ceff_audit_changed,
               ceff_audit_dj.empty() ? 0.0 : ceff_audit_dj[ceff_audit_dj.size() / 2], ceff_audit_dj.size());
    }
    printf("    [p1cluster-summary] enabled=1 all_cuts=1 min_fanout=%d eligible=%lld "
           "candidates=%lld invalid=%lld model_rejects=%lld price_rejects=%lld "
           "plan_accepted=%lld no_candidates=%lld skipped_home=%lld "
           "skipped_hbt=%lld skipped_clock=%lld skipped_fanout=%lld "
           "skipped_model=%lld pairs=%d pair_quota=%d seconds=%.3f "
           "generation_sec=%.6f evaluation_sec=%.6f reduction_sec=%.6f fused_sec=%.6f compact_sec=%.6f\n",
           min_fanout, eligible, candidates, invalid, model_rejects,
           price_rejects, selected, empty, skipped_home, skipped_hbt,
           skipped_clock, skipped_fanout, skipped_model, m.excursion_pairs,
           excursion_budget_pairs, elapsed_time() - start,
           generation_seconds, evaluation_seconds, reduction_seconds,fused_seconds,compact_seconds);
    fflush(stdout);
}

// ---- MYGR_TREE3D_POSTP1=2 (default off): R3b order.  P1 above ran on the pre-joint production tree (HBT sites = off).  Here, for gated high-fanout
// nets, the published tree is turned into a rooted gcell skeleton (home-die nodes; the P1 chain = other-die wire + 2 HBT collapsed to ONE fixed
// edge whose ohm/fF/um come from the published path), the SAME joint attach (topology.hpp tree3d_joint_cpu, seeded with root + the fixed chain
// edge) regrows the home-die trees around those fixed HBT terminals, and the result is converted back (unchanged home edges keep their old
// paths; portal/away edges are copied verbatim, so the HBT sites are identical by construction).  Accept only if the grouped evaluate() J
// (Ceff, the same J P1 used; cost units um-equivalent) strictly drops; ledger handled as in runP1Clusters (rip old use, evaluate, add chosen).
// Not modelled: the N9b congestion term inside the attach (no CongestionAwareSteinerContext after construct); evaluate() prices real congestion.
inline hc::Path p1PostReversePath(hc::Path p) {
    std::reverse(p.vertices.begin(), p.vertices.end());
    std::reverse(p.steps.begin(), p.steps.end());
    for (auto& s : p.steps) std::swap(s.from, s.to);
    return p;
}

inline void runPostP1Tree3d(Model& m, std::vector<Tree>& trees) {
    if (tree3d_postp1_level_host() != 2 || !p1ClustersEnabled()) return;
    using PXY = std::pair<int, int>;
    const auto& cfg = td::palaTiming();
    auto& elec = tree_timing_electrical_host();
    const auto& gate = tree3d_gate_host();
    const int min_fanout = p1ClusterMinFanout();
    const double c_h_um = 8.0 * routing_objective::config().congestion_um;
    long long nets_seen = 0, chained_seen = 0, changed = 0, rejected = 0, unchanged = 0, skipped = 0;
    struct Rec { std::string name; int chained; double before, after, tj_before, tj_after; int accepted; int s0, s1, t0, t1; int why; };
    std::vector<Rec> recs;
    const int count = std::min({static_cast<int>(trees.size()), static_cast<int>(nets.size()),
                                static_cast<int>(GROUPED_ROUTE_READY.size())});
    for (int id = 0; id < count; ++id) {
        if (!GROUPED_ROUTE_READY[id]) continue;
        const int original = nets[id].original_net_id;
        if (original < 0 || original >= static_cast<int>(cfg.nets.size()) || !cfg.nets[original].active ||
            static_cast<int>(cfg.nets[original].sinks.size()) < min_fanout ||
            original >= static_cast<int>(gate.size()) || !gate[original]) continue;
        ++nets_seen;
        const bool chained = p1_cluster_selected.count(id) != 0;
        Tree& old = trees[id];
        const auto& w = cfg.nets[original];
        const auto ein = elec.find(original);
        const int home = old.home_die, N = static_cast<int>(old.nodes.size());
        if (ein == elec.end() || home < 0 || N < 3 || !nets[id].selected_hbt_edges.empty() ||
            (!chained && hasPortal(old)) || m.planar_fallback.count(id) != (chained ? 1u : 0u)) {++skipped; continue;}
        // ---- Tree -> skeleton (fail-closed: any unsupported shape is skipped, never guessed)
        std::vector<char> is_home(N);
        for (int i = 0; i < N; ++i) is_home[i] = old.nodes[i].vertex.die == home;
        std::vector<int> portal_edges, away_edges, home_edges;
        bool bad = false;
        for (int e = 0; e < static_cast<int>(old.edges.size()); ++e) {
            const auto& ed = old.edges[e];
            const bool a = is_home[ed.first], b = is_home[ed.second];
            bool portal = false, all_home = true;
            for (const auto& st : ed.path.steps) {
                portal = portal || st.resource.kind == hc::ResourceKind::Portal;
                all_home = all_home && st.from.die == home && st.to.die == home;
            }
            if (portal) {if (ed.path.steps.size() != 1 || a == b) bad = true; portal_edges.push_back(e);}
            else if (!a && !b) away_edges.push_back(e);
            else if (a != b || !all_home) bad = true;
            else home_edges.push_back(e);
        }
        if (chained ? portal_edges.size() != 2 : (!portal_edges.empty() || !away_edges.empty())) bad = true;
        int root_node = -1;
        for (int i = 0; i < N; ++i)
            if (old.nodes[i].vertex == Vertex{w.driver[0], {w.driver[1], w.driver[2]}}) root_node = i;
        if (bad || root_node < 0 || !is_home[root_node]) {++skipped; continue;}
        std::map<PXY, int> sk_of;  // home point -> raw skeleton id
        std::vector<PXY> raw;
        auto sk_id = [&](const Vertex& v) {
            const PXY p{v.point.x, v.point.y};
            auto f = sk_of.find(p);
            if (f != sk_of.end()) return f->second;
            sk_of[p] = static_cast<int>(raw.size());
            raw.push_back(p);
            return sk_of[p];
        };
        for (int i = 0; i < N; ++i) if (is_home[i]) sk_id(old.nodes[i].vertex);
        struct RawEdge {int a, b; bool fixed; double r, c, l;};
        std::vector<RawEdge> redges;
        for (int e : home_edges) {
            const int a = sk_id(old.nodes[old.edges[e].first].vertex), b = sk_id(old.nodes[old.edges[e].second].vertex);
            if (a != b) redges.push_back({a, b, false, 0, 0, 0});
        }
        int sites_before[2] = {-1, -1};
        if (chained) {
            double R = 0, C = 0, L = 0;
            int ends[2] = {-1, -1}, k = 0;
            for (int e : portal_edges) {
                const auto& ed = old.edges[e];
                R += cfg.hbt_r; C += cfg.hbt_c; L += c_h_um;
                ends[k] = sk_id(old.nodes[is_home[ed.first] ? ed.first : ed.second].vertex);
                sites_before[k++] = ed.path.steps[0].resource.index;
            }
            for (int e : away_edges)
                for (const auto& st : old.edges[e].path.steps) {
                    const int g = m.group(st.resource);
                    const double len = m.length(st.from, st.to);
                    R += m.rc.layers[g].r_ohm_per_um * len; C += m.rc.layers[g].c_ff_per_um * len; L += len;
                }
            if (ends[0] == ends[1]) {++skipped; continue;}
            redges.push_back({ends[0], ends[1], true, R, C, L});
        }
        const int root_raw = sk_id(old.nodes[root_node].vertex);
        std::vector<std::vector<int>> adj(raw.size());
        for (int i = 0; i < static_cast<int>(redges.size()); ++i) {adj[redges[i].a].push_back(i); adj[redges[i].b].push_back(i);}
        Tree3dSeed sd;
        std::vector<int> new_of(raw.size(), -1);
        {
            Tree3dSkel& o = sd.orig;
            new_of[root_raw] = 0; o.pos.push_back(raw[root_raw]); o.par.push_back(-1); o.fixed.push_back(0);
            o.fr.push_back(0); o.fc.push_back(0); o.fl.push_back(0);
            for (size_t h = 0; h < o.pos.size(); ++h) {
                int cur = -1;
                for (int r = 0; r < static_cast<int>(raw.size()); ++r) if (new_of[r] == static_cast<int>(h)) cur = r;
                for (int ei : adj[cur]) {
                    const auto& re = redges[ei];
                    const int nb = re.a == cur ? re.b : re.a;
                    if (new_of[nb] >= 0) continue;
                    new_of[nb] = static_cast<int>(o.pos.size());
                    o.pos.push_back(raw[nb]); o.par.push_back(static_cast<int>(h)); o.fixed.push_back(re.fixed ? 1 : 0);
                    o.fr.push_back(re.r); o.fc.push_back(re.c); o.fl.push_back(re.l);
                }
            }
            if (o.pos.size() != raw.size() || redges.size() + 1 != raw.size()) {++skipped; continue;}  // disconnected or cyclic
        }
        {   // seed = root (+ chain parent end) + chain child end with the fixed edge
            Tree3dSkel& s = sd.seed; const Tree3dSkel& o = sd.orig;
            s.pos.push_back(o.pos[0]); s.par.push_back(-1); s.fixed.push_back(0); s.fr.push_back(0); s.fc.push_back(0); s.fl.push_back(0);
            for (size_t v = 1; v < o.pos.size() && chained; ++v) if (o.fixed[v]) {
                int pi = 0;
                if (o.pos[o.par[v]] != o.pos[0]) {
                    s.pos.push_back(o.pos[o.par[v]]); s.par.push_back(0); s.fixed.push_back(0); s.fr.push_back(0); s.fc.push_back(0); s.fl.push_back(0);
                    pi = 1;
                }
                s.pos.push_back(o.pos[v]); s.par.push_back(pi); s.fixed.push_back(1); s.fr.push_back(o.fr[v]); s.fc.push_back(o.fc[v]); s.fl.push_back(o.fl[v]);
            }
        }
        std::vector<int> pins;
        for (int i = 0; i < N; ++i) if (is_home[i] && (old.nodes[i].required || i == root_node)) {
            const int key = XY_KEY(old.nodes[i].vertex.point.x, old.nodes[i].vertex.point.y);
            if (std::find(pins.begin(), pins.end(), key) == pins.end()) pins.push_back(key);
        }
        const int root_key = XY_KEY(w.driver[1], w.driver[2]);
        std::vector<std::vector<int>> no_old, out_graph;
        if (!tree3d_joint_cpu(no_old, pins, root_key, ein->second, original, out_graph, nullptr, &sd)) {++skipped; continue;}
        if (chained) ++chained_seen;
        const Tree3dSkel& ns = sd.out;
        if (ns.pos.size() == sd.orig.pos.size() && std::fabs(sd.j_new - sd.j_orig) < 1.0e-9) {++unchanged; continue;}
        // ---- skeleton -> Tree
        std::map<std::pair<PXY, PXY>, hc::Path> old_home;  // (parent point, child point) -> path oriented parent->child
        for (int e : home_edges) {
            const auto& ed = old.edges[e];
            const PXY a{old.nodes[ed.first].vertex.point.x, old.nodes[ed.first].vertex.point.y};
            const PXY b{old.nodes[ed.second].vertex.point.x, old.nodes[ed.second].vertex.point.y};
            old_home[{a, b}] = ed.path; old_home[{b, a}] = p1PostReversePath(ed.path);
        }
        Tree cand = old;
        cand.nodes.clear(); cand.edges.clear();
        std::map<PXY, int> new_idx;
        for (size_t k = 0; k < ns.pos.size(); ++k) {
            hc::TreeNode nd{Vertex{home, {ns.pos[k].first, ns.pos[k].second}}, -1, false};
            for (const auto& on : old.nodes) if (on.vertex == nd.vertex) {nd.required = nd.required || on.required; if (on.required) nd.tag = on.tag;}
            new_idx[ns.pos[k]] = static_cast<int>(cand.nodes.size());
            cand.nodes.push_back(nd);
        }
        std::vector<int> away_new(N, -1);
        bool build_ok = true;
        for (int i = 0; i < N; ++i) if (!is_home[i]) {away_new[i] = static_cast<int>(cand.nodes.size()); cand.nodes.push_back(old.nodes[i]);}
        auto remap_old = [&](int i) {return is_home[i] ? new_idx.at({old.nodes[i].vertex.point.x, old.nodes[i].vertex.point.y}) : away_new[i];};
        for (size_t k = 1; k < ns.pos.size() && build_ok; ++k) {
            const int pk = ns.par[k];
            if (ns.fixed[k]) {
                for (int e : portal_edges) {auto ed = old.edges[e]; ed.first = remap_old(ed.first); ed.second = remap_old(ed.second); cand.edges.push_back(std::move(ed));}
                for (int e : away_edges) {auto ed = old.edges[e]; ed.first = remap_old(ed.first); ed.second = remap_old(ed.second); cand.edges.push_back(std::move(ed));}
                continue;
            }
            hc::Path path;
            auto f = old_home.find({ns.pos[pk], ns.pos[k]});
            if (f != old_home.end()) path = f->second;
            else {
                std::vector<Point> corners{{ns.pos[pk].first, ns.pos[pk].second}};
                if (ns.pos[pk].first != ns.pos[k].first && ns.pos[pk].second != ns.pos[k].second) corners.push_back({ns.pos[k].first, ns.pos[pk].second});
                corners.push_back({ns.pos[k].first, ns.pos[k].second});
                build_ok = makePath(m, home, corners, path);
            }
            cand.edges.emplace_back(pk, static_cast<int>(k), std::move(path), 1.0);
        }
        if (!build_ok) {++skipped; continue;}
        // ---- accept with the grouped (P1) evaluator
        const auto use_old = m.usage(id, old);
        m.add(use_old, -1.0);
        bool accepted = false;
        double before = std::numeric_limits<double>::quiet_NaN(), after = before;
        int why = 0;   // 0 evaluated, 1 base invalid, 2 candidate not canonical (never evaluated: J_chain_after stays nan), 3 candidate evaluate invalid
        int sites_after[2] = {-1, -1};
        try {
            const auto base = evaluate(m, id, old, false);
            before = base.cost;
            const bool canon = !chained || p1ClusterCanonicalCandidate(m, old, cand);
            if (!(base.valid && std::isfinite(base.cost))) why = 1;
            else if (!canon) why = 2;
            if (canon && base.valid && std::isfinite(base.cost)) {
                const auto ne = evaluate(m, id, cand, false);
                after = ne.cost;
                if (!(ne.valid && std::isfinite(ne.cost))) why = 3;
                if (ne.valid && std::isfinite(ne.cost) && ne.cost < base.cost - 1.0e-8) {
                    accepted = true;
                    if (chained) m.excursion_gain[id] += base.cost - ne.cost;
                }
            }
        } catch (...) {
            m.add(use_old, 1.0);
            throw;
        }
        if (accepted) {
            int k = 0;
            for (const auto& ed : cand.edges) for (const auto& st : ed.path.steps)
                if (st.resource.kind == hc::ResourceKind::Portal && k < 2) sites_after[k++] = st.resource.index;
            old = std::move(cand);
            m.add(m.usage(id, old), 1.0);
            ++changed;
        } else {
            m.add(use_old, 1.0);
            ++rejected;
        }
        recs.push_back({db::nets[original].name, chained ? 1 : 0, before, accepted ? after : before, sd.j_orig, sd.j_new, accepted ? 1 : 0,
                        sites_before[0], sites_before[1], sites_after[0], sites_after[1], why});
        if (!accepted) recs.back().after = after;  // report the rejected candidate J too
    }
    printf("    [tree3d-joint] postp1=2 postp1_nets=%lld postp1_chained=%lld postp1_changed=%lld postp1_rejected=%lld postp1_unchanged=%lld postp1_skipped=%lld p1_chain_excluded=%lld\n",
           nets_seen, chained_seen, changed, rejected, unchanged, skipped, tree3d_p1_excluded_host().load());
    std::sort(recs.begin(), recs.end(), [](const Rec& x, const Rec& y) {   // nan-safe strict weak order (a nan J_chain_after, why=2, sorts as |dJ|=0)
        const double dx = std::isfinite(x.after - x.before) ? std::fabs(x.after - x.before) : 0.0;
        const double dy = std::isfinite(y.after - y.before) ? std::fabs(y.after - y.before) : 0.0;
        return dx > dy;});
    for (size_t k = 0; k < recs.size() && k < 20; ++k) {
        const auto& r = recs[k];
        printf("    [tree3d-postp1] %s%zu net=%s chained=%d J_chain_before=%.9g J_chain_after=%.9g treeJ_before=%.6g treeJ_after=%.6g "
               "hbt_sites_before=%d,%d hbt_sites_after=%d,%d accepted=%d why=%d\n", k < 3 ? "top" : "rank", k + 1, r.name.c_str(), r.chained, r.before, r.after,
               r.tj_before, r.tj_after, r.s0, r.s1, r.accepted ? r.t0 : r.s0, r.accepted ? r.t1 : r.s1, r.accepted, r.why);
    }
    fflush(stdout);
}
