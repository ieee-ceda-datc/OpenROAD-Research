// MYGR_CRIT_PATHLEN glue, included inside namespace f3dgr::grouped_route after the maze helpers. Default off: critPathLenRound returns at once.
// Price and search: crit_path_len.hpp. Derivation and limits: runs/mls/exp/notes/investigate/inv-10301010-51_crit_pathlen.md.
// One offer per kept route, at the first maze round, after the critical set of the STA after L. Serial and ordered by (-sum w, id), so the
// result does not depend on the thread count. timing3d accepts a valid lower-J
// tree, including tradeoffs among electrical, wire and congestion costs.
// Legacy mode keeps its loss/wire/overflow gates; explicit guards still apply.
// Same HBT-seed/lock exclusions as [sta-reroute]. The deferred home-candidate
// option searches a retained single-die scaffold and scores against its shared incumbent.

struct CritPathLenRecord {int id=-1,family=-1;Vertex root;std::vector<Vertex> sinks;double r_before=0.0,wire_before=0.0;bool comparable=true;};
struct CritPathLenFamily {
    long kept=0,routes=0,exits=0,searched=0,changed=0;double r_before=0.0,r_after=0.0,wire_before=0.0,wire_after=0.0;
};
struct CritPathLenRun {
    long nets_priced=0,searches=0,sinks_rooted=0,tree_changed=0,unlocated=0;
    long exit_seed=0,exit_ready=0,exit_locked=0,exit_portal=0,exit_root=0,exit_weight=0;
    long rej_search=0,rej_invalid=0,rej_loss=0,rej_wire=0,rej_of=0,rej_j=0,rej_guard=0;
    double r_before=0.0,r_after=0.0,wire_before=0.0,wire_after=0.0;      // accepted routes
    double cand_r_before=0.0,cand_r_after=0.0,cand_wire_before=0.0,cand_wire_after=0.0;  // every searched route
    double timing_um=0.0,cost_um=0.0,sec=0.0;std::size_t labels_peak=0;
    CritPathLenFamily family[crit_path_len::kFamilies];
    std::vector<CritPathLenRecord> accepted;
    std::vector<int> deferred_portals;
    long home_offered=0,home_accepted=0;
    long endpoint_priced=0,endpoint_unavailable=0;
    std::map<std::string,long> endpoint_failures;
};
// A critical route can become single-die only after the initial critical
// search has already skipped it. Offer that same search once on the final
// maze image, using its current timing epoch and resource ledger.
inline bool critPathLenDeferredEnabled() {
    static const bool enabled=[] {
        const char* e=std::getenv("MYGR_CRIT_PATHLEN_DEFERRED");
        return e && std::atoi(e)!=0;
    }();
    return enabled;
}
// An optional shared route may retain a poor home scaffold. Optimize that
// scaffold before comparing it with the current shared tree, rather than
// requiring the unoptimized scaffold to win first. Input HBTs stay fixed.
inline bool critPathLenHomeCandidateEnabled() {
    static const bool enabled=[] {
        const char* e=std::getenv("MYGR_CRIT_PATHLEN_HOME_CANDIDATE");
        return e && std::atoi(e)!=0;
    }();
    return enabled;
}
// Searches read the graph with the timing price off, so the term is counted once, from the label.
struct CritPathLenNoTiming {
    CritPathLenNoTiming() {conn_audit_notiming=true;}
    ~CritPathLenNoTiming() {conn_audit_notiming=false;}
};
// R from root to each vertex on the routed tree [ohm], wire at the flat CP2 r, one via per H/V change; -1 = not on the tree.
inline void critPathR(const Model& m,const Tree& t,const Vertex& root,const std::vector<Vertex>& at,std::vector<double>& out) {
    struct Arc {Vertex to;int dir;double um;};
    std::map<Vertex,std::vector<Arc>> adj;
    for(const auto& e:t.edges) for(const auto& s:e.path.steps) {
        if(s.resource.kind==hc::ResourceKind::Portal) continue;
        const int dir=Model::direction(s.resource);const double um=m.length(s.from,s.to);
        adj[s.from].push_back({s.to,dir,um});adj[s.to].push_back({s.from,dir,um});
    }
    std::map<Vertex,std::pair<double,int>> seen;seen[root]={0.0,-1};
    std::vector<Vertex> queue{root};
    for(std::size_t i=0;i<queue.size();++i) {
        const Vertex v=queue[i];const auto [r,dir]=seen[v];
        for(const auto& a:adj[v]) if(!seen.count(a.to)) {
            const double wire=(a.dir==0?crit_path_len::kRhOhmPerUm:crit_path_len::kRvOhmPerUm)*a.um;
            seen[a.to]={r+wire+(dir>=0 && dir!=a.dir?crit_path_len::kRviaOhm:0.0),a.dir};
            queue.push_back(a.to);
        }
    }
    out.clear();
    for(const auto& v:at) {const auto it=seen.find(v);out.push_back(it==seen.end()?-1.0:it->second.first);}
}
inline double critPathRSum(const Model& m,const Tree& t,const Vertex& root,const std::vector<Vertex>& at) {
    std::vector<double> r;critPathR(m,t,root,at,r);
    double sum=0.0;for(double x:r) if(x>0.0) sum+=x;
    return sum;
}
inline double critTreeWireUm(const Model& m,const Tree& t) {
    double um=0.0;
    for(const auto& e:t.edges) for(const auto& s:e.path.steps) if(s.resource.kind!=hc::ResourceKind::Portal) um+=m.length(s.from,s.to);
    return um;
}
enum class CritPathLenStatus {Built,NoRoot,NoWeight,Failed};
// A rooted tree for route id: the top sinks by weight one search each from the partial tree, the rest in one persistent phase with w=0.
inline CritPathLenStatus critPathLenTree(const Model& m,int id,const Tree& old,const Evaluation& base,int round,
                                         Tree& out,CritPathLenRecord& rec,CritPathLenRun& run) {
    namespace cp=crit_path_len;
    const auto& wn=td::palaTiming().nets[nets[id].original_net_id];
    std::map<Vertex,int> required;
    for(const auto& n:old.nodes) if(n.required) required.emplace(n.vertex,0);
    auto locate=[&](const std::array<int,3>& p,int index,Vertex& v) {
        v={p[0],{p[1],p[2]}};
        if(required.count(v)) return true;
        if(index<(int)wn.alternates.size()) for(const auto& a:wn.alternates[index]) {
            v={a[0],{a[1],a[2]}};if(required.count(v)) return true;
        }
        return false;
    };
    Vertex root;
    if(!locate(wn.driver,0,root)) return CritPathLenStatus::NoRoot;
    struct Target {Vertex at;double w=0.0,c=0.0;};
    std::map<Vertex,Target> by_vertex;
    for(std::size_t i=0;i<wn.sinks.size() && i<wn.sink_weight.size() && i<wn.sink_cap_ff.size();++i) {
        Vertex v;
        if(!locate(wn.sinks[i],(int)i+1,v)) {++run.unlocated;continue;}
        auto& t=by_vertex[v];t.at=v;t.w+=wn.sink_weight[i];t.c+=wn.sink_cap_ff[i];
    }
    for(const auto& [v,unused]:required) {(void)unused;by_vertex[v].at=v;}
    by_vertex.erase(root);
    std::vector<Target> targets;targets.reserve(by_vertex.size());
    for(const auto& [v,t]:by_vertex) {(void)v;targets.push_back(t);}
    std::stable_sort(targets.begin(),targets.end(),[](const Target& a,const Target& b){return a.w>b.w;});
    if(targets.empty() || !(targets[0].w>0.0)) return CritPathLenStatus::NoWeight;
    int top=0;while(top<(int)targets.size() && top<cp::sinkTopK() && targets[top].w>0.0) ++top;

    const int die=old.home_die;const auto& objective=routing_objective::config();
    hc::DieLocalSparseMaze maze(m.resources,4,(id+round)%4,objective.via_um,8);
    hc::DieLocalSparseMaze::SparseGraph sp;hc::DieLocalSparseMaze::Stats stats;
    std::vector<Vertex> anchors{root};for(const auto& t:targets) anchors.push_back(t.at);
    {
        CritPathLenNoTiming scope;
        if(!maze.buildSparseGraph(die,anchors,[&](const Ref& r){return cheapestPrice(m,id,r,base);},sp,stats)) return CritPathLenStatus::Failed;
    }
    // Wire C per um as this route uses it now; the layers come from levelize after the search.
    double um_of[2]={0.0,0.0},c_of[2]={0.0,0.0};
    for(const auto& e:old.edges) for(const auto& s:e.path.steps) if(s.resource.kind!=hc::ResourceKind::Portal) {
        const int d=Model::direction(s.resource);const double um=m.length(s.from,s.to);
        um_of[d]+=um;c_of[d]+=um*m.rc.layers[m.group(s.resource)].c_ff_per_um;
    }
    cp::SearchRc rc;
    rc.lambda_um_per_ps=timingUm(id);rc.cap_per_um=cp::capPerUm();
    rc.h={cp::kRhOhmPerUm,um_of[0]>0.0?c_of[0]/um_of[0]:um_of[1]>0.0?c_of[1]/um_of[1]:0.0};
    rc.v={cp::kRvOhmPerUm,um_of[1]>0.0?c_of[1]/um_of[1]:rc.h.c_ff_per_um};
    const int plane=sp.planeSize();
    auto state_of=[&](const Vertex& v) {
        const int xi=(int)(std::lower_bound(sp.xs.begin(),sp.xs.end(),v.point.x)-sp.xs.begin());
        const int yi=(int)(std::lower_bound(sp.ys.begin(),sp.ys.end(),v.point.y)-sp.ys.begin());
        return sp.index(0,xi,yi);
    };
    auto um=[&](int a,int b){return m.length(sp.vertex(die,a),sp.vertex(die,b));};
    using Search=cp::RootedSearch<hc::DieLocalSparseMaze::SparseGraph,decltype(um)>;

    cp::PartialRc tree(wn.reff_wtot+timing::kPsPerOhmFf*wn.q_root);
    std::vector<int> node_state{state_of(root)};           // node -> search state it was reached in
    std::unordered_map<int,int> node_at{{node_state[0],0}}; // plane point -> node
    std::map<Ref,hc::DieLocalSparseMaze::UnitSegment> unique;
    // The found path joins the tree: from its last point on the tree, so a path that crosses the tree leaves no cycle. Turns add via R.
    auto commit=[&](const std::vector<cp::Label>& labels,int winner,int& tail,std::vector<int>& added)->bool {
        std::vector<int> path;
        for(int l=winner;l>=0;l=labels[l].parent) path.push_back(l);
        std::reverse(path.begin(),path.end());
        int from=0;
        for(int i=(int)path.size()-1;i>=0;--i) if(node_at.count(labels[path[i]].state%plane)) {from=i;break;}
        tail=node_at.at(labels[path[from]].state%plane);
        double via=0.0;added.clear();
        for(int i=from+1;i<(int)path.size();++i) {
            const int a=labels[path[i-1]].state,b=labels[path[i]].state;
            if(a%plane==b%plane) {via+=rc.r_via_ohm;continue;}
            const Vertex va=sp.vertex(die,a),vb=sp.vertex(die,b);
            if(!maze.unitSegments(va,vb,unique)) return false;
            const cp::WireRc& e=a<plane?rc.h:rc.v;const double len=m.length(va,vb);
            tail=tree.add(tail,via+e.r_ohm_per_um*len,e.c_ff_per_um*len);via=0.0;
            node_state.push_back(b);node_at[b%plane]=tail;added.push_back(tail);
        }
        return true;
    };
    auto note=[&](const Search& s,int winner) {
        const auto& l=s.labels()[winner];
        run.timing_um+=l.timing_um;run.cost_um+=l.cost;run.labels_peak=std::max(run.labels_peak,s.labels().size());
    };
    const int other_root=node_state[0]+plane;   // the root starts in both orientations, as route()
    std::vector<char> goal(2*plane,0);
    for(int k=0;k<top;++k) {
        const int ts=state_of(targets[k].at);
        const auto found=node_at.find(ts);
        if(found!=node_at.end()) {tree.load(found->second,targets[k].c,targets[k].w);++run.sinks_rooted;rec.sinks.push_back(targets[k].at);continue;}
        tree.solve();
        cp::SearchRc p=rc;p.w=targets[k].w;p.c_t_ff=targets[k].c;
        Search search(sp,p,um);
        for(int n=0;n<(int)tree.n.size();++n) {
            const auto& at=tree.n[n];
            search.add(node_state[n],p.lambda_um_per_ps*cp::seedPs(at,p.w,p.c_t_ff),at.Q,at.R,n);
        }
        search.add(other_root,p.lambda_um_per_ps*cp::seedPs(tree.n[0],p.w,p.c_t_ff),tree.n[0].Q,0.0,0);
        goal[ts]=1;goal[ts+plane]=1;
        const int winner=search.next(goal);
        goal[ts]=0;goal[ts+plane]=0;
        ++run.searches;
        if(winner<0) return CritPathLenStatus::Failed;
        note(search,winner);
        int tail=0;std::vector<int> added;
        if(!commit(search.labels(),winner,tail,added)) return CritPathLenStatus::Failed;
        tree.load(tail,targets[k].c,targets[k].w);++run.sinks_rooted;
        rec.sinks.push_back(targets[k].at);
    }
    std::map<int,int> rest;                                // plane point -> target
    for(int k=top;k<(int)targets.size();++k) {
        const int ts=state_of(targets[k].at);
        const auto found=node_at.find(ts);
        if(found!=node_at.end()) {tree.load(found->second,targets[k].c,targets[k].w);continue;}
        if(rest.emplace(ts,k).second) {goal[ts]=1;goal[ts+plane]=1;}
    }
    if(!rest.empty()) {
        tree.solve();
        cp::SearchRc p=rc;p.w=0.0;p.c_t_ff=0.0;
        Search search(sp,p,um);
        for(int n=0;n<(int)tree.n.size();++n) search.add(node_state[n],0.0,tree.n[n].Q,tree.n[n].R,n);
        search.add(other_root,0.0,tree.n[0].Q,0.0,0);
        ++run.searches;
        while(!rest.empty()) {
            const int winner=search.next(goal);
            if(winner<0) return CritPathLenStatus::Failed;
            int tail=0;std::vector<int> added;
            if(!commit(search.labels(),winner,tail,added)) return CritPathLenStatus::Failed;
            const int ts=search.labels()[winner].state%plane;
            const auto got=rest.find(ts);
            if(got==rest.end()) return CritPathLenStatus::Failed;
            tree.load(tail,targets[got->second].c,targets[got->second].w);
            goal[ts]=0;goal[ts+plane]=0;rest.erase(got);
            tree.solve();
            for(int n:added) search.add(node_state[n],0.0,tree.n[n].Q,tree.n[n].R,n);
        }
        run.labels_peak=std::max(run.labels_peak,search.labels().size());
    }
    rec.root=root;
    Tree next;next.home_die=old.home_die;std::map<Vertex,int> nodes;
    auto ensure=[&](Vertex v) {auto [it,inserted]=nodes.emplace(v,nodes.size());
        if(inserted) next.nodes.push_back({v,-1,false});return it->second;};
    for(const auto& [r,sg]:unique) {
        (void)r;
        const int a=ensure(sg.first),b=ensure(sg.second);hc::Path path;
        path.vertices={sg.first,sg.second};path.steps={{sg.first,sg.second,sg.resource}};
        next.edges.emplace_back(a,b,std::move(path),1);
    }
    for(const auto& n:old.nodes) if(n.required) {
        const auto it=nodes.find(n.vertex);
        if(it==nodes.end()) return CritPathLenStatus::Failed;
        next.nodes[it->second]=n;
    }
    if(!hc::canonicalizeGeometricResourceTree(m.resources,next) || !levelize(m,id,next,base)) return CritPathLenStatus::Failed;
    out=std::move(next);
    return CritPathLenStatus::Built;
}
inline void critPathLenPrint(const char* stage,const CritPathLenRun& run) {
    printf("    [crit-pathlen] stage=%s nets_priced=%ld searches=%ld sinks_rooted=%ld tree_changed=%ld "
           "sum_R_ohm=%.1f->%.1f wire_um=%.1f->%.1f cand_R_ohm=%.1f->%.1f cand_wire_um=%.1f->%.1f "
           "timing_share=%.4f cap_hits=%llu topk=%d wire_max=%.3f "
           "exit_seed=%ld exit_ready=%ld exit_locked=%ld exit_portal=%ld exit_root=%ld exit_weight=%ld sinks_unlocated=%ld "
           "rej_search=%ld rej_invalid=%ld rej_loss=%ld rej_wire=%ld rej_of=%ld rej_j=%ld rej_guard=%ld labels_peak=%zu sec=%.3f\n",
           stage,run.nets_priced,run.searches,run.sinks_rooted,run.tree_changed,
           run.r_before,run.r_after,run.wire_before,run.wire_after,run.cand_r_before,run.cand_r_after,run.cand_wire_before,run.cand_wire_after,
           run.cost_um>0.0?run.timing_um/run.cost_um:0.0,crit_path_len::capHits().load(),crit_path_len::sinkTopK(),crit_path_len::maxWireGrowth(),
           run.exit_seed,run.exit_ready,run.exit_locked,run.exit_portal,run.exit_root,run.exit_weight,run.unlocated,
           run.rej_search,run.rej_invalid,run.rej_loss,run.rej_wire,run.rej_of,run.rej_j,run.rej_guard,run.labels_peak,run.sec);
    for(int f=0;f<crit_path_len::kFamilies;++f) {
        const auto& x=run.family[f];
        printf("    [crit-pathlen-net] stage=%s family=%s routes=%ld kept=%ld exits=%ld searched=%ld changed=%ld sum_R_ohm=%.1f->%.1f wire_um=%.1f->%.1f\n",
               stage,crit_path_len::familyName(f),x.routes,x.kept,x.exits,x.searched,x.changed,x.r_before,x.r_after,x.wire_before,x.wire_after);
    }
    fflush(stdout);
}
// Serial, at the first maze round. True if any tree changed.
inline bool critPathLenRound(Model& m,std::vector<Tree>& trees,int round,CritPathLenRun& run,
                            bool deferred=false) {
    ScopedEndpointResponseRetention retain_response;
    if(!crit_path_len::on()) return false;
    if(deferred && (!critPathLenDeferredEnabled() || run.deferred_portals.empty())) return false;
    const double t0=elapsed_time(),of0=m.resources.totalOverflow();
    const long changed_before=run.tree_changed,priced_before=run.nets_priced;
    const auto& cfg=td::palaTiming();
    std::vector<std::pair<double,int>> order;
    std::vector<int> pending;
    if(deferred) pending.swap(run.deferred_portals);
    const int count=deferred?int(pending.size()):NET_NUM;
    for(int entry=0;entry<count;++entry) {
        const int id=deferred?pending[entry]:entry;
        const int o=nets[id].original_net_id;
        if(o<0 || o>=(int)db::nets.size() || o>=(int)cfg.nets.size()) continue;
        const int family=crit_path_len::hotFamily(db::nets[o].name);
        if(family>=0) ++run.family[family].routes;
        if(!crit_real_len::critical(o)) continue;
        if(family>=0) ++run.family[family].kept;
        long* exit=nullptr;
        if(!nets[id].selected_hbt_edges.empty()) exit=&run.exit_seed;            // load() keeps the physical seed: no Tree to search
        else if(!GROUPED_ROUTE_READY[id] || trees[id].edges.empty()) exit=&run.exit_ready;
        else if(initialTimingLocked(id)) exit=&run.exit_locked;
        else if(hasPortal(trees[id])) {
            if(!(deferred && routing_flow::timing3d() && critPathLenHomeCandidateEnabled() &&
                 sharingFallback(m,id,trees[id],nullptr))) exit=&run.exit_portal;
            if(!deferred && critPathLenDeferredEnabled()) run.deferred_portals.push_back(id);
        }
        if(exit) {++*exit;if(family>=0) ++run.family[family].exits;continue;}
        double w=0.0;for(double x:cfg.nets[o].sink_weight) w+=x;
        order.push_back({-w,id});
    }
    std::sort(order.begin(),order.end());
    for(const auto& [key,id]:order) {
        (void)key;
        auto& old=trees[id];
        dumpGroupedTree(m,id,old,deferred?"deferred_before":"first_crit_before");
        const bool shared=hasPortal(old);
        const Tree* scaffold=shared?sharingFallback(m,id,old,nullptr):&old;
        if(!scaffold) continue;
        if(shared) {++run.home_offered;++m.reconsidered_pairs;}
        const int family=crit_path_len::hotFamily(db::nets[nets[id].original_net_id].name);
        const auto use=m.usage(id,old);m.add(use,-1);
        const auto base=evaluate(m,id,old);
        CritPathLenRecord rec;rec.id=id;rec.family=family;rec.comparable=!shared;
        Tree next;
        const auto status=base.valid?critPathLenTree(m,id,*scaffold,base,round,next,rec,run):CritPathLenStatus::Failed;
        if(status==CritPathLenStatus::NoRoot) {++run.exit_root;if(family>=0) ++run.family[family].exits;}
        else if(status==CritPathLenStatus::NoWeight) {++run.exit_weight;if(family>=0) ++run.family[family].exits;}
        else if(status==CritPathLenStatus::Failed) ++run.rej_search;
        else {
            ++run.nets_priced;if(family>=0) ++run.family[family].searched;
            if(rec.comparable) {
                rec.r_before=critPathRSum(m,old,rec.root,rec.sinks);rec.wire_before=critTreeWireUm(m,old);
            }
            const double r_after=critPathRSum(m,next,rec.root,rec.sinks),wire_after=critTreeWireUm(m,next);
            if(rec.comparable) {
                run.cand_r_before+=rec.r_before;run.cand_r_after+=r_after;run.cand_wire_before+=rec.wire_before;run.cand_wire_after+=wire_after;
            }
            const auto ev=evaluate(m,id,next);
            auto priced=ev;
            if(base.valid && ev.valid && critEndpointCostEnabled()) {
                const char* reason="none";
                const double delta=groupedFiniteEndpointDelta(m,id,old,next,reason,nullptr,&base,&ev);
                if(std::isfinite(delta)) {
                    const double correction=timingUm(id)*delta-(ev.pt_time_um-base.pt_time_um);
                    priced.cost+=correction;priced.pt_time_um+=correction;
                    ++run.endpoint_priced;
                } else {++run.endpoint_unavailable;++run.endpoint_failures[reason];}
                if(sharingDecisionTrace(id))
                    printf("    [crit-endpoint-cost] stage=%s route=%d available=%d reason=%s "
                           "local_delta_ps=%.17g endpoint_delta_ps=%.17g J_before=%.17g J_local=%.17g J_endpoint=%.17g\n",
                           deferred?"deferred":"first",id,int(std::isfinite(delta)),reason,
                           ev.loss_ps-base.loss_ps,delta,repairCost(base),repairCost(ev),repairCost(priced));
            }
            const double fee=shared?sharingPairTransitionFee(m,id,old,next):0.0;
            long* reject=nullptr;
            if(!ev.valid) reject=&run.rej_invalid;
            else if(!routing_flow::timing3d() && !(ev.loss_ps<base.loss_ps-1e-9)) reject=&run.rej_loss;
            else if(!routing_flow::timing3d() && wire_after>(1.0+crit_path_len::maxWireGrowth())*rec.wire_before) reject=&run.rej_wire;
            else if(!routing_flow::timing3d() && localOverflowDelta(m,m.usage(id,next))>localOverflowDelta(m,use)+1e-9) reject=&run.rej_of;
            else if(!(repairCost(priced)+fee<repairCost(base)-1e-8)) reject=&run.rej_j;
            else if(!guardOk(id,ev) || !hfShareOk(m,id,old,next)) reject=&run.rej_guard;
            traceSharingDecision(shared?"crit_home":"crit_tree",id,0,shared,old,next,base,priced,
                                 fee,repairCost(base),reject==nullptr);
            dumpGroupedTree(m,id,next,deferred?"deferred_candidate":"first_crit_candidate");
            if(reject) ++*reject;
            else {
                if(shared) {
                    m.planar_fallback.erase(id);m.excursion_gain.erase(id);--m.excursion_pairs;
                    p1_cluster_selected.erase(id);++m.withdrawn_pairs;++run.home_accepted;
                }
                old=std::move(next);++run.tree_changed;
                if(rec.comparable) {
                    run.r_before+=rec.r_before;run.r_after+=r_after;run.wire_before+=rec.wire_before;run.wire_after+=wire_after;
                }
                if(family>=0) {
                    auto& x=run.family[family];++x.changed;
                    if(rec.comparable) {
                        x.r_before+=rec.r_before;x.r_after+=r_after;x.wire_before+=rec.wire_before;x.wire_after+=wire_after;
                    }
                }
                run.accepted.push_back(std::move(rec));
            }
        }
        m.add(m.usage(id,old),1);
        dumpGroupedTree(m,id,old,deferred?"deferred_after":"first_crit_after");
    }
    run.sec+=elapsed_time()-t0;
    critPathLenPrint(deferred?"after_maze_deferred":"first_maze",run);
    if(critEndpointCostEnabled()) printf("    [crit-endpoint-cost] stage=%s priced=%ld unavailable=%ld objective=current_complete_J reference_calls=0\n",
        deferred?"deferred":"first",run.endpoint_priced,run.endpoint_unavailable);
    if(critEndpointCostEnabled()) for(const auto& [reason,count]:run.endpoint_failures)
        printf("    [crit-endpoint-unavailable] stage=%s reason=%s count=%ld\n",deferred?"deferred":"first",reason.c_str(),count);
    if(deferred) printf("    [crit-pathlen-deferred] queued=%zu offered=%ld accepted=%ld home_offered=%ld home_accepted=%ld scope=previously_skipped_portals objective=current_complete_J geometry_comparison=single_die_incumbents\n",
                        pending.size(),run.nets_priced-priced_before,run.tree_changed-changed_before,run.home_offered,run.home_accepted);
    printf("    [crit-pathlen] of=%.3f->%.3f\n",of0,m.resources.totalOverflow());
    fflush(stdout);
    return run.tree_changed>changed_before;
}
// After the last maze round: the same R and wire on the routes that took a rooted tree, so a later round that undid one shows here.
inline void critPathLenFinal(const Model& m,const std::vector<Tree>& trees,CritPathLenRun& run) {
    if(!crit_path_len::on()) return;
    run.r_after=0.0;run.wire_after=0.0;
    for(auto& x:run.family) {x.r_after=0.0;x.wire_after=0.0;}
    for(const auto& rec:run.accepted) {
        if(!rec.comparable) continue;  // flat single-die R cannot measure the shared incumbent
        const double r=critPathRSum(m,trees[rec.id],rec.root,rec.sinks),wire=critTreeWireUm(m,trees[rec.id]);
        run.r_after+=r;run.wire_after+=wire;
        if(rec.family>=0) {run.family[rec.family].r_after+=r;run.family[rec.family].wire_after+=wire;}
    }
    critPathLenPrint("after_last_maze",run);
}
