#pragma once
// Included inside namespace graph after the physical layer solver. Grouped
// owns the checked topology; LA reads it without decoding the compatibility
// handoff again. Prices and layer decisions still use the live physical model.
namespace initial_route_detail {
struct FrozenGroupPhysicalGraphCpu {
    std::vector<SeedNodeCpu> nodes;
    std::vector<SeedEdgeCpu> edges;
    std::vector<int> source_key;
    std::vector<std::pair<int,int>> planar_sources;
};
struct SeedGraphBuilderCpu {
    FrozenGroupPhysicalGraphCpu& image;
    std::vector<SeedNodeCpu>& seed_nodes;
    std::vector<SeedEdgeCpu>& seed_edges;
    std::map<std::tuple<int,int,int>,int> node_by_coordinate;
    std::set<std::tuple<int,int,int>> planar_edge_keys;
    std::vector<int> planar_components;
    explicit SeedGraphBuilderCpu(FrozenGroupPhysicalGraphCpu& graph)
        : image(graph),seed_nodes(graph.nodes),seed_edges(graph.edges) {}
    int root(int a) {
        while(planar_components[a]!=a)
            a=planar_components[a]=planar_components[planar_components[a]];
        return a;
    }
    bool connect_planar(int a,int b) {
        a=root(a);b=root(b);if(a==b)return false;
        planar_components[a]=b;return true;
    }
    int ensure_node(int layer, int x, int y) {
        if (layer < 0 || layer >= L || !IDX_in_bounds(layer, x, y))
            return -1;
        const int die = three_d_layer_to_die[layer];
        const auto key = make_tuple(die, x, y);
        auto found = node_by_coordinate.find(key);
        if (found != node_by_coordinate.end()) {
            SeedNodeCpu& node = seed_nodes[found->second];
            if (node.seed_layer < 0 || layer < node.seed_layer)
                node.seed_layer = layer;
            return found->second;
        }
        const int id = static_cast<int>(seed_nodes.size());
        SeedNodeCpu node;
        node.die = die;
        node.x = x;
        node.y = y;
        node.seed_layer = layer;
        node.stable_id = coordinateKey(die, x, y);
        seed_nodes.push_back(node);
        planar_components.push_back(id);
        node_by_coordinate.emplace(key, id);
        return id;
    }
    int find_node(int layer, int x, int y) const {
        if (layer < 0 || layer >= L) return -1;
        auto found = node_by_coordinate.find(
            make_tuple(three_d_layer_to_die[layer], x, y));
        return found == node_by_coordinate.end() ? -1 : found->second;
    }
    bool add_anchor(int node_id, int layer) {
        if (node_id < 0 || node_id >= static_cast<int>(seed_nodes.size()) ||
            layer < 0 || layer >= L ||
            three_d_layer_to_die[layer] != seed_nodes[node_id].die)
            return false;
        seed_nodes[node_id].hard_anchor_layers.push_back(layer);
        return true;
    }

    bool add_planar_edge(int a, int b, int seed_layer) {
        if (a < 0 || b < 0 || a == b ||
            a >= static_cast<int>(seed_nodes.size()) ||
            b >= static_cast<int>(seed_nodes.size()) ||
            seed_nodes[a].die != seed_nodes[b].die)
            return a == b;
        int lo = min(a, b), hi = max(a, b);
        const auto key = make_tuple(0, lo, hi);
        if (!planar_edge_keys.insert(key).second) return true;
        SeedEdgeCpu edge;
        edge.a = a;
        edge.b = b;
        edge.seed_layer = seed_layer;
        const uint64_t stable_lo = min(seed_nodes[a].stable_id,
                                       seed_nodes[b].stable_id);
        const uint64_t stable_hi = max(seed_nodes[a].stable_id,
                                       seed_nodes[b].stable_id);
        edge.stable_id = stableWords(
            {UINT64_C(0x504c414e), stable_lo, stable_hi});
        seed_edges.push_back(edge);
        return true;
    }

};
inline std::vector<int> groupPhysicalSourceKey(const net& n) {
    std::vector<int> key{L,X,Y,n.original_net_id};
    auto size=[&](std::size_t count){key.push_back(int(count));};
    for(int l=0;l<L;++l) {key.push_back(three_d_layer_to_die[l]);key.push_back(db::layers[l+1].dir);}
    size(n.hybrid_abstract_terminals.size());
    for(const auto& t:n.hybrid_abstract_terminals)
        key.insert(key.end(),{t.abstract_layer,t.die,t.full_l,t.pos2D,int(t.is_pin),int(t.is_paired_hbt)});
    size(n.hybrid_abstract_edges.size());
    for(const auto& e:n.hybrid_abstract_edges) {
        key.insert(key.end(),{e.from_terminal,e.to_terminal,e.kind,e.pattern_kind,e.reserve_class});
        size(e.abstract_path.size());for(const auto& p:e.abstract_path)key.insert(key.end(),{p.first,p.second});
    }
    size(n.hybrid_abstract_layer_supply_profiles.size());
    for(const auto& profile:n.hybrid_abstract_layer_supply_profiles)
        key.push_back(profile.preferred_direction);
    size(n.pins.size());key.insert(key.end(),n.pins.begin(),n.pins.end());
    size(n.pin_access_endpoints.size());
    for(const auto& a:n.pin_access_endpoints)key.insert(key.end(),{a.pin_route_encoded,a.native_route_layer});
    size(n.selected_hbt_edges.size());
    for(const auto& h:n.selected_hbt_edges)
        key.insert(key.end(),{h.lower_l,h.upper_l,h.x,h.y,h.upper_x,h.upper_y});
    return key;
}
inline bool samePhysicalStep(const net::CoarseLayerSupplyProfile::UnitStep& a,
                             const net::CoarseLayerSupplyProfile::UnitStep& b) {
    return std::tie(a.die,a.from_x,a.from_y,a.to_x,a.to_y,a.preferred_direction,
                    a.coarse_resource_index,a.coarse_route_demand,a.endpoint_via_access_risk)==
           std::tie(b.die,b.from_x,b.from_y,b.to_x,b.to_y,b.preferred_direction,
                    b.coarse_resource_index,b.coarse_route_demand,b.endpoint_via_access_risk) &&
           a.feasible_layers==b.feasible_layers && a.capacity_by_layer==b.capacity_by_layer &&
           a.demand_by_layer==b.demand_by_layer && a.route_demand_by_layer==b.route_demand_by_layer;
}
inline bool groupPhysicalSourceMatches(const net& n,const FrozenGroupPhysicalGraphCpu& graph) {
    if(groupPhysicalSourceKey(n)!=graph.source_key)return false;
    for(const auto& mapping:graph.planar_sources) {
        const auto& profile=n.hybrid_abstract_layer_supply_profiles[mapping.first];
        const auto& edge=graph.edges[mapping.second];
        if(profile.feasible_layers!=edge.feasible_layers ||
           profile.route_steps.size()!=edge.coarse_route_steps.size() ||
           profile.route_step_demands.size()!=profile.route_steps.size())return false;
        const bool same_storage=profile.route_steps.sharesStorageWith(edge.coarse_route_steps);
        for(std::size_t i=0;i<profile.route_steps.size();++i)
            if(profile.route_step_demands[i]!=edge.coarse_route_steps[i].coarse_route_demand ||
               (!same_storage && !samePhysicalStep(profile.route_steps[i],edge.coarse_route_steps[i])))return false;
    }
    return true;
}
template<class Failure>
inline bool appendSeedAnchors(const net& n,SeedGraphBuilderCpu& builder,Failure fail_build,
                             f3dgr::initial_route::CancellationCallback should_cancel={}) {
    auto& seed_nodes=builder.seed_nodes;auto& seed_edges=builder.seed_edges;
    auto ensure_node=[&](int l,int x,int y){return builder.ensure_node(l,x,y);};
    auto find_node=[&](int l,int x,int y){return builder.find_node(l,x,y);};
    auto add_anchor=[&](int a,int l){return builder.add_anchor(a,l);};
    auto cancellation_requested=[&](){return should_cancel && should_cancel();};
    for (int pin : n.pins) {
        if (cancellation_requested()) return false;
        if (pin < 0 || pin >= TOTAL_GRID_SIZE) return false;
        const GridCoord coordinate = IDX_decode(pin);
        const int owner = ensure_node(coordinate.l,
                                      coordinate.x, coordinate.y);
        if (owner < 0 || !add_anchor(owner, coordinate.l))
            return fail_build("anchor", "invalid_pin", pin);
        seed_nodes[owner].is_pin = true;
    }
    for (const auto& endpoint : n.pin_access_endpoints) {
        if (cancellation_requested()) return false;
        if (endpoint.pin_route_encoded < 0 ||
            endpoint.pin_route_encoded >= TOTAL_GRID_SIZE ||
            endpoint.native_route_layer < 0 ||
            endpoint.native_route_layer >= L)
            return false;
        const GridCoord coordinate = IDX_decode(endpoint.pin_route_encoded);
        const int owner = ensure_node(endpoint.native_route_layer,
                                      coordinate.x, coordinate.y);
        if (owner < 0 ||
            !add_anchor(owner, endpoint.native_route_layer))
            return fail_build("anchor", "invalid_pin_access",
                              endpoint.pin_route_encoded);
        seed_nodes[owner].is_pin = true;
    }

    set<tuple<int, int, int>> hbt_edge_keys;
    for (auto candidate : n.selected_hbt_edges) {
        if (cancellation_requested()) return false;
        if (!normalize_hbt_candidate_cpu(candidate))
            return fail_build("anchor", "invalid_hbt_candidate");
        const int lower_owner = find_node(candidate.lower_l,
                                          candidate.x, candidate.y);
        const int upper_owner = find_node(candidate.upper_l,
                                          candidate.upper_x,
                                          candidate.upper_y);
        if (lower_owner < 0 || upper_owner < 0 ||
            lower_owner == upper_owner ||
            !add_anchor(lower_owner, candidate.lower_l) ||
            !add_anchor(upper_owner, candidate.upper_l))
            return fail_build("anchor", "missing_hbt_endpoint");
        const int lo = min(lower_owner, upper_owner);
        const int hi = max(lower_owner, upper_owner);
        const auto key = make_tuple(1, lo, hi);
        if (!hbt_edge_keys.insert(key).second) continue;
        SeedEdgeCpu edge;
        edge.fixed_hbt = true;
        edge.a = lower_owner;
        edge.b = upper_owner;
        edge.layer_at_a = candidate.lower_l;
        edge.layer_at_b = candidate.upper_l;
        const uint64_t stable_lo = min(seed_nodes[lower_owner].stable_id,
                                       seed_nodes[upper_owner].stable_id);
        const uint64_t stable_hi = max(seed_nodes[lower_owner].stable_id,
                                       seed_nodes[upper_owner].stable_id);
        edge.stable_id = stableWords(
            {UINT64_C(0x484254), stable_lo, stable_hi,
             static_cast<uint64_t>(candidate.lower_l + 1),
             static_cast<uint64_t>(candidate.upper_l + 1)});
        seed_edges.push_back(edge);
    }

    if (seed_nodes.empty()) return fail_build("seed", "empty_graph");
    for (SeedNodeCpu& node : seed_nodes) {
        sort(node.hard_anchor_layers.begin(),
             node.hard_anchor_layers.end());
        node.hard_anchor_layers.erase(
            unique(node.hard_anchor_layers.begin(),
                   node.hard_anchor_layers.end()),
            node.hard_anchor_layers.end());
    }

    return true;
}
template<class Failure>
inline bool buildFrozenGroupPhysicalGraph(const net& n,int net_id,FrozenGroupPhysicalGraphCpu& image,
                                         Failure fail_build,
                                         f3dgr::initial_route::CancellationCallback should_cancel={}) {
    image={};SeedGraphBuilderCpu builder(image);
    auto& seed_nodes=image.nodes;auto& seed_edges=image.edges;
    auto& planar_edge_keys=builder.planar_edge_keys;
    auto ensure_node=[&](int l,int x,int y){return builder.ensure_node(l,x,y);};
    auto add_planar_edge=[&](int a,int b,int l){return builder.add_planar_edge(a,b,l);};
        // Stage 2 has already published the authoritative coarse tree.  Build
        // the whole-tree LA problem directly from that checkpoint instead of
        // reconstructing an older layer_rsmt tree and trying to overlay only
        // selected HBT fragments afterward.
        // A geometric canonical tree with one coordinate and no coarse edge
        // is valid for co-located terminals.  The hard pin-layer anchors below
        // still materialize any required ordinary-via interval; rejecting the
        // empty edge vector here would reintroduce a synthetic XY detour.
        if (n.hybrid_abstract_terminals.empty() ||
            n.hybrid_abstract_edges.size() !=
                n.hybrid_abstract_layer_supply_profiles.size())
            return fail_build(
                "coarse_checkpoint", "missing_serialized_tree_or_profile");

        vector<int> terminal_to_seed(
            n.hybrid_abstract_terminals.size(), -1);
        for (int terminal_id = 0;
             terminal_id <
                 static_cast<int>(n.hybrid_abstract_terminals.size());
             ++terminal_id) {
            const auto& terminal =
                n.hybrid_abstract_terminals[terminal_id];
            if (terminal.die < 0 || terminal.pos2D < 0)
                return fail_build(
                    "coarse_checkpoint", "invalid_terminal", terminal_id);
            const int x = XY_KEY_x(terminal.pos2D);
            const int y = XY_KEY_y(terminal.pos2D);
            int layer = terminal.full_l;
            if (layer < 0 || layer >= L ||
                three_d_layer_to_die[layer] != terminal.die ||
                !IDX_in_bounds(layer, x, y))
                layer = representativeLayerForDieGeometry(
                    terminal.die, x, y, x, y);
            const int node = ensure_node(layer, x, y);
            if (node < 0)
                return fail_build(
                    "coarse_checkpoint", "unliftable_terminal", terminal_id);
            terminal_to_seed[terminal_id] = node;
            if (terminal.is_pin) seed_nodes[node].is_pin = true;
        }

        int serialized_portals = 0;
        for (int edge_id = 0;
             edge_id < static_cast<int>(n.hybrid_abstract_edges.size());
             ++edge_id) {
            const auto& edge = n.hybrid_abstract_edges[edge_id];
            if (edge.from_terminal < 0 || edge.to_terminal < 0 ||
                edge.from_terminal >=
                    static_cast<int>(terminal_to_seed.size()) ||
                edge.to_terminal >=
                    static_cast<int>(terminal_to_seed.size()))
                return fail_build(
                    "coarse_checkpoint", "invalid_edge_endpoint", edge_id);
            const int a = terminal_to_seed[edge.from_terminal];
            const int b = terminal_to_seed[edge.to_terminal];
            if (a < 0 || b < 0 || a == b)
                return fail_build(
                    "coarse_checkpoint", "collapsed_edge_endpoint", edge_id);
            if (edge.kind == 1) {
                if (seed_nodes[a].die == seed_nodes[b].die)
                    return fail_build(
                        "coarse_checkpoint", "planar_portal", edge_id);
                serialized_portals++;
                continue;
            }
            if (edge.kind != 0 ||
                seed_nodes[a].die != seed_nodes[b].die ||
                edge.abstract_path.size() < 2)
                return fail_build(
                    "coarse_checkpoint", "invalid_planar_edge", edge_id);

            const pair<int, int> first = edge.abstract_path.front();
            const pair<int, int> last = edge.abstract_path.back();
            const pair<int, int> a_point{
                seed_nodes[a].x, seed_nodes[a].y};
            const pair<int, int> b_point{
                seed_nodes[b].x, seed_nodes[b].y};
            if (!((first == a_point && last == b_point) ||
                  (first == b_point && last == a_point)))
                return fail_build(
                    "coarse_checkpoint", "path_endpoint_mismatch", edge_id);
            const bool horizontal = first.second == last.second;
            const bool vertical = first.first == last.first;
            if (horizontal == vertical)
                return fail_build(
                    "coarse_checkpoint", "non_axis_aligned_run", edge_id);
            for (const auto& point : edge.abstract_path) {
                if ((horizontal && point.second != first.second) ||
                    (vertical && point.first != first.first))
                    return fail_build(
                        "coarse_checkpoint", "multi_direction_run", edge_id);
            }

            const auto& profile =
                n.hybrid_abstract_layer_supply_profiles[edge_id];
            const int direction = horizontal ? 0 : 1;
            if (profile.preferred_direction != direction ||
                profile.feasible_layers.size() !=
                    static_cast<size_t>(L) ||
                profile.route_steps.empty() ||
                profile.route_steps.size() !=
                    profile.route_step_demands.size())
                return fail_build(
                    "coarse_checkpoint", "invalid_layer_profile", edge_id);
            const auto close = [] (double lhs, double rhs) {
                if (!std::isfinite(lhs) || !std::isfinite(rhs))
                    return false;
                const double scale = std::max(
                    1.0, std::max(std::fabs(lhs), std::fabs(rhs)));
                return std::fabs(lhs - rhs) <= 1.0e-9 * scale;
            };
            pair<int, int> expected = a_point;
            for (std::size_t step_id = 0;
                 step_id < profile.route_steps.size(); ++step_id) {
                const auto& step = profile.route_steps[step_id];
                const pair<int, int> from{step.from_x, step.from_y};
                const pair<int, int> to{step.to_x, step.to_y};
                const int manhattan =
                    std::abs(step.from_x - step.to_x) +
                    std::abs(step.from_y - step.to_y);
                if (step.die != seed_nodes[a].die || from != expected ||
                    manhattan != 1 ||
                    step.preferred_direction != direction ||
                    (horizontal && step.from_y != step.to_y) ||
                    (vertical && step.from_x != step.to_x) ||
                    step.coarse_resource_index < 0 ||
                    step.feasible_layers.size() !=
                        static_cast<size_t>(L) ||
                    step.capacity_by_layer.size() !=
                        static_cast<size_t>(L) ||
                    step.demand_by_layer.size() !=
                        static_cast<size_t>(L) ||
                    step.route_demand_by_layer.size() !=
                        static_cast<size_t>(L) ||
                    !close(step.coarse_route_demand,
                           profile.route_step_demands[step_id]))
                    return fail_build(
                        "coarse_checkpoint", "invalid_unit_step", edge_id);
                bool step_liftable = false;
                for (int layer = 0; layer < L; ++layer) {
                    if (!step.feasible_layers[layer]) continue;
                    if (three_d_layer_to_die[layer] != step.die ||
                        layer + 1 >= static_cast<int>(db::layers.size()) ||
                        db::layers[layer + 1].dir != direction ||
                        step.capacity_by_layer[layer] <= 1.0e-9 ||
                        !std::isfinite(step.demand_by_layer[layer]) ||
                        step.demand_by_layer[layer] < 0.0 ||
                        !IDX_in_bounds(layer, step.from_x, step.from_y) ||
                        !IDX_in_bounds(layer, step.to_x, step.to_y))
                        return fail_build(
                            "coarse_checkpoint", "invalid_unit_supply",
                            edge_id);
                    const double physical_demand =
                        (double)route_pair_openroad_demand_factor_cpu(
                            net_id,
                            IDX(layer, step.from_x, step.from_y),
                            IDX(layer, step.to_x, step.to_y), 1);
                    if (!close(step.route_demand_by_layer[layer],
                               physical_demand) ||
                        physical_demand <= 0.0)
                        return fail_build(
                            "coarse_checkpoint", "unit_ndr_mismatch",
                            edge_id);
                    step_liftable = true;
                }
                if (!step_liftable)
                    return fail_build(
                        "coarse_checkpoint", "unliftable_unit_step",
                        edge_id);
                expected = to;
            }
            if (expected != b_point ||
                profile.route_steps.size() != static_cast<size_t>(
                    std::abs(a_point.first - b_point.first) +
                    std::abs(a_point.second - b_point.second)))
                return fail_build(
                    "coarse_checkpoint", "unit_step_path_mismatch",
                    edge_id);
            const int seed_layer = representativeLayerForDieGeometry(
                seed_nodes[a].die, seed_nodes[a].x, seed_nodes[a].y,
                seed_nodes[b].x, seed_nodes[b].y);
            if (seed_layer < 0)
                return fail_build(
                    "coarse_checkpoint", "unliftable_edge", edge_id);
            const int lo = min(a, b);
            const int hi = max(a, b);
            if (planar_edge_keys.count(make_tuple(0, lo, hi)))
                return fail_build(
                    "coarse_checkpoint", "duplicate_coordinate_edge",
                    edge_id);
            if (!builder.connect_planar(a,b))
                return fail_build("coarse_checkpoint", "cycle_closing_edge", edge_id);
            const size_t before = seed_edges.size();
            if (!add_planar_edge(a, b, seed_layer) ||
                seed_edges.size() != before + 1)
                return fail_build(
                    "coarse_checkpoint", "edge_insert_failed",
                    edge_id);
            image.planar_sources.emplace_back(edge_id, int(seed_edges.size())-1);
            SeedEdgeCpu& imported = seed_edges.back();
            imported.abstract_path_edge = true;
            imported.abstract_pattern_kind = edge.pattern_kind;
            imported.feasible_layers = profile.feasible_layers;
            imported.coarse_route_steps = profile.route_steps;
            bool any_feasible = false;
            for (int layer = 0; layer < L; ++layer) {
                if (!imported.feasible_layers[layer]) continue;
                if (three_d_layer_to_die[layer] != seed_nodes[a].die ||
                    db::layers[layer + 1].dir != direction)
                    return fail_build(
                        "coarse_checkpoint", "profile_die_or_direction",
                        edge_id);
                any_feasible = true;
            }
            // A run-wide mask is only a compact intersection summary.  It may
            // be empty even though every unit step is liftable by changing
            // layer at an interior GCell, which is exactly the FastRoute
            // Layer Assignment case represented above.
            (void)any_feasible;
        }
        if (serialized_portals !=
            static_cast<int>(n.selected_hbt_edges.size()))
            return fail_build(
                "coarse_checkpoint", "portal_hbt_count_mismatch");
    if(!appendSeedAnchors(n,builder,fail_build,should_cancel))return false;
    image.source_key=groupPhysicalSourceKey(n);
    return true;
}
} // namespace initial_route_detail
inline bool direct_group_la_enabled_cpu() {
    const char* value=std::getenv("MYGR_DIRECT_GROUP_LA");
    return value ? std::strcmp(value,"1")==0 : f3dgr::routing_flow::timing3d();
}
inline bool frozen_group_physical_footprint_cpu(
    const net& n, int width, int height,
    std::vector<f3dgr::scheduling::FrozenRouteBox>& boxes) {
    boxes.clear();
    return direct_group_la_enabled_cpu() && n.grouped_physical_handoff &&
        initial_route_detail::groupPhysicalSourceMatches(
            n, *n.grouped_physical_handoff) &&
        f3dgr::scheduling::frozenRouteFootprint(
            *n.grouped_physical_handoff, width, height, boxes);
}
struct GroupPhysicalHandoffStatsCpu {
    std::atomic<unsigned long long> prepared{0},consumed{0},legacy{0},stale{0},nodes{0},edges{0},prepare_ns{0};
    void reset(){prepared=0;consumed=0;legacy=0;stale=0;nodes=0;edges=0;prepare_ns=0;}
};
inline GroupPhysicalHandoffStatsCpu grouped_physical_handoff_stats;
inline bool prepare_grouped_physical_handoff_cpu(int id,net& n) {
    n.grouped_physical_handoff.reset();
    if(!direct_group_la_enabled_cpu())return true;
    const bool profile = f3dgr::diagnostics::componentProfile();
    const auto begin=profile ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
    auto graph=std::make_shared<initial_route_detail::FrozenGroupPhysicalGraphCpu>();
    auto failed=[&](const char* stage,const char* reason,int focus=-1) {
        std::fprintf(stderr,"[grouped-physical-handoff] net=%d stage=%s reason=%s focus=%d\n",id,stage,reason,focus);
        return false;
    };
    if(!initial_route_detail::buildFrozenGroupPhysicalGraph(n,id,*graph,failed))return false;
    auto& stats=grouped_physical_handoff_stats;
    ++stats.prepared;stats.nodes+=graph->nodes.size();stats.edges+=graph->edges.size();
    if (profile) stats.prepare_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-begin).count();
    n.grouped_physical_handoff=std::move(graph);
    return true;
}
inline void report_grouped_physical_handoff_cpu() {
    const auto& s=grouped_physical_handoff_stats;
    if(!s.prepared && !s.consumed)return;
    std::printf("    [grouped-physical-handoff] prepared=%llu consumed=%llu legacy=%llu stale=%llu nodes=%llu edges=%llu prepare_seconds=%.6f profile=%d topology=shared layer_decisions=current_physical_model\n",
        s.prepared.load(),s.consumed.load(),s.legacy.load(),s.stale.load(),s.nodes.load(),s.edges.load(),s.prepare_ns.load()*1e-9,f3dgr::diagnostics::componentProfile());
}
template<class Failure>
inline bool solve_frozen_group_physical_graph_cpu(
    const std::vector<initial_route_detail::SeedNodeCpu>& seed_nodes,
    const std::vector<initial_route_detail::SeedEdgeCpu>& seed_edges,
    RsmtPhysicalLayerDemandContextCpu* layer_ctx,int net_id,
    vector<pair<int,int>>& pairs,vector<vector<int>>& selected_paths,
    WholeNetInitialRouteBuildStatsCpu& build_stats,Failure fail_build,
    f3dgr::initial_route::CancellationCallback should_cancel={}) {
    using namespace initial_route_detail;
        // The serialized Stage-2 tree is already split at every bend and HBT
        // boundary, so it is the complete LA graph.  No overlay or planar
        // reconstruction is permitted at this boundary.
        const auto& frozen_nodes = seed_nodes;
        const auto& frozen_edges = seed_edges;
        for (int edge_id = 0;
             edge_id < static_cast<int>(frozen_edges.size()); ++edge_id) {
            const SeedEdgeCpu& edge = frozen_edges[edge_id];
            if (edge.fixed_hbt || edge.a < 0 || edge.b < 0 ||
                edge.a >= static_cast<int>(frozen_nodes.size()) ||
                edge.b >= static_cast<int>(frozen_nodes.size()))
                continue;
            const SeedNodeCpu& first = frozen_nodes[edge.a];
            const SeedNodeCpu& second = frozen_nodes[edge.b];
            if (first.x != second.x && first.y != second.y)
                return fail_build(
                    "frozen_abstract", "uncovered_diagonal_edge",
                    edge_id);
        }
        const unsigned long long frozen_planar_edges =
            static_cast<unsigned long long>(std::count_if(
                frozen_edges.begin(), frozen_edges.end(),
                [](const SeedEdgeCpu& edge) {
                    return !edge.fixed_hbt;
                }));

        vector<pair<int, int>> frozen_pairs;
        vector<vector<int>> frozen_paths;
        WholeNetInitialRouteBuildStatsCpu frozen_stats;
        if (!solve_whole_net_seed_topology_cpu(
                frozen_nodes, frozen_edges, layer_ctx, net_id,
                frozen_pairs, frozen_paths, frozen_stats, fail_build,
                InitialPlanarScaffoldDomainCpu::
                    FrozenAbstractLayerAssignment,
                should_cancel))
            return false;
        frozen_stats.abstract_path_candidates = frozen_planar_edges;
        frozen_stats.abstract_path_vertices = frozen_nodes.size();
        frozen_stats.abstract_path_matched = frozen_planar_edges;
        frozen_stats.abstract_path_unmatched = 0;
        frozen_stats.abstract_path_topology_variants = 1;
        frozen_stats.abstract_path_feasible_variants = 1;
        frozen_stats.abstract_path_overlay_built =
            0;
        frozen_stats.abstract_path_dp_solved = 1;
        frozen_stats.abstract_path_physical_coverage_pass = 1;
        frozen_stats.abstract_path_selected_nets = 1;
        frozen_stats.abstract_path_selected_planar_edges =
            frozen_planar_edges;
        pairs = std::move(frozen_pairs);
        selected_paths = std::move(frozen_paths);
        build_stats = std::move(frozen_stats);
        // selected_scaffold_hbts remains empty by construction: the frozen
        // Abstract HBT plan is consumed above and cannot be augmented here.
        return true;
}
