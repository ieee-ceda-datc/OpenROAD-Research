#pragma once

// Included inside routedb, after the production CA/SLT geometry builder.
// Geometry generation owns no routing-net publication or overlay merge.
struct ProductionInitialTreeDonor {
    bool valid = false;
    const char* failure = "not_generated";
    int original_net_id = -1;
    CongestionAwareSteinerContext context;
    std::vector<int> legal_pins;
    std::vector<std::vector<int>> graph;
    // Exact negative events recorded when this route seeded the snapshot.
    // The seed may sample 16 terminals and choose diagonal Ls on an older background.
    // This remains separate from the positive selected-tree publication.
    RsmtOverlayDeltaBuffer compact_reference;
};

static bool prepareProductionInitialTreeInput(
    const net& n, ProductionInitialTreeDonor& out) {
    out = {};
    out.original_net_id = n.original_net_id;
    auto fail = [&](const char* reason) {out.failure = reason; return false;};
    if (!ENABLE_3D_DIE_BY_DIE_DECOMPOSITION || !three_d_enabled ||
        three_d_layer_to_die == nullptr || n.input_die < 0 || n.pins.empty())
        return fail("legacy_or_empty_input");
    if (!n.selected_hbt_edges.empty() || n.has_forced_hbt_edges)
        return fail("online_hbt_planning");
    std::vector<std::set<int>> pins_by_layer(L);
    const auto driver = IDX_decode(n.driver_pin);
    const int driver_xy = XY_KEY(driver.x, driver.y);
    int driver_layer = -1;
    std::set<int> all;
    for (int encoded : n.pins) {
        const auto pin = IDX_decode(encoded);
        if (!IDX_in_bounds(pin.l, pin.x, pin.y) ||
            three_d_layer_to_die[pin.l] != n.input_die)
            return fail("pin_die_or_bounds");
        const int xy = XY_KEY(pin.x, pin.y);
        pins_by_layer[pin.l].insert(xy); all.insert(xy);
        // Same stable driver-layer convention as construct_rsmt preprocessing.
        if (xy == driver_xy && driver_layer < 0) driver_layer = pin.l;
    }
    if (driver_layer < 0) driver_layer = driver.l;
    int representative = -1, best_count = -1;
    for (int layer = 0; layer < L; ++layer) {
        if (three_d_layer_to_die[layer] != n.input_die) continue;
        const int count = static_cast<int>(pins_by_layer[layer].size());
        if (count >= best_count) {representative = layer; best_count = count;}
    }
    if (representative < 0) return fail("missing_representative_layer");
    for (int xy : all) {
        if (!IDX_in_bounds(representative, XY_KEY_x(xy), XY_KEY_y(xy)))
            return fail("representative_layer_pin_bounds");
        out.legal_pins.push_back(xy);
    }
    out.context.die = n.input_die;
    out.context.layer = representative;
    out.context.use_abstract_pressure = true;
    out.context.allow_topology_ca = true;
    if (driver_layer >= 0 && driver_layer < L &&
        three_d_layer_to_die[driver_layer] == n.input_die && all.count(driver_xy))
        out.context.root_pos2d = driver_xy;
    const auto& trunk = ::f3dgr::td::trunkTopology();
    if (trunk.enabled && out.context.root_pos2d >= 0 && n.original_net_id >= 0 &&
        n.original_net_id < static_cast<int>(trunk.flagged.size()) &&
        !trunk.excluded[n.original_net_id] && db::nets[n.original_net_id].subnets.size() == 1 &&
        static_cast<int>(out.legal_pins.size()) > trunk.min_sinks)
        return fail("legacy_trunk_policy");
    out.failure = "none";
    return true;
}

// Same terminal-preserving collinear compression as extract_layer_graph.
// The donor therefore exposes the geometry previously read from metadata,
// without first constructing that metadata. No diagonal edge is redrawn.
static bool normalizeProductionInitialTreeGraph(
    const std::vector<std::vector<int>>& graph, const std::vector<int>& pins,
    std::vector<std::vector<int>>& output) {
    if (graph.size() < 2) return false;
    const int count = static_cast<int>(graph.size()) - 1;
    const auto& xy = graph.back();
    if (static_cast<int>(xy.size()) != count) return false;
    const std::set<int> positions(xy.begin(), xy.end()), terminals(pins.begin(), pins.end());
    if (static_cast<int>(positions.size()) != count || terminals.empty()) return false;
    for (int pin : terminals) if (!positions.count(pin)) return false;
    int directed = 0;
    for (int u = 0; u < count; ++u) {
        std::set<int> neighbors;
        for (int v : graph[u]) {
            if (v < 0 || v >= count || v == u || !neighbors.insert(v).second ||
                std::count(graph[v].begin(), graph[v].end(), u) != 1) return false;
            ++directed;
        }
    }
    if (directed != 2 * (count - 1)) return false;
    std::vector<unsigned char> seen(count, 0); std::vector<int> queue{0}; seen[0] = 1;
    for (std::size_t at = 0; at < queue.size(); ++at)
        for (int v : graph[queue[at]]) if (!seen[v]) {seen[v] = 1; queue.push_back(v);}
    if (queue.size() != static_cast<std::size_t>(count)) return false;
    std::vector<unsigned char> keep(count, 1);
    for (int u = 0; u < count; ++u) {
        if (terminals.count(xy[u]) || graph[u].size() != 2) continue;
        const int a = graph[u][0], b = graph[u][1];
        if ((XY_KEY_x(xy[a]) == XY_KEY_x(xy[u]) && XY_KEY_x(xy[b]) == XY_KEY_x(xy[u])) ||
            (XY_KEY_y(xy[a]) == XY_KEY_y(xy[u]) && XY_KEY_y(xy[b]) == XY_KEY_y(xy[u]))) keep[u] = 0;
    }
    std::vector<int> remap(count, -1), nodes;
    for (int u = 0; u < count; ++u) if (keep[u]) {remap[u] = nodes.size(); nodes.push_back(xy[u]);}
    std::set<std::pair<int,int>> edges;
    for (int u = 0; u < count; ++u) if (keep[u]) for (int v : graph[u]) {
        int previous = u, current = v;
        while (!keep[current]) {
            const int next = graph[current][0] == previous ? graph[current][1] : graph[current][0];
            previous = current; current = next;
        }
        edges.emplace(std::min(remap[u], remap[current]), std::max(remap[u], remap[current]));
    }
    if (edges.size() + 1 != nodes.size()) return false;
    std::vector<std::vector<int>> normalized(nodes.size() + 1);
    for (auto [u,v] : edges) {normalized[u].push_back(v); normalized[v].push_back(u);}
    normalized.back() = std::move(nodes); output = std::move(normalized); return true;
}

struct ProductionInitialTreeGeometryCheck {
    bool valid = false;
    const char* mode = "unclassified";
    const char* failure = "not_checked";
    std::size_t selected_edges = 0, published_edges = 0, diagonal_edges = 0;
};

// CA/SLT may publish a diagonal topology relation, which is not yet a routed
// L. Compare its topology without inventing physical wires. Rectilinear trees
// retain the stricter exact unit-resource union comparison used by admission.
static bool validateProductionInitialTreePublication(
    const net& selected_input, const std::vector<std::vector<int>>& selected_graph,
    const net& published, ProductionInitialTreeGeometryCheck& check) {
    check = {};
    auto fail = [&](const char* reason) {check.failure = reason; return false;};
    if (selected_input.original_net_id != published.original_net_id ||
        selected_input.input_die != published.input_die ||
        selected_input.input_is_presplit != published.input_is_presplit ||
        selected_input.pins != published.pins ||
        selected_input.pins_db_encoded != published.pins_db_encoded ||
        selected_input.driver_pin != published.driver_pin ||
        selected_input.driver_pin_db_encoded != published.driver_pin_db_encoded)
        return fail("input_identity_changed");
    ProductionInitialTreeDonor input;
    if (!prepareProductionInitialTreeInput(selected_input, input))
        return fail("invalid_selected_input");
    if (!published.selected_hbt_edges.empty()) return fail("unexpected_selected_hbt");
    std::vector<std::vector<int>> selected;
    if (!normalizeProductionInitialTreeGraph(selected_graph, input.legal_pins, selected))
        return fail("invalid_selected_graph");
    auto legal_position = [&](int xy) {
        return xy >= 0 && IDX_in_bounds(input.context.layer, XY_KEY_x(xy), XY_KEY_y(xy));
    };
    for (int xy : selected_graph.back()) if (!legal_position(xy)) return fail("selected_bounds");

    std::set<int> terminals, positions;
    std::set<std::pair<int,int>> published_edges;
    int problems = 0;
    for (const auto& problem : published.die_local_problems) {
        if (problem.terminal_pos2d.empty() && problem.rsmt_edges.empty()) continue;
        if (problem.die != selected_input.input_die) return fail("published_die");
        ++problems;
        terminals.insert(problem.terminal_pos2d.begin(), problem.terminal_pos2d.end());
        positions.insert(problem.terminal_pos2d.begin(), problem.terminal_pos2d.end());
        for (const auto& edge : problem.rsmt_edges) {
            if (edge.route_l < 0 || edge.route_l >= L ||
                three_d_layer_to_die[edge.route_l] != problem.die ||
                !legal_position(edge.u2d) || !legal_position(edge.v2d))
                return fail("published_edge_bounds_or_die");
            positions.insert(edge.u2d); positions.insert(edge.v2d);
            if (edge.u2d != edge.v2d)
                published_edges.emplace(std::min(edge.u2d,edge.v2d),std::max(edge.u2d,edge.v2d));
        }
    }
    if (problems != 1) return fail("published_problem_count");
    if (terminals != std::set<int>(input.legal_pins.begin(),input.legal_pins.end()))
        return fail("published_terminal_set");
    std::map<int,int> node;
    std::vector<std::vector<int>> actual(positions.size()+1);
    for (int xy : positions) {node.emplace(xy,int(node.size()));actual.back().push_back(xy);}
    for (auto [a,b] : published_edges) {
        actual[node.at(a)].push_back(node.at(b));actual[node.at(b)].push_back(node.at(a));
    }
    std::vector<std::vector<int>> normalized_actual;
    if (!normalizeProductionInitialTreeGraph(actual,input.legal_pins,normalized_actual))
        return fail("invalid_published_graph");
    using EdgeSet = std::set<std::pair<int,int>>;
    auto endpoints = [](const std::vector<std::vector<int>>& graph) {
        EdgeSet result;
        for (int u=0;u+1<int(graph.size());++u) for (int v:graph[u]) if (u<v) {
            const int a=graph.back()[u],b=graph.back()[v];
            result.emplace(std::min(a,b),std::max(a,b));
        }
        return result;
    };
    const auto expected=endpoints(selected),observed=endpoints(normalized_actual);
    check.selected_edges=expected.size();check.published_edges=observed.size();
    auto diagonal = [](const std::pair<int,int>& edge) {
        return XY_KEY_x(edge.first)!=XY_KEY_x(edge.second) &&
               XY_KEY_y(edge.first)!=XY_KEY_y(edge.second);
    };
    for (const auto& edge:expected) check.diagonal_edges+=diagonal(edge);
    const bool observed_diagonal=std::any_of(observed.begin(),observed.end(),diagonal);
    using Axis=std::pair<bool,int>;
    using Union=std::map<Axis,std::vector<std::pair<int,int>>>;
    auto resources = [&](const EdgeSet& edges) {
            Union out;
            for (auto [a,b]:edges) {
                if (diagonal({a,b})) continue;
                const bool horizontal=XY_KEY_y(a)==XY_KEY_y(b);
                const int av=horizontal?XY_KEY_x(a):XY_KEY_y(a);
                const int bv=horizontal?XY_KEY_x(b):XY_KEY_y(b);
                out[{horizontal,horizontal?XY_KEY_y(a):XY_KEY_x(a)}].emplace_back(std::min(av,bv),std::max(av,bv));
            }
            for (auto& [axis,intervals]:out) {
                std::sort(intervals.begin(),intervals.end());
                std::size_t count=0;
                for (auto interval:intervals) {
                    if (count && interval.first<=intervals[count-1].second)
                        intervals[count-1].second=std::max(intervals[count-1].second,interval.second);
                    else intervals[count++]=interval;
                }
                intervals.resize(count);
            }
            return out;
    };
    check.mode=check.diagonal_edges?"normalized_topology":"rectilinear_resource_union";
    if (check.diagonal_edges) {
        if (expected!=observed) return fail("topology_endpoints_changed");
    } else if (observed_diagonal) return fail("published_diagonal");
    // Collinear normalization is a topology operation. A folded-back chain
    // can lose unit wires when compressed, so physical unions use raw edges,
    // including the rectilinear part of a mixed diagonal topology.
    if (resources(endpoints(selected_graph))!=resources(published_edges))
        return fail("resource_union_changed");
    check.valid=true;check.failure="none";return true;
}

static bool generateProductionInitialTreeDonor(const net& n, ProductionInitialTreeDonor& output) {
    ProductionInitialTreeDonor donor;
    if (!prepareProductionInitialTreeInput(n, donor)) {output = std::move(donor); return false;}
    const auto found = rsmt_initial_seed_references.find(&n);
    if (found == rsmt_initial_seed_references.end() ||
        found->second.original_net_id != n.original_net_id || found->second.input_die != n.input_die ||
        found->second.driver_pin != n.driver_pin || found->second.pins != n.pins) {
        donor.failure = "missing_or_stale_actual_seed_reference";
        output = std::move(donor); return false;
    }
    donor.compact_reference = found->second.removal;
    if (donor.legal_pins.size() == 1) donor.graph = {{}, {donor.legal_pins.front()}};
    else {
        // Preserve all CA/SLT choices, but discard their historical feedback:
        // the selected geometry replaces the actual recorded seed later.
        RsmtOverlayDeltaBuffer capture;
        std::vector<std::vector<int>> graph;
        {
            ScopedRsmtOverlayDeltaCapture guard(&capture);
            graph = build_production_initial_tree_cpu(donor.legal_pins, donor.context, n.original_net_id);
        }
        if (!normalizeProductionInitialTreeGraph(graph, donor.legal_pins, donor.graph)) {
            donor.failure = "invalid_production_graph";
            output = std::move(donor); return false;
        }
    }
    donor.valid = true; donor.failure = "none"; output = std::move(donor); return true;
}

static thread_local const net* production_initial_seed_net = nullptr;
static thread_local const std::vector<std::vector<int>>* production_initial_seed_graph = nullptr;
class ScopedProductionInitialTreeSeed {
    const net* old_net_;
    const std::vector<std::vector<int>>* old_graph_;
 public:
    ScopedProductionInitialTreeSeed(const net& target, const std::vector<std::vector<int>>& graph)
        : old_net_(production_initial_seed_net), old_graph_(production_initial_seed_graph) {
        production_initial_seed_net = &target; production_initial_seed_graph = &graph;
    }
    ~ScopedProductionInitialTreeSeed() {
        production_initial_seed_net = old_net_; production_initial_seed_graph = old_graph_;
    }
    ScopedProductionInitialTreeSeed(const ScopedProductionInitialTreeSeed&) = delete;
    ScopedProductionInitialTreeSeed& operator=(const ScopedProductionInitialTreeSeed&) = delete;
};

enum class ProductionInitialTreePublicationKind { FullLegacy, GroupedHandoff };

// Complete the coarse publication only from the selected topology and paths
// already produced by the planner. In particular, do not use the congestion
// forecast's independently chosen L, or the pin-only helper's repair star.
static bool finalizeProductionInitialTreeGroupedHandoff(net& n) {
    if (production_initial_seed_net != &n || production_initial_seed_graph == nullptr ||
        !ENABLE_3D_DIE_BY_DIE_DECOMPOSITION || !three_d_enabled ||
        three_d_layer_to_die == nullptr || n.input_die < 0 || n.pins.empty() ||
        n.pins_db_encoded.size() != n.pins.size() || n.die_local_problems.empty() ||
        !n.selected_hbt_edges.empty() || n.has_forced_hbt_edges ||
        n.layer_rsmt_edges.size() != static_cast<std::size_t>(L)) return false;

    std::vector<net::PinAccessEndpoint> access;
    access.reserve(n.pins.size());
    for (std::size_t i=0;i<n.pins.size();++i) {
        const auto db_pin=layer_index::decode_node(n.pins_db_encoded[i],X,Y);
        const auto route_pin=IDX_decode(n.pins[i]);
        if (n.pins_db_encoded[i]<0 || db_pin.z<0 || db_pin.z>=db::L ||
            !IDX_in_bounds(route_pin.l,route_pin.x,route_pin.y) ||
            three_d_layer_to_die[route_pin.l]!=n.input_die ||
            map_db_encoded_pin_to_route_encoded(n.pins_db_encoded[i])!=n.pins[i]) return false;
        net::PinAccessEndpoint endpoint;
        endpoint.pin_db_encoded=n.pins_db_encoded[i];
        endpoint.pin_route_encoded=n.pins[i];
        endpoint.native_db_layer=db_pin.z;
        endpoint.native_route_layer=route_pin.l;
        access.push_back(endpoint);
    }

    using EdgeKey=std::pair<int,int>;
    auto key=[](int a,int b) {return std::make_pair(std::min(a,b),std::max(a,b));};
    std::set<EdgeKey> expected, actual, payloads;
    const auto& selected=*production_initial_seed_graph;
    if (selected.size()<2 || selected.back().size()+1!=selected.size()) return false;
    for (int u=0;u+1<int(selected.size());++u) for (int v:selected[u]) {
        if (v<0 || v+1>=int(selected.size())) return false;
        if (u<v) expected.insert(key(selected.back()[u],selected.back()[v]));
    }
    for (int layer=0;layer<L;++layer) for (const auto& edge:n.layer_rsmt_edges[layer]) {
        if (edge.u2d==edge.v2d) continue;
        if (three_d_layer_to_die[layer]!=n.input_die ||
            !actual.insert(key(edge.u2d,edge.v2d)).second) return false;
    }
    if (actual!=expected) return false;
    for (const auto& edge:n.hybrid_abstract_edges) {
        if (edge.kind!=0 || edge.from_terminal<0 || edge.to_terminal<0 ||
            edge.from_terminal>=int(n.hybrid_abstract_terminals.size()) ||
            edge.to_terminal>=int(n.hybrid_abstract_terminals.size())) return false;
        const auto& from=n.hybrid_abstract_terminals[edge.from_terminal];
        const auto& to=n.hybrid_abstract_terminals[edge.to_terminal];
        const auto& path=edge.abstract_path;
        if (from.die!=n.input_die || to.die!=n.input_die || path.size()<2 ||
            !payloads.insert(key(from.pos2D,to.pos2D)).second) return false;
        const auto begin=std::make_pair(XY_KEY_x(from.pos2D),XY_KEY_y(from.pos2D));
        const auto end=std::make_pair(XY_KEY_x(to.pos2D),XY_KEY_y(to.pos2D));
        if (!((path.front()==begin && path.back()==end) ||
              (path.front()==end && path.back()==begin))) return false;
        for (std::size_t i=0;i<path.size();++i) {
            if (path[i].first<0 || path[i].first>=MAX_X || path[i].second<0 || path[i].second>=MAX_Y)
                return false;
            if (i && path[i-1].first!=path[i].first && path[i-1].second!=path[i].second)
                return false;
        }
    }
    if (payloads!=expected) return false;

    // Complete native APs before invoking the existing handoff builder. The
    // selected tree and complete payload checks above exclude its star repair
    // and implicit L generation. Its bend split preserves every chosen path.
    std::vector<net::HybridAbstractTerminal> terminals;
    std::vector<net::HybridAbstractEdge> edges;
    n.pin_access_endpoints.swap(access);
    if (!graph::build_pin_only_hybrid_handoff_cpu(n,terminals,edges)) {
        n.pin_access_endpoints.swap(access);
        return false;
    }
    n.hybrid_abstract_terminals=std::move(terminals);
    n.hybrid_abstract_edges=std::move(edges);
    n.hybrid_abstract_layer_supply_profiles.clear();
    n.skeleton_nodes.clear();n.skeleton_edges.clear();n.node_key_to_id.clear();
    n.skeleton_adj.clear();n.skeleton_parent.clear();n.skeleton_children.clear();n.skeleton_tree_order.clear();
    n.skeleton_root=-1;n.skeleton_is_connected=false;n.skeleton_is_tree=false;
    n.skeleton_pin_node_count=0;n.skeleton_via_edge_count=0;n.skeleton_bridge_edge_count=0;
    n.skeleton_dp_cost.clear();n.skeleton_dp_hbt_used.clear();n.skeleton_dp_choice_offset.clear();
    n.skeleton_dp_child_layer_choice.clear();n.skeleton_dp_assigned_layer.clear();
    n.skeleton_dp_root_layer=-1;n.skeleton_dp_total_cost=INF;
    n.skeleton_dp_total_hbt=0;n.skeleton_dp_feasible=false;
    n.rsmt.clear();n.points.clear();n.layer.clear();
    n.rsmt_h_segments.clear();n.rsmt_v_segments.clear();
    n.rsmt_h_segment_route_layer.clear();n.rsmt_v_segment_route_layer.clear();
    n.rsmt_via_endpoints_encoded.clear();
    for (auto& problem:n.die_local_problems) {
        problem.assigned_skeleton_nodes.clear();problem.layer_assignment_ready=false;
    }
    n.initial_grouped_handoff_graph=selected;
    n.initial_grouped_handoff_ready=true;
    return true;
}

// Prepare the winner once, on the caller's frozen component background.
// Only successful completion publishes the per-net metadata and addition.
// The caller restores/releases compact_reference and merges in original order.
namespace production_initial_tree_detail {
template<class Materialize>
static bool publish(net& target, const ProductionInitialTreeDonor& donor,
    const std::vector<std::vector<int>>& selected_graph, RsmtOverlayDeltaBuffer& selected_addition,
    bool include_geometry, Materialize&& materialize) {
    if (!donor.valid || donor.original_net_id != target.original_net_id ||
        donor.context.die != target.input_die) return false;
    ProductionInitialTreeDonor current;
    if (!prepareProductionInitialTreeInput(target, current)) return false;
    std::vector<std::vector<int>> graph;
    if (!normalizeProductionInitialTreeGraph(selected_graph, current.legal_pins, graph)) return false;
    net prepared = target;
    RsmtOverlayDeltaBuffer addition;
    {
        ScopedRsmtOverlayDeltaCapture capture(&addition);
        ScopedProductionInitialTreeSeed seed(prepared, graph);
        if (include_geometry) {
            auto geometry_context = current.context;
            geometry_context.layer = -1; // Forecast has no physical-layer ownership.
            rsmt_snapshot_apply_topology_graph_delta_host(graph, geometry_context, 1.0);
        }
        materialize(prepared);
    }
    if (!include_geometry) for (const auto& event : addition.events)
        if (event.kind != RsmtOverlayKind::LayerHorizontal && event.kind != RsmtOverlayKind::LayerVertical)
            throw std::logic_error("initial metadata publication changed geometry feedback");
    target = std::move(prepared); selected_addition = std::move(addition); return true;
}

} // namespace production_initial_tree_detail
static bool publishProductionInitialTree(net& target, const ProductionInitialTreeDonor& donor,
    const std::vector<std::vector<int>>& selected_graph, RsmtOverlayDeltaBuffer& selected_addition,
    bool include_geometry = true,
    ProductionInitialTreePublicationKind kind = ProductionInitialTreePublicationKind::FullLegacy) {
    return production_initial_tree_detail::publish(target, donor, selected_graph, selected_addition,
        include_geometry, [kind](net& prepared) {
            prepared.construct_rsmt(kind==ProductionInitialTreePublicationKind::GroupedHandoff);
        });
}

// No CA/SLT selection and no planar geometry feedback is repeated here. The
// fallback prepares a private full representation, then atomically installs
// it and returns only its physical-layer forecast for the caller to merge.
static bool materializeProductionInitialTreeFallback(net& target, RsmtOverlayDeltaBuffer& layer_addition) {
    if (!target.initial_grouped_handoff_ready) {layer_addition={};return true;}
    ProductionInitialTreeDonor input;
    if (!prepareProductionInitialTreeInput(target,input)) return false;
    input.valid=true;
    const auto selected=target.initial_grouped_handoff_graph;
    net prepared=target;
    RsmtOverlayDeltaBuffer addition;
    if (!publishProductionInitialTree(prepared,input,selected,addition,false,
            ProductionInitialTreePublicationKind::FullLegacy)) return false;
    ProductionInitialTreeGeometryCheck check;
    if (!validateProductionInitialTreePublication(target,selected,prepared,check)) return false;
    target=std::move(prepared);layer_addition=std::move(addition);return true;
}
