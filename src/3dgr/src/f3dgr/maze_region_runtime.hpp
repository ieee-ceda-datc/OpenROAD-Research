// Included inside graph, after the shared physical Maze and transaction
// primitives. Standard-library includes belong in model.hpp, outside graph.
#pragma once

struct MazeRegionNetCpu {
    int net_id = -1;
    int original_net_id = -1;
    vector<pair<int, int>> before, after;
    vector<unsigned char> before_demand, after_demand;
    int hotspot_x = 0, hotspot_y = 0;
    double pressure = 0.0;
    int edits = 0;
};

static inline double maze_region_pair_pressure_cpu(
    const pair<int, int>& pair, const vector<float>& wire,
    const vector<float>& cap, const f3dgr::maze_regions::Box* core,
    int* hot_x = nullptr, int* hot_y = nullptr) {
    const GridCoord a = IDX_decode(pair.first), b = IDX_decode(pair.second);
    if (a.l != b.l || (a.x != b.x && a.y != b.y)) return 0.0;
    double pressure = 0.0, peak = 0.0;
    auto visit = [&] (int x, int y, int nx, int ny) {
        if (core && (!core->contains(x, y) || !core->contains(nx, ny))) return;
        const int edge = IDX(a.l, x, y);
        const double excess = max(0.0, double(wire[edge]) - double(cap[edge]));
        pressure += excess;
        if (excess > peak) {
            peak = excess;
            if (hot_x) *hot_x = x;
            if (hot_y) *hot_y = y;
        }
    };
    if (a.y == b.y)
        for (int x = min(a.x, b.x); x < max(a.x, b.x); ++x)
            visit(x, a.y, x + 1, a.y);
    else
        for (int y = min(a.y, b.y); y < max(a.y, b.y); ++y)
            visit(a.x, y, a.x, y + 1);
    return pressure;
}

static inline bool maze_region_delta_inside_cpu(
    const vector<pair<int, double>>& delta,
    const f3dgr::maze_regions::Box& core, bool wire) {
    for (const auto& entry : delta) {
        const GridCoord point = IDX_decode(entry.first);
        if (!core.contains(point.x, point.y)) return false;
        if (wire) {
            const int direction = full_stack_layer_dir_cpu(point.l);
            if (!core.contains(point.x + (direction == 0),
                               point.y + (direction == 1))) return false;
        }
    }
    return true;
}

static inline bool maze_region_reroute_net_cpu(
    MazeRegionNetCpu& net, const f3dgr::maze_regions::Box& core,
    f3dgr::maze_regions::Demand& wire, f3dgr::maze_regions::Demand& via,
    const vector<float>& capacity_cpu, const vector<float>& via_capacity_cpu,
    const vector<float>& history_cpu, const AceCongestionSnapshot& ace,
    const CanonicalRouteGraphCpu& graph_snapshot) {
    int chosen = -1;
    double pressure = 0.0;
    for (int index = 0; index < int(net.after.size()); ++index) {
        const double value = maze_region_pair_pressure_cpu(
            net.after[index], wire.values(), capacity_cpu, &core);
        if (value > pressure) { pressure = value; chosen = index; }
    }
    if (chosen < 0) return false;
    const auto old_pair = net.after[chosen];
    const GridCoord a = IDX_decode(old_pair.first), b = IDX_decode(old_pair.second);
    f3dgr::maze_regions::AxisSegment clipped{a.x, a.y, b.x, b.y};
    if (!f3dgr::maze_regions::clipAxisSegment(core, clipped)) return false;
    const int cut_first = IDX(a.l, clipped.x0, clipped.y0);
    const int cut_second = IDX(a.l, clipped.x1, clipped.y1);
    vector<pair<int, int>> retained = net.after;
    retained.erase(retained.begin() + chosen);
    if (old_pair.first != cut_first) retained.emplace_back(old_pair.first, cut_first);
    if (cut_second != old_pair.second) retained.emplace_back(cut_second, old_pair.second);
    auto forest = build_production_sparse_msmd_forest_cpu(retained, cut_first, cut_second);
    if (!forest.valid) return false;
    const int die = stage3_layer_die_cpu(a.l);
    auto local_points = [&] (const vector<int>& input) {
        vector<int> output;
        for (int encoded : input) {
            const GridCoord point = IDX_decode(encoded);
            if (core.contains(point.x, point.y) && stage3_layer_die_cpu(point.l) == die)
                output.push_back(encoded);
        }
        return output;
    };
    const auto sources = local_points(forest.first_grid_points);
    const auto sinks = local_points(forest.second_grid_points);
    if (sources.empty() || sinks.empty()) return false;
    vector<unsigned char> retained_demands;
    if (!build_canonical_route_pair_demand_factors_cpu(retained, net.net_id, retained_demands))
        return false;
    CanonicalSerializedNetResourcePatchCpu release;
    if (!build_canonical_serialized_net_resource_replacement_deltas_cpu(
            net.after, net.after_demand, retained, retained_demands, net.net_id, release))
        return false;
    ExpandedMazeDemandOverlay wire_release, via_release;
    wire_release.build(release.wire_deltas);
    via_release.build(release.ordinary_via_deltas);
    vector<unsigned char> layer_mask(L, 0);
    for (int layer = 0; layer < L; ++layer)
        layer_mask[layer] = stage3_layer_die_cpu(layer) == die;
    ExpandedSource3dMazeSearchControl control;
    control.force_dense = true;
    control.force_unidirectional_astar = true;
    control.use_raw_wire_history_price = true;
    control.allow_hbt_transitions = false;
    control.exact_tof_first = true;
    vector<int> path;
    int hbt_cost = 0;
    const double df = double(net.after_demand[chosen]);
    const auto status = expanded_source_3d_maze_search_cpu(
        sources, sinks, df, wire.values(), capacity_cpu, history_cpu, ace,
        core.x0, core.x1 - 1, core.y0, core.y1 - 1, path, hbt_cost,
        nullptr, nullptr, &wire_release, nullptr, nullptr, &layer_mask,
        nullptr, nullptr, net.net_id, &via.values(), &via_capacity_cpu,
        nullptr, &via_release, &control);
    if (!expanded_source_3d_maze_search_routed(status)) return false;
    const auto connection = reconstruct_production_sparse_msmd_path_cpu(forest, std::move(path));
    if (!connection.valid) return false;
    vector<pair<int, int>> after = retained;
    append_compressed_path_pairs_cpu(connection.physical_connection_path, after);
    const int route_cap = (pin_cnt_sum_cpu[net.net_id + 1] - pin_cnt_sum_cpu[net.net_id]) * ROUTE_PER_PIN;
    if (1 + 2 * after.size() > size_t(route_cap)) return false;
    vector<unsigned char> after_demands;
    if (!build_canonical_route_pair_demand_factors_cpu(after, net.net_id, after_demands))
        return false;
    CanonicalSerializedNetResourcePatchCpu patch;
    if (!build_canonical_serialized_net_resource_replacement_deltas_cpu(
            net.after, net.after_demand, after, after_demands, net.net_id, patch) ||
        !patch.hbt_deltas.empty() ||
        !maze_region_delta_inside_cpu(patch.wire_deltas, core, true) ||
        !maze_region_delta_inside_cpu(patch.ordinary_via_deltas, core, false)) return false;
    auto wire_delta = patch.wire_deltas;
    const auto overflow = internal_edge_overflow_delta_cpu(wire_delta, wire.values(), capacity_cpu);
    if (internal_edge_total_overflow_delta_cpu(overflow) >= -1.0e-8 ||
        overflow.zero_capacity_delta > 1.0e-8) return false;
    if (!original_net_route_tree_connected_with_override_cpu(
            net.original_net_id, net.net_id, &after, &graph_snapshot) ||
        !original_net_route_respects_contest_hbt_contract_with_override_cpu(
            net.original_net_id, net.net_id, &after, &graph_snapshot)) return false;
    // All channels are preflighted before any private write. Other workers
    // see neither the ripup nor the accepted local after-image.
    if (!wire.canApply(patch.wire_deltas) || !via.canApply(patch.ordinary_via_deltas))
        return false;
    if (!wire.apply(patch.wire_deltas) || !via.apply(patch.ordinary_via_deltas))
        throw runtime_error("Maze region private transaction lost its preflight");
    net.after = std::move(after);
    net.after_demand = std::move(after_demands);
    ++net.edits;
    return true;
}

static inline int run_maze_region_workers_cpu(
    vector<float>& demand_cpu, const vector<float>& capacity_cpu,
    vector<float>& via_demand_cpu, const vector<float>& via_capacity_cpu) {
    if (!MAZE_REGION_PARALLEL) return 0;
    const double started = elapsed_time();
    const int round = max(1, stage3_maze_round_cpu().load(std::memory_order_relaxed));
    const f3dgr::maze_regions::Partition partition(MAX_X, MAX_Y, MAZE_REGION_SIZE, round);
    const auto& graph_snapshot = ensure_canonical_route_graph_current_cpu("maze_regions_snapshot");
    ensure_host_edge_cost_cache_cpu();
    vector<MazeRegionNetCpu> candidates;
    for (int net_id = 0; net_id < NET_NUM; ++net_id) {
        const int original = nets[net_id].original_net_id;
        // Whole-original-net max-union accounting is retained. Multi-slice
        // originals are handled by the existing full physical transaction.
        if (original < 0 || original >= int(db::nets.size()) ||
            db::nets[original].subnets.size() != 1) continue;
        const size_t base = size_t(pin_cnt_sum_cpu[net_id]) * ROUTE_PER_PIN;
        const int hi = routes[base];
        const int cap = (pin_cnt_sum_cpu[net_id + 1] - pin_cnt_sum_cpu[net_id]) * ROUTE_PER_PIN;
        if (hi < 3 || hi > cap) continue;
        MazeRegionNetCpu net;
        net.net_id = net_id; net.original_net_id = original;
        for (int slot = 1; slot + 1 < hi; slot += 2) {
            const pair<int, int> pair{routes[base + slot], routes[base + slot + 1]};
            net.before.push_back(pair);
            net.before_demand.push_back(routes_demand[base + slot]);
            int x = 0, y = 0;
            const double pressure = maze_region_pair_pressure_cpu(pair, demand_cpu, capacity_cpu, nullptr, &x, &y);
            if (pressure > net.pressure) { net.pressure = pressure; net.hotspot_x = x; net.hotspot_y = y; }
        }
        if (net.pressure <= 0.0) continue;
        net.after = net.before; net.after_demand = net.before_demand;
        candidates.push_back(std::move(net));
    }
    stable_sort(candidates.begin(), candidates.end(), [] (const auto& a, const auto& b) {
        return a.pressure > b.pressure;
    });
    vector<f3dgr::maze_regions::Job> jobs;
    for (size_t index = 0; index < candidates.size(); ++index) {
        const auto& net = candidates[index];
        jobs.push_back({index, net.original_net_id, net.hotspot_x, net.hotspot_y});
    }
    const auto work = f3dgr::maze_regions::makeWork(partition, jobs);
    vector<float> history_cpu;
    if (history_cost) {
        history_cpu.resize(TOTAL_GRID_SIZE);
        hostCopy(history_cpu.data(), history_cost, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    }
    const auto ace = compute_ace_congestion_snapshot_cpu(demand_cpu, capacity_cpu);
    const int threads = min(int(work.size()), expanded_source_maze_cpu_thread_count());
    #pragma omp parallel num_threads(max(1, threads))
    {
        f3dgr::maze_regions::Demand private_wire, private_via;
        private_wire.beginWave(demand_cpu);
        private_via.beginWave(via_demand_cpu);
        #pragma omp for schedule(dynamic, 1)
        for (int index = 0; index < int(work.size()); ++index) {
            const auto& region = work[index];
            for (int inner = 0; inner < MAZE_REGION_LOCAL_ITERATIONS; ++inner) {
                int edits = 0;
                for (size_t net_index : region.jobs)
                    edits += maze_region_reroute_net_cpu(candidates[net_index], region.core,
                        private_wire, private_via, capacity_cpu, via_capacity_cpu,
                        history_cpu, ace, graph_snapshot);
                if (edits == 0) break;
            }
            private_wire.endRegion(); private_via.endRegion();
        }
    }
    // Independent cores have disjoint typed resource patches, and originals
    // own exactly one worker. Recompute the combined patch from complete net
    // images rather than trusting search-local bookkeeping.
    vector<pair<int, double>> wire_delta, via_delta;
    vector<int> changed;
    for (int index = 0; index < int(candidates.size()); ++index) {
        auto& net = candidates[index];
        if (!net.edits) continue;
        CanonicalSerializedNetResourcePatchCpu patch;
        if (!build_canonical_serialized_net_resource_replacement_deltas_cpu(
                net.before, net.before_demand, net.after, net.after_demand, net.net_id, patch))
            throw runtime_error("Maze region complete after-image is invalid");
        wire_delta.insert(wire_delta.end(), patch.wire_deltas.begin(), patch.wire_deltas.end());
        via_delta.insert(via_delta.end(), patch.ordinary_via_deltas.begin(), patch.ordinary_via_deltas.end());
        changed.push_back(index);
    }
    if (changed.empty()) {
        printf("    [3d-maze-regions] round=%d size=%d regions=%zu nets=%zu committed=0 time=%.4fs\n",
               round, MAZE_REGION_SIZE, work.size(), candidates.size(), elapsed_time() - started);
        return 0;
    }
    f3dgr::maze_regions::Demand wire_image, via_image;
    wire_image.beginWave(demand_cpu); via_image.beginWave(via_demand_cpu);
    const auto overflow_delta = internal_edge_overflow_delta_cpu(wire_delta, demand_cpu, capacity_cpu);
    if (internal_edge_total_overflow_delta_cpu(overflow_delta) >= -1.0e-8 ||
        overflow_delta.zero_capacity_delta > 1.0e-8 ||
        !wire_image.canApply(wire_delta) || !via_image.canApply(via_delta))
        throw runtime_error("Maze region aggregate transaction failed preflight");
    wire_image.apply(wire_delta); via_image.apply(via_delta);
    RouteTransactionBackupCpu backup;
    backup.reset();
    for (int index : changed) backup_route_transaction_net_cpu(backup, candidates[index].net_id);
    #pragma omp parallel for num_threads(max(1, threads)) schedule(static)
    for (int index = 0; index < int(changed.size()); ++index) {
        const auto& net = candidates[changed[index]];
        const size_t base = size_t(pin_cnt_sum_cpu[net.net_id]) * ROUTE_PER_PIN;
        const int old_hi = routes[base], new_hi = 1 + 2 * net.after.size();
        for (int pair_index = 0; pair_index < int(net.after.size()); ++pair_index) {
            const int slot = 1 + 2 * pair_index;
            routes[base + slot] = net.after[pair_index].first;
            routes[base + slot + 1] = net.after[pair_index].second;
            routes_demand[base + slot] = net.after_demand[pair_index];
            routes_demand[base + slot + 1] = 0;
        }
        for (int slot = new_hi; slot < old_hi; ++slot) {
            routes[base + slot] = 0; routes_demand[base + slot] = 0;
        }
        routes[base] = new_hi;
    }
    for (int index : changed) {
        const auto& net = candidates[index];
        canonical_route_graph_mark_dirty_net_cpu(net.net_id);
        mark_three_d_route_state_dirty_db_net_cpu(net.original_net_id);
    }
    mark_three_d_route_slots_mutated_cpu("maze_regions_publish");
    rebuild_authoritative_demand_from_current_routes();
    vector<float> rebuilt_wire(TOTAL_GRID_SIZE), rebuilt_via(TOTAL_GRID_SIZE);
    hostCopy(rebuilt_wire.data(), demand, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    hostCopy(rebuilt_via.data(), three_d_via_edge_demand, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    double max_error = 0.0;
    for (int edge = 0; edge < TOTAL_GRID_SIZE; ++edge) {
        max_error = max(max_error, fabs(double(rebuilt_wire[edge]) - wire_image.values()[edge]));
        max_error = max(max_error, fabs(double(rebuilt_via[edge]) - via_image.values()[edge]));
    }
    if (max_error > 1.0e-5) {
        restore_route_transaction_state_cpu(backup);
        throw runtime_error("Maze region independent ledger rebuild disagrees with signed transaction");
    }
    demand_cpu.swap(rebuilt_wire); via_demand_cpu.swap(rebuilt_via);
    if (!f3dgr::residual_fair_wave::checkedAdvanceSearchEnvironmentRevision(
            complete_hbt_maze_persistent_store_cpu().revision))
        throw runtime_error("Maze region publication revision overflow");
    printf("    [3d-maze-regions] round=%d size=%d regions=%zu nets=%zu committed=%zu tof_delta=%.6g ledger_max_error=%.6g time=%.4fs\n",
           round, MAZE_REGION_SIZE, work.size(), candidates.size(), changed.size(),
           internal_edge_total_overflow_delta_cpu(overflow_delta), max_error, elapsed_time() - started);
    return int(changed.size());
}
