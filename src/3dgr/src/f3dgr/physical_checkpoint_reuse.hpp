#pragma once
#include <cstddef>
#include <cstdint>
#include <tuple>

namespace f3dgr::physical_checkpoint {
// This proof applies only to the immutable post-LA interval in timing3d.
// It does not make an arbitrary dirty-route flag sufficient for reuse: the
// caller must also exclude every optional physical/reference writer.
struct Policy {
    bool three_d = false, timing3d = false, grouped = false;
    int physical_maze_rounds = -1;
    bool m2_before_maze = false, loop_fix = false, reference_probe = false;
    bool checkpoint_diagnostics = false;
    bool noWriterWindow() const {
        return three_d && timing3d && grouped && physical_maze_rounds == 0 &&
               !m2_before_maze && !loop_fix && !reference_probe;
    }
};

struct Stamp {
    bool initialized = false, full_rebuild_required = true, dirty_all = false;
    bool demand_authoritative = false;
    std::size_t dirty_nets = 0, route_slots = 0;
    long long canonical_epoch = 0;
    std::uint64_t hbt_topology_revision = 0;
    int net_count = 0, grid_size = 0, layers = 0;
    std::uintptr_t routes = 0, demand = 0, capacity = 0, pin_counts = 0;
    bool closed() const {
        return initialized && !full_rebuild_required && !dirty_all && !dirty_nets &&
               demand_authoritative && canonical_epoch > 0 && net_count > 0 &&
               route_slots > 0 && grid_size > 0 && layers > 0 &&
               routes && demand && capacity && pin_counts;
    }
    auto identity() const {
        return std::tie(canonical_epoch,hbt_topology_revision,net_count,grid_size,layers,
                        route_slots,routes,demand,capacity,pin_counts);
    }
    bool sameClosedImage(const Stamp& other) const {
        return closed() && other.closed() && identity() == other.identity();
    }
};

struct ReuseProof {
    Policy policy;
    Stamp at_close, at_bind;
    bool reference_bound = false;
    bool mayOmitRepairSnapshot() const {
        return policy.noWriterWindow() && at_close.closed();
    }
    bool mayReuseDemand(const Stamp& now) const {
        return policy.noWriterWindow() && at_close.sameClosedImage(now);
    }
    void captureReference(bool bound, const Stamp& now) {
        reference_bound = bound;
        at_bind = now;
    }
    bool mayReuseReference(const Stamp& now) const {
        return reference_bound && !policy.checkpoint_diagnostics &&
               mayReuseDemand(now) && at_bind.sameClosedImage(now);
    }
};

// Extend the post-LA proof to the guide consumer only when the intervening
// optional writers are absent. No route scan is needed. The post-route Tcl
// hook runs after the complete embedded router returns, outside this interval.
struct GuideReusePolicy {
    bool enabled = false, post_maze_reference_reused = false;
    bool pin_repair_pending = false, route_loop_break = false;
    bool guide_refinement = false, share_gate = false;
    bool mayReuse(const ReuseProof& proof, const Stamp& now) const {
        return enabled && post_maze_reference_reused && !pin_repair_pending &&
               !route_loop_break && !guide_refinement && !share_gate &&
               proof.mayReuseReference(now);
    }
};
} // namespace f3dgr::physical_checkpoint
