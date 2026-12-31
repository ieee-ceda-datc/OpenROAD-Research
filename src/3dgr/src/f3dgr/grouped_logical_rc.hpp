#pragma once

// Complete logical-net timing over grouped route images. The caller owns
// the current routes/resource transaction and freezes one electrical mode
// for the whole unit. This kernel owns no route state and never falls back.
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>
#include "ceff_driver_cost.hpp"
#include "timing_snapshot.hpp"

namespace f3dgr::grouped_logical_rc {

enum class TimingMode { Unavailable, Linear, Ceff };

struct MandatoryBond {
    int connection = -1;
    std::array<int, 2> side_indices{{-1, -1}};
    std::array<int, 2> terminals{{-1, -1}};
};

struct LogicalUnit {
    int source_net = -1;
    int source_terminal = -1; // embedded::Net terminal order
    std::vector<int> original_nets;
    int side_count = 0;
    std::vector<std::vector<int>> boundary_terminals;
    std::vector<MandatoryBond> mandatory_bonds;
    double bond_r_ohm = 0.0;
    double bond_c_ff = 0.0;
    TimingMode mode = TimingMode::Unavailable;
};

struct SideRcImage {
    int original_net = -1;
    std::vector<timing::RouteSegment> segments;
    std::vector<timing::RcPin> pins;
    // One Problem terminal per input pin, including the boundary terminal.
    // The raw pins' caps/driver flags are not electrical authorities.
    std::vector<int> terminal_id;
};

struct ElectricalView {
    const std::vector<timing::InitialNetTiming>* by_original_net = nullptr;
};

struct JoinedPinRef {
    int original_net = -1;
    int side_index = -1;
    int input_pin = -1;
    int terminal = -1;
};

struct LogicalTimingEvaluation {
    bool valid = false;
    double loss_ps = 0.0;
    ceff::DriverCost driver;
    // Collected only when the caller immediately reuses the full response.
    std::vector<double> driver_arc_delays;
    timing::RouteRcTree tree;
    // Both arrays follow tree.pin_node input order; boundary pins are absent.
    std::vector<JoinedPinRef> pin_refs;
    std::vector<double> pin_weights;
    const char* failure = "not_evaluated";
    timing::RcTreeStatus rc_status = timing::RcTreeStatus::InvalidInput;
};

// `sides` has exactly unit.side_count entries in original_nets order.
// Every original terminal occurs once, including colocated terminals. For a
// mandatory-HBT tree, every boundary pin supplies its live landing coordinate only;
// the physical HBT owns its entire pi capacitance. All HBT segments use the
// unit's actual bond R/C, never the grouped optional-stack padding.
inline LogicalTimingEvaluation evaluate(
    const timing::RcTechnology& grouped_technology,
    const LogicalUnit& unit,
    const std::vector<SideRcImage>& sides,
    ElectricalView electrical,bool collect_driver_response=false) {
    LogicalTimingEvaluation out;
    auto fail = [&](const char* reason) {
        out.failure = reason;
        return out;
    };
    if (unit.mode != TimingMode::Linear && unit.mode != TimingMode::Ceff)
        return fail("electrical_mode_unavailable");
    if (electrical.by_original_net == nullptr) return fail("electrical_view_missing");
    if (unit.side_count < 1 ||
        sides.size() != static_cast<std::size_t>(unit.side_count) ||
        unit.original_nets.size() != sides.size() ||
        unit.boundary_terminals.size() != sides.size())
        return fail("unit_side_count");
    if (!std::isfinite(unit.bond_r_ohm) || unit.bond_r_ohm < 0.0 ||
        !std::isfinite(unit.bond_c_ff) || unit.bond_c_ff < 0.0)
        return fail("bond_rc_invalid");
    const auto& input = *electrical.by_original_net;
    if (unit.source_net < 0 || unit.source_net >= static_cast<int>(input.size()))
        return fail("source_net_invalid");
    const auto& source = input[unit.source_net];
    if (unit.source_terminal < 0 || unit.source_terminal != source.driver_terminal)
        return fail("source_terminal_invalid");
    if (unit.mode == TimingMode::Ceff && !source.driver_ceff)
        return fail("ceff_model_unavailable");
    if (unit.mode == TimingMode::Linear &&
        (!std::isfinite(source.driver_load_price) || source.driver_load_price < 0.0))
        return fail("linear_price_invalid");

    std::vector<timing::RouteSegment> segments;
    std::vector<timing::RcPin> pins;
    // The component graph is a tree rooted at the one real source. Its edge
    // endpoints identify every pseudo boundary driver and every folded load
    // to omit; each actual bond is added below exactly once.
    const int n = unit.side_count;
    if (unit.mandatory_bonds.size() != static_cast<std::size_t>(n - 1))
        return fail("bond_count");
    std::vector<std::vector<int>> adjacency(n);
    std::vector<int> parent(n, -1), parent_bond(n, -1);
    std::vector<std::vector<int>> boundary_owner(n);
    std::vector<std::vector<timing::GridNode>> boundary_nodes(n);
    int source_side = -1;
    for (int k = 0; k < n; ++k) {
        const int net = unit.original_nets[k];
        if (net < 0 || net >= static_cast<int>(input.size()) || sides[k].original_net != net)
            return fail("side_net_mapping");
        if (std::find(unit.original_nets.begin(), unit.original_nets.begin() + k, net) !=
            unit.original_nets.begin() + k) return fail("side_net_duplicate");
        const auto& frozen = input[net];
        if (!frozen.valid || frozen.clock) return fail("electrical_input_invalid");
        const auto count = frozen.cap_ff.size();
        if (count == 0 || frozen.sink_weight.size() != count || frozen.mapped.size() != count)
            return fail("electrical_terminal_shape");
        boundary_owner[k].assign(count, -1);
        boundary_nodes[k].resize(count);
        for (int terminal : unit.boundary_terminals[k]) {
            if (terminal < 0 || terminal >= static_cast<int>(count))
                return fail("boundary_terminal_invalid");
            if (boundary_owner[k][terminal] != -1) return fail("boundary_terminal_duplicate");
            boundary_owner[k][terminal] = -2;
        }
        if (net == unit.source_net) source_side = k;
    }
    if (source_side < 0) return fail("source_not_unique");
    std::vector<int> connection_ids;
    for (int edge = 0; edge < static_cast<int>(unit.mandatory_bonds.size()); ++edge) {
        const auto& bond = unit.mandatory_bonds[edge];
        if (bond.connection < 0) return fail("bond_connection_invalid");
        if (std::find(connection_ids.begin(), connection_ids.end(), bond.connection) !=
            connection_ids.end()) return fail("bond_connection_duplicate");
        connection_ids.push_back(bond.connection);
        if (bond.side_indices[0] == bond.side_indices[1]) return fail("bond_self_loop");
        for (int endpoint = 0; endpoint < 2; ++endpoint) {
            const int side = bond.side_indices[endpoint], terminal = bond.terminals[endpoint];
            if (side < 0 || side >= n) return fail("bond_side_invalid");
            if (terminal < 0 || terminal >= static_cast<int>(boundary_owner[side].size()) ||
                boundary_owner[side][terminal] == -1) return fail("bond_boundary_mapping");
            if (boundary_owner[side][terminal] != -2) return fail("bond_boundary_duplicate");
            boundary_owner[side][terminal] = edge;
            adjacency[side].push_back(edge);
        }
    }
    for (const auto& side : boundary_owner)
        for (int edge : side) if (edge == -2) return fail("boundary_unconnected");
    std::vector<int> traversal{source_side};
    parent[source_side] = source_side;
    for (std::size_t next = 0; next < traversal.size(); ++next) {
        const int side = traversal[next];
        for (int edge : adjacency[side]) {
            if (edge == parent_bond[side]) continue;
            const auto& bond = unit.mandatory_bonds[edge];
            const int peer = bond.side_indices[0] == side ? bond.side_indices[1] : bond.side_indices[0];
            if (parent[peer] != -1) return fail("bond_cycle");
            parent[peer] = side;
            parent_bond[peer] = edge;
            traversal.push_back(peer);
        }
    }
    if (traversal.size() != sides.size()) return fail("bond_disconnected");
    int source_count = 0;
    auto valid_node = [&](const timing::GridNode& node) {
        return node.layer >= 0 && node.layer < static_cast<int>(grouped_technology.layers.size()) &&
               node.x >= 0 && node.x < static_cast<int>(grouped_technology.x_center_um.size()) &&
               node.y >= 0 && node.y < static_cast<int>(grouped_technology.y_center_um.size());
    };
    for (int k = 0; k < unit.side_count; ++k) {
        const auto& side = sides[k];
        const int net = unit.original_nets[k];
        if (net < 0 || net >= static_cast<int>(input.size()) || side.original_net != net)
            return fail("side_net_mapping");
        const auto& frozen = input[net];
        if (!frozen.valid || frozen.clock) return fail("electrical_input_invalid");
        const auto count = frozen.cap_ff.size();
        if (count == 0 || frozen.sink_weight.size() != count || frozen.mapped.size() != count)
            return fail("electrical_terminal_shape");
        if (side.pins.size() != side.terminal_id.size()) return fail("side_pin_shape");
        if (net == unit.source_net) {
            if (unit.source_terminal >= static_cast<int>(count) ||
                boundary_owner[k][unit.source_terminal] >= 0)
                return fail("source_terminal_invalid");
        } else {
            const auto& incoming = unit.mandatory_bonds[parent_bond[k]];
            const int endpoint = incoming.side_indices[0] == k ? 0 : 1;
            if (frozen.driver_terminal != incoming.terminals[endpoint])
                return fail("source_not_unique");
        }
        std::vector<char> seen(count, 0);
        for (int p = 0; p < static_cast<int>(side.pins.size()); ++p) {
            const int terminal = side.terminal_id[p];
            if (terminal < 0 || terminal >= static_cast<int>(count))
                return fail("terminal_mapping_invalid");
            if (seen[terminal]) return fail("terminal_duplicate");
            seen[terminal] = 1;
            if (!valid_node(side.pins[p].node)) return fail("pin_coordinate_invalid");
            if (boundary_owner[k][terminal] >= 0) {
                boundary_nodes[k][terminal] = side.pins[p].node;
                continue;
            }
            if (!frozen.mapped[terminal]) return fail("terminal_unmapped");
            const bool driver = net == unit.source_net && terminal == unit.source_terminal;
            if (driver) ++source_count;
            const double cap = driver ? 0.0 : frozen.cap_ff[terminal];
            const double weight = driver ? 0.0 : frozen.sink_weight[terminal];
            if (!std::isfinite(cap) || cap < 0.0) return fail("terminal_cap_invalid");
            if (!std::isfinite(weight) || weight < 0.0) return fail("terminal_weight_invalid");
            pins.push_back({side.pins[p].node, cap, driver});
            out.pin_refs.push_back({net, k, p, terminal});
            out.pin_weights.push_back(weight);
        }
        for (char present : seen) if (!present) return fail("terminal_missing");
        segments.insert(segments.end(), side.segments.begin(), side.segments.end());
    }
    if (source_count != 1) return fail("source_not_unique");
    std::vector<std::array<int, 5>> physical_bonds;
    for (const auto& bond : unit.mandatory_bonds) {
        const auto& a = boundary_nodes[bond.side_indices[0]][bond.terminals[0]];
        const auto& b = boundary_nodes[bond.side_indices[1]][bond.terminals[1]];
        if (grouped_technology.layers[a.layer].die == grouped_technology.layers[b.layer].die)
            return fail("boundary_same_die");
        const auto& lower = a.layer < b.layer ? a : b;
        const auto& upper = a.layer < b.layer ? b : a;
        for (int layer = lower.layer; layer < upper.layer; ++layer) {
            if (grouped_technology.layers[layer].die == grouped_technology.layers[layer+1].die)
                continue;
            const std::array<int, 5> key{{layer,lower.x,lower.y,upper.x,upper.y}};
            // The RC builder unions duplicate physical edges. Two declared
            // mandatory bonds may not silently lose one capacitor this way.
            if (std::find(physical_bonds.begin(),physical_bonds.end(),key) != physical_bonds.end())
                return fail("bond_geometry_duplicate");
            physical_bonds.push_back(key);
        }
        segments.push_back({a, b, timing::SegmentKind::Hbt});
    }

    try {
        auto technology = grouped_technology;
        technology.hbt_r_ohm = unit.bond_r_ohm;
        technology.hbt_c_ff = unit.bond_c_ff;
        out.rc_status = timing::buildRouteRcTree(technology, segments, pins, out.tree, false);
        if (out.rc_status != timing::RcTreeStatus::Ok) {
            switch (out.rc_status) {
                case timing::RcTreeStatus::BadDriver: return fail("rc_bad_driver");
                case timing::RcTreeStatus::Cycle: return fail("rc_cycle");
                case timing::RcTreeStatus::Disconnected: return fail("rc_disconnected");
                default: return fail("rc_invalid");
            }
        }
        if (unit.mode == TimingMode::Ceff) {
            out.driver = ceff::driverCost(out.tree, source.driver_arcs, source.driver_slew_price,
                ceff::referenceDominatedRfEnabled(),
                collect_driver_response?&out.driver_arc_delays:nullptr);
            if (!out.driver.valid) return fail(out.driver.failure_reason);
            out.loss_ps = out.driver.loss_ps;
        } else {
            out.loss_ps = source.driver_load_price * timing::totalCapFf(out.tree);
        }
        for (int p = 0; p < static_cast<int>(pins.size()); ++p) {
            const double elmore = timing::pinElmorePs(out.tree, p);
            if (!std::isfinite(elmore) || elmore < 0.0) return fail("elmore_nonfinite");
            out.loss_ps += out.pin_weights[p] * elmore;
        }
        if (!std::isfinite(out.loss_ps)) return fail("loss_nonfinite");
        out.valid = true;
        out.failure = "none";
        return out;
    } catch (const std::overflow_error&) {
        return fail("rc_moment_overflow");
    } catch (const std::invalid_argument&) {
        return fail("rc_argument_invalid");
    } catch (const std::out_of_range&) {
        return fail("rc_index_invalid");
    }
}

} // namespace f3dgr::grouped_logical_rc
