#pragma once

// A physical HBT joins RC components. It is neither a timing-graph cell nor
// an extra load folded onto a pseudo driver. This kernel joins existing side
// trees without changing wire geometry. Pin capacitance is supplied afresh so
// legacy placeholder/folded caps cannot enter the passive network.
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>
#include "route_rc_tree.hpp"
#include "timing_snapshot.hpp"

namespace f3dgr::timing {

struct PassiveRcSide {
    int net = -1;
    const RouteRcTree* tree = nullptr;
    // Both arrays use the side tree's input pin order.
    std::vector<int> terminal;
    std::vector<double> pin_cap_ff;
    std::vector<int> boundary_terminals;
};

struct PassiveRcBond {
    int net_a = -1, terminal_a = -1;
    int net_b = -1, terminal_b = -1;
    double r_ohm = 3.0, c_ff = 0.6; // total pi capacitance, once per bond
};

struct PassiveRcPin {
    int net = -1, terminal = -1;
};

struct PassiveRcTree {
    RouteRcTree tree;
    // Original side identity survives rerooting. A local/global layer number
    // cannot identify a side: a side may itself use remote metal.
    std::vector<int> node_net;
    std::vector<int> node_original;
    std::vector<std::pair<int, int>> bond_pins;
    // Same order as tree.pin_node. Boundary pins remain addressable for
    // incremental updates/diagnostics, but carry no Liberty capacitance.
    std::vector<PassiveRcPin> pins;
    std::vector<unsigned char> boundary;
    std::map<std::pair<int, int>, int> pin_index;

    double elmorePs(int net, int terminal) const {
        return pinElmorePs(tree, pin_index.at({net, terminal}));
    }
};

inline PassiveRcTree joinPassiveRcTrees(const std::vector<PassiveRcSide>& sides,
                                       const std::vector<PassiveRcBond>& bonds,
                                       int source_net, int source_terminal) {
    auto require = [](bool ok, const char* what) {
        if (!ok) throw std::invalid_argument(what);
    };
    require(!sides.empty() && bonds.size() + 1 == sides.size(),
            "passive RC: component must have sides-1 bonds");
    struct Edge { int a, b; double r, c; SegmentKind kind; };
    std::vector<Edge> edges;
    std::vector<GridNode> positions;
    std::vector<int> node_net, node_original;
    std::vector<double> pin_caps;
    std::vector<int> input_pin_nodes;
    std::map<int, int> side_ids;
    PassiveRcTree out;
    for (const auto& side : sides) {
        require(side.net >= 0 && side_ids.emplace(side.net, side_ids.size()).second,
                "passive RC: invalid/duplicate side net");
        require(side.tree && !side.tree->nodes.empty(), "passive RC: empty side tree");
        const auto& tree = *side.tree;
        require(side.terminal.size() == tree.pin_node.size() &&
                side.pin_cap_ff.size() == tree.pin_node.size(), "passive RC: pin array mismatch");
        require(positions.size() + tree.nodes.size() < std::size_t(std::numeric_limits<int>::max()),
                "passive RC: node index overflow");
        const int offset = positions.size();
        for (int v = 0; v < int(tree.nodes.size()); ++v) {
            const auto& node = tree.nodes[v];
            positions.push_back(node.at);
            node_net.push_back(side.net);
            node_original.push_back(v);
            pin_caps.push_back(0.0);
            if (!v) continue;
            require(node.parent >= 0 && node.parent < v, "passive RC: side parent order");
            require(std::isfinite(node.r_ohm) && node.r_ohm >= 0.0 &&
                    std::isfinite(node.c_ff) && node.c_ff >= 0.0, "passive RC: invalid wire RC");
            edges.push_back({offset + node.parent, offset + v, node.r_ohm, node.c_ff, node.kind});
        }
        std::vector<int> seen_boundaries;
        for (int k = 0; k < int(tree.pin_node.size()); ++k) {
            require(tree.pin_node[k] >= 0 && tree.pin_node[k] < int(tree.nodes.size()),
                    "passive RC: invalid side pin node");
            const int terminal = side.terminal[k];
            require(terminal >= 0 && out.pin_index.emplace(std::make_pair(side.net, terminal),
                        out.pins.size()).second, "passive RC: duplicate/invalid terminal");
            const bool boundary = std::find(side.boundary_terminals.begin(),
                        side.boundary_terminals.end(), terminal) != side.boundary_terminals.end();
            if (boundary) seen_boundaries.push_back(terminal);
            const double cap = side.pin_cap_ff[k];
            require(std::isfinite(cap) && cap >= 0.0, "passive RC: invalid pin capacitance");
            const int node = offset + tree.pin_node[k];
            if (!boundary && (side.net != source_net || terminal != source_terminal))
                pin_caps[node] += cap;
            input_pin_nodes.push_back(node);
            out.pins.push_back({side.net, terminal});
            out.boundary.push_back(boundary);
        }
        require(seen_boundaries.size() == side.boundary_terminals.size(),
                "passive RC: missing/duplicate boundary terminal");
        out.tree.loops_broken += tree.loops_broken;
    }
    const auto source = out.pin_index.find({source_net, source_terminal});
    require(source != out.pin_index.end() && !out.boundary[source->second],
            "passive RC: source is missing or a placeholder");
    std::vector<unsigned char> bonded(out.pins.size(), 0);
    for (const auto& bond : bonds) {
        const auto a = out.pin_index.find({bond.net_a, bond.terminal_a});
        const auto b = out.pin_index.find({bond.net_b, bond.terminal_b});
        require(a != out.pin_index.end() && b != out.pin_index.end() && bond.net_a != bond.net_b,
                "passive RC: invalid bond endpoints");
        require(out.boundary[a->second] && out.boundary[b->second] &&
                !bonded[a->second] && !bonded[b->second], "passive RC: duplicate/non-boundary bond");
        bonded[a->second] = bonded[b->second] = 1;
        require(std::isfinite(bond.r_ohm) && bond.r_ohm >= 0.0 &&
                std::isfinite(bond.c_ff) && bond.c_ff >= 0.0, "passive RC: invalid bond RC");
        edges.push_back({input_pin_nodes[a->second], input_pin_nodes[b->second],
                         bond.r_ohm, bond.c_ff, SegmentKind::Hbt});
        out.bond_pins.push_back({a->second, b->second});
    }
    require(bonded == out.boundary, "passive RC: unconnected boundary");
    const int count = positions.size();
    require(edges.size() + 1 == positions.size(), "passive RC: edge count");
    // CSR adjacency: two edge references per branch, no per-node heap objects.
    std::vector<int> offsets(count + 1, 0);
    for (const auto& edge : edges) { ++offsets[edge.a + 1]; ++offsets[edge.b + 1]; }
    for (int v = 0; v < count; ++v) offsets[v + 1] += offsets[v];
    auto cursor = offsets;
    std::vector<int> adjacent(2 * edges.size());
    for (int e = 0; e < int(edges.size()); ++e) {
        adjacent[cursor[edges[e].a]++] = e;
        adjacent[cursor[edges[e].b]++] = e;
    }
    const int root = input_pin_nodes[source->second];
    std::vector<int> order{root}, index(count, -1), parent_edge(count, -1);
    index[root] = 0;
    out.tree.nodes.resize(count);
    out.node_net.resize(count);
    out.node_original.resize(count);
    for (int head = 0; head < int(order.size()); ++head) {
        const int old = order[head];
        auto& node = out.tree.nodes[head];
        node.at = positions[old]; node.pin_c_ff = pin_caps[old];
        out.node_net[head] = node_net[old];
        out.node_original[head] = node_original[old];
        for (int p = offsets[old]; p < offsets[old + 1]; ++p) {
            const int e = adjacent[p];
            if (e == parent_edge[old]) continue;
            const auto& edge = edges[e];
            const int next = edge.a == old ? edge.b : edge.a;
            require(index[next] < 0, "passive RC: cyclic component");
            index[next] = order.size(); parent_edge[next] = e; order.push_back(next);
            auto& child = out.tree.nodes[index[next]];
            child.parent = head; child.r_ohm = edge.r; child.c_ff = edge.c; child.kind = edge.kind;
        }
    }
    require(order.size() == positions.size(), "passive RC: disconnected component");
    for (int old : input_pin_nodes) out.tree.pin_node.push_back(index[old]);
    out.tree.driver_pin = source->second;
    updateRcTiming(out.tree);
    return out;
}

// Exact local equivalent for changing one side while the outside RC and
// electrical weights stay frozen. It carries remote subtree loads/weights
// at each outgoing HBT and the weighted common upstream resistance at the
// incoming boundary. The latter includes sibling sinks, not just local sinks.
// Objective DIFFERENCES equal those of the full tree, including finite R/C
// changes; this is stronger than matching a single calibration point.
struct PassiveRcProjection {
    RouteRcTree tree;
    std::vector<int> terminal;
    std::vector<int> original_node;
    std::vector<double> pin_weight;
    std::vector<double> boundary_cap_ff;
    double driver_price_ps_per_ff = 0.0;
    int entry_terminal = -1;
};

inline double passiveRcObjectivePs(const RouteRcTree& tree,
                                   const std::vector<double>& weight,
                                   double driver_price_ps_per_ff) {
    checkPinWeights(tree, weight);
    double loss = driver_price_ps_per_ff * totalCapFf(tree);
    for (int p = 0; p < int(weight.size()); ++p)
        if (p != tree.driver_pin) loss += weight[p] * pinElmorePs(tree, p);
    return loss;
}

// STA adds real Liberty pin capacitance itself. Export only wire/via/bond
// capacitance, keep HBT boundaries internal, and preserve every real pin.
inline RcNetwork exportPassiveRcNetwork(const PassiveRcTree& joined) {
    const auto& tree = joined.tree;
    if (tree.driver_pin < 0 || tree.driver_pin >= int(joined.pins.size()) ||
        tree.pin_node[tree.driver_pin] != 0 || joined.boundary[tree.driver_pin])
        throw std::invalid_argument("passive export: missing real root");
    RcNetwork out;
    out.net = joined.pins[tree.driver_pin].net;
    out.node_cap_ff.assign(tree.nodes.size(), 0.0);
    out.node_terminal.assign(tree.nodes.size(), -1);
    out.node_terminal_net.assign(tree.nodes.size(), -1);
    for (int v = 1; v < int(tree.nodes.size()); ++v) {
        const auto& node = tree.nodes[v];
        out.node_cap_ff[v] += .5 * node.c_ff;
        out.node_cap_ff[node.parent] += .5 * node.c_ff;
        out.resistors.push_back({node.parent, v, node.r_ohm});
    }
    // Install the actual source first if several pins share the root node.
    auto attach = [&](int p) {
        if (joined.boundary[p]) return;
        int v = tree.pin_node[p];
        if (out.node_terminal[v] >= 0) {
            const int next = out.node_cap_ff.size();
            out.resistors.push_back({v, next, 1e-3});
            out.node_cap_ff.push_back(0.0);
            out.node_terminal.push_back(-1);
            out.node_terminal_net.push_back(-1);
            v = next;
        }
        out.node_terminal[v] = joined.pins[p].terminal;
        out.node_terminal_net[v] = joined.pins[p].net;
    };
    attach(tree.driver_pin);
    for (int p = 0; p < int(joined.pins.size()); ++p)
        if (p != tree.driver_pin) attach(p);
    return out;
}

inline PassiveRcProjection projectPassiveRcSide(
    const PassiveRcTree& joined, int side_net,
    const std::vector<double>& pin_weight, double driver_price_ps_per_ff) {
    auto require = [](bool ok, const char* what) {
        if (!ok) throw std::invalid_argument(what);
    };
    const auto& full = joined.tree;
    require(joined.node_net.size() == full.nodes.size() &&
            joined.node_original.size() == full.nodes.size() &&
            joined.pins.size() == full.pin_node.size() &&
            joined.boundary.size() == joined.pins.size(), "passive projection: identity mismatch");
    checkPinWeights(full, pin_weight);
    require(std::isfinite(driver_price_ps_per_ff) && driver_price_ps_per_ff >= 0.0,
            "passive projection: invalid driver price");
    for (int p = 0; p < int(pin_weight.size()); ++p)
        require(std::isfinite(pin_weight[p]) && pin_weight[p] >= 0.0 &&
                (!joined.boundary[p] || pin_weight[p] == 0.0),
                "passive projection: invalid/boundary endpoint weight");
    const auto gradient = rcGradient(full, pin_weight, 0.0);
    PassiveRcProjection out;
    std::vector<int> local(full.nodes.size(), -1), local_pin(joined.pins.size(), -1);
    int entry = -1;
    for (int v = 0; v < int(full.nodes.size()); ++v) {
        if (joined.node_net[v] != side_net) continue;
        local[v] = out.tree.nodes.size();
        auto node = full.nodes[v];
        if (node.parent < 0 || joined.node_net[node.parent] != side_net) {
            require(entry < 0 && out.tree.nodes.empty(), "passive projection: multiple entries");
            entry = v;
            node.parent = -1; node.r_ohm = node.c_ff = 0.0;
        } else {
            require(local[node.parent] >= 0, "passive projection: parent order");
            node.parent = local[node.parent];
        }
        out.tree.nodes.push_back(node);
        out.original_node.push_back(joined.node_original[v]);
    }
    require(entry >= 0, "passive projection: missing side");
    for (int p = 0; p < int(joined.pins.size()); ++p) {
        if (joined.pins[p].net != side_net) continue;
        local_pin[p] = out.terminal.size();
        out.terminal.push_back(joined.pins[p].terminal);
        out.tree.pin_node.push_back(local[full.pin_node[p]]);
        out.pin_weight.push_back(pin_weight[p]);
        out.boundary_cap_ff.push_back(0.0);
        if (p == full.driver_pin) out.tree.driver_pin = local_pin[p];
    }
    for (auto [a, b] : joined.bond_pins) {
        if (joined.pins[a].net != side_net) std::swap(a, b);
        if (joined.pins[a].net != side_net) continue;
        const int av = full.pin_node[a], bv = full.pin_node[b];
        require(local_pin[a] >= 0 && local[bv] < 0, "passive projection: bond identity");
        if (full.nodes[av].parent == bv) {
            require(av == entry && out.tree.driver_pin < 0, "passive projection: incoming bond");
            out.tree.driver_pin = local_pin[a];
        } else {
            require(full.nodes[bv].parent == av, "passive projection: outgoing bond");
            const double cap = full.nodes[bv].c_ff + full.nodes[bv].c_down_ff;
            out.tree.nodes[local[av]].pin_c_ff += cap;
            out.boundary_cap_ff[local_pin[a]] += cap;
            out.pin_weight[local_pin[a]] += gradient.w[bv];
        }
    }
    require(out.tree.driver_pin >= 0 && out.tree.pin_node[out.tree.driver_pin] == 0,
            "passive projection: missing electrical entry pin");
    out.entry_terminal = out.terminal[out.tree.driver_pin];
    // rcGradient.q at a node excludes that node's incoming resistor.
    out.driver_price_ps_per_ff = driver_price_ps_per_ff + gradient.q_ps_per_ff[entry]
        + kPsPerOhmFf * full.nodes[entry].r_ohm * gradient.w[entry];
    updateRcTiming(out.tree);
    return out;
}

} // namespace f3dgr::timing
