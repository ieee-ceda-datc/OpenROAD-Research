#pragma once

#include <cmath>
#include <cstddef>
#include <functional>
#include <queue>
#include <utility>
#include <vector>

namespace f3dgr::rsmt {

// Optional focused-test trace. Nodes run from the selected terminal back to
// the first previously retained tree node; edges have the same ordering.
struct FrontierStep {
    int terminal = -1;
    double distance = 0.0;
    std::vector<int> nodes;
    std::vector<int> edges;
};

struct FrontierTree {
    bool valid = false;
    std::vector<char> selected_edges;
    std::size_t queue_pops = 0;
    std::size_t relaxations = 0;
    std::size_t zero_sources = 0;
};

// Graph edges expose {to, edge_id, cost}. The caller owns the fixed, undirected
// candidate graph and its resource prices. Every added path becomes a set of
// zero-distance sources. Decrease propagation updates both distance and its
// predecessor witness, so no second source-to-terminal search is necessary.
// Each call owns all state; terminal order and (distance,node) heap order make
// independent calls deterministic regardless of worker assignment.
template <class Graph>
FrontierTree growNearestTerminalTree(const Graph& graph,
                                    const std::vector<int>& terminals,
                                    int root, int edge_count,
                                    std::vector<FrontierStep>* trace = nullptr) {
    FrontierTree result;
    const int count = static_cast<int>(graph.size());
    if (count <= 0 || edge_count < 0 || root < 0 || root >= count ||
        terminals.empty()) return result;
    std::vector<char> is_terminal(count, 0), in_tree(count, 0);
    for (int terminal : terminals) {
        if (terminal < 0 || terminal >= count || is_terminal[terminal]) return result;
        is_terminal[terminal] = 1;
    }
    if (!is_terminal[root]) return result;

    constexpr double infinity = 1.0e100;
    constexpr double epsilon = 1.0e-9; // Existing CA relaxation convention.
    using QueueItem = std::pair<double, int>;
    std::priority_queue<QueueItem, std::vector<QueueItem>, std::greater<QueueItem>> queue;
    std::vector<double> distance(count, infinity);
    std::vector<int> parent(count, -1), parent_edge(count, -1);
    std::vector<char> selected(edge_count, 0);
    distance[root] = 0.0;
    in_tree[root] = 1;
    queue.push({0.0, root});
    result.zero_sources = 1;
    int connected = 1;
    while (connected < static_cast<int>(terminals.size())) {
        double nearest = infinity;
        while (!queue.empty()) {
            const auto [current, node] = queue.top();
            if (nearest < infinity * 0.5 && current > nearest) break;
            queue.pop();
            ++result.queue_pops;
            if (current != distance[node]) continue;
            if (is_terminal[node] && !in_tree[node]) {
                nearest = current;
                continue;
            }
            for (const auto& edge : graph[node]) {
                if (edge.to < 0 || edge.to >= count || edge.edge_id < 0 ||
                    edge.edge_id >= edge_count || !std::isfinite(edge.cost) ||
                    edge.cost < 0.0) return result;
                const double next = current + edge.cost;
                if (next + epsilon >= distance[edge.to]) continue;
                distance[edge.to] = next;
                parent[edge.to] = node;
                parent_edge[edge.to] = edge.edge_id;
                queue.push({next, edge.to});
                ++result.relaxations;
            }
        }
        // Preserve the old terminal-order tie rule. A terminal previously
        // settled at equal distance can already be absent from the queue.
        int terminal = -1;
        double best = infinity;
        for (int candidate : terminals) {
            if (!in_tree[candidate] && distance[candidate] < best) {
                terminal = candidate;
                best = distance[candidate];
            }
        }
        if (terminal < 0 || best >= infinity * 0.5) return result;

        std::vector<int> path;
        int node = terminal;
        while (!in_tree[node]) {
            if (path.size() >= graph.size() || parent[node] < 0 ||
                parent[node] >= count || parent_edge[node] < 0 ||
                parent_edge[node] >= edge_count) return result;
            path.push_back(node);
            node = parent[node];
        }
        if (trace != nullptr) {
            FrontierStep step;
            step.terminal = terminal;
            step.distance = best;
            step.nodes = path;
            step.nodes.push_back(node);
            for (int member : path) step.edges.push_back(parent_edge[member]);
            trace->push_back(std::move(step));
        }
        for (int member : path) {
            selected[parent_edge[member]] = 1;
            if (is_terminal[member]) ++connected;
            in_tree[member] = 1;
            distance[member] = 0.0;
            parent[member] = parent_edge[member] = -1;
            // Requeue even an existing zero label: a newly retained terminal
            // was deliberately not expanded before joining the tree.
            queue.push({0.0, member});
            ++result.zero_sources;
        }
    }
    result.selected_edges = std::move(selected);
    result.valid = true;
    return result;
}

} // namespace f3dgr::rsmt
