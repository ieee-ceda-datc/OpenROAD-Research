#pragma once

// validation 模块只负责只读的节点/边规范化、树连通性以及 HBT
// physical topology 合法性检查。它不修改 route、resource demand 或
// HBT occupancy；候选 selector 和 commit 仍由原 aggregate owner 负责。
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

// 定义先于兼容 aggregate 展开，保证 model.hpp 中后续函数可以直接使用
// NodeKey、selector 和校验函数；外部 include 最后再加载 aggregate。
namespace f3dgr {
namespace escape_lift {


// 这里仅保存无副作用的拓扑校验工具。它们只读取候选节点和边，不能
// 修改路由、资源需求或 HBT 占用；这样 selector 和 commit 仍由原模块负责。
using NodeKey = std::uint64_t;

namespace detail {

class Dsu {
  public:
    explicit Dsu(std::size_t size) : parent_(size), rank_(size, 0) {
        std::iota(parent_.begin(), parent_.end(), 0);
    }

    int find(int value) {
        if (parent_[value] != value) parent_[value] = find(parent_[value]);
        return parent_[value];
    }

    bool unite(int lhs, int rhs) {
        lhs = find(lhs);
        rhs = find(rhs);
        if (lhs == rhs) return false;
        if (rank_[lhs] < rank_[rhs]) std::swap(lhs, rhs);
        parent_[rhs] = lhs;
        if (rank_[lhs] == rank_[rhs]) ++rank_[lhs];
        return true;
    }

  private:
    std::vector<int> parent_;
    std::vector<unsigned char> rank_;
};

inline std::vector<NodeKey> canonicalNodes(
    std::vector<NodeKey> nodes,
    const std::vector<std::pair<NodeKey, NodeKey>>& edges) {
    nodes.reserve(nodes.size() + edges.size() * 2);
    for (const auto& edge : edges) {
        nodes.push_back(edge.first);
        nodes.push_back(edge.second);
    }
    std::sort(nodes.begin(), nodes.end());
    nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
    return nodes;
}

inline std::vector<std::pair<NodeKey, NodeKey>> canonicalEdges(
    std::vector<std::pair<NodeKey, NodeKey>> edges) {
    std::vector<std::pair<NodeKey, NodeKey>> canonical;
    canonical.reserve(edges.size());
    for (auto edge : edges) {
        if (edge.first == edge.second) continue;
        if (edge.second < edge.first) std::swap(edge.first, edge.second);
        canonical.push_back(edge);
    }
    std::sort(canonical.begin(), canonical.end());
    canonical.erase(std::unique(canonical.begin(), canonical.end()),
                    canonical.end());
    return canonical;
}

inline bool validateTree(
    const std::vector<NodeKey>& required_nodes,
    const std::vector<std::pair<NodeKey, NodeKey>>& edges) {
    const auto canonical_edges = canonicalEdges(edges);
    const std::vector<NodeKey> nodes = canonicalNodes(required_nodes,
                                                      canonical_edges);
    if (nodes.empty() || canonical_edges.size() + 1 != nodes.size())
        return false;
    std::map<NodeKey, int> id;
    for (int index = 0; index < static_cast<int>(nodes.size()); ++index)
        id.emplace(nodes[index], index);
    Dsu dsu(nodes.size());
    for (const auto& edge : canonical_edges) {
        if (!dsu.unite(id.at(edge.first), id.at(edge.second))) return false;
    }
    const int root = dsu.find(0);
    for (int index = 1; index < static_cast<int>(nodes.size()); ++index)
        if (dsu.find(index) != root) return false;
    return true;
}

inline bool validateTerminalEndedHbtChain(
    const std::vector<NodeKey>& terminal_nodes,
    const std::vector<std::pair<NodeKey, NodeKey>>& planar_edges,
    const std::vector<std::pair<NodeKey, NodeKey>>& hbt_edges) {
    const auto planar = canonicalEdges(planar_edges);
    const auto hbts = canonicalEdges(hbt_edges);
    if (terminal_nodes.empty() || hbts.empty() || (hbts.size() & 1) != 0)
        return false;

    // 多个 Metal Sharing excursion 可以汇合到同一个 planar component。此时
    // component graph 仍须是树，但不一定是旧实现的单 pair 1--2--1 链。
    // required-first selector 会保留所有 HBT 并去掉 planar cycle，因此对
    // 多 pair 情况，连通树检查就是完整的拓扑 contract。
    if (hbts.size() > 2) {
        std::vector<std::pair<NodeKey, NodeKey>> complete = planar;
        complete.insert(complete.end(), hbts.begin(), hbts.end());
        return validateTree(terminal_nodes, complete);
    }

    std::vector<NodeKey> nodes = canonicalNodes(terminal_nodes, planar);
    nodes = canonicalNodes(std::move(nodes), hbts);
    if (nodes.empty()) return false;
    std::map<NodeKey, int> id;
    for (int index = 0; index < static_cast<int>(nodes.size()); ++index)
        id.emplace(nodes[index], index);

    // 这里只收缩普通 planar connectivity；两个 HBT 必须把三个 component
    // 连接成 1--2--1 链，且链两端必须落在 terminal component 上。
    Dsu planar_dsu(nodes.size());
    for (const auto& edge : planar) {
        if (!planar_dsu.unite(id.at(edge.first), id.at(edge.second)))
            return false;
    }
    std::set<int> components;
    for (int index = 0; index < static_cast<int>(nodes.size()); ++index)
        components.insert(planar_dsu.find(index));
    if (components.size() != 3) return false;

    std::map<int, int> hbt_degree;
    for (const auto& edge : hbts) {
        const int first = planar_dsu.find(id.at(edge.first));
        const int second = planar_dsu.find(id.at(edge.second));
        if (first == second) return false;
        ++hbt_degree[first];
        ++hbt_degree[second];
    }
    std::set<int> chain_ends;
    int chain_middles = 0;
    for (int component : components) {
        const int degree = hbt_degree[component];
        if (degree == 1)
            chain_ends.insert(component);
        else if (degree == 2)
            ++chain_middles;
        else
            return false;
    }
    if (chain_ends.size() != 2 || chain_middles != 1) return false;

    std::set<int> terminal_components;
    for (NodeKey terminal : terminal_nodes) {
        const auto found = id.find(terminal);
        if (found == id.end()) return false;
        terminal_components.insert(planar_dsu.find(found->second));
    }
    return terminal_components == chain_ends;
}

}  // namespace detail



struct Plan {
    bool feasible = false;
    bool swap_active_endpoints = false;
    bool attach_old_u = false;
    bool attach_old_v = false;
    std::size_t contracted_nodes = 0;
    std::size_t contracted_edges = 0;
};

struct RequiredTreeSelection {
    bool feasible = false;
    std::vector<std::size_t> selected_optional_edges;
    std::size_t contracted_nodes = 0;
    std::size_t contracted_edges = 0;
    const char* failure = "none";
    int failure_detail_a = 0;
    int failure_detail_b = 0;
};

// Canonicalize a geometric Abstract skeleton after polyline expansion.  The
// required edges are the newly committed HBT chain (HBTs plus attach/detour
// segments); optional edges are the retained pre-lift skeleton.  Kruskal over
// this two-level priority preserves every new HBT-chain segment and removes
// only old edges that became redundant when two abstract polylines met at the
// same die/XY coordinate.
inline RequiredTreeSelection selectTreeKeepingRequiredEdges(
    const std::vector<NodeKey>& required_nodes,
    const std::vector<std::pair<NodeKey, NodeKey>>& required_edges,
    const std::vector<std::pair<NodeKey, NodeKey>>& optional_edges) {
    RequiredTreeSelection result;
    const auto required = detail::canonicalEdges(required_edges);
    std::vector<NodeKey> nodes = detail::canonicalNodes(required_nodes,
                                                        required);
    nodes = detail::canonicalNodes(std::move(nodes), optional_edges);
    if (nodes.empty()) return result;

    std::map<NodeKey, int> id;
    for (int index = 0; index < static_cast<int>(nodes.size()); ++index)
        id.emplace(nodes[index], index);
    detail::Dsu dsu(nodes.size());
    for (const auto& edge : required) {
        if (!dsu.unite(id.at(edge.first), id.at(edge.second)))
            return result;
    }

    std::set<std::pair<NodeKey, NodeKey>> seen(required.begin(),
                                               required.end());
    for (std::size_t index = 0; index < optional_edges.size(); ++index) {
        auto edge = optional_edges[index];
        if (edge.first == edge.second) continue;
        if (edge.second < edge.first) std::swap(edge.first, edge.second);
        if (!seen.insert(edge).second) continue;
        if (dsu.unite(id.at(edge.first), id.at(edge.second)))
            result.selected_optional_edges.push_back(index);
    }

    const int root = dsu.find(0);
    for (int index = 1; index < static_cast<int>(nodes.size()); ++index)
        if (dsu.find(index) != root) return result;
    result.contracted_nodes = nodes.size();
    result.contracted_edges =
        required.size() + result.selected_optional_edges.size();
    result.feasible = result.contracted_edges + 1 == result.contracted_nodes;
    if (!result.feasible) result.selected_optional_edges.clear();
    return result;
}

// Select a physical tree that both preserves the two mandatory HBTs and keeps
// them on the terminal-to-terminal backbone.  A plain required-first Kruskal
// tree can choose the wrong edge from a physical-overlap cycle and leave one
// HBT chain end without a terminal.  Every rejected optional edge defines one
// fundamental cycle; examine all one-edge basis exchanges on those cycles and
// accept only a tree whose planar components satisfy the 1--2--1 Metal Sharing
// contract.  Layer assignment normally creates only isolated overlap cycles,
// so this is complete for the observed single-overlap failure while remaining
// deterministic and linear in the candidate exchanges.
inline RequiredTreeSelection selectTerminalEndedHbtTree(
    const std::vector<NodeKey>& required_nodes,
    const std::vector<NodeKey>& terminal_nodes,
    const std::vector<std::pair<NodeKey, NodeKey>>& hbt_edges,
    const std::vector<std::pair<NodeKey, NodeKey>>& optional_edges) {
    RequiredTreeSelection selected = selectTreeKeepingRequiredEdges(
        required_nodes, hbt_edges, optional_edges);
    if (!selected.feasible) {
        selected.failure = "required_first_tree";
        return selected;
    }

    auto planar_edges_for = [&](const std::vector<std::size_t>& indices) {
        std::vector<std::pair<NodeKey, NodeKey>> planar;
        planar.reserve(indices.size());
        for (std::size_t index : indices) {
            if (index < optional_edges.size())
                planar.push_back(optional_edges[index]);
        }
        return planar;
    };
    if (detail::validateTerminalEndedHbtChain(
            terminal_nodes,
            planar_edges_for(selected.selected_optional_edges), hbt_edges))
        return selected;

    const auto required = detail::canonicalEdges(hbt_edges);
    const std::vector<NodeKey> nodes = detail::canonicalNodes(
        detail::canonicalNodes(required_nodes, required), optional_edges);
    std::map<NodeKey, int> id;
    for (int index = 0; index < static_cast<int>(nodes.size()); ++index)
        id.emplace(nodes[index], index);

    std::set<std::size_t> selected_indices(
        selected.selected_optional_edges.begin(),
        selected.selected_optional_edges.end());
    std::set<std::pair<NodeKey, NodeKey>> tree_edges(required.begin(),
                                                     required.end());
    struct AdjacentEdge {
        int node = -1;
        std::size_t optional_index = 0;
        bool optional = false;
    };
    std::vector<std::vector<AdjacentEdge>> adjacency(nodes.size());
    auto append_adjacency = [&](NodeKey first, NodeKey second,
                                std::size_t optional_index,
                                bool optional) {
        if (second < first) std::swap(first, second);
        if (!tree_edges.insert({first, second}).second) return;
        const int a = id.at(first);
        const int b = id.at(second);
        adjacency[a].push_back({b, optional_index, optional});
        adjacency[b].push_back({a, optional_index, optional});
    };
    tree_edges.clear();
    for (const auto& edge : required)
        append_adjacency(edge.first, edge.second, 0, false);
    for (std::size_t index : selected.selected_optional_edges) {
        if (index >= optional_edges.size()) return {};
        append_adjacency(optional_edges[index].first,
                         optional_edges[index].second, index, true);
    }

    for (std::size_t added = 0; added < optional_edges.size(); ++added) {
        if (selected_indices.count(added)) continue;
        auto edge = optional_edges[added];
        if (edge.first == edge.second) continue;
        if (edge.second < edge.first) std::swap(edge.first, edge.second);
        if (tree_edges.count(edge)) continue;
        const auto first = id.find(edge.first);
        const auto second = id.find(edge.second);
        if (first == id.end() || second == id.end()) continue;

        std::vector<int> parent(nodes.size(), -1);
        std::vector<std::size_t> parent_optional_index(nodes.size(), 0);
        std::vector<unsigned char> parent_edge_optional(nodes.size(), 0);
        std::vector<int> queue;
        queue.reserve(nodes.size());
        queue.push_back(first->second);
        parent[first->second] = first->second;
        for (std::size_t head = 0;
             head < queue.size() && parent[second->second] < 0; ++head) {
            const int current = queue[head];
            for (const auto& next : adjacency[current]) {
                if (parent[next.node] >= 0) continue;
                parent[next.node] = current;
                parent_optional_index[next.node] = next.optional_index;
                parent_edge_optional[next.node] = next.optional ? 1 : 0;
                queue.push_back(next.node);
            }
        }
        if (parent[second->second] < 0) continue;

        for (int cursor = second->second; cursor != first->second;
             cursor = parent[cursor]) {
            if (!parent_edge_optional[cursor]) continue;
            const std::size_t removed = parent_optional_index[cursor];
            std::vector<std::size_t> candidate =
                selected.selected_optional_edges;
            const auto found = std::find(candidate.begin(), candidate.end(),
                                         removed);
            if (found == candidate.end()) continue;
            *found = added;
            std::sort(candidate.begin(), candidate.end());
            const auto planar = planar_edges_for(candidate);
            std::vector<std::pair<NodeKey, NodeKey>> complete = required;
            complete.insert(complete.end(), planar.begin(), planar.end());
            if (!detail::validateTree(required_nodes, complete) ||
                !detail::validateTerminalEndedHbtChain(
                    terminal_nodes, planar, hbt_edges))
                continue;
            selected.selected_optional_edges = std::move(candidate);
            return selected;
        }
    }

    // Multiple physical overlaps can require more than one fundamental-cycle
    // exchange.  Reconstruct the exact 1--2--1 forest directly: the borrowed
    // component keeps a path between the two non-terminal HBT endpoints, while
    // the home component is split between the two terminal-side endpoints.
    // This is deterministic and complete for the two-HBT/two-die contract; it
    // does not enumerate a sequence of spanning-tree basis exchanges.
    struct OptionalRecord {
        int first = -1;
        int second = -1;
        std::size_t original_index = 0;
    };
    std::vector<OptionalRecord> optional;
    std::set<std::pair<NodeKey, NodeKey>> optional_seen;
    optional.reserve(optional_edges.size());
    for (std::size_t index = 0; index < optional_edges.size(); ++index) {
        auto edge = optional_edges[index];
        if (edge.first == edge.second) continue;
        if (edge.second < edge.first) std::swap(edge.first, edge.second);
        if (!optional_seen.insert(edge).second) continue;
        const auto first = id.find(edge.first);
        const auto second = id.find(edge.second);
        if (first == id.end() || second == id.end()) continue;
        optional.push_back({first->second, second->second, index});
    }
    if (required.size() != 2 || optional.empty()) {
        selected.feasible = false;
        selected.selected_optional_edges.clear();
        selected.failure = "two_hbt_optional_domain";
        selected.failure_detail_a = static_cast<int>(required.size());
        selected.failure_detail_b = static_cast<int>(optional.size());
        return selected;
    }

    detail::Dsu optional_components(nodes.size());
    for (const auto& edge : optional)
        optional_components.unite(edge.first, edge.second);
    std::vector<int> terminal_count(nodes.size(), 0);
    std::set<int> terminal_ids;
    for (NodeKey terminal : terminal_nodes) {
        const auto found = id.find(terminal);
        if (found == id.end()) continue;
        terminal_ids.insert(found->second);
        terminal_count[optional_components.find(found->second)]++;
    }

    std::array<int, 2> home_root{{-1, -1}};
    std::array<int, 2> borrowed_root{{-1, -1}};
    for (int hbt = 0; hbt < 2; ++hbt) {
        const int first = id.at(required[hbt].first);
        const int second = id.at(required[hbt].second);
        const int first_terminals =
            terminal_count[optional_components.find(first)];
        const int second_terminals =
            terminal_count[optional_components.find(second)];
        if ((first_terminals > 0) == (second_terminals > 0)) {
            selected.feasible = false;
            selected.selected_optional_edges.clear();
            selected.failure = "hbt_endpoint_terminal_classification";
            selected.failure_detail_a = first_terminals;
            selected.failure_detail_b = second_terminals;
            return selected;
        }
        home_root[hbt] = first_terminals > 0 ? first : second;
        borrowed_root[hbt] = first_terminals > 0 ? second : first;
    }
    const int borrowed_component =
        optional_components.find(borrowed_root[0]);
    if (borrowed_component != optional_components.find(borrowed_root[1]) ||
        terminal_count[borrowed_component] != 0) {
        selected.feasible = false;
        selected.selected_optional_edges.clear();
        selected.failure = "borrowed_component";
        selected.failure_detail_a =
            borrowed_component == optional_components.find(borrowed_root[1]);
        selected.failure_detail_b = terminal_count[borrowed_component];
        return selected;
    }

    std::vector<std::vector<std::pair<int, int>>> optional_adjacency(
        nodes.size());
    for (int edge_id = 0; edge_id < static_cast<int>(optional.size());
         ++edge_id) {
        optional_adjacency[optional[edge_id].first].push_back(
            {optional[edge_id].second, edge_id});
        optional_adjacency[optional[edge_id].second].push_back(
            {optional[edge_id].first, edge_id});
    }
    std::set<int> chosen_optional_records;
    auto select_path = [&](int source, int target) {
        std::vector<int> parent(nodes.size(), -1);
        std::vector<int> parent_edge(nodes.size(), -1);
        std::vector<int> pending{source};
        parent[source] = source;
        for (std::size_t head = 0;
             head < pending.size() && parent[target] < 0; ++head) {
            const int current = pending[head];
            for (const auto& [next, edge_id] :
                 optional_adjacency[current]) {
                if (parent[next] >= 0) continue;
                parent[next] = current;
                parent_edge[next] = edge_id;
                pending.push_back(next);
            }
        }
        if (parent[target] < 0) return false;
        for (int node = target; node != source; node = parent[node]) {
            if (parent_edge[node] < 0) return false;
            chosen_optional_records.insert(parent_edge[node]);
        }
        return true;
    };
    if (!select_path(borrowed_root[0], borrowed_root[1])) {
        selected.feasible = false;
        selected.selected_optional_edges.clear();
        selected.failure = "borrowed_path";
        return selected;
    }

    auto component_spanning_tree = [&](int component,
                                       std::vector<int>& tree_edges) {
        tree_edges.clear();
        detail::Dsu forest(nodes.size());
        for (int edge_id = 0; edge_id < static_cast<int>(optional.size());
             ++edge_id) {
            const auto& edge = optional[edge_id];
            if (optional_components.find(edge.first) != component) continue;
            if (forest.unite(edge.first, edge.second))
                tree_edges.push_back(edge_id);
        }
        int component_root = -1;
        for (int node = 0; node < static_cast<int>(nodes.size()); ++node) {
            if (optional_components.find(node) != component) continue;
            if (component_root < 0)
                component_root = forest.find(node);
            else if (forest.find(node) != component_root)
                return false;
        }
        return component_root >= 0;
    };

    const int first_home_component =
        optional_components.find(home_root[0]);
    const int second_home_component =
        optional_components.find(home_root[1]);
    if (first_home_component != second_home_component) {
        if (terminal_count[first_home_component] <= 0 ||
            terminal_count[second_home_component] <= 0) {
            selected.feasible = false;
            selected.selected_optional_edges.clear();
            selected.failure = "separate_home_terminal_coverage";
            return selected;
        }
        for (int component : {first_home_component, second_home_component}) {
            std::vector<int> tree_edges;
            if (!component_spanning_tree(component, tree_edges)) {
                selected.feasible = false;
                selected.selected_optional_edges.clear();
                selected.failure = "separate_home_spanning_tree";
                return selected;
            }
            chosen_optional_records.insert(tree_edges.begin(),
                                             tree_edges.end());
        }
    } else {
        // A legal home-side split exists exactly when the two HBT roots can
        // reach two distinct terminals through vertex-disjoint paths.  Solve
        // that condition as a unit-capacity node-split max-flow.  This avoids
        // depending on an arbitrary spanning tree: a valid split may require
        // several simultaneous basis exchanges.
        struct FlowEdge {
            int to = -1;
            int reverse = -1;
            int residual_capacity = 0;
            int original_capacity = 0;
            int optional_record = -1;
        };
        const int physical_nodes = static_cast<int>(nodes.size());
        const int source = physical_nodes * 2;
        const int sink = source + 1;
        std::vector<std::vector<FlowEdge>> flow_graph(sink + 1);
        auto add_flow_edge = [&](int from, int to, int capacity,
                                 int optional_record) {
            const int forward_reverse =
                static_cast<int>(flow_graph[to].size());
            const int backward_reverse =
                static_cast<int>(flow_graph[from].size());
            flow_graph[from].push_back(
                {to, forward_reverse, capacity, capacity,
                 optional_record});
            flow_graph[to].push_back(
                {from, backward_reverse, 0, 0, -1});
        };
        for (int node = 0; node < physical_nodes; ++node)
            if (optional_components.find(node) == first_home_component)
                add_flow_edge(2 * node, 2 * node + 1, 1, -1);
        for (int edge_id = 0; edge_id < static_cast<int>(optional.size());
             ++edge_id) {
            const auto& edge = optional[edge_id];
            if (optional_components.find(edge.first) !=
                first_home_component)
                continue;
            add_flow_edge(2 * edge.first + 1, 2 * edge.second, 1,
                          edge_id);
            add_flow_edge(2 * edge.second + 1, 2 * edge.first, 1,
                          edge_id);
        }
        add_flow_edge(source, 2 * home_root[0], 1, -1);
        add_flow_edge(source, 2 * home_root[1], 1, -1);
        for (int terminal : terminal_ids)
            if (optional_components.find(terminal) ==
                first_home_component)
                add_flow_edge(2 * terminal + 1, sink, 1, -1);

        int flow = 0;
        while (flow < 2) {
            std::vector<int> parent_node(flow_graph.size(), -1);
            std::vector<int> parent_edge(flow_graph.size(), -1);
            std::vector<int> wave{source};
            parent_node[source] = source;
            for (std::size_t head = 0;
                 head < wave.size() && parent_node[sink] < 0; ++head) {
                const int current = wave[head];
                for (int edge_id = 0;
                     edge_id < static_cast<int>(
                                   flow_graph[current].size());
                     ++edge_id) {
                    const FlowEdge& edge = flow_graph[current][edge_id];
                    if (edge.residual_capacity <= 0 ||
                        parent_node[edge.to] >= 0)
                        continue;
                    parent_node[edge.to] = current;
                    parent_edge[edge.to] = edge_id;
                    wave.push_back(edge.to);
                }
            }
            if (parent_node[sink] < 0) break;
            for (int node = sink; node != source;
                 node = parent_node[node]) {
                FlowEdge& edge =
                    flow_graph[parent_node[node]][parent_edge[node]];
                edge.residual_capacity--;
                flow_graph[node][edge.reverse].residual_capacity++;
            }
            flow++;
        }
        if (flow != 2) {
            selected.feasible = false;
            selected.selected_optional_edges.clear();
            selected.failure = "home_disjoint_terminal_paths";
            selected.failure_detail_a = flow;
            selected.failure_detail_b =
                terminal_count[first_home_component];
            return selected;
        }

        std::array<std::set<int>, 2> anchor_edges;
        std::vector<int> owner(nodes.size(), -1);
        for (int root_id = 0; root_id < 2; ++root_id) {
            const int start = 2 * home_root[root_id];
            std::vector<int> parent_node(flow_graph.size(), -1);
            std::vector<int> parent_edge(flow_graph.size(), -1);
            std::vector<int> wave{start};
            parent_node[start] = start;
            for (std::size_t head = 0;
                 head < wave.size() && parent_node[sink] < 0; ++head) {
                const int current = wave[head];
                for (int edge_id = 0;
                     edge_id < static_cast<int>(
                                   flow_graph[current].size());
                     ++edge_id) {
                    const FlowEdge& edge = flow_graph[current][edge_id];
                    if (edge.original_capacity <= 0 ||
                        edge.residual_capacity >= edge.original_capacity ||
                        edge.to == source || parent_node[edge.to] >= 0)
                        continue;
                    parent_node[edge.to] = current;
                    parent_edge[edge.to] = edge_id;
                    wave.push_back(edge.to);
                }
            }
            if (parent_node[sink] < 0) {
                selected.feasible = false;
                selected.selected_optional_edges.clear();
                selected.failure = "home_flow_decomposition";
                selected.failure_detail_a = root_id;
                return selected;
            }
            for (int vertex = sink; vertex != start;
                 vertex = parent_node[vertex]) {
                const int from = parent_node[vertex];
                const FlowEdge& edge =
                    flow_graph[from][parent_edge[vertex]];
                if (edge.optional_record >= 0)
                    anchor_edges[root_id].insert(edge.optional_record);
                if (from < physical_nodes * 2) {
                    const int node = from / 2;
                    if (owner[node] >= 0 && owner[node] != root_id) {
                        selected.feasible = false;
                        selected.selected_optional_edges.clear();
                        selected.failure = "home_flow_owner_overlap";
                        selected.failure_detail_a = node;
                        return selected;
                    }
                    owner[node] = root_id;
                }
                if (vertex < physical_nodes * 2) {
                    const int node = vertex / 2;
                    if (owner[node] >= 0 && owner[node] != root_id) {
                        selected.feasible = false;
                        selected.selected_optional_edges.clear();
                        selected.failure = "home_flow_owner_overlap";
                        selected.failure_detail_a = node;
                        return selected;
                    }
                    owner[node] = root_id;
                }
            }
            chosen_optional_records.insert(anchor_edges[root_id].begin(),
                                             anchor_edges[root_id].end());
        }

        // Grow the two disjoint rooted paths into a forest.  Each newly
        // claimed vertex contributes exactly one parent edge, so the result
        // remains acyclic while every remaining terminal becomes connected.
        std::vector<int> wave;
        for (int node = 0; node < physical_nodes; ++node)
            if (owner[node] >= 0) wave.push_back(node);
        for (std::size_t head = 0; head < wave.size(); ++head) {
            const int current = wave[head];
            for (const auto& [next, edge_id] :
                 optional_adjacency[current]) {
                if (optional_components.find(next) !=
                        first_home_component ||
                    owner[next] >= 0)
                    continue;
                owner[next] = owner[current];
                chosen_optional_records.insert(edge_id);
                wave.push_back(next);
            }
        }
        std::array<int, 2> owned_terminals{{0, 0}};
        for (int terminal : terminal_ids) {
            if (optional_components.find(terminal) !=
                first_home_component)
                continue;
            if (owner[terminal] < 0 || owner[terminal] > 1) {
                selected.feasible = false;
                selected.selected_optional_edges.clear();
                selected.failure = "home_terminal_unowned";
                selected.failure_detail_a = terminal;
                return selected;
            }
            owned_terminals[owner[terminal]]++;
        }
        if (owned_terminals[0] == 0 || owned_terminals[1] == 0) {
            selected.feasible = false;
            selected.selected_optional_edges.clear();
            selected.failure = "home_terminal_partition";
            selected.failure_detail_a = owned_terminals[0];
            selected.failure_detail_b = owned_terminals[1];
            return selected;
        }
    }

    // Remove optional forest leaves with no terminal/HBT obligation.  This
    // keeps the published route equal to the physical resource union rather
    // than retaining dead branches from the temporary component tree.
    std::vector<std::vector<std::pair<int, int>>> chosen_adjacency(
        nodes.size());
    std::vector<int> degree(nodes.size(), 0);
    std::vector<unsigned char> active(optional.size(), 0);
    for (int edge_id : chosen_optional_records) {
        active[edge_id] = 1;
        const auto& edge = optional[edge_id];
        chosen_adjacency[edge.first].push_back({edge.second, edge_id});
        chosen_adjacency[edge.second].push_back({edge.first, edge_id});
        degree[edge.first]++;
        degree[edge.second]++;
    }
    std::set<int> preserve = terminal_ids;
    preserve.insert(home_root.begin(), home_root.end());
    preserve.insert(borrowed_root.begin(), borrowed_root.end());
    std::vector<int> leaves;
    for (int node = 0; node < static_cast<int>(nodes.size()); ++node)
        if (!preserve.count(node) && degree[node] <= 1)
            leaves.push_back(node);
    for (std::size_t head = 0; head < leaves.size(); ++head) {
        const int node = leaves[head];
        if (preserve.count(node) || degree[node] > 1) continue;
        for (const auto& [next, edge_id] : chosen_adjacency[node]) {
            if (!active[edge_id]) continue;
            active[edge_id] = 0;
            degree[node]--;
            degree[next]--;
            if (!preserve.count(next) && degree[next] <= 1)
                leaves.push_back(next);
        }
    }

    std::vector<std::size_t> reconstructed;
    for (int edge_id : chosen_optional_records)
        if (active[edge_id])
            reconstructed.push_back(optional[edge_id].original_index);
    std::sort(reconstructed.begin(), reconstructed.end());
    const auto planar = planar_edges_for(reconstructed);
    std::vector<std::pair<NodeKey, NodeKey>> complete = required;
    complete.insert(complete.end(), planar.begin(), planar.end());
    if (detail::validateTree(required_nodes, complete) &&
        detail::validateTerminalEndedHbtChain(
            terminal_nodes, planar, hbt_edges)) {
        selected.feasible = true;
        selected.selected_optional_edges = std::move(reconstructed);
        selected.contracted_nodes =
            detail::canonicalNodes(required_nodes, complete).size();
        selected.contracted_edges = complete.size();
        selected.failure = "none";
        return selected;
    }

    selected.feasible = false;
    selected.selected_optional_edges.clear();
    selected.failure = "final_tree_validation";
    selected.failure_detail_a =
        detail::validateTree(required_nodes, complete) ? 1 : 0;
    selected.failure_detail_b = detail::validateTerminalEndedHbtChain(
        terminal_nodes, planar, hbt_edges) ? 1 : 0;
    return selected;
}

// Choose how a removed planar tree edge is replaced by
//
//   old_u -- active endpoint -- HBT -- detour -- HBT -- active endpoint -- old_v.
//
// An active HBT endpoint may already be a junction in the corresponding
// component.  In that case adding another attach edge would create a cycle, so
// the attach is omitted.  Both endpoint orientations are checked, and a plan is
// returned only when the complete contracted physical graph is exactly a tree.
inline Plan choosePlan(
    const std::vector<NodeKey>& required_nodes,
    const std::vector<NodeKey>& terminal_nodes,
    const std::vector<std::pair<NodeKey, NodeKey>>& base_edges_after_removal,
    NodeKey old_u,
    NodeKey old_v,
    NodeKey active_a,
    NodeKey active_b,
    NodeKey detour_a,
    NodeKey detour_b,
    bool prefer_swapped) {
    std::vector<std::pair<NodeKey, NodeKey>> base =
        detail::canonicalEdges(base_edges_after_removal);
    std::vector<NodeKey> nodes = required_nodes;
    nodes.insert(nodes.end(),
                 {old_u, old_v, active_a, active_b, detour_a, detour_b});
    nodes = detail::canonicalNodes(std::move(nodes), base);
    if (nodes.empty()) return {};

    std::map<NodeKey, int> id;
    for (int index = 0; index < static_cast<int>(nodes.size()); ++index)
        id.emplace(nodes[index], index);
    detail::Dsu base_dsu(nodes.size());
    for (const auto& edge : base) {
        if (!base_dsu.unite(id.at(edge.first), id.at(edge.second)))
            return {};  // the input was already cyclic
    }

    auto try_orientation = [&](bool swapped) {
        Plan plan;
        plan.swap_active_endpoints = swapped;
        const NodeKey first = swapped ? active_b : active_a;
        const NodeKey second = swapped ? active_a : active_b;
        plan.attach_old_u =
            base_dsu.find(id.at(old_u)) != base_dsu.find(id.at(first));
        plan.attach_old_v =
            base_dsu.find(id.at(second)) != base_dsu.find(id.at(old_v));

        std::vector<std::pair<NodeKey, NodeKey>> final_edges = base;
        if (plan.attach_old_u) final_edges.push_back({old_u, first});
        if (plan.attach_old_v) final_edges.push_back({second, old_v});
        // The HBT candidates retain their physical a<->detour_a and
        // b<->detour_b ownership even when the active orientation is swapped.
        final_edges.push_back({active_a, detour_a});
        final_edges.push_back({detour_a, detour_b});
        final_edges.push_back({detour_b, active_b});
        plan.contracted_nodes =
            detail::canonicalNodes(nodes, final_edges).size();
        plan.contracted_edges = final_edges.size();
        const std::vector<std::pair<NodeKey, NodeKey>> hbt_edges = {
            {active_a, detour_a}, {active_b, detour_b}};
        std::vector<std::pair<NodeKey, NodeKey>> planar_edges = base;
        if (plan.attach_old_u)
            planar_edges.push_back({old_u, first});
        if (plan.attach_old_v)
            planar_edges.push_back({second, old_v});
        planar_edges.push_back({detour_a, detour_b});
        plan.feasible = detail::validateTree(nodes, final_edges) &&
                        detail::validateTerminalEndedHbtChain(
                            terminal_nodes, planar_edges, hbt_edges);
        return plan;
    };

    Plan preferred = try_orientation(prefer_swapped);
    if (preferred.feasible) return preferred;
    Plan alternate = try_orientation(!prefer_swapped);
    if (alternate.feasible) return alternate;
    return {};
}


}  // namespace escape_lift
}  // namespace f3dgr

#ifndef F3DGR_VALIDATION_INTERNAL_INCLUDE
#include "model.hpp"
#endif
