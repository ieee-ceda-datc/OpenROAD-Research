#pragma once

// Shallow-light planar topology (materials/timing_driven/V2_MATH_MODELS.md,
// step 3), after Khuller, Raghavachari and Young, "Balancing minimum spanning
// trees and shortest-path trees", Algorithmica 1995.
//
// Input: a tree over GCell positions (Steiner nodes allowed) whose edges are
// realized as monotone (L/Z) connections, i.e. edge length = Manhattan
// distance.  For alpha = 1 + eps the output tree satisfies, for every node v,
//
//   path_T'(root, v) <= (1 + eps) * |root - v|_1                (shallow)
//   length(T')       <= (1 + 2 / eps) * length(T)                (light)
//
// Walk the tree depth first keeping d(v), the shortest root distance found so
// far along tree edges and added shortcuts.  On entering v, if d(v) exceeds
// (1 + eps) |root - v|_1, add the direct root-v edge.  The result is the
// shortest-path tree of tree + shortcuts, with pin-less Steiner leaves pruned.
// The tour walks every tree edge twice and each shortcut is paid for by tour
// length that is never charged again, which gives the length bound.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

namespace f3dgr {
namespace shallow_light {

struct Result {
    bool ok = false;
    std::vector<std::pair<int, int>> edges;  // node index pairs
    std::vector<char> kept;                   // per node
    long long length_before = 0;
    long long length_after = 0;
    int shortcuts = 0;
    int rejected = 0;  // shortcuts vetoed by the allow callback (MYGR_SLT_CONG)
    double max_stretch_before = 0.0;
    double max_stretch_after = 0.0;
};

inline long long manhattan(const std::pair<int, int>& a,
                           const std::pair<int, int>& b) {
    return std::llabs(static_cast<long long>(a.first) - b.first) +
           std::llabs(static_cast<long long>(a.second) - b.second);
}

namespace detail {

// Root path length of every node over the given tree edges, or empty when
// the edges are not a spanning tree of the nodes.
inline std::vector<long long> rootPaths(
    const std::vector<std::pair<int, int>>& xy,
    const std::vector<std::pair<int, int>>& edges, int root) {
    const int n = static_cast<int>(xy.size());
    std::vector<std::vector<int>> adjacent(n);
    for (const auto& [a, b] : edges) {
        if (a < 0 || a >= n || b < 0 || b >= n || a == b) return {};
        adjacent[a].push_back(b);
        adjacent[b].push_back(a);
    }
    std::vector<long long> path(n, -1);
    std::vector<int> stack{root};
    path[root] = 0;
    std::size_t seen = 1;
    while (!stack.empty()) {
        const int u = stack.back();
        stack.pop_back();
        for (int v : adjacent[u]) {
            if (path[v] >= 0) continue;
            path[v] = path[u] + manhattan(xy[u], xy[v]);
            stack.push_back(v);
            ++seen;
        }
    }
    if (seen != static_cast<std::size_t>(n) ||
        edges.size() + 1 != static_cast<std::size_t>(n))
        return {};
    return path;
}

inline double maxStretch(const std::vector<std::pair<int, int>>& xy,
                         const std::vector<long long>& path,
                         const std::vector<char>& terminal,
                         const std::vector<char>& kept, int root) {
    double worst = 1.0;
    for (std::size_t v = 0; v < xy.size(); ++v) {
        if (!terminal[v] || !kept[v]) continue;
        const long long d = manhattan(xy[root], xy[v]);
        if (d > 0) worst = std::max(worst, double(path[v]) / double(d));
    }
    return worst;
}

}  // namespace detail

// xy: node positions (distinct); tree: spanning tree edges over the nodes;
// terminal: pins (never pruned); eps > 0.
inline Result shallowLightTree(const std::vector<std::pair<int, int>>& xy,
                               const std::vector<std::pair<int, int>>& tree,
                               int root, const std::vector<char>& terminal,
                               double eps,
                               const std::function<bool(int, int)>* allow = nullptr,
                               const std::vector<double>* node_eps = nullptr) {
    Result result;
    const int n = static_cast<int>(xy.size());
    if (n == 0 || root < 0 || root >= n ||
        terminal.size() != xy.size() || !(eps > 0.0) ||
        (node_eps != nullptr && node_eps->size() != xy.size()))
        return result;
    const std::vector<long long> before = detail::rootPaths(xy, tree, root);
    if (before.empty()) return result;
    for (const auto& [a, b] : tree) result.length_before += manhattan(xy[a], xy[b]);
    result.max_stretch_before = detail::maxStretch(
        xy, before, terminal, std::vector<char>(n, 1), root);

    // Depth-first tour with distance estimates and shortcut insertion.
    std::vector<std::vector<int>> adjacent(n);
    for (const auto& [a, b] : tree) {
        adjacent[a].push_back(b);
        adjacent[b].push_back(a);
    }
    for (auto& list : adjacent) std::sort(list.begin(), list.end());
    const long long infinity = std::numeric_limits<long long>::max() / 4;
    std::vector<long long> d(n, infinity);
    std::vector<char> shortcut(n, 0);
    d[root] = 0;
    const double alpha = 1.0 + eps;
    struct Frame { int node, parent; std::size_t next; };
    std::vector<Frame> stack{{root, -1, 0}};
    while (!stack.empty()) {
        Frame& frame = stack.back();
        if (frame.next < adjacent[frame.node].size()) {
            const int v = adjacent[frame.node][frame.next++];
            if (v == frame.parent) continue;
            const int u = frame.node;
            d[v] = std::min(d[v], d[u] + manhattan(xy[u], xy[v]));
            const long long direct = manhattan(xy[root], xy[v]);
            // MYGR_RSMT_TC: node_eps (size n) gives node v its own bound 1+eps_v; +inf = unbounded.  nullptr = uniform eps.
            const double alpha_v = node_eps != nullptr ? 1.0 + (*node_eps)[v] : alpha;
            if (double(d[v]) > alpha_v * double(direct)) {
                // Optional veto (root, v): the vetoed node keeps its tree path.
                if (allow != nullptr && !(*allow)(root, v)) {
                    ++result.rejected;
                    stack.push_back({v, u, 0});
                    continue;
                }
                shortcut[v] = 1;
                d[v] = direct;
                ++result.shortcuts;
            }
            stack.push_back({v, u, 0});
            continue;
        }
        const int v = frame.node, u = frame.parent;
        stack.pop_back();
        if (u >= 0) d[u] = std::min(d[u], d[v] + manhattan(xy[u], xy[v]));
    }

    // Shortest-path tree of tree + shortcuts; ties keep the tree edge.
    std::vector<std::vector<std::pair<int, bool>>> graph(n);
    for (const auto& [a, b] : tree) {
        graph[a].push_back({b, false});
        graph[b].push_back({a, false});
    }
    for (int v = 0; v < n; ++v)
        if (shortcut[v]) graph[root].push_back({v, true});
    std::vector<long long> dist(n, infinity);
    std::vector<int> parent(n, -1);
    std::vector<char> via_shortcut(n, 0);
    using Item = std::pair<long long, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
    dist[root] = 0;
    heap.push({0, root});
    while (!heap.empty()) {
        const auto [du, u] = heap.top();
        heap.pop();
        if (du != dist[u]) continue;
        for (const auto& [v, is_shortcut] : graph[u]) {
            const long long nd = du + manhattan(xy[u], xy[v]);
            const bool better =
                nd < dist[v] ||
                (nd == dist[v] && via_shortcut[v] && !is_shortcut);
            if (!better) continue;
            dist[v] = nd;
            parent[v] = u;
            via_shortcut[v] = is_shortcut;
            heap.push({nd, v});
        }
    }

    // Prune pin-less leaves.
    std::vector<int> children(n, 0);
    for (int v = 0; v < n; ++v)
        if (parent[v] >= 0) ++children[parent[v]];
    result.kept.assign(n, 1);
    std::vector<int> leaves;
    for (int v = 0; v < n; ++v)
        if (v != root && !terminal[v] && children[v] == 0) leaves.push_back(v);
    while (!leaves.empty()) {
        const int v = leaves.back();
        leaves.pop_back();
        result.kept[v] = 0;
        const int p = parent[v];
        if (p >= 0 && --children[p] == 0 && p != root && !terminal[p])
            leaves.push_back(p);
    }
    for (int v = 0; v < n; ++v) {
        if (!result.kept[v] || parent[v] < 0) continue;
        result.edges.push_back({parent[v], v});
        result.length_after += manhattan(xy[parent[v]], xy[v]);
    }
    result.max_stretch_after =
        detail::maxStretch(xy, dist, terminal, result.kept, root);
    result.ok = true;
    return result;
}

}  // namespace shallow_light
}  // namespace f3dgr
