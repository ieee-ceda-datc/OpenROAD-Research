#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace f3dgr::guide_post {

struct GuideSearchReuseStats {
    std::atomic<unsigned long long> calls{0}, checked{0};
};
inline GuideSearchReuseStats& guideSearchReuseStats() {
    static GuideSearchReuseStats stats;
    return stats;
}

// Same repeated nearest-pin search as the legacy (distance,node,predecessor)
// queue. After the first attachment, existing guide seeds stay at0 and pin
// seeds at2. A newly attached guide only lowers its label. An unattached pin
// is never expanded before attachment, so changing its label from1 to2 cannot
// invalidate another label. Retain the frontier and propagate these decreases.
// The first search is separate: the root changes from0 to2 after that search.
// This does not promise equality with native DRT's different two-field tie.
template <class Adjacency>
bool repeatedGuideSearchReuse(const Adjacency& adj, const std::vector<int>& cost,
                              int guide_count, std::vector<char>& on,
                              std::vector<int>& parent) {
    const int n = static_cast<int>(cost.size());
    if (guide_count < 0 || guide_count >= n || n - guide_count < 2)
        throw std::invalid_argument("guide search reuse requires at least two pins");
    if (std::any_of(cost.begin(), cost.end(), [](int v) { return v < 1; }))
        throw std::invalid_argument("guide search reuse requires positive node costs");
    on.assign(n, 0);
    parent.assign(n, -1);
    using Item = std::tuple<long long, int, int>;
    using Queue = std::priority_queue<Item, std::vector<Item>, std::greater<Item>>;
    Queue first;
    first.push({0, guide_count, -1});
    std::vector<char> visited(n, 0);
    int first_pin = -1;
    while (!first.empty()) {
        const auto [distance, node, from] = first.top();
        first.pop();
        if (visited[node]) continue;
        visited[node] = 1;
        parent[node] = from;
        if (node > guide_count) { first_pin = node; break; }
        for (int next : adj[node])
            if (!visited[next]) first.push({distance + cost[next], next, node});
    }
    if (first_pin < 0) return false;
    for (int node = first_pin; node >= 0; node = parent[node]) on[node] = 1;

    const long long infinity = std::numeric_limits<long long>::max() / 4;
    std::vector<long long> distance(n, infinity);
    Queue queue;
    for (int node = 0; node < n; ++node) {
        if (on[node]) {
            distance[node] = node >= guide_count ? 2 : 0;
            queue.push({distance[node], node, parent[node]});
        } else parent[node] = -1;
    }
    int remaining = n - guide_count - 2;
    while (!queue.empty() && remaining) {
        const auto [d, node, from] = queue.top();
        queue.pop();
        if (d != distance[node] || from != parent[node]) continue;
        if (node > guide_count && !on[node]) {
            for (int at = node; !on[at]; at = parent[at]) {
                on[at] = 1;
                distance[at] = at >= guide_count ? 2 : 0;
                queue.push({distance[at], at, parent[at]});
            }
            --remaining;
            continue;
        }
        for (int next : adj[node]) {
            if (on[next]) continue;
            const long long candidate = d + cost[next];
            if (candidate < distance[next] ||
                (candidate == distance[next] && node < parent[next])) {
                distance[next] = candidate;
                parent[next] = node;
                queue.push({candidate, next, node});
            }
        }
    }
    return remaining == 0;
}

}  // namespace f3dgr::guide_post
