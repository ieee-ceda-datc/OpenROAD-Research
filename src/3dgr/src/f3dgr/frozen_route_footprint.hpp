#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <vector>

namespace f3dgr::scheduling {

struct FrozenRouteBox {
    int x0, y0, x1, y1;
};

// Scheduling footprint for a checked FrozenAbstractLayerAssignment graph.
// Every physical-layer alternative keeps these XY paths. Wire/access reads
// are on their endpoints; both via landing models in resources.hpp emit only
// the neighboring preferred-direction edges. A one-cell halo therefore covers
// every layer/stack choice, including choices that the solver later rejects.
// The caller must verify the frozen source key and use this only in pass zero.
// Die/layer discrimination is deliberately left to the caller; using every die
// is conservative. This helper neither chooses nor prunes routing candidates.
template<class Graph>
bool frozenRouteFootprint(const Graph& graph, int width, int height,
                          std::vector<FrozenRouteBox>& output) {
    output.clear();
    if (width <= 0 || height <= 0 || graph.nodes.empty() ||
        graph.edges.size() + 1 != graph.nodes.size()) return false;
    auto in_bounds = [&](int x, int y) {
        return x >= 0 && x < width && y >= 0 && y < height;
    };
    std::vector<FrozenRouteBox> boxes;
    boxes.reserve(graph.nodes.size() + graph.edges.size());
    auto append = [&](int ax, int ay, int bx, int by) {
        const int lo_x = std::min(ax, bx), hi_x = std::max(ax, bx);
        const int lo_y = std::min(ay, by), hi_y = std::max(ay, by);
        boxes.push_back({lo_x > 0 ? lo_x - 1 : 0,
                         lo_y > 0 ? lo_y - 1 : 0,
                         hi_x < width - 1 ? hi_x + 1 : hi_x,
                         hi_y < height - 1 ? hi_y + 1 : hi_y});
    };
    for (const auto& node : graph.nodes) {
        if (!in_bounds(node.x, node.y) || node.die < 0) return false;
        append(node.x, node.y, node.x, node.y);
    }
    for (const auto& edge : graph.edges) {
        if (edge.a < 0 || edge.b < 0 || edge.a == edge.b ||
            static_cast<std::size_t>(edge.a) >= graph.nodes.size() ||
            static_cast<std::size_t>(edge.b) >= graph.nodes.size()) return false;
        const auto& a = graph.nodes[edge.a];
        const auto& b = graph.nodes[edge.b];
        // Fixed bond payloads touch their two landing coordinates; they do
        // not authorize any new planar route between offset die coordinates.
        if (edge.fixed_hbt) continue;
        if (a.die != b.die || (a.x != b.x && a.y != b.y) ||
            edge.coarse_route_steps.empty()) return false;
        int x = a.x, y = a.y;
        for (const auto& step : edge.coarse_route_steps) {
            if (step.die != a.die || step.from_x != x || step.from_y != y ||
                !in_bounds(step.to_x, step.to_y) ||
                std::llabs(static_cast<long long>(step.to_x) - x) +
                    std::llabs(static_cast<long long>(step.to_y) - y) != 1 ||
                step.to_x < std::min(a.x, b.x) ||
                step.to_x > std::max(a.x, b.x) ||
                step.to_y < std::min(a.y, b.y) ||
                step.to_y > std::max(a.y, b.y)) return false;
            x = step.to_x; y = step.to_y;
        }
        if (x != b.x || y != b.y) return false;
        append(a.x, a.y, b.x, b.y);
    }
    output.swap(boxes);
    return true;
}

} // namespace f3dgr::scheduling
