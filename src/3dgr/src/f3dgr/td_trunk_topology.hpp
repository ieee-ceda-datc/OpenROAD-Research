#pragma once

// Clustered-trunk planar topology for very-high-fanout timing nets (v1 TODO
// T7.1).  DRT unions a net's guides per layer and connects pins with a
// layer-blind path cost, so a GRT trunk on the top layers survives detailed
// routing only when the low-layer pieces of the net are disconnected between
// distant sinks.  This tree gives exactly that shape:
//   - sinks are clustered on a T x T GCell grid;
//   - inside a cluster a comb (horizontal spine on the root row, vertical
//     branches to every sink) that never leaves the cluster's tile;
//   - cluster roots (the sink nearest the cluster median; the driver for the
//     driver's own tile) are joined by a rectilinear MST, the trunk.
// Trunk edges are flagged so layer assignment can keep them on the die's
// lowest-resistance layers and comb edges on the low layers.  Coordinates are
// GCell indices.  Plain data; no router state.

#include <algorithm>
#include <atomic>
#include <climits>
#include <cstdlib>
#include <map>
#include <utility>
#include <vector>

#include "td_trunk_refinement.hpp"

namespace f3dgr::td {

// Router-wide switch and per-net state (MYGR_TD_TRUNK_TOPO=<min sinks>).
// Indexed by db net id; sized before the first tree build, then written per
// net by construct_rsmt (one writer per net) and read by later stages.
struct TrunkTopologyConfig {
    bool enabled = false;
    // This pre-route RC proxy is experimental. A lower weighted Elmore sum
    // alone has not passed held-out physical/reference timing validation.
    bool rc_refine = false;
    int min_sinks = 400;
    int tile = 10;
    std::vector<char> excluded;   // clock nets and nets the owner cannot see
    std::vector<char> flagged;    // a clustered-trunk tree was built
    std::vector<std::vector<std::pair<int, int>>> roots;  // sorted (x, y)
    std::vector<TrunkRefinementStats> refinement;
    std::map<int, TrunkElectricalInput> electrical;  // selected nets only, read-only during RSMT
    std::atomic<long long> built{0}, trunk_edges{0}, frozen_skips{0};
};

inline TrunkTopologyConfig &trunkTopology() {
    static TrunkTopologyConfig cfg;
    return cfg;
}

inline bool trunkNet(int db_net) {
    const TrunkTopologyConfig &cfg = trunkTopology();
    return cfg.enabled && db_net >= 0 &&
           db_net < static_cast<int>(cfg.flagged.size()) && cfg.flagged[db_net];
}

// Whether GCell (x, y) is a cluster root (or the driver) of a trunk net.
inline bool trunkRoot(int db_net, int x, int y) {
    if (!trunkNet(db_net)) return false;
    const auto &r = trunkTopology().roots[db_net];
    return std::binary_search(r.begin(), r.end(), std::make_pair(x, y));
}

// Whether a tree edge (or a contracted chain) between GCells a and b of a
// trunk net belongs to the trunk.  Comb edges never leave their cluster's
// tile, so any edge whose ends lie in different tiles is trunk (a trunk leg
// that stays inside one tile is left free, like the comb).
inline bool trunkEdge(int db_net, int ax, int ay, int bx, int by) {
    if (!trunkNet(db_net)) return false;
    const int t = trunkTopology().tile;
    return ax / t != bx / t || ay / t != by / t;
}

struct TrunkTopology {
    std::vector<std::pair<int, int>> nodes;   // (x, y)
    std::vector<std::pair<int, int>> edges;   // node indices
    std::vector<char> edge_trunk;             // 1 = root-to-root trunk edge
    std::vector<int> roots;                   // node index of each cluster root
    int clusters = 0;
    TrunkRefinementStats refinement;
};

inline TrunkTopology buildClusteredTrunk(std::pair<int, int> driver,
                                         std::vector<std::pair<int, int>> sinks,
                                         int tile,
                                         const TrunkElectricalInput* electrical = nullptr) {
    TrunkTopology out;
    if (tile < 1) tile = 1;
    std::sort(sinks.begin(), sinks.end());
    sinks.erase(std::unique(sinks.begin(), sinks.end()), sinks.end());
    std::map<std::pair<int, int>, int> index;
    auto node = [&](std::pair<int, int> p) {
        auto it = index.find(p);
        if (it != index.end()) return it->second;
        const int id = static_cast<int>(out.nodes.size());
        out.nodes.push_back(p);
        index.emplace(p, id);
        return id;
    };
    auto edge = [&](int a, int b, bool trunk) {
        if (a == b) return;
        out.edges.emplace_back(a, b);
        out.edge_trunk.push_back(trunk ? 1 : 0);
    };
    auto tileOf = [&](std::pair<int, int> p) {
        return std::make_pair(p.first / tile, p.second / tile);
    };
    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> clusters;
    for (const auto &s : sinks) clusters[tileOf(s)].push_back(s);
    const auto driver_tile = tileOf(driver);
    bool driver_rooted = false;
    for (auto &[key, members] : clusters) {
        std::pair<int, int> root;
        if (key == driver_tile) {
            root = driver;
            driver_rooted = true;
        } else {
            std::vector<int> xs, ys;
            for (const auto &s : members) {
                xs.push_back(s.first);
                ys.push_back(s.second);
            }
            std::nth_element(xs.begin(), xs.begin() + xs.size() / 2, xs.end());
            std::nth_element(ys.begin(), ys.begin() + ys.size() / 2, ys.end());
            const int mx = xs[xs.size() / 2], my = ys[ys.size() / 2];
            root = *std::min_element(members.begin(), members.end(),
                                     [&](const auto &a, const auto &b) {
                                         const int da = std::abs(a.first - mx) + std::abs(a.second - my);
                                         const int db = std::abs(b.first - mx) + std::abs(b.second - my);
                                         return da != db ? da < db : a < b;
                                     });
        }
        const int ry = root.second;
        // Columns of the comb, each with its sinks above / below the spine row.
        std::map<int, std::vector<int>> above, below;
        above[root.first];
        for (const auto &s : members) {
            if (s.second > ry) above[s.first].push_back(s.second);
            else if (s.second < ry) below[s.first].push_back(s.second);
            else above[s.first];  // on the spine row
        }
        for (const auto &[x, unused] : below) above[x];
        int prev_spine = -1;
        for (auto &[x, ups] : above) {
            const int spine = node({x, ry});
            if (prev_spine >= 0) edge(prev_spine, spine, false);
            prev_spine = spine;
            std::sort(ups.begin(), ups.end());
            int prev = spine;
            for (int y : ups) {
                const int n = node({x, y});
                edge(prev, n, false);
                prev = n;
            }
            auto down = below.find(x);
            if (down != below.end()) {
                std::sort(down->second.rbegin(), down->second.rend());
                prev = spine;
                for (int y : down->second) {
                    const int n = node({x, y});
                    edge(prev, n, false);
                    prev = n;
                }
            }
        }
        out.roots.push_back(node(root));
    }
    if (!driver_rooted) out.roots.push_back(node(driver));
    out.clusters = static_cast<int>(clusters.size());
    // Prim MST over the roots (Manhattan), driver first.
    std::vector<int> roots = out.roots;
    const int driver_node = node(driver);
    std::iter_swap(roots.begin(), std::find(roots.begin(), roots.end(), driver_node));
    const int k = static_cast<int>(roots.size());
    std::vector<int> dist(k, INT_MAX), parent(k, -1);
    std::vector<char> done(k, 0);
    dist[0] = 0;
    for (int it = 0; it < k; ++it) {
        int a = -1;
        for (int i = 0; i < k; ++i)
            if (!done[i] && (a < 0 || dist[i] < dist[a])) a = i;
        done[a] = 1;
        if (parent[a] >= 0) edge(roots[parent[a]], roots[a], true);
        const auto pa = out.nodes[roots[a]];
        for (int i = 0; i < k; ++i) {
            if (done[i]) continue;
            const auto pi = out.nodes[roots[i]];
            const int d = std::abs(pa.first - pi.first) + std::abs(pa.second - pi.second);
            if (d < dist[i]) {
                dist[i] = d;
                parent[i] = a;
            }
        }
    }
    if (electrical != nullptr && !electrical->pins.empty()) {
        TrunkRcState tree;
        tree.at = out.nodes;
        tree.technology = *electrical;
        tree.technology.pins.clear();
        tree.parent.assign(out.nodes.size(), -2);
        tree.pin_cap.assign(out.nodes.size(), 0.0);
        tree.pin_weight.assign(out.nodes.size(), 0.0);
        bool complete = true;
        for (const auto& pin : electrical->pins) {
            const auto found = index.find(pin.at);
            if (found == index.end()) { complete = false; break; }
            tree.pin_cap[found->second] += pin.cap_ff;
            tree.pin_weight[found->second] += pin.weight;
        }
        std::vector<std::vector<int>> adjacency(out.nodes.size());
        for (const auto& [a, b] : out.edges) {
            adjacency[a].push_back(b); adjacency[b].push_back(a);
        }
        tree.parent[driver_node] = -1;
        std::vector<int> order{driver_node};
        for (std::size_t i = 0; i < order.size(); ++i)
            for (int v : adjacency[order[i]]) if (tree.parent[v] == -2) {
                tree.parent[v] = order[i]; order.push_back(v);
            }
        if (complete && order.size() == out.nodes.size()) {
            out.refinement = refineTrunkRc(tree, out.roots);
            if (out.refinement.valid && out.refinement.moves != 0) {
                std::vector<std::pair<int, int>> edges;
                std::vector<char> flags;
                for (std::size_t e = 0; e < out.edges.size(); ++e)
                    if (!out.edge_trunk[e]) {
                        edges.push_back(out.edges[e]); flags.push_back(0);
                    }
                for (int r : out.roots) if (r != driver_node) {
                    edges.emplace_back(tree.parent[r], r); flags.push_back(1);
                }
                out.edges = std::move(edges); out.edge_trunk = std::move(flags);
            }
        }
    }
    return out;
}

}  // namespace f3dgr::td
