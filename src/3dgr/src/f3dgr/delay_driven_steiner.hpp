#pragma once

// RSLT-ER + DDES, after Wu et al., TCAD 2025, DOI 10.1109/TCAD.2024.3501932.
// Independent implementation on the router's GCell coordinates. Unlike the
// paper's uniform RC / sum-delay model, use directional RC and the existing
// STA adjoint weights, including driver load sensitivity. Candidate searches
// may be bounded; no global or local Pareto optimality is claimed here.
#include "td_trunk_refinement.hpp"

#include <atomic>
#include <numeric>
#include <set>
#include <tuple>

namespace f3dgr::td::delay_steiner {

using Point = std::pair<int, int>;
using Tree = TrunkRcState;

struct Options {
    double alpha = 1.25;  // paper epsilon, NOT KRY's epsilon = alpha - 1
    int rounds = 2;
    int candidate_edges = 16;  // 0 = all legal edges
};

struct Result {
    bool ok = false;
    Tree tree;
    std::uint64_t replacements = 0, shifts = 0, candidates = 0;
    double loss_before = 0.0, loss_after_er = 0.0, loss_after = 0.0;
    double wire_before = 0.0, wire_after = 0.0;
};

struct Configuration {
    bool enabled = false;
    Options options;
    std::map<int, TrunkElectricalInput> electrical;
    std::atomic<long long> nets{0}, rejected{0}, replacements{0}, shifts{0}, candidates{0};
    std::atomic<long long> loss_before_milli{0}, loss_after_milli{0};
    std::atomic<long long> wire_before_milli{0}, wire_after_milli{0};
};

inline Configuration& configuration() {
    static Configuration value;
    return value;
}

inline double distance(const Tree& tree, Point a, Point b) {
    return std::fabs(tree.technology.x_um[a.first] - tree.technology.x_um[b.first]) +
           std::fabs(tree.technology.y_um[a.second] - tree.technology.y_um[b.second]);
}

inline std::pair<double, double> wireRc(const Tree& tree, Point a, Point b) {
    const double x = std::fabs(tree.technology.x_um[a.first] - tree.technology.x_um[b.first]);
    const double y = std::fabs(tree.technology.y_um[a.second] - tree.technology.y_um[b.second]);
    return {x * tree.technology.horizontal_r + y * tree.technology.vertical_r,
            x * tree.technology.horizontal_c + y * tree.technology.vertical_c};
}

inline std::vector<double> pathLengths(const Tree& tree) {
    std::vector<int> order(tree.at.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return tree.entry[a] < tree.entry[b]; });
    std::vector<double> lengths(tree.at.size(), 0.0);
    for (int v : order)
        if (v != tree.root) lengths[v] = lengths[tree.parent[v]] + tree.wireLength(v, tree.parent[v]);
    return lengths;
}

inline bool shallow(const Tree& tree, const std::vector<double>& paths, int v, double alpha) {
    const double bound = alpha * tree.wireLength(tree.root, v);
    return paths[v] <= bound + 1e-9 * std::max(1.0, bound);
}

// Longest removable edge in the cycle formed by a shortest-root-path
// shortcut, preserving every currently legal node. At least the old incoming
// edge is feasible. Every successful iteration makes one additional node
// legal, so at most |V| iterations are needed, even with zero-length paths.
inline bool replaceEdges(Tree& tree, double alpha, std::uint64_t& moves) {
    for (std::size_t iteration = 0; iteration < tree.at.size(); ++iteration) {
        const auto paths = pathLengths(tree);
        int v = -1;
        for (int u = 0; u < static_cast<int>(tree.at.size()); ++u)
            if (!shallow(tree, paths, u, alpha) &&
                (v < 0 || tree.entry[u] < tree.entry[v])) v = u;
        if (v < 0) return true;
        int q = tree.root;
        for (int u = tree.parent[v]; u >= 0; u = tree.parent[u]) {
            const double direct = tree.wireLength(tree.root, v);
            if (std::fabs(paths[u] + tree.wireLength(u, v) - direct) <=
                1e-9 * std::max(1.0, direct)) { q = u; break; }
        }
        std::vector<int> cycle;
        for (int u = v; u != q; u = tree.parent[u]) cycle.push_back(u);
        std::stable_sort(cycle.begin(), cycle.end(), [&](int a, int b) {
            return tree.wireLength(a, tree.parent[a]) > tree.wireLength(b, tree.parent[b]);
        });
        bool found = false;
        for (int removed : cycle) {
            Tree trial = tree;
            const int old_parent = tree.parent[removed];
            // Reverse the suffix between v and the removed edge.
            int previous = q, u = v;
            while (u != old_parent) {
                const int next = tree.parent[u];
                trial.parent[u] = previous;
                previous = u;
                u = next;
            }
            if (!trial.rebuild()) continue;
            const auto after = pathLengths(trial);
            bool legal = shallow(trial, after, v, alpha);
            for (int k = 0; legal && k < static_cast<int>(tree.at.size()); ++k)
                if (shallow(tree, paths, k, alpha) && !shallow(trial, after, k, alpha)) legal = false;
            if (!legal) continue;
            tree = std::move(trial);
            ++moves;
            found = true;
            break;
        }
        if (!found) return false;
    }
    const auto paths = pathLengths(tree);
    for (int v = 0; v < static_cast<int>(tree.at.size()); ++v)
        if (!shallow(tree, paths, v, alpha)) return false;
    return true;
}

inline Point projection(const Tree& tree, int v, int b) {
    const Point a = tree.at[tree.parent[b]], z = tree.at[b];
    return {std::clamp(tree.at[v].first, std::min(a.first, z.first), std::max(a.first, z.first)),
            std::clamp(tree.at[v].second, std::min(a.second, z.second), std::max(a.second, z.second))};
}

// Exact weighted-Elmore delta for attaching v to a NEW point on edge (a,b).
// Splitting an abstract diagonal pi edge changes its delay when horizontal
// and vertical RC ratios differ. Include that change before the subtree move;
// merely using moveDelta(v,a) plus the new branch's own RC is incorrect.
inline double splitMoveDelta(const Tree& tree, int v, int b, Point at) {
    if (v == tree.root || b == tree.root || tree.contains(v, b))
        return std::numeric_limits<double>::infinity();
    const int a = tree.parent[b], p = tree.parent[v];
    const auto [r1, c1] = wireRc(tree, tree.at[a], at);
    const auto [r2, c2] = wireRc(tree, at, tree.at[b]);
    const double split_delay = 0.5 * (r1 * c2 - r2 * c1);
    const double qr = tree.path_r[a] + r1;
    const double qe = tree.path_e[a] + r1 * (tree.cap_down[b] + c2 + 0.5 * c1);
    const double qq = tree.path_q[a] + r1 * tree.weight_down[b];
    const bool below = tree.contains(b, p);
    const int z = below ? -1 : tree.lca(p, a);
    const double zr = below ? qr : tree.path_r[z];
    const double ze = below ? qe : tree.path_e[z];
    const double zq = below ? qq : tree.path_q[z];
    const double pe = tree.path_e[p] + (below ? split_delay : 0.0);
    const auto [rn, cn_wire] = wireRc(tree, at, tree.at[v]);
    const double w = tree.weight_down[v], co = tree.cap_down[v] + tree.c[v];
    const double cn = tree.cap_down[v] + cn_wire;
    const double change = -w * (pe - ze) - co * (tree.path_q[p] - zq)
        + w * co * (tree.path_r[p] - zr) + w * (qe - ze) + cn * (qq - zq)
        + w * cn * (qr - zr) + (cn_wire - tree.c[v]) * zq
        + w * (rn * (tree.cap_down[v] + 0.5 * cn_wire)
               - tree.r[v] * (tree.cap_down[v] + 0.5 * tree.c[v]))
        + split_delay * tree.weight_down[b];
    return 1e-3 * change + tree.technology.driver_load_price * (cn_wire - tree.c[v]);
}

struct Move {
    int v = -1, edge = -1, target = -1;
    Point at;
    double delta = 0.0;
};

inline bool applyMove(Tree& tree, const Move& move) {
    if (move.target >= 0) {
        if (!tree.legalMove(move.v, move.target)) return false;
        tree.parent[move.v] = move.target;
    } else {
        if (move.edge == tree.root || tree.contains(move.v, move.edge)) return false;
        const int added = static_cast<int>(tree.at.size());
        tree.at.push_back(move.at);
        tree.pin_cap.push_back(0.0);
        tree.pin_weight.push_back(0.0);
        tree.parent.push_back(tree.parent[move.edge]);
        tree.parent[move.edge] = added;
        tree.parent[move.v] = added;
    }
    return tree.rebuild();
}

// For endpoints use the existing exact O(log n) subtree move. For a projected
// point use splitMoveDelta. The subtree's minimum remaining geometric slack
// makes the shallowness check O(1), including all its descendants.
inline Move bestMove(const Tree& tree, int v, const Options& options,
                     const std::vector<double>& paths, const std::vector<double>& slack,
                     const std::map<Point, int>& nodes, std::uint64_t& candidates) {
    Move best;
    best.delta = -1e-12 * std::max(1.0, std::fabs(tree.loss));
    if (v == tree.root) return best;
    std::vector<std::pair<double, int>> nearby;
    for (int b = 0; b < static_cast<int>(tree.at.size()); ++b)
        if (b != tree.root && !tree.contains(v, b))
            nearby.emplace_back(distance(tree, tree.at[v], projection(tree, v, b)), b);
    std::sort(nearby.begin(), nearby.end());
    if (options.candidate_edges > 0 && nearby.size() > static_cast<std::size_t>(options.candidate_edges))
        nearby.resize(options.candidate_edges);
    std::set<Point> seen;
    for (const auto& item : nearby) {
        const int b = item.second, a = tree.parent[b];
        for (Point point : {tree.at[a], tree.at[b], projection(tree, v, b)}) {
            if (!seen.insert(point).second || point == tree.at[v]) continue;
            const auto existing = nodes.find(point);
            const int target = existing == nodes.end() ? -1 : existing->second;
            if (target >= 0 && !tree.legalMove(v, target)) continue;
            const double path = target >= 0 ? paths[target] : paths[a] + distance(tree, tree.at[a], point);
            if (path + distance(tree, point, tree.at[v]) - paths[v] > slack[v] + 1e-9) continue;
            ++candidates;
            const double delta = target >= 0 ? tree.moveDelta(v, target) : splitMoveDelta(tree, v, b, point);
            if (delta < best.delta) best = {v, b, target, point, delta};
        }
    }
    return best;
}

inline std::vector<double> subtreeSlack(const Tree& tree, const std::vector<double>& paths, double alpha) {
    std::vector<int> order(tree.at.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return tree.entry[a] > tree.entry[b]; });
    std::vector<double> slack(tree.at.size());
    for (int v : order) {
        const double own = alpha * tree.wireLength(tree.root, v) - paths[v];
        slack[v] = own;
    }
    for (int v : order)
        if (v != tree.root) slack[tree.parent[v]] = std::min(slack[tree.parent[v]], slack[v]);
    return slack;
}

inline bool pruneLeaves(Tree& tree) {
    const int n = static_cast<int>(tree.at.size());
    std::set<Point> terminals;
    for (const auto& pin : tree.technology.pins) terminals.insert(pin.at);
    std::vector<int> children(n, 0), remap(n, -1), leaves;
    std::vector<char> keep(n, 1);
    for (int p : tree.parent) if (p >= 0) ++children[p];
    for (int v = 0; v < n; ++v) if (children[v] == 0) leaves.push_back(v);
    while (!leaves.empty()) {
        const int v = leaves.back(); leaves.pop_back();
        if (v == tree.root || tree.pin_cap[v] > 0.0 || tree.pin_weight[v] > 0.0 ||
            terminals.count(tree.at[v])) continue;
        keep[v] = 0;
        if (--children[tree.parent[v]] == 0) leaves.push_back(tree.parent[v]);
    }
    Tree compact;
    compact.technology = tree.technology;
    for (int v = 0; v < n; ++v) if (keep[v]) {
        remap[v] = static_cast<int>(compact.at.size());
        compact.at.push_back(tree.at[v]);
        compact.pin_cap.push_back(tree.pin_cap[v]);
        compact.pin_weight.push_back(tree.pin_weight[v]);
    }
    for (int v = 0; v < n; ++v) if (keep[v])
        compact.parent.push_back(tree.parent[v] < 0 ? -1 : remap[tree.parent[v]]);
    if (!compact.rebuild()) return false;
    tree = std::move(compact);
    return true;
}

inline Result construct(Tree tree, const Options& options) {
    Result result;
    if (!(options.alpha >= 1.0) || !std::isfinite(options.alpha) || options.rounds < 0 ||
        options.candidate_edges < 0 || !tree.rebuild()) return result;
    std::set<Point> unique(tree.at.begin(), tree.at.end());
    if (unique.size() != tree.at.size()) return result;
    result.loss_before = tree.loss;
    result.wire_before = tree.wire_um;
    if (!replaceEdges(tree, options.alpha, result.replacements)) return result;
    result.loss_after_er = tree.loss;
    for (int round = 0; round < options.rounds; ++round) {
        auto paths = pathLengths(tree);
        auto slack = subtreeSlack(tree, paths, options.alpha);
        std::map<Point, int> nodes;
        for (int v = 0; v < static_cast<int>(tree.at.size()); ++v) nodes.emplace(tree.at[v], v);
        std::vector<Move> moves;
        for (int v = 0; v < static_cast<int>(tree.at.size()); ++v) {
            const auto move = bestMove(tree, v, options, paths, slack, nodes, result.candidates);
            if (move.v >= 0) moves.push_back(move);
        }
        std::stable_sort(moves.begin(), moves.end(), [](const Move& a, const Move& b) {
            return a.delta < b.delta;
        });
        std::uint64_t accepted = 0;
        for (const Move& stale : moves) {
            // Re-search after earlier shifts: topology, ancestry and prices changed.
            const auto move = bestMove(tree, stale.v, options, paths, slack, nodes, result.candidates);
            if (move.v < 0) continue;
            Tree trial = tree;
            if (!applyMove(trial, move)) continue;
            const auto trial_paths = pathLengths(trial);
            bool legal = true;
            for (int v = 0; v < static_cast<int>(trial.at.size()); ++v)
                if (!shallow(trial, trial_paths, v, options.alpha)) { legal = false; break; }
            if (!legal || !(trial.loss < tree.loss - 1e-12 * std::max(1.0, std::fabs(tree.loss)))) continue;
            tree = std::move(trial);
            paths = trial_paths;
            slack = subtreeSlack(tree, paths, options.alpha);
            nodes.clear();
            for (int v = 0; v < static_cast<int>(tree.at.size()); ++v) nodes.emplace(tree.at[v], v);
            ++accepted;
        }
        result.shifts += accepted;
        if (accepted == 0) break;
    }
    if (!pruneLeaves(tree)) return result;
    result.ok = true;
    result.loss_after = tree.loss;
    result.wire_after = tree.wire_um;
    result.tree = std::move(tree);
    return result;
}

}  // namespace f3dgr::td::delay_steiner
