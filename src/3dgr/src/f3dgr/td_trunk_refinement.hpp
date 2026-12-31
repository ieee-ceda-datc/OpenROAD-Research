#pragma once

// Source-rooted trunk refinement. Local trees stay fixed; complete root
// subtrees can attach to any other root outside the moved subtree. The
// objective is weighted Elmore plus the driver's load sensitivity. All
// ancestor effects are included: an edge-length-only price is insufficient.
// This is a pre-route RC proxy. Physical PALA and reference STA still own
// layer/via realization and timing validation.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <utility>
#include <vector>

#include "ceff_driver_table.hpp"

namespace f3dgr::td {

struct TrunkElectricalPin {
    std::pair<int, int> at;
    double cap_ff = 0.0;
    double weight = 0.0;
};

struct TrunkElectricalInput {
    std::vector<TrunkElectricalPin> pins;
    std::vector<double> x_um, y_um;
    double horizontal_r = 0.0, horizontal_c = 0.0;
    double vertical_r = 0.0, vertical_c = 0.0;
    // Sum over driver cell arcs of dLoss/dDelay * dDelay/dLoad, ps/fF.
    double driver_load_price = 0.0;
    // Optional fixed-input-slew NLDM view, with 50/30/70% thresholds and
    // derate 1. drv_ok=false retains the original linear price for this net.
    bool drv_ok = false;
    // Each collapsed cell arc keeps its own adjoint and real RF curves.
    // Ceff prices max-RF table delay per arc, rather than a screened delay
    // anchored at the unrelated connected total capacitance.
    std::vector<ceff::DriverArc> drv_arcs;
    // CEFF2: P_s is loss per ps of driver output slew. The old complete
    // linear driver term (including model-G slew/load) is replaced once.
    // drv_price_slew_part records its model-G component for diagnostics.
    // These fields do not change TrunkRcState.
    bool drv_ceff2 = false;
    double drv_slew_price = 0.0, drv_price_slew_part = 0.0;
};

// Exact weighted-Elmore increment for adding one pi branch to a fixed tree.
// Prefix delay is in ohm*fF, prefix weighted resistance sums R_e*W_down(e)
// over the OLD tree, and upstream_r is the source-to-attachment resistance.
// The new sink loads its own upstream path as well as delaying existing sinks.
inline double attachBranchLossPs(double sink_weight, double prefix_delay,
                                 double prefix_weighted_r, double upstream_r,
                                 double branch_r, double branch_c, double sink_c,
                                 double driver_load_price) {
    const double added_c = branch_c + sink_c;
    return 1e-3 * (sink_weight * (prefix_delay + upstream_r * added_c +
                                 branch_r * (0.5 * branch_c + sink_c)) +
                   added_c * prefix_weighted_r) + driver_load_price * added_c;
}

// N9c (MYGR_TREE3D_DIE=1): other-die segment chosen by the joint tree (topology.hpp tree3d_joint_cpu), read by
// run_mls_timing_split (app.cpp) and TimingOwner::mlsSplitPlanImpl.  db net -> HBT1 site gcell (p, tree node the
// trunk starts at) and HBT2 / cluster-root gcell (q).  Empty unless the switch is on.
struct Tree3dDieLabel { int px = 0, py = 0, qx = 0, qy = 0; };
inline std::map<int, Tree3dDieLabel> &tree3dDieLabels() { static std::map<int, Tree3dDieLabel> m; return m; }

struct TrunkRefinementStats {
    bool valid = false;
    std::uint64_t candidates = 0, moves = 0;
    double loss_before = 0.0, loss_after = 0.0;
    double wire_before_um = 0.0, wire_after_um = 0.0;
    double max_stretch_before = 0.0, max_stretch_after = 0.0;
};

// Plain tree model, also used by the independent full-recomputation tests.
struct TrunkRcState {
    std::vector<std::pair<int, int>> at;
    std::vector<int> parent;
    std::vector<double> pin_cap, pin_weight;
    TrunkElectricalInput technology;
    std::vector<double> r, c, cap_down, weight_down, path_r, path_e, path_q;
    std::vector<int> depth, entry, exit;
    std::vector<std::vector<int>> up;
    int root = -1;
    double loss = 0.0, wire_um = 0.0;

    std::pair<double, double> wireRc(int a, int b) const {
        const auto [ax, ay] = at[a];
        const auto [bx, by] = at[b];
        const double x = std::fabs(technology.x_um[ax] - technology.x_um[bx]);
        const double y = std::fabs(technology.y_um[ay] - technology.y_um[by]);
        return {x * technology.horizontal_r + y * technology.vertical_r,
                x * technology.horizontal_c + y * technology.vertical_c};
    }

    double wireLength(int a, int b) const {
        return std::fabs(technology.x_um[at[a].first] - technology.x_um[at[b].first]) +
               std::fabs(technology.y_um[at[a].second] - technology.y_um[at[b].second]);
    }

    bool rebuild() {
        const int n = static_cast<int>(at.size());
        if (n == 0 || parent.size() != at.size() || pin_cap.size() != at.size() ||
            pin_weight.size() != at.size()) return false;
        std::vector<std::vector<int>> children(n);
        root = -1;
        for (int v = 0; v < n; ++v) {
            const auto [x, y] = at[v];
            if (x < 0 || y < 0 || x >= static_cast<int>(technology.x_um.size()) ||
                y >= static_cast<int>(technology.y_um.size()) ||
                !std::isfinite(pin_cap[v]) || pin_cap[v] < 0.0 ||
                !std::isfinite(pin_weight[v]) || pin_weight[v] < 0.0)
                return false;
            if (parent[v] == -1) {
                if (root != -1) return false;
                root = v;
            } else {
                if (parent[v] < 0 || parent[v] >= n || parent[v] == v) return false;
                children[parent[v]].push_back(v);
            }
        }
        if (root < 0 || !std::isfinite(technology.driver_load_price) ||
            technology.driver_load_price < 0.0) return false;
        for (double value : {technology.horizontal_r, technology.horizontal_c,
                             technology.vertical_r, technology.vertical_c})
            if (!std::isfinite(value) || value < 0.0) return false;
        // Iterative DFS avoids a fanout-dependent recursion limit.
        std::vector<int> order, stack{root};
        entry.assign(n, -1); exit.assign(n, -1); depth.assign(n, 0);
        while (!stack.empty()) {
            const int v = stack.back(); stack.pop_back();
            if (v < 0) {
                exit[-v - 1] = static_cast<int>(order.size());
                continue;
            }
            if (entry[v] != -1) return false;
            entry[v] = static_cast<int>(order.size()); order.push_back(v);
            stack.push_back(-v - 1);
            for (auto it = children[v].rbegin(); it != children[v].rend(); ++it) {
                depth[*it] = depth[v] + 1; stack.push_back(*it);
            }
        }
        if (order.size() != at.size()) return false;
        int levels = 1;
        while ((std::uint64_t{1} << levels) < at.size()) ++levels;
        up.assign(levels, std::vector<int>(n, root));
        r.assign(n, 0.0); c.assign(n, 0.0);
        cap_down = pin_cap; weight_down = pin_weight;
        wire_um = 0.0;
        for (int v : order) if (v != root) {
            const auto rc = wireRc(parent[v], v);
            r[v] = rc.first; c[v] = rc.second;
            wire_um += wireLength(parent[v], v);
            up[0][v] = parent[v];
        }
        for (int k = 1; k < levels; ++k)
            for (int v = 0; v < n; ++v) up[k][v] = up[k - 1][up[k - 1][v]];
        for (auto it = order.rbegin(); it != order.rend(); ++it) if (*it != root) {
            const int v = *it;
            cap_down[parent[v]] += cap_down[v] + c[v];
            weight_down[parent[v]] += weight_down[v];
        }
        path_r.assign(n, 0.0); path_e.assign(n, 0.0); path_q.assign(n, 0.0);
        loss = technology.driver_load_price * cap_down[root];
        for (int v : order) if (v != root) {
            const int p = parent[v];
            path_r[v] = path_r[p] + r[v];
            path_e[v] = path_e[p] + r[v] * (cap_down[v] + 0.5 * c[v]);
            path_q[v] = path_q[p] + r[v] * weight_down[v];
            loss += 1e-3 * r[v] * weight_down[v] * (cap_down[v] + 0.5 * c[v]);
        }
        return std::isfinite(loss) && std::isfinite(wire_um);
    }

    bool contains(int ancestor, int v) const {
        return entry[ancestor] <= entry[v] && entry[v] < exit[ancestor];
    }

    bool legalMove(int v, int q) const {
        return v >= 0 && q >= 0 && v < static_cast<int>(at.size()) &&
               q < static_cast<int>(at.size()) && v != root &&
               parent[v] != q && !contains(v, q);
    }

    int lca(int a, int b) const {
        if (contains(a, b)) return a;
        if (contains(b, a)) return b;
        for (int k = static_cast<int>(up.size()); k-- > 0;)
            if (!contains(up[k][a], b)) a = up[k][a];
        return parent[a];
    }

    // Let p be the old parent and q the new one, z=LCA(p,q). On the old
    // exclusive path both subtree weight W and branch capacitance Co leave;
    // on the new path W and Cn enter; the common path only sees Cn-Co.
    // The incoming pi edge and driver's load term are accounted separately.
    double moveDelta(int v, int q) const {
        if (!legalMove(v, q)) return std::numeric_limits<double>::infinity();
        const int p = parent[v], z = lca(p, q);
        const double w = weight_down[v], subtree_c = cap_down[v];
        const auto [new_r, new_c] = wireRc(q, v);
        const double co = subtree_c + c[v], cn = subtree_c + new_c;
        double change = -w * (path_e[p] - path_e[z])
                        -co * (path_q[p] - path_q[z])
                        +w * co * (path_r[p] - path_r[z])
                        +w * (path_e[q] - path_e[z])
                        +cn * (path_q[q] - path_q[z])
                        +w * cn * (path_r[q] - path_r[z])
                        +(new_c - c[v]) * path_q[z]
                        +w * (new_r * (subtree_c + 0.5 * new_c)
                              -r[v] * (subtree_c + 0.5 * c[v]));
        return 1e-3 * change + technology.driver_load_price * (new_c - c[v]);
    }

    double maxSinkStretch() const {
        double worst = 1.0;
        std::vector<double> lengths(at.size(), 0.0);
        std::vector<int> order(at.size());
        for (int v = 0; v < static_cast<int>(at.size()); ++v) order[v] = v;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return depth[a] < depth[b]; });
        for (int v : order) if (v != root) {
            lengths[v] = lengths[parent[v]] + wireLength(parent[v], v);
            const double direct = wireLength(root, v);
            if (pin_weight[v] > 0.0 && direct > 0.0)
                worst = std::max(worst, lengths[v] / direct);
        }
        return worst;
    }
};

inline TrunkRefinementStats refineTrunkRc(TrunkRcState& tree,
                                         std::vector<int> roots) {
    TrunkRefinementStats result;
    if (!tree.rebuild()) return result;
    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
    for (int v : roots)
        if (v < 0 || v >= static_cast<int>(tree.at.size())) return result;
    result.valid = true;
    result.loss_before = result.loss_after = tree.loss;
    result.wire_before_um = result.wire_after_um = tree.wire_um;
    result.max_stretch_before = tree.maxSinkStretch();
    for (;;) {
        const double tolerance = 1e-12 * std::max(1.0, std::fabs(tree.loss));
        double best_delta = -tolerance;
        int best_v = -1, best_q = -1;
        for (int v : roots) for (int q : roots) {
            if (!tree.legalMove(v, q)) continue;
            ++result.candidates;
            const double delta = tree.moveDelta(v, q);
            if (delta < best_delta) {
                best_delta = delta; best_v = v; best_q = q;
            }
        }
        if (best_v < 0) break;
        const int old_parent = tree.parent[best_v];
        const double old_loss = tree.loss;
        tree.parent[best_v] = best_q;
        if (!tree.rebuild() || !(tree.loss < old_loss - tolerance)) {
            tree.parent[best_v] = old_parent;
            tree.rebuild();
            result.valid = false;
            break;
        }
        ++result.moves;
    }
    result.loss_after = tree.loss;
    result.wire_after_um = tree.wire_um;
    result.max_stretch_after = tree.maxSinkStretch();
    return result;
}

}  // namespace f3dgr::td
