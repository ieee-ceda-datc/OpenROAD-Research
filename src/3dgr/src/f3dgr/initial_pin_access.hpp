#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "integration.hpp"

namespace f3dgr::td {

// CoreFlow's initial access policy, applied only to the adapter's legal AP
// candidates. HBT boundary sites remain owned by the joint HBT planner.
inline int selectInitialPinAccess(embedded::Problem& problem) {
    std::vector<double> x(problem.x_grids, 0.0), y(problem.y_grids, 0.0);
    auto centers = [](std::vector<double>& out, const std::vector<int>& lengths) {
        double start = 0.0;
        for (int i = 0; i < static_cast<int>(out.size()); ++i) {
            const int width = lengths.empty() ? 1 : lengths.at(std::min(i, static_cast<int>(lengths.size()) - 1));
            out[i] = start + width / 2;
            start += width;
        }
    };
    centers(x, problem.x_edge_lengths);
    centers(y, problem.y_edge_lengths);
    int changed = 0;
    for (auto& net : problem.nets) {
        if (net.terminals.empty()) continue;
        double lx = std::numeric_limits<double>::infinity(), ly = lx, hx = -lx, hy = -lx;
        int driver = -1;
        for (int t = 0; t < static_cast<int>(net.terminals.size()); ++t) {
            const auto& pin = net.terminals[t];
            if (pin.is_driver) driver = t;
            for (const auto& ap : pin.access_points) {
                lx = std::min(lx, x.at(ap.x)); hx = std::max(hx, x.at(ap.x));
                ly = std::min(ly, y.at(ap.y)); hy = std::max(hy, y.at(ap.y));
            }
        }
        if (driver < 0 || net.terminals[driver].access_points.empty() || !(hx >= lx)) continue;
        auto choose = [&](embedded::Terminal& pin, double tx, double ty) {
            if (pin.is_hbt_boundary || pin.access_points.empty()) return;
            int best = std::clamp(pin.preferred_access_point, 0, static_cast<int>(pin.access_points.size()) - 1);
            auto die = [&](const embedded::AccessPoint& a) {
                return a.layer >= 0 && a.layer < static_cast<int>(problem.three_d.layer_to_die.size())
                    ? problem.three_d.layer_to_die[a.layer] : -1;
            };
            const int home = die(pin.access_points[best]);
            auto distance = [&](const embedded::AccessPoint& a) { return std::fabs(x.at(a.x)-tx) + std::fabs(y.at(a.y)-ty); };
            double cost = distance(pin.access_points[best]);
            for (int i = 0; i < static_cast<int>(pin.access_points.size()); ++i) {
                if (die(pin.access_points[i]) != home) continue;
                const double candidate = distance(pin.access_points[i]);
                if (candidate < cost) { best = i; cost = candidate; }
            }
            changed += best != pin.preferred_access_point;
            pin.preferred_access_point = best;
        };
        choose(net.terminals[driver], (lx+hx)/2, (ly+hy)/2);
        const auto& source = net.terminals[driver];
        const auto& ap = source.access_points.at(std::clamp(source.preferred_access_point, 0,
            static_cast<int>(source.access_points.size())-1));
        for (int t = 0; t < static_cast<int>(net.terminals.size()); ++t)
            if (t != driver) choose(net.terminals[t], x.at(ap.x), y.at(ap.y));
    }
    return changed;
}

}  // namespace f3dgr::td
