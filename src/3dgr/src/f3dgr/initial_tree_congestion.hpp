#pragma once

#include "coreflow_initial_tree.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr::td {

namespace initial_tree_congestion_detail {
// Each interval [lo, hi) denotes physical unit edges on one die and axis.
// The fixed coordinate is y for horizontal edges and x for vertical edges.
using Axis = std::tuple<int, bool, int>;
using Interval = std::pair<int, int>;
using Union = std::map<Axis, std::vector<Interval>>;

inline bool collect(const std::vector<int>& dies,
                    const std::vector<InitialTree>& trees,
                    int x_grids, int y_grids, Union& out) {
    for (std::size_t side = 0; side < trees.size(); ++side) {
        const auto& tree = trees[side];
        if (dies[side] < 0 || tree.nodes.empty()) return false;
        for (const auto& xy : tree.nodes)
            if (xy[0] < 0 || xy[0] >= x_grids ||
                xy[1] < 0 || xy[1] >= y_grids) return false;
        for (const auto& [u, v] : tree.edges) {
            if (u < 0 || v < 0 || std::size_t(u) >= tree.nodes.size() ||
                std::size_t(v) >= tree.nodes.size()) return false;
            const auto a = tree.nodes[u], b = tree.nodes[v];
            if (a == b || (a[0] != b[0] && a[1] != b[1])) return false;
            const bool horizontal = a[1] == b[1];
            const int varying = horizontal ? 0 : 1;
            const int fixed = horizontal ? a[1] : a[0];
            out[{dies[side], horizontal, fixed}].emplace_back(
                std::min(a[varying], b[varying]),
                std::max(a[varying], b[varying]));
        }
    }
    for (auto& [axis, intervals] : out) {
        std::sort(intervals.begin(), intervals.end());
        std::size_t merged = 0;
        for (const auto& interval : intervals) {
            if (merged && interval.first <= intervals[merged - 1].second)
                intervals[merged - 1].second =
                    std::max(intervals[merged - 1].second, interval.second);
            else
                intervals[merged++] = interval;
        }
        intervals.resize(merged);
    }
    return true;
}
}  // namespace initial_tree_congestion_detail

// Apply the SLT_CONG admission rule to proposed minus incumbent physical
// edge unions, jointly across every side of the logical net. The callback
// resource(die, x, y, horizontal, cap, use) must read the same frozen CA
// snapshot throughout this call; (x,y) is the lower endpoint of a unit edge.
// It must return false when that die/direction edge is unavailable.
//
// The snapshot is a sampled FLUTE estimate, so do not subtract the incumbent
// from use. Existing edges may remain saturated or be removed. This is an
// initial-tree congestion gate, not an exact physical resource/cost model.
// Explicit grid dimensions validate even unchanged edges without querying
// their capacity. No resource or tree is modified by this helper.
template<class Resource>
bool initialTreeCongestionAdmissible(const std::vector<int>& dies,
                                    const std::vector<InitialTree>& incumbent,
                                    const std::vector<InitialTree>& proposed,
                                    int x_grids, int y_grids,
                                    Resource resource) {
    if (dies.empty() || incumbent.size() != dies.size() ||
        proposed.size() != dies.size() || x_grids <= 0 || y_grids <= 0)
        return false;
    using namespace initial_tree_congestion_detail;
    Union old_edges, new_edges;
    if (!collect(dies, incumbent, x_grids, y_grids, old_edges) ||
        !collect(dies, proposed, x_grids, y_grids, new_edges)) return false;

    const std::vector<Interval> empty;
    for (const auto& [axis, intervals] : new_edges) {
        const auto found = old_edges.find(axis);
        const auto& old = found == old_edges.end() ? empty : found->second;
        const auto [die, horizontal, fixed] = axis;
        std::size_t previous = 0;
        for (const auto& [begin, end] : intervals) {
            int cursor = begin;
            while (cursor < end) {
                while (previous < old.size() && old[previous].second <= cursor)
                    ++previous;
                if (previous < old.size() && old[previous].first <= cursor) {
                    cursor = std::min(end, old[previous].second);
                    continue;
                }
                const int until = previous < old.size() ?
                    std::min(end, old[previous].first) : end;
                for (; cursor < until; ++cursor) {
                    const int x = horizontal ? cursor : fixed;
                    const int y = horizontal ? fixed : cursor;
                    double cap = std::numeric_limits<double>::quiet_NaN();
                    double use = std::numeric_limits<double>::quiet_NaN();
                    if (!resource(die, x, y, horizontal, cap, use) ||
                        !std::isfinite(cap) || !std::isfinite(use) ||
                        cap <= 0.0 || use >= cap) return false;
                }
            }
        }
    }
    return true;
}

// Compare both unions against the same released-incumbent CA background.
// Wire length is already in the electrical objective, so charge only the
// existing CA congestion surcharge: length_um * min(max_scale-1, alpha*u^2),
// u=(max(0,background_use)+1)/capacity. Shared edges cancel; removing loaded
// edges earns their surcharge back. Finite saturation is a cost, not an
// initial-tree legality violation. Newly used unavailable/zero-capacity edges
// remain forbidden. No extra incumbent subtraction is performed here.
template<class Resource,class EdgeLength>
double initialTreeCongestionDelta(const std::vector<int>& dies,
                                 const std::vector<InitialTree>& incumbent,
                                 const std::vector<InitialTree>& proposed,
                                 int x_grids,int y_grids,
                                 double alpha,double max_scale,
                                 Resource resource,EdgeLength length_um) {
    const double invalid=std::numeric_limits<double>::infinity();
    if (dies.empty() || incumbent.size()!=dies.size() || proposed.size()!=dies.size() ||
        x_grids<=0 || y_grids<=0 || !std::isfinite(alpha) || alpha<0 ||
        !std::isfinite(max_scale) || max_scale<1) return invalid;
    using namespace initial_tree_congestion_detail;
    Union old_edges,new_edges;
    if (!collect(dies,incumbent,x_grids,y_grids,old_edges) ||
        !collect(dies,proposed,x_grids,y_grids,new_edges)) return invalid;
    const std::vector<Interval> empty;
    auto difference_cost=[&](const Union& added,const Union& shared,bool removal) {
        double sum=0;
        for (const auto& [axis,intervals]:added) {
            const auto found=shared.find(axis);
            const auto& common=found==shared.end()?empty:found->second;
            const auto [die,horizontal,fixed]=axis;
            std::size_t previous=0;
            for (const auto& [begin,end]:intervals) {
                int cursor=begin;
                while (cursor<end) {
                    while (previous<common.size() && common[previous].second<=cursor) ++previous;
                    if (previous<common.size() && common[previous].first<=cursor) {
                        cursor=std::min(end,common[previous].second); continue;
                    }
                    const int until=previous<common.size()?std::min(end,common[previous].first):end;
                    for (;cursor<until;++cursor) {
                        const int x=horizontal?cursor:fixed, y=horizontal?fixed:cursor;
                        double cap=std::numeric_limits<double>::quiet_NaN(),use=cap;
                        if (!resource(die,x,y,horizontal,cap,use) ||
                            !std::isfinite(cap) || !std::isfinite(use)) return invalid;
                        if (cap<=0) {
                            // An incumbent may retain a historical blocked edge;
                            // removing it is legal but receives no invented credit.
                            if (removal) continue;
                            return invalid;
                        }
                        const double length=length_um(x,y,horizontal);
                        if (!std::isfinite(length) || length<=0) return invalid;
                        const double util=(std::max(0.0,use)+1.0)/cap;
                        const double surcharge=alpha==0?0:std::min(max_scale-1,alpha*util*util);
                        sum+=length*surcharge;
                    }
                }
            }
        }
        return sum;
    };
    const double added=difference_cost(new_edges,old_edges,false);
    if (!std::isfinite(added)) return invalid;
    const double removed=difference_cost(old_edges,new_edges,true);
    return std::isfinite(removed)?added-removed:invalid;
}

}  // namespace f3dgr::td
