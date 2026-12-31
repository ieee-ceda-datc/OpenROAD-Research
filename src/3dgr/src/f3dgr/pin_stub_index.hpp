#pragma once

#include "route_rc_tree.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace f3dgr::timing {

// Invocation-local point queries for TimingOwner's vertical pin-stub policy.
// All non-stub segments are immutable while pins are processed. Only stub
// endpoints are inserted between queries. Segment order remains the tie-break
// for equally distant layers; a via visits its layers in increasing order.
// This index changes neither candidate layers nor pin processing order.
class PinStubIndex {
    struct Interval {
        int lo, hi, layer, prefix_hi = 0;
        std::size_t order;
    };
    struct Vertical {
        int lo, hi;
        std::size_t order;
    };
    struct NodeHash {
        std::size_t operator()(const GridNode& p) const noexcept {
            std::size_t h = std::hash<int>{}(p.layer);
            for (int v : {p.x, p.y})
                h ^= std::hash<int>{}(v) + std::size_t(0x9e3779b9) + (h << 6) + (h >> 2);
            return h;
        }
    };
    std::map<int, std::vector<Interval>> rows_, columns_;
    std::map<std::pair<int, int>, std::vector<Vertical>> vias_;
    std::unordered_set<GridNode, NodeHash> stub_ends_;

    static void finish(std::map<int, std::vector<Interval>>& lines) {
        for (auto& entry : lines) {
            auto& line = entry.second;
            std::sort(line.begin(), line.end(), [](const Interval& a, const Interval& b) {
                return a.lo != b.lo ? a.lo < b.lo : a.order < b.order;
            });
            int hi = std::numeric_limits<int>::min();
            for (auto& interval : line) interval.prefix_hi = hi = std::max(hi, interval.hi);
        }
    }

    template<class Visit>
    static void query(const std::map<int, std::vector<Interval>>& lines,
                      int fixed, int position, const Visit& visit) {
        const auto found = lines.find(fixed);
        if (found == lines.end()) return;
        const auto& line = found->second;
        auto it = std::upper_bound(line.begin(), line.end(), position,
            [](int point, const Interval& interval) { return point < interval.lo; });
        while (it != line.begin()) {
            --it;
            if (it->prefix_hi < position) break;
            if (it->hi >= position) visit(it->layer, it->order);
        }
    }

public:
    void reset(const std::vector<RouteSegment>& segments) {
        rows_.clear(); columns_.clear(); vias_.clear(); stub_ends_.clear();
        for (std::size_t order = 0; order < segments.size(); ++order) {
            const auto& segment = segments[order];
            const auto& a = segment.a;
            const auto& b = segment.b;
            if (segment.kind == SegmentKind::PinStub) {
                stub_ends_.insert(a); stub_ends_.insert(b);
            } else if (a.layer == b.layer) {
                if (a.x == b.x)
                    columns_[a.x].push_back({std::min(a.y,b.y), std::max(a.y,b.y), a.layer, 0, order});
                else if (a.y == b.y)
                    rows_[a.y].push_back({std::min(a.x,b.x), std::max(a.x,b.x), a.layer, 0, order});
            } else if (a.x == b.x && a.y == b.y) {
                vias_[{a.x,a.y}].push_back({std::min(a.layer,b.layer), std::max(a.layer,b.layer), order});
            }
        }
        finish(rows_); finish(columns_);
    }

    void append(const GridNode& pin, const RcTechnology& tech,
                std::vector<RouteSegment>& segments, bool past_input = false) {
        if (!past_input && stub_ends_.find(pin) != stub_ends_.end()) return;
        const int die = tech.layers[pin.layer].die;
        int best = -1, distance = std::numeric_limits<int>::max();
        std::size_t first = std::numeric_limits<std::size_t>::max();
        auto consider = [&](int layer, std::size_t order) {
            if (tech.layers[layer].die != die) return;
            const int d = std::abs(layer - pin.layer);
            if (d < distance || (d == distance &&
                (order < first || (order == first && layer < best)))) {
                best = layer; distance = d; first = order;
            }
        };
        query(columns_, pin.x, pin.y, consider);
        query(rows_, pin.y, pin.x, consider);
        const auto found = vias_.find({pin.x,pin.y});
        if (found != vias_.end())
            for (const auto& via : found->second)
                for (int layer = via.lo; layer <= via.hi; ++layer) consider(layer, via.order);
        if (best < 0 || best == pin.layer) return;
        const GridNode end{best,pin.x,pin.y};
        segments.push_back({pin,end,SegmentKind::PinStub});
        stub_ends_.insert(pin); stub_ends_.insert(end);
    }
};

}  // namespace f3dgr::timing
