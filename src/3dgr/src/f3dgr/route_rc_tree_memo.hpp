#pragma once

#include "route_rc_tree.hpp"
#include <cstring>
#include <memory>

namespace f3dgr::timing {

// Cache only trees whose construction required loop breaking. Ordinary trees
// are cheap and retaining a second copy of every routed net wastes memory.
// Keys compare actual inputs in their original order; no hash or route epoch
// is used as an equivalence proof. Cached trees precede merged-HBT loads and
// timing calibration, so a caller can freely modify its returned copy.
class RouteRcTreeMemo {
    static bool sameDouble(double a, double b) {
        return std::memcmp(&a, &b, sizeof(double)) == 0;
    }
    static bool sameDoubles(const std::vector<double>& a, const std::vector<double>& b) {
        return a.size() == b.size() &&
               (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
    }
    static bool sameTechnology(const RcTechnology& a, const RcTechnology& b) {
        if (a.layers.size() != b.layers.size() ||
            !sameDoubles(a.via_r_ohm, b.via_r_ohm) ||
            !sameDoubles(a.via_c_ff, b.via_c_ff) ||
            !sameDoubles(a.x_center_um, b.x_center_um) ||
            !sameDoubles(a.y_center_um, b.y_center_um) ||
            !sameDouble(a.hbt_r_ohm, b.hbt_r_ohm) ||
            !sameDouble(a.hbt_c_ff, b.hbt_c_ff)) return false;
        for (std::size_t i = 0; i < a.layers.size(); ++i)
            if (a.layers[i].die != b.layers[i].die ||
                !sameDouble(a.layers[i].r_ohm_per_um, b.layers[i].r_ohm_per_um) ||
                !sameDouble(a.layers[i].c_ff_per_um, b.layers[i].c_ff_per_um)) return false;
        return true;
    }
    struct Entry {
        std::vector<RouteSegment> segments;
        std::vector<RcPin> pins;
        double driver_r;
        bool break_loops;
        RouteRcTree tree;
        bool matches(const std::vector<RouteSegment>& s, const std::vector<RcPin>& p,
                     bool loops, double driver) const {
            if (break_loops != loops || !sameDouble(driver_r, driver) ||
                s.size() != segments.size() || p.size() != pins.size()) return false;
            for (std::size_t i = 0; i < s.size(); ++i)
                if (!(s[i].a == segments[i].a) || !(s[i].b == segments[i].b) ||
                    s[i].kind != segments[i].kind) return false;
            for (std::size_t i = 0; i < p.size(); ++i)
                if (!(p[i].node == pins[i].node) || p[i].driver != pins[i].driver ||
                    !sameDouble(p[i].cap_ff, pins[i].cap_ff)) return false;
            return true;
        }
    };
    RcTechnology technology_;
    bool technology_valid_ = false;
    std::vector<std::unique_ptr<Entry>> entries_;
public:
    void clear() {
        entries_.clear();
        technology_valid_ = false;
    }
    // Serial, before the parallel net loop. All workers then read the same
    // immutable technology snapshot and own distinct preallocated slots.
    void prepare(const RcTechnology& technology, std::size_t nets) {
        if (!technology_valid_ || !sameTechnology(technology_, technology)) {
            entries_.clear();
            technology_ = technology;
            technology_valid_ = true;
        }
        entries_.resize(nets);
    }
    RcTreeStatus build(std::size_t net,
                       const std::vector<RouteSegment>& segments, const std::vector<RcPin>& pins,
                       RouteRcTree& tree, bool break_loops, double driver_r, bool& reused) {
        auto& entry = entries_.at(net);
        reused = entry && entry->matches(segments, pins, break_loops, driver_r);
        if (reused) {
            tree = entry->tree;
            return RcTreeStatus::Ok;
        }
        const auto status = buildRouteRcTree(technology_, segments, pins, tree, break_loops, driver_r);
        if (status == RcTreeStatus::Ok && tree.loops_broken > 0)
            entry = std::make_unique<Entry>(Entry{segments, pins, driver_r, break_loops, tree});
        else
            entry.reset();
        return status;
    }
    std::size_t retainedTrees() const {
        return std::count_if(entries_.begin(), entries_.end(), [](const auto& p) { return bool(p); });
    }
};

} // namespace f3dgr::timing
