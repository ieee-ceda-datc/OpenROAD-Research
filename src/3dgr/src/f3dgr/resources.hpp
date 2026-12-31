// resources 模块：规范资源图、替换差分和走廊资源账本。
// 资源上下文持有派生 demand，并更新调用方借出的权威 demand；路由发布由调用方管理。
#include "initial_tree_seed.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#ifndef F3DGR_RESOURCES_HEADER_SEEN
#define F3DGR_RESOURCES_HEADER_SEEN

// The reporting value fragment must finish before its external model include.
#if !defined(F3DGR_MODEL_BUILD) && \
    !defined(F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_PART)
#define F3DGR_RESOURCES_EXTERNAL_INCLUDE
#define F3DGR_RESOURCES_NESTED_MODEL
#include "model.hpp"
#undef F3DGR_RESOURCES_NESTED_MODEL
#endif

#endif  // F3DGR_RESOURCES_HEADER_SEEN

// 外部 include 先完成 model.hpp，再在这里展开资源定义；model.hpp 内部
// include 则直接在已有依赖位置展开。这个顺序只解决头文件依赖，不改变运行时。
#if !defined(F3DGR_RESOURCES_BODY_EMITTED) && \
    !defined(F3DGR_RESOURCES_PART_1) && \
    !defined(F3DGR_RESOURCES_PART_2) && \
    !defined(F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_PART) && \
    !defined(F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_PART) && \
    !defined(F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_PART) && \
    !defined(F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_PART) && \
    !defined(F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_PART) && \
    !defined(F3DGR_RESOURCES_ROUTE_DELTA_GEOMETRY_PART) && \
    !defined(F3DGR_RESOURCES_P1_GCELL_OBJECTIVES_PART) && \
    !defined(F3DGR_RESOURCES_RSMT_SNAPSHOT_PREPARATION_PART) && \
    !defined(F3DGR_RESOURCES_RSMT_SNAPSHOT_OVERLAY_PART) && \
    !defined(F3DGR_RESOURCES_OPENROAD_WIRE_DEMAND_PART) && \
    !defined(F3DGR_RESOURCES_ACE_HISTORY_OBJECTIVES_PART) && \
    !defined(F3DGR_RESOURCES_ROUTE_IMPROVEMENT_PART) && \
    !defined(F3DGR_RESOURCES_PATH_DELTA_PART) && \
    (!defined(F3DGR_RESOURCES_NESTED_MODEL) || \
     defined(F3DGR_MODEL_BUILD))
#define F3DGR_RESOURCES_BODY_EMITTED
namespace f3dgr {
namespace canonical_net {

// 规范资源图是候选 route 的只读值表示。它不直接写全局 demand；资源
// replay 和提交仍由原 routing 模块负责，因此这里只保留表示层代码。

// These keys deliberately contain no route-slot or graph-edge identity.  A
// production adapter expands route pairs into physical resources before using
// this core, so two geometrically identical resources always compare equal.
enum class WireDirection : unsigned char {
    Horizontal = 0,
    Vertical = 1,
};

struct WireResourceKey {
    int layer = -1;
    WireDirection direction = WireDirection::Horizontal;
    int x = -1;
    int y = -1;

    bool operator<(const WireResourceKey& other) const {
        return std::tie(layer, direction, x, y) <
               std::tie(other.layer, other.direction, other.x, other.y);
    }

    bool operator==(const WireResourceKey& other) const {
        return layer == other.layer && direction == other.direction &&
               x == other.x && y == other.y;
    }
};

struct OrdinaryViaStepKey {
    // One same-die transition from lower_layer to lower_layer + 1.
    int lower_layer = -1;
    int x = -1;
    int y = -1;

    bool operator<(const OrdinaryViaStepKey& other) const {
        return std::tie(lower_layer, x, y) <
               std::tie(other.lower_layer, other.x, other.y);
    }

    bool operator==(const OrdinaryViaStepKey& other) const {
        return lower_layer == other.lower_layer && x == other.x &&
               y == other.y;
    }
};

struct HbtEndpoint {
    int layer = -1;
    int x = -1;
    int y = -1;

    bool operator<(const HbtEndpoint& other) const {
        return std::tie(layer, x, y) <
               std::tie(other.layer, other.x, other.y);
    }

    bool operator==(const HbtEndpoint& other) const {
        return layer == other.layer && x == other.x && y == other.y;
    }
};

struct HbtResourceKey {
    // first/second are stored in lexicographic order.  Keeping both endpoints
    // represents offset HBTs without assuming that their x/y coordinates are
    // equal.
    HbtEndpoint first;
    HbtEndpoint second;

    bool operator<(const HbtResourceKey& other) const {
        return std::tie(first.layer, first.x, first.y,
                        second.layer, second.x, second.y) <
               std::tie(other.first.layer, other.first.x, other.first.y,
                        other.second.layer, other.second.x, other.second.y);
    }

    bool operator==(const HbtResourceKey& other) const {
        return first == other.first && second == other.second;
    }
};

inline HbtResourceKey makeHbtResourceKey(HbtEndpoint first,
                                         HbtEndpoint second) {
    if (second < first) std::swap(first, second);
    return {first, second};
}

inline bool isValid(const WireResourceKey& key) {
    const bool valid_direction =
        key.direction == WireDirection::Horizontal ||
        key.direction == WireDirection::Vertical;
    return key.layer >= 0 && key.x >= 0 && key.y >= 0 && valid_direction;
}

inline bool isValid(const OrdinaryViaStepKey& key) {
    return key.lower_layer >= 0 && key.x >= 0 && key.y >= 0;
}

inline bool isValid(const HbtEndpoint& endpoint) {
    return endpoint.layer >= 0 && endpoint.x >= 0 && endpoint.y >= 0;
}

inline bool isValid(const HbtResourceKey& key) {
    return isValid(key.first) && isValid(key.second) &&
           key.first.layer != key.second.layer;
}

// Canonical resource image of one complete net (or of one composable scope of
// a net).  Demand overlap within the same net is a maximum, not a sum.  This is
// essential for NDR/typed demand and for shared trunks.  The rule is identical
// for wire, ordinary-via, and HBT resources.
class CanonicalNetResourceImage {
  public:
    using WireDemandMap = std::map<WireResourceKey, double>;
    using OrdinaryViaDemandMap = std::map<OrdinaryViaStepKey, double>;
    using HbtDemandMap = std::map<HbtResourceKey, double>;

    static CanonicalNetResourceImage invalid() {
        CanonicalNetResourceImage image;
        image.valid_ = false;
        return image;
    }

    bool addWire(const WireResourceKey& key, double demand) {
        if (!isValid(key) || !std::isfinite(demand) || demand < 0.0) {
            valid_ = false;
            return false;
        }
        if (demand == 0.0) return true;
        const auto inserted = wire_demand_.emplace(key, demand);
        if (!inserted.second)
            inserted.first->second = std::max(inserted.first->second, demand);
        return true;
    }

    bool addOrdinaryVia(const OrdinaryViaStepKey& key, double demand) {
        if (!isValid(key) || !std::isfinite(demand) || demand < 0.0) {
            valid_ = false;
            return false;
        }
        if (demand == 0.0) return true;
        const auto inserted = ordinary_via_demand_.emplace(key, demand);
        if (!inserted.second)
            inserted.first->second =
                std::max(inserted.first->second, demand);
        return true;
    }

    bool addHbt(const HbtResourceKey& input_key, double demand) {
        const HbtResourceKey key =
            makeHbtResourceKey(input_key.first, input_key.second);
        if (!isValid(key) || !std::isfinite(demand) || demand < 0.0) {
            valid_ = false;
            return false;
        }
        if (demand == 0.0) return true;
        const auto inserted = hbt_demand_.emplace(key, demand);
        if (!inserted.second)
            inserted.first->second =
                std::max(inserted.first->second, demand);
        return true;
    }

    bool mergeMaxFrom(const CanonicalNetResourceImage& other) {
        if (!valid_ || !other.valid_) {
            valid_ = false;
            return false;
        }
        for (const auto& entry : other.wire_demand_)
            if (!addWire(entry.first, entry.second)) return false;
        for (const auto& entry : other.ordinary_via_demand_)
            if (!addOrdinaryVia(entry.first, entry.second)) return false;
        for (const auto& entry : other.hbt_demand_)
            if (!addHbt(entry.first, entry.second)) return false;
        return true;
    }

    bool valid() const { return valid_; }

    const WireDemandMap& wireDemand() const { return wire_demand_; }
    const OrdinaryViaDemandMap& ordinaryViaDemand() const {
        return ordinary_via_demand_;
    }
    const HbtDemandMap& hbtDemand() const { return hbt_demand_; }

    double wireDemand(const WireResourceKey& key) const {
        const auto found = wire_demand_.find(key);
        return found == wire_demand_.end() ? 0.0 : found->second;
    }

    double ordinaryViaDemand(const OrdinaryViaStepKey& key) const {
        const auto found = ordinary_via_demand_.find(key);
        return found == ordinary_via_demand_.end() ? 0.0 : found->second;
    }

    double hbtDemand(const HbtResourceKey& key) const {
        const HbtResourceKey canonical =
            makeHbtResourceKey(key.first, key.second);
        const auto found = hbt_demand_.find(canonical);
        return found == hbt_demand_.end() ? 0.0 : found->second;
    }

    bool containsOrdinaryVia(const OrdinaryViaStepKey& key) const {
        return ordinary_via_demand_.find(key) != ordinary_via_demand_.end();
    }

    bool containsHbt(const HbtResourceKey& key) const {
        const HbtResourceKey canonical =
            makeHbtResourceKey(key.first, key.second);
        return hbt_demand_.find(canonical) != hbt_demand_.end();
    }

    bool operator==(const CanonicalNetResourceImage& other) const {
        return valid_ == other.valid_ && wire_demand_ == other.wire_demand_ &&
               ordinary_via_demand_ == other.ordinary_via_demand_ &&
               hbt_demand_ == other.hbt_demand_;
    }

  private:
    bool valid_ = true;
    WireDemandMap wire_demand_;
    OrdinaryViaDemandMap ordinary_via_demand_;
    HbtDemandMap hbt_demand_;
};

inline CanonicalNetResourceImage canonicalMaxUnion(
    const CanonicalNetResourceImage& lhs,
    const CanonicalNetResourceImage& rhs) {
    if (!lhs.valid() || !rhs.valid())
        return CanonicalNetResourceImage::invalid();
    CanonicalNetResourceImage result = lhs;
    for (const auto& entry : rhs.wireDemand())
        result.addWire(entry.first, entry.second);
    for (const auto& entry : rhs.ordinaryViaDemand())
        result.addOrdinaryVia(entry.first, entry.second);
    for (const auto& entry : rhs.hbtDemand())
        result.addHbt(entry.first, entry.second);
    return result;
}

inline CanonicalNetResourceImage canonicalMaxUnion(
    const std::vector<CanonicalNetResourceImage>& images) {
    CanonicalNetResourceImage result;
    for (const auto& image : images) {
        result = canonicalMaxUnion(result, image);
        if (!result.valid()) break;
    }
    return result;
}

struct ResourceDemandChange {
    double before = 0.0;
    double after = 0.0;

    double delta() const { return after - before; }

    bool operator==(const ResourceDemandChange& other) const {
        return before == other.before && after == other.after;
    }
};

namespace detail {

template <typename DemandMap, typename ChangeMap>
inline void buildDemandDifference(const DemandMap& before,
                                  const DemandMap& after,
                                  ChangeMap& changes) {
    auto before_resource = before.begin();
    auto after_resource = after.begin();
    while (before_resource != before.end() ||
           after_resource != after.end()) {
        if (after_resource == after.end() ||
            (before_resource != before.end() &&
             before_resource->first < after_resource->first)) {
            changes.emplace(
                before_resource->first,
                ResourceDemandChange{before_resource->second, 0.0});
            ++before_resource;
            continue;
        }
        if (before_resource == before.end() ||
            after_resource->first < before_resource->first) {
            changes.emplace(
                after_resource->first,
                ResourceDemandChange{0.0, after_resource->second});
            ++after_resource;
            continue;
        }
        if (before_resource->second != after_resource->second) {
            changes.emplace(
                before_resource->first,
                ResourceDemandChange{before_resource->second,
                                     after_resource->second});
        }
        ++before_resource;
        ++after_resource;
    }
}

}  // namespace detail

// Deterministically ordered after-minus-before changes.  Unchanged resources
// are omitted.
struct CanonicalNetResourceDifference {
    bool valid = false;
    std::map<WireResourceKey, ResourceDemandChange> wire_demand_changes;
    std::map<OrdinaryViaStepKey, ResourceDemandChange>
        ordinary_via_demand_changes;
    std::map<HbtResourceKey, ResourceDemandChange> hbt_demand_changes;

    bool empty() const {
        return valid && wire_demand_changes.empty() &&
               ordinary_via_demand_changes.empty() &&
               hbt_demand_changes.empty();
    }

    bool operator==(const CanonicalNetResourceDifference& other) const {
        return valid == other.valid &&
               wire_demand_changes == other.wire_demand_changes &&
               ordinary_via_demand_changes ==
                   other.ordinary_via_demand_changes &&
               hbt_demand_changes == other.hbt_demand_changes;
    }
};

inline CanonicalNetResourceDifference canonicalDifference(
    const CanonicalNetResourceImage& before,
    const CanonicalNetResourceImage& after) {
    CanonicalNetResourceDifference result;
    if (!before.valid() || !after.valid()) return result;
    result.valid = true;

    detail::buildDemandDifference(
        before.wireDemand(), after.wireDemand(),
        result.wire_demand_changes);
    detail::buildDemandDifference(
        before.ordinaryViaDemand(), after.ordinaryViaDemand(),
        result.ordinary_via_demand_changes);
    detail::buildDemandDifference(
        before.hbtDemand(), after.hbtDemand(),
        result.hbt_demand_changes);
    return result;
}

struct WholeNetReplacementImages {
    bool valid = false;
    CanonicalNetResourceImage before;
    CanonicalNetResourceImage after;
    CanonicalNetResourceDifference difference;
};

// Build complete before/after images before taking a difference.  In
// particular, a resource present in both retained and replaced_scope remains
// in `after` when replacement_scope omits it, so no false release is reported.
inline WholeNetReplacementImages composeWholeNetReplacement(
    const CanonicalNetResourceImage& retained,
    const CanonicalNetResourceImage& replaced_scope,
    const CanonicalNetResourceImage& replacement_scope) {
    WholeNetReplacementImages result;
    result.before = canonicalMaxUnion(retained, replaced_scope);
    result.after = canonicalMaxUnion(retained, replacement_scope);
    result.difference = canonicalDifference(result.before, result.after);
    result.valid = result.before.valid() && result.after.valid() &&
                   result.difference.valid;
    return result;
}

struct AuthoritativeWireResourceState {
    // demand is the global demand before replacement and therefore already
    // includes the complete `before` image of this net.
    double demand = 0.0;
    double capacity = 0.0;
    // Physical layer weight used by the Maze edge evaluator.  Pure contract
    // tests default to one; the production adapter supplies the authoritative
    // per-layer short cost.
    double maze_congestion_weight = 1.0;
};

using AuthoritativeWireResourceMap =
    std::map<WireResourceKey, AuthoritativeWireResourceState>;

enum class WholeNetTofError : unsigned char {
    None = 0,
    InvalidImage,
    MissingAuthoritativeResource,
    InvalidAuthoritativeResource,
    GlobalDemandDoesNotContainBeforeNet,
};

struct WholeNetReplacementTofDelta {
    WholeNetTofError error = WholeNetTofError::None;
    bool has_error_key = false;
    WireResourceKey error_key;
    std::size_t touched_wire_resources = 0;
    double wire_demand_delta = 0.0;
    double before_touched_total_overflow = 0.0;
    double after_touched_total_overflow = 0.0;
    // after minus before; a negative value is an improvement.
    double total_overflow_delta = 0.0;
    double positive_capacity_total_overflow_delta = 0.0;
    double zero_capacity_total_overflow_delta = 0.0;

    bool valid() const { return error == WholeNetTofError::None; }
};

namespace detail {

inline double containmentTolerance(double lhs, double rhs) {
    const double scale = std::max(1.0, std::max(std::fabs(lhs),
                                                std::fabs(rhs)));
    return 64.0 * std::numeric_limits<double>::epsilon() * scale;
}

}  // namespace detail

// Exact whole-net wire TOF delta on the authoritative global resource state.
// Via and HBT resources intentionally remain separate domains and do not enter
// FastRoute/OpenROAD wire overflow.
inline WholeNetReplacementTofDelta evaluateWholeNetReplacementTofDelta(
    const CanonicalNetResourceImage& before,
    const CanonicalNetResourceImage& after,
    const AuthoritativeWireResourceMap& authoritative) {
    WholeNetReplacementTofDelta result;
    const CanonicalNetResourceDifference difference =
        canonicalDifference(before, after);
    if (!difference.valid) {
        result.error = WholeNetTofError::InvalidImage;
        return result;
    }

    long double demand_delta_sum = 0.0L;
    long double before_overflow_sum = 0.0L;
    long double after_overflow_sum = 0.0L;
    long double total_overflow_delta_sum = 0.0L;
    long double positive_capacity_delta_sum = 0.0L;
    long double zero_capacity_delta_sum = 0.0L;
    for (const auto& entry : difference.wire_demand_changes) {
        const WireResourceKey& key = entry.first;
        const ResourceDemandChange& change = entry.second;
        const auto state = authoritative.find(key);
        if (state == authoritative.end()) {
            result.error = WholeNetTofError::MissingAuthoritativeResource;
            result.has_error_key = true;
            result.error_key = key;
            return result;
        }
        const double global_before = state->second.demand;
        const double capacity = state->second.capacity;
        if (!std::isfinite(global_before) || global_before < 0.0 ||
            !std::isfinite(capacity) || capacity < 0.0) {
            result.error = WholeNetTofError::InvalidAuthoritativeResource;
            result.has_error_key = true;
            result.error_key = key;
            return result;
        }
        const double tolerance =
            detail::containmentTolerance(global_before, change.before);
        if (global_before + tolerance < change.before) {
            result.error =
                WholeNetTofError::GlobalDemandDoesNotContainBeforeNet;
            result.has_error_key = true;
            result.error_key = key;
            return result;
        }
        double global_after =
            global_before - change.before + change.after;
        if (global_after < 0.0 && global_after >= -tolerance)
            global_after = 0.0;
        if (global_after < 0.0 || !std::isfinite(global_after)) {
            result.error =
                WholeNetTofError::GlobalDemandDoesNotContainBeforeNet;
            result.has_error_key = true;
            result.error_key = key;
            return result;
        }

        RoutingOfficialOverflowTerms before_terms;
        RoutingOfficialOverflowTerms after_terms;
        RoutingOfficialOverflowTerms overflow_delta_terms;
        if (!computeRoutingOfficialOverflowTerms(
                global_before, capacity, before_terms) ||
            !computeRoutingOfficialOverflowTerms(
                global_after, capacity, after_terms) ||
            !computeRoutingOfficialOverflowDelta(
                global_before, global_after - global_before, capacity,
                overflow_delta_terms, 0.001, tolerance)) {
            result.error =
                WholeNetTofError::InvalidAuthoritativeResource;
            result.has_error_key = true;
            result.error_key = key;
            return result;
        }
        const double before_overflow = before_terms.total();
        const double after_overflow = after_terms.total();
        const double overflow_delta = overflow_delta_terms.total();
        demand_delta_sum += static_cast<long double>(change.delta());
        before_overflow_sum += static_cast<long double>(before_overflow);
        after_overflow_sum += static_cast<long double>(after_overflow);
        total_overflow_delta_sum +=
            static_cast<long double>(overflow_delta);
        positive_capacity_delta_sum += static_cast<long double>(
            overflow_delta_terms.positive_capacity_excess);
        zero_capacity_delta_sum += static_cast<long double>(
            overflow_delta_terms.zero_capacity_excess);
    }

    result.touched_wire_resources = difference.wire_demand_changes.size();
    result.wire_demand_delta = static_cast<double>(demand_delta_sum);
    result.before_touched_total_overflow =
        static_cast<double>(before_overflow_sum);
    result.after_touched_total_overflow =
        static_cast<double>(after_overflow_sum);
    result.total_overflow_delta =
        static_cast<double>(total_overflow_delta_sum);
    result.positive_capacity_total_overflow_delta =
        static_cast<double>(positive_capacity_delta_sum);
    result.zero_capacity_total_overflow_delta =
        static_cast<double>(zero_capacity_delta_sum);
    return result;
}

inline WholeNetReplacementTofDelta evaluateWholeNetReplacementTofDelta(
    const WholeNetReplacementImages& replacement,
    const AuthoritativeWireResourceMap& authoritative) {
    if (!replacement.valid) {
        WholeNetReplacementTofDelta result;
        result.error = WholeNetTofError::InvalidImage;
        return result;
    }
    return evaluateWholeNetReplacementTofDelta(
        replacement.before, replacement.after, authoritative);
}

}  // namespace canonical_net
}  // namespace f3dgr



#endif  // F3DGR_RESOURCES_BODY_EMITTED

#if defined(F3DGR_RESOURCES_PART_1) || defined(F3DGR_RESOURCES_EXTERNAL_INCLUDE)
#ifndef F3DGR_RESOURCES_PHYSICAL_ACCESS_EMITTED
#define F3DGR_RESOURCES_PHYSICAL_ACCESS_EMITTED

namespace f3dgr {

// One authoritative routing edge as imported into a physical-layer scoring
// context.  Demand and capacity have deliberately separate semantics: a
// zero-capacity edge may still carry legacy demand that a repair pass must be
// able to rip up.  `has_positive_capacity` controls capacity aggregation and
// candidate generation; it must never control whether existing demand exists.
struct InitialRoutingEdgeResourceState {
    bool valid = false;
    bool has_positive_capacity = false;
    double demand = 0.0;
    double capacity = 0.0;
};

inline InitialRoutingEdgeResourceState classifyInitialRoutingEdgeResource(
    double demand,
    double capacity,
    double zero_capacity_tolerance = 0.001) {
    InitialRoutingEdgeResourceState state;
    if (!std::isfinite(demand) || demand < 0.0 ||
        !std::isfinite(capacity) || capacity < 0.0 ||
        !std::isfinite(zero_capacity_tolerance) ||
        zero_capacity_tolerance < 0.0)
        return state;
    state.valid = true;
    state.has_positive_capacity = capacity > zero_capacity_tolerance;
    state.demand = demand;
    state.capacity = capacity;
    return state;
}

// Official contest HBT term: only the part above 30% of the global HBT
// capacity contributes to the score.  This is an exact global-count hinge, not
// a local site-capacity rule and not ordinary GRT wire overflow.
// HBT free fraction (default 0.30 = Open3DBench contest rule).  User 10-20:
// the work is no longer tied to the contest, so the allowance is an
// experimental variable: MYGR_HBT_FREE_FRAC in (0,1]; 1.0 leaves only the
// physical limit (one HBT per bonding site).  Read once.
inline double routingHbtFreeFraction() {
    static const double f = [] {
        const char *e = std::getenv("MYGR_HBT_FREE_FRAC");
        const double v = e && *e ? std::atof(e) : 0.30;
        // M6: MYGR_SHARE_ONLY_DJ=1 drops the quota (one HBT per site only).
        const char *dj = std::getenv("MYGR_SHARE_ONLY_DJ");
        if (dj && std::atoi(dj) != 0) return 1.0;
        return v > 0.0 && v <= 1.0 ? v : 0.30;
    }();
    return f;
}

inline double routingHbtOfficialExcessUnits(double used_units,
                                            double total_capacity_units) {
    if (!std::isfinite(used_units) ||
        !std::isfinite(total_capacity_units))
        return std::numeric_limits<double>::infinity();
    if (total_capacity_units <= 0.0)
        return 0.0;
    const double threshold = std::floor(
        routingHbtFreeFraction() * std::max(0.0, total_capacity_units));
    return std::max(0.0, std::max(0.0, used_units) - threshold);
}

inline double routingHbtOfficialFreeThresholdUnits(
    double total_capacity_units) {
    if (!std::isfinite(total_capacity_units) ||
        total_capacity_units <= 0.0)
        return 0.0;
    return std::floor(routingHbtFreeFraction() * total_capacity_units);
}

inline double routingHbtOfficialExcessDelta(double used_before_units,
                                            double total_capacity_units,
                                            double signed_units_delta) {
    if (!std::isfinite(signed_units_delta))
        return std::numeric_limits<double>::infinity();
    const double before = routingHbtOfficialExcessUnits(
        used_before_units, total_capacity_units);
    const double after = routingHbtOfficialExcessUnits(
        used_before_units + signed_units_delta, total_capacity_units);
    return after - before;
}

// Ordinary vias have three separate meanings that must not be collapsed into
// one scalar: a transition count, CUGR-style landing-metal shadow on the lower
// and upper adjacent layers, and optional soft/DRT-risk proxies.  Delta fields
// are signed after-before deltas.  Site-count fields are audit-only
// observations about how many ordinary-via proxy sites the candidate touched.
struct OrdinaryViaTypedDelta {
    double via_count_delta = 0.0;
    double via_shadow_lower_delta = 0.0;
    double via_shadow_upper_delta = 0.0;
    double via_soft_capacity_delta = 0.0;
    double via_soft_linear_delta = 0.0;
    double via_soft_near_full_delta = 0.0;
    double via_soft_overflow_delta = 0.0;
    double via_soft_zero_proxy_delta = 0.0;
    double via_drt_proxy_delta = 0.0;
    bool via_count_available = false;
    bool via_shadow_lower_available = false;
    bool via_shadow_upper_available = false;
    bool via_soft_capacity_available = false;
    bool via_soft_linear_available = false;
    bool via_soft_near_full_available = false;
    bool via_soft_overflow_available = false;
    bool via_soft_zero_proxy_available = false;
    bool via_drt_proxy_available = false;
    int via_touched_sites = 0;
    int via_added_sites = 0;
    int via_released_sites = 0;
    bool via_site_counts_available = false;

    double shadow_delta() const {
        return (via_shadow_lower_available ? via_shadow_lower_delta : 0.0) +
               (via_shadow_upper_available ? via_shadow_upper_delta : 0.0);
    }

    double soft_proxy_delta() const {
        return (via_soft_capacity_available ? via_soft_capacity_delta : 0.0) +
               (via_drt_proxy_available ? via_drt_proxy_delta : 0.0);
    }
};

// A multi-layer ordinary-via stack blocks a fixed fraction of one routing
// track on every strict interior metal layer.  The outer layers keep the
// technology-derived landing-shadow model below; an adjacent-layer via has no
// strict interior layer and therefore emits nothing here.
static constexpr double kOrdinaryViaStackInteriorTrackFraction = 0.5;

template <typename Emit>
inline bool visitOrdinaryViaStackInteriorLayers(
    int layer0,
    int layer1,
    double demand_factor,
    Emit emit) {
    if (layer0 < 0 || layer1 < 0 || layer0 == layer1 ||
        !std::isfinite(demand_factor))
        return false;
    if (std::fabs(demand_factor) <= 1e-12) return true;
    const int lower = std::min(layer0, layer1);
    const int upper = std::max(layer0, layer1);
    const double track_demand =
        kOrdinaryViaStackInteriorTrackFraction * demand_factor;
    for (int layer = lower + 1; layer < upper; ++layer)
        if (!emit(layer, track_demand)) return false;
    return true;
}

// HBT opportunity cost is a typed audit view, not a standalone HBT-use reward.
// It may collect measurable side effects of an HBT-based replacement, but each
// component keeps its own source and availability.  The aggregate below is
// logging/ranking-neutral unless a stage policy explicitly opts into a
// calibrated use.
struct HbtOpportunityTypedDelta {
    double access_wire_delta = 0.0;
    double ordinary_via_shadow_delta = 0.0;
    double ordinary_via_soft_delta = 0.0;
    double site_scarcity_delta = 0.0;
    double timing_delta = 0.0;
    double drt_proxy_delta = 0.0;
    bool access_wire_available = false;
    bool ordinary_via_shadow_available = false;
    bool ordinary_via_soft_available = false;
    bool site_scarcity_available = false;
    bool timing_available = false;
    bool drt_proxy_available = false;

    bool available() const {
        return access_wire_available || ordinary_via_shadow_available ||
               ordinary_via_soft_available || site_scarcity_available ||
               timing_available || drt_proxy_available;
    }

    double available_soft_delta() const {
        return (access_wire_available ? access_wire_delta : 0.0) +
               (ordinary_via_shadow_available
                    ? ordinary_via_shadow_delta : 0.0) +
               (ordinary_via_soft_available ? ordinary_via_soft_delta : 0.0) +
               (site_scarcity_available ? site_scarcity_delta : 0.0) +
               (timing_available ? timing_delta : 0.0) +
               (drt_proxy_available ? drt_proxy_delta : 0.0);
    }

    void add_ordinary_via_pressure(const OrdinaryViaTypedDelta& via) {
        if (via.via_shadow_lower_available || via.via_shadow_upper_available) {
            ordinary_via_shadow_delta = via.shadow_delta();
            ordinary_via_shadow_available = true;
        }
        if (via.via_soft_capacity_available) {
            ordinary_via_soft_delta = via.via_soft_capacity_delta;
            ordinary_via_soft_available = true;
        }
        if (via.via_drt_proxy_available) {
            drt_proxy_delta = via.via_drt_proxy_delta;
            drt_proxy_available = true;
        }
    }
};

// Dependency-injected CUGR-style ordinary-via landing shadow primitive.  The
// production grid wrapper supplies layer direction, neighboring edge lengths,
// and coordinate-to-ID mapping; unit tests can exercise the same formula
// without constructing a full routing database.  The emitted value is the
// signed extra wire demand applied to each neighboring preferred-direction
// edge.
template <typename Emit>
inline bool visitOrdinaryViaLandingShadowByLengths(
    int coord,
    int limit,
    double lower_edge_length_microns,
    double upper_edge_length_microns,
    double min_length_microns,
    double demand_factor,
    Emit emit) {
    if (std::fabs(demand_factor) <= 1e-12) return true;
    if (coord < 0 || coord >= limit || limit <= 0) return false;

    const double lower_len =
        coord > 0 ? lower_edge_length_microns : 0.0;
    const double upper_len =
        coord < limit - 1 ? upper_edge_length_microns : 0.0;
    const double total_len = lower_len + upper_len;
    if (total_len <= 0.0) return false;
    if (!std::isfinite(min_length_microns) || min_length_microns <= 0.0)
        return true;

    const double shadow_demand =
        demand_factor * min_length_microns / total_len;
    bool emitted = false;
    auto emit_if_present = [&] (int edge_coord, double edge_len) -> bool {
        if (edge_len <= 0.0) return true;
        if (edge_coord < 0 || edge_coord >= limit) return false;
        if (!emit(edge_coord, shadow_demand)) return false;
        emitted = true;
        return true;
    };
    if (!emit_if_present(coord - 1, lower_len)) return false;
    if (!emit_if_present(coord, upper_len)) return false;
    return emitted;
}

}  // namespace f3dgr



#endif  // F3DGR_RESOURCES_PHYSICAL_ACCESS_EMITTED
#endif  // F3DGR_RESOURCES_PART_1 || F3DGR_RESOURCES_EXTERNAL_INCLUDE

#if defined(F3DGR_RESOURCES_PART_2)
#ifndef F3DGR_RESOURCES_ROUTING_PER_DIE_EMITTED
#define F3DGR_RESOURCES_ROUTING_PER_DIE_EMITTED
// Corridor resource values and per-instance ledger; runtime ownership stays
// with the routing caller. Definitions precede per-die overflow as before.
#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr {

enum class CorridorOrientation : unsigned char {
    CrossX = 0,
    CrossY = 1,
};

// A corridor is a coarse-tile boundary, not a tile.  The orthogonal span keeps
// independent openings on the same long boundary from being collapsed into a
// single artificial bottleneck.
struct CorridorKey {
    int die = -1;
    CorridorOrientation orientation = CorridorOrientation::CrossX;
    int boundary = -1;
    int orthogonal_span = -1;

    friend bool operator<(const CorridorKey& lhs, const CorridorKey& rhs) {
        return std::tie(lhs.die, lhs.orientation, lhs.boundary,
                        lhs.orthogonal_span) <
               std::tie(rhs.die, rhs.orientation, rhs.boundary,
                        rhs.orthogonal_span);
    }

    friend bool operator==(const CorridorKey& lhs, const CorridorKey& rhs) {
        return lhs.die == rhs.die && lhs.orientation == rhs.orientation &&
               lhs.boundary == rhs.boundary &&
               lhs.orthogonal_span == rhs.orthogonal_span;
    }
};

inline bool corridorKeyForUnitStep(int die,
                                   int x0,
                                   int y0,
                                   int x1,
                                   int y1,
                                   int tile_size,
                                   CorridorKey& key) {
    if (die < 0 || tile_size <= 0 ||
        std::abs(x0 - x1) + std::abs(y0 - y1) != 1) {
        return false;
    }
    if (x0 != x1) {
        const int edge_hi = std::max(x0, x1);
        if (edge_hi <= 0 || edge_hi % tile_size != 0) return false;
        key = {die, CorridorOrientation::CrossX, edge_hi / tile_size,
               std::min(y0, y1) / tile_size};
        return true;
    }
    const int edge_hi = std::max(y0, y1);
    if (edge_hi <= 0 || edge_hi % tile_size != 0) return false;
    key = {die, CorridorOrientation::CrossY, edge_hi / tile_size,
           std::min(x0, x1) / tile_size};
    return true;
}

struct CorridorResourceState {
    double demand = 0.0;
    double capacity = 0.0;
    double history_price = 0.0;
};

struct CorridorResourceSample {
    CorridorKey key;
    double demand = 0.0;
    double capacity = 0.0;
};

class CorridorResourceLedger {
public:
    void rebuild(const std::vector<CorridorResourceSample>& samples) {
        std::map<CorridorKey, double> previous_history;
        for (const auto& entry : states_) {
            previous_history[entry.first] = entry.second.history_price;
        }
        states_.clear();
        for (const auto& sample : samples) {
            auto& state = states_[sample.key];
            state.demand += std::max(0.0, sample.demand);
            state.capacity += std::max(0.0, sample.capacity);
        }
        for (auto& entry : states_) {
            const auto history = previous_history.find(entry.first);
            if (history != previous_history.end()) {
                entry.second.history_price = history->second;
            }
        }
    }

    const CorridorResourceState* find(const CorridorKey& key) const {
        const auto it = states_.find(key);
        return it == states_.end() ? nullptr : &it->second;
    }

    CorridorResourceState* find(const CorridorKey& key) {
        const auto it = states_.find(key);
        return it == states_.end() ? nullptr : &it->second;
    }

    double marginalCost(const CorridorKey& key, double delta) const {
        const CorridorResourceState* state = find(key);
        if (state == nullptr) return delta > 0.0 ? 1.0e7 * delta : 0.0;
        const double before = std::max(0.0, state->demand);
        const double after = std::max(0.0, before + delta);
        return resourceCost(*state, after) - resourceCost(*state, before);
    }

    bool canApply(const CorridorKey& key,
                  double delta,
                  double tolerance = 1.0e-9) const {
        const CorridorResourceState* state = find(key);
        if (state == nullptr || !std::isfinite(delta)) return false;
        const double after = state->demand + delta;
        // Corridor capacity is an aggregate congestion price, not routing
        // legality.  A signed transaction is applicable whenever it keeps the
        // authoritative demand non-negative; aggregate quality is checked by
        // the routing evaluator before publication.
        return std::isfinite(after) && after >= -tolerance;
    }

    bool apply(const CorridorKey& key,
               double delta,
               double tolerance = 1.0e-9) {
        CorridorResourceState* state = find(key);
        if (state == nullptr || !std::isfinite(delta) ||
            !std::isfinite(state->demand + delta) ||
            state->demand + delta < -tolerance) {
            return false;
        }
        state->demand = std::max(0.0, state->demand + delta);
        return true;
    }

    void updateHistory(double decay = 0.90,
                       double overflow_weight = 8.0,
                       double near_full_weight = 2.0) {
        decay = std::max(0.0, std::min(1.0, decay));
        for (auto& entry : states_) {
            CorridorResourceState& state = entry.second;
            const double cap = std::max(0.0, state.capacity);
            const double demand = std::max(0.0, state.demand);
            double pressure = 0.0;
            if (cap <= 1.0e-12) {
                pressure = demand > 0.0 ? overflow_weight * demand : 0.0;
            } else {
                const double utilization = demand / cap;
                pressure = overflow_weight * std::max(0.0, demand - cap) +
                           near_full_weight *
                               std::max(0.0, utilization - 0.80);
            }
            state.history_price =
                std::max(0.0, decay * state.history_price + pressure);
        }
    }

    std::vector<std::pair<CorridorKey, double>> normalizedDeltas(
        std::vector<std::pair<CorridorKey, double>> deltas) const {
        std::sort(deltas.begin(), deltas.end(),
                  [](const auto& lhs, const auto& rhs) {
                      return lhs.first < rhs.first;
                  });
        std::vector<std::pair<CorridorKey, double>> out;
        for (const auto& entry : deltas) {
            if (!out.empty() && out.back().first == entry.first) {
                out.back().second += entry.second;
            } else {
                out.push_back(entry);
            }
        }
        out.erase(std::remove_if(out.begin(), out.end(), [](const auto& entry) {
                      return std::abs(entry.second) <= 1.0e-12;
                  }),
                  out.end());
        return out;
    }

    double deltaCost(
        std::vector<std::pair<CorridorKey, double>> deltas) const {
        deltas = normalizedDeltas(std::move(deltas));
        double result = 0.0;
        for (const auto& entry : deltas) {
            result += marginalCost(entry.first, entry.second);
        }
        return result;
    }

    const std::map<CorridorKey, CorridorResourceState>& states() const {
        return states_;
    }

private:
    static double resourceCost(const CorridorResourceState& state,
                               double demand) {
        const double cap = std::max(0.0, state.capacity);
        demand = std::max(0.0, demand);
        if (cap <= 1.0e-12) return demand > 0.0 ? 1.0e7 * demand : 0.0;
        const double utilization = demand / cap;
        const double near_full = std::max(0.0, utilization - 0.80);
        const double overflow = std::max(0.0, demand - cap);
        return 20.0 * near_full * near_full + 1000.0 * overflow +
               state.history_price * demand;
    }

    std::map<CorridorKey, CorridorResourceState> states_;
};

}  // namespace f3dgr

namespace f3dgr {

// One authoritative wire edge in the routing resource graph.  `die` is only
// interpreted for routable edges: deliberately unroutable placeholders carry
// neither official demand nor overflow and are ignored as a whole.
struct RoutingOfficialEdgeState {
    bool routable = false;
    int die = -1;
    double demand = 0.0;
    double capacity = 0.0;
};

namespace routing_per_die_detail {

inline bool validTolerance(double tolerance) {
    return std::isfinite(tolerance) && tolerance >= 0.0;
}

inline bool finiteTerms(const RoutingOfficialOverflowTerms& terms) {
    return std::isfinite(terms.positive_capacity_excess) &&
           std::isfinite(terms.zero_capacity_excess) &&
           std::isfinite(terms.total());
}

inline bool nonnegativeTerms(const RoutingOfficialOverflowTerms& terms,
                             double tolerance) {
    return terms.positive_capacity_excess >= -tolerance &&
           terms.zero_capacity_excess >= -tolerance &&
           terms.total() >= -tolerance;
}

inline bool nearlyEqual(double lhs, double rhs, double tolerance) {
    if (!validTolerance(tolerance) || !std::isfinite(lhs) ||
        !std::isfinite(rhs))
        return false;
    const double scale =
        std::max(1.0, std::max(std::fabs(lhs), std::fabs(rhs)));
    return std::fabs(lhs - rhs) <= tolerance * scale;
}

inline bool validRoutableEdge(const RoutingOfficialEdgeState& edge,
                              int die_count) {
    return edge.die >= 0 && edge.die < die_count &&
           std::isfinite(edge.demand) && edge.demand >= 0.0 &&
           std::isfinite(edge.capacity) && edge.capacity >= 0.0;
}

inline double nonnegativeReplayTolerance(double before, double delta) {
    const double scale =
        std::max(1.0, std::max(std::fabs(before), std::fabs(delta)));
    return 64.0 * std::numeric_limits<double>::epsilon() * scale;
}

inline bool accumulateTerms(const RoutingOfficialOverflowTerms& add,
                            RoutingOfficialOverflowTerms& destination) {
    destination.positive_capacity_excess +=
        add.positive_capacity_excess;
    destination.zero_capacity_excess += add.zero_capacity_excess;
    return finiteTerms(destination);
}

inline bool termsClose(const std::vector<RoutingOfficialOverflowTerms>& by_die,
                       const RoutingOfficialOverflowTerms& global,
                       double tolerance) {
    if (!validTolerance(tolerance) || !finiteTerms(global)) return false;

    long double positive_sum = 0.0L;
    long double zero_sum = 0.0L;
    for (const RoutingOfficialOverflowTerms& terms : by_die) {
        if (!finiteTerms(terms)) return false;
        positive_sum +=
            static_cast<long double>(terms.positive_capacity_excess);
        zero_sum += static_cast<long double>(terms.zero_capacity_excess);
    }
    const double positive = static_cast<double>(positive_sum);
    const double zero = static_cast<double>(zero_sum);
    const double total = static_cast<double>(positive_sum + zero_sum);
    return nearlyEqual(positive, global.positive_capacity_excess, tolerance) &&
           nearlyEqual(zero, global.zero_capacity_excess, tolerance) &&
           nearlyEqual(total, global.total(), tolerance);
}

}  // namespace routing_per_die_detail

// Fail-closed edge primitive.  On false, `out` is reset and must not be used as
// a partial score.
inline bool computeRoutingOfficialOverflowTerms(
    double demand,
    double capacity,
    RoutingOfficialOverflowTerms& out,
    double zero_capacity_tolerance = 0.001) {
    out = RoutingOfficialOverflowTerms{};
    if (!std::isfinite(demand) || demand < 0.0 ||
        !std::isfinite(capacity) || capacity < 0.0 ||
        !routing_per_die_detail::validTolerance(zero_capacity_tolerance))
        return false;

    const double overflow = std::max(0.0, demand - capacity);
    if (!std::isfinite(overflow)) return false;
    if (capacity > zero_capacity_tolerance)
        out.positive_capacity_excess = overflow;
    else
        out.zero_capacity_excess = overflow;
    return true;
}

// Exact signed change of the same official edge formula.  Candidate evaluators
// use this entry point instead of reimplementing the overflow hinge locally.
// `out_delta` is a signed before/after difference, so either reporting
// partition may be negative.
inline bool computeRoutingOfficialOverflowDelta(
    double before_demand,
    double signed_demand_delta,
    double capacity,
    RoutingOfficialOverflowTerms& out_delta,
    double zero_capacity_tolerance = 0.001,
    double negative_demand_tolerance = 0.0) {
    out_delta = RoutingOfficialOverflowTerms{};
    if (!std::isfinite(before_demand) || before_demand < 0.0 ||
        !std::isfinite(signed_demand_delta) ||
        !std::isfinite(capacity) || capacity < 0.0 ||
        !routing_per_die_detail::validTolerance(zero_capacity_tolerance) ||
        !routing_per_die_detail::validTolerance(negative_demand_tolerance))
        return false;

    double after_demand = before_demand + signed_demand_delta;
    if (!std::isfinite(after_demand)) return false;
    const double replay_tolerance = std::max(
        negative_demand_tolerance,
        routing_per_die_detail::nonnegativeReplayTolerance(
            before_demand, signed_demand_delta));
    if (after_demand < -replay_tolerance) return false;
    if (after_demand < 0.0) after_demand = 0.0;

    RoutingOfficialOverflowTerms before_terms;
    RoutingOfficialOverflowTerms after_terms;
    if (!computeRoutingOfficialOverflowTerms(
            before_demand, capacity, before_terms,
            zero_capacity_tolerance) ||
        !computeRoutingOfficialOverflowTerms(
            after_demand, capacity, after_terms,
            zero_capacity_tolerance))
        return false;

    out_delta.positive_capacity_excess =
        after_terms.positive_capacity_excess -
        before_terms.positive_capacity_excess;
    out_delta.zero_capacity_excess =
        after_terms.zero_capacity_excess -
        before_terms.zero_capacity_excess;
    return routing_per_die_detail::finiteTerms(out_delta);
}

struct RoutingPerDieOverflowSnapshot {
    bool valid = false;
    std::vector<RoutingOfficialOverflowTerms> by_die;
    RoutingOfficialOverflowTerms global;

    bool closes(double tolerance = 1.0e-9) const {
        if (!valid || by_die.empty() ||
            !routing_per_die_detail::validTolerance(tolerance) ||
            !routing_per_die_detail::nonnegativeTerms(global, tolerance))
            return false;
        for (const RoutingOfficialOverflowTerms& terms : by_die) {
            if (!routing_per_die_detail::nonnegativeTerms(terms, tolerance))
                return false;
        }
        return routing_per_die_detail::termsClose(by_die, global, tolerance);
    }
};

struct RoutingPerDieOverflowDelta {
    bool valid = false;
    std::vector<RoutingOfficialOverflowTerms> by_die;
    RoutingOfficialOverflowTerms global;

    bool closes(double tolerance = 1.0e-9) const {
        return valid && !by_die.empty() &&
               routing_per_die_detail::termsClose(
                   by_die, global, tolerance);
    }
};

inline RoutingPerDieOverflowSnapshot computeRoutingPerDieOverflowSnapshot(
    const std::vector<RoutingOfficialEdgeState>& edges,
    int die_count,
    double zero_capacity_tolerance = 0.001) {
    if (die_count <= 0 ||
        !routing_per_die_detail::validTolerance(zero_capacity_tolerance))
        return RoutingPerDieOverflowSnapshot{};

    RoutingPerDieOverflowSnapshot result;
    result.by_die.resize(static_cast<std::size_t>(die_count));
    for (const RoutingOfficialEdgeState& edge : edges) {
        if (!edge.routable) continue;
        if (!routing_per_die_detail::validRoutableEdge(edge, die_count))
            return RoutingPerDieOverflowSnapshot{};

        RoutingOfficialOverflowTerms terms;
        if (!computeRoutingOfficialOverflowTerms(
                edge.demand, edge.capacity, terms,
                zero_capacity_tolerance) ||
            !routing_per_die_detail::accumulateTerms(
                terms, result.by_die[static_cast<std::size_t>(edge.die)]) ||
            !routing_per_die_detail::accumulateTerms(terms, result.global))
            return RoutingPerDieOverflowSnapshot{};
    }

    result.valid = true;
    if (!result.closes()) return RoutingPerDieOverflowSnapshot{};
    return result;
}

// Exact signed TOF delta obtained by replaying each edge before and after the
// demand change.  This deliberately does not linearize the overflow hinge.
inline RoutingPerDieOverflowDelta computeRoutingPerDieOverflowDelta(
    const std::vector<RoutingOfficialEdgeState>& before_edges,
    const std::vector<double>& signed_demand_deltas,
    int die_count,
    double zero_capacity_tolerance = 0.001,
    double negative_demand_tolerance = 0.0) {
    if (die_count <= 0 || before_edges.size() != signed_demand_deltas.size() ||
        !routing_per_die_detail::validTolerance(zero_capacity_tolerance) ||
        !routing_per_die_detail::validTolerance(negative_demand_tolerance))
        return RoutingPerDieOverflowDelta{};

    RoutingPerDieOverflowDelta result;
    result.by_die.resize(static_cast<std::size_t>(die_count));
    for (std::size_t edge_index = 0; edge_index < before_edges.size();
         ++edge_index) {
        const RoutingOfficialEdgeState& before_edge = before_edges[edge_index];
        if (!before_edge.routable) continue;
        const double demand_delta = signed_demand_deltas[edge_index];
        if (!routing_per_die_detail::validRoutableEdge(
                before_edge, die_count) ||
            !std::isfinite(demand_delta))
            return RoutingPerDieOverflowDelta{};

        RoutingOfficialOverflowTerms delta_terms;
        if (!computeRoutingOfficialOverflowDelta(
                before_edge.demand, demand_delta, before_edge.capacity,
                delta_terms, zero_capacity_tolerance,
                negative_demand_tolerance) ||
            !routing_per_die_detail::accumulateTerms(
                delta_terms,
                result.by_die[static_cast<std::size_t>(before_edge.die)]) ||
            !routing_per_die_detail::accumulateTerms(
                delta_terms, result.global))
            return RoutingPerDieOverflowDelta{};
    }

    result.valid = true;
    if (!result.closes()) return RoutingPerDieOverflowDelta{};
    return result;
}

}  // namespace f3dgr


#endif  // F3DGR_RESOURCES_ROUTING_PER_DIE_EMITTED
#endif  // F3DGR_RESOURCES_PART_2

// 适配器实现依赖 graph/routedb 的运行时符号，因此在聚合 model 中必须
// 等到旧实现原本所在的边界再展开。独立契约测试可显式请求该部分，并
// 在 include 前提供最小 stub，保持旧测试的隔离语义。
#if defined(F3DGR_RESOURCES_ADAPTER_PART) || \
    defined(F3DGR_RESOURCES_STANDALONE_ADAPTER)
#ifndef F3DGR_RESOURCES_ADAPTER_EMITTED
#define F3DGR_RESOURCES_ADAPTER_EMITTED
namespace graph {

struct CanonicalNetResourceImageBuildStatsCpu {
    unsigned long long input_pairs = 0;
    unsigned long long wire_steps = 0;
    unsigned long long ordinary_via_steps = 0;
    unsigned long long hbt_steps = 0;
    unsigned long long canonical_wire_resources = 0;
    unsigned long long canonical_ordinary_via_resources = 0;
    unsigned long long canonical_hbt_resources = 0;
};

// Build only the FastRoute/OpenROAD wire image of one complete net route.
// Cross-layer pairs are deliberately validated and then ignored here: HBT and
// ordinary-via legality/capacity have their own exact resource evaluators,
// while GRT TOF is defined only on same-layer preferred-direction wire edges.
// Keeping this adapter wire-only also lets a not-yet-committed paired-HBT
// realization receive an exact TOF score before backend HBT publication.
static inline bool build_canonical_net_wire_image_from_pairs_cpu(
    const std::vector<std::pair<int, int>> &pairs,
    int net_id,
    f3dgr::canonical_net::CanonicalNetResourceImage &image) {
    using f3dgr::canonical_net::CanonicalNetResourceImage;
    using f3dgr::canonical_net::WireDirection;
    using f3dgr::canonical_net::WireResourceKey;

    image = CanonicalNetResourceImage::invalid();
    if (net_id < 0 || net_id >= NET_NUM ||
        net_id >= static_cast<int>(nets.size()))
        return false;

    CanonicalNetResourceImage built_image;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    for (const auto &pair : pairs) {
        const int p0 = pair.first;
        const int p1 = pair.second;
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
            p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(p0, p1))
            return false;
        if (p0 == p1) continue;
        const GridCoord a = IDX_decode(p0);
        const GridCoord b = IDX_decode(p1);
        if (a.l != b.l) continue;
        if ((a.x != b.x && a.y != b.y) ||
            (a.x == b.x && a.y == b.y))
            return false;
        const int direction = a.x != b.x ? 0 : 1;
        if (full_stack_layer_dir_cpu(a.l) != direction) return false;
        const double demand_factor = static_cast<double>(
            route_pair_openroad_demand_factor_cpu(net_id, p0, p1, 1));
        if (!(demand_factor > 0.0) || !std::isfinite(demand_factor))
            return false;

        auto add_wire = [&](int x, int y) {
            if (!IDX_in_bounds(a.l, x, y)) return false;
            const int idx = IDX(a.l, x, y);
            if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                !cache.routable[static_cast<std::size_t>(idx)])
                return false;
            return built_image.addWire(
                WireResourceKey{
                    a.l,
                    direction == 0 ? WireDirection::Horizontal
                                   : WireDirection::Vertical,
                    x,
                    y},
                demand_factor);
        };
        if (direction == 0) {
            for (int x = std::min(a.x, b.x);
                 x < std::max(a.x, b.x); ++x)
                if (!add_wire(x, a.y)) return false;
        } else {
            for (int y = std::min(a.y, b.y);
                 y < std::max(a.y, b.y); ++y)
                if (!add_wire(a.x, y)) return false;
        }
    }
    if (!built_image.valid()) return false;
    image = std::move(built_image);
    return true;
}

// Expand one complete serialized net after-image into the same physical
// resource identities used by the authoritative routing ledgers.  Same-net
// overlap is canonicalized by CanonicalNetResourceImage; callers must never
// subtract route slots independently when evaluating a whole-net replacement.
static inline bool
build_canonical_net_resource_image_from_serialized_pairs_cpu(
    const std::vector<std::pair<int, int>> &pairs,
    const std::vector<unsigned char> &demand_factors,
    int net_id,
    f3dgr::canonical_net::CanonicalNetResourceImage &image,
    CanonicalNetResourceImageBuildStatsCpu *stats_out = nullptr) {
    using f3dgr::canonical_net::CanonicalNetResourceImage;
    using f3dgr::canonical_net::HbtEndpoint;
    using f3dgr::canonical_net::OrdinaryViaStepKey;
    using f3dgr::canonical_net::WireDirection;
    using f3dgr::canonical_net::WireResourceKey;

    // Build transactionally.  A false return must never expose a valid partial
    // image assembled from the prefix of `pairs`: whole-net replacement callers
    // are only allowed to consume a complete canonical after-image.
    image = CanonicalNetResourceImage::invalid();
    if (stats_out != nullptr) *stats_out = {};
    CanonicalNetResourceImage built_image;
    CanonicalNetResourceImageBuildStatsCpu stats;
    if (net_id < 0 || net_id >= NET_NUM ||
        pairs.size() != demand_factors.size() ||
        net_id >= static_cast<int>(nets.size()))
        return false;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    for (std::size_t pair_index = 0;
         pair_index < pairs.size(); ++pair_index) {
        const auto &pair = pairs[pair_index];
        stats.input_pairs++;
        const int p0 = pair.first;
        const int p1 = pair.second;
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
            p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(p0, p1))
            return false;
        if (p0 == p1) continue;
        const GridCoord a = IDX_decode(p0);
        const GridCoord b = IDX_decode(p1);
        // This builder audits the route stream that will actually be
        // serialized.  Consume its stored demand factor verbatim instead of
        // recomputing the current per-layer value: a stale slot factor must
        // remain visible as a closure mismatch, not be silently repaired.
        const double demand_factor =
            static_cast<double>(demand_factors[pair_index]);
        if (!(demand_factor > 0.0) || !std::isfinite(demand_factor))
            return false;

        if (a.l == b.l) {
            if ((a.x != b.x && a.y != b.y) ||
                (a.x == b.x && a.y == b.y))
                return false;
            const int direction = a.x != b.x ? 0 : 1;
            if (full_stack_layer_dir_cpu(a.l) != direction)
                return false;
            auto add_wire = [&](int x, int y) {
                if (!IDX_in_bounds(a.l, x, y)) return false;
                const int idx = IDX(a.l, x, y);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    !cache.routable[static_cast<std::size_t>(idx)])
                    return false;
                WireResourceKey key;
                key.layer = a.l;
                key.direction = direction == 0
                    ? WireDirection::Horizontal
                    : WireDirection::Vertical;
                key.x = x;
                key.y = y;
                if (!built_image.addWire(key, demand_factor)) return false;
                stats.wire_steps++;
                return true;
            };
            if (direction == 0) {
                for (int x = std::min(a.x, b.x);
                     x < std::max(a.x, b.x); ++x)
                    if (!add_wire(x, a.y)) return false;
            } else {
                for (int y = std::min(a.y, b.y);
                     y < std::max(a.y, b.y); ++y)
                    if (!add_wire(a.x, y)) return false;
            }
            continue;
        }

        // An offset cross-die pair is one physical HBT connector.  A
        // same-coordinate layer interval is different: it may contain
        // ordinary-via steps on either side of one or more die boundaries and
        // must be decomposed exactly like the authoritative route rebuild.
        if (a.x != b.x || a.y != b.y) {
            if (!canonical_route_graph_hbt_pair_cpu(net_id, p0, p1))
                return false;
            if (!built_image.addHbt(
                    f3dgr::canonical_net::makeHbtResourceKey(
                        HbtEndpoint{a.l, a.x, a.y},
                        HbtEndpoint{b.l, b.x, b.y}),
                    demand_factor))
                return false;
            stats.hbt_steps++;
            continue;
        }
        if (!isLegalLayerIntervalUnified(std::min(a.l, b.l),
                                         std::max(a.l, b.l)))
            return false;
        const int lo = std::min(a.l, b.l);
        const int hi = std::max(a.l, b.l);
        // Match authoritative rebuild legality before emitting any part of a
        // long same-coordinate interval.  In paired-assignment mode each die
        // boundary must belong to this net (unless backend reselection owns
        // the decision); accepting the individual geometries alone would
        // otherwise manufacture an HBT that the committed route rejects.
        if (!pairedHBTSameCoordIntervalPermittedForNet(
                net_id, lo, hi, a.x, a.y))
            return false;
        for (int layer = lo; layer < hi; ++layer) {
            if (isDieCrossingAdjacent(layer, layer + 1)) {
                const int lower = IDX(layer, a.x, a.y);
                const int upper = IDX(layer + 1, a.x, a.y);
                if (!canonical_route_graph_hbt_pair_cpu(
                        net_id, lower, upper) ||
                    !built_image.addHbt(
                        f3dgr::canonical_net::makeHbtResourceKey(
                            HbtEndpoint{layer, a.x, a.y},
                            HbtEndpoint{layer + 1, a.x, a.y}),
                        demand_factor))
                    return false;
                stats.hbt_steps++;
                continue;
            }
            if (ordinary_via_resource_index_cpu(layer, a.x, a.y) < 0 ||
                !built_image.addOrdinaryVia(
                    OrdinaryViaStepKey{layer, a.x, a.y}, demand_factor))
                return false;
            stats.ordinary_via_steps++;
        }
    }
    if (!built_image.valid()) return false;
    stats.canonical_wire_resources = built_image.wireDemand().size();
    stats.canonical_ordinary_via_resources =
        built_image.ordinaryViaDemand().size();
    stats.canonical_hbt_resources = built_image.hbtDemand().size();
    image = std::move(built_image);
    if (stats_out != nullptr) *stats_out = stats;
    return true;
}

// Candidate evaluation normally starts from geometry rather than a serialized
// route slice.  Preserve that API by deriving the exact factors that a fresh
// route publication would store, then delegate to the explicit serializer
// image above.
static inline bool build_canonical_route_pair_demand_factors_cpu(
    const std::vector<std::pair<int, int>> &pairs,
    int net_id,
    std::vector<unsigned char> &demand_factors) {
    demand_factors.clear();
    if (net_id < 0 || net_id >= NET_NUM ||
        net_id >= static_cast<int>(nets.size()))
        return false;
    demand_factors.reserve(pairs.size());
    for (const auto &pair : pairs) {
        if (pair.first < 0 || pair.second < 0 ||
            pair.first >= TOTAL_GRID_SIZE ||
            pair.second >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(pair.first, pair.second)) {
            demand_factors.clear();
            return false;
        }
        // OpenROAD NDR edge cost applies only to same-layer wire.  Ordinary
        // vias and HBTs always serialize with unit demand, even when the
        // candidate was seeded from an NDR wire slot.
        demand_factors.push_back(
            route_pair_openroad_demand_factor_cpu(
                net_id, pair.first, pair.second, 1));
    }
    return true;
}

static inline bool build_canonical_net_resource_image_from_pairs_cpu(
    const std::vector<std::pair<int, int>> &pairs,
    int net_id,
    f3dgr::canonical_net::CanonicalNetResourceImage &image,
    CanonicalNetResourceImageBuildStatsCpu *stats_out = nullptr) {
    image = f3dgr::canonical_net::CanonicalNetResourceImage::invalid();
    if (stats_out != nullptr) *stats_out = {};
    std::vector<unsigned char> demand_factors;
    if (!build_canonical_route_pair_demand_factors_cpu(
            pairs, net_id, demand_factors))
        return false;
    return build_canonical_net_resource_image_from_serialized_pairs_cpu(
        pairs, demand_factors, net_id, image, stats_out);
}

// One serialized component of a physical OpenROAD net.  Components may come
// from implementation-only sibling subnets or from fixed extra_routes; their
// route geometry is max-unioned before any replacement delta is taken.
struct CanonicalSerializedPhysicalNetComponentCpu {
    std::vector<std::pair<int, int>> pairs;
    std::vector<unsigned char> demand_factors;
    int assignment_net_id = -1;
};

static inline bool build_canonical_serialized_physical_net_resource_image_cpu(
    const std::vector<CanonicalSerializedPhysicalNetComponentCpu> &components,
    f3dgr::canonical_net::CanonicalNetResourceImage &image) {
    using f3dgr::canonical_net::CanonicalNetResourceImage;
    image = CanonicalNetResourceImage::invalid();
    CanonicalNetResourceImage physical_image;
    for (const auto &component : components) {
        CanonicalNetResourceImage component_image;
        if (!build_canonical_net_resource_image_from_serialized_pairs_cpu(
                component.pairs, component.demand_factors,
                component.assignment_net_id, component_image))
            return false;
        if (!physical_image.mergeMaxFrom(component_image)) return false;
    }
    image = std::move(physical_image);
    return true;
}

struct CanonicalSerializedInternalNetOverrideCpu {
    int net_id = -1;
    std::vector<std::pair<int, int>> pairs;
    std::vector<unsigned char> demand_factors;
};

static inline bool collect_current_serialized_internal_net_component_cpu(
    int net_id,
    CanonicalSerializedPhysicalNetComponentCpu &component) {
    component = {};
    if (net_id < 0 || net_id >= NET_NUM ||
        net_id >= static_cast<int>(nets.size()) || routes == nullptr ||
        routes_demand == nullptr ||
        net_id + 1 >= static_cast<int>(pin_cnt_sum_cpu.size()))
        return false;
    const int pin_begin = pin_cnt_sum_cpu[net_id];
    const int pin_end = pin_cnt_sum_cpu[net_id + 1];
    const int pin_cnt = pin_end - pin_begin;
    if (pin_begin < 0 || pin_cnt <= 0) return false;
    const int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
    const unsigned char *net_demands =
        routes_demand + pin_begin * ROUTE_PER_PIN;
    const int hi = clamp_route_head_cpu(net_routes, pin_cnt);
    if (hi < 1 || ((hi - 1) & 1) != 0) return false;
    component.assignment_net_id = net_id;
    component.pairs.reserve(static_cast<std::size_t>((hi - 1) / 2));
    component.demand_factors.reserve(component.pairs.capacity());
    for (int slot = 1; slot + 1 < hi; slot += 2) {
        const int p0 = net_routes[slot];
        const int p1 = net_routes[slot + 1];
        const unsigned char factor = net_demands[slot];
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
            p1 >= TOTAL_GRID_SIZE || factor == 0 ||
            !route_pair_geometry_legal_cpu(p0, p1))
            return false;
        component.pairs.push_back({p0, p1});
        component.demand_factors.push_back(factor);
    }
    return true;
}

static inline bool collect_original_net_fixed_extra_component_cpu(
    int db_net_id,
    int assignment_net_id,
    CanonicalSerializedPhysicalNetComponentCpu &component) {
    component = {};
    if (db_net_id < 0 || db_net_id >= static_cast<int>(db::nets.size()) ||
        assignment_net_id < 0 || assignment_net_id >= NET_NUM)
        return false;
    component.assignment_net_id = assignment_net_id;
    const auto &extra = db::nets[db_net_id].extra_routes;
    component.pairs.reserve(extra.size() / 2);
    component.demand_factors.reserve(extra.size() / 2);
    const long long encoded_limit =
        static_cast<long long>(db::L) * X * Y;
    for (std::size_t index = 0; index + 1 < extra.size(); index += 2) {
        const int encoded0 = extra[index];
        const int encoded1 = extra[index + 1];
        if (encoded0 < 0 || encoded1 < 0 ||
            static_cast<long long>(encoded0) >= encoded_limit ||
            static_cast<long long>(encoded1) >= encoded_limit)
            return false;
        const auto db0 = layer_index::decode_node(encoded0, X, Y);
        const auto db1 = layer_index::decode_node(encoded1, X, Y);
        const int l0 = map_db_layer_to_route_layer(db0.z);
        const int l1 = map_db_layer_to_route_layer(db1.z);
        if (!IDX_in_bounds(l0, db0.x, db0.y) ||
            !IDX_in_bounds(l1, db1.x, db1.y))
            return false;
        const int p0 = IDX(l0, db0.x, db0.y);
        const int p1 = IDX(l1, db1.x, db1.y);
        // M1->M2 collapses onto the lowest modeled route layer and consumes no
        // F3DGR wire/via/HBT resource.  The typed OpenROAD solution retains
        // the physical access via independently.
        if (p0 == p1) continue;
        if (!route_pair_geometry_legal_cpu(p0, p1)) return false;
        const unsigned char factor = l0 == l1
            ? db_net_layer_edge_cost_cpu(db_net_id, db0.z, 1)
            : static_cast<unsigned char>(1);
        component.pairs.push_back({p0, p1});
        component.demand_factors.push_back(factor);
    }
    return true;
}

// Local stacks have no assignment subnet. Account for each physical step
// once, excluding only M1 access outside the global capacity grid.
static inline bool build_local_via_image_cpu(
    const db::net& net, f3dgr::canonical_net::CanonicalNetResourceImage& image) {
    if (!net.local_via_stack || !net.subnets.empty() || net.pins.size() != 1
        || net.extra_routes.empty() || net.extra_routes.size() % 2 != 0)
        return false;
    f3dgr::canonical_net::CanonicalNetResourceImage built;
    for (size_t i = 0; i < net.extra_routes.size(); i += 2) {
        const int from = net.extra_routes[i], to = net.extra_routes[i + 1];
        if (from < 0 || to - from != X * Y ||
            (i > 0 && from != net.extra_routes[i - 1])) return false;
        const auto a = layer_index::decode_node(from, X, Y);
        const int lo = map_db_layer_to_route_layer(a.z);
        const int hi = map_db_layer_to_route_layer(a.z + 1);
        if (!IDX_in_bounds(lo, a.x, a.y) || !IDX_in_bounds(hi, a.x, a.y))
            return false;
        if (a.z == 0) continue;
        if (hi != lo + 1 || !isLegalLayerIntervalUnified(lo, hi) ||
            isDieCrossingAdjacent(lo, hi) ||
            ordinary_via_resource_index_cpu(lo, a.x, a.y) < 0 ||
            !built.addOrdinaryVia({lo, a.x, a.y}, 1.0)) return false;
    }
    image = std::move(built);
    return true;
}

static inline bool collect_original_fixed_ordinary_via_cuts_cpu(
    int original, vector<pair<int, double>>& cuts) {
    cuts.clear();
    if (original < 0 || original >= int(db::nets.size())) return false;
    const auto& owner = db::nets[original];
    if (owner.extra_routes.empty()) return true;
    CanonicalSerializedPhysicalNetComponentCpu fixed;
    f3dgr::canonical_net::CanonicalNetResourceImage image;
    if (owner.subnets.empty()) {
        if (!build_local_via_image_cpu(owner, image)) return false;
    } else if (!collect_original_net_fixed_extra_component_cpu(
            original, owner.subnets.front(), fixed) ||
        !build_canonical_net_resource_image_from_serialized_pairs_cpu(
            fixed.pairs, fixed.demand_factors, fixed.assignment_net_id, image))
        return false;
    for (const auto& cut : image.ordinaryViaDemand())
        cuts.push_back({IDX(cut.first.lower_layer,cut.first.x,cut.first.y),cut.second});
    return true;
}

// Build one complete physical output-net image.  Overrides replace whole
// internal subnet images; every non-overridden sibling and fixed extra route is
// retained.  This is the only valid scope for exact candidate resource deltas
// because output_nets()/F3dgrCommitter coalesce at this original-net boundary.
static inline bool
build_canonical_current_original_net_resource_image_with_overrides_cpu(
    int db_net_id,
    const std::vector<CanonicalSerializedInternalNetOverrideCpu> &overrides,
    f3dgr::canonical_net::CanonicalNetResourceImage &image) {
    image = f3dgr::canonical_net::CanonicalNetResourceImage::invalid();
    if (db_net_id < 0 || db_net_id >= static_cast<int>(db::nets.size()))
        return false;
    const auto &db_net = db::nets[db_net_id];
    if (db_net.subnets.empty())
        return overrides.empty() && build_local_via_image_cpu(db_net, image);

    std::map<int, const CanonicalSerializedInternalNetOverrideCpu *>
        override_by_net;
    for (const auto &override_image : overrides) {
        const int net_id = override_image.net_id;
        if (net_id < 0 || net_id >= NET_NUM ||
            net_id >= static_cast<int>(nets.size()) ||
            nets[net_id].original_net_id != db_net_id ||
            override_image.pairs.size() !=
                override_image.demand_factors.size() ||
            !override_by_net.emplace(net_id, &override_image).second)
            return false;
    }

    std::vector<CanonicalSerializedPhysicalNetComponentCpu> components;
    components.reserve(db_net.subnets.size() + 1);
    for (int net_id : db_net.subnets) {
        if (net_id < 0 || net_id >= NET_NUM ||
            net_id >= static_cast<int>(nets.size()) ||
            nets[net_id].original_net_id != db_net_id)
            return false;
        const auto found = override_by_net.find(net_id);
        if (found != override_by_net.end()) {
            CanonicalSerializedPhysicalNetComponentCpu component;
            component.pairs = found->second->pairs;
            component.demand_factors = found->second->demand_factors;
            component.assignment_net_id = net_id;
            components.push_back(std::move(component));
            override_by_net.erase(found);
        } else {
            CanonicalSerializedPhysicalNetComponentCpu component;
            if (!collect_current_serialized_internal_net_component_cpu(
                    net_id, component))
                return false;
            components.push_back(std::move(component));
        }
    }
    if (!override_by_net.empty()) return false;

    CanonicalSerializedPhysicalNetComponentCpu fixed_extra;
    if (!collect_original_net_fixed_extra_component_cpu(
            db_net_id, db_net.subnets.front(), fixed_extra))
        return false;
    if (!fixed_extra.pairs.empty())
        components.push_back(std::move(fixed_extra));
    return build_canonical_serialized_physical_net_resource_image_cpu(
        components, image);
}

static inline int canonical_wire_resource_index_cpu(
    const f3dgr::canonical_net::WireResourceKey &key) {
    const int expected_direction =
        key.direction == f3dgr::canonical_net::WireDirection::Horizontal
            ? 0 : 1;
    if (key.layer < 0 || key.layer >= L ||
        full_stack_layer_dir_cpu(key.layer) != expected_direction ||
        !IDX_in_bounds(key.layer, key.x, key.y))
        return -1;
    const int idx = IDX(key.layer, key.x, key.y);
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    return idx >= 0 && idx < TOTAL_GRID_SIZE &&
            cache.routable[static_cast<std::size_t>(idx)]
        ? idx : -1;
}

static inline bool build_authoritative_wire_state_for_replacement_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceImage &before,
    const f3dgr::canonical_net::CanonicalNetResourceImage &after,
    const std::vector<float> &demand_cpu,
    const std::vector<float> &capacity_cpu,
    f3dgr::canonical_net::AuthoritativeWireResourceMap &authoritative) {
    authoritative.clear();
    if (!before.valid() || !after.valid()) return false;
    const HostEdgeCostCache &edge_cost_cache =
        ensure_host_edge_cost_cache_cpu();
    std::map<f3dgr::canonical_net::WireResourceKey, unsigned char> keys;
    for (const auto &entry : before.wireDemand()) keys[entry.first] = 1;
    for (const auto &entry : after.wireDemand()) keys[entry.first] = 1;
    for (const auto &entry : keys) {
        const int idx = canonical_wire_resource_index_cpu(entry.first);
        if (idx < 0 || idx >= static_cast<int>(demand_cpu.size()) ||
            idx >= static_cast<int>(capacity_cpu.size()))
            return false;
        const double demand_value = static_cast<double>(
            demand_cpu[static_cast<std::size_t>(idx)]);
        const double capacity_value = static_cast<double>(
            capacity_cpu[static_cast<std::size_t>(idx)]);
        const double maze_congestion_weight =
            idx < static_cast<int>(edge_cost_cache.layer_cost.size())
                ? edge_cost_cache.layer_cost[static_cast<std::size_t>(idx)]
                : 0.0;
        // Do not clamp corrupt authoritative state into a plausible empty
        // resource.  In particular, std::max(0, NaN/-inf) returns 0 and would
        // silently change the optimization problem seen by the exact evaluator.
        if (!std::isfinite(demand_value) || demand_value < 0.0 ||
            !std::isfinite(capacity_value) || capacity_value < 0.0 ||
            !std::isfinite(maze_congestion_weight) ||
            maze_congestion_weight <= 0.0)
            return false;
        authoritative.emplace(
            entry.first,
            f3dgr::canonical_net::AuthoritativeWireResourceState{
                demand_value, capacity_value, maze_congestion_weight});
    }
    return true;
}

static inline bool append_canonical_wire_replacement_deltas_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceDifference &difference,
    std::vector<std::pair<int, double>> &deltas) {
    if (!difference.valid) return false;
    deltas.clear();
    deltas.reserve(difference.wire_demand_changes.size());
    for (const auto &entry : difference.wire_demand_changes) {
        const int idx = canonical_wire_resource_index_cpu(entry.first);
        const double delta = entry.second.delta();
        if (idx < 0 || !std::isfinite(delta)) return false;
        if (std::fabs(delta) > 1.0e-12)
            deltas.push_back({idx, delta});
    }
    return true;
}

struct CanonicalSerializedNetResourcePatchCpu {
    bool valid = false;
    double wirelength_delta_dbu = 0.0;
    std::vector<std::pair<int, double>> wire_deltas;
    std::vector<std::pair<int, double>> ordinary_via_deltas;
    std::vector<std::pair<int, double>> hbt_deltas;
};

static inline bool append_canonical_ordinary_via_replacement_deltas_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceDifference &difference,
    std::vector<std::pair<int, double>> &deltas) {
    if (!difference.valid) return false;
    deltas.clear();
    deltas.reserve(difference.ordinary_via_demand_changes.size());
    for (const auto &entry : difference.ordinary_via_demand_changes) {
        const auto &key = entry.first;
        const int idx = ordinary_via_resource_index_cpu(
            key.lower_layer, key.x, key.y);
        const double delta = entry.second.delta();
        if (idx < 0 || !std::isfinite(delta)) return false;
        if (std::fabs(delta) > 1.0e-12)
            deltas.push_back({idx, delta});
    }
    return true;
}

static inline bool append_canonical_hbt_replacement_deltas_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceDifference &difference,
    std::vector<std::pair<int, double>> &deltas) {
    if (!difference.valid) return false;
    deltas.clear();
    deltas.reserve(difference.hbt_demand_changes.size());
    for (const auto &entry : difference.hbt_demand_changes) {
        const auto &key = entry.first;
        // Canonical HBT endpoints are ordered lexicographically, hence the
        // first endpoint owns the lower-layer site used by the physical HBT
        // demand ledger.
        if (key.first.layer < 0 ||
            key.second.layer != key.first.layer + 1 ||
            !isDieCrossingAdjacent(key.first.layer, key.second.layer) ||
            !IDX_in_bounds(key.first.layer, key.first.x, key.first.y))
            return false;
        const int idx = IDX(
            key.first.layer, key.first.x, key.first.y);
        const double delta = entry.second.delta();
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || !std::isfinite(delta))
            return false;
        if (std::fabs(delta) > 1.0e-12)
            deltas.push_back({idx, delta});
    }
    return true;
}

static inline bool append_canonical_net_resource_replacement_deltas_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceImage &before,
    const f3dgr::canonical_net::CanonicalNetResourceImage &after,
    CanonicalSerializedNetResourcePatchCpu &patch) {
    patch = {};
    const auto difference =
        f3dgr::canonical_net::canonicalDifference(before, after);
    CanonicalSerializedNetResourcePatchCpu built;
    if (!append_canonical_wire_replacement_deltas_cpu(
            difference, built.wire_deltas) ||
        !append_canonical_ordinary_via_replacement_deltas_cpu(
            difference, built.ordinary_via_deltas) ||
        !append_canonical_hbt_replacement_deltas_cpu(
            difference, built.hbt_deltas))
        return false;
    for (const auto& entry : difference.wire_demand_changes) {
        const auto& key = entry.first;
        const bool horizontal = key.direction ==
            f3dgr::canonical_net::WireDirection::Horizontal;
        const int position = horizontal ? key.x : key.y;
        const auto& lengths = horizontal ? db::x_edge_len : db::y_edge_len;
        if (position < 0 || position >= static_cast<int>(lengths.size()))
            return false;
        const int presence_delta = int(entry.second.after > 0.0) -
            int(entry.second.before > 0.0);
        built.wirelength_delta_dbu += presence_delta * double(lengths[position]);
    }
    built.valid = true;
    patch = std::move(built);
    return true;
}

static inline bool
build_canonical_serialized_physical_net_resource_replacement_deltas_cpu(
    const std::vector<CanonicalSerializedPhysicalNetComponentCpu>
        &before_components,
    const std::vector<CanonicalSerializedPhysicalNetComponentCpu>
        &after_components,
    CanonicalSerializedNetResourcePatchCpu &patch) {
    patch = {};
    f3dgr::canonical_net::CanonicalNetResourceImage before;
    f3dgr::canonical_net::CanonicalNetResourceImage after;
    if (!build_canonical_serialized_physical_net_resource_image_cpu(
            before_components, before) ||
        !build_canonical_serialized_physical_net_resource_image_cpu(
            after_components, after))
        return false;
    return append_canonical_net_resource_replacement_deltas_cpu(
        before, after, patch);
}

// Independently derive the exact signed resource patch represented by two
// serialized route slices.  Each complete net is max-unioned before
// subtraction, so duplicate/overlapping pairs never create false release or
// double demand.  The explicit per-pair demand factors make stale NDR slot
// values observable to the caller's transaction-closure audit.
static inline bool
build_canonical_serialized_net_resource_replacement_deltas_cpu(
    const std::vector<std::pair<int, int>> &before_pairs,
    const std::vector<unsigned char> &before_demand_factors,
    const std::vector<std::pair<int, int>> &after_pairs,
    const std::vector<unsigned char> &after_demand_factors,
    int net_id,
    CanonicalSerializedNetResourcePatchCpu &patch) {
    using f3dgr::canonical_net::CanonicalNetResourceDifference;
    using f3dgr::canonical_net::CanonicalNetResourceImage;

    patch = {};
    CanonicalNetResourceImage before;
    CanonicalNetResourceImage after;
    if (!build_canonical_net_resource_image_from_serialized_pairs_cpu(
            before_pairs, before_demand_factors, net_id, before) ||
        !build_canonical_net_resource_image_from_serialized_pairs_cpu(
            after_pairs, after_demand_factors, net_id, after))
        return false;
    return append_canonical_net_resource_replacement_deltas_cpu(
        before, after, patch);
}

// Exact whole-net TOF patch.  `before_pairs` and `after_pairs` are complete
// route images, not just the slots being replaced.  Canonical max-union is
// therefore applied before subtraction, so a retained same-net overlap cannot
// be mistaken for released capacity.
static inline bool build_canonical_whole_net_wire_replacement_delta_cpu(
    const std::vector<std::pair<int, int>> &before_pairs,
    const std::vector<std::pair<int, int>> &after_pairs,
    int net_id,
    const std::vector<float> &demand_cpu,
    const std::vector<float> &capacity_cpu,
    std::vector<std::pair<int, double>> &deltas,
    f3dgr::canonical_net::WholeNetReplacementTofDelta *tof_out = nullptr) {
    using f3dgr::canonical_net::AuthoritativeWireResourceMap;
    using f3dgr::canonical_net::CanonicalNetResourceImage;
    using f3dgr::canonical_net::WholeNetReplacementTofDelta;

    deltas.clear();
    if (tof_out != nullptr) *tof_out = {};
    CanonicalNetResourceImage before;
    CanonicalNetResourceImage after;
    if (!build_canonical_net_wire_image_from_pairs_cpu(
            before_pairs, net_id, before) ||
        !build_canonical_net_wire_image_from_pairs_cpu(
            after_pairs, net_id, after))
        return false;

    AuthoritativeWireResourceMap authoritative;
    if (!build_authoritative_wire_state_for_replacement_cpu(
            before, after, demand_cpu, capacity_cpu, authoritative))
        return false;
    const WholeNetReplacementTofDelta tof =
        f3dgr::canonical_net::evaluateWholeNetReplacementTofDelta(
            before, after, authoritative);
    if (!tof.valid() ||
        !append_canonical_wire_replacement_deltas_cpu(
            f3dgr::canonical_net::canonicalDifference(before, after),
            deltas))
        return false;
    if (tof_out != nullptr) *tof_out = tof;
    return true;
}

// Score one serialized route-slot net against a complete candidate after-image.
// The current route stream is converted as one net before differencing; this is
// the production entry point for Pattern/Maze/cleanup replacement acceptance.
// In particular, it never grants a rip-up credit for a wire edge that is also
// retained by another route slot of the same net.
static inline bool build_canonical_serialized_net_wire_replacement_delta_cpu(
    const int *net_routes,
    int hi,
    const std::vector<std::pair<int, int>> &after_pairs,
    int net_id,
    const std::vector<float> &demand_cpu,
    const std::vector<float> &capacity_cpu,
    std::vector<std::pair<int, double>> &deltas,
    f3dgr::canonical_net::WholeNetReplacementTofDelta *tof_out = nullptr) {
    deltas.clear();
    if (tof_out != nullptr) *tof_out = {};
    if (net_routes == nullptr || hi < 1 || ((hi - 1) & 1) != 0)
        return false;

    std::vector<std::pair<int, int>> before_pairs;
    before_pairs.reserve(static_cast<std::size_t>((hi - 1) / 2));
    for (int slot = 1; slot + 1 < hi; slot += 2) {
        const int p0 = net_routes[slot];
        const int p1 = net_routes[slot + 1];
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
            p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(p0, p1))
            return false;
        before_pairs.push_back({p0, p1});
    }
    return build_canonical_whole_net_wire_replacement_delta_cpu(
        before_pairs, after_pairs, net_id, demand_cpu, capacity_cpu,
        deltas, tof_out);
}

static inline double canonical_net_wirelength_dbu_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceImage &image) {
    if (!image.valid())
        return std::numeric_limits<double>::quiet_NaN();
    long double total = 0.0L;
    for (const auto &entry : image.wireDemand()) {
        const auto &key = entry.first;
        if (key.direction ==
                f3dgr::canonical_net::WireDirection::Horizontal) {
            if (key.x < 0 || key.x >= static_cast<int>(db::x_edge_len.size()))
                return std::numeric_limits<double>::quiet_NaN();
            total += static_cast<long double>(
                db::x_edge_len[static_cast<std::size_t>(key.x)]);
        } else {
            if (key.y < 0 || key.y >= static_cast<int>(db::y_edge_len.size()))
                return std::numeric_limits<double>::quiet_NaN();
            total += static_cast<long double>(
                db::y_edge_len[static_cast<std::size_t>(key.y)]);
        }
    }
    return static_cast<double>(total);
}

}  // namespace graph

#endif  // F3DGR_RESOURCES_ADAPTER_EMITTED
#endif  // adapter part


// Runtime fragments expand at their original dependency points in model.hpp.
// State lifetime and borrowed storage remain unchanged across these boundaries.
#if defined(F3DGR_RESOURCES_RESOURCE_COST_CACHE_PART)
#ifndef F3DGR_RESOURCES_RESOURCE_COST_CACHE_EMITTED
#define F3DGR_RESOURCES_RESOURCE_COST_CACHE_EMITTED
namespace graph {

struct HostEdgeCostCache {
    int total_grid_size = -1;
    int layer_count = -1;
    int dir = -1;
    vector<unsigned char> routable;
    vector<double> layer_cost;
};

static inline const HostEdgeCostCache& ensure_host_edge_cost_cache_cpu() {
    static HostEdgeCostCache cache;
    if (cache.total_grid_size == TOTAL_GRID_SIZE &&
        cache.layer_count == L &&
        cache.dir == DIR &&
        (int)cache.routable.size() == TOTAL_GRID_SIZE &&
        (int)cache.layer_cost.size() == TOTAL_GRID_SIZE)
        return cache;

    cache.total_grid_size = TOTAL_GRID_SIZE;
    cache.layer_count = L;
    cache.dir = DIR;
    cache.routable.assign(max(0, TOTAL_GRID_SIZE), 0);
    cache.layer_cost.assign(max(0, TOTAL_GRID_SIZE), 0.0);
    for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
        GridCoord gc = IDX_decode(idx);
        bool routable = host_is_routable_edge(gc.l, gc.x, gc.y);
        if (!routable) continue;
        double layer_cost = 1.0;
        if (gc.l + 1 >= 0 && gc.l + 1 < (int)db::unit_length_short_costs.size())
            layer_cost = db::unit_length_short_costs[gc.l + 1];
        cache.routable[idx] = 1;
        cache.layer_cost[idx] = layer_cost;
    }
    return cache;
}

static inline double host_overflow_loss(float cap, double dem) {
    return ratio_overflow_loss_value(cap, dem, (double)of_cost_scale);
}

static inline double host_weighted_overflow_cost(int idx, double dem, const vector<float> &capacity_cpu) {
    if (idx < 0 || idx >= TOTAL_GRID_SIZE) return 0.0;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    double layer_cost = cache.layer_cost[idx];
    if (layer_cost <= 0.0) return 0.0;
    return layer_cost * host_overflow_loss(capacity_cpu[idx], dem);
}

static inline AceCongestionSnapshot compute_ace_congestion_snapshot_cpu(
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu) {
    AceCongestionSnapshot s;
    int n = min((int)demand_cpu.size(), (int)capacity_cpu.size());
    s.edge_class.assign((size_t)n, 0);
    static vector<AceRatioEntry> entries;
    entries.clear();
    entries.reserve(n / 2);
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    for (int idx = 0; idx < n; ++idx) {
        if (!cache.routable[idx]) continue;
        double cap = (double)capacity_cpu[idx];
        if (cap <= 0.001) continue;
        double dem = max(0.0, (double)demand_cpu[idx]);
        entries.push_back({dem / cap, idx});
    }
    if (entries.empty()) return s;
    auto better_ratio = [] (const AceRatioEntry &a,
                            const AceRatioEntry &b) {
        return a.ratio > b.ratio;
    };
    auto top_count = [&] (double top_percent) {
        double fraction = max(0.0001, min(1.0, top_percent / 100.0));
        int k = max(1, (int)ceil((double)entries.size() * fraction));
        return min(k, (int)entries.size());
    };
    s.count1 = top_count(1.0);
    s.count2 = top_count(2.0);
    s.count5 = top_count(5.0);
    if (s.count5 < (int)entries.size())
        nth_element(entries.begin(), entries.begin() + s.count5,
                    entries.end(), better_ratio);
    if (s.count2 < s.count5)
        nth_element(entries.begin(), entries.begin() + s.count2,
                    entries.begin() + s.count5, better_ratio);
    if (s.count1 < s.count2)
        nth_element(entries.begin(), entries.begin() + s.count1,
                    entries.begin() + s.count2, better_ratio);
    auto fill_ace = [&] (int k, double &ace, double &threshold) {
        double sum = 0.0;
        threshold = 1.0e100;
        for (int i = 0; i < k; ++i) {
            sum += entries[i].ratio;
            threshold = min(threshold, entries[i].ratio);
        }
        ace = 100.0 * sum / (double)k;
    };
    fill_ace(s.count1, s.ace1, s.threshold1);
    fill_ace(s.count2, s.ace2, s.threshold2);
    fill_ace(s.count5, s.ace5, s.threshold5);
    for (int i = 0; i < s.count5; ++i) s.edge_class[entries[i].idx] = 1;
    for (int i = 0; i < s.count2; ++i) s.edge_class[entries[i].idx] = 2;
    for (int i = 0; i < s.count1; ++i) s.edge_class[entries[i].idx] = 3;
    return s;
}

static inline MaxGcellCongestionSnapshot compute_max_gcell_congestion_snapshot_cpu(
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu,
    int top_edge_count = P1_MAX_GCELL_TOP_EDGE_COUNT) {
    MaxGcellCongestionSnapshot s;
    int n = min((int)demand_cpu.size(), (int)capacity_cpu.size());
    static vector<AceRatioEntry> entries;
    static vector<AceRatioEntry> effective_entries;
    entries.clear();
    effective_entries.clear();
    s.gcell_y = max(1, canonical_grid_y());
    int gcell_count = max(1, MAX_X * s.gcell_y);
    s.gcell_demand.assign(gcell_count, 0.0);
    s.gcell_capacity.assign(gcell_count, 0.0);
    if (three_d_enabled && three_d_layer_to_die != nullptr) {
        int max_die = -1;
        for (int l = 0; l < L; ++l)
            max_die = max(max_die, three_d_layer_to_die[l]);
        s.die_count = max(0, max_die + 1);
        if (s.die_count > 0) {
            s.die_gcell_demand.assign((size_t)s.die_count * gcell_count, 0.0);
            s.die_gcell_capacity.assign((size_t)s.die_count * gcell_count, 0.0);
            s.gcell_die_max_ratio.assign(gcell_count, 0.0);
            s.die_direction_gcell_demand.assign(
                (size_t)s.die_count * 2 * gcell_count, 0.0);
            s.die_direction_gcell_capacity.assign(
                (size_t)s.die_count * 2 * gcell_count, 0.0);
            s.gcell_die_direction_max_ratio.assign(gcell_count, 0.0);
        }
    }
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    for (int idx = 0; idx < n; ++idx) {
        if (!cache.routable[idx]) continue;
        double cap = (double)capacity_cpu[idx];
        if (cap <= 0.001) continue;
        double dem = max(0.0, (double)demand_cpu[idx]);
        GridCoord gc = IDX_decode(idx);
        if (gc.x < 0 || gc.x >= MAX_X || gc.y < 0 || gc.y >= s.gcell_y)
            continue;
        int gidx = gc.x * s.gcell_y + gc.y;
        s.gcell_demand[gidx] += dem;
        s.gcell_capacity[gidx] += cap;
        if (s.die_count > 0 && gc.l >= 0 && gc.l < L) {
            int die = three_d_layer_to_die[gc.l];
            if (die >= 0 && die < s.die_count) {
                int die_gidx = die * gcell_count + gidx;
                s.die_gcell_demand[die_gidx] += dem;
                s.die_gcell_capacity[die_gidx] += cap;
                int dir = (gc.l & 1) ^ DIR;
                if (dir >= 0 && dir < 2 &&
                    !s.die_direction_gcell_demand.empty() &&
                    !s.die_direction_gcell_capacity.empty()) {
                    int dd_gidx = (die * 2 + dir) * gcell_count + gidx;
                    if (dd_gidx >= 0 &&
                        dd_gidx < (int)s.die_direction_gcell_demand.size() &&
                        dd_gidx < (int)s.die_direction_gcell_capacity.size()) {
                        s.die_direction_gcell_demand[dd_gidx] += dem;
                        s.die_direction_gcell_capacity[dd_gidx] += cap;
                    }
                }
            }
        }
    }
    entries.reserve(gcell_count);
    effective_entries.reserve(gcell_count);
    for (int gidx = 0; gidx < gcell_count; ++gidx) {
        double cap = s.gcell_capacity[gidx];
        if (cap <= 0.001) continue;
        double aggregate_ratio = s.gcell_demand[gidx] / cap;
        double die_max_ratio = 0.0;
        if (s.die_count > 0) {
            for (int die = 0; die < s.die_count; ++die) {
                int die_gidx = die * gcell_count + gidx;
                if (die_gidx < 0 ||
                    die_gidx >= (int)s.die_gcell_capacity.size())
                    continue;
                double die_cap = s.die_gcell_capacity[die_gidx];
                if (die_cap <= 0.001) continue;
                die_max_ratio = max(
                    die_max_ratio, s.die_gcell_demand[die_gidx] / die_cap);
            }
            s.gcell_die_max_ratio[gidx] = die_max_ratio;
            if (die_max_ratio > s.die_local_max_ratio) {
                s.die_local_max_ratio = die_max_ratio;
                s.die_local_max_idx = gidx;
            }
            double die_direction_max_ratio = 0.0;
            if (!s.die_direction_gcell_capacity.empty() &&
                !s.die_direction_gcell_demand.empty()) {
                for (int die = 0; die < s.die_count; ++die) {
                    for (int dir = 0; dir < 2; ++dir) {
                        int dd_gidx = (die * 2 + dir) * gcell_count + gidx;
                        if (dd_gidx < 0 ||
                            dd_gidx >=
                                (int)s.die_direction_gcell_capacity.size() ||
                            dd_gidx >=
                                (int)s.die_direction_gcell_demand.size())
                            continue;
                        double dd_cap = s.die_direction_gcell_capacity[dd_gidx];
                        if (dd_cap <= 0.001) continue;
                        double dd_ratio =
                            s.die_direction_gcell_demand[dd_gidx] / dd_cap;
                        die_direction_max_ratio =
                            max(die_direction_max_ratio, dd_ratio);
                        if (dd_ratio > s.die_direction_max_ratio) {
                            s.die_direction_max_ratio = dd_ratio;
                            s.die_direction_max_idx = gidx;
                            s.die_direction_max_die = die;
                            s.die_direction_max_dir = dir;
                        }
                    }
                }
            }
            if (gidx < (int)s.gcell_die_direction_max_ratio.size())
                s.gcell_die_direction_max_ratio[gidx] =
                    die_direction_max_ratio;
        }
        double effective_ratio =
            s.gcell_die_direction_max_ratio.empty()
                ? max(aggregate_ratio, die_max_ratio)
                : max(aggregate_ratio,
                      s.gcell_die_direction_max_ratio[gidx]);
        entries.push_back({aggregate_ratio, gidx});
        effective_entries.push_back({effective_ratio, gidx});
        if (aggregate_ratio > s.max_ratio) {
            s.max_ratio = aggregate_ratio;
            s.max_idx = gidx;
        }
        if (effective_ratio > s.effective_max_ratio) {
            s.effective_max_ratio = effective_ratio;
            s.effective_max_idx = gidx;
        }
    }
    if (entries.empty()) return s;
    auto better_ratio = [] (const AceRatioEntry &a,
                            const AceRatioEntry &b) {
        return a.ratio > b.ratio;
    };
    int keep = max(1, min(top_edge_count, (int)entries.size()));
    if (keep < (int)entries.size())
        nth_element(entries.begin(), entries.begin() + keep,
                    entries.end(), better_ratio);
    entries.resize(keep);
    sort(entries.begin(), entries.end(), better_ratio);
    s.top_edges = entries;
    int effective_keep = max(1, min(top_edge_count, (int)effective_entries.size()));
    if (effective_keep < (int)effective_entries.size())
        nth_element(effective_entries.begin(),
                    effective_entries.begin() + effective_keep,
                    effective_entries.end(), better_ratio);
    effective_entries.resize(effective_keep);
    sort(effective_entries.begin(), effective_entries.end(), better_ratio);
    s.effective_top_edges = effective_entries;
    return s;
}

static inline double p1_max_gcell_target_ratio_cpu() {
    return max(0.05, min(2.0, P1_MAX_GCELL_TARGET_PERCENT / 100.0));
}

static inline double p1_aggregate_gcell_ratio_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int gidx) {
    if (gidx < 0 || gidx >= (int)max_state.gcell_capacity.size() ||
        gidx >= (int)max_state.gcell_demand.size())
        return 0.0;
    double cap = max_state.gcell_capacity[gidx];
    if (cap <= 0.001) return 0.0;
    return max(0.0, max_state.gcell_demand[gidx]) / cap;
}

static inline double p1_gcell_max_die_ratio_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int gidx) {
    if (gidx < 0 || gidx >= (int)max_state.gcell_capacity.size())
        return 0.0;
    if (gidx < (int)max_state.gcell_die_max_ratio.size())
        return max(0.0, max_state.gcell_die_max_ratio[gidx]);
    if (max_state.die_count <= 0 ||
        max_state.die_gcell_capacity.empty() ||
        max_state.die_gcell_demand.empty())
        return 0.0;
    int gcell_count = (int)max_state.gcell_capacity.size();
    double best = 0.0;
    for (int die = 0; die < max_state.die_count; ++die) {
        int die_gidx = die * gcell_count + gidx;
        if (die_gidx < 0 ||
            die_gidx >= (int)max_state.die_gcell_capacity.size() ||
            die_gidx >= (int)max_state.die_gcell_demand.size())
            continue;
        double cap = max_state.die_gcell_capacity[die_gidx];
        if (cap <= 0.001) continue;
        best = max(best, max(0.0, max_state.die_gcell_demand[die_gidx]) / cap);
    }
    return best;
}

static inline double p1_gcell_max_die_direction_ratio_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int gidx) {
    if (gidx < 0 || gidx >= (int)max_state.gcell_capacity.size())
        return 0.0;
    if (gidx < (int)max_state.gcell_die_direction_max_ratio.size())
        return max(0.0, max_state.gcell_die_direction_max_ratio[gidx]);
    if (max_state.die_count <= 0 ||
        max_state.die_direction_gcell_capacity.empty() ||
        max_state.die_direction_gcell_demand.empty())
        return p1_gcell_max_die_ratio_cpu(max_state, gidx);
    int gcell_count = (int)max_state.gcell_capacity.size();
    double best = 0.0;
    for (int die = 0; die < max_state.die_count; ++die) {
        for (int dir = 0; dir < 2; ++dir) {
            int dd_gidx = (die * 2 + dir) * gcell_count + gidx;
            if (dd_gidx < 0 ||
                dd_gidx >=
                    (int)max_state.die_direction_gcell_capacity.size() ||
                dd_gidx >=
                    (int)max_state.die_direction_gcell_demand.size())
                continue;
            double cap = max_state.die_direction_gcell_capacity[dd_gidx];
            if (cap <= 0.001) continue;
            best = max(best,
                       max(0.0,
                           max_state.die_direction_gcell_demand[dd_gidx]) /
                           cap);
        }
    }
    return best;
}

static inline double p1_effective_gcell_ratio_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int gidx) {
    return max(p1_aggregate_gcell_ratio_cpu(max_state, gidx),
               p1_gcell_max_die_direction_ratio_cpu(max_state, gidx));
}


static inline double p1_effective_gcell_excess_demand_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int gidx,
    double target) {
    if (gidx < 0 || gidx >= (int)max_state.gcell_capacity.size() ||
        gidx >= (int)max_state.gcell_demand.size())
        return 0.0;
    int gcell_count = (int)max_state.gcell_capacity.size();
    if (!max_state.die_direction_gcell_capacity.empty() &&
        !max_state.die_direction_gcell_demand.empty()) {
        double out = 0.0;
        for (int die = 0; die < max_state.die_count; ++die) {
            for (int dir = 0; dir < 2; ++dir) {
                int dd_gidx = (die * 2 + dir) * gcell_count + gidx;
                if (dd_gidx < 0 ||
                    dd_gidx >=
                        (int)max_state.die_direction_gcell_capacity.size() ||
                    dd_gidx >=
                        (int)max_state.die_direction_gcell_demand.size())
                    continue;
                double dd_cap =
                    max_state.die_direction_gcell_capacity[dd_gidx];
                if (dd_cap <= 0.001) continue;
                out += max(0.0,
                           max_state.die_direction_gcell_demand[dd_gidx] -
                               target * dd_cap);
            }
        }
        return out;
    }
    double out = 0.0;
    if (max_state.die_count <= 0) {
        double cap = max_state.gcell_capacity[gidx];
        if (cap > 0.001)
            out += max(0.0, max_state.gcell_demand[gidx] - target * cap);
        return out;
    }
    if (!max_state.die_gcell_capacity.empty() &&
        !max_state.die_gcell_demand.empty()) {
        for (int die = 0; die < max_state.die_count; ++die) {
            int die_gidx = die * gcell_count + gidx;
            if (die_gidx < 0 ||
                die_gidx >= (int)max_state.die_gcell_capacity.size() ||
                die_gidx >= (int)max_state.die_gcell_demand.size())
                continue;
            double die_cap = max_state.die_gcell_capacity[die_gidx];
            if (die_cap <= 0.001) continue;
            out += max(0.0, max_state.die_gcell_demand[die_gidx] -
                              target * die_cap);
        }
    }
    return out;
}

static inline bool p1_include_auxiliary_effective_gcells_cpu(
    const MaxGcellCongestionSnapshot &max_state) {
    if (!P1_MAX_GCELL_PRIORITY_MODE) return false;
    double target = p1_max_gcell_target_ratio_cpu();
    return max_state.max_ratio <= max(1.0, target) + 1e-9 &&
           max_state.effective_max_ratio > max_state.max_ratio + 1e-9;
}

static inline vector<int> p1_priority_gcell_indices_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int top_gcell_limit = -1,
    bool include_effective_auxiliary = true) {
    vector<int> out;
    if (max_state.gcell_capacity.empty()) return out;
    int limit = (top_gcell_limit < 0)
        ? (int)max_state.top_edges.size()
        : min(top_gcell_limit, (int)max_state.top_edges.size());
    out.reserve(max(0, limit));
    for (int k = 0; k < limit; ++k) {
        int gidx = max_state.top_edges[k].idx;
        if (gidx >= 0 && gidx < (int)max_state.gcell_capacity.size())
            out.push_back(gidx);
    }
    if (include_effective_auxiliary &&
        p1_include_auxiliary_effective_gcells_cpu(max_state)) {
        double target = p1_max_gcell_target_ratio_cpu();
        int aux_limit = (top_gcell_limit < 0)
            ? (int)max_state.effective_top_edges.size()
            : min(top_gcell_limit, (int)max_state.effective_top_edges.size());
        for (int k = 0; k < aux_limit; ++k) {
            int gidx = max_state.effective_top_edges[k].idx;
            if (gidx < 0 || gidx >= (int)max_state.gcell_capacity.size())
                continue;
            if (p1_aggregate_gcell_ratio_cpu(max_state, gidx) <
                target - 1e-9)
                continue;
            out.push_back(gidx);
        }
    }
    sort(out.begin(), out.end());
    out.erase(unique(out.begin(), out.end()), out.end());
    return out;
}

static inline double p1_max_gcell_plateau_ratio_cpu(
    const MaxGcellCongestionSnapshot &max_state) {
    double target = p1_max_gcell_target_ratio_cpu();
    if (max_state.max_idx < 0 ||
        max_state.max_idx >= (int)max_state.gcell_capacity.size())
        return target;
    double cap = max_state.gcell_capacity[max_state.max_idx];
    if (cap <= 0.001) return max(target, max_state.max_ratio);
    // Treat gcells within one removable demand unit of the current max as
    // the active plateau so Stage3 works on the whole hotspot, not only top-1.
    return max(target, max_state.max_ratio - 1.0 / cap);
}

static inline bool p1_max_gcell_is_plateau_gcell_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int gidx) {
    if (gidx < 0 || gidx >= (int)max_state.gcell_capacity.size() ||
        gidx >= (int)max_state.gcell_demand.size())
        return false;
    double cap = max_state.gcell_capacity[gidx];
    if (cap <= 0.001) return false;
    double ratio = p1_aggregate_gcell_ratio_cpu(max_state, gidx);
    double target = p1_max_gcell_target_ratio_cpu();
    if (ratio < target - 1e-9) return false;
    if (max_state.max_ratio > max(1.0, target) + 1e-9) {
        if (ratio >= p1_max_gcell_plateau_ratio_cpu(max_state) - 1e-9)
            return true;
        double one_unit_band = 1.0 / cap;
        return ratio + one_unit_band + 1e-9 >= max_state.max_ratio;
    }
    // P1's goal is a target max-gcell ratio, so the active region is every
    // top gcell above that target. Restricting this to only the current max
    // plateau makes the cleanup chase one gcell at a time and stalls near
    // 95-100%.
    return true;
}

static inline bool p1_max_gcell_is_current_hotspot_gcell_cpu(
    const MaxGcellCongestionSnapshot &max_state,
    int gidx) {
    if (gidx < 0 || gidx >= (int)max_state.gcell_capacity.size() ||
        gidx >= (int)max_state.gcell_demand.size())
        return false;
    double cap = max_state.gcell_capacity[gidx];
    if (cap <= 0.001) return false;
    double ratio = p1_aggregate_gcell_ratio_cpu(max_state, gidx);
    double target = p1_max_gcell_target_ratio_cpu();
    if (ratio < target - 1e-9) return false;
    return ratio >= p1_max_gcell_plateau_ratio_cpu(max_state) - 1e-9;
}

static inline int gcell_idx_for_route_edge_cpu(
    int idx,
    const HostEdgeCostCache &cache,
    int gcell_y) {
    if (idx < 0 || idx >= TOTAL_GRID_SIZE || !cache.routable[idx]) return -1;
    GridCoord gc = IDX_decode(idx);
    if (gc.x < 0 || gc.x >= MAX_X || gc.y < 0 || gc.y >= gcell_y)
        return -1;
    return gc.x * gcell_y + gc.y;
}

static inline int p1_die_gcell_idx_for_route_edge_cpu(
    int idx,
    const HostEdgeCostCache &cache,
    const MaxGcellCongestionSnapshot &max_state) {
    if (idx < 0 || idx >= TOTAL_GRID_SIZE || !cache.routable[idx] ||
        max_state.die_count <= 0 || three_d_layer_to_die == nullptr)
        return -1;
    GridCoord gc = IDX_decode(idx);
    if (gc.l < 0 || gc.l >= L) return -1;
    int die = three_d_layer_to_die[gc.l];
    if (die < 0 || die >= max_state.die_count) return -1;
    int gcell_y = max_state.gcell_y > 0 ? max_state.gcell_y
                                        : max(1, canonical_grid_y());
    if (gc.x < 0 || gc.x >= MAX_X || gc.y < 0 || gc.y >= gcell_y)
        return -1;
    int gidx = gc.x * gcell_y + gc.y;
    int gcell_count = (int)max_state.gcell_capacity.size();
    if (gidx < 0 || gidx >= gcell_count) return -1;
    int die_gidx = die * gcell_count + gidx;
    if (die_gidx < 0 ||
        die_gidx >= (int)max_state.die_gcell_capacity.size())
        return -1;
    return die_gidx;
}

}  // namespace graph

#endif  // F3DGR_RESOURCES_RESOURCE_COST_CACHE_EMITTED
#endif  // F3DGR_RESOURCES_RESOURCE_COST_CACHE_PART


#if defined(F3DGR_RESOURCES_LAYER_DEMAND_CONTEXT_PART)
#ifndef F3DGR_RESOURCES_LAYER_DEMAND_CONTEXT_EMITTED
#define F3DGR_RESOURCES_LAYER_DEMAND_CONTEXT_EMITTED
namespace graph {

struct RsmtPhysicalLayerDemandContextCpu {
    // R1.5 (runtime plan): false on contexts whose statistics nobody reads
    // (input-HBT refinement), so read-only path queries can run on threads;
    // no decision reads a statistics counter.
    bool stats_enabled = true;
    template <class C, class V = int>
    void bump(C &counter, V value = 1) {
        if (stats_enabled) counter += value;
    }
    int gcell_y = 0;
    int die_count = 0;
    const HostEdgeCostCache *cache = nullptr;
    vector<float> *demand_cpu = nullptr;
    const vector<float> *capacity_cpu = nullptr;
    // Optional read-only negotiated-congestion memories for the whole-net DP.
    // All three histories are dimensionless Pathfinder multipliers and the
    // caller owns their lifetime.  Keeping them typed is important: a wire
    // edge, a landing/access cell, and an ordinary-via site are different
    // resources and must not inherit one another's congestion memory.
    const vector<double> *negotiated_history = nullptr;
    const vector<double> *physical_access_negotiated_history = nullptr;
    const vector<double> *ordinary_via_negotiated_history = nullptr;
    vector<float> edge_demand;
    // Initial whole-net DP keeps the official same-layer wire objective and
    // the ordinary-via landing shadow in separate state.  The legacy
    // edge_demand array mixes both and therefore cannot define OpenROAD TOF.
    vector<double> official_wire_edge_demand;
    vector<double> ordinary_via_shadow_edge_demand;
    // Physical Pattern search view of the authoritative typed access ledger.
    // The cell vectors include fixed pin pressure, wire endpoint demand, and
    // ordinary-via landing demand.  A sparse background overlay removes the
    // net currently being rerouted without copying the full grid.
    vector<double> physical_access_cell_demand;
    vector<double> physical_access_cell_capacity;
    // Parallel Pattern workers remove their net through the sparse overlay,
    // so the frozen epoch access image is read-only and can be shared.
    const vector<double>* physical_access_cell_demand_read_view = nullptr;
    const vector<double>* physical_access_cell_capacity_read_view = nullptr;
    const std::map<int, double>* physical_access_background_overlay = nullptr;
    bool physical_access_search_enabled = false;
    // Read-only all-net planar relaxation.  It is removed one whole net at a
    // time before DP scoring and never enters authoritative route demand,
    // via/HBT ledgers, or the final OpenROAD replay.
    f3dgr::initial_route_forecast::Ledger initial_wire_forecast;
    vector<double> gcell_demand;
    vector<double> gcell_capacity;
    vector<double> die_gcell_demand;
    vector<double> die_gcell_capacity;
    // Read-only Initial publisher membership during a frozen parallel solve.
    // Cleared before the handoff; the context never owns this local index.
    const map<int, vector<pair<int,double>>>* initial_via_cut_images = nullptr;
    unsigned long long wire_units_added = 0;
    unsigned long long detoured_paths = 0;
    unsigned long long straight_relief_considered = 0;
    unsigned long long straight_relief_candidates = 0;
    unsigned long long straight_relief_selected = 0;
    unsigned long long dogleg_relief_selected = 0;
    unsigned long long maze_detoured_paths = 0;
    unsigned long long maze_failed_paths = 0;
    unsigned long long maze_expanded_nodes = 0;
    unsigned long long maze_search_audit_paths = 0;
    unsigned long long maze_search_audit_disagreement_paths = 0;
    double maze_search_cost_sum = 0.0;
    double maze_evaluator_cost_sum = 0.0;
    double maze_search_via_like_cost_sum = 0.0;
    double maze_evaluator_fixed_via_cost_sum = 0.0;
    unsigned long long fallback_oracle_searches = 0;
    unsigned long long fallback_oracle_margin_winners = 0;
    unsigned long long fallback_oracle_later_better = 0;
    double fallback_oracle_regret_sum = 0.0;
    double fallback_oracle_max_regret = 0.0;
    unsigned long long compact_straight_candidates = 0;
    unsigned long long compact_dogleg_candidates = 0;
    unsigned long long straight_relief_path_candidates = 0;
    unsigned long long maze_fallback_candidates = 0;
    unsigned long long compact_straight_selected = 0;
    unsigned long long compact_dogleg_selected = 0;
    unsigned long long straight_relief_path_selected = 0;
    unsigned long long maze_fallback_selected = 0;
    unsigned long long candidate_trace_edges = 0;
    unsigned long long candidate_trace_rows = 0;
    unsigned long long candidate_trace_selected_rows = 0;
    unsigned long long candidate_trace_detail_rows = 0;
    unsigned long long candidate_topk_edges = 0;
    unsigned long long candidate_topk_rows = 0;
    unsigned long long candidate_topk_feasible_rows = 0;
    unsigned long long candidate_topk_kept_rows = 0;
    unsigned long long candidate_topk_overlay_better_edges = 0;
    unsigned long long candidate_topk_overlay_best_outside_topk = 0;
    double candidate_topk_regret_sum = 0.0;
    double candidate_topk_max_regret = 0.0;
    unsigned long long layer_oracle_edges = 0;
    unsigned long long layer_oracle_candidates = 0;
    unsigned long long layer_oracle_better_edges = 0;
    unsigned long long layer_oracle_missing_best_edges = 0;
    double layer_oracle_regret_sum = 0.0;
    double layer_oracle_max_regret = 0.0;
    unsigned long long small_tree_oracle_trees = 0;
    unsigned long long small_tree_oracle_skipped_trees = 0;
    unsigned long long small_tree_oracle_combinations = 0;
    unsigned long long small_tree_oracle_better_trees = 0;
    double small_tree_oracle_regret_sum = 0.0;
    double small_tree_oracle_max_regret = 0.0;
    unsigned long long edge_order_oracle_trees = 0;
    unsigned long long edge_order_oracle_skipped_trees = 0;
    unsigned long long edge_order_oracle_permutations = 0;
    unsigned long long edge_order_oracle_sensitive_trees = 0;
    double edge_order_oracle_objective_spread_sum = 0.0;
    double edge_order_oracle_max_objective_spread = 0.0;
    double edge_order_oracle_access_span_spread_sum = 0.0;
    double edge_order_oracle_via_span_spread_sum = 0.0;
    unsigned long long score_breakdown_samples = 0;
    double score_breakdown_pressure_total_sum = 0.0;
    double score_breakdown_wire_bottleneck_sum = 0.0;
    double score_breakdown_wire_background_bottleneck_sum = 0.0;
    double score_breakdown_wire_marginal_bottleneck_sum = 0.0;
    double score_breakdown_via_bottleneck_sum = 0.0;
    double score_breakdown_via_background_bottleneck_sum = 0.0;
    double score_breakdown_via_marginal_bottleneck_sum = 0.0;
    double score_breakdown_over_target_sum = 0.0;
    double score_breakdown_over_edge_sum = 0.0;
    double score_breakdown_fixed_via_sum = 0.0;
    double score_breakdown_fixed_wire_sum = 0.0;
    unsigned long long path_shadow_overlay_samples = 0;
    unsigned long long path_shadow_overlay_infeasible = 0;
    double path_shadow_overlay_independent_total_sum = 0.0;
    double path_shadow_overlay_total_sum = 0.0;
    double path_shadow_overlay_abs_delta_sum = 0.0;
    double path_shadow_overlay_max_abs_delta = 0.0;
    unsigned long long tree_shadow_overlay_samples = 0;
    unsigned long long tree_shadow_overlay_infeasible = 0;
    double tree_shadow_overlay_independent_total_sum = 0.0;
    double tree_shadow_overlay_total_sum = 0.0;
    double tree_shadow_overlay_abs_delta_sum = 0.0;
    double tree_shadow_overlay_max_abs_delta = 0.0;
    unsigned long long canonical_shadow_compare_nets = 0;
    unsigned long long canonical_shadow_compare_failed_nets = 0;
    unsigned long long canonical_shadow_compare_mismatch_nets = 0;
    unsigned long long canonical_shadow_compare_edges = 0;
    unsigned long long canonical_shadow_compare_mismatch_edges = 0;
    double canonical_shadow_compare_abs_delta_sum = 0.0;
    double canonical_shadow_compare_max_abs_delta = 0.0;
    unsigned long long canonical_shadow_overlap_overcount_edges = 0;
    unsigned long long canonical_shadow_missing_closure_edges = 0;
    double canonical_shadow_overlap_overcount_abs_delta_sum = 0.0;
    double canonical_shadow_missing_closure_abs_delta_sum = 0.0;
    unsigned long long canonical_shadow_append_rejected_pairs = 0;
    unsigned long long canonical_shadow_repaired_nets = 0;
    unsigned long long canonical_shadow_repaired_edges = 0;
    double canonical_shadow_repair_abs_delta_sum = 0.0;
    unsigned long long compact_overtarget_detour_audit_edges = 0;
    unsigned long long compact_overtarget_detour_audit_candidates = 0;
    unsigned long long compact_overtarget_detour_audit_better = 0;
    double compact_overtarget_detour_current_overlay_sum = 0.0;
    double compact_overtarget_detour_best_overlay_sum = 0.0;
    bool include_die_local_pressure = false;
    bool initialization_valid = false;

    void record_candidate_source(RsmtPhysicalCandidateSourceCpu source) {
        if (!stats_enabled) return;
        switch (source) {
        case RsmtPhysicalCandidateSourceCpu::CompactStraight:
            compact_straight_candidates++;
            break;
        case RsmtPhysicalCandidateSourceCpu::CompactDogleg:
            compact_dogleg_candidates++;
            break;
        case RsmtPhysicalCandidateSourceCpu::StraightRelief:
            straight_relief_path_candidates++;
            break;
        case RsmtPhysicalCandidateSourceCpu::MazeFallback:
            maze_fallback_candidates++;
            break;
        }
    }

    void record_selected_candidate_source(
        RsmtPhysicalCandidateSourceCpu source) {
        if (!stats_enabled) return;
        switch (source) {
        case RsmtPhysicalCandidateSourceCpu::CompactStraight:
            compact_straight_selected++;
            break;
        case RsmtPhysicalCandidateSourceCpu::CompactDogleg:
            compact_dogleg_selected++;
            break;
        case RsmtPhysicalCandidateSourceCpu::StraightRelief:
            straight_relief_path_selected++;
            break;
        case RsmtPhysicalCandidateSourceCpu::MazeFallback:
            maze_fallback_selected++;
            break;
        }
    }

    void record_path_score_breakdown(
        const RsmtPathScoreBreakdownCpu &breakdown) {
        if (!stats_enabled || !breakdown.feasible) return;
        score_breakdown_samples++;
        score_breakdown_pressure_total_sum += breakdown.pressure_total;
        score_breakdown_wire_bottleneck_sum +=
            breakdown.wire_bottleneck_charge;
        score_breakdown_wire_background_bottleneck_sum +=
            breakdown.wire_background_bottleneck_charge;
        score_breakdown_wire_marginal_bottleneck_sum +=
            breakdown.wire_marginal_bottleneck_charge;
        score_breakdown_via_bottleneck_sum +=
            breakdown.via_bottleneck_charge;
        score_breakdown_via_background_bottleneck_sum +=
            breakdown.via_background_bottleneck_charge;
        score_breakdown_via_marginal_bottleneck_sum +=
            breakdown.via_marginal_bottleneck_charge;
        score_breakdown_over_target_sum += breakdown.over_target_charge;
        score_breakdown_over_edge_sum += breakdown.over_edge_charge;
        score_breakdown_fixed_via_sum += breakdown.fixed_via_charge;
        score_breakdown_fixed_wire_sum += breakdown.fixed_wire_hop_charge;
    }

    void record_path_shadow_overlay_audit(
        const RsmtPathScoreBreakdownCpu &independent,
        const RsmtShadowOverlayScoreBreakdownCpu &overlay) {
        path_shadow_overlay_samples++;
        if (!independent.feasible || !overlay.feasible ||
            !std::isfinite(independent.total) ||
            !std::isfinite(overlay.total)) {
            path_shadow_overlay_infeasible++;
            return;
        }
        const double delta = overlay.total - independent.total;
        const double abs_delta = fabs(delta);
        path_shadow_overlay_independent_total_sum += independent.total;
        path_shadow_overlay_total_sum += overlay.total;
        path_shadow_overlay_abs_delta_sum += abs_delta;
        path_shadow_overlay_max_abs_delta =
            max(path_shadow_overlay_max_abs_delta, abs_delta);
    }

    void initialize(vector<float> *demand,
                    const vector<float> *capacity) {
        initialization_valid = false;
        demand_cpu = demand;
        capacity_cpu = capacity;
        cache = &ensure_host_edge_cost_cache_cpu();
        gcell_y = max(1, canonical_grid_y());
        int gcell_count = max(1, MAX_X * gcell_y);
        edge_demand.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
        official_wire_edge_demand.assign((size_t)TOTAL_GRID_SIZE, 0.0);
        ordinary_via_shadow_edge_demand.assign(
            (size_t)TOTAL_GRID_SIZE, 0.0);
        physical_access_cell_demand.clear();
        physical_access_cell_capacity.clear();
        physical_access_cell_demand_read_view = nullptr;
        physical_access_cell_capacity_read_view = nullptr;
        physical_access_background_overlay = nullptr;
        physical_access_search_enabled = false;
        negotiated_history = nullptr;
        physical_access_negotiated_history = nullptr;
        ordinary_via_negotiated_history = nullptr;
        // The all-net forecast is opt-in and can be large on the contest's
        // biggest cases.  Keep the ledger unallocated on the normal path; the
        // Initial route-slot build entry sizes it only after the
        // forecast mode has been validated.
        initial_wire_forecast.reset(0, 0);
        gcell_demand.assign(gcell_count, 0.0);
        gcell_capacity.assign(gcell_count, 0.0);
        die_count = 0;
        if (three_d_enabled && three_d_layer_to_die != nullptr) {
            int max_die = -1;
            for (int l = 0; l < L; ++l)
                max_die = max(max_die, three_d_layer_to_die[l]);
            die_count = max(0, max_die + 1);
        }
        if (die_count > 0) {
            die_gcell_demand.assign((size_t)die_count * gcell_count, 0.0);
            die_gcell_capacity.assign((size_t)die_count * gcell_count, 0.0);
        } else {
            die_gcell_demand.clear();
            die_gcell_capacity.clear();
        }
        int n = capacity_cpu != nullptr
            ? min((int)capacity_cpu->size(), TOTAL_GRID_SIZE)
            : TOTAL_GRID_SIZE;
        for (int idx = 0; idx < n; ++idx) {
            if (!cache->routable[idx]) continue;
            GridCoord gc = IDX_decode(idx);
            if (gc.x < 0 || gc.x >= MAX_X || gc.y < 0 || gc.y >= gcell_y)
                continue;
            const double raw_capacity = capacity_cpu != nullptr
                ? static_cast<double>((*capacity_cpu)[idx]) : 0.0;
            const double raw_demand = demand_cpu != nullptr &&
                    idx < static_cast<int>(demand_cpu->size())
                ? static_cast<double>((*demand_cpu)[idx]) : 0.0;
            const f3dgr::InitialRoutingEdgeResourceState state =
                f3dgr::classifyInitialRoutingEdgeResource(
                    raw_demand, raw_capacity);
            if (!state.valid) return;
            int gidx = gc.x * gcell_y + gc.y;
            int die_gidx = die_gcell_idx_for_edge(idx);
            // Record all existing demand, including demand on a zero-capacity
            // edge.  Otherwise whole-net removal sees a zero background and
            // cannot legally subtract the legacy route that needs repair.
            gcell_demand[gidx] += state.demand;
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_demand.size())
                die_gcell_demand[die_gidx] += state.demand;
            edge_demand[idx] = static_cast<float>(state.demand);
            official_wire_edge_demand[idx] = state.demand;

            // Capacity remains a separate availability fact.  Zero-capacity
            // resources contribute no capacity and downstream hard gates still
            // forbid an after-image from using them.
            if (state.has_positive_capacity) {
                gcell_capacity[gidx] += state.capacity;
                if (die_gidx >= 0 &&
                    die_gidx < (int)die_gcell_capacity.size())
                    die_gcell_capacity[die_gidx] += state.capacity;
            }
        }
        initialization_valid = true;
    }

    bool ready() const {
        return initialization_valid && cache != nullptr &&
               !gcell_capacity.empty();
    }

    const vector<double>& physical_access_demand_for_read() const {
        return physical_access_cell_demand_read_view != nullptr
            ? *physical_access_cell_demand_read_view
            : physical_access_cell_demand;
    }

    const vector<double>& physical_access_capacity_for_read() const {
        return physical_access_cell_capacity_read_view != nullptr
            ? *physical_access_cell_capacity_read_view
            : physical_access_cell_capacity;
    }

    double official_wire_background_demand(int idx) const {
        if (idx < 0 || idx >= (int)official_wire_edge_demand.size())
            return 0.0;
        return max(0.0, official_wire_edge_demand[idx]) +
               initial_wire_forecast.demand(idx);
    }

    int route_edge_idx(int l, int x, int y) const {
        if (l < 0 || l >= L || !IDX_in_bounds(l, x, y))
            return -1;
        int idx = IDX(l, x, y);
        if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
            cache == nullptr || !cache->routable[idx])
            return -1;
        return idx;
    }

    int gcell_idx_for_edge(int idx) const {
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || gcell_y <= 0)
            return -1;
        GridCoord gc = IDX_decode(idx);
        if (gc.x < 0 || gc.x >= MAX_X || gc.y < 0 || gc.y >= gcell_y)
            return -1;
        int gidx = gc.x * gcell_y + gc.y;
        if (gidx < 0 || gidx >= (int)gcell_capacity.size())
            return -1;
        return gidx;
    }

    int die_gcell_idx_for_edge(int idx) const {
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || die_count <= 0 ||
            three_d_layer_to_die == nullptr)
            return -1;
        GridCoord gc = IDX_decode(idx);
        if (gc.l < 0 || gc.l >= L || gc.x < 0 || gc.x >= MAX_X ||
            gc.y < 0 || gc.y >= gcell_y)
            return -1;
        int die = three_d_layer_to_die[gc.l];
        if (die < 0 || die >= die_count) return -1;
        int gidx = gc.x * gcell_y + gc.y;
        if (gidx < 0 || gidx >= (int)gcell_capacity.size())
            return -1;
        int die_gidx = die * (int)gcell_capacity.size() + gidx;
        if (die_gidx < 0 || die_gidx >= (int)die_gcell_capacity.size())
            return -1;
        return die_gidx;
    }

    bool route_edge_has_positive_capacity(int idx) const {
        if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
            cache == nullptr || !cache->routable[idx])
            return false;
        if (capacity_cpu == nullptr) return true;
        if (idx >= (int)capacity_cpu->size()) return false;
        return (double)(*capacity_cpu)[idx] > 0.001;
    }

    bool segment_has_positive_capacity(int l,
                                       int x0,
                                       int y0,
                                       int x1,
                                       int y1) const {
        if (!ready() || l < 0 || l >= L) return false;
        if (x0 != x1 && y0 != y1) return false;
        if (x0 == x1 && y0 == y1) return true;
        bool any = false;
        auto visit_edge = [&] (int x, int y) {
            int idx = route_edge_idx(l, x, y);
            if (!route_edge_has_positive_capacity(idx)) return false;
            any = true;
            return true;
        };
        if (x0 != x1) {
            int y = y0;
            int lo = min(x0, x1), hi = max(x0, x1);
            for (int x = lo; x < hi; ++x)
                if (!visit_edge(x, y)) return false;
        } else {
            int x = x0;
            int lo = min(y0, y1), hi = max(y0, y1);
            for (int y = lo; y < hi; ++y)
                if (!visit_edge(x, y)) return false;
        }
        return any;
    }

    bool add_projected_edge_pressure(int idx,
                                     double units,
                                     double &max_projected_ratio,
                                     double &max_background_ratio,
                                     double &max_edge_ratio,
                                     double &over_target_sum,
                                     double &over_edge_sum,
                                     double &edge_ratio_sum,
                                     int &touched,
                                     bool &blocked) const {
        if (!route_edge_has_positive_capacity(idx)) {
            blocked = true;
            return false;
        }
        int gidx = gcell_idx_for_edge(idx);
        if (gidx < 0) {
            blocked = true;
            return false;
        }
        double gcap = gcell_capacity[gidx];
        if (gcap <= 0.001) {
            blocked = true;
            return false;
        }
        double projected_units = max(0.0, units);
        double background_ratio = gcell_demand[gidx] / gcap;
        double gratio = (gcell_demand[gidx] + projected_units) / gcap;
        double projected_ratio = gratio;
        over_target_sum +=
            max(0.0, projected_ratio - p1_max_gcell_target_ratio_cpu());
        int die_gidx = die_gcell_idx_for_edge(idx);
        if (include_die_local_pressure && die_gidx >= 0 &&
            die_gidx < (int)die_gcell_capacity.size() &&
            die_gidx < (int)die_gcell_demand.size()) {
            double die_cap = die_gcell_capacity[die_gidx];
            if (die_cap > 0.001) {
                double die_background_ratio =
                    die_gcell_demand[die_gidx] / die_cap;
                double die_ratio =
                    (die_gcell_demand[die_gidx] + projected_units) / die_cap;
                background_ratio = max(background_ratio, die_background_ratio);
                projected_ratio = max(projected_ratio, die_ratio);
                over_target_sum +=
                    0.50 * max(0.0, die_ratio - p1_max_gcell_target_ratio_cpu());
            }
        }
        max_projected_ratio = max(max_projected_ratio, projected_ratio);
        if (capacity_cpu != nullptr && idx < (int)capacity_cpu->size()) {
            double ecap = max(0.0, (double)(*capacity_cpu)[idx]);
            if (ecap <= 0.001) {
                blocked = true;
                return false;
            }
            double edem = idx < (int)edge_demand.size()
                ? max(0.0, (double)edge_demand[idx]) : 0.0;
            double edge_background_ratio = edem / ecap;
            double eratio = (edem + projected_units) / ecap;
            background_ratio = max(background_ratio, edge_background_ratio);
            max_edge_ratio = max(max_edge_ratio, eratio);
            over_edge_sum += max(0.0, eratio - 1.0);
            edge_ratio_sum += eratio;
        }
        max_background_ratio = max(max_background_ratio, background_ratio);
        touched++;
        return true;
    }


    bool via_step_area_deltas(int l0,
                              int l1,
                              int x,
                              int y,
                              vector<pair<int, double>> &deltas,
                              double units) const {
        deltas.clear();
        if (!ready() || units <= 0.0) return false;
        if (!add_via_deltas_cpu(deltas, l0, l1, x, y, units))
            return false;
        if (deltas.empty()) return false;
        for (const auto &delta : deltas) {
            if (delta.second <= 1e-12) continue;
            int idx = delta.first;
            if (idx < 0 || idx >= TOTAL_GRID_SIZE)
                return false;
            if (cache == nullptr || !cache->routable[idx])
                return false;
            if (capacity_cpu != nullptr) {
                if (idx >= (int)capacity_cpu->size() ||
                    (double)(*capacity_cpu)[idx] <= 0.001)
                    return false;
            }
        }
        return true;
    }

    // Final authoritative replay keeps every valid positive-capacity landing
    // delta and drops only unavailable landing edges.  Whole-net Initial DP
    // uses the same partial-shadow contract so proposal scoring and committed
    // background state cannot diverge on boundary/zero-capacity landings.
    bool available_via_step_area_deltas(
        int l0,
        int l1,
        int x,
        int y,
        vector<pair<int, double>> &deltas,
        double units) const {
        deltas.clear();
        if (!ready() || units <= 0.0) return false;
        const int min_l = min(l0, l1);
        const int max_l = max(l0, l1);
        if (min_l < 0 || max_l >= L || min_l == max_l ||
            !isLegalLayerIntervalUnified(min_l, max_l))
            return false;
        for (int layer = min_l; layer <= max_l; ++layer)
            if (!IDX_in_bounds(layer, x, y)) return false;

        if (f3dgr::routing_objective::config().enabled) {
            vector<pair<int, double>> cuts;
            for (int lo = min_l; lo < max_l; ++lo)
                if (!isDieCrossingAdjacent(lo,lo+1))
                    cuts.push_back({IDX(lo,x,y), units});
            return capacity_cpu != nullptr &&
                build_ordinary_via_shadow_union_cpu(cuts, *capacity_cpu, deltas);
        }

        vector<pair<int, double>> raw;
        int transition = min_l;
        while (transition < max_l) {
            if (isDieCrossingAdjacent(transition, transition + 1)) {
                ++transition;
                continue;
            }
            const int run_lower = transition;
            while (transition < max_l &&
                   !isDieCrossingAdjacent(transition, transition + 1))
                ++transition;
            const int run_upper = transition;

            // Missing landing geometry on one side is not via illegality.
            // Outer stack endpoints use the technology-derived landing model;
            // strict interior layers reserve a fixed half-track once.
            vector<pair<int, double>> landing;
            if (add_ordinary_via_landing_shadow_deltas_cpu(
                    landing, run_lower, x, y, units))
                raw.insert(raw.end(), landing.begin(), landing.end());
            landing.clear();
            if (add_ordinary_via_landing_shadow_deltas_cpu(
                    landing, run_upper, x, y, units))
                raw.insert(raw.end(), landing.begin(), landing.end());
            (void)f3dgr::visitOrdinaryViaStackInteriorLayers(
                run_lower, run_upper, units,
                [&] (int layer, double track_demand) {
                    vector<pair<int, double>> interior;
                    if (add_ordinary_via_fixed_track_shadow_deltas_cpu(
                            interior, layer, x, y, track_demand))
                        raw.insert(raw.end(), interior.begin(), interior.end());
                    return true;
                });
        }
        deltas.reserve(raw.size());
        for (const auto &delta : raw) {
            if (delta.second > 1e-12 &&
                route_edge_has_positive_capacity(delta.first))
                deltas.push_back(delta);
        }
        return true;
    }

    static RsmtPressureScoreBreakdownCpu make_pressure_score_breakdown(
        double max_projected_ratio,
        double max_background_ratio,
        double max_edge_ratio,
        double over_target_sum,
        double over_edge_sum,
        double edge_ratio_sum,
        int touched) {
        RsmtPressureScoreBreakdownCpu out;
        if (touched <= 0) return out;
        const double avg_edge_ratio = edge_ratio_sum / (double)touched;
        const double bottleneck_ratio =
            max(max_projected_ratio, max_edge_ratio);
        const double background_bottleneck_ratio =
            min(max(0.0, max_background_ratio), bottleneck_ratio);
        out.feasible = true;
        out.bottleneck_charge = 1000000.0 * bottleneck_ratio;
        out.background_bottleneck_charge =
            1000000.0 * background_bottleneck_ratio;
        out.marginal_bottleneck_charge =
            max(0.0,
                out.bottleneck_charge -
                out.background_bottleneck_charge);
        out.over_target_charge = 2500.0 * over_target_sum;
        out.over_edge_charge = 2500.0 * over_edge_sum;
        out.average_ratio_charge = 250.0 * avg_edge_ratio;
        out.touched_edge_charge = 0.01 * (double)touched;
        out.touched_edges = touched;
        out.total = out.bottleneck_charge +
                    out.over_target_charge +
                    out.over_edge_charge +
                    out.average_ratio_charge +
                    out.touched_edge_charge;
        return out;
    }

    RsmtPressureScoreBreakdownCpu segment_score_breakdown(
        int l,
        int x0,
        int y0,
        int x1,
        int y1,
        double units) const {
        if (!ready() || units <= 0.0 || l < 0 || l >= L)
            return {};
        if (x0 != x1 && y0 != y1) return {};
        if (x0 == x1 && y0 == y1) {
            RsmtPressureScoreBreakdownCpu out;
            out.feasible = true;
            out.total = 0.0;
            return out;
        }
        double max_projected_ratio = 0.0;
        double max_background_ratio = 0.0;
        double max_edge_ratio = 0.0;
        double over_target_sum = 0.0;
        double over_edge_sum = 0.0;
        double edge_ratio_sum = 0.0;
        int touched = 0;
        bool blocked = false;
        auto visit_edge = [&] (int x, int y) {
            int idx = route_edge_idx(l, x, y);
            add_projected_edge_pressure(
                idx, units, max_projected_ratio, max_background_ratio,
                max_edge_ratio, over_target_sum, over_edge_sum,
                edge_ratio_sum, touched, blocked);
        };
        if (x0 != x1) {
            int y = y0;
            int lo = min(x0, x1), hi = max(x0, x1);
            for (int x = lo; x < hi; ++x) visit_edge(x, y);
        } else {
            int x = x0;
            int lo = min(y0, y1), hi = max(y0, y1);
            for (int y = lo; y < hi; ++y) visit_edge(x, y);
        }
        if (blocked) return {};
        return make_pressure_score_breakdown(
            max_projected_ratio, max_background_ratio, max_edge_ratio,
            over_target_sum, over_edge_sum, edge_ratio_sum, touched);
    }

    double segment_score(int l,
                         int x0,
                         int y0,
                         int x1,
                         int y1,
                         double units) const {
        const RsmtPressureScoreBreakdownCpu breakdown =
            segment_score_breakdown(l, x0, y0, x1, y1, units);
        return breakdown.feasible ? breakdown.total : 1.0e100;
    }

    // Exact positive-capacity Total Overflow increment for the same-layer
    // wire edges in one candidate.  Ordinary-via landing shadows are omitted
    // deliberately: OpenROAD's reported GRT overflow counts wire demand, not
    // the separate via proxy.  Deltas are unioned by physical edge before the
    // hinge is evaluated so repeated segments inside one candidate cannot be
    // scored independently.
    double path_wire_total_overflow_delta(
        const vector<int> &path,
        double units) const {
        if (!ready() || path.size() < 2 || units <= 0.0)
            return std::numeric_limits<double>::infinity();
        const vector<int> score_nodes =
            materialization_score_path_compact_collinear_cpu(path);
        if (score_nodes.size() < 2)
            return std::numeric_limits<double>::infinity();
        unordered_map<int, double> edge_delta;
        for (size_t i = 1; i < score_nodes.size(); ++i) {
            const int a = score_nodes[i - 1];
            const int b = score_nodes[i];
            if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
                b >= TOTAL_GRID_SIZE || !route_pair_geometry_legal_cpu(a, b))
                return std::numeric_limits<double>::infinity();
            if (a == b) continue;
            const GridCoord ca = IDX_decode(a);
            const GridCoord cb = IDX_decode(b);
            if (ca.l != cb.l) {
                if (ca.x != cb.x || ca.y != cb.y ||
                    rsmt_route_node_die_cpu(a) != rsmt_route_node_die_cpu(b))
                    return std::numeric_limits<double>::infinity();
                continue;
            }
            if (ca.x != cb.x && ca.y != cb.y)
                return std::numeric_limits<double>::infinity();
            auto add_wire_edge = [&] (int x, int y) {
                const int idx = route_edge_idx(ca.l, x, y);
                if (!route_edge_has_positive_capacity(idx)) return false;
                edge_delta[idx] += units;
                return true;
            };
            if (ca.x != cb.x) {
                for (int x = min(ca.x, cb.x); x < max(ca.x, cb.x); ++x)
                    if (!add_wire_edge(x, ca.y))
                        return std::numeric_limits<double>::infinity();
            } else {
                for (int y = min(ca.y, cb.y); y < max(ca.y, cb.y); ++y)
                    if (!add_wire_edge(ca.x, y))
                        return std::numeric_limits<double>::infinity();
            }
        }
        double delta_tof = 0.0;
        for (const auto &entry : edge_delta) {
            const int idx = entry.first;
            if (capacity_cpu == nullptr || idx < 0 ||
                idx >= (int)capacity_cpu->size() ||
                idx >= (int)edge_demand.size())
                return std::numeric_limits<double>::infinity();
            const double cap = max(0.0, (double)(*capacity_cpu)[idx]);
            if (cap <= 0.001)
                return std::numeric_limits<double>::infinity();
            const double before_demand =
                official_wire_background_demand(idx);
            f3dgr::RoutingOfficialOverflowTerms overflow_delta;
            if (!f3dgr::computeRoutingOfficialOverflowDelta(
                    before_demand, entry.second, cap, overflow_delta))
                return std::numeric_limits<double>::infinity();
            delta_tof += overflow_delta.total();
        }
        return delta_tof;
    }

    bool via_step_has_positive_capacity(int l0,
                                        int l1,
                                        int x,
                                        int y) const {
        vector<pair<int, double>> deltas;
        return via_step_area_deltas(l0, l1, x, y, deltas, 1.0);
    }

    RsmtPressureScoreBreakdownCpu via_step_score_breakdown(
        int l0,
        int l1,
        int x,
        int y,
        double units) const {
        if (!ready() || units <= 0.0) return {};
        vector<pair<int, double>> via_deltas;
        if (!via_step_area_deltas(l0, l1, x, y, via_deltas, units))
            return {};
        double max_projected_ratio = 0.0;
        double max_background_ratio = 0.0;
        double max_edge_ratio = 0.0;
        double over_target_sum = 0.0;
        double over_edge_sum = 0.0;
        double edge_ratio_sum = 0.0;
        int touched = 0;
        bool blocked = false;
        for (const auto &delta : via_deltas) {
            if (delta.second <= 1e-12) continue;
            add_projected_edge_pressure(
                delta.first, delta.second, max_projected_ratio,
                max_background_ratio, max_edge_ratio, over_target_sum,
                over_edge_sum, edge_ratio_sum, touched, blocked);
            if (blocked) return {};
        }
        return make_pressure_score_breakdown(
            max_projected_ratio, max_background_ratio, max_edge_ratio,
            over_target_sum, over_edge_sum, edge_ratio_sum, touched);
    }

    double via_step_score(int l0,
                          int l1,
                          int x,
                          int y,
                          double units) const {
        const RsmtPressureScoreBreakdownCpu breakdown =
            via_step_score_breakdown(l0, l1, x, y, units);
        return breakdown.feasible ? breakdown.total : 1.0e100;
    }

    static bool materialization_collinear_middle_node_cpu(int a,
                                                          int b,
                                                          int c) {
        if (a < 0 || b < 0 || c < 0 ||
            a >= TOTAL_GRID_SIZE || b >= TOTAL_GRID_SIZE ||
            c >= TOTAL_GRID_SIZE)
            return false;
        if (a == b || b == c) return true;
        if (a == c) return false;
        GridCoord ca = IDX_decode(a);
        GridCoord cb = IDX_decode(b);
        GridCoord cc = IDX_decode(c);
        if (ca.l != cb.l || cb.l != cc.l) return false;
        if (ca.x == cb.x && cb.x == cc.x) {
            return cb.y >= min(ca.y, cc.y) && cb.y <= max(ca.y, cc.y);
        }
        if (ca.y == cb.y && cb.y == cc.y) {
            return cb.x >= min(ca.x, cc.x) && cb.x <= max(ca.x, cc.x);
        }
        return false;
    }

    static vector<int> materialization_score_path_compact_collinear_cpu(
        const vector<int> &path) {
        vector<int> compact;
        compact.reserve(path.size());
        for (int node : path) {
            if (!compact.empty() && compact.back() == node)
                continue;
            compact.push_back(node);
            while (compact.size() >= 3) {
                const size_t n = compact.size();
                if (!materialization_collinear_middle_node_cpu(
                        compact[n - 3], compact[n - 2], compact[n - 1]))
                    break;
                const int last = compact[n - 1];
                compact.pop_back();
                compact.back() = last;
            }
        }
        return compact;
    }

    RsmtPathScoreBreakdownCpu score_path_breakdown(
        const vector<int> &path,
        double units) const {
        if (path.size() < 2 || units <= 0.0) return {};
        const vector<int> score_nodes =
            materialization_score_path_compact_collinear_cpu(path);
        if (score_nodes.size() < 2) return {};
        RsmtPathScoreBreakdownCpu out;
        double total_score = 0.0;
        int wires = 0;
        int vias = 0;
        for (size_t i = 1; i < score_nodes.size(); ++i) {
            int a = score_nodes[i - 1], b = score_nodes[i];
            if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
                b >= TOTAL_GRID_SIZE || !route_pair_geometry_legal_cpu(a, b))
                return {};
            if (a == b) continue;
            GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
            if (ca.l == cb.l) {
                if (ca.x != cb.x && ca.y != cb.y) return {};
                const RsmtPressureScoreBreakdownCpu seg_score =
                    segment_score_breakdown(
                    ca.l, ca.x, ca.y, cb.x, cb.y, units);
                if (!seg_score.feasible || seg_score.total >= 1.0e90)
                    return {};
                total_score += seg_score.total;
                out.pressure_total += seg_score.total;
                out.wire_bottleneck_charge +=
                    seg_score.bottleneck_charge;
                out.wire_background_bottleneck_charge +=
                    seg_score.background_bottleneck_charge;
                out.wire_marginal_bottleneck_charge +=
                    seg_score.marginal_bottleneck_charge;
                out.over_target_charge += seg_score.over_target_charge;
                out.over_edge_charge += seg_score.over_edge_charge;
                out.average_ratio_charge +=
                    seg_score.average_ratio_charge;
                out.touched_edge_charge += seg_score.touched_edge_charge;
                out.wire_segments++;
                const int wire_hops = abs(ca.x - cb.x) + abs(ca.y - cb.y);
                wires += wire_hops;
                out.wire_hops += wire_hops;
            } else {
                if (rsmt_route_node_die_cpu(a) != rsmt_route_node_die_cpu(b) ||
                    ca.x != cb.x || ca.y != cb.y)
                    return {};
                const int layer_span = abs(ca.l - cb.l);
                // Ordinary-via capacity is a track/enclosure pressure proxy,
                // not a cut-capacity legality map.  A missing proxy therefore
                // receives the same finite penalty used by endpoint access;
                // geometry and die-boundary violations remain hard failures.
                const RsmtPressureScoreBreakdownCpu via_score =
                    via_step_score_breakdown(
                        ca.l, cb.l, ca.x, ca.y, units);
                const double via_pressure_cost =
                    via_score.feasible ? via_score.total : 1.0e100;
                const double soft_via_cost =
                    rsmt_soft_via_access_resource_cost_cpu(
                        via_pressure_cost, layer_span);
                total_score += soft_via_cost;
                out.pressure_total += soft_via_cost;
                if (via_score.feasible) {
                    out.via_bottleneck_charge +=
                        via_score.bottleneck_charge;
                    out.via_background_bottleneck_charge +=
                        via_score.background_bottleneck_charge;
                    out.via_marginal_bottleneck_charge +=
                        via_score.marginal_bottleneck_charge;
                    out.over_target_charge +=
                        via_score.over_target_charge;
                    out.over_edge_charge += via_score.over_edge_charge;
                    out.average_ratio_charge +=
                        via_score.average_ratio_charge;
                    out.touched_edge_charge +=
                        via_score.touched_edge_charge;
                } else {
                    out.via_bottleneck_charge += soft_via_cost;
                    out.via_marginal_bottleneck_charge += soft_via_cost;
                }
                out.same_die_via_layer_span += layer_span;
                vias += layer_span;
            }
        }
        if (total_score <= 0.0) return {};
        out.fixed_via_charge = rsmt_via_access_penalty_cpu() * (double)vias;
        out.fixed_wire_hop_charge = rsmt_wire_hop_penalty_cpu() * (double)wires;
        out.total = total_score + out.fixed_via_charge +
                    out.fixed_wire_hop_charge;
        out.feasible = true;
        return out;
    }

    double score_path(const vector<int> &path, double units) const {
        const RsmtPathScoreBreakdownCpu breakdown =
            score_path_breakdown(path, units);
        return breakdown.feasible ? breakdown.total : 1.0e100;
    }

    RsmtPressureScoreBreakdownCpu score_shadow_overlay_pressure_breakdown(
        const vector<pair<int, double>> &raw_deltas) const {
        RsmtPressureScoreBreakdownCpu empty;
        empty.feasible = true;
        empty.total = 0.0;
        if (!ready()) return {};
        if (raw_deltas.empty()) return empty;

        unordered_map<int, double> edge_delta;
        edge_delta.reserve(raw_deltas.size() * 2 + 1);
        vector<int> touched_edges;
        touched_edges.reserve(raw_deltas.size());
        for (const auto &raw : raw_deltas) {
            if (fabs(raw.second) <= 1.0e-12) continue;
            const int idx = raw.first;
            if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                cache == nullptr || !cache->routable[idx])
                return {};
            if (raw.second > 0.0 && !route_edge_has_positive_capacity(idx))
                return {};
            auto inserted = edge_delta.emplace(idx, 0.0);
            if (inserted.second) touched_edges.push_back(idx);
            inserted.first->second += raw.second;
        }
        if (touched_edges.empty()) return empty;

        unordered_map<int, double> gcell_delta;
        unordered_map<int, double> die_gcell_delta;
        gcell_delta.reserve(touched_edges.size() * 2 + 1);
        die_gcell_delta.reserve(touched_edges.size() * 2 + 1);
        for (int idx : touched_edges) {
            const double delta = edge_delta[idx];
            if (fabs(delta) <= 1.0e-12) continue;
            int gidx = gcell_idx_for_edge(idx);
            if (gidx < 0) return {};
            gcell_delta[gidx] += delta;
            int die_gidx = die_gcell_idx_for_edge(idx);
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_capacity.size())
                die_gcell_delta[die_gidx] += delta;
        }

        double max_projected_ratio = 0.0;
        double max_background_ratio = 0.0;
        double max_edge_ratio = 0.0;
        double over_target_sum = 0.0;
        double over_edge_sum = 0.0;
        double edge_ratio_sum = 0.0;
        int touched = 0;
        for (int idx : touched_edges) {
            const double delta = edge_delta[idx];
            if (fabs(delta) <= 1.0e-12) continue;
            int gidx = gcell_idx_for_edge(idx);
            if (gidx < 0) return {};
            const double gcap = gcell_capacity[gidx];
            if (gcap <= 0.001) return {};
            const double g_delta = gcell_delta[gidx];
            const double background_ratio =
                max(0.0, gcell_demand[gidx]) / gcap;
            double projected_ratio =
                max(0.0, gcell_demand[gidx] + g_delta) / gcap;
            double max_local_background_ratio = background_ratio;
            over_target_sum +=
                max(0.0, projected_ratio - p1_max_gcell_target_ratio_cpu());

            int die_gidx = die_gcell_idx_for_edge(idx);
            if (include_die_local_pressure && die_gidx >= 0 &&
                die_gidx < (int)die_gcell_capacity.size() &&
                die_gidx < (int)die_gcell_demand.size()) {
                const double die_cap = die_gcell_capacity[die_gidx];
                if (die_cap > 0.001) {
                    const double die_delta = die_gcell_delta[die_gidx];
                    const double die_background_ratio =
                        max(0.0, die_gcell_demand[die_gidx]) / die_cap;
                    const double die_ratio =
                        max(0.0, die_gcell_demand[die_gidx] + die_delta) /
                        die_cap;
                    max_local_background_ratio =
                        max(max_local_background_ratio, die_background_ratio);
                    projected_ratio = max(projected_ratio, die_ratio);
                    over_target_sum +=
                        0.50 * max(
                            0.0,
                            die_ratio - p1_max_gcell_target_ratio_cpu());
                }
            }

            max_projected_ratio = max(max_projected_ratio, projected_ratio);
            if (capacity_cpu != nullptr && idx < (int)capacity_cpu->size()) {
                const double ecap = max(0.0, (double)(*capacity_cpu)[idx]);
                if (ecap <= 0.001) return {};
                const double edem = idx < (int)edge_demand.size()
                    ? max(0.0, (double)edge_demand[idx]) : 0.0;
                const double edge_background_ratio = edem / ecap;
                const double eratio = max(0.0, edem + delta) / ecap;
                max_local_background_ratio =
                    max(max_local_background_ratio, edge_background_ratio);
                max_edge_ratio = max(max_edge_ratio, eratio);
                over_edge_sum += max(0.0, eratio - 1.0);
                edge_ratio_sum += eratio;
            }
            max_background_ratio =
                max(max_background_ratio, max_local_background_ratio);
            touched++;
        }
        if (touched <= 0) return empty;
        return make_pressure_score_breakdown(
            max_projected_ratio, max_background_ratio, max_edge_ratio,
            over_target_sum, over_edge_sum, edge_ratio_sum, touched);
    }

    bool append_path_shadow_overlay_deltas(
        const vector<int> &path,
        double units,
        vector<pair<int, double>> &deltas,
        RsmtShadowOverlayScoreBreakdownCpu &out) const {
        if (path.size() < 2 || units <= 0.0) return false;
        const vector<int> score_nodes =
            materialization_score_path_compact_collinear_cpu(path);
        if (score_nodes.size() < 2) return false;
        out.path_count++;
        for (size_t i = 1; i < score_nodes.size(); ++i) {
            int a = score_nodes[i - 1], b = score_nodes[i];
            if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
                b >= TOTAL_GRID_SIZE || !route_pair_geometry_legal_cpu(a, b))
                return false;
            if (a == b) continue;
            GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
            if (ca.l == cb.l) {
                if (ca.x != cb.x && ca.y != cb.y) return false;
                const int wire_hops = abs(ca.x - cb.x) + abs(ca.y - cb.y);
                if (wire_hops <= 0) continue;
                auto add_wire_delta = [&] (int x, int y) {
                    int idx = route_edge_idx(ca.l, x, y);
                    if (!route_edge_has_positive_capacity(idx)) return false;
                    deltas.push_back({idx, units});
                    return true;
                };
                if (ca.x != cb.x) {
                    const int lo = min(ca.x, cb.x);
                    const int hi = max(ca.x, cb.x);
                    for (int x = lo; x < hi; ++x)
                        if (!add_wire_delta(x, ca.y)) return false;
                } else {
                    const int lo = min(ca.y, cb.y);
                    const int hi = max(ca.y, cb.y);
                    for (int y = lo; y < hi; ++y)
                        if (!add_wire_delta(ca.x, y)) return false;
                }
                out.wire_hops += wire_hops;
            } else {
                if (rsmt_route_node_die_cpu(a) != rsmt_route_node_die_cpu(b) ||
                    ca.x != cb.x || ca.y != cb.y)
                    return false;
                const int layer_span = abs(ca.l - cb.l);
                vector<pair<int, double>> via_deltas;
                if (via_step_area_deltas(
                        ca.l, cb.l, ca.x, ca.y, via_deltas, units)) {
                    deltas.insert(
                        deltas.end(), via_deltas.begin(), via_deltas.end());
                } else {
                    out.zero_proxy_charge +=
                        kRsmtViaZeroProxyPenaltyCpu * (double)layer_span;
                }
                out.same_die_via_layer_span += layer_span;
            }
        }
        return true;
    }

    RsmtShadowOverlayScoreBreakdownCpu score_paths_shadow_overlay_breakdown(
        const vector<vector<int>> &paths,
        double units) const {
        RsmtShadowOverlayScoreBreakdownCpu out;
        if (paths.empty() || units <= 0.0) return out;
        vector<pair<int, double>> deltas;
        for (const auto &path : paths) {
            if (!append_path_shadow_overlay_deltas(path, units, deltas, out))
                return {};
        }
        const RsmtPressureScoreBreakdownCpu pressure =
            score_shadow_overlay_pressure_breakdown(deltas);
        if (!pressure.feasible || pressure.total >= 1.0e90)
            return {};
        out.pressure_total = pressure.total + out.zero_proxy_charge;
        out.bottleneck_charge = pressure.bottleneck_charge;
        out.background_bottleneck_charge =
            pressure.background_bottleneck_charge;
        out.marginal_bottleneck_charge =
            pressure.marginal_bottleneck_charge;
        out.over_target_charge = pressure.over_target_charge;
        out.over_edge_charge = pressure.over_edge_charge;
        out.average_ratio_charge = pressure.average_ratio_charge;
        out.touched_edge_charge = pressure.touched_edge_charge;
        out.touched_edges = pressure.touched_edges;
        out.fixed_via_charge =
            rsmt_via_access_penalty_cpu() *
            (double)out.same_die_via_layer_span;
        out.fixed_wire_hop_charge = rsmt_wire_hop_penalty_cpu() * (double)out.wire_hops;
        out.total = out.pressure_total + out.fixed_via_charge +
                    out.fixed_wire_hop_charge;
        out.feasible = true;
        return out;
    }

    RsmtShadowOverlayScoreBreakdownCpu score_path_shadow_overlay_breakdown(
        const vector<int> &path,
        double units) const {
        vector<vector<int>> paths;
        paths.push_back(path);
        return score_paths_shadow_overlay_breakdown(paths, units);
    }

    void record_tree_shadow_overlay_audit(
        const vector<vector<int>> &paths,
        double units) {
        tree_shadow_overlay_samples++;
        double independent_total = 0.0;
        for (const auto &path : paths) {
            const RsmtPathScoreBreakdownCpu independent =
                score_path_breakdown(path, units);
            if (!independent.feasible || !std::isfinite(independent.total)) {
                tree_shadow_overlay_infeasible++;
                return;
            }
            independent_total += independent.total;
        }
        const RsmtShadowOverlayScoreBreakdownCpu overlay =
            score_paths_shadow_overlay_breakdown(paths, units);
        if (!overlay.feasible || !std::isfinite(overlay.total)) {
            tree_shadow_overlay_infeasible++;
            return;
        }
        const double delta = overlay.total - independent_total;
        const double abs_delta = fabs(delta);
        tree_shadow_overlay_independent_total_sum += independent_total;
        tree_shadow_overlay_total_sum += overlay.total;
        tree_shadow_overlay_abs_delta_sum += abs_delta;
        tree_shadow_overlay_max_abs_delta =
            max(tree_shadow_overlay_max_abs_delta, abs_delta);
    }

    bool path_has_positive_capacity(const vector<int> &path) const {
        return score_path(path, 1.0) < 1.0e90;
    }

    void record_maze_search_evaluator_audit(
        const vector<int> &path,
        int seed_l,
        double search_cost,
        double units) {
        if (!stats_enabled) return;
        const RsmtPathScoreBreakdownCpu exact =
            score_path_breakdown(path, units);
        if (!exact.feasible || !std::isfinite(exact.total) ||
            !std::isfinite(search_cost))
            return;
        double search_via_like_cost =
            rsmt_via_access_penalty_cpu() *
            (path.empty() ? 0.0 :
             (double)abs(IDX_decode(path.front()).l - seed_l));
        for (int i = 0; i + 1 < (int)path.size(); ++i) {
            GridCoord a = IDX_decode(path[i]);
            GridCoord b = IDX_decode(path[i + 1]);
            if (a.l == b.l) continue;
            search_via_like_cost += ROUTING_VIA_COST_SCALE *
                (6000.0 * (double)abs(a.l - b.l) +
                100.0 * (double)(abs(a.l - seed_l) +
                                 abs(b.l - seed_l)));
        }
        maze_search_audit_paths++;
        maze_search_cost_sum += search_cost;
        maze_evaluator_cost_sum += exact.total;
        maze_search_via_like_cost_sum += search_via_like_cost;
        maze_evaluator_fixed_via_cost_sum += exact.fixed_via_charge;
        const double search_via_delta =
            fabs(search_via_like_cost - exact.fixed_via_charge);
        const double total_scale = max(
            1.0, max(fabs(search_cost), fabs(exact.total)));
        const double via_scale = max(
            1.0, max(fabs(search_via_like_cost),
                     fabs(exact.fixed_via_charge)));
        if (fabs(search_cost - exact.total) > 1.0e-6 * total_scale ||
            search_via_delta > 1.0e-6 * via_scale)
            maze_search_audit_disagreement_paths++;
    }

    bool adjacent_wire_step_has_positive_capacity(int l,
                                                  int x0,
                                                  int y0,
                                                  int x1,
                                                  int y1) const {
        if (l < 0 || l >= L || abs(x0 - x1) + abs(y0 - y1) != 1)
            return false;
        if (x0 != x1) {
            int x = min(x0, x1);
            return route_edge_has_positive_capacity(route_edge_idx(l, x, y0));
        }
        int y = min(y0, y1);
        return route_edge_has_positive_capacity(route_edge_idx(l, x0, y));
    }

    double adjacent_wire_step_cost(int l,
                                   int x0,
                                   int y0,
                                   int x1,
                                   int y1,
                                   int seed_l,
                                   double units) const {
        if (!adjacent_wire_step_has_positive_capacity(l, x0, y0, x1, y1))
            return 1.0e100;
        double score = segment_score(l, x0, y0, x1, y1, units);
        if (score >= 1.0e90) return 1.0e100;
        return score + ROUTING_VIA_COST_SCALE *
            100.0 * (double)abs(l - seed_l) + ROUTING_WIRE_COST_SCALE;
    }

    bool find_same_die_capacity_path(int seed_l,
                                     int x0,
                                     int y0,
                                     int x1,
                                     int y1,
                                     vector<int> &path,
                                     double units = 1.0,
                                     int target_l = -1,
                                     bool exact_endpoint_layers = false,
                                     int search_max_states = 450000,
                                     int search_max_margin = 128) {
        path.clear();
        if (!ready() || seed_l < 0 || seed_l >= L ||
            !three_d_enabled || three_d_layer_to_die == nullptr ||
            !IDX_in_bounds(seed_l, x0, y0) ||
            !IDX_in_bounds(seed_l, x1, y1) ||
            (exact_endpoint_layers &&
             (target_l < 0 || target_l >= L ||
              !full_stack_same_die_layer_cpu(seed_l, target_l) ||
              !IDX_in_bounds(target_l, x1, y1))) ||
            (x0 == x1 && y0 == y1 &&
             (!exact_endpoint_layers || seed_l == target_l))) {
            bump(maze_failed_paths);
            return false;
        }
        vector<int> layers;
        for (int l = 0; l < L; ++l) {
            if (!full_stack_same_die_layer_cpu(seed_l, l)) continue;
            layers.push_back(l);
        }
        if (layers.empty()) {
            bump(maze_failed_paths);
            return false;
        }
        sort(layers.begin(), layers.end());
        layers.erase(unique(layers.begin(), layers.end()), layers.end());

        auto exact_node_has_positive_exit = [&] (int l, int x, int y) {
            const int dx[4] = {-1, 1, 0, 0};
            const int dy[4] = {0, 0, -1, 1};
            for (int d = 0; d < 4; ++d) {
                int nx = x + dx[d], ny = y + dy[d];
                if (IDX_in_bounds(l, nx, ny) &&
                    adjacent_wire_step_has_positive_capacity(
                        l, x, y, nx, ny))
                    return true;
            }
            for (int nl : layers) {
                if (nl == l || !IDX_in_bounds(nl, x, y) ||
                    !rsmt_same_die_layer_interval_cpu(l, nl))
                    continue;
                if (via_step_has_positive_capacity(l, nl, x, y))
                    return true;
            }
            return false;
        };
        if (exact_endpoint_layers &&
            (!exact_node_has_positive_exit(seed_l, x0, y0) ||
             !exact_node_has_positive_exit(target_l, x1, y1))) {
            bump(maze_failed_paths);
            return false;
        }

        int dist = abs(x1 - x0) + abs(y1 - y0);
        int margins[] = {4, 8, 16, 32, 64, 128};
        const int max_states = max(1, search_max_states);
        const int max_margin = max(0, search_max_margin);
        const bool fallback_oracle_enabled =
            rsmt_initial_materialization_fallback_oracle_enabled_cpu();
        vector<int> first_feasible_path;
        double first_feasible_exact = 1.0e100;
        int first_feasible_margin = -1;
        double best_oracle_exact = 1.0e100;
        int best_oracle_margin = -1;
        unsigned long long oracle_margin_winners = 0;
        for (int margin : margins) {
            if (margin > max_margin) continue;
            int xl = max(0, min(x0, x1) - margin);
            int xh = min(MAX_X - 1, max(x0, x1) + margin);
            int yl = max(0, min(y0, y1) - margin);
            int yh = min(MAX_Y - 1, max(y0, y1) + margin);
            int width = xh - xl + 1;
            int height = yh - yl + 1;
            if (width <= 0 || height <= 0) continue;
            long long state_count_ll =
                (long long)layers.size() * (long long)width * (long long)height;
            if (state_count_ll <= 0 || state_count_ll > max_states) {
                if (dist > 0 && margin < 64) continue;
                if (state_count_ll > max_states) continue;
            }
            int state_count = (int)state_count_ll;
            auto sid = [&] (int li, int x, int y) {
                return li * width * height + (x - xl) * height + (y - yl);
            };
            auto decode_sid = [&] (int id, int &li, int &x, int &y) {
                int area = width * height;
                li = id / area;
                int rem = id - li * area;
                x = xl + rem / height;
                y = yl + rem % height;
            };
            vector<double> best(state_count, 1.0e100);
            vector<int> prev(state_count, -1);
            priority_queue<pair<double, int>,
                           vector<pair<double, int>>,
                           greater<pair<double, int>>> pq;
            for (int li = 0; li < (int)layers.size(); ++li) {
                int l = layers[li];
                if (exact_endpoint_layers && l != seed_l) continue;
                if (!IDX_in_bounds(l, x0, y0)) continue;
                int id = sid(li, x0, y0);
                best[id] =
                    rsmt_via_access_penalty_cpu() * (double)abs(l - seed_l);
                pq.push({best[id], id});
            }
            int target_id = -1;
            int expanded = 0;
            while (!pq.empty() && expanded < max_states) {
                auto cur = pq.top();
                pq.pop();
                double cur_cost = cur.first;
                int id = cur.second;
                if (cur_cost != best[id]) continue;
                int li, x, y;
                decode_sid(id, li, x, y);
                int l = layers[li];
                expanded++;
                if (x == x1 && y == y1 &&
                    (!exact_endpoint_layers || l == target_l)) {
                    target_id = id;
                    break;
                }
                int dir = full_stack_layer_dir_cpu(l);
                if (dir == 0) {
                    int nxv[2] = {x - 1, x + 1};
                    for (int nx : nxv) {
                        if (nx < xl || nx > xh || !IDX_in_bounds(l, nx, y))
                            continue;
                        double step = adjacent_wire_step_cost(
                            l, x, y, nx, y, seed_l, units);
                        if (step >= 1.0e90) continue;
                        int nid = sid(li, nx, y);
                        double nd = cur_cost + step;
                        if (nd + 1e-9 < best[nid]) {
                            best[nid] = nd;
                            prev[nid] = id;
                            pq.push({nd, nid});
                        }
                    }
                } else {
                    int nyv[2] = {y - 1, y + 1};
                    for (int ny : nyv) {
                        if (ny < yl || ny > yh || !IDX_in_bounds(l, x, ny))
                            continue;
                        double step = adjacent_wire_step_cost(
                            l, x, y, x, ny, seed_l, units);
                        if (step >= 1.0e90) continue;
                        int nid = sid(li, x, ny);
                        double nd = cur_cost + step;
                        if (nd + 1e-9 < best[nid]) {
                            best[nid] = nd;
                            prev[nid] = id;
                            pq.push({nd, nid});
                        }
                    }
                }
                for (int nli = 0; nli < (int)layers.size(); ++nli) {
                    if (nli == li) continue;
                    int nl = layers[nli];
                    if (!IDX_in_bounds(nl, x, y) ||
                        !rsmt_same_die_layer_interval_cpu(l, nl))
                        continue;
                    if (!via_step_has_positive_capacity(l, nl, x, y))
                        continue;
                    int a = IDX(l, x, y);
                    int b = IDX(nl, x, y);
                    if (a < 0 || b < 0 ||
                        !route_pair_geometry_legal_cpu(a, b))
                        continue;
                    int nid = sid(nli, x, y);
                    double step = ROUTING_VIA_COST_SCALE *
                        (6000.0 * (double)abs(l - nl) +
                        100.0 * (double)(abs(l - seed_l) +
                                         abs(nl - seed_l)));
                    double nd = cur_cost + step;
                    if (nd + 1e-9 < best[nid]) {
                        best[nid] = nd;
                        prev[nid] = id;
                        pq.push({nd, nid});
                    }
                }
            }
            bump(maze_expanded_nodes, (unsigned long long)expanded);
            if (target_id < 0) continue;
            vector<int> rev;
            for (int id = target_id; id >= 0; id = prev[id]) {
                int li, x, y;
                decode_sid(id, li, x, y);
                rev.push_back(IDX(layers[li], x, y));
            }
            reverse(rev.begin(), rev.end());
            rev.erase(unique(rev.begin(), rev.end()), rev.end());
            if (rev.size() >= 2 && path_has_positive_capacity(rev)) {
                record_maze_search_evaluator_audit(
                    rev, seed_l, best[target_id], units);
                if (fallback_oracle_enabled) {
                    const RsmtPathScoreBreakdownCpu exact =
                        score_path_breakdown(rev, units);
                    if (exact.feasible && std::isfinite(exact.total)) {
                        oracle_margin_winners++;
                        if (first_feasible_path.empty()) {
                            first_feasible_path = rev;
                            first_feasible_exact = exact.total;
                            first_feasible_margin = margin;
                        }
                        if (exact.total < best_oracle_exact) {
                            best_oracle_exact = exact.total;
                            best_oracle_margin = margin;
                        }
                    }
                    continue;
                } else {
                    path = std::move(rev);
                    bump(maze_detoured_paths);
                    return true;
                }
            }
        }
        if (fallback_oracle_enabled && !first_feasible_path.empty()) {
            fallback_oracle_searches++;
            fallback_oracle_margin_winners += oracle_margin_winners;
            if (best_oracle_exact + 1.0e-6 < first_feasible_exact) {
                const double regret =
                    first_feasible_exact - best_oracle_exact;
                fallback_oracle_later_better++;
                fallback_oracle_regret_sum += regret;
                fallback_oracle_max_regret =
                    max(fallback_oracle_max_regret, regret);
                printf("    [3d-init-fallback-oracle] first_margin=%d best_margin=%d winners=%llu first_exact=%.6g best_exact=%.6g regret=%.6g\n",
                       first_feasible_margin, best_oracle_margin,
                       oracle_margin_winners, first_feasible_exact,
                       best_oracle_exact, regret);
                fflush(stdout);
            }
            path = std::move(first_feasible_path);
            bump(maze_detoured_paths);
            return true;
        }
        bump(maze_failed_paths);
        return false;
    }

    bool add_segment(int l,
                     int x0,
                     int y0,
                     int x1,
                     int y1,
                     double units) {
        if (!ready() || units <= 0.0 || l < 0 || l >= L)
            return false;
        if (x0 != x1 && y0 != y1) return false;
        if (x0 == x1 && y0 == y1) return true;
        if (!segment_has_positive_capacity(l, x0, y0, x1, y1))
            return false;
        bool any = false;
        auto visit_edge = [&] (int x, int y) {
            int idx = route_edge_idx(l, x, y);
            if (idx < 0) return;
            int gidx = gcell_idx_for_edge(idx);
            if (gidx < 0) return;
            gcell_demand[gidx] += units;
            int die_gidx = die_gcell_idx_for_edge(idx);
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_demand.size())
                die_gcell_demand[die_gidx] += units;
            if (idx < (int)edge_demand.size())
                edge_demand[idx] =
                    (float)max(0.0, (double)edge_demand[idx] + units);
            if (idx < (int)official_wire_edge_demand.size())
                official_wire_edge_demand[idx] =
                    max(0.0, official_wire_edge_demand[idx] + units);
            if (demand_cpu != nullptr && idx < (int)demand_cpu->size())
                (*demand_cpu)[idx] =
                    (float)max(0.0, (double)(*demand_cpu)[idx] + units);
            wire_units_added++;
            any = true;
        };
        if (x0 != x1) {
            int y = y0;
            int lo = min(x0, x1), hi = max(x0, x1);
            for (int x = lo; x < hi; ++x) visit_edge(x, y);
        } else {
            int x = x0;
            int lo = min(y0, y1), hi = max(y0, y1);
            for (int y = lo; y < hi; ++y) visit_edge(x, y);
        }
        return any;
    }

    // LA-RRR rip-up: exact inverse of add_segment for a committed segment.
    bool remove_segment(int l, int x0, int y0, int x1, int y1,
                        double units) {
        if (!ready() || units <= 0.0 || l < 0 || l >= L) return false;
        if (x0 != x1 && y0 != y1) return false;
        if (x0 == x1 && y0 == y1) return true;
        auto visit_edge = [&] (int x, int y) {
            int idx = route_edge_idx(l, x, y);
            if (idx < 0) return;
            int gidx = gcell_idx_for_edge(idx);
            if (gidx < 0) return;
            gcell_demand[gidx] -= units;
            int die_gidx = die_gcell_idx_for_edge(idx);
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_demand.size())
                die_gcell_demand[die_gidx] -= units;
            if (idx < (int)edge_demand.size())
                edge_demand[idx] =
                    (float)max(0.0, (double)edge_demand[idx] - units);
            if (idx < (int)official_wire_edge_demand.size())
                official_wire_edge_demand[idx] =
                    max(0.0, official_wire_edge_demand[idx] - units);
            if (demand_cpu != nullptr && idx < (int)demand_cpu->size())
                (*demand_cpu)[idx] =
                    (float)max(0.0, (double)(*demand_cpu)[idx] - units);
        };
        if (x0 != x1) {
            for (int x = min(x0, x1); x < max(x0, x1); ++x)
                visit_edge(x, y0);
        } else {
            for (int y = min(y0, y1); y < max(y0, y1); ++y)
                visit_edge(x0, y);
        }
        return true;
    }

    bool add_via_step(int l0, int l1, int x, int y, double units) {
        vector<pair<int, double>> deltas;
        if (!via_step_area_deltas(l0, l1, x, y, deltas, units))
            return false;
        for (const auto &delta : deltas) {
            if (delta.second <= 1e-12) continue;
            int idx = delta.first;
            int gidx = gcell_idx_for_edge(idx);
            if (gidx >= 0) {
                gcell_demand[gidx] += delta.second;
            }
            int die_gidx = die_gcell_idx_for_edge(idx);
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_demand.size())
                die_gcell_demand[die_gidx] += delta.second;
            if (idx >= 0 && idx < (int)edge_demand.size())
                edge_demand[idx] =
                    (float)max(0.0, (double)edge_demand[idx] + delta.second);
            if (idx >= 0 &&
                idx < (int)ordinary_via_shadow_edge_demand.size())
                ordinary_via_shadow_edge_demand[idx] =
                    max(0.0,
                        ordinary_via_shadow_edge_demand[idx] +
                            delta.second);
            if (demand_cpu != nullptr && idx >= 0 &&
                idx < (int)demand_cpu->size())
                (*demand_cpu)[idx] =
                    (float)max(0.0, (double)(*demand_cpu)[idx] + delta.second);
        }
        return true;
    }

    bool apply_via_shadow_demand_deltas(const vector<pair<int, double>>& deltas) {
        if (!apply_shadow_demand_deltas(deltas)) return false;
        for (const auto& delta : deltas)
            ordinary_via_shadow_edge_demand[delta.first] = std::max(
                0.0, ordinary_via_shadow_edge_demand[delta.first] + delta.second);
        return true;
    }

    bool add_available_via_shadow_step(int l0,
                                       int l1,
                                       int x,
                                       int y,
                                       double units) {
        vector<pair<int, double>> deltas;
        if (!available_via_step_area_deltas(
                l0, l1, x, y, deltas, units))
            return false;
        for (const auto &delta : deltas) {
            const int idx = delta.first;
            const double value = delta.second;
            const int gidx = gcell_idx_for_edge(idx);
            if (gidx >= 0) gcell_demand[gidx] += value;
            const int die_gidx = die_gcell_idx_for_edge(idx);
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_demand.size())
                die_gcell_demand[die_gidx] += value;
            if (idx >= 0 && idx < (int)edge_demand.size())
                edge_demand[idx] = (float)max(
                    0.0, (double)edge_demand[idx] + value);
            if (idx >= 0 &&
                idx < (int)ordinary_via_shadow_edge_demand.size())
                ordinary_via_shadow_edge_demand[idx] = max(
                    0.0, ordinary_via_shadow_edge_demand[idx] + value);
            if (demand_cpu != nullptr && idx >= 0 &&
                idx < (int)demand_cpu->size())
                (*demand_cpu)[idx] = (float)max(
                    0.0, (double)(*demand_cpu)[idx] + value);
        }
        return true;
    }

    // LA-RRR rip-up: exact inverse of add_available_via_shadow_step.
    bool remove_available_via_shadow_step(int l0, int l1, int x, int y,
                                          double units) {
        vector<pair<int, double>> deltas;
        if (!available_via_step_area_deltas(
                l0, l1, x, y, deltas, units))
            return false;
        for (const auto &delta : deltas) {
            const int idx = delta.first;
            const double value = delta.second;
            const int gidx = gcell_idx_for_edge(idx);
            if (gidx >= 0) gcell_demand[gidx] -= value;
            const int die_gidx = die_gcell_idx_for_edge(idx);
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_demand.size())
                die_gcell_demand[die_gidx] -= value;
            if (idx >= 0 && idx < (int)edge_demand.size())
                edge_demand[idx] = (float)max(
                    0.0, (double)edge_demand[idx] - value);
            if (idx >= 0 &&
                idx < (int)ordinary_via_shadow_edge_demand.size())
                ordinary_via_shadow_edge_demand[idx] = max(
                    0.0, ordinary_via_shadow_edge_demand[idx] - value);
            if (demand_cpu != nullptr && idx >= 0 &&
                idx < (int)demand_cpu->size())
                (*demand_cpu)[idx] = (float)max(
                    0.0, (double)(*demand_cpu)[idx] - value);
        }
        return true;
    }

    bool add_path(const vector<int> &path, double units) {
        if (path.size() < 2 || units <= 0.0) return false;
        bool any = false;
        int same_die_vias = 0;
        for (size_t i = 1; i < path.size(); ++i) {
            int a = path[i - 1], b = path[i];
            if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
                b >= TOTAL_GRID_SIZE || !route_pair_geometry_legal_cpu(a, b))
                return false;
            if (a == b) continue;
            GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
            if (ca.l == cb.l) {
                any = add_segment(ca.l, ca.x, ca.y, cb.x, cb.y, units) || any;
            } else if (rsmt_route_node_die_cpu(a) == rsmt_route_node_die_cpu(b)) {
                if (!add_via_step(ca.l, cb.l, ca.x, ca.y, units))
                    return false;
                same_die_vias += abs(ca.l - cb.l);
            }
        }
        if (same_die_vias > 0) detoured_paths++;
        return any;
    }

    bool apply_shadow_demand_deltas(
        const vector<pair<int, double>> &deltas) {
        if (!ready()) return false;
        for (const auto &delta : deltas) {
            const int idx = delta.first;
            const double value = delta.second;
            if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                fabs(value) <= 1.0e-12)
                continue;
            if (!route_edge_has_positive_capacity(idx)) return false;
            int gidx = gcell_idx_for_edge(idx);
            if (gidx >= 0 && gidx < (int)gcell_demand.size())
                gcell_demand[gidx] =
                    max(0.0, gcell_demand[gidx] + value);
            int die_gidx = die_gcell_idx_for_edge(idx);
            if (die_gidx >= 0 &&
                die_gidx < (int)die_gcell_demand.size())
                die_gcell_demand[die_gidx] =
                    max(0.0, die_gcell_demand[die_gidx] + value);
            if (idx < (int)edge_demand.size())
                edge_demand[idx] =
                    (float)max(0.0, (double)edge_demand[idx] + value);
            if (demand_cpu != nullptr && idx < (int)demand_cpu->size())
                (*demand_cpu)[idx] =
                    (float)max(0.0, (double)(*demand_cpu)[idx] + value);
        }
        return true;
    }
};

static inline RsmtPhysicalLayerDemandTelemetryCheckpointCpu
capture_rsmt_physical_layer_telemetry_cpu(
    const RsmtPhysicalLayerDemandContextCpu *ctx) {
    RsmtPhysicalLayerDemandTelemetryCheckpointCpu checkpoint;
    if (ctx == nullptr) return checkpoint;
    checkpoint.wire_units_added = ctx->wire_units_added;
    checkpoint.detoured_paths = ctx->detoured_paths;
    checkpoint.straight_relief_considered = ctx->straight_relief_considered;
    checkpoint.straight_relief_candidates = ctx->straight_relief_candidates;
    checkpoint.straight_relief_selected = ctx->straight_relief_selected;
    checkpoint.dogleg_relief_selected = ctx->dogleg_relief_selected;
    checkpoint.maze_detoured_paths = ctx->maze_detoured_paths;
    checkpoint.maze_failed_paths = ctx->maze_failed_paths;
    checkpoint.maze_expanded_nodes = ctx->maze_expanded_nodes;
    return checkpoint;
}

static inline void restore_rsmt_physical_layer_telemetry_cpu(
    RsmtPhysicalLayerDemandContextCpu *ctx,
    const RsmtPhysicalLayerDemandTelemetryCheckpointCpu &checkpoint) {
    if (ctx == nullptr) return;
    ctx->wire_units_added = checkpoint.wire_units_added;
    ctx->detoured_paths = checkpoint.detoured_paths;
    ctx->straight_relief_considered = checkpoint.straight_relief_considered;
    ctx->straight_relief_candidates = checkpoint.straight_relief_candidates;
    ctx->straight_relief_selected = checkpoint.straight_relief_selected;
    ctx->dogleg_relief_selected = checkpoint.dogleg_relief_selected;
    ctx->maze_detoured_paths = checkpoint.maze_detoured_paths;
    ctx->maze_failed_paths = checkpoint.maze_failed_paths;
    ctx->maze_expanded_nodes = checkpoint.maze_expanded_nodes;
}

static inline bool validate_deferred_rsmt_physical_paths_cpu(
    const vector<vector<int>> &paths,
    const RsmtPhysicalLayerDemandContextCpu *ctx) {
    for (const auto &path : paths) {
        if (path.size() < 2) return false;
        for (int i = 0; i + 1 < (int)path.size(); ++i) {
            int a = path[i], b = path[i + 1];
            if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE ||
                b >= TOTAL_GRID_SIZE ||
                !route_pair_geometry_legal_cpu(a, b))
                return false;
        }
        if (ctx != nullptr && ctx->ready() &&
            !ctx->path_has_positive_capacity(path))
            return false;
    }
    return true;
}

static inline void commit_deferred_rsmt_physical_paths_cpu(
    const vector<vector<int>> &paths,
    RsmtPhysicalLayerDemandContextCpu *ctx) {
    if (ctx == nullptr) return;
    for (const auto &path : paths) ctx->add_path(path, 1.0);
}

static inline bool seed_fixed_original_via_layer_context_cpu(
    RsmtPhysicalLayerDemandContextCpu& context);

}  // namespace graph

#endif  // F3DGR_RESOURCES_LAYER_DEMAND_CONTEXT_EMITTED
#endif  // F3DGR_RESOURCES_LAYER_DEMAND_CONTEXT_PART


#if defined(F3DGR_RESOURCES_LAYER_CONTEXT_REPLAY_PART)
#ifndef F3DGR_RESOURCES_LAYER_CONTEXT_REPLAY_EMITTED
#define F3DGR_RESOURCES_LAYER_CONTEXT_REPLAY_EMITTED
namespace graph {
namespace physical_overflow_trunk_detail {

struct LayerContextSparseSnapshotCpu {
    f3dgr::physical_overflow_trunk::SparseVectorValueSnapshot<double>
        official_wire;
    f3dgr::physical_overflow_trunk::SparseVectorValueSnapshot<double>
        ordinary_via_shadow;
    f3dgr::physical_overflow_trunk::SparseVectorValueSnapshot<float>
        mixed_edge;
    f3dgr::physical_overflow_trunk::SparseVectorValueSnapshot<float>
        mixed_authority;
    f3dgr::physical_overflow_trunk::SparseVectorValueSnapshot<double>
        gcell;
    f3dgr::physical_overflow_trunk::SparseVectorValueSnapshot<double>
        die_gcell;

    bool capture(const CanonicalImage& image,
                 const RsmtPhysicalLayerDemandContextCpu& context) {
        *this = {};
        if (!image.valid() || !context.ready() ||
            context.demand_cpu == nullptr)
            return false;

        std::set<int> official_indices;
        std::set<int> via_shadow_indices;
        std::set<int> mixed_indices;
        std::set<int> gcell_indices;
        std::set<int> die_gcell_indices;
        for (const auto& entry : image.wireDemand()) {
            const int index =
                canonical_wire_resource_index_cpu(entry.first);
            if (index < 0) return false;
            official_indices.insert(index);
            mixed_indices.insert(index);
        }
        for (const auto& entry : image.ordinaryViaDemand()) {
            std::vector<std::pair<int, double>> raw;
            if (!context.available_via_step_area_deltas(
                    entry.first.lower_layer,
                    entry.first.lower_layer + 1, entry.first.x,
                    entry.first.y, raw, entry.second))
                return false;
            for (const auto& delta : raw) {
                if (delta.first < 0) return false;
                via_shadow_indices.insert(delta.first);
                mixed_indices.insert(delta.first);
            }
        }
        for (int index : mixed_indices) {
            const int gcell_index = context.gcell_idx_for_edge(index);
            const int die_gcell_index =
                context.die_gcell_idx_for_edge(index);
            if (gcell_index < 0 || die_gcell_index < 0) return false;
            gcell_indices.insert(gcell_index);
            die_gcell_indices.insert(die_gcell_index);
        }

        return official_wire.capture(
                   context.official_wire_edge_demand,
                   official_indices) &&
               ordinary_via_shadow.capture(
                   context.ordinary_via_shadow_edge_demand,
                   via_shadow_indices) &&
               mixed_edge.capture(context.edge_demand, mixed_indices) &&
               mixed_authority.capture(*context.demand_cpu,
                                       mixed_indices) &&
               gcell.capture(context.gcell_demand, gcell_indices) &&
               die_gcell.capture(context.die_gcell_demand,
                                 die_gcell_indices);
    }

    bool restore(RsmtPhysicalLayerDemandContextCpu& context) const {
        if (context.demand_cpu == nullptr ||
            !official_wire.canRestore(
                context.official_wire_edge_demand) ||
            !ordinary_via_shadow.canRestore(
                context.ordinary_via_shadow_edge_demand) ||
            !mixed_edge.canRestore(context.edge_demand) ||
            !mixed_authority.canRestore(*context.demand_cpu) ||
            !gcell.canRestore(context.gcell_demand) ||
            !die_gcell.canRestore(context.die_gcell_demand))
            return false;
        return official_wire.restore(
                   context.official_wire_edge_demand) &&
               ordinary_via_shadow.restore(
                   context.ordinary_via_shadow_edge_demand) &&
               mixed_edge.restore(context.edge_demand) &&
               mixed_authority.restore(*context.demand_cpu) &&
               gcell.restore(context.gcell_demand) &&
               die_gcell.restore(context.die_gcell_demand);
    }

    bool matches(const RsmtPhysicalLayerDemandContextCpu& context) const {
        return context.demand_cpu != nullptr &&
               official_wire.matches(
                   context.official_wire_edge_demand) &&
               ordinary_via_shadow.matches(
                   context.ordinary_via_shadow_edge_demand) &&
               mixed_edge.matches(context.edge_demand) &&
               mixed_authority.matches(*context.demand_cpu) &&
               gcell.matches(context.gcell_demand) &&
               die_gcell.matches(context.die_gcell_demand);
    }
};

inline bool applyCanonicalImageCombinationToLayerContext(
    const CanonicalImage& first_image,
    double first_sign,
    const CanonicalImage* second_image,
    double second_sign,
    RsmtPhysicalLayerDemandContextCpu& context) {
    const auto valid_sign = [](double sign) {
        return sign == -1.0 || sign == 1.0;
    };
    if (!first_image.valid() || !valid_sign(first_sign) ||
        (second_image != nullptr &&
         (!second_image->valid() || !valid_sign(second_sign))) ||
        !context.ready() || context.demand_cpu == nullptr)
        return false;

    std::map<int, double> official_wire_delta;
    std::map<int, double> via_shadow_delta;
    const auto accumulate_image = [&](const CanonicalImage& image,
                                      double sign) {
        for (const auto& entry : image.wireDemand()) {
            const int index =
                canonical_wire_resource_index_cpu(entry.first);
            if (index < 0 ||
                index >= static_cast<int>(
                    context.official_wire_edge_demand.size()))
                return false;
            official_wire_delta[index] += sign * entry.second;
        }
        if (f3dgr::routing_objective::config().enabled) {
            std::vector<std::pair<int, double>> cuts, raw;
            for (const auto& via : image.ordinaryViaDemand())
                cuts.push_back({IDX(via.first.lower_layer,via.first.x,via.first.y),via.second});
            if (!build_ordinary_via_shadow_union_cpu(cuts, *context.capacity_cpu, raw))
                return false;
            for (const auto& delta : raw) via_shadow_delta[delta.first] += sign * delta.second;
        } else for (const auto& entry : image.ordinaryViaDemand()) {
            std::vector<std::pair<int, double>> raw;
            if (!context.available_via_step_area_deltas(
                    entry.first.lower_layer,
                    entry.first.lower_layer + 1, entry.first.x,
                    entry.first.y, raw, entry.second))
                return false;
            for (const auto& delta : raw)
                via_shadow_delta[delta.first] += sign * delta.second;
        }
        return true;
    };
    if (!accumulate_image(first_image, first_sign) ||
        (second_image != nullptr &&
         !accumulate_image(*second_image, second_sign)))
        return false;

    std::map<int, double> mixed_delta = official_wire_delta;
    for (const auto& entry : via_shadow_delta)
        mixed_delta[entry.first] += entry.second;
    std::map<int, double> gcell_delta;
    std::map<int, double> die_gcell_delta;
    for (const auto& entry : mixed_delta) {
        const int gcell = context.gcell_idx_for_edge(entry.first);
        const int die_gcell = context.die_gcell_idx_for_edge(entry.first);
        if (gcell < 0 ||
            gcell >= static_cast<int>(context.gcell_demand.size()) ||
            die_gcell < 0 ||
            die_gcell >= static_cast<int>(context.die_gcell_demand.size()))
            return false;
        gcell_delta[gcell] += entry.second;
        die_gcell_delta[die_gcell] += entry.second;
    }

    std::vector<std::pair<int, double>> official_wire_updates;
    std::vector<std::pair<int, double>> via_shadow_updates;
    struct MixedUpdate {
        int index = -1;
        float edge = 0.0f;
        float authority = 0.0f;
    };
    std::vector<MixedUpdate> mixed_updates;
    std::vector<std::pair<int, double>> gcell_updates;
    std::vector<std::pair<int, double>> die_gcell_updates;
    official_wire_updates.reserve(official_wire_delta.size());
    via_shadow_updates.reserve(via_shadow_delta.size());
    mixed_updates.reserve(mixed_delta.size());
    gcell_updates.reserve(gcell_delta.size());
    die_gcell_updates.reserve(die_gcell_delta.size());

    for (const auto& entry : official_wire_delta) {
        double after = 0.0;
        if (entry.first < 0 ||
            entry.first >= static_cast<int>(
                context.official_wire_edge_demand.size()) ||
            !f3dgr::physical_overflow_trunk::
                nonnegativeValueAfterAggregatedDelta(
                    context.official_wire_edge_demand[entry.first],
                    entry.second, after))
            return false;
        official_wire_updates.push_back({entry.first, after});
    }
    for (const auto& entry : via_shadow_delta) {
        double after = 0.0;
        if (entry.first < 0 ||
            entry.first >= static_cast<int>(
                context.ordinary_via_shadow_edge_demand.size()) ||
            !f3dgr::physical_overflow_trunk::
                nonnegativeValueAfterAggregatedDelta(
                    context.ordinary_via_shadow_edge_demand[entry.first],
                    entry.second, after))
            return false;
        via_shadow_updates.push_back({entry.first, after});
    }
    for (const auto& entry : mixed_delta) {
        MixedUpdate update;
        update.index = entry.first;
        if (entry.first < 0 ||
            entry.first >= static_cast<int>(context.edge_demand.size()) ||
            entry.first >= static_cast<int>(context.demand_cpu->size()) ||
            !f3dgr::physical_overflow_trunk::
                nonnegativeValueAfterAggregatedDelta(
                    context.edge_demand[entry.first], entry.second,
                    update.edge) ||
            !f3dgr::physical_overflow_trunk::
                nonnegativeValueAfterAggregatedDelta(
                    (*context.demand_cpu)[entry.first], entry.second,
                    update.authority))
            return false;
        mixed_updates.push_back(update);
    }
    for (const auto& entry : gcell_delta) {
        double after = 0.0;
        if (entry.first < 0 ||
            entry.first >= static_cast<int>(context.gcell_demand.size()) ||
            !f3dgr::physical_overflow_trunk::
                nonnegativeValueAfterAggregatedDelta(
                    context.gcell_demand[entry.first], entry.second,
                    after))
            return false;
        gcell_updates.push_back({entry.first, after});
    }
    for (const auto& entry : die_gcell_delta) {
        double after = 0.0;
        if (entry.first < 0 ||
            entry.first >= static_cast<int>(
                context.die_gcell_demand.size()) ||
            !f3dgr::physical_overflow_trunk::
                nonnegativeValueAfterAggregatedDelta(
                    context.die_gcell_demand[entry.first],
                    entry.second, after))
            return false;
        die_gcell_updates.push_back({entry.first, after});
    }

    for (const auto& update : official_wire_updates)
        context.official_wire_edge_demand[update.first] = update.second;
    for (const auto& update : via_shadow_updates)
        context.ordinary_via_shadow_edge_demand[update.first] =
            update.second;
    for (const MixedUpdate& update : mixed_updates) {
        context.edge_demand[update.index] = update.edge;
        (*context.demand_cpu)[update.index] = update.authority;
    }
    for (const auto& update : gcell_updates)
        context.gcell_demand[update.first] = update.second;
    for (const auto& update : die_gcell_updates)
        context.die_gcell_demand[update.first] = update.second;
    return true;
}

inline bool applyCanonicalImageToLayerContext(
    const CanonicalImage& image,
    double sign,
    RsmtPhysicalLayerDemandContextCpu& context) {
    return applyCanonicalImageCombinationToLayerContext(
        image, sign, nullptr, 1.0, context);
}

inline bool applyCanonicalReplacementToLayerContext(
    const CanonicalImage& before,
    const CanonicalImage& after,
    RsmtPhysicalLayerDemandContextCpu& context) {
    return applyCanonicalImageCombinationToLayerContext(
        before, -1.0, &after, 1.0, context);
}

inline bool canonicalViaLandingShadowMarginal(
    const CanonicalImage& image,
    const RsmtPhysicalLayerDemandContextCpu& net_ripped_context,
    double& marginal,
    std::uint64_t* work_units = nullptr) {
    using f3dgr::physical_overflow_trunk::LandingShadowDemandMap;
    using f3dgr::physical_overflow_trunk::LandingShadowResourceMap;
    using f3dgr::physical_overflow_trunk::LandingShadowResourceState;

    marginal = 0.0;
    if (!image.valid() || !net_ripped_context.ready() ||
        net_ripped_context.capacity_cpu == nullptr)
        return false;
    auto record_work = [&](std::size_t amount) {
        if (work_units == nullptr) return true;
        if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
            if (amount > static_cast<std::size_t>(
                             std::numeric_limits<std::uint64_t>::max())) {
                *work_units = std::numeric_limits<std::uint64_t>::max();
                return false;
            }
        }
        return f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            *work_units, static_cast<std::uint64_t>(amount));
    };
    if (!record_work(image.ordinaryViaDemand().size())) return false;
    LandingShadowDemandMap added_shadow;
    if (f3dgr::routing_objective::config().enabled) {
        std::vector<std::pair<int, double>> cuts, raw;
        for (const auto& via : image.ordinaryViaDemand())
            cuts.push_back({IDX(via.first.lower_layer,via.first.x,via.first.y),via.second});
        if (!build_ordinary_via_shadow_union_cpu(cuts, *net_ripped_context.capacity_cpu, raw))
            return false;
        for (const auto& delta : raw) added_shadow[delta.first] += delta.second;
    } else for (const auto& via : image.ordinaryViaDemand()) {
        std::vector<std::pair<int, double>> raw;
        const bool available =
            net_ripped_context.available_via_step_area_deltas(
                via.first.lower_layer, via.first.lower_layer + 1,
                via.first.x, via.first.y, raw, via.second);
        if (!record_work(raw.size()) || !available)
            return false;
        for (const auto& delta : raw) {
            if (delta.first < 0 || delta.second < 0.0 ||
                !std::isfinite(delta.second))
                return false;
            added_shadow[delta.first] += delta.second;
        }
    }

    LandingShadowResourceMap resources;
    if (!record_work(added_shadow.size())) return false;
    for (const auto& shadow : added_shadow) {
        const int index = shadow.first;
        if (index < 0 ||
            index >= static_cast<int>(
                net_ripped_context.ordinary_via_shadow_edge_demand.size()) ||
            index >= static_cast<int>(
                net_ripped_context.capacity_cpu->size()))
            return false;
        const double background =
            net_ripped_context.ordinary_via_shadow_edge_demand[index];
        const double capacity_value = static_cast<double>(
            (*net_ripped_context.capacity_cpu)[index]);
        if (!std::isfinite(background) || background < 0.0 ||
            !std::isfinite(capacity_value) || capacity_value <= 0.0)
            return false;
        resources.emplace(
            index,
            LandingShadowResourceState{background, capacity_value});
    }
    if (!record_work(added_shadow.size())) return false;
    return f3dgr::physical_overflow_trunk::
        evaluateLandingShadowMarginal(added_shadow, resources, marginal);
}

inline bool canonicalViaLandingShadowDelta(
    const CanonicalImage& before,
    const CanonicalImage& after,
    const RsmtPhysicalLayerDemandContextCpu& net_ripped_context,
    double& delta,
    std::uint64_t* work_units = nullptr) {
    double before_marginal = 0.0;
    double after_marginal = 0.0;
    if (!canonicalViaLandingShadowMarginal(
            before, net_ripped_context, before_marginal, work_units) ||
        !canonicalViaLandingShadowMarginal(
            after, net_ripped_context, after_marginal, work_units))
        return false;
    delta = after_marginal - before_marginal;
    return std::isfinite(delta);
}

// Exact complete-net Pathfinder history delta on typed canonical resources.
// The current net is already removed from the mutable layer context, but all
// three histories are fixed epoch prices, so only canonical after-minus-before
// demand changes are required here.
inline bool canonicalNegotiatedHistoryDelta(
    const CanonicalImage& before,
    const CanonicalImage& after,
    const RsmtPhysicalLayerDemandContextCpu& context,
    double& delta,
    std::uint64_t* work_units = nullptr,
    double* wire_delta = nullptr,
    double* access_delta = nullptr,
    double* via_delta = nullptr) {
    delta = 0.0;
    if (wire_delta != nullptr) *wire_delta = 0.0;
    if (access_delta != nullptr) *access_delta = 0.0;
    if (via_delta != nullptr) *via_delta = 0.0;
    const auto difference =
        f3dgr::canonical_net::canonicalDifference(before, after);
    if (!difference.valid) return false;
    if (context.negotiated_history == nullptr &&
        context.physical_access_negotiated_history == nullptr &&
        context.ordinary_via_negotiated_history == nullptr)
        return true;

    long double wire_total = 0.0L;
    long double access_total = 0.0L;
    long double via_total = 0.0L;
    auto add_typed_history_load = [&] (
        const std::vector<std::pair<int, double>>& changes,
        const std::vector<double>* history,
        long double& total) {
        if (history == nullptr) return true;
        for (const auto& entry : changes) {
            if (work_units != nullptr &&
                *work_units == std::numeric_limits<std::uint64_t>::max())
                return false;
            if (work_units != nullptr) ++*work_units;
            if (entry.first < 0 || entry.first >= static_cast<int>(
                    history->size()))
                return false;
            const double price = (*history)[entry.first];
            if (!std::isfinite(price) || price < 0.0 ||
                !std::isfinite(entry.second))
                return false;
            total += static_cast<long double>(price) * entry.second;
            if (!std::isfinite(total)) return false;
        }
        return true;
    };

    std::vector<std::pair<int, double>> wire_deltas;
    std::vector<std::pair<int, double>> via_deltas;
    std::map<int, double> access_cell_deltas;
    if (!append_canonical_wire_replacement_deltas_cpu(
            difference, wire_deltas) ||
        !append_canonical_ordinary_via_replacement_deltas_cpu(
            difference, via_deltas) ||
        !build_physical_access_cell_deltas_cpu(
            wire_deltas, via_deltas, access_cell_deltas))
        return false;
    std::vector<std::pair<int, double>> access_deltas(
        access_cell_deltas.begin(), access_cell_deltas.end());
    if (!add_typed_history_load(
            wire_deltas, context.negotiated_history, wire_total) ||
        !add_typed_history_load(
            access_deltas,
            context.physical_access_negotiated_history, access_total) ||
        !add_typed_history_load(
            via_deltas, context.ordinary_via_negotiated_history,
            via_total))
        return false;
    const long double total = wire_total + access_total + via_total;
    if (!std::isfinite(total)) return false;
    delta = static_cast<double>(total);
    const double wire_value = static_cast<double>(wire_total);
    const double access_value = static_cast<double>(access_total);
    const double via_value = static_cast<double>(via_total);
    if (!std::isfinite(delta) || !std::isfinite(wire_value) ||
        !std::isfinite(access_value) || !std::isfinite(via_value))
        return false;
    if (wire_delta != nullptr) *wire_delta = wire_value;
    if (access_delta != nullptr) *access_delta = access_value;
    if (via_delta != nullptr) *via_delta = via_value;
    return true;
}

inline bool canonicalPhysicalAccessCellReplacementDeltas(
    const CanonicalImage& before,
    const CanonicalImage& after,
    std::map<int, double>& cell_deltas) {
    const auto difference =
        f3dgr::canonical_net::canonicalDifference(before, after);
    std::vector<std::pair<int, double>> wire_deltas;
    std::vector<std::pair<int, double>> via_deltas;
    return append_canonical_wire_replacement_deltas_cpu(
               difference, wire_deltas) &&
        append_canonical_ordinary_via_replacement_deltas_cpu(
               difference, via_deltas) &&
        build_physical_access_cell_deltas_cpu(
               wire_deltas, via_deltas, cell_deltas);
}

inline bool seedLayerContextFromViaLedger(
    const std::vector<float>& via_demand,
    const std::set<int>& active_via_indices,
    RsmtPhysicalLayerDemandContextCpu& context) {
    CanonicalImage via_image;
    for (int index : active_via_indices) {
        if (index < 0 || index >= static_cast<int>(via_demand.size()) ||
            !std::isfinite(via_demand[index]) || via_demand[index] < 0.0f)
            return false;
        if (via_demand[index] <= 1.0e-12f) continue;
        const GridCoord coordinate = IDX_decode(index);
        if (ordinary_via_resource_index_cpu(
                coordinate.l, coordinate.x, coordinate.y) != index ||
            !via_image.addOrdinaryVia(
                {coordinate.l, coordinate.x, coordinate.y},
                static_cast<double>(via_demand[index])))
            return false;
    }
    return applyCanonicalImageToLayerContext(via_image, 1.0, context);
}

}  // namespace physical_overflow_trunk_detail

// Rebuild by original-net identity; an aggregate cut ledger cannot recover
// whether two adjacent cuts share the same conductor on their common layer.
static inline bool rebuild_canonical_ordinary_via_track_shadow_cpu(
    const vector<float>& capacity_cpu, vector<double>& shadow) {
    shadow.assign(TOTAL_GRID_SIZE, 0.0);
    for (int original = 0; original < int(db::nets.size()); ++original) {
        if (db::nets[original].subnets.empty() && db::nets[original].extra_routes.empty())
            continue;
        f3dgr::canonical_net::CanonicalNetResourceImage image;
        vector<pair<int, double>> local;
        if (!build_canonical_current_original_net_resource_image_with_overrides_cpu(
                original, {}, image) ||
            !build_canonical_ordinary_via_shadow_image_cpu(image, capacity_cpu, local))
            return false;
        for (const auto& edge : local) shadow[edge.first] += edge.second;
    }
    return true;
}

static inline bool seed_current_original_via_layer_context_cpu(
    const vector<float>& capacity_cpu, RsmtPhysicalLayerDemandContextCpu& context) {
    if (!context.ready()) return false;
    (void)capacity_cpu;
    // R1.11 (runtime plan): the per-net via_only images are pure reads of db/routes, so build blocks
    // of them in an omp loop and apply them serially in net order: the float accumulation order into
    // `context` is the old one, hence bit-identical (MYGR_SEED_SERIAL=1 restores the old loop).
    static const bool seed_serial = [] { const char* e = std::getenv("MYGR_SEED_SERIAL"); return e && *e == '1'; }();
    if (!seed_serial) {
        ensure_host_edge_cost_cache_cpu();  // lazy static: initialise before threads read it
        const int net_count = int(db::nets.size()), block = 2048;
        std::vector<f3dgr::canonical_net::CanonicalNetResourceImage> via_images;
        std::vector<char> built;
        for (int first = 0; first < net_count; first += block) {
            const int last = std::min(net_count, first + block);
            via_images.assign(last - first, f3dgr::canonical_net::CanonicalNetResourceImage()); built.assign(last - first, 0);
            #pragma omp parallel for schedule(dynamic, 16)
            for (int original = first; original < last; ++original) {
                if (db::nets[original].subnets.empty() && db::nets[original].extra_routes.empty())
                    continue;
                try {
                    f3dgr::canonical_net::CanonicalNetResourceImage image, via_only;
                    if (!build_canonical_current_original_net_resource_image_with_overrides_cpu(
                            original, {}, image)) { built[original - first] = 2; continue; }
                    for (const auto& via : image.ordinaryViaDemand())
                        if (!via_only.addOrdinaryVia(via.first, via.second)) { built[original - first] = 2; break; }
                    if (built[original - first] != 2) { via_images[original - first] = std::move(via_only); built[original - first] = 1; }
                } catch (...) { built[original - first] = 2; }
            }
            for (int original = first; original < last; ++original) {
                const char state = built[original - first];
                if (state == 0) continue;  // skipped net
                if (state == 2 || !physical_overflow_trunk_detail::applyCanonicalImageToLayerContext(
                        via_images[original - first], 1.0, context)) return false;
            }
        }
        return true;
    }
    for (int original = 0; original < int(db::nets.size()); ++original) {
        if (db::nets[original].subnets.empty() && db::nets[original].extra_routes.empty())
            continue;
        f3dgr::canonical_net::CanonicalNetResourceImage image, via_only;
        if (!build_canonical_current_original_net_resource_image_with_overrides_cpu(
                original, {}, image)) return false;
        for (const auto& via : image.ordinaryViaDemand())
            if (!via_only.addOrdinaryVia(via.first, via.second)) return false;
        if (!physical_overflow_trunk_detail::applyCanonicalImageToLayerContext(
                via_only, 1.0, context)) return false;
    }
    return true;
}

// Initial publishes subnet routes incrementally; fixed access cuts are already
// present before the first live subnet and remain after its last removal.
static inline bool seed_fixed_original_via_layer_context_cpu(
    RsmtPhysicalLayerDemandContextCpu& context) {
    if (context.capacity_cpu == nullptr || !context.ready()) return false;
    for (int original = 0; original < int(db::nets.size()); ++original) {
        if (db::nets[original].extra_routes.empty()) continue;
        vector<pair<int,double>> cuts, shadow;
        if (!collect_original_fixed_ordinary_via_cuts_cpu(original,cuts) ||
            !build_ordinary_via_shadow_union_cpu(cuts,*context.capacity_cpu,shadow) ||
            !context.apply_via_shadow_demand_deltas(shadow)) return false;
    }
    return true;
}

}  // namespace graph

#endif  // F3DGR_RESOURCES_LAYER_CONTEXT_REPLAY_EMITTED
#endif  // F3DGR_RESOURCES_LAYER_CONTEXT_REPLAY_PART

#if defined(F3DGR_RESOURCES_P1_GCELL_OBJECTIVES_PART)
// P1 max-GCell objectives, snapshot updates and history bias.
static inline double p1_max_gcell_pressure_value_cpu(
    double ratio,
    const MaxGcellCongestionSnapshot &max_state) {
    double target_ratio = p1_max_gcell_target_ratio_cpu();
    if (ratio < target_ratio - 1e-9) return 0.0;
    double pressure_anchor =
        max(max_state.max_ratio, max_state.effective_max_ratio);
    double extreme_threshold = max(target_ratio, pressure_anchor - 0.75);
    double extreme = max(0.0, ratio - extreme_threshold);
    double overflow = max(0.0, ratio - target_ratio);
    return 60000.0 * extreme * extreme + 5000.0 * extreme +
           1200.0 * overflow * overflow + 120.0 * overflow;
}

static inline double p1_effective_gcell_remove_gain_cpu(
    int idx,
    double demand_factor,
    const HostEdgeCostCache &cache,
    const MaxGcellCongestionSnapshot &max_state) {
    if (idx < 0 || idx >= TOTAL_GRID_SIZE || !cache.routable[idx] ||
        demand_factor <= 0.0 || max_state.gcell_capacity.empty() ||
        max_state.gcell_demand.empty())
        return 0.0;
    int gcell_y = max_state.gcell_y > 0 ? max_state.gcell_y
                                        : max(1, canonical_grid_y());
    int gidx = gcell_idx_for_route_edge_cpu(idx, cache, gcell_y);
    int gcell_count = (int)max_state.gcell_capacity.size();
    if (gidx < 0 || gidx >= gcell_count ||
        gidx >= (int)max_state.gcell_demand.size())
        return 0.0;
    double before_aggregate_ratio =
        p1_aggregate_gcell_ratio_cpu(max_state, gidx);
    double before_ratio = p1_effective_gcell_ratio_cpu(max_state, gidx);
    if (before_ratio <= 0.0) return 0.0;

    double after_ratio = 0.0;
    double after_aggregate_ratio = 0.0;
    double cap = max_state.gcell_capacity[gidx];
    if (cap > 0.001) {
        double after_demand =
            max(0.0, max_state.gcell_demand[gidx] - demand_factor);
        after_aggregate_ratio = after_demand / cap;
        after_ratio = max(after_ratio, after_aggregate_ratio);
    }

    int touched_die_gidx =
        p1_die_gcell_idx_for_route_edge_cpu(idx, cache, max_state);
    if (max_state.die_count > 0 &&
        !max_state.die_gcell_capacity.empty() &&
        !max_state.die_gcell_demand.empty()) {
        for (int die = 0; die < max_state.die_count; ++die) {
            int die_gidx = die * gcell_count + gidx;
            if (die_gidx < 0 ||
                die_gidx >= (int)max_state.die_gcell_capacity.size() ||
                die_gidx >= (int)max_state.die_gcell_demand.size())
                continue;
            double die_cap = max_state.die_gcell_capacity[die_gidx];
            if (die_cap <= 0.001) continue;
            double die_demand = max_state.die_gcell_demand[die_gidx];
            if (die_gidx == touched_die_gidx)
                die_demand = max(0.0, die_demand - demand_factor);
            after_ratio = max(after_ratio, max(0.0, die_demand) / die_cap);
        }
    }

    double gain =
        p1_max_gcell_pressure_value_cpu(before_ratio, max_state) -
        p1_max_gcell_pressure_value_cpu(after_ratio, max_state);
    if (before_aggregate_ratio >= max_state.max_ratio - 1e-9 &&
        after_aggregate_ratio < before_aggregate_ratio - 1e-9)
        gain += 1000000.0 *
                max(0.0, before_aggregate_ratio - after_aggregate_ratio);
    return max(0.0, gain);
}

static inline bool p1_max_gcell_target_reached_cpu(
    const MaxGcellCongestionSnapshot &max_state) {
    if (!P1_MAX_GCELL_PRIORITY_MODE) return false;
    double target_ratio = p1_max_gcell_target_ratio_cpu();
    return max_state.max_ratio < target_ratio - 1e-9;
}

static inline MaxGcellDelta max_gcell_delta_cpu(
    vector<pair<int, double>> deltas,
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu,
    const MaxGcellCongestionSnapshot &max_state) {
    MaxGcellDelta out;
    out.before_max_ratio = max_state.max_ratio;
    out.after_max_ratio = max_state.max_ratio;
    if (deltas.empty()) return out;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });

    vector<pair<int, double>> merged;
    merged.reserve(deltas.size());
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (idx >= 0 && idx < TOTAL_GRID_SIZE && fabs(delta) > 1e-12)
            merged.push_back({idx, delta});
    }
    if (merged.empty()) return out;

    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    int gcell_y = max_state.gcell_y > 0 ? max_state.gcell_y : max(1, canonical_grid_y());
    int gcell_count = (int)max_state.gcell_capacity.size();
    vector<double> gcell_delta(gcell_count, 0.0);
    vector<double> die_gcell_delta(max_state.die_gcell_capacity.size(), 0.0);
    vector<int> touched_gcells;
    touched_gcells.reserve(merged.size());
    for (const auto &kv : merged) {
        int idx = kv.first;
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || !cache.routable[idx]) continue;
        if (idx >= (int)capacity_cpu.size() || (double)capacity_cpu[idx] <= 0.001)
            continue;
        int gidx = gcell_idx_for_route_edge_cpu(idx, cache, gcell_y);
        if (gidx < 0 || gidx >= gcell_count) continue;
        if (fabs(gcell_delta[gidx]) <= 1e-12)
            touched_gcells.push_back(gidx);
        gcell_delta[gidx] += kv.second;
        int die_gidx =
            p1_die_gcell_idx_for_route_edge_cpu(idx, cache, max_state);
        if (die_gidx >= 0 && die_gidx < (int)die_gcell_delta.size())
            die_gcell_delta[die_gidx] += kv.second;
    }
    if (touched_gcells.empty()) return out;
    sort(touched_gcells.begin(), touched_gcells.end());
    touched_gcells.erase(unique(touched_gcells.begin(), touched_gcells.end()),
                         touched_gcells.end());

    unordered_set<int> touched;
    touched.reserve(touched_gcells.size() * 2 + 8);
    for (int gidx : touched_gcells) touched.insert(gidx);

    double untouched_top_ratio = 0.0;
    for (const auto &entry : max_state.top_edges) {
        if (touched.find(entry.idx) == touched.end()) {
            untouched_top_ratio = max(untouched_top_ratio, entry.ratio);
            break;
        }
    }

    double target_ratio =
        max(0.05, min(2.0, P1_MAX_GCELL_TARGET_PERCENT / 100.0));
    double plateau_ratio = target_ratio;
    if (!max_state.top_edges.empty()) {
        int top_limit = min((int)max_state.top_edges.size(), 64);
        double top_sum = 0.0;
        for (int k = 0; k < top_limit; ++k) top_sum += max_state.top_edges[k].ratio;
        plateau_ratio = max(target_ratio, top_sum / (double)top_limit);
    }

    struct LocalGcellStats {
        double aggregate_ratio = 0.0;
        double effective_ratio = 0.0;
        double excess_demand = 0.0;
        double pressure = 0.0;
    };
    auto local_stats = [&] (int gidx, bool after_delta) {
        LocalGcellStats st;
        if (gidx < 0 || gidx >= gcell_count ||
            gidx >= (int)max_state.gcell_capacity.size() ||
            gidx >= (int)max_state.gcell_demand.size())
            return st;
        double cap = max_state.gcell_capacity[gidx];
        if (cap > 0.001) {
            double demand = max(0.0, max_state.gcell_demand[gidx] +
                                     (after_delta ? gcell_delta[gidx] : 0.0));
            double ratio = demand / cap;
            st.aggregate_ratio = max(st.aggregate_ratio, ratio);
            st.effective_ratio = max(st.effective_ratio, ratio);
            st.excess_demand += max(0.0, demand - target_ratio * cap);
        }
        if (max_state.die_count > 0 &&
            !max_state.die_gcell_capacity.empty() &&
            !max_state.die_gcell_demand.empty()) {
            for (int die = 0; die < max_state.die_count; ++die) {
                int die_gidx = die * gcell_count + gidx;
                if (die_gidx < 0 ||
                    die_gidx >= (int)max_state.die_gcell_capacity.size() ||
                    die_gidx >= (int)max_state.die_gcell_demand.size())
                    continue;
                double die_cap = max_state.die_gcell_capacity[die_gidx];
                if (die_cap <= 0.001) continue;
                double die_demand = max(
                    0.0,
                    max_state.die_gcell_demand[die_gidx] +
                        (after_delta && die_gidx < (int)die_gcell_delta.size()
                             ? die_gcell_delta[die_gidx] : 0.0));
                double die_ratio = die_demand / die_cap;
                st.effective_ratio = max(st.effective_ratio, die_ratio);
                st.excess_demand +=
                    max(0.0, die_demand - target_ratio * die_cap);
            }
        }
        st.pressure =
            p1_max_gcell_pressure_value_cpu(st.effective_ratio, max_state);
        return st;
    };

    double touched_after_aggregate_max = 0.0;
    for (int gidx : touched_gcells) {
        LocalGcellStats before_st = local_stats(gidx, false);
        LocalGcellStats after_st = local_stats(gidx, true);
        double before_ratio = before_st.aggregate_ratio;
        double after_ratio = after_st.aggregate_ratio;
        double before_effective_ratio = before_st.effective_ratio;
        double after_effective_ratio = after_st.effective_ratio;
        double local_pressure_delta = after_st.pressure - before_st.pressure;
        touched_after_aggregate_max =
            max(touched_after_aggregate_max, after_ratio);
        out.pressure_delta += local_pressure_delta;
        if (before_effective_ratio >= target_ratio - 1e-9) {
            out.touched_over_target_count++;
            out.over_target_pressure_delta += local_pressure_delta;
            out.over_target_demand_delta +=
                after_st.excess_demand - before_st.excess_demand;
            if (after_effective_ratio < before_effective_ratio - 1e-9 ||
                after_st.excess_demand < before_st.excess_demand - 1e-9)
                out.relieved_over_target_count++;
        }
        if (before_ratio >= plateau_ratio - 1e-9) {
            out.touched_plateau_count++;
            out.plateau_pressure_delta += local_pressure_delta;
            out.plateau_demand_delta +=
                after_st.excess_demand - before_st.excess_demand;
            if (after_ratio < before_ratio - 1e-9 ||
                after_st.excess_demand < before_st.excess_demand - 1e-9)
                out.relieved_plateau_count++;
        }
        if (gidx == max_state.max_idx) {
            out.touched_current_max = true;
            out.current_max_delta = after_ratio - before_ratio;
        }
        if (before_ratio >= max_state.max_ratio - 1e-9 &&
            after_ratio < before_ratio - 1e-9)
            out.relieved_extreme_edge = true;
    }

    out.after_max_ratio = max(untouched_top_ratio, touched_after_aggregate_max);
    out.creates_worse_than_before =
        touched_after_aggregate_max >
            max_state.max_ratio + P1_MAX_GCELL_NEW_MAX_SLACK_RATIO;
    return out;
}

static inline double p1_max_gcell_remove_gain_cpu(
    const vector<pair<int, double>> &remove_probe,
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu,
    const MaxGcellCongestionSnapshot &max_state) {
    if (!P1_MAX_GCELL_PRIORITY_MODE || remove_probe.empty())
        return 0.0;
    vector<pair<int, double>> tmp = remove_probe;
    MaxGcellDelta d = max_gcell_delta_cpu(tmp, demand_cpu, capacity_cpu, max_state);
    double gain = max(0.0, -d.pressure_delta);
    if (d.relieved_extreme_edge)
        gain += 1000000.0 * max(0.0, d.before_max_ratio - d.after_max_ratio);
    return gain;
}


static inline P1GcellTargetProgressCpu
p1_gcell_target_progress_snapshot_cpu(
    const MaxGcellCongestionSnapshot &max_state) {
    P1GcellTargetProgressCpu out;
    if (!P1_MAX_GCELL_PRIORITY_MODE ||
        max_state.gcell_demand.empty() ||
        max_state.gcell_capacity.empty())
        return out;
    double target = p1_max_gcell_target_ratio_cpu();
    int n = min((int)max_state.gcell_demand.size(),
                (int)max_state.gcell_capacity.size());
    for (int gidx = 0; gidx < n; ++gidx) {
        double ratio = p1_effective_gcell_ratio_cpu(max_state, gidx);
        double excess =
            p1_effective_gcell_excess_demand_cpu(max_state, gidx, target);
        if (ratio < target - 1e-9 || excess <= 1e-9) continue;
        out.over_target_count++;
        out.over_target_demand += excess;
        out.over_target_pressure +=
            p1_max_gcell_pressure_value_cpu(ratio, max_state) -
            p1_max_gcell_pressure_value_cpu(target, max_state);
    }
    return out;
}

static inline bool p1_gcell_target_progress_materially_improved_cpu(
    const P1GcellTargetProgressCpu &before,
    const P1GcellTargetProgressCpu &after) {
    int count_improve = before.over_target_count - after.over_target_count;
    double demand_improve =
        before.over_target_demand - after.over_target_demand;
    double pressure_improve =
        before.over_target_pressure - after.over_target_pressure;
    bool absolute_count_progress = count_improve >= 8;
    bool absolute_demand_progress = demand_improve >= 64.0;
    bool absolute_pressure_progress = pressure_improve >= 4096.0;
    int count_threshold =
        max(1, (int)ceil(0.005 * (double)max(1, before.over_target_count)));
    double demand_threshold =
        max(1.0, 0.005 * max(0.0, before.over_target_demand));
    double pressure_threshold =
        max(1.0, 0.005 * max(0.0, before.over_target_pressure));
    return absolute_count_progress ||
           absolute_demand_progress ||
           absolute_pressure_progress ||
           count_improve >= count_threshold ||
           demand_improve >= demand_threshold ||
           pressure_improve >= pressure_threshold;
}

static inline int p1_max_gcell_delta_reject_reason_cpu(
    const MaxGcellDelta &d,
    double total_overflow_delta,
    double total_overflow_slack,
    bool require_current_max_relief = false) {
    if (!P1_MAX_GCELL_PRIORITY_MODE) return 1;
    if (d.creates_worse_than_before) return 3;
    if (d.after_max_ratio > d.before_max_ratio + 1e-9)
        return 4;
    bool max_ratio_improved =
        d.after_max_ratio < d.before_max_ratio - 1e-9;
    bool relieves_active_plateau =
        d.relieved_extreme_edge ||
        (d.touched_current_max && d.current_max_delta < -1e-9) ||
        d.relieved_plateau_count > 0;
    if (!max_ratio_improved && d.pressure_delta >= -1e-6 &&
        !relieves_active_plateau)
        return 2;
    if (require_current_max_relief) {
        double target_ratio =
            max(0.05, min(2.0, P1_MAX_GCELL_TARGET_PERCENT / 100.0));
        bool current_plateau_relieved =
            d.relieved_extreme_edge ||
            (d.touched_current_max && d.current_max_delta < -1e-9) ||
            d.after_max_ratio < d.before_max_ratio - 1e-9;
        bool hotspot_relieved =
            (d.relieved_plateau_count > 0 && d.plateau_pressure_delta < -1e-6) ||
            (d.relieved_over_target_count > 0 &&
             d.over_target_pressure_delta < -1e-6) ||
            current_plateau_relieved;
        if (d.before_max_ratio >= target_ratio - 1e-9 &&
            !hotspot_relieved)
            return 6;
    }
    if (total_overflow_delta > max(0.0, total_overflow_slack))
        return 7;
    return 0;
}

static inline void apply_max_gcell_snapshot_deltas_cpu(
    MaxGcellCongestionSnapshot &max_state,
    vector<pair<int, double>> deltas) {
    if (max_state.gcell_capacity.empty() || deltas.empty()) return;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    int gcell_y = max_state.gcell_y > 0 ? max_state.gcell_y
                                        : max(1, canonical_grid_y());
    int gcell_count = (int)max_state.gcell_capacity.size();
    vector<int> touched_gcells;
    touched_gcells.reserve(deltas.size());
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || fabs(delta) < 1e-12 ||
            !cache.routable[idx])
            continue;
        int gidx = gcell_idx_for_route_edge_cpu(idx, cache, gcell_y);
        if (gidx < 0 || gidx >= gcell_count) continue;
        max_state.gcell_demand[gidx] =
            max(0.0, max_state.gcell_demand[gidx] + delta);
        int die_gidx =
            p1_die_gcell_idx_for_route_edge_cpu(idx, cache, max_state);
        if (die_gidx >= 0 &&
            die_gidx < (int)max_state.die_gcell_demand.size()) {
            max_state.die_gcell_demand[die_gidx] =
                max(0.0, max_state.die_gcell_demand[die_gidx] + delta);
        }
        touched_gcells.push_back(gidx);
    }
    if (touched_gcells.empty()) return;
    sort(touched_gcells.begin(), touched_gcells.end());
    touched_gcells.erase(unique(touched_gcells.begin(), touched_gcells.end()),
                         touched_gcells.end());

    vector<int> candidate_gcells;
    candidate_gcells.reserve(max_state.top_edges.size() +
                             max_state.effective_top_edges.size() +
                             touched_gcells.size());
    for (const auto &entry : max_state.top_edges)
        candidate_gcells.push_back(entry.idx);
    for (const auto &entry : max_state.effective_top_edges)
        candidate_gcells.push_back(entry.idx);
    candidate_gcells.insert(candidate_gcells.end(),
                            touched_gcells.begin(), touched_gcells.end());
    sort(candidate_gcells.begin(), candidate_gcells.end());
    candidate_gcells.erase(unique(candidate_gcells.begin(), candidate_gcells.end()),
                           candidate_gcells.end());

    vector<AceRatioEntry> entries;
    vector<AceRatioEntry> effective_entries;
    entries.reserve(candidate_gcells.size());
    effective_entries.reserve(candidate_gcells.size());
    max_state.max_ratio = 0.0;
    max_state.max_idx = -1;
    max_state.die_local_max_ratio = 0.0;
    max_state.die_local_max_idx = -1;
    max_state.effective_max_ratio = 0.0;
    max_state.effective_max_idx = -1;
    for (int gidx : candidate_gcells) {
        if (gidx < 0 || gidx >= gcell_count) continue;
        double die_max_ratio = 0.0;
        if (max_state.die_count > 0 &&
            gidx < (int)max_state.gcell_die_max_ratio.size()) {
            for (int die = 0; die < max_state.die_count; ++die) {
                int die_gidx = die * gcell_count + gidx;
                if (die_gidx < 0 ||
                    die_gidx >= (int)max_state.die_gcell_capacity.size() ||
                    die_gidx >= (int)max_state.die_gcell_demand.size())
                    continue;
                double die_cap = max_state.die_gcell_capacity[die_gidx];
                if (die_cap <= 0.001) continue;
                die_max_ratio = max(
                    die_max_ratio,
                    max(0.0, max_state.die_gcell_demand[die_gidx]) / die_cap);
            }
            max_state.gcell_die_max_ratio[gidx] = die_max_ratio;
            if (die_max_ratio > max_state.die_local_max_ratio) {
                max_state.die_local_max_ratio = die_max_ratio;
                max_state.die_local_max_idx = gidx;
            }
        }
        double aggregate_ratio =
            p1_aggregate_gcell_ratio_cpu(max_state, gidx);
        double effective_ratio =
            p1_effective_gcell_ratio_cpu(max_state, gidx);
        if (aggregate_ratio > 0.0) entries.push_back({aggregate_ratio, gidx});
        if (effective_ratio > 0.0)
            effective_entries.push_back({effective_ratio, gidx});
        if (aggregate_ratio > max_state.max_ratio) {
            max_state.max_ratio = aggregate_ratio;
            max_state.max_idx = gidx;
        }
        if (effective_ratio > max_state.effective_max_ratio) {
            max_state.effective_max_ratio = effective_ratio;
            max_state.effective_max_idx = gidx;
        }
    }
    auto better_ratio = [] (const AceRatioEntry &a,
                            const AceRatioEntry &b) {
        return a.ratio > b.ratio;
    };
    int keep = max(1, min(P1_MAX_GCELL_TOP_EDGE_COUNT, (int)entries.size()));
    if (keep < (int)entries.size()) {
        nth_element(entries.begin(), entries.begin() + keep,
                    entries.end(), better_ratio);
        entries.resize(keep);
    }
    sort(entries.begin(), entries.end(), better_ratio);
    max_state.top_edges = std::move(entries);
    int effective_keep = max(
        1, min(P1_MAX_GCELL_TOP_EDGE_COUNT, (int)effective_entries.size()));
    if (effective_keep < (int)effective_entries.size()) {
        nth_element(effective_entries.begin(),
                    effective_entries.begin() + effective_keep,
                    effective_entries.end(), better_ratio);
        effective_entries.resize(effective_keep);
    }
    sort(effective_entries.begin(), effective_entries.end(), better_ratio);
    max_state.effective_top_edges = std::move(effective_entries);
}

static inline int inject_p1_gcell_history_bias_cpu(
    vector<float> &history_cpu,
    const MaxGcellCongestionSnapshot &max_state,
    double ratio_cut,
    double scale) {
    if (!P1_MAX_GCELL_PRIORITY_MODE || max_state.top_edges.empty() ||
        TOTAL_GRID_SIZE <= 0)
        return 0;
    if ((int)history_cpu.size() != TOTAL_GRID_SIZE)
        history_cpu.assign(TOTAL_GRID_SIZE, 0.0f);
    int gcell_count = (int)max_state.gcell_capacity.size();
    if (gcell_count <= 0) return 0;
    vector<float> gcell_weight(gcell_count, 0.0f);
    int weighted_gcells = 0;
    double target = max(0.05, min(2.0, P1_MAX_GCELL_TARGET_PERCENT / 100.0));
    ratio_cut = max(target, ratio_cut);
    vector<int> priority_gcells =
        p1_priority_gcell_indices_cpu(max_state, -1, true);
    for (int gidx : priority_gcells) {
        if (gidx < 0 || gidx >= gcell_count) continue;
        double ratio = p1_effective_gcell_ratio_cpu(max_state, gidx);
        if (ratio <= 0.0) continue;
        if (ratio < ratio_cut - 1e-9) continue;
        double pressure = p1_max_gcell_pressure_value_cpu(ratio, max_state);
        double excess = max(0.0, ratio - ratio_cut);
        gcell_weight[gidx] = (float)min(500.0, scale * (8.0 * excess + 0.00008 * pressure));
        if (gcell_weight[gidx] > 0.0f) weighted_gcells++;
    }
    if (weighted_gcells == 0) return 0;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    int gcell_y = max_state.gcell_y > 0 ? max_state.gcell_y : max(1, canonical_grid_y());
    int biased_edges = 0;
    for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
        if (!cache.routable[idx]) continue;
        int gidx = gcell_idx_for_route_edge_cpu(idx, cache, gcell_y);
        if (gidx < 0 || gidx >= gcell_count) continue;
        float w = gcell_weight[gidx];
        if (w <= 0.0f) continue;
        history_cpu[idx] = min(500.0f, history_cpu[idx] + w);
        biased_edges++;
    }
    return biased_edges;
}

#endif  // F3DGR_RESOURCES_P1_GCELL_OBJECTIVES_PART

#if defined(F3DGR_RESOURCES_ROUTE_DELTA_GEOMETRY_PART)
// Expanded inside graph at the original resource-helper position.
static inline void add_delta_cpu(vector<pair<int, double>> &deltas, int idx, double delta) {
    if (idx < 0 || idx >= TOTAL_GRID_SIZE || fabs(delta) < 1e-12) return;
    deltas.push_back({idx, delta});
}

static inline double routing_edge_length_microns_cpu(int direction,
                                                     int edge_index) {
    const vector<int> &lengths = direction == 0 ? db::x_edge_len
                                                : db::y_edge_len;
    if (edge_index < 0 || edge_index >= (int)lengths.size())
        return 0.0;
    const double length_dbu = (double)lengths[edge_index];
    if (length_dbu <= 0.0) return 0.0;
    if (db::def_unit > 0)
        return length_dbu / (double)db::def_unit;
    return length_dbu;
}

static inline double ordinary_via_landing_min_length_microns_cpu(int l) {
    if (l < 0 || l >= (int)db::layers.size()) return 0.0;
    const double min_len = db::layers[l].min_len;
    return std::isfinite(min_len) && min_len > 0.0 ? min_len : 0.0;
}

// CUGR-style ordinary-via landing shadow.  A via transition consumes a local
// min-area/enclosure-like wire shadow on each adjacent metal layer.  The
// shadow demand is distributed to the neighboring preferred-direction edges
// according to their physical edge lengths.  This is still a soft routing
// proxy; it is not the ordinary-via site counter and not GRT wire overflow.
template <typename Visitor>
static inline bool visit_ordinary_via_landing_shadow_edges_cpu(
    int l,
    int x,
    int y,
    double demand_factor,
    Visitor visit) {
    if (fabs(demand_factor) <= 1e-12) return true;
    if (l < 0 || l >= L || !IDX_in_bounds(l, x, y)) return false;
    const int dir = (l & 1) ^ DIR;
    const int coord = dir == 0 ? x : y;
    const int limit = dir == 0 ? layer_X[l] : layer_Y[l];
    if (limit <= 0) return false;

    const double lower_len =
        coord > 0 ? routing_edge_length_microns_cpu(dir, coord - 1) : 0.0;
    const double upper_len =
        coord < limit - 1 ? routing_edge_length_microns_cpu(dir, coord) : 0.0;
    const double min_len =
        ordinary_via_landing_min_length_microns_cpu(l);
    return f3dgr::visitOrdinaryViaLandingShadowByLengths(
        coord, limit, lower_len, upper_len, min_len, demand_factor,
        [&] (int edge_coord, double shadow_demand) {
        const int ex = dir == 0 ? edge_coord : x;
        const int ey = dir == 0 ? y : edge_coord;
        if (!IDX_in_bounds(l, ex, ey)) return false;
        visit(IDX(l, ex, ey), shadow_demand);
        return true;
        });
}

static inline bool add_ordinary_via_landing_shadow_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l,
    int x,
    int y,
    double demand_factor) {
    return visit_ordinary_via_landing_shadow_edges_cpu(
        l, x, y, demand_factor,
        [&] (int idx, double delta) {
            add_delta_cpu(deltas, idx, delta);
        });
}

static inline double ordinary_via_side_landing_length_microns_cpu(
    int route_layer, bool above) {
    const int db_layer = route_layer + 1;
    if (route_layer < 0 || route_layer >= L || db_layer >= int(db::layers.size()))
        return std::numeric_limits<double>::quiet_NaN();
    const auto& tech = db::layers[db_layer];
    if (!(tech.via_landing_length_below > 0.0 || tech.via_landing_length_above > 0.0))
        return std::max(0.0, tech.min_len);
    return above ? tech.via_landing_length_above : tech.via_landing_length_below;
}

// One original net's complete via-cut image owns one overlapping metal
// landing per (layer,x,y). Adjacent cuts remain distinct counted vias; their
// centered enclosure on a shared metal layer is the geometric union.
static inline bool build_ordinary_via_shadow_union_cpu(
    const vector<pair<int, double>>& complete_positive_cuts,
    const vector<float>& capacity_cpu,
    vector<pair<int, double>>& shadow) {
    shadow.clear();
    map<int, double> landing_length;
    for (const auto& cut : complete_positive_cuts) {
        if (cut.first < 0 || cut.first >= TOTAL_GRID_SIZE ||
            !std::isfinite(cut.second) || cut.second < 0.0) return false;
        if (cut.second == 0.0) continue;
        const GridCoord at = IDX_decode(cut.first);
        if (at.l + 1 >= L || !full_stack_same_die_layer_cpu(at.l, at.l + 1))
            return false;
        for (int side = 0; side < 2; ++side) {
            const int l = at.l + side;
            if (!IDX_in_bounds(l, at.x, at.y))
                return false;
            const double length = ordinary_via_side_landing_length_microns_cpu(l,side == 0);
            if (!std::isfinite(length) || length < 0.0) return false;
            const int key = IDX(l, at.x, at.y);
            landing_length[key] = std::max(landing_length[key], length * cut.second);
        }
    }
    map<int, double> track;
    for (const auto& landing : landing_length) {
        const GridCoord at = IDX_decode(landing.first);
        const int direction = full_stack_layer_dir_cpu(at.l);
        const int coord = direction == 0 ? at.x : at.y;
        const int limit = direction == 0 ? layer_X[at.l] : layer_Y[at.l];
        const double lower = coord > 0 ? routing_edge_length_microns_cpu(direction, coord-1) : 0.0;
        const double upper = coord+1 < limit ? routing_edge_length_microns_cpu(direction, coord) : 0.0;
        if (!f3dgr::visitOrdinaryViaLandingShadowByLengths(
                coord, limit, lower, upper, landing.second, 1.0,
                [&](int edge_coord, double demand) {
                    const int index = direction == 0 ? IDX(at.l, edge_coord, at.y)
                                                     : IDX(at.l, at.x, edge_coord);
                    if (index < 0 || index >= int(capacity_cpu.size())) return false;
                    // A blocked GCell edge says nothing about local via
                    // enclosure feasibility. This wire-track proxy omits it.
                    if (capacity_cpu[index] > 0.0f) track[index] += demand;
                    return true;
                })) return false;
    }
    shadow.assign(track.begin(), track.end());
    return true;
}

static inline bool build_canonical_ordinary_via_shadow_image_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceImage& image,
    const vector<float>& capacity_cpu, vector<pair<int, double>>& shadow) {
    if (!image.valid()) return false;
    vector<pair<int, double>> cuts;
    for (const auto& cut : image.ordinaryViaDemand()) {
        const auto& key = cut.first;
        cuts.push_back({IDX(key.lower_layer, key.x, key.y), cut.second});
    }
    return build_ordinary_via_shadow_union_cpu(cuts, capacity_cpu, shadow);
}

static inline bool build_canonical_ordinary_via_shadow_replacement_cpu(
    const f3dgr::canonical_net::CanonicalNetResourceImage& before,
    const f3dgr::canonical_net::CanonicalNetResourceImage& after,
    const vector<float>& capacity_cpu, vector<pair<int, double>>& lower,
    vector<pair<int, double>>& upper) {
    // The complete signed union patch is carried in lower; upper stays empty.
    // These are compatibility buckets, not separately charged physical sides.
    lower.clear(); upper.clear();
    vector<pair<int, double>> old_shadow, new_shadow;
    if (!build_canonical_ordinary_via_shadow_image_cpu(before, capacity_cpu, old_shadow) ||
        !build_canonical_ordinary_via_shadow_image_cpu(after, capacity_cpu, new_shadow))
        return false;
    map<int, double> delta;
    for (const auto& edge : old_shadow) delta[edge.first] -= edge.second;
    for (const auto& edge : new_shadow) delta[edge.first] += edge.second;
    for (const auto& edge : delta)
        if (std::fabs(edge.second) > 1e-12) lower.push_back(edge);
    return true;
}

// Map a fixed track reservation at one GCell point to the neighboring
// preferred-direction edges.  Each existing side receives the same track
// demand, matching the local landing-shadow edge convention while keeping the
// value independent of GCell length and LEF minimum length.
template <typename Visitor>
static inline bool visit_ordinary_via_fixed_track_shadow_edges_cpu(
    int l,
    int x,
    int y,
    double track_demand,
    Visitor visit) {
    if (fabs(track_demand) <= 1e-12) return true;
    if (!std::isfinite(track_demand) || l < 0 || l >= L ||
        !IDX_in_bounds(l, x, y))
        return false;
    const int dir = (l & 1) ^ DIR;
    const int coord = dir == 0 ? x : y;
    const int limit = dir == 0 ? layer_X[l] : layer_Y[l];
    if (coord < 0 || coord >= limit || limit <= 1) return false;
    bool emitted = false;
    auto emit_edge = [&] (int edge_coord) {
        if (edge_coord < 0 || edge_coord >= limit) return true;
        const int ex = dir == 0 ? edge_coord : x;
        const int ey = dir == 0 ? y : edge_coord;
        if (!IDX_in_bounds(l, ex, ey)) return false;
        visit(IDX(l, ex, ey), track_demand);
        emitted = true;
        return true;
    };
    if (coord > 0 && !emit_edge(coord - 1)) return false;
    if (coord < limit - 1 && !emit_edge(coord)) return false;
    return emitted;
}

static inline bool add_ordinary_via_fixed_track_shadow_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l,
    int x,
    int y,
    double track_demand) {
    return visit_ordinary_via_fixed_track_shadow_edges_cpu(
        l, x, y, track_demand,
        [&] (int idx, double delta) { add_delta_cpu(deltas, idx, delta); });
}

static inline void add_wire_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l,
    int x0,
    int y0,
    int x1,
    int y1,
    double delta) {
    if (l < 0 || l >= L) return;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    auto add_routable_delta = [&] (int x, int y) {
        if (!IDX_in_bounds(l, x, y)) return;
        int idx = IDX(l, x, y);
        if (idx >= 0 && idx < TOTAL_GRID_SIZE && cache.routable[idx])
            add_delta_cpu(deltas, idx, delta);
    };
    if (x0 < x1) for (int x = x0; x < x1; ++x)
        add_routable_delta(x, y0);
    if (x1 < x0) for (int x = x1; x < x0; ++x)
        add_routable_delta(x, y0);
    if (y0 < y1) for (int y = y0; y < y1; ++y)
        add_routable_delta(x0, y);
    if (y1 < y0) for (int y = y1; y < y0; ++y)
        add_routable_delta(x0, y);
}

static inline bool add_via_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int l0,
    int l1,
    int x,
    int y,
    double delta) {
    int minl = min(l0, l1), maxl = max(l0, l1);
    if (minl < 0 || maxl >= L || minl == maxl) return false;
    if (!isLegalLayerIntervalUnified(minl, maxl)) return false;
    for (int l = minl; l <= maxl; ++l)
        if (!IDX_in_bounds(l, x, y)) return false;
    int transition = minl;
    while (transition < maxl) {
        if (isDieCrossingAdjacent(transition, transition + 1)) {
            ++transition;
            continue;
        }
        const int run_lower = transition;
        while (transition < maxl &&
               !isDieCrossingAdjacent(transition, transition + 1))
            ++transition;
        const int run_upper = transition;
        if (!add_ordinary_via_landing_shadow_deltas_cpu(
                deltas, run_lower, x, y, delta) ||
            !add_ordinary_via_landing_shadow_deltas_cpu(
                deltas, run_upper, x, y, delta) ||
            !f3dgr::visitOrdinaryViaStackInteriorLayers(
                run_lower, run_upper, delta,
                [&] (int layer, double track_demand) {
                    return add_ordinary_via_fixed_track_shadow_deltas_cpu(
                        deltas, layer, x, y, track_demand);
                }))
            return false;
    }
    return true;
}

static inline bool add_hbt_area_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_l,
    int upper_x,
    int upper_y,
    double delta) {
    if (fabs(delta) < 1e-12) return true;
    if (lower_l < 0 || upper_l < 0 || lower_l >= L || upper_l >= L)
        return false;
    if (!IDX_in_bounds(lower_l, lower_x, lower_y) ||
        !IDX_in_bounds(upper_l, upper_x, upper_y))
        return false;
    add_delta_cpu(deltas, IDX(lower_l, lower_x, lower_y), 0.5 * delta);
    add_delta_cpu(deltas, IDX(upper_l, upper_x, upper_y), 0.5 * delta);
    return true;
}

static inline bool add_offset_hbt_demand_delta_cpu(
    vector<pair<int, double>> &deltas,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_x,
    int upper_y,
    double delta) {
    if (lower_l < 0 || lower_l + 1 >= L) return false;
    if (!isDieCrossingAdjacent(lower_l, lower_l + 1)) return false;
    if (!isLegalOffsetHBTEdge(lower_l, lower_x, lower_y, upper_x, upper_y))
        return false;
    return add_hbt_area_deltas_cpu(
        deltas, lower_l, lower_x, lower_y, lower_l + 1, upper_x, upper_y,
        delta);
}

static inline bool add_route_step_deltas_cpu(
    vector<pair<int, double>> &deltas,
    int a,
    int b,
    double delta) {
    if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE || b >= TOTAL_GRID_SIZE)
        return false;
    if (!route_pair_geometry_legal_cpu(a, b))
        return false;
    GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
    if (ca.l == cb.l) {
        if (ca.x != cb.x && ca.y != cb.y) return false;
        add_wire_deltas_cpu(deltas, ca.l, ca.x, ca.y, cb.x, cb.y, delta);
        return true;
    }

    // FastRoute's reported GRT overflow is defined on same-layer horizontal
    // and vertical routing edges.  Layer transitions do not consume this wire
    // capacity directly; F3DGR tracks ordinary via and HBT pressure in separate
    // resource arrays.  Keeping them out of `demand` makes the internal
    // total_overflow objective comparable to OpenROAD's Final congestion
    // report instead of mixing wire, via, and HBT proxies in one scalar.
    return true;
}

static inline double route_pairs_wirelength_dbu_cpu(
    const vector<pair<int, int>> &pairs) {
    map<RoutePairWirelengthIntervalKeyCpu, vector<pair<int, int>>> intervals;
    for (const auto &p : pairs) {
        if (p.first < 0 || p.second < 0 ||
            p.first >= TOTAL_GRID_SIZE || p.second >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(p.first, p.second))
            return std::numeric_limits<double>::quiet_NaN();
        const GridCoord a = IDX_decode(p.first);
        const GridCoord b = IDX_decode(p.second);
        if (a.l != b.l) continue;  // ordinary via/HBT transition, not wire WL
        if (a.x == b.x && a.y == b.y) continue;
        if (a.x != b.x && a.y != b.y)
            return std::numeric_limits<double>::quiet_NaN();
        RoutePairWirelengthIntervalKeyCpu key;
        key.l = a.l;
        key.orient = (a.x != b.x) ? 0 : 1;
        key.fixed = key.orient == 0 ? a.y : a.x;
        const int lo = key.orient == 0 ? min(a.x, b.x) : min(a.y, b.y);
        const int hi = key.orient == 0 ? max(a.x, b.x) : max(a.y, b.y);
        if (hi > lo) intervals[key].push_back({lo, hi});
    }

    const HostEdgeCostCache &wirelength_cache =
        ensure_host_edge_cost_cache_cpu();
    double wirelength = 0.0;
    auto add_interval = [&] (
        const RoutePairWirelengthIntervalKeyCpu &key,
        int lo,
        int hi) {
        if (key.l < 0 || key.l >= L || hi <= lo) return;
        if (key.orient == 1) {
            for (int y = lo; y < hi; ++y) {
                if (y < 0 || y >= Y - 1 ||
                    !IDX_in_bounds(key.l, key.fixed, y))
                    continue;
                int idx = IDX(key.l, key.fixed, y);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    !wirelength_cache.routable[idx] ||
                    y >= (int)db::y_edge_len.size())
                    continue;
                wirelength += (double)db::y_edge_len[y];
            }
        } else {
            for (int x = lo; x < hi; ++x) {
                if (x < 0 || x >= X - 1 ||
                    !IDX_in_bounds(key.l, x, key.fixed))
                    continue;
                int idx = IDX(key.l, x, key.fixed);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    !wirelength_cache.routable[idx] ||
                    x >= (int)db::x_edge_len.size())
                    continue;
                wirelength += (double)db::x_edge_len[x];
            }
        }
    };

    for (auto &kv : intervals) {
        auto &group = kv.second;
        if (group.empty()) continue;
        sort(group.begin(), group.end());
        int cur_lo = group.front().first;
        int cur_hi = group.front().second;
        for (size_t i = 1; i < group.size(); ++i) {
            if (group[i].first <= cur_hi) {
                cur_hi = max(cur_hi, group[i].second);
                continue;
            }
            add_interval(kv.first, cur_lo, cur_hi);
            cur_lo = group[i].first;
            cur_hi = group[i].second;
        }
        add_interval(kv.first, cur_lo, cur_hi);
    }
    return wirelength;
}

static inline double route_pair_replacement_wirelength_delta_dbu_cpu(
    const vector<pair<int, int>> &replaced_pairs,
    const vector<pair<int, int>> &replacement_pairs) {
    const double old_wirelength = route_pairs_wirelength_dbu_cpu(
        replaced_pairs);
    const double new_wirelength = route_pairs_wirelength_dbu_cpu(
        replacement_pairs);
    if (!std::isfinite(old_wirelength) || !std::isfinite(new_wirelength))
        return std::numeric_limits<double>::quiet_NaN();
    return new_wirelength - old_wirelength;
}

#endif  // F3DGR_RESOURCES_ROUTE_DELTA_GEOMETRY_PART

#if defined(F3DGR_RESOURCES_DEMAND_REBUILD_PART)
// ---- moved source boundary: resources/demand_rebuild.hpp ----
// This fragment expands inside the historical `graph` namespace call-site.
static inline bool build_local_via_image_cpu(
    const db::net& net, f3dgr::canonical_net::CanonicalNetResourceImage& image);

void rebuild_all_demand_from_routes() {
    hostSynchronize();
    hostMemset(demand, 0, sizeof(float) * TOTAL_GRID_SIZE);
    hostMemset(pre_demand, 0, sizeof(int) * TOTAL_GRID_SIZE);
    hostMemset(timestamp, 0, sizeof(int) * TOTAL_GRID_SIZE);
    total_wirelength = 0.0;
    total_via_count = 0;
    three_d_hbt_used_count = three_d_hbt_fixed_count;
    if (three_d_hbt_edge_demand != nullptr)
        hostMemset(three_d_hbt_edge_demand, 0, sizeof(float) * TOTAL_GRID_SIZE);

    static vector<int> all_net_ids;
    if ((int)all_net_ids.size() != NET_NUM) {
        all_net_ids.resize(NET_NUM);
        iota(all_net_ids.begin(), all_net_ids.end(), 0);
    }
    hostCopy(net_ids, all_net_ids.data(), sizeof(int) * NET_NUM, HOST_COPY_HOST_TO_RUNTIME);
    int stamp = ++global_timestamp;
    hostLaunch1D(static_cast<size_t>(NET_NUM), commit_wire_demand,
                       NET_NUM, 0, stamp, 1);
    CHECK_HOST_RUNTIME(hostGetLastError());
    CHECK_HOST_RUNTIME(hostSynchronize());
    hostLaunch1D(static_cast<size_t>(NET_NUM), commit_via_demand,
                       NET_NUM, 0, stamp, 1);
    CHECK_HOST_RUNTIME(hostGetLastError());
    CHECK_HOST_RUNTIME(hostSynchronize());
}

void rebuild_authoritative_demand_from_current_routes() {
    if (!three_d_enabled || three_d_layer_to_die == nullptr) {
        rebuild_all_demand_from_routes();
        three_d_physical_demand_authoritative = false;
        return;
    }
    // [commit-refresh] timing (logging only): whole authoritative rebuild
    // (dirty graph refresh + global demand rebuild), printed on exit.
    struct CommitRefreshTimer {
        std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
        ~CommitRefreshTimer() {
            if (!LOG) return;
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("    [commit-refresh] path=authoritative_demand_rebuild nets_all=%d dirty_before=%zu sec=%.3f\n",
                   (int)NET_NUM, dirty_before, sec);
            fflush(stdout);
        }
        size_t dirty_before = 0;
    } commit_refresh_timer;
    commit_refresh_timer.dirty_before = canonical_route_graph_cpu.dirty_nets.size();
    const CanonicalRouteGraphCpu &graph =
        ensure_canonical_route_graph_current_cpu("authoritative_demand_graph");
    hostSynchronize();
    vector<float> demand_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    vector<float> capacity_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    vector<float> hbt_demand_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    vector<float> via_demand_cpu((size_t)TOTAL_GRID_SIZE, 0.0f);
    hostCopy(capacity_cpu.data(), capacity,
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_RUNTIME_TO_HOST);
    vector<pair<int, double>> deltas;
    vector<pair<int, double>> hbt_deltas;
    vector<pair<int, double>> via_deltas;
    deltas.reserve(graph.edges.size());
    hbt_deltas.reserve(graph.edges.size() / 8 + 1);
    via_deltas.reserve(graph.edges.size() / 4 + 1);
    const bool canonical_demand_top_audit =
        std::getenv("MYGR_CANONICAL_DEMAND_TOP_AUDIT") != nullptr;
    vector<float> audit_capacity_cpu;
    vector<float> audit_reroutable_contrib;
    vector<float> audit_wire_contrib;
    vector<float> audit_via_contrib;
    vector<float> audit_hbt_contrib;
    if (canonical_demand_top_audit) {
        audit_capacity_cpu = capacity_cpu;
        audit_reroutable_contrib.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
        audit_wire_contrib.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
        audit_via_contrib.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
        audit_hbt_contrib.assign((size_t)TOTAL_GRID_SIZE, 0.0f);
    }

    unsigned long long active_demand_edges = 0;
    unsigned long long reroutable_demand_edges = 0;
    unsigned long long wire_edges = 0;
    unsigned long long via_edges = 0;
    unsigned long long hbt_edges = 0;
    unsigned long long skipped_illegal = 0;
    unsigned long long hbt_zero_cap_steps = 0;
    unsigned long long hbt_illegal_steps = 0;
    unsigned long long hbt_route_zero_cap_area_skipped = 0;
    unsigned long long via_route_zero_cap_area_skipped = 0;
    double wirelength = 0.0;
    double via_count = 0.0;
    double hbt_resource_units = 0.0;
    double ordinary_via_resource_units = 0.0;
    unsigned long long fixed_extra_route_edges = 0;
    unsigned long long fixed_extra_route_skipped = 0;
    unsigned long long wire_union_input_intervals = 0;
    unsigned long long wire_union_emitted_intervals = 0;
    unsigned long long wire_union_merged_intervals = 0;
    unsigned long long wire_union_overlap_merges = 0;

    struct WireUnionIntervalCpu {
        int lo = 0;
        int hi = 0;
        unsigned char demand_factor = 1;
        bool reroutable = false;
    };
    struct WireUnionKeyCpu {
        // output_nets() serializes every internal subnet plus extra_routes as
        // one original OpenROAD net.  FastRoute then coalesces that complete
        // physical net before replay, so the union owner is the original DB
        // net rather than an implementation-only internal subnet.
        int db_net_id = -1;
        int l = -1;
        int orient = 0;  // 0: x interval at fixed y, 1: y interval at fixed x
        int fixed = 0;
        bool operator==(const WireUnionKeyCpu &other) const {
            return db_net_id == other.db_net_id && l == other.l &&
                   orient == other.orient && fixed == other.fixed;
        }
    };
    struct WireUnionKeyHashCpu {
        size_t operator()(const WireUnionKeyCpu &key) const {
            size_t h = 0;
            auto combine = [&] (int value) {
                h ^= std::hash<int>{}(value) + 0x9e3779b97f4a7c15ULL +
                     (h << 6) + (h >> 2);
            };
            combine(key.db_net_id);
            combine(key.l);
            combine(key.orient);
            combine(key.fixed);
            return h;
        }
    };
    unordered_map<WireUnionKeyCpu,
                  vector<WireUnionIntervalCpu>,
                  WireUnionKeyHashCpu> wire_union_groups;
    wire_union_groups.reserve(graph.edges.size() / 2 + 1);
    // Ordinary vias and HBTs are physical per-net resources just like wire
    // tracks: two serialized pieces of the same original net that cover the
    // same transition materialize one connector, not two.  Keep a complete
    // canonical image per original output net and aggregate those images only
    // after every graph edge and fixed extra route has been visited.  Distinct
    // output nets still add at a shared physical site.
    map<int, f3dgr::canonical_net::CanonicalNetResourceImage>
        transition_resource_union_by_net;
    bool authoritative_resource_union_valid = true;

    const HostEdgeCostCache &wirelength_cache =
        ensure_host_edge_cost_cache_cpu();
    auto add_wirelength_for_edge = [&] (
        const GridCoord &a,
        const GridCoord &b) {
        if (a.l < 0 || a.l >= L || a.l != b.l)
            return;
        if (a.x == b.x) {
            int lo = min(a.y, b.y);
            int hi = max(a.y, b.y);
            for (int y = lo; y < hi; ++y) {
                if (y < 0 || y >= Y - 1 || !IDX_in_bounds(a.l, a.x, y))
                    continue;
                int idx = IDX(a.l, a.x, y);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    !wirelength_cache.routable[idx] ||
                    y >= (int)db::y_edge_len.size())
                    continue;
                wirelength += (double)db::y_edge_len[y];
            }
        } else if (a.y == b.y) {
            int lo = min(a.x, b.x);
            int hi = max(a.x, b.x);
            for (int x = lo; x < hi; ++x) {
                if (x < 0 || x >= X - 1 || !IDX_in_bounds(a.l, x, a.y))
                    continue;
                int idx = IDX(a.l, x, a.y);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    !wirelength_cache.routable[idx] ||
                    x >= (int)db::x_edge_len.size())
                    continue;
                wirelength += (double)db::x_edge_len[x];
            }
        }
    };

    auto add_wirelength_for_interval = [&] (
        int l,
        int orient,
        int fixed,
        int lo,
        int hi) {
        if (l < 0 || l >= L || hi <= lo)
            return;
        if (orient == 1) {
            for (int y = lo; y < hi; ++y) {
                if (y < 0 || y >= Y - 1 || !IDX_in_bounds(l, fixed, y))
                    continue;
                int idx = IDX(l, fixed, y);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    !wirelength_cache.routable[idx] ||
                    y >= (int)db::y_edge_len.size())
                    continue;
                wirelength += (double)db::y_edge_len[y];
            }
        } else {
            for (int x = lo; x < hi; ++x) {
                if (x < 0 || x >= X - 1 || !IDX_in_bounds(l, x, fixed))
                    continue;
                int idx = IDX(l, x, fixed);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                    !wirelength_cache.routable[idx] ||
                    x >= (int)db::x_edge_len.size())
                    continue;
                wirelength += (double)db::x_edge_len[x];
            }
        }
    };

    auto queue_wire_interval_for_union = [&] (
        int db_net_id,
        const GridCoord &ca,
        const GridCoord &cb,
        unsigned char demand_factor,
        bool reroutable) {
        if (db_net_id < 0 || db_net_id >= (int)db::nets.size() ||
            ca.l != cb.l || demand_factor == 0)
            return false;
        if (ca.x == cb.x && ca.y == cb.y)
            return true;
        if (ca.x != cb.x && ca.y != cb.y)
            return false;
        WireUnionKeyCpu key;
        key.db_net_id = db_net_id;
        key.l = ca.l;
        key.orient = (ca.x != cb.x) ? 0 : 1;
        key.fixed = key.orient == 0 ? ca.y : ca.x;
        int lo = key.orient == 0 ? min(ca.x, cb.x) : min(ca.y, cb.y);
        int hi = key.orient == 0 ? max(ca.x, cb.x) : max(ca.y, cb.y);
        if (hi <= lo)
            return true;
        wire_union_groups[key].push_back(
            {lo, hi, demand_factor, reroutable});
        wire_union_input_intervals++;
        return true;
    };

    auto union_transition_resources = [&] (
        int db_net_id,
        int assignment_net_id,
        const GridCoord &ca,
        const GridCoord &cb,
        double demand_factor) {
        if (ca.l == cb.l || demand_factor <= 0.0) return true;
        if (db_net_id < 0 || db_net_id >= (int)db::nets.size() ||
            assignment_net_id < 0 || assignment_net_id >= NET_NUM)
            return false;
        f3dgr::canonical_net::CanonicalNetResourceImage edge_image;
        int lo = min(ca.l, cb.l);
        int hi = max(ca.l, cb.l);
        if (lo < 0 || hi >= L) return false;
        if (hi == lo + 1 && isDieCrossingAdjacent(lo, hi)) {
            int lower_x = ca.l == lo ? ca.x : cb.x;
            int lower_y = ca.l == lo ? ca.y : cb.y;
            int upper_x = ca.l == lo ? cb.x : ca.x;
            int upper_y = ca.l == lo ? cb.y : ca.y;
            if (!isLegalOffsetHBTEdge(
                    lo, lower_x, lower_y, upper_x, upper_y)) {
                hbt_illegal_steps++;
                return false;
            }
            int idx = IDX(lo, lower_x, lower_y);
            if (idx < 0 || idx >= TOTAL_GRID_SIZE) return false;
            if (getHBTEdgeCapacity(lo, lower_x, lower_y) <= 0.001f)
                hbt_zero_cap_steps++;
            if (!edge_image.addHbt(
                    f3dgr::canonical_net::makeHbtResourceKey(
                        {lo, lower_x, lower_y},
                        {hi, upper_x, upper_y}),
                    demand_factor))
                return false;
        } else {
            if (ca.x != cb.x || ca.y != cb.y) return false;
            if (!isLegalLayerIntervalUnified(lo, hi)) return false;
            if (!pairedHBTSameCoordIntervalPermittedForNet(
                    assignment_net_id, lo, hi, ca.x, ca.y))
                return false;
            for (int l = lo; l < hi; ++l) {
                if (!isDieCrossingAdjacent(l, l + 1)) {
                    int via_idx = ordinary_via_resource_index_cpu(
                        l, ca.x, ca.y);
                    if (via_idx < 0 ||
                        !edge_image.addOrdinaryVia(
                            {l, ca.x, ca.y}, demand_factor))
                        return false;
                    continue;
                }
                if (!isLegalHBTEdge(l, ca.x, ca.y)) {
                    hbt_illegal_steps++;
                    continue;
                }
                if (getHBTEdgeCapacity(l, ca.x, ca.y) <= 0.001f)
                    hbt_zero_cap_steps++;
                if (!edge_image.addHbt(
                        f3dgr::canonical_net::makeHbtResourceKey(
                            {l, ca.x, ca.y},
                            {l + 1, ca.x, ca.y}),
                        demand_factor))
                    return false;
            }
        }
        auto &net_image = transition_resource_union_by_net[db_net_id];
        return net_image.mergeMaxFrom(edge_image);
    };

    auto audit_route_step_contrib = [&] (
        const CanonicalRouteGraphEdgeCpu &edge,
        size_t begin,
        size_t end) {
        if (!canonical_demand_top_audit || begin >= end ||
            end > deltas.size())
            return;
        bool reroutable =
            canonical_route_graph_edge_reroutable_by_rrr_cpu(edge);
        for (size_t i = begin; i < end; ++i) {
            int idx = deltas[i].first;
            if (idx < 0 || idx >= TOTAL_GRID_SIZE) continue;
            float v = (float)deltas[i].second;
            if (reroutable) audit_reroutable_contrib[idx] += v;
            if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Wire)
                audit_wire_contrib[idx] += v;
            else if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Via)
                audit_via_contrib[idx] += v;
            else if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Hbt)
                audit_hbt_contrib[idx] += v;
        }
    };

    for (const auto &edge : graph.edges) {
        if (!edge.active || !edge.demand_bearing ||
            edge.demand_factor == 0 ||
            edge.p0 < 0 || edge.p1 < 0 ||
            edge.p0 >= TOTAL_GRID_SIZE || edge.p1 >= TOTAL_GRID_SIZE)
            continue;
        double demand_factor = (double)edge.demand_factor;
        if (!route_pair_geometry_legal_cpu(edge.p0, edge.p1)) {
            skipped_illegal++;
            continue;
        }
        GridCoord ca = IDX_decode(edge.p0);
        GridCoord cb = IDX_decode(edge.p1);
        if (ca.l == cb.l) {
            if (!queue_wire_interval_for_union(
                    edge.db_net_id, ca, cb,
                    (unsigned char)edge.demand_factor,
                    canonical_route_graph_edge_reroutable_by_rrr_cpu(edge))) {
                skipped_illegal++;
                authoritative_resource_union_valid = false;
                continue;
            }
        } else {
            size_t delta_begin = deltas.size();
            if (!add_route_step_deltas_cpu(
                    deltas, edge.p0, edge.p1, demand_factor)) {
                skipped_illegal++;
                continue;
            }
            if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Hbt ||
                edge.kind == CanonicalRouteGraphEdgeKindCpu::Via) {
                size_t write = delta_begin;
                for (size_t read = delta_begin; read < deltas.size(); ++read) {
                    int idx = deltas[read].first;
                    double delta = deltas[read].second;
                    if (delta > 0.0 && idx >= 0 && idx < TOTAL_GRID_SIZE &&
                        idx < (int)capacity_cpu.size() &&
                        (double)capacity_cpu[idx] <= 0.001) {
                        if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Hbt)
                            hbt_route_zero_cap_area_skipped++;
                        else
                            via_route_zero_cap_area_skipped++;
                        continue;
                    }
                    deltas[write++] = deltas[read];
                }
                deltas.resize(write);
            }
            audit_route_step_contrib(edge, delta_begin, deltas.size());
        }
        if (!union_transition_resources(
                edge.db_net_id, edge.net_id, ca, cb, demand_factor)) {
            skipped_illegal++;
            authoritative_resource_union_valid = false;
        }
        active_demand_edges++;
        if (canonical_route_graph_edge_reroutable_by_rrr_cpu(edge))
            reroutable_demand_edges++;
        if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Wire)
            wire_edges++;
        else if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Hbt)
            hbt_edges++;
        else if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Via)
            via_edges++;
        if (ca.l != cb.l)
            add_wirelength_for_edge(ca, cb);
    }

    // OpenROAD's final replay sees one serialized original net containing its
    // fixed extra_routes followed by all internal subnet route slots.  Queue
    // the fixed geometry before sweeping the wire groups so overlap between
    // either source is max-unioned in the same physical-net image.
    for (int db_net_id = 0; db_net_id < (int)db::nets.size(); ++db_net_id) {
        const auto &db_net = db::nets[db_net_id];
        const auto &extra = db_net.extra_routes;
        if (db_net.local_via_stack) {
            f3dgr::canonical_net::CanonicalNetResourceImage image;
            if (!build_local_via_image_cpu(db_net, image)) {
                fixed_extra_route_skipped++;
                authoritative_resource_union_valid = false;
            } else if (!image.ordinaryViaDemand().empty()) {
                fixed_extra_route_edges += image.ordinaryViaDemand().size();
                transition_resource_union_by_net.emplace(db_net_id, std::move(image));
            }
            continue;
        }
        const int assignment_net_id = db_net.subnets.empty()
            ? -1 : db_net.subnets.front();
        for (size_t i = 0; i + 1 < extra.size(); i += 2) {
            int e0 = extra[i];
            int e1 = extra[i + 1];
            if (e0 < 0 || e1 < 0) {
                fixed_extra_route_skipped++;
                authoritative_resource_union_valid = false;
                continue;
            }
            auto d0 = layer_index::decode_node(e0, X, Y);
            auto d1 = layer_index::decode_node(e1, X, Y);
            int l0 = map_db_layer_to_route_layer(d0.z);
            int l1 = map_db_layer_to_route_layer(d1.z);
            if (!IDX_in_bounds(l0, d0.x, d0.y) ||
                !IDX_in_bounds(l1, d1.x, d1.y)) {
                fixed_extra_route_skipped++;
                authoritative_resource_union_valid = false;
                continue;
            }
            int p0 = IDX(l0, d0.x, d0.y);
            int p1 = IDX(l1, d1.x, d1.y);
            if (p0 == p1) continue;
            if (!route_pair_geometry_legal_cpu(p0, p1)) {
                fixed_extra_route_skipped++;
                authoritative_resource_union_valid = false;
                continue;
            }
            const GridCoord c0 = IDX_decode(p0);
            const GridCoord c1 = IDX_decode(p1);
            if (c0.l == c1.l) {
                // M1 is outside the official signal-routing capacity frame.
                if (d0.z <= 0 || d0.z != d1.z) continue;
                unsigned char demand_factor =
                    db_net_layer_edge_cost_cpu(db_net_id, d0.z, 1);
                if (!queue_wire_interval_for_union(
                        db_net_id, c0, c1, demand_factor, false)) {
                    fixed_extra_route_skipped++;
                    authoritative_resource_union_valid = false;
                    continue;
                }
            } else if (!union_transition_resources(
                           db_net_id, assignment_net_id,
                           c0, c1, 1.0)) {
                fixed_extra_route_skipped++;
                authoritative_resource_union_valid = false;
                continue;
            }
            fixed_extra_route_edges++;
        }
    }

    for (auto &kv : wire_union_groups) {
        auto &intervals = kv.second;
        if (intervals.empty()) continue;
        sort(intervals.begin(), intervals.end(),
             [] (const WireUnionIntervalCpu &a,
                 const WireUnionIntervalCpu &b) {
                 if (a.lo != b.lo) return a.lo < b.lo;
                 if (a.hi != b.hi) return a.hi < b.hi;
                 if (a.demand_factor != b.demand_factor)
                     return a.demand_factor < b.demand_factor;
                 return a.reroutable < b.reroutable;
             });
        int overlap_hi = intervals.front().hi;
        for (size_t i = 1; i < intervals.size(); ++i) {
            if (intervals[i].lo <= overlap_hi) {
                wire_union_merged_intervals++;
                if (intervals[i].lo < overlap_hi)
                    wire_union_overlap_merges++;
                overlap_hi = max(overlap_hi, intervals[i].hi);
            } else {
                overlap_hi = intervals[i].hi;
            }
        }

        vector<f3dgr::route_interval::DemandInterval> union_input;
        union_input.reserve(intervals.size());
        for (const auto &interval : intervals) {
            if (interval.hi <= interval.lo || interval.demand_factor == 0) {
                authoritative_resource_union_valid = false;
                continue;
            }
            union_input.push_back(
                {interval.lo, interval.hi,
                 (double)interval.demand_factor, interval.reroutable});
        }
        const auto union_result =
            f3dgr::route_interval::canonicalMaxDemandUnion(union_input);
        if (!union_result.valid) {
            authoritative_resource_union_valid = false;
            continue;
        }
        auto emit_interval = [&] (
            int lo,
            int hi,
            double demand_factor,
            double reroutable_demand) {
            if (hi <= lo) return;
            const auto &key = kv.first;
            int x0 = key.orient == 0 ? lo : key.fixed;
            int y0 = key.orient == 0 ? key.fixed : lo;
            int x1 = key.orient == 0 ? hi : key.fixed;
            int y1 = key.orient == 0 ? key.fixed : hi;
            size_t delta_begin = deltas.size();
            add_wire_deltas_cpu(deltas, key.l, x0, y0, x1, y1,
                                demand_factor);
            if (canonical_demand_top_audit) {
                for (size_t i = delta_begin; i < deltas.size(); ++i) {
                    int idx = deltas[i].first;
                    if (idx < 0 || idx >= TOTAL_GRID_SIZE) continue;
                    float v = (float)deltas[i].second;
                    audit_wire_contrib[idx] += v;
                    audit_reroutable_contrib[idx] +=
                        (float)reroutable_demand;
                }
            }
            add_wirelength_for_interval(key.l, key.orient, key.fixed, lo, hi);
            wire_union_emitted_intervals++;
        };
        for (const auto &span : union_result.spans)
            emit_interval(span.lo, span.hi, span.demand,
                          span.reroutable_demand);
    }

    // Materialize each complete output-net transition image only after all
    // route slots and fixed extra routes have been max-unioned.  Different HBT
    // endpoint keys may map to one lower-site capacity and therefore remain
    // separate additive entries; duplicate keys of the same net were already
    // collapsed by CanonicalNetResourceImage.
    for (const auto &net_entry : transition_resource_union_by_net) {
        const auto &image = net_entry.second;
        if (!image.valid()) {
            authoritative_resource_union_valid = false;
            continue;
        }
        for (const auto &entry : image.ordinaryViaDemand()) {
            const auto &key = entry.first;
            const double units = entry.second;
            const int idx = ordinary_via_resource_index_cpu(
                key.lower_layer, key.x, key.y);
            if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
                !std::isfinite(units) || units <= 0.0) {
                authoritative_resource_union_valid = false;
                continue;
            }
            add_delta_cpu(via_deltas, idx, units);
            ordinary_via_resource_units += units;
        }
        for (const auto &entry : image.hbtDemand()) {
            const auto &key = entry.first;
            const double units = entry.second;
            if (key.first.layer < 0 ||
                key.second.layer != key.first.layer + 1 ||
                !isDieCrossingAdjacent(
                    key.first.layer, key.second.layer) ||
                !isLegalOffsetHBTEdge(
                    key.first.layer,
                    key.first.x, key.first.y,
                    key.second.x, key.second.y) ||
                !IDX_in_bounds(
                    key.first.layer, key.first.x, key.first.y) ||
                !std::isfinite(units) || units <= 0.0) {
                authoritative_resource_union_valid = false;
                continue;
            }
            const int idx = IDX(
                key.first.layer, key.first.x, key.first.y);
            if (idx < 0 || idx >= TOTAL_GRID_SIZE) {
                authoritative_resource_union_valid = false;
                continue;
            }
            add_delta_cpu(hbt_deltas, idx, units);
            hbt_resource_units += units;
        }
    }
    via_count = ordinary_via_resource_units + hbt_resource_units;

    if (!authoritative_resource_union_valid) {
        fprintf(stderr,
                "[canonical-demand-rebuild] fail_closed=1 reason=invalid_original_net_resource_union\n");
        fflush(stderr);
        exit(2);
    }

    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    sort(hbt_deltas.begin(), hbt_deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    sort(via_deltas.begin(), via_deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    if (!apply_deltas_cpu(deltas, demand_cpu) ||
        !apply_deltas_cpu(hbt_deltas, hbt_demand_cpu) ||
        !apply_deltas_cpu(via_deltas, via_demand_cpu)) {
        fprintf(stderr,
                "[canonical-demand-rebuild] fail_closed=1 reason=invalid_sorted_resource_after_image\n");
        fflush(stderr);
        exit(2);
    }

    if (canonical_demand_top_audit && !audit_capacity_cpu.empty()) {
        int top_idx = -1;
        double top_ratio = -1.0;
        double top_demand = 0.0;
        double top_cap = 0.0;
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            if (!wirelength_cache.routable[idx]) continue;
            double cap = (double)audit_capacity_cpu[idx];
            if (cap <= 1e-6) continue;
            double dem = max(0.0, (double)demand_cpu[idx]);
            double ratio = dem / cap;
            if (ratio > top_ratio) {
                top_ratio = ratio;
                top_idx = idx;
                top_demand = dem;
                top_cap = cap;
            }
        }
        if (top_idx >= 0) {
            GridCoord gc = IDX_decode(top_idx);
            printf("    [canonical-demand-top] idx=%d l=%d x=%d y=%d ratio=%.6g%% demand=%.6g cap=%.6g reroutable=%.6g wire=%.6g via=%.6g hbt=%.6g\n",
                   top_idx, gc.l, gc.x, gc.y, top_ratio * 100.0,
                   top_demand, top_cap,
                   (double)audit_reroutable_contrib[top_idx],
                   (double)audit_wire_contrib[top_idx],
                   (double)audit_via_contrib[top_idx],
                   (double)audit_hbt_contrib[top_idx]);
            struct TopCanonicalContributorCpu {
                int net_id = -1;
                int original_net_id = -1;
                double demand = 0.0;
                int segments = 0;
            };
            unordered_map<int, TopCanonicalContributorCpu> top_contrib;
            top_contrib.reserve(256);
            for (const auto &edge : graph.edges) {
                if (!edge.active || !edge.demand_bearing ||
                    edge.demand_factor == 0 ||
                    edge.kind != CanonicalRouteGraphEdgeKindCpu::Wire ||
                    edge.net_id < 0)
                    continue;
                GridCoord ca = IDX_decode(edge.p0);
                GridCoord cb = IDX_decode(edge.p1);
                if (ca.l != gc.l || cb.l != gc.l) continue;
                if (ca.x != cb.x && ca.y != cb.y) continue;
                bool touches = false;
                if (ca.x != cb.x && ca.y == gc.y) {
                    int lo = min(ca.x, cb.x), hi = max(ca.x, cb.x);
                    touches = gc.x >= lo && gc.x < hi;
                } else if (ca.y != cb.y && ca.x == gc.x) {
                    int lo = min(ca.y, cb.y), hi = max(ca.y, cb.y);
                    touches = gc.y >= lo && gc.y < hi;
                }
                if (!touches) continue;
                int original_net_id = edge.net_id;
                if (edge.net_id >= 0 && edge.net_id < (int)nets.size())
                    original_net_id = nets[edge.net_id].original_net_id;
                auto &entry = top_contrib[edge.net_id];
                entry.net_id = edge.net_id;
                entry.original_net_id = original_net_id;
                entry.demand += (double)edge.demand_factor;
                entry.segments++;
            }
            vector<TopCanonicalContributorCpu> contributors;
            contributors.reserve(top_contrib.size());
            for (const auto &kv : top_contrib)
                contributors.push_back(kv.second);
            sort(contributors.begin(), contributors.end(),
                 [] (const TopCanonicalContributorCpu &a,
                     const TopCanonicalContributorCpu &b) {
                     if (fabs(a.demand - b.demand) > 1e-9)
                         return a.demand > b.demand;
                     return a.segments > b.segments;
                 });
            int keep = min(10, (int)contributors.size());
            printf("    [canonical-demand-top-contrib] contributors=%zu",
                   contributors.size());
            for (int i = 0; i < keep; ++i) {
                const auto &entry = contributors[i];
                const char *name = "unknown";
                if (entry.original_net_id >= 0 &&
                    entry.original_net_id < (int)db::nets.size())
                    name = db::nets[entry.original_net_id].name.c_str();
                printf(" net%d=(id=%d,orig=%d,d=%.6g,segments=%d,name=%s)",
                       i + 1, entry.net_id, entry.original_net_id,
                       entry.demand, entry.segments, name);
            }
            printf("\n");
            fflush(stdout);
        }
        int audit_gcell_y = max(1, canonical_grid_y());
        int audit_gcell_count = max(1, MAX_X * audit_gcell_y);
        vector<double> audit_gcell_demand(audit_gcell_count, 0.0);
        vector<double> audit_gcell_capacity(audit_gcell_count, 0.0);
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            if (!wirelength_cache.routable[idx]) continue;
            GridCoord gc = IDX_decode(idx);
            if (gc.x < 0 || gc.x >= MAX_X ||
                gc.y < 0 || gc.y >= audit_gcell_y)
                continue;
            int gidx = gc.x * audit_gcell_y + gc.y;
            double cap = idx < (int)audit_capacity_cpu.size()
                ? max(0.0, (double)audit_capacity_cpu[idx]) : 0.0;
            double dem = max(0.0, (double)demand_cpu[idx]);
            audit_gcell_capacity[gidx] += cap;
            audit_gcell_demand[gidx] += dem;
        }
        int top_gidx = -1;
        double top_g_ratio = -1.0;
        for (int gidx = 0; gidx < audit_gcell_count; ++gidx) {
            double cap = audit_gcell_capacity[gidx];
            if (cap <= 1e-6) continue;
            double ratio = audit_gcell_demand[gidx] / cap;
            if (ratio > top_g_ratio) {
                top_g_ratio = ratio;
                top_gidx = gidx;
            }
        }
        if (top_gidx >= 0) {
            int gx = top_gidx / audit_gcell_y;
            int gy = top_gidx % audit_gcell_y;
            printf("    [canonical-demand-top-gcell] gidx=%d x=%d y=%d ratio=%.6g%% demand=%.6g cap=%.6g",
                   top_gidx, gx, gy, top_g_ratio * 100.0,
                   audit_gcell_demand[top_gidx],
                   audit_gcell_capacity[top_gidx]);
            for (int l = 0; l < L; ++l) {
                if (!IDX_in_bounds(l, gx, gy)) continue;
                int idx = IDX(l, gx, gy);
                if (idx < 0 || idx >= TOTAL_GRID_SIZE) continue;
                double cap = idx < (int)audit_capacity_cpu.size()
                    ? max(0.0, (double)audit_capacity_cpu[idx]) : 0.0;
                double dem = max(0.0, (double)demand_cpu[idx]);
                if (cap <= 0.001 && dem <= 1e-9) continue;
                printf(" l%d=(d=%.6g,c=%.6g)", l, dem, cap);
            }
            printf("\n");
            struct TopAggregateGcellContributorCpu {
                int net_id = -1;
                int original_net_id = -1;
                double demand = 0.0;
                int segments = 0;
            };
            unordered_map<int, TopAggregateGcellContributorCpu> gcell_contrib;
            gcell_contrib.reserve(256);
            for (const auto &edge : graph.edges) {
                if (!edge.active || !edge.demand_bearing ||
                    edge.demand_factor == 0 ||
                    edge.kind != CanonicalRouteGraphEdgeKindCpu::Wire ||
                    edge.net_id < 0)
                    continue;
                GridCoord ca = IDX_decode(edge.p0);
                GridCoord cb = IDX_decode(edge.p1);
                if (ca.l != cb.l) continue;
                if (ca.x != cb.x && ca.y != cb.y) continue;
                bool touches = false;
                if (ca.x != cb.x && ca.y == gy) {
                    int lo = min(ca.x, cb.x), hi = max(ca.x, cb.x);
                    touches = gx >= lo && gx < hi;
                } else if (ca.y != cb.y && ca.x == gx) {
                    int lo = min(ca.y, cb.y), hi = max(ca.y, cb.y);
                    touches = gy >= lo && gy < hi;
                }
                if (!touches) continue;
                int original_net_id = edge.net_id;
                if (edge.net_id >= 0 && edge.net_id < (int)nets.size())
                    original_net_id = nets[edge.net_id].original_net_id;
                auto &entry = gcell_contrib[edge.net_id];
                entry.net_id = edge.net_id;
                entry.original_net_id = original_net_id;
                entry.demand += (double)edge.demand_factor;
                entry.segments++;
            }
            vector<TopAggregateGcellContributorCpu> gcell_contributors;
            gcell_contributors.reserve(gcell_contrib.size());
            for (const auto &kv : gcell_contrib)
                gcell_contributors.push_back(kv.second);
            sort(gcell_contributors.begin(), gcell_contributors.end(),
                 [] (const TopAggregateGcellContributorCpu &a,
                     const TopAggregateGcellContributorCpu &b) {
                     if (fabs(a.demand - b.demand) > 1e-9)
                         return a.demand > b.demand;
                     return a.segments > b.segments;
                 });
            int gcell_keep = min(16, (int)gcell_contributors.size());
            printf("    [canonical-demand-top-gcell-contrib] contributors=%zu",
                   gcell_contributors.size());
            for (int i = 0; i < gcell_keep; ++i) {
                const auto &entry = gcell_contributors[i];
                const char *name = "unknown";
                if (entry.original_net_id >= 0 &&
                    entry.original_net_id < (int)db::nets.size())
                    name = db::nets[entry.original_net_id].name.c_str();
                printf(" net%d=(id=%d,orig=%d,d=%.6g,segments=%d,name=%s)",
                       i + 1, entry.net_id, entry.original_net_id,
                       entry.demand, entry.segments, name);
            }
            printf("\n");
            fflush(stdout);
        }
        int top_zero_idx = -1;
        double top_zero_demand = 0.0;
        double zero_total = 0.0;
        int zero_edges = 0;
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            if (!wirelength_cache.routable[idx]) continue;
            double cap = (double)audit_capacity_cpu[idx];
            if (cap > 1e-6) continue;
            double dem = max(0.0, (double)demand_cpu[idx]);
            if (dem <= 1e-9) continue;
            zero_total += dem;
            zero_edges++;
            if (dem > top_zero_demand) {
                top_zero_demand = dem;
                top_zero_idx = idx;
            }
        }
        if (top_zero_idx >= 0) {
            GridCoord gc = IDX_decode(top_zero_idx);
            printf("    [canonical-demand-zero-top] idx=%d l=%d x=%d y=%d demand=%.6g zero_total=%.6g zero_edges=%d reroutable=%.6g wire=%.6g via=%.6g hbt=%.6g\n",
                   top_zero_idx, gc.l, gc.x, gc.y, top_zero_demand,
                   zero_total, zero_edges,
                   (double)audit_reroutable_contrib[top_zero_idx],
                   (double)audit_wire_contrib[top_zero_idx],
                   (double)audit_via_contrib[top_zero_idx],
                   (double)audit_hbt_contrib[top_zero_idx]);
            fflush(stdout);
        }
    }

    hostMemset(pre_demand, 0, sizeof(int) * TOTAL_GRID_SIZE);
    hostMemset(timestamp, 0, sizeof(int) * TOTAL_GRID_SIZE);
    hostCopy(demand, demand_cpu.data(),
               sizeof(float) * (size_t)TOTAL_GRID_SIZE,
               HOST_COPY_HOST_TO_RUNTIME);
    if (three_d_hbt_edge_demand != nullptr) {
        hostCopy(three_d_hbt_edge_demand, hbt_demand_cpu.data(),
                   sizeof(float) * (size_t)TOTAL_GRID_SIZE,
                   HOST_COPY_HOST_TO_RUNTIME);
    }
    if (three_d_via_edge_demand != nullptr) {
        hostCopy(three_d_via_edge_demand, via_demand_cpu.data(),
                   sizeof(float) * (size_t)TOTAL_GRID_SIZE,
                   HOST_COPY_HOST_TO_RUNTIME);
    }
    total_wirelength = wirelength;
    total_via_count = (int)llround(via_count);
    three_d_hbt_used_count = three_d_hbt_fixed_count +
        (int)llround(hbt_resource_units);
    hostSynchronize();
    three_d_physical_demand_authoritative = true;
    if (LOG) {
        printf("    [3d-route-demand] source=canonical_original_net_resource_union+fixed_output_extra_routes authoritative=1 active_edges=%llu reroutable_edges=%llu wire=%llu via=%llu hbt=%llu wire_union_input=%llu wire_union_emitted=%llu wire_union_merged=%llu wire_union_overlap_merges=%llu fixed_extra_route_edges=%llu fixed_extra_route_skipped=%llu skipped_illegal=%llu hbt_illegal=%llu hbt_zero_cap=%llu hbt_route_zero_cap_area_skipped=%llu via_route_zero_cap_area_skipped=%llu ordinary_via_resource_units=%.0f hbt_resource_units=%.0f\n",
               active_demand_edges,
               reroutable_demand_edges, wire_edges, via_edges, hbt_edges,
               wire_union_input_intervals,
               wire_union_emitted_intervals,
               wire_union_merged_intervals,
               wire_union_overlap_merges,
               fixed_extra_route_edges,
               fixed_extra_route_skipped,
               skipped_illegal, hbt_illegal_steps, hbt_zero_cap_steps,
               hbt_route_zero_cap_area_skipped,
               via_route_zero_cap_area_skipped,
               ordinary_via_resource_units,
               hbt_resource_units);
        fflush(stdout);
    }
}

void rebuild_demand_for_current_3d_flow() {
    if (three_d_enabled && three_d_layer_to_die != nullptr) {
        if (three_d_physical_demand_authoritative) {
            hostSynchronize();
            return;
        }
        rebuild_authoritative_demand_from_current_routes();
        return;
    }
    rebuild_all_demand_from_routes();
}


#endif  // F3DGR_RESOURCES_DEMAND_REBUILD_PART

// Physical ledger operations expand at the caller's historical dependency positions.
#if defined(F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_PART)
#ifndef F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_EMITTED
#define F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_EMITTED
namespace graph {

struct CanonicalPhysicalAfterImagePreflightCpu {
    bool difference_valid = false;
    bool wire = false;
    bool ordinary_via = false;
    bool hbt = false;

    bool valid() const noexcept {
        return difference_valid && wire && ordinary_via && hbt;
    }
};

}  // namespace graph

#endif  // F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_EMITTED
#endif  // F3DGR_RESOURCES_PHYSICAL_PREFLIGHT_CONTRACT_PART

#if defined(F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_PART)
#ifndef F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_EMITTED
#define F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_EMITTED
namespace graph {
namespace physical_overflow_trunk_detail {

inline int canonicalHbtResourceIndex(
    const f3dgr::canonical_net::HbtResourceKey& key) {
    const auto canonical = f3dgr::canonical_net::makeHbtResourceKey(
        key.first, key.second);
    if (canonical.first.layer < 0 ||
        canonical.second.layer != canonical.first.layer + 1 ||
        !IDX_in_bounds(canonical.first.layer,
                       canonical.first.x, canonical.first.y) ||
        !IDX_in_bounds(canonical.second.layer,
                       canonical.second.x, canonical.second.y) ||
        !isDieCrossingAdjacent(canonical.first.layer,
                              canonical.second.layer) ||
        !isLegalOffsetHBTEdge(
            canonical.first.layer,
            canonical.first.x, canonical.first.y,
            canonical.second.x, canonical.second.y))
        return -1;
    return IDX(canonical.first.layer,
               canonical.first.x, canonical.first.y);
}

inline std::optional<std::size_t> canonicalUnitHbtCount(
    const CanonicalImage& image) {
    if (!image.valid()) return std::nullopt;
    for (const auto& entry : image.hbtDemand()) {
        if (!std::isfinite(entry.second) ||
            std::fabs(entry.second - 1.0) > 1.0e-9)
            return std::nullopt;
    }
    return image.hbtDemand().size();
}

inline double currentHbtUsedUnits(
    const std::vector<float>& hbt_demand) {
    long double total = 0.0L;
    for (float demand_value : hbt_demand) {
        const double value = static_cast<double>(demand_value);
        if (!std::isfinite(value) || value < 0.0)
            return std::numeric_limits<double>::quiet_NaN();
        total += static_cast<long double>(value);
        if (!std::isfinite(total))
            return std::numeric_limits<double>::quiet_NaN();
    }
    return static_cast<double>(total) + std::max(0, three_d_hbt_fixed_count);
}

// Dry-run the exact canonical after image against the three authoritative
// physical ledgers.  This is the shared preflight used both while constructing
// an HBT whole-tree candidate and immediately before applying its difference;
// route publication must never be the operation that discovers an invalid
// wire/via/HBT release or an HBT capacity/exclusivity conflict.
inline CanonicalPhysicalAfterImagePreflightCpu
preflightCanonicalPhysicalAfterImage(
    const f3dgr::canonical_net::CanonicalNetResourceDifference& difference,
    const std::vector<float>& wire_demand,
    const std::vector<float>& via_demand,
    const std::vector<float>& hbt_demand) {
    CanonicalPhysicalAfterImagePreflightCpu result;
    if (!difference.valid) return result;
    result.difference_valid = true;
    auto after_image = [](double global_before,
                          double net_before,
                          double net_after,
                          double& global_after) {
        if (!std::isfinite(global_before) || global_before < 0.0 ||
            !std::isfinite(net_before) || net_before < 0.0 ||
            !std::isfinite(net_after) || net_after < 0.0)
            return false;
        const double tolerance =
            128.0 * std::numeric_limits<float>::epsilon() *
            std::max(1.0, std::max(global_before, net_before));
        if (global_before + tolerance < net_before) return false;
        global_after = global_before - net_before + net_after;
        if (global_after < 0.0 && global_after >= -tolerance)
            global_after = 0.0;
        return std::isfinite(global_after) && global_after >= 0.0;
    };

    for (const auto& entry : difference.wire_demand_changes) {
        const int index = canonical_wire_resource_index_cpu(entry.first);
        double ignored_after = 0.0;
        if (index < 0 || index >= static_cast<int>(wire_demand.size()) ||
            !after_image(static_cast<double>(wire_demand[index]),
                         entry.second.before, entry.second.after,
                         ignored_after))
            return result;
    }
    result.wire = true;

    for (const auto& entry : difference.ordinary_via_demand_changes) {
        const int index = ordinary_via_resource_index_cpu(
            entry.first.lower_layer, entry.first.x, entry.first.y);
        double ignored_after = 0.0;
        if (index < 0 || index >= static_cast<int>(via_demand.size()) ||
            !after_image(static_cast<double>(via_demand[index]),
                         entry.second.before, entry.second.after,
                         ignored_after))
            return result;
    }
    result.ordinary_via = true;

    for (const auto& entry : difference.hbt_demand_changes) {
        const int index = canonicalHbtResourceIndex(entry.first);
        double global_after = 0.0;
        if (index < 0 || index >= static_cast<int>(hbt_demand.size()) ||
            three_d_hbt_edge_legal == nullptr ||
            three_d_hbt_edge_capacity == nullptr ||
            !std::isfinite(three_d_hbt_edge_capacity[index]) ||
            three_d_hbt_edge_capacity[index] < 0.0f ||
            !after_image(static_cast<double>(hbt_demand[index]),
                         entry.second.before, entry.second.after,
                         global_after))
            return result;
        const double tolerance =
            128.0 * std::numeric_limits<float>::epsilon() *
            std::max(1.0, std::max(global_after,
                static_cast<double>(three_d_hbt_edge_capacity[index])));
        if ((global_after > tolerance &&
             !three_d_hbt_edge_legal[index]) ||
            global_after >
                static_cast<double>(three_d_hbt_edge_capacity[index]) +
                    tolerance)
            return result;
    }
    result.hbt = true;
    return result;
}

}  // namespace physical_overflow_trunk_detail
}  // namespace graph

#endif  // F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_EMITTED
#endif  // F3DGR_RESOURCES_PHYSICAL_AFTER_IMAGE_PART

#if defined(F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_PART)
#ifndef F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_EMITTED
#define F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_EMITTED
namespace graph {
namespace physical_overflow_trunk_detail {

inline bool applyCanonicalDifference(
    const f3dgr::canonical_net::CanonicalNetResourceDifference& difference,
    std::vector<float>& wire_demand,
    std::vector<float>& via_demand,
    std::vector<float>& hbt_demand,
    std::set<int>* active_via_indices = nullptr) {
    if (!preflightCanonicalPhysicalAfterImage(
            difference, wire_demand, via_demand, hbt_demand).valid())
        return false;
    std::vector<std::pair<int, float>> wire_updates;
    std::vector<std::pair<int, float>> via_updates;
    std::vector<std::pair<int, float>> hbt_updates;
    wire_updates.reserve(difference.wire_demand_changes.size());
    via_updates.reserve(difference.ordinary_via_demand_changes.size());
    hbt_updates.reserve(difference.hbt_demand_changes.size());
    for (const auto& entry : difference.wire_demand_changes) {
        const int index = canonical_wire_resource_index_cpu(entry.first);
        if (index < 0 || index >= static_cast<int>(wire_demand.size()))
            return false;
        const double global_before = static_cast<double>(wire_demand[index]);
        if (!std::isfinite(global_before) || global_before < 0.0)
            return false;
        const double tolerance =
            128.0 * std::numeric_limits<float>::epsilon() *
            std::max(1.0,
                     std::max(global_before, entry.second.before));
        if (global_before + tolerance < entry.second.before) return false;
        double global_after = global_before - entry.second.before +
                              entry.second.after;
        if (global_after < 0.0 && global_after >= -tolerance)
            global_after = 0.0;
        if (!std::isfinite(global_after) || global_after < 0.0)
            return false;
        wire_updates.push_back({index, static_cast<float>(global_after)});
    }
    for (const auto& entry : difference.ordinary_via_demand_changes) {
        const int index = ordinary_via_resource_index_cpu(
            entry.first.lower_layer, entry.first.x, entry.first.y);
        if (index < 0 || index >= static_cast<int>(via_demand.size()))
            return false;
        const double global_before = static_cast<double>(via_demand[index]);
        if (!std::isfinite(global_before) || global_before < 0.0)
            return false;
        const double tolerance =
            128.0 * std::numeric_limits<float>::epsilon() *
            std::max(1.0,
                     std::max(global_before, entry.second.before));
        if (global_before + tolerance < entry.second.before) return false;
        double global_after = global_before - entry.second.before +
                              entry.second.after;
        if (global_after < 0.0 && global_after >= -tolerance)
            global_after = 0.0;
        if (!std::isfinite(global_after) || global_after < 0.0)
            return false;
        via_updates.push_back({index, static_cast<float>(global_after)});
    }
    for (const auto& entry : difference.hbt_demand_changes) {
        const int index = canonicalHbtResourceIndex(entry.first);
        if (index < 0 || index >= static_cast<int>(hbt_demand.size()))
            return false;
        const double global_before = static_cast<double>(hbt_demand[index]);
        if (!std::isfinite(global_before) || global_before < 0.0)
            return false;
        const double tolerance =
            128.0 * std::numeric_limits<float>::epsilon() *
            std::max(1.0,
                     std::max(global_before, entry.second.before));
        if (global_before + tolerance < entry.second.before) return false;
        double global_after = global_before - entry.second.before +
                              entry.second.after;
        if (global_after < 0.0 && global_after >= -tolerance)
            global_after = 0.0;
        if (!std::isfinite(global_after) || global_after < 0.0 ||
            three_d_hbt_edge_capacity == nullptr ||
            !std::isfinite(three_d_hbt_edge_capacity[index]) ||
            global_after >
                static_cast<double>(three_d_hbt_edge_capacity[index]) +
                    tolerance)
            return false;
        hbt_updates.push_back({index, static_cast<float>(global_after)});
    }
    std::set<int> proposed_active_vias;
    if (active_via_indices != nullptr) {
        proposed_active_vias = *active_via_indices;
        for (const auto& update : via_updates) {
            if (!f3dgr::physical_overflow_trunk::
                    updateActiveDemandResource(
                        update.first, static_cast<double>(update.second),
                        proposed_active_vias))
                return false;
        }
    }
    for (const auto& update : wire_updates)
        wire_demand[update.first] = update.second;
    for (const auto& update : via_updates)
        via_demand[update.first] = update.second;
    for (const auto& update : hbt_updates)
        hbt_demand[update.first] = update.second;
    if (active_via_indices != nullptr)
        active_via_indices->swap(proposed_active_vias);
    return true;
}

inline bool updateAuthoritativeOverfullFromDifference(
    const f3dgr::canonical_net::CanonicalNetResourceDifference& difference,
    const std::vector<float>& demand_cpu,
    const std::vector<float>& capacity_cpu,
    std::set<CurrentWireKey>& overfull) {
    if (!difference.valid ||
        demand_cpu.size() < static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
        capacity_cpu.size() < static_cast<std::size_t>(TOTAL_GRID_SIZE))
        return false;
    const HostEdgeCostCache& cache = ensure_host_edge_cost_cache_cpu();
    for (const auto& entry : difference.wire_demand_changes) {
        const int index = canonical_wire_resource_index_cpu(entry.first);
        if (index < 0 || index >= TOTAL_GRID_SIZE) return false;
        const double demand_value = static_cast<double>(demand_cpu[index]);
        const double capacity_value = static_cast<double>(capacity_cpu[index]);
        if (!std::isfinite(demand_value) || demand_value < 0.0 ||
            !std::isfinite(capacity_value) || capacity_value < 0.0)
            return false;
        const CurrentWireKey key = toCurrentWireKey(entry.first);
        if (key.die < 0) return false;
        if (!f3dgr::physical_overflow_trunk::updateOverfullResource(
                key, demand_value, capacity_value,
                cache.routable[static_cast<std::size_t>(index)], overfull))
            return false;
    }
    return true;
}

inline bool floatEdgeMatches(float predicted,
                             float actual,
                             double& absolute_difference) {
    if (!std::isfinite(predicted) || !std::isfinite(actual)) return false;
    absolute_difference =
        std::fabs(static_cast<double>(predicted) - actual);
    const double scale = std::max(
        1.0, std::max(std::fabs(static_cast<double>(predicted)),
                      std::fabs(static_cast<double>(actual))));
    const double tolerance =
        256.0 * std::numeric_limits<float>::epsilon() * scale;
    return absolute_difference <= tolerance;
}

inline bool copyPhysicalResourceLedgers(
    std::vector<float>& wire,
    std::vector<float>& via,
    std::vector<float>& hbt) {
    if (TOTAL_GRID_SIZE <= 0 || demand == nullptr) return false;
    wire.assign(static_cast<std::size_t>(TOTAL_GRID_SIZE), 0.0f);
    via.assign(static_cast<std::size_t>(TOTAL_GRID_SIZE), 0.0f);
    hbt.assign(static_cast<std::size_t>(TOTAL_GRID_SIZE), 0.0f);
    hostSynchronize();
    hostCopy(wire.data(), demand,
             sizeof(float) * static_cast<std::size_t>(TOTAL_GRID_SIZE),
             HOST_COPY_RUNTIME_TO_HOST);
    if (three_d_via_edge_demand != nullptr)
        hostCopy(via.data(), three_d_via_edge_demand,
                 sizeof(float) *
                     static_cast<std::size_t>(TOTAL_GRID_SIZE),
                 HOST_COPY_RUNTIME_TO_HOST);
    if (three_d_hbt_edge_demand != nullptr)
        hostCopy(hbt.data(), three_d_hbt_edge_demand,
                 sizeof(float) *
                     static_cast<std::size_t>(TOTAL_GRID_SIZE),
                 HOST_COPY_RUNTIME_TO_HOST);
    return true;
}

inline bool publishPhysicalResourceLedgers(
    const std::vector<float>& wire,
    const std::vector<float>& via,
    const std::vector<float>& hbt) {
    const std::size_t expected =
        static_cast<std::size_t>(std::max(0, TOTAL_GRID_SIZE));
    if (expected == 0 || wire.size() != expected || via.size() != expected ||
        hbt.size() != expected || demand == nullptr ||
        three_d_via_edge_demand == nullptr ||
        three_d_hbt_edge_demand == nullptr)
        return false;
    for (std::size_t index = 0; index < expected; ++index) {
        if (!std::isfinite(wire[index]) || wire[index] < 0.0f ||
            !std::isfinite(via[index]) || via[index] < 0.0f ||
            !std::isfinite(hbt[index]) || hbt[index] < 0.0f)
            return false;
    }
    hostCopy(demand, wire.data(), sizeof(float) * expected,
             HOST_COPY_HOST_TO_RUNTIME);
    hostCopy(three_d_via_edge_demand, via.data(),
             sizeof(float) * expected, HOST_COPY_HOST_TO_RUNTIME);
    hostCopy(three_d_hbt_edge_demand, hbt.data(),
             sizeof(float) * expected, HOST_COPY_HOST_TO_RUNTIME);
    hostSynchronize();
    three_d_physical_demand_authoritative = true;
    return true;
}

inline bool verifyTouchedAuthoritativeResources(
    const std::vector<float>& predicted_wire,
    const std::vector<float>& predicted_via,
    const std::vector<float>& predicted_hbt,
    const std::vector<float>& actual_wire,
    const std::vector<float>& actual_via,
    const std::vector<float>& actual_hbt,
    const std::set<int>& touched_wire,
    const std::set<int>& touched_via,
    const std::set<int>& touched_hbt,
    PhysicalOverflowTrunkRouteStatsCpu& stats) {
    const std::size_t expected =
        static_cast<std::size_t>(std::max(0, TOTAL_GRID_SIZE));
    if (predicted_wire.size() != expected ||
        predicted_via.size() != expected ||
        predicted_hbt.size() != expected || actual_wire.size() != expected ||
        actual_via.size() != expected || actual_hbt.size() != expected)
        return false;
    bool matches = true;
    auto verify = [&](const std::set<int>& touched,
                      const std::vector<float>& predicted,
                      const std::vector<float>& actual) {
        for (int index : touched) {
            if (index < 0 || index >= static_cast<int>(expected))
                return false;
            if (!recordPhysicalOverflowTrunkCount(
                    stats, stats.authoritative_rebuild_checks))
                return false;
            double difference = 0.0;
            if (!floatEdgeMatches(
                    predicted[static_cast<std::size_t>(index)],
                    actual[static_cast<std::size_t>(index)], difference)) {
                if (!recordPhysicalOverflowTrunkCount(
                        stats, stats.authoritative_rebuild_mismatches))
                    return false;
                matches = false;
            }
        }
        return true;
    };
    return verify(touched_wire, predicted_wire, actual_wire) &&
        verify(touched_via, predicted_via, actual_via) &&
        verify(touched_hbt, predicted_hbt, actual_hbt) && matches;
}

inline std::optional<
    f3dgr::negotiated_routing::AuthoritativeCheckpointMetric>
evaluateAuthoritativeCheckpointMetric(
    const std::vector<float>& wire,
    const std::vector<float>& capacity_cpu,
    const std::vector<unsigned char>& routable_wire,
    std::uint64_t revision,
    const std::vector<float>* via = nullptr,
    const std::vector<double>* fixed_pin_access_pressure = nullptr) {
    const std::size_t expected = capacity_cpu.size();
    if (expected == 0 || wire.size() != expected ||
        routable_wire.size() != expected)
        return std::nullopt;
    long double total_overflow = 0.0L;
    long double zero_capacity_overflow = 0.0L;
    long double convex = 0.0L;
    for (std::size_t index = 0; index < expected; ++index) {
        const double demand_value = static_cast<double>(wire[index]);
        const double capacity_value =
            static_cast<double>(capacity_cpu[index]);
        if (!std::isfinite(demand_value) || demand_value < 0.0 ||
            !std::isfinite(capacity_value) || capacity_value < 0.0)
            return std::nullopt;
        if (routable_wire[index] == 0) continue;
        f3dgr::RoutingOfficialOverflowTerms terms;
        if (!f3dgr::computeRoutingOfficialOverflowTerms(
                demand_value, capacity_value, terms))
            return std::nullopt;
        total_overflow += terms.total();
        zero_capacity_overflow += terms.zero_capacity_excess;
        if (capacity_value > 0.001) {
            convex +=
                static_cast<long double>(demand_value) * demand_value /
                capacity_value;
        }
        if (!std::isfinite(total_overflow) ||
            !std::isfinite(zero_capacity_overflow) ||
            !std::isfinite(convex))
            return std::nullopt;
    }
    f3dgr::negotiated_routing::AuthoritativeCheckpointMetric result;
    result.total_overflow = static_cast<double>(total_overflow);
    result.zero_capacity_overflow =
        static_cast<double>(zero_capacity_overflow);
    result.ace = static_cast<double>(convex);
    result.revision = revision;
    if (via != nullptr && fixed_pin_access_pressure != nullptr) {
        const PhysicalAccessSnapshotCpu access =
            evaluate_physical_access_snapshot_cpu(
                wire, capacity_cpu, *via, *fixed_pin_access_pressure);
        if (!access.valid) return std::nullopt;
        result.physical_access_available = true;
        result.physical_access_worst_utilization =
            access.aggregate.worst_utilization;
        result.physical_access_overfull_cells =
            static_cast<double>(access.aggregate.overfull_cells);
        result.physical_access_total_excess =
            access.aggregate.total_excess;
        result.physical_access_convex_energy =
            access.aggregate.convex_energy;
        result.physical_access_buckets.reserve(
            access.by_die_layer.size());
        for (const auto& entry : access.by_die_layer)
            result.physical_access_buckets.push_back(entry.second);
    }
    if (!f3dgr::negotiated_routing::validCheckpointMetric(result))
        return std::nullopt;
    return result;
}

}  // namespace physical_overflow_trunk_detail
}  // namespace graph

#endif  // F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_EMITTED
#endif  // F3DGR_RESOURCES_PHYSICAL_LEDGER_PUBLICATION_PART

#if defined(F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_PART)
#ifndef F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_EMITTED
#define F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_EMITTED
namespace graph {
namespace physical_overflow_trunk_detail {

inline bool evaluateChangedNetWirelengthCheckpoints(
    const ResidualEpochMetricCheckpointCpu& checkpoint,
    const RouteTransactionBackupCpu& backup,
    double& before_wirelength,
    double& after_wirelength) {
    before_wirelength = 0.0;
    after_wirelength = 0.0;
    const std::size_t count = backup.net_ids.size();
    if (count == 0 || backup.offsets.size() != count ||
        backup.sizes.size() != count ||
        checkpoint.entry_wirelength_by_net.size() != count)
        return false;

    std::set<int> observed;
    long double before = 0.0L;
    long double after = 0.0L;
    for (std::size_t ordinal = 0; ordinal < count; ++ordinal) {
        const int net_id = backup.net_ids[ordinal];
        if (net_id < 0 || net_id >= NET_NUM ||
            !observed.insert(net_id).second ||
            net_id >= static_cast<int>(backup.backed_net.size()) ||
            backup.backed_net[net_id] == 0)
            return false;
        const std::size_t offset = backup.offsets[ordinal];
        const std::size_t size = backup.sizes[ordinal];
        if (offset > backup.route_data.size() ||
            size > backup.route_data.size() - offset ||
            offset > backup.route_demand_data.size() ||
            size > backup.route_demand_data.size() - offset)
            return false;
        const auto entry =
            checkpoint.entry_wirelength_by_net.find(net_id);
        if (entry == checkpoint.entry_wirelength_by_net.end() ||
            !std::isfinite(entry->second) || entry->second < 0.0)
            return false;

        NetRouteImageCpu final_route;
        if (!collectNetRouteImage(net_id, final_route)) return false;
        const double final_wirelength =
            canonical_net_wirelength_dbu_cpu(final_route.canonical);
        if (!std::isfinite(final_wirelength) || final_wirelength < 0.0)
            return false;
        before += static_cast<long double>(entry->second);
        after += static_cast<long double>(final_wirelength);
        if (!std::isfinite(before) || !std::isfinite(after)) return false;
    }
    before_wirelength = static_cast<double>(before);
    after_wirelength = static_cast<double>(after);
    return std::isfinite(before_wirelength) && before_wirelength >= 0.0 &&
        std::isfinite(after_wirelength) && after_wirelength >= 0.0;
}

// Rebuild the complete CUGR-style ordinary-via landing-shadow energy from an
// authoritative via ledger.  Candidate marginals use the same quadratic
// energy, so direct entry/final replay includes all shared-edge cross terms:
// sum_t (S_t^2-S_{t-1}^2)/C = (S_final^2-S_entry^2)/C.
inline bool evaluateAuthoritativeViaLandingShadowEnergy(
    const std::vector<float>& via_demand,
    const std::vector<float>& capacity_cpu,
    double& energy) {
    energy = 0.0;
    const std::size_t expected =
        static_cast<std::size_t>(std::max(0, TOTAL_GRID_SIZE));
    if (expected == 0 || via_demand.size() != expected ||
        capacity_cpu.size() != expected)
        return false;

    const HostEdgeCostCache& cache = ensure_host_edge_cost_cache_cpu();
    std::vector<long double> shadow_demand(expected, 0.0L);
    for (std::size_t index = 0; index < expected; ++index) {
        const double via = static_cast<double>(via_demand[index]);
        const double cap = static_cast<double>(capacity_cpu[index]);
        if (!std::isfinite(via) || via < 0.0 ||
            !std::isfinite(cap) || cap < 0.0)
            return false;
    }
    auto transition_demand = [&](int lower_layer, int x, int y) {
        const int index = ordinary_via_resource_index_cpu(
            lower_layer, x, y);
        if (index < 0) return 0.0;
        const double value = static_cast<double>(via_demand[index]);
        return value;
    };
    for (int layer = 0; layer < L; ++layer) {
        for (int x = 0; x < layer_X[layer]; ++x) {
            for (int y = 0; y < layer_Y[layer]; ++y) {
                const double below = transition_demand(layer - 1, x, y);
                const double above = transition_demand(layer, x, y);
                if (!std::isfinite(below) || below < 0.0 ||
                    !std::isfinite(above) || above < 0.0)
                    return false;
                const double through = std::min(below, above);
                const double endpoint = below + above - 2.0 * through;
                if (endpoint <= 1.0e-12 && through <= 1.0e-12) continue;

                bool shadow_valid = true;
                auto accumulate = [&](int edge, double increment) {
                    if (edge < 0 || edge >= static_cast<int>(expected) ||
                        !std::isfinite(increment) || increment < 0.0) {
                        shadow_valid = false;
                        return;
                    }
                    const double edge_capacity =
                        static_cast<double>(capacity_cpu[edge]);
                    if (increment <= 1.0e-12 ||
                        cache.routable[static_cast<std::size_t>(edge)] == 0 ||
                        !(edge_capacity > 0.001))
                        return;
                    shadow_demand[static_cast<std::size_t>(edge)] +=
                        static_cast<long double>(increment);
                    if (!std::isfinite(
                            shadow_demand[static_cast<std::size_t>(edge)]))
                        shadow_valid = false;
                };

                // The dense via ledger has no net identity.  Pair the maximum
                // possible through-demand at a site; unmatched demand is a
                // stack endpoint.  This is exact for a single stack and a
                // deterministic aggregate proxy when several nets overlap.
                if (endpoint > 1.0e-12)
                    (void)visit_ordinary_via_landing_shadow_edges_cpu(
                        layer, x, y, endpoint, accumulate);
                if (through > 1.0e-12)
                    (void)visit_ordinary_via_fixed_track_shadow_edges_cpu(
                        layer, x, y,
                        f3dgr::kOrdinaryViaStackInteriorTrackFraction * through,
                        accumulate);
                if (!shadow_valid) return false;
            }
        }
    }

    long double total = 0.0L;
    for (std::size_t index = 0; index < expected; ++index) {
        const long double shadow = shadow_demand[index];
        if (!std::isfinite(shadow) || shadow < 0.0L) return false;
        if (shadow <= 1.0e-12L) continue;
        const double cap = static_cast<double>(capacity_cpu[index]);
        if (cache.routable[index] == 0 || !(cap > 0.0)) return false;
        total += shadow * shadow / static_cast<long double>(cap);
        if (!std::isfinite(total)) return false;
    }
    energy = static_cast<double>(total);
    return std::isfinite(energy) && energy >= 0.0;
}

inline bool verifyEveryAuthoritativeEdge(
    const std::vector<float>& predicted_wire,
    const std::vector<float>& predicted_via,
    const std::vector<float>& predicted_hbt,
    const std::vector<float>& actual_wire,
    const std::vector<float>& actual_via,
    const std::vector<float>& actual_hbt,
    PhysicalOverflowTrunkRouteStatsCpu& stats,
    bool rollback_verification = false) {
    const std::size_t expected =
        static_cast<std::size_t>(std::max(0, TOTAL_GRID_SIZE));
    if (predicted_wire.size() != expected || predicted_via.size() != expected ||
        predicted_hbt.size() != expected || actual_wire.size() != expected ||
        actual_via.size() != expected || actual_hbt.size() != expected)
        return false;
    if (expected > std::numeric_limits<std::size_t>::max() / 3)
        return false;
    const std::size_t checked_resources = expected * 3;
    if (!recordPhysicalOverflowTrunkSize(
            stats, stats.authoritative_rebuild_checks,
            checked_resources) ||
        (rollback_verification &&
         !recordPhysicalOverflowTrunkSize(
             stats, stats.rollback_rebuild_checks,
             checked_resources)))
        return false;
    bool matches = true;
    auto verify_pair = [&](float predicted, float actual) {
        double difference = 0.0;
        if (floatEdgeMatches(predicted, actual, difference)) return true;
        if (!recordPhysicalOverflowTrunkCount(
                stats, stats.authoritative_rebuild_mismatches))
            return false;
        if (rollback_verification &&
            !recordPhysicalOverflowTrunkCount(
                stats, stats.rollback_rebuild_mismatches))
            return false;
        matches = false;
        return true;
    };
    for (std::size_t index = 0; index < expected; ++index) {
        if (!verify_pair(predicted_wire[index], actual_wire[index]) ||
            !verify_pair(predicted_via[index], actual_via[index]) ||
            !verify_pair(predicted_hbt[index], actual_hbt[index]))
            return false;
    }
    return matches;
}

}  // namespace physical_overflow_trunk_detail
}  // namespace graph

#endif  // F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_EMITTED
#endif  // F3DGR_RESOURCES_PHYSICAL_LEDGER_REPLAY_PART

#if defined(F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_PART)
#ifndef F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_EMITTED
#define F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_EMITTED
static inline double evaluator_style_delta_cpu(
    vector<pair<int, double>> &deltas,
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu) {
    if (deltas.empty()) return 0.0;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    double delta_cost = 0.0;
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (fabs(delta) < 1e-12) continue;
        double before = max(0.0, (double)demand_cpu[idx]);
        double after = max(0.0, before + delta);
        delta_cost += host_weighted_overflow_cost(idx, after, capacity_cpu)
                    - host_weighted_overflow_cost(idx, before, capacity_cpu);
    }
    return delta_cost;
}

static inline double common_physical_resource_delta_um_cpu(
    const vector<pair<int, double>>& wire,
    const vector<pair<int, double>>& lower_shadow,
    const vector<pair<int, double>>& upper_shadow,
    const vector<float>& demand_cpu,
    const vector<float>& capacity_cpu) {
    const auto& shadow = f3dgr::routing_objective::viaTrackDemand();
    return f3dgr::routing_objective::physicalResourceDeltaUm(
        wire, lower_shadow, upper_shadow,
        [&](int idx) {
            if (idx < 0 || idx >= static_cast<int>(demand_cpu.size()))
                return std::numeric_limits<double>::quiet_NaN();
            return std::max(0.0, double(demand_cpu[idx])) +
                (idx < static_cast<int>(shadow.size()) ? shadow[idx] : 0.0);
        },
        [&](int idx) {
            return idx >= 0 && idx < static_cast<int>(capacity_cpu.size())
                ? std::max(0.0, double(capacity_cpu[idx]))
                : std::numeric_limits<double>::quiet_NaN();
        });
}

static inline void official_edge_terms_cpu(
    int idx,
    double dem,
    const vector<float> &capacity_cpu,
    double &linear_excess,
    double &zero_capacity_excess,
    double &overfull_demand,
    double &overfull_capacity) {
    linear_excess = 0.0;
    zero_capacity_excess = 0.0;
    overfull_demand = 0.0;
    overfull_capacity = 0.0;
    if (idx < 0 || idx >= TOTAL_GRID_SIZE) return;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    if (!cache.routable[idx]) return;
    double cap = (double)capacity_cpu[idx];
    f3dgr::RoutingOfficialOverflowTerms terms;
    if (!f3dgr::computeRoutingOfficialOverflowTerms(dem, cap, terms))
        return;
    double ov = terms.total();
    if (ov <= 0.0) return;
    linear_excess = terms.positive_capacity_excess;
    zero_capacity_excess = terms.zero_capacity_excess;
    if (linear_excess > 0.0) {
        overfull_demand = dem;
        overfull_capacity = cap;
    }
}

static inline double internal_edge_overflow_percent_cpu(double demand_sum, double capacity_sum) {
    return capacity_sum > 0.001 ? 100.0 * demand_sum / capacity_sum : 0.0;
}

static inline double internal_edge_total_overflow_cpu(const InternalEdgeOverflowSnapshot &s) {
    return s.linear_excess + s.zero_capacity_excess;
}

static inline double internal_edge_total_overflow_capacity_percent_cpu(
    double total_overflow,
    double total_capacity) {
    return total_capacity > 0.001 ? 100.0 * total_overflow / total_capacity : 0.0;
}

static inline double internal_edge_total_overflow_capacity_percent_cpu(
    const InternalEdgeOverflowSnapshot &s) {
    return internal_edge_total_overflow_capacity_percent_cpu(
        internal_edge_total_overflow_cpu(s), s.total_capacity);
}

static inline double internal_edge_total_overflow_delta_cpu(const InternalEdgeOverflowDelta &d) {
    return d.linear_delta + d.zero_capacity_delta;
}

static inline double internal_edge_overflow_percent_delta_cpu(
    const InternalEdgeOverflowDelta &d,
    const InternalEdgeOverflowSnapshot &s) {
    double before = internal_edge_overflow_percent_cpu(s.overfull_demand, s.overfull_capacity);
    double after_demand = max(0.0, s.overfull_demand + d.overfull_demand_delta);
    double after_capacity = max(0.0, s.overfull_capacity + d.overfull_capacity_delta);
    double after = internal_edge_overflow_percent_cpu(after_demand, after_capacity);
    return after - before;
}

static inline double internal_edge_overflow_percent_cpu(const InternalEdgeOverflowSnapshot &s) {
    return internal_edge_overflow_percent_cpu(s.overfull_demand, s.overfull_capacity);
}

static inline InternalEdgeOverflowSnapshot compute_internal_edge_overflow_snapshot_cpu(
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu) {
    InternalEdgeOverflowSnapshot s;
    int n = min((int)demand_cpu.size(), (int)capacity_cpu.size());
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    for (int idx = 0; idx < n; ++idx) {
        if (!cache.routable[idx]) continue;
        double cap = (double)capacity_cpu[idx];
        double dem = (double)demand_cpu[idx];
        if (cap > 0.001) s.total_capacity += cap;
        double lin, zero, od, oc;
        official_edge_terms_cpu(idx, dem, capacity_cpu, lin, zero, od, oc);
        s.linear_excess += lin;
        s.zero_capacity_excess += zero;
        s.overfull_demand += od;
        s.overfull_capacity += oc;
    }
    return s;
}

static inline InternalEdgeMetricImprovement internal_edge_improvement_cpu(
    const InternalEdgeOverflowSnapshot &start,
    const InternalEdgeOverflowSnapshot &finish) {
    InternalEdgeMetricImprovement m;
    m.overfull_demand_capacity_percent =
        internal_edge_overflow_percent_cpu(start) - internal_edge_overflow_percent_cpu(finish);
    m.total_overflow_capacity_percent =
        internal_edge_total_overflow_capacity_percent_cpu(start) -
        internal_edge_total_overflow_capacity_percent_cpu(finish);
    m.linear_excess = start.linear_excess - finish.linear_excess;
    m.zero_capacity_overflow = start.zero_capacity_excess - finish.zero_capacity_excess;
    m.total_overflow = internal_edge_total_overflow_cpu(start) - internal_edge_total_overflow_cpu(finish);
    return m;
}

static inline void apply_internal_edge_delta_to_snapshot_cpu(
    const InternalEdgeOverflowDelta &d,
    InternalEdgeOverflowSnapshot &s) {
    s.linear_excess = max(0.0, s.linear_excess + d.linear_delta);
    s.zero_capacity_excess = max(0.0, s.zero_capacity_excess + d.zero_capacity_delta);
    s.overfull_demand = max(0.0, s.overfull_demand + d.overfull_demand_delta);
    s.overfull_capacity = max(0.0, s.overfull_capacity + d.overfull_capacity_delta);
}

static inline InternalEdgeOverflowDelta internal_edge_overflow_delta_cpu(
    vector<pair<int, double>> &deltas,
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu) {
    InternalEdgeOverflowDelta out;
    if (deltas.empty()) return out;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || fabs(delta) < 1e-12) continue;
        if (!cache.routable[idx]) continue;
        double before = max(0.0, (double)demand_cpu[idx]);
        double after = max(0.0, before + delta);
        double lin_b, zero_b, od_b, oc_b;
        double lin_a, zero_a, od_a, oc_a;
        official_edge_terms_cpu(idx, before, capacity_cpu, lin_b, zero_b, od_b, oc_b);
        official_edge_terms_cpu(idx, after, capacity_cpu, lin_a, zero_a, od_a, oc_a);
        out.linear_delta += lin_a - lin_b;
        out.zero_capacity_delta += zero_a - zero_b;
        out.overfull_demand_delta += od_a - od_b;
        out.overfull_capacity_delta += oc_a - oc_b;
        out.touched_edges++;
    }
    return out;
}

// Replay a sparse signed wire-demand patch with exactly the same official
// overflow hinge used by internal_edge_overflow_delta_cpu(), then partition
// that delta by the authoritative layer-to-die map.  This is diagnostic
// accounting, not a die-balancing objective: a move is still judged by the
// global sum, while the partition explains where that sum changed.
static inline f3dgr::RoutingPerDieOverflowDelta
internal_edge_per_die_overflow_delta_cpu(
    const vector<pair<int, double>> &deltas,
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu) {
    if (demand_cpu.size() != capacity_cpu.size() ||
        demand_cpu.size() != static_cast<size_t>(TOTAL_GRID_SIZE))
        return {};

    int die_count = 1;
    if (three_d_enabled) {
        if (three_d_layer_to_die == nullptr || L <= 0) return {};
        int max_die = -1;
        for (int l = 0; l < L; ++l) {
            const int die = three_d_layer_to_die[l];
            if (die < 0) return {};
            max_die = max(max_die, die);
        }
        die_count = max_die + 1;
        if (die_count <= 0) return {};
    }

    vector<pair<int, double>> normalized = deltas;
    sort(normalized.begin(), normalized.end(),
         [] (const auto &lhs, const auto &rhs) {
             return lhs.first < rhs.first;
         });
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    vector<f3dgr::RoutingOfficialEdgeState> before_edges;
    vector<double> signed_demand_deltas;
    before_edges.reserve(normalized.size());
    signed_demand_deltas.reserve(normalized.size());
    for (size_t read = 0; read < normalized.size();) {
        const int idx = normalized[read].first;
        double delta = 0.0;
        while (read < normalized.size() &&
               normalized[read].first == idx) {
            if (!std::isfinite(normalized[read].second)) return {};
            delta += normalized[read].second;
            ++read;
        }
        if (!std::isfinite(delta)) return {};
        if (fabs(delta) <= 1e-12) continue;
        if (idx < 0 || idx >= TOTAL_GRID_SIZE) return {};
        if (!cache.routable[idx]) continue;
        const GridCoord gc = IDX_decode(idx);
        const int die = three_d_enabled ? stage3_layer_die_cpu(gc.l) : 0;
        if (gc.l < 0 || gc.l >= L || die < 0 || die >= die_count)
            return {};
        before_edges.push_back({
            true,
            die,
            static_cast<double>(demand_cpu[idx]),
            static_cast<double>(capacity_cpu[idx])});
        signed_demand_deltas.push_back(delta);
    }

    f3dgr::RoutingPerDieOverflowDelta result =
        f3dgr::computeRoutingPerDieOverflowDelta(
            before_edges, signed_demand_deltas, die_count,
            0.001, 1.0e-6);
    if (!result.valid || !result.closes()) return {};

    // Keep the new partition mechanically tied to the pre-existing global
    // authority.  A mismatch means either the die map or the edge replay
    // semantics drifted, so callers must fail closed instead of logging a
    // plausible-looking but incomparable breakdown.
    vector<pair<int, double>> global_replay = deltas;
    const InternalEdgeOverflowDelta global_delta =
        internal_edge_overflow_delta_cpu(
            global_replay, demand_cpu, capacity_cpu);
    const double global_total =
        internal_edge_total_overflow_delta_cpu(global_delta);
    const double scale = max(
        1.0, max(fabs(global_total), fabs(result.global.total())));
    if (!std::isfinite(global_total) ||
        fabs(global_total - result.global.total()) > 1e-9 * scale)
        return {};
    return result;
}

static inline bool deltas_after_image_feasible_cpu(
    const vector<pair<int, double>> &deltas,
    const vector<float> &demand_cpu,
    double tolerance = f3dgr::kRoutingFloatDemandTolerance) {
    tolerance = max(0.0, tolerance);
    for (size_t i = 0; i < deltas.size();) {
        const int idx = deltas[i].first;
        if (idx < 0 || idx >= (int)demand_cpu.size() ||
            !std::isfinite(demand_cpu[idx]) || demand_cpu[idx] < 0.0f ||
            (i > 0 && deltas[i - 1].first > idx))
            return false;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            if (!std::isfinite(deltas[i].second)) return false;
            delta += deltas[i].second;
            if (!std::isfinite(delta)) return false;
            ++i;
        }
        const double next = (double)demand_cpu[idx] + delta;
        if (!std::isfinite(next) || next < -tolerance) return false;
    }
    return true;
}

// Apply a sorted signed after-image only after validating the complete vector.
// The two-pass contract prevents an invalid late entry from leaving a partial
// demand mutation, and closes the former out-of-bounds access on malformed
// candidate deltas.
static inline bool apply_deltas_cpu(
    const vector<pair<int, double>> &deltas,
    vector<float> &demand_cpu,
    double tolerance = f3dgr::kRoutingFloatDemandTolerance) {
    if (!deltas_after_image_feasible_cpu(deltas, demand_cpu, tolerance))
        return false;
    for (size_t i = 0; i < deltas.size();) {
        const int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        const double next = (double)demand_cpu[idx] + delta;
        demand_cpu[idx] = (float)max(0.0, next);
    }
    return true;
}

#endif  // F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_EMITTED
#endif  // F3DGR_RESOURCES_INTERNAL_EDGE_METRICS_PART

#ifdef F3DGR_RESOURCES_EXTERNAL_INCLUDE
#undef F3DGR_RESOURCES_EXTERNAL_INCLUDE
#endif

#if defined(F3DGR_RESOURCES_RSMT_SNAPSHOT_PREPARATION_PART)
// RSMT capacity and demand snapshot preparation.
struct net; // The value definition follows this snapshot-preparation boundary.
struct RsmtInitialSeedReference {
    int original_net_id = -1, input_die = -1, driver_pin = -1;
    vector<int> pins;
    RsmtOverlayDeltaBuffer removal;
};
// Written once while seeding, read-only throughout the initial-tree stage.
// Pointer lookup is additionally bound to the complete route-input identity.
static unordered_map<const net*, RsmtInitialSeedReference> rsmt_initial_seed_references;
static thread_local RsmtOverlayDeltaBuffer* rsmt_seed_reference_capture = nullptr;
static inline void clear_congestion_aware_rsmt_snapshot_host() {
    rsmt_initial_seed_references.clear();
    congestion_aware_rsmt_capacity_snapshot.clear();
    congestion_aware_rsmt_demand_snapshot.clear();
    congestion_aware_rsmt_h_capacity_snapshot.clear();
    congestion_aware_rsmt_v_capacity_snapshot.clear();
    congestion_aware_rsmt_h_demand_snapshot.clear();
    congestion_aware_rsmt_v_demand_snapshot.clear();
    congestion_aware_rsmt_layer_h_demand_snapshot.clear();
    congestion_aware_rsmt_layer_v_demand_snapshot.clear();
    congestion_aware_rsmt_incremental_demand_overlay.clear();
    congestion_aware_rsmt_incremental_h_demand_overlay.clear();
    congestion_aware_rsmt_incremental_v_demand_overlay.clear();
    congestion_aware_rsmt_incremental_layer_h_demand_overlay.clear();
    congestion_aware_rsmt_incremental_layer_v_demand_overlay.clear();
    congestion_aware_rsmt_h_overflow_prefix.clear();
    congestion_aware_rsmt_v_overflow_prefix.clear();
    congestion_aware_rsmt_h_target_pressure_prefix.clear();
    congestion_aware_rsmt_v_target_pressure_prefix.clear();
    congestion_aware_rsmt_h_demand_prefix.clear();
    congestion_aware_rsmt_v_demand_prefix.clear();
    congestion_aware_rsmt_h_capacity_prefix.clear();
    congestion_aware_rsmt_v_capacity_prefix.clear();
    congestion_aware_rsmt_resource_prefix_ready = false;
    congestion_aware_rsmt_overflow_prefix_ready = false;
    congestion_aware_rsmt_target_pressure_prefix_ready = false;
    congestion_aware_rsmt_snapshot_die_count = 0;
    congestion_aware_rsmt_snapshot_gcell_y = 0;
    congestion_aware_rsmt_seeded_paths = 0;
}

static inline int congestion_aware_rsmt_snapshot_index_host(int die, int x, int y) {
    if (die < 0 || die >= congestion_aware_rsmt_snapshot_die_count ||
        x < 0 || x >= MAX_X ||
        y < 0 || y >= congestion_aware_rsmt_snapshot_gcell_y)
        return -1;
    return die * MAX_X * congestion_aware_rsmt_snapshot_gcell_y +
           x * congestion_aware_rsmt_snapshot_gcell_y + y;
}

static inline int congestion_aware_rsmt_layer_snapshot_index_host(int layer, int x, int y) {
    if (layer < 0 || layer >= L ||
        x < 0 || x >= MAX_X ||
        y < 0 || y >= congestion_aware_rsmt_snapshot_gcell_y)
        return -1;
    return layer * MAX_X * congestion_aware_rsmt_snapshot_gcell_y +
           x * congestion_aware_rsmt_snapshot_gcell_y + y;
}

static void complete_congestion_aware_rsmt_directional_demand_host() {
    size_t want = congestion_aware_rsmt_demand_snapshot.size();
    if (want == 0) return;
    if (congestion_aware_rsmt_h_demand_snapshot.size() < want)
        congestion_aware_rsmt_h_demand_snapshot.resize(want, 0.0);
    if (congestion_aware_rsmt_v_demand_snapshot.size() < want)
        congestion_aware_rsmt_v_demand_snapshot.resize(want, 0.0);
    for (size_t idx = 0; idx < want; ++idx) {
        double total_use = max(0.0, congestion_aware_rsmt_demand_snapshot[idx]);
        double h_use = max(0.0, congestion_aware_rsmt_h_demand_snapshot[idx]);
        double v_use = max(0.0, congestion_aware_rsmt_v_demand_snapshot[idx]);
        if (total_use <= h_use + v_use + 1e-9) continue;
        double h_cap = idx < congestion_aware_rsmt_h_capacity_snapshot.size()
                     ? max(0.0, congestion_aware_rsmt_h_capacity_snapshot[idx]) : 0.0;
        double v_cap = idx < congestion_aware_rsmt_v_capacity_snapshot.size()
                     ? max(0.0, congestion_aware_rsmt_v_capacity_snapshot[idx]) : 0.0;
        double missing = total_use - h_use - v_use;
        if (h_cap + v_cap > 0.001) {
            congestion_aware_rsmt_h_demand_snapshot[idx] +=
                missing * h_cap / (h_cap + v_cap);
            congestion_aware_rsmt_v_demand_snapshot[idx] +=
                missing * v_cap / (h_cap + v_cap);
        } else {
            congestion_aware_rsmt_h_demand_snapshot[idx] += 0.5 * missing;
            congestion_aware_rsmt_v_demand_snapshot[idx] += 0.5 * missing;
        }
    }
}

static void build_congestion_aware_rsmt_resource_prefix_host() {
    size_t want = congestion_aware_rsmt_capacity_snapshot.size();
    complete_congestion_aware_rsmt_directional_demand_host();
    congestion_aware_rsmt_h_demand_prefix.assign(want, 0.0);
    congestion_aware_rsmt_v_demand_prefix.assign(want, 0.0);
    congestion_aware_rsmt_h_capacity_prefix.assign(want, 0.0);
    congestion_aware_rsmt_v_capacity_prefix.assign(want, 0.0);
    congestion_aware_rsmt_resource_prefix_ready = false;
    if (want == 0 ||
        congestion_aware_rsmt_snapshot_die_count <= 0 ||
        congestion_aware_rsmt_snapshot_gcell_y <= 0)
        return;

    const int y_limit = congestion_aware_rsmt_snapshot_gcell_y;
    auto source_value = [] (const vector<double> &src, int idx) {
        return (idx >= 0 && idx < (int)src.size()) ? max(0.0, src[idx]) : 0.0;
    };
    auto fill_prefix = [&] (const vector<double> &src, vector<double> &prefix) {
        for (int die = 0; die < congestion_aware_rsmt_snapshot_die_count; ++die) {
            for (int x = 0; x < MAX_X; ++x) {
                for (int y = 0; y < y_limit; ++y) {
                    int idx = congestion_aware_rsmt_snapshot_index_host(die, x, y);
                    if (idx < 0 || idx >= (int)want) continue;
                    double sum = source_value(src, idx);
                    int left = congestion_aware_rsmt_snapshot_index_host(die, x - 1, y);
                    int down = congestion_aware_rsmt_snapshot_index_host(die, x, y - 1);
                    int diag = congestion_aware_rsmt_snapshot_index_host(die, x - 1, y - 1);
                    if (left >= 0 && left < (int)prefix.size()) sum += prefix[left];
                    if (down >= 0 && down < (int)prefix.size()) sum += prefix[down];
                    if (diag >= 0 && diag < (int)prefix.size()) sum -= prefix[diag];
                    prefix[idx] = sum;
                }
            }
        }
    };
    fill_prefix(congestion_aware_rsmt_h_demand_snapshot,
                congestion_aware_rsmt_h_demand_prefix);
    fill_prefix(congestion_aware_rsmt_v_demand_snapshot,
                congestion_aware_rsmt_v_demand_prefix);
    fill_prefix(congestion_aware_rsmt_h_capacity_snapshot,
                congestion_aware_rsmt_h_capacity_prefix);
    fill_prefix(congestion_aware_rsmt_v_capacity_snapshot,
                congestion_aware_rsmt_v_capacity_prefix);
    congestion_aware_rsmt_resource_prefix_ready = true;
}

static inline void prepare_congestion_aware_rsmt_snapshot_host() {
    if (!ENABLE_CONGESTION_AWARE_RSMT || !three_d_enabled ||
        three_d_layer_to_die == nullptr || L <= 0 ||
        MAX_X <= 0 || MAX_Y <= 0) {
        clear_congestion_aware_rsmt_snapshot_host();
        return;
    }
    std::lock_guard<std::mutex> lock(mtx);
    ensure_three_d_abstract_maps_host();
    congestion_aware_rsmt_capacity_snapshot = three_d_abstract_die_capacity;
    congestion_aware_rsmt_demand_snapshot = three_d_abstract_die_demand;
    congestion_aware_rsmt_snapshot_die_count = three_d_abstract_die_count;
    congestion_aware_rsmt_snapshot_gcell_y = three_d_abstract_gcell_y;
    size_t want = congestion_aware_rsmt_capacity_snapshot.size();
    congestion_aware_rsmt_h_capacity_snapshot.assign(want, 0.0);
    congestion_aware_rsmt_v_capacity_snapshot.assign(want, 0.0);
    congestion_aware_rsmt_h_demand_snapshot.assign(want, 0.0);
    congestion_aware_rsmt_v_demand_snapshot.assign(want, 0.0);
    congestion_aware_rsmt_incremental_demand_overlay.assign(want, 0);
    congestion_aware_rsmt_incremental_h_demand_overlay.assign(want, 0);
    congestion_aware_rsmt_incremental_v_demand_overlay.assign(want, 0);
    size_t layer_want = (size_t)max(0, L) * (size_t)MAX_X *
                        (size_t)congestion_aware_rsmt_snapshot_gcell_y;
    congestion_aware_rsmt_layer_h_demand_snapshot.assign(layer_want, 0.0f);
    congestion_aware_rsmt_layer_v_demand_snapshot.assign(layer_want, 0.0f);
    congestion_aware_rsmt_incremental_layer_h_demand_overlay.assign(
        layer_want, 0);
    congestion_aware_rsmt_incremental_layer_v_demand_overlay.assign(
        layer_want, 0);
    congestion_aware_rsmt_h_overflow_prefix.clear();
    congestion_aware_rsmt_v_overflow_prefix.clear();
    congestion_aware_rsmt_h_target_pressure_prefix.clear();
    congestion_aware_rsmt_v_target_pressure_prefix.clear();
    congestion_aware_rsmt_h_demand_prefix.clear();
    congestion_aware_rsmt_v_demand_prefix.clear();
    congestion_aware_rsmt_h_capacity_prefix.clear();
    congestion_aware_rsmt_v_capacity_prefix.clear();
    congestion_aware_rsmt_resource_prefix_ready = false;
    congestion_aware_rsmt_overflow_prefix_ready = false;
    congestion_aware_rsmt_target_pressure_prefix_ready = false;
    for (int l = 0; l < L; ++l) {
        int die = three_d_layer_to_die[l];
        if (die < 0 || die >= congestion_aware_rsmt_snapshot_die_count)
            continue;
        int dir = (l & 1) ^ DIR;
        int l_db = l + 1;
        for (int x = 0; x < layer_X[l]; ++x) {
            for (int y = 0; y < layer_Y[l]; ++y) {
                int gidx = three_d_abstract_gidx_host(die, x, y);
                if (gidx < 0 || gidx >= (int)want)
                    continue;
                double cap = 0.0;
                if (l_db >= 0 && l_db < (int)db::capacity.size() &&
                    x < (int)db::capacity[l_db].size() &&
                    y < (int)db::capacity[l_db][x].size())
                    cap = max(0.0, (double)db::capacity[l_db][x][y]);
                if (dir == 0)
                    congestion_aware_rsmt_h_capacity_snapshot[gidx] += cap;
                else
                    congestion_aware_rsmt_v_capacity_snapshot[gidx] += cap;
	        }
	    }
		}
	    congestion_aware_rsmt_seeded_paths = 0;
	    build_congestion_aware_rsmt_resource_prefix_host();
	}

#endif  // F3DGR_RESOURCES_RSMT_SNAPSHOT_PREPARATION_PART

#if defined(F3DGR_RESOURCES_RSMT_SNAPSHOT_OVERLAY_PART)
// RSMT resource queries, prefix tables and overlay mutation.
static inline double rsmt_congestion_cell_scale_host(
    const CongestionAwareSteinerContext &ctx,
    int x,
    int y) {
    if (!ENABLE_CONGESTION_AWARE_RSMT) return 1.0;
    if (x < 0 || x >= MAX_X || y < 0 || y >= canonical_grid_y())
        return max(1.0, CONGESTION_AWARE_RSMT_MAX_SCALE);

    double cap = 0.0;
    double dem = 0.0;
    if (ctx.use_abstract_pressure && ctx.die >= 0) {
        int gidx = -1;
        if (ctx.die >= 0 &&
            ctx.die < congestion_aware_rsmt_snapshot_die_count &&
            x >= 0 && x < MAX_X &&
            y >= 0 && y < congestion_aware_rsmt_snapshot_gcell_y) {
            gidx = ctx.die * MAX_X * congestion_aware_rsmt_snapshot_gcell_y +
                   x * congestion_aware_rsmt_snapshot_gcell_y + y;
        }
        if (gidx >= 0 &&
            gidx < (int)congestion_aware_rsmt_capacity_snapshot.size() &&
            gidx < (int)congestion_aware_rsmt_demand_snapshot.size()) {
            cap = max(0.0, congestion_aware_rsmt_capacity_snapshot[gidx]);
            dem = max(0.0, congestion_aware_rsmt_demand_snapshot[gidx]);
        }
    } else if (ctx.layer >= 0 && ctx.layer < L) {
        int l_db = ctx.layer + 1;
        if (l_db >= 0 && l_db < (int)db::capacity.size() &&
            x >= 0 && x < (int)db::capacity[l_db].size() &&
            y >= 0 && y < (int)db::capacity[l_db][x].size())
            cap = max(0.0, (double)db::capacity[l_db][x][y]);
    }

    const double max_scale = max(1.0, CONGESTION_AWARE_RSMT_MAX_SCALE);
    if (cap <= 0.001) return max_scale;
    double util = dem / cap;
    double scale = 1.0 + CONGESTION_AWARE_RSMT_ALPHA * util * util;
    return min(max_scale, max(1.0, scale));
}

static inline int rsmt_snapshot_gidx_host(int die, int x, int y) {
    return congestion_aware_rsmt_snapshot_index_host(die, x, y);
}

static double rsmt_snapshot_path_cost_host(
    const CongestionAwareSteinerContext &ctx,
    const vector<int> &path,
    bool add_demand);

static inline bool rsmt_snapshot_direction_over_capacity_host(
    const CongestionAwareSteinerContext &ctx,
    int x,
    int y,
    bool horizontal) {
    if (!ENABLE_CONGESTION_AWARE_RSMT || !ctx.use_abstract_pressure)
        return false;
    int gidx = rsmt_snapshot_gidx_host(ctx.die, x, y);
    if (gidx < 0) return false;
    const vector<double> &cap_vec = horizontal
                                  ? congestion_aware_rsmt_h_capacity_snapshot
                                  : congestion_aware_rsmt_v_capacity_snapshot;
    const vector<double> &use_vec = horizontal
                                  ? congestion_aware_rsmt_h_demand_snapshot
                                  : congestion_aware_rsmt_v_demand_snapshot;
    if (gidx >= (int)cap_vec.size() || gidx >= (int)use_vec.size())
        return false;
    double cap = max(0.0, cap_vec[gidx]);
    double use = max(0.0, use_vec[gidx]);
    if (cap <= 0.001) return use > 1.001;
    return use >= cap + 1.0;
}

static inline bool rsmt_snapshot_direction_target_pressure_host(
    const CongestionAwareSteinerContext &ctx,
    int x,
    int y,
    bool horizontal) {
    if (!ENABLE_CONGESTION_AWARE_RSMT ||
        !ctx.use_abstract_pressure)
        return false;
    int gidx = rsmt_snapshot_gidx_host(ctx.die, x, y);
    if (gidx < 0) return false;
    const vector<double> &cap_vec = horizontal
                                  ? congestion_aware_rsmt_h_capacity_snapshot
                                  : congestion_aware_rsmt_v_capacity_snapshot;
    const vector<double> &use_vec = horizontal
                                  ? congestion_aware_rsmt_h_demand_snapshot
                                  : congestion_aware_rsmt_v_demand_snapshot;
    if (gidx >= (int)cap_vec.size() || gidx >= (int)use_vec.size())
        return false;
    double cap = max(0.0, cap_vec[gidx]);
    double use = max(0.0, use_vec[gidx]);
    if (cap <= 0.001) return use > 1.001;
    double tau = max(1.0e-3, CONGESTION_AWARE_RSMT_TAU);
    return use + 1.0e-9 >= tau * cap;
}

static inline int rsmt_overflow_prefix_count_host(
    const CongestionAwareSteinerContext &ctx,
    bool horizontal,
    int fixed,
    int lo,
    int hi) {
    if (!congestion_aware_rsmt_overflow_prefix_ready ||
        ctx.die < 0 ||
        ctx.die >= congestion_aware_rsmt_snapshot_die_count ||
        congestion_aware_rsmt_snapshot_gcell_y <= 0)
        return -1;
    if (lo > hi) swap(lo, hi);
    if (hi < lo) return 0;
    const vector<int> &prefix = horizontal
                              ? congestion_aware_rsmt_h_overflow_prefix
                              : congestion_aware_rsmt_v_overflow_prefix;
    if (prefix.empty()) return -1;
    int y_limit = congestion_aware_rsmt_snapshot_gcell_y;
    auto gidx = [&] (int x, int y) {
        return ctx.die * MAX_X * y_limit + x * y_limit + y;
    };
    if (horizontal) {
        int y = fixed;
        if (y < 0 || y >= y_limit) return 0;
        lo = max(0, lo);
        hi = min(MAX_X - 1, hi);
        if (lo > hi) return 0;
        int right = gidx(hi, y);
        int left = lo > 0 ? gidx(lo - 1, y) : -1;
        if (right < 0 || right >= (int)prefix.size() ||
            (left >= (int)prefix.size()))
            return -1;
        return prefix[right] - (left >= 0 ? prefix[left] : 0);
    }
    int x = fixed;
    if (x < 0 || x >= MAX_X) return 0;
    lo = max(0, lo);
    hi = min(y_limit - 1, hi);
    if (lo > hi) return 0;
    int right = gidx(x, hi);
    int left = lo > 0 ? gidx(x, lo - 1) : -1;
    if (right < 0 || right >= (int)prefix.size() ||
        (left >= (int)prefix.size()))
        return -1;
    return prefix[right] - (left >= 0 ? prefix[left] : 0);
}

static inline int rsmt_target_pressure_prefix_count_host(
    const CongestionAwareSteinerContext &ctx,
    bool horizontal,
    int fixed,
    int lo,
    int hi) {
    if (!congestion_aware_rsmt_target_pressure_prefix_ready ||
        // The loop counts nothing without abstract pressure; keep that
        // (P1 mode keeps its old prefix behaviour).
        (!P1_MAX_GCELL_PRIORITY_MODE &&
         (!ENABLE_CONGESTION_AWARE_RSMT || !ctx.use_abstract_pressure)) ||
        ctx.die < 0 ||
        ctx.die >= congestion_aware_rsmt_snapshot_die_count ||
        congestion_aware_rsmt_snapshot_gcell_y <= 0)
        return -1;
    if (lo > hi) swap(lo, hi);
    if (hi < lo) return 0;
    const vector<int> &prefix = horizontal
                              ? congestion_aware_rsmt_h_target_pressure_prefix
                              : congestion_aware_rsmt_v_target_pressure_prefix;
    if (prefix.empty()) return -1;
    int y_limit = congestion_aware_rsmt_snapshot_gcell_y;
    auto gidx = [&] (int x, int y) {
        return ctx.die * MAX_X * y_limit + x * y_limit + y;
    };
    if (horizontal) {
        int y = fixed;
        if (y < 0 || y >= y_limit) return 0;
        lo = max(0, lo);
        hi = min(MAX_X - 1, hi);
        if (lo > hi) return 0;
        int right = gidx(hi, y);
        int left = lo > 0 ? gidx(lo - 1, y) : -1;
        if (right < 0 || right >= (int)prefix.size() ||
            (left >= (int)prefix.size()))
            return -1;
        return prefix[right] - (left >= 0 ? prefix[left] : 0);
    }
    int x = fixed;
    if (x < 0 || x >= MAX_X) return 0;
    lo = max(0, lo);
    hi = min(y_limit - 1, hi);
    if (lo > hi) return 0;
    int right = gidx(x, hi);
    int left = lo > 0 ? gidx(x, lo - 1) : -1;
    if (right < 0 || right >= (int)prefix.size() ||
        (left >= (int)prefix.size()))
        return -1;
    return prefix[right] - (left >= 0 ? prefix[left] : 0);
}

static inline bool rsmt_overflow_prefix_query_host(
    const CongestionAwareSteinerContext &ctx,
    bool horizontal,
    int fixed,
    int lo,
    int hi) {
    int count = rsmt_overflow_prefix_count_host(ctx, horizontal, fixed, lo, hi);
    return count > 0;
}

// R1.7 d (runtime plan): the target-pressure prefix is built always, not
// only in P1 max-GCell mode; the per-GCell loop in
// rsmt_fastroute_segment_target_pressure_count_host counted the same
// predicate on the same immutable snapshot (O(range*span) per corridor
// query).  MYGR_R17_NO_D=1 restores the loop (bisect aid).
static inline bool rsmt_r17_target_prefix_enabled_host() {
    static const bool off = std::getenv("MYGR_R17_NO_D") != nullptr;
    return P1_MAX_GCELL_PRIORITY_MODE || !off;
}

static void build_congestion_aware_rsmt_overflow_prefix_host() {
    size_t want = congestion_aware_rsmt_capacity_snapshot.size();
    congestion_aware_rsmt_h_overflow_prefix.assign(want, 0);
    congestion_aware_rsmt_v_overflow_prefix.assign(want, 0);
    congestion_aware_rsmt_h_target_pressure_prefix.assign(want, 0);
    congestion_aware_rsmt_v_target_pressure_prefix.assign(want, 0);
    congestion_aware_rsmt_overflow_prefix_ready = false;
    congestion_aware_rsmt_target_pressure_prefix_ready = false;
    if (want == 0 ||
        congestion_aware_rsmt_snapshot_die_count <= 0 ||
        congestion_aware_rsmt_snapshot_gcell_y <= 0)
        return;
    int y_limit = congestion_aware_rsmt_snapshot_gcell_y;
    auto gidx = [&] (int die, int x, int y) {
        return die * MAX_X * y_limit + x * y_limit + y;
    };
    auto is_over = [] (double cap, double use) {
        cap = max(0.0, cap);
        use = max(0.0, use);
        if (cap <= 0.001) return use > 1.001;
        return use >= cap + 1.0;
    };
    const bool build_target = rsmt_r17_target_prefix_enabled_host();
    double tau = max(1.0e-3, CONGESTION_AWARE_RSMT_TAU);
    auto is_target_pressure = [tau] (double cap, double use) {
        cap = max(0.0, cap);
        use = max(0.0, use);
        if (cap <= 0.001) return use > 1.001;
        return use + 1.0e-9 >= tau * cap;
    };
    for (int die = 0; die < congestion_aware_rsmt_snapshot_die_count; ++die) {
        for (int y = 0; y < y_limit; ++y) {
            int running = 0;
            int target_running = 0;
            for (int x = 0; x < MAX_X; ++x) {
                int idx = gidx(die, x, y);
                if (idx < 0 || idx >= (int)want) continue;
                double cap = idx < (int)congestion_aware_rsmt_h_capacity_snapshot.size()
                           ? congestion_aware_rsmt_h_capacity_snapshot[idx] : 0.0;
                double use = idx < (int)congestion_aware_rsmt_h_demand_snapshot.size()
                           ? congestion_aware_rsmt_h_demand_snapshot[idx] : 0.0;
                running += is_over(cap, use) ? 1 : 0;
                if (build_target)
                    target_running += is_target_pressure(cap, use) ? 1 : 0;
                congestion_aware_rsmt_h_overflow_prefix[idx] = running;
                congestion_aware_rsmt_h_target_pressure_prefix[idx] =
                    target_running;
            }
        }
        for (int x = 0; x < MAX_X; ++x) {
            int running = 0;
            int target_running = 0;
            for (int y = 0; y < y_limit; ++y) {
                int idx = gidx(die, x, y);
                if (idx < 0 || idx >= (int)want) continue;
                double cap = idx < (int)congestion_aware_rsmt_v_capacity_snapshot.size()
                           ? congestion_aware_rsmt_v_capacity_snapshot[idx] : 0.0;
                double use = idx < (int)congestion_aware_rsmt_v_demand_snapshot.size()
                           ? congestion_aware_rsmt_v_demand_snapshot[idx] : 0.0;
                running += is_over(cap, use) ? 1 : 0;
                if (build_target)
                    target_running += is_target_pressure(cap, use) ? 1 : 0;
                congestion_aware_rsmt_v_overflow_prefix[idx] = running;
                congestion_aware_rsmt_v_target_pressure_prefix[idx] =
                    target_running;
            }
        }
    }
    congestion_aware_rsmt_overflow_prefix_ready = true;
    congestion_aware_rsmt_target_pressure_prefix_ready = build_target;
}

static inline bool rsmt_topology_congestion_scale_available_host(
    const CongestionAwareSteinerContext &ctx) {
    return ENABLE_CONGESTION_AWARE_RSMT &&
           ctx.allow_topology_ca &&
           ctx.use_abstract_pressure &&
           ctx.die >= 0 &&
           ctx.die < congestion_aware_rsmt_snapshot_die_count &&
           congestion_aware_rsmt_snapshot_gcell_y > 0 &&
           congestion_aware_rsmt_resource_prefix_ready &&
           !congestion_aware_rsmt_capacity_snapshot.empty() &&
           !congestion_aware_rsmt_demand_snapshot.empty();
}

// Cross-batch RSMT speculation (app.hpp, MYGR_RSMT_SPEC): while a net is built
// speculatively, every read of the h/v demand overlays is recorded here as
// ((horizontal ? 0 : 1) << 32) | overlay index.  rsmt_topology_projected_
// direction_resource_host below is the only reader of the overlays.
static thread_local std::vector<unsigned long long> *rsmt_overlay_read_capture = nullptr;

class ScopedRsmtOverlayReadCapture {
 public:
    explicit ScopedRsmtOverlayReadCapture(std::vector<unsigned long long> *reads)
        : previous_(rsmt_overlay_read_capture) {
        rsmt_overlay_read_capture = reads;
        if (reads != nullptr) reads->clear();
    }
    ~ScopedRsmtOverlayReadCapture() { rsmt_overlay_read_capture = previous_; }
    ScopedRsmtOverlayReadCapture(const ScopedRsmtOverlayReadCapture &) = delete;
    ScopedRsmtOverlayReadCapture &operator=(
        const ScopedRsmtOverlayReadCapture &) = delete;

 private:
    std::vector<unsigned long long> *previous_ = nullptr;
};

static inline void rsmt_unique_overlay_reads_host(
    std::vector<unsigned long long> &reads) {
    std::sort(reads.begin(), reads.end());
    reads.erase(std::unique(reads.begin(), reads.end()), reads.end());
}

static inline double rsmt_topology_overlay_demand_host(
    const vector<int> &overlay,
    int idx) {
    if (idx < 0 || idx >= (int)overlay.size()) return 0.0;
    return (double)__atomic_load_n(&overlay[idx], __ATOMIC_RELAXED);
}

static inline bool rsmt_topology_projected_direction_resource_host(
    const CongestionAwareSteinerContext &ctx,
    int x,
    int y,
    bool horizontal,
    double &cap,
    double &use) {
    cap = 0.0;
    use = 0.0;
    int snapshot_idx = rsmt_snapshot_gidx_host(ctx.die, x, y);
    if (snapshot_idx < 0)
        return false;
    const vector<double> &dir_cap_vec = horizontal
                                      ? congestion_aware_rsmt_h_capacity_snapshot
                                      : congestion_aware_rsmt_v_capacity_snapshot;
    const vector<double> &dir_use_vec = horizontal
                                      ? congestion_aware_rsmt_h_demand_snapshot
                                      : congestion_aware_rsmt_v_demand_snapshot;
    if (snapshot_idx >= (int)dir_cap_vec.size() ||
        snapshot_idx >= (int)dir_use_vec.size())
        return false;
    const vector<int> &dir_overlay_vec = horizontal
        ? congestion_aware_rsmt_incremental_h_demand_overlay
        : congestion_aware_rsmt_incremental_v_demand_overlay;
    cap = max(0.0, dir_cap_vec[snapshot_idx]);
    use = max(0.0, dir_use_vec[snapshot_idx]);
    if (snapshot_idx < (int)dir_overlay_vec.size()) {
        if (rsmt_overlay_read_capture != nullptr)
            rsmt_overlay_read_capture->push_back(
                ((horizontal ? 0ull : 1ull) << 32) |
                (unsigned long long)(unsigned int)snapshot_idx);
        use += rsmt_topology_overlay_demand_host(
            dir_overlay_vec, snapshot_idx);
    }
    return true;
}

static double rsmt_topology_projected_edge_scale_host(
    const CongestionAwareSteinerContext &ctx,
    int x,
    int y,
    bool horizontal) {
    if (!rsmt_topology_congestion_scale_available_host(ctx))
        return 1.0;
    double cap = 0.0;
    double use = 0.0;
    if (!rsmt_topology_projected_direction_resource_host(
            ctx, x, y, horizontal, cap, use))
        return 1.0e6;
    if (cap <= 0.001)
        return 1.0e6;
    const double util = (max(0.0, use) + 1.0) / cap;
    const double scale =
        1.0 + CONGESTION_AWARE_RSMT_ALPHA * util * util;
    return min(max(1.0, CONGESTION_AWARE_RSMT_MAX_SCALE),
               max(1.0, scale));
}

static double rsmt_topology_projected_edge_pressure_host(
    const CongestionAwareSteinerContext &ctx,
    int x,
    int y,
    bool horizontal) {
    if (!rsmt_topology_congestion_scale_available_host(ctx))
        return 0.0;
    double cap = 0.0;
    double use = 0.0;
    if (!rsmt_topology_projected_direction_resource_host(
            ctx, x, y, horizontal, cap, use))
        return 1.0e9;
    if (cap <= 0.001)
        return max(1.0, use + 1.0);
    const double tau = max(1.0e-3, CONGESTION_AWARE_RSMT_TAU);
    const double ratio = (max(0.0, use) + 1.0) / (tau * cap);
    if (ratio <= 1.0)
        return 0.0;
    const double excess = ratio - 1.0;
    return excess * excess;
}

static bool rsmt_fastroute_segment_over_capacity_host(
    const CongestionAwareSteinerContext &ctx,
    int x0,
    int y0,
    int x1,
    int y1) {
    if (x0 == x1 && y0 == y1) return false;
    if (x0 != x1 && y0 != y1) return false;
    int len = abs(x1 - x0) + abs(y1 - y0);
    if (len <= 0) return false;
    if (x0 != x1) {
        int lo = min(x0, x1);
        int hi = max(x0, x1) - 1;
        if (rsmt_overflow_prefix_query_host(ctx, true, y0, lo, hi))
            return true;
        if (congestion_aware_rsmt_overflow_prefix_ready) return false;
        int step = x1 > x0 ? 1 : -1;
        for (int off = 0; off < len; ++off) {
            int x = step > 0 ? x0 + off : x0 - off - 1;
            if (rsmt_snapshot_direction_over_capacity_host(ctx, x, y0, true))
                return true;
        }
        return false;
    }
    int lo = min(y0, y1);
    int hi = max(y0, y1) - 1;
    if (rsmt_overflow_prefix_query_host(ctx, false, x0, lo, hi))
        return true;
    if (congestion_aware_rsmt_overflow_prefix_ready) return false;
    int step = y1 > y0 ? 1 : -1;
    for (int off = 0; off < len; ++off) {
        int y = step > 0 ? y0 + off : y0 - off - 1;
        if (rsmt_snapshot_direction_over_capacity_host(ctx, x0, y, false))
            return true;
    }
    return false;
}

static int rsmt_fastroute_segment_over_capacity_count_host(
    const CongestionAwareSteinerContext &ctx,
    int x0,
    int y0,
    int x1,
    int y1) {
    if (x0 == x1 && y0 == y1) return 0;
    if (x0 != x1 && y0 != y1) return 0;
    int len = abs(x1 - x0) + abs(y1 - y0);
    if (len <= 0) return 0;
    if (x0 != x1) {
        int lo = min(x0, x1);
        int hi = max(x0, x1) - 1;
        int count = rsmt_overflow_prefix_count_host(ctx, true, y0, lo, hi);
        if (count >= 0) return count;
        return rsmt_fastroute_segment_over_capacity_host(ctx, x0, y0, x1, y1) ? 1 : 0;
    }
    int lo = min(y0, y1);
    int hi = max(y0, y1) - 1;
    int count = rsmt_overflow_prefix_count_host(ctx, false, x0, lo, hi);
    if (count >= 0) return count;
    return rsmt_fastroute_segment_over_capacity_host(ctx, x0, y0, x1, y1) ? 1 : 0;
}

static int rsmt_fastroute_segment_target_pressure_count_host(
    const CongestionAwareSteinerContext &ctx,
    int x0,
    int y0,
    int x1,
    int y1) {
    if (x0 == x1 && y0 == y1) return 0;
    if (x0 != x1 && y0 != y1) return 0;
    int len = abs(x1 - x0) + abs(y1 - y0);
    if (len <= 0) return 0;
    if (x0 != x1) {
        int lo = min(x0, x1);
        int hi = max(x0, x1) - 1;
        int count = rsmt_target_pressure_prefix_count_host(
            ctx, true, y0, lo, hi);
        if (count >= 0) return count;
        int step = x1 > x0 ? 1 : -1;
        count = 0;
        for (int off = 0; off < len; ++off) {
            int x = step > 0 ? x0 + off : x0 - off - 1;
            if (rsmt_snapshot_direction_target_pressure_host(
                    ctx, x, y0, true))
                ++count;
        }
        return count;
    }
    int lo = min(y0, y1);
    int hi = max(y0, y1) - 1;
    int count = rsmt_target_pressure_prefix_count_host(ctx, false, x0, lo, hi);
    if (count >= 0) return count;
    int step = y1 > y0 ? 1 : -1;
    count = 0;
    for (int off = 0; off < len; ++off) {
        int y = step > 0 ? y0 + off : y0 - off - 1;
        if (rsmt_snapshot_direction_target_pressure_host(
                ctx, x0, y, false))
            ++count;
    }
    return count;
}


static int rsmt_fastroute_path_over_capacity_count_host(
    const CongestionAwareSteinerContext &ctx,
    const vector<int> &path) {
    int count = 0;
    for (int i = 0; i + 1 < (int)path.size(); ++i) {
        int a = path[i], b = path[i + 1];
        count += rsmt_fastroute_segment_over_capacity_count_host(
            ctx, XY_KEY_x(a), XY_KEY_y(a), XY_KEY_x(b), XY_KEY_y(b));
    }
    return count;
}

static int rsmt_fastroute_path_target_pressure_count_host(
    const CongestionAwareSteinerContext &ctx,
    const vector<int> &path) {
    int count = 0;
    for (int i = 0; i + 1 < (int)path.size(); ++i) {
        int a = path[i], b = path[i + 1];
        count += rsmt_fastroute_segment_target_pressure_count_host(
            ctx, XY_KEY_x(a), XY_KEY_y(a), XY_KEY_x(b), XY_KEY_y(b));
    }
    return count;
}

static double rsmt_snapshot_segment_cost_host(
    const CongestionAwareSteinerContext &ctx,
    int x0,
    int y0,
    int x1,
    int y1,
    bool add_demand) {
    if (x0 == x1 && y0 == y1) return 0.0;
    if (x0 != x1 && y0 != y1) return 1.0e100;
    int len = abs(x1 - x0) + abs(y1 - y0);
    if (len <= 0) return 0.0;
    // Cost evaluation may sample a long segment, but demand seeding must keep
    // physical units: one routed net consumes one track on every GCell edge.
    int stride = add_demand ? 1 : max(1, len / 48);
    double cost = 0.0;
    if (x0 != x1) {
        int step = x1 > x0 ? 1 : -1;
        for (int off = 0; off < len; off += stride) {
            int weight = min(stride, len - off);
            int x = step > 0 ? x0 + off : x0 - off - 1;
            cost += (double)weight * rsmt_congestion_cell_scale_host(ctx, x, y0);
            if (add_demand) {
                int gidx = rsmt_snapshot_gidx_host(ctx.die, x, y0);
                if (gidx >= 0 &&
                    gidx < (int)congestion_aware_rsmt_demand_snapshot.size()) {
                    congestion_aware_rsmt_demand_snapshot[gidx] += (double)weight;
                    if (rsmt_seed_reference_capture != nullptr)
                        rsmt_seed_reference_capture->events.push_back({RsmtOverlayKind::Aggregate, gidx, -weight});
                    if (gidx < (int)congestion_aware_rsmt_h_demand_snapshot.size()) {
                        congestion_aware_rsmt_h_demand_snapshot[gidx] += (double)weight;
                        if (rsmt_seed_reference_capture != nullptr)
                            rsmt_seed_reference_capture->events.push_back({RsmtOverlayKind::Horizontal, gidx, -weight});
                    }
                }
                int layer_idx =
                    congestion_aware_rsmt_layer_snapshot_index_host(
                        ctx.layer, x, y0);
                if (layer_idx >= 0 &&
                    layer_idx < (int)congestion_aware_rsmt_layer_h_demand_snapshot.size()) {
                    congestion_aware_rsmt_layer_h_demand_snapshot[layer_idx] += (float)weight;
                    if (rsmt_seed_reference_capture != nullptr)
                        rsmt_seed_reference_capture->events.push_back({RsmtOverlayKind::LayerHorizontal, layer_idx, -weight});
                }
            }
        }
    } else {
        int step = y1 > y0 ? 1 : -1;
        for (int off = 0; off < len; off += stride) {
            int weight = min(stride, len - off);
            int y = step > 0 ? y0 + off : y0 - off - 1;
            cost += (double)weight * rsmt_congestion_cell_scale_host(ctx, x0, y);
            if (add_demand) {
                int gidx = rsmt_snapshot_gidx_host(ctx.die, x0, y);
                if (gidx >= 0 &&
                    gidx < (int)congestion_aware_rsmt_demand_snapshot.size()) {
                    congestion_aware_rsmt_demand_snapshot[gidx] += (double)weight;
                    if (rsmt_seed_reference_capture != nullptr)
                        rsmt_seed_reference_capture->events.push_back({RsmtOverlayKind::Aggregate, gidx, -weight});
                    if (gidx < (int)congestion_aware_rsmt_v_demand_snapshot.size()) {
                        congestion_aware_rsmt_v_demand_snapshot[gidx] += (double)weight;
                        if (rsmt_seed_reference_capture != nullptr)
                            rsmt_seed_reference_capture->events.push_back({RsmtOverlayKind::Vertical, gidx, -weight});
                    }
                }
                int layer_idx =
                    congestion_aware_rsmt_layer_snapshot_index_host(
                        ctx.layer, x0, y);
                if (layer_idx >= 0 &&
                    layer_idx < (int)congestion_aware_rsmt_layer_v_demand_snapshot.size()) {
                    congestion_aware_rsmt_layer_v_demand_snapshot[layer_idx] += (float)weight;
                    if (rsmt_seed_reference_capture != nullptr)
                        rsmt_seed_reference_capture->events.push_back({RsmtOverlayKind::LayerVertical, layer_idx, -weight});
                }
            }
        }
    }
    return cost;
}

static inline void rsmt_snapshot_apply_delta_value_host(
    vector<double> &values,
    int idx,
    double delta) {
    if (idx < 0 || idx >= (int)values.size()) return;
    values[idx] = max(0.0, values[idx] + delta);
}

static inline void rsmt_snapshot_apply_delta_value_host(
    vector<float> &values,
    int idx,
    double delta) {
    if (idx < 0 || idx >= (int)values.size()) return;
    values[idx] = (float)max(0.0, (double)values[idx] + delta);
}

// RSMT construction uses the incremental overlays as feedback for later nets.
// Letting OpenMP workers update those arrays online makes the selected topology
// depend on worker completion order.  A deterministic batch therefore records
// each net's sparse writes here and applies them after the parallel evaluation
// in the fixed RSMT schedule order.
static thread_local RsmtOverlayDeltaBuffer *rsmt_overlay_delta_capture = nullptr;

class ScopedRsmtOverlayDeltaCapture {
 public:
    explicit ScopedRsmtOverlayDeltaCapture(RsmtOverlayDeltaBuffer *buffer)
        : previous_(rsmt_overlay_delta_capture) {
        rsmt_overlay_delta_capture = buffer;
        if (buffer != nullptr) {
            buffer->events.clear();
            buffer->reference_events.clear();
            buffer->reference_count = 0;
            buffer->reference_layer = -1;
        }
    }

    ~ScopedRsmtOverlayDeltaCapture() {
        rsmt_overlay_delta_capture = previous_;
    }

    ScopedRsmtOverlayDeltaCapture(const ScopedRsmtOverlayDeltaCapture &) = delete;
    ScopedRsmtOverlayDeltaCapture &operator=(
        const ScopedRsmtOverlayDeltaCapture &) = delete;

 private:
    RsmtOverlayDeltaBuffer *previous_ = nullptr;
};

static inline bool rsmt_overlay_kind_for_values_host(
    const vector<int> &values,
    RsmtOverlayKind *kind) {
    if (&values == &congestion_aware_rsmt_incremental_demand_overlay) {
        *kind = RsmtOverlayKind::Aggregate;
    } else if (&values ==
               &congestion_aware_rsmt_incremental_h_demand_overlay) {
        *kind = RsmtOverlayKind::Horizontal;
    } else if (&values ==
               &congestion_aware_rsmt_incremental_v_demand_overlay) {
        *kind = RsmtOverlayKind::Vertical;
    } else if (&values ==
               &congestion_aware_rsmt_incremental_layer_h_demand_overlay) {
        *kind = RsmtOverlayKind::LayerHorizontal;
    } else if (&values ==
               &congestion_aware_rsmt_incremental_layer_v_demand_overlay) {
        *kind = RsmtOverlayKind::LayerVertical;
    } else {
        return false;
    }
    return true;
}

static inline void rsmt_snapshot_apply_delta_value_host(
    vector<int> &values,
    int idx,
    double delta) {
    if (idx < 0 || idx >= (int)values.size()) return;
    int int_delta = (int)llround(delta);
    if (int_delta == 0 && fabs(delta) > 1.0e-9)
        int_delta = delta > 0.0 ? 1 : -1;
    if (int_delta == 0) return;
    if (rsmt_overlay_delta_capture != nullptr) {
        RsmtOverlayKind kind;
        if (rsmt_overlay_kind_for_values_host(values, &kind)) {
            rsmt_overlay_delta_capture->events.push_back(
                {kind, idx, int_delta});
            return;
        }
    }
    __atomic_fetch_add(&values[idx], int_delta, __ATOMIC_RELAXED);
}

static inline vector<int> &rsmt_overlay_values_for_kind_host(
    RsmtOverlayKind kind) {
    switch (kind) {
        case RsmtOverlayKind::Aggregate:
            return congestion_aware_rsmt_incremental_demand_overlay;
        case RsmtOverlayKind::Horizontal:
            return congestion_aware_rsmt_incremental_h_demand_overlay;
        case RsmtOverlayKind::Vertical:
            return congestion_aware_rsmt_incremental_v_demand_overlay;
        case RsmtOverlayKind::LayerHorizontal:
            return congestion_aware_rsmt_incremental_layer_h_demand_overlay;
        case RsmtOverlayKind::LayerVertical:
            return congestion_aware_rsmt_incremental_layer_v_demand_overlay;
    }
    return congestion_aware_rsmt_incremental_demand_overlay;
}

static inline void rsmt_merge_overlay_delta_host(
    const RsmtOverlayDeltaBuffer &buffer) {
    for (const auto &event : buffer.events) {
        vector<int> &values = rsmt_overlay_values_for_kind_host(event.kind);
        if (event.index < 0 || event.index >= (int)values.size()) continue;
        // No capture is active on the serial merge thread.  Preserve the
        // original event order because the zero-clamp is not commutative.
        rsmt_snapshot_apply_delta_value_host(
            values, event.index, (double)event.delta);
    }
}

// Cross-batch RSMT speculation: serial in-order merge of one batch (same order
// and arithmetic as rsmt_merge_overlay_delta_host per net) that also records
// which h/v overlay entries changed value, so that speculated nets whose
// recorded reads avoid every changed entry can be kept.
struct RsmtSpecChangeTracker {
    struct Saved { int kind; int idx; int old_value; };
    std::vector<Saved> saved;
    std::vector<unsigned> epoch_h, epoch_v;
    unsigned epoch = 0;

    void merge_tracked(const std::vector<RsmtOverlayDeltaBuffer> &deltas,
                       const std::vector<unsigned char> &skip) {
        const std::vector<int> &h = congestion_aware_rsmt_incremental_h_demand_overlay;
        const std::vector<int> &v = congestion_aware_rsmt_incremental_v_demand_overlay;
        if (epoch_h.size() != h.size()) epoch_h.assign(h.size(), 0);
        if (epoch_v.size() != v.size()) epoch_v.assign(v.size(), 0);
        if (++epoch == 0) {
            std::fill(epoch_h.begin(), epoch_h.end(), 0u);
            std::fill(epoch_v.begin(), epoch_v.end(), 0u);
            epoch = 1;
        }
        saved.clear();
        for (size_t i = 0; i < deltas.size(); ++i) {
            if (i < skip.size() && skip[i]) continue;
            for (const auto &event : deltas[i].events) {
                if (event.kind == RsmtOverlayKind::Horizontal &&
                    event.index >= 0 && event.index < (int)h.size())
                    saved.push_back({0, event.index, h[event.index]});
                else if (event.kind == RsmtOverlayKind::Vertical &&
                         event.index >= 0 && event.index < (int)v.size())
                    saved.push_back({1, event.index, v[event.index]});
            }
        }
        for (size_t i = 0; i < deltas.size(); ++i) {
            if (i < skip.size() && skip[i]) continue;
            rsmt_merge_overlay_delta_host(deltas[i]);
        }
        for (const auto &s : saved) {
            if (s.kind == 0) {
                if (h[s.idx] != s.old_value) epoch_h[s.idx] = epoch;
            } else {
                if (v[s.idx] != s.old_value) epoch_v[s.idx] = epoch;
            }
        }
    }

    // True iff none of the recorded reads hit an entry whose value changed in
    // any merge_tracked() after epoch e0 (e0 = epoch when the build started).
    bool reads_unchanged_since(const std::vector<unsigned long long> &reads,
                               unsigned e0) const {
        for (unsigned long long key : reads) {
            const unsigned idx = (unsigned)(key & 0xffffffffull);
            const std::vector<unsigned> &ep = (key >> 32) == 0 ? epoch_h : epoch_v;
            if (idx < ep.size() && ep[idx] > e0) return false;
        }
        return true;
    }

    // True iff none of the recorded reads hit an entry whose value changed in
    // the most recent merge_tracked().
    bool reads_unchanged(const std::vector<unsigned long long> &reads) const {
        for (unsigned long long key : reads) {
            const unsigned idx = (unsigned)(key & 0xffffffffull);
            const std::vector<unsigned> &ep = (key >> 32) == 0 ? epoch_h : epoch_v;
            if (idx < ep.size() && ep[idx] == epoch) return false;
        }
        return true;
    }
};

static void rsmt_snapshot_apply_segment_delta_host(
    const CongestionAwareSteinerContext &ctx,
    int x0,
    int y0,
    int x1,
    int y1,
    double delta) {
    if (delta == 0.0 || (x0 == x1 && y0 == y1)) return;
    if (x0 != x1 && y0 != y1) return;
    int len = abs(x1 - x0) + abs(y1 - y0);
    if (len <= 0) return;
    // Keep topology replacement deltas in the same per-edge units as the seed
    // snapshot.  Exact traversal is cheap for this sparse update set.
    int stride = 1;
    if (x0 != x1) {
        int step = x1 > x0 ? 1 : -1;
        for (int off = 0; off < len; off += stride) {
            int weight = min(stride, len - off);
            int x = step > 0 ? x0 + off : x0 - off - 1;
            double weighted_delta = delta * (double)weight;
            int gidx = rsmt_snapshot_gidx_host(ctx.die, x, y0);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_demand_overlay,
                gidx, weighted_delta);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_h_demand_overlay,
                gidx, weighted_delta);
            int layer_idx =
                congestion_aware_rsmt_layer_snapshot_index_host(
                    ctx.layer, x, y0);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_layer_h_demand_overlay,
                layer_idx, weighted_delta);
        }
    } else {
        int step = y1 > y0 ? 1 : -1;
        for (int off = 0; off < len; off += stride) {
            int weight = min(stride, len - off);
            int y = step > 0 ? y0 + off : y0 - off - 1;
            double weighted_delta = delta * (double)weight;
            int gidx = rsmt_snapshot_gidx_host(ctx.die, x0, y);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_demand_overlay,
                gidx, weighted_delta);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_v_demand_overlay,
                gidx, weighted_delta);
            int layer_idx =
                congestion_aware_rsmt_layer_snapshot_index_host(
                    ctx.layer, x0, y);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_layer_v_demand_overlay,
                layer_idx, weighted_delta);
        }
    }
}

// Record only the physical-layer demand created by the final skeleton layer
// assignment.  Aggregate/directional demand is already seeded before RSMT
// construction; updating it here would count the same planar wire twice.
//
// Use one unit per traversed GCell edge.  The older sampled-demand helpers use
// a stride weight for topology estimation, which is not a valid track demand:
// one net consumes one track on every edge, not `stride` tracks at one sample.
static void rsmt_snapshot_apply_assigned_layer_segment_delta_host(
    int layer,
    int x0,
    int y0,
    int x1,
    int y1,
    int delta) {
    if (delta == 0 || layer < 0 || layer >= L ||
        (x0 == x1 && y0 == y1) ||
        (x0 != x1 && y0 != y1))
        return;
    if (x0 != x1) {
        int step = x1 > x0 ? 1 : -1;
        int len = abs(x1 - x0);
        for (int off = 0; off < len; ++off) {
            int x = step > 0 ? x0 + off : x0 - off - 1;
            int layer_idx =
                congestion_aware_rsmt_layer_snapshot_index_host(
                    layer, x, y0);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_layer_h_demand_overlay,
                layer_idx, delta);
        }
    } else {
        int step = y1 > y0 ? 1 : -1;
        int len = abs(y1 - y0);
        for (int off = 0; off < len; ++off) {
            int y = step > 0 ? y0 + off : y0 - off - 1;
            int layer_idx =
                congestion_aware_rsmt_layer_snapshot_index_host(
                    layer, x0, y);
            rsmt_snapshot_apply_delta_value_host(
                congestion_aware_rsmt_incremental_layer_v_demand_overlay,
                layer_idx, delta);
        }
    }
}

static void rsmt_snapshot_apply_path_delta_host(
    const CongestionAwareSteinerContext &ctx,
    const vector<int> &path,
    double delta) {
    for (int i = 0; i + 1 < (int)path.size(); ++i) {
        int a = path[i], b = path[i + 1];
        rsmt_snapshot_apply_segment_delta_host(
            ctx,
            XY_KEY_x(a), XY_KEY_y(a),
            XY_KEY_x(b), XY_KEY_y(b),
            delta);
    }
}

static void rsmt_snapshot_apply_topology_graph_delta_host(
    const vector<vector<int>> &graph,
    const CongestionAwareSteinerContext &ctx,
    double delta) {
    if (!rsmt_topology_congestion_scale_available_host(ctx) ||
        graph.empty() ||
        graph.back().empty())
        return;
    int node_count = (int)graph.size() - 1;
    const vector<int> &nodes = graph.back();
    if (node_count <= 0 || (int)nodes.size() != node_count)
        return;
    for (int u = 0; u < node_count; ++u) {
        for (int v : graph[u]) {
            if (v < 0 || v >= node_count || u >= v) continue;
            int a = nodes[u];
            int b = nodes[v];
            int ax = XY_KEY_x(a), ay = XY_KEY_y(a);
            int bx = XY_KEY_x(b), by = XY_KEY_y(b);
            if (ax == bx || ay == by) {
                rsmt_snapshot_apply_segment_delta_host(
                    ctx, ax, ay, bx, by, delta);
                continue;
            }
            vector<int> x_first = {a, XY_KEY(bx, ay), b};
            vector<int> y_first = {a, XY_KEY(ax, by), b};
            double x_cost = rsmt_snapshot_path_cost_host(ctx, x_first, false);
            double y_cost = rsmt_snapshot_path_cost_host(ctx, y_first, false);
            rsmt_snapshot_apply_path_delta_host(
                ctx, y_cost < x_cost ? y_first : x_first, delta);
        }
    }
}

static double rsmt_snapshot_path_cost_host(
    const CongestionAwareSteinerContext &ctx,
    const vector<int> &path,
    bool add_demand) {
    double cost = 0.0;
    for (int i = 0; i + 1 < (int)path.size(); ++i) {
        int a = path[i], b = path[i + 1];
        cost += rsmt_snapshot_segment_cost_host(
            ctx, XY_KEY_x(a), XY_KEY_y(a), XY_KEY_x(b), XY_KEY_y(b),
            add_demand);
    }
    return cost;
}

static void seed_congestion_aware_rsmt_snapshot_from_nets_host(
    const vector<int> &nets2route) {
    rsmt_initial_seed_references.clear();
    if (!ENABLE_CONGESTION_AWARE_RSMT || !three_d_enabled ||
        three_d_layer_to_die == nullptr ||
        congestion_aware_rsmt_capacity_snapshot.empty() ||
        congestion_aware_rsmt_demand_snapshot.empty() ||
        congestion_aware_rsmt_snapshot_die_count <= 0 ||
        congestion_aware_rsmt_snapshot_gcell_y <= 0)
        return;
    congestion_aware_rsmt_seeded_paths = 0;
    int max_die = 0;
    for (int l = 0; l < L; ++l) max_die = max(max_die, three_d_layer_to_die[l]);
    vector<vector<int>> die_terms(max_die + 1);
    constexpr int max_seed_terms_per_die = 16;
    for (int net_id : nets2route) {
        if (net_id < 0 || net_id >= (int)nets.size()) continue;
        const net &n = nets[net_id];
        auto& reference = rsmt_initial_seed_references[&n];
        reference.original_net_id = n.original_net_id;
        reference.input_die = n.input_die;
        reference.driver_pin = n.driver_pin;
        reference.pins = n.pins;
        struct RestoreSeedCapture {
            RsmtOverlayDeltaBuffer* previous;
            ~RestoreSeedCapture() {rsmt_seed_reference_capture = previous;}
        } restore_seed_capture{rsmt_seed_reference_capture};
        rsmt_seed_reference_capture = &reference.removal;
        if (n.pins.size() <= 1) continue;
        for (auto &v : die_terms) v.clear();
        for (int encoded : n.pins) {
            GridCoord gc = IDX_decode(encoded);
            if (gc.l < 0 || gc.l >= L) continue;
            int die = three_d_layer_to_die[gc.l];
            if (die < 0 || die > max_die) continue;
            die_terms[die].push_back(XY_KEY(gc.x, gc.y));
        }
        for (int die = 0; die <= max_die; ++die) {
            auto &terms = die_terms[die];
            sort(terms.begin(), terms.end());
            terms.erase(unique(terms.begin(), terms.end()), terms.end());
            if (terms.size() <= 1) continue;
            vector<int> sampled_terms;
            sampled_terms.reserve(min((int)terms.size(), max_seed_terms_per_die));
            int want = min((int)terms.size(), max_seed_terms_per_die);
            for (int i = 0; i < want; ++i) {
                int idx = want <= 1 ? 0
                    : (int)((long long)i * (long long)(terms.size() - 1) /
                            (long long)(want - 1));
                sampled_terms.push_back(terms[idx]);
            }
            sort(sampled_terms.begin(), sampled_terms.end());
            sampled_terms.erase(unique(sampled_terms.begin(), sampled_terms.end()),
                                sampled_terms.end());
            if (sampled_terms.size() <= 1) continue;
            CongestionAwareSteinerContext ctx;
            ctx.die = die;
            ctx.use_abstract_pressure = true;
            unordered_set<int> compact_terms(sampled_terms.begin(),
                                             sampled_terms.end());
            // Accepted initial-tree proposals own their complete topology.
            // Seed that geometry rather than a different sampled FLUTE after
            // a joint HBT/site commit. Other nets retain the production seed.
            const auto initial_seed = ::f3dgr::td::initialTreeSeeds().find(n.original_net_id);
            vector<vector<int>> compact_graph = initial_seed != ::f3dgr::td::initialTreeSeeds().end()
                ? initial_seed->second
                : (compact_terms.size() <= 3
                    ? my_flute_small_degree(compact_terms)
                    : my_flute(compact_terms));
            int seeded_edges = 0;
            if (!compact_graph.empty() && !compact_graph.back().empty()) {
                int node_count = (int)compact_graph.size() - 1;
                const vector<int> &nodes = compact_graph.back();
                for (int u = 0; u < node_count; ++u) {
                    for (int v : compact_graph[u]) {
                        if (v < 0 || v >= node_count || u >= v) continue;
                        int a = nodes[u];
                        int b = nodes[v];
                        int ax = XY_KEY_x(a), ay = XY_KEY_y(a);
                        int bx = XY_KEY_x(b), by = XY_KEY_y(b);
                        if (ax == bx || ay == by) {
                            rsmt_snapshot_segment_cost_host(
                                ctx, ax, ay, bx, by, true);
                        } else {
                            vector<int> x_first = {a, XY_KEY(bx, ay), b};
                            vector<int> y_first = {a, XY_KEY(ax, by), b};
                            double x_cost =
                                rsmt_snapshot_path_cost_host(ctx, x_first, false);
                            double y_cost =
                                rsmt_snapshot_path_cost_host(ctx, y_first, false);
                            rsmt_snapshot_path_cost_host(
                                ctx, y_cost < x_cost ? y_first : x_first, true);
                        }
                        seeded_edges++;
                    }
                }
            }
            if (seeded_edges > 0) ++reference.removal.reference_count;
            congestion_aware_rsmt_seeded_paths +=
                (unsigned long long)max(0, seeded_edges);
	        }
	    }
	    build_congestion_aware_rsmt_resource_prefix_host();
	    build_congestion_aware_rsmt_overflow_prefix_host();
	}


#endif  // F3DGR_RESOURCES_RSMT_SNAPSHOT_OVERLAY_PART

#if defined(F3DGR_RESOURCES_OPENROAD_WIRE_DEMAND_PART)
// OpenROAD layer edge usage and signed route-pair demand.
static inline unsigned char clamp_route_demand_factor_cpu(int value) {
    return (unsigned char)max(1, min(255, value));
}

static inline unsigned char clamp_route_demand_factor_cpu(double value) {
    if (!std::isfinite(value) || value <= 0.0) return 1;
    return clamp_route_demand_factor_cpu((int)llround(value));
}

static inline unsigned char db_net_layer_edge_cost_cpu(
    int db_net_id,
    int db_layer,
    unsigned char fallback = 1) {
    unsigned char safe_fallback =
        clamp_route_demand_factor_cpu((int)fallback);
    if (db_net_id >= 0 && db_net_id < (int)db::nets.size()) {
        const auto &costs = db::nets[db_net_id].layer_edge_costs;
        if (db_layer >= 0 && db_layer < (int)costs.size())
            return clamp_route_demand_factor_cpu((int)costs[db_layer]);
    }
    return safe_fallback;
}

static inline unsigned char net_layer_edge_cost_cpu(
    int net_id,
    int db_layer,
    unsigned char fallback = 1) {
    unsigned char safe_fallback =
        clamp_route_demand_factor_cpu((int)fallback);
    if (net_id >= 0 && net_id < (int)nets.size()) {
        const auto &costs = nets[net_id].layer_edge_costs;
        if (db_layer >= 0 && db_layer < (int)costs.size())
            return clamp_route_demand_factor_cpu((int)costs[db_layer]);
        int db_net_id = nets[net_id].original_net_id;
        return db_net_layer_edge_cost_cpu(db_net_id, db_layer, safe_fallback);
    }
    return safe_fallback;
}

// FastRoute/OpenROAD's reported GRT congestion counts only same-layer H/V wire
// edge usage, and the usage unit is per-net/per-layer getLayerEdgeCost().  Via
// and HBT transitions are independent resources in F3DGR and must not inherit
// NDR track consumption.
static inline unsigned char route_pair_openroad_demand_factor_cpu(
    int net_id,
    int p0,
    int p1,
    unsigned char fallback = 1) {
    unsigned char safe_fallback =
        clamp_route_demand_factor_cpu((int)fallback);
    if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE)
        return safe_fallback;
    GridCoord c0 = IDX_decode(p0);
    GridCoord c1 = IDX_decode(p1);
    if (c0.l != c1.l)
        return 1;
    if (c0.x == c1.x && c0.y == c1.y)
        return 1;
    if (c0.x != c1.x && c0.y != c1.y)
        return safe_fallback;
    int db_layer = c0.l + 1;
    return net_layer_edge_cost_cpu(net_id, db_layer, safe_fallback);
}

static inline double route_pair_openroad_signed_demand_delta_cpu(
    int net_id,
    int p0,
    int p1,
    double fallback_delta) {
    if (fabs(fallback_delta) <= 1.0e-12)
        return 0.0;
    unsigned char fallback =
        clamp_route_demand_factor_cpu(fabs(fallback_delta));
    double sign = fallback_delta < 0.0 ? -1.0 : 1.0;
    return sign * (double)route_pair_openroad_demand_factor_cpu(
        net_id, p0, p1, fallback);
}

#endif  // F3DGR_RESOURCES_OPENROAD_WIRE_DEMAND_PART

#if defined(F3DGR_RESOURCES_ACE_HISTORY_OBJECTIVES_PART)
// ACE hotspot pressure and routing history objectives.
static inline double ace_hotspot_pressure_value_cpu(
    int idx,
    double cap,
    double dem,
    const AceCongestionSnapshot &ace) {
    dem = max(0.0, dem);
    if (cap <= 0.001) return dem > 0.0 ? 1.0e6 * dem : 0.0;
    double ratio = dem / cap;
    double pressure = 0.0;
    unsigned char cls = 0;
    if (idx >= 0 && idx < (int)ace.edge_class.size()) cls = ace.edge_class[idx];
    const double target_ratio = max(0.50, STAGE3_ACE_TARGET_CONGESTION_RATIO);
    double target_excess = max(0.0, ratio - target_ratio);
    if (cls >= 3)
        pressure += 260.0 * target_excess * target_excess + 130.0 * target_excess + 96.0 * ratio;
    else if (cls >= 2)
        pressure += 72.0 * target_excess * target_excess + 36.0 * target_excess + 24.0 * ratio;
    else if (cls >= 1)
        pressure += 18.0 * target_excess * target_excess + 9.0 * target_excess + 6.0 * ratio;
    auto add_crossing_penalty = [&] (double threshold, double weight) {
        if (threshold <= 1e-12 || ratio <= 0.98 * threshold) return;
        pressure += weight * (ratio - 0.98 * threshold);
    };
    if (cls < 3) add_crossing_penalty(ace.threshold1, 160.0);
    if (cls < 2) add_crossing_penalty(ace.threshold2, 40.0);
    if (cls < 1) add_crossing_penalty(ace.threshold5, 10.0);
    return 100.0 * pressure;
}

static inline double routing_ace_total_overflow_slack_cpu(
    const AceCongestionSnapshot &ace) {
    double excess_percent =
        max(0.0, ace.ace1 - 100.0 * max(0.50, STAGE3_ACE_TARGET_CONGESTION_RATIO));
    double adaptive = min(512.0, 4.0 * excess_percent);
    return max(ROUTING_ACE_TOTAL_OVERFLOW_SLACK, adaptive);
}

static inline double ace_hotspot_delta_cpu(
    vector<pair<int, double>> &deltas,
    const vector<float> &demand_cpu,
    const vector<float> &capacity_cpu,
    const AceCongestionSnapshot &ace) {
    if (deltas.empty()) return 0.0;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    double delta_pressure = 0.0;
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (idx < 0 || idx >= TOTAL_GRID_SIZE || fabs(delta) < 1e-12) continue;
        if (!cache.routable[idx]) continue;
        double before = max(0.0, (double)demand_cpu[idx]);
        double after = max(0.0, before + delta);
        double cap = (double)capacity_cpu[idx];
        delta_pressure += ace_hotspot_pressure_value_cpu(idx, cap, after, ace) -
                          ace_hotspot_pressure_value_cpu(idx, cap, before, ace);
    }
    return delta_pressure;
}

static inline double history_congestion_delta_cpu(
    vector<pair<int, double>> &deltas,
    const vector<float> &history_cpu,
    double weight) {
    if (deltas.empty() || history_cpu.empty() || weight <= 0.0) return 0.0;
    sort(deltas.begin(), deltas.end(), [] (const auto &a, const auto &b) {
        return a.first < b.first;
    });
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    double delta_cost = 0.0;
    for (size_t i = 0; i < deltas.size();) {
        int idx = deltas[i].first;
        double delta = 0.0;
        while (i < deltas.size() && deltas[i].first == idx) {
            delta += deltas[i].second;
            ++i;
        }
        if (idx < 0 || idx >= TOTAL_GRID_SIZE ||
            idx >= (int)history_cpu.size() || fabs(delta) < 1e-12)
            continue;
        if (!cache.routable[idx]) continue;
        double hist = max(0.0, (double)history_cpu[idx]);
        if (hist <= 0.0) continue;
        GridCoord gc = IDX_decode(idx);
        double layer_cost = 1.0;
        if (gc.l + 1 >= 0 && gc.l + 1 < (int)db::unit_length_short_costs.size())
            layer_cost = db::unit_length_short_costs[gc.l + 1];
        delta_cost += delta * hist * layer_cost * weight;
    }
    return delta_cost;
}

#endif  // F3DGR_RESOURCES_ACE_HISTORY_OBJECTIVES_PART

#if defined(F3DGR_RESOURCES_ROUTE_IMPROVEMENT_PART)
// Route improvement metric projection.
static inline InternalEdgeMetricImprovement measure_route_improvement_cpu(
    const InternalEdgeOverflowSnapshot &start,
    vector<float> &demand_cpu,
    const vector<float> &capacity_cpu,
    const vector<int> &route_backup,
    const vector<unsigned char> &route_demand_backup,
    bool rollback_on_worse,
    bool &rolled_back) {
    rolled_back = false;
    rebuild_demand_for_current_3d_flow();
    hostCopy(demand_cpu.data(), demand, sizeof(float) * TOTAL_GRID_SIZE, HOST_COPY_RUNTIME_TO_HOST);
    InternalEdgeOverflowSnapshot finish =
        compute_internal_edge_overflow_snapshot_cpu(demand_cpu, capacity_cpu);
    InternalEdgeMetricImprovement m = internal_edge_improvement_cpu(start, finish);
    if (rollback_on_worse && m.overfull_demand_capacity_percent < -1e-6) {
        restore_route_state_cpu(route_backup, route_demand_backup);
        rolled_back = true;
        return {};
    }
    return m;
}

static inline InternalEdgeMetricImprovement measure_route_improvement_cpu(
    const InternalEdgeOverflowSnapshot &start,
    vector<float> &demand_cpu,
    const vector<float> &capacity_cpu) {
    static const vector<int> empty_route_backup;
    static const vector<unsigned char> empty_route_demand_backup;
    bool ignored = false;
    return measure_route_improvement_cpu(start, demand_cpu, capacity_cpu,
                                       empty_route_backup, empty_route_demand_backup,
                                       false, ignored);
}

#endif  // F3DGR_RESOURCES_ROUTE_IMPROVEMENT_PART

#if defined(F3DGR_RESOURCES_PATH_DELTA_PART)
// Path resource delta construction.
static inline bool build_path_deltas_cpu(
    const vector<int> &path,
    double demand_factor,
    vector<pair<int, double>> &deltas,
    int &hbt_cost,
    int net_id = -1) {
    deltas.clear();
    hbt_cost = 0;
    if (path.size() < 2 || demand_factor <= 0.0) return false;
    for (size_t i = 1; i < path.size(); ++i) {
        int a = path[i - 1], b = path[i];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE || b >= TOTAL_GRID_SIZE) return false;
        GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
        double step_demand = route_pair_openroad_signed_demand_delta_cpu(
            net_id, a, b, demand_factor);
        if (fabs(step_demand) > 1.0e-12 &&
            !add_route_step_deltas_cpu(deltas, a, b, step_demand))
            return false;
        if (ca.l != cb.l)
            hbt_cost += hbtCostIfTraverseDie(ca.l, cb.l) *
                        (int)llround(fabs(step_demand));
    }
    return true;
}

#endif  // F3DGR_RESOURCES_PATH_DELTA_PART
