// maze_rrr 模块：实现片段按旧 aggregate 顺序组织。
// 这里只移动代码边界，不改变搜索顺序、资源语义或提交时机。
// 直接 include 时加载 model.hpp；aggregate 内部由 PART 宏精确选择片段。
#ifndef F3DGR_MAZE_RRR_INTERNAL_INCLUDE
#include "model.hpp"
#endif

#if defined(F3DGR_MAZE_RRR_PART_1)
namespace f3dgr {
namespace routing_objective {

// One currency for complete physical candidates: microns of wire.  Configure
// once before workers start; scales do not change between routing stages.
struct Config {
    bool enabled = false;
    double dbu_per_um = 1000.0;
    double congestion_um = 1.0;
    double via_um = 1.0;
    double hbt_excess_um = 1.0;
    double timing_um_per_ps = 0.0;
    double wns_weight = 1.0;
    double pala_cost_per_um = 1.0;
    double maze_cost_per_um = 1.0;
    double reference_wire_um = 0.0;
};

inline Config& config() {
    static Config value;
    return value;
}

// C1 congestion energy and its analytic demand derivative.  The same
// per-physical-edge function is used for DP prices and complete replacements.
// Wire additions to zero-capacity edges remain a separate feasibility rule.
inline double edgePotential(double capacity, double demand) noexcept {
    if (!std::isfinite(capacity) || !std::isfinite(demand) ||
        capacity < 0.0 || demand < 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    if (capacity <= 0.001)
        return 30000.0 * demand + 3000.0 * demand * demand;
    const double near = std::max(0.0, demand / capacity - 0.82);
    const double over = std::max(0.0, demand / capacity - 1.0);
    const double excess = std::max(0.0, demand - capacity);
    return 0.004 * demand * demand / capacity +
           18.0 * capacity * near * near +
           260.0 * capacity * over * over + 6.0 * excess * excess;
}

inline double edgeGradient(double capacity, double demand) noexcept {
    if (!std::isfinite(capacity) || !std::isfinite(demand) ||
        capacity < 0.0 || demand < 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    if (capacity <= 0.001) return 30000.0 + 6000.0 * demand;
    return 0.008 * demand / capacity +
           36.0 * std::max(0.0, demand / capacity - 0.82) +
           520.0 * std::max(0.0, demand / capacity - 1.0) +
           12.0 * std::max(0.0, demand - capacity);
}

inline double resourceDeltaUm(double capacity, double before,
                              double signed_change) noexcept {
    return config().congestion_um *
        (edgePotential(capacity, before + signed_change) -
         edgePotential(capacity, before));
}

// The current ordinary-via footprint on physical track edges. Published only
// between worker waves; wire demand remains the official wire-only image.
inline std::vector<double>& viaTrackDemand() {
    static std::vector<double> value;
    return value;
}

// HBT use above the free 30% has no finite price in the contest score (the
// FastRoute baseline excess is 0, so any excess scores -inf): an increase of
// the official excess is infeasible; a decrease keeps the finite credit.
// User 10-19 ("超过30%的设一个cost"): MYGR_HBT_SOFT_EXCESS=1 prices an
// increase at hbt_excess_um per HBT above the free 30% (score model: HBT
// weight 10 for one free allowance of excess, the same as WL weight 10 for
// one reference HPWL; app.cpp) instead of forbidding it.
inline bool hbtSoftExcess() noexcept {
    static const bool soft = [] {
        const char* e = std::getenv("MYGR_HBT_SOFT_EXCESS");
        return e != nullptr && std::atoi(e) != 0;
    }();
    return soft;
}
inline double hbtExcessCostUm(double hbt_excess_delta) noexcept {
    if (hbt_excess_delta > 1e-9 && !hbtSoftExcess()) return std::numeric_limits<double>::infinity();
    return config().hbt_excess_um * hbt_excess_delta;
}

inline double candidateCostUm(double wirelength_dbu, double via_count,
                              double resource_um, double timing_ps,
                              double hbt_excess_delta) noexcept {
    const auto& c = config();
    return wirelength_dbu / c.dbu_per_um + c.via_um * via_count +
           resource_um + c.timing_um_per_ps * timing_ps +
           hbtExcessCostUm(hbt_excess_delta);
}

// Merge all additions/removals on each physical edge before applying Phi.
// In particular, a wire replacing an equally sized via shadow has zero
// resource delta; separate marginal sums would invent a cost.
template<class DemandReader, class CapacityReader>
inline double physicalResourceDeltaUm(
    const std::vector<std::pair<int, double>>& wire,
    const std::vector<std::pair<int, double>>& lower_shadow,
    const std::vector<std::pair<int, double>>& upper_shadow,
    DemandReader&& demand, CapacityReader&& capacity) {
    std::vector<std::pair<int, double>> patch = wire;
    patch.insert(patch.end(), lower_shadow.begin(), lower_shadow.end());
    patch.insert(patch.end(), upper_shadow.begin(), upper_shadow.end());
    std::sort(patch.begin(), patch.end());
    double value = 0.0;
    for (std::size_t i = 0; i < patch.size();) {
        const int idx = patch[i].first;
        double delta = 0.0;
        do { delta += patch[i++].second; }
        while (i < patch.size() && patch[i].first == idx);
        if (std::fabs(delta) < 1e-12) continue;
        double before = demand(idx);
        if (before + delta < 0.0 && before + delta >= -1e-5)
            delta = -before; // float demand accumulation tolerance
        value += resourceDeltaUm(capacity(idx), before, delta);
    }
    return value;
}

}  // namespace routing_objective
namespace routing_congestion_potential {

// Exact edge potential used by the expanded-source Maze evaluator.  Keeping
// the formula here gives Pattern and Maze one congestion landscape instead of
// letting a quadratic Pattern proxy drift from the downstream search cost.
inline double mazeEdgeLoss(double capacity,
                           double demand,
                           double scale = 1.0) noexcept {
    if (!std::isfinite(capacity) || !std::isfinite(demand) ||
        !std::isfinite(scale) || capacity < 0.0 || demand < 0.0 ||
        scale <= 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    if (demand == 0.0) return 0.0;
    if (capacity > 0.001) {
        const double ratio = demand / capacity;
        const double near = std::max(0.0, ratio - 0.82);
        const double over = std::max(0.0, ratio - 1.0);
        const double absolute_overflow =
            std::max(0.0, demand - capacity);
        double loss = 0.004 * demand * demand / capacity;
        // ↑ Capacity-sensitive base term (replaces old 0.01*demand).
        //   0.01*d²/c: idle edge (d=2,vc=18) marginal≈0.014 vs near-full
        //   (d=8,vc=12) marginal≈0.071 → 5× gradient.  5× larger than the
        //   original 0.002 so A* can feel congestion even before near/over
        //   terms kick in at ratio>0.82.
        loss += capacity * 18.0 * near * near;
        if (over > 0.0)
            loss += capacity * (260.0 * over * over + 60.0 * over) +
                    6.0 * absolute_overflow * absolute_overflow;
        return std::min(1.0e9, loss * std::max(1.0, scale));
    }
    return std::min(
        1.0e9, 30000.0 * demand + 3000.0 * demand * demand);
}

// U1 (V2_MATH_MODELS U.9 item 5; calibration EXPERIMENTS E27): expected
// detailed-routing DRC markers of one GCell wire edge on the bottom-die
// route layers l = 0..2, which are metal2-4 (route layer l = metal l + 2;
// metal1 is the pin layer; EXPERIMENTS "E27/E28 correction"),
//   markers(u) = b_l * s * softplus((u - u0_l) / s),  u = demand / capacity,
// the C^1 version of the fitted b_l * max(0, u - u0_l) (s = 0.05).  Other
// layers were not calibrated and return 0.  app.cpp sets the two prices from
// MYGR_DRC_PRICE_UM (score value of one marker in um of wire, E27: 324 on
// bp_fe, 292 on bp_be) times each stage's own cost of one um of wire.
struct DrcPotential {
    bool enabled = false;          // MYGR_UNIFIED_COST=1
    double price_um = 300.0;
    double softness = 0.05;
    double knee[3] = {0.62, 0.72, 0.53};
    double slope[3] = {5.31, 0.99, 0.003};
    double maze_per_um = 0.0;      // Maze cost of 1 um of wire
    double pala_per_um = 0.0;      // PALA regularized cost of 1 um of wire
    double maze_per_marker = 0.0;  // price_um * maze_per_um
    double pala_per_marker = 0.0;  // price_um * pala_per_um
    // U1p (V2_MATH_MODELS U.12): pins charged to each route edge by the
    // pin-reserve rule (layer above the pin layer, both edges at the pin's
    // GCell); u' = (demand + pin_beta * pin_load) / capacity in the
    // potential only, never in the overflow constraint.
    double pin_beta = 0.0;         // MYGR_DRC_PIN_BETA, tracks per pin
    std::vector<float> pin_load;
};

inline DrcPotential& drcPotential() {
    static DrcPotential potential;
    return potential;
}

inline double drcMarkers(const DrcPotential& p, int layer, double capacity,
                         double demand) noexcept {
    if (layer < 0 || layer > 2 || !(capacity > 0.001) ||
        !std::isfinite(demand))
        return 0.0;
    const double z =
        (std::max(0.0, demand) / capacity - p.knee[layer]) / p.softness;
    const double softplus = z > 30.0 ? z : std::log1p(std::exp(z));
    return p.slope[layer] * p.softness * softplus;
}

inline double drcPinDemand(const DrcPotential& p, int idx) noexcept {
    return p.pin_beta > 0.0 && idx >= 0 &&
                   idx < static_cast<int>(p.pin_load.size())
               ? p.pin_beta * p.pin_load[idx]
               : 0.0;
}

inline double drcMarkersDelta(const DrcPotential& p, int layer,
                              double capacity, double before,
                              double added) noexcept {
    return drcMarkers(p, layer, capacity, before + added) -
           drcMarkers(p, layer, capacity, before);
}

// MYGR_LA_PINVIA=1 (notes/struct_la_pinvia.md): causal DRT-violation price
// of low-layer metal at pin GCells, active only during physical LA.
//   pin_conflict[IDX(l,x,y)] = pins whose two route layers next to the pin
//   layer (die 0: metal2/metal3; die 1 mirrored) include l, cell (x,y).
//   wire edge (l, a->b):  wire_per_pin[k] * (P(l,a) + P(l,b)) / 2
//   via step (l->l+1, c): via_per_pin   * (P(l,c) + P(l+1,c)) / 2
// k = 0 for the layer next to the pin layer, 1 for the second one.  Prices
// are in the frozen-LA regularized unit (quadratic_energy_delta); off =
// enabled false, every caller unchanged.
struct PinViaPrice {
    bool enabled = false;
    double wire_per_pin[2] = {0.0, 0.0};
    double via_per_pin = 0.0;
    // Regularized unit per um (app.cpp build_la_pinvia_table).  Under
    // MYGR_UNIFIED_COST the comparator ranks J_um (objectiveCostUm) and never
    // reads quadratic_energy_delta, so callers add price / pala_per_um to
    // resource_cost_um instead (notes/investigate/la_pinvia_noop_1027.md).
    double pala_per_um = 1.0;
    std::vector<float> pin_conflict;      // per route cell
    std::vector<signed char> conflict_k;  // per cell: k of that layer, -1 none
};

inline PinViaPrice& pinViaPrice() {
    static PinViaPrice price;
    return price;
}

inline double pinViaConflict(const PinViaPrice& p, int cell) noexcept {
    return cell >= 0 && cell < static_cast<int>(p.pin_conflict.size())
        ? static_cast<double>(p.pin_conflict[(size_t)cell]) : 0.0;
}

inline double pinViaWirePrice(const PinViaPrice& p, int cell_a,
                              int cell_b) noexcept {
    if (!p.enabled) return 0.0;
    const double pa = pinViaConflict(p, cell_a), pb = pinViaConflict(p, cell_b);
    if (pa <= 0.0 && pb <= 0.0) return 0.0;
    const int ka = cell_a >= 0 && cell_a < static_cast<int>(p.conflict_k.size())
        ? p.conflict_k[(size_t)cell_a] : -1;
    const int kb = cell_b >= 0 && cell_b < static_cast<int>(p.conflict_k.size())
        ? p.conflict_k[(size_t)cell_b] : -1;
    const double wa = ka >= 0 ? p.wire_per_pin[ka] : 0.0;
    const double wb = kb >= 0 ? p.wire_per_pin[kb] : 0.0;
    return 0.5 * (wa * pa + wb * pb);
}

inline double pinViaViaPrice(const PinViaPrice& p, int lower_cell,
                             int upper_cell) noexcept {
    if (!p.enabled) return 0.0;
    return p.via_per_pin * 0.5 *
        (pinViaConflict(p, lower_cell) + pinViaConflict(p, upper_cell));
}

}  // namespace routing_congestion_potential
}  // namespace f3dgr

// ---- moved source boundary: maze_rrr/routing_congestion_potential.hpp ----
#include <climits>
#include <cstdio>
#include <iomanip>
#include <iterator>
#include <limits>
#include <fcntl.h>
#include <unistd.h>

#include <cassert>

/// Centralized grid id encode/decode and layer bounds (host-only; no accelerator overhead).
/// Semantics: encoded = z * (X*Y) + pos2D with pos2D = x*Y + y, same as routedb::IDX(z,x,y).
/// Pass z_max_exclusive = db::L when z follows cap / .net metal index; pass routedb::L when z must be a internal route layer for IDX.
namespace layer_index {

struct DecodedGrid3D {
    int z;
    int x;
    int y;
    int pos2D;
};

struct HeteroGridView {
    const int* layer_x = nullptr;
    const int* layer_y = nullptr;
    const int* layer_offset = nullptr;
    int layer_count = 0;
    int canonical_y = 0;
};

inline constexpr bool is_valid_cap_layer(int z, int L_cap) noexcept {
    return L_cap > 0 && z >= 0 && z < L_cap;
}

inline constexpr bool is_valid_route_layer(int l, int L_route) noexcept {
    return L_route > 0 && l >= 0 && l < L_route;
}

inline constexpr bool is_valid_pos2D(int pos2D, int X, int Y) noexcept {
    return X > 0 && Y > 0 && pos2D >= 0 && pos2D < X * Y;
}

inline constexpr int encode_node(int z, int pos2D, int X, int Y) noexcept {
    return z * (X * Y) + pos2D;
}

inline int encode_node(const HeteroGridView& grid, int z, int x, int y) noexcept {
    return grid.layer_offset[z] + x * grid.layer_y[z] + y;
}

inline int canonical_pos2D(const HeteroGridView& grid, int x, int y) noexcept {
    return x * grid.canonical_y + y;
}

inline DecodedGrid3D decode_node(int encoded, int X, int Y) noexcept {
    const int xy = X * Y;
    DecodedGrid3D d{};
    d.pos2D = encoded % xy;
    d.z = encoded / xy;
    d.x = (encoded / Y) % X;
    d.y = encoded % Y;
    return d;
}

inline DecodedGrid3D decode_node(const HeteroGridView& grid, int encoded) noexcept {
    int lo = 0, hi = grid.layer_count - 1;
    while (lo < hi) {
        int mid = (lo + hi + 1) / 2;
        if (grid.layer_offset[mid] <= encoded) lo = mid;
        else hi = mid - 1;
    }
    const int local = encoded - grid.layer_offset[lo];
    DecodedGrid3D d{};
    d.z = lo;
    d.x = local / grid.layer_y[lo];
    d.y = local % grid.layer_y[lo];
    d.pos2D = canonical_pos2D(grid, d.x, d.y);
    return d;
}

inline bool encoded_matches_decode_roundtrip(int encoded, int X, int Y) noexcept {
    if (X <= 0 || Y <= 0) return false;
    const DecodedGrid3D d = decode_node(encoded, X, Y);
    return encode_node(d.z, d.pos2D, X, Y) == encoded;
}

inline bool encoded_matches_decode_roundtrip(int encoded, const HeteroGridView& grid) noexcept {
    if (grid.layer_count <= 0 || grid.layer_x == nullptr || grid.layer_y == nullptr || grid.layer_offset == nullptr || grid.canonical_y <= 0) return false;
    if (encoded < 0 || encoded >= grid.layer_offset[grid.layer_count]) return false;
    const DecodedGrid3D d = decode_node(grid, encoded);
    if (d.z < 0 || d.z >= grid.layer_count) return false;
    if (d.x < 0 || d.x >= grid.layer_x[d.z] || d.y < 0 || d.y >= grid.layer_y[d.z]) return false;
    return encode_node(grid, d.z, d.x, d.y) == encoded;
}

/// Debug-only: z in [0, z_max_exclusive), in-bounds x,y, pos2D, and encode/decode round-trip.
/// @param z_max_exclusive  Use db::L for cap/.net scale; use routedb::L when z must satisfy IDX(l,*,*) with l < L_route.
inline void assert_valid_encoded(int encoded, int X, int Y, int z_max_exclusive, const char* context = nullptr) {
#ifndef NDEBUG
    (void)context;
    assert(X > 0 && Y > 0 && z_max_exclusive > 0);
    assert(encoded >= 0);
    assert(encoded_matches_decode_roundtrip(encoded, X, Y));
    const DecodedGrid3D d = decode_node(encoded, X, Y);
    assert(d.z >= 0 && d.z < z_max_exclusive);
    assert(is_valid_pos2D(d.pos2D, X, Y));
    assert(d.x >= 0 && d.x < X && d.y >= 0 && d.y < Y);
#else
    (void)encoded;
    (void)X;
    (void)Y;
    (void)z_max_exclusive;
    (void)context;
#endif
}

inline void assert_valid_encoded(int encoded, const HeteroGridView& grid, const char* context = nullptr) {
#ifndef NDEBUG
    (void)context;
    assert(encoded_matches_decode_roundtrip(encoded, grid));
#else
    (void)encoded;
    (void)grid;
    (void)context;
#endif
}

/// l is internal route layer index route_l for vcost/demand IDX(l,x,y).
inline void assert_route_layer_for_idx(int l, int L_route, const char* context) {
#ifndef NDEBUG
    (void)context;
    assert(is_valid_route_layer(l, L_route));
#else
    (void)l;
    (void)L_route;
    (void)context;
#endif
}

} // namespace layer_index
#endif  // F3DGR_MAZE_RRR_PART_1

#if defined(F3DGR_MAZE_RRR_PART_2)
// ---- moved source boundary: maze_rrr/negotiated_routing_state.hpp ----

namespace f3dgr {

// Production demand arrays are float-backed.  Keep their common transaction
// tolerance in this low-level routing contract so both shared demand helpers
// and the higher-level atomic transaction layer use one definition.
inline constexpr double kRoutingFloatDemandTolerance = 1.0e-6;

enum class RoutingCandidateKind : std::uint8_t {
    SegmentReplacement = 0,
    SubtreeReplacement = 1,
    HbtPairAdd = 2,
    HbtPairMove = 3,
    HbtPairRemove = 4,
    CyclePrune = 5,
    TerminalLeafCollapse = 6,
};

// Stable identity for a routing transaction.  Every field that can distinguish
// two legal edits participates in the final tie-break, so candidate evaluation
// may run in parallel without making selection depend on completion order.
struct RoutingCandidateId {
    int original_net_id = -1;
    int net_id = -1;
    int subnet_id = -1;
    RoutingCandidateKind kind = RoutingCandidateKind::SegmentReplacement;
    std::vector<int> replaced_route_slots;
    std::vector<int> replaced_edge_ids;
    std::vector<std::pair<int, int>> new_route_pairs;

    void canonicalize() {
        std::sort(replaced_route_slots.begin(), replaced_route_slots.end());
        replaced_route_slots.erase(
            std::unique(replaced_route_slots.begin(),
                        replaced_route_slots.end()),
            replaced_route_slots.end());
        std::sort(replaced_edge_ids.begin(), replaced_edge_ids.end());
        replaced_edge_ids.erase(
            std::unique(replaced_edge_ids.begin(), replaced_edge_ids.end()),
            replaced_edge_ids.end());
        for (auto& pair : new_route_pairs) {
            if (pair.second < pair.first) std::swap(pair.first, pair.second);
        }
        std::sort(new_route_pairs.begin(), new_route_pairs.end());
        new_route_pairs.erase(
            std::unique(new_route_pairs.begin(), new_route_pairs.end()),
            new_route_pairs.end());
    }

    friend bool operator<(const RoutingCandidateId& lhs,
                          const RoutingCandidateId& rhs) {
        return std::tie(lhs.original_net_id, lhs.net_id, lhs.subnet_id,
                        lhs.kind, lhs.replaced_route_slots,
                        lhs.replaced_edge_ids,
                        lhs.new_route_pairs) <
               std::tie(rhs.original_net_id, rhs.net_id, rhs.subnet_id,
                        rhs.kind, rhs.replaced_route_slots,
                        rhs.replaced_edge_ids,
                        rhs.new_route_pairs);
    }

    friend bool operator==(const RoutingCandidateId& lhs,
                           const RoutingCandidateId& rhs) {
        return !(lhs < rhs) && !(rhs < lhs);
    }
};

inline std::uint64_t appendRoutingStableHashWord(
    std::uint64_t hash,
    std::uint64_t word) {
    // FNV-1a over an explicit little-endian word representation.  It is used
    // only as a replay diagnostic, not as an unordered-container hash.
    for (int byte = 0; byte < 8; ++byte) {
        hash ^= (word >> (8 * byte)) & 0xffULL;
        hash *= 1099511628211ULL;
    }
    return hash;
}

inline std::uint64_t appendRoutingCandidateIdHash(
    std::uint64_t hash,
    RoutingCandidateId id) {
    id.canonicalize();
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint32_t>(id.original_net_id));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint32_t>(id.net_id));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint32_t>(id.subnet_id));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint8_t>(id.kind));
    hash = appendRoutingStableHashWord(hash, id.replaced_route_slots.size());
    for (int slot : id.replaced_route_slots)
        hash = appendRoutingStableHashWord(
            hash, static_cast<std::uint32_t>(slot));
    hash = appendRoutingStableHashWord(hash, id.replaced_edge_ids.size());
    for (int edge : id.replaced_edge_ids)
        hash = appendRoutingStableHashWord(
            hash, static_cast<std::uint32_t>(edge));
    hash = appendRoutingStableHashWord(hash, id.new_route_pairs.size());
    for (const auto& pair : id.new_route_pairs) {
        hash = appendRoutingStableHashWord(
            hash, static_cast<std::uint32_t>(pair.first));
        hash = appendRoutingStableHashWord(
            hash, static_cast<std::uint32_t>(pair.second));
    }
    return hash;
}

enum class RoutingResourceKind : std::uint8_t {
    Wire = 0,
    OrdinaryVia = 1,
    Hbt = 2,
    Corridor = 3,
};

struct RoutingResourceKey {
    RoutingResourceKind kind = RoutingResourceKind::Wire;
    int index = -1;

    friend bool operator<(const RoutingResourceKey& lhs,
                          const RoutingResourceKey& rhs) {
        return std::tie(lhs.kind, lhs.index) <
               std::tie(rhs.kind, rhs.index);
    }

    friend bool operator==(const RoutingResourceKey& lhs,
                           const RoutingResourceKey& rhs) {
        return lhs.kind == rhs.kind && lhs.index == rhs.index;
    }
};

struct RoutingCapacityDelta {
    RoutingResourceKey key;
    double before = 0.0;
    double capacity = std::numeric_limits<double>::infinity();
    double delta = 0.0;
    // Some resources (ordinary-via cut/enclosure pressure in the current
    // contest input) or congestion prices (wire/corridor) are soft.  They
    // participate in deterministic ranking and aggregate quality validation,
    // but cannot be treated as routing-legality limits.  Authoritative HBT
    // capacity keeps the default hard constraint.
    bool hard_constraint = true;
    // Every edit in one batch must be measured from the same authoritative
    // snapshot.  Canonicalization records disagreement instead of silently
    // choosing a value that could relax the lower-bound check.
    bool snapshot_consistent = true;
};

enum class RoutingExclusiveWriteKind : std::uint8_t {
    OriginalNet = 1,
    Net = 2,
    RouteSlot = 3,
    CanonicalEdge = 4,
    WireDemand = 5,
    HbtDemand = 6,
    OrdinaryViaDemand = 7,
};

inline std::uint64_t routingExclusiveWriteKey(
    RoutingExclusiveWriteKind kind,
    std::uint64_t value) {
    // Reserve the high byte for the namespace and retain 56 bits for the
    // stable object identity.
    return (static_cast<std::uint64_t>(kind) << 56) |
           (value & 0x00ffffffffffffffULL);
}

inline std::uint64_t routingRouteSlotWriteKey(int net_id, int route_slot) {
    const std::uint64_t net = static_cast<std::uint32_t>(net_id);
    const std::uint64_t slot = static_cast<std::uint32_t>(route_slot);
    return routingExclusiveWriteKey(
        RoutingExclusiveWriteKind::RouteSlot,
        ((net & 0x0fffffffULL) << 28) | (slot & 0x0fffffffULL));
}

struct RoutingCandidateScore {
    // Lower is better.  Values are quantized before comparison to keep tiny
    // floating-point noise from changing a deterministic batch decision.
    RoutingCandidateRankingMode mode =
        RoutingCandidateRankingMode::PhysicalMazeTofFirst;
    std::int64_t primary = 0;
    std::int64_t progress = 0;
    std::int64_t max_ratio = 0;
    std::int64_t max_pressure = 0;
    std::int64_t overflow = 0;
    std::int64_t overflow_percent = 0;
    std::int64_t ace = 0;
    std::int64_t wire = 0;
    std::int64_t history = 0;
    std::int64_t hbt_official = 0;
    std::int64_t via = 0;
    std::int64_t hbt = 0;

    friend bool operator<(const RoutingCandidateScore& lhs,
                          const RoutingCandidateScore& rhs) {
        if (lhs.primary != rhs.primary) return lhs.primary < rhs.primary;
        if (lhs.mode != rhs.mode)
            return static_cast<int>(lhs.mode) < static_cast<int>(rhs.mode);
        if (lhs.mode == RoutingCandidateRankingMode::PhysicalMazeTofFirst) {
            return std::tie(lhs.overflow, lhs.ace, lhs.wire,
                            lhs.hbt_official, lhs.via, lhs.hbt,
                            lhs.progress, lhs.max_ratio, lhs.max_pressure,
                            lhs.overflow_percent, lhs.history) <
                   std::tie(rhs.overflow, rhs.ace, rhs.wire,
                            rhs.hbt_official, rhs.via, rhs.hbt,
                            rhs.progress, rhs.max_ratio, rhs.max_pressure,
                            rhs.overflow_percent, rhs.history);
        }
        return std::tie(lhs.progress, lhs.max_ratio, lhs.max_pressure,
                        lhs.ace, lhs.overflow_percent, lhs.overflow,
                        lhs.wire, lhs.history, lhs.hbt_official, lhs.via,
                        lhs.hbt) <
               std::tie(rhs.progress, rhs.max_ratio, rhs.max_pressure,
                        rhs.ace, rhs.overflow_percent, rhs.overflow,
                        rhs.wire, rhs.history, rhs.hbt_official, rhs.via,
                        rhs.hbt);
    }
};

inline RoutingCandidateScore routingCandidateScoreFromRankingKey(
    const RoutingCandidateRankingKey& key) {
    RoutingCandidateScore score;
    score.mode = key.mode;
    score.primary = key.intent_priority;
    score.progress = key.progress_priority;
    score.max_ratio = key.max_ratio;
    score.max_pressure = key.max_pressure;
    score.ace = key.ace;
    score.overflow_percent = key.overflow_percent;
    score.overflow = key.overflow;
    score.wire = key.wire;
    score.history = key.history;
    score.hbt_official = key.hbt_official;
    score.via = key.via;
    score.hbt = key.hbt;
    return score;
}

inline bool routingCandidateScoreMatchesRankingKey(
    const RoutingCandidateScore& score,
    const RoutingCandidateRankingKey& key) {
    return score.mode == key.mode &&
           score.primary == key.intent_priority &&
           score.progress == key.progress_priority &&
           score.max_ratio == key.max_ratio &&
           score.max_pressure == key.max_pressure &&
           score.ace == key.ace &&
           score.overflow_percent == key.overflow_percent &&
           score.overflow == key.overflow &&
           score.wire == key.wire &&
           score.history == key.history &&
           score.hbt_official == key.hbt_official &&
           score.via == key.via &&
           score.hbt == key.hbt;
}

inline std::uint64_t appendRoutingCandidateScoreHash(
    std::uint64_t hash,
    const RoutingCandidateScore& score) {
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.mode));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.primary));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.progress));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.max_ratio));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.max_pressure));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.overflow));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.overflow_percent));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.ace));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.wire));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.history));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.hbt_official));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.via));
    hash = appendRoutingStableHashWord(
        hash, static_cast<std::uint64_t>(score.hbt));
    return hash;
}

inline std::int64_t quantizeCandidateMetric(double value,
                                            double scale = 1.0e6) {
    if (!std::isfinite(value)) {
        return value < 0.0 ? std::numeric_limits<std::int64_t>::min()
                           : std::numeric_limits<std::int64_t>::max();
    }
    const long double scaled =
        static_cast<long double>(value) * static_cast<long double>(scale);
    const long double lo = static_cast<long double>(
        std::numeric_limits<std::int64_t>::min() + 1);
    const long double hi = static_cast<long double>(
        std::numeric_limits<std::int64_t>::max() - 1);
    if (scaled <= lo) return std::numeric_limits<std::int64_t>::min() + 1;
    if (scaled >= hi) return std::numeric_limits<std::int64_t>::max() - 1;
    return static_cast<std::int64_t>(std::llround(scaled));
}

struct RoutingCandidatePatch {
    RoutingCandidateId id;
    RoutingCandidateScore score;
    // Exclusive keys describe state that cannot be written by two candidates
    // in one batch: original net, route slot, canonical edge, etc.  Capacity
    // resources are deliberately separate; sharing a resource is legal while
    // aggregate residual capacity remains non-negative.
    std::vector<std::uint64_t> exclusive_write_keys;
    std::vector<RoutingCapacityDelta> capacity_deltas;
    int hbt_unit_delta = 0;

    void canonicalize() {
        id.canonicalize();
        std::sort(exclusive_write_keys.begin(), exclusive_write_keys.end());
        exclusive_write_keys.erase(
            std::unique(exclusive_write_keys.begin(),
                        exclusive_write_keys.end()),
            exclusive_write_keys.end());

        std::sort(capacity_deltas.begin(), capacity_deltas.end(),
                  [](const RoutingCapacityDelta& lhs,
                     const RoutingCapacityDelta& rhs) {
                      return lhs.key < rhs.key;
                  });
        std::vector<RoutingCapacityDelta> merged;
        for (const auto& edit : capacity_deltas) {
            if (!merged.empty() && merged.back().key == edit.key) {
                const bool same_before =
                    (std::isinf(merged.back().before) &&
                     merged.back().before == edit.before) ||
                    std::abs(merged.back().before - edit.before) <= 1.0e-9;
                const bool same_capacity =
                    (std::isinf(merged.back().capacity) &&
                     merged.back().capacity == edit.capacity) ||
                    std::abs(merged.back().capacity - edit.capacity) <= 1.0e-9;
                merged.back().snapshot_consistent =
                    merged.back().snapshot_consistent &&
                    edit.snapshot_consistent && same_before && same_capacity;
                merged.back().delta += edit.delta;
                // All candidates must observe the same snapshot.  Retaining
                // the stricter values makes disagreement fail closed.
                merged.back().before = std::max(merged.back().before,
                                                edit.before);
                merged.back().capacity = std::min(merged.back().capacity,
                                                  edit.capacity);
                merged.back().hard_constraint =
                    merged.back().hard_constraint || edit.hard_constraint;
            } else {
                merged.push_back(edit);
            }
        }
        capacity_deltas = std::move(merged);
    }
};

// A malformed resource edit must never participate in a shared snapshot.  In
// particular, NaN deltas and negative/unknown indices cannot be repaired by
// canonicalization: letting them enter buildRoutingResourceSnapshots() would
// either poison every candidate sharing that key or, worse, disappear from a
// caller's typed patch while remaining in its objective ledger.
inline bool routingCandidatePatchResourceImageValid(
    const RoutingCandidatePatch& candidate) {
    for (const RoutingCapacityDelta& edit : candidate.capacity_deltas) {
        const unsigned kind = static_cast<unsigned>(edit.key.kind);
        const bool capacity_valid =
            (std::isfinite(edit.capacity) && edit.capacity >= 0.0) ||
            (std::isinf(edit.capacity) && edit.capacity > 0.0);
        if (kind > static_cast<unsigned>(RoutingResourceKind::Corridor) ||
            edit.key.index < 0 || !edit.snapshot_consistent ||
            !std::isfinite(edit.before) || edit.before < 0.0 ||
            !capacity_valid || !std::isfinite(edit.delta))
            return false;
    }
    return true;
}

// The graph is represented through a deterministic resource-to-candidate
// inverted index and materialized adjacency.  It avoids an O(N^2) comparison
// while remaining explicit and testable.
struct RoutingCandidateConflictGraph {
    std::vector<std::vector<int>> adjacency;

    bool conflicts(int lhs, int rhs) const {
        if (lhs < 0 || rhs < 0 || lhs >= static_cast<int>(adjacency.size()) ||
            rhs >= static_cast<int>(adjacency.size())) {
            return true;
        }
        const auto& neighbors = adjacency[lhs];
        return std::binary_search(neighbors.begin(), neighbors.end(), rhs);
    }
};

inline RoutingCandidateConflictGraph buildRoutingCandidateConflictGraph(
    const std::vector<RoutingCandidatePatch>& candidates) {
    RoutingCandidateConflictGraph graph;
    graph.adjacency.resize(candidates.size());
    std::map<std::uint64_t, std::vector<int>> writers;
    for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
        for (std::uint64_t key : candidates[i].exclusive_write_keys) {
            writers[key].push_back(i);
        }
    }
    for (auto& entry : writers) {
        auto& ids = entry.second;
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        for (int i = 0; i < static_cast<int>(ids.size()); ++i) {
            for (int j = i + 1; j < static_cast<int>(ids.size()); ++j) {
                graph.adjacency[ids[i]].push_back(ids[j]);
                graph.adjacency[ids[j]].push_back(ids[i]);
            }
        }
    }
    for (auto& neighbors : graph.adjacency) {
        std::sort(neighbors.begin(), neighbors.end());
        neighbors.erase(std::unique(neighbors.begin(), neighbors.end()),
                        neighbors.end());
    }
    return graph;
}

struct RoutingBatchSelectionPolicy {
    int max_selected = std::numeric_limits<int>::max();
    int hbt_units_before = 0;
    int hbt_units_capacity = std::numeric_limits<int>::max();
    double capacity_tolerance = 1.0e-9;
};

// Build the exact signed after-image consumed by routing quality metrics.
// old_delta is already negative (rip-up/release); new_delta is positive.
// Deliberately retain duplicate resource indices here: the authoritative
// metric helpers aggregate them once, after the two halves are combined.
inline std::vector<std::pair<int, double>> combineSignedRoutingDeltas(
    const std::vector<std::pair<int, double>>& old_delta,
    const std::vector<std::pair<int, double>>& new_delta) {
    std::vector<std::pair<int, double>> combined;
    combined.reserve(old_delta.size() + new_delta.size());
    combined.insert(combined.end(), old_delta.begin(), old_delta.end());
    combined.insert(combined.end(), new_delta.begin(), new_delta.end());
    return combined;
}

// Some authoritative metric evaluators canonicalize a sparse patch by
// sorting it in place.  A routing journal is also a rollback stack, so handing
// that journal directly to such an evaluator can move the just-appended suffix
// and make resize(old_size) remove the wrong edit.  Production and tests use
// this shared adapter to make the const-input contract structural rather than
// relying on every caller to remember a private copy.
template <typename DeltaEntry, typename Evaluator>
inline auto evaluateRoutingPatchOnPrivateCopy(
    const std::vector<DeltaEntry>& journal,
    Evaluator&& evaluator)
    -> decltype(std::forward<Evaluator>(evaluator)(
        std::declval<std::vector<DeltaEntry>&>())) {
    std::vector<DeltaEntry> working_patch = journal;
    return std::forward<Evaluator>(evaluator)(working_patch);
}

struct PairedHbtFrontQuota {
    int zero_hbt = 0;
    int two_hbt = 0;
};

// Split the bounded paired-HBT front fairly between first-time 0->2 moves and
// existing-pair 2->2/2->0 moves.  When both classes exist and the front can
// hold at least two candidates, each class is guaranteed one slot.  Remaining
// slots are divided deterministically and then filled from whichever class
// still has candidates.
inline PairedHbtFrontQuota deterministicPairedHbtFrontQuota(
    int zero_hbt_count,
    int two_hbt_count,
    int front_limit) {
    PairedHbtFrontQuota out;
    const int zero_available = std::max(0, zero_hbt_count);
    const int two_available = std::max(0, two_hbt_count);
    int remaining = std::min(
        std::max(0, front_limit), zero_available + two_available);
    if (remaining == 0) return out;

    if (zero_available > 0 && two_available > 0 && remaining >= 2) {
        out.zero_hbt = 1;
        out.two_hbt = 1;
        remaining -= 2;
    }

    while (remaining > 0) {
        const bool zero_has_room = out.zero_hbt < zero_available;
        const bool two_has_room = out.two_hbt < two_available;
        if (!zero_has_room && !two_has_room) break;
        if (zero_has_room &&
            (!two_has_room || out.zero_hbt <= out.two_hbt)) {
            ++out.zero_hbt;
        } else {
            ++out.two_hbt;
        }
        --remaining;
    }
    return out;
}

// Every exactly evaluated option remains in the allocation domain, but one
// Maze micro-round still has a bounded transaction width.  This is not a top-K
// candidate filter: the authoritative marginal scan visits the complete
// deterministic order and this value limits only how many retained edits may
// be published before the route state is rebuilt.
inline int routingMicroRoundCommitLimit(
    int accept_limit,
    int accepted,
    std::size_t option_count) {
    if (accept_limit <= accepted || option_count == 0) return 0;
    const long long remaining_signed =
        static_cast<long long>(accept_limit) -
        static_cast<long long>(accepted);
    const std::size_t remaining = static_cast<std::size_t>(
        std::min<long long>(remaining_signed,
                            std::numeric_limits<int>::max()));
    const std::size_t representable = std::min(
        option_count,
        static_cast<std::size_t>(std::numeric_limits<int>::max()));
    return static_cast<int>(std::min(remaining, representable));
}

struct RoutingBatchSelection {
    std::vector<int> selected_indices;
    std::size_t ordered_candidate_count = 0;
    std::uint64_t ordered_candidate_hash = 1469598103934665603ULL;
    std::uint64_t ordered_score_hash = 1469598103934665603ULL;
    std::uint64_t selected_candidate_hash = 1469598103934665603ULL;
    std::uint64_t selected_score_hash = 1469598103934665603ULL;
    int rejected_conflict = 0;
    int rejected_capacity = 0;
    int rejected_hbt_budget = 0;
    std::array<int, 4> rejected_capacity_by_kind{{0, 0, 0, 0}};
    enum class CandidateDecision : std::uint8_t {
        Pending = 0,
        Selected,
        Conflict,
        HardResource,
        HbtBudget,
        SelectionLimit,
    };
    std::vector<CandidateDecision> decision_by_candidate;
    std::vector<std::uint8_t> rejected_resource_mask_by_candidate;
};

// Deterministic quality order is a separate contract from resource allocation.
// Production callers that own an exact sequential objective marginal must scan
// this complete order directly.  Feeding them a resource-greedy selected
// subsequence first would let a candidate that is later rejected for quality
// create fictional conflicts or consume HBT capacity.
struct RoutingCandidateOrder {
    std::vector<int> ordered_indices;
    std::size_t ordered_candidate_count = 0;
    std::uint64_t ordered_candidate_hash = 1469598103934665603ULL;
    std::uint64_t ordered_score_hash = 1469598103934665603ULL;
};

inline RoutingCandidateOrder orderDeterministicRoutingCandidates(
    std::vector<RoutingCandidatePatch> candidates) {
    for (auto& candidate : candidates) candidate.canonicalize();

    RoutingCandidateOrder out;
    out.ordered_indices.resize(candidates.size());
    for (int i = 0; i < static_cast<int>(out.ordered_indices.size()); ++i)
        out.ordered_indices[i] = i;
    std::sort(out.ordered_indices.begin(), out.ordered_indices.end(),
              [&](int lhs, int rhs) {
                  if (candidates[lhs].score < candidates[rhs].score)
                      return true;
                  if (candidates[rhs].score < candidates[lhs].score)
                      return false;
                  return candidates[lhs].id < candidates[rhs].id;
              });

    out.ordered_candidate_count = out.ordered_indices.size();
    for (int candidate_index : out.ordered_indices) {
        out.ordered_candidate_hash = appendRoutingCandidateIdHash(
            out.ordered_candidate_hash, candidates[candidate_index].id);
        out.ordered_score_hash = appendRoutingCandidateScoreHash(
            out.ordered_score_hash, candidates[candidate_index].score);
    }
    return out;
}

// A quality guard may accept several prefixes of one deterministic batch.
// Acceptance alone is not an optimization rule: retain the accepted prefix
// with the best complete stage ranking key.  An exact key tie keeps the shorter
// transaction so a numerically indistinguishable edit cannot add needless
// writes.  The hashes describe the chosen prefix, rather than the selector's
// full pre-quality batch, and are replay diagnostics only.
struct RoutingBestAcceptedPrefix {
    bool found = false;
    std::size_t prefix_size = 0;
    RoutingCandidateDecision decision;
    std::uint64_t candidate_hash = 1469598103934665603ULL;
    std::uint64_t score_hash = 1469598103934665603ULL;
};

inline bool considerRoutingCandidatePrefix(
    RoutingBestAcceptedPrefix& best,
    std::size_t prefix_size,
    const RoutingCandidateDecision& decision,
    std::uint64_t candidate_hash,
    std::uint64_t score_hash) {
    if (prefix_size == 0 || !decision.accepted) return false;
    const bool better_key = !best.found ||
        decision.ranking_key < best.decision.ranking_key;
    const bool equal_key = best.found &&
        decision.ranking_key == best.decision.ranking_key;
    if (!better_key && !(equal_key && prefix_size < best.prefix_size))
        return false;
    best.found = true;
    best.prefix_size = prefix_size;
    best.decision = decision;
    best.candidate_hash = candidate_hash;
    best.score_hash = score_hash;
    return true;
}

struct RoutingBatchValidation {
    bool feasible = true;
    int invalid_index = 0;
    int rejected_conflict = 0;
    int rejected_capacity = 0;
    int rejected_hbt_budget = 0;
    std::array<int, 4> rejected_capacity_by_kind{{0, 0, 0, 0}};
};

// The publish half of a two-phase batch writes only prebuilt, disjoint net
// slices.  Keeping this contract independent of the router database makes the
// race-freedom check cheap enough to run immediately before every publish.
struct RoutingRouteSlicePublishSpan {
    int net_id = -1;
    std::size_t begin = 0;
    std::size_t size = 0;
};

struct RoutingRouteSlicePublishValidation {
    bool feasible = true;
    int invalid_range = 0;
    int duplicate_net = 0;
    int overlapping_range = 0;
};

inline RoutingRouteSlicePublishValidation
validateRoutingRouteSlicePublishSpans(
    const std::vector<RoutingRouteSlicePublishSpan>& spans,
    std::size_t total_size) {
    RoutingRouteSlicePublishValidation out;
    std::vector<RoutingRouteSlicePublishSpan> valid;
    valid.reserve(spans.size());
    std::set<int> net_ids;
    for (const auto& span : spans) {
        const bool valid_range =
            span.net_id >= 0 && span.size > 0 && span.begin <= total_size &&
            span.size <= total_size - span.begin;
        if (!valid_range) {
            out.feasible = false;
            ++out.invalid_range;
            continue;
        }
        if (!net_ids.insert(span.net_id).second) {
            out.feasible = false;
            ++out.duplicate_net;
        }
        valid.push_back(span);
    }
    std::sort(valid.begin(), valid.end(), [](const auto& lhs,
                                             const auto& rhs) {
        return std::tie(lhs.begin, lhs.size, lhs.net_id) <
               std::tie(rhs.begin, rhs.size, rhs.net_id);
    });
    for (std::size_t i = 1; i < valid.size(); ++i) {
        const std::size_t previous_end =
            valid[i - 1].begin + valid[i - 1].size;
        if (valid[i].begin < previous_end) {
            out.feasible = false;
            ++out.overlapping_range;
        }
    }
    return out;
}

struct RoutingResourceSnapshot {
    double before = 0.0;
    double capacity = std::numeric_limits<double>::infinity();
    bool consistent = true;
};

inline std::map<RoutingResourceKey, RoutingResourceSnapshot>
buildRoutingResourceSnapshots(
    const std::vector<RoutingCandidatePatch>& candidates) {
    std::map<RoutingResourceKey, RoutingResourceSnapshot> snapshots;
    std::set<RoutingResourceKey> initialized;
    for (const auto& candidate : candidates) {
        // Invalid candidates fail individually.  They must not poison the
        // authoritative snapshot used to judge otherwise valid candidates.
        if (!routingCandidatePatchResourceImageValid(candidate)) continue;
        for (const auto& edit : candidate.capacity_deltas) {
            auto& snapshot = snapshots[edit.key];
            if (initialized.insert(edit.key).second) {
                snapshot.before = edit.before;
                snapshot.capacity = edit.capacity;
                snapshot.consistent = edit.snapshot_consistent;
            } else {
                const bool same_before =
                    (std::isinf(snapshot.before) &&
                     snapshot.before == edit.before) ||
                    std::abs(snapshot.before - edit.before) <= 1.0e-9;
                const bool same_capacity =
                    (std::isinf(snapshot.capacity) &&
                     snapshot.capacity == edit.capacity) ||
                    std::abs(snapshot.capacity - edit.capacity) <= 1.0e-9;
                snapshot.consistent = snapshot.consistent &&
                    edit.snapshot_consistent && same_before && same_capacity;
                // A production batch is evaluated from one authoritative
                // snapshot.  If callers disagree, retain the stricter state so
                // selection fails closed instead of depending on input order.
                snapshot.before = std::max(snapshot.before, edit.before);
                snapshot.capacity = std::min(snapshot.capacity, edit.capacity);
            }
        }
    }
    return snapshots;
}

// Estimate the TOF interaction that is invisible when every candidate is
// evaluated against the same frozen snapshot.  Shared positive wire edits may
// independently fit in residual capacity but overflow after they are combined.
// The extra aggregate overflow (beyond the sum of the individual effects) is
// apportioned to the positive consumers of that edge.  This is an ordering
// estimate only: publication still recomputes exact signed marginal TOF after
// every retained candidate.
inline std::vector<double> routingBatchContentionAdjustedTof(
    std::vector<RoutingCandidatePatch> candidates,
    const std::vector<double>& individual_tof_delta) {
    std::vector<double> adjusted(
        candidates.size(), std::numeric_limits<double>::infinity());
    if (candidates.size() != individual_tof_delta.size()) return adjusted;
    for (auto& candidate : candidates) candidate.canonicalize();
    const auto snapshots = buildRoutingResourceSnapshots(candidates);

    struct WireInteraction {
        long double aggregate_delta = 0.0L;
        long double positive_delta = 0.0L;
        long double individual_overflow_delta = 0.0L;
        long double extra_overflow = 0.0L;
    };
    std::map<RoutingResourceKey, WireInteraction> interaction;
    for (const auto& candidate : candidates) {
        if (!routingCandidatePatchResourceImageValid(candidate)) continue;
        for (const RoutingCapacityDelta& edit : candidate.capacity_deltas) {
            if (edit.key.kind != RoutingResourceKind::Wire ||
                std::fabs(edit.delta) <= 1.0e-12)
                continue;
            const auto snapshot = snapshots.find(edit.key);
            if (snapshot == snapshots.end() ||
                !snapshot->second.consistent)
                continue;
            const long double before = snapshot->second.before;
            const long double capacity = snapshot->second.capacity;
            const long double delta = edit.delta;
            const long double overflow_before =
                std::max(0.0L, before - capacity);
            const long double overflow_after =
                std::max(0.0L, before + delta - capacity);
            auto& state = interaction[edit.key];
            state.aggregate_delta += delta;
            if (delta > 0.0L) state.positive_delta += delta;
            state.individual_overflow_delta +=
                overflow_after - overflow_before;
        }
    }
    for (auto& entry : interaction) {
        const auto snapshot = snapshots.find(entry.first);
        if (snapshot == snapshots.end()) continue;
        const long double before = snapshot->second.before;
        const long double capacity = snapshot->second.capacity;
        const long double overflow_before =
            std::max(0.0L, before - capacity);
        const long double aggregate_overflow_delta =
            std::max(0.0L,
                     before + entry.second.aggregate_delta - capacity) -
            overflow_before;
        entry.second.extra_overflow = std::max(
            0.0L,
            aggregate_overflow_delta -
                entry.second.individual_overflow_delta);
    }

    for (std::size_t index = 0; index < candidates.size(); ++index) {
        if (!std::isfinite(individual_tof_delta[index]) ||
            !routingCandidatePatchResourceImageValid(candidates[index]))
            continue;
        long double penalty = 0.0L;
        for (const RoutingCapacityDelta& edit :
             candidates[index].capacity_deltas) {
            if (edit.key.kind != RoutingResourceKind::Wire ||
                edit.delta <= 1.0e-12)
                continue;
            const auto found = interaction.find(edit.key);
            if (found == interaction.end() ||
                found->second.positive_delta <= 0.0L)
                continue;
            penalty += found->second.extra_overflow *
                static_cast<long double>(edit.delta) /
                found->second.positive_delta;
        }
        const long double estimate =
            static_cast<long double>(individual_tof_delta[index]) + penalty;
        if (std::isfinite(estimate))
            adjusted[index] = static_cast<double>(estimate);
    }
    return adjusted;
}

inline bool routingResourceDeltaFeasible(
    const RoutingResourceSnapshot& snapshot,
    double aggregate_delta,
    double tolerance) {
    if (!snapshot.consistent || !std::isfinite(snapshot.before) ||
        std::isnan(snapshot.capacity) ||
        !std::isfinite(aggregate_delta)) {
        return false;
    }
    const double before = std::max(0.0, snapshot.before);
    const double capacity = std::max(0.0, snapshot.capacity);
    const double after = before + aggregate_delta;
    if (after < -tolerance) return false;
    if (after <= capacity + tolerance) return true;
    // Existing overflow is not made immutable: a signed rip-up that reduces
    // it is legal even when one edit cannot clear the entire hotspot.  An
    // atomic batch may reuse part of that release, but its final state may not
    // exceed the authoritative pre-batch demand.
    return before > capacity + tolerance &&
           aggregate_delta <= tolerance &&
           after <= before + tolerance;
}

inline bool routingHbtBudgetDeltaFeasible(
    int units_before,
    int units_capacity,
    long long aggregate_delta) {
    const RoutingResourceSnapshot snapshot{
        static_cast<double>(std::max(0, units_before)),
        units_capacity == std::numeric_limits<int>::max()
            ? std::numeric_limits<double>::infinity()
            : static_cast<double>(std::max(0, units_capacity))};
    return routingResourceDeltaFeasible(
        snapshot, static_cast<double>(aggregate_delta), 0.0);
}

inline bool routingCandidateCapacityFeasible(
    const RoutingCandidatePatch& candidate,
    const std::map<RoutingResourceKey, RoutingResourceSnapshot>& snapshots,
    const std::map<RoutingResourceKey, double>& selected_delta,
    double tolerance,
    RoutingResourceKind* rejected_kind = nullptr,
    std::uint8_t* rejected_mask = nullptr) {
    if (!routingCandidatePatchResourceImageValid(candidate)) {
        if (rejected_kind != nullptr)
            *rejected_kind = RoutingResourceKind::Wire;
        if (rejected_mask != nullptr) *rejected_mask = 0x0f;
        return false;
    }
    bool all_feasible = true;
    std::uint8_t mask = 0;
    for (const auto& edit : candidate.capacity_deltas) {
        const auto snapshot_it = snapshots.find(edit.key);
        if (snapshot_it == snapshots.end()) {
            if (all_feasible && rejected_kind != nullptr)
                *rejected_kind = edit.key.kind;
            const auto kind = static_cast<unsigned>(edit.key.kind);
            if (kind < 8) mask |= static_cast<std::uint8_t>(1u << kind);
            all_feasible = false;
            continue;
        }
        const auto selected_it = selected_delta.find(edit.key);
        const double accumulated = selected_it == selected_delta.end()
            ? 0.0 : selected_it->second;
        const double aggregate_delta = accumulated + edit.delta;
        const auto& snapshot = snapshot_it->second;
        const bool finite_and_nonnegative =
            snapshot.consistent && std::isfinite(snapshot.before) &&
            !std::isnan(snapshot.capacity) &&
            std::isfinite(aggregate_delta) &&
            snapshot.before + aggregate_delta >= -tolerance;
        const bool feasible = finite_and_nonnegative &&
            (!edit.hard_constraint || routingResourceDeltaFeasible(
                snapshot, aggregate_delta, tolerance));
        if (!feasible) {
            if (all_feasible && rejected_kind != nullptr)
                *rejected_kind = edit.key.kind;
            const auto kind = static_cast<unsigned>(edit.key.kind);
            if (kind < 8) mask |= static_cast<std::uint8_t>(1u << kind);
            all_feasible = false;
        }
    }
    if (rejected_mask != nullptr) *rejected_mask = mask;
    return all_feasible;
}

enum class RoutingStrictTofMarginalDecision : std::uint8_t {
    Retained = 0,
    InvalidCandidate,
    DuplicateCandidate,
    InvalidMarginal,
    NonImprovingTof,
    SelectionLimit,
    Conflict,
    HbtBudget,
    HardResource,
};

struct RoutingStrictTofMarginalConsideration {
    RoutingStrictTofMarginalDecision decision =
        RoutingStrictTofMarginalDecision::InvalidCandidate;
    RoutingResourceKind rejected_resource_kind = RoutingResourceKind::Wire;
    std::uint8_t rejected_resource_mask = 0;

    bool retained() const {
        return decision == RoutingStrictTofMarginalDecision::Retained;
    }

    bool retryableAfterRetainedRelease() const {
        return decision == RoutingStrictTofMarginalDecision::HbtBudget ||
               decision == RoutingStrictTofMarginalDecision::HardResource;
    }
};

// Retain a deterministic subsequence of a pre-ordered routing batch.  The
// caller evaluates each candidate's exact TOF marginal against its temporary
// wire-demand after-image, then calls consider() once in that same order.  A
// rejected candidate changes neither this resource ledger nor the caller's
// wire-demand ledger, so scanning continues past a stale/non-improving edit.
// A hard-resource/HBT rejection may be retried after a lower-ranked retained
// release.  Only retained candidates are marked permanently: this provides a
// deterministic productive-sweep fixed point without allowing rejected
// releases to finance consumers.
//
// Candidate patches are canonicalized once at construction.  Consequently
// conflicts, HBT budget and every hard resource are all replayed from one
// authoritative pre-batch snapshot; a consumer fails closed when the release
// on which it depended was rejected by the strict TOF test.
class RoutingStrictTofMarginalSubsequence {
  public:
    explicit RoutingStrictTofMarginalSubsequence(
        std::vector<RoutingCandidatePatch> candidates,
        RoutingBatchSelectionPolicy policy = {})
        : candidates_(std::move(candidates)), policy_(policy) {
        for (auto& candidate : candidates_) candidate.canonicalize();
        conflict_graph_ = buildRoutingCandidateConflictGraph(candidates_);
        resource_snapshots_ = buildRoutingResourceSnapshots(candidates_);
        retained_.assign(candidates_.size(), 0);
    }

    RoutingStrictTofMarginalConsideration probe(
        int candidate_index,
        double marginal_tof_delta,
        double epsilon) const {
        RoutingStrictTofMarginalConsideration out;
        if (candidate_index < 0 ||
            candidate_index >= static_cast<int>(candidates_.size())) {
            out.decision =
                RoutingStrictTofMarginalDecision::InvalidCandidate;
            return out;
        }
        if (retained_[candidate_index]) {
            out.decision =
                RoutingStrictTofMarginalDecision::DuplicateCandidate;
            return out;
        }
        if (!routingCandidatePatchResourceImageValid(
                candidates_[candidate_index])) {
            out.decision =
                RoutingStrictTofMarginalDecision::InvalidCandidate;
            return out;
        }

        if (!std::isfinite(marginal_tof_delta) ||
            !std::isfinite(epsilon) || epsilon < 0.0) {
            out.decision = RoutingStrictTofMarginalDecision::InvalidMarginal;
            return out;
        }
        if (!(marginal_tof_delta < -epsilon)) {
            out.decision = RoutingStrictTofMarginalDecision::NonImprovingTof;
            return out;
        }
        if (static_cast<int>(selected_indices_.size()) >=
            std::max(0, policy_.max_selected)) {
            out.decision = RoutingStrictTofMarginalDecision::SelectionLimit;
            return out;
        }

        for (int selected : selected_indices_) {
            if (conflict_graph_.conflicts(candidate_index, selected)) {
                out.decision = RoutingStrictTofMarginalDecision::Conflict;
                return out;
            }
        }

        const RoutingCandidatePatch& candidate = candidates_[candidate_index];
        const long long tentative_hbt_units = selected_hbt_units_ +
            static_cast<long long>(candidate.hbt_unit_delta);
        if (!routingHbtBudgetDeltaFeasible(
                policy_.hbt_units_before,
                policy_.hbt_units_capacity,
                tentative_hbt_units)) {
            out.decision = RoutingStrictTofMarginalDecision::HbtBudget;
            return out;
        }

        RoutingResourceKind rejected_kind = RoutingResourceKind::Wire;
        std::uint8_t rejected_mask = 0;
        if (!routingCandidateCapacityFeasible(
                candidate, resource_snapshots_, selected_resource_delta_,
                policy_.capacity_tolerance, &rejected_kind,
                &rejected_mask)) {
            out.decision = RoutingStrictTofMarginalDecision::HardResource;
            out.rejected_resource_kind = rejected_kind;
            out.rejected_resource_mask = rejected_mask;
            return out;
        }

        out.decision = RoutingStrictTofMarginalDecision::Retained;
        return out;
    }

    RoutingStrictTofMarginalConsideration consider(
        int candidate_index,
        double marginal_tof_delta,
        double epsilon) {
        RoutingStrictTofMarginalConsideration out =
            probe(candidate_index, marginal_tof_delta, epsilon);
        if (!out.retained()) return out;

        const RoutingCandidatePatch& candidate = candidates_[candidate_index];
        selected_indices_.push_back(candidate_index);
        retained_[candidate_index] = 1;
        selected_hbt_units_ +=
            static_cast<long long>(candidate.hbt_unit_delta);
        for (const auto& edit : candidate.capacity_deltas)
            selected_resource_delta_[edit.key] += edit.delta;
        selected_marginal_tof_delta_ += marginal_tof_delta;
        return out;
    }

    const std::vector<int>& selectedIndices() const {
        return selected_indices_;
    }

    long long selectedHbtUnitDelta() const {
        return selected_hbt_units_;
    }

    double selectedMarginalTofDelta() const {
        return selected_marginal_tof_delta_;
    }

  private:
    std::vector<RoutingCandidatePatch> candidates_;
    RoutingBatchSelectionPolicy policy_;
    RoutingCandidateConflictGraph conflict_graph_;
    std::map<RoutingResourceKey, RoutingResourceSnapshot>
        resource_snapshots_;
    std::map<RoutingResourceKey, double> selected_resource_delta_;
    std::vector<unsigned char> retained_;
    std::vector<int> selected_indices_;
    long long selected_hbt_units_ = 0;
    double selected_marginal_tof_delta_ = 0.0;
};

enum class RoutingNegotiatedMarginalDecision : std::uint8_t {
    Retained = 0,
    InvalidCandidate,
    DuplicateCandidate,
    InvalidMarginal,
    RejectedWorkingMove,
    SelectionLimit,
    Conflict,
    HbtBudget,
    HardResource,
};

struct RoutingNegotiatedMarginalConsideration {
    RoutingNegotiatedMarginalDecision decision =
        RoutingNegotiatedMarginalDecision::InvalidCandidate;
    RoutingResourceKind rejected_resource_kind = RoutingResourceKind::Wire;
    std::uint8_t rejected_resource_mask = 0;

    bool retained() const {
        return decision == RoutingNegotiatedMarginalDecision::Retained;
    }

    bool retryableAfterRetainedRelease() const {
        return decision == RoutingNegotiatedMarginalDecision::HbtBudget ||
               decision == RoutingNegotiatedMarginalDecision::HardResource;
    }
};

// Resource allocator for a mutable Pathfinder working state.  Objective
// acceptance is supplied as an exact marginal WorkingMoveDecision evaluated
// against the already-retained wire after-image.  Unlike the legacy strict
// selector, this type does not invent one scalar certificate for a mixed
// sequence: it telescopes TOF and fixed-history load independently and keeps
// the strict/plateau/bridge counts explicit.  Final-route quality remains the
// responsibility of AuthoritativeBestCheckpoint plus its route journal.
class RoutingNegotiatedMarginalSubsequence {
  public:
    explicit RoutingNegotiatedMarginalSubsequence(
        std::vector<RoutingCandidatePatch> candidates,
        RoutingBatchSelectionPolicy policy = {})
        : candidates_(std::move(candidates)), policy_(policy) {
        for (auto& candidate : candidates_) candidate.canonicalize();
        conflict_graph_ = buildRoutingCandidateConflictGraph(candidates_);
        resource_snapshots_ = buildRoutingResourceSnapshots(candidates_);
        retained_.assign(candidates_.size(), 0);
    }

    RoutingNegotiatedMarginalConsideration probe(
        int candidate_index,
        const negotiated_routing::WorkingMoveDecision& working_decision,
        double marginal_tof_delta,
        double marginal_history_load_delta) const {
        RoutingNegotiatedMarginalConsideration out;
        if (candidate_index < 0 ||
            candidate_index >= static_cast<int>(candidates_.size())) {
            out.decision =
                RoutingNegotiatedMarginalDecision::InvalidCandidate;
            return out;
        }
        if (retained_[candidate_index]) {
            out.decision =
                RoutingNegotiatedMarginalDecision::DuplicateCandidate;
            return out;
        }
        if (!routingCandidatePatchResourceImageValid(
                candidates_[candidate_index])) {
            out.decision =
                RoutingNegotiatedMarginalDecision::InvalidCandidate;
            return out;
        }

        negotiated_routing::WorkingMoveCandidateKey key;
        key.decision = working_decision;
        key.total_overflow_delta = marginal_tof_delta;
        key.history_load_delta = marginal_history_load_delta;
        key.stable_id = static_cast<std::uint64_t>(candidate_index);
        if (!std::isfinite(marginal_tof_delta) ||
            !std::isfinite(marginal_history_load_delta)) {
            out.decision = RoutingNegotiatedMarginalDecision::InvalidMarginal;
            return out;
        }
        if (!negotiated_routing::validWorkingMoveCandidateKey(key)) {
            out.decision =
                RoutingNegotiatedMarginalDecision::RejectedWorkingMove;
            return out;
        }
        if (static_cast<int>(selected_indices_.size()) >=
            std::max(0, policy_.max_selected)) {
            out.decision = RoutingNegotiatedMarginalDecision::SelectionLimit;
            return out;
        }

        for (int selected : selected_indices_) {
            if (conflict_graph_.conflicts(candidate_index, selected)) {
                out.decision = RoutingNegotiatedMarginalDecision::Conflict;
                return out;
            }
        }

        const RoutingCandidatePatch& candidate = candidates_[candidate_index];
        const long long tentative_hbt_units = selected_hbt_units_ +
            static_cast<long long>(candidate.hbt_unit_delta);
        if (!routingHbtBudgetDeltaFeasible(
                policy_.hbt_units_before,
                policy_.hbt_units_capacity,
                tentative_hbt_units)) {
            out.decision = RoutingNegotiatedMarginalDecision::HbtBudget;
            return out;
        }

        RoutingResourceKind rejected_kind = RoutingResourceKind::Wire;
        std::uint8_t rejected_mask = 0;
        if (!routingCandidateCapacityFeasible(
                candidate, resource_snapshots_, selected_resource_delta_,
                policy_.capacity_tolerance, &rejected_kind,
                &rejected_mask)) {
            out.decision = RoutingNegotiatedMarginalDecision::HardResource;
            out.rejected_resource_kind = rejected_kind;
            out.rejected_resource_mask = rejected_mask;
            return out;
        }

        out.decision = RoutingNegotiatedMarginalDecision::Retained;
        return out;
    }

    RoutingNegotiatedMarginalConsideration consider(
        int candidate_index,
        const negotiated_routing::WorkingMoveDecision& working_decision,
        double marginal_tof_delta,
        double marginal_history_load_delta) {
        RoutingNegotiatedMarginalConsideration out = probe(
            candidate_index, working_decision, marginal_tof_delta,
            marginal_history_load_delta);
        if (!out.retained()) return out;

        const RoutingCandidatePatch& candidate = candidates_[candidate_index];
        selected_indices_.push_back(candidate_index);
        retained_[candidate_index] = 1;
        selected_hbt_units_ +=
            static_cast<long long>(candidate.hbt_unit_delta);
        for (const auto& edit : candidate.capacity_deltas)
            selected_resource_delta_[edit.key] += edit.delta;
        selected_marginal_tof_delta_ += marginal_tof_delta;
        selected_marginal_history_load_delta_ +=
            marginal_history_load_delta;
        switch (working_decision.kind) {
        case negotiated_routing::WorkingMoveKind::StrictTofDescent:
            ++strict_tof_count_;
            break;
        case negotiated_routing::WorkingMoveKind::NegotiatedPlateau:
            ++plateau_count_;
            break;
        case negotiated_routing::WorkingMoveKind::NegotiatedBridge:
            ++bridge_count_;
            break;
        case negotiated_routing::WorkingMoveKind::Rejected:
            break;
        }
        return out;
    }

    // These ownership constraints depend only on the retained subsequence.
    // Callers may reject such groups before repricing the complete physical
    // after-image; feasible groups still require the normal full-J replay.
    RoutingNegotiatedMarginalConsideration probeObjectiveGroupOwnership(
        const std::vector<int>& group) const {
        RoutingNegotiatedMarginalConsideration out;
        if (group.empty()) return out;
        if (group.size() + selected_indices_.size() >
            static_cast<std::size_t>(std::max(0, policy_.max_selected))) {
            out.decision = RoutingNegotiatedMarginalDecision::SelectionLimit;
            return out;
        }
        std::set<int> members;
        for (int index : group) {
            if (index < 0 || index >= static_cast<int>(candidates_.size()))
                return out;
            if (retained_[index] || !members.insert(index).second) {
                out.decision = RoutingNegotiatedMarginalDecision::DuplicateCandidate;
                return out;
            }
            for (int selected : selected_indices_)
                if (conflict_graph_.conflicts(index, selected)) {
                    out.decision = RoutingNegotiatedMarginalDecision::Conflict;
                    return out;
                }
            for (int other : members)
                if (other != index && conflict_graph_.conflicts(index, other)) {
                    out.decision = RoutingNegotiatedMarginalDecision::Conflict;
                    return out;
                }
        }
        out.decision = RoutingNegotiatedMarginalDecision::Retained;
        return out;
    }

    // A donor and consumer can improve J together even when neither prefix
    // does. Retain all members only after their merged hard-resource replay.
    RoutingNegotiatedMarginalConsideration considerObjectiveGroup(
        const std::vector<int>& group, double objective_delta_um,
        double marginal_tof_delta, double marginal_history_load_delta) {
        RoutingNegotiatedMarginalConsideration out;
        if (group.empty() || !std::isfinite(objective_delta_um) ||
            !std::isfinite(marginal_tof_delta) ||
            !std::isfinite(marginal_history_load_delta)) {
            out.decision = RoutingNegotiatedMarginalDecision::InvalidMarginal;
            return out;
        }
        if (!(objective_delta_um < -1.0e-9)) {
            out.decision = RoutingNegotiatedMarginalDecision::RejectedWorkingMove;
            return out;
        }
        out = probeObjectiveGroupOwnership(group);
        if (!out.retained()) return out;
        RoutingCandidatePatch combined;
        long long units = selected_hbt_units_;
        for (int index : group) {
            if (!routingCandidatePatchResourceImageValid(candidates_[index])) {
                out.decision = RoutingNegotiatedMarginalDecision::InvalidCandidate;
                return out;
            }
            const auto& candidate = candidates_[index];
            units += candidate.hbt_unit_delta;
            combined.capacity_deltas.insert(combined.capacity_deltas.end(),
                candidate.capacity_deltas.begin(), candidate.capacity_deltas.end());
        }
        if (!routingHbtBudgetDeltaFeasible(policy_.hbt_units_before,
                policy_.hbt_units_capacity, units)) {
            out.decision = RoutingNegotiatedMarginalDecision::HbtBudget;
            return out;
        }
        combined.canonicalize();
        if (!routingCandidateCapacityFeasible(combined, resource_snapshots_,
                selected_resource_delta_, policy_.capacity_tolerance,
                &out.rejected_resource_kind, &out.rejected_resource_mask)) {
            out.decision = RoutingNegotiatedMarginalDecision::HardResource;
            return out;
        }
        for (int index : group) {
            retained_[index] = 1;
            selected_indices_.push_back(index);
            for (const auto& edit : candidates_[index].capacity_deltas)
                selected_resource_delta_[edit.key] += edit.delta;
        }
        selected_hbt_units_ = units;
        selected_marginal_tof_delta_ += marginal_tof_delta;
        selected_marginal_history_load_delta_ += marginal_history_load_delta;
        out.decision = RoutingNegotiatedMarginalDecision::Retained;
        return out;
    }

    const std::vector<int>& selectedIndices() const {
        return selected_indices_;
    }
    long long selectedHbtUnitDelta() const { return selected_hbt_units_; }
    double selectedMarginalTofDelta() const {
        return selected_marginal_tof_delta_;
    }
    double selectedMarginalHistoryLoadDelta() const {
        return selected_marginal_history_load_delta_;
    }
    std::size_t strictTofCount() const { return strict_tof_count_; }
    std::size_t plateauCount() const { return plateau_count_; }
    std::size_t bridgeCount() const { return bridge_count_; }

  private:
    std::vector<RoutingCandidatePatch> candidates_;
    RoutingBatchSelectionPolicy policy_;
    RoutingCandidateConflictGraph conflict_graph_;
    std::map<RoutingResourceKey, RoutingResourceSnapshot>
        resource_snapshots_;
    std::map<RoutingResourceKey, double> selected_resource_delta_;
    std::vector<unsigned char> retained_;
    std::vector<int> selected_indices_;
    long long selected_hbt_units_ = 0;
    double selected_marginal_tof_delta_ = 0.0;
    double selected_marginal_history_load_delta_ = 0.0;
    std::size_t strict_tof_count_ = 0;
    std::size_t plateau_count_ = 0;
    std::size_t bridge_count_ = 0;
};

inline RoutingBatchSelection selectDeterministicRoutingBatch(
    std::vector<RoutingCandidatePatch> candidates,
    const RoutingBatchSelectionPolicy& policy = {}) {
    for (auto& candidate : candidates) candidate.canonicalize();
    const RoutingCandidateConflictGraph graph =
        buildRoutingCandidateConflictGraph(candidates);
    const auto resource_snapshots =
        buildRoutingResourceSnapshots(candidates);

    const RoutingCandidateOrder candidate_order =
        orderDeterministicRoutingCandidates(candidates);
    const std::vector<int>& order = candidate_order.ordered_indices;

    RoutingBatchSelection out;
    out.ordered_candidate_count = candidate_order.ordered_candidate_count;
    out.ordered_candidate_hash = candidate_order.ordered_candidate_hash;
    out.ordered_score_hash = candidate_order.ordered_score_hash;
    out.decision_by_candidate.assign(
        candidates.size(),
        RoutingBatchSelection::CandidateDecision::Pending);
    out.rejected_resource_mask_by_candidate.assign(candidates.size(), 0);
    std::map<RoutingResourceKey, double> selected_delta;
    long long selected_hbt_units = 0;
    // A candidate that adds demand may initially be infeasible but become
    // legal after a lower-ranked candidate releases the same resource.  Keep
    // such candidates pending and revisit them after every productive sweep;
    // otherwise deterministic ordering would accidentally make capacity
    // reuse depend on whether the releasing edit happened to rank first.
    std::vector<unsigned char> decided(candidates.size(), 0);
    while (static_cast<int>(out.selected_indices.size()) <
           std::max(0, policy.max_selected)) {
        bool selected_in_sweep = false;
        bool has_pending = false;
        for (int candidate_index : order) {
            if (decided[candidate_index]) continue;
            has_pending = true;

            bool hard_conflict = false;
            for (int selected : out.selected_indices) {
                if (graph.conflicts(candidate_index, selected)) {
                    hard_conflict = true;
                    break;
                }
            }
            if (hard_conflict) {
                decided[candidate_index] = 1;
                out.decision_by_candidate[candidate_index] =
                    RoutingBatchSelection::CandidateDecision::Conflict;
                ++out.rejected_conflict;
                continue;
            }

            const long long tentative_hbt_delta = selected_hbt_units +
                static_cast<long long>(
                    candidates[candidate_index].hbt_unit_delta);
            if (!routingHbtBudgetDeltaFeasible(
                    policy.hbt_units_before,
                    policy.hbt_units_capacity,
                    tentative_hbt_delta)) {
                continue;
            }

            if (!routingCandidateCapacityFeasible(
                    candidates[candidate_index], resource_snapshots,
                    selected_delta, policy.capacity_tolerance))
                continue;

            decided[candidate_index] = 1;
            out.decision_by_candidate[candidate_index] =
                RoutingBatchSelection::CandidateDecision::Selected;
            out.selected_indices.push_back(candidate_index);
            out.selected_candidate_hash = appendRoutingCandidateIdHash(
                out.selected_candidate_hash,
                candidates[candidate_index].id);
            out.selected_score_hash = appendRoutingCandidateScoreHash(
                out.selected_score_hash,
                candidates[candidate_index].score);
            selected_hbt_units +=
                candidates[candidate_index].hbt_unit_delta;
            for (const auto& edit :
                 candidates[candidate_index].capacity_deltas) {
                selected_delta[edit.key] += edit.delta;
            }
            selected_in_sweep = true;
            if (static_cast<int>(out.selected_indices.size()) >=
                std::max(0, policy.max_selected)) {
                break;
            }
        }
        if (!has_pending || !selected_in_sweep) break;
    }

    // Only now are residual-resource rejections final: all selected releases
    // have already been applied to the batch snapshot.
    for (int candidate_index : order) {
        if (decided[candidate_index]) continue;
        if (static_cast<int>(out.selected_indices.size()) >=
            std::max(0, policy.max_selected)) {
            out.decision_by_candidate[candidate_index] =
                RoutingBatchSelection::CandidateDecision::SelectionLimit;
            continue;
        }
        const long long tentative_hbt_delta = selected_hbt_units +
            static_cast<long long>(
                candidates[candidate_index].hbt_unit_delta);
        if (!routingHbtBudgetDeltaFeasible(
                policy.hbt_units_before,
                policy.hbt_units_capacity,
                tentative_hbt_delta)) {
            out.decision_by_candidate[candidate_index] =
                RoutingBatchSelection::CandidateDecision::HbtBudget;
            ++out.rejected_hbt_budget;
            continue;
        }
        ++out.rejected_capacity;
        RoutingResourceKind rejected_kind = RoutingResourceKind::Wire;
        std::uint8_t rejected_mask = 0;
        routingCandidateCapacityFeasible(
            candidates[candidate_index], resource_snapshots,
            selected_delta, policy.capacity_tolerance,
            &rejected_kind, &rejected_mask);
        out.decision_by_candidate[candidate_index] =
            RoutingBatchSelection::CandidateDecision::HardResource;
        out.rejected_resource_mask_by_candidate[candidate_index] =
            rejected_mask;
        const auto kind = static_cast<std::size_t>(rejected_kind);
        if (kind < out.rejected_capacity_by_kind.size())
            ++out.rejected_capacity_by_kind[kind];
    }
    return out;
}

// Validate the exact selector order immediately before production commit.  In
// particular, a candidate that consumes capacity released by an earlier
// selected candidate must never survive if that release was removed by a later
// quality guard or failed preflight.
inline RoutingBatchValidation validateRoutingBatchSelection(
    std::vector<RoutingCandidatePatch> candidates,
    const std::vector<int>& selected_indices,
    const RoutingBatchSelectionPolicy& policy = {}) {
    for (auto& candidate : candidates) candidate.canonicalize();
    const RoutingCandidateConflictGraph graph =
        buildRoutingCandidateConflictGraph(candidates);
    const auto resource_snapshots =
        buildRoutingResourceSnapshots(candidates);
    std::map<RoutingResourceKey, double> selected_delta;
    std::vector<int> validated;
    std::vector<unsigned char> seen(candidates.size(), 0);
    long long selected_hbt_units = 0;
    RoutingBatchValidation out;

    for (int candidate_index : selected_indices) {
        if (candidate_index < 0 ||
            candidate_index >= static_cast<int>(candidates.size()) ||
            seen[candidate_index]) {
            out.feasible = false;
            ++out.invalid_index;
            continue;
        }
        seen[candidate_index] = 1;
        if (!routingCandidatePatchResourceImageValid(
                candidates[candidate_index])) {
            out.feasible = false;
            ++out.invalid_index;
            continue;
        }
        bool conflict = false;
        for (int earlier : validated) {
            if (graph.conflicts(candidate_index, earlier)) {
                conflict = true;
                break;
            }
        }
        if (conflict) {
            out.feasible = false;
            ++out.rejected_conflict;
            continue;
        }
        const long long tentative_hbt_delta = selected_hbt_units +
            static_cast<long long>(
                candidates[candidate_index].hbt_unit_delta);
        if (!routingHbtBudgetDeltaFeasible(
                policy.hbt_units_before, policy.hbt_units_capacity,
                tentative_hbt_delta)) {
            out.feasible = false;
            ++out.rejected_hbt_budget;
            continue;
        }
        RoutingResourceKind rejected_kind = RoutingResourceKind::Wire;
        if (!routingCandidateCapacityFeasible(
                candidates[candidate_index], resource_snapshots,
                selected_delta, policy.capacity_tolerance,
                &rejected_kind)) {
            out.feasible = false;
            ++out.rejected_capacity;
            const auto kind = static_cast<std::size_t>(rejected_kind);
            if (kind < out.rejected_capacity_by_kind.size())
                ++out.rejected_capacity_by_kind[kind];
            continue;
        }
        validated.push_back(candidate_index);
        selected_hbt_units = tentative_hbt_delta;
        for (const auto& edit : candidates[candidate_index].capacity_deltas)
            selected_delta[edit.key] += edit.delta;
    }
    return out;
}

}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_2

#if defined(F3DGR_MAZE_RRR_PART_3)
namespace f3dgr {
namespace residual_fair_wave {

using SearchEnvironmentRevision = std::uint64_t;

// The revision is an exact logical clock, not a fitted RRR round limit.  It
// advances only when the search environment really changes: an authoritative
// route publication or a non-empty negotiated-history update.  Wrapping would
// make an old proposal domain appear current, so overflow is fail-closed.
constexpr bool checkedAdvanceSearchEnvironmentRevision(
    SearchEnvironmentRevision& revision) noexcept {
    if (revision ==
        std::numeric_limits<SearchEnvironmentRevision>::max())
        return false;
    ++revision;
    return true;
}

constexpr bool domainRevisionIsValid(
    SearchEnvironmentRevision domain_revision,
    SearchEnvironmentRevision environment_revision) noexcept {
    return domain_revision <= environment_revision;
}

// History is bootstrapped from the authoritative congestion present at epoch
// zero, then advances only from a wave that actually published a new route
// state (plus the finite strict-stall escape below).  Starting with a zero
// price vector wastes a deadline-bounded first wave on the same greedy choices
// that created the residual overflow in the first place.
constexpr bool updatesHistoryAfterPublication(
    bool previous_wave_published) noexcept {
    return previous_wave_published;
}

// A negotiated-history mutation is not complete merely because its scalar
// counters and environment revision advanced.  It must be handed to exactly
// one residual epoch that actually entered the epoch state machine.  Keeping
// this as an explicit checked token prevents a deadline between history apply
// and epoch entry from producing a numerically plausible but unconsumed
// update.  "Consumed" means entered (ran=true, started=1), not that the epoch
// necessarily evaluated a proposal before observing its own deadline.
struct NegotiatedHistoryEpochHandoff {
    std::uint64_t applied_updates = 0;
    std::uint64_t consumed_epochs = 0;
    bool pending = false;
};

constexpr bool stageNegotiatedHistoryUpdate(
    NegotiatedHistoryEpochHandoff& handoff) noexcept {
    if (handoff.pending ||
        handoff.applied_updates != handoff.consumed_epochs ||
        handoff.applied_updates ==
            std::numeric_limits<std::uint64_t>::max())
        return false;
    ++handoff.applied_updates;
    handoff.pending = true;
    return true;
}

constexpr bool consumeNegotiatedHistoryAtEnteredEpoch(
    NegotiatedHistoryEpochHandoff& handoff) noexcept {
    if (!handoff.pending || handoff.consumed_epochs ==
            std::numeric_limits<std::uint64_t>::max() ||
        handoff.applied_updates != handoff.consumed_epochs + 1)
        return false;
    ++handoff.consumed_epochs;
    handoff.pending = false;
    return true;
}

constexpr bool negotiatedHistoryEpochHandoffClosed(
    const NegotiatedHistoryEpochHandoff& handoff,
    std::uint64_t committed_updates) noexcept {
    return !handoff.pending &&
           handoff.applied_updates == handoff.consumed_epochs &&
           handoff.applied_updates == committed_updates;
}

struct ClosedWave {
    bool invalid = false;
    bool rolled_back = false;
    bool deadline_hit = false;
    std::uint64_t proposals_evaluated = 0;
    std::uint64_t incomplete_net_searches = 0;
    std::uint64_t accepted = 0;
    // A caller may use this bit for an explicitly partitioned contributor
    // batch.  It is separate from incomplete_net_searches because untouched
    // contributors are not partially evaluated search domains.
    bool contributor_sweep_pending = false;
};

using AuthoritativeRouteRevision = std::uint64_t;

enum class NegotiatedHistoryTrigger : unsigned char {
    None = 0,
    Publication,
    StrictStallBootstrap,
    Invalid,
};

// A complete, non-empty sweep that publishes no working move is the exact
// local-optimum condition in which negotiated history is needed most.  It is
// deliberately different from an empty worklist or an interrupted suffix.
constexpr bool isCompleteNonemptyStrictStall(
    const ClosedWave& wave) noexcept {
    return !wave.invalid && !wave.rolled_back && !wave.deadline_hit &&
           wave.proposals_evaluated != 0 &&
           wave.incomplete_net_searches == 0 && wave.accepted == 0 &&
           !wave.contributor_sweep_pending;
}

// At most one stall-driven price update is permitted for a fixed serialized
// route revision.  A route publication opens a new revision; a history-only
// environment revision does not.  This is the finite escape hatch that lets
// epoch zero leave a strict local optimum without creating an unbounded
// zero-publication history loop.
struct StrictStallHistoryBootstrap {
    bool has_attempted_revision = false;
    AuthoritativeRouteRevision last_attempted_revision = 0;
    bool pending = false;
    bool applied_pending_epoch = false;
};

// Stage the one-time epoch-zero congestion bootstrap.  It shares the same
// checked apply/consume protocol as a strict-stall bootstrap so a deadline can
// never leave history mutated without an entered epoch owning that update.
constexpr bool stageInitialCongestionHistoryBootstrap(
    StrictStallHistoryBootstrap& state,
    AuthoritativeRouteRevision route_revision) noexcept {
    if (state.has_attempted_revision || state.pending ||
        state.applied_pending_epoch)
        return false;
    state.has_attempted_revision = true;
    state.last_attempted_revision = route_revision;
    state.pending = true;
    return true;
}

constexpr bool stageStrictStallHistoryBootstrap(
    StrictStallHistoryBootstrap& state,
    AuthoritativeRouteRevision route_revision,
    const ClosedWave& wave) noexcept {
    if (!isCompleteNonemptyStrictStall(wave) || state.pending ||
        (state.has_attempted_revision &&
         state.last_attempted_revision == route_revision))
        return false;
    state.has_attempted_revision = true;
    state.last_attempted_revision = route_revision;
    state.pending = true;
    state.applied_pending_epoch = false;
    return true;
}

constexpr bool markStrictStallHistoryBootstrapApplied(
    StrictStallHistoryBootstrap& state) noexcept {
    if (!state.pending || state.applied_pending_epoch) return false;
    state.applied_pending_epoch = true;
    return true;
}

constexpr bool consumeStrictStallHistoryBootstrapAtEnteredEpoch(
    StrictStallHistoryBootstrap& state) noexcept {
    if (!state.pending || !state.applied_pending_epoch) return false;
    state.pending = false;
    state.applied_pending_epoch = false;
    return true;
}

// A deadline may stop between staging the finite request and mutating history.
// Cancellation is legal only before application; an applied update remains
// owned by the mandatory entered-epoch handoff.
constexpr bool cancelUnappliedStrictStallHistoryBootstrap(
    StrictStallHistoryBootstrap& state) noexcept {
    if (!state.pending || state.applied_pending_epoch) return false;
    state.pending = false;
    return true;
}

constexpr bool strictStallHistoryBootstrapClosed(
    const StrictStallHistoryBootstrap& state) noexcept {
    return !state.pending && !state.applied_pending_epoch;
}

constexpr NegotiatedHistoryTrigger selectNegotiatedHistoryTrigger(
    bool previous_wave_published,
    const StrictStallHistoryBootstrap& bootstrap) noexcept {
    if (previous_wave_published && bootstrap.pending)
        return NegotiatedHistoryTrigger::Invalid;
    if (previous_wave_published)
        return NegotiatedHistoryTrigger::Publication;
    if (bootstrap.pending)
        return bootstrap.applied_pending_epoch
            ? NegotiatedHistoryTrigger::Invalid
            : NegotiatedHistoryTrigger::StrictStallBootstrap;
    return NegotiatedHistoryTrigger::None;
}

// A cursor may consume the final column of an old residual snapshot during a
// wave.  If either the overfull-touch signature or the authoritative/history
// environment revision has changed, closure requests exactly one fresh-domain
// wave.  Serving that new domain inside the current wave would violate the
// one-service fair boundary.
constexpr bool completedDomainNeedsRevisionRefresh(
    bool cursor_completed,
    SearchEnvironmentRevision domain_revision,
    SearchEnvironmentRevision environment_revision) noexcept {
    return cursor_completed &&
           domainRevisionIsValid(domain_revision, environment_revision) &&
           domain_revision != environment_revision;
}

constexpr bool completedDomainNeedsRefresh(
    bool cursor_completed,
    bool overfull_touch_changed,
    SearchEnvironmentRevision domain_revision,
    SearchEnvironmentRevision environment_revision) noexcept {
    return cursor_completed &&
           (overfull_touch_changed ||
            completedDomainNeedsRevisionRefresh(
                cursor_completed, domain_revision,
                environment_revision));
}

constexpr bool startsFreshDomainAtWaveEntry(
    bool serialized_route_changed,
    bool cursor_present,
    bool cursor_completed,
    bool overfull_touch_changed,
    SearchEnvironmentRevision domain_revision,
    SearchEnvironmentRevision environment_revision) noexcept {
    if (!domainRevisionIsValid(domain_revision, environment_revision))
        return false;
    return serialized_route_changed ||
           (cursor_present && completedDomainNeedsRefresh(
                                  cursor_completed,
                                  overfull_touch_changed,
                                  domain_revision,
                                  environment_revision));
}

constexpr bool publishedAuthoritativeState(
    bool invalid,
    bool rolled_back,
    std::uint64_t accepted) noexcept {
    return !invalid && !rolled_back && accepted != 0;
}

// A wave advances a deterministic self-clocked frontier until every active
// cursor is exhausted or the external deadline closes a verified prefix.
// Complete services requeue by actual deterministic work; unfinished services
// retain the same peeked assignment.  There is no proposal allowance here.  A
// zero-accept wave is terminal only when it made no candidate progress or every
// active cursor is exhausted.
constexpr bool needsAnotherWave(const ClosedWave& wave) noexcept {
    if (wave.invalid || wave.rolled_back || wave.deadline_hit) return false;
    if (wave.accepted != 0) return true;
    if (wave.contributor_sweep_pending) return true;
    return wave.proposals_evaluated != 0 &&
           wave.incomplete_net_searches != 0;
}

}  // namespace residual_fair_wave
}  // namespace f3dgr

// ---- moved source boundary: maze_rrr/residual_fair_wave.hpp ----

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <iterator>
#include <limits>
#include <optional>
#include <set>
#include <utility>

namespace f3dgr {

namespace residual_fair_wave {

// Strict-TOF sweeps do not need negotiated plateau moves: admitting those
// moves while strict progress is already available spreads congestion and
// inflates the next contributor snapshot.  A complete strict stall opens one
// history-priced bridge sweep.  Strict TOF progress from that sweep returns
// to strict mode; a bridge sweep with no strict progress is the data-driven
// convergence condition.  No wall-clock or total-iteration cutoff is used.
struct FullSweepTofConvergence {
    bool negotiated_bridge_sweep_active = false;
};

constexpr bool observeCompleteSweepTofProgress(
    FullSweepTofConvergence& state,
    bool contributor_sweep_completed,
    bool strict_authoritative_tof_improvement) noexcept {
    if (!contributor_sweep_completed) return false;
    if (strict_authoritative_tof_improvement) {
        state.negotiated_bridge_sweep_active = false;
        return false;
    }
    if (state.negotiated_bridge_sweep_active) return true;
    state.negotiated_bridge_sweep_active = true;
    return false;
}

// The full-sweep state machine owns continuation once a sweep boundary has
// been reached.  In particular, a strict stall selects a bridge sweep even
// though the legacy final-micro-batch predicate reports no local work.
constexpr bool continueAfterFullSweepDecision(
    bool contributor_sweep_completed,
    bool converged_full_sweeps,
    bool legacy_wave_requires_more,
    bool history_bootstrap_staged) noexcept {
    if (converged_full_sweeps) return false;
    return contributor_sweep_completed || legacy_wave_requires_more ||
           history_bootstrap_staged;
}


}  // namespace residual_fair_wave

namespace metal_sharing {

using CompleteHbtEnvironmentRevision =
    residual_fair_wave::SearchEnvironmentRevision;

enum class CompleteHbtPairEvaluationOutcome : unsigned char {
    Accepted = 0,
    Rejected,
    Deadline,
    Cancelled,
};

enum class CompleteHbtPairSweepError : unsigned char {
    None = 0,
    InvalidCursor,
    RevisionRegression,
    CompletedOutcomeWithoutPeek,
    CursorAcknowledgeFailed,
    DeferWithoutPeek,
    DuplicateDeferredIdentity,
    ProgressInvariantViolation,
    RefreshBeforeExhaustion,
    RefreshWithoutRevisionChange,
    RefreshRevisionMismatch,
    RefreshStructuralDomainMismatch,
};

// Persistent state for one stable net/scope and one immutable attachment
// domain.  Resource/history revisions never interrupt an unfinished cursor.
// A completed rejection is acknowledged; deadline/cancellation is not.  If a
// revision changed while the finite domain was being consumed, exhaustion
// enables exactly one fresh sweep at the latest observed revision.
class CompleteHbtPairSweep {
 public:
    CompleteHbtPairSweep() = default;

    CompleteHbtPairSweep(CompleteHbtPairCursor cursor,
                         CompleteHbtEnvironmentRevision revision)
        : sweep_revision_(revision),
          latest_revision_(revision) {
        if (!cursor.valid()) {
            error_ = CompleteHbtPairSweepError::InvalidCursor;
            return;
        }
        structural_domain_ = structuralDomainFingerprint(cursor);
        cursor_ = std::move(cursor);
        error_ = CompleteHbtPairSweepError::None;
    }

    CompleteHbtPairSweep(const CompleteHbtPairSweep&) = delete;
    CompleteHbtPairSweep& operator=(const CompleteHbtPairSweep&) = delete;
    CompleteHbtPairSweep(CompleteHbtPairSweep&&) noexcept = default;
    CompleteHbtPairSweep& operator=(CompleteHbtPairSweep&&) noexcept =
        default;

    bool valid() const noexcept {
        return error_ == CompleteHbtPairSweepError::None &&
               cursor_.valid() &&
               progressInvariant() &&
               residual_fair_wave::domainRevisionIsValid(
                   sweep_revision_, latest_revision_);
    }

    CompleteHbtPairSweepError error() const noexcept { return error_; }
    CompleteHbtEnvironmentRevision sweepRevision() const noexcept {
        return sweep_revision_;
    }
    CompleteHbtEnvironmentRevision latestRevision() const noexcept {
        return latest_revision_;
    }
    bool exhausted() const noexcept {
        return valid() && cursor_.exhausted() &&
               deferred_pairs_.empty();
    }
    bool hasNext() const noexcept {
        return valid() &&
               (cursor_.hasNext() || !deferred_pairs_.empty());
    }
    bool hasOutstandingPeek() const noexcept {
        return valid() &&
               outstanding_source_ != OutstandingSource::None;
    }
    std::uint64_t acknowledgedCount() const noexcept {
        return completed_pair_count_;
    }
    std::uint64_t pairCount() const noexcept { return cursor_.pairCount(); }
    std::size_t deferredCount() const noexcept {
        return deferred_pairs_.size();
    }

    bool observeEnvironmentRevision(
        CompleteHbtEnvironmentRevision revision) noexcept {
        if (!valid()) return false;
        if (revision < latest_revision_) {
            fail(CompleteHbtPairSweepError::RevisionRegression);
            return false;
        }
        latest_revision_ = revision;
        return true;
    }

    std::optional<DirectedHbtPairIdentity> peek() {
        if (!valid()) return std::nullopt;
        if (outstanding_source_ == OutstandingSource::Cursor)
            return cursor_.peek();
        if (outstanding_source_ == OutstandingSource::Deferred) {
            if (deferred_pairs_.empty()) {
                fail(CompleteHbtPairSweepError::
                         ProgressInvariantViolation);
                return std::nullopt;
            }
            return deferred_pairs_.front();
        }
        if (cursor_.hasNext()) {
            const auto identity = cursor_.peek();
            if (!identity) return std::nullopt;
            outstanding_source_ = OutstandingSource::Cursor;
            return identity;
        }
        if (deferred_pairs_.empty()) return std::nullopt;
        outstanding_source_ = OutstandingSource::Deferred;
        return deferred_pairs_.front();
    }

    // Accepted/Rejected mean that path construction and exact current-ledger
    // evaluation reached a final outcome.  Deadline/Cancelled are resumable
    // handoffs and deliberately leave the leased identity unacknowledged.
    bool finishCurrentPair(CompleteHbtPairEvaluationOutcome outcome) {
        if (!valid()) return false;
        if (outcome == CompleteHbtPairEvaluationOutcome::Deadline ||
            outcome == CompleteHbtPairEvaluationOutcome::Cancelled)
            return hasOutstandingPeek();
        if (!hasOutstandingPeek()) {
            fail(CompleteHbtPairSweepError::CompletedOutcomeWithoutPeek);
            return false;
        }
        if (outstanding_source_ == OutstandingSource::Cursor) {
            if (!cursor_.ack()) {
                fail(CompleteHbtPairSweepError::CursorAcknowledgeFailed);
                return false;
            }
        } else if (outstanding_source_ == OutstandingSource::Deferred) {
            if (deferred_pairs_.empty() ||
                deferred_identity_set_.erase(deferred_pairs_.front()) != 1) {
                fail(CompleteHbtPairSweepError::
                         ProgressInvariantViolation);
                return false;
            }
            deferred_pairs_.pop_front();
        } else {
            fail(CompleteHbtPairSweepError::CompletedOutcomeWithoutPeek);
            return false;
        }
        outstanding_source_ = OutstandingSource::None;
        if (!checkedHbtPairCountIncrement(completed_pair_count_) ||
            !progressInvariant()) {
            fail(CompleteHbtPairSweepError::ProgressInvariantViolation);
            return false;
        }
        return true;
    }

    // Preserve the exact directed identity without acknowledging it, then let
    // the finite primary cursor expose its suffix.  Once the primary domain is
    // scanned, deferred identities are revisited in deterministic FIFO order;
    // re-deferring a FIFO head rotates it to the back without duplication.
    bool deferCurrentPairWithoutAcknowledge() {
        if (!valid() || !hasOutstandingPeek()) {
            fail(CompleteHbtPairSweepError::DeferWithoutPeek);
            return false;
        }
        if (outstanding_source_ == OutstandingSource::Cursor) {
            const auto identity = cursor_.peek();
            if (!identity) {
                fail(CompleteHbtPairSweepError::DeferWithoutPeek);
                return false;
            }
            const auto inserted = deferred_identity_set_.insert(*identity);
            if (!inserted.second) {
                fail(CompleteHbtPairSweepError::
                         DuplicateDeferredIdentity);
                return false;
            }
            try {
                deferred_pairs_.push_back(*identity);
            } catch (...) {
                deferred_identity_set_.erase(*identity);
                throw;
            }
            if (!cursor_.ack()) {
                deferred_pairs_.pop_back();
                deferred_identity_set_.erase(*identity);
                fail(CompleteHbtPairSweepError::CursorAcknowledgeFailed);
                return false;
            }
        } else if (outstanding_source_ == OutstandingSource::Deferred) {
            if (deferred_pairs_.empty()) {
                fail(CompleteHbtPairSweepError::
                         ProgressInvariantViolation);
                return false;
            }
            if (deferred_pairs_.size() > 1)
                std::rotate(deferred_pairs_.begin(),
                            std::next(deferred_pairs_.begin()),
                            deferred_pairs_.end());
        } else {
            fail(CompleteHbtPairSweepError::DeferWithoutPeek);
            return false;
        }
        outstanding_source_ = OutstandingSource::None;
        if (!progressInvariant()) {
            fail(CompleteHbtPairSweepError::ProgressInvariantViolation);
            return false;
        }
        return true;
    }

    bool needsRevisionRefresh() const noexcept {
        return valid() &&
            residual_fair_wave::completedDomainNeedsRevisionRefresh(
                exhausted(), sweep_revision_, latest_revision_);
    }

    bool stableComplete() const noexcept {
        return exhausted() && sweep_revision_ == latest_revision_;
    }

    // The caller rebuilds ordering from the latest snapshot, but the new
    // cursor must represent the same immutable structural membership.  This
    // operation is legal only after the old suffix has been exhausted.
    bool refreshExhaustedRevisionDomain(
        CompleteHbtPairCursor cursor,
        CompleteHbtEnvironmentRevision revision) {
        if (!valid() || !cursor.valid()) {
            fail(CompleteHbtPairSweepError::InvalidCursor);
            return false;
        }
        if (!exhausted()) {
            fail(CompleteHbtPairSweepError::RefreshBeforeExhaustion);
            return false;
        }
        if (sweep_revision_ == latest_revision_) {
            fail(CompleteHbtPairSweepError::RefreshWithoutRevisionChange);
            return false;
        }
        if (revision != latest_revision_) {
            fail(CompleteHbtPairSweepError::RefreshRevisionMismatch);
            return false;
        }
        if (!sameRefreshStructuralDomain(cursor)) {
            fail(CompleteHbtPairSweepError::
                     RefreshStructuralDomainMismatch);
            return false;
        }
        cursor_ = std::move(cursor);
        completed_pair_count_ = 0;
        deferred_pairs_.clear();
        deferred_identity_set_.clear();
        outstanding_source_ = OutstandingSource::None;
        sweep_revision_ = revision;
        return true;
    }

    // A changed serialized route/topology/attachment signature changes the
    // structural problem itself, so an unfinished lease is invalidated
    // immediately rather than carried into the new domain.
    bool resetForStructuralChange(
        CompleteHbtPairCursor cursor,
        CompleteHbtEnvironmentRevision revision) {
        // A refresh-domain mismatch is deliberately recoverable only through
        // this explicit structural reset.  All other sweep errors remain
        // fail-closed.
        const bool recovering_refresh_mismatch =
            error_ == CompleteHbtPairSweepError::
                          RefreshStructuralDomainMismatch &&
            cursor_.valid() &&
            residual_fair_wave::domainRevisionIsValid(
                sweep_revision_, latest_revision_);
        if ((!valid() && !recovering_refresh_mismatch) ||
            !cursor.valid()) {
            fail(CompleteHbtPairSweepError::InvalidCursor);
            return false;
        }
        if (revision < latest_revision_) {
            fail(CompleteHbtPairSweepError::RevisionRegression);
            return false;
        }
        structural_domain_ = structuralDomainFingerprint(cursor);
        cursor_ = std::move(cursor);
        completed_pair_count_ = 0;
        deferred_pairs_.clear();
        deferred_identity_set_.clear();
        outstanding_source_ = OutstandingSource::None;
        sweep_revision_ = revision;
        latest_revision_ = revision;
        error_ = CompleteHbtPairSweepError::None;
        return true;
    }

  private:
    enum class OutstandingSource : unsigned char {
        None = 0,
        Cursor,
        Deferred,
    };

    struct StructuralDomainFingerprint {
        bool valid = false;
        bool uses_shared_site_authority = false;
        const void* shared_site_authority_identity = nullptr;
        std::size_t shared_site_count = 0;
        std::uint64_t pair_count = 0;
        std::size_t entry_order_cardinality = 0;
        std::size_t exit_order_cardinality = 0;
        std::size_t combined_order_cardinality = 0;
        std::size_t owned_site_identity_count = 0;
    };

    CompleteHbtPairCursor cursor_;
    std::deque<DirectedHbtPairIdentity> deferred_pairs_;
    std::set<DirectedHbtPairIdentity> deferred_identity_set_;
    std::uint64_t completed_pair_count_ = 0;
    OutstandingSource outstanding_source_ = OutstandingSource::None;
    StructuralDomainFingerprint structural_domain_;
    CompleteHbtEnvironmentRevision sweep_revision_ = 0;
    CompleteHbtEnvironmentRevision latest_revision_ = 0;
    CompleteHbtPairSweepError error_ =
        CompleteHbtPairSweepError::InvalidCursor;

    bool progressInvariant() const noexcept {
        if (!cursor_.valid() ||
            deferred_pairs_.size() != deferred_identity_set_.size() ||
            completed_pair_count_ > cursor_.pairCount())
            return false;
        std::uint64_t deferred_count = 0;
        if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
            if (deferred_pairs_.size() >
                static_cast<std::size_t>(
                    std::numeric_limits<std::uint64_t>::max()))
                return false;
        }
        deferred_count =
            static_cast<std::uint64_t>(deferred_pairs_.size());
        std::uint64_t scanned_count = 0;
        return checkedHbtPairCountAdd(
                   completed_pair_count_, deferred_count,
                   scanned_count) &&
               scanned_count == cursor_.acknowledgedCount();
    }

    static StructuralDomainFingerprint structuralDomainFingerprint(
        const CompleteHbtPairCursor& cursor) noexcept {
        StructuralDomainFingerprint fingerprint;
        if (!cursor.valid()) return fingerprint;
        fingerprint.valid = true;
        fingerprint.uses_shared_site_authority =
            cursor.usesSharedSiteAuthority();
        fingerprint.shared_site_authority_identity =
            cursor.sharedSiteAuthorityIdentity();
        fingerprint.shared_site_count = cursor.sharedSiteCount();
        fingerprint.pair_count = cursor.pairCount();
        fingerprint.combined_order_cardinality =
            cursor.perCursorOrderEntryCount();
        fingerprint.owned_site_identity_count =
            cursor.perCursorOwnedSiteIdentityCount();
        if (fingerprint.uses_shared_site_authority) {
            // The checked shared-cursor constructor requires each role order
            // to be a full permutation of the authority.  Consequently each
            // role cardinality is exactly the shared-site cardinality; the
            // order values may legitimately be rebuilt for a new revision.
            fingerprint.entry_order_cardinality =
                fingerprint.shared_site_count;
            fingerprint.exit_order_cardinality =
                fingerprint.shared_site_count;
        }
        return fingerprint;
    }

    bool sameRefreshStructuralDomain(
        const CompleteHbtPairCursor& cursor) const noexcept {
        const StructuralDomainFingerprint candidate =
            structuralDomainFingerprint(cursor);

        // An owned-vector cursor has no stable authority identity with which
        // to prove that a separately rebuilt cursor has identical membership.
        // Production revision refreshes use shared immutable authorities;
        // owned domains must use resetForStructuralChange instead of relying
        // on a count-only comparison that could alias different site sets.
        if (!structural_domain_.valid || !candidate.valid ||
            !structural_domain_.uses_shared_site_authority ||
            !candidate.uses_shared_site_authority)
            return false;
        return structural_domain_.shared_site_authority_identity ==
                   candidate.shared_site_authority_identity &&
               structural_domain_.shared_site_count ==
                   candidate.shared_site_count &&
               structural_domain_.pair_count == candidate.pair_count &&
               structural_domain_.entry_order_cardinality ==
                   candidate.entry_order_cardinality &&
               structural_domain_.exit_order_cardinality ==
                   candidate.exit_order_cardinality &&
               structural_domain_.combined_order_cardinality ==
                   candidate.combined_order_cardinality &&
               structural_domain_.owned_site_identity_count ==
                   candidate.owned_site_identity_count;
    }

    void fail(CompleteHbtPairSweepError error) noexcept { error_ = error; }
};

}  // namespace metal_sharing
}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_3

#if defined(F3DGR_MAZE_RRR_PART_4)
// ---- moved source boundary: maze_rrr/deterministic_fair_frontier.hpp ----

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <vector>

namespace f3dgr {
namespace incremental_physical_frontier {

enum class ResourceKind : std::size_t {
    Wire = 0,
    OrdinaryVia,
    Hbt,
    PhysicalAccessCell,
    Count,
};

constexpr std::size_t resourceKindCount() noexcept {
    return static_cast<std::size_t>(ResourceKind::Count);
}

struct ResourceFootprint {
    std::array<std::set<int>, resourceKindCount()> resources;

    bool add(ResourceKind kind, int resource_id) {
        const std::size_t index = static_cast<std::size_t>(kind);
        if (resource_id < 0 || index >= resources.size()) return false;
        resources[index].insert(resource_id);
        return true;
    }

    void merge(const ResourceFootprint& other) {
        for (std::size_t kind = 0; kind < resources.size(); ++kind)
            resources[kind].insert(other.resources[kind].begin(),
                                   other.resources[kind].end());
    }

    bool empty() const noexcept {
        for (const auto& typed : resources)
            if (!typed.empty()) return false;
        return true;
    }
};

// Dynamic resource-to-net dependency index for Physical Pattern fixed-point
// closure.  A net owns two footprints: its current authoritative route and
// every physical resource observed while evaluating its current candidate
// domain.  Updating either footprint atomically refreshes the reverse index.
class ResourceToNetIndex {
  public:
    bool replaceCurrent(int net_id, const ResourceFootprint& footprint) {
        return replace(net_id, footprint, current_by_net_,
                       current_reverse_);
    }

    bool replaceCandidates(int net_id,
                           const ResourceFootprint& footprint) {
        return replace(net_id, footprint, candidates_by_net_,
                       candidates_reverse_);
    }

    bool addCandidates(int net_id, const ResourceFootprint& footprint) {
        if (net_id < 0) return false;
        ResourceFootprint combined;
        const auto found = candidates_by_net_.find(net_id);
        if (found != candidates_by_net_.end()) combined = found->second;
        combined.merge(footprint);
        return replaceCandidates(net_id, combined);
    }

    std::set<int> affectedNets(
        const ResourceFootprint& changed) const {
        std::set<int> result;
        appendAffected(current_reverse_, changed, result);
        appendAffected(candidates_reverse_, changed, result);
        return result;
    }

    // Every Physical objective term is monotone nondecreasing in the live
    // demand of the resource it reads.  A release can therefore make any
    // previously unchosen candidate better, while an addition can only make
    // a net relatively worse when that resource belongs to its current
    // authoritative route.  This signed query preserves the complete
    // candidate domain without waking candidate-only consumers on additions.
    std::set<int> affectedNetsForSignedChange(
        const ResourceFootprint& released,
        const ResourceFootprint& added) const {
        std::set<int> result;
        appendAffected(current_reverse_, released, result);
        appendAffected(candidates_reverse_, released, result);
        appendAffected(current_reverse_, added, result);
        return result;
    }

    bool containsNet(int net_id) const {
        return current_by_net_.count(net_id) != 0 ||
            candidates_by_net_.count(net_id) != 0;
    }

    const ResourceFootprint* currentFootprint(int net_id) const {
        const auto found = current_by_net_.find(net_id);
        return found == current_by_net_.end() ? nullptr : &found->second;
    }

    std::size_t indexedNetCount() const {
        std::set<int> nets;
        for (const auto& entry : current_by_net_) nets.insert(entry.first);
        for (const auto& entry : candidates_by_net_) nets.insert(entry.first);
        return nets.size();
    }

  private:
    using FootprintByNet = std::map<int, ResourceFootprint>;
    using ReverseIndex = std::array<std::map<int, std::set<int>>,
                                    resourceKindCount()>;

    static void appendAffected(
        const ReverseIndex& reverse,
        const ResourceFootprint& changed,
        std::set<int>& result) {
        for (std::size_t kind = 0; kind < changed.resources.size(); ++kind) {
            for (int resource_id : changed.resources[kind]) {
                const auto found = reverse[kind].find(resource_id);
                if (found == reverse[kind].end()) continue;
                result.insert(found->second.begin(), found->second.end());
            }
        }
    }

    static void eraseReverse(ReverseIndex& reverse, int net_id,
                             const ResourceFootprint& footprint) {
        for (std::size_t kind = 0; kind < footprint.resources.size(); ++kind) {
            for (int resource_id : footprint.resources[kind]) {
                auto found = reverse[kind].find(resource_id);
                if (found == reverse[kind].end()) continue;
                found->second.erase(net_id);
                if (found->second.empty()) reverse[kind].erase(found);
            }
        }
    }

    static void addReverse(ReverseIndex& reverse, int net_id,
                           const ResourceFootprint& footprint) {
        for (std::size_t kind = 0; kind < footprint.resources.size(); ++kind)
            for (int resource_id : footprint.resources[kind])
                reverse[kind][resource_id].insert(net_id);
    }

    bool replace(int net_id, const ResourceFootprint& footprint,
                 FootprintByNet& destination, ReverseIndex& reverse) {
        if (net_id < 0) return false;
        const auto found = destination.find(net_id);
        if (found != destination.end())
            eraseReverse(reverse, net_id, found->second);
        if (footprint.empty())
            destination.erase(net_id);
        else
            destination[net_id] = footprint;
        if (!footprint.empty()) addReverse(reverse, net_id, footprint);
        return true;
    }

    FootprintByNet current_by_net_;
    FootprintByNet candidates_by_net_;
    ReverseIndex current_reverse_;
    ReverseIndex candidates_reverse_;
};

// Authoritative, revision-local Physical Maze contributor domain.  The
// controller replaces the complete contributor set of a net immediately
// after publishing that net's new canonical route.  A completed cut is closed
// only for the current route image; replacing the net invalidates every old
// cut and makes the newly observed cuts eligible in the same Maze round.
struct OverflowContributor {
    int net_id = -1;
    std::uint64_t scope_id = 0;
    int resource_id = -1;
    double exact_ripup_relief = 0.0;
    // A complete-J timing or shared-resource connection remains work at
    // zero TOF. Keep this reason separate from its true overflow relief.
    bool objective_work = false;
};

class AuthoritativeOverflowContributorIndex {
  public:
    bool replaceNet(
        int net_id,
        const std::vector<OverflowContributor>& contributors,
        bool preserve_completed = false) {
        if (net_id < 0) return false;

        std::set<std::uint64_t> replacement_ids;
        for (const OverflowContributor& contributor : contributors) {
            if (contributor.net_id != net_id ||
                contributor.scope_id == 0 ||
                contributor.resource_id < 0 ||
                !std::isfinite(contributor.exact_ripup_relief) ||
                contributor.exact_ripup_relief < 0.0 ||
                (contributor.exact_ripup_relief == 0.0 &&
                 !contributor.objective_work) ||
                !replacement_ids.insert(contributor.scope_id).second) {
                return false;
            }
            const auto owner = scope_owner_.find(contributor.scope_id);
            if (owner != scope_owner_.end() && owner->second != net_id)
                return false;
        }

        const auto old = contributors_by_net_.find(net_id);
        if (old != contributors_by_net_.end()) {
            for (const auto& entry : old->second) {
                scope_owner_.erase(entry.first);
                if (!preserve_completed || replacement_ids.count(entry.first) == 0)
                    completed_scopes_.erase(entry.first);
            }
            contributors_by_net_.erase(old);
        }

        if (contributors.empty()) return true;
        auto& destination = contributors_by_net_[net_id];
        for (const OverflowContributor& contributor : contributors) {
            destination.emplace(contributor.scope_id, contributor);
            scope_owner_[contributor.scope_id] = net_id;
            // A changed owner resets its forest. Other owners keep completed
            // cuts in this configured round while admitting newly hot cuts.
            if (!preserve_completed) completed_scopes_.erase(contributor.scope_id);
        }
        return true;
    }

    bool complete(std::uint64_t scope_id) {
        if (scope_owner_.count(scope_id) == 0) return false;
        return completed_scopes_.insert(scope_id).second;
    }

    bool eligible(int net_id, std::uint64_t scope_id) const {
        const auto owner = scope_owner_.find(scope_id);
        return owner != scope_owner_.end() && owner->second == net_id &&
               completed_scopes_.count(scope_id) == 0;
    }

    std::optional<OverflowContributor> bestReady(int net_id) const {
        const auto found = contributors_by_net_.find(net_id);
        if (found == contributors_by_net_.end()) return std::nullopt;
        std::optional<OverflowContributor> best;
        for (const auto& entry : found->second) {
            if (completed_scopes_.count(entry.first) != 0) continue;
            const OverflowContributor& candidate = entry.second;
            if (!best ||
                candidate.exact_ripup_relief >
                    best->exact_ripup_relief ||
                (candidate.exact_ripup_relief ==
                     best->exact_ripup_relief &&
                 candidate.resource_id < best->resource_id) ||
                (candidate.exact_ripup_relief ==
                     best->exact_ripup_relief &&
                 candidate.resource_id == best->resource_id &&
                 candidate.scope_id < best->scope_id)) {
                best = candidate;
            }
        }
        return best;
    }

    bool empty() const noexcept { return scope_owner_.empty(); }

    bool readyEmpty() const noexcept {
        return completed_scopes_.size() == scope_owner_.size();
    }

    std::size_t contributorCount() const noexcept {
        return scope_owner_.size();
    }

    std::size_t readyCount() const noexcept {
        return scope_owner_.size() - completed_scopes_.size();
    }

    std::size_t netCount() const noexcept {
        return contributors_by_net_.size();
    }

    std::vector<int> netIds() const {
        std::vector<int> ids;
        for (const auto& net : contributors_by_net_) ids.push_back(net.first);
        return ids;
    }

  private:
    std::map<int, std::map<std::uint64_t, OverflowContributor>>
        contributors_by_net_;
    std::map<std::uint64_t, int> scope_owner_;
    std::set<std::uint64_t> completed_scopes_;
};

}  // namespace incremental_physical_frontier
}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_4

#if defined(F3DGR_MAZE_RRR_PART_5)
// ---- moved source boundary: maze_rrr/incremental_physical_resource_frontier.hpp ----

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace f3dgr {
namespace physical_hbt_replacement {

// Physical Pattern is allowed to move only between the two contest-valid
// optional metal-sharing states: no HBT or one matched pair.  Keeping the
// transition kind explicit prevents a changed HBT image from being smuggled
// through the old fixed-HBT path.
enum class FlowKind : unsigned char {
    Invalid = 0,
    ZeroToTwo,
    TwoToTwo,
    TwoToZero,
};

// A Physical Pattern HBT candidate is admissible only as one complete
// whole-tree physical transaction.  These are availability facts, not scores:
// an empty ordinary-via image, for example, is still an available exact image.
// Keeping the contract independent from the router's concrete image type makes
// it usable in focused tests while production fills every fact from the actual
// topology/materialization/canonical-replay call chain.
enum class WholeTreeTransactionError : unsigned char {
    None = 0,
    InvalidFlow,
    InvalidSeedTree,
    MissingPhysicalGeometry,
    MissingLayerAssignment,
    MissingCanonicalWireImage,
    MissingCanonicalOrdinaryViaImage,
    MissingCanonicalHbtImage,
    InvalidTopology,
    ContestHbtContractFailure,
    WireAfterImagePreflightFailure,
    OrdinaryViaAfterImagePreflightFailure,
    HbtAfterImagePreflightFailure,
    SignedHbtIdentityFailure,
    InvalidOfficialHbtHinge,
};

constexpr std::size_t wholeTreeTransactionErrorCount() noexcept {
    return static_cast<std::size_t>(
               WholeTreeTransactionError::InvalidOfficialHbtHinge) +
           1;
}

struct WholeTreeTransactionEvidence {
    FlowKind flow = FlowKind::Invalid;
    std::size_t seed_node_count = 0;
    std::size_t seed_edge_count = 0;
    std::size_t physical_route_pair_count = 0;
    bool physical_geometry_materialized = false;
    bool layer_assignment_materialized = false;
    bool canonical_wire_image_available = false;
    bool canonical_ordinary_via_image_available = false;
    bool canonical_hbt_image_available = false;
    bool connected_acyclic_topology = false;
    bool contest_hbt_contract_satisfied = false;
    bool wire_after_image_preflight = false;
    bool ordinary_via_after_image_preflight = false;
    bool hbt_after_image_preflight = false;
    bool signed_hbt_identity_closed = false;
    double official_hbt_hinge_delta =
        std::numeric_limits<double>::quiet_NaN();
};

struct WholeTreeTransactionClosure {
    bool closed = false;
    WholeTreeTransactionError error =
        WholeTreeTransactionError::InvalidFlow;
};

inline WholeTreeTransactionClosure closeWholeTreeTransaction(
    const WholeTreeTransactionEvidence& evidence) noexcept {
    auto reject = [](WholeTreeTransactionError error) {
        return WholeTreeTransactionClosure{false, error};
    };
    if (evidence.flow == FlowKind::Invalid)
        return reject(WholeTreeTransactionError::InvalidFlow);
    if (evidence.seed_node_count == 0 ||
        evidence.seed_edge_count + 1 != evidence.seed_node_count)
        return reject(WholeTreeTransactionError::InvalidSeedTree);
    if (!evidence.physical_geometry_materialized ||
        evidence.physical_route_pair_count == 0)
        return reject(
            WholeTreeTransactionError::MissingPhysicalGeometry);
    if (!evidence.layer_assignment_materialized)
        return reject(WholeTreeTransactionError::MissingLayerAssignment);
    if (!evidence.canonical_wire_image_available)
        return reject(
            WholeTreeTransactionError::MissingCanonicalWireImage);
    if (!evidence.canonical_ordinary_via_image_available)
        return reject(WholeTreeTransactionError::
                          MissingCanonicalOrdinaryViaImage);
    if (!evidence.canonical_hbt_image_available)
        return reject(
            WholeTreeTransactionError::MissingCanonicalHbtImage);
    if (!evidence.connected_acyclic_topology)
        return reject(WholeTreeTransactionError::InvalidTopology);
    if (!evidence.contest_hbt_contract_satisfied)
        return reject(
            WholeTreeTransactionError::ContestHbtContractFailure);
    if (!evidence.wire_after_image_preflight)
        return reject(WholeTreeTransactionError::
                          WireAfterImagePreflightFailure);
    if (!evidence.ordinary_via_after_image_preflight)
        return reject(WholeTreeTransactionError::
                          OrdinaryViaAfterImagePreflightFailure);
    if (!evidence.hbt_after_image_preflight)
        return reject(WholeTreeTransactionError::
                          HbtAfterImagePreflightFailure);
    if (!evidence.signed_hbt_identity_closed)
        return reject(
            WholeTreeTransactionError::SignedHbtIdentityFailure);
    if (!std::isfinite(evidence.official_hbt_hinge_delta))
        return reject(
            WholeTreeTransactionError::InvalidOfficialHbtHinge);
    return {true, WholeTreeTransactionError::None};
}

inline FlowKind classifyFlow(std::size_t before_hbts,
                             std::size_t after_hbts) noexcept {
    if (before_hbts == 0 && after_hbts == 2)
        return FlowKind::ZeroToTwo;
    if (before_hbts == 2 && after_hbts == 2)
        return FlowKind::TwoToTwo;
    if (before_hbts == 2 && after_hbts == 0)
        return FlowKind::TwoToZero;
    return FlowKind::Invalid;
}

inline std::size_t flowIndex(FlowKind kind) noexcept {
    switch (kind) {
    case FlowKind::ZeroToTwo: return 0;
    case FlowKind::TwoToTwo: return 1;
    case FlowKind::TwoToZero: return 2;
    case FlowKind::Invalid: break;
    }
    return 3;
}

enum class SignedPatchError : unsigned char {
    None = 0,
    InvalidInput,
    MissingSite,
    IllegalAddedSite,
    CapacityViolation,
    NegativeAfterImage,
    ArithmeticOverflow,
};

struct SiteSnapshot {
    double demand = 0.0;
    double capacity = 0.0;
    bool legal = false;

    friend bool operator==(const SiteSnapshot& lhs,
                           const SiteSnapshot& rhs) noexcept {
        return lhs.demand == rhs.demand &&
               lhs.capacity == rhs.capacity &&
               lhs.legal == rhs.legal;
    }
};

struct SignedPatchEvaluation {
    SignedPatchError error = SignedPatchError::InvalidInput;
    bool feasible = false;
    std::map<int, double> aggregated_delta;
    std::map<int, double> after_demand;
    double units_delta = 0.0;

    bool valid() const noexcept {
        return error == SignedPatchError::None;
    }
};

using CanonicalSignedPatchDelta = std::map<int, double>;

// Canonicalize only the signed resource delta, independently of a particular
// occupancy snapshot.  This is the cross-stage identity used to prove that a
// pair leased from the structural HBT site pool is the same pair eventually
// materialized into the complete canonical route image.  Zero entries are
// removed so a reused site represented as (-1,+1) compares equal to an exact
// after-minus-before image that simply omits the unchanged site.
inline bool canonicalizeSignedPatchDelta(
    const std::vector<std::pair<int, double>>& signed_deltas,
    CanonicalSignedPatchDelta& canonical,
    double tolerance = 1.0e-12) {
    canonical.clear();
    if (!std::isfinite(tolerance) || tolerance < 0.0) return false;
    for (const auto& entry : signed_deltas) {
        if (entry.first < 0 || !std::isfinite(entry.second)) {
            canonical.clear();
            return false;
        }
        double& aggregate = canonical[entry.first];
        aggregate += entry.second;
        if (!std::isfinite(aggregate)) {
            canonical.clear();
            return false;
        }
    }
    for (auto entry = canonical.begin(); entry != canonical.end();) {
        if (std::fabs(entry->second) <= tolerance)
            entry = canonical.erase(entry);
        else
            ++entry;
    }
    return true;
}

inline bool sameCanonicalSignedPatchDelta(
    const CanonicalSignedPatchDelta& lhs,
    const CanonicalSignedPatchDelta& rhs,
    double tolerance = 1.0e-12) {
    if (!std::isfinite(tolerance) || tolerance < 0.0) return false;
    auto left = lhs.begin();
    auto right = rhs.begin();
    while (left != lhs.end() || right != rhs.end()) {
        while (left != lhs.end() &&
               std::fabs(left->second) <= tolerance)
            ++left;
        while (right != rhs.end() &&
               std::fabs(right->second) <= tolerance)
            ++right;
        if (left == lhs.end() || right == rhs.end())
            return left == lhs.end() && right == rhs.end();
        if (left->first != right->first ||
            !std::isfinite(left->second) ||
            !std::isfinite(right->second))
            return false;
        const double scale = std::max(
            1.0, std::max(std::fabs(left->second),
                          std::fabs(right->second)));
        if (std::fabs(left->second - right->second) >
            tolerance * scale)
            return false;
        ++left;
        ++right;
    }
    return true;
}

inline bool signedPatchDeltasHaveSameCanonicalAfterImage(
    const std::vector<std::pair<int, double>>& lhs,
    const std::vector<std::pair<int, double>>& rhs,
    double tolerance = 1.0e-12) {
    CanonicalSignedPatchDelta canonical_lhs;
    CanonicalSignedPatchDelta canonical_rhs;
    return canonicalizeSignedPatchDelta(lhs, canonical_lhs, tolerance) &&
           canonicalizeSignedPatchDelta(rhs, canonical_rhs, tolerance) &&
           sameCanonicalSignedPatchDelta(
               canonical_lhs, canonical_rhs, tolerance);
}

// Evaluate release and addition together against the current physical HBT
// ledger.  In particular, a capacity-1 site released by this same net may be
// selected again.  Candidate pools never reserve or mutate capacity.
inline SignedPatchEvaluation evaluateSignedPatch(
    const std::vector<std::pair<int, double>>& signed_deltas,
    const std::map<int, SiteSnapshot>& current,
    double tolerance = 1.0e-9) {
    SignedPatchEvaluation result;
    if (!std::isfinite(tolerance) || tolerance < 0.0) return result;
    for (const auto& entry : signed_deltas) {
        if (entry.first < 0 || !std::isfinite(entry.second)) return result;
        double& aggregate = result.aggregated_delta[entry.first];
        aggregate += entry.second;
        if (!std::isfinite(aggregate)) {
            result.error = SignedPatchError::ArithmeticOverflow;
            return result;
        }
    }

    long double units_delta = 0.0L;
    for (const auto& entry : result.aggregated_delta) {
        const auto site = current.find(entry.first);
        if (site == current.end()) {
            result.error = SignedPatchError::MissingSite;
            return result;
        }
        const SiteSnapshot& snapshot = site->second;
        if (!std::isfinite(snapshot.demand) || snapshot.demand < 0.0 ||
            !std::isfinite(snapshot.capacity) || snapshot.capacity < 0.0) {
            result.error = SignedPatchError::InvalidInput;
            return result;
        }
        double after = snapshot.demand + entry.second;
        const double scale = std::max(
            1.0, std::max(std::fabs(snapshot.demand),
                          std::fabs(entry.second)));
        const double scaled_tolerance = tolerance * scale;
        if (!std::isfinite(after)) {
            result.error = SignedPatchError::ArithmeticOverflow;
            return result;
        }
        if (after < 0.0 && after >= -scaled_tolerance) after = 0.0;
        if (after < 0.0) {
            result.error = SignedPatchError::NegativeAfterImage;
            return result;
        }
        // Removing a legacy illegal site is permitted; retaining or adding
        // positive demand on an illegal site is not.
        if (!snapshot.legal && after > scaled_tolerance) {
            result.error = SignedPatchError::IllegalAddedSite;
            return result;
        }
        if (after > snapshot.capacity + scaled_tolerance) {
            result.error = SignedPatchError::CapacityViolation;
            return result;
        }
        result.after_demand.emplace(entry.first, after);
        units_delta += static_cast<long double>(after) -
                       static_cast<long double>(snapshot.demand);
        if (!std::isfinite(units_delta)) {
            result.error = SignedPatchError::ArithmeticOverflow;
            return result;
        }
    }
    result.units_delta = static_cast<double>(units_delta);
    if (!std::isfinite(result.units_delta)) {
        result.error = SignedPatchError::ArithmeticOverflow;
        return result;
    }
    result.error = SignedPatchError::None;
    result.feasible = true;
    return result;
}

// Apply only an already validated complete after-image.  Copy/swap gives the
// focused model the same all-or-nothing behavior required by production.
inline bool applySignedPatchAtomically(
    const SignedPatchEvaluation& patch,
    std::map<int, SiteSnapshot>& current) {
    if (!patch.valid() || !patch.feasible) return false;
    auto proposed = current;
    for (const auto& entry : patch.after_demand) {
        auto site = proposed.find(entry.first);
        if (site == proposed.end()) return false;
        site->second.demand = entry.second;
    }
    current.swap(proposed);
    return true;
}

enum class LeaseClosure : unsigned char {
    Deadline = 0,
    Cancelled,
    ExactRejected,
    PublicationLost,
    EpochCommitted,
    CommitFailed,
    EpochRolledBack,
};

// A cursor identity advances only after a final exact rejection or after the
// enclosing atomic epoch is known to have committed.  Deadline and rollback
// therefore retry the same directed identity.
inline bool leaseMayAcknowledge(LeaseClosure closure) noexcept {
    return closure == LeaseClosure::ExactRejected ||
           closure == LeaseClosure::PublicationLost ||
           closure == LeaseClosure::EpochCommitted;
}

}  // namespace physical_hbt_replacement
}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_5

#if defined(F3DGR_MAZE_RRR_PART_6)
// ---- moved source boundary: maze_rrr/residual_congestion_event_hanan_graph.hpp ----

namespace f3dgr {
namespace post_initial_regeneration {

using StableId = overflow_trunk::StableId;
using ResourceId = initial_route_residual_math::ResourceId;
using ResidualRevision = initial_route_residual_math::ResidualRevision;
using Direction = overflow_trunk::Direction;
using Tree = overflow_trunk::Tree;

// This module is the immutable boundary between Initial and a T1 topology
// epoch.  It deliberately knows nothing about route slots or the Initial
// materializer.  A production adapter supplies the current logical tree, the
// complete current-net max-union image, and the same authoritative wire ledger
// used by replay.  Candidate layer/via assignment remains the responsibility
// of the existing whole-net exact scorer.

enum class TopologyClass : unsigned char {
    ConnectedAcyclic = 0,
    ConnectedCyclic,
    DisconnectedAcyclic,
    DisconnectedCyclic,
    Invalid,
};

enum class CandidateFamily : unsigned char {
    ShiftedOverfullScaffold = 0,
    SparseResidualRegeneration,
    ShiftedSparseResidualScaffold,
};

enum class Failure : unsigned char {
    None = 0,
    InvalidTopology,
    CyclicTopology,
    DisconnectedTopology,
    InvalidGridRange,
    DuplicateResourceId,
    InvalidResource,
    DuplicateEdgeBinding,
    MissingEdgeBinding,
    UnknownBoundEdge,
    UnknownBoundResource,
    InvalidBoundGeometry,
    MixedOverflowBinding,
    InvalidOldImage,
    OldDemandNotContained,
    MissingOldDemandForBoundResource,
    TrunkExtractionFailed,
    SparseDomainEmpty,
    MissingSparseTerminal,
    CoincidentSparseTerminals,
    SparseTerminalUnreachable,
    StableIdExhausted,
    SparseEvidenceOverflow,
    GeneratedCycle,
    GeneratedDisconnected,
    MaterializationRejected,
    ExactScoreRejected,
};

struct AuthoritativeWireResource {
    ResourceId resource_id = -1;
    int die = -1;
    int layer = -1;
    Direction direction = Direction::Horizontal;
    // Unit-edge lower coordinate.  Horizontal is (x,y)--(x+1,y), vertical is
    // (x,y)--(x,y+1).
    int x = 0;
    int y = 0;
    double demand = 0.0;
    double capacity = 0.0;
    // Demand consumed when this net uses the resource.  This is a physical
    // net property supplied by the resource adapter, not a fitted cost weight.
    double candidate_demand = 0.0;
    bool routable = true;
};

struct SourceEdgeResourceBinding {
    StableId source_edge_id = 0;
    std::vector<ResourceId> resource_ids;
};

struct PlanarResourceUnitKey {
    int die = -1;
    Direction direction = Direction::Horizontal;
    int x = 0;
    int y = 0;

    friend bool operator<(const PlanarResourceUnitKey& lhs,
                          const PlanarResourceUnitKey& rhs) {
        return std::tie(lhs.die, lhs.direction, lhs.x, lhs.y) <
               std::tie(rhs.die, rhs.direction, rhs.x, rhs.y);
    }
};

struct CandidateDemandSignature {
    std::vector<std::pair<int, std::uint64_t>> layer_value_bits;

    friend bool operator<(const CandidateDemandSignature& lhs,
                          const CandidateDemandSignature& rhs) {
        return lhs.layer_value_bits < rhs.layer_value_bits;
    }
};

struct SharedHotUnitBaseline {
    bool feasible = false;
    std::vector<PlanarResourceUnitKey> marginal_overflow_units;
    std::uint64_t planar_units_scanned = 0;
};

// One immutable resource authority is shared by every net captured from the
// same authoritative residual revision.  Geometry and demand/capacity are
// revision-wide; an NDR/net-specific use demand is deliberately kept out of
// this object and supplied as O(number-of-layers) metadata by CaptureInput.
// The planar index is built once here rather than once per sparse cursor.
struct SharedAuthoritativeResourceAuthority {
    using ResourceMap = std::map<ResourceId, AuthoritativeWireResource>;

    bool feasible = false;
    Failure failure = Failure::InvalidResource;
    ResidualRevision revision = 0;
    ResourceMap resources;
    std::map<PlanarResourceUnitKey, std::vector<ResourceId>>
        resources_by_planar_unit;
    // A signature baseline evaluates D+r_candidate on every planar unit once
    // per residual revision.  Individual nets then revisit only planar units
    // touched by their old image to apply the exact D-r_old+r_candidate
    // correction.  Mutable cache state does not alter the immutable resource
    // authority and is protected for parallel capture.
    mutable std::mutex hot_unit_cache_mutex;
    mutable std::map<CandidateDemandSignature,
                     std::shared_ptr<const SharedHotUnitBaseline>>
        hot_unit_baseline_by_signature;
    initial_route_residual_math::CanonicalResidualSnapshot snapshot;
    long double pre_rip_total_overflow = 0.0L;
};

using SharedAuthoritativeResourceAuthorityPtr =
    std::shared_ptr<const SharedAuthoritativeResourceAuthority>;

struct CaptureInput {
    Tree current_tree;
    std::vector<overflow_trunk::DieGridRange> grid_ranges;
    // Legacy/focused-test input.  Production builds shared_authority once per
    // environment revision and leaves this vector empty.
    std::vector<AuthoritativeWireResource> authoritative_resources;
    SharedAuthoritativeResourceAuthorityPtr shared_authority;
    // When non-empty, this owns candidate demand for every usable layer.
    // This avoids copying a candidate_demand field into every grid resource
    // for every net.  Legacy callers may keep demand on each resource.
    std::map<int, double> candidate_demand_by_layer;
    std::vector<SourceEdgeResourceBinding> source_edge_resources;
    std::vector<initial_route_residual_math::DemandEntry> old_net_image;
    ResidualRevision revision = 0;
};

struct CaptureTelemetry {
    std::uint64_t tree_nodes = 0;
    std::uint64_t tree_edges = 0;
    std::uint64_t authoritative_resources = 0;
    std::uint64_t old_image_resources = 0;
    std::uint64_t ordinary_source_edges = 0;
    std::uint64_t pre_rip_overfull_source_edges = 0;
    std::uint64_t connected_overfull_trunks = 0;
    long double pre_rip_total_overflow = 0.0L;
    long double residual_total_overflow = 0.0L;
};

struct CapturedEpoch {
    bool feasible = false;
    Failure failure = Failure::None;
    TopologyClass source_topology = TopologyClass::Invalid;
    Tree marked_pre_rip_tree;
    std::vector<overflow_trunk::DieGridRange> grid_ranges;
    SharedAuthoritativeResourceAuthorityPtr shared_authority;
    std::map<int, double> candidate_demand_by_layer;
    std::map<StableId, std::vector<ResourceId>> resources_by_source_edge;
    initial_route_residual_math::CanonicalDemandImage old_image;
    initial_route_residual_math::CanonicalResidualSnapshot snapshot;
    std::vector<overflow_trunk::Trunk> pre_rip_overfull_trunks;
    CaptureTelemetry telemetry;
};

struct TopologyCandidate {
    struct SparseGraphEvidence {
        std::uint64_t residual_components = 0;
        std::uint64_t residual_boundary_points = 0;
        std::uint64_t graph_vertices = 0;
        std::uint64_t graph_edges = 0;
        std::uint64_t dijkstra_roots = 0;
        std::uint64_t dijkstra_searches = 0;
        std::uint64_t dijkstra_visited_states = 0;
        std::uint64_t hot_baseline_cache_hits = 0;
        std::uint64_t hot_baseline_cache_misses = 0;
        std::uint64_t full_planar_units_scanned = 0;
        std::uint64_t old_image_planar_units_recomputed = 0;
    };

    CandidateFamily family = CandidateFamily::ShiftedOverfullScaffold;
    std::uint64_t stable_candidate_id = 0;
    Tree topology;
    std::vector<overflow_trunk::ScaffoldPlacement> scaffold_placements;
    // Sparse regeneration records the physical resources that gave its planar
    // lower-bound path.  They are provenance/hints only.  The exact whole-net
    // materializer is free to choose another legal layer/via realization.
    std::vector<ResourceId> generator_resource_hints;
    struct EdgeResourceHint {
        StableId topology_edge_id = 0;
        std::vector<ResourceId> resource_ids;
    };
    std::vector<EdgeResourceHint> edge_resource_hints;
    // Exact work evidence for a sparse regenerated base.  Shifted children
    // inherit this provenance but production counts it only on the base.
    SparseGraphEvidence sparse_graph_evidence;
};

struct CandidateMaterialization {
    bool feasible = false;
    std::vector<initial_route_residual_math::DemandEntry> complete_after_image;
};

struct ExactScoreTelemetry {
    std::uint64_t candidates_seen = 0;
    std::uint64_t cycle_rejects = 0;
    std::uint64_t disconnected_rejects = 0;
    std::uint64_t invalid_topology_rejects = 0;
    std::uint64_t materialization_rejects = 0;
    std::uint64_t exact_score_rejects = 0;
    std::uint64_t exact_feasible = 0;
    std::uint64_t strict_tof_improving = 0;
};

struct ScoredCandidate {
    bool feasible = false;
    Failure failure = Failure::None;
    TopologyCandidate candidate;
    initial_route_residual_math::CanonicalDemandImage after_image;
    initial_route_residual_math::ExactReplacementEvaluation exact;
    initial_route_residual_math::ResidualCandidateRankingKey ranking;
};

struct ShiftVisitTelemetry {
    bool feasible = false;
    bool completed = false;
    Failure failure = Failure::None;
    std::uint64_t connected_trunks = 0;
    std::uint64_t candidates_generated = 0;
    std::uint64_t single_scaffold_candidates = 0;
    std::uint64_t multi_scaffold_candidates = 0;
};

struct MarkedRegeneratedTopology {
    bool feasible = false;
    Failure failure = Failure::None;
    Tree topology;
    std::uint64_t ordinary_edges = 0;
    std::uint64_t residual_overfull_edges = 0;
    std::vector<overflow_trunk::Trunk> residual_overfull_trunks;
};

struct SparseVisitTelemetry {
    bool feasible = false;
    bool completed = false;
    Failure failure = Failure::None;
    std::uint64_t ordinary_components = 0;
    std::uint64_t root_assignments = 0;
    std::uint64_t candidates_generated = 0;
    std::uint64_t duplicate_topologies = 0;
    std::uint64_t unreachable_assignments = 0;
    std::uint64_t generated_cycles = 0;
    std::uint64_t generated_disconnected = 0;
    std::uint64_t residual_components = 0;
    std::uint64_t residual_boundary_points = 0;
    std::uint64_t graph_vertices = 0;
    std::uint64_t graph_edges = 0;
    std::uint64_t dijkstra_roots = 0;
    std::uint64_t dijkstra_searches = 0;
    std::uint64_t dijkstra_visited_states = 0;
    std::uint64_t hot_baseline_cache_hits = 0;
    std::uint64_t hot_baseline_cache_misses = 0;
    std::uint64_t full_planar_units_scanned = 0;
    std::uint64_t old_image_planar_units_recomputed = 0;
};

enum class VisitControl : unsigned char { Continue = 0, Stop };

namespace detail {

class Dsu {
  public:
    explicit Dsu(std::size_t size) : parent_(size), rank_(size, 0) {
        for (std::size_t index = 0; index < size; ++index)
            parent_[index] = index;
    }

    std::size_t find(std::size_t value) {
        if (parent_[value] != value) parent_[value] = find(parent_[value]);
        return parent_[value];
    }

    bool unite(std::size_t lhs, std::size_t rhs) {
        lhs = find(lhs);
        rhs = find(rhs);
        if (lhs == rhs) return false;
        if (rank_[lhs] < rank_[rhs]) std::swap(lhs, rhs);
        parent_[rhs] = lhs;
        if (rank_[lhs] == rank_[rhs]) ++rank_[lhs];
        return true;
    }

  private:
    std::vector<std::size_t> parent_;
    std::vector<unsigned char> rank_;
};

inline TopologyClass classifyTopology(const Tree& input) {
    if (input.nodes.empty()) return TopologyClass::Invalid;
    std::vector<overflow_trunk::Node> nodes = input.nodes;
    std::sort(nodes.begin(), nodes.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });
    std::map<StableId, std::size_t> node_index;
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        if (!node_index.emplace(nodes[index].stable_id, index).second)
            return TopologyClass::Invalid;
    }
    std::set<StableId> edge_ids;
    Dsu dsu(nodes.size());
    bool cyclic = false;
    for (const overflow_trunk::Edge& edge : input.edges) {
        if (!edge_ids.insert(edge.stable_id).second ||
            edge.first == edge.second)
            return TopologyClass::Invalid;
        const auto first = node_index.find(edge.first);
        const auto second = node_index.find(edge.second);
        if (first == node_index.end() || second == node_index.end())
            return TopologyClass::Invalid;
        if (!dsu.unite(first->second, second->second)) cyclic = true;
    }
    std::set<std::size_t> components;
    for (std::size_t index = 0; index < nodes.size(); ++index)
        components.insert(dsu.find(index));
    const bool connected = components.size() == 1;
    if (connected)
        return cyclic ? TopologyClass::ConnectedCyclic
                      : TopologyClass::ConnectedAcyclic;
    return cyclic ? TopologyClass::DisconnectedCyclic
                  : TopologyClass::DisconnectedAcyclic;
}

inline bool isDisconnected(TopologyClass topology) {
    return topology == TopologyClass::DisconnectedAcyclic ||
           topology == TopologyClass::DisconnectedCyclic;
}

inline bool isCyclic(TopologyClass topology) {
    return topology == TopologyClass::ConnectedCyclic ||
           topology == TopologyClass::DisconnectedCyclic;
}

inline void canonicalizeTree(Tree& tree) {
    std::sort(tree.nodes.begin(), tree.nodes.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });
    for (auto& edge : tree.edges) {
        if (edge.second < edge.first) std::swap(edge.first, edge.second);
    }
    std::sort(tree.edges.begin(), tree.edges.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });
}

inline bool finiteNonnegative(double value) {
    return std::isfinite(value) && value >= 0.0;
}

inline bool rangeValid(const overflow_trunk::DieGridRange& range) {
    return range.die >= 0 && range.min_x >= 0 && range.min_y >= 0 &&
           range.min_x <= range.max_x && range.min_y <= range.max_y;
}

inline std::pair<std::pair<int, int>, std::pair<int, int>>
resourceEndpoints(const AuthoritativeWireResource& resource) {
    const std::pair<int, int> first{resource.x, resource.y};
    const std::pair<int, int> second =
        resource.direction == Direction::Horizontal
            ? std::make_pair(resource.x + 1, resource.y)
            : std::make_pair(resource.x, resource.y + 1);
    return {first, second};
}

inline bool resourceLiesOnEdge(
    const AuthoritativeWireResource& resource,
    const overflow_trunk::Edge& edge,
    const std::map<StableId, const overflow_trunk::Node*>& nodes) {
    const auto first_it = nodes.find(edge.first);
    const auto second_it = nodes.find(edge.second);
    if (first_it == nodes.end() || second_it == nodes.end()) return false;
    const auto& first = *first_it->second;
    const auto& second = *second_it->second;
    if (first.die != resource.die || second.die != resource.die)
        return false;
    const auto endpoints = resourceEndpoints(resource);
    if (resource.direction == Direction::Horizontal) {
        if (first.y != second.y || first.y != resource.y) return false;
        const auto bounds = std::minmax(first.x, second.x);
        return endpoints.first.first >= bounds.first &&
               endpoints.second.first <= bounds.second;
    }
    if (first.x != second.x || first.x != resource.x) return false;
    const auto bounds = std::minmax(first.y, second.y);
    return endpoints.first.second >= bounds.first &&
           endpoints.second.second <= bounds.second;
}

inline std::vector<std::int64_t> topologyKey(const Tree& input) {
    Tree tree = input;
    canonicalizeTree(tree);
    std::vector<std::int64_t> key;
    key.reserve(2 + tree.nodes.size() * 6 + tree.edges.size() * 7);
    key.push_back(static_cast<std::int64_t>(tree.nodes.size()));
    key.push_back(static_cast<std::int64_t>(tree.edges.size()));
    for (const auto& node : tree.nodes) {
        key.push_back(static_cast<std::int64_t>(node.stable_id));
        key.push_back(node.die);
        key.push_back(node.x);
        key.push_back(node.y);
        key.push_back(node.hard_terminal ? 1 : 0);
        key.push_back(node.source_stable_id
                          ? static_cast<std::int64_t>(*node.source_stable_id)
                          : -1);
    }
    for (const auto& edge : tree.edges) {
        key.push_back(static_cast<std::int64_t>(edge.stable_id));
        key.push_back(static_cast<std::int64_t>(edge.first));
        key.push_back(static_cast<std::int64_t>(edge.second));
        key.push_back(edge.overfull ? 1 : 0);
        key.push_back(edge.immutable_connector ? 1 : 0);
        key.push_back(edge.source_stable_id
                          ? static_cast<std::int64_t>(*edge.source_stable_id)
                          : -1);
        key.push_back(0);
    }
    return key;
}

inline std::uint64_t stableCandidateId(CandidateFamily family,
                                       const Tree& tree) {
    std::uint64_t hash = 1469598103934665603ULL;
    const auto mix = [&](std::uint64_t value, std::uint64_t& state) {
        for (unsigned shift = 0; shift < 64; shift += 8) {
            state ^= (value >> shift) & 0xffULL;
            state *= 1099511628211ULL;
        }
    };
    mix(static_cast<std::uint64_t>(family), hash);
    for (std::int64_t value : topologyKey(tree))
        mix(static_cast<std::uint64_t>(value), hash);
    return hash;
}

inline bool captureTelemetryClosureValid(const CapturedEpoch& epoch) {
    if (!epoch.feasible || !epoch.snapshot.valid() ||
        !epoch.old_image.valid() || !epoch.shared_authority ||
        !epoch.shared_authority->feasible)
        return false;
    const CaptureTelemetry& stats = epoch.telemetry;
    if (stats.tree_nodes != epoch.marked_pre_rip_tree.nodes.size() ||
        stats.tree_edges != epoch.marked_pre_rip_tree.edges.size() ||
        stats.authoritative_resources !=
            epoch.shared_authority->resources.size() ||
        stats.old_image_resources != epoch.old_image.demand().size() ||
        stats.connected_overfull_trunks !=
            epoch.pre_rip_overfull_trunks.size() ||
        stats.pre_rip_overfull_source_edges > stats.ordinary_source_edges ||
        !std::isfinite(stats.pre_rip_total_overflow) ||
        !std::isfinite(stats.residual_total_overflow) ||
        stats.pre_rip_total_overflow < 0.0L ||
        stats.residual_total_overflow < 0.0L)
        return false;
    return true;
}

inline long double overflow(long double demand, long double capacity) {
    return std::max(0.0L, demand - capacity);
}

}  // namespace detail

inline TopologyClass classifyTopology(const Tree& tree) {
    return detail::classifyTopology(tree);
}

inline bool captureTelemetryClosureValid(const CapturedEpoch& epoch) {
    return detail::captureTelemetryClosureValid(epoch);
}

inline SharedAuthoritativeResourceAuthorityPtr
buildSharedAuthoritativeResourceAuthority(
    const std::vector<AuthoritativeWireResource>& input_resources,
    ResidualRevision revision) {
    auto authority =
        std::make_shared<SharedAuthoritativeResourceAuthority>();
    authority->revision = revision;
    std::vector<initial_route_residual_math::ResidualEdgeState>
        snapshot_entries;
    snapshot_entries.reserve(input_resources.size());
    for (const AuthoritativeWireResource& resource : input_resources) {
        if (resource.resource_id < 0 || resource.die < 0 ||
            resource.layer < 0 || resource.x < 0 || resource.y < 0 ||
            !detail::finiteNonnegative(resource.demand) ||
            !detail::finiteNonnegative(resource.capacity) ||
            !detail::finiteNonnegative(resource.candidate_demand)) {
            authority->failure = Failure::InvalidResource;
            return authority;
        }
        if (!authority->resources
                 .emplace(resource.resource_id, resource).second) {
            authority->failure = Failure::DuplicateResourceId;
            return authority;
        }
        snapshot_entries.push_back(
            {resource.resource_id, resource.die,
             resource.demand, resource.capacity});
        authority->pre_rip_total_overflow += detail::overflow(
            static_cast<long double>(resource.demand),
            static_cast<long double>(resource.capacity));
        if (!resource.routable) continue;
        const PlanarResourceUnitKey key{
            resource.die, resource.direction, resource.x, resource.y};
        authority->resources_by_planar_unit[key].push_back(
            resource.resource_id);
    }
    for (auto& entry : authority->resources_by_planar_unit) {
        std::sort(entry.second.begin(), entry.second.end(),
                  [&](ResourceId lhs, ResourceId rhs) {
                      const auto& left = authority->resources.at(lhs);
                      const auto& right = authority->resources.at(rhs);
                      return std::tie(left.layer, left.resource_id) <
                             std::tie(right.layer, right.resource_id);
                  });
    }
    authority->snapshot =
        initial_route_residual_math::canonicalizeResidualSnapshot(
            snapshot_entries, revision);
    if (!authority->snapshot.valid()) {
        authority->failure = Failure::InvalidResource;
        return authority;
    }
    authority->feasible = true;
    authority->failure = Failure::None;
    return authority;
}

inline const SharedAuthoritativeResourceAuthority::ResourceMap&
authoritativeResources(const CapturedEpoch& epoch) {
    static const SharedAuthoritativeResourceAuthority::ResourceMap empty;
    return epoch.shared_authority ? epoch.shared_authority->resources : empty;
}

inline double candidateDemandFor(
    const CapturedEpoch& epoch,
    const AuthoritativeWireResource& resource) {
    if (!epoch.candidate_demand_by_layer.empty()) {
        const auto found =
            epoch.candidate_demand_by_layer.find(resource.layer);
        return found == epoch.candidate_demand_by_layer.end()
                   ? 0.0
                   : found->second;
    }
    return resource.candidate_demand;
}

inline CapturedEpoch capturePostInitialEpoch(const CaptureInput& input) {
    CapturedEpoch result;
    result.source_topology = detail::classifyTopology(input.current_tree);
    if (result.source_topology == TopologyClass::Invalid) {
        result.failure = Failure::InvalidTopology;
        return result;
    }
    if (detail::isCyclic(result.source_topology)) {
        result.failure = Failure::CyclicTopology;
        return result;
    }
    if (detail::isDisconnected(result.source_topology)) {
        result.failure = Failure::DisconnectedTopology;
        return result;
    }

    result.marked_pre_rip_tree = input.current_tree;
    detail::canonicalizeTree(result.marked_pre_rip_tree);
    result.telemetry.tree_nodes = result.marked_pre_rip_tree.nodes.size();
    result.telemetry.tree_edges = result.marked_pre_rip_tree.edges.size();

    std::set<int> range_dies;
    result.grid_ranges = input.grid_ranges;
    std::sort(result.grid_ranges.begin(), result.grid_ranges.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.die < rhs.die;
              });
    for (const auto& range : result.grid_ranges) {
        if (!detail::rangeValid(range) ||
            !range_dies.insert(range.die).second) {
            result.failure = Failure::InvalidGridRange;
            return result;
        }
    }

    result.shared_authority = input.shared_authority;
    if (result.shared_authority &&
        !input.authoritative_resources.empty()) {
        result.failure = Failure::InvalidResource;
        return result;
    }
    if (!result.shared_authority) {
        result.shared_authority =
            buildSharedAuthoritativeResourceAuthority(
                input.authoritative_resources, input.revision);
    }
    if (!result.shared_authority || !result.shared_authority->feasible ||
        result.shared_authority->revision != input.revision ||
        !result.shared_authority->snapshot.valid()) {
        result.failure = Failure::InvalidResource;
        return result;
    }
    result.snapshot = result.shared_authority->snapshot;
    result.candidate_demand_by_layer = input.candidate_demand_by_layer;
    for (const auto& entry : result.candidate_demand_by_layer) {
        if (entry.first < 0 || !detail::finiteNonnegative(entry.second)) {
            result.failure = Failure::InvalidResource;
            return result;
        }
    }
    result.telemetry.authoritative_resources =
        result.shared_authority->resources.size();
    result.telemetry.pre_rip_total_overflow =
        result.shared_authority->pre_rip_total_overflow;

    result.old_image =
        initial_route_residual_math::canonicalizeDemandImage(
            input.old_net_image);
    if (!result.old_image.valid()) {
        result.failure = Failure::InvalidOldImage;
        return result;
    }
    result.telemetry.old_image_resources = result.old_image.demand().size();
    const auto removal = initial_route_residual_math::canonicalOldRemovalRelief(
        result.snapshot, result.old_image);
    if (!removal.valid()) {
        result.failure =
            removal.error ==
                    initial_route_residual_math::ResidualMathError::
                        OldDemandNotContained
                ? Failure::OldDemandNotContained
                : Failure::InvalidOldImage;
        return result;
    }
    result.telemetry.residual_total_overflow =
        removal.background.global.total_overflow;

    std::map<StableId, overflow_trunk::Edge*> edge_by_id;
    std::map<StableId, const overflow_trunk::Node*> node_by_id;
    for (const auto& node : result.marked_pre_rip_tree.nodes)
        node_by_id.emplace(node.stable_id, &node);
    for (auto& edge : result.marked_pre_rip_tree.edges) {
        edge.overfull = false;
        edge_by_id.emplace(edge.stable_id, &edge);
    }

    for (SourceEdgeResourceBinding binding : input.source_edge_resources) {
        std::sort(binding.resource_ids.begin(), binding.resource_ids.end());
        binding.resource_ids.erase(
            std::unique(binding.resource_ids.begin(),
                        binding.resource_ids.end()),
            binding.resource_ids.end());
        const auto edge = edge_by_id.find(binding.source_edge_id);
        if (edge == edge_by_id.end()) {
            result.failure = Failure::UnknownBoundEdge;
            return result;
        }
        if (!result.resources_by_source_edge
                 .emplace(binding.source_edge_id, binding.resource_ids)
                 .second) {
            result.failure = Failure::DuplicateEdgeBinding;
            return result;
        }
        if (edge->second->immutable_connector) {
            if (!binding.resource_ids.empty()) {
                result.failure = Failure::InvalidBoundGeometry;
                return result;
            }
            continue;
        }
        ++result.telemetry.ordinary_source_edges;
        if (binding.resource_ids.empty()) {
            result.failure = Failure::MissingEdgeBinding;
            return result;
        }
        std::optional<bool> binding_overfull;
        for (ResourceId resource_id : binding.resource_ids) {
            const auto& resources = authoritativeResources(result);
            const auto resource = resources.find(resource_id);
            if (resource == resources.end()) {
                result.failure = Failure::UnknownBoundResource;
                return result;
            }
            if (!detail::resourceLiesOnEdge(resource->second, *edge->second,
                                            node_by_id)) {
                result.failure = Failure::InvalidBoundGeometry;
                return result;
            }
            const auto old = result.old_image.demand().find(resource_id);
            if (old == result.old_image.demand().end() || old->second <= 0.0) {
                result.failure = Failure::MissingOldDemandForBoundResource;
                return result;
            }
            const bool overfull =
                resource->second.demand > resource->second.capacity;
            if (binding_overfull && *binding_overfull != overfull) {
                result.failure = Failure::MixedOverflowBinding;
                return result;
            }
            binding_overfull = overfull;
        }
        edge->second->overfull = binding_overfull.value_or(false);
        if (edge->second->overfull)
            ++result.telemetry.pre_rip_overfull_source_edges;
    }
    for (const auto& edge : result.marked_pre_rip_tree.edges) {
        if (!edge.immutable_connector &&
            result.resources_by_source_edge.count(edge.stable_id) == 0) {
            result.failure = Failure::MissingEdgeBinding;
            return result;
        }
    }

    const auto trunks = overflow_trunk::extractMaximalOverfullTrunks(
        result.marked_pre_rip_tree);
    if (!trunks.feasible) {
        result.failure = Failure::TrunkExtractionFailed;
        return result;
    }
    result.pre_rip_overfull_trunks = trunks.trunks;
    result.telemetry.connected_overfull_trunks = trunks.trunks.size();
    result.feasible = true;
    result.failure = Failure::None;
    if (!detail::captureTelemetryClosureValid(result)) {
        result.feasible = false;
        result.failure = Failure::InvalidResource;
    }
    return result;
}

// Mark a regenerated base on the same net-ripped residual used to construct
// it.  For each hinted physical resource e this evaluates
//
//   (D_e - r_old,e) + r_base,e > C_e,
//
// not the stale pre-rip D_e > C_e predicate.  A logical edge spanning mixed
// statuses is rejected: callers must split such geometry before claiming an
// exact overfull trunk.
inline MarkedRegeneratedTopology markRegeneratedResidualOverfullTrunks(
    const CapturedEpoch& epoch,
    const TopologyCandidate& base) {
    MarkedRegeneratedTopology result;
    if (!epoch.feasible || !detail::captureTelemetryClosureValid(epoch) ||
        base.family != CandidateFamily::SparseResidualRegeneration ||
        detail::classifyTopology(base.topology) !=
            TopologyClass::ConnectedAcyclic) {
        result.failure = Failure::InvalidTopology;
        return result;
    }

    std::map<StableId, std::vector<ResourceId>> hints_by_edge;
    for (const auto& hint : base.edge_resource_hints) {
        std::vector<ResourceId> resource_ids = hint.resource_ids;
        std::sort(resource_ids.begin(), resource_ids.end());
        resource_ids.erase(
            std::unique(resource_ids.begin(), resource_ids.end()),
            resource_ids.end());
        if (resource_ids.empty() ||
            !hints_by_edge.emplace(
                hint.topology_edge_id, std::move(resource_ids)).second) {
            result.failure = Failure::MissingEdgeBinding;
            return result;
        }
    }

    result.topology = base.topology;
    detail::canonicalizeTree(result.topology);
    for (auto& edge : result.topology.edges) {
        edge.overfull = false;
        if (edge.immutable_connector) continue;
        ++result.ordinary_edges;
        const auto hint = hints_by_edge.find(edge.stable_id);
        if (hint == hints_by_edge.end()) {
            result.failure = Failure::MissingEdgeBinding;
            return result;
        }
        std::optional<bool> edge_overfull;
        for (ResourceId resource_id : hint->second) {
            const auto resource = authoritativeResources(epoch).find(
                resource_id);
            if (resource == authoritativeResources(epoch).end() ||
                !resource->second.routable) {
                result.failure = Failure::UnknownBoundResource;
                return result;
            }
            const auto old = epoch.old_image.demand().find(resource_id);
            const long double old_demand =
                old == epoch.old_image.demand().end()
                    ? 0.0L
                    : static_cast<long double>(old->second);
            long double background =
                static_cast<long double>(resource->second.demand) -
                old_demand;
            const long double roundoff =
                64.0L * std::numeric_limits<double>::epsilon() *
                std::max(1.0L, std::fabs(static_cast<long double>(
                                   resource->second.demand)));
            const double candidate_demand =
                candidateDemandFor(epoch, resource->second);
            if (background < -roundoff ||
                !std::isfinite(candidate_demand) ||
                !(candidate_demand > 0.0)) {
                result.failure = Failure::OldDemandNotContained;
                return result;
            }
            if (background < 0.0L) background = 0.0L;
            const bool resource_overfull =
                background + static_cast<long double>(candidate_demand) >
                static_cast<long double>(resource->second.capacity);
            if (edge_overfull && *edge_overfull != resource_overfull) {
                result.failure = Failure::MixedOverflowBinding;
                return result;
            }
            edge_overfull = resource_overfull;
        }
        edge.overfull = edge_overfull.value_or(false);
        if (edge.overfull) ++result.residual_overfull_edges;
    }

    const auto trunks = overflow_trunk::extractMaximalOverfullTrunks(
        result.topology);
    if (!trunks.feasible) {
        result.failure = Failure::TrunkExtractionFailed;
        return result;
    }
    result.residual_overfull_trunks = trunks.trunks;
    result.feasible = true;
    result.failure = Failure::None;
    return result;
}

// Convert one nested edge-shift proposal back into the sparse regenerated
// family.  Every generated ordinary edge inherits only the layer-seed
// provenance of its exact source edge; geometry comes from the shifted tree
// and is re-materialized/replayed by the whole-net DP.
inline TopologyCandidate makeShiftedSparseResidualCandidate(
    const TopologyCandidate& marked_base,
    const overflow_trunk::Proposal& proposal,
    Failure& failure) {
    TopologyCandidate candidate;
    failure = Failure::None;
    if (marked_base.family != CandidateFamily::SparseResidualRegeneration ||
        detail::classifyTopology(marked_base.topology) !=
            TopologyClass::ConnectedAcyclic ||
        detail::classifyTopology(proposal.tree) !=
            TopologyClass::ConnectedAcyclic ||
        proposal.scaffold_placements.empty()) {
        failure = Failure::InvalidTopology;
        return candidate;
    }
    std::map<StableId, std::vector<ResourceId>> base_hints;
    for (const auto& hint : marked_base.edge_resource_hints) {
        if (hint.resource_ids.empty() ||
            !base_hints.emplace(
                hint.topology_edge_id, hint.resource_ids).second) {
            failure = Failure::MissingEdgeBinding;
            return {};
        }
    }

    candidate.family = CandidateFamily::ShiftedSparseResidualScaffold;
    candidate.topology = proposal.tree;
    candidate.scaffold_placements = proposal.scaffold_placements;
    candidate.generator_resource_hints =
        marked_base.generator_resource_hints;
    candidate.sparse_graph_evidence = marked_base.sparse_graph_evidence;
    for (const auto& edge : candidate.topology.edges) {
        if (edge.immutable_connector) continue;
        const StableId source_id =
            edge.source_stable_id.value_or(edge.stable_id);
        const auto source = base_hints.find(source_id);
        if (source == base_hints.end()) {
            failure = Failure::MissingEdgeBinding;
            return {};
        }
        candidate.edge_resource_hints.push_back(
            {edge.stable_id, source->second});
    }
    std::sort(candidate.edge_resource_hints.begin(),
              candidate.edge_resource_hints.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.topology_edge_id < rhs.topology_edge_id;
              });
    candidate.stable_candidate_id = detail::stableCandidateId(
        candidate.family, candidate.topology);
    return candidate;
}

template <typename Visitor>
ShiftVisitTelemetry visitShiftedScaffoldCandidates(
    const CapturedEpoch& epoch,
    Visitor&& visitor) {
    ShiftVisitTelemetry stats;
    if (!epoch.feasible || !detail::captureTelemetryClosureValid(epoch)) {
        stats.failure = Failure::InvalidResource;
        return stats;
    }
    stats.connected_trunks = epoch.pre_rip_overfull_trunks.size();
    const auto visit = overflow_trunk::visitOverflowTrunkProposals(
        epoch.marked_pre_rip_tree, epoch.grid_ranges,
        [&](overflow_trunk::Proposal proposal) {
            TopologyCandidate candidate;
            candidate.family = CandidateFamily::ShiftedOverfullScaffold;
            candidate.topology = std::move(proposal.tree);
            candidate.scaffold_placements =
                std::move(proposal.scaffold_placements);
            candidate.stable_candidate_id = detail::stableCandidateId(
                candidate.family, candidate.topology);
            ++stats.candidates_generated;
            if (candidate.scaffold_placements.size() > 1)
                ++stats.multi_scaffold_candidates;
            else
                ++stats.single_scaffold_candidates;
            return visitor(std::move(candidate)) == VisitControl::Stop
                       ? overflow_trunk::ProposalVisitControl::Stop
                       : overflow_trunk::ProposalVisitControl::Continue;
        });
    stats.feasible = visit.feasible;
    stats.completed = visit.completed;
    if (!visit.feasible) stats.failure = Failure::TrunkExtractionFailed;
    return stats;
}

template <typename Materializer>
ScoredCandidate scoreCandidateOnExactResidual(
    const CapturedEpoch& epoch,
    TopologyCandidate candidate,
    Materializer&& materializer,
    ExactScoreTelemetry* telemetry = nullptr) {
    ScoredCandidate result;
    result.candidate = std::move(candidate);
    if (telemetry != nullptr) ++telemetry->candidates_seen;
    const TopologyClass topology =
        detail::classifyTopology(result.candidate.topology);
    if (topology == TopologyClass::Invalid) {
        result.failure = Failure::InvalidTopology;
        if (telemetry != nullptr) ++telemetry->invalid_topology_rejects;
        return result;
    }
    if (detail::isCyclic(topology)) {
        result.failure = Failure::GeneratedCycle;
        if (telemetry != nullptr) ++telemetry->cycle_rejects;
        return result;
    }
    if (detail::isDisconnected(topology)) {
        result.failure = Failure::GeneratedDisconnected;
        if (telemetry != nullptr) ++telemetry->disconnected_rejects;
        return result;
    }
    CandidateMaterialization materialized = materializer(result.candidate);
    if (!materialized.feasible) {
        result.failure = Failure::MaterializationRejected;
        if (telemetry != nullptr) ++telemetry->materialization_rejects;
        return result;
    }
    result.after_image =
        initial_route_residual_math::canonicalizeDemandImage(
            materialized.complete_after_image);
    result.exact = initial_route_residual_math::evaluateExactReplacement(
        epoch.snapshot, epoch.old_image, result.after_image);
    if (!result.exact.valid()) {
        result.failure = Failure::ExactScoreRejected;
        if (telemetry != nullptr) ++telemetry->exact_score_rejects;
        return result;
    }
    result.ranking =
        initial_route_residual_math::makeResidualCandidateRankingKey(
            result.exact, result.after_image,
            result.candidate.stable_candidate_id);
    result.feasible = result.ranking.valid;
    result.failure = result.feasible ? Failure::None
                                     : Failure::ExactScoreRejected;
    if (telemetry != nullptr) {
        if (result.feasible) ++telemetry->exact_feasible;
        if (result.feasible && result.exact.strictlyImprovesTof())
            ++telemetry->strict_tof_improving;
        if (!result.feasible) ++telemetry->exact_score_rejects;
    }
    return result;
}

namespace detail {

struct OrdinaryComponent {
    std::size_t canonical_index = 0;
    int die = -1;
    std::vector<StableId> member_node_ids;
    std::vector<StableId> terminal_node_ids;
};

struct SparseComponentDomain {
    std::vector<OrdinaryComponent> components;
    std::map<StableId, const overflow_trunk::Node*> nodes;
    std::vector<overflow_trunk::Edge> immutable_edges;
};

inline bool buildSparseComponentDomain(const CapturedEpoch& epoch,
                                       SparseComponentDomain& output,
                                       Failure& failure) {
    output = {};
    failure = Failure::None;
    const Tree& tree = epoch.marked_pre_rip_tree;
    std::vector<overflow_trunk::Node> nodes = tree.nodes;
    std::sort(nodes.begin(), nodes.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.stable_id < rhs.stable_id;
    });
    std::map<StableId, std::size_t> node_index;
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        node_index.emplace(nodes[index].stable_id, index);
        output.nodes.emplace(nodes[index].stable_id,
                             &tree.nodes[static_cast<std::size_t>(
                                 std::find_if(
                                     tree.nodes.begin(), tree.nodes.end(),
                                     [&](const auto& value) {
                                         return value.stable_id ==
                                                nodes[index].stable_id;
                                     }) -
                                 tree.nodes.begin())]);
    }

    Dsu dsu(nodes.size());
    std::set<StableId> terminals;
    for (const auto& node : tree.nodes) {
        if (node.hard_terminal) terminals.insert(node.stable_id);
    }
    for (const auto& edge : tree.edges) {
        const auto first = node_index.find(edge.first);
        const auto second = node_index.find(edge.second);
        if (first == node_index.end() || second == node_index.end()) {
            failure = Failure::InvalidTopology;
            return false;
        }
        const auto& first_node = nodes[first->second];
        const auto& second_node = nodes[second->second];
        if (edge.immutable_connector || first_node.die != second_node.die) {
            output.immutable_edges.push_back(edge);
            terminals.insert(edge.first);
            terminals.insert(edge.second);
        } else {
            dsu.unite(first->second, second->second);
        }
    }

    std::map<std::size_t, OrdinaryComponent> component_by_root;
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        const std::size_t root = dsu.find(index);
        OrdinaryComponent& component = component_by_root[root];
        if (component.die < 0) component.die = nodes[index].die;
        if (component.die != nodes[index].die) {
            failure = Failure::InvalidTopology;
            return false;
        }
        component.member_node_ids.push_back(nodes[index].stable_id);
        if (terminals.count(nodes[index].stable_id) != 0)
            component.terminal_node_ids.push_back(nodes[index].stable_id);
    }
    for (auto& entry : component_by_root) {
        OrdinaryComponent component = std::move(entry.second);
        std::sort(component.member_node_ids.begin(),
                  component.member_node_ids.end());
        std::sort(component.terminal_node_ids.begin(),
                  component.terminal_node_ids.end());
        if (component.terminal_node_ids.empty()) {
            failure = Failure::MissingSparseTerminal;
            return false;
        }
        output.components.push_back(std::move(component));
    }
    std::sort(output.components.begin(), output.components.end(),
              [](const auto& lhs, const auto& rhs) {
                  return std::make_tuple(lhs.die, lhs.terminal_node_ids,
                                         lhs.member_node_ids) <
                         std::make_tuple(rhs.die, rhs.terminal_node_ids,
                                         rhs.member_node_ids);
              });
    for (std::size_t index = 0; index < output.components.size(); ++index)
        output.components[index].canonical_index = index;
    std::sort(output.immutable_edges.begin(), output.immutable_edges.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });
    return true;
}

using PlanarUnitKey = PlanarResourceUnitKey;

struct SparseResourceIndex {
    SharedAuthoritativeResourceAuthorityPtr authority;
    bool feasible = false;
    std::set<PlanarUnitKey> residual_overflow_units;
    TopologyCandidate::SparseGraphEvidence sparse_graph_evidence;
};

inline long double oldDemandAt(const CapturedEpoch& epoch,
                               ResourceId resource_id) {
    const auto found = epoch.old_image.demand().find(resource_id);
    return found == epoch.old_image.demand().end()
               ? 0.0L
               : static_cast<long double>(found->second);
}

inline long double residualDemandAt(
    const CapturedEpoch& epoch,
    const AuthoritativeWireResource& resource) {
    const long double residual =
        static_cast<long double>(resource.demand) -
        oldDemandAt(epoch, resource.resource_id);
    return residual < 0.0L ? 0.0L : residual;
}

struct UnitResourceChoice {
    ResourceId resource_id = -1;
    int layer = -1;
    double candidate_demand = 0.0;
    long double overflow_increment = 0.0L;
};

inline bool unitChoiceLess(const UnitResourceChoice& lhs,
                           const UnitResourceChoice& rhs) {
    return std::tie(lhs.overflow_increment, lhs.candidate_demand,
                    lhs.layer, lhs.resource_id) <
           std::tie(rhs.overflow_increment, rhs.candidate_demand,
                    rhs.layer, rhs.resource_id);
}

inline std::optional<UnitResourceChoice> chooseUnitResourceImpl(
    const CapturedEpoch& epoch,
    const SparseResourceIndex& resources,
    const PlanarUnitKey& unit,
    bool subtract_old_image) {
    if (!resources.authority) return std::nullopt;
    const auto choices =
        resources.authority->resources_by_planar_unit.find(unit);
    if (choices ==
        resources.authority->resources_by_planar_unit.end())
        return std::nullopt;
    std::optional<UnitResourceChoice> best;
    for (ResourceId resource_id : choices->second) {
        const auto found = resources.authority->resources.find(resource_id);
        if (found == resources.authority->resources.end()) return std::nullopt;
        const AuthoritativeWireResource& resource = found->second;
        const double candidate_demand = candidateDemandFor(epoch, resource);
        if (!(candidate_demand > 0.0) || !std::isfinite(candidate_demand))
            continue;
        const long double background = subtract_old_image
            ? residualDemandAt(epoch, resource)
            : static_cast<long double>(resource.demand);
        const long double capacity = resource.capacity;
        UnitResourceChoice choice;
        choice.resource_id = resource.resource_id;
        choice.layer = resource.layer;
        choice.candidate_demand = candidate_demand;
        choice.overflow_increment =
            overflow(background + candidate_demand, capacity) -
            overflow(background, capacity);
        if (!best || unitChoiceLess(choice, *best)) best = choice;
    }
    return best;
}

inline std::optional<UnitResourceChoice> chooseUnitResource(
    const CapturedEpoch& epoch,
    const SparseResourceIndex& resources,
    const PlanarUnitKey& unit) {
    return chooseUnitResourceImpl(epoch, resources, unit, true);
}

inline std::optional<CandidateDemandSignature> candidateDemandSignature(
    const CapturedEpoch& epoch) {
    if (epoch.candidate_demand_by_layer.empty()) return std::nullopt;
    CandidateDemandSignature signature;
    signature.layer_value_bits.reserve(
        epoch.candidate_demand_by_layer.size());
    for (const auto& entry : epoch.candidate_demand_by_layer) {
        if (!std::isfinite(entry.second) || entry.second < 0.0)
            return std::nullopt;
        std::uint64_t bits = 0;
        static_assert(sizeof(bits) == sizeof(entry.second),
                      "double signature width mismatch");
        std::memcpy(&bits, &entry.second, sizeof(bits));
        signature.layer_value_bits.push_back({entry.first, bits});
    }
    return signature;
}

inline std::shared_ptr<const SharedHotUnitBaseline>
getOrBuildSharedHotUnitBaseline(
    const CapturedEpoch& epoch,
    const SparseResourceIndex& resources,
    bool& cache_hit) {
    cache_hit = false;
    if (!resources.authority || !resources.authority->feasible)
        return {};
    const auto signature = candidateDemandSignature(epoch);
    if (signature) {
        std::lock_guard<std::mutex> lock(
            resources.authority->hot_unit_cache_mutex);
        const auto existing =
            resources.authority->hot_unit_baseline_by_signature.find(
                *signature);
        if (existing !=
            resources.authority->hot_unit_baseline_by_signature.end()) {
            cache_hit = true;
            return existing->second;
        }
        auto baseline = std::make_shared<SharedHotUnitBaseline>();
        if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
            if (resources.authority->resources_by_planar_unit.size() >
                static_cast<std::size_t>(
                    std::numeric_limits<std::uint64_t>::max()))
                return {};
        }
        baseline->planar_units_scanned =
            static_cast<std::uint64_t>(
                resources.authority->resources_by_planar_unit.size());
        for (const auto& entry :
             resources.authority->resources_by_planar_unit) {
            const auto choice = chooseUnitResourceImpl(
                epoch, resources, entry.first, false);
            if (choice && choice->overflow_increment > 0.0L)
                baseline->marginal_overflow_units.push_back(entry.first);
        }
        baseline->feasible = true;
        resources.authority->hot_unit_baseline_by_signature.emplace(
            *signature, baseline);
        return baseline;
    }

    // Legacy focused-test captures may carry candidate demand per resource
    // rather than a production layer signature.  They remain correct but are
    // intentionally not inserted into the shared production cache.
    auto baseline = std::make_shared<SharedHotUnitBaseline>();
    if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
        if (resources.authority->resources_by_planar_unit.size() >
            static_cast<std::size_t>(
                std::numeric_limits<std::uint64_t>::max()))
            return {};
    }
    baseline->planar_units_scanned = static_cast<std::uint64_t>(
        resources.authority->resources_by_planar_unit.size());
    for (const auto& entry : resources.authority->resources_by_planar_unit) {
        const auto choice = chooseUnitResourceImpl(
            epoch, resources, entry.first, false);
        if (choice && choice->overflow_increment > 0.0L)
            baseline->marginal_overflow_units.push_back(entry.first);
    }
    baseline->feasible = true;
    return baseline;
}

inline SparseResourceIndex buildSparseResourceIndex(
    const CapturedEpoch& epoch) {
    SparseResourceIndex result;
    result.authority = epoch.shared_authority;
    if (!result.authority || !result.authority->feasible) return result;

    bool cache_hit = false;
    const auto baseline = getOrBuildSharedHotUnitBaseline(
        epoch, result, cache_hit);
    if (!baseline || !baseline->feasible) return result;
    result.residual_overflow_units.insert(
        baseline->marginal_overflow_units.begin(),
        baseline->marginal_overflow_units.end());
    if (cache_hit)
        result.sparse_graph_evidence.hot_baseline_cache_hits = 1;
    else {
        result.sparse_graph_evidence.hot_baseline_cache_misses = 1;
        result.sparse_graph_evidence.full_planar_units_scanned =
            baseline->planar_units_scanned;
    }

    std::set<PlanarUnitKey> old_image_units;
    for (const auto& demand : epoch.old_image.demand()) {
        const auto resource = result.authority->resources.find(demand.first);
        if (resource == result.authority->resources.end() ||
            !resource->second.routable)
            return {};
        old_image_units.insert(
            {resource->second.die, resource->second.direction,
             resource->second.x, resource->second.y});
    }
    if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
        if (old_image_units.size() > static_cast<std::size_t>(
                std::numeric_limits<std::uint64_t>::max()))
            return {};
    }
    result.sparse_graph_evidence.old_image_planar_units_recomputed =
        static_cast<std::uint64_t>(old_image_units.size());
    for (const PlanarUnitKey& unit : old_image_units) {
        const auto choice = chooseUnitResource(epoch, result, unit);
        if (choice && choice->overflow_increment > 0.0L)
            result.residual_overflow_units.insert(unit);
        else
            result.residual_overflow_units.erase(unit);
    }
    result.feasible = true;
    return result;
}

struct SparsePathCost {
    long double overflow_increment = 0.0L;
    std::uint64_t new_wire_units = 0;
    long double new_wire_demand = 0.0L;

    friend bool operator<(const SparsePathCost& lhs,
                          const SparsePathCost& rhs) {
        return std::tie(lhs.overflow_increment, lhs.new_wire_units,
                        lhs.new_wire_demand) <
               std::tie(rhs.overflow_increment, rhs.new_wire_units,
                        rhs.new_wire_demand);
    }
    friend bool operator==(const SparsePathCost& lhs,
                           const SparsePathCost& rhs) {
        return !(lhs < rhs) && !(rhs < lhs);
    }
};

inline SparsePathCost operator+(const SparsePathCost& lhs,
                                const SparsePathCost& rhs) {
    return {lhs.overflow_increment + rhs.overflow_increment,
            lhs.new_wire_units + rhs.new_wire_units,
            lhs.new_wire_demand + rhs.new_wire_demand};
}

struct SparseArc {
    bool feasible = false;
    SparsePathCost cost;
    std::vector<std::pair<PlanarUnitKey, UnitResourceChoice>> units;
};

inline SparseArc makeSparseArc(
    const CapturedEpoch& epoch,
    const SparseResourceIndex& resources,
    const residual_event_hanan::Graph& graph,
    std::size_t first_vertex,
    std::size_t second_vertex,
    const std::map<PlanarUnitKey, ResourceId>& occupied) {
    SparseArc result;
    const bool integrated = residual_event_hanan::
        visitExactPlanarUnitsBetween(
            graph, first_vertex, second_vertex,
            [&](const residual_event_hanan::PlanarUnitKey& graph_unit) {
                const PlanarUnitKey unit{
                    graph_unit.die,
                    graph_unit.direction ==
                            residual_event_hanan::Direction::Horizontal
                        ? Direction::Horizontal
                        : Direction::Vertical,
                    graph_unit.x, graph_unit.y};
                UnitResourceChoice choice;
                const auto already = occupied.find(unit);
                if (already != occupied.end()) {
                    const auto& authority = authoritativeResources(epoch);
                    const auto resource = authority.find(already->second);
                    if (resource == authority.end()) return false;
                    choice.resource_id = resource->second.resource_id;
                    choice.layer = resource->second.layer;
                    choice.candidate_demand =
                        candidateDemandFor(epoch, resource->second);
                    if (!(choice.candidate_demand > 0.0) ||
                        !std::isfinite(choice.candidate_demand))
                        return false;
                } else {
                    const auto selected =
                        chooseUnitResource(epoch, resources, unit);
                    if (!selected) return false;
                    choice = *selected;
                    result.cost.overflow_increment +=
                        choice.overflow_increment;
                    ++result.cost.new_wire_units;
                    result.cost.new_wire_demand += choice.candidate_demand;
                }
                result.units.push_back({unit, choice});
                return true;
            });
    result.feasible = integrated && !result.units.empty();
    return result;
}

class StableIdAllocator {
  public:
    explicit StableIdAllocator(std::set<StableId> used)
        : used_(std::move(used)) {}

    bool take(StableId& output) {
        while (used_.count(next_) != 0) {
            if (next_ == std::numeric_limits<StableId>::max()) return false;
            ++next_;
        }
        output = next_;
        used_.insert(output);
        if (next_ != std::numeric_limits<StableId>::max()) ++next_;
        return true;
    }

  private:
    std::set<StableId> used_;
    StableId next_ = 0;
};

using SparseGrid = residual_event_hanan::Graph;

inline std::optional<SparseGrid> buildSparseGrid(
    const CapturedEpoch& epoch,
    const SparseResourceIndex& resources,
    const OrdinaryComponent& component,
    const SparseComponentDomain& domain) {
    if (!resources.authority || !resources.feasible) return std::nullopt;
    residual_event_hanan::BuildInput input;
    input.die = component.die;
    for (StableId terminal_id : component.terminal_node_ids) {
        const auto terminal = domain.nodes.find(terminal_id);
        if (terminal == domain.nodes.end()) return std::nullopt;
        input.terminal_points.push_back(
            {terminal->second->x, terminal->second->y});
    }
    for (StableId node_id : component.member_node_ids) {
        const auto node = domain.nodes.find(node_id);
        if (node == domain.nodes.end()) return std::nullopt;
        input.current_tree_points.push_back(
            {node->second->x, node->second->y});
    }

    const auto range = std::find_if(
        epoch.grid_ranges.begin(), epoch.grid_ranges.end(),
        [&](const auto& value) { return value.die == component.die; });
    if (range == epoch.grid_ranges.end()) return std::nullopt;
    input.range = {range->min_x, range->max_x,
                   range->min_y, range->max_y};

    // The resource index starts from a revision+candidate-demand cached hot
    // baseline and has already recomputed exactly the units touched by this
    // net's old image.  Never rescan the full planar authority per net here.
    for (const auto& unit : resources.residual_overflow_units) {
        if (unit.die != component.die) continue;
        input.residual_overflow_units.push_back(
            {unit.die,
             unit.direction == Direction::Horizontal
                 ? residual_event_hanan::Direction::Horizontal
                 : residual_event_hanan::Direction::Vertical,
             unit.x, unit.y});
    }
    SparseGrid grid = residual_event_hanan::
        buildResidualCongestionEventHananGraph(std::move(input));
    if (!grid.feasible) return std::nullopt;
    return grid;
}

struct SparseDistance {
    bool reached = false;
    SparsePathCost cost;
    std::vector<std::size_t> signature;
    std::size_t predecessor = std::numeric_limits<std::size_t>::max();
    SparseArc predecessor_arc;
};

inline bool sparseDistanceLess(const SparsePathCost& lhs_cost,
                               const std::vector<std::size_t>& lhs_signature,
                               const SparsePathCost& rhs_cost,
                               const std::vector<std::size_t>& rhs_signature) {
    if (lhs_cost < rhs_cost) return true;
    if (rhs_cost < lhs_cost) return false;
    return lhs_signature < rhs_signature;
}

struct SparseQueueEntry {
    SparsePathCost cost;
    std::vector<std::size_t> signature;
    std::size_t vertex = 0;
};

struct SparseQueueGreater {
    bool operator()(const SparseQueueEntry& lhs,
                    const SparseQueueEntry& rhs) const {
        if (sparseDistanceLess(rhs.cost, rhs.signature,
                               lhs.cost, lhs.signature))
            return true;
        if (sparseDistanceLess(lhs.cost, lhs.signature,
                               rhs.cost, rhs.signature))
            return false;
        return lhs.vertex > rhs.vertex;
    }
};

inline std::vector<std::size_t> sparseNeighbors(const SparseGrid& grid,
                                                std::size_t vertex_id) {
    return grid.neighbors(vertex_id);
}

struct ComponentRegeneration {
    bool feasible = false;
    Failure failure = Failure::None;
    std::vector<overflow_trunk::Node> nodes;
    std::vector<overflow_trunk::Edge> edges;
    std::vector<ResourceId> resource_hints;
    std::vector<TopologyCandidate::EdgeResourceHint> edge_resource_hints;
    TopologyCandidate::SparseGraphEvidence sparse_graph_evidence;
};

inline bool mergeSparseGraphEvidence(
    TopologyCandidate::SparseGraphEvidence& destination,
    const TopologyCandidate::SparseGraphEvidence& source) noexcept {
    const auto add = [](std::uint64_t& value, std::uint64_t increment) {
        if (increment > std::numeric_limits<std::uint64_t>::max() - value)
            return false;
        value += increment;
        return true;
    };
    return add(destination.residual_components,
               source.residual_components) &&
           add(destination.residual_boundary_points,
               source.residual_boundary_points) &&
           add(destination.graph_vertices, source.graph_vertices) &&
           add(destination.graph_edges, source.graph_edges) &&
           add(destination.dijkstra_roots, source.dijkstra_roots) &&
           add(destination.dijkstra_searches, source.dijkstra_searches) &&
           add(destination.dijkstra_visited_states,
               source.dijkstra_visited_states) &&
           add(destination.hot_baseline_cache_hits,
               source.hot_baseline_cache_hits) &&
           add(destination.hot_baseline_cache_misses,
               source.hot_baseline_cache_misses) &&
           add(destination.full_planar_units_scanned,
               source.full_planar_units_scanned) &&
           add(destination.old_image_planar_units_recomputed,
               source.old_image_planar_units_recomputed);
}

inline ComponentRegeneration regenerateOneComponent(
    const CapturedEpoch& epoch,
    const SparseResourceIndex& resources,
    const SparseComponentDomain& domain,
    const OrdinaryComponent& component,
    const SparseGrid& grid,
    StableId root_terminal_id,
    StableIdAllocator& node_ids,
    StableIdAllocator& edge_ids) {
    ComponentRegeneration result;
    if (!grid.feasible) {
        result.failure = Failure::SparseDomainEmpty;
        return result;
    }
    result.sparse_graph_evidence.residual_components =
        grid.telemetry.residual_overflow_components;
    result.sparse_graph_evidence.residual_boundary_points =
        grid.telemetry.residual_boundary_points;
    result.sparse_graph_evidence.graph_vertices = grid.telemetry.vertices;
    result.sparse_graph_evidence.graph_edges =
        grid.telemetry.undirected_edges;
    result.sparse_graph_evidence.dijkstra_roots = 1;
    std::map<std::pair<int, int>, StableId> node_at_point;
    std::map<StableId, std::size_t> terminal_vertex;
    for (StableId terminal_id : component.terminal_node_ids) {
        const auto terminal = domain.nodes.find(terminal_id);
        if (terminal == domain.nodes.end()) {
            result.failure = Failure::MissingSparseTerminal;
            return result;
        }
        const std::pair<int, int> point{terminal->second->x,
                                       terminal->second->y};
        if (!node_at_point.emplace(point, terminal_id).second) {
            result.failure = Failure::CoincidentSparseTerminals;
            return result;
        }
        const auto vertex = grid.vertexAt(point.first, point.second);
        if (!vertex) {
            result.failure = Failure::MissingSparseTerminal;
            return result;
        }
        terminal_vertex.emplace(terminal_id, *vertex);
        result.nodes.push_back(*terminal->second);
    }
    const auto root = terminal_vertex.find(root_terminal_id);
    if (root == terminal_vertex.end()) {
        result.failure = Failure::MissingSparseTerminal;
        return result;
    }

    std::set<std::pair<std::size_t, std::size_t>> graph_edges;
    const auto increment_evidence = [&](std::uint64_t& value) {
        if (value == std::numeric_limits<std::uint64_t>::max()) return false;
        ++value;
        return true;
    };

    auto ensure_node = [&](std::size_t vertex_id,
                           StableId& output) -> bool {
        const auto point = grid.point(vertex_id);
        const std::pair<int, int> point_key{point.x, point.y};
        const auto existing = node_at_point.find(point_key);
        if (existing != node_at_point.end()) {
            output = existing->second;
            return true;
        }
        if (!node_ids.take(output)) return false;
        overflow_trunk::Node node;
        node.stable_id = output;
        node.die = component.die;
        node.x = point.x;
        node.y = point.y;
        node_at_point.emplace(point_key, output);
        result.nodes.push_back(node);
        return true;
    };

    // One root assignment owns one shortest-path tree.  The previous
    // implementation restarted Dijkstra after attaching every terminal; on a
    // 493-terminal production net that repeated the same event-graph search
    // 492 times.  Run one multi-target search from the selected root, then
    // union the deterministic predecessor paths of every hard terminal.  The
    // union is a connected acyclic subtree of one predecessor tree, and the
    // whole-net materializer still performs the authoritative exact scoring.
    if (!increment_evidence(
            result.sparse_graph_evidence.dijkstra_searches)) {
        result.failure = Failure::SparseEvidenceOverflow;
        return result;
    }
    std::vector<SparseDistance> distances(grid.vertexCount());
    std::priority_queue<SparseQueueEntry,
                        std::vector<SparseQueueEntry>,
                        SparseQueueGreater>
        queue;
    SparseDistance& root_distance = distances[root->second];
    root_distance.reached = true;
    root_distance.signature = {root->second};
    queue.push(
        {root_distance.cost, root_distance.signature, root->second});
    std::set<std::size_t> remaining_terminal_vertices;
    for (const auto& terminal : terminal_vertex) {
        if (terminal.second != root->second)
            remaining_terminal_vertices.insert(terminal.second);
    }
    const std::map<PlanarUnitKey, ResourceId> empty_occupied;
    while (!queue.empty() && !remaining_terminal_vertices.empty()) {
        SparseQueueEntry current = queue.top();
        queue.pop();
        const SparseDistance& authority = distances[current.vertex];
        if (!authority.reached || !(authority.cost == current.cost) ||
            authority.signature != current.signature)
            continue;
        if (!increment_evidence(
                result.sparse_graph_evidence.dijkstra_visited_states)) {
            result.failure = Failure::SparseEvidenceOverflow;
            return result;
        }
        remaining_terminal_vertices.erase(current.vertex);
        for (std::size_t neighbor :
             sparseNeighbors(grid, current.vertex)) {
            SparseArc arc = makeSparseArc(
                epoch, resources, grid, current.vertex, neighbor,
                empty_occupied);
            if (!arc.feasible) continue;
            const SparsePathCost next_cost = current.cost + arc.cost;
            std::vector<std::size_t> next_signature = current.signature;
            next_signature.push_back(neighbor);
            SparseDistance& next = distances[neighbor];
            if (next.reached &&
                !sparseDistanceLess(next_cost, next_signature,
                                    next.cost, next.signature))
                continue;
            next.reached = true;
            next.cost = next_cost;
            next.signature = std::move(next_signature);
            next.predecessor = current.vertex;
            next.predecessor_arc = std::move(arc);
            queue.push({next.cost, next.signature, neighbor});
        }
    }
    if (!remaining_terminal_vertices.empty()) {
        result.failure = Failure::SparseTerminalUnreachable;
        return result;
    }

    for (const auto& terminal : terminal_vertex) {
        if (terminal.first == root_terminal_id) continue;
        std::vector<std::size_t> reverse_path;
        std::size_t cursor = terminal.second;
        reverse_path.push_back(cursor);
        while (cursor != root->second) {
            const std::size_t predecessor = distances[cursor].predecessor;
            if (predecessor == std::numeric_limits<std::size_t>::max()) {
                result.failure = Failure::SparseTerminalUnreachable;
                return result;
            }
            reverse_path.push_back(predecessor);
            cursor = predecessor;
        }
        std::reverse(reverse_path.begin(), reverse_path.end());
        for (std::size_t index = 1; index < reverse_path.size(); ++index) {
            const std::size_t first_vertex = reverse_path[index - 1];
            const std::size_t second_vertex = reverse_path[index];
            const auto graph_edge = std::minmax(first_vertex, second_vertex);
            if (graph_edges.insert(graph_edge).second) {
                StableId first_id = 0;
                StableId second_id = 0;
                StableId edge_id = 0;
                if (!ensure_node(first_vertex, first_id) ||
                    !ensure_node(second_vertex, second_id) ||
                    !edge_ids.take(edge_id)) {
                    result.failure = Failure::StableIdExhausted;
                    return result;
                }
                overflow_trunk::Edge edge;
                edge.stable_id = edge_id;
                edge.first = std::min(first_id, second_id);
                edge.second = std::max(first_id, second_id);
                result.edges.push_back(edge);
                TopologyCandidate::EdgeResourceHint edge_hint;
                edge_hint.topology_edge_id = edge_id;
                for (const auto& unit :
                     distances[second_vertex].predecessor_arc.units)
                    edge_hint.resource_ids.push_back(
                        unit.second.resource_id);
                std::sort(edge_hint.resource_ids.begin(),
                          edge_hint.resource_ids.end());
                edge_hint.resource_ids.erase(
                    std::unique(edge_hint.resource_ids.begin(),
                                edge_hint.resource_ids.end()),
                    edge_hint.resource_ids.end());
                result.edge_resource_hints.push_back(
                    std::move(edge_hint));
            }
            for (const auto& unit :
                 distances[second_vertex].predecessor_arc.units)
                result.resource_hints.push_back(unit.second.resource_id);
        }
    }
    std::sort(result.nodes.begin(), result.nodes.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });
    std::sort(result.edges.begin(), result.edges.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.stable_id < rhs.stable_id;
              });
    std::sort(result.resource_hints.begin(), result.resource_hints.end());
    result.resource_hints.erase(
        std::unique(result.resource_hints.begin(),
                    result.resource_hints.end()),
        result.resource_hints.end());
    result.feasible = true;
    return result;
}

inline TopologyCandidate regenerateSparseCandidate(
    const CapturedEpoch& epoch,
    const SparseComponentDomain& domain,
    const SparseResourceIndex& resources,
    const std::vector<SparseGrid>& grids,
    const std::vector<StableId>& roots,
    Failure& failure) {
    TopologyCandidate candidate;
    candidate.family = CandidateFamily::SparseResidualRegeneration;
    failure = Failure::None;
    if (roots.size() != domain.components.size() ||
        grids.size() != domain.components.size()) {
        failure = Failure::MissingSparseTerminal;
        return candidate;
    }
    std::set<StableId> used_node_ids;
    std::set<StableId> used_edge_ids;
    for (const auto& edge : domain.immutable_edges)
        used_edge_ids.insert(edge.stable_id);
    for (const auto& component : domain.components) {
        for (StableId terminal : component.terminal_node_ids)
            used_node_ids.insert(terminal);
    }
    StableIdAllocator node_ids(std::move(used_node_ids));
    StableIdAllocator edge_ids(std::move(used_edge_ids));
    std::set<StableId> emitted_nodes;
    for (std::size_t index = 0; index < domain.components.size(); ++index) {
        ComponentRegeneration component = regenerateOneComponent(
            epoch, resources, domain, domain.components[index], grids[index],
            roots[index], node_ids, edge_ids);
        if (!component.feasible) {
            failure = component.failure;
            return candidate;
        }
        if (!mergeSparseGraphEvidence(
                candidate.sparse_graph_evidence,
                component.sparse_graph_evidence)) {
            failure = Failure::SparseEvidenceOverflow;
            return {};
        }
        for (auto& node : component.nodes) {
            if (emitted_nodes.insert(node.stable_id).second)
                candidate.topology.nodes.push_back(std::move(node));
        }
        candidate.topology.edges.insert(candidate.topology.edges.end(),
                                        component.edges.begin(),
                                        component.edges.end());
        candidate.generator_resource_hints.insert(
            candidate.generator_resource_hints.end(),
            component.resource_hints.begin(),
            component.resource_hints.end());
        candidate.edge_resource_hints.insert(
            candidate.edge_resource_hints.end(),
            component.edge_resource_hints.begin(),
            component.edge_resource_hints.end());
    }
    candidate.topology.edges.insert(candidate.topology.edges.end(),
                                    domain.immutable_edges.begin(),
                                    domain.immutable_edges.end());
    canonicalizeTree(candidate.topology);
    std::sort(candidate.generator_resource_hints.begin(),
              candidate.generator_resource_hints.end());
    candidate.generator_resource_hints.erase(
        std::unique(candidate.generator_resource_hints.begin(),
                    candidate.generator_resource_hints.end()),
        candidate.generator_resource_hints.end());
    std::sort(candidate.edge_resource_hints.begin(),
              candidate.edge_resource_hints.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.topology_edge_id < rhs.topology_edge_id;
              });
    const TopologyClass topology = classifyTopology(candidate.topology);
    if (isCyclic(topology)) {
        failure = Failure::GeneratedCycle;
        return {};
    }
    if (isDisconnected(topology)) {
        failure = Failure::GeneratedDisconnected;
        return {};
    }
    if (topology != TopologyClass::ConnectedAcyclic) {
        failure = Failure::InvalidTopology;
        return {};
    }
    candidate.stable_candidate_id =
        stableCandidateId(candidate.family, candidate.topology);
    return candidate;
}

}  // namespace detail

// Resumable sparse-regeneration domain for production fair-wave scheduling.
// One mixed-radix coordinate selects one root hard terminal in every
// fixed-HBT-separated ordinary component.  peek() is transactional and
// acknowledge() is the sole operation that consumes a feasible assignment.
class SparseResidualRegenerationCursor {
  public:
    explicit SparseResidualRegenerationCursor(const CapturedEpoch& epoch)
        : epoch_(&epoch), resources_(detail::buildSparseResourceIndex(epoch)) {
        if (!epoch.feasible || !resources_.feasible ||
            !detail::buildSparseComponentDomain(epoch, domain_, failure_) ||
            domain_.components.empty()) {
            feasible_ = false;
            if (failure_ == Failure::None)
                failure_ = Failure::SparseDomainEmpty;
            return;
        }
        sparse_grids_.reserve(domain_.components.size());
        for (const auto& component : domain_.components) {
            auto grid = detail::buildSparseGrid(
                epoch, resources_, component, domain_);
            if (!grid) {
                feasible_ = false;
                failure_ = Failure::SparseDomainEmpty;
                return;
            }
            sparse_grids_.push_back(std::move(*grid));
        }
        root_ordinals_.assign(domain_.components.size(), 0);
        feasible_ = true;
    }

    SparseResidualRegenerationCursor(
        const SparseResidualRegenerationCursor&) = delete;
    SparseResidualRegenerationCursor& operator=(
        const SparseResidualRegenerationCursor&) = delete;
    SparseResidualRegenerationCursor(
        SparseResidualRegenerationCursor&&) noexcept = default;
    SparseResidualRegenerationCursor& operator=(
        SparseResidualRegenerationCursor&&) noexcept = default;

    bool feasible() const { return feasible_; }
    bool completed() const { return completed_; }
    bool hasNext() const { return feasible_ && !completed_; }
    Failure failure() const { return failure_; }
    std::uint64_t assignmentsAttempted() const {
        return assignments_attempted_;
    }
    std::uint64_t candidatesAcknowledged() const {
        return candidates_acknowledged_;
    }
    std::uint64_t unreachableAssignmentsSkipped() const {
        return unreachable_skipped_;
    }
    std::uint64_t cycleAssignmentsSkipped() const {
        return cycle_skipped_;
    }
    std::uint64_t disconnectedAssignmentsSkipped() const {
        return disconnected_skipped_;
    }
    std::size_t ordinaryComponentCount() const {
        return domain_.components.size();
    }
    const TopologyCandidate::SparseGraphEvidence& resourceIndexEvidence()
        const noexcept {
        return resources_.sparse_graph_evidence;
    }

    const TopologyCandidate* peek(bool* newly_materialized = nullptr) {
        if (newly_materialized != nullptr) *newly_materialized = false;
        if (!hasNext()) return nullptr;
        if (peeked_) return &*peeked_;
        while (hasNext()) {
            std::vector<StableId> roots;
            roots.reserve(domain_.components.size());
            for (std::size_t index = 0; index < domain_.components.size();
                 ++index) {
                const auto& terminals =
                    domain_.components[index].terminal_node_ids;
                if (root_ordinals_[index] >= terminals.size()) {
                    fail(Failure::MissingSparseTerminal);
                    return nullptr;
                }
                roots.push_back(terminals[root_ordinals_[index]]);
            }
            if (assignments_attempted_ ==
                std::numeric_limits<std::uint64_t>::max()) {
                fail(Failure::StableIdExhausted);
                return nullptr;
            }
            ++assignments_attempted_;
            Failure candidate_failure = Failure::None;
            TopologyCandidate candidate = detail::regenerateSparseCandidate(
                *epoch_, domain_, resources_, sparse_grids_, roots,
                candidate_failure);
            if (candidate_failure == Failure::None) {
                peeked_ = std::move(candidate);
                if (newly_materialized != nullptr)
                    *newly_materialized = true;
                return &*peeked_;
            }
            if (candidate_failure == Failure::SparseTerminalUnreachable) {
                ++unreachable_skipped_;
            } else if (candidate_failure == Failure::GeneratedCycle) {
                ++cycle_skipped_;
            } else if (candidate_failure == Failure::GeneratedDisconnected) {
                ++disconnected_skipped_;
            } else {
                fail(candidate_failure);
                return nullptr;
            }
            advanceAssignment();
        }
        return nullptr;
    }

    bool acknowledge() {
        if (!hasNext() || !peeked_) return false;
        if (candidates_acknowledged_ ==
            std::numeric_limits<std::uint64_t>::max()) {
            fail(Failure::StableIdExhausted);
            return false;
        }
        ++candidates_acknowledged_;
        peeked_.reset();
        advanceAssignment();
        return feasible_;
    }

  private:
    const CapturedEpoch* epoch_ = nullptr;
    detail::SparseComponentDomain domain_;
    detail::SparseResourceIndex resources_;
    std::vector<detail::SparseGrid> sparse_grids_;
    std::vector<std::size_t> root_ordinals_;
    std::optional<TopologyCandidate> peeked_;
    bool feasible_ = false;
    bool completed_ = false;
    Failure failure_ = Failure::None;
    std::uint64_t assignments_attempted_ = 0;
    std::uint64_t candidates_acknowledged_ = 0;
    std::uint64_t unreachable_skipped_ = 0;
    std::uint64_t cycle_skipped_ = 0;
    std::uint64_t disconnected_skipped_ = 0;

    void fail(Failure failure) {
        feasible_ = false;
        completed_ = false;
        failure_ = failure;
        peeked_.reset();
    }

    void advanceAssignment() {
        if (!feasible_ || completed_) return;
        for (std::size_t reverse = root_ordinals_.size(); reverse > 0;
             --reverse) {
            const std::size_t index = reverse - 1;
            ++root_ordinals_[index];
            if (root_ordinals_[index] <
                domain_.components[index].terminal_node_ids.size())
                return;
            root_ordinals_[index] = 0;
        }
        completed_ = true;
    }
};

// Enumerate every choice of one root hard terminal per fixed-HBT-separated
// ordinary component.  The Cartesian product is streamed recursively; there
// is no top-K, root quota, displacement radius, or wall-clock truncation inside
// the generator.  A caller may explicitly stop and receives completed=false.
template <typename Visitor>
SparseVisitTelemetry visitSparseResidualRegeneratedTopologies(
    const CapturedEpoch& epoch,
    Visitor&& visitor) {
    SparseVisitTelemetry stats;
    if (!epoch.feasible || !detail::captureTelemetryClosureValid(epoch)) {
        stats.failure = Failure::InvalidResource;
        return stats;
    }
    detail::SparseComponentDomain domain;
    if (!detail::buildSparseComponentDomain(epoch, domain, stats.failure))
        return stats;
    stats.ordinary_components = domain.components.size();
    if (domain.components.empty()) {
        stats.failure = Failure::SparseDomainEmpty;
        return stats;
    }
    const detail::SparseResourceIndex resources =
        detail::buildSparseResourceIndex(epoch);
    if (!resources.feasible) {
        stats.failure = Failure::InvalidResource;
        return stats;
    }
    std::vector<detail::SparseGrid> sparse_grids;
    sparse_grids.reserve(domain.components.size());
    for (const auto& component : domain.components) {
        auto grid = detail::buildSparseGrid(
            epoch, resources, component, domain);
        if (!grid) {
            stats.failure = Failure::SparseDomainEmpty;
            return stats;
        }
        sparse_grids.push_back(std::move(*grid));
    }
    std::vector<StableId> roots(domain.components.size(), 0);
    std::set<std::vector<std::int64_t>> delivered_topologies;
    TopologyCandidate::SparseGraphEvidence aggregate_graph_evidence =
        resources.sparse_graph_evidence;
    bool stopped = false;

    std::function<void(std::size_t)> enumerate = [&](std::size_t index) {
        if (stopped) return;
        if (index != domain.components.size()) {
            for (StableId terminal :
                 domain.components[index].terminal_node_ids) {
                roots[index] = terminal;
                enumerate(index + 1);
                if (stopped) return;
            }
            return;
        }
        ++stats.root_assignments;
        Failure failure = Failure::None;
        TopologyCandidate candidate = detail::regenerateSparseCandidate(
            epoch, domain, resources, sparse_grids, roots, failure);
        if (failure != Failure::None) {
            if (failure == Failure::SparseTerminalUnreachable)
                ++stats.unreachable_assignments;
            else if (failure == Failure::GeneratedCycle)
                ++stats.generated_cycles;
            else if (failure == Failure::GeneratedDisconnected)
                ++stats.generated_disconnected;
            else if (stats.failure == Failure::None)
                stats.failure = failure;
            return;
        }
        if (!detail::mergeSparseGraphEvidence(
                aggregate_graph_evidence,
                candidate.sparse_graph_evidence)) {
            stats.failure = Failure::SparseEvidenceOverflow;
            stopped = true;
            return;
        }
        const std::vector<std::int64_t> key =
            detail::topologyKey(candidate.topology);
        if (!delivered_topologies.insert(key).second) {
            ++stats.duplicate_topologies;
            return;
        }
        ++stats.candidates_generated;
        if (visitor(std::move(candidate)) == VisitControl::Stop)
            stopped = true;
    };
    enumerate(0);
    stats.residual_components =
        aggregate_graph_evidence.residual_components;
    stats.residual_boundary_points =
        aggregate_graph_evidence.residual_boundary_points;
    stats.graph_vertices = aggregate_graph_evidence.graph_vertices;
    stats.graph_edges = aggregate_graph_evidence.graph_edges;
    stats.dijkstra_roots = aggregate_graph_evidence.dijkstra_roots;
    stats.dijkstra_searches = aggregate_graph_evidence.dijkstra_searches;
    stats.dijkstra_visited_states =
        aggregate_graph_evidence.dijkstra_visited_states;
    stats.hot_baseline_cache_hits =
        aggregate_graph_evidence.hot_baseline_cache_hits;
    stats.hot_baseline_cache_misses =
        aggregate_graph_evidence.hot_baseline_cache_misses;
    stats.full_planar_units_scanned =
        aggregate_graph_evidence.full_planar_units_scanned;
    stats.old_image_planar_units_recomputed =
        aggregate_graph_evidence.old_image_planar_units_recomputed;
    stats.completed = !stopped;
    stats.feasible = stats.failure == Failure::None;
    return stats;
}

inline bool exactScoreTelemetryClosureValid(
    const ExactScoreTelemetry& stats) {
    return stats.candidates_seen ==
               stats.cycle_rejects + stats.disconnected_rejects +
                   stats.invalid_topology_rejects +
                   stats.materialization_rejects +
                   stats.exact_score_rejects + stats.exact_feasible &&
           stats.strict_tof_improving <= stats.exact_feasible;
}

inline bool shiftVisitTelemetryClosureValid(
    const ShiftVisitTelemetry& stats) {
    return stats.candidates_generated ==
           stats.single_scaffold_candidates +
               stats.multi_scaffold_candidates;
}

inline bool sparseVisitTelemetryClosureValid(
    const SparseVisitTelemetry& stats) {
    return stats.candidates_generated + stats.duplicate_topologies +
               stats.unreachable_assignments + stats.generated_cycles +
               stats.generated_disconnected <=
           stats.root_assignments;
}

}  // namespace post_initial_regeneration
}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_6

#if defined(F3DGR_MAZE_RRR_PART_7)
// ---- moved source boundary: maze_rrr/routing_clip_scheduler.hpp ----


#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <queue>
#include <set>
#include <tuple>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace f3dgr::heterogeneous_coarse {

// CUGR2 MazeRoute.cpp uses one sparse H/V graph for the complete net and grows
// a Steiner tree from the already connected frontier.  This is the die-local
// counterpart used after the current HBT topology has been cut into subnets.
// It deliberately contains no HBT phase in its search state.
class DieLocalSparseMaze {
  public:
    struct UnitSegment {
        Vertex first;
        Vertex second;
        ResourceRef resource;
    };

    struct Stats {
        std::uint64_t vertices = 0;
        std::uint64_t arcs = 0;
        std::uint64_t expanded = 0;
        double sparse_graph_build_sec = 0.0;
        double sparse_search_sec = 0.0;
        double sparse_materialize_sec = 0.0;
    };

    DieLocalSparseMaze(const ResourceGraph& graph,
                       int interval,
                       int offset,
                       double turn_cost = 0.0,
                       int window_margin = -1)
        : graph_(graph),
          interval_(std::max(1, interval)),
          offset_((offset % std::max(1, interval) +
                   std::max(1, interval)) %
                  std::max(1, interval)),
          turn_cost_(std::max(0.0, turn_cost)),
          window_margin_(window_margin) {}

    template <typename Price>
    bool route(int die,
               std::vector<Vertex> terminals,
               Price price,
               std::vector<UnitSegment>& result,
               Stats& stats) const {
        result.clear();
        stats = {};
        terminals.erase(
            std::remove_if(terminals.begin(), terminals.end(),
                           [&](const Vertex& terminal) {
                               return terminal.die != die ||
                                      !graph_.inBounds(terminal);
                           }),
            terminals.end());
        std::sort(terminals.begin(), terminals.end());
        terminals.erase(std::unique(terminals.begin(), terminals.end()),
                        terminals.end());
        if (terminals.size() < 2) return !terminals.empty();

        SparseGraph sparse;
        const auto build_begin = std::chrono::steady_clock::now();
        if (!buildGraph(die, terminals, price, sparse, stats)) return false;
        const auto build_end = std::chrono::steady_clock::now();
        stats.sparse_graph_build_sec +=
            std::chrono::duration<double>(build_end - build_begin).count();
        const int plane = static_cast<int>(sparse.xs.size() * sparse.ys.size());
        if (plane <= 0) return false;

        std::map<int, int> terminal_at;
        std::vector<int> terminal_vertices(terminals.size(), -1);
        for (int terminal = 0;
             terminal < static_cast<int>(terminals.size()); ++terminal) {
            const auto xi = std::lower_bound(
                sparse.xs.begin(), sparse.xs.end(), terminals[terminal].point.x);
            const auto yi = std::lower_bound(
                sparse.ys.begin(), sparse.ys.end(), terminals[terminal].point.y);
            if (xi == sparse.xs.end() || yi == sparse.ys.end() ||
                *xi != terminals[terminal].point.x ||
                *yi != terminals[terminal].point.y)
                return false;
            const int vertex = sparse.index(
                0, static_cast<int>(xi - sparse.xs.begin()),
                static_cast<int>(yi - sparse.ys.begin()));
            terminal_at.emplace(vertex, terminal);
            terminal_at.emplace(vertex + plane, terminal);
            terminal_vertices[terminal] = vertex;
        }

        struct Label {
            double cost = 0.0;
            int vertex = -1;
            int parent = -1;
        };
        struct QueueEntry {
            double cost = 0.0;
            int vertex = -1;
            int label = -1;
            bool operator>(const QueueEntry& rhs) const {
                return std::tie(cost, vertex, label) >
                       std::tie(rhs.cost, rhs.vertex, rhs.label);
            }
        };

        const double infinity = std::numeric_limits<double>::infinity();
        constexpr double epsilon = 1.0e-9;
        std::vector<double> minimum(sparse.vertexCount(), infinity);
        std::vector<Label> labels;
        labels.reserve(sparse.vertexCount());
        std::priority_queue<QueueEntry, std::vector<QueueEntry>,
                            std::greater<QueueEntry>>
            queue;
        auto insert = [&](double cost, int vertex, int parent) {
            if (vertex < 0 ||
                vertex >= sparse.vertexCount() ||
                !std::isfinite(cost) ||
                cost >= minimum[vertex] - epsilon)
                return -1;
            const int label = static_cast<int>(labels.size());
            labels.push_back({cost, vertex, parent});
            minimum[vertex] = cost;
            queue.push({cost, vertex, label});
            return label;
        };

        std::vector<unsigned char> attached(terminals.size(), 0);
        attached[0] = 1;
        int detached = static_cast<int>(terminals.size()) - 1;
        // CUGR2 explicitly seeds pseudo pin 0 and marks that same pin
        // visited.  Sparse vertex order is y-major and is not a substitute
        // for terminal identity.
        const int start = terminal_vertices[0];
        if (insert(0.0, start, -1) < 0) return false;
        (void)insert(0.0, start + plane, -1);
        std::vector<int> solutions;
        solutions.reserve(terminals.size() - 1);

        const auto search_begin = std::chrono::steady_clock::now();
        while (detached > 0) {
            int winner = -1;
            int terminal = -1;
            while (!queue.empty()) {
                const QueueEntry current = queue.top();
                queue.pop();
                if (current.label < 0 ||
                    current.label >= static_cast<int>(labels.size()))
                    continue;
                const Label label = labels[current.label];
                if (current.cost > minimum[current.vertex] + epsilon ||
                    std::abs(current.cost - label.cost) > epsilon)
                    continue;
                const auto found = terminal_at.find(current.vertex);
                if (found != terminal_at.end() && !attached[found->second]) {
                    winner = current.label;
                    terminal = found->second;
                    break;
                }
                stats.expanded++;
                sparse.forEachArc(current.vertex, [&](const Arc& arc) {
                    if (!std::isfinite(arc.cost)) return;
                    if (label.parent >= 0 &&
                        labels[label.parent].vertex == arc.to)
                        return;
                    const double next = label.cost + arc.cost;
                    if (next < minimum[arc.to] - epsilon)
                        (void)insert(next, arc.to, current.label);
                });
            }
            if (winner < 0 || terminal < 0) return false;
            solutions.push_back(winner);
            attached[terminal] = 1;
            detached--;
            // Pin orientation is relaxed in this coarse search. The complete
            // H/V-port objective charges its actual access transition.
            (void)insert(0.0, terminal_vertices[terminal], -1);
            (void)insert(0.0, terminal_vertices[terminal] + plane, -1);

            // Match CUGR2's persistent multi-source growth: every vertex on
            // the newly attached path becomes a zero-cost source without
            // discarding the existing priority queue.
            for (int label = winner;
                 label >= 0 && labels[label].cost > epsilon;
                 label = labels[label].parent)
                (void)insert(0.0, labels[label].vertex,
                             labels[label].parent);
        }

        const auto search_end = std::chrono::steady_clock::now();
        stats.sparse_search_sec +=
            std::chrono::duration<double>(search_end - search_begin).count();

        const auto materialize_begin = std::chrono::steady_clock::now();
        std::map<ResourceRef, UnitSegment> unique;
        for (int solution : solutions) {
            for (int label = solution;
                 label >= 0 && labels[label].parent >= 0;
                 label = labels[label].parent) {
                const Vertex from = sparse.vertex(die, labels[label].vertex);
                const Vertex to =
                    sparse.vertex(die, labels[labels[label].parent].vertex);
                if (from.point == to.point) continue;
                if (!appendUnitSegments(from, to, unique)) return false;
            }
        }
        result.reserve(unique.size());
        for (const auto& [resource, segment] : unique) {
            (void)resource;
            result.push_back(segment);
        }
        const auto materialize_end = std::chrono::steady_clock::now();
        stats.sparse_materialize_sec +=
            std::chrono::duration<double>(materialize_end -
                                          materialize_begin).count();
        return !result.empty();
    }

  public:
    // Read-only graph representation shared by die-local growth and the
    // grouped two-portal search. Both use the same sampled coordinates,
    // exact unit-resource sums and turn arcs.
    struct Arc {
        int to = -1;
        double cost = std::numeric_limits<double>::infinity();
    };

    struct SparseGraph {
        std::vector<int> xs;
        std::vector<int> ys;
        // A rectilinear sparse grid has at most three neighbours per state.
        // Store only the two directional edge planes and generate neighbours
        // on demand.  This preserves the exact graph and traversal order while
        // avoiding one heap allocation for every sparse vertex.
        std::vector<double> horizontal_cost;
        std::vector<double> vertical_cost;
        double turn_cost = 0.0;

        int planeSize() const {
            return static_cast<int>(xs.size() * ys.size());
        }

        int vertexCount() const { return 2 * planeSize(); }

        int index(int orientation, int xi, int yi) const {
            const int plane = planeSize();
            return orientation * plane +
                   yi * static_cast<int>(xs.size()) + xi;
        }

        Vertex vertex(int die, int state) const {
            const int plane = planeSize();
            const int local = state % plane;
            const int yi = local / static_cast<int>(xs.size());
            const int xi = local % static_cast<int>(xs.size());
            return {die, {xs[xi], ys[yi]}};
        }

        template <typename Callback>
        void forEachArc(int state, Callback callback) const {
            const int plane = planeSize();
            if (state < 0 || state >= 2 * plane || plane <= 0) return;
            const int orientation = state / plane;
            const int local = state % plane;
            const int nx = static_cast<int>(xs.size());
            const int ny = static_cast<int>(ys.size());
            const int yi = local / nx;
            const int xi = local % nx;
            if (orientation == 0) {
                if (xi > 0)
                    callback(Arc{index(0, xi - 1, yi),
                                 horizontal_cost[yi * (nx - 1) + xi - 1]});
                if (xi + 1 < nx)
                    callback(Arc{index(0, xi + 1, yi),
                                 horizontal_cost[yi * (nx - 1) + xi]});
                callback(Arc{index(1, xi, yi), turn_cost});
            } else {
                if (yi > 0)
                    callback(Arc{index(1, xi, yi - 1),
                                 vertical_cost[xi * (ny - 1) + yi - 1]});
                if (yi + 1 < ny)
                    callback(Arc{index(1, xi, yi + 1),
                                 vertical_cost[xi * (ny - 1) + yi]});
                callback(Arc{index(0, xi, yi), turn_cost});
            }
        }
    };

    template <typename Price>
    bool buildSparseGraph(int die, const std::vector<Vertex>& anchors,
                          Price price, SparseGraph& sparse, Stats& stats) const {
        sparse = {};
        stats = {};
        if (anchors.empty() || std::any_of(anchors.begin(), anchors.end(),
                [&](const Vertex& v) { return v.die != die || !graph_.inBounds(v); }))
            return false;
        return buildGraph(die, anchors, price, sparse, stats);
    }

    // Unit resources of one straight run, for a caller that searches on the
    // SparseGraph itself (MYGR_CRIT_PATHLEN).
    bool unitSegments(Vertex first, Vertex second,
                      std::map<ResourceRef, UnitSegment>& unique) const {
        return appendUnitSegments(first, second, unique);
    }

  private:

    static void sortUnique(std::vector<int>& values) {
        std::sort(values.begin(), values.end());
        values.erase(std::unique(values.begin(), values.end()), values.end());
    }

    template <typename Price>
    bool buildGraph(int die,
                    const std::vector<Vertex>& terminals,
                    Price price,
                    SparseGraph& sparse,
                    Stats& stats) const {
        sparse.turn_cost = turn_cost_;
        int min_x = 0, min_y = 0;
        int max_x = graph_.x_size - 1, max_y = graph_.y_size - 1;
        if (window_margin_ >= 0 && !terminals.empty()) {
            min_x = max_x = terminals.front().point.x;
            min_y = max_y = terminals.front().point.y;
            for (const auto& t : terminals) {
                min_x = std::min(min_x, t.point.x);
                max_x = std::max(max_x, t.point.x);
                min_y = std::min(min_y, t.point.y);
                max_y = std::max(max_y, t.point.y);
            }
            min_x = std::max(0, min_x - window_margin_);
            min_y = std::max(0, min_y - window_margin_);
            max_x = std::min(graph_.x_size - 1, max_x + window_margin_);
            max_y = std::min(graph_.y_size - 1, max_y + window_margin_);
        }
        for (const Vertex& terminal : terminals) {
            sparse.xs.push_back(terminal.point.x);
            sparse.ys.push_back(terminal.point.y);
        }
        sparse.xs.push_back(min_x); sparse.xs.push_back(max_x);
        sparse.ys.push_back(min_y); sparse.ys.push_back(max_y);
        for (int x = min_x + (offset_ - min_x % interval_ + interval_) % interval_;
             x <= max_x; x += interval_)
            sparse.xs.push_back(x);
        for (int y = min_y + (offset_ - min_y % interval_ + interval_) % interval_;
             y <= max_y; y += interval_)
            sparse.ys.push_back(y);
        sortUnique(sparse.xs);
        sortUnique(sparse.ys);
        if (sparse.xs.empty() || sparse.ys.empty()) return false;

        const int nx = static_cast<int>(sparse.xs.size());
        const int ny = static_cast<int>(sparse.ys.size());
        const int plane = nx * ny;
        sparse.horizontal_cost.assign(
            static_cast<std::size_t>(std::max(0, nx - 1)) * ny,
            std::numeric_limits<double>::infinity());
        sparse.vertical_cost.assign(
            static_cast<std::size_t>(nx) * std::max(0, ny - 1),
            std::numeric_limits<double>::infinity());

        for (int yi = 0; yi < static_cast<int>(sparse.ys.size()); ++yi) {
            for (int xi = 0; xi + 1 < static_cast<int>(sparse.xs.size());
                 ++xi) {
                const Vertex first{die, {sparse.xs[xi], sparse.ys[yi]}};
                const Vertex second{die,
                                    {sparse.xs[xi + 1], sparse.ys[yi]}};
                const double cost = segmentPrice(first, second, price);
                sparse.horizontal_cost[yi * (nx - 1) + xi] = cost;
                if (std::isfinite(cost)) stats.arcs++;
            }
        }
        for (int xi = 0; xi < static_cast<int>(sparse.xs.size()); ++xi) {
            for (int yi = 0; yi + 1 < static_cast<int>(sparse.ys.size());
                 ++yi) {
                const Vertex first{die, {sparse.xs[xi], sparse.ys[yi]}};
                const Vertex second{die,
                                    {sparse.xs[xi], sparse.ys[yi + 1]}};
                const double cost = segmentPrice(first, second, price);
                sparse.vertical_cost[xi * (ny - 1) + yi] = cost;
                if (std::isfinite(cost)) stats.arcs++;
            }
        }
        stats.arcs += static_cast<std::uint64_t>(plane);
        stats.vertices = static_cast<std::uint64_t>(2 * plane);
        return true;
    }

    template <typename Price>
    double segmentPrice(Vertex first, Vertex second, Price price) const {
        if (first.die != second.die ||
            (first.point.x != second.point.x &&
             first.point.y != second.point.y))
            return std::numeric_limits<double>::infinity();
        const int dx = second.point.x == first.point.x
                           ? 0
                           : (second.point.x > first.point.x ? 1 : -1);
        const int dy = second.point.y == first.point.y
                           ? 0
                           : (second.point.y > first.point.y ? 1 : -1);
        double total = 0.0;
        while (first != second) {
            Vertex next = first;
            next.point.x += dx;
            next.point.y += dy;
            ResourceRef resource;
            if (!graph_.resourceBetween(first, next, resource))
                return std::numeric_limits<double>::infinity();
            const double unit = price(resource);
            if (!std::isfinite(unit))
                return std::numeric_limits<double>::infinity();
            total += unit;
            first = next;
        }
        return total;
    }

    bool appendUnitSegments(
        Vertex first,
        Vertex second,
        std::map<ResourceRef, UnitSegment>& unique) const {
        if (first.die != second.die ||
            (first.point.x != second.point.x &&
             first.point.y != second.point.y))
            return false;
        const int dx = second.point.x == first.point.x
                           ? 0
                           : (second.point.x > first.point.x ? 1 : -1);
        const int dy = second.point.y == first.point.y
                           ? 0
                           : (second.point.y > first.point.y ? 1 : -1);
        while (first != second) {
            Vertex next = first;
            next.point.x += dx;
            next.point.y += dy;
            ResourceRef resource;
            if (!graph_.resourceBetween(first, next, resource) ||
                resource.kind == ResourceKind::Portal)
                return false;
            const UnitSegment segment{first, next, resource};
            const auto found = unique.find(resource);
            if (found == unique.end())
                unique.emplace(resource, segment);
            first = next;
        }
        return true;
    }

    const ResourceGraph& graph_;
    int interval_ = 10;
    int offset_ = 0;
    double turn_cost_ = 0.0;
    int window_margin_ = -1;
};

// Complete die-local coarse graph search.  Unlike the legacy sparse-grid
// builder above, this kernel never samples coordinates and never materializes
// a per-net graph.  A stamped full-plane workspace is reused across subnet
// searches; neighbours are generated directly from ResourceGraph.
class DieLocalImplicitMaze {
  public:
    struct SearchWindow {
        int min_x = 0;
        int max_x = -1;
        int min_y = 0;
        int max_y = -1;

        bool contains(const Vertex& vertex) const {
            return vertex.point.x >= min_x && vertex.point.x <= max_x &&
                   vertex.point.y >= min_y && vertex.point.y <= max_y;
        }

        static SearchWindow around(const Vertex& first,
                                   const Vertex& second,
                                   int expansion,
                                   int x_size,
                                   int y_size) {
            expansion = std::max(0, expansion);
            return {
                std::max(0, std::min(first.point.x, second.point.x) -
                                expansion),
                std::min(x_size - 1,
                         std::max(first.point.x, second.point.x) +
                             expansion),
                std::max(0, std::min(first.point.y, second.point.y) -
                                expansion),
                std::min(y_size - 1,
                         std::max(first.point.y, second.point.y) +
                             expansion)};
        }
    };

    struct Cost {
        double added_overflow = 0.0;
        double energy = 0.0;

        bool finite() const {
            return std::isfinite(added_overflow) && std::isfinite(energy);
        }
    };

    struct UnitSegment {
        Vertex first;
        Vertex second;
        ResourceRef resource;
    };

    struct Stats {
        std::uint64_t expanded = 0;
        double search_sec = 0.0;
        double materialize_sec = 0.0;
    };

  private:
    struct HeapEntry {
        double distance_energy = 0.0;
        double distance_overflow = 0.0;
        double key_energy = 0.0;
        int state = -1;
    };

    static bool costLess(const Cost& lhs, const Cost& rhs) {
        constexpr double eps = 1.0e-9;
        if (lhs.energy < rhs.energy - eps) return true;
        if (lhs.energy > rhs.energy + eps) return false;
        return lhs.added_overflow < rhs.added_overflow - eps;
    }

    static bool heapGreater(const HeapEntry& lhs, const HeapEntry& rhs) {
        constexpr double eps = 1.0e-9;
        if (lhs.key_energy > rhs.key_energy + eps) return true;
        if (lhs.key_energy < rhs.key_energy - eps) return false;
        if (lhs.distance_overflow > rhs.distance_overflow + eps) return true;
        if (lhs.distance_overflow < rhs.distance_overflow - eps) return false;
        return lhs.state > rhs.state;
    }

    void heapPush(const HeapEntry& value) {
        heap_.push_back(value);
        std::size_t child = heap_.size() - 1;
        while (child > 0) {
            const std::size_t parent = (child - 1) / 4;
            if (!heapGreater(heap_[parent], heap_[child])) break;
            std::swap(heap_[parent], heap_[child]);
            child = parent;
        }
    }

    HeapEntry heapPop() {
        HeapEntry result = heap_.front();
        heap_.front() = heap_.back();
        heap_.pop_back();
        std::size_t parent = 0;
        while (parent < heap_.size()) {
            const std::size_t first_child = 4 * parent + 1;
            if (first_child >= heap_.size()) break;
            std::size_t best = first_child;
            const std::size_t end =
                std::min(heap_.size(), first_child + 4);
            for (std::size_t child = first_child + 1; child < end; ++child)
                if (heapGreater(heap_[best], heap_[child])) best = child;
            if (!heapGreater(heap_[parent], heap_[best])) break;
            std::swap(heap_[parent], heap_[best]);
            parent = best;
        }
        return result;
    }

  public:

    explicit DieLocalImplicitMaze(const ResourceGraph& graph)
        : graph_(graph) {
        const std::size_t plane = static_cast<std::size_t>(graph_.x_size) *
                                  static_cast<std::size_t>(graph_.y_size);
        stamp_.assign(plane, 0);
        sink_stamp_.assign(plane, 0);
        distance_.resize(plane);
        parent_.resize(plane, -1);
        const std::size_t pattern_states = 8U * plane;
        pattern_stamp_.assign(pattern_states, 0);
        pattern_source_stamp_.assign(plane, 0);
        pattern_sink_stamp_.assign(plane, 0);
        const int maximum_line = std::max(graph_.x_size, graph_.y_size);
        for (int axis = 0; axis < 2; ++axis) {
            pattern_sink_coordinate_stamp_[axis].assign(maximum_line, 0);
            pattern_sink_line_stamp_[axis].assign(maximum_line, 0);
            pattern_sink_line_min_[axis].resize(maximum_line);
            pattern_sink_line_max_[axis].resize(maximum_line);
        }
        pattern_edge_cost_stamp_[0].assign(graph_.horizontal.size(), 0);
        pattern_edge_cost_stamp_[1].assign(graph_.vertical.size(), 0);
        pattern_edge_cost_[0].resize(graph_.horizontal.size());
        pattern_edge_cost_[1].resize(graph_.vertical.size());
        pattern_distance_.resize(pattern_states);
        pattern_parent_.resize(pattern_states, -1);
        pattern_line_stamp_.assign(maximum_line, 0);
        pattern_line_min_.resize(maximum_line);
        pattern_line_max_.resize(maximum_line);
        pattern_forward_distance_.resize(maximum_line);
        pattern_forward_parent_.resize(maximum_line, -1);
        pattern_line_edge_cost_.resize(std::max(0, maximum_line - 1));
        pattern_active_lines_.reserve(maximum_line);
    }

    void setPatternLineParallel(bool enabled) {
        pattern_line_parallel_ = enabled;
    }

    template <typename Price>
    bool connectPattern(int die,
                        const std::vector<Vertex>& sources,
                        const std::vector<Vertex>& sinks,
                        Price price,
                        std::vector<Vertex>& path,
                        Stats& stats,
                        int maximum_bends = 3,
                        double energy_upper_bound =
                            std::numeric_limits<double>::infinity()) {
        path.clear();
        stats = {};
        if (maximum_bends < 0 || maximum_bends > 3) return false;
        if (++pattern_generation_ == 0) {
            std::fill(pattern_stamp_.begin(), pattern_stamp_.end(), 0);
            std::fill(pattern_source_stamp_.begin(),
                      pattern_source_stamp_.end(), 0);
            std::fill(pattern_sink_stamp_.begin(),
                      pattern_sink_stamp_.end(), 0);
            for (int axis = 0; axis < 2; ++axis) {
                std::fill(pattern_sink_coordinate_stamp_[axis].begin(),
                          pattern_sink_coordinate_stamp_[axis].end(), 0);
                std::fill(pattern_sink_line_stamp_[axis].begin(),
                          pattern_sink_line_stamp_[axis].end(), 0);
                std::fill(pattern_edge_cost_stamp_[axis].begin(),
                          pattern_edge_cost_stamp_[axis].end(), 0);
            }
            pattern_generation_ = 1;
        }
        for (auto& active : pattern_active_vertices_) active.clear();
        const int plane = graph_.x_size * graph_.y_size;
        if (plane <= 0 || pattern_stamp_.size() <
                              static_cast<std::size_t>(8 * plane))
            return false;
        auto vertex_index = [&](const Vertex& value) {
            return value.point.x * graph_.y_size + value.point.y;
        };
        auto state_index = [&](int vertex, int axis, int bends) {
            return 8 * vertex + 2 * bends + axis;
        };
        auto state_vertex_index = [&](int state) {
            return state >> 3;
        };
        auto state_layer_index = [&](int state) {
            return state & 7;
        };
        auto less = [](const Cost& lhs, const Cost& rhs) {
            return costLess(lhs, rhs);
        };
        auto add = [](const Cost& lhs, const Cost& rhs) {
            return Cost{lhs.added_overflow + rhs.added_overflow,
                        lhs.energy + rhs.energy};
        };

        std::vector<int> source_locals;
        source_locals.reserve(sources.size());
        for (const Vertex& source : sources) {
            if (source.die != die || !graph_.inBounds(source)) continue;
            const int local = vertex_index(source);
            if (pattern_source_stamp_[local] == pattern_generation_)
                continue;
            pattern_source_stamp_[local] = pattern_generation_;
            source_locals.push_back(local);
        }
        if (source_locals.empty()) return false;
        std::sort(source_locals.begin(), source_locals.end());

        bool has_sink = false;
        int min_x = graph_.x_size;
        int max_x = -1;
        int min_y = graph_.y_size;
        int max_y = -1;
        for (const Vertex& sink : sinks) {
            if (sink.die != die || !graph_.inBounds(sink)) continue;
            const int local = vertex_index(sink);
            pattern_sink_stamp_[local] = pattern_generation_;
            const int coordinates[2] = {sink.point.x, sink.point.y};
            const int lines[2] = {sink.point.y, sink.point.x};
            for (int axis = 0; axis < 2; ++axis) {
                pattern_sink_coordinate_stamp_[axis][coordinates[axis]] =
                    pattern_generation_;
                const int line = lines[axis];
                if (pattern_sink_line_stamp_[axis][line] !=
                    pattern_generation_) {
                    pattern_sink_line_stamp_[axis][line] =
                        pattern_generation_;
                    pattern_sink_line_min_[axis][line] = coordinates[axis];
                    pattern_sink_line_max_[axis][line] = coordinates[axis];
                } else {
                    pattern_sink_line_min_[axis][line] = std::min(
                        pattern_sink_line_min_[axis][line],
                        coordinates[axis]);
                    pattern_sink_line_max_[axis][line] = std::max(
                        pattern_sink_line_max_[axis][line],
                        coordinates[axis]);
                }
            }
            has_sink = true;
            min_x = std::min(min_x, sink.point.x);
            max_x = std::max(max_x, sink.point.x);
            min_y = std::min(min_y, sink.point.y);
            max_y = std::max(max_y, sink.point.y);
        }
        if (!has_sink) return false;
        auto output_needed = [&](int local, int axis, int bends) {
            const int remaining_bends = maximum_bends - bends;
            if (remaining_bends >= 2) return true;
            if (remaining_bends == 0)
                return pattern_sink_stamp_[local] == pattern_generation_;
            const int x = local / graph_.y_size;
            const int y = local % graph_.y_size;
            const int coordinate = axis == 0 ? x : y;
            return pattern_sink_coordinate_stamp_[axis][coordinate] ==
                   pattern_generation_;
        };
        auto dominated = [&](int local, int axis, int bends,
                             const Cost& distance) {
            for (int prior_bends = 0; prior_bends <= bends;
                 ++prior_bends) {
                const int prior_state =
                    state_index(local, axis, prior_bends);
                if (pattern_stamp_[prior_state] == pattern_generation_ &&
                    !less(distance, pattern_distance_[prior_state]))
                    return true;
            }
            for (int prior_bends = 0; prior_bends < bends;
                 ++prior_bends) {
                const int prior_state =
                    state_index(local, 1 - axis, prior_bends);
                if (pattern_stamp_[prior_state] == pattern_generation_ &&
                    !less(distance, pattern_distance_[prior_state]))
                    return true;
            }
            return false;
        };
        auto store = [&](int local, int axis, int bends,
                         const Cost& distance, int parent,
                         std::vector<int>& active, std::uint64_t& expanded) {
            if (local < 0 || local >= plane || parent < 0 ||
                !output_needed(local, axis, bends) ||
                !distance.finite() ||
                distance.energy > energy_upper_bound + 1.0e-9 ||
                dominated(local, axis, bends, distance))
                return;
            const int state = state_index(local, axis, bends);
            const bool first =
                pattern_stamp_[state] != pattern_generation_;
            pattern_stamp_[state] = pattern_generation_;
            pattern_distance_[state] = distance;
            pattern_parent_[state] = parent;
            if (first) {
                active.push_back(local);
                expanded++;
            }
        };
        for (int local : source_locals) {
            for (int axis = 0; axis < 2; ++axis) {
                const int state = state_index(local, axis, 0);
                pattern_stamp_[state] = pattern_generation_;
                pattern_distance_[state] = {};
                pattern_parent_[state] = -1;
                pattern_active_vertices_[axis].push_back(local);
            }
        }
        const auto begin = std::chrono::steady_clock::now();
        int goal = -1;
        auto better_with_parent = [&](const Cost& candidate,
                                      int candidate_parent,
                                      const Cost& incumbent,
                                      int incumbent_parent) {
            if (candidate_parent < 0) return false;
            if (incumbent_parent < 0) return true;
            if (less(candidate, incumbent)) return true;
            if (less(incumbent, candidate)) return false;
            return candidate_parent < incumbent_parent;
        };
        auto local_at = [&](int axis, int line, int coordinate) {
            return axis == 0
                       ? coordinate * graph_.y_size + line
                       : line * graph_.y_size + coordinate;
        };
        auto input_at = [&](int local, int axis, int bends,
                            Cost& distance, int& parent) {
            if (bends == 0) {
                if (pattern_source_stamp_[local] != pattern_generation_)
                    return false;
                distance = {};
                parent = state_index(local, axis, 0);
                return true;
            }
            const int state = state_index(local, 1 - axis, bends - 1);
            if (pattern_stamp_[state] != pattern_generation_ ||
                pattern_parent_[state] < 0)
                return false;
            distance = pattern_distance_[state];
            parent = state;
            return true;
        };
        auto transform = [&](int axis, int bends) {
            if (++pattern_line_generation_ == 0) {
                std::fill(pattern_line_stamp_.begin(),
                          pattern_line_stamp_.end(), 0);
                pattern_line_generation_ = 1;
            }
            pattern_active_lines_.clear();
            const int input_layer = bends == 0
                                        ? axis
                                        : 2 * (bends - 1) + 1 - axis;
            const std::vector<int>& active_inputs =
                bends == 0 ? source_locals
                           : pattern_active_vertices_[input_layer];
            for (int local : active_inputs) {
                Cost input_distance;
                int input_parent = -1;
                if (!input_at(local, axis, bends,
                              input_distance, input_parent))
                    continue;
                const int x = local / graph_.y_size;
                const int y = local % graph_.y_size;
                const int line = axis == 0 ? y : x;
                const int coordinate = axis == 0 ? x : y;
                if (pattern_line_stamp_[line] != pattern_line_generation_) {
                    pattern_line_stamp_[line] = pattern_line_generation_;
                    pattern_line_min_[line] = coordinate;
                    pattern_line_max_[line] = coordinate;
                    pattern_active_lines_.push_back(line);
                } else {
                    pattern_line_min_[line] =
                        std::min(pattern_line_min_[line], coordinate);
                    pattern_line_max_[line] =
                        std::max(pattern_line_max_[line], coordinate);
                }
            }
            std::sort(pattern_active_lines_.begin(),
                      pattern_active_lines_.end());
            const int length = axis == 0 ? graph_.x_size : graph_.y_size;
            const int remaining_bends = maximum_bends - bends;
            auto scan_range = [&](int line) {
                int scan_lo = 0;
                int scan_hi = length - 1;
                if (remaining_bends == 0) {
                    if (pattern_sink_line_stamp_[axis][line] !=
                        pattern_generation_)
                        return std::pair<int, int>{1, 0};
                    const int target_lo =
                        pattern_sink_line_min_[axis][line];
                    const int target_hi =
                        pattern_sink_line_max_[axis][line];
                    if (target_hi < scan_lo || target_lo > scan_hi)
                        return std::pair<int, int>{1, 0};
                    scan_lo = std::min(pattern_line_min_[line],
                                       std::max(scan_lo, target_lo));
                    scan_hi = std::max(pattern_line_max_[line],
                                       std::min(scan_hi, target_hi));
                } else if (remaining_bends == 1) {
                    const int target_lo = axis == 0 ? min_x : min_y;
                    const int target_hi = axis == 0 ? max_x : max_y;
                    if (target_hi < scan_lo || target_lo > scan_hi)
                        return std::pair<int, int>{1, 0};
                    scan_lo = std::min(pattern_line_min_[line],
                                       std::max(scan_lo, target_lo));
                    scan_hi = std::max(pattern_line_max_[line],
                                       std::min(scan_hi, target_hi));
                }
                scan_lo = std::max(0, scan_lo);
                scan_hi = std::min(length - 1, scan_hi);
                return std::pair<int, int>{scan_lo, scan_hi};
            };
            auto process_line = [&](int line,
                                    std::vector<Cost>& forward_distance,
                                    std::vector<int>& forward_parents,
                                    std::vector<Cost>& line_edge_cost,
                                    std::vector<int>& active,
                                    std::uint64_t& expanded) {
                const auto [scan_lo, scan_hi] = scan_range(line);
                if (scan_lo > scan_hi) return;
                for (int coordinate = scan_lo;
                     coordinate < scan_hi; ++coordinate) {
                    ResourceRef resource;
                    int resource_axis = 0;
                    if (axis == 0) {
                        resource = {
                            ResourceKind::Horizontal,
                            graph_.horizontalIndex(
                                die, coordinate, line)};
                    } else {
                        resource_axis = 1;
                        resource = {
                            ResourceKind::Vertical,
                            graph_.verticalIndex(
                                die, line, coordinate)};
                    }
                    if (pattern_edge_cost_stamp_[resource_axis][resource.index] !=
                        pattern_generation_) {
                        pattern_edge_cost_stamp_[resource_axis][resource.index] =
                            pattern_generation_;
                        pattern_edge_cost_[resource_axis][resource.index] =
                            price(resource);
                    }
                    line_edge_cost[coordinate - scan_lo] =
                        pattern_edge_cost_[resource_axis][resource.index];
                }

                Cost propagated;
                int propagated_parent = -1;
                for (int coordinate = scan_lo;
                     coordinate <= scan_hi; ++coordinate) {
                    Cost candidate;
                    int candidate_parent = -1;
                    if (coordinate > scan_lo) {
                        Cost input;
                        int input_parent = -1;
                        const int previous_local =
                            local_at(axis, line, coordinate - 1);
                        if (input_at(previous_local, axis, bends,
                                     input, input_parent) &&
                            better_with_parent(
                                input, input_parent,
                                propagated, propagated_parent)) {
                            candidate = input;
                            candidate_parent = input_parent;
                        } else if (propagated_parent >= 0) {
                            candidate = propagated;
                            candidate_parent = propagated_parent;
                        }
                        const Cost& edge = line_edge_cost[
                            coordinate - 1 - scan_lo];
                        if (candidate_parent >= 0 && edge.finite()) {
                            candidate = add(candidate, edge);
                            if (candidate.energy >
                                energy_upper_bound + 1.0e-9)
                                candidate_parent = -1;
                        } else {
                            candidate_parent = -1;
                        }
                    }
                    propagated = candidate;
                    propagated_parent = candidate_parent;
                    forward_distance[coordinate - scan_lo] =
                        candidate;
                    forward_parents[coordinate - scan_lo] =
                        candidate_parent;
                }

                propagated = {};
                propagated_parent = -1;
                for (int coordinate = scan_hi;
                     coordinate >= scan_lo; --coordinate) {
                    Cost candidate;
                    int candidate_parent = -1;
                    if (coordinate < scan_hi) {
                        Cost input;
                        int input_parent = -1;
                        const int next_local =
                            local_at(axis, line, coordinate + 1);
                        if (input_at(next_local, axis, bends,
                                     input, input_parent) &&
                            better_with_parent(
                                input, input_parent,
                                propagated, propagated_parent)) {
                            candidate = input;
                            candidate_parent = input_parent;
                        } else if (propagated_parent >= 0) {
                            candidate = propagated;
                            candidate_parent = propagated_parent;
                        }
                        const Cost& edge = line_edge_cost[
                            coordinate - scan_lo];
                        if (candidate_parent >= 0 && edge.finite()) {
                            candidate = add(candidate, edge);
                            if (candidate.energy >
                                energy_upper_bound + 1.0e-9)
                                candidate_parent = -1;
                        } else {
                            candidate_parent = -1;
                        }
                    }
                    propagated = candidate;
                    propagated_parent = candidate_parent;
                    const int scratch = coordinate - scan_lo;
                    const Cost& forward =
                        forward_distance[scratch];
                    const int forward_parent =
                        forward_parents[scratch];
                    if (better_with_parent(
                            forward, forward_parent,
                            candidate, candidate_parent)) {
                        candidate = forward;
                        candidate_parent = forward_parent;
                    }
                    if (candidate_parent >= 0)
                        store(local_at(axis, line, coordinate),
                              axis, bends, candidate,
                              candidate_parent, active, expanded);
                }
            };
            bool parallel_lines = false;
            std::vector<int> work_lines;
#ifdef _OPENMP
            if (pattern_line_parallel_ && omp_in_parallel() &&
                pattern_active_lines_.size() >= 16 &&
                pattern_active_lines_.size() * length >= 32768) {
                std::size_t scan_work = 0;
                for (int line : pattern_active_lines_) {
                    const auto [lo, hi] = scan_range(line);
                    if (hi < lo) continue;
                    work_lines.push_back(line);
                    scan_work += hi - lo + 1;
                }
                parallel_lines = work_lines.size() >= 16 && scan_work >= 32768;
            }
#endif
            if (parallel_lines) {
                // Same-axis lines own disjoint resources and DP states. Price
                // callbacks must support concurrent reads on distinct resources.
                constexpr int lines_per_task = 8;
                const int chunks = (work_lines.size() +
                                    lines_per_task - 1) / lines_per_task;
                pattern_task_scratch_.resize(chunks);
                for (auto& scratch : pattern_task_scratch_) {
                    scratch.forward_distance.resize(length);
                    scratch.forward_parent.resize(length);
                    scratch.line_edge_cost.resize(std::max(0, length - 1));
                    scratch.active.clear();
                    scratch.expanded = 0;
                }
#ifdef _OPENMP
#pragma omp taskloop grainsize(1) shared(work_lines, process_line)
#endif
                for (int chunk = 0; chunk < chunks; ++chunk) {
                    auto& scratch = pattern_task_scratch_[chunk];
                    const int end = std::min<int>(work_lines.size(),
                                                 (chunk + 1) * lines_per_task);
                    for (int index = chunk * lines_per_task; index < end; ++index)
                        process_line(work_lines[index], scratch.forward_distance,
                                     scratch.forward_parent, scratch.line_edge_cost,
                                     scratch.active, scratch.expanded);
                }
                // Retain serial line/vertex order for deterministic goal ties.
                auto& active = pattern_active_vertices_[2 * bends + axis];
                for (int chunk = 0; chunk < chunks; ++chunk) {
                    const auto& scratch = pattern_task_scratch_[chunk];
                    active.insert(active.end(), scratch.active.begin(),
                                  scratch.active.end());
                    stats.expanded += scratch.expanded;
                }
            } else {
                for (int line : pattern_active_lines_)
                    process_line(line, pattern_forward_distance_,
                                 pattern_forward_parent_, pattern_line_edge_cost_,
                                 pattern_active_vertices_[2 * bends + axis],
                                 stats.expanded);
            }
        };
        auto consider_goals = [&](int axis, int bends) {
            const int layer = 2 * bends + axis;
            for (int local : pattern_active_vertices_[layer]) {
                if (pattern_sink_stamp_[local] != pattern_generation_)
                    continue;
                const int state = state_index(local, axis, bends);
                if (pattern_stamp_[state] != pattern_generation_ ||
                    pattern_parent_[state] < 0)
                    continue;
                if (goal < 0 ||
                    less(pattern_distance_[state],
                         pattern_distance_[goal]) ||
                    (!less(pattern_distance_[goal],
                           pattern_distance_[state]) &&
                     state_layer_index(state) <
                         state_layer_index(goal)))
                    goal = state;
            }
        };
        for (int bends = 0; bends <= maximum_bends; ++bends) {
            for (int axis = 0; axis < 2; ++axis) {
                transform(axis, bends);
                consider_goals(axis, bends);
            }
        }
        stats.search_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - begin).count();
        if (goal < 0) return false;
        int state = goal;
        while (state >= 0) {
            const int current_local = state_vertex_index(state);
            const Vertex current{
                die, {current_local / graph_.y_size,
                      current_local % graph_.y_size}};
            if (path.empty() || path.back() != current)
                path.push_back(current);
            const int parent = pattern_parent_[state];
            if (parent < 0) break;
            const int parent_local = state_vertex_index(parent);
            Vertex cursor = current;
            const Vertex turn{
                die, {parent_local / graph_.y_size,
                      parent_local % graph_.y_size}};
            const int dx = cursor.point.x == turn.point.x
                               ? 0
                               : (cursor.point.x < turn.point.x ? 1 : -1);
            const int dy = cursor.point.y == turn.point.y
                               ? 0
                               : (cursor.point.y < turn.point.y ? 1 : -1);
            while (cursor != turn) {
                cursor.point.x += dx;
                cursor.point.y += dy;
                if (path.back() != cursor) path.push_back(cursor);
            }
            state = parent;
        }
        std::reverse(path.begin(), path.end());
        return path.size() >= 2 &&
               planarVerticesFitPatternShape(path, maximum_bends);
    }

    template <typename Price>
    bool connect(int die,
                 const std::vector<Vertex>& sources,
                 const std::vector<Vertex>& sinks,
                 Price price,
                 std::vector<Vertex>& path,
                 Stats& stats,
                 double energy_upper_bound =
                     std::numeric_limits<double>::infinity(),
                 const SearchWindow* search_window = nullptr) {
        path.clear();
        stats = {};
        if (search_window != nullptr &&
            (search_window->min_x < 0 ||
             search_window->max_x >= graph_.x_size ||
             search_window->min_y < 0 ||
             search_window->max_y >= graph_.y_size ||
             search_window->min_x > search_window->max_x ||
             search_window->min_y > search_window->max_y))
            return false;
        if (++generation_ == 0) {
            std::fill(stamp_.begin(), stamp_.end(), 0);
            generation_ = 1;
        }
        auto index = [&](const Vertex& value) {
            return value.point.x * graph_.y_size + value.point.y;
        };
        auto vertex = [&](int state) {
            return Vertex{die, {state / graph_.y_size,
                                state % graph_.y_size}};
        };
        auto less = [](const Cost& lhs, const Cost& rhs) {
            return costLess(lhs, rhs);
        };
        auto equal = [&](const Cost& lhs, const Cost& rhs) {
            return !less(lhs, rhs) && !less(rhs, lhs);
        };
        heap_.clear();
        bool has_sink = false;
        int min_x = graph_.x_size, max_x = -1;
        int min_y = graph_.y_size, max_y = -1;
        for (const Vertex& sink : sinks) {
            if (sink.die != die || !graph_.inBounds(sink) ||
                (search_window != nullptr &&
                 !search_window->contains(sink)))
                continue;
            sink_stamp_[index(sink)] = generation_;
            has_sink = true;
            min_x = std::min(min_x, sink.point.x);
            max_x = std::max(max_x, sink.point.x);
            min_y = std::min(min_y, sink.point.y);
            max_y = std::max(max_y, sink.point.y);
        }
        if (!has_sink) return false;
        auto heuristic = [&](const Vertex& value) {
            const int dx = value.point.x < min_x ? min_x - value.point.x
                         : value.point.x > max_x ? value.point.x - max_x : 0;
            const int dy = value.point.y < min_y ? min_y - value.point.y
                         : value.point.y > max_y ? value.point.y - max_y : 0;
            return Cost{0.0, static_cast<double>(dx + dy)};
        };
        auto push = [&](int state, Cost distance, int parent) {
            if (state < 0 || state >= static_cast<int>(stamp_.size()) ||
                !distance.finite()) return;
            if (stamp_[state] == generation_ &&
                !less(distance, distance_[state])) return;
            stamp_[state] = generation_;
            distance_[state] = distance;
            parent_[state] = parent;
            const Cost h = heuristic(vertex(state));
            const Cost key{distance.added_overflow + h.added_overflow,
                           distance.energy + h.energy};
            if (key.energy > energy_upper_bound + 1.0e-9) return;
            heapPush({distance.energy, distance.added_overflow,
                      key.energy, state});
        };
        for (const Vertex& source : sources)
            if (source.die == die && graph_.inBounds(source) &&
                (search_window == nullptr ||
                 search_window->contains(source)))
                push(index(source), {}, -1);
        if (heap_.empty()) return false;
        const auto begin = std::chrono::steady_clock::now();
        int goal = -1;
        while (!heap_.empty()) {
            const HeapEntry current = heapPop();
            if (current.key_energy > energy_upper_bound + 1.0e-9)
                break;
            const Cost current_distance{current.distance_overflow,
                                        current.distance_energy};
            if (stamp_[current.state] != generation_ ||
                !equal(current_distance, distance_[current.state]))
                continue;
            if (sink_stamp_[current.state] == generation_) {
                goal = current.state;
                break;
            }
            stats.expanded++;
            const int x = current.state / graph_.y_size;
            const int y = current.state % graph_.y_size;
            for (int direction = 0; direction < 4; ++direction) {
                ResourceRef resource;
                int next_state = -1;
                if (direction == 0 && x + 1 < graph_.x_size) {
                    next_state = current.state + graph_.y_size;
                    resource = {ResourceKind::Horizontal,
                                graph_.horizontalIndex(die, x, y)};
                } else if (direction == 1 && x > 0) {
                    next_state = current.state - graph_.y_size;
                    resource = {ResourceKind::Horizontal,
                                graph_.horizontalIndex(die, x - 1, y)};
                } else if (direction == 2 && y + 1 < graph_.y_size) {
                    next_state = current.state + 1;
                    resource = {ResourceKind::Vertical,
                                graph_.verticalIndex(die, x, y)};
                } else if (direction == 3 && y > 0) {
                    next_state = current.state - 1;
                    resource = {ResourceKind::Vertical,
                                graph_.verticalIndex(die, x, y - 1)};
                } else {
                    continue;
                }
                if (search_window != nullptr &&
                    !search_window->contains(vertex(next_state)))
                    continue;
                const Cost step = price(resource);
                if (!step.finite()) continue;
                push(next_state,
                     {current_distance.added_overflow + step.added_overflow,
                      current_distance.energy + step.energy},
                     current.state);
            }
        }
        stats.search_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - begin).count();
        if (goal < 0) return false;
        for (int state = goal; state >= 0; state = parent_[state])
            path.push_back(vertex(state));
        std::reverse(path.begin(), path.end());
        return path.size() >= 2;
    }

    template <typename Price>
    bool route(int die,
               std::vector<Vertex> terminals,
               Price price,
               std::vector<UnitSegment>& result,
               Stats& stats) {
        result.clear();
        stats = {};
        terminals.erase(
            std::remove_if(terminals.begin(), terminals.end(),
                           [&](const Vertex& terminal) {
                               return terminal.die != die ||
                                      !graph_.inBounds(terminal);
                           }),
            terminals.end());
        std::sort(terminals.begin(), terminals.end());
        terminals.erase(std::unique(terminals.begin(), terminals.end()),
                        terminals.end());
        if (terminals.size() < 2) return !terminals.empty();

        if (++generation_ == 0) {
            std::fill(stamp_.begin(), stamp_.end(), 0);
            generation_ = 1;
        }
        auto index = [&](const Vertex& vertex) {
            return vertex.point.x * graph_.y_size + vertex.point.y;
        };
        auto vertex = [&](int state) {
            return Vertex{die, {state / graph_.y_size,
                                state % graph_.y_size}};
        };
        auto less = [](const Cost& lhs, const Cost& rhs) {
            constexpr double eps = 1.0e-9;
            if (lhs.energy < rhs.energy - eps) return true;
            if (lhs.energy > rhs.energy + eps) return false;
            return lhs.added_overflow < rhs.added_overflow - eps;
        };
        auto equal = [&](const Cost& lhs, const Cost& rhs) {
            return !less(lhs, rhs) && !less(rhs, lhs);
        };
        auto add = [](const Cost& lhs, const Cost& rhs) {
            return Cost{lhs.added_overflow + rhs.added_overflow,
                        lhs.energy + rhs.energy};
        };

        struct QueueEntry {
            Cost cost;
            int state = -1;
        };
        auto queue_greater = [&](const QueueEntry& lhs,
                                 const QueueEntry& rhs) {
            if (less(rhs.cost, lhs.cost)) return true;
            if (less(lhs.cost, rhs.cost)) return false;
            return lhs.state > rhs.state;
        };
        std::priority_queue<QueueEntry, std::vector<QueueEntry>,
                            decltype(queue_greater)>
            queue(queue_greater);
        std::map<int, int> terminal_at;
        for (int terminal = 0;
             terminal < static_cast<int>(terminals.size()); ++terminal)
            terminal_at.emplace(index(terminals[terminal]), terminal);
        std::vector<unsigned char> attached(terminals.size(), 0);
        attached[0] = 1;
        int detached = static_cast<int>(terminals.size()) - 1;

        auto insert = [&](int state, Cost cost, int parent) {
            if (state < 0 || state >= static_cast<int>(stamp_.size()) ||
                !cost.finite())
                return false;
            if (stamp_[state] == generation_ &&
                !less(cost, distance_[state]))
                return false;
            stamp_[state] = generation_;
            distance_[state] = cost;
            parent_[state] = parent;
            queue.push({cost, state});
            return true;
        };
        (void)insert(index(terminals.front()), {}, -1);
        std::map<ResourceRef, UnitSegment> unique;
        const auto search_begin = std::chrono::steady_clock::now();
        while (detached > 0) {
            int goal = -1;
            int terminal = -1;
            while (!queue.empty()) {
                const QueueEntry current = queue.top();
                queue.pop();
                if (current.state < 0 ||
                    current.state >= static_cast<int>(stamp_.size()) ||
                    stamp_[current.state] != generation_ ||
                    !equal(current.cost, distance_[current.state]))
                    continue;
                const auto found = terminal_at.find(current.state);
                if (found != terminal_at.end() &&
                    !attached[found->second]) {
                    goal = current.state;
                    terminal = found->second;
                    break;
                }
                stats.expanded++;
                const Vertex from = vertex(current.state);
                constexpr int dx[4] = {1, -1, 0, 0};
                constexpr int dy[4] = {0, 0, 1, -1};
                for (int direction = 0; direction < 4; ++direction) {
                    Vertex to = from;
                    to.point.x += dx[direction];
                    to.point.y += dy[direction];
                    if (!graph_.inBounds(to) || to.die != die) continue;
                    ResourceRef resource;
                    if (!graph_.resourceBetween(from, to, resource) ||
                        resource.kind == ResourceKind::Portal)
                        continue;
                    const Cost step = price(resource);
                    if (!step.finite()) continue;
                    (void)insert(index(to), add(current.cost, step),
                                 current.state);
                }
            }
            if (goal < 0 || terminal < 0) return false;
            attached[terminal] = 1;
            detached--;

            // Every point on the newly connected path becomes part of the
            // source component.  Decrease-keying it to zero is the standard
            // multi-source Steiner growth used by CUGR-style Maze routing.
            for (int state = goal; state >= 0;) {
                const int parent = parent_[state];
                if (parent >= 0) {
                    const Vertex first = vertex(state);
                    const Vertex second = vertex(parent);
                    ResourceRef resource;
                    if (!graph_.resourceBetween(first, second, resource) ||
                        resource.kind == ResourceKind::Portal)
                        return false;
                    unique.emplace(resource,
                                   UnitSegment{first, second, resource});
                }
                (void)insert(state, {}, -1);
                state = parent;
            }
        }
        stats.search_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - search_begin).count();
        const auto materialize_begin = std::chrono::steady_clock::now();
        result.reserve(unique.size());
        for (const auto& [resource, segment] : unique) {
            (void)resource;
            result.push_back(segment);
        }
        stats.materialize_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - materialize_begin).count();
        return !result.empty();
    }

  private:
    const ResourceGraph& graph_;
    std::vector<unsigned int> stamp_;
    std::vector<unsigned int> sink_stamp_;
    std::vector<Cost> distance_;
    std::vector<int> parent_;
    std::vector<HeapEntry> heap_;
    unsigned int generation_ = 0;
    std::vector<unsigned int> pattern_stamp_;
    std::vector<unsigned int> pattern_source_stamp_;
    std::vector<unsigned int> pattern_sink_stamp_;
    std::array<std::vector<unsigned int>, 2>
        pattern_sink_coordinate_stamp_;
    std::array<std::vector<unsigned int>, 2> pattern_sink_line_stamp_;
    std::array<std::vector<int>, 2> pattern_sink_line_min_;
    std::array<std::vector<int>, 2> pattern_sink_line_max_;
    std::array<std::vector<unsigned int>, 2> pattern_edge_cost_stamp_;
    std::array<std::vector<Cost>, 2> pattern_edge_cost_;
    std::vector<Cost> pattern_distance_;
    std::vector<int> pattern_parent_;
    std::array<std::vector<int>, 8> pattern_active_vertices_;
    std::vector<unsigned int> pattern_line_stamp_;
    std::vector<int> pattern_line_min_;
    std::vector<int> pattern_line_max_;
    std::vector<int> pattern_active_lines_;
    std::vector<Cost> pattern_forward_distance_;
    std::vector<int> pattern_forward_parent_;
    std::vector<Cost> pattern_line_edge_cost_;
    struct PatternLineTaskScratch {
        std::vector<Cost> forward_distance;
        std::vector<int> forward_parent;
        std::vector<Cost> line_edge_cost;
        std::vector<int> active;
        std::uint64_t expanded = 0;
    };
    std::vector<PatternLineTaskScratch> pattern_task_scratch_;
    bool pattern_line_parallel_ = false;
    unsigned int pattern_generation_ = 0;
    unsigned int pattern_line_generation_ = 0;
};

enum class PlanarConnectionMode : unsigned char {
    UnrestrictedMaze,
    BoundedPattern,
};

class WholeNetSparseRouter {
  public:
    explicit WholeNetSparseRouter(ResourceGraph& graph,
                                  int sparse_interval = 10,
                                  bool synchronize_overflow = true,
                                  PlanarConnectionMode connection_mode =
                                      PlanarConnectionMode::UnrestrictedMaze)
        : graph_(graph),
          sparse_interval_(std::max(1, sparse_interval)),
          connection_mode_(connection_mode),
          implicit_maze_(graph) {
        if (synchronize_overflow) graph_.synchronizeOverflowCache();
        horizontal_price_cache_.resize(graph_.horizontal.size());
        vertical_price_cache_.resize(graph_.vertical.size());
        const std::size_t vertices =
            static_cast<std::size_t>(graph_.dies) * graph_.x_size *
            graph_.y_size;
        tree_adjacency_.resize(vertices);
        component_stamp_.assign(vertices, 0);
        const std::size_t resources = graph_.horizontal.size() +
                                      graph_.vertical.size() +
                                      graph_.portals.size();
        demand_overlay_delta_.resize(resources, 0.0);
        demand_overlay_stamp_.resize(resources, 0);
    }

    void setConnectionMode(PlanarConnectionMode mode) {
        connection_mode_ = mode;
    }

    void setPatternMaximumBends(int maximum_bends) {
        pattern_maximum_bends_ = std::max(0, std::min(3, maximum_bends));
    }

    void setPatternLineParallel(bool enabled) {
        implicit_maze_.setPatternLineParallel(enabled);
        int workers = 1;
#ifdef _OPENMP
        workers = std::max(32, omp_get_max_threads());
#endif
        parallel_price_counters_.resize(enabled ? workers : 0);
    }

    void setMazeWindow(int maximum_expansion) {
        maze_maximum_expansion_ = maximum_expansion;
    }

    RoundStats runTreeRound(RouteTree& tree, bool update_history) {
        RoundStats stats;
        stats.overflow_before = graph_.cachedTotalOverflow();
        if (!graph_.valid() || !validateTree(tree)) {
            stats.unreachable++;
            stats.overflow_after = graph_.cachedTotalOverflow();
            return stats;
        }
        int contributor_edges = 0;
        for (const TreeEdge& edge : tree.edges)
            if (isContributor(edge)) contributor_edges++;
        if (contributor_edges == 0) {
            if (update_history) graph_.updateHistory();
            stats.overflow_after = graph_.cachedTotalOverflow();
            return stats;
        }
        const std::uint64_t cache_hits_before = priceCacheCount(true);
        const std::uint64_t cache_misses_before = priceCacheCount(false);
        (void)rerouteContributorResources(tree, stats);
        stats.planar_price_cache_hits =
            priceCacheCount(true) - cache_hits_before;
        stats.planar_price_cache_misses =
            priceCacheCount(false) - cache_misses_before;
        if (update_history) graph_.updateHistory();
        stats.overflow_after = graph_.cachedTotalOverflow();
        return stats;
    }

    RoundStats planTreeRound(RouteTree& tree) {
        if (++demand_overlay_generation_ == 0) {
            std::fill(demand_overlay_stamp_.begin(),
                      demand_overlay_stamp_.end(), 0);
            demand_overlay_generation_ = 1;
        }
        use_demand_overlay_ = true;
        RoundStats stats;
        if (!graph_.valid() || !validateTree(tree)) {
            stats.unreachable++;
        } else {
            int contributor_edges = 0;
            for (const TreeEdge& edge : tree.edges)
                if (isContributor(edge)) contributor_edges++;
            if (contributor_edges != 0) {
                const std::uint64_t cache_hits_before =
                    priceCacheCount(true);
                const std::uint64_t cache_misses_before =
                    priceCacheCount(false);
                (void)rerouteContributorResources(tree, stats);
                stats.planar_price_cache_hits =
                    priceCacheCount(true) - cache_hits_before;
                stats.planar_price_cache_misses =
                    priceCacheCount(false) - cache_misses_before;
            }
        }
        use_demand_overlay_ = false;
        return stats;
    }

  private:
    struct UnitEdge {
        Vertex first;
        Vertex second;
        ResourceRef resource;
        double demand = 1.0;
    };

    struct TreeAdjacency {
        int next = -1;
        ResourceRef resource;
    };

    class Dsu {
      public:
        explicit Dsu(int size) : parent_(size), rank_(size, 0) {
            for (int index = 0; index < size; ++index) parent_[index] = index;
        }
        int find(int value) {
            if (parent_[value] != value)
                parent_[value] = find(parent_[value]);
            return parent_[value];
        }
        bool unite(int first, int second) {
            first = find(first);
            second = find(second);
            if (first == second) return false;
            if (rank_[first] < rank_[second]) std::swap(first, second);
            parent_[second] = first;
            if (rank_[first] == rank_[second]) rank_[first]++;
            return true;
        }

      private:
        std::vector<int> parent_;
        std::vector<unsigned char> rank_;
    };

    struct Delta {
        bool accepted = false;
        double overflow_before = 0.0;
        double overflow_after = 0.0;
        double worst_before = 0.0;
        double worst_after = 0.0;
        double hbt_before = 0.0;
        double hbt_after = 0.0;
    };

    enum class CandidateFailure : unsigned char {
        None,
        SparseMaze,
        Connectivity,
        Canonicalization,
        Other,
    };

    struct PlanarPriceCacheEntry {
        std::uint64_t price_generation = 0;
        double graph_demand = 0.0;
        double history = 0.0;
        double route_demand = 0.0;
        double price = 0.0;
        double added_overflow = 0.0;
        bool base_image = false;
        bool valid = false;
    };

    static constexpr double epsilon() { return 1.0e-9; }
    static double infinity() {
        return std::numeric_limits<double>::infinity();
    }

    std::size_t resourceLinearId(const ResourceRef& resource) const {
        if (resource.kind == ResourceKind::Horizontal)
            return static_cast<std::size_t>(resource.index);
        if (resource.kind == ResourceKind::Vertical)
            return graph_.horizontal.size() +
                   static_cast<std::size_t>(resource.index);
        return graph_.horizontal.size() + graph_.vertical.size() +
               static_cast<std::size_t>(resource.index);
    }

    double workingDemand(const ResourceRef& resource) const {
        const double base = graph_.demand(resource);
        if (!use_demand_overlay_) return base;
        const std::size_t id = resourceLinearId(resource);
        return id < demand_overlay_stamp_.size() &&
                       demand_overlay_stamp_[id] ==
                           demand_overlay_generation_
                   ? base + demand_overlay_delta_[id]
                   : base;
    }

    void addWorkingDemand(const ResourceRef& resource, double delta) {
        if (!use_demand_overlay_) {
            graph_.addDemand(resource, delta);
            return;
        }
        const std::size_t id = resourceLinearId(resource);
        if (id >= demand_overlay_stamp_.size()) std::abort();
        if (demand_overlay_stamp_[id] != demand_overlay_generation_) {
            demand_overlay_stamp_[id] = demand_overlay_generation_;
            demand_overlay_delta_[id] = 0.0;
        }
        demand_overlay_delta_[id] += delta;
        if (std::abs(demand_overlay_delta_[id]) <= epsilon())
            demand_overlay_delta_[id] = 0.0;
    }

    DieLocalImplicitMaze::Cost stepCost(
        const ResourceRef& resource,
        double planar_demand) const {
        const PlanarResource* planar = nullptr;
        const PortalResource* portal = nullptr;
        PlanarPriceCacheEntry* cached = nullptr;
        if (resource.kind == ResourceKind::Horizontal &&
            resource.index >= 0 && resource.index <
                static_cast<int>(graph_.horizontal.size())) {
            planar = &graph_.horizontal[resource.index];
            cached = &horizontal_price_cache_[resource.index];
        } else if (resource.kind == ResourceKind::Vertical &&
                   resource.index >= 0 && resource.index <
                       static_cast<int>(graph_.vertical.size())) {
            planar = &graph_.vertical[resource.index];
            cached = &vertical_price_cache_[resource.index];
        } else if (resource.kind == ResourceKind::Portal &&
                   resource.index >= 0 && resource.index <
                       static_cast<int>(graph_.portals.size())) {
            portal = &graph_.portals[resource.index];
        } else {
            return {infinity(), infinity()};
        }
        const double capacity = planar != nullptr ? planar->capacity
                                                  : portal->capacity;
        if (capacity <= epsilon()) return {infinity(), infinity()};
        const double route_demand =
            replacementStepDemand(resource, planar_demand);
        const bool overlay_touched =
            use_demand_overlay_ &&
            demand_overlay_stamp_[resourceLinearId(resource)] ==
                demand_overlay_generation_;
        if (cached != nullptr && cached->valid && cached->base_image &&
            !overlay_touched &&
            cached->price_generation == planar->price_generation &&
            cached->route_demand == route_demand) {
                recordPriceCacheCount(true);
                return {cached->added_overflow, cached->price};
        }
        const double current_demand = workingDemand(resource);
        const double current_history = planar != nullptr ? planar->history
                                                         : portal->history;
        if (cached != nullptr && cached->valid && use_demand_overlay_ &&
            cached->graph_demand == current_demand &&
            cached->history == current_history &&
            cached->route_demand == route_demand) {
                recordPriceCacheCount(true);
                return {cached->added_overflow, cached->price};
        }
        if (cached != nullptr) recordPriceCacheCount(false);
        const double after = current_demand + route_demand;
        if (resource.kind == ResourceKind::Portal &&
            after > capacity + epsilon())
            return {infinity(), infinity()};
        const double before_utilization = current_demand / capacity;
        const double after_utilization = after / capacity;
        const double before_overflow =
            std::max(0.0, current_demand - capacity);
        const double after_overflow = std::max(0.0, after - capacity);
        // Use the non-negative marginal of one frozen negotiated energy.
        // Charging the full post-addition utilization on every transition
        // double-counted the base ledger, while putting added TOF in a
        // separate lexicographic dimension made every zero-TOF detour beat
        // every short route and defeated A*'s length lower bound.
        constexpr double overflow_energy_weight = 100.0;
        double price = (planar != nullptr ? graph_.planar_step_cost : 1.0) +
                       2.0 * (after_utilization * after_utilization -
                              before_utilization * before_utilization) +
                       overflow_energy_weight *
                           (after_overflow * after_overflow -
                            before_overflow * before_overflow) +
                       current_history * route_demand;
        if (planar != nullptr) {
            const double lift =
                planar->profile.liftabilityPenalty(route_demand,
                                                   current_demand);
            if (!std::isfinite(lift)) return {infinity(), infinity()};
            price += lift;
        } else {
            price += portal->base_cost;
        }
        if (cached != nullptr) {
            cached->price_generation = planar->price_generation;
            cached->graph_demand = current_demand;
            cached->history = current_history;
            cached->route_demand = route_demand;
            cached->price = price;
            cached->added_overflow = after_overflow - before_overflow;
            cached->base_image = !overlay_touched;
            cached->valid = true;
        }
        return {after_overflow - before_overflow, price};
    }

    double stepPrice(const ResourceRef& resource,
                     double planar_demand) const {
        return stepCost(resource, planar_demand).energy;
    }

    double stepAddedOverflow(const ResourceRef& resource,
                             double planar_demand) const {
        return stepCost(resource, planar_demand).added_overflow;
    }

    static bool validateTree(const RouteTree& tree) {
        if (tree.nodes.empty() || tree.edges.size() + 1 != tree.nodes.size())
            return false;
        for (const TreeEdge& edge : tree.edges) {
            if (edge.first < 0 || edge.second < 0 ||
                edge.first >= static_cast<int>(tree.nodes.size()) ||
                edge.second >= static_cast<int>(tree.nodes.size()) ||
                edge.path.steps.size() + 1 != edge.path.vertices.size() ||
                edge.path.vertices.front() != tree.nodes[edge.first].vertex ||
                edge.path.vertices.back() != tree.nodes[edge.second].vertex)
                return false;
        }
        return true;
    }

    bool isContributor(const TreeEdge& edge) const {
        for (const PathStep& step : edge.path.steps)
            if (workingDemand(step.resource) >
                graph_.capacity(step.resource) + epsilon())
                return true;
        return false;
    }

    bool rerouteContributorResources(RouteTree& tree, RoundStats& stats) {
        using ProfileClock = std::chrono::steady_clock;
        auto profile_begin = ProfileClock::now();
        std::vector<ResourceRef> worklist;
        for (const TreeEdge& edge : tree.edges) {
            ResourceRef run_seed;
            bool run_has_contributor = false;
            auto finish_planar_run = [&] {
                if (run_has_contributor) worklist.push_back(run_seed);
                run_has_contributor = false;
            };
            for (const PathStep& step : edge.path.steps) {
                if (step.resource.kind == ResourceKind::Portal) {
                    finish_planar_run();
                    continue;
                }
                if (!run_has_contributor &&
                    workingDemand(step.resource) >
                        graph_.capacity(step.resource) + epsilon()) {
                    run_seed = step.resource;
                    run_has_contributor = true;
                }
            }
            finish_planar_run();
        }
        stats.contributors += worklist.size();
        stats.contributor_scan_sec += std::chrono::duration<double>(
            ProfileClock::now() - profile_begin).count();
        profile_begin = ProfileClock::now();

        // Keep one integer-resource forest image for the complete net round.
        // The previous path rebuilt these ordered maps from every TreeEdge for
        // every contributor, although only an accepted trunk changes them.
        // Failed searches now leave this image untouched; accepted candidates
        // replace it atomically with their canonical unit-edge forest.
        std::map<ResourceRef, UnitEdge> units;
        std::map<Vertex, TreeNode> required;
        for (const TreeNode& node : tree.nodes)
            if (node.required) required[node.vertex] = node;
        for (const TreeEdge& edge : tree.edges)
            for (std::size_t step = 0; step < edge.path.steps.size(); ++step) {
                const PathStep& value = edge.path.steps[step];
                if (!units.emplace(
                        value.resource,
                        UnitEdge{value.from, value.to, value.resource,
                                 treeEdgeStepDemand(edge, step)}).second)
                    return false;
            }
        stats.unit_image_sec += std::chrono::duration<double>(
            ProfileClock::now() - profile_begin).count();

        auto vertex_state = [&](const Vertex& vertex) {
            return (vertex.die * graph_.x_size + vertex.point.x) *
                       graph_.y_size +
                   vertex.point.y;
        };
        auto state_vertex = [&](int state) {
            Vertex vertex;
            vertex.point.y = state % graph_.y_size;
            const int die_x = state / graph_.y_size;
            vertex.point.x = die_x % graph_.x_size;
            vertex.die = die_x / graph_.x_size;
            return vertex;
        };
        auto rebuild_tree_adjacency = [&] {
            for (int state : active_tree_vertices_)
                tree_adjacency_[state].clear();
            active_tree_vertices_.clear();
            for (const auto& [resource, unit] : units) {
                const int first = vertex_state(unit.first);
                const int second = vertex_state(unit.second);
                if (tree_adjacency_[first].empty())
                    active_tree_vertices_.push_back(first);
                if (tree_adjacency_[second].empty())
                    active_tree_vertices_.push_back(second);
                tree_adjacency_[first].push_back({second, resource});
                tree_adjacency_[second].push_back({first, resource});
            }
            std::sort(active_tree_vertices_.begin(),
                      active_tree_vertices_.end());
        };
        profile_begin = ProfileClock::now();
        rebuild_tree_adjacency();
        stats.adjacency_rebuild_sec += std::chrono::duration<double>(
            ProfileClock::now() - profile_begin).count();

        for (const ResourceRef& seed_resource : worklist) {
            // The worklist is a round snapshot.  Earlier transactions in the
            // same stable-order sweep may already have removed the overflow
            // that made this resource a contributor.  Revalidate against the
            // authoritative incremental ledger before constructing the cut;
            // a resolved contributor has been fully serviced and needs no
            // component search.
            if (workingDemand(seed_resource) <=
                graph_.capacity(seed_resource) + epsilon())
                continue;
            profile_begin = ProfileClock::now();
            const TreeEdge* cut_edge = nullptr;
            std::size_t seed_step = 0;
            for (const TreeEdge& edge : tree.edges) {
                const auto found = std::find_if(
                    edge.path.steps.begin(), edge.path.steps.end(),
                    [&](const PathStep& step) {
                        return step.resource == seed_resource;
                    });
                if (found != edge.path.steps.end()) {
                    cut_edge = &edge;
                    seed_step = static_cast<std::size_t>(
                        found - edge.path.steps.begin());
                    break;
                }
            }
            if (cut_edge == nullptr || cut_edge->path.steps.empty() ||
                cut_edge->path.steps[seed_step].resource.kind ==
                    ResourceKind::Portal)
                continue;
            std::size_t run_begin = seed_step;
            while (run_begin > 0 &&
                   cut_edge->path.steps[run_begin - 1].resource.kind !=
                       ResourceKind::Portal)
                --run_begin;
            std::size_t run_end = seed_step + 1;
            while (run_end < cut_edge->path.steps.size() &&
                   cut_edge->path.steps[run_end].resource.kind !=
                       ResourceKind::Portal)
                ++run_end;
            const Vertex cut_first = cut_edge->path.vertices[run_begin];
            const Vertex cut_second = cut_edge->path.vertices[run_end];
            double cut_demand = 0.0;
            std::map<ResourceRef, double> cut_resources;
            for (std::size_t step = run_begin; step < run_end; ++step) {
                const double demand = treeEdgeStepDemand(*cut_edge, step);
                cut_resources[cut_edge->path.steps[step].resource] = demand;
                cut_demand = std::max(cut_demand, demand);
            }
            if (cut_resources.empty() || cut_demand <= epsilon()) continue;
            stats.cut_resolve_sec += std::chrono::duration<double>(
                ProfileClock::now() - profile_begin).count();
            profile_begin = ProfileClock::now();
            if (++component_generation_ == 0) {
                std::fill(component_stamp_.begin(),
                          component_stamp_.end(), 0);
                component_generation_ = 1;
            }
            const int cut_first_state = vertex_state(cut_first);
            const int cut_second_state = vertex_state(cut_second);
            std::queue<int> pending;
            component_stamp_[cut_first_state] = component_generation_;
            pending.push(cut_first_state);
            while (!pending.empty()) {
                const int current = pending.front();
                pending.pop();
                for (const TreeAdjacency& adjacent :
                     tree_adjacency_[current]) {
                    if (cut_resources.count(adjacent.resource) ||
                        component_stamp_[adjacent.next] ==
                            component_generation_)
                        continue;
                    component_stamp_[adjacent.next] =
                        component_generation_;
                    pending.push(adjacent.next);
                }
            }
            if (component_stamp_[cut_second_state] ==
                component_generation_)
                continue;
            stats.component_build_sec += std::chrono::duration<double>(
                ProfileClock::now() - profile_begin).count();
            profile_begin = ProfileClock::now();
            std::vector<Vertex> sources;
            std::vector<Vertex> sinks;
            for (int state : active_tree_vertices_) {
                bool retained_vertex = state == cut_first_state ||
                                       state == cut_second_state;
                if (!retained_vertex) {
                    for (const TreeAdjacency& adjacent :
                         tree_adjacency_[state]) {
                        if (!cut_resources.count(adjacent.resource)) {
                            retained_vertex = true;
                            break;
                        }
                    }
                }
                if (!retained_vertex) continue;
                const Vertex value = state_vertex(state);
                if (value.die != cut_first.die) continue;
                (component_stamp_[state] == component_generation_
                     ? sources
                     : sinks)
                    .push_back(value);
            }
            if (sources.empty() || sinks.empty()) continue;
            stats.endpoint_collect_sec += std::chrono::duration<double>(
                ProfileClock::now() - profile_begin).count();
            for (const auto& [resource, demand] : cut_resources)
                addWorkingDemand(resource, -demand);
            auto restore_cut = [&] {
                for (const auto& [resource, demand] : cut_resources)
                    addWorkingDemand(resource, demand);
            };
            std::vector<Vertex> replacement;
            DieLocalImplicitMaze::Stats maze_stats;
            double incumbent_energy = 0.0;
            for (const auto& [resource, demand] : cut_resources)
                incumbent_energy += stepPrice(resource, demand);
            stats.searches++;
            stats.sparse_subnet_searches++;
            const auto price = [&](const ResourceRef& resource) {
                return stepCost(resource, cut_demand);
            };
            const bool routed =
                connection_mode_ == PlanarConnectionMode::BoundedPattern
                    ? implicit_maze_.connectPattern(
                          cut_first.die, sources, sinks, price,
                          replacement, maze_stats, pattern_maximum_bends_,
                          incumbent_energy)
                    : [&] {
                          if (maze_maximum_expansion_ < 0)
                              return implicit_maze_.connect(
                                  cut_first.die, sources, sinks, price,
                                  replacement, maze_stats,
                                  incumbent_energy);
                          const DieLocalImplicitMaze::SearchWindow window =
                              DieLocalImplicitMaze::SearchWindow::around(
                                  cut_first, cut_second,
                                  maze_maximum_expansion_, graph_.x_size,
                                  graph_.y_size);
                          return implicit_maze_.connect(
                              cut_first.die, sources, sinks, price,
                              replacement, maze_stats, incumbent_energy,
                              &window);
                      }();
            stats.expanded += maze_stats.expanded;
            stats.sparse_search_sec += maze_stats.search_sec;
            if (!routed) {
                restore_cut();
                stats.unreachable++;
                continue;
            }

            profile_begin = ProfileClock::now();
            std::map<ResourceRef, UnitEdge> replacement_units;
            std::vector<ResourceRef> added_resources;
            for (std::size_t index = 1; index < replacement.size(); ++index) {
                ResourceRef resource;
                if (!graph_.resourceBetween(replacement[index - 1],
                                            replacement[index], resource) ||
                    resource.kind == ResourceKind::Portal) {
                    added_resources.clear();
                    break;
                }
                if (!replacement_units.emplace(
                         resource,
                         UnitEdge{replacement[index - 1], replacement[index],
                                  resource, cut_demand}).second)
                    continue;
                const auto retained = units.find(resource);
                if (retained == units.end() || cut_resources.count(resource))
                    added_resources.push_back(resource);
            }
            if (added_resources.empty()) {
                restore_cut();
                continue;
            }
            double old_overflow = 0.0;
            for (const auto& [resource, demand] : cut_resources)
                old_overflow += std::max(
                    0.0, workingDemand(resource) + demand -
                             graph_.capacity(resource));
            double new_overflow = 0.0;
            for (const ResourceRef& resource : added_resources)
                new_overflow += std::max(
                    0.0, workingDemand(resource) + cut_demand -
                             graph_.capacity(resource));
            double replacement_energy = 0.0;
            for (const ResourceRef& resource : added_resources)
                replacement_energy += stepPrice(resource, cut_demand);
            // A routed trunk is a negotiated transaction.  The search and
            // commit use the same after-rip-up energy; official overflow is
            // protected by the round best-prefix checkpoint, not by a second
            // per-candidate objective that rejects plateau moves.
            if (!(replacement_energy + epsilon() < incumbent_energy) &&
                !(std::abs(replacement_energy - incumbent_energy) <=
                      epsilon() &&
                  new_overflow + epsilon() < old_overflow)) {
                restore_cut();
                continue;
            }
            stats.replacement_build_sec += std::chrono::duration<double>(
                ProfileClock::now() - profile_begin).count();

            profile_begin = ProfileClock::now();
            std::map<ResourceRef, UnitEdge> candidate_units = units;
            for (const auto& [resource, demand] : cut_resources) {
                (void)demand;
                candidate_units.erase(resource);
            }
            for (const auto& [resource, unit] : replacement_units) {
                const auto found = candidate_units.find(resource);
                if (found == candidate_units.end())
                    candidate_units.emplace(resource, unit);
                else if (found->second.resource.kind != ResourceKind::Portal)
                    found->second.demand =
                        std::max(found->second.demand, unit.demand);
            }

            std::map<Vertex, int> vertex_ids;
            RouteTree candidate;
            candidate.home_die = tree.home_die;
            candidate.allow_metal_sharing = tree.allow_metal_sharing;
            candidate.single_hbt_pair_only = tree.single_hbt_pair_only;
            candidate.paired_hbt_macro_contracted =
                tree.paired_hbt_macro_contracted;
            auto node_id = [&](const Vertex& value) {
                const auto found = vertex_ids.find(value);
                if (found != vertex_ids.end()) return found->second;
                const int id = static_cast<int>(candidate.nodes.size());
                vertex_ids.emplace(value, id);
                TreeNode node;
                node.vertex = value;
                const auto required_it = required.find(value);
                if (required_it != required.end()) node = required_it->second;
                candidate.nodes.push_back(node);
                return id;
            };
            bool valid = true;
            for (const auto& [resource, unit] : candidate_units) {
                Path path;
                path.vertices = {unit.first, unit.second};
                ResourceRef at_level;  // levels fix: check at the unit's own level
                if (!graph_.resourceBetween(unit.first, unit.second, at_level,
                                            graph_.planarLevel(resource)) ||
                    !(at_level == resource) ||
                    (path.steps.push_back({unit.first, unit.second, at_level}), false)) {
                    valid = false;
                    break;
                }
                candidate.edges.emplace_back(
                    node_id(unit.first), node_id(unit.second),
                    std::move(path), unit.demand,
                    std::vector<double>{unit.demand});
            }
            stats.candidate_tree_sec += std::chrono::duration<double>(
                ProfileClock::now() - profile_begin).count();
            profile_begin = ProfileClock::now();
            GeometricCanonicalizationStats canonical_stats;
            if (!valid || !canonicalizeGeometricResourceTree(
                              graph_, candidate, &canonical_stats) ||
                !validateTree(candidate)) {
                restore_cut();
                continue;
            }
            const bool same_endpoints = sameUndirectedEndpoints(
                replacement.front(), replacement.back(),
                cut_first, cut_second);
            const bool pattern_shape =
                planarVerticesFitPatternShape(replacement);
            const double overflow_drop = old_overflow - new_overflow;
            std::set<int> old_portals;
            std::set<int> new_portals;
            const bool portal_identity_valid =
                collectTreePortalIds(tree, old_portals) &&
                collectTreePortalIds(candidate, new_portals);
            stats.canonicalize_sec += std::chrono::duration<double>(
                ProfileClock::now() - profile_begin).count();
            for (const ResourceRef& resource : added_resources)
                addWorkingDemand(resource, cut_demand);
            tree = std::move(candidate);
            units = std::move(candidate_units);
            profile_begin = ProfileClock::now();
            rebuild_tree_adjacency();
            stats.adjacency_rebuild_sec += std::chrono::duration<double>(
                ProfileClock::now() - profile_begin).count();
            stats.accepted++;
            if (new_overflow + epsilon() < old_overflow)
                stats.accepted_exact++;
            else if (new_overflow <= old_overflow + epsilon())
                stats.accepted_negotiated_plateau++;
            else
                stats.accepted_negotiated_bridge++;
            recordAcceptedTopologyClass(
                stats, same_endpoints, pattern_shape, overflow_drop);
            if (portal_identity_valid)
                recordAcceptedHbtTransition(
                    stats, old_portals, new_portals, overflow_drop);
            const int hbts = hbtCount(tree);
            if (hbts == 0) stats.accepted_zero_hbt++;
            if (hbts == 2) stats.accepted_two_hbt++;
            stats.accepted_canonicalizations++;
            stats.wirelength_delta +=
                static_cast<long long>(added_resources.size()) -
                static_cast<long long>(cut_resources.size());
        }

        return true;
    }

    static long long planarTreeLength(const RouteTree& tree) {
        long long result = 0;
        for (const TreeEdge& edge : tree.edges)
            result += planarLength(edge.path);
        return result;
    }

    static int hbtCount(const RouteTree& tree) {
        std::set<int> portals;
        for (const TreeEdge& edge : tree.edges)
            for (const PathStep& step : edge.path.steps) {
                if (step.resource.kind != ResourceKind::Portal) continue;
                if (!portals.insert(step.resource.index).second) return -1;
            }
        return static_cast<int>(portals.size());
    }

    Delta compareAfterRipup(const RouteTree& incumbent,
                            const RouteTree& candidate) const {
        std::map<ResourceRef, double> old_demand;
        std::map<ResourceRef, double> new_demand;
        auto collect = [](const RouteTree& tree,
                          std::map<ResourceRef, double>& image) {
            for (const TreeEdge& edge : tree.edges)
                for (std::size_t step = 0; step < edge.path.steps.size();
                     ++step)
                    image[edge.path.steps[step].resource] +=
                        treeEdgeStepDemand(edge, step);
        };
        collect(incumbent, old_demand);
        collect(candidate, new_demand);
        std::set<ResourceRef> affected;
        for (const auto& [resource, demand] : old_demand) {
            (void)demand;
            affected.insert(resource);
        }
        for (const auto& [resource, demand] : new_demand) {
            (void)demand;
            affected.insert(resource);
        }

        Delta delta;
        for (const ResourceRef& resource : affected) {
            // The caller keeps the graph in the after-rip-up state while the
            // candidate is searched and evaluated.  Compare both alternatives
            // against that single base image; an accepted transaction can then
            // add the winner directly instead of restoring and releasing the
            // incumbent a second time.
            const double base = workingDemand(resource);
            const double before = base + old_demand[resource];
            const double after = base + new_demand[resource];
            const double capacity = graph_.capacity(resource);
            if (resource.kind == ResourceKind::Portal &&
                after > capacity + epsilon())
                return delta;
            const double before_overflow =
                std::max(0.0, before - capacity);
            const double after_overflow = std::max(0.0, after - capacity);
            delta.overflow_before += before_overflow;
            delta.overflow_after += after_overflow;
            delta.worst_before =
                std::max(delta.worst_before, before_overflow);
            delta.worst_after = std::max(delta.worst_after, after_overflow);
            if (resource.kind == ResourceKind::Portal) {
                delta.hbt_before += before_overflow;
                delta.hbt_after += after_overflow;
            }
        }
        const long long old_length = planarTreeLength(incumbent);
        const long long new_length = planarTreeLength(candidate);
        const int old_hbts = hbtCount(incumbent);
        const int new_hbts = hbtCount(candidate);
        if (old_hbts < 0 || new_hbts < 0) return delta;
        delta.accepted =
            delta.overflow_after + epsilon() < delta.overflow_before ||
            (std::abs(delta.overflow_after - delta.overflow_before) <=
                 epsilon() &&
             delta.worst_after + epsilon() < delta.worst_before) ||
            (std::abs(delta.overflow_after - delta.overflow_before) <=
                 epsilon() &&
             std::abs(delta.worst_after - delta.worst_before) <= epsilon() &&
             delta.hbt_after + epsilon() < delta.hbt_before) ||
            (std::abs(delta.overflow_after - delta.overflow_before) <=
                 epsilon() &&
             std::abs(delta.worst_after - delta.worst_before) <= epsilon() &&
             std::abs(delta.hbt_after - delta.hbt_before) <= epsilon() &&
             (new_length < old_length ||
              (new_length == old_length && new_hbts < old_hbts)));
        return delta;
    }

    bool buildCandidate(const RouteTree& incumbent,
                        RouteTree& candidate,
                        RoundStats& stats,
                        CandidateFailure& failure) {
        failure = CandidateFailure::Other;
        std::map<Vertex, int> vertex_id;
        std::vector<Vertex> vertices;
        auto get_vertex = [&](const Vertex& vertex) {
            const auto found = vertex_id.find(vertex);
            if (found != vertex_id.end()) return found->second;
            const int id = static_cast<int>(vertices.size());
            vertex_id.emplace(vertex, id);
            vertices.push_back(vertex);
            return id;
        };

        std::vector<UnitEdge> incumbent_units;
        for (const TreeEdge& edge : incumbent.edges) {
            for (std::size_t step = 0; step < edge.path.steps.size(); ++step) {
                const PathStep& path_step = edge.path.steps[step];
                (void)get_vertex(path_step.from);
                (void)get_vertex(path_step.to);
                incumbent_units.push_back(
                    {path_step.from, path_step.to, path_step.resource,
                     treeEdgeStepDemand(edge, step)});
            }
        }
        for (const TreeNode& node : incumbent.nodes)
            (void)get_vertex(node.vertex);
        if (vertices.empty()) return false;

        Dsu planar_components(static_cast<int>(vertices.size()));
        for (const UnitEdge& edge : incumbent_units) {
            if (edge.resource.kind == ResourceKind::Portal) continue;
            planar_components.unite(vertex_id[edge.first],
                                    vertex_id[edge.second]);
        }

        std::map<int, std::set<Vertex>> component_terminals;
        std::map<int, double> component_demand;
        double fallback_demand = 1.0;
        for (const UnitEdge& edge : incumbent_units) {
            if (edge.resource.kind == ResourceKind::Portal) {
                const int first =
                    planar_components.find(vertex_id[edge.first]);
                const int second =
                    planar_components.find(vertex_id[edge.second]);
                component_terminals[first].insert(edge.first);
                component_terminals[second].insert(edge.second);
                continue;
            }
            const int component =
                planar_components.find(vertex_id[edge.first]);
            component_demand[component] =
                std::max(component_demand[component], edge.demand);
            fallback_demand = std::max(fallback_demand, edge.demand);
        }
        std::map<Vertex, TreeNode> required;
        for (const TreeNode& node : incumbent.nodes) {
            if (!node.required) continue;
            required.emplace(node.vertex, node);
            const int component =
                planar_components.find(vertex_id[node.vertex]);
            component_terminals[component].insert(node.vertex);
        }

        std::map<ResourceRef, UnitEdge> candidate_units;
        for (const UnitEdge& edge : incumbent_units) {
            if (edge.resource.kind != ResourceKind::Portal) continue;
            if (!candidate_units.emplace(edge.resource, edge).second)
                return false;
        }

        for (const auto& [component, terminal_set] : component_terminals) {
            if (terminal_set.size() < 2) continue;
            std::vector<Vertex> terminals(terminal_set.begin(),
                                          terminal_set.end());
            const int die = terminals.front().die;
            if (std::any_of(terminals.begin(), terminals.end(),
                            [&](const Vertex& vertex) {
                                return vertex.die != die;
                            }))
                return false;
            const double demand = component_demand.count(component)
                                      ? component_demand[component]
                                      : fallback_demand;
            DieLocalImplicitMaze::Stats maze_stats;
            std::vector<DieLocalImplicitMaze::UnitSegment> routed;
            if (!implicit_maze_.route(
                    die, terminals,
                    [&](const ResourceRef& resource) {
                        return DieLocalImplicitMaze::Cost{
                            stepAddedOverflow(resource, demand),
                            stepPrice(resource, demand)};
                    },
                    routed, maze_stats)) {
                failure = CandidateFailure::SparseMaze;
                return false;
            }
            stats.searches++;
            stats.sparse_subnet_searches++;
            stats.expanded += maze_stats.expanded;
            stats.sparse_search_sec += maze_stats.search_sec;
            stats.sparse_materialize_sec +=
                maze_stats.materialize_sec;
            for (const auto& segment : routed) {
                const UnitEdge unit{segment.first, segment.second,
                                    segment.resource, demand};
                const auto found = candidate_units.find(segment.resource);
                if (found == candidate_units.end())
                    candidate_units.emplace(segment.resource, unit);
                else if (found->second.resource.kind != ResourceKind::Portal)
                    found->second.demand =
                        std::max(found->second.demand, demand);
            }
        }

        std::map<Vertex, int> raw_vertex_id;
        std::vector<Vertex> raw_vertices;
        auto raw_id = [&](const Vertex& vertex) {
            const auto found = raw_vertex_id.find(vertex);
            if (found != raw_vertex_id.end()) return found->second;
            const int id = static_cast<int>(raw_vertices.size());
            raw_vertex_id.emplace(vertex, id);
            raw_vertices.push_back(vertex);
            return id;
        };
        for (const auto& [resource, edge] : candidate_units) {
            (void)resource;
            (void)raw_id(edge.first);
            (void)raw_id(edge.second);
        }
        for (const auto& [vertex, node] : required) {
            (void)node;
            (void)raw_id(vertex);
        }
        if (raw_vertices.empty()) return false;

        Dsu tree_dsu(static_cast<int>(raw_vertices.size()));
        std::vector<UnitEdge> selected;
        selected.reserve(candidate_units.size());
        auto select_kind = [&](ResourceKind kind) {
            for (const auto& [resource, edge] : candidate_units) {
                if (resource.kind != kind) continue;
                const int first = raw_vertex_id[edge.first];
                const int second = raw_vertex_id[edge.second];
                if (tree_dsu.unite(first, second)) selected.push_back(edge);
            }
        };
        // HBT decisions belong to the topology plan and are mandatory
        // decomposition boundaries; planar sparse arcs are selected around
        // them, never in a four-phase portal state machine.
        select_kind(ResourceKind::Portal);
        select_kind(ResourceKind::Horizontal);
        select_kind(ResourceKind::Vertical);

        const int root = tree_dsu.find(0);
        for (const auto& [vertex, node] : required) {
            (void)node;
            if (tree_dsu.find(raw_vertex_id[vertex]) != root) {
                failure = CandidateFailure::Connectivity;
                return false;
            }
        }
        if (selected.size() + 1 != raw_vertices.size()) {
            failure = CandidateFailure::Connectivity;
            return false;
        }

        candidate = {};
        candidate.home_die = incumbent.home_die;
        candidate.allow_metal_sharing = incumbent.allow_metal_sharing;
        candidate.single_hbt_pair_only = incumbent.single_hbt_pair_only;
        candidate.nodes.reserve(raw_vertices.size());
        for (const Vertex& vertex : raw_vertices) {
            TreeNode node;
            node.vertex = vertex;
            const auto found = required.find(vertex);
            if (found != required.end()) {
                node.tag = found->second.tag;
                node.required = true;
            }
            candidate.nodes.push_back(node);
        }
        candidate.edges.reserve(selected.size());
        for (const UnitEdge& unit : selected) {
            Path path;
            path.vertices = {unit.first, unit.second};
            {   // levels fix: rebuild the unit step at its own planar level
                ResourceRef at_level;
                if (!graph_.resourceBetween(unit.first, unit.second, at_level,
                                            graph_.planarLevel(unit.resource)) ||
                    !(at_level == unit.resource))
                    return false;
                path.steps.push_back({unit.first, unit.second, at_level});
            }
            candidate.edges.emplace_back(
                raw_vertex_id[unit.first], raw_vertex_id[unit.second],
                std::move(path), unit.demand,
                std::vector<double>{unit.demand});
        }
        // candidate_units is resource-unique, raw_vertex_id is coordinate-
        // unique, and the DSU check above proves that selected is already a
        // connected acyclic unit-edge tree.  Avoid rebuilding the same maps
        // and DSU inside canonicalizeGeometricResourceTree for every rejected
        // whole-net proposal.  Fall back to the general canonicalizer only if
        // an unrequired leaf still needs pruning.
        bool needs_general_canonicalization = false;
        std::vector<int> degree(candidate.nodes.size(), 0);
        std::vector<unsigned char> portal_endpoint(candidate.nodes.size(), 0);
        for (const TreeEdge& edge : candidate.edges) {
            degree[edge.first]++;
            degree[edge.second]++;
            if (portalCount(edge.path) != 0) {
                portal_endpoint[edge.first] = 1;
                portal_endpoint[edge.second] = 1;
            }
        }
        for (int node = 0; node < static_cast<int>(candidate.nodes.size());
             ++node)
            if (degree[node] <= 1 && !candidate.nodes[node].required &&
                !portal_endpoint[node]) {
                needs_general_canonicalization = true;
                break;
            }
        GeometricCanonicalizationStats canonical_stats;
        if (needs_general_canonicalization) {
            if (!canonicalizeGeometricResourceTree(
                    graph_, candidate, &canonical_stats)) {
                failure = CandidateFailure::Canonicalization;
                return false;
            }
        } else if (!detail::compressCanonicalUnitTree(graph_, candidate) ||
                   !contractMetalSharingPair(graph_, candidate)) {
            failure = CandidateFailure::Canonicalization;
            return false;
        }
        stats.accepted_canonicalizations++;
        stats.merged_coordinate_nodes +=
            canonical_stats.merged_coordinate_nodes;
        stats.duplicate_resources += canonical_stats.duplicate_resources;
        stats.cycle_resources += canonical_stats.cycle_resources;
        stats.geometric_leaf_resources +=
            canonical_stats.pruned_leaf_resources;
        if (canonical_stats.merged_coordinate_nodes != 0 ||
            canonical_stats.duplicate_resources != 0 ||
            canonical_stats.cycle_resources != 0 ||
            canonical_stats.pruned_leaf_resources != 0)
            stats.geometric_canonical_trees++;
        if (!validateTree(candidate)) {
            failure = CandidateFailure::Canonicalization;
            return false;
        }
        failure = CandidateFailure::None;
        return true;
    }

    bool rerouteWholeNet(RouteTree& tree, RoundStats& stats) {
        const long long old_length = planarTreeLength(tree);
        const int old_hbts = hbtCount(tree);
        if (!metalSharingHbtCountAllowed(tree, old_hbts))
            return false;
        auto ledger_begin = std::chrono::steady_clock::now();
        if (!detail::appendTreeDemand(graph_, tree, -1.0)) return false;
        stats.whole_ledger_sec += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - ledger_begin).count();

        RouteTree candidate;
        CandidateFailure failure = CandidateFailure::Other;
        const auto candidate_begin = std::chrono::steady_clock::now();
        if (!buildCandidate(tree, candidate, stats, failure)) {
            stats.whole_candidate_sec += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - candidate_begin).count();
            ledger_begin = std::chrono::steady_clock::now();
            (void)detail::appendTreeDemand(graph_, tree, 1.0);
            stats.whole_ledger_sec += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - ledger_begin).count();
            stats.unreachable++;
            if (failure == CandidateFailure::SparseMaze)
                stats.sparse_maze_failures++;
            else if (failure == CandidateFailure::Connectivity)
                stats.sparse_connectivity_failures++;
            else if (failure == CandidateFailure::Canonicalization)
                stats.sparse_canonicalization_failures++;
            else
                stats.sparse_other_failures++;
            return false;
        }
        stats.whole_candidate_sec += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - candidate_begin).count();
        const auto delta_begin = std::chrono::steady_clock::now();
        const Delta delta = compareAfterRipup(tree, candidate);
        stats.whole_delta_sec += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - delta_begin).count();
        if (!delta.accepted) {
            ledger_begin = std::chrono::steady_clock::now();
            if (!detail::appendTreeDemand(graph_, tree, 1.0)) std::abort();
            stats.whole_ledger_sec += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - ledger_begin).count();
            return false;
        }

        const int new_hbts = hbtCount(candidate);
        ledger_begin = std::chrono::steady_clock::now();
        if (new_hbts < 0 ||
            !detail::appendTreeDemand(graph_, candidate, 1.0))
            std::abort();
        stats.whole_ledger_sec += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - ledger_begin).count();
        tree = std::move(candidate);
        stats.accepted++;
        stats.accepted_exact++;
        stats.wirelength_delta += planarTreeLength(tree) - old_length;
        stats.hbt_delta += new_hbts - old_hbts;
        if (new_hbts == 0)
            stats.accepted_zero_hbt++;
        else if (new_hbts == 2)
            stats.accepted_two_hbt++;
        return true;
    }

    ResourceGraph& graph_;
    int sparse_interval_ = 10;
    int sparse_offset_ = 0;
    PlanarConnectionMode connection_mode_ =
        PlanarConnectionMode::UnrestrictedMaze;
    int pattern_maximum_bends_ = 3;
    int maze_maximum_expansion_ = -1;
    DieLocalImplicitMaze implicit_maze_;
    mutable std::vector<PlanarPriceCacheEntry> horizontal_price_cache_;
    mutable std::vector<PlanarPriceCacheEntry> vertical_price_cache_;
    struct alignas(64) PriceCacheCounts {
        std::uint64_t hits = 0;
        std::uint64_t misses = 0;
    };
    void recordPriceCacheCount(bool hit) const {
        if (parallel_price_counters_.empty()) {
            if (hit) ++planar_price_cache_hits_;
            else ++planar_price_cache_misses_;
            return;
        }
        int worker = 0;
#ifdef _OPENMP
        worker = omp_get_thread_num();
#endif
        auto& counters = parallel_price_counters_.at(worker);
        if (hit) ++counters.hits;
        else ++counters.misses;
    }
    std::uint64_t priceCacheCount(bool hits) const {
        std::uint64_t result = hits ? planar_price_cache_hits_
                                    : planar_price_cache_misses_;
        for (const auto& counters : parallel_price_counters_)
            result += hits ? counters.hits : counters.misses;
        return result;
    }
    mutable std::vector<PriceCacheCounts> parallel_price_counters_;
    mutable std::uint64_t planar_price_cache_hits_ = 0;
    mutable std::uint64_t planar_price_cache_misses_ = 0;
    bool use_demand_overlay_ = false;
    std::vector<double> demand_overlay_delta_;
    std::vector<unsigned int> demand_overlay_stamp_;
    unsigned int demand_overlay_generation_ = 0;
    std::vector<std::vector<TreeAdjacency>> tree_adjacency_;
    std::vector<int> active_tree_vertices_;
    std::vector<unsigned int> component_stamp_;
    unsigned int component_generation_ = 0;
};

}  // namespace f3dgr::heterogeneous_coarse
#endif  // F3DGR_MAZE_RRR_PART_7

#if defined(F3DGR_MAZE_RRR_PART_8)
// Definitions are provided by reporting.hpp; this boundary remains empty
// because the scheduler uses the reporting-owned value contract.
#endif  // F3DGR_MAZE_RRR_PART_8

#if defined(F3DGR_MAZE_RRR_PART_9)
// ---- moved source boundary: maze_rrr/complete_hbt_maze_service_state.hpp ----

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace f3dgr {

// Discovery may use the complete old-image rip-up as an optimistic bound, but
// it must not invent a stage-specific acceptance threshold.  This tolerance is
// only for floating-point equality around zero.
constexpr double kPairedHbtReplacementTofTolerance = 1.0e-9;

// A replacement scope owns every old route edge that must be released by one
// atomic transaction.  Input edge order and repeated IDs are representation
// details, so the constructor removes both from the identity.  Per-edge typed
// demand (wire NDR versus unit HBT/via demand) belongs to the frozen resource
// image, not to scope identity; a scalar demand factor would split one atomic
// mixed-layer scope into several fictitious scopes.
class PairedHbtReplacementScopeIdentity {
public:
    PairedHbtReplacementScopeIdentity() = default;

    PairedHbtReplacementScopeIdentity(
        int net_id,
        std::vector<int> replacement_edge_ids)
        : net_id_(net_id),
          replacement_edge_ids_(std::move(replacement_edge_ids)) {
        std::sort(replacement_edge_ids_.begin(),
                  replacement_edge_ids_.end());
        replacement_edge_ids_.erase(
            std::unique(replacement_edge_ids_.begin(),
                        replacement_edge_ids_.end()),
            replacement_edge_ids_.end());
    }

    int netId() const noexcept { return net_id_; }

    const std::vector<int>& replacementEdgeIds() const noexcept {
        return replacement_edge_ids_;
    }

    friend bool operator==(const PairedHbtReplacementScopeIdentity& lhs,
                           const PairedHbtReplacementScopeIdentity& rhs) {
        return std::tie(lhs.net_id_, lhs.replacement_edge_ids_) ==
               std::tie(rhs.net_id_, rhs.replacement_edge_ids_);
    }

    friend bool operator!=(const PairedHbtReplacementScopeIdentity& lhs,
                           const PairedHbtReplacementScopeIdentity& rhs) {
        return !(lhs == rhs);
    }

    friend bool operator<(const PairedHbtReplacementScopeIdentity& lhs,
                          const PairedHbtReplacementScopeIdentity& rhs) {
        return std::tie(lhs.net_id_, lhs.replacement_edge_ids_) <
               std::tie(rhs.net_id_, rhs.replacement_edge_ids_);
    }

private:
    int net_id_ = -1;
    std::vector<int> replacement_edge_ids_;
};

enum class PairedHbtReplacementRealizationMask : std::uint8_t {
    None = 0,
    Ordinary = 1U << 0U,
    PairedHbt = 1U << 1U,
};

constexpr PairedHbtReplacementRealizationMask operator|(
    PairedHbtReplacementRealizationMask lhs,
    PairedHbtReplacementRealizationMask rhs) noexcept {
    return static_cast<PairedHbtReplacementRealizationMask>(
        static_cast<std::uint8_t>(lhs) | static_cast<std::uint8_t>(rhs));
}

inline PairedHbtReplacementRealizationMask& operator|=(
    PairedHbtReplacementRealizationMask& lhs,
    PairedHbtReplacementRealizationMask rhs) noexcept {
    lhs = lhs | rhs;
    return lhs;
}

constexpr bool pairedHbtReplacementHasRealization(
    PairedHbtReplacementRealizationMask mask,
    PairedHbtReplacementRealizationMask realization) noexcept {
    return (static_cast<std::uint8_t>(mask) &
            static_cast<std::uint8_t>(realization)) ==
           static_cast<std::uint8_t>(realization);
}

struct PairedHbtReplacementScope {
    PairedHbtReplacementScopeIdentity identity;
    PairedHbtReplacementRealizationMask realization_mask =
        PairedHbtReplacementRealizationMask::None;
};

// Ordinary and paired-HBT routes are alternative realizations of one search
// slot only when they release exactly the same old-image scope.  A partial
// overlap is deliberately not enough: combining those masks would compare
// transactions with different release credit as if they were interchangeable.
inline bool mergePairedHbtReplacementRealizations(
    PairedHbtReplacementScope& destination,
    const PairedHbtReplacementScope& source) noexcept {
    if (destination.identity != source.identity) return false;
    destination.realization_mask |= source.realization_mask;
    return true;
}

struct PairedHbtTofRipupUpperBound {
    bool valid = false;
    std::size_t touched_resources = 0;
    double upper_bound = 0.0;
};

// Evaluate the largest possible authoritative TOF reduction of a replacement:
// release its *complete* old image and optimistically add no new wire at all.
// Every realizable after-image adds non-negative demand, so no replacement of
// this scope can improve TOF by more than this value.
//
// `full_old_remove` uses the production signed-delta convention: every value is
// non-positive.  Duplicate resource IDs are summed before evaluation.  Invalid
// indices/states, positive additions, or removing more demand than exists make
// the result invalid instead of granting optimistic credit to a malformed
// scope.
template <typename DemandScalar, typename CapacityScalar>
inline PairedHbtTofRipupUpperBound
evaluatePairedHbtFullOldRemoveTofUpperBound(
    const std::vector<std::pair<int, double>>& full_old_remove,
    const std::vector<DemandScalar>& authoritative_demand,
    const std::vector<CapacityScalar>& authoritative_capacity) {
    static_assert(std::is_arithmetic<DemandScalar>::value,
                  "demand values must be arithmetic");
    static_assert(std::is_arithmetic<CapacityScalar>::value,
                  "capacity values must be arithmetic");

    PairedHbtTofRipupUpperBound result;
    if (authoritative_demand.size() != authoritative_capacity.size())
        return result;

    std::map<int, long double> aggregate_remove;
    for (const auto& entry : full_old_remove) {
        if (entry.first < 0 ||
            static_cast<std::size_t>(entry.first) >=
                authoritative_demand.size() ||
            !std::isfinite(entry.second) || entry.second > 0.0) {
            return result;
        }
        aggregate_remove[entry.first] +=
            static_cast<long double>(entry.second);
    }

    long double bound = 0.0L;
    for (const auto& entry : aggregate_remove) {
        const std::size_t resource_id =
            static_cast<std::size_t>(entry.first);
        const long double demand = static_cast<long double>(
            authoritative_demand[resource_id]);
        const long double capacity = static_cast<long double>(
            authoritative_capacity[resource_id]);
        const long double remove_delta = entry.second;
        if (!std::isfinite(demand) || !std::isfinite(capacity) ||
            !std::isfinite(remove_delta) || demand < 0.0L ||
            capacity < 0.0L || remove_delta > 0.0L ||
            demand + remove_delta <
                -static_cast<long double>(
                    kPairedHbtReplacementTofTolerance)) {
            return result;
        }
        if (remove_delta == 0.0L) continue;

        const long double demand_after =
            std::max(0.0L, demand + remove_delta);
        const long double overflow_before =
            std::max(0.0L, demand - capacity);
        const long double overflow_after =
            std::max(0.0L, demand_after - capacity);
        bound += overflow_before - overflow_after;
        ++result.touched_resources;
    }

    if (!std::isfinite(bound)) return result;
    result.valid = true;
    result.upper_bound = static_cast<double>(std::max(0.0L, bound));
    return result;
}

// A zero/tolerance-only rip-up cannot support a strictly improving complete
// replacement.  Exact acceptance must still replay both release and addition;
// this predicate is only a mathematically safe discovery filter.
inline bool pairedHbtFullOldRemoveCanStrictlyImproveTof(
    const PairedHbtTofRipupUpperBound& bound) noexcept {
    return bound.valid && std::isfinite(bound.upper_bound) &&
           bound.upper_bound > kPairedHbtReplacementTofTolerance;
}

}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_9

#if defined(F3DGR_MAZE_RRR_PART_10)
// ---- moved source boundary: maze_rrr/residual_overflow_event_index.hpp ----
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <vector>

namespace f3dgr {
namespace residual_overflow_event_index {

using Revision = std::uint64_t;

struct Update {
    int resource_id = -1;
    int domain_id = -1;
    bool hot = false;
};

struct Telemetry {
    std::uint64_t full_builds = 0;
    std::uint64_t incremental_updates = 0;
    std::uint64_t updated_edges = 0;
    std::uint64_t invalidations = 0;
};

enum class IncrementalResult : unsigned char {
    Applied = 0,
    NotBuilt,
    RevisionMismatch,
    InvalidUpdate,
};

// Exact revisioned membership index for authoritative overfull wire edges.
// The caller performs the physical demand/capacity test; this class owns only
// deterministic hot-set membership and the full-build/incremental-update
// protocol.  A failed build or revision mismatch invalidates the derived cache,
// never the authoritative routing state.
class Index {
  public:
    bool current(Revision revision) const noexcept {
        return complete_ && revision_ == revision;
    }

    bool complete() const noexcept { return complete_; }
    Revision revision() const noexcept { return revision_; }
    bool building() const noexcept { return building_; }

    void beginFullBuild(Revision revision) {
        hot_by_domain_.clear();
        complete_ = false;
        building_ = true;
        build_revision_ = revision;
        ++telemetry_.full_builds;
    }

    bool addHotDuringFullBuild(int resource_id, int domain_id) {
        if (!building_ || resource_id < 0 || domain_id < 0) return false;
        hot_by_domain_[domain_id].insert(resource_id);
        return true;
    }

    bool finishFullBuild() noexcept {
        if (!building_) return false;
        revision_ = build_revision_;
        building_ = false;
        complete_ = true;
        return true;
    }

    void abandonFullBuild() noexcept {
        hot_by_domain_.clear();
        building_ = false;
        complete_ = false;
        revision_ = std::numeric_limits<Revision>::max();
        ++telemetry_.invalidations;
    }

    IncrementalResult applyIncremental(
        Revision next_revision,
        const std::vector<Update>& updates) {
        if (!complete_ || building_) return IncrementalResult::NotBuilt;
        if (revision_ == std::numeric_limits<Revision>::max() ||
            revision_ + 1 != next_revision)
            return IncrementalResult::RevisionMismatch;
        for (const Update& update : updates) {
            if (update.resource_id < 0 || update.domain_id < 0)
                return IncrementalResult::InvalidUpdate;
        }
        for (const Update& update : updates) {
            auto& resources = hot_by_domain_[update.domain_id];
            if (update.hot) {
                resources.insert(update.resource_id);
            } else {
                resources.erase(update.resource_id);
                if (resources.empty())
                    hot_by_domain_.erase(update.domain_id);
            }
        }
        revision_ = next_revision;
        ++telemetry_.incremental_updates;
        telemetry_.updated_edges += updates.size();
        return IncrementalResult::Applied;
    }

    void invalidate() noexcept {
        hot_by_domain_.clear();
        building_ = false;
        complete_ = false;
        revision_ = std::numeric_limits<Revision>::max();
        ++telemetry_.invalidations;
    }

    const std::set<int>* hotResources(int domain_id) const noexcept {
        const auto found = hot_by_domain_.find(domain_id);
        return found == hot_by_domain_.end() ? nullptr : &found->second;
    }

    const Telemetry& telemetry() const noexcept { return telemetry_; }

  private:
    bool complete_ = false;
    bool building_ = false;
    Revision revision_ = std::numeric_limits<Revision>::max();
    Revision build_revision_ = 0;
    std::map<int, std::set<int>> hot_by_domain_;
    Telemetry telemetry_;
};

}  // namespace residual_overflow_event_index
}  // namespace f3dgr


// 资源 transaction 的实现归属于 resources 边界。它只准备、校验并提交
// signed resource change；route publication、全局数组 owner 和调用顺序仍
// 由原 routing 模块负责。

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <utility>
#include <vector>
namespace f3dgr {

// This helper owns only the signed shared-resource half of a routing
// transaction.  Route-array publication and canonical-graph refresh remain
// router responsibilities, but they can use this plan as the resource
// preflight/journal on either side of that publication.
enum class RoutingCandidateTransactionFailure : unsigned char {
    None = 0,
    EmptySelection,
    InvalidSelection,
    InvalidSnapshot,
    UnknownResource,
    StaleResource,
    NegativeDemand,
    HardCapacity,
    NonFiniteValue,
    WriteRejected,
    WriteMismatch,
    RollbackFailed,
    RoutePublishRejected,
    RouteRollbackFailed,
};

struct RoutingPairedHbtCommitCounts {
    long long add = 0;
    long long move = 0;
    long long remove = 0;

    long long total() const { return add + move + remove; }

    friend bool operator==(const RoutingPairedHbtCommitCounts& lhs,
                           const RoutingPairedHbtCommitCounts& rhs) {
        return lhs.add == rhs.add && lhs.move == rhs.move &&
               lhs.remove == rhs.remove;
    }
};

inline void countRoutingPairedHbtKind(
    RoutingCandidateKind kind,
    RoutingPairedHbtCommitCounts& counts) {
    if (kind == RoutingCandidateKind::HbtPairAdd) {
        ++counts.add;
    } else if (kind == RoutingCandidateKind::HbtPairMove) {
        ++counts.move;
    } else if (kind == RoutingCandidateKind::HbtPairRemove) {
        ++counts.remove;
    }
}

struct RoutingSignedResourceMutation {
    RoutingResourceKey key;
    double before = 0.0;
    double capacity = std::numeric_limits<double>::infinity();
    double delta = 0.0;
    double after = 0.0;
    bool hard_constraint = true;
};

struct RoutingCandidateTransactionPlan {
    bool feasible = false;
    RoutingCandidateTransactionFailure failure =
        RoutingCandidateTransactionFailure::None;
    RoutingResourceKey failed_resource;
    int failed_candidate_index = -1;
    std::vector<RoutingSignedResourceMutation> resources;
    RoutingPairedHbtCommitCounts paired_hbt_counts;
    long long hbt_unit_delta = 0;
};

struct RoutingCandidateTransactionResult {
    bool committed = false;
    // True means every resource is back at the plan's exact before-image.
    bool rolled_back = false;
    // True only when recovery could not establish a complete before-image
    // (failed commit) or after-image (failed explicit rollback).
    bool rollback_failed = false;
    RoutingCandidateTransactionFailure failure =
        RoutingCandidateTransactionFailure::None;
    RoutingResourceKey failed_resource;
    // Counts are populated only for a fully committed transaction.  A failed
    // or rolled-back transaction must never look like retained pair work.
    RoutingPairedHbtCommitCounts committed_paired_hbt;
};

// Route publication and the signed shared-resource commit form one production
// transaction.  The route publisher may perform its own after-image audit and
// return false after a partial write; rollback_route must therefore restore the
// complete route before-image whenever publication was attempted.
struct RoutingCandidateAtomicPublishResult {
    bool committed = false;
    bool route_publish_attempted = false;
    bool route_published = false;
    bool route_rolled_back = false;
    bool route_rollback_failed = false;
    RoutingCandidateTransactionFailure failure =
        RoutingCandidateTransactionFailure::None;
    RoutingResourceKey failed_resource;
    RoutingCandidateTransactionResult resources;
};

namespace routing_candidate_transaction_detail {

inline bool sameSnapshotValue(double lhs,
                              double rhs,
                              double tolerance) {
    if (std::isnan(lhs) || std::isnan(rhs)) return false;
    if (std::isinf(lhs) || std::isinf(rhs)) return lhs == rhs;
    return std::abs(lhs - rhs) <= std::max(0.0, tolerance);
}

inline bool sameDemand(double lhs, double rhs, double tolerance) {
    return std::isfinite(lhs) && std::isfinite(rhs) &&
           std::abs(lhs - rhs) <= std::max(0.0, tolerance);
}

template <typename ReadDemand>
bool allResourcesMatch(
    const std::vector<RoutingSignedResourceMutation>& resources,
    bool match_after,
    ReadDemand&& read_demand,
    double tolerance,
    RoutingResourceKey* failed_resource) {
    for (const auto& resource : resources) {
        const std::optional<double> current = read_demand(resource.key);
        const double expected = match_after ? resource.after
                                            : resource.before;
        if (!current.has_value() ||
            !sameDemand(*current, expected, tolerance)) {
            if (failed_resource != nullptr)
                *failed_resource = resource.key;
            return false;
        }
    }
    return true;
}

template <typename ReadDemand, typename WriteDemand>
bool restoreResourceImage(
    const std::vector<RoutingSignedResourceMutation>& resources,
    bool restore_after,
    ReadDemand&& read_demand,
    WriteDemand&& write_demand,
    double tolerance,
    RoutingResourceKey* failed_resource) {
    bool writes_ok = true;
    for (auto it = resources.rbegin(); it != resources.rend(); ++it) {
        const double target = restore_after ? it->after : it->before;
        const std::optional<double> current = read_demand(it->key);
        if (current.has_value() &&
            sameDemand(*current, target, tolerance)) {
            continue;
        }
        if (!write_demand(it->key, target)) {
            writes_ok = false;
            if (failed_resource != nullptr)
                *failed_resource = it->key;
        }
    }
    RoutingResourceKey mismatch;
    const bool image_ok = allResourcesMatch(
        resources, restore_after, read_demand, tolerance, &mismatch);
    if (!image_ok && failed_resource != nullptr)
        *failed_resource = mismatch;
    return writes_ok && image_ok;
}

}  // namespace routing_candidate_transaction_detail

// read_demand(key) returns the authoritative current demand, or nullopt when
// the resource is unknown.  This makes the plan usable with raw wire/HBT/via
// arrays and with the corridor ledger without owning either database.
template <typename ReadDemand>
RoutingCandidateTransactionPlan prepareRoutingCandidateTransaction(
    std::vector<RoutingCandidatePatch> candidates,
    const std::vector<int>& selected_indices,
    const RoutingBatchSelectionPolicy& policy,
    ReadDemand&& read_demand,
    double tolerance = 1.0e-9) {
    RoutingCandidateTransactionPlan plan;
    tolerance = std::max(0.0, tolerance);
    if (selected_indices.empty()) {
        plan.failure = RoutingCandidateTransactionFailure::EmptySelection;
        return plan;
    }
    if (static_cast<long long>(selected_indices.size()) >
        static_cast<long long>(std::max(0, policy.max_selected))) {
        plan.failure = RoutingCandidateTransactionFailure::InvalidSelection;
        return plan;
    }

    for (auto& candidate : candidates) candidate.canonicalize();
    const RoutingBatchValidation validation =
        validateRoutingBatchSelection(candidates, selected_indices, policy);
    if (!validation.feasible) {
        plan.failure = RoutingCandidateTransactionFailure::InvalidSelection;
        return plan;
    }

    struct Aggregate {
        double before = 0.0;
        double capacity = std::numeric_limits<double>::infinity();
        double delta = 0.0;
        bool hard_constraint = false;
        bool initialized = false;
        bool consistent = true;
    };
    std::map<RoutingResourceKey, Aggregate> aggregate;
    std::set<int> seen;
    for (int candidate_index : selected_indices) {
        if (candidate_index < 0 ||
            candidate_index >= static_cast<int>(candidates.size()) ||
            !seen.insert(candidate_index).second) {
            plan.failure =
                RoutingCandidateTransactionFailure::InvalidSelection;
            plan.failed_candidate_index = candidate_index;
            return plan;
        }
        const RoutingCandidatePatch& candidate = candidates[candidate_index];
        countRoutingPairedHbtKind(candidate.id.kind,
                                  plan.paired_hbt_counts);
        const long long hbt_delta =
            static_cast<long long>(candidate.hbt_unit_delta);
        if ((hbt_delta > 0 &&
             plan.hbt_unit_delta >
                 std::numeric_limits<long long>::max() - hbt_delta) ||
            (hbt_delta < 0 &&
             plan.hbt_unit_delta <
                 std::numeric_limits<long long>::min() - hbt_delta)) {
            plan.failure =
                RoutingCandidateTransactionFailure::NonFiniteValue;
            plan.failed_candidate_index = candidate_index;
            return plan;
        }
        plan.hbt_unit_delta += hbt_delta;

        for (const RoutingCapacityDelta& edit :
             candidate.capacity_deltas) {
            if (edit.key.index < 0 || !edit.snapshot_consistent ||
                !std::isfinite(edit.before) || edit.before < -tolerance ||
                std::isnan(edit.capacity) ||
                !std::isfinite(edit.delta)) {
                plan.failure = !edit.snapshot_consistent
                    ? RoutingCandidateTransactionFailure::InvalidSnapshot
                    : RoutingCandidateTransactionFailure::NonFiniteValue;
                plan.failed_resource = edit.key;
                plan.failed_candidate_index = candidate_index;
                return plan;
            }
            Aggregate& item = aggregate[edit.key];
            if (!item.initialized) {
                item.before = std::max(0.0, edit.before);
                item.capacity = edit.capacity;
                item.hard_constraint = edit.hard_constraint;
                item.initialized = true;
            } else {
                item.consistent = item.consistent &&
                    routing_candidate_transaction_detail::sameSnapshotValue(
                        item.before, edit.before, tolerance) &&
                    routing_candidate_transaction_detail::sameSnapshotValue(
                        item.capacity, edit.capacity, tolerance);
                item.hard_constraint = item.hard_constraint ||
                                       edit.hard_constraint;
            }
            item.delta += edit.delta;
            if (!std::isfinite(item.delta)) {
                plan.failure =
                    RoutingCandidateTransactionFailure::NonFiniteValue;
                plan.failed_resource = edit.key;
                plan.failed_candidate_index = candidate_index;
                return plan;
            }
        }
    }

    plan.resources.reserve(aggregate.size());
    for (const auto& entry : aggregate) {
        const RoutingResourceKey key = entry.first;
        const Aggregate& item = entry.second;
        if (!item.initialized || !item.consistent) {
            plan.failure =
                RoutingCandidateTransactionFailure::InvalidSnapshot;
            plan.failed_resource = key;
            return plan;
        }
        const std::optional<double> current = read_demand(key);
        if (!current.has_value()) {
            plan.failure =
                RoutingCandidateTransactionFailure::UnknownResource;
            plan.failed_resource = key;
            return plan;
        }
        if (!std::isfinite(*current)) {
            plan.failure =
                RoutingCandidateTransactionFailure::NonFiniteValue;
            plan.failed_resource = key;
            return plan;
        }
        if (!routing_candidate_transaction_detail::sameDemand(
                *current, item.before, tolerance)) {
            plan.failure = RoutingCandidateTransactionFailure::StaleResource;
            plan.failed_resource = key;
            return plan;
        }
        const double after_raw = item.before + item.delta;
        if (!std::isfinite(after_raw)) {
            plan.failure =
                RoutingCandidateTransactionFailure::NonFiniteValue;
            plan.failed_resource = key;
            return plan;
        }
        if (after_raw < -tolerance) {
            plan.failure = RoutingCandidateTransactionFailure::NegativeDemand;
            plan.failed_resource = key;
            return plan;
        }
        const RoutingResourceSnapshot snapshot{
            item.before, item.capacity, item.consistent};
        if (item.hard_constraint && !routingResourceDeltaFeasible(
                snapshot, item.delta, tolerance)) {
            plan.failure = RoutingCandidateTransactionFailure::HardCapacity;
            plan.failed_resource = key;
            return plan;
        }
        RoutingSignedResourceMutation mutation;
        mutation.key = key;
        mutation.before = item.before;
        mutation.capacity = item.capacity;
        mutation.delta = item.delta;
        mutation.after = std::max(0.0, after_raw);
        mutation.hard_constraint = item.hard_constraint;
        plan.resources.push_back(mutation);
    }
    plan.feasible = true;
    plan.failure = RoutingCandidateTransactionFailure::None;
    return plan;
}

// write_demand(key, value) must set an exact authoritative demand and return
// whether the write succeeded.  The helper verifies every write through
// read_demand and restores the complete before-image on any failure.
template <typename ReadDemand, typename WriteDemand>
RoutingCandidateTransactionResult commitRoutingCandidateTransaction(
    const RoutingCandidateTransactionPlan& plan,
    ReadDemand&& read_demand,
    WriteDemand&& write_demand,
    double tolerance = 1.0e-9) {
    RoutingCandidateTransactionResult result;
    tolerance = std::max(0.0, tolerance);
    if (!plan.feasible) {
        result.failure = plan.failure ==
                                 RoutingCandidateTransactionFailure::None
                             ? RoutingCandidateTransactionFailure::InvalidSelection
                             : plan.failure;
        result.failed_resource = plan.failed_resource;
        return result;
    }
    if (!routing_candidate_transaction_detail::allResourcesMatch(
            plan.resources, false, read_demand, tolerance,
            &result.failed_resource)) {
        result.failure = RoutingCandidateTransactionFailure::StaleResource;
        return result;
    }

    for (const auto& resource : plan.resources) {
        if (!write_demand(resource.key, resource.after)) {
            result.failure =
                RoutingCandidateTransactionFailure::WriteRejected;
            result.failed_resource = resource.key;
            const bool restored =
                routing_candidate_transaction_detail::restoreResourceImage(
                    plan.resources, false, read_demand, write_demand,
                    tolerance, &result.failed_resource);
            result.rolled_back = restored;
            result.rollback_failed = !restored;
            if (!restored)
                result.failure =
                    RoutingCandidateTransactionFailure::RollbackFailed;
            return result;
        }
        const std::optional<double> written = read_demand(resource.key);
        if (!written.has_value() ||
            !routing_candidate_transaction_detail::sameDemand(
                *written, resource.after, tolerance)) {
            result.failure =
                RoutingCandidateTransactionFailure::WriteMismatch;
            result.failed_resource = resource.key;
            const bool restored =
                routing_candidate_transaction_detail::restoreResourceImage(
                    plan.resources, false, read_demand, write_demand,
                    tolerance, &result.failed_resource);
            result.rolled_back = restored;
            result.rollback_failed = !restored;
            if (!restored)
                result.failure =
                    RoutingCandidateTransactionFailure::RollbackFailed;
            return result;
        }
    }

    result.committed = true;
    result.committed_paired_hbt = plan.paired_hbt_counts;
    return result;
}

// Revert a previously committed resource transaction.  The complete
// after-image is checked before any write.  If a rollback write fails, the
// helper attempts to restore the committed after-image rather than leaving a
// half-rolled-back ledger.
template <typename ReadDemand, typename WriteDemand>
RoutingCandidateTransactionResult rollbackRoutingCandidateTransaction(
    const RoutingCandidateTransactionPlan& plan,
    ReadDemand&& read_demand,
    WriteDemand&& write_demand,
    double tolerance = 1.0e-9) {
    RoutingCandidateTransactionResult result;
    tolerance = std::max(0.0, tolerance);
    if (!plan.feasible) {
        result.failure = plan.failure ==
                                 RoutingCandidateTransactionFailure::None
                             ? RoutingCandidateTransactionFailure::InvalidSelection
                             : plan.failure;
        result.failed_resource = plan.failed_resource;
        return result;
    }
    if (!routing_candidate_transaction_detail::allResourcesMatch(
            plan.resources, true, read_demand, tolerance,
            &result.failed_resource)) {
        result.failure = RoutingCandidateTransactionFailure::StaleResource;
        return result;
    }

    const bool restored_before =
        routing_candidate_transaction_detail::restoreResourceImage(
            plan.resources, false, read_demand, write_demand, tolerance,
            &result.failed_resource);
    if (restored_before) {
        result.rolled_back = true;
        return result;
    }

    // Rollback itself was interrupted.  Recover the prior committed image so
    // callers get one coherent state even though the rollback request failed.
    const bool restored_after =
        routing_candidate_transaction_detail::restoreResourceImage(
            plan.resources, true, read_demand, write_demand, tolerance,
            &result.failed_resource);
    result.rollback_failed = !restored_after;
    result.failure = restored_after
        ? RoutingCandidateTransactionFailure::WriteRejected
        : RoutingCandidateTransactionFailure::RollbackFailed;
    return result;
}

// Atomically publish route after-images and their signed shared-resource
// after-image.  Resource freshness is checked both before route publication
// and again by commitRoutingCandidateTransaction after the route audit.  Thus a
// stale resource cannot be silently folded into the selected batch, including
// a change that occurs while route slices are being published.
template <typename ReadDemand,
          typename WriteDemand,
          typename PublishRoute,
          typename RollbackRoute>
RoutingCandidateAtomicPublishResult
commitRoutingCandidateTransactionWithRoutePublication(
    const RoutingCandidateTransactionPlan& plan,
    ReadDemand&& read_demand,
    WriteDemand&& write_demand,
    PublishRoute&& publish_route,
    RollbackRoute&& rollback_route,
    double tolerance = kRoutingFloatDemandTolerance) {
    RoutingCandidateAtomicPublishResult result;
    tolerance = std::max(0.0, tolerance);
    if (!plan.feasible) {
        result.failure = plan.failure ==
                                 RoutingCandidateTransactionFailure::None
                             ? RoutingCandidateTransactionFailure::InvalidSelection
                             : plan.failure;
        result.failed_resource = plan.failed_resource;
        result.resources.failure = result.failure;
        result.resources.failed_resource = result.failed_resource;
        return result;
    }

    // Do not touch route state when the prepared resource snapshot is already
    // stale.  commitRoutingCandidateTransaction repeats this check after route
    // publication to close the publication window as well.
    if (!routing_candidate_transaction_detail::allResourcesMatch(
            plan.resources, false, read_demand, tolerance,
            &result.failed_resource)) {
        result.failure = RoutingCandidateTransactionFailure::StaleResource;
        result.resources.failure = result.failure;
        result.resources.failed_resource = result.failed_resource;
        return result;
    }

    result.route_publish_attempted = true;
    if (!publish_route()) {
        result.failure =
            RoutingCandidateTransactionFailure::RoutePublishRejected;
        result.route_rolled_back = rollback_route();
        result.route_rollback_failed = !result.route_rolled_back;
        if (result.route_rollback_failed)
            result.failure =
                RoutingCandidateTransactionFailure::RouteRollbackFailed;
        return result;
    }
    result.route_published = true;

    result.resources = commitRoutingCandidateTransaction(
        plan, read_demand, write_demand, tolerance);
    if (result.resources.committed) {
        result.committed = true;
        return result;
    }

    result.failure = result.resources.failure;
    result.failed_resource = result.resources.failed_resource;
    result.route_rolled_back = rollback_route();
    result.route_rollback_failed = !result.route_rolled_back;
    if (result.route_rollback_failed)
        result.failure = RoutingCandidateTransactionFailure::RouteRollbackFailed;
    return result;
}

}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_10

#if defined(F3DGR_MAZE_RRR_PART_11)
// ---- moved source boundary: maze_rrr/graph_3d_maze.hpp ----


#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr {

// Dependency-free view of the final canonical route graph.  point_id and
// route_slot are adapter-owned stable identities (normally route point and route
// slot indices); the cleanup core never reads global routing state.
struct GuideCleanupPoint {
    int point_id = -1;
    int layer = -1;
    int x = -1;
    int y = -1;
    int die = -1;
    bool hbt_endpoint = false;
};

struct GuideCleanupGraphEdge {
    int edge_id = -1;
    int route_slot = -1;
    int original_net_id = -1;
    int net_id = -1;
    int subnet_id = -1;
    int first_point_id = -1;
    int second_point_id = -1;
    bool active = true;
    bool hbt = false;
    // Set when the adapter knows that the route slot contains geometry not
    // represented by this edge view.  The core also derives sharing when a
    // visible route slot has an edge outside the proposed leaf chain.
    bool shared_route_slot = false;
};

struct GuideCleanupTerminal {
    int terminal_id = -1;
    int original_net_id = -1;
    int net_id = -1;
    int subnet_id = -1;
    int committed_point_id = -1;
    bool committed = true;
};

struct GuideCleanupInput {
    std::vector<GuideCleanupPoint> points;
    std::vector<GuideCleanupGraphEdge> edges;
    std::vector<GuideCleanupTerminal> terminals;
    // The production adapter counts logical pin groups for which no valid
    // committed access point can be represented in the routing graph.  A
    // cleanup pass must fail closed in that case: falling back to a preferred
    // or arbitrary access point would silently change the output AP contract.
    std::size_t missing_committed_access = 0;
    // A terminal connected directly to a branch has no redundant internal
    // leaf chain to collapse.  Keeping this at two also prevents a pure edge
    // rewrite from being reported as guide cleanup.
    std::size_t minimum_replaced_edges = 2;
};

using GuideCleanupRoutePair = std::pair<int, int>;
using GuideCleanupReplacementOptions =
    std::vector<std::vector<GuideCleanupRoutePair>>;

struct TerminalLeafCleanupScope {
    int terminal_id = -1;
    int original_net_id = -1;
    int net_id = -1;
    int subnet_id = -1;
    int terminal_point_id = -1;
    int branch_point_id = -1;
    std::vector<int> replaced_edge_ids;
    std::vector<int> replaced_route_slots;
    std::vector<GuideCleanupRoutePair> old_pairs;
};

// Geometry/layer candidate generation stays in the production adapter because
// it owns preferred directions, legal layers and encoded bend points.  The
// pure core owns the graph-safety boundary and deterministic candidate order.
using TerminalLeafReplacementBuilder = std::function<
    GuideCleanupReplacementOptions(const TerminalLeafCleanupScope&)>;

// Optional cooperative stop hook used by the production deadline.  The core
// checks it while building graph indexes, walking terminal chains and
// enumerating replacements.  A stopped result never exposes a partial
// candidate set to batch selection.
using GuideCleanupStopPredicate = std::function<bool()>;

struct TerminalLeafCleanupCandidate {
    int terminal_id = -1;
    int original_net_id = -1;
    int net_id = -1;
    int subnet_id = -1;
    int terminal_point_id = -1;
    int branch_point_id = -1;
    std::vector<int> replaced_edge_ids;
    std::vector<int> replaced_route_slots;
    std::vector<GuideCleanupRoutePair> new_pairs;

    friend bool operator<(const TerminalLeafCleanupCandidate& lhs,
                          const TerminalLeafCleanupCandidate& rhs) {
        return std::tie(lhs.original_net_id, lhs.net_id, lhs.subnet_id,
                        lhs.terminal_id, lhs.terminal_point_id,
                        lhs.branch_point_id, lhs.replaced_edge_ids,
                        lhs.replaced_route_slots, lhs.new_pairs) <
               std::tie(rhs.original_net_id, rhs.net_id, rhs.subnet_id,
                        rhs.terminal_id, rhs.terminal_point_id,
                        rhs.branch_point_id, rhs.replaced_edge_ids,
                        rhs.replaced_route_slots, rhs.new_pairs);
    }

    friend bool operator==(const TerminalLeafCleanupCandidate& lhs,
                           const TerminalLeafCleanupCandidate& rhs) {
        return !(lhs < rhs) && !(rhs < lhs);
    }
};

enum class TerminalLeafCleanupRejectReason : std::uint8_t {
    InvalidGraph = 0,
    MissingCommittedAccess,
    NotLeaf,
    BranchTooClose,
    OtherTerminal,
    HbtBoundary,
    CrossDie,
    SharedRouteSlot,
    NonReplaceableEdge,
    CycleOrNoBranch,
    NoReplacement,
};

struct TerminalLeafCleanupRejection {
    int terminal_id = -1;
    int original_net_id = -1;
    int net_id = -1;
    int subnet_id = -1;
    TerminalLeafCleanupRejectReason reason =
        TerminalLeafCleanupRejectReason::InvalidGraph;

    friend bool operator<(const TerminalLeafCleanupRejection& lhs,
                          const TerminalLeafCleanupRejection& rhs) {
        return std::tie(lhs.original_net_id, lhs.net_id, lhs.subnet_id,
                        lhs.terminal_id, lhs.reason) <
               std::tie(rhs.original_net_id, rhs.net_id, rhs.subnet_id,
                        rhs.terminal_id, rhs.reason);
    }

    friend bool operator==(const TerminalLeafCleanupRejection& lhs,
                           const TerminalLeafCleanupRejection& rhs) {
        return !(lhs < rhs) && !(rhs < lhs);
    }
};

struct TerminalLeafCleanupResult {
    bool input_valid = true;
    bool stopped = false;
    std::size_t missing_committed_access = 0;
    std::vector<TerminalLeafCleanupCandidate> candidates;
    std::vector<TerminalLeafCleanupRejection> rejections;
};

// Rebuilding the full route graph to remove a handful of additional leaf
// pairs is not worthwhile.  Always allow a second transaction so conflicts
// from the first batch can clear, then stop when its pair reduction is below
// 15% of the first transaction.  On the balanced public cases another full
// graph rebuild below this point costs several seconds for only a few dozen
// pairs.  This rule depends only on committed route state, so machine load
// cannot change the stopping point.
inline bool guideCleanupDiminishingReturns(
    int completed_rounds,
    long long first_round_removed_pairs,
    long long latest_round_removed_pairs) {
    if (completed_rounds < 2 || first_round_removed_pairs <= 0)
        return false;
    return latest_round_removed_pairs * 20 < first_round_removed_pairs * 3;
}

namespace guide_cleanup_detail {

using ScopeKey = std::tuple<int, int, int>;

inline ScopeKey scopeKey(const GuideCleanupGraphEdge& edge) {
    return {edge.original_net_id, edge.net_id, edge.subnet_id};
}

inline ScopeKey scopeKey(const GuideCleanupTerminal& terminal) {
    return {terminal.original_net_id, terminal.net_id, terminal.subnet_id};
}

inline GuideCleanupRoutePair normalizedPair(GuideCleanupRoutePair pair) {
    if (pair.second < pair.first) std::swap(pair.first, pair.second);
    return pair;
}

inline std::vector<GuideCleanupRoutePair> canonicalPairs(
    std::vector<GuideCleanupRoutePair> pairs) {
    for (auto& pair : pairs) pair = normalizedPair(pair);
    std::sort(pairs.begin(), pairs.end());
    pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
    return pairs;
}

inline bool replacementIsSimplePath(
    const std::vector<GuideCleanupRoutePair>& raw_pairs,
    int terminal_point_id,
    int branch_point_id,
    std::vector<GuideCleanupRoutePair>& canonical_pairs) {
    canonical_pairs.clear();
    if (terminal_point_id < 0 || branch_point_id < 0 ||
        terminal_point_id == branch_point_id || raw_pairs.empty()) {
        return false;
    }

    canonical_pairs.reserve(raw_pairs.size());
    for (auto pair : raw_pairs) {
        if (pair.first < 0 || pair.second < 0 || pair.first == pair.second)
            return false;
        canonical_pairs.push_back(normalizedPair(pair));
    }
    std::sort(canonical_pairs.begin(), canonical_pairs.end());
    if (std::adjacent_find(canonical_pairs.begin(), canonical_pairs.end()) !=
        canonical_pairs.end()) {
        return false;
    }

    std::map<int, std::vector<int>> adjacency;
    for (const auto& pair : canonical_pairs) {
        adjacency[pair.first].push_back(pair.second);
        adjacency[pair.second].push_back(pair.first);
    }
    const auto terminal_it = adjacency.find(terminal_point_id);
    const auto branch_it = adjacency.find(branch_point_id);
    if (terminal_it == adjacency.end() || branch_it == adjacency.end() ||
        terminal_it->second.size() != 1 || branch_it->second.size() != 1) {
        return false;
    }
    for (const auto& entry : adjacency) {
        if (entry.first == terminal_point_id || entry.first == branch_point_id)
            continue;
        if (entry.second.size() != 2) return false;
    }
    if (canonical_pairs.size() + 1 != adjacency.size()) return false;

    std::set<int> visited;
    std::vector<int> worklist = {terminal_point_id};
    while (!worklist.empty()) {
        const int point = worklist.back();
        worklist.pop_back();
        if (!visited.insert(point).second) continue;
        for (int neighbor : adjacency[point])
            if (visited.count(neighbor) == 0) worklist.push_back(neighbor);
    }
    return visited.size() == adjacency.size() &&
           visited.count(branch_point_id) != 0;
}

inline TerminalLeafCleanupRejection rejectionFor(
    const GuideCleanupTerminal& terminal,
    TerminalLeafCleanupRejectReason reason) {
    return {terminal.terminal_id, terminal.original_net_id, terminal.net_id,
            terminal.subnet_id, reason};
}

}  // namespace guide_cleanup_detail

inline TerminalLeafCleanupResult buildTerminalLeafCleanupCandidates(
    const GuideCleanupInput& input,
    const TerminalLeafReplacementBuilder& build_replacements,
    GuideCleanupStopPredicate should_stop = {}) {
    using guide_cleanup_detail::ScopeKey;

    TerminalLeafCleanupResult result;
    result.missing_committed_access = input.missing_committed_access;
    if (input.missing_committed_access != 0) {
        result.input_valid = false;
        return result;
    }
    auto stop_requested = [&]() {
        if (!should_stop || !should_stop()) return false;
        result.stopped = true;
        // Never let a deadline-truncated candidate prefix reach selection.
        result.candidates.clear();
        result.rejections.clear();
        return true;
    };
    if (stop_requested()) return result;

    std::map<int, GuideCleanupPoint> points;
    std::set<int> hbt_points;
    std::set<int> edge_ids;
    std::set<std::tuple<int, int, int, int>> terminal_ids;

    for (const auto& point : input.points) {
        if (stop_requested()) return result;
        if (point.point_id < 0 || point.layer < 0 || point.die < 0 ||
            !points.emplace(point.point_id, point).second) {
            result.input_valid = false;
        }
        if (point.hbt_endpoint) hbt_points.insert(point.point_id);
    }

    std::map<ScopeKey, std::map<int, std::vector<std::size_t>>> adjacency;
    std::map<std::pair<int, int>, std::vector<std::size_t>> route_slot_edges;
    for (std::size_t edge_index = 0; edge_index < input.edges.size();
         ++edge_index) {
        if (stop_requested()) return result;
        const auto& edge = input.edges[edge_index];
        if (edge.edge_id < 0 || !edge_ids.insert(edge.edge_id).second) {
            result.input_valid = false;
        }
        if (!edge.active) continue;
        if (edge.original_net_id < 0 || edge.net_id < 0 ||
            edge.subnet_id < 0 || edge.first_point_id < 0 ||
            edge.second_point_id < 0 ||
            edge.first_point_id == edge.second_point_id ||
            points.count(edge.first_point_id) == 0 ||
            points.count(edge.second_point_id) == 0) {
            result.input_valid = false;
            continue;
        }
        adjacency[guide_cleanup_detail::scopeKey(edge)]
                 [edge.first_point_id]
                     .push_back(edge_index);
        adjacency[guide_cleanup_detail::scopeKey(edge)]
                 [edge.second_point_id]
                     .push_back(edge_index);
        route_slot_edges[{edge.net_id, edge.route_slot}].push_back(edge_index);
        if (edge.hbt) {
            hbt_points.insert(edge.first_point_id);
            hbt_points.insert(edge.second_point_id);
        }
    }
    for (auto& scope : adjacency) {
        if (stop_requested()) return result;
        for (auto& point_edges : scope.second) {
            if (stop_requested()) return result;
            std::sort(point_edges.second.begin(), point_edges.second.end(),
                      [&](std::size_t lhs, std::size_t rhs) {
                          return input.edges[lhs].edge_id <
                                 input.edges[rhs].edge_id;
                      });
        }
    }

    std::map<std::pair<int, int>, std::vector<std::tuple<ScopeKey, int>>>
        terminals_at_original_point;
    std::vector<const GuideCleanupTerminal*> ordered_terminals;
    ordered_terminals.reserve(input.terminals.size());
    for (const auto& terminal : input.terminals) {
        if (stop_requested()) return result;
        const auto stable_id = std::make_tuple(
            terminal.original_net_id, terminal.net_id, terminal.subnet_id,
            terminal.terminal_id);
        if (terminal.terminal_id < 0 || terminal.original_net_id < 0 ||
            terminal.net_id < 0 || terminal.subnet_id < 0 ||
            terminal.committed_point_id < 0 ||
            points.count(terminal.committed_point_id) == 0 ||
            !terminal_ids.insert(stable_id).second) {
            result.input_valid = false;
        }
        terminals_at_original_point[
            {terminal.original_net_id, terminal.committed_point_id}]
            .push_back({guide_cleanup_detail::scopeKey(terminal),
                        terminal.terminal_id});
        ordered_terminals.push_back(&terminal);
    }
    if (stop_requested()) return result;
    std::sort(ordered_terminals.begin(), ordered_terminals.end(),
              [](const GuideCleanupTerminal* lhs,
                 const GuideCleanupTerminal* rhs) {
                  return std::tie(lhs->original_net_id, lhs->net_id,
                                  lhs->subnet_id, lhs->terminal_id,
                                  lhs->committed_point_id) <
                         std::tie(rhs->original_net_id, rhs->net_id,
                                  rhs->subnet_id, rhs->terminal_id,
                                  rhs->committed_point_id);
              });

    if (!result.input_valid) {
        for (const auto* terminal : ordered_terminals) {
            result.rejections.push_back(
                guide_cleanup_detail::rejectionFor(
                    *terminal,
                    TerminalLeafCleanupRejectReason::InvalidGraph));
        }
        std::sort(result.rejections.begin(), result.rejections.end());
        return result;
    }

    auto other_terminal_at = [&](const GuideCleanupTerminal& terminal,
                                 int point_id) {
        const auto found = terminals_at_original_point.find(
            {terminal.original_net_id, point_id});
        if (found == terminals_at_original_point.end()) return false;
        const ScopeKey current_scope =
            guide_cleanup_detail::scopeKey(terminal);
        for (const auto& identity : found->second) {
            if (std::get<0>(identity) != current_scope ||
                std::get<1>(identity) != terminal.terminal_id) {
                return true;
            }
        }
        return false;
    };

    for (const GuideCleanupTerminal* terminal_ptr : ordered_terminals) {
        if (stop_requested()) return result;
        const GuideCleanupTerminal& terminal = *terminal_ptr;
        auto reject = [&](TerminalLeafCleanupRejectReason reason) {
            result.rejections.push_back(
                guide_cleanup_detail::rejectionFor(terminal, reason));
        };

        if (!terminal.committed) {
            reject(TerminalLeafCleanupRejectReason::MissingCommittedAccess);
            continue;
        }
        const ScopeKey key = guide_cleanup_detail::scopeKey(terminal);
        const auto scope_it = adjacency.find(key);
        if (scope_it == adjacency.end()) {
            reject(TerminalLeafCleanupRejectReason::NotLeaf);
            continue;
        }
        const auto start_it =
            scope_it->second.find(terminal.committed_point_id);
        const std::size_t start_degree =
            start_it == scope_it->second.end() ? 0 : start_it->second.size();
        if (start_degree != 1) {
            reject(TerminalLeafCleanupRejectReason::NotLeaf);
            continue;
        }
        if (other_terminal_at(terminal, terminal.committed_point_id)) {
            reject(TerminalLeafCleanupRejectReason::OtherTerminal);
            continue;
        }
        if (hbt_points.count(terminal.committed_point_id) != 0) {
            reject(TerminalLeafCleanupRejectReason::HbtBoundary);
            continue;
        }

        const int terminal_die = points.at(terminal.committed_point_id).die;
        int current_point = terminal.committed_point_id;
        std::size_t previous_edge = input.edges.size();
        std::set<int> visited_points = {current_point};
        std::set<int> path_edge_ids;
        std::vector<std::size_t> path_edge_indices;
        int branch_point = -1;
        TerminalLeafCleanupRejectReason walk_reject =
            TerminalLeafCleanupRejectReason::CycleOrNoBranch;
        bool walk_failed = false;

        while (true) {
            if (stop_requested()) return result;
            const auto incident_it = scope_it->second.find(current_point);
            if (incident_it == scope_it->second.end()) {
                walk_failed = true;
                break;
            }
            std::size_t next_edge = input.edges.size();
            for (std::size_t edge_index : incident_it->second) {
                if (edge_index == previous_edge) continue;
                if (next_edge != input.edges.size()) {
                    // Only the first terminal edge and degree-two interior
                    // nodes are traversable.  A branch is handled before the
                    // next loop iteration.
                    walk_failed = true;
                    break;
                }
                next_edge = edge_index;
            }
            if (walk_failed || next_edge == input.edges.size()) {
                walk_failed = true;
                break;
            }

            const auto& edge = input.edges[next_edge];
            if (edge.route_slot < 1) {
                walk_reject =
                    TerminalLeafCleanupRejectReason::NonReplaceableEdge;
                walk_failed = true;
                break;
            }
            if (edge.shared_route_slot) {
                walk_reject =
                    TerminalLeafCleanupRejectReason::SharedRouteSlot;
                walk_failed = true;
                break;
            }
            if (edge.hbt) {
                walk_reject = TerminalLeafCleanupRejectReason::HbtBoundary;
                walk_failed = true;
                break;
            }
            const int next_point = edge.first_point_id == current_point
                ? edge.second_point_id
                : edge.first_point_id;
            if (points.at(current_point).die != terminal_die ||
                points.at(next_point).die != terminal_die) {
                walk_reject = TerminalLeafCleanupRejectReason::CrossDie;
                walk_failed = true;
                break;
            }

            path_edge_indices.push_back(next_edge);
            path_edge_ids.insert(edge.edge_id);
            if (!visited_points.insert(next_point).second) {
                walk_reject =
                    TerminalLeafCleanupRejectReason::CycleOrNoBranch;
                walk_failed = true;
                break;
            }
            if (other_terminal_at(terminal, next_point)) {
                walk_reject = TerminalLeafCleanupRejectReason::OtherTerminal;
                walk_failed = true;
                break;
            }
            if (hbt_points.count(next_point) != 0) {
                walk_reject = TerminalLeafCleanupRejectReason::HbtBoundary;
                walk_failed = true;
                break;
            }

            const auto next_incident_it = scope_it->second.find(next_point);
            const std::size_t next_degree =
                next_incident_it == scope_it->second.end()
                    ? 0
                    : next_incident_it->second.size();
            if (next_degree >= 3) {
                branch_point = next_point;
                break;
            }
            if (next_degree != 2) {
                walk_reject =
                    TerminalLeafCleanupRejectReason::CycleOrNoBranch;
                walk_failed = true;
                break;
            }
            previous_edge = next_edge;
            current_point = next_point;
        }

        if (walk_failed || branch_point < 0) {
            reject(walk_reject);
            continue;
        }
        if (path_edge_indices.size() < input.minimum_replaced_edges) {
            reject(TerminalLeafCleanupRejectReason::BranchTooClose);
            continue;
        }

        TerminalLeafCleanupScope scope;
        scope.terminal_id = terminal.terminal_id;
        scope.original_net_id = terminal.original_net_id;
        scope.net_id = terminal.net_id;
        scope.subnet_id = terminal.subnet_id;
        scope.terminal_point_id = terminal.committed_point_id;
        scope.branch_point_id = branch_point;
        bool shared_slot = false;
        for (std::size_t edge_index : path_edge_indices) {
            if (stop_requested()) return result;
            const auto& edge = input.edges[edge_index];
            scope.replaced_edge_ids.push_back(edge.edge_id);
            scope.replaced_route_slots.push_back(edge.route_slot);
            scope.old_pairs.push_back(
                {edge.first_point_id, edge.second_point_id});
        }
        std::sort(scope.replaced_edge_ids.begin(),
                  scope.replaced_edge_ids.end());
        std::sort(scope.replaced_route_slots.begin(),
                  scope.replaced_route_slots.end());
        scope.replaced_route_slots.erase(
            std::unique(scope.replaced_route_slots.begin(),
                        scope.replaced_route_slots.end()),
            scope.replaced_route_slots.end());
        scope.old_pairs =
            guide_cleanup_detail::canonicalPairs(std::move(scope.old_pairs));

        for (int route_slot : scope.replaced_route_slots) {
            if (stop_requested()) return result;
            const auto slot_it =
                route_slot_edges.find({scope.net_id, route_slot});
            if (slot_it == route_slot_edges.end()) {
                shared_slot = true;
                break;
            }
            for (std::size_t edge_index : slot_it->second) {
                if (path_edge_ids.count(input.edges[edge_index].edge_id) == 0) {
                    shared_slot = true;
                    break;
                }
            }
            if (shared_slot) break;
        }
        if (shared_slot) {
            reject(TerminalLeafCleanupRejectReason::SharedRouteSlot);
            continue;
        }

        GuideCleanupReplacementOptions replacement_options;
        if (stop_requested()) return result;
        if (build_replacements) replacement_options = build_replacements(scope);
        if (stop_requested()) return result;
        std::size_t accepted_before = result.candidates.size();
        for (const auto& option : replacement_options) {
            if (stop_requested()) return result;
            std::vector<GuideCleanupRoutePair> new_pairs;
            if (!guide_cleanup_detail::replacementIsSimplePath(
                    option, scope.terminal_point_id, scope.branch_point_id,
                    new_pairs)) {
                continue;
            }
            if (new_pairs == scope.old_pairs) continue;
            TerminalLeafCleanupCandidate candidate;
            candidate.terminal_id = scope.terminal_id;
            candidate.original_net_id = scope.original_net_id;
            candidate.net_id = scope.net_id;
            candidate.subnet_id = scope.subnet_id;
            candidate.terminal_point_id = scope.terminal_point_id;
            candidate.branch_point_id = scope.branch_point_id;
            candidate.replaced_edge_ids = scope.replaced_edge_ids;
            candidate.replaced_route_slots = scope.replaced_route_slots;
            candidate.new_pairs = std::move(new_pairs);
            result.candidates.push_back(std::move(candidate));
        }
        if (result.candidates.size() == accepted_before)
            reject(TerminalLeafCleanupRejectReason::NoReplacement);
    }

    if (stop_requested()) return result;
    std::sort(result.candidates.begin(), result.candidates.end());
    result.candidates.erase(
        std::unique(result.candidates.begin(), result.candidates.end()),
        result.candidates.end());
    if (stop_requested()) return result;
    std::sort(result.rejections.begin(), result.rejections.end());
    if (stop_requested()) return result;
    return result;
}

}  // namespace f3dgr
#endif  // F3DGR_MAZE_RRR_PART_11
