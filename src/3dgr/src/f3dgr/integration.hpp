#pragma once

#include "guide_refinement_types.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <thread>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Available interface sites change only at serial HBT relocation boundaries.
// Candidate geometry caches include this revision, independently of demand.
namespace f3dgr { inline std::uint64_t hbt_site_topology_revision = 0; }

// Both policies use the physical Pin3D grid, RC projection and final STA.
namespace f3dgr {
inline bool pin3dMode() {
    static const bool enabled = [] {
        const char* s = std::getenv("MYGR_PIN3D_NO_SHARING");
        return s && (std::strcmp(s,"0") == 0 || std::strcmp(s,"1") == 0);
    }();
    return enabled;
}
inline bool pin3dNoSharing() {
    static const bool enabled = [] {
        const char* s = std::getenv("MYGR_PIN3D_NO_SHARING");
        return s && std::strcmp(s, "1") == 0;
    }();
    return enabled;
}
}

// Runtime timing/diagnostic helpers are kept with the host backend.  The
// state remains owned by model.hpp; these declarations only make that state
// observable without moving its initialization or changing route decisions.
extern std::chrono::steady_clock::time_point program_start;
extern int MYGR_CPU_THREAD_LIMIT;
extern double ROUTE_DEADLINE_SEC;
extern bool PRINT_HOST_MEMORY_USAGE;

inline double elapsed_time() {
    std::chrono::duration<double> time_now =
        std::chrono::steady_clock::now() - program_start;
    return time_now.count();
}

inline int mygr_cpu_worker_count(int requested) {
    const int process_limit = std::max(1, std::min(32, MYGR_CPU_THREAD_LIMIT));
    if (requested <= 0) {
        const unsigned int detected = std::thread::hardware_concurrency();
        requested = detected == 0 ? process_limit : static_cast<int>(detected);
    }
    return std::max(1, std::min(process_limit, requested));
}

inline bool route_deadline_enabled() {
    return ROUTE_DEADLINE_SEC > 0.0;
}

inline double route_time_remaining_sec(double reserve_sec) {
    if (!route_deadline_enabled()) return 1.0e30;
    return ROUTE_DEADLINE_SEC - elapsed_time() -
           std::max(0.0, reserve_sec);
}

inline bool route_deadline_reached(double reserve_sec) {
    return route_deadline_enabled() &&
           route_time_remaining_sec(reserve_sec) <= 0.0;
}

inline void print_host_memory_usage() {
    if (PRINT_HOST_MEMORY_USAGE)
        std::printf("        host-only backend: route arrays use normal process memory\n");
}

#define CHECK_HOST_RUNTIME(call)                                \
    do                                                  \
    {                                                   \
        const HostRuntimeStatus error_code = call;            \
        if (error_code != HOST_RUNTIME_SUCCESS)                  \
        {                                               \
            printf("Host runtime error:\n");            \
            printf("    File:       %s\n", __FILE__);   \
            printf("    Line:       %d\n", __LINE__);   \
            printf("    Error code: %d\n", error_code); \
            printf("    Error text: %s\n",              \
                   hostRuntimeStatusText(error_code));     \
            exit(1);                                    \
        }                                               \
    } while (0)


// Host-only runtime primitives are shared by the embedded API and route
// modules; they own no routing state and intentionally remain sequential.
using HostRuntimeStatus = int;
constexpr HostRuntimeStatus HOST_RUNTIME_SUCCESS = 0;
constexpr int HOST_COPY_HOST_TO_RUNTIME = 0;
constexpr int HOST_COPY_RUNTIME_TO_HOST = 1;
constexpr int HOST_COPY_RUNTIME_TO_RUNTIME = 2;

template <typename T>
inline HostRuntimeStatus hostMalloc(T **ptr, std::size_t bytes) {
    if (ptr == nullptr) return 1;
    *ptr = bytes == 0 ? nullptr : static_cast<T *>(std::malloc(bytes));
    return (bytes == 0 || *ptr != nullptr) ? HOST_RUNTIME_SUCCESS : 2;
}

template <typename T>
inline HostRuntimeStatus hostMallocManaged(T **ptr, std::size_t bytes) {
    return hostMalloc(ptr, bytes);
}

inline HostRuntimeStatus hostFree(void *ptr) {
    std::free(ptr);
    return HOST_RUNTIME_SUCCESS;
}

inline HostRuntimeStatus hostCopy(void *dst,
                                  const void *src,
                                  std::size_t bytes,
                                  int) {
    if (bytes == 0) return HOST_RUNTIME_SUCCESS;
    if (dst == nullptr || src == nullptr) return 1;
    std::memmove(dst, src, bytes);
    return HOST_RUNTIME_SUCCESS;
}

inline HostRuntimeStatus hostMemset(void *dst, int value, std::size_t bytes) {
    if (bytes == 0) return HOST_RUNTIME_SUCCESS;
    if (dst == nullptr) return 1;
    std::memset(dst, value, bytes);
    return HOST_RUNTIME_SUCCESS;
}

inline HostRuntimeStatus hostSynchronize() { return HOST_RUNTIME_SUCCESS; }
inline HostRuntimeStatus hostGetLastError() { return HOST_RUNTIME_SUCCESS; }
inline HostRuntimeStatus hostPeekAtLastError() { return HOST_RUNTIME_SUCCESS; }

inline const char *hostRuntimeStatusText(HostRuntimeStatus error) {
    return error == HOST_RUNTIME_SUCCESS ? "success"
                                         : "host allocation/runtime error";
}

inline float hostFastExpf(float value) { return std::exp(value); }

template <typename T>
inline std::enable_if_t<std::is_integral_v<T>, T>
hostAtomicAdd(T *address, T value) {
    return __atomic_fetch_add(address, value, __ATOMIC_RELAXED);
}

inline float hostAtomicAdd(float *address, float value) {
    auto *bits = reinterpret_cast<std::uint32_t *>(address);
    std::uint32_t old_bits = __atomic_load_n(bits, __ATOMIC_RELAXED);
    while (true) {
        float old_value = 0.0f;
        std::memcpy(&old_value, &old_bits, sizeof(old_value));
        float new_value = old_value + value;
        std::uint32_t new_bits = 0;
        std::memcpy(&new_bits, &new_value, sizeof(new_bits));
        if (__atomic_compare_exchange_n(bits, &old_bits, new_bits, false,
                                        __ATOMIC_RELAXED,
                                        __ATOMIC_RELAXED))
            return old_value;
    }
}

inline double hostAtomicAdd(double *address, double value) {
    auto *bits = reinterpret_cast<std::uint64_t *>(address);
    std::uint64_t old_bits = __atomic_load_n(bits, __ATOMIC_RELAXED);
    while (true) {
        double old_value = 0.0;
        std::memcpy(&old_value, &old_bits, sizeof(old_value));
        double new_value = old_value + value;
        std::uint64_t new_bits = 0;
        std::memcpy(&new_bits, &new_value, sizeof(new_bits));
        if (__atomic_compare_exchange_n(bits, &old_bits, new_bits, false,
                                        __ATOMIC_RELAXED,
                                        __ATOMIC_RELAXED))
            return old_value;
    }
}

template <typename T>
inline std::enable_if_t<std::is_integral_v<T>, T>
hostAtomicSub(T *address, T value) {
    return __atomic_fetch_sub(address, value, __ATOMIC_RELAXED);
}

inline thread_local std::size_t host_runtime_current_work_item = 0;

inline int hostCurrentWorkItemIndex() {
    return static_cast<int>(host_runtime_current_work_item);
}

template <typename Function, typename... Args>
inline void hostLaunch1D(std::size_t work_items,
                         Function function,
                         Args... args) {
    for (std::size_t id = 0; id < work_items; ++id) {
        host_runtime_current_work_item = id;
        function(args...);
    }
}

// ---- flattened source boundary: app/three_d_config.hpp ----
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifndef F3DGR_THREED_CONFIG_DEFINED
#define F3DGR_THREED_CONFIG_DEFINED
namespace threed {

constexpr int kHbtCapacityPerSite = 1;

struct Point {
    double x = 0.0;
    double y = 0.0;
};

struct GridPoint {
    int tier = -1;
    int layer = -1;
    int x = 0;
    int y = 0;
};

struct BondingSiteId {
    int resource_id = -1;
    int bx = 0;
    int by = 0;
    double distance = 0.0;
};

struct TierTech {
    int tier_id = 0;
    std::string name;
    double origin_x = 0.0;
    double origin_y = 0.0;
    double pitch_x = 1.0;
    double pitch_y = 1.0;
    double scale_x = 1.0;
    double scale_y = 1.0;
    bool mirrored_x = false;
    bool mirrored_y = false;
    int rotation = 0;
    std::vector<int> layer_ids;
    std::vector<std::string> layer_names;
};

struct LayerTech {
    int tier_id = 0;
    int layer_id = -1;
    std::string layer_name;
    double pitch_x = 0.0;
    double pitch_y = 0.0;
    int preferred_direction = -1;
    double capacity_x = 0.0;
    double capacity_y = 0.0;
    double r_per_um = 0.0;
    double c_per_um = 0.0;
};

struct BondingResource {
    std::string type = "HBT";
    int lower_tier = 0;
    int upper_tier = 1;
    double origin_x = 0.0;
    double origin_y = 0.0;
    double pitch_x = 1.0;
    double pitch_y = 1.0;
    int num_x = 0;
    int num_y = 0;
    int capacity_per_site = kHbtCapacityPerSite;
    double keepout_radius = 0.0;
    double capture_radius = 0.0;
    double resistance = 0.0;
    double capacitance = 0.0;
    double delay = 0.0;
    int lower_access_layer = -1;
    int upper_access_layer = -1;
    std::string lower_access_layer_name;
    std::string upper_access_layer_name;
    /// Physical lattice sites already occupied by HBT instances in the input
    /// design.  They remain legal technology locations but have no capacity for
    /// Metal Sharing insertion.
    std::vector<std::pair<int, int>> blocked_sites;

    bool isBlockedSite(int bx, int by) const {
        return std::find(blocked_sites.begin(), blocked_sites.end(),
                         std::make_pair(bx, by)) != blocked_sites.end();
    }

    bool matchesTierPair(int a, int b) const {
        return (lower_tier == a && upper_tier == b) ||
               (lower_tier == b && upper_tier == a);
    }
};

struct ThreeDConfig {
    int num_tiers = 0;
    std::vector<int> layer_to_tier;
    std::vector<bool> is_hbt_entry_layer;
    std::vector<std::vector<bool>> allowed_tier_transition;
    std::vector<std::vector<float>> transition_penalty;
    /// Per cap metal index: caller passes `num_layers` (currently `db::L` from main).
    /// Internal route code index `l` in [0, db::L-1); only that prefix is copied to resource tables — document any intentional offset.
    /// 0 = lower die, 1 = upper die; adjacent layer with different die_id consumes one HBT when changing z.
    std::vector<int> layer_to_die;
    /// Optional heterogeneous grid dimensions.
    /// `die_grid_x/y[d]` gives the routing grid for die d; `layer_grid_x/y[l]`
    /// is the resolved per-cap-layer dimension after applying per-layer overrides
    /// or layer_to_die -> die_grid_dimensions. Empty means homogeneous cap X/Y.
    std::vector<int> die_grid_x;
    std::vector<int> die_grid_y;
    std::vector<int> layer_grid_x;
    std::vector<int> layer_grid_y;
    bool has_grid_config = false;
    /// Global HBT lattice capacity, including sites occupied by input HBTs.
    /// A value of 0 keeps the legacy unlimited-capacity behavior.
    int hbt_total = 0;
    /// Extra move cost on each die-crossing adjacent transition (same units as transition penalties).
    float hbt_via_penalty = 0.0f;
    bool enabled = false;
    /// Optional physical hybrid-bonded technology model. These fields are ignored
    /// by simple aligned-grid configs unless `tiers`, `layer_techs`, or
    /// `bonding_resources` are present in design.3d.json.
    std::vector<TierTech> tiers;
    std::vector<LayerTech> layer_techs;
    std::vector<BondingResource> bonding_resources;
    bool has_physical_model = false;
    bool has_bonding_resources = false;

    const TierTech* findTier(int tier_id) const {
        for (const auto& tier : tiers)
            if (tier.tier_id == tier_id) return &tier;
        return nullptr;
    }

    const LayerTech* findLayerTech(int layer_id) const {
        for (const auto& layer : layer_techs)
            if (layer.layer_id == layer_id) return &layer;
        return nullptr;
    }

    std::pair<double, double> gridPitchFor(int tier_id, int layer_id) const {
        double px = 1.0, py = 1.0;
        if (const TierTech* tier = findTier(tier_id)) {
            px = tier->pitch_x;
            py = tier->pitch_y;
        }
        if (const LayerTech* layer = findLayerTech(layer_id)) {
            if (layer->pitch_x > 0.0) px = layer->pitch_x;
            if (layer->pitch_y > 0.0) py = layer->pitch_y;
        }
        return {px, py};
    }

    static int normalizeRotation(int rotation) {
        int r = rotation % 360;
        if (r < 0) r += 360;
        return r;
    }

    Point physicalFromGrid(int tier_id, int layer_id, int gx, int gy) const {
        const TierTech* tier = findTier(tier_id);
        TierTech default_tier;
        default_tier.tier_id = tier_id;
        if (tier == nullptr) tier = &default_tier;
        auto pitch = gridPitchFor(tier_id, layer_id);
        double x = (double)gx * pitch.first;
        double y = (double)gy * pitch.second;
        if (tier->mirrored_x) x = -x;
        if (tier->mirrored_y) y = -y;
        x *= tier->scale_x;
        y *= tier->scale_y;
        double rx = x, ry = y;
        switch (normalizeRotation(tier->rotation)) {
            case 90:  rx = -y; ry =  x; break;
            case 180: rx = -x; ry = -y; break;
            case 270: rx =  y; ry = -x; break;
            default: break;
        }
        return {tier->origin_x + rx, tier->origin_y + ry};
    }

    GridPoint nearestGridFromPhysical(int tier_id, int layer_id, Point p) const {
        const TierTech* tier = findTier(tier_id);
        TierTech default_tier;
        default_tier.tier_id = tier_id;
        if (tier == nullptr) tier = &default_tier;

        double x = p.x - tier->origin_x;
        double y = p.y - tier->origin_y;
        double ux = x, uy = y;
        switch (normalizeRotation(tier->rotation)) {
            case 90:  ux =  y; uy = -x; break;
            case 180: ux = -x; uy = -y; break;
            case 270: ux = -y; uy =  x; break;
            default: break;
        }
        if (std::abs(tier->scale_x) > 1.0e-12) ux /= tier->scale_x;
        if (std::abs(tier->scale_y) > 1.0e-12) uy /= tier->scale_y;
        if (tier->mirrored_x) ux = -ux;
        if (tier->mirrored_y) uy = -uy;

        auto pitch = gridPitchFor(tier_id, layer_id);
        int gx = (int)std::llround(ux / pitch.first);
        int gy = (int)std::llround(uy / pitch.second);
        if (layer_id >= 0 && layer_id < (int)layer_grid_x.size() &&
            layer_grid_x[layer_id] > 0 && layer_grid_y[layer_id] > 0) {
            gx = std::max(0, std::min(layer_grid_x[layer_id] - 1, gx));
            gy = std::max(0, std::min(layer_grid_y[layer_id] - 1, gy));
        }
        return {tier_id, layer_id, gx, gy};
    }

    Point bondingSitePhysicalLocation(int resource_id, int bx, int by) const {
        if (resource_id < 0 || resource_id >= (int)bonding_resources.size())
            throw std::runtime_error("bonding resource id out of range");
        const auto& br = bonding_resources[resource_id];
        return {br.origin_x + (double)bx * br.pitch_x,
                br.origin_y + (double)by * br.pitch_y};
    }

    std::vector<BondingSiteId> candidateBondingSitesNear(
        Point p,
        double radius,
        int lower_tier = -1,
        int upper_tier = -1) const {
        std::vector<BondingSiteId> out;
        for (int rid = 0; rid < (int)bonding_resources.size(); ++rid) {
            const auto& br = bonding_resources[rid];
            if (lower_tier >= 0 && upper_tier >= 0 &&
                !br.matchesTierPair(lower_tier, upper_tier))
                continue;
            double r = radius >= 0.0 ? radius : br.capture_radius;
            if (r < 0.0) r = 0.0;
            if (br.pitch_x <= 0.0 || br.pitch_y <= 0.0 ||
                br.num_x <= 0 || br.num_y <= 0)
                continue;
            int bx0 = std::max(0, (int)std::floor((p.x - r - br.origin_x) / br.pitch_x));
            int bx1 = std::min(br.num_x - 1, (int)std::ceil((p.x + r - br.origin_x) / br.pitch_x));
            int by0 = std::max(0, (int)std::floor((p.y - r - br.origin_y) / br.pitch_y));
            int by1 = std::min(br.num_y - 1, (int)std::ceil((p.y + r - br.origin_y) / br.pitch_y));
            for (int bx = bx0; bx <= bx1; ++bx) {
                for (int by = by0; by <= by1; ++by) {
                    Point site = bondingSitePhysicalLocation(rid, bx, by);
                    double dist = std::hypot(site.x - p.x, site.y - p.y);
                    if (dist <= r + 1.0e-9)
                        out.push_back({rid, bx, by, dist});
                }
            }
        }
        std::sort(out.begin(), out.end(), [] (const BondingSiteId& a, const BondingSiteId& b) {
            if (std::abs(a.distance - b.distance) > 1.0e-12) return a.distance < b.distance;
            if (a.resource_id != b.resource_id) return a.resource_id < b.resource_id;
            if (a.bx != b.bx) return a.bx < b.bx;
            return a.by < b.by;
        });
        return out;
    }

    bool isCrossTier(int l1, int l2) const {
        if (!enabled) return false;
        if (l1 < 0 || l2 < 0 || l1 >= (int)layer_to_tier.size() || l2 >= (int)layer_to_tier.size()) return false;
        return layer_to_tier[l1] != layer_to_tier[l2];
    }

    bool isHBTPermittedAtLayer(int l) const {
        if (!enabled) return true;
        if (l < 0 || l >= (int)is_hbt_entry_layer.size()) return false;
        return !is_hbt_entry_layer[l];
    }

    bool isAllowedTierTransition(int l1, int l2) const {
        if (!enabled) return true;
        if (l1 < 0 || l2 < 0 || l1 >= (int)layer_to_tier.size() || l2 >= (int)layer_to_tier.size()) return false;
        int t1 = layer_to_tier[l1], t2 = layer_to_tier[l2];
        if (t1 < 0 || t2 < 0 || t1 >= num_tiers || t2 >= num_tiers) return false;
        return allowed_tier_transition[t1][t2];
    }

    bool isLegalLayerTransition(int l1, int l2) const {
        if (!enabled) return true;
        if (l1 == l2) return true;
        if (!isAllowedTierTransition(l1, l2)) return false;
        // Conservative first version: block entering HBT entry layers.
        if (!isHBTPermittedAtLayer(l2)) return false;
        return true;
    }

    float getTransitionPenalty(int l1, int l2) const {
        if (!enabled || l1 == l2) return 0.0f;
        if (l1 < 0 || l2 < 0 || l1 >= (int)layer_to_tier.size() || l2 >= (int)layer_to_tier.size()) return 0.0f;
        int t1 = layer_to_tier[l1], t2 = layer_to_tier[l2];
        if (t1 < 0 || t2 < 0 || t1 >= num_tiers || t2 >= num_tiers) return 0.0f;
        return transition_penalty[t1][t2];
    }

    bool isDieCrossingAdjacent(int l1, int l2) const {
        if (!enabled || l1 == l2) return false;
        if (l1 < 0 || l2 < 0 || l1 >= (int)layer_to_die.size() || l2 >= (int)layer_to_die.size()) return false;
        return layer_to_die[l1] != layer_to_die[l2];
    }
};

inline ThreeDConfig g_three_d_config;

struct JsonValue {
    enum class Type { Null, Number, Bool, String, Array, Object };
    Type type = Type::Null;
    double number = 0.0;
    bool boolean = false;
    std::string str;
    std::vector<JsonValue> arr;
    std::vector<std::pair<std::string, JsonValue>> obj;
};

class JsonParser {
public:
    explicit JsonParser(std::string text): text_(std::move(text)), pos_(0) {}

    JsonValue parse() {
        skipSpace();
        JsonValue v = parseValue();
        skipSpace();
        if (pos_ != text_.size()) throw std::runtime_error("Trailing characters after JSON document");
        return v;
    }

private:
    std::string text_;
    size_t pos_;

    void skipSpace() {
        while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) pos_++;
    }

    char peek() const {
        return (pos_ < text_.size()) ? text_[pos_] : '\0';
    }

    char get() {
        if (pos_ >= text_.size()) throw std::runtime_error("Unexpected end of JSON input");
        return text_[pos_++];
    }

    void expect(char c) {
        char g = get();
        if (g != c) {
            std::ostringstream oss;
            oss << "Expected '" << c << "' but got '" << g << "'";
            throw std::runtime_error(oss.str());
        }
    }

    JsonValue parseValue() {
        skipSpace();
        char c = peek();
        if (c == '{') return parseObject();
        if (c == '[') return parseArray();
        if (c == '"') return parseString();
        if (c == 't' || c == 'f') return parseBool();
        if (c == 'n') return parseNull();
        if (c == '-' || std::isdigit(static_cast<unsigned char>(c))) return parseNumber();
        throw std::runtime_error("Invalid JSON value");
    }

    JsonValue parseObject() {
        JsonValue out;
        out.type = JsonValue::Type::Object;
        expect('{');
        skipSpace();
        if (peek() == '}') {
            get();
            return out;
        }
        while (true) {
            skipSpace();
            JsonValue key = parseString();
            skipSpace();
            expect(':');
            skipSpace();
            JsonValue val = parseValue();
            out.obj.emplace_back(key.str, std::move(val));
            skipSpace();
            if (peek() == ',') {
                get();
                continue;
            }
            if (peek() == '}') {
                get();
                break;
            }
            throw std::runtime_error("Expected ',' or '}' in object");
        }
        return out;
    }

    JsonValue parseArray() {
        JsonValue out;
        out.type = JsonValue::Type::Array;
        expect('[');
        skipSpace();
        if (peek() == ']') {
            get();
            return out;
        }
        while (true) {
            skipSpace();
            out.arr.emplace_back(parseValue());
            skipSpace();
            if (peek() == ',') {
                get();
                continue;
            }
            if (peek() == ']') {
                get();
                break;
            }
            throw std::runtime_error("Expected ',' or ']' in array");
        }
        return out;
    }

    JsonValue parseString() {
        JsonValue out;
        out.type = JsonValue::Type::String;
        expect('"');
        std::ostringstream ss;
        while (true) {
            char c = get();
            if (c == '"') break;
            if (c == '\\') {
                char esc = get();
                if (esc == '"' || esc == '\\' || esc == '/') ss << esc;
                else if (esc == 'b') ss << '\b';
                else if (esc == 'f') ss << '\f';
                else if (esc == 'n') ss << '\n';
                else if (esc == 'r') ss << '\r';
                else if (esc == 't') ss << '\t';
                else throw std::runtime_error("Unsupported JSON escape sequence");
            } else {
                ss << c;
            }
        }
        out.str = ss.str();
        return out;
    }

    JsonValue parseBool() {
        JsonValue out;
        out.type = JsonValue::Type::Bool;
        if (text_.compare(pos_, 4, "true") == 0) {
            out.boolean = true;
            pos_ += 4;
            return out;
        }
        if (text_.compare(pos_, 5, "false") == 0) {
            out.boolean = false;
            pos_ += 5;
            return out;
        }
        throw std::runtime_error("Invalid JSON boolean");
    }

    JsonValue parseNull() {
        if (text_.compare(pos_, 4, "null") != 0) throw std::runtime_error("Invalid JSON null");
        pos_ += 4;
        JsonValue out;
        out.type = JsonValue::Type::Null;
        return out;
    }

    JsonValue parseNumber() {
        JsonValue out;
        out.type = JsonValue::Type::Number;
        size_t begin = pos_;
        if (peek() == '-') pos_++;
        if (!std::isdigit(static_cast<unsigned char>(peek()))) throw std::runtime_error("Invalid JSON number");
        while (std::isdigit(static_cast<unsigned char>(peek()))) pos_++;
        if (peek() == '.') {
            pos_++;
            if (!std::isdigit(static_cast<unsigned char>(peek()))) throw std::runtime_error("Invalid JSON number fraction");
            while (std::isdigit(static_cast<unsigned char>(peek()))) pos_++;
        }
        if (peek() == 'e' || peek() == 'E') {
            pos_++;
            if (peek() == '+' || peek() == '-') pos_++;
            if (!std::isdigit(static_cast<unsigned char>(peek()))) throw std::runtime_error("Invalid JSON exponent");
            while (std::isdigit(static_cast<unsigned char>(peek()))) pos_++;
        }
        out.number = std::stod(text_.substr(begin, pos_ - begin));
        return out;
    }
};

inline const JsonValue& requireKey(const JsonValue& obj, const std::string& key) {
    for (const auto& kv : obj.obj) {
        if (kv.first == key) return kv.second;
    }
    throw std::runtime_error("Missing required key: " + key);
}

inline const JsonValue* findKey(const JsonValue& obj, const std::string& key) {
    for (const auto& kv : obj.obj) {
        if (kv.first == key) return &kv.second;
    }
    return nullptr;
}

inline int asInt(const JsonValue& v, const std::string& where) {
    if (v.type != JsonValue::Type::Number) throw std::runtime_error(where + " must be number");
    return static_cast<int>(v.number);
}

inline float asFloat(const JsonValue& v, const std::string& where) {
    if (v.type != JsonValue::Type::Number) throw std::runtime_error(where + " must be number");
    return static_cast<float>(v.number);
}

inline double asDouble(const JsonValue& v, const std::string& where) {
    if (v.type != JsonValue::Type::Number) throw std::runtime_error(where + " must be number");
    return v.number;
}

inline bool asBool(const JsonValue& v, const std::string& where) {
    if (v.type != JsonValue::Type::Bool) throw std::runtime_error(where + " must be bool");
    return v.boolean;
}

inline std::string asString(const JsonValue& v, const std::string& where) {
    if (v.type != JsonValue::Type::String) throw std::runtime_error(where + " must be string");
    return v.str;
}

inline int optionalInt(const JsonValue& obj, const std::string& key, int fallback) {
    const JsonValue* v = findKey(obj, key);
    return v == nullptr ? fallback : asInt(*v, key);
}

inline double optionalDouble(const JsonValue& obj, const std::string& key, double fallback) {
    const JsonValue* v = findKey(obj, key);
    return v == nullptr ? fallback : asDouble(*v, key);
}

inline bool optionalBool(const JsonValue& obj, const std::string& key, bool fallback) {
    const JsonValue* v = findKey(obj, key);
    return v == nullptr ? fallback : asBool(*v, key);
}

inline std::string optionalString(const JsonValue& obj, const std::string& key, const std::string& fallback) {
    const JsonValue* v = findKey(obj, key);
    return v == nullptr ? fallback : asString(*v, key);
}

inline int asOptionalLayerId(const JsonValue& v, std::string* name_out, const std::string& where) {
    if (v.type == JsonValue::Type::Number) return asInt(v, where);
    if (v.type == JsonValue::Type::String) {
        if (name_out != nullptr) *name_out = v.str;
        return -1;
    }
    throw std::runtime_error(where + " must be number or string");
}

inline std::pair<int, int> asGridPair(const JsonValue& v, const std::string& where) {
    if (v.type == JsonValue::Type::Array) {
        if (v.arr.size() != 2) throw std::runtime_error(where + " must be [x, y]");
        int gx = asInt(v.arr[0], where + "[0]");
        int gy = asInt(v.arr[1], where + "[1]");
        if (gx <= 0 || gy <= 0) throw std::runtime_error(where + " grid dimensions must be > 0");
        return {gx, gy};
    }
    if (v.type == JsonValue::Type::Object) {
        const JsonValue* x_ptr = findKey(v, "x");
        if (x_ptr == nullptr) x_ptr = findKey(v, "X");
        const JsonValue* y_ptr = findKey(v, "y");
        if (y_ptr == nullptr) y_ptr = findKey(v, "Y");
        if (x_ptr == nullptr || y_ptr == nullptr) throw std::runtime_error(where + " must contain x/y");
        int gx = asInt(*x_ptr, where + ".x");
        int gy = asInt(*y_ptr, where + ".y");
        if (gx <= 0 || gy <= 0) throw std::runtime_error(where + " grid dimensions must be > 0");
        return {gx, gy};
    }
    throw std::runtime_error(where + " must be [x, y] or {x,y}");
}

inline void parseTierTechs(const JsonValue& root, ThreeDConfig& cfg) {
    const JsonValue* tiers_ptr = findKey(root, "tiers");
    if (tiers_ptr == nullptr) return;
    if (tiers_ptr->type != JsonValue::Type::Array) throw std::runtime_error("tiers must be an array");
    cfg.has_physical_model = true;
    cfg.tiers.clear();
    for (int i = 0; i < (int)tiers_ptr->arr.size(); ++i) {
        const JsonValue& item = tiers_ptr->arr[i];
        if (item.type != JsonValue::Type::Object) throw std::runtime_error("tiers[] must be objects");
        TierTech tier;
        tier.tier_id = optionalInt(item, "id", optionalInt(item, "tier_id", i));
        tier.name = optionalString(item, "name", "tier" + std::to_string(tier.tier_id));
        tier.origin_x = optionalDouble(item, "origin_x", 0.0);
        tier.origin_y = optionalDouble(item, "origin_y", 0.0);
        tier.pitch_x = optionalDouble(item, "pitch_x", 1.0);
        tier.pitch_y = optionalDouble(item, "pitch_y", 1.0);
        tier.scale_x = optionalDouble(item, "scale_x", 1.0);
        tier.scale_y = optionalDouble(item, "scale_y", 1.0);
        tier.mirrored_x = optionalBool(item, "mirrored_x", optionalBool(item, "mirror_x", false));
        tier.mirrored_y = optionalBool(item, "mirrored_y", optionalBool(item, "mirror_y", false));
        tier.rotation = optionalInt(item, "rotation", 0);

        const JsonValue* layers_ptr = findKey(item, "layer_ids");
        if (layers_ptr == nullptr) layers_ptr = findKey(item, "layers");
        if (layers_ptr != nullptr) {
            if (layers_ptr->type != JsonValue::Type::Array) throw std::runtime_error("tiers[].layers must be an array");
            for (const auto& layer_ref : layers_ptr->arr) {
                std::string layer_name;
                int layer_id = asOptionalLayerId(layer_ref, &layer_name, "tiers[].layers[]");
                if (layer_id >= 0) tier.layer_ids.push_back(layer_id);
                else tier.layer_names.push_back(layer_name);
            }
        }
        cfg.tiers.push_back(std::move(tier));
    }
}

inline void parseLayerTechs(const JsonValue& root, ThreeDConfig& cfg) {
    const JsonValue* layers_ptr = findKey(root, "layer_techs");
    if (layers_ptr == nullptr) layers_ptr = findKey(root, "layers");
    if (layers_ptr == nullptr) return;
    if (layers_ptr->type != JsonValue::Type::Array) throw std::runtime_error("layer_techs / layers must be an array");
    cfg.has_physical_model = true;
    cfg.layer_techs.clear();
    for (const auto& item : layers_ptr->arr) {
        if (item.type != JsonValue::Type::Object) continue; // top-level "layers" may be absent or tier-local strings in other schemas.
        LayerTech layer;
        layer.tier_id = optionalInt(item, "tier_id", optionalInt(item, "tier", 0));
        std::string layer_name;
        const JsonValue* layer_ref = findKey(item, "layer_id");
        if (layer_ref == nullptr) layer_ref = findKey(item, "layer");
        if (layer_ref != nullptr) {
            layer.layer_id = asOptionalLayerId(*layer_ref, &layer_name, "layer_techs[].layer_id");
            layer.layer_name = layer_name;
        }
        layer.pitch_x = optionalDouble(item, "pitch_x", 0.0);
        layer.pitch_y = optionalDouble(item, "pitch_y", 0.0);
        layer.preferred_direction = optionalInt(item, "preferred_direction", optionalInt(item, "direction", -1));
        layer.capacity_x = optionalDouble(item, "capacity_x", 0.0);
        layer.capacity_y = optionalDouble(item, "capacity_y", 0.0);
        layer.r_per_um = optionalDouble(item, "r_per_um", optionalDouble(item, "resistance_per_um", 0.0));
        layer.c_per_um = optionalDouble(item, "c_per_um", optionalDouble(item, "capacitance_per_um", 0.0));
        cfg.layer_techs.push_back(std::move(layer));
    }
}

inline void parseBondingResources(const JsonValue& root, ThreeDConfig& cfg) {
    const JsonValue* resources_ptr = findKey(root, "bonding_resources");
    if (resources_ptr == nullptr) resources_ptr = findKey(root, "hbt_resources");
    if (resources_ptr == nullptr) return;
    if (resources_ptr->type != JsonValue::Type::Array) throw std::runtime_error("bonding_resources must be an array");
    cfg.has_physical_model = true;
    cfg.has_bonding_resources = true;
    cfg.bonding_resources.clear();
    for (const auto& item : resources_ptr->arr) {
        if (item.type != JsonValue::Type::Object) throw std::runtime_error("bonding_resources[] must be objects");
        BondingResource br;
        br.type = optionalString(item, "type", "HBT");
        br.lower_tier = optionalInt(item, "lower_tier", optionalInt(item, "lower_die", 0));
        br.upper_tier = optionalInt(item, "upper_tier", optionalInt(item, "upper_die", 1));
        br.origin_x = optionalDouble(item, "origin_x", 0.0);
        br.origin_y = optionalDouble(item, "origin_y", 0.0);
        br.pitch_x = optionalDouble(item, "pitch_x", 1.0);
        br.pitch_y = optionalDouble(item, "pitch_y", 1.0);
        br.num_x = optionalInt(item, "num_x", 0);
        br.num_y = optionalInt(item, "num_y", 0);
        br.capacity_per_site = optionalInt(
            item, "capacity_per_site",
            optionalInt(item, "capacity", kHbtCapacityPerSite));
        br.keepout_radius = optionalDouble(item, "keepout_radius", 0.0);
        br.capture_radius = optionalDouble(item, "capture_radius", std::max(br.pitch_x, br.pitch_y) * 0.5);
        br.resistance = optionalDouble(item, "resistance", 0.0);
        br.capacitance = optionalDouble(item, "capacitance", 0.0);
        br.delay = optionalDouble(item, "delay", 0.0);
        if (const JsonValue* lower = findKey(item, "lower_access_layer"))
            br.lower_access_layer = asOptionalLayerId(*lower, &br.lower_access_layer_name, "bonding_resources[].lower_access_layer");
        if (const JsonValue* upper = findKey(item, "upper_access_layer"))
            br.upper_access_layer = asOptionalLayerId(*upper, &br.upper_access_layer_name, "bonding_resources[].upper_access_layer");
        if (const JsonValue* blocked = findKey(item, "blocked_sites")) {
            if (blocked->type != JsonValue::Type::Array)
                throw std::runtime_error("bonding_resources[].blocked_sites must be an array");
            for (const auto& site : blocked->arr) {
                if (site.type != JsonValue::Type::Array || site.arr.size() != 2)
                    throw std::runtime_error("bonding_resources[].blocked_sites[] must be [x, y]");
                int bx = asInt(site.arr[0], "bonding_resources[].blocked_sites[][0]");
                int by = asInt(site.arr[1], "bonding_resources[].blocked_sites[][1]");
                if (bx < 0 || by < 0)
                    throw std::runtime_error("bonding_resources[].blocked_sites coordinates must be >= 0");
                br.blocked_sites.push_back({bx, by});
            }
            std::sort(br.blocked_sites.begin(), br.blocked_sites.end());
            br.blocked_sites.erase(
                std::unique(br.blocked_sites.begin(), br.blocked_sites.end()),
                br.blocked_sites.end());
        }
        cfg.bonding_resources.push_back(std::move(br));
    }
}

inline void validateConfigOrThrow(const ThreeDConfig& cfg, int num_layers) {
    if (cfg.num_tiers <= 0) throw std::runtime_error("num_tiers must be > 0");
    if ((int)cfg.layer_to_tier.size() != num_layers) {
        throw std::runtime_error("layer_to_tier size mismatch with router layer count");
    }
    if ((int)cfg.is_hbt_entry_layer.size() != num_layers) {
        throw std::runtime_error("is_hbt_entry_layer size mismatch with router layer count");
    }
    for (int l = 0; l < num_layers; l++) {
        int t = cfg.layer_to_tier[l];
        if (t < 0 || t >= cfg.num_tiers) {
            std::ostringstream oss;
            oss << "layer_to_tier[" << l << "] out of range";
            throw std::runtime_error(oss.str());
        }
    }
    if ((int)cfg.allowed_tier_transition.size() != cfg.num_tiers) {
        throw std::runtime_error("allowed_tier_transition row size mismatch");
    }
    if ((int)cfg.transition_penalty.size() != cfg.num_tiers) {
        throw std::runtime_error("transition_penalty row size mismatch");
    }
    for (int t = 0; t < cfg.num_tiers; t++) {
        if ((int)cfg.allowed_tier_transition[t].size() != cfg.num_tiers) {
            throw std::runtime_error("allowed_tier_transition column size mismatch");
        }
        if ((int)cfg.transition_penalty[t].size() != cfg.num_tiers) {
            throw std::runtime_error("transition_penalty column size mismatch");
        }
    }
    if ((int)cfg.layer_to_die.size() != num_layers) {
        throw std::runtime_error("layer_to_die size mismatch with router layer count");
    }
    for (int l = 0; l < num_layers; l++) {
        int d = cfg.layer_to_die[l];
        if (d < 0) {
            std::ostringstream oss;
            oss << "layer_to_die[" << l << "] must be non-negative";
            throw std::runtime_error(oss.str());
        }
    }
    for (const auto& tier : cfg.tiers) {
        if (tier.tier_id < 0) throw std::runtime_error("tiers[].id must be non-negative");
        if (tier.pitch_x <= 0.0 || tier.pitch_y <= 0.0)
            throw std::runtime_error("tiers[].pitch_x/y must be > 0");
        if (std::abs(tier.scale_x) <= 1.0e-12 || std::abs(tier.scale_y) <= 1.0e-12)
            throw std::runtime_error("tiers[].scale_x/y must be non-zero");
        int rot = ThreeDConfig::normalizeRotation(tier.rotation);
        if (rot != 0 && rot != 90 && rot != 180 && rot != 270)
            throw std::runtime_error("tiers[].rotation must be one of 0/90/180/270");
        for (int layer_id : tier.layer_ids) {
            if (layer_id < 0 || layer_id >= num_layers)
                throw std::runtime_error("tiers[].layers contains out-of-range numeric layer id");
        }
    }
    for (const auto& layer : cfg.layer_techs) {
        if (layer.layer_id >= num_layers)
            throw std::runtime_error("layer_techs[].layer_id out of range");
        if (layer.pitch_x < 0.0 || layer.pitch_y < 0.0)
            throw std::runtime_error("layer_techs[].pitch_x/y must be >= 0");
    }
    for (const auto& br : cfg.bonding_resources) {
        if (br.lower_tier < 0 || br.upper_tier < 0)
            throw std::runtime_error("bonding_resources tier ids must be non-negative");
        if (br.lower_tier == br.upper_tier)
            throw std::runtime_error("bonding_resources lower_tier and upper_tier must differ");
        if (br.pitch_x <= 0.0 || br.pitch_y <= 0.0)
            throw std::runtime_error("bonding_resources pitch_x/y must be > 0");
        if (br.num_x <= 0 || br.num_y <= 0)
            throw std::runtime_error("bonding_resources num_x/y must be > 0");
        if (br.capacity_per_site != kHbtCapacityPerSite)
            throw std::runtime_error(
                "bonding_resources capacity_per_site must be 1");
        if (br.capture_radius < 0.0 || br.keepout_radius < 0.0)
            throw std::runtime_error("bonding_resources radii must be >= 0");
        if (br.lower_access_layer >= num_layers || br.upper_access_layer >= num_layers)
            throw std::runtime_error("bonding_resources access layer out of range");
    }
    if (cfg.hbt_total < 0) throw std::runtime_error("hbt_total must be >= 0");
    if (cfg.has_grid_config) {
        if ((int)cfg.layer_grid_x.size() != num_layers || (int)cfg.layer_grid_y.size() != num_layers) {
            throw std::runtime_error("resolved layer grid dimension size mismatch with router layer count");
        }
        for (int l = 0; l < num_layers; l++) {
            if (cfg.layer_grid_x[l] <= 0 || cfg.layer_grid_y[l] <= 0) {
                std::ostringstream oss;
                oss << "layer grid dimensions[" << l << "] must be > 0";
                throw std::runtime_error(oss.str());
            }
        }
    }
}

inline ThreeDConfig loadThreeDConfigOrThrow(const std::string& json_path, int num_layers) {
    std::ifstream fin(json_path);
    if (!fin.good()) throw std::runtime_error("Cannot open 3D config file: " + json_path);
    std::stringstream ss;
    ss << fin.rdbuf();
    JsonValue root = JsonParser(ss.str()).parse();
    if (root.type != JsonValue::Type::Object) throw std::runtime_error("Top-level JSON must be an object");

    ThreeDConfig cfg;
    cfg.enabled = true;
    cfg.layer_to_die.assign(num_layers, 0);
    parseTierTechs(root, cfg);
    parseLayerTechs(root, cfg);
    parseBondingResources(root, cfg);

    const JsonValue* tier_id_ptr = findKey(root, "layer_to_tier");
    if (tier_id_ptr == nullptr) tier_id_ptr = findKey(root, "tier_id");
    const bool tier_from_json = (tier_id_ptr != nullptr);
    const bool tier_tech_from_json = !cfg.tiers.empty();
    const JsonValue* num_tiers_ptr = findKey(root, "num_tiers");

    if (!tier_from_json && !tier_tech_from_json) {
        cfg.num_tiers = 1;
        cfg.layer_to_tier.assign(num_layers, 0);
        cfg.is_hbt_entry_layer.assign(num_layers, false);
        cfg.allowed_tier_transition = {{true}};
        cfg.transition_penalty = {{0.0f}};
    } else {
        if (num_tiers_ptr != nullptr) {
            cfg.num_tiers = asInt(*num_tiers_ptr, "num_tiers");
        } else {
            int max_tier = -1;
            for (const auto& tier : cfg.tiers) max_tier = std::max(max_tier, tier.tier_id);
            if (tier_from_json) throw std::runtime_error("num_tiers is required when layer_to_tier / tier_id is present");
            cfg.num_tiers = max_tier + 1;
        }
        cfg.layer_to_tier.assign(num_layers, 0);
        cfg.is_hbt_entry_layer.assign(num_layers, false);

        if (tier_from_json) {
            const JsonValue& layer_to_tier = *tier_id_ptr;
            if (layer_to_tier.type != JsonValue::Type::Array) throw std::runtime_error("layer_to_tier / tier_id must be an array");
            if ((int)layer_to_tier.arr.size() != num_layers) throw std::runtime_error("layer_to_tier / tier_id size must equal num layers");
            for (int i = 0; i < num_layers; i++) cfg.layer_to_tier[i] = asInt(layer_to_tier.arr[i], "layer_to_tier[i]");
        } else {
            for (const auto& tier : cfg.tiers) {
                for (int layer_id : tier.layer_ids) {
                    if (layer_id < 0 || layer_id >= num_layers)
                        throw std::runtime_error("tiers[].layers contains out-of-range layer id");
                    cfg.layer_to_tier[layer_id] = tier.tier_id;
                }
            }
        }

        const JsonValue* hbt_layers_ptr = findKey(root, "hbt_entry_layers");
        if (hbt_layers_ptr != nullptr) {
            const auto& hbt_layers = *hbt_layers_ptr;
            if (hbt_layers.type != JsonValue::Type::Array) throw std::runtime_error("hbt_entry_layers must be an array");
            for (const auto& v : hbt_layers.arr) {
                int l = asInt(v, "hbt_entry_layers[]");
                if (l < 0 || l >= num_layers) throw std::runtime_error("hbt_entry_layers contains out-of-range layer index");
                cfg.is_hbt_entry_layer[l] = true;
            }
        }

        cfg.allowed_tier_transition.assign(cfg.num_tiers, std::vector<bool>(cfg.num_tiers, false));
        for (int i = 0; i < cfg.num_tiers; i++) cfg.allowed_tier_transition[i][i] = true;
        const JsonValue* allowed_ptr = findKey(root, "allowed_tier_transition");
        if (allowed_ptr != nullptr) {
            const JsonValue& allowed = *allowed_ptr;
            if (allowed.type != JsonValue::Type::Array) throw std::runtime_error("allowed_tier_transition must be 2D array");
            if ((int)allowed.arr.size() != cfg.num_tiers) throw std::runtime_error("allowed_tier_transition row count mismatch");
            for (int i = 0; i < cfg.num_tiers; i++) {
                const auto& row = allowed.arr[i];
                if (row.type != JsonValue::Type::Array || (int)row.arr.size() != cfg.num_tiers) {
                    throw std::runtime_error("allowed_tier_transition must be num_tiers x num_tiers");
                }
                for (int j = 0; j < cfg.num_tiers; j++) cfg.allowed_tier_transition[i][j] = asBool(row.arr[j], "allowed_tier_transition[i][j]");
            }
        } else {
            for (const auto& br : cfg.bonding_resources) {
                if (br.lower_tier >= 0 && br.lower_tier < cfg.num_tiers &&
                    br.upper_tier >= 0 && br.upper_tier < cfg.num_tiers) {
                    cfg.allowed_tier_transition[br.lower_tier][br.upper_tier] = true;
                    cfg.allowed_tier_transition[br.upper_tier][br.lower_tier] = true;
                }
            }
        }

        float intra = findKey(root, "default_intra_tier_via_penalty") != nullptr
            ? asFloat(requireKey(root, "default_intra_tier_via_penalty"), "default_intra_tier_via_penalty")
            : 0.0f;
        float cross = findKey(root, "default_cross_tier_penalty") != nullptr
            ? asFloat(requireKey(root, "default_cross_tier_penalty"), "default_cross_tier_penalty")
            : 0.0f;
        cfg.transition_penalty.assign(cfg.num_tiers, std::vector<float>(cfg.num_tiers, cross));
        for (int i = 0; i < cfg.num_tiers; i++) cfg.transition_penalty[i][i] = intra;

        const JsonValue* custom_ptr = findKey(root, "custom_transition_penalty");
        if (custom_ptr != nullptr) {
            const auto& custom = *custom_ptr;
            if (custom.type != JsonValue::Type::Array) throw std::runtime_error("custom_transition_penalty must be an array");
            for (const auto& item : custom.arr) {
                if (item.type != JsonValue::Type::Object) throw std::runtime_error("custom_transition_penalty items must be objects");
                int from = asInt(requireKey(item, "from_tier"), "custom_transition_penalty.from_tier");
                int to = asInt(requireKey(item, "to_tier"), "custom_transition_penalty.to_tier");
                float penalty = asFloat(requireKey(item, "penalty"), "custom_transition_penalty.penalty");
                if (from < 0 || from >= cfg.num_tiers || to < 0 || to >= cfg.num_tiers) {
                    throw std::runtime_error("custom_transition_penalty tier index out of range");
                }
                cfg.transition_penalty[from][to] = penalty;
            }
        }
    }

    const JsonValue* die_ptr = nullptr;
    for (const auto& kv : root.obj) if (kv.first == "layer_to_die") die_ptr = &kv.second;
    if (die_ptr != nullptr) {
        const auto& die_arr = *die_ptr;
        if (die_arr.type != JsonValue::Type::Array) throw std::runtime_error("layer_to_die must be an array");
        if ((int)die_arr.arr.size() != num_layers) throw std::runtime_error("layer_to_die size must equal num layers");
        for (int i = 0; i < num_layers; i++) cfg.layer_to_die[i] = asInt(die_arr.arr[i], "layer_to_die[i]");
    } else if (tier_from_json || tier_tech_from_json) {
        cfg.layer_to_die = cfg.layer_to_tier;
    }

    const JsonValue* hbt_total_ptr = nullptr;
    for (const auto& kv : root.obj) if (kv.first == "hbt_total") hbt_total_ptr = &kv.second;
    if (hbt_total_ptr != nullptr) cfg.hbt_total = asInt(*hbt_total_ptr, "hbt_total");

    const JsonValue* hbt_pen_ptr = nullptr;
    for (const auto& kv : root.obj) if (kv.first == "hbt_via_penalty") hbt_pen_ptr = &kv.second;
    if (hbt_pen_ptr != nullptr) cfg.hbt_via_penalty = asFloat(*hbt_pen_ptr, "hbt_via_penalty");

    const JsonValue* die_grid_ptr = findKey(root, "die_grid_dimensions");
    if (die_grid_ptr == nullptr) die_grid_ptr = findKey(root, "die_grids");
    if (die_grid_ptr != nullptr) {
        if (die_grid_ptr->type != JsonValue::Type::Array) throw std::runtime_error("die_grid_dimensions / die_grids must be an array");
        cfg.has_grid_config = true;
        for (int i = 0; i < (int)die_grid_ptr->arr.size(); i++) {
            const auto& item = die_grid_ptr->arr[i];
            int die = i;
            const JsonValue* dims = &item;
            if (item.type == JsonValue::Type::Object) {
                const JsonValue* die_id = findKey(item, "die");
                if (die_id == nullptr) die_id = findKey(item, "die_id");
                if (die_id != nullptr) die = asInt(*die_id, "die_grid_dimensions[].die");
                const JsonValue* grid_ptr = findKey(item, "grid");
                if (grid_ptr != nullptr) dims = grid_ptr;
            }
            if (die < 0) throw std::runtime_error("die_grid_dimensions contains negative die id");
            if ((int)cfg.die_grid_x.size() <= die) {
                cfg.die_grid_x.resize(die + 1, 0);
                cfg.die_grid_y.resize(die + 1, 0);
            }
            auto gp = asGridPair(*dims, "die_grid_dimensions[]");
            cfg.die_grid_x[die] = gp.first;
            cfg.die_grid_y[die] = gp.second;
        }
    }

    const JsonValue* layer_grid_ptr = findKey(root, "layer_grid_dimensions");
    if (layer_grid_ptr == nullptr) layer_grid_ptr = findKey(root, "layer_grids");
    if (layer_grid_ptr != nullptr) {
        if (layer_grid_ptr->type != JsonValue::Type::Array) throw std::runtime_error("layer_grid_dimensions / layer_grids must be an array");
        if ((int)layer_grid_ptr->arr.size() != num_layers) throw std::runtime_error("layer_grid_dimensions size must equal num layers");
        cfg.has_grid_config = true;
        cfg.layer_grid_x.assign(num_layers, 0);
        cfg.layer_grid_y.assign(num_layers, 0);
        for (int i = 0; i < num_layers; i++) {
            auto gp = asGridPair(layer_grid_ptr->arr[i], "layer_grid_dimensions[i]");
            cfg.layer_grid_x[i] = gp.first;
            cfg.layer_grid_y[i] = gp.second;
        }
    }

    if (cfg.has_grid_config && cfg.layer_grid_x.empty()) {
        cfg.layer_grid_x.assign(num_layers, 0);
        cfg.layer_grid_y.assign(num_layers, 0);
        for (int l = 0; l < num_layers; l++) {
            const int die = cfg.layer_to_die[l];
            if (die < 0 || die >= (int)cfg.die_grid_x.size() || cfg.die_grid_x[die] <= 0 || cfg.die_grid_y[die] <= 0) {
                std::ostringstream oss;
                oss << "missing die_grid_dimensions for layer_to_die[" << l << "] = " << die;
                throw std::runtime_error(oss.str());
            }
            cfg.layer_grid_x[l] = cfg.die_grid_x[die];
            cfg.layer_grid_y[l] = cfg.die_grid_y[die];
        }
    }

    validateConfigOrThrow(cfg, num_layers);
    return cfg;
}

inline bool loadThreeDConfigIfExists(
    const std::string& json_path,
    int num_layers,
    ThreeDConfig& cfg,
    std::string& message) {
    std::ifstream f(json_path);
    if (!f.good()) {
        cfg = ThreeDConfig();
        message = "3D config not found, fallback to original 2D behavior: " + json_path;
        return false;
    }
    cfg = loadThreeDConfigOrThrow(json_path, num_layers);
    message = "3D config loaded: " + json_path;
    return true;
}

} // namespace threed
#endif  // F3DGR_THREED_CONFIG_DEFINED



namespace f3dgr::api {

// This is the typed handoff between the F3DGR search database and OpenROAD.
// It deliberately describes routing decisions, not guide boxes.  OpenROAD is
// the only component that turns these decisions into dbNet/dbInst/dbGuide.

struct GridPoint {
    // OpenROAD routing level (metal1 == 1), not F3DGR's zero-based db/route
    // layer index.  Keeping the boundary representation 1-based removes the
    // historical dummy-metal1 offset from the OpenROAD committer.
    int layer = -1;
    int x = -1;
    int y = -1;

    bool operator==(const GridPoint &other) const {
        return layer == other.layer && x == other.x && y == other.y;
    }
};

struct GridPointHash {
    std::size_t operator()(const GridPoint &point) const noexcept {
        std::size_t seed = static_cast<std::size_t>(point.layer + 1);
        seed ^= static_cast<std::size_t>(point.x + 1) + 0x9e3779b9U
                + (seed << 6) + (seed >> 2);
        seed ^= static_cast<std::size_t>(point.y + 1) + 0x9e3779b9U
                + (seed << 6) + (seed >> 2);
        return seed;
    }
};

enum class SegmentKind {
    Wire,
    Via,
    PinAccessStub,
};

inline const char *segmentKindName(SegmentKind kind) {
    switch (kind) {
    case SegmentKind::Wire: return "Wire";
    case SegmentKind::Via: return "Via";
    case SegmentKind::PinAccessStub: return "PinAccessStub";
    }
    return "Unknown";
}

struct RouteSegment {
    GridPoint begin;
    GridPoint end;
    SegmentKind kind = SegmentKind::Wire;
};

enum class SharingMode {
    SameDie,
    BorrowOtherDie,
};

enum class SubNetRole {
    Original,
    SN0,
    SN1,
    SN2,
};

struct HbtPlacement {
    int physical_site_id = -1;
    GridPoint lower;
    GridPoint upper;
    SubNetRole first_role = SubNetRole::Original;
    SubNetRole second_role = SubNetRole::Original;
    std::string cell_type;
};

// Relocate an existing physical bond without changing either subnet identity.
// Coordinates are instance lower-left DBU, unlike route GCell coordinates.
struct ExistingHbtMove {
    std::string instance_name;
    int before_x_dbu = 0, before_y_dbu = 0;
    int x_dbu = 0, y_dbu = 0;
};

struct TerminalAssignment {
    std::string name;
    GridPoint access;
};

struct SubNetSolution {
    SubNetRole role = SubNetRole::Original;
    int die = -1;
    std::vector<TerminalAssignment> terminals;
    std::vector<RouteSegment> segments;
};

struct NetSolution {
    int original_net_id = -1;
    std::string original_net_name;
    std::string driver_terminal_name;
    bool input_is_presplit = false;
    // v1 T7.1: clustered-trunk net; the committer raises DRT's out-of-guide
    // cost for it (dbNet::setJumpers).  In-memory only, not serialized.
    bool jumpers = false;
    SharingMode sharing_mode = SharingMode::SameDie;
    std::vector<HbtPlacement> hbts;
    std::vector<SubNetSolution> subnets;
};

struct Solution {
    std::string schema = "f3dgr-openroad-solution-v1";
    std::vector<NetSolution> nets;
    std::vector<ExistingHbtMove> existing_hbt_moves;
    guide::Plan guide_plan;
    // Same-layer local nets have no edges. Preserve the selected GCell for
    // the in-memory joint adapter instead of inferring it from all candidates.
    std::vector<std::pair<int, GridPoint>> local_points;
};

struct ValidationContext {
    std::vector<int> layer_to_die;
    std::unordered_set<int> blocked_hbt_site_ids;
};

struct ValidationIssue {
    std::string code;
    std::string net_name;
    std::string message;
};

inline const char *subNetRoleName(SubNetRole role) {
    switch (role) {
    case SubNetRole::Original: return "Original";
    case SubNetRole::SN0: return "SN0";
    case SubNetRole::SN1: return "SN1";
    case SubNetRole::SN2: return "SN2";
    }
    return "Unknown";
}

inline int pointDie(const GridPoint &point,
                    const ValidationContext &context) {
    if (point.layer < 0 ||
        point.layer >= static_cast<int>(context.layer_to_die.size()))
        return -1;
    return context.layer_to_die[point.layer];
}

inline std::pair<SubNetRole, SubNetRole> orderedRolePair(SubNetRole first,
                                                         SubNetRole second) {
    if (static_cast<int>(first) > static_cast<int>(second))
        std::swap(first, second);
    return {first, second};
}

inline std::vector<ValidationIssue> validateSolution(
    const Solution &solution,
    const ValidationContext &context) {
    std::vector<ValidationIssue> issues;
    std::unordered_set<int> occupied_hbt_sites;
    std::unordered_set<int> original_net_ids;
    std::unordered_set<std::string> original_net_names;

    auto report = [&] (const char *code,
                       const NetSolution &net,
                       const std::string &message) {
        issues.push_back({code, net.original_net_name, message});
    };

    if (solution.schema != "f3dgr-openroad-solution-v1") {
        issues.push_back({"schema", "", "unsupported solution schema"});
    }

    for (const NetSolution &net : solution.nets) {
        if (net.original_net_id < 0 || net.original_net_name.empty())
            report("net_identity", net,
                   "original net id and name must be present");
        if (!original_net_ids.insert(net.original_net_id).second)
            report("duplicate_net_id", net,
                   "original net id appears more than once");
        if (!original_net_names.insert(net.original_net_name).second)
            report("duplicate_net_name", net,
                   "original net name appears more than once");

        if (net.input_is_presplit &&
            net.sharing_mode == SharingMode::BorrowOtherDie) {
            report("presplit_sharing", net,
                   "an input net already split at an HBT boundary cannot be "
                   "shared again");
        }

        std::unordered_map<SubNetRole, const SubNetSolution *> by_role;
        std::unordered_set<std::string> assigned_terminals;
        for (const SubNetSolution &subnet : net.subnets) {
            if (!by_role.emplace(subnet.role, &subnet).second) {
                report("duplicate_subnet_role", net,
                       std::string("duplicate ") +
                       subNetRoleName(subnet.role));
            }

            for (const TerminalAssignment &terminal : subnet.terminals) {
                if (terminal.name.empty()) {
                    report("empty_terminal", net,
                           "terminal names must not be empty");
                } else if (!assigned_terminals.insert(terminal.name).second) {
                    report("duplicate_terminal", net,
                           "terminal " + terminal.name +
                           " is assigned to more than one subnet");
                }
                if (pointDie(terminal.access, context) != subnet.die)
                    report("terminal_die", net,
                           "terminal access point escapes its subnet die");
            }

            for (const RouteSegment &segment : subnet.segments) {
                const bool same_layer =
                    segment.begin.layer == segment.end.layer;
                const bool same_x = segment.begin.x == segment.end.x;
                const bool same_y = segment.begin.y == segment.end.y;
                bool geometry_ok = false;
                if (segment.kind == SegmentKind::Via) {
                    geometry_ok = same_x && same_y && !same_layer &&
                        std::abs(segment.begin.layer - segment.end.layer) == 1;
                } else {
                    geometry_ok = same_layer &&
                        ((same_x && !same_y) || (!same_x && same_y));
                }
                if (!geometry_ok) {
                    report("segment_geometry", net,
                           std::string("illegal ") +
                           segmentKindName(segment.kind) + " segment in " +
                           subNetRoleName(subnet.role) + " from (layer=" +
                           std::to_string(segment.begin.layer) + ",x=" +
                           std::to_string(segment.begin.x) + ",y=" +
                           std::to_string(segment.begin.y) + ") to (layer=" +
                           std::to_string(segment.end.layer) + ",x=" +
                           std::to_string(segment.end.x) + ",y=" +
                           std::to_string(segment.end.y) + ")");
                    continue;
                }

                int begin_die = pointDie(segment.begin, context);
                int end_die = pointDie(segment.end, context);
                if (begin_die < 0 || end_die < 0 ||
                    begin_die != end_die || begin_die != subnet.die) {
                    report("subnet_die", net,
                           std::string("segment escapes die assigned to ") +
                           subNetRoleName(subnet.role));
                }
            }
        }

        if (!net.driver_terminal_name.empty() &&
            assigned_terminals.count(net.driver_terminal_name) == 0) {
            report("driver_assignment", net,
                   "driver terminal is not assigned to an output subnet");
        }

        for (const HbtPlacement &hbt : net.hbts) {
            if (hbt.physical_site_id < 0) {
                report("hbt_site", net, "HBT site id is missing");
            } else if (context.blocked_hbt_site_ids.count(
                           hbt.physical_site_id)) {
                report("blocked_hbt_site", net,
                       "HBT uses a site occupied by the input design");
            } else if (!occupied_hbt_sites.insert(
                            hbt.physical_site_id).second) {
                report("duplicate_hbt_site", net,
                       "two routed nets use the same physical HBT site");
            }

            int lower_die = pointDie(hbt.lower, context);
            int upper_die = pointDie(hbt.upper, context);
            if (lower_die < 0 || upper_die < 0 || lower_die == upper_die ||
                std::abs(hbt.lower.layer - hbt.upper.layer) != 1) {
                report("hbt_geometry", net,
                       "HBT endpoints must cross adjacent layers on two dies");
            }
        }

        if (net.sharing_mode == SharingMode::SameDie) {
            if (!net.hbts.empty())
                report("same_die_hbt", net,
                       "same-die net must not contain an HBT");
            if (net.subnets.size() != 1 ||
                by_role.count(SubNetRole::Original) != 1) {
                report("same_die_subnets", net,
                       "same-die net must have exactly one Original subnet");
            }
            continue;
        }

        if (net.hbts.size() != 2)
            report("sharing_hbt_count", net,
                   "Metal Sharing net must use exactly two HBTs");
        if (net.subnets.size() != 3 ||
            by_role.count(SubNetRole::SN0) != 1 ||
            by_role.count(SubNetRole::SN1) != 1 ||
            by_role.count(SubNetRole::SN2) != 1) {
            report("sharing_subnets", net,
                   "Metal Sharing net must contain SN0, SN1, and SN2");
        } else {
            const int die0 = by_role.at(SubNetRole::SN0)->die;
            const int die1 = by_role.at(SubNetRole::SN1)->die;
            const int die2 = by_role.at(SubNetRole::SN2)->die;
            if (die0 < 0 || die1 < 0 || die2 < 0 ||
                die0 != die2 || die0 == die1) {
                report("sharing_die_chain", net,
                       "SN0/SN2 must be on the home die and SN1 on the "
                       "borrowed die (SN0=" + std::to_string(die0) +
                       ", SN1=" + std::to_string(die1) +
                       ", SN2=" + std::to_string(die2) + ")");
            }
            if (!net.driver_terminal_name.empty()) {
                const auto &sn0_terminals =
                    by_role.at(SubNetRole::SN0)->terminals;
                const bool driver_in_sn0 = std::any_of(
                    sn0_terminals.begin(), sn0_terminals.end(),
                    [&] (const TerminalAssignment &terminal) {
                        return terminal.name == net.driver_terminal_name;
                    });
                if (!driver_in_sn0) {
                    report("driver_not_sn0", net,
                           "driver terminal must belong to SN0");
                }
            }
        }

        std::multiset<std::pair<SubNetRole, SubNetRole>> hbt_role_pairs;
        for (const HbtPlacement &hbt : net.hbts)
            hbt_role_pairs.insert(
                orderedRolePair(hbt.first_role, hbt.second_role));
        const std::multiset<std::pair<SubNetRole, SubNetRole>> expected = {
            orderedRolePair(SubNetRole::SN0, SubNetRole::SN1),
            orderedRolePair(SubNetRole::SN1, SubNetRole::SN2),
        };
        if (hbt_role_pairs != expected)
            report("hbt_subnet_chain", net,
                   "HBTs must connect SN0-SN1 and SN1-SN2");
    }

    return issues;
}

}  // namespace f3dgr::api

// ---- flattened source boundary: integration/f3dgr_solution_builder.hpp ----


#include <utility>

namespace f3dgr::api {

inline bool& solutionCaptureEnabledStorage() {
    static bool enabled = false;
    return enabled;
}

inline Solution& solutionCaptureStorage() {
    static Solution solution;
    return solution;
}

inline guide::Plan& guidePlanCaptureStorage() {
    static guide::Plan plan;
    return plan;
}

inline void beginSolutionCapture() {
    solutionCaptureStorage() = {};
    guidePlanCaptureStorage() = {};
    solutionCaptureEnabledStorage() = true;
}

inline bool solutionCaptureEnabled() {
    return solutionCaptureEnabledStorage();
}

inline Solution takeCapturedSolution() {
    return std::move(solutionCaptureStorage());
}

inline void storeCapturedSolution(Solution solution) {
    solution.guide_plan = std::move(guidePlanCaptureStorage());
    solutionCaptureStorage() = std::move(solution);
}

inline Solution endSolutionCapture() {
    solutionCaptureEnabledStorage() = false;
    return takeCapturedSolution();
}

}  // namespace f3dgr::api

// ---- flattened source boundary: integration/f3dgr_solution_capture.hpp ----


#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace f3dgr::api {

inline int enumValue(SharingMode value) {
    return static_cast<int>(value);
}

inline int enumValue(SubNetRole value) {
    return static_cast<int>(value);
}

inline int enumValue(SegmentKind value) {
    return static_cast<int>(value);
}

inline void writeSolution(const Solution &solution,
                          const std::string &path) {
    std::ofstream out(path);
    if (!out.good())
        throw std::runtime_error("cannot write F3DGR solution: " + path);

    out << "F3DGR_OPENROAD_SOLUTION 3 " << solution.nets.size() << ' ' << solution.existing_hbt_moves.size() << '\n';
    for(const auto& move:solution.existing_hbt_moves)
        out << "MOVE_HBT " << std::quoted(move.instance_name) << ' ' << move.before_x_dbu << ' ' << move.before_y_dbu << ' ' << move.x_dbu << ' ' << move.y_dbu << '\n';
    for (const NetSolution &net : solution.nets) {
        out << "NET " << net.original_net_id << ' '
            << std::quoted(net.original_net_name) << ' '
            << std::quoted(net.driver_terminal_name) << ' '
            << (net.input_is_presplit ? 1 : 0) << ' '
            << enumValue(net.sharing_mode) << ' '
            << net.hbts.size() << ' ' << net.subnets.size() << '\n';
        for (const HbtPlacement &hbt : net.hbts) {
            out << "HBT " << hbt.physical_site_id << ' '
                << hbt.lower.layer << ' ' << hbt.lower.x << ' '
                << hbt.lower.y << ' ' << hbt.upper.layer << ' '
                << hbt.upper.x << ' ' << hbt.upper.y << ' '
                << enumValue(hbt.first_role) << ' '
                << enumValue(hbt.second_role) << ' '
                << std::quoted(hbt.cell_type) << '\n';
        }
        for (const SubNetSolution &subnet : net.subnets) {
            out << "SUBNET " << enumValue(subnet.role) << ' ' << subnet.die
                << ' ' << subnet.terminals.size() << ' '
                << subnet.segments.size() << '\n';
            for (const TerminalAssignment &terminal : subnet.terminals)
                out << "TERM " << std::quoted(terminal.name) << ' '
                    << terminal.access.layer << ' ' << terminal.access.x << ' '
                    << terminal.access.y << '\n';
            for (const RouteSegment &segment : subnet.segments) {
                out << "SEG " << enumValue(segment.kind) << ' '
                    << segment.begin.layer << ' ' << segment.begin.x << ' '
                    << segment.begin.y << ' ' << segment.end.layer << ' '
                    << segment.end.x << ' ' << segment.end.y << '\n';
            }
            out << "END_SUBNET\n";
        }
        out << "END_NET\n";
    }
    out << "END_SOLUTION\n";
    if (!out.good())
        throw std::runtime_error("failed while writing F3DGR solution: " +
                                 path);
}

inline void expectToken(std::istream &in,
                        const char *expected,
                        const std::string &path) {
    std::string actual;
    if (!(in >> actual) || actual != expected)
        throw std::runtime_error("invalid F3DGR solution " + path +
                                 ": expected " + expected);
}

inline Solution readSolution(const std::string &path) {
    std::ifstream in(path);
    if (!in.good())
        throw std::runtime_error("cannot read F3DGR solution: " + path);

    expectToken(in, "F3DGR_OPENROAD_SOLUTION", path);
    int version = 0;
    std::size_t net_count = 0;
    if (!(in >> version >> net_count) || (version != 2 && version != 3))
        throw std::runtime_error("unsupported F3DGR solution version: " + path);

    Solution solution;
    if(version==3) {
        std::size_t count=0;
        if(!(in>>count) || count>10000000) throw std::runtime_error("invalid HBT move count");
        for(std::size_t i=0;i<count;++i) {
            expectToken(in,"MOVE_HBT",path);
            ExistingHbtMove move;
            if(!(in>>std::quoted(move.instance_name)>>move.before_x_dbu>>move.before_y_dbu>>move.x_dbu>>move.y_dbu))
                throw std::runtime_error("invalid HBT move record");
            solution.existing_hbt_moves.push_back(std::move(move));
        }
    }
    solution.nets.reserve(net_count);
    for (std::size_t net_index = 0; net_index < net_count; ++net_index) {
        expectToken(in, "NET", path);
        NetSolution net;
        int presplit = 0;
        int sharing_mode = 0;
        std::size_t hbt_count = 0;
        std::size_t subnet_count = 0;
        if (!(in >> net.original_net_id >> std::quoted(net.original_net_name)
              >> std::quoted(net.driver_terminal_name) >> presplit
              >> sharing_mode >> hbt_count >> subnet_count))
            throw std::runtime_error("invalid NET record: " + path);
        net.input_is_presplit = presplit != 0;
        if (sharing_mode < enumValue(SharingMode::SameDie) ||
            sharing_mode > enumValue(SharingMode::BorrowOtherDie))
            throw std::runtime_error("invalid sharing mode: " + path);
        net.sharing_mode = static_cast<SharingMode>(sharing_mode);

        net.hbts.reserve(hbt_count);
        for (std::size_t hbt_index = 0; hbt_index < hbt_count; ++hbt_index) {
            expectToken(in, "HBT", path);
            HbtPlacement hbt;
            int first_role = 0;
            int second_role = 0;
            if (!(in >> hbt.physical_site_id
                  >> hbt.lower.layer >> hbt.lower.x >> hbt.lower.y
                  >> hbt.upper.layer >> hbt.upper.x >> hbt.upper.y
                  >> first_role >> second_role >> std::quoted(hbt.cell_type)))
                throw std::runtime_error("invalid HBT record: " + path);
            hbt.first_role = static_cast<SubNetRole>(first_role);
            hbt.second_role = static_cast<SubNetRole>(second_role);
            net.hbts.push_back(std::move(hbt));
        }

        net.subnets.reserve(subnet_count);
        for (std::size_t subnet_index = 0;
             subnet_index < subnet_count; ++subnet_index) {
            expectToken(in, "SUBNET", path);
            SubNetSolution subnet;
            int role = 0;
            std::size_t terminal_count = 0;
            std::size_t segment_count = 0;
            if (!(in >> role >> subnet.die >> terminal_count >> segment_count))
                throw std::runtime_error("invalid SUBNET record: " + path);
            subnet.role = static_cast<SubNetRole>(role);
            subnet.terminals.reserve(terminal_count);
            for (std::size_t terminal_index = 0;
                 terminal_index < terminal_count; ++terminal_index) {
                expectToken(in, "TERM", path);
                TerminalAssignment terminal;
                if (!(in >> std::quoted(terminal.name)
                      >> terminal.access.layer >> terminal.access.x
                      >> terminal.access.y))
                    throw std::runtime_error("invalid TERM record: " + path);
                subnet.terminals.push_back(std::move(terminal));
            }
            subnet.segments.reserve(segment_count);
            for (std::size_t segment_index = 0;
                 segment_index < segment_count; ++segment_index) {
                expectToken(in, "SEG", path);
                RouteSegment segment;
                int kind = 0;
                if (!(in >> kind
                      >> segment.begin.layer >> segment.begin.x
                      >> segment.begin.y >> segment.end.layer
                      >> segment.end.x >> segment.end.y))
                    throw std::runtime_error("invalid SEG record: " + path);
                segment.kind = static_cast<SegmentKind>(kind);
                subnet.segments.push_back(segment);
            }
            expectToken(in, "END_SUBNET", path);
            net.subnets.push_back(std::move(subnet));
        }
        expectToken(in, "END_NET", path);
        solution.nets.push_back(std::move(net));
    }
    expectToken(in, "END_SOLUTION", path);
    return solution;
}

}  // namespace f3dgr::api

// ---- moved source boundary: integration/f3dgr_embedded_api.hpp ----

#ifndef F3DGR_EMBEDDED_API_TYPES_DEFINED
#define F3DGR_EMBEDDED_API_TYPES_DEFINED
#include "timing_snapshot.hpp"
namespace f3dgr::embedded {

// OpenROAD remains the persistent design database.  These types are the
// transient, typed input used to construct F3DGR's routing work database in
// the same process; they deliberately contain no ODB objects.
struct AccessPoint {
    int layer = -1;  // zero-based F3DGR db/cap layer
    int x = -1;
    int y = -1;
};

struct Terminal {
    std::string name;
    double slack = 0.0;
    bool is_driver = false;
    std::vector<AccessPoint> access_points;
    // Index into access_points.  OpenROAD supplies the AP currently selected
    // for global routing while still exposing every legal AP for any-of
    // coverage.  A negative value means that the first deterministic AP is
    // used as the preferred anchor.
    int preferred_access_point = -1;
    // Existing HBTs retain their logical identity, but may change position.
    // Preserve the
    // instance and boundary-pin identity so the routing core can validate the
    // bridge between independently routed input nets.
    bool is_hbt_boundary = false;
    std::string hbt_instance_name;
    std::string hbt_pin_name;
};

struct Net {
    std::string name;
    // Set by the OpenROAD adapter when this net already terminates at an HBT
    // boundary.  This is design metadata; routing must not infer it from the
    // net name because contest and hidden cases may use arbitrary names.
    bool input_is_presplit = false;
    // Die containing this complete input net after HBT splitting.  A negative
    // value means unknown or that the input net itself spans multiple dies.
    int input_die = -1;
    std::vector<Terminal> terminals;
    // OpenROAD/FastRoute congestion usage is not always unit demand.  NDR nets
    // consume a layer-specific number of routing tracks; this vector is indexed
    // by zero-based OpenROAD routing layer (metal1 == 0).  Empty means all ones.
    std::vector<int> layer_edge_costs;
};

// Geometry stays in DBU.  A reference landing estimates local access pressure;
// it does not replace the terminal AP or assert detailed-routing legality.
struct PinAccessRect {
    double x_min = 0.0;
    double y_min = 0.0;
    double x_max = 0.0;
    double y_max = 0.0;
};

struct PinAccessTrackInterval {
    int track_dbu = 0;
    double begin_dbu = 0.0;
    double end_dbu = 0.0;
};

struct PinAccessEdgePressure {
    AccessPoint edge;
    double raw_track_pressure = 0.0;
};

struct PinAccessEdgeReservation {
    AccessPoint edge;
    double requested_tracks = 0.0;
};

struct PinAccessFootprint {
    int original_net_id = -1;
    int terminal_index = -1;  // index in the embedded input, before reordering
    AccessPoint pin;
    int landing_layer = -1;
    int reference_x_dbu = 0;
    int reference_y_dbu = 0;
    bool reference_available = false;
    std::vector<PinAccessRect> pin_boxes;
    std::vector<PinAccessRect> landing_boxes;
    std::vector<PinAccessEdgePressure> edge_pressure;
};

struct PinAccessSpan {
    int original_net_id = -1;
    int layer = -1;
    int gcell_x = -1;
    int gcell_y = -1;
    int direction = 0;  // direction of the local nonpreferred connector
    double begin_dbu = 0.0;
    double end_dbu = 0.0;
    int reference_coordinate_dbu = 0;
    // The local connector may move between real tracks.  Retain the pin
    // coordinates so its extra connection length can be evaluated as well.
    std::vector<int> pin_orthogonal_coordinates_dbu;
};

struct Layer {
    std::string name;
    int direction = 0;  // 0 = horizontal/X, 1 = vertical/Y
    double minimum_length = 0.0;
    // Microns of preferred-direction metal occupied by the reference via
    // to the neighboring layer. Includes any unmet real MINAREA at wire
    // width; zero means no reference geometry was supplied.
    double via_landing_length_below = 0.0;
    double via_landing_length_above = 0.0;
    double resistance_per_square = 1.0;
    double capacitance_per_square_distance = 1.0;
    double width = 1.0;
    // Flattened as x * y_grids + y.
    std::vector<double> capacity;
    // Same layout; non-empty when a pin-access reservation was charged into
    // `capacity` and must be undone before Maze (MYGR_PIN_RESERVE_RESTORE).
    std::vector<double> capacity_before_reserve;
    int width_dbu = 0;
    int spacing_dbu = 0;
    std::vector<int> track_x_dbu;
    std::vector<int> track_y_dbu;
    // Same edge layout. Raw pressure unions overlapping track intervals;
    // requested reserve preserves the user knob's per-pin budget. Applied
    // reserve may be smaller because the existing capacity floor is retained.
    std::vector<double> pin_access_raw_pressure;
    std::vector<double> pin_access_reserve_requested;
    std::vector<double> pin_access_reserve_applied;
};

struct Problem {
    int x_grids = 0;
    int y_grids = 0;
    int db_units_per_micron = 2000;
    std::vector<int> x_edge_lengths;
    std::vector<int> y_edge_lengths;
    std::vector<Layer> layers;
    std::vector<Net> nets;
    threed::ThreeDConfig three_d;
    // Reference timing snapshot taken by the adapter before routing
    // (placement parasitics).  Invalid when STA is unavailable.
    timing::TimingSnapshot timing;
    std::vector<PinAccessFootprint> pin_access_footprints;
    std::vector<PinAccessSpan> pin_access_spans;
    struct ExistingHbt {
        std::string instance_name;
        int resource = 0;
        int bx = 0, by = 0;
        int x_dbu = 0, y_dbu = 0;
    };
    int hbt_pitch_dbu = 0;
    std::vector<ExistingHbt> existing_hbts;
    // OpenROAD's absolute grid origin; routing grid centers are local DBU.
    int grid_origin_x_dbu = 0;
    int grid_origin_y_dbu = 0;
    // Physical site pitch. BondingResource::pitch_{x,y} are in GCells.
    int hbt_pitch_x_dbu = 0, hbt_pitch_y_dbu = 0;
    int pin3d_site_x = 0, pin3d_site_y = 0, pin3d_tile = 0;
    // Frozen nets contribute to the whole-design timing price, but not
    // to the active tree search. A retained excursion reserves its portal
    // independently of any mandatory bond moving out of that GCell.
    std::vector<std::pair<AccessPoint,AccessPoint>> pin3d_retained_boxes;
    std::set<std::pair<int,int>> pin3d_retained_portals;
};

// Each grouped portal represents one optional crossing. A projected GCell
// can own several sites. Pick the first free (bx,by) after mandatory moves,
// matching the adapter's DBU projection even for clipped boundary cells.
inline std::map<std::pair<int,int>,std::pair<int,int>> pin3dPortals(const Problem& p) {
    if (p.pin3d_tile <= 0 || p.hbt_pitch_x_dbu <= 0 || p.hbt_pitch_y_dbu <= 0 ||
        p.three_d.bonding_resources.size() != 1)
        throw std::invalid_argument("Invalid Pin3D sharing lattice");
    const auto& br=p.three_d.bonding_resources.front();
    std::set<std::pair<int,int>> blocked(br.blocked_sites.begin(),br.blocked_sites.end());
    std::map<std::pair<int,int>,std::pair<int,int>> portals;
    for(int bx=0;bx<br.num_x;++bx) for(int by=0;by<br.num_y;++by) {
        if (blocked.count({bx,by})) continue;
        const auto x=1LL*p.pin3d_site_x+1LL*bx*p.hbt_pitch_x_dbu-p.grid_origin_x_dbu;
        const auto y=1LL*p.pin3d_site_y+1LL*by*p.hbt_pitch_y_dbu-p.grid_origin_y_dbu;
        if (x<0 || y<0 || x/p.pin3d_tile>=p.x_grids || y/p.pin3d_tile>=p.y_grids)
            throw std::invalid_argument("Pin3D site outside routing grid");
        if (p.pin3d_retained_portals.count({int(x/p.pin3d_tile),int(y/p.pin3d_tile)})) continue;
        portals.emplace(std::make_pair(int(x/p.pin3d_tile),int(y/p.pin3d_tile)),std::make_pair(bx,by));
    }
    return portals;
}

struct RunOptions {
    std::string flute_lut_directory;
    int max_threads = 32;
    // Enable the timing fields imported by the OpenROAD adapter.  Keep this
    // explicit so standalone/non-STA embeddings cannot accidentally consume
    // placeholder terminal slacks as real timing data.
    bool timing_enabled = false;
    double timing_parameter = 1.0;
    // Route-bound reference STA (inject route RC, update timing, export a
    // snapshot).  Empty when the embedding has no STA.
    timing::ReferenceTimingCallback reference_timing;
};

struct PinReservationProjection {
    // Each entry identifies one physical wire edge by its starting GCell.
    AccessPoint edges[2];
    int count = 0;
};

// A virtual pin-cut budget covers only cuts absent from the core's layer
// domain (for example M1->M2 when the core starts at M2). An ordinary cut
// wholly inside that domain is charged by the canonical via ledger when used.
// This is proxy accounting; it does not identify a final detailed-route via.
inline bool pinAccessCutNeedsVirtualReserve(
    int pin_db_layer, int landing_db_layer,
    int first_core_db_layer, int end_core_db_layer) noexcept {
    if (pin_db_layer < 0 || landing_db_layer < 0 ||
        std::abs(pin_db_layer - landing_db_layer) != 1)
        return false;
    return pin_db_layer < first_core_db_layer ||
        pin_db_layer >= end_core_db_layer ||
        landing_db_layer < first_core_db_layer ||
        landing_db_layer >= end_core_db_layer;
}

// Project one selected AP onto the existing two-edge reservation proxy.  This
// only defines which physical edges can be charged; it does not select APs or
// estimate TritonRoute's detailed pin/via footprint.  Ordinary pin access must
// stay on one die, and a boundary GCell only has its real incident edges.
inline PinReservationProjection projectPinReservationEdges(
    const AccessPoint& pin,
    int adjacent_layer,
    int layer_count,
    int direction,
    int pin_die,
    int adjacent_die,
    int x_grids,
    int y_grids) noexcept {
    PinReservationProjection result;
    if (pin.layer < 0 || pin.layer >= layer_count || adjacent_layer < 0 ||
        adjacent_layer >= layer_count ||
        std::abs(adjacent_layer - pin.layer) != 1 ||
        (direction != 0 && direction != 1) || pin_die < 0 ||
        pin_die != adjacent_die || pin.x < 0 || pin.x >= x_grids ||
        pin.y < 0 || pin.y >= y_grids)
        return result;
    const int edge_x[2] = {direction == 0 ? pin.x - 1 : pin.x, pin.x};
    const int edge_y[2] = {direction == 1 ? pin.y - 1 : pin.y, pin.y};
    for (int i = 0; i < 2; ++i) {
        const int x = edge_x[i], y = edge_y[i];
        if (x < 0 || x >= x_grids || y < 0 || y >= y_grids ||
            (direction == 0 ? x + 1 >= x_grids : y + 1 >= y_grids))
            continue;
        result.edges[result.count++] = {adjacent_layer, x, y};
    }
    return result;
}

inline bool pinAccessRectValid(const PinAccessRect& box) noexcept {
    return std::isfinite(box.x_min) && std::isfinite(box.y_min) &&
        std::isfinite(box.x_max) && std::isfinite(box.y_max) &&
        box.x_min < box.x_max && box.y_min < box.y_max;
}

inline PinAccessRect inflatePinAccessRect(const PinAccessRect& box,
                                         double distance_dbu) noexcept {
    return {box.x_min - distance_dbu, box.y_min - distance_dbu,
            box.x_max + distance_dbu, box.y_max + distance_dbu};
}

inline double pinAccessRectUnionArea(
    const std::vector<PinAccessRect>& boxes) {
    std::vector<double> xs;
    for (const auto& box : boxes) {
        if (!pinAccessRectValid(box)) continue;
        xs.push_back(box.x_min);
        xs.push_back(box.x_max);
    }
    std::sort(xs.begin(), xs.end());
    xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
    double area = 0.0;
    for (size_t x = 1; x < xs.size(); ++x) {
        std::vector<std::pair<double, double>> ys;
        for (const auto& box : boxes)
            if (pinAccessRectValid(box) && box.x_min < xs[x] &&
                box.x_max > xs[x - 1])
                ys.emplace_back(box.y_min, box.y_max);
        std::sort(ys.begin(), ys.end());
        double length = 0.0, begin = 0.0, end = 0.0;
        bool active = false;
        for (const auto& interval : ys) {
            if (!active || interval.first > end) {
                if (active) length += end - begin;
                begin = interval.first;
                end = interval.second;
                active = true;
            } else {
                end = std::max(end, interval.second);
            }
        }
        if (active) length += end - begin;
        area += (xs[x] - xs[x - 1]) * length;
    }
    return area;
}

// Preferred-direction extent of a reference via's metal, with only the
// missing MINAREA supplied by straight metal at the real routing width.
// Enclosure metal already contributes its union area; absent AREA adds zero.
inline double referenceViaLandingLengthUm(
    const std::vector<PinAccessRect>& metal_boxes,
    int direction, double dbu_per_um,
    double minimum_area_um2, double wire_width_um) {
    double begin = std::numeric_limits<double>::infinity();
    double end = -std::numeric_limits<double>::infinity();
    for (const auto& box : metal_boxes) {
        if (!pinAccessRectValid(box)) continue;
        begin = std::min(begin, direction == 0 ? box.x_min : box.y_min);
        end = std::max(end, direction == 0 ? box.x_max : box.y_max);
    }
    if (!(end > begin)) return 0.0;
    const double enclosure_area =
        pinAccessRectUnionArea(metal_boxes) / (dbu_per_um * dbu_per_um);
    return (end - begin) / dbu_per_um +
        std::max(0.0, minimum_area_um2 - enclosure_area) / wire_width_um;
}

// Clip wire-center exclusion boxes to one real preferred-direction edge.
// Cross-cell bounds are half-open, so a boundary track is counted once.
inline std::vector<PinAccessTrackInterval> pinAccessTrackIntervals(
    const std::vector<PinAccessRect>& exclusion_boxes,
    int direction,
    const std::vector<int>& tracks_dbu,
    double cross_low_dbu,
    double cross_high_dbu,
    double edge_begin_dbu,
    double edge_end_dbu) {
    std::vector<PinAccessTrackInterval> result;
    if ((direction != 0 && direction != 1) ||
        !(edge_end_dbu > edge_begin_dbu) ||
        !(cross_high_dbu > cross_low_dbu))
        return result;
    for (const auto& box : exclusion_boxes) {
        if (!pinAccessRectValid(box)) continue;
        const double cross_min = direction == 0 ? box.y_min : box.x_min;
        const double cross_max = direction == 0 ? box.y_max : box.x_max;
        const double begin = std::max(
            edge_begin_dbu, direction == 0 ? box.x_min : box.y_min);
        const double end = std::min(
            edge_end_dbu, direction == 0 ? box.x_max : box.y_max);
        if (!(end > begin)) continue;
        auto track = std::lower_bound(tracks_dbu.begin(), tracks_dbu.end(),
                                      std::max(cross_min, cross_low_dbu));
        for (; track != tracks_dbu.end() && *track <= cross_max &&
               *track < cross_high_dbu; ++track)
            result.push_back({*track, begin, end});
    }
    return result;
}

// One full center-to-center edge is the denominator.  Summing independent
// pin lengths would double-count overlapping shadows on the same track.
inline double pinAccessUnionTrackPressure(
    std::vector<PinAccessTrackInterval> intervals,
    double full_edge_length_dbu) {
    if (!(full_edge_length_dbu > 0.0) ||
        !std::isfinite(full_edge_length_dbu))
        return 0.0;
    std::sort(intervals.begin(), intervals.end(), [](const auto& a,
                                                   const auto& b) {
        if (a.track_dbu != b.track_dbu) return a.track_dbu < b.track_dbu;
        if (a.begin_dbu != b.begin_dbu) return a.begin_dbu < b.begin_dbu;
        return a.end_dbu < b.end_dbu;
    });
    double length = 0.0, begin = 0.0, end = 0.0;
    int track = 0;
    bool active = false;
    for (const auto& interval : intervals) {
        if (!(interval.end_dbu > interval.begin_dbu)) continue;
        if (!active || interval.track_dbu != track ||
            interval.begin_dbu > end) {
            if (active) length += end - begin;
            track = interval.track_dbu;
            begin = interval.begin_dbu;
            end = interval.end_dbu;
            active = true;
        } else {
            end = std::max(end, interval.end_dbu);
        }
    }
    if (active) length += end - begin;
    return length / full_edge_length_dbu;
}

// Preserve the caller's explicit per-pin reserve budget while changing its
// location. Raw geometry and requested reserve deliberately have different
// meanings; the former is not an exact capacity deduction after adjustment.
inline std::vector<PinAccessEdgeReservation> distributePinAccessReserve(
    const std::vector<PinAccessEdgePressure>& pressure,
    double total_budget_tracks) {
    std::vector<PinAccessEdgeReservation> result;
    if (!(total_budget_tracks > 0.0) || !std::isfinite(total_budget_tracks))
        return result;
    double total = 0.0;
    for (const auto& edge : pressure)
        if (std::isfinite(edge.raw_track_pressure) &&
            edge.raw_track_pressure > 0.0)
            total += edge.raw_track_pressure;
    if (!(total > 0.0)) return result;
    for (const auto& edge : pressure)
        if (std::isfinite(edge.raw_track_pressure) &&
            edge.raw_track_pressure > 0.0)
            result.push_back(
                {edge.edge, total_budget_tracks * edge.raw_track_pressure / total});
    return result;
}

inline double pinAccessRectDistance(const PinAccessRect& a,
                                    const PinAccessRect& b) noexcept {
    const double dx = std::max({0.0, a.x_min - b.x_max,
                                    b.x_min - a.x_max});
    const double dy = std::max({0.0, a.y_min - b.y_max,
                                    b.y_min - a.y_max});
    return std::hypot(dx, dy);
}

struct PinAccessClearance {
    double minimum_gap_dbu = std::numeric_limits<double>::infinity();
    double maximum_spacing_deficit_dbu = 0.0;
    int conflicting_foreign_nets = 0;
};

// A local geometric risk measure, not a complete DRC checker. Evaluate an
// explicit connector row/column against foreign landing metal; a layer's
// minimum spacing alone does not cover all PRL/EOL/cut rules.
inline PinAccessClearance evaluatePinAccessSpanClearance(
    const PinAccessSpan& span,
    double coordinate_dbu,
    double wire_width_dbu,
    double minimum_spacing_dbu,
    const std::vector<PinAccessFootprint>& footprints) {
    PinAccessClearance result;
    if ((span.direction != 0 && span.direction != 1) ||
        !(span.end_dbu > span.begin_dbu) || !(wire_width_dbu > 0.0) ||
        !(minimum_spacing_dbu >= 0.0))
        return result;
    const double half = 0.5 * wire_width_dbu;
    const PinAccessRect wire = span.direction == 0
        ? PinAccessRect{span.begin_dbu - half, coordinate_dbu - half,
                        span.end_dbu + half, coordinate_dbu + half}
        : PinAccessRect{coordinate_dbu - half, span.begin_dbu - half,
                        coordinate_dbu + half, span.end_dbu + half};
    std::set<int> conflicts;
    for (const auto& footprint : footprints) {
        if (!footprint.reference_available ||
            footprint.original_net_id == span.original_net_id ||
            footprint.landing_layer != span.layer)
            continue;
        for (const auto& box : footprint.landing_boxes) {
            if (!pinAccessRectValid(box)) continue;
            const double gap = pinAccessRectDistance(wire, box);
            result.minimum_gap_dbu = std::min(result.minimum_gap_dbu, gap);
            const double deficit = std::max(0.0, minimum_spacing_dbu - gap);
            result.maximum_spacing_deficit_dbu = std::max(
                result.maximum_spacing_deficit_dbu, deficit);
            if (deficit > 1.0e-9) conflicts.insert(footprint.original_net_id);
        }
    }
    result.conflicting_foreign_nets = static_cast<int>(conflicts.size());
    return result;
}

// F3DGR currently owns process-global routing state, so phase 1 intentionally
// permits one invocation per OpenROAD process.  A second call fails instead of
// reusing stale route/capacity state.
api::Solution run(const Problem& problem, const RunOptions& options);

}  // namespace f3dgr::embedded
#endif  // F3DGR_EMBEDDED_API_TYPES_DEFINED
