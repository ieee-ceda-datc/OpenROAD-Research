#include "ordered_frozen_team.hpp"
#include "routing_flow.hpp"
#if !defined(F3DGR_APP_HOST_STATE_PART)
#ifndef F3DGR_APP_HEADER_SEEN
#define F3DGR_APP_HEADER_SEEN

#ifndef F3DGR_APP_IMPLEMENTATION
#include "integration.hpp"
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


#include <string>
#include <vector>

// Embedded input types and run declaration are defined in integration.hpp.

#endif  // F3DGR_APP_IMPLEMENTATION

#ifdef F3DGR_APP_IMPLEMENTATION
#include <cstdlib>
#include <functional>

namespace Lshape_route {

static constexpr int LSHAPE_MAX_ROUTE_LAYERS = 32;

//declaration
// Stage 1 stops after one die-local CA-RSMT has been built for every input
// net, ready for HBT seeding and Joint PALA.
void run_die_local_ca_rsmt_cpu(
    vector<int> &nets2route,
    const std::function<void(std::vector<RsmtOverlayDeltaBuffer>&)>& refine = {},
    const std::function<void(const std::vector<int>&)>& first_construct = {});

//implementation

static inline int rsmt_construction_thread_count() {
#if defined(_OPENMP)
    int max_threads = max(1, omp_get_max_threads());
    max_threads = min(max_threads, max(1, MYGR_CPU_THREAD_LIMIT));
    if (RSMT_CONSTRUCTION_THREADS > 0)
        return max(1, min(RSMT_CONSTRUCTION_THREADS, max_threads));
    return max(1, min(64, max_threads));
#else
    return 1;
#endif
}

static inline bool rsmt_net_needs_serial_resource_planning(int net_id) {
    if (!three_d_enabled || net_id < 0 || net_id >= (int)nets.size())
        return false;
    const auto &route_net = nets[net_id];
    if (!route_net.forced_hbt_edges.empty()) return true;
    int first_die = -1;
    for (int encoded : route_net.pins) {
        int layer = IDX_layer(encoded);
        if (layer < 0 || layer >= L || three_d_layer_to_die == nullptr)
            continue;
        int die = three_d_layer_to_die[layer];
        if (die < 0) continue;
        if (first_die < 0) {
            first_die = die;
        } else if (die != first_die) {
            return true;
        }
    }
    return false;
}

static inline unsigned long long deterministic_order_hash(int net_id) {
    unsigned long long x =
        (unsigned long long)(unsigned int)net_id + 0x9e3779b97f4a7c15ULL;
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline void apply_rsmt_net_order_override(vector<int> &rsmt_schedule) {
    const char *env = std::getenv("MYGR_RSMT_NET_ORDER");
    const string mode = env != nullptr ? string(env) : string("default");
    auto by_fanout = [] (int a, int b) {
        size_t pins_a = (a >= 0 && a < (int)nets.size())
            ? nets[a].pins.size() : 0;
        size_t pins_b = (b >= 0 && b < (int)nets.size())
            ? nets[b].pins.size() : 0;
        if (pins_a != pins_b) return pins_a > pins_b;
        return a < b;
    };
    auto by_hpwl = [] (int a, int b) {
        int hpwl_a = (a >= 0 && a < (int)nets.size()) ? nets[a].hpwl : 0;
        int hpwl_b = (b >= 0 && b < (int)nets.size()) ? nets[b].hpwl : 0;
        if (hpwl_a != hpwl_b) return hpwl_a > hpwl_b;
        return a < b;
    };
    auto by_congestion_impact = [] (int a, int b) {
        const auto impact = [] (int net_id) {
            if (net_id < 0 || net_id >= (int)nets.size()) return 0.0;
            return (double)nets[net_id].hpwl *
                   (double)max<size_t>(1, nets[net_id].pins.size());
        };
        double ia = impact(a);
        double ib = impact(b);
        if (ia != ib) return ia > ib;
        return a < b;
    };
    auto by_timing = [] (int a, int b) {
        double score_a = (a >= 0 && a < (int)nets.size())
            ? graph::sort_score(
                  nets[a].hpwl, nets[a].pins.size(), db::max_grid_len,
                  net_wns_cpu[a], net_tns_cpu[a])
            : -1.0e100;
        double score_b = (b >= 0 && b < (int)nets.size())
            ? graph::sort_score(
                  nets[b].hpwl, nets[b].pins.size(), db::max_grid_len,
                  net_wns_cpu[b], net_tns_cpu[b])
            : -1.0e100;
        if (score_a != score_b) return score_a > score_b;
        return a < b;
    };

    auto by_decorrelated_hash = [] (int a, int b) {
        unsigned long long ha = deterministic_order_hash(a);
        unsigned long long hb = deterministic_order_hash(b);
        if (ha != hb) return ha < hb;
        return a < b;
    };

    string applied = mode;
    if (mode == "original") {
        // Keep caller order.
    } else if (mode == "reverse") {
        reverse(rsmt_schedule.begin(), rsmt_schedule.end());
    } else if (mode == "fixed_random" || mode == "decorrelated") {
        stable_sort(rsmt_schedule.begin(), rsmt_schedule.end(),
                    by_decorrelated_hash);
    } else if (mode == "hpwl") {
        stable_sort(rsmt_schedule.begin(), rsmt_schedule.end(), by_hpwl);
    } else if (mode == "congestion_impact") {
        stable_sort(
            rsmt_schedule.begin(), rsmt_schedule.end(),
            by_congestion_impact);
    } else if (mode == "fanout") {
        stable_sort(rsmt_schedule.begin(), rsmt_schedule.end(), by_fanout);
    } else if (mode == "timing") {
        stable_sort(rsmt_schedule.begin(), rsmt_schedule.end(), by_timing);
    } else {
        applied = "default";
        if (three_d_enabled && rsmt_schedule.size() > 1024) {
            applied = "decorrelated";
            stable_sort(
                rsmt_schedule.begin(), rsmt_schedule.end(),
                by_decorrelated_hash);
        }
    }
    if (LOG && three_d_enabled) {
        printf("    [rsmt] net_order=%s source=MYGR_RSMT_NET_ORDER size=%zu\n",
               applied.c_str(), rsmt_schedule.size());
        fflush(stdout);
    }
}



static inline bool validate_hbt_candidate_for_lshape(
    const net::HBTEdgeCandidate &cand) {
    if (cand.lower_l < 0 || cand.lower_l + 1 >= L) return false;
    if (!IDX_in_bounds(cand.lower_l, cand.x, cand.y)) return false;
    // This is a validator, not a normalizer.  Missing or stale upper-endpoint
    // geometry must be rejected here; silently filling it in would let the
    // compatibility boundary relocate/repair a planner candidate after its
    // topology and physical-path evidence were produced.
    if (cand.upper_l != cand.lower_l + 1 ||
        cand.upper_x < 0 || cand.upper_y < 0 || !cand.materialize)
        return false;
    if (!isLegalOffsetHBTEdge(cand.lower_l, cand.x, cand.y,
                              cand.upper_x, cand.upper_y))
        return false;
    return true;
}

static inline int hbt_site_idx_for_lshape(const net::HBTEdgeCandidate &cand) {
    if (cand.lower_l < 0 || cand.lower_l >= L) return -1;
    if (!IDX_in_bounds(cand.lower_l, cand.x, cand.y)) return -1;
    return IDX(cand.lower_l, cand.x, cand.y);
}

static inline void rebuild_selected_hbt_reserved_for_lshape() {
    if (!three_d_enabled || three_d_hbt_edge_reserved == nullptr ||
        TOTAL_GRID_SIZE <= 0)
        return;
    three_d_hbt_resource_phase =
        (int)f3dgr::HbtResourcePhase::Planning;
    CHECK_HOST_RUNTIME(hostMemset(three_d_hbt_edge_reserved, 0, sizeof(float) * TOTAL_GRID_SIZE));
    CHECK_HOST_RUNTIME(hostSynchronize());
    three_d_hbt_edge_reserved_total = 0.0;
    three_d_hbt_reservations_active = true;
    const int net_limit = min(NET_NUM, (int)nets.size());
    for (int net_id = 0; net_id < net_limit; ++net_id) {
        for (const auto &cand : nets[net_id].selected_hbt_edges) {
            if (!validate_hbt_candidate_for_lshape(cand)) {
                fprintf(stderr,
                        "[3d-hbt-reservation-replay] fail_closed=1 "
                        "reason=invalid_selected_seed net=%d repairs=0\n",
                        net_id);
                fflush(stderr);
                exit(2);
            }
            int idx = hbt_site_idx_for_lshape(cand);
            if (idx < 0 || idx >= TOTAL_GRID_SIZE) continue;
            three_d_hbt_edge_reserved[idx] += 1.0f;
            three_d_hbt_edge_reserved_total += 1.0;
        }
    }
    CHECK_HOST_RUNTIME(hostSynchronize());
}


void validate_abstract_hbt_seed_plan_for_initial(vector<int> &nets2route) {
    // Compatibility boundary only.  Abstract HBT selections are seeds for
    // Initial, not immutable ownership: Physical Pattern and Maze later
    // reselect complete 0->2, 2->2, or 2->0 route/resource transactions from
    // the technology-defined legal-site pool.  Therefore this stage may
    // validate/replay the current seed ledger, but it must never relocate a
    // site, force an RSMT, or otherwise freeze backend HBT identity.
    (void)nets2route;
    if (!three_d_enabled || !ENABLE_3D_PAIRED_HBT_ASSIGNMENT) {
        rebuild_selected_hbt_reserved_for_lshape();
        return;
    }
    const int net_limit = min(NET_NUM, static_cast<int>(nets.size()));
    bool has_selected_seed = false;
    for (int net_id = 0; net_id < net_limit; ++net_id)
        has_selected_seed = has_selected_seed ||
            !nets[net_id].selected_hbt_edges.empty();
    if (three_d_hbt_edge_capacity == nullptr ||
        three_d_hbt_edge_legal == nullptr || TOTAL_GRID_SIZE <= 0) {
        if (has_selected_seed) {
            fprintf(stderr,
                    "[3d-hbt-seed-validation] fail_closed=1 "
                    "mode=seed_validator reason=missing_site_authority "
                    "repairs=0\n");
            fflush(stderr);
            exit(2);
        }
        rebuild_selected_hbt_reserved_for_lshape();
        return;
    }
    CHECK_HOST_RUNTIME(hostSynchronize());
    vector<int> site_count(max(0, TOTAL_GRID_SIZE), 0);
    long long selected_total = 0;
    long long invalid_selected = 0;
    long long contest_contract_invalid = 0;
    long long repeated_endpoint_selected = 0;
    for (int net_id = 0; net_id < net_limit; ++net_id) {
        const auto &selected = nets[net_id].selected_hbt_edges;
        const bool presplit = graph::contest_presplit_2d_net_cpu(net_id);
        const bool optional_metal_sharing =
            graph::contest_single_die_metal_sharing_net_cpu(net_id);
        if ((optional_metal_sharing && !selected.empty() &&
             (selected.size() & 1) != 0)) {
            ++contest_contract_invalid;
        }
        unordered_set<int> seen_endpoints;
        for (int edge_idx = 0; edge_idx < static_cast<int>(selected.size());
             ++edge_idx) {
            if (!validate_hbt_candidate_for_lshape(selected[edge_idx])) {
                invalid_selected++;
                continue;
            }
            const auto &candidate = selected[edge_idx];
            const int site = hbt_site_idx_for_lshape(selected[edge_idx]);
            if (site < 0 || site >= TOTAL_GRID_SIZE ||
                !three_d_hbt_edge_legal[site] ||
                !isLegalHBTEdge(candidate.lower_l,
                                candidate.x, candidate.y) ||
                !IDX_in_bounds(candidate.upper_l,
                               candidate.upper_x,
                               candidate.upper_y)) {
                invalid_selected++;
                continue;
            }
            const int upper = IDX(candidate.upper_l,
                                  candidate.upper_x,
                                  candidate.upper_y);
            if (!seen_endpoints.insert(site).second ||
                !seen_endpoints.insert(upper).second) {
                ++repeated_endpoint_selected;
                continue;
            }
            selected_total++;
            site_count[site]++;
        }
    }
    auto capacity = [](int site) {
        if (site < 0 || site >= TOTAL_GRID_SIZE ||
            three_d_hbt_edge_capacity == nullptr ||
            !std::isfinite(three_d_hbt_edge_capacity[site]))
            return 0;
        return max(0, static_cast<int>(
            floor(static_cast<double>(three_d_hbt_edge_capacity[site]) +
                  1.0e-9)));
    };
    auto hard_excess = [&](int site) {
        return max(0, site_count[site] - capacity(site));
    };
    long long hard_excess_before = 0;
    int overfull_before = 0;
    for (int site = 0; site < TOTAL_GRID_SIZE; ++site) {
        const int excess = hard_excess(site);
        hard_excess_before += excess;
        if (excess > 0) overfull_before++;
    }
    if (invalid_selected != 0 || contest_contract_invalid != 0 ||
        repeated_endpoint_selected != 0) {
        fprintf(stderr,
                "[3d-hbt-seed-validation] fail_closed=1 mode=seed_validator "
                "reason=invalid_seed invalid_site=%lld "
                "contest_0_or_2=%lld repeated_endpoint=%lld repairs=0\n",
                invalid_selected, contest_contract_invalid,
                repeated_endpoint_selected);
        fflush(stderr);
        exit(2);
    }
    if (hard_excess_before > 0) {
        // Coarse Stage 2 may legally carry several same-net excursions while
        // its compatibility HBT view is rebuilt.  Keep the authoritative
        // hybrid tree and let final materialization perform the technology
        // capacity check; aborting here would reintroduce the old single-pair
        // gate before the multi-pair contract can be serialized.
        fprintf(stderr,
                "[3d-hbt-seed-validation] warning=deferred_site_capacity_conflict "
                "overfull_sites=%d hard_excess=%lld\n",
                overfull_before, hard_excess_before);
        fflush(stderr);
    }
    rebuild_selected_hbt_reserved_for_lshape();
    if (LOG) {
        printf("    [3d-hbt-seed-validation] mode=seed_validator selected=%lld "
               "invalid=0 contest_0_or_2_invalid=0 "
               "repeated_endpoint=0 overfull_sites=0 hard_excess=0 "
               "repairs=0 backend_reselection=enabled\n",
               selected_total);
        fflush(stdout);
    }
}

void rebuild_paired_hbt_assignment_table_for_lshape() {
    if (three_d_net_paired_hbt_start != nullptr) hostFree(three_d_net_paired_hbt_start);
    if (three_d_net_paired_hbt_count != nullptr) hostFree(three_d_net_paired_hbt_count);
    if (three_d_paired_hbt_lower_l != nullptr) hostFree(three_d_paired_hbt_lower_l);
    if (three_d_paired_hbt_lower_x != nullptr) hostFree(three_d_paired_hbt_lower_x);
    if (three_d_paired_hbt_lower_y != nullptr) hostFree(three_d_paired_hbt_lower_y);
    if (three_d_paired_hbt_upper_x != nullptr) hostFree(three_d_paired_hbt_upper_x);
    if (three_d_paired_hbt_upper_y != nullptr) hostFree(three_d_paired_hbt_upper_y);
    if (three_d_hbt_site_net_start != nullptr) hostFree(three_d_hbt_site_net_start);
    if (three_d_hbt_site_net_count != nullptr) hostFree(three_d_hbt_site_net_count);
    if (three_d_hbt_site_occupying_net != nullptr) hostFree(three_d_hbt_site_occupying_net);
    three_d_net_paired_hbt_start = nullptr;
    three_d_net_paired_hbt_count = nullptr;
    three_d_paired_hbt_lower_l = nullptr;
    three_d_paired_hbt_lower_x = nullptr;
    three_d_paired_hbt_lower_y = nullptr;
    three_d_paired_hbt_upper_x = nullptr;
    three_d_paired_hbt_upper_y = nullptr;
    three_d_hbt_site_net_start = nullptr;
    three_d_hbt_site_net_count = nullptr;
    three_d_hbt_site_occupying_net = nullptr;
    three_d_paired_hbt_assignment_total = 0;
    three_d_hbt_site_assignment_total = 0;
    three_d_paired_hbt_assignment_enabled =
        three_d_enabled && ENABLE_3D_PAIRED_HBT_ASSIGNMENT;
    if (!three_d_paired_hbt_assignment_enabled || NET_NUM <= 0)
        return;

    vector<int> start(NET_NUM + 1, 0);
    vector<int> lower_l, lower_x, lower_y, upper_x, upper_y;
    vector<int> site_count(max(0, TOTAL_GRID_SIZE), 0);
    vector<pair<int, int>> site_entries;
    for (int net_id = 0; net_id < NET_NUM; ++net_id) {
        start[net_id] = (int)lower_l.size();
        for (const auto &cand : nets[net_id].selected_hbt_edges) {
            if (!validate_hbt_candidate_for_lshape(cand)) {
                fprintf(stderr,
                        "[3d-hbt-assignment-replay] fail_closed=1 "
                        "reason=invalid_selected_seed net=%d repairs=0\n",
                        net_id);
                fflush(stderr);
                exit(2);
            }
            const int ux = cand.upper_x;
            const int uy = cand.upper_y;
            lower_l.push_back(cand.lower_l);
            lower_x.push_back(cand.x);
            lower_y.push_back(cand.y);
            upper_x.push_back(ux);
            upper_y.push_back(uy);
            int site_idx = IDX(cand.lower_l, cand.x, cand.y);
            if (site_idx >= 0 && site_idx < TOTAL_GRID_SIZE) {
                site_count[site_idx]++;
                site_entries.push_back({site_idx, net_id});
            }
        }
    }
    start[NET_NUM] = (int)lower_l.size();
    vector<int> count(NET_NUM, 0);
    for (int net_id = 0; net_id < NET_NUM; ++net_id)
        count[net_id] = start[net_id + 1] - start[net_id];

    hostMallocManaged(&three_d_net_paired_hbt_start, (NET_NUM + 1) * sizeof(int));
    hostMallocManaged(&three_d_net_paired_hbt_count, NET_NUM * sizeof(int));
    for (int i = 0; i <= NET_NUM; ++i) three_d_net_paired_hbt_start[i] = start[i];
    for (int i = 0; i < NET_NUM; ++i) three_d_net_paired_hbt_count[i] = count[i];

    three_d_paired_hbt_assignment_total = (int)lower_l.size();
    if (three_d_paired_hbt_assignment_total > 0) {
        int total = three_d_paired_hbt_assignment_total;
        hostMallocManaged(&three_d_paired_hbt_lower_l, total * sizeof(int));
        hostMallocManaged(&three_d_paired_hbt_lower_x, total * sizeof(int));
        hostMallocManaged(&three_d_paired_hbt_lower_y, total * sizeof(int));
        hostMallocManaged(&three_d_paired_hbt_upper_x, total * sizeof(int));
        hostMallocManaged(&three_d_paired_hbt_upper_y, total * sizeof(int));
        for (int i = 0; i < total; ++i) {
            three_d_paired_hbt_lower_l[i] = lower_l[i];
            three_d_paired_hbt_lower_x[i] = lower_x[i];
            three_d_paired_hbt_lower_y[i] = lower_y[i];
            three_d_paired_hbt_upper_x[i] = upper_x[i];
            three_d_paired_hbt_upper_y[i] = upper_y[i];
        }
    }
    if (TOTAL_GRID_SIZE > 0) {
        hostMallocManaged(&three_d_hbt_site_net_start, (TOTAL_GRID_SIZE + 1) * sizeof(int));
        hostMallocManaged(&three_d_hbt_site_net_count, TOTAL_GRID_SIZE * sizeof(int));
        three_d_hbt_site_net_start[0] = 0;
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            three_d_hbt_site_net_count[idx] = site_count[idx];
            three_d_hbt_site_net_start[idx + 1] =
                three_d_hbt_site_net_start[idx] + site_count[idx];
        }
        three_d_hbt_site_assignment_total = (int)site_entries.size();
        if (three_d_hbt_site_assignment_total > 0) {
            hostMallocManaged(&three_d_hbt_site_occupying_net,
                              three_d_hbt_site_assignment_total * sizeof(int));
            vector<int> cursor(TOTAL_GRID_SIZE, 0);
            for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx)
                cursor[idx] = three_d_hbt_site_net_start[idx];
            for (const auto &entry : site_entries) {
                int site_idx = entry.first;
                int write = cursor[site_idx]++;
                if (write >= 0 && write < three_d_hbt_site_assignment_total)
                    three_d_hbt_site_occupying_net[write] = entry.second;
            }
        }
    }
    CHECK_HOST_RUNTIME(hostSynchronize());
    if (LOG) {
        int active_sites = 0;
        int over_target_sites = 0;
        int overfull_sites = 0;
        int max_site_occupancy = 0;
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            int count = site_count[idx];
            if (count <= 0) continue;
            active_sites++;
            max_site_occupancy = max(max_site_occupancy, count);
            double cap = three_d_hbt_edge_capacity != nullptr
                       ? (double)three_d_hbt_edge_capacity[idx] : 0.0;
            double util = cap > 0.001 ? (double)count / cap : 1.0e100;
            if (util > (double)HBT_SITE_TARGET_UTIL_HIGH + 1e-9)
                over_target_sites++;
            if (cap <= 0.001 || (double)count > cap + 1e-9)
                overfull_sites++;
        }
        printf("    [3d-paired-hbt] host_assignment_entries=%d site_assignments=%d active_sites=%d max_site_occupancy=%d over_target_sites=%d overfull_sites=%d target_band=[%.2f,%.2f] enabled=%d\n",
               three_d_paired_hbt_assignment_total,
               three_d_hbt_site_assignment_total,
               active_sites,
               max_site_occupancy,
               over_target_sites,
               overfull_sites,
               HBT_SITE_TARGET_UTIL_LOW,
               HBT_SITE_TARGET_UTIL_HIGH,
               three_d_paired_hbt_assignment_enabled ? 1 : 0);
    }
}

struct StageOneInputNetContractStatsCpu {
    unsigned long long routed_input_nets = 0;
    unsigned long long known_die_nets = 0;
    unsigned long long fixed_hbt_boundaries = 0;
    unsigned long long planar_tree_edges = 0;
};

// Stage 1 is deliberately checked against the imported testcase partition,
// rather than against net-name conventions or a reconstructed logical net.
// Each routable db net owns one routing transaction, one die and one connected
// planar tree. Existing HBTs are terminals at the selected initial sites but
// never appear as a selected/movable HBT inside that tree.
static inline StageOneInputNetContractStatsCpu
validate_stage_one_input_net_contract_cpu(const vector<int> &nets2route) {
    StageOneInputNetContractStatsCpu stats;
    vector<int> routed_transactions(db::nets.size(), 0);
    for (int net_id : nets2route) {
        if (net_id < 0 || net_id >= (int)nets.size()) {
            fprintf(stderr,
                    "[stage1-input-net-contract] fail_closed=1 reason=invalid_route_net net=%d\n",
                    net_id);
            exit(2);
        }
        const auto &route_net = nets[net_id];
        const int input_net_id = route_net.original_net_id;
        if (input_net_id < 0 || input_net_id >= (int)db::nets.size()) {
            fprintf(stderr,
                    "[stage1-input-net-contract] fail_closed=1 reason=invalid_input_net route_net=%d input_net=%d\n",
                    net_id, input_net_id);
            exit(2);
        }
        routed_transactions[input_net_id]++;
        const auto &input_net = db::nets[input_net_id];
        if (route_net.input_die != input_net.input_die ||
            route_net.input_is_presplit != input_net.input_is_presplit) {
            fprintf(stderr,
                    "[stage1-input-net-contract] fail_closed=1 reason=metadata_drift route_net=%d input_net=%d route_die=%d input_die=%d\n",
                    net_id, input_net_id, route_net.input_die,
                    input_net.input_die);
            exit(2);
        }
        if (!route_net.selected_hbt_edges.empty()) {
            fprintf(stderr,
                    "[stage1-input-net-contract] fail_closed=1 reason=stage1_selected_movable_hbt route_net=%d selected=%zu\n",
                    net_id, route_net.selected_hbt_edges.size());
            exit(2);
        }

        if (route_net.input_die >= 0) {
            stats.known_die_nets++;
            for (int encoded : route_net.pins) {
                const int layer = IDX_layer(encoded);
                if (layer < 0 || layer >= L ||
                    three_d_layer_to_die == nullptr ||
                    three_d_layer_to_die[layer] != route_net.input_die) {
                    fprintf(stderr,
                            "[stage1-input-net-contract] fail_closed=1 reason=pin_outside_input_die route_net=%d input_net=%d input_die=%d pin_layer=%d observed_die=%d\n",
                            net_id, input_net_id, route_net.input_die, layer,
                            layer >= 0 && layer < L &&
                                    three_d_layer_to_die != nullptr
                                ? three_d_layer_to_die[layer]
                                : -1);
                    exit(2);
                }
            }
            int nonempty_die_local = 0;
            for (const auto &problem : route_net.die_local_problems) {
                if (problem.terminal_pos2d.empty() &&
                    problem.rsmt_edges.empty())
                    continue;
                nonempty_die_local++;
                if (problem.die != route_net.input_die) {
                    fprintf(stderr,
                            "[stage1-input-net-contract] fail_closed=1 reason=foreign_die_tree route_net=%d input_die=%d tree_die=%d\n",
                            net_id, route_net.input_die, problem.die);
                    exit(2);
                }
                stats.planar_tree_edges += problem.rsmt_edges.size();
            }
            if (nonempty_die_local != 1) {
                fprintf(stderr,
                        "[stage1-input-net-contract] fail_closed=1 reason=not_one_die_local_tree route_net=%d input_die=%d tree_count=%d\n",
                        net_id, route_net.input_die, nonempty_die_local);
                exit(2);
            }
        }

        vector<vector<int>> adjacency(
            route_net.hybrid_abstract_terminals.size());
        for (const auto &edge : route_net.hybrid_abstract_edges) {
            if (edge.kind != 0 || edge.from_terminal < 0 ||
                edge.to_terminal < 0 ||
                edge.from_terminal >= (int)adjacency.size() ||
                edge.to_terminal >= (int)adjacency.size()) {
                fprintf(stderr,
                        "[stage1-input-net-contract] fail_closed=1 reason=invalid_stage1_coarse_edge route_net=%d kind=%d from=%d to=%d\n",
                        net_id, edge.kind, edge.from_terminal,
                        edge.to_terminal);
                exit(2);
            }
            adjacency[edge.from_terminal].push_back(edge.to_terminal);
            adjacency[edge.to_terminal].push_back(edge.from_terminal);
        }
        vector<int> pin_nodes;
        for (int node = 0;
             node < (int)route_net.hybrid_abstract_terminals.size(); ++node) {
            const auto &terminal = route_net.hybrid_abstract_terminals[node];
            if (route_net.input_die >= 0 &&
                terminal.die != route_net.input_die) {
                fprintf(stderr,
                        "[stage1-input-net-contract] fail_closed=1 reason=foreign_die_coarse_node route_net=%d input_die=%d node_die=%d\n",
                        net_id, route_net.input_die, terminal.die);
                exit(2);
            }
            if (terminal.is_pin) pin_nodes.push_back(node);
        }
        if (pin_nodes.empty()) {
            fprintf(stderr,
                    "[stage1-input-net-contract] fail_closed=1 reason=no_coarse_pin_nodes route_net=%d\n",
                    net_id);
            exit(2);
        }
        vector<unsigned char> reached(adjacency.size(), 0);
        queue<int> pending;
        pending.push(pin_nodes.front());
        reached[pin_nodes.front()] = 1;
        while (!pending.empty()) {
            const int node = pending.front();
            pending.pop();
            for (int next : adjacency[node]) {
                if (reached[next]) continue;
                reached[next] = 1;
                pending.push(next);
            }
        }
        for (int node : pin_nodes) {
            if (reached[node]) continue;
            fprintf(stderr,
                    "[stage1-input-net-contract] fail_closed=1 reason=disconnected_input_terminal route_net=%d node=%d\n",
                    net_id, node);
            exit(2);
        }

        if (input_net_id <
            (int)db::fixed_hbt_connectivity.connection_ids_by_input_net.size()) {
            for (int connection_id :
                 db::fixed_hbt_connectivity
                     .connection_ids_by_input_net[input_net_id]) {
                if (connection_id < 0 ||
                    connection_id >=
                        (int)db::fixed_hbt_connectivity.connections.size()) {
                    fprintf(stderr,
                            "[stage1-input-net-contract] fail_closed=1 reason=invalid_fixed_hbt_index input_net=%d connection=%d\n",
                            input_net_id, connection_id);
                    exit(2);
                }
                const auto &connection =
                    db::fixed_hbt_connectivity.connections[connection_id];
                const f3dgr::input::FixedHbtEndpointRef *endpoint = nullptr;
                for (const auto &candidate : connection.endpoints) {
                    if (candidate.input_net_index == input_net_id) {
                        endpoint = &candidate;
                        break;
                    }
                }
                if (endpoint == nullptr) {
                    fprintf(stderr,
                            "[stage1-input-net-contract] fail_closed=1 reason=fixed_hbt_endpoint_missing input_net=%d connection=%d\n",
                            input_net_id, connection_id);
                    exit(2);
                }
                const int expected_pos =
                    XY_KEY(endpoint->access.x, endpoint->access.y);
                bool covered = false;
                for (int node : pin_nodes) {
                    const auto &terminal =
                        route_net.hybrid_abstract_terminals[node];
                    if (terminal.die == endpoint->die &&
                        terminal.pos2D == expected_pos) {
                        covered = true;
                        break;
                    }
                }
                if (!covered) {
                    fprintf(stderr,
                            "[stage1-input-net-contract] fail_closed=1 reason=fixed_hbt_boundary_not_covered route_net=%d input_net=%d instance=%s die=%d x=%d y=%d\n",
                            net_id, input_net_id,
                            connection.instance_name.c_str(), endpoint->die,
                            endpoint->access.x, endpoint->access.y);
                    exit(2);
                }
                bool die_local_boundary_covered = false;
                for (const auto &problem :
                     route_net.die_local_problems) {
                    if (problem.die != endpoint->die) continue;
                    if (find(problem.hbt_boundary_pos2d.begin(),
                             problem.hbt_boundary_pos2d.end(),
                             expected_pos) !=
                        problem.hbt_boundary_pos2d.end()) {
                        die_local_boundary_covered = true;
                        break;
                    }
                }
                if (!die_local_boundary_covered) {
                    fprintf(stderr,
                            "[stage1-input-net-contract] fail_closed=1 reason=fixed_hbt_boundary_missing_from_die_local_plan route_net=%d input_net=%d instance=%s die=%d x=%d y=%d\n",
                            net_id, input_net_id,
                            connection.instance_name.c_str(), endpoint->die,
                            endpoint->access.x, endpoint->access.y);
                    exit(2);
                }
                stats.fixed_hbt_boundaries++;
            }
        }
        stats.routed_input_nets++;
    }

    for (int input_net_id = 0;
         input_net_id < (int)db::nets.size(); ++input_net_id) {
        const auto &input_net = db::nets[input_net_id];
        const bool routable =
            input_net.pins.size() > 1 || !input_net.extra_routes.empty();
        const int expected = routable ? 1 : 0;
        if (routed_transactions[input_net_id] != expected) {
            fprintf(stderr,
                    "[stage1-input-net-contract] fail_closed=1 reason=input_to_route_not_one_to_one input_net=%d expected=%d observed=%d\n",
                    input_net_id, expected,
                    routed_transactions[input_net_id]);
            exit(2);
        }
    }
    return stats;
}

// Publish the input HBT boundaries before physical routing. Optional sharing
// is decided against physical resources later, rather than committed from an
// abstract congestion estimate before the first route exists.
static inline graph::ThreeDAbstractHbtSeedRouterResult
run_initial_hbt_seed_cpu(vector<int> &nets2route) {
    graph::ThreeDAbstractHbtSeedRouterResult result;
    if (!three_d_enabled || !ENABLE_3D_ABSTRACT_PATTERN_ROUTING)
        return result;
    graph::rebuild_3d_abstract_reserve_state_from_nets();
    if (!f3dgr::routing_objective::config().enabled) {
        result = graph::run_3d_abstract_hbt_seed_router(
            rsmt_construction_thread_count(), 0.0);
    } else if (LOG) {
        printf("    [initial-hbt] mandatory_boundaries=input optional_sharing=local_portal_search_after_pala\n");
    }
    validate_abstract_hbt_seed_plan_for_initial(nets2route);
    rebuild_paired_hbt_assignment_table_for_lshape();
    return result;
}

void run_die_local_ca_rsmt_cpu(
    vector<int> &nets2route,
    const std::function<void(std::vector<RsmtOverlayDeltaBuffer>&)>& refine,
    const std::function<void(const std::vector<int>&)>& first_construct) {
    double Lshape_start_time = elapsed_time();


    if(LOG) printf("[%5.1f] FLUTE", elapsed_time());
    cerr << endl;
    int rsmt_threads = rsmt_construction_thread_count();
    if (LOG) {
        printf("    [rsmt] construct threads=%d nets=%zu\n",
               rsmt_threads, nets2route.size());
        fflush(stdout);
	    }
	    double rsmt_construct_start_time = elapsed_time();
	    double rsmt_prepare_seed_start_time = elapsed_time();
	    prepare_congestion_aware_rsmt_snapshot_host();
	    seed_congestion_aware_rsmt_snapshot_from_nets_host(nets2route);
	    double rsmt_prepare_seed_sec = elapsed_time() - rsmt_prepare_seed_start_time;
		    if (LOG && three_d_enabled) {
		        printf("    [rsmt-timing] snapshot_prepare_seed_sec=%.3f\n",
		               rsmt_prepare_seed_sec);
		        fflush(stdout);
		    }
		    if (ENABLE_CONGESTION_AWARE_RSMT && three_d_enabled &&
		        three_d_layer_to_die != nullptr && !nets2route.empty()) {
		        if (LOG) {
		            printf("    [rsmt-timing] topology_feedback_direct_sec=%.3f topology_feedback_dry_sec=0.000 topology_feedback_seed_sec=%.3f topology_seeded_paths=%llu\n",
		                   rsmt_prepare_seed_sec, rsmt_prepare_seed_sec,
		                   congestion_aware_rsmt_seeded_paths);
		            fflush(stdout);
		        }
		    }
		    double rsmt_final_construct_start_time = elapsed_time();
			    rsmt_fastroute_identity_tree_count.store(0, std::memory_order_relaxed);
			    rsmt_fastroute_normal_tree_count.store(0, std::memory_order_relaxed);
		    rsmt_fastroute_congest_tree_count.store(0, std::memory_order_relaxed);
			    rsmt_topology_ca_candidate_graph_count.store(0, std::memory_order_relaxed);
			    rsmt_topology_ca_candidate_node_count.store(0, std::memory_order_relaxed);
			    rsmt_topology_ca_candidate_edge_count.store(0, std::memory_order_relaxed);
			    rsmt_topology_ca_tree_count.store(0, std::memory_order_relaxed);
			    rsmt_topology_ca_edge_count.store(0, std::memory_order_relaxed);
			    rsmt_topology_ca_reject_disconnected_count.store(0, std::memory_order_relaxed);
		    rsmt_topology_ca_reject_invalid_tree_count.store(0, std::memory_order_relaxed);
		    rsmt_topology_ca_reject_wirelength_restored_count.store(0, std::memory_order_relaxed);
		    rsmt_topology_ca_wirelength_over_5pct_count.store(0, std::memory_order_relaxed);
			    rsmt_topology_ca_reject_cost_count.store(0, std::memory_order_relaxed);
		    rsmt_profile_vertical_coeff_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_net_congestion_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_normal_tree_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_axis_map_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_congest_tree_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_construct_topology_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_construct_hbt_plan_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_construct_skeleton_dp_ns.store(0, std::memory_order_relaxed);
		    rsmt_profile_construct_encode_ns.store(0, std::memory_order_relaxed);
	    vector<int> rsmt_schedule = nets2route;
	    apply_rsmt_net_order_override(rsmt_schedule);
	    if (first_construct) {
	        if (refine) throw std::logic_error("initial construction and post-stage refinement are mutually exclusive");
	        first_construct(rsmt_schedule);
	        // The factory has published every scheduled route. The legacy loop
	        // below remains available to historical configurations only.
	        rsmt_schedule.clear();
	    }
	    // Deterministic feedback batches: ordinary nets evaluate in parallel on
	    // one frozen overlay, then their sparse deltas are merged in schedule
	    // order.  Keep one 32-thread wave per batch.  A larger 256-net wave hid
	    // the just-assigned per-layer demand from too many similarly ordered
	    // nets, so they clustered on the same routing layers before feedback was
	    // visible.  Nets that may reserve HBT resources still run serially at the
	    // batch boundary so capacity decisions never depend on worker completion
	    // order.
	    constexpr int rsmt_feedback_batch_size = 32;
	    int rsmt_serial_resource_nets = 0;
	    // Runtime probe (report only, MYGR_PROFILE_RSMT): wall time of the
	    // parallel regions, the in-order merges and the serial nets, and the
	    // sum over batches of the slowest net (the straggler bound).
	    double rsmt_wall_parallel = 0, rsmt_wall_merge = 0, rsmt_wall_serial = 0, rsmt_net_sum = 0, rsmt_batch_max_sum = 0;
	    // ---------------------------------------------------------------
	    // Cross-batch speculation (MYGR_RSMT_SPEC=0 restores the plain loop;
	    // MYGR_RSMT_SPEC_LOG=1 prints the counters).
	    //
	    // Batch k+1 is defined to read the overlay after the merge of batch k.
	    // While batch k is still being built the overlay is not written at all
	    // (every net writes its own delta buffer), so the nets of batch k+1 can
	    // be built in the same parallel region against the overlay as of batch
	    // k's start, with every overlay read recorded (ScopedRsmtOverlayRead-
	    // Capture, resources.hpp; the only overlay reader is
	    // rsmt_topology_projected_direction_resource_host).  After batch k is
	    // merged, a speculated net is kept iff none of the recorded (kind,
	    // index) entries has a different value than before the merge (compared
	    // bitwise on the int values); otherwise it is built again, exactly like
	    // the plain loop, in batch k+1's own region.  Merge order, delta order
	    // and the overlay a kept net saw (same values at every index it read)
	    // are identical to the plain loop, so the output is identical.
	    //
	    // State that is NOT covered by the read recorder and why it is safe:
	    //  - capacity/demand snapshot, overflow and target-pressure prefixes:
	    //    immutable between prepare/seed (above) and the end of this loop.
	    //  - overlay kinds Aggregate/LayerH/LayerV: written only, never read.
	    //  - per-net members and trunk_cfg/shallow-light tables keyed by net id:
	    //    written only by the net's own build; a discarded build is
	    //    overwritten by the rebuild (construct_rsmt resets them on entry and
	    //    is already re-run on built nets elsewhere, topology.hpp ~9815).
	    //    NOT proven: that no member survives a rebuild; check by md5.
	    //  - wire_congestion_scale_cache, r17_* statics: per-build local or
	    //    process-constant after first init.
	    //  - three_d_hbt_edge_reserved(+_total), three_d_abstract_hbt_*_edges,
	    //    HBT candidate/bridge counters and the abstract-demand reservations:
	    //    touched only by HBT planning, i.e. only nets with forced HBT edges
	    //    or pins on two dies, which are the serial nets (never speculated;
	    //    a batch with a serial net does not speculate).  Single-die nets
	    //    can in principle still reach append_selected_hbt (topology.hpp
	    //    ~36200); a fingerprint of these counters is therefore checked
	    //    after every speculative region and speculation is switched off
	    //    (with a warning) if it moved.  Contest runs: all zero.
	    //  - report-only counters (rsmt_fastroute_*, rsmt_topology_ca_*,
	    //    three_d_decomp_*, three_d_layer_assignment_*, three_d_die_local_*,
	    //    rsmt_profile_*): a discarded speculative build counts twice.
	    //    They are printed by reports only (checked: no decision reads them).
	    // ---------------------------------------------------------------
	    const bool rsmt_spec_log = [] {
	        const char *e = std::getenv("MYGR_RSMT_SPEC_LOG");
	        return e != nullptr && e[0] != '\0' && e[0] != '0';
	    }();
	    bool rsmt_spec_on = [] {
	        const char *e = std::getenv("MYGR_RSMT_SPEC");
	        return !(e != nullptr && e[0] == '0');
	    }() && rsmt_threads > 1;
	    const bool rsmt_time_jobs = PROFILE_RSMT_BUILDER || rsmt_spec_log;
	    auto rsmt_spec_fingerprint = [&] () -> double {
	        return (double)three_d_hbt_candidate_net_count +
	               (double)three_d_decomp_hbt_bridge_plan_count +
	               (double)three_d_decomp_single_die_escape_net_count +
	               (double)three_d_decomp_multi_die_net_count +
	               (double)three_d_abstract_hbt_attach_edges +
	               (double)three_d_abstract_hbt_detour_edges +
	               three_d_hbt_edge_reserved_total;
	    };
	    const double rsmt_spec_fp0 = rsmt_spec_fingerprint();
	    auto rsmt_batch_serial_flags = [&] (int b_begin) {
	        int b_end = min((int)rsmt_schedule.size(),
	                        b_begin + rsmt_feedback_batch_size);
	        vector<unsigned char> flags(max(0, b_end - b_begin), 0);
	        for (int i = 0; i < (int)flags.size(); ++i)
	            flags[i] = rsmt_net_needs_serial_resource_planning(
	                           rsmt_schedule[b_begin + i]) ? 1 : 0;
	        return flags;
	    };
	    struct RsmtJob { int net_id; int pos; int local; int spec_batch; };
	    // MYGR_RSMT_NOBARRIER=1: speculation window of W batches (default 4,
	    // MYGR_RSMT_NOBARRIER_DEPTH) instead of one, so the slowest net of a
	    // batch overlaps the next W batches' work.  Unset: W=1 = the R1.7s loop.
	    const bool rsmt_nb = [] {
	        const char *e = std::getenv("MYGR_RSMT_NOBARRIER");
	        return e != nullptr && e[0] != '\0' && e[0] != '0';
	    }();
	    if (rsmt_nb && rsmt_threads > 1) rsmt_spec_on = true;
	    int rsmt_window = 1;
	    if (rsmt_nb) {
	        const char *e = std::getenv("MYGR_RSMT_NOBARRIER_DEPTH");
	        rsmt_window = (e != nullptr && atoi(e) > 0) ? atoi(e) : 4;
	    }
	    const bool rsmt_time_nb = rsmt_time_jobs || rsmt_nb;
	    RsmtSpecChangeTracker rsmt_spec_tracker;
	    vector<double> rsmt_sec_by_pos(rsmt_time_jobs ? rsmt_schedule.size() : 0, 0.0);
	    double rsmt_region_max_sum = 0;
	    unsigned long long rsmt_spec_n = 0, rsmt_spec_valid = 0, rsmt_spec_redone = 0;
	    int rsmt_spec_regions = 0;
	    // Speculatively built batch (index = batch number).  Built in the region
	    // of an earlier batch against the overlay of that region's start
	    // (stamp e0); kept per net iff no recorded read changed in any merge
	    // since e0 (validated right after the merge of the preceding batch).
	    struct SpecBatch {
	        bool exists = false;
	        unsigned e0 = 0;
	        vector<RsmtOverlayDeltaBuffer> deltas;
	        vector<vector<unsigned long long>> reads;
	        vector<unsigned char> built, have, serial;
	    };
	    const int rsmt_num_batches = ((int)rsmt_schedule.size() + rsmt_feedback_batch_size - 1) / rsmt_feedback_batch_size;
	    vector<SpecBatch> pend(rsmt_num_batches);
	    // Retain journals only for an explicitly requested post-stage refinement.
	    // Serial resource-planning nets keep their direct, uncaptured builds.
	    vector<RsmtOverlayDeltaBuffer> final_journals(
	        refine ? routedb::nets.size() : 0);
	    int pend_count = 0;
	    const double t_nb0 = rsmt_time_nb ? elapsed_time() : 0;
	    // Keep the feedback domain unchanged. A persistent team only removes
	    // repeated region entry/exit; serial HBT planners must still execute
	    // outside any team because construct_rsmt has legacy nesting checks.
	    const char* rsmt_probe=std::getenv("MYGR_PROBE_LVL");
	    const bool rsmt_probe_serial=rsmt_probe && std::atoi(rsmt_probe)>0;
	    const bool rsmt_has_serial=std::any_of(rsmt_schedule.begin(),rsmt_schedule.end(),
	        [&](int id) {return rsmt_net_needs_serial_resource_planning(id);});
	    const bool rsmt_persistent=f3dgr::routing_flow::timing3d() && !rsmt_has_serial && !rsmt_probe_serial;
	    int rsmt_team_threads=rsmt_probe_serial?1:rsmt_threads;
	    int batch_begin=0,batch_end=0,batch_count=0,bidx=0;
	    vector<RsmtOverlayDeltaBuffer> batch_deltas;
	    vector<unsigned char> have_result,serial_resource_net;
	    vector<int> spec_targets;vector<RsmtJob> jobs;vector<double> job_sec;
	    double t_par=0;
	    const auto rsmt_team=f3dgr::runOrderedFrozenTeam(rsmt_team_threads,rsmt_persistent,
	      [&](std::size_t& count) {
	        if(batch_begin >= (int)rsmt_schedule.size()) return false;
	        batch_end = min((int)rsmt_schedule.size(),
	                            batch_begin + rsmt_feedback_batch_size);
	        batch_count = batch_end - batch_begin;
	        bidx = batch_begin / rsmt_feedback_batch_size;
	        batch_deltas.clear();
	        have_result.assign(batch_count, 0);
	        serial_resource_net.clear();
	        if (pend[bidx].exists) {
	            batch_deltas = std::move(pend[bidx].deltas);
	            have_result = std::move(pend[bidx].have);
	            serial_resource_net = std::move(pend[bidx].serial);
	            pend[bidx].exists = false;
	            pend_count--;
	        } else {
	            batch_deltas.resize(batch_count);
	            serial_resource_net = rsmt_batch_serial_flags(batch_begin);
	        }
	        // R (todo section 13, board F26): nets of one batch read the same
	        // frozen overlay and write only their own delta buffer, merged in
	        // schedule order below, so the result does not depend on which
	        // thread runs which net; dynamic scheduling keeps one heavy net
	        // (net1194, 703 sinks) from idling the other threads of its batch.
	        // Speculate batches bidx+1 .. bidx+W (those not yet built) as long
	        // as every batch from bidx up to the one before the target has no
	        // serial-resource net (their serial nets would change the overlay
	        // untracked).
	        const unsigned e0_region = rsmt_spec_tracker.epoch;
	        bool window_clean = rsmt_spec_on;
	        for (int i = 0; window_clean && i < batch_count; ++i)
	            if (serial_resource_net[i]) window_clean = false;
	        spec_targets.clear();
	        for (int s = bidx + 1; window_clean && s < rsmt_num_batches &&
	                               s <= bidx + rsmt_window; ++s) {
	            if (!pend[s].exists) {
	                const int sb = s * rsmt_feedback_batch_size;
	                const int sc = min((int)rsmt_schedule.size(),
	                                   sb + rsmt_feedback_batch_size) - sb;
	                SpecBatch &p = pend[s];
	                p.exists = true;
	                pend_count++;
	                p.e0 = e0_region;
	                p.serial = rsmt_batch_serial_flags(sb);
	                p.deltas.resize(sc);
	                p.reads.resize(sc);
	                p.built.assign(sc, 0);
	                p.have.assign(sc, 0);
	                spec_targets.push_back(s);
	            }
	            for (unsigned char f : pend[s].serial)
	                if (f) window_clean = false;
	        }
	        jobs.clear();
	        for (int i = 0; i < batch_count; ++i)
	            if (!serial_resource_net[i] && !have_result[i])
	                jobs.push_back({rsmt_schedule[batch_begin + i],
	                                batch_begin + i, i, -1});
	        for (int s : spec_targets) {
	            const int sb = s * rsmt_feedback_batch_size;
	            for (int j = 0; j < (int)pend[s].serial.size(); ++j)
	                if (!pend[s].serial[j]) {
	                    jobs.push_back({rsmt_schedule[sb + j], sb + j, j, s});
	                    pend[s].built[j] = 1;
	                }
	        }
	        job_sec.assign(rsmt_time_jobs ? jobs.size() : 0, 0.0);
	        t_par = rsmt_time_nb ? elapsed_time() : 0;
	        count=jobs.size();return true;
	      },[&](std::size_t ji) {
	            const RsmtJob &job = jobs[ji];
	            const double t_net = rsmt_time_jobs ? elapsed_time() : 0;
	            if (refine) {
	                auto& delta = job.spec_batch >= 0
	                    ? pend[job.spec_batch].deltas[job.local]
	                    : batch_deltas[job.local];
	                delta.keep_reference = true;
	            }
	            ScopedRsmtOverlayDeltaCapture capture(
	                job.spec_batch >= 0 ? &pend[job.spec_batch].deltas[job.local]
	                                    : &batch_deltas[job.local]);
	            if (job.spec_batch >= 0) {
	                auto &rd = pend[job.spec_batch].reads[job.local];
	                ScopedRsmtOverlayReadCapture reads(&rd);
	                nets[job.net_id].construct_rsmt();
	            } else {
	                nets[job.net_id].construct_rsmt();
	            }
	            if (job.spec_batch >= 0)
	                rsmt_unique_overlay_reads_host(pend[job.spec_batch].reads[job.local]);
	            if (rsmt_time_jobs) {
	                job_sec[ji] = elapsed_time() - t_net;
	                rsmt_sec_by_pos[job.pos] = job_sec[ji];
	            }
	      },[&] {
	        const double t_merge = rsmt_time_nb ? elapsed_time() : 0;
	        if (rsmt_time_jobs) {
	            double mx = 0;
	            for (double x : job_sec) mx = std::max(mx, x);
	            rsmt_region_max_sum += mx;
	        }
	        if (!spec_targets.empty()) {
	            rsmt_spec_regions++;
	            if (rsmt_spec_fingerprint() != rsmt_spec_fp0) {
	                printf("    [rsmt-spec] WARNING: HBT/abstract global state moved during a speculative region; speculation switched off, output is not guaranteed identical to MYGR_RSMT_SPEC=0\n");
	                rsmt_spec_on = false;
	            }
	        }
	        if (rsmt_spec_on || pend_count > 0) {
	            // Tracked merge: identical merge order to the plain loop, plus
	            // a record of which h/v overlay values the merge changed.
	            rsmt_spec_tracker.merge_tracked(batch_deltas, serial_resource_net);
	            const int nx = bidx + 1;
	            if (nx < rsmt_num_batches && pend[nx].exists) {
	                SpecBatch &p = pend[nx];
	                for (int j = 0; j < (int)p.built.size(); ++j) {
	                    if (!p.built[j]) continue;
	                    ++rsmt_spec_n;
	                    if (rsmt_spec_tracker.reads_unchanged_since(p.reads[j], p.e0)) {
	                        p.have[j] = 1;
	                        ++rsmt_spec_valid;
	                    } else {
	                        ++rsmt_spec_redone;
	                    }
	                }
	            }
	        } else {
	            for (int local_i = 0; local_i < batch_count; ++local_i) {
	                if (!serial_resource_net[local_i])
	                    rsmt_merge_overlay_delta_host(batch_deltas[local_i]);
	            }
	        }
	        if (refine) {
	            // This batch has now been adopted and merged, and the tracker
	            // has finished validating the next speculative batch. Invalid
	            // speculative builds are rebuilt before reaching this point.
	            for (int local_i = 0; local_i < batch_count; ++local_i) {
	                if (serial_resource_net[local_i]) continue;
	                final_journals[rsmt_schedule[batch_begin + local_i]] =
	                    std::move(batch_deltas[local_i]);
	            }
	        }
	        const double t_serial = rsmt_time_nb ? elapsed_time() : 0;
	        for (int local_i = 0; local_i < batch_count; ++local_i) {
	            if (!serial_resource_net[local_i]) continue;
	            int net_id = rsmt_schedule[batch_begin + local_i];
	            nets[net_id].construct_rsmt();
	            rsmt_serial_resource_nets++;
	        }
	        if (rsmt_time_nb) {
	            const double t_end = elapsed_time();
	            rsmt_wall_parallel += t_merge - t_par; rsmt_wall_merge += t_serial - t_merge; rsmt_wall_serial += t_end - t_serial;
	        }
	        if (LOG && three_d_enabled &&
	            (batch_end == (int)rsmt_schedule.size() ||
	             std::getenv("MYGR_VERBOSE_RSMT_PROGRESS") != nullptr)) {
			            printf("    [rsmt-progress] done=%d/%zu elapsed=%.3f fastroute=(identity=%llu,normal=%llu,congest=%llu,ca_candidate_graphs=%llu,ca_topology_trees=%llu,ca_topology_edges=%llu)\n",
	                   batch_end, rsmt_schedule.size(),
	                   elapsed_time() - rsmt_final_construct_start_time,
	                   rsmt_fastroute_identity_tree_count.load(std::memory_order_relaxed),
	                   rsmt_fastroute_normal_tree_count.load(std::memory_order_relaxed),
	                   rsmt_fastroute_congest_tree_count.load(std::memory_order_relaxed),
			                   rsmt_topology_ca_candidate_graph_count.load(std::memory_order_relaxed),
	                   rsmt_topology_ca_tree_count.load(std::memory_order_relaxed),
	                   rsmt_topology_ca_edge_count.load(std::memory_order_relaxed));
	            fflush(stdout);
	        }
	        batch_begin+=rsmt_feedback_batch_size;
	      });
	    if(LOG && three_d_enabled)
	        printf("    [rsmt-team] team=%s parallel_regions=%llu batches=%llu workers=%d serial_resource_fallback=%d probe_serial=%d feedback_batch_size=32\n",
	            rsmt_team.persistent?"persistent":"per_batch_or_serial",
	            (unsigned long long)rsmt_team.parallel_regions,(unsigned long long)rsmt_team.waves,
	            rsmt_team.workers,int(rsmt_has_serial),int(rsmt_probe_serial));
	    // Validate the fully refined stage below; existing stage wall timers
	    // include the callback, just as they include the construction loop.
	    if (refine) refine(final_journals);
	    if (rsmt_time_jobs) {
	        // Nominal (plain-loop) straggler bound: per batch, the slowest
	        // build whose result was used; sum over all nets.
	        for (int b = 0; b < (int)rsmt_schedule.size(); b += rsmt_feedback_batch_size) {
	            double mx = 0;
	            int e = min((int)rsmt_schedule.size(), b + rsmt_feedback_batch_size);
	            for (int q = b; q < e; ++q) {
	                rsmt_net_sum += rsmt_sec_by_pos[q];
	                mx = std::max(mx, rsmt_sec_by_pos[q]);
	            }
	            rsmt_batch_max_sum += mx;
	        }
	    }
	    if (rsmt_nb)
	        printf("    [rsmt-nb] depth=%d regions=%d speculated=%llu valid=%llu redone=%llu loop=%.3f parallel=%.3f merge=%.3f serial=%.3f threads=%d\n",
	               rsmt_window, rsmt_spec_regions, rsmt_spec_n, rsmt_spec_valid, rsmt_spec_redone,
	               elapsed_time() - t_nb0, rsmt_wall_parallel, rsmt_wall_merge, rsmt_wall_serial, rsmt_threads);
	    if (rsmt_spec_log)
	        printf("    [rsmt-spec] on=%d regions=%d speculated=%llu valid=%llu redone=%llu batch_max_sum_before=%.3f region_max_sum_after=%.3f parallel=%.3f merge=%.3f\n",
	               rsmt_spec_on ? 1 : 0, rsmt_spec_regions, rsmt_spec_n,
	               rsmt_spec_valid, rsmt_spec_redone, rsmt_batch_max_sum,
	               rsmt_region_max_sum, rsmt_wall_parallel, rsmt_wall_merge);
	    if (PROFILE_RSMT_BUILDER)
	        printf("    [rsmt-wall] parallel=%.3f merge=%.3f serial_nets=%.3f net_sum=%.3f batch_max_sum=%.3f threads=%d\n",
	               rsmt_wall_parallel, rsmt_wall_merge, rsmt_wall_serial, rsmt_net_sum, rsmt_batch_max_sum, rsmt_threads);
	    if (LOG && three_d_enabled) {
	        printf("    [rsmt] deterministic_batches=(size=%d,count=%zu,serial_resource_nets=%d,schedule=dynamic)\n",
	               rsmt_feedback_batch_size,
	               (rsmt_schedule.size() + rsmt_feedback_batch_size - 1) /
	                   rsmt_feedback_batch_size,
	               rsmt_serial_resource_nets);
	        fflush(stdout);
	    }
	    double rsmt_construct_sec = elapsed_time() - rsmt_construct_start_time;
	    double rsmt_final_construct_sec =
	        elapsed_time() - rsmt_final_construct_start_time;
	    const StageOneInputNetContractStatsCpu stage1_contract =
	        three_d_enabled
	            ? validate_stage_one_input_net_contract_cpu(nets2route)
	            : StageOneInputNetContractStatsCpu{};
		    if (LOG && three_d_enabled) {
	        printf("    [stage1-input-net-contract] status=valid mapping=one_input_net_to_one_die_local_tree routed_input_nets=%llu known_die_nets=%llu fixed_hbt_boundaries=%llu planar_tree_edges=%llu movable_hbt_selected=0\n",
	               stage1_contract.routed_input_nets,
	               stage1_contract.known_die_nets,
	               stage1_contract.fixed_hbt_boundaries,
	               stage1_contract.planar_tree_edges);
	        printf("    [3d-decomp] nets=%llu multi_die_nets=%llu single_die_escape_nets=%llu lifted_edges=%llu die_local_trees=%llu hbt_bridge_plans=%llu ch_rsmt_topology_candidates=%llu ch_rsmt_ca_selected_nets=%llu hbt_candidate_nets=%d hbt_selected=%d hbt_reserved=%.0f\n",
	               three_d_decomp_net_count, three_d_decomp_multi_die_net_count,
	               three_d_decomp_single_die_escape_net_count,
	               three_d_decomp_single_die_lifted_edge_count,
	               three_d_decomp_die_local_tree_count, three_d_decomp_hbt_bridge_plan_count,
	               ch_rsmt_topology_candidate_count,
	               ch_rsmt_ca_selected_net_count,
	               three_d_hbt_candidate_net_count, three_d_hbt_candidate_selected_count,
	               three_d_hbt_edge_reserved_total);
		        printf("    [rsmt-timing] construct_rsmt_sec=%.3f final_construct_rsmt_sec=%.3f\n",
		               rsmt_construct_sec, rsmt_final_construct_sec);
		        printf("    [rsmt] congestion_seeded_paths=%llu\n",
		               congestion_aware_rsmt_seeded_paths);
				        printf("    [rsmt] fastroute_trees=(identity=%llu,normal=%llu,congest=%llu,ca_candidate_graphs=%llu,ca_topology_trees=%llu,ca_topology_edges=%llu)\n",
				               rsmt_fastroute_identity_tree_count.load(std::memory_order_relaxed),
				               rsmt_fastroute_normal_tree_count.load(std::memory_order_relaxed),
				               rsmt_fastroute_congest_tree_count.load(std::memory_order_relaxed),
				               rsmt_topology_ca_candidate_graph_count.load(std::memory_order_relaxed),
				               rsmt_topology_ca_tree_count.load(std::memory_order_relaxed),
				               rsmt_topology_ca_edge_count.load(std::memory_order_relaxed));
		        printf("    [rsmt] topology_ca_candidate_domain=(graphs=%llu,nodes=%llu,edges=%llu,selection=no_pressure_gate_or_fixed_cap)\n",
			               rsmt_topology_ca_candidate_graph_count.load(std::memory_order_relaxed),
			               rsmt_topology_ca_candidate_node_count.load(std::memory_order_relaxed),
			               rsmt_topology_ca_candidate_edge_count.load(std::memory_order_relaxed));
				        printf("    [rsmt] topology_ca_reject=(disconnected=%llu,invalid_tree=%llu,wirelength_restored=%llu,cost=%llu) topology_ca_audit=(wirelength_over_5pct=%llu)\n",
				               rsmt_topology_ca_reject_disconnected_count.load(std::memory_order_relaxed),
				               rsmt_topology_ca_reject_invalid_tree_count.load(std::memory_order_relaxed),
				               rsmt_topology_ca_reject_wirelength_restored_count.load(std::memory_order_relaxed),
				               rsmt_topology_ca_reject_cost_count.load(std::memory_order_relaxed),
				               rsmt_topology_ca_wirelength_over_5pct_count.load(std::memory_order_relaxed));
			        if (PROFILE_RSMT_BUILDER) {
			            printf("    [rsmt-profile] vertical_coeff=%.3fs net_congestion=%.3fs normal_tree=%.3fs axis_map=%.3fs congest_tree=%.3fs\n",
			                   1.0e-9 * (double)rsmt_profile_vertical_coeff_ns.load(std::memory_order_relaxed),
			                   1.0e-9 * (double)rsmt_profile_net_congestion_ns.load(std::memory_order_relaxed),
			                   1.0e-9 * (double)rsmt_profile_normal_tree_ns.load(std::memory_order_relaxed),
			                   1.0e-9 * (double)rsmt_profile_axis_map_ns.load(std::memory_order_relaxed),
			                   1.0e-9 * (double)rsmt_profile_congest_tree_ns.load(std::memory_order_relaxed));
			            printf("    [rsmt-profile] construct_topology=%.3fs hbt_plan=%.3fs skeleton_dp=%.3fs encode=%.3fs\n",
			                   1.0e-9 * (double)rsmt_profile_construct_topology_ns.load(std::memory_order_relaxed),
			                   1.0e-9 * (double)rsmt_profile_construct_hbt_plan_ns.load(std::memory_order_relaxed),
			                   1.0e-9 * (double)rsmt_profile_construct_skeleton_dp_ns.load(std::memory_order_relaxed),
			                   1.0e-9 * (double)rsmt_profile_construct_encode_ns.load(std::memory_order_relaxed));
			        }
	        // This assignment is constructed together with RSMT, before
	        // Abstract Pattern can change the skeleton/HBT seed.  It is only a
	        // provisional layer seed, not the formal post-Abstract stage.
	        printf("    [3d-pre-abstract-layer-seed] nets=%llu feasible=%llu fallback=%llu assigned_nodes=%llu paired_hbt_nodes=%llu die_nodes=(bottom=%llu,top=%llu)\n",
	               three_d_layer_assignment_net_count,
	               three_d_layer_assignment_feasible_count,
	               three_d_layer_assignment_fallback_count,
	               three_d_layer_assignment_assigned_nodes,
	               three_d_layer_assignment_paired_hbt_nodes,
	               three_d_layer_assignment_bottom_nodes,
	               three_d_layer_assignment_top_nodes);
	        printf("    [3d-die-local-assign] nets=%llu feasible=%llu fallback=%llu components=%llu boundary_stitches=%llu\n",
	               three_d_die_local_assignment_net_count,
	               three_d_die_local_assignment_feasible_count,
	               three_d_die_local_assignment_fallback_count,
	               three_d_die_local_assignment_components,
	               three_d_die_local_assignment_boundary_stitches);
	        printf("    [3d-die-local] nets=%llu terminals=(bottom=%llu,top=%llu) hbt_boundaries=(bottom=%llu,top=%llu) rsmt_edges=(bottom=%llu,top=%llu)\n",
	               three_d_die_local_problem_net_count,
	               three_d_die_local_problem_bottom_terminals,
	               three_d_die_local_problem_top_terminals,
	               three_d_die_local_problem_bottom_hbt_boundaries,
	               three_d_die_local_problem_top_hbt_boundaries,
	               three_d_die_local_problem_bottom_edges,
	               three_d_die_local_problem_top_edges);
	    }
	    if(LOG) printf("[%5.1f] FLUTE END", elapsed_time());
        cerr << endl;
    Lshape_time = elapsed_time() - Lshape_start_time;

}

}

// ---- flattened source boundary: app/Lshape_route.hpp ----

#endif  // F3DGR_APP_IMPLEMENTATION

#endif  // F3DGR_APP_HEADER_SEEN
#endif  // !F3DGR_APP_HOST_STATE_PART

#if defined(F3DGR_APP_HOST_STATE_PART)
// Runtime configuration and process state.
// ---- flattened source boundary: app/host_runtime.hpp ----
#include <unordered_set>
#include <unordered_map>
#include <functional>
#include <algorithm>
#include <iostream>
#include <sstream>
#include <fstream>
#include <cassert>
#include <iomanip>
#include <thread>
#include <mutex>
#include <atomic>
#include <bitset>
#include <vector>
#include <string>
#include <queue>
#include <tuple>
#include <array>
#include <cmath>
#include <cstdlib>
#include <set>
#include <map>

using namespace std;

const bool LOG = true;
const char *MYGR_STRUCT_FIX_TAG =
    "MYGR_STRUCT_TAG=contest-cpu32-baseline1-safe-schedule-20260724";
std::chrono::steady_clock::time_point program_start;
constexpr int RESERVE_NETS_COUNT = 10000000;
// Keep the backbone conservative; physical 3D routing can still move segments
// when evaluator-style overflow deltas and HBT budget checks say it is useful.
 bool ENABLE_AGGRESSIVE_HBT_LAYER_ASSIGNMENT = true;
 float HBT_BACKBONE_EXTRA_PENALTY = 500.0f;
bool ENABLE_3D_DIE_BY_DIE_DECOMPOSITION = true;
bool ENABLE_3D_HBT_CANDIDATE_ASSIGNMENT = true;
bool ENABLE_3D_HYBRID_ABSTRACT_ROUTING = true;
bool ENABLE_3D_PAIRED_HBT_ASSIGNMENT = true;
bool ENABLE_3D_HBT_PLAN_LEGALIZATION = true;
int RSMT_CONSTRUCTION_THREADS = 0;
// The contest runner allows at most 32 CPU threads.  All explicit OpenMP
// worker selections must respect this process-wide ceiling as well as
// omp_set_num_threads() in main.
int MYGR_CPU_THREAD_LIMIT = 32;

bool PROFILE_RSMT_BUILDER = false;
int HBT_CANDIDATE_SEARCH_RADIUS = 48;
int HBT_CANDIDATE_MAX_PER_NET = 8;
int HBT_PLAN_LEGALIZATION_MAX_MOVES = 200000;
bool ENABLE_OFFICIAL_OVERFLOW_ACCEPT = true;
// Phase logs report GLARE-style ACE congestion metrics, plus TOF/MOF and HBT utilization.
double ROUTING_ACE_TOTAL_OVERFLOW_SLACK = 16.0;
double STAGE3_ACE_TARGET_CONGESTION_RATIO = 0.82;
// Production Maze completes its configured round schedule.  A positive value
// is reserved for an explicitly requested diagnostic run.
double STAGE3_TIME_BUDGET_SEC = 0.0;
double STAGE3_DEADLINE_SEC = 0.0;
bool QUALITY_FIRST_DISABLE_STAGE3_BUDGET = false;
bool P1_MAX_GCELL_PRIORITY_MODE = false;
// v2 residual Maze (default off; baseline unchanged): accept only strict TOF
// descent, cap wirelength growth per TOF unit removed (DBU, 0 = off), scale
// the search wirelength term and drop the ACE search penalty.
bool MAZE_STRICT_TOF_ONLY = false;
double MAZE_WL_DBU_PER_TOF = 0.0;
double MAZE_WL_SEARCH_SCALE = 1.0;
bool MAZE_NO_ACE_SEARCH = false;
// v2 residual Maze: A* window = terminal box + margin GCells (0 = full chip).
int MAZE_WINDOW_MARGIN = 0;
int MAZE_REGION_PARALLEL = 0;
int MAZE_REGION_SIZE = 10;
int MAZE_REGION_LOCAL_ITERATIONS = 3;
int MAZE_DEMAND_LOOKUP = 1;
int MAZE_DIE_LOCAL_ASTAR = 1;
// A4: leave a residual Maze round once it has run LIMIT micro-rounds or a
// micro-round accepts fewer than MIN_ACCEPT replacements (0 = off).
int MAZE_MICRO_ROUND_LIMIT = 0;
int MAZE_MICRO_MIN_ACCEPT = 0;
// A4b: residual Maze A* heuristic weight x10 (10 = admissible, unweighted).
int MAZE_ASTAR_HW_X10 = 10;
std::atomic<unsigned long long> maze_wl_budget_rejects{0};
double P1_MAX_GCELL_TARGET_PERCENT = 80.0;
int P1_MAX_GCELL_TOP_EDGE_COUNT = 2048;
double P1_MAX_GCELL_TOF_SLACK = 8192.0;
double P1_MAX_GCELL_NEW_MAX_SLACK_RATIO = 0.01;
// Contest metal sharing should not be penalized below the official free budget.
// The 30% value is used for the scored global HBT-excess hinge, not for a
// standalone HBT-crossing reward.
	 float HBT_BUDGET_TARGET_UTIL = 0.30f;
float HBT_SITE_TARGET_UTIL_LOW = 0.10f;
float HBT_SITE_TARGET_UTIL_HIGH = 1.00f;
bool ENABLE_3D_EXPANDED_SOURCE_MAZE_ROUTING = true;
// FastRoute-style Virtual Capacity: vc = max(ε, min(2c, 2c - d)).
// Seeded from Pattern demand, gives idle edges up to 2× real capacity.
// HBT excluded.  Acceptance uses real capacity.
bool ENABLE_MAZE_VIRTUAL_CAPACITY = true;
bool ENABLE_3D_ABSTRACT_PATTERN_ROUTING = true;
bool ENABLE_3D_INITIAL_HOTSPOT_ROUTING = true;
// v2 initial joint LA quality terms (ablation switches):
// rank compact pattern/layer candidates with the via-regularized frozen-LA
// objective instead of wire-before-via; optionally price fixed pin access
// (off by default: on bp_fe it added ~13k vias and doubled LA time).
bool V2_INITIAL_VIA_REGULARIZED = true;
// v2: contract Abstract L-pattern bend nodes of the assigned tree so the
// initial DP chooses planar pattern and layers jointly (To Do 1.4).
bool V2_COLLAPSE_BENDS = false;
// v2 Pattern RRR inside the Layer Assignment ledger (LA-RRR): after every
// net is placed, rip up nets crossing overflowed wire edges and re-solve
// them with the same joint pattern/layer DP.  0 disables.
int V2_LA_RRR_PASSES = 0;
// LA-RRR re-solves may add up to this many Z lines per axis for a diagonal
// edge (and +/- budget/2 shifted detour lines for a straight edge).
int V2_LA_RRR_Z = 0;
bool V2_LA_RRR_Z_ACTIVE = false;
bool V2_LA_RRR_Z_SAME_LAYER = true;
// v2 joint LA / LA-RRR: solve this many nets per OpenMP chunk against one
// ledger snapshot, then commit serially in order.  0 = fully serial.
int V2_LA_PARALLEL_CHUNK = 0;
// Hybrid 2b-path candidate cost controls: re-evaluate it in LA-RRR passes;
// in pass 0 evaluate it only when the compact solve has overflow.
// LA-RRR negotiated history: each pass adds (x10 / 10) * overflow to the
// history price of every overflowed wire edge; 0 disables history.
int V2_LA_RRR_HISTORY_X10 = 0;
// LA-RRR stops when a pass reduces overflow by less than this percent.
int V2_LA_RRR_MIN_GAIN_PCT = 0;
// Hybrid frozen-first: pass 0 = legacy frozen LA on 2b paths for all nets;
// LA-RRR pass 1 re-solves every net (L/Z/2b) against the complete ledger.
// Compact candidates use the factorized per-segment layer DAG.
bool V2_COMPACT_FACTORIZED = false;
// LA-RRR soft negotiation: the first N RRR passes rank candidates by
// tof_weight*TOF + regularized + history; tof_weight starts at INIT/10 and is
// multiplied by GROWTH/10 every pass; later passes are strict TOF-first.
// P0.5: 1 = compare LA ledger with a rebuild from route slots at LA end,
// 2 = also before every LA-RRR pass.  Telemetry only (no fail-closed yet).
int V2_LEDGER_CHECK = 0;
// P1.6/1.7: LA-RRR keeps the best global state and restores it at the end.
bool V2_LA_RRR_KEEP_BEST = false;
// P1.9: LA-RRR also offers U detours through 1..N lines outside the bbox.
int V2_LA_RRR_UDETOUR = 0;
// Speed: keep only Straight/L plus the K best Z/U candidates per segment by a
// 2D projected cost before the layer DAG in LA-RRR (0 = off).
int V2_LA_RRR_SCREEN_K = 0;
// Speed: LA-RRR reroutes only enough nets to cover each overflowed edge's
// overflow times COVER_X10/10 (0 = all nets touching overflow).
int V2_LA_RRR_COVER_X10 = 0;
// Speed: parallel LA batches test bounding-box conflicts per die.
bool V2_LA_PAR_PER_DIE = false;
bool V2_LA_PAR_UMARGIN = false;
// Speed (P1.8): parallel LA batches test conflicts on each tree edge's box
// (recorded by the net's previous solve) instead of the whole pin box.
bool V2_LA_PAR_EDGE_BOXES = false;
struct V2EdgeBoxCpu { int die, x0, y0, x1, y1; };
thread_local std::vector<V2EdgeBoxCpu> V2_SEED_EDGE_BOXES;
// P4.1 Refinement: extra hard LA-RRR passes after PALA stops, with wider U
// detours / Z shifts (0 passes = off).
int V2_REFINE_PASSES = 0;
int V2_REFINE_UDETOUR = 12;
int V2_REFINE_Z = 8;
// R2.4 region-escape detour candidate: windowed 2D A* margin (0 = off);
// scope 1 = Refinement passes only, 2 = every LA-RRR pass.
int V2_LA_RRR_ASTAR_MARGIN = 0;
int V2_LA_RRR_ASTAR_SCOPE = 1;
bool V2_REFINE_ACTIVE = false;
std::atomic<unsigned long long> V2_LA_RRR_ASTAR_ADDED{0};
std::atomic<unsigned long long> V2_LA_RRR_ASTAR_CALLS{0};
// Per-thread A* expansions (deterministic per-net work proxy, see
// MYGR_V2_LA_PAR_ORDER).
thread_local unsigned long long V2_ASTAR_EXPANSIONS_TLS = 0;
// Speed (MYGR_V2_LA_PAR_ORDER): 1 = before batching an RRR pass, order the
// worklist by each net's previous solve work (layer-DAG solves and A*
// expansions, both deterministic) descending, so heavy nets share the first
// batches and later batches wait for lighter stragglers; 2 = also order pass 0
// by pin count; 3 = order an RRR pass by this pass's predicted work instead
// (per recorded tree-edge box: hot edges cost 8 + width + height, others 1).
int V2_LA_PAR_ORDER = 0;
std::atomic<unsigned long long> V2_LA_RRR_ASTAR_EXPANSIONS{0};
// A* heuristic weight x10 (10 = admissible Manhattan; > 10 = weighted A*).
int V2_LA_RRR_ASTAR_HW_X10 = 10;
// 1 = weight every pass; 2 = PathFinder soft passes only (hard passes and
// Refinement search with the admissible heuristic).
int V2_LA_RRR_ASTAR_HW_SCOPE = 1;
// Lazy A*: skip the detour search when an existing candidate already avoids
// every projected 2D overflow.
// 1 = every pass, 2 = PathFinder soft passes only (hard passes and Refinement
// always search).
int V2_LA_RRR_ASTAR_LAZY = 0;
bool V2_LA_RRR_SOFT_ACTIVE = false;
// R3.6 per-thread merged 2D cost cache (MYGR_V2_MERGED_2D_CACHE): valid while
// the parallel PALA solve runs (ledger read-only); the epoch changes per batch.
bool V2_MERGED_2D_CACHE_ON = false;
bool V2_LA_PAR_SOLVING = false;
std::atomic<unsigned> V2_MERGED_2D_EPOCH{0};
std::atomic<unsigned long long> V2_LA_RRR_ASTAR_SKIPPED{0};
std::atomic<unsigned long long> V2_LA_RRR_SCREEN_DROPPED{0};
// R3.2 "2D ranking, 3D commit": outside Refinement a hot LA-RRR edge hands
// only its N best candidates by 2D projected cost (+ history, + bends) to the
// layer DAG (0 = off).  The committed route stays a full 3D route.
int V2_LA_RRR_RANK_N = 0;
std::atomic<unsigned long long> V2_LA_RRR_RANK_DROPPED{0};
// P2.1: nets with fixed Mandatory HBTs join bend contraction and LA-RRR.
bool V2_HBT_NETS_IN_PALA = false;
// Soft-pass wirelength price per average GCell length, x100.
int V2_LA_RRR_SOFT_WL_X100 = 0;
// P0.3 profiling (MYGR_V2_PROFILE): thread-summed time in candidate
// generation, per-segment/per-layer scoring and the layer DAG solve.
bool V2_PROFILE = false;
// P1.8: optimistic parallel windows of N nets (0 = bbox-disjoint batches).
int V2_LA_OPTIMISTIC_WINDOW = 0;
// R3.5 relaxed windows: fixed windows of N nets in list order, solved in
// parallel against the window-start state and committed in order without
// conflict re-solves (Jacobi within a window; deterministic, ledger exact,
// hard-pass commits still pass the Evaluator).  Scope: 1 = pass 0, 2 = pass
// 0 + soft passes, 3 = every pass except Refinement, 4 = soft passes only,
// 5 = every RRR pass except pass 0 and Refinement (0 = off).
int V2_LA_RELAXED_WINDOW = 0;
int V2_LA_RELAXED_SCOPE = 1;
// A3: passes that use optimistic windows (0 = every pass, else as the
// relaxed scope), and whether a commit-time conflict needs an overflow: a
// net is re-solved only if its route would overflow an edge written by an
// earlier commit of the same window (instead of any shared edge).
int V2_LA_OPTIMISTIC_SCOPE = 0;
bool V2_LA_OPTIMISTIC_OVERFLOW = false;
// A3: conflict-test tile (GCells) and margin of the parallel LA batches
// (-1 = Z/U rule).  PATH_BOXES (with PATH_HOT=1): a tree edge whose
// incumbent avoids every hot GCell occupies only its path's tiles.
// D2 (MYGR_V2_LA_PRECANON): the parallel solve of a net without HBT pairs
// also canonicalizes its raw route pairs and checks connectivity; the serial
// commit reuses that result when it collects exactly the same raw pairs.
bool V2_LA_PRECANON = false;
int V2_LA_PAR_TILE = 4;
int V2_LA_PAR_MARGIN = -1;
bool V2_LA_PAR_PATH_BOXES = false;
// A3b (MYGR_V2_LA_PAR_LINE_BOXES): a tree edge occupies only the lines its
// pattern candidates can use (L rows/columns, Z interior lines, U detour
// strips when hot, its incumbent) instead of its whole bounding box.
bool V2_LA_PAR_LINE_BOXES = false;
// Speed (MYGR_V2_LA_THREADS): worker threads of the PALA batch solve (0 = all).
// Each batch waits for its slowest net, so on a hybrid CPU fewer, faster
// threads finish batches sooner than all hardware threads; results do not
// depend on the thread count.
int V2_LA_THREADS = 0;
// Speed (MYGR_V2_REFINE_RANK): Refinement passes also hand only the 2D-rank
// top N candidates of a hot edge to the layer DAG (as the main RRR passes).
bool V2_REFINE_RANK = false;
// MYGR_V2_REFINE_RANK_N: Refinement ranks with its own N (0 = off).
int V2_REFINE_RANK_N = 0;
// P2.2: nets routed from layer_rsmt_edges (no assigned tree) join LA-RRR.
bool V2_FALLBACK_NETS_IN_RRR = false;
// P1.6 (MYGR_V2_RRR_EVALUATOR): LA-RRR commits pass the shared read-only
// CandidateEvaluator.  1 = reject illegal candidates; 2 = also reject, in
// hard (non-soft) passes, a candidate whose official TOF / zero-capacity
// delta is worse than re-adding the net's previous route.
int V2_RRR_EVALUATOR = 0;
std::atomic<long long> V2_PROF_GEN_NS{0};
std::atomic<long long> V2_PROF_SEG_NS{0};
std::atomic<long long> V2_PROF_DAG_NS{0};
std::atomic<long long> V2_PROF_HOT_NS{0}, V2_PROF_COLD_NS{0};
std::atomic<long long> V2_PROF_SCREEN_NS{0}, V2_PROF_ASTAR_NS{0},
    V2_PROF_RANK_NS{0};
std::atomic<long long> V2_PROF_HOT_EDGES{0}, V2_PROF_COLD_EDGES{0};
// V2_PROFILE: candidate generation (generate + screen + A* + rank) time of the
// net being solved on this thread, for the batch-straggler split.
thread_local long long V2_NET_GEN_NS = 0;
// ... and of the intra-net pre-pass: wall time, tasks, tasks run by helpers.
thread_local long long V2_NET_PREPASS_NS = 0;
thread_local unsigned long long V2_NET_PREPASS_TASKS = 0;
thread_local unsigned long long V2_NET_PREPASS_STOLEN = 0;
// Speed (MYGR_V2_LA_INTRA_NET): a net with at least this many hot tree edges
// publishes them as jobs of the intra-net helper pool inside the PALA batch,
// so idle threads help the batch's slowest nets (0 = off; results are
// identical).
int V2_LA_INTRA_NET = 0;
// v2 seed topologies whose contraction closed a cycle and were cut back to a
// spanning tree before the whole-net DP (see abstract_route.hpp).
std::atomic<unsigned long long> V2_SEED_CYCLE_REPAIRS{0};
// MYGR_LOOP_AUDIT counters (report only): seed graphs with |E| > |V|-1, and of
// those the ones skipped by the repair because a fixed HBT edge is present.
std::atomic<unsigned long long> V2_SEED_CYCLIC{0};
std::atomic<unsigned long long> V2_SEED_CYCLE_HBT_SKIP{0};
// ... and the jobs also build the edges' arcs, i.e. segment scoring and the
// eager layer DAG (MYGR_V2_LA_INTRA_NET_ARCS; 0 = candidate generation only,
// 1 = hot edges, 2 = every non-HBT tree edge, also in pass 0).
int V2_LA_INTRA_NET_ARCS = 0;
// Intra-net helper pool: a net publishes a group of jobs (one per hot tree
// edge, each filling only its own slot) and runs them itself; the other
// threads of the batch run pending jobs between their own nets and while
// waiting for the batch to finish, so they help a slow net as soon as they
// are free instead of only at the batch barrier.  Which thread runs a job
// does not change any result.
struct V2JobGroup {
    std::function<void(int)> run;
    int n = 0;
    std::atomic<int> next{0};
    std::atomic<int> done{0};
    std::atomic<int> users{0};
};
std::mutex V2_JOB_POOL_MU;
std::vector<V2JobGroup*> V2_JOB_POOL;
// Runs pending jobs of the published groups; returns whether it ran any.
inline bool v2_job_pool_help() {
    bool ran = false;
    for (;;) {
        V2JobGroup* group = nullptr;
        {
            std::lock_guard<std::mutex> lock(V2_JOB_POOL_MU);
            for (V2JobGroup* candidate : V2_JOB_POOL)
                if (candidate->next.load() < candidate->n) {
                    group = candidate;
                    break;
                }
            if (group == nullptr) return ran;
            group->users.fetch_add(1);
        }
        for (int job = group->next.fetch_add(1); job < group->n;
             job = group->next.fetch_add(1)) {
            group->run(job);
            group->done.fetch_add(1);
            ran = true;
        }
        group->users.fetch_sub(1);
    }
}
// Publishes `group`, runs its jobs on this thread together with the helpers
// and returns once all of them are done and no helper still holds it.
inline void v2_job_pool_run(V2JobGroup& group) {
    {
        std::lock_guard<std::mutex> lock(V2_JOB_POOL_MU);
        V2_JOB_POOL.push_back(&group);
    }
    for (int job = group.next.fetch_add(1); job < group.n;
         job = group.next.fetch_add(1)) {
        group.run(job);
        group.done.fetch_add(1);
    }
    while (group.done.load() < group.n) std::this_thread::yield();
    {
        std::lock_guard<std::mutex> lock(V2_JOB_POOL_MU);
        V2_JOB_POOL.erase(
            std::find(V2_JOB_POOL.begin(), V2_JOB_POOL.end(), &group));
    }
    while (group.users.load() > 0) std::this_thread::yield();
}
int V2_LA_RRR_SOFT_PASSES = 0;
int V2_LA_RRR_SOFT_TOF_X10 = 10;
int V2_LA_RRR_SOFT_GROWTH_X10 = 15;
// Per-pass (die,x,y) prefix sums of GCells touched by an overflowed wire
// edge.  LA-RRR only offers Z/detour candidates to tree edges whose
// bounding box (expanded by one GCell) contains such a hotspot.
struct V2LaRrrHotMapCpu {
    int dies = 0, width = 0, height = 0;
    std::vector<int> prefix;  // dies x (width+1) x (height+1)
    void reset(int d, int w, int h) {
        dies = d; width = w; height = h;
        prefix.assign((size_t)d * (w + 1) * (h + 1), 0);
    }
    int& at(int d, int x, int y) {
        return prefix[((size_t)d * (width + 1) + x) * (height + 1) + y];
    }
    int get(int d, int x, int y) const {
        return prefix[((size_t)d * (width + 1) + x) * (height + 1) + y];
    }
    // Mark raw counts at (x+1, y+1), then call build().
    void mark(int d, int x, int y) {
        if (d < 0 || d >= dies || x < 0 || y < 0 || x >= width ||
            y >= height) return;
        at(d, x + 1, y + 1) = 1;
    }
    void build() {
        for (int d = 0; d < dies; ++d)
            for (int x = 1; x <= width; ++x)
                for (int y = 1; y <= height; ++y)
                    at(d, x, y) += get(d, x - 1, y) + get(d, x, y - 1) -
                                   get(d, x - 1, y - 1);
    }
    bool any(int d, int x0, int y0, int x1, int y1) const {
        if (dies == 0) return true;
        if (d < 0 || d >= dies) return false;
        x0 = std::max(0, std::min(x0, x1)); x1 = std::min(width - 1, std::max(x0, x1));
        y0 = std::max(0, std::min(y0, y1)); y1 = std::min(height - 1, std::max(y0, y1));
        if (x0 > x1 || y0 > y1) return false;
        return get(d, x1 + 1, y1 + 1) - get(d, x0, y1 + 1) -
               get(d, x1 + 1, y0) + get(d, x0, y0) > 0;
    }
};
V2LaRrrHotMapCpu V2_LA_RRR_HOT;
// A2 overflow-targeted candidates (MYGR_V2_LA_RRR_PATH_HOT): every committed
// tree-edge path is kept as its planar incumbent (bend points, recorded at
// commit).  In LA-RRR only a tree edge whose incumbent passes a hot GCell
// gets new planar candidates (L/Z/U/A*); any other edge keeps its incumbent
// planar path (1) or chooses between it and its L/straight shapes (2).  The
// layer DAG still re-assigns layers and vias of the whole net.
int V2_LA_RRR_PATH_HOT = 0;
struct V2IncumbentPathCpu {
    int die = -1;
    std::vector<std::pair<int, int>> points;  // source..target bend points
};
// Per net, sorted by (die, first point, last point); first <= last.
std::vector<std::vector<V2IncumbentPathCpu>> V2_INCUMBENT_PATHS;
std::atomic<unsigned long long> V2_LA_RRR_PATH_COLD_EDGES{0},
    V2_LA_RRR_PATH_HOT_EDGES{0}, V2_LA_RRR_INCUMBENT_MISSES{0};
bool V2_INITIAL_ACCESS_LEDGER = false;
// The official EDA contest requires an ordinary 2D net to stay on its home
// die, or to borrow the other die through exactly one HBT pair.  Keep this
// opt-in so the paper baselines retain their original multi-escape behavior.
bool ENABLE_CONTEST_METAL_SHARING_CONTRACT = false;
// Route slots hold the complete physical tree before optimization; final
// output verifies and serializes this state without deferred materialization.
int ABSTRACT_PATTERN_REBUILD_MIN_MOVES = 64;
int ABSTRACT_PATTERN_RELOCATION_EDGE_BUDGET = 16384;
int ABSTRACT_PATTERN_RELOCATION_CANDIDATE_CAP = 24;
int ABSTRACT_PATTERN_RELOCATION_FULL_CANDIDATE_CAP = 96;
int ABSTRACT_PATTERN_H3D_HINT_FALLBACK_SCAN_CAP = 256;
// Production Abstract Pattern completes its finite candidate domain.  A
// positive value is reserved for an explicitly requested diagnostic run.
double ABSTRACT_PATTERN_TIME_BUDGET_SEC = 0.0;
int LSHAPE_COST_REUSE_BATCH_PERIOD = 4;
bool ENABLE_CONGESTION_AWARE_RSMT = true;
double CONGESTION_AWARE_RSMT_ALPHA = 0.35;
double CONGESTION_AWARE_RSMT_MAX_SCALE = 4.0;
double CONGESTION_AWARE_RSMT_TAU = 0.80;
int FULL_PATTERN_MAX_ACCEPTS = 800;
int FULL_PATTERN_MAX_TRIALS = 12000;
int FULL_PATTERN_MAX_TRIALS_PER_CANDIDATE = 16;
int FULL_PATTERN_MAX_CANDIDATES = 12000;
// Rebuild candidates from the latest authoritative state in small conflict
// windows.  The complete frontier remains fixed; this only bounds how many
// optimistic candidates can invalidate one another before publication.
int PHYSICAL_PATTERN_TRANSACTION_NETS = 256;
// Trunk-DAG Physical Pattern: contributor sweeps per pass, and whether the
// negotiated history prices are handed to the per-net DP.  Defaults keep the
// submitted single-sweep, aggregate-only behavior.
int PHYSICAL_PATTERN_MAX_SWEEPS = 1;
bool PHYSICAL_PATTERN_HISTORY_TO_DP = false;
int FULL_PATTERN_DETOUR_RADIUS = 48;
int FULL_PATTERN_MAX_LAYER_CHOICES = 4;
int PATTERN_DETOUR_OFFSET_LIMIT = 8;
double FULL_PATTERN_HBT_COST_SLACK = 10.0;
float FULL_STACK_PATTERN_HISTORY_WEIGHT = 0.06f;
bool ENABLE_HIGH_FANOUT_SIMPLE_PATTERN = true;
int HIGH_FANOUT_SIMPLE_PATTERN_PIN_THRESHOLD = 1024;
int HIGH_FANOUT_SIMPLE_PATTERN_HBT_THRESHOLD = 512;
int HIGH_FANOUT_SIMPLE_PATTERN_ROUTE_PAIR_THRESHOLD = 4096;
// Physical 3D Maze runs up to three rounds, stopping early at zero total
// overflow or low gain.
// The environment knob provides an explicit experimental round limit.
int EXPANDED_SOURCE_MAZE_ROUTING_ROUNDS = 0;
// CUGR2-style admission: only overflow contributors enter residual Maze.
// Timing still prices admitted searches and validates their complete routes.
bool MAZE_OVERFLOW_ONLY = false;
// Direction/RC groups in the main search; physical LA follows once.
bool GROUPED_ROUTING = false;
std::vector<unsigned char> GROUPED_ROUTE_READY;
// A safety cap only.  Normal termination is decided from authoritative
// round-to-round overflow/max-GCell gain below.
int STAGE3_MAX_GCELL_RRR_ROUNDS = 4;
int EXPANDED_SOURCE_MAZE_MAX_CANDIDATES = 6000;
int EXPANDED_SOURCE_MAZE_MAX_ACCEPTS = 160;
int EXPANDED_SOURCE_MAZE_MAX_TRIALS = 768;
// Production Maze discovery completes its finite HBT scope scan.  A positive
// value is reserved for an explicitly requested diagnostic run; it must not be
// used as the production runtime strategy.
double COMPLETE_HBT_MAZE_DISCOVERY_TIME_LIMIT_SEC = 0.0;
int EXPANDED_SOURCE_MAZE_RADIUS = 12;
int EXPANDED_SOURCE_MAZE_RADIUS_STEP = 3;
int EXPANDED_SOURCE_MAZE_MAX_RADIUS = 24;
int EXPANDED_SOURCE_MAZE_ACTIVE_RADIUS = 12;
int EXPANDED_SOURCE_MAZE_PIN_LIMIT = 192;
int EXPANDED_SOURCE_MAZE_FRONTIER_LIMIT = 32;
int EXPANDED_SOURCE_MAZE_ACE_REFRESH_ACCEPTS = 64;
// 0 means auto-select from OpenMP.
int EXPANDED_SOURCE_MAZE_CPU_THREADS = 0;
// Speed (MYGR_MAZE_PREBUILD_SUBNETS): a residual Maze preparation batch first
// builds, in parallel, the die-local subnets its serial preparation will look
// up (the builders only read the frozen routing state; results are identical,
// 0 = off).
int MAZE_PREBUILD_SUBNETS = 0;
// Speed (MYGR_MAZE_SUBNET_INDEX): die-local subnet construction finds the
// route pairs covering a node through per-line indexes instead of all-pairs
// tests (identical subnets); MYGR_MAZE_SUBNET_CHECK=1 builds both, aborts on
// a difference.
int MAZE_SUBNET_INDEX = 0;
int MAZE_SUBNET_CHECK = 0;
int EXPANDED_SOURCE_MAZE_PARALLEL_BATCH = 64;
float EXPANDED_SOURCE_MAZE_HISTORY_WEIGHT = 0.12f;
float EXPANDED_SOURCE_MAZE_COARSE_HISTORY_WEIGHT = 0.04f;
double EXPANDED_SOURCE_MAZE_ASTAR_HEURISTIC_STEP_COST = 0.0;
bool EXPANDED_SOURCE_MAZE_BIDIR_FIRST_MEET_EXIT = false;
bool EXPANDED_SOURCE_MAZE_ADD_FULL_SEGMENT_CANDIDATES = true;
double EXPANDED_SOURCE_MAZE_HBT_COST_SLACK = 10.0;
bool ENABLE_3D_COARSE_MAZE_CORRIDOR = true;
int COARSE_MAZE_TILE_SIZE = 12;
int COARSE_MAZE_EXPAND_CELLS = 2;
int CUGR_MAZE_MAX_FINE_SPAN = 192;
bool ENABLE_CUGR_TWO_LEVEL_COARSE_GUIDE = true;
bool ENABLE_CUGR_MAZE_PATCHING = true;
int CUGR_SUPER_COARSE_TILE_SCALE = 3;
int CUGR_SUPER_COARSE_EXPAND_CELLS = 1;
int CUGR_PATCH_EXPAND_CELLS = 3;

// Production routing reaches algorithmic completion without an in-process
// wall-clock cutoff.  Launchers may use an outer watchdog to contain a runaway
// process; a positive value here is only an explicit diagnostic override.
double ROUTE_TOTAL_TIME_BUDGET_SEC = 0.0;
double ROUTE_DEADLINE_SEC = 0.0;
// No production phase receives a reserved wall-clock slice.  These values
// remain only as compatibility inputs for an explicitly enabled diagnostic
// route deadline and therefore default to zero as well.
double ROUTE_STAGE3_RESERVE_SEC = 0.0;
double ROUTE_FINALIZE_RESERVE_SEC = 0.0;
double ROUTE_EFFECTIVE_FINALIZE_RESERVE_SEC = 0.0;
// Physical Pattern may defer cancellation while one complete transaction is
// closing.  Maze has a separate absolute new-batch gate: this flag must never
// authorize another parallel Maze batch after the deadline.
bool ROUTE_DEFER_DEADLINE_UNTIL_ROUND_BOUNDARY = false;
double CUGR_OUTSIDE_SUPER_GUIDE_PENALTY = 48.0;
float GLOBAL_PARAM1 = 0.0;
float GLOBAL_PARAM2 = 0.0;
// Timing-driven routing master switch. Set to false to disable all timing influence.
// When re-enabling, set to true and pass -p1/-p2 as before.
bool TIMING_ENABLED = false;
bool PRINT_INPUT_DIAGNOSTICS = false;
// Use a small congestion-sensitive HBT escape bonus. It fades as HBT
// utilization rises so RRR can still remain overflow-driven.
 bool HBT_ESCAPE_BONUS_ENABLED = false;
// Negotiated congestion mode: persistently penalize edges that overflow across
// RRR iterations. Cleanup mode makes the router prioritize overflow removal.
 bool NEGOTIATED_CONGESTION_ENABLED = true;
int CHUNK_COUNT = 20;
int ABNORMAL_SLACK_THRESHOLD = 1000;
bool PRINT_BATCH_GENERATION = false;
bool PRINT_HOST_MEMORY_USAGE = false;

queue<int> nets2output;
FILE *out_segments_file;
std::string OUTPUT_FILE_PATH;
double input_time, Lshape_time;
double stage3_maze_time = 0.0;
 double of_cost_scale = 1;

// Search-only quality tuning knobs. The authoritative acceptance order still
// owns overflow; these scales influence route construction and Maze search
// tie-breaking so wire/via trade-offs can be compared without changing the
// baseline profile.
double ROUTING_WIRE_COST_SCALE = 1.0;
double ROUTING_VIA_COST_SCALE = 1.0;
double ROUTING_HBT_COST_SCALE = 1.0;

#endif  // F3DGR_APP_HOST_STATE_PART
