#pragma once

// Offline topology/RC kernels and an independent physical wire-demand replay.
// No ODB, router globals, or STA callback.
#include "route_rc_tree.hpp"
#include "shallow_light_tree.hpp"
#include "td_trunk_topology.hpp"

#include <iomanip>
#include <istream>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace f3dgr::replay {

struct Tree {
    timing::RouteRcTree rc;
    std::vector<double> weights;
    std::vector<std::string> pin_names;
    std::vector<double> x_um, y_um;
    std::vector<double> recorded_elmore;
    double driver_load_price = 0.0;  // Already includes the driver adjoint.
    double wire_um = 0.0;
};

inline double number(std::istream& in) {
    double value;
    if (!(in >> value) || !std::isfinite(value))
        throw std::runtime_error("expected a finite number");
    return value;
}

inline double nonnegative(std::istream& in) {
    const double value = number(in);
    if (value < 0.0) throw std::runtime_error("expected a nonnegative number");
    return value;
}

inline void endOfInput(std::istream& in) {
    in >> std::ws;
    if (!in.eof()) throw std::runtime_error("unexpected trailing input");
}

struct WireKey {
    int die = 0, layer = 0, direction = 0, x = 0, y = 0;
    bool operator<(const WireKey& other) const {
        return std::tie(die, layer, direction, x, y) <
               std::tie(other.die, other.layer, other.direction, other.x, other.y);
    }
};

inline std::string wireKeyText(const WireKey& key) {
    return "die=" + std::to_string(key.die) + " layer=" + std::to_string(key.layer) +
           " direction=" + std::to_string(key.direction) + " x=" +
           std::to_string(key.x) + " y=" + std::to_string(key.y);
}

inline bool validWireKey(const WireKey& key) {
    return key.die >= 0 && key.layer >= 0 && key.x >= 0 && key.y >= 0 &&
           (key.direction == 0 || key.direction == 1);
}

struct WireState { double demand = 0.0, capacity = 0.0; };
using WireSnapshot = std::map<WireKey, WireState>;
struct WirePatch {
    std::map<WireKey, double> deltas;
    std::size_t rows = 0;
};

// Existing MYGR_DUMP_DEMAND native binary format. The writer omits edges
// with both zero demand and zero capacity; absent keys cannot be inferred.
struct WireDumpRecord {
    std::int16_t layer, x, y;
    std::int8_t die, direction;
    float demand, capacity;
};
static_assert(sizeof(WireDumpRecord) == 16, "wire dump requires 16-byte native records");

inline WireSnapshot readWireResources(std::istream& input) {
    WireSnapshot out;
    WireDumpRecord record{};
    std::size_t row = 0;
    while (true) {
        input.read(reinterpret_cast<char*>(&record), sizeof(record));
        if (input.gcount() == 0 && input.eof()) break;
        ++row;
        if (!input || input.gcount() != static_cast<std::streamsize>(sizeof(record)))
            throw std::runtime_error("truncated wire snapshot record " + std::to_string(row));
        const WireKey key{record.die, record.layer, record.direction, record.x, record.y};
        if (!validWireKey(key) || !std::isfinite(record.demand) || record.demand < 0.0f ||
            !std::isfinite(record.capacity) || record.capacity < 0.0f)
            throw std::runtime_error("invalid wire snapshot record " + std::to_string(row) +
                                     " (" + wireKeyText(key) + ")");
        if (!out.emplace(key, WireState{record.demand, record.capacity}).second)
            throw std::runtime_error("duplicate wire snapshot edge (" + wireKeyText(key) + ")");
    }
    if (out.empty()) throw std::runtime_error("wire snapshot contains no records");
    return out;
}

// Text rows: die route_layer direction x y signed_demand_delta.
inline WirePatch readWirePatch(std::istream& input) {
    WirePatch out;
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        const auto start = line.find_first_not_of(" \t\r");
        if (start == std::string::npos || line[start] == '#') continue;
        std::istringstream row(line);
        WireKey key;
        double delta;
        if (!(row >> key.die >> key.layer >> key.direction >> key.x >> key.y >> delta) ||
            !validWireKey(key) || !std::isfinite(delta))
            throw std::runtime_error("invalid wire patch line " + std::to_string(line_number));
        endOfInput(row);
        double& sum = out.deltas[key];
        sum += delta;
        if (!std::isfinite(sum))
            throw std::runtime_error("nonfinite merged wire delta (" + wireKeyText(key) + ")");
        ++out.rows;
    }
    return out;
}

struct WireTotals {
    std::size_t edges = 0, overfull_edges = 0;
    long double demand = 0.0L, capacity = 0.0L;
    long double total_overflow = 0.0L, zero_capacity_overflow = 0.0L;
    void add(double use, double cap) {
        ++edges;
        demand += use; capacity += cap;
        const double overflow = std::max(0.0, use - cap);
        total_overflow += overflow;
        overfull_edges += overflow > 0.0;
        if (cap <= 0.001) zero_capacity_overflow += overflow;
    }
};

struct WireSummary {
    WireTotals total;
    std::map<std::tuple<int, int, int>, WireTotals> layers;  // die, physical route layer, direction
};

// Transparent reference calculation, separate from production acceptance:
// merge signed changes on each physical key, then apply its overflow hinge.
inline WireSummary summarizeWireResources(const WireSnapshot& snapshot,
                                          const WirePatch& patch = {}) {
    for (const auto& entry : patch.deltas)
        if (snapshot.find(entry.first) == snapshot.end())
            throw std::runtime_error("wire patch references missing edge (" +
                                     wireKeyText(entry.first) + ")");
    WireSummary out;
    for (const auto& entry : snapshot) {
        const auto change = patch.deltas.find(entry.first);
        const double use = entry.second.demand +
            (change == patch.deltas.end() ? 0.0 : change->second);
        if (!std::isfinite(use) || use < 0.0)
            throw std::runtime_error("wire patch produces negative or nonfinite demand (" +
                                     wireKeyText(entry.first) + ")");
        out.total.add(use, entry.second.capacity);
        out.layers[{entry.first.die, entry.first.layer, entry.first.direction}].add(
            use, entry.second.capacity);
    }
    return out;
}

struct TopologyInput {
    td::TrunkElectricalInput electrical;
    int tile = 0;
};

// Existing MYGR_TD_TRUNK_MODEL_DUMP format; keep old snapshots usable.
inline TopologyInput readTopology(std::istream& in) {
    TopologyInput out;
    int nx = 0, ny = 0, np = 0;
    if (!(in >> nx >> ny >> np >> out.tile) || nx <= 0 || ny <= 0 ||
        np <= 0 || out.tile <= 0)
        throw std::runtime_error("invalid grid, terminal count, or tile");
    auto& e = out.electrical;
    e.horizontal_r = nonnegative(in); e.horizontal_c = nonnegative(in);
    e.vertical_r = nonnegative(in); e.vertical_c = nonnegative(in);
    e.driver_load_price = nonnegative(in);
    for (int i = 0; i < nx; ++i) e.x_um.push_back(number(in));
    for (int i = 0; i < ny; ++i) e.y_um.push_back(number(in));
    for (const auto* axis : {&e.x_um, &e.y_um})
        for (std::size_t i = 1; i < axis->size(); ++i)
            if (!((*axis)[i] > (*axis)[i - 1]))
                throw std::runtime_error("grid centres must increase strictly");
    for (int i = 0; i < np; ++i) {
        td::TrunkElectricalPin pin;
        if (!(in >> pin.at.first >> pin.at.second) || pin.at.first < 0 ||
            pin.at.first >= nx || pin.at.second < 0 || pin.at.second >= ny)
            throw std::runtime_error("terminal outside the saved grid");
        pin.cap_ff = nonnegative(in); pin.weight = nonnegative(in);
        e.pins.push_back(pin);
    }
    endOfInput(in);
    return out;
}

inline Tree topologyTree(const td::TrunkTopology& topology,
                         const td::TrunkElectricalInput& input,
                         std::pair<int, int> driver) {
    const int n = static_cast<int>(topology.nodes.size());
    std::map<std::pair<int, int>, int> ids;
    for (int v = 0; v < n; ++v)
        if (!ids.emplace(topology.nodes[v], v).second)
            throw std::runtime_error("duplicate topology coordinate");
    if (!ids.count(driver) || topology.edges.size() + 1 != topology.nodes.size())
        throw std::runtime_error("candidate is not a spanning tree");
    std::vector<std::vector<int>> adjacency(n);
    for (auto [a, b] : topology.edges) {
        if (a < 0 || a >= n || b < 0 || b >= n || a == b)
            throw std::runtime_error("invalid topology edge");
        adjacency[a].push_back(b); adjacency[b].push_back(a);
    }
    const int root = ids.at(driver);
    std::vector<int> order{root}, parent(n, -2), mapped(n, -1);
    parent[root] = -1;
    for (std::size_t i = 0; i < order.size(); ++i)
        for (int v : adjacency[order[i]]) if (parent[v] == -2) {
            parent[v] = order[i]; order.push_back(v);
        }
    if (order.size() != topology.nodes.size())
        throw std::runtime_error("disconnected candidate");
    Tree out;
    out.driver_load_price = input.driver_load_price;
    for (int v : order) {
        mapped[v] = static_cast<int>(out.rc.nodes.size());
        timing::RcNode node;
        const auto [x, y] = topology.nodes[v];
        node.at = {0, x, y};
        out.x_um.push_back(input.x_um.at(x));
        out.y_um.push_back(input.y_um.at(y));
        if (v != root) {
            node.parent = mapped[parent[v]];
            const auto [px, py] = topology.nodes[parent[v]];
            const double dx = std::fabs(input.x_um[x] - input.x_um[px]);
            const double dy = std::fabs(input.y_um[y] - input.y_um[py]);
            node.r_ohm = dx * input.horizontal_r + dy * input.vertical_r;
            node.c_ff = dx * input.horizontal_c + dy * input.vertical_c;
            out.wire_um += dx + dy;
        }
        out.rc.nodes.push_back(node);
    }
    // A virtual zero-cap driver keeps coincident load terminals distinct.
    out.rc.driver_pin = 0;
    out.rc.pin_node.push_back(0); out.weights.push_back(0.0);
    out.pin_names.push_back("driver");
    for (std::size_t p = 0; p < input.pins.size(); ++p) {
        const auto& pin = input.pins[p];
        const int v = mapped.at(ids.at(pin.at));
        out.rc.nodes[v].pin_c_ff += pin.cap_ff;
        out.rc.pin_node.push_back(v); out.weights.push_back(pin.weight);
        out.pin_names.push_back("terminal_" + std::to_string(p));
    }
    timing::updateRcTiming(out.rc);
    return out;
}

// Existing MYGR_RC_DUMP_NETS format. Recompute from saved R/C rather than
// trusting the rounded, recorded Elmore column. Parent-before-child is the
// production RouteRcTree contract, and is required before invoking its kernel.
inline Tree readRcDump(std::istream& in) {
    Tree out;
    std::string line;
    bool pins_started = false;
    while (std::getline(in, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        std::istringstream row(line);
        char tag; int id;
        if (!(row >> tag >> id)) throw std::runtime_error("invalid RC dump row");
        if (tag == 'N') {
            if (pins_started || id != static_cast<int>(out.rc.nodes.size()))
                throw std::runtime_error("RC node rows must be consecutive");
            timing::RcNode node;
            int kind;
            if (!(row >> node.at.layer) || node.at.layer < 0)
                throw std::runtime_error("invalid RC layer");
            out.x_um.push_back(number(row)); out.y_um.push_back(number(row));
            if (!(row >> node.parent >> kind) || kind < 0 || kind > 3 ||
                (id == 0 ? node.parent != -1 : node.parent < 0 || node.parent >= id))
                throw std::runtime_error("invalid RC parent or segment kind");
            node.kind = static_cast<timing::SegmentKind>(kind);
            node.r_ohm = nonnegative(row); node.c_ff = nonnegative(row);
            node.pin_c_ff = nonnegative(row);
            out.recorded_elmore.push_back(nonnegative(row));
            if (id == 0 && (node.r_ohm != 0.0 || node.c_ff != 0.0))
                throw std::runtime_error("root cannot have an incoming RC edge");
            if (id > 0 && node.at.layer == out.rc.nodes[node.parent].at.layer)
                out.wire_um += std::fabs(out.x_um[id] - out.x_um[node.parent]) +
                               std::fabs(out.y_um[id] - out.y_um[node.parent]);
            out.rc.nodes.push_back(node);
        } else if (tag == 'P') {
            pins_started = true;
            int node; std::string name;
            if (!(row >> node >> name) || id != static_cast<int>(out.rc.pin_node.size()) ||
                node < 0 || node >= static_cast<int>(out.rc.nodes.size()))
                throw std::runtime_error("invalid RC terminal mapping");
            // Production db order is drivers first, so P 0 is the driver.
            if (id == 0 && node != 0)
                throw std::runtime_error("driver terminal must map to root");
            out.rc.pin_node.push_back(node); out.pin_names.push_back(name);
            out.weights.push_back(id == 0 ? 0.0 : 1.0);
        } else throw std::runtime_error("unknown RC dump row");
        endOfInput(row);
    }
    if (out.rc.nodes.empty() || out.rc.pin_node.empty())
        throw std::runtime_error("RC dump needs nodes and terminals");
    out.rc.driver_pin = 0;
    timing::updateRcTiming(out.rc);
    return out;
}

// Guide replay is a same-die, fixed-pin-GCell model. It follows GuideProcessor
// interval preparation/bridges, splitting and incremental guide-node search;
// pin-shape expansion and FlexDR are outside it. The electrical root remains P 0;
// the guide search starts at the first pin in the supplied order.
using GuidePoint = std::array<int, 3>;  // zero-based metal layer, x, y
using GuideEdge = std::pair<GuidePoint, GuidePoint>;
using GuideEdges = std::set<GuideEdge>;
using GuideCells = std::set<GuidePoint>;
inline GuideEdge guideEdge(GuidePoint a, GuidePoint b) {
    return a < b ? GuideEdge{a, b} : GuideEdge{b, a};
}
struct SavedGuideBox { int layer, xl, yl, xh, yh; };
struct SavedGuideSegment { GuidePoint a, b; };  // coordinates in DBU

inline int metalLayer(std::string name) {
    if (!name.empty() && name.back() == ']') name.pop_back();
    if (name.compare(0, 5, "metal") != 0)
        throw std::runtime_error("guide replay expects metalN layer names");
    std::istringstream in(name.substr(5)); int metal;
    if (!(in >> metal) || metal <= 0) throw std::runtime_error("invalid metal name");
    endOfInput(in); return metal - 1;
}

inline std::vector<std::string> savedNetRows(std::istream& in, const std::string& net) {
    std::vector<std::string> out; std::string line; bool found = false, opened = false;
    while (std::getline(in, line)) {
        const auto lo = line.find_first_not_of(" \t\r");
        if (lo == std::string::npos) continue;
        const auto hi = line.find_last_not_of(" \t\r"); line = line.substr(lo, hi - lo + 1);
        if (!found) { found = line == net; continue; }
        if (!opened) {
            if (line != "(") throw std::runtime_error("invalid saved net block");
            opened = true; continue;
        }
        if (line == ")") return out;
        out.push_back(line);
    }
    throw std::runtime_error("net block not found or unterminated: " + net);
}

inline std::vector<SavedGuideBox> readGuideBoxes(std::istream& in, const std::string& net) {
    std::vector<SavedGuideBox> out;
    for (const auto& line : savedNetRows(in, net)) {
        std::istringstream row(line); SavedGuideBox b; std::string layer;
        if (!(row >> b.xl >> b.yl >> b.xh >> b.yh >> layer) || b.xl >= b.xh || b.yl >= b.yh)
            throw std::runtime_error("invalid guide box");
        b.layer = metalLayer(layer); endOfInput(row); out.push_back(b);
    }
    if (out.empty()) throw std::runtime_error("empty guide block");
    return out;
}

inline std::vector<SavedGuideSegment> readGuideSegments(std::istream& in, const std::string& net) {
    std::vector<SavedGuideSegment> out;
    for (const auto& line : savedNetRows(in, net)) {
        std::istringstream row(line); SavedGuideSegment s; std::string a, b;
        if (!(row >> s.a[1] >> s.a[2] >> a >> s.b[1] >> s.b[2] >> b))
            throw std::runtime_error("invalid native segment");
        s.a[0] = metalLayer(a); s.b[0] = metalLayer(b); endOfInput(row); out.push_back(s);
    }
    return out;
}

struct GuideGrid {
    int step_x = 0, step_y = 0, origin_x = 0, origin_y = 0;
    int count_x = 0, count_y = 0;  // Zero only for an inferred, unbounded grid.
    GuidePoint at(GuidePoint dbu) const {
        for (int k = 1; k < 3; ++k) {
            const int step = k == 1 ? step_x : step_y;
            const int origin = k == 1 ? origin_x : origin_y;
            const int count = k == 1 ? count_x : count_y;
            if (step <= 0) throw std::runtime_error("guide grid step must be positive");
            const long long v = static_cast<long long>(dbu[k]) - origin - step / 2;
            if (v < 0 || v % step != 0) throw std::runtime_error("point is not a saved GCell centre");
            if (count > 0 && v / step >= count)
                throw std::runtime_error("point is outside the explicit guide grid");
            dbu[k] = v / step;
        }
        return dbu;
    }
    std::pair<int, int> coveredRange(int lo, int hi, bool horizontal) const {
        const int step = horizontal ? step_x : step_y;
        const int origin = horizontal ? origin_x : origin_y;
        const int count = horizontal ? count_x : count_y;
        if (step <= 0 || lo >= hi)
            throw std::runtime_error("invalid guide grid or box range");
        if (lo < origin) throw std::runtime_error("guide starts before the grid origin");
        long long first = (static_cast<long long>(lo) - origin) / step;
        long long last = (static_cast<long long>(hi) - 1 - origin) / step;
        // OpenROAD's final GCell reaches the die edge, while exported native
        // route centres retain the nominal tile pitch. Saturate the box's
        // upper cell index to that explicitly supplied final GCell.
        if (count > 0) {
            if (first >= count) throw std::runtime_error("guide starts outside the explicit grid");
            last = std::min(last, static_cast<long long>(count - 1));
        }
        return {static_cast<int>(first), static_cast<int>(last + 1)};
    }
};

inline GuideGrid explicitGuideGrid(int x0, int y0, int dx, int dy, int nx, int ny) {
    if (dx <= 0 || dy <= 0 || nx <= 0 || ny <= 0)
        throw std::runtime_error("--grid needs positive dx dy nx ny");
    return {dx, dy, x0, y0, nx, ny};
}

inline GuideGrid inferGuideGrid(const std::vector<SavedGuideBox>& boxes) {
    std::set<int> x, y;
    for (const auto& b : boxes) { x.insert(b.xl); x.insert(b.xh); y.insert(b.yl); y.insert(b.yh); }
    auto spacing = [](const std::set<int>& values) {
        int step = 0; for (auto it = std::next(values.begin()); it != values.end(); ++it)
            step = std::gcd(step, *it - *std::prev(it));
        if (step <= 0) throw std::runtime_error("cannot infer a uniform guide grid");
        return step;
    };
    GuideGrid g; g.step_x = spacing(x); g.step_y = spacing(y);
    // Compatibility is limited to regular whole-GCell rectangles. Clipped die
    // edges can refine the boundary GCD by an arbitrary odd factor; that GCD
    // is not a physical grid unless a one-cell rectangle witnesses each step.
    const bool unit_x = std::any_of(boxes.begin(), boxes.end(), [&](const auto& b) { return b.xh - b.xl == g.step_x; });
    const bool unit_y = std::any_of(boxes.begin(), boxes.end(), [&](const auto& b) { return b.yh - b.yl == g.step_y; });
    if (!unit_x || !unit_y)
        throw std::runtime_error("guide boundaries do not identify a regular GCell grid (possibly clipped die edges); pass --grid x0 y0 dx dy nx ny from the routing grid");
    g.origin_x = (*x.begin() % g.step_x + g.step_x) % g.step_x;
    g.origin_y = (*y.begin() % g.step_y + g.step_y) % g.step_y;
    return g;
}

inline GuideCells coveredGuideCells(const std::vector<SavedGuideBox>& boxes, const GuideGrid& g) {
    GuideCells cells;
    for (const auto& b : boxes) {
        const auto xs = g.coveredRange(b.xl, b.xh, true), ys = g.coveredRange(b.yl, b.yh, false);
        for (int x = xs.first; x < xs.second; ++x)
            for (int y = ys.first; y < ys.second; ++y)
                cells.insert({b.layer, x, y});
    }
    return cells;
}

inline void addGuideLine(GuideEdges& edges, GuidePoint a, const GuidePoint& b) {
    int axis = -1;
    for (int k = 0; k < 3; ++k) if (a[k] != b[k]) {
        if (axis >= 0) throw std::runtime_error("nonrectilinear guide segment");
        axis = k;
    }
    if (axis < 0) return;
    const int step = b[axis] > a[axis] ? 1 : -1;
    while (a != b) { const auto old = a; a[axis] += step; edges.insert(guideEdge(old, a)); }
}

inline GuideEdges nativeGuideEdges(const std::vector<SavedGuideSegment>& segments, const GuideGrid& g) {
    GuideEdges out;
    for (const auto& s : segments) addGuideLine(out, g.at(s.a), g.at(s.b));
    return out;
}

inline GuideCells guideEdgeCells(const GuideEdges& edges) {
    GuideCells out; for (const auto& e : edges) { out.insert(e.first); out.insert(e.second); }
    return out;
}

inline GuideEdges guideCoverageEdges(const GuideCells& cells, int die_layers) {
    GuideEdges out;
    for (const auto& p : cells) {
        auto q = p; ++q[(p[0] % 2 == 0) ? 1 : 2];
        if (p[0] > 0 && cells.count(q)) out.insert(guideEdge(p, q));
        q = p; ++q[0];
        if ((p[0] + 1) % die_layers != 0 && cells.count(q)) out.insert(guideEdge(p, q));
    }
    return out;
}

struct GuideGraphStats { int points = 0, edges = 0, components = 0, cycles = 0; };
inline GuideGraphStats guideGraphStats(const GuideEdges& edges, const GuideCells& cells) {
    std::map<GuidePoint, int> id; for (const auto& p : cells) id.emplace(p, id.size());
    std::vector<int> parent(cells.size()); std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](int v) { while (v != parent[v]) { parent[v] = parent[parent[v]]; v = parent[v]; } return v; };
    int components = cells.size();
    for (const auto& e : edges) {
        const int a = find(id.at(e.first)), b = find(id.at(e.second));
        if (a != b) { parent[a] = b; --components; }
    }
    return {int(cells.size()), int(edges.size()), components, int(edges.size()) - int(cells.size()) + components};
}

inline timing::RcTechnology readGuideTechnology(std::istream& in, int die_layers) {
    timing::RcTechnology tech; std::string line;
    while (std::getline(in, line)) {
        std::istringstream row(line); std::string cmd, object, find, name, scene;
        double r, c;
        if (!(row >> cmd >> object >> find >> name >> scene >> r >> c) ||
            cmd != "est::set_layer_rc_cmd" || find != "findLayer") continue;
        if (name.compare(0, 5, "metal") == 0) {
            const int l = metalLayer(name);
            if (int(tech.layers.size()) <= l) tech.layers.resize(l + 1);
            tech.layers[l] = {r * 1e-6, c * 1e9, l / die_layers};
        } else if (name.compare(0, 3, "via") == 0) {
            const int l = std::stoi(name.substr(3)) - 1;
            if (int(tech.via_r_ohm.size()) <= l) { tech.via_r_ohm.resize(l + 1); tech.via_c_ff.resize(l + 1); }
            tech.via_r_ohm[l] = r; tech.via_c_ff[l] = c * 1e15;
        }
    }
    if (tech.layers.empty()) throw std::runtime_error("calibration has no metal RC");
    return tech;
}

inline std::vector<timing::RcPin> guidePins(const Tree& saved, const GuideGrid& g, double dbu_per_um) {
    std::vector<int> shared(saved.rc.nodes.size(), 0);
    for (int v : saved.rc.pin_node) ++shared[v];
    std::vector<timing::RcPin> pins;
    for (std::size_t i = 0; i < saved.rc.pin_node.size(); ++i) {
        const int v = saved.rc.pin_node[i];
        const auto p = g.at({saved.rc.nodes[v].at.layer,
            int(std::llround(saved.x_um[v] * dbu_per_um)), int(std::llround(saved.y_um[v] * dbu_per_um))});
        pins.push_back({{p[0], p[1], p[2]}, saved.rc.nodes[v].pin_c_ff / shared[v], i == 0});
    }
    return pins;
}

// RC dumps put the electrical driver first; GuideProcessor starts from the
// first ITerm (then BTerms), which can be a different pin. An offline caller
// can supply that actual ODB order, one complete pin name per line.
inline std::vector<int> readGuidePinOrder(std::istream& in,
                                         const std::vector<std::string>& pin_names) {
    std::map<std::string, int> index;
    for (int i = 0; i < int(pin_names.size()); ++i)
        if (!index.emplace(pin_names[i], i).second) throw std::runtime_error("duplicate RC pin name");
    std::vector<int> order;
    std::set<int> seen;
    std::string name;
    while (std::getline(in, name)) {
        if (!name.empty() && name.back() == '\r') name.pop_back();
        const auto found = index.find(name);
        if (found == index.end() || !seen.insert(found->second).second)
            throw std::runtime_error("pin order must contain each RC pin name exactly once");
        order.push_back(found->second);
    }
    if (order.size() != pin_names.size()) throw std::runtime_error("pin order does not cover all RC pins");
    return order;
}

inline Tree physicalGuideRcTree(const GuideEdges& edges, const timing::RcTechnology& tech,
                                 const std::vector<timing::RcPin>& pins, const Tree& saved) {
    std::vector<timing::RouteSegment> segments;
    for (const auto& e : edges) {
        const auto& a = e.first; const auto& b = e.second;
        segments.push_back({{a[0], a[1], a[2]}, {b[0], b[1], b[2]},
            a[0] == b[0] ? timing::SegmentKind::Wire : timing::SegmentKind::Via});
    }
    Tree out; const auto status = timing::buildRouteRcTree(tech, segments, pins, out.rc, false);
    if (status != timing::RcTreeStatus::Ok) throw std::runtime_error("guide RC image is not a connected tree: status " + std::to_string(int(status)));
    out.pin_names = saved.pin_names; out.weights = saved.weights; out.driver_load_price = saved.driver_load_price;
    for (std::size_t v = 0; v < out.rc.nodes.size(); ++v) {
        const auto& n = out.rc.nodes[v]; out.x_um.push_back(tech.x_center_um[n.at.x]); out.y_um.push_back(tech.y_center_um[n.at.y]);
        if (v && n.at.layer == out.rc.nodes[n.parent].at.layer)
            out.wire_um += std::fabs(out.x_um[v] - out.x_um[n.parent]) + std::fabs(out.y_um[v] - out.y_um[n.parent]);
    }
    return out;
}

inline Tree guideRcTree(const GuideEdges& edges, timing::RcTechnology tech,
                         const GuideGrid& g, double dbu_per_um,
                         const std::vector<timing::RcPin>& pins, const Tree& saved) {
    int nx = 0, ny = 0;
    for (const auto& e : edges) for (const auto& p : {e.first, e.second}) {
        nx = std::max(nx, p[1] + 1); ny = std::max(ny, p[2] + 1);
    }
    for (int x = 0; x < nx; ++x) tech.x_center_um.push_back((g.origin_x + (x + 0.5) * g.step_x) / dbu_per_um);
    for (int y = 0; y < ny; ++y) tech.y_center_um.push_back((g.origin_y + (y + 0.5) * g.step_y) / dbu_per_um);
    return physicalGuideRcTree(edges, tech, pins, saved);
}

// Mirrors GuideProcessor's split-node search with fixed pin GCells, default
// pin feedthrough and access-only metal1. It excludes prep's bridge/patch
// insertion and commit's pin-shape clipping; these are reported separately.
inline GuideEdges retainedGuideTree(const GuideCells& cells,
                                     const std::vector<timing::RcPin>& pins,
                                     int die_layers, bool allow_pin_feedthrough = true) {
    struct Rect { GuidePoint a, b; };
    std::map<std::pair<int, int>, std::set<int>> tracks;
    std::set<GuidePoint> pin_points;
    for (const auto& pin : pins) pin_points.insert({pin.node.layer, pin.node.x, pin.node.y});
    for (const auto& p : cells) tracks[{p[0], p[p[0] % 2 == 0 ? 2 : 1]}].insert(p[p[0] % 2 == 0 ? 1 : 2]);
    std::vector<Rect> rects;
    for (const auto& [key, positions] : tracks) {
        const int l = key.first, fixed = key.second, axis = l % 2 == 0 ? 1 : 2;
        auto at = [&](int v) { GuidePoint p{l, fixed, fixed}; p[axis] = v; return p; };
        for (auto lo = positions.begin(); lo != positions.end();) {
            auto hi = lo; while (std::next(hi) != positions.end() && *std::next(hi) == *hi + 1) ++hi;
            std::set<int> cuts{*lo, *hi};
            for (auto it = lo;; ++it) {
                auto p = at(*it), lower = p, upper = p; --lower[0]; ++upper[0];
                if (l == 0 || pin_points.count(p) ||
                    (l % die_layers != 0 && cells.count(lower)) ||
                    ((l + 1) % die_layers != 0 && cells.count(upper))) cuts.insert(*it);
                if (it == hi) break;
            }
            auto previous = cuts.begin(); rects.push_back({at(*previous), at(*previous)});
            for (auto cut = std::next(previous); cut != cuts.end(); ++cut) {
                rects.push_back({at(*cut), at(*cut)});
                if (l != 0) rects.push_back({at(*previous), at(*cut)});
                previous = cut;
            }
            lo = std::next(hi);
        }
    }
    const int ng = rects.size(), n = ng + pins.size();
    std::map<GuidePoint, std::vector<int>> at;
    for (int i = 0; i < ng; ++i) { at[rects[i].a].push_back(i); if (rects[i].b != rects[i].a) at[rects[i].b].push_back(i); }
    for (std::size_t p = 0; p < pins.size(); ++p) at[{pins[p].node.layer, pins[p].node.x, pins[p].node.y}].push_back(ng + p);
    std::vector<std::vector<int>> adjacency(n);
    auto connect = [&](int a, int b) {
        if (a < ng && b < ng) { adjacency[a].push_back(b); adjacency[b].push_back(a); }
        else if ((a < ng) != (b < ng)) {
            const int pin = std::max(a, b), guide = std::min(a, b);
            if (allow_pin_feedthrough) {
                adjacency[pin].push_back(guide); adjacency[guide].push_back(pin);
            } else (pin == ng ? adjacency[pin] : adjacency[guide]).push_back(pin == ng ? guide : pin);
        }
    };
    for (const auto& [p, ids] : at) {
        for (std::size_t i = 0; i < ids.size(); ++i) for (std::size_t j = i + 1; j < ids.size(); ++j)
            if (p[0] > 0 || ids[i] >= ng || ids[j] >= ng) connect(ids[i], ids[j]);
        auto upper = p; ++upper[0]; const auto found = at.find(upper);
        if ((p[0] + 1) % die_layers != 0 && found != at.end())
            for (int a : ids) for (int b : found->second) if (a < ng && b < ng) connect(a, b);
    }
    struct Wave {
        int node, parent, cost;
        bool operator<(const Wave& b) const { return cost != b.cost ? cost > b.cost : node > b.node; }
    };
    std::vector<char> kept(n, false), visited(n, false); std::vector<int> previous(n, -1);
    for (std::size_t iteration = 0; iteration + 1 < pins.size(); ++iteration) {
        std::priority_queue<Wave> queue;
        if (!kept[ng]) queue.push({ng, -1, 0});
        else for (int i = 0; i < n; ++i) if (kept[i]) queue.push({i, previous[i], allow_pin_feedthrough && i >= ng ? 2 : 0});
        visited = kept; int target = -1;
        while (!queue.empty()) {
            const auto w = queue.top(); queue.pop();
            if (!kept[w.node] && visited[w.node]) continue;
            if (w.node > ng && !visited[w.node]) { visited[w.node] = true; previous[w.node] = w.parent; target = w.node; break; }
            visited[w.node] = true; previous[w.node] = w.parent;
            for (int v : adjacency[w.node]) if (!visited[v]) {
                int cost = 1;
                if (v < ng) cost += std::abs(rects[v].a[1] - rects[v].b[1]) + std::abs(rects[v].a[2] - rects[v].b[2]);
                queue.push({v, w.node, w.cost + cost});
            }
        }
        if (target < 0) throw std::runtime_error("fixed pin guide preprocessing disconnected; real bridge/patch required");
        while (target >= 0 && !kept[target]) { kept[target] = true; target = previous[target]; }
    }
    GuideEdges out;
    for (int i = 0; i < n; ++i) if (kept[i]) {
        if (i < ng) addGuideLine(out, rects[i].a, rects[i].b);
        const int p = previous[i]; if (p < 0 || p >= ng || i >= ng) continue;
        for (const auto& a : {rects[i].a, rects[i].b}) for (const auto& b : {rects[p].a, rects[p].b})
            if (a[1] == b[1] && a[2] == b[2] && std::abs(a[0] - b[0]) == 1) out.insert(guideEdge(a, b));
    }
    // clipGuides drops pinless hanging ends. Pruning those ends also avoids
    // charging capacitance on a selected interval's unused opposite tail.
    std::map<GuidePoint, std::set<GuidePoint>> neighbors;
    for (const auto& e : out) { neighbors[e.first].insert(e.second); neighbors[e.second].insert(e.first); }
    std::vector<GuidePoint> leaves;
    for (const auto& [p, adjacent] : neighbors) if (adjacent.size() == 1 && !pin_points.count(p)) leaves.push_back(p);
    while (!leaves.empty()) {
        const auto p = leaves.back(); leaves.pop_back();
        if (neighbors[p].size() != 1) continue;
        const auto q = *neighbors[p].begin(); out.erase(guideEdge(p, q)); neighbors[p].clear(); neighbors[q].erase(p);
        if (neighbors[q].size() == 1 && !pin_points.count(q)) leaves.push_back(q);
    }
    return out;
}

inline GuideCells preparedGuideCells(const GuideCells& cells,
                                    int first_layer = 0, int last_layer = -1) {
    std::vector<timing::DrtGuideBox> boxes; boxes.reserve(cells.size());
    for (const auto& p : cells) boxes.push_back({2 * (p[0] + 1), p[1], p[2], p[1], p[2]});
    const auto intervals = timing::prepareDrtGuideIntervals(
        boxes, 2 * (first_layer + 1),
        last_layer < 0 ? -1 : 2 * (last_layer + 1));
    GuideCells out;
    for (const auto& [layer, tracks] : intervals) for (const auto& [track, spans] : tracks)
        for (const auto& span : spans.iv) for (int along = span.first; along <= span.second; ++along)
            out.insert({layer / 2 - 1, timing::drt_guide_detail::isH(layer) ? along : track,
                        timing::drt_guide_detail::isH(layer) ? track : along});
    return out;
}

struct GuideGridSegment { GuidePoint a, b; };
struct GuideRefinementInput {
    std::vector<GuideGridSegment> segments;  // Mutable route-slot geometry only.
    GuideEdges fixed_edges;                // Committed pin stubs remain fixed.
    timing::RcTechnology technology;       // Actual, possibly nonuniform centres.
    std::vector<timing::RcPin> pins;
    std::vector<int> pin_search_order;       // ITerm then BTerm order; RC still uses pins' driver flag.
    Tree electrical;                       // Names, weights and driver load price.
    int die_layers = 10;
    double timing_um_per_ps = 0.0;
};

struct GuideRefinementCandidate {
    int segment_index = -1, target_layer = -1;
    int removed_connections = 0, remaining_extra_connections = 0;
    std::vector<GuideGridSegment> segments;
    double timing_delta_ps = 0.0, nontiming_delta_um = 0.0, objective_delta_um = 0.0;
    Tree native_tree, preprocessed_tree;
    int track_shift = 0;  // Perpendicular GCell offset; zero for a layer change.
    GuideGridSegment source_span{};
};

struct GuideRefinementResult {
    bool supported = false;
    int attempted = 0, connected_acyclic = 0, rc_evaluated = 0, resource_evaluated = 0;
    int extra_connections = 0;
    int joint_candidates = 0;   // joint min-cut candidates proposed (todo F3)
    std::vector<std::string> joint_log;  // MYGR_PROBE_JOINT diagnostics
    bool best_joint = false;    // the winner is a joint candidate
    Tree native_tree, preprocessed_tree;
    GuideRefinementCandidate best;
};

// A route-slot span can contain a branch or a fixed pin attachment in its
// interior. Keep those vertices on the original route when moving a span.
// The source index remains the caller's route-slot segment index.
inline std::vector<std::pair<GuideGridSegment, int>> guideRefinementSpans(
    const GuideRefinementInput& input, const GuideEdges& native) {
    std::map<GuidePoint, int> degree;
    for (const auto& e : native) { ++degree[e.first]; ++degree[e.second]; }
    std::set<GuidePoint> anchors;
    for (const auto& [p, d] : degree) if (d != 2) anchors.insert(p);
    for (const auto& pin : input.pins)
        anchors.insert({pin.node.layer, pin.node.x, pin.node.y});
    for (const auto& e : input.fixed_edges) { anchors.insert(e.first); anchors.insert(e.second); }
    std::vector<std::pair<GuideGridSegment, int>> out;
    for (int i = 0; i < int(input.segments.size()); ++i) {
        const auto& s = input.segments[i];
        if (s.a == s.b) continue;
        if (s.a[0] != s.b[0]) { out.push_back({s, i}); continue; }
        const int axis = s.a[1] != s.b[1] ? 1 : 2;
        const int step = s.b[axis] > s.a[axis] ? 1 : -1;
        auto start = s.a, at = s.a;
        while (at != s.b) {
            at[axis] += step;
            if (at == s.b || anchors.count(at)) {
                out.push_back({{start, at}, i}); start = at;
            }
        }
    }
    return out;
}

// R1.11 (runtime plan): the pure prefix of chooseGuideLayerRefinement, split out so the
// stage can run it for all nets in one omp loop. It reads ONLY `input` (const) and pure
// helpers (guideEdgeCells/preparedGuideCells/guideCoverageEdges/retainedGuideTree/
// physicalGuideRcTree/timingLossPs; the same ones the omp regions below already call
// concurrently). `done` = the original function returned here (result is final).
struct GuideRefinementPrefix {
    bool done = false;
    GuideRefinementResult result;
    GuideEdges native, added;
    GuideCells prepared;
    std::vector<timing::RcPin> search_pins;
    int die = -1, first_guide_layer = 0, last_guide_layer = -1;
    double before = 0.0, native_loss = 0.0;
};
inline GuideRefinementPrefix guideRefinementPrefix(const GuideRefinementInput& input) {
    GuideRefinementPrefix P; GuideRefinementResult& result = P.result;
    P.done = true;  // every early return below is final
    if (input.segments.empty() || input.pins.size() < 2 || input.die_layers <= 0 ||
        !(input.timing_um_per_ps > 0.0)) return P;
    GuideEdges& native = P.native; native = input.fixed_edges;
    for (const auto& s : input.segments) addGuideLine(native, s.a, s.b);
    const auto cells = guideEdgeCells(native);
    const auto graph = guideGraphStats(native, cells);
    if (graph.components != 1 || graph.cycles != 0) return P;
    int& die = P.die;
    for (const auto& p : cells) {
        if (p[0] < 0 || p[0] >= int(input.technology.layers.size())) return P;
        const int d = input.technology.layers[p[0]].die;
        if (die >= 0 && die != d) return P;  // HBT-connected multi-die trees need a paired guide model.
        die = d;
    }
    int& first_guide_layer = P.first_guide_layer; int& last_guide_layer = P.last_guide_layer;
    first_guide_layer = int(input.technology.layers.size());
    for (int layer = 0; layer < int(input.technology.layers.size()); ++layer)
        if (input.technology.layers[layer].die == die) {
            first_guide_layer = std::min(first_guide_layer, layer);
            last_guide_layer = layer;
        }
    P.prepared = preparedGuideCells(cells, first_guide_layer, last_guide_layer);
    const auto& prepared = P.prepared;
    const auto closure = guideCoverageEdges(prepared, input.die_layers);
    GuideEdges& added = P.added;
    for (const auto& e : closure) if (!native.count(e)) added.insert(e);
    result.extra_connections = added.size();
    if (added.empty()) { result.supported = true; return P; }
    auto& search_pins = P.search_pins; search_pins = input.pins;
    if (!input.pin_search_order.empty()) {
        if (input.pin_search_order.size() != input.pins.size()) return P;
        std::set<int> seen;
        for (std::size_t k = 0; k < input.pins.size(); ++k) {
            const int p = input.pin_search_order[k];
            if (p < 0 || p >= int(input.pins.size()) || !seen.insert(p).second) return P;
            search_pins[k] = input.pins[p];
        }
    }
    try {
        result.native_tree = physicalGuideRcTree(native, input.technology, input.pins, input.electrical);
        result.preprocessed_tree = physicalGuideRcTree(
            retainedGuideTree(prepared, search_pins, input.die_layers),
            input.technology, input.pins, input.electrical);
    } catch (const std::runtime_error&) { return P; }
    result.supported = true;
    P.before = timing::timingLossPs(result.preprocessed_tree.rc, input.electrical.weights, 0.0) +
        input.electrical.driver_load_price * timing::totalCapFf(result.preprocessed_tree.rc);
    P.native_loss = timing::timingLossPs(result.native_tree.rc, input.electrical.weights, 0.0) +
        input.electrical.driver_load_price * timing::totalCapFf(result.native_tree.rc);
    P.done = false;
    return P;
}

// Production supplies the common physical delta and an endpoint-loss response
// on the two predicted RC trees. The physical callback reads a fixed resource
// background; the endpoint callback restores its timer/RC background. They
// commute, so each retains candidate order across the pure parallel stages.
// Offline replay can retain explicitly labelled frozen weighted Elmore.
// Publication stays with caller.
// R1.11 (runtime plan): `pre` (optional) is guideRefinementPrefix(input) computed earlier for
// exactly this input; it is consumed (moved from). Without it the prefix runs here (old path).
template<class NonTimingDelta>
inline GuideRefinementResult chooseGuideLayerRefinement(
    const GuideRefinementInput& input, NonTimingDelta&& nontiming_delta,
    const std::function<double(const timing::RouteRcTree&,
                               const timing::RouteRcTree&)>& endpoint_delta = {},
    GuideRefinementPrefix* pre = nullptr) {
    GuideRefinementPrefix local;
    if (pre == nullptr) { local = guideRefinementPrefix(input); pre = &local; }
    GuideRefinementResult result = std::move(pre->result);
    if (pre->done) return result;
    const GuideEdges& native = pre->native; const GuideEdges& added = pre->added;
    const GuideCells& prepared = pre->prepared;
    const std::vector<timing::RcPin>& search_pins = pre->search_pins;
    const int die = pre->die, first_guide_layer = pre->first_guide_layer, last_guide_layer = pre->last_guide_layer;
    const double before = pre->before, native_loss = pre->native_loss;
    const double lost_intent = endpoint_delta
        ? endpoint_delta(result.native_tree.rc, result.preprocessed_tree.rc)
        : before - native_loss;
    if (!std::isfinite(lost_intent) || lost_intent <= 1e-9) return result;
    const auto spans = guideRefinementSpans(input, native);
    std::vector<GuideGridSegment> base;
    for (const auto& span : spans) base.push_back(span.first);
    std::map<GuidePoint, std::vector<int>> at_segment;
    for (std::size_t k = 0; k < base.size(); ++k) {
        const auto& s = base[k];
        if (s.a[0] != s.b[0] || s.a == s.b) continue;
        GuideEdges edge; addGuideLine(edge, s.a, s.b);
        for (const auto& p : guideEdgeCells(edge)) at_segment[p].push_back(k);
    }
    std::set<int> affected;
    for (const auto& e : added) for (const auto& p : {e.first, e.second}) {
        const auto found = at_segment.find(p);
        if (found != at_segment.end()) affected.insert(found->second.begin(), found->second.end());
    }
    const auto routing_layer = [&](int layer) {
        return layer > first_guide_layer && layer <= last_guide_layer &&
            input.technology.layers[layer].die == die;
    };
    int workers = 1;
#ifdef _OPENMP
    workers = std::max(1, std::min(32, omp_get_max_threads()));
#endif
    struct Work {
        int span = -1, layer = -1, track_shift = 0, removed = 0, extra = 0;
        bool joint = false;
        int joint_log = -1;            // index into result.joint_log
        std::vector<int> removed_ids;  // indices into added_list
        std::vector<GuideGridSegment> segments;
        GuideEdges candidate;
        GuideCells prepared;
        Tree prediction;
        bool connected = false, prediction_ok = false;
        double physical = std::numeric_limits<double>::infinity(), after = 0.0;
        std::exception_ptr error;
    };
    const std::vector<GuideEdge> added_list(added.begin(), added.end());
    // Single-span moves that remove at least one DRT-added connection and
    // have a finite physical cost: the library joint candidates draw from.
    struct Move {
        int span, layer, track_shift; double physical; int extra;
        std::vector<int> removed_ids;
        GuideGridSegment moved; std::vector<GuideGridSegment> connectors;
    };
    std::vector<Move> moves;
    std::vector<Work> chunk, pending;
    chunk.reserve(workers);
    // RC stage: retained-tree predictions of the pending candidates (those
    // with a removed connection and a finite physical cost) in one parallel
    // batch of >= workers, then the winner scan in the original candidate
    // order.  Nothing is committed inside this function, so batching across
    // screening chunks leaves every value and the scan order unchanged; it
    // only fills the workers (runtime, todo problem 3).
    const auto rc_flush = [&] {
        const int rc_count = static_cast<int>(pending.size());
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(workers) if(rc_count > 1)
#endif
        for (int j = 0; j < rc_count; ++j) {
            auto& w = pending[j];
            try {
                w.prediction = physicalGuideRcTree(
                    retainedGuideTree(w.prepared, search_pins, input.die_layers),
                    input.technology, input.pins, input.electrical);
                w.after = timing::timingLossPs(w.prediction.rc, input.electrical.weights, 0.0) +
                    input.electrical.driver_load_price * timing::totalCapFf(w.prediction.rc);
                w.prediction_ok = true;
            } catch (const std::runtime_error&) { /* unavailable complete image */ }
              catch (...) { w.error = std::current_exception(); }
        }
        // Neither callback nor the winner is touched by worker threads. Keep
        // strict '<' and the original candidate order, including equal-J ties.
        for (auto& w : pending) {
            if (w.error) std::rethrow_exception(w.error);
            if (!w.prediction_ok) {
                if (w.joint_log >= 0) result.joint_log[w.joint_log] += " rc=unavailable";
                continue;
            }
            ++result.rc_evaluated;
            try {
                const double timing_delta = endpoint_delta
                    ? endpoint_delta(result.preprocessed_tree.rc, w.prediction.rc)
                    : w.after - before;
                const double j = w.physical + input.timing_um_per_ps * timing_delta;
                if (w.joint_log >= 0)
                    result.joint_log[w.joint_log] += " timing_delta_ps=" + std::to_string(timing_delta) +
                        " j_um=" + std::to_string(j) + " best_j_um=" +
                        std::to_string(result.best.segment_index < 0 ? 0.0 : result.best.objective_delta_um);
                if (std::isfinite(j) && j < (result.best.segment_index < 0 ? -1e-9 : result.best.objective_delta_um)) {
                    auto planned = physicalGuideRcTree(w.candidate, input.technology, input.pins, input.electrical);
                    result.best = {spans[w.span].second, w.layer, w.removed, w.extra,
                        std::move(w.segments), timing_delta, w.physical, j,
                        std::move(planned), std::move(w.prediction)};
                    result.best.track_shift = w.track_shift;
                    result.best.source_span = base[w.span];
                    result.best_joint = w.joint;
                }
            } catch (const std::runtime_error&) { /* unavailable complete image */ }
        }
        pending.clear();
    };
    const auto flush = [&] {
        const int count = static_cast<int>(chunk.size());
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(workers) if(count > 1)
#endif
        for (int i = 0; i < count; ++i) {
            auto& w = chunk[i];
            try {
                w.candidate = input.fixed_edges;
                for (const auto& s : w.segments) addGuideLine(w.candidate, s.a, s.b);
                const auto occupied = guideEdgeCells(w.candidate);
                const auto g = guideGraphStats(w.candidate, occupied);
                if (g.components != 1 || g.cycles != 0) continue;
                w.connected = true;
                w.prepared = preparedGuideCells(occupied, first_guide_layer, last_guide_layer);
                const auto allowed = guideCoverageEdges(w.prepared, input.die_layers);
                for (int a = 0; a < int(added_list.size()); ++a)
                    if (!allowed.count(added_list[a])) { ++w.removed; w.removed_ids.push_back(a); }
                if (w.removed)
                    for (const auto& e : allowed) w.extra += !w.candidate.count(e);
            } catch (...) { w.error = std::current_exception(); }
        }
        for (int i = 0; i < count; ++i) {
            auto& w = chunk[i];
            ++result.attempted;
            if (w.error) std::rethrow_exception(w.error);
            result.connected_acyclic += w.connected;
            if (w.joint_log >= 0)
                result.joint_log[w.joint_log] += " connected=" + std::to_string(w.connected) +
                    " removed=" + std::to_string(w.removed) + " extra=" + std::to_string(w.extra);
            if (!w.removed) continue;
            // An unavailable complete physical image never enters expensive
            // guide search. A finite positive cost is not a pruning bound.
            w.physical = nontiming_delta(w.segments);
            ++result.resource_evaluated;
            if (w.joint_log >= 0) result.joint_log[w.joint_log] += " physical_um=" + std::to_string(w.physical);
            if (!w.joint && std::isfinite(w.physical) && w.span >= 0 &&
                w.segments.size() >= base.size())
                moves.push_back({w.span, w.layer, w.track_shift, w.physical, w.extra, w.removed_ids,
                                 w.segments[w.span],
                                 std::vector<GuideGridSegment>(w.segments.begin() + base.size(), w.segments.end())});
            if (std::isfinite(w.physical)) pending.push_back(std::move(w));
        }
        if (int(pending.size()) >= workers) rc_flush();
        chunk.clear();
    };
    const auto consider = [&](int k, int layer, int track_shift,
                              std::vector<GuideGridSegment> segments) {
        Work w; w.span = k; w.layer = layer; w.track_shift = track_shift;
        w.segments = std::move(segments); chunk.push_back(std::move(w));
        if (int(chunk.size()) == workers) flush();
    };
    for (int k : affected) {
        const auto& s = base[k];
        for (int shift : {-2, 2}) {
            const int layer = s.a[0] + shift;
            if (!routing_layer(layer)) continue;
            auto a = s.a, b = s.b; a[0] = b[0] = layer;
            auto segments = base;
            segments[k] = {a, b}; segments.push_back({s.a, a}); segments.push_back({s.b, b});
            consider(k, layer, 0, std::move(segments));
        }
        // Parallel guide tracks one GCell apart can be joined by prep. Move
        // only this anchored span one track, using an adjacent orthogonal
        // routing layer for the two end connections. All wire and via edges
        // enter the same complete RC/resource callbacks as a layer change.
        const int axis = s.a[0] % 2 == 0 ? 1 : 2, perpendicular = 3 - axis;
        if (!routing_layer(s.a[0]) || s.a[axis] == s.b[axis]) continue;
        for (int shift : {-1, 1}) {
            auto a = s.a, b = s.b; a[perpendicular] += shift; b[perpendicular] += shift;
            const int extent = perpendicular == 1 ? int(input.technology.x_center_um.size())
                                                  : int(input.technology.y_center_um.size());
            if (a[perpendicular] < 0 || a[perpendicular] >= extent) continue;
            for (int connector : {s.a[0] - 1, s.a[0] + 1}) {
                if (!routing_layer(connector)) continue;
                auto ca = s.a, cb = s.b, da = a, db = b;
                ca[0] = cb[0] = da[0] = db[0] = connector;
                auto segments = base; segments[k] = {a, b};
                segments.insert(segments.end(), {{s.a, ca}, {ca, da}, {da, a},
                                                 {s.b, cb}, {cb, db}, {db, b}});
                consider(k, s.a[0], shift, std::move(segments));
            }
        }
    }
    flush();
    rc_flush();
    // Joint candidates (todo section 11 F3, approved 10-19): DRT prep joins
    // branches of our tree through contacts (added connections); model I then
    // rebuilds the min-length tree across them and shares one trunk's
    // resistance with another branch's load.  A single-span move cannot help
    // when every contact between two branches must go at once (net1194: a
    // 4-edge cut, every 3-of-4 subset fails).  For the branch points of our
    // tree, in decreasing order of the load that would be shared (the smaller
    // side's sink count), the minimum cut of DRT-added connections between the
    // largest child subtree and the rest of the tree (our edges uncuttable,
    // the branch cell removed) is mapped to the cheapest library move per cut
    // edge; the composed candidate is judged by the same complete J.  One
    // parallel batch of joint candidates per net (<= workers).
    static const bool joint_enabled = [] {
        const char* env = std::getenv("MYGR_GUIDE_JOINT");
        return env != nullptr && std::atoi(env) != 0;
    }();
    if (joint_enabled && !moves.empty()) {
        std::map<GuidePoint, std::vector<GuidePoint>> tree_adj;
        for (const auto& e : native) { tree_adj[e.first].push_back(e.second); tree_adj[e.second].push_back(e.first); }
        GuidePoint root{-1, -1, -1};
        std::multiset<GuidePoint> sink_points;
        for (const auto& pin : input.pins) {
            const GuidePoint p{pin.node.layer, pin.node.x, pin.node.y};
            if (pin.driver) root = p; else sink_points.insert(p);
        }
        if (tree_adj.count(root)) {
            std::map<GuidePoint, GuidePoint> parent;
            std::vector<GuidePoint> order{root};
            parent[root] = root;
            for (std::size_t i = 0; i < order.size(); ++i)
                for (const auto& q : tree_adj[order[i]])
                    if (!parent.count(q)) { parent[q] = order[i]; order.push_back(q); }
            std::map<GuidePoint, int> sinks_below;
            std::map<GuidePoint, std::vector<GuidePoint>> children;
            for (auto it = order.rbegin(); it != order.rend(); ++it) {
                sinks_below[*it] += int(sink_points.count(*it));
                if (*it != root) { sinks_below[parent[*it]] += sinks_below[*it]; children[parent[*it]].push_back(*it); }
            }
            const int total = sinks_below[root];
            std::vector<std::tuple<int, GuidePoint, GuidePoint>> branches;  // shared load, cell, largest child
            for (const auto& [v, kids] : children) {
                int with_sinks = 0; GuidePoint big = kids.front();
                for (const auto& c : kids) {
                    with_sinks += sinks_below[c] > 0;
                    if (sinks_below[c] > sinks_below[big]) big = c;
                }
                if (with_sinks < 2 && v != root) continue;
                const int shared = std::min(sinks_below[big], total - sinks_below[big]);
                if (shared > 0) branches.push_back({shared, v, big});
            }
            std::stable_sort(branches.begin(), branches.end(),
                             [](const auto& a, const auto& b) { return std::get<0>(a) > std::get<0>(b); });
            std::map<GuideEdge, int> added_id;
            for (int a = 0; a < int(added_list.size()); ++a) added_id[added_list[a]] = a;
            std::vector<GuidePoint> cells_all(prepared.begin(), prepared.end());
            for (const auto& p : guideEdgeCells(native)) if (!prepared.count(p)) cells_all.push_back(p);
            std::map<GuidePoint, int> idx;
            for (const auto& p : cells_all) idx.emplace(p, int(idx.size()));
            const int n = int(idx.size());
            struct Arc { int to, cap, rev; };
            int proposed_joint = 0;
            std::set<std::vector<int>> seen_cuts;
            int skip_flow = 0, skip_small = 0, skip_seen = 0, skip_uncovered = 0, skip_onespan = 0;
            int branch_rank = 0;
            for (const auto& [shared, v, big] : branches) {
                if (proposed_joint >= workers) break;
                const bool trace = branch_rank++ < 3;
                auto edge_text = [&](int a) {
                    const auto& e = added_list[a];
                    const bool pa = sink_points.count(e.first) || e.first == root;
                    const bool pb = sink_points.count(e.second) || e.second == root;
                    const bool ga = !tree_adj.count(e.first), gb = !tree_adj.count(e.second);
                    return "(" + std::to_string(e.first[0] + 1) + "," + std::to_string(e.first[1]) + "," + std::to_string(e.first[2]) +
                        ")-(" + std::to_string(e.second[0] + 1) + "," + std::to_string(e.second[1]) + "," + std::to_string(e.second[2]) +
                        ")" + (pa || pb ? "[pin]" : "") + (ga || gb ? "[guide-only]" : "") +
                        (e.first[0] != e.second[0] ? "[via]" : "[planar]");
                };
                // Side A: subtree of `big`; side B: the rest of the tree minus v.
                std::set<GuidePoint> side_a;
                for (std::vector<GuidePoint> st{big}; !st.empty();) {
                    const auto p = st.back(); st.pop_back(); side_a.insert(p);
                    for (const auto& c : children[p]) st.push_back(c);
                }
                const int S = n, T = n + 1;
                std::vector<std::vector<Arc>> g(n + 2);
                auto arc = [&](int a, int b, int cap) {
                    g[a].push_back({b, cap, int(g[b].size())}); g[b].push_back({a, cap, int(g[a].size()) - 1});
                };
                const int inf = 1 << 28;
                for (const auto& e : native) {
                    if (e.first == v || e.second == v) continue;
                    arc(idx[e.first], idx[e.second], inf);
                }
                for (const auto& e : added_list) {
                    if (e.first == v || e.second == v || !idx.count(e.first) || !idx.count(e.second)) continue;
                    arc(idx[e.first], idx[e.second], 1);
                }
                for (const auto& p : order) {
                    if (p == v) continue;
                    if (side_a.count(p)) g[S].push_back({idx[p], inf, -1});
                    else g[idx[p]].push_back({T, inf, -1});
                }
                // Unit-capacity augmenting paths (source/sink arcs uncapped, one-way).
                int flow = 0;
                bool too_big = false;
                while (true) {
                    std::vector<std::pair<int, int>> prev(n + 2, {-1, -1});
                    std::vector<int> queue{S}; prev[S] = {S, -1};
                    for (std::size_t q = 0; q < queue.size() && prev[T].first < 0; ++q)
                        for (int k = 0; k < int(g[queue[q]].size()); ++k) {
                            const auto& a = g[queue[q]][k];
                            if (a.cap > 0 && prev[a.to].first < 0) { prev[a.to] = {queue[q], k}; queue.push_back(a.to); }
                        }
                    if (prev[T].first < 0) break;
                    for (int x = T; x != S; x = prev[x].first) {
                        auto& a = g[prev[x].first][prev[x].second];
                        a.cap -= 1;
                        if (a.rev >= 0) g[x][a.rev].cap += 1;
                    }
                    if (++flow > int(added_list.size())) { too_big = true; break; }
                }
                if (too_big || flow == 0) {
                    ++skip_flow;
                    if (trace) result.joint_log.push_back("trace branch_shared=" + std::to_string(shared) +
                        " skip=flow flow=" + std::to_string(flow) + " too_big=" + std::to_string(too_big));
                    continue;
                }
                std::vector<char> reach(n + 2, 0);
                for (std::vector<int> st{S}; !st.empty();) {
                    const int x = st.back(); st.pop_back();
                    if (reach[x]) continue; reach[x] = 1;
                    for (const auto& a : g[x]) if (a.cap > 0 && !reach[a.to]) st.push_back(a.to);
                }
                std::vector<int> cut;
                for (const auto& e : added_list) {
                    if (e.first == v || e.second == v || !idx.count(e.first) || !idx.count(e.second)) continue;
                    if (reach[idx[e.first]] != reach[idx[e.second]]) cut.push_back(added_id[e]);
                }
                std::sort(cut.begin(), cut.end());
                if (trace) {
                    std::string t = "trace branch_shared=" + std::to_string(shared) + " side_a_sinks=" +
                        std::to_string(sinks_below[big]) + " cut=" + std::to_string(cut.size()) + " edges=";
                    for (int c : cut) {
                        int n_moves = 0;
                        for (const auto& m : moves)
                            n_moves += std::binary_search(m.removed_ids.begin(), m.removed_ids.end(), c);
                        t += edge_text(c) + "{moves=" + std::to_string(n_moves) + "} ";
                    }
                    result.joint_log.push_back(t);
                }
                if (cut.size() < 2) { ++skip_small; continue; }  // one-edge cuts are single moves
                if (!seen_cuts.insert(cut).second) { ++skip_seen; continue; }
                std::map<int, const Move*> by_span;
                bool covered = true;
                for (int c : cut) {
                    bool done = false;
                    for (const auto& [span, m] : by_span)
                        if (std::binary_search(m->removed_ids.begin(), m->removed_ids.end(), c)) { done = true; break; }
                    if (done) continue;
                    const Move* bestm = nullptr;
                    for (const auto& m : moves) {
                        if (by_span.count(m.span)) continue;
                        if (!std::binary_search(m.removed_ids.begin(), m.removed_ids.end(), c)) continue;
                        if (!bestm || m.physical < bestm->physical) bestm = &m;
                    }
                    if (!bestm) { covered = false; break; }
                    by_span[bestm->span] = bestm;
                }
                if (!covered) { ++skip_uncovered; continue; }
                if (by_span.size() < 2) { ++skip_onespan; continue; }
                auto segments = base;
                for (const auto& [span, m] : by_span) segments[span] = m->moved;
                for (const auto& [span, m] : by_span)
                    segments.insert(segments.end(), m->connectors.begin(), m->connectors.end());
                const Move* first = by_span.begin()->second;
                Work w; w.span = first->span; w.layer = first->layer; w.track_shift = first->track_shift;
                w.joint = true; w.segments = std::move(segments);
                w.joint_log = int(result.joint_log.size());
                result.joint_log.push_back("branch_shared=" + std::to_string(shared) + " side_a_sinks=" +
                    std::to_string(sinks_below[big]) + " cut=" + std::to_string(cut.size()) +
                    " moves=" + std::to_string(by_span.size()));
                chunk.push_back(std::move(w));
                ++proposed_joint; ++result.joint_candidates;
            }
            result.joint_log.push_back("branches=" + std::to_string(branches.size()) + " skip_flow=" +
                std::to_string(skip_flow) + " skip_small=" + std::to_string(skip_small) + " skip_seen=" +
                std::to_string(skip_seen) + " skip_uncovered=" + std::to_string(skip_uncovered) +
                " skip_onespan=" + std::to_string(skip_onespan) + " moves_library=" + std::to_string(moves.size()) +
                " added=" + std::to_string(added_list.size()));
            flush();
            rc_flush();
        } else if (joint_enabled) result.joint_log.push_back("root_not_in_tree");
    }
    return result;
}

inline double loss(const Tree& tree) {
    return timing::timingLossPs(tree.rc, tree.weights, 0.0) +
           tree.driver_load_price * timing::totalCapFf(tree.rc);
}

struct GradientCheck {
    int checks = 0;
    double max_scaled_error = 0.0;
    bool passed = true;
};

// Sample across the complete tree; bounded cost for high-fanout saved nets.
inline GradientCheck checkGradient(const Tree& input) {
    GradientCheck out;
    const auto gradient = timing::rcGradient(input.rc, input.weights, 0.0);
    const int count = static_cast<int>(input.rc.nodes.size()) - 1;
    const int samples = std::min(32, count);
    for (int i = 0; i < samples; ++i) {
        const int v = 1 + static_cast<int>(static_cast<long long>(i) * count / samples);
        for (bool resistance : {true, false}) {
            Tree plus = input, minus = input;
            double& p = resistance ? plus.rc.nodes[v].r_ohm : plus.rc.nodes[v].c_ff;
            double& m = resistance ? minus.rc.nodes[v].r_ohm : minus.rc.nodes[v].c_ff;
            const double h = 1e-3 * std::max(1.0, p);
            p += h; m -= h;
            timing::updateRcTiming(plus.rc); timing::updateRcTiming(minus.rc);
            const double lp = loss(plus), lm = loss(minus);
            const double numeric = (lp - lm) / (2.0 * h);
            const double analytic = resistance ? gradient.g_r_ps_per_ohm[v] :
                gradient.g_c_ps_per_ff[v] + input.driver_load_price;
            const double scale = std::max({1.0, std::fabs(analytic), std::fabs(numeric)});
            const double error = std::fabs(numeric - analytic);
            const double roundoff = 64.0 * std::numeric_limits<double>::epsilon() *
                                    std::max({1.0, std::fabs(lp), std::fabs(lm)}) / h;
            out.max_scaled_error = std::max(out.max_scaled_error, error / scale);
            out.passed &= error <= 1e-6 * scale + roundoff;
            ++out.checks;
        }
    }
    return out;
}

}  // namespace f3dgr::replay
