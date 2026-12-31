#pragma once

// CoreFlow Sec. 3.2.2: Prim-Dijkstra topology, L-flip Steinerization,
// then length-improving ancestor reconnection. Plain GCell indices in/out;
// every distance is measured using the supplied physical coordinates.
//
// The L-flip DP minimizes the union of incident endpoint stems on the four
// rays at each spanning vertex, conditioned on the incoming edge's flip.
// This is an exact DP for that adjacent-edge sharing model, not an exact
// global rectilinear Steiner solver. Nonadjacent overlaps/crossings are
// normalized afterwards. A diagonal L consists of its two endpoint stems;
// an axial edge's two flips assign its stem to opposite endpoints.
//
// At degree d, enumerate left/right horizontal stem maxima and sweep the
// right maximum. Two range-add/min trees optimize the up/down maxima.
// Thus a star costs O(d^2 log(d+1)), rather than enumerating 2^d flips.
// Geometry normalization uses an orthogonal sweep, O((s+k) log(s+1)) for s
// axis segments and k intersections. Ancestor refinement makes one complete
// pass by default, without candidate truncation, and accepts only a strict
// whole-tree length improvement with no fixed-pin root-path increase.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr::coreflow {

using Point = std::array<int, 2>;
struct Tree {
    std::vector<Point> nodes;
    std::vector<std::pair<int, int>> edges;
};
struct Options {
    bool refine = true;
    int max_refinement_passes = 1;
    bool reuse_refinement_state = false;
};
struct Stats {
    double alpha = 0.0;
    double pd_wire_um = 0.0;
    double flip_dp_wire_um = 0.0;
    double steiner_wire_um = 0.0;
    double refined_wire_um = 0.0;
    std::size_t flip_threshold_queries = 0;
    std::size_t refinement_candidates = 0;
    std::size_t refinement_moves = 0;
    std::size_t refinement_state_builds = 0;
};
struct Result { Tree tree; Stats stats; };

inline double alphaForCriticality(double tc) {
    if (!std::isfinite(tc)) throw std::invalid_argument("CoreFlow: nonfinite criticality");
    return 0.01 + 0.5 * std::clamp(tc, 0.0, 1.0);
}

namespace detail {
inline double distance(Point a, Point b, const std::vector<double>& x,
                       const std::vector<double>& y) {
    return std::fabs(x[a[0]] - x[b[0]]) + std::fabs(y[a[1]] - y[b[1]]);
}
inline double tolerance(double value) { return 1e-10 * std::max(1.0, std::fabs(value)); }
inline void validate(const std::vector<Point>& pins, const std::vector<double>& x,
                     const std::vector<double>& y, double alpha) {
    if (pins.empty() || x.empty() || y.empty() || !std::isfinite(alpha) || alpha < 0 || alpha > 1)
        throw std::invalid_argument("CoreFlow: invalid pins, coordinates, or alpha");
    for (const auto* coordinates : {&x, &y})
        for (std::size_t i = 0; i < coordinates->size(); ++i)
            if (!std::isfinite((*coordinates)[i]) ||
                (i && !((*coordinates)[i] > (*coordinates)[i - 1])))
                throw std::invalid_argument("CoreFlow: coordinates must strictly increase");
    for (Point p : pins)
        if (p[0] < 0 || p[1] < 0 || p[0] >= int(x.size()) || p[1] >= int(y.size()))
            throw std::invalid_argument("CoreFlow: pin outside coordinate domain");
}

// Lazy range-add/min with deterministic first-minimum traceback.
struct RangeMin {
    int n;
    std::vector<double> value, lazy;
    std::vector<int> index;
    explicit RangeMin(const std::vector<double>& values) : n(int(values.size())),
        value(4 * n), lazy(4 * n), index(4 * n) { initialize(1, 0, n, values); }
    void initialize(int v, int lo, int hi, const std::vector<double>& a) {
        if (hi - lo == 1) { value[v] = a[lo]; index[v] = lo; return; }
        int mid = (lo + hi) / 2;
        initialize(2 * v, lo, mid, a); initialize(2 * v + 1, mid, hi, a); pull(v);
    }
    void pull(int v) {
        int child = value[2 * v] <= value[2 * v + 1] ? 2 * v : 2 * v + 1;
        value[v] = value[child] + lazy[v]; index[v] = index[child];
    }
    void add(int begin, double amount) { add(1, 0, n, begin, amount); }
    void add(int v, int lo, int hi, int begin, double amount) {
        if (hi <= begin) return;
        if (lo >= begin) { value[v] += amount; lazy[v] += amount; return; }
        int mid = (lo + hi) / 2;
        add(2 * v, lo, mid, begin, amount); add(2 * v + 1, mid, hi, begin, amount); pull(v);
    }
    std::pair<double, int> minimum(int begin) const { return minimum(1, 0, n, begin, 0.0); }
    std::pair<double, int> minimum(int v, int lo, int hi, int begin, double above) const {
        if (hi <= begin) return {std::numeric_limits<double>::infinity(), -1};
        if (lo >= begin) return {value[v] + above, index[v]};
        int mid = (lo + hi) / 2;
        auto a = minimum(2 * v, lo, mid, begin, above + lazy[v]);
        auto b = minimum(2 * v + 1, mid, hi, begin, above + lazy[v]);
        return a.first <= b.first ? a : b;
    }
};

struct FlipItem { double dx, dy, horizontal_cost, vertical_cost; int horizontal_ray, vertical_ray; };
struct FlipAnswer { double cost = std::numeric_limits<double>::infinity(); std::vector<int> flips; };

inline FlipAnswer flipStar(const std::vector<FlipItem>& items,
                          const std::array<double, 4>& incoming, std::size_t& queries) {
    std::array<std::vector<double>, 4> thresholds;
    for (int ray = 0; ray < 4; ++ray) thresholds[ray].push_back(incoming[ray]);
    for (const auto& item : items) {
        thresholds[item.horizontal_ray].push_back(std::max(incoming[item.horizontal_ray], item.dx));
        thresholds[2 + item.vertical_ray].push_back(std::max(incoming[2 + item.vertical_ray], item.dy));
    }
    for (auto& values : thresholds) {
        std::sort(values.begin(), values.end()); values.erase(std::unique(values.begin(), values.end()), values.end());
    }
    std::vector<int> right;
    for (int i = 0; i < int(items.size()); ++i) if (items[i].horizontal_ray == 1) right.push_back(i);
    std::sort(right.begin(), right.end(), [&](int a, int b) { return items[a].dx < items[b].dx; });
    FlipAnswer answer;
    std::array<double, 4> best{};
    for (double left : thresholds[0]) {
        RangeMin up(thresholds[2]), down(thresholds[3]);
        std::array<RangeMin*, 2> trees{&up, &down};
        std::array<std::multiset<double>, 2> forced;
        std::array<double, 2> base{};
        for (const auto& item : items) {
            forced[item.vertical_ray].insert(item.dy);
            base[item.vertical_ray] += item.vertical_cost;
        }
        auto allowHorizontal = [&](int i) {
            const auto& item = items[i]; int group = item.vertical_ray;
            forced[group].erase(forced[group].find(item.dy));
            base[group] += item.horizontal_cost - item.vertical_cost;
            const int at = int(std::lower_bound(thresholds[2 + group].begin(), thresholds[2 + group].end(), item.dy) - thresholds[2 + group].begin());
            trees[group]->add(at, std::min(0.0, item.vertical_cost - item.horizontal_cost));
        };
        for (int i = 0; i < int(items.size()); ++i)
            if (items[i].horizontal_ray == 0 && items[i].dx <= left) allowHorizontal(i);
        std::size_t next_right = 0;
        for (double right_max : thresholds[1]) {
            while (next_right < right.size() && items[right[next_right]].dx <= right_max)
                allowHorizontal(right[next_right++]);
            double cost = left + right_max;
            std::array<double, 4> current{left, right_max, 0.0, 0.0};
            for (int group = 0; group < 2; ++group) {
                double lower = incoming[2 + group];
                if (!forced[group].empty()) lower = std::max(lower, *forced[group].rbegin());
                int at = int(std::lower_bound(thresholds[2 + group].begin(), thresholds[2 + group].end(), lower) - thresholds[2 + group].begin());
                auto minimum = trees[group]->minimum(at);
                cost += base[group] + minimum.first;
                current[2 + group] = thresholds[2 + group][minimum.second];
            }
            ++queries;
            if (cost < answer.cost) { answer.cost = cost; best = current; }
        }
    }
    for (const auto& item : items) {
        const bool h = item.dx <= best[item.horizontal_ray];
        const bool v = item.dy <= best[2 + item.vertical_ray];
        if (!h && !v) throw std::logic_error("CoreFlow: invalid flip traceback");
        answer.flips.push_back(h && (!v || item.horizontal_cost <= item.vertical_cost) ? 0 : 1);
    }
    return answer;
}

struct Segment { Point a, b; };
inline void addL(std::vector<Segment>& segments, Point a, Point b, int flip) {
    Point bend = flip == 0 ? Point{b[0], a[1]} : Point{a[0], b[1]};
    if (a != bend) segments.push_back({a, bend});
    if (bend != b) segments.push_back({bend, b});
}
inline double treeLength(const Tree& tree, const std::vector<double>& x, const std::vector<double>& y) {
    double length = 0.0;
    for (auto [a, b] : tree.edges) length += distance(tree.nodes[a], tree.nodes[b], x, y);
    return length;
}

// Union collinear metal, split at crossings and fixed pins, root by shortest
// physical paths, remove cycles, then remove pin-less leaves. Nodes[0] is root.
inline Tree normalize(const std::vector<Segment>& segments, const std::vector<Point>& pins,
                      Point root, const std::vector<double>& x, const std::vector<double>& y) {
    struct Line { std::vector<std::pair<int, int>> spans; std::set<int> cuts; };
    std::map<std::pair<int, int>, Line> lines; // (axis, fixed index)
    for (auto segment : segments) {
        if (segment.a == segment.b) continue;
        const int axis = segment.a[1] == segment.b[1] ? 0 : 1;
        if (segment.a[1 - axis] != segment.b[1 - axis]) throw std::logic_error("CoreFlow: nonrectilinear edge");
        auto& line = lines[{axis, segment.a[1 - axis]}];
        int lo = std::min(segment.a[axis], segment.b[axis]), hi = std::max(segment.a[axis], segment.b[axis]);
        line.spans.emplace_back(lo, hi); line.cuts.insert(lo); line.cuts.insert(hi);
    }
    for (auto& [key, line] : lines) {
        std::sort(line.spans.begin(), line.spans.end());
        std::vector<std::pair<int, int>> merged;
        for (auto [lo, hi] : line.spans) {
            if (merged.empty() || lo > merged.back().second) merged.emplace_back(lo, hi);
            else merged.back().second = std::max(hi, merged.back().second);
        }
        line.spans = std::move(merged);
    }
    for (Point pin : pins) for (int axis = 0; axis < 2; ++axis) {
        auto found = lines.find({axis, pin[1 - axis]}); if (found == lines.end()) continue;
        auto& line = found->second;
        auto span = std::upper_bound(line.spans.begin(), line.spans.end(), std::make_pair(pin[axis], std::numeric_limits<int>::max()));
        if (span != line.spans.begin() && pin[axis] <= std::prev(span)->second) line.cuts.insert(pin[axis]);
    }
    // Same-x starts precede queries, and ends follow queries: intersections
    // at segment endpoints must become the same explicit graph vertex.
    struct Event { int x, type, lo, hi; };
    std::vector<Event> events;
    for (const auto& [key, line] : lines) for (auto [lo, hi] : line.spans) {
        if (key.first == 0) { events.push_back({lo, 0, key.second, 0}); events.push_back({hi, 2, key.second, 0}); }
        else events.push_back({key.second, 1, lo, hi});
    }
    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        return std::tie(a.x, a.type, a.lo, a.hi) < std::tie(b.x, b.type, b.lo, b.hi);
    });
    std::set<int> active;
    for (const auto& event : events) {
        if (event.type == 0) active.insert(event.lo);
        else if (event.type == 2) active.erase(event.lo);
        else for (auto it = active.lower_bound(event.lo); it != active.end() && *it <= event.hi; ++it) {
            lines.at({0, *it}).cuts.insert(event.x);
            lines.at({1, event.x}).cuts.insert(*it);
        }
    }
    Tree graph;
    std::map<Point, int> vertex;
    auto add = [&](Point p) {
        auto [it, inserted] = vertex.emplace(p, int(graph.nodes.size()));
        if (inserted) graph.nodes.push_back(p);
        return it->second;
    };
    add(root);
    for (auto& [key, line] : lines) for (auto [lo, hi] : line.spans) {
        auto it = line.cuts.lower_bound(lo); int previous = -1;
        for (; it != line.cuts.end() && *it <= hi; ++it) {
            Point p{}; p[key.first] = *it; p[1 - key.first] = key.second;
            int v = add(p); if (previous >= 0) graph.edges.emplace_back(previous, v); previous = v;
        }
    }
    for (Point pin : pins) add(pin);
    std::vector<std::vector<int>> adjacency(graph.nodes.size());
    for (auto [a, b] : graph.edges) { adjacency[a].push_back(b); adjacency[b].push_back(a); }
    std::vector<double> d(graph.nodes.size(), std::numeric_limits<double>::infinity());
    std::vector<int> parent(graph.nodes.size(), -1); d[0] = 0.0;
    using QueueItem = std::pair<double, int>;
    std::priority_queue<QueueItem, std::vector<QueueItem>, std::greater<QueueItem>> queue;
    queue.push({0.0, 0});
    while (!queue.empty()) {
        auto [cost, a] = queue.top(); queue.pop(); if (cost != d[a]) continue;
        for (int b : adjacency[a]) {
            double next = cost + distance(graph.nodes[a], graph.nodes[b], x, y);
            if (next < d[b]) { d[b] = next; parent[b] = a; queue.push({next, b}); }
        }
    }
    std::vector<char> retain(graph.nodes.size(), false); retain[0] = true;
    for (Point pin : pins) {
        int v = vertex.at(pin);
        if (!std::isfinite(d[v])) throw std::logic_error("CoreFlow: disconnected physical pin");
        while (v >= 0 && !retain[v]) { retain[v] = true; v = parent[v]; }
    }
    Tree out; std::vector<int> remap(graph.nodes.size(), -1);
    for (int v = 0; v < int(graph.nodes.size()); ++v) if (retain[v]) {
        remap[v] = int(out.nodes.size()); out.nodes.push_back(graph.nodes[v]);
    }
    for (int v = 1; v < int(graph.nodes.size()); ++v) if (retain[v]) out.edges.emplace_back(remap[parent[v]], remap[v]);
    return out;
}

inline std::pair<std::vector<int>, std::vector<double>> rootTree(
    const Tree& tree, const std::vector<double>& x, const std::vector<double>& y) {
    std::vector<std::vector<int>> adjacency(tree.nodes.size());
    for (auto [a, b] : tree.edges) { adjacency[a].push_back(b); adjacency[b].push_back(a); }
    std::vector<int> parent(tree.nodes.size(), -2), order{0};
    std::vector<double> distance_from_root(tree.nodes.size(), 0.0); parent[0] = -1;
    for (std::size_t i = 0; i < order.size(); ++i) {
        int a = order[i];
        for (int b : adjacency[a]) if (b != parent[a]) {
            if (parent[b] != -2) throw std::logic_error("CoreFlow: output cycle");
            parent[b] = a; order.push_back(b);
            distance_from_root[b] = distance_from_root[a] + distance(tree.nodes[a], tree.nodes[b], x, y);
        }
    }
    if (order.size() != tree.nodes.size()) throw std::logic_error("CoreFlow: output disconnected");
    return {parent, distance_from_root};
}

// The current physical tree has no overlapping edges. A prefix measure on
// each axis line prices a new segment's uncovered portion in O(log s).
struct LineCoverage {
    struct Line {
        std::vector<std::pair<double, double>> intervals;
        std::vector<double> prefix;
        double measure(double coordinate) const {
            auto it = std::upper_bound(intervals.begin(), intervals.end(),
                                       std::make_pair(coordinate, std::numeric_limits<double>::infinity()));
            if (it == intervals.begin()) return 0.0;
            std::size_t i = std::size_t(it - intervals.begin() - 1);
            return prefix[i] + std::min(coordinate - intervals[i].first, intervals[i].second - intervals[i].first);
        }
    };
    std::map<std::pair<int, int>, Line> lines;
    const std::vector<double>& x;
    const std::vector<double>& y;
    LineCoverage(const Tree& tree, const std::vector<double>& xx, const std::vector<double>& yy) : x(xx), y(yy) {
        for (auto [u, v] : tree.edges) {
            Point a = tree.nodes[u], b = tree.nodes[v]; int axis = a[1] == b[1] ? 0 : 1;
            const auto& coordinates = axis ? y : x;
            lines[{axis, a[1 - axis]}].intervals.emplace_back(
                coordinates[std::min(a[axis], b[axis])], coordinates[std::max(a[axis], b[axis])]);
        }
        for (auto& [key, line] : lines) {
            std::sort(line.intervals.begin(), line.intervals.end());
            double covered = 0.0;
            for (auto [lo, hi] : line.intervals) { line.prefix.push_back(covered); covered += hi - lo; }
        }
    }
    double uncovered(const Segment& added, const Segment& removed) const {
        int axis = added.a[1] == added.b[1] ? 0 : 1;
        const auto& coordinates = axis ? y : x;
        double lo = coordinates[std::min(added.a[axis], added.b[axis])];
        double hi = coordinates[std::max(added.a[axis], added.b[axis])];
        double covered = 0.0;
        auto it = lines.find({axis, added.a[1 - axis]});
        if (it != lines.end()) covered = it->second.measure(hi) - it->second.measure(lo);
        int removed_axis = removed.a[1] == removed.b[1] ? 0 : 1;
        if (removed_axis == axis && removed.a[1 - axis] == added.a[1 - axis]) {
            double removed_lo = coordinates[std::min(removed.a[axis], removed.b[axis])];
            double removed_hi = coordinates[std::max(removed.a[axis], removed.b[axis])];
            covered -= std::max(0.0, std::min(hi, removed_hi) - std::max(lo, removed_lo));
        }
        return std::max(0.0, hi - lo - covered);
    }
};

inline void refineUncached(Tree& tree, const std::vector<Point>& pins, const std::vector<double>& x,
                   const std::vector<double>& y, const Options& options, Stats& stats) {
    for (int pass = 0; pass < options.max_refinement_passes; ++pass) {
        bool changed = false;
        // A stable coordinate order makes mutation-independent traversal.
        const auto visit = tree.nodes;
        for (Point point : visit) {
            auto found = std::find(tree.nodes.begin(), tree.nodes.end(), point);
            if (found == tree.nodes.end()) continue;
            int v = int(found - tree.nodes.begin()); if (!v) continue;
            ++stats.refinement_state_builds;
            auto [parent, distances] = rootTree(tree, x, y);
            int p = parent[v];
            std::map<Point, double> pin_distance;
            for (int u = 0; u < int(tree.nodes.size()); ++u) pin_distance[tree.nodes[u]] = distances[u];
            Tree best = tree; double best_length = treeLength(tree, x, y);
            LineCoverage coverage(tree, x, y);
            const Segment removed{tree.nodes[v], tree.nodes[p]};
            const double kept_length = best_length - distance(removed.a, removed.b, x, y);
            for (int ancestor = parent[p]; ancestor >= 0; ancestor = parent[ancestor]) for (int flip = 0; flip < 2; ++flip) {
                ++stats.refinement_candidates;
                std::vector<Segment> added;
                addL(added, tree.nodes[ancestor], tree.nodes[v], flip);
                double union_length = kept_length;
                for (const auto& segment : added) union_length += coverage.uncovered(segment, removed);
                // The refinement's specified proposal criterion is shorter
                // physical union. Only improving unions need full materialization.
                if (!(union_length + tolerance(best_length) < best_length)) continue;
                std::vector<Segment> segments;
                for (auto [a, b] : tree.edges)
                    if (!((a == v && b == p) || (a == p && b == v))) segments.push_back({tree.nodes[a], tree.nodes[b]});
                segments.insert(segments.end(), added.begin(), added.end());
                Tree candidate = normalize(segments, pins, tree.nodes[0], x, y);
                double length = treeLength(candidate, x, y);
                if (!(length + tolerance(best_length) < best_length)) continue;
                auto candidate_root = rootTree(candidate, x, y);
                std::map<Point, double> next;
                for (int u = 0; u < int(candidate.nodes.size()); ++u) next[candidate.nodes[u]] = candidate_root.second[u];
                bool bounded = true;
                for (Point pin : pins) if (next.at(pin) > pin_distance.at(pin) + tolerance(pin_distance.at(pin))) bounded = false;
                if (bounded) { best = std::move(candidate); best_length = length; }
            }
            if (best_length + tolerance(treeLength(tree, x, y)) < treeLength(tree, x, y)) {
                tree = std::move(best); ++stats.refinement_moves; changed = true;
            }
        }
        if (!changed) break;
    }
}

// Root paths and physical line coverage depend only on the incumbent tree.
// Reuse them across rejected node visits, then invalidate immediately after
// an accepted reconnection. Candidate order, normalization, path bounds and
// every floating-point comparison remain the same as refineUncached.
inline void refineReusingState(Tree& tree, const std::vector<Point>& pins,
                              const std::vector<double>& x, const std::vector<double>& y,
                              const Options& options, Stats& stats) {
    bool dirty = true;
    std::vector<int> parent;
    std::map<Point, int> vertex;
    std::map<Point, double> pin_distance;
    std::unique_ptr<LineCoverage> coverage;
    double incumbent_length = 0.0;
    for (int pass = 0; pass < options.max_refinement_passes; ++pass) {
        bool changed = false;
        const auto visit = tree.nodes;
        for (Point point : visit) {
            if (dirty) {
                auto rooted = rootTree(tree, x, y);
                parent = std::move(rooted.first);
                vertex.clear(); pin_distance.clear();
                for (int u = 0; u < int(tree.nodes.size()); ++u) {
                    vertex.emplace(tree.nodes[u], u);
                    pin_distance[tree.nodes[u]] = rooted.second[u];
                }
                incumbent_length = treeLength(tree, x, y);
                coverage = std::make_unique<LineCoverage>(tree, x, y);
                ++stats.refinement_state_builds;
                dirty = false;
            }
            const auto found = vertex.find(point);
            if (found == vertex.end() || found->second == 0) continue;
            const int v = found->second, p = parent[v];
            Tree best;
            double best_length = incumbent_length;
            const Segment removed{tree.nodes[v], tree.nodes[p]};
            const double kept_length = best_length - distance(removed.a, removed.b, x, y);
            for (int ancestor = parent[p]; ancestor >= 0; ancestor = parent[ancestor]) for (int flip = 0; flip < 2; ++flip) {
                ++stats.refinement_candidates;
                std::vector<Segment> added;
                addL(added, tree.nodes[ancestor], tree.nodes[v], flip);
                double union_length = kept_length;
                for (const auto& segment : added) union_length += coverage->uncovered(segment, removed);
                if (!(union_length + tolerance(best_length) < best_length)) continue;
                std::vector<Segment> segments;
                for (auto [a, b] : tree.edges)
                    if (!((a == v && b == p) || (a == p && b == v))) segments.push_back({tree.nodes[a], tree.nodes[b]});
                segments.insert(segments.end(), added.begin(), added.end());
                Tree candidate = normalize(segments, pins, tree.nodes[0], x, y);
                double length = treeLength(candidate, x, y);
                if (!(length + tolerance(best_length) < best_length)) continue;
                auto candidate_root = rootTree(candidate, x, y);
                std::map<Point, double> next;
                for (int u = 0; u < int(candidate.nodes.size()); ++u) next[candidate.nodes[u]] = candidate_root.second[u];
                bool bounded = true;
                for (Point pin : pins) if (next.at(pin) > pin_distance.at(pin) + tolerance(pin_distance.at(pin))) bounded = false;
                if (bounded) { best = std::move(candidate); best_length = length; }
            }
            if (best_length + tolerance(incumbent_length) < incumbent_length) {
                tree = std::move(best); ++stats.refinement_moves; changed = true; dirty = true;
            }
        }
        if (!changed) break;
    }
}

inline void refine(Tree& tree, const std::vector<Point>& pins, const std::vector<double>& x,
                   const std::vector<double>& y, const Options& options, Stats& stats) {
    static const bool enabled = [] {
        const char* value = std::getenv("MYGR_COREFLOW_REFINE_REUSE");
        return value && std::atoi(value) != 0;
    }();
    if (options.reuse_refinement_state || enabled)
        refineReusingState(tree, pins, x, y, options, stats);
    else refineUncached(tree, pins, x, y, options, stats);
}
} // namespace detail

// Public for independent MST/SPT and flip-oracle validation. Points must be
// unique; root is their index. Parent[root] = -1. O(n^2) time, O(n) memory.
inline std::vector<int> primDijkstra(const std::vector<Point>& points, int root,
                                   const std::vector<double>& x, const std::vector<double>& y,
                                   double alpha) {
    detail::validate(points, x, y, alpha);
    if (root < 0 || root >= int(points.size())) throw std::invalid_argument("CoreFlow: invalid root");
    int n = int(points.size());
    std::vector<int> parent(n, -1); std::vector<char> done(n, false);
    std::vector<double> key(n, std::numeric_limits<double>::infinity()), path(n, 0.0); key[root] = 0.0;
    for (int step = 0; step < n; ++step) {
        int v = -1;
        for (int u = 0; u < n; ++u) if (!done[u] && (v < 0 || key[u] < key[v])) v = u;
        done[v] = true;
        if (parent[v] >= 0) path[v] = path[parent[v]] + detail::distance(points[parent[v]], points[v], x, y);
        for (int u = 0; u < n; ++u) if (!done[u]) {
            double candidate = alpha * path[v] + detail::distance(points[v], points[u], x, y);
            if (candidate < key[u]) { key[u] = candidate; parent[u] = v; }
        }
    }
    return parent;
}

// Apply the same L-flip/refinement to an existing spanning topology (for
// example FLUTE). If fixed_pins is empty all spanning vertices are retained;
// otherwise only those terminals and the driver must survive leaf pruning.
inline Result rectilinearize(const Tree& spanning, Point driver,
                            const std::vector<double>& x_um, const std::vector<double>& y_um,
                            const Options& options = {}, const std::vector<Point>& fixed_pins = {}) {
    const auto& points = spanning.nodes;
    detail::validate(points, x_um, y_um, 0.0);
    auto found = std::find(points.begin(), points.end(), driver);
    if (found == points.end()) throw std::invalid_argument("CoreFlow: spanning tree lacks driver");
    int root = int(found - points.begin());
    std::vector<Point> required = fixed_pins.empty() ? points : fixed_pins;
    required.push_back(driver); detail::validate(required, x_um, y_um, 0.0);
    for (Point pin : required)
        if (std::find(points.begin(), points.end(), pin) == points.end())
            throw std::invalid_argument("CoreFlow: spanning tree lacks fixed pin");
    Result result;
    const int n = int(points.size());
    if (spanning.edges.size() + 1 != points.size()) throw std::invalid_argument("CoreFlow: spanning input is not a tree");
    std::vector<std::vector<int>> adjacency(n), children(n);
    for (auto [a, b] : spanning.edges) {
        if (a < 0 || b < 0 || a >= n || b >= n || a == b)
            throw std::invalid_argument("CoreFlow: invalid spanning edge");
        adjacency[a].push_back(b); adjacency[b].push_back(a);
    }
    std::vector<int> parent(n, -2), order{root}; parent[root] = -1;
    for (std::size_t i = 0; i < order.size(); ++i) {
        int v = order[i];
        for (int c : adjacency[v]) if (c != parent[v]) {
            if (parent[c] != -2) throw std::invalid_argument("CoreFlow: spanning input cycle");
            parent[c] = v; children[v].push_back(c); order.push_back(c);
            result.stats.pd_wire_um += detail::distance(points[v], points[c], x_um, y_um);
        }
    }
    if (int(order.size()) != n) throw std::invalid_argument("CoreFlow: spanning input disconnected");
    std::vector<std::array<detail::FlipAnswer, 2>> dp(n);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        int v = *it; std::vector<detail::FlipItem> items;
        for (int c : children[v]) items.push_back({
            std::fabs(x_um[points[c][0]] - x_um[points[v][0]]),
            std::fabs(y_um[points[c][1]] - y_um[points[v][1]]),
            dp[c][0].cost, dp[c][1].cost,
            points[c][0] < points[v][0] ? 0 : 1, points[c][1] < points[v][1] ? 0 : 1});
        for (int incoming_flip = 0; incoming_flip < (v != root ? 2 : 1); ++incoming_flip) {
            std::array<double, 4> incoming{};
            if (v != root) {
                Point p = points[parent[v]];
                if (incoming_flip == 0) incoming[2 + (p[1] < points[v][1] ? 0 : 1)] = std::fabs(y_um[p[1]] - y_um[points[v][1]]);
                else incoming[p[0] < points[v][0] ? 0 : 1] = std::fabs(x_um[p[0]] - x_um[points[v][0]]);
            }
            dp[v][incoming_flip] = detail::flipStar(items, incoming, result.stats.flip_threshold_queries);
        }
    }
    result.stats.flip_dp_wire_um = dp[root][0].cost;
    std::vector<int> flips(n, 0); std::vector<detail::Segment> segments;
    for (int v : order) for (std::size_t i = 0; i < children[v].size(); ++i) {
        int c = children[v][i]; flips[c] = dp[v][flips[v]].flips[i];
        detail::addL(segments, points[v], points[c], flips[c]);
    }
    result.tree = detail::normalize(segments, required, driver, x_um, y_um);
    result.stats.steiner_wire_um = detail::treeLength(result.tree, x_um, y_um);
    if (options.refine && n > 1) detail::refine(result.tree, required, x_um, y_um, options, result.stats);
    result.stats.refined_wire_um = detail::treeLength(result.tree, x_um, y_um);
    return result;
}

inline Result build(const std::vector<Point>& fixed_pins, Point driver,
                    const std::vector<double>& x_um, const std::vector<double>& y_um,
                    double alpha, const Options& options = {}) {
    std::vector<Point> points{driver}; std::set<Point> seen{driver};
    for (Point pin : fixed_pins) if (seen.insert(pin).second) points.push_back(pin);
    auto parent = primDijkstra(points, 0, x_um, y_um, alpha);
    Tree spanning; spanning.nodes = points;
    for (int v = 1; v < int(points.size()); ++v) spanning.edges.emplace_back(parent[v], v);
    Result result = rectilinearize(spanning, driver, x_um, y_um, options, points);
    result.stats.alpha = alpha;
    return result;
}

inline Result steinerize(const Tree& spanning, const std::vector<Point>& fixed_pins,
                        Point driver, const std::vector<double>& x_um,
                        const std::vector<double>& y_um, const Options& options = {}) {
    return rectilinearize(spanning, driver, x_um, y_um, options, fixed_pins);
}

} // namespace f3dgr::coreflow
