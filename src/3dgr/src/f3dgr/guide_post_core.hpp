#pragma once
// Native kernels for the guide postprocessor. Multi-cell pins and tie order
// match guide_keep_apply.py; the incremental traversal matches guide_trunk_form.
#include "route_rc_tree.hpp"
#include "guide_search_reuse.hpp"
#include <array>
#include <cstdlib>
#include <span>
namespace f3dgr::guide_post {
using Cell = std::array<int, 3>;
using Box = timing::DrtGuideBox;
using Pins = std::vector<std::vector<Cell>>;
struct Rc {
    double rh, rv, ch, cv, via, via_c, um;
};
struct CellHash {
    size_t operator()(const Cell &c) const {
        size_t h = 1469598103934665603ULL;
        for (int x : c)
            h = (h ^ size_t(x)) * 1099511628211ULL;
        return h;
    }
};
inline bool horizontal(int L) { return L % 4 == 2; }
struct Components {
    std::vector<std::vector<int>> groups;
    std::vector<std::pair<Cell, int>> cells;
    Pins covered;
};
// Sorted (layer, track, along, pin) records let each guide interval visit only
// its pin hits. A caller with unchanged pins can reuse the index across trials.
struct PinIndex {
    std::vector<std::array<int, 4>> hits;
    PinIndex() = default;
    explicit PinIndex(const Pins &pins) {
        size_t size = 0;
        for (const auto &pin : pins)
            size += pin.size();
        hits.reserve(size);
        for (int k = 0; k < int(pins.size()); ++k)
            for (auto c : pins[k]) {
                const bool h = horizontal(c[2]);
                hits.push_back({c[2], h ? c[1] : c[0], h ? c[0] : c[1], k});
            }
        std::sort(hits.begin(), hits.end());
        hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
    }
};
// CSR stores each node's neighbors in the original edge-insertion order.
// Search ties and component traversal depend on that order; do not sort rows.
struct OrderedAdjacency {
    std::vector<size_t> offset;
    std::vector<int> neighbors;
    OrderedAdjacency(int count, const std::vector<std::pair<int, int>> &edges)
        : offset(size_t(count) + 1, 0), neighbors(2 * edges.size()) {
        for (auto [a, b] : edges) {
            ++offset[a + 1];
            ++offset[b + 1];
        }
        for (int i = 0; i < count; ++i)
            offset[i + 1] += offset[i];
        auto cursor = offset;
        for (auto [a, b] : edges) {
            neighbors[cursor[a]++] = b;
            neighbors[cursor[b]++] = a;
        }
    }
    std::span<const int> operator[](int node) const {
        return std::span<const int>(neighbors).subspan(offset[node], offset[node + 1] - offset[node]);
    }
};
inline bool kept_rects_stage(const std::vector<Box> &boxes, const Pins &pins, int lo, int hi,
                       std::vector<Box> &result, bool incremental = false,
                       Components *components = nullptr, const PinIndex *prepared_pins = nullptr,
                       bool via_access_only = true) {
    auto intvs = timing::prepareDrtGuideIntervals(boxes, lo, hi);
    if (intvs.empty() || pins.empty())
        return false;
    PinIndex local_pins;
    if (!prepared_pins) {
        local_pins = PinIndex(pins);
        prepared_pins = &local_pins;
    }
    std::vector<std::vector<Cell>> hit(pins.size());
    std::vector<Box> rects;
    std::vector<int> split;
    for (auto &layer : intvs) {
        const int L = layer.first;
        const bool h = horizontal(L);
        for (auto &track : layer.second) {
            const int t = track.first;
            for (auto [b, e] : track.second.iv) {
                split.clear();
                auto first = std::lower_bound(prepared_pins->hits.begin(), prepared_pins->hits.end(),
                                               std::array<int, 4>{L, t, b, -1});
                for (auto it = first; it != prepared_pins->hits.end(); ++it) {
                    const auto [layer_id, track_id, a, k] = *it;
                    if (layer_id != L || track_id != t || a > e)
                        break;
                    split.push_back(a);
                    hit[k].push_back(h ? Cell{a, t, L} : Cell{t, a, L});
                }
                auto append = [&](int u, int v) {
                    rects.push_back(h ? Box{L, u, t, v, t} : Box{L, t, u, t, v});
                };
                if (via_access_only && L <= 2) {
                    for (int a = b; a <= e; ++a)
                        append(a, a);
                    continue;
                }
                for (int nl : {L - 2, L + 2}) {
                    auto it = intvs.find(nl);
                    if (it == intvs.end())
                        continue;
                    for (auto jt = it->second.lower_bound(b);
                         jt != it->second.end() && jt->first <= e; ++jt)
                        if (jt->second.contains(t))
                            split.push_back(jt->first);
                }
                std::sort(split.begin(), split.end());
                split.erase(std::unique(split.begin(), split.end()), split.end());
                if (split.empty())
                    return false;
                auto it = split.begin();
                int prev = *it;
                append(prev, prev);
                for (++it; it != split.end(); ++it) {
                    append(*it, *it);
                    append(prev, *it);
                    prev = *it;
                }
            }
        }
    }
    const int ng = int(rects.size()), nn = ng + int(pins.size());
    // Flat, sorted endpoint incidence replaces map<Cell,set<node>>. Sorting by
    // cell then node reproduces both of the former ordered containers exactly.
    std::vector<std::pair<Cell, int>> incidence;
    incidence.reserve(2 * rects.size() + prepared_pins->hits.size());
    for (int i = 0; i < ng; ++i) {
        auto b = rects[i];
        incidence.push_back({{b.x1, b.y1, b.L}, i});
        incidence.push_back({{b.x2, b.y2, b.L}, i});
    }
    for (int k = 0; k < int(pins.size()); ++k) {
        std::sort(hit[k].begin(), hit[k].end());
        hit[k].erase(std::unique(hit[k].begin(), hit[k].end()), hit[k].end());
        if (hit[k].empty() && !components)
            return false;
        for (auto c : hit[k])
            incidence.push_back({c, ng + k});
    }
    std::sort(incidence.begin(), incidence.end());
    incidence.erase(std::unique(incidence.begin(), incidence.end()), incidence.end());
    std::vector<std::pair<int, int>> edges;
    edges.reserve(2 * incidence.size());
    std::vector<int> cost(nn, 1);
    for (int i = 0; i < ng; ++i) {
        auto b = rects[i];
        cost[i] = 1 + b.x2 - b.x1 + b.y2 - b.y1;
    }
    for (size_t begin = 0; begin < incidence.size();) {
        const auto c = incidence[begin].first;
        size_t end = begin + 1;
        while (end < incidence.size() && incidence[end].first == c)
            ++end;
        const Cell upper{c[0], c[1], c[2] + 2};
        const auto up = std::lower_bound(incidence.begin(), incidence.end(),
                                         std::pair<Cell, int>{upper, -1});
        for (size_t i = begin; i < end; ++i) {
            const int a = incidence[i].second;
            for (size_t j = i + 1; j < end; ++j) {
                const int b = incidence[j].second;
                if (a >= ng && b >= ng)
                    continue;
                if (via_access_only && a < ng && b < ng && c[2] <= 2)
                    continue;
                edges.emplace_back(a, b);
            }
            if (a < ng)
                for (auto it = up; it != incidence.end() && it->first == upper; ++it)
                    if (it->second < ng)
                        edges.emplace_back(a, it->second);
        }
        begin = end;
    }
    const OrderedAdjacency adj(nn, edges);
    if (components) {
        std::vector<int> seen(nn, -1), sequence;
        for (int i = ng; i < nn; ++i)
            sequence.push_back(i);
        for (int i = 0; i < ng; ++i)
            sequence.push_back(i);
        for (int k : sequence)
            if (seen[k] < 0) {
                const int id = int(components->groups.size());
                std::vector<int> stack{k}, members;
                seen[k] = id;
                while (!stack.empty()) {
                    int u = stack.back();
                    stack.pop_back();
                    if (u >= ng)
                        members.push_back(u - ng);
                    for (int v : adj[u])
                        if (seen[v] < 0) {
                            seen[v] = id;
                            stack.push_back(v);
                        }
                }
                components->groups.push_back(std::move(members));
            }
        std::unordered_map<Cell, size_t, CellHash> index;
        for (int i = 0; i < ng; ++i) {
            auto b = rects[i];
            for (int x = b.x1; x <= b.x2; ++x)
                for (int y = b.y1; y <= b.y2; ++y) {
                    Cell c{x, y, b.L};
                    auto it = index.find(c);
                    if (it == index.end()) {
                        index[c] = components->cells.size();
                        components->cells.push_back({c, seen[i]});
                    } else
                        components->cells[it->second].second = seen[i];
                }
        }
        for (const auto &h : hit)
            components->covered.emplace_back(h.begin(), h.end());
        return true;
    }
    std::vector<char> on(nn, 0);
    if (incremental) {
        const long long inf = 1LL << 60;
        std::vector<long long> dist(nn, inf);
        std::vector<int> prev(nn, -1);
        using Item = std::pair<long long, int>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
        on[ng] = 1;
        dist[ng] = 0;
        q.push({0, ng});
        int left = nn - ng - 1;
        while (!q.empty() && left) {
            auto [d, n] = q.top();
            q.pop();
            if (d != dist[n])
                continue;
            if (n > ng && !on[n]) {
                for (int k = n; !on[k]; k = prev[k]) {
                    on[k] = 1;
                    dist[k] = k >= ng ? 2 : 0;
                    q.push({dist[k], k});
                }
                --left;
                continue;
            }
            for (int nb : adj[n]) {
                auto nd = d + cost[nb];
                if (nd < dist[nb] && !on[nb]) {
                    dist[nb] = nd;
                    prev[nb] = n;
                    q.push({nd, nb});
                }
            }
        }
        if (left)
            return false;
    } else {
        static const bool reuse_enabled = [] {
            const char* value = std::getenv("MYGR_GUIDE_SEARCH_REUSE");
            return value && std::atoi(value) != 0;
        }();
        static const bool reuse_check_enabled = [] {
            const char* value = std::getenv("MYGR_GUIDE_SEARCH_REUSE_CHECK");
            return value && std::atoi(value) != 0;
        }();
        const bool reuse = reuse_enabled && pins.size() > 1;
        const bool check = reuse && reuse_check_enabled;
        std::vector<char> reused_on;
        std::vector<int> reused_parent;
        bool reused_ok = false;
        if (reuse) {
            reused_ok = repeatedGuideSearchReuse(adj, cost, ng, reused_on, reused_parent);
            guideSearchReuseStats().calls.fetch_add(1, std::memory_order_relaxed);
        }
        if (reuse && !check) {
            if (!reused_ok) return false;
            on = std::move(reused_on);
        } else {
            // Each search used to copy the whole on[] image into visited[] and
            // scan every graph node to rebuild the seed heap. Keep the same seeds
            // in ascending node order; epochs reset only the transient visits.
            std::vector<size_t> visited(nn, 0);
            size_t epoch = 1;
            std::vector<int> on_nodes;
            std::vector<int> prev(nn, -1);
            using Item = std::tuple<long long, int, int>;
            struct Queue : std::priority_queue<Item, std::vector<Item>, std::greater<Item>> {
                void clear() { this->c.clear(); }
            } q;
            for (size_t k = 1; k < pins.size(); ++k) {
                q.clear();
                if (!on[ng])
                    q.push({0, ng, -1});
                else
                    for (int i : on_nodes)
                        q.push({i >= ng ? 2 : 0, i, prev[i]});
                int got = -1;
                while (!q.empty()) {
                    auto [d, n, p] = q.top();
                    q.pop();
                    if (!on[n] && visited[n] == epoch)
                        continue;
                    visited[n] = epoch;
                    prev[n] = p;
                    if (n > ng && !on[n]) {
                        got = n;
                        break;
                    }
                    for (int nb : adj[n])
                        if (!on[nb] && visited[nb] != epoch)
                            q.push({d + cost[nb], nb, n});
                }
                if (got < 0) {
                    if (check && reused_ok)
                        throw std::runtime_error("guide search reuse connectivity mismatch");
                    return false;
                }
                const size_t old_size = on_nodes.size();
                for (int n = got; n != -1 && !on[n]; n = prev[n]) {
                    on[n] = 1;
                    on_nodes.push_back(n);
                }
                std::sort(on_nodes.begin() + old_size, on_nodes.end());
                std::inplace_merge(on_nodes.begin(), on_nodes.begin() + old_size, on_nodes.end());
                ++epoch;
            }
            if (check) {
                if (!reused_ok || reused_on != on)
                    throw std::runtime_error("guide search reuse selected nodes mismatch");
                for (int node = 0; node < nn; ++node)
                    if (on[node] && prev[node] != reused_parent[node])
                        throw std::runtime_error("guide search reuse predecessor mismatch");
                guideSearchReuseStats().checked.fetch_add(1, std::memory_order_relaxed);
            }
        }
    }
    for (int i = 0; i < ng; ++i)
        if (on[i])
            result.push_back(rects[i]);
    return true;
}
enum class GuideReplayBranch { ViaAccess, M1Lateral, Unsupported };
// The native first attempt represents M1 by via-access points. If that graph
// cannot connect all pins, its second attempt permits lateral M1 segments.
// Choose this discrete branch by reachability, not by fitting an RC scale.
// Later native guide patching is deliberately reported as unsupported. The
// component-query mode describes the first graph for trunk/bridge planning.
// Incremental/heap tie choices remain a fast topology proxy, not exact DRT.
inline bool kept_rects(const std::vector<Box>& boxes, const Pins& pins, int lo, int hi,
                       std::vector<Box>& result, bool incremental = false,
                       Components* components = nullptr, const PinIndex* prepared_pins = nullptr,
                       GuideReplayBranch* branch = nullptr) {
    if(branch)*branch=GuideReplayBranch::Unsupported;
    std::vector<Box> selected;
    if(kept_rects_stage(boxes,pins,lo,hi,selected,incremental,components,prepared_pins,true)) {
        if(branch)*branch=GuideReplayBranch::ViaAccess;
    } else {
        if(components)return false;
        selected.clear();
        if(!kept_rects_stage(boxes,pins,lo,hi,selected,incremental,nullptr,prepared_pins,false))return false;
        if(branch)*branch=GuideReplayBranch::M1Lateral;
    }
    result.insert(result.end(),selected.begin(),selected.end());
    return true;
}
struct Graph {
    struct Edge {
        int to;
        double r, c;
    };
    std::vector<Cell> cells;
    std::vector<std::vector<Edge>> adj;
    std::unordered_map<Cell, int, CellHash> index;
    int node(Cell c) {
        auto it = index.find(c);
        if (it != index.end())
            return it->second;
        int n = int(cells.size());
        cells.push_back(c);
        adj.emplace_back();
        index.emplace(c, n);
        return n;
    }
    void edge(int a, int b, double r, double c) {
        for (auto &e : adj[a])
            if (e.to == b) {
                e.r = r;
                e.c = c;
                return;
            }
        adj[a].push_back({b, r, c});
    }
    void link(Cell a, Cell b, double r, double c) {
        int x = node(a), y = node(b);
        edge(x, y, r, c);
        edge(y, x, r, c);
    }
};
inline std::vector<std::pair<Cell, double>> elmore(const std::vector<Box> &boxes, const Pins &pins,
                                                   const std::vector<double> &caps, int root,
                                                   const Rc &rc, double* total_cap_ff = nullptr,
                                                   timing::RouteRcTree* tree = nullptr,
                                                   bool canonical = false) {
    if (total_cap_ff) *total_cap_ff = std::numeric_limits<double>::quiet_NaN();
    if (tree) *tree = {};
    Graph g;
    for (auto b : boxes) {
        const double r = (horizontal(b.L) ? rc.rh : rc.rv) * rc.um,
                     c = (horizontal(b.L) ? rc.ch : rc.cv) * rc.um;
        if (canonical && b.x1 != b.x2 && b.y1 != b.y2) {
            // A coalesced two-dimensional guide covers every preferred-track
            // row/column. Taking only its first edge can disconnect downstream
            // pins even though the published guide has continuous coverage.
            if (horizontal(b.L)) {
                for (int y=b.y1;y<=b.y2;++y)
                    for (int x=b.x1;x<b.x2;++x)
                        g.link({x,y,b.L},{x+1,y,b.L},r,c);
            } else {
                for (int x=b.x1;x<=b.x2;++x)
                    for (int y=b.y1;y<b.y2;++y)
                        g.link({x,y,b.L},{x,y+1,b.L},r,c);
            }
        } else if (b.x1 != b.x2)
            for (int x = b.x1; x < b.x2; ++x)
                g.link({x, b.y1, b.L}, {x + 1, b.y1, b.L}, r, c);
        else if (b.y1 != b.y2)
            for (int y = b.y1; y < b.y2; ++y)
                g.link({b.x1, y, b.L}, {b.x1, y + 1, b.L}, r, c);
        else
            g.node({b.x1, b.y1, b.L});
    }
    for (size_t i = 0; i < g.cells.size(); ++i) {
        auto c = g.cells[i];
        Cell up{c[0], c[1], c[2] + 2};
        if (g.index.count(up))
            g.link(c, up, rc.via, rc.via_c);
    }
    std::vector<int> at(pins.size(), -1);
    for (size_t k = 0; k < pins.size(); ++k)
        for (auto c : pins[k]) {
            auto it = g.index.find(c);
            if (it == g.index.end())
                continue;
            if (at[k] < 0)
                at[k] = it->second;
            else
                g.link(g.cells[at[k]], c, 0.0, 0.0);
        }
    if (root < 0 || root >= int(at.size()) || at[root] < 0)
        return {};
    if (canonical)
        for (auto& adjacent : g.adj)
            std::sort(adjacent.begin(),adjacent.end(),[&](const auto& a,const auto& b) {
                return g.cells[a.to] < g.cells[b.to];
            });
    const int n = int(g.cells.size()), r = at[root];
    std::vector<int> par(n, -2), order{r};
    std::vector<double> pr(n), pc(n), load(n), sub(n), el(n);
    par[r] = -1;
    for (size_t i = 0; i < order.size(); ++i)
        for (auto e : g.adj[order[i]])
            if (par[e.to] == -2) {
                par[e.to] = order[i];
                pr[e.to] = e.r;
                pc[e.to] = e.c;
                order.push_back(e.to);
            }
    for (size_t k = 0; k < at.size(); ++k)
        if (int(k) != root && at[k] >= 0)
            load[at[k]] += caps[k];
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        int u = *it;
        sub[u] += load[u];
        if (par[u] >= 0)
            sub[par[u]] += sub[u] + pc[u];
    }
    for (size_t i = 1; i < order.size(); ++i) {
        int u = order[i];
        el[u] = el[par[u]] + 1e-3 * pr[u] * (pc[u] / 2 + sub[u]);
    }
    if (total_cap_ff) *total_cap_ff = sub[r];
    if (tree) {
        // Export the SAME ordered BFS tree used by the guide delay model.
        // No second geometry walk and no change to the legacy tie order.
        std::vector<int> index(n, -1);
        tree->nodes.resize(order.size());
        for (size_t i = 0; i < order.size(); ++i) {
            const int u = order[i];
            index[u] = int(i);
            auto& node = tree->nodes[i];
            const Cell c = g.cells[u];
            node.at = {c[2], c[0], c[1]};
            node.parent = par[u] < 0 ? -1 : index[par[u]];
            node.r_ohm = pr[u]; node.c_ff = pc[u]; node.pin_c_ff = load[u];
            node.kind = node.parent >= 0 &&
                tree->nodes[node.parent].at.layer != node.at.layer
                    ? timing::SegmentKind::Via : timing::SegmentKind::Wire;
        }
        for (int node : at) tree->pin_node.push_back(node < 0 ? -1 : index[node]);
        tree->driver_pin = root;
        timing::updateRcTiming(*tree);
    }
    std::vector<std::pair<Cell, double>> out;
    out.reserve(order.size());
    for (int u : order)
        out.push_back({g.cells[u], el[u]});
    return out;
}
} // namespace f3dgr::guide_post
