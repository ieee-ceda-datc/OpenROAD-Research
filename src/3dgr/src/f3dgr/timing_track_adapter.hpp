#pragma once

#include "integration.hpp"
#include "timing_track_plan.hpp"
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cstring>
#include <cstdint>

namespace f3dgr::track_plan {

struct SubnetIdentity {
    int plan_net = -1, original_net = -1, solution_net = -1, subnet = -1;
    std::string name, role;
    int fixed_anchors = 0, forest_components = 0;
};
struct SkippedSubnet { SubnetIdentity identity; std::string reason; };
struct PlanningBundle {
    Input input;
    std::vector<SubnetIdentity> identities;
    std::vector<SkippedSubnet> skipped;
    std::vector<std::string> notes;
    std::string reason;
};

namespace input_archive {
inline constexpr char magic[16] = {'F','3','D','G','R','_','T','A','_','I','N','P','U','T',0,0};
struct Writer {
    std::ostream& out;
    void u64(std::uint64_t value) { for(int i=0;i<8;++i) {out.put(static_cast<char>(value&255));value>>=8;} }
    void integer(int value) {
        auto bits=static_cast<std::uint32_t>(value);
        for(int i=0;i<4;++i) {out.put(static_cast<char>(bits&255));bits>>=8;}
    }
    void real(double value) {std::uint64_t bits;std::memcpy(&bits,&value,sizeof(bits));u64(bits);}
    void point(const Point& p) {integer(p.layer);integer(p.x_dbu);integer(p.y_dbu);}
    void endpoint(const Endpoint& e) {integer(e.trunk);integer(e.end);point(e.fixed);}
    void coordinates(const std::vector<int>& values) {u64(values.size());for(int x:values)integer(x);}
};
struct Reader {
    std::istream& in;
    std::uint64_t remaining=0;
    bool valid=true;
    std::uint64_t bits(int count) {
        if(!valid || remaining<static_cast<unsigned>(count)) {valid=false;return 0;}
        std::uint64_t value=0;
        for(int i=0;i<count;++i) {const int byte=in.get();if(byte<0){valid=false;return 0;}value|=std::uint64_t(byte)<<(8*i);}
        remaining-=count;return value;
    }
    int integer() {const auto raw=static_cast<std::uint32_t>(bits(4));std::int32_t value;std::memcpy(&value,&raw,sizeof(value));return value;}
    double real() {const auto raw=bits(8);double value;std::memcpy(&value,&raw,sizeof(value));return value;}
    std::size_t count(std::uint64_t minimum_bytes) {
        const auto value=bits(8);
        if(!valid || value>remaining/minimum_bytes || value>std::numeric_limits<std::size_t>::max()) {valid=false;return 0;}
        return static_cast<std::size_t>(value);
    }
    Point point() {Point p;p.layer=integer();p.x_dbu=integer();p.y_dbu=integer();return p;}
    Endpoint endpoint() {Endpoint e;e.trunk=integer();e.end=integer();e.fixed=point();return e;}
    void coordinates(std::vector<int>& values) {values.resize(count(4));for(int& x:values)x=integer();}
};
} // namespace input_archive

// Versioned, little-endian archive of exactly the callback-free planner input
// and all configuration fields. A saved production image can be replayed
// without rerunning global routing, STA, or the Problem/Solution conversion.
inline bool writeTrackPlanningInput(const Input& input, const Config& config,
                                    const std::string& path, std::string* error=nullptr) {
    std::ofstream out(path,std::ios::binary);
    if(!out) {if(error)*error="cannot_open_track_input";return false;}
    out.write(input_archive::magic,16);input_archive::Writer w{out};w.integer(1);
    for(double value:{config.usage_weight,config.adjacent_price,config.via_cost_um,
                      config.resistance_cost,config.capacitance_cost})w.real(value);
    w.integer(config.max_panel_candidates);w.integer(config.relaxation_track_radius);
    w.integer(config.max_connector_layers_per_direction);w.integer(config.relax_panels?1:0);
    w.real(input.dbu_per_um);w.u64(input.layers.size());
    for(const auto& l:input.layers) {
        w.integer(l.id);w.integer(l.die);w.integer(l.direction);
        w.coordinates(l.track_x_dbu);w.coordinates(l.track_y_dbu);
        w.real(l.resistance_ohm_per_um);w.real(l.capacitance_ff_per_um);
        w.real(l.via_above_resistance_ohm);w.real(l.via_above_capacitance_ff);
    }
    w.u64(input.nets.size());
    for(const auto& n:input.nets) {
        w.integer(n.id);w.real(n.criticality);w.u64(n.trunks.size());
        for(const auto& t:n.trunks) {
            w.integer(t.id);w.integer(t.layer);w.point(t.from);w.point(t.to);
            w.integer(t.parent_trunk);w.integer(t.panel_low_dbu);w.integer(t.panel_high_dbu);
        }
        w.u64(n.connections.size());
        for(const auto& c:n.connections) {w.integer(c.id);w.endpoint(c.a);w.endpoint(c.b);}
    }
    w.u64(input.blockages.size());
    for(const auto& b:input.blockages) {w.integer(b.layer);w.integer(b.track_dbu);w.integer(b.low_dbu);w.integer(b.high_dbu);}
    out.flush();if(!out){if(error)*error="cannot_write_track_input";return false;}
    if(error)error->clear();
    return true;
}

inline bool readTrackPlanningInput(const std::string& path, Input& input, Config& config,
                                   std::string* error=nullptr) {
    const auto fail=[&](const char* reason){if(error)*error=reason;return false;};
    std::ifstream in(path,std::ios::binary);
    if(!in)return fail("cannot_open_track_input");
    in.seekg(0,std::ios::end);const auto size=in.tellg();in.seekg(0);
    if(size<20)return fail("truncated_track_input");
    char header[16];in.read(header,16);
    if(std::memcmp(header,input_archive::magic,16)!=0)return fail("invalid_track_input_magic");
    input_archive::Reader r{in,static_cast<std::uint64_t>(size)-16,true};
    if(r.integer()!=1)return fail("unsupported_track_input_version");
    Input decoded;Config settings;
    settings.usage_weight=r.real();settings.adjacent_price=r.real();settings.via_cost_um=r.real();
    settings.resistance_cost=r.real();settings.capacitance_cost=r.real();
    settings.max_panel_candidates=r.integer();settings.relaxation_track_radius=r.integer();
    settings.max_connector_layers_per_direction=r.integer();const int relax=r.integer();
    if(relax<0 || relax>1)return fail("invalid_track_input_boolean");
    settings.relax_panels=relax!=0;
    decoded.dbu_per_um=r.real();decoded.layers.resize(r.count(60));
    for(auto& l:decoded.layers) {
        l.id=r.integer();l.die=r.integer();l.direction=r.integer();
        r.coordinates(l.track_x_dbu);r.coordinates(l.track_y_dbu);
        l.resistance_ohm_per_um=r.real();l.capacitance_ff_per_um=r.real();
        l.via_above_resistance_ohm=r.real();l.via_above_capacitance_ff=r.real();
    }
    decoded.nets.resize(r.count(28));
    for(auto& n:decoded.nets) {
        n.id=r.integer();n.criticality=r.real();n.trunks.resize(r.count(44));
        for(auto& t:n.trunks) {
            t.id=r.integer();t.layer=r.integer();t.from=r.point();t.to=r.point();
            t.parent_trunk=r.integer();t.panel_low_dbu=r.integer();t.panel_high_dbu=r.integer();
        }
        n.connections.resize(r.count(44));
        for(auto& c:n.connections) {c.id=r.integer();c.a=r.endpoint();c.b=r.endpoint();}
    }
    decoded.blockages.resize(r.count(16));
    for(auto& b:decoded.blockages) {b.layer=r.integer();b.track_dbu=r.integer();b.low_dbu=r.integer();b.high_dbu=r.integer();}
    if(!r.valid || r.remaining!=0)return fail("invalid_track_input_length");
    input=std::move(decoded);config=settings;if(error)error->clear();
    return true;
}

namespace adapter_detail {
using Key = std::tuple<int,int,int>; // zero-based DB layer, GCell x, GCell y
struct Edge { int a = -1, b = -1; bool preferred = false; };
inline int other(const Edge& edge, int node) { return edge.a == node ? edge.b : edge.a; }
inline bool finiteNonnegative(double value) { return std::isfinite(value) && value >= 0.0; }
inline std::string field(std::string value) {
    for (char& c : value) if (c == '\t' || c == '\n' || c == '\r') c = ' ';
    return value;
}
} // namespace adapter_detail

// Centers use the router's local DBU frame. Add the exported OpenROAD grid
// origin exactly once here; physical tracks are already absolute DBU.
inline PlanningBundle makeTrackPlanningInput(
    const embedded::Problem& problem, const api::Solution& solution,
    const std::vector<int>& x_centers, const std::vector<int>& y_centers,
    const std::vector<int>& x_widths, const std::vector<int>& y_widths) {
    using namespace adapter_detail;
    PlanningBundle bundle;
    bundle.input.dbu_per_um = problem.db_units_per_micron;
    bundle.notes.push_back("local_track_and_RC_estimate; guide_consumer_tracks_are_not_forced");
    bundle.notes.push_back("router_local_centers_plus_exported_grid_origin; tracks_are_absolute_DBU");
    if (problem.db_units_per_micron <= 0 || problem.x_grids <= 0 || problem.y_grids <= 0 ||
        x_centers.size() != static_cast<std::size_t>(problem.x_grids) ||
        y_centers.size() != static_cast<std::size_t>(problem.y_grids) ||
        x_widths.size() != x_centers.size() || y_widths.size() != y_centers.size() ||
        problem.three_d.layer_to_die.size() != problem.layers.size()) {
        bundle.reason = "invalid_grid_or_layer_dimensions"; return bundle;
    }
    if (!std::is_sorted(x_centers.begin(), x_centers.end()) ||
        !std::is_sorted(y_centers.begin(), y_centers.end()) ||
        std::any_of(x_widths.begin(), x_widths.end(), [](int x) { return x <= 0; }) ||
        std::any_of(y_widths.begin(), y_widths.end(), [](int y) { return y <= 0; })) {
        bundle.reason = "invalid_grid_coordinates"; return bundle;
    }
    bool fallback_wire = false, missing_via = false;
    for (int l = 0; l < static_cast<int>(problem.layers.size()); ++l) {
        const auto& source = problem.layers[l];
        Layer layer;
        layer.id = l; layer.die = problem.three_d.layer_to_die[l]; layer.direction = source.direction;
        layer.track_x_dbu = source.track_x_dbu; layer.track_y_dbu = source.track_y_dbu;
        for (auto* tracks : {&layer.track_x_dbu, &layer.track_y_dbu}) {
            std::sort(tracks->begin(), tracks->end());
            tracks->erase(std::unique(tracks->begin(), tracks->end()), tracks->end());
        }
        const bool timing_r = l < static_cast<int>(problem.timing.layer_r_ohm_per_um.size()) &&
            finiteNonnegative(problem.timing.layer_r_ohm_per_um[l]);
        const bool timing_c = l < static_cast<int>(problem.timing.layer_c_ff_per_um.size()) &&
            finiteNonnegative(problem.timing.layer_c_ff_per_um[l]);
        layer.resistance_ohm_per_um = timing_r ? problem.timing.layer_r_ohm_per_um[l] :
            (source.width > 0 ? source.resistance_per_square / source.width : -1);
        layer.capacitance_ff_per_um = timing_c ? problem.timing.layer_c_ff_per_um[l] :
            // Embedded LEF/ODB capacitance is pF/um^2 (including the
            // width-normalized edge term); planning reports fF/um.
            1000.0 * source.capacitance_per_square_distance * source.width;
        fallback_wire = fallback_wire || !timing_r || !timing_c;
        if (l + 1 < static_cast<int>(problem.layers.size()) &&
            layer.die == problem.three_d.layer_to_die[l+1]) {
            const bool have_r = l < static_cast<int>(problem.timing.via_r_ohm.size()) &&
                finiteNonnegative(problem.timing.via_r_ohm[l]);
            const bool have_c = l < static_cast<int>(problem.timing.via_c_ff.size()) &&
                finiteNonnegative(problem.timing.via_c_ff[l]);
            if (have_r) layer.via_above_resistance_ohm = problem.timing.via_r_ohm[l];
            if (have_c) layer.via_above_capacitance_ff = problem.timing.via_c_ff[l];
            missing_via = missing_via || !have_r || !have_c;
        }
        if (layer.die < 0 || layer.direction < 0 || layer.direction > 1 ||
            !finiteNonnegative(layer.resistance_ohm_per_um) ||
            !finiteNonnegative(layer.capacitance_ff_per_um)) {
            bundle.reason = "invalid_layer_technology"; return bundle;
        }
        bundle.input.layers.push_back(std::move(layer));
    }
    if (fallback_wire) bundle.notes.push_back("wire_RC_falls_back_to_embedded_layer_technology; capacitance_pF_to_fF_x1000");
    if (missing_via) bundle.notes.push_back("unavailable_ordinary_cut_RC_is_zero_in_estimate");
    std::vector<double> severity(problem.nets.size(), 0.0), ranks;
    std::vector<std::map<std::string,int>> terminal_roots(problem.nets.size());
    for (int n = 0; n < static_cast<int>(problem.nets.size()); ++n) {
        for (const auto& terminal : problem.nets[n].terminals) {
            if (!terminal.is_hbt_boundary && std::isfinite(terminal.slack))
                severity[n] = std::max(severity[n], -terminal.slack);
            terminal_roots[n][terminal.name] = terminal.is_hbt_boundary
                ? (terminal.is_driver ? 2 : 3) : (terminal.is_driver ? 1 : 0);
        }
        if (severity[n] > 0) ranks.push_back(severity[n]);
    }
    std::sort(ranks.begin(), ranks.end());
    auto criticality = [&](int n) {
        if (!(severity[n] > 0) || ranks.empty()) return 0.0;
        const double rank = std::upper_bound(ranks.begin(), ranks.end(), severity[n]) - ranks.begin();
        const double scaled = rank / static_cast<double>(ranks.size());
        return scaled * scaled;
    };
    int next_id = 0;
    for (int sn = 0; sn < static_cast<int>(solution.nets.size()); ++sn) {
        const auto& routed = solution.nets[sn];
        for (int ss = 0; ss < static_cast<int>(routed.subnets.size()); ++ss) {
            const auto& subnet = routed.subnets[ss];
            SubnetIdentity identity{next_id++, routed.original_net_id, sn, ss,
                routed.original_net_name, api::subNetRoleName(subnet.role), 0, 0};
            std::string reason;
            if (identity.original_net < 0 || identity.original_net >= static_cast<int>(problem.nets.size()))
                reason = "invalid_original_net_id";
            if (!reason.empty()) { bundle.skipped.push_back({identity, reason}); continue; }
            const auto& root_kinds = terminal_roots[identity.original_net];
            std::map<Key,int> node_index;
            std::vector<Key> nodes;
            std::vector<Edge> edges;
            std::map<std::pair<int,int>,int> edge_index;
            std::set<int> anchors;
            std::vector<int> true_roots, boundary_drivers, boundary_roots;
            auto valid = [&](const api::GridPoint& p) {
                return p.layer > 0 && p.layer <= static_cast<int>(problem.layers.size()) &&
                    p.x >= 0 && p.x < problem.x_grids && p.y >= 0 && p.y < problem.y_grids;
            };
            auto node = [&](const api::GridPoint& p) {
                const Key key{p.layer - 1, p.x, p.y};
                const auto [it, inserted] = node_index.emplace(key, static_cast<int>(nodes.size()));
                if (inserted) nodes.push_back(key);
                return it->second;
            };
            auto add_anchor = [&](const api::GridPoint& p, int root_kind) {
                if (!valid(p)) { reason = "invalid_anchor"; return; }
                if (subnet.die >= 0 && problem.three_d.layer_to_die[p.layer-1] != subnet.die) {
                    reason = "anchor_die_mismatch"; return;
                }
                const int id = node(p); anchors.insert(id);
                if (root_kind == 1) true_roots.push_back(id);
                if (root_kind == 2) boundary_drivers.push_back(id);
                if (root_kind == 3) boundary_roots.push_back(id);
            };
            for (const auto& terminal : subnet.terminals) {
                const auto found = root_kinds.find(terminal.name);
                const int root_kind = found == root_kinds.end() ? 0 : found->second;
                add_anchor(terminal.access, root_kind);
            }
            for (const auto& hbt : routed.hbts) {
                if (hbt.first_role != subnet.role && hbt.second_role != subnet.role) continue;
                for (const auto& landing : {hbt.lower, hbt.upper})
                    if (valid(landing) && (subnet.die < 0 ||
                        problem.three_d.layer_to_die[landing.layer-1] == subnet.die))
                        add_anchor(landing, 3);
            }
            auto add_edge = [&](api::GridPoint a, api::GridPoint b, bool preferred) {
                int u = node(a), v = node(b); if (u == v) return;
                if (u > v) std::swap(u, v);
                const auto [it, inserted] = edge_index.emplace(std::make_pair(u,v), static_cast<int>(edges.size()));
                if (inserted) edges.push_back({u,v,preferred});
                else edges[it->second].preferred = edges[it->second].preferred && preferred;
            };
            for (const auto& segment : subnet.segments) {
                auto a = segment.begin; const auto b = segment.end;
                if (!valid(a) || !valid(b)) { reason = "invalid_segment_coordinate"; break; }
                const int first_die = problem.three_d.layer_to_die[a.layer-1];
                if ((subnet.die >= 0 && first_die != subnet.die) ||
                    first_die != problem.three_d.layer_to_die[b.layer-1]) {
                    reason = "cross_die_ordinary_segment"; break;
                }
                const int changing = (a.layer != b.layer) + (a.x != b.x) + (a.y != b.y);
                if (changing > 1) { reason = "non_axis_aligned_segment"; break; }
                if (changing == 0) { node(a); continue; }
                const bool horizontal = a.layer == b.layer && a.x != b.x;
                const bool preferred = a.layer == b.layer && segment.kind == api::SegmentKind::Wire &&
                    problem.layers[a.layer-1].direction == (horizontal ? 0 : 1);
                while (!(a == b)) {
                    auto next = a;
                    if (a.layer != b.layer) next.layer += a.layer < b.layer ? 1 : -1;
                    else if (a.x != b.x) next.x += a.x < b.x ? 1 : -1;
                    else next.y += a.y < b.y ? 1 : -1;
                    if (problem.three_d.layer_to_die[next.layer-1] != first_die) {
                        reason = "cross_die_ordinary_via"; break;
                    }
                    add_edge(a, next, preferred); a = next;
                }
                if (!reason.empty()) break;
            }
            if (!reason.empty()) { bundle.skipped.push_back({identity, reason}); continue; }
            if (nodes.empty()) { bundle.skipped.push_back({identity,"empty_subnet"}); continue; }
            std::vector<std::vector<int>> adjacency(nodes.size());
            for (int e = 0; e < static_cast<int>(edges.size()); ++e) {
                adjacency[edges[e].a].push_back(e); adjacency[edges[e].b].push_back(e);
            }
            auto point = [&](int n) {
                const auto [l,x,y] = nodes[n];
                return Point{l,x_centers[x]+problem.grid_origin_x_dbu,y_centers[y]+problem.grid_origin_y_dbu};
            };
            auto compressible = [&](int n, bool preferred) {
                if (anchors.count(n) || adjacency[n].size() != 2) return false;
                const auto& a = edges[adjacency[n][0]]; const auto& b = edges[adjacency[n][1]];
                if (a.preferred != preferred || b.preferred != preferred) return false;
                const auto [l,x,y] = nodes[n];
                const auto [la,xa,ya] = nodes[other(a,n)];
                const auto [lb,xb,yb] = nodes[other(b,n)];
                return (l == la && l == lb && ((x == xa && x == xb) || (y == ya && y == yb))) ||
                    (!preferred && x == xa && x == xb && y == ya && y == yb);
            };
            Net net; net.id = identity.plan_net; net.criticality = criticality(identity.original_net);
            std::vector<std::vector<Endpoint>> incidence(nodes.size());
            std::vector<int> edge_trunk(edges.size(), -1);
            std::vector<unsigned char> used(edges.size(), 0);
            auto path_end = [&](int start, int first_edge, bool preferred, std::vector<int>& path) {
                int at = start, e = first_edge;
                while (true) {
                    used[e] = 1; path.push_back(e); at = other(edges[e], at);
                    if (!compressible(at, preferred)) break;
                    const int next = adjacency[at][0] == e ? adjacency[at][1] : adjacency[at][0];
                    if (used[next]) break;
                    e = next;
                }
                return at;
            };
            for (int start = 0; start < static_cast<int>(nodes.size()); ++start) {
                if (compressible(start, true)) continue;
                for (int e : adjacency[start]) if (edges[e].preferred && !used[e]) {
                    std::vector<int> path;
                    const int end = path_end(start,e,true,path);
                    const auto [l,x,y] = nodes[start];
                    const bool horizontal = problem.layers[l].direction == 0;
                    const int center = horizontal ? y_centers[y]+problem.grid_origin_y_dbu :
                        x_centers[x]+problem.grid_origin_x_dbu;
                    const int width = horizontal ? y_widths[y] : x_widths[x];
                    Trunk trunk; trunk.id = static_cast<int>(net.trunks.size()); trunk.layer = l;
                    trunk.from = point(start); trunk.to = point(end);
                    trunk.panel_low_dbu = center - width/2;
                    trunk.panel_high_dbu = center + (width-1)/2;
                    for (int unit : path) edge_trunk[unit] = trunk.id;
                    incidence[start].push_back({trunk.id,0,{}});
                    incidence[end].push_back({trunk.id,1,{}});
                    net.trunks.push_back(trunk);
                }
            }
            auto hub = [&](int n) {
                return !anchors.count(n) && !incidence[n].empty() ? incidence[n].front() : Endpoint{-1,0,point(n)};
            };
            auto connect = [&](Endpoint a, Endpoint b) {
                net.connections.push_back({static_cast<int>(net.connections.size()),a,b});
            };
            for (int n = 0; n < static_cast<int>(nodes.size()); ++n) {
                const auto center = hub(n);
                for (std::size_t i = anchors.count(n) ? 0 : 1; i < incidence[n].size(); ++i)
                    connect(center, incidence[n][i]);
            }
            for (int start = 0; start < static_cast<int>(nodes.size()); ++start) {
                if (compressible(start, false)) continue;
                for (int e : adjacency[start]) if (!edges[e].preferred && !used[e]) {
                    std::vector<int> path;
                    const int end = path_end(start,e,false,path);
                    connect(hub(start),hub(end));
                }
            }
            if (std::find(used.begin(), used.end(), 0) != used.end()) {
                bundle.skipped.push_back({identity,"unrooted_geometry_cycle"}); continue;
            }
            // Traverse physical unit edges, carrying the nearest upstream
            // trunk through via and nonpreferred connectors. Roots are real
            // drivers, then fixed HBT landings, then remaining forest pieces.
            std::vector<int> roots = true_roots;
            roots.insert(roots.end(), boundary_drivers.begin(), boundary_drivers.end());
            roots.insert(roots.end(), boundary_roots.begin(), boundary_roots.end());
            for (int n = 0; n < static_cast<int>(nodes.size()); ++n) roots.push_back(n);
            std::vector<unsigned char> visited(nodes.size(),0), assigned(net.trunks.size(),0);
            for (int root : roots) if (!visited[root]) {
                ++identity.forest_components;
                std::queue<std::pair<int,int>> queue;
                queue.push({root,-1}); visited[root] = 1;
                while (!queue.empty()) {
                    const auto [at,parent] = queue.front(); queue.pop();
                    for (int e : adjacency[at]) {
                        const int next = other(edges[e],at); if (visited[next]) continue;
                        const int trunk = edge_trunk[e];
                        int last = parent;
                        if (trunk >= 0) {
                            if (!assigned[trunk]) {
                                net.trunks[trunk].parent_trunk = parent == trunk ? -1 : parent;
                                assigned[trunk] = 1;
                            }
                            last = trunk;
                        }
                        visited[next] = 1; queue.push({next,last});
                    }
                }
            }
            identity.fixed_anchors = static_cast<int>(anchors.size());
            bundle.identities.push_back(identity); bundle.input.nets.push_back(std::move(net));
        }
    }
    return bundle;
}

inline bool writeTrackPlanReport(const PlanningBundle& bundle, const Result& result,
                                 const std::string& path) {
    std::vector<char> output_buffer(1024*1024);
    std::ofstream out;
    out.rdbuf()->pubsetbuf(output_buffer.data(),static_cast<std::streamsize>(output_buffer.size()));
    out.open(path); if (!out) return false;
    out << std::setprecision(17);
    out << "record\tplan_net\toriginal_net\tname\tsubnet\trole\tstatus\tdetail\ttrunk\tlayer_db\ttrack_dbu\tx0_dbu\ty0_dbu\tx1_dbu\ty1_dbu\twire_um\tR_ohm\tC_ff\tvia_count\taccess_wire_um\toverlap_um\tadjacent_overlap_um\tconnector_wire_um\n";
    std::map<int,const SubnetIdentity*> identities;
    for (const auto& identity : bundle.identities) identities.emplace(identity.plan_net,&identity);
    for (const auto& skip : bundle.skipped) identities.emplace(skip.identity.plan_net,&skip.identity);
    // Format independent bounded row chunks, then emit them in the original
    // record order. Every field uses the same stream precision and escaping.
    const auto render = [&](std::ostream& out, int kind, std::size_t begin, std::size_t end) {
    auto endrow = [&](int vias = -1, double access = -1, double overlap = -1,
                      double adjacent = -1, double connector = -1) {
        out << '\t'; if (vias >= 0) out << vias;
        for (double value : {access,overlap,adjacent,connector}) {
            out << '\t'; if (value >= 0) out << value;
        }
        out << '\n';
    };
    auto prefix = [&](const char* record, int id, const char* status, const std::string& detail) {
        // Subnet rows are the identity table. Geometry rows reference plan_net
        // rather than repeating long original net names on every local piece.
        const auto found = std::strcmp(record,"subnet")==0 ? identities.find(id) : identities.end();
        const SubnetIdentity* identity = found == identities.end() ? nullptr : found->second;
        out << record << '\t' << id << '\t' << (identity ? identity->original_net : -1) << '\t'
            << (identity ? adapter_detail::field(identity->name) : "") << '\t'
            << (identity ? identity->subnet : -1) << '\t' << (identity ? identity->role : "") << '\t'
            << status << '\t' << adapter_detail::field(detail);
    };
        if (kind==0) {
    prefix("summary",-1,result.valid && bundle.reason.empty() ? "estimate" : "invalid",
           bundle.reason.empty() ? result.reason : bundle.reason); out << "\t\t\t\t\t\t\t\t\t\t"; endrow();
    for (const auto& note : bundle.notes) { prefix("note",-1,"scope",note); out << "\t\t\t\t\t\t\t\t\t\t"; endrow(); }
    prefix("note",-1,"schema","geometry_identity_via_plan_net; original_identity_is_in_subnet_rows");
    out << "\t\t\t\t\t\t\t\t\t\t"; endrow();
    for (const auto& skip : bundle.skipped) { prefix("subnet",skip.identity.plan_net,"skipped",skip.reason); out << "\t\t\t\t\t\t\t\t\t\t"; endrow(); }
        } else if (kind==1) {
    for (std::size_t row=begin;row<end;++row) { const auto& net=result.nets[row];
        prefix("subnet",net.net,net.valid ? "estimate" : "unsupported",net.reason+
            " trunks="+std::to_string(net.trunks)+" connectors="+std::to_string(net.connectors)+
            " vias="+std::to_string(net.via_count));
        out << "\t\t\t\t\t\t\t\t" << net.wire_um << '\t' << net.resistance_ohm << '\t' << net.capacitance_ff;
        endrow(net.via_count,net.access_wire_um,net.overlap_um,net.adjacent_overlap_um,net.connector_wire_um);
    }
        } else if (kind==2) {
    for (std::size_t row=begin;row<end;++row) { const auto& a=result.assignments[row];
        prefix("trunk",a.net,"assigned",a.relaxed ? "relaxed_panel" : "initial_panel");
        out << '\t' << a.trunk << '\t' << a.layer << '\t' << a.track_dbu << '\t'
            << a.from.x_dbu << '\t' << a.from.y_dbu << '\t' << a.to.x_dbu << '\t' << a.to.y_dbu << "\t\t\t";
        endrow(-1,-1,a.overlap_um,a.adjacent_overlap_um);
    }
        } else {
    for (std::size_t row=begin;row<end;++row) { const auto& c=result.connections[row];
        prefix("connection",c.net,c.valid ? "estimate" : "unsupported",std::to_string(c.connection)+":"+c.reason);
        out << "\t\t" << c.from.layer << "\t\t" << c.from.x_dbu << '\t' << c.from.y_dbu
            << '\t' << c.to.x_dbu << '\t' << c.to.y_dbu << '\t' << c.wire_um
            << '\t' << c.resistance_ohm << '\t' << c.capacitance_ff;
        endrow(c.via_count,c.access_wire_um,-1,-1,c.wire_um);
        for (int i = 0; i < static_cast<int>(c.segments.size()); ++i) {
            const auto& segment = c.segments[i];
            prefix("connector_segment",c.net,"estimated_geometry",std::to_string(c.connection)+":"+
                std::to_string(i)+(segment.access_stub ? ":access_stub" : ":track_or_via"));
            out << "\t\t" << segment.from.layer << ':' << segment.to.layer << "\t\t"
                << segment.from.x_dbu << '\t' << segment.from.y_dbu << '\t'
                << segment.to.x_dbu << '\t' << segment.to.y_dbu << "\t\t\t";
            endrow();
        }
    }
        }
    };
    render(out,0,0,0);
    const auto emit = [&](int kind,std::size_t count) {
        constexpr std::size_t rows_per_chunk=1024, chunks_per_batch=16;
        for (std::size_t first=0;first<count;first+=rows_per_chunk*chunks_per_batch) {
            const std::size_t last=std::min(count,first+rows_per_chunk*chunks_per_batch);
            const int chunks=static_cast<int>((last-first+rows_per_chunk-1)/rows_per_chunk);
            std::vector<std::string> formatted(chunks);
            std::vector<std::exception_ptr> failures(chunks);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(chunks > 1)
#endif
            for (int chunk=0;chunk<chunks;++chunk) {
                try {
                    std::ostringstream buffer; buffer << std::setprecision(17);
                    const std::size_t begin=first+static_cast<std::size_t>(chunk)*rows_per_chunk;
                    render(buffer,kind,begin,std::min(last,begin+rows_per_chunk));
                    formatted[chunk]=buffer.str();
                } catch (...) { failures[chunk]=std::current_exception(); }
            }
            for (int chunk=0;chunk<chunks;++chunk) {
                if (failures[chunk]) std::rethrow_exception(failures[chunk]);
                out.write(formatted[chunk].data(),static_cast<std::streamsize>(formatted[chunk].size()));
            }
        }
    };
    emit(1,result.nets.size());
    emit(2,result.assignments.size());
    emit(3,result.connections.size());
    return static_cast<bool>(out);
}

} // namespace f3dgr::track_plan
