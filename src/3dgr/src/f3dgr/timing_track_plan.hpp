#pragma once

// CoreFlow section 3.5: physical-track choice and trial connector estimates.
// This GRT-side plan does not force tracks in a downstream guide consumer.
// Coordinates are DBU; RC units are ohm and fF. Ordinary connectors stay on
// one die: mandatory HBT landing points must be supplied as fixed endpoints.
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr::track_plan {

struct Point { int layer = -1, x_dbu = 0, y_dbu = 0; };
struct Layer {
    int id = -1, die = 0, direction = 0; // 0 horizontal, 1 vertical
    std::vector<int> track_x_dbu, track_y_dbu;
    double resistance_ohm_per_um = 0.0, capacitance_ff_per_um = 0.0;
    // Ordinary cut from id to id+1, never a cross-die HBT.
    double via_above_resistance_ohm = 0.0, via_above_capacitance_ff = 0.0;
};
struct Trunk {
    int id = -1, layer = -1;
    Point from, to;
    int parent_trunk = -1; // Trunk ID, not vector index; multiple roots allowed.
    int panel_low_dbu = 0, panel_high_dbu = 0; // Orthogonal, inclusive.
};
struct Endpoint {
    int trunk = -1, end = 0; // -1 is a fixed anchor; otherwise trunk ID, end 0/1.
    Point fixed;
};
struct Connection { int id = -1; Endpoint a, b; };
struct Net {
    int id = -1;
    double criticality = 0.0;
    std::vector<Trunk> trunks;
    std::vector<Connection> connections;
};
struct Blockage {
    int layer = -1, track_dbu = 0;
    int low_dbu = 0, high_dbu = 0; // Interval along the track.
};
struct Input {
    double dbu_per_um = 1000.0;
    std::vector<Layer> layers;
    std::vector<Net> nets;
    std::vector<Blockage> blockages;
};
struct Config {
    double usage_weight = 1e6;
    double adjacent_price = 0.25;
    double via_cost_um = 1.0;
    double resistance_cost = 0.0, capacitance_cost = 0.0;
    // Zero evaluates every track in the initial panel. The default bounds
    // large physical panels; candidates remain actual tracks. Relaxation
    // visits a neighborhood beyond the panel and around the chosen track.
    int max_panel_candidates = 32, relaxation_track_radius = 8;
    // Trial routing uses nearest layers, as in the CoreFlow estimate. Zero
    // permits all same-die layers for standalone comparison.
    int max_connector_layers_per_direction = 2;
    bool relax_panels = true;
    // MYGR_TA1D (10-29): whole-net Elmore connector pricing for listed trunks.
    // Key (plan net id, trunk id) -> (dE/dR [ps/ohm], dE/dC [ps/fF]) of the
    // routed trunk edge in the net's full RC tree (TimingOwner reconnect model:
    // dE/dR = B_e (C_down + C_e/2), dE/dC = R_d sum w + sum_anc R_a B_a + ...).
    // A listed trunk's connector cost is r*R_conn + c*C_conn [ps] (vias and
    // layer jogs of the trial connector included; coupling C = 0, so the trunk's
    // own R, C do not change with its track). Empty map = CoreFlow Eq.(3).
    std::map<std::pair<int,int>, std::pair<double,double>> trunk_prices;
};
struct Segment { Point from, to; bool access_stub = false; };
struct ConnectionEstimate {
    int net = -1, connection = -1;
    bool valid = false;
    std::string reason;
    Point from, to;
    std::vector<Segment> segments;
    double wire_um = 0.0, access_wire_um = 0.0;
    int via_count = 0;
    double resistance_ohm = 0.0, capacitance_ff = 0.0;
};
struct Assignment {
    int net = -1, trunk = -1, layer = -1, track_dbu = 0;
    Point from, to;
    double cost = 0.0, overlap_um = 0.0, adjacent_overlap_um = 0.0;
    bool relaxed = false;
    // MYGR_TA1D only: connector dE [ps] at the chosen and at the routed track.
    bool priced = false;
    double connector_ps = 0.0, routed_connector_ps = 0.0;
};
struct NetEstimate {
    int net = -1;
    bool valid = false;
    std::string reason;
    int trunks = 0, connectors = 0, via_count = 0, relaxed_trunks = 0;
    double trunk_wire_um = 0.0, connector_wire_um = 0.0, wire_um = 0.0;
    double access_wire_um = 0.0, resistance_ohm = 0.0, capacitance_ff = 0.0;
    double overlap_um = 0.0, adjacent_overlap_um = 0.0;
};
struct Visit { int net = -1, trunk = -1, pass = 0; };
struct Result {
    bool valid = false; // Valid input; unsupported nets have individual reasons.
    std::string reason;
    std::vector<Assignment> assignments;
    std::vector<ConnectionEstimate> connections;
    std::vector<NetEstimate> nets;
    std::vector<Visit> processing_order;
};

inline Result plan(const Input& input, const Config& config = {});

namespace detail {
inline bool nonnegative(double x) { return std::isfinite(x) && x >= 0.0; }
inline double distance(int a, int b) { return std::abs(double(a) - double(b)); }
inline double overlap(int a, int b, int c, int d) {
    return std::max(0.0, std::min(double(b), double(d)) - std::max(double(a), double(c)));
}
inline int nearest(const std::vector<int>& tracks, int coordinate) {
    auto it = std::lower_bound(tracks.begin(), tracks.end(), coordinate);
    if (it == tracks.begin()) return *it;
    if (it == tracks.end()) return tracks.back();
    return distance(*std::prev(it), coordinate) <= distance(*it, coordinate) ? *std::prev(it) : *it;
}
// Integral of interval demand over compressed physical coordinates. A pair
// of endpoint updates represents an entire occupied span; overlap queries
// never scan unrelated trunks on the same track.
struct IntervalLedger {
    struct Value {
        long long count = 0, count_coordinate = 0;
        long double weighted = 0, weighted_coordinate = 0;
        Value& operator+=(const Value& b) {
            count += b.count; count_coordinate += b.count_coordinate;
            weighted += b.weighted; weighted_coordinate += b.weighted_coordinate;
            return *this;
        }
    };
    const std::vector<int>* coordinates = nullptr;
    std::vector<Value> tree;
    void add(int low, int high, double criticality, int sign) {
        if (tree.empty()) tree.resize(coordinates->size()+1);
        const auto endpoint = [&](int coordinate, int delta) {
            Value value; value.count = delta; value.count_coordinate = static_cast<long long>(delta)*coordinate;
            value.weighted = delta*(1.0L+criticality); value.weighted_coordinate = value.weighted*coordinate;
            std::size_t i = std::lower_bound(coordinates->begin(),coordinates->end(),coordinate)-coordinates->begin()+1;
            for (;i<tree.size();i+=i&-i) tree[i] += value;
        };
        endpoint(low,sign); endpoint(high,-sign);
    }
    std::pair<long long,long double> integral(int coordinate, std::size_t i) const {
        Value sum;
        for (;i>0;i-=i&-i) sum += tree[i];
        return {sum.count*coordinate-sum.count_coordinate,
                sum.weighted*coordinate-sum.weighted_coordinate};
    }
    std::pair<long long,long double> integral(int coordinate) const {
        return integral(coordinate, std::upper_bound(coordinates->begin(),coordinates->end(),coordinate)-coordinates->begin());
    }
    std::pair<double,double> overlap(int low, int high, std::size_t low_index, std::size_t high_index) const {
        if (tree.empty()) return {0,0};
        const auto a=integral(low,low_index), b=integral(high,high_index);
        const auto count=b.first-a.first;
        return {double(count), count == 0 ? 0.0 : double(b.second-a.second)};
    }
    std::pair<double,double> overlap(int low, int high) const {
        if (tree.empty()) return {0,0};
        const auto a=integral(low), b=integral(high);
        const auto count=b.first-a.first;
        return {double(count), count == 0 ? 0.0 : double(b.second-a.second)};
    }
};
struct TrackLookup {
    const std::vector<int>* values = nullptr;
    long long pitch = 0;
    bool uniform = true;
    std::size_t index(int track) const {
        if (uniform && values->size()>1)
            return static_cast<std::size_t>((static_cast<long long>(track)-values->front())/pitch);
        return std::lower_bound(values->begin(),values->end(),track)-values->begin();
    }
    int nearest(int coordinate) const {
        const auto& all=*values;
        if (!uniform) return detail::nearest(all,coordinate);
        if (all.size()==1 || coordinate<=all.front()) return all.front();
        if (coordinate>=all.back()) return all.back();
        const long long delta=static_cast<long long>(coordinate)-all.front();
        const long long lower=static_cast<long long>(all.front())+(delta/pitch)*pitch;
        return int(lower+(2*(delta%pitch)<=pitch ? 0 : pitch));
    }
};
struct Work {
    const Net* net = nullptr;
    std::map<int, int> index;
    std::vector<int> order;
    std::vector<std::vector<int>> connections;
    std::vector<Assignment> assignments;
    std::vector<bool> assigned;
    bool valid = false;
    bool occupied = false;
    std::string reason;
};

class Planner {
    const Input& input;
    const Config& config;
    std::map<int, Layer> layers;
    std::map<int,std::vector<int>> axis_coordinates;
    std::map<std::pair<int,int>,IntervalLedger> uses;
    // Stable map-node pointers indexed by actual track. Publishing updates the
    // pointer once; every candidate then queries the same authoritative ledger
    // without repeating three tree-map searches for current/neighbor tracks.
    std::map<int,std::vector<const IntervalLedger*>> track_uses;
    std::vector<Work> work;
    std::map<int,TrackLookup> track_lookups;
    struct ConnectorPattern { TrackLookup h, v; int hv_vias, vh_vias; };
    struct ConnectorLayers {
        std::vector<const Layer*> horizontal, vertical;
        std::vector<int> horizontal_vias, vertical_vias;
        std::vector<TrackLookup> horizontal_lookup, vertical_lookup;
        std::vector<ConnectorPattern> patterns;
        int direct_vias = -1;
    };
    mutable std::map<std::pair<int,int>,ConnectorLayers> connector_layers;

    const std::vector<int>& tracks(const Layer& l) const {
        return l.direction == 0 ? l.track_y_dbu : l.track_x_dbu;
    }
    double wiringCost(const ConnectionEstimate& e) const {
        return e.wire_um + config.via_cost_um * e.via_count +
               config.resistance_cost * e.resistance_ohm +
               config.capacitance_cost * e.capacitance_ff;
    }
    bool append(ConnectionEstimate& e, Point next, bool access, bool geometry) const {
        const Point current = e.to;
        if (current.layer == next.layer) {
            if (current.x_dbu != next.x_dbu && current.y_dbu != next.y_dbu) return false;
            const double length = (distance(current.x_dbu, next.x_dbu) +
                                   distance(current.y_dbu, next.y_dbu)) / input.dbu_per_um;
            if (length == 0.0) return true;
            const auto found = layers.find(current.layer);
            if (found == layers.end()) return false;
            if (geometry) e.segments.push_back({current, next, access});
            e.wire_um += length;
            if (access) e.access_wire_um += length;
            e.resistance_ohm += length * found->second.resistance_ohm_per_um;
            e.capacitance_ff += length * found->second.capacitance_ff_per_um;
        } else {
            if (current.x_dbu != next.x_dbu || current.y_dbu != next.y_dbu) return false;
            const int step = next.layer > current.layer ? 1 : -1;
            for (int id = current.layer; id != next.layer; id += step) {
                const auto a = layers.find(id), b = layers.find(id + step);
                if (a == layers.end() || b == layers.end() || a->second.die != b->second.die)
                    return false;
                const auto& cut = step > 0 ? a->second : b->second;
                Point from{id, current.x_dbu, current.y_dbu};
                Point to{id + step, current.x_dbu, current.y_dbu};
                if (geometry) e.segments.push_back({from, to, false});
                ++e.via_count;
                e.resistance_ohm += cut.via_above_resistance_ohm;
                e.capacitance_ff += cut.via_above_capacitance_ff;
            }
        }
        e.to = next;
        return true;
    }

    // Two nearest-track L patterns and straight preferred-direction patterns.
    // The short endpoint-to-track access stubs are reported separately. This
    // estimate deliberately performs no detailed spacing/enclosure checks.
    const ConnectorLayers& connectorLayers(int a, int b, int die) const {
        const auto key = std::make_pair(a,b);
        auto found = connector_layers.find(key);
        if (found != connector_layers.end()) return found->second;
        ConnectorLayers selected;
        for (const auto& [id,l] : layers) {
            (void)id;
            if (l.die == die && !tracks(l).empty())
                (l.direction == 0 ? selected.horizontal : selected.vertical).push_back(&l);
        }
        for (auto* available : {&selected.horizontal,&selected.vertical}) {
            std::stable_sort(available->begin(),available->end(),[&](const Layer* x,const Layer* y) {
                const auto order = [&](const Layer* l) {
                    const double da = distance(l->id,a), db = distance(l->id,b);
                    return std::make_tuple(std::min(da,db),da+db,l->id);
                };
                return order(x) < order(y);
            });
            if (config.max_connector_layers_per_direction > 0 &&
                int(available->size()) > config.max_connector_layers_per_direction)
                available->resize(config.max_connector_layers_per_direction);
        }
        const auto vias = [&](std::initializer_list<int> path) {
            int count = 0, previous = a;
            for (int next : path) {
                const int step = previous < next ? 1 : -1;
                for (int l = previous; l != next; l += step) {
                    const auto from = layers.find(l), to = layers.find(l+step);
                    if (from == layers.end() || to == layers.end() ||
                        from->second.die != to->second.die) return -1;
                    ++count;
                }
                previous = next;
            }
            return count;
        };
        selected.direct_vias = vias({b});
        for (const auto* h : selected.horizontal) {
            selected.horizontal_vias.push_back(vias({h->id,b}));
            selected.horizontal_lookup.push_back(track_lookups.at(h->id));
        }
        for (const auto* v : selected.vertical) {
            selected.vertical_vias.push_back(vias({v->id,b}));
            selected.vertical_lookup.push_back(track_lookups.at(v->id));
        }
        for (const auto* h : selected.horizontal) for (const auto* v : selected.vertical)
            selected.patterns.push_back({track_lookups.at(h->id),track_lookups.at(v->id),
                vias({h->id,v->id,b}),vias({v->id,h->id,b})});
        return connector_layers.emplace(key,std::move(selected)).first->second;
    }
    // Candidate scoring needs only a scalar cost. For the default geometric
    // objective evaluate the same straight/L trial paths without constructing
    // RC objects or segment vectors. Final output materializes the chosen path.
    double connectorCost(Point a, Point b, const ConnectorLayers* prepared) const {
        if (!prepared) return std::numeric_limits<double>::infinity();
        if (config.resistance_cost != 0.0 || config.capacitance_cost != 0.0) {
            const auto estimate = connector(a,b);
            return estimate.valid ? wiringCost(estimate) : std::numeric_limits<double>::infinity();
        }
        if (a.layer == b.layer && a.x_dbu == b.x_dbu && a.y_dbu == b.y_dbu) return 0.0;
        const auto& selected = *prepared;
        double best = std::numeric_limits<double>::infinity();
        const auto trial = [&](double wire, int vias) {
            if (vias >= 0) best = std::min(best,wire+config.via_cost_um*vias);
        };
        if (a.x_dbu == b.x_dbu && a.y_dbu == b.y_dbu && selected.direct_vias >= 0)
            return config.via_cost_um*selected.direct_vias;
        const auto length = [&](int x, int y) { return distance(x,y)/input.dbu_per_um; };
        if (a.y_dbu == b.y_dbu) for (std::size_t i=0;i<selected.horizontal.size();++i) {
            const int y=selected.horizontal_lookup[i].nearest(a.y_dbu);
            double wire=length(a.y_dbu,y); wire+=length(a.x_dbu,b.x_dbu); wire+=length(y,b.y_dbu);
            trial(wire,selected.horizontal_vias[i]);
        }
        if (a.x_dbu == b.x_dbu) for (std::size_t i=0;i<selected.vertical.size();++i) {
            const int x=selected.vertical_lookup[i].nearest(a.x_dbu);
            double wire=length(a.x_dbu,x); wire+=length(a.y_dbu,b.y_dbu); wire+=length(x,b.x_dbu);
            trial(wire,selected.vertical_vias[i]);
        }
        // For aligned endpoints every L candidate uses the same nearest
        // orthogonal track as a straight candidate. Its wire and cut counts
        // are no smaller by the triangle inequality. RC-weighted objectives
        // still use the general evaluator above.
        if (a.x_dbu==b.x_dbu || a.y_dbu==b.y_dbu) return best;
        for (const auto& pattern : selected.patterns) {
            const int hx=pattern.v.nearest(b.x_dbu);
            const int hy=pattern.h.nearest(a.y_dbu);
            double wire=length(a.y_dbu,hy); wire+=length(a.x_dbu,hx);
            wire+=length(hy,b.y_dbu); wire+=length(hx,b.x_dbu);
            trial(wire,pattern.hv_vias);
            const int vx=pattern.v.nearest(a.x_dbu);
            const int vy=pattern.h.nearest(b.y_dbu);
            wire=length(a.x_dbu,vx); wire+=length(a.y_dbu,vy);
            wire+=length(vx,b.x_dbu); wire+=length(vy,b.y_dbu);
            trial(wire,pattern.vh_vias);
        }
        return best;
    }
    ConnectionEstimate connector(Point a, Point b, bool geometry = false) const {
        ConnectionEstimate best;
        std::array<std::pair<Point,bool>,7> best_path;
        std::size_t best_path_size=0;
        best.from = a; best.to = b;
        const auto la = layers.find(a.layer), lb = layers.find(b.layer);
        if (la == layers.end() || lb == layers.end()) { best.reason = "unknown_endpoint_layer"; return best; }
        if (la->second.die != lb->second.die) { best.reason = "cross_die_connector"; return best; }
        const int die = la->second.die;
        const auto trial = [&](std::initializer_list<std::pair<Point, bool>> path) {
            ConnectionEstimate candidate;
            candidate.from = candidate.to = a;
            for (const auto& step : path) if (!append(candidate, step.first, step.second,false)) return;
            if (candidate.to.layer != b.layer || candidate.to.x_dbu != b.x_dbu ||
                candidate.to.y_dbu != b.y_dbu) return;
            candidate.valid = true;
            if (!best.valid || wiringCost(candidate) < wiringCost(best) - 1e-12 ||
                (std::abs(wiringCost(candidate) - wiringCost(best)) <= 1e-12 &&
                 std::tie(candidate.via_count, candidate.access_wire_um) <
                 std::tie(best.via_count, best.access_wire_um))) {
                best = std::move(candidate);
                if (geometry) {
                    best_path_size=path.size();std::copy(path.begin(),path.end(),best_path.begin());
                }
            }
        };
        const auto finish = [&]() {
            if (geometry && best.valid) {
                ConnectionEstimate materialized; materialized.from=materialized.to=a;
                materialized.segments.reserve(static_cast<std::size_t>(best.via_count)+4);
                for(std::size_t i=0;i<best_path_size;++i)
                    append(materialized,best_path[i].first,best_path[i].second,true);
                materialized.valid=true;return materialized;
            }
            return best;
        };
        // At coincident XY the direct ordinary cut chain is a lower bound
        // on wire, via count and nonnegative RC. No alternative can improve it.
        if (a.x_dbu == b.x_dbu && a.y_dbu == b.y_dbu) {
            trial({{b, false}});
            if (best.valid) return finish();
        }
        const auto& selected = connectorLayers(a.layer,b.layer,die);
        const auto& horizontal = selected.horizontal;
        const auto& vertical = selected.vertical;
        for (const auto* direction : {&horizontal,&vertical}) for (const Layer* ptr : *direction) {
            const auto& l = *ptr;
            if (l.direction == 0 && a.y_dbu == b.y_dbu) {
                const int y = nearest(tracks(l), a.y_dbu);
                trial({{{a.layer,a.x_dbu,y},true}, {{l.id,a.x_dbu,y},false},
                       {{l.id,b.x_dbu,y},false}, {{b.layer,b.x_dbu,y},false}, {b,true}});
            }
            if (l.direction == 1 && a.x_dbu == b.x_dbu) {
                const int x = nearest(tracks(l), a.x_dbu);
                trial({{{a.layer,x,a.y_dbu},true}, {{l.id,x,a.y_dbu},false},
                       {{l.id,x,b.y_dbu},false}, {{b.layer,x,b.y_dbu},false}, {b,true}});
            }
        }
        for (const Layer* h : horizontal) for (const Layer* v : vertical) {
            const int hx = nearest(v->track_x_dbu, b.x_dbu);
            const int hy = nearest(h->track_y_dbu, a.y_dbu);
            trial({{{a.layer,a.x_dbu,hy},true}, {{h->id,a.x_dbu,hy},false},
                   {{h->id,hx,hy},false}, {{v->id,hx,hy},false},
                   {{v->id,hx,b.y_dbu},false}, {{b.layer,hx,b.y_dbu},false}, {b,true}});
            const int vx = nearest(v->track_x_dbu, a.x_dbu);
            const int vy = nearest(h->track_y_dbu, b.y_dbu);
            trial({{{a.layer,vx,a.y_dbu},true}, {{v->id,vx,a.y_dbu},false},
                   {{v->id,vx,vy},false}, {{h->id,vx,vy},false},
                   {{h->id,b.x_dbu,vy},false}, {{b.layer,b.x_dbu,vy},false}, {b,true}});
        }
        if (!best.valid) best.reason = "no_same_die_track_connector";
        return finish();
    }

    bool endpoint(const Work& w, const Endpoint& e, int trial_index,
                  const Assignment& trial, Point& out) const {
        if (e.trunk < 0) { out = e.fixed; return true; }
        const int index = w.index.at(e.trunk);
        if (index != trial_index && !w.assigned[index]) return false;
        const auto& assigned = index == trial_index ? trial : w.assignments[index];
        out = e.end == 0 ? assigned.from : assigned.to;
        return true;
    }
    void occupy(const Work& w, int index, bool add) {
        const auto& a = w.assignments[index];
        auto& occupants = uses[{a.layer,a.track_dbu}];
        track_uses.at(a.layer)[track_lookups.at(a.layer).index(a.track_dbu)] = &occupants;
        occupants.coordinates = &axis_coordinates.at(a.layer);
        const bool horizontal = layers.at(a.layer).direction == 0;
        const int p = horizontal ? a.from.x_dbu : a.from.y_dbu;
        const int q = horizontal ? a.to.x_dbu : a.to.y_dbu;
        occupants.add(std::min(p,q),std::max(p,q),w.net->criticality,add ? 1 : -1);
    }
    void publish(Work& w, bool add) {
        if (w.occupied == add) return;
        for (int i=0;i<int(w.assigned.size());++i) if (w.assigned[i]) occupy(w,i,add);
        w.occupied = add;
    }
    Assignment assignment(const Net& net, const Trunk& t, int track) const {
        Assignment a;
        a.net = net.id; a.trunk = t.id; a.layer = t.layer; a.track_dbu = track;
        a.from = t.from; a.to = t.to;
        if (layers.at(t.layer).direction == 0) a.from.y_dbu = a.to.y_dbu = track;
        else a.from.x_dbu = a.to.x_dbu = track;
        a.relaxed = track < t.panel_low_dbu || track > t.panel_high_dbu;
        return a;
    }
    struct UsageQuery {
        int low, high;
        std::size_t low_index, high_index;
        const TrackLookup* tracks;
        const std::vector<const IntervalLedger*>* ledgers;
    };
    UsageQuery usageQuery(int layer, Point from, Point to) const {
        const bool horizontal=layers.at(layer).direction==0;
        const int p=horizontal ? from.x_dbu : from.y_dbu;
        const int q=horizontal ? to.x_dbu : to.y_dbu;
        const int low=std::min(p,q), high=std::max(p,q);
        const auto& axis=axis_coordinates.at(layer);
        return {low,high,static_cast<std::size_t>(std::upper_bound(axis.begin(),axis.end(),low)-axis.begin()),
                static_cast<std::size_t>(std::upper_bound(axis.begin(),axis.end(),high)-axis.begin()),
                &track_lookups.at(layer),&track_uses.at(layer)};
    }
    double usage(const UsageQuery& query, Assignment& a) const {
        double price = 0.0;
        const auto charge = [&](std::size_t track, bool adjacent) {
            const auto* ledger=(*query.ledgers)[track];
            if (!ledger) return;
            const auto amount=ledger->overlap(query.low,query.high,query.low_index,query.high_index);
            const double length=amount.first/input.dbu_per_um;
            if (adjacent) {
                a.adjacent_overlap_um += length;
                price += config.adjacent_price*amount.second/input.dbu_per_um;
            } else { a.overlap_um += length; price += length; }
        };
        const auto at=query.tracks->index(a.track_dbu);
        charge(at, false);
        if (at>0) charge(at-1,true);
        if (at+1<query.ledgers->size()) charge(at+1,true);
        return price;
    }
    double usage(const Work&, Assignment& a) const {
        return usage(usageQuery(a.layer,a.from,a.to),a);
    }
    struct CandidateConnection {
        Point from, to;
        int from_end = -1, to_end = -1;
        const ConnectorLayers* layers = nullptr;
    };
    bool evaluate(const Work& w, int index, int track, const UsageQuery& query,
                  const std::vector<CandidateConnection>& connections, Assignment& a) const {
        a = assignment(*w.net,w.net->trunks[index],track);
        double cost = config.usage_weight * usage(query,a);
        const std::pair<double,double>* price = nullptr;
        if (!config.trunk_prices.empty()) {
            const auto found = config.trunk_prices.find({w.net->id,w.net->trunks[index].id});
            if (found != config.trunk_prices.end()) price = &found->second;
        }
        for (const auto& c : connections) {
            const Point from=c.from_end<0 ? c.from : c.from_end==0 ? a.from : a.to;
            const Point to=c.to_end<0 ? c.to : c.to_end==0 ? a.from : a.to;
            if (price != nullptr) {  // whole-net dE [ps] of the realised trial connector
                if (!c.layers) return false;
                const auto e = connector(from,to);
                if (!e.valid) return false;
                const double ps = price->first*e.resistance_ohm + price->second*e.capacitance_ff;
                if (!std::isfinite(ps)) return false;
                cost += ps; a.connector_ps += ps; a.priced = true;
                continue;
            }
            const double connector_cost = connectorCost(from,to,c.layers);
            if (!std::isfinite(connector_cost)) return false;
            cost += connector_cost;
        }
        a.cost = cost;
        return std::isfinite(cost);
    }
    std::vector<int> candidates(const Work& w, int index, bool relax) const {
        const auto& t = w.net->trunks[index];
        const auto& l = layers.at(t.layer);
        const auto& all = tracks(l);
        const auto begin = std::lower_bound(all.begin(),all.end(),t.panel_low_dbu);
        const auto end = std::upper_bound(all.begin(),all.end(),t.panel_high_dbu);
        std::vector<int> result;
        const int original = l.direction == 0 ? t.from.y_dbu : t.from.x_dbu;
        if (config.max_panel_candidates > 0 && end-begin > config.max_panel_candidates) {
            auto right=std::lower_bound(begin,end,original), left=right;
            for(int i=0;i<config.max_panel_candidates;++i) {
                if(left!=begin && (right==end || distance(*std::prev(left),original)<=distance(*right,original)))
                    result.push_back(*--left);
                else result.push_back(*right++);
            }
        } else result.assign(begin,end);
        if (relax) {
            result.push_back(w.assignments[index].track_dbu);
            const auto add_near = [&](int coordinate) {
                const int at = int(std::lower_bound(all.begin(),all.end(),coordinate)-all.begin());
                const int radius = config.relaxation_track_radius;
                const int lo = std::max(0,at-radius), hi = std::min(int(all.size()),at+radius+1);
                result.insert(result.end(),all.begin()+lo,all.begin()+hi);
            };
            add_near(w.assignments[index].track_dbu);
            add_near(t.panel_low_dbu); add_near(t.panel_high_dbu);
        }
        std::sort(result.begin(),result.end());
        result.erase(std::unique(result.begin(),result.end()),result.end());
        return result;
    }
    bool choose(Work& w, int index, bool relax) const {
        Assignment best;
        bool valid = false;
        const auto& t = w.net->trunks[index];
        const int original = layers.at(t.layer).direction == 0 ? t.from.y_dbu : t.from.x_dbu;
        const auto query=usageQuery(t.layer,t.from,t.to);
        // Neighbor assignments and endpoint layers do not change while this
        // trunk visits its candidate tracks. Resolve their identity and layer
        // pair once; each candidate still evaluates the original connector
        // paths, in their original order, using its actual moved endpoints.
        std::vector<CandidateConnection> connections;
        connections.reserve(w.connections[index].size());
        const auto original_assignment=assignment(*w.net,t,original);
        for (int c : w.connections[index]) {
            const auto& input_connection=w.net->connections[c];
            CandidateConnection connection;
            if (!endpoint(w,input_connection.a,index,original_assignment,connection.from) ||
                !endpoint(w,input_connection.b,index,original_assignment,connection.to)) continue;
            if (input_connection.a.trunk==t.id) connection.from_end=input_connection.a.end;
            if (input_connection.b.trunk==t.id) connection.to_end=input_connection.b.end;
            const auto& from_layer=layers.at(connection.from.layer);
            const auto& to_layer=layers.at(connection.to.layer);
            if (from_layer.die==to_layer.die)
                connection.layers=&connectorLayers(from_layer.id,to_layer.id,from_layer.die);
            connections.push_back(connection);
        }
        for (int track : candidates(w,index,relax)) {
            Assignment candidate;
            if (!evaluate(w,index,track,query,connections,candidate)) continue;
            const auto key = std::make_tuple(candidate.cost,distance(track,original),track);
            const auto previous = std::make_tuple(best.cost,distance(best.track_dbu,original),best.track_dbu);
            if (!valid || key < previous) { best = candidate; valid = true; }
        }
        if (valid && best.priced) {  // MYGR_TA1D: dE reference = the routed track
            Assignment routed;
            best.routed_connector_ps = evaluate(w,index,original,query,connections,routed)
                ? routed.connector_ps : best.connector_ps;
        }
        if (valid) w.assignments[index] = best;
        return valid;
    }
    bool prepare(Work& w) const {
        const auto& net = *w.net;
        if (net.id < 0 || !nonnegative(net.criticality)) { w.reason = "invalid_net"; return false; }
        const int size = int(net.trunks.size());
        w.assignments.resize(size); w.assigned.assign(size,false); w.connections.resize(size);
        for (int i=0;i<size;++i) {
            const auto& t = net.trunks[i];
            if (t.id < 0 || !w.index.emplace(t.id,i).second) { w.reason = "duplicate_trunk_id"; return false; }
            const auto found = layers.find(t.layer);
            if (found == layers.end() || t.from.layer != t.layer || t.to.layer != t.layer) {
                w.reason = "invalid_trunk_layer"; return false;
            }
            if (t.panel_low_dbu > t.panel_high_dbu || tracks(found->second).empty()) {
                w.reason = "missing_tracks_or_panel"; return false;
            }
            if ((found->second.direction == 0 && t.from.y_dbu != t.to.y_dbu) ||
                (found->second.direction == 1 && t.from.x_dbu != t.to.x_dbu)) {
                w.reason = "nonpreferred_trunk"; return false;
            }
        }
        std::vector<std::vector<int>> children(size);
        std::queue<int> queue;
        for (int i=0;i<size;++i) {
            const int parent = net.trunks[i].parent_trunk;
            if (parent < 0) queue.push(i);
            else {
                const auto found = w.index.find(parent);
                if (found == w.index.end() || found->second == i) { w.reason = "invalid_parent_trunk"; return false; }
                children[found->second].push_back(i);
            }
        }
        while (!queue.empty()) {
            const int i = queue.front(); queue.pop(); w.order.push_back(i);
            for (int child : children[i]) queue.push(child);
        }
        if (int(w.order.size()) != size) { w.reason = "cyclic_parent_trunks"; return false; }
        std::reverse(w.order.begin(),w.order.end());
        std::set<int> ids;
        for (int c=0;c<int(net.connections.size());++c) {
            const auto& connection = net.connections[c];
            if (!ids.insert(connection.id).second) { w.reason = "duplicate_connection_id"; return false; }
            std::set<int> incident;
            for (const Endpoint* e : {&connection.a,&connection.b}) {
                if (e->trunk < 0) {
                    if (!layers.count(e->fixed.layer)) { w.reason = "unknown_endpoint_layer"; return false; }
                } else {
                    const auto found = w.index.find(e->trunk);
                    if (found == w.index.end() || e->end < 0 || e->end > 1) {
                        w.reason = "invalid_connection_endpoint"; return false;
                    }
                    incident.insert(found->second);
                }
            }
            for (int i : incident) w.connections[i].push_back(c);
        }
        return true;
    }
    void rollback(Work& w) {
        publish(w,false);
        std::fill(w.assigned.begin(),w.assigned.end(),false);
        w.valid = false;
    }

public:
    Planner(const Input& in, const Config& cfg) : input(in), config(cfg) {}
    Result run() {
        Result result;
        if (!std::isfinite(input.dbu_per_um) || input.dbu_per_um <= 0.0 ||
            !nonnegative(config.usage_weight) || !nonnegative(config.adjacent_price) ||
            !nonnegative(config.via_cost_um) || !nonnegative(config.resistance_cost) ||
            !nonnegative(config.capacitance_cost) || config.max_panel_candidates < 0 ||
            config.relaxation_track_radius < 0 || config.max_connector_layers_per_direction < 0) {
            result.reason = "invalid_units_or_config"; return result;
        }
        for (auto l : input.layers) {
            if (l.id < 0 || l.die < 0 || l.direction < 0 || l.direction > 1 ||
                !nonnegative(l.resistance_ohm_per_um) || !nonnegative(l.capacitance_ff_per_um) ||
                !nonnegative(l.via_above_resistance_ohm) || !nonnegative(l.via_above_capacitance_ff)) {
                result.reason = "invalid_layer"; return result;
            }
            for (auto* coordinates : {&l.track_x_dbu,&l.track_y_dbu}) {
                std::sort(coordinates->begin(),coordinates->end());
                coordinates->erase(std::unique(coordinates->begin(),coordinates->end()),coordinates->end());
            }
            if (!layers.emplace(l.id,std::move(l)).second) { result.reason = "duplicate_layer_id"; return result; }
        }
        for (const auto& [id,l] : layers) {
            const auto& all=tracks(l);TrackLookup lookup;lookup.values=&all;
            if(all.size()>1) {
                lookup.pitch=static_cast<long long>(all[1])-all[0];
                for(std::size_t i=2;i<all.size();++i)
                    if(static_cast<long long>(all[i])-all[i-1]!=lookup.pitch) {lookup.uniform=false;break;}
            }
            track_lookups.emplace(id,lookup);
            track_uses.emplace(id,std::vector<const IntervalLedger*>(all.size(),nullptr));
        }
        for (const auto& net : input.nets) for (const auto& trunk : net.trunks) {
            const auto layer=layers.find(trunk.layer); if (layer==layers.end()) continue;
            auto& coordinates=axis_coordinates[trunk.layer];
            const bool horizontal=layer->second.direction==0;
            coordinates.push_back(horizontal ? trunk.from.x_dbu : trunk.from.y_dbu);
            coordinates.push_back(horizontal ? trunk.to.x_dbu : trunk.to.y_dbu);
        }
        for (const auto& b : input.blockages) {
            axis_coordinates[b.layer].push_back(b.low_dbu);
            axis_coordinates[b.layer].push_back(b.high_dbu);
        }
        for (auto& [layer,coordinates] : axis_coordinates) {
            (void)layer; std::sort(coordinates.begin(),coordinates.end());
            coordinates.erase(std::unique(coordinates.begin(),coordinates.end()),coordinates.end());
        }
        for (const auto& b : input.blockages) {
            const auto found = layers.find(b.layer);
            if (found == layers.end() || b.low_dbu > b.high_dbu ||
                !std::binary_search(tracks(found->second).begin(),tracks(found->second).end(),b.track_dbu)) {
                result.reason = "invalid_blockage"; return result;
            }
            auto& ledger=uses[{b.layer,b.track_dbu}];ledger.coordinates=&axis_coordinates.at(b.layer);
            track_uses.at(b.layer)[track_lookups.at(b.layer).index(b.track_dbu)]=&ledger;
            ledger.add(b.low_dbu,b.high_dbu,0.0,1);
        }
        work.resize(input.nets.size());
        std::set<int> ids;
        for (int n=0;n<int(work.size());++n) {
            auto& w = work[n]; w.net = &input.nets[n];
            if (!ids.insert(w.net->id).second) { result.reason = "duplicate_net_id"; return result; }
            w.valid = prepare(w);
        }
        std::vector<int> order(work.size()); std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b) {
            const double ca = work[a].valid ? work[a].net->criticality : -1.0;
            const double cb = work[b].valid ? work[b].net->criticality : -1.0;
            return ca != cb ? ca > cb : work[a].net->id < work[b].net->id;
        });
        for (int n : order) {
            auto& w = work[n]; if (!w.valid) continue;
            for (int i : w.order) {
                result.processing_order.push_back({w.net->id,w.net->trunks[i].id,0});
                if (!choose(w,i,false)) { w.reason = "no_panel_track_or_connector"; rollback(w); break; }
                w.assigned[i] = true;
            }
            if (w.valid) publish(w,true);
        }
        if (config.relax_panels) for (int n : order) {
            auto& w = work[n]; if (!w.valid) continue;
            publish(w,false);
            for (int i : w.order) {
                result.processing_order.push_back({w.net->id,w.net->trunks[i].id,1});
                const auto previous = w.assignments[i];
                if (!choose(w,i,true)) w.assignments[i] = previous;
            }
            publish(w,true);
        }
        // Final connector geometry depends only on fixed assignments and
        // technology. Populate every same-die layer pair before workers read
        // the otherwise lazy cache; workers never touch the occupancy ledger.
        for (const auto& [a,la] : layers) for (const auto& [b,lb] : layers)
            if (la.die == lb.die) (void)connectorLayers(a,b,la.die);
        std::vector<std::vector<ConnectionEstimate>> connections(work.size());
        std::vector<std::string> connector_failures(work.size());
        std::vector<std::exception_ptr> connector_errors(work.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(work.size() >= 64)
#endif
        for (int n=0;n<int(work.size());++n) {
            const auto& w = work[n]; if (!w.valid) continue;
            try {
                connections[n].reserve(w.net->connections.size());
                for (const auto& c : w.net->connections) {
                    Point a,b; const Assignment unused;
                    if (!endpoint(w,c.a,-1,unused,a) || !endpoint(w,c.b,-1,unused,b)) {
                        connector_failures[n] = "unassigned_connection_endpoint"; break;
                    }
                    auto e = connector(a,b,true); e.net = w.net->id; e.connection = c.id;
                    if (!e.valid) { connector_failures[n] = e.reason; break; }
                    connections[n].push_back(std::move(e));
                }
            } catch (...) { connector_errors[n] = std::current_exception(); }
        }
        // Preserve original failure/rollback order and remove every failed
        // net before final overlap pricing. A failed net publishes no partial
        // assignments or connectors, including failures after its first edge.
        for (int n=0;n<int(work.size());++n) {
            if (connector_errors[n]) std::rethrow_exception(connector_errors[n]);
            if (!connector_failures[n].empty()) {
                work[n].reason = std::move(connector_failures[n]);
                rollback(work[n]);
            }
        }
        for (int n=0;n<int(work.size());++n) {
            auto& w = work[n]; NetEstimate net;
            net.net = w.net->id; net.valid = w.valid; net.reason = w.reason;
            if (w.valid) {
                publish(w,false);
                net.trunks = int(w.assignments.size()); net.connectors = int(connections[n].size());
                for (int i=0;i<int(w.assignments.size());++i) {
                    Assignment a = w.assignments[i];
                    a.overlap_um = a.adjacent_overlap_um = 0.0;
                    a.cost = config.usage_weight * usage(w,a);
                    for (int c : w.connections[i]) a.cost += wiringCost(connections[n][c]);
                    const double length = (distance(a.from.x_dbu,a.to.x_dbu) +
                                           distance(a.from.y_dbu,a.to.y_dbu)) / input.dbu_per_um;
                    const auto& l = layers.at(a.layer);
                    net.trunk_wire_um += length;
                    net.resistance_ohm += length*l.resistance_ohm_per_um;
                    net.capacitance_ff += length*l.capacitance_ff_per_um;
                    net.overlap_um += a.overlap_um; net.adjacent_overlap_um += a.adjacent_overlap_um;
                    net.relaxed_trunks += int(a.relaxed);
                    result.assignments.push_back(a);
                }
                publish(w,true);
                for (auto& e : connections[n]) {
                    net.connector_wire_um += e.wire_um; net.access_wire_um += e.access_wire_um;
                    net.via_count += e.via_count; net.resistance_ohm += e.resistance_ohm;
                    net.capacitance_ff += e.capacitance_ff;
                    result.connections.push_back(std::move(e));
                }
                net.wire_um = net.trunk_wire_um + net.connector_wire_um;
            }
            result.nets.push_back(net);
        }
        result.valid = true;
        return result;
    }
};
} // namespace detail

inline Result plan(const Input& input, const Config& config) {
    return detail::Planner(input,config).run();
}

} // namespace f3dgr::track_plan
