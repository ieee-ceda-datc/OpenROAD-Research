#pragma once
#include "routing_search_budget.hpp"
#include "runtime_diagnostics.hpp"
#include "joined_task_team.hpp"

// CoreFlow's source-rooted PD -> L-shape Steiner DP -> ancestor refinement,
// extended to complete logical components joined by mandatory HBTs. The
// portals and subnet topologies are selected together. This is an initial
// route estimate; physical Pattern/LA and the fixed backend still realize it.
#include "coreflow_tree.hpp"
#include "hbt_relocation.hpp"
#include "route_rc_tree.hpp"
#include "ceff_driver_cost.hpp"
#include <unordered_map>
#include <map>
#include <mutex>
#include <atomic>
#include <chrono>
#include <exception>
#include <algorithm>
#include <string>
#include <stdexcept>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace f3dgr::td {

using InitialXY = std::array<int, 2>;
using InitialTree = hbt_relocation::InitialPlanarTree;

// CA/SLT can return a spanning relation with diagonal edges. Complete that
// topology with the same L-flip geometry primitive used by PD before RC scoring.
// The caller must publish this completed geometry as the incumbent as well;
// scoring a repaired copy while retaining the raw donor would compare different
// physical trees. Already rectilinear incumbents remain exactly unchanged.
inline bool completeInitialIncumbentGeometry(InitialTree& tree,
        const std::vector<InitialXY>& pins, InitialXY root,
        const std::vector<double>& x_um, const std::vector<double>& y_um) {
    bool diagonal = false;
    for (const auto& [u,v] : tree.edges) {
        const auto a = tree.nodes.at(u), b = tree.nodes.at(v);
        diagonal |= a[0] != b[0] && a[1] != b[1];
    }
    if (!diagonal) return false;
    coreflow::Options options;
    options.refine = false;
    const auto completed = coreflow::steinerize(
        {tree.nodes, tree.edges}, pins, root, x_um, y_um, options);
    tree = {completed.tree.nodes, completed.tree.edges};
    return true;
}

// A proposal keeps input-net and terminal identities even when several
// mandatory bonds touch one subnet. No array index is interpreted as a die.
struct InitialTreeBoundary {
    int net = -1, terminal = -1, bond_index = -1;
    embedded::AccessPoint access;
};
struct InitialTreeSite { int bond_index = -1, bx = 0, by = 0; };
struct InitialTreeElectricalBond {
    std::array<InitialTreeBoundary, 2> ends;
    double resistance = 0.0, capacitance = 0.0;
};
struct InitialTreeProposal {
    std::vector<InitialTreeBoundary> boundaries;
    std::vector<InitialTreeSite> sites;
};

struct InitialTreeRecord {
    bool reduced_search = false;
    std::vector<int> nets;
    int driver_net = -1, driver_terminal = -1;
    double criticality = 0.0, alpha = 0.01;
    int sites = 0, candidates = 0, pd_sides = 0;
    int score_evaluations = 0, score_cache_hits = 0;
    int pd_builds = 0, pd_cache_hits = 0;
    int baseline_builds = 0, baseline_cache_hits = 0;
    int ceff_alternative_builds = 0;
    bool accepted = false, moved = false;
    bool driver_ceff = false;
    int ceff_failed_candidates = 0;
    double ceff_before = 0.0, ceff_after = 0.0;
    double driver_loss_before = 0.0, driver_loss_after = 0.0;
    double driver_slew_before = 0.0, driver_slew_after = 0.0;
    double wire_before = 0.0, wire_after = 0.0;
    double loss_before = 0.0, loss_after = 0.0;
    double max_delay_before = 0.0, max_delay_after = 0.0;
    double max_stretch_before = 0.0, max_stretch_after = 0.0;
};

namespace initial_tree_detail {
// One component invocation owns one released-incumbent resource background.
// Baselines must be deterministic and must not publish resource changes until
// that invocation returns. Net identity, pin order/multiplicity and root are
// all part of the key; sorting or deduplicating pins here would lose inputs.
class BaselineTreeCache {
    using Key = std::tuple<int, std::vector<InitialXY>, InitialXY>;
    std::map<Key, InitialTree> trees;
    InitialTreeRecord& record;
public:
    explicit BaselineTreeCache(InitialTreeRecord& value) : record(value) {}
    template<class BuildBaseline>
    const InitialTree& get(int net, const std::vector<InitialXY>& pins,
                           InitialXY root, BuildBaseline& build) {
        Key key{net, pins, root};
        const auto found = trees.find(key);
        if (found != trees.end()) {
            ++record.baseline_cache_hits;
            return found->second;
        }
        auto tree = build(net, pins, root);
        ++record.baseline_builds;
        return trees.emplace(std::move(key), std::move(tree)).first->second;
    }
};
} // namespace initial_tree_detail

struct InitialTreeStats {
    int local = 0, cut = 0, missing_timing = 0, unsupported = 0, failed = 0;
    int accepted = 0, congestion_rejected = 0, moved = 0, pd_sides = 0;
    int ceff_units = 0, linear_units = 0, ceff_failed_baselines = 0;
    int ceff_failed_candidates = 0;
    int multi_hbt = 0, cyclic_components = 0;
    std::map<int, InitialTree> seeds;
    std::vector<InitialTreeRecord> records;
};

struct InitialTreeScore {
    bool valid = false;
    bool driver_ceff = false;
    ceff::DriverCost driver;
    double wire = 0.0, loss = 0.0, max_delay = 0.0, max_stretch = 0.0;
    double objective(double timing_um_per_ps) const {
        return wire + timing_um_per_ps * loss;
    }
};

// One representative metal per die/direction, chosen from the imported RC
// table exactly as in the existing trunk proxy.  Every bend, branch, pin and
// HBT landing includes its ordinary via interval.  No HBT Liberty boundary
// load is retained: the one physical pi edge owns its complete capacitance.
struct InitialTreeTechnology {
    timing::RcTechnology rc;
    std::map<int, std::array<int, 2>> layer;

    bool configure(const embedded::Problem& p,
                   const std::vector<double>& x_um,
                   const std::vector<double>& y_um) {
        rc.x_center_um = x_um; rc.y_center_um = y_um;
        if (p.timing.layer_r_ohm_per_um.size() != p.layers.size() ||
            p.timing.layer_c_ff_per_um.size() != p.layers.size() ||
            p.three_d.layer_to_die.size() != p.layers.size()) return false;
        rc.layers.resize(p.layers.size());
        rc.via_r_ohm.assign(p.layers.size(), 0.0);
        rc.via_c_ff.assign(p.layers.size(), 0.0);
        for (int l = 0; l < int(p.layers.size()); ++l) {
            const int die = p.three_d.layer_to_die[l];
            rc.layers[l] = {p.timing.layer_r_ohm_per_um[l],
                            p.timing.layer_c_ff_per_um[l], die};
            if (l < int(p.timing.via_r_ohm.size())) rc.via_r_ohm[l] = p.timing.via_r_ohm[l];
            if (l < int(p.timing.via_c_ff.size())) rc.via_c_ff[l] = p.timing.via_c_ff[l];
            if (l == 0 || die < 0 || rc.layers[l].r_ohm_per_um <= 0.0 ||
                rc.layers[l].c_ff_per_um <= 0.0) continue;
            if (!layer.count(die)) layer[die] = {-1, -1};
            const int dir = p.layers[l].direction;
            if (dir < 0 || dir > 1) return false;
            int& best = layer[die][dir];
            if (best < 0 || rc.layers[l].r_ohm_per_um < rc.layers[best].r_ohm_per_um ||
                (rc.layers[l].r_ohm_per_um == rc.layers[best].r_ohm_per_um &&
                 rc.layers[l].c_ff_per_um < rc.layers[best].c_ff_per_um)) best = l;
        }
        return !x_um.empty() && !y_um.empty();
    }

    double length(InitialXY a, InitialXY b) const {
        return std::abs(rc.x_center_um.at(a[0]) - rc.x_center_um.at(b[0])) +
               std::abs(rc.y_center_um.at(a[1]) - rc.y_center_um.at(b[1]));
    }

    InitialTreeScore scoreResolved(const embedded::Problem& p,
                           const std::vector<timing::InitialNetTiming>& input,
                           const std::vector<int>& nets,
                           const std::vector<InitialTree>& trees,
                           const std::vector<InitialTreeBoundary>& boundary,
                           int driver_net, int driver_terminal,
                           const std::vector<InitialTreeElectricalBond>& bonds) const {
        InitialTreeScore out;
        if (nets.size() != trees.size() || nets.empty()) return out;
        std::vector<timing::RouteSegment> segments;
        std::vector<timing::RcPin> pins;
        std::vector<double> weights;
        std::vector<InitialXY> sink_xy;
        InitialXY driver_xy{};
        std::map<std::pair<int, int>, embedded::AccessPoint> access;
        for (const auto& item : boundary)
            if (!access.emplace(std::make_pair(item.net, item.terminal), item.access).second) return out;
        for (int side = 0; side < int(nets.size()); ++side) {
            const int net = nets[side];
            const auto& tree = trees[side];
            if (tree.nodes.empty()) return out;
            std::map<InitialXY, std::set<int>> layers;
            int die = -1;
            for (int j = 0; j < int(p.nets[net].terminals.size()); ++j) {
                const auto& terminal = p.nets[net].terminals[j];
                const auto found_access = access.find({net, j});
                if (terminal.is_hbt_boundary && found_access == access.end()) return out;
                const auto& a = terminal.is_hbt_boundary ? found_access->second :
                    terminal.access_points.at(std::max(0, terminal.preferred_access_point));
                const int d = p.three_d.layer_to_die.at(a.layer);
                if (d < 0 || (die >= 0 && die != d)) return out;
                die = d;
                const InitialXY xy{a.x, a.y};
                layers[xy].insert(a.layer);
                if (terminal.is_hbt_boundary) continue;
                const bool driver = net == driver_net && j == driver_terminal;
                pins.push_back({{a.layer, a.x, a.y}, driver ? 0.0 : input[net].cap_ff.at(j), driver});
                weights.push_back(driver ? 0.0 : input[net].sink_weight.at(j));
                sink_xy.push_back(xy);
                if (driver) driver_xy = xy;
            }
            const auto found = layer.find(die);
            if (found == layer.end() || found->second[0] < 0 || found->second[1] < 0) return out;
            for (const auto& [v, w] : tree.edges) {
                if (v < 0 || w < 0 || v >= int(tree.nodes.size()) || w >= int(tree.nodes.size())) return out;
                const auto a = tree.nodes[v], b = tree.nodes[w];
                if (a == b || (a[0] != b[0] && a[1] != b[1])) return out;
                const int l = found->second[a[1] == b[1] ? 0 : 1];
                layers[a].insert(l); layers[b].insert(l);
                segments.push_back({{l, a[0], a[1]}, {l, b[0], b[1]}, timing::SegmentKind::Wire});
                out.wire += length(a, b);
            }
            for (const auto& [xy, used] : layers) {
                if (std::find(tree.nodes.begin(), tree.nodes.end(), xy) == tree.nodes.end()) return {};
                const int lo = *used.begin(), hi = *used.rbegin();
                for (int l = lo; l <= hi; ++l) if (rc.layers[l].die != die) return {};
                if (lo != hi) segments.push_back({{lo, xy[0], xy[1]}, {hi, xy[0], xy[1]}, timing::SegmentKind::Via});
            }
        }
        auto tech = rc;
        using BondKey = std::pair<std::array<int, 3>, std::array<int, 3>>;
        const auto bondKey = [](timing::GridNode a, timing::GridNode b) {
            std::array<int, 3> first{a.layer, a.x, a.y}, second{b.layer, b.x, b.y};
            if (second < first) std::swap(first, second);
            return BondKey{first, second};
        };
        std::map<BondKey, std::pair<double, double>> bond_rc;
        for (const auto& bond : bonds) {
            const auto& a = bond.ends[0].access; const auto& b = bond.ends[1].access;
            if (!std::isfinite(bond.resistance) || bond.resistance < 0.0 ||
                !std::isfinite(bond.capacitance) || bond.capacitance < 0.0) return {};
            if (!bond_rc.emplace(bondKey({a.layer,a.x,a.y},{b.layer,b.x,b.y}),
                                 std::make_pair(bond.resistance,bond.capacitance)).second) return {};
            segments.push_back({{a.layer,a.x,a.y},{b.layer,b.x,b.y},timing::SegmentKind::Hbt});
        }
        timing::RouteRcTree tree;
        // The selected planar seed must already be a tree; do not score a
        // different, implicitly repaired topology and then publish the old one.
        if (timing::buildRouteRcTree(tech, segments, pins, tree, false) != timing::RcTreeStatus::Ok) return {};
        std::size_t physical_bonds = 0;
        out.wire = 0.0;
        for (std::size_t node = 1; node < tree.nodes.size(); ++node) {
            auto& edge = tree.nodes[node];
            const auto& parent = tree.nodes[edge.parent];
            if (edge.kind == timing::SegmentKind::Hbt) {
                const auto found = bond_rc.find(bondKey(edge.at,parent.at));
                if (found == bond_rc.end()) return {};
                edge.r_ohm = found->second.first; edge.c_ff = found->second.second;
                ++physical_bonds;
            } else if (edge.kind == timing::SegmentKind::Wire) {
                out.wire += length({edge.at.x,edge.at.y},{parent.at.x,parent.at.y});
            }
        }
        // Distinct mandatory identities cannot collapse to one physical bond.
        if (physical_bonds != bonds.size()) return {};
        timing::updateRcTiming(tree);
        const auto& source = input[driver_net];
        if (source.driver_ceff) {
            // One complete logical RC tree at its real cell output. The
            // boundary pseudo-driver never contributes a second driver or
            // a second slew price. Keep this model for every candidate.
            out.driver_ceff = true;
            try {
                out.driver = ceff::driverCost(tree, source.driver_arcs,
                                               source.driver_slew_price);
            } catch (const std::invalid_argument&) {
                out.driver.failure_reason = "ceff_rc_invalid";
                return out;
            } catch (const std::overflow_error&) {
                out.driver.failure_reason = "ceff_moment_overflow";
                return out;
            }
            if (!out.driver.valid) return out;
            out.loss = out.driver.loss_ps;
        } else {
            out.loss = source.driver_load_price * timing::totalCapFf(tree);
        }
        for (int k = 0; k < int(pins.size()); ++k) if (!pins[k].driver) {
            const double delay = timing::pinElmorePs(tree, k);
            out.loss += weights[k] * delay;
            out.max_delay = std::max(out.max_delay, delay);
            // Manhattan lower bound constrained by every portal on this
            // sink's source path, including multiple visits to the same die.
            double direct = 0.0, path = 0.0;
            InitialXY last = sink_xy[k];
            for (int v = tree.pin_node[k]; tree.nodes[v].parent >= 0; v = tree.nodes[v].parent) {
                const auto& a = tree.nodes[v]; const auto& b = tree.nodes[a.parent];
                if (a.kind == timing::SegmentKind::Hbt) {
                    direct += length(last,{a.at.x,a.at.y});
                    last = {b.at.x,b.at.y};
                } else path += length({a.at.x,a.at.y},{b.at.x,b.at.y});
            }
            direct += length(last,driver_xy);
            if (direct > 0.0) out.max_stretch = std::max(out.max_stretch, path / direct);
        }
        // Liberty extrapolation may have a finite negative intrinsic delay.
        // It is valid in both trees of this comparison, as in OpenSTA.
        out.valid = std::isfinite(out.loss) && (out.driver_ceff || out.loss >= 0.0);
        return out;
    }

    InitialTreeScore scoreComponent(const embedded::Problem& p,
        const std::vector<timing::InitialNetTiming>& input,
        const std::vector<int>& nets, const std::vector<InitialTree>& trees,
        const InitialTreeProposal& proposal, int driver_net, int driver_terminal,
        const hbt_relocation::Plan* plan) const {
        std::vector<InitialTreeElectricalBond> bonds;
        if (!proposal.sites.empty() && !plan) return {};
        for (const auto& site : proposal.sites) {
            if (site.bond_index < 0 || site.bond_index >= int(plan->bonds.size())) return {};
            const auto& bond = plan->bonds[site.bond_index];
            const auto& resource = p.three_d.bonding_resources.at(bond.original.resource);
            InitialTreeElectricalBond electrical;
            electrical.resistance=resource.resistance; electrical.capacitance=resource.capacitance;
            int count=0;
            for (const auto& endpoint : proposal.boundaries) if (endpoint.bond_index==site.bond_index) {
                if (count>=2) return {};
                electrical.ends[count++]=endpoint;
            }
            if (count!=2) return {};
            bonds.push_back(std::move(electrical));
        }
        return scoreResolved(p,input,nets,trees,proposal.boundaries,driver_net,driver_terminal,bonds);
    }

    // Existing two-side callers retain their API while the production planner
    // uses endpoint identities in scoreComponent for arbitrary components.
    InitialTreeScore score(const embedded::Problem& p,
        const std::vector<timing::InitialNetTiming>& input,
        const std::vector<int>& nets, const std::vector<InitialTree>& trees,
        const std::vector<embedded::AccessPoint>& boundary,
        int driver_net, int driver_terminal, const threed::BondingResource* bond) const {
        std::vector<InitialTreeBoundary> endpoints;
        std::vector<InitialTreeElectricalBond> bonds;
        if (bond) {
            if (nets.size()!=2 || boundary.size()!=2) return {};
            for (int side=0;side<2;++side) {
                int count=0;
                for (int j=0;j<int(p.nets[nets[side]].terminals.size());++j)
                    if (p.nets[nets[side]].terminals[j].is_hbt_boundary) {
                        endpoints.push_back({nets[side],j,0,boundary[side]});++count;
                    }
                if (count!=1) return {};
            }
            bonds.push_back({{endpoints[0],endpoints[1]},bond->resistance,bond->capacitance});
        }
        return scoreResolved(p,input,nets,trees,endpoints,driver_net,driver_terminal,bonds);
    }
};

// CoreFlow ranks negative-slack nets and squares their normalized rank.
// Driver TNS is accumulated from the imported reference paths before ranking.
// Never substitute a boundary pseudo driver's slack for the real source of a
// complete logical net. Equal keys receive equal rank.
// MYGR_TC_RANK: unset|wnstns = CoreFlow 1000*driver WNS + driver TNS;
// wns is the legacy ablation. The CoreFlow key uses w1=1000 (dimensionless),
// wns/tns in ps from the driver pin, both <= 0. Q = nets with driver slack < 0,
// sorted in decreasing key (least critical first), tc = (pos/|Q|)^2, so the most
// negative key gets tc=1. Ties share the last position of their group.
inline void rankInitialCriticalities(std::vector<InitialTreeRecord>& units,
                                    const std::vector<timing::InitialNetTiming>& timing) {
    const std::string mode = timing::initialCriticalityRankMode();
    auto rank_by = [&](auto key) {
        std::vector<double> tc(units.size(), 0.0);
        std::vector<int> negative;
        for (int i = 0; i < int(units.size()); ++i)
            if (timing[units[i].driver_net].driver_slack_ps < 0.0) negative.push_back(i);
        std::stable_sort(negative.begin(), negative.end(), [&](int a, int b) {
            return key(units[a].driver_net) > key(units[b].driver_net);
        });
        for (int i = 0; i < int(negative.size());) {
            int end = i + 1;
            while (end < int(negative.size()) &&
                   key(units[negative[i]].driver_net) == key(units[negative[end]].driver_net)) ++end;
            const double rank = double(end) / negative.size();
            for (; i < end; ++i) tc[negative[i]] = rank * rank;
        }
        return tc;
    };
    auto by_wns = [&](int net) { return timing[net].driver_slack_ps; };
    const auto base = rank_by(by_wns);
    std::vector<double> chosen = base;
    if (mode != "wns") {
        int missing = 0, negative = 0;
        for (const auto& u : units)
            if (timing[u.driver_net].driver_slack_ps < 0.0) {
                ++negative;
                const auto& tm = timing[u.driver_net];
                missing += !tm.driver_tns_valid || !std::isfinite(tm.driver_tns_ps) ||
                           tm.driver_tns_ps > 0.0;
            }
        if (missing != 0)
            throw std::runtime_error("CoreFlow initial-tree ranking requires valid driver TNS for every negative-slack net; missing/invalid nets=" + std::to_string(missing));
        auto by_wnstns = [&](int net) {
            return 1000.0 * timing[net].driver_slack_ps + timing[net].driver_tns_ps;
        };
        chosen = rank_by(by_wnstns);
        int changed = 0, worst_nets = 0, worst_drop = 0;
        for (std::size_t i = 0; i < units.size(); ++i) {
            changed += std::fabs(chosen[i] - base[i]) > 1e-12;
            if (timing[units[i].driver_net].driver_on_worst_path) {
                ++worst_nets;
                worst_drop += chosen[i] < base[i] - 1e-12;
            }
        }
        std::printf("    [tc-rank] mode=%s nets=%zu negative=%d changed_order=%d tns_missing=%d worst_path_nets=%d worst_path_tc_drop=%d\n",
                    mode.c_str(), units.size(), negative, changed, missing, worst_nets, worst_drop);
        // MYGR_TC_RANK_DUMP=<file>: net wns_ps tns_ps tc_off tc_new on_worst_path (driver net per unit).
        if (const char* dump = std::getenv("MYGR_TC_RANK_DUMP"); dump != nullptr && *dump) {
            if (FILE* f = std::fopen(dump, "w")) {
                std::fprintf(f, "net\twns_ps\ttns_ps\ttc_off\ttc_new\ton_worst_path\n");
                for (std::size_t i = 0; i < units.size(); ++i) {
                    const auto& tm = timing[units[i].driver_net];
                    std::fprintf(f, "%d\t%.6f\t%.6f\t%.9g\t%.9g\t%d\n", units[i].driver_net,
                                 tm.driver_slack_ps, tm.driver_tns_ps, base[i], chosen[i],
                                 tm.driver_on_worst_path ? 1 : 0);
                }
                std::fclose(f);
            }
        }
    }
    for (std::size_t i = 0; i < units.size(); ++i) units[i].criticality = chosen[i];
    for (auto& u : units) u.alpha = coreflow::alphaForCriticality(u.criticality);
}
struct InitialTreeUnit {
    InitialTreeRecord record;
    // Compatibility identity for the old one-bond callback only.
    int bond_index = -1;
    std::vector<int> bond_indices;
};

struct PreparedInitialTrees {
    std::vector<InitialTreeUnit> units;
    std::vector<int> unit_of_net;
    std::vector<int> priority_order;
    InitialTreeStats skipped;
};

// One shared physical/timing view for every unit. Site occupancy and boundary
// APs remain live in problem/plan; preparation freezes only membership/rank.
struct InitialTreeContext {
    embedded::Problem& problem;
    hbt_relocation::Plan* plan;
    const std::vector<timing::InitialNetTiming>& input;
    const std::vector<double>& x_um;
    const std::vector<double>& y_um;
    InitialTreeTechnology technology;
    double timing_um_per_ps;
    bool movable;
    // MYGR_TREE_CACHE=1: PD trees shared across the units of one context.  coreflow::build is a pure function of
    // (pins, root, x_um, y_um, alpha, refine) and x_um/y_um are the context's, so key = (alpha, refine, root+pins).
    std::mutex shared_pd_mu;
    std::map<std::pair<std::pair<double,int>,std::vector<InitialXY>>,InitialTree> shared_pd;

    InitialTreeContext(embedded::Problem& p, hbt_relocation::Plan* placement,
                       const std::vector<timing::InitialNetTiming>& timing,
                       const std::vector<double>& x, const std::vector<double>& y,
                       double timing_price, bool move, double pin3d_reference_hpwl = 0.0)
        : problem(p), plan(placement), input(timing), x_um(x), y_um(y),
          timing_um_per_ps(timing_price), movable(move) {
        // The owner prices setup loss only for negative TNS. A clean, constrained
        // Pin3D snapshot can legitimately have zero price. Never fabricate slack.
        const auto& sta = p.timing;
        const bool clean_setup = timing_um_per_ps == 0.0
            && std::isfinite(pin3d_reference_hpwl) && pin3d_reference_hpwl > 0.0
            && sta.valid && sta.constrained_endpoints > 0 && sta.setup_violations == 0
            && sta.tns_ps == 0.0 && std::isfinite(sta.wns_ps) && sta.wns_ps >= 0.0;
        if (!std::isfinite(timing_um_per_ps) || (!(timing_um_per_ps > 0.0) && !clean_setup)
            || !technology.configure(p, x, y))
            throw std::invalid_argument("CoreFlow3D initialization requires imported physical RC and unified timing units");
    }
};

struct InitialTreeDecision {
    InitialTreeRecord record;
    int congestion_rejected = 0;
    bool ceff_failed_baseline = false;
    bool scored = false;
    // The scheduler publishes this exact choice. Rejected proposals and an
    // unscorable baseline retain the original production geometry here.
    std::vector<InitialTree> selected;
    InitialTreeProposal proposal;
};

// One bounded batch owns these candidates until serial admission completes.
// Electrical inputs (source model, all component terminals/bonds and technology)
// stay frozen. Other components may change only resource occupancy meanwhile.
// Every distinct valid geometry is retained, including candidates that did not
// beat the frozen electrical winner: that winner can fail current admission.
struct InitialTreeCandidate {
    std::vector<InitialTree> trees;
    InitialTreeProposal proposal;
    std::vector<char> pd;
    InitialTreeScore score;
};
struct InitialTreeCandidatePool {
    InitialTreeDecision work;
    std::vector<InitialTreeCandidate> candidates; // Incumbent is always first.
    double timing_um_per_ps = 0.0;
    double generation_wall_seconds = 0.0; // Diagnostic only; excluded from scores.
};

inline std::vector<std::pair<int, int>> initialTimingSites(
    const hbt_relocation::Plan& plan, const hbt_relocation::Bond& bond,
    const std::vector<timing::InitialNetTiming>& input) {
    const auto& p = *plan.problem;
    const auto& br = p.three_d.bonding_resources.at(bond.original.resource);
    auto candidates = plan.candidates(bond);
    std::set<std::pair<int, int>> sites(candidates.begin(), candidates.end());
    std::vector<threed::Point> anchors;
    for (const auto& end : bond.ends) {
        double sum = 0.0, x = 0.0, y = 0.0;
        for (int j = 0; j < int(p.nets[end.net].terminals.size()); ++j) {
            const auto& t = p.nets[end.net].terminals[j];
            if (t.is_hbt_boundary) continue;
            const auto& a = t.access_points.at(std::max(0, t.preferred_access_point));
            const auto xy = p.three_d.physicalFromGrid(p.three_d.layer_to_die[a.layer], a.layer, a.x, a.y);
            if (t.is_driver) anchors.push_back(xy);
            const double weight = input[end.net].sink_weight[j];
            sum += weight; x += weight * xy.x; y += weight * xy.y;
        }
        if (sum > 0.0) anchors.push_back({x / sum, y / sum});
    }
    // Use the same finite octant domain as the existing legal-site query,
    // also anchored at the real source and timing-weighted sink centres.
    for (const auto& a : anchors) {
        const int ax = int(std::lround((a.x - br.origin_x) / br.pitch_x));
        const int ay = int(std::lround((a.y - br.origin_y) / br.pitch_y));
        std::map<std::pair<int, int>, std::pair<double, std::pair<int, int>>> nearest;
        for (const auto& [x, ys] : plan.free_rows[bond.original.resource]) {
            auto it = ys.lower_bound(ay);
            std::vector<int> test;
            if (it != ys.end()) { test.push_back(*it); if (*it == ay && std::next(it) != ys.end()) test.push_back(*std::next(it)); }
            if (it != ys.begin()) test.push_back(*std::prev(it));
            for (int y : test) {
                const auto octant = std::make_pair((x > ax) - (x < ax), (y > ay) - (y < ay));
                const auto value = std::make_pair(std::abs(br.origin_x + x * br.pitch_x - a.x) +
                    std::abs(br.origin_y + y * br.pitch_y - a.y), std::make_pair(x, y));
                if (!nearest.count(octant) || value < nearest[octant]) nearest[octant] = value;
            }
        }
        for (const auto& entry : nearest) sites.insert(entry.second.second);
    }
    return {sites.begin(), sites.end()};
}

// Validate memberships and compute the design-wide criticality rank once.
// No baseline topology or candidate site is frozen at this stage.
inline PreparedInitialTrees prepareInitialTreeUnits(const InitialTreeContext& context) {
    PreparedInitialTrees prepared;
    const auto& p = context.problem;
    const auto* plan = context.plan;
    const auto& input = context.input;
    const auto& x_um = context.x_um;
    const auto& y_um = context.y_um;
    std::vector<std::vector<int>> incident(p.nets.size());
    std::vector<char> malformed(p.nets.size(),false);
    if (plan) for (int b=0;b<int(plan->bonds.size());++b) {
        const auto& bond=plan->bonds[b];
        const bool pair=bond.ends.size()==2;
        for (const auto& e:bond.ends) {
            if (e.net<0 || e.net>=int(p.nets.size())) continue;
            if (!pair || e.terminal<0 || e.terminal>=int(p.nets[e.net].terminals.size()) ||
                !p.nets[e.net].terminals[e.terminal].is_hbt_boundary) malformed[e.net]=true;
            incident[e.net].push_back(b);
        }
    }
    std::vector<InitialTreeRecord> units;
    std::vector<std::vector<int>> unit_bonds;
    std::vector<char> visited(p.nets.size(),false);
    for (int n=0;n<int(p.nets.size());++n) {
        if (visited[n]) continue;
        InitialTreeRecord u;u.nets={n};visited[n]=true;
        std::set<int> bonds;
        bool valid=true;
        for (std::size_t head=0;head<u.nets.size();++head) {
            const int net=u.nets[head];
            if (malformed[net]) valid=false;
            for (int b:incident[net]) {
                bonds.insert(b);
                for (const auto& e:plan->bonds[b].ends) {
                    if (e.net<0 || e.net>=int(p.nets.size())) {valid=false;continue;}
                    if (!visited[e.net]) {visited[e.net]=true;u.nets.push_back(e.net);}
                }
            }
        }
        if (!valid) {++prepared.skipped.unsupported;continue;}
        // Local subnet trees plus mandatory edges form an RC tree exactly
        // when the connected subnet graph is a tree. A cyclic boundary graph
        // needs a jointly selected subnet forest; keep it intact for now.
        if (bonds.size()+1!=u.nets.size()) {
            ++prepared.skipped.unsupported;++prepared.skipped.cyclic_components;continue;
        }
        if (bonds.size()==1) {
            const auto& ends=plan->bonds[*bonds.begin()].ends;
            u.nets={ends[0].net,ends[1].net}; // Preserve the legacy two-side order.
        }
        int drivers=0;
        std::map<int,int> die_of;
        std::set<std::pair<int,int>> boundary_ids;
        for (int b:bonds) for (const auto& e:plan->bonds[b].ends)
            if (!boundary_ids.insert({e.net,e.terminal}).second) valid=false;
        for (int net:u.nets) {
            if (net>=int(input.size()) || !input[net].valid || input[net].clock ||
                input[net].cap_ff.size()!=p.nets[net].terminals.size() ||
                input[net].sink_weight.size()!=p.nets[net].terminals.size()) {valid=false;continue;}
            int die=-1,boundaries=0;
            for (int j=0;j<int(p.nets[net].terminals.size());++j) {
                const auto& t=p.nets[net].terminals[j];
                if (t.access_points.empty()) {valid=false;continue;}
                for (const auto& a:t.access_points) {
                    if (a.layer<0 || a.layer>=int(p.three_d.layer_to_die.size()) ||
                        a.x<0 || a.x>=int(x_um.size()) || a.y<0 || a.y>=int(y_um.size())) {valid=false;continue;}
                    const int d=p.three_d.layer_to_die[a.layer];
                    if (d<0 || (die>=0 && die!=d)) valid=false;
                    die=d;
                }
                if (t.is_hbt_boundary) {
                    ++boundaries;
                    if (!boundary_ids.count({net,j})) valid=false;
                    continue;
                }
                if (j>=int(input[net].mapped.size()) || !input[net].mapped[j]) valid=false;
                if (t.is_driver) {++drivers;u.driver_net=net;u.driver_terminal=j;}
            }
            if (boundaries!=int(incident[net].size())) valid=false;
            die_of[net]=die;
        }
        for (int b:bonds) {
            const auto& ends=plan->bonds[b].ends;
            if (die_of[ends[0].net]==die_of[ends[1].net]) valid=false;
        }
        if (drivers!=1) valid=false;
        if (u.driver_net>=0 && (input[u.driver_net].driver_terminal!=u.driver_terminal ||
            !std::isfinite(input[u.driver_net].driver_slack_ps))) valid=false;
        if (!valid) {++prepared.skipped.missing_timing;continue;}
        units.push_back(std::move(u));unit_bonds.emplace_back(bonds.begin(),bonds.end());
    }
    rankInitialCriticalities(units,input);
    prepared.unit_of_net.assign(p.nets.size(),-1);
    for (std::size_t i=0;i<units.size();++i) {
        auto& record=units[i];const int id=int(prepared.units.size());
        for (int net:record.nets) prepared.unit_of_net[net]=id;
        const int single=unit_bonds[i].size()==1?unit_bonds[i].front():-1;
        prepared.units.push_back({std::move(record),single,std::move(unit_bonds[i])});
        prepared.priority_order.push_back(id);
    }
    std::stable_sort(prepared.priority_order.begin(), prepared.priority_order.end(),
        [&](int a, int b) {
            return prepared.units[a].record.criticality > prepared.units[b].record.criticality;
        });
    return prepared;
}

// The caller supplies the production baseline without changing its geometry,
// a joint congestion check for the complete logical net, and the HBT commit.
// Only this unit's terminals and current site domain are inspected here.
template<class BuildBaseline, class Admissible, class Commit>
inline InitialTreeDecision optimizeInitialTreeUnit(
    InitialTreeContext& context, const InitialTreeUnit& unit,
    BuildBaseline&& build_baseline, Admissible&& admissible, Commit&& commit) {
    InitialTreeDecision decision;
    decision.record = unit.record;
    auto& u = decision.record;
    auto& p = context.problem;
    auto* plan = context.plan;
    const auto& input = context.input;
    const auto& x_um = context.x_um;
    const auto& y_um = context.y_um;
    const auto& tech = context.technology;
    const double timing_um_per_ps = context.timing_um_per_ps;
    const bool movable = context.movable;
    const bool cut = u.nets.size() == 2;
    auto* b = cut ? &plan->bonds[unit.bond_index] : nullptr;
    const auto incumbent = b ? std::make_pair(b->bx, b->by) : std::make_pair(0, 0);
    const auto* resource = cut ? &p.three_d.bonding_resources.at(b->original.resource) : nullptr;
    auto siteInputs = [&](std::pair<int, int> site,
                          std::vector<embedded::AccessPoint>& boundary,
                          std::vector<std::vector<InitialXY>>& pins,
                          std::vector<InitialXY>& roots) {
        boundary.clear(); pins.assign(u.nets.size(), {}); roots.assign(u.nets.size(), {});
        if (cut) for (int k = 0; k < 2; ++k) {
            const auto a = plan->access(*b, site.first, site.second, b->ends[k]);
            boundary.push_back({a[0], a[1], a[2]});
        }
        for (int k = 0; k < int(u.nets.size()); ++k) {
            const int net = u.nets[k];
            for (int j = 0; j < int(p.nets[net].terminals.size()); ++j) {
                const auto& t = p.nets[net].terminals[j];
                const auto& a = t.is_hbt_boundary ? boundary[k] :
                    t.access_points.at(std::max(0, t.preferred_access_point));
                if (a.x < 0 || a.x >= int(x_um.size()) || a.y < 0 || a.y >= int(y_um.size()))
                    return false;
                pins[k].push_back({a.x, a.y});
                if ((net == u.driver_net && j == u.driver_terminal) ||
                    (net != u.driver_net && t.is_hbt_boundary)) roots[k] = {a.x, a.y};
            }
        }
        return true;
    };
    std::vector<embedded::AccessPoint> original_boundary;
    std::vector<std::vector<InitialXY>> original_pins;
    std::vector<InitialXY> original_roots;
    if (!siteInputs(incumbent, original_boundary, original_pins, original_roots)) {
        return decision;
    }
    auto& incumbent_trees = decision.selected;
    for (int k = 0; k < int(u.nets.size()); ++k)
        incumbent_trees.push_back(build_baseline(u.nets[k], original_pins[k], original_roots[k]));
    const auto before = tech.score(p, input, u.nets, incumbent_trees, original_boundary,
                                   u.driver_net, u.driver_terminal, resource);
    // The production baseline is the reference, not a topology rebuilt by
    // this initializer. If it cannot be scored, retain that original path.
    if (!before.valid) {
        // Unsupported baseline waveforms retain the exact production seed.
        // A failed candidate must never become a linear-vs-Ceff comparison.
        decision.ceff_failed_baseline = before.driver_ceff;
        return decision;
    }
    u.driver_ceff = before.driver_ceff;
    u.candidates = 1;
    InitialTreeScore best = before;
    std::vector<InitialTree> best_trees;
    auto chosen = incumbent;
    int best_pd = 0;
    std::vector<std::pair<int, int>> sites{incumbent};
    if (cut && movable) for (auto site : initialTimingSites(*plan, *b, input))
        if (site != incumbent) sites.push_back(site);
    std::set<std::vector<int>> projected_sites;
    for (auto site : sites) {
        if (cut && !plan->available(*b, site.first, site.second)) continue;
        std::vector<embedded::AccessPoint> boundary = original_boundary;
        std::vector<std::vector<InitialXY>> pins = original_pins;
        std::vector<InitialXY> roots = original_roots;
        if (site != incumbent && !siteInputs(site, boundary, pins, roots)) continue;
        std::vector<int> projected;
        for (const auto& a : boundary) { projected.push_back(a.layer); projected.push_back(a.x); projected.push_back(a.y); }
        if (!projected_sites.insert(projected).second) continue;
        std::vector<std::array<InitialTree, 2>> candidates;
        for (int k = 0; k < int(u.nets.size()); ++k) {
            InitialTree baseline = site == incumbent ? incumbent_trees[k] :
                build_baseline(u.nets[k], pins[k], roots[k]);
            const auto pd = coreflow::build(pins[k], roots[k], x_um, y_um, u.alpha);
            candidates.push_back({std::move(baseline), InitialTree{pd.tree.nodes, pd.tree.edges}});
        }
        ++u.sites;
        for (int mask = 0; mask < (1 << int(u.nets.size())); ++mask) {
            // Its score was computed once, before creating any proposal.
            if (site == incumbent && mask == 0) continue;
            std::vector<InitialTree> trees;
            int pd_sides = 0;
            for (int k = 0; k < int(u.nets.size()); ++k) {
                const int pd = (mask >> k) & 1; pd_sides += pd;
                trees.push_back(candidates[k][pd]);
            }
            const auto score = tech.score(p, input, u.nets, trees, boundary,
                                          u.driver_net, u.driver_terminal, resource);
            ++u.candidates;
            if (!score.valid && score.driver_ceff) ++u.ceff_failed_candidates;
            if (!score.valid || !(score.objective(timing_um_per_ps) <
                    best.objective(timing_um_per_ps) - 1e-9)) continue;
            if (!admissible(u.nets, incumbent_trees, trees, boundary)) {
                ++decision.congestion_rejected; continue;
            }
            best = score; best_trees = std::move(trees); chosen = site; best_pd = pd_sides;
        }
    }
    if (!best_trees.empty()) {
        if (cut && chosen != incumbent) {
            commit(*b, chosen.first, chosen.second); u.moved = true;
        }
        // Return both sides together, including an unchanged accepted side.
        // The aggregate seeds map will contain only actual replacements.
        decision.selected = std::move(best_trees);
        u.accepted = true;
        u.pd_sides = best_pd;
    }
    u.wire_before = before.wire; u.wire_after = best.wire;
    u.loss_before = before.loss; u.loss_after = best.loss;
    if (u.driver_ceff) {
        u.ceff_before = before.driver.response.ceff;
        u.ceff_after = best.driver.response.ceff;
        u.driver_loss_before = before.driver.loss_ps;
        u.driver_loss_after = best.driver.loss_ps;
        u.driver_slew_before = before.driver.output_slew_ps;
        u.driver_slew_after = best.driver.output_slew_ps;
    }
    u.max_delay_before = before.max_delay; u.max_delay_after = best.max_delay;
    u.max_stretch_before = before.max_stretch; u.max_stretch_after = best.max_stretch;
    decision.scored = true;
    return decision;
}

// Whole-component production entry point. Every trial is priced against the
// same removed-incumbent resource background and passed to one joint admission
// callback. Coordinate descent bounds work by sites * bonds * sweeps; it never
// enumerates an exponential product of all subnet topology/site choices.
inline bool treeCacheOn() {
    static const bool v=[]{const char* e=std::getenv("MYGR_TREE_CACHE");return e && std::atoi(e)!=0;}();
    return v;
}
// MYGR_TREE_CACHE counters (log only)
inline std::atomic<long long> tree_cache_lookups{0},tree_cache_hits{0},tree_cache_builds{0},tree_cache_build_ns{0};
inline bool initialCeffAlternativeEnabled() {
    const char* value=std::getenv("MYGR_INITIAL_PD_CEFF_ALTERNATIVE");
    return value && std::atoi(value)!=0;
}
// A failed primary Ceff solve does not exhaust the topology domain. A valid
// incumbent permits comparison with another PD tree under the same model.
// This is candidate generation only; final admission still minimizes total J.
inline bool initialCeffAlternativeNeeded(const InitialTreeScore& incumbent,
                                        const InitialTreeScore& primary) {
    return incumbent.valid && incumbent.driver_ceff && !primary.valid &&
           primary.driver_ceff &&
           std::strcmp(primary.driver.failure_reason,"solve_nonconverged")==0;
}
template<class BuildBaseline, class Admissible, class Commit>
inline InitialTreeDecision optimizeInitialTreeComponent(
    InitialTreeContext& context, const InitialTreeUnit& unit,
    BuildBaseline&& build_baseline, Admissible&& admissible, Commit&& commit,
    InitialTreeCandidatePool* collect = nullptr) {
    InitialTreeDecision decision;decision.record=unit.record;
    auto& record=decision.record;
    const auto& p=context.problem;auto* plan=context.plan;
    const auto& technology=context.technology;
    const auto& input=context.input;
    const auto& net_ids=record.nets;
    if (net_ids.empty() || (!unit.bond_indices.empty() && !plan)) return decision;
    std::map<int,int> parent_terminal;
    std::set<int> reached{record.driver_net};
    std::vector<int> order{record.driver_net};
    for (std::size_t head=0;head<order.size();++head)
        for (int index:unit.bond_indices) {
            const auto& bond=plan->bonds.at(index);
            if (bond.ends.size()!=2) return decision;
            for (int side=0;side<2;++side) if (bond.ends[side].net==order[head]) {
                const auto& remote=bond.ends[1-side];
                if (reached.insert(remote.net).second) {
                    order.push_back(remote.net);parent_terminal[remote.net]=remote.terminal;
                }
            }
        }
    if (reached.size()!=net_ids.size()) return decision;
    InitialTreeProposal original;
    for (int index:unit.bond_indices) {
        const auto& bond=plan->bonds.at(index);
        original.sites.push_back({index,bond.bx,bond.by});
    }
    auto resolve = [&](InitialTreeProposal& proposal,
                       std::vector<std::vector<InitialXY>>& pins,
                       std::vector<InitialXY>& roots) {
        proposal.boundaries.clear();
        std::map<std::pair<int,int>,embedded::AccessPoint> boundary;
        std::set<std::tuple<int,int,int>> occupied;
        for (const auto& site:proposal.sites) {
            const auto& bond=plan->bonds.at(site.bond_index);
            if (!plan->available(bond,site.bx,site.by) ||
                !occupied.emplace(bond.original.resource,site.bx,site.by).second) return false;
            for (const auto& end:bond.ends) {
                const auto a=plan->access(bond,site.bx,site.by,end);
                const embedded::AccessPoint point{a[0],a[1],a[2]};
                if (!boundary.emplace(std::make_pair(end.net,end.terminal),point).second) return false;
                proposal.boundaries.push_back({end.net,end.terminal,site.bond_index,point});
            }
        }
        pins.assign(net_ids.size(),{});roots.assign(net_ids.size(),{});
        for (int k=0;k<int(net_ids.size());++k) {
            const int net=net_ids[k];
            bool rooted=false;
            for (int terminal=0;terminal<int(p.nets[net].terminals.size());++terminal) {
                const auto& t=p.nets[net].terminals[terminal];
                const auto found=boundary.find({net,terminal});
                if (t.is_hbt_boundary && found==boundary.end()) return false;
                const auto& a=t.is_hbt_boundary?found->second:
                    t.access_points.at(std::max(0,t.preferred_access_point));
                if (a.x<0 || a.x>=int(context.x_um.size()) ||
                    a.y<0 || a.y>=int(context.y_um.size())) return false;
                pins[k].push_back({a.x,a.y});
                if ((net==record.driver_net && terminal==record.driver_terminal) ||
                    (net!=record.driver_net && parent_terminal.count(net) &&
                     terminal==parent_terminal.at(net))) {
                    roots[k]={a.x,a.y};rooted=true;
                }
            }
            if (!rooted) return false;
        }
        return true;
    };
    std::vector<std::vector<InitialXY>> original_pins;
    std::vector<InitialXY> original_roots;
    if (!resolve(original,original_pins,original_roots)) return decision;
    initial_tree_detail::BaselineTreeCache baseline_cache(record);
    const auto baselineTree = [&](int net, const std::vector<InitialXY>& pins, InitialXY root) -> const InitialTree& {
        return baseline_cache.get(net, pins, root, build_baseline);
    };
    for (int k=0;k<int(net_ids.size());++k)
        decision.selected.push_back(baselineTree(net_ids[k],original_pins[k],original_roots[k]));
    const auto incumbents=decision.selected;
    const auto before=technology.scoreComponent(p,input,net_ids,incumbents,original,
                                                record.driver_net,record.driver_terminal,plan);
    ++record.score_evaluations;
    decision.proposal=original;
    if (collect) collect->candidates.push_back(
        {incumbents, original, std::vector<char>(net_ids.size(), false), before});
    if (!before.valid) {decision.ceff_failed_baseline=before.driver_ceff;return decision;}
    record.driver_ceff=before.driver_ceff;record.candidates=1;record.sites=1;
    auto best=before;auto best_trees=incumbents;auto best_proposal=original;
    int real_sinks=0;
    for(int net:net_ids) for(const auto& terminal:p.nets[net].terminals)
        real_sinks+=!terminal.is_driver && !terminal.is_hbt_boundary;
    const bool selective=search_budget::enabled();
    const auto budget=search_budget::choose(selective,record.criticality,real_sinks,
                                            int(unit.bond_indices.size()));
    record.reduced_search=!budget.rich;
    std::vector<char> best_pd(net_ids.size(),false);
    // Within one unit, source models/weights, technology and pin identities
    // are frozen. The coordinate pass often revisits the incumbent or the
    // already scored all-PD tree (every single-subnet unit does both). Cache
    // exact input representations, not a lossy topology hash. Every promising
    // hit still passes the original resource admission callback below.
    struct KeyHash {
        std::size_t operator()(const std::vector<int>& key) const {
            std::size_t hash=0;
            for (int value:key)
                hash^=std::hash<int>{}(value)+std::size_t(0x9e3779b9)+(hash<<6)+(hash>>2);
            return hash;
        }
    };
    const auto scoreKey=[](const std::vector<InitialTree>& trees,
                          const InitialTreeProposal& proposal) {
        std::size_t size=3+proposal.sites.size()*3+proposal.boundaries.size()*6;
        for (const auto& tree:trees) size+=2+2*tree.nodes.size()+2*tree.edges.size();
        std::vector<int> key;key.reserve(size);key.push_back(static_cast<int>(trees.size()));
        for (const auto& tree:trees) {
            key.push_back(static_cast<int>(tree.nodes.size()));
            for (const auto& node:tree.nodes) {key.push_back(node[0]);key.push_back(node[1]);}
            key.push_back(static_cast<int>(tree.edges.size()));
            for (const auto& edge:tree.edges) {key.push_back(edge.first);key.push_back(edge.second);}
        }
        key.push_back(static_cast<int>(proposal.sites.size()));
        for (const auto& site:proposal.sites)
            for (int value:{site.bond_index,site.bx,site.by}) key.push_back(value);
        key.push_back(static_cast<int>(proposal.boundaries.size()));
        for (const auto& boundary:proposal.boundaries)
            for (int value:{boundary.net,boundary.terminal,boundary.bond_index,
                           boundary.access.layer,boundary.access.x,boundary.access.y}) key.push_back(value);
        return key;
    };
    std::unordered_map<std::vector<int>,InitialTreeScore,KeyHash> score_cache;
    score_cache.emplace(scoreKey(incumbents,original),before);
    auto consider = [&](const std::vector<InitialTree>& trees,
                        const InitialTreeProposal& proposal,const std::vector<char>& pd) {
        auto key=scoreKey(trees,proposal);
        const auto found=score_cache.find(key);
        InitialTreeScore score;
        if (found!=score_cache.end()) {score=found->second;++record.score_cache_hits;}
        else {
            score=technology.scoreComponent(p,input,net_ids,trees,proposal,
                                             record.driver_net,record.driver_terminal,plan);
            ++record.score_evaluations;score_cache.emplace(std::move(key),score);
            if (collect && score.valid)
                collect->candidates.push_back({trees, proposal, pd, score});
        }
        ++record.candidates;
        if (!score.valid && score.driver_ceff) ++record.ceff_failed_candidates;
        if (!score.valid || !(score.objective(context.timing_um_per_ps)<
                              best.objective(context.timing_um_per_ps)-1e-9)) return false;
        if (!admissible(net_ids,incumbents,trees,proposal)) {++decision.congestion_rejected;return false;}
        best=score;best_trees=trees;best_proposal=proposal;best_pd=pd;
        return true;
    };
    std::map<std::vector<InitialXY>,InitialTree> pd_cache;
    const auto pdTree = [&](const std::vector<InitialXY>& pins,InitialXY root) {
        auto key=pins;key.insert(key.begin(),root);
        const auto found=pd_cache.find(key);
        if (found!=pd_cache.end()) {++record.pd_cache_hits;return found->second;}
        coreflow::Options options;options.refine=budget.ancestor_refinement;
        if (treeCacheOn()) {
            const bool profile = diagnostics::componentProfile();
            if (profile) ++tree_cache_lookups;
            const auto shared_key=std::make_pair(std::make_pair(double(record.alpha),int(budget.ancestor_refinement)),key);
            {
                std::lock_guard<std::mutex> lock(context.shared_pd_mu);
                const auto hit=context.shared_pd.find(shared_key);
                if (hit!=context.shared_pd.end()) {
                    if (profile) ++tree_cache_hits;
                    ++record.pd_cache_hits;
                    InitialTree tree=hit->second;pd_cache.emplace(std::move(key),tree);return tree;
                }
            }
            const auto t0=profile ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
            const auto result=coreflow::build(pins,root,context.x_um,context.y_um,record.alpha,options);
            if (profile) tree_cache_build_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-t0).count();
            if (profile) ++tree_cache_builds;
            ++record.pd_builds;
            InitialTree tree{result.tree.nodes,result.tree.edges};
            {std::lock_guard<std::mutex> lock(context.shared_pd_mu);context.shared_pd.emplace(shared_key,tree);}
            pd_cache.emplace(std::move(key),tree);
            return tree;
        }
        const auto result=coreflow::build(pins,root,context.x_um,context.y_um,record.alpha,options);
        ++record.pd_builds;
        InitialTree tree{result.tree.nodes,result.tree.edges};pd_cache.emplace(std::move(key),tree);
        return tree;
    };
    std::vector<InitialTree> initial_pd;
    for (int k=0;k<int(net_ids.size());++k) initial_pd.push_back(pdTree(original_pins[k],original_roots[k]));
    consider(initial_pd,original,std::vector<char>(net_ids.size(),true));
    if (initialCeffAlternativeEnabled() && net_ids.size()==1 &&
        unit.bond_indices.empty() && record.alpha>0.01 &&
        initialCeffAlternativeNeeded(before,score_cache.at(scoreKey(initial_pd,original)))) {
        // The low-alpha endpoint offers a different source/load distribution.
        // Preserve primary and incumbent candidates, and score this geometry
        // with exactly their frozen full-net RC, Ceff and sensitivity inputs.
        coreflow::Options options;options.refine=budget.ancestor_refinement;
        const auto alternative=coreflow::build(original_pins[0],original_roots[0],
            context.x_um,context.y_um,0.01,options);
        ++record.pd_builds;++record.ceff_alternative_builds;
        consider({InitialTree{alternative.tree.nodes,alternative.tree.edges}},original,{true});
    }
    // The topology coordinate pass retains the best combination of incumbent
    // and PD/refined alternatives without the former 2^subnets mask.
    for (int pass=0;pass<(selective && net_ids.size()==1?0:budget.topology_sweeps);++pass) {
        bool improved=false;
        for (int side=0;side<int(net_ids.size());++side) {
            for (int use_pd=0;use_pd<2;++use_pd) {
                auto trial=best_trees;auto flags=best_pd;
                trial[side]=use_pd?initial_pd[side]:incumbents[side];flags[side]=use_pd;
                improved=consider(trial,best_proposal,flags)||improved;
            }
        }
        if (!improved) break;
    }
    if (context.movable) for (int sweep=0;sweep<budget.hbt_sweeps;++sweep) {
        bool improved=false;
        for (std::size_t coordinate=0;coordinate<original.sites.size();++coordinate) {
            const int index=original.sites[coordinate].bond_index;
            const auto& bond=plan->bonds.at(index);
            std::set<std::vector<int>> projected;
            for (auto site:initialTimingSites(*plan,bond,input)) {
                if (site==std::make_pair(best_proposal.sites[coordinate].bx,best_proposal.sites[coordinate].by)) continue;
                auto trial_proposal=best_proposal;
                trial_proposal.sites[coordinate]={index,site.first,site.second};
                std::vector<std::vector<InitialXY>> pins;
                std::vector<InitialXY> roots;
                if (!resolve(trial_proposal,pins,roots)) continue;
                std::vector<int> key;
                for (const auto& a:trial_proposal.boundaries) {
                    key.push_back(a.net);key.push_back(a.terminal);
                    key.push_back(a.access.layer);key.push_back(a.access.x);key.push_back(a.access.y);
                }
                if (!projected.insert(key).second) continue;
                ++record.sites;
                auto base_trees=best_trees;auto flags=best_pd;
                std::vector<int> touched;
                for (int side=0;side<int(net_ids.size());++side)
                    for (const auto& endpoint:bond.ends) if (endpoint.net==net_ids[side]) {
                        touched.push_back(side);
                        base_trees[side]=baselineTree(net_ids[side],pins[side],roots[side]);flags[side]=false;
                    }
                improved=consider(base_trees,trial_proposal,flags)||improved;
                auto all_pd=base_trees;auto all_flags=flags;
                for (int side:touched) {
                    auto trial=base_trees;auto trial_flags=flags;
                    trial[side]=pdTree(pins[side],roots[side]);trial_flags[side]=true;
                    all_pd[side]=trial[side];all_flags[side]=true;
                    improved=consider(trial,trial_proposal,trial_flags)||improved;
                }
                improved=consider(all_pd,trial_proposal,all_flags)||improved;
            }
        }
        if (!improved) break;
    }
    if (best.objective(context.timing_um_per_ps)<before.objective(context.timing_um_per_ps)-1e-9) {
        // The caller validates all endpoint updates before atomically applying
        // the complete proposal. Input-net/terminal/HBT identities are stable.
        commit(best_proposal);
        decision.selected=std::move(best_trees);decision.proposal=std::move(best_proposal);
        record.accepted=true;
        record.pd_sides=int(std::count(best_pd.begin(),best_pd.end(),true));
        for (std::size_t i=0;i<original.sites.size();++i)
            record.moved=record.moved || original.sites[i].bx!=decision.proposal.sites[i].bx ||
                                         original.sites[i].by!=decision.proposal.sites[i].by;
    }
    record.wire_before=before.wire;record.wire_after=best.wire;
    record.loss_before=before.loss;record.loss_after=best.loss;
    record.max_delay_before=before.max_delay;record.max_delay_after=best.max_delay;
    record.max_stretch_before=before.max_stretch;record.max_stretch_after=best.max_stretch;
    if (record.driver_ceff) {
        record.ceff_before=before.driver.response.ceff;record.ceff_after=best.driver.response.ceff;
        record.driver_loss_before=before.driver.loss_ps;record.driver_loss_after=best.driver.loss_ps;
        record.driver_slew_before=before.driver.output_slew_ps;record.driver_slew_after=best.driver.output_slew_ps;
    }
    decision.scored=true;
    return decision;
}

// No resource reads or commits are permitted in build_baseline here. The
// caller supplies frozen CA/SLT geometry at original APs, either unpublished
// or retained from Stage1, and pure CoreFlow alpha=0 geometry at moved APs.
// Existing PD/score caches remain unit-local. Coordinate descent still bounds
// the multi-HBT candidate domain. Generation does not publish any geometry.
template<class BuildBaseline>
inline std::vector<InitialTreeCandidatePool> generateInitialTreeBatch(
    InitialTreeContext& context, const std::vector<const InitialTreeUnit*>& units,
    BuildBaseline&& build_baseline, int threads, int* actual_workers = nullptr,
    ::f3dgr::JoinedTaskTeam* team = nullptr) {
    std::vector<InitialTreeCandidatePool> pools(units.size());
    std::vector<std::exception_ptr> failures(units.size());
    static const bool profile_work = [] {
        const char* value=std::getenv("MYGR_INITIAL_WORK_PROFILE");
        return value && std::atoi(value)!=0;
    }();
    int workers = 1;
    auto generate = [&](std::size_t index) {
        const auto started=profile_work?std::chrono::steady_clock::now():std::chrono::steady_clock::time_point{};
        try {
            auto& pool = pools[index];
            pool.timing_um_per_ps = context.timing_um_per_ps;
            pool.work = optimizeInitialTreeComponent(context, *units[index], build_baseline,
                [](const auto&, const auto&, const auto&, const auto&) { return true; },
                [](const InitialTreeProposal&) {}, &pool);
        } catch (...) { failures[index] = std::current_exception(); }
        if(profile_work) pools[index].generation_wall_seconds=
            std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    };
    if(team) {
        team->forEach(units.size(),generate);workers=team->workers();
    } else {
#ifdef _OPENMP
    const bool parallel = threads > 1 && units.size() > 1 && !omp_in_parallel();
    if (parallel) {
#pragma omp parallel num_threads(threads)
        {
#pragma omp single
            workers = omp_get_num_threads();
#pragma omp for schedule(dynamic, 1)
            for (int index = 0; index < int(units.size()); ++index) generate(index);
        }
    } else
#else
    (void)threads;
#endif
    { for (std::size_t index = 0; index < units.size(); ++index) generate(index); }
    }
    if (actual_workers) *actual_workers = workers;
    // No component has been released or published yet. Re-throw in stable
    // component order only after every worker joined; failed batches are atomic.
    for (const auto& failure : failures) if (failure) std::rethrow_exception(failure);
    return pools;
}

// Stable candidate-order reduction uses the caller's *current* resource
// background. The caller removes either a retained incumbent's journal or an
// unpublished donor's compact reference; this API never adjusts the ledger.
// It never rebuilds RC or solves Ceff. Inputs belonging to this component must
// remain unchanged since generation; disjoint earlier commits may change
// shared congestion/HBT occupancy, handled by admissible.
struct InitialTreeNoResourceCost {
    double operator()(const std::vector<int>&,const std::vector<InitialTree>&,
                      const std::vector<InitialTree>&,const InitialTreeProposal&) const { return 0; }
};
template<class Admissible, class Commit,class ResourceCost=InitialTreeNoResourceCost>
inline InitialTreeDecision admitInitialTreeCandidates(
    InitialTreeCandidatePool pool, Admissible&& admissible, Commit&& commit,
    ResourceCost&& resource_cost={}) {
    auto decision = std::move(pool.work);
    auto& record = decision.record;
    record.accepted = false; record.moved = false; record.pd_sides = 0;
    decision.congestion_rejected = 0;
    if (pool.candidates.empty()) return decision;
    const auto& original = pool.candidates.front();
    decision.selected = original.trees; decision.proposal = original.proposal;
    if (!decision.scored) return decision;
    std::size_t winner = 0;
    const double original_cost=original.score.objective(pool.timing_um_per_ps);
    double winner_cost=original_cost;
    for (std::size_t index = 1; index < pool.candidates.size(); ++index) {
        const auto& candidate = pool.candidates[index];
        const double electrical=candidate.score.objective(pool.timing_um_per_ps);
        if (!candidate.score.valid || !std::isfinite(electrical)) continue;
        if (!admissible(record.nets, original.trees, candidate.trees, candidate.proposal)) {
            ++decision.congestion_rejected; continue;
        }
        // The callback prices proposed-minus-original union on the current
        // resource image. It runs once, without new RC/Ceff evaluation.
        const double delta=resource_cost(record.nets,original.trees,candidate.trees,candidate.proposal);
        if (!std::isfinite(delta)) { ++decision.congestion_rejected; continue; }
        // One total objective governs acceptance. Individual wire, delay or
        // congestion terms may increase when their combined cost decreases.
        const double cost=electrical+delta;
        if (!std::isfinite(cost) || !(cost<winner_cost-1e-9)) {
            if (electrical<pool.candidates[winner].score.objective(pool.timing_um_per_ps)-1e-9)
                ++decision.congestion_rejected;
            continue;
        }
        winner = index;
        winner_cost=cost;
    }
    const auto& selected = pool.candidates[winner];
    const auto& before = original.score;
    const auto& after = selected.score;
    if (winner != 0) {
        commit(selected.proposal);
        decision.selected = selected.trees; decision.proposal = selected.proposal;
        record.accepted = true;
        record.pd_sides = int(std::count(selected.pd.begin(), selected.pd.end(), true));
        for (std::size_t i = 0; i < original.proposal.sites.size(); ++i)
            record.moved = record.moved ||
                original.proposal.sites[i].bx != selected.proposal.sites[i].bx ||
                original.proposal.sites[i].by != selected.proposal.sites[i].by;
    }
    record.wire_before = before.wire; record.wire_after = after.wire;
    record.loss_before = before.loss; record.loss_after = after.loss;
    record.max_delay_before = before.max_delay; record.max_delay_after = after.max_delay;
    record.max_stretch_before = before.max_stretch; record.max_stretch_after = after.max_stretch;
    if (record.driver_ceff) {
        record.ceff_before = before.driver.response.ceff; record.ceff_after = after.driver.response.ceff;
        record.driver_loss_before = before.driver.loss_ps; record.driver_loss_after = after.driver.loss_ps;
        record.driver_slew_before = before.driver.output_slew_ps;
        record.driver_slew_after = after.driver.output_slew_ps;
    }
    return decision;
}

// Select unpublished geometry without applying its HBT/AP proposal. The caller
// prepares the complete component before one atomic first publication, even
// when record.accepted is false or the original electrical model is unscorable.
// selected is empty only if generation could not resolve the original unit;
// that case requires the caller's validated donor fallback, never a skipped net.
template<class Admissible,class ResourceCost=InitialTreeNoResourceCost>
inline InitialTreeDecision selectInitialTreeCandidates(
    InitialTreeCandidatePool pool, Admissible&& admissible,ResourceCost&& resource_cost={}) {
    return admitInitialTreeCandidates(std::move(pool),
        std::forward<Admissible>(admissible), [](const InitialTreeProposal&) {},
        std::forward<ResourceCost>(resource_cost));
}

// Call after the scheduler has consumed selected. Only actual replacements
// enter seeds; kept or unscorable incumbents remain available in Decision.
inline void accumulateInitialTreeDecision(InitialTreeStats& stats,
                                          InitialTreeDecision decision) {
    stats.congestion_rejected += decision.congestion_rejected;
    stats.ceff_failed_baselines += decision.ceff_failed_baseline ? 1 : 0;
    if (!decision.scored) { ++stats.failed; return; }
    auto& record = decision.record;
    (record.driver_ceff ? stats.ceff_units : stats.linear_units)++;
    stats.ceff_failed_candidates += record.ceff_failed_candidates;
    if (record.accepted) {
        ++stats.accepted;
        for (int k = 0; k < int(record.nets.size()); ++k)
            stats.seeds[record.nets[k]] = std::move(decision.selected[k]);
        stats.pd_sides += record.pd_sides;
        stats.moved += record.moved ? 1 : 0;
    }
    (record.nets.size() > 1 ? stats.cut : stats.local)++;
    stats.multi_hbt += record.nets.size() > 2;
    stats.records.push_back(std::move(record));
}

// Full-design compatibility wrapper, with exactly the same explicit
// baseline/admission/commit contract and criticality order as before.
template<class BuildBaseline, class Admissible, class Commit>
inline InitialTreeStats initializeCoreflowTrees(
    embedded::Problem& p, hbt_relocation::Plan* plan,
    const std::vector<timing::InitialNetTiming>& input,
    const std::vector<double>& x_um, const std::vector<double>& y_um,
    double timing_um_per_ps, bool movable, BuildBaseline build_baseline,
    Admissible admissible, Commit commit) {
    InitialTreeContext context(p, plan, input, x_um, y_um, timing_um_per_ps, movable);
    auto prepared = prepareInitialTreeUnits(context);
    InitialTreeStats stats = std::move(prepared.skipped);
    for (int id : prepared.priority_order) {
        if (prepared.units[id].bond_indices.size()>1) {++stats.unsupported;continue;}
        auto decision = optimizeInitialTreeUnit(context, prepared.units[id],
                                                build_baseline, admissible, commit);
        accumulateInitialTreeDecision(stats, std::move(decision));
    }
    return stats;
}

} // namespace f3dgr::td
