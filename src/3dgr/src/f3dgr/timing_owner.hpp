#pragma once

// Route-bound timing owner, gradients, and serial reference acceptance.
//
//   canonical route (route slots + pin-access extra routes)
//     -> per-net RC tree (route_rc_tree.hpp, merged HBT convention)
//     -> RC networks injected into the reference STA (adapter callback)
//     -> fast timer built from the route-bound snapshot and calibrated
//     -> at later checkpoints: fast prediction vs reference STA.
//
// Legacy reference convention: a split placeholder graph with remote load
// folded onto its HBT pin. This is not the official whole-net passive STA
// model, even when the nominal bond is 3 ohm / 0.6 fF. Passive integration
// must align reference graph, fast delays, source loads and route gradients.
//
// Must be included after the routing database (db::nets, routes, IDX_decode,
// layer_index, three_d_layer_to_die, elapsed_time, LOG).

#include <filesystem>
#include <system_error>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <iomanip>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <cstring>
#include <unordered_map>
#include <vector>

#include "routing_flow.hpp"
#include "fast_timer.hpp"
#include "ceff.hpp"
#include "calibrated_tree_cost.hpp"
#include "frozen_endpoint_anchor.hpp"
#include "guide_endpoint_cost.hpp"
#include "guide_candidate_policy.hpp"
#include "route_rc_tree.hpp"
#include "route_rc_tree_memo.hpp"
#include "pin_stub_index.hpp"
#include "ramp_pole_slew.hpp"
#include "td_pala.hpp"
#include "crit_real_len.hpp"
#include "timing_snapshot.hpp"
#include "timing_slew.hpp"
#include "passive_rc_network.hpp"

namespace f3dgr::timing {

struct OwnerHbtBoundary {
    int terminal = -1;
    bool is_driver = false;
    std::string instance;
};

struct OwnerNetInput {
    // Problem terminal index of each db pin (db order: drivers first).
    std::vector<int> db_to_problem;
    std::vector<int> problem_to_db;
    // HBT boundary terminal of this presplit net (problem index) and the
    // HBT instance, plus whether that terminal is the driver (upper side).
    int hbt_terminal = -1;
    bool hbt_terminal_is_driver = false;
    std::string hbt_instance;
    // Every mandatory boundary of a subnet. The singular fields above remain
    // the compatibility image for existing pair-specific route observers.
    std::vector<OwnerHbtBoundary> hbt_boundaries;

    bool isHbtTerminal(int terminal) const {
        if (terminal < 0) return false;
        if (terminal == hbt_terminal) return true;
        return std::any_of(hbt_boundaries.begin(), hbt_boundaries.end(),
            [terminal](const OwnerHbtBoundary& b) { return b.terminal == terminal; });
    }
};

struct GuideRcReplacement {
    int net = -1;
    const RouteRcTree* before = nullptr;
    const RouteRcTree* after = nullptr;
};

class TimingOwner {
    friend struct PassiveOwnerTestAccess;
    // All electrical terms in one score must refer to the same STA epoch.
    struct ElectricalView {
        const TimingSnapshot& snapshot;
        const std::vector<double>& arc_weights;
        const std::vector<double>& slew_adjoints;
        const std::vector<InitialNetTiming>* fixed_modes = nullptr;
    };
public:
    bool configured() const { return configured_; }
    double lastPublishedObjectiveDeltaUm() const { return last_published_delta_um_; }

    // The layer RC table without a reference STA run: the route loop break
    // needs it also when MYGR_TD_REPORT=0 skips bind() (E35 C1).
    bool ensureTechnology() {
        if (!configured_) return false;
        return (int)tech_.layers.size() == db::L || buildTechnology();
    }

    // Freeze score normalization once for this run, before any candidate is
    // selected. Later route-bound snapshots update derivatives, not units.
    void configureRoutingObjective() {
        auto& c = f3dgr::routing_objective::config();
        if (!c.enabled || !ensureTechnology()) return;
        const double hpwl = initial_reference_hpwl_um_ > 0.0
                                ? initial_reference_hpwl_um_ : totalHpwlUm();
        applyTimingNormalization(hpwl);
    }

    void configure(TimingSnapshot imported, ReferenceTimingCallback callback,
                   std::vector<OwnerNetInput> nets, int bottom_layers,
                   double hbt_r_ohm, double hbt_c_ff) {
        imported_ = std::move(imported);
        initial_reference_hpwl_um_ = 0.0;
        initial_tree_inputs_.clear();
        trunk_arc_weights_.clear();
        pin_slew_adjoint_.clear();
        trunk_slew_ = false;
        place_split_ = false;
        place_logged_ = false;
        bound_ = false;
        grouped_calibration_ready_ = false;
        route_tree_memo_.clear();
        merged_pairs_ = 0;
        td::palaTiming().reference_prepare = {};
        td::palaTiming().reference_validate = {};
        td::palaTiming().maze_reconnect_model = {};
        td::palaTiming().pala_connection_model = {};
        td::palaTiming().prepare_pala_connections = {};
        td::palaTiming().reference_unmodelled = {};
        td::palaTiming().reference_finish = {};
        td::palaTiming().physical_endpoint_delta = {};
        const char* consistent = std::getenv("MYGR_TD_CONSISTENT");
        consistent_ = consistent != nullptr && std::atoi(consistent) != 0;
        callback_ = std::move(callback);
        nets_ = std::move(nets);
        bottom_layers_ = bottom_layers;
        hbt_r_ohm_ = hbt_r_ohm;
        hbt_c_ff_ = hbt_c_ff;
        // Pair presplit subnets through their HBT instance.
        std::unordered_map<std::string, int> upper_of;
        for (int i = 0; i < (int)nets_.size(); ++i)
            if (nets_[i].hbt_terminal >= 0 && nets_[i].hbt_terminal_is_driver)
                upper_of[nets_[i].hbt_instance] = i;
        lower_partner_.assign(nets_.size(), -1);
        upper_partner_.assign(nets_.size(), -1);
        for (int i = 0; i < (int)nets_.size(); ++i) {
            if (nets_[i].hbt_terminal < 0 || nets_[i].hbt_terminal_is_driver)
                continue;
            const auto it = upper_of.find(nets_[i].hbt_instance);
            if (it == upper_of.end()) continue;
            lower_partner_[i] = it->second;   // i is the lower subnet
            upper_partner_[it->second] = i;   // it->second is the upper one
            merged_pairs_++;
        }
        // Initial/grouped scoring follows the complete mandatory-HBT component,
        // independently of the legacy one-pair route observer above.
        std::map<std::string, std::vector<int>> boundary_nets;
        std::vector<std::vector<int>> adjacent(nets_.size());
        std::vector<unsigned char> complete(nets_.size(), 1);
        for (int net = 0; net < static_cast<int>(nets_.size()); ++net) {
            auto& identity = nets_[net];
            if (identity.hbt_boundaries.empty() && identity.hbt_terminal >= 0)
                identity.hbt_boundaries.push_back({identity.hbt_terminal,
                    identity.hbt_terminal_is_driver, identity.hbt_instance});
            for (const auto& boundary : identity.hbt_boundaries) {
                if (boundary.instance.empty()) { complete[net] = 0; continue; }
                boundary_nets[boundary.instance].push_back(net);
            }
        }
        for (const auto& [instance, ends] : boundary_nets) {
            if (ends.size() != 2 || ends[0] == ends[1]) {
                for (int net : ends) complete[net] = 0;
                continue;
            }
            adjacent[ends[0]].push_back(ends[1]);
            adjacent[ends[1]].push_back(ends[0]);
        }
        initial_logical_members_.assign(nets_.size(), {});
        initial_logical_complete_.assign(nets_.size(), 0);
        std::vector<unsigned char> visited(nets_.size(), 0);
        for (int seed = 0; seed < static_cast<int>(nets_.size()); ++seed) {
            if (visited[seed]) continue;
            std::vector<int> members{seed}; visited[seed] = 1;
            bool valid = true;
            for (std::size_t i = 0; i < members.size(); ++i) {
                const int net = members[i]; valid = valid && complete[net];
                for (int peer : adjacent[net]) if (!visited[peer]) {
                    visited[peer] = 1; members.push_back(peer);
                }
            }
            std::sort(members.begin(), members.end());
            for (int net : members) {
                initial_logical_members_[net] = members;
                initial_logical_complete_[net] = valid;
            }
        }
        configurePassiveComponents();
        // Driver resistance of each net (max load slope of the cell arcs
        // driving it, 1 ps/fF = 1 kohm), for loop breaking.
        driver_r_ohm_.assign(nets_.size(), 0.0);
        for (const TimingArc &arc : imported_.arcs)
            if (arc.kind == ArcKind::Cell && arc.net >= 0 &&
                arc.net < (int)driver_r_ohm_.size())
                driver_r_ohm_[arc.net] = std::max(
                    driver_r_ohm_[arc.net], 1000.0 * arc.load_slope_ps_per_ff);
        configured_ = imported_.valid && static_cast<bool>(callback_) &&
                      !imported_.layer_r_ohm_per_um.empty();
        dumpSlacks("imported", imported_);
        if (LOG) {
            printf("    [timing-owner] configure imported=%d pins=%zu arcs=%zu "
                   "nets=%zu merged_hbt_pairs=%d rc_layers=%zu callback=%d "
                   "active=%d\n",
                   imported_.valid ? 1 : 0, imported_.pins.size(),
                   imported_.arcs.size(), nets_.size(), merged_pairs_,
                   imported_.layer_r_ohm_per_um.size(),
                   callback_ ? 1 : 0, configured_ ? 1 : 0);
            fflush(stdout);
        }
    }

    // MYGR_CRIT_REFRESH is a comma list of stages ("grouped_p0", "la", "guide", "maze"); unset = no stage.
    static bool critRefreshWants(const char* stage) {
        const char* e=std::getenv("MYGR_CRIT_REFRESH");
        if(!e || !*e || !stage) return false;
        const std::string list=std::string(",")+e+",", key=std::string(",")+stage+",";
        return list.find(key)!=std::string::npos;
    }

    // Switch set but the hook point is never reached in this flow (e.g. physical Maze disabled under timing3d): one explicit line.
    static void critRefreshNotReached(const char* stage, const char* why) {
        if (!critRefreshWants(stage)) return;
        printf("    [crit-refresh] stage=%s status=not_reached reason=%s refreshes=0\n", stage, why);
        fflush(stdout);
    }

    // Exact optional consumers called at/after the post-LA checkpoint.
    // Input linearization and STA engine tuning flags are not consumers.
    static bool postRouteDiagnosticsRequested() {
        auto nonempty=[](const char* name) {
            const char* value=std::getenv(name);return value && *value;
        };
        auto positive=[](const char* name) {
            const char* value=std::getenv(name);return value && std::atoi(value)>0;
        };
        auto enabled=[](const char* name) {
            const char* value=std::getenv(name);return value && std::atoi(value)!=0;
        };
        const char* refresh=std::getenv("MYGR_CRIT_REFRESH");
        return nonempty("MYGR_RC_DUMP_NETS") || nonempty("MYGR_TD_DUMP_SLACK") ||
               nonempty("MYGR_TD_DUMP_LIN") || positive("MYGR_MODEL_I_REPORT") ||
               positive("MYGR_MODEL_I_TNS") || positive("MYGR_PROBE_CRIT") ||
               enabled("MYGR_PROBE_TRAJ") || enabled("MYGR_PROBE_PATH") ||
               critRefreshWants("la") || critRefreshWants("guide");
    }

    // Audit uses a local timer; it neither adopts the reference snapshot nor
    // refreshes routing weights. Reference parasitics use the current route.
    // Output prefix of MYGR_CALIBRATION_AUDIT / MYGR_DUMP_SINK_DELAY: the value is a FILE PREFIX (<prefix>.json, .pins.tsv, .sink.tsv,
    // .tns.tsv). If it names an existing directory the files go to <dir>/calib.* (what runs/mls/exp/q/calib_timing.sh reads).
    static std::string calibPrefix(const char* value) {
        std::error_code ec;const std::string v(value);
        return std::filesystem::is_directory(v,ec) ? (v.back()=='/' ? v : v+"/")+"calib" : v;
    }
    bool auditPhysicalCalibration(const char* prefix_in) {
        if(!configured_ || !prefix_in || !*prefix_in)return false;
        const std::string prefix=calibPrefix(prefix_in);
        const double start=elapsed_time();
        if(!buildTechnology())return false;
        buildAllTrees();const double trees_at=elapsed_time();
        const auto networks=exportNetworks();const double export_at=elapsed_time();
        TimingSnapshot reference;
        if(!injectReference(networks,reference) || !reference.valid)return false;
        const double reference_at=elapsed_time();
        FastTimer audit;audit.build(reference.pins,reference.arcs);keepTimerArcs(audit,reference);
        // Isolate net-delay error with current reference cell delays and
        // required-time anchors. This is not an old-model response prediction.
        audit.setFastDelays(reference.arc_reference_delay_ps);audit.calibrate();
        auto physical=reference.arc_reference_delay_ps;
        std::vector<double> delay_errors;int net_arcs=0,modelled=0,fallback=0;
        for(int a=0;a<audit.arcCount();++a) {
            const auto& arc=audit.arc(a);if(arc.kind!=ArcKind::Net)continue;
            ++net_arcs;
            if(arc.net>=0 && arc.net<int(tree_ok_.size()) && tree_ok_[arc.net] && arc.sink>=0 &&
               arc.sink<int(nets_[arc.net].problem_to_db.size()) && nets_[arc.net].problem_to_db[arc.sink]>=0) {
                const double value=elmorePs(arc.net,arc.sink);
                if(std::isfinite(value) && value>=0) {
                    physical[a]=value;++modelled;
                    delay_errors.push_back(std::fabs(value-reference.arc_reference_delay_ps[a]));continue;
                }
            }
            ++fallback;
        }
        // MYGR_DUMP_SINK_DELAY=<prefix> (default off): per-sink net delay (ours Elmore vs reference OpenSTA) and per-pin
        // worst-path TNS (MYGR_TC_RANK=wnstns key) in <prefix>.sink.tsv / <prefix>.tns.tsv; read by runs/mls/exp/q/calib_timing.sh.
        if(const char* dump=std::getenv("MYGR_DUMP_SINK_DELAY");dump && *dump) {
            std::ofstream sk(calibPrefix(dump)+".sink.tsv");sk<<std::setprecision(17);
            sk<<"net\tdriver_pin\tsink_pin\tours_ps\tref_ps\tmodelled\n";
            for(int a=0;a<audit.arcCount();++a) {
                const auto& arc=audit.arc(a);if(arc.kind!=ArcKind::Net)continue;
                const bool m=physical[a]!=reference.arc_reference_delay_ps[a] || (arc.net>=0 && arc.net<int(tree_ok_.size()) && tree_ok_[arc.net] && arc.sink>=0 &&
                    arc.sink<int(nets_[arc.net].problem_to_db.size()) && nets_[arc.net].problem_to_db[arc.sink]>=0 && std::isfinite(elmorePs(arc.net,arc.sink)));
                sk<<arc.net<<'\t'<<audit.pin(arc.from).name<<'\t'<<audit.pin(arc.to).name<<'\t'<<physical[a]<<'\t'
                  <<reference.arc_reference_delay_ps[a]<<'\t'<<(m?1:0)<<'\n';
            }
            const auto tns=worstPathNegativeSlackTotals(reference);
            std::ofstream tk(calibPrefix(dump)+".tns.tsv");tk<<std::setprecision(17);
            tk<<"pin\tours_tns_ps\tref_slack_ps\n";
            if(tns.size()==reference.pins.size())
                for(std::size_t v=0;v<tns.size();++v)if(tns[v]<0.0)tk<<reference.pins[v].name<<'\t'<<tns[v]<<'\t'<<reference.pins[v].ref_slack_ps<<'\n';
        }
        audit.setFastDelays(physical);audit.propagate();const auto before=audit.calibrationSlackAudit();
        std::vector<double> before_slacks(audit.pinCount());
        for(int v=0;v<audit.pinCount();++v)before_slacks[v]=audit.slack(v);
        audit.calibrate();const auto after=audit.calibrationSlackAudit();const double timer_at=elapsed_time();
        double net_mae=0,net_p95=0,net_max=0;
        for(double error:delay_errors) {net_mae+=error;net_max=std::max(net_max,error);}
        if(!delay_errors.empty()) {
            net_mae/=delay_errors.size();const auto k=std::size_t(std::ceil(.95*delay_errors.size()))-1;
            std::nth_element(delay_errors.begin(),delay_errors.begin()+k,delay_errors.end());net_p95=delay_errors[k];
        }
        // MYGR_CALIB_PIN_DUMP=<substr[,substr]> (audit only, default off): every arc touching a pin whose name contains a substring,
        // with reference/fast slack at both ends and fast vs calibrated delay -> <prefix>.pinpaths.tsv (why calibrate() cannot anchor a pin).
        if(const char* want=std::getenv("MYGR_CALIB_PIN_DUMP");want && *want) {
            std::vector<std::string> keys;{std::string k;for(const char* c=want;;++c){if(*c==','||!*c){if(!k.empty())keys.push_back(k);k.clear();if(!*c)break;}else k+=*c;}}
            auto hit=[&](int v){const std::string& n=audit.pin(v).name;for(const auto& k:keys)if(n.find(k)!=std::string::npos)return true;return false;};
            std::ofstream pp(prefix+".pinpaths.tsv");pp<<std::setprecision(10);
            pp<<"from\tto\tkind\tfast_delay_ps\tcalibrated_delay_ps\tref_slack_from\tfast_slack_from\tref_slack_to\tfast_slack_to\tendpoint_to\n";
            for(int a=0;a<audit.arcCount();++a) {
                const auto& arc=audit.arc(a);if(!hit(arc.from) && !hit(arc.to))continue;
                pp<<audit.pin(arc.from).name<<'\t'<<audit.pin(arc.to).name<<'\t'<<int(arc.kind)<<'\t'<<physical[a]<<'\t'<<audit.delay(a)<<'\t'
                  <<audit.pin(arc.from).ref_slack_ps<<'\t'<<audit.slack(arc.from)<<'\t'<<audit.pin(arc.to).ref_slack_ps<<'\t'<<audit.slack(arc.to)<<'\t'
                  <<audit.pin(arc.to).endpoint<<'\n';
            }
        }
        std::ofstream pins(prefix+".pins.tsv");pins<<std::setprecision(17);
        pins<<"pin\tendpoint\treference_ps\tphysical_before_ps\tcalibrated_ps\n";
        for(int v=0;v<audit.pinCount();++v)pins<<audit.pin(v).name<<'\t'<<audit.pin(v).endpoint<<'\t'
            <<audit.pin(v).ref_slack_ps<<'\t'<<before_slacks[v]<<'\t'<<audit.slack(v)<<'\n';
        pins.close();if(!pins)throw std::runtime_error("cannot write calibration pin audit");
        const bool anchor_ok=after.paired>0 && after.max_error_ps<1e-2; // 10 fs: measured residual 3.7e-3 ps at |wns|=2646 ps (1.4e-6 relative, text round-trip of reference values)
        std::ofstream out(prefix+".json");out<<std::setprecision(17)<<std::boolalpha;
        out<<"{\n\"schema_version\":1,\"anchor_ok\":"<<anchor_ok
           <<",\"route_changed\":false,\"model_adopted\":false,\"response_measured\":false,\n"
           <<"\"baseline\":\"current_reference_cell_delays_and_required_anchor_then_physical_net_substitution\",\n"
           <<"\"reference_revision\":"<<reference.revision<<",\"route_epoch\":"<<graph::canonical_route_graph_cpu.epoch
           <<",\"hbt_revision\":"<<f3dgr::hbt_site_topology_revision<<",\"reference_calls\":1,\n"
           <<"\"trees_ok\":"<<trees_ok_<<",\"trees_failed\":"<<trees_failed_<<",\"trees_loop_broken\":"<<trees_loop_broken_
           <<",\"net_arcs\":"<<net_arcs<<",\"modelled_net_arcs\":"<<modelled<<",\"fallback_net_arcs\":"<<fallback<<",\n"
           <<"\"net_delay_error_ps\":{\"mae\":"<<net_mae<<",\"p95\":"<<net_p95<<",\"max\":"<<net_max<<"},\n"
           <<"\"reference_networks_offered\":"<<last_offered_<<",\"reference_networks_sent\":"<<last_sent_
           <<",\"timer_dropped_cycle_arcs\":"<<audit.stats().dropped_cycle<<",\n";
        auto row=[&](const char* name,const CalibrationSlackAudit& x) {
            out<<'"'<<name<<"\":{\"finite_reference\":"<<x.finite_reference<<",\"paired\":"<<x.paired
               <<",\"missing_fast\":"<<x.missing_fast<<",\"unconstrained\":"<<x.unconstrained<<",\"endpoints\":"<<x.endpoints
               <<",\"mae_ps\":"<<x.mae_ps<<",\"p95_ps\":"<<x.p95_ps<<",\"max_error_ps\":"<<x.max_error_ps
               <<",\"paired_ref_tns_ps\":"<<x.paired_ref_tns_ps<<",\"paired_fast_tns_ps\":"<<x.paired_fast_tns_ps
               <<",\"paired_ref_wns_ps\":"<<x.paired_ref_wns_ps<<",\"paired_fast_wns_ps\":"<<x.paired_fast_wns_ps<<"},\n";
        };
        row("before",before);row("after",after);
        out<<"\"seconds\":{\"technology_and_trees\":"<<trees_at-start<<",\"export\":"<<export_at-trees_at
           <<",\"reference\":"<<reference_at-export_at<<",\"local_timer\":"<<timer_at-reference_at
           <<",\"report\":"<<elapsed_time()-timer_at<<",\"total\":"<<elapsed_time()-start<<"}\n}\n";
        out.close();if(!out)throw std::runtime_error("cannot write calibration JSON audit");
        printf("    [calibration-audit] anchor_ok=%d pins=%d missing_fast=%d modelled_net_arcs=%d fallback_net_arcs=%d before_mae_ps=%.6g before_p95_ps=%.6g after_max_ps=%.6g reference_sec=%.6f total_sec=%.6f route_changed=0 model_adopted=0 response_measured=0\n",
            anchor_ok,after.paired,after.missing_fast,modelled,fallback,before.mae_ps,before.p95_ps,after.max_error_ps,reference_at-export_at,elapsed_time()-start);
        if(!anchor_ok) {
            // Fail closed: a failed anchor must leave no trace in later routing. The audit's reference run primed injected_ (incremental
            // STA send cache); invalidate it so the next bind re-sends every net exactly as an un-audited run would.
            std::fill(injected_valid_.begin(),injected_valid_.end(),(char)0);
            printf("    [calibration-audit] fail_closed=1 reason=anchor_mismatch injected_cache_invalidated=1\n");
        }
        return true; // A measured anchor mismatch is reported, not hidden by aborting routing.
    }

    // Route-bound phase: build RC trees from the current route, run the
    // reference STA on them and calibrate the fast timer.
    bool bindPin3dFinal() {
        // Early callbacks may be incremental. Force a full final injection.
        std::fill(injected_valid_.begin(), injected_valid_.end(), 0);
        if (!bind("pin3d_final") || trees_failed_ || last_offered_ != last_sent_ ||
            last_bound_label_ != "bind:pin3d_final")
            return false;
        std::printf("    [pin3d-final-rc] physical=1 trees=%d failed=%d parents=%zu\n",
                    trees_ok_, trees_failed_, last_sent_);
        return true;
    }

    bool bind(const char *label) {
        grouped_calibration_ready_ = false;
        if (!configured_) return false;
        const double t0 = elapsed_time();
        double bs_t = elapsed_time();
        auto bs_lap = [&](const char *name) {  // [bind-split] logging only
            const double t = elapsed_time();
            if (LOG) { printf("    [bind-split] %s=%.3f\n", name, t - bs_t); fflush(stdout); }
            bs_t = t;
        };
        if (!buildTechnology()) return false;
        bs_lap("buildTechnology");
        buildAllTrees();
        bs_lap("buildAllTrees");
        dumpTrees(label);
        bs_lap("dumpTrees");
        TimingSnapshot snapshot;
        const double ref_t0 = elapsed_time();
        const std::vector<RcNetwork> bs_networks = exportNetworks();
        bs_lap("exportNetworks");
        if (!injectReference(bs_networks, snapshot) || !snapshot.valid) {
            if (LOG) printf("    [timing-owner] bind=%s reference=unavailable\n", label);
            configured_ = false;
            return false;
        }
        reference_calls_++;
        reference_seconds_ += elapsed_time() - ref_t0;
        if (LOG) printf("    [sta-incr] bind=%s sent=%zu offered=%zu sec=%.3f\n", label, last_sent_, last_offered_,
                        elapsed_time() - ref_t0);
        bs_lap("injectReference_sta");
        dumpSlacks("bind", snapshot);
        adoptSnapshot(snapshot);
        bs_lap("dumpSlacks_adoptSnapshot");
        dumpLinearization(snapshot_);
        bound_ = true;
        last_bound_label_ = std::string("bind:") + label;
        probeCrit(std::string("bind:") + label);
        bs_lap("dumpLinearization_probeCrit");
        reference_epoch_ = graph::canonical_route_graph_cpu.epoch;
        if (LOG) {
            printf("    [timing-owner] rc_layers");
            for (int l = 0; l < (int)tech_.layers.size(); ++l)
                printf(" %s=(r=%.4g,c=%.4g,die=%d,via_r=%.3g,via_c=%.3g)",
                       db::layers[l].name.c_str(), tech_.layers[l].r_ohm_per_um,
                       tech_.layers[l].c_ff_per_um, tech_.layers[l].die,
                       tech_.via_r_ohm[l], tech_.via_c_ff[l]);
            printf("\n");
            std::vector<std::pair<double, int>> loads;
            for (int net = 0; net < (int)nets_.size(); ++net)
                if (tree_ok_[net]) loads.push_back({loadFf(net), net});
            std::sort(loads.rbegin(), loads.rend());
            for (int i = 0; i < 5 && i < (int)loads.size(); ++i) {
                const int net = loads[i].second;
                double wire_um = 0.0, worst = 0.0;
                for (const RcNode &node : trees_[net].nodes) {
                    if (node.kind == SegmentKind::Wire &&
                        tech_.layers[node.at.layer].r_ohm_per_um > 0.0)
                        wire_um += node.r_ohm / tech_.layers[node.at.layer].r_ohm_per_um;
                    worst = std::max(worst, node.elmore_ps);
                }
                printf("    [timing-owner] heavy_net name=%s load_ff=%.1f pins=%zu nodes=%zu wire_um=%.0f max_elmore_ps=%.1f extra_ff=%.1f\n",
                       db::nets[net].name.c_str(), loads[i].first,
                       trees_[net].pin_node.size(), trees_[net].nodes.size(),
                       wire_um, worst, extra_cap_ff_[net]);
            }
            fflush(stdout);
        }
        if (LOG) {
            printf("    [timing-owner] bind=%s source=%s ref=(wns_ps=%.1f,tns_ps=%.1f,viol=%d,hold_wns_ps=%.1f,hold_viol=%d) "
                   "fast_after_calibration=(wns_ps=%.1f,tns_ps=%.1f,viol=%d) "
                   "trees=(ok=%d,failed=%d,loop_broken=%d,merged_lower=%d,merged_upper=%d) "
                   "graph=(pins=%d,arcs=%d,dropped_cycle=%d,endpoints=%d,constrained=%d) "
                   "period_ps=%.1f reference_sec=%.2f total_sec=%.2f\n",
                   label, snapshot.source.c_str(), snapshot.wns_ps,
                   snapshot.tns_ps, snapshot.setup_violations,
                   snapshot.hold_wns_ps, snapshot.hold_violations,
                   timer_.wns(), timer_.tns(), timer_.violations(),
                   trees_ok_, trees_failed_, trees_loop_broken_, merged_lower_built_,
                   merged_upper_built_, timer_.stats().pins,
                   timer_.stats().arcs, timer_.stats().dropped_cycle,
                   timer_.stats().endpoints,
                   timer_.stats().constrained_endpoints, snapshot.period_ps,
                   elapsed_time() - ref_t0, elapsed_time() - t0);
            fflush(stdout);
        }
        return true;
    }

    // Prediction check: fast timer on the current route (calibration of the
    // last bind), then the reference STA on the same route; report the
    // error and recalibrate.
    // Reject a damaged journal instead of treating a truncated RC tree
    // as a route. All timing readers must obey the same per-subnet bound.
    static const int* checkedRouteSlots(int sub) {
        const int first = pin_cnt_sum_cpu.at(sub);
        const int end = pin_cnt_sum_cpu.at(sub+1);
        if (first < 0 || end <= first || !routes || ROUTE_PER_PIN <= 0)
            throw std::logic_error("Missing timing route slots");
        const int* head = routes + std::size_t(first)*ROUTE_PER_PIN;
        if (head[0] < 1 || !(head[0]&1) || std::size_t(head[0]) > std::size_t(end-first)*ROUTE_PER_PIN)
            throw std::logic_error("Invalid timing route slot count");
        return head;
    }

    // Route-slot pairs of db net `net` (all subnets).
    std::vector<std::pair<int, int>> routePairs(int net) const {
        std::vector<std::pair<int, int>> pairs;
        for (int sub : db::nets[net].subnets) {
            const int *net_routes = checkedRouteSlots(sub);
            for (int j = 1; j + 1 < net_routes[0]; j += 2)
                pairs.push_back({net_routes[j], net_routes[j + 1]});
        }
        return pairs;
    }

    // Model I RC table by DRT layer L = 2 * metal = 2 * (tech layer + 1).
    DrtGuideRc modelIRc() const {
        DrtGuideRc rc;
        const int tl = (int)tech_.layers.size();
        rc.r_ohm_per_um.assign(2 * tl + 4, 0.0);
        rc.c_ff_per_um.assign(2 * tl + 4, 0.0);
        for (int t = 0; t < tl; ++t) {
            rc.r_ohm_per_um[2 * (t + 1)] = tech_.layers[t].r_ohm_per_um;
            rc.c_ff_per_um[2 * (t + 1)] = tech_.layers[t].c_ff_per_um;
        }
        double vr = 0.0, vc = 0.0; int nv = 0, nc = 0;
        for (double r : tech_.via_r_ohm) if (r > 0.0) { vr += r; ++nv; }
        for (double c : tech_.via_c_ff) if (c > 0.0) { vc += c; ++nc; }
        if (nv > 0) rc.via_r_ohm = vr / nv;
        if (nc > 0) rc.via_c_ff = vc / nc;
        // Median center spacing: the first / last GCell may be partial.
        if (tech_.x_center_um.size() > 1) {
            std::vector<double> step;
            for (std::size_t i = 1; i < tech_.x_center_um.size(); ++i)
                step.push_back(tech_.x_center_um[i] - tech_.x_center_um[i - 1]);
            std::nth_element(step.begin(), step.begin() + step.size() / 2, step.end());
            rc.gcell_um = step[step.size() / 2];
        }
        return rc;
    }

    // Model I gap of db net `net` for a route-pair image: the largest sink
    // Elmore increase of the tree DRT keeps over our RC tree of the same
    // pairs.  Guide boxes: unit GCells of the pairs and pin stubs on
    // L = 2 * metal, metal1 at every pin; both dies in one guide.
    bool modelIGap(int net, const std::vector<std::pair<int, int>> &pairs,
                   const DrtGuideRc &rc, double &gap, int &worst_pin, int &rank2,
                   int &unreached, double *phi_sum = nullptr,
                   std::vector<double> *sink_elmore = nullptr,
                   DrtKeptGuide *kept_out = nullptr) const {
        gap = 0.0; worst_pin = -1; rank2 = 0;
        if (phi_sum != nullptr) *phi_sum = 0.0;
        const auto &dbnet = db::nets[net];
        RouteRcTree tree;
        if (buildTreeFromPairs(net, pairs, tree) != RcTreeStatus::Ok) return false;
        std::vector<DrtGuideBox> boxes;
        auto add_stack = [&](int x, int y, int la, int lb) {
            for (int t = std::min(la, lb); t <= std::max(la, lb); ++t)
                boxes.push_back({2 * (t + 1), x, y, x, y});
        };
        for (int i = 0; i + 1 < (int)dbnet.extra_routes.size(); i += 2) {
            const GridNode a = dbNode(dbnet.extra_routes[i]);
            const GridNode b = dbNode(dbnet.extra_routes[i + 1]);
            if (a.x == b.x && a.y == b.y) add_stack(a.x, a.y, a.layer, b.layer);
            else boxes.push_back({2 * (a.layer + 1), std::min(a.x, b.x), std::min(a.y, b.y),
                                  std::max(a.x, b.x), std::max(a.y, b.y)});
        }
        for (const auto &[p0, p1] : pairs) {
            if (p0 == p1 || p0 < 0 || p1 < 0) continue;
            const GridCoord g0 = IDX_decode(p0), g1 = IDX_decode(p1);
            if (g0.l == g1.l)
                boxes.push_back({2 * (g0.l + 2), std::min(g0.x, g1.x), std::min(g0.y, g1.y),
                                 std::max(g0.x, g1.x), std::max(g0.y, g1.y)});
            else add_stack(g0.x, g0.y, g0.l + 1, g1.l + 1);
        }
        std::vector<DrtGuidePin> pins;
        std::set<int> capped;  // node.pin_c_ff sums its pins: count it once
        for (int k = 0; k < (int)dbnet.pin_access_groups.size() &&
                        k < (int)tree.pin_node.size(); ++k) {
            const auto g = pinGcell(net, k);
            if (g[1] < 0) return false;
            const int v = tree.pin_node[k];
            const double cap = capped.insert(v).second ? tree.nodes.at(v).pin_c_ff : 0.0;
            pins.push_back({g[1], g[2], cap});
            boxes.push_back({2, g[1], g[2], g[1], g[2]});
        }
        if (pins.size() < 2 || pins.size() != tree.pin_node.size()) return false;
        const DrtKeptGuide kept = drtKeptGuide(boxes, pins, rc);
        if (!kept.ok) return false;
        rank2 = kept.rank2;
        if (sink_elmore != nullptr) *sink_elmore = kept.sink_elmore_ps;
        if (kept_out != nullptr) *kept_out = kept;
        for (int k = 1; k < (int)pins.size(); ++k) {
            const double phi = kept.sink_elmore_ps[k];
            if (!std::isfinite(phi)) { ++unreached; continue; }
            if (phi_sum != nullptr) *phi_sum += phi;
            const double d = phi - pinElmorePs(tree, k);
            if (d > gap) { gap = d; worst_pin = k; }
        }
        return true;
    }

    // U5 diagnostic (V2_MATH_MODELS U.13): MYGR_MODEL_I_REPORT=K takes the K
    // nets with the most negative reference driver slack and compares the
    // tree DRT keeps (model I, drtKeptGuide on the guide boxes of the route)
    // with our RC tree: per net the largest sink Elmore increase.  Guide boxes
    // are the unit GCells of the route pairs and pin stubs on L = 2 * metal,
    // plus metal1 at every pin; both dies go into one guide (the HBT acts as
    // the L / L + 2 adjacency), an approximation of the per-die DRT runs.
    void reportModelIGap(const char *label) const {
        const char *env = std::getenv("MYGR_MODEL_I_REPORT");
        const int top_k = env != nullptr ? std::atoi(env) : 0;
        if (top_k <= 0 || !LOG) return;
        std::vector<std::pair<double, int>> order;
        for (int net = 0; net < (int)nets_.size() && net < (int)db::nets.size() &&
                          net < (int)tree_ok_.size(); ++net) {
            if (!tree_ok_[net]) continue;
            const double slack = driverSlackPs(net);
            if (std::isfinite(slack) && slack < 0.0) order.push_back({slack, net});
        }
        std::sort(order.begin(), order.end());
        if ((int)order.size() > top_k) order.resize(top_k);
        const DrtGuideRc rc = modelIRc();
        int changed = 0, unreached = 0;
        double gap_sum = 0.0;
        std::vector<std::tuple<double, int, int, int>> worst;
        for (const auto &[slack, net] : order) {
            double gap = 0.0; int worst_pin = -1, rank2 = 0;
            if (!modelIGap(net, routePairs(net), rc, gap, worst_pin, rank2, unreached)) continue;
            if (gap > 1.0) ++changed;
            gap_sum += gap;
            worst.push_back({gap, net, worst_pin, rank2});
        }
        std::sort(worst.rbegin(), worst.rend());
        printf("    [model-i] checkpoint=%s nets=%zu changed_gt_1ps=%d unreached_sinks=%d "
               "worst_sink_gap_sum_ps=%.1f\n",
               label, order.size(), changed, unreached, gap_sum);
        for (std::size_t i = 0; i < worst.size() && i < 10; ++i)
            printf("    [model-i] net=%s gap_ps=%.2f pin=%d rank2=%d\n",
                   db::nets[std::get<1>(worst[i])].name.c_str(), std::get<0>(worst[i]),
                   std::get<2>(worst[i]), std::get<3>(worst[i]));
        fflush(stdout);
    }

    // T1 (todo section 10, "GRT guides DRT"): the setup timing of the current
    // route when DRT rebuilds each net as model I predicts.  MYGR_MODEL_I_TNS=K
    // takes the K nets with the most negative driver slack; their net arcs
    // (and, through the slew term, the next cell arcs) get the model I sink
    // Elmore, the incremental timer gives TNS / WNS, and the trial is rolled
    // back.  Report only: routing and the timer state are unchanged.
    void recordSplitModelI(int net, const std::vector<double> &sink_elmore) {
        split_model_i_elmore_[net] = sink_elmore;
    }
    // T1: the next validatePublishedTiming times `net` on these model I
    // images (sink Elmore per pin) instead of our RC trees.
    void setGateModelI(int net, std::vector<double> before, std::vector<double> after) {
        gate_mi_net_ = net; gate_mi_before_ = std::move(before); gate_mi_after_ = std::move(after);
    }
    // Net arcs of `net` plus the cell arcs they drive (slew term).
    void modelIArcs(int net, std::set<int> &arcs) const {
        if (net >= (int)arcs_by_net_.size()) return;
        for (int a : arcs_by_net_[net]) {
            arcs.insert(a);
            const auto &arc = snapshot_.arcs[a];
            if (arc.kind == ArcKind::Net && arc.to >= 0)
                for (int c : cell_arcs_from_[arc.to]) arcs.insert(c);
        }
    }

    // Probe A2: MYGR_PROBE_SINKS=<file> appends, for the MYGR_PROBE_SINK_NETS
    // (default 5) nets with the largest summed sink increase, the model I
    // geometry: route pairs (our tree), the split guide rects DRT sees with
    // their kept flag, the xy cycle rank, and per pin its GCell and Elmore on
    // our tree and on model I.  Input for the offline divergence analysis.
    template <class NetAt>
    void probeSinkDump(const char *label, std::size_t n, NetAt net_at, int cf_k) const {
        const char *path = std::getenv("MYGR_PROBE_SINKS");
        if (path == nullptr || *path == '\0') return;
        const char *env = std::getenv("MYGR_PROBE_SINK_NETS");
        const int top = std::min<int>(env != nullptr ? std::atoi(env) : 5, std::min<int>(n, cf_k > 0 ? cf_k : n));
        FILE *f = std::fopen(path, "a");
        if (f == nullptr) return;
        const DrtGuideRc rc = modelIRc();
        for (int j = 0; j < top; ++j) {
            const int net = net_at(j);
            double gap = 0.0; int worst_pin = -1, rank2 = 0, unreached = 0;
            DrtKeptGuide kept;
            const auto pairs = routePairs(net);
            if (!modelIGap(net, pairs, rc, gap, worst_pin, rank2, unreached, nullptr, nullptr, &kept)) continue;
            const char *name = db::nets[net].name.c_str();
            std::fprintf(f, "N\t%s\t%s\trank2=%d\tpins=%zu\n", label, name, kept.rank2, kept.sink_elmore_ps.size());
            for (const auto &[p0, p1] : pairs) {
                if (p0 < 0 || p1 < 0) continue;
                const GridCoord a = IDX_decode(p0), b = IDX_decode(p1);
                std::fprintf(f, "R\t%d\t%d\t%d\t%d\t%d\t%d\n", a.l, a.x, a.y, b.l, b.x, b.y);
            }
            for (std::size_t r = 0; r < kept.rects.size(); ++r) {
                const auto &b = kept.rects[r];
                std::fprintf(f, "G\t%d\t%d\t%d\t%d\t%d\t%d\n", b.L, b.x1, b.y1, b.x2, b.y2,
                             r < kept.kept.size() ? (int)kept.kept[r] : -1);
            }
            for (int k = 0; k < (int)kept.sink_elmore_ps.size() && k < (int)trees_[net].pin_node.size(); ++k) {
                const auto g = pinGcell(net, k);
                std::fprintf(f, "P\t%d\t%d\t%d\t%d\t%.2f\t%.2f\n", k, g[0], g[1], g[2],
                             pinElmorePs(trees_[net], k), kept.sink_elmore_ps[k]);
            }
        }
        std::fclose(f);
    }

    // Probe A (todo section 11, problem 2): per-net ledger of the model I
    // TNS checkpoints.  MYGR_PROBE_TSV=<file> appends one row per reported
    // net: sinks, driver slack, max sink Elmore on our tree and on model I,
    // the summed sink increase, route length (GCell pitches) and vias.  For
    // the MYGR_PROBE_NETS nets with the largest summed increase it also
    // gives cf_tns_ps = TNS(only this net on model I) - GRT TNS, the net's
    // own share of the model I loss.  Report only; the timer is rolled back.
    void probeNetLedger(const char *label, const std::vector<std::pair<double, int>> &order,
                        const std::vector<std::vector<double>> &phi) {
        const char *path = std::getenv("MYGR_PROBE_TSV");
        if (path == nullptr || *path == '\0') return;
        const char *env = std::getenv("MYGR_PROBE_NETS");
        const int cf_k = env != nullptr ? std::atoi(env) : 0;
        struct Row { int net, sinks, wl, vias; double slack, own_max, mi_max, gap_sum, cf; };
        std::vector<Row> rows;
        for (int i = 0; i < (int)order.size(); ++i) {
            const int net = order[i].second;
            if (phi[i].empty()) continue;
            Row r{net, 0, 0, 0, order[i].first, 0.0, 0.0, 0.0, std::nan("")};
            for (int k = 1; k < (int)phi[i].size() && k < (int)trees_[net].pin_node.size(); ++k) {
                if (!std::isfinite(phi[i][k])) continue;
                const double own = pinElmorePs(trees_[net], k);
                ++r.sinks;
                r.own_max = std::max(r.own_max, own);
                r.mi_max = std::max(r.mi_max, phi[i][k]);
                r.gap_sum += std::max(0.0, phi[i][k] - own);
            }
            for (const auto &[p0, p1] : routePairs(net)) {
                if (p0 < 0 || p1 < 0) continue;
                const GridCoord g0 = IDX_decode(p0), g1 = IDX_decode(p1);
                r.wl += std::abs(g0.x - g1.x) + std::abs(g0.y - g1.y);
                r.vias += std::abs(g0.l - g1.l);
            }
            rows.push_back(r);
        }
        std::vector<int> by_gap(rows.size());
        std::iota(by_gap.begin(), by_gap.end(), 0);
        std::sort(by_gap.begin(), by_gap.end(),
                  [&](int a, int b) { return rows[a].gap_sum > rows[b].gap_sum; });
        const double grt_tns = timer_.tns();
        std::map<int, int> row_of;
        for (int i = 0; i < (int)order.size(); ++i) row_of[order[i].second] = i;
        elmore_override_.assign(nets_.size(), {});
        for (int j = 0; j < (int)by_gap.size() && j < cf_k; ++j) {
            Row &r = rows[by_gap[j]];
            elmore_override_[r.net] = phi[row_of[r.net]];
            std::set<int> arcs;
            modelIArcs(r.net, arcs);
            std::vector<std::pair<int, double>> changes;
            for (int a : arcs) changes.push_back({a, arcDelayNow(a)});
            timer_.beginTrial();
            timer_.updateArcDelays(changes);
            r.cf = timer_.tns() - grt_tns;
            timer_.rollbackTrial();
            elmore_override_[r.net].clear();
        }
        elmore_override_.clear();
        probeSinkDump(label, rows.size(), [&](int j) { return rows[by_gap[j]].net; }, cf_k);
        FILE *f = std::fopen(path, "a");
        if (f == nullptr) return;
        std::fseek(f, 0, SEEK_END);
        if (std::ftell(f) == 0)
            std::fprintf(f, "checkpoint\tnet\tsinks\tslack_ps\town_max_ps\tmi_max_ps\tgap_sum_ps\t"
                            "wl_gcell\tvias\tsplit\tcf_tns_ps\n");
        for (const Row &r : rows)
            std::fprintf(f, "%s\t%s\t%d\t%.1f\t%.1f\t%.1f\t%.1f\t%d\t%d\t%d\t%.1f\n", label,
                         db::nets[r.net].name.c_str(), r.sinks, r.slack, r.own_max, r.mi_max,
                         r.gap_sum, r.wl, r.vias, (int)split_model_i_elmore_.count(r.net), r.cf);
        std::fclose(f);
    }

    // ---- report-only probes (patch_t3_probes); never read by routing ----
    // PC: MYGR_PROBE_CRIT=K.  Two top-K net lists (ids = db net ids):
    // w = by sum of sink weights of cfg.nets (any `active` state), s = by
    // driver slack ascending (current snapshot when bound, else imported).
    static int probeCritK() {
        static const int k = [] { const char *e = std::getenv("MYGR_PROBE_CRIT"); return e ? std::atoi(e) : 0; }();
        return k;
    }
    static void probePrintIds(const char *stage, const char *by, const std::vector<std::pair<double, int>> &v) {
        printf("    [probe-crit] stage=%s by=%s k=%d n=%zu ids=", stage, by, probeCritK(), v.size());
        for (std::size_t i = 0; i < v.size(); ++i) printf(i ? ",%d" : "%d", v[i].second);
        printf(" slk=");  // sort key per id (slack ps, or -weight for by=w): V7 tie-aware overlap
        for (std::size_t i = 0; i < v.size(); ++i) printf(i ? ",%.6g" : "%.6g", v[i].first);
        printf("\n");
    }
    // Same two lists, from an external ordered set (M2 todo: slack ascending).
    void probeCritIds(const char *stage, const std::vector<std::pair<double, int>> &by_slack) const {
        const int K = probeCritK();
        if (K <= 0) return;
        std::vector<std::pair<double, int>> v(by_slack.begin(), by_slack.begin() + std::min<std::size_t>(K, by_slack.size()));
        probePrintIds(stage, "todo_slack", v);
        fflush(stdout);
    }
    void probeCrit(const std::string &stage) const {
        const int K = probeCritK();
        if (K <= 0 || !configured_) return;
        const auto &cfg = td::palaTiming();
        const TimingSnapshot &sn = bound_ && snapshot_.valid ? snapshot_ : imported_;
        std::vector<std::pair<double, int>> byw, bys;
        for (int net = 0; net < (int)cfg.nets.size() && net < (int)db::nets.size(); ++net) {
            double w = 0.0;
            for (double x : cfg.nets[net].sink_weight) w += x;
            if (w > 0.0) byw.push_back({-w, net});  // negated: ascending sort = heaviest first
            if (net < (int)sn.nets.size()) {
                const NetTimingMap &m = sn.nets[net];
                if (!m.clock && m.driver_terminal >= 0 && m.driver_terminal < (int)m.terminal_pin.size()) {
                    const int pin = m.terminal_pin[m.driver_terminal];
                    if (pin >= 0 && pin < (int)sn.pins.size() && std::isfinite(sn.pins[pin].ref_slack_ps))
                        bys.push_back({sn.pins[pin].ref_slack_ps, net});
                }
            }
        }
        auto top = [&](std::vector<std::pair<double, int>> &v) {
            const std::size_t k = std::min<std::size_t>(K, v.size());
            std::partial_sort(v.begin(), v.begin() + k, v.end());
            v.resize(k);
        };
        top(byw); top(bys);
        for (auto &x : byw) x.first = -x.first;
        probePrintIds(stage.c_str(), "w", byw);
        probePrintIds(stage.c_str(), "slack", bys);
        fflush(stdout);
    }
    // PT: MYGR_PROBE_TRAJ=1.  tns/wns = FastTimer state, i.e. the reference
    // value of the LAST bind/checkpoint (src= names it); no recompute, no
    // STA.  model_i_tns_ps is the value stored by the most recent
    // reportModelITns(mi_label) (NA when that probe did not run for it).
    // layer_of / group_of / hbt: caller-supplied (NaN -> NA).
    static bool probeTrajOn() {
        static const bool on = [] { const char *e = std::getenv("MYGR_PROBE_TRAJ"); return e && std::atoi(e) != 0; }();
        return on;
    }
    void probeTraj(const char *stage, const char *mi_label, double layer_of, double group_of, double hbt) const {
        if (!probeTrajOn()) return;
        auto f = [](double v, const char *fmt, char *buf, std::size_t n) {
            if (std::isfinite(v)) snprintf(buf, n, fmt, v); else snprintf(buf, n, "NA");
            return buf;
        };
        char a[48], b[48], c[48], d[48], e[48], g[48], h[48];
        const bool have = bound_ && configured_;
        const bool mi = mi_label != nullptr && mi_label_ == mi_label;
        printf("    [probe-traj] stage=%s tns_ps=%s wns_ps=%s src=%s model_i_tns_ps=%s model_i_wns_ps=%s layer_of=%s group_of=%s hbt=%s\n",
               stage,
               f(have ? timer_.tns() : NAN, "%.1f", a, sizeof a), f(have ? timer_.wns() : NAN, "%.1f", b, sizeof b),
               have ? last_bound_label_.c_str() : "NA",
               f(mi ? mi_tns_ : NAN, "%.1f", c, sizeof c), f(mi ? mi_wns_ : NAN, "%.1f", d, sizeof d),
               f(layer_of, "%.6g", e, sizeof e), f(group_of, "%.6g", g, sizeof g),
               f(hbt, "%.0f", h, sizeof h));
        fflush(stdout);
    }
    // L2d (todolist part 1): MYGR_TREE_DEF=<path> writes the model I tree (the kept
    // guide tree of modelIGap, i.e. what DRT rebuilds inside our guide region and what
    // model I timing uses) of every net on the final routes as a DEF NETS section:
    // `+ ROUTED metalK ( x y ) ( x y )` for each kept rect, `metalK ( x y ) viaName` for
    // each stack step (K -> K+1; K = 10 is hb_layer_0, the HBT).  Coordinates are GCell
    // centres in DBU (not track centres: RC depends on length and layer, and the GCell
    // centre is the node position of model I); the file is separate from the guide / ODB
    // outputs and only runs/td/l2p_tree.tcl reads it.  Split nets (M2 chain split) are
    // written as the unsplit model I tree.  Default off: nothing is called.
    void writeModelITreeDef(const char *path) const {
        if (path == nullptr || *path == 0) return;
        if (!bound_ || tech_.x_center_um.empty() || tech_.y_center_um.empty() || db::def_unit <= 0) {
            printf("    [tree-def] WARNING MYGR_TREE_DEF skipped: timing owner not bound / no tech (nothing written)\n");
            return;
        }
        const DrtGuideRc rc = modelIRc();
        const int n_nets = std::min<int>(db::nets.size(), (int)tree_ok_.size());
        std::vector<DrtKeptGuide> kept(n_nets);
        std::vector<char> good(n_nets, 0);
        #pragma omp parallel for schedule(dynamic, 16)
        for (int net = 0; net < n_nets; ++net) {
            if (!tree_ok_[net]) continue;
            double gap = 0.0; int worst_pin = -1, rank2 = 0, unreached = 0;
            good[net] = modelIGap(net, routePairs(net), rc, gap, worst_pin, rank2, unreached,
                                  nullptr, nullptr, &kept[net]) ? 1 : 0;
        }
        FILE *fp = std::fopen(path, "w");
        if (fp == nullptr) { printf("    [tree-def] WARNING cannot open %s\n", path); return; }
        const double dbu = (double)db::def_unit;
        auto X = [&](int x) { return (long long)std::llround(tech_.x_center_um[x] * dbu); };
        auto Y = [&](int y) { return (long long)std::llround(tech_.y_center_um[y] * dbu); };
        auto in_range = [&](int x, int y) {
            return x >= 0 && y >= 0 && x < (int)tech_.x_center_um.size() && y < (int)tech_.y_center_um.size();
        };
        std::fprintf(fp, "VERSION 5.8 ;\nDIVIDERCHAR \"/\" ;\nBUSBITCHARS \"[]\" ;\nDESIGN model_i_tree ;\n"
                         "UNITS DISTANCE MICRONS %d ;\nNETS %d ;\n", (int)db::def_unit, 0);
        long long nets_out = 0, segs = 0, vias = 0, hbt = 0, skipped = 0;
        for (int net = 0; net < n_nets; ++net) {
            if (!good[net]) { ++skipped; continue; }
            const DrtKeptGuide &kg = kept[net];
            std::set<long long> nodes;
            auto key = [](int x, int y, int L) { return ((long long)x << 40) | ((long long)y << 16) | (long long)L; };
            std::vector<std::string> items;
            for (std::size_t i = 0; i < kg.rects.size(); ++i) {
                if (!kg.kept[i]) continue;
                const auto &r = kg.rects[i];
                if (r.L < 2 || (r.L & 1) || !in_range(r.x1, r.y1) || !in_range(r.x2, r.y2)) continue;
                for (int x = r.x1; x <= r.x2; ++x)
                    for (int y = r.y1; y <= r.y2; ++y) nodes.insert(key(x, y, r.L));
                if (r.x1 == r.x2 && r.y1 == r.y2) continue;  // a point: only its vias
                char buf[160];
                std::snprintf(buf, sizeof buf, "metal%d ( %lld %lld ) ( %lld %lld )", r.L / 2,
                              X(r.x1), Y(r.y1), X(r.x2), Y(r.y2));
                items.push_back(buf);
                ++segs;
            }
            for (long long k : nodes) {
                const int L = (int)(k & 0xffff), y = (int)((k >> 16) & 0xffffff), x = (int)(k >> 40);
                if (!nodes.count(key(x, y, L + 2))) continue;
                const int m = L / 2;
                char buf[160];
                if (m == 10) std::snprintf(buf, sizeof buf, "metal%d ( %lld %lld ) hb_layer_0", m, X(x), Y(y)), ++hbt;
                else std::snprintf(buf, sizeof buf, "metal%d ( %lld %lld ) via%d_0", m, X(x), Y(y), m);
                items.push_back(buf);
                ++vias;
            }
            if (items.empty()) { ++skipped; continue; }
            std::fprintf(fp, "- %s\n", db::nets[net].name.c_str());
            for (std::size_t i = 0; i < items.size(); ++i)
                std::fprintf(fp, "  %s %s\n", i == 0 ? "+ ROUTED" : "NEW", items[i].c_str());
            std::fprintf(fp, " ;\n");
            ++nets_out;
        }
        std::fprintf(fp, "END NETS\nEND DESIGN\n");
        std::fclose(fp);
        printf("    [tree-def] nets=%lld skipped=%lld segments=%lld vias=%lld hbt_vias=%lld file=%s\n",
               nets_out, skipped, segs, vias, hbt, path);
        fflush(stdout);
    }

    void reportModelITns(const char *label) {
        const char *env = std::getenv("MYGR_MODEL_I_TNS");
        const int top_k = env != nullptr ? std::atoi(env) : 0;
        if (top_k <= 0 || !bound_ || !LOG) return;
        const double t0 = elapsed_time();
        std::vector<std::pair<double, int>> order;
        for (int net = 0; net < (int)nets_.size() && net < (int)db::nets.size() &&
                          net < (int)tree_ok_.size(); ++net) {
            if (!tree_ok_[net]) continue;
            const double slack = driverSlackPs(net);
            if (std::isfinite(slack) && slack < 0.0) order.push_back({slack, net});
        }
        std::sort(order.begin(), order.end());
        if ((int)order.size() > top_k) order.resize(top_k);
        // MYGR_MODEL_I_SPLIT=1 (report only): the nets the MLS split plans to cut (split_model_i_elmore_) are always tracked; the
        // slack<0 top-K above drops them (mi701: split_nets 1/313), their phi is the recorded split Elmore.
        const char *spl = std::getenv("MYGR_MODEL_I_SPLIT");
        const bool force_split = spl != nullptr && std::atoi(spl) != 0;
        if (force_split) {
            std::set<int> have; for (const auto &o : order) have.insert(o.second);
            for (const auto &kv : split_model_i_elmore_)
                if (!have.count(kv.first) && kv.first >= 0 && kv.first < (int)nets_.size()) order.push_back({0.0, kv.first});
        }
        const DrtGuideRc rc = modelIRc();
        std::vector<std::vector<double>> phi(order.size());
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < (int)order.size(); ++i) {
            const int net = order[i].second;
            const auto split = split_model_i_elmore_.find(net);
            if (split != split_model_i_elmore_.end()) { phi[i] = split->second; continue; }
            double gap = 0.0; int worst_pin = -1, rank2 = 0, unreached = 0;
            if (!modelIGap(net, routePairs(net), rc, gap, worst_pin, rank2, unreached, nullptr, &phi[i]))
                phi[i].clear();
        }
        const double grt_tns = timer_.tns(), grt_wns = timer_.wns();
        // MYGR_MODEL_I_GAP=1 (report only, no routing change; notes/why_mi702.md): per net of the tracked set (first 50),
        // dTNS of timing only that net on its model-I Elmore image (ps, timer rolled back).  dtns_official is joined offline
        // from the L2 per-net TNS (not available in-process).
        if (const char *gp = std::getenv("MYGR_MODEL_I_GAP"); gp != nullptr && std::atoi(gp) != 0) {
            for (int i = 0; i < (int)order.size() && i < 50; ++i) {
                if (phi[i].empty()) continue;
                const int net = order[i].second;
                std::set<int> garcs; modelIArcs(net, garcs);
                double gt = 0, gw = 0;
                trialSplitLoss(net, garcs, phi[i], gt, gw);
                printf("    [mi-gap] checkpoint=%s net=%s pins=%zu dtns_modelI_ps=%.3f is_split=%d\n", label, db::nets[net].name.c_str(),
                       db::nets[net].pin_access_groups.size(), gt - grt_tns, (int)split_model_i_elmore_.count(net));
            }
            fflush(stdout);
        }
        probeNetLedger(label, order, phi);
        elmore_override_.assign(nets_.size(), {});
        int used = 0, split_used = 0;
        std::set<int> arcs;
        for (int i = 0; i < (int)order.size(); ++i) {
            const int net = order[i].second;
            if (phi[i].empty()) continue;
            elmore_override_[net] = std::move(phi[i]);
            ++used; split_used += split_model_i_elmore_.count(net) > 0;
            modelIArcs(net, arcs);
        }
        std::vector<std::pair<int, double>> changes;
        for (int a : arcs) changes.push_back({a, arcDelayNow(a)});
        timer_.beginTrial();
        timer_.updateArcDelays(changes);
        const double tns = timer_.tns(), wns = timer_.wns();
        timer_.rollbackTrial();
        elmore_override_.clear();
        mi_label_ = label; mi_tns_ = tns; mi_wns_ = wns;  // probe-traj only
        printf("    [model-i-tns] checkpoint=%s nets=%d split_nets=%d arcs=%zu tns_ps=%.1f wns_ps=%.1f "
               "grt_tns_ps=%.1f grt_wns_ps=%.1f sec=%.3f\n",
               label, used, split_used, arcs.size(), tns, wns, grt_tns, grt_wns, elapsed_time() - t0);
        fflush(stdout);
        if (force_split) { printf("    [model-i-tns] split_planned=%zu split_tracked=%d checkpoint=%s\n", split_model_i_elmore_.size(), split_used, label); fflush(stdout); }
    }

    // Model M2 (materials/timing_driven/2026-10-19-cugr2-mls-todo.md): the
    // best single MLS chain split of db net `net` (drtSplitElmore).  Loss is
    // the J endpoint term sum_s w_s * Elmore_s on the model I rebuild; the
    // unsplit baseline uses the same guide construction.  Candidates are the
    // tree nodes whose subtree holds a sink with a positive gap; all of them
    // are evaluated and the lowest loss wins.
    struct MlsSplitPlan {
        int cut = -1;
        RouteRcTree tree;
        double loss_before_ps = 0.0, loss_after_ps = 0.0, trunk_um = 0.0;
        double worst_gap_before_ps = 0.0, worst_gap_after_ps = 0.0;
        std::vector<double> sink_elmore_before, sink_elmore_after;  // model I unsplit / chosen split, per pin
        int candidates = 0, evaluated = 0, unreached = 0;
        const char *skip = nullptr;  // why no plan was made
        // T1 probe (MYGR_PROBE_M2_CF=N, nets with >= N pins): candidates kept
        // for the counterfactual check in probeSplitCf.
        struct ProbeCand { int node, sinks; double loss, worst, trunk; std::vector<double> sink_elmore; };
        std::vector<ProbeCand> probe_cands;
        // T2 (MYGR_M2_TRUE_RANK, nets with >= kTrueRankPins pins): every
        // finite candidate, for the true-loss ranking in rerankSplitTrue.
        std::vector<ProbeCand> all_cands;
        // MYGR_SPLIT_ARGMIN_DJ=1 (materials/timing_driven/split_cut_dj_design.md): cut chosen by argmin of the estimated
        // dJ (um of J) instead of min loss.  am_loss_cut = min-loss node (old rule), am_dj_* in um, am_w_est/am_cong_est of the
        // chosen cut in um; NaN / -1 when the switch is off.
        bool am_on = false;
        int am_loss_cut = -1, am_cut_dj = -1, am_n = 0;  // node ids (tree.nodes index) both
        double am_dj_loss_cut = std::numeric_limits<double>::quiet_NaN(), am_dj_argmin = am_dj_loss_cut;
        double am_w_est = am_dj_loss_cut, am_cong_est = am_dj_loss_cut;
    };
    // MYGR_SPLIT_ARGMIN_DJ=1: default off.
    static bool splitArgminDj() {
        static const bool on = [] { const char *e = std::getenv("MYGR_SPLIT_ARGMIN_DJ"); return e && std::atoi(e) != 0; }();
        return on;
    }
    // 2D congestion hook set by app.cpp: resourceDeltaUm (um of J) of adding `sign` (+1 / -1) wire unit to the edge between GCells
    // (x0,y0)-(x1,y1) on route layer l (l == -1 / -2: the SN1 trunk, horizontal / vertical; the hook picks the layer as the gate does).  Empty = congestion term 0 (estimate unavailable).
    std::function<double(int, int, int, int, int, double)> split_cong_fn_;
    // T2 scope (todo section 13, user 10-19): the high-fanout class, where T1
    // measured the linearized ranking to fail (net1194, 704 pins).
    static constexpr int kTrueRankPins = 100;
    static bool trueRankEnabled() {
        static const bool on = [] { const char *e = std::getenv("MYGR_M2_TRUE_RANK"); return e && std::atoi(e) != 0; }();
        return on;
    }
    // R1.8 (runtime plan): the weight-independent part of mlsSplitPlan (RC
    // tree, model I base, drtSplitElmore of each candidate node) depends only
    // on the net's own route, pins and constant RC.  mlsSplitPrecompute fills
    // it for many nets in parallel across nets; mlsSplitPlan reuses an entry
    // whose route pairs, pins and stub mode still match, and still selects
    // and sums with the weights current at its own call (commits in between
    // change weights).  Same function results, same summation order.
    static bool sameDoubleBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }
    static bool sameRcTreeBits(const RouteRcTree &a, const RouteRcTree &b) {
        if (a.nodes.size() != b.nodes.size() || a.pin_node != b.pin_node ||
            a.driver_pin != b.driver_pin || a.loops_broken != b.loops_broken)
            return false;
        for (std::size_t i = 0; i < a.nodes.size(); ++i) {
            const RcNode &x = a.nodes[i], &y = b.nodes[i];
            if (x.at.layer != y.at.layer || x.at.x != y.at.x || x.at.y != y.at.y ||
                x.parent != y.parent || x.kind != y.kind || !sameDoubleBits(x.r_ohm, y.r_ohm) ||
                !sameDoubleBits(x.c_ff, y.c_ff) || !sameDoubleBits(x.pin_c_ff, y.pin_c_ff) ||
                !sameDoubleBits(x.c_down_ff, y.c_down_ff) || !sameDoubleBits(x.elmore_ps, y.elmore_ps))
                return false;
        }
        return true;
    }
    struct MlsSplitCacheEntry {
        bool valid = false;
        std::vector<DrtGuidePin> pins;
        RouteRcTree tree;
        DrtKeptGuide base;
        std::unordered_map<int, DrtSplitResult> split;
    };
    mutable std::vector<MlsSplitCacheEntry> mls_split_cache_;
    void mlsSplitCacheClear() { std::vector<MlsSplitCacheEntry>().swap(mls_split_cache_); }
    void mlsSplitPrecompute(const std::vector<int> &nets) {
        static const bool off = [] { const char *e = std::getenv("MYGR_M2_NO_PRECOMPUTE"); return e && std::atoi(e) != 0; }();
        mlsSplitCacheClear();
        if (off || nets.empty()) return;
        mls_split_cache_.resize(db::nets.size());
        std::vector<std::pair<int, int>> big, small;  // (-pins, net)
        for (int net : nets) {
            if (net < 0 || net >= (int)db::nets.size()) continue;
            const int np = (int)db::nets[net].pin_access_groups.size();
            (np >= 200 ? big : small).push_back({-np, net});
        }
        std::sort(big.begin(), big.end());
        std::sort(small.begin(), small.end());
        for (const auto &b : big) {  // candidate loop parallel inside
            MlsSplitPlan scratch;
            mlsSplitPlanImpl(b.second, scratch, nullptr, &mls_split_cache_[b.second], true);
        }
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < (int)small.size(); ++i) {
            MlsSplitPlan scratch;
            mlsSplitPlanImpl(small[i].second, scratch, nullptr, &mls_split_cache_[small[i].second], false);
        }
    }
    bool mlsSplitPlan(int net, MlsSplitPlan &plan) const {
        const MlsSplitCacheEntry *cache =
            net >= 0 && net < (int)mls_split_cache_.size() && mls_split_cache_[net].valid
                ? &mls_split_cache_[net] : nullptr;
        return mlsSplitPlanImpl(net, plan, cache, nullptr, true);
    }
    bool mlsSplitPlanImpl(int net, MlsSplitPlan &plan, const MlsSplitCacheEntry *cache,
                          MlsSplitCacheEntry *fill, bool inner_parallel) const {
        const auto &cfg = td::palaTiming();
        if (net < 0 || net >= (int)cfg.nets.size() || net >= (int)nets_.size() ||
            !cfg.nets[net].active)
            return (plan.skip = "inactive", false);
        RouteRcTree &tree = plan.tree;
        if (buildTreeFromPairs(net, routePairs(net), tree) != RcTreeStatus::Ok)
            return (plan.skip = "rc_tree", false);
        // The cached results are functions of (tree, pins, rc): reuse them
        // only when the freshly built tree is bitwise the cached one.
        if (cache != nullptr && !sameRcTreeBits(cache->tree, tree)) cache = nullptr;
        if (tree.pin_node.size() < 3 || tree.pin_node.size() != db::nets[net].pin_access_groups.size())
            return (plan.skip = "pins", false);
        const int np = (int)tree.pin_node.size(), nn = (int)tree.nodes.size();
        std::vector<DrtGuidePin> pins;
        std::set<int> capped;  // node.pin_c_ff sums its pins: count it once
        for (int k = 0; k < np; ++k) {
            const auto g = pinGcell(net, k);
            if (g[1] < 0 || tree.pin_node[k] < 0) return (plan.skip = "pin_gcell", false);
            const int v = tree.pin_node[k];
            pins.push_back({g[1], g[2], capped.insert(v).second ? tree.nodes[v].pin_c_ff : 0.0});
        }
        if (cache != nullptr) {
            bool same = cache->pins.size() == pins.size();
            for (std::size_t k = 0; same && k < pins.size(); ++k)
                same = cache->pins[k].x == pins[k].x && cache->pins[k].y == pins[k].y &&
                       cache->pins[k].L == pins[k].L &&
                       sameDoubleBits(cache->pins[k].cap_ff, pins[k].cap_ff);
            if (!same) cache = nullptr;
        }
        std::vector<double> weight(np, 0.0);
        const auto &w = cfg.nets[net];
        const OwnerNetInput &input = nets_[net];
        for (std::size_t s = 0; s < w.sinks.size() && s < w.sink_weight.size(); ++s) {
            const int j = s < w.sink_terminal.size() ? w.sink_terminal[s] : -1;
            if (j < 0 || j >= (int)input.problem_to_db.size()) continue;
            const int k = input.problem_to_db[j];
            if (k > 0 && k < np && w.sink_weight[s] > 0.0) weight[k] += w.sink_weight[s];
        }
        // Incremental model I (same round distances as GuideProcessor).
        const DrtGuideRc rc = modelIRc();
        const DrtKeptGuide base = cache != nullptr ? cache->base : drtTreeKeptGuide(tree, pins, rc, true);
        if (!base.ok) return (plan.skip = "model_i", false);
        if (fill != nullptr) {
            fill->pins = pins; fill->tree = tree;
            fill->base.ok = base.ok; fill->base.sink_elmore_ps = base.sink_elmore_ps;
        }
        plan.sink_elmore_before = base.sink_elmore_ps;
        // Sinks the baseline guide cannot reach (pin access outside the
        // route image) are left out of the comparison; a split must keep
        // every reached sink reached.
        std::vector<double> gap(np, 0.0);
        std::vector<char> reached(np, 0);
        for (int k = 1; k < np; ++k) {
            const double e = base.sink_elmore_ps[k];
            if (!std::isfinite(e)) { weight[k] = 0.0; ++plan.unreached; continue; }
            reached[k] = 1;
            gap[k] = e - pinElmorePs(tree, k);
            plan.loss_before_ps += weight[k] * e;
            plan.worst_gap_before_ps = std::max(plan.worst_gap_before_ps, gap[k]);
        }
        plan.loss_after_ps = plan.loss_before_ps;
        plan.worst_gap_after_ps = plan.worst_gap_before_ps;
        // G2-b (materials/timing_driven/2026-10-19-cugr2-mls-todo.md section
        // 8): a split is worth its complete J whether or not the DRT rebuild
        // loses timing (gap); the low-R upper-die trunk alone can lower the
        // Elmore of a far cluster (paper 02 layer-range benefit; Pathak & Lim
        // 2009 per-net 3D timing trees).  Every subtree with weighted delay
        // is a candidate, served by its weighted Elmore mass.
        std::vector<std::vector<int>> children(nn);
        for (int v = 1; v < nn; ++v)
            if (tree.nodes[v].parent >= 0) children[tree.nodes[v].parent].push_back(v);
        std::vector<double> mass(nn, 0.0);
        std::vector<int> sinks(nn, 0);
        for (int k = 1; k < np; ++k) {
            if (reached[k]) mass[tree.pin_node[k]] += weight[k] * base.sink_elmore_ps[k];
            ++sinks[tree.pin_node[k]];
        }
        std::vector<int> order{0};
        for (std::size_t i = 0; i < order.size(); ++i)
            for (int c : children[order[i]]) order.push_back(c);
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            const int p = tree.nodes[*it].parent;
            if (p >= 0) { mass[p] += mass[*it]; sinks[p] += sinks[*it]; }
        }
        std::vector<int> cand;
        // Only nodes with a routed grid node (metal1 pin stubs have none).
        for (int v = 1; v < nn; ++v)
            if (mass[v] > 0.0 && sinks[v] < np - 1 && v != tree.pin_node[0] && tree.nodes[v].at.layer >= 1)
                cand.push_back(v);
        {   // N9c (MYGR_TREE3D_DIE=1): the joint tree chose the other-die cluster root; restrict the cut to its gcell (empty -> old rule)
            const auto &labels = td::tree3dDieLabels();
            const auto lf = labels.find(net);
            if (lf != labels.end()) {
                std::vector<int> keep;
                for (int v : cand)
                    if (tree.nodes[v].at.x == lf->second.qx && tree.nodes[v].at.y == lf->second.qy) keep.push_back(v);
                if (!keep.empty()) cand.swap(keep);
            }
        }
        std::sort(cand.begin(), cand.end(), [&](int a, int b) { return mass[a] > mass[b]; });
        plan.candidates = (int)cand.size();
        // Every candidate is evaluated: a split also changes the rebuild of
        // the SN0 side, so a subtree's gap mass does not bound its gain.  The
        // evaluations are independent, hence parallel and order-free.
        std::vector<double> loss(cand.size(), std::numeric_limits<double>::infinity());
        std::vector<double> worst(cand.size(), 0.0), trunk(cand.size(), 0.0);
        std::vector<std::vector<double>> sink_elmore(cand.size());
        std::vector<DrtSplitResult> fresh(fill != nullptr ? cand.size() : 0);
        #pragma omp parallel for schedule(dynamic, 1) if(inner_parallel)
        for (int i = 0; i < (int)cand.size(); ++i) {
            const DrtSplitResult *hit = nullptr;
            if (cache != nullptr) {
                auto f = cache->split.find(cand[i]);
                if (f != cache->split.end()) hit = &f->second;
            }
            const DrtSplitResult computed = hit != nullptr ? DrtSplitResult{} :
                drtSplitElmore(tree, pins, cand[i], rc, kHbtBondOhm, kHbtBondFfSide,
                               kHbtLowerL, kTrunkHL, kTrunkVL, true);
            const DrtSplitResult &r = hit != nullptr ? *hit : computed;
            if (fill != nullptr) fresh[i] = r;
            if (!r.ok) continue;
            double value = 0.0, w = 0.0;
            for (int k = 1; k < np; ++k) {
                if (!reached[k]) continue;
                if (!std::isfinite(r.sink_elmore_ps[k])) { value = std::numeric_limits<double>::infinity(); break; }
                value += weight[k] * r.sink_elmore_ps[k];
                w = std::max(w, r.sink_elmore_ps[k] - pinElmorePs(tree, k));
            }
            loss[i] = value; worst[i] = w; trunk[i] = r.trunk_um;
            sink_elmore[i] = r.sink_elmore_ps;
        }
        plan.evaluated = (int)cand.size();
        if (fill != nullptr) {
            for (std::size_t i = 0; i < cand.size(); ++i) fill->split.emplace(cand[i], std::move(fresh[i]));
            fill->valid = true;
            return true;  // precompute only: no probes, no selection
        }
        // Probe F (todo section 11, problem 2): MYGR_PROBE_M2=N prints, for
        // nets with >= N pins, the 8 lowest-loss candidates and the 8 with the
        // most sinks (cluster size, loss, worst gap, trunk) - report only.
        if (const char* pm = std::getenv("MYGR_PROBE_M2"); pm && std::atoi(pm) > 0 && np >= std::atoi(pm) && LOG) {
            std::vector<int> by_loss(cand.size()), by_size(cand.size());
            std::iota(by_loss.begin(), by_loss.end(), 0); std::iota(by_size.begin(), by_size.end(), 0);
            std::sort(by_loss.begin(), by_loss.end(), [&](int a, int b) { return loss[a] < loss[b]; });
            std::sort(by_size.begin(), by_size.end(), [&](int a, int b) { return sinks[cand[a]] > sinks[cand[b]]; });
            #pragma omp critical(probe_m2)
            {
                printf("    [probe-m2] net=%s pins=%d candidates=%zu loss_before=%.1f\n", db::nets[net].name.c_str(), np,
                       cand.size(), plan.loss_before_ps);
                std::map<int, std::size_t> best_of_size;  // sinks -> lowest-loss candidate
                for (std::size_t i = 0; i < cand.size(); ++i) {
                    const int k = sinks[cand[i]];
                    if (k < 100 || k > 300) continue;
                    auto f = best_of_size.find(k);
                    if (f == best_of_size.end() || loss[i] < loss[f->second]) best_of_size[k] = i;
                }
                for (const auto& [k, i] : best_of_size)
                        printf("    [probe-m2] net=%s rank=mid node=%d sinks=%d parent_sinks=%d at=(l%d,%d,%d) loss=%.1f worst_gap=%.1f trunk_um=%.1f\n",
                               db::nets[net].name.c_str(), cand[i], sinks[cand[i]],
                               tree.nodes[cand[i]].parent >= 0 ? sinks[tree.nodes[cand[i]].parent] : -1,
                               tree.nodes[cand[i]].at.layer, tree.nodes[cand[i]].at.x, tree.nodes[cand[i]].at.y,
                               loss[i], worst[i], trunk[i]);
                for (int t = 0; t < 2; ++t)
                    for (std::size_t j = 0; j < cand.size() && j < 8; ++j) {
                        const int i = t == 0 ? by_loss[j] : by_size[j];
                        printf("    [probe-m2] net=%s rank=%s%zu node=%d sinks=%d at=(l%d,%d,%d) loss=%.1f worst_gap=%.1f trunk_um=%.1f\n",
                               db::nets[net].name.c_str(), t == 0 ? "loss" : "size", j, cand[i], sinks[cand[i]],
                               tree.nodes[cand[i]].at.layer, tree.nodes[cand[i]].at.x, tree.nodes[cand[i]].at.y,
                               loss[i], worst[i], trunk[i]);
                    }
                fflush(stdout);
            }
        }
        if (const char* pc = std::getenv("MYGR_PROBE_M2_CF"); pc && std::atoi(pc) > 0 && np >= std::atoi(pc)) {
            // Keep the 16 lowest-loss candidates, the 8 largest clusters and
            // the lowest-loss candidate of every cluster-size decile.
            std::vector<int> by_loss(cand.size()), by_size(cand.size());
            std::iota(by_loss.begin(), by_loss.end(), 0); std::iota(by_size.begin(), by_size.end(), 0);
            std::sort(by_loss.begin(), by_loss.end(), [&](int a, int b) { return loss[a] < loss[b]; });
            std::sort(by_size.begin(), by_size.end(), [&](int a, int b) { return sinks[cand[a]] > sinks[cand[b]]; });
            std::set<int> keep;
            for (std::size_t j = 0; j < by_loss.size() && j < 16; ++j) keep.insert(by_loss[j]);
            for (std::size_t j = 0; j < by_size.size() && j < 8; ++j) keep.insert(by_size[j]);
            std::map<int, int> decile;
            for (int i = 0; i < (int)cand.size(); ++i) {
                const int d = std::min(9, sinks[cand[i]] * 10 / std::max(1, np - 1));
                auto f = decile.find(d);
                if (f == decile.end() || loss[i] < loss[f->second]) decile[d] = i;
            }
            for (const auto& [d, i] : decile) keep.insert(i);
            for (int i : keep)
                if (std::isfinite(loss[i]))
                    plan.probe_cands.push_back({cand[i], sinks[cand[i]], loss[i], worst[i], trunk[i], sink_elmore[i]});
        }
        if (trueRankEnabled() && np >= kTrueRankPins)
            for (int i = 0; i < (int)cand.size(); ++i)
                if (std::isfinite(loss[i])) {
                    // Sinks the unsplit model I image cannot reach are NaN in
                    // sink_elmore_before (the timer falls back to the RC tree);
                    // keep them NaN in the split image too, so the true dL
                    // compares the same sinks as the linear loss.
                    std::vector<double> phi = sink_elmore[i];
                    for (int k = 1; k < np && k < (int)phi.size(); ++k)
                        if (!reached[k]) phi[k] = std::numeric_limits<double>::quiet_NaN();
                    plan.all_cands.push_back({cand[i], sinks[cand[i]], loss[i], worst[i], trunk[i], std::move(phi)});
                }
        int loss_i = -1;
        for (std::size_t i = 0; i < cand.size(); ++i)
            if (loss[i] < plan.loss_after_ps) {
                plan.cut = cand[i]; plan.loss_after_ps = loss[i];
                plan.worst_gap_after_ps = worst[i]; plan.trunk_um = trunk[i];
                plan.sink_elmore_after = sink_elmore[i];
                loss_i = (int)i;
            }
        if (splitArgminDj() && fill == nullptr) {
            // dJ_est(v) = lambda_t[um/ps]*(L_I(v)-L_I(0))[ps] + lambda_w(=1)*(trunk(v)-P(v))[um] + C_est(v)[um].
            // L_I = sum_s w_s*E^I_s (loss[], same weights as above); trunk = Manhattan SN1 trunk (drtSplitElmore);
            // P(v) = bottom-die tree path root->v that the trunk replaces (same xy path, gcell_um per step);
            // C_est = sum of 2D resourceDeltaUm(+1) on the trunk edges (layers kUpper/kTopV) - sum of resourceDeltaUm(-1) on the removed path.
            const double lam_t = f3dgr::routing_objective::config().timing_um_per_ps;
            plan.am_on = true; plan.am_loss_cut = plan.cut; plan.am_n = (int)cand.size();
            int best_i = -1; double best_dj = std::numeric_limits<double>::infinity(), best_w = 0.0, best_c = 0.0, dj_lc = std::numeric_limits<double>::quiet_NaN();
            for (int i = 0; i < (int)cand.size(); ++i) {
                if (!std::isfinite(loss[i])) continue;
                // Real chain wire of the gate (app.cpp: the new route keeps every old edge except the dangling SN0 chain above the cut, and
                // adds the SN1 trunk plus two bottom stubs): W_est = trunk(v) - D(v), D(v) = Manhattan length (gcell_um per step) of the
                // chain cut -> ancestors that carry no other sink and no pin (they are dropped by "Drop SN0 branches that no longer lead to a
                // pin"), at least the erased cut-parent step.  Stub lengths (HBT site offset) are not estimated [H] (taken as 0).
                std::vector<std::array<int, 3>> rem;  // (layer, x, y) of the dropped chain, cut first
                rem.push_back({tree.nodes[cand[i]].at.layer, tree.nodes[cand[i]].at.x, tree.nodes[cand[i]].at.y});
                for (int u = cand[i]; tree.nodes[u].parent >= 0;) {
                    const int pa = tree.nodes[u].parent;
                    rem.push_back({tree.nodes[pa].at.layer, tree.nodes[pa].at.x, tree.nodes[pa].at.y});
                    if (pa == tree.pin_node[0] || sinks[pa] != sinks[u] || pa == 0) break;
                    bool is_pin = false;
                    for (int k = 0; k < np && !is_pin; ++k) is_pin = tree.pin_node[k] == pa;
                    if (is_pin) break;
                    u = pa;
                }
                double rem_um = 0.0, cong = 0.0;
                for (std::size_t k = 0; k + 1 < rem.size(); ++k) {
                    const auto &a = rem[k], &b = rem[k + 1];
                    const int dx = std::abs(a[1] - b[1]), dy = std::abs(a[2] - b[2]);
                    rem_um += (dx + dy) * rc.gcell_um;
                    if (split_cong_fn_ && a[0] == b[0] && dx + dy == 1) cong += split_cong_fn_(a[0], a[1], a[2], b[1], b[2], -1.0);
                }
                if (split_cong_fn_) {  // trunk: tree xy path root -> cut on the top die, +1 per unit edge
                    std::vector<std::array<int, 2>> xy;
                    for (int v = cand[i]; v >= 0; v = tree.nodes[v].parent) {
                        if (xy.empty() || xy.back()[0] != tree.nodes[v].at.x || xy.back()[1] != tree.nodes[v].at.y)
                            xy.push_back({tree.nodes[v].at.x, tree.nodes[v].at.y});
                        if (v == tree.pin_node[0]) break;
                    }
                    for (std::size_t k = 0; k + 1 < xy.size(); ++k) {
                        const auto &a = xy[k], &b = xy[k + 1];
                        for (int st = 0, n = std::abs(a[0] - b[0]) + std::abs(a[1] - b[1]); st < n; ++st) {
                            int x0 = a[0], y0 = a[1], x1 = b[0], y1 = b[1];
                            if (x0 != x1) { x0 = std::min(a[0], b[0]) + st; x1 = x0 + 1; y1 = y0; }
                            else { y0 = std::min(a[1], b[1]) + st; y1 = y0 + 1; x1 = x0; }
                            cong += split_cong_fn_(x0 != x1 ? -1 : -2, x0, y0, x1, y1, +1.0);  // -1 / -2: trunk horizontal / vertical, layer resolved by the hook
                        }
                    }
                }
                const double w_est = trunk[i] - rem_um;
                const double dj = lam_t * (loss[i] - plan.loss_before_ps) + w_est + cong;
                if (!std::isfinite(dj)) continue;  // never choose a non-finite estimate
                if (i == loss_i) dj_lc = dj;
                if (dj < best_dj) { best_dj = dj; best_i = i; best_w = w_est; best_c = cong; }
            }
            plan.am_dj_loss_cut = dj_lc; plan.am_dj_argmin = best_dj;
            plan.am_w_est = best_w; plan.am_cong_est = best_c;
            if (best_i >= 0) plan.am_cut_dj = cand[best_i]; else plan.am_cut_dj = plan.cut;  // no finite estimate: keep the min-loss cut
            if (best_i >= 0) {  // v* = argmin dJ_est always; the exact accept gate (app.cpp d_j / reference_validate) decides
                plan.cut = cand[best_i]; plan.loss_after_ps = loss[best_i];
                plan.worst_gap_after_ps = worst[best_i]; plan.trunk_um = trunk[best_i];
                plan.sink_elmore_after = sink_elmore[best_i];
            }
        }
        return true;
    }
    // T1 probe (todo section 13, problem 2): for the candidates kept by
    // mlsSplitPlan, the true change of the timing loss L = TNS + wns_weight *
    // soft WNS when only this net is timed on the model I image of the split,
    // against the unsplit model I image - versus the linearized loss
    // sum_k w_k Elmore_k that M2 ranks by.  Report only; the timer is rolled
    // back after every trial.
    // L = TNS + wns_weight * soft WNS with only `net` timed on the per-pin
    // Elmore image `phi` (model I of a split or of the unsplit tree); the
    // timer is rolled back.
    double trialSplitLoss(int net, const std::set<int> &arcs, const std::vector<double> &phi, double &tns, double &wns) {
        elmore_override_.assign(nets_.size(), {});
        elmore_override_[net] = phi;
        std::vector<std::pair<int, double>> changes;
        for (int a : arcs) changes.push_back({a, arcDelayNow(a)});
        elmore_override_.clear();
        timer_.beginTrial();
        timer_.updateArcDelays(changes);
        const double l = timer_.loss(pala_loss_);
        tns = timer_.tns(); wns = timer_.wns();
        timer_.rollbackTrial();
        return l;
    }
    // T2 (todo section 13; T1 / board F22): rank the split candidates of a
    // high-fanout net by the true change of L instead of the linearized loss.
    // The T1 representatives (16 lowest linear loss, 8 largest clusters, the
    // best of every cluster-size decile) are timed, then a descent over tree
    // neighbours (parent, children) of the best one until none improves.
    // The plan's loss_after becomes loss_before + true dL (the linear loss is
    // the first-order model of the same L), so the downstream J gate is
    // unchanged.
    bool rerankSplitTrue(int net, MlsSplitPlan &plan) {
        if (plan.all_cands.empty() || net < 0 || net >= (int)nets_.size()) return false;
        const double t0 = elapsed_time();
        std::set<int> arcs;
        modelIArcs(net, arcs);
        double tns0 = 0, wns0 = 0, tns = 0, wns = 0;
        const double l0 = trialSplitLoss(net, arcs, plan.sink_elmore_before, tns0, wns0);
        std::map<int, int> at;  // tree node -> candidate index
        for (int i = 0; i < (int)plan.all_cands.size(); ++i) at[plan.all_cands[i].node] = i;
        std::map<int, double> dl;  // candidate index -> true dL
        auto eval = [&](int i) {
            auto f = dl.find(i);
            if (f != dl.end()) return f->second;
            const double v = trialSplitLoss(net, arcs, plan.all_cands[i].sink_elmore, tns, wns) - l0;
            dl[i] = v;
            return v;
        };
        const auto &c = plan.all_cands;
        const int n = (int)c.size(), np = (int)plan.tree.pin_node.size();
        std::vector<int> by_loss(n), by_size(n);
        std::iota(by_loss.begin(), by_loss.end(), 0); std::iota(by_size.begin(), by_size.end(), 0);
        std::sort(by_loss.begin(), by_loss.end(), [&](int a, int b) { return c[a].loss < c[b].loss; });
        std::sort(by_size.begin(), by_size.end(), [&](int a, int b) { return c[a].sinks > c[b].sinks; });
        std::set<int> seeds;
        for (int j = 0; j < n && j < 16; ++j) seeds.insert(by_loss[j]);
        for (int j = 0; j < n && j < 8; ++j) seeds.insert(by_size[j]);
        std::map<int, int> decile;
        for (int i = 0; i < n; ++i) {
            const int d = std::min(9, c[i].sinks * 10 / std::max(1, np - 1));
            auto f = decile.find(d);
            if (f == decile.end() || c[i].loss < c[f->second].loss) decile[d] = i;
        }
        for (const auto &[d, i] : decile) seeds.insert(i);
        int best = -1;
        for (int i : seeds) if (best < 0 || eval(i) < eval(best)) best = i;
        std::vector<std::vector<int>> children(plan.tree.nodes.size());
        for (int v = 1; v < (int)plan.tree.nodes.size(); ++v)
            if (plan.tree.nodes[v].parent >= 0) children[plan.tree.nodes[v].parent].push_back(v);
        for (bool moved = true; moved && best >= 0;) {
            moved = false;
            std::vector<int> nb;
            const int v = c[best].node, p = plan.tree.nodes[v].parent;
            if (p >= 0) nb.push_back(p);
            for (int ch : children[v]) nb.push_back(ch);
            for (int u : nb) {
                auto f = at.find(u);
                if (f == at.end()) continue;
                if (eval(f->second) < eval(best)) { best = f->second; moved = true; }
            }
        }
        if (best < 0) return false;
        const int linear_cut = plan.cut;
        double linear_dl = std::numeric_limits<double>::quiet_NaN();
        if (auto f = at.find(linear_cut); f != at.end()) linear_dl = eval(f->second);
        const double best_dl = eval(best);
        if (LOG)
            printf("    [mls-split-true] net=%s pins=%d candidates=%d timed=%zu linear_cut=%d linear_true_dl=%.1f "
                   "cut=%d sinks=%d true_dl=%.1f lin_dloss=%.1f sec=%.3f\n",
                   db::nets[net].name.c_str(), np, n, dl.size(), linear_cut, linear_dl, c[best].node, c[best].sinks,
                   best_dl, c[best].loss - plan.loss_before_ps, elapsed_time() - t0);
        if (!(best_dl < 0.0)) { plan.cut = -1; plan.loss_after_ps = plan.loss_before_ps; return true; }
        plan.cut = c[best].node;
        plan.loss_after_ps = plan.loss_before_ps + best_dl;
        plan.worst_gap_after_ps = c[best].worst;
        plan.trunk_um = c[best].trunk;
        plan.sink_elmore_after = c[best].sink_elmore;
        return true;
    }
    void probeSplitCf(int net, const MlsSplitPlan &plan) {
        if (plan.probe_cands.empty() || net < 0 || net >= (int)nets_.size()) return;
        std::set<int> arcs;
        modelIArcs(net, arcs);
        auto trial = [&](const std::vector<double> &phi, double &tns, double &wns) {
            return trialSplitLoss(net, arcs, phi, tns, wns);
        };
        double tns0 = 0, wns0 = 0;
        const double l0 = trial(plan.sink_elmore_before, tns0, wns0);
        struct Row { int node, sinks; double lin, dl, dtns, dwns, worst, trunk; };
        std::vector<Row> rows;
        for (const auto &c : plan.probe_cands) {
            double tns = 0, wns = 0;
            const double l = trial(c.sink_elmore, tns, wns);
            rows.push_back({c.node, c.sinks, c.loss - plan.loss_before_ps, l - l0, tns - tns0, wns - wns0, c.worst, c.trunk});
        }
        std::sort(rows.begin(), rows.end(), [](const Row &a, const Row &b) { return a.dl < b.dl; });
        // Spearman rank correlation of the linearized and the true change.
        std::vector<int> ra(rows.size()), rb(rows.size()), idx(rows.size());
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](int a, int b) { return rows[a].lin < rows[b].lin; });
        for (int i = 0; i < (int)idx.size(); ++i) ra[idx[i]] = i;
        for (int i = 0; i < (int)rows.size(); ++i) rb[i] = i;
        double d2 = 0; for (std::size_t i = 0; i < rows.size(); ++i) d2 += (double)(ra[i] - rb[i]) * (ra[i] - rb[i]);
        const double n = (double)rows.size();
        const double rho = n > 1 ? 1.0 - 6.0 * d2 / (n * (n * n - 1.0)) : 1.0;
        double chosen_dl = std::numeric_limits<double>::quiet_NaN();
        for (const auto &r : rows) if (r.node == plan.cut) chosen_dl = r.dl;
        printf("    [probe-m2-cf] net=%s pins=%zu kept=%zu loss_before=%.1f l0=%.1f tns0=%.1f wns0=%.1f chosen=%d chosen_dl=%.1f "
               "best_true=%d best_true_sinks=%d best_true_dl=%.1f spearman=%.3f\n",
               db::nets[net].name.c_str(), db::nets[net].pin_access_groups.size(), rows.size(), plan.loss_before_ps, l0,
               tns0, wns0, plan.cut, chosen_dl, rows.front().node, rows.front().sinks, rows.front().dl, rho);
        for (const auto &r : rows)
            printf("    [probe-m2-cf] net=%s node=%d sinks=%d lin_dloss=%.1f true_dl=%.1f dtns=%.1f dwns=%.1f worst_gap=%.1f trunk_um=%.1f%s\n",
                   db::nets[net].name.c_str(), r.node, r.sinks, r.lin, r.dl, r.dtns, r.dwns, r.worst, r.trunk,
                   r.node == plan.cut ? " chosen" : "");
        fflush(stdout);
    }
    // Official HBT (validate_hbt_lefs.py, add_hbt_parasitics.tcl): 3 ohm,
    // 0.6 fF split over its two sides; bottom pin on metal10 (L = 20), top
    // trunk on metal11 (H, L = 22) and metal12 (V, L = 24).
    static constexpr double kHbtBondOhm = 3.0, kHbtBondFfSide = 0.3;
    static constexpr int kHbtLowerL = 20, kTrunkHL = 22, kTrunkVL = 24;

    // U.17 measurement M1 (MYGR_TD_DUMP_SLACK=<prefix>): every finite
    // endpoint setup slack of a snapshot, "name slack_ps" per line, to
    // <prefix>.<label>.txt.  Write-only; routing is unchanged.
    static void dumpSlacks(const char *label, const TimingSnapshot &snap) {
        const char *prefix = std::getenv("MYGR_TD_DUMP_SLACK");
        if (prefix == nullptr || *prefix == '\0' || !snap.valid) return;
        const std::string path = std::string(prefix) + "." + label + ".txt";
        FILE *f = std::fopen(path.c_str(), "w");
        if (f == nullptr) return;
        for (const TimingPin &pin : snap.pins)
            if (pin.endpoint && std::isfinite(pin.ref_slack_ps))
                std::fprintf(f, "%s %.3f\n", pin.name.c_str(), pin.ref_slack_ps);
        std::fclose(f);
    }

    // E36 (upper bound, not deployable): MYGR_TD_DUMP_LIN=<file> writes the
    // bind snapshot (arcs filtered as the imported one) as pin slacks and
    // (from, to, delay) per arc; MYGR_TD_LIN_FROM=<file> makes the E26 trunk
    // weights use it as the linearization point instead of the imported one.
    static void dumpLinearization(const TimingSnapshot &snap) {
        const char *path = std::getenv("MYGR_TD_DUMP_LIN");
        if (path == nullptr || *path == '\0') return;
        FILE *f = std::fopen(path, "wb");
        if (f == nullptr) return;
        const int np = (int)snap.pins.size(), na = (int)snap.arcs.size();
        std::fwrite(&np, sizeof np, 1, f);
        std::fwrite(&na, sizeof na, 1, f);
        for (const TimingPin &pin : snap.pins) std::fwrite(&pin.ref_slack_ps, sizeof(double), 1, f);
        for (int a = 0; a < na; ++a) {
            std::fwrite(&snap.arcs[a].from, sizeof(int), 1, f);
            std::fwrite(&snap.arcs[a].to, sizeof(int), 1, f);
            std::fwrite(&snap.arc_reference_delay_ps[a], sizeof(double), 1, f);
        }
        std::fclose(f);
    }
    bool loadLinearization(TimingSnapshot &out) const {
        const char *path = std::getenv("MYGR_TD_LIN_FROM");
        if (path == nullptr || *path == '\0') return false;
        FILE *f = std::fopen(path, "rb");
        if (f == nullptr) { std::fprintf(stderr, "E36: cannot open %s\n", path); std::exit(2); }
        int np = 0, na = 0;
        bool ok = std::fread(&np, sizeof np, 1, f) == 1 && std::fread(&na, sizeof na, 1, f) == 1 &&
                  np == (int)imported_.pins.size() && na == (int)imported_.arcs.size();
        out = imported_;
        for (int i = 0; ok && i < np; ++i)
            ok = std::fread(&out.pins[i].ref_slack_ps, sizeof(double), 1, f) == 1;
        for (int a = 0; ok && a < na; ++a) {
            int from = -1, to = -1;
            ok = std::fread(&from, sizeof from, 1, f) == 1 && std::fread(&to, sizeof to, 1, f) == 1 &&
                 std::fread(&out.arc_reference_delay_ps[a], sizeof(double), 1, f) == 1 &&
                 from == imported_.arcs[a].from && to == imported_.arcs[a].to;
        }
        std::fclose(f);
        if (!ok) {
            std::fprintf(stderr, "E36: %s does not match the imported timing graph (pins %d/%zu arcs %d/%zu)\n",
                         path, np, imported_.pins.size(), na, imported_.arcs.size());
            std::exit(2);
        }
        printf("    [timing-owner] e36 linearization_from=%s pins=%d arcs=%d\n", path, np, na);
        return true;
    }

    void checkpoint(const char *label) {
        if (!bound_) return;
        const double t0 = elapsed_time();
        buildAllTrees();
        dumpTrees(label);
        reportModelIGap(label);
        const double before_wns = timer_.wns();
        const double before_tns = timer_.tns();
        std::vector<double> before_slack = endpointSlacks();
        timer_.setFastDelays(fastDelays());
        timer_.propagate();
        const double fast_wns = timer_.wns();
        const double fast_tns = timer_.tns();
        const int fast_viol = timer_.violations();
        std::vector<double> fast_slack = endpointSlacks();
        TimingSnapshot snapshot;
        const double ref_t0 = elapsed_time();
        if (!injectReference(exportNetworks(), snapshot) || !snapshot.valid ||
            snapshot.pins.size() != snapshot_.pins.size()) {
            if (LOG) printf("    [timing-owner] checkpoint=%s reference=unavailable\n", label);
            return;
        }
        reference_calls_++;
        reference_seconds_ += elapsed_time() - ref_t0;
        if (LOG) printf("    [sta-incr] checkpoint=%s sent=%zu offered=%zu sec=%.3f\n", label, last_sent_, last_offered_,
                        elapsed_time() - ref_t0);
        dumpSlacks(label, snapshot);
        // Endpoint slack prediction error (fast vs reference) and the
        // correlation of the change since the last calibration.
        double abs_err = 0.0, max_err = 0.0;
        double sxy = 0.0, sxx = 0.0, syy = 0.0, sx = 0.0, sy = 0.0;
        int n = 0;
        for (int v = 0; v < (int)snapshot.pins.size(); ++v) {
            if (!snapshot.pins[v].endpoint) continue;
            const double ref = snapshot.pins[v].ref_slack_ps;
            const double fast = fast_slack[v];
            const double base = before_slack[v];
            if (!std::isfinite(ref) || !std::isfinite(fast) ||
                !std::isfinite(base))
                continue;
            const double err = std::fabs(fast - ref);
            abs_err += err;
            max_err = std::max(max_err, err);
            const double dx = fast - base;  // predicted change
            const double dy = ref - base;   // actual change
            sx += dx; sy += dy; sxx += dx * dx; syy += dy * dy; sxy += dx * dy;
            n++;
        }
        double corr = 0.0;
        if (n > 1) {
            const double cov = sxy - sx * sy / n;
            const double vx = sxx - sx * sx / n;
            const double vy = syy - sy * sy / n;
            if (vx > 0.0 && vy > 0.0) corr = cov / std::sqrt(vx * vy);
        }
        if (LOG) {
            printf("    [timing-owner] checkpoint=%s last_calibration=(wns_ps=%.1f,tns_ps=%.1f) "
                   "fast_prediction=(wns_ps=%.1f,tns_ps=%.1f,viol=%d) "
                   "reference=(wns_ps=%.1f,tns_ps=%.1f,viol=%d,hold_wns_ps=%.1f,hold_viol=%d) "
                   "endpoint_error_ps=(mean=%.2f,max=%.1f,n=%d) delta_correlation=%.4f "
                   "trees=(ok=%d,failed=%d) reference_sec=%.2f total_sec=%.2f "
                   "reference_calls=%d reference_total_sec=%.2f\n",
                   label, before_wns, before_tns, fast_wns, fast_tns,
                   fast_viol, snapshot.wns_ps, snapshot.tns_ps,
                   snapshot.setup_violations, snapshot.hold_wns_ps,
                   snapshot.hold_violations, n ? abs_err / n : 0.0, max_err,
                   n, corr, trees_ok_, trees_failed_,
                   elapsed_time() - ref_t0, elapsed_time() - t0,
                   reference_calls_, reference_seconds_);
            fflush(stdout);
        }
        // Diagnostic: arcs whose predicted delay change since the last
        // calibration differs most from the reference change.
        if (LOG && snapshot.arcs.size() == snapshot_.arcs.size() &&
            calibration_fast_delay_.size() == snapshot_.arcs.size()) {
            std::vector<std::pair<double, int>> worst;
            for (int a = 0; a < timer_.arcCount(); ++a) {
                const double err =
                    (timer_.fastDelay(a) - calibration_fast_delay_[a]) -
                    (snapshot.arc_reference_delay_ps[a] -
                     snapshot_.arc_reference_delay_ps[a]);
                if (std::isfinite(err)) worst.push_back({std::fabs(err), a});
            }
            const int shown = std::min<int>(8, (int)worst.size());
            std::partial_sort(worst.begin(), worst.begin() + shown, worst.end(),
                              std::greater<>());
            for (int i = 0; i < shown; ++i) {
                const int a = worst[i].second;
                const TimingArc &arc = snapshot_.arcs[a];
                const int net = arc.net;
                printf("    [timing-owner] arc_error checkpoint=%s kind=%s net=%s tree_ok=%d cal_tree_ok=%d upper_merged=%d "
                       "fast_change_ps=%.1f ref_change_ps=%.1f ref_ps=%.1f last_ref_ps=%.1f load_ff=%.1f cal_load_ff=%.1f\n",
                       label, arc.kind == ArcKind::Net ? "net" : "cell",
                       net >= 0 ? db::nets[net].name.c_str() : "-",
                       net >= 0 ? (int)tree_ok_[net] : -1,
                       net >= 0 && net < (int)calibration_tree_ok_.size()
                           ? (int)calibration_tree_ok_[net] : -1,
                       net >= 0 ? (int)upperMerged(net) : -1,
                       timer_.fastDelay(a) - calibration_fast_delay_[a],
                       snapshot.arc_reference_delay_ps[a] -
                           snapshot_.arc_reference_delay_ps[a],
                       snapshot.arc_reference_delay_ps[a],
                       snapshot_.arc_reference_delay_ps[a],
                       net >= 0 ? loadFf(net) : 0.0,
                       net >= 0 && net < (int)calibration_load_ff_.size()
                           ? calibration_load_ff_[net] : 0.0);
            }
            fflush(stdout);
        }
        adoptSnapshot(snapshot);
        last_bound_label_ = std::string("checkpoint:") + label;
        probeCrit(std::string("checkpoint:") + label);
    }

    // T0.5 timing-opportunity probe: move every wire of the `count` most
    // critical nets to the lowest-R (or highest-R) same-direction layer of
    // its die, ignoring capacity, and measure the reference STA.  The real
    // networks are re-injected afterwards.
    void probe(int count) {
        if (!bound_ || count <= 0) return;
        // Net criticality: worst slack over the net's sink pins.
        std::vector<std::pair<double, int>> order;
        for (int net = 0; net < (int)nets_.size(); ++net) {
            if (net >= (int)snapshot_.nets.size()) break;
            double worst = kTimingInf;
            for (int pin : snapshot_.nets[net].terminal_pin)
                if (pin >= 0) worst = std::min(worst, timer_.slack(pin));
            if (std::isfinite(worst) && worst < 0.0)
                order.push_back({worst, net});
        }
        std::sort(order.begin(), order.end());
        if ((int)order.size() > count) order.resize(count);
        std::vector<char> chosen(nets_.size(), 0);
        for (const auto &item : order) chosen[item.second] = 1;
        for (int direction = 0; direction < 2; ++direction) {
            std::vector<RouteRcTree> saved = trees_;
            for (int net = 0; net < (int)nets_.size(); ++net)
                if (chosen[net]) relayerTree(trees_[net], direction == 0);
            applyMergedExtras();
            TimingSnapshot snapshot;
            const bool ok = injectReference(exportNetworks(), snapshot) && snapshot.valid;
            reference_calls_++;
            if (LOG) {
                printf("    [timing-owner] probe nets=%zu layers=%s ref=(wns_ps=%.1f,tns_ps=%.1f,viol=%d) baseline=(wns_ps=%.1f,tns_ps=%.1f,viol=%d) ok=%d\n",
                       order.size(), direction == 0 ? "lowest_r" : "highest_r",
                       snapshot.wns_ps, snapshot.tns_ps,
                       snapshot.setup_violations, snapshot_.wns_ps,
                       snapshot_.tns_ps, snapshot_.setup_violations, ok ? 1 : 0);
                fflush(stdout);
            }
            trees_ = std::move(saved);
            if (imported_.passive_hbt) {
                std::vector<int> all(nets_.size()); std::iota(all.begin(),all.end(),0);
                rebuildPassiveComponents(all);
            }
        }
        // Restore the real parasitics in the reference STA.
        TimingSnapshot restore;
        injectReference(exportNetworks(), restore);
        reference_calls_++;
    }

    // T2.5 small-perturbation and ranking check.  `count` random critical
    // nets (not in merged HBT pairs), four relayering candidates each (one
    // step toward lower R, one step toward higher R, lowest R, highest R;
    // wire RC substitution as in the probe).  For every candidate: fast
    // dTNS / dWNS from a rolled-back trial on the calibrated timer, and the
    // reference STA with only that net re-injected.  Reports the Pearson
    // correlation of dTNS and the mean per-net Kendall tau of the ranking.
    void perturbationCheck(int count, unsigned seed) {
        if (!bound_ || count <= 0) return;
        const double t0 = elapsed_time();
        std::vector<std::vector<int>> net_arcs(nets_.size());
        for (int a = 0; a < (int)snapshot_.arcs.size(); ++a) {
            const int net = snapshot_.arcs[a].net;
            if (net >= 0 && net < (int)nets_.size()) net_arcs[net].push_back(a);
        }
        std::vector<int> pool;
        for (int net = 0; net < (int)nets_.size(); ++net) {
            if (!tree_ok_[net] || passiveComponent(net) || lower_partner_[net] >= 0 ||
                upper_partner_[net] >= 0 || net >= (int)snapshot_.nets.size())
                continue;
            double worst = kTimingInf;
            for (int pin : snapshot_.nets[net].terminal_pin)
                if (pin >= 0) worst = std::min(worst, timer_.slack(pin));
            if (std::isfinite(worst) && worst < 0.0) pool.push_back(net);
        }
        std::mt19937 rng(seed);
        std::shuffle(pool.begin(), pool.end(), rng);
        if ((int)pool.size() > count) pool.resize(count);
        const double base_wns = timer_.wns(), base_tns = timer_.tns();
        const double ref_wns = snapshot_.wns_ps, ref_tns = snapshot_.tns_ps;
        std::vector<double> fx, fy, wx, wy;
        double tau_sum = 0.0;
        int tau_nets = 0, calls = 0, changed = 0;
        int restore_net = -1;
        for (const int net : pool) {
            double fast_d[4], ref_d[4];
            bool valid[4] = {false, false, false, false};
            const RouteRcTree original = trees_[net];
            for (int mode = 0; mode < 4; ++mode) {
                RouteRcTree moved = original;
                if (!relayerTreeMode(moved, mode)) continue;
                // Fast: net arcs = new Elmore, driver cell arcs = load term.
                trees_[net] = moved;
                const double load = loadFf(net);
                (void)load;
                std::vector<std::pair<int, double>> changes;
                for (const int a : net_arcs[net]) {
                    const TimingArc &arc = snapshot_.arcs[a];
                    changes.push_back({a, arcDelayNow(a)});
                    // Gates driven by this net's sinks see a new input slew.
                    if (arc.kind == ArcKind::Net && arc.to >= 0)
                        for (const int c : cell_arcs_from_[arc.to])
                            changes.push_back({c, arcDelayNow(c)});
                }
                timer_.beginTrial();
                timer_.updateArcDelays(changes);
                const double fast_tns = timer_.tns() - base_tns;
                const double fast_wns = timer_.wns() - base_wns;
                timer_.rollbackTrial();
                // Reference: inject the moved net (and restore the last one).
                std::vector<RcNetwork> inject = exportNetworksOf({net});
                if (restore_net >= 0) {
                    std::vector<RcNetwork> back = exportNetworksOf({restore_net});
                    inject.insert(inject.end(), back.begin(), back.end());
                }
                trees_[net] = original;
                restore_net = net;
                TimingSnapshot snapshot;
                calls++;
                if (!injectReference(inject, snapshot) || !snapshot.valid) continue;
                fast_d[mode] = fast_tns;
                ref_d[mode] = snapshot.tns_ps - ref_tns;
                valid[mode] = true;
                fx.push_back(fast_tns);
                fy.push_back(ref_d[mode]);
                wx.push_back(fast_wns);
                wy.push_back(snapshot.wns_ps - ref_wns);
                if (std::fabs(ref_d[mode]) > 1e-6) changed++;
            }
            // Kendall tau over the valid candidates of this net.
            int concordant = 0, discordant = 0;
            for (int i = 0; i < 4; ++i)
                for (int j = i + 1; j < 4; ++j) {
                    if (!valid[i] || !valid[j]) continue;
                    const double a = fast_d[i] - fast_d[j];
                    const double b = ref_d[i] - ref_d[j];
                    if (std::fabs(a) < 1e-6 || std::fabs(b) < 1e-6) continue;
                    (a * b > 0.0 ? concordant : discordant)++;
                }
            if (concordant + discordant > 0) {
                tau_sum += double(concordant - discordant) /
                           double(concordant + discordant);
                tau_nets++;
            }
        }
        if (restore_net >= 0) {
            TimingSnapshot restore;
            injectReference(exportNetworksOf({restore_net}), restore);
            calls++;
        }
        reference_calls_ += calls;
        auto pearson = [](const std::vector<double> &x,
                          const std::vector<double> &y) {
            const int n = (int)x.size();
            if (n < 2) return 0.0;
            double sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
            for (int i = 0; i < n; ++i) {
                sx += x[i]; sy += y[i];
                sxx += x[i] * x[i]; syy += y[i] * y[i]; sxy += x[i] * y[i];
            }
            const double vx = sxx - sx * sx / n, vy = syy - sy * sy / n;
            return vx > 0 && vy > 0 ? (sxy - sx * sy / n) / std::sqrt(vx * vy)
                                    : 0.0;
        };
        double abs_err = 0.0;
        for (std::size_t i = 0; i < fx.size(); ++i)
            abs_err += std::fabs(fx[i] - fy[i]);
        if (LOG) {
            printf("    [timing-owner] perturbation nets=%zu samples=%zu changed=%d "
                   "dtns_correlation=%.4f dwns_correlation=%.4f dtns_mean_abs_err_ps=%.2f "
                   "kendall_tau_mean=%.4f tau_nets=%d reference_calls=%d sec=%.1f\n",
                   pool.size(), fx.size(), changed, pearson(fx, fy),
                   pearson(wx, wy), fx.empty() ? 0.0 : abs_err / fx.size(),
                   tau_nets ? tau_sum / tau_nets : 0.0, tau_nets, calls,
                   elapsed_time() - t0);
            fflush(stdout);
        }
    }

    // T3.3 imported phase: PALA price weights before any route exists.
    // Fast timer on the placement-estimate snapshot (calibrated to its own
    // slacks), loss L = TNS + wns_weight * LSE in ps (T2.1 with T_clk = 1),
    // backpropagated to net arcs (sink weights) and to the driving cell arcs
    // (load slope, the R_eff * W_tot term).  Presplit HBT pairs follow the
    // merged convention: the lower subnet's HBT sink carries the estimated
    // upper load, and the upper subnet is driven through the bond.
    // Only the top `fraction` of active nets by estimated weighted RC delay
    // keep their price (T4.1: critical connections); the rest route exactly
    // as without timing.
    void keepCriticalFraction(double fraction) {
        td::PalaTimingConfig &cfg = td::palaTiming();
        if (!(fraction < 1.0)) return;
        std::vector<std::pair<double, int>> score;
        for (int net = 0; net < (int)cfg.nets.size(); ++net) {
            const td::PalaNetWeights &w = cfg.nets[net];
            if (!w.active) continue;
            const int die = td::palaDie(w.driver[0]);
            int x0 = w.driver[1], x1 = x0, y0 = w.driver[2], y1 = y0;
            double weight = 0.0, cap = 0.0;
            for (std::size_t s = 0; s < w.sinks.size(); ++s) {
                weight += w.sink_weight[s];
                cap += w.sink_cap_ff[s];
                x0 = std::min(x0, w.sinks[s][1]); x1 = std::max(x1, w.sinks[s][1]);
                y0 = std::min(y0, w.sinks[s][2]); y1 = std::max(y1, w.sinks[s][2]);
            }
            const double hpwl = td::palaEdgeLengthUm(cfg, x0, y0, x1, y1);
            const double wire_c = cfg.die_c_est[die] * hpwl;
            const double value =
                1e-3 * weight * cfg.die_r_est[die] * hpwl * (cap + wire_c / 2.0) +
                w.reff_wtot * wire_c;
            score.push_back({value, net});
        }
        std::sort(score.rbegin(), score.rend());
        const std::size_t keep = static_cast<std::size_t>(
            std::ceil(std::max(0.0, fraction) * score.size()));
        for (std::size_t i = keep; i < score.size(); ++i)
            cfg.nets[score[i].second].active = false;
        if (LOG) {
            printf("    [td-pala] critical_fraction=%.3f kept=%zu of %zu threshold_ps=%.2f\n",
                   fraction, std::min(keep, score.size()), score.size(),
                   keep > 0 && keep <= score.size() ? score[keep - 1].first : 0.0);
            fflush(stdout);
        }
    }

    void setPalaTopFraction(double fraction) { pala_top_frac_ = fraction; }
    void setPalaMaxFanout(int fanout) { pala_max_fanout_ = fanout; }
    void setPalaTrunkFanout(int fanout) { pala_trunk_fanout_ = fanout; }

    bool preparePala(double gamma, double wns_weight) {
        td::PalaTimingConfig &cfg = td::palaTiming();
        cfg.enabled = false;
        cfg.physical_endpoint_delta = {};
        if (!configured_ || !buildTechnology()) return false;
        const double t0 = elapsed_time();
        FastTimer timer;
        timer.build(imported_.pins, imported_.arcs);
        if (timer.arcCount() != (int)imported_.arcs.size()) {
            if (LOG) printf("    [td-pala] timer dropped %zu of %zu imported arcs (cycle %d, into startpoint %d)\n",
                            imported_.arcs.size() - timer.arcCount(), imported_.arcs.size(),
                            timer.stats().dropped_cycle, timer.stats().dropped_into_startpoint);
            keepTimerArcs(timer, imported_);
        }
        timer.setFastDelays(imported_.arc_reference_delay_ps);
        timer.calibrate();
        // U2 (V2_MATH_MODELS U.11): with MYGR_UNIFIED_COST the price comes
        // from the score instead of hand-set knobs.  Loss = TNS + alpha*WNS,
        // alpha = (W_wns/|WNS|)/(W_tns/|TNS|) = 0.8|TNS|/|WNS|; one ps of loss
        // is worth 1/rho um of wire with rho = 0.4|TNS|/WL (E26), so
        // gamma = (PALA cost of 1 um) / rho.
        const auto& common = f3dgr::routing_objective::config();
        if (common.enabled) {
            wns_weight = common.wns_weight;
            gamma = common.pala_cost_per_um * common.timing_um_per_ps;
        }
        pala_loss_.period_ps = 1.0;
        pala_loss_.wns_weight = wns_weight;
        pala_loss_.wns_temperature_ps =
            0.05 * (imported_.period_ps > 0.0 ? imported_.period_ps : 1000.0);
        // Initialization remains the common control. Smooth route-bound
        // sensitivities start after a complete physical incumbent exists.
        pala_loss_.fanin_temperature_ps = 0.0;
        std::vector<double> grad;
        const double loss_ps = importedBackprop(timer, pala_loss_, grad, common.enabled);
        if (place_split_ && common.enabled) {   // data W that the plain walk would send up RN/SN -> Q into the reset net
            std::vector<double> plain;
            timer.backprop(pala_loss_, plain, &place_data_, 1);
            const std::vector<char> blocked = timer.cellArcsFrom(place_async_pin_);
            double leak = 0.0;
            long long arcs = 0;
            for (std::size_t a = 0; a < blocked.size() && a < plain.size(); ++a)
                if (blocked[a]) { leak += plain[a]; ++arcs; }
            printf("    [place-data] async_to_q_arcs=%lld data_w_blocked=%.2f\n", arcs, leak);
        }
        configurePalaTech(gamma);
        cfg.nets.assign(nets_.size(), td::PalaNetWeights{});
        fillPalaWeights(imported_, grad, false);
        pala_trunk_logged_ = true;
        if (LOG && pala_trunk_fanout_ > 0)
            printf("    [td-pala] trunk_only nets=%d (sinks > %d)\n",
                   pala_trunk_nets_, pala_trunk_fanout_);
        keepCriticalFraction(pala_top_frac_);
        cfg.enabled = true;
        cfg.refresh_prices = [this]() { refreshRoutingPrices(); };
        const char* physical_candidate = std::getenv("MYGR_SHARED_PHYSICAL_CANDIDATE");
        if (physical_candidate && std::atoi(physical_candidate) != 0)
            cfg.physical_endpoint_delta = [this](int net,
                    const std::vector<std::pair<int,int>>& before,
                    const std::vector<std::pair<int,int>>& after) {
                return physicalEndpointDeltaPs(net, before, after);
            };
        if (f3dgr::routing_objective::config().enabled)
            cfg.route_loss_ps = [this](int net, const std::vector<std::pair<int,int>>& pairs, bool access) {
                return routeLossPs(net,pairs,access);
            };
        if (f3dgr::routing_objective::config().enabled)
            cfg.maze_delta_loss = [this](int net, const std::vector<std::pair<int,int>>& before,
                                        const std::vector<std::pair<int,int>>& after) {
                return mazeDeltaLossPs(net,before,after);
            };
        reportPalaWeights("imported", loss_ps, timer, elapsed_time() - t0);
        probeCrit("import");
        return true;
    }

    // v1 T7.1: clock flag per db net from the imported snapshot (empty when
    // the owner is not configured), and the layer RC table that the trunk
    // layer choice needs even when PALA pricing is off.
    std::vector<char> clockNets() const {
        std::vector<char> clock;
        if (!configured_) return clock;
        clock.assign(imported_.nets.size(), 0);
        for (std::size_t n = 0; n < imported_.nets.size(); ++n)
            clock[n] = imported_.nets[n].clock ? 1 : 0;
        return clock;
    }
    // Reference slack of a db net's driver pin in the imported snapshot
    // (kTimingInf when unknown).
    double driverSlackPs(int db_net) const {
        if (!configured_ || db_net < 0 ||
            db_net >= static_cast<int>(imported_.nets.size()))
            return kTimingInf;
        const NetTimingMap &map = imported_.nets[db_net];
        if (map.driver_terminal < 0 ||
            map.driver_terminal >= static_cast<int>(map.terminal_pin.size()))
            return kTimingInf;
        const int pin = map.terminal_pin[map.driver_terminal];
        return pin >= 0 && pin < static_cast<int>(imported_.pins.size())
                   ? imported_.pins[pin].ref_slack_ps
                   : kTimingInf;
    }
    // Driver slack from the latest STA refresh (snapshot_), else imported.
    double refreshedDriverSlackPs(int db_net) const {
        const TimingSnapshot &sn = snapshot_.valid ? snapshot_ : imported_;
        if (!configured_ || db_net < 0 || db_net >= static_cast<int>(sn.nets.size())) return kTimingInf;
        const NetTimingMap &map = sn.nets[db_net];
        if (map.driver_terminal < 0 || map.driver_terminal >= static_cast<int>(map.terminal_pin.size())) return kTimingInf;
        const int pin = map.terminal_pin[map.driver_terminal];
        return pin >= 0 && pin < static_cast<int>(sn.pins.size()) ? sn.pins[pin].ref_slack_ps : kTimingInf;
    }
    // Native guide repair consumes the worst refreshed driver-slack targets.
    // Keep the historical numeric precision without serializing a plan file.
    guide::Plan guideKeepPlan(const std::vector<std::string>& net_names, int topn, int min_terms) const {
        const char* passive_guide = std::getenv("MYGR_PASSIVE_GUIDE_FLOW");
        if (passive_guide && std::atoi(passive_guide) != 0)
            return passiveGuideKeepPlan(net_names,topn,min_terms);
        guide::Plan plan;
        const TimingSnapshot &sn = snapshot_.valid ? snapshot_ : imported_;
        // MYGR_GREPAIR_KEEP_DATA=1 (default off, RC-7): rank and rows use slack to data endpoints only, so the reset tree and any recovery path
        // rank nothing. Sinks with no data path get 1e9 (tools_guide_plan_offline.py NOSLACK): keep the cap, no gain is counted there.
        const char* keep_data = std::getenv("MYGR_GREPAIR_KEEP_DATA");
        const bool data_only = keep_data != nullptr && std::atoi(keep_data) != 0;
        std::vector<double> data_slack;
        if (data_only) {
            TimingSnapshot kept = sn;        // keepTimerArcs trims the snapshot's arc lists to the timer's; this method is const
            FastTimer timer;
            timer.build(kept.pins, kept.arcs);
            keepTimerArcs(timer, kept);
            timer.setFastDelays(kept.arc_reference_delay_ps);
            timer.calibrate();
            timer.propagate();
            const std::vector<double> req = timer.requiredOver(endpointRoles(sn).data);
            data_slack.resize(req.size());
            for (std::size_t v = 0; v < req.size(); ++v) {
                const double arr = timer.arrival(static_cast<int>(v));
                data_slack[v] = std::isfinite(req[v]) && std::isfinite(arr) ? req[v] - arr : kTimingInf;
            }
        }
        const auto netSlack = [&](int n) {
            if (!data_only) return refreshedDriverSlackPs(n);
            const NetTimingMap &map = sn.nets[n];
            if (map.driver_terminal < 0 || map.driver_terminal >= static_cast<int>(map.terminal_pin.size())) return kTimingInf;
            const int pin = map.terminal_pin[map.driver_terminal];
            return pin >= 0 && pin < static_cast<int>(data_slack.size()) ? data_slack[pin] : kTimingInf;
        };
        std::vector<std::pair<double, int>> order;
        for (int n = 0; n < static_cast<int>(sn.nets.size()) && n < static_cast<int>(net_names.size()); ++n) {
            if (sn.nets[n].clock || static_cast<int>(sn.nets[n].terminal_pin.size()) < min_terms) continue;
            const double sl = netSlack(n);
            if (std::isfinite(sl) && sl < 0.0) order.push_back({sl, n});
        }
        std::stable_sort(order.begin(), order.end());
        if (static_cast<int>(order.size()) > topn) order.resize(std::max(0, topn));
        const DrtGuideRc rc = modelIRc();  // metal3 = H, metal2 = V; flat per direction (U3)
        if (rc.r_ohm_per_um.size() > 6)
            plan.rc = {rc.r_ohm_per_um[6], rc.r_ohm_per_um[4], rc.c_ff_per_um[6], rc.c_ff_per_um[4], rc.via_r_ohm};
        for (const auto& [sl, n] : order) {
            guide::Target target;
            target.name = net_names[n];
            for (int pin : sn.nets[n].terminal_pin) {
                if (pin < 0 || pin >= static_cast<int>(sn.pins.size()) || !std::isfinite(sn.pins[pin].ref_slack_ps)) continue;
                const double cap = pin < static_cast<int>(sn.pin_cap_ff.size()) ? sn.pin_cap_ff[pin] : 0.0;
                const double row_slack = !data_only ? sn.pins[pin].ref_slack_ps : std::isfinite(data_slack[pin]) ? data_slack[pin] : 1e9;
                target.pins.push_back({sn.pins[pin].name, row_slack, cap});
            }
            plan.targets.push_back(std::move(target));
        }
        auto quantize = [](double value, const char* format) {
            char text[64]; std::snprintf(text, sizeof(text), format, value);
            return std::strtod(text, nullptr);
        };
        for (double& value : plan.rc) value = quantize(value, "%.6f");
        for (auto& target : plan.targets) for (auto& pin : target.pins) {
            pin.slack_ps = quantize(pin.slack_ps, "%.3f");
            pin.capacitance_ff = quantize(pin.capacitance_ff, "%.4f");
        }
        return plan;
    }
    guide::Plan passiveGuideKeepPlan(const std::vector<std::string>& net_names,
                                     int topn, int min_terms) const {
        if (!configured_ || !bound_ || !snapshot_.valid || !snapshot_.passive_hbt)
            throw std::runtime_error("passive guide plan requires bound passive reference timing");
        const auto& sn = snapshot_;
        guide::Plan plan; plan.passive_hbt = true;
        const DrtGuideRc rc = modelIRc();
        if (rc.r_ohm_per_um.size() > 6)
            plan.rc = {rc.r_ohm_per_um[6],rc.r_ohm_per_um[4],rc.c_ff_per_um[6],rc.c_ff_per_um[4],rc.via_r_ohm};
        std::vector<double> grad;
        // Guide repair accounts for all constrained endpoint roles, including
        // recovery. This does not modify the routing stage's configured masks.
        routeBackprop(grad,true);
        // backprop normalizes the loss by the period. Remove that common
        // positive scale so guide weights are dimensionless and J is in ps.
        const double gradient_scale=pala_loss_.period_ps>0?pala_loss_.period_ps:1.0;
        std::vector<double> pin_weight(sn.pins.size(),0.0),source_price(sn.nets.size(),0.0);
        for (int a=0; a<int(sn.arcs.size()) && a<int(grad.size()); ++a) {
            const auto& arc=sn.arcs[a];
            if (arc.kind==ArcKind::Net && arc.to>=0 && arc.to<int(pin_weight.size()))
                pin_weight[arc.to]+=gradient_scale*grad[a];
            else if (arc.kind==ArcKind::Cell && arc.net>=0 && arc.net<int(source_price.size()))
                source_price[arc.net]+=gradient_scale*grad[a]*arc.load_slope_ps_per_ff;
        }
        std::vector<std::pair<double,int>> order;
        for (int n=0; n<int(sn.nets.size()) && n<int(net_names.size()); ++n) {
            const auto* component=passiveComponent(n);
            if (component && n!=component->source_net) continue;
            if (sn.nets[n].clock) continue;
            int terms=0;
            auto count=[&](int member) {
                for (int p:sn.nets[member].terminal_pin) terms+=p>=0;
            };
            if(component) for(int member:component->members) count(member); else count(n);
            const double slack=refreshedDriverSlackPs(n);
            if (terms>=min_terms && std::isfinite(slack) && slack<0) order.push_back({slack,n});
        }
        std::stable_sort(order.begin(),order.end());
        if (int(order.size())>topn) order.resize(std::max(0,topn));
        const char* diagnostic_env=std::getenv("MYGR_GUIDE_ENDPOINT_DIAG");
        const char* endpoint_cost_env=std::getenv("MYGR_GUIDE_ENDPOINT_COST");
        const bool diagnostic=(diagnostic_env && std::atoi(diagnostic_env)!=0) ||
            (endpoint_cost_env && std::atoi(endpoint_cost_env)!=0);
        const char* adaptive_env=std::getenv("MYGR_GUIDE_ADAPTIVE_TRUNK");
        const bool adaptive_trunk=adaptive_env && std::atoi(adaptive_env)!=0;
        const char* layer_env=std::getenv("MYGR_GUIDE_SHARED_LAYER_CANDIDATE");
        const bool adaptive_layer=layer_env && std::atoi(layer_env)!=0;
        std::shared_ptr<FastTimer> probe_timer;
        for (const auto& [slack,n]:order) {
            (void)slack;
            guide::Target target;
            target.name=net_names[n]; target.source_price_ps_per_ff=source_price[n];
            const auto& map=sn.nets[n];
            const int source=map.terminal_pin.at(map.driver_terminal);
            if (source<0) throw std::runtime_error("passive guide plan has no real source");
            target.source_pin=sn.pins[source].name;
            const auto* component=passiveComponent(n);
            const std::vector<int> members=component?component->members:std::vector<int>{n};
            std::set<int> seen;
            guide::CandidateFeatures features(guide::sharedBranchGroupEnabled());
            for (int member:members) {
                target.members.push_back(net_names.at(member));
                for (int p:sn.nets[member].terminal_pin) {
                    if(p<0 || !seen.insert(p).second) continue; // HBTs are internal electrical nodes.
                    // Unconstrained terminals still contribute their Liberty C.
                    target.pins.push_back({sn.pins[p].name,sn.pins[p].ref_slack_ps,
                                          sn.pin_cap_ff.at(p),p==source?0.0:pin_weight[p]});
                    if(adaptive_trunk || adaptive_layer) features.add(sn.pins[p].name,p==source,
                        sn.pins[p].endpoint && std::isfinite(sn.pins[p].ref_slack_ps) &&
                        std::abs(sn.pins[p].ref_slack_ps)<kTimingInf/2,pin_weight[p]);
                }
            }
            const bool recovery_trunk=adaptive_trunk && features.recoveryTrunk();
            const bool shared_layer=adaptive_layer && features.sharedData();
            if(diagnostic || recovery_trunk || shared_layer) {
                if(component) target.endpoint_probe_reason="mandatory_component";
                else {
                    std::vector<int> terminals(map.terminal_pin.size());
                    std::iota(terminals.begin(),terminals.end(),0);
                    CalibratedTreeAnchor anchor;
                    const char* reason="none";
                    if(groupedEndpointAnchor(n,terminals,anchor,reason)) {
                        std::vector<std::string> names;
                        for(int p:map.terminal_pin) names.push_back(sn.pins.at(p).name);
                        if(!probe_timer) probe_timer=std::make_shared<FastTimer>(timer_);
                        target.endpoint_probe=makeGuideEndpointProbe(anchor,names,
                            map.driver_terminal,probe_timer,pala_loss_);
                        if(recovery_trunk)
                            target.endpoint_probe_reason="adaptive_recovery_trunk";
                        else if(shared_layer)
                            target.endpoint_probe_reason="adaptive_shared_layer";
                    } else target.endpoint_probe_reason=reason;
                }
            }
            if(recovery_trunk) std::printf("    [guide-candidate-policy] net=%s loads=%zu recovery_endpoints=%zu candidates=existing_trunk reference_ready=%d reason=%s\n",
                target.name.c_str(),features.loads,features.constrained_recovery,
                int(bool(target.endpoint_probe)),target.endpoint_probe_reason.c_str());
            if(shared_layer) std::printf("    [guide-candidate-policy] net=%s loads=%zu endpoint_weight=%.6g max_branch_weight=%.6g branch_group_weight=%.6g candidates=shared_layer_pair reference_ready=%d reason=%s\n",
                target.name.c_str(),features.loads,features.endpoint_weight,features.max_branch_weight,
                features.branchGroupWeight(),
                int(bool(target.endpoint_probe)),target.endpoint_probe_reason.c_str());
            plan.targets.push_back(std::move(target));
        }
        return plan;
    }
    int writeGuideKeepPlan(const char* path, const std::vector<std::string>& net_names, int topn, int min_terms) const {
        const auto plan = guideKeepPlan(net_names, topn, min_terms);
        if (plan.passive_hbt)
            throw std::runtime_error("passive guide plan requires the typed native interface; legacy TSV loses component/gradient data");
        FILE* f = std::fopen(path, "w");
        if (f == nullptr) return -1;
        std::fprintf(f, "#RC %.6f %.6f %.6f %.6f %.6f\n", plan.rc[0],plan.rc[1],plan.rc[2],plan.rc[3],plan.rc[4]);
        int rows = 0;
        for (const auto& target : plan.targets) for (const auto& pin : target.pins) {
            std::fprintf(f, "%s\t%s\t%.3f\t%.4f\n", target.name.c_str(),pin.name.c_str(),pin.slack_ps,pin.capacitance_ff);
            ++rows;
        }
        std::fclose(f);
        return rows;
    }
    double lastWnsPs() const { return snapshot_.wns_ps; }
    double lastTnsPs() const { return snapshot_.tns_ps; }
    // Arch E2 repair guard: reference slack of one problem terminal of a net
    // (imported snapshot, like driverSlackPs); kTimingInf when unknown.
    double terminalSlackPs(int db_net, int terminal) const {
        const TimingSnapshot &sn = sta_pushed_ && snapshot_.valid ? snapshot_ : imported_;  // MYGR_STA_AFTER_L_PUSH: guard reads the refreshed slack
        if (!configured_ || db_net < 0 ||
            db_net >= static_cast<int>(sn.nets.size()))
            return kTimingInf;
        const NetTimingMap &map = sn.nets[db_net];
        if (terminal < 0 || terminal >= static_cast<int>(map.terminal_pin.size()))
            return kTimingInf;
        const int pin = map.terminal_pin[terminal];
        return pin >= 0 && pin < static_cast<int>(sn.pins.size())
                   ? sn.pins[pin].ref_slack_ps
                   : kTimingInf;
    }
    bool prepareTrunkTech(bool prepare_weights = false) {
        if (!configured_ || !buildTechnology()) return false;
        configurePalaTech(td::palaTiming().gamma);
        trunk_arc_weights_.clear();
        return !prepare_weights || prepareTrunkWeights();
    }

    // Initial STA derivatives, independent of route resources and geometry.
    // Both initialization and the existing local tree pass use this one
    // FastTimer calibration and backpropagation configuration.
    bool prepareTrunkWeights(bool initial_tree = false) {
        if (!configured_) return false;
        trunk_arc_weights_.clear();
        FastTimer timer;
        timer.build(imported_.pins, imported_.arcs);
        keepTimerArcs(timer, imported_);
        TimingSnapshot lin_snapshot;
        const bool lin = loadLinearization(lin_snapshot);
        if (lin) timer.build(lin_snapshot.pins, lin_snapshot.arcs);
        timer.setFastDelays(lin ? lin_snapshot.arc_reference_delay_ps
                                : imported_.arc_reference_delay_ps);
        timer.calibrate();
        // E36 changes only the linearization point: the score weights
        // keep the imported TNS / WNS.
        const double ref_tns = lin ? imported_.tns_ps : timer.tns();
        const double ref_wns = lin ? imported_.wns_ps : timer.wns();
        TimingLossConfig loss;
        loss.period_ps = 1.0;
        loss.wns_temperature_ps = 0.05 *
            (imported_.period_ps > 0.0 ? imported_.period_ps : 1000.0);
        // E26 (MYGR_SLT_SCORE=1): weigh WNS against TNS as the contest
        // score does (0.20 / |WNS| against 0.25 / |TNS| per ps), with this
        // design's reference TNS / WNS standing in for the baseline's, and
        // price a micron of wire in ps of TNS (0.10 / WL against
        // 0.25 / |TNS|) with WL ~ the sum of net HPWLs.
        score_rho_ps_per_um_ = 0.0;
        if (const char *score_env = std::getenv("MYGR_SLT_SCORE");
            score_env != nullptr && std::atoi(score_env) != 0 &&
            ref_tns < 0.0 && ref_wns < 0.0) {
            loss.wns_weight = 0.8 * std::fabs(ref_tns) / std::fabs(ref_wns);
            const double wl_um = initial_tree ? initial_reference_hpwl_um_ : totalHpwlUm();
            if (wl_um > 0.0) score_rho_ps_per_um_ = 0.4 * std::fabs(ref_tns) / wl_um;
            printf("    [timing-owner] score_weights tns_ps=%.1f wns_ps=%.1f wns_weight=%.4g "
                   "hpwl_um=%.0f wire_price_ps_per_um=%.4g\n",
                   ref_tns, ref_wns, loss.wns_weight, wl_um, score_rho_ps_per_um_);
            fflush(stdout);
        }
        // U6 (V2_MATH_MODELS U.17 C, EXPERIMENTS E34): the expected
        // official score under a proxy error N(mu, sigma^2) measured by
        // M1: TNS price Phi(z), WNS and fan-in softmax at the Gumbel
        // scale beta = sqrt(6)*sigma/pi.
        if (const char *sigma_env = std::getenv("MYGR_TD_SIGMA_PS");
            sigma_env != nullptr && std::atof(sigma_env) > 0.0) {
            const double sigma = std::atof(sigma_env);
            const char *mu_env = std::getenv("MYGR_TD_MU_PS");
            const double beta = std::sqrt(6.0) * sigma / 3.14159265358979323846;
            loss.tns_sigma_ps = sigma;
            loss.slack_offset_ps = mu_env != nullptr ? std::atof(mu_env) : 0.0;
            loss.wns_temperature_ps = beta;
            loss.fanin_temperature_ps = beta;
            printf("    [timing-owner] u6 sigma_ps=%.1f mu_ps=%.1f beta_ps=%.1f\n",
                   sigma, loss.slack_offset_ps, beta);
            fflush(stdout);
        }
        const char* unified_env = std::getenv("MYGR_UNIFIED_COST");
        const bool unified = initial_tree
            ? unified_env != nullptr && std::atoi(unified_env) != 0
            : f3dgr::routing_objective::config().enabled;
        if (unified) {
            loss.wns_weight = f3dgr::routing_objective::config().wns_weight;
            const double price = f3dgr::routing_objective::config().timing_um_per_ps;
            score_rho_ps_per_um_ = price > 0.0 ? 1.0 / price : 0.0;
        }
        importedBackprop(timer, loss, trunk_arc_weights_, unified && !lin);
        // Model G (MYGR_SLT_SLEW=1): a larger sink Elmore also slows the
        // sink's input slew and so every cell arc leaving the sink.  Per
        // pin, sum w_c * sigma_c over the cell arcs out of it.
        pin_slew_adjoint_.assign(imported_.pins.size(), 0.0);
        const char *slew_env = std::getenv("MYGR_SLT_SLEW");
        trunk_slew_ = slew_env != nullptr && std::atoi(slew_env) != 0;
        if (trunk_slew_ || ceffSlewExportEnabled() ||
            (initial_tree && initialCeffExportEnabled())) {
            for (int a = 0; a < (int)imported_.arcs.size() &&
                            a < (int)trunk_arc_weights_.size(); ++a) {
                const TimingArc &arc = imported_.arcs[a];
                if (arc.kind != ArcKind::Cell || arc.from < 0 ||
                    arc.from >= (int)pin_slew_adjoint_.size()) continue;
                pin_slew_adjoint_[arc.from] +=
                    trunk_arc_weights_[a] * std::max(0.0, arc.slew_slope);
            }
        }
        if (trunk_slew_) {
            std::vector<double> sigma;
            double net_weight = 0.0, slew_weight = 0.0;
            for (int a = 0; a < (int)imported_.arcs.size() &&
                            a < (int)trunk_arc_weights_.size(); ++a) {
                const TimingArc &arc = imported_.arcs[a];
                if (arc.kind == ArcKind::Cell) sigma.push_back(arc.slew_slope);
                else if (arc.to >= 0 && arc.to < (int)pin_slew_adjoint_.size()) {
                    net_weight += trunk_arc_weights_[a];
                    slew_weight += pin_slew_adjoint_[arc.to];
                }
            }
            std::sort(sigma.begin(), sigma.end());
            auto q = [&](double f) {
                return sigma.empty() ? 0.0 : sigma[std::min(sigma.size() - 1,
                    static_cast<std::size_t>(f * sigma.size()))];
            };
            printf("    [timing-owner] slew_weights cell_arcs=%zu sigma=(p50=%.3f,p90=%.3f,p99=%.3f,max=%.3f) "
                   "net_weight=%.4g slew_adjoint=%.4g (added weight before the dF/dE factor of model G.2)\n",
                   sigma.size(), q(0.5), q(0.9), q(0.99), sigma.empty() ? 0.0 : sigma.back(),
                   net_weight, slew_weight);
            fflush(stdout);
        }
        return true;
    }

    void refreshRoutingPrices() {
        if (bound_ && f3dgr::routing_objective::config().enabled) refreshCurrentWeights();
    }

    // MYGR_CRIT_REFRESH=<stage list> (default unset: returns before touching any state, so the run is bit-identical).
    // CoreFlow (01) cross-stage consistency: W/tc used by a stage must come from STA on the route the previous stage left.
    // Stages: grouped_p0 (after grouped pattern pass 0, serial), la (after the layer_assignment_checkpoint bind; the
    // bind is already fresh), maze (after each physical Maze round; never reached under timing3d), guide (10-26: after the post-LA
    // route edits - loop break, sharing commits, calibration audit - and immediately before the guide refinement reads the
    // weights, app.cpp 'guide_started'; the one stage after the physical route exists whose consumer runs in the timing3d flow).
    // Equation: tc_n = W_n / max_m W_m, W_n = sum_s sink_weight (ps loss / ps Elmore, the key of the dens/posla orders and
    // of J's timing term).  Fix of the F120 no-op: when the route epoch moved since the last bind, re-run the STA first
    // (bind -> incremental reference STA, 0.8-3.1 s on bp_be from [sta-incr] lines), THEN re-run the adjoint; before, the
    // adjoint was re-run on an unchanged timer.  Consumers of the refreshed table: grouped dens/posla/detour orders and
    // J evaluate (cfg.nets sink_weight, grouped_route.hpp), mlsSplitPlan, keepCriticalFraction (top-N), and, when
    // routing_objective is on, refreshMazeRcPrices (maze_rc_price read by every later Maze search).
    // stage "p0" (MYGR_CRIT_REFRESH=p0, default off): p0_pairs = per db net route-layer IDX pairs of the grouped pass-0 trees
    // (grouped_route.hpp groupedRoutePairs); the owner is unbound there (no physical route yet), so bind() builds its RC trees from
    // these pairs instead of the route slots (buildTree), runs the incremental reference STA + adjoint, and then restores the unbound state.
    int critRefresh(const char* stage, const std::vector<std::vector<std::pair<int, int>>>* p0_pairs = nullptr, bool force = false) {
        if (!force && !critRefreshWants(stage)) return -1;  // force: MYGR_STA_AFTER_L caller (staAfterL), default false = unchanged
        const bool from_pairs = p0_pairs != nullptr;
        if (!bound_ && !from_pairs) {   // switch set but nothing to refresh: say so (before, this returned silently => MECH_ABSENT, t5crm)
            ++crit_refresh_skipped_;
            printf("    [crit-refresh] stage=%s status=skipped reason=not_bound refreshes=%d skipped=%d\n", stage, crit_refresh_count_, crit_refresh_skipped_);
            fflush(stdout);
            return -1;
        }
        auto& cfg = td::palaTiming();
        const double t0 = elapsed_time();
        std::vector<double> before_w;
        before_w.reserve(cfg.nets.size());
        double before_max = 0.0;
        for (const auto& n : cfg.nets) {
            double w = 0.0;
            for (double x : n.sink_weight) w += x;
            before_w.push_back(w);
            before_max = std::max(before_max, w);
        }
        int rebound = 0;
        const bool was_bound = bound_;
        const std::string was_label = last_bound_label_;
        const auto was_epoch = reference_epoch_;
        if (from_pairs || graph::canonical_route_graph_cpu.epoch != reference_epoch_) {
            const std::string label = std::string("crit_refresh_") + stage;
            p0_pairs_ = p0_pairs;
            const bool bound_ok = bind(label.c_str());
            p0_pairs_ = nullptr;
            if (!bound_ok) {
                ++crit_refresh_skipped_;
                printf("    [crit-refresh] stage=%s status=skipped reason=bind_failed refreshes=%d skipped=%d\n", stage, crit_refresh_count_, crit_refresh_skipped_);
                fflush(stdout);
                return -1;
            }
            rebound = 1;
        }
        refreshCurrentWeights(from_pairs && staPushEnabled() && staElectricalRefreshEnabled());
        double after_max = 0.0;
        std::vector<double> after_w(cfg.nets.size(), 0.0);
        for (std::size_t i = 0; i < cfg.nets.size(); ++i) {
            for (double x : cfg.nets[i].sink_weight) after_w[i] += x;
            after_max = std::max(after_max, after_w[i]);
        }
        int changed = 0, changed_tc = 0;
        for (std::size_t i = 0; i < before_w.size() && i < after_w.size(); ++i) {
            if (before_w[i] != after_w[i]) ++changed;
            const double tb = before_max > 0.0 ? before_w[i] / before_max : 0.0;
            const double ta = after_max > 0.0 ? after_w[i] / after_max : 0.0;
            if (std::fabs(tb - ta) > 1e-9) ++changed_tc;
        }
        ++crit_refresh_count_;
        crit_refresh_changed_tc_ += changed_tc;
        // consumers = weight readers reached by this refresh: PALA/grouped W table + mlsSplit/top-N always, maze prices if J on.
        crit_refresh_consumers_ += 1 + (f3dgr::routing_objective::config().enabled ? 1 : 0);
        printf("    [crit-refresh] stage=%s rebound=%d nets_reweighted=%d seconds=%.3f\n", stage, rebound, changed, elapsed_time() - t0);
        if (from_pairs) {
            printf("    [crit-refresh] stage=%s rebound=%d nets_changed_tc=%d consumers=%d seconds=%.3f trees_ok=%d trees_failed=%d\n", stage, rebound, changed_tc,
                   1 + (f3dgr::routing_objective::config().enabled ? 1 : 0), elapsed_time() - t0, trees_ok_, trees_failed_);
            if (staTreefixEnabled()) printTreefix(stage);
            // The calibrated graph and RC images remain valid for a read-only
            // grouped candidate trial. They do not authorize a physical-route
            // reference gate before physical layer assignment exists.
            grouped_calibration_ready_ = timer_.calibrated() && snapshot_.valid;
            bound_ = was_bound; last_bound_label_ = was_label; reference_epoch_ = was_epoch;  // grouped-route timing is a one-shot read; LA binds on the real route
        }
        printf("    [crit-refresh] refreshes=%d nets_changed_tc=%lld consumers=%d skipped=%d\n",
               crit_refresh_count_, crit_refresh_changed_tc_, crit_refresh_consumers_, crit_refresh_skipped_);
        fflush(stdout);
        return changed;
    }
    // MYGR_STA_AFTER_L=1 (default off: never called, run bit-identical). Timing refresh on the routed L/Z geometry of the grouped
    // pattern pass (round 1) and, with MYGR_STA_AFTER_L_ROUNDS=N (default 1), after maze rip-up rounds 0..N-2 (rounds 2..N).
    // Same machinery as MYGR_CRIT_REFRESH=p0: bind() builds RC trees from the route-layer pairs (group RC per um, HBT RC),
    // incremental reference STA -> snapshot (wns_ps, tns_ps in ps), adjoint -> w_s (ps loss / ps Elmore, cfg.nets[].sink_weight),
    // then the owner returns to the unbound state.  B_e (sum of downstream w_s) and dE/dR_e = B_e (C_down + C_e/2) [ps/ohm],
    // dE/dC_e = R_d sum w_s + sum_anc R_a B_a + R_e B_e / 2 [ps/fF] are not stored: grouped evaluate() rebuilds them per net from the
    // refreshed w_s on its next call (Evaluation rc_prices / wire_price), so every later pattern/maze search reads the new sensitivities.
    // Critical set = active && sum_s w_s > 0.  Log: [sta-L] round= crit_nets= wns_ps= tns_ps= changed_crit=.
    static bool staAfterLEnabled() {
        static const bool on = [] { const char* e = std::getenv("MYGR_STA_AFTER_L"); return e && std::atoi(e) != 0; }();
        return on;
    }
    static int staAfterLRounds() {
        static const int n = [] { const char* e = std::getenv("MYGR_STA_AFTER_L_ROUNDS"); return e ? std::max(1, std::atoi(e)) : 1; }();
        return n;
    }
    // MYGR_STA_AFTER_L_DATA=1 (default off; implies _PUSH): the refresh splits the loss by endpoint role (notes/investigate/change3_cost_1030.md).
    static bool staDataEnabled() {
        static const bool on = [] { const char* e = std::getenv("MYGR_STA_AFTER_L_DATA"); return staAfterLEnabled() && e && std::atoi(e) != 0; }();
        return on;
    }
    // MYGR_STA_AFTER_L_PUSH=1 (default off): without it the refreshed w_s reach cfg.nets only, and evaluate() of every logical unit
    // (bp_fe units=27598, ariane136 148600) reads initial_tree_inputs_, printed inputs=frozen_initial.
    // MYGR_STA_REFRESH_ELECTRICAL=1 replaces the legacy scalar source update
    // with a complete bundle from this same routed reference STA.
    static bool staPushEnabled() {
        static const bool on = [] { const char* e = std::getenv("MYGR_STA_AFTER_L_PUSH"); return staDataEnabled() || (staAfterLEnabled() && e && std::atoi(e) != 0); }();
        return on;
    }
    static bool staElectricalRefreshEnabled() {
        static const bool on = [] {
            const char* e = std::getenv("MYGR_STA_REFRESH_ELECTRICAL");
            return e && std::atoi(e) != 0;
        }();
        return on;
    }
    // MYGR_STA_AFTER_L_TREEFIX=1 (default off): every grouped-pairs bind (stage p0, sta_after_l, sta_repeat) gets a connected RC tree.
    // groupedRoutePairs appends, after a {-1,-1} marker, one via stack per tree junction (R = sum via_r_ohm[l], C = sum via_c_ff[l],
    // real per-cut values, ohm and fF); pins reach the routed layers past their input stubs; a net still failing gets a pin MST on the
    // die's lowest H and V layers, one column stack across the bond where the MST changes die. [sta-treefix] prints raw (old path) and linked status per net. notes/investigate/inv-10301010-51_sta_after_l_fix.md.
    static bool staTreefixEnabled() {
        static const bool on = [] { const char* e = std::getenv("MYGR_STA_AFTER_L_TREEFIX"); return e && std::atoi(e) != 0; }();
        return on;
    }
    int staAfterL(int round, const std::vector<std::vector<std::pair<int, int>>>& pairs) {
        if (!staAfterLEnabled()) return -1;
        auto& cfg = td::palaTiming();
        auto critSet = [&cfg]() {
            std::vector<char> c(cfg.nets.size(), 0);
            for (std::size_t i = 0; i < cfg.nets.size(); ++i) {
                double w = 0.0;
                for (double x : cfg.nets[i].sink_weight) w += x;
                c[i] = cfg.nets[i].active && w > 0.0;
            }
            return c;
        };
        const std::vector<char> before = critSet();
        data_view_ = staDataEnabled();
        const int reweighted = critRefresh("sta_after_l", &pairs, true);
        data_view_ = false;
        if (reweighted >= 0 && staPushEnabled() && !staElectricalRefreshEnabled()) pushRefreshedWeights();
        const std::vector<char> after = critSet();
        int crit_nets = 0, changed = 0;
        for (std::size_t i = 0; i < after.size(); ++i) {
            crit_nets += after[i] ? 1 : 0;
            if (i >= before.size() || before[i] != after[i]) ++changed;
        }
        printf("    [sta-L] round=%d status=%s crit_nets=%d wns_ps=%.3f tns_ps=%.3f changed_crit=%d nets_reweighted=%d\n",
               round, reweighted >= 0 ? "ok" : "skipped", crit_nets, snapshot_.wns_ps, snapshot_.tns_ps, changed, reweighted);
        fflush(stdout);
        return reweighted;
    }
    int crit_refresh_count_ = 0, crit_refresh_consumers_ = 0, crit_refresh_skipped_ = 0;
    long long crit_refresh_changed_tc_ = 0;

    // Guide-stage consumers only (default off: never called, run bit-identical). They run after the post-route
    // reference was deferred (routing_flow.hpp deferReference(): timing3d mainline, 0 physical Maze rounds, no guide
    // refine, no diagnostics), so the owner was never bound: guideElectricalInput returned false on !bound_ and
    // palaConnectionModel on empty maze_price_pin_weights_. Bind on the final route, re-run the adjoint on it and rebuild
    // the per-net RC-tree prices (w_s per tree pin) that palaConnectionModel reads.
    bool bindForGuideStages(const char* label, bool reuse_unchanged_reference = false) {
        if (!configured_) return false;
        const bool reused = reuse_unchanged_reference && bound_ && !p0_pairs_ &&
            last_bound_label_ == "bind:layer_assignment_checkpoint" &&
            reference_epoch_ == graph::canonical_route_graph_cpu.epoch;
        if (!reused && !bind(label)) return false;
        if (reused)
            printf("    [guide-reference-reuse] consumer=%s source=%s epoch=%lld reference_calls_added=0\n",
                   label, last_bound_label_.c_str(), reference_epoch_);
        refreshCurrentWeights();  // gated inside (consistent_ || routing objective); calls refreshMazeRcPrices when objective on
        if (!f3dgr::routing_objective::config().enabled) refreshMazeRcPrices();
        return true;
    }
    bool bound() const { return bound_; }
    // Log counters (no state change): nets guideElectricalInput accepts (bound, active, RC tree built) and nets with
    // RC-tree prices for palaConnectionModel (non-empty maze_price_pin_weights_).
    int electricalOkNets() const {
        const auto& cfg = td::palaTiming();
        if (!bound_) return 0;
        int n = 0;
        for (int net = 0; net < static_cast<int>(nets_.size()) && net < static_cast<int>(cfg.nets.size()) &&
                          net < static_cast<int>(tree_ok_.size()); ++net)
            n += cfg.nets[net].active && tree_ok_[net] ? 1 : 0;
        return n;
    }
    int rcPricedNets() const {
        int n = 0;
        for (const auto& w : maze_price_pin_weights_) n += w.empty() ? 0 : 1;
        return n;
    }

    // Same calibrated electrical inputs for guide-candidate replay. Pins
    // retain db order and individual capacitances even when GCells coincide.
    bool guideElectricalInput(int net, RcTechnology& tech, std::vector<RcPin>& pins,
                              std::vector<double>& pin_weights, double& driver_price,
                              std::vector<int>* guide_pin_order = nullptr) const {
        const auto& cfg = td::palaTiming();
        if (!bound_ || net < 0 || net >= static_cast<int>(nets_.size()) ||
            net >= static_cast<int>(cfg.nets.size()) || !cfg.nets[net].active ||
            !tree_ok_[net]) return false;
        tech = tech_;
        const auto& input = nets_[net];
        // Input problem terminals retain GlobalRouter's dbNet ITerm order,
        // followed by BTerms; the internal db pin arrays move the driver first.
        if (guide_pin_order != nullptr) *guide_pin_order = input.problem_to_db;
        const auto& dbnet = db::nets[net];
        const auto& w = cfg.nets[net];
        pins.assign(dbnet.pin_access_groups.size(), {});
        pin_weights.assign(pins.size(), 0.0);
        for (int k = 0; k < static_cast<int>(pins.size()); ++k) {
            int at = k < static_cast<int>(dbnet.committed_pin_access.size())
                ? dbnet.committed_pin_access[k] : -1;
            if (at < 0 && k < static_cast<int>(dbnet.preferred_pin_access.size()))
                at = dbnet.preferred_pin_access[k];
            if (at < 0 && !dbnet.pin_access_groups[k].empty()) at = dbnet.pin_access_groups[k].front();
            if (at < 0) return false;
            pins[k].node = dbNode(at); pins[k].driver = k == 0;
            const int j = input.db_to_problem[k];
            const int pin = snapshot_.nets[net].terminal_pin[j];
            if (!pins[k].driver && pin >= 0) pins[k].cap_ff = snapshot_.pin_cap_ff[pin];
            if (j == input.hbt_terminal && net < static_cast<int>(extra_cap_ff_.size()))
                pins[k].cap_ff += extra_cap_ff_[net];
            if (imported_.passive_hbt && input.isHbtTerminal(j) && !pins[k].driver)
                for (std::size_t s=0;s<w.sink_terminal.size();++s)
                    if (w.sink_terminal[s]==j) pins[k].cap_ff = w.sink_cap_ff[s];
        }
        for (std::size_t i = 0; i < w.sink_terminal.size(); ++i) {
            const int j = w.sink_terminal[i];
            if (j >= 0 && j < static_cast<int>(input.problem_to_db.size())) {
                const int k = input.problem_to_db[j];
                if (k >= 0 && k < static_cast<int>(pin_weights.size())) pin_weights[k] += w.sink_weight[i];
            }
        }
        driver_price = w.reff_wtot + kPsPerOhmFf * w.q_root;
        return true;
    }

    // Replace every before tree together, then every after tree together in
    // one calibrated background. Recompute shared load/slew arcs only after
    // all trees are installed; independent single-net gains do not add across
    // a critical-path switch. The live native RC and timer remain unchanged.
    double guideEndpointLossDeltaPs(const std::vector<GuideRcReplacement>& changes) {
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        if (!bound_ || gate_pending_) return invalid;
        if (changes.empty()) return 0.0;
        std::set<int> nets, arcs;
        for (const auto& change : changes) {
            const int net = change.net;
            if (!netModelled(net) || net >= static_cast<int>(arcs_by_net_.size()) ||
                passiveComponent(net) ||
                lower_partner_[net] >= 0 || upper_partner_[net] >= 0 ||
                change.before == nullptr || change.after == nullptr ||
                change.before->pin_node.size() != trees_[net].pin_node.size() ||
                change.after->pin_node.size() != trees_[net].pin_node.size() ||
                !nets.insert(net).second) return invalid;
            for (int a : arcs_by_net_[net]) {
                arcs.insert(a);
                const auto& arc = snapshot_.arcs[a];
                if (arc.kind == ArcKind::Net && arc.to >= 0)
                    for (int c : cell_arcs_from_[arc.to]) arcs.insert(c);
            }
        }
        std::vector<RouteRcTree> saved;
        saved.reserve(changes.size());
        for (const auto& change : changes) saved.push_back(std::move(trees_[change.net]));
        const auto restore = [&] {
            for (std::size_t i=0;i<changes.size();++i)
                trees_[changes[i].net] = std::move(saved[i]);
        };
        std::vector<std::pair<int, double>> before_delays, after_delays;
        const auto collect = [&](bool after, auto& delays) {
            for (const auto& change : changes) {
                trees_[change.net] = after ? *change.after : *change.before;
                updateRcTiming(trees_[change.net]);
            }
            delays.reserve(arcs.size());
            for (int a : arcs) delays.push_back({a, arcDelayNow(a)});
        };
        try {
            collect(false, before_delays);
            collect(true, after_delays);
        } catch (...) {
            restore();
            throw;
        }
        restore();
        return timer_.counterfactualLossDelta(before_delays, after_delays, pala_loss_);
    }

    double guideEndpointLossDeltaPs(int net, const RouteRcTree& before,
                                   const RouteRcTree& after) {
        return guideEndpointLossDeltaPs({GuideRcReplacement{net, &before, &after}});
    }

    // Shared anchor construction for routing candidates and frozen guide probes.
    bool groupedEndpointAnchor(int net,const std::vector<int>& terminals,
            CalibratedTreeAnchor& anchor,const char*& reason) const {
        const auto fail=[&](const char* why) {reason=why;return false;};
        if((!bound_ && !grouped_calibration_ready_) || !timer_.calibrated() ||
           gate_pending_ || !netModelled(net)) return fail("unbound");
        if((data_view_ || place_split_) && finite_tree_has_blocked_arc_)
            return fail("split_async_graph");
        if(passiveComponent(net) || lower_partner_.at(net)>=0 || upper_partner_.at(net)>=0)
            return fail("mandatory_component");
        if(net>=int(initial_tree_inputs_.size()) || !initial_tree_inputs_[net].driver_ceff)
            return fail("source_mode");
        const auto& map=snapshot_.nets.at(net);
        const auto& input=nets_.at(net);
        if(terminals.size()!=map.terminal_pin.size()) return fail("pin_count");
        std::vector<int> candidate_pin(terminals.size(),-1);
        for(int p=0;p<int(terminals.size());++p) {
            const int t=terminals[p];
            if(t<0 || t>=int(candidate_pin.size()) || candidate_pin[t]>=0) return fail("pin_identity");
            candidate_pin[t]=p;
        }
        if(map.driver_terminal<0 || map.driver_terminal>=int(map.terminal_pin.size()))
            return fail("driver_identity");
        const int driver=map.terminal_pin[map.driver_terminal];
        if(driver<0) return fail("driver_identity");
        const auto& driver_pin=snapshot_.pins.at(driver);
        anchor={};
        anchor.models=&initial_tree_inputs_[net].driver_arcs;
        const auto reference=ceff::driverCost(trees_.at(net),*anchor.models,0,
            ceff::referenceDominatedRfEnabled(),&anchor.source_delay_ps);
        if(!reference.valid) return fail("reference_ceff");
        anchor.source_slew_ps=reference.output_slew_ps;
        anchor.reference_source_slew_ps=driver_pin.ref_slew_ps;
        anchor.thresholds={driver_pin.slew_lower,driver_pin.slew_upper,driver_pin.slew_derate};
        if(!(driver_pin.ref_slew_ps>0) || !std::isfinite(driver_pin.ref_slew_ps))
            return fail("reference_source_slew");
        std::set<int> touched;
        for(int a:arcs_by_net_.at(net)) {
            const auto& arc=snapshot_.arcs[a];
            if(arc.kind==ArcKind::Cell && arc.to==driver) {
                anchor.source_arcs.push_back({a,calibration_fast_delay_.at(a)});
                touched.insert(a);
            }
        }
        if(anchor.source_arcs.size()!=anchor.models->size()) return fail("source_arc_identity");
        for(int a:arcs_by_net_.at(net)) {
            const auto& arc=snapshot_.arcs[a];
            if(arc.kind!=ArcKind::Net) continue;
            if(arc.from!=driver || arc.sink<0 || arc.sink>=int(candidate_pin.size()) || arc.to<0)
                return fail("sink_arc_identity");
            const auto& sink=snapshot_.pins.at(arc.to);
            if(!(sink.ref_slew_ps>0) || !std::isfinite(sink.ref_slew_ps))
                return fail("reference_sink_slew");
            CalibratedTreeSinkArc response;
            response.arc=a;response.pin=candidate_pin[arc.sink];
            response.raw_delay_ps=calibration_fast_delay_.at(a);
            response.elmore_ps=pinElmorePs(trees_[net],input.problem_to_db.at(arc.sink));
            response.reference_slew_ps=sink.ref_slew_ps;
            response.scale=slewThresholdScale(driver_pin,sink);
            if(!(response.scale>0) || !std::isfinite(response.scale)) return fail("slew_scale");
            response.tau_ps=ramp_pole::tauForSinkSlew(driver_pin.ref_slew_ps,
                sink.ref_slew_ps/response.scale,anchor.thresholds);
            if(!touched.insert(a).second) return fail("duplicate_arc");
            for(int c:cell_arcs_from_.at(arc.to)) {
                if(!touched.insert(c).second) return fail("duplicate_arc");
                const auto& cell=snapshot_.arcs[c];
                double base=snapshot_.arc_reference_delay_ps[c];
                if(cell.net>=0 && netModelled(cell.net))
                    base+=cell.load_slope_ps_per_ff*(loadFf(cell.net)-calibration_load_ff_.at(cell.net));
                response.cells.push_back({c,base,std::max(0.,cell.slew_slope)});
            }
            anchor.sinks.push_back(std::move(response));
        }
        reason="none";
        return true;
    }

    // A serial, finite candidate comparison on the current calibrated graph.
    // Complete single-original-net RC may include optional cross-die sharing.
    // Mandatory multi-net components and split asynchronous timing walks keep
    // their existing objective until their graph mapping is supported here.
    const FastTimer& frozenGroupedEndpointTimer() const { return timer_; }
    double groupedEndpointLossDeltaPs(int net,const RouteRcTree& before,
            const RouteRcTree& after,const std::vector<int>& terminals,const char*& reason,
            FastTimer* worker_timer=nullptr,CalibratedTreeBaseline* baseline=nullptr,
            FrozenEndpointAnchor* frozen_anchor=nullptr,
            const CalibratedTreeDriverImage* before_driver=nullptr,
            const CalibratedTreeDriverImage* after_driver=nullptr) {
        const auto fail=[&](const char* why) {
            reason=why;return std::numeric_limits<double>::quiet_NaN();
        };
        // Only ScopedGroupedEndpointComparison owns this baseline: a single
        // old tree/net in one local candidate transaction, with no intervening
        // route commit, timing refresh or calibration. Timer trials roll back.
        if(baseline && baseline->ready()) {
            const auto right=baseline->candidate(after,after_driver);
            if(!right.valid) return fail("candidate_response");
            reason="none";
            return (worker_timer?*worker_timer:timer_).counterfactualLossDelta(
                baseline->delays(),right.delays,pala_loss_);
        }
        if(before.pin_node.size()!=terminals.size() || after.pin_node.size()!=terminals.size())
            return fail("pin_count");
        CalibratedTreeAnchor local_anchor;
        const CalibratedTreeAnchor* anchor=&local_anchor;
        if(frozen_anchor) {
            anchor=frozen_anchor->get(net,terminals,[&](auto& value,const char*& why) {
                return groupedEndpointAnchor(net,terminals,value,why);
            },reason);
            if(!anchor)return std::numeric_limits<double>::quiet_NaN();
        } else if(!groupedEndpointAnchor(net,terminals,local_anchor,reason))
            return std::numeric_limits<double>::quiet_NaN();
        const auto left=calibratedTreeArcImage(*anchor,before,before_driver);
        const auto right=calibratedTreeArcImage(*anchor,after,after_driver);
        if(baseline && left.valid) baseline->bind(*anchor,left,before.pin_node.size());
        if(!left.valid || !right.valid) return fail("candidate_response");
        reason="none";
        return (worker_timer?*worker_timer:timer_).counterfactualLossDelta(
            left.delays,right.delays,pala_loss_);
    }

    // Compare actual finalized physical candidates on the current calibrated
    // graph. All real terminals and optional cross-die branches belong to this
    // one original net. Mandatory multi-original-net families require a joint
    // anchor and are deliberately reported as unsupported here.
    td::PhysicalEndpointComparison physicalEndpointDeltaPs(int net,
            const std::vector<std::pair<int,int>>& before_pairs,
            const std::vector<std::pair<int,int>>& after_pairs) {
        const auto fail=[](const char* reason) {
            td::PhysicalEndpointComparison result; result.reason=reason; return result;
        };
        if(net<0 || net>=int(nets_.size()) || net>=int(db::nets.size()) ||
           net>=int(snapshot_.nets.size())) return fail("net_identity");
        const auto& input=nets_[net];
        if(net>=int(initial_logical_members_.size()) ||
           net>=int(initial_logical_complete_.size()) || !initial_logical_complete_[net] ||
           initial_logical_members_[net]!=std::vector<int>{net} ||
           !input.hbt_boundaries.empty() || input.hbt_terminal>=0 || passiveComponent(net))
            return fail("unsupported_mandatory_family");
        const auto& dbnet=db::nets[net];
        if(dbnet.subnets.size()!=1) return fail("unsupported_split_original_net");
        const auto& map=snapshot_.nets[net];
        const int pins=int(dbnet.pin_access_groups.size());
        if(pins<2 || int(map.terminal_pin.size())!=pins ||
           int(input.db_to_problem.size())!=pins || int(input.problem_to_db.size())!=pins)
            return fail("pin_count");
        if(map.driver_terminal<0 || map.driver_terminal>=pins ||
           input.db_to_problem[0]!=map.driver_terminal) return fail("driver_identity");
        for(int p=0;p<pins;++p) {
            const int terminal=input.db_to_problem[p];
            if(terminal<0 || terminal>=pins || input.problem_to_db[terminal]!=p)
                return fail("pin_identity");
            const int pin=map.terminal_pin[terminal];
            if(pin<0 || pin>=int(snapshot_.pins.size()) || pin>=int(snapshot_.pin_cap_ff.size()) ||
               !std::isfinite(snapshot_.pin_cap_ff[pin]) || snapshot_.pin_cap_ff[pin]<0)
                return fail("pin_load");
        }
        // Normal LA publishes route metals first; the output AP publisher
        // subsequently adds the mandatory DB M1->M2 boundary. Preview that
        // exact publication rule here, while keeping ordinary missing stacks
        // unsupported rather than synthesizing a new routed connection.
        if(X<=0 || Y<=0 || L<=0 || int(tech_.layers.size())<=L)
            return fail("physical_grid");
        const auto node_ok=[&](const GridNode& p) {
            return p.layer>=0 && p.layer<int(tech_.layers.size()) &&
                p.x>=0 && p.x<int(tech_.x_center_um.size()) &&
                p.y>=0 && p.y<int(tech_.y_center_um.size());
        };
        const auto route_ok=[&](int encoded) {
            if(encoded<0) return false;
            const int layer=IDX_layer(encoded);
            if(layer<0 || layer>=L) return false;
            const auto p=IDX_decode(encoded);
            return IDX_in_bounds(p.l,p.x,p.y) && node_ok({p.l+1,p.x,p.y});
        };
        for(const auto* pairs:{&before_pairs,&after_pairs})
            for(const auto& [a,b]:*pairs)
                if(!route_ok(a) || !route_ok(b)) return fail("physical_pair");
        if(dbnet.extra_routes.size()%2) return fail("fixed_access");
        for(int encoded:dbnet.extra_routes)
            if(encoded<0 || !node_ok(dbNode(encoded))) return fail("fixed_access");
        std::vector<graph::OriginalNetPinAccessGroupCpu> access_groups;
        graph::collect_original_net_pin_access_groups_cpu(dbnet,access_groups,nullptr);
        if(int(access_groups.size())!=pins) return fail("pin_access");
        std::vector<graph::OriginalNetPhysicalPinCpu> physical_pins;
        std::set<int> seen_access;
        for(const auto& group:access_groups) for(const auto& access:group.accesses)
            if(seen_access.insert(access.pin_db_encoded).second) physical_pins.push_back(access);
        const auto spatial=graph::make_pin_touch_index_cpu(physical_pins);
        const auto access_image=[&](const auto& pairs,std::vector<int>& selected) -> const char* {
            std::unordered_map<int,graph::OriginalNetPinTouchCpu> touched;
            touched.reserve(physical_pins.size());
            for(const auto& [a,b]:pairs)
                graph::track_original_net_output_pin_stub_touch_cpu(a,b,physical_pins,touched,
                    spatial?&*spatial:nullptr);
            selected.clear();selected.reserve(pins);
            for(const auto& group:access_groups) {
                const auto* pin=graph::select_original_net_touched_pin_access_cpu(group,touched);
                if(!pin) return "pin_access_uncovered";
                if(!node_ok(dbNode(pin->pin_db_encoded))) return "pin_access";
                // The ordinary native anchor must already be in the final
                // LA image. Only the out-of-route-grid M1 boundary is pending.
                if(touched.at(pin->pin_db_encoded).target_route_layer!=pin->native_route_layer)
                    return "unsupported_pending_route_access";
                selected.push_back(pin->pin_db_encoded);
            }
            return nullptr;
        };
        std::vector<int> before_access,after_access;
        if(const char* reason=access_image(before_pairs,before_access)) return fail(reason);
        if(const char* reason=access_image(after_pairs,after_access)) return fail(reason);
        CalibratedTreeAnchor anchor;
        const char* reason="none";
        if(!groupedEndpointAnchor(net,input.db_to_problem,anchor,reason)) return fail(reason);
        RouteRcTree before,after;
        const auto status_name=[](RcTreeStatus status) {
            switch(status) {
            case RcTreeStatus::InvalidInput:return "invalid";
            case RcTreeStatus::BadDriver:return "driver";
            case RcTreeStatus::Cycle:return "cycle";
            case RcTreeStatus::Disconnected:return "disconnected";
            default:return "unknown";
            }
        };
        for(int side=0;side<2;++side) {
            const auto status=buildTreeFromPairs(net,side?after_pairs:before_pairs,
                side?after:before,false,false,nullptr,true,side?&after_access:&before_access);
            if(status!=RcTreeStatus::Ok) {
                auto result=fail("physical_rc");
                result.reason=std::string(side?"after_rc_":"before_rc_")+status_name(status);
                return result;
            }
        }
        const auto left=calibratedTreeArcImage(anchor,before);
        const auto right=calibratedTreeArcImage(anchor,after);
        if(!left.valid || !right.valid) return fail("candidate_response");
        td::PhysicalEndpointComparison result;
        result.loss_delta_ps=timer_.counterfactualLossDelta(left.delays,right.delays,pala_loss_);
        result.reason=result.valid()?"none":"nonfinite_endpoint_loss";
        return result;
    }

    // MYGR_TA1D: whole-net Elmore sensitivities of the routed straight edge
    // (layer, x0,y0)-(layer, x1,y1) of db net `net` (zero-based db layer,
    // GCell indices). ps_per_ohm = dE/dR = B_e (C_down + C_e/2) [ps/ohm],
    // ps_per_ff = dE/dC at the upstream end [ps/fF]; E = sum_s w_s D_s with the
    // owner's current endpoint weights. False when the edge is not on the
    // owner's tree (stale tree, HBT partner, ambiguous bridge).
    bool trunkElmorePrices(int net, int layer, int x0, int y0, int x1, int y1,
                           double& ps_per_ohm, double& ps_per_ff) const {
        if (layer < 0 || layer >= static_cast<int>(tech_.layers.size())) return false;
        const auto m = palaConnectionModel(net, tech_.layers[layer].die, x0, y0, x1, y1);
        if (!m.valid || !std::isfinite(m.r_price_ps_per_ohm) || !std::isfinite(m.c_price_ps_per_ff))
            return false;
        ps_per_ohm = m.r_price_ps_per_ohm; ps_per_ff = m.c_price_ps_per_ff;
        return true;
    }

    // E26: ps of TNS worth one micron of wire under the contest score, set
    // by prepareTrunkTech(true) when MYGR_SLT_SCORE=1 (0 otherwise).
    double scoreWirePricePsPerUm() const { return score_rho_ps_per_um_; }

    // Sum over db nets of the pin-GCell bounding-box half perimeter (um).
    double totalHpwlUm() const {
        double total = 0.0;
        for (int net = 0; net < (int)nets_.size() && net < (int)db::nets.size(); ++net) {
            double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
            for (int k = 0; k < (int)db::nets[net].pin_access_groups.size(); ++k) {
                const auto g = pinGcell(net, k);
                if (g[1] < 0 || g[2] < 0 || g[1] >= (int)tech_.x_center_um.size() ||
                    g[2] >= (int)tech_.y_center_um.size()) continue;
                x0 = std::min(x0, tech_.x_center_um[g[1]]); x1 = std::max(x1, tech_.x_center_um[g[1]]);
                y0 = std::min(y0, tech_.y_center_um[g[2]]); y1 = std::max(y1, tech_.y_center_um[g[2]]);
            }
            if (x1 >= x0) total += (x1 - x0) + (y1 - y0);
        }
        return total;
    }

    // All original terminals contribute load, including terminals sharing a
    // selected GCell. Do not use a single representative terminal's cap or
    // a net-wide inverse-slack weight for this whole-tree objective.
    const std::vector<InitialNetTiming>& initialTreeInputs(double reference_hpwl_um) {
        auto& out = initial_tree_inputs_;
        out.assign(imported_.nets.size(), InitialNetTiming{});
        if (!configured_) return out;
        // Preserve the original input normalization even after initialization
        // moves an HBT or selects a new tree. Route-time configuration resets
        // the global table and then reapplies this same frozen value.
        if (!(initial_reference_hpwl_um_ > 0.0) &&
            std::isfinite(reference_hpwl_um) && reference_hpwl_um > 0.0)
            initial_reference_hpwl_um_ = reference_hpwl_um;
        const char* unified_env = std::getenv("MYGR_UNIFIED_COST");
        if (unified_env != nullptr && std::atoi(unified_env) != 0)
            applyTimingNormalization(initial_reference_hpwl_um_);
        if (!prepareTrunkWeights(true)) return out;
        std::vector<std::vector<int>> arcs_by_net(imported_.nets.size());
        for (int a = 0; a < static_cast<int>(imported_.arcs.size()); ++a) {
            const int net = imported_.arcs[a].net;
            if (net >= 0 && net < static_cast<int>(arcs_by_net.size()))
                arcs_by_net[net].push_back(a);
        }
        // Compute the default CoreFlow driver TNS before ranking initial trees.
        std::vector<double> pin_tns;
        std::vector<char> worst_pins;
        {
            const std::string mode = initialCriticalityRankMode();
            if (mode == "wnstns") pin_tns = worstPathNegativeSlackTotals(imported_);
            else if (mode == "wnstns_cone") pin_tns = coneNegativeSlackTotals(imported_);
            if (!pin_tns.empty()) worst_pins = worstPathPins(imported_);
        }
        for (int net = 0; net < static_cast<int>(out.size()); ++net) {
            out[net] = electricalWeights(net, &arcs_by_net[net]);
            out[net].valid = out[net].valid && !out[net].clock;
            if (!pin_tns.empty()) {
                const NetTimingMap& map = imported_.nets[net];
                if (map.driver_terminal >= 0 &&
                    map.driver_terminal < static_cast<int>(map.terminal_pin.size())) {
                    const int pin = map.terminal_pin[map.driver_terminal];
                    if (pin >= 0 && pin < static_cast<int>(pin_tns.size())) {
                        out[net].driver_tns_ps = pin_tns[pin];
                        out[net].driver_tns_valid = true;
                        out[net].driver_on_worst_path =
                            pin < static_cast<int>(worst_pins.size()) && worst_pins[pin] != 0;
                    }
                }
            }
        }
        if (initialCeffExportEnabled()) fillInitialCeffDriverInputs(arcs_by_net, out);
        // Pattern receives the same frozen electrical inputs as the initial
        // planner. Later route-bound PALA gradients are search estimates;
        // they must not silently replace this complete-logical-net objective.
        return out;
    }

    const std::vector<InitialNetTiming>& initialTreeElectricalInputs() const {
        return initial_tree_inputs_;
    }

    const OwnerNetInput* initialTreeNetIdentity(int net) const {
        return net >= 0 && net < static_cast<int>(nets_.size()) ? &nets_[net] : nullptr;
    }

    const std::vector<int>& initialTreeLogicalMembers(int net) const {
        static const std::vector<int> empty;
        return net >= 0 && net < static_cast<int>(initial_logical_members_.size())
            ? initial_logical_members_[net] : empty;
    }

    bool initialTreeLogicalComplete(int net) const {
        return net >= 0 && net < static_cast<int>(initial_logical_complete_.size()) &&
            initial_logical_complete_[net];
    }

    td::TrunkElectricalInput trunkElectricalInput(int db_net) const {
        return trunkElectricalInput(db_net, nullptr);
    }

    // Electrical inputs of many nets with one pass over the arcs (the
    // single-net form scans every arc).  Nets without a complete input are
    // omitted.  Requires prepareTrunkTech(true).
    std::map<int, td::TrunkElectricalInput> trunkElectricalInputs(
        const std::vector<int> &db_nets) const {
        std::map<int, td::TrunkElectricalInput> out;
        std::map<int, std::vector<int>> arcs_by_net;
        for (int net : db_nets) arcs_by_net[net];
        for (int a = 0; a < static_cast<int>(imported_.arcs.size()); ++a) {
            const auto it = arcs_by_net.find(imported_.arcs[a].net);
            if (it != arcs_by_net.end()) it->second.push_back(a);
        }
        for (const auto &[net, arcs] : arcs_by_net) {
            td::TrunkElectricalInput input = trunkElectricalInput(net, &arcs);
            if (!input.pins.empty()) out.emplace(net, std::move(input));
        }
        return out;
    }

    td::TrunkElectricalInput trunkElectricalInput(
        int db_net, const std::vector<int> *net_arcs) const {
        td::TrunkElectricalInput out;
        if (!configured_ || db_net < 0 || db_net >= static_cast<int>(nets_.size()) ||
            db_net >= static_cast<int>(imported_.nets.size()) ||
            trunk_arc_weights_.size() != imported_.arcs.size()) return out;
        const int die = pinGcell(db_net, 0)[0];
        if (die < 0) return out;
        const auto& cfg = td::palaTiming();
        out.x_um = cfg.x_um; out.y_um = cfg.y_um;
        for (int dir = 0; dir < 2; ++dir) {
            int best = -1;
            for (int l = 0; l < static_cast<int>(cfg.layer_r.size()); ++l) {
                if (cfg.layer_die[l] != die || ((l & 1) ^ DIR) != dir ||
                    !(cfg.layer_r[l] > 0.0) || !(cfg.layer_c[l] > 0.0)) continue;
                if (best < 0 || cfg.layer_r[l] < cfg.layer_r[best] ||
                    (cfg.layer_r[l] == cfg.layer_r[best] && cfg.layer_c[l] < cfg.layer_c[best]))
                    best = l;
            }
            if (best < 0) return td::TrunkElectricalInput{};
            (dir == 0 ? out.horizontal_r : out.vertical_r) = cfg.layer_r[best];
            (dir == 0 ? out.horizontal_c : out.vertical_c) = cfg.layer_c[best];
        }
        const InitialNetTiming electrical = electricalWeights(db_net, net_arcs);
        if (!electrical.valid) return td::TrunkElectricalInput{};
        out.driver_load_price = electrical.driver_load_price;
        const auto& map = imported_.nets[db_net];
        const auto& input = nets_[db_net];
        for (int j = 0; j < static_cast<int>(map.terminal_pin.size()); ++j) {
            if (j >= static_cast<int>(input.problem_to_db.size())) return td::TrunkElectricalInput{};
            const int k = input.problem_to_db[j];
            const auto point = pinGcell(db_net, k);
            if (point[0] != die || point[1] < 0 || point[2] < 0)
                return td::TrunkElectricalInput{};
            out.pins.push_back({{point[1], point[2]}, electrical.cap_ff[j],
                               electrical.sink_weight[j]});
        }
        if (ceffDriverExportEnabled()) fillCeffDriverInput(db_net, net_arcs, out);
        return out;
    }

    // Route-layer RC, die estimates and GCell centers of the price table.
    void configurePalaTech(double gamma) {
        td::PalaTimingConfig &cfg = td::palaTiming();
        const int layers = (int)tech_.layers.size() - 1;  // route layers
        cfg.layer_r.assign(layers, 0.0);
        cfg.layer_c.assign(layers, 0.0);
        cfg.via_r.assign(layers, 0.0);
        cfg.via_c.assign(layers, 0.0);
        cfg.layer_die.assign(layers, 0);
        std::array<double, 2> r_sum{0.0, 0.0}, c_sum{0.0, 0.0};
        std::array<int, 2> count{0, 0};
        for (int l = 0; l < layers; ++l) {
            cfg.layer_r[l] = tech_.layers[l + 1].r_ohm_per_um;
            cfg.layer_c[l] = tech_.layers[l + 1].c_ff_per_um;
            cfg.via_r[l] = tech_.via_r_ohm[l + 1];
            cfg.via_c[l] = tech_.via_c_ff[l + 1];
            cfg.layer_die[l] = td::palaDie(tech_.layers[l + 1].die);
            if (cfg.layer_r[l] > 0.0) {
                r_sum[cfg.layer_die[l]] += cfg.layer_r[l];
                c_sum[cfg.layer_die[l]] += cfg.layer_c[l];
                count[cfg.layer_die[l]]++;
            }
        }
        for (int d = 0; d < 2; ++d)
            if (count[d] > 0) {
                cfg.die_r_est[d] = r_sum[d] / count[d];
                cfg.die_c_est[d] = c_sum[d] / count[d];
            }
        cfg.hbt_r = hbt_r_ohm_;
        cfg.hbt_c = hbt_c_ff_;
        cfg.x_um = tech_.x_center_um;
        cfg.y_um = tech_.y_center_um;
        cfg.gamma = gamma;
    }

    // T3.3 step 5, route-bound phase: RC trees of the current PALA route
    // (pin stubs synthesized: PALA has not materialized them yet), the
    // reference STA on them, calibration, and the real-route gradient.
    // Refreshes every net's PALA weights and returns the `top_k` db nets
    // with the largest weighted RC delay sum_s w_s * Elmore_s +
    // Reff_Wtot * C_net (the nets the next PALA pass re-solves).
    std::vector<int> refreshPalaFromRoute(int top_k) {
        printf("[pala-refresh-entry] called top_k=%d\n", top_k); fflush(stdout);
        td::PalaTimingConfig &cfg = td::palaTiming();
        std::vector<int> chosen;
        if (!configured_ || !cfg.enabled || top_k <= 0) return chosen;
        const double t0 = elapsed_time();
        synth_stubs_ = true;
        buildAllTrees();
        synth_stubs_ = false;
        TimingSnapshot snapshot;
        if (!injectReference(exportNetworks(), snapshot) || !snapshot.valid ||
            snapshot.pins.size() != imported_.pins.size()) {
            if (LOG) printf("    [td-pala] route_refresh reference=unavailable\n");
            return chosen;
        }
        reference_calls_++;
        adoptSnapshot(snapshot);
        if (consistent_ || f3dgr::routing_objective::config().enabled) {
            bound_ = true;
            pala_loss_.fanin_temperature_ps = f3dgr::routing_objective::config().enabled
                ? 0.0 : pala_loss_.wns_temperature_ps;
            installReferenceGate(true);
        }
        std::vector<double> grad;
        const double loss_ps = routeBackprop(grad);
        // Criticality memory: a net optimized in pass 0 drops off the
        // hard-max critical paths, and a fresh gradient would undo it.
        const std::vector<td::PalaNetWeights> previous = cfg.nets;
        fillPalaWeights(snapshot_, grad, true);
        const int raised = (consistent_ || f3dgr::routing_objective::config().enabled)
            ? 0 : applyCriticalityMemory(previous);
        if (LOG) printf("    [td-pala] route_refresh criticality_memory raised_sinks=%d\n", raised);
        keepCriticalFraction(pala_top_frac_);
        {   // report-only: how many nets' PALA prices the route-bound refresh actually changed (relative > 1e-9)
            int n_ref = 0, n_chg = 0; double max_rel = 0.0;
            auto rel = [](double x, double y) { return std::fabs(x - y) / std::max({std::fabs(x), std::fabs(y), 1e-30}); };
            for (int net = 0; net < (int)cfg.nets.size() && net < (int)previous.size(); ++net) {
                const td::PalaNetWeights &w = cfg.nets[net], &o = previous[net];
                if (!w.active && !o.active) continue;
                n_ref++;
                double r = std::max(rel(w.reff_wtot, o.reff_wtot), rel(w.q_root, o.q_root));
                if (w.active != o.active || w.sink_weight.size() != o.sink_weight.size()) r = std::max(r, 1.0);
                else for (std::size_t k = 0; k < w.sink_weight.size(); ++k) r = std::max(r, rel(w.sink_weight[k], o.sink_weight[k]));
                if (r > 1e-9) n_chg++;
                max_rel = std::max(max_rel, r);
            }
            printf("[pala-refresh] nets_refreshed=%d price_changed=%d max_rel_delta=%.6g route_loss_ps=%.6g\n", n_ref, n_chg, max_rel, loss_ps);
            fflush(stdout);
        }
        if (f3dgr::routing_objective::config().enabled) refreshMazeRcPrices();
        std::vector<int> refreshed = finishRefresh(loss_ps, top_k, t0, snapshot);
        probeCrit("pala_refresh");
        return refreshed;
    }

    // Per-sink max of the previous and the fresh weights (never decreasing).
    int applyCriticalityMemory(const std::vector<td::PalaNetWeights> &previous) {
        td::PalaTimingConfig &cfg = td::palaTiming();
        int raised = 0;
        for (int net = 0; net < (int)cfg.nets.size() &&
                          net < (int)previous.size(); ++net) {
            td::PalaNetWeights &w = cfg.nets[net];
            const td::PalaNetWeights &old = previous[net];
            std::unordered_map<int, double> old_w;
            for (std::size_t s = 0; s < old.sinks.size(); ++s)
                if (s < old.sink_terminal.size())
                    old_w[old.sink_terminal[s]] = old.sink_weight[s];
            for (std::size_t s = 0; s < w.sinks.size(); ++s) {
                const auto it = old_w.find(w.sink_terminal[s]);
                if (it != old_w.end() && it->second > w.sink_weight[s]) {
                    w.sink_weight[s] = it->second;
                    raised++;
                }
            }
            w.reff_wtot = std::max(w.reff_wtot, old.reff_wtot);
            w.q_root = std::max(w.q_root, old.q_root);
            if (!w.active && old.active && w.driver[0] >= 0) w.active = true;
        }
        return raised;
    }

    std::vector<int> finishRefresh(double loss_ps, int top_k, double t0,
                                   const TimingSnapshot &snapshot) {
        td::PalaTimingConfig &cfg = td::palaTiming();
        std::vector<int> chosen;
        std::vector<std::pair<double, int>> score;
        for (int net = 0; net < (int)nets_.size(); ++net) {
            const td::PalaNetWeights &w = cfg.nets[net];
            if (!w.active || !tree_ok_[net]) continue;
            double value = w.reff_wtot * loadFf(net);
            for (std::size_t s = 0; s < w.sinks.size(); ++s) {
                const int j = w.sink_terminal[s];
                if (w.sink_weight[s] > 0.0 && j >= 0)
                    value += w.sink_weight[s] * elmorePs(net, j);
            }
            if (value > 0.0) score.push_back({value, net});
        }
        std::sort(score.rbegin(), score.rend());
        if ((int)score.size() > top_k) score.resize(top_k);
        double covered = 0.0;
        for (const auto &item : score) {
            chosen.push_back(item.second);
            covered += item.first;
        }
        reportPalaWeights("route_bound", loss_ps, timer_, elapsed_time() - t0);
        if (LOG) {
            printf("    [td-pala] route_refresh ref=(wns_ps=%.1f,tns_ps=%.1f,viol=%d) "
                   "trees=(ok=%d,failed=%d) chosen=%zu chosen_weighted_rc_ps=%.1f\n",
                   snapshot.wns_ps, snapshot.tns_ps, snapshot.setup_violations,
                   trees_ok_, trees_failed_, chosen.size(), covered);
            fflush(stdout);
        }
        return chosen;
    }

    // CP6 / T3.2: timing guard of Physical Maze.  Called right after the
    // bind at the LA checkpoint: weights from the route-bound gradient of
    // the calibrated timer (with criticality memory when PALA weights
    // exist).  Each Maze candidate is then judged on its whole-net after-image.
    bool prepareMazeGuard(double kappa_ps, double theta_ps) {
        td::PalaTimingConfig &cfg = td::palaTiming();
        if (!bound_) return false;
        const double t0 = elapsed_time();
        if (cfg.layer_r.empty()) {
            pala_loss_.period_ps = 1.0;
            pala_loss_.wns_weight = f3dgr::routing_objective::config().enabled
                ? f3dgr::routing_objective::config().wns_weight : 1.0;
            pala_loss_.wns_temperature_ps =
                0.05 * (snapshot_.period_ps > 0.0 ? snapshot_.period_ps : 1000.0);
            configurePalaTech(cfg.gamma);
        }
        std::vector<double> grad;
        if (consistent_) pala_loss_.fanin_temperature_ps = pala_loss_.wns_temperature_ps;
        if (f3dgr::routing_objective::config().enabled) pala_loss_.fanin_temperature_ps = 0.0;
        const double loss_ps = routeBackprop(grad);
        const std::vector<td::PalaNetWeights> previous = cfg.nets;
        if (cfg.nets.size() != nets_.size())
            cfg.nets.assign(nets_.size(), td::PalaNetWeights{});
        fillPalaWeights(snapshot_, grad, true);
        const int raised = (consistent_ || f3dgr::routing_objective::config().enabled)
            ? 0 : applyCriticalityMemory(previous);
        cfg.maze_kappa_ps = kappa_ps;
        cfg.maze_theta_ps = theta_ps;
        cfg.maze_delta_loss = [this](int net,
                                     const std::vector<std::pair<int, int>> &before,
                                     const std::vector<std::pair<int, int>> &after) {
            return mazeDeltaLossPs(net, before, after);
        };
        if (consistent_ || f3dgr::routing_objective::config().enabled) {
            // Frozen weighted deltas must not pre-reject a candidate that
            // will be judged on the complete current reference timing graph.
            if (!f3dgr::routing_objective::config().enabled) cfg.maze_delta_loss = {};
            installReferenceGate(false);
        }
        if (f3dgr::routing_objective::config().enabled) refreshMazeRcPrices();
        reportPalaWeights("maze_guard", loss_ps, timer_, elapsed_time() - t0);
        if (LOG) {
            printf("    [td-maze] guard ready kappa_ps_per_tof=%.1f theta_ps=%.2f raised_sinks=%d\n",
                   kappa_ps, theta_ps, raised);
            fflush(stdout);
        }
        return true;
    }

    double routeLossPs(int net, const std::vector<std::pair<int,int>>& pairs,
                       bool synthesize_access) const {
        const auto& cfg = td::palaTiming();
        if (net < 0 || net >= static_cast<int>(cfg.nets.size()) || !cfg.nets[net].active)
            return 0.0;
        RouteRcTree tree;
        if (buildTreeFromPairs(net,pairs,tree,synthesize_access) != RcTreeStatus::Ok)
            return std::numeric_limits<double>::quiet_NaN();
        return weightedRcPs(net,cfg.nets[net],tree);
    }

    // Change of sum_s w_s * Elmore_s + Reff_Wtot * C_net (ps of loss) of db
    // net `net` between two route images.  0 when the net carries no weight
    // or either tree cannot be built (the guard then does not block).
    double mazeDeltaLossPs(int net, const std::vector<std::pair<int, int>> &before,
                           const std::vector<std::pair<int, int>> &after) const {
        const td::PalaTimingConfig &cfg = td::palaTiming();
        if (net < 0 || net >= (int)cfg.nets.size() || net >= (int)nets_.size())
            return 0.0;
        const td::PalaNetWeights &w = cfg.nets[net];
        if (!w.active) return 0.0;
        RouteRcTree tree_before, tree_after;
        if (buildTreeFromPairs(net, before, tree_before, gate_synth_access_ || !bound_) != RcTreeStatus::Ok ||
            buildTreeFromPairs(net, after, tree_after, gate_synth_access_ || !bound_) != RcTreeStatus::Ok) {
            cfg.maze_unbuilt.fetch_add(1, std::memory_order_relaxed);
            return 0.0;
        }
        return weightedRcPs(net, w, tree_after) - weightedRcPs(net, w, tree_before);
    }

    void reportMaze(const char *label) const {
        const td::PalaTimingConfig &cfg = td::palaTiming();
        if (consistent_ && LOG)
            printf("    [td-reference-gate] %s batches=%lld accepted=%lld rejected=%lld unmodelled=%lld restores=%lld reference_sec=%.3f\n",
                   label, gate_trials_, gate_accepted_, gate_rejected_,
                   gate_unmodelled_, gate_restores_, gate_seconds_);
        if (!cfg.maze_delta_loss || !LOG) return;
        printf("    [td-maze] %s checked=%lld rejected=%lld unbuilt=%lld rejected_tof_gain=%lld\n",
               label, cfg.maze_checked.load(), cfg.maze_rejected.load(),
               cfg.maze_unbuilt.load(), cfg.maze_rejected_tof_gain.load());
        fflush(stdout);
    }

    // MYGR_LOOP_AUDIT: status of every multi-pin db net's RC tree on the
    // current routes (all subnets plus pin-access stubs), i.e. what the
    // timing model sees.  A route-slot image can be a tree while this union
    // still has a cycle.
    void auditRcTrees(const char *stage,
                      const std::set<std::string> &traced) const {
        if (!configured_) return;
        long long counts[5] = {0, 0, 0, 0, 0};
        std::vector<int> cyclic;
        for (int net = 0; net < (int)db::nets.size() &&
                          net < (int)nets_.size(); ++net) {
            if (db::nets[net].pins.size() < 2) continue;
            RouteRcTree tree;
            const RcTreeStatus status = buildTree(net, tree);
            const int code = static_cast<int>(status);
            if (code >= 0 && code < 5) ++counts[code];
            if (status == RcTreeStatus::Cycle) cyclic.push_back(net);
            if (traced.count(db::nets[net].name))
                printf("    [loop-audit-rc-net] stage=%s net=%s status=%d subnets=%zu stubs=%zu\n",
                       stage, db::nets[net].name.c_str(), code,
                       db::nets[net].subnets.size(),
                       db::nets[net].extra_routes.size() / 2);
        }
        printf("    [loop-audit-rc] stage=%s ok=%lld invalid=%lld bad_driver=%lld cycle=%lld disconnected=%lld\n",
               stage, counts[0], counts[1], counts[2], counts[3], counts[4]);
        for (std::size_t i = 0; i < cyclic.size() && i < 10; ++i)
            printf("    [loop-audit-rc-cycle] stage=%s net=%s pins=%zu\n", stage,
                   db::nets[cyclic[i]].name.c_str(),
                   db::nets[cyclic[i]].pins.size());
        fflush(stdout);
    }

    // MYGR_PROBE_PATH=1 (report-only): per probed net, tree path length (um,
    // planar + HBT lateral offset; vias add 0) driver->sink on the committed
    // route's RC tree vs the driver->sink Manhattan distance.  Worst sink =
    // max(sink weight x tree Elmore); top 5 sinks by weight follow.
    void probePath(const char *stage) const {
        const char *env = std::getenv("MYGR_PROBE_PATH");
        if (env == nullptr || std::atoi(env) == 0 || !configured_) return;
        std::set<std::string> names;
        std::string list(std::getenv("MYGR_PROBE_PATH_NETS") ? std::getenv("MYGR_PROBE_PATH_NETS") : "net1194"), name;
        for (char ch : list + ",") {
            if (ch != ',') { name.push_back(ch); continue; }
            if (!name.empty()) names.insert(name);
            name.clear();
        }
        const auto &cfg = td::palaTiming();
        for (int net = 0; net < (int)db::nets.size() && net < (int)nets_.size(); ++net) {
            if (!names.count(db::nets[net].name)) continue;
            RouteRcTree tree;
            const RcTreeStatus status = buildTree(net, tree);
            if (status != RcTreeStatus::Ok || net >= (int)cfg.nets.size()) {
                printf("[probe-path] stage=%s net=%s status=%d\n", stage, db::nets[net].name.c_str(), (int)status);
                continue;
            }
            const int np = (int)tree.pin_node.size();
            std::vector<double> weight(np, 0.0);
            const auto &w = cfg.nets[net];
            const OwnerNetInput &input = nets_[net];
            for (std::size_t s = 0; s < w.sinks.size() && s < w.sink_weight.size(); ++s) {
                const int j = s < w.sink_terminal.size() ? w.sink_terminal[s] : -1;
                if (j < 0 || j >= (int)input.problem_to_db.size()) continue;
                const int k = input.problem_to_db[j];
                if (k > 0 && k < np && w.sink_weight[s] > 0.0) weight[k] += w.sink_weight[s];
            }
            std::vector<double> plen(tree.nodes.size(), 0.0);
            std::vector<int> hops(tree.nodes.size(), 0);
            int hbt_total = 0;
            for (std::size_t v = 1; v < tree.nodes.size(); ++v) {
                const RcNode &n = tree.nodes[v];
                const GridNode &a = tree.nodes[n.parent].at, &b = n.at;
                const double d = std::fabs(tech_.x_center_um[a.x] - tech_.x_center_um[b.x]) +
                                 std::fabs(tech_.y_center_um[a.y] - tech_.y_center_um[b.y]);
                plen[v] = plen[n.parent] + d;
                hops[v] = hops[n.parent] + (n.kind == SegmentKind::Hbt ? 1 : 0);
                if (n.kind == SegmentKind::Hbt) ++hbt_total;
            }
            const GridNode &drv = tree.nodes[0].at;
            std::vector<std::pair<double, int>> order;  // -weight, pin
            int worst = -1, sinks = 0;
            double wsum = 0.0;
            for (int k = 0; k < np; ++k) {
                if (weight[k] <= 0.0 || tree.pin_node[k] < 0) continue;
                ++sinks;
                const RcNode &n = tree.nodes[tree.pin_node[k]];
                wsum += weight[k] * n.elmore_ps;
                order.push_back({-weight[k], k});
                if (worst < 0 || weight[k] * n.elmore_ps >
                                     weight[worst] * tree.nodes[tree.pin_node[worst]].elmore_ps)
                    worst = k;
            }
            std::sort(order.begin(), order.end());
            auto line = [&](const char *tag, int k) {
                const int v = tree.pin_node[k];
                const GridNode &g = tree.nodes[v].at;
                const double manh = std::fabs(tech_.x_center_um[g.x] - tech_.x_center_um[drv.x]) +
                                    std::fabs(tech_.y_center_um[g.y] - tech_.y_center_um[drv.y]);
                printf("    [probe-path-%s] stage=%s net=%s sink=%d w=%.4g elmore_ps=%.2f manh_um=%.1f path_um=%.1f ratio=%.2f hbt=%d\n",
                       tag, stage, db::nets[net].name.c_str(), k, weight[k], tree.nodes[v].elmore_ps,
                       manh, plen[v], manh > 0 ? plen[v] / manh : 0.0, hops[v]);
            };
            if (worst >= 0) {
                const int v = tree.pin_node[worst];
                const GridNode &g = tree.nodes[v].at;
                const double manh = std::fabs(tech_.x_center_um[g.x] - tech_.x_center_um[drv.x]) +
                                    std::fabs(tech_.y_center_um[g.y] - tech_.y_center_um[drv.y]);
                printf("[probe-path] stage=%s net=%s sinks=%d worst_sink=%d manh_um=%.1f path_um=%.1f ratio=%.2f hbt=%d path_wsum_ps=%.1f worst_by=w_x_elmore hbt_total=%d\n",
                       stage, db::nets[net].name.c_str(), sinks, worst, manh, plen[v],
                       manh > 0 ? plen[v] / manh : 0.0, hops[v], wsum, hbt_total);
            } else {
                printf("[probe-path] stage=%s net=%s sinks=0\n", stage, db::nets[net].name.c_str());
            }
            for (std::size_t i = 0; i < order.size() && i < 5; ++i) line("top", order[i].second);
        }
        fflush(stdout);
    }

    // Route-slot pairs of db net `net` without its loops: the wire and via
    // edges of its RC tree after model-B loop breaking (route_rc_tree.hpp),
    // collinear wires merged into maximal runs and via stacks into one pair.
    // Pin-access stubs stay in the extra routes.  False when the route has
    // no loop or no tree.
    bool loopFreeRoutePairs(int net, std::vector<std::pair<int, int>> &out,
                            int &loops) const {
        out.clear();
        loops = 0;
        if (!configured_ || net < 0 || net >= (int)nets_.size() ||
            net >= (int)db::nets.size())
            return false;
        RouteRcTree tree;
        if (buildTree(net, tree) != RcTreeStatus::Ok || tree.loops_broken == 0)
            return false;
        loops = tree.loops_broken;
        std::map<std::array<int, 3>, std::vector<std::pair<int, int>>> lines;
        std::map<std::array<int, 2>, std::vector<int>> stacks;
        for (std::size_t v = 1; v < tree.nodes.size(); ++v) {
            const RcNode &n = tree.nodes[v];
            if (n.kind != SegmentKind::Wire && n.kind != SegmentKind::Via) continue;
            const GridNode &a = tree.nodes[n.parent].at, &b = n.at;
            if (a.layer == b.layer) {
                const int axis = a.y == b.y ? 0 : 1;
                const int u = axis == 0 ? a.x : a.y, w = axis == 0 ? b.x : b.y;
                lines[{a.layer, axis, axis == 0 ? a.y : a.x}].push_back(
                    {std::min(u, w), std::max(u, w)});
            } else {
                stacks[{a.x, a.y}].push_back(std::min(a.layer, b.layer));
            }
        }
        // GridNode layer = route layer + 1 (buildTreeFromPairs).
        for (auto &[key, spans] : lines) {
            std::sort(spans.begin(), spans.end());
            std::vector<std::pair<int, int>> runs;
            for (const auto &span : spans) {
                if (!runs.empty() && span.first <= runs.back().second)
                    runs.back().second = std::max(runs.back().second, span.second);
                else
                    runs.push_back(span);
            }
            const int layer = key[0] - 1;
            for (const auto &run : runs) {
                if (key[1] == 0)
                    out.push_back({IDX(layer, run.first, key[2]), IDX(layer, run.second, key[2])});
                else
                    out.push_back({IDX(layer, key[2], run.first), IDX(layer, key[2], run.second)});
            }
        }
        for (auto &[xy, lows] : stacks) {
            std::sort(lows.begin(), lows.end());
            lows.erase(std::unique(lows.begin(), lows.end()), lows.end());
            for (std::size_t i = 0; i < lows.size();) {
                std::size_t j = i;
                while (j + 1 < lows.size() && lows[j + 1] == lows[j] + 1) ++j;
                out.push_back({IDX(lows[i] - 1, xy[0], xy[1]), IDX(lows[j], xy[0], xy[1])});
                i = j + 1;
            }
        }
        return true;
    }

    // MYGR_RC_DUMP_NETS=a,b: write the RC tree of those db nets at every
    // bind to rc_dump_<label>_<net>.txt (one node per line: index, layer,
    // x_um, y_um, parent, kind, r_ohm, c_ff, pin_c_ff, elmore_ps; then one
    // line per pin: pin, node, name), for comparison with the post-DRT SPEF.
    void dumpTrees(const char *label) const {
        const char *env = std::getenv("MYGR_RC_DUMP_NETS");
        if (env == nullptr) return;
        std::set<std::string> names;
        std::string list(env), name;
        for (char ch : list + ",") {
            if (ch != ',') { name.push_back(ch); continue; }
            if (!name.empty()) names.insert(name);
            name.clear();
        }
        for (int net = 0; net < (int)nets_.size() && net < (int)db::nets.size(); ++net) {
            if (!names.count(db::nets[net].name) || !tree_ok_[net]) continue;
            std::string file = std::string("rc_dump_") + label + "_" + db::nets[net].name + ".txt";
            for (char &ch : file) if (ch == '/' && &ch != &file[0]) ch = '#';
            FILE *out = std::fopen(file.c_str(), "w");
            if (out == nullptr) continue;
            const RouteRcTree &tree = trees_[net];
            for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
                const RcNode &n = tree.nodes[v];
                std::fprintf(out, "N %zu %d %.3f %.3f %d %d %.4f %.5f %.4f %.3f\n", v,
                             n.at.layer, tech_.x_center_um[n.at.x], tech_.y_center_um[n.at.y],
                             n.parent, static_cast<int>(n.kind), n.r_ohm, n.c_ff,
                             n.pin_c_ff, n.elmore_ps);
            }
            const OwnerNetInput &input = nets_[net];
            for (std::size_t k = 0; k < tree.pin_node.size(); ++k) {
                const int j = k < input.db_to_problem.size() ? input.db_to_problem[k] : -1;
                std::string pin_name = "?";
                if (net < (int)snapshot_.nets.size() && j >= 0 &&
                    j < (int)snapshot_.nets[net].terminal_pin.size()) {
                    const int pin = snapshot_.nets[net].terminal_pin[j];
                    if (pin >= 0) pin_name = snapshot_.pins[pin].name;
                } else if (net < (int)imported_.nets.size() && j >= 0 &&
                           j < (int)imported_.nets[net].terminal_pin.size()) {
                    const int pin = imported_.nets[net].terminal_pin[j];
                    if (pin >= 0) pin_name = imported_.pins[pin].name;
                }
                std::fprintf(out, "P %zu %d %s\n", k, tree.pin_node[k], pin_name.c_str());
            }
            std::fclose(out);
            printf("    [timing-owner] rc_dump net=%s file=%s nodes=%zu loops_broken=%d\n",
                   db::nets[net].name.c_str(), file.c_str(), tree.nodes.size(),
                   tree.loops_broken);
        }
        fflush(stdout);
    }

    void reportPala(const char *label) const {
        const td::PalaTimingConfig &cfg = td::palaTiming();
        if (!cfg.enabled || !LOG) return;
        printf("    [td-pala] %s solves=%lld priced=%lld matched_pins=%lld "
               "unmatched_pins=%lld unmatched_mean_gcells=%.2f\n",
               label, cfg.solves.load(), cfg.priced_solves.load(),
               cfg.matched_pins.load(), cfg.unmatched_pins.load(),
               cfg.unmatched_pins.load()
                   ? double(cfg.unmatched_distance.load()) /
                         cfg.unmatched_pins.load()
                   : 0.0);
        if (cfg.reconnect_modelled.load() || cfg.reconnect_unmodelled.load() || cfg.pala_route_boundaries.load())
            printf("    [td-reconnect] %s modelled=%lld unmodelled=%lld searches=%lld labels=%lld pala_boundaries=%lld\n",
                label,cfg.reconnect_modelled.load(),cfg.reconnect_unmodelled.load(),
                cfg.reconnect_searches.load(),cfg.reconnect_labels.load(),cfg.pala_route_boundaries.load());
        fflush(stdout);
    }

private:
    static bool initialCeffExportEnabled() {
        static const bool enabled = [] {
            const char* value = std::getenv("MYGR_INITIAL_TREE");
            return routing_flow::timing3d() ||
                   (value != nullptr && std::strcmp(value, "coreflow3d") == 0);
        }();
        return enabled;
    }

    // Same gate as grouped_route.hpp ceffEnabled(): env decides when any is set, else follows timing3d.
    static bool ceffSlewExportEnabled() {
        static const bool enabled = routing_flow::envOrFlow(
            {"MYGR_P17_CEFF", "MYGR_P17_CEFF2", "MYGR_P17_P1CLUSTER"},
            {"MYGR_P17_CEFF2", "MYGR_P17_P1CLUSTER"});
        return enabled;
    }

    static bool ceffDriverExportEnabled() {
        static const bool ceff = routing_flow::envOrFlow(
            {"MYGR_P17_CEFF", "MYGR_P17_CEFF2", "MYGR_P17_P1CLUSTER"},
            {"MYGR_P17_CEFF", "MYGR_P17_CEFF2", "MYGR_P17_P1CLUSTER"});
        return ceff;
    }

    static void initialCeffDiagnostic(InitialNetTiming* out, const char* status,
                                       int pin, const std::string& detail) {
        if (out == nullptr || out->driver_ceff_status != "not_requested") return;
        out->driver_ceff_status = status;
        out->driver_ceff_failure_pin = pin;
        out->driver_ceff_detail = detail;
    }

    static std::string initialCeffPinDetail(const char* role, int id,
                                             const TimingPin& pin) {
        std::ostringstream detail;
        detail << std::setprecision(17) << role << "_pin=" << id
               << ' ' << role << "_slew_ps=" << pin.ref_slew_ps
               << ' ' << role << "_lower=" << pin.slew_lower
               << ' ' << role << "_upper=" << pin.slew_upper
               << ' ' << role << "_derate=" << pin.slew_derate;
        return detail.str();
    }

    // Geometry-free source extraction shared by initial and mapped inputs.
    // One collapsed edge owns one adjoint, alongside all of its RF curves.
    bool collectCeffDriverArcs(int db_net, const std::vector<int>* net_arcs,
                               int& driver_pin, std::vector<ceff::DriverArc>& arcs,
                               double& rho_d, InitialNetTiming* diagnostic = nullptr,
                               const ElectricalView* view = nullptr) const {
        const auto& sn = view ? view->snapshot : imported_;
        const auto& arc_weights = view ? view->arc_weights : trunk_arc_weights_;
        arcs.clear(); rho_d = 0.0; driver_pin = -1;
        if (!configured_ || db_net < 0 || db_net >= static_cast<int>(sn.nets.size()) ||
            db_net >= static_cast<int>(nets_.size()) ||
            arc_weights.size() != sn.arcs.size()) {
            std::ostringstream detail;
            detail << "net=" << db_net << " configured=" << configured_
                   << " mapped_nets=" << sn.nets.size() << " owner_nets=" << nets_.size()
                   << " arc_weights=" << arc_weights.size() << " arcs=" << sn.arcs.size();
            initialCeffDiagnostic(diagnostic, "source_input", -1, detail.str());
            return false;
        }
        const auto& map = sn.nets[db_net];
        const auto& input = nets_[db_net];
        if (map.clock || map.driver_terminal < 0 ||
            map.driver_terminal >= static_cast<int>(map.terminal_pin.size()) ||
            input.isHbtTerminal(map.driver_terminal)) {
            std::ostringstream detail;
            detail << "net=" << db_net << " driver_terminal=" << map.driver_terminal
                   << " terminals=" << map.terminal_pin.size() << " hbt_terminal=" << input.hbt_terminal;
            const int pin = map.driver_terminal >= 0 && map.driver_terminal < static_cast<int>(map.terminal_pin.size())
                ? map.terminal_pin[map.driver_terminal] : -1;
            initialCeffDiagnostic(diagnostic, map.clock ? "source_clock" :
                input.isHbtTerminal(map.driver_terminal) && map.driver_terminal >= 0
                    ? "source_hbt_pseudo_driver" : "source_selection",
                pin >= 0 && pin < static_cast<int>(sn.pins.size()) ? pin : -1, detail.str());
            return false;
        }
        driver_pin = map.terminal_pin[map.driver_terminal];
        if (driver_pin < 0 || driver_pin >= static_cast<int>(sn.pins.size()) ||
            !std::isfinite(map.reference_load_ff) || !(map.reference_load_ff > 0.0)) {
            std::ostringstream detail;
            detail << std::setprecision(17) << "net=" << db_net << " source_pin=" << driver_pin
                   << " pins=" << sn.pins.size() << " reference_load_ff=" << map.reference_load_ff;
            initialCeffDiagnostic(diagnostic, driver_pin < 0 || driver_pin >= static_cast<int>(sn.pins.size())
                ? "source_mapping" : "source_load",
                driver_pin >= 0 && driver_pin < static_cast<int>(sn.pins.size()) ? driver_pin : -1,
                detail.str());
            return false;
        }
        const auto& driver = sn.pins[driver_pin];
        if (!std::isfinite(driver.ref_slew_ps) || !(driver.ref_slew_ps > 0.0) ||
            !std::isfinite(driver.slew_lower) || !std::isfinite(driver.slew_upper) ||
            !std::isfinite(driver.slew_derate) ||
            std::abs(driver.slew_lower - 0.3) > 1e-6 ||
            std::abs(driver.slew_upper - 0.7) > 1e-6 ||
            std::abs(driver.slew_derate - 1.0) > 1e-6) {
            initialCeffDiagnostic(diagnostic, !std::isfinite(driver.ref_slew_ps) || !(driver.ref_slew_ps > 0.0)
                ? "source_slew" : "source_thresholds", driver_pin,
                initialCeffPinDetail("source", driver_pin, driver));
            return false;
        }
        const int count = net_arcs != nullptr ? static_cast<int>(net_arcs->size())
                                             : static_cast<int>(sn.arcs.size());
        for (int i = 0; i < count; ++i) {
            const int a = net_arcs != nullptr ? (*net_arcs)[i] : i;
            const auto& arc = sn.arcs[a];
            if (arc.net != db_net || arc.kind != ArcKind::Cell) continue;
            // Match electricalWeights' rho_d for the duplicate slew term.
            rho_d = std::max(rho_d, arc.out_slew_load_slope_ps_per_ff);
            if (arc.to != driver_pin) continue;
            const double adjoint = arc_weights[a];
            if (!std::isfinite(adjoint) || adjoint < 0.0 || arc.ceff_drivers.empty()) {
                std::ostringstream detail;
                detail << std::setprecision(17) << "net=" << db_net << " arc=" << a
                       << " from=" << arc.from << " to=" << arc.to << " adjoint=" << adjoint
                       << " RF_curves=" << arc.ceff_drivers.size() << ' '
                       << initialCeffPinDetail("source", driver_pin, driver);
                initialCeffDiagnostic(diagnostic, !std::isfinite(adjoint) || adjoint < 0.0
                    ? "source_adjoint" : "source_missing_curve", driver_pin, detail.str());
                return false;
            }
            for (std::size_t rf = 0; rf < arc.ceff_drivers.size(); ++rf) {
                const auto& curve = arc.ceff_drivers[rf];
                if (!ceff::validDriverTable(curve)) {
                    std::ostringstream detail;
                    detail << std::setprecision(17) << "net=" << db_net << " arc=" << a << " RF_index=" << rf
                           << " in_rf=" << curve.input_rf << " out_rf=" << curve.output_rf
                           << " input_slew_ps=" << curve.input_slew_ps << " ok=" << curve.ok
                           << " cap_knots=" << curve.cap_ff.size() << " delay_knots=" << curve.delay_ps.size()
                           << " slew_knots=" << curve.slew_ps.size() << " adjoint=" << adjoint;
                    initialCeffDiagnostic(diagnostic, "source_invalid_table", driver_pin, detail.str());
                    return false;
                }
            }
            arcs.push_back({arc.ceff_drivers, adjoint});
        }
        if (arcs.empty()) initialCeffDiagnostic(diagnostic, "source_no_incoming_arc", driver_pin,
            "net=" + std::to_string(db_net) + " " + initialCeffPinDetail("source", driver_pin, driver));
        return !arcs.empty();
    }

    // Extend the mapped single-die input without changing its P17 policy.
    void fillCeffDriverInput(int db_net, const std::vector<int>* net_arcs,
                             td::TrunkElectricalInput& out) const {
        const auto& input = nets_[db_net];
        if (input.hbt_terminal >= 0 ||
            (db_net < static_cast<int>(lower_partner_.size()) && lower_partner_[db_net] >= 0) ||
            (db_net < static_cast<int>(upper_partner_.size()) && upper_partner_[db_net] >= 0)) return;
        int driver_pin = -1;
        double rho_d = 0.0;
        if (!collectCeffDriverArcs(db_net, net_arcs, driver_pin, out.drv_arcs, rho_d)) return;
        const auto& driver = imported_.pins[driver_pin];
        const int count = net_arcs != nullptr ? static_cast<int>(net_arcs->size())
                                             : static_cast<int>(imported_.arcs.size());
        out.drv_ok = true;
        if (!ceffSlewExportEnabled() || pin_slew_adjoint_.size() != imported_.pins.size()) return;
        double price = 0.0, duplicate = 0.0;
        for (int i = 0; i < count; ++i) {
            const int a = net_arcs != nullptr ? (*net_arcs)[i] : i;
            const auto& wire = imported_.arcs[a];
            if (wire.net != db_net || wire.kind != ArcKind::Net ||
                wire.from != driver_pin || wire.to < 0 ||
                wire.to >= static_cast<int>(pin_slew_adjoint_.size())) continue;
            const double adjoint = pin_slew_adjoint_[wire.to];
            if (!(adjoint > 0.0)) continue;
            const auto& load = imported_.pins[wire.to];
            if (!std::isfinite(adjoint) || !std::isfinite(load.ref_slew_ps) ||
                !(load.ref_slew_ps > 0.0) || !std::isfinite(load.slew_lower) ||
                !std::isfinite(load.slew_upper) || !std::isfinite(load.slew_derate) ||
                !(load.slew_lower > 0.0 && load.slew_lower < load.slew_upper &&
                  load.slew_upper < 1.0 && load.slew_derate > 0.0)) return;
            const ramp_pole::Thresholds thresholds{driver.slew_lower, driver.slew_upper,
                                                    driver.slew_derate};
            const double scale = slewThresholdScale(driver, load);
            const double tau = ramp_pole::tauForSinkSlew(driver.ref_slew_ps,
                                                       load.ref_slew_ps / scale, thresholds);
            const auto sensitivity = ramp_pole::sinkSlewSensitivity(driver.ref_slew_ps, tau, thresholds);
            const double term = adjoint * scale * sensitivity.d_sd;
            price += term;
            if (trunk_slew_) duplicate += term * rho_d;
        }
        if (std::isfinite(price) && price > 0.0 && std::isfinite(duplicate) && duplicate >= 0.0) {
            out.drv_ceff2 = true;
            out.drv_slew_price = price; out.drv_price_slew_part = duplicate;
        }
    }

    // Initial scoring joins every mandatory-HBT member into one logical RC tree.
    // Stage all changes so an unavailable curve or slew keeps the old linear
    // inputs on both sides, including their original Model-G weights.
    void fillInitialCeffDriverInputs(const std::vector<std::vector<int>>& arcs_by_net,
                                    std::vector<InitialNetTiming>& out,
                                    const ElectricalView* view = nullptr) const {
        const auto& sn = view ? view->snapshot : imported_;
        for (int net = 0; net < static_cast<int>(out.size()); ++net) {
            if (view && view->fixed_modes && !view->fixed_modes->at(net).driver_ceff) continue;
            if (net >= static_cast<int>(nets_.size()) || !out[net].valid) {
                int pin = -1;
                if (net < static_cast<int>(sn.nets.size())) {
                    const auto& map = sn.nets[net];
                    if (map.driver_terminal >= 0 && map.driver_terminal < static_cast<int>(map.terminal_pin.size())) {
                        const int candidate = map.terminal_pin[map.driver_terminal];
                        if (candidate >= 0 && candidate < static_cast<int>(sn.pins.size())) pin = candidate;
                    }
                }
                initialCeffDiagnostic(&out[net], out[net].clock ? "source_clock" : "initial_input",
                    pin, "net=" + std::to_string(net) + " valid=" + std::to_string(out[net].valid) +
                    " owner_nets=" + std::to_string(nets_.size()) + " source_pin=" + std::to_string(pin));
                continue;
            }
            int driver_pin = -1;
            double rho_d = 0.0;
            std::vector<ceff::DriverArc> arcs;
            if (!collectCeffDriverArcs(net, &arcs_by_net[net], driver_pin, arcs, rho_d, &out[net], view)) continue;
            if (net >= static_cast<int>(initial_logical_members_.size()) ||
                !initial_logical_complete_[net]) {
                initialCeffDiagnostic(&out[net], "logical_boundary_incomplete", driver_pin,
                    "net=" + std::to_string(net));
                continue;
            }
            const auto& logical = initial_logical_members_[net];
            int real_sources = 0;
            bool logical_valid = true;
            for (int side : logical) {
                if (side >= static_cast<int>(out.size()) || !out[side].valid ||
                    side >= static_cast<int>(sn.nets.size())) {
                    logical_valid = false; break;
                }
                const int source = sn.nets[side].driver_terminal;
                if (source >= 0 && !nets_[side].isHbtTerminal(source)) ++real_sources;
            }
            if (!logical_valid || real_sources != 1) {
                initialCeffDiagnostic(&out[net], "logical_source_membership", driver_pin,
                    "net=" + std::to_string(net) + " members=" + std::to_string(logical.size()) +
                    " real_sources=" + std::to_string(real_sources));
                continue;
            }
            double price = 0.0;
            std::vector<std::vector<double>> weights;
            bool valid = true;
            for (int side : logical) {
                double side_price = 0.0;
                auto joined = electricalWeights(side, &arcs_by_net[side], driver_pin, &side_price, view);
                if (!joined.valid || !std::isfinite(side_price) || side_price < 0.0) {
                    std::ostringstream detail;
                    detail << std::setprecision(17) << "net=" << net << " side_net=" << side
                           << " source_pin=" << driver_pin << " side_Ps=" << side_price
                           << " logical_Ps_before=" << price << ' ' << joined.driver_ceff_detail;
                    initialCeffDiagnostic(&out[net], !joined.valid
                        ? (joined.driver_ceff_status == "not_requested" ? "electrical_input" : joined.driver_ceff_status.c_str())
                        : (!std::isfinite(side_price) ? "ps_nonfinite" : "ps_negative"),
                        joined.driver_ceff_failure_pin >= 0 ? joined.driver_ceff_failure_pin : driver_pin,
                        detail.str());
                    valid = false; break;
                }
                price += side_price;
                weights.push_back(std::move(joined.sink_weight));
            }
            if (!valid || !std::isfinite(price)) {
                if (valid) {
                    std::ostringstream detail;
                    detail << std::setprecision(17) << "net=" << net << " source_pin=" << driver_pin
                           << " logical_Ps=" << price;
                    initialCeffDiagnostic(&out[net], "ps_nonfinite", driver_pin, detail.str());
                }
                continue;
            }
            if (trunk_slew_)
                for (std::size_t k = 0; k < logical.size(); ++k)
                    out[logical[k]].sink_weight = std::move(weights[k]);
            out[net].driver_arcs = std::move(arcs);
            out[net].driver_slew_price = price;
            out[net].driver_ceff = true;
            out[net].driver_ceff_status = "ready";
            std::size_t transitions = 0;
            for (const auto& arc : out[net].driver_arcs) transitions += arc.transitions.size();
            std::ostringstream detail;
            detail << std::setprecision(17) << "net=" << net << " logical_sides=" << logical.size()
                   << " cell_arcs=" << out[net].driver_arcs.size() << " RF_curves=" << transitions
                   << " logical_Ps=" << price << ' '
                   << initialCeffPinDetail("source", driver_pin, sn.pins[driver_pin]);
            out[net].driver_ceff_detail = detail.str();
        }
    }

    void applyTimingNormalization(double hpwl_um) {
        auto& c = f3dgr::routing_objective::config();
        if (hpwl_um > 0.0) c.reference_wire_um = hpwl_um;
        if (imported_.tns_ps < 0.0 && imported_.wns_ps < 0.0 && hpwl_um > 0.0) {
            c.timing_um_per_ps = 2.5 * hpwl_um / std::fabs(imported_.tns_ps);
            // MYGR_TIMING_PRICE_MULT=k (default unset = 1, no change): scales ONLY timing_um_per_ps (um/ps), the single
            // source read by L-step, pattern DP, maze/sparse search, CoreFlow tree, split dJ (all via routing_objective::config()).
            // wns_weight, congestion, via, HBT untouched.  notes/struct_score_scale.md.
            if (const char* e = std::getenv("MYGR_TIMING_PRICE_MULT")) {
                const double k = std::atof(e);
                const char* sc = std::getenv("MYGR_TIMING_PRICE_SCOPE");   // scope=topn applies k per net in grouped_route.hpp timingUm instead
                if (k > 0.0 && k != 1.0 && !(sc != nullptr && std::string(sc) == "topn")) {
                    const double base = c.timing_um_per_ps;
                    c.timing_um_per_ps = base * k;
                    printf("    [timing-price-mult] k=%.6g base_timing_um_per_ps=%.9g applied=%.9g stages=lstep,pattern,maze,sparse_conn,coreflow_tree,split_dJ,pala_guide (all readers of routing_objective timing_um_per_ps; wns_weight/cong/via/hbt untouched)\n",
                           k, base, c.timing_um_per_ps);
                }
            }
            c.wns_weight = 0.8 * std::fabs(imported_.tns_ps) /
                           std::fabs(imported_.wns_ps);
            if (placeDataEnabled()) applyPlaceData();
        }
    }

    // MYGR_PLACE_DATA=1 (default off): the data/recovery split of MYGR_STA_AFTER_L_DATA at the placement STA, so the initial tree, pass 0,
    // SLT eps and LA read a data scale. notes/investigate/inv-10301010-51_prepass_reach.md. J = wire + lambda_d L_d + lambda_0 L_r;
    // lambda_d = lambda_0 |TNS|/|TNS_d| (lambda_0 keeps MYGR_TIMING_PRICE_MULT), alpha_d = 0.8|TNS_d|/|WNS_d|, rho = lambda_0/lambda_d.
    // No violating async endpoint: nothing changes, so a case without recovery violations is identical with the switch on.
    static bool placeDataEnabled() {
        static const bool on = [] { const char* e = std::getenv("MYGR_PLACE_DATA"); return e != nullptr && std::atoi(e) != 0; }();
        return on;
    }
    void applyPlaceData() {
        auto& c = f3dgr::routing_objective::config();
        const double rate0 = c.timing_um_per_ps, alpha0 = c.wns_weight;
        const EndpointRoles roles = endpointRoles(imported_);
        place_split_ = roles.async_viol > 0 && roles.tns_d < 0.0 && roles.wns_d < 0.0 &&
                       std::getenv("MYGR_TD_SIGMA_PS") == nullptr;   // the sigma loss has no masked walk
        if (place_split_) {
            place_data_ = roles.data;
            place_async_pin_ = roles.async_pin;
            rate0_um_per_ps_ = rate0;
            rate0_wns_weight_ = alpha0;
            place_rho_ = std::fabs(roles.tns_d) / std::fabs(imported_.tns_ps);
            c.timing_um_per_ps = rate0 / place_rho_;
            c.wns_weight = 0.8 * std::fabs(roles.tns_d) / std::fabs(roles.wns_d);
        }
        if (!place_logged_)
            printf("    [place-data] status=%s data_tns_ps=%.1f data_wns_ps=%.1f async_tns_ps=%.1f async_endpoints=%lld async_viol=%lld um_per_ps=%.6g->%.6g wns_weight=%.6g->%.6g rho=%.6g\n",
                   place_split_ ? "ok" : "skipped", roles.tns_d, roles.wns_d, roles.tns_r, roles.async, roles.async_viol,
                   rate0, c.timing_um_per_ps, alpha0, c.wns_weight, place_split_ ? place_rho_ : 1.0);
        place_logged_ = true;
    }
    // Placement form of splitLossBackprop: w_s = w_d,s + rho w_r,s on the imported snapshot. allowed=false, or no split: the plain walk.
    double importedBackprop(const FastTimer& timer, const TimingLossConfig& loss, std::vector<double>& grad, bool allowed) const {
        if (!place_split_ || !allowed || loss.fanin_temperature_ps > 0.0) return timer.backprop(loss, grad);
        const std::vector<char> blocked = timer.cellArcsFrom(place_async_pin_);
        const double data_loss = timer.backprop(loss, grad, &place_data_, 1, &blocked);
        TimingLossConfig recovery = loss;
        recovery.wns_weight = rate0_wns_weight_;
        std::vector<double> reset_grad;
        const double recovery_loss = timer.backprop(recovery, reset_grad, &place_data_, 0, &blocked);
        for (std::size_t a = 0; a < grad.size() && a < reset_grad.size(); ++a) grad[a] += place_rho_ * reset_grad[a];
        return data_loss + place_rho_ * recovery_loss;
    }

    // One authority for terminal loads, timing-arc adjoints, and the cell
    // load price. It deliberately does not inspect db nets, access points,
    // technology, or physical pin order.
    InitialNetTiming electricalWeights(
        int db_net, const std::vector<int>* net_arcs,
        int logical_source_pin = -1, double* logical_slew_price = nullptr,
        const ElectricalView* view = nullptr) const {
        const auto& sn = view ? view->snapshot : imported_;
        const auto& arc_weights = view ? view->arc_weights : trunk_arc_weights_;
        const auto& slew_adjoints = view ? view->slew_adjoints : pin_slew_adjoint_;
        InitialNetTiming out;
        if (logical_slew_price != nullptr) *logical_slew_price = 0.0;
        if (!configured_ || db_net < 0 ||
            db_net >= static_cast<int>(sn.nets.size()) ||
            arc_weights.size() != sn.arcs.size()) {
            if (logical_source_pin >= 0) initialCeffDiagnostic(&out, "electrical_input", -1,
                "net=" + std::to_string(db_net) + " arc_weights=" + std::to_string(arc_weights.size()) +
                " arcs=" + std::to_string(sn.arcs.size()));
            return out;
        }
        const bool logical = logical_source_pin >= 0;
        if (logical && (logical_source_pin >= static_cast<int>(sn.pins.size()) ||
            slew_adjoints.size() != sn.pins.size())) {
            initialCeffDiagnostic(&out, logical_source_pin >= static_cast<int>(sn.pins.size())
                ? "logical_source_mapping" : "sink_slew_adjoint_size", -1,
                "source_pin=" + std::to_string(logical_source_pin) +
                " slew_adjoints=" + std::to_string(slew_adjoints.size()) +
                " pins=" + std::to_string(sn.pins.size()));
            return out;
        }
        const auto& map = sn.nets[db_net];
        out.cap_ff.assign(map.terminal_pin.size(), 0.0);
        out.sink_weight.assign(map.terminal_pin.size(), 0.0);
        out.mapped.assign(map.terminal_pin.size(), 0);
        out.driver_terminal = map.driver_terminal;
        out.driver_slack_ps = driverSlackPs(db_net);
        if (view && map.driver_terminal >= 0 && map.driver_terminal < int(map.terminal_pin.size())) {
            const int pin = map.terminal_pin[map.driver_terminal];
            if (pin >= 0 && pin < int(sn.pins.size())) out.driver_slack_ps = sn.pins[pin].ref_slack_ps;
        }
        out.clock = map.clock;
        auto& weights = out.sink_weight;
        const int arc_count = net_arcs != nullptr
                                  ? static_cast<int>(net_arcs->size())
                                  : static_cast<int>(sn.arcs.size());
        int last_slew_pin = -1, last_slew_arc = -1;
        double last_adjoint = 0.0, last_scale = 0.0, last_tau = 0.0, last_dsd = 0.0, last_dtau = 0.0;
        auto sink_detail = [&](int arc, int pin) {
            std::ostringstream detail;
            detail << std::setprecision(17) << "net=" << db_net << " arc=" << arc;
            if (logical) detail << ' ' << initialCeffPinDetail("source", logical_source_pin,
                                                             sn.pins[logical_source_pin]);
            if (pin >= 0 && pin < static_cast<int>(sn.pins.size()))
                detail << ' ' << initialCeffPinDetail("sink", pin, sn.pins[pin]);
            if (logical_slew_price != nullptr) detail << " accumulated_Ps=" << *logical_slew_price;
            return detail.str();
        };
        // Model G.2 (V2_MATH_MODELS.md): sink slew F(s_d, E) of the
        // evaluator's dmp_ceff_elmore load model (ramp through one pole at
        // the Elmore delay, library slew thresholds).  rho_d = d s_d / d C
        // of the driving cell arcs from the Liberty output-slew table.
        double rho_d = 0.0;
        if (trunk_slew_) {
            for (int i = 0; i < arc_count; ++i) {
                const int a = net_arcs != nullptr ? (*net_arcs)[i] : i;
                const auto& arc = sn.arcs[a];
                if (arc.net == db_net && arc.kind == ArcKind::Cell)
                    rho_d = std::max(rho_d, arc.out_slew_load_slope_ps_per_ff);
            }
        }
        for (int i = 0; i < arc_count; ++i) {
            const int a = net_arcs != nullptr ? (*net_arcs)[i] : i;
            const auto& arc = sn.arcs[a];
            if (arc.net != db_net) continue;
            if (arc.kind == ArcKind::Net) {
                if (arc.sink >= 0 && arc.sink < static_cast<int>(weights.size())) {
                    if (logical && db_net < static_cast<int>(nets_.size()) &&
                        nets_[db_net].isHbtTerminal(arc.sink)) continue;
                    if (logical && (!std::isfinite(arc_weights[a]) ||
                        arc_weights[a] < 0.0)) {
                        std::ostringstream detail;
                        detail << std::setprecision(17) << sink_detail(a, arc.to)
                               << " terminal=" << arc.sink << " net_adjoint=" << arc_weights[a];
                        initialCeffDiagnostic(&out, "sink_net_adjoint",
                            arc.to >= 0 && arc.to < static_cast<int>(sn.pins.size()) ? arc.to : -1,
                            detail.str());
                        return out;
                    }
                    weights[arc.sink] += arc_weights[a];
                    // Model G.2: E_k from F(s_d, E_k) = s_k at the reference;
                    // w_k += A_k dF/dE, p += A_k dF/ds_d rho_d.
                    const int source = logical ? logical_source_pin : arc.from;
                    if ((trunk_slew_ || logical_slew_price != nullptr) && arc.to >= 0 &&
                        arc.to < (int)slew_adjoints.size() && arc.from >= 0 &&
                        source >= 0 && source < (int)sn.pins.size()) {
                        const double adjoint = slew_adjoints[arc.to];
                        if (logical && (!std::isfinite(adjoint) || adjoint < 0.0)) {
                            std::ostringstream detail;
                            detail << std::setprecision(17) << sink_detail(a, arc.to) << " A_k=" << adjoint;
                            initialCeffDiagnostic(&out, "sink_slew_adjoint", arc.to, detail.str());
                            return out;
                        }
                        if (!(adjoint > 0.0)) continue;
                        const double sk = sn.pins[arc.to].ref_slew_ps;
                        const double sd = sn.pins[source].ref_slew_ps;
                        const auto& load = sn.pins[arc.to];
                        if (logical && (!std::isfinite(sk) || !(sk > 0.0) ||
                            !std::isfinite(load.slew_lower) || !std::isfinite(load.slew_upper) ||
                            !std::isfinite(load.slew_derate) || !(load.slew_lower > 0.0 &&
                            load.slew_lower < load.slew_upper && load.slew_upper < 1.0 &&
                            load.slew_derate > 0.0))) {
                            std::ostringstream detail;
                            detail << std::setprecision(17) << sink_detail(a, arc.to) << " A_k=" << adjoint;
                            initialCeffDiagnostic(&out, !std::isfinite(sk) || !(sk > 0.0)
                                ? "sink_slew" : "sink_thresholds", arc.to, detail.str());
                            return out;
                        }
                        if (sd > 0.0 && sk > 0.0) {
                            const auto& driver = sn.pins[source];
                            const ramp_pole::Thresholds slew_th{
                                driver.slew_lower, driver.slew_upper,
                                driver.slew_derate};
                            const double scale = slewThresholdScale(driver, load);
                            const double tau = ramp_pole::tauForSinkSlew(sd, sk / scale, slew_th);
                            const auto sens = ramp_pole::sinkSlewSensitivity(sd, tau, slew_th);
                            // The shared central difference can be slightly
                            // negative at the zero-pole boundary. Keep that
                            // same finite derivative; the complete Ps is
                            // checked before adopting either side's inputs.
                            if (logical && (!std::isfinite(scale) || !(scale > 0.0) ||
                                !std::isfinite(tau) || !std::isfinite(sens.d_tau) ||
                                !std::isfinite(sens.d_sd))) {
                                std::ostringstream detail;
                                detail << std::setprecision(17) << sink_detail(a, arc.to) << " A_k=" << adjoint
                                       << " scale=" << scale << " tau=" << tau
                                       << " dsd=" << sens.d_sd << " dtau=" << sens.d_tau;
                                initialCeffDiagnostic(&out, !std::isfinite(scale) || !(scale > 0.0)
                                    ? "sink_scale" : (!std::isfinite(tau) ? "sink_tau" : "sink_sensitivity"),
                                    arc.to, detail.str());
                                return out;
                            }
                            if (trunk_slew_) {
                                weights[arc.sink] += adjoint * scale * sens.d_tau;
                                out.driver_load_price += adjoint * scale * sens.d_sd * rho_d;
                            }
                            if (logical_slew_price != nullptr)
                                *logical_slew_price += adjoint * scale * sens.d_sd;
                            if (logical) {
                                last_slew_pin = arc.to; last_slew_arc = a;
                                last_adjoint = adjoint; last_scale = scale; last_tau = tau;
                                last_dsd = sens.d_sd; last_dtau = sens.d_tau;
                            }
                        }
                    }
                }
            } else {
                out.driver_load_price += arc_weights[a] * arc.load_slope_ps_per_ff;
            }
        }
        for (int j = 0; j < static_cast<int>(map.terminal_pin.size()); ++j) {
            const int pin = map.terminal_pin[j];
            if (pin >= 0 && pin < static_cast<int>(sn.pin_cap_ff.size()))
                out.cap_ff[j] = std::max(0.0, sn.pin_cap_ff[pin]);
            out.mapped[j] = pin >= 0 && pin < static_cast<int>(sn.pins.size()) &&
                            pin < static_cast<int>(sn.pin_cap_ff.size());
            if (!out.mapped[j]) out.cap_ff[j] = out.sink_weight[j] = 0.0;
            if (j == map.driver_terminal) out.sink_weight[j] = 0.0;
        }
        if (logical && logical_slew_price != nullptr) {
            std::ostringstream detail;
            detail << std::setprecision(17) << sink_detail(last_slew_arc, last_slew_pin);
            if (last_slew_pin >= 0) detail << " last_A_k=" << last_adjoint << " scale=" << last_scale
                << " tau=" << last_tau << " dsd=" << last_dsd << " dtau=" << last_dtau;
            out.driver_ceff_detail = detail.str();
        }
        out.valid = !map.terminal_pin.empty();
        return out;
    }

    // Adjoint of the implemented delay model, including the cell's input
    // slew dependence. Output-load sensitivities remain on cell arcs.
    double routeBackprop(std::vector<double>& grad, bool all_endpoints = false,
                         std::vector<double>* raw = nullptr) const {
        const double value = timer_.backprop(pala_loss_, grad, all_endpoints ? nullptr : bp_mask_, bp_keep_, bp_block_);
        if (raw) *raw = grad;
        if ((!consistent_ && !f3dgr::routing_objective::config().enabled) ||
            calibration_fast_delay_.empty()) return value;
        std::vector<double> slope(snapshot_.arcs.size(), 0.0);
        for (int a = 0; a < static_cast<int>(snapshot_.arcs.size()); ++a) {
            const auto& arc = snapshot_.arcs[a];
            if (arc.kind != ArcKind::Cell || arc.from < 0 ||
                arc.from >= static_cast<int>(net_arc_into_.size())) continue;
            const int b = net_arc_into_[arc.from];
            if (b < 0) continue;
            const auto& in = snapshot_.arcs[b];
            if (!netModelled(in.net) || in.sink < 0) continue;
            const double beta = periSlewBeta(snapshot_.pins[in.from],
                                             snapshot_.pins[arc.from]);
            slope[a] = slew_slope_ * periSlew(
                elmorePs(in.net, in.sink), calibration_fast_delay_[b],
                snapshot_.pins[arc.from].ref_slew_ps, beta).d_elmore;
        }
        grad = foldInputSlewAdjoints(snapshot_.arcs, grad, net_arc_into_, slope);
        return value;
    }

    void refreshMazeRcPrices() {
        auto& cfg = td::palaTiming();
        maze_price_segments_.assign(nets_.size(), {});
        maze_price_pin_weights_.assign(nets_.size(), {});
        for (int net = 0; net < static_cast<int>(nets_.size()); ++net) {
            if (!tree_ok_[net] || net >= static_cast<int>(cfg.nets.size()) || !cfg.nets[net].active) continue;
            const auto& w = cfg.nets[net];
            std::vector<double> weights(trees_[net].pin_node.size(), 0.0);
            for (std::size_t i = 0; i < w.sink_terminal.size(); ++i) {
                const int j = w.sink_terminal[i];
                if (j < 0 || j >= static_cast<int>(nets_[net].problem_to_db.size())) continue;
                const int k = nets_[net].problem_to_db[j];
                if (k >= 0 && k < static_cast<int>(weights.size())) weights[k] += w.sink_weight[i];
            }
            auto g = rcGradient(trees_[net], weights, 0.0);
            maze_price_pin_weights_[net] = weights;
            for (double& c : g.g_c_ps_per_ff) c += w.reff_wtot + kPsPerOhmFf*w.q_root;
            const auto& nodes = trees_[net].nodes;
            auto& segments = maze_price_segments_[net];
            segments.reserve(nodes.size() > 0 ? nodes.size()-1 : 0);
            for (int v = 1; v < static_cast<int>(nodes.size()); ++v)
                segments.push_back({nodes[nodes[v].parent].at,nodes[v].at,
                    {g.g_r_ps_per_ohm[v],g.g_c_ps_per_ff[v]}});
        }
        cfg.maze_rc_price = [this](int routed_net, int first, int second) {
            std::array<double,2> price{0.0,0.0};
            if (routed_net < 0 || routed_net >= static_cast<int>(routedb::nets.size()) || first < 0 || second < 0)
                return price;
            const int net = routedb::nets[routed_net].original_net_id;
            if (net < 0 || net >= static_cast<int>(maze_price_segments_.size())) return price;
            const auto a = IDX_decode(first), b = IDX_decode(second);
            const GridNode endpoints[2] = {{a.l+1,a.x,a.y},{b.l+1,b.x,b.y}};
            const auto covers = [](const GridNode& p, const GridNode& x, const GridNode& y) {
                return p.layer >= std::min(x.layer,y.layer) && p.layer <= std::max(x.layer,y.layer) &&
                    p.x >= std::min(x.x,y.x) && p.x <= std::max(x.x,y.x) &&
                    p.y >= std::min(x.y,y.y) && p.y <= std::max(x.y,y.y);
            };
            for (const auto& segment : maze_price_segments_[net]) {
                if (covers(endpoints[0],segment.first,segment.second) &&
                    covers(endpoints[1],segment.first,segment.second)) {
                    price = segment.price;
                    break;
                }
            }
            return price;
        };
        cfg.maze_reconnect_model = [this](int routed_net,int first,int second,
                const std::vector<int>& sources,const std::vector<int>& sinks) {
            RcReconnectModel invalid;
            if (routed_net<0 || routed_net>=int(routedb::nets.size()) || first<0 || second<0)
                return invalid;
            const int net=routedb::nets[routed_net].original_net_id;
            if (net<0 || net>=int(maze_price_pin_weights_.size()) || !tree_ok_[net] ||
                maze_price_pin_weights_[net].empty()) return invalid;
            auto point=[](int encoded) { const auto c=IDX_decode(encoded);return GridNode{c.l+1,c.x,c.y}; };
            std::vector<GridNode> a,b;a.reserve(sources.size());b.reserve(sinks.size());
            for (int p:sources) a.push_back(point(p));
            for (int p:sinks) b.push_back(point(p));
            const auto& w=td::palaTiming().nets[net];
            return buildRcReconnectModel(trees_[net],maze_price_pin_weights_[net],
                w.reff_wtot+kPsPerOhmFf*w.q_root,tech_,point(first),point(second),a,b);
        };
        cfg.prepare_pala_connections = [this](int net) -> td::PalaTimingConfig::ConnectionQuery {
            if (net<0 || net>=int(maze_price_pin_weights_.size()) || !tree_ok_[net] ||
                maze_price_pin_weights_[net].empty()) return {};
            const auto& w=td::palaTiming().nets[net];
            auto index=std::make_shared<RcPlanarReconnectIndex>(trees_[net],maze_price_pin_weights_[net],
                w.reff_wtot+kPsPerOhmFf*w.q_root,tech_);
            return [index](int die,int x0,int y0,int x1,int y1) { return index->model(die,x0,y0,x1,y1); };
        };
        cfg.pala_connection_model = [this](int net,int die,int x0,int y0,int x1,int y1) {
            return palaConnectionModel(net,die,x0,y0,x1,y1);
        };
    }

    RcReconnectModel palaConnectionModel(int net,int die,int x0,int y0,int x1,int y1) const {
        RcReconnectModel result;
        if (net<0 || net>=int(maze_price_pin_weights_.size()) || !tree_ok_[net] ||
            maze_price_pin_weights_[net].empty() || ((x0!=x1)&&(y0!=y1)) || (x0==x1&&y0==y1))
            return result;
        std::set<int> layers;
        for (std::size_t v=1;v<trees_[net].nodes.size();++v) {
            const auto& b=trees_[net].nodes[v];const auto& a=trees_[net].nodes[b.parent];
            if (a.at.layer!=b.at.layer || tech_.layers[a.at.layer].die!=die) continue;
            if ((x0==x1 && a.at.x==x0 && b.at.x==x0 &&
                 std::max(std::min(a.at.y,b.at.y),std::min(y0,y1))<std::min(std::max(a.at.y,b.at.y),std::max(y0,y1))) ||
                (y0==y1 && a.at.y==y0 && b.at.y==y0 &&
                 std::max(std::min(a.at.x,b.at.x),std::min(x0,x1))<std::min(std::max(a.at.x,b.at.x),std::max(x0,x1))))
                layers.insert(a.at.layer);
        }
        const auto& w=td::palaTiming().nets[net];
        for (int layer:layers) {
            const GridNode a{layer,x0,y0},b{layer,x1,y1};
            auto candidate=buildRcReconnectModel(trees_[net],maze_price_pin_weights_[net],
                w.reff_wtot+kPsPerOhmFf*w.q_root,tech_,a,b,{a},{b});
            if (!candidate.valid) continue;
            // Multiple physical bridges at the same planar coordinates do
            // not define an unambiguous seed-edge electrical boundary.
            if (result.valid) return RcReconnectModel{};
            result=std::move(candidate);
        }
        return result;
    }

    void refreshCurrentWeights(bool refresh_initial = false) {
        if (!consistent_ && !f3dgr::routing_objective::config().enabled) return;
        auto& cfg = td::palaTiming();
        if (cfg.nets.size() != nets_.size()) cfg.nets.assign(nets_.size(), {});
        std::vector<double> grad;
        std::vector<double> data_grad;
        std::vector<double> raw;
        const bool split = (data_view_ || place_split_) && splitLossBackprop(grad, data_grad, refresh_initial ? &raw : nullptr);
        if (!split) routeBackprop(grad, false, refresh_initial ? &raw : nullptr);
        fillPalaWeights(snapshot_, grad, true);
        keepCriticalFraction(pala_top_frac_);
        if (split) fillDataScore(data_grad);
        if (f3dgr::routing_objective::config().enabled) refreshMazeRcPrices();
        if (refresh_initial) refreshInitialElectricalInputs(raw);
        probeCrit("weights_refresh");
    }

    // Recovery/removal check pins: snapshot has no check role, so the Liberty pin name decides. MYGR_ASYNC_PINS, default RN,SN
    // [M Nangate45 DFFR/DFFS; ariane136 21405 RN loads]. Other libraries must set it.
    static bool asyncEndpoint(const std::string& pin_name) {
        static const std::vector<std::string> names = [] {
            const char* e = std::getenv("MYGR_ASYNC_PINS");
            std::istringstream in(e != nullptr ? e : "RN,SN");
            std::vector<std::string> v;
            for (std::string x; std::getline(in, x, ',');) if (!x.empty()) v.push_back(x);
            return v;
        }();
        const std::size_t at = pin_name.rfind('/');
        const std::string port = at == std::string::npos ? pin_name : pin_name.substr(at + 1);
        return std::find(names.begin(), names.end(), port) != names.end();
    }
    struct EndpointRoles {
        std::vector<char> data, async_pin;   // per pin: data[v] = 0 on async endpoints; async_pin[v] = RN/SN by name
        double tns_d = 0.0, wns_d = 0.0, tns_r = 0.0;
        long long async = 0, async_viol = 0;
    };
    static EndpointRoles endpointRoles(const TimingSnapshot& sn) {
        EndpointRoles out;
        out.data.assign(sn.pins.size(), 1);
        out.async_pin.assign(sn.pins.size(), 0);
        for (std::size_t v = 0; v < sn.pins.size(); ++v) {
            const auto& p = sn.pins[v];
            const bool async = asyncEndpoint(p.name);
            out.async_pin[v] = async ? 1 : 0;
            if (!p.endpoint || !std::isfinite(p.ref_slack_ps)) continue;
            out.data[v] = async ? 0 : 1;
            out.async += async ? 1 : 0;
            if (p.ref_slack_ps >= 0.0) continue;
            if (async) { out.tns_r += p.ref_slack_ps; ++out.async_viol; }
            else { out.tns_d += p.ref_slack_ps; out.wns_d = std::min(out.wns_d, p.ref_slack_ps); }
        }
        return out;
    }
    // J = wire + lambda_d L_d + lambda_0 L_r [um], with L_d = TNS_d + alpha_d softWNS_d over data endpoints and L_r the same over
    // recovery endpoints at the placement rates. lambda_d = 2.5 HPWL/|TNS_d|, alpha_d = 0.8|TNS_d|/|WNS_d| at this STA view.
    // One price per net needs one weight, so with common rate lambda_d: w_s = w_d,s + (lambda_0/lambda_d) w_r,s. False = view unusable.
    // Async -> Q cell arcs are blocked in both walks: without that, a data endpoint launched by a DFFR climbs RN/SN into the reset
    // net (ariane136 W = alpha + 35085 with 21405 sinks, all RN/SN) and the reset net takes lambda_d. Rates stay at the placement
    // split unless data_view_ (staAfterL with MYGR_STA_AFTER_L_DATA) re-derives them at this view.
    bool splitLossBackprop(std::vector<double>& grad, std::vector<double>& data_grad,
                           std::vector<double>* raw = nullptr) {
        auto& c = f3dgr::routing_objective::config();
        if (!c.enabled || pala_loss_.fanin_temperature_ps > 0.0 || !(c.reference_wire_um > 0.0)) return false;
        const EndpointRoles roles = endpointRoles(snapshot_);
        const double tns_d = roles.tns_d, wns_d = roles.wns_d, tns_r = roles.tns_r;
        const long long n_async = roles.async;
        std::vector<char> data = roles.data;
        if (!(tns_d < 0.0) || !(wns_d < 0.0)) {
            printf("    [sta-data] status=skipped reason=no_data_violation async=%lld\n", n_async);
            return false;
        }
        if (!(rate0_um_per_ps_ > 0.0)) { rate0_um_per_ps_ = c.timing_um_per_ps; rate0_wns_weight_ = c.wns_weight; }
        const double lambda_d = data_view_ ? 2.5 * c.reference_wire_um / std::fabs(tns_d) : c.timing_um_per_ps;
        const double alpha_d = data_view_ ? 0.8 * std::fabs(tns_d) / std::fabs(wns_d) : c.wns_weight;
        const double rho = rate0_um_per_ps_ / lambda_d;
        const TimingLossConfig saved = pala_loss_;
        const std::vector<char> blocked = timer_.cellArcsFrom(roles.async_pin);
        bp_block_ = &blocked;
        bp_mask_ = &data;
        bp_keep_ = 1; pala_loss_.wns_weight = alpha_d;
        routeBackprop(data_grad, false, raw);
        grad = data_grad;
        if (n_async > 0) {
            std::vector<double> reset_grad;
            std::vector<double> reset_raw;
            bp_keep_ = 0; pala_loss_.wns_weight = rate0_wns_weight_;
            routeBackprop(reset_grad, false, raw ? &reset_raw : nullptr);
            for (std::size_t a = 0; a < grad.size() && a < reset_grad.size(); ++a) grad[a] += rho * reset_grad[a];
            if (raw) for (std::size_t a = 0; a < raw->size(); ++a) (*raw)[a] += rho * reset_raw.at(a);
        }
        bp_mask_ = nullptr; bp_keep_ = 1; bp_block_ = nullptr;
        pala_loss_ = saved;
        pala_loss_.wns_weight = alpha_d;
        c.timing_um_per_ps = lambda_d;
        c.wns_weight = alpha_d;
        auto& cfg = td::palaTiming();
        if (cfg.gamma != 0.0) cfg.gamma = c.pala_cost_per_um * lambda_d;
        printf("    [sta-data] status=ok data_tns_ps=%.1f data_wns_ps=%.1f async_tns_ps=%.1f async_endpoints=%lld um_per_ps=%.6g->%.6g wns_weight=%.6g->%.6g rho=%.6g\n",
               tns_d, wns_d, tns_r, n_async, rate0_um_per_ps_, lambda_d, rate0_wns_weight_, alpha_d, rho);
        return true;
    }
    // p_n = lambda_d * [1e-3 W_d r (C + c HPWL/2) + reff_d c], the per-um form of keepCriticalFraction's value, on data adjoints only.
    void fillDataScore(const std::vector<double>& data_grad) {
        const auto& cfg = td::palaTiming();
        const double lambda = f3dgr::routing_objective::config().timing_um_per_ps;
        std::vector<double> wd(cfg.nets.size(), 0.0), reff(cfg.nets.size(), 0.0);
        for (std::size_t a = 0; a < snapshot_.arcs.size() && a < data_grad.size(); ++a) {
            const auto& arc = snapshot_.arcs[a];
            if (arc.net < 0 || arc.net >= static_cast<int>(wd.size()) || data_grad[a] == 0.0) continue;
            if (arc.kind == ArcKind::Net) wd[arc.net] += data_grad[a];
            else reff[arc.net] += data_grad[a] * arc.load_slope_ps_per_ff;
        }
        auto& score = crit_real_len::netScore();
        score.assign(cfg.nets.size(), 0.0);
        for (std::size_t net = 0; net < cfg.nets.size(); ++net) {
            const auto& w = cfg.nets[net];
            if (!w.active || w.sinks.empty() || !(wd[net] > 0.0)) continue;
            const int die = td::palaDie(w.driver[0]);
            int x0 = w.driver[1], x1 = x0, y0 = w.driver[2], y1 = y0;
            double cap = 0.0;
            for (std::size_t s = 0; s < w.sinks.size(); ++s) {
                cap += w.sink_cap_ff[s];
                x0 = std::min(x0, w.sinks[s][1]); x1 = std::max(x1, w.sinks[s][1]);
                y0 = std::min(y0, w.sinks[s][2]); y1 = std::max(y1, w.sinks[s][2]);
            }
            const double hpwl = td::palaEdgeLengthUm(cfg, x0, y0, x1, y1);
            if (!(hpwl > 0.0)) continue;
            const double wire_c = cfg.die_c_est[die] * hpwl;
            score[net] = lambda * (1e-3 * wd[net] * cfg.die_r_est[die] * (cap + wire_c / 2.0) + reff[net] * cfg.die_c_est[die]);
        }
    }
    // Reuse the already-calibrated routed snapshot and its RAW arc adjoints.
    // electricalWeights applies the ramp-pole slew chain rule once; supplying
    // routeBackprop's folded net weights here would count that dependence twice.
    void refreshInitialElectricalInputs(const std::vector<double>& raw) {
        if (initial_tree_inputs_.empty()) return;
        if (!snapshot_.valid || raw.size() != snapshot_.arcs.size() ||
            snapshot_.passive_hbt != imported_.passive_hbt ||
            snapshot_.nets.size() != initial_tree_inputs_.size())
            throw std::runtime_error("routed electrical refresh has incompatible snapshot");
        const double begin = elapsed_time();
        std::vector<double> slew(snapshot_.pins.size(), 0.0);
        for (std::size_t a = 0; a < raw.size(); ++a) {
            if (!std::isfinite(raw[a]) || raw[a] < 0.0)
                throw std::runtime_error("routed electrical refresh has invalid adjoint");
            const auto& arc = snapshot_.arcs[a];
            if (arc.kind == ArcKind::Cell && arc.from >= 0 && arc.from < int(slew.size()))
                slew[arc.from] += raw[a] * std::max(0.0, arc.slew_slope);
        }
        const ElectricalView view{snapshot_, raw, slew, &initial_tree_inputs_};
        std::vector<InitialNetTiming> next(initial_tree_inputs_.size());
        for (int n = 0; n < int(next.size()); ++n) {
            next[n] = electricalWeights(n, &arcs_by_net_.at(n), -1, nullptr, &view);
            next[n].valid = next[n].valid && !next[n].clock;
        }
        fillInitialCeffDriverInputs(arcs_by_net_, next, &view);
        std::vector<char> seen(next.size(), 0);
        int published = 0, retained = 0, ceff_sources = 0;
        double old_ps = 0.0, new_ps = 0.0;
        for (int n = 0; n < int(next.size()); ++n) {
            if (seen[n] || !initial_tree_inputs_[n].valid || initial_tree_inputs_[n].clock) continue;
            const auto& known = initialTreeLogicalMembers(n);
            const std::vector<int> members = known.empty() ? std::vector<int>{n} : known;
            bool valid = true;
            for (int side : members) {
                seen.at(side) = 1;
                const auto& before = initial_tree_inputs_.at(side);
                const auto& after = next.at(side);
                const auto& old_map = imported_.nets.at(side);
                const auto& map = snapshot_.nets.at(side);
                if (map.driver_terminal != old_map.driver_terminal ||
                    map.terminal_pin.size() != old_map.terminal_pin.size())
                    throw std::runtime_error("routed electrical refresh changed terminal identity");
                for (std::size_t t = 0; t < map.terminal_pin.size(); ++t) {
                    const int p = map.terminal_pin[t], q = old_map.terminal_pin[t];
                    if ((p < 0) != (q < 0) || (p >= 0 &&
                        snapshot_.pins.at(p).name != imported_.pins.at(q).name))
                        throw std::runtime_error("routed electrical refresh changed pin identity");
                }
                valid = valid && before.valid && after.valid &&
                    before.driver_ceff == after.driver_ceff && before.mapped == after.mapped;
            }
            if (!valid) {
                ++retained;
                if (retained <= 3)
                    printf("    [sta-electrical-retained] net=%d status=%s complete_unit_kept=1\n",
                           n, next[n].driver_ceff_status.c_str());
                continue; // Keep the entire old logical unit, never mix epochs.
            }
            for (int side : members) {
                auto& before = initial_tree_inputs_[side];
                auto& after = next[side];
                if (before.driver_ceff) {
                    ++ceff_sources; old_ps += before.driver_slew_price;
                    new_ps += after.driver_slew_price;
                }
                // Initial ranking metadata is not a route-bound score input.
                after.driver_tns_ps = before.driver_tns_ps;
                after.driver_tns_valid = before.driver_tns_valid;
                after.driver_on_worst_path = before.driver_on_worst_path;
                before = std::move(after);
                ++published;
            }
        }
        sta_pushed_ = true;
        printf("    [sta-electrical-refresh] nets=%d ceff_sources=%d retained_units=%d source_slew_price=%.9g->%.9g seconds=%.6f reference=existing_routed_snapshot\n",
               published, ceff_sources, retained, old_ps, new_ps, elapsed_time()-begin);
    }

    // Refreshed w_s into the frozen inputs of evaluate(). Terminal weights copy; cell adjoints of the source scale by the net's
    // new/old sum_s w_s, since arc-level adjoints are not rebuilt (limit: first-order, ceff arc mix stays at placement).
    void pushRefreshedWeights() {
        const auto& cfg = td::palaTiming();
        int nets = 0, moved = 0, born = 0;
        double sum_old = 0.0, sum_new = 0.0;
        for (std::size_t net = 0; net < initial_tree_inputs_.size() && net < cfg.nets.size(); ++net) {
            auto& in = initial_tree_inputs_[net];
            const auto& w = cfg.nets[net];
            if (!in.valid || in.clock || w.sinks.empty() || w.sink_terminal.size() != w.sink_weight.size()) continue;
            double was = 0.0, now = 0.0;
            for (std::size_t s = 0; s < w.sink_terminal.size(); ++s) {
                const int t = w.sink_terminal[s];
                if (t < 0 || t >= static_cast<int>(in.sink_weight.size()) || t == in.driver_terminal || !in.mapped[t]) continue;
                const double x = w.sink_weight[s];
                if (!std::isfinite(x) || x < 0.0) continue;
                was += in.sink_weight[t]; now += x;
                in.sink_weight[t] = x;
            }
            ++nets; moved += was != now ? 1 : 0;
            sum_old += was; sum_new += now;
            if (was > 0.0) {
                const double k = now / was;
                for (auto& arc : in.driver_arcs) arc.delay_adjoint *= k;
                in.driver_slew_price *= k;
                in.driver_load_price *= k;
            } else if (now > 0.0) {
                ++born;
                for (auto& arc : in.driver_arcs) arc.delay_adjoint = now / in.driver_arcs.size();
                in.driver_load_price = w.reff_wtot;
            }
        }
        sta_pushed_ = true;
        printf("    [sta-push] nets=%d moved=%d born=%d sum_w=%.1f->%.1f inputs=refreshed\n", nets, moved, born, sum_old, sum_new);
        fflush(stdout);
    }

    // Q2-M2 (MYGR_SHARE_EXACT_GATE): app.cpp clears the PALA reference gate before
    // Maze; the share gate needs the route-bound gate (no synthesized stubs) once.
    // Returns true when this call installed it (caller then clears it again).
public:
    bool ensureReferenceGateForShareCheck() {
        auto& cfg = td::palaTiming();
        if (cfg.reference_validate) return false;
        if (!bound_ && !bind("share_exact_gate_rebind")) return false;
        installReferenceGate(false);
        return true;
    }
private:

    void installReferenceGate(bool synthesize_access) {
        gate_synth_access_ = synthesize_access;
        auto& cfg = td::palaTiming();
        cfg.reference_prepare = [this]() {
            if (gate_pending_) throw std::logic_error("nested reference publication");
            // An out-of-band best-checkpoint restore changes the route epoch.
            // Rebind once there; normal accepted batches reuse unchanged nets.
            if (graph::canonical_route_graph_cpu.epoch != reference_epoch_) {
                if (!bind("reference_gate_resync")) return false;
                refreshCurrentWeights();
            }
            return bound_;
        };
        cfg.reference_unmodelled = [this](const std::vector<int>& nets) {
            return unmodelledPublishedNets(nets);
        };
        cfg.reference_validate = [this](const std::vector<int>& nets, double overflow_delta, double non_timing_um) {
            return validatePublishedTiming(nets, overflow_delta, non_timing_um);
        };
        cfg.reference_finish = [this](bool committed) { finishPublishedTiming(committed); };
    }

    struct GateTreeBackup {
        int net = -1;
        RouteRcTree tree;
        char ok = false;
        double extra = 0.0;
    };

    // PALA may propose thousands of nets at once. Restore invalid individual
    // proposals first, so one unbuildable tree cannot veto unrelated changes.
    std::vector<int> unmodelledPublishedNets(const std::vector<int>& changed) {
        std::vector<int> bad;
        const bool saved = synth_stubs_; synth_stubs_ = gate_synth_access_;
        for (int net : changed) {
            RouteRcTree tree;
            const bool modelled = netModelled(net);
            const auto status = modelled ? buildTree(net, tree) : RcTreeStatus::InvalidInput;
            if (!modelled || status != RcTreeStatus::Ok) {
                if (LOG && bad.size() < 5)
                    printf("    [td-reference-unmodelled] net=%d name=%s incumbent_modelled=%d candidate_status=%d\n",
                           net, net >= 0 && net < static_cast<int>(db::nets.size()) ? db::nets[net].name.c_str() : "invalid",
                           modelled, static_cast<int>(status));
                bad.push_back(net);
                if (net >= 0 && net < static_cast<int>(nets_.size())) {
                    if (lower_partner_[net] >= 0) bad.push_back(lower_partner_[net]);
                    if (upper_partner_[net] >= 0) bad.push_back(upper_partner_[net]);
                }
            }
        }
        synth_stubs_ = saved;
        if (imported_.passive_hbt) expandPassiveMembers(bad);
        std::sort(bad.begin(), bad.end());
        bad.erase(std::unique(bad.begin(), bad.end()), bad.end());
        return bad;
    }

    bool validatePublishedTiming(std::vector<int> changed, double overflow_delta,
                                 double non_timing_delta_um) {
        const int mi_request = gate_mi_net_;  // one-shot, consumed by this call
        gate_mi_net_ = -1;
        last_published_delta_um_ = std::numeric_limits<double>::infinity();
        if (changed.empty()) return true;
        if (gate_pending_) throw std::logic_error("nested reference publication");
        gate_pending_ = true; gate_injected_ = false; gate_fast_trial_ = false;
        gate_backup_.clear(); gate_nets_.clear();
        ++gate_trials_;
        const auto original = changed;
        for (int net : original) {
            if (net < 0 || net >= static_cast<int>(nets_.size())) {
                ++gate_unmodelled_; ++gate_rejected_; return false;
            }
            if (!imported_.passive_hbt) {
                if (lower_partner_[net] >= 0) changed.push_back(lower_partner_[net]);
                if (upper_partner_[net] >= 0) changed.push_back(upper_partner_[net]);
            }
        }
        if (imported_.passive_hbt) expandPassiveMembers(changed);
        std::sort(changed.begin(), changed.end());
        changed.erase(std::unique(changed.begin(), changed.end()), changed.end());
        // Build all replacements before touching the cached incumbent.
        std::vector<RouteRcTree> replacement(changed.size());
        const bool saved_synth = synth_stubs_;
        synth_stubs_ = gate_synth_access_;
        bool valid = bound_;
        for (std::size_t i = 0; i < changed.size(); ++i)
            if (!netModelled(changed[i]) ||
                buildTree(changed[i], replacement[i]) != RcTreeStatus::Ok) valid = false;
        synth_stubs_ = saved_synth;
        if (!valid) { ++gate_unmodelled_; ++gate_rejected_; return false; }
        // T1: with a model I image set (setGateModelI), the gated net is
        // timed on the trees DRT is predicted to build before and after,
        // not on our RC trees; the before image uses the incumbent loads.
        const int mi_net = f3dgr::routing_objective::config().enabled ? mi_request : -1;
        std::vector<std::pair<int, double>> mi_before;
        if (mi_net >= 0 && mi_net < static_cast<int>(arcs_by_net_.size())) {
            std::set<int> mi_arcs;
            for (int a : arcs_by_net_[mi_net]) {
                mi_arcs.insert(a);
                const auto& arc = snapshot_.arcs[a];
                if (arc.kind == ArcKind::Net && arc.to >= 0)
                    for (int c : cell_arcs_from_[arc.to]) mi_arcs.insert(c);
            }
            elmore_override_.assign(nets_.size(), {});
            elmore_override_[mi_net] = gate_mi_before_;
            for (int a : mi_arcs) mi_before.push_back({a, arcDelayNow(a)});
            elmore_override_.clear();
        }
        gate_nets_ = changed;
        for (std::size_t i = 0; i < changed.size(); ++i) {
            const int net = changed[i];
            gate_backup_.push_back({net, std::move(trees_[net]), tree_ok_[net], extra_cap_ff_[net]});
            trees_[net] = std::move(replacement[i]); tree_ok_[net] = true;
            extra_cap_ff_[net] = 0.0;
        }
        for (int lower : changed) {
            if (imported_.passive_hbt) break;
            const int upper = lower_partner_[lower];
            if (upper < 0) continue;
            const int pin = nets_[lower].problem_to_db[nets_[lower].hbt_terminal];
            const double cap = totalCapFf(trees_[upper]);
            trees_[lower].nodes[trees_[lower].pin_node[pin]].pin_c_ff += cap;
            extra_cap_ff_[lower] = cap;
        }
        for (int net : changed) updateRcTiming(trees_[net]);
        rebuildPassiveComponents(changed);
        if (f3dgr::routing_objective::config().enabled) {
            double before = timer_.loss(pala_loss_);
            std::vector<std::pair<int, double>> changes;
            std::set<int> arcs;
            for (int net : changed) {
                if (net >= static_cast<int>(arcs_by_net_.size())) continue;
                for (int a : arcs_by_net_[net]) {
                    arcs.insert(a);
                    const auto& arc = snapshot_.arcs[a];
                    if (arc.kind == ArcKind::Net && arc.to >= 0)
                        for (int c : cell_arcs_from_[arc.to]) arcs.insert(c);
                }
            }
            if (!mi_before.empty()) {
                elmore_override_.assign(nets_.size(), {});
                elmore_override_[mi_net] = gate_mi_after_;
            }
            for (int a : arcs) changes.push_back({a, arcDelayNow(a)});
            elmore_override_.clear();
            timer_.beginTrial();
            gate_fast_trial_ = true;
            if (!mi_before.empty()) {
                timer_.updateArcDelays(mi_before);
                before = timer_.loss(pala_loss_);
            }
            timer_.updateArcDelays(changes);
            const double after = timer_.loss(pala_loss_);
            const double delta = non_timing_delta_um +
                f3dgr::routing_objective::config().timing_um_per_ps * (after - before);
            last_published_delta_um_ = delta;
            const bool accepted = std::isfinite(delta) && delta < -1e-9;
            if (!accepted) ++gate_rejected_;
            if (LOG)
                printf("    [td-objective-trial] nets=%zu accept=%d non_timing_um=%.9g "
                       "timing_delta_ps=%.9g delta_J_um=%.9g\n",
                       changed.size(), accepted, non_timing_delta_um, after-before, delta);
            return accepted;
        }
        const double t0 = elapsed_time();
        gate_injected_ = true;
        const bool ok = injectReference(exportNetworksOf(changed), gate_snapshot_) && gate_snapshot_.valid;
        const double seconds = elapsed_time() - t0;
        gate_seconds_ += seconds; reference_seconds_ += seconds; ++reference_calls_;
        const auto& cfg = td::palaTiming();
        const double before_loss = referenceSetupLossPs(snapshot_, pala_loss_);
        const double after_loss = referenceSetupLossPs(gate_snapshot_, pala_loss_);
        const bool accepted = ok && gate_snapshot_.pins.size() == snapshot_.pins.size() &&
            gate_snapshot_.corner == snapshot_.corner &&
            std::isfinite(gate_snapshot_.wns_ps) && std::isfinite(gate_snapshot_.tns_ps) &&
            td::referenceTimingAccept(before_loss, after_loss, overflow_delta,
                                      cfg.maze_kappa_ps, cfg.maze_theta_ps);
        if (!accepted) ++gate_rejected_;
        if (LOG) {
            printf("    [td-reference-trial] nets=%zu accept=%d before=(wns_ps=%.6f,tns_ps=%.6f) after=(wns_ps=%.6f,tns_ps=%.6f) loss_delta_ps=%.6f overflow_delta=%.6f allowance_ps=%.6f\n",
                   changed.size(), accepted, snapshot_.wns_ps, snapshot_.tns_ps,
                   gate_snapshot_.wns_ps, gate_snapshot_.tns_ps, after_loss - before_loss,
                   overflow_delta, cfg.maze_kappa_ps * std::max(0.0, -overflow_delta) + cfg.maze_theta_ps);
            fflush(stdout);
        }
        return accepted;
    }

    void finishPublishedTiming(bool committed) {
        if (!gate_pending_) return;
        if (gate_fast_trial_) {
            if (committed) { timer_.commitTrial(); ++gate_accepted_; }
            else {
                timer_.rollbackTrial();
                for (auto& old : gate_backup_) {
                    trees_[old.net] = std::move(old.tree);
                    tree_ok_[old.net] = old.ok; extra_cap_ff_[old.net] = old.extra;
                }
                rebuildPassiveComponents(gate_nets_);
            }
            gate_fast_trial_ = false; gate_pending_ = false;
            gate_backup_.clear(); gate_nets_.clear();
            reference_epoch_ = graph::canonical_route_graph_cpu.epoch;
            return;
        }
        if (committed) {
            adoptSnapshot(gate_snapshot_); ++gate_accepted_;
        } else {
            for (auto& old : gate_backup_) {
                trees_[old.net] = std::move(old.tree);
                tree_ok_[old.net] = old.ok; extra_cap_ff_[old.net] = old.extra;
            }
            rebuildPassiveComponents(gate_nets_);
            if (gate_injected_) {
                TimingSnapshot restored;
                const double t0 = elapsed_time();
                bool ok = injectReference(exportNetworksOf(gate_nets_), restored) && restored.valid;
                const double seconds = elapsed_time() - t0;
                gate_seconds_ += seconds; reference_seconds_ += seconds; ++reference_calls_; ++gate_restores_;
                if (ok && !referenceTimingRestored(snapshot_.wns_ps, snapshot_.tns_ps,
                                                   restored.wns_ps, restored.tns_ps)) {
                    // Rebuild all reference delays before diagnosing a large
                    // mismatch as an actual route/RC rollback failure.
                    if (LOG) printf("    [td-reference-restore] incremental_mismatch before=(%.9f,%.9f) restored=(%.9f,%.9f) resync=full\n",
                                    snapshot_.wns_ps, snapshot_.tns_ps, restored.wns_ps, restored.tns_ps);
                    const double full_t0 = elapsed_time();
                    ok = injectReference(exportNetworks(), restored) && restored.valid;
                    const double full_seconds = elapsed_time() - full_t0;
                    gate_seconds_ += full_seconds; reference_seconds_ += full_seconds; ++reference_calls_;
                }
                if (LOG && gate_restores_ == 1)
                    printf("    [td-reference-restore] first before=(%.9f,%.9f) restored=(%.9f,%.9f)\n",
                           snapshot_.wns_ps, snapshot_.tns_ps, restored.wns_ps, restored.tns_ps);
                if (!ok || !referenceTimingRestored(snapshot_.wns_ps, snapshot_.tns_ps,
                                                     restored.wns_ps, restored.tns_ps))
                    throw std::runtime_error("reference timing rollback did not restore incumbent after full resync");
                adoptSnapshot(restored);
            }
        }
        gate_pending_ = false; gate_injected_ = false;
        gate_backup_.clear(); gate_nets_.clear(); gate_snapshot_ = {};
        reference_epoch_ = graph::canonical_route_graph_cpu.epoch;
        refreshCurrentWeights();
    }

    // sum_s w_s * Elmore_s + Reff_Wtot * C_net of one tree (merged HBT
    // convention: the lower subnet carries the upper load at its HBT pin,
    // the upper subnet sees the bond resistance in front of its load).
    double weightedRcPs(int net, const td::PalaNetWeights &w,
                        RouteRcTree &tree) const {
        const OwnerNetInput &input = nets_[net];
        if (imported_.passive_hbt) {
            for (std::size_t s=0;s<w.sink_terminal.size();++s) {
                const int terminal=w.sink_terminal[s];
                if (!input.isHbtTerminal(terminal)) continue;
                const int pin=input.problem_to_db.at(terminal);
                if (pin!=tree.driver_pin) tree.nodes[tree.pin_node.at(pin)].pin_c_ff += w.sink_cap_ff[s];
            }
        }
        double upper_load = net < static_cast<int>(extra_cap_ff_.size()) ? extra_cap_ff_[net] : 0.0;
        if (!imported_.passive_hbt && !(upper_load > 0.0) && input.hbt_terminal >= 0 && lower_partner_[net] >= 0)
            for (std::size_t s = 0; s < w.sink_terminal.size(); ++s)
                if (w.sink_terminal[s] == input.hbt_terminal) upper_load = w.sink_cap_ff[s];
        if (!imported_.passive_hbt && upper_load > 0.0 && input.hbt_terminal >= 0) {
            const int k = input.problem_to_db[input.hbt_terminal];
            if (k >= 0 && k < static_cast<int>(tree.pin_node.size()))
                tree.nodes[tree.pin_node[k]].pin_c_ff += upper_load;
        }
        updateRcTiming(tree);
        const double cap = totalCapFf(tree);
        // q_root already contains the weighted bond AND lower-side source
        // path. Charging only bond here lost the upstream R * delta C term.
        double value = (w.reff_wtot + w.q_root * kPsPerOhmFf) * cap;
        for (std::size_t s = 0; s < w.sinks.size(); ++s) {
            if (!(w.sink_weight[s] > 0.0)) continue;
            const int j = w.sink_terminal[s];
            if (j < 0 || j >= (int)input.problem_to_db.size()) continue;
            const int k = input.problem_to_db[j];
            if (k < 0 || k >= (int)tree.pin_node.size()) continue;
            value += w.sink_weight[s] * pinElmorePs(tree, k);
        }
        return value;
    }

    void fillPassivePalaWeights(const TimingSnapshot& snap,
            const std::vector<std::vector<std::pair<int,double>>>& sink_grad,
            const std::vector<double>& source_price, bool route_bound) {
        auto& cfg = td::palaTiming();
        for (const auto& component : passive_components_) {
            if (snap.nets[component.source_net].clock) {
                for (int net : component.members) cfg.nets[net] = {};
                continue;
            }
            PassiveRcTree estimated;
            const PassiveRcTree* whole = nullptr;
            if (route_bound) {
                if (component.ready) whole = &component.joined;
            } else {
                std::vector<RouteRcTree> local(component.members.size());
                std::vector<const RouteRcTree*> pointers;
                bool valid = true;
                for (std::size_t i=0;i<component.members.size();++i) {
                    valid &= buildEstimatedTree(component.members[i],local[i]) == RcTreeStatus::Ok;
                    pointers.push_back(&local[i]);
                }
                if (valid) { estimated = joinPassiveComponent(component,snap,pointers); whole = &estimated; }
            }
            if (!whole) {
                for (int net : component.members) cfg.nets[net] = {};
                continue;
            }
            std::vector<double> weights(whole->pins.size(),0.0);
            for (int net : component.members)
                for (const auto& [terminal,weight] : sink_grad[net])
                    if (terminal >= 0) weights[whole->pin_index.at({net,terminal})] += weight;
            const double price = source_price[component.source_net];
            for (int net : component.members) {
                const auto local = projectPassiveRcSide(*whole,net,weights,price);
                const auto& input = nets_[net];
                if (local.tree.driver_pin != 0 || local.terminal != input.db_to_problem)
                    throw std::runtime_error("passive PALA: electrical entry order mismatch");
                auto& w = cfg.nets[net]; w = {};
                w.driver = pinGcell(net,0);
                w.alternates.push_back(pinAlternates(net,0,w.driver));
                for (int k=1;k<int(input.db_to_problem.size());++k) {
                    const int terminal=input.db_to_problem[k];
                    const int pin=snap.nets[net].terminal_pin.at(terminal);
                    auto at=pinGcell(net,k);
                    if(at[0]<0) continue;
                    w.sinks.push_back(at); w.alternates.push_back(pinAlternates(net,k,at));
                    w.sink_terminal.push_back(terminal);
                    w.sink_weight.push_back(local.pin_weight[k]);
                    w.sink_cap_ff.push_back((pin>=0?snap.pin_cap_ff[pin]:0.0)+local.boundary_cap_ff[k]);
                }
                w.reff_wtot = price;
                w.q_root = (local.driver_price_ps_per_ff-price)/kPsPerOhmFf;
            }
            merged_pala_pairs_ += component.bonds.size();
        }
    }

    // PALA weights of every net from a snapshot and its arc gradient.
    // Route-bound: the upper load of a presplit pair is its real tree cap.
    void fillPalaWeights(const TimingSnapshot &snap,
                         const std::vector<double> &grad, bool route_bound) {
        td::PalaTimingConfig &cfg = td::palaTiming();
        const int nets = (int)nets_.size();
        std::vector<double> reff(nets, 0.0);
        std::vector<std::vector<std::pair<int, double>>> sink_grad(nets);
        for (int a = 0; a < (int)snap.arcs.size() && a < (int)grad.size(); ++a) {
            const TimingArc &arc = snap.arcs[a];
            if (arc.net < 0 || arc.net >= nets || grad[a] == 0.0) continue;
            if (arc.kind == ArcKind::Net)
                sink_grad[arc.net].push_back({arc.sink, grad[a]});
            else
                reff[arc.net] += grad[a] * arc.load_slope_ps_per_ff;
        }
        std::vector<int> hbt_sink(nets, -1);  // index in sinks
        pala_clock_ = pala_no_position_ = 0;
        for (int net = 0; net < nets && net < (int)snap.nets.size() &&
                          net < (int)db::nets.size(); ++net) {
            const NetTimingMap &map = snap.nets[net];
            const OwnerNetInput &input = nets_[net];
            td::PalaNetWeights &w = cfg.nets[net];
            w = td::PalaNetWeights{};
            if (map.clock) { pala_clock_++; continue; }
            w.driver = pinGcell(net, 0);
            if (w.driver[0] < 0) { pala_no_position_++; continue; }
            w.alternates.push_back(pinAlternates(net, 0, w.driver));
            std::vector<double> terminal_w(map.terminal_pin.size(), 0.0);
            for (const auto &[t, g] : sink_grad[net])
                if (t >= 0 && t < (int)terminal_w.size()) terminal_w[t] += g;
            for (int k = 1; k < (int)input.db_to_problem.size(); ++k) {
                const int j = input.db_to_problem[k];
                const std::array<int, 3> at = pinGcell(net, k);
                if (j < 0 || j >= (int)map.terminal_pin.size() || at[0] < 0)
                    continue;
                const int pin = map.terminal_pin[j];
                if (j == input.hbt_terminal) hbt_sink[net] = (int)w.sinks.size();
                w.sinks.push_back(at);
                w.alternates.push_back(pinAlternates(net, k, at));
                w.sink_terminal.push_back(j);
                w.sink_weight.push_back(terminal_w[j]);
                w.sink_cap_ff.push_back(pin >= 0 ? snap.pin_cap_ff[pin] : 0.0);
            }
            w.reff_wtot = reff[net];
        }
        // Presplit HBT pairs.
        merged_pala_pairs_ = 0;
        if (imported_.passive_hbt) fillPassivePalaWeights(snap,sink_grad,reff,route_bound);
        for (int lower = 0; lower < nets; ++lower) {
            if (imported_.passive_hbt) break;
            const int upper = lower_partner_[lower];
            if (upper < 0 || hbt_sink[lower] < 0) continue;
            td::PalaNetWeights &lw = cfg.nets[lower];
            td::PalaNetWeights &uw = cfg.nets[upper];
            if (uw.driver[0] < 0) continue;
            double upper_cap = 0.0, upper_w = 0.0;
            int x0 = uw.driver[1], x1 = x0, y0 = uw.driver[2], y1 = y0;
            for (std::size_t s = 0; s < uw.sinks.size(); ++s) {
                upper_cap += uw.sink_cap_ff[s];
                upper_w += uw.sink_weight[s];
                x0 = std::min(x0, uw.sinks[s][1]); x1 = std::max(x1, uw.sinks[s][1]);
                y0 = std::min(y0, uw.sinks[s][2]); y1 = std::max(y1, uw.sinks[s][2]);
            }
            const int udie = td::palaDie(uw.driver[0]);
            if (route_bound && tree_ok_[upper])
                upper_cap = totalCapFf(trees_[upper]);
            else
                upper_cap += cfg.die_c_est[udie] *
                             td::palaEdgeLengthUm(cfg, x0, y0, x1, y1);
            lw.sink_cap_ff[hbt_sink[lower]] += upper_cap;
            const std::array<int, 3> &hbt = lw.sinks[hbt_sink[lower]];
            const double lower_um = td::palaEdgeLengthUm(
                cfg, lw.driver[1], lw.driver[2], hbt[1], hbt[2]);
            double upstream_r = cfg.die_r_est[td::palaDie(lw.driver[0])] * lower_um;
            if (route_bound && lower < static_cast<int>(tree_ok_.size()) && tree_ok_[lower]) {
                const int k = nets_[lower].problem_to_db[nets_[lower].hbt_terminal];
                if (k >= 0 && k < static_cast<int>(trees_[lower].pin_node.size())) {
                    upstream_r = 0.0;
                    for (int v = trees_[lower].pin_node[k]; v > 0;
                         v = trees_[lower].nodes[v].parent)
                        upstream_r += trees_[lower].nodes[v].r_ohm;
                }
            }
            uw.q_root = (hbt_r_ohm_ + upstream_r) * upper_w;
            uw.reff_wtot = lw.reff_wtot;
            merged_pala_pairs_++;
        }
        pala_fanout_excluded_ = 0;
        pala_trunk_nets_ = 0;
        for (int net = 0; net < nets; ++net) {
            td::PalaNetWeights &w = cfg.nets[net];
            double net_w = 0.0;
            for (double v : w.sink_weight) net_w += v;
            // A remote side can load a critical sibling through shared
            // upstream resistance even when none of its own sinks is critical.
            w.active = w.driver[0] >= 0 && (net_w > 0.0 || w.reff_wtot > 0.0 ||
                       (imported_.passive_hbt && w.q_root > 0.0));
            // Unbuffered very high fanout nets: DRT re-derives their
            // topology inside the dense lower-layer guides (10-14 bp_be
            // post-DRT finding), so a promoted trunk only adds capacitance.
            if (w.active && pala_max_fanout_ > 0 &&
                (int)w.sinks.size() > pala_max_fanout_) {
                w.active = false;
                pala_fanout_excluded_++;
            }
            if (w.active && pala_trunk_fanout_ > 0 &&
                (int)w.sinks.size() > pala_trunk_fanout_) {
                w.trunk_only = true;
                pala_trunk_nets_++;
                if (LOG && !pala_trunk_logged_)
                    printf("    [td-pala] trunk_only net=%s sinks=%zu\n",
                           db::nets[net].name.c_str(), w.sinks.size());
            }
        }
    }

    void reportPalaWeights(const char *phase, double loss_ps,
                           const FastTimer &timer, double seconds) const {
        if (!LOG) return;
        const td::PalaTimingConfig &cfg = td::palaTiming();
        std::vector<std::pair<double, int>> top;
        double total_w = 0.0, total_reff = 0.0;
        int active = 0;
        for (int net = 0; net < (int)cfg.nets.size(); ++net) {
            const td::PalaNetWeights &w = cfg.nets[net];
            if (!w.active) continue;
            double net_w = 0.0;
            for (double v : w.sink_weight) net_w += v;
            active++;
            total_w += net_w;
            total_reff += w.reff_wtot;
            top.push_back({net_w, net});
        }
        std::sort(top.rbegin(), top.rend());
        printf("    [td-pala] %s weights: loss_ps=%.1f wns_ps=%.1f tns_ps=%.1f viol=%d "
               "nets=%zu active=%d clock=%d no_position=%d merged_pairs=%d fanout_excluded=%d sum_w=%.1f sum_reff_wtot=%.1f "
               "die_rc_est=(%.3g,%.3g|%.3g,%.3g) gamma=%.4g tau_ps=%.1f sec=%.2f\n",
               phase, loss_ps, timer.wns(), timer.tns(), timer.violations(),
               cfg.nets.size(), active, pala_clock_, pala_no_position_,
               merged_pala_pairs_, pala_fanout_excluded_, total_w, total_reff, cfg.die_r_est[0],
               cfg.die_c_est[0], cfg.die_r_est[1], cfg.die_c_est[1], cfg.gamma,
               pala_loss_.wns_temperature_ps, seconds);
        for (int i = 0; i < 5 && i < (int)top.size(); ++i)
            printf("    [td-pala] %s top_net name=%s w=%.2f reff_wtot=%.3f sinks=%zu\n",
                   phase, db::nets[top[i].second].name.c_str(), top[i].first,
                   cfg.nets[top[i].second].reff_wtot,
                   cfg.nets[top[i].second].sinks.size());
        fflush(stdout);
    }

    // (die, x, y) GCell of db pin k: committed access, else preferred, else
    // the first access option.
    std::array<int, 3> pinGcell(int net, int k) const {
        const auto &dbnet = db::nets[net];
        if (k < 0 || k >= (int)dbnet.pin_access_groups.size())
            return {-1, -1, -1};
        int encoded = -1;
        if (k < (int)dbnet.committed_pin_access.size())
            encoded = dbnet.committed_pin_access[k];
        if (encoded < 0 && k < (int)dbnet.preferred_pin_access.size())
            encoded = dbnet.preferred_pin_access[k];
        if (encoded < 0 && !dbnet.pin_access_groups[k].empty())
            encoded = dbnet.pin_access_groups[k].front();
        if (encoded < 0) return {-1, -1, -1};
        const GridNode g = dbNode(encoded);
        int die = 0;
        if (three_d_layer_to_die != nullptr && g.layer >= 1 && g.layer - 1 < L)
            die = three_d_layer_to_die[g.layer - 1];
        return {td::palaDie(die), g.x, g.y};
    }

    // Distinct access GCells of db pin k other than `primary`.
    std::vector<std::array<int, 3>> pinAlternates(
        int net, int k, const std::array<int, 3> &primary) const {
        std::vector<std::array<int, 3>> out;
        const auto &dbnet = db::nets[net];
        auto add = [&](int encoded) {
            if (encoded < 0) return;
            const GridNode g = dbNode(encoded);
            int die = 0;
            if (three_d_layer_to_die != nullptr && g.layer >= 1 && g.layer - 1 < L)
                die = three_d_layer_to_die[g.layer - 1];
            const std::array<int, 3> at{td::palaDie(die), g.x, g.y};
            if (at != primary && std::find(out.begin(), out.end(), at) == out.end())
                out.push_back(at);
        };
        if (k < (int)dbnet.preferred_pin_access.size())
            add(dbnet.preferred_pin_access[k]);
        if (k < (int)dbnet.pin_access_groups.size())
            for (int encoded : dbnet.pin_access_groups[k]) add(encoded);
        return out;
    }

    bool buildTechnology() {
        const int layers = db::L;
        if ((int)imported_.layer_r_ohm_per_um.size() < layers ||
            db::def_unit <= 0)
            return false;
        tech_.layers.assign(layers, LayerRc{});
        tech_.via_r_ohm.assign(layers, 0.0);
        tech_.via_c_ff.assign(layers, 0.0);
        for (int l = 0; l < layers; ++l) {
            tech_.layers[l].r_ohm_per_um = imported_.layer_r_ohm_per_um[l];
            tech_.layers[l].c_ff_per_um = imported_.layer_c_ff_per_um[l];
            int die = l < bottom_layers_ ? 0 : 1;
            if (three_d_layer_to_die != nullptr && l >= 1 && l - 1 < L)
                die = three_d_layer_to_die[l - 1];
            tech_.layers[l].die = die;
            if (l < (int)imported_.via_r_ohm.size())
                tech_.via_r_ohm[l] = imported_.via_r_ohm[l];
            if (l < (int)imported_.via_c_ff.size())
                tech_.via_c_ff[l] = imported_.via_c_ff[l];
        }
        tech_.hbt_r_ohm = hbt_r_ohm_;
        tech_.hbt_c_ff = hbt_c_ff_;
        tech_.x_center_um = centersUm(db::x_grid_center, db::def_unit);
        tech_.y_center_um = centersUm(db::y_grid_center, db::def_unit);
        return true;
    }

    static GridNode dbNode(int encoded_db) {
        const auto d = layer_index::decode_node(encoded_db, X, Y);
        return {d.z, d.x, d.y};
    }

    // RC tree of db net `net` (problem order) from the current route slots
    // and pin-access extra routes; pins in db pin order.
    const std::vector<std::vector<std::pair<int, int>>> *p0_pairs_ = nullptr;  // MYGR_CRIT_REFRESH=p0 only; null = route slots
    std::vector<unsigned char> treefix_raw_, treefix_linked_, treefix_est_, treefix_rc_moved_;  // MYGR_STA_AFTER_L_TREEFIX only, filled by buildAllTrees
    struct RcInputWorkspace {
        std::vector<std::pair<int, int>> pairs;
        std::vector<RouteSegment> segments;
        std::vector<RcPin> pins;
        PinStubIndex stub_index;
        std::vector<RouteSegment> checked_segments;
    };
    static RcInputWorkspace& rcInputWorkspace() {
        // Tree construction is synchronous and does not invoke owner callbacks.
        // Each OpenMP worker reuses its own buffers across consecutive nets.
        static thread_local RcInputWorkspace workspace;
        return workspace;
    }
    RcTreeStatus buildTree(int net, RouteRcTree &tree, bool* memo_reused = nullptr) const {
        const bool treefix = staTreefixEnabled() && p0_pairs_ != nullptr;
        if (p0_pairs_ && net < (int)p0_pairs_->size() && !(*p0_pairs_)[net].empty())
            return buildTreeFromPairs(net, (*p0_pairs_)[net], tree, true, treefix);
        const auto &dbnet = db::nets[net];
        auto& pairs = rcInputWorkspace().pairs;
        pairs.clear();
        for (int sub : dbnet.subnets) {
            const int *net_routes = checkedRouteSlots(sub);
            for (int j = 1; j + 1 < net_routes[0]; j += 2)
                pairs.push_back({net_routes[j], net_routes[j + 1]});
        }
        if (treefix) return buildTreeFromPairs(net, pairs, tree, true, true);
        return buildTreeFromPairs(net, pairs, tree, false, false, memo_reused);
    }

    // MYGR_STA_AFTER_L_TREEFIX: status of the old path, for the log only: the pairs before the {-1,-1} marker, input stubs stop synthesizeStub.
    RcTreeStatus buildRawTree(int net, RouteRcTree &tree) const {
        std::vector<std::pair<int, int>> pairs;
        if (net < (int)p0_pairs_->size()) {
            for (const auto &p : (*p0_pairs_)[net]) {
                if (p.first < 0) break;
                pairs.push_back(p);
            }
        }
        if (pairs.empty()) {
            for (int sub : db::nets[net].subnets) {
                const int *net_routes = checkedRouteSlots(sub);
                for (int j = 1; j + 1 < net_routes[0]; j += 2)
                    pairs.push_back({net_routes[j], net_routes[j + 1]});
            }
            return buildTreeFromPairs(net, pairs, tree);
        }
        return buildTreeFromPairs(net, pairs, tree, true);
    }

    // Pin GCells of db net `net`, same pick as buildTreeFromPairs. False: a pin has no access point.
    bool treefixPinNodes(int net, std::vector<GridNode> &at) const {
        const auto &dbnet = db::nets[net];
        for (int k = 0; k < (int)dbnet.pin_access_groups.size(); ++k) {
            int encoded = k < (int)dbnet.committed_pin_access.size() ? dbnet.committed_pin_access[k] : -1;
            if (encoded < 0 && k < (int)dbnet.preferred_pin_access.size()) encoded = dbnet.preferred_pin_access[k];
            if (encoded < 0 && !dbnet.pin_access_groups[k].empty()) encoded = dbnet.pin_access_groups[k].front();
            if (encoded < 0) return false;
            at.push_back(dbNode(encoded));
        }
        return true;
    }
    bool pinsCrossDie(int net) const {
        std::vector<GridNode> at;
        if (!treefixPinNodes(net, at)) return false;
        for (const GridNode &g : at) if (tech_.layers[g.layer].die != tech_.layers[at[0].layer].die) return true;
        return false;
    }

    // MYGR_STA_AFTER_L_TREEFIX fallback: Prim MST over the pin GCells (Manhattan um), each tree edge an L, H run on the lowest H layer of
    // the upstream pin's die then V run on its lowest V layer, a via stack at both ends and at the bend. Wire model = same per-um RC as a
    // routed net. An edge that changes die adds one column stack at the far pin through the bond (one HBT hop, hbt_r_ohm, hbt_c_ff): no
    // legal site is looked up, and Prim may cross more than once, so this is an estimate.
    RcTreeStatus buildEstimatedTree(int net, RouteRcTree &tree) const {
        std::vector<GridNode> at;
        if (!treefixPinNodes(net, at)) return RcTreeStatus::InvalidInput;
        if (at.size() < 2) return RcTreeStatus::Disconnected;
        int h[2] = {-1, -1}, v[2] = {-1, -1};
        for (int l = 1; l < (int)tech_.layers.size(); ++l) {
            const int die = tech_.layers[l].die;
            if (die < 0 || die > 1) continue;
            if (db::layers[l].dir == 0 && h[die] < 0) h[die] = l;
            if (db::layers[l].dir == 1 && v[die] < 0) v[die] = l;
        }
        for (const GridNode &g : at) {
            const int die = tech_.layers[g.layer].die;
            if (die < 0 || die > 1 || h[die] < 0 || v[die] < 0) return RcTreeStatus::Disconnected;
        }
        const int n = (int)at.size();
        auto dist = [&](int a, int b) {
            return std::fabs(tech_.x_center_um[at[a].x] - tech_.x_center_um[at[b].x]) +
                   std::fabs(tech_.y_center_um[at[a].y] - tech_.y_center_um[at[b].y]);
        };
        std::vector<double> best(n, std::numeric_limits<double>::infinity());
        std::vector<int> from(n, -1);
        std::vector<char> done(n, 0);
        std::vector<std::pair<int, int>> pairs;
        auto stack = [&](int die, int x, int y) {
            pairs.push_back({IDX(std::min(h[die], v[die]) - 1, x, y), IDX(std::max(h[die], v[die]) - 1, x, y)});
        };
        best[0] = 0.0;
        for (int round = 0; round < n; ++round) {
            int u = -1;
            for (int i = 0; i < n; ++i) if (!done[i] && (u < 0 || best[i] < best[u])) u = i;
            done[u] = 1;
            const int die_u = tech_.layers[at[u].layer].die;
            stack(die_u, at[u].x, at[u].y);
            if (from[u] >= 0) {
                const GridNode &a = at[from[u]], &b = at[u];
                const int die = tech_.layers[a.layer].die;
                if (a.x != b.x) pairs.push_back({IDX(h[die] - 1, a.x, a.y), IDX(h[die] - 1, b.x, a.y)});
                if (a.y != b.y) pairs.push_back({IDX(v[die] - 1, b.x, a.y), IDX(v[die] - 1, b.x, b.y)});
                stack(die, b.x, a.y);
                if (die != die_u) {
                    stack(die, b.x, b.y);
                    pairs.push_back({IDX(std::min({h[0], v[0], h[1], v[1]}) - 1, b.x, b.y),
                                     IDX(std::max({h[0], v[0], h[1], v[1]}) - 1, b.x, b.y)});
                }
            }
            for (int i = 0; i < n; ++i)
                if (!done[i] && dist(u, i) < best[i]) { best[i] = dist(u, i); from[i] = u; }
        }
        return buildTreeFromPairs(net, pairs, tree, true, true);
    }

    // Sum of the sink pin capacitances of a net, the value buildTreeFromPairs lumps at the pins (fF).
    double pinCapSumFf(int net) const {
        const OwnerNetInput &input = nets_[net];
        double sum = 0.0;
        for (int k = 1; k < (int)input.db_to_problem.size(); ++k) {
            const int j = input.db_to_problem[k];
            if (j < 0) continue;
            int pin = -1;
            if (net < (int)snapshot_.nets.size() && j < (int)snapshot_.nets[net].terminal_pin.size())
                pin = snapshot_.nets[net].terminal_pin[j];
            if (pin >= 0) sum += snapshot_.pin_cap_ff[pin];
        }
        return sum;
    }

    void printTreefix(const char *stage) const {
        static const char *const names[] = {"ok", "invalid_input", "bad_driver", "cycle", "disconnected"};
        long long raw[5] = {0, 0, 0, 0, 0}, linked[5] = {0, 0, 0, 0, 0}, est = 0, est_failed = 0;
        long long raw_failed_cross_die = 0, est_cross_die = 0, est_failed_cross_die = 0, ok_rc_moved = 0, ok_loops_added = 0;
        std::vector<std::pair<double, int>> failed;
        const int count = std::min((int)treefix_raw_.size(), (int)db::nets.size());
        for (int net = 0; net < count; ++net) {
            raw[treefix_raw_[net]]++;
            linked[treefix_linked_[net]]++;
            est += treefix_est_[net] ? 1 : 0;
            est_failed += !tree_ok_[net] ? 1 : 0;
            ok_rc_moved += treefix_rc_moved_[net] & 1;
            ok_loops_added += (treefix_rc_moved_[net] >> 1) & 1;
            if (treefix_raw_[net] != (unsigned char)RcTreeStatus::Ok) {
                failed.push_back({pinCapSumFf(net), net});
                if (pinsCrossDie(net)) {
                    ++raw_failed_cross_die;
                    est_cross_die += treefix_est_[net] ? 1 : 0;
                    est_failed_cross_die += !tree_ok_[net] ? 1 : 0;
                }
            }
        }
        printf("    [sta-treefix] stage=%s nets=%zu", stage, treefix_raw_.size());
        for (int i = 0; i < 5; ++i) printf(" raw_%s=%lld", names[i], raw[i]);
        for (int i = 0; i < 5; ++i) printf(" linked_%s=%lld", names[i], linked[i]);
        printf(" est_used=%lld est_failed=%lld raw_failed_cross_die=%lld est_cross_die=%lld est_failed_cross_die=%lld raw_ok_rc_moved=%lld raw_ok_loops_added=%lld\n",
               est, est_failed, raw_failed_cross_die, est_cross_die, est_failed_cross_die, ok_rc_moved, ok_loops_added);
        std::sort(failed.rbegin(), failed.rend());
        for (int i = 0; i < 10 && i < (int)failed.size(); ++i) {
            const int net = failed[i].second;
            printf("    [sta-treefix] top_raw_failed rank=%d name=%s pin_cap_ff=%.1f pins=%zu raw=%s linked=%s est=%d load_ff=%.1f\n", i + 1,
                   db::nets[net].name.c_str(), failed[i].first, db::nets[net].pin_access_groups.size(), names[treefix_raw_[net]],
                   names[treefix_linked_[net]], (int)treefix_est_[net], loadFf(net));
        }
        for (const char *family : {"_07283_", "_07289_", "_06713_"}) {
            int total = 0, raw_failed = 0, final_failed = 0, printed = 0;
            for (int net = 0; net < count; ++net) {
                if (db::nets[net].name.find(family) == std::string::npos) continue;
                ++total;
                raw_failed += treefix_raw_[net] != (unsigned char)RcTreeStatus::Ok ? 1 : 0;
                final_failed += !tree_ok_[net] ? 1 : 0;
                if (++printed <= 4)
                    printf("    [sta-treefix] watch name=%s pin_cap_ff=%.1f raw=%s linked=%s est=%d load_ff=%.1f\n", db::nets[net].name.c_str(),
                           pinCapSumFf(net), names[treefix_raw_[net]], names[treefix_linked_[net]], (int)treefix_est_[net], loadFf(net));
            }
            printf("    [sta-treefix] family=%s nets=%d raw_failed=%d final_failed=%d\n", family, total, raw_failed, final_failed);
        }
        fflush(stdout);
    }

    // RC tree of db net `net` from a route-pair image (route-layer IDX
    // pairs, as in the route slots) plus the net's pin-access extra routes.
    RcTreeStatus buildTreeFromPairs(int net,
                                    const std::vector<std::pair<int, int>> &route_pairs,
                                    RouteRcTree &tree, bool synthesize_access = false,
                                    bool stub_past_input = false, bool* memo_reused = nullptr,
                                    bool exact_final_geometry = false,
                                    const std::vector<int>* published_access = nullptr) const {
        const auto &dbnet = db::nets[net];
        auto& scratch = rcInputWorkspace();
        auto& segments = scratch.segments;
        segments.clear();
        segments.reserve(dbnet.extra_routes.size() / 2 + route_pairs.size() +
                         dbnet.pin_access_groups.size());
        std::set<std::pair<int,int>> boundary_keys;
        for (int i = 0; i + 1 < (int)dbnet.extra_routes.size(); i += 2) {
            const GridNode a = dbNode(dbnet.extra_routes[i]);
            const GridNode b = dbNode(dbnet.extra_routes[i + 1]);
            segments.push_back({a, b, SegmentKind::PinStub});
            if(published_access)
                boundary_keys.emplace(std::min(dbnet.extra_routes[i],dbnet.extra_routes[i+1]),
                                      std::max(dbnet.extra_routes[i],dbnet.extra_routes[i+1]));
        }
        for (const auto &[p0, p1] : route_pairs) {
            if (p0 == p1 || p0 < 0 || p1 < 0) continue;
            const GridCoord g0 = IDX_decode(p0), g1 = IDX_decode(p1);
            const GridNode a{g0.l + 1, g0.x, g0.y};
            const GridNode b{g1.l + 1, g1.x, g1.y};
            SegmentKind kind = SegmentKind::Wire;
            if (a.layer != b.layer) {
                const bool crossing =
                    tech_.layers[a.layer].die != tech_.layers[b.layer].die;
                kind = crossing ? SegmentKind::Hbt : SegmentKind::Via;
            }
            segments.push_back({a, b, kind});
        }
        const OwnerNetInput &input = nets_[net];
        auto& pins = scratch.pins;
        pins.assign(dbnet.pin_access_groups.size(), RcPin{});
        if(published_access && published_access->size()!=pins.size()) return RcTreeStatus::InvalidInput;
        static const bool stub_index_enabled = [] {
            const char* value = std::getenv("MYGR_PIN_STUB_INDEX");
            return value && std::atoi(value) != 0;
        }();
        static const bool stub_index_check = [] {
            const char* value = std::getenv("MYGR_PIN_STUB_INDEX_CHECK");
            return value && std::atoi(value) != 0;
        }();
        const bool add_stubs = !exact_final_geometry && (synth_stubs_ || synthesize_access);
        const bool use_stub_index = stub_index_enabled && add_stubs &&
            pins.size() >= 64 && segments.size() >= 64;
        if (use_stub_index) {
            scratch.stub_index.reset(segments);
            if (stub_index_check) scratch.checked_segments = segments;
        }
        for (int k = 0; k < (int)pins.size(); ++k) {
            int encoded = published_access?published_access->at(k):-1;
            if (!published_access && k < (int)dbnet.committed_pin_access.size())
                encoded = dbnet.committed_pin_access[k];
            if (encoded < 0 && k < (int)dbnet.preferred_pin_access.size())
                encoded = dbnet.preferred_pin_access[k];
            if (encoded < 0 && !dbnet.pin_access_groups[k].empty())
                encoded = dbnet.pin_access_groups[k].front();
            if (encoded < 0) return RcTreeStatus::InvalidInput;
            pins[k].node = dbNode(encoded);
            std::pair<int,int> boundary;
            if(published_access && graph::original_net_m1_boundary_pair_cpu(encoded,boundary) &&
               boundary_keys.insert(boundary).second)
                segments.push_back({dbNode(boundary.first),dbNode(boundary.second),SegmentKind::PinStub});
            if (use_stub_index) {
                scratch.stub_index.append(pins[k].node, tech_, segments, stub_past_input);
                if (stub_index_check)
                    synthesizeStub(pins[k].node, scratch.checked_segments, stub_past_input);
            } else if (add_stubs) {
                synthesizeStub(pins[k].node, segments, stub_past_input);
            }
            pins[k].driver = k == 0;
            const int j = k < (int)input.db_to_problem.size()
                              ? input.db_to_problem[k] : -1;
            if (net < (int)snapshot_.nets.size() && j >= 0 &&
                j < (int)snapshot_.nets[net].terminal_pin.size()) {
                const int pin = snapshot_.nets[net].terminal_pin[j];
                if (pin >= 0 && !pins[k].driver)
                    pins[k].cap_ff = snapshot_.pin_cap_ff[pin];
            } else if (net < (int)imported_.nets.size() && j >= 0 &&
                       j < (int)imported_.nets[net].terminal_pin.size()) {
                const int pin = imported_.nets[net].terminal_pin[j];
                if (pin >= 0 && !pins[k].driver)
                    pins[k].cap_ff = imported_.pin_cap_ff[pin];
            }
        }
        if (use_stub_index && stub_index_check) {
            const auto& original = scratch.checked_segments;
            if (segments.size() != original.size() || !std::equal(segments.begin(), segments.end(),
                    original.begin(), [](const RouteSegment& a, const RouteSegment& b) {
                        return a.a == b.a && a.b == b.b && a.kind == b.kind;
                    }))
                throw std::runtime_error("pin stub index differs from ordered full scan");
            if (pins.size() >= 10000)
                printf("    [pin-stub-index-check] net=%d pins=%zu segments=%zu exact=1\n",
                       net, pins.size(), segments.size());
        }
        const double driver_r = net < (int)driver_r_ohm_.size() ? driver_r_ohm_[net] : 0.0;
        // Large-net profiling only. Fingerprints diagnose why the LA image
        // and physical checkpoint differ; they NEVER authorize cache reuse.
        // A future cross-stage cache must still compare complete exact keys.
        if (segments.size() >= 10000) {
            const char* profile = std::getenv("MYGR_V2_PROFILE");
            if (profile && std::atoi(profile) != 0) {
                auto add = [](uint64_t& h, const auto& value) {
                    const auto* bytes = reinterpret_cast<const unsigned char*>(&value);
                    for (size_t i = 0; i < sizeof(value); ++i)
                        h = (h ^ bytes[i]) * UINT64_C(1099511628211);
                };
                auto point = [&](uint64_t& h, const GridNode& p) {
                    add(h, p.layer); add(h, p.x); add(h, p.y);
                };
                uint64_t sh = UINT64_C(14695981039346656037), ph = sh, th = sh;
                for (const auto& s : segments) {
                    point(sh, s.a); point(sh, s.b); add(sh, s.kind);
                }
                for (const auto& p : pins) {
                    point(ph, p.node); add(ph, p.driver); add(ph, p.cap_ff);
                }
                for (const auto& l : tech_.layers) {
                    add(th, l.r_ohm_per_um); add(th, l.c_ff_per_um); add(th, l.die);
                }
                for (const auto* values : {&tech_.via_r_ohm, &tech_.via_c_ff,
                                          &tech_.x_center_um, &tech_.y_center_um}) {
                    add(th, values->size());
                    for (double v : *values) add(th, v);
                }
                add(th, tech_.hbt_r_ohm); add(th, tech_.hbt_c_ff);
                printf("    [rc-input-audit] net=%d source=%s synth=%d past_input=%d segments=%zu pins=%zu segment_fingerprint=%016llx pin_fingerprint=%016llx tech_fingerprint=%016llx driver_r=%.17g loops=%d\n",
                       net, memo_reused ? "physical_memo" : "candidate", synthesize_access,
                       stub_past_input, segments.size(), pins.size(),
                       (unsigned long long)sh, (unsigned long long)ph, (unsigned long long)th,
                       driver_r, rcLoopBreakEnabled());
            }
        }
        if (memo_reused)
            return route_tree_memo_.build(net, segments, pins, tree,
                                          rcLoopBreakEnabled(), driver_r, *memo_reused);
        return buildRouteRcTree(tech_, segments, pins, tree, rcLoopBreakEnabled(), driver_r);
    }

    // Mid-PALA trees have no pin-access stubs yet: connect a pin that no
    // route segment reaches with a vertical stub to the nearest routed layer
    // of the same die at the pin's GCell (wires covering it or via ends).
    void synthesizeStub(const GridNode &pin,
                        std::vector<RouteSegment> &segments, bool past_input = false) const {
        const int die = tech_.layers[pin.layer].die;
        int best = -1;
        auto consider = [&](int layer) {
            if (layer == pin.layer) { best = layer; return; }
            if (tech_.layers[layer].die != die) return;
            if (best < 0 || std::abs(layer - pin.layer) < std::abs(best - pin.layer))
                best = layer;
        };
        for (const RouteSegment &seg : segments) {
            if (best == pin.layer) return;
            if (seg.kind == SegmentKind::PinStub) {
                if (!past_input &&
                    ((seg.a.layer == pin.layer && seg.a.x == pin.x && seg.a.y == pin.y) ||
                     (seg.b.layer == pin.layer && seg.b.x == pin.x && seg.b.y == pin.y)))
                    return;  // an input stub already reaches the pin
                continue;
            }
            const GridNode &a = seg.a, &b = seg.b;
            if (a.layer == b.layer) {
                if (a.x == b.x && a.x == pin.x &&
                    std::min(a.y, b.y) <= pin.y && pin.y <= std::max(a.y, b.y))
                    consider(a.layer);
                else if (a.y == b.y && a.y == pin.y &&
                         std::min(a.x, b.x) <= pin.x && pin.x <= std::max(a.x, b.x))
                    consider(a.layer);
            } else if (a.x == pin.x && a.y == pin.y && b.x == pin.x &&
                       b.y == pin.y) {
                for (int l = std::min(a.layer, b.layer);
                     l <= std::max(a.layer, b.layer); ++l)
                    consider(l);
            }
        }
        if (best < 0 || best == pin.layer) return;
        segments.push_back({pin, GridNode{best, pin.x, pin.y},
                            SegmentKind::PinStub});
    }

    struct PassiveComponentState {
        std::vector<int> members;
        std::vector<PassiveRcBond> bonds;
        int source_net = -1, source_terminal = -1;
        PassiveRcTree joined;
        bool ready = false;
    };

    const PassiveComponentState* passiveComponent(int net) const {
        if (!imported_.passive_hbt || net < 0 || net >= int(passive_component_.size())) return nullptr;
        const int id = passive_component_[net];
        return id < 0 ? nullptr : &passive_components_[id];
    }

    void configurePassiveComponents() {
        passive_component_.assign(nets_.size(), -1);
        passive_components_.clear();
        if (!imported_.passive_hbt) return;
        snapshot_ = {}; injected_.clear(); injected_valid_.clear();
        for (int net = 0; net < int(nets_.size()); ++net) {
            const auto& members = initial_logical_members_[net];
            if (members.size() < 2 || net != members.front()) continue;
            if (!initial_logical_complete_[net])
                throw std::invalid_argument("passive owner: incomplete HBT component");
            PassiveComponentState component;
            component.members = members;
            std::map<std::string, std::vector<std::pair<int,int>>> ends;
            int sources = 0;
            for (int side : members) {
                if (side >= int(imported_.nets.size()))
                    throw std::invalid_argument("passive owner: missing timing side");
                const auto& map = imported_.nets[side];
                const int d = map.driver_terminal;
                if (d >= 0 && !nets_[side].isHbtTerminal(d)) {
                    if (d >= int(map.terminal_pin.size()) || map.terminal_pin[d] < 0)
                        throw std::invalid_argument("passive owner: real source is not mapped");
                    component.source_net = side; component.source_terminal = d; ++sources;
                }
                for (const auto& b : nets_[side].hbt_boundaries)
                    ends[b.instance].push_back({side,b.terminal});
            }
            if (sources != 1) throw std::invalid_argument("passive owner: component needs one real source");
            for (const auto& [name, pins] : ends) {
                if (pins.size() != 2) throw std::invalid_argument("passive owner: incomplete bond");
                component.bonds.push_back({pins[0].first,pins[0].second,pins[1].first,pins[1].second,hbt_r_ohm_,hbt_c_ff_});
            }
            const int id = passive_components_.size();
            for (int side : members) {
                passive_component_[side] = id;
                imported_.nets[side].clock = imported_.nets[component.source_net].clock;
            }
            passive_components_.push_back(std::move(component));
        }
    }

    PassiveRcTree joinPassiveComponent(const PassiveComponentState& component,
            const TimingSnapshot& snap, const std::vector<const RouteRcTree*>& trees) const {
        std::vector<PassiveRcSide> sides;
        for (std::size_t i = 0; i < component.members.size(); ++i) {
            const int net = component.members[i];
            PassiveRcSide side;
            side.net = net; side.tree = trees[i]; side.terminal = nets_[net].db_to_problem;
            for (int terminal : side.terminal) {
                const int pin = snap.nets[net].terminal_pin.at(terminal);
                side.pin_cap_ff.push_back(pin < 0 ? 0.0 : snap.pin_cap_ff.at(pin));
            }
            for (const auto& b : nets_[net].hbt_boundaries) side.boundary_terminals.push_back(b.terminal);
            sides.push_back(std::move(side));
        }
        return joinPassiveRcTrees(sides,component.bonds,component.source_net,component.source_terminal);
    }

    // Called only at serial publication/checkpoint boundaries. The joiner
    // strips equivalent remote loads before recomputing them, so rollback
    // may restore a previously materialized side without double counting.
    void rebuildPassiveComponents(const std::vector<int>& changed) {
        if (!imported_.passive_hbt) return;
        std::vector<int> ids;
        for (int net : changed)
            if (net >= 0 && net < int(passive_component_.size()) && passive_component_[net] >= 0)
                ids.push_back(passive_component_[net]);
        std::sort(ids.begin(),ids.end()); ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        const auto& snap = snapshot_.valid ? snapshot_ : imported_;
        for (int id : ids) {
            auto& component = passive_components_[id];
            component.ready = false;
            std::vector<const RouteRcTree*> sides;
            bool available = true;
            for (int net : component.members) {
                available &= net < int(tree_ok_.size()) && tree_ok_[net];
                sides.push_back(&trees_[net]);
            }
            if (!available) { component.joined = {}; continue; }
            component.joined = joinPassiveComponent(component,snap,sides);
            const std::vector<double> zero(component.joined.pins.size(),0.0);
            for (int net : component.members) {
                auto local = projectPassiveRcSide(component.joined,net,zero,0.0);
                if (local.terminal != nets_[net].db_to_problem || local.tree.driver_pin != 0)
                    throw std::invalid_argument("passive owner: subnet driver differs from real electrical entry");
                trees_[net] = std::move(local.tree);
            }
            component.ready = true;
        }
    }

    void expandPassiveMembers(std::vector<int>& which) const {
        const auto original = which;
        for (int net : original) if (const auto* c = passiveComponent(net))
            which.insert(which.end(),c->members.begin(),c->members.end());
        std::sort(which.begin(),which.end()); which.erase(std::unique(which.begin(),which.end()),which.end());
    }

    void buildAllTrees() {
        const int nets = (int)nets_.size();
        trees_.resize(nets);
        tree_ok_.assign(nets, 0);
        const bool treefix = staTreefixEnabled() && p0_pairs_ != nullptr;
        static const bool memo_enabled = [] {
            const char* value = std::getenv("MYGR_RC_TREE_REUSE");
            return value == nullptr || std::atoi(value) != 0;
        }();
        const bool use_memo = memo_enabled && p0_pairs_ == nullptr;
        if (use_memo) route_tree_memo_.prepare(tech_, nets);
        long long memo_hits = 0;
        if (treefix) {
            treefix_raw_.assign(nets, (unsigned char)RcTreeStatus::InvalidInput);
            treefix_linked_.assign(nets, (unsigned char)RcTreeStatus::InvalidInput);
            treefix_est_.assign(nets, 0);
            treefix_rc_moved_.assign(nets, 0);
        }
#pragma omp parallel for schedule(dynamic, 64) reduction(+:memo_hits)
        for (int net = 0; net < nets; ++net) {
            clearRouteRcTree(trees_[net]);
            if (net >= (int)db::nets.size()) continue;
            bool reused = false;
            RcTreeStatus status = buildTree(net, trees_[net], use_memo ? &reused : nullptr);
            memo_hits += reused;
            if (treefix) {
                RouteRcTree raw_tree;
                const RcTreeStatus raw_status = buildRawTree(net, raw_tree);
                treefix_raw_[net] = (unsigned char)raw_status;
                treefix_linked_[net] = (unsigned char)status;
                if (status != RcTreeStatus::Ok && buildEstimatedTree(net, trees_[net]) == RcTreeStatus::Ok) {
                    treefix_est_[net] = 1;
                    status = RcTreeStatus::Ok;
                }
                // Nets the old path already built: bit 0 total R or C moved (relative 1e-9), bit 1 loop break removed more than before.
                if (raw_status == RcTreeStatus::Ok && status == RcTreeStatus::Ok) {
                    double r0 = 0.0, c0 = 0.0, r1 = 0.0, c1 = 0.0;
                    for (const RcNode &node : raw_tree.nodes) { r0 += node.r_ohm; c0 += node.c_ff; }
                    for (const RcNode &node : trees_[net].nodes) { r1 += node.r_ohm; c1 += node.c_ff; }
                    const bool moved = std::fabs(r1 - r0) > 1e-9 * std::max(1.0, r0) || std::fabs(c1 - c0) > 1e-9 * std::max(1.0, c0);
                    treefix_rc_moved_[net] = (moved ? 1 : 0) | (trees_[net].loops_broken > raw_tree.loops_broken ? 2 : 0);
                }
            }
            tree_ok_[net] = status == RcTreeStatus::Ok;
        }
        if (LOG) {
            printf("    [rc-tree-reuse] enabled=%d hits=%lld retained=%zu nets=%d key=exact_inputs stage=%s\n",
                   use_memo, memo_hits, route_tree_memo_.retainedTrees(), nets,
                   p0_pairs_ ? "pair_image" : "physical");
            fflush(stdout);
        }
        trees_ok_ = 0;
        trees_failed_ = 0;
        trees_loop_broken_ = 0;
        for (int net = 0; net < nets; ++net) {
            (tree_ok_[net] ? trees_ok_ : trees_failed_)++;
            if (tree_ok_[net] && trees_[net].loops_broken > 0) trees_loop_broken_++;
        }
        applyMergedExtras();
    }

    // Lower subnet: whole upper-side capacitance at the HBT pin node.
    void applyMergedExtras() {
        extra_cap_ff_.assign(nets_.size(), 0.0);
        if (imported_.passive_hbt) {
            std::vector<int> all(nets_.size()); std::iota(all.begin(), all.end(), 0);
            rebuildPassiveComponents(all);
            return;
        }
        merged_lower_built_ = 0;
        merged_upper_built_ = 0;
        for (int net = 0; net < (int)nets_.size(); ++net) {
            const int upper = lower_partner_[net];
            if (upper < 0 || !tree_ok_[net] || !tree_ok_[upper]) continue;
            updateRcTiming(trees_[upper]);
            const int k = nets_[net].problem_to_db[nets_[net].hbt_terminal];
            if (k < 0 || k >= (int)trees_[net].pin_node.size()) continue;
            const double upper_cap = totalCapFf(trees_[upper]);
            trees_[net].nodes[trees_[net].pin_node[k]].pin_c_ff += upper_cap;
            extra_cap_ff_[net] = upper_cap;
            merged_lower_built_++;
            merged_upper_built_++;
        }
        for (int net = 0; net < (int)nets_.size(); ++net)
            if (tree_ok_[net]) updateRcTiming(trees_[net]);
    }

    bool upperMerged(int net) const {
        const int lower = upper_partner_[net];
        return lower >= 0 && tree_ok_[net] && tree_ok_[lower];
    }

    double loadFf(int net) const {
        if (const auto* component = passiveComponent(net))
            return component->ready ? totalCapFf(component->joined.tree) : 0.0;
        return tree_ok_[net] ? totalCapFf(trees_[net]) : 0.0;
    }

    // Elmore from the driver to problem terminal `terminal` of `net`.
    double elmorePs(int net, int terminal) const {
        if (const auto* component = passiveComponent(net))
            return component->ready ? component->joined.elmorePs(net, terminal) : 0.0;
        const int k = nets_[net].problem_to_db[terminal];
        double value = pinElmorePs(trees_[net], k);
        if (net < (int)elmore_override_.size() && k >= 0 && k < (int)elmore_override_[net].size() &&
            std::isfinite(elmore_override_[net][k]))
            value = elmore_override_[net][k];
        if (upperMerged(net))
            value += hbt_r_ohm_ * totalCapFf(trees_[net]) * kPsPerOhmFf;
        return value;
    }

    std::vector<RcNetwork> exportNetworks() const {
        std::vector<int> all(nets_.size());
        for (int net = 0; net < (int)nets_.size(); ++net) all[net] = net;
        return exportNetworksOf(all);
    }

    std::vector<RcNetwork> exportNetworksOf(const std::vector<int> &which) const {
        std::vector<RcNetwork> networks;
        networks.reserve(which.size());
        std::set<int> emitted;
        for (const int net : which) {
            if (const auto* component = passiveComponent(net)) {
                if (component->ready && emitted.insert(component->source_net).second)
                    networks.push_back(exportPassiveRcNetwork(component->joined));
                continue;
            }
            if (!tree_ok_[net]) continue;
            const RouteRcTree &tree = trees_[net];
            const OwnerNetInput &input = nets_[net];
            RcNetwork rc;
            rc.net = net;
            const int offset = upperMerged(net) ? 1 : 0;
            const int nodes = (int)tree.nodes.size();
            rc.node_cap_ff.assign(nodes + offset, 0.0);
            rc.node_terminal.assign(nodes + offset, -1);
            for (int v = 1; v < nodes; ++v) {
                const RcNode &node = tree.nodes[v];
                rc.node_cap_ff[v + offset] += node.c_ff / 2.0;
                rc.node_cap_ff[node.parent + offset] += node.c_ff / 2.0;
                rc.resistors.push_back({node.parent + offset, v + offset,
                                        node.r_ohm});
            }
            if (offset) {
                // Upper subnet: driver pin, then the 3 ohm bond.
                rc.resistors.push_back({0, 1, hbt_r_ohm_});
            }
            // Pins (STA adds the Liberty pin capacitance itself).  Extra pins
            // sharing a node get their own node through a 1 mohm link.
            std::vector<char> used(nodes + offset, 0);
            for (int k = 0; k < (int)tree.pin_node.size(); ++k) {
                const int j = k < (int)input.db_to_problem.size()
                                  ? input.db_to_problem[k] : -1;
                if (j < 0) continue;
                int node = tree.pin_node[k] + offset;
                if (k == 0 && offset) node = 0;
                if (!used[node]) {
                    used[node] = 1;
                    rc.node_terminal[node] = j;
                } else {
                    rc.node_cap_ff.push_back(0.0);
                    rc.node_terminal.push_back(j);
                    rc.resistors.push_back(
                        {node, (int)rc.node_cap_ff.size() - 1, 1e-3});
                }
            }
            if (extra_cap_ff_[net] > 0.0) {
                const int k = input.problem_to_db[input.hbt_terminal];
                rc.node_cap_ff[tree.pin_node[k] + offset] += extra_cap_ff_[net];
            }
            if (imported_.passive_hbt) {
                rc.node_terminal_net.assign(rc.node_terminal.size(), -1);
                for (std::size_t i = 0; i < rc.node_terminal.size(); ++i)
                    if (rc.node_terminal[i] >= 0) rc.node_terminal_net[i] = net;
            }
            networks.push_back(std::move(rc));
        }
        return networks;
    }

    // A net's arcs follow its RC tree only when the tree was built both at
    // the last calibration and now; otherwise they keep the calibration's
    // fast delay (no change predicted) instead of mixing a reference delay
    // with an Elmore-based calibration offset.
    bool netModelled(int net) const {
        if (const auto* component = passiveComponent(net); component && !component->ready) return false;
        return net >= 0 && net < (int)tree_ok_.size() && tree_ok_[net] &&
               net < (int)calibration_tree_ok_.size() &&
               calibration_tree_ok_[net];
    }

    std::vector<double> fastDelays() const {
        std::vector<double> delays(snapshot_.arcs.size(), 0.0);
        for (int a = 0; a < (int)snapshot_.arcs.size(); ++a)
            delays[a] = arcDelayNow(a);
        return delays;
    }

    // Fast delay of one arc on the current trees.  Net arc: Elmore.  Cell
    // arc: reference + load slope * dC + slew slope * d(input slew), with
    // the input slew from the PERI model
    //   slew^2 = slew_cal^2 + beta^2 * (E^2 - E_cal^2)
    // on the net arc into the cell's input pin, with beta measured in that
    // pin's Liberty slew units (including the driver's threshold conversion).
    double arcDelayNow(int a) const {
        const TimingArc &arc = snapshot_.arcs[a];
        const bool calibrated =
            calibration_fast_delay_.size() == snapshot_.arcs.size();
        if (calibrated && arc.net >= 0 && !netModelled(arc.net))
            return calibration_fast_delay_[a];
        double delay = snapshot_.arc_reference_delay_ps[a];
        if (const auto* component = passiveComponent(arc.net); component && !component->ready)
            return delay;
        if (arc.kind == ArcKind::Net) {
            if (arc.net >= 0 && arc.sink >= 0 && tree_ok_[arc.net])
                delay = elmorePs(arc.net, arc.sink);
            return delay;
        }
        if (arc.net >= 0 && tree_ok_[arc.net] &&
            arc.net < (int)calibration_load_ff_.size())
            delay += arc.load_slope_ps_per_ff *
                     (loadFf(arc.net) - calibration_load_ff_[arc.net]);
        if (calibrated && slew_slope_ != 0.0 && arc.from >= 0 &&
            arc.from < (int)net_arc_into_.size()) {
            const int b = net_arc_into_[arc.from];
            if (b >= 0) {
                const TimingArc &in = snapshot_.arcs[b];
                if (in.net >= 0 && in.sink >= 0 && netModelled(in.net)) {
                    const double e_cal = calibration_fast_delay_[b];
                    const double e_now = elmorePs(in.net, in.sink);
                    const double slew_cal = snapshot_.pins[arc.from].ref_slew_ps;
                    const double beta = periSlewBeta(snapshot_.pins[in.from],
                                                     snapshot_.pins[arc.from]);
                    const double slew_now = periSlew(e_now, e_cal, slew_cal, beta).ps;
                    delay += slew_slope_ * (slew_now - slew_cal);
                }
            }
        }
        return delay;
    }

    // The timer may drop a few arcs (cycle / startpoint); the snapshot is
    // filtered to the timer's arc list before the slew fit so that both
    // snapshots of the fit index the same arcs.
    void adoptSnapshot(const TimingSnapshot &snapshot) {
        if (snapshot.passive_hbt != imported_.passive_hbt)
            throw std::runtime_error("reference timing model changed within a routing run");
        timer_.build(snapshot.pins, snapshot.arcs);
        TimingSnapshot kept = snapshot;
        keepTimerArcs(timer_, kept);
        fitSlewSlope(snapshot_.pins.empty() ? imported_ : snapshot_, kept);
        snapshot_ = std::move(kept);
        arcs_by_net_.assign(nets_.size(), {});
        finite_tree_has_blocked_arc_=false;
        for (int a = 0; a < static_cast<int>(snapshot_.arcs.size()); ++a) {
            const int net = snapshot_.arcs[a].net;
            if (net >= 0 && net < static_cast<int>(arcs_by_net_.size()))
                arcs_by_net_[net].push_back(a);
            const auto& arc=snapshot_.arcs[a];
            if(arc.kind==ArcKind::Cell && arc.from>=0 && asyncEndpoint(snapshot_.pins[arc.from].name))
                finite_tree_has_blocked_arc_=true;
        }
        calibration_load_ff_.assign(nets_.size(), 0.0);
        for (int net = 0; net < (int)nets_.size(); ++net)
            calibration_load_ff_[net] = loadFf(net);
        net_arc_into_.assign(snapshot_.pins.size(), -1);
        cell_arcs_from_.assign(snapshot_.pins.size(), {});
        for (int a = 0; a < (int)snapshot_.arcs.size(); ++a) {
            const TimingArc &arc = snapshot_.arcs[a];
            if (arc.kind == ArcKind::Net) net_arc_into_[arc.to] = a;
            else cell_arcs_from_[arc.from].push_back(a);
        }
        calibration_fast_delay_.clear();
        calibration_tree_ok_ = tree_ok_;
        for (const auto& component : passive_components_)
            if (!component.ready)
                for (int net : component.members) calibration_tree_ok_[net] = false;
        timer_.setFastDelays(fastDelays());
        calibration_fast_delay_.resize(timer_.arcCount());
        for (int a = 0; a < timer_.arcCount(); ++a)
            calibration_fast_delay_[a] = timer_.fastDelay(a);
        timer_.calibrate();
    }

    // Least-squares slope of cell-arc delay on input slew between two
    // snapshots of the same graph (load term removed with the arc's load
    // slope and the nets' reference loads).  Clamped to [0, 1].
    void fitSlewSlope(const TimingSnapshot &before, const TimingSnapshot &after) {
        if (before.arcs.size() != after.arcs.size() ||
            before.pins.size() != after.pins.size() || before.arcs.empty())
            return;
        double sxx = 0.0, sxy = 0.0;
        int n = 0;
        for (int a = 0; a < (int)after.arcs.size(); ++a) {
            const TimingArc &arc = after.arcs[a];
            if (arc.kind != ArcKind::Cell || arc.from < 0) continue;
            const double x = after.pins[arc.from].ref_slew_ps -
                             before.pins[arc.from].ref_slew_ps;
            if (!std::isfinite(x) || std::fabs(x) < 1.0) continue;
            double y = after.arc_reference_delay_ps[a] -
                       before.arc_reference_delay_ps[a];
            if (arc.net >= 0 && arc.net < (int)after.nets.size() &&
                arc.net < (int)before.nets.size())
                y -= arc.load_slope_ps_per_ff *
                     (after.nets[arc.net].reference_load_ff -
                      before.nets[arc.net].reference_load_ff);
            if (!std::isfinite(y)) continue;
            sxx += x * x;
            sxy += x * y;
            n++;
        }
        if (n < 100 || !(sxx > 0.0)) return;
        slew_slope_ = std::min(1.0, std::max(0.0, sxy / sxx));
        if (LOG) {
            printf("    [timing-owner] slew_slope fit=%.4f samples=%d\n", slew_slope_, n);
            fflush(stdout);
        }
    }

    std::vector<double> endpointSlacks() const {
        std::vector<double> slacks(snapshot_.pins.size(), kTimingInf);
        for (int v = 0; v < (int)snapshot_.pins.size(); ++v)
            if (snapshot_.pins[v].endpoint) slacks[v] = timer_.slack(v);
        return slacks;
    }

    // Relayer every wire of a tree: mode 0 = one step toward lower R, 1 =
    // one step toward higher R (adjacent R value among the die's layers of
    // the same direction), 2 = lowest R, 3 = highest R.  Returns whether any
    // wire moved.
    bool relayerTreeMode(RouteRcTree &tree, int mode) const {
        bool moved = false;
        for (int v = 1; v < (int)tree.nodes.size(); ++v) {
            RcNode &node = tree.nodes[v];
            if (node.kind != SegmentKind::Wire) continue;
            const int layer = node.at.layer;
            const double r_old = tech_.layers[layer].r_ohm_per_um;
            if (!(r_old > 0.0)) continue;
            const double length_um = node.r_ohm / r_old;
            int best = layer;
            for (int l = 1; l < (int)tech_.layers.size(); ++l) {
                if (tech_.layers[l].die != tech_.layers[layer].die ||
                    db::layers[l].dir != db::layers[layer].dir)
                    continue;
                const double r = tech_.layers[l].r_ohm_per_um;
                const double rb = tech_.layers[best].r_ohm_per_um;
                bool better = false;
                if (mode == 0) better = r < r_old && (best == layer || r > rb);
                else if (mode == 1) better = r > r_old && (best == layer || r < rb);
                else if (mode == 2) better = r < rb;
                else better = r > rb;
                if (better) best = l;
            }
            if (best == layer) continue;
            node.r_ohm = tech_.layers[best].r_ohm_per_um * length_um;
            node.c_ff = tech_.layers[best].c_ff_per_um * length_um;
            moved = true;
        }
        if (moved) updateRcTiming(tree);
        return moved;
    }

    // Probe helper: same-direction layer of the wire's die with the lowest
    // (or highest) resistance; vias at both ends from the old layer.
    void relayerTree(RouteRcTree &tree, bool lowest) const {
        for (int v = 1; v < (int)tree.nodes.size(); ++v) {
            RcNode &node = tree.nodes[v];
            if (node.kind != SegmentKind::Wire) continue;
            const int layer = node.at.layer;
            const double r_old = tech_.layers[layer].r_ohm_per_um;
            if (!(r_old > 0.0)) continue;
            const double length_um = node.r_ohm / r_old;
            int best = layer;
            for (int l = 0; l < (int)tech_.layers.size(); ++l) {
                if (l == 0 || tech_.layers[l].die != tech_.layers[layer].die ||
                    db::layers[l].dir != db::layers[layer].dir)
                    continue;
                const double r = tech_.layers[l].r_ohm_per_um;
                const double rb = tech_.layers[best].r_ohm_per_um;
                if (lowest ? r < rb : r > rb) best = l;
            }
            if (best == layer) continue;
            // Upper bound: wire RC substitution only.  Tree edges split a
            // wire run at every attach point, so via stacks cannot be added
            // per edge; the bound is optimistic by the run-end vias.
            node.r_ohm = tech_.layers[best].r_ohm_per_um * length_um;
            node.c_ff = tech_.layers[best].c_ff_per_um * length_um;
        }
        updateRcTiming(tree);
    }

    bool configured_ = false;
    bool bound_ = false;
    bool grouped_calibration_ready_ = false;
    bool finite_tree_has_blocked_arc_ = false;
    bool data_view_ = false, sta_pushed_ = false;       // MYGR_STA_AFTER_L_DATA / _PUSH
    const std::vector<char>* bp_mask_ = nullptr;        // null: every endpoint, as before
    char bp_keep_ = 1;
    const std::vector<char>* bp_block_ = nullptr;       // null: every arc, as before
    bool place_split_ = false, place_logged_ = false;   // MYGR_PLACE_DATA
    double place_rho_ = 1.0;
    std::vector<char> place_data_, place_async_pin_;
    double rate0_um_per_ps_ = 0.0, rate0_wns_weight_ = 0.0;  // placement rates, kept for the recovery part of the loss
    bool consistent_ = false;
    bool gate_synth_access_ = false, gate_pending_ = false, gate_injected_ = false;
    std::vector<GateTreeBackup> gate_backup_;
    std::vector<int> gate_nets_;
    TimingSnapshot gate_snapshot_;
    long long reference_epoch_ = 0;
    bool gate_fast_trial_ = false;
    std::vector<std::vector<int>> arcs_by_net_;
    struct FrozenMazePriceSegment {
        GridNode first, second;
        std::array<double,2> price;
    };
    std::vector<std::vector<FrozenMazePriceSegment>> maze_price_segments_;
    std::vector<std::vector<double>> maze_price_pin_weights_;
    double last_published_delta_um_ = std::numeric_limits<double>::infinity();
    long long gate_trials_ = 0, gate_accepted_ = 0, gate_rejected_ = 0;
    long long gate_unmodelled_ = 0, gate_restores_ = 0;
    double gate_seconds_ = 0.0;
    TimingSnapshot imported_;
    TimingSnapshot snapshot_;
    ReferenceTimingCallback callback_;
    // R1.1 (runtime plan 2026-10-20): the RC network OpenSTA currently holds
    // for each net (the last one injected).  injectReference() sends only the
    // nets whose network changed; the bridge then updates incrementally with
    // exact change detection, which equals a full update bit for bit.
    // MYGR_STA_SEND_ALL=1 sends every offered net (the old behaviour).
    std::vector<RcNetwork> injected_;
    std::vector<char> injected_valid_;
    std::size_t last_sent_ = 0, last_offered_ = 0;
    static bool sameNetwork(const RcNetwork &a, const RcNetwork &b) {
        if (a.net != b.net || a.node_cap_ff != b.node_cap_ff || a.node_terminal != b.node_terminal ||
            a.node_terminal_net != b.node_terminal_net ||
            a.resistors.size() != b.resistors.size()) return false;
        for (std::size_t i = 0; i < a.resistors.size(); ++i)
            if (a.resistors[i].a != b.resistors[i].a || a.resistors[i].b != b.resistors[i].b ||
                a.resistors[i].ohm != b.resistors[i].ohm) return false;
        return true;
    }
    bool injectReference(const std::vector<RcNetwork> &networks, TimingSnapshot &snapshot) {
        static const bool send_all = [] { const char *e = std::getenv("MYGR_STA_SEND_ALL"); return e && std::atoi(e) != 0; }();
        if (injected_.size() < nets_.size()) { injected_.resize(nets_.size()); injected_valid_.resize(nets_.size(), 0); }
        std::vector<RcNetwork> send;
        send.reserve(networks.size());
        for (const RcNetwork &rc : networks) {
            if (!send_all && rc.net >= 0 && rc.net < (int)injected_.size() && injected_valid_[rc.net] &&
                sameNetwork(injected_[rc.net], rc)) continue;
            send.push_back(rc);
        }
        last_sent_ = send.size(); last_offered_ = networks.size();
        const bool ok = callback_(send, snapshot);
        if (ok)
            for (RcNetwork &rc : send)
                if (rc.net >= 0 && rc.net < (int)injected_.size()) { injected_valid_[rc.net] = 1; injected_[rc.net] = std::move(rc); }
        return ok;
    }
    std::vector<OwnerNetInput> nets_;
    std::vector<int> passive_component_;
    std::vector<PassiveComponentState> passive_components_;
    std::vector<double> trunk_arc_weights_;
    std::vector<InitialNetTiming> initial_tree_inputs_;
    double initial_reference_hpwl_um_ = 0.0;
    std::vector<int> lower_partner_, upper_partner_;
    std::vector<std::vector<int>> initial_logical_members_;
    std::vector<unsigned char> initial_logical_complete_;
    int merged_pairs_ = 0;
    int merged_pala_pairs_ = 0;
    int pala_clock_ = 0, pala_no_position_ = 0;
    TimingLossConfig pala_loss_;
    bool synth_stubs_ = false;
    double pala_top_frac_ = 1.0;
    // Probe-only state (patch_t3_probes): never read by routing code.
    std::string last_bound_label_ = "import", mi_label_;
    double mi_tns_ = 0.0, mi_wns_ = 0.0;
    int pala_max_fanout_ = 0;
    int pala_fanout_excluded_ = 0;
    int pala_trunk_fanout_ = 0;
    int pala_trunk_nets_ = 0;
    bool pala_trunk_logged_ = false;
    int bottom_layers_ = 0;
    double hbt_r_ohm_ = 3.0;
    double hbt_c_ff_ = 0.6;
    RcTechnology tech_;
    mutable RouteRcTreeMemo route_tree_memo_;
    std::vector<RouteRcTree> trees_;
    std::vector<char> tree_ok_;
    // T1 (todo section 10): per net, per pin, the sink Elmore of the tree
    // DRT is predicted to build (model I) in place of our RC tree; empty
    // unless a model I timing evaluation is running.  Split nets keep the
    // per-part model I of their committed MLS split.
    std::vector<std::vector<double>> elmore_override_;
    std::map<int, std::vector<double>> split_model_i_elmore_;
    int gate_mi_net_ = -1;
    std::vector<double> gate_mi_before_, gate_mi_after_;
    std::vector<double> extra_cap_ff_;
    std::vector<double> calibration_load_ff_;
    std::vector<double> calibration_fast_delay_;
    std::vector<int> net_arc_into_;
    std::vector<std::vector<int>> cell_arcs_from_;
    double slew_slope_ = 0.0;
    static constexpr double kLn9 = 2.1972245773362196;
    std::vector<char> calibration_tree_ok_;
    FastTimer timer_;
    int trees_ok_ = 0, trees_failed_ = 0, trees_loop_broken_ = 0;
    std::vector<double> driver_r_ohm_;
    std::vector<double> pin_slew_adjoint_;  // model G, per snapshot pin
    bool trunk_slew_ = false;
    double score_rho_ps_per_um_ = 0.0;  // E26 wire price, ps of TNS per um
    int merged_lower_built_ = 0, merged_upper_built_ = 0;
    int reference_calls_ = 0;
    double reference_seconds_ = 0.0;
};

inline TimingOwner &timingOwner() {
    static TimingOwner owner;
    return owner;
}

}  // namespace f3dgr::timing
