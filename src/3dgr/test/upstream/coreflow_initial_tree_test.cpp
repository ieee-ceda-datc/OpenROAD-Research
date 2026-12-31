#include "coreflow_initial_tree.hpp"
#include <cassert>
#include <cstdlib>
#include <stdexcept>
#include <iostream>
#include <iomanip>
#include <sstream>

using namespace f3dgr;
namespace {
embedded::Terminal pin(int layer, int x, bool driver = false, bool boundary = false) {
    embedded::Terminal t;
    t.name = boundary ? "hbt" : "pin";
    t.is_driver = driver; t.is_hbt_boundary = boundary;
    t.hbt_instance_name = boundary ? "H" : "";
    t.access_points.push_back({layer, x, 0}); t.preferred_access_point = 0;
    return t;
}
embedded::Problem problem() {
    embedded::Problem p;
    p.x_grids = 5; p.y_grids = 2; p.layers.resize(5);
    p.x_edge_lengths.assign(4, 2000); p.y_edge_lengths = {2000};
    p.three_d.layer_to_die = {0, 0, 0, 1, 1};
    p.layers[1].direction = p.layers[3].direction = 0;
    p.layers[2].direction = p.layers[4].direction = 1;
    p.timing.layer_r_ohm_per_um.assign(5, 2.0);
    p.timing.layer_c_ff_per_um.assign(5, 1.0);
    p.timing.via_r_ohm.assign(5, 0.0); p.timing.via_c_ff.assign(5, 0.0);
    threed::BondingResource b;
    b.num_x = 5; b.num_y = 1; b.blocked_sites = {{2, 0}};
    b.lower_access_layer = 2; b.upper_access_layer = 3;
    b.resistance = 10.0; b.capacitance = 2.0;
    p.three_d.bonding_resources = {b};
    p.nets.resize(2);
    p.nets[0].terminals = {pin(1, 0, true), pin(1, 3), pin(2, 2, false, true)};
    p.nets[1].terminals = {pin(3, 2, true, true), pin(3, 1)};
    p.existing_hbts = {{"H", 0, 2, 0, 4000, 0}}; p.hbt_pitch_dbu = 2000;
    return p;
}
std::vector<timing::InitialNetTiming> inputs() {
    std::vector<timing::InitialNetTiming> in(2);
    in[0].cap_ff = {0, 10, 123}; in[0].sink_weight = {0, 2, 456};
    in[1].cap_ff = {789, 5}; in[1].sink_weight = {987, 3};
    in[0].driver_terminal = in[1].driver_terminal = 0;
    in[0].driver_slack_ps = -100; in[1].driver_slack_ps = -200;
    in[0].driver_load_price = .7; in[1].driver_load_price = 99;
    in[0].mapped = {1, 1, 0}; in[1].mapped = {0, 1};
    in[0].valid = in[1].valid = true;
    return in;
}
void near(double a, double b) { assert(std::abs(a-b) < 1e-9); }
void testDiagonalIncumbentCanBeScored() {
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto p = problem(); auto in = inputs();
    p.nets.resize(1); p.existing_hbts.clear();
    p.nets[0].terminals = {pin(1,0,true),pin(1,4),pin(1,2)};
    p.nets[0].terminals[1].access_points[0].y = 1;
    // Coincident real loads must remain distinct electrical terminals.
    p.nets[0].terminals.push_back(p.nets[0].terminals[1]);
    in.resize(1); in[0].cap_ff = {0,10,7,5}; in[0].sink_weight = {0,2,1,3};
    in[0].mapped = {1,1,1,1};
    td::InitialTree tree{{{0,0},{4,1},{2,0}},{{0,1},{1,2}}};
    td::InitialTreeTechnology tech; assert(tech.configure(p,x,y));
    assert(!tech.score(p,in,{0},{tree},{},0,0,nullptr).valid);
    const std::vector<td::InitialXY> pins{{0,0},{4,1},{2,0},{4,1}};
    assert(td::completeInitialIncumbentGeometry(tree,pins,{0,0},x,y));
    assert(tree.nodes.front() == (td::InitialXY{0,0}));
    assert(tree.edges.size()+1 == tree.nodes.size());
    for (auto pin : pins)
        assert(std::find(tree.nodes.begin(),tree.nodes.end(),pin) != tree.nodes.end());
    for (auto [a,b] : tree.edges)
        assert(tree.nodes[a][0] == tree.nodes[b][0] || tree.nodes[a][1] == tree.nodes[b][1]);
    const auto scored = tech.score(p,in,{0},{tree},{},0,0,nullptr);
    assert(scored.valid && scored.wire > 0 && scored.loss > 0);
    const auto saved = tree;
    assert(!td::completeInitialIncumbentGeometry(tree,pins,{0,0},x,y));
    assert(tree.nodes == saved.nodes && tree.edges == saved.edges);
}
td::InitialTree chain(const std::vector<td::InitialXY>& pins) {
    std::set<td::InitialXY> unique(pins.begin(), pins.end());
    td::InitialTree tree; tree.nodes.assign(unique.begin(), unique.end());
    for (int k = 1; k < int(tree.nodes.size()); ++k) tree.edges.emplace_back(k-1, k);
    return tree;
}
td::InitialTree chainBaseline(int, const std::vector<td::InitialXY>& pins,
                              td::InitialXY) {
    return chain(pins);
}
bool allow(const std::vector<int>&, const std::vector<td::InitialTree>&,
           const std::vector<td::InitialTree>&,
           const std::vector<embedded::AccessPoint>&) { return true; }

void testProductionBaselineIsPreserved() {
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto p = problem(); auto in = inputs();
    p.nets.resize(1); p.existing_hbts.clear();
    p.nets[0].terminals = {pin(1,0,true),pin(1,4)};
    in.resize(1); in[0].cap_ff = {0,10}; in[0].sink_weight = {0,2};
    in[0].mapped = {1,1};
    const td::InitialTree production{{{0,0},{0,1},{4,1},{4,0}},{{0,1},{1,2},{2,3}}};
    td::InitialTreeTechnology tech; assert(tech.configure(p,x,y));
    const auto before = tech.score(p,in,{0},{production},{},0,0,nullptr);
    assert(before.valid); near(before.wire,6);
    int builds = 0, checks = 0, commits = 0;
    const auto baseline = [&](int net,const auto& pins,td::InitialXY root) {
        assert(net==0 && pins.size()==2 && root==(td::InitialXY{0,0}));
        ++builds; return production;
    };
    const auto reject = [&](const auto& nets,const auto& incumbent,const auto& proposed,
                            const auto& boundary) {
        ++checks; assert(nets==std::vector<int>{0} && boundary.empty());
        assert(incumbent.size()==1 && proposed.size()==1);
        assert(incumbent[0].nodes==production.nodes && incumbent[0].edges==production.edges);
        return false;
    };
    const auto commit = [&](auto&,int,int) { ++commits; };
    const auto rejected = td::initializeCoreflowTrees(p,nullptr,in,x,y,100.0,false,
                                                     baseline,reject,commit);
    assert(builds==1 && checks>0 && commits==0);
    assert(rejected.accepted==0 && rejected.seeds.empty() && rejected.moved==0);
    assert(rejected.congestion_rejected==checks);
    near(rejected.records[0].wire_before,6); near(rejected.records[0].wire_after,6);
    near(rejected.records[0].loss_before,before.loss);
    near(rejected.records[0].loss_after,before.loss);
    builds = 0;
    const auto accepted = td::initializeCoreflowTrees(p,nullptr,in,x,y,100.0,false,
                                                     baseline,allow,commit);
    assert(builds==1 && accepted.accepted==1 && accepted.seeds.size()==1 && commits==0);
    near(accepted.records[0].wire_before,6); near(accepted.records[0].wire_after,4);
    const auto invalid = td::initializeCoreflowTrees(p,nullptr,in,x,y,100.0,false,
        [](int,const auto&,td::InitialXY) { return td::InitialTree{}; },reject,commit);
    assert(invalid.failed==1 && invalid.seeds.empty() && invalid.accepted==0 && commits==0);
}

void testComponentExactReuseKeepsAdmission() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    auto p=problem();auto in=inputs();
    p.nets.resize(1);p.existing_hbts.clear();
    p.nets[0].terminals={pin(1,0,true),pin(1,4)};
    in.resize(1);in[0].cap_ff={0,10};in[0].sink_weight={0,2};in[0].mapped={1,1};
    ceff::DriverTable curve;curve.cap_ff={0};curve.delay_ps={10};curve.slew_ps={100};curve.ok=true;
    in[0].driver_ceff=true;in[0].driver_arcs={{{curve},2}};in[0].driver_slew_price=3;
    td::InitialTreeContext context(p,nullptr,in,x,y,100,false);
    const auto prepared=td::prepareInitialTreeUnits(context);
    assert(prepared.units.size()==1);
    const td::InitialTree incumbent{{{0,0},{0,1},{4,1},{4,0}},{{0,1},{1,2},{2,3}}};
    const auto baseline=[&](int,const auto&,td::InitialXY) {return incumbent;};
    for (bool permit:{false,true}) {
        int checks=0,commits=0;
        const auto decision=td::optimizeInitialTreeComponent(context,prepared.units[0],baseline,
            [&](const auto&,const auto& before,const auto&,const td::InitialTreeProposal&) {
                assert(before[0].nodes==incumbent.nodes && before[0].edges==incumbent.edges);
                ++checks;return permit;
            },[&](const td::InitialTreeProposal&) {++commits;});
        assert(decision.scored && decision.record.driver_ceff);
        assert(decision.record.candidates==4 && decision.record.score_evaluations==2 &&
               decision.record.score_cache_hits==2 && decision.record.pd_builds==1);
        // A cached attractive tree must still pass resource admission; a
        // prior rejection is not remembered as an electrical rejection.
        assert(checks==(permit?1:2));
        assert(decision.congestion_rejected==(permit?0:2));
        assert(decision.record.accepted==permit && commits==(permit?1:0));
        near(decision.record.wire_before,6);near(decision.record.wire_after,permit?4:6);
        if (!permit) {
            assert(decision.selected[0].nodes==incumbent.nodes && decision.selected[0].edges==incumbent.edges);
            near(decision.record.loss_after,decision.record.loss_before);
        }
    }
}

void testPreparedUnitsMatchWholeDesignWrapper() {
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto original = problem(); auto in = inputs();
    original.nets.resize(7); in.resize(7);
    for (int n = 2; n < 7; ++n) {
        original.nets[n].terminals = {pin(1,0,true),pin(1,4)};
        in[n].valid = true; in[n].driver_terminal = 0;
        in[n].cap_ff = {0,10}; in[n].sink_weight = {0,2}; in[n].mapped = {1,1};
    }
    in[2].driver_slack_ps = -10; in[3].driver_slack_ps = -200;
    in[4].driver_slack_ps = -50; in[5].driver_slack_ps = -300;
    in[5].clock = true; in[6].driver_slack_ps = 10;
    const td::InitialTree detour{{{0,0},{0,1},{4,1},{4,0}},{{0,1},{1,2},{2,3}}};
    // A production geometry the proxy cannot score must still be returned
    // verbatim by the single-unit API, even though aggregation counts failure.
    const td::InitialTree unscorable{{{0,0},{4,1},{4,0}},{{0,1},{1,2}}};
    auto wrapped_problem = original, stepped_problem = original;
    hbt_relocation::Plan wrapped_plan(wrapped_problem,false), stepped_plan(stepped_problem,false);
    std::vector<int> wrapped_builds(7,0), stepped_builds(7,0);
    const auto makeBaseline = [&](std::vector<int>& builds) {
        return [&, counts = &builds](int net,const auto& pins,td::InitialXY) {
            ++(*counts)[net];
            if (net==2 || net==3) return detour;
            if (net==4) return unscorable;
            return chain(pins);
        };
    };
    const auto admit = [](const auto& nets,const auto&,const auto&,const auto&) {
        return nets.front()!=3;
    };
    const auto wrapped = td::initializeCoreflowTrees(wrapped_problem,&wrapped_plan,in,x,y,
        100.0,true,makeBaseline(wrapped_builds),admit,
        [&](auto& bond,int bx,int by) { wrapped_plan.move(bond,bx,by); });
    td::InitialTreeContext context(stepped_problem,&stepped_plan,in,x,y,100.0,true);
    const auto prepared = td::prepareInitialTreeUnits(context);
    assert(prepared.units.size()==5 && prepared.skipped.missing_timing==1);
    assert(prepared.unit_of_net[0]==prepared.unit_of_net[1] && prepared.unit_of_net[5]==-1);
    assert(prepared.units[prepared.unit_of_net[0]].bond_index==0);
    near(prepared.units[prepared.unit_of_net[0]].record.criticality,9.0/16);
    near(prepared.units[prepared.unit_of_net[2]].record.criticality,1.0/16);
    near(prepared.units[prepared.unit_of_net[3]].record.criticality,1);
    near(prepared.units[prepared.unit_of_net[4]].record.criticality,4.0/16);
    near(prepared.units[prepared.unit_of_net[6]].record.criticality,0);
    const std::vector<int> expected_order{prepared.unit_of_net[3],prepared.unit_of_net[0],
        prepared.unit_of_net[4],prepared.unit_of_net[2],prepared.unit_of_net[6]};
    assert(prepared.priority_order==expected_order);
    td::InitialTreeStats stepped = prepared.skipped;
    auto baseline = makeBaseline(stepped_builds);
    for (int id : prepared.priority_order) {
        const auto& unit = prepared.units[id];
        auto decision = td::optimizeInitialTreeUnit(context,unit,baseline,admit,
            [&](auto& bond,int bx,int by) { stepped_plan.move(bond,bx,by); });
        // Alpha/rank is inherited from design-wide preparation, not reranked
        // to the most-critical value whenever one unit is optimized alone.
        near(decision.record.alpha,unit.record.alpha);
        if (unit.record.nets.front()==3 || unit.record.nets.front()==4) {
            assert(!decision.record.accepted && decision.selected.size()==1);
            const auto& expected = unit.record.nets.front()==3 ? detour : unscorable;
            assert(decision.selected[0].nodes==expected.nodes && decision.selected[0].edges==expected.edges);
            assert(decision.scored==(unit.record.nets.front()==3));
        }
        td::accumulateInitialTreeDecision(stepped,std::move(decision));
    }
    const auto counters = [](const td::InitialTreeStats& s) {
        return std::make_tuple(s.local,s.cut,s.missing_timing,s.unsupported,s.failed,
                              s.accepted,s.congestion_rejected,s.moved,s.pd_sides);
    };
    assert(counters(wrapped)==counters(stepped));
    assert(stepped.failed==1 && stepped.accepted>=1);
    assert(wrapped_builds==stepped_builds);
    for (int n : {2,3,4,6}) assert(stepped_builds[n]==1);
    assert(wrapped.records.size()==stepped.records.size() && wrapped.seeds.size()==stepped.seeds.size());
    const auto recordValues = [](const td::InitialTreeRecord& r) {
        return std::make_tuple(r.nets,r.driver_net,r.driver_terminal,r.criticality,r.alpha,
            r.sites,r.candidates,r.pd_sides,r.accepted,r.moved,r.wire_before,r.wire_after,
            r.loss_before,r.loss_after,r.max_delay_before,r.max_delay_after,
            r.max_stretch_before,r.max_stretch_after);
    };
    for (std::size_t k = 0; k < wrapped.records.size(); ++k)
        assert(recordValues(wrapped.records[k])==recordValues(stepped.records[k]));
    for (const auto& [net,tree] : wrapped.seeds) {
        assert(stepped.seeds.at(net).nodes==tree.nodes && stepped.seeds.at(net).edges==tree.edges);
    }
    assert(wrapped_plan.bonds[0].bx==stepped_plan.bonds[0].bx &&
           wrapped_plan.bonds[0].by==stepped_plan.bonds[0].by);
    assert(wrapped_problem.three_d.bonding_resources[0].blocked_sites==
           stepped_problem.three_d.bonding_resources[0].blocked_sites);
}

void testUpperDieDriver() {
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto p = problem(); auto in = inputs();
    p.nets[0].terminals[0].is_driver = false;
    p.nets[0].terminals[2].is_driver = true; // Lower-side boundary pseudo driver.
    p.nets[1].terminals[0].is_driver = false;
    p.nets[1].terminals[1].is_driver = true;
    in[0].cap_ff = {5,10,123}; in[0].sink_weight = {3,2,456};
    in[0].driver_terminal = 2; in[0].driver_load_price = 99;
    in[1].cap_ff = {789,321}; in[1].sink_weight = {987,654};
    in[1].driver_terminal = 1; in[1].driver_load_price = .7;
    in[1].driver_slack_ps = -100;
    td::InitialTreeTechnology tech; assert(tech.configure(p,x,y));
    const std::vector<td::InitialTree> trees{
        {{{0,0},{2,0},{3,0}},{{0,1},{1,2}}}, {{{2,0},{1,0}},{{0,1}}}};
    const std::vector<embedded::AccessPoint> boundary{{2,2,0},{3,2,0}};
    const auto base = tech.score(p,in,{0,1},trees,boundary,1,1,
                                &p.three_d.bonding_resources[0]);
    assert(base.valid);
    // Upper wire: 2*(.5+20) = 41 ohm*fF; bond: 10*(1+18) = 190.
    // Lower branches add 4*(1+5)=24 and 2*(.5+10)=21 respectively.
    // Both physical source cap and boundary pseudo-driver price are excluded.
    const double left_delay = (41+190+24)*1e-3;
    const double right_delay = (41+190+21)*1e-3;
    const double expected = .7*21 + 3*left_delay + 2*right_delay;
    near(base.wire,4); near(base.max_delay,left_delay); near(base.loss,expected);
    const auto reversed = tech.score(p,in,{1,0},{trees[1],trees[0]},
                                    {boundary[1],boundary[0]},1,1,
                                    &p.three_d.bonding_resources[0]);
    assert(reversed.valid); near(reversed.wire,base.wire);
    near(reversed.max_delay,base.max_delay); near(reversed.loss,base.loss);
    hbt_relocation::Plan plan(p,false);
    const auto result = td::initializeCoreflowTrees(p,&plan,in,x,y,100.0,false,
        chainBaseline,allow,[&](auto& bond,int bx,int by) { plan.move(bond,bx,by); });
    assert(result.cut==1 && result.failed==0 && result.missing_timing==0);
    assert(result.records[0].driver_net==1 && result.records[0].driver_terminal==1);
    near(result.records[0].loss_before,expected);
    in[0].cap_ff[2] *= 1000; in[0].sink_weight[2] *= 1000;
    in[0].driver_load_price *= 1000; in[1].cap_ff[0] *= 1000;
    in[1].sink_weight[0] *= 1000;
    const auto changed_boundary = tech.score(p,in,{0,1},trees,boundary,1,1,
                                            &p.three_d.bonding_resources[0]);
    assert(changed_boundary.valid); near(changed_boundary.loss,base.loss);
}

void testOffsetHbt() {
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto p = problem(); auto in = inputs();
    p.nets[1].terminals[0].access_points[0].x = 4;
    td::InitialTreeTechnology tech; assert(tech.configure(p,x,y));
    const std::vector<td::InitialTree> trees{
        {{{0,0},{2,0},{3,0}},{{0,1},{1,2}}}, {{{4,0},{1,0}},{{0,1}}}};
    const std::vector<embedded::AccessPoint> boundary{{2,2,0},{3,4,0}};
    const auto score = [&] {
        return tech.score(p,in,{0,1},trees,boundary,0,0,
                          &p.three_d.bonding_resources[0]);
    };
    const auto base = score(); assert(base.valid);
    // Wire C=6, sink C=15, bond C=2. The lateral HBT projection offset
    // adds no metal. Shared lower wire contributes 4*(1+21)=88 ohm*fF;
    // local branch adds 21, bond adds 10*(1+8)=90, upper wire adds 39.
    const double local_delay = (88+21)*1e-3;
    const double remote_delay = (88+90+39)*1e-3;
    near(base.wire,6); near(base.max_delay,remote_delay);
    near(base.loss,.7*23 + 2*local_delay + 3*remote_delay);
    near(base.max_stretch,1);
    in[0].cap_ff[2] *= 1000; in[0].sink_weight[2] *= 1000;
    in[1].cap_ff[0] *= 1000; in[1].sink_weight[0] *= 1000;
    in[1].driver_load_price *= 1000;
    assert(score().valid); near(score().loss,base.loss);
}

void testWholeLogicalCeffDriver() {
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto p = problem(); auto in = inputs();
    td::InitialTreeTechnology tech; assert(tech.configure(p,x,y));
    const std::vector<td::InitialTree> trees{
        {{{0,0},{2,0},{3,0}},{{0,1},{1,2}}}, {{{2,0},{1,0}},{{0,1}}}};
    const std::vector<embedded::AccessPoint> boundary{{2,2,0},{3,2,0}};
    auto curve = [](double delay, double slew, int rf) {
        ceff::DriverTable model;
        model.cap_ff={0}; model.delay_ps={delay}; model.slew_ps={slew};
        model.input_rf=rf; model.output_rf=rf; model.ok=true;
        return model;
    };
    in[0].driver_ceff=true;
    in[0].driver_arcs={{{curve(10,100,0),curve(15,80,1)},2},
                       {{curve(7,200,0)},3}};
    in[0].driver_slew_price=5;
    auto score = [&] {
        return tech.score(p,in,{0,1},trees,boundary,0,0,
                          &p.three_d.bonding_resources[0]);
    };
    const auto base=score(); assert(base.valid && base.driver_ceff);
    // Two collapsed cell arcs, each RF maximum priced once, and one
    // downstream maximum-slew term for the complete two-die net.
    near(base.driver.loss_ps,2*15+3*7+5*200);
    near(base.loss,2*15+3*7+5*200 + 2*.101+3*.161);
    near(base.driver.response.y.y1,21); // Wires4 + real pins15 + HBT2.
    near(base.driver.response.ceff,21); // These constant tables have Rd=0.
    const auto swapped=tech.score(p,in,{1,0},{trees[1],trees[0]},
        {boundary[1],boundary[0]},0,0,&p.three_d.bonding_resources[0]);
    assert(swapped.valid && swapped.driver_ceff);
    near(swapped.loss,base.loss);
    near(swapped.driver.response.y.y1,base.driver.response.y.y1);
    near(swapped.driver.response.y.y2,base.driver.response.y.y2);
    near(swapped.driver.response.y.y3,base.driver.response.y.y3);
    // The HBT pseudo driver, boundary caps and old linear source price
    // cannot leak into a complete Ceff-priced comparison.
    in[1].driver_ceff=true; in[1].driver_arcs={{{curve(900,900,0)},999}};
    in[1].driver_slew_price=999; in[1].driver_load_price=999;
    in[0].driver_load_price=999;
    in[0].cap_ff[2]=123456; in[1].cap_ff[0]=123456;
    near(score().loss,base.loss);
    in[1].cap_ff[1]+=4;
    const auto more_load=score(); assert(more_load.valid);
    near(more_load.driver.response.y.y1,25);
    near(more_load.loss-base.loss,2*.004*4+3*.016*4);
    in[1].cap_ff[1]-=4;

    // A finite negative Liberty delay stays in the same objective. A
    // solver/model failure never silently selects the old linear price.
    in[0].driver_arcs={{{curve(-10,100,0)},2}};
    in[0].driver_slew_price=0;
    const auto negative=score(); assert(negative.valid && negative.loss<0);
    near(negative.loss,-20+2*.101+3*.161);
    in[0].driver_arcs[0].transitions[0].ok=false;
    const auto invalid=score(); assert(!invalid.valid && invalid.driver_ceff);
    hbt_relocation::Plan plan(p,false);
    int commits=0;
    const auto kept=td::initializeCoreflowTrees(p,&plan,in,x,y,100,true,
        chainBaseline,allow,[&](auto&,int,int) {++commits;});
    assert(kept.failed==1 && kept.ceff_failed_baselines==1);
    assert(kept.seeds.empty() && kept.accepted==0 && commits==0);
    td::InitialTreeContext context(p,&plan,in,x,y,100,true);
    const auto prepared=td::prepareInitialTreeUnits(context);
    assert(prepared.units.size()==1);
    const auto decision=td::optimizeInitialTreeUnit(context,prepared.units[0],
        chainBaseline,allow,[](auto&,int,int){});
    assert(!decision.scored && decision.ceff_failed_baseline);
    assert(decision.selected.size()==trees.size());
    const std::vector<td::InitialTree> expected{
        chain({{0,0},{3,0},{2,0}}),chain({{2,0},{1,0}})};
    for (std::size_t side=0;side<trees.size();++side) {
        assert(decision.selected[side].nodes==expected[side].nodes);
        assert(decision.selected[side].edges==expected[side].edges);
    }
}

void testCeffSelectsMandatoryPortalByShielding() {
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto p=problem(); auto in=inputs();
    p.nets[0].terminals={pin(1,0,true),pin(2,0,false,true)};
    p.nets[1].terminals={pin(3,0,true,true),pin(3,4)};
    p.existing_hbts[0].bx=0; p.existing_hbts[0].x_dbu=0;
    p.three_d.bonding_resources[0].blocked_sites={{0,0}};
    p.three_d.bonding_resources[0].resistance=3;
    p.three_d.bonding_resources[0].capacitance=.6;
    p.timing.layer_r_ohm_per_um={1000,1000,1000,100,100};
    in[0].cap_ff={0,999}; in[1].cap_ff={999,500};
    in[0].sink_weight={0,999}; in[1].sink_weight={999,0};
    in[0].mapped={1,0}; in[1].mapped={0,1};
    ceff::DriverTable model;
    model.cap_ff={0,1000}; model.delay_ps={5,1005}; model.slew_ps={50,1050};
    model.input_rf=0; model.output_rf=0; model.ok=true;
    in[0].driver_arcs={{{model},1}}; in[0].driver_ceff=true;
    auto linear_problem=p;
    hbt_relocation::Plan plan(p,false);
    const auto result=td::initializeCoreflowTrees(p,&plan,in,x,y,1,true,
        chainBaseline,allow,[&](auto& bond,int bx,int by) {plan.move(bond,bx,by);});
    assert(result.cut==1 && result.ceff_units==1 && result.linear_units==0);
    assert(result.accepted==1 && result.moved==1 && plan.bonds[0].bx>0);
    const auto& record=result.records[0];
    assert(record.driver_ceff && record.ceff_after<record.ceff_before);
    assert(record.driver_loss_after<record.driver_loss_before);
    near(record.wire_before,4); near(record.wire_after,4);
    // Equal wire capacitance and pin load tie under the old linear driver
    // price. Only the topology's shielding changes this driver's decision.
    in[0].driver_ceff=false;
    hbt_relocation::Plan linear_plan(linear_problem,false);
    const auto linear=td::initializeCoreflowTrees(linear_problem,&linear_plan,in,x,y,1,true,
        chainBaseline,allow,[&](auto& bond,int bx,int by) {linear_plan.move(bond,bx,by);});
    assert(linear.cut==1 && linear.ceff_units==0 && linear.linear_units==1);
    assert(linear.accepted==0 && linear.moved==0 && linear_plan.bonds[0].bx==0);
}
std::pair<embedded::Problem,std::vector<timing::InitialNetTiming>> multiProblem() {
    auto p=problem();auto in=inputs();
    p.nets.resize(3);in.resize(3);
    auto boundary=[](int layer,int x,const char* name,bool driver=false) {
        auto t=pin(layer,x,driver,true);t.hbt_instance_name=name;return t;
    };
    p.nets[0].terminals={pin(1,0,true),boundary(2,1,"H0")};
    p.nets[1].terminals={boundary(3,1,"H0",true),pin(3,2),boundary(3,3,"H1")};
    p.nets[2].terminals={boundary(2,3,"H1",true),pin(1,4)};
    p.three_d.bonding_resources[0].blocked_sites={{1,0}};
    auto second=p.three_d.bonding_resources[0];
    second.blocked_sites={{3,0}};second.resistance=20;second.capacitance=4;
    p.three_d.bonding_resources.push_back(second);
    p.existing_hbts={{"H0",0,1,0,2000,0},{"H1",1,3,0,6000,0}};
    in[0].cap_ff={0,999};in[0].sink_weight={0,999};in[0].mapped={1,0};
    in[1].cap_ff={999,5,999};in[1].sink_weight={999,2,999};in[1].mapped={0,1,0};
    in[2].cap_ff={999,10};in[2].sink_weight={999,3};in[2].mapped={0,1};
    in[2].valid=true;in[2].driver_terminal=0;in[2].driver_slack_ps=-100;
    in[2].driver_load_price=999;
    return {p,in};
}

std::string candidateImage(const td::InitialTreeCandidate& c) {
    std::ostringstream out; out << std::hexfloat;
    for (const auto& t:c.trees) {
        out << " T " << t.nodes.size() << ' ' << t.edges.size();
        for (auto xy:t.nodes) out << ' ' << xy[0] << ' ' << xy[1];
        for (auto [a,b]:t.edges) out << ' ' << a << ' ' << b;
    }
    for (const auto& b:c.proposal.boundaries)
        out << " B " << b.net << ' ' << b.terminal << ' ' << b.bond_index
            << ' ' << b.access.layer << ' ' << b.access.x << ' ' << b.access.y;
    for (const auto& site:c.proposal.sites)
        out << " S " << site.bond_index << ' ' << site.bx << ' ' << site.by;
    for (char flag:c.pd) out << " P " << int(flag);
    const auto& v=c.score;
    out << " E " << v.valid << ' ' << v.driver_ceff << ' ' << v.wire << ' ' << v.loss
        << ' ' << v.max_delay << ' ' << v.max_stretch << ' ' << v.driver.valid
        << ' ' << v.driver.loss_ps << ' ' << v.driver.output_slew_ps
        << ' ' << v.driver.response.ceff << ' ' << v.driver.response.y.y1
        << ' ' << v.driver.response.y.y2 << ' ' << v.driver.response.y.y3;
    return out.str();
}

void testFrozenParallelBatchAndSerialAdmission() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    auto [p,in]=multiProblem();
    p.timing.layer_r_ohm_per_um={100,100,100,1,1};
    p.timing.layer_c_ff_per_um.assign(5,.1);
    p.nets.resize(12);in.resize(12);
    for (int net=3;net<12;++net) {
        p.nets[net].terminals={pin(1,0,true),pin(1,4)};
        in[net].valid=true;in[net].driver_terminal=0;
        in[net].driver_slack_ps=net%2?10:-10; // Ordinary noncritical nets still participate.
        in[net].cap_ff={0,10};in[net].sink_weight={0,2};in[net].mapped={1,1};
    }
    ceff::DriverTable curve;curve.cap_ff={0,1000};curve.delay_ps={5,1005};
    curve.slew_ps={50,1050};curve.ok=true;
    for (int net: {0,3,4,5,6,7,8,9,10,11}) {
        in[net].driver_ceff=true;in[net].driver_arcs={{{curve},1}};in[net].driver_slew_price=.25;
    }
    hbt_relocation::Plan plan(p,false);
    td::InitialTreeContext context(p,&plan,in,x,y,100,true);
    const auto prepared=td::prepareInitialTreeUnits(context);
    assert(prepared.units.size()==10);
    std::vector<const td::InitialTreeUnit*> units;
    for (int id:prepared.priority_order) units.push_back(&prepared.units[id]);
    std::map<int,std::vector<td::InitialXY>> original;
    for (int net=0;net<12;++net) for (const auto& t:p.nets[net].terminals) {
        const auto& a=t.access_points[0];original[net].push_back({a.x,a.y});
    }
    const td::InitialTree detour{{{0,0},{0,1},{4,1},{4,0}},{{0,1},{1,2},{2,3}}};
    const auto baseline=[&](int net,const auto& points,td::InitialXY root) {
        if (points==original.at(net)) return net<3?chain(points):detour;
        const auto value=coreflow::build(points,root,x,y,0);
        return td::InitialTree{value.tree.nodes,value.tree.edges};
    };
    int single_workers=0,parallel_workers=0;
    const auto single=td::generateInitialTreeBatch(context,units,baseline,1,&single_workers);
    const auto parallel=td::generateInitialTreeBatch(context,units,baseline,4,&parallel_workers);
    std::vector<td::InitialTreeCandidatePool> task_pools;
    JoinedTaskTeam team;
    team.run(4,[&]{task_pools=td::generateInitialTreeBatch(context,units,baseline,4,nullptr,&team);});
    assert(single_workers==1);
#ifdef _OPENMP
    assert(parallel_workers==4);
#else
    assert(parallel_workers==1);
#endif
    assert(single.size()==parallel.size() && plan.bonds[0].bx==1 && plan.bonds[1].bx==3);
    std::size_t cut=0,total_candidates=0;
    for (std::size_t i=0;i<single.size();++i) {
        const auto& a=single[i];const auto& b=parallel[i];
        assert(a.work.scored && a.work.record.driver_ceff);
        assert(a.candidates.size()==b.candidates.size());total_candidates+=a.candidates.size();
        assert(a.candidates.size()==task_pools[i].candidates.size());
        for (std::size_t j=0;j<a.candidates.size();++j) {
            assert(candidateImage(a.candidates[j])==candidateImage(b.candidates[j]));
            assert(candidateImage(a.candidates[j])==candidateImage(task_pools[i].candidates[j]));
        }
        const auto counters=[](const auto& r) {return std::make_tuple(
            r.nets,r.criticality,r.alpha,r.candidates,r.sites,r.score_evaluations,
            r.score_cache_hits,r.pd_builds,r.pd_cache_hits,r.baseline_builds,r.baseline_cache_hits);};
        assert(counters(a.work.record)==counters(b.work.record));
        if (a.work.record.nets.size()>1) cut=i;
        else assert(a.work.record.pd_builds==1 && a.candidates.size()>=2);
    }
    // An attractive but currently blocked winner must not hide a worse
    // generated alternative. Keep the complete valid candidate pool.
    const auto& pool=single[cut];assert(pool.candidates.size()>2);
    const double original_cost=pool.candidates[0].score.objective(100);
    std::size_t alternative=0,best=0;
    for (std::size_t j=1;j<pool.candidates.size();++j)
        if (pool.candidates[j].score.objective(100)<pool.candidates[best].score.objective(100)-1e-9) best=j;
    for (std::size_t j=1;j<pool.candidates.size();++j)
        if (pool.candidates[j].score.objective(100)<original_cost-1e-9 &&
            pool.candidates[j].score.objective(100)>pool.candidates[best].score.objective(100)+1e-9) {
            alternative=j;break;
        }
    assert(best!=0 && alternative!=0);
    auto geometry=[](const auto& trees,const auto& proposal) {
        td::InitialTreeCandidate c;c.trees=trees;c.proposal=proposal;return candidateImage(c);
    };
    const auto permitted=geometry(pool.candidates[alternative].trees,pool.candidates[alternative].proposal);
    const auto solves_before=ceff::solves().load();
    std::vector<int> committed[2];
    for (int run=0;run<2;++run) {
        const auto& batch=run?parallel:single;
        for (std::size_t i=0;i<batch.size();++i) {
            const auto decision=td::admitInitialTreeCandidates(batch[i],
                [&](const auto&,const auto& incumbent,const auto& trees,const auto& proposal) {
                    assert(incumbent.size()==batch[i].candidates[0].trees.size());
                    return i!=cut || geometry(trees,proposal)==permitted;
                },[&](const auto&) {committed[run].push_back(int(i));});
            assert(decision.scored && decision.record.accepted);
            assert(decision.record.score_evaluations==batch[i].work.record.score_evaluations);
            if (i==cut) {
                assert(geometry(decision.selected,decision.proposal)==permitted);
                assert(decision.record.loss_after==pool.candidates[alternative].score.loss);
            }
        }
    }
    assert(committed[0]==committed[1] && committed[0].size()==units.size());
    assert(ceff::solves().load()==solves_before); // No serial RC/Ceff evaluation.
    const auto rejected=td::admitInitialTreeCandidates(pool,
        [](const auto&,const auto&,const auto&,const auto&) {return false;},
        [](const auto&) {assert(false);});
    assert(!rejected.record.accepted && rejected.congestion_rejected>0);
    assert(geometry(rejected.selected,rejected.proposal)==geometry(pool.candidates[0].trees,pool.candidates[0].proposal));
    assert(plan.bonds[0].bx==1 && plan.bonds[1].bx==3 && ceff::solves().load()==solves_before);
    bool threw=false;
    try {
        (void)td::generateInitialTreeBatch(context,units,
            [&](int net,const auto& points,td::InitialXY root) {
                if (net==3) throw std::runtime_error("intentional worker failure");
                return baseline(net,points,root);
            },4);
    } catch (const std::runtime_error& e) {threw=std::string(e.what())=="intentional worker failure";}
    assert(threw && plan.bonds[0].bx==1 && plan.bonds[1].bx==3);
    std::cout << "initial_parallel_batch units=" << units.size() << " candidates=" << total_candidates
              << " workers=" << parallel_workers << " candidate_order_exact=1 serial_ceff_solves=0 failure_atomic=1\n";
}

void testParallelHbtContentionAndInvalidBaseline() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    auto setup=[] {
        auto p=problem();p.nets.resize(4);
        p.timing.layer_r_ohm_per_um={100,100,100,1,1};
        p.timing.layer_c_ff_per_um.assign(5,.1);
        p.existing_hbts.clear();p.three_d.bonding_resources[0].blocked_sites={{1,0},{3,0}};
        std::vector<timing::InitialNetTiming> in(4);
        for (int component=0;component<2;++component) {
            const int lower=2*component,upper=lower+1,site=1+2*component;
            const auto name="H"+std::to_string(component);
            auto a=pin(2,site,false,true),b=pin(3,site,true,true);
            a.hbt_instance_name=b.hbt_instance_name=name;
            p.nets[lower].terminals={pin(1,0,true),a};
            p.nets[upper].terminals={b,pin(3,4)};
            p.existing_hbts.push_back({name,0,site,0,2000*site,0});
            in[lower].valid=in[upper].valid=true;
            in[lower].driver_terminal=in[upper].driver_terminal=0;
            in[lower].driver_slack_ps=-200+100*component;
            in[lower].cap_ff={0,999};in[lower].sink_weight={0,999};in[lower].mapped={1,0};
            in[upper].cap_ff={999,10};in[upper].sink_weight={999,1};in[upper].mapped={0,1};
            ceff::DriverTable driver;driver.cap_ff={0};driver.delay_ps={5};
            driver.slew_ps={100};driver.ok=true;
            in[lower].driver_ceff=true;in[lower].driver_arcs={{{driver},1}};
        }
        return std::make_pair(p,in);
    };
    std::vector<std::string> candidate_images[2];
    std::vector<std::pair<int,int>> final_sites[2];
    for (int run=0;run<2;++run) {
        auto [p,in]=setup();hbt_relocation::Plan plan(p,false);
        td::InitialTreeContext context(p,&plan,in,x,y,100,true);
        const auto prepared=td::prepareInitialTreeUnits(context);assert(prepared.units.size()==2);
        std::vector<const td::InitialTreeUnit*> units;
        for (int id:prepared.priority_order) units.push_back(&prepared.units[id]);
        auto pools=td::generateInitialTreeBatch(context,units,chainBaseline,run?4:1);
        for (const auto& pool:pools) {
            assert(pool.work.record.accepted && pool.work.proposal.sites[0].bx==0);
            for (const auto& candidate:pool.candidates) candidate_images[run].push_back(candidateImage(candidate));
        }
        int commits=0,rejected=0;
        std::vector<int> publications(p.nets.size(),0);
        for (auto& pool:pools) {
            std::vector<std::pair<int,int>> before_sites;
            for (const auto& bond:plan.bonds) before_sites.push_back({bond.bx,bond.by});
            const auto before_blocked=p.three_d.bonding_resources[0].blocked_sites;
            std::vector<std::array<int,3>> before_access;
            for (const auto& net:p.nets) for (const auto& t:net.terminals) {
                const auto& a=t.access_points[t.preferred_access_point];
                before_access.push_back({a.layer,a.x,a.y});
            }
            const auto solves_before=ceff::solves().load();
            const auto decision=td::selectInitialTreeCandidates(std::move(pool),
                [&](const auto&,const auto&,const auto&,const auto& proposal) {
                    for (const auto& site:proposal.sites)
                        if (!plan.available(plan.bonds[site.bond_index],site.bx,site.by)) {++rejected;return false;}
                    return true;
                });
            assert(decision.scored && decision.record.accepted && decision.record.driver_ceff);
            assert(decision.record.loss_after<decision.record.loss_before);
            assert(ceff::solves().load()==solves_before);
            assert(p.three_d.bonding_resources[0].blocked_sites==before_blocked);
            for (std::size_t i=0;i<plan.bonds.size();++i)
                assert(std::make_pair(plan.bonds[i].bx,plan.bonds[i].by)==before_sites[i]);
            std::size_t terminal=0;
            for (const auto& net:p.nets) for (const auto& t:net.terminals) {
                const auto& a=t.access_points[t.preferred_access_point];
                assert((before_access[terminal++]==std::array<int,3>{a.layer,a.x,a.y}));
            }
            // First publication belongs to the outer scheduler, after the
            // complete decision has been selected without mutating the Plan.
            assert(decision.selected.size()==decision.record.nets.size());
            for (int net:decision.record.nets) assert(++publications[net]==1);
            ++commits;
            for (const auto& site:decision.proposal.sites)
                plan.move(plan.bonds[site.bond_index],site.bx,site.by);
        }
        assert(commits==2 && rejected>0 && plan.bonds[0].bx==0 && plan.bonds[1].bx==2);
        for (int count:publications) assert(count==1);
        for (const auto& b:plan.bonds) final_sites[run].push_back({b.bx,b.by});
        assert(p.existing_hbts.size()==2 && p.three_d.bonding_resources[0].blocked_sites.size()==2);
        for (const auto& b:plan.bonds) for (const auto& end:b.ends) {
            const auto& a=p.nets[end.net].terminals[end.terminal].access_points[0];
            const auto expected=plan.access(b,b.bx,b.by,end);
            assert(a.layer==expected[0] && a.x==expected[1] && a.y==expected[2]);
        }
    }
    assert(candidate_images[0]==candidate_images[1] && final_sites[0]==final_sites[1]);
    // A failed source model keeps the full original geometry and publishes
    // neither the generator's tentative choice nor non-incumbent metrics.
    auto p=problem();auto in=inputs();hbt_relocation::Plan plan(p,false);
    in[0].driver_ceff=true;ceff::DriverTable invalid;invalid.ok=false;
    in[0].driver_arcs={{{invalid},1}};
    td::InitialTreeContext context(p,&plan,in,x,y,100,true);
    const auto prepared=td::prepareInitialTreeUnits(context);
    auto pools=td::generateInitialTreeBatch(context,{&prepared.units[0]},chainBaseline,4);
    assert(pools.size()==1 && !pools[0].work.scored && pools[0].work.ceff_failed_baseline);
    const auto incumbent=pools[0].candidates[0];
    const auto decision=td::selectInitialTreeCandidates(std::move(pools[0]),
        [](const auto&,const auto&,const auto&,const auto&) {assert(false);return true;});
    assert(!decision.scored && !decision.record.accepted && !decision.record.moved);
    assert(decision.ceff_failed_baseline && decision.selected.size()==2);
    for (std::size_t i=0;i<decision.selected.size();++i) {
        assert(decision.selected[i].nodes==incumbent.trees[i].nodes);
        assert(decision.selected[i].edges==incumbent.trees[i].edges);
    }
    assert(decision.record.loss_before==decision.record.loss_after &&
           decision.record.wire_before==decision.record.wire_after &&
           decision.record.ceff_before==decision.record.ceff_after);
    assert(plan.bonds[0].bx==2 && p.nets[0].terminals[2].access_points[0].x==2);
    std::cout << "initial_parallel_shared_plan components=2 contested_frozen_site=0 committed_sites=0,2"
                 " identity_preserved=1 invalid_baseline_retained=1 unpublished_selection=1"
                 " selection_ceff_solves=0 publication_once_per_net=1\n";
}

void testMultipleMandatoryBonds() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    auto [p,in]=multiProblem();
    hbt_relocation::Plan plan(p,false);
    td::InitialTreeContext context(p,&plan,in,x,y,100,false);
    auto prepared=td::prepareInitialTreeUnits(context);
    assert(prepared.units.size()==1 && prepared.skipped.unsupported==0);
    const auto unit=prepared.units[0];
    assert((unit.bond_indices==std::vector<int>{0,1}));
    assert((unit.record.nets==std::vector<int>{0,1,2}) && unit.record.driver_net==0);
    int commits=0;
    const auto admit=[](const auto&,const auto&,const auto&,const td::InitialTreeProposal&) {return true;};
    auto decision=td::optimizeInitialTreeComponent(context,unit,chainBaseline,admit,
        [&](const td::InitialTreeProposal&) {++commits;});
    assert(decision.scored && !decision.record.accepted && commits==0);
    assert(decision.selected.size()==3 && decision.proposal.boundaries.size()==4 && decision.proposal.sites.size()==2);
    near(decision.record.wire_before,4);near(decision.record.max_delay_before,.634);
    near(decision.record.loss_before,20.046);
    // Every boundary pseudo-driver/load is excluded; two HBT R/C values are
    // different and their pi charges are counted once in the complete tree.
    for (int net=0;net<3;++net) for (int j=0;j<int(p.nets[net].terminals.size());++j)
        if (p.nets[net].terminals[j].is_hbt_boundary) {
            in[net].cap_ff[j]*=1000;in[net].sink_weight[j]*=1000;
        }
    in[1].driver_load_price=in[2].driver_load_price=1000000;
    auto score=context.technology.scoreComponent(p,in,unit.record.nets,decision.selected,decision.proposal,0,0,&plan);
    assert(score.valid);near(score.loss,20.046);
    // The same complete graph is source-rooted correctly from the other die.
    p.nets[0].terminals[0].is_driver=false;p.nets[0].terminals[1].is_driver=true;
    p.nets[1].terminals[0].is_driver=false;p.nets[1].terminals[1].is_driver=true;
    in[0].cap_ff[0]=7;in[0].sink_weight[0]=2;in[0].driver_terminal=1;
    in[1].driver_terminal=1;in[1].driver_load_price=.7;
    prepared=td::prepareInitialTreeUnits(context);
    assert(prepared.units.size()==1 && prepared.units[0].record.driver_net==1);
    score=context.technology.scoreComponent(p,in,unit.record.nets,decision.selected,decision.proposal,1,1,&plan);
    assert(score.valid);near(score.max_delay,.312);near(score.loss,20.088);
}

void testMultiBondCeffAndJointMovement() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    auto [p,in]=multiProblem();
    p.timing.layer_r_ohm_per_um={100,100,100,1,1};
    p.timing.layer_c_ff_per_um.assign(5,.1);
    in[0].driver_load_price=0;
    hbt_relocation::Plan plan(p,false);
    td::InitialTreeContext context(p,&plan,in,x,y,100,true);
    const auto prepared=td::prepareInitialTreeUnits(context);
    int rejected=0,commits=0;
    const auto reject=[&](const auto& nets,const auto& before,const auto& after,const td::InitialTreeProposal& proposal) {
        assert(nets.size()==3 && before.size()==3 && after.size()==3);
        assert(proposal.boundaries.size()==4 && proposal.sites.size()==2);
        assert(plan.bonds[0].bx==1 && plan.bonds[1].bx==3);++rejected;return false;
    };
    const auto kept=td::optimizeInitialTreeComponent(context,prepared.units[0],chainBaseline,reject,
        [&](const td::InitialTreeProposal&) {++commits;});
    assert(kept.scored && !kept.record.accepted && rejected>0 && commits==0);
    assert(plan.bonds[0].bx==1 && plan.bonds[1].bx==3);
    const auto accepted=td::optimizeInitialTreeComponent(context,prepared.units[0],chainBaseline,
        [](const auto&,const auto&,const auto&,const td::InitialTreeProposal&) {return true;},
        [&](const td::InitialTreeProposal& proposal) {
            ++commits;
            // No partial mutation happens during candidate enumeration.
            assert(plan.bonds[0].bx==1 && plan.bonds[1].bx==3);
            for (const auto& endpoint:proposal.boundaries) {
                const auto& original=plan.bonds[endpoint.bond_index];
                assert(std::any_of(original.ends.begin(),original.ends.end(),[&](const auto& e) {
                    return e.net==endpoint.net && e.terminal==endpoint.terminal;
                }));
            }
            for (const auto& site:proposal.sites) plan.move(plan.bonds[site.bond_index],site.bx,site.by);
        });
    assert(accepted.scored && accepted.record.accepted && accepted.record.moved && commits==1);
    assert(accepted.record.loss_after<accepted.record.loss_before);
    assert(plan.bonds[0].bx==0 && plan.bonds[1].bx==4);
    assert(p.existing_hbts.size()==2 && p.nets.size()==3);
    // Constant RF curves isolate Ceff/RC accounting: only the real driver's
    // arcs and slew price are used for all three subnets and both bonds.
    ceff::DriverTable curve;curve.cap_ff={0};curve.delay_ps={10};curve.slew_ps={100};curve.ok=true;
    in[0].driver_ceff=true;in[0].driver_arcs={{{curve},2}};in[0].driver_slew_price=3;
    in[1].driver_ceff=true;in[1].driver_arcs={{{curve},1000}};in[1].driver_slew_price=1000;
    auto score=context.technology.scoreComponent(p,in,prepared.units[0].record.nets,
        accepted.selected,accepted.proposal,0,0,&plan);
    assert(score.valid && score.driver_ceff);near(score.driver.loss_ps,320);
    near(score.driver.response.y.y1,15+4*.1+2+4);
    in[0].driver_arcs[0].transitions[0].ok=false;
    score=context.technology.scoreComponent(p,in,prepared.units[0].record.nets,
        accepted.selected,accepted.proposal,0,0,&plan);
    assert(!score.valid && score.driver_ceff);
}

void testCyclicMandatoryIdentityRetained() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    auto [p,in]=multiProblem();
    auto a=pin(2,4,false,true),b=pin(3,4,false,true);
    a.hbt_instance_name=b.hbt_instance_name="H2";
    p.nets[0].terminals.push_back(a);p.nets[1].terminals.push_back(b);
    p.existing_hbts.push_back({"H2",0,4,0,8000,0});
    p.three_d.bonding_resources[0].blocked_sites.push_back({4,0});
    hbt_relocation::Plan plan(p,false);
    td::InitialTreeContext context(p,&plan,in,x,y,100,true);
    const auto prepared=td::prepareInitialTreeUnits(context);
    assert(prepared.units.empty() && prepared.skipped.cyclic_components==1);
    assert(p.existing_hbts.size()==3 && plan.bonds.size()==3);
    assert((prepared.unit_of_net==std::vector<int>{-1,-1,-1}));
}

void testModerateMandatoryComponent(int count) {
    auto p=problem();p.x_grids=2*count+1;p.x_edge_lengths.assign(2*count,2000);
    p.nets.assign(count,{});p.existing_hbts.clear();
    auto& resource=p.three_d.bonding_resources[0];
    resource.num_x=2*count+1;resource.blocked_sites.clear();resource.resistance=3;resource.capacitance=.6;
    std::vector<timing::InitialNetTiming> in(count);
    for (int net=0;net<count;++net) {
        const int layer=net%2?3:1,boundary_layer=net%2?3:2;
        if (!net) p.nets[net].terminals.push_back(pin(layer,0,true));
        else {
            auto t=pin(boundary_layer,2*net,true,true);t.hbt_instance_name="H"+std::to_string(net-1);
            p.nets[net].terminals.push_back(t);
        }
        p.nets[net].terminals.push_back(pin(layer,2*net+1));
        if (net+1<count) {
            auto t=pin(boundary_layer,2*net+2,false,true);t.hbt_instance_name="H"+std::to_string(net);
            p.nets[net].terminals.push_back(t);
            p.existing_hbts.push_back({t.hbt_instance_name,0,2*net+2,0,4000*(net+1),0});
            resource.blocked_sites.push_back({2*net+2,0});
        }
        const auto size=p.nets[net].terminals.size();
        in[net].valid=true;in[net].driver_terminal=0;in[net].driver_slack_ps=-100;
        in[net].cap_ff.assign(size,1000);in[net].sink_weight.assign(size,1000);in[net].mapped.assign(size,0);
        in[net].cap_ff[1]=5;in[net].sink_weight[1]=1;in[net].mapped[1]=1;
        if (!net) {in[net].cap_ff[0]=0;in[net].sink_weight[0]=0;in[net].mapped[0]=1;}
    }
    std::vector<double> x(2*count+1),y{0,1};std::iota(x.begin(),x.end(),0.0);
    hbt_relocation::Plan plan(p,false);
    td::InitialTreeContext context(p,&plan,in,x,y,1,false);
    const auto prepared=td::prepareInitialTreeUnits(context);
    assert(prepared.units.size()==1 && int(prepared.units[0].record.nets.size())==count);
    assert(int(prepared.units[0].bond_indices.size())==count-1);
    int commits=0;
    const auto decision=td::optimizeInitialTreeComponent(context,prepared.units[0],chainBaseline,
        [](const auto&,const auto&,const auto&,const td::InitialTreeProposal&) {return true;},
        [&](const td::InitialTreeProposal&) {++commits;});
    assert(decision.scored && !decision.record.accepted && commits==0);
    assert(int(decision.proposal.sites.size())==count-1 && int(decision.proposal.boundaries.size())==2*(count-1));
    assert(decision.record.candidates<=2*count+4); // No 2^count topology product.
    near(decision.record.wire_before,2*count-1);
    auto stats=prepared.skipped;td::accumulateInitialTreeDecision(stats,decision);
    assert(stats.cut==1 && stats.local==0 && stats.multi_hbt==1);
}

}

void testBaselineCacheExactKeyAndLifetime() {
    using namespace td;
    InitialTreeRecord record;
    int builds=0,generation=0;
    const std::vector<InitialXY> pins{{1,0},{2,0},{1,0}};
    auto build=[&](int net,const std::vector<InitialXY>& ordered,InitialXY root) {
        ++builds;
        return InitialTree{{{generation,net},root,ordered[0]},{{0,1},{1,2}}};
    };
    {
        initial_tree_detail::BaselineTreeCache cache(record);
        const auto a=cache.get(0,pins,{1,0},build);
        assert(cache.get(0,pins,{1,0},build).nodes==a.nodes);
        auto reordered=pins;std::swap(reordered[0],reordered[1]);
        cache.get(0,reordered,{1,0},build); // Preserve ordered terminal identity.
        cache.get(0,{{1,0},{2,0}},{1,0},build); // Preserve repeated pins.
        cache.get(0,pins,{2,0},build); // Preserve source root.
        cache.get(1,pins,{1,0},build); // Distinct input nets can use other layers.
        assert(builds==5 && record.baseline_builds==5 && record.baseline_cache_hits==1);
        auto empty=[&](int,const auto&,InitialXY){++builds;return InitialTree{};};
        assert(cache.get(2,pins,{1,0},empty).nodes.empty());
        assert(cache.get(2,pins,{1,0},empty).nodes.empty());
        assert(builds==6 && record.baseline_cache_hits==2);
    }
    ++generation;
    initial_tree_detail::BaselineTreeCache next_unit(record);
    assert(next_unit.get(0,pins,{1,0},build).nodes[0][0]==1);
    assert(builds==7); // A later resource background must call the builder anew.
}

void testBaselineReuseWholeComponentEquivalence() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    std::uint64_t fingerprint=1469598103934665603ULL;
    auto mix=[&](const std::string& value) {for(unsigned char c:value)fingerprint=(fingerprint^c)*1099511628211ULL;};
    long long calls=0,admissions=0,commits_total=0,candidates=0,hits=0;
    for(int mode=0;mode<12;++mode) {
        auto [p,in]=multiProblem();
        p.timing.layer_r_ohm_per_um={100,100,100,1,1};
        p.timing.layer_c_ff_per_um.assign(5,.1);in[0].driver_load_price=0;
        if(mode%2) {
            ceff::DriverTable curve;curve.cap_ff={0};curve.delay_ps={10};curve.slew_ps={100};curve.ok=true;
            in[0].driver_ceff=true;in[0].driver_arcs={{{curve},2}};in[0].driver_slew_price=3;
        }
        if(mode>=6) {
            // Source in the middle subnet reverses the first HBT direction.
            p.nets[0].terminals[0].is_driver=false;p.nets[0].terminals[1].is_driver=true;
            p.nets[1].terminals[0].is_driver=false;p.nets[1].terminals[1].is_driver=true;
            in[0].cap_ff[0]=7;in[0].sink_weight[0]=2;in[0].mapped[0]=1;in[0].driver_terminal=1;
            in[1].driver_terminal=1;in[1].driver_load_price=.7;
            in[1].driver_ceff=in[0].driver_ceff;in[1].driver_arcs=in[0].driver_arcs;in[1].driver_slew_price=in[0].driver_slew_price;
        }
        hbt_relocation::Plan plan(p,false);
        td::InitialTreeContext context(p,&plan,in,x,y,100,true);
        const auto prepared=td::prepareInitialTreeUnits(context);assert(prepared.units.size()==1);
        std::map<std::tuple<int,std::vector<td::InitialXY>,td::InitialXY>,int> keys;
        int generation=0,checks=0,commits=0,baseline_calls=0;
        auto baseline=[&](int net,const auto& pins,td::InitialXY root) {
            assert(generation==0 && plan.bonds[0].bx==1 && plan.bonds[1].bx==3);
            ++keys[{net,pins,root}];++baseline_calls;return chain(pins);
        };
        std::ostringstream state;state<<std::setprecision(17)<<mode<<':';
        auto treeImage=[&](const td::InitialTree& tree) {
            state<<'N'<<tree.nodes.size();for(auto n:tree.nodes)state<<','<<n[0]<<','<<n[1];
            state<<'E'<<tree.edges.size();for(auto e:tree.edges)state<<','<<e.first<<','<<e.second;
        };
        auto proposalImage=[&](const td::InitialTreeProposal& proposal) {
            for(auto s:proposal.sites)state<<'S'<<s.bond_index<<','<<s.bx<<','<<s.by;
            for(auto b:proposal.boundaries)state<<'B'<<b.net<<','<<b.terminal<<','<<b.bond_index<<','<<b.access.layer<<','<<b.access.x<<','<<b.access.y;
        };
        auto admit=[&](const auto& nets,const auto& before,const auto& after,const td::InitialTreeProposal& proposal) {
            assert(generation==0 && plan.bonds[0].bx==1 && plan.bonds[1].bx==3);
            ++checks;state<<"admit";for(int net:nets)state<<net<<',';
            for(const auto& t:before)treeImage(t);
            for(const auto& t:after)treeImage(t);
            proposalImage(proposal);
            return mode%3==1 || (mode%3==2 && checks%2==0);
        };
        auto commit=[&](const td::InitialTreeProposal& proposal) {
            assert(generation==0);++generation;++commits;proposalImage(proposal);
            for(auto site:proposal.sites)plan.move(plan.bonds[site.bond_index],site.bx,site.by);
        };
        const auto result=td::optimizeInitialTreeComponent(context,prepared.units[0],baseline,admit,commit);
        assert(result.scored);const auto& r=result.record;
        assert((r.accepted?1:0)==commits);
        state<<"result"<<result.scored<<','<<result.congestion_rejected<<','<<result.ceff_failed_baseline;
        state<<','<<r.accepted<<','<<r.moved<<','<<r.sites<<','<<r.candidates<<','<<r.pd_sides;
        for(double value:{r.wire_before,r.wire_after,r.loss_before,r.loss_after,r.max_delay_before,r.max_delay_after,r.max_stretch_before,r.max_stretch_after,r.ceff_before,r.ceff_after,r.driver_loss_before,r.driver_loss_after,r.driver_slew_before,r.driver_slew_after})state<<','<<value;
        for(const auto& t:result.selected)treeImage(t);
        proposalImage(result.proposal);
        state<<"end"<<checks<<','<<commits<<','<<plan.bonds[0].bx<<','<<plan.bonds[1].bx;
        assert(baseline_calls==r.baseline_builds);
        assert(r.baseline_builds==int(keys.size()));
        for(const auto& key:keys)assert(key.second==1);
        hits+=r.baseline_cache_hits;
        mix(state.str());calls+=baseline_calls;admissions+=checks;commits_total+=commits;candidates+=r.candidates;
    }
    std::cout<<"baseline_cache_equivalence fingerprint="<<fingerprint<<" baseline_calls="<<calls
             <<" hits="<<hits<<" admission_calls="<<admissions<<" commits="<<commits_total
             <<" candidates="<<candidates<<'\n';
    assert(hits>0);
}

void testSerialResourceCostSelectsTotalCostMinimum() {
    td::InitialTreeCandidatePool pool;
    pool.work.scored=true; pool.work.record.nets={0}; pool.work.record.driver_net=0;
    pool.timing_um_per_ps=1;
    for (int i=0;i<4;++i) {
        td::InitialTreeCandidate candidate;
        candidate.trees={{{{i,0}}, {}}}; candidate.pd={char(i!=0)};
        candidate.score.valid=true; candidate.score.wire=10;
        candidate.score.loss=std::vector<double>{90,50,60,100}[i];
        pool.candidates.push_back(candidate);
    }
    int resources=0,commits=0;
    auto price=[&](const auto&,const auto&,const auto& trees,const auto&) {
        ++resources;
        return std::vector<double>{0,35,5,-100}[trees[0].nodes[0][0]];
    };
    const auto selected=td::admitInitialTreeCandidates(pool,
        [](const auto&,const auto&,const auto&,const auto&) {return true;},
        [&](const auto&) {++commits;},price);
    // Electrical 110 with a resource delta of -100 wins total cost 10,
    // despite its larger electrical term than the original cost of 100.
    assert(selected.record.accepted && selected.selected[0].nodes[0][0]==3);
    assert(selected.record.loss_after==100 && resources==3 && commits==1);
    auto partial=pool; partial.candidates.pop_back();
    const auto intermediate=td::selectInitialTreeCandidates(partial,
        [](const auto&,const auto&,const auto&,const auto&) {return true;},price);
    assert(intermediate.record.accepted && intermediate.selected[0].nodes[0][0]==2);
    resources=0; commits=0;
    const auto forbidden=td::admitInitialTreeCandidates(pool,
        [](const auto&,const auto&,const auto&,const auto&) {return false;},
        [&](const auto&) {++commits;},price);
    assert(!forbidden.record.accepted && resources==0 && commits==0);
    const auto blocked=td::selectInitialTreeCandidates(pool,
        [](const auto&,const auto&,const auto&,const auto&) {return true;},
        [](const auto&,const auto&,const auto&,const auto&) {return std::numeric_limits<double>::infinity();});
    assert(!blocked.record.accepted && blocked.selected[0].nodes[0][0]==0);
    const auto expensive=td::selectInitialTreeCandidates(pool,
        [](const auto&,const auto&,const auto&,const auto&) {return true;},
        [](const auto&,const auto&,const auto&,const auto&) {return 100.;});
    assert(!expensive.record.accepted); // Better electrical terms alone do not win.
}

void testSelectiveOrdinaryNetStillUsesAdmission() {
    const std::vector<double> x{0,1,2,3,4},y{0,1};
    auto p=problem();auto in=inputs();p.nets.resize(1);p.existing_hbts.clear();
    p.nets[0].terminals={pin(1,0,true),pin(1,4)};
    in.resize(1);in[0].cap_ff={0,10};in[0].sink_weight={0,2};in[0].mapped={1,1};
    in[0].driver_slack_ps=10;
    const td::InitialTree incumbent{{{0,0},{0,1},{4,1},{4,0}},{{0,1},{1,2},{2,3}}};
    const auto baseline=[&](int,const auto&,td::InitialXY){return incumbent;};
    int checks=0;
    const auto reject=[&](const auto&,const auto&,const auto&,const auto&){++checks;return false;};
    const auto commit=[](const td::InitialTreeProposal&){};
    setenv("MYGR_SELECTIVE_ROUTING","1",1);
    td::InitialTreeContext context(p,nullptr,in,x,y,100.0,false);
    const auto prepared=td::prepareInitialTreeUnits(context);assert(prepared.units.size()==1);
    const auto rejected=td::optimizeInitialTreeComponent(context,prepared.units[0],baseline,reject,commit);
    assert(rejected.record.reduced_search && checks>0 && !rejected.record.accepted);
    const auto admit=[](const auto&,const auto&,const auto&,const auto&){return true;};
    const auto accepted=td::optimizeInitialTreeComponent(context,prepared.units[0],baseline,admit,commit);
    assert(accepted.record.reduced_search && accepted.record.accepted);
    assert(accepted.record.loss_after<accepted.record.loss_before);
    unsetenv("MYGR_SELECTIVE_ROUTING");
}

int main() {
    testDiagonalIncumbentCanBeScored();
    // Geometry/electrical fixtures below predate reference-path TNS. Keep their
    // explicit legacy rank; exercise the new production default separately.
    setenv("MYGR_TC_RANK","wns",1);
    testSelectiveOrdinaryNetStillUsesAdmission();
    testSerialResourceCostSelectsTotalCostMinimum();
    testBaselineCacheExactKeyAndLifetime();
    testBaselineReuseWholeComponentEquivalence();
    testComponentExactReuseKeepsAdmission();
    testFrozenParallelBatchAndSerialAdmission();
    testParallelHbtContentionAndInvalidBaseline();
    testMultipleMandatoryBonds();
    testMultiBondCeffAndJointMovement();
    testCyclicMandatoryIdentityRetained();
    testModerateMandatoryComponent(12);
    testModerateMandatoryComponent(64);
    testProductionBaselineIsPreserved();
    testPreparedUnitsMatchWholeDesignWrapper();
    testUpperDieDriver();
    testOffsetHbt();
    testWholeLogicalCeffDriver();
    testCeffSelectsMandatoryPortalByShielding();
    const std::vector<double> x{0,1,2,3,4}, y{0,1};
    auto p = problem(); auto in = inputs();
    td::InitialTreeTechnology tech; assert(tech.configure(p, x, y));
    const std::vector<td::InitialTree> trees{
        {{{0,0},{2,0},{3,0}},{{0,1},{1,2}}}, {{{2,0},{1,0}},{{0,1}}}};
    const std::vector<embedded::AccessPoint> boundaries{{2,2,0},{3,2,0}};
    const auto score = [&] {return tech.score(p,in,{0,1},trees,boundaries,0,0,&p.three_d.bonding_resources[0]);};
    const auto base = score(); assert(base.valid);
    // Independent hand calculation: C_total=21fF; E(local)=.101ps,
    // E(remote)=.161ps, real-source load price=.7ps/fF. Both boundary
    // Liberty caps/adjoints and the pseudo-driver cell price are discarded.
    near(base.wire,4); near(base.max_delay,.161); near(base.loss,15.385);
    in[1].cap_ff[1] += 4;
    // Extra remote load affects the local sink on its shared upstream wire
    // as well as source, bond, and remote path of the remote sink.
    near(score().loss-base.loss, .7*4 + 2*.004*4 + 3*.016*4);
    in = inputs();
    p.timing.via_r_ohm[1] = 7; p.timing.via_c_ff[1] = 2;
    assert(tech.configure(p,x,y));
    assert(score().loss > base.loss); // Mandatory landing access is charged.

    // Timing selects a portal near the source when the remote die is less
    // resistive, despite equal two-side wire length at all legal sites.
    p = problem();
    p.nets[0].terminals = {pin(1,0,true),pin(2,4,false,true)};
    p.nets[1].terminals = {pin(3,4,true,true),pin(3,4)};
    p.existing_hbts[0].bx = 4; p.existing_hbts[0].x_dbu = 8000;
    p.three_d.bonding_resources[0].blocked_sites = {{4,0}};
    p.timing.layer_r_ohm_per_um = {10,10,10,1,1};
    p.timing.layer_c_ff_per_um.assign(5,.1);
    p.three_d.bonding_resources[0].resistance = 3;
    p.three_d.bonding_resources[0].capacitance = .6;
    in[0].cap_ff = {0,123}; in[0].sink_weight = {0,456}; in[0].mapped = {1,0};
    in[1].cap_ff = {789,10}; in[1].sink_weight = {987,1}; in[1].mapped = {0,1};
    in[0].driver_load_price = 0;
    hbt_relocation::Plan plan(p,false);
    int commits = 0, joint_checks = 0;
    const auto commit = [&](auto& bond,int bx,int by) { ++commits; plan.move(bond,bx,by); };
    const auto wire = [](const td::InitialTree& tree) {
        int result = 0;
        for (auto [a,b] : tree.edges)
            result += std::abs(tree.nodes[a][0]-tree.nodes[b][0]) +
                      std::abs(tree.nodes[a][1]-tree.nodes[b][1]);
        return result;
    };
    const auto reject_joint = [&](const auto& nets,const auto& incumbent,const auto& proposed,
                                   const auto& boundary) {
        ++joint_checks;
        assert((nets==std::vector<int>{0,1}));
        assert(incumbent.size()==2 && proposed.size()==2 && boundary.size()==2);
        // The low-R remote die improves timing, but its extra wire fails this
        // test's congestion guard. Reject the complete two-side replacement.
        assert(wire(proposed[0]) < wire(incumbent[0]));
        assert(wire(proposed[1]) > wire(incumbent[1]));
        assert(boundary[0].x==boundary[1].x && boundary[0].x<4);
        return false;
    };
    const auto rejected = td::initializeCoreflowTrees(p,&plan,in,x,y,100.0,true,
                                                      chainBaseline,reject_joint,commit);
    assert(joint_checks>0 && rejected.congestion_rejected==joint_checks);
    assert(rejected.accepted==0 && rejected.seeds.empty() && rejected.moved==0 && commits==0);
    assert(plan.bonds[0].bx==4 && p.three_d.bonding_resources[0].blocked_sites[0].first==4);
    assert(p.nets[0].terminals[1].access_points[0].x==4 &&
           p.nets[1].terminals[0].access_points[0].x==4);
    near(rejected.records[0].loss_before,rejected.records[0].loss_after);
    const auto result=td::initializeCoreflowTrees(p,&plan,in,x,y,100.0,true,
                                                chainBaseline,allow,commit);
    assert(result.cut==1 && result.missing_timing==0 && result.failed==0);
    assert(result.moved==1 && plan.bonds[0].bx==0 && result.seeds.size()==2);
    assert(result.accepted==1 && commits==1);
    near(result.records[0].wire_before,result.records[0].wire_after);
    assert(result.records[0].loss_after < result.records[0].loss_before);
    assert(result.records[0].driver_net==0 && result.records[0].driver_terminal==0);
    near(result.records[0].criticality,1); near(result.records[0].alpha,.51);
    assert(p.existing_hbts.size()==1 && p.three_d.bonding_resources[0].blocked_sites.size()==1);
    assert(p.nets[0].terminals[0].access_points[0].x==0 && p.nets[1].terminals[1].access_points[0].x==4);
    p.nets[1].terminals[1].is_driver=true;
    const auto invalid=td::initializeCoreflowTrees(p,&plan,in,x,y,100.0,true,
                                                 chainBaseline,allow,commit);
    assert(invalid.seeds.empty() && invalid.missing_timing==1);
    p.nets[1].terminals[1].is_driver=false;
    const auto fixed=td::initializeCoreflowTrees(p,&plan,in,x,y,100.0,false,
                                               chainBaseline,allow,commit);
    assert(fixed.cut==1 && fixed.moved==0 && fixed.records[0].sites==1);
    assert(fixed.accepted==0 && fixed.seeds.empty()); // The shortest tree ties.
    std::vector<td::InitialTreeRecord> ranked(4);
    std::vector<timing::InitialNetTiming> times(4);
    for(int k=0;k<4;++k)ranked[k].driver_net=k;
    times[0].driver_slack_ps=10;times[1].driver_slack_ps=-10;
    times[2].driver_slack_ps=times[3].driver_slack_ps=-100;
    td::rankInitialCriticalities(ranked,times);
    near(ranked[0].criticality,0);near(ranked[1].criticality,1.0/9);
    near(ranked[2].criticality,1);near(ranked[3].criticality,1);
    // MYGR_TC_RANK=wnstns: key 1000*wns+tns breaks the wns tie by tns.
    times[1].driver_tns_ps=-1;times[2].driver_tns_ps=-5;times[3].driver_tns_ps=-50;
    for (auto& tm : times) tm.driver_tns_valid=true;
    unsetenv("MYGR_TC_RANK");
    assert(timing::initialCriticalityRankMode()=="wnstns");
    td::rankInitialCriticalities(ranked,times);
    near(ranked[0].criticality,0);near(ranked[1].criticality,1.0/9);
    near(ranked[2].criticality,4.0/9);near(ranked[3].criticality,1);
    // TNS must change the ordering even when WNS differs, not just break ties.
    times[1].driver_tns_ps=-200000;
    td::rankInitialCriticalities(ranked,times);
    near(ranked[1].criticality,1);near(ranked[2].criticality,1.0/9);
    near(ranked[3].criticality,4.0/9);near(ranked[1].alpha,.51);
    // The old ranking is available only through an explicit override.
    setenv("MYGR_TC_RANK","wns",1);
    td::rankInitialCriticalities(ranked,times);
    near(ranked[1].criticality,1.0/9);near(ranked[2].criticality,1);
    unsetenv("MYGR_TC_RANK");
    times[1].driver_tns_valid=false;
    bool missing_threw=false;
    try { td::rankInitialCriticalities(ranked,times); }
    catch(const std::runtime_error&) { missing_threw=true; }
    assert(missing_threw);
    times[1].driver_tns_valid=true;
    times[1].driver_tns_ps=std::numeric_limits<double>::quiet_NaN();
    missing_threw=false;
    try { td::rankInitialCriticalities(ranked,times); }
    catch(const std::runtime_error&) { missing_threw=true; }
    assert(missing_threw);
    times[1].driver_tns_ps=-200000;
    setenv("MYGR_TC_RANK","bad",1);
    bool threw=false; try{td::rankInitialCriticalities(ranked,times);}catch(const std::invalid_argument&){threw=true;}
    assert(threw);
    unsetenv("MYGR_TC_RANK");
    // Per-pin tns: start 0 -> 1 -> 2(endpoint, -4) and 0 -> 3(endpoint, -2).
    timing::TimingSnapshot snap; snap.pins.resize(4); snap.arcs.resize(3);
    snap.pins[0].startpoint=true; snap.pins[2].endpoint=snap.pins[3].endpoint=true;
    snap.pins[2].ref_slack_ps=-4; snap.pins[3].ref_slack_ps=-2;
    snap.arcs[0].from=0;snap.arcs[0].to=1;snap.arcs[1].from=1;snap.arcs[1].to=2;
    snap.arcs[2].from=0;snap.arcs[2].to=3;
    assert(timing::worstPathNegativeSlackTotals(snap).empty()); // delays missing
    snap.arc_reference_delay_ps={1,1,1};
    const auto tns=timing::worstPathNegativeSlackTotals(snap);
    near(tns[0],-6);near(tns[1],-4);near(tns[2],-4);near(tns[3],-2);
    std::cout<<"coreflow_initial_tree_test PASS\n";
}
