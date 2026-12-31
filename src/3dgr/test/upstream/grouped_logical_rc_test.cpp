#include "grouped_logical_rc.hpp"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

namespace gl = f3dgr::grouped_logical_rc;
namespace ti = f3dgr::timing;
namespace ce = f3dgr::ceff;

namespace {
bool near(double a, double b, double tolerance = 1e-9) {
    return std::fabs(a-b) <= tolerance * std::max(1.0, std::fabs(b));
}

ce::DriverTable curve() {
    ce::DriverTable table;
    table.cap_ff = {0, 1000, 2000};
    table.delay_ps = {20, 1220, 2420};
    table.slew_ps = {3, 1145, 2287};
    table.input_rf = 0; table.output_rf = 1;
    table.input_slew_ps = 40; table.ok = true;
    return table;
}

struct Fixture {
    ti::RcTechnology technology;
    gl::LogicalUnit unit;
    std::vector<ti::InitialNetTiming> input;
    std::vector<gl::SideRcImage> sides;
    Fixture() {
        technology.layers = {{0,0,0}, {500,4,0}, {500,4,1}};
        technology.x_center_um = {0,1,2,3,4};
        technology.y_center_um = {0,1};
        technology.via_r_ohm = {0,0,0};
        technology.via_c_ff = {0,0,0};
        // Poisoned grouped optional-stack padding must not enter real timing.
        technology.hbt_r_ohm = 99; technology.hbt_c_ff = 88;
        unit.source_net = 0; unit.source_terminal = 0;
        unit.original_nets = {0,1}; unit.side_count = 2;
        unit.boundary_terminals = {{2},{0}};
        unit.mandatory_bonds = {{7, {0,1}, {2,0}}};
        unit.bond_r_ohm = 3; unit.bond_c_ff = .6;
        unit.mode = gl::TimingMode::Linear;
        input.resize(2);
        input[0].cap_ff = {0,225.3,12345,200};
        input[0].sink_weight = {0,2,9999,.5};
        input[0].mapped = {1,1,0,1};
        input[1].cap_ff = {67890,700,413.1};
        input[1].sink_weight = {8888,3,1};
        input[1].mapped = {0,1,1};
        for (auto& side : input) {
            side.valid = true; side.driver_terminal = 0;
            side.driver_load_price = .9;
        }
        input[1].driver_load_price = 99999; // pseudo driver must not be charged
        input[0].driver_ceff = true;
        input[0].driver_arcs = {{{curve()}, 2}};
        input[0].driver_slew_price = .7;
        sides.resize(2);
        sides[0].original_net = 0;
        sides[0].segments = {{{1,0,0},{1,2,0},ti::SegmentKind::Wire}};
        // Deliberately false source/sink flags and loads: frozen IDs own them.
        sides[0].pins = {{{1,0,0},100,false}, {{1,1,0},101,true},
                         {{1,2,0},102,true}, {{1,1,0},103,false}};
        sides[0].terminal_id = {0,1,2,3};
        sides[1].original_net = 1;
        sides[1].segments = {{{2,2,0},{2,4,0},ti::SegmentKind::Wire}};
        sides[1].pins = {{{2,2,0},104,true}, {{2,4,0},105,true},
                         {{2,4,0},106,false}};
        sides[1].terminal_id = {0,1,2};
    }
    gl::LogicalTimingEvaluation evaluate() const {
        return gl::evaluate(technology,unit,sides,{&input});
    }
};

void rejected(const Fixture& f, const char* reason) {
    const auto result = f.evaluate();
    assert(!result.valid);
    if (std::strcmp(result.failure, reason) != 0)
        std::fprintf(stderr,"expected failure %s, got %s\n",reason,result.failure);
    assert(std::strcmp(result.failure, reason) == 0);
}

void testWholeLogicalLinearAndPinIdentity() {
    const Fixture f;
    const auto result = f.evaluate();
    assert(result.valid && result.rc_status == ti::RcTreeStatus::Ok);
    assert(std::strcmp(result.failure,"none") == 0);
    assert(result.tree.loops_broken == 0);
    assert(result.pin_refs.size() == 5 && result.pin_weights.size() == 5);
    assert(result.tree.pin_node.size() == 5 && result.tree.driver_pin == 0);
    assert(near(ti::totalCapFf(result.tree),1555));
    // Hand-calculated pi-chain delays, not a second copy of the scorer.
    assert(near(ti::pinElmorePs(result.tree,0),0));
    assert(near(ti::pinElmorePs(result.tree,1),776.5));
    assert(near(ti::pinElmorePs(result.tree,2),776.5));
    assert(near(ti::pinElmorePs(result.tree,3),2458.8142));
    assert(near(ti::pinElmorePs(result.tree,4),2458.8142));
    assert(near(result.loss_ps,.9*1555 + 2.5*776.5 + 4*2458.8142));
    assert(result.pin_weights == std::vector<double>({0,2,.5,3,1}));
    assert(result.pin_refs[2].original_net == 0 && result.pin_refs[2].side_index == 0 &&
           result.pin_refs[2].input_pin == 3 && result.pin_refs[2].terminal == 3);
    assert(result.pin_refs[3].original_net == 1 && result.pin_refs[3].side_index == 1 &&
           result.pin_refs[3].input_pin == 1 && result.pin_refs[3].terminal == 1);
    assert(result.tree.pin_node[1] == result.tree.pin_node[2]);
    assert(result.tree.pin_node[3] == result.tree.pin_node[4]);
    int hbt = 0;
    for (const auto& node : result.tree.nodes) if (node.kind == ti::SegmentKind::Hbt) {
        ++hbt; assert(near(node.r_ohm,3) && near(node.c_ff,.6));
    }
    assert(hbt == 1);
    auto changed = f;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    changed.input[0].cap_ff[2] = changed.input[1].cap_ff[0] = nan;
    changed.input[0].sink_weight[2] = changed.input[1].sink_weight[0] = nan;
    changed.sides[0].pins[2].cap_ff = changed.sides[1].pins[0].cap_ff = nan;
    const auto no_boundary_load = changed.evaluate();
    assert(no_boundary_load.valid && near(no_boundary_load.loss_ps,result.loss_ps));
    // Pin serialization may differ from both Problem and db pin order.
    auto shuffled = f;
    std::swap(shuffled.sides[0].pins[0],shuffled.sides[0].pins[3]);
    std::swap(shuffled.sides[0].terminal_id[0],shuffled.sides[0].terminal_id[3]);
    const auto shuffled_result = shuffled.evaluate();
    assert(shuffled_result.valid && near(shuffled_result.loss_ps,result.loss_ps));
    assert(shuffled_result.tree.driver_pin == 2);
    assert(shuffled_result.pin_refs[0].terminal == 3 &&
           near(shuffled_result.pin_weights[0],.5));
    // Full joined tree is also directly usable by the existing cheap proxy.
    const auto gradient = ti::rcGradient(result.tree,result.pin_weights,.9/6.5);
    assert(gradient.w.size() == result.tree.nodes.size());
}

void testSourceOnOtherDieAndInputOrder() {
    auto f = Fixture{};
    f.unit.source_net = 1; f.unit.source_terminal = 1;
    f.input[0].driver_terminal = 2; f.input[1].driver_terminal = 1;
    f.input[1].driver_load_price = .9;
    f.input[0].cap_ff[0] = 17; f.input[0].sink_weight[0] = 1;
    const auto upper_source = f.evaluate();
    assert(upper_source.valid && upper_source.tree.driver_pin == 3);
    assert(upper_source.pin_refs[upper_source.tree.driver_pin].original_net == 1);
    assert(upper_source.tree.nodes[0].at == (ti::GridNode{2,4,0}));
    assert(near(ti::totalCapFf(upper_source.tree),872)); // omit new source's 700 fF
    assert(near(ti::pinElmorePs(upper_source.tree,3),0));
    assert(ti::pinElmorePs(upper_source.tree,0) > 0);
    // Source choice follows terminal identity, never side/die/serialization.
    std::swap(f.unit.original_nets[0],f.unit.original_nets[1]);
    std::swap(f.unit.boundary_terminals[0],f.unit.boundary_terminals[1]);
    std::swap(f.unit.mandatory_bonds[0].side_indices[0],f.unit.mandatory_bonds[0].side_indices[1]);
    std::swap(f.sides[0],f.sides[1]);
    const auto reordered = f.evaluate();
    assert(reordered.valid && near(reordered.loss_ps,upper_source.loss_ps));
    assert(reordered.tree.driver_pin == 0);
}

void testRemoteResistanceAffectsCeff() {
    auto low = Fixture{};
    low.unit.mode = gl::TimingMode::Ceff;
    low.technology.layers[2].r_ohm_per_um = 50;
    auto high = low;
    high.technology.layers[2].r_ohm_per_um = 1000;
    const auto a = low.evaluate(), b = high.evaluate();
    assert(a.valid && b.valid && a.driver.valid && b.driver.valid);
    assert(near(ti::totalCapFf(a.tree),ti::totalCapFf(b.tree)));
    assert(b.driver.response.ceff < a.driver.response.ceff);
    assert(b.driver.response.delay_ps < a.driver.response.delay_ps);
    double weighted_elmore = 0;
    for (int p = 0; p < static_cast<int>(b.pin_weights.size()); ++p)
        weighted_elmore += b.pin_weights[p] * ti::pinElmorePs(b.tree,p);
    assert(near(b.loss_ps,b.driver.loss_ps+weighted_elmore));
    assert(near(b.driver.loss_ps,2*b.driver.response.delay_ps+
                                  .7*b.driver.output_slew_ps));
    std::printf("remote_R_ceff low=%.9g high=%.9g same_total_C=%.9g\n",
                a.driver.response.ceff,b.driver.response.ceff,ti::totalCapFf(a.tree));
    // The same mechanism must be visible from a source on the other die.
    auto reverse = high;
    reverse.unit.source_net = 1; reverse.unit.source_terminal = 1;
    reverse.input[0].driver_terminal = 2; reverse.input[1].driver_terminal = 1;
    reverse.input[1].driver_ceff = true;
    reverse.input[1].driver_arcs = reverse.input[0].driver_arcs;
    reverse.input[1].driver_slew_price = .7;
    reverse.input[0].cap_ff[0] = 17; reverse.input[0].sink_weight[0] = 1;
    assert(reverse.evaluate().valid);
}

void testFixedModeNegativeDelayAndNonconvergence() {
    auto f = Fixture{};
    f.unit.mode = gl::TimingMode::Ceff;
    auto negative = curve();
    negative.delay_ps = {-10,-10,-10}; negative.slew_ps = {100,100,100};
    f.input[0].driver_arcs = {{{negative},2}};
    f.input[0].driver_slew_price = 0;
    for (auto& in : f.input) for (double& w : in.sink_weight) w = 0;
    const auto result = f.evaluate();
    assert(result.valid && result.driver.valid);
    assert(near(result.driver.response.delay_ps,-10) && near(result.loss_ps,-20));
    auto unsolved = Fixture{};
    unsolved.unit.mode = gl::TimingMode::Ceff;
    for (double& slew : unsolved.input[0].driver_arcs[0].transitions[0].slew_ps) slew = 0;
    const auto no_solution = unsolved.evaluate();
    assert(!no_solution.valid && no_solution.driver.solve_attempted);
    assert(!no_solution.driver.response.converged);
    assert(std::strcmp(no_solution.failure,"solve_nonconverged") == 0);
    // The exact same input is usable in a separately fixed linear mode.
    // evaluate never performs that change after a Ceff failure.
    unsolved.unit.mode = gl::TimingMode::Linear;
    assert(unsolved.evaluate().valid);
    f = Fixture{}; f.unit.mode = gl::TimingMode::Ceff;
    f.input[0].driver_ceff = false;
    rejected(f,"ceff_model_unavailable");
    f.input[0].driver_ceff = true; f.input[0].driver_arcs.clear();
    rejected(f,"model_invalid");
}

void testLocalUnitAndAllPhysicalHbtEdges() {
    auto f = Fixture{};
    f.unit.side_count = 1; f.unit.original_nets = {0};
    f.unit.boundary_terminals = {{}}; f.unit.mandatory_bonds.clear();
    f.input.resize(1); f.input[0].cap_ff = {0,10};
    f.input[0].sink_weight = {0,2}; f.input[0].mapped = {1,1};
    f.sides.resize(1); f.sides[0].terminal_id = {0,1};
    f.sides[0].pins = {{{1,0,0},999,false},{{1,3,0},888,true}};
    f.sides[0].segments = {
        {{1,0,0},{1,1,0},ti::SegmentKind::Wire},
        {{1,1,0},{2,1,0},ti::SegmentKind::Hbt},
        {{2,1,0},{2,2,0},ti::SegmentKind::Wire},
        {{2,2,0},{1,2,0},ti::SegmentKind::Hbt},
        {{1,2,0},{1,3,0},ti::SegmentKind::Wire}};
    const auto result = f.evaluate();
    assert(result.valid && near(ti::totalCapFf(result.tree),23.2));
    int count = 0;
    for (const auto& n : result.tree.nodes) if (n.kind == ti::SegmentKind::Hbt) {
        ++count; assert(near(n.r_ohm,3) && near(n.c_ff,.6));
    }
    assert(count == 2);
    f.sides[0].segments.clear();
    f.sides[0].pins[1].node = f.sides[0].pins[0].node;
    const auto coincident = f.evaluate();
    assert(coincident.valid && coincident.tree.nodes.size() == 1);
    assert(coincident.tree.pin_node.size() == 2 && near(coincident.loss_ps,9));
}

// A real driver plus several mandatory-HBT branches, with a colocated
// source-side sink and deliberately poisoned folded boundary loads.
struct MultiFixture : Fixture {
    explicit MultiFixture(int count = 4) {
        technology.layers = {{0,0,0}, {10,2,0}, {10,2,1}};
        technology.x_center_um.clear();
        for (int x = 0; x <= count; ++x) technology.x_center_um.push_back(x);
        unit.original_nets.clear(); unit.boundary_terminals.assign(count,{});
        unit.mandatory_bonds.clear(); unit.side_count = count;
        input.assign(count,{}); sides.assign(count,{});
        for (int k = 0; k < count; ++k) {
            unit.original_nets.push_back(k);
            auto& frozen = input[k];
            frozen.valid = true; frozen.driver_terminal = 0;
            frozen.driver_load_price = k == 0 ? .9 : 99999;
            frozen.driver_ceff = true; frozen.driver_arcs = {{{curve()},2}};
            frozen.driver_slew_price = k == 0 ? .7 : 99999;
            sides[k].original_net = k;
        }
        auto& root = input[0];
        root.cap_ff.assign(count+2,123456);
        root.sink_weight.assign(count+2,98765);
        root.mapped.assign(count+2,0);
        root.cap_ff[0]=0; root.sink_weight[0]=0; root.mapped[0]=1;
        root.cap_ff[count]=5; root.sink_weight[count]=1; root.mapped[count]=1;
        root.cap_ff[count+1]=13; root.sink_weight[count+1]=2; root.mapped[count+1]=1;
        sides[0].segments = {{{1,0,0},{1,count,0},ti::SegmentKind::Wire}};
        for (int p = 0; p < count+2; ++p) {
            const int x = p == count+1 ? 0 : p;
            sides[0].pins.push_back({{1,x,0},99999,true});
            sides[0].terminal_id.push_back(p);
        }
        for (int k = 1; k < count; ++k) {
            unit.boundary_terminals[0].push_back(k);
            unit.boundary_terminals[k]={0};
            unit.mandatory_bonds.push_back({100+k,{0,k},{k,0}});
            input[k].cap_ff={999999,10.0*k};
            input[k].sink_weight={888888,static_cast<double>(k+1)};
            input[k].mapped={0,1};
            sides[k].segments={{{2,k,0},{2,k,1},ti::SegmentKind::Wire}};
            sides[k].pins={{{2,k,0},777777,true},{{2,k,1},777777,true}};
            sides[k].terminal_id={0,1};
        }
    }
};

void testArbitraryMandatoryComponentConservation() {
    for (int count : {3,4,12}) {
        auto f=MultiFixture(count);
        const auto linear=f.evaluate();
        assert(linear.valid && linear.tree.loops_broken==0);
        // Independent physical sum: root trunk, leaf stubs, all real sinks,
        // and exactly one pi capacitor per physical mandatory bond.
        const double cap=2.0*count+2.0*(count-1)+18.0+
            10.0*count*(count-1)/2+.6*(count-1);
        assert(near(ti::totalCapFf(linear.tree),cap));
        assert(linear.pin_refs.size()==static_cast<std::size_t>(count+2));
        assert(linear.tree.pin_node[0]==linear.tree.pin_node[2]);
        assert(near(linear.tree.nodes[0].pin_c_ff,13));
        int hbts=0;
        for (const auto& node:linear.tree.nodes) if (node.kind==ti::SegmentKind::Hbt) {
            ++hbts; assert(near(node.r_ohm,3) && near(node.c_ff,.6));
        }
        assert(hbts==count-1);
        for (std::size_t i=0;i<linear.pin_refs.size();++i) {
            const auto& ref=linear.pin_refs[i];
            assert(std::find(f.unit.boundary_terminals[ref.side_index].begin(),
                             f.unit.boundary_terminals[ref.side_index].end(),ref.terminal)==
                             f.unit.boundary_terminals[ref.side_index].end());
            for (std::size_t j=0;j<i;++j)
                assert(ref.original_net!=linear.pin_refs[j].original_net ||
                       ref.terminal!=linear.pin_refs[j].terminal);
        }
        // No folded boundary capacitance or pseudo driver price survives.
        auto poisoned=f;
        const double nan=std::numeric_limits<double>::quiet_NaN();
        for(int side=0;side<count;++side) {
            for(int terminal:f.unit.boundary_terminals[side]) {
                poisoned.input[side].cap_ff[terminal]=nan;
                poisoned.input[side].sink_weight[terminal]=nan;
            }
            if(side) {
                poisoned.input[side].driver_load_price=nan;
                poisoned.input[side].driver_slew_price=nan;
                poisoned.input[side].driver_arcs.clear();
            }
        }
        const auto clean=poisoned.evaluate();
        assert(clean.valid && near(clean.loss_ps,linear.loss_ps));
        f.unit.mode=gl::TimingMode::Ceff;
        const auto ceff=f.evaluate();
        assert(ceff.valid && ceff.driver.valid);
        assert(near(ceff.driver.response.y.y1,cap));
        assert(near(ceff.driver.response.pi.c_near+ceff.driver.response.pi.c_far,cap));
        assert(ceff.driver.response.ceff>=13 && ceff.driver.response.ceff<=cap);
        std::printf("mandatory_component sides=%d bonds=%d pins=%zu full_cap_ff=%.9g ceff_ff=%.9g\n",
                    count,hbts,ceff.pin_refs.size(),cap,ceff.driver.response.ceff);
    }
}

void testMultiBoundarySourceDirectionAndOrdering() {
    auto f=MultiFixture(4);
    const auto original=f.evaluate();
    assert(original.valid && near(ti::totalCapFf(original.tree),93.8));
    // Move the one real source onto die 1. The root subnet's pseudo driver
    // must now be the boundary on its incoming edge, not an arbitrary port.
    f.unit.source_net=2;f.unit.source_terminal=1;
    f.input[0].driver_terminal=2;f.input[0].cap_ff[0]=7;f.input[0].sink_weight[0]=3;
    f.input[2].driver_terminal=1;f.input[2].driver_load_price=.9;
    f.input[2].driver_slew_price=.7;
    const auto reverse=f.evaluate();
    assert(reverse.valid && near(ti::totalCapFf(reverse.tree),80.8));
    assert(reverse.pin_refs[reverse.tree.driver_pin].original_net==2);
    assert(reverse.pin_refs[reverse.tree.driver_pin].terminal==1);
    f.unit.mode=gl::TimingMode::Ceff;
    const auto reverse_ceff=f.evaluate();
    assert(reverse_ceff.valid && near(reverse_ceff.driver.response.y.y1,80.8));
    auto wrong=f;wrong.input[0].driver_terminal=1;
    rejected(wrong,"source_not_unique");
    // Permute both original-net and pin serialization; physical identity and
    // the source root still determine the same complete electrical result.
    auto reordered=f;
    const std::array<int,4> old_side{{3,1,0,2}},new_side{{2,1,3,0}};
    for(int k=0;k<4;++k) {
        reordered.unit.original_nets[k]=f.unit.original_nets[old_side[k]];
        reordered.unit.boundary_terminals[k]=f.unit.boundary_terminals[old_side[k]];
        reordered.sides[k]=f.sides[old_side[k]];
        std::reverse(reordered.sides[k].pins.begin(),reordered.sides[k].pins.end());
        std::reverse(reordered.sides[k].terminal_id.begin(),reordered.sides[k].terminal_id.end());
    }
    std::reverse(reordered.unit.mandatory_bonds.begin(),reordered.unit.mandatory_bonds.end());
    for(auto& bond:reordered.unit.mandatory_bonds)
        for(int& side:bond.side_indices) side=new_side[side];
    const auto permuted=reordered.evaluate();
    assert(permuted.valid && near(permuted.loss_ps,reverse_ceff.loss_ps));
    assert(near(permuted.driver.response.ceff,reverse_ceff.driver.response.ceff));
}

void testMandatoryChainAndInvalidGraphs() {
    auto f=MultiFixture(3);
    f.technology.x_center_um={0,1,2,3,4,5,6};
    f.unit.boundary_terminals={{1},{0,2},{0}};
    f.unit.mandatory_bonds={{10,{0,1},{1,0}},{11,{1,2},{2,0}}};
    f.input[0].cap_ff={0,9999,5,13};f.input[0].sink_weight={0,9999,1,2};
    f.input[0].mapped={1,0,1,1};
    f.input[1].cap_ff={9999,10,9999};f.input[1].sink_weight={9999,2,9999};
    f.input[1].mapped={0,1,0};
    f.sides[0].segments={{{1,0,0},{1,2,0},ti::SegmentKind::Wire}};
    f.sides[0].pins={{{1,0,0},0,true},{{1,2,0},9999,true},
                      {{1,1,0},5,false},{{1,0,0},13,false}};
    f.sides[0].terminal_id={0,1,2,3};
    f.sides[1].segments={{{2,2,0},{2,4,0},ti::SegmentKind::Wire}};
    f.sides[1].pins={{{2,2,0},9999,true},{{2,3,0},10,false},{{2,4,0},9999,true}};
    f.sides[1].terminal_id={0,1,2};
    f.sides[2].segments={{{1,4,0},{1,6,0},ti::SegmentKind::Wire}};
    f.sides[2].pins={{{1,4,0},9999,true},{{1,6,0},20,false}};
    const auto chain=f.evaluate();
    assert(chain.valid && chain.pin_refs.size()==5);
    // Six units of wire, two bonds and 48 fF of real sinks.
    assert(near(ti::totalCapFf(chain.tree),61.2));
    assert(near(ce::routeMoments(chain.tree).y1,61.2));
    f.unit.source_net=2;f.unit.source_terminal=1;
    f.input[0].driver_terminal=1;f.input[0].cap_ff[0]=7;f.input[0].sink_weight[0]=3;
    f.input[1].driver_terminal=2;f.input[2].driver_terminal=1;f.input[2].driver_load_price=.9;
    const auto reversed=f.evaluate();
    assert(reversed.valid && near(ti::totalCapFf(reversed.tree),48.2));
    assert(near(ce::routeMoments(reversed.tree).y1,48.2));
    auto bad=MultiFixture(4);bad.unit.original_nets[3]=1;bad.sides[3].original_net=1;
    rejected(bad,"side_net_duplicate");
    bad=MultiFixture(4);bad.unit.mandatory_bonds.pop_back();rejected(bad,"bond_count");
    bad=MultiFixture(4);bad.unit.mandatory_bonds[1].connection=101;
    rejected(bad,"bond_connection_duplicate");
    bad=MultiFixture(4);bad.unit.mandatory_bonds[1].terminals[0]=1;
    rejected(bad,"bond_boundary_duplicate");
    bad=MultiFixture(4);bad.unit.boundary_terminals[0].push_back(4);
    rejected(bad,"boundary_unconnected");
    bad=MultiFixture(4);bad.unit.mandatory_bonds[0].side_indices[1]=0;
    rejected(bad,"bond_self_loop");
    bad=MultiFixture(4);
    bad.sides[0].pins[2].node=bad.sides[0].pins[1].node;
    bad.sides[2].pins[0].node=bad.sides[1].pins[0].node;
    rejected(bad,"bond_geometry_duplicate");
    // A triangle plus an isolated side has n-1 edges, but is not a tree.
    bad=MultiFixture(4);
    bad.unit.boundary_terminals={{1,2},{0,1},{0,1},{}};
    bad.unit.mandatory_bonds={{10,{0,1},{1,0}},{11,{1,2},{1,0}},{12,{2,0},{1,2}}};
    rejected(bad,"bond_cycle");
}

void testBadInputsAndGeometry() {
    auto f = Fixture{};
    f.unit.mode = gl::TimingMode::Unavailable; rejected(f,"electrical_mode_unavailable");
    f = Fixture{}; f.unit.side_count = 0; rejected(f,"unit_side_count");
    f = Fixture{}; f.unit.source_net = 99; rejected(f,"source_net_invalid");
    f = Fixture{}; f.unit.source_terminal = 1; rejected(f,"source_terminal_invalid");
    f = Fixture{}; f.input[1].driver_terminal = 1; rejected(f,"source_not_unique");
    f = Fixture{}; f.sides[1].original_net = 0; rejected(f,"side_net_mapping");
    f = Fixture{}; f.input[0].mapped.pop_back(); rejected(f,"electrical_terminal_shape");
    f = Fixture{}; f.input[1].clock = true; rejected(f,"electrical_input_invalid");
    f = Fixture{}; f.sides[1].terminal_id.pop_back(); rejected(f,"side_pin_shape");
    f = Fixture{}; f.sides[1].terminal_id[1] = 0; rejected(f,"terminal_duplicate");
    f = Fixture{}; f.sides[1].terminal_id[1] = 3; rejected(f,"terminal_mapping_invalid");
    f = Fixture{}; f.sides[1].terminal_id.pop_back(); f.sides[1].pins.pop_back();
    rejected(f,"terminal_missing");
    f = Fixture{}; f.sides[0].terminal_id.erase(f.sides[0].terminal_id.begin()+2);
    f.sides[0].pins.erase(f.sides[0].pins.begin()+2); rejected(f,"terminal_missing");
    f = Fixture{}; f.input[1].mapped[1] = 0; rejected(f,"terminal_unmapped");
    f = Fixture{}; f.sides[1].pins[0].node.x = 9; rejected(f,"pin_coordinate_invalid");
    f = Fixture{}; f.sides[1].pins[0].node.layer = 1; rejected(f,"boundary_same_die");
    f = Fixture{}; f.input[1].cap_ff[1] = -1; rejected(f,"terminal_cap_invalid");
    f = Fixture{}; f.input[1].sink_weight[1] = -1; rejected(f,"terminal_weight_invalid");
    f = Fixture{}; f.input[1].cap_ff[1] = std::numeric_limits<double>::infinity();
    rejected(f,"terminal_cap_invalid");
    f = Fixture{}; f.input[0].driver_load_price = -1; rejected(f,"linear_price_invalid");
    f = Fixture{}; f.unit.bond_c_ff = -1; rejected(f,"bond_rc_invalid");
    f = Fixture{}; f.unit.bond_r_ohm = std::numeric_limits<double>::quiet_NaN();
    rejected(f,"bond_rc_invalid");
    f = Fixture{}; f.sides[1].segments.clear(); rejected(f,"rc_disconnected");
    f = Fixture{};
    f.sides[1].segments.push_back({{2,2,0},{2,2,1},ti::SegmentKind::Wire});
    f.sides[1].segments.push_back({{2,2,1},{2,4,1},ti::SegmentKind::Wire});
    f.sides[1].segments.push_back({{2,4,1},{2,4,0},ti::SegmentKind::Wire});
    rejected(f,"rc_cycle");
    f = Fixture{}; f.sides[1].segments[0].b.y = 1; rejected(f,"rc_invalid");
    f = Fixture{}; f.unit.mode = gl::TimingMode::Ceff;
    f.technology.layers[1].r_ohm_per_um = 1e155;
    rejected(f,"rc_moment_overflow");
    f = Fixture{};
    f.input[0].driver_load_price = std::numeric_limits<double>::max();
    rejected(f,"loss_nonfinite");
    const auto no_view = gl::evaluate(f.technology,f.unit,f.sides,{});
    assert(!no_view.valid && std::strcmp(no_view.failure,"electrical_view_missing") == 0);
}
} // namespace

int main() {
    testWholeLogicalLinearAndPinIdentity();
    testSourceOnOtherDieAndInputOrder();
    testRemoteResistanceAffectsCeff();
    testFixedModeNegativeDelayAndNonconvergence();
    testLocalUnitAndAllPhysicalHbtEdges();
    testArbitraryMandatoryComponentConservation();
    testMultiBoundarySourceDirectionAndOrdering();
    testMandatoryChainAndInvalidGraphs();
    testBadInputsAndGeometry();
    std::puts("grouped_logical_rc_test PASS");
}
