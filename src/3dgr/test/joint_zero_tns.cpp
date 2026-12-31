// Exercise the real initial-tree constructor, including its technology gate.
#include "coreflow_initial_tree.hpp"
#include <cassert>
#include <limits>

int main() {
    using namespace f3dgr;
    embedded::Problem p;
    p.layers.resize(3);
    p.three_d.layer_to_die = {0, 0, 1};
    p.layers[1].direction = 0;
    p.layers[2].direction = 1;
    auto& sta = p.timing;
    sta.valid = true;
    sta.constrained_endpoints = 1;
    sta.wns_ps = 4.317;
    sta.layer_r_ohm_per_um.assign(3, 2.0);
    sta.layer_c_ff_per_um.assign(3, 1.0);
    const std::vector<timing::InitialNetTiming> inputs;
    const std::vector<double> xy = {0., 1.};
    auto accepts = [&](double price = 0., double hpwl = 25.) {
        try {
            td::InitialTreeContext context(p, nullptr, inputs, xy, xy, price, false, hpwl);
            return true;
        } catch (const std::invalid_argument&) {
            return false;
        }
    };
    const double inf = std::numeric_limits<double>::infinity();
    assert(accepts());
    assert(!accepts(0., 0.) && !accepts(0., inf));
    assert(!accepts(-1.) && !accepts(inf) && !accepts(std::nan("")));
    sta.wns_ps = 0.;
    assert(accepts());
    sta.constrained_endpoints = 0;
    assert(!accepts());
    sta.constrained_endpoints = 1;
    sta.valid = false;
    assert(!accepts());
    sta.valid = true;
    sta.wns_ps = inf;
    assert(!accepts());
    sta.wns_ps = -1.;
    assert(!accepts());
    sta.wns_ps = 0.;
    sta.setup_violations = 1;
    assert(!accepts());
    sta.setup_violations = 0;
    sta.tns_ps = -1.;
    assert(!accepts());
    sta.wns_ps = -1.;
    sta.setup_violations = 1;
    assert(accepts(2.5));
    sta.wns_ps = sta.tns_ps = 0.;
    sta.setup_violations = 0;
    sta.layer_c_ff_per_um.clear();
    assert(!accepts() && !accepts(2.5));
}
