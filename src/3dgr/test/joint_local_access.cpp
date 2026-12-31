#include "initial_pin_access.hpp"
#include "local_access.hpp"

#include <cassert>
#include <vector>

using namespace f3dgr::embedded;

int main() {
    Problem p;
    p.x_grids = 3;
    p.y_grids = 2;
    p.x_edge_lengths = {1080, 835};
    p.y_edge_lengths = {1080};
    p.three_d.layer_to_die = {0, 0, 0, 1, 1};
    const int area = p.x_grids * p.y_grids;
    Net& net = p.nets.emplace_back();
    net.input_die = 0;
    net.terminals.resize(2);
    net.terminals[0].is_driver = true;
    for (auto& t : net.terminals) t.preferred_access_point = 0;
    net.terminals[0].access_points = {{0, 1, 0}};
    // No common M1 in the selected cell. Selecting M1 would move the sink.
    net.terminals[1].access_points = {{1, 1, 0}, {0, 0, 0}};
    f3dgr::td::selectInitialPinAccess(p);
    std::vector<int> selected;
    for (const auto& t : net.terminals) {
        const auto& ap = t.access_points.at(t.preferred_access_point);
        selected.push_back(ap.layer * area + ap.x * p.y_grids + ap.y);
    }
    assert((selected == std::vector<int>{2, 8}));
    std::vector<int> extra = selected;
    auto local = [&] {
        return buildLocalViaStack(net, p.three_d.layer_to_die, area, selected, extra);
    };
    assert(local() && extra == selected);
    net.terminals[1].access_points.push_back({0, 1, 0});
    assert(local() && net.terminals[1].preferred_access_point == 0);
    assert((selected == std::vector<int>{2, 8}));
    // Swapping driver/sink and repeating pins must not duplicate the cut.
    std::swap(selected[0], selected[1]);
    assert(local());
    for (int i = 0; i < 2; ++i) {
        net.terminals.push_back(net.terminals.front());
        selected.push_back(2);
        assert(local() && extra.size() == 2);
    }
    net.input_is_presplit = true;
    assert(!local());
    net.input_is_presplit = false;
    net.terminals[3].is_hbt_boundary = true;
    assert(!local());
    net.terminals[3].is_hbt_boundary = false;
    selected[3] = 3;
    assert(!local());  // one terminal in another GCell
    selected[3] = 20;
    assert(!local());  // one terminal across the die boundary
    selected[3] = 14;
    bool rejected = false;
    try {
        local();  // DB interval is missing the M3 endpoint.
    } catch (const std::logic_error&) {
        rejected = true;
    }
    assert(rejected);
    extra = {2, 14};
    assert(local() && (extra == std::vector<int>{2, 8, 8, 14}));
    net.input_die = 1;
    selected = {20, 26, 20, 26};
    extra = {20, 26};
    assert(local() && extra.size() == 2);
    selected = {20, 20, 20, 20};
    extra.clear();
    assert(!local());  // same-layer locals need no vertical segment
}
