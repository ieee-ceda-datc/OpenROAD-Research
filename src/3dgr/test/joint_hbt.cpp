#include "hbt_relocation.hpp"
#include "routing_flow.hpp"

#include <cassert>
#include <iostream>

using f3dgr::embedded::Problem;
using f3dgr::hbt_relocation::Plan;

static Problem fixture() {
    Problem p;
    p.x_grids = 5;
    p.y_grids = 3;
    p.grid_origin_x_dbu = 100;
    p.grid_origin_y_dbu = -300;
    p.pin3d_site_x = 2600;
    p.pin3d_site_y = 200;
    p.pin3d_tile = 2850;
    p.hbt_pitch_dbu = 3200; // scalar legacy value must NOT drive Y
    p.hbt_pitch_x_dbu = 3200;
    p.hbt_pitch_y_dbu = 1728;
    auto& br = p.three_d.bonding_resources.emplace_back();
    br.num_x = 4;
    br.num_y = 5;
    br.pitch_x = 3200. / 2850;
    br.pitch_y = 1728. / 2850;
    br.origin_x = 2500. / 2850 - 0.5;
    br.origin_y = 500. / 2850 - 0.5;
    br.lower_access_layer = 7;
    br.upper_access_layer = 8;
    // Two distinct physical sites in one GCell plus a permanent obstacle.
    br.blocked_sites = {{0, 0}, {0, 1}, {1, 3}};
    p.existing_hbts = {{"a", 0, 0, 0, 2600, 200}, {"b", 0, 0, 1, 2600, 1928}};
    for (const auto& h : p.existing_hbts) {
        for (int layer : {7, 8}) {
            auto& t = p.nets.emplace_back().terminals.emplace_back();
            t.is_hbt_boundary = true;
            t.hbt_instance_name = h.instance_name;
            t.access_points = {{layer, 0, 0}};
            t.preferred_access_point = 0;
        }
    }
    return p;
}

template<class Operation> void mustReject(Operation operation) {
    try { operation(); }
    catch (const std::invalid_argument&) { return; }
    assert(false && "accepted an invalid HBT assignment");
}

int main() {
    assert(f3dgr::pin3dNoSharing());
    assert(f3dgr::routing_flow::timing3d());
    const auto* cluster = std::getenv("MYGR_P17_P1CLUSTER");
    assert(cluster && !std::strcmp(cluster, "0"));
    // The explicit cluster override must preserve both driver and slew export.
    const auto keys = {"MYGR_P17_CEFF", "MYGR_P17_CEFF2", "MYGR_P17_P1CLUSTER"};
    assert(f3dgr::routing_flow::envOrFlow(keys, keys));
    assert(f3dgr::routing_flow::envOrFlow(keys, {"MYGR_P17_CEFF2", "MYGR_P17_P1CLUSTER"}));

    auto p = fixture();
    Plan plan(p);
    auto& a = plan.bonds.at(0);
    auto& b = plan.bonds.at(1);
    auto& br = p.three_d.bonding_resources.at(0);
    assert(plan.moves().empty());
    assert(plan.available(a, 0, 0) && !plan.available(b, 0, 0));
    for (auto [x, y] : plan.candidates(a))
        assert(plan.available(a, x, y));
    mustReject([&] { plan.move(a, 0, 1); });
    mustReject([&] { plan.move(a, 1, 3); });
    mustReject([&] { plan.move(a, 4, 0); });
    assert(plan.moves().empty());

    // (5800 - 100) lands exactly on a 2850 DBU GCell edge.
    plan.move(a, 1, 2);
    const auto portals = f3dgr::embedded::pin3dPortals(p);
    assert(portals.at({0,0}) == std::make_pair(0,0)); // released by move
    assert(!portals.count({2,1})); // mandatory (1,2) and obstacle (1,3)
    assert(portals.at({2,0}) == std::make_pair(1,0)); // earliest free
    auto moves = plan.moves();
    assert(moves.size() == 1 && moves[0].instance_name == "a");
    const auto& m = moves[0];
    assert(m.before_x_dbu == 2600 && m.before_y_dbu == 200);
    assert(m.x_dbu == 5800 && m.y_dbu == 3656);
    for (int i = 0; i < 2; ++i) {
        auto ap = p.nets[i].terminals[0].access_points.at(0);
        assert(ap.layer == 7 + i && ap.x == 2 && ap.y == 1);
    }
    assert(!br.isBlockedSite(0, 0) && br.isBlockedSite(1, 2));
    assert(!plan.available(b, 1, 2) && plan.available(b, 0, 0));
    plan.move(b, 0, 0);
    assert(plan.moves().at(1).y_dbu == 200); // same GCell, negative physical delta
    plan.move(a, 3, 4);
    assert(plan.moves()[0].x_dbu == 12200 && plan.moves()[0].y_dbu == 7112);
    assert(p.nets[0].terminals[0].access_points[0].x == 4);
    assert(p.nets[0].terminals[0].access_points[0].y == 2);
    plan.move(b, 0, 1);
    plan.move(a, 0, 0);
    assert(plan.moves().empty() && br.isBlockedSite(1, 3));
    assert(br.blocked_sites == fixture().three_d.bonding_resources[0].blocked_sites);

    auto invalid = [](auto alter) {
        auto q = fixture();
        alter(q);
        mustReject([&] { Plan rejected(q); });
    };
    invalid([](auto& q) { q.hbt_pitch_y_dbu = 0; });
    invalid([](auto& q) { q.three_d.bonding_resources[0].blocked_sites.pop_back();
                          q.three_d.bonding_resources[0].blocked_sites.pop_back(); });
    invalid([](auto& q) { q.three_d.bonding_resources[0].blocked_sites.emplace_back(1, 3); });
    invalid([](auto& q) { q.existing_hbts[1].by = 0; });
    invalid([](auto& q) { q.nets.pop_back(); });
    invalid([](auto& q) { q.nets[1].terminals[0].access_points[0].y = 1; });
    invalid([](auto& q) { q.nets[1].terminals[0].access_points.push_back({8, 0, 1}); });
    invalid([](auto& q) { q.existing_hbts[0].x_dbu = q.grid_origin_x_dbu - 1; });
    std::cout << "PASS: rectangular HBT moves, blocked sites, paired access and timing switches\n";
}
