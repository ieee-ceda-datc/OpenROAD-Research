#include "joint_local_access.hpp"
#include <cassert>
#include <sstream>

using namespace f3dgr::embedded;

int main() {
    Problem p;
    p.x_grids=3;
    p.y_grids=2;
    p.x_edge_lengths={1080,835};
    p.y_edge_lengths={1080};
    p.three_d.layer_to_die={0,0,0,1};
    Net n;
    n.input_die=0;
    n.terminals.resize(2);
    n.terminals[0].is_driver=true;
    for (auto& pin:n.terminals) pin.preferred_access_point=0;
    n.terminals[0].access_points={{0,1,0}};
    n.terminals[1].access_points={{1,1,0},{0,1,0},{0,0,0}};
    pin3d::LocalAccess local;
    auto add=[&](Net net, bool internal=true) {
        net.name="n"+std::to_string(p.nets.size());
        local.consider(p.nets.size(), net, internal);
        p.nets.push_back(net);
    };
    add(n);
    Net driver=n;
    std::swap(driver.terminals[0].access_points,driver.terminals[1].access_points);
    add(driver);
    // Two common cells. Preserve the originally selected XY (1,0).
    Net multiple=n;
    multiple.terminals[0].access_points.push_back({0,0,0});
    add(multiple);
    add(n,false);  // external port
    Net split=n;
    split.input_is_presplit=true;
    add(split);
    Net hbt=n;
    hbt.terminals[1].is_hbt_boundary=true;
    add(hbt);
    Net multi=n;
    multi.terminals.push_back(n.terminals[1]);
    add(multi);
    Net missing=n;
    missing.terminals[1].access_points={{1,1,0},{0,0,0}};
    add(missing); // M1 in the wrong cell cannot substitute
    Net separate=n;
    separate.terminals[1].access_points={{1,2,0},{0,2,0}};
    add(separate);
    Net higher=n;
    higher.terminals[1].access_points={{2,1,0},{0,1,0}};
    add(higher);
    Net top=n;
    top.input_die=1;
    add(top);
    auto before=p.nets;
    std::ostringstream anchors;
    assert(local.resolve(p,anchors)==3);
    assert(anchors.str()=="n0 0 1 0\nn1 0 1 0\nn2 0 1 0\n");
    for (size_t i=0;i<p.nets.size();i++) {
        for (size_t j=0;j<p.nets[i].terminals.size();j++) {
            const auto& a=p.nets[i].terminals[j];
            const auto& b=before[i].terminals[j];
            if (i>=3) assert(a.preferred_access_point==b.preferred_access_point);
            assert(a.access_points.size()==b.access_points.size());
            for(size_t k=0;k<a.access_points.size();k++) {
                auto x=a.access_points[k],y=b.access_points[k];
                assert(x.layer==y.layer && x.x==y.x && x.y==y.y);
            }
        }
    }
    // The actual call inside embedded::run must retain the chosen anchors.
    f3dgr::td::selectInitialPinAccess(p);
    for(int i=0;i<3;i++) for (const auto& t:p.nets[i].terminals) {
        const auto& a=t.access_points.at(t.preferred_access_point);
        assert(a.layer==0 && a.x==1 && a.y==0);
    }
}
