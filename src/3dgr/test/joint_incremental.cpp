#include "joint_incremental.hpp"
#include <cassert>
#include <sstream>

using f3dgr::embedded::Problem;
using f3dgr::embedded::Net;

int main() {
  Problem p;
  p.x_grids=4; p.y_grids=2;
  p.x_edge_lengths={100,100,80}; p.y_edge_lengths={100};
  p.three_d.layer_to_die={0,0,1};
  p.pin3d_tile=100;
  p.hbt_pitch_x_dbu=50; p.hbt_pitch_y_dbu=100;
  auto& br=p.three_d.bonding_resources.emplace_back();
  br.num_x=8; br.num_y=2;
  Net q;
  auto& driver=q.terminals.emplace_back();
  driver.is_driver=true;
  driver.access_points={{1,0,0}};
  auto& sink=q.terminals.emplace_back();
  sink.is_driver=false;
  sink.access_points={{1,3,1},{1,2,1}};
  std::istringstream reserved("0 0\n1 0\n");
  pin3d::recordRetainedInputs(p,{q},reserved);
  // The same AP selection as a full solve uses the closer of the two legal sinks.
  const auto [lo,hi]=p.pin3d_retained_boxes.at(0);
  assert(lo.x==0 && lo.y==0 && hi.x==2 && hi.y==1);
  assert(p.pin3d_retained_portals.size()==2);
  // Mandatory relocations can leave physical sites free. An already
  // borrowed GCell must never be offered for a second excursion.
  auto portals=f3dgr::embedded::pin3dPortals(p);
  assert(!portals.count({0,0}) && !portals.count({1,0}) && portals.count({2,0}));
  for (auto text : {"2 0", "2 0\n2 0", "4 0\n3 0", "0", "abc"}) {
    Problem bad=p;
    std::istringstream in(text);
    try { pin3d::recordRetainedInputs(bad,{},in); assert(false); }
    catch (const std::invalid_argument&) {}
  }
}
