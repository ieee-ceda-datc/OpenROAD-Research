#pragma once

#include "initial_pin_access.hpp"
#include <istream>
#include <stdexcept>
#include <utility>

namespace pin3d {

// The timing snapshot contains whole-design TNS. Price it against the same
// input wirelength scale as a full solve, even for a single local ECO.
inline void recordRetainedInputs(f3dgr::embedded::Problem& p,
                                 std::vector<f3dgr::embedded::Net> nets,
                                 std::istream& portals) {
  int x, y;
  while (portals >> x) {
    if (!(portals >> y) || x < 0 || x >= p.x_grids || y < 0 || y >= p.y_grids ||
        !p.pin3d_retained_portals.emplace(x,y).second)
      throw std::invalid_argument("Invalid retained sharing portal");
  }
  if (!portals.eof() || portals.bad() || p.pin3d_retained_portals.size()%2)
    throw std::invalid_argument("Incomplete retained sharing portal set");
  f3dgr::embedded::Problem input;
  input.x_grids=p.x_grids;
  input.y_grids=p.y_grids;
  input.x_edge_lengths=p.x_edge_lengths;
  input.y_edge_lengths=p.y_edge_lengths;
  input.three_d.layer_to_die=p.three_d.layer_to_die;
  input.nets=std::move(nets);
  f3dgr::td::selectInitialPinAccess(input);
  p.pin3d_retained_boxes.reserve(input.nets.size());
  for (const auto& net : input.nets) {
    if (net.terminals.empty()) throw std::invalid_argument("Empty retained subnet");
    auto& [lo,hi]=p.pin3d_retained_boxes.emplace_back();
    lo.x=p.x_grids; lo.y=p.y_grids;
    hi.x=hi.y=-1;
    for (const auto& t : net.terminals) {
      const auto& ap=t.access_points.at(std::max(0,t.preferred_access_point));
      lo.x=std::min(lo.x,ap.x); lo.y=std::min(lo.y,ap.y);
      hi.x=std::max(hi.x,ap.x); hi.y=std::max(hi.y,ap.y);
    }
  }
}

}  // namespace pin3d
