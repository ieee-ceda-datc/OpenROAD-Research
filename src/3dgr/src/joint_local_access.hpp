#pragma once

#include "initial_pin_access.hpp"
#include <ostream>

namespace pin3d {

// Projection maps DB layers 0 and 1 onto route layer 0. If initial access
// chooses both at one GCell the database expects a via, but traceback has
// no edge. Resolve only this tie, without inventing an AP or moving a pin.
class LocalAccess {
  using Problem = f3dgr::embedded::Problem;
  using Net = f3dgr::embedded::Net;
  using AP = f3dgr::embedded::AccessPoint;
  Problem probe_;
  std::vector<size_t> indices_;

 public:
  void consider(size_t index, const Net& net, bool cells_only) {
    if (!cells_only || net.input_die != 0 || net.input_is_presplit ||
        net.terminals.size() != 2) return;
    bool has_m2 = false;
    for (const auto& pin : net.terminals) {
      if (pin.is_hbt_boundary) return;
      bool has_m1 = false;
      for (const auto& ap : pin.access_points) {
        has_m1 |= ap.layer == 0;
        has_m2 |= ap.layer == 1;
      }
      if (!has_m1) return;
    }
    if (!has_m2) return;
    indices_.push_back(index);
    probe_.nets.push_back(net);
  }

  size_t resolve(Problem& p, std::ostream& anchors) {
    if (indices_.empty()) return 0;
    // Use the pinned selector including its boundary-cell and driver policy.
    // No layer capacities, timing state or unrelated nets need to be copied.
    probe_.x_grids = p.x_grids;
    probe_.y_grids = p.y_grids;
    probe_.x_edge_lengths = p.x_edge_lengths;
    probe_.y_edge_lengths = p.y_edge_lengths;
    probe_.three_d.layer_to_die = p.three_d.layer_to_die;
    f3dgr::td::selectInitialPinAccess(probe_);
    size_t changed = 0;
    for (size_t i = 0; i < indices_.size(); ++i) {
      const auto& pins = probe_.nets[i].terminals;
      const AP& a = pins[0].access_points.at(pins[0].preferred_access_point);
      const AP& b = pins[1].access_points.at(pins[1].preferred_access_point);
      if (a.x != b.x || a.y != b.y ||
          !((a.layer == 0 && b.layer == 1) || (a.layer == 1 && b.layer == 0))) continue;
      const int m2 = a.layer == 1 ? 0 : 1;
      const auto& aps = pins[m2].access_points;
      auto common = std::find_if(aps.begin(), aps.end(), [&](const AP& ap) {
        return ap.layer == 0 && ap.x == a.x && ap.y == a.y;
      });
      if (common == aps.end()) continue;
      // The upstream selector retains the preferred point at equal XY cost.
      auto& net = p.nets.at(indices_[i]);
      net.terminals[m2].preferred_access_point = static_cast<int>(common - aps.begin());
      net.terminals[1-m2].preferred_access_point = pins[1-m2].preferred_access_point;
      anchors << net.name << " 0 " << a.x << ' ' << a.y << '\n';
      ++changed;
    }
    return changed;
  }
};

}  // namespace pin3d
