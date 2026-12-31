#pragma once
#include "guide_refinement_trunk.hpp"

namespace f3dgr::guide_post {
// A size-triggered data trunk is one proposal, not a terminal routing choice.
// The caller admits only feature-selected data/control families and supplies
// one valid full-family objective relative to the unchanged member. Recovery
// trunks and ordinary nonselected nets continue through their existing paths.
inline RepairResult repairSharedDataCandidates(
    const std::vector<Box>& boxes, BlockPins& pins, int die, const Rc& rc,
    const PointSet& usable, const Demand& demand, Stats& stats,
    const ElectricalObjective* electrical, const GuideFiniteCost& cost,
    bool try_trunk) {
  if (!cost) throw std::invalid_argument("shared guide competition needs full cost");
  RepairResult best;
  if (try_trunk) {
    best=repairTrunk(boxes,pins,die,rc,usable,demand,stats,electrical,&cost);
    ++stats[best.changed?"shared_trunk_candidate":"shared_trunk_"+best.reason];
  }
  // Both alternatives see exactly the original boxes and full family. A
  // failed or worse TT cannot consume the data net's KEEP opportunity.
  auto keep=repairKeep(boxes,pins,die,rc,electrical,&cost,&cost,true);
  ++stats[keep.changed?"shared_keep_candidate":"shared_keep_"+keep.reason];
  if (keep.changed && (!best.changed || keep.endpoint_delta_ps<best.endpoint_delta_ps))
    return keep;
  if (!best.changed && !try_trunk) return keep;
  return best;
}
} // namespace f3dgr::guide_post
