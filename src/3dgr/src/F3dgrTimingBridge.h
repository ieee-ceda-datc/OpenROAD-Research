// SPDX-License-Identifier: BSD-3-Clause
// OpenSTA side of F3DGR's timing-driven routing (v1 TODO T1.1 / T1.6).
// Exports a reference timing snapshot (pins, propagated arcs, reference
// slacks, net/terminal mapping) and injects F3DGR route RC networks as the
// nets' parasitics.  The F3DGR core only sees the plain data types of
// timing_snapshot.hpp.
#pragma once

#include <memory>
#include <vector>

#include "timing_snapshot.hpp"

namespace sta {
class dbSta;
class Pin;
class Net;
}  // namespace sta

namespace utl {
class Logger;
}

namespace grt {

struct F3dgrExportCache;

class F3dgrTimingBridge
{
 public:
  // terminal_pins[net][terminal]: the STA pin of each embedded::Net
  // terminal (nullptr when the terminal has no STA pin); driver_terminal
  // [net] is the terminal index of the net's driver (-1 when none).
  F3dgrTimingBridge(sta::dbSta* sta,
                    std::vector<std::vector<const sta::Pin*>> terminal_pins,
                    std::vector<int> driver_terminal,
                    utl::Logger* logger,
                    bool passive_hbt = false,
                    std::vector<const sta::Net*> logical_nets = {});

  // Updates timing and fills `snapshot` from the current parasitics.
  bool exportSnapshot(const char* source,
                      ::f3dgr::timing::TimingSnapshot& snapshot);

  // Replaces the listed nets' parasitics with the given RC networks
  // (max and min analysis, every scene) and invalidates delays.
  bool injectNetworks(const std::vector<::f3dgr::timing::RcNetwork>& networks);

  // inject + export; this is the core's reference callback.
  bool referenceTiming(const std::vector<::f3dgr::timing::RcNetwork>& networks,
                       ::f3dgr::timing::TimingSnapshot& snapshot);
  bool hasRouteReference() const { return route_reference_; }

 private:
  sta::dbSta* sta_;
  std::vector<std::vector<const sta::Pin*>> terminal_pins_;
  std::vector<int> driver_terminal_;
  utl::Logger* logger_;
  bool passive_hbt_ = false;
  bool route_reference_ = false;
  std::vector<const sta::Net*> logical_nets_;
  // R1.1b: graph-static part of the snapshot (vertex order, names, arc
  // topology, net maps, layer RC) and the Liberty slope memo.
  bool exportSnapshotWith(const char* source,
                          ::f3dgr::timing::TimingSnapshot& snapshot,
                          F3dgrExportCache& cache);
  std::shared_ptr<F3dgrExportCache> export_cache_;
  long long revision_ = 0;
  // R1.1: after the first whole-design injection every later injection is
  // incremental (per-net invalidation); OpenSTA's change detection is exact
  // (overlay Search.cc / GraphDelayCalc.cc), so the result equals a full
  // update.  MYGR_STA_FULL=1 restores the full update for every injection;
  // MYGR_STA_INCR_CHECK=1 recomputes fully after each incremental injection
  // and counts bit mismatches (report only).
  bool full_done_ = false;
  bool last_incremental_ = false;
};

}  // namespace grt
