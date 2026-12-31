#pragma once

#include <array>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace f3dgr::timing { struct RouteRcTree; }
namespace f3dgr::guide {
struct EndpointDiagnostic {
  double loss_delta_ps = std::numeric_limits<double>::quiet_NaN();
  std::string reason;
};
using EndpointProbe = std::function<EndpointDiagnostic(
    const timing::RouteRcTree&, const timing::RouteRcTree&,
    const std::vector<std::string>&)>;
// These values cross the embedded-router boundary in memory. Names identify
// original logical nets; the adapter resolves their committed MLS families.
struct PinTiming {
  std::string name;
  double slack_ps = 0.0;
  double capacitance_ff = 0.0;
  double delay_weight = 0.0;
};
struct Target {
  std::string name;
  std::vector<PinTiming> pins;
  std::vector<std::string> members;
  std::string source_pin;
  double source_price_ps_per_ff = 0.0;
  // Optional frozen timing context. Serial counterfactual trials roll back.
  EndpointProbe endpoint_probe;
  std::string endpoint_probe_reason;
};
struct Plan {
  std::array<double, 5> rc{2.53571, 1.5, 0.0914, 0.1005, 4.90};
  std::vector<Target> targets;
  bool passive_hbt = false;
};
} // namespace f3dgr::guide
