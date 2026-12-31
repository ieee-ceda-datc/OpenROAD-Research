#pragma once

#include <cmath>
#include <vector>
#include "fast_timer.hpp"

namespace f3dgr::timing {

struct PeriSlew {
    double ps = 0.0;
    double d_elmore = 0.0;
};

// OpenSTA DelayCalcBase::thresholdAdjust converts driver-library slew to
// load-library units by the ratio of their threshold intervals / derate.
inline double slewThresholdScale(const TimingPin& driver,
                                 const TimingPin& load) {
    return ((load.slew_upper - load.slew_lower) / load.slew_derate) /
           ((driver.slew_upper - driver.slew_lower) / driver.slew_derate);
}

// The single-pole step response measured in the LOAD pin's reported units.
// DmpAlg measures the driver thresholds, divides by its derate, and then
// applies thresholdAdjust.  In a mixed-library net this is not generally
// the logarithm of the load's threshold ratio.
inline double periSlewBeta(const TimingPin& driver, const TimingPin& load) {
    return (std::log1p(-driver.slew_lower) -
            std::log1p(-driver.slew_upper)) / driver.slew_derate *
           slewThresholdScale(driver, load);
}

// Value and derivative of the SAME clamped PERI model used by the owner.
// The calibration values are fixed through a candidate trial.
// beta defaults to 30/70%, derate 1; other libraries pass periSlewBeta.
inline PeriSlew periSlew(double elmore, double calibrated_elmore,
                         double calibrated_slew,
                         double beta = 0.8472978603872037) {
    const double square = calibrated_slew * calibrated_slew +
        beta * beta * (elmore * elmore - calibrated_elmore * calibrated_elmore);
    if (!(square > 0.0)) return {};
    const double slew = std::sqrt(square);
    return {slew, beta * beta * elmore / slew};
}

// Fold cell-delay -> input-slew -> incoming-net-Elmore dependencies into
// the net-arc adjoints. Cell/load adjoints themselves stay unchanged.
inline std::vector<double> foldInputSlewAdjoints(
    const std::vector<TimingArc>& arcs, const std::vector<double>& raw,
    const std::vector<int>& net_arc_into,
    const std::vector<double>& cell_d_input_elmore) {
    std::vector<double> result = raw;
    for (int a = 0; a < static_cast<int>(arcs.size()); ++a) {
        const auto& arc = arcs[a];
        if (arc.kind != ArcKind::Cell || arc.from < 0 ||
            arc.from >= static_cast<int>(net_arc_into.size())) continue;
        const int b = net_arc_into[arc.from];
        if (b >= 0 && b < static_cast<int>(result.size()) &&
            a < static_cast<int>(cell_d_input_elmore.size()))
            result[b] += raw[a] * cell_d_input_elmore[a];
    }
    return result;
}

}  // namespace f3dgr::timing
