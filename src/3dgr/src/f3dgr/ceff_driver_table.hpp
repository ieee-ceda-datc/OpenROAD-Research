#pragma once

#include <vector>

namespace f3dgr::ceff {

// Fixed-input-slew raw Liberty gate model for one specific timing arc.
// cap_ff is the sorted, unique union of the delay and slew capacitance axes;
// the other arrays hold the interpolated NLDM values at those same knots.
// Times are ps and loads are fF.  RF: 0 rise, 1 fall, -1 unspecified.
// The solver uses linear interpolation and end-segment extrapolation.
// This plain data type deliberately has no dependency on the RC solver.
struct DriverTable {
    std::vector<double> cap_ff;
    std::vector<double> delay_ps;
    std::vector<double> slew_ps;
    int input_rf = -1;
    int output_rf = -1;
    double input_slew_ps = 0.0;
    bool ok = false;
};

// All RF transitions of one collapsed cell arc. Its existing collapsed
// timing adjoint is applied once, after taking the maximum RF delay.
struct DriverArc {
    std::vector<DriverTable> transitions;
    double delay_adjoint = 0.0;
};

} // namespace f3dgr::ceff
