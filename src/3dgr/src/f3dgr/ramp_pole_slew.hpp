#pragma once
// Sink slew of an RC net as the evaluator's dmp_ceff_elmore delay calculator
// models it (OpenSTA DmpAlg::loadDelaySlew): the driver waveform passed
// through one pole at tau = Elmore, slew = crossing time difference between
// the library's slew thresholds (Nangate: 30% / 70%, derate 1).  The driver
// waveform is approximated by a saturated ramp whose threshold-to-threshold
// time is the driver slew s_d (V2_MATH_MODELS.md, model G.2).
//
//   y(t) = [t - tau (1 - exp(-t/tau))] / T,                 0 <= t <= T
//   y(t) = 1 - (tau/T) (exp(T/tau) - 1) exp(-t/tau),        t > T
//   T = s_d / (vh - vl)
//
// F(s_d, tau) = t(vh) - t(vl).  Limits: F -> s_d as tau -> 0, and
// dF/dtau -> ln((1 - vl) / (1 - vh)) as tau -> infinity.
#include <algorithm>
#include <cmath>

namespace f3dgr::timing::ramp_pole {

struct Thresholds {
    double vl = 0.3;
    double vh = 0.7;
    double derate = 1.0;
};

// Response of the unit ramp of length T through one pole tau at time t.
inline double response(double t, double T, double tau) {
    if (t <= 0.0) return 0.0;
    if (tau <= 0.0) return std::min(1.0, t / T);
    if (t <= T) return (t - tau * (1.0 - std::exp(-t / tau))) / T;
    // exp(T/tau) may overflow for tau << T; combine the exponents.
    return 1.0 - (tau / T) * (std::exp((T - t) / tau) - std::exp(-t / tau));
}

// First time the response reaches v (0 < v < 1); monotone, so bisection.
inline double crossing(double v, double T, double tau) {
    double lo = 0.0, hi = T + tau;
    while (response(hi, T, tau) < v) hi *= 2.0;
    for (int i = 0; i < 60 && hi - lo > 1e-9 * (hi + 1.0); ++i) {
        const double mid = 0.5 * (lo + hi);
        (response(mid, T, tau) < v ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

// If the lower threshold has not been reached when the ramp ends, both
// crossings are on the exponential tail. Their common ramp-dependent
// offset cancels exactly: F = tau * log((1-vl)/(1-vh)) / derate.
inline bool thresholdsAfterRamp(double T, double tau, const Thresholds &th) {
    return tau > 0.0 && response(T, T, tau) <= th.vl;
}

inline double tailSlewSlope(const Thresholds &th) {
    return std::log1p((th.vh - th.vl) / (1.0 - th.vh)) / th.derate;
}

// Sink slew F(s_d, tau); s_d and tau in the same time unit.
inline double sinkSlew(double s_d, double tau, const Thresholds &th = {}) {
    s_d = std::max(s_d, 1e-9);
    tau = std::max(tau, 0.0);
    const double T = s_d * th.derate / (th.vh - th.vl);
    if (thresholdsAfterRamp(T, tau, th)) return tau * tailSlewSlope(th);
    return (crossing(th.vh, T, tau) - crossing(th.vl, T, tau)) / th.derate;
}

struct Sensitivity {
    double slew = 0.0;
    double d_tau = 0.0;  // dF/dtau
    double d_sd = 0.0;   // dF/ds_d
};

// The exponential-tail derivative is exact. Differencing two independently
// bisected crossings there creates signed numerical noise around dF/ds_d=0,
// which can incorrectly reject a complete logical net's slew price.
// Elsewhere retain the existing central differences.
inline Sensitivity sinkSlewSensitivity(double s_d, double tau,
                                       const Thresholds &th = {}) {
    Sensitivity out;
    out.slew = sinkSlew(s_d, tau, th);
    const double T = std::max(s_d, 1e-9) * th.derate / (th.vh - th.vl);
    if (thresholdsAfterRamp(T, tau, th)) {
        out.d_tau = tailSlewSlope(th);
        out.d_sd = 0.0;
        return out;
    }
    const double h_tau = std::max(1e-6, 1e-3 * (tau + s_d));
    const double t0 = std::max(0.0, tau - h_tau), t1 = tau + h_tau;
    out.d_tau = (sinkSlew(s_d, t1, th) - sinkSlew(s_d, t0, th)) / (t1 - t0);
    const double h_s = std::max(1e-6, 1e-3 * s_d);
    out.d_sd = (sinkSlew(s_d + h_s, tau, th) - sinkSlew(std::max(1e-9, s_d - h_s), tau, th)) /
               (s_d + h_s - std::max(1e-9, s_d - h_s));
    return out;
}

// Elmore tau with F(s_d, tau) = s_k (0 when s_k <= s_d); F increases in tau.
inline double tauForSinkSlew(double s_d, double s_k, const Thresholds &th = {}) {
    if (!(s_k > s_d) || !(s_d > 0.0)) return 0.0;
    double lo = 0.0, hi = s_k;
    while (sinkSlew(s_d, hi, th) < s_k) hi *= 2.0;
    for (int i = 0; i < 50 && hi - lo > 1e-7 * (hi + 1.0); ++i) {
        const double mid = 0.5 * (lo + hi);
        (sinkSlew(s_d, mid, th) < s_k ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

}  // namespace f3dgr::timing::ramp_pole
