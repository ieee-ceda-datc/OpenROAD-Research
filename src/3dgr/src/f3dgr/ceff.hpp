#pragma once
// Driver Ceff from the driving-point admittance moments of an RC tree.
// DmpPi kernel reused from 3e986df751c289a2730ff0910c5d445929e64b22,
// with input/numerical checks and fixed-input-slew raw NLDM cap curves.
// Thresholds are fixed at 50/30/70%, with slew derate 1.
// Units: R kohm, C fF, time ps (kohm*fF = ps).  Reference implementation: notes/scripts_jgap/dmp.py (OpenSTA DmpCeff.cc DmpPi).
// The compatibility DriverLin API keeps the donor's local model:
//   delay(C) = d0 + ds*(C-cref),  slew(C) = s0 + ss*(C-cref)
// DriverTable instead retains every load-axis segment at one input slew.
// Neither API changes the frozen input slew or propagates RF separately.
#include "ceff_driver_table.hpp"
#include "runtime_diagnostics.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

namespace f3dgr::ceff {

struct Moments { double y1 = 0.0, y2 = 0.0, y3 = 0.0; };          // Y(s) = y1 s + y2 s^2 + y3 s^3 ; fF, kohm*fF^2, kohm^2*fF^3
struct Pi { double c_near = 0.0, rpi = 0.0, c_far = 0.0; };       // OpenSTA piModel(c2 = NEAR the driver, rpi, c1 = FAR)
struct DriverLin { double d0 = 0.0, ds = 0.0, s0 = 0.0, ss = 0.0, cref = 0.0; bool ok = false; };   // ps, ps/fF, ps, ps/fF, fF
struct Result { Moments y; Pi pi; double ceff = 0.0, delay_ps = 0.0, slew_ps = 0.0; bool converged = false, ceff_used = false; };

// Wire edge (R kohm, C fF split pi-wise half/half) between parent and child; node caps are added by the caller.
// order = parents before children (BFS); parent[root] = -1; node_c = pin/own cap, edge_r[v], edge_c[v] = edge (parent[v], v).
inline Moments rootMoments(const std::vector<int> &parent, const std::vector<int> &order, const std::vector<double> &node_c,
                           const std::vector<double> &edge_r_kohm, const std::vector<double> &edge_c) {
    const size_t n = parent.size();
    if (order.size() != n || node_c.size() != n || edge_r_kohm.size() != n || edge_c.size() != n)
        throw std::invalid_argument("Ceff moments: inconsistent array dimensions");
    if (n == 0) return {};
    std::vector<bool> seen(n, false);
    int roots = 0;
    for (int v : order) {
        if (v < 0 || size_t(v) >= n || seen[v] ||
            !std::isfinite(node_c[v]) || node_c[v] < 0.0 ||
            !std::isfinite(edge_r_kohm[v]) || edge_r_kohm[v] < 0.0 ||
            !std::isfinite(edge_c[v]) || edge_c[v] < 0.0)
            throw std::invalid_argument("Ceff moments: invalid node, order, or RC");
        const int p = parent[v];
        if (p == -1) ++roots;
        else if (p < 0 || size_t(p) >= n || !seen[p])
            throw std::invalid_argument("Ceff moments: parent must precede child");
        seen[v] = true;
    }
    if (roots != 1) throw std::invalid_argument("Ceff moments: expected one root");
    std::vector<Moments> y(n);
    for (size_t v = 0; v < n; ++v) y[v].y1 = node_c[v];
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const int v = *it, p = parent[v];
        if (p < 0) continue;
        Moments m = y[v]; m.y1 += 0.5 * edge_c[v];                  // far half of the wire cap sits at the child
        const double r = edge_r_kohm[v];
        Moments u;                                                   // Y/(1+R Y) to s^3
        u.y1 = m.y1; u.y2 = m.y2 - r * m.y1 * m.y1; u.y3 = m.y3 - 2.0 * r * m.y1 * m.y2 + r * r * m.y1 * m.y1 * m.y1;
        y[p].y1 += u.y1 + 0.5 * edge_c[v]; y[p].y2 += u.y2; y[p].y3 += u.y3;
    }
    for (int v : order) if (parent[v] < 0) {
        if (!std::isfinite(y[v].y1) || !std::isfinite(y[v].y2) || !std::isfinite(y[v].y3))
            throw std::overflow_error("Ceff moments: RC moments overflow");
        return y[v];
    }
    return {};
}

inline Pi piFromMoments(const Moments &y) {                          // O'Brien-Savarino; OpenSTA C1 is far, C2 near.
    Pi p;
    if (!std::isfinite(y.y1) || !std::isfinite(y.y2) || !std::isfinite(y.y3) ||
        y.y1 < 0.0 || y.y2 > 0.0 || y.y3 < 0.0) return p;
    if (!(y.y3 > 0.0) || !(y.y2 < 0.0)) { p.c_near = y.y1; return p; }
    p.c_far = y.y2 * y.y2 / y.y3; p.c_near = y.y1 - p.c_far;   // F513 bug: y2^2/y3 is the FAR cap (behind rpi), not the near one
    p.rpi = -(y.y3 * y.y3) / (y.y2 * y.y2 * y.y2);
    // A pure far-end load has exactly zero near capacitance and is a valid
    // pi. It needs OpenSTA's separate DmpZeroC2 algorithm, which this donor
    // does not implement; solve() retains the total-cap fallback for it.
    if (!std::isfinite(p.c_far) || !std::isfinite(p.rpi) || !std::isfinite(p.c_near) ||
        !(p.c_far > 0.0) || !(p.rpi > 0.0) || p.c_near < 0.0) { p = Pi{}; p.c_near = y.y1; }
    return p;
}

inline std::atomic<long> &solves() { static std::atomic<long> v{0}; return v; }
inline std::atomic<long> &nonconv() { static std::atomic<long> v{0}; return v; }
inline std::atomic<long long> &nanos() { static std::atomic<long long> v{0}; return v; }

inline std::atomic<long> &netsEvaluated() { static std::atomic<long> v{0}; return v; }
inline std::mutex &logMutex() { static std::mutex m; return m; }
inline std::vector<std::string> &logLines() { static std::vector<std::string> v; return v; }

namespace detail {
struct Dom {};
inline bool solve3(double M[3][4], double dx[3]) {
    for (int i = 0; i < 3; ++i) {
        int pv = i; for (int r = i + 1; r < 3; ++r) if (std::fabs(M[r][i]) > std::fabs(M[pv][i])) pv = r;
        for (int k = 0; k < 4; ++k) std::swap(M[i][k], M[pv][k]);
        if (!(std::fabs(M[i][i]) > 1e-300)) return false;
        for (int r = i + 1; r < 3; ++r) { const double m = M[r][i] / M[i][i]; for (int k = 0; k < 4; ++k) M[r][k] -= m * M[i][k]; }
    }
    for (int i = 2; i >= 0; --i) { double s = M[i][3]; for (int k = i + 1; k < 3; ++k) s -= M[i][k] * dx[k]; dx[i] = s / M[i][i]; }
    return true;
}
}  // namespace detail

// Shared DmpPi numerical kernel. The gate callback supplies raw NLDM
// delay/slew at a capacitance; the driving resistance is fixed at Ctotal.
namespace detail {
template <class Gate>
inline Result solveModel(const Moments &y, const Gate &gate, bool model_ok,
                         bool model_finite, bool model_parameters_valid,
                         double rd, bool capacitive_fallback = false) {
    const bool profile = diagnostics::componentProfile();
    const auto t_start = profile ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
    Result res; res.y = y;
    if (profile) solves().fetch_add(1, std::memory_order_relaxed);
    auto done = [&] {
        if (profile) nanos().fetch_add(std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - t_start).count(), std::memory_order_relaxed);
        return res;
    };
    auto failed = [&] {
        if (profile) nonconv().fetch_add(1, std::memory_order_relaxed);
        return done();
    };
    if (!std::isfinite(y.y1) || !std::isfinite(y.y2) || !std::isfinite(y.y3) ||
        y.y1 < 0.0 || y.y2 > 0.0 || y.y3 < 0.0 ||
        ((y.y2 == 0.0) != (y.y3 == 0.0)) ||
        (y.y1 == 0.0 && (y.y2 != 0.0 || y.y3 != 0.0))) {
        return failed();
    }
    res.pi = piFromMoments(y); res.ceff = y.y1;
    if (!model_finite) {
        return failed();
    }
    gate(y.y1, res.delay_ps, res.slew_ps);
    if (!std::isfinite(res.delay_ps) || !std::isfinite(res.slew_ps)) {
        res.delay_ps = res.slew_ps = 0.0; return failed();
    }
    res.slew_ps = std::max(0.0, res.slew_ps);
    const double c2 = res.pi.c_near, c1 = res.pi.c_far, rpi = res.pi.rpi;
    if (!model_ok) return done();
    if (!model_parameters_valid || (y.y2 < 0.0 && c1 == 0.0)) { return failed(); }
    if (!(c1 > 0.0) || capacitive_fallback) { res.converged = true; return done(); }                                   // no shielding: Ceff = C_total
    if (!(rd > 0.0) || !(rpi > 0.0) || !(c2 > 0.0)) { return failed(); }
    const double VTH = 0.5, VL = 0.3, VH = 0.7;
    const double a = rpi * rd * c1 * c2, b = rd * (c1 + c2) + rpi * c1, dsc = b * b - 4.0 * a;
    if (!std::isfinite(dsc) || !(dsc > 0.0) || !(a > 0.0)) { return failed(); }
    const double sq = std::sqrt(dsc), p1 = (b + sq) / (2.0 * a), p2 = 2.0 / (b + sq);
    const double z1 = 1.0 / (rpi * c1), pp = p1 * p2, z = (c1 + c2) / (rpi * c1 * c2);
    const double k0 = 1.0 / (rd * c2), k2 = z1 / pp, k1 = (1.0 - k2 * (p1 + p2)) / pp, k4 = (k1 * p1 + k2) / (p2 - p1), k3 = -k1 - k4;
    const double A = z / pp, B = (z - p1) / (p1 * (p1 - p2)), D = (z - p2) / (p2 * (p2 - p1));
    auto y0 = [&](double t, double cl) { return t - rd * cl * (1.0 - std::exp(-t / (rd * cl))); };
    auto yy = [&](double t, double t0, double dt, double cl) { const double t1 = t - t0; if (t1 <= 0.0) return 0.0; return t1 <= dt ? y0(t1, cl) / dt : (y0(t1, cl) - y0(t1 - dt, cl)) / dt; };
    auto F = [&](const double x[3], double f[3]) {
        const double t0 = x[0], dt = x[1], ce = x[2];
        if (!(ce > 0.0) || ce > c1 + c2 || !(dt > 0.0)) return false;
        double tv, sl; gate(ce, tv, sl); if (!(sl > 0.0)) return false;
        const double tl = tv - sl * (VTH - VL) / (VH - VL), ct = std::min(sl / (VH - VL), 1.4 * dt);
        const double e1 = std::exp(-p1 * ct), e2 = std::exp(-p2 * ct), e3 = std::exp(-ct / (rd * ce));
        const double ipi = (A * ct + (B / p1) * (1.0 - e1) + (D / p2) * (1.0 - e2)) / (rd * ct * dt);
        const double ice = (rd * ce * ct - (rd * ce) * (rd * ce) * (1.0 - e3)) / (rd * ct * dt);
        f[0] = ipi - ice; f[1] = yy(tv, t0, dt, ce) - VTH; f[2] = yy(tl, t0, dt, ce) - VL;
        return std::isfinite(f[0]) && std::isfinite(f[1]) && std::isfinite(f[2]);
    };
    auto run = [&](double ce0, double out[3]) {
        double tv, sl; gate(ce0, tv, sl); if (!(sl > 0.0)) return false;
        const double dt = sl / (VH - VL); double x[3] = {tv + std::log(1.0 - VTH) * rd * ce0 - VTH * dt, dt, ce0}, f[3];
        for (int it = 0; it < 100; ++it) {
            if (!F(x, f)) return false;
            if (std::max({std::fabs(f[0]), std::fabs(f[1]), std::fabs(f[2])}) < 1e-10) { out[0] = x[0]; out[1] = x[1]; out[2] = x[2]; return true; }
            double J[3][3];
            for (int j = 0; j < 3; ++j) {
                double h = 1e-7 * std::max(std::fabs(x[j]), 1.0);
                if (j == 2 && x[j] + h > c1 + c2) h = -std::min(h, 0.5 * x[j]);
                double xx[3] = {x[0], x[1], x[2]}, fj[3]; xx[j] += h;
                if (!F(xx, fj)) return false;
                for (int i = 0; i < 3; ++i) J[i][j] = (fj[i] - f[i]) / h;
            }
            double M[3][4], dx[3] = {0, 0, 0};
            for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) M[i][j] = J[i][j]; M[i][3] = -f[i]; }
            if (!detail::solve3(M, dx)) return false;
            double step = 1.0, xn[3], fn[3];
            for (;;) { for (int k = 0; k < 3; ++k) xn[k] = x[k] + step * dx[k]; if (F(xn, fn)) break; step *= 0.5; if (step < 1e-6) return false; }
            for (int k = 0; k < 3; ++k) x[k] = xn[k];
        }
        return false;
    };
    double sol[3];
    if (!run(c1 + c2, sol) && !run(c2, sol)) { return failed(); }
    // 30-70% slew of the pi response (bisection on Vo)
    const double t0 = sol[0], dt = sol[1];
    auto V0 = [&](double t) { return k0 * (k1 + k2 * t + k3 * std::exp(-p1 * t) + k4 * std::exp(-p2 * t)); };
    auto Vo = [&](double t) { const double t1 = t - t0; if (t1 <= 0.0) return 0.0; return t1 <= dt ? V0(t1) / dt : (V0(t1) - V0(t1 - dt)) / dt; };
    const double ub = t0 + dt + (c1 + c2) * (rd + rpi) * 2.0;
    if (!std::isfinite(ub) || !(ub > t0) || !std::isfinite(Vo(ub)) || Vo(ub) < VH) {
        return failed();
    }
    auto cross = [&](double v) {
        double lo = t0, hi = ub;
        for (int i = 0; i < 100; ++i) {
            const double m = 0.5 * (lo + hi);
            // Once rounding makes the midpoint equal an endpoint, all
            // remaining iterations repeat this same waveform evaluation.
            // Stopping here preserves the original 100-step result exactly;
            // this is not an approximate voltage/time tolerance.
            if (m == lo || m == hi) break;
            if (Vo(m) < v) lo = m; else hi = m;
        }
        return 0.5 * (lo + hi);
    };
    const double output_slew = cross(VH) - cross(VL);
    double tv, sl; gate(sol[2], tv, sl);
    if (!std::isfinite(output_slew) || output_slew < 0.0 || !std::isfinite(tv)) {
        return failed();
    }
    res.converged = res.ceff_used = true;
    res.ceff = sol[2]; res.delay_ps = tv; res.slew_ps = output_slew;
    return done();
}

} // namespace detail

// Compatibility interface for the donor's local linear driver. Its Rd and
// total-cap pricing semantics deliberately remain unchanged.
inline Result solve(const Moments &y, const DriverLin &drv) {
    const bool finite = std::isfinite(drv.d0) && std::isfinite(drv.ds) &&
        std::isfinite(drv.s0) && std::isfinite(drv.ss) && std::isfinite(drv.cref);
    const bool parameters = drv.ds >= 0.0 && drv.s0 >= 0.0 &&
        drv.ss >= 0.0 && drv.cref >= 0.0;
    auto gate = [&](double c, double &d, double &s) {
        d = drv.d0 + drv.ds * (c - drv.cref);
        s = drv.s0 + drv.ss * (c - drv.cref);
    };
    return detail::solveModel(y, gate, drv.ok, finite, parameters,
                              std::log(2.0) * drv.ds);
}

inline bool validDriverTable(const DriverTable &drv) {
    const std::size_t n = drv.cap_ff.size();
    if (!drv.ok || n == 0 || drv.delay_ps.size() != n || drv.slew_ps.size() != n ||
        !std::isfinite(drv.input_slew_ps) || drv.input_slew_ps < 0.0 ||
        drv.input_rf < -1 || drv.input_rf > 1 || drv.output_rf < -1 || drv.output_rf > 1)
        return false;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(drv.cap_ff[i]) || drv.cap_ff[i] < 0.0 ||
            !std::isfinite(drv.delay_ps[i]) || !std::isfinite(drv.slew_ps[i]) ||
            (i != 0 && !(drv.cap_ff[i] > drv.cap_ff[i - 1]))) return false;
    }
    return true;
}

// End segments are extrapolated exactly as OpenSTA Table::findValueOrder2.
// A single knot is a constant-capacitance-axis model. Raw slew is clipped
// only after interpolation, as GateTableModel::gateDelay does.
inline double driverTableValue(const std::vector<double> &cap_ff,
                               const std::vector<double> &values, double cap) {
    if (cap_ff.size() == 1) return values.front();
    auto it = std::upper_bound(cap_ff.begin(), cap_ff.end(), cap);
    const std::size_t k = it == cap_ff.begin() ? 0 :
        it == cap_ff.end() ? cap_ff.size() - 2 : std::size_t(it - cap_ff.begin() - 1);
    const double u = (cap - cap_ff[k]) / (cap_ff[k + 1] - cap_ff[k]);
    return (1.0 - u) * values[k] + u * values[k + 1];
}

inline Result solve(const Moments &y, const DriverTable &drv) {
    const bool valid = validDriverTable(drv);
    auto gate = [&](double c, double &d, double &s) {
        if (!valid) { d = s = 0.0; return; }
        d = driverTableValue(drv.cap_ff, drv.delay_ps, c);
        s = std::max(0.0, driverTableValue(drv.cap_ff, drv.slew_ps, c));
    };
    double d1 = 0.0, d2 = 0.0, ignored = 0.0;
    if (valid) { gate(y.y1, d1, ignored); gate(y.y1 + 1.0, d2, ignored); }
    // OpenSTA DmpCeff.cc::gateModelRd uses Ctotal and Ctotal+1 fF.
    // ps/fF is kohm, so no unit conversion is needed here.
    const double rd = -std::log(0.5) * std::abs(d2 - d1);
    const Pi pi = piFromMoments(y);
    // Match setCeffAlgorithm's capacitive cases (10 milliohm = 1e-5 kohm).
    const bool cap = rd < 1e-5 || pi.rpi < rd * 1e-3 ||
        pi.c_far == 0.0 || pi.c_far < pi.c_near * 1e-3 || pi.rpi == 0.0;
    return detail::solveModel(y, gate, drv.ok, valid && std::isfinite(rd),
                              valid, rd, cap);
}

}  // namespace f3dgr::ceff
