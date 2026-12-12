#pragma once

#ifdef HAVE_CUDA
#    include "CUDA/CUDAHermDiag.h++"
#endif
#ifdef __cplusplus
extern "C" {
#endif
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <array>
#include <complex>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_cblas.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_roots.h>
#include <gsl/gsl_vector.h>
#include <limits>
#include <numbers>
#include <vector>

namespace LED::CalProbability {

// =========================================================================
// Constants and enumerations
// =========================================================================

[[nodiscard]] inline auto sq(const double x) -> double { return x * x; }

constexpr double TOLERANCE = 1.0e-10;
constexpr double DMSQ31_NH = 2.513e-3;  // [eV^2] NuFit 6.0.
constexpr double DMSQ32_IH = -2.484e-3; // [eV^2] NuFit 6.0.

constexpr double GLB_V_factor = 7.5e-14; // Conversion factor for matter potentials.
constexpr double GLB_ne_mantle = 0.5;    // Effective electron number used in the calculation.

enum ParIndexes {
    GLB_R = 6,
    GLB_C1R = 7,
    GLB_C2R = 8,
    GLB_C3R = 9,
    GLB_M0SQUARE = 10
};

// =========================================================================
// Engine mode: runtime selection between matter and vacuum probability
// =========================================================================

enum class EngineMode {
    Auto,
    Matter,
    Vacuum,
};

struct EngineRuntimeConfig {
    EngineMode mode{EngineMode::Auto};
    double vacuum_density_threshold{1.0e-8};
};

static EngineRuntimeConfig g_engine_runtime_config{};

// Shared across translation units, but isolated between calling threads.
inline thread_local unsigned long probability_failure_count = 0;
inline void ResetProbabilityFailures() { probability_failure_count = 0; }
[[nodiscard]] inline auto ProbabilityFailures() -> unsigned long {
    return probability_failure_count;
}
inline auto probability_failure(double P[3][3]) -> int {
    ++probability_failure_count;
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
        P[a][b] = std::numeric_limits<double>::quiet_NaN();
    return EXIT_FAILURE;
}

// =========================================================================
// User-defined probability engine.
// =========================================================================

// =========================================================================
// Shared oscillation parameters (global state for both engines)
// =========================================================================

// PMNS parameters.
static double th12, th13, th23; // Mixing angles.
static double deltacp;
static double sdm;
static double ldm;
static double R, c1R, c2R, c3R, mu1R, mu2R, mu3R; // 5D bulk parameters.
static double m0Sqare;                            // Squared lightest-neutrino mass.
static int modes;                                 // Mode cutoff in the 5D bulk model.

// =========================================================================
// Unit conversion helpers
// =========================================================================

[[nodiscard]] inline auto mum_to_eVinv(const double x) -> double { return x * 5.06773; }
[[nodiscard]] inline auto eVinv_to_mum(const double x) -> double { return x / 5.06773; }
[[nodiscard]] inline auto CalMuiR(const double r, const double ciR, const double mi2) -> double {
    const double r_eVinv = mum_to_eVinv(r);
    if (std::abs(ciR) > TOLERANCE) {
        return std::sqrt(mi2 * (r_eVinv) * (r_eVinv) / 2 / std::numbers::pi / std::abs(ciR));
    }
    return std::sqrt(mi2 * (r_eVinv) * (r_eVinv));
}

[[nodiscard]] inline auto CalculateMuiR(const double r, const double ciR, const double mi2) -> double {
    double y{}, muiR2{};
    const double r_eVinv = mum_to_eVinv(r);
    if (std::abs(ciR) <= TOLERANCE) {
        return std::sqrt(std::max(mi2, 0.0) * r_eVinv * r_eVinv);
    }
    if (ciR * ciR - r_eVinv * r_eVinv * mi2 >= 0) {
        y = std::sqrt(ciR * ciR - r_eVinv * r_eVinv * mi2);
        muiR2 = (-y * y + ciR * ciR) / (std::numbers::pi * y / std::tanh(std::numbers::pi * y) - std::numbers::pi * ciR);
    } else {
        y = std::sqrt(r_eVinv * r_eVinv * mi2 - ciR * ciR);
        muiR2 = (y * y + ciR * ciR) / (std::numbers::pi * y / std::tan(std::numbers::pi * y) - std::numbers::pi * ciR);
    }
    return std::sqrt(muiR2);
}

// =========================================================================
// KK mass equation & root solving (shared by both engines)
// =========================================================================

// Stable zero-mode kernel g(x,c) = pi*y*cot(pi*y)-pi*c (coth below c^2).
// Long-double intermediates retain the exponentially small g(0,+c), and
// y-c = -x/(y+c) avoids subtracting two O(c) terms for c=5 or 10.
[[nodiscard]] inline auto vacuum_den_muR_precise(long double x, long double c) -> long double {
    constexpr auto pi = std::numbers::pi_v<long double>;
    const auto delta = x - c * c;
    const auto u2 = pi * pi * delta;
    if (std::abs(u2) < 1.0e-4L) {
        const auto kernel = 1.0L - u2 * (1.0L / 3.0L + u2 * (1.0L / 45.0L
                          + u2 * (2.0L / 945.0L + u2 / 4725.0L)));
        return kernel - pi * c;
    }
    if (delta < 0.0L) {
        const auto y = std::sqrt(-delta);
        if (c > 0.0L) {
            const auto tail = std::exp(-2.0L * pi * y);
            return pi * (-x / (y + c) + 2.0L * y * tail / (-std::expm1(-2.0L * pi * y)));
        }
        return pi * (y / std::tanh(pi * y) - c);
    }
    const auto y = std::sqrt(delta);
    return pi * (y / std::tan(pi * y) - c);
}

[[nodiscard]] inline auto vacuum_den_muR(double x, double cR) -> double {
    return static_cast<double>(vacuum_den_muR_precise(x, cR));
}

struct VacuumReferenceRoot {
    double root{std::numeric_limits<double>::quiet_NaN()};
    double lower{std::numeric_limits<double>::quiet_NaN()};
    double upper{std::numeric_limits<double>::quiet_NaN()};
};

// Only the light root uses this scaled solve; all n>=1 KK brackets and their
// pole-free cot equation below are unchanged. Relative bracketing is essential:
// for c=10 a perfectly physical root can be O(1e-30), not numerically zero.
[[nodiscard]] inline auto SolveVacuumReferenceRoot(double c, double mu) -> VacuumReferenceRoot {
    auto result = VacuumReferenceRoot{};
    if (!std::isfinite(c) || !std::isfinite(mu) || mu < 0.0) return result;
    if (mu == 0.0) return {0.0, 0.0, 0.0};
    const auto cl = static_cast<long double>(c);
    const auto mu2 = static_cast<long double>(mu) * mu;
    const auto d0 = vacuum_den_muR_precise(0.0L, cl);
    const auto scale = mu2 * d0;
    const auto pole = cl * cl + 1.0L;
    if (!(scale > 0.0L) || !std::isfinite(scale) || !(pole > cl * cl)) return result;
    auto lo = 0.0L;
    auto hi = std::min(scale, std::nextafter(pole, cl * cl)) / scale;
    const auto equation = [=](long double t) {
        return t - vacuum_den_muR_precise(scale * t, cl) / d0;
    };
    if (!std::isfinite(equation(hi)) || equation(hi) < 0.0L) return result;
    constexpr auto tolerance = 8.0L * std::numeric_limits<long double>::epsilon();
    // One place builds the outward enclosure from a bracket in t.
    auto finalize = [&](long double lo, long double hi) -> VacuumReferenceRoot {
        auto out = VacuumReferenceRoot{};
        const auto root = static_cast<double>(scale * (lo + hi) / 2.0L);
        if (!(root > 0.0) || !std::isfinite(root)) return out;
        out.root = root;
        // Outward enclosure with a conservative floating-kernel guard.
        constexpr auto guard = 64.0L * std::numeric_limits<double>::epsilon();
        out.lower = std::nextafter(static_cast<double>(scale * lo * (1.0L - guard)), 0.0);
        out.upper = std::nextafter(static_cast<double>(scale * hi * (1.0L + guard)),
                                   std::numeric_limits<double>::infinity());
        return out;
    };
    for (int iteration = 0; iteration < 4096; ++iteration) {
        const auto mid = lo + (hi - lo) / 2.0L;
        const auto value = equation(mid);
        if (!std::isfinite(value)) return result;
        if (value > 0.0L) hi = mid;
        else if (value < 0.0L) lo = mid;
        else {
            // A rounded residual zero is not an exact root certificate, but it
            // does bracket the root at kernel precision. equation(t) is a
            // difference of two O(1) numbers here and collapses to exactly 0
            // over a finite t range; re-pinning lo/hi to mid*(1±tol) would
            // then leave hi-lo wider than tol*hi forever and stall the loop.
            // Finalize on that tight bracket instead of returning no root.
            return finalize(std::max(lo, mid * (1.0L - tolerance)),
                            std::min(hi, mid * (1.0L + tolerance)));
        }
        if (hi - lo <= tolerance * hi) return finalize(lo, hi);
    }
    return result;
}

// Classify whether the zero-mode lies in the coth branch.
[[nodiscard]] inline auto is_coth(double cR, double muR) -> bool {
    return sq(cR) + M_PI * cR * sq(muR) - sq(muR) >= 0;
}

[[nodiscard]] inline auto masseq_vac(double x, void* params) -> double {
    auto* p = static_cast<double*>(params);
    const double cR = p[0];
    const double muR = p[1];
    if (x > sq(cR) + TOLERANCE) {
        return M_PI * sq(muR) * sqrt(x - sq(cR)) / tan(M_PI * sqrt(x - sq(cR))) - x - M_PI * cR * sq(muR);
    }
    if (x < sq(cR) - TOLERANCE) {
        return M_PI * sq(muR) * sqrt(sq(cR) - x) / tanh(M_PI * sqrt(sq(cR) - x)) - x - M_PI * cR * sq(muR);
    }
    // |x - sq(cR)| <= TOLERANCE: the cot/coth kernels have a removable 0/0 at
    // x = sq(cR).  Evaluate the series of y/tan(pi y) = (1/pi)(1 - u^2/3 -
    // u^4/45) with the signed u^2 = pi^2 (x - sq(cR)) (covering both branches)
    // instead of freezing the y -> 0 limit over the whole band: the frozen
    // limit hides the zero-mode root y* ~ muR whenever muR^2 is below the
    // band width, which broke the L0 normalisation and let P exceed 1.
    const double u2 = sq(M_PI) * (x - sq(cR));
    const double kernel = (1.0 / M_PI) * (1.0 - u2 / 3.0 - sq(u2) / 45.0);
    return M_PI * sq(muR) * kernel - x - M_PI * cR * sq(muR);
}

[[nodiscard]] inline auto solver(double (*eqn)(double, void*), double xl, double xr, void* p) -> double {
    const gsl_root_fsolver_type* T = gsl_root_fsolver_brent; // Brent's method.
    gsl_root_fsolver* s = gsl_root_fsolver_alloc(T);
    gsl_function eq;
    eq.function = eqn;
    eq.params = p;

    constexpr int max_iter = 100;
    constexpr double epsilon = 8.0 * std::numeric_limits<double>::epsilon();
    const double eq_xl = eqn(xl, p);
    const double eq_xr = eqn(xr, p);
    if (!std::isfinite(eq_xl) || !std::isfinite(eq_xr)) {
        gsl_root_fsolver_free(s);
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (std::fabs(eq_xl) <= epsilon) {
        gsl_root_fsolver_free(s);
        return xl;
    }
    if (std::fabs(eq_xr) <= epsilon) {
        gsl_root_fsolver_free(s);
        return xr;
    }
    if (std::signbit(eq_xl) == std::signbit(eq_xr)
        || gsl_root_fsolver_set(s, &eq, xl, xr) != GSL_SUCCESS) {
        gsl_root_fsolver_free(s);
        return std::numeric_limits<double>::quiet_NaN();
    }

    double root = std::numeric_limits<double>::quiet_NaN();
    int status = GSL_CONTINUE;
    for (int iter = 0; iter < max_iter && status == GSL_CONTINUE; ++iter) {
        if (gsl_root_fsolver_iterate(s) != GSL_SUCCESS) {
            gsl_root_fsolver_free(s);
            return std::numeric_limits<double>::quiet_NaN();
        }
        root = gsl_root_fsolver_root(s);
        xl = gsl_root_fsolver_x_lower(s);
        xr = gsl_root_fsolver_x_upper(s);
        status = gsl_root_test_interval(xl, xr, 0.0, epsilon);
    }
    gsl_root_fsolver_free(s);
    return status == GSL_SUCCESS ? root
                                 : std::numeric_limits<double>::quiet_NaN();
}

[[nodiscard]] inline auto find_bracket_bound(double (*eq)(double, void*),
                                             double xs,
                                             double delta,
                                             double bound,
                                             void* p) -> double {
    const double eqs = eq(xs, p);
    double x = xs + delta;
    if (delta > 0) {
        while (eqs * eq(x, p) > 0) {
            if (x > bound) {
                x = bound;
                break;
            } else {
                x += delta;
            }
        }
    } else {
        while (eqs * eq(x, p) > 0) {
            if (x < bound)
                break;
            else
                x += delta;
        }
    }
    return x;
}

[[nodiscard]] inline auto solve_masseq_vac_coth(double* p) -> double {
    return SolveVacuumReferenceRoot(p[0], p[1]).root;
};

// Pole-free and naturally scaled form of the cot-branch mass equation.
// Starting from
//   pi muR^2 y cot(pi y) - (cR^2 + y^2) - pi cR muR^2 = 0,
// multiply by sin(pi y)/(pi y muR^2).  The resulting equation is regular at
// every integer and has opposite signs at n and n+1, so each KK root is
// bracketed without an arbitrary offset from the cot poles.
[[nodiscard]] inline auto cot_interval_equation(double y, void* params) -> double {
    const auto* p = static_cast<const double*>(params);
    const double cR = p[0];
    const double muR2 = sq(p[1]);
    if (!(muR2 > 0.0)) return std::numeric_limits<double>::quiet_NaN();

    // Evaluate sin(pi*y) and cos(pi*y) after reducing around the nearest
    // integer.  Direct sin(M_PI*y) loses the tiny pole offset that matters in
    // the weak-coupling roots, and that error is amplified by 1/muR^2.
    const double nearest = std::nearbyint(y);
    const double offset = y - nearest;
    const auto integer = static_cast<long long>(nearest);
    const double parity = (integer % 2 == 0) ? 1.0 : -1.0;
    const double sin_angle = parity * std::sin(M_PI * offset);
    const double cos_angle = parity * std::cos(M_PI * offset);
    const double sinc = y == 0.0 ? 1.0 : sin_angle / (M_PI * y);
    return ((sq(cR) + sq(y) + M_PI * cR * muR2) / muR2) * sinc
         - cos_angle;
}

[[nodiscard]] inline auto solve_masseq_vac_cot(int n, double* p) -> double {
    const double cR = p[0];
    const double y = solver(cot_interval_equation,
                            static_cast<double>(n),
                            static_cast<double>(n + 1), p);
    return std::isfinite(y) ? sq(cR) + sq(y)
                            : std::numeric_limits<double>::quiet_NaN();
};

[[nodiscard]] inline auto solve_masseq_vac(int n, double* p) -> double {
    const double cR = p[0];
    const double muR = p[1];
    if (n == 0) return SolveVacuumReferenceRoot(cR, muR).root;
    return solve_masseq_vac_cot(n, p);
}

// =========================================================================
// -- Vacuum probability engine -------------------------------------------------
//
// Based on the analytic KK-sum formalism from
//   .old/nu5d_vac/nu5d_vac_osc_rev.c
//
// The vacuum engine ignores the matter potential (no GLB_V_factor terms).
// It computes  0-mode masses and muR_i  from the input mu1R, then builds
// mass towers and L0 normalization factors for all KK modes up to `modes`.
// The probability is obtained by summing over KK labels analytically:
//
//   P_{ab} = |\sum_i U_{ai} U_{bi}^* \sum_n |L_{0,n}^{(i)}|^2 e^{i\phi_n^{(i)}}|^2
//
// =========================================================================

// Forward declaration needed by vacuum engine.
inline void make_PMNS(gsl_matrix_complex* U, const int cp_sign);

// Normalisation factor  L_0(cR, muR, mR)  for the light mode.
[[nodiscard]] inline auto vacuum_L0(double cR, double muR, double mR) -> double {
    const double delta = sq(mR) - sq(cR);
    const double u2 = sq(M_PI) * delta;
    if (std::abs(u2) < 1.0e-4) {
        // L0^2 = 1/(1-muR^2*g'(x,c)); the old closed expression is 0/0
        // at x=c^2. This local series also covers the massless weak limit.
        const double derivative = -sq(M_PI) * (1.0 / 3.0 + u2 * (2.0 / 45.0
                                + u2 * (6.0 / 945.0 + u2 * 4.0 / 4725.0)));
        return 1.0 / std::sqrt(1.0 - sq(muR) * derivative);
    }
    const double den = 2 * M_PI * sq(muR) * (sq(cR) - sq(mR));
    const double num = cR * sq(M_PI) * sq(muR) * sq(muR)
                     + sq(mR) * M_PI * sq(muR) * (1 - 2 * M_PI * cR - sq(M_PI) * sq(muR))
                     - M_PI * sq(mR) * sq(mR);
    return 1.0 / std::sqrt(1.0 + (num / den));
}

enum class VacuumMassStatus {
    Success,
    InvalidInput,
    ReferenceRootFailure,
    NoPhysicalSolution, // This point only, never a claim about a fit box.
    NumericalFailure,
};

struct VacuumMassSolution {
    VacuumMassStatus status{VacuumMassStatus::InvalidInput};
    int reference_index{-1}; // Zero-based: 0 in NO, 2 in IO.
    int failed_tower{-1};
    std::array<double, 3> mass_squared_R2{};
    std::array<double, 3> mass_R{};
    std::array<double, 3> mu_R{};
    double reference_mass_squared_lower{std::numeric_limits<double>::quiet_NaN()};
    double reference_mass_squared_upper{std::numeric_limits<double>::quiet_NaN()};
};

// Pure, exact-equation mass/coupling retrieval: no global state, no weak-coupling
// CalLightestm2/CalMu1R approximation. mass_R and mu_R are dimensionless; divide
// by mum_to_eVinv(radius_micron) for eV. dm31 is signed m3^2-m1^2 in BOTH orders.
[[nodiscard]] inline auto EvaluateVacuumMasses(double radius_micron,
                                               const std::array<double, 3>& cR,
                                               double reference_muR,
                                               double dm21_eV2,
                                               double dm31_eV2) -> VacuumMassSolution {
    auto out = VacuumMassSolution{};
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    out.mass_squared_R2.fill(nan);
    out.mass_R.fill(nan);
    out.mu_R.fill(nan);
    if (!(radius_micron > 0.0) || !std::isfinite(radius_micron)
        || !std::isfinite(reference_muR) || reference_muR < 0.0
        || !std::isfinite(dm21_eV2) || dm21_eV2 < 0.0
        || !std::isfinite(dm31_eV2) || dm31_eV2 == 0.0
        || !std::all_of(cR.begin(), cR.end(), [](double c) { return std::isfinite(c); })) return out;
    out.reference_index = dm31_eV2 > 0.0 ? 0 : 2;
    const auto reference = SolveVacuumReferenceRoot(cR[out.reference_index], reference_muR);
    if (!std::isfinite(reference.root)) {
        out.status = VacuumMassStatus::ReferenceRootFailure;
        out.failed_tower = out.reference_index;
        return out;
    }
    out.reference_mass_squared_lower = reference.lower;
    out.reference_mass_squared_upper = reference.upper;
    const auto r = static_cast<long double>(mum_to_eVinv(radius_micron));
    const auto r2 = r * r;
    const auto solar = r2 * dm21_eV2;
    const auto atmospheric = r2 * dm31_eV2;
    const std::array<long double, 3> offsets = dm31_eV2 > 0.0
        ? std::array<long double, 3>{0.0L, solar, atmospheric}
        : std::array<long double, 3>{-atmospheric, -atmospheric + solar, 0.0L};
    constexpr auto guard = 64.0L * std::numeric_limits<double>::epsilon();
    constexpr auto pi = std::numbers::pi_v<long double>;
    for (int i = 0; i < 3; ++i) {
        const auto x = static_cast<long double>(reference.root) + offsets[i];
        if (!(x >= 0.0L) || !std::isfinite(x)
            || x > std::numeric_limits<double>::max()) {
            out.status = VacuumMassStatus::NumericalFailure;
            out.failed_tower = i;
            return out;
        }
        out.mass_squared_R2[i] = static_cast<double>(x);
        out.mass_R[i] = std::sqrt(out.mass_squared_R2[i]);
        if (i == out.reference_index) {
            out.mu_R[i] = reference_muR;
            continue;
        }
        const auto c = static_cast<long double>(cR[i]);
        const auto pole = c * c + 1.0L;
        // Include reference-root enclosure and all splitting/unit-roundoff.
        const auto lower = std::max(0.0L, static_cast<long double>(reference.lower)
                                         + offsets[i] - guard * x);
        const auto upper = static_cast<long double>(reference.upper) + offsets[i] + guard * x;
        const auto pole_guard = guard * std::max(1.0L, pole);
        if (lower > pole + pole_guard) {
            out.status = VacuumMassStatus::NoPhysicalSolution;
            out.failed_tower = i;
            return out;
        }
        if (upper >= pole - pole_guard || !(pole > c * c)) {
            out.status = VacuumMassStatus::NumericalFailure;
            out.failed_tower = i;
            return out;
        }
        const auto den_lower = vacuum_den_muR_precise(lower, c);
        const auto den_upper = vacuum_den_muR_precise(upper, c);
        const auto den = vacuum_den_muR_precise(x, c);
        // For positive-c coth, use the stable small terms, not an O(c)
        // absolute tolerance that would erase an exponentially small g.
        const auto d0 = vacuum_den_muR_precise(0.0L, c);
        const auto den_scale = c > 0.0L && upper < c * c
            ? std::abs(d0) + std::abs(den_lower - d0) + std::abs(den_upper - d0)
            : 1.0L + pi * std::abs(c) + std::abs(den_lower) + std::abs(den_upper);
        const auto den_guard = guard * den_scale;
        if (!std::isfinite(den_lower) || !std::isfinite(den_upper) || !std::isfinite(den)) {
            out.status = VacuumMassStatus::NumericalFailure;
            out.failed_tower = i;
            return out;
        }
        if (den_lower < -den_guard) {
            out.status = VacuumMassStatus::NoPhysicalSolution;
            out.failed_tower = i;
            return out;
        }
        if (!(den_upper > den_guard) || !(den > 0.0L)) {
            out.status = VacuumMassStatus::NumericalFailure;
            out.failed_tower = i;
            return out;
        }
        out.mu_R[i] = static_cast<double>(std::sqrt(x / den));
        if (!std::isfinite(out.mu_R[i])) {
            out.status = VacuumMassStatus::NumericalFailure;
            out.failed_tower = i;
            return out;
        }
    }
    out.status = VacuumMassStatus::Success;
    return out;
}

enum class VacuumMassFitBoxStatus { Feasible, NoFeasibleSolution, InvalidInput, NumericalFailure };

struct VacuumMassFitBoxResult {
    VacuumMassFitBoxStatus status{VacuumMassFitBoxStatus::InvalidInput};
    double feasible_dm21_eV2{std::numeric_limits<double>::quiet_NaN()};
    double feasible_dm31_eV2{std::numeric_limits<double>::quiet_NaN()};
    VacuumMassSolution solution{};
};

// Certificate for THIS finite signed-splitting box, not a model-wide exclusion.
// On 0<=x<c^2+1, g(x,c) strictly decreases (the cot/coth partial-fraction
// derivative is negative). Hence allowed zero-mode x form one interval ending
// at g=0. The reference root does not depend on splittings. NO's min/min corner
// and IO's min/max corner simultaneously minimize every heavy-tower x; if that
// corner is unambiguously above a cap, the WHOLE box is infeasible. Guard-band,
// root, and floating-range failures never produce such a certificate.
[[nodiscard]] inline auto CheckVacuumMassFitBox(double radius_micron,
                                                const std::array<double, 3>& cR,
                                                double reference_muR,
                                                double dm21_min, double dm21_max,
                                                double dm31_min, double dm31_max) -> VacuumMassFitBoxResult {
    auto out = VacuumMassFitBoxResult{};
    if (!std::isfinite(dm21_min) || !std::isfinite(dm21_max)
        || !std::isfinite(dm31_min) || !std::isfinite(dm31_max)
        || dm21_min < 0.0 || dm21_max < dm21_min || dm31_max < dm31_min
        || !((dm31_min > 0.0 && dm31_max > 0.0) || (dm31_min < 0.0 && dm31_max < 0.0))) return out;
    const auto solar = dm21_min;
    const auto atmospheric = dm31_min > 0.0 ? dm31_min : dm31_max;
    out.solution = EvaluateVacuumMasses(radius_micron, cR, reference_muR, solar, atmospheric);
    switch (out.solution.status) {
        case VacuumMassStatus::Success:
            out.status = VacuumMassFitBoxStatus::Feasible;
            out.feasible_dm21_eV2 = solar;
            out.feasible_dm31_eV2 = atmospheric;
            break;
        case VacuumMassStatus::NoPhysicalSolution:
            out.status = VacuumMassFitBoxStatus::NoFeasibleSolution;
            break;
        case VacuumMassStatus::InvalidInput:
            out.status = VacuumMassFitBoxStatus::InvalidInput;
            break;
        case VacuumMassStatus::ReferenceRootFailure:
        case VacuumMassStatus::NumericalFailure:
            out.status = VacuumMassFitBoxStatus::NumericalFailure;
            break;
    }
    return out;
}

// Compatibility adapter for the existing global-state probability engines.
[[nodiscard]] inline auto vacuum_m0R_muR(std::array<double, 3>& m0R_list,
                                          std::array<double, 3>& muR_list) -> bool {
    const auto result = EvaluateVacuumMasses(R, {c1R, c2R, c3R}, mu1R, sdm, ldm);
    m0R_list = result.mass_R;
    muR_list = result.mu_R;
    return result.status == VacuumMassStatus::Success;
}

// -------------------------------------------------------------------------
// Vacuum probability: analytic KK tower summation.
// No matter potential — the Hamiltonian is diagonal in the KK mass basis.
// -------------------------------------------------------------------------
[[nodiscard]] inline auto vacuum_prob_matrix_5dnu(double (*P)[3],
                                                  const int cp_sign,
                                                  const double energy,
                                                  const double length,
                                                  const double filter_sigma = 0.0) -> int {
    const int modes_local = modes;
    const double R_eVinv = mum_to_eVinv(R);
    if (modes_local <= 0 || !(energy > 0.0) || !std::isfinite(energy)
        || !std::isfinite(length) || !std::isfinite(filter_sigma))
        return probability_failure(P);

    std::vector<std::array<double, 3>> masses(static_cast<std::size_t>(modes_local));
    std::vector<std::array<double, 3>> L0s(static_cast<std::size_t>(modes_local));
    std::array<double, 3> muR_list{};
    std::array<double, 3> m0R_list{};

    if (!vacuum_m0R_muR(m0R_list, muR_list)) {
        return probability_failure(P);
    }

    const std::array<double, 3> cR_list{c1R, c2R, c3R};
    for (int i = 0; i < 3; ++i) {
        masses[0][static_cast<std::size_t>(i)] = m0R_list[static_cast<std::size_t>(i)] / R_eVinv;
        L0s[0][static_cast<std::size_t>(i)] = vacuum_L0(cR_list[static_cast<std::size_t>(i)],
                                                       muR_list[static_cast<std::size_t>(i)],
                                                       m0R_list[static_cast<std::size_t>(i)]);
    }

    for (int i = 0; i < 3; ++i) {
        double params[2] = {cR_list[static_cast<std::size_t>(i)], muR_list[static_cast<std::size_t>(i)]};
        for (int n = 1; n < modes_local; ++n) {
            const double mR = std::sqrt(solve_masseq_vac(n, params));
            masses[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)] = mR / R_eVinv;
            L0s[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)] =
                vacuum_L0(cR_list[static_cast<std::size_t>(i)],
                          muR_list[static_cast<std::size_t>(i)],
                          mR);
        }
    }

    for (int n = 0; n < modes_local; ++n) for (int i = 0; i < 3; ++i)
        if (!std::isfinite(masses[n][i]) || !std::isfinite(L0s[n][i]))
            return probability_failure(P);

    gsl_matrix_complex* U = gsl_matrix_complex_alloc(3, 3);
    if (U == nullptr) {
        return probability_failure(P);
    }
    gsl_matrix_complex_set_zero(U);
    make_PMNS(U, cp_sign);

    std::array<std::complex<double>, 9> mixing{};
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            const gsl_complex entry = gsl_matrix_complex_get(U, a, b);
            mixing[static_cast<std::size_t>(3 * a + b)] =
                std::complex<double>{GSL_REAL(entry), GSL_IMAG(entry)};
        }
    }

    if (filter_sigma > TOLERANCE) {
        // Gaussian low-pass filter, same convention as prob_matrix_5dnu and
        // GLoBES' glb_filtered_probability_matrix_cd: each interference term
        // is damped by exp(-0.5 (sigma/E)^2 dPhi^2).  Written as the explicit
        // mode-pair sum  P_ab = sum_ij M_ij G_ij  with
        // G_ij = sum_nm w_n^i w_m^j exp(i dPhi) damping(dPhi), which for
        // damping == 1 collapses back to |sum_i U_ai U*_bi A_i|^2.
        const double filter_const = -0.5 * sq(filter_sigma / energy);
        const double log_cutoff = std::log(1.0e-9);  // same cutoff as matter

        auto phases = std::vector<std::array<double, 3>>(static_cast<std::size_t>(modes_local));
        auto weights = std::vector<std::array<double, 3>>(static_cast<std::size_t>(modes_local));
        for (int n = 0; n < modes_local; ++n) {
            for (int i = 0; i < 3; ++i) {
                phases[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)] =
                    mum_to_eVinv(length)
                    * sq(masses[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)])
                    / (2 * energy);
                weights[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)] =
                    sq(std::abs(L0s[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)]));
            }
        }

        std::array<std::array<std::complex<double>, 3>, 3> g{};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                std::complex<double> acc{};
                for (int n = 0; n < modes_local; ++n) {
                    for (int m = 0; m < modes_local; ++m) {
                        const double dphi = phases[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)]
                                          - phases[static_cast<std::size_t>(m)][static_cast<std::size_t>(j)];
                        const double arg = filter_const * sq(dphi);
                        if (arg < log_cutoff) continue;  // damping below 1e-9
                        acc += weights[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)]
                             * weights[static_cast<std::size_t>(m)][static_cast<std::size_t>(j)]
                             * std::exp(arg)
                             * std::complex<double>{std::cos(dphi), std::sin(dphi)};
                    }
                }
                g[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = acc;
            }
        }

        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                std::complex<double> total{};
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j) {
                        total += mixing[static_cast<std::size_t>(3 * a + i)]
                               * std::conj(mixing[static_cast<std::size_t>(3 * b + i)])
                               * std::conj(mixing[static_cast<std::size_t>(3 * a + j)])
                               * mixing[static_cast<std::size_t>(3 * b + j)]
                               * g[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
                    }
                }
                P[a][b] = total.real();
            }
        }

        gsl_matrix_complex_free(U);
        return EXIT_SUCCESS;
    }

    std::array<std::complex<double>, 3> amplitudes{};
    for (int i = 0; i < 3; ++i) {
        for (int n = 0; n < modes_local; ++n) {
            const double phase = mum_to_eVinv(length) * sq(masses[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)]) / (2 * energy);
            amplitudes[static_cast<std::size_t>(i)] +=
                sq(std::abs(L0s[static_cast<std::size_t>(n)][static_cast<std::size_t>(i)])) *
                std::complex<double>{std::cos(phase), std::sin(phase)};
        }
    }

    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            const std::complex<double> total =
                mixing[static_cast<std::size_t>(3 * a + 0)] * std::conj(mixing[static_cast<std::size_t>(3 * b + 0)]) * amplitudes[0] +
                mixing[static_cast<std::size_t>(3 * a + 1)] * std::conj(mixing[static_cast<std::size_t>(3 * b + 1)]) * amplitudes[1] +
                mixing[static_cast<std::size_t>(3 * a + 2)] * std::conj(mixing[static_cast<std::size_t>(3 * b + 2)]) * amplitudes[2];
            P[a][b] = std::norm(total);
        }
    }

    gsl_matrix_complex_free(U);
    return EXIT_SUCCESS;
}

// =========================================================================
// -- End vacuum engine -------------------------------------------------------
// =========================================================================

// =========================================================================
// GLoBES callback interface (shared by both engines)
// =========================================================================

inline auto my_set_oscillation_parameters(glb_params p, [[maybe_unused]] void* user_data) -> int {
    th12 = glbGetOscParams(p, GLB_THETA_12);
    th13 = glbGetOscParams(p, GLB_THETA_13);
    th23 = glbGetOscParams(p, GLB_THETA_23);
    deltacp = glbGetOscParams(p, GLB_DELTA_CP);
    sdm = glbGetOscParams(p, GLB_DM_21);
    ldm = glbGetOscParams(p, GLB_DM_31);

    // 5D bulk parameters.
    R = glbGetOscParams(p, GLB_R);
    c1R = glbGetOscParams(p, GLB_C1R);
    c2R = glbGetOscParams(p, GLB_C2R);
    c3R = glbGetOscParams(p, GLB_C3R);
    m0Sqare = glbGetOscParams(p, GLB_M0SQUARE);

    return 0;
}

// Write oscillation parameters from internal data structures into `p`.
inline auto my_get_oscillation_parameters(glb_params p, [[maybe_unused]] void* user_data) -> int {
    glbSetOscParams(p, th12, GLB_THETA_12);
    glbSetOscParams(p, th13, GLB_THETA_13);
    glbSetOscParams(p, th23, GLB_THETA_23);
    glbSetOscParams(p, deltacp, GLB_DELTA_CP);
    glbSetOscParams(p, sdm, GLB_DM_21);
    glbSetOscParams(p, ldm, GLB_DM_31);

    // 5D bulk parameters.
    glbSetOscParams(p, R, GLB_R);
    glbSetOscParams(p, c1R, GLB_C1R);
    glbSetOscParams(p, c2R, GLB_C2R);
    glbSetOscParams(p, c3R, GLB_C3R);
    glbSetOscParams(p, m0Sqare, GLB_M0SQUARE);

    return 0;
}

// =========================================================================
// Engine mode runtime getters / setters
// =========================================================================

[[nodiscard]] inline auto GetModesCutoff() -> int {
    return modes;
}

inline auto SetModesCutoff(const int n) -> void {
    modes = n;
}

// Legacy name: the reference coupling is mu1R in NO, but mu3R in IO.
inline auto SetReferenceMu1R(const double value) -> void {
    mu1R = value;
}

inline auto SetReferenceLightestMuR(const double value) -> void {
    SetReferenceMu1R(value);
}

inline auto SetEngineMode(const EngineMode mode) -> void {
    g_engine_runtime_config.mode = mode;
}

[[nodiscard]] inline auto GetEngineMode() -> EngineMode {
    return g_engine_runtime_config.mode;
}

inline auto SetVacuumDensityThreshold(const double threshold) -> void {
    if (threshold >= 0.0) {
        g_engine_runtime_config.vacuum_density_threshold = threshold;
    }
}

[[nodiscard]] inline auto GetVacuumDensityThreshold() -> double {
    return g_engine_runtime_config.vacuum_density_threshold;
}

// =========================================================================
// Density auto-detection helper
// =========================================================================

[[nodiscard]] inline auto compute_max_abs_density(const int psteps,
                                                  const double* density) -> double {
    if (density == nullptr) {
        return 0.0;
    }

    const int steps = psteps > 0 ? psteps : 1;
    double max_abs_density = 0.0;
    for (int i = 0; i < steps; ++i) {
        max_abs_density = std::max(max_abs_density, std::abs(density[i]));
    }
    return max_abs_density;
}

// =========================================================================
// Derived parameter relations (CalLightestm2, CalMu1R)
// =========================================================================

[[nodiscard]] inline auto CalLightestm2(const double r, const double c1R, const double mu1R) -> double {
    const double r_eVinv = mum_to_eVinv(r);
    if (std::abs(c1R) <= TOLERANCE) {
        return mu1R * mu1R / (r_eVinv * r_eVinv);
    }
    return std::exp(-2 * std::numbers::pi * std::abs(c1R)) * (2 * std::numbers::pi * std::abs(c1R)) * mu1R * mu1R / r_eVinv / r_eVinv;
}

[[nodiscard]] inline auto CalMu1R(const double r, const double c1R, const double lightestm2) -> double {
    const double abs_c1R = std::abs(c1R);
    const double r_eVinv = mum_to_eVinv(r);
    if (abs_c1R <= TOLERANCE) {
        return std::sqrt(std::max(lightestm2, 0.0) * r_eVinv * r_eVinv);
    }
    const double exp_term = std::exp(2 * std::numbers::pi * abs_c1R); // 1 / e^{-x} = e^{x}.
    const double linear_term = 2 * std::numbers::pi * abs_c1R;
    return sqrt(exp_term * lightestm2 * r_eVinv * r_eVinv / linear_term);
}

// =========================================================================
// -- Matter probability engine ------------------------------------------------
//
// This engine includes the charged-current (Vc) and neutral-current (Vn)
// matter potentials in the Hamiltonian.  The Hamiltonian is built in the
// extended  3N \times 3N  KK basis and diagonalised via GSL (or CUDA).
// Probability is obtained from  |(U L)_{\alpha k}|^2  with phases
// \propto  L / (2E R_eVinv^2).
// =========================================================================

// PMNS matrix (shared by both engines, CP-sign aware).
inline void make_PMNS(gsl_matrix_complex* U, const int cp_sign) {
    if (cp_sign > 0) {
        gsl_matrix_complex_set(U, 0, 0, gsl_complex_rect(cos(th12) * cos(th13), 0));
        gsl_matrix_complex_set(U, 0, 1, gsl_complex_rect(sin(th12) * cos(th13), 0));
        gsl_matrix_complex_set(U, 0, 2, gsl_complex_polar(sin(th13), -deltacp));

        gsl_matrix_complex_set(U, 1, 0, gsl_complex_add(gsl_complex_rect(-sin(th12) * cos(th23), 0), gsl_complex_mul_real(gsl_complex_polar(sin(th13) * sin(th23) * cos(th12), deltacp), -1)));

        gsl_matrix_complex_set(U, 1, 1, gsl_complex_add(gsl_complex_rect(cos(th12) * cos(th23), 0), gsl_complex_mul_real(gsl_complex_polar(-sin(th13) * sin(th23) * sin(th12), deltacp), 1)));

        gsl_matrix_complex_set(U, 1, 2, gsl_complex_rect(sin(th23) * cos(th13), 0));

        gsl_matrix_complex_set(U, 2, 0, gsl_complex_add(gsl_complex_rect(sin(th12) * sin(th23), 0), gsl_complex_mul_real(gsl_complex_polar(-cos(th12) * cos(th23) * sin(th13), deltacp), 1)));

        gsl_matrix_complex_set(U, 2, 1, gsl_complex_add(gsl_complex_rect(-cos(th12) * sin(th23), 0), gsl_complex_mul_real(gsl_complex_polar(-sin(th12) * cos(th23) * sin(th13), deltacp), 1)));

        gsl_matrix_complex_set(U, 2, 2, gsl_complex_rect(cos(th23) * cos(th13), 0));

    } else { // delta_CP -> -delta_CP
        gsl_matrix_complex_set(U, 0, 0, gsl_complex_rect(cos(th12) * cos(th13), 0));
        gsl_matrix_complex_set(U, 0, 1, gsl_complex_rect(sin(th12) * cos(th13), 0));
        gsl_matrix_complex_set(U, 0, 2, gsl_complex_polar(sin(th13), deltacp));

        gsl_matrix_complex_set(U, 1, 0, gsl_complex_add(gsl_complex_rect(-sin(th12) * cos(th23), 0), gsl_complex_mul_real(gsl_complex_polar(-cos(th12) * sin(th23) * sin(th13), -deltacp), 1)));

        gsl_matrix_complex_set(U, 1, 1, gsl_complex_add(gsl_complex_rect(cos(th12) * cos(th23), 0), gsl_complex_mul_real(gsl_complex_polar(-sin(th12) * sin(th23) * sin(th13), -deltacp), 1)));

        gsl_matrix_complex_set(U, 1, 2, gsl_complex_rect(sin(th23) * cos(th13), 0));

        gsl_matrix_complex_set(U, 2, 0, gsl_complex_add(gsl_complex_rect(sin(th12) * sin(th23), 0), gsl_complex_mul_real(gsl_complex_polar(-cos(th12) * cos(th23) * sin(th13), -deltacp), 1)));

        gsl_matrix_complex_set(U, 2, 1, gsl_complex_add(gsl_complex_rect(-cos(th12) * sin(th23), 0), gsl_complex_mul_real(gsl_complex_polar(-sin(th12) * cos(th23) * sin(th13), -deltacp), 1)));

        gsl_matrix_complex_set(U, 2, 2, gsl_complex_rect(cos(th23) * cos(th13), 0));
    }
}

// RRH:  matter-extended Hamiltonian in the  N_k = 3*modes  KK basis.
// Diagonal blocks carry  A_i + matter terms; off-diagonal blocks couple
// KK towers of different flavours.
inline void make_RRH(gsl_matrix_complex* RRH, gsl_matrix_complex* U,
                     double E, double cp_sign, double density)
// E [GeV], masses [eV], R [micron], density [g/cm^3].
{
    double R_eVinv = mum_to_eVinv(R); // [eV^{-1}]
    double E_eV = E * 1e9;            // Correct conversion factor: 1e9 instead of 10e9.
    double cR[3] = {c1R, c2R, c3R};
    std::array<double, 3> muR_values{};
    std::array<double, 3> m0R_values{};
    if (vacuum_m0R_muR(m0R_values, muR_values)) {
        mu1R = muR_values[0];
        mu2R = muR_values[1];
        mu3R = muR_values[2];
    } else if (ldm > 0) {
        mu1R = CalMu1R(R, c1R, m0Sqare);
        mu2R = CalculateMuiR(R, c2R, m0Sqare + sdm);
        mu3R = CalculateMuiR(R, c3R, m0Sqare + ldm);
    } else if (ldm < 0) {
        mu3R = CalMu1R(R, c3R, m0Sqare);
        mu2R = CalculateMuiR(R, c2R, m0Sqare + sdm - ldm);
        mu1R = CalculateMuiR(R, c1R, m0Sqare - ldm);
    }
    double muR[3] = {mu1R, mu2R, mu3R};

    double Vc = cp_sign * density * GLB_V_factor * GLB_ne_mantle;
    double Vn = cp_sign * density * GLB_V_factor * (1.0 - GLB_ne_mantle) / 2.0;

    std::vector<std::vector<double>> RY(3, std::vector<double>(modes));
    for (int i = 0; i < 3; i++) {
        if (std::fabs(cR[i]) < TOLERANCE) {
            RY[i][0] = muR[i];
        } else {
            RY[i][0] = muR[i] * std::sqrt(2 * std::numbers::pi * cR[i] / (std::exp(2 * std::numbers::pi * cR[i]) - 1));
        }

        for (int n = 1; n < modes; n++) {
            RY[i][n] = muR[i] * n * std::sqrt(2.0 / (n * n + cR[i] * cR[i]));
        }
    }

    double A[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; i++) {
        for (int n = 0; n < modes; n++) {
            A[i] += sq(RY[i][n]);
        }
    }

    for (int i = 0; i < 3; i++) {
        gsl_complex Ui = gsl_matrix_complex_get(U, 0, i);
        gsl_matrix_complex_set(RRH, i, i,
                               gsl_complex_rect(A[i] + 2 * E_eV * sq(R_eVinv) * (gsl_complex_abs2(Ui) * Vc - Vn), 0));

        for (int j = 0; j < 3; j++) {
            if (j != i) {
                gsl_complex Uj = gsl_matrix_complex_get(U, 0, j);
                gsl_matrix_complex_set(RRH, i, j,
                                       gsl_complex_mul_real(gsl_complex_mul(gsl_complex_conjugate(Ui), Uj), 2 * E_eV * sq(R_eVinv) * Vc));
            }
        }

        for (int n = 1; n < modes; n++) {
            double lsq = sq(cR[i]) + sq(n);
            gsl_complex B = gsl_complex_rect(RY[i][n] * std::sqrt(lsq), 0);

            gsl_matrix_complex_set(RRH, 3 * n + i, 3 * n + i, gsl_complex_rect(lsq, 0));
            gsl_matrix_complex_set(RRH, 3 * n + i, i, B);
            gsl_matrix_complex_set(RRH, i, 3 * n + i, B);
        }
    }
}

// Matter probability (with optional Gaussian low-pass filter).
// Implements  P_{ab} = |\sum_k U_{ak}^{\rm eff} (U_{bk}^{\rm eff})^* e^{i\phi_k}|^2
// with damping  exp[-0.5 (\sigma/E)^2 (\Delta\phi)^2] on interference terms.
inline int prob_matrix_5dnu(double (*P)[3], const int cp_sign, const double E, const double length, const double density, const double sigma) {
    // E [GeV], length [km], density [g/cm^3].

    const double R_eVinv = mum_to_eVinv(R);       // [eV^{-1}]
    const double L_GeVinv = mum_to_eVinv(length); // [GeV^{-1}]

#ifndef HAVE_CUDA
    gsl_eigen_hermv_workspace* work = gsl_eigen_hermv_alloc(3 * modes);
#endif
    gsl_vector* e_val = gsl_vector_alloc(3 * modes);
    gsl_matrix_complex* U = gsl_matrix_complex_alloc(3, 3);
    gsl_matrix_complex* RRH = gsl_matrix_complex_alloc(3 * modes, 3 * modes);
    gsl_matrix_complex* e_vec = gsl_matrix_complex_alloc(3 * modes, 3 * modes);
    gsl_matrix_complex* exp_mat = gsl_matrix_complex_alloc(3 * modes, 3 * modes);
    gsl_matrix_complex* L = gsl_matrix_complex_alloc(3, 3 * modes);
    gsl_matrix_complex* UL = gsl_matrix_complex_alloc(3, 3 * modes);
    gsl_matrix_complex* ULexp = gsl_matrix_complex_alloc(3, 3 * modes);
    gsl_matrix_complex* A = gsl_matrix_complex_alloc(3, 3);

    gsl_vector_set_zero(e_val);
    gsl_matrix_complex_set_zero(U);
    gsl_matrix_complex_set_zero(RRH);
    gsl_matrix_complex_set_zero(e_vec);
    gsl_matrix_complex_set_zero(exp_mat);
    gsl_matrix_complex_set_zero(L);
    gsl_matrix_complex_set_zero(UL);
    gsl_matrix_complex_set_zero(ULexp);
    gsl_matrix_complex_set_zero(A);

    make_PMNS(U, cp_sign);
    make_RRH(RRH, U, E, cp_sign, density);

#ifdef HAVE_CUDA
    const int n = 3 * modes;
    cuda_eigen_hermv_gsl(RRH, e_val, e_vec, n);
#else
    gsl_eigen_hermv(RRH, e_val, e_vec, work); // RRH is destroyed here.
#endif

    // 1. Convert eigenvectors to the flavor-mass mixing matrix UL.
    // UL[alpha][k] means flavor eigenstate alpha mixes with mass eigenstate k.
    for (int i = 0; i < 3; i++) {
        for (int n = 0; n < 3 * modes; n++) {
            gsl_matrix_complex_set(L, i, n, gsl_matrix_complex_get(e_vec, i, n));
        }
    }
    // UL = U * L (PMNS matrix times eigenvectors).
    gsl_blas_zgemm(CblasNoTrans, CblasNoTrans, GSL_COMPLEX_ONE, U, L, GSL_COMPLEX_ZERO, UL);

    // 2. Compute the phase of each eigenstate.
    std::vector<double> phases(3 * modes);
    for (int n = 0; n < 3 * modes; n++) {
        phases[n] = L_GeVinv * gsl_vector_get(e_val, n) / (2 * E * sq(R_eVinv));
    }

    // 3. Compute the probability and apply the low-pass filter.
    // P_ab = Sum_{i,j} U_ai U*_bi U*_aj U_bj * exp(-i * dPhi) * damping.

    // Constant part of the filter exponent: -0.5 * (sigma/E)^2.
    const double filter_const = -0.5 * sq(sigma / E);

    for (int alpha = 0; alpha < 3; alpha++) {  // Initial flavor.
        for (int beta = 0; beta < 3; beta++) { // Final flavor.
            double prob_sum = 0.0;

            for (int i = 0; i < 3 * modes; i++) {
                // Mixing-matrix elements U_alpha_i and U_beta_i.
                const gsl_complex U_ai = gsl_matrix_complex_get(UL, alpha, i);
                const gsl_complex U_bi = gsl_matrix_complex_get(UL, beta, i);

                // Diagonal terms are not filtered.
                // Hermitian probability: |Sum|^2 = Sum |term|^2 + 2 Re(Sum cross terms).
                const double term_diag = gsl_complex_abs2(U_ai) * gsl_complex_abs2(U_bi);
                prob_sum += term_diag;

                // Interference terms with j > i.
                for (int j = i + 1; j < 3 * modes; j++) {
                    const gsl_complex U_aj = gsl_matrix_complex_get(UL, alpha, j);
                    const gsl_complex U_bj = gsl_matrix_complex_get(UL, beta, j);

                    // Phase difference dPhi = phi_j - phi_i.
                    double dPhi = phases[j] - phases[i];

                    // dPhi already contains the L / 2E factor.
                    // damping = exp(-0.5 * (sigma / E * dPhi)^2).
                    const double damping = std::exp(filter_const * sq(dPhi));

                    if (damping < 1e-9) {
                        continue;
                    }

                    // J = U_ai * conj(U_bi) * conj(U_aj) * U_bj.
                    // Term_ij = (U_ai U*_bi) * (U_aj U*_bj)* * e^{-i(phi_j - phi_i)}.

                    const gsl_complex J = gsl_complex_mul(
                        gsl_complex_mul(U_ai, gsl_complex_conjugate(U_bi)),
                        gsl_complex_mul(gsl_complex_conjugate(U_aj), U_bj));

                    const double cos_phi = std::cos(dPhi);
                    const double sin_phi = std::sin(dPhi);

                    // Re(J * (cos - i sin)) = Re(J) * cos + Im(J) * sin.
                    const double real_part = GSL_REAL(J) * cos_phi + GSL_IMAG(J) * sin_phi;

                    // Multiply by two because the j < i contribution is the complex conjugate.
                    prob_sum += 2.0 * real_part * damping;
                }
            }
            P[alpha][beta] = prob_sum;
        }
    }

#ifndef HAVE_CUDA
    gsl_eigen_hermv_free(work);
#endif
    gsl_vector_free(e_val);
    gsl_matrix_complex_free(U);
    gsl_matrix_complex_free(RRH);
    gsl_matrix_complex_free(e_vec);
    gsl_matrix_complex_free(exp_mat);
    gsl_matrix_complex_free(L);
    gsl_matrix_complex_free(UL);
    gsl_matrix_complex_free(ULexp);
    gsl_matrix_complex_free(A);

    return EXIT_SUCCESS;
}

// Matter probability (without filter).
inline int prob_matrix_5dnu(double (*P)[3], const int cp_sign, const double E, const double length, const double density) {
    // E [GeV], length [km], density [g/cm^3].

    double R_eVinv = mum_to_eVinv(R);       // [eV^{-1}]
    double L_GeVinv = mum_to_eVinv(length); // [GeV^{-1}]

#ifndef HAVE_CUDA
    gsl_eigen_hermv_workspace* work = gsl_eigen_hermv_alloc(3 * modes);
#endif
    gsl_vector* e_val = gsl_vector_alloc(3 * modes);
    gsl_matrix_complex* U = gsl_matrix_complex_alloc(3, 3);
    gsl_matrix_complex* RRH = gsl_matrix_complex_alloc(3 * modes, 3 * modes);
    gsl_matrix_complex* e_vec = gsl_matrix_complex_alloc(3 * modes, 3 * modes);
    gsl_matrix_complex* exp_mat = gsl_matrix_complex_alloc(3 * modes, 3 * modes);
    gsl_matrix_complex* L = gsl_matrix_complex_alloc(3, 3 * modes);
    gsl_matrix_complex* UL = gsl_matrix_complex_alloc(3, 3 * modes);
    gsl_matrix_complex* ULexp = gsl_matrix_complex_alloc(3, 3 * modes);
    gsl_matrix_complex* A = gsl_matrix_complex_alloc(3, 3);

    gsl_vector_set_zero(e_val);
    gsl_matrix_complex_set_zero(U);
    gsl_matrix_complex_set_zero(RRH);
    gsl_matrix_complex_set_zero(e_vec);
    gsl_matrix_complex_set_zero(exp_mat);
    gsl_matrix_complex_set_zero(L);
    gsl_matrix_complex_set_zero(UL);
    gsl_matrix_complex_set_zero(ULexp);
    gsl_matrix_complex_set_zero(A);

    make_PMNS(U, cp_sign);
    make_RRH(RRH, U, E, cp_sign, density);

#ifdef HAVE_CUDA
    const int n = 3 * modes;
    cuda_eigen_hermv_gsl(RRH, e_val, e_vec, n);
#else
    gsl_eigen_hermv(RRH, e_val, e_vec, work); // RRH is destroyed here.
#endif

    for (int i = 0; i < 3; i++) {
        for (int n = 0; n < 3 * modes; n++) {
            gsl_matrix_complex_set(L, i, n, gsl_matrix_complex_get(e_vec, i, n));
        }
    }

    gsl_blas_zgemm(CblasNoTrans, CblasNoTrans, GSL_COMPLEX_ONE, U, L, GSL_COMPLEX_ZERO, UL);

    for (int n = 0; n < 3 * modes; n++) {
        gsl_matrix_complex_set(exp_mat, n, n,
                               gsl_complex_polar(1.0, L_GeVinv * gsl_vector_get(e_val, n) / (2 * E * sq(R_eVinv))));
    }

    gsl_blas_zgemm(CblasNoTrans, CblasNoTrans, GSL_COMPLEX_ONE, UL, exp_mat, GSL_COMPLEX_ZERO, ULexp);
    gsl_blas_zgemm(CblasNoTrans, CblasConjTrans, GSL_COMPLEX_ONE, ULexp, UL, GSL_COMPLEX_ZERO, A);

    for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
            P[a][b] = gsl_complex_abs2(gsl_matrix_complex_get(A, a, b));
        }
    }

#ifndef HAVE_CUDA
    gsl_eigen_hermv_free(work);
#endif
    gsl_vector_free(e_val);
    gsl_matrix_complex_free(U);
    gsl_matrix_complex_free(RRH);
    gsl_matrix_complex_free(e_vec);
    gsl_matrix_complex_free(exp_mat);
    gsl_matrix_complex_free(L);
    gsl_matrix_complex_free(UL);
    gsl_matrix_complex_free(ULexp);
    gsl_matrix_complex_free(A);

    return EXIT_SUCCESS;
}

// =========================================================================
// -- End matter engine -------------------------------------------------------
// =========================================================================

// =========================================================================
// GLoBES callback — auto-dispatches between vacuum and matter engines.
//
// Mode selection:
//   Auto   → vacuum if  max|density| <= vacuum_density_threshold (1e-8 g/cm^3)
//   Matter → always uses matter engine (diagonalises RRH with Vc, Vn)
//   Vacuum → always uses vacuum engine (analytic KK-sum, no potentials)
// =========================================================================

inline auto my_probability_matrix(double P[3][3], const int cp_sign, const double E,
                                  int psteps,
                                  const double* length,
                                  const double* density,
                                  double filter_sigma,
                                  [[maybe_unused]] void* user_data) -> int {
    const double baseline = length != nullptr ? length[0] : 0.0;
    const double matter_density = density != nullptr ? density[0] : 0.0;
    const double max_abs_density = compute_max_abs_density(psteps, density);

    bool use_vacuum = false;
    switch (GetEngineMode()) {
        case EngineMode::Vacuum:
            use_vacuum = true;
            break;
        case EngineMode::Matter:
            use_vacuum = false;
            break;
        case EngineMode::Auto:
            use_vacuum = max_abs_density <= GetVacuumDensityThreshold();
            break;
    }

    if (use_vacuum) {
        const int status = vacuum_prob_matrix_5dnu(P, cp_sign, E, baseline, filter_sigma);
        if (status != EXIT_SUCCESS) return status;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
            if (!std::isfinite(P[a][b]) || P[a][b] < -1e-10 || P[a][b] > 1.0 + 1e-8)
                return probability_failure(P);
        return EXIT_SUCCESS;
    } else if (filter_sigma > TOLERANCE) {
        prob_matrix_5dnu(P, cp_sign, E, baseline, matter_density, filter_sigma);
    } else {
        prob_matrix_5dnu(P, cp_sign, E, baseline, matter_density);
    }

    return EXIT_SUCCESS;
}

}  // namespace LED::CalProbability