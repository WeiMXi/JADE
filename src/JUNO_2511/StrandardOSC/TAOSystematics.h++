#pragma once

#include <array>
#include <cmath>
#include <vector>

namespace jade::juno {

/// TAO independent systematic uncertainties from FC procedure note Section 3.6.2.
///
/// All pulls are Gaussian with mean=0, sigma=1.
/// The physical effect of each pull is scaled by the corresponding uncertainty.
struct TAOSystematics {
    // Detection efficiency: σ = 10.73%
    static constexpr double kEffSigma = 0.1073;

    // Background rate: σ = 0.91%
    static constexpr double kBkgRateSigma = 0.0091;

    // Energy scale: σ = 0.6%
    static constexpr double kEScaleSigma = 0.006;

    // Resolution parameters: σ relative to nominal
    // nominal: a=0.0258, b=0.0104, c=0.0148
    static constexpr double kResASigma = 0.1485;
    static constexpr double kResBSigma = 0.3155;
    static constexpr double kResCSigma = 0.0392;

    // NL pull count
    static constexpr int kNLPullCount = 5;

    // Total TAO-only pull count: efficiency, bkg, escale, res_a, res_b, res_c, 5 NL
    static constexpr int kTotalPullCount = 1 + 1 + 1 + 3 + kNLPullCount;
};

/// Shared reactor parameters between JUNO and TAO.
///
/// These pulls affect both JUNO and TAO predictions identically
/// for the TS plant (TAO) and all plants (JUNO).
struct SharedReactorParams {
    // TS reactor uncorrelated power: σ = 0.5%
    static constexpr double kTSRucSigma = 0.005;

    // SNF for TS plant: σ = 30%
    static constexpr double kTSSnfSigma = 0.30;

    // Non-equilibrium for TS plant: σ = 30%
    static constexpr double kTSNonEqSigma = 0.30;

    // Fission fractions: σ = 5% per isotope (all-same strategy)
    static constexpr double kFissionFractionSigma = 0.05;

    // Fission energy per isotope
    static constexpr std::array<double, 4> kFissionEnergySigma{
        0.00128,  // U235
        0.00252,  // U238
        0.00161,  // Pu239
        0.00154   // Pu241
    };

    // Total shared pull count for TS plant: RUC, SNF, NonEq, 4 FF, 4 FE
    static constexpr int kTotalPullCount = 1 + 1 + 1 + 4 + 4;
};

/// Multiplicative correction factors from TAO systematics.
///
/// These are applied as: S_corrected = S_nominal * (1 + delta)
/// where delta depends on the pull values and their uncertainties.
struct TAOSignalCorrection {
    double efficiency_factor{1.0};   // (1 + pull_eff * σ_eff)
    double background_factor{1.0};   // (1 + pull_bkg * σ_bkg)
    double escale_factor{1.0};       // (1 + pull_escale * σ_escale)

    [[nodiscard]] auto total_factor() const noexcept -> double {
        return efficiency_factor * escale_factor;
    }
};

/// Multiplicative correction from shared reactor parameters.
///
/// Applied to both JUNO and TAO predictions for TS plant.
struct SharedReactorCorrection {
    double power_factor{1.0};     // (1 + pull_ruc * σ_ruc)
    double snf_factor{1.0};       // (1 + pull_snf * σ_snf)
    double noneq_factor{1.0};     // (1 + pull_noneq * σ_noneq)
    double fission_factors[4]{1.0, 1.0, 1.0, 1.0};  // (1 + pull_ff * σ_ff)
    double fission_energy[4]{1.0, 1.0, 1.0, 1.0};   // (1 + pull_fe * σ_fe)

    [[nodiscard]] auto total_factor() const noexcept -> double {
        double f = power_factor * snf_factor * noneq_factor;
        for (int i = 0; i < 4; ++i) {
            f *= fission_factors[i] * fission_energy[i];
        }
        return f;
    }
};

/// Build TAO signal correction from pull values.
[[nodiscard]] inline auto build_tao_correction(const double* pulls, int pull_count) -> TAOSignalCorrection {
    TAOSignalCorrection c{};
    if (pulls == nullptr || pull_count < TAOSystematics::kTotalPullCount) return c;

    c.efficiency_factor = 1.0 + pulls[0] * TAOSystematics::kEffSigma;
    c.background_factor = 1.0 + pulls[1] * TAOSystematics::kBkgRateSigma;
    c.escale_factor = 1.0 + pulls[2] * TAOSystematics::kEScaleSigma;
    // NL pulls and resolution pulls are handled separately (energy-dependent)

    return c;
}

/// Build shared reactor correction from pull values.
[[nodiscard]] inline auto build_shared_correction(const double* pulls, int pull_count) -> SharedReactorCorrection {
    SharedReactorCorrection c{};
    if (pulls == nullptr || pull_count < SharedReactorParams::kTotalPullCount) return c;

    c.power_factor = 1.0 + pulls[0] * SharedReactorParams::kTSRucSigma;
    c.snf_factor = 1.0 + pulls[1] * SharedReactorParams::kTSSnfSigma;
    c.noneq_factor = 1.0 + pulls[2] * SharedReactorParams::kTSNonEqSigma;
    for (int i = 0; i < 4; ++i) {
        c.fission_factors[i] = 1.0 + pulls[3 + i] * SharedReactorParams::kFissionFractionSigma;
        c.fission_energy[i] = 1.0 + pulls[7 + i] * SharedReactorParams::kFissionEnergySigma[i];
    }

    return c;
}

/// Compute chi-square prior for TAO systematics.
[[nodiscard]] inline auto tao_pull_chi2(const double* pulls, int pull_count) -> double {
    if (pulls == nullptr || pull_count < TAOSystematics::kTotalPullCount) return 0.0;
    double chi2 = 0.0;
    for (int i = 0; i < TAOSystematics::kTotalPullCount; ++i) {
        chi2 += pulls[i] * pulls[i];
    }
    return chi2;
}

/// Compute chi-square prior for shared reactor parameters.
[[nodiscard]] inline auto shared_pull_chi2(const double* pulls, int pull_count) -> double {
    if (pulls == nullptr || pull_count < SharedReactorParams::kTotalPullCount) return 0.0;
    double chi2 = 0.0;
    for (int i = 0; i < SharedReactorParams::kTotalPullCount; ++i) {
        chi2 += pulls[i] * pulls[i];
    }
    return chi2;
}

}  // namespace jade::juno
