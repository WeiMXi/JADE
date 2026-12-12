#include "TAOJointAnalysis.h++"

#include <numeric>
#include <stdexcept>

namespace jade::juno {

TAOJointAnalysis::TAOJointAnalysis(TAOChiSquareOptions2026 options)
    : tao_chi_{std::move(options)} {}

auto TAOJointAnalysis::bump_correction(const double* bin_centers_gev,
                                        int n_bins,
                                        const BumpModel& bump) const -> std::vector<double> {
    if (bin_centers_gev == nullptr || n_bins <= 0) {
        throw std::invalid_argument("invalid GLoBES bin centers for bump correction");
    }
    auto correction = std::vector<double>(static_cast<std::size_t>(n_bins), 1.0);
    for (int i = 0; i < n_bins; ++i) {
        const double energy_mev = 1000.0 * bin_centers_gev[i];
        const double delta = energy_mev - bump.center;
        correction[static_cast<std::size_t>(i)] =
            1.0 + bump.amplitude * std::exp(-delta * delta / (2.0 * bump.sigma * bump.sigma));
    }
    return correction;
}

auto TAOJointAnalysis::evaluate_tao_with_bump(
    const std::vector<double>& tao_correction,
    const std::vector<double>& tao_total_rates,
    const double* tao_bin_centers_gev,
    const double* tao_bin_widths_gev,
    int tao_n_bins,
    double efficiency,
    const TAOSignalCorrection& tao_corr,
    const SharedReactorCorrection& shared_corr) const -> double {
    // Apply bump correction, shared reactor, and TAO systematics to GLoBES rates
    const double shared_factor = shared_corr.total_factor();
    const double tao_factor = tao_corr.total_factor();

    auto corrected_rates = std::vector<double>(static_cast<std::size_t>(tao_n_bins), 0.0);
    for (int i = 0; i < tao_n_bins; ++i) {
        corrected_rates[static_cast<std::size_t>(i)] =
            tao_total_rates[static_cast<std::size_t>(i)]
            * tao_correction[static_cast<std::size_t>(i)]
            * shared_factor
            * tao_factor;
    }

    // Evaluate TAO chi-square with corrected signal
    double chi2_signal = tao_chi_.evaluate_globes_signal(
        corrected_rates.data(),
        tao_bin_centers_gev,
        tao_bin_widths_gev,
        tao_n_bins,
        efficiency);

    // Add background rate pull prior
    const double bkg_prior = tao_corr.background_factor != 1.0
        ? (tao_corr.background_factor - 1.0) * (tao_corr.background_factor - 1.0)
            / (TAOSystematics::kBkgRateSigma * TAOSystematics::kBkgRateSigma)
        : 0.0;

    return chi2_signal + bkg_prior;
}

auto TAOJointAnalysis::evaluate_joint_point(glb_params test_values,
                                            glb_params minimum,
                                            const BumpModel& bump_model) const
    -> std::array<double, 4> {
    // Set oscillation parameters and compute GLoBES rates once
    glbSetOscillationParameters(test_values);
    glbSetRates();

    // Get TAO GLoBES rates (experiment 2)
    const int tao_n_bins = glbGetNumberOfBins(2);
    const double* tao_centers = glbGetBinCentersListPtr(2);
    const double* tao_widths = glbGetBinSizeListPtr(2);
    const double* tao_signal = glbGetSignalRatePtr(2, 0);

    if (tao_n_bins <= 0 || tao_centers == nullptr || tao_widths == nullptr || tao_signal == nullptr) {
        return {1.0e12, 1.0e12, 1.0e12, 0.0};
    }

    // Compute total TAO rates per bin
    auto tao_total = std::vector<double>(static_cast<std::size_t>(tao_n_bins), 0.0);
    for (int i = 0; i < tao_n_bins; ++i) {
        tao_total[static_cast<std::size_t>(i)] = tao_signal[i];
    }

    // Compute bump correction at GLoBES energies
    const auto correction = bump_correction(tao_centers, tao_n_bins, bump_model);

    // Scan over bump amplitude and efficiency pull to find best-fit
    constexpr int kBumpSteps = 21;
    constexpr double kBumpMin = -0.10;
    constexpr double kBumpMax = 0.25;

    constexpr int kEffSteps = 21;
    constexpr double kEffPullMin = -3.0;
    constexpr double kEffPullMax = 3.0;

    // Default: no shared reactor correction
    const SharedReactorCorrection shared_corr{};

    double best_chi2_tao = 1.0e12;
    double best_ab = 0.0;

    for (int eff_step = 0; eff_step < kEffSteps; ++eff_step) {
        const double eff_pull = kEffPullMin
            + static_cast<double>(eff_step) * (kEffPullMax - kEffPullMin) / (kEffSteps - 1);

        TAOSignalCorrection tao_corr{};
        tao_corr.efficiency_factor = 1.0 + eff_pull * TAOSystematics::kEffSigma;

        const double eff_prior = eff_pull * eff_pull;

        for (int step = 0; step < kBumpSteps; ++step) {
            const double ab = kBumpMin
                + static_cast<double>(step) * (kBumpMax - kBumpMin) / (kBumpSteps - 1);

            auto scaled_correction = correction;
            if (bump_model.amplitude != 0.0) {
                const double scale = ab / bump_model.amplitude;
                for (auto& c : scaled_correction) {
                    c = 1.0 + (c - 1.0) * scale;
                }
            } else {
                auto fresh_bump = bump_model;
                fresh_bump.amplitude = ab;
                scaled_correction = bump_correction(tao_centers, tao_n_bins, fresh_bump);
            }

            const double chi2_tao = evaluate_tao_with_bump(
                scaled_correction, tao_total, tao_centers, tao_widths, tao_n_bins, 0.466,
                tao_corr, shared_corr);

            const double chi2_total = chi2_tao + eff_prior;
            if (chi2_total < best_chi2_tao) {
                best_chi2_tao = chi2_total;
                best_ab = ab;
            }
        }
    }

    // Compute JUNO chi-square (GLoBES exp 0)
    const double chi2_juno = glbChiNP(test_values, minimum, 0);

    return {chi2_juno, best_chi2_tao, chi2_juno + best_chi2_tao, best_ab};
}

}  // namespace jade::juno
