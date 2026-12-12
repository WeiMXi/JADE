#include "JUNOChiSquare.h++"
#include "JUNOBackground.h++"
#include "JUNOChiSquareUtils.h++"
#include "JUNOEnergyShift.h++"

#ifdef __cplusplus
extern "C" {
#endif
#include <glb_rate_engine.h>
#include <glb_sys.h>
#ifdef __cplusplus
}
#endif

#include <array>
#include <cmath>

namespace jade::juno {

namespace {

constexpr double kLargeChi2Penalty = 1e12;
constexpr double kMinimumTheoryRate = 1e-6;

}  // namespace

// =========================================================================
// Per-bin CNP chi-squared decomposition.
// =========================================================================

auto compute_cnp_chi2_bins(const double* signal_rates,
                           const double* data_rates,
                           const double* bin_sizes,
                           int n_bins, int ew_low, int ew_high,
                           const JUNOBackground& bg,
                           double bg_scale,
                           double pull_norm,
                           const std::array<double, 5>& bg_pulls,
                           bool include_worldrea_background,
                           bool enable_shape_errors) -> std::vector<CNPBinResult> {
    using C = BackgroundComponent;

    std::vector<CNPBinResult> results;
    results.reserve(ew_high - ew_low + 1);

    const auto& shape_err = bg.shape_errors();

    for (int i = ew_low; i <= ew_high; ++i) {
        CNPBinResult bin;

        const double bw_mev =
            (bin_sizes != nullptr && bin_sizes[i] > 0.0)
                ? bin_sizes[i] * 1000.0
                : 1.0;

        bin.theory_signal = signal_rates[i] * (1.0 + pull_norm);

        bin.theory_geo =
            bg_scale * bg.component(C::Geo)[i] * bw_mev * (1.0 + bg_pulls[static_cast<int>(C::Geo)]);
        bin.theory_worldrea = include_worldrea_background
            ? bg_scale * bg.component(C::WorldRea)[i] * bw_mev * (1.0 + bg_pulls[static_cast<int>(C::WorldRea)])
            : 0.0;
        bin.theory_bipo =
            bg_scale * bg.component(C::Bipo)[i] * bw_mev * (1.0 + bg_pulls[static_cast<int>(C::Bipo)]);
        bin.theory_other =
            bg_scale * bg.component(C::Other)[i] * bw_mev * (1.0 + bg_pulls[static_cast<int>(C::Other)]);
        bin.theory_li9 =
            bg_scale * bg.component(C::Li9He8)[i] * bw_mev * (1.0 + bg_pulls[static_cast<int>(C::Li9He8)]);

        bin.theory_total = bin.theory_signal
                         + bin.theory_geo
                         + bin.theory_worldrea
                         + bin.theory_bipo
                         + bin.theory_other
                         + bin.theory_li9;
        bin.theory_total = std::max(bin.theory_total, kMinimumTheoryRate);

        const double measured = data_rates[i];
        const double theory = bin.theory_total;
        bin.v_stat = jade::juno::cnp_variance(measured, theory);

        if (enable_shape_errors) {
            bin.v_shape =
                std::pow(bin.theory_geo * shape_err.geo, 2.0) +
                std::pow(bin.theory_worldrea * shape_err.worldrea, 2.0) +
                std::pow(bin.theory_bipo * shape_err.bipo, 2.0) +
                std::pow(bin.theory_other * shape_err.other, 2.0) +
                std::pow(bin.theory_li9 * shape_err.li9he8, 2.0);
        }

        const double v_total = bin.v_stat + bin.v_shape;
        if (v_total > 0.0) {
            const double diff = measured - theory;
            bin.chi2 = (diff * diff) / v_total;
        }

        results.push_back(bin);
    }

    return results;
}

}  // namespace jade::juno

// =========================================================================
// GLoBES C callback.
// =========================================================================

double chiJUNO_CNP_WithBkg(int exp, int rule, int np, double* x,
                           double* errors, void* user_data) {
    using jade::juno::BackgroundComponent;
    using jade::juno::JUNOChiContext;
    using jade::juno::JUNOBackground;

    const auto* context = static_cast<JUNOChiContext*>(user_data);
    auto* bg = context != nullptr ? context->background : nullptr;
    if (bg == nullptr || !(*bg) || bg->num_bins() <= 0) {
        return jade::juno::kLargeChi2Penalty;
    }

    const double bg_scale = context != nullptr ? context->exposure_scale : 1.0;

    // Avoid double counting because GLoBES invokes the callback once per experiment.
    if (exp != 0) {
        return 0.0;
    }

    const int n_bins = bg->num_bins();

    // Active energy window.
    int ew_low = 0;
    int ew_high = 0;
    glbGetEnergyWindowBins(0, rule, &ew_low, &ew_high);

    // GLoBES rate buffers.
    const auto* signal_fit_rates_1 = glbGetSignalFitRatePtr(0, rule);
    const auto* signal_fit_rates_2 =
        (context != nullptr && context->include_secondary_signal)
            ? glbGetSignalFitRatePtr(1, rule)
            : nullptr;
    const auto* data_rates =
        (context != nullptr && static_cast<int>(context->asimov_data.size()) >= n_bins)
            ? context->asimov_data.data()
            : glbGetRuleRatePtr(0, rule);
    const auto* bin_sizes = glbGetBinSizeListPtr(0);
    const auto* bin_centers = glbGetBinCentersListPtr(0);

    if (signal_fit_rates_1 == nullptr || data_rates == nullptr || bin_sizes == nullptr || bin_centers == nullptr) {
        return jade::juno::kLargeChi2Penalty;
    }

    const double pull_norm = jade::juno::pull_value(x, np, 0);
    const double pull_geo = jade::juno::pull_value(x, np, 1);
    const double pull_worldrea = jade::juno::pull_value(x, np, 2);
    const double pull_bipo = jade::juno::pull_value(x, np, 3);
    const double pull_other = jade::juno::pull_value(x, np, 4);
    const double pull_li9 = jade::juno::pull_value(x, np, 5);
    const double pull_escale = jade::juno::pull_value(x, np, 6);

    auto signal_raw = std::vector<double>(static_cast<std::size_t>(n_bins), 0.0);
    auto signal_shifted = std::vector<double>(static_cast<std::size_t>(n_bins), 0.0);

    for (int i = 0; i < n_bins; ++i) {
        signal_raw[static_cast<std::size_t>(i)] = signal_fit_rates_1[i];
        if (signal_fit_rates_2 != nullptr) {
            signal_raw[static_cast<std::size_t>(i)] += signal_fit_rates_2[i];
        }
    }

    const double* signal_to_use = signal_raw.data();
    if (std::fabs(pull_escale) > 1e-7) {
        jade::juno::apply_energy_shift(signal_raw.data(),
                                       signal_shifted.data(),
                                       n_bins, bin_centers, bin_sizes,
                                       pull_escale);
        signal_to_use = signal_shifted.data();
    }

    const auto results = jade::juno::compute_cnp_chi2_bins(
        signal_to_use, data_rates, bin_sizes,
        n_bins, ew_low, ew_high,
        *bg, bg_scale, pull_norm,
        {pull_geo, pull_worldrea, pull_bipo, pull_other, pull_li9},
        !(context != nullptr && context->use_secondary_signal_as_worldrea),
        /*enable_shape_errors=*/true);

    double chi2_total = 0.0;
    for (const auto& r : results) {
        chi2_total += r.chi2;
    }

    for (int p = 0; p < np; ++p) {
        if (errors != nullptr && errors[p] > 0.0) {
            const double pull = x[p] / errors[p];
            chi2_total += pull * pull;
        }
    }

    return chi2_total;
}
