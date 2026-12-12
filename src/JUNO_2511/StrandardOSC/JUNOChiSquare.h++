#pragma once

#include "JUNOBackground.h++"

#include <array>
#include <vector>

namespace jade::juno {

struct JUNOChiContext {
    JUNOBackground* background{nullptr};
    double exposure_scale{1.0};
    std::vector<double> asimov_data{};
    bool include_secondary_signal{true};
    bool use_secondary_signal_as_worldrea{false};
};

// =========================================================================
// Per-bin CNP chi-squared decomposition.
// =========================================================================

/// Per-bin CNP chi-squared decomposition result.
struct CNPBinResult {
    double theory_signal{0.0};   ///< Signal event count after normalization pulls.
    double theory_geo{0.0};      ///< Geo-neutrino background count.
    double theory_worldrea{0.0}; ///< World-reactor background count.
    double theory_bipo{0.0};     ///< BiPo background count.
    double theory_other{0.0};    ///< Other background count.
    double theory_li9{0.0};      ///< Li9/He8 background count.
    double theory_total{0.0};    ///< Total predicted event count.

    double v_stat{0.0};  ///< Statistical variance from the CNP prescription.
    double v_shape{0.0}; ///< Variance from background shape uncertainties.
    double chi2{0.0};    ///< Chi-squared contribution for this bin.
};

/// Compute the per-bin CNP chi-squared decomposition.
///
/// @param signal_rates Signal spectrum in events per bin after energy-scale shifting.
/// @param data_rates GLoBES rule rates $M_i$.
/// @param bin_sizes GLoBES bin widths in GeV.
/// @param n_bins Total number of bins.
/// @param ew_low Lower bound of the active energy window.
/// @param ew_high Upper bound of the active energy window.
/// @param bg JUNO background spectra.
/// @param pull_norm Signal normalization pull.
/// @param bg_pulls Background pulls ordered as [geo, worldrea, bipo, other, li9].
/// @param enable_shape_errors Whether to include shape-uncertainty terms.
/// @return One entry per bin in the active energy window.
[[nodiscard]] auto compute_cnp_chi2_bins(const double* signal_rates,
                                         const double* data_rates,
                                         const double* bin_sizes,
                                         int n_bins,
                                         int ew_low,
                                         int ew_high,
                                         const JUNOBackground& bg,
                                         double bg_scale,
                                         double pull_norm,
                                         const std::array<double, 5>& bg_pulls,
                                         bool include_worldrea_background,
                                         bool enable_shape_errors) -> std::vector<CNPBinResult>;

}  // namespace jade::juno

// =========================================================================
// GLoBES C callback
// =========================================================================

/// JUNO CNP chi-squared with custom backgrounds
///
/// GLoBES callback parameters:
/// - exp, rule: experiment and rule indices.
/// - np: number of pull parameters (7).
/// - x: pull values [norm, geo, worldrea, bipo, other, li9he8, escale].
/// - errors: prior uncertainties for the pull parameters.
/// - user_data: pointer to `jade::juno::JUNOChiContext`.
///
/// @note This function must keep C linkage so that GLoBES can call it directly.
double chiJUNO_CNP_WithBkg(int exp, int rule, int np, double* x,
                           double* errors, void* user_data);
