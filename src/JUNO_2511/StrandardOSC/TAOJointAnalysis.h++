#pragma once

#include "TAOChiSquare2026.h++"
#include "TAOSystematics.h++"

#include <algorithm>
#include <cmath>
#include <vector>

namespace jade::juno {

/// Parameters for the 5 MeV bump model:
/// S(E) = S0(E) * [1 + A_b * exp(-(E - E_b)^2 / (2 * sigma_b^2))]
struct BumpModel {
    double amplitude{0.08};  // A_b, benchmark from TAO paper
    double center{5.0};      // E_b in MeV
    double sigma{0.5};       // sigma_b in MeV
};

/// Combined TAO + JUNO analysis with shared 5 MeV bump parameter.
///
/// The bump modifies the neutrino flux at the source level:
/// Phi(E) = Phi0(E) * [1 + A_b * exp(-(E - 5.0)^2 / 0.5)]
///
/// This correction is applied to GLoBES signal rates at the true
/// neutrino energy level, before the response matrix convolution.
/// Both JUNO and TAO predictions share the same bump amplitude.
class TAOJointAnalysis {
public:
    explicit TAOJointAnalysis(TAOChiSquareOptions2026 options);

    [[nodiscard]] auto bins() const noexcept -> int { return tao_chi_.bins(); }
    [[nodiscard]] auto tao_chi() const noexcept -> const TAOChiSquare2026& { return tao_chi_; }

    /// Compute bump correction factors at GLoBES bin center energies.
    [[nodiscard]] auto bump_correction(const double* bin_centers_gev,
                                       int n_bins,
                                       const BumpModel& bump) const -> std::vector<double>;

    /// Evaluate joint chi-square at one (dm21, sin2theta12) scan point,
    /// profiling over the bump amplitude and TAO systematics.
    ///
    /// Shared reactor parameters affect both JUNO and TAO predictions.
    /// TAO independent parameters affect only TAO.
    ///
    /// @param test_values  GLoBES oscillation parameters to evaluate.
    /// @param minimum      GLoBES minimum buffer for profiling.
    /// @param bump_model   Bump model (center and sigma fixed, amplitude scanned).
    /// @return {chi2_juno_best, chi2_tao_best, chi2_joint_best, best_A_b}
    [[nodiscard]] auto evaluate_joint_point(glb_params test_values,
                                            glb_params minimum,
                                            const BumpModel& bump_model) const
        -> std::array<double, 4>;

    /// Get the TAO data edges in MeV for binning alignment.
    [[nodiscard]] auto tao_data_edges_mev() const -> const std::vector<double>& {
        return tao_chi_.data_edges_mev();
    }

private:
    TAOChiSquare2026 tao_chi_;
    BumpModel default_bump_{};

    /// Compute TAO chi-square with bump correction and systematics.
    [[nodiscard]] auto evaluate_tao_with_bump(const std::vector<double>& tao_correction,
                                              const std::vector<double>& tao_total_rates,
                                              const double* tao_bin_centers_gev,
                                              const double* tao_bin_widths_gev,
                                              int tao_n_bins,
                                              double efficiency,
                                              const TAOSignalCorrection& tao_corr,
                                              const SharedReactorCorrection& shared_corr) const -> double;
};

}  // namespace jade::juno
