#pragma once

#ifdef __cplusplus
extern "C" {
#endif
#include <glb_smear.h>
#ifdef __cplusplus
}
#endif

#include <array>
#include <functional>

namespace jade::juno {

using ReconstructedEnergyFunction = std::function<double(double)>;

// =========================================================================
// Detector modes
// =========================================================================

/// Detector smearing mode.
enum class SmearMode {
    Ideal,      ///< Ideal detector with perfect resolution and no non-linearity.
    Realistic   ///< Realistic detector with finite resolution and LS non-linearity.
};

// =========================================================================
// Detector resolution parameters
// =========================================================================

/// Energy-resolution parameters: $\sigma / E = \sqrt{(a/\sqrt{E})^2 + b^2 + (c/E)^2}$.
struct DetectorResolution {
    double a{0.0};  ///< Stochastic term coefficient [$\sqrt{\mathrm{GeV}}$].
    double b{0.0};  ///< Constant term.
    double c{0.0};  ///< Noise term [GeV].
};

/// Configuration for building a smear matrix.
struct SmearConfig {
    SmearMode mode{SmearMode::Realistic};
    DetectorResolution resolution{};
    double energy_scale_relative{0.0};  ///< Relative energy-scale shift.
    double energy_shift{0.0};  ///< Energy-scale shift [GeV].
};

// =========================================================================
// LS non-linearity configuration
// =========================================================================

/// Liquid-scintillator non-linearity configuration using a polynomial fit.
///
/// Outside $[\texttt{clamp\_min\_MeV}, \texttt{clamp\_max\_MeV}]$, the response becomes linear.
struct LSNonlinearityConfig {
    /// Polynomial coefficients, where index 0 is the constant term.
    std::array<double, 7> coeffs{};
    /// IBD reaction threshold [MeV].
    double ibd_threshold_MeV{0.784};
    /// Lower bound of the polynomial validity range [MeV].
    double clamp_min_MeV{1.0};
    /// Upper bound of the polynomial validity range [MeV].
    double clamp_max_MeV{12.0};
};

// =========================================================================
// Detector response helpers
// =========================================================================

/// Compute the visible energy from IBD kinematics and LS non-linearity.
auto juno_e_vis_gev(double e_nu_gev,
                    const LSNonlinearityConfig& ls_cfg) -> double;

/// Compute the energy-resolution sigma in GeV.
auto juno_sigma(double e_vis_gev, const DetectorResolution& res) -> double;

// =========================================================================
// Probability density functions
// =========================================================================

/// Realistic detector response with Gaussian smearing.
auto calc_probability_realistic(int i, int j,
                                const glb_smear* data,
                                const SmearConfig& config,
                                const ReconstructedEnergyFunction& reconstructed_energy_gev) -> double;

/// Realistic detector response with Gaussian smearing and polynomial LS non-linearity.
auto calc_probability_realistic(int i, int j,
                                const glb_smear* data,
                                const SmearConfig& config,
                                const LSNonlinearityConfig& ls_cfg) -> double;

/// Ideal detector response from uniform interval overlap.
auto calc_probability_ideal(int i, int j,
                            const glb_smear* data) -> double;

// =========================================================================
// Smear matrix construction
// =========================================================================

/// Build a detector smear matrix directly in the GLoBES internal structures.
void create_smear_matrix(int exp, int channel,
                         const SmearConfig& config,
                         const ReconstructedEnergyFunction& reconstructed_energy_gev,
                         bool reuse_storage = false);

/// Build a detector smear matrix directly in the GLoBES internal structures.
void create_smear_matrix(int exp, int channel,
                         const SmearConfig& config,
                         const LSNonlinearityConfig& ls_cfg,
                         bool reuse_storage = false);

}  // namespace jade::juno
