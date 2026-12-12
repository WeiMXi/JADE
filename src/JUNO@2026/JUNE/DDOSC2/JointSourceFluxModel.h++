#pragma once

#include <TMatrixD.h>

#include <array>
#include <vector>

namespace jade::juno::joint {

struct SourceFluxOptions {
    bool model{true};
    bool isotope_envelope{false};
    double constant_sigma{0.05};
    double scale{1.0};
    double min_mev{1.8};
    double max_mev{13.0};
    double width_mev{0.04};
    double reference_width_mev{0.04};
    double tail_start_mev{8.0};
    double tail_sigma{0.50};
};

struct SourceFluxGrid {
    std::vector<double> edges_mev;
    std::vector<double> sigmas;

    [[nodiscard]] auto bins() const -> int;
    // Half-open bins [lower, upper); returns -1 outside the grid or for NaN/Inf.
    [[nodiscard]] auto bin(double energy_mev) const -> int;
};

// Uniform grid over the requested range, with no inactive-column pruning.
// The bin count is rounded up; the actual uniform width determines the prior.
// Rule 0 isotope channels must be JUNO {Pu239, Pu241, U235, U238} and
// TAO {U235, U238, Pu239, Pu241}; coefficients are read by rule position.
// Priors use unoscillated source fluxes only, never fitted event spectra.
[[nodiscard]] auto make_source_flux_grid(const SourceFluxOptions& options,
                                         int juno_exp, int tao_exp) -> SourceFluxGrid;

struct SourceSpectrum {
    std::vector<double> baseline;
    TMatrixD design;
};

// Current fitted reactor counts, excluding additive pre/post backgrounds.
// baseline includes all native true-energy points, including those outside
// the source grid. design is reconstructed bins x source bins, with columns
// corresponding to fractional source perturbations (not sigma-scaled pulls).
// Requires the caller to have updated GLoBES fitted rates before this call.
[[nodiscard]] auto build_globes_source_spectrum(int experiment, int rule,
                                               const SourceFluxGrid& grid) -> SourceSpectrum;

// Current fitted, coefficient-weighted GLB_PRE signal, minus pre-backgrounds.
// Counts already include native widths and pre-efficiencies.
[[nodiscard]] auto read_globes_pre_signal(int exp, int rule) -> std::vector<double>;

// True-energy sampling grids in MeV, not reconstructed/data/window grids.
// Reject inconsistent native sampling grids across an experiment's channels.
[[nodiscard]] auto sampling_edges_mev(int exp) -> std::vector<double>;
[[nodiscard]] auto sampling_centers_mev(int exp) -> std::vector<double>;

// Returns [source column][native sampling point], masking counts by center.
// Out-of-grid points contribute to no column; no extra width is applied.
[[nodiscard]] auto source_columns(const std::vector<double>& pre,
                                  const std::vector<double>& centers,
                                  const SourceFluxGrid& grid)
    -> std::vector<std::vector<double>>;

}  // namespace jade::juno::joint
