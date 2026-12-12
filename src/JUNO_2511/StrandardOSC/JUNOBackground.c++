#include "JUNOBackground.h++"

#include "JUNOBackgroundFileUtils.h++"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <utility>

#ifdef __cplusplus
extern "C" {
#endif
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif

#include "jade_paths.h++"

namespace jade::juno {

namespace {
constexpr int kMaxBackgroundPoints = 2048;
constexpr double kBinMatchTolerance = 5e-7;
}  // namespace

JUNOBackground::JUNOBackground(int exp_id) {
    init(exp_id);
}

JUNOBackground::JUNOBackground(std::string experiment_assets)
    : experiment_assets_{std::move(experiment_assets)} {}

auto JUNOBackground::init(int exp_id) -> int {
    n_bins_ = 0;
    for (auto& spec : spectra_) {
        spec.clear();
    }

    const int n_bins = glbGetNumberOfBins(exp_id);
    const double* bin_centers = glbGetBinCentersListPtr(exp_id);

    if (n_bins <= 0 || bin_centers == nullptr) {
        std::cerr << "[JUNOBackground] Invalid binning info for exp=" << exp_id << '\n';
        return -1;
    }

    n_bins_ = n_bins;

    for (auto& spec : spectra_) {
        spec.assign(static_cast<std::size_t>(n_bins), 0.0);
    }

    const std::array<std::string, static_cast<std::size_t>(BackgroundComponent::Count)> paths = {
        jade::paths::experiment_file(experiment_assets_, "flux/Geonu_Bkg_251114593.dat").string(),
        jade::paths::experiment_file(experiment_assets_, "flux/WorldRea_Bkg_251114593.dat").string(),
        jade::paths::experiment_file(experiment_assets_, "flux/Bipo_Bkg_251114593.dat").string(),
        jade::paths::experiment_file(experiment_assets_, "flux/OtherBkg_Bkg_251114593.dat").string(),
        jade::paths::experiment_file(experiment_assets_, "flux/Li9-He8_Bkg_251114593.dat").string(),
    };

    std::vector<double> energies;
    std::vector<double> values;

    for (int comp = 0; comp < static_cast<int>(BackgroundComponent::Count); ++comp) {
        energies.clear();
        values.clear();

        if (jade::juno::load_flux_col5(paths[comp],
                                       kMaxBackgroundPoints,
                                       1.0,
                                       energies,
                                       values) != 0) {
            std::cerr << "[JUNOBackground] Failed to load: " << paths[comp] << '\n';
            n_bins_ = 0;
            return -1;
        }

        map_spectrum_to_bins(bin_centers, n_bins, energies, values, spectra_[comp].data());
    }

    shape_errors_ = BackgroundShapeErrors{};
    shape_errors_.geo = 0.05;
    shape_errors_.worldrea = 0.05;
    shape_errors_.bipo = 0.05;
    shape_errors_.other = 0.95;
    shape_errors_.li9he8 = 0.20;

    return 0;
}

auto JUNOBackground::component(BackgroundComponent comp) const noexcept -> const double* {
    const auto idx = static_cast<int>(comp);
    if (idx < 0 || idx >= static_cast<int>(BackgroundComponent::Count)) {
        return nullptr;
    }
    return spectra_[idx].data();
}

void JUNOBackground::map_spectrum_to_bins(const double* bin_centers,
                                          int n_bins,
                                          const std::vector<double>& energies,
                                          const std::vector<double>& values,
                                          double* out_binned) {
    std::fill(out_binned, out_binned + n_bins, 0.0);

    for (int i = 0; i < n_bins; ++i) {
        const int n_pts = static_cast<int>(energies.size());
        for (int j = 0; j < n_pts; ++j) {
            if (std::fabs(bin_centers[i] - energies[j]) < kBinMatchTolerance) {
                out_binned[i] = values[j];
                break;
            }
        }
    }
}

}  // namespace jade::juno
