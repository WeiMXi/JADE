#pragma once

#include <array>
#include <string>
#include <vector>

namespace jade::juno {

/// Identifiers for individual background components.
enum class BackgroundComponent : int {
    Geo = 0,
    WorldRea,
    Bipo,
    Other,
    Li9He8,
    Count  ///< Sentinel value storing the component count.
};

/// Shape uncertainties for each background component.
struct BackgroundShapeErrors {
    double geo{0.05};
    double worldrea{0.05};
    double bipo{0.05};
    double other{0.95};
    double li9he8{0.20};
};

/// Background spectra used by the JUNO detector model.
///
/// The object owns the loaded spectra and maps them onto the experiment bins.
/// Move operations are enabled and copy operations are disabled.
class JUNOBackground {
public:
    /// Create an empty background object.
    JUNOBackground() = default;

    /// Construct and initialize the background for a specific experiment.
    explicit JUNOBackground(int exp_id);

    /// Select the experiment-assets directory used by subsequent init calls.
    explicit JUNOBackground(std::string experiment_assets);

    ~JUNOBackground() = default;

    // Move-only type.
    JUNOBackground(JUNOBackground&&) noexcept = default;
    JUNOBackground& operator=(JUNOBackground&&) noexcept = default;

    // Non-copyable.
    JUNOBackground(const JUNOBackground&) = delete;
    JUNOBackground& operator=(const JUNOBackground&) = delete;

    /// Initialize from an experiment index. Re-initialization reloads all spectra.
    /// @return 0 on success, -1 on failure.
    auto init(int exp_id) -> int;

    /// Number of mapped bins.
    [[nodiscard]] auto num_bins() const noexcept -> int { return n_bins_; }

    /// Whether initialization completed successfully.
    [[nodiscard]] explicit operator bool() const noexcept { return n_bins_ > 0; }

    /// Return the raw component spectrum in events/MeV.
    [[nodiscard]] auto component(BackgroundComponent comp) const noexcept -> const double*;

    /// Return configured shape uncertainties.
    [[nodiscard]] auto shape_errors() const noexcept -> const BackgroundShapeErrors& {
        return shape_errors_;
    }

private:
    /// Map a continuous spectrum onto discrete bin centers.
    static void map_spectrum_to_bins(const double* bin_centers,
                                     int n_bins,
                                     const std::vector<double>& energies,
                                     const std::vector<double>& values,
                                     double* out_binned);

    int n_bins_{0};
    std::string experiment_assets_{"JUNO_2511"};
    std::array<std::vector<double>, static_cast<int>(BackgroundComponent::Count)> spectra_;
    BackgroundShapeErrors shape_errors_{};
};

}  // namespace jade::juno
