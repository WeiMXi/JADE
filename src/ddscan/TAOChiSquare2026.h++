#pragma once

#include <array>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <globes/globes.h>

namespace jade::juno {

struct TAOChiSquareOptions2026 {
    std::filesystem::path input_file{};
    double background_scale{1.0};
    std::filesystem::path leakage_input_file{};
    std::filesystem::path nl_input_file{};
    double unsupported_input_loss_threshold{1.0e-3};
    std::optional<double> energy_scale_relative_uncertainty{};
};

struct TAOLeakageDiagnostics2026 {
    std::filesystem::path source_file{};
    bool probability_kernel{false};
    std::string schema{};
    std::string selection_stage{};
    std::string normalization_semantics{};
    // Selected W/D is conditional on PassAll, not an acceptance probability.
    // A caller's scalar total efficiency is applied once, outside this kernel.
    bool selection_conditioned_ansatz{false};
    bool denominator_sumw2_independently_checked{false};
    double unsupported_input_loss_threshold{1.0e-3};
    // Rows include X underflow and overflow; values are diagnostics, not rates.
    std::vector<double> denominator_sumw{};
    std::vector<double> denominator_sumw2{};
    std::vector<double> effective_events{};
    std::vector<double> ordinary_retained{};
    std::vector<double> y_underflow{};
    std::vector<double> y_overflow{};
    // Variance of the ordinary-Y weighted ratio, including denominator covariance.
    std::vector<double> ordinary_ratio_variance{};
};

struct TAOResponseLossLedger2026 {
    double input_counts{0.0};
    double ibd_input_out_of_axis{0.0};
    double ibd_mapping_loss{0.0};
    double leakage_x_out_of_axis{0.0};
    double zero_denominator{0.0};
    double y_underflow{0.0};
    double y_overflow{0.0};
    double nonlinearity_loss{0.0};
    double resolution_loss{0.0};
    double window_loss{0.0};
    double retained_counts{0.0};
    double unsupported_input_fraction{0.0};
    double closure_residual{0.0};
    bool unsupported_input_exceeds_threshold{false};
    std::vector<double> unsupported_input_counts_by_bin{};
};

struct TAOResponseMatrix2026 {
    int input_bins{0};
    int output_bins{0};
    std::vector<double> input_edges_mev{};
    std::vector<double> output_edges_mev{};
    std::vector<double> values{};
    // Populated for prepared probability kernels. O(input_bins) validation on
    // each fold, including signed source columns (absolute-count weighting).
    std::vector<double> unsupported_input_probabilities{};
    double unsupported_input_loss_threshold{1.0};

    [[nodiscard]] auto fold(const std::vector<double>& input_counts,
                             double matrix_normalization) const -> std::vector<double>;

    [[nodiscard]] auto fold_row_normalized(const std::vector<double>& input_counts) const
        -> std::vector<double>;

    // Each column is an independent input-count vector, not an input-major table.
    [[nodiscard]] auto fold_columns(const std::vector<std::vector<double>>& columns,
                                     double matrix_normalization = 1.0) const
        -> std::vector<std::vector<double>>;
};

// Deterministic Eprompt=Enu-0.784 approximation (no recoil/angular).
// Flat source bins; physical IBD threshold is supplied upstream by the cross
// section, not reapplied to event counts here. Prompt-axis losses are retained
// (never row-renormalized). Native axes remain 5 keV:
// Enu [1.5,15] MeV, Eprompt [0.8,12] MeV.
[[nodiscard]] auto make_tao_fixed_shift_matrix_2026() -> TAOResponseMatrix2026;

struct TAODetectorResponsePulls2026 {
    double energy_scale{0.0};
    double resolution_a{0.0};
    double resolution_b{0.0};
    double resolution_c{0.0};
    std::array<double, 5> nonlinearity{};
};

class TAOChiSquare2026 {
public:
    explicit TAOChiSquare2026(TAOChiSquareOptions2026 options);

    [[nodiscard]] auto efficiency() const noexcept -> double { return efficiency_; }
    [[nodiscard]] auto efficiency_sigma() const noexcept -> double { return efficiency_sigma_; }
    [[nodiscard]] auto background_rate_sigma() const noexcept -> double { return background_rate_sigma_; }
    [[nodiscard]] auto energy_scale_relative_uncertainty() const noexcept -> double { return energy_scale_error_; }

    [[nodiscard]] auto bins() const noexcept -> int { return n_bins_; }
    [[nodiscard]] auto on_days() const noexcept -> double { return on_days_; }
    [[nodiscard]] auto off_days() const noexcept -> double { return off_days_; }
    [[nodiscard]] auto data_counts() const noexcept -> const std::vector<double>& { return data_counts_; }
    [[nodiscard]] auto data_edges_mev() const noexcept -> const std::vector<double>& {
        return data_edges_mev_;
    }
    [[nodiscard]] auto background_counts() const noexcept -> const std::vector<double>& {
        return background_counts_;
    }
    [[nodiscard]] auto background_stat_variance() const noexcept -> const std::vector<double>& {
        return background_stat_variance_;
    }

    // signal_counts must be reconstructed-energy counts/bin on the TAO 2026 binning.
    [[nodiscard]] auto evaluate(const std::vector<double>& signal_counts) const -> double;

    [[nodiscard]] auto load_response_matrix() const -> TAOResponseMatrix2026;

    // Compatibility entry point for the leakage-only chain:
    // GLoBES true-energy counts -> fixed Eprompt=Enu-0.784 -> 2026 leakage.
    [[nodiscard]] auto fold_leakage_response(const std::vector<double>& input_counts,
                                             const std::vector<double>& input_edges_mev) const
        -> std::vector<double>;

    // TAO chain with fixed-shift IBD approximation (no recoil/angular):
    // GLoBES true-energy counts -> Eprompt=Enu-0.784 -> Leakage -> NL -> Smear
    [[nodiscard]] auto fold_full_response(const std::vector<double>& input_counts,
                                          const std::vector<double>& input_edges_mev) const
        -> std::vector<double>;

    [[nodiscard]] auto fold_full_response(
        const std::vector<double>& input_counts,
        const std::vector<double>& input_edges_mev,
        const TAODetectorResponsePulls2026& pulls) const -> std::vector<double>;

    // Native true-energy input -> reconstructed leakage output axis, including
    // IBD, flow-aware W/D leakage, pulled NL and
    // the pulled +/-6 sigma smearing. Immutable instance-scoped cache identity
    // includes the leakage source and its normalization semantics.
    // Apply with fold(counts, 1.0); no subsequent row normalization is intended.
    // The fixed native-basis operator is cached by exact input edges. Like a
    // GLoBES experiment, this instance must not be mutated concurrently.
    [[nodiscard]] auto prepare_full_response(
        const std::vector<double>& input_edges_mev,
        const TAODetectorResponsePulls2026& pulls) const -> TAOResponseMatrix2026;

    [[nodiscard]] auto evaluate_globes_signal(const double* rates,
                                              const double* centers_gev,
                                              const double* widths_gev,
                                              int n_bins,
                                              double efficiency) const -> double;

    [[nodiscard]] const std::vector<double>& raw_covariance() const noexcept { return covariance_; }
    [[nodiscard]] auto leakage_diagnostics() const noexcept
        -> const TAOLeakageDiagnostics2026& { return leakage_diagnostics_; }
    // Diagnostic-only: returns a ledger even if the configured gate is exceeded.
    // Counts must be finite and nonnegative. Includes the final data-axis window.
    [[nodiscard]] auto response_loss_ledger(
        const std::vector<double>& input_counts,
        const std::vector<double>& input_edges_mev,
        const TAODetectorResponsePulls2026& pulls = {}) const -> TAOResponseLossLedger2026;
    [[nodiscard]] auto fold_full_response(
        const std::vector<double>& input_counts,
        const std::vector<double>& input_edges_mev,
        const TAODetectorResponsePulls2026& pulls,
        TAOResponseLossLedger2026& ledger) const -> std::vector<double>;

private:
    std::filesystem::path input_file_{};
    TAOLeakageDiagnostics2026 leakage_diagnostics_{};
    double unsupported_input_loss_threshold_{1.0e-3};
    [[nodiscard]] auto leakage_fold(const std::vector<double>& counts) const -> std::vector<double>;
    auto check_unsupported_input(const std::vector<double>& counts,
                                 const std::vector<double>& edges) const -> void;
    int n_bins_{0};
    double on_days_{0.0};
    double off_days_{0.0};
    double background_scale_{1.0};
    double efficiency_{0.0};
    double efficiency_sigma_{0.0};
    double background_rate_sigma_{0.0};
    TAOResponseMatrix2026 fixed_shift_ibd_matrix_{};
    TAOResponseMatrix2026 leakage_matrix_{};
    TAOResponseMatrix2026 nl_matrix_{};
    TAOResponseMatrix2026 smear_matrix_{};
    mutable std::vector<TAOResponseMatrix2026> prepared_base_cache_{};
    std::vector<double> nl_nominal_energy_mev_{};
    std::vector<double> nl_nominal_values_{};
    std::array<std::vector<double>, 5> nl_pull_values_{};
    double resolution_a_{0.0};
    double resolution_b_{0.0};
    double resolution_c_{0.0};
    double resolution_a_error_{0.0};
    double resolution_b_error_{0.0};
    double resolution_c_error_{0.0};
    double energy_scale_error_{0.0};
    std::vector<double> data_counts_{};
    std::vector<double> data_edges_mev_{};
    std::vector<double> background_counts_{};
    std::vector<double> background_stat_variance_{};
    std::vector<double> covariance_{};
    std::vector<double> covariance_inverse_{};
};

// Set separate reactor-on exposures for the two TAO GLoBES experiments.
// The values are days and must be supplied from the reactor operation log.
inline auto set_tao_reactor_running_days(double ts1_days, double ts2_days) -> void {
    if (ts1_days <= 0.0 || ts2_days <= 0.0) {
        throw std::invalid_argument("TAO reactor running times must be positive");
    }
    glbSetRunningTime(0, GLB_ALL, ts1_days / 365.25);
    glbSetRunningTime(1, GLB_ALL, ts2_days / 365.25);
}

}  // namespace jade::juno