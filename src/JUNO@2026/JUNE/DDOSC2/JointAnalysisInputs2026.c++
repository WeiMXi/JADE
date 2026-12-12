#include "JointAnalysisInputs2026.h++"
#include "jade_paths.h++"
#include "nonlinearity/nonlinearity.cxx"

#include <TFile.h>
#include <TH1.h>
#include <TParameter.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace jade::juno::joint {
namespace {

[[noreturn]] void invalid(const TFile& file, std::string_view key,
                          std::string_view reason) {
    throw std::runtime_error(std::string{"June 2026 input "} + file.GetName()
                             + " [" + std::string{key} + "]: " + std::string{reason});
}

template <typename T>
[[nodiscard]] auto object(TFile& file, std::string_view key) -> const T& {
    T* result = nullptr;
    const auto key_name = std::string{key};
    file.GetObject(key_name.c_str(), result);
    if (result == nullptr) invalid(file, key, "missing object or incompatible ROOT class");
    return *result;
}

template <typename T>
[[nodiscard]] auto optional_object(TFile& file, std::string_view key) -> const T* {
    T* result = nullptr;
    const auto key_name = std::string{key};
    file.GetObject(key_name.c_str(), result);
    return result;
}

void require_open(const TFile& file) {
    if (!file.IsOpen() || file.IsZombie()) invalid(file, "file", "cannot open read-only ROOT file");
}

[[nodiscard]] auto scalar(TFile& file, const std::string& key) -> double {
    const double value = object<TParameter<double>>(file, key).GetVal();
    if (!std::isfinite(value) || value <= 0.0) {
        invalid(file, key, "expected a finite positive TParameter<double>");
    }
    return value;
}

[[nodiscard]] auto nonnegative_scalar(TFile& file, const std::string& key) -> double {
    const double value = object<TParameter<double>>(file, key).GetVal();
    if (!std::isfinite(value) || value < 0.0) {
        invalid(file, key, "expected a finite nonnegative TParameter<double>");
    }
    return value;
}

void require_histogram(const TFile& file, const TH1& hist, std::string_view key) {
    if (hist.GetDimension() != 1 || hist.GetNbinsX() < 2) {
        invalid(file, key, "expected a one-dimensional histogram with at least two bins");
    }
}

[[nodiscard]] auto histogram_edges(const TFile& file, const TH1& hist,
                                    std::string_view key) -> std::vector<double> {
    require_histogram(file, hist, key);
    std::vector<double> edges;
    edges.reserve(static_cast<std::size_t>(hist.GetNbinsX()) + 1);
    for (int i = 1; i <= hist.GetNbinsX() + 1; ++i) {
        const double edge = i <= hist.GetNbinsX()
            ? hist.GetXaxis()->GetBinLowEdge(i)
            : hist.GetXaxis()->GetBinUpEdge(hist.GetNbinsX());
        if (!std::isfinite(edge) || (!edges.empty() && edge <= edges.back())) {
            invalid(file, key, "non-finite or non-increasing bin edges");
        }
        edges.push_back(edge);
    }
    return edges;
}

void require_matching_edges(const TFile& file, std::string_view key,
                             const std::vector<double>& edges,
                             const std::vector<double>& reference) {
    if (edges.size() != reference.size()) invalid(file, key, "incompatible number of bin edges");
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (std::abs(edges[i] - reference[i]) > 1.0e-12) {
            invalid(file, key, "bin edge " + std::to_string(i) + " differs from required MeV binning");
        }
    }
}

[[nodiscard]] auto expected_data_edges() -> std::vector<double> {
    std::vector<double> edges{.7};
    for (int i = 0; i < 144; ++i) edges.push_back(.94 + .04 * i);
    constexpr std::array tail{6.74, 6.82, 6.9, 7., 7.1, 7.2, 7.4, 7.62, 7.86, 8.12, 8.46, 12.};
    edges.insert(edges.end(), tail.begin(), tail.end());
    return edges;
}

[[nodiscard]] auto expected_globes_edges() -> std::vector<double> {
    std::vector<double> edges{0.0};
    const auto data_edges = expected_data_edges();
    edges.insert(edges.end(), data_edges.begin(), data_edges.end());
    return edges;
}

[[nodiscard]] auto selected_counts(const TFile& file, const TH1& hist,
                                   std::string_view key, bool integer_data)
    -> std::vector<double> {
    require_histogram(file, hist, key);
    if (hist.GetBinContent(0) != 0.0 || hist.GetBinContent(hist.GetNbinsX() + 1) != 0.0) {
        invalid(file, key, "nonzero/non-finite underflow or overflow cannot be discarded");
    }
    std::vector<double> counts;
    counts.reserve(static_cast<std::size_t>(hist.GetNbinsX()));
    for (int i = 1; i <= hist.GetNbinsX(); ++i) {
        const double value = hist.GetBinContent(i);
        if (!std::isfinite(value) || value < 0.0 || (integer_data && value != std::round(value))) {
            invalid(file, key, "bin " + std::to_string(i) + " is not a valid selected event count");
        }
        counts.push_back(value);
    }
    if (counts.front() != 0.0) {
        invalid(file, key, "leading [0, 0.7) GLoBES pad bin must be zero");
    }
    return counts;
}

[[nodiscard]] auto read_reactor_group(TFile& file, const std::string& prefix) -> ReactorGroupConfig {
    ReactorGroupConfig group;
    group.baseline_m = scalar(file, prefix + "/Baseline_m");
    group.baseline_km = scalar(file, prefix + "/Baseline_km");
    if (std::abs(group.baseline_km * 1000.0 - group.baseline_m) > 1.0e-8 * group.baseline_m) {
        invalid(file, prefix, "Baseline_m and Baseline_km disagree");
    }
    group.thermal_power_gw = scalar(file, prefix + "/ThermalPower_GW");
    group.fission_fractions = {
        scalar(file, prefix + "/FissionFraction_U235"),
        scalar(file, prefix + "/FissionFraction_U238"),
        scalar(file, prefix + "/FissionFraction_Pu239"),
        scalar(file, prefix + "/FissionFraction_Pu241")
    };
    const double sum = std::accumulate(group.fission_fractions.begin(),
                                       group.fission_fractions.end(), 0.0);
    if (std::abs(sum - 1.0) > 1.0e-6) {
        invalid(file, prefix, "fission fractions do not sum to one");
    }
    return group;
}

}  // namespace

auto JointAnalysisInputs2026::evaluate_juno_evis_mev(
    double deposited_mev,
    const std::array<double, 4>& pulls) const -> double {
    // Use a weak owner for cache identity so a batch rebuild cannot reuse a
    // prepared curve from a destroyed model at the same allocation address.
    thread_local std::weak_ptr<const jade_nl::Inputs> cached_model;
    thread_local std::array<double, 4> cached_pulls{};
    thread_local std::unique_ptr<jade_nl::PreparedJuno> cached_prepared;
    if (cached_model.lock() != nl_model || !cached_prepared || cached_pulls != pulls) {
        const auto params = nl_model->juno_parameters_from_pulls(pulls);
        cached_prepared = std::make_unique<jade_nl::PreparedJuno>(
            nl_model->prepare_juno(params, jade_nl::Extrapolation::Linear));
        cached_model = nl_model;
        cached_pulls = pulls;
    }
    return cached_prepared->evis(deposited_mev);
}

auto load_joint_inputs(const std::filesystem::path& data_path,
                       const std::filesystem::path& nl_path) -> JointAnalysisInputs2026 {
    if (data_path.empty() || nl_path.empty()) throw std::invalid_argument("JUNO spectra and nonlinearity are required");
    JointAnalysisInputs2026 inputs;
    inputs.data_file = std::filesystem::absolute(data_path);
    inputs.nl_file = std::filesystem::absolute(nl_path);

    TFile data(inputs.data_file.c_str(), "READ");
    require_open(data);
    inputs.live_days = scalar(data, "juno/LivetimeDays");

    inputs.efficiency = scalar(data, "juno/efficiency/Combined");
    if (inputs.efficiency > 1.0) invalid(data, "juno/efficiency/Combined", "efficiency must be in (0, 1]");
    inputs.norm_sigma = scalar(data, "juno/efficiency/CombinedRelativeUncertainty");
    inputs.thermal_power_sigma = scalar(data, "juno/reactor_uncertainties/ThermalPowerRelativeUncertainty");

    const auto& observed = object<TH1>(data, "juno/data");
    const auto edges = histogram_edges(data, observed, "juno/data");
    require_matching_edges(data, "juno/data", edges, expected_globes_edges());
    inputs.edges_mev = edges;
    inputs.data_counts = selected_counts(data, observed, "juno/data", true);

    const double expected_candidates = scalar(data, "juno/NumberOfIBDCandidates");
    const double total_candidates = std::accumulate(
        inputs.data_counts.begin(), inputs.data_counts.end(), 0.0);
    if (std::abs(total_candidates - expected_candidates) > 1.0e-9) {
        invalid(data, "juno/data", "sum of selected counts differs from juno/NumberOfIBDCandidates");
    }

    inputs.active_rate_errors.fill(0.0);
    inputs.active_shape_errors.fill(0.0);
    inputs.background_slot_active.fill(false);
    for (auto& bg : inputs.backgrounds) {
        bg.assign(inputs.data_counts.size(), 0.0);
    }
    const bool geo_unconstrained =
        optional_object<TParameter<double>>(data, "juno/prefit/geo_rate_unconstrained_in_fit") != nullptr
        && nonnegative_scalar(data, "juno/prefit/geo_rate_unconstrained_in_fit") > 0.5;
    for (std::size_t idx = 0; idx < kPublicBackgroundCount; ++idx) {
        const auto name = std::string{public_background_names[idx]};
        const auto slot = public_background_slots[idx];
        const auto key = "juno/prefit/" + name;
        const auto& background = object<TH1>(data, key);
        require_matching_edges(data, key, histogram_edges(data, background, key), edges);
        inputs.backgrounds[slot] = selected_counts(data, background, key, false);
        inputs.background_slot_active[slot] = true;
        const double rate_err = scalar(data, key + "_rate_error");
        inputs.active_rate_errors[slot] = (name == "geo" && geo_unconstrained) ? 0.0 : rate_err;
        if (optional_object<TParameter<double>>(data, key + "_shape_error") != nullptr) {
            inputs.active_shape_errors[slot] = nonnegative_scalar(data, key + "_shape_error");
        }
    }

    const double res_a_mev = scalar(data, "juno/resolution/a");
    const double res_b = scalar(data, "juno/resolution/b");
    const double res_c_mev = nonnegative_scalar(data, "juno/resolution/c");
    const double res_a_err_mev = nonnegative_scalar(data, "juno/resolution/a_uncertainty");
    const double res_b_err = nonnegative_scalar(data, "juno/resolution/b_uncertainty");
    const double res_c_err_mev = nonnegative_scalar(data, "juno/resolution/c_uncertainty");
    inputs.resolution = {
        .a = res_a_mev * std::sqrt(1.0e-3),
        .b = res_b,
        .c = res_c_mev * 1.0e-3
    };
    inputs.resolution_sigma = {
        .a = res_a_err_mev * std::sqrt(1.0e-3),
        .b = res_b_err,
        .c = res_c_err_mev * 1.0e-3
    };

    inputs.juno_near_reactor = read_reactor_group(data, "juno/reactors/near_group");
    inputs.juno_distant_reactor = read_reactor_group(data, "juno/reactors/distant_group");

    inputs.nl_model = std::make_shared<const jade_nl::Inputs>(inputs.nl_file.string(), true);
    return inputs;
}

// TAO metadata comes from the exact ROOT file used for the TAO spectra.
auto load_tao_reactor_group(const std::filesystem::path& path) -> ReactorGroupConfig {
    TFile data(path.c_str(), "READ");
    require_open(data);
    return read_reactor_group(data, "tao/reactor");
}

}  // namespace jade::juno::joint
