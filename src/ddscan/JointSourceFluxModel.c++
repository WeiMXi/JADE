#include "JointSourceFluxModel.h++"

extern "C" {
#include <glb_types.h>
#include <globes/globes.h>
}

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace jade::juno::joint {
namespace {

constexpr double kMeVPerGeV = 1000.0;

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::invalid_argument(std::string{"JointSourceFluxModel: "} + message);
    }
}

void require_finite(double value, const char* message) {
    require(std::isfinite(value), message);
}

void require_positive(double value, const char* message) {
    require(std::isfinite(value) && value > 0.0, message);
}

auto same_energy(double a, double b) -> bool {
    return std::abs(a - b) <= 1.0e-10 * std::max({1.0, std::abs(a), std::abs(b)});
}

auto checked_experiment(int exp) -> const glb_experiment& {
    require(exp >= 0 && exp < glb_num_of_exps && exp < GLB_MAX_EXP,
            "invalid experiment index");
    require(glb_experiment_list[exp] != nullptr, "null experiment");
    return *glb_experiment_list[exp];
}

void check_rule(const glb_experiment& experiment, int rule) {
    require(rule >= 0 && rule < experiment.numofrules && rule < GLB_MAX_RULES,
            "invalid signal rule");
    require(experiment.lengthofrules[rule] > 0 &&
                experiment.lengthofrules[rule] <= GLB_MAX_CHANNELS &&
                experiment.rulechannellist[rule] != nullptr &&
                experiment.rulescoeff[rule] != nullptr,
            "missing signal rule channels or coefficients");
}

auto checked_smear(const glb_experiment& experiment, int channel) -> int {
    require(channel >= 0 && channel < experiment.numofchannels && channel < GLB_MAX_CHANNELS,
            "invalid signal channel");
    require(experiment.listofchannels[5] != nullptr, "missing channel-to-smear mapping");
    const auto smear = experiment.listofchannels[5][channel];
    require(smear >= 0 && smear < experiment.num_of_sm && smear < GLB_MAX_SMEAR &&
                experiment.smear_data[smear] != nullptr,
            "invalid channel smearing definition");
    return smear;
}

struct SamplingGrid {
    std::vector<double> edges;
    std::vector<double> centers;
};

auto checked_sampling_grid(int exp) -> SamplingGrid {
    const auto& experiment = checked_experiment(exp);
    require(experiment.numofchannels > 0 && experiment.numofchannels <= GLB_MAX_CHANNELS,
            "invalid experiment channel count");
    require(experiment.num_of_sm > 0 && experiment.smear_data[0] != nullptr,
            "missing native sampling definition");
    const auto count = glbGetNumberOfSamplingPoints(exp);
    const auto* centers = glbGetSamplingPointsListPtr(exp);
    const auto* widths = glbGetSamplingStepsizeListPtr(exp);
    require(count > 0 && count == experiment.smear_data[0]->simbins &&
                centers != nullptr && widths != nullptr,
            "missing or inconsistent native sampling arrays");

    SamplingGrid result;
    result.centers.resize(static_cast<std::size_t>(count));
    result.edges.resize(static_cast<std::size_t>(count) + 1);
    for (int i = 0; i < count; ++i) {
        require_finite(centers[i], "nonfinite native sampling center");
        require_positive(widths[i], "invalid native sampling width");
        const auto lower = (centers[i] - 0.5 * widths[i]) * kMeVPerGeV;
        const auto upper = (centers[i] + 0.5 * widths[i]) * kMeVPerGeV;
        require(std::isfinite(lower) && std::isfinite(upper) && upper > lower,
                "invalid native sampling boundaries");
        if (i > 0) {
            require(same_energy(lower, result.edges[static_cast<std::size_t>(i)]),
                    "native sampling bins are not contiguous");
            require(centers[i] > centers[i - 1], "native sampling centers are not increasing");
        } else {
            result.edges.front() = lower;
        }
        result.edges[static_cast<std::size_t>(i) + 1] = upper;
        result.centers[static_cast<std::size_t>(i)] = centers[i] * kMeVPerGeV;
    }

    // Public sampling accessors refer to smear 0; verify that using them for
    // every channel is valid rather than silently mixing incompatible grids.
    for (int channel = 0; channel < experiment.numofchannels; ++channel) {
        const auto smear = checked_smear(experiment, channel);
        const auto& data = *experiment.smear_data[smear];
        require(data.simbins == count && data.simbincenter != nullptr && data.simbinsize != nullptr,
                "channel has incompatible native sampling dimensions");
        for (int i = 0; i < count; ++i) {
            require(std::isfinite(data.simbincenter[i]) &&
                        std::isfinite(data.simbinsize[i]) &&
                        same_energy(data.simbincenter[i] * kMeVPerGeV,
                                    result.centers[static_cast<std::size_t>(i)]) &&
                        same_energy(data.simbinsize[i] * kMeVPerGeV, widths[i] * kMeVPerGeV),
                    "channel native sampling grid differs from experiment sampling grid");
        }
    }
    return result;
}

void check_source_grid(const SourceFluxGrid& grid) {
    const auto count = grid.bins();
    require(count > 0 && grid.sigmas.size() == static_cast<std::size_t>(count),
            "source edges and priors have incompatible dimensions");
    for (std::size_t i = 0; i < grid.edges_mev.size(); ++i) {
        require_finite(grid.edges_mev[i], "nonfinite source edge");
        if (i > 0) {
            require(grid.edges_mev[i] > grid.edges_mev[i - 1], "source edges are not increasing");
            require_positive(grid.sigmas[i - 1], "source prior must be finite and positive");
        }
    }
}

auto reactor_pre_counts(int exp, int channel, int count) -> std::vector<double> {
    const auto* pre = glbGetChannelFitRatePtr(exp, channel, GLB_PRE);
    const auto* background = glbGetBackgroundPtr(exp, channel, GLB_PRE);
    require(pre != nullptr && background != nullptr, "missing fitted pre-counts or pre-backgrounds");
    auto result = std::vector<double>(static_cast<std::size_t>(count));
    for (int i = 0; i < count; ++i) {
        result[static_cast<std::size_t>(i)] = pre[i] - background[i];
        require_finite(result[static_cast<std::size_t>(i)], "nonfinite reactor pre-count");
    }
    return result;
}

// These are channel IDs, not rule positions. JUNO's source ordering differs
// from TAO's; look up each coefficient at its actual position in signal rule 0.
struct IsotopeOrdering {
    std::array<int, 4> channels;
    int u238_channel;
};
constexpr IsotopeOrdering kJunoOrdering{{0, 1, 2, 3}, 3};  // Pu239, Pu241, U235, U238
constexpr IsotopeOrdering kTaoOrdering{{0, 1, 2, 3}, 1};   // U235, U238, Pu239, Pu241

struct SourceMixture {
    int experiment;
    std::array<int, 4> fluxes;
    std::array<double, 4> coefficients;
    std::size_t u238_index;
};

auto source_mixture(int exp, const IsotopeOrdering& ordering) -> SourceMixture {
    const auto& experiment = checked_experiment(exp);
    check_rule(experiment, 0);
    require(experiment.lengthofrules[0] == 4, "source rule 0 must contain exactly four isotopes");
    SourceMixture result{exp, {}, {}, 0};
    for (std::size_t i = 0; i < ordering.channels.size(); ++i) {
        const auto channel = ordering.channels[i];
        static_cast<void>(checked_smear(experiment, channel));
        int position = -1;
        for (int p = 0; p < experiment.lengthofrules[0]; ++p) {
            if (experiment.rulechannellist[0][p] == channel) {
                require(position == -1, "duplicate isotope channel in source rule");
                position = p;
            }
        }
        require(position >= 0, "expected isotope channel is absent from source rule");
        const auto flux = glbGetChannelFlux(exp, channel);
        require(flux >= 0 && flux < experiment.num_of_fluxes && experiment.fluxes[flux] != nullptr,
                "invalid isotope source flux");
        result.fluxes[i] = flux;
        result.coefficients[i] = glbGetCoefficientInRule(exp, 0, position, GLB_SIG);
        require_positive(result.coefficients[i], "isotope coefficient must be finite and positive");
        if (channel == ordering.u238_channel) {
            result.u238_index = i;
        }
    }
    return result;
}

auto u238_weight(const SourceMixture& mixture, double energy_mev) -> double {
    auto contributions = std::array<double, 4>{};
    double total = 0.0;
    for (std::size_t i = 0; i < contributions.size(); ++i) {
        // Fixed distance and electron antineutrino flavour; no oscillation,
        // IBD cross section, detector response, NL, or TS factor enters here.
        // Shared time/power/norm factors cancel in the isotope fraction.
        const auto flux = glbFlux(mixture.experiment, mixture.fluxes[i],
                                  energy_mev / kMeVPerGeV, 1.0, 1, -1);
        require(std::isfinite(flux) && flux >= 0.0, "invalid unoscillated isotope flux");
        contributions[i] = mixture.coefficients[i] * flux;
        total += contributions[i];
    }
    require_finite(total, "nonfinite total isotope flux");
    // A flux-free bin is retained with the positive 5% prior floor.
    return total > 0.0 ? contributions[mixture.u238_index] / total : 0.0;
}

}  // namespace

auto SourceFluxGrid::bins() const -> int {
    if (edges_mev.empty()) {
        return 0;
    }
    require(edges_mev.size() - 1 <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
            "too many source bins");
    return static_cast<int>(edges_mev.size() - 1);
}

auto SourceFluxGrid::bin(double energy_mev) const -> int {
    if (edges_mev.size() < 2 || !std::isfinite(energy_mev) ||
        energy_mev < edges_mev.front() || energy_mev >= edges_mev.back()) {
        return -1;
    }
    static_cast<void>(bins());
    return static_cast<int>(std::upper_bound(edges_mev.begin(), edges_mev.end(), energy_mev)
                            - edges_mev.begin() - 1);
}

auto make_source_flux_grid(const SourceFluxOptions& options, int juno_exp, int tao_exp)
    -> SourceFluxGrid {
    require_finite(options.min_mev, "nonfinite source minimum");
    require_finite(options.max_mev, "nonfinite source maximum");
    require(options.min_mev >= 0.0 && options.max_mev > options.min_mev,
            "invalid source energy range");
    require_positive(options.width_mev, "source width must be finite and positive");
    require_positive(options.reference_width_mev, "reference width must be finite and positive");
    require_positive(options.scale, "source prior scale must be finite and positive");
    if (options.model) {
        require_finite(options.tail_start_mev, "nonfinite source tail threshold");
        require_positive(options.tail_sigma, "tail prior must be finite and positive");
    } else {
        require_positive(options.constant_sigma, "constant prior must be finite and positive");
    }
    // Validate both detectors' native support without removing empty columns
    // or deriving true energy from their reconstructed/data binning.
    static_cast<void>(checked_sampling_grid(juno_exp));
    static_cast<void>(checked_sampling_grid(tao_exp));

    const auto span = options.max_mev - options.min_mev;
    const auto requested_count = span / options.width_mev;
    require(std::isfinite(requested_count) && requested_count > 0.0 &&
                requested_count <= static_cast<double>(std::numeric_limits<int>::max() - 1),
            "invalid source bin count");
    const auto nearest = std::round(requested_count);
    const auto count = static_cast<int>(std::max(1.0,
        std::abs(requested_count - nearest) <= 1.0e-12 * std::max(1.0, requested_count)
            ? nearest : std::ceil(requested_count)));
    const auto width = span / static_cast<double>(count);
    SourceFluxGrid result;
    result.edges_mev.resize(static_cast<std::size_t>(count) + 1);
    result.sigmas.resize(static_cast<std::size_t>(count));
    for (int i = 0; i <= count; ++i) {
        result.edges_mev[static_cast<std::size_t>(i)] =
            options.min_mev + static_cast<double>(i) * width;
    }
    result.edges_mev.back() = options.max_mev;

    // Only the legacy isotope-envelope mode inspects unoscillated isotope fluxes.
    const auto mixtures = (options.model && options.isotope_envelope)
        ? std::array{source_mixture(juno_exp, kJunoOrdering), source_mixture(tao_exp, kTaoOrdering)}
        : std::array<SourceMixture, 2>{};
    for (int i = 0; i < count; ++i) {
        const auto index = static_cast<std::size_t>(i);
        const auto actual_width = result.edges_mev[index + 1] - result.edges_mev[index];
        require_positive(actual_width, "source width is not representable");
        const auto energy = result.edges_mev[index] + 0.5 * actual_width;
        auto sigma = options.constant_sigma;
        if (options.model) {
            if (energy > options.tail_start_mev) {
                sigma = options.tail_sigma;
            } else if (options.isotope_envelope) {
                sigma = 0.05 + 0.05 * std::max(u238_weight(mixtures[0], energy),
                                               u238_weight(mixtures[1], energy));
            }
        }
        result.sigmas[index] = sigma * options.scale *
                              std::sqrt(options.reference_width_mev / actual_width);
    }
    check_source_grid(result);
    return result;
}

auto sampling_edges_mev(int exp) -> std::vector<double> {
    return checked_sampling_grid(exp).edges;
}

auto sampling_centers_mev(int exp) -> std::vector<double> {
    return checked_sampling_grid(exp).centers;
}

auto read_globes_pre_signal(int exp, int rule) -> std::vector<double> {
    const auto& experiment = checked_experiment(exp);
    check_rule(experiment, rule);
    const auto sampling = checked_sampling_grid(exp);
    const auto count = static_cast<int>(sampling.centers.size());
    auto result = std::vector<double>(sampling.centers.size(), 0.0);
    for (int position = 0; position < experiment.lengthofrules[rule]; ++position) {
        const auto channel = experiment.rulechannellist[rule][position];
        static_cast<void>(checked_smear(experiment, channel));
        const auto coefficient = glbGetCoefficientInRule(exp, rule, position, GLB_SIG);
        require_finite(coefficient, "nonfinite signal coefficient");
        const auto pre = reactor_pre_counts(exp, channel, count);
        for (int i = 0; i < count; ++i) {
            result[static_cast<std::size_t>(i)] += coefficient * pre[static_cast<std::size_t>(i)];
        }
    }
    for (const auto value : result) {
        require_finite(value, "nonfinite weighted pre-signal");
    }
    return result;
}

auto source_columns(const std::vector<double>& pre, const std::vector<double>& centers,
                    const SourceFluxGrid& grid) -> std::vector<std::vector<double>> {
    check_source_grid(grid);
    require(pre.size() == centers.size(), "pre-counts and centers have different lengths");
    auto result = std::vector<std::vector<double>>(
        static_cast<std::size_t>(grid.bins()), std::vector<double>(pre.size(), 0.0));
    for (std::size_t i = 0; i < pre.size(); ++i) {
        require_finite(pre[i], "nonfinite native pre-count");
        require_finite(centers[i], "nonfinite native center");
        const auto column = grid.bin(centers[i]);
        if (column >= 0) {
            result[static_cast<std::size_t>(column)][i] = pre[i];
        }
    }
    return result;
}

auto build_globes_source_spectrum(int exp, int rule, const SourceFluxGrid& grid)
    -> SourceSpectrum {
    check_source_grid(grid);
    const auto& experiment = checked_experiment(exp);
    check_rule(experiment, rule);
    const auto sampling = checked_sampling_grid(exp);
    const auto native_count = static_cast<int>(sampling.centers.size());
    const auto rows = glbGetNumberOfBins(exp);
    require(rows > 0, "invalid reconstructed bin count");
    auto columns = std::vector<int>(sampling.centers.size());
    for (int i = 0; i < native_count; ++i) {
        columns[static_cast<std::size_t>(i)] = grid.bin(sampling.centers[static_cast<std::size_t>(i)]);
    }
    SourceSpectrum result{std::vector<double>(static_cast<std::size_t>(rows), 0.0),
                          TMatrixD(rows, grid.bins())};
    result.design.Zero();
    for (int position = 0; position < experiment.lengthofrules[rule]; ++position) {
        const auto channel = experiment.rulechannellist[rule][position];
        const auto smear = checked_smear(experiment, channel);
        require(experiment.smear_data[smear]->numofbins == rows &&
                    experiment.smear[smear] != nullptr && experiment.lowrange[smear] != nullptr &&
                    experiment.uprange[smear] != nullptr,
                "missing or incompatible sparse smearing matrix");
        const auto coefficient = glbGetCoefficientInRule(exp, rule, position, GLB_SIG);
        require_finite(coefficient, "nonfinite signal coefficient");
        const auto pre = reactor_pre_counts(exp, channel, native_count);
        const auto* post_efficiency = glbGetEfficiencyPtr(exp, channel, GLB_POST);
        require(post_efficiency != nullptr, "missing post-smearing efficiency");
        for (int row = 0; row < rows; ++row) {
            require_finite(post_efficiency[row], "nonfinite post-smearing efficiency");
            const auto lower = experiment.lowrange[smear][row];
            const auto upper = experiment.uprange[smear][row];
            if (upper < lower) {
                continue;  // GLoBES represents an empty sparse row this way.
            }
            require(lower >= 0 && upper < native_count && experiment.smear[smear][row] != nullptr,
                    "invalid inclusive sparse smearing range");
            const auto weight = coefficient * post_efficiency[row];
            for (int i = lower; i <= upper; ++i) {
                const auto response = experiment.smear[smear][row][i - lower];
                const auto contribution = weight * response * pre[static_cast<std::size_t>(i)];
                require_finite(contribution, "nonfinite smeared reactor contribution");
                result.baseline[static_cast<std::size_t>(row)] += contribution;
                const auto column = columns[static_cast<std::size_t>(i)];
                if (column >= 0) {
                    result.design(row, column) += contribution;
                }
            }
            require_finite(result.baseline[static_cast<std::size_t>(row)], "nonfinite reactor baseline");
        }
    }
    return result;
}

}  // namespace jade::juno::joint
