#include "GLoBESUtils.h++"
#include "JUNOGLoBESSetup.h++"
#include "JUNOBackground.h++"
#include "JUNOChiSquare.h++"
#include "JUNOEnergyShift.h++"
#include "JUNODetectorPhysics.h++"
#include "JUNOJuneSetup.h++"
#include "JUNOSmearMatrix.h++"
#include "LEDProbabilityOptions.h++"
#include "TAOChiSquare2026.h++"
#include "JointAnalysisInputs2026.h++"
#include "JointSourceFluxModel.h++"
#include "JointSpectrumChiSquare.h++"
#include "JointOscillationConfig.h++"
#include <chrono>
#include <thread>

#include <numeric>
#include "jade_paths.h++"
#include "mpi_task_executor.h++"
#include "mpi_lifecycle.h++"
#include "ReferenceCacheIO.h++"
#include "ddscan_physics_build.h++"

#include <gsl/gsl_errno.h>

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TDecompChol.h>
#include <TMatrixD.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <set>
#include <tuple>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <globes/globes.h>

extern "C" {
#include <glb_multiex.h>
#include <glb_rate_engine.h>
}

namespace {

constexpr int kOscCount = 4;
namespace joint = jade::juno::joint;
constexpr int kJunoPullCount = 11; // detector norm, nine background amplitudes, energy scale
constexpr int kJunoBackgroundOffset = 1;
constexpr int kJunoScaleOffset = 10;
constexpr int kJunoResponsePullCount = 7;
constexpr int kTaoPullCount = 11;
constexpr int kReactorPullCount = 11;
constexpr int kDimension = kOscCount + kJunoPullCount + kJunoResponsePullCount
                         + kTaoPullCount + kReactorPullCount;
constexpr int kSeedCount = 5;
constexpr int kCoreResultLen = 30; // task id plus 29 numeric columns
constexpr int kDiagnosticOffset = kCoreResultLen + kDimension;
constexpr int kDiagnosticCount = 15;
constexpr int kSeedDiagnosticCount = 8;
constexpr int kFailureCount = 16;
constexpr int kResultLen = kDiagnosticOffset + kDiagnosticCount
    + kSeedCount * kSeedDiagnosticCount + kFailureCount;
constexpr double kStableSeedSpread = 0.10;
constexpr double kAdaptiveEdmThreshold = 1.0e-3;
constexpr double kAdaptiveDeltaChi2Maximum = 8.0;
constexpr double kUsableCallLimitedEdm = 1.0e-2;
constexpr std::array<double, 4> kFissionEnergyMeV{202.36, 205.99, 211.12, 214.26};
constexpr std::array<double, 4> kFissionEnergySigmaMeV{0.26, 0.52, 0.34, 0.33};
struct ScanAxis { double min; double max; int steps; };
struct ScanPoint { double radius; double mu; };
enum class BulkCase { Massless, AllMasses, HalfMasses };
enum class SeedPolicy { Adaptive, Full };
enum class Dataset { Joint, JunoOnly, TaoOnly };
enum class DataMode { Real, Asimov };
constexpr double kPredictionDays = 6.5 * 365.25;
// 6.5 effective years of reactor-on exposure, paired with the standard 1/11
// reactor refueling-outage ratio (2374.125 / 11.0 = 215.82954545454547 days).
constexpr double kPredictionOffDays = kPredictionDays / 11.0;

[[nodiscard]] auto data_mode_name(DataMode mode) -> std::string_view {
    return mode == DataMode::Asimov ? "asimov" : "real";
}

[[nodiscard]] auto dataset_name(Dataset dataset) -> std::string_view {
    switch (dataset) {
    case Dataset::Joint: return "joint";
    case Dataset::JunoOnly: return "juno";
    case Dataset::TaoOnly: return "tao";
    }
    return "joint";
}

[[nodiscard]] auto parse_dataset(std::string_view value) -> std::expected<Dataset, std::string> {
    if (value == "joint") return Dataset::Joint;
    if (value == "juno" || value == "juno-only") return Dataset::JunoOnly;
    if (value == "tao" || value == "tao-only") return Dataset::TaoOnly;
    return std::unexpected(std::format("invalid --dataset: {}", value));
}
struct BulkProfile { double c1r; double c2r; double c3r; std::string_view label; };

struct BatchGroup {
    joint::MassOrdering ordering;
    BulkCase scan_case;
    Dataset dataset;
    std::string output_prefix;
    std::filesystem::path spectra_output;
};

struct DetectorConfig {
    double juno_energy_scale_relative_uncertainty{};
    double tao_energy_scale_relative_uncertainty{};
};

struct Options {
    std::filesystem::path detector_config_file{};
    DetectorConfig detector{};
    std::vector<BatchGroup> batch_groups{};
    int group_id{-1}, task_offset{0};
    bool batch{false};
    std::filesystem::path prepare_references{}, reference_cache{}, validate_reference_cache{};
    BulkCase scan_case{BulkCase::AllMasses};
    Dataset dataset{Dataset::Joint};
    DataMode data_mode{DataMode::Real};
    std::optional<double> juno_days{}, tao_on_days{}, tao_off_days{};
    joint::MassOrdering ordering{joint::MassOrdering::NO};
    ScanAxis radius{0.1, 40.0, 100};
    ScanAxis mu{1.0e-4, 1.0, 100};
    int modes{40};
    int max_function_calls{1500};
    double chi_min{0.7};
    double chi_max{12.0};
    double flux_b2b_sigma{0.05};
    joint::SourceFluxOptions flux{};
#ifdef JADE_JOINT_CHECK_ONLY_DEFAULT
    bool check_only{true};
#else
    bool check_only{false};
#endif
    bool standard_only{false};
    bool nominal_spectra_only{false};
    std::filesystem::path spectra_output{};
    std::filesystem::path juno_input{};
    std::filesystem::path juno_nl_input{};
    SeedPolicy seed_policy{SeedPolicy::Adaptive};
    std::filesystem::path points_file{};
    std::filesystem::path tao_input{};
    std::filesystem::path tao_leakage_input{};
    double unsupported_input_loss_threshold{1.0e-3};
    double tail_idle_seconds{jade::mpi::TaskExecutor<kResultLen>::kDefaultTailIdleSeconds};
    bool telemetry_check{false};
    std::string output_prefix{"JUNE_DDOSC2_JointOscSysPullScan"};
    bool help{false};
};

struct ReactorInput {
    double ts1_fraction{0.0};
    std::array<double, 4> juno_ts1_ff{};
    double ts1_power{0.0};
};

enum class Failure {
    None, InvalidInput, CentralDomainReject, ProvenFitBoxEmpty, ReferenceRoot,
    Probability, Response, Normalization, InnerDecomposition, InnerSolve,
    InnerObjective, InnerDirection, InnerIterations, InnerArmijo, OuterNonconverged,
    FinalReevaluation
};
constexpr std::array<std::string_view, kFailureCount> kFailureNames{
    "none", "invalid_input", "central_domain_reject", "proven_no_feasible_in_fit_box",
    "reference_root_failure", "probability_failure", "response_invalid", "normalization_invalid",
    "inner_decomposition", "inner_solve", "inner_objective", "inner_direction",
    "inner_iterations", "inner_armijo", "outer_nonconverged", "final_reevaluation_failure"};

struct Derived { double m0sq; double mu1r; double mu2r; double mu3r; };
struct SeedDiagnostic {
    bool attempted{false};
    double chi2{std::numeric_limits<double>::quiet_NaN()};
    double edm{std::numeric_limits<double>::quiet_NaN()};
    int status{-1};
    unsigned int calls{0};
    bool formal{false}, usable{false}, inner_attempted{false};
};

using FitPoint = std::array<double, kDimension>;
struct SeedFit {
    SeedDiagnostic diagnostic{};
    std::optional<FitPoint> candidate{};
    Failure failure{Failure::None};
    std::array<unsigned int, kFailureCount> failure_counts{};
    int inner_quality{1}, inner_iterations{0};
    double inner_stationarity{std::numeric_limits<double>::quiet_NaN()};
};
using SeedFits = std::array<SeedFit, kSeedCount>;

[[nodiscard]] bool seed_usable(const SeedFit& fit) {
    return fit.candidate.has_value() && std::isfinite(fit.diagnostic.edm)
        && fit.diagnostic.edm <= kAdaptiveEdmThreshold;
}

struct ProfileResult {
    Failure failure{Failure::OuterNonconverged};
    bool inner_attempted{false};
    int best_status{-1};
    double best_finite{std::numeric_limits<double>::quiet_NaN()};
    double best_usable{std::numeric_limits<double>::quiet_NaN()};
    double best_finite_edm{std::numeric_limits<double>::quiet_NaN()};
    int best_finite_seed{-1};
    std::array<SeedDiagnostic, kSeedCount> seeds{};
    std::array<unsigned int, kFailureCount> failure_counts{};
    double chi2{std::numeric_limits<double>::quiet_NaN()};
    double chi2_juno{std::numeric_limits<double>::quiet_NaN()};
    double chi2_tao{std::numeric_limits<double>::quiet_NaN()};
    int quality{3};
    int best_seed{-1};
    int converged_seeds{0};
    int formal_seeds{0};
    int stable_seeds{0};
    int outlier_seeds{0};
    double seed_spread{std::numeric_limits<double>::quiet_NaN()};
    double edm{std::numeric_limits<double>::quiet_NaN()};
    unsigned int calls{0};
    int flux_quality{1};
    int flux_iterations{0};
    double flux_stationarity{std::numeric_limits<double>::quiet_NaN()};
    std::array<double, kDimension> best_point{};
};


#include "SMReferenceCache.h++"

struct State {
    Dataset dataset{Dataset::Joint};
    joint::OscillationConfig oscillation{joint::nufit60(joint::MassOrdering::NO)};
    const Options* options{};
    int rank{0}, task{-1};
    double radius{0.0}, mu{0.0};
    std::vector<double> tao_unsupported_probabilities{};
    joint::JointAnalysisInputs2026 inputs;
    joint::JointAnalysisInputs2026 fit_inputs;
    std::vector<double> fit_juno_data{}, asimov_tao_fine_mean{}, asimov_tao_fine_variance{};
    std::vector<double> asimov_juno_truth{}, asimov_tao_truth{};
    double juno_days{0.0}, tao_on_days{0.0}, tao_off_days{0.0};
    jade::juno::TAOResponseMatrix2026 tao_prepared{};
    jade::juno::TAOChiSquare2026 tao;
    jade::juno::GlbParamsHandle central{}, base{}, test{};
    ReactorInput reactor{};
    int tao_experiment{-1}, juno_bins{0}, tao_true_bins{0}, tao_analysis_bins{0};
    int ew_low{0}, ew_high{0}, flux_bins{0};
    double chi2_standard{std::numeric_limits<double>::quiet_NaN()};
    ProfileResult standard_profile{};
    ProfileResult spectrum_profile{};
    bool led_engine_registered{false};
    joint::SourceFluxGrid source_grid{};
    std::vector<double> juno_edges_mev{}, tao_true_edges_mev{}, tao_true_centers_mev{};
    std::vector<double> tao_analysis_edges_mev{}, tao_measured{}, tao_background{};
    joint::BackgroundPrediction tao_background_prediction{};
    std::vector<int> tao_fine_to_analysis{};
    TMatrixD tao_inverse_covariance{};
    joint::SourceSpectrum near_source{}, distant_source{};
    TMatrixD tao_operator{}, tao_source_design{};
    std::vector<double> tao_source_signal{};
    std::array<double, 9> last_tao_response{};
    bool tao_operator_valid{false};
    std::array<double, kJunoResponsePullCount> last_juno_response_pulls{};
    bool juno_response_initialized{false};
    std::unique_ptr<joint::JointFluxProblem> last_problem{};
    std::unique_ptr<joint::JointFluxResult> last_flux{};
    double last_tao_direct_error{0.0};

    explicit State(const Options& options)
        : oscillation{joint::nufit60(options.ordering)}, options{&options},
          inputs{joint::load_joint_inputs(options.juno_input, options.juno_nl_input)},
          fit_inputs{inputs},
          tao{jade::juno::TAOChiSquareOptions2026{.input_file = options.tao_input,
              .leakage_input_file = options.tao_leakage_input,
              .nl_input_file = inputs.nl_file,
              .unsupported_input_loss_threshold = options.unsupported_input_loss_threshold,
              .energy_scale_relative_uncertainty = options.detector.tao_energy_scale_relative_uncertainty}} {
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    }
};


struct ObjectiveContext {
    State* state{};
    Dataset dataset{Dataset::Joint};
    glb_params base_parameters{};
    std::array<double, kOscCount> last_physical{};
    std::array<double, kJunoResponsePullCount> last_juno_response{};
    bool rates_valid{false};
    double last_juno{std::numeric_limits<double>::quiet_NaN()};
    double last_tao{std::numeric_limits<double>::quiet_NaN()};
    int flux_quality{1}, flux_iterations{0};
    double flux_stationarity{std::numeric_limits<double>::quiet_NaN()};
    bool inner_attempted{false}, inner_was_attempted{false};
    Failure failure{Failure::None};
    std::array<unsigned int, kFailureCount> failure_counts{};
    unsigned int calls{0};
    int seed{-1};
    std::chrono::steady_clock::time_point last_activity{std::chrono::steady_clock::now()};
};

[[nodiscard]] auto valid_bulk() -> bool;

[[nodiscard]] auto pulled_tao_efficiency(const State& state, double pull) -> double {
    return state.tao.efficiency() + state.tao.efficiency_sigma() * pull;
}

[[nodiscard]] auto read_detector_config(const std::filesystem::path& path) -> DetectorConfig {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open detector config: " + path.string());
    std::set<std::string> keys;
    const auto config = nlohmann::json::parse(input,
        [&](int, nlohmann::json::parse_event_t event, nlohmann::json& value) {
            if (event == nlohmann::json::parse_event_t::key && !keys.insert(value.get<std::string>()).second) {
                throw std::runtime_error("duplicate detector config key: " + value.get<std::string>());
            }
            return true;
        });
    if (!config.is_object() || config.size() != 2) {
        throw std::runtime_error("detector config must contain exactly the JUNO and TAO energy scale uncertainties");
    }
    const auto uncertainty = [&config](const char* name) {
        const auto value = config.find(name);
        if (value == config.end() || !value->is_number()) {
            throw std::runtime_error(std::string{"missing or nonnumeric detector config field: "} + name);
        }
        const auto sigma = value->get<double>();
        if (!std::isfinite(sigma) || sigma < 0.0 || sigma >= 1.0) {
            throw std::runtime_error(std::string{"detector relative uncertainty must be in [0,1): "} + name);
        }
        return sigma;
    };
    return {uncertainty("juno_energy_scale_relative_uncertainty"),
            uncertainty("tao_energy_scale_relative_uncertainty")};
}

[[nodiscard]] auto profile(BulkCase value, joint::MassOrdering ordering) -> BulkProfile {
    const double c = value == BulkCase::AllMasses ? 10.0 : value == BulkCase::HalfMasses ? 5.0 : 0.0;
    const auto label = value == BulkCase::AllMasses ? "all-mass" : value == BulkCase::HalfMasses ? "half-mass" : "massless";
    return ordering == joint::MassOrdering::NO ? BulkProfile{c, -c, -c, label}
                                              : BulkProfile{-c, -c, c, label};
}

void emit_telemetry(const Options& o, int rank, int task, std::string_view event,
                    int seed = -1, unsigned int calls = 0, int done = -1, int total = -1,
                    bool aggregate = false) {
    const auto batch_context = !o.batch ? std::string{} : aggregate
        ? std::format(",\"batch\":true,\"groups\":{}", o.batch_groups.size())
        : std::format(",\"batch\":true,\"group_id\":{},\"local_task\":{}",
                      o.group_id, task);
    const auto message = std::format(
        "[jade-progress] {{\"event\":\"{}\",\"ordering\":\"{}\",\"dataset\":\"{}\","
        "\"case\":\"{}\",\"rank\":{},\"task\":{},\"seed\":{},\"calls\":{},"
        "\"done\":{},\"total\":{},\"standard\":{}{}}}\n",
        event, joint::ordering_name(o.ordering), dataset_name(o.dataset),
        profile(o.scan_case, o.ordering).label, rank,
        o.batch && task >= 0 ? task + o.task_offset : task, seed, calls,
        done, total, task < 0 ? "true" : "false", batch_context);
    std::fputs(message.c_str(), stderr);
    std::fflush(stderr);
}

void telemetry(const State& state, std::string_view event, int seed = -1,
               unsigned int calls = 0, int done = -1, int total = -1) {
    emit_telemetry(*state.options, state.rank, state.task, event, seed, calls, done, total);
}

[[nodiscard]] auto parse_case(std::string_view value) -> std::expected<BulkCase, std::string> {
    if (value == "massless" || value == "1") return BulkCase::Massless;
    if (value == "all-mass" || value == "all-masses" || value == "4") return BulkCase::AllMasses;
    if (value == "half-mass" || value == "half-masses" || value == "5") return BulkCase::HalfMasses;
    return std::unexpected(std::format("invalid --scan-case: {}", value));
}

[[nodiscard]] auto parse_seed_policy(std::string_view value) -> std::expected<SeedPolicy, std::string> {
    if (value == "adaptive") return SeedPolicy::Adaptive;
    if (value == "full") return SeedPolicy::Full;
    return std::unexpected(std::format("invalid --seed-policy: {}", value));
}

[[nodiscard]] auto uses_juno(Dataset dataset) -> bool {
    return dataset == Dataset::Joint || dataset == Dataset::JunoOnly;
}
[[nodiscard]] auto uses_tao(Dataset dataset) -> bool {
    return dataset == Dataset::Joint || dataset == Dataset::TaoOnly;
}
[[nodiscard]] auto parameter_fixed_value(
    Dataset dataset, int index,
    const joint::JointAnalysisInputs2026* inputs = nullptr) -> std::optional<double> {
    const int juno_begin = kOscCount;
    const int juno_end = kOscCount + kJunoPullCount + kJunoResponsePullCount;
    const int tao_begin = juno_end;
    const int tao_end = tao_begin + kTaoPullCount;
    const int reactor_begin = tao_end;
    if (index >= kOscCount + kJunoBackgroundOffset && index < kOscCount + kJunoScaleOffset) {
        const auto b = static_cast<std::size_t>(index - kOscCount - kJunoBackgroundOffset);
        if (inputs != nullptr && !inputs->background_slot_active[b]) return 0.0;
    }
    if (index >= juno_begin && index < juno_end) {
        if (dataset == Dataset::TaoOnly) return index == kOscCount + kJunoBackgroundOffset
            || (index > kOscCount + kJunoBackgroundOffset && index < kOscCount + kJunoScaleOffset)
            ? 1.0 : 0.0;
    }
    if (index >= tao_begin && index < tao_end && dataset == Dataset::JunoOnly) return 0.0;
    if (index >= reactor_begin && index < reactor_begin + kReactorPullCount
        && index != reactor_begin && index < reactor_begin + 7) return 0.0;
    return std::nullopt;
}

[[nodiscard]] auto usage(std::string_view name) -> std::string {
    return std::format(
        "usage: {} [options]\n"
        "  --batch-group ORDER CASE DATASET OUTPREFIX SPECTRAPREFIX  # repeatable global queue\n"
        "  --prepare-references FILE | --reference-cache FILE | --validate-reference-cache FILE\n"
        "  --scan-case massless|all-mass|half-mass\n"
        "  --dataset joint|juno|tao --ordering NO|IO\n"
        "  --data-mode real|asimov --juno-days D --tao-on-days D --tao-off-days D\n"
        "  --tao-stat-model pull-stat  # CNP with reactor-off background variance\n"
        "  --tao-leakage-input ROOT --unsupported-input-loss-threshold X\n"
        "  --telemetry-check  # finite MPI transport test, no physics fit\n"
        "  --R-min X --R-max X --R-steps N\n"
        "  --mu-min X --mu-max X --mu-steps N\n"
        "  --points-file PATH\n"
        "  --seed-policy adaptive|full\n"
        "  --flux-prior model|isotope-envelope|constant --flux-prior-scale X --source-bin-width X\n"
        "  --flux-tail-start X --flux-tail-sigma X --flux-b2b-sigma X\n"
        "  --tail-idle-seconds X  # last 1-2 MPI results without a commit (default 600; 0 disables)\n"
        "  --juno-input PATH --juno-nl-input PATH --check-only --standard-only --nominal-spectra-only\n"
        "  --spectra-output PREFIX  # write standard and best-fit spectra/parameters\n"
        "  --modes N --max-function-calls N\n"
        "  --detector-config JSON  # required, as is --tao-leakage-input\n"
        "  --chi-min X --chi-max X --tao-input PATH --out PREFIX\n", name);
}

[[nodiscard]] auto parse_options(std::span<char* const> args) -> std::expected<Options, std::string> {
    Options result;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto arg = std::string_view{args[i]};
        if (arg == "-h" || arg == "--help") { result.help = true; return result; }
        auto value = [&]() -> std::expected<std::string_view, std::string> {
            if (i + 1 >= args.size()) return std::unexpected(std::format("missing value for {}", arg));
            return std::string_view{args[++i]};
        };
        if (arg == "--prepare-references" || arg == "--reference-cache" || arg == "--validate-reference-cache") {
            auto v=value();if(!v)return std::unexpected(v.error());
            auto path=std::filesystem::absolute(std::filesystem::path{*v});
            if(arg=="--prepare-references")result.prepare_references=path;
            else if(arg=="--reference-cache")result.reference_cache=path;
            else result.validate_reference_cache=path;
        } else if (arg == "--batch-group") {
            if (i + 5 >= args.size()) return std::unexpected("--batch-group requires five arguments");
            const std::string_view order{args[++i]};
            if (order != "NO" && order != "IO" && order != "no" && order != "io")
                return std::unexpected("batch ordering must be NO or IO");
            auto scan_case = parse_case(args[++i]);
            auto dataset = parse_dataset(args[++i]);
            if (!scan_case) return std::unexpected(scan_case.error());
            if (!dataset) return std::unexpected(dataset.error());
            const std::string out{args[++i]}, spectra{args[++i]};
            if (out.empty() || spectra.empty()) return std::unexpected("batch prefixes must not be empty");
            result.batch_groups.push_back({order == "NO" || order == "no"
                ? joint::MassOrdering::NO : joint::MassOrdering::IO,
                *scan_case, *dataset, out, std::filesystem::absolute(spectra)});
            result.batch = true;
        }
        else if (arg == "--check-only") { result.check_only = true; }
        else if (arg == "--telemetry-check") { result.telemetry_check = true; }
        else if (arg == "--data-mode") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            if (*v == "real") result.data_mode = DataMode::Real;
            else if (*v == "asimov") result.data_mode = DataMode::Asimov;
            else return std::unexpected("data mode must be real or asimov");
        } else if (arg == "--juno-days" || arg == "--tao-on-days" || arg == "--tao-off-days") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto days = jade::led::parse_number<double>(*v, arg);
            if (!days) return std::unexpected(days.error().message);
            if (!std::isfinite(*days) || *days <= 0.0) return std::unexpected("exposure days must be finite and positive");
            if (arg == "--juno-days") result.juno_days = *days;
            else if (arg == "--tao-on-days") result.tao_on_days = *days;
            else result.tao_off_days = *days;
        }
        else if (arg == "--ordering") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            if (*v == "NO" || *v == "no") result.ordering = joint::MassOrdering::NO;
            else if (*v == "IO" || *v == "io") result.ordering = joint::MassOrdering::IO;
            else return std::unexpected("ordering must be NO or IO");
        } else if (arg == "--unsupported-input-loss-threshold") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = jade::led::parse_number<double>(*v, arg);
            if (!parsed) return std::unexpected(parsed.error().message);
            result.unsupported_input_loss_threshold = *parsed;
        } else if (arg == "--tao-stat-model") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            if (*v != "pull-stat") return std::unexpected("only --tao-stat-model pull-stat is supported");
        } else if (arg == "--tao-leakage-input") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            result.tao_leakage_input = std::filesystem::absolute(std::filesystem::path{*v});
        } else if (arg == "--detector-config") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            result.detector_config_file = std::filesystem::absolute(std::filesystem::path{*v});
        }
        else if (arg == "--standard-only") { result.standard_only = true; }
        else if (arg == "--nominal-spectra-only") { result.nominal_spectra_only = true; }
        else if (arg == "--spectra-output") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            result.spectra_output = std::filesystem::absolute(std::filesystem::path{*v});
        }
        else if (arg == "--flux-prior") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            if (*v != "model" && *v != "isotope-envelope" && *v != "constant")
                return std::unexpected("flux prior must be model, isotope-envelope, or constant");
            result.flux.model = *v != "constant";
            result.flux.isotope_envelope = *v == "isotope-envelope";
        } else if (arg == "--flux-prior-scale" || arg == "--source-bin-width"
                || arg == "--flux-tail-sigma" || arg == "--flux-tail-start") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = jade::led::parse_number<double>(*v, arg);
            if (!parsed) return std::unexpected(parsed.error().message);
            if (arg == "--flux-prior-scale") result.flux.scale = *parsed;
            else if (arg == "--source-bin-width") result.flux.width_mev = *parsed;
            else if (arg == "--flux-tail-sigma") result.flux.tail_sigma = *parsed;
            else result.flux.tail_start_mev = *parsed;
        } else if (arg == "--tail-idle-seconds") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = jade::led::parse_number<double>(*v, arg);
            if (!parsed) return std::unexpected(parsed.error().message);
            if (!std::isfinite(*parsed) || *parsed < 0.0)
                return std::unexpected("tail idle seconds must be finite and nonnegative");
            result.tail_idle_seconds = *parsed;
        } else if (arg == "--juno-input" || arg == "--juno-nl-input") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto path = std::filesystem::absolute(std::filesystem::path{*v});
            if (arg == "--juno-input") result.juno_input = path;
            else result.juno_nl_input = path;
        } else if (arg == "--scan-case") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = parse_case(*v); if (!parsed) return std::unexpected(parsed.error());
            result.scan_case = *parsed;
        } else if (arg == "--dataset") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = parse_dataset(*v); if (!parsed) return std::unexpected(parsed.error());
            result.dataset = *parsed;
        } else if (arg == "--seed-policy") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = parse_seed_policy(*v); if (!parsed) return std::unexpected(parsed.error());
            result.seed_policy = *parsed;
        } else if (arg == "--R-min" || arg == "--R-max" || arg == "--mu-min" || arg == "--mu-max"
               || arg == "--chi-min" || arg == "--chi-max" || arg == "--flux-b2b-sigma") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = jade::led::parse_number<double>(*v, arg); if (!parsed) return std::unexpected(parsed.error().message);
            if (arg == "--R-min") result.radius.min = *parsed;
            else if (arg == "--R-max") result.radius.max = *parsed;
            else if (arg == "--mu-min") result.mu.min = *parsed;
            else if (arg == "--mu-max") result.mu.max = *parsed;
            else if (arg == "--chi-min") result.chi_min = *parsed;
            else if (arg == "--flux-b2b-sigma") result.flux_b2b_sigma = *parsed;
            else result.chi_max = *parsed;
        } else if (arg == "--R-steps" || arg == "--mu-steps" || arg == "--modes" || arg == "--max-function-calls") {
            auto v = value(); if (!v) return std::unexpected(v.error());
            auto parsed = jade::led::parse_number<int>(*v, arg); if (!parsed) return std::unexpected(parsed.error().message);
            if (arg == "--R-steps") result.radius.steps = *parsed;
            else if (arg == "--mu-steps") result.mu.steps = *parsed;
            else if (arg == "--modes") result.modes = *parsed;
            else result.max_function_calls = *parsed;
        } else if (arg == "--points-file") {
            auto v = value(); if (!v) return std::unexpected(v.error()); result.points_file = std::filesystem::absolute(std::filesystem::path{*v});
        } else if (arg == "--tao-input") {
            auto v = value(); if (!v) return std::unexpected(v.error()); result.tao_input = std::filesystem::absolute(std::filesystem::path{*v});
        } else if (arg == "--out" || arg == "--output-prefix") {
            auto v = value(); if (!v) return std::unexpected(v.error()); result.output_prefix = *v;
        } else return std::unexpected(std::format("unknown option: {}", arg));
    }
    if (result.radius.min <= 0.0 || result.radius.max < result.radius.min || result.mu.min <= 0.0
        || result.mu.max < result.mu.min || result.radius.steps <= 0 || result.mu.steps <= 0
        || result.modes <= 0 || result.max_function_calls <= 0 || result.chi_min < 0.0
        || result.chi_max <= result.chi_min || result.flux_b2b_sigma <= 0.0
        || result.output_prefix.empty()) {
        return std::unexpected("invalid scan range, step count, energy window, or output prefix");
    }
    if (result.nominal_spectra_only
        && (result.spectra_output.empty() || result.points_file.empty()
            || result.check_only || result.standard_only)) {
        return std::unexpected("nominal spectra require --spectra-output and one-point --points-file, without check/standard-only");
    }
    if (result.batch) {
        for (const auto* token : args) {
            const std::string_view flag{token};
            if (flag == "--ordering" || flag == "--scan-case" || flag == "--dataset"
                || flag == "--out" || flag == "--output-prefix" || flag == "--spectra-output")
                return std::unexpected("batch groups cannot be mixed with single-group identity/output options");
        }
        if (result.standard_only) return std::unexpected("--batch-group cannot be combined with --standard-only");
        std::set<std::tuple<joint::MassOrdering, BulkCase, Dataset>> groups;
        std::set<std::filesystem::path> paths;
        for (const auto& group : result.batch_groups) {
            if (!groups.emplace(group.ordering, group.scan_case, group.dataset).second)
                return std::unexpected("duplicate batch group");
            for (const auto& path : {std::filesystem::path{group.output_prefix}, group.spectra_output})
                if (!paths.insert(std::filesystem::weakly_canonical(std::filesystem::absolute(path))).second)
                    return std::unexpected("conflicting batch output prefixes");
        }
    }
    const int cache_modes=int(!result.prepare_references.empty())+int(!result.reference_cache.empty())+int(!result.validate_reference_cache.empty());
    if(cache_modes>1)return std::unexpected("reference cache modes are mutually exclusive");
    if(cache_modes && (!result.batch || result.check_only || result.telemetry_check))
        return std::unexpected("reference cache modes require batch groups and no check-only/telemetry-check");
    const auto grid_tasks = static_cast<long long>(result.radius.steps) * result.mu.steps;
    if (result.points_file.empty() && grid_tasks > std::numeric_limits<int>::max()
        / static_cast<long long>(std::max(std::size_t{1}, result.batch_groups.size())))
        return std::unexpected("total task count exceeds MPI int range");
    if (result.data_mode == DataMode::Real
        && (result.juno_days || result.tao_on_days || result.tao_off_days))
        return std::unexpected("exposure overrides require --data-mode asimov; measured-data exposures are fixed");
    result.flux.constant_sigma = result.flux_b2b_sigma;
    if (!(result.flux.width_mev > 0.0 && result.flux.scale > 0.0 && result.flux.tail_sigma > 0.0))
        return std::unexpected("invalid source flux prior configuration");
    if (!std::isfinite(result.unsupported_input_loss_threshold)
        || result.unsupported_input_loss_threshold < 0.0 || result.unsupported_input_loss_threshold > 1.0)
        return std::unexpected("unsupported input loss threshold must be finite in [0,1]");
    if (!(result.telemetry_check && result.batch)) {
        for (const auto& [flag, path] : {std::pair{"--juno-input", &result.juno_input},
                {"--tao-input", &result.tao_input}, {"--juno-nl-input", &result.juno_nl_input},
                {"--tao-leakage-input", &result.tao_leakage_input}, {"--detector-config", &result.detector_config_file}}) {
            if (path->empty()) return std::unexpected(std::format("required input: {}", flag));
            if (!std::filesystem::is_regular_file(*path))
                return std::unexpected(std::format("input for {} is not a file: {}", flag, path->string()));
        }
        try {
            result.detector = read_detector_config(result.detector_config_file);
        } catch (const std::exception& error) {
            return std::unexpected(result.detector_config_file.string() + ": " + error.what());
        }
    }
    return result;
}

[[nodiscard]] auto load_scan_points(const std::filesystem::path& path) -> std::vector<ScanPoint> {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("failed to open points file " + path.string());
    std::vector<ScanPoint> points;
    std::string line;
    while (std::getline(input, line)) {
        const auto first = line.find_first_not_of(" \t");
        if (first == std::string::npos || line[first] == '#') continue;
        double radius = 0.0; double mu = 0.0;
        if (std::sscanf(line.c_str(), "%lf %lf", &radius, &mu) != 2 || radius <= 0.0 || mu <= 0.0
            || !std::isfinite(radius) || !std::isfinite(mu)) {
            throw std::runtime_error("invalid R,mu row: " + line);
        }
        points.push_back({radius, mu});
    }
    if (points.empty()) throw std::runtime_error("points file is empty: " + path.string());
    return points;
}

[[nodiscard]] auto read_reactor_input(const joint::JointAnalysisInputs2026& inputs,
                                              const joint::ReactorGroupConfig& tao) -> ReactorInput {
    const double fraction = tao.thermal_power_gw / inputs.juno_near_reactor.thermal_power_gw;
    if (!(fraction > 0.0 && fraction <= 1.0)) {
        throw std::runtime_error("TAO reactor thermal power must be in (0, JUNO near-group thermal power]");
    }
    return {fraction, tao.fission_fractions, tao.thermal_power_gw};
}

void apply_juno_response(State& state,
                         const std::array<double, kJunoResponsePullCount>& pulls) {
    if (state.juno_response_initialized && pulls == state.last_juno_response_pulls) return;
    const auto nominal = state.inputs.resolution;
    const auto sigma = state.inputs.resolution_sigma;
    const auto config = jade::juno::SmearConfig{
        .mode = jade::juno::SmearMode::Realistic,
        .resolution = {
            .a = nominal.a + sigma.a * pulls[4],
            .b = nominal.b + sigma.b * pulls[5],
            .c = std::max(nominal.c + sigma.c * pulls[6], 0.0),
        }, .energy_scale_relative = 0.0, .energy_shift = 0.0};
    if (!(config.resolution.a > 0.0 && config.resolution.b > 0.0 && config.resolution.c >= 0.0))
        throw std::domain_error("nonpositive JUNO resolution");
    const std::array<double, 4> nl_pulls{pulls[0], pulls[1], pulls[2], pulls[3]};
    auto nl = [&state, &nl_pulls](double deposited) {
        return state.inputs.evaluate_juno_evis_mev(deposited, nl_pulls);
    };
    double previous = nl(1.022);
    for (double energy = 1.032; energy <= 13.0; energy += 0.01) {
        const double current = nl(energy);
        if (!std::isfinite(current) || current <= previous)
            throw std::domain_error("non-monotone JUNO pulled nonlinearity");
        previous = current;
    }
    auto response = [&](double energy_gev) {
        const double deposited = energy_gev * 1000.0 - 0.784;
        return deposited > 0.0 ? nl(std::max(deposited, 1.022)) * 1.0e-3 : 0.0;
    };
    for (int smear = 0; smear < 4; ++smear)
        jade::juno::create_smear_matrix(0, smear, config, response, state.juno_response_initialized);
    jade::juno::create_smear_matrix(1, 0, config, response, state.juno_response_initialized);
    state.last_juno_response_pulls = pulls;
    state.juno_response_initialized = true;
}

[[nodiscard]] auto make_tao_analysis_edges() -> std::vector<double> {
    std::vector<double> edges{0.8, 0.94};
    for (int i = 1; i <= 325; ++i) edges.push_back(0.94 + 0.02 * i);
    for (int i = 1; i <= 9; ++i) edges.push_back(7.44 + 0.04 * i);
    for (int i = 1; i <= 4; ++i) edges.push_back(7.8 + 0.1 * i);
    edges.push_back(12.0);
    return edges;
}

[[nodiscard]] auto build_bin_map(const std::vector<double>& fine_edges, const std::vector<double>& output_edges) -> std::vector<int> {
    std::vector<int> mapping(fine_edges.size() - 1U, -1);
    for (std::size_t i = 0; i < mapping.size(); ++i) {
        const double center = 0.5 * (fine_edges[i] + fine_edges[i + 1]);
        const auto upper = std::upper_bound(output_edges.begin(), output_edges.end(), center);
        if (upper != output_edges.begin() && upper != output_edges.end()) mapping[i] = static_cast<int>(upper - output_edges.begin() - 1);
    }
    return mapping;
}

[[nodiscard]] auto aggregate(const std::vector<double>& input, const std::vector<int>& map, int bins) -> std::vector<double> {
    if (input.size() != map.size()) throw std::invalid_argument("aggregate dimensions differ");
    std::vector<double> output(static_cast<std::size_t>(bins), 0.0);
    for (std::size_t i = 0; i < input.size(); ++i) if (map[i] >= 0) output[static_cast<std::size_t>(map[i])] += input[i];
    return output;
}

void define_nufit60(glb_params params, const joint::OscillationConfig& config) {
    jade::juno::define_oscillation_params_from_sin2(params,
        config.priors[0].mean, config.priors[1].mean, config.sin2_theta23,
        config.delta_cp_deg * std::numbers::pi_v<double> / 180.0,
        config.priors[2].mean, config.engine_dm31());
    glbSetDensityParams(params, 0.0, GLB_ALL);
}

void define_led_defaults(glb_params params) {
    glbSetOscParams(params, 0.0, LED::CalProbability::GLB_R);
    glbSetOscParams(params, 0.0, LED::CalProbability::GLB_C1R);
    glbSetOscParams(params, 0.0, LED::CalProbability::GLB_C2R);
    glbSetOscParams(params, 0.0, LED::CalProbability::GLB_C3R);
    glbSetOscParams(params, 0.0, LED::CalProbability::GLB_M0SQUARE);
}

void refresh_rates() {
    for (int i = 0; i < glb_num_of_exps; ++i) {
        glbSetExperiment(glb_experiment_list[i]);
        glb_set_profile_scaling(0.0, i);
        glb_rate_template();
        glb_set_new_rates(GLB_FAST_RATES);
    }
}

void append_tao_experiment(State& state) {
    state.tao_experiment = glb_num_of_exps;
    const auto path = jade::paths::experiment_file("JUNO_2511", "TAO_2026.glb").string();
    glbInitExperiment(path.c_str(), &glb_experiment_list[0], &glb_num_of_exps);
    if (glb_num_of_exps != state.tao_experiment + 1) throw std::runtime_error("failed to append TAO experiment");
}


void initialize_binning(State& state) {
    state.juno_bins = glbGetNumberOfBins(0);
    const auto* jc = glbGetBinCentersListPtr(0);
    const auto* jw = glbGetBinSizeListPtr(0);
    if (state.juno_bins <= 0 || jc == nullptr || jw == nullptr) throw std::runtime_error("invalid JUNO binning");
    state.juno_edges_mev.reserve(static_cast<std::size_t>(state.juno_bins) + 1U);
    state.juno_edges_mev.push_back(1000.0 * (jc[0] - 0.5 * jw[0]));
    for (int i = 0; i < state.juno_bins; ++i) state.juno_edges_mev.push_back(1000.0 * (jc[i] + 0.5 * jw[i]));
    if (state.juno_edges_mev.size() != state.inputs.edges_mev.size())
        throw std::runtime_error("ROOT/GLB JUNO edge count differs");
    for (std::size_t i = 0; i < state.juno_edges_mev.size(); ++i)
        if (std::abs(state.juno_edges_mev[i] - state.inputs.edges_mev[i]) > 1.0e-10)
            throw std::runtime_error("ROOT/GLB JUNO edge mismatch");
    glbGetEnergyWindowBins(0, 0, &state.ew_low, &state.ew_high);

    glbSetRunningTime(state.tao_experiment, GLB_ALL, state.tao_on_days / 365.25);
    state.tao_true_edges_mev = joint::sampling_edges_mev(state.tao_experiment);
    state.tao_true_centers_mev = joint::sampling_centers_mev(state.tao_experiment);
    state.tao_true_bins = static_cast<int>(state.tao_true_centers_mev.size());

    state.tao_analysis_edges_mev = make_tao_analysis_edges();
    state.tao_analysis_bins = static_cast<int>(state.tao_analysis_edges_mev.size() - 1U);
    state.tao_fine_to_analysis = build_bin_map(state.tao.data_edges_mev(), state.tao_analysis_edges_mev);
    state.tao_measured = aggregate(state.tao.data_counts(), state.tao_fine_to_analysis, state.tao_analysis_bins);
    state.tao_background = aggregate(state.tao.background_counts(), state.tao_fine_to_analysis, state.tao_analysis_bins);
    state.tao_background_prediction.counts = state.tao_background;
    state.tao_background_prediction.shape_variance = aggregate(
        state.tao.background_stat_variance(), state.tao_fine_to_analysis, state.tao_analysis_bins);
    state.tao_background_prediction.rate_prior = 0.0;
    state.fit_juno_data = state.inputs.data_counts;
    if (state.options->data_mode == DataMode::Asimov) {
        const double ratio = state.tao_on_days / state.tao.on_days();
        auto background = state.tao.background_counts();
        for (auto& value : background) value *= ratio;
        state.tao_background = aggregate(background, state.tao_fine_to_analysis, state.tao_analysis_bins);
        state.tao_background_prediction.counts = state.tao_background;
        return; // Build the truth spectrum before freezing its statistical weights.
    }

    const auto& fine_cov = state.tao.raw_covariance();
    const int fine_bins = state.tao.bins();
    TMatrixD covariance(state.tao_analysis_bins, state.tao_analysis_bins);
    for (int i = 0; i < fine_bins; ++i) {
        const int oi = state.tao_fine_to_analysis[static_cast<std::size_t>(i)];
        if (oi < 0) continue;
        for (int j = 0; j < fine_bins; ++j) {
            const int oj = state.tao_fine_to_analysis[static_cast<std::size_t>(j)];
            if (oj >= 0) covariance(oi, oj) += fine_cov[static_cast<std::size_t>(i) * fine_bins + static_cast<std::size_t>(j)];
        }
    }
    TDecompChol decomposition(covariance);
    if (!decomposition.Decompose()) throw std::runtime_error("rebinned TAO covariance is not positive definite");
    state.tao_inverse_covariance.ResizeTo(state.tao_analysis_bins, state.tao_analysis_bins);
    state.tao_inverse_covariance = decomposition.Invert();
}


[[nodiscard]] auto analysis_operator(const jade::juno::TAOResponseMatrix2026& response,
                                    const std::vector<double>& edges) -> TMatrixD {
    const int bins = static_cast<int>(edges.size()) - 1;
    TMatrixD result(bins, response.input_bins);
    for (int i = 0; i < response.output_bins; ++i) {
        const double low = response.output_edges_mev[static_cast<std::size_t>(i)];
        const double high = response.output_edges_mev[static_cast<std::size_t>(i + 1)];
        auto upper = std::upper_bound(edges.begin(), edges.end(), low);
        int j = upper == edges.begin() ? 0 : static_cast<int>(upper - edges.begin()) - 1;
        while (j < bins && edges[static_cast<std::size_t>(j)] < high) {
            const double overlap = std::min(high, edges[static_cast<std::size_t>(j + 1)])
                                 - std::max(low, edges[static_cast<std::size_t>(j)]);
            if (overlap > 0.0) {
                const double weight = overlap / (high - low);
                for (int k = 0; k < response.input_bins; ++k)
                    result(j, k) += weight * response.values[static_cast<std::size_t>(k)
                        * response.output_bins + static_cast<std::size_t>(i)];
            }
            ++j;
        }
    }
    return result;
}

[[nodiscard]] auto isotope_weighted_reactor_factor(const double* z, const std::array<double, 4>& fractions,
                                                    double power_sigma) -> double {
    // No SNF/NonEq spectral templates: these two pulls are fixed to zero.
    double factor = 1.0 + power_sigma * z[0];
    for (int i = 0; i < 4; ++i) {
        factor -= fractions[static_cast<std::size_t>(i)]
                * (kFissionEnergySigmaMeV[static_cast<std::size_t>(i)] / kFissionEnergyMeV[static_cast<std::size_t>(i)])
                * z[7 + i];
    }
    return std::max(factor, 0.05);
}

struct SignalUpdate {
    std::array<double, kJunoResponsePullCount> juno_response{};
};

[[nodiscard]] auto update_signal_prediction(const double* x, ObjectiveContext& context,
                                             SignalUpdate& update) -> bool {
    auto& state = *context.state;
    auto fail = [&context](Failure reason) { context.failure = reason; return false; };
    LED::CalProbability::ResetProbabilityFailures();
    std::array<double, kJunoResponsePullCount> juno_response{};
    for (int p = 0; p < kJunoResponsePullCount; ++p)
        juno_response[p] = x[kOscCount + kJunoPullCount + p];
    bool physical_changed = !context.rates_valid;
    for (int p = 0; p < kOscCount; ++p)
        physical_changed = physical_changed || context.last_physical[p] != x[p];
    const bool response_changed = !context.rates_valid || context.last_juno_response != juno_response;
    const bool rates_changed = physical_changed || response_changed;
    if (rates_changed) {
        context.rates_valid = false;
        if (response_changed) {
            try { apply_juno_response(state, juno_response); }
            catch (const std::domain_error&) { return fail(Failure::Response); }
        }
        glbCopyParams(context.base_parameters, state.test.get());
        glbSetOscParams(state.test.get(), x[0], GLB_THETA_12);
        glbSetOscParams(state.test.get(), x[1], GLB_THETA_13);
        glbSetOscParams(state.test.get(), x[2], GLB_DM_21);
        glbSetOscParams(state.test.get(), x[3], GLB_DM_31);
        glbSetDensityParams(state.test.get(), 0.0, GLB_ALL);
        glbSetOscillationParameters(state.test.get());
        if (state.led_engine_registered) {
            const auto p = profile(state.options->scan_case, state.options->ordering);
            const auto mass = LED::CalProbability::EvaluateVacuumMasses(state.radius,
                {p.c1r, p.c2r, p.c3r}, state.mu * LED::CalProbability::mum_to_eVinv(state.radius), x[2], x[3]);
            if (mass.status != LED::CalProbability::VacuumMassStatus::Success)
                return fail(mass.status == LED::CalProbability::VacuumMassStatus::NoPhysicalSolution
                    ? Failure::CentralDomainReject : Failure::ReferenceRoot);
        }
        glbSetRates(); refresh_rates();
        if (state.led_engine_registered && LED::CalProbability::ProbabilityFailures() != 0) return fail(Failure::Probability);
        auto near = joint::build_globes_source_spectrum(0, 0, state.source_grid);
        auto distant = joint::build_globes_source_spectrum(1, 0, state.source_grid);
        state.near_source.baseline = std::move(near.baseline);
        state.near_source.design.ResizeTo(near.design);
        state.near_source.design = near.design;
        state.distant_source.baseline = std::move(distant.baseline);
        state.distant_source.design.ResizeTo(distant.design);
        state.distant_source.design = distant.design;
        for (int p = 0; p < kOscCount; ++p) context.last_physical[p] = x[p];
        context.last_juno_response = juno_response;
        context.rates_valid = true;
    }
    const auto* tao_pulls = x + kOscCount + kJunoPullCount + kJunoResponsePullCount;
    std::array<double, 9> tao_response{};
    for (int p = 0; p < 9; ++p) tao_response[p] = tao_pulls[2 + p];
    const bool tao_changed = !state.tao_operator_valid || tao_response != state.last_tao_response;
    if (tao_changed) {
        const jade::juno::TAODetectorResponsePulls2026 pulls{
            .energy_scale = tao_response[0], .resolution_a = tao_response[1],
            .resolution_b = tao_response[2], .resolution_c = tao_response[3],
            .nonlinearity = {tao_response[4], tao_response[5], tao_response[6], tao_response[7], tao_response[8]}};
        state.tao_prepared = state.tao.prepare_full_response(state.tao_true_edges_mev, pulls);
        const auto projected = analysis_operator(state.tao_prepared, state.tao_analysis_edges_mev);
        state.tao_operator.ResizeTo(projected);
        state.tao_operator = projected;
        state.tao_unsupported_probabilities = state.tao_prepared.unsupported_input_probabilities;
        state.last_tao_response = tao_response;
        state.tao_operator_valid = true;
    }
    if (rates_changed || tao_changed) {
        const auto native = joint::read_globes_pre_signal(state.tao_experiment, 0);
        if (!state.tao_unsupported_probabilities.empty()) {
            double input = 0.0, unsupported = 0.0;
            for (int k = 0; k < state.tao_true_bins; ++k) {
                input += native[k];
                unsupported += native[k] * state.tao_unsupported_probabilities[k];
            }
            if (input > 0.0 && unsupported / input > state.options->unsupported_input_loss_threshold) {
                context.rates_valid = false;
                return fail(Failure::Response);
            }
        }
        state.tao_source_signal.assign(static_cast<std::size_t>(state.tao_analysis_bins), 0.0);
        state.tao_source_design.ResizeTo(state.tao_analysis_bins, state.flux_bins);
        state.tao_source_design.Zero();
        for (int k = 0; k < state.tao_true_bins; ++k) {
            const int p = state.source_grid.bin(state.tao_true_centers_mev[static_cast<std::size_t>(k)]);
            for (int i = 0; i < state.tao_analysis_bins; ++i) {
                const double column = state.tao_operator(i, k) * native[static_cast<std::size_t>(k)];
                state.tao_source_signal[static_cast<std::size_t>(i)] += column;
                if (p >= 0) state.tao_source_design(i, p) += column;
            }
        }
    }
    update.juno_response = juno_response;
    return true;
}

[[nodiscard]] auto evaluate_joint_impl(const double* x, ObjectiveContext& context) -> double {
    auto& state = *context.state;
    context.inner_attempted = false;
    context.failure = Failure::None;
    auto fail = [&context](Failure reason) { context.failure = reason; return 1.0e12; };
    context.last_juno = context.last_tao = std::numeric_limits<double>::quiet_NaN();
    context.flux_quality = 1;
    context.flux_iterations = 0;
    context.flux_stationarity = std::numeric_limits<double>::quiet_NaN();
    SignalUpdate update;
    if (!update_signal_prediction(x, context, update)) return 1.0e12;
    const auto& juno_response = update.juno_response;
    const auto* tao_pulls = x + kOscCount + kJunoPullCount + kJunoResponsePullCount;
    const auto* reactor = tao_pulls + kTaoPullCount;
    const auto& tao_fission_fractions = state.reactor.juno_ts1_ff;
    const double tao_rate_factor = isotope_weighted_reactor_factor(reactor, tao_fission_fractions, state.inputs.thermal_power_sigma);
    const double near_factor = 1.0 + state.reactor.ts1_fraction * (tao_rate_factor - 1.0);
    const double efficiency = pulled_tao_efficiency(state, tao_pulls[0]);
    if (!(efficiency > 0.0 && efficiency <= 1.0 && near_factor > 0.0)) return fail(Failure::Normalization);
    std::array<double, joint::kBackgroundCount> amplitudes{};
    for (std::size_t p = 0; p < amplitudes.size(); ++p)
        amplitudes[p] = state.fit_inputs.background_slot_active[p]
            ? x[kOscCount + kJunoBackgroundOffset + p] : 0.0;
    joint::JointFluxProblem problem;
    problem.use_juno = uses_juno(context.dataset);
    problem.use_tao = uses_tao(context.dataset);
    try { problem.background = joint::background_prediction(state.fit_inputs, amplitudes); }
    catch (const std::invalid_argument&) { return fail(Failure::Normalization); }
    problem.juno_data = state.fit_juno_data;
    problem.first = state.ew_low; problem.last = state.ew_high;
    problem.juno_signal.resize(static_cast<std::size_t>(state.juno_bins));
    problem.juno_design.ResizeTo(state.juno_bins, state.flux_bins);
    const double norm = 1.0 + state.inputs.norm_sigma * x[kOscCount];
    if (!(norm > 0.0)) return fail(Failure::Normalization);
    const auto* centers = glbGetBinCentersListPtr(0);
    const auto* widths = glbGetBinSizeListPtr(0);
    const double shift = state.options->detector.juno_energy_scale_relative_uncertainty * x[kOscCount + kJunoScaleOffset];
    auto migrate = [&](const std::vector<double>& input) {
        auto output = input;
        if (std::abs(shift) > 1.0e-7)
            jade::juno::apply_energy_shift(input.data(), output.data(), state.juno_bins, centers, widths, shift);
        for (double& value : output) value *= norm;
        return output;
    };
    std::vector<double> base(static_cast<std::size_t>(state.juno_bins));
    for (int i = 0; i < state.juno_bins; ++i)
        base[static_cast<std::size_t>(i)] = near_factor * state.near_source.baseline[i]
                                        + state.distant_source.baseline[i];
    problem.juno_signal = migrate(base);
    for (int p = 0; p < state.flux_bins; ++p) {
        for (int i = 0; i < state.juno_bins; ++i)
            base[static_cast<std::size_t>(i)] = near_factor * state.near_source.design(i, p)
                                            + state.distant_source.design(i, p);
        const auto column = migrate(base);
        for (int i = 0; i < state.juno_bins; ++i) problem.juno_design(i, p) = column[i];
    }
    const double tao_scale = efficiency * tao_rate_factor;
    const double tao_bg_factor = 1.0 + state.tao.background_rate_sigma() * tao_pulls[1];
    if (!(tao_bg_factor > 0.0)) return fail(Failure::Normalization);
    problem.tao_use_cnp = true;
    problem.tao_data = state.tao_measured;
    problem.tao_background = state.tao_background_prediction;
    for (int i = 0; i < state.tao_analysis_bins; ++i) {
        const auto idx = static_cast<std::size_t>(i);
        problem.tao_background.counts[idx] *= tao_bg_factor;
        problem.tao_background.shape_variance[idx] *= tao_bg_factor * tao_bg_factor;
    }
    problem.tao_signal.resize(static_cast<std::size_t>(state.tao_analysis_bins));
    for (int i = 0; i < state.tao_analysis_bins; ++i)
        problem.tao_signal[static_cast<std::size_t>(i)] = tao_scale * state.tao_source_signal[i];
    problem.tao_design.ResizeTo(state.tao_analysis_bins, state.flux_bins);
    problem.tao_design = state.tao_source_design;
    problem.tao_design *= tao_scale;
    for (double sigma : state.source_grid.sigmas) problem.precision.push_back(1.0 / (sigma * sigma));
    context.inner_attempted = true;
    auto fit = joint::profile_flux(problem);
    context.flux_quality = fit.quality; context.flux_iterations = fit.iterations;
    context.flux_stationarity = fit.stationarity;
    if (fit.quality != 0 || !std::isfinite(fit.value)) {
        const auto reason = fit.failure == joint::FluxFailure::None ? Failure::InnerObjective
            : static_cast<Failure>(static_cast<int>(Failure::InnerDecomposition)
                + static_cast<int>(fit.failure) - 1);
        return fail(reason);
    }
    if (problem.use_tao) {
        std::vector<double> direct_signal = problem.tao_signal;
        for (int i = 0; i < state.tao_analysis_bins; ++i)
            for (int p = 0; p < state.flux_bins; ++p)
                direct_signal[static_cast<std::size_t>(i)] += problem.tao_design(i, p) * fit.eta(p);
        const double direct_chi2 = joint::cnp_statistic(
            direct_signal, problem.tao_data, problem.tao_background,
            0, state.tao_analysis_bins - 1);
        state.last_tao_direct_error = std::abs(direct_chi2 - fit.chi2_tao);
        if (state.last_tao_direct_error > 1.0e-7 * (1.0 + std::abs(direct_chi2))) return fail(Failure::InnerObjective);
    } else {
        state.last_tao_direct_error = 0.0;
    }
    double value = fit.value;
    if (problem.use_juno) {
        value += problem.background.rate_prior + x[kOscCount] * x[kOscCount]
            + std::pow(x[kOscCount + kJunoScaleOffset], 2);
        for (double pull : juno_response) value += pull * pull;
    }
    if (problem.use_tao) {
        for (int p = 0; p < kTaoPullCount; ++p) value += tao_pulls[p] * tao_pulls[p];
    }
    for (int p = 0; p < kReactorPullCount; ++p)
        if (p == 0 || p >= 7) value += reactor[p] * reactor[p];
    value += state.oscillation.penalty(x);
    if (state.options->data_mode == DataMode::Real) {
        const auto* globes_data = glbGetRuleRatePtr(0, 0);
        for (int i = 0; i < state.juno_bins; ++i)
            if (std::abs(globes_data[i] - state.inputs.data_counts[i]) > 1.0e-10)
                throw std::runtime_error("GLoBES measured @data differs from ROOT selected counts");
    }
    context.last_juno = fit.chi2_juno; context.last_tao = fit.chi2_tao;
    state.last_problem = std::make_unique<joint::JointFluxProblem>(std::move(problem));
    state.last_flux = std::make_unique<joint::JointFluxResult>(std::move(fit));
    return std::isfinite(value) ? value : fail(Failure::Normalization);
}

[[nodiscard]] auto evaluate_joint(const double* x, ObjectiveContext& context) -> double {
    ++context.calls;
    const auto now = std::chrono::steady_clock::now();
    if (now - context.last_activity >= std::chrono::seconds(5)) {
        telemetry(*context.state, "fcn", context.seed, context.calls);
        context.last_activity = now;
    }
    double value;
    try { value = evaluate_joint_impl(x, context); }
    catch (const std::domain_error&) {
        context.failure = Failure::Response;
        value = 1.0e12;
    }
    context.inner_was_attempted = context.inner_was_attempted || context.inner_attempted;
    if (context.failure != Failure::None) ++context.failure_counts[static_cast<int>(context.failure)];
    return value;
}

[[nodiscard]] auto make_profile_seeds(const Options& options, const State& state,
                                      const FitPoint* warm_start = nullptr) -> std::array<FitPoint, kSeedCount> {
    std::array<double, kDimension> defaults{};
    const auto& config = state.oscillation;
    defaults[0] = std::asin(std::sqrt(config.priors[0].mean));
    defaults[1] = std::asin(std::sqrt(config.priors[1].mean));
    defaults[2] = config.priors[2].mean; defaults[3] = config.engine_dm31();
    for (std::size_t b = 0; b < joint::kBackgroundCount; ++b)
        defaults[kOscCount + kJunoBackgroundOffset + b] =
            state.inputs.background_slot_active[b] ? 1.0 : 0.0;
    if (warm_start != nullptr) defaults = *warm_start;
    std::array<FitPoint, kSeedCount> seeds{};
    for (auto& seed : seeds) seed = defaults;
    for (int s = 1; s <= 2; ++s) {
        const bool positive = s == 1;
        const double sign = positive ? 1.0 : -1.0;
        seeds[s][0] += sign * config.theta_sigma(0, positive);
        seeds[s][1] += sign * config.theta_sigma(1, positive);
        const double solar_step = positive ? config.priors[2].plus : config.priors[2].minus;
        seeds[s][2] += sign * solar_step;
        seeds[s][3] += sign * ((positive ? config.priors[3].plus : config.priors[3].minus)
            + (options.ordering == joint::MassOrdering::IO ? solar_step : 0.0));
    }
    // Small nuisance perturbations are a search convention, not evidence that
    // nuisance offsets cause the previously observed higher local basin.
    constexpr double kSeedNuisanceOffset = 0.25;
    seeds[3][kOscCount] += kSeedNuisanceOffset;
    seeds[3][kOscCount + kJunoPullCount] += kSeedNuisanceOffset;
    seeds[3][kOscCount + kJunoPullCount + kJunoResponsePullCount] += kSeedNuisanceOffset;
    seeds[3][kDimension - kReactorPullCount] += kSeedNuisanceOffset;
    seeds[4][kOscCount] -= kSeedNuisanceOffset;
    seeds[4][kOscCount + kJunoPullCount] -= kSeedNuisanceOffset;
    seeds[4][kOscCount + kJunoPullCount + kJunoResponsePullCount] -= kSeedNuisanceOffset;
    seeds[4][kDimension - kReactorPullCount] -= kSeedNuisanceOffset;

    for (auto& seed : seeds) {
        seed[0] = std::clamp(seed[0], .35, .75); seed[1] = std::clamp(seed[1], .10, .20);
        seed[2] = std::clamp(seed[2], 6.5e-5, 8.5e-5);
        const bool inverted = options.ordering == joint::MassOrdering::IO;
        seed[3] = std::clamp(seed[3], inverted ? -.003 : .002, inverted ? -.002 : .003);
        if (state.led_engine_registered) {
            const auto p = profile(options.scan_case, options.ordering);
            const auto candidate = LED::CalProbability::EvaluateVacuumMasses(state.radius,
                {p.c1r, p.c2r, p.c3r}, state.mu * LED::CalProbability::mum_to_eVinv(state.radius), seed[2], seed[3]);
            if (candidate.status != LED::CalProbability::VacuumMassStatus::Success) {
                seed[2] = defaults[2]; seed[3] = defaults[3];
            }
        }
    }
    return seeds;
}

[[nodiscard]] auto fit_profile_seed(const Options& options, State& state, glb_params base_parameters,
                                    const FitPoint& start, int seed_index, int seeds_to_run) -> SeedFit {
    telemetry(state, "seed_start", seed_index);
    ObjectiveContext context{.state = &state, .dataset = options.dataset,
        .base_parameters = base_parameters, .seed = seed_index};
    ROOT::Math::Functor objective([&context](const double* x) { return evaluate_joint(x, context); }, kDimension);
    std::unique_ptr<ROOT::Math::Minimizer> minimizer(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    SeedFit fit;
    fit.diagnostic.attempted = true;
    if (!minimizer) {
        fit.failure = Failure::OuterNonconverged;
        telemetry(state, "seed_end", seed_index);
        return fit;
    }
    minimizer->SetFunction(objective); minimizer->SetMaxFunctionCalls(options.max_function_calls);
    minimizer->SetMaxIterations(options.max_function_calls); minimizer->SetTolerance(1.0e-3);
    minimizer->SetPrintLevel(0); minimizer->SetStrategy(2);
    minimizer->SetLimitedVariable(0, "theta12", start[0], 0.001, 0.35, 0.75);
    minimizer->SetLimitedVariable(1, "theta13", start[1], 0.0005, 0.10, 0.20);
    minimizer->SetLimitedVariable(2, "dm21", start[2], 1.0e-6, 6.5e-5, 8.5e-5);
    const bool inverted = options.ordering == joint::MassOrdering::IO;
    minimizer->SetLimitedVariable(3, "dm31", start[3], 1.0e-5,
        inverted ? -3.0e-3 : 2.0e-3, inverted ? -2.0e-3 : 3.0e-3);

    for (int i = kOscCount; i < kDimension; ++i) {
        const auto fixed_val = parameter_fixed_value(options.dataset, i, &state.inputs);
        bool registered = false;
        if (fixed_val.has_value()) registered = minimizer->SetFixedVariable(i, std::format("disabled_{}", i), *fixed_val);
        else if (i >= kOscCount + kJunoBackgroundOffset && i < kOscCount + kJunoScaleOffset) {
            const auto b = static_cast<std::size_t>(i - kOscCount - kJunoBackgroundOffset);
            const double error = state.inputs.active_rate_errors[b];
            const double upper = error > 0.0 ? 1.0 + 5.0 * error : 10.0;
            registered = minimizer->SetLimitedVariable(i, std::string{joint::background_names[b]},
                start[i], 0.03, 0.0, upper);
        } else registered = minimizer->SetLimitedVariable(i, std::format("z{}", i-kOscCount),
            start[i], 0.15, -5.0, 5.0);
        if (!registered) throw std::runtime_error(std::format("parameter registration failed at {}", i));
    }

    if (minimizer->NDim() != static_cast<unsigned int>(kDimension)) {
        throw std::runtime_error("Minuit parameter count does not match objective dimension");
    }
    if (!state.led_engine_registered) {
        std::fprintf(stderr, "[standard profile] seed %d/%d started (budget=%d)\n",
                     seed_index + 1, seeds_to_run, options.max_function_calls);
        std::fflush(stderr);
    }
    const bool converged = minimizer->Minimize();
    const auto* point = minimizer->X();
    if (!state.led_engine_registered && point != nullptr) {
        std::fprintf(stderr, "[standard profile] seed %d finished chi2=%.12g status=%d EDM=%.6g calls=%u\n",
                     seed_index + 1, minimizer->MinValue(), minimizer->Status(), minimizer->Edm(), minimizer->NCalls());
        std::fprintf(stderr, "[standard profile] seed %d point norm=%.8g geo=%.8g lihe=%.8g bipo214=%.8g wr=%.8g other=%.8g es=%.8g theta12=%.8g dm21=%.8g\n",
            seed_index + 1, point[kOscCount], point[kOscCount+kJunoBackgroundOffset+5],
            point[kOscCount+kJunoBackgroundOffset+3], point[kOscCount+kJunoBackgroundOffset+8],
            point[kOscCount+kJunoBackgroundOffset+6], point[kOscCount+kJunoBackgroundOffset],
            point[kOscCount+kJunoScaleOffset], point[0], point[2]);
        std::fflush(stderr);
    }
    telemetry(state, "seed_end", seed_index, minimizer->NCalls());
    const double value = minimizer->MinValue();
    if (point != nullptr && std::isfinite(value) && value < 1.0e12
        && std::all_of(point, point + kDimension, [](double x) { return std::isfinite(x); })) {
        fit.candidate.emplace();
        std::copy_n(point, kDimension, fit.candidate->begin());
    }
    fit.diagnostic = {.attempted = true, .chi2 = value, .edm = minimizer->Edm(),
        .status = minimizer->Status(), .calls = minimizer->NCalls(), .formal = converged,
        .inner_attempted = context.inner_was_attempted};
    fit.diagnostic.usable = seed_usable(fit);
    fit.failure = context.failure;
    fit.failure_counts = context.failure_counts;
    // Last FCN inner diagnostics, not certification at the Minuit point.
    fit.inner_quality = context.flux_quality;
    fit.inner_iterations = context.flux_iterations;
    fit.inner_stationarity = context.flux_stationarity;
    return fit;
}

[[nodiscard]] auto reduce_profile_seeds(const SeedFits& fits, SeedPolicy policy, bool adaptive_extra)
    -> ProfileResult {
    ProfileResult result;
    std::vector<double> converged_values;
    double best_finite = std::numeric_limits<double>::infinity();
    double best_finite_edm = std::numeric_limits<double>::quiet_NaN();
    int best_finite_seed = -1;
    FitPoint best_finite_point{};
    // Iterate in the original seed order, preserving strict minima and exact ties.
    for (int seed_index = 0; seed_index < kSeedCount; ++seed_index) {
        const auto& fit = fits[seed_index];
        const auto& diagnostic = fit.diagnostic;
        result.seeds[seed_index] = diagnostic;
        result.calls += diagnostic.calls;
        for (int f = 0; f < kFailureCount; ++f) result.failure_counts[f] += fit.failure_counts[f];
        result.inner_attempted = result.inner_attempted || diagnostic.inner_attempted;
        if (fit.failure != Failure::None) result.failure = fit.failure;
        if (!fit.candidate) continue;
        const double value = diagnostic.chi2;
        if (value < best_finite) {
            best_finite = value; best_finite_seed = seed_index; best_finite_edm = diagnostic.edm;
            best_finite_point = *fit.candidate;
        }
        if (!diagnostic.usable) continue;
        if (diagnostic.formal) ++result.formal_seeds;
        ++result.converged_seeds; converged_values.push_back(value);
        if (!std::isfinite(result.chi2) || value < result.chi2) {
            result.chi2 = value; result.best_seed = seed_index; result.edm = diagnostic.edm;
            result.best_point = *fit.candidate;
        }
    }
    result.best_finite = std::isfinite(best_finite) ? best_finite : std::numeric_limits<double>::quiet_NaN();
    result.best_finite_edm = best_finite_edm;
    result.best_finite_seed = best_finite_seed;
    result.best_usable = result.converged_seeds > 0 ? result.chi2 : std::numeric_limits<double>::quiet_NaN();
    if (result.converged_seeds == 0 && std::isfinite(best_finite)) {
        result.chi2 = best_finite;
        result.best_seed = best_finite_seed;
        result.best_point = best_finite_point;
        result.edm = best_finite_edm;
        result.quality = std::isfinite(result.edm) && result.edm <= kUsableCallLimitedEdm
            ? 1 : 2;
    } else if (result.converged_seeds > 0) {
        const auto minimum = *std::min_element(converged_values.begin(), converged_values.end());
        std::vector<double> stable_values;
        for (const double candidate : converged_values)
            if (candidate <= minimum + kStableSeedSpread) stable_values.push_back(candidate);
        result.stable_seeds = static_cast<int>(stable_values.size());
        result.outlier_seeds = result.converged_seeds - result.stable_seeds;
        if (!stable_values.empty()) {
            const auto [lo, hi] = std::minmax_element(stable_values.begin(), stable_values.end());
            result.seed_spread = *hi - *lo;
        }
        const bool accepted_single = policy == SeedPolicy::Adaptive
            && !adaptive_extra && result.stable_seeds == 1;
        result.quality = accepted_single || (result.stable_seeds >= 2
            && std::isfinite(result.seed_spread) && result.seed_spread <= kStableSeedSpread) ? 0 : 1;
    }
    return result;
}

void reevaluate_profile(const Options& options, State& state, glb_params base_parameters,
                        ProfileResult& result) {
    if (std::isfinite(result.chi2)) {
        ObjectiveContext final_context{.state = &state, .dataset = options.dataset, .base_parameters = base_parameters};
        const double final_value = evaluate_joint(result.best_point.data(), final_context);
        result.inner_attempted = result.inner_attempted || final_context.inner_attempted;
        result.best_status = result.best_seed >= 0 ? result.seeds[result.best_seed].status : -1;
        result.flux_quality = final_context.flux_quality;
        result.flux_iterations = final_context.flux_iterations;
        result.flux_stationarity = final_context.flux_stationarity;
        if (!std::isfinite(final_value) || final_value >= 1.0e12 || final_context.flux_quality != 0) {
            result.chi2 = std::numeric_limits<double>::quiet_NaN();
            result.quality = 3;
            result.failure = Failure::FinalReevaluation;
            return;
        }
        result.chi2 = final_value;
        result.failure = result.converged_seeds > 0 ? Failure::None : Failure::OuterNonconverged;
        result.chi2_juno = final_context.last_juno;
        result.chi2_tao = final_context.last_tao;
    }
}

[[nodiscard]] auto profile_with_minuit(const Options& options, State& state, glb_params base_parameters,
                                       const FitPoint* warm_start = nullptr) -> ProfileResult {
    const auto seeds = make_profile_seeds(options, state, warm_start);
    SeedFits fits{};
    int seeds_to_run = options.seed_policy == SeedPolicy::Full ? kSeedCount : 1;
    bool adaptive_extra = options.seed_policy == SeedPolicy::Full;
    for (int seed = 0; seed < seeds_to_run; ++seed) {
        auto& fit = fits[seed];
        fit = fit_profile_seed(options, state, base_parameters, seeds[seed], seed, seeds_to_run);
        if (options.seed_policy == SeedPolicy::Adaptive && seed == 0) {
            const bool boundary = fit.candidate && std::any_of(fit.candidate->begin() + kOscCount,
                fit.candidate->end(), [](double x) { return std::abs(x) >= 4.8; });
            adaptive_extra = !fit.diagnostic.usable || boundary || (std::isfinite(state.chi2_standard)
                && fit.diagnostic.chi2 - state.chi2_standard <= kAdaptiveDeltaChi2Maximum);
            if (adaptive_extra) seeds_to_run = 2;
        }
    }
    auto result = reduce_profile_seeds(fits, options.seed_policy, adaptive_extra);
    reevaluate_profile(options, state, base_parameters, result);
    return result;
}


void write_parameters(const std::filesystem::path& path, const Options& options,
                      const State& state, const std::array<double, kDimension>& x,
                      std::string_view tag, double chi2);
void write_spectra(const std::filesystem::path& prefix, const Options& options, State& state,
                   const std::array<double, kDimension>& x, std::string_view tag,
                   const TVectorD* eta_override = nullptr);

[[nodiscard]] auto nominal_outer_point(const State& state) -> std::array<double, kDimension> {
    std::array<double, kDimension> point{};
    point[0] = std::asin(std::sqrt(state.oscillation.priors[0].mean));
    point[1] = std::asin(std::sqrt(state.oscillation.priors[1].mean));
    point[2] = state.oscillation.priors[2].mean;
    point[3] = state.oscillation.engine_dm31();
    for (std::size_t b = 0; b < joint::kBackgroundCount; ++b)
        point[kOscCount+kJunoBackgroundOffset+b] = state.inputs.background_slot_active[b] ? 1.0 : 0.0;
    return point;
}

void initialize_asimov_observations(State& state) {
    if (state.led_engine_registered) throw std::logic_error("Asimov truth must use the exact standard engine");
    const auto point = nominal_outer_point(state);
    ObjectiveContext context{.state=&state, .dataset=state.dataset, .base_parameters=state.central.get()};
    SignalUpdate update;
    if (!update_signal_prediction(point.data(), context, update))
        throw std::runtime_error("cannot build nominal Asimov signal prediction");
    std::array<double, joint::kBackgroundCount> amplitudes{};
    for (std::size_t b = 0; b < joint::kBackgroundCount; ++b)
        amplitudes[b] = state.fit_inputs.background_slot_active[b] ? 1.0 : 0.0;
    const auto juno_background = joint::background_prediction(state.fit_inputs, amplitudes);
    state.asimov_juno_truth.resize(state.juno_bins);
    for (int i = 0; i < state.juno_bins; ++i)
        state.asimov_juno_truth[i] = state.near_source.baseline[i]
            + state.distant_source.baseline[i] + juno_background.counts[i];
    state.fit_juno_data = state.asimov_juno_truth;

    const auto native = joint::read_globes_pre_signal(state.tao_experiment, 0);
    const auto fine_operator = analysis_operator(state.tao_prepared, state.tao.data_edges_mev());
    const double efficiency = pulled_tao_efficiency(state, 0.0);
    const double time_ratio = state.tao_on_days/state.tao.on_days();
    state.asimov_tao_fine_mean.assign(state.tao.bins(), 0.0);
    state.asimov_tao_fine_variance.assign(state.tao.bins(), 0.0);
    std::vector<double> fine_off_variance(static_cast<std::size_t>(state.tao.bins()), 0.0);
    for (int i = 0; i < state.tao.bins(); ++i) {
        double signal = 0.0;
        for (int k = 0; k < state.tao_true_bins; ++k) signal += fine_operator(i,k)*native[k];
        const double background = state.tao.background_counts()[i]*time_ratio;
        const double mean = efficiency*signal+background;
        // The off measurement is an auxiliary sample with its own exposure.
        // It does not improve just because the reactor-on exposure increases.
        const double off_variance = background*state.tao_on_days/state.tao_off_days;
        if (!std::isfinite(mean) || mean<0.0 || !std::isfinite(off_variance) || off_variance<0.0)
            throw std::runtime_error("invalid Asimov count prediction");
        state.asimov_tao_fine_mean[i] = mean;
        state.asimov_tao_fine_variance[i] = std::max(mean,1.0)+off_variance;
        fine_off_variance[static_cast<std::size_t>(i)] = off_variance;
    }
    state.asimov_tao_truth = aggregate(state.asimov_tao_fine_mean,
        state.tao_fine_to_analysis,state.tao_analysis_bins);
    state.tao_measured = state.asimov_tao_truth;
    state.tao_background_prediction.counts = state.tao_background;
    state.tao_background_prediction.shape_variance = aggregate(
        fine_off_variance, state.tao_fine_to_analysis, state.tao_analysis_bins);
    state.tao_background_prediction.rate_prior = 0.0;
    const auto variance = aggregate(state.asimov_tao_fine_variance,
        state.tao_fine_to_analysis,state.tao_analysis_bins);
    state.tao_inverse_covariance.ResizeTo(state.tao_analysis_bins,state.tao_analysis_bins);
    state.tao_inverse_covariance.Zero();
    for (int i = 0; i < state.tao_analysis_bins; ++i) {
        const double direct_mean = efficiency*state.tao_source_signal[i]+state.tao_background[i];
        if (std::abs(direct_mean-state.tao_measured[i])>1e-10*(1.0+std::abs(direct_mean)))
            throw std::runtime_error("Asimov fine-to-analysis signal projection does not close");
        if (!(variance[i]>0.0) || !std::isfinite(variance[i]))
            throw std::runtime_error("Asimov TAO statistical weight is not positive");
        state.tao_inverse_covariance(i,i)=1.0/variance[i];
    }
}

void initialize_process() {
    char name[] = "JUNE_DDOSC2_JointOscSysPullScan";
    glbInit(name);
    glbDefineChiFunction(&chiJUNO_CNP_WithBkg, 7, "chiJUNO_CNP_WithBkg", nullptr);
}

void initialize_local(const Options& options, State& state) {
    jade::juno::initialize_juno_june(&glb_experiment_list[0], &glb_num_of_exps);
    apply_juno_response(state, {});
    append_tao_experiment(state);
    if (glbSetEnergyWindow(0, 0, options.chi_min*1.0e-3, options.chi_max*1.0e-3) != 0)
        throw std::runtime_error("failed to set full JUNO energy window");
    state.juno_days = options.data_mode == DataMode::Asimov
        ? options.juno_days.value_or(kPredictionDays) : state.inputs.live_days;
    state.tao_on_days = options.data_mode == DataMode::Asimov
        ? options.tao_on_days.value_or(kPredictionDays) : state.tao.on_days();
    state.tao_off_days = options.data_mode == DataMode::Asimov
        ? options.tao_off_days.value_or(kPredictionOffDays) : state.tao.off_days();
    // Background ROOT templates already contain their measured selection.
    const double background_exposure = state.juno_days / state.inputs.live_days;
    state.fit_inputs.live_days = state.juno_days;
    for (auto& component : state.fit_inputs.backgrounds)
        for (double& count : component) count *= background_exposure;
    for (int exp = 0; exp < 2; ++exp)
        if (glbSetRunningTime(exp, GLB_ALL, state.juno_days / 365.25) != 0)
            throw std::runtime_error("failed to set JUNO reactor exposure");
    state.reactor = read_reactor_input(state.inputs, joint::load_tao_reactor_group(options.tao_input));
    initialize_binning(state);
    state.source_grid = joint::make_source_flux_grid(options.flux, 0, state.tao_experiment);
    state.flux_bins = state.source_grid.bins();
    state.central = jade::juno::make_glb_params();
    state.base = jade::juno::make_glb_params();
    state.test = jade::juno::make_glb_params();
    define_nufit60(state.central.get(), state.oscillation);
    glbCopyParams(state.central.get(), state.base.get());
    glbCopyParams(state.central.get(), state.test.get());
    if (options.data_mode == DataMode::Asimov) initialize_asimov_observations(state);
}

void activate_led(const Options& options, State& state);

void prepare_reference(const Options& options, State& state) {
    auto reference_options = options;
    reference_options.seed_policy = SeedPolicy::Full;
    reference_options.max_function_calls = std::max(3000, options.max_function_calls);
    telemetry(state, "phase");
    int reference_ok = 1;
    if (state.rank == 0) {
        try { state.standard_profile = profile_with_minuit(reference_options, state, state.central.get()); }
        catch (const std::exception& error) {
            std::fprintf(stderr, "[standard] %s\n", error.what());
            reference_ok = 0;
        }
    }
    MPI_Bcast(&reference_ok, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (!reference_ok) throw std::runtime_error("master standard profile failed before broadcast");
    static_assert(std::is_trivially_copyable_v<ProfileResult>);
    MPI_Bcast(&state.standard_profile, sizeof(ProfileResult), MPI_BYTE, 0, MPI_COMM_WORLD);
    validate_reference(state.standard_profile);
    const auto& standard = state.standard_profile;
    state.chi2_standard = standard.chi2;
    if (!std::isfinite(standard.chi2) || standard.stable_seeds < 2
        || !std::isfinite(standard.edm) || standard.edm > kAdaptiveEdmThreshold
        || standard.flux_quality != 0
        || !std::isfinite(standard.seed_spread) || standard.seed_spread > kStableSeedSpread)
        throw std::runtime_error(std::format(
            "standard profile rejected: quality={} converged={} stable={} outlier={} EDM={} spread={}",
            standard.quality, standard.converged_seeds, standard.stable_seeds,
            standard.outlier_seeds, standard.edm, standard.seed_spread));
    if (standard.outlier_seeds > 0)
        std::fprintf(stderr,
            "[standard] excluded %d higher local-minimum seeds; stable basin has %d seeds, spread=%.6g\n",
            standard.outlier_seeds, standard.stable_seeds, standard.seed_spread);
    if (standard.stable_seeds < 2)
        std::fprintf(stderr, "[standard] only one formal seed converged; multiseed stability NOT established\n");
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == 0 && !options.spectra_output.empty())
        write_spectra(options.spectra_output, options, state, state.standard_profile.best_point, "standard");
    if (options.standard_only) return;
    activate_led(options, state);
}

void activate_led(const Options& options, State& state) {
    jade::led::register_probability_engine(); state.led_engine_registered = true;
    LED::CalProbability::SetEngineMode(LED::CalProbability::EngineMode::Vacuum);
    LED::CalProbability::SetModesCutoff(options.modes);
    state.central = jade::juno::make_glb_params();
    state.base = jade::juno::make_glb_params();
    state.test = jade::juno::make_glb_params();
    define_nufit60(state.central.get(), state.oscillation); define_led_defaults(state.central.get());
    glbCopyParams(state.central.get(), state.base.get());
    glbCopyParams(state.central.get(), state.test.get());
}

[[nodiscard]] auto exact_solution(const Options& options, const State& state,
                                  double dm21, double dm31) -> LED::CalProbability::VacuumMassSolution {
    const auto p = profile(options.scan_case, options.ordering);
    return LED::CalProbability::EvaluateVacuumMasses(state.radius, {p.c1r, p.c2r, p.c3r},
        state.mu * LED::CalProbability::mum_to_eVinv(state.radius), dm21, dm31);
}

[[nodiscard]] auto configure_point(const Options& options, State& state, double radius, double mu) -> Derived {
    const auto p = profile(options.scan_case, options.ordering);
    state.radius = radius; state.mu = mu;
    const double scale = LED::CalProbability::mum_to_eVinv(radius);
    const auto solution = exact_solution(options, state, state.oscillation.priors[2].mean,
                                        state.oscillation.engine_dm31());
    const bool valid = solution.status == LED::CalProbability::VacuumMassStatus::Success;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double m0sq = valid ? solution.mass_squared_R2[solution.reference_index] / (scale * scale) : nan;
    glbCopyParams(state.central.get(), state.base.get());
    glbSetOscParams(state.base.get(), radius, LED::CalProbability::GLB_R);
    glbSetOscParams(state.base.get(), p.c1r, LED::CalProbability::GLB_C1R);
    glbSetOscParams(state.base.get(), p.c2r, LED::CalProbability::GLB_C2R);
    glbSetOscParams(state.base.get(), p.c3r, LED::CalProbability::GLB_C3R);
    // This compatibility field does not drive the exact vacuum construction.
    glbSetOscParams(state.base.get(), valid ? m0sq : 0.0, LED::CalProbability::GLB_M0SQUARE);
    LED::CalProbability::SetReferenceLightestMuR(mu * scale);
    glbSetOscillationParameters(state.base.get());
    return {m0sq, valid ? solution.mu_R[0] : nan, valid ? solution.mu_R[1] : nan,
            valid ? solution.mu_R[2] : nan};
}

[[nodiscard]] auto valid_bulk() -> bool {
    std::array<double, 3> masses{}; std::array<double, 3> couplings{};
    return LED::CalProbability::vacuum_m0R_muR(masses, couplings);
}

[[nodiscard]] auto log_grid(const ScanAxis& axis, int index) -> double {
    if (axis.steps <= 1) return axis.min;
    return std::exp(std::log(axis.min) + static_cast<double>(index) * (std::log(axis.max) - std::log(axis.min)) / static_cast<double>(axis.steps - 1));
}

void pack_diagnostics(std::array<double, kResultLen>& row, const ProfileResult& fit,
                      bool central_reject, bool rescued) {
    const int d = kDiagnosticOffset;
    row[d] = static_cast<int>(fit.failure); row[d+1] = fit.inner_attempted;
    row[d+2] = fit.best_status; row[d+3] = fit.formal_seeds;
    row[d+4] = fit.stable_seeds; row[d+5] = fit.outlier_seeds;
    row[d+6] = fit.best_finite; row[d+7] = fit.best_usable;
    row[d+8] = fit.best_finite_edm; row[d+9] = fit.best_finite_seed;
    row[d+10] = central_reject; row[d+11] = rescued;
    for (int s = 0; s < kSeedCount; ++s) {
        const auto& seed = fit.seeds[s];
        const int offset = d + kDiagnosticCount + s * kSeedDiagnosticCount;
        const std::array<double, kSeedDiagnosticCount> values{
            double(seed.attempted), seed.chi2, seed.edm, double(seed.status),
            double(seed.calls), double(seed.formal), double(seed.usable), double(seed.inner_attempted)};
        std::copy(values.begin(), values.end(), row.begin() + offset);
    }
    for (int f = 0; f < kFailureCount; ++f)
        row[d + kDiagnosticCount + kSeedCount * kSeedDiagnosticCount + f] = fit.failure_counts[f];
}

[[nodiscard]] auto compute_point(int task, const Options& options, State& state, double radius, double mu) -> std::array<double, kResultLen> {
    state.task = task;
    telemetry(state, "point_start");
    const auto derived = configure_point(options, state, radius, mu);
    std::array<double, kResultLen> row{}; row.fill(std::numeric_limits<double>::quiet_NaN());
    row[0] = task; row[1] = radius; row[2] = mu; row[7] = state.chi2_standard;
    row[8] = derived.m0sq; row[9] = derived.mu1r; row[10] = derived.mu2r; row[11] = derived.mu3r; row[12] = 3.0;
    auto finish = [&state, &row]() { telemetry(state, "point_end"); return row; };
    const bool central_reject = !valid_bulk();
    auto start = state.standard_profile.best_point;
    const auto p = profile(options.scan_case, options.ordering);
    const bool inverted = options.ordering == joint::MassOrdering::IO;
    const auto box = LED::CalProbability::CheckVacuumMassFitBox(radius, {p.c1r, p.c2r, p.c3r},
        mu * LED::CalProbability::mum_to_eVinv(radius), 6.5e-5, 8.5e-5,
        inverted ? -3.0e-3 : 2.0e-3, inverted ? -2.0e-3 : 3.0e-3);
    if (box.status == LED::CalProbability::VacuumMassFitBoxStatus::NoFeasibleSolution) {
        ProfileResult rejected; rejected.failure = Failure::ProvenFitBoxEmpty;
        pack_diagnostics(row, rejected, central_reject, false);
        return finish();
    }
    bool rescued = false;
    if (exact_solution(options, state, start[2], start[3]).status != LED::CalProbability::VacuumMassStatus::Success
        && box.status == LED::CalProbability::VacuumMassFitBoxStatus::Feasible) {
        start[2] = box.feasible_dm21_eV2; start[3] = box.feasible_dm31_eV2;
        rescued = true;
    }
    const auto fit = profile_with_minuit(options, state, state.base.get(), &start);
    pack_diagnostics(row, fit, central_reject, rescued);
    row[12] = fit.quality; row[13] = fit.best_seed; row[14] = fit.converged_seeds;
    row[15] = fit.seed_spread; row[16] = fit.edm; row[17] = fit.calls;
    if (fit.inner_attempted) {
        row[27] = fit.flux_quality; row[28] = fit.flux_iterations; row[29] = fit.flux_stationarity;
    }
    if (!std::isfinite(fit.chi2)) return finish();
    row[3] = fit.chi2 - state.chi2_standard; row[4] = fit.chi2; row[5] = fit.chi2_juno; row[6] = fit.chi2_tao;
    const auto exact = exact_solution(options, state, fit.best_point[2], fit.best_point[3]);
    if (exact.status == LED::CalProbability::VacuumMassStatus::Success) {
        const double scale = LED::CalProbability::mum_to_eVinv(radius);
        row[8] = exact.mass_squared_R2[exact.reference_index] / (scale * scale);
        for (int i = 0; i < 3; ++i) row[9+i] = exact.mu_R[i];
    }
    row[18] = fit.best_point[0]; row[19] = fit.best_point[1]; row[20] = fit.best_point[2]; row[21] = fit.best_point[3];
    row[22] = fit.best_point[kOscCount];
    row[23] = fit.best_point[kOscCount + kJunoPullCount + kJunoResponsePullCount];
    row[24] = fit.best_point[kOscCount + kJunoPullCount + kJunoResponsePullCount + 1];
    row[25] = fit.best_point[kOscCount + kJunoPullCount + kJunoResponsePullCount + kTaoPullCount];
    row[26] = fit.best_point[kOscCount + kJunoPullCount + kJunoResponsePullCount + kTaoPullCount + 1];
    for (int j = 0; j < kDimension; ++j) row[kCoreResultLen + j] = fit.best_point[j];
    row[kDiagnosticOffset+12] = std::abs(fit.best_point[0] - .35) < 1e-5
        || std::abs(fit.best_point[0] - .75) < 1e-5 || std::abs(fit.best_point[1] - .10) < 1e-5
        || std::abs(fit.best_point[1] - .20) < 1e-5 || std::abs(fit.best_point[2] - 6.5e-5) < 1e-9
        || std::abs(fit.best_point[2] - 8.5e-5) < 1e-9 || std::abs(std::abs(fit.best_point[3]) - .002) < 1e-8
        || std::abs(std::abs(fit.best_point[3]) - .003) < 1e-8;
    return finish();
}

[[nodiscard]] auto compute(int task, const Options& options, State& state, const std::vector<ScanPoint>& points) -> std::array<double, kResultLen> {
    if (!points.empty()) return compute_point(task, options, state, points[static_cast<std::size_t>(task)].radius, points[static_cast<std::size_t>(task)].mu);
    return compute_point(task, options, state, log_grid(options.radius, task / options.mu.steps), log_grid(options.mu, task % options.mu.steps));
}


void write_model_metadata(std::ostream& out, const State& state) {
    const auto& options = *state.options;
    const auto& leakage = state.tao.leakage_diagnostics();
    out << "# data_mode=" << data_mode_name(options.data_mode)
        << std::format(" juno_days={} tao_on_days={} tao_off_days={}\n", state.juno_days,state.tao_on_days,state.tao_off_days);
    if (options.data_mode == DataMode::Asimov)
        out << "# truth=exact_standard_NuFit60_prior_centres eta_truth=0 detector_pull_truth=0 background_amplitude_truth=1 poisson_fluctuations=false TAO_variance_source=nominal_Asimov_fine_counts_plus_off_auxiliary\n";
    out << "# TAO_stat_model=pull-stat internal_FV_covariance_used=false statistic=CNP_with_off_background_shape_variance fine_bin_floor_before_rebin=true active_detector_pulls=11\n";
    out << std::format("# TAO_efficiency_nominal={} absolute_sigma={} relative_sigma={} source=standardized_TAO_input total_efficiency_applied_once=true efficiency_components_added=false\n",
        state.tao.efficiency(), state.tao.efficiency_sigma(), state.tao.efficiency_sigma()/state.tao.efficiency());
    out << "# TAO_IBD_model=Eprompt=Enu-0.784 approximation (no recoil/angular) physical_threshold=upstream_IBD_cross_section additional_threshold_cut=false flat_source_bin_overlap=true native_bin_MeV=0.005 external_IBD_matrix_used=false\n";
    out << "# TAO_ES_sigma=" << state.tao.energy_scale_relative_uncertainty()
        << " resolution_abc_prior=input_absolute_errors NL_modes=5 NL_unit_Gaussian_whitening_validation_pending=true\n";
    out << "# TAO_leakage_schema=" << leakage.schema << " selection_stage=" << leakage.selection_stage
        << " normalization=" << leakage.normalization_semantics
        << " selection_conditioned_ansatz=" << (leakage.selection_conditioned_ansatz ? "true" : "false") << '\n';
    out << "# TAO_MC_acceptance_multiplied=false extra_FV_acceptance_multiplied=false MC_covariance_in_chi2=false FV_shape_nuisance_added=false\n";
    out << "# TAO_flux_target_mass_FV_normalization_audit_pending=true scalar_efficiency_replaces_energy_dependent_selection=true complete_official_response_reproduction=false\n";
}

void write_parameters(const std::filesystem::path& path, const Options& options,
                      const State& state, const std::array<double, kDimension>& x,
                      std::string_view tag, double chi2) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("failed to create " + path.string());
    out << "# tag=" << tag << " dataset=" << dataset_name(options.dataset)
        << " ordering=" << joint::ordering_name(options.ordering) << " chi2=" << chi2 << "\n";
    out << "# prior=NuFit6.0_IC24_with_SK_split_Gaussian JUNO_information_overlap=false\n";
    out << "# source=https://www.nu-fit.org/sites/default/files/v60.tbl-parameters.pdf units=angles_rad,mass_splittings_eV2,masses_eV\n";
    write_model_metadata(out, state);
    out << "# name value\n";
    const std::array<std::string_view, kDimension> names{
        "theta12","theta13","dm21","dm31","juno_norm_z",
        "other_amplitude","inactive_1_amplitude","inactive_2_amplitude","lihe_amplitude","inactive_4_amplitude",
        "geo_amplitude","wr_amplitude","inactive_7_amplitude","bipo214_amplitude","juno_es_z",
        "juno_nl0","juno_nl1","juno_nl2","juno_nl3","juno_res_a","juno_res_b","juno_res_c",
        "tao_eff_z","tao_bg_z","tao_es_z","tao_res_a","tao_res_b","tao_res_c",
        "tao_nl0","tao_nl1","tao_nl2","tao_nl3","tao_nl4",
        "ts1_power_z","snf_disabled","noneq_disabled","ff235_disabled","ff238_disabled",
        "ff239_disabled","ff241_disabled","fe235","fe238","fe239","fe241"};
    for (int p = 0; p < kDimension; ++p)
        out << names[p] << ' ' << std::format("{:.12e}", x[p]) << '\n';
    out << "chi2_standard " << std::format("{:.12e}", state.chi2_standard) << '\n';
    out << "tao_efficiency " << std::format("{:.12e}", pulled_tao_efficiency(state,
        x[kOscCount + kJunoPullCount + kJunoResponsePullCount])) << '\n';
    if (state.last_flux) {
        out << "chi2_juno_data " << std::format("{:.12e}", state.last_flux->chi2_juno) << '\n';
        out << "chi2_tao_data " << std::format("{:.12e}", state.last_flux->chi2_tao) << '\n';
        out << "chi2_flux_prior " << std::format("{:.12e}", state.last_flux->prior) << '\n';
    }
}

void write_spectra(const std::filesystem::path& prefix, const Options& options, State& state,
                   const std::array<double, kDimension>& x, std::string_view tag,
                   const TVectorD* eta_override) {
    ObjectiveContext context{.state = &state, .dataset = options.dataset, .base_parameters = state.base.get()};
    const double chi2 = evaluate_joint(x.data(), context);
    if (!std::isfinite(chi2) || chi2 >= 1.0e12 || context.flux_quality != 0)
        throw std::runtime_error("cannot reconstruct " + std::string{tag} + " spectrum");
    const auto& problem = *state.last_problem;
    const auto& fit = *state.last_flux;
    const auto* eta = eta_override ? eta_override : &fit.eta;
    const auto* centers = glbGetBinCentersListPtr(0);
    const auto* widths = glbGetBinSizeListPtr(0);
    std::ofstream juno(prefix.string() + "_" + std::string{tag} + "_juno_spectra.tsv");
    std::ofstream tao(prefix.string() + "_" + std::string{tag} + "_tao_spectra.tsv");
    if (!juno || !tao) throw std::runtime_error("failed to create spectra output");
    juno << "# tag=" << tag << " dataset=" << dataset_name(options.dataset) << " chi2=" << chi2
         << " nominal=" << (eta_override ? "true" : "false") << "\n";
    write_model_metadata(juno, state);
    juno << "# E_lo_MeV E_hi_MeV data signal total_background total_prediction residual";
    for (auto name : joint::background_names) juno << ' ' << name;
    juno << '\n';
    for (int i = 0; i < state.juno_bins; ++i) {
        double signal = problem.juno_signal[i];
        for (int p = 0; p < state.flux_bins; ++p) signal += problem.juno_design(i, p) * (*eta)(p);
        double bkg_total = 0.0;
        std::array<double, joint::kBackgroundCount> bkg{};
        for (std::size_t b = 0; b < joint::kBackgroundCount; ++b) {
            bkg[b] = x[kOscCount + kJunoBackgroundOffset + b] * state.fit_inputs.backgrounds[b][i];
            bkg_total += bkg[b];
        }
        // Spectra are generated from the fit observation, not the source ROOT
        // on spectrum in prediction mode.
        const auto& fitted_data = state.fit_juno_data;
        const double prediction = signal + bkg_total;
        juno << std::format("{:.8e} {:.8e} {:.8e} {:.8e} {:.8e} {:.8e} {:.8e}",
                            1e3*(centers[i]-0.5*widths[i]), 1e3*(centers[i]+0.5*widths[i]),
                            fitted_data[i], signal, bkg_total, prediction,
                            prediction-fitted_data[i]);
        for (double value : bkg) juno << ' ' << std::format("{:.8e}", value);
        juno << '\n';
    }
    const double tao_eff = pulled_tao_efficiency(state,
        x[kOscCount + kJunoPullCount + kJunoResponsePullCount]);
    const double tao_bg_factor = 1.0 + state.tao.background_rate_sigma()
        * x[kOscCount + kJunoPullCount + kJunoResponsePullCount + 1];
    const auto* reactor = x.data() + kOscCount + kJunoPullCount + kJunoResponsePullCount + kTaoPullCount;
    const auto& tao_fission_fractions = state.reactor.juno_ts1_ff;
    const double tao_scale = tao_eff * isotope_weighted_reactor_factor(reactor, tao_fission_fractions, state.inputs.thermal_power_sigma);
    tao << "# tag=" << tag << " dataset=" << dataset_name(options.dataset) << " chi2=" << chi2
        << " nominal=" << (eta_override ? "true" : "false") << "\n";
    write_model_metadata(tao, state);
    tao << "# E_lo_MeV E_hi_MeV measured background signal total_prediction residual\n";
    for (int i = 0; i < state.tao_analysis_bins; ++i) {
        double signal = state.tao_source_signal[i];
        for (int p = 0; p < state.flux_bins; ++p) signal += state.tao_source_design(i,p) * (*eta)(p);
        signal *= tao_scale;
        const double bkg = tao_bg_factor * state.tao_background[i];
        const double prediction = signal + bkg;
        const double low = i == 0 ? state.tao_analysis_edges_mev.front() : state.tao_analysis_edges_mev[i];
        const double high = state.tao_analysis_edges_mev[i+1];
        tao << std::format("{:.8e} {:.8e} {:.8e} {:.8e} {:.8e} {:.8e} {:.8e}\n",
                           low, high, state.tao_measured[i], bkg, signal,
                           prediction, prediction-state.tao_measured[i]);
    }
    write_parameters(prefix.string() + "_" + std::string{tag} + "_parameters.tsv",
                     options, state, x, tag, chi2);
}

constexpr std::string_view kProfileColumns = "R mu delta_dataset chi2_dataset chi2_juno chi2_tao chi2_standard m0sq mu1R mu2R mu3R quality best_seed converged_seeds seed_spread edm calls fit_theta12 fit_theta13 fit_dm21 fit_dm31 fit_juno_norm_z fit_tao_eff_z fit_tao_bg_z fit_TS1_power_z fit_TS1_SNF_z flux_inner_quality flux_inner_iterations flux_inner_stationarity";

class ScanPointJournal {
public:
    using Executor = jade::mpi::TaskExecutor<kResultLen>;
    ScanPointJournal(const std::filesystem::path& path, std::span<const Options> groups,
                     const std::vector<ScanPoint>& points, int per_group,
                     const CacheJson& identity, const std::vector<double>& standard)
        : path_(path), per_group_(per_group) {
        if (!std::filesystem::create_directory(path_))
            throw std::runtime_error("scan checkpoint directory already exists: " + path_.string());
        jade::cache::sync_directory(path_.parent_path());
        coordinates_ = CacheJson::array();
        for (int i = 0; i < per_group_; ++i) {
            const auto& o = groups.front();
            coordinates_.push_back(points.empty()
                ? CacheJson::array({log_grid(o.radius, i / o.mu.steps), log_grid(o.mu, i % o.mu.steps)})
                : CacheJson::array({points[i].radius, points[i].mu}));
        }
        auto group_records = CacheJson::array();
        for (std::size_t i = 0; i < groups.size(); ++i) {
            const auto& o = groups[i];
            std::filesystem::create_directory(path_ / std::to_string(i));
            group_records.push_back({{"ordering", joint::ordering_name(o.ordering)},
                {"case", profile(o.scan_case, o.ordering).label}, {"dataset", dataset_name(o.dataset)},
                {"chi2_standard", standard.at(i)}});
        }
        jade::cache::sync_directory(path_);
        CacheJson meta{{"schema_version", 1}, {"row_size", kResultLen}, {"profile_columns", kProfileColumns},
                       {"groups", group_records}, {"coordinates", coordinates_}, {"reference_identity", identity},
                       {"rows_per_group", per_group_}, {"tail_factor", 2},
                       {"tail_idle_limit_seconds", groups.front().tail_idle_seconds},
                       {"row_sections", {{"profile_offset", 1}, {"pull_offset", kCoreResultLen},
                                         {"diagnostic_offset", kDiagnosticOffset}}},
                       {"seed_policy", groups.front().seed_policy == SeedPolicy::Adaptive ? "adaptive" : "full"}};
        identity_ = jade::cache::record_id(meta.dump());
        meta["identity"] = identity_;
        jade::cache::atomic_write(path_ / "scan.json", meta);
        std::fputs("[scan checkpoint] created\n", stderr);
    }

    void commit(const Executor::Result& row, int rank, double seconds) {
        const int id = static_cast<int>(row[0]);
        auto values = CacheJson::array();
        for (const auto v : row) {
            if (std::isfinite(v)) values.push_back(v);
            else values.push_back(std::isnan(v) ? "nan" : (v > 0 ? "inf" : "-inf"));
        }
        jade::cache::atomic_write(path_ / std::to_string(id / per_group_) / (std::to_string(id) + ".json"),
            {{"identity", identity_}, {"task", id}, {"local_task", id % per_group_},
             {"rank", rank}, {"seconds", seconds}, {"row", values}});
        ++committed_;
    }

    void timeout(const Executor::TailTimeout& limit, const std::vector<Executor::PendingPoint>& pending) const {
        auto missing = CacheJson::array();
        for (const auto& p : pending) {
            CacheJson record{{"task", p.task}, {"rank", p.rank}, {"seconds", p.seconds},
                             {"expired", limit.longest > 0 && p.seconds >= 2 * limit.longest}};
            if (p.task >= 0) {
                record["group_id"] = p.task / per_group_;
                record["local_task"] = p.task % per_group_;
                record["coordinate_R_um_mu_eV"] = coordinates_.at(p.task % per_group_);
            }
            missing.push_back(std::move(record));
        }
        jade::cache::atomic_write(path_ / "timeout.json", {{"identity", identity_}, {"committed", committed_},
            {"longest_completed_seconds", limit.longest}, {"limit_seconds", limit.longest > 0 ? CacheJson(2 * limit.longest) : CacheJson(nullptr)},
            {"point_expired", limit.point_expired}, {"idle_expired", limit.idle_expired},
            {"tail_idle_seconds", limit.idle_seconds}, {"tail_idle_limit_seconds", limit.idle_limit}, {"pending", missing}});
        std::fprintf(stderr, "ERROR: scan MPI tail timeout (%s); %d committed points\n",
                     limit.idle_expired ? "no checkpoint progress" : "point age", committed_);
    }
private:
    std::filesystem::path path_;
    int per_group_, committed_ = 0;
    std::string identity_;
    CacheJson coordinates_;
};

void write_results(const std::filesystem::path& path, const Options& options, const State& state,
                   const std::vector<std::array<double, kResultLen>>& rows) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("failed to create " + path.string());
    const auto p = profile(options.scan_case, options.ordering);
    if (options.data_mode == DataMode::Asimov) {
        std::ofstream truth(path.string()+".asimov.tsv");
        if (!truth) throw std::runtime_error("failed to create frozen Asimov observations");
        write_model_metadata(truth,state);
        truth << "# detector bin E_lo_MeV E_hi_MeV observation background variance\n";
        std::array<double,joint::kBackgroundCount> amplitudes{};
        for (std::size_t b = 0; b < joint::kBackgroundCount; ++b)
            amplitudes[b] = state.fit_inputs.background_slot_active[b] ? 1.0 : 0.0;
        const auto background=joint::background_prediction(state.fit_inputs,amplitudes);
        for (int i=0;i<state.juno_bins;++i)
            truth << std::format("juno {} {:.12e} {:.12e} {:.12e} {:.12e} nan\n",i,
                state.juno_edges_mev[i],state.juno_edges_mev[i+1],state.asimov_juno_truth[i],background.counts[i]);
        for (int i=0;i<state.tao.bins();++i)
            truth << std::format("tao_fine {} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e}\n",i,
                state.tao.data_edges_mev()[i],state.tao.data_edges_mev()[i+1],state.asimov_tao_fine_mean[i],
                state.tao.background_counts()[i]*state.tao_on_days/state.tao.on_days(),state.asimov_tao_fine_variance[i]);
        for (int i=0;i<state.tao_analysis_bins;++i)
            truth << std::format("tao {} {:.12e} {:.12e} {:.12e} {:.12e} {:.12e}\n",i,
                state.tao_analysis_edges_mev[i],state.tao_analysis_edges_mev[i+1],state.asimov_tao_truth[i],
                state.tao_background[i],1.0/state.tao_inverse_covariance(i,i));
    }

    out << "# schema_version=3 numeric_columns=29 dataset=" << dataset_name(options.dataset)
        << " ordering=" << joint::ordering_name(options.ordering)
        << " independent_profile=true JUNO+TAO 2026 source profile\n";
    out << "# engine=vacuum standard_engine=vacuum manual_refresh_density_scale=0 minimizer=ROOT_Minuit2_Migrad\n";
    out << "# shared_osc=theta12,theta13,dm21,dm31 prior=NuFit6.0_IC24_with_SK_split_Gaussian "
        << "JUNO_information_overlap=false\n";
    out << "# prior_source=https://www.nu-fit.org/sites/default/files/v60.tbl-parameters.pdf "
        << "native_variable_A=dm3l_sign_NO_positive_dm31_IO_negative_dm32 fixed_sin2theta23="
        << state.oscillation.sin2_theta23 << "_fixed_delta_cp_deg=" << state.oscillation.delta_cp_deg << "\n";
    out << std::format("# JUNO_norm_sigma={} ES_sigma={} active_backgrounds=lihe,geo,wr,bipo214,other Geo_free_nonnegative={}\n",
        state.inputs.norm_sigma, options.detector.juno_energy_scale_relative_uncertainty,
        state.inputs.active_rate_errors[static_cast<std::size_t>(joint::Background::Geo)] == 0.0);
    out << std::format("# background_shape_ref_MeV=0.1 shape_sigmas_by_slot={} Geo_ThU_mode_not_added=true\n",
        state.inputs.active_shape_errors);
    out << "# JUNO_response=standalone_physical_NL resolution_abc_prior=input_absolute_errors NL_energy_extrapolation=linear\n";
    write_model_metadata(out, state);
    out << std::format("# TAO_background_rate_sigma={} response=pre_counts_IBD_leakage_pulled_NL_resolution\n",
                       state.tao.background_rate_sigma());
    out << std::format("# TAO_leakage_kernel=W_over_D_all_Y denominator={} ordinary_retained={} y_overflow={} MC_covariance_in_chi2=false\n",
        state.tao.leakage_diagnostics().denominator_sumw, state.tao.leakage_diagnostics().ordinary_retained,
        state.tao.leakage_diagnostics().y_overflow);
    out << std::format("# unsupported_input_loss_threshold={} unsupported_loss_policy=drop_with_ledger no_yflow_reassignment=true\n",
        options.unsupported_input_loss_threshold);
    out << "# failure_reasons="; for (const auto name : kFailureNames) out << name << ','; out << "\n";
    out << "# diagnostics_sidecar_suffix=.diagnostics.tsv schema_version=1\n";
    out << "# shared_TS1_power_sigma=" << state.inputs.thermal_power_sigma
        << " SNF_NonEq_FF_pulls=fixed_zero fission_energy_rate_approximation=retained\n";
    const double near_power_gw = state.reactor.ts1_fraction > 0.0
        ? state.reactor.ts1_power / state.reactor.ts1_fraction : 0.0;
    out << std::format("# TS1_power_GW={} JUNO_near_power_GW={} TS1_near_fraction={} distant_TS1_power_dependence=none\n",
                       state.reactor.ts1_power, near_power_gw, state.reactor.ts1_fraction);
    out << std::format("# shared_flux_prior={} scale={} source_MeV={}..{} width={} reference_width={} tail_start={} tail_sigma={} active_parameters={}\n",
        options.flux.model
            ? (options.flux.isotope_envelope ? "isotope_model_envelope_5percent_10percent" : "two_tier_5percent_50percent")
            : "constant",
        options.flux.scale, options.flux.min_mev, options.flux.max_mev, options.flux.width_mev,
        options.flux.reference_width_mev, options.flux.tail_start_mev, options.flux.tail_sigma, state.flux_bins);
    out << "# flux_prior_is_model_not_measured_covariance=true source_columns_before_oscillation_response=true fixed_outside_support_preserved=true eta_greater_than_minus_one=true\n";
    out << "# inner_profile=true_CNP_analytic_gradient_Armijo stationarity_tolerance=1e-8 max_iterations=200\n";
    out << "# signal_normalization=DD_AEDL_norm near_energy_weight_replaced_by_pre_integral_preserving_constant no_extra_ROOT_efficiency_multiplication=true\n";
    out << std::format("# JUNO_raw_counts={} fit_counts={} raw_live_days={} fit_live_days={} efficiency_metadata={}\n",
                       std::accumulate(state.inputs.data_counts.begin(),state.inputs.data_counts.end(),0.0),
                       std::accumulate(state.fit_juno_data.begin(),state.fit_juno_data.end(),0.0),
                       state.inputs.live_days,state.juno_days,state.inputs.efficiency);
    out << std::format("# JUNO_window_MeV={}..{}\n",
                       options.chi_min, options.chi_max);

    out << std::format("# case={} dataset={} c1R={} c2R={} c3R={} modes={} grid={} standard_dataset_profile={:.10e}\n", p.label, dataset_name(options.dataset), p.c1r, p.c2r, p.c3r,
                       options.modes, options.points_file.empty() ? "regular_log" : "points_file", state.chi2_standard);
    out << std::format("# standard_quality={} standard_EDM={:.12g} standard_converged_seeds={} standard_calls={} standard_budget_per_seed={} required_EDM={} standard_flux_quality={} standard_flux_stationarity={:.12g}\n",
                       state.standard_profile.quality, state.standard_profile.edm, state.standard_profile.converged_seeds,
                       state.standard_profile.calls, std::max(3000, options.max_function_calls), kAdaptiveEdmThreshold,
                       state.standard_profile.flux_quality, state.standard_profile.flux_stationarity);
    out << "# mpi_scheduler=dedicated_rank0_for_multirank serial_fallback=true\n";
    out << std::format("# seed_policy={} seeds={} max_calls_per_seed={} stable_seed_spread={} adaptive_edm={} adaptive_delta_chi2={}\n",
                       options.seed_policy == SeedPolicy::Adaptive ? "adaptive" : "full", kSeedCount, options.max_function_calls,
                       kStableSeedSpread, kAdaptiveEdmThreshold, kAdaptiveDeltaChi2Maximum);
    out << std::format("# quality: 0=usable_basin_repeated 1=single_usable_or_call_limited_with_edm<={} 2=finite_nonconverged 3=failed_or_invalid_not_inner_failure_proof\n",
                       kUsableCallLimitedEdm);
    out << "# columns: " << kProfileColumns << '\n';
    std::ofstream pulls(path.string() + ".pulls.tsv");
    if (!pulls) throw std::runtime_error("failed to create pull diagnostics");
    pulls << "# task R mu quality theta12 theta13 dm21 dm31 JUNO_norm_z";
    for (auto name : joint::background_names) pulls << ' ' << name << "_amplitude";
    pulls << " JUNO_ES_z NL0 NL1 NL2 NL3 JUNO_resA JUNO_resB JUNO_resC"
             " TAO_eff TAO_bg_z TAO_ES TAO_resA TAO_resB TAO_resC TAO_NL0 TAO_NL1 TAO_NL2 TAO_NL3 TAO_NL4"
             " TS1_power SNF_disabled NonEq_disabled FF235_disabled FF238_disabled FF239_disabled FF241_disabled"
             " FE235 FE238 FE239 FE241\n";
    std::ofstream diagnostics(path.string() + ".diagnostics.tsv");
    if (!diagnostics) throw std::runtime_error("failed to create diagnostics sidecar");
    diagnostics << "# schema_version=1 grid_node_failure_certificates_only=true "
                   "no_inference_from_quality3_or_central_reject=true\n";
    diagnostics << "task R mu quality failure_reason inner_attempted best_status formal_seeds stable_seeds outlier_seeds"
                   " best_finite best_usable best_finite_edm best_finite_seed central_invalid rescued_seed boundary_flag";
    for (int s = 0; s < kSeedCount; ++s)
        diagnostics << std::format(" seed{}_attempted seed{}_chi2 seed{}_edm seed{}_status seed{}_calls seed{}_formal seed{}_usable seed{}_inner",
                                   s, s, s, s, s, s, s, s);
    for (const auto name : kFailureNames) diagnostics << " failure_" << name;
    diagnostics << '\n';
    for (const auto& row : rows) {
        for (int i = 1; i < kCoreResultLen; ++i)
            out << std::format("{:.10e}{}", row[static_cast<std::size_t>(i)], i + 1 == kCoreResultLen ? '\n' : ' ');
        pulls << std::format("{:.0f} {:.10e} {:.10e} {:.0f}", row[0], row[1], row[2], row[12]);
        for (int p = 0; p < kDimension; ++p) pulls << std::format(" {:.10e}", row[kCoreResultLen + p]);
        pulls << '\n';
        const int d = kDiagnosticOffset;
        const auto reason = row[d] >= 0.0 && row[d] < kFailureCount
            ? kFailureNames[static_cast<int>(row[d])] : "unknown";
        diagnostics << std::format("{:.0f} {:.10e} {:.10e} {:.0f} {} {:.0f} {:.0f} {:.0f} {:.0f} {:.0f} {:.10e} {:.10e} {:.10e} {:.0f} {:.0f} {:.0f} {:.0f}",
            row[0], row[1], row[2], row[12], reason, row[d+1], row[d+2], row[d+3], row[d+4], row[d+5],
            row[d+6], row[d+7], row[d+8], row[d+9], row[d+10], row[d+11], row[d+12]);
        for (int s = 0; s < kSeedCount; ++s) {
            const int offset = d + kDiagnosticCount + s * kSeedDiagnosticCount;
            for (int j = 0; j < kSeedDiagnosticCount; ++j)
                diagnostics << std::format(" {:.10e}", row[offset + j]);
        }
        for (int f = 0; f < kFailureCount; ++f)
            diagnostics << std::format(" {:.0f}", row[d + kDiagnosticCount + kSeedCount * kSeedDiagnosticCount + f]);
        diagnostics << '\n';
    }
}

void write_selection(const std::filesystem::path& prefix, bool usable, bool finite,
                     double best_usable_chi2, double best_finite_chi2) {
    std::ofstream out(prefix.string() + "_selection.tsv");
    if (!out) throw std::runtime_error("failed to create spectra selection metadata");
    out << "# schema_version=1 best_usable=quality0_or_quality1_edm<=1e-2 best_finite=lowest_recomputed_finite\n";
    out << "ddosc_best_available " << (usable ? 1 : 0) << '\n';
    out << "best_finite_available " << (finite ? 1 : 0) << '\n';
    out << "best_usable_chi2 " << std::format("{:.12e}", best_usable_chi2) << '\n';
    out << "best_finite_chi2 " << std::format("{:.12e}", best_finite_chi2) << '\n';
}


void run_checks(State& state) {
    for (int exp : {0, 1}) {
        const int bins = glbGetNumberOfSamplingPoints(exp);
        for (int pos = 0; pos < 4; ++pos) {
            const int channel = glbGetChannelInRule(exp, 0, pos, GLB_SIG);
            const auto* weights = glbGetEfficiencyPtr(exp, channel, GLB_PRE);
            if (!weights || bins <= 0 || !std::all_of(weights, weights + bins,
                    [](double weight) { return weight == 1.0; }))
                throw std::runtime_error("Expected unit pre-smearing signal weights for both JUNO reactor groups");
        }
    }
    std::puts("PASS JUNO near and distant signal channels use unit pre-smearing weights");
    std::array<double, kDimension> x{};
    x[0] = std::asin(std::sqrt(state.oscillation.priors[0].mean));
    x[1] = std::asin(std::sqrt(state.oscillation.priors[1].mean));
    x[2] = state.oscillation.priors[2].mean; x[3] = state.oscillation.engine_dm31();
    for (std::size_t b = 0; b < joint::kBackgroundCount; ++b)
        x[kOscCount + kJunoBackgroundOffset + b] = state.inputs.background_slot_active[b] ? 1.0 : 0.0;
    ObjectiveContext context{.state = &state, .dataset = state.dataset, .base_parameters = state.central.get()};
    const double value = evaluate_joint(x.data(), context);
    if (!std::isfinite(value) || value >= 1.0e12 || context.flux_quality != 0)
        throw std::runtime_error("nominal joint inner profile check failed");
    auto check = [](bool condition, const char* message) {
        if (!condition) throw std::runtime_error(message);
        std::printf("PASS %s\n", message);
    };
    if (state.options->data_mode == DataMode::Asimov) {
        check(std::abs(value)<1e-8, "nominal Asimov total objective closes to zero without rebasing");
        double eta_max=0.0;
        for (int p=0;p<state.last_flux->eta.GetNrows();++p)
            eta_max=std::max(eta_max,std::abs(state.last_flux->eta(p)));
        check(eta_max<1e-8 && state.last_flux->prior<1e-12,
              "Asimov truth has zero profiled source pulls and penalty");
        check(state.fit_juno_data == state.asimov_juno_truth
                && state.tao_measured == state.asimov_tao_truth,
              "Asimov observations remain frozen before nuisance checks");
        double variance_error=0.0;
        for (int i=0;i<state.tao.bins();++i) {
            const double background=state.tao.background_counts()[i]*state.tao_on_days/state.tao.on_days();
            const double expected=std::max(state.asimov_tao_fine_mean[i],1.0)
                + background*state.tao_on_days/state.tao_off_days;
            variance_error=std::max(variance_error,std::abs(expected-state.asimov_tao_fine_variance[i])/(1.0+expected));
        }
        check(variance_error<1e-12,"Asimov TAO variance uses future on counts and independent off exposure");
        const double juno_ratio=state.juno_days/state.inputs.live_days;
        double background_error=0.0;
        for (std::size_t b=0;b<joint::kBackgroundCount;++b)
            for (int i=0;i<state.juno_bins;++i)
                background_error=std::max(background_error,std::abs(state.fit_inputs.backgrounds[b][i]
                    -state.inputs.backgrounds[b][i]*juno_ratio));
        check(background_error<1e-9,"JUNO selected backgrounds scale with effective exposure once");
    }
    check(state.ew_low>=1 && state.ew_high>=state.ew_low && state.ew_high<state.juno_bins,
          "configured JUNO window is valid and excludes artificial zero bin");
    if (state.options->chi_min==0.7 && state.options->chi_max==12.0)
        check(state.ew_high==state.juno_bins-1,"default full JUNO window reaches 12 MeV");
    const double expected_ts1_fraction = state.reactor.ts1_power / state.inputs.juno_near_reactor.thermal_power_gw;
    check(std::abs(state.reactor.ts1_fraction - expected_ts1_fraction) < 1e-12, "TS1 near-source power weight");
    refresh_rates();
    for (int exp = 0; exp < glb_num_of_exps; ++exp) {
        const auto* experiment = glb_experiment_list[exp];
        for (int p = 0; p < experiment->psteps; ++p)
            check(experiment->densitybuffer[p] == 0.0, "runtime density buffer after manual refresh = zero");
    }
    check(glbGetDensityParams(state.test.get(), 0) == 0.0, "standard parameter density scale = zero");
    for (int exp = 0; exp < 2; ++exp) {
        const auto& source = exp == 0 ? state.near_source : state.distant_source;
        const auto* fitted = glbGetSignalFitRatePtr(exp, 0);
        double error = 0.0, scale = 0.0;
        for (int i = 0; i < state.juno_bins; ++i) {
            error = std::max(error, std::abs(source.baseline[i] - fitted[i]));
            scale = std::max(scale, std::abs(fitted[i]));
        }
        std::printf("JUNO_response_closure exp=%d scaled_error=%.12g\n", exp, error/(1.0+scale));
        check(error < 1.0e-8*(1.0+scale), "source baseline reproduces independent GLoBES signal folding");
    }
    const auto native = joint::read_globes_pre_signal(state.tao_experiment, 0);
    double closure_error = 0.0, closure_scale = 0.0;
    for (int i = 0; i < state.tao_analysis_bins; ++i) {
        double recovered = 0.0;
        for (int p = 0; p < state.flux_bins; ++p) recovered += state.tao_source_design(i, p);
        for (int k = 0; k < state.tao_true_bins; ++k)
            if (state.source_grid.bin(state.tao_true_centers_mev[k]) < 0)
                recovered += state.tao_operator(i,k)*native[k];
        closure_error = std::max(closure_error, std::abs(recovered-state.tao_source_signal[i]));
        closure_scale = std::max(closure_scale, std::abs(state.tao_source_signal[i]));
    }
    check(closure_error < 1e-8*(1.0+closure_scale), "TAO source columns plus fixed outside contribution close");
    {
        std::vector<double> expected_variance(state.tao_analysis_bins, 0.0);
        const auto& data = state.tao.data_counts();
        const auto& off_variance = state.tao.background_stat_variance();
        const auto& fine_cov = state.tao.raw_covariance();
        const int n = state.tao.bins();
        double diagonal_error = 0.0;
        for (int i = 0; i < n; ++i) {
            const double variance = state.options->data_mode == DataMode::Asimov
                ? state.asimov_tao_fine_variance[i] : std::max(data[i], 1.0) + off_variance[i];
            if (state.options->data_mode == DataMode::Real)
                diagonal_error = std::max(diagonal_error,
                    std::abs(fine_cov[static_cast<std::size_t>(i)*n+i]-variance)/(1.0+variance));
            const int j = state.tao_fine_to_analysis[i];
            if (j >= 0) expected_variance[j] += variance;
        }
        check(diagonal_error < 1e-12, "TAO stat diagonal derived from on/off counts");
        double maximum = 0.0;
        for (int i = 0; i < state.tao_analysis_bins; ++i)
            for (int j = 0; j < state.tao_analysis_bins; ++j) {
                const double expected = i == j ? 1.0/expected_variance[i] : 0.0;
                maximum = std::max(maximum, std::abs(state.tao_inverse_covariance(i,j)-expected));
            }
        check(maximum < 1e-12, "TAO pull-stat rebin preserves fine-bin floor and has no FV correlations");
        check(pulled_tao_efficiency(state, 0.0) == state.tao.efficiency()
                && std::abs(pulled_tao_efficiency(state, 1.0) - state.tao.efficiency()
                          - state.tao.efficiency_sigma()) < 1e-14,
              "TAO total efficiency uses standardized nominal and absolute prior; no component pulls");
        check(state.last_problem->tao_use_cnp
                && state.tao_background_prediction.counts == state.tao_background,
              "TAO pull-stat evaluates CNP statistic with reactor-off background variance");
    }
    if (state.options->flux.model && !state.options->flux.isotope_envelope) {
        double prior_error = 0.0;
        for (int k = 0; k < state.flux_bins; ++k) {
            const auto idx = static_cast<std::size_t>(k);
            const double width = state.source_grid.edges_mev[idx + 1] - state.source_grid.edges_mev[idx];
            const double center = state.source_grid.edges_mev[idx] + 0.5 * width;
            const double base = center > state.options->flux.tail_start_mev
                ? state.options->flux.tail_sigma : state.options->flux.constant_sigma;
            const double expected = base * state.options->flux.scale
                * std::sqrt(state.options->flux.reference_width_mev / width);
            prior_error = std::max(prior_error, std::abs(state.source_grid.sigmas[idx] - expected));
        }
        check(prior_error < 1e-15, "two-tier source prior matches manuscript 5%/50% regularization");
    }
    const int tao_offset = kOscCount+kJunoPullCount+kJunoResponsePullCount;
    int active = 0;
    for (int p = 0; p < kTaoPullCount; ++p)
        if (!parameter_fixed_value(Dataset::Joint, tao_offset+p, &state.inputs)) ++active;
    check(active == 11 && !parameter_fixed_value(Dataset::Joint, tao_offset+1, &state.inputs).has_value(),
          "TAO has eleven active pulls including background rate pull");
    const auto nominal_signal = state.last_problem->juno_signal;
    const auto distant_baseline = state.distant_source.baseline;
    const auto nominal_sigmas = state.source_grid.sigmas;
    const int reactor_offset = kOscCount+kJunoPullCount+kJunoResponsePullCount+kTaoPullCount;
    x[reactor_offset] = .2;
    const double power_value = evaluate_joint(x.data(), context);
    check(power_value < 1e12, "TS1 power perturbation remains evaluable");
    double power_error = 0.0;
    for (int i = 0; i < state.juno_bins; ++i) {
        const double expected = .2*state.inputs.thermal_power_sigma*state.reactor.ts1_fraction*state.near_source.baseline[i];
        power_error = std::max(power_error, std::abs(state.last_problem->juno_signal[i]-nominal_signal[i]-expected));
    }
    check(power_error < 1e-8, "TS1 derivative acts only on near baseline");
    check(state.distant_source.baseline == distant_baseline, "TS1 power leaves distant baseline unchanged");
    x[reactor_offset+3] = 1.0;
    check(std::abs(evaluate_joint(x.data(), context)-power_value) < 1e-8, "disabled FF rate perturbation has no effect");
    x[reactor_offset+3] = 0.0;
    x[reactor_offset-kTaoPullCount+1] = 1.0;
    const double bg_pull_value = evaluate_joint(x.data(), context);
    if (uses_tao(state.dataset))
        check(bg_pull_value < 1e12 && std::abs(bg_pull_value - power_value) > 1e-6,
              "active TAO background rate pull scales TAO background and adds unit-Gaussian penalty");
    else
        check(std::abs(bg_pull_value - power_value) < 1e-8,
              "inactive TAO background rate pull leaves JUNO-only objective unchanged");
    x[reactor_offset-kTaoPullCount+1] = 0.0;
    x[reactor_offset] = 0.0;
    check(std::abs(evaluate_joint(x.data(), context)-value) < 1e-8, "nominal objective restored without cache dependence");
    check(state.source_grid.sigmas == nominal_sigmas, "source prior independent of rate nuisance perturbations");
    {
        const auto nominal_background = state.tao_background;
        const auto nominal_operator = TMatrixD(state.tao_operator);
        const auto inverse = TMatrixD(state.tao_inverse_covariance);
        for (const double pull : {-1.0, 1.0}) {
            x[tao_offset] = pull;
            check(evaluate_joint(x.data(), context)<1e12, "efficiency perturbation remains evaluable");
            const double scale = pulled_tao_efficiency(state, pull);
            std::vector<double> signal(static_cast<std::size_t>(state.tao_analysis_bins), 0.0);
            for (int i = 0; i < state.tao_analysis_bins; ++i) {
                double s = state.tao_source_signal[i];
                for (int p = 0; p < state.flux_bins; ++p)
                    s += state.tao_source_design(i,p) * state.last_flux->eta(p);
                signal[static_cast<std::size_t>(i)] = scale * s;
            }
            const double direct = joint::cnp_statistic(
                signal, state.tao_measured, state.tao_background_prediction,
                0, state.tao_analysis_bins - 1);
            if (uses_tao(state.dataset))
                check(std::abs(direct-state.last_flux->chi2_tao)<1e-7*(1.0+direct),
                      "efficiency-scaled postfit signal agrees with TAO objective");
            else
                check(std::abs(evaluate_joint(x.data(), context)-value)<1e-8,
                      "inactive TAO efficiency pull leaves JUNO-only objective unchanged");
            check(state.tao_background == nominal_background, "efficiency does not scale off background");
            double error = 0.0;
            for (int i = 0; i < nominal_operator.GetNrows(); ++i)
                for (int j = 0; j < nominal_operator.GetNcols(); ++j)
                    error = std::max(error,std::abs(nominal_operator(i,j)-state.tao_operator(i,j)));
            for (int i = 0; i < inverse.GetNrows(); ++i)
                for (int j = 0; j < inverse.GetNcols(); ++j)
                    error = std::max(error,std::abs(inverse(i,j)-state.tao_inverse_covariance(i,j)));
            check(error<1e-14, "efficiency pull leaves response operator and statistical weights unchanged");
        }
        x[tao_offset] = 0.0;
        check(std::abs(evaluate_joint(x.data(), context)-value)<1e-8,
              "nominal objective restored after efficiency checks");
    }
    TVectorD eta(state.flux_bins), gradient(state.flux_bins);
    for (int p = 0; p < state.flux_bins; ++p) eta(p) = .01*std::sin(.37*p);
    (void)joint::flux_objective(*state.last_problem, eta, &gradient);
    double maximum = 0.0;
    const double h = 1.0e-5;
    for (int p = 0; p < state.flux_bins; ++p) {
        TVectorD plus = eta, minus = eta; plus(p) += h; minus(p) -= h;
        const double finite = (joint::flux_objective(*state.last_problem, plus)
                            - joint::flux_objective(*state.last_problem, minus))/(2*h);
        maximum = std::max(maximum, std::abs(finite-gradient(p))/(1+std::abs(finite)));
    }
    std::printf("gradient_scaled_max_error=%.12g\n", maximum);
    check(maximum < 1.0e-5, "analytic flux gradient vs central finite difference");
    check(state.last_tao_direct_error < 1.0e-7*(1.0+state.last_flux->chi2_tao), "TAO quadratic matches independent residual evaluation");
    check(state.last_flux->stationarity <= 1.0e-8, "true CNP inner stationary");
    std::printf("native_sampling_TAO bins=%d min=%.12g max=%.12g\n", state.tao_true_bins,
                state.tao_true_edges_mev.front(), state.tao_true_edges_mev.back());
    std::printf("nominal_chi2=%.12g juno=%.12g tao=%.12g flux_prior=%.12g inner_iterations=%d\n",
                value, state.last_flux->chi2_juno, state.last_flux->chi2_tao, state.last_flux->prior, state.last_flux->iterations);
    std::printf("input_schema=standardized_JUNO_TAO signal_normalization=DD_AEDL_norm\n");
}

void write_best_spectra(const Options& options, State& state,
                        const std::vector<std::array<double, kResultLen>>& rows) {
            if (!options.spectra_output.empty()) {
                // lowest recomputed finite and lowest usable (quality 0/1 with
                // accepted EDM) are tracked separately; nothing is fabricated.
                std::optional<std::size_t> best_usable, best_finite;
                for (std::size_t i = 0; i < rows.size(); ++i) {
                    if (!std::isfinite(rows[i][4])) continue;
                    if (!best_finite || rows[i][4] < rows[*best_finite][4]) best_finite = i;
                    const bool usable = rows[i][12] == 0.0 || (rows[i][12] == 1.0 && rows[i][16] <= kUsableCallLimitedEdm);
                    if (usable && (!best_usable || rows[i][4] < rows[*best_usable][4])) best_usable = i;
                }
                write_selection(options.spectra_output, best_usable.has_value(), best_finite.has_value(),
                    best_usable ? rows[*best_usable][4] : std::numeric_limits<double>::quiet_NaN(),
                    best_finite ? rows[*best_finite][4] : std::numeric_limits<double>::quiet_NaN());
                for (const auto& [tag, chosen] : {std::pair{std::string_view{"ddosc_best"}, best_usable},
                                                  std::pair{std::string_view{"ddosc_best_finite"}, best_finite}}) {
                    if (!chosen) continue;
                    const auto& row = rows[*chosen];
                    std::array<double, kDimension> point{};
                    for (int p = 0; p < kDimension; ++p) point[p] = row[kCoreResultLen + p];
                    (void)configure_point(options, state, row[1], row[2]);
                    write_spectra(options.spectra_output, options, state, point, tag);
                }
                if (!best_usable && best_finite)
                    std::fprintf(stderr, "[spectra] no usable point; best_finite chi2 recorded but not accepted as fit\n");
                std::puts("Spectra written");
            }
}

template<class Reevaluate>
void publish_reference_cache(const std::filesystem::path& output, const CacheJson& identity,
                             const std::vector<SeedFits>& fits,
                             Reevaluate&& reevaluate) {
    CacheJson entries = CacheJson::array();
    for (int g = 0; g < static_cast<int>(fits.size()); ++g) {
        auto result = reduce_profile_seeds(fits[g], SeedPolicy::Full, true);
        reevaluate(g, result);
        validate_reference(result);
        entries.push_back({{"group_id",g},{"group",identity.at("groups")[g]},{"profile",profile_json(result)}});
    }
    const CacheJson document{{"schema_version",1},{"identity",identity},{"references",entries},
        {"references_id",jade::cache::record_id(entries.dump())}};
    // Validate canonical serialization before the only publication step.
    (void)parse_references(document, identity);
    jade::cache::atomic_write(output, document);
}

// One State owns all process-global GLoBES-dependent resources at a time.
// Destroy its parameter handles before clearing the experiment list/engine.
int run_batch(const Options& shared, jade::mpi::TaskExecutor<kResultLen>& executor) {
    const auto cwd = std::filesystem::current_path();
    const bool preparing = !shared.prepare_references.empty();
    const auto output = preparing ? cwd / shared.prepare_references : std::filesystem::path{};
    std::vector<Options> groups;
    groups.reserve(shared.batch_groups.size());
    const auto points = shared.points_file.empty() || preparing ? std::vector<ScanPoint>{}
        : load_scan_points(shared.points_file);
    const auto count = preparing ? kSeedCount : points.empty()
        ? static_cast<long long>(shared.radius.steps) * shared.mu.steps
        : static_cast<long long>(points.size());
    if (count > std::numeric_limits<int>::max() / static_cast<long long>(shared.batch_groups.size()))
        throw std::runtime_error("total task count exceeds MPI int range");
    const int per_group = static_cast<int>(count);
    const int total = per_group * static_cast<int>(shared.batch_groups.size());
    for (const auto& group : shared.batch_groups) {
        auto o = shared;
        o.ordering = group.ordering; o.scan_case = group.scan_case; o.dataset = group.dataset;
        o.output_prefix = group.output_prefix; o.spectra_output = group.spectra_output;
        // Resolve relative output names before switching into the assets directory.
        o.output_prefix = (cwd / o.output_prefix).string();
        o.group_id = static_cast<int>(groups.size()); o.task_offset = o.group_id * per_group;
        groups.push_back(std::move(o));
    }
    auto aggregate = [&](std::string_view event, int done) {
        if (executor.is_master())
            emit_telemetry(shared, executor.rank(), -1, event, -1, 0, done, total, true);
    };
    aggregate("batch_start", 0);
    if (shared.telemetry_check) {
        auto synthetic = [&](int task) {
            const int group = task / per_group, local = task % per_group;
            emit_telemetry(groups[group], executor.rank(), local, "point_start");
            // The first group's last task deliberately outlives dispatch into group 2.
            std::this_thread::sleep_for(std::chrono::milliseconds(
                group == 0 && local == per_group - 1 ? 350 : 15));
            emit_telemetry(groups[group], executor.rank(), local, "point_end");
            std::array<double, kResultLen> row{}; row[0] = task; return row;
        };
        if (executor.is_master()) {
            const auto rows = executor.run_master(total, synthetic, [&](const auto& progress) {
                aggregate("master_progress", progress.completed);
            });
            if (static_cast<int>(rows.size()) != total) throw std::runtime_error("synthetic batch lost tasks");
            for (const auto& o : groups)
                emit_telemetry(o, executor.rank(), -1, "output_end", -1, 0, per_group, per_group);
            aggregate("job_end", total);
        } else executor.run_worker(synthetic);
        return 0;
    }
    CacheJson identity;
    std::vector<ProfileResult> cached;
    if (preparing || !shared.reference_cache.empty()) {
        identity = collective_identity(shared, executor.rank());
        if (!shared.reference_cache.empty()) cached = load_references(cwd / shared.reference_cache, identity);
    }
    const auto shard_dir = preparing ? reference_shard_directory(output) : std::filesystem::path{};
    if (preparing) {
        if (executor.is_master()) {
            create_reference_shard_directory(output);
            std::fputs("[standard reference] created shard directory\n", stderr);
        }
        MPI_Barrier(MPI_COMM_WORLD);
    }
    const auto directory = jade::paths::ScopedCurrentPath{jade::paths::source_root()};
    initialize_process();
    const auto experiments = jade::juno::ScopedGlbExperimentList{};
    std::unique_ptr<State> active;
    int active_group = -1;
    std::vector<ProfileResult> references(groups.size());
    auto rebuild = [&](int group) -> State& {
        active.reset();
        glbClearExperimentList();
        // Clearing experiments does not restore the engine's standard dimensions.
        glbRegisterProbabilityEngine(6, nullptr, nullptr, nullptr, nullptr);
        const auto& o = groups[group];
        active = std::make_unique<State>(o);
        active->dataset = o.dataset;
        initialize_local(o, *active);
        active_group = group;
        return *active;
    };
    if (preparing) {
        const auto digest = jade::cache::record_id(identity.dump());
        auto reference_options = [](const Options& group) {
            auto o = group;
            o.standard_only = true;
            o.seed_policy = SeedPolicy::Full;
            o.max_function_calls = std::max(3000, o.max_function_calls);
            o.spectra_output.clear();
            return o;
        };
        aggregate("master_progress", 0);
        for_reference_tasks(executor.rank(), executor.size(), total, [&](ReferenceTask task) {
            auto& state = rebuild(task.group());
            const auto o = reference_options(groups[task.group()]);
            telemetry(state, "phase", task.seed());
            const auto seeds = make_profile_seeds(o, state);
            const auto fit = fit_profile_seed(o, state, state.central.get(), seeds[task.seed()], task.seed(), kSeedCount);
            const auto shard = seed_shard_json(fit, digest, task);
            (void)seed_from_shard(shard, digest, task);
            jade::cache::atomic_write(reference_shard_path(shard_dir, task), shard);
            telemetry(state, "reference_seed_written", task.seed(), fit.diagnostic.calls);
        });
        // MPI synchronizes completion only; disk is the authoritative record.
        MPI_Barrier(MPI_COMM_WORLD);
        if (executor.is_master()) {
            const auto fits = load_reference_shards(shard_dir, digest, static_cast<int>(groups.size()));
            aggregate("master_progress", total);
            publish_reference_cache(output, identity, fits, [&](int g, ProfileResult& result) {
                auto& state = rebuild(g);
                reevaluate_profile(reference_options(groups[g]), state, state.central.get(), result);
                telemetry(state, "reference_end");
            });
            for (const auto& o : groups) emit_telemetry(o, executor.rank(), -1, "output_end", -1, 0, 1, 1);
            aggregate("job_end", total);
        }
        return 0;
    }
    for (int g = 0; g < static_cast<int>(groups.size()); ++g) {
        if(!cached.empty()) {references[g]=cached[g];emit_telemetry(groups[g],executor.rank(),-1,"reference_loaded");continue;}
        auto& state = rebuild(g);
        if (shared.check_only) {
            state.radius = 1.0; state.mu = 0.1;
            std::printf("batch_check group_id=%d ordering=%s dataset=%s\n", g,
                joint::ordering_name(groups[g].ordering).data(), dataset_name(groups[g].dataset).data());
            run_checks(state);
            // Exercise LED -> standard restoration on the next group, without fitting.
            activate_led(groups[g], state);
        } else {
            auto reference_options = groups[g];
            reference_options.standard_only = true;
            reference_options.spectra_output.clear();
            prepare_reference(reference_options, state);
            references[g] = state.standard_profile;
        }
    }
    if (shared.check_only) { aggregate("job_end", 0); return 0; }
    // All references are now validated on every rank. No collectives in dispatch.
    active.reset(); active_group = -1;
    auto compute_global = [&](int task) {
        const int group = task / per_group, local = task % per_group;
        if (active_group != group) {
            auto& state = rebuild(group);
            state.standard_profile = references[group];
            state.chi2_standard = references[group].chi2;
            activate_led(groups[group], state);
        }
        auto row = compute(local, groups[group], *active, points);
        row[0] = task;
        return row;
    };
    if (executor.is_master()) {
        aggregate("master_progress", 0);
        std::vector<double> baseline;
        for (const auto& ref : references) baseline.push_back(ref.chi2);
        if (identity.is_null()) identity = reference_identity(shared);
        ScanPointJournal journal(std::filesystem::path{groups.front().output_prefix}.string() + ".points",
                                 groups, points, per_group, identity, baseline);
        const auto rows = executor.run_scan_master(total, compute_global,
            [&](const auto& row, int rank, double seconds) { journal.commit(row, rank, seconds); },
            [&](const auto& timeout, const auto& pending) { journal.timeout(timeout, pending); },
            [&](const auto& progress) { aggregate("master_progress", progress.completed); }, shared.tail_idle_seconds);
        for (int g = 0; g < static_cast<int>(groups.size()); ++g) {
            auto& state = rebuild(g);
            const auto& o = groups[g];
            state.standard_profile = references[g]; state.chi2_standard = references[g].chi2;
            telemetry(state, "output_start");
            if (!o.spectra_output.empty())
                write_spectra(o.spectra_output, o, state, state.standard_profile.best_point, "standard");
            activate_led(o, state);
            std::vector<std::array<double, kResultLen>> local_rows;
            local_rows.reserve(per_group);
            for (int local = 0; local < per_group; ++local) {
                auto row = rows[o.task_offset + local]; row[0] = local;
                local_rows.push_back(std::move(row));
            }
            const auto path = std::filesystem::path{std::format("{}_{}.dat",
                o.output_prefix, profile(o.scan_case, o.ordering).label)};
            write_results(path, o, state, local_rows);
            write_best_spectra(o, state, local_rows);
            telemetry(state, "output_end", -1, 0, per_group, per_group);
        }
        aggregate("job_end", total);
    } else executor.run_worker(compute_global);
    return 0;
}

}  // namespace

static int run_scan(int argc, char** argv) {
    gsl_set_error_handler_off();
    jade::mpi::TaskExecutor<kResultLen> executor;
    const auto parsed = parse_options(std::span<char* const>{argv + 1, static_cast<std::size_t>(argc - 1)});
    if (!parsed) {
        if (executor.is_master()) std::fprintf(stderr, "%s\n%s", parsed.error().c_str(), usage(argv[0]).c_str());
        return 2;
    }
    if (parsed->help) { if (executor.is_master()) std::fputs(usage(argv[0]).c_str(), stdout); return 0; }
    if(!parsed->validate_reference_cache.empty()) {
        if(executor.size()!=1)throw std::runtime_error("reference cache preflight requires a singleton process");
        const auto identity=reference_identity(*parsed);
        const auto refs=load_references(parsed->validate_reference_cache,identity);
        std::printf("reference_cache_valid groups=%zu\n",refs.size());
        return 0;
    }
    if (parsed->batch) return run_batch(*parsed, executor);
    {
        const auto cwd = std::filesystem::current_path();
        const auto guard = jade::paths::ScopedCurrentPath{jade::paths::source_root()};
        const auto experiments = jade::juno::ScopedGlbExperimentList{};
        State state(*parsed);
        state.dataset = parsed->dataset;
        if (parsed->telemetry_check) {
            // Finite real-MPI transport test, run before any fitting:
            // newline events must arrive before a rank exits even when ranks
            // emit concurrently and master has not yet collected results.
            char init_name[] = "JUNE_DDOSC2_JointOscSysPullScan";
            glbInit(init_name); // guards destruct cleanly below
            state.task = executor.rank() + 1;
            for (int seed = 0; seed < 3; ++seed) {
                telemetry(state, "seed_start", seed);
                std::this_thread::sleep_for(std::chrono::milliseconds(150 * (seed + 1)));
                telemetry(state, "seed_end", seed, static_cast<unsigned int>(seed + 1));
            }
            telemetry(state, "point_end");
            std::printf("telemetry_check ranks=%d\n", executor.size());
            return 0;
        }
        initialize_process();
        initialize_local(*parsed, state);
        if (!parsed->check_only && !parsed->nominal_spectra_only) prepare_reference(*parsed, state);
        if (parsed->nominal_spectra_only) {
            const auto points = load_scan_points(parsed->points_file);
            if (points.size() != 1U)
                throw std::invalid_argument("nominal spectra require exactly one benchmark point");
            if (executor.is_master()) {
                TVectorD zero_eta(state.flux_bins);
                zero_eta.Zero();
                const auto standard_point = nominal_outer_point(state);
                write_spectra(parsed->spectra_output, *parsed, state,
                              standard_point, "standard", &zero_eta);
                activate_led(*parsed, state);
                const auto derived = configure_point(*parsed, state, points[0].radius, points[0].mu);
                if (!std::isfinite(derived.m0sq))
                    throw std::runtime_error("nominal benchmark is outside physical mass-solution domain");
                const auto benchmark_point = nominal_outer_point(state);
                write_spectra(parsed->spectra_output, *parsed, state,
                              benchmark_point, "ddosc_best", &zero_eta);
                std::printf("nominal spectra: standard and ddosc_best written\n");
            }
            return 0;
        }
        if (parsed->check_only) {
            state.radius = 1.0; state.mu = 0.1;
            run_checks(state);
            if (parsed->data_mode == DataMode::Asimov && !parsed->spectra_output.empty()
                && executor.is_master()) {
                write_spectra(parsed->spectra_output,*parsed,state,nominal_outer_point(state),"asimov_truth");
                std::ofstream weights(parsed->spectra_output.string()+"_asimov_tao_fine.tsv");
                if (!weights) throw std::runtime_error("cannot export Asimov statistical weights");
                write_model_metadata(weights,state);
                weights << "# E_lo_MeV E_hi_MeV observation background stat_variance\n";
                for (int i=0;i<state.tao.bins();++i)
                    weights << std::format("{:.12e} {:.12e} {:.12e} {:.12e} {:.12e}\n",
                        state.tao.data_edges_mev()[i],state.tao.data_edges_mev()[i+1],
                        state.asimov_tao_fine_mean[i],state.tao.background_counts()[i]*state.tao_on_days/state.tao.on_days(),
                        state.asimov_tao_fine_variance[i]);
            }
            return 0;
        }
        if (parsed->standard_only) {
            std::printf("standard chi2=%.12g quality=%d seeds=%d EDM=%.12g spread=%.12g\n",
                state.chi2_standard, state.standard_profile.quality, state.standard_profile.converged_seeds,
                state.standard_profile.edm, state.standard_profile.seed_spread);
            return state.standard_profile.quality == 0 ? 0 : 1;
        }
        const auto points = parsed->points_file.empty() ? std::vector<ScanPoint>{} : load_scan_points(parsed->points_file);
        const int total = points.empty() ? parsed->radius.steps * parsed->mu.steps : static_cast<int>(points.size());
        auto fn = [&](int task) { return compute(task, *parsed, state, points); };
        if (executor.is_master()) {
            std::printf("[joint profile] standard chi2=%.8f TS1 fraction=%.8f points=%d ranks=%d\n", state.chi2_standard, state.reactor.ts1_fraction, total, executor.size());
            telemetry(state, "master_progress", -1, 0, 0, total);
            auto on_progress = [&](const jade::mpi::TaskExecutor<kResultLen>::Progress& progress) {
                telemetry(state, "master_progress", -1, 0, progress.completed, progress.total);
            };
            ScanPointJournal journal((cwd / parsed->output_prefix).string() + ".points",
                                     std::span{&*parsed, 1}, points, total, reference_identity(*parsed),
                                     {state.chi2_standard});
            const auto rows = executor.run_scan_master(total, fn,
                [&](const auto& row, int rank, double seconds) { journal.commit(row, rank, seconds); },
                [&](const auto& timeout, const auto& pending) { journal.timeout(timeout, pending); },
                on_progress, parsed->tail_idle_seconds);
            telemetry(state, "output_start");
            const auto path = cwd / std::format("{}_{}.dat", parsed->output_prefix, profile(parsed->scan_case, parsed->ordering).label);
            write_results(path, *parsed, state, rows);
            write_best_spectra(*parsed, state, rows);
            std::puts("Scan output written");
            telemetry(state, "output_end", -1, 0, total, total);
        } else executor.run_worker(fn);
    }
    return 0;
}

int main(int argc, char** argv) {
    return jade::mpi::run_with_mpi(argc, argv, [&] { return run_scan(argc, argv); });
}
