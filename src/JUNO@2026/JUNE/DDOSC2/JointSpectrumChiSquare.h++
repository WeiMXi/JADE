#pragma once

#include "JointAnalysisInputs2026.h++"

#include <TMatrixD.h>
#include <TVectorD.h>

#include <array>
#include <limits>
#include <vector>

namespace jade::juno::joint {

struct BackgroundPrediction {
    std::vector<double> counts;
    std::vector<double> shape_variance;
    double rate_prior{0.0};
};

[[nodiscard]] auto background_prediction(
    const JointAnalysisInputs2026& inputs,
    const std::array<double, kBackgroundCount>& amplitudes) -> BackgroundPrediction;

[[nodiscard]] auto cnp_statistic(
    const std::vector<double>& signal, const std::vector<double>& data,
    const BackgroundPrediction& background, int first, int last,
    std::vector<double>* derivative = nullptr) -> double;

struct JointFluxProblem {
    bool use_juno{true};
    bool use_tao{true};
    bool tao_use_cnp{true};
    std::vector<double> juno_signal;
    std::vector<double> juno_data;
    BackgroundPrediction background;
    TMatrixD juno_design;
    std::vector<double> tao_signal;
    std::vector<double> tao_data;
    BackgroundPrediction tao_background;
    TMatrixD tao_design;
    TMatrixD tao_normal;
    TVectorD tao_linear;
    double tao_constant{0.0};
    std::vector<double> precision;
    int first{0};
    int last{-1};
};

enum class FluxFailure { None, Decomposition, Solve, Objective, Direction, Iterations, Armijo };

struct JointFluxResult {
    FluxFailure failure{FluxFailure::Decomposition};
    TVectorD eta;
    double value{std::numeric_limits<double>::quiet_NaN()};
    double chi2_juno{std::numeric_limits<double>::quiet_NaN()};
    double chi2_tao{std::numeric_limits<double>::quiet_NaN()};
    double prior{std::numeric_limits<double>::quiet_NaN()};
    int quality{1};
    int iterations{0};
    double stationarity{std::numeric_limits<double>::quiet_NaN()};
};

[[nodiscard]] auto flux_objective(const JointFluxProblem& problem,
                                   const TVectorD& eta,
                                   TVectorD* gradient = nullptr,
                                   double* chi2_juno = nullptr,
                                   double* chi2_tao = nullptr,
                                   double* prior = nullptr) -> double;
[[nodiscard]] auto profile_flux(const JointFluxProblem& problem,
                                 int max_iterations = 200,
                                 double tolerance = 1.0e-8) -> JointFluxResult;

}  // namespace jade::juno::joint
