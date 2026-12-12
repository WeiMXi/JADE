#include "JointSpectrumChiSquare.h++"

#include <TDecompChol.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace jade::juno::joint {
namespace {
constexpr double kPenalty = 1.0e12;

struct CnpVariance {
    double value;
    double derivative;
};

// Equivalent to 3*d*t/(t+2*d), without products of tiny counts or
// overflowing t+2*d. The ratios used here are bounded by one.
[[nodiscard]] auto cnp_variance(double theory, double measured) -> CnpVariance {
    if (measured == 0.0) return {theory / 2.0, 0.5};
    if (theory <= measured) {
        const double denominator = 2.0 + theory / measured;
        return {theory * (3.0 / denominator), 6.0 / (denominator * denominator)};
    }
    const double ratio = measured / theory;
    const double denominator = 1.0 + 2.0 * ratio;
    const double fraction = ratio / denominator;
    return {measured * (3.0 / denominator), 6.0 * fraction * fraction};
}

[[nodiscard]] auto valid_dimensions(const JointFluxProblem& p) -> bool {
    const int n = static_cast<int>(p.precision.size());
    if (n <= 0) return false;
    const bool juno_ok = p.juno_design.GetNcols() == n
        && p.juno_design.GetNrows() == static_cast<int>(p.juno_signal.size())
        && p.juno_data.size() == p.juno_signal.size()
        && p.background.counts.size() == p.juno_signal.size()
        && p.background.shape_variance.size() == p.juno_signal.size()
        && p.first >= 0 && p.last >= p.first
        && p.last < static_cast<int>(p.juno_signal.size());
    if (!juno_ok) return false;
    if (!p.use_tao) return true;
    if (p.tao_use_cnp) {
        return !p.tao_signal.empty()
            && p.tao_design.GetNcols() == n
            && p.tao_design.GetNrows() == static_cast<int>(p.tao_signal.size())
            && p.tao_data.size() == p.tao_signal.size()
            && p.tao_background.counts.size() == p.tao_signal.size()
            && p.tao_background.shape_variance.size() == p.tao_signal.size();
    }
    return p.tao_normal.GetNrows() == n && p.tao_normal.GetNcols() == n
        && p.tao_linear.GetNrows() == n;
}
}  // namespace

auto background_prediction(const JointAnalysisInputs2026& inputs,
                           const std::array<double, kBackgroundCount>& amplitudes)
    -> BackgroundPrediction {
    const auto bins = inputs.data_counts.size();
    if (inputs.edges_mev.size() != bins + 1U)
        throw std::invalid_argument("JUNO background/data edge dimensions differ");
    BackgroundPrediction out{std::vector<double>(bins, 0.0),
                             std::vector<double>(bins, 0.0), 0.0};
    for (std::size_t b = 0; b < kBackgroundCount; ++b) {
        if (!inputs.background_slot_active[b]) continue;
        const double amplitude = amplitudes[b];
        if (!std::isfinite(amplitude) || amplitude < 0.0
            || inputs.backgrounds[b].size() != bins)
            throw std::invalid_argument("invalid JUNO background amplitude/template");
        const double rate_error = inputs.active_rate_errors[b];
        if (rate_error > 0.0)
            out.rate_prior += std::pow((amplitude - 1.0) / rate_error, 2);
        for (std::size_t i = 0; i < bins; ++i) {
            const double counts = amplitude * inputs.backgrounds[b][i];
            out.counts[i] += counts;
            const double width = inputs.edges_mev[i + 1U] - inputs.edges_mev[i];
            if (!(width > 0.0)) throw std::invalid_argument("invalid JUNO background bin width");
            const double error = inputs.active_shape_errors[b] * std::sqrt(0.1 / width);
            out.shape_variance[i] += counts * counts * error * error;
        }
    }
    return out;
}

auto cnp_statistic(const std::vector<double>& signal, const std::vector<double>& data,
                   const BackgroundPrediction& background, int first, int last,
                   std::vector<double>* derivative) -> double {
    if (signal.size() != data.size() || background.counts.size() != data.size()
        || background.shape_variance.size() != data.size() || first < 0
        || last < first || last >= static_cast<int>(data.size()))
        throw std::invalid_argument("invalid CNP spectrum dimensions/window");
    if (derivative != nullptr) derivative->assign(signal.size(), 0.0);
    double result = 0.0;
    for (int i = first; i <= last; ++i) {
        const auto j = static_cast<std::size_t>(i);
        const double theory = signal[j] + background.counts[j];
        const double measured = data[j];
        const double shape_variance = background.shape_variance[j];
        if (!std::isfinite(theory) || theory < 0.0
            || !std::isfinite(measured) || measured < 0.0
            || !std::isfinite(shape_variance) || shape_variance < 0.0)
            return kPenalty;
        const auto stat = cnp_variance(theory, measured);
        const double variance = stat.value + shape_variance;
        // An exactly empty Asimov bin carries neither residual nor information.
        // Do not create a count floor (or an artificial variance) for that bin.
        if (theory == 0.0 && measured == 0.0 && variance == 0.0) continue;
        if (!(variance > 0.0) || !std::isfinite(variance)) return kPenalty;
        const double residual = theory - measured;
        const double scaled_residual = residual / variance;
        result += residual * scaled_residual;
        if (derivative != nullptr)
            (*derivative)[j] = scaled_residual * (2.0 - scaled_residual * stat.derivative);
    }
    return std::isfinite(result) ? result : kPenalty;
}

auto flux_objective(const JointFluxProblem& p, const TVectorD& eta, TVectorD* gradient,
                    double* chi2_juno, double* chi2_tao, double* prior) -> double {
    if (!valid_dimensions(p) || eta.GetNrows() != static_cast<int>(p.precision.size()))
        throw std::invalid_argument("invalid joint flux problem dimensions");
    const int n = eta.GetNrows();
    if (gradient != nullptr) { gradient->ResizeTo(n); gradient->Zero(); }
    double penalty = 0.0;
    for (int k = 0; k < n; ++k) {
        const double precision = p.precision[static_cast<std::size_t>(k)];
        if (!std::isfinite(eta(k)) || eta(k) <= -1.0
            || !std::isfinite(precision) || !(precision > 0.0)) return kPenalty;
        penalty += eta(k) * eta(k) * precision;
        if (gradient != nullptr) (*gradient)(k) = 2.0 * eta(k) * precision;
    }
    double juno = 0.0;
    if (p.use_juno) {
        auto signal = p.juno_signal;
        for (int i = p.first; i <= p.last; ++i)
            for (int k = 0; k < n; ++k)
                signal[static_cast<std::size_t>(i)] += p.juno_design(i, k) * eta(k);
        std::vector<double> derivative;
        juno = cnp_statistic(signal, p.juno_data, p.background, p.first, p.last,
                             gradient != nullptr ? &derivative : nullptr);
        if (juno >= kPenalty) return kPenalty;
        if (gradient != nullptr)
            for (int i = p.first; i <= p.last; ++i)
                for (int k = 0; k < n; ++k)
                    (*gradient)(k) += p.juno_design(i, k) * derivative[static_cast<std::size_t>(i)];
    }
    double tao = 0.0;
    if (p.use_tao) {
        if (p.tao_use_cnp) {
            auto signal = p.tao_signal;
            const int tao_bins = static_cast<int>(signal.size());
            for (int i = 0; i < tao_bins; ++i)
                for (int k = 0; k < n; ++k)
                    signal[static_cast<std::size_t>(i)] += p.tao_design(i, k) * eta(k);
            std::vector<double> derivative;
            tao = cnp_statistic(signal, p.tao_data, p.tao_background, 0, tao_bins - 1,
                                gradient != nullptr ? &derivative : nullptr);
            if (tao >= kPenalty) return kPenalty;
            if (gradient != nullptr)
                for (int i = 0; i < tao_bins; ++i)
                    for (int k = 0; k < n; ++k)
                        (*gradient)(k) += p.tao_design(i, k) * derivative[static_cast<std::size_t>(i)];
        } else {
            const TVectorD quadratic = p.tao_normal * eta;
            tao = p.tao_constant;
            for (int k = 0; k < n; ++k) {
                tao += eta(k) * (quadratic(k) + 2.0 * p.tao_linear(k));
                if (gradient != nullptr) (*gradient)(k) += 2.0 * (quadratic(k) + p.tao_linear(k));
            }
            if (tao < -1.0e-8 * (1.0 + std::abs(p.tao_constant))) return kPenalty;
            tao = std::max(tao, 0.0);
        }
    }
    if (chi2_juno != nullptr) *chi2_juno = juno;
    if (chi2_tao != nullptr) *chi2_tao = tao;
    if (prior != nullptr) *prior = penalty;
    const double value = juno + tao + penalty;
    return std::isfinite(value) ? value : kPenalty;
}

auto profile_flux(const JointFluxProblem& p, int max_iterations, double tolerance)
    -> JointFluxResult {
    if (!valid_dimensions(p) || max_iterations <= 0 || !(tolerance > 0.0))
        throw std::invalid_argument("invalid flux profiler configuration");
    const int n = static_cast<int>(p.precision.size());
    JointFluxResult result;
    result.eta.ResizeTo(n); result.eta.Zero();
    TMatrixD normal(n, n);
    normal.Zero();
    TVectorD rhs(n);
    rhs.Zero();
    auto accumulate_cnp_normal = [&](const std::vector<double>& signal,
                                     const std::vector<double>& data,
                                     const BackgroundPrediction& bg,
                                     const TMatrixD& design,
                                     int first_bin, int last_bin) -> bool {
        TMatrixD weighted = design;
        TVectorD residual(static_cast<int>(data.size()));
        for (int i = 0; i < weighted.GetNrows(); ++i) {
            double variance = 0.0;
            residual(i) = 0.0;
            if (i >= first_bin && i <= last_bin) {
                const auto j = static_cast<std::size_t>(i);
                const double theory = signal[j] + bg.counts[j];
                const double measured = data[j];
                const double shape_variance = bg.shape_variance[j];
                if (!std::isfinite(theory) || theory < 0.0
                    || !std::isfinite(measured) || measured < 0.0
                    || !std::isfinite(shape_variance) || shape_variance < 0.0) {
                    return false;
                }
                variance = cnp_variance(theory, measured).value + shape_variance;
                const bool empty = theory == 0.0 && measured == 0.0 && variance == 0.0;
                if (!empty && (!(variance > 0.0) || !std::isfinite(variance))) {
                    return false;
                }
                if (!empty) residual(i) = (measured - theory) / variance;
            }
            for (int k = 0; k < n; ++k)
                weighted(i, k) = variance > 0.0 ? weighted(i, k) / variance : 0.0;
        }
        const TMatrixD transposed(TMatrixD::kTransposed, design);
        normal += transposed * weighted;
        rhs += transposed * residual;
        return true;
    };
    if (p.use_tao) {
        if (p.tao_use_cnp) {
            if (!accumulate_cnp_normal(p.tao_signal, p.tao_data, p.tao_background,
                                       p.tao_design, 0, static_cast<int>(p.tao_data.size()) - 1)) {
                result.failure = FluxFailure::Objective;
                return result;
            }
        } else {
            normal += p.tao_normal;
            rhs += p.tao_linear;
            rhs *= -1.0;
        }
    }
    for (int k = 0; k < n; ++k) normal(k, k) += p.precision[static_cast<std::size_t>(k)];
    if (p.use_juno) {
        if (!accumulate_cnp_normal(p.juno_signal, p.juno_data, p.background,
                                   p.juno_design, p.first, p.last)) {
            result.failure = FluxFailure::Objective;
            return result;
        }
    }
    TDecompChol decomposition(normal);
    if (!decomposition.Decompose()) return result;
    Bool_t solved = false;
    result.eta = decomposition.Solve(rhs, solved);
    if (!solved) { result.failure = FluxFailure::Solve; return result; }
    if (flux_objective(p, result.eta) >= kPenalty) result.eta.Zero();
    for (int iteration = 0; iteration <= max_iterations; ++iteration) {
        TVectorD gradient(n);
        const double value = flux_objective(p, result.eta, &gradient);
        if (!std::isfinite(value) || value >= kPenalty) {
            result.failure = FluxFailure::Objective; return result;
        }
        TVectorD direction = decomposition.Solve(gradient, solved);
        if (!solved) { result.failure = FluxFailure::Solve; return result; }
        direction *= -0.5;
        double slope = 0.0;
        for (int k = 0; k < n; ++k) slope += gradient(k) * direction(k);
        result.iterations = iteration;
        result.stationarity = -0.5 * slope;
        if (!std::isfinite(slope) || slope > 1.0e-16) {
            result.failure = FluxFailure::Direction; return result;
        }
        if (result.stationarity <= tolerance) {
            result.quality = 0;
            result.failure = FluxFailure::None;
            result.value = flux_objective(p, result.eta, nullptr,
                &result.chi2_juno, &result.chi2_tao, &result.prior);
            return result;
        }
        if (iteration == max_iterations) { result.failure = FluxFailure::Iterations; return result; }
        bool accepted = false;
        double step = 1.0;
        for (int attempt = 0; attempt < 40; ++attempt, step *= 0.5) {
            TVectorD trial = result.eta;
            for (int k = 0; k < n; ++k) trial(k) += step * direction(k);
            const double next = flux_objective(p, trial);
            if (next < kPenalty && next <= value + 1.0e-4 * step * slope) {
                result.eta = trial; accepted = true; break;
            }
        }
        if (!accepted) { result.failure = FluxFailure::Armijo; return result; }
    }
    return result;
}

}  // namespace jade::juno::joint
