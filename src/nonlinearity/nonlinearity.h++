#ifndef JADE_STANDALONE_NONLINEARITY_HPP
#define JADE_STANDALONE_NONLINEARITY_HPP

// Include directly from C++17 code. ROOT supplies file I/O only; all evaluations
// use owned C++ vectors, with no open files, ROOT objects, or mutable global cache.
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace jade_nl {

using JunoPulls = std::array<double, 4>;
using TaoPulls = std::array<double, 5>;
using JunoMatrix = std::array<std::array<double, 4>, 4>;

struct JunoParameters {
    double A, kB, fC, kI;
};

enum class Extrapolation { Reject, Linear };

namespace detail {

inline constexpr double annihilation_energy = 1.022; // MeV
inline constexpr double gamma_energy = 0.511;        // MeV

inline void require_finite(double value, const char* name) {
    if (!std::isfinite(value))
        throw std::invalid_argument(std::string(name) + " must be finite");
}

inline double positive(double value, const char* name) {
    if (!std::isfinite(value) || value <= 0.0)
        throw std::domain_error(std::string(name) + " must be finite and positive");
    return value;
}

// Permit roundoff at an endpoint, not physical out-of-range extrapolation.
inline double bounded(double value, double lo, double hi, const char* name) {
    require_finite(value, name);
    const auto tolerance = 32.0 * std::numeric_limits<double>::epsilon()
                         * std::max({1.0, std::abs(lo), std::abs(hi)});
    if (value < lo - tolerance || value > hi + tolerance)
        throw std::out_of_range(std::string(name) + " outside ["
                                + std::to_string(lo) + ", " + std::to_string(hi) + "] MeV");
    return std::clamp(value, lo, hi);
}

inline double deposited_energy(double energy) {
    require_finite(energy, "Edep");
    const auto tolerance = 32.0 * std::numeric_limits<double>::epsilon()
                         * annihilation_energy;
    if (energy < annihilation_energy - tolerance)
        throw std::out_of_range("Edep must be at least 1.022 MeV (positron deposited energy)");
    return std::max(energy, annihilation_energy);
}

struct Curve {
    std::vector<double> x, y;

    double interpolate(double energy, Extrapolation policy, const char* name) const {
        require_finite(energy, name);
        if (policy == Extrapolation::Reject)
            energy = bounded(energy, x.front(), x.back(), name);
        const auto upper = std::upper_bound(x.begin(), x.end(), energy);
        const auto i = upper == x.begin() ? std::size_t{0}
                     : upper == x.end() ? x.size() - 2
                     : static_cast<std::size_t>(upper - x.begin() - 1);
        const auto fraction = (energy - x[i]) / (x[i + 1] - x[i]);
        const auto result = std::fma(fraction, y[i + 1] - y[i], y[i]);
        require_finite(result, name);
        return result;
    }
};

template<class T>
inline std::unique_ptr<T> object(TFile& file, const char* key) {
    auto result = std::unique_ptr<T>(file.Get<T>(key));
    if (!result)
        throw std::runtime_error(std::string("Missing or wrong ROOT object type: ") + key);
    // TH1 destruction unregisters itself; also safe if caller disabled AddDirectory.
    return result;
}

inline Curve read_curve(TFile& file, const std::string& key, bool allow_zero_y) {
    // TGraph is not automatically owned by the ROOT directory, unlike TH1.
    const auto graph = std::unique_ptr<TGraph>(file.Get<TGraph>(key.c_str()));
    if (!graph)
        throw std::runtime_error("Missing or wrong ROOT graph: " + key);
    if (graph->GetN() < 2)
        throw std::runtime_error(key + " needs at least two points");
    Curve result;
    for (int i = 0; i < graph->GetN(); ++i) {
        double x = 0.0, y = 0.0;
        graph->GetPoint(i, x, y);
        if (!std::isfinite(x) || !std::isfinite(y) || x < 0.0
            || (allow_zero_y ? y < 0.0 : y <= 0.0)
            || (!result.x.empty() && x <= result.x.back()))
            throw std::runtime_error(key + " has invalid, nonfinite, or non-increasing data");
        result.x.push_back(x);
        result.y.push_back(y);
    }
    return result;
}

inline JunoMatrix cholesky(const JunoMatrix& covariance) {
    JunoMatrix lower{};
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            const auto a = covariance[i][j], b = covariance[j][i];
            const auto tolerance = 64.0 * std::numeric_limits<double>::epsilon()
                                 * std::max(std::abs(a), std::abs(b));
            if (!std::isfinite(a) || !std::isfinite(b) || std::abs(a - b) > tolerance)
                throw std::runtime_error("JUNO covariance must be finite and symmetric; no repair is applied");
        }
        for (std::size_t j = 0; j <= i; ++j) {
            auto sum = covariance[i][j];
            for (std::size_t k = 0; k < j; ++k)
                sum -= lower[i][k] * lower[j][k];
            if (!std::isfinite(sum) || (i == j && sum <= 0.0))
                throw std::runtime_error("JUNO covariance is not positive definite; no diagonal fallback is applied");
            lower[i][j] = i == j ? std::sqrt(sum) : sum / lower[j][j];
            if (!std::isfinite(lower[i][j]))
                throw std::runtime_error("Nonfinite JUNO Cholesky factor");
        }
    }
    return lower;
}

inline void validate_parameters(const JunoParameters& p) {
    require_finite(p.A, "A");
    require_finite(p.kB, "kB");
    require_finite(p.fC, "fC");
    require_finite(p.kI, "kI");
    if (p.A <= 0.0 || p.kB < 0.0)
        throw std::invalid_argument("JUNO requires A > 0 and kB >= 0");
    // fC and kI may be negative; actual responses must remain physical.
}

struct Data {
    Curve stopping, cherenkov;
    std::array<Curve, 6> tao;
    JunoPulls means{};
    JunoMatrix covariance{}, lower{};
    std::vector<double> gamma_centers, gamma_coefficients;
    double gamma_denominator = 0.0;
};

// Exact integral of 1/(1+kB*s(E)) for a linear stopping-power segment.
// Writing the logarithm as log1p avoids loss of precision for shallow slopes.
inline double segment_integral(double width, double s0, double s1, double kB) {
    const auto d0 = positive(1.0 + kB * s0, "Birks denominator");
    const auto d1 = positive(1.0 + kB * s1, "Birks denominator");
    const auto r = (d1 - d0) / d0;
    // The series also handles exactly constant stopping power or kB == 0.
    const auto ratio = std::abs(r) < 1e-6
                     ? 1.0 + r * (-0.5 + r * (1.0 / 3.0 + r * (-0.25 + r / 5.0)))
                     : std::log1p(r) / r;
    return positive(width / d0 * ratio, "Birks segment integral");
}

} // namespace detail

// Independent standard-normal pulls, not fractional physical parameters.
template<std::size_t N>
inline double pull_chi2(const std::array<double, N>& pulls) {
    auto result = 0.0;
    for (const auto z : pulls) {
        detail::require_finite(z, "pull");
        result = std::fma(z, z, result);
    }
    detail::require_finite(result, "pull chi-square");
    return result;
}

// Separate energy-scale nuisance: no built-in prior or hidden multiplication.
inline double scale_factor(double z, double sigma) {
    detail::require_finite(z, "scale pull");
    detail::require_finite(sigma, "scale sigma");
    if (sigma < 0.0)
        throw std::invalid_argument("scale sigma must be nonnegative");
    return detail::positive(std::fma(z, sigma, 1.0), "scale factor");
}

class Inputs;

class PreparedJuno {
public:
    // Electron visible energy before instrumental response, not S(T)/T.
    double electron_preinstrument(double kinetic_energy) const {
        const auto& stopping = data_->stopping;
        kinetic_energy = detail::bounded(kinetic_energy, 0.0, stopping.x.back(), "electron T");
        if (policy_ == Extrapolation::Reject)
            kinetic_energy = detail::bounded(kinetic_energy, data_->cherenkov.x.front(),
                                            data_->cherenkov.x.back(), "Cherenkov T");
        if (kinetic_energy == 0.0)
            return 0.0;
        const auto upper = std::upper_bound(stopping.x.begin(), stopping.x.end(), kinetic_energy);
        const auto i = upper == stopping.x.end() ? stopping.x.size() - 2
                     : static_cast<std::size_t>(upper - stopping.x.begin() - 1);
        const auto width = kinetic_energy - stopping.x[i];
        auto light = integral_[i];
        if (width > 0.0) {
            const auto fraction = width / (stopping.x[i + 1] - stopping.x[i]);
            const auto s = std::fma(fraction, stopping.y[i + 1] - stopping.y[i], stopping.y[i]);
            light += detail::segment_integral(width, stopping.y[i], s, parameters_.kB);
        }
        const auto cherenkov = data_->cherenkov.interpolate(kinetic_energy, policy_, "Cherenkov T");
        return detail::positive(parameters_.A * (light + parameters_.fC * cherenkov),
                                "electron preinstrument response");
    }

    double gamma511_preinstrument() const noexcept { return gamma511_; }

    double evis(double deposited_energy) const {
        const auto energy = detail::deposited_energy(deposited_energy);
        const auto visible = electron_preinstrument(energy - detail::annihilation_energy)
                           + 2.0 * gamma511_;
        // Apply instrumental nonlinearity ONCE to the combined positron signal.
        return detail::positive(visible * (1.0 - parameters_.kI * visible), "JUNO Evis");
    }

    double fnl(double deposited_energy) const {
        const auto energy = detail::deposited_energy(deposited_energy);
        return detail::positive(evis(energy) / energy, "JUNO fnl");
    }

private:
    friend class Inputs;

    PreparedJuno(std::shared_ptr<const detail::Data> data, JunoParameters parameters,
                 Extrapolation policy)
        : data_(std::move(data)), parameters_(parameters), policy_(policy) {
        detail::validate_parameters(parameters_);
        if (policy != Extrapolation::Reject && policy != Extrapolation::Linear)
            throw std::invalid_argument("Unknown JUNO extrapolation policy");
        const auto& stopping = data_->stopping;
        integral_.resize(stopping.x.size(), 0.0);
        // Physical lower limit zero, rather than upstream's numerical 1e-8 MeV.
        // The difference in the unscaled Birks integral is less than 1e-8 MeV.
        for (std::size_t i = 1; i < stopping.x.size(); ++i) {
            integral_[i] = integral_[i - 1]
                         + detail::segment_integral(stopping.x[i] - stopping.x[i - 1],
                                                    stopping.y[i - 1], stopping.y[i], parameters_.kB);
            detail::require_finite(integral_[i], "cumulative Birks integral");
        }
        auto numerator = 0.0;
        for (std::size_t i = 0; i < data_->gamma_centers.size(); ++i)
            numerator += data_->gamma_coefficients[i]
                       * electron_preinstrument(data_->gamma_centers[i]);
        gamma511_ = detail::positive(detail::gamma_energy * numerator / data_->gamma_denominator,
                                    "511-keV gamma preinstrument response");
    }

    std::shared_ptr<const detail::Data> data_;
    JunoParameters parameters_;
    Extrapolation policy_;
    std::vector<double> integral_;
    double gamma511_ = 0.0;
};

class Inputs {
public:
    explicit Inputs(const std::string& path, bool accept_color_approx_prior = false) {
        if (!accept_color_approx_prior)
            throw std::invalid_argument(
                "JUNO/covariance_COLOR_APPROX is a color-digitized approximate prior, not an official "
                "numerical covariance. Inspect the bundled provenance and explicitly use Inputs(path, true) "
                "to accept this caveat; do not treat resulting uncertainties as an official JUNO prior.");
        // Restore the caller's output directory on normal exit AND exceptions.
        TDirectory::TContext directory_context;
        const auto file = std::unique_ptr<TFile>(TFile::Open(path.c_str(), "READ"));
        if (!file || file->IsZombie())
            throw std::runtime_error("Cannot open nonlinearity ROOT input: " + path);
        auto data = std::make_shared<detail::Data>();
        data->stopping = detail::read_curve(*file, "JUNO/stopping", false);
        data->cherenkov = detail::read_curve(*file, "JUNO/cherenkov", true);
        if (data->cherenkov.x.front() != 0.0 || data->cherenkov.y.front() != 0.0)
            throw std::runtime_error("JUNO/cherenkov must include C(0) = 0");
        if (data->stopping.x.front() > 0.0) {
            // Upstream linearly extrapolates mass stopping power below 0.001 MeV.
            const auto s0 = data->stopping.interpolate(0.0, Extrapolation::Linear, "stopping at zero");
            detail::positive(s0, "mass stopping power at zero");
            data->stopping.x.insert(data->stopping.x.begin(), 0.0);
            data->stopping.y.insert(data->stopping.y.begin(), s0);
        }

        const auto means = detail::object<TH1D>(*file, "JUNO/parameters");
        if (means->GetNbinsX() != 4)
            throw std::runtime_error("JUNO/parameters must have four bins: A, kB, fC, kI");
        for (std::size_t i = 0; i < 4; ++i)
            data->means[i] = means->GetBinContent(static_cast<int>(i + 1));
        detail::validate_parameters({data->means[0], data->means[1], data->means[2], data->means[3]});
        const auto covariance = detail::object<TH2D>(*file, "JUNO/covariance_COLOR_APPROX");
        if (covariance->GetNbinsX() != 4 || covariance->GetNbinsY() != 4)
            throw std::runtime_error("JUNO/covariance_COLOR_APPROX must be a 4x4 matrix");
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
                data->covariance[i][j] = covariance->GetBinContent(static_cast<int>(i + 1),
                                                                 static_cast<int>(j + 1));
        data->lower = detail::cholesky(data->covariance);

        const auto gamma = detail::object<TH1D>(*file, "JUNO/gamma511");
        const auto bins = gamma->GetNbinsX();
        if (bins < 2)
            throw std::runtime_error("JUNO/gamma511 needs at least two bins");
        for (const auto bin : {0, bins + 1}) {
            const auto flow = gamma->GetBinContent(bin);
            if (!std::isfinite(flow) || flow != 0.0)
                throw std::runtime_error("JUNO/gamma511 flow bins must be finite and zero; "
                                         "the upstream integral excludes underflow and overflow");
        }
        std::vector<double> centers, weights;
        for (int i = 1; i <= bins; ++i) {
            const auto center = gamma->GetBinCenter(i), weight = gamma->GetBinContent(i);
            if (!std::isfinite(center) || !std::isfinite(weight) || center < 0.0 || weight < 0.0
                || (!centers.empty() && center <= centers.back()))
                throw std::runtime_error("Invalid JUNO/gamma511 centers or weights");
            centers.push_back(center);
            weights.push_back(weight);
        }
        // Full native-grid trapezoid: endpoint coefficients are half an adjacent
        // interval. Compute these BEFORE dropping zero weights, so gaps and the
        // zero-weight tail retain their upstream integration convention.
        for (std::size_t i = 0; i < centers.size(); ++i) {
            const auto width = 0.5 * ((i > 0 ? centers[i] - centers[i - 1] : 0.0)
                             + (i + 1 < centers.size() ? centers[i + 1] - centers[i] : 0.0));
            if (weights[i] == 0.0)
                continue; // Never evaluate an irrelevant out-of-support electron.
            const auto coefficient = detail::positive(width * weights[i], "gamma integration coefficient");
            data->gamma_centers.push_back(centers[i]);
            data->gamma_coefficients.push_back(coefficient);
            data->gamma_denominator += coefficient * centers[i];
        }
        detail::positive(data->gamma_denominator, "gamma energy-weighted denominator");

        data->tao[0] = detail::read_curve(*file, "TAO/nominal", false);
        for (std::size_t i = 0; i < 5; ++i) {
            data->tao[i + 1] = detail::read_curve(*file, "TAO/pull" + std::to_string(i), false);
            if (data->tao[i + 1].x != data->tao[0].x)
                throw std::runtime_error("All six TAO curves must have identical energy grids and ranges");
        }
        data_ = std::move(data);
        // TFile closes here. No reference to a ROOT-owned object survives.
    }

    JunoParameters juno_parameters_from_pulls(const JunoPulls& pulls = {}) const {
        auto values = data_->means;
        for (const auto z : pulls)
            detail::require_finite(z, "JUNO pull");
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j <= i; ++j)
                values[i] = std::fma(data_->lower[i][j], pulls[j], values[i]);
        const auto parameters = JunoParameters{values[0], values[1], values[2], values[3]};
        detail::validate_parameters(parameters);
        return parameters;
    }

    const JunoMatrix& juno_covariance() const noexcept { return data_->covariance; }
    const JunoMatrix& juno_cholesky() const noexcept { return data_->lower; }

    PreparedJuno prepare_juno(JunoParameters parameters,
                              Extrapolation policy = Extrapolation::Reject) const {
        return PreparedJuno(data_, parameters, policy);
    }

    double tao_fnl(double deposited_energy, const TaoPulls& pulls = {}) const {
        const auto energy = detail::deposited_energy(deposited_energy);
        const auto nominal = data_->tao[0].interpolate(energy, Extrapolation::Reject, "TAO Edep");
        auto response = nominal;
        for (std::size_t i = 0; i < 5; ++i) {
            detail::require_finite(pulls[i], "TAO pull");
            const auto varied = data_->tao[i + 1].interpolate(energy, Extrapolation::Reject, "TAO varied Edep");
            response = std::fma(pulls[i], varied - nominal, response);
        }
        return detail::positive(response, "TAO fnl");
    }

    double tao_evis(double deposited_energy, const TaoPulls& pulls = {}) const {
        const auto energy = detail::deposited_energy(deposited_energy);
        return detail::positive(energy * tao_fnl(energy, pulls), "TAO Evis");
    }

private:
    std::shared_ptr<const detail::Data> data_;
};

} // namespace jade_nl

#endif // JADE_STANDALONE_NONLINEARITY_HPP
