#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
#include <string_view>

namespace jade::juno::joint {

enum class MassOrdering { NO, IO };

[[nodiscard]] inline auto ordering_name(MassOrdering ordering) -> std::string_view {
    return ordering == MassOrdering::NO ? "NO" : "IO";
}

struct AsymmetricPrior {
    double mean;
    double plus;
    double minus;

    [[nodiscard]] auto penalty(double value) const -> double {
        const double sigma = value >= mean ? plus : minus;
        const double pull = (value - mean) / sigma;
        return pull * pull;
    }
};

// NuFIT 6.0, IC24 with SK atmospheric data. The diagonal approximation
// uses the published one-dimensional uncertainties on each side of the minimum.
struct OscillationConfig {
    MassOrdering ordering;
    std::array<AsymmetricPrior, 4> priors; // sin²12, sin²13, dm21, dm3l
    double sin2_theta23;
    double delta_cp_deg;

    [[nodiscard]] auto engine_dm31() const -> double {
        return priors[3].mean + (ordering == MassOrdering::IO ? priors[2].mean : 0.0);
    }
    [[nodiscard]] auto atmospheric(double dm21, double dm31) const -> double {
        return ordering == MassOrdering::IO ? dm31 - dm21 : dm31;
    }
    [[nodiscard]] auto penalty(const double* x) const -> double {
        return priors[0].penalty(std::pow(std::sin(x[0]), 2))
             + priors[1].penalty(std::pow(std::sin(x[1]), 2))
             + priors[2].penalty(x[2]) + priors[3].penalty(atmospheric(x[2], x[3]));
    }
    [[nodiscard]] auto theta_sigma(int index, bool positive) const -> double {
        const auto& p = priors.at(index);
        const double sin2 = p.mean + (positive ? p.plus : -p.minus);
        return std::abs(std::asin(std::sqrt(sin2)) - std::asin(std::sqrt(p.mean)));
    }
};

[[nodiscard]] inline auto nufit60(MassOrdering ordering) -> OscillationConfig {
    const AsymmetricPrior solar_angle{0.308, 0.012, 0.011};
    const AsymmetricPrior solar_mass{7.49e-5, 1.9e-6, 1.9e-6};
    if (ordering == MassOrdering::NO)
        return {ordering, {solar_angle, {0.02215, 0.00056, 0.00058}, solar_mass,
                           {2.513e-3, 2.1e-5, 1.9e-5}}, 0.470, 212.0};
    return {ordering, {solar_angle, {0.02231, 0.00056, 0.00056}, solar_mass,
                       {-2.484e-3, 2.0e-5, 2.0e-5}}, 0.550, 274.0};
}

} // namespace jade::juno::joint
