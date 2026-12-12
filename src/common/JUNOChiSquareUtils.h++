#pragma once

#include <algorithm>

namespace jade::juno {

[[nodiscard]] inline auto clamp_variance(double value,
                                         double minimum_variance = 1e-12) -> double {
    return std::max(value, minimum_variance);
}

[[nodiscard]] inline auto cnp_variance(double measured,
                                       double theory,
                                       double minimum_variance = 1e-12) -> double {
    const double safe_theory = std::max(theory, minimum_variance);
    if (measured > 0.0) {
        return 3.0 / ((1.0 / measured) + (2.0 / safe_theory));
    }
    return safe_theory / 2.0;
}

[[nodiscard]] inline auto pearson_variance(double theory,
                                           double minimum_variance = 1e-12) -> double {
    return std::max(theory, minimum_variance);
}

[[nodiscard]] inline auto pull_value(const double* pulls,
                                     int pull_count,
                                     int index) -> double {
    return (pulls != nullptr && pull_count > index) ? pulls[index] : 0.0;
}

[[nodiscard]] inline auto prior_sigma(const double* errors,
                                      int error_count,
                                      int index,
                                      double fallback) -> double {
    if (errors != nullptr && error_count > index && errors[index] > 0.0) {
        return errors[index];
    }
    return fallback;
}

}  // namespace jade::juno
