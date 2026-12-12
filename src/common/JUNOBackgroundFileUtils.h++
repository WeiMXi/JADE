#pragma once

#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace jade::juno {

[[nodiscard]] inline auto load_flux_col5(std::string_view path,
                                         std::size_t max_points,
                                         double energy_scale,
                                         std::vector<double>& energies,
                                         std::vector<double>& values) -> int {
    std::ifstream input{path.data()};
    if (!input.is_open()) {
        return -1;
    }

    energies.clear();
    values.clear();
    energies.reserve(max_points);
    values.reserve(max_points);

    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#' || line[0] == '%') {
            continue;
        }

        double c1 = 0.0;
        double c2 = 0.0;
        double c3 = 0.0;
        double c4 = 0.0;
        double c5 = 0.0;
        double c6 = 0.0;
        double c7 = 0.0;
        auto fields = std::istringstream{line};
        if (fields >> c1 >> c2 >> c3 >> c4 >> c5 >> c6 >> c7) {
            if (energies.size() >= max_points) {
                return -1;
            }

            energies.push_back(c1 * energy_scale);
            values.push_back(c5);
        }
    }

    return 0;
}

[[nodiscard]] inline auto load_shape_csv(std::string_view path,
                                         std::size_t max_points,
                                         std::vector<double>& energies,
                                         std::vector<double>& values) -> int {
    std::ifstream input{path.data()};
    if (!input.is_open()) {
        return -1;
    }

    energies.clear();
    values.clear();
    energies.reserve(max_points);
    values.reserve(max_points);

    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#' || line[0] == '%') {
            continue;
        }

        std::replace(line.begin(), line.end(), ',', ' ');

        double energy_mev = 0.0;
        double sigma_percent = 0.0;
        auto fields = std::istringstream{line};
        if (fields >> energy_mev >> sigma_percent) {
            if (energies.size() >= max_points) {
                return -1;
            }
            energies.push_back(energy_mev);
            values.push_back(sigma_percent / 100.0);
        }
    }

    return energies.empty() ? -1 : 0;
}

[[nodiscard]] inline auto load_nl_csv(std::string_view path,
                                      std::size_t max_points,
                                      std::vector<double>& energies,
                                      std::vector<double>& values) -> int {
    std::ifstream input{path.data()};
    if (!input.is_open()) {
        return -1;
    }

    energies.clear();
    values.clear();
    energies.reserve(max_points);
    values.reserve(max_points);

    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#' || line[0] == '%') {
            continue;
        }

        std::replace(line.begin(), line.end(), ',', ' ');

        double energy_mev = 0.0;
        double nl_value = 0.0;
        auto fields = std::istringstream{line};
        if (fields >> energy_mev >> nl_value) {
            if (energies.size() >= max_points) {
                return -1;
            }
            energies.push_back(energy_mev);
            values.push_back(nl_value);  // NL factor ~0.9–1.04, no percent scaling
        }
    }

    return energies.empty() ? -1 : 0;
}

[[nodiscard]] inline auto interpolate_sigma(const std::vector<double>& energies_mev,
                                            const std::vector<double>& sigma_frac,
                                            double energy_mev) -> double {
    if (energies_mev.empty() || sigma_frac.empty() || energies_mev.size() != sigma_frac.size()) {
        return 0.0;
    }

    if (energy_mev <= energies_mev.front()) {
        return sigma_frac.front();
    }
    if (energy_mev >= energies_mev.back()) {
        return sigma_frac.back();
    }

    for (std::size_t i = 1; i < energies_mev.size(); ++i) {
        if (energy_mev <= energies_mev[i]) {
            const double e0 = energies_mev[i - 1];
            const double e1 = energies_mev[i];
            const double s0 = sigma_frac[i - 1];
            const double s1 = sigma_frac[i];
            const double t = (energy_mev - e0) / (e1 - e0);
            return s0 + t * (s1 - s0);
        }
    }

    return sigma_frac.back();
}

[[nodiscard]] inline auto average_shape_sigma_in_bin(const std::vector<double>& energies_mev,
                                                     const std::vector<double>& sigma_frac,
                                                     double bin_center_mev,
                                                     double bin_width_mev) -> double {
    if (energies_mev.empty() || sigma_frac.empty() || energies_mev.size() != sigma_frac.size()) {
        return 0.0;
    }

    const double low_edge = bin_center_mev - 0.5 * bin_width_mev;
    const double high_edge = bin_center_mev + 0.5 * bin_width_mev;

    double sum = 0.0;
    double count = 0.0;
    for (std::size_t i = 0; i < energies_mev.size(); ++i) {
        if (energies_mev[i] >= low_edge && energies_mev[i] < high_edge) {
            sum += sigma_frac[i];
            count += 1.0;
        }
    }

    if (count > 0.0) {
        return sum / count;
    }

    return interpolate_sigma(energies_mev, sigma_frac, bin_center_mev);
}

}  // namespace jade::juno
