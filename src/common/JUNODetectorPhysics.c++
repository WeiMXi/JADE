#include "JUNODetectorPhysics.h++"

#ifdef __cplusplus
extern "C" {
#endif
#include <glb_types.h>
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif


#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <print>
#include <vector>

#include <gsl/gsl_sf_erf.h>

namespace jade::juno {

namespace {

constexpr double kGaussianSupportSigma = 6.0;

[[nodiscard]] auto evaluate_ls_polynomial(double value,
                                          const std::array<double, 7>& coefficients) -> double {
    double result = 0.0;
    for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it) {
        result = result * value + *it;
    }
    return result;
}

[[nodiscard]] auto gaussian_bin_probability(double rec_lower,
                                            double rec_upper,
                                            double mu,
                                            double sigma_gev) -> double {
    const double sqrt2_sigma = std::sqrt(2.0) * sigma_gev;
    const double p1 = 0.5 * (1.0 + gsl_sf_erf((rec_upper - mu) / sqrt2_sigma));
    const double p2 = 0.5 * (1.0 + gsl_sf_erf((rec_lower - mu) / sqrt2_sigma));
    return p1 - p2;
}

}  // namespace

// =========================================================================
// Detector response helpers
// =========================================================================

auto juno_e_vis_gev(double e_nu_gev,
                    const LSNonlinearityConfig& ls_cfg) -> double {
    const double e_nu_mev = e_nu_gev * 1000.0;
    const double e_dep_mev = e_nu_mev - ls_cfg.ibd_threshold_MeV;

    if (e_dep_mev <= 0.0) {
        return 0.0;
    }

    const double x = e_dep_mev;

    if (x < ls_cfg.clamp_min_MeV || x > ls_cfg.clamp_max_MeV) {
        return x / 1000.0;
    }

    const double y = evaluate_ls_polynomial(x, ls_cfg.coeffs);

    const double e_vis_mev = e_dep_mev * y;
    return e_vis_mev / 1000.0;
}

auto juno_sigma(double e_vis_gev, const DetectorResolution& res) -> double {
    if (e_vis_gev <= 0.0) {
        return 0.0;
    }

    const double sqrt_e = std::sqrt(e_vis_gev);
    return std::sqrt((res.a / sqrt_e) * (res.a / sqrt_e)
                     + res.b * res.b
                     + (res.c / e_vis_gev) * (res.c / e_vis_gev))
           * e_vis_gev;
}

// =========================================================================
// Probability density functions
// =========================================================================

auto calc_probability_realistic(int i, int j,
                                const glb_smear* data,
                                const SmearConfig& config,
                                const ReconstructedEnergyFunction& reconstructed_energy_gev) -> double {
    const double e_nu_gev = glb_sbin_center(j, data);
    const double e_vis_gev = reconstructed_energy_gev(e_nu_gev);

    if (e_vis_gev <= 0.0) {
        return 0.0;
    }

    const double sigma_gev = juno_sigma(e_vis_gev, config.resolution);
    if (sigma_gev <= 0.0) {
        return 0.0;
    }

    const double rec_upper = glb_upper_bin_boundary(i, data);
    const double rec_lower = glb_lower_bin_boundary(i, data);

    const double mu = e_vis_gev * (1.0 + config.energy_scale_relative) + config.energy_shift;
    return gaussian_bin_probability(rec_lower, rec_upper, mu, sigma_gev);
}

auto calc_probability_realistic(int i, int j,
                                const glb_smear* data,
                                const SmearConfig& config,
                                const LSNonlinearityConfig& ls_cfg) -> double {
    return calc_probability_realistic(
        i,
        j,
        data,
        config,
        [&ls_cfg](double e_nu_gev) {
            return juno_e_vis_gev(e_nu_gev, ls_cfg);
        });
}

auto calc_probability_ideal(int i, int j,
                            const glb_smear* data) -> double {
    const double rec_lower = glb_lower_bin_boundary(i, data);
    const double rec_upper = glb_upper_bin_boundary(i, data);

    const double true_lower = glb_lower_sbin_boundary(j, data);
    const double true_upper = glb_upper_sbin_boundary(j, data);
    const double true_width = true_upper - true_lower;

    if (true_width <= 0.0) {
        return 0.0;
    }

    const double overlap_lower = std::max(true_lower, rec_lower);
    const double overlap_upper = std::min(true_upper, rec_upper);

    if (overlap_upper > overlap_lower) {
        return (overlap_upper - overlap_lower) / true_width;
    }
    return 0.0;
}

// =========================================================================
// Smear matrix construction
// =========================================================================

void create_smear_matrix(int exp, int channel,
                         const SmearConfig& config,
                         const ReconstructedEnergyFunction& reconstructed_energy_gev,
                         bool reuse_storage) {
    if (exp < 0 || glb_experiment_list[exp] == nullptr) {
        std::println(stderr,
                     "[create_smear_matrix] invalid experiment index: {}",
                     exp);
        return;
    }

    auto* experiment = glb_experiment_list[exp];

    if (experiment->smear_data[channel] == nullptr) {
        std::println(stderr,
                     "[create_smear_matrix] invalid smear_data for exp={} channel={}",
                     exp,
                     channel);
        return;
    }

    const int rows = experiment->smear_data[channel]->numofbins;
    const int columns = experiment->smear_data[channel]->simbins;

    if (!reuse_storage) {
        for (int i = 0; i < rows; ++i) {
            std::free(experiment->smear[channel][i]);
        }
        std::free(experiment->lowrange[channel]);
        std::free(experiment->uprange[channel]);

        experiment->lowrange[channel] =
            static_cast<int*>(std::malloc((rows + 1) * sizeof(int)));
        experiment->uprange[channel] =
            static_cast<int*>(std::malloc((rows + 1) * sizeof(int)));
        for (int i = 0; i < rows; ++i) {
            experiment->smear[channel][i] =
                static_cast<double*>(std::malloc((columns + 1) * sizeof(double)));
        }
    }

    const auto* smear_data = experiment->smear_data[channel];

    auto rec_lower_bounds = std::vector<double>(static_cast<std::size_t>(rows), 0.0);
    auto rec_upper_bounds = std::vector<double>(static_cast<std::size_t>(rows), 0.0);
    for (int i = 0; i < rows; ++i) {
        rec_lower_bounds[static_cast<std::size_t>(i)] = glb_lower_bin_boundary(i, smear_data);
        rec_upper_bounds[static_cast<std::size_t>(i)] = glb_upper_bin_boundary(i, smear_data);
    }

    auto dense_smear = std::vector<double>(static_cast<std::size_t>(rows) * static_cast<std::size_t>(columns), 0.0);

    if (config.mode == SmearMode::Realistic) {
        const auto find_first_row = [&](double support_min) {
            const auto it = std::lower_bound(rec_upper_bounds.begin(), rec_upper_bounds.end(), support_min);
            return static_cast<int>(std::distance(rec_upper_bounds.begin(), it));
        };
        const auto find_last_row = [&](double support_max) {
            const auto it = std::upper_bound(rec_lower_bounds.begin(), rec_lower_bounds.end(), support_max);
            return static_cast<int>(std::distance(rec_lower_bounds.begin(), it)) - 1;
        };

        for (int j = 0; j < columns; ++j) {
            const double e_nu_gev = glb_sbin_center(j, smear_data);
            const double e_vis_gev = reconstructed_energy_gev(e_nu_gev);
            if (e_vis_gev <= 0.0) {
                continue;
            }

            const double sigma_gev = juno_sigma(e_vis_gev, config.resolution);
            if (sigma_gev <= 0.0) {
                continue;
            }

            const double mu = e_vis_gev * (1.0 + config.energy_scale_relative) + config.energy_shift;
            const double support_min = mu - kGaussianSupportSigma * sigma_gev;
            const double support_max = mu + kGaussianSupportSigma * sigma_gev;

            int row_begin = find_first_row(support_min);
            int row_end = find_last_row(support_max);
            row_begin = std::clamp(row_begin, 0, rows);
            row_end = std::clamp(row_end, -1, rows - 1);
            if (row_begin > row_end) {
                continue;
            }

            for (int i = row_begin; i <= row_end; ++i) {
                const double prob = gaussian_bin_probability(rec_lower_bounds[static_cast<std::size_t>(i)],
                                                             rec_upper_bounds[static_cast<std::size_t>(i)],
                                                             mu,
                                                             sigma_gev);
                if (prob > 1.0e-6) {
                    dense_smear[static_cast<std::size_t>(i) * static_cast<std::size_t>(columns)
                              + static_cast<std::size_t>(j)] = prob;
                }
            }
        }
    }
    else {
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < columns; ++j) {
                const double prob = calc_probability_ideal(i, j, smear_data);
                if (prob > 1.0e-6) {
                    dense_smear[static_cast<std::size_t>(i) * static_cast<std::size_t>(columns)
                              + static_cast<std::size_t>(j)] = prob;
                }
            }
        }
    }

    for (int i = 0; i < rows; ++i) {
        const auto row_offset = static_cast<std::size_t>(i) * static_cast<std::size_t>(columns);
        int first = 0;
        while (first < columns && dense_smear[row_offset + static_cast<std::size_t>(first)] <= 0.0) {
            ++first;
        }

        int last = columns - 1;
        while (last >= first && dense_smear[row_offset + static_cast<std::size_t>(last)] <= 0.0) {
            --last;
        }

        if (first > last) {
            experiment->lowrange[channel][i] = 0;
            experiment->uprange[channel][i] = -1;
            experiment->smear[channel][i][0] = 0.0;
            continue;
        }

        experiment->lowrange[channel][i] = first;
        experiment->uprange[channel][i] = last;
        for (int j = first; j <= last; ++j) {
            experiment->smear[channel][i][j - first] =
                dense_smear[row_offset + static_cast<std::size_t>(j)];
        }
    }

    experiment->lowrange[channel][rows] = -1;
    experiment->uprange[channel][rows] = -1;
    experiment->smear[channel][rows] = nullptr;
}

void create_smear_matrix(int exp, int channel,
                         const SmearConfig& config,
                         const LSNonlinearityConfig& ls_cfg,
                         bool reuse_storage) {
    create_smear_matrix(
        exp,
        channel,
        config,
        [&ls_cfg](double e_nu_gev) {
            return juno_e_vis_gev(e_nu_gev, ls_cfg);
        },
        reuse_storage);
}

}  // namespace jade::juno
