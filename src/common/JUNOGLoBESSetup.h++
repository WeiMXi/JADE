#pragma once

#ifdef __cplusplus
extern "C" {
#endif
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif

#include "GLoBESUtils.h++"

#include <cmath>

namespace jade::juno {

using GlbChiFunction = double (*)(int, int, int, double*, double*, void*);

template <typename Initializer>
inline auto initialize_globes(char* program_name,
                              Initializer initialize_experiment,
                              MinimizerBackend minimizer_backend = MinimizerBackend::Powell) -> void {
    glbInit(program_name);
    select_minimizer_backend(minimizer_backend);
    initialize_experiment(&glb_experiment_list[0], &glb_num_of_exps);
}

template <typename Background, typename Context>
inline auto bind_background(Context& context, Background& background) -> void {
    context.background = &background;
}

template <typename Context, typename Initializer>
inline auto initialize_globes_with_chi(char* program_name,
                                       GlbChiFunction chi_function,
                                       int pull_count,
                                       const char* chi_name,
                                       Context* context,
                                       Initializer initialize_experiment,
                                       MinimizerBackend minimizer_backend = MinimizerBackend::Powell) -> void {
    glbInit(program_name);
    select_minimizer_backend(minimizer_backend);
    glbDefineChiFunction(chi_function, pull_count, chi_name, static_cast<void*>(context));
    initialize_experiment(&glb_experiment_list[0], &glb_num_of_exps);
}

[[nodiscard]] inline auto theta_from_sin2(double sin2_theta) -> double {
    return std::asin(std::sqrt(sin2_theta));
}

[[nodiscard]] inline auto theta_from_sin2_double_angle(double sin2_2theta) -> double {
    return 0.5 * std::asin(std::sqrt(sin2_2theta));
}

inline auto define_oscillation_params(glb_params params,
                                      double theta12,
                                      double theta13,
                                      double theta23,
                                      double delta_cp,
                                      double dm21,
                                      double dm31,
                                      double density = 1.0) -> void {
    glbDefineParams(params,
                    theta12,
                    theta13,
                    theta23,
                    delta_cp,
                    dm21,
                    dm31);
    glbSetDensityParams(params, density, GLB_ALL);
}

inline auto define_oscillation_params_from_sin2(glb_params params,
                                                double sin2_theta12,
                                                double sin2_theta13,
                                                double sin2_theta23,
                                                double delta_cp,
                                                double dm21,
                                                double dm31,
                                                double density = 1.0) -> void {
    define_oscillation_params(params,
                              theta_from_sin2(sin2_theta12),
                              theta_from_sin2(sin2_theta13),
                              theta_from_sin2(sin2_theta23),
                              delta_cp,
                              dm21,
                              dm31,
                              density);
}

inline auto define_input_errors(glb_params params,
                                double theta12_sigma,
                                double theta13_sigma,
                                double theta23_sigma,
                                double delta_cp_sigma,
                                double dm21_sigma,
                                double dm31_sigma,
                                double density_sigma) -> void {
    glbDefineParams(params,
                    theta12_sigma,
                    theta13_sigma,
                    theta23_sigma,
                    delta_cp_sigma,
                    dm21_sigma,
                    dm31_sigma);
    glbSetDensityParams(params, density_sigma, GLB_ALL);
}

}  // namespace jade::juno
