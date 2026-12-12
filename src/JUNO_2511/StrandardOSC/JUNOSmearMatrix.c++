#include "JUNOSmearMatrix.h++"

#include <cmath>
#include <string>

#include "jade_paths.h++"

namespace jade::juno {

// =========================================================================
// Initialize the 2511 setup with realistic energy response and Daya Bay.
// =========================================================================

void initialize_juno(glb_exp* in, int* counter) {
    const auto experiment_file =
        jade::paths::experiment_file("JUNO_2511", "JUNO.glb").string();
    glbInitExperiment(experiment_file.c_str(), in, counter);

    const int n_exp = *counter - 1;
    constexpr int kJunoChannelCount = 4;

    const DetectorResolution juno_resolution{
        .a = 0.0331 * std::sqrt(1e-3),
        .b = 0.0128,
        .c = 0.000014 * 1e-3,
    };

    const SmearConfig juno_config{
        .mode = SmearMode::Realistic,
        .resolution = juno_resolution,
        .energy_shift = 0.0,
    };

    for (int channel = 0; channel < kJunoChannelCount; ++channel) {
        create_smear_matrix(n_exp, channel, juno_config, ls_cfg_2511);
    }

    const auto dayabay_file =
        jade::paths::experiment_file("JUNO_2511", "DayaBay.glb").string();
    glbInitExperiment(dayabay_file.c_str(), in, counter);

    create_smear_matrix(n_exp + 1, 0, juno_config, ls_cfg_2511);
}

}  // namespace jade::juno
