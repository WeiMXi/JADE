#pragma once

#include "JUNODetectorPhysics.h++"

#include <array>
#include <cstddef>
#include <filesystem>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace jade_nl {
class Inputs;
class PreparedJuno;
}  // namespace jade_nl

namespace jade::juno::joint {

enum class Background : std::size_t {
    Acc, FastN, DoubleN, Li9, AlphaN, Geo, World, Atm, BiPo, Count
};

inline constexpr std::size_t kBackgroundCount = 9;
static_assert(static_cast<std::size_t>(Background::Count) == kBackgroundCount);
inline constexpr std::array<std::string_view, kBackgroundCount> background_names{
    "other", "inactive_1", "inactive_2", "lihe", "inactive_4", "geo", "wr", "inactive_7", "bipo214"
};
inline constexpr std::size_t kPublicBackgroundCount = 5;
inline constexpr std::array<std::string_view, kPublicBackgroundCount> public_background_names{
    "lihe", "geo", "wr", "bipo214", "other"
};
// Map the 5 public background categories to their slots inside the 9-slot array:
// lihe->3, geo->5, wr->6, bipo214->8, other->0 (with slots 1, 2, 4, 7 zeroed).
inline constexpr std::array<std::size_t, kPublicBackgroundCount> public_background_slots{
    3, 5, 6, 8, 0
};

struct ReactorGroupConfig {
    double baseline_m{0.0};
    double baseline_km{0.0};
    double thermal_power_gw{0.0};
    std::array<double, 4> fission_fractions{};
};

struct JointAnalysisInputs2026 {
    std::filesystem::path data_file;
    std::filesystem::path nl_file;
    double live_days{0.0};
    double efficiency{0.0};
    double norm_sigma{0.0};
    double thermal_power_sigma{0.0};
    // GLoBES layout: 158 edges [0, 0.7, ..., 12] and 157 selected counts,
    // including the empty leading [0, 0.7) bin. Never reapply efficiency to backgrounds.
    std::vector<double> edges_mev;
    std::vector<double> data_counts;
    std::array<std::vector<double>, kBackgroundCount> backgrounds;
    std::array<double, kBackgroundCount> active_rate_errors{};
    std::array<double, kBackgroundCount> active_shape_errors{};
    std::array<bool, kBackgroundCount> background_slot_active{};
    std::shared_ptr<const jade_nl::Inputs> nl_model;
    jade::juno::DetectorResolution resolution;
    // In GeV units matching DetectorResolution (.a in sqrt(GeV), .b dimensionless, .c in GeV).
    jade::juno::DetectorResolution resolution_sigma;
    ReactorGroupConfig juno_near_reactor;
    ReactorGroupConfig juno_distant_reactor;

    /// Evaluate JUNO visible energy E_vis [MeV] for positron deposited energy E_dep [MeV].
    [[nodiscard]] auto evaluate_juno_evis_mev(
        double deposited_mev,
        const std::array<double, 4>& pulls) const -> double;
};

/// Read explicit standardized spectra and nonlinearity ROOT files.
[[nodiscard]] auto load_joint_inputs(
    const std::filesystem::path& data_path,
    const std::filesystem::path& nl_path) -> JointAnalysisInputs2026;

[[nodiscard]] auto load_tao_reactor_group(const std::filesystem::path& path) -> ReactorGroupConfig;

}  // namespace jade::juno::joint
