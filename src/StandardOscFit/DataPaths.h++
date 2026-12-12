#pragma once
#include "NativeModel.h++"
#include <array>
#include <filesystem>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace stdosc {
inline constexpr std::array isotopes{"U235", "U238", "Pu239", "Pu241"};
inline constexpr std::pair<std::string_view, std::string Options::*> input_flags[]{
    {"--data", &Options::root}, {"--nl", &Options::nl}, {"--leakage", &Options::leakage},
    {"--flux-dir", &Options::flux_dir}, {"--model-config", &Options::model_config},
    {"--dyb-prompt-file", &Options::dyb_prompt_file},
    {"--geo", &Options::geo}, {"--low", &Options::low}};
inline constexpr auto input_usage =
    "  --data FILE --nl FILE --leakage FILE --flux-dir DIR --model-config FILE\n"
    "  --dyb-prompt-file FILE --low FILE [--geo U_TH_TEMPLATE_FILE]\n";

template<class Next>
bool parse_input(Options& o, std::string_view option, Next&& next) {
    for (const auto& [flag, field] : input_flags) {
        if (flag != option) continue;
        o.*field = next();
        return true;
    }
    return false;
}

inline const char* geo_mode(const Options& options) {
    return options.geo.empty() ? "combined_observation" : "separate_u_th";
}

inline auto flux_path(const std::filesystem::path& dir, std::string_view isotope) {
    return dir / (std::string(isotope) + ".dat");
}

inline void require_inputs(const Options& o) {
    for (const auto& [flag, field] : input_flags) {
        const auto& value = o.*field;
        if (field == &Options::geo && value.empty()) continue;
        if (value.empty()) throw std::invalid_argument("Required input: " + std::string(flag));
        const bool valid = field == &Options::flux_dir ? std::filesystem::is_directory(value)
                                                       : std::filesystem::is_regular_file(value);
        if (!valid) throw std::invalid_argument("Invalid input for " + std::string(flag) + ": " + value);
    }
}
}
