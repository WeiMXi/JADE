#pragma once

#ifdef __cplusplus
extern "C" {
#endif
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif

#include "../ledlib/Engine/ProbabilityEngine.h++"

#include <charconv>
#include <expected>
#include <filesystem>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>

namespace jade::led {

struct CliError {
    std::string message{};
};

struct LEDPoint {
    double radius_micron{1.0};
    double c1r{10.0};
    double c2r{-10.0};
    double c3r{-10.0};
    double mu1r{0.1}; // Legacy name: lightest-tower reference, mu1R(NO)/mu3R(IO).
    std::optional<double> explicit_m0sq_eV2{};
    int modes{40};
};

struct DDOSCProgramOptions {
    LEDPoint led{};
    std::string output_prefix{};
    LED::CalProbability::EngineMode engine_mode{LED::CalProbability::EngineMode::Auto};
    double vacuum_density_threshold{1.0e-8};
    bool show_help{false};
};

struct OutputFiles {
    std::filesystem::path signal{};
    std::filesystem::path total{};
    std::filesystem::path dyb{};
    std::filesystem::path probability{};
    std::filesystem::path breakdown{};
};

inline constexpr int kLEDProbabilityParameterCount = LED::CalProbability::GLB_M0SQUARE + 1;

template <typename T>
[[nodiscard]] inline auto parse_number(std::string_view text,
                                       std::string_view flag) -> std::expected<T, CliError> {
    T value{};
    const auto* begin = text.data();
    const auto* end = begin + text.size();
    const auto [ptr, ec] = std::from_chars(begin, end, value);
    if (ec != std::errc{} || ptr != end) {
        return std::unexpected(CliError{std::format("invalid value for {}: {}", flag, text)});
    }
    return value;
}

[[nodiscard]] inline auto require_value(std::span<char* const> args,
                                        std::size_t& index,
                                        std::string_view flag) -> std::expected<std::string_view, CliError> {
    if (index + 1 >= args.size()) {
        return std::unexpected(CliError{std::format("missing value for {}", flag)});
    }
    return std::string_view{args[++index]};
}

[[nodiscard]] inline auto resolved_m0sq_eV2(
    const LEDPoint& point, double signed_dm31_eV2 = LED::CalProbability::DMSQ31_NH) -> double {
    if (point.explicit_m0sq_eV2.has_value()) return *point.explicit_m0sq_eV2;
    if (!(point.radius_micron > 0.0) || !std::isfinite(point.radius_micron)
        || !std::isfinite(signed_dm31_eV2) || signed_dm31_eV2 == 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    const auto reference_cR = signed_dm31_eV2 > 0.0 ? point.c1r : point.c3r;
    const auto root = LED::CalProbability::SolveVacuumReferenceRoot(reference_cR, point.mu1r);
    const auto r = LED::CalProbability::mum_to_eVinv(point.radius_micron);
    return root.root / r / r;
}

// Report this solution only on Success. Unlike the legacy approximate helpers,
// it returns all three exact-equation masses and brane couplings in tower order.
[[nodiscard]] inline auto exact_vacuum_mass_solution(glb_params params, const LEDPoint& point)
    -> LED::CalProbability::VacuumMassSolution {
    return LED::CalProbability::EvaluateVacuumMasses(
        point.radius_micron, {point.c1r, point.c2r, point.c3r}, point.mu1r,
        glbGetOscParams(params, GLB_DM_21), glbGetOscParams(params, GLB_DM_31));
}

[[nodiscard]] inline auto parse_engine_mode(std::string_view mode)
    -> std::optional<LED::CalProbability::EngineMode> {
    if (mode == "auto") {
        return LED::CalProbability::EngineMode::Auto;
    }
    if (mode == "matter") {
        return LED::CalProbability::EngineMode::Matter;
    }
    if (mode == "vacuum") {
        return LED::CalProbability::EngineMode::Vacuum;
    }
    return std::nullopt;
}

inline auto register_probability_engine() -> void {
    glbRegisterProbabilityEngine(kLEDProbabilityParameterCount,
                                 &LED::CalProbability::my_probability_matrix,
                                 &LED::CalProbability::my_set_oscillation_parameters,
                                 &LED::CalProbability::my_get_oscillation_parameters,
                                 nullptr);
}

inline auto configure_probability_engine(glb_params params,
                                         const LEDPoint& point) -> void {
    glbSetOscParams(params, point.radius_micron, LED::CalProbability::GLB_R);
    glbSetOscParams(params, point.c1r, LED::CalProbability::GLB_C1R);
    glbSetOscParams(params, point.c2r, LED::CalProbability::GLB_C2R);
    glbSetOscParams(params, point.c3r, LED::CalProbability::GLB_C3R);
    glbSetOscParams(params, resolved_m0sq_eV2(point, glbGetOscParams(params, GLB_DM_31)),
                    LED::CalProbability::GLB_M0SQUARE);
    LED::CalProbability::SetModesCutoff(point.modes);
    LED::CalProbability::SetReferenceLightestMuR(point.mu1r);
}

inline auto configure_probability_runtime(const DDOSCProgramOptions& options) -> void {
    LED::CalProbability::SetEngineMode(options.engine_mode);
    LED::CalProbability::SetVacuumDensityThreshold(options.vacuum_density_threshold);
}

[[nodiscard]] inline auto describe(
    const LEDPoint& point, double signed_dm31_eV2 = LED::CalProbability::DMSQ31_NH) -> std::string {
    if (point.explicit_m0sq_eV2.has_value()) {
        return std::format("DDOSC benchmark: R={} c1R={} c2R={} c3R={} m0sq={} modes={}",
                           point.radius_micron,
                           point.c1r,
                           point.c2r,
                           point.c3r,
                           *point.explicit_m0sq_eV2,
                           point.modes);
    }

    return std::format("DDOSC benchmark: R={} c1R={} c2R={} c3R={} lightest_muR={} m0sq={} modes={}",
                       point.radius_micron,
                       point.c1r,
                       point.c2r,
                       point.c3r,
                       point.mu1r,
                       resolved_m0sq_eV2(point, signed_dm31_eV2),
                       point.modes);
}

[[nodiscard]] inline auto make_output_files(const std::filesystem::path& run_dir,
                                            std::string_view prefix) -> OutputFiles {
    return OutputFiles{
        .signal = run_dir / std::format("{}_JUNO_Signal.dat", prefix),
        .total = run_dir / std::format("{}_JUNO_Total.dat", prefix),
        .dyb = run_dir / std::format("{}_DYB.dat", prefix),
        .probability = run_dir / std::format("{}_JUNOProbNO.dat", prefix),
        .breakdown = run_dir / std::format("{}_SpectrumBreakdown.dat", prefix),
    };
}

[[nodiscard]] inline auto usage(std::string_view executable,
                                std::string_view default_prefix) -> std::string {
    return std::format(
        "usage: {} [options]\n"
        "  --R <double>              LED extra-dimension radius in micron\n"
        "  --c1r <double>            bulk mass parameter c1R\n"
        "  --c2r <double>            bulk mass parameter c2R\n"
        "  --c3r <double>            bulk mass parameter c3R\n"
        "  --mu1r <double>           lightest-tower reference muR: mu1R(NO)/mu3R(IO)\n"
        "  --m0sq <double>           use explicit lightest neutrino mass-squared [eV^2]\n"
        "  --modes <int>             KK mode cutoff (> 0)\n"
        "  --engine-mode <mode>      probability mode: auto|matter|vacuum (default: auto)\n"
        "  --vacuum-rho-threshold <double>\n"
        "                           density threshold [g/cm^3] for auto mode (default: 1e-8)\n"
        "  --output-prefix <string>  output filename prefix (default: {})\n"
        "  -h, --help                show this message\n",
        executable,
        default_prefix);
}

[[nodiscard]] inline auto parse_ddosc_program_options(
    std::span<char* const> args,
    std::string_view default_prefix) -> std::expected<DDOSCProgramOptions, CliError> {
    auto options = DDOSCProgramOptions{};
    options.output_prefix = std::string{default_prefix};

    for (std::size_t index = 0; index < args.size(); ++index) {
        const auto arg = std::string_view{args[index]};

        if (arg == "-h" || arg == "--help") {
            options.show_help = true;
            return options;
        }

        if (arg == "--R" || arg == "--radius") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<double>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.led.radius_micron = *parsed;
            continue;
        }

        if (arg == "--c1r") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<double>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.led.c1r = *parsed;
            continue;
        }

        if (arg == "--c2r") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<double>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.led.c2r = *parsed;
            continue;
        }

        if (arg == "--c3r") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<double>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.led.c3r = *parsed;
            continue;
        }

        if (arg == "--mu1r") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<double>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.led.mu1r = *parsed;
            continue;
        }

        if (arg == "--m0sq" || arg == "--m0-square") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<double>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.led.explicit_m0sq_eV2 = *parsed;
            continue;
        }

        if (arg == "--modes") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<int>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.led.modes = *parsed;
            continue;
        }

        if (arg == "--engine-mode") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            const auto mode = parse_engine_mode(*value);
            if (!mode.has_value()) {
                return std::unexpected(CliError{std::format("invalid value for {}: {}", arg, *value)});
            }
            options.engine_mode = *mode;
            continue;
        }

        if (arg == "--vacuum-rho-threshold") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            auto parsed = parse_number<double>(*value, arg);
            if (!parsed) return std::unexpected(parsed.error());
            options.vacuum_density_threshold = *parsed;
            continue;
        }

        if (arg == "--output-prefix") {
            auto value = require_value(args, index, arg);
            if (!value) return std::unexpected(value.error());
            options.output_prefix = std::string{*value};
            continue;
        }

        return std::unexpected(CliError{std::format("unknown option: {}", arg)});
    }

    if (options.led.radius_micron <= 0.0) {
        return std::unexpected(CliError{"--R must be > 0"});
    }
    if (options.led.mu1r <= 0.0 && !options.led.explicit_m0sq_eV2.has_value()) {
        return std::unexpected(CliError{"--mu1r must be > 0 when --m0sq is not provided"});
    }
    if (options.led.explicit_m0sq_eV2.has_value() && *options.led.explicit_m0sq_eV2 < 0.0) {
        return std::unexpected(CliError{"--m0sq must be >= 0"});
    }
    if (options.led.modes <= 0) {
        return std::unexpected(CliError{"--modes must be > 0"});
    }
    if (options.vacuum_density_threshold < 0.0) {
        return std::unexpected(CliError{"--vacuum-rho-threshold must be >= 0"});
    }
    if (options.output_prefix.empty()) {
        return std::unexpected(CliError{"--output-prefix must not be empty"});
    }

    return options;
}

}  // namespace jade::led