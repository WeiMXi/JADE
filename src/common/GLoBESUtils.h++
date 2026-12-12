#pragma once

#ifdef __cplusplus
extern "C" {
#endif
#include <globes/globes.h>
#ifdef __cplusplus
}
#endif

#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>

namespace jade::juno {

namespace detail {
using GlbParamsObject = std::remove_pointer_t<glb_params>;
using GlbProjectionObject = std::remove_pointer_t<glb_projection>;
}  // namespace detail

struct GlbParamsDeleter {
    auto operator()(detail::GlbParamsObject* params) const noexcept -> void {
        if (params != nullptr) {
            glbFreeParams(params);
        }
    }
};

struct GlbProjectionDeleter {
    auto operator()(detail::GlbProjectionObject* projection) const noexcept -> void {
        if (projection != nullptr) {
            glbFreeProjection(projection);
        }
    }
};

using GlbParamsHandle = std::unique_ptr<detail::GlbParamsObject, GlbParamsDeleter>;
using GlbProjectionHandle = std::unique_ptr<detail::GlbProjectionObject, GlbProjectionDeleter>;

enum class MinimizerBackend {
    Powell,
    NestedPowell,
    Mcubes,
};

inline constexpr auto kMinimizerBackendChoices = std::string_view{"powell|nested-powell|mcubes"};

[[nodiscard]] inline auto minimizer_backend_label(MinimizerBackend backend) -> std::string_view {
    switch (backend) {
    case MinimizerBackend::Powell:
        return "powell";
    case MinimizerBackend::NestedPowell:
        return "nested-powell";
    case MinimizerBackend::Mcubes:
        return "mcubes";
    }
    return "unknown";
}

[[nodiscard]] inline auto parse_minimizer_backend(std::string_view value) -> MinimizerBackend {
    if (value == "powell") {
        return MinimizerBackend::Powell;
    }
    if (value == "nested-powell") {
        return MinimizerBackend::NestedPowell;
    }
    if (value == "mcubes") {
        return MinimizerBackend::Mcubes;
    }
    throw std::runtime_error(std::string{"unknown minimizer backend: "} + std::string{value});
}

[[nodiscard]] inline auto parse_minimizer_backend_from_argv(
    int argc,
    char* argv[],
    MinimizerBackend default_backend = MinimizerBackend::Powell) -> MinimizerBackend {
    for (int i = 1; i < argc; ++i) {
        const auto arg = std::string_view{argv[i]};
        if (arg != "--minimizer") {
            continue;
        }
        if (i + 1 >= argc) {
            throw std::runtime_error("missing value for --minimizer");
        }
        return parse_minimizer_backend(argv[i + 1]);
    }
    return default_backend;
}

inline auto select_minimizer_backend(MinimizerBackend backend) -> void {
    switch (backend) {
    case MinimizerBackend::Powell:
        if (glbSelectMinimizer(GLB_MIN_POWELL) != 0) {
            throw std::runtime_error("failed to select GLoBES Powell minimizer");
        }
        return;
    case MinimizerBackend::NestedPowell:
        if (glbSelectMinimizer(GLB_MIN_NESTED_POWELL) != 0) {
            throw std::runtime_error("failed to select GLoBES nested Powell minimizer");
        }
        return;
    case MinimizerBackend::Mcubes:
        throw std::runtime_error(
            "MCUBES backend requested, but MonteCUBES glue is not wired into JADE yet");
    }
}

struct ScopedGlbExperimentList {
    ScopedGlbExperimentList() = default;

    ScopedGlbExperimentList(const ScopedGlbExperimentList&) = delete;
    auto operator=(const ScopedGlbExperimentList&) -> ScopedGlbExperimentList& = delete;

    ScopedGlbExperimentList(ScopedGlbExperimentList&&) = delete;
    auto operator=(ScopedGlbExperimentList&&) -> ScopedGlbExperimentList& = delete;

    ~ScopedGlbExperimentList() {
        glbClearExperimentList();
    }
};

[[nodiscard]] inline auto make_glb_params() -> GlbParamsHandle {
    return GlbParamsHandle{glbAllocParams()};
}

[[nodiscard]] inline auto make_glb_projection() -> GlbProjectionHandle {
    return GlbProjectionHandle{glbAllocProjection()};
}

}  // namespace jade::juno
