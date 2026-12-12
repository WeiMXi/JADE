#pragma once

#include <cstdlib>
#include <filesystem>
#include <string_view>
#include <system_error>

#ifndef DDSCAN_PACKAGE_DATA_DIR
#define DDSCAN_PACKAGE_DATA_DIR "data"
#endif

namespace jade::paths {

class ScopedCurrentPath {
public:
    explicit ScopedCurrentPath(const std::filesystem::path& target_path)
        : saved_path_{std::filesystem::current_path()} {
        std::filesystem::current_path(target_path);
    }

    ~ScopedCurrentPath() {
        auto ec = std::error_code{};
        std::filesystem::current_path(saved_path_, ec);
    }

    ScopedCurrentPath(const ScopedCurrentPath&) = delete;
    auto operator=(const ScopedCurrentPath&) -> ScopedCurrentPath& = delete;
    ScopedCurrentPath(ScopedCurrentPath&&) = delete;
    auto operator=(ScopedCurrentPath&&) -> ScopedCurrentPath& = delete;

private:
    std::filesystem::path saved_path_;
};

[[nodiscard]] inline auto source_root() -> std::filesystem::path {
    // Resolve once, before callers change cwd to the runtime root. Relative
    // environment overrides are relative to the original invocation directory.
    static const auto root = [] {
        if (const char* value = std::getenv("DDSCAN_DATA_DIR"); value && *value) {
            return std::filesystem::absolute(value).lexically_normal();
        }
        auto ec = std::error_code{};
        const auto executable = std::filesystem::read_symlink("/proc/self/exe", ec);
        if (!ec) {
            const auto installed = (executable.parent_path() / "../share/ddscan").lexically_normal();
            if (std::filesystem::is_directory(installed / "experiments")) return installed;
        }
        return std::filesystem::absolute(DDSCAN_PACKAGE_DATA_DIR).lexically_normal();
    }();
    return root;
}

[[nodiscard]] inline auto experiments_root() -> std::filesystem::path {
    return source_root() / "experiments";
}

[[nodiscard]] inline auto experiment_file(std::string_view experiment,
                                          std::string_view file) -> std::filesystem::path {
    return experiments_root() / experiment / file;
}

}  // namespace jade::paths
