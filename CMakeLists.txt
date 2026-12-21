cmake_minimum_required(VERSION 3.21)
project(DDScan VERSION 1.0.0 LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Fail early when the compiler or its selected standard library lacks required C++23 features.
include(CheckCXXSourceCompiles)
check_cxx_source_compiles("\
#include <expected>
#include <format>
#include <print>
#include <vector>
int main() {
    std::expected<int, int> value{23};
    std::vector<int> items{*value};
    return std::format(\"{}\", items) == \"[23]\" ? 0 : 1;
}
" DDSCAN_HAS_CXX23_LIBRARY)
if(NOT DDSCAN_HAS_CXX23_LIBRARY)
    message(FATAL_ERROR "DDScan requires C++23 <expected>, <print>, and range <format> support. Use GCC 15 or an equivalent C++23 toolchain.")
endif()

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/bin")
include(CTest)
include(cmake/Dependencies.cmake)

option(DDSCAN_ENABLE_SANITIZERS "Enable address and undefined behavior sanitizers" OFF)
option(DDSCAN_BUILD_STANDARDOSC "Build the independent native standard-oscillation scanner" ON)
option(DDSCAN_FETCH_LEAKAGE "Download data/inputs/leakage.root during build if missing" ON)
set(DDSCAN_LEAKAGE_URL
    "https://github.com/WeiMXi/TAOEnergyLeakage/releases/download/v1.0.0/TAO_223.15K_FV800_FV650_100M.root"
    CACHE STRING "Download URL for data/inputs/leakage.root")
set(DDSCAN_LEAKAGE_SHA256
    "330a9311845af867e5c84e6933c2a6c0436fe5613a82d80cb08f681d916389d0"
    CACHE STRING "Expected SHA-256 digest of data/inputs/leakage.root")

if(DDSCAN_FETCH_LEAKAGE)
    set(_ddscan_fetch_all ALL)
else()
    set(_ddscan_fetch_all "")
endif()
add_custom_target(fetch_leakage_data ${_ddscan_fetch_all}
    COMMAND "${CMAKE_COMMAND}"
        "-DURL=${DDSCAN_LEAKAGE_URL}"
        "-DDEST=${PROJECT_SOURCE_DIR}/data/inputs/leakage.root"
        "-DEXPECTED_SHA256=${DDSCAN_LEAKAGE_SHA256}"
        -P "${PROJECT_SOURCE_DIR}/cmake/FetchLeakage.cmake"
    COMMENT "Checking data/inputs/leakage.root"
    VERBATIM
)

add_library(ddscan_options INTERFACE)
target_compile_options(ddscan_options INTERFACE $<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,IntelLLVM>:-Wall;-Wextra;-Wpedantic>)
if(DDSCAN_ENABLE_SANITIZERS)
    target_compile_options(ddscan_options INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(ddscan_options INTERFACE -fsanitize=address,undefined)
endif()
target_compile_definitions(ddscan_options INTERFACE DDSCAN_PACKAGE_DATA_DIR="${PROJECT_SOURCE_DIR}/data")

add_subdirectory(src)

install(TARGETS ddscan RUNTIME DESTINATION bin)
install(DIRECTORY data/ DESTINATION share/ddscan OPTIONAL)
install(FILES scripts/run.sh scripts/collect_ddscan_points.py scripts/prepare_dyb_prompt.py scripts/plot_spectrum.py
    DESTINATION share/ddscan/scripts)
install(FILES vendor/globes/COPYING vendor/globes/AUTHORS DESTINATION share/ddscan/licenses/globes)
install(FILES vendor/gsl/COPYING DESTINATION share/ddscan/licenses/gsl)
install(FILES vendor/json/LICENSE.MIT DESTINATION share/ddscan/licenses/json)
install(FILES README.md DATA.md LICENSE THIRD_PARTY_NOTICES.md DESTINATION share/ddscan)
