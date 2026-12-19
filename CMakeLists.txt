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
