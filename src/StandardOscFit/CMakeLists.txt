# Independent native model: ROOT and MPI only (no DD/GLoBES/GSL linkage).
get_target_property(_root_core ROOT::Core IMPORTED_LOCATION)
if(NOT _root_core)
    get_target_property(_root_configs ROOT::Core IMPORTED_CONFIGURATIONS)
    foreach(_config IN LISTS _root_configs)
        get_target_property(_root_core ROOT::Core "IMPORTED_LOCATION_${_config}")
        if(_root_core)
            break()
        endif()
    endforeach()
endif()
if(NOT _root_core OR NOT EXISTS "${_root_core}")
    message(FATAL_ERROR "Cannot resolve the actual imported ROOT::Core library")
endif()
get_filename_component(STDOSC_ROOT_LIBDIR "${_root_core}" DIRECTORY)
get_filename_component(STDOSC_ROOT_PREFIX "${STDOSC_ROOT_LIBDIR}" DIRECTORY)
set(STDOSC_COMPILER_LIB "")
execute_process(COMMAND "${CMAKE_CXX_COMPILER}" -print-file-name=libstdc++.so.6
    OUTPUT_VARIABLE _stdlib OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET RESULT_VARIABLE _stdlib_status)
if(_stdlib_status EQUAL 0 AND IS_ABSOLUTE "${_stdlib}" AND EXISTS "${_stdlib}")
    get_filename_component(STDOSC_COMPILER_LIB "${_stdlib}" DIRECTORY)
endif()

# The matched model takes all calibration and data paths at runtime.
add_library(standardosc_matched_model STATIC MatchedNativeModel.c++)
target_compile_features(standardosc_matched_model PUBLIC cxx_std_23)
target_link_libraries(standardosc_matched_model PUBLIC ROOT::Core ROOT::RIO ROOT::Hist ROOT::Matrix ROOT::MathCore ROOT::Minuit2)
file(CONFIGURE OUTPUT MatchedBuildIdentity.h CONTENT [=[
#pragma once
inline constexpr auto matched_build_identity = R"ID(compiler=@CMAKE_CXX_COMPILER_ID@ @CMAKE_CXX_COMPILER_VERSION@
cmake_build_type=@CMAKE_BUILD_TYPE@
cmake_root_version=@ROOT_VERSION@
cmake_mpi_standard=@MPI_CXX_VERSION@
)ID";
]=] @ONLY)
target_include_directories(standardosc_matched_model PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}")
target_compile_definitions(standardosc_matched_model PUBLIC STDOSC_ROOT_LIBDIR="${STDOSC_ROOT_LIBDIR}")
set(_matched_targets standardosc_matched_model)
set(_matched_backends)
foreach(_mode ScanMPI Replay)
    set(_launcher StandardOscMatched${_mode})
    set(_backend ${_launcher}Backend)
    add_executable(${_backend} Matched${_mode}.c++)
    target_link_libraries(${_backend} PRIVATE standardosc_matched_model)
    if(_mode STREQUAL "ScanMPI")
        target_link_libraries(${_backend} PRIVATE MPI::MPI_CXX)
    endif()
    set_target_properties(${_backend} PROPERTIES OUTPUT_NAME ${_launcher}.native)
    add_executable(${_launcher} native_runtime.c++)
    target_compile_definitions(${_launcher} PRIVATE STDOSC_ROOT_LIBDIR="${STDOSC_ROOT_LIBDIR}"
        STDOSC_ROOT_PREFIX="${STDOSC_ROOT_PREFIX}" STDOSC_COMPILER_LIB="${STDOSC_COMPILER_LIB}"
        STDOSC_BACKEND_NAME="${_launcher}.native")
    add_dependencies(${_launcher} ${_backend})
    install(TARGETS ${_launcher} ${_backend} RUNTIME DESTINATION bin)
    list(APPEND _matched_targets ${_launcher} ${_backend})
    list(APPEND _matched_backends ${_backend})
endforeach()

# Only source-only unit checks; no external datasets or unavailable sources.
if(BUILD_TESTING)
    add_executable(StandardOscSolverNumericsTest solver_numerics_test.c++)
    list(APPEND _matched_targets StandardOscSolverNumericsTest)
    add_test(NAME StandardOscSolverNumerics COMMAND StandardOscSolverNumericsTest)
endif()
foreach(_target IN LISTS _matched_targets)
    target_compile_options(${_target} PRIVATE $<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,IntelLLVM>:-Wall;-Wextra;-Wpedantic>)
    if(DDSCAN_ENABLE_SANITIZERS)
        target_compile_options(${_target} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(${_target} PRIVATE -fsanitize=address,undefined)
    endif()
endforeach()
# Target-local DT_RPATH isolates ROOT without altering any DD target.
foreach(_target IN LISTS _matched_backends)
    if(UNIX AND NOT APPLE)
        target_link_options(${_target} PRIVATE "LINKER:--disable-new-dtags")
        set_target_properties(${_target} PROPERTIES BUILD_RPATH "${STDOSC_ROOT_LIBDIR}" INSTALL_RPATH "${STDOSC_ROOT_LIBDIR}")
    endif()
endforeach()
