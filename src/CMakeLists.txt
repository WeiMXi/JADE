add_library(jade_common STATIC common/JUNODetectorPhysics.c++)
target_include_directories(jade_common PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/common")
target_link_libraries(jade_common PUBLIC ddscan_options GSL::gsl globeslib)

add_library(dd_engine INTERFACE)
target_include_directories(dd_engine INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(dd_engine INTERFACE ddscan_options GSL::gsl globeslib)

add_library(ddscan_core STATIC
    ddscan/JUNOExperimentSetup.c++
    ddscan/TAOChiSquare2026.c++
    ddscan/JointAnalysisInputs2026.c++
    ddscan/JointSourceFluxModel.c++
    ddscan/JointSpectrumChiSquare.c++)
target_include_directories(ddscan_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/ddscan")
target_link_libraries(ddscan_core PUBLIC jade_common dd_engine ddscan_json
    ROOT::Core ROOT::Matrix ROOT::Hist ROOT::RIO)

if(DDSCAN_GSL_PROVIDER STREQUAL "BUNDLED")
    set(ddscan_gsl_version "bundled-2.7")
else()
    set(ddscan_gsl_version "${GSL_VERSION}")
endif()
string(TOUPPER "${CMAKE_BUILD_TYPE}" ddscan_build_type_upper)
set(ddscan_mode_flags "${CMAKE_CXX_FLAGS_${ddscan_build_type_upper}}")
file(MAKE_DIRECTORY "${PROJECT_BINARY_DIR}/generated")
add_custom_target(ddscan_physics_fingerprint
    COMMAND ${CMAKE_COMMAND} "-DSOURCE=${PROJECT_SOURCE_DIR}"
        "-DOUTPUT=${PROJECT_BINARY_DIR}/generated/ddscan_physics_build.h++"
        "-DDEPENDENCIES=ROOT:${ROOT_VERSION}|GSL:${ddscan_gsl_version}|MPI:${MPI_CXX_VERSION}|compiler:${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}|flags:${CMAKE_CXX_FLAGS}|type:${CMAKE_BUILD_TYPE}|mode_flags:${ddscan_mode_flags}|sanitizers:${DDSCAN_ENABLE_SANITIZERS}|ipo:${CMAKE_INTERPROCEDURAL_OPTIMIZATION}"
        -P "${PROJECT_SOURCE_DIR}/cmake/PhysicsFingerprint.cmake"
    BYPRODUCTS "${PROJECT_BINARY_DIR}/generated/ddscan_physics_build.h++" VERBATIM)

add_executable(ddscan ddscan/DDScanMain.c++)
add_dependencies(ddscan ddscan_physics_fingerprint)
target_include_directories(ddscan PRIVATE "${PROJECT_BINARY_DIR}/generated")
target_compile_definitions(ddscan PRIVATE JADE_USE_MPI)
target_link_libraries(ddscan PRIVATE ddscan_core MPI::MPI_CXX ROOT::MathCore ROOT::Minuit2)

if(DDSCAN_BUILD_STANDARDOSC)
    add_subdirectory(standard_osc)
endif()
