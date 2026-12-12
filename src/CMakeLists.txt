add_library(jade_common STATIC common/JUNODetectorPhysics.c++)
target_include_directories(jade_common PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/common")
target_link_libraries(jade_common PUBLIC ddscan_options GSL::gsl globeslib)
add_library(ledlib STATIC ledlib/IO/IO.c++)
target_include_directories(ledlib PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(ledlib PUBLIC ddscan_options GSL::gsl globeslib)
set(juno JUNO_2511/StrandardOSC)
add_library(jade_juno_2511 STATIC ${juno}/JUNOBackground.c++ ${juno}/JUNOChiSquare.c++
    ${juno}/TAOChiSquare2026.c++ ${juno}/TAOJointAnalysis.c++ ${juno}/JUNOSmearMatrix.c++)
target_include_directories(jade_juno_2511 PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/${juno}")
target_link_libraries(jade_juno_2511 PUBLIC jade_common ddscan_json ROOT::Hist ROOT::RIO ROOT::Matrix)
set(june JUNO@2026/JUNE)
set(joint ${june}/DDOSC2)
add_library(june_setup STATIC ${june}/JUNOJuneSetup.c++)
target_include_directories(june_setup PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/${june}")
target_link_libraries(june_setup PUBLIC jade_juno_2511 ledlib)
add_library(june_joint_analysis STATIC ${joint}/JointAnalysisInputs2026.c++
    ${joint}/JointSourceFluxModel.c++ ${joint}/JointSpectrumChiSquare.c++)
target_include_directories(june_joint_analysis PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/${joint}")
target_link_libraries(june_joint_analysis PUBLIC jade_juno_2511 ledlib ROOT::Core ROOT::Matrix ROOT::Hist ROOT::RIO)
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
add_executable(JUNE_DDOSC2_JointOscSysPullScan ${joint}/JUNE_DDOSC2_JointOscSysPullScan.c++)
add_dependencies(JUNE_DDOSC2_JointOscSysPullScan ddscan_physics_fingerprint)
target_include_directories(JUNE_DDOSC2_JointOscSysPullScan PRIVATE "${PROJECT_BINARY_DIR}/generated")
target_compile_definitions(JUNE_DDOSC2_JointOscSysPullScan PRIVATE JADE_USE_MPI)
target_link_libraries(JUNE_DDOSC2_JointOscSysPullScan PRIVATE june_joint_analysis june_setup
    MPI::MPI_CXX ROOT::MathCore ROOT::Minuit2)
