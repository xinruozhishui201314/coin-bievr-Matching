cmake_minimum_required(VERSION 3.16)
project(bievr_registration VERSION 1.0.0 LANGUAGES CXX)

# ------------------------------------------------------------------------------
# Options
# ------------------------------------------------------------------------------
option(BIEVR_BUILD_TESTS "Build the unit/integration tests" ON)
option(BIEVR_BUILD_BENCHMARK "Build the accuracy/robustness benchmark" ON)
option(BIEVR_BUILD_PCL "Build the pcl::BIEVRRegistration adapter" OFF)
option(BIEVR_WITH_OPENMP "Use OpenMP for the map build (optional)" OFF)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# ------------------------------------------------------------------------------
# Dependencies
# ------------------------------------------------------------------------------
# Eigen: prefer the config package, fall back to a plain include path (common
# when Eigen is used straight from its source tree, e.g. in ROS workspaces).
find_package(Eigen3 3.3 QUIET NO_MODULE)
if(NOT TARGET Eigen3::Eigen)
  find_path(EIGEN3_INCLUDE_DIR NAMES signature_of_eigen3_matrix_library
            HINTS ${EIGEN3_INCLUDE_DIRS} ${CMAKE_INSTALL_PREFIX}/include)
  if(NOT EIGEN3_INCLUDE_DIR)
    message(FATAL_ERROR "Eigen3 not found (set EIGEN3_INCLUDE_DIR or Eigen3_DIR)")
  endif()
  message(STATUS "Eigen3 (header only): ${EIGEN3_INCLUDE_DIR}")
  add_library(Eigen3::Eigen INTERFACE IMPORTED)
  set_target_properties(Eigen3::Eigen PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}")
endif()

# ------------------------------------------------------------------------------
# Core library (Eigen only)
# ------------------------------------------------------------------------------
add_library(bievr
  src/bievr_common.cpp
  src/bievr_voxel_map.cpp
  src/bievr_solver.cpp
  src/bievr_cylinder.cpp
  src/bievr_point_plane.cpp
  src/bievr_pipeline.cpp
  src/bievr_api.cpp
)
add_library(bievr::bievr ALIAS bievr)

target_include_directories(bievr PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>
)
target_link_libraries(bievr PUBLIC Eigen3::Eigen)
target_compile_features(bievr PUBLIC cxx_std_17)
if(BIEVR_WITH_OPENMP)
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(bievr PUBLIC OpenMP::OpenMP_CXX)
  endif()
endif()

# Warnings for the library itself (not for downstream users).
target_compile_options(bievr PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra -Wpedantic>
)

# ------------------------------------------------------------------------------
# Synthetic scene generator (test support, not installed)
# ------------------------------------------------------------------------------
add_library(bievr_test_scenes STATIC
  test/scenes/scene_generator.cpp
  test/scenes/scan_pair.cpp
)
target_include_directories(bievr_test_scenes PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${CMAKE_CURRENT_SOURCE_DIR}/test
)
target_link_libraries(bievr_test_scenes PUBLIC bievr)

# ------------------------------------------------------------------------------
# Tests / benchmark
# ------------------------------------------------------------------------------
if(BIEVR_BUILD_TESTS)
  enable_testing()
  # Reference-comparison dumper (see docs/COMPARISON.md): writes the clouds, the
# ground truth and the initial guesses of the benchmark cases to disk so that
# test/bench_vs_reference.py can run small_gicp / KISS-ICP on the same bytes.
add_executable(dump_pairs test/dump_pairs.cpp)
target_link_libraries(dump_pairs PRIVATE bievr_test_scenes)
target_include_directories(dump_pairs PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

add_executable(test_bievr test/test_bievr.cpp)
  target_link_libraries(test_bievr PRIVATE bievr_test_scenes)
  add_test(NAME bievr_unit_and_accuracy COMMAND test_bievr)
endif()

if(BIEVR_BUILD_BENCHMARK)
  add_executable(benchmark test/benchmark.cpp)
  target_link_libraries(benchmark PRIVATE bievr_test_scenes)
endif()

# ------------------------------------------------------------------------------
# PCL adapter (header only, needs PCL's registration module)
# ------------------------------------------------------------------------------
if(BIEVR_BUILD_PCL)
  find_package(PCL 1.10 REQUIRED COMPONENTS common registration)
  include_directories(${PCL_INCLUDE_DIRS})
  link_directories(${PCL_LIBRARY_DIRS})
  add_definitions(${PCL_DEFINITIONS})

  add_executable(pcl_adapter_smoke_test test/test_pcl_adapter.cpp)
  target_link_libraries(pcl_adapter_smoke_test PRIVATE bievr_test_scenes ${PCL_LIBRARIES})
  add_test(NAME pcl_adapter COMMAND pcl_adapter_smoke_test)
endif()

# ------------------------------------------------------------------------------
# Install
# ------------------------------------------------------------------------------
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

install(TARGETS bievr EXPORT bievrTargets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT bievrTargets
  FILE bievrTargets.cmake
  NAMESPACE bievr::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/bievr
)
write_basic_package_version_file(
  ${CMAKE_CURRENT_BINARY_DIR}/bievrConfigVersion.cmake
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
)
configure_package_config_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/cmake/bievrConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/bievrConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/bievr
)
install(FILES
  ${CMAKE_CURRENT_BINARY_DIR}/bievrConfig.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/bievrConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/bievr
)
