# LCA-FEA-Lab -- top-level build.
#
# Minimal, from-scratch C++17 CMake/CTest skeleton:
#   - lca_fea_core : static library (src/version.cpp today; Phase 1's
#                    kinematics.hpp / constitutive.hpp are header-only and
#                    ride along as part of this target's public interface)
#   - lca_fea_tests: one test executable linking doctest + lca_fea_core
#
# No FetchContent, ExternalProject, find_package(), or ANY network access:
# Eigen and doctest are vendored, header-only, under external/. This file
# never reaches outside the repository.

cmake_minimum_required(VERSION 3.16)
project(LCA_FEA_Lab LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# --- vendored dependency sanity check -------------------------------------
# Fail fast and clearly, rather than with a confusing "file not found" deep
# in a compiler error, if someone configures this without the vendored
# headers present (e.g. a fresh clone that dropped external/ via a shallow
# archive download). Nothing here downloads anything.
if(NOT EXISTS "${CMAKE_SOURCE_DIR}/external/eigen/Eigen/Dense")
  message(FATAL_ERROR
    "external/eigen (vendored Eigen headers) not found. This project does "
    "not fetch dependencies from the network; vendor Eigen under "
    "external/eigen/ and re-run cmake.")
endif()
if(NOT EXISTS "${CMAKE_SOURCE_DIR}/external/doctest/doctest.h")
  message(FATAL_ERROR
    "external/doctest/doctest.h (vendored doctest header) not found. This "
    "project does not fetch dependencies from the network; vendor "
    "doctest.h under external/doctest/ and re-run cmake.")
endif()

# --- core static library ---------------------------------------------------
add_library(lca_fea_core STATIC
  src/version.cpp
)

target_include_directories(lca_fea_core PUBLIC
  ${CMAKE_SOURCE_DIR}/src
)

target_include_directories(lca_fea_core SYSTEM PUBLIC
  ${CMAKE_SOURCE_DIR}/external/eigen
)

target_compile_options(lca_fea_core PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra>
)

# --- test executable ---------------------------------------------------------
enable_testing()

add_executable(lca_fea_tests
  tests/doctest_main.cpp
  tests/test_version.cpp
  tests/test_kinematics.cpp
  tests/test_material_point.cpp
  tests/test_elements.cpp
)

target_include_directories(lca_fea_tests SYSTEM PRIVATE
  ${CMAKE_SOURCE_DIR}/external/doctest
)

target_link_libraries(lca_fea_tests PRIVATE lca_fea_core)

target_compile_options(lca_fea_tests PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra>
)

add_test(NAME lca_fea_unit_tests COMMAND lca_fea_tests)
