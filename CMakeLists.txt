# SPDX-License-Identifier: GPL-3.0-or-later
cmake_minimum_required(VERSION 3.16)
project(mathematical_benchmark LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON CACHE BOOL "Export compile_commands.json" FORCE)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(MB_BUILD_EXTERNAL_ADAPTERS "Build optional standalone adapter plugins under adapters/" OFF)
option(ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(ENABLE_OPTIMIZATION "Add -O2 optimization flags to project targets" ON)

if(ENABLE_SANITIZERS)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -g)
  add_link_options(-fsanitize=address,undefined)
endif()

find_package(Eigen3 REQUIRED NO_MODULE)
find_package(Threads REQUIRED)

# Separate object libraries per domain keep incremental rebuilds scoped to a
# single suite file and prevent unrelated heavy headers from being pulled in.
function(mb_add_suite_domain name)
  add_library(${name} OBJECT ${ARGN})
  target_include_directories(${name} PRIVATE include)
  target_link_libraries(${name} PRIVATE Eigen3::Eigen)
  target_compile_options(${name} PRIVATE $<$<BOOL:${ENABLE_OPTIMIZATION}>:-O2>)
endfunction()

mb_add_suite_domain(mb_suites_algebra
  suites/algebra/algebra_a1a4.cpp
  suites/algebra/algebra_a5a6.cpp
  suites/algebra/algebra_a7a8.cpp
  suites/algebra/algebra_ext.cpp
)
mb_add_suite_domain(mb_suites_ode
  suites/ode/ode_b1.cpp
  suites/ode/ode_b2.cpp
  suites/ode/ode_b3.cpp
  suites/ode/ode_b4.cpp
  suites/ode/ode_b5.cpp
  suites/ode/ode_b6.cpp
  suites/ode/ode_b7.cpp
  suites/ode/ode_ext.cpp
)
mb_add_suite_domain(mb_suites_geometry
  suites/geometry/geometry_c1c2.cpp
  suites/geometry/geometry_c3c4.cpp
  suites/geometry/geometry_c5c7.cpp
  suites/geometry/geometry_ext.cpp
)
mb_add_suite_domain(mb_suites_linear_algebra
  suites/linear_algebra/linear_algebra_d1d2.cpp
  suites/linear_algebra/linear_algebra_d3d4.cpp
  suites/linear_algebra/linear_algebra_d5d6.cpp
  suites/linear_algebra/linear_algebra_d7d8.cpp
  suites/linear_algebra/linear_algebra_ext.cpp
)

add_executable(mathematical_benchmark
  src/main.cpp
  src/runner.cpp
  src/report_stream.cpp
  src/executor.cpp
  src/test_metadata.cpp
  src/engine_loader.cpp
  src/subprocess_adapter.cpp
  src/answer_compare.cpp
  $<TARGET_OBJECTS:mb_suites_algebra>
  $<TARGET_OBJECTS:mb_suites_ode>
  $<TARGET_OBJECTS:mb_suites_geometry>
  $<TARGET_OBJECTS:mb_suites_linear_algebra>
)
target_include_directories(mathematical_benchmark PRIVATE include)
target_compile_options(mathematical_benchmark PRIVATE $<$<BOOL:${ENABLE_OPTIMIZATION}>:-O2>)
target_link_libraries(mathematical_benchmark PRIVATE
  Eigen3::Eigen
  Threads::Threads
  ${CMAKE_DL_LIBS}
  gsl gslcblas gmpxx gmp mpfr
)
if(MB_BUILD_EXTERNAL_ADAPTERS)
  file(GLOB _mb_adapter_dirs LIST_DIRECTORIES true "${CMAKE_CURRENT_SOURCE_DIR}/adapters/*")
  foreach(_mb_adapter_dir ${_mb_adapter_dirs})
    if(EXISTS "${_mb_adapter_dir}/CMakeLists.txt")
      get_filename_component(_mb_adapter_name "${_mb_adapter_dir}" NAME)
      add_subdirectory("${_mb_adapter_dir}" "${CMAKE_BINARY_DIR}/adapters/${_mb_adapter_name}")
    endif()
  endforeach()
endif()

enable_testing()

add_executable(unit_tests
  tests/unit_tests.cpp
  src/answer_compare.cpp
)
target_include_directories(unit_tests PRIVATE include)
target_compile_options(unit_tests PRIVATE $<$<BOOL:${ENABLE_OPTIMIZATION}>:-O2>)
target_link_libraries(unit_tests PRIVATE Eigen3::Eigen)
add_test(NAME unit_tests COMMAND unit_tests)

add_library(mock_engine_plugin MODULE
  tests/fixtures/mock_plugin.cpp
)
target_include_directories(mock_engine_plugin PRIVATE include)
target_compile_options(mock_engine_plugin PRIVATE $<$<BOOL:${ENABLE_OPTIMIZATION}>:-O2>)
set_target_properties(mock_engine_plugin PROPERTIES OUTPUT_NAME "mock_engine")

add_executable(pipeline_tests
  tests/pipeline_tests.cpp
  src/test_metadata.cpp
  src/runner.cpp
  src/report_stream.cpp
  src/engine_loader.cpp
  src/subprocess_adapter.cpp
  src/answer_compare.cpp
)
target_include_directories(pipeline_tests PRIVATE include)
target_compile_options(pipeline_tests PRIVATE $<$<BOOL:${ENABLE_OPTIMIZATION}>:-O2>)
target_link_libraries(pipeline_tests PRIVATE
  Eigen3::Eigen
  Threads::Threads
  ${CMAKE_DL_LIBS}
  gsl gslcblas gmpxx gmp mpfr
)
add_test(NAME pipeline_tests COMMAND pipeline_tests "$<TARGET_FILE:mock_engine_plugin>")
add_test(NAME exit_code_tests COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/exit_code_tests.sh"
         "$<TARGET_FILE:mathematical_benchmark>" "$<TARGET_FILE:mock_engine_plugin>")
