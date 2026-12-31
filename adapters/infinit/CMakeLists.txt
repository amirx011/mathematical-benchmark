# SPDX-License-Identifier: GPL-3.0-or-later
# Optional standalone Infinit adapter plugin.
#
# This directory is only added when the top-level build is configured with
# -DMB_BUILD_EXTERNAL_ADAPTERS=ON. It builds a plugin shared library for
# --engine-lib and is never linked into the main mathematical_benchmark binary.

set(INFINIT_CORE_DIR "${INFINIT_CORE_DIR}"
    CACHE PATH "Path to the external Infinit core build tree")
if(NOT INFINIT_CORE_DIR)
  get_filename_component(_mb_default_core
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../infinit/core" ABSOLUTE)
  set(INFINIT_CORE_DIR "${_mb_default_core}")
endif()

set(_mb_infinit_include "${INFINIT_CORE_DIR}/include")
set(_mb_infinit_libdir "${INFINIT_CORE_DIR}/build/lib")
find_library(INFINIT_CORE_LIBRARY
  NAMES odecore
  PATHS "${_mb_infinit_libdir}"
  NO_DEFAULT_PATH)

if(NOT EXISTS "${_mb_infinit_include}/odecore.h" OR NOT INFINIT_CORE_LIBRARY)
  message(FATAL_ERROR
    "Infinit adapter requested (MB_BUILD_EXTERNAL_ADAPTERS=ON) but the core "
    "was not found. Set INFINIT_CORE_DIR to a built Infinit core tree.")
endif()

find_package(Threads REQUIRED)

add_library(mb_adapter_infinit MODULE
  infinit_adapter.cpp
  infinit_request.cpp
  infinit_extract.cpp
  infinit_normalize.cpp
  infinit_runtime.cpp
  plugin.cpp
)
target_include_directories(mb_adapter_infinit PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}"
  "${CMAKE_SOURCE_DIR}/include"
  "${_mb_infinit_include}"
)
target_compile_options(mb_adapter_infinit PRIVATE
  $<$<BOOL:${ENABLE_OPTIMIZATION}>:-O2>
)
target_link_libraries(mb_adapter_infinit PRIVATE
  Threads::Threads
  ${CMAKE_DL_LIBS}
  "${INFINIT_CORE_LIBRARY}"
)
target_link_options(mb_adapter_infinit PRIVATE
  "-Wl,-rpath,${_mb_infinit_libdir}"
)
set_target_properties(mb_adapter_infinit PROPERTIES
  PREFIX ""
  OUTPUT_NAME "mb_adapter_infinit"
)
