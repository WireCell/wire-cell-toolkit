# Wire-Cell Toolkit - modern CMake build (parallel to the waf/./wcb build).
#
# This is an additive, parallel build system.  It does not replace and must not
# require changes to the waf build (wscript, */wscript_build, waft/*).  Build it
# out-of-tree, e.g.:
#
#     cmake -S . -B build-cmake [-DWITH_<DEP>=...] [-DWCT_WITH_TESTS=ON]
#     cmake --build build-cmake -j
#     ctest --test-dir build-cmake
#     cmake --install build-cmake --prefix /path/to/install
#
# This file (epic wct-ike, task wct-ike.1) provides the project bootstrap:
# version/build-mode detection, the C++ standard, global compile flags, and the
# user-facing options.  Dependency discovery (wct-ike.2), BuildConfig.h
# (wct-ike.3), the wct_package() helper (wct-ike.4), the per-package
# subdirectories (wct-ike.5) and the rest are layered on top by later tasks and
# are intentionally not yet wired in here.

cmake_minimum_required(VERSION 3.16)

list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# ---------------------------------------------------------------------------
# Version and build mode (must run before project()).
# ---------------------------------------------------------------------------
# WCT_BUILD_MODE forces development/release; empty = auto-detect (see module).
set(WCT_BUILD_MODE "" CACHE STRING
    "Force build mode: 'development', 'release', or '' to auto-detect from git")
set_property(CACHE WCT_BUILD_MODE PROPERTY STRINGS "" "development" "release")

include(WCTVersion)

# Project (and thus the exported package) is named "WireCell" so consumers use
# find_package(WireCell) -- the name already used by downstream siblings and the
# WireCell:: target namespace.  (The distribution/tarball is "wire-cell-toolkit".)
project(WireCell
        VERSION ${WCT_VERSION_TRIPLET}
        LANGUAGES CXX)

# ---------------------------------------------------------------------------
# User-facing options (scalar build settings; per-dependency WITH_<DEP>
# options are defined by the dependency module in wct-ike.2).
# ---------------------------------------------------------------------------
# C++ standard is controlled with the native CMAKE_CXX_STANDARD (e.g.
# -DCMAKE_CXX_STANDARD=23); it defaults to 17 below when the user leaves it
# unset.  (No bespoke WCT_CXX_STANDARD variable -- see the C++ standard section.)

option(WCT_SPDLOG_STATIC
       "spdlog is compiled as a library (defines SPDLOG_COMPILED_LIB); mirrors --with-spdlog-static" ON)

# Minimum compiled-in log level for SPDLOG_<LEVEL>() macros; baked into
# BuildConfig.h by wct-ike.3 as SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_<UPPER>.
set(WCT_SPDLOG_ACTIVE_LEVEL "trace" CACHE STRING
    "Compiled minimum spdlog level (mirrors --with-spdlog-active-level)")
set_property(CACHE WCT_SPDLOG_ACTIVE_LEVEL PROPERTY STRINGS
             trace debug info warn error critical off)

# Tests are off by default (mirrors waf's --tests opt-in); wired up in wct-ike.9.
option(WCT_WITH_TESTS "Build and register the test suite (mirrors --tests)" OFF)

# The experimental WireCellSpng package only builds against a recent libtorch
# (where c10::optional is std::optional, ~torch 2.4+); it does not compile with
# older libtorch.  Off by default; opt in with -DWCT_WITH_SPNG=ON (mirrors
# --with-spng=yes in waf).  See https://github.com/WireCell/wire-cell-toolkit/issues/496
option(WCT_WITH_SPNG "Build the experimental WireCellSpng package (needs recent libtorch)" OFF)

option(WCT_WITH_NVTX
  "Enable NVTX annotations and link nvToolsExt when available" OFF)

# Comma-separated experiment names whose pgrapher/experiment configs to install
# ("all" for every experiment); mirrors --install-config.  Empty installs only
# the common/ui jsonnet.
set(WCT_INSTALL_CONFIG "" CACHE STRING
    "Experiment configs to install (comma list or 'all'); mirrors --install-config")

# ---------------------------------------------------------------------------
# C++ standard.
# ---------------------------------------------------------------------------
# Honor a user-supplied CMAKE_CXX_STANDARD (e.g. -DCMAKE_CXX_STANDARD=23);
# default to C++17 when unset.  Must run before any target is created.
if(NOT CMAKE_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD 17)
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)          # -std=c++NN, not -std=gnu++NN (matches waf)

# Shared libraries need PIC; spdlog static use likewise (see wcb.py note).
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Helpful for editors/linters; replaces waft/clang_compilation_database.py.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Collect all shared libraries into one build-tree directory so the build-rpath
# of executables (and the LD_LIBRARY_PATH of script tests, wct-ike.9) is simple.
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")

# Default to an optimized-with-symbols build, matching waf's --build-debug
# default of "-O2 -ggdb3", while still allowing -DCMAKE_BUILD_TYPE=... override.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE "RelWithDebInfo" CACHE STRING
      "Build type (default RelWithDebInfo ~ waf -O2 -ggdb3)" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
               Debug Release RelWithDebInfo MinSizeRel)
endif()

# ---------------------------------------------------------------------------
# Install layout.
# ---------------------------------------------------------------------------
# WCT installs libraries under lib/, never lib64/ (issue #337), unless the user
# explicitly asked for something else on the command line.  Capture whether the
# user pre-set CMAKE_INSTALL_LIBDIR before GNUInstallDirs computes its default.
if(DEFINED CMAKE_INSTALL_LIBDIR)
  set(_wct_user_libdir TRUE)
else()
  set(_wct_user_libdir FALSE)
endif()
include(GNUInstallDirs)
if(NOT _wct_user_libdir AND CMAKE_INSTALL_LIBDIR STREQUAL "lib64")
  set(CMAKE_INSTALL_LIBDIR "lib" CACHE PATH "Object code libraries (lib)" FORCE)
endif()

# ---------------------------------------------------------------------------
# Global compile flags (mirrors wscript build()/configure() and wcb.py).
# ---------------------------------------------------------------------------
# Always-on warnings.
add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-Wall> $<$<COMPILE_LANGUAGE:CXX>:-Wpedantic>)

# Eigen expectations carried by the waf build.
add_compile_definitions(EIGEN_HAS_CXX11 EIGEN_FFTW_DEFAULT=1)

if(WCT_SPDLOG_STATIC)
  add_compile_definitions(SPDLOG_COMPILED_LIB=1)
endif()

# Release builds are strict (mirrors the strict_flags in waft/wcb.py); a
# development checkout instead quells warnings selectively via #pragma.
if(NOT WCT_IS_DEVELOPMENT)
  add_compile_options(
    $<$<COMPILE_LANGUAGE:CXX>:-Werror>
    $<$<COMPILE_LANGUAGE:CXX>:-Werror=return-type>
    $<$<COMPILE_LANGUAGE:CXX>:-pedantic>
    $<$<COMPILE_LANGUAGE:CXX>:-Wno-unused-local-typedefs>)
endif()

# Directory holding generated headers (BuildConfig.h lands in
# ${WCT_GENERATED_INCLUDE_DIR}/WireCellUtil/ in wct-ike.3); exposed here so
# later tasks can add it to the include search path.
set(WCT_GENERATED_INCLUDE_DIR "${CMAKE_BINARY_DIR}/generated-include"
    CACHE INTERNAL "Root of build-time generated headers")

# ---------------------------------------------------------------------------
# External dependency discovery (wct-ike.2): creates WCT::<TOKEN> interface
# targets and WCT_HAVE_<TOKEN> flags consumed by later tasks.
# ---------------------------------------------------------------------------
include(WCTDependencies)

# Enable the CUDA language when CUDA is in use, so packages with src/*.cu
# (e.g. WireCellCuda) compile (wct-ike.8).  enable_language() must run at
# directory scope, not inside wct_package().
if(WCT_HAVE_CUDA)
  if(NOT CMAKE_CUDA_COMPILER AND CUDAToolkit_NVCC_EXECUTABLE)
    set(CMAKE_CUDA_COMPILER "${CUDAToolkit_NVCC_EXECUTABLE}")
  endif()
  enable_language(CUDA)
endif()

# ---------------------------------------------------------------------------
# Generated WireCellUtil/BuildConfig.h (wct-ike.3).
# ---------------------------------------------------------------------------
include(WCTBuildConfig)

# ---------------------------------------------------------------------------
# Per-package builds via wct_package() (wct-ike.4); the package list and
# optional-dependency gating are completed in wct-ike.5 / wct-ike.6.
# ---------------------------------------------------------------------------
include(WCTPackage)
include(WCTMiniz)      # isolate vendored miniz (hidden static) so it never
                       # collides with libtorch's own bundled miniz
include(WCTRootDict)   # wct-ike.7: provides the wct_package_root_dict() hook
if(WCT_WITH_TESTS)
  include(WCTTests)    # wct-ike.9: provides wct_register_tests(); enables CTest
  include(WCTTestData) # wct-ike.10: test-data download/unpack targets + fixture
endif()

# Package subdirectories.  CMake resolves inter-target links at generate time,
# so listing order is not significant; it is kept dependency-ordered for
# readability.  (wct-ike.5 fills in the remaining packages; wct-ike.6 adds the
# optional-dependency gating that conditions the optional ones.)
# Core, always-on packages (their externals are all mandatory).
set(WCT_PACKAGES util iface aux gen sigproc sig img pgraph sio quickhull mcs)
# pyutil is Python-gated but is also a build dependency of clus when Python is
# present, so it is placed here (before clus) when enabled.
if(WCT_HAVE_PYTHON)
  list(APPEND WCT_PACKAGES pyutil)
endif()
list(APPEND WCT_PACKAGES clus match flash apps test cfg docs)

# Optional packages, each gated on the WCT_HAVE_<DEP> flags discovered by
# WCTDependencies.  This mirrors the per-package removal table in waft/wcb.py:
#   root->ROOTSYS, tbb->TBB+FFTWTHREADS, hio->HDF5, pytorch->LIBTORCH,
#   spng->LIBTORCH, zio->ZMQ+CZMQ+ZYRE+ZIO, triton->GRPC+PROTOBUF+TRITON,
#   cuda->CUDA.
# (pyutil->PYTHON is handled above because clus depends on it.)
set(WCT_OPTIONAL_PACKAGES
    "tbb=TBB,FFTWTHREADS"
    "hio=HDF5"
    "zio=ZMQ,CZMQ,ZYRE,ZIO"
    "triton=GRPC,PROTOBUF,TRITON"
    "pytorch=LIBTORCH"
    "root=ROOTSYS"
    "cuda=CUDA")
foreach(_entry IN LISTS WCT_OPTIONAL_PACKAGES)
  string(REPLACE "=" ";" _pp "${_entry}")
  list(GET _pp 0 _pkg)
  list(GET _pp 1 _deps)
  string(REPLACE "," ";" _deps "${_deps}")
  set(_ok TRUE)
  set(_miss "")
  foreach(_d IN LISTS _deps)
    if(NOT WCT_HAVE_${_d})
      set(_ok FALSE)
      list(APPEND _miss ${_d})
    endif()
  endforeach()
  if(_ok)
    list(APPEND WCT_PACKAGES ${_pkg})
  else()
    message(STATUS "WCT package '${_pkg}' disabled (missing dependency: ${_miss})")
  endif()
endforeach()

# spng is experimental and off by default (opt in with -DWCT_WITH_SPNG=ON); it
# only builds against a recent libtorch.  See issue #496.
if(WCT_WITH_SPNG)
  if(WCT_HAVE_LIBTORCH)
    list(APPEND WCT_PACKAGES spng)
  else()
    message(STATUS "WCT package 'spng' requested (WCT_WITH_SPNG) but LIBTORCH not available")
  endif()
endif()

# Pre-release packages are built only in development checkouts, never in a
# release build (mirrors pre_release_packages in waft/wcb.py).
set(WCT_PRERELEASE_PACKAGES patrec)
if(NOT WCT_IS_DEVELOPMENT)
  foreach(_pr IN LISTS WCT_PRERELEASE_PACKAGES)
    if(_pr IN_LIST WCT_PACKAGES)
      list(REMOVE_ITEM WCT_PACKAGES ${_pr})
      message(STATUS "WCT package '${_pr}' excluded from release build")
    endif()
  endforeach()
endif()

message(STATUS "WCT packages configured: ${WCT_PACKAGES}")
foreach(_pkg IN LISTS WCT_PACKAGES)
  add_subdirectory(${_pkg})
endforeach()

# Aggregate every package's doctest objects into the single `wcdoctest` binary.
if(WCT_WITH_TESTS AND COMMAND wct_finalize_doctest)
  wct_finalize_doctest()
endif()

# ---------------------------------------------------------------------------
# Install/export: pkg-config .pc, native install(EXPORT) target file, and the
# WireCellConfig package config for downstream find_package (wct-ike.11).
# ---------------------------------------------------------------------------
include(WCTExport)
wct_install_exports()

# ---------------------------------------------------------------------------
# Configuration summary.
# ---------------------------------------------------------------------------
if(WCT_IS_DEVELOPMENT)
  set(_wct_mode "development (relaxed warnings)")
else()
  set(_wct_mode "release (strict warnings)")
endif()
message(STATUS "Wire-Cell Toolkit ${WCT_VERSION} [triplet ${WCT_VERSION_TRIPLET}]")
message(STATUS "  build mode      : ${_wct_mode}")
message(STATUS "  C++ standard    : c++${CMAKE_CXX_STANDARD}")
message(STATUS "  build type      : ${CMAKE_BUILD_TYPE}")
message(STATUS "  install prefix  : ${CMAKE_INSTALL_PREFIX}")
message(STATUS "  libdir          : ${CMAKE_INSTALL_LIBDIR}")
message(STATUS "  spdlog level    : ${WCT_SPDLOG_ACTIVE_LEVEL} (static=${WCT_SPDLOG_STATIC})")
message(STATUS "  tests           : ${WCT_WITH_TESTS}")