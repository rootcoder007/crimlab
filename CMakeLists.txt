# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
#
# libcrimlab as a CMake project, for C and C++ programs that want to use the
# kernels without R — `find_package(crimlab)` and `pkg-config --libs crimlab`.
#
# The source rule is the same as cli/Makefile's and py/setup.py's: every .cpp
# in src/ that does not include R's headers, plus cli/jrun.cpp (the JSON entry
# point, clab_jrun()) and cli/web.cpp (the network client). Deriving the list
# here rather than writing it out means a new kernel joins all three builds at
# once.
#
# The R package builds none of this: it has its own src/Makevars and links
# clab_* with R attached. This project is the C ABI on its own.

cmake_minimum_required(VERSION 3.16)

# The version lives in DESCRIPTION, and src/ver.h must agree with it; the
# Makefile treats a disagreement as fatal, so this does too.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/DESCRIPTION" _desc REGEX "^Version:")
string(REGEX REPLACE "^Version:[ \t]*" "" CRIMLAB_VERSION "${_desc}")

project(crimlab VERSION ${CRIMLAB_VERSION} LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# -ffp-contract=off is not a style preference: a fused multiply-add rounds
# once where the source says twice, and the published results were computed
# without contraction on x86-64. Without it arm64, POWER and anything with FMA
# disagree with the recorded references in the last bits.
add_compile_options(-ffp-contract=off)

# --- the kernels -------------------------------------------------------------
file(GLOB _kernels "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
set(CRIMLAB_SOURCES)
foreach(_f IN LISTS _kernels)
  file(READ "${_f}" _body)
  if(NOT _body MATCHES "#include[ \t]*[<\"](R\\.h|Rinternals\\.h|Rmath\\.h|R_ext/|rchk\\.h)")
    list(APPEND CRIMLAB_SOURCES "${_f}")
  endif()
endforeach()
list(APPEND CRIMLAB_SOURCES
  "${CMAKE_CURRENT_SOURCE_DIR}/cli/jrun.cpp"
  "${CMAKE_CURRENT_SOURCE_DIR}/cli/web.cpp")

list(LENGTH CRIMLAB_SOURCES _n)
message(STATUS "libcrimlab ${CRIMLAB_VERSION}: ${_n} translation units")

# The loader and thread libraries, named after the objects so --as-needed
# keeps them: glibc before 2.34 has dlopen outside libc.
find_package(Threads REQUIRED)
set(CRIMLAB_OSLIBS Threads::Threads)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  list(APPEND CRIMLAB_OSLIBS ${CMAKE_DL_LIBS})
endif()

add_library(crimlab_objects OBJECT ${CRIMLAB_SOURCES})
target_include_directories(crimlab_objects PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>"
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/cli>"
  "$<INSTALL_INTERFACE:include/crimlab>")
target_compile_options(crimlab_objects PRIVATE -Wall -Wextra -pedantic)

# Shared and static from the same objects, as the Makefile does.
add_library(crimlab SHARED $<TARGET_OBJECTS:crimlab_objects>)
add_library(crimlab_static STATIC $<TARGET_OBJECTS:crimlab_objects>)
set_target_properties(crimlab_static PROPERTIES OUTPUT_NAME crimlab)

foreach(_t crimlab crimlab_static)
  target_link_libraries(${_t} PUBLIC ${CRIMLAB_OSLIBS})
  target_include_directories(${_t} PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>"
    "$<INSTALL_INTERFACE:include/crimlab>")
endforeach()

set_target_properties(crimlab PROPERTIES
  VERSION ${PROJECT_VERSION}
  SOVERSION 0)

# --- the command-line program ------------------------------------------------
add_executable(crimlab_cli "${CMAKE_CURRENT_SOURCE_DIR}/cli/main.cpp")
set_target_properties(crimlab_cli PROPERTIES OUTPUT_NAME crimlab)
target_link_libraries(crimlab_cli PRIVATE crimlab_static)
target_compile_definitions(crimlab_cli PRIVATE CLAB_VER="${PROJECT_VERSION}")

# --- install -----------------------------------------------------------------
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

install(TARGETS crimlab crimlab_static
        EXPORT crimlabTargets
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(TARGETS crimlab_cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# The header and the JSON entry point's own header, header-only consumers need
# both: crimlab.h is the kernels, jrun.h is clab_jrun().
install(FILES
          "${CMAKE_CURRENT_SOURCE_DIR}/src/crimlab.h"
          "${CMAKE_CURRENT_SOURCE_DIR}/cli/jrun.h"
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/crimlab)

install(EXPORT crimlabTargets
        FILE crimlabTargets.cmake
        NAMESPACE crimlab::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/crimlab)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/crimlabConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/crimlabConfig.cmake"
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/crimlab)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/crimlabConfigVersion.cmake"
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion)
install(FILES
          "${CMAKE_CURRENT_BINARY_DIR}/crimlabConfig.cmake"
          "${CMAKE_CURRENT_BINARY_DIR}/crimlabConfigVersion.cmake"
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/crimlab)

# pkg-config, for projects that do not use CMake
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/crimlab.pc.in"
               "${CMAKE_CURRENT_BINARY_DIR}/crimlab.pc" @ONLY)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/crimlab.pc"
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
