#--------------------------------------------------------------
# CMakeLists.txt for DSPHChronoLib
# This file is part of the DSPHChronoLib project.
# (c) 2026 DSPHChronoLib Ivan Martinez Estevez
# SPDX-License-Identifier: LGPL
#--------------------------------------------------------------

cmake_minimum_required(VERSION 3.18)
project(DSPHChronoLib LANGUAGES CXX)

#--------------------------------------------------------------
# Options
#--------------------------------------------------------------

option(ENABLE_FEA "Enable the Finite Element Analysis module" ON)
# option(ENABLE_MULTICORE "Enable Chrono::Multicore backend" OFF) #Multicore is not implemeted yet, so default to OFF for now.

#--------------------------------------------------------------
# MSVC configuration
#--------------------------------------------------------------

if(MSVC)
  # Ensure all MSVC targets use the correct CRT automatically.
  # This selects:
  #   Release -> /MD
  #   Debug   -> /MDd
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL" CACHE STRING "" FORCE)

  # Export all symbols automatically for shared library.
  set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)

  # Enable RTTI.
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /GR")
endif()

#--------------------------------------------------------------
# Output directories
#--------------------------------------------------------------

set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_DEBUG   ${CMAKE_BINARY_DIR}/Debug)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_RELEASE ${CMAKE_BINARY_DIR}/Release)

#--------------------------------------------------------------
# Additional include directories
#--------------------------------------------------------------

set(ADDITIONAL_INCLUDE_DIRS "")

# Some Chrono installs export Chrono::Chrono_multicore even when only Chrono_core
# is requested. Its imported link interface references blaze::blaze during
# find_package(Chrono), before DSPHChronoLib decides what to link.
#
# With ENABLE_MULTICORE=OFF, Blaze is intentionally not searched. This empty
# imported target is only a CMake compatibility stub: it has no include path,
# no library, and is not linked by DSPHChronoLib.
if(NOT ENABLE_MULTICORE AND NOT TARGET blaze::blaze)
  add_library(blaze::blaze INTERFACE IMPORTED GLOBAL)
endif()

#--------------------------------------------------------------
# Blaze dependency for Chrono Multicore
#--------------------------------------------------------------
# Blaze is required only when ENABLE_MULTICORE=ON.
#
# Important:
# Chrono::Chrono_multicore contains blaze::blaze in its link interface.
# Therefore, when Multicore is enabled, the CMake target blaze::blaze must
# exist BEFORE calling find_package(Chrono ... OPTIONAL_COMPONENTS Multicore).
#
# find_path(BLAZE_DIR ...) alone is not enough.
# We must create the imported target blaze::blaze if Blaze does not provide it.
#--------------------------------------------------------------

if(ENABLE_MULTICORE)

  # Try first to find a proper Blaze CMake package.
  find_package(blaze CONFIG QUIET)

  # If Blaze was found as headers only, create the missing target manually.
  if(NOT TARGET blaze::blaze)

    set(BLAZE_DIR "" CACHE PATH "Path to the directory that contains blaze/Blaze.h")

    find_path(BLAZE_INCLUDE_DIR
      NAMES blaze/Blaze.h
      HINTS
        "${BLAZE_DIR}"
        "$ENV{BLAZE_ROOT}"
        "$ENV{BLAZE_DIR}"
      PATHS
        "${CMAKE_SOURCE_DIR}/libs/blaze"
        "${CMAKE_SOURCE_DIR}/../libs/blaze"
        "${CMAKE_SOURCE_DIR}/../../libs/blaze"
        "C:/Program Files/blaze/include"
        "C:/Program Files (x86)/blaze/include"
        "/usr/include"
        "/usr/local/include"
        "/opt/blaze/include"
      REQUIRED
    )

    add_library(blaze::blaze INTERFACE IMPORTED GLOBAL)

    set_target_properties(blaze::blaze PROPERTIES
      INTERFACE_INCLUDE_DIRECTORIES "${BLAZE_INCLUDE_DIR}"
    )

    message(STATUS "Created imported target blaze::blaze using ${BLAZE_INCLUDE_DIR}")

  else()

    message(STATUS "Found target blaze::blaze")

  endif()

  if(BLAZE_INCLUDE_DIR)
    list(APPEND ADDITIONAL_INCLUDE_DIRS ${BLAZE_INCLUDE_DIR})
  endif()

endif()

#--------------------------------------------------------------
# Find Chrono and optional modules
#--------------------------------------------------------------
# Chrono is always required.
#
# If ENABLE_MULTICORE=ON, Blaze has already been prepared above, so importing
# Chrono::Chrono_multicore will not fail because of missing blaze::blaze.
#--------------------------------------------------------------

if(ENABLE_MULTICORE)
  find_package(Chrono CONFIG REQUIRED OPTIONAL_COMPONENTS Multicore)
else()
  find_package(Chrono CONFIG REQUIRED)
endif()

if(NOT Chrono_FOUND)
  message(FATAL_ERROR "Chrono library not found. Please install Chrono or set CMAKE_PREFIX_PATH.")
endif()

#--------------------------------------------------------------
# Enable optional modules: FEA and Multicore
#--------------------------------------------------------------

if(NOT ENABLE_FEA)
  add_compile_definitions(DISABLE_CHRONO_FEA)
else()
  message(STATUS "Using Finite Element Analysis module")
endif()

if(ENABLE_MULTICORE)

  # Some Chrono builds can provide Chrono_multicore.lib/.dll without exporting the
  # Multicore component in chrono-config.cmake. Recover that target from the build
  # tree so DSPHChronoLib can still use the generated Multicore binaries.
  if(NOT TARGET Chrono::Chrono_multicore)

    get_filename_component(CHRONO_BUILD_ROOT "${CHRONO_DATA_DIR}/../.." ABSOLUTE)

    find_library(CHRONO_MULTICORE_IMPORT_LIB
      NAMES Chrono_multicore
      PATHS
        "${CHRONO_BUILD_ROOT}/lib/Release"
        "${CHRONO_BUILD_ROOT}/lib"
      NO_DEFAULT_PATH
    )

    find_file(CHRONO_MULTICORE_RUNTIME_DLL
      NAMES Chrono_multicore.dll
      PATHS
        "${CHRONO_BUILD_ROOT}/bin/Release"
        "${CHRONO_BUILD_ROOT}/bin"
      NO_DEFAULT_PATH
    )

    if(CHRONO_MULTICORE_IMPORT_LIB)

      add_library(Chrono::Chrono_multicore SHARED IMPORTED GLOBAL)

      set_target_properties(Chrono::Chrono_multicore PROPERTIES
        IMPORTED_IMPLIB_RELEASE "${CHRONO_MULTICORE_IMPORT_LIB}"
        IMPORTED_LOCATION_RELEASE "${CHRONO_MULTICORE_RUNTIME_DLL}"
        IMPORTED_CONFIGURATIONS RELEASE
        INTERFACE_LINK_LIBRARIES "blaze::blaze"
      )

      message(STATUS "==== Chrono Multicore import target recovered from ${CHRONO_BUILD_ROOT} ====")

    endif()

  endif()

  if(TARGET Chrono::Chrono_multicore)

    message(STATUS "==== Chrono Multicore module enabled ====")

  else()

    message(FATAL_ERROR "ENABLE_MULTICORE=ON but Chrono_multicore was not found.")

  endif()

else()

  add_compile_definitions(DISABLE_CHRONO_MULTICORE)

endif()

#--------------------------------------------------------------
# GPU support
#--------------------------------------------------------------
# GPU is not implemented yet.
#
# There is intentionally:
#   - no ENABLE_GPU option
#   - no DsChronoGpu.cpp source
#   - no Chrono::Chrono_gpu link
#   - no GPU DLL copy
#
# Keep this definition so the C++ code excludes GPU-specific sections.
#--------------------------------------------------------------

add_compile_definitions(DISABLE_CHRONO_GPU)

#--------------------------------------------------------------
# Source files list
#--------------------------------------------------------------

set(SRCS
  DSPHChronoLib.cpp DSPHChronoLib.h
  DsChronoCpu.cpp
  JChronoData.cpp JChronoData.h
  FeaBeamsUndef.h
  Functions.cpp Functions.h
  FunDSPHChrono.cpp FunDSPHChrono.h
  TypesDef.h RunExceptionDef.h
)

if(ENABLE_FEA)
  list(APPEND SRCS FeaBeams.cpp FeaBeams.h)
endif()

#--------------------------------------------------------------
# Create shared library target: DLL + import lib
#--------------------------------------------------------------

add_library(dsphchrono SHARED ${SRCS})

target_include_directories(dsphchrono PRIVATE ${ADDITIONAL_INCLUDE_DIRS})

target_link_libraries(dsphchrono PRIVATE Chrono::Chrono_core)

if(ENABLE_MULTICORE)
  target_link_libraries(dsphchrono PRIVATE Chrono::Chrono_multicore blaze::blaze)
else()
  target_compile_definitions(dsphchrono PRIVATE DISABLE_CHRONO_MULTICORE)
endif()

target_compile_definitions(dsphchrono PRIVATE
  CHRONO_DATA_DIR="${CHRONO_DATA_DIR}"
  DISABLE_CHRONO_GPU
)

set_target_properties(dsphchrono PROPERTIES
  CXX_STANDARD 14
  CXX_STANDARD_REQUIRED ON
  OUTPUT_NAME "dsphchrono"
)

#--------------------------------------------------------------
# Copy Chrono DLL dependencies next to your DLL on Windows
#--------------------------------------------------------------

if(WIN32)

  add_custom_command(TARGET dsphchrono POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
      "$<TARGET_FILE:Chrono::Chrono_core>"
      $<TARGET_FILE_DIR:dsphchrono>
    COMMENT "Copying Chrono DLL dependencies"
  )

  if(ENABLE_MULTICORE)

    add_custom_command(TARGET dsphchrono POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "$<TARGET_FILE:Chrono::Chrono_multicore>"
        $<TARGET_FILE_DIR:dsphchrono>
      COMMENT "Copying Chrono Multicore DLL dependency"
    )

  endif()

endif()
