#--------------------------------------------------------------
# CMakeLists.txt for DSPHChronoLib
# This file is part of the DSPHChronoLib project.
# (c) 2025 DSPHChronoLib Ivan Martinez-Estevez
# SPDX-License-Identifier: LGPL
#--------------------------------------------------------------

cmake_minimum_required(VERSION 3.18)
project(DSPHChronoLib LANGUAGES CXX)

if(MSVC)
  # Ensure all MSVC targets use the correct CRT automatically
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL" CACHE STRING "" FORCE)

  # Export all symbols automatically for shared library
  set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
endif()

#--------------------------------------------------------------
# Find Chrono and optional modules
#--------------------------------------------------------------
find_package(Chrono CONFIG REQUIRED)

if(NOT Chrono_FOUND)
  message(FATAL_ERROR "Chrono library not found. Please install Chrono or set CMAKE_PREFIX_PATH.")
endif()

set(ADDITIONAL_INCLUDE_DIRS "")

#--------------------------------------------------------------
# Enable optional modules (FEA, Multicore, GPU)
#--------------------------------------------------------------

option(ENABLE_FEA "Enable the Finite Element Analysis module" ON)
if(NOT ENABLE_FEA)
  add_compile_definitions(DISABLE_CHRONO_FEA)
else()
  message(STATUS "Using Finite Element Analysis module")
endif()

# Multicore module detection
set(ENABLE_MULTICORE OFF) # default off, enable if Chrono_multicore is available
if(TARGET Chrono::Chrono_multicore)
  message(STATUS "==== Chrono Multicore module detected ====")
  find_path(BLAZE_DIR blaze/Blaze.h PATHS
    "${CMAKE_SOURCE_DIR}/libs/blaze"
    "/usr/include"
    "/usr/local/include"
    REQUIRED)
  list(APPEND ADDITIONAL_INCLUDE_DIRS ${BLAZE_DIR})
else()
  set(ENABLE_MULTICORE OFF)
  add_compile_definitions(DISABLE_CHRONO_OMP)
endif()

# GPU module option
set(ENABLE_GPU OFF) # default off
if(NOT ENABLE_GPU)
  add_compile_definitions(DISABLE_CHRONO_GPU)
else()
  message(STATUS "Using GPU module")
endif()

#--------------------------------------------------------------
# Source files list
#--------------------------------------------------------------
set(SRCS
  DSPHChronoLib.cpp DSPHChronoLib.h 
  DsChronoCpuSingle.cpp 
  JChronoData.cpp JChronoData.h
  FeaBeamsUndef.h
  Functions.cpp Functions.h
  FunDSPHChrono.cpp FunDSPHChrono.h
  TypesDef.h RunExceptionDef.h
)

if(ENABLE_FEA)
  list(APPEND SRCS FeaBeams.cpp FeaBeams.h)
endif()
if(ENABLE_MULTICORE)
  list(APPEND SRCS DsChronoCpuMulti.cpp)
endif()
if(ENABLE_GPU)
  list(APPEND SRCS DsChronoGpu.cpp)
endif()

#--------------------------------------------------------------
# Create shared library target (DLL + import lib)
#--------------------------------------------------------------
add_library(dsphchrono SHARED ${SRCS})

target_include_directories(dsphchrono PRIVATE ${ADDITIONAL_INCLUDE_DIRS})
target_link_libraries(dsphchrono PRIVATE Chrono::Chrono_core)
target_compile_definitions(dsphchrono PRIVATE CHRONO_DATA_DIR="${CHRONO_DATA_DIR}")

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
endif()

#--------------------------------------------------------------
# Force static runtime (/MT) for your DLL build only to avoid CRT conflicts
# Keep Chrono using /MD as usual
#--------------------------------------------------------------
if(MSVC)
  if(CMAKE_BUILD_TYPE STREQUAL "Release")
    foreach(FLAG_VAR
        CMAKE_CXX_FLAGS
        CMAKE_CXX_FLAGS_DEBUG
        CMAKE_CXX_FLAGS_RELEASE
        CMAKE_CXX_FLAGS_MINSIZEREL
        CMAKE_CXX_FLAGS_RELWITHDEBINFO)
        if(${FLAG_VAR} MATCHES "/MD")
          string(REGEX REPLACE "/MD" "/MT" ${FLAG_VAR} "${${FLAG_VAR}}")
        endif()
    endforeach()
  elseif(CMAKE_BUILD_TYPE STREQUAL "Debug")
      foreach(FLAG_VAR
        CMAKE_CXX_FLAGS
        CMAKE_CXX_FLAGS_DEBUG
        CMAKE_CXX_FLAGS_RELEASE
        CMAKE_CXX_FLAGS_MINSIZEREL
        CMAKE_CXX_FLAGS_RELWITHDEBINFO)
        if(${FLAG_VAR} MATCHES "/MDd")
          string(REGEX REPLACE "/MDd" "/MTd" ${FLAG_VAR} "${${FLAG_VAR}}")
        endif()
    endforeach()
  endif()
endif()

# In your top-level CMakeLists.txt
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_DEBUG   ${CMAKE_BINARY_DIR}/lib/Debug)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_RELEASE ${CMAKE_BINARY_DIR}/lib/Release)

# And explicitly set the same runtime:
if(MSVC)
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /GR")
endif()