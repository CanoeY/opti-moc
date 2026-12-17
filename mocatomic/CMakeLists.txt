cmake_minimum_required(VERSION 3.10 FATAL_ERROR)

project(mocatomic LANGUAGES CXX)

#===========================================================
# CUDA detection and CPU-only fallback
#===========================================================
find_package(CUDA QUIET)

if(CUDA_FOUND)
    enable_language(CUDA)
    set(HAS_CUDA TRUE)
    message(STATUS "CUDA found: ${CUDA_VERSION}")
    set(CMAKE_CUDA_ARCHITECTURES "60;61;70;75;80;86")
    set(CMAKE_CUDA_RUNTIME_LIBRARY "Shared")
else()
    set(HAS_CUDA FALSE)
    message(WARNING "CUDA not found, building CPU-only version of mocatomic.")
endif()

#===========================================================
# Setup output directories
#===========================================================
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(CMAKE_VERBOSE_MAKEFILE ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

#===========================================================
# Set a default build configuration if not explicitly specified
#===========================================================
if(NOT CMAKE_BUILD_TYPE)
  message(STATUS "No build type selected, defaulting to Release")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build" FORCE)
endif()

#===========================================================
# OpenMP
#===========================================================
find_package(OpenMP REQUIRED)

#===========================================================
# Helper macro to find packages
#===========================================================
macro(find_package_write_status pkg)
  find_package(${pkg} QUIET NO_SYSTEM_ENVIRONMENT_PATH)
  if(${pkg}_FOUND)
    message(STATUS "Found ${pkg}: ${${pkg}_DIR} (version ${${pkg}_VERSION})")
  else()
    message(STATUS "Did not find ${pkg}, will use submodule instead")
  endif()
endmacro()

#===========================================================
# External dependencies
#===========================================================
if(NOT TARGET libmocsimd)
  find_package_write_status(mocsimd)
  if (NOT mocsimd_FOUND)
    add_subdirectory("../mocsimd" "${CMAKE_BINARY_DIR}/mocsimd")
  endif()
endif()

if(NOT TARGET libmocotf)
  find_package_write_status(mocotf)
  if(NOT mocotf_FOUND)
    add_subdirectory("../mocotf" "${CMAKE_BINARY_DIR}/mocotf")
  endif()
endif()

if(NOT TARGET libopenmoc)
  find_package_write_status(openmoc)
  if(NOT openmoc_FOUND)
    add_subdirectory("../openmoc" "${CMAKE_BINARY_DIR}/openmoc")
  endif()
endif()

# Only add cudahelp if CUDA is available
if(HAS_CUDA AND NOT TARGET libcudahelp)
  find_package_write_status(cudahelp)
  if(NOT cudahelp_FOUND)
    add_subdirectory("../cudahelp" "${CMAKE_BINARY_DIR}/cudahelp")
  endif()
endif()

#===========================================================
# xtensor dependency
#===========================================================
if(NOT TARGET xtensor)
  find_package_write_status(xtensor)
  if (NOT xtensor_FOUND)
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/vendor/xtensor")
      execute_process(COMMAND tar -xjf xtensor.tar.bz2 WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/vendor)
      execute_process(COMMAND tar -xjf xtl.tar.bz2 WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/vendor)
    endif()
    add_subdirectory(vendor/xtl)
    set(xtl_DIR ${CMAKE_CURRENT_BINARY_DIR}/vendor/xtl)
    add_subdirectory(vendor/xtensor)
  endif()
endif()

#===========================================================
# RPATH information
#===========================================================
include(GNUInstallDirs)

#===========================================================
# libmocatomic sources
#===========================================================
list(APPEND libmocatomic_SOURCES
  src/sweep2dFlat.cpp
  src/sweep3dFlat.cpp
  src/sweep3dFlatOTF.cpp
  src/sweep2dLinear.cpp
  src/sweep3dLinear.cpp
  src/sweep3dLinearOTF.cpp
)

# Add GPU files only if CUDA is available
if(HAS_CUDA)
  list(APPEND libmocatomic_SOURCES src/GPUsweep2dFlat.cu)
endif()

#===========================================================
# Build libmocatomic
#===========================================================
if(MSVC)
  add_library(libmocatomic STATIC ${libmocatomic_SOURCES})
else()
  add_library(libmocatomic STATIC ${libmocatomic_SOURCES})
  set_target_properties(libmocatomic PROPERTIES OUTPUT_NAME mocatomic)
endif()
add_library(mocatomic::libmocatomic ALIAS libmocatomic)

#===========================================================
# Link dependencies
#===========================================================
target_link_libraries(libmocatomic
  OpenMP::OpenMP_CXX
  libmocsimd
  libmocotf
  libopenmoc
  xtensor
)

# Link cudahelp only when CUDA exists
if(HAS_CUDA)
  target_link_libraries(libmocatomic libcudahelp)
endif()

#===========================================================
# Include directories
#===========================================================
target_include_directories(libmocatomic
  PUBLIC
    $<INSTALL_INTERFACE:include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

#===========================================================
# Compile options
#===========================================================
if(MSVC)
  target_compile_options(libmocatomic PRIVATE /WX)
else()
  target_compile_options(libmocatomic PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror>)
endif()

#===========================================================
# Debug info for developers
#===========================================================
get_target_property(mocatomic_DEFINITIONS libmocatomic COMPILE_DEFINITIONS)
message(STATUS "libmocatomic definitions: ${mocatomic_DEFINITIONS}")
get_target_property(mocatomic_OPTIONS libmocatomic COMPILE_OPTIONS)
message(STATUS "libmocatomic compile options: ${mocatomic_OPTIONS}")
get_target_property(mocatomic_INCLUDES libmocatomic INCLUDE_DIRECTORIES)
message(STATUS "libmocatomic include directories: ${mocatomic_INCLUDES}")
get_target_property(mocatomic_LINK_LIBRARIES libmocatomic LINK_LIBRARIES)
message(STATUS "libmocatomic link libraries: ${mocatomic_LINK_LIBRARIES}")

#===========================================================
# Install rules
#===========================================================
include(CMakePackageConfigHelpers)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/mocatomicConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/mocatomicConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
  PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libmocatomic
  EXPORT mocatomic-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(EXPORT mocatomic-targets
  FILE mocatomicTargets.cmake
  NAMESPACE mocatomic::
  DESTINATION ${INSTALL_CONFIGDIR}
)

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/mocatomicConfig.cmake"
  DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
