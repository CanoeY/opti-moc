cmake_minimum_required(VERSION 3.10 FATAL_ERROR)

project(moccp LANGUAGES CXX)

# ===============================================================
# Build Options
# ===============================================================
option(ENABLE_CUDA "Enable CUDA acceleration" OFF)

# ===============================================================
# Output directories
# ===============================================================
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(CMAKE_VERBOSE_MAKEFILE ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# ===============================================================
# Default build type
# ===============================================================
if(NOT CMAKE_BUILD_TYPE)
  message(STATUS "No build type selected, defaulting to Release")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build" FORCE)
endif()

# ===============================================================
# OpenMP support
# ===============================================================
find_package(OpenMP REQUIRED)
if(OpenMP_FOUND)
    message(STATUS "Found OpenMP: ${OpenMP_CXX_FLAGS}")
endif()

# ===============================================================
# Helper macro for finding packages
# ===============================================================
macro(find_package_write_status pkg)
  find_package(${pkg} QUIET NO_SYSTEM_ENVIRONMENT_PATH)
  if(${pkg}_FOUND)
    message(STATUS "Found ${pkg}: ${${pkg}_DIR} (version ${${pkg}_VERSION})")
  else()
    message(STATUS "Did not find ${pkg}, using submodule instead")
  endif()
endmacro()

# ===============================================================
# Dependencies
# ===============================================================
# mocsimd
if(NOT TARGET libmocsimd)
  find_package_write_status(mocsimd)
  if (NOT mocsimd_FOUND)
    add_subdirectory("../mocsimd" "${CMAKE_BINARY_DIR}/mocsimd")
  endif()
endif()

# mocotf
if(NOT TARGET libmocotf)
  find_package_write_status(mocotf)
  if(NOT mocotf_FOUND)
    add_subdirectory("../mocotf" "${CMAKE_BINARY_DIR}/mocotf")
  endif()
endif()

# openmoc
if(NOT TARGET libopenmoc)
  find_package_write_status(openmoc)
  if(NOT openmoc_FOUND)
    add_subdirectory("../openmoc" "${CMAKE_BINARY_DIR}/openmoc")
  endif()
endif()

if(ENABLE_CUDA)
if(NOT TARGET libcudahelp)
  find_package_write_status(cudahelp)

  if(NOT cudahelp_FOUND)
    add_subdirectory("../cudahelp" "${CMAKE_BINARY_DIR}/cudahelp")
  endif()
endif()
endif()

# xtensor (with xtl)
if(NOT TARGET xtensor)
  find_package_write_status(xtensor)
  if(NOT xtensor_FOUND)
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/vendor/xtensor")
      message(STATUS "Extracting xtensor & xtl archives...")
      execute_process(COMMAND tar -xjf xtensor.tar.bz2 WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/vendor)
      execute_process(COMMAND tar -xjf xtl.tar.bz2 WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/vendor)
    endif()

    add_subdirectory(vendor/xtl)
    set(xtl_DIR ${CMAKE_CURRENT_BINARY_DIR}/vendor/xtl)
    add_subdirectory(vendor/xtensor)
  endif()
endif()

# ===============================================================
# moccp Library
# ===============================================================
list(APPEND libmoccp_SOURCES
  src/sweep2dFlat.cpp
  src/sweep3dFlat.cpp
  src/sweep3dFlatOTF.cpp
  src/sweep2dLinear.cpp
  src/sweep3dLinear.cpp
  src/sweep3dLinearOTF.cpp
)

# ===============================================================
# Create library target
# ===============================================================
add_library(libmoccp STATIC ${libmoccp_SOURCES})
set_target_properties(libmoccp PROPERTIES OUTPUT_NAME moccp)
add_library(moccp::libmoccp ALIAS libmoccp)

target_include_directories(libmoccp
  PUBLIC
    $<INSTALL_INTERFACE:include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

target_link_libraries(libmoccp
  PUBLIC
    OpenMP::OpenMP_CXX
    libmocsimd
    libmocotf
    libopenmoc
    xtensor
)

# ===============================================================
# Compiler Warnings & Flags
# ===============================================================
if(MSVC)
  target_compile_options(libmoccp PRIVATE /W4 /WX)
else()
  target_compile_options(libmoccp PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror>)
endif()

# ===============================================================
# Installation
# ===============================================================
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/moccpConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/moccpConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
  PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libmoccp
  EXPORT moccp-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(EXPORT moccp-targets
  FILE moccpTargets.cmake
  NAMESPACE moccp::
  DESTINATION ${INSTALL_CONFIGDIR})

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/moccpConfig.cmake"
  DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

# ===============================================================
# Tests
# ===============================================================
# include(CTest)
# if(BUILD_TESTING)
#   add_subdirectory(tests)
# endif()
