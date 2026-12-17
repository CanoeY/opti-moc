cmake_minimum_required(VERSION 3.10 FATAL_ERROR)

project(moctls LANGUAGES CXX)

# Setup output directories
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(CMAKE_VERBOSE_MAKEFILE ON)
#===============================================================================
# Set a default build configuration if not explicitly specified
#===============================================================================
if(NOT CMAKE_BUILD_TYPE)
  message(STATUS "No build type selected, defaulting to Release")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build" FORCE)
endif()
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(OpenMP REQUIRED)

macro(find_package_write_status pkg)
  find_package(${pkg} QUIET NO_SYSTEM_ENVIRONMENT_PATH)
  if(${pkg}_FOUND)
    message(STATUS "Found ${pkg}: ${${pkg}_DIR} (version ${${pkg}_VERSION})")
  else()
    message(STATUS "Did not find ${pkg}, will use submodule instead")
  endif()
endmacro()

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

#===============================================================================
# RPATH information
#===============================================================================

# Provide install directory variables as defined by GNU coding standards
include(GNUInstallDirs)

# ===============================================================================
# libmoctls
# ===============================================================================
list(APPEND libmoctls_SOURCES
  src/sweep2dFlat.cpp
  src/sweep3dFlat.cpp
  src/sweep3dFlatOTF.cpp
  src/sweep2dLinear.cpp
  src/sweep3dLinear.cpp
  src/sweep3dLinearOTF.cpp
)

# For Visual Studio compilers
if(MSVC)
  # Use static library (otherwise explicit symbol portings are needed)
  add_library(libmoctls STATIC ${libmoctls_SOURCES})
else()
  add_library(libmoctls STATIC ${libmoctls_SOURCES})
  set_target_properties(libmoctls PROPERTIES OUTPUT_NAME moctls)
endif()
add_library(moctls::libmoctls ALIAS libmoctls)

target_link_libraries(libmoctls OpenMP::OpenMP_CXX libmocsimd libmocotf libopenmoc xtensor)

#===============================================================================
# Set compile/link flags based on which compiler is being used
#===============================================================================

target_include_directories(libmoctls
  PUBLIC
  $<INSTALL_INTERFACE:include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

if(MSVC)
  target_compile_options(libmoctls PRIVATE /WX)
else()
  target_compile_options(libmoctls PRIVATE -Werror)
endif()

get_target_property(moctls_DEFINITIONS libmoctls COMPILE_DEFINITIONS)
message(STATUS "libmoctls definitions: ${moctls_DEFINITIONS}")
get_target_property(moctls_OPTIONS libmoctls COMPILE_OPTIONS)
message(STATUS "libmoctls compile options: ${moctls_OPTIONS}")
get_target_property(moctls_INCLUDES libmoctls INCLUDE_DIRECTORIES)
message(STATUS "libmoctls include directories: ${moctls_INCLUDES}")
get_target_property(moctls_LINK_LIBRARIES libmoctls LINK_LIBRARIES)
message(STATUS "libmoctls link libraries: ${moctls_LINK_LIBRARIES}")

#===============================================================================
# Testing
#===============================================================================

# include(CTest)
# if(BUILD_TESTING)
#   add_subdirectory(tests)
# endif()

#===============================================================================
# Install executable, scripts, manpage, license
#===============================================================================

include(CMakePackageConfigHelpers)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/moctlsConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/moctlsConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
  PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libmoctls
  EXPORT moctls-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(EXPORT moctls-targets
  FILE moctlsTargets.cmake
  NAMESPACE moctls::
  DESTINATION ${INSTALL_CONFIGDIR})

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/moctlsConfig.cmake"
  DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
