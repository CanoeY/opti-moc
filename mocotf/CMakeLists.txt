cmake_minimum_required(VERSION 3.10 FATAL_ERROR)

project(mocotf LANGUAGES CXX)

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

macro(find_package_write_status pkg)
  find_package(${pkg} QUIET NO_SYSTEM_ENVIRONMENT_PATH)
  if(${pkg}_FOUND)
    message(STATUS "Found ${pkg}: ${${pkg}_DIR} (version ${${pkg}_VERSION})")
  else()
    message(STATUS "Did not find ${pkg}, will use submodule instead")
  endif()
endmacro()

if(NOT TARGET libopenmoc)
  find_package_write_status(openmoc)
  if (NOT openmoc_FOUND)
    add_subdirectory("../openmoc" "${CMAKE_BINARY_DIR}/openmoc")
  endif()
endif()


#===============================================================================
# RPATH information
#===============================================================================

# Provide install directory variables as defined by GNU coding standards
include(GNUInstallDirs)

#===============================================================================
# libmocotf
#===============================================================================

list(APPEND libmocotf_SOURCES
  src/traceOTF.cpp
  )

# For Visual Studio compilers
if(MSVC)
  # Use static library (otherwise explicit symbol portings are needed)
  add_library(libmocotf STATIC ${libmocotf_SOURCES})
else()
  add_library(libmocotf STATIC ${libmocotf_SOURCES})
  set_target_properties(libmocotf PROPERTIES OUTPUT_NAME mocotf)
endif()
add_library(mocotf::libmocotf ALIAS libmocotf)
set_target_properties(libmocotf PROPERTIES POSITION_INDEPENDENT_CODE ON)

#===============================================================================
# Set compile/link flags based on which compiler is being used
#===============================================================================

target_include_directories(libmocotf
  PUBLIC
  $<INSTALL_INTERFACE:include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  ${openmoc_INCLUDE_DIRS}
)
target_link_libraries(libmocotf PUBLIC libopenmoc)

if(MSVC)
  target_compile_options(libmocotf PRIVATE /WX)
else()
  target_compile_options(libmocotf PRIVATE -Werror)
endif()

get_target_property(mocotf_DEFINITIONS libmocotf COMPILE_DEFINITIONS)
message(STATUS "libmocotf definitions: ${mocotf_DEFINITIONS}")
get_target_property(mocotf_OPTIONS libmocotf COMPILE_OPTIONS)
message(STATUS "libmocotf compile options: ${mocotf_OPTIONS}")
get_target_property(mocotf_INCLUDES libmocotf INCLUDE_DIRECTORIES)
message(STATUS "libmocotf include directories: ${mocotf_INCLUDES}")
get_target_property(mocotf_LINK_LIBRARIES libmocotf LINK_LIBRARIES)
message(STATUS "libmocotf link libraries: ${mocotf_LINK_LIBRARIES}")

#===============================================================================
# Install executable, scripts, manpage, license
#===============================================================================

include(CMakePackageConfigHelpers)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/mocotfConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/mocotfConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
  PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libmocotf
  EXPORT mocotf-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(EXPORT mocotf-targets
  FILE mocotfTargets.cmake
  NAMESPACE mocotf::
  DESTINATION ${INSTALL_CONFIGDIR})

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/mocotfConfig.cmake"
  DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
