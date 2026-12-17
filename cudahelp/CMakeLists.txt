cmake_minimum_required(VERSION 3.10 FATAL_ERROR)

project(cudahelp LANGUAGES CXX CUDA)

# Setup output directories
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(CMAKE_VERBOSE_MAKEFILE ON)

set(CACHELINE_BYTE 64 CACHE STRING "Cache line size in bytes")
set(VPU_BYTE 64 CACHE STRING "VPU length in bytes")
set(USE_MPI OFF CACHE BOOL "Use MPI for parallelism")
set(USE_ONLYVACUUMBC OFF CACHE BOOL "Use only vacuum boundary conditions")

#===============================================================================
# Set a default build configuration if not explicitly specified
#===============================================================================
if(NOT CMAKE_BUILD_TYPE)
  message(STATUS "No build type selected, defaulting to Release")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build" FORCE)
endif()

find_package(OpenMP REQUIRED)


#===============================================================================
# find_package for MPI
#===============================================================================

if(USE_MPI)
  find_package(MPI REQUIRED)
endif()

#===============================================================================
# RPATH information
#===============================================================================

# Provide install directory variables as defined by GNU coding standards
include(GNUInstallDirs)

#===============================================================================
# libcudahelp
#===============================================================================

list(APPEND libcudahelp_SOURCES
src/helper_multiprocess.cpp  src/multithreading.cpp
)

# For Visual Studio compilers
if(MSVC)
  # Use static library (otherwise explicit symbol portings are needed)
  add_library(libcudahelp STATIC ${libcudahelp_SOURCES})
else()
  add_library(libcudahelp STATIC ${libcudahelp_SOURCES})
  set_target_properties(libcudahelp PROPERTIES OUTPUT_NAME cudahelp)
endif()
add_library(cudahelp::libcudahelp ALIAS libcudahelp)

target_link_libraries(libcudahelp OpenMP::OpenMP_CXX)

#===============================================================================
# Set compile/link flags based on which compiler is being used
#===============================================================================

target_include_directories(libcudahelp
  PUBLIC
  $<INSTALL_INTERFACE:include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

# *********** 查找是否支持 AVX-512F ***********
if(UNIX AND EXISTS "/proc/cpuinfo")
  file(READ "/proc/cpuinfo" CPUINFO_CONTENT)
  # 将内容转为小写，避免大小写问题
  string(TOLOWER "${CPUINFO_CONTENT}" CPUINFO_LOWER)
  # 查找 avx512f 字符串，若找到则返回非 -1 值
  string(FIND "${CPUINFO_LOWER}" "avx512f" AVX512F_FOUND)
  if(NOT AVX512F_FOUND EQUAL -1)
      message(STATUS "Platform supports AVX-512F.")
      set(PLATFORM_SUPPORTS_AVX512F TRUE)
  else()
      message(STATUS "Platform does NOT support AVX-512F.")
      set(PLATFORM_SUPPORTS_AVX512F FALSE)
  endif()
else()
  message(STATUS "Cannot detect platform AVX-512F support on non-Unix or missing /proc/cpuinfo.")
  set(PLATFORM_SUPPORTS_AVX512F FALSE)
endif()

if(PLATFORM_SUPPORTS_AVX512F)
  target_compile_options(libcudahelp PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror> -march=native -mavx512f -mfma -fopenmp-simd)
else()
  target_compile_options(libcudahelp PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror> -march=native -mfma -fopenmp-simd)
endif()

if(USE_ONLYVACUUMBC)
  message(STATUS "Using only vacuum boundary conditions")
  target_compile_definitions(libcudahelp PUBLIC ONLYVACUUMBC)
endif()

if(USE_MPI)
  target_compile_definitions(libcudahelp PUBLIC MPIx)
  target_link_libraries(libcudahelp MPI::MPI_CXX)
endif()

if(MSVC)
  target_compile_options(libcudahelp PRIVATE /WX)
else()
  target_compile_options(libcudahelp PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror>)
endif()

get_target_property(cudahelp_DEFINITIONS libcudahelp COMPILE_DEFINITIONS)
message(STATUS "libcudahelp definitions: ${cudahelp_DEFINITIONS}")
get_target_property(cudahelp_OPTIONS libcudahelp COMPILE_OPTIONS)
message(STATUS "libcudahelp compile options: ${cudahelp_OPTIONS}")
get_target_property(cudahelp_INCLUDES libcudahelp INCLUDE_DIRECTORIES)
message(STATUS "libcudahelp include directories: ${cudahelp_INCLUDES}")
get_target_property(cudahelp_LINK_LIBRARIES libcudahelp LINK_LIBRARIES)
message(STATUS "libcudahelp link libraries: ${cudahelp_LINK_LIBRARIES}")


#===============================================================================
# Install executable, scripts, manpage, license
#===============================================================================

include(CMakePackageConfigHelpers)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/cudahelpConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/cudahelpConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
  PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libcudahelp
  EXPORT cudahelp-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(EXPORT cudahelp-targets
  FILE cudahelpTargets.cmake
  NAMESPACE cudahelp::
  DESTINATION ${INSTALL_CONFIGDIR})

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/cudahelpConfig.cmake"
  DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
