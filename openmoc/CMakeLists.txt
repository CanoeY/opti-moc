cmake_minimum_required(VERSION 3.10 FATAL_ERROR)

project(openmoc LANGUAGES CXX Fortran)

# Setup output directories
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(CMAKE_VERBOSE_MAKEFILE ON)

set(CACHELINE_BYTE 64 CACHE STRING "Cache line size in bytes")
set(VPU_BYTE 64 CACHE STRING "VPU length in bytes")
set(FP_PRECISION "double" CACHE STRING "Precision")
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
# libopenmoc
#===============================================================================

list(APPEND libopenmoc_SOURCES
src/CPULSSolver.cpp   src/Geometry.cpp     src/Mesh.cpp        src/RunTime.cpp  src/Track3D.cpp                    src/Universe.cpp
src/CPUSolver.cpp     src/LocalCoords.cpp  src/Point.cpp       src/Solver.cpp   src/TrackGenerator.cpp             src/Vector.cpp
src/Cell.cpp          src/MOCKernel.cpp    src/Progress.cpp    src/Surface.cpp  src/TrackGenerator3D.cpp           
src/Cmfd.cpp          src/Material.cpp     src/Quadrature.cpp  src/Timer.cpp    src/TrackTraversingAlgorithms.cpp  src/linalg.cpp
src/ExpEvaluator.cpp  src/Matrix.cpp       src/Region.cpp      src/Track.cpp    src/TraverseSegments.cpp           src/log.cpp  
)

# For Visual Studio compilers
if(MSVC)
  # Use static library (otherwise explicit symbol portings are needed)
  add_library(libopenmoc STATIC ${libopenmoc_SOURCES})
else()
  add_library(libopenmoc STATIC ${libopenmoc_SOURCES})
  set_target_properties(libopenmoc PROPERTIES OUTPUT_NAME openmoc)
endif()
add_library(openmoc::libopenmoc ALIAS libopenmoc)

target_link_libraries(libopenmoc OpenMP::OpenMP_CXX)

#===============================================================================
# Set compile/link flags based on which compiler is being used
#===============================================================================

target_include_directories(libopenmoc
  PUBLIC
  $<INSTALL_INTERFACE:include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

target_compile_definitions(libopenmoc PUBLIC FP_PRECISION=${FP_PRECISION} CMFD_PRECISION=${FP_PRECISION} VEC_BYTE=${VPU_BYTE} VEC_ALIGNMENT=${CACHELINE_BYTE} LINALG_TOL=1E-15)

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
  target_compile_options(libopenmoc PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror> -march=native -mavx512f -mfma -fopenmp-simd)
else()
  target_compile_options(libopenmoc PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror> -march=native -mfma -fopenmp-simd)
endif()

if(USE_ONLYVACUUMBC)
  message(STATUS "Using only vacuum boundary conditions")
  target_compile_definitions(libopenmoc PUBLIC ONLYVACUUMBC)
endif()

if(USE_MPI)
  target_compile_definitions(libopenmoc PUBLIC MPIx)
  target_link_libraries(libopenmoc MPI::MPI_CXX)
endif()

if(MSVC)
  target_compile_options(libopenmoc PRIVATE /WX)
else()
  target_compile_options(libopenmoc PRIVATE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror>)
endif()

get_target_property(openmoc_DEFINITIONS libopenmoc COMPILE_DEFINITIONS)
message(STATUS "libopenmoc definitions: ${openmoc_DEFINITIONS}")
get_target_property(openmoc_OPTIONS libopenmoc COMPILE_OPTIONS)
message(STATUS "libopenmoc compile options: ${openmoc_OPTIONS}")
get_target_property(openmoc_INCLUDES libopenmoc INCLUDE_DIRECTORIES)
message(STATUS "libopenmoc include directories: ${openmoc_INCLUDES}")
get_target_property(openmoc_LINK_LIBRARIES libopenmoc LINK_LIBRARIES)
message(STATUS "libopenmoc link libraries: ${openmoc_LINK_LIBRARIES}")

#===============================================================================
# Testing
#===============================================================================

include(CTest)
if(BUILD_TESTING)
  add_subdirectory(tests)
endif()

#===============================================================================
# Install executable, scripts, manpage, license
#===============================================================================

include(CMakePackageConfigHelpers)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/openmocConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/openmocConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
  PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libopenmoc
  EXPORT openmoc-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(EXPORT openmoc-targets
  FILE openmocTargets.cmake
  NAMESPACE openmoc::
  DESTINATION ${INSTALL_CONFIGDIR})

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/openmocConfig.cmake"
  DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
