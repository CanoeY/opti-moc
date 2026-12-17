cmake_minimum_required(VERSION 3.16 FATAL_ERROR)

# ===============================================================================
# Project Settings
# ===============================================================================
project(moc2dcpu LANGUAGES CXX)

# C++ Standard
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Verbose build output
set(CMAKE_VERBOSE_MAKEFILE ON)

# Enable CUDA option
option(ENABLE_CUDA "Enable CUDA GPU acceleration" OFF)

# ===============================================================================
# CUDA Detection
# ===============================================================================
if(ENABLE_CUDA)
    find_package(CUDAToolkit QUIET)
    if(CUDAToolkit_FOUND)
        enable_language(CUDA)
        message(STATUS "CUDA detected: ${CUDAToolkit_VERSION}")
        # Default architectures (you can override via -DCMAKE_CUDA_ARCHITECTURES)
        if(NOT CMAKE_CUDA_ARCHITECTURES)
            set(CMAKE_CUDA_ARCHITECTURES "60;61;70;75;80;86" CACHE STRING "" FORCE)
        endif()
    else()
        message(WARNING "CUDA Toolkit not found. Building CPU-only version.")
        set(ENABLE_CUDA OFF)
    endif()
endif()

# ===============================================================================
# Build Directories
# ===============================================================================
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

# ===============================================================================
# Build Type
# ===============================================================================
if(NOT CMAKE_BUILD_TYPE)
    message(STATUS "No build type selected, defaulting to Release")
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build" FORCE)
endif()

# ===============================================================================
# Cache Settings
# ===============================================================================
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(TOTAL_CACHE_KB 0 CACHE STRING "Total available cache size in KB")

if(NOT TOTAL_CACHE_KB STREQUAL "0")
    set(TILING_GROUP_SIZE_LOWER_BOUND 40 CACHE STRING "Lower bound on tiling group size")
    message(STATUS "Total cache size set to ${TOTAL_CACHE_KB} KB")
    message(STATUS "Tiling group size lower bound set to ${TILING_GROUP_SIZE_LOWER_BOUND}")
endif()

# ===============================================================================
# Dependencies
# ===============================================================================
macro(find_package_write_status pkg)
    find_package(${pkg} QUIET NO_SYSTEM_ENVIRONMENT_PATH)
    if(${pkg}_FOUND)
        message(STATUS "Found ${pkg}: ${${pkg}_DIR} (version ${${pkg}_VERSION})")
    else()
        message(STATUS "Did not find ${pkg}, will use submodule instead")
    endif()
endmacro()

# OpenMOC
if(NOT TARGET libopenmoc)
    find_package_write_status(openmoc)
    if(NOT openmoc_FOUND)
        add_subdirectory("../openmoc" "${CMAKE_BINARY_DIR}/openmoc")
    endif()
endif()

# MOC Core Packages
foreach(pkg moccp mocrtba mocatomic moctls)
    if(NOT TARGET lib${pkg})
        find_package_write_status(${pkg})
        if(NOT ${pkg}_FOUND)
            add_subdirectory("../${pkg}" "${CMAKE_BINARY_DIR}/${pkg}")
        endif()
    endif()
endforeach()

# OpenMP
find_package(OpenMP REQUIRED)

# ===============================================================================
# Sources
# ===============================================================================
set(libmoc2dcpu_CPU_SOURCES
    src/MOC2DSolver_CP.cpp
    src/MOC2DSolver_RTBA.cpp
    src/MOC2DSolver_Atomic.cpp
    src/MOC2DSolver_TLS.cpp
    src/MOC2DSolver_RaceFree.cpp
    src/MOC2DLSSolver_CP.cpp
    src/MOC2DLSSolver_RTBA.cpp
    src/MOC2DLSSolver_Atomic.cpp
    src/MOC2DLSSolver_TLS.cpp
    src/MOC2DLSSolver_RaceFree.cpp
)

set(libmoc2dcpu_CUDA_SOURCES
    src/GPUMOC2DSolver_CP.cu
    src/GPUMOC2DSolver_Atomic.cu
)

if(ENABLE_CUDA)
    set(libmoc2dcpu_SOURCES ${libmoc2dcpu_CPU_SOURCES} ${libmoc2dcpu_CUDA_SOURCES})
else()
    set(libmoc2dcpu_SOURCES ${libmoc2dcpu_CPU_SOURCES})
endif()

# ===============================================================================
# Library
# ===============================================================================
add_library(libmoc2dcpu STATIC ${libmoc2dcpu_SOURCES})
set_target_properties(libmoc2dcpu PROPERTIES OUTPUT_NAME moc2dcpu)

# CUDA properties
if(ENABLE_CUDA)
    set_target_properties(libmoc2dcpu PROPERTIES
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED YES
    )
endif()

# Link libraries
target_link_libraries(libmoc2dcpu
    PUBLIC
    OpenMP::OpenMP_CXX
    libopenmoc
    libmoccp
    libmocrtba
    libmocatomic
    libmoctls
)

if(NOT TOTAL_CACHE_KB STREQUAL "0")
    target_compile_definitions(libmoc2dcpu PRIVATE
        TOTAL_CACHE_KB=${TOTAL_CACHE_KB}
        TILING_GROUP_SIZE_LOWER_BOUND=${TILING_GROUP_SIZE_LOWER_BOUND}
    )
endif()

# ===============================================================================
# Include Directories
# ===============================================================================
target_include_directories(libmoc2dcpu
    PUBLIC
        $<INSTALL_INTERFACE:include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

# ===============================================================================
# Compiler Flags Optimization
# ===============================================================================
if(MSVC)
    target_compile_options(libmoc2dcpu PRIVATE /WX)
else()
    target_compile_options(libmoc2dcpu PRIVATE)
endif()

# ===============================================================================
# Testing
# ===============================================================================
include(CTest)
if(BUILD_TESTING)
    add_subdirectory(tests)
endif()

# ===============================================================================
# Installation
# ===============================================================================
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/moc2dcpuConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/moc2dcpuConfig.cmake"
    INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
    PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libmoc2dcpu
    EXPORT moc2dcpu-targets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)

install(EXPORT moc2dcpu-targets
    FILE moc2dcpuTargets.cmake
    NAMESPACE moc2dcpu::
    DESTINATION ${INSTALL_CONFIGDIR}
)

install(
    FILES "${CMAKE_CURRENT_BINARY_DIR}/moc2dcpuConfig.cmake"
    DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
