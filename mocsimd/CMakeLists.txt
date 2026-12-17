cmake_minimum_required(VERSION 3.10 FATAL_ERROR)

project(mocsimd LANGUAGES CXX)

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

set(CACHELINE_BYTE 64 CACHE STRING "Cache line size in bytes")
set(VPU_BYTE 64 CACHE STRING "VPU length in bytes")
set(FP_PRECISION "double" CACHE STRING "Precision")

# 定义是否启用 PAPI 测试（默认关闭）
option(ENABLE_PAPI_PROFILE "Enable PAPI profile" OFF)
option(ENABLE_PREFETCH "Enable prefetch" OFF)

if(ENABLE_PAPI_PROFILE)
    # 使用环境变量 PAPI_DIR 查找 PAPI 头文件和库文件
    find_path(PAPI_INCLUDE_DIR NAMES papi.h HINTS $ENV{PAPI_DIR}/include)
    find_library(PAPI_LIBRARY NAMES papi HINTS $ENV{PAPI_DIR}/lib)
    if(NOT PAPI_INCLUDE_DIR OR NOT PAPI_LIBRARY)
        message(FATAL_ERROR "未找到 PAPI 库！请设置环境变量 PAPI_DIR 指向 PAPI 安装路径。")
    endif()
endif()

find_package(OpenMP REQUIRED)

#===============================================================================
# RPATH information
#===============================================================================

# Provide install directory variables as defined by GNU coding standards
include(GNUInstallDirs)


# For Visual Studio compilers
if(MSVC)
  # Use static library (otherwise explicit symbol portings are needed)
  add_library(libmocsimd INTERFACE)
else()
  add_library(libmocsimd INTERFACE)
  set_target_properties(libmocsimd PROPERTIES OUTPUT_NAME mocsimd)
endif()
add_library(mocsimd::libmocsimd ALIAS libmocsimd)

target_link_libraries(libmocsimd INTERFACE OpenMP::OpenMP_CXX stdc++)

#===============================================================================
# Set compile/link flags based on which compiler is being used
#===============================================================================

target_include_directories(libmocsimd
  INTERFACE 
  $<INSTALL_INTERFACE:include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

# 单位字节
target_compile_definitions(libmocsimd INTERFACE CacheLineByte=${CACHELINE_BYTE} FP_PRECISION=${FP_PRECISION} VPUByte=${VPU_BYTE} )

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
  target_compile_options(libmocsimd INTERFACE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror> $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-march=native> -mavx512f $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-ffast-math> $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-mfma> $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-fopenmp-simd>)
else()
  target_compile_options(libmocsimd INTERFACE $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-Werror> $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-march=native> $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-ffast-math> $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-mfma> $<$<NOT:$<COMPILE_LANGUAGE:CUDA>>:-fopenmp-simd>)
endif()

if(ENABLE_PAPI_PROFILE)
  target_link_libraries(libmocsimd INTERFACE ${PAPI_LIBRARY})
  target_include_directories(libmocsimd INTERFACE ${PAPI_INCLUDE_DIR})
  target_compile_definitions(libmocsimd INTERFACE PAPI_PROFILE)
endif()

if(ENABLE_PREFETCH)
  message(STATUS "Prefetch enabled")
  target_compile_definitions(libmocsimd INTERFACE PREFETCH_ENABLED)
endif()

get_target_property(mocsimd_DEFINITIONS libmocsimd COMPILE_DEFINITIONS)
message(STATUS "libmocsimd definitions: ${mocsimd_DEFINITIONS}")
get_target_property(mocsimd_OPTIONS libmocsimd COMPILE_OPTIONS)
message(STATUS "libmocsimd compile options: ${mocsimd_OPTIONS}")
get_target_property(mocsimd_INCLUDES libmocsimd INCLUDE_DIRECTORIES)
message(STATUS "libmocsimd include directories: ${mocsimd_INCLUDES}")
get_target_property(mocsimd_LINK_LIBRARIES libmocsimd LINK_LIBRARIES)
message(STATUS "libmocsimd link libraries: ${mocsimd_LINK_LIBRARIES}")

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
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/mocsimdConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/mocsimdConfig.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake"
  PATH_VARS CMAKE_INSTALL_PREFIX
)

set(INSTALL_CONFIGDIR ${CMAKE_INSTALL_LIBDIR}/cmake)

install(TARGETS libmocsimd
  EXPORT mocsimd-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(EXPORT mocsimd-targets
  FILE mocsimdTargets.cmake
  NAMESPACE mocsimd::
  DESTINATION ${INSTALL_CONFIGDIR})

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/mocsimdConfig.cmake"
  DESTINATION "${INSTALL_CONFIGDIR}"
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
