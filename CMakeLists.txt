cmake_minimum_required(VERSION 3.20)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

project(DSPlib
    VERSION 0.1.0
    DESCRIPTION "A lightweight C++ DSP Library"
    LANGUAGES CXX
)
# Library
add_library(DSPlib STATIC
    src/filter/Biquad.cpp
    src/filter/FilterDesign.cpp
    src/filter/FilterChain.cpp
)

# Alias
add_library(DSP::DSPlib ALIAS DSPlib)

# Public include directory
target_include_directories(DSPlib
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

# C++20
target_compile_features(DSPlib PUBLIC cxx_std_20)

# Compiler warnings
if(MSVC)
    target_compile_options(DSPlib PRIVATE /W4)
else()
    target_compile_options(DSPlib PRIVATE
        -Wall
        -Wextra
        -Wpedantic
    )
endif()

enable_testing()

include(FetchContent)
FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.tar.gz
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_subdirectory(tests)
