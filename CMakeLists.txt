cmake_minimum_required(VERSION 3.20)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

project(DSPlib
    VERSION 0.1.0
    DESCRIPTION "A lightweight C++ DSP Library"
    LANGUAGES CXX
)
# Library
add_library(DSPlib STATIC
    src/filter/FilterDesign.cpp
    src/filter/FilterChain.cpp
    src/eq/ParametricEQ.cpp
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

# Tests and docs belong to a standalone DSPlib build. A plugin that pulls this
# project in with add_subdirectory should not download googletest.
if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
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

    find_package(Doxygen OPTIONAL_COMPONENTS dot)

    if(DOXYGEN_FOUND)
        set(DOXYGEN_IN ${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile)
        add_custom_target(docs
            COMMAND ${DOXYGEN_EXECUTABLE} ${DOXYGEN_IN}
            WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
            COMMENT "Generiere API-Dokumentation mit Doxygen"
            VERBATIM
        )
    endif()
endif()
