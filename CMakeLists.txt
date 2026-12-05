cmake_minimum_required(VERSION 3.16)
project(newkplex LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "CMake build type" FORCE)
endif()

add_executable(newkplex
    src/main.cpp
    src/graph.cpp
    src/kplex.cpp
    src/residual_graph.cpp
)
target_include_directories(newkplex PRIVATE include third_party/popl)
target_compile_features(newkplex PRIVATE cxx_std_17)
