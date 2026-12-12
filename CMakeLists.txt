cmake_minimum_required(VERSION 3.21)
project(csn_lab7 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(CLI11 CONFIG REQUIRED)
find_package(igraph CONFIG REQUIRED)
find_package(Catch2 3 CONFIG REQUIRED)

add_library(csn_core STATIC
    src/models.cpp
    src/simulation.cpp
)

target_include_directories(csn_core PUBLIC
    include
)

target_link_libraries(csn_core PUBLIC
    igraph::igraph
)

add_executable(csn_lab7 src/main.cpp)

target_link_libraries(csn_lab7 PRIVATE
    csn_core
    CLI11::CLI11
)

enable_testing()

add_executable(csn_tests tests/tests.cpp)

target_link_libraries(csn_tests PRIVATE
    csn_core
    Catch2::Catch2WithMain
)

include(Catch)
catch_discover_tests(csn_tests)
