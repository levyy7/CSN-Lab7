cmake_minimum_required(VERSION 3.21)
project(csn_lab7 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(CLI11 CONFIG REQUIRED)
find_package(igraph CONFIG REQUIRED)

add_executable(csn_lab7
    src/main.cpp
    src/models.cpp
)

target_include_directories(csn_lab7 PRIVATE
    include
)

target_link_libraries(csn_lab7 PRIVATE
    CLI11::CLI11
    igraph::igraph
)
