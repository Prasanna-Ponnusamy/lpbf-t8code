cmake_minimum_required(VERSION 3.20)

project(lpbf_t8code LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(MPI REQUIRED COMPONENTS C CXX)
find_package(T8CODE REQUIRED)

add_executable(lpbf_mesh
    src/main.cxx
    src/amr.cxx
    src/material.cxx
    src/laser.cxx
    src/conduction.cxx
    src/vtk_output.cxx
    src/verification.cxx
)

target_include_directories(lpbf_mesh
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)

target_link_libraries(lpbf_mesh
    PRIVATE
        MPI::MPI_CXX
        T8CODE::T8
)

target_compile_options(lpbf_mesh
    PRIVATE
        -Wall
        -Wextra
        -Wpedantic
)
