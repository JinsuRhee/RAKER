cmake_minimum_required(VERSION 3.16)
project(RAKER CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Options
option(USE_MPI  "Enable MPI support"   ON)
option(USE_OMP  "Enable OpenMP support" ON)
option(USE_HDF5 "Enable HDF5 support"  ON)

# Source files
add_executable(raker
    src/raker.cxx
    src/config.cxx
    src/read_cell.cxx
    src/find_shock.cxx
    src/group_shock.cxx
    src/save_shock.cxx
)

target_include_directories(raker PRIVATE src)

# Pass source directory path for logo loading
target_compile_definitions(raker PRIVATE
    PROJECT_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
)

# MPI
if(USE_MPI)
    find_package(MPI)
    if(MPI_FOUND)
        target_link_libraries(raker PRIVATE MPI::MPI_CXX)
        target_compile_definitions(raker PRIVATE RAKER_USE_MPI)
        message(STATUS "MPI found -- enabled")
    else()
        message(STATUS "MPI not found -- disabled")
    endif()
endif()

# HDF5
if(USE_HDF5)
    find_package(HDF5 COMPONENTS C)
    if(HDF5_FOUND)
        target_include_directories(raker PRIVATE ${HDF5_INCLUDE_DIRS})
        target_link_libraries(raker PRIVATE ${HDF5_LIBRARIES})
        target_compile_definitions(raker PRIVATE RAKER_USE_HDF5)
        message(STATUS "HDF5 found -- enabled")
    else()
        message(STATUS "HDF5 not found -- disabled")
    endif()
endif()

# OpenMP
if(USE_OMP)
    find_package(OpenMP)
    if(OpenMP_FOUND)
        target_link_libraries(raker PRIVATE OpenMP::OpenMP_CXX)
        target_compile_definitions(raker PRIVATE RAKER_USE_OMP)
        message(STATUS "OpenMP found -- enabled")
    else()
        message(STATUS "OpenMP not found -- disabled")
    endif()
endif()
