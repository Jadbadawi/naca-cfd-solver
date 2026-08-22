cmake_minimum_required(VERSION 3.20)

project(naca_cfd_solver
    VERSION 0.1.0
    DESCRIPTION "Structured finite-volume CFD solver for NACA aerofoils"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Eigen 3 is header-only and installed under the user's Tools directory.
# CMake also honours a CMAKE_PREFIX_PATH environment variable, so this block is
# only a fallback for when that is not set.
if(DEFINED ENV{USERPROFILE})
    file(TO_CMAKE_PATH "$ENV{USERPROFILE}/Tools/eigen3" _eigen_hint)
    if(EXISTS "${_eigen_hint}/share/eigen3/cmake")
        list(APPEND CMAKE_PREFIX_PATH "${_eigen_hint}")
    endif()
endif()

find_package(Eigen3 3.4 CONFIG QUIET)

add_executable(naca_cfd_solver src/main.cpp)

# Standalone tool: writes the NACA 4-digit surface coordinates to naca0012.csv.
# It carries its own main(), so it is a separate executable rather than part of
# the solver target.
add_executable(naca_geometry src/geometry.cpp)

foreach(_target naca_cfd_solver naca_geometry)
    target_include_directories(${_target}
        PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
endforeach()

if(Eigen3_FOUND)
    target_link_libraries(naca_cfd_solver PRIVATE Eigen3::Eigen)
    target_compile_definitions(naca_cfd_solver PRIVATE HAVE_EIGEN3)
    message(STATUS "Eigen3 ${Eigen3_VERSION} found at ${EIGEN3_INCLUDE_DIR}")
else()
    message(WARNING "Eigen3 not found - configuring without it")
endif()
