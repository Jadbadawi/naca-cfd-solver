cmake_minimum_required(VERSION 3.20)

project(naca_cfd_solver
    VERSION 1.0.0
    DESCRIPTION "Structured finite-volume CFD solver for NACA aerofoils, written from scratch"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Every program here is a self-contained translation unit with its own main(),
# so each one is its own target. They communicate through CSV files on disk,
# not through a shared library, which is why the stages can be re-run
# individually without rebuilding anything upstream of them.
set(_programs
    # Analytical verification: problems with closed-form solutions.
    verification/laplace_annulus_verification
    verification/convection_diffusion_verification

    # Lid-driven cavity, built up in stages and validated against Ghia (1982).
    cavity/lid_driven_cavity_stage2_u_predictor
    cavity/lid_driven_cavity_final

    # Geometry and mesh generation.
    mesh/naca_geometry
    mesh/naca_fvm_geometry
    mesh/laplace_naca_v1
    mesh/generate_highRe_mesh
    mesh/generate_grid_convergence_meshes

    # Aerofoil solver, from flow setup through to k-omega SST.
    solver/naca_flow_setup
    solver/naca_momentum_predictor
    solver/naca_simple_orthogonal
    solver/naca_simple_nonorth
    solver/naca_sst
    solver/naca_sst_alpha0
    solver/naca_sst_second_order)

foreach(_path IN LISTS _programs)
    get_filename_component(_name "${_path}" NAME)
    add_executable(${_name} src/${_path}.cpp)

    # Static linking on MinGW. Without it the executables depend on
    # libstdc++-6.dll, libgcc_s_seh-1.dll and libwinpthread-1.dll being on
    # PATH, and they fail to start anywhere the MSYS2 bin directory is not
    # visible. Linking the runtime in produces executables that run on a bare
    # Windows install, with bit-identical results.
    if(MINGW)
        target_link_options(${_name} PRIVATE
            -static -static-libgcc -static-libstdc++)
    endif()
endforeach()

message(STATUS "Configured ${CMAKE_PROJECT_NAME} with ${CMAKE_BUILD_TYPE} build type")
