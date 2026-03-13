cmake_minimum_required(VERSION 3.24)

project(
    pmagnet
    VERSION 0.1.0
    DESCRIPTION "Modernized magnetized transport simulation code"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(PMAGNET_BUILD_TESTS "Build unit and integration tests" ON)
option(PMAGNET_ENABLE_OPENMP "Enable OpenMP acceleration" ON)
option(PMAGNET_WARNINGS_AS_ERRORS "Treat warnings as errors" OFF)
option(PMAGNET_ENABLE_VIZ_HELPERS "Enable optional visualization helper targets" ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

find_package(Boost 1.74 REQUIRED COMPONENTS program_options)
find_package(Eigen3 3.4 REQUIRED NO_MODULE)
find_package(HDF5 REQUIRED COMPONENTS CXX)

set(PMAGNET_HAS_OPENMP OFF)
if(PMAGNET_ENABLE_OPENMP)
    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        set(PMAGNET_HAS_OPENMP ON)
    else()
        message(WARNING "OpenMP requested, but no compatible runtime was found. Building without OpenMP.")
    endif()
endif()

set(PMAGNET_HAS_VIZ_TOOLS OFF)
if(PMAGNET_ENABLE_VIZ_HELPERS)
    find_program(PMAGNET_H5TOTXT_EXECUTABLE NAMES h5totxt)
    find_program(PMAGNET_GNUPLOT_EXECUTABLE NAMES gnuplot)
    if(PMAGNET_H5TOTXT_EXECUTABLE AND PMAGNET_GNUPLOT_EXECUTABLE)
        set(PMAGNET_HAS_VIZ_TOOLS ON)
        message(STATUS
            "Visualization helpers enabled (h5totxt: ${PMAGNET_H5TOTXT_EXECUTABLE}, "
            "gnuplot: ${PMAGNET_GNUPLOT_EXECUTABLE})")
        add_custom_target(
            viz-tools-info
            COMMAND "${PMAGNET_H5TOTXT_EXECUTABLE}" -h
            COMMAND "${PMAGNET_GNUPLOT_EXECUTABLE}" --version
            COMMENT "Reporting visualization tools used by examples/viz scripts"
            VERBATIM)
        add_custom_target(
            viz-smoke
            COMMAND "${PMAGNET_H5TOTXT_EXECUTABLE}" -h
            COMMAND "${PMAGNET_GNUPLOT_EXECUTABLE}" --version
            COMMAND "${CMAKE_COMMAND}" -E echo "Visualization tools are available."
            COMMENT "Running a lightweight visualization-tool smoke check"
            VERBATIM)
    else()
        message(WARNING
            "Visualization tools not fully available. Install h5utils (h5totxt) "
            "and gnuplot to use examples/viz scripts.")
    endif()
endif()

add_library(
    pmagnet_core
    src/app/cli.cpp
    src/core/config.cpp
    src/core/grid.cpp
    src/core/initial_conditions.cpp
    src/core/simulation_runner.cpp
    src/core/state.cpp
    src/io/hdf5_writer.cpp
    src/physics/paraxial_solver.cpp
    src/physics/transport_coefficients.cpp
    src/solver/newton_solver.cpp
    src/solver/residual_assembler.cpp)

target_include_directories(
    pmagnet_core
    PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
        ${HDF5_INCLUDE_DIRS})

target_link_libraries(
    pmagnet_core
    PUBLIC
        Boost::program_options
        Eigen3::Eigen
        ${HDF5_LIBRARIES})

if(PMAGNET_HAS_OPENMP)
    target_link_libraries(pmagnet_core PUBLIC OpenMP::OpenMP_CXX)
    target_compile_definitions(pmagnet_core PUBLIC PMAGNET_USE_OPENMP=1)
endif()

target_compile_features(pmagnet_core PUBLIC cxx_std_17)

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(
        pmagnet_core
        PRIVATE
            -Wall
            -Wextra
            -Wpedantic
            -Wconversion
            -Wshadow)
    if(PMAGNET_WARNINGS_AS_ERRORS)
        target_compile_options(pmagnet_core PRIVATE -Werror)
    endif()
endif()

add_executable(pmagnet src/app/main.cpp)
target_link_libraries(pmagnet PRIVATE pmagnet_core)

install(TARGETS pmagnet RUNTIME DESTINATION bin)
install(DIRECTORY examples DESTINATION share/pmagnet)
install(DIRECTORY docs DESTINATION share/pmagnet)

if(PMAGNET_BUILD_TESTS)
    include(CTest)
    enable_testing()
    find_package(Catch2 3 REQUIRED)

    add_executable(
        pmagnet_tests
        tests/unit/config_tests.cpp
        tests/unit/grid_tests.cpp
        tests/unit/hdf5_layout_tests.cpp
        tests/unit/initial_conditions_tests.cpp
        tests/unit/newton_solver_tests.cpp
        tests/unit/paraxial_solver_tests.cpp
        tests/unit/transport_coefficients_tests.cpp
        tests/integration/cli_contract_tests.cpp
        tests/integration/case_workflow_tests.cpp)
    target_link_libraries(pmagnet_tests PRIVATE pmagnet_core Catch2::Catch2WithMain)

    include(Catch)
    catch_discover_tests(pmagnet_tests)
endif()
