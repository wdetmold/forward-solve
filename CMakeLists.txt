cmake_minimum_required(VERSION 3.24)

project(luscherology VERSION 0.1.0 LANGUAGES CXX Fortran)

include(GNUInstallDirs)
include(CTest)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
find_package(PkgConfig REQUIRED)
pkg_check_modules(MPFR REQUIRED IMPORTED_TARGET mpfr)

set(ddfun_sources
    src/ddfun/ddfuna.f90
    src/ddfun/ddfune.f90
    src/ddfun/ddmodule.f90
    src/ddfun/second.f90)

add_library(luscherology_numerics STATIC
    src/zeta.cpp
    src/cmframe.cpp
    src/matrix.cpp
    src/utils.cpp
    src/zeta_dd.f90
    src/coupled_dd.f90
    ${ddfun_sources})

set_target_properties(luscherology_numerics PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-modules")
target_include_directories(luscherology_numerics
    PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/include/luscherology"
    PRIVATE
        "${CMAKE_CURRENT_BINARY_DIR}/fortran-modules")
target_link_libraries(luscherology_numerics
    PUBLIC LAPACK::LAPACK BLAS::BLAS PkgConfig::MPFR)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(luscherology_numerics PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-fno-expensive-optimizations>)
endif()

add_executable(luscherology_spectrum src/spectrum.cpp)
target_include_directories(luscherology_spectrum
    PRIVATE include/luscherology)
target_link_libraries(luscherology_spectrum
    PRIVATE luscherology_numerics)

# MacPorts GCC encodes its Fortran runtime with @rpath but does not report that
# directory to CMake as an implicit linker path.
if(APPLE AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    execute_process(
        COMMAND ${CMAKE_Fortran_COMPILER} -print-file-name=libgfortran.dylib
        OUTPUT_VARIABLE gfortran_runtime
        OUTPUT_STRIP_TRAILING_WHITESPACE)
    get_filename_component(gfortran_runtime_directory
        "${gfortran_runtime}" DIRECTORY)
    set_target_properties(luscherology_spectrum PROPERTIES
        BUILD_RPATH "${gfortran_runtime_directory}")
endif()

install(TARGETS luscherology_spectrum
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

if(BUILD_TESTING)
    add_test(NAME spectrum_help COMMAND luscherology_spectrum --help)
    add_test(NAME spectrum_smoke
        COMMAND luscherology_spectrum
            --boost 0 0 0
            --L 7.8
            --m1 1.1
            --m2 2.7
            --channel 0,0,0:-1.4,1.4,0.1
            --nlevels 2
            --u2-min -4
            --u2-max 4
            --scan-points 43
            --rescan-points 127
            --dp-only)
    set_tests_properties(spectrum_smoke PROPERTIES
        PASS_REGULAR_EXPRESSION
            "DP consistency: all requested roots passed all three methods")
    add_test(NAME moving_frame_sd_smoke
        COMMAND luscherology_spectrum
            --boost 1 2 2
            --L 7.8
            --m1 1.3
            --m2 2.7
            --channel 0,0,0:-1.42857142857142857142857142857143,1.4,2.1
            --channel 2,0,2:0.0909090909090909090909090909090909,5.0
            --nlevels 3
            --scan-points 83
            --rescan-points 257
            --dp-only)
    set_tests_properties(moving_frame_sd_smoke PROPERTIES
        PASS_REGULAR_EXPRESSION
            "DP consistency: all requested roots passed all three methods")
    add_test(NAME spectrum_dd_smoke
        COMMAND luscherology_spectrum
            --boost 0 0 0
            --L 7.8
            --m1 1.1
            --m2 2.7
            --channel 0,0,0:-1.4,1.4,0.1
            --nlevels 1
            --u2-min -4
            --u2-max 1
            --scan-points 43
            --rescan-points 127
            --dd-workers 1)
    set_tests_properties(spectrum_dd_smoke PROPERTIES
        PASS_REGULAR_EXPRESSION "DDFUN enabled")
    add_test(NAME spd_coupled_reference
        COMMAND ${CMAKE_COMMAND}
            -DSPECTRUM_EXECUTABLE=$<TARGET_FILE:luscherology_spectrum>
            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_spd_spectrum.cmake)
endif()
