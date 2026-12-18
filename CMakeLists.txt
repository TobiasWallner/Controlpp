cmake_minimum_required(VERSION 3.16)

project(controlpp LANGUAGES CXX)

# ---------------------------------------------------------------------------
#                       Add Libraries
# ---------------------------------------------------------------------------

include(cmake/BPM.cmake)

# Add eigen for the main matrix/vector algebraics
BPMAddInstallPackage("https://gitlab.com/libeigen/eigen#^5.0.0" PACKAGES Eigen3)

# Add blas and lapack for Dare solvers
find_package(BLAS)
if(BLAS_FOUND)
    message(STATUS "BLAS found: ${BLAS_LIBRARIES}")
else()
    message(STATUS "BLAS not found")
endif()

find_package(LAPACK)
if(LAPACK_FOUND)
    message(STATUS "LAPACK found: ${LAPACK_LIBRARIES}")
else()
    message(STATUS "LAPACK not found")
endif()

if(BLAS_FOUND AND LAPACK_FOUND)
    message(STATUS "BALS and LAPACK will be used as a DARE solver")
else()
    message(STATUS "A fallback DARE solver will be used since BLAS and LAPACK have not been found")
endif()

# Add a csv reader to read measurement data
BPMAddInstallPackage("https://github.com/TobiasWallner/CSVd#^v4.1.0")

BPMAddInstallPackage("https://github.com/google/googletest#^1.18.0" PACKAGES GTest PRIVATE)

BPMMakeAvailable()

# ---------------------------------------------------------------------------
#                       Define this library
# ---------------------------------------------------------------------------

add_library(controlpp STATIC
    src/Bode.cpp
    src/NewPolynom.cpp
)

# target_compile_features(controlpp PRIVATE cxx_std_20)

target_include_directories(controlpp PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

target_include_directories(controlpp SYSTEM PRIVATE ${EIGEN3_INCLUDE_DIR})

target_link_libraries(controlpp PUBLIC
    Eigen3::Eigen
    csvd::csvd
)

target_compile_features(controlpp PUBLIC cxx_std_23)

add_library(controlpp::controlpp ALIAS controlpp)


BPMCreateInstallPackage(
    PACKAGE_NAME Controlpp
    NAMESPACE controlpp
    TARGETS controlpp
)

##################################################################################
#                               TESTING
##################################################################################

if (CONTROLPP_COMPILE_TEST)

    enable_testing()

    add_executable(controlpp_tests
        tests/main.cpp

        #tests/H2Controller_Tests.cpp
        tests/LQRController_Tests.cpp
        
        tests/Pade_Tests.cpp
        tests/TimeVariantControl_Test.cpp
        tests/KalmanFilter_Tests.cpp
        tests/Estimators_Tests.cpp
        tests/Transformation_Tests.cpp
        tests/StateSpace_Tests.cpp
        tests/Polynom_Tests.cpp
        tests/math_Tests.cpp
        tests/algorithm_Tests.cpp
        tests/analysis_Tests.cpp
        tests/Generator_Tests.cpp
        tests/Bode_Tests.cpp

        tests/test_expm.cpp
        tests/dare_Tests.cpp

        tests/newPolynom_Tests.cpp
        tests/Storage_Tests.cpp

    )

    set_target_properties(controlpp_tests PROPERTIES LINKER_LANGUAGE CXX)

    target_link_libraries(controlpp_tests
        controlpp
        GTest::gtest_main
    )

    if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Clang"))
        target_compile_options(controlpp_tests PUBLIC
            -Wall
            -Wextra
            -Werror
        )
    endif()

    if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_compile_options(controlpp_tests PUBLIC
            -Wno-maybe-uninitialized
            -Wno-array-bounds # Gets triggered by SIMD
            -Wno-maybe-uninitialized
            -fmax-errors=3
        )
    endif()

    include(GoogleTest)
    gtest_discover_tests(controlpp_tests) 

endif()


##################################################################################
#                               Examples
##################################################################################

option(CONTROLPP_ENABLE_EXAMPLES "" OFF)
if(CONTROLPP_ENABLE_EXAMPLES)
    add_executable(controlpp_example_lqr examples/lqr.cpp)
    target_link_libraries(controlpp_example_lqr PRIVATE controlpp::controlpp)

    add_executable(controlpp_example_lqr_with_disturbance examples/lqr_with_disturbance.cpp)
    target_link_libraries(controlpp_example_lqr_with_disturbance PRIVATE controlpp::controlpp)

    add_executable(controlpp_example_polynom examples/polynom.cpp)
    target_link_libraries(controlpp_example_polynom PRIVATE controlpp::controlpp)

    add_executable(draw_polynom examples/draw_polynom.cpp)
    target_link_libraries(draw_polynom PRIVATE controlpp::controlpp)
endif()
