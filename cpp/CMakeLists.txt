cmake_minimum_required(VERSION 3.20)
project(physim VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(PHYSIM_BUILD_TESTS "Build C++ unit tests" ON)
option(PHYSIM_BUILD_BINDINGS "Build nanobind Python bindings" OFF)
option(PHYSIM_ENABLE_OPENMP "Enable OpenMP parallelism" ON)

# Header-only core physics library
add_library(physim_core INTERFACE)
target_include_directories(physim_core INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
target_compile_features(physim_core INTERFACE cxx_std_20)

# Optional standard scientific C++ packages
find_package(Eigen3 QUIET CONFIG)
if(Eigen3_FOUND)
    message(STATUS "Found Eigen3: linking Eigen3::Eigen")
    target_link_libraries(physim_core INTERFACE Eigen3::Eigen)
    target_compile_definitions(physim_core INTERFACE PHYSIM_HAS_EIGEN3=1)
endif()

find_package(Boost QUIET)
if(Boost_FOUND)
    message(STATUS "Found Boost: linking Boost::boost")
    target_link_libraries(physim_core INTERFACE Boost::boost)
    target_compile_definitions(physim_core INTERFACE PHYSIM_HAS_BOOST=1)
endif()

find_package(Kokkos 4.2 QUIET CONFIG)
if(Kokkos_FOUND)
    message(STATUS "Found Kokkos: linking Kokkos::kokkos")
    target_link_libraries(physim_core INTERFACE Kokkos::kokkos)
    target_compile_definitions(physim_core INTERFACE PHYSIM_HAS_KOKKOS=1)
endif()

find_package(SUNDIALS QUIET CONFIG)
if(SUNDIALS_FOUND)
    message(STATUS "Found SUNDIALS")
    target_compile_definitions(physim_core INTERFACE PHYSIM_HAS_SUNDIALS=1)
endif()

if(PHYSIM_ENABLE_OPENMP)
    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(physim_core INTERFACE OpenMP::OpenMP_CXX)
    endif()
endif()

# Demo executable
add_executable(demo_nbody_and_wave src/demo_nbody_and_wave.cpp)
target_link_libraries(demo_nbody_and_wave PRIVATE physim_core)

# CTest unit tests
if(PHYSIM_BUILD_TESTS)
    enable_testing()
    add_executable(test_cpp_physics tests/test_cpp_physics.cpp)
    target_link_libraries(test_cpp_physics PRIVATE physim_core)
    add_test(NAME cpp_physics_suite COMMAND test_cpp_physics)
endif()

# Optional nanobind Python module
if(PHYSIM_BUILD_BINDINGS)
    find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)
    execute_process(
        COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
        OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT
    )
    find_package(nanobind CONFIG REQUIRED)
    nanobind_add_module(_physim_cpp NB_STATIC bindings/nanobind_module.cpp)
    target_link_libraries(_physim_cpp PRIVATE physim_core)
endif()
