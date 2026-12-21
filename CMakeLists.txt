cmake_minimum_required(VERSION 3.20)
project(LotSolve VERSION 0.1.2 LANGUAGES CXX)

include(CTest)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(LOTSOLVE_BUILD_EXAMPLES "Build the C++ portfolio example" OFF)
find_path(BOOST_MULTIPRECISION_INCLUDE_DIR NAMES boost/multiprecision/cpp_int.hpp REQUIRED)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("-ffile-prefix-map=.=." LOTSOLVE_HAS_FILE_PREFIX_MAP)
endif()
if(LOTSOLVE_HAS_FILE_PREFIX_MAP)
    set(lotsolve_file_prefix_maps
        "-ffile-prefix-map=${CMAKE_CURRENT_SOURCE_DIR}=."
        "-ffile-prefix-map=${CMAKE_CURRENT_BINARY_DIR}=./build"
        "-ffile-prefix-map=${BOOST_MULTIPRECISION_INCLUDE_DIR}=./boost-include"
    )
endif()

add_library(LotSolve STATIC
    src/lotsolve.cpp
    cpp/budget.cpp
    cpp/domain.cpp
    cpp/evaluate.cpp
    cpp/exact.cpp
    cpp/fees.cpp
    cpp/input.cpp
    cpp/proof_point.cpp
    cpp/proof_psd.cpp
    cpp/root_cert.cpp
    cpp/root_fast.cpp
)
add_library(LotSolve::LotSolve ALIAS LotSolve)
target_compile_features(LotSolve PUBLIC cxx_std_20)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(LotSolve PRIVATE -fno-fast-math ${lotsolve_file_prefix_maps})
endif()
set_target_properties(LotSolve PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(LotSolve PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE cpp "${BOOST_MULTIPRECISION_INCLUDE_DIR}"
)

if(BUILD_TESTING)
    add_executable(test_lotsolve tests/test_lotsolve.cpp)
    target_link_libraries(test_lotsolve PRIVATE LotSolve::LotSolve)
    add_test(NAME test_lotsolve COMMAND test_lotsolve)

    add_executable(test_lotsolve_deadline tests/test_lotsolve_deadline.cpp)
    target_link_libraries(test_lotsolve_deadline PRIVATE LotSolve::LotSolve)
    target_include_directories(test_lotsolve_deadline PRIVATE
        cpp "${BOOST_MULTIPRECISION_INCLUDE_DIR}")
    add_test(NAME test_lotsolve_deadline COMMAND test_lotsolve_deadline)

    foreach(name IN ITEMS
        test_cpp_root_fast_budget test_cpp_root_fast_deadline test_root_strict_heap
        test_root_strict_lift test_root_strict_screen test_root_strict_standalone)
        add_executable(${name} tests/${name}.cpp)
        # The deadline harness supplies its own root_fast translation unit.
        # The static library supplies only the remaining referenced objects.
        target_link_libraries(${name} PRIVATE LotSolve::LotSolve)
        target_include_directories(${name} PRIVATE cpp "${BOOST_MULTIPRECISION_INCLUDE_DIR}")
        target_compile_definitions(${name} PRIVATE STRICT_BOOST)
        add_test(NAME ${name} COMMAND ${name})
    endforeach()

    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        foreach(name IN ITEMS test_cpp_root_fast_deadline test_root_strict_heap
            test_root_strict_lift test_root_strict_screen test_root_strict_standalone)
            target_compile_options(${name} PRIVATE -O0)
        endforeach()
    endif()

    foreach(name IN ITEMS test_lotsolve test_lotsolve_deadline test_cpp_root_fast_budget
        test_cpp_root_fast_deadline test_root_strict_heap test_root_strict_lift
        test_root_strict_screen test_root_strict_standalone)
        if(MSVC)
            target_compile_options(${name} PRIVATE /UNDEBUG)
        else()
            target_compile_options(${name} PRIVATE -UNDEBUG -fno-fast-math)
        endif()
    endforeach()
endif()

if(LOTSOLVE_BUILD_EXAMPLES)
    add_executable(lotsolve_example examples/portfolio.cpp)
    target_link_libraries(lotsolve_example PRIVATE LotSolve::LotSolve)
endif()

set(LotSolve_config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/LotSolve")
configure_package_config_file(cmake/LotSolveConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/LotSolveConfig.cmake"
    INSTALL_DESTINATION "${LotSolve_config_dir}"
)
install(TARGETS LotSolve EXPORT LotSolveTargets ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}")
install(DIRECTORY include/lotsolve DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(EXPORT LotSolveTargets NAMESPACE LotSolve:: DESTINATION "${LotSolve_config_dir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/LotSolveConfig.cmake" DESTINATION "${LotSolve_config_dir}")

install(FILES LICENSE NOTICE THIRD_PARTY_NOTICES.txt
    DESTINATION "${CMAKE_INSTALL_DATADIR}/LotSolve")

option(LOTSOLVE_BUILD_PYTHON "Build the Python extension" OFF)
if(LOTSOLVE_BUILD_PYTHON)
    find_package(Python 3.9 COMPONENTS Interpreter Development.Module REQUIRED)
    find_package(pybind11 CONFIG REQUIRED)
    pybind11_add_module(_native MODULE NO_EXTRAS bindings/python.cpp)
    target_link_libraries(_native PRIVATE LotSolve::LotSolve)
    target_compile_options(_native PRIVATE ${lotsolve_file_prefix_maps})
    install(TARGETS _native
        LIBRARY DESTINATION lotsolve COMPONENT Python
        RUNTIME DESTINATION lotsolve COMPONENT Python)
endif()
