cmake_minimum_required(VERSION 3.20)
project(mmCal VERSION 1.6.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(MMCAL_ENABLE_LTO "Enable interprocedural optimization/LTO in Release builds" ON)
option(MMCAL_NATIVE_OPTIMIZATION "Optimize for the CPU performing the build (-march=native)" OFF)
option(MMCAL_LINUX_OUT_SUFFIX "Name the Linux executable mmCal.out" ON)
option(MMCAL_PARALLEL_COMPILE "Enable compiler-side parallel compilation where supported" ON)

file(GLOB_RECURSE MMCAL_CORE_SOURCES CONFIGURE_DEPENDS "src/*.cpp")
list(REMOVE_ITEM MMCAL_CORE_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/cli/main.cpp")
list(FILTER MMCAL_CORE_SOURCES EXCLUDE REGEX "/src/engine/")

add_library(mmCal.Core STATIC ${MMCAL_CORE_SOURCES})
target_include_directories(mmCal.Core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")

add_executable(mmCal src/cli/main.cpp)
if(MINGW)
    target_link_options(mmCal PRIVATE -municode)
endif()
target_link_libraries(mmCal PRIVATE mmCal.Core)
target_include_directories(mmCal PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")

file(GLOB MMCAL_ENGINE_SOURCES CONFIGURE_DEPENDS "src/engine/*.cpp")
add_executable(mmCal.Engine ${MMCAL_ENGINE_SOURCES})
target_link_libraries(mmCal.Engine PRIVATE mmCal.Core)
target_include_directories(mmCal.Engine PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")

add_executable(mmCal.Benchmarks EXCLUDE_FROM_ALL
    benchmarks/benchmark_main.cpp
    benchmarks/certification_boundary_fuzzer.cpp
    benchmarks/performance_cliff_audit.cpp
    benchmarks/random_expression_fuzzer.cpp)
target_link_libraries(mmCal.Benchmarks PRIVATE mmCal.Core)
target_include_directories(mmCal.Benchmarks PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/src"
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks")

file(GLOB_RECURSE MMCAL_TEST_SOURCES CONFIGURE_DEPENDS "tests/*.cpp")
add_executable(mmCal.Tests ${MMCAL_TEST_SOURCES})
target_sources(mmCal.Tests PRIVATE
    src/engine/circle_constraint_solver.cpp
    src/engine/engine_protocol.cpp
    src/engine/geometry_service.cpp
    src/engine/export_service.cpp)
target_link_libraries(mmCal.Tests PRIVATE mmCal.Core)
target_include_directories(mmCal.Tests PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/src"
    "${CMAKE_CURRENT_SOURCE_DIR}/tests")

set(MMCAL_TARGETS mmCal.Core mmCal mmCal.Engine mmCal.Tests mmCal.Benchmarks)

if(MSVC)
    foreach(target IN LISTS MMCAL_TARGETS)
        target_compile_options(${target} PRIVATE /W4 /utf-8)
        if(MMCAL_PARALLEL_COMPILE)
            target_compile_options(${target} PRIVATE /MP)
        endif()
    endforeach()

    # CAS評価は式木を再帰的に辿るため，MSVC既定の1 MiB stackでは深い正当入力でも不足し得る。
    # reserveだけを16 MiBへ広げ，commitはOS既定の増分commitへ任せる。
    foreach(target IN ITEMS mmCal mmCal.Engine mmCal.Tests mmCal.Benchmarks)
        target_link_options(${target} PRIVATE /STACK:16777216)
    endforeach()
else()
    foreach(target IN LISTS MMCAL_TARGETS)
        target_compile_options(${target} PRIVATE
            -Wall
            -Wextra
            -Wpedantic
            $<$<CONFIG:Release>:-O3>)
    endforeach()

    # 浮動小数点演算の意味を保つため，-ffast-mathは使用しない。
    if(MMCAL_NATIVE_OPTIMIZATION)
        foreach(target IN LISTS MMCAL_TARGETS)
            target_compile_options(${target} PRIVATE $<$<CONFIG:Release>:-march=native>)
        endforeach()
    endif()
endif()

if(MMCAL_ENABLE_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT MMCAL_IPO_SUPPORTED OUTPUT MMCAL_IPO_ERROR)
    if(MMCAL_IPO_SUPPORTED)
        foreach(target IN LISTS MMCAL_TARGETS)
            set_property(TARGET ${target} PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
        endforeach()
    else()
        message(WARNING "LTO/IPO is not supported by this toolchain: ${MMCAL_IPO_ERROR}")
    endif()
endif()

if(UNIX AND NOT APPLE AND MMCAL_LINUX_OUT_SUFFIX)
    set_target_properties(mmCal PROPERTIES OUTPUT_NAME "mmCal.out")
endif()

enable_testing()
foreach(group IN ITEMS numeric certification language algebra calculus functions semantics session geometry)
    add_test(NAME mmCal.Tests.${group} COMMAND mmCal.Tests --group ${group})
    set_tests_properties(mmCal.Tests.${group} PROPERTIES LABELS "internal;${group}")
endforeach()

# Python is optional for a C++ build; when present, CTest also covers public process contracts.
find_package(Python3 3.8 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    add_test(NAME mmCal.Tests.Runner
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/runner_contract_tests.py"
            --exe $<TARGET_FILE:mmCal.Tests>)
    set_tests_properties(mmCal.Tests.Runner PROPERTIES LABELS "runner;internal")
    add_test(NAME mmCal.BlackBox
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_set/tester.py"
            --exe $<TARGET_FILE:mmCal> --timeout 240)
    set_tests_properties(mmCal.BlackBox PROPERTIES LABELS "blackbox")
    add_test(NAME mmCal.BlackBox.Runner
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_set/runner_tests.py")
    set_tests_properties(mmCal.BlackBox.Runner PROPERTIES LABELS "runner;blackbox")
    add_test(NAME mmCal.CliAutomation
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_set/cli_automation_tests.py"
            --exe $<TARGET_FILE:mmCal>)
    set_tests_properties(mmCal.CliAutomation PROPERTIES LABELS "cli")
    add_test(NAME mmCal.EngineWorkflows
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/test_engine_workflows.py"
            --engine $<TARGET_FILE:mmCal.Engine>)
    set_tests_properties(mmCal.EngineWorkflows PROPERTIES LABELS "engine")
endif()
