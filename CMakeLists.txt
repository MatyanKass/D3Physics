cmake_minimum_required(VERSION 3.22)
project(D3Physics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Tests and benchmarks are on when D3Physics is the top-level project, off when it is
# pulled into Kinex / D3Graphics with add_subdirectory or FetchContent.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(D3PHYSICS_TOP ON)
else()
  set(D3PHYSICS_TOP OFF)
endif()
option(D3PHYSICS_BUILD_TESTS "Build D3Physics tests" ${D3PHYSICS_TOP})
option(D3PHYSICS_BUILD_BENCH "Build D3Physics benchmarks" ${D3PHYSICS_TOP})

# ---- Determinism flags (plan, section 6) ------------------------------------------
# The same input must give bit-identical results on Windows x64, Linux x64 and Android
# arm64. That needs: no fast-math, and no fused multiply-add appearing on one CPU but not
# another. PUBLIC, because header-only solver code compiled into the user's targets must
# follow the same rules. tests/test_detmath.cpp checks that the flags took effect.
function(d3_determinism target)
  if(MSVC)
    # /fp:precise does not contract a*b+c into FMA in Visual Studio 2022 and later.
    target_compile_options(${target} PUBLIC /fp:precise)
    # sources and tests contain Russian, Ukrainian and Chinese words (controller.cpp)
    target_compile_options(${target} PUBLIC /utf-8)
    target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
  else()
    target_compile_options(${target} PUBLIC -ffp-contract=off -fno-fast-math)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(i.86|x86)$")
      target_compile_options(${target} PUBLIC -msse2 -mfpmath=sse)  # no x87 extended precision
    endif()
  endif()
endfunction()

function(d3_warnings target)
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4)
  else()
    target_compile_options(${target} PRIVATE -Wall -Wextra)
  endif()
endfunction()

# ---- Engine -----------------------------------------------------------------------
# d3core is shared by the D3 family (same headers as in D3Graphics). If the parent
# project already defines it, that one is used.
if(NOT TARGET d3core)
  add_library(d3core INTERFACE)
  target_include_directories(d3core INTERFACE d3core/include)
endif()

if(NOT TARGET d3physics)
  find_package(Threads REQUIRED)
  # every file of the 3D part belongs to the library: a new module needs no edit here
  file(GLOB D3P_3D_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/d3physics/src/d3/*.cpp)
  list(SORT D3P_3D_SOURCES)
  file(GLOB D3P_2D_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/d3physics/src/d2/*.cpp)
  list(SORT D3P_2D_SOURCES)
  add_library(d3physics STATIC
    d3core/src/parallel.cpp
    d3core/src/jobs.cpp
    d3physics/src/water.cpp
    ${D3P_2D_SOURCES}
    ${D3P_3D_SOURCES}
    d3physics/src/sound.cpp
    d3physics/src/chem.cpp
    d3physics/src/elec.cpp
    d3physics/src/controller.cpp
    d3physics/src/cells/cell_world.cpp
    d3physics/src/cells/cell_bodies.cpp
    d3physics/src/cells/cell_io.cpp
    d3physics/src/cells/presets.cpp
    d3physics/src/view.cpp
    d3physics/src/c_api.cpp)
  target_link_libraries(d3physics PUBLIC Threads::Threads)
  target_include_directories(d3physics PUBLIC d3physics/include)
  target_link_libraries(d3physics PUBLIC d3core)
  d3_determinism(d3physics)
  d3_warnings(d3physics)
endif()

# ---- Tests ------------------------------------------------------------------------
if(D3PHYSICS_BUILD_TESTS)
  enable_testing()
  # tests/test_*3d*.cpp are found by themselves
  file(GLOB D3P_3D_TESTS CONFIGURE_DEPENDS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/tests ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_*3d*.cpp)
  list(TRANSFORM D3P_3D_TESTS REPLACE "^test_(.*)\\.cpp$" "\\1")
  foreach(T ${D3P_3D_TESTS} detmath registry water determinism world2d world2d_more world2d_solver joints2d particles wind light sound chem elec controller cells cell_bodies cell_io view c_api integration)
    add_executable(d3p_test_${T} tests/test_${T}.cpp)
    target_link_libraries(d3p_test_${T} PRIVATE d3physics)
    d3_warnings(d3p_test_${T})
    if(T STREQUAL "water")  # the slow one: its parts run side by side
      foreach(PART RANGE 1 9)
        add_test(NAME water_${PART} COMMAND d3p_test_water ${PART})
      endforeach()
    else()
      add_test(NAME ${T} COMMAND d3p_test_${T})
    endif()
  endforeach()
  if(TEST jobs3d)   # it times loops: other tests beside it take the cores it measures
    set_tests_properties(jobs3d PROPERTIES RUN_SERIAL TRUE)
  endif()
endif()

# ---- Examples ---------------------------------------------------------------------
if(D3PHYSICS_TOP)
  add_executable(d3p_gallery examples/gallery.cpp)
  target_link_libraries(d3p_gallery PRIVATE d3physics)
  add_executable(d3p_start3d examples/start3d.cpp)
  target_link_libraries(d3p_start3d PRIVATE d3physics)
  d3_warnings(d3p_start3d)
endif()

# ---- Benchmarks -------------------------------------------------------------------
if(D3PHYSICS_BUILD_BENCH)
  add_executable(d3p_bench_water bench/bench_water.cpp)
  target_link_libraries(d3p_bench_water PRIVATE d3physics)
  add_executable(d3p_bench_world2d bench/bench_world2d.cpp)
  target_link_libraries(d3p_bench_world2d PRIVATE d3physics)
  file(GLOB D3P_3D_BENCH CONFIGURE_DEPENDS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/bench ${CMAKE_CURRENT_SOURCE_DIR}/bench/bench_*3d*.cpp)
  foreach(F ${D3P_3D_BENCH})
    string(REGEX REPLACE "^bench_(.*)\\.cpp$" "\\1" B ${F})
    add_executable(d3p_bench_${B} bench/bench_${B}.cpp)
    target_link_libraries(d3p_bench_${B} PRIVATE d3physics)
  endforeach()
  add_executable(d3p_bench_cells bench/bench_cells.cpp)
  target_link_libraries(d3p_bench_cells PRIVATE d3physics)
  add_executable(d3p_bench_chem bench/bench_chem.cpp)
  target_link_libraries(d3p_bench_chem PRIVATE d3physics)
endif()
