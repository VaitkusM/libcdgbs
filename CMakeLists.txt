# The libgeom submodule requires 3.25 (this file itself: 3.16, for
# target_precompile_headers).
cmake_minimum_required(VERSION 3.25)
project(libcdgbs)

set(CMAKE_CXX_STANDARD 17)

# ---- Compiler Flags ----
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU")
  # Common warning and PIC flags
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wno-volatile -Wno-reorder -fPIC")

  # Debug build flags
  set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g -DDEBUG")
  if (NOT WIN32 AND NOT APPLE)
    # Enable AddressSanitizer on non-Windows platforms only
    set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=address -fno-omit-frame-pointer")
    set(CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG} -fsanitize=address -fno-omit-frame-pointer")
  endif()

  # Release build flags
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -g -DNDEBUG")
endif()

# ---- External Libraries ----

# Eigen (header-only)
include_directories(external/eigen)

set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)

# Triangle (build subdir with known output location)
set(TRIANGLE_SOURCE_DIR ${CMAKE_SOURCE_DIR}/external/Triangle)
set(TRIANGLE_BINARY_DIR ${CMAKE_BINARY_DIR}/triangle_build)
add_subdirectory(${TRIANGLE_SOURCE_DIR} ${TRIANGLE_BINARY_DIR})
# ---- After pulling in the libigl triangle subdir ----
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU")
  # Make the pointer→unsigned long casts only warnings
  target_compile_options(triangle PRIVATE -fpermissive)
  # Shewchuk's exact predicates need plain IEEE arithmetic. With GCC's
  # default floating-point contraction the triangulation does not terminate
  # (mergehulls / counterclockwiseadapt): seen with GCC 15 on arm64 for
  # every domain, and on x86-64 Linux for some.
  target_compile_options(triangle PRIVATE -ffp-contract=off)
endif()


set(LIBGEOM_SOURCE_DIR ${CMAKE_SOURCE_DIR}/external/libgeom)
set(OPENMESH_SOURCE_DIR ${CMAKE_SOURCE_DIR}/external/OpenMesh/src)

# Avoid building tools with Qt and custom macros

set(OPENMESH_BUILD_UNIT_TESTS OFF CACHE BOOL "" FORCE)
set(OPENMESH_BUILD_DECIMATER OFF CACHE BOOL "" FORCE)
set(OPENMESH_BUILD_NORMAL_DEVIATION OFF CACHE BOOL "" FORCE)
set(OPENMESH_BUILD_PYTHON_BINDINGS OFF CACHE BOOL "" FORCE)
set(OPENMESH_BUILD_APPS OFF CACHE BOOL "" FORCE)
set(OPENMESH_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(OPENMESH_BUILD_UTILS OFF CACHE BOOL "" FORCE)

# OpenMesh and libgeom
add_subdirectory(external/OpenMesh)
add_subdirectory(external/libgeom)


# ---- Your Library ----
include_directories(include)

file(GLOB_RECURSE LIBCDGBS_SRC "src/*.cpp")

add_library(libcdgbs STATIC ${LIBCDGBS_SRC})

# Precompiled headers for libcdgbs
# Include heavy template headers once for faster builds and lower memory usage
target_precompile_headers(libcdgbs PRIVATE
    <Eigen/Core>
    <OpenMesh/Core/IO/MeshIO.hh>
)

# 🔧 Add include paths for Triangle, including generated headers
target_include_directories(libcdgbs
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_SOURCE_DIR}
)

if(WIN32)
target_compile_definitions(libcdgbs PRIVATE NOMINMAX)
endif()


# 🔗 Link libraries
target_link_libraries(libcdgbs
    triangle
    OpenMeshCore
    OpenMeshTools
    geom
)

# ---- Test Executable ----
add_executable(libcdgbs_test tests/main_test.cpp)

# Precompiled headers for test executable
target_precompile_headers(libcdgbs_test PRIVATE
    <Eigen/Core>
    <OpenMesh/Core/IO/MeshIO.hh>
)

# 🔧 Also add include path for generated headers here
target_include_directories(libcdgbs_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)

if(WIN32)
target_compile_definitions(libcdgbs_test PRIVATE NOMINMAX)
endif()

target_link_libraries(libcdgbs_test libcdgbs)

# ---- Regression tests (ctest) ----
enable_testing()

add_executable(libcdgbs_h_widths_test tests/h_widths_test.cpp)
target_precompile_headers(libcdgbs_h_widths_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_h_widths_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_h_widths_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_h_widths_test libcdgbs)
add_test(NAME h_widths COMMAND libcdgbs_h_widths_test)

add_executable(libcdgbs_blend_params_test tests/blend_params_test.cpp)
target_precompile_headers(libcdgbs_blend_params_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_blend_params_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_blend_params_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_blend_params_test libcdgbs)
add_test(NAME blend_params COMMAND libcdgbs_blend_params_test)

add_executable(libcdgbs_periodic_test tests/periodic_test.cpp)
target_precompile_headers(libcdgbs_periodic_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_periodic_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_periodic_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_periodic_test libcdgbs)
add_test(NAME periodic COMMAND libcdgbs_periodic_test)

add_executable(libcdgbs_medial_template_test tests/medial_template_test.cpp)
target_precompile_headers(libcdgbs_medial_template_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_medial_template_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_medial_template_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_medial_template_test libcdgbs)
add_test(NAME medial_template COMMAND libcdgbs_medial_template_test)

add_executable(libcdgbs_base_refinement_test tests/base_refinement_test.cpp)
target_precompile_headers(libcdgbs_base_refinement_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_base_refinement_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_base_refinement_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_base_refinement_test libcdgbs)
add_test(NAME base_refinement COMMAND libcdgbs_base_refinement_test)

add_executable(libcdgbs_deformation_test tests/deformation_test.cpp)
target_precompile_headers(libcdgbs_deformation_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_deformation_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_deformation_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_deformation_test libcdgbs)
add_test(NAME deformation COMMAND libcdgbs_deformation_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_constrained_ribbon_test tests/constrained_ribbon_test.cpp)
target_precompile_headers(libcdgbs_constrained_ribbon_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_constrained_ribbon_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_constrained_ribbon_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_constrained_ribbon_test libcdgbs)
add_test(NAME constrained_ribbon COMMAND libcdgbs_constrained_ribbon_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_simple_domain_test tests/simple_domain_test.cpp)
target_precompile_headers(libcdgbs_simple_domain_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_simple_domain_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_simple_domain_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_simple_domain_test libcdgbs)
add_test(NAME simple_domain COMMAND libcdgbs_simple_domain_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_polygonal_domain_test tests/polygonal_domain_test.cpp)
target_precompile_headers(libcdgbs_polygonal_domain_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_polygonal_domain_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_polygonal_domain_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_polygonal_domain_test libcdgbs)
add_test(NAME polygonal_domain COMMAND libcdgbs_polygonal_domain_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_hole_test tests/hole_test.cpp)
target_precompile_headers(libcdgbs_hole_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_hole_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_hole_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_hole_test libcdgbs)
add_test(NAME hole COMMAND libcdgbs_hole_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_calibrated_test tests/calibrated_test.cpp)
target_precompile_headers(libcdgbs_calibrated_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_calibrated_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_calibrated_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_calibrated_test libcdgbs)
add_test(NAME calibrated COMMAND libcdgbs_calibrated_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_hole_sampling_test tests/hole_sampling_test.cpp)
target_precompile_headers(libcdgbs_hole_sampling_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_hole_sampling_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_hole_sampling_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_hole_sampling_test libcdgbs)
add_test(NAME hole_sampling COMMAND libcdgbs_hole_sampling_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_c2_merge_test tests/c2_merge_test.cpp)
target_precompile_headers(libcdgbs_c2_merge_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_c2_merge_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_c2_merge_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_c2_merge_test libcdgbs)
add_test(NAME c2_merge COMMAND libcdgbs_c2_merge_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_corner_compatibility_test tests/corner_compatibility_test.cpp)
target_precompile_headers(libcdgbs_corner_compatibility_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_corner_compatibility_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_corner_compatibility_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_corner_compatibility_test libcdgbs)
add_test(NAME corner_compatibility COMMAND libcdgbs_corner_compatibility_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)

add_executable(libcdgbs_reader_test tests/reader_test.cpp)
target_precompile_headers(libcdgbs_reader_test REUSE_FROM libcdgbs_test)
target_include_directories(libcdgbs_reader_test
    PRIVATE
        ${OPENMESH_SOURCE_DIR}
        ${LIBGEOM_SOURCE_DIR}
        ${TRIANGLE_BINARY_DIR}
)
if(WIN32)
target_compile_definitions(libcdgbs_reader_test PRIVATE NOMINMAX)
endif()
target_link_libraries(libcdgbs_reader_test libcdgbs)
add_test(NAME readers COMMAND libcdgbs_reader_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests)
# The readers are given damaged files: one that does not return is a failure.
set_tests_properties(readers PROPERTIES TIMEOUT 300)
