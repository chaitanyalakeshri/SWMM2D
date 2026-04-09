# CMakeLists.txt - CMake configuration file for SWMM2D (1D-2D flood modelling engine)

cmake_minimum_required (VERSION 3.10)

project(SWMM2D VERSION 5.2 LANGUAGES C)

# Hide ZERO_CHECK and ALL_BUILD clutter in Visual Studio
set(CMAKE_SUPPRESS_REGENERATION ON)
set_property(GLOBAL PROPERTY USE_FOLDERS ON)

# Add OpenMP package
find_package(OpenMP)
if(OpenMP_FOUND)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
endif()

if (MSVC)
# Set Visual Studio options:
#   /GL for whole program optimization
#   -MT for static link of runtime library functions
  set(CMAKE_C_FLAGS_RELEASE "/GL")
  add_definitions(-MT)
endif()

if (APPLE)
# Use relative paths for MacOS 
  set(INSTALL_NAME_DIR @executable_path/../lib)
  set(CMAKE_MACOSX_RPATH 1)
endif()

if (UNIX)
# Use relative paths for Linux 
  set(CMAKE_INSTALL_RPATH $ORIGIN)
  set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
endif()

# ============================================================================
# 1D Engine (EPA SWMM 5.2.4 - unmodified)
# ============================================================================

# Configure file groups for the 1D engine
file(GLOB SWMM_1D_SRC  ${PROJECT_SOURCE_DIR}/src/swmm5/*.c)
file(GLOB SWMM_1D_HDR  ${PROJECT_SOURCE_DIR}/src/swmm5/*.h)

# Exclude main.c from the library build
list(REMOVE_ITEM SWMM_1D_SRC "${PROJECT_SOURCE_DIR}/src/swmm5/main.c")

# Organize headers under a "Header Files" filter in VS
source_group("Header Files" FILES ${SWMM_1D_HDR})
source_group("Source Files"  FILES ${SWMM_1D_SRC})

# Configure the shared library
if(MSVC AND "${CMAKE_VS_PLATFORM_NAME}" MATCHES "(Win32)")
  message(STATUS "Configuring with swmm5.def mapping")
  add_library(swmm5 SHARED ${SWMM_1D_SRC} ${SWMM_1D_HDR} ${PROJECT_SOURCE_DIR}/src/swmm5/swmm5.def)
  set_source_files_properties(${PROJECT_SOURCE_DIR}/src/swmm5/swmm5.def PROPERTIES_HEADER_FILE_ONLY TRUE)

else()
  add_library(swmm5 SHARED ${SWMM_1D_SRC} ${SWMM_1D_HDR})
  find_library(MATH_LIBRARY m)
  if(MATH_LIBRARY)
    target_link_libraries(swmm5 PUBLIC ${MATH_LIBRARY})
  endif()
endif()

target_include_directories(swmm5 PUBLIC ${PROJECT_SOURCE_DIR}/src/swmm5)

# ============================================================================
# 2D Engine
# ============================================================================

# GPU backend selection: opencl (default) or none (CPU-only fallback)
option(SWMM2D_GPU_BACKEND "GPU compute backend: opencl, none" "opencl")

# --- OpenCL setup (dynamic loading — only headers needed at build time) ---
if(SWMM2D_GPU_BACKEND STREQUAL "opencl")
    find_package(OpenCL)
    if(OpenCL_FOUND)
        message(STATUS "OpenCL headers found: ${OpenCL_INCLUDE_DIRS}")
        set(SWMM2D_HAS_OPENCL TRUE)
    else()
        # Try the Khronos OpenCL headers as a fallback
        find_path(OPENCL_HEADER_DIR CL/cl.h
            PATHS
                "$ENV{CUDA_PATH}/include"
                "/usr/include"
                "/usr/local/include"
        )
        if(OPENCL_HEADER_DIR)
            message(STATUS "OpenCL headers found at: ${OPENCL_HEADER_DIR}")
            set(OpenCL_INCLUDE_DIRS "${OPENCL_HEADER_DIR}")
            set(SWMM2D_HAS_OPENCL TRUE)
        else()
            message(WARNING "OpenCL headers not found — building without GPU support. "
                            "Install the Khronos OpenCL SDK or CUDA Toolkit for GPU support.")
            set(SWMM2D_HAS_OPENCL FALSE)
        endif()
    endif()
else()
    set(SWMM2D_HAS_OPENCL FALSE)
endif()

# --- Collect 2D sources ---
file(GLOB SWMM_2D_SRC   ${PROJECT_SOURCE_DIR}/src/swmm2d/*.c)
file(GLOB SWMM_2D_HDR   ${PROJECT_SOURCE_DIR}/src/swmm2d/*.h)

# Exclude CLI entry points from the library
list(REMOVE_ITEM SWMM_2D_SRC "${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen_cli.c")
list(REMOVE_ITEM SWMM_2D_SRC "${PROJECT_SOURCE_DIR}/src/swmm2d/coupling_cli.c")
file(GLOB SWMM_2D_GPU_SRC  ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu/*.c)
file(GLOB SWMM_2D_GPU_HDR  ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu/*.h)
file(GLOB SWMM_2D_MESH_SRC ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/*.c)
file(GLOB SWMM_2D_MESH_HDR ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/*.h)
file(GLOB SWMM_2D_IO_SRC      ${PROJECT_SOURCE_DIR}/src/swmm2d/io/*.c)
file(GLOB SWMM_2D_IO_HDR      ${PROJECT_SOURCE_DIR}/src/swmm2d/io/*.h)
file(GLOB SWMM_2D_SOLVER_SRC  ${PROJECT_SOURCE_DIR}/src/swmm2d/solver/*.c)
file(GLOB SWMM_2D_SOLVER_HDR  ${PROJECT_SOURCE_DIR}/src/swmm2d/solver/*.h)
file(GLOB SWMM_2D_COUPLING_SRC  ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling/*.c)
file(GLOB SWMM_2D_COUPLING_HDR  ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling/*.h)

# --- Mesh Generation (optional, requires GDAL) ---
option(SWMM2D_MESH_GENERATION "Enable built-in mesh generation" ON)

if(SWMM2D_MESH_GENERATION)
    find_package(GDAL CONFIG)
    if(GDAL_FOUND)
        message(STATUS "GDAL found — mesh generation enabled")
        file(GLOB SWMM_2D_MESHGEN_SRC ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/*.c)
        file(GLOB SWMM_2D_MESHGEN_HDR ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/*.h)

        # Exact predicate compiler flags (prevent FMA breaking TwoProduct)
        if(EXISTS "${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/predicates.c")
            if(MSVC)
                set_source_files_properties(
                    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/predicates.c
                    PROPERTIES COMPILE_OPTIONS "/fp:strict"
                )
            else()
                set_source_files_properties(
                    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/predicates.c
                    PROPERTIES COMPILE_OPTIONS "-ffp-contract=off"
                )
            endif()
        endif()
    else()
        message(WARNING "GDAL not found — mesh generation disabled (stubs will be used)")
        set(SWMM2D_MESH_GENERATION OFF)
        # Include stub sources so meshgen_cli symbols resolve without GDAL.
        # meshgen_log.c is always included: meshgen.h now includes meshgen_log.h
        # so all consumers need the log API regardless of GDAL availability.
        set(SWMM_2D_MESHGEN_SRC
            ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen.c
            ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen_log.c
            ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/mesh_to_shp.c)
        set(SWMM_2D_MESHGEN_HDR
            ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen.h
            ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen_log.h
            ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/mesh_to_shp.h)
    endif()
else()
    # Include stub sources so meshgen_cli symbols resolve.
    # meshgen_log.c is always included (see above).
    set(SWMM_2D_MESHGEN_SRC
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen.c
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen_log.c
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/mesh_to_shp.c)
    set(SWMM_2D_MESHGEN_HDR
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen.h
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen_log.h
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/mesh_to_shp.h)
endif()

# Combine all 2D sources
set(SWMM_2D_ALL_SRC ${SWMM_2D_SRC} ${SWMM_2D_GPU_SRC} ${SWMM_2D_MESH_SRC} ${SWMM_2D_IO_SRC} ${SWMM_2D_SOLVER_SRC} ${SWMM_2D_COUPLING_SRC} ${SWMM_2D_MESHGEN_SRC})
set(SWMM_2D_ALL_HDR ${SWMM_2D_HDR} ${SWMM_2D_GPU_HDR} ${SWMM_2D_MESH_HDR} ${SWMM_2D_IO_HDR} ${SWMM_2D_SOLVER_HDR} ${SWMM_2D_COUPLING_HDR} ${SWMM_2D_MESHGEN_HDR})

# VS source groups
source_group("Source Files"            FILES ${SWMM_2D_SRC})
source_group("Header Files"            FILES ${SWMM_2D_HDR})
source_group("GPU\\Source Files"       FILES ${SWMM_2D_GPU_SRC})
source_group("GPU\\Header Files"       FILES ${SWMM_2D_GPU_HDR})
source_group("Mesh\\Source Files"      FILES ${SWMM_2D_MESH_SRC})
source_group("Mesh\\Header Files"      FILES ${SWMM_2D_MESH_HDR})
source_group("IO\\Source Files"        FILES ${SWMM_2D_IO_SRC})
source_group("IO\\Header Files"        FILES ${SWMM_2D_IO_HDR})
source_group("Solver\\Source Files"    FILES ${SWMM_2D_SOLVER_SRC})
source_group("Solver\\Header Files"    FILES ${SWMM_2D_SOLVER_HDR})
source_group("Coupling\\Source Files"  FILES ${SWMM_2D_COUPLING_SRC})
source_group("Coupling\\Header Files"  FILES ${SWMM_2D_COUPLING_HDR})
source_group("MeshGen\\Source Files"   FILES ${SWMM_2D_MESHGEN_SRC})
source_group("MeshGen\\Header Files"   FILES ${SWMM_2D_MESHGEN_HDR})

# Build 2D library only if there are source files
list(LENGTH SWMM_2D_ALL_SRC SWMM_2D_SRC_COUNT)
if(SWMM_2D_SRC_COUNT GREATER 0)
    add_library(swmm2d STATIC ${SWMM_2D_ALL_SRC} ${SWMM_2D_ALL_HDR})

    target_include_directories(swmm2d
        PUBLIC  ${PROJECT_SOURCE_DIR}/src/swmm2d
        PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu
        PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh
        PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/io
        PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/solver
        PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling
        PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen
    )

    target_link_libraries(swmm2d PUBLIC swmm5)

    if(SWMM2D_HAS_OPENCL)
        target_compile_definitions(swmm2d PRIVATE SWMM2D_USE_OPENCL)
        target_include_directories(swmm2d PRIVATE ${OpenCL_INCLUDE_DIRS})
        # No link to OpenCL library — loaded dynamically at runtime.
        # On POSIX we need libdl for dlopen/dlsym.
        if(UNIX)
            target_link_libraries(swmm2d PRIVATE ${CMAKE_DL_LIBS})
        endif()
    endif()

    if(SWMM2D_MESH_GENERATION)
        target_compile_definitions(swmm2d PRIVATE SWMM2D_MESH_GENERATION)
        target_link_libraries(swmm2d PRIVATE GDAL::GDAL)
    endif()

    if(NOT MSVC)
        find_library(MATH_LIBRARY m)
        if(MATH_LIBRARY)
            target_link_libraries(swmm2d PRIVATE ${MATH_LIBRARY})
        endif()
    endif()
endif()

# ============================================================================
# Command line executable
# ============================================================================

add_executable(runswmm
    ${PROJECT_SOURCE_DIR}/src/swmm5/main.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen_cli.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling_cli.c
)
target_include_directories(runswmm PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(runswmm swmm5)
if(TARGET swmm2d)
    target_link_libraries(runswmm swmm2d)
else()
    # Link meshgen stubs directly when swmm2d library is not built
    target_sources(runswmm PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen.c)
    target_include_directories(runswmm PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d)
endif()

# --- Copy runtime dependencies to build output ---
if(MSVC AND SWMM2D_MESH_GENERATION AND GDAL_FOUND)
    # Determine vcpkg installed directory
    if(DEFINED VCPKG_INSTALLED_DIR)
        set(_vcpkg_root "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}")
    elseif(DEFINED CMAKE_TOOLCHAIN_FILE)
        get_filename_component(_vcpkg_base "${CMAKE_TOOLCHAIN_FILE}/../../installed" ABSOLUTE)
        set(_vcpkg_root "${_vcpkg_base}/x64-windows")
    endif()

    if(EXISTS "${_vcpkg_root}/bin")
        # Copy all dependency DLLs next to runswmm.exe
        file(GLOB _vcpkg_dlls "${_vcpkg_root}/bin/*.dll")
        foreach(_dll ${_vcpkg_dlls})
            add_custom_command(TARGET runswmm POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    "${_dll}" "$<TARGET_FILE_DIR:runswmm>"
            )
        endforeach()

        # Copy PROJ data (proj.db) to a "proj" subdirectory next to runswmm.exe
        if(EXISTS "${_vcpkg_root}/share/proj/proj.db")
            add_custom_command(TARGET runswmm POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E make_directory "$<TARGET_FILE_DIR:runswmm>/proj"
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    "${_vcpkg_root}/share/proj/proj.db" "$<TARGET_FILE_DIR:runswmm>/proj/proj.db"
            )
        endif()
    endif()
endif()

# ============================================================================
# Tests
# ============================================================================

enable_testing()

# Mesh module tests
add_executable(test_mesh
    ${PROJECT_SOURCE_DIR}/tests/test_mesh.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/mesh.c
)
target_include_directories(test_mesh PRIVATE ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh)
add_test(NAME test_mesh COMMAND test_mesh)

# Mesh reader tests
add_executable(test_mesh_reader
    ${PROJECT_SOURCE_DIR}/tests/test_mesh_reader.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/mesh.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/io/mesh_reader.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/unit_convert.c
)
target_include_directories(test_mesh_reader PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh
    ${PROJECT_SOURCE_DIR}/src/swmm2d/io
)
# Tests run from project root so test data paths resolve correctly
add_test(NAME test_mesh_reader COMMAND test_mesh_reader WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})

# Delaunay mesh generator tests
add_executable(test_delaunay
    ${PROJECT_SOURCE_DIR}/tests/test_delaunay.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/delaunay_core.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen_delaunay.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/predicates.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/mesh.c
)
target_include_directories(test_delaunay PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh
    ${PROJECT_SOURCE_DIR}/src/swmm2d
)
target_compile_definitions(test_delaunay PRIVATE SWMM2D_MESH_GENERATION)
if(MSVC)
    target_compile_definitions(test_delaunay PRIVATE _CRT_SECURE_NO_WARNINGS)
    set_source_files_properties(
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/predicates.c
        PROPERTIES COMPILE_OPTIONS "/fp:strict"
    )
endif()
if(NOT MSVC)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        target_link_libraries(test_delaunay PRIVATE ${MATH_LIBRARY})
    endif()
    set_source_files_properties(
        ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/predicates.c
        PROPERTIES COMPILE_OPTIONS "-ffp-contract=off"
    )
endif()
set_target_properties(test_delaunay PROPERTIES FOLDER "Tests")
add_test(NAME test_delaunay COMMAND test_delaunay)

# Result writer tests (no GPU needed)
add_executable(test_result_writer
    ${PROJECT_SOURCE_DIR}/tests/test_result_writer.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/io/result_writer.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/unit_convert.c
)
target_include_directories(test_result_writer PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d
    ${PROJECT_SOURCE_DIR}/src/swmm2d/io
)
add_test(NAME test_result_writer COMMAND test_result_writer)

# Solver tests (requires OpenCL)
if(SWMM2D_HAS_OPENCL)
    add_executable(test_solver
        ${PROJECT_SOURCE_DIR}/tests/test_solver.c
        ${PROJECT_SOURCE_DIR}/src/swmm2d/solver/solver.c
        ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/mesh.c
        ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu/gpu_opencl.c
        ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu/opencl_loader.c
    )
    target_include_directories(test_solver PRIVATE
        ${PROJECT_SOURCE_DIR}/src/swmm2d/solver
        ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh
        ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu
        ${OpenCL_INCLUDE_DIRS}
    )
    target_compile_definitions(test_solver PRIVATE SWMM2D_USE_OPENCL)
    # No link to OpenCL — loaded dynamically at runtime
    if(UNIX)
        target_link_libraries(test_solver PRIVATE ${CMAKE_DL_LIBS})
    endif()
    if(NOT MSVC)
        find_library(MATH_LIBRARY m)
        if(MATH_LIBRARY)
            target_link_libraries(test_solver PRIVATE ${MATH_LIBRARY})
        endif()
    endif()
    add_test(NAME test_solver COMMAND test_solver)
    set_target_properties(test_solver PROPERTIES FOLDER "Tests")
endif()

# Solver tests (CPU fallback — always builds, no OpenCL dependency)
add_executable(test_solver_cpu
    ${PROJECT_SOURCE_DIR}/tests/test_solver_cpu.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/solver/solver.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/mesh.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu/gpu_cpu.c
)
target_include_directories(test_solver_cpu PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d/solver
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh
    ${PROJECT_SOURCE_DIR}/src/swmm2d/gpu
)
# Do NOT define SWMM2D_USE_OPENCL — forces CPU backend
if(NOT MSVC)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        target_link_libraries(test_solver_cpu PRIVATE ${MATH_LIBRARY})
    endif()
endif()
if(MSVC)
    target_compile_definitions(test_solver_cpu PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
set_target_properties(test_solver_cpu PROPERTIES FOLDER "Tests")
add_test(NAME test_solver_cpu COMMAND test_solver_cpu)

# Unit conversion tests
add_executable(test_unit_convert
    ${PROJECT_SOURCE_DIR}/tests/test_unit_convert.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/unit_convert.c
)
target_include_directories(test_unit_convert PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d
)
if(MSVC)
    target_compile_definitions(test_unit_convert PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
set_target_properties(test_unit_convert PROPERTIES FOLDER "Tests")
add_test(NAME test_unit_convert COMMAND test_unit_convert)

# Exchange equation tests
add_executable(test_exchange
    ${PROJECT_SOURCE_DIR}/tests/test_exchange.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling/exchange.c
)
target_include_directories(test_exchange PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling
)
if(NOT MSVC)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        target_link_libraries(test_exchange PRIVATE ${MATH_LIBRARY})
    endif()
endif()
if(MSVC)
    target_compile_definitions(test_exchange PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
set_target_properties(test_exchange PROPERTIES FOLDER "Tests")
add_test(NAME test_exchange COMMAND test_exchange)

# Spatial map tests
add_executable(test_spatial_map
    ${PROJECT_SOURCE_DIR}/tests/test_spatial_map.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling/spatial_map.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh/mesh.c
)
target_include_directories(test_spatial_map PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh
)
if(NOT MSVC)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        target_link_libraries(test_spatial_map PRIVATE ${MATH_LIBRARY})
    endif()
endif()
if(MSVC)
    target_compile_definitions(test_spatial_map PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
set_target_properties(test_spatial_map PROPERTIES FOLDER "Tests")
add_test(NAME test_spatial_map COMMAND test_spatial_map)

# Config parser tests
add_executable(test_config_parser
    ${PROJECT_SOURCE_DIR}/tests/test_config_parser.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling/config_parser.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling/exchange.c
)
target_include_directories(test_config_parser PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d/coupling
)
if(NOT MSVC)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        target_link_libraries(test_config_parser PRIVATE ${MATH_LIBRARY})
    endif()
endif()
if(MSVC)
    target_compile_definitions(test_config_parser PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
set_target_properties(test_config_parser PROPERTIES FOLDER "Tests")
add_test(NAME test_config_parser COMMAND test_config_parser WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})

# Suppress MSVC security warnings for test builds
if(MSVC)
    target_compile_definitions(test_mesh PRIVATE _CRT_SECURE_NO_WARNINGS)
    target_compile_definitions(test_mesh_reader PRIVATE _CRT_SECURE_NO_WARNINGS)
    target_compile_definitions(test_result_writer PRIVATE _CRT_SECURE_NO_WARNINGS)
    if(SWMM2D_HAS_OPENCL)
        target_compile_definitions(test_solver PRIVATE _CRT_SECURE_NO_WARNINGS)
    endif()
endif()

# Meshgen log and validate tests (no GDAL dependency)
add_executable(test_meshgen_log
    ${PROJECT_SOURCE_DIR}/tests/test_meshgen_log.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen_log.c
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen/meshgen_validate.c
)
target_include_directories(test_meshgen_log PRIVATE
    ${PROJECT_SOURCE_DIR}/src/swmm2d/meshgen
    ${PROJECT_SOURCE_DIR}/src/swmm2d/mesh
    ${PROJECT_SOURCE_DIR}/src/swmm2d
)
target_compile_definitions(test_meshgen_log PRIVATE SWMM2D_MESH_GENERATION)
if(MSVC)
    target_compile_definitions(test_meshgen_log PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
if(NOT MSVC)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        target_link_libraries(test_meshgen_log PRIVATE ${MATH_LIBRARY})
    endif()
endif()
set_target_properties(test_meshgen_log PROPERTIES FOLDER "Tests")
add_test(NAME test_meshgen_log COMMAND test_meshgen_log)

# Coordinate diagnostic tool (temporary)
if(SWMM2D_MESH_GENERATION AND GDAL_FOUND)
    add_executable(diag_coords ${PROJECT_SOURCE_DIR}/tests/diag_coords.c)
    target_link_libraries(diag_coords PRIVATE GDAL::GDAL)
    if(MSVC)
        target_compile_definitions(diag_coords PRIVATE _CRT_SECURE_NO_WARNINGS)
    endif()
    set_target_properties(diag_coords PROPERTIES FOLDER "Tests")
endif()

# Organize tests in VS
set_target_properties(test_mesh PROPERTIES FOLDER "Tests")
set_target_properties(test_mesh_reader PROPERTIES FOLDER "Tests")
set_target_properties(test_result_writer PROPERTIES FOLDER "Tests")

# ============================================================================
# Project Files (visible in VS Solution Explorer but not compiled)
# ============================================================================

file(GLOB_RECURSE PROJECT_DOCS   ${PROJECT_SOURCE_DIR}/docs/*.txt
                                  ${PROJECT_SOURCE_DIR}/docs/*.md
                                  ${PROJECT_SOURCE_DIR}/docs/*.py
                                  ${PROJECT_SOURCE_DIR}/docs/*.h
                                  ${PROJECT_SOURCE_DIR}/docs/*.inp
                                  ${PROJECT_SOURCE_DIR}/docs/*.ini)
set(PROJECT_ROOT_FILES
    ${PROJECT_SOURCE_DIR}/CLAUDE.md
    ${PROJECT_SOURCE_DIR}/README.md
    ${PROJECT_SOURCE_DIR}/LICENSE
    ${PROJECT_SOURCE_DIR}/CMakeLists.txt
    ${PROJECT_SOURCE_DIR}/.gitignore
)

# Create folder filters matching the actual directory structure
foreach(_file IN LISTS PROJECT_DOCS)
    file(RELATIVE_PATH _rel "${PROJECT_SOURCE_DIR}" "${_file}")
    get_filename_component(_dir "${_rel}" DIRECTORY)
    string(REPLACE "/" "\\" _group "${_dir}")
    source_group("${_group}" FILES "${_file}")
endforeach()
source_group("" FILES ${PROJECT_ROOT_FILES})

add_custom_target(ProjectFiles SOURCES ${PROJECT_ROOT_FILES} ${PROJECT_DOCS})

# ============================================================================
# Organize targets into folders in VS Solution Explorer
# ============================================================================

set_target_properties(swmm5      PROPERTIES FOLDER "Engine")
set_target_properties(runswmm    PROPERTIES FOLDER "Engine")
if(TARGET swmm2d)
    set_target_properties(swmm2d PROPERTIES FOLDER "Engine")
endif()
set_target_properties(ProjectFiles PROPERTIES FOLDER "Project")
