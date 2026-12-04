# CySkalyr versus - performance comparison with other C++ math libraries.
#
# A standalone project, not part of the CySkalyr build: it links the INSTALLED CySkalyr package
# (as an application would) and the other libraries from source checkouts. run.py fetches those
# checkouts at pinned revisions, configures, builds and runs everything; see README.md.
#
# Every library is compiled with its own recommended / default options; CySkalyr with the options
# its CMake target propagates (no contraction into FMA, for reproducible results).
cmake_minimum_required(VERSION 3.24)
project(CySkalyrVersus LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(VS_ISA "sse2" CACHE STRING "Instruction set of the whole build: sse2 (baseline x86-64), avx2 (x86-64-v3, with FMA) or avx512 (x86-64-v4)")
set(VS_DEPS_DIR "" CACHE PATH "Folder holding the checkouts (glm, JoltPhysics, DirectXMath, rtm, eigen, lyah, fpm)")
set(VS_LIBDECIMAL_PREFIX "" CACHE PATH "Install prefix of libdecimal (optional, built by run.py)")

if(VS_ISA STREQUAL "avx2")
    if(MSVC)
        add_compile_options(/arch:AVX2)
    else()
        add_compile_options(-march=x86-64-v3)
    endif()
elseif(VS_ISA STREQUAL "avx512")
    if(MSVC)
        add_compile_options(/arch:AVX512)
    else()
        add_compile_options(-march=x86-64-v4)
    endif()
endif()
set(VS_WIDE_ISA OFF)
if(VS_ISA STREQUAL "avx2" OR VS_ISA STREQUAL "avx512")
    set(VS_WIDE_ISA ON)
endif()
if(MSVC)
    add_compile_options(/O2 /Ob3 /permissive- /Zc:__cplusplus /utf-8 /EHsc /W1)
else()
    add_compile_options(-O2 -Wno-ignored-attributes -Wno-psabi)
endif()

find_package(CySkalyr 0.10 CONFIG REQUIRED)

# The harness: inputs and references must have the same bits in every build.
add_library(vs_harness STATIC src/Harness.cpp)
target_include_directories(vs_harness PUBLIC src)
if(MSVC AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    target_compile_options(vs_harness PRIVATE /fp:precise)
elseif(MSVC)
    target_compile_options(vs_harness PRIVATE /fp:precise /clang:-ffp-contract=off)
else()
    target_compile_options(vs_harness PRIVATE -ffp-contract=off -fno-fast-math)
endif()

set(VS_TARGETS "")
function(vs_add name source)
    add_executable(vs_${name} ${source})
    target_link_libraries(vs_${name} PRIVATE vs_harness ${ARGN})
    set(VS_TARGETS ${VS_TARGETS} vs_${name} PARENT_SCOPE)
endfunction()

# ---- CySkalyr ---------------------------------------------------------------------------------------
vs_add(cyskalyr src/LibCySkalyr.cpp CySkalyr::CySkalyr)
# Work-around for packages up to 0.10.0, whose exported options give clang-cl "-ffp-contract=off",
# which it ignores, instead of "/clang:-ffp-contract=off" (see FINDINGS.md): without it clang-cl
# contracts CySkalyr's inline code into FMA with AVX2. A fixed package marks its target.
get_target_property(_vs_fp_contract_fixed CySkalyr::CySkalyr CYSKALYR_FP_CONTRACT_DONE)
if(MSVC AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang" AND NOT _vs_fp_contract_fixed)
    message(STATUS "versus: CySkalyr package without the clang-cl fix, adding /clang:-ffp-contract=off")
    target_compile_options(vs_cyskalyr PRIVATE /clang:-ffp-contract=off)
endif()

if(VS_DEPS_DIR)
    # ---- GLM (default configuration, then with its SIMD code paths) ---------------------------------
    if(EXISTS ${VS_DEPS_DIR}/glm/glm/glm.hpp)
        vs_add(glm src/LibGlm.cpp)
        target_include_directories(vs_glm SYSTEM PRIVATE ${VS_DEPS_DIR}/glm)
        vs_add(glm_simd src/LibGlm.cpp)
        target_include_directories(vs_glm_simd SYSTEM PRIVATE ${VS_DEPS_DIR}/glm)
        target_compile_definitions(vs_glm_simd PRIVATE GLM_FORCE_INTRINSICS GLM_FORCE_DEFAULT_ALIGNED_GENTYPES
                                                       VS_GLM_SIMD=1)
    endif()

    # ---- Jolt Physics math (header part only), default and cross-platform deterministic ----------------
    if(EXISTS ${VS_DEPS_DIR}/JoltPhysics/Jolt/Jolt.h)
        vs_add(jolt src/LibJolt.cpp)
        target_include_directories(vs_jolt SYSTEM PRIVATE ${VS_DEPS_DIR}/JoltPhysics)
        vs_add(jolt_det src/LibJolt.cpp)
        target_include_directories(vs_jolt_det SYSTEM PRIVATE ${VS_DEPS_DIR}/JoltPhysics)
        target_compile_definitions(vs_jolt_det PRIVATE JPH_CROSS_PLATFORM_DETERMINISTIC VS_JOLT_DET=1)
        # The floating-point options of Jolt's own Build/CMakeLists.txt: /fp:fast for MSVC by default,
        # /fp:precise when deterministic; elsewhere contraction into FMA only when FMA is used and
        # the build is not deterministic.
        if(MSVC AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
            target_compile_options(vs_jolt PRIVATE /fp:fast)
            target_compile_options(vs_jolt_det PRIVATE /fp:precise)
        elseif(MSVC)
            target_compile_options(vs_jolt_det PRIVATE /clang:-ffp-contract=off)
        else()
            if(VS_WIDE_ISA)
                target_compile_options(vs_jolt PRIVATE -ffp-contract=fast)
            else()
                target_compile_options(vs_jolt PRIVATE -ffp-contract=off)
            endif()
            target_compile_options(vs_jolt_det PRIVATE -ffp-contract=off)
        endif()
    endif()

    # ---- DirectXMath ----------------------------------------------------------------------------------
    if(EXISTS ${VS_DEPS_DIR}/DirectXMath/Inc/DirectXMath.h)
        vs_add(directxmath src/LibDirectXMath.cpp)
        target_include_directories(vs_directxmath SYSTEM PRIVATE ${VS_DEPS_DIR}/DirectXMath/Inc)
        if(NOT WIN32)
            target_include_directories(vs_directxmath SYSTEM PRIVATE src/sal) # empty SAL annotations
        endif()
    endif()

    # ---- Realtime Math (rtm) --------------------------------------------------------------------------
    if(EXISTS ${VS_DEPS_DIR}/rtm/includes/rtm/math.h)
        vs_add(rtm src/LibRtm.cpp)
        target_include_directories(vs_rtm SYSTEM PRIVATE ${VS_DEPS_DIR}/rtm/includes)
    endif()

    # ---- Eigen ----------------------------------------------------------------------------------------
    if(EXISTS ${VS_DEPS_DIR}/eigen/Eigen/Dense)
        vs_add(eigen src/LibEigen.cpp)
        target_include_directories(vs_eigen SYSTEM PRIVATE ${VS_DEPS_DIR}/eigen)
    endif()

    # ---- lyah (x86 only: SSE3 intrinsics) -------------------------------------------------------------
    if(EXISTS ${VS_DEPS_DIR}/lyah/lyah/lyah.hpp AND CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
        vs_add(lyah src/LibLyah.cpp)
        target_include_directories(vs_lyah SYSTEM PRIVATE ${VS_DEPS_DIR}/lyah)
        # lyah needs SSE3 at least: the baseline build gives it SSE3 (MSVC has no such switch and
        # emits SSE3 intrinsics anyway).
        if(NOT VS_WIDE_ISA)
            if(MSVC AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
                target_compile_options(vs_lyah PRIVATE /clang:-msse3)
            elseif(NOT MSVC)
                target_compile_options(vs_lyah PRIVATE -msse3)
            endif()
        endif()
    endif()

    # ---- fpm (fixed point, scalar functions only) -----------------------------------------------------
    if(EXISTS ${VS_DEPS_DIR}/fpm/include/fpm/math.hpp)
        vs_add(fpm src/LibFpm.cpp)
        target_include_directories(vs_fpm SYSTEM PRIVATE ${VS_DEPS_DIR}/fpm/include)
    endif()
endif()

# ---- libdecimal (decimal floating point, scalar functions only, C++23) --------------------------------
if(VS_LIBDECIMAL_PREFIX)
    list(APPEND CMAKE_PREFIX_PATH ${VS_LIBDECIMAL_PREFIX})
    find_package(libdecimal CONFIG REQUIRED)
    vs_add(libdecimal src/LibDecimal.cpp libdecimal::libdecimal)
    set_target_properties(vs_libdecimal PROPERTIES CXX_STANDARD 23)
endif()

add_custom_target(vs_all DEPENDS ${VS_TARGETS})
