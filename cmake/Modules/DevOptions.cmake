# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2026-2027 Weibo He
# SPDX-License-Identifier: MPL-2.0
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED TRUE)
set(CMAKE_CXX_VISIBILITY_PRESET "hidden")
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
set(CMAKE_VISIBILITY_INLINES_HIDDEN TRUE)

if(CMAKE_CXX_COMPILER_ID MATCHES MSVC)
    add_compile_options(/Wall /EHsc /bigobj /utf-8)
    include(MSVCWarnings)

    if(CMAKE_BUILD_TYPE MATCHES Debug)
        # Replace instead of overriding; otherwise cl reports D9025
        string(REGEX REPLACE "/Ob[012]" "/Ob2" CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG}")
    endif()
else()
    add_compile_options(-Wall -Wextra -Wfatal-errors -fno-rtti)

    if(NOT PHYSICA_EmitLLVM)
        # These options leak into the IR.
        add_compile_options(-ffunction-sections -fdata-sections -fno-semantic-interposition -fno-plt)
    endif()
    add_compile_options(-fno-math-errno -fno-trapping-math -fno-signed-zeros -fassociative-math)
    add_link_options(-Wl,-O2,-Bsymbolic,--gc-sections)

    if(CMAKE_BUILD_TYPE MATCHES Debug)
        add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-Og> -ftemplate-backtrace-limit=0)
    elseif(CMAKE_BUILD_TYPE MATCHES Release)
        add_link_options(-Wl,--strip-all)
    endif()

    if (CMAKE_CXX_COMPILER_ID MATCHES GNU)
        add_compile_options(-Wno-attributes=gnu::nodebug,clang:: -Wno-stringop-overflow -Wno-maybe-uninitialized)
        add_link_options(-Wno-stringop-overflow)
    elseif (CMAKE_CXX_COMPILER_ID MATCHES Clang OR CMAKE_CXX_COMPILER_ID MATCHES IntelLLVM)
        # Note: We must use "-Xclang=..." instead of "-Xclang ...", otherwise CMake will eliminate duplicate -Xclang
        add_compile_options(-fassume-sane-operator-new -fassume-nothrow-exception-dtor -Xclang=-fexternc-nounwind)
        # Workaround for P2014R0
        #
        # Reference:
        # [1] GH56671; https://github.com/llvm/llvm-project/issues/56671
        add_compile_options(-fcoro-aligned-allocation)
        add_compile_options(-Werror=literal-conversion)
        # Workaround: -fextend-variable-liveness miscompiles coroutines under -Og
        #
        # Reference:
        # [1] GH163007; https://github.com/llvm/llvm-project/issues/163007
        # [2] GH192351; https://github.com/llvm/llvm-project/issues/192351
        add_compile_options(-fextend-variable-liveness=none)

        if (CMAKE_CXX_COMPILER_ID MATCHES IntelLLVM)
            find_package(IntelSYCL REQUIRED)
            add_compile_options(-fp-model=precise)
            get_target_property(IntelSYCL_LIBRARY_PATH IntelSYCL::SYCL_CXX INTERFACE_LINK_DIRECTORIES)
            set(CMAKE_BUILD_RPATH ${CMAKE_BUILD_RPATH} ${IntelSYCL_LIBRARY_PATH})
        endif()

        add_custom_target(EmitLLVM
                          COMMAND python ${CMAKE_SOURCE_DIR}/cmake/EmitLLVM.py
                          USES_TERMINAL)
        if(PHYSICA_EmitLLVM)
            if(NOT CMAKE_BUILD_TYPE MATCHES "Release")
                message(FATAL_ERROR "Please enable Release mode for optimizations")
            endif()
            add_compile_options(-Xclang=-disable-llvm-passes -S -emit-llvm)
            add_compile_options(-Wno-unused-command-line-argument) # Silent unused '-c'
            add_link_options(--version) # Hack the linker to skip linking
            add_definitions(-DPHYSICA_EmitLLVM)
        endif()
    else()
        message(FATAL_ERROR "Unknown compiler")
    endif()

    if(CMAKE_LINKER_TYPE MATCHES LLD)
        # Miscompiles cuda if we use --icf=all
        add_link_options(-Wl,--icf=safe)
        # TODO: Enable '-z pack-relative-relocs' by default once the widely used HPC distributions ship glibc>=2.36
    endif()

    if(PHYSICA_ASAN)
        add_compile_options(-fsanitize=address)
        add_link_options(-fsanitize=address)
    endif()

    if(PHYSICA_NSAN)
        if(PHYSICA_MIMALLOC)
            message(FATAL_ERROR "NSAN hacks malloc and does not support custom allocator")
        endif()
        add_compile_options(-fsanitize=numerical)
        add_link_options(-fsanitize=numerical)
    endif()
endif()

if(PHYSICA_CUDA)
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES native)
    endif()
    set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER})
    set(CMAKE_CUDA_STANDARD_REQUIRED ${CMAKE_CXX_STANDARD_REQUIRED})
    set(CMAKE_CUDA_VISIBILITY_PRESET ${CMAKE_CXX_VISIBILITY_PRESET})

    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)

    if(CMAKE_CUDA_COMPILER_ID MATCHES Clang)
        set(CMAKE_CUDA_STANDARD ${CMAKE_CXX_STANDARD})
        set(CMAKE_CUDA_FLAGS ${CMAKE_CUDA_FLAGS} -Wno-unknown-cuda-version -fcuda-flush-denormals-to-zero)
    else()
        if(PHYSICA_EmitLLVM)
            message(FATAL_ERROR "EmitLLVM requires Clang as the CUDA compiler")
        endif()

        set(CMAKE_CUDA_STANDARD 20)
        # Disable rdc because clang 22 implementation is buggy. We seldom use it.
        set(CMAKE_CUDA_SEPARABLE_COMPILATION ON)
        # clangd does not work with response file
        # Reference: https://github.com/clangd/clangd/discussions/1676
        set(CMAKE_CUDA_USE_RESPONSE_FILE_FOR_INCLUDES 0)

        set(CMAKE_CUDA_FLAGS_DEBUG "${CMAKE_CUDA_FLAGS_DEBUG} -G -Xcompiler -Og")
        set(CMAKE_CUDA_FLAGS_RELWITHDEBINFO "${CMAKE_CUDA_FLAGS_RELWITHDEBINFO} -G -dopt=on")
        # Warning 20011: Call host function from host-device function
        # Warning 20208: Use long double in device code
        # Warning 20039-D: __host__ redeclared with __device__; FIXME: NVCC false positive diagnoise on abbreviated function templates, remove it once we bump to CUDA 13.2
        # Warning 20040-D: __host__ redeclared with __device__; FIXME: NVCC false positive diagnoise on abbreviated function templates, remove it once we bump to CUDA 13.2
        set(CMAKE_CUDA_FLAGS
            ${CMAKE_CUDA_FLAGS}
            --expt-relaxed-constexpr
            --extended-lambda
            --device-entity-has-hidden-visibility true
            --ftz true
            --default-stream per-thread
            --Wreorder
            --Wdefault-stream-launch
            --Wext-lambda-captures-this
            --Wno-deprecated-gpu-targets
            --diag-suppress 20011
            --diag-suppress 20208
            --diag-suppress 20039
            --diag-suppress 20040
            ${CMAKE_CXX_FLAGS})
    endif()
    string(REPLACE ";" " " CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS}")

    set(CMAKE_BUILD_RPATH ${CMAKE_BUILD_RPATH} ${CUDAToolkit_LIBRARY_DIR})

    include_directories(SYSTEM ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES})
    set(CUDA_MATH_INCLUDE_DIRECTORIES ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES}/../../../../../math_libs/include)
    if (EXISTS ${CUDA_MATH_INCLUDE_DIRECTORIES}) # NVIDIA HPC SDK seems do not put math includes in standard location
        include_directories(SYSTEM ${CUDA_MATH_INCLUDE_DIRECTORIES})
    endif()
endif()

if(CMAKE_BUILD_TYPE MATCHES Release AND NOT PHYSICA_EmitLLVM)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT Result OUTPUT Output LANGUAGES CXX)
    if(Result)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    else()
        message(WARNING "LTO Check failed, ignoring")
        message(TRACE ${Output})
    endif()
endif()

if(APPLE)
    set(CMAKE_INSTALL_RPATH "@loader_path" CACHE STRING "")
elseif(UNIX)
    if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
        set(CMAKE_INSTALL_RPATH "$ORIGIN" CACHE STRING "")
    else()
        set(CMAKE_INSTALL_RPATH "$ORIGIN;$ORIGIN/../${CMAKE_INSTALL_LIBDIR}" CACHE STRING "")
    endif()
endif()
