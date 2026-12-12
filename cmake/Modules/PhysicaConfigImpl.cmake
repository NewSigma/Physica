# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2024-2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
if(CMAKE_CXX_COMPILER_ID MATCHES MSVC)
    if(PHYSICA_ARCH)
        add_compile_options(/arch:${PHYSICA_ARCH})
    endif()
else()
    if(PHYSICA_ARCH)
        add_compile_options(-march=${PHYSICA_ARCH})
    else()
        add_compile_options(-march=native)
    endif()
endif()
##############################################Libs################################################
find_package(Threads REQUIRED)

if(PHYSICA_FFTW)
    find_package(FFTW3 REQUIRED)
endif()

if(PHYSICA_PROFILE)
    find_package(GPerfTools REQUIRED)
endif()

if(PHYSICA_GUI)
    find_package(Qt6 COMPONENTS Core Gui Widgets Charts DataVisualization Svg REQUIRED)
endif()

if(PHYSICA_MKL)
    set(MKL_ARCH intel64)
    set(MKL_LINK dynamic)
    set(MKL_THREADING sequential)
    set(MKL_INTERFACE_FULL intel_ilp64)
    find_package(MKL REQUIRED)
endif()

if(PHYSICA_MPI)
    set(MPI_CXX_COMPILER_FLAGS -cc=${CMAKE_CXX_COMPILER})
    set(MPI_CXX_COMPILE_OPTIONS "")
    find_package(MPI REQUIRED)
endif()

if(PHYSICA_OpenSHMEM)
    find_package(OpenSHMEM REQUIRED)
endif()

if (PHYSICA_HDF5)
    find_package(HDF5 REQUIRED COMPONENTS C)
endif()

if(PHYSICA_CUDA)
    find_package(CUDAToolkit REQUIRED)

    # cuDSS checks CMAKE_CUDA_COMPILER_VERSION and triggers a false mismatch for clang.
    if(CMAKE_CUDA_COMPILER_ID MATCHES Clang)
        set(CUDSS_ALLOW_CTK_MISMATCH ON)
    endif()
    find_package(cudss REQUIRED)
endif()

if(PHYSICA_MIMALLOC)
    find_package(mimalloc REQUIRED)
endif()

if(PHYSICA_LLVM)
    find_package(LLVM REQUIRED CONFIG)
endif()
