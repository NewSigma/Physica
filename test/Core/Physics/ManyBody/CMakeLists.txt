# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2024-2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
add_subdirectory(Hamilton)

physica_add_test(ActionMatrix ActionMatrix.cpp)
physica_add_test(CyclicChainQDT CyclicChainQDT.cpp)
physica_add_test(DQMC DQMC.cpp)
physica_add_test(ElasticDQMC ElasticDQMC.cpp)
physica_add_test(ImagMagnon ImagMagnon.cpp)
physica_add_test(KFermiRepr KFermiRepr.cpp)
physica_add_test(MatrixSampler MatrixSampler.cpp)
physica_add_test(MilesDoping MilesDoping.cpp)
physica_add_test(SpinState SpinState.cpp)

if(${PHYSICA_CUDA})
    physica_add_test(ActionMatrix_cuda ActionMatrix.cu)
endif()

if(NOT ${CMAKE_BUILD_TYPE} MATCHES "Debug")
    include(SlowTests.cmake)
endif()
