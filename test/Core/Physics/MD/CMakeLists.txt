# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2024-2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
physica_add_test(PairModel ForceModel/PairModel.cpp)
physica_add_test(TodaModel ForceModel/TodaModel.cpp)
if(CMAKE_SYSTEM_NAME MATCHES "Linux")
    physica_add_test(VASPModel ForceModel/VASPModel.cpp)
    physica_add_test(QEModel ForceModel/QEModel.cpp)
endif()
physica_add_test(MDCell MDCell.cpp)
if(${PHYSICA_CUDA})
    physica_add_test(RSpaceEwald_cuda ForceModel/Ewald/RSpaceEwald.cu)
    physica_add_test(SilveraGoldman_cuda ForceModel/SilveraGoldman.cu)
    physica_add_test(HardCore_cuda HardCore.cu)
endif()

if(NOT ${CMAKE_BUILD_TYPE} MATCHES "Debug")
    include(SlowTests.cmake)
endif()
