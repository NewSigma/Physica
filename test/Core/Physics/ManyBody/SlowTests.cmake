# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
physica_add_test(BayesDoping BayesDoping.cpp)
physica_add_test(FreqDQMC FreqDQMC.cpp)
if(${PHYSICA_CUDA})
    physica_add_test(FreqDQMC_cuda FreqDQMC.cu)
endif()
