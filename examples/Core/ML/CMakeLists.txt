# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2025-2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
physica_add_example(DecisionTree DecisionTree.cpp)

if(${PHYSICA_GUI})
    physica_add_example(GPModel GPModel.cpp)
    physica_add_example(Mnist Mnist.cpp)
    if(${PHYSICA_CUDA})
        physica_add_example(Mnist_cuda Mnist.cu)
    endif()
endif()
