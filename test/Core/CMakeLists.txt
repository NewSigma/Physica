# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2024-2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
add_subdirectory(IO)
add_subdirectory(Math)
add_subdirectory(Scalar)
## ML
physica_add_test(AP ML/AP.cpp)
physica_add_test(BayesOpt ML/BayesOpt.cpp)
physica_add_test(GPModel ML/GPModel.cpp)

add_subdirectory(Parallel)
## Utils
physica_add_test(Allocator Utils/Allocator.cpp)
if(${PHYSICA_CUDA})
    physica_add_test(Allocator_cuda Utils/Allocator.cu)
endif()
physica_add_test(Array Utils/Array.cpp)
physica_add_test(ArrayND Utils/ArrayND.cpp)
physica_add_test(Array2D Utils/Array2D.cpp)
physica_add_test(Handle Utils/Handle.cpp)
physica_add_test(Range Utils/Range.cpp)

add_subdirectory(Physics)
