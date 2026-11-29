# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2025-2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
physica_add_test(Complex Complex.cpp)
physica_add_test(Diff Diff.cpp)
physica_add_test(MathConst MathConst.cpp)
physica_add_test(FloatMP FloatMP.cpp)
physica_add_test(Integer Integer.cpp)
physica_add_test(Real Real.cpp)
physica_add_test(ScalarPtr ScalarPtr.cpp)
physica_add_test(ScalarRef ScalarRef.cpp)
physica_add_test(SIMD SIMD.cpp)
if(${PHYSICA_CUDA})
    physica_add_test(Float16 Float16.cu)
endif()
