/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "FloatMP.h"

namespace Physica {
    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> abs(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> sqrt(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> ln(const Real<FloatMP>& s) noexcept;

    template<>
    __host__ __device__ inline Real<FloatMP> ln1p(const Real<FloatMP>& x) noexcept {
        return ln(Real<FloatMP>(1) + x);
    }

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> exp(const Real<FloatMP>& s) noexcept;

    //!Compute a ^ unit.
    __host__ __device__ inline Real<FloatMP> powWord(const Real<FloatMP>& a, MPUnit unit) {
        Real<FloatMP> result(a);
        const auto lastUnitBits = std::countl_zero(unit);
        for(unsigned int j = 0; j < MPUnitWidth - lastUnitBits; ++j) {
            result = square(result);
            if((unit & 1U) != 0)
                result *= a;
            unit >>= 1U;
        }
        return result;
    }
    //!Compute a ^ unit, the highest bit of unit must be set.
    __host__ __device__ inline Real<FloatMP> powFullWord(const Real<FloatMP>& a, MPUnit unit) {
        Real<FloatMP> result(a);
        for(int j = 0; j < 64; ++j) {
            result = square(result);
            if((unit & 1U) != 0)
                result *= a;
            unit >>= 1U;
        }
        return result;
    }
    /**
     * Calculate a^n.
     *
     * Reference:
     * [1] MaTHmu Project Group.计算机代数系统的数学原理[M].Beijing: TsingHua University Press, 2009:45
     */
    __host__ __device__ inline Real<FloatMP> powScalar(const Real<FloatMP>& a, const Real<FloatMP>& n) {
        const auto size = n.getSize();
        Real<FloatMP> result(a);
        if(n.getLength() < 0)
            result = reciprocal(a);

        for(int i = 0; i < size - 1; ++i)
            result = powFullWord(result, n[i]);
        result = powWord(result, n[size - 1]);
        return result;
    }

    template<>
    __host__ __device__ inline Real<FloatMP> pow(const Real<FloatMP>& s1, const Real<FloatMP>& s2) noexcept {
        return s1.isInteger() ? powScalar(s1, s2) : exp(ln(s1) * s2);
    }

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> cos(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> sin(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> arccos(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> arcsin(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> arctan(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> cosh(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> sinh(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> tanh(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> sech(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> csch(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> coth(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> arccosh(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> arcsinh(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> arctanh(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> arccoth(const Real<FloatMP>& s) noexcept;

    template<>
    PHYSICA_API __host__ __device__ Real<FloatMP> floor(const Real<FloatMP>& s) noexcept;
}
