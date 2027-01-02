/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.h"

namespace Physica {
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator-(Tensor auto&& x, Scalar auto&& u) noexcept {
        return std::forward<decltype(x)>(x) + (-std::forward<decltype(u)>(u));
    }

    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator-(Scalar auto&& u, Tensor auto&& x) noexcept {
        return std::forward<decltype(u)>(u) + (-std::forward<decltype(x)>(x));
    }

    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator-(Tensor auto&& x1, Tensor auto&& x2) noexcept {
        return std::forward<decltype(x1)>(x1) + (-std::forward<decltype(x2)>(x2));
    }
}
