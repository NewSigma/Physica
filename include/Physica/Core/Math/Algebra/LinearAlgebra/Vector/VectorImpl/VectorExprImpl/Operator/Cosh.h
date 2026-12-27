/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/VectorExpr.h"

namespace Physica {
    template<Vector V>
    class VectorExpr<ExprID::Cosh, V> : public UnaryVectorExpr<ExprID::Cosh, V> {
        using This = VectorExpr<ExprID::Cosh, V>;
        using Base = UnaryVectorExpr<ExprID::Cosh, V>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        VectorExpr(const VectorExpr&) = default;
        VectorExpr(VectorExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        [[nodiscard]] static CoDiff<T> operator()(std::random_access_iterator auto input) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto input) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto input, size_t count) noexcept;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t index) const { return cosh(Base::getExpr().calc(index)); }

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
    };

    template<Vector V>
    auto VectorExpr<ExprID::Cosh, V>::operator()(std::random_access_iterator auto input) noexcept -> CoDiff<T> {
        return cosh(*input);
    }

    template<Vector V>
    template<int Size>
    auto VectorExpr<ExprID::Cosh, V>::operator()(std::random_access_iterator auto input) noexcept -> SIMD<T, Size> {
        return cosh(input.template load<Size>());
    }

    template<Vector V>
    template<int Size>
    auto VectorExpr<ExprID::Cosh, V>::operator()(std::random_access_iterator auto input, size_t count) noexcept -> SIMD<T, Size> {
        return cosh(input.template load<Size>(count)).cutoff(count);
    }

    template<Vector V>
    decltype(auto) VectorExpr<ExprID::Cosh, V>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return cosh(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    [[nodiscard, gnu::always_inline]] inline auto cosh(V&& v) noexcept requires(!DeviceObj<V>) {
        return VectorExpr<ExprID::Cosh, V&&>(std::forward<V>(v));
    }
}
