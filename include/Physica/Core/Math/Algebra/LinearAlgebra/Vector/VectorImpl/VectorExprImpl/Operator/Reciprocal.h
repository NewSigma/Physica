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
    class VectorExpr<ExprID::Reciprocal, V> : public UnaryVectorExpr<ExprID::Reciprocal, V> {
        using This = VectorExpr<ExprID::Reciprocal, V>;
        using Base = UnaryVectorExpr<ExprID::Reciprocal, V>;
    public:
        using Base::isReverseDiff;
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
        [[nodiscard]] CoDiff<T> calc(size_t index) const;

        using Base::reverse;
        void reverse(const Vector auto& grad) const noexcept;
        void reverse(const Vector auto& y, const Vector auto& grad) const noexcept;
        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
    };

    template<Vector V>
    auto VectorExpr<ExprID::Reciprocal, V>::operator()(std::random_access_iterator auto input) noexcept -> CoDiff<T> {
        return reciprocal(*input);
    }

    template<Vector V>
    template<int Size>
    auto VectorExpr<ExprID::Reciprocal, V>::operator()(std::random_access_iterator auto input) noexcept -> SIMD<T, Size> {
        auto x = input.template load<Size>();
        assert(!x.value().isSubNormal().horizontal_or() && "[Error]: Division overflow");
        return reciprocal(x);
    }

    template<Vector V>
    template<int Size>
    auto VectorExpr<ExprID::Reciprocal, V>::operator()(std::random_access_iterator auto input, size_t count) noexcept -> SIMD<T, Size> {
        auto x = reciprocal(input.template load<Size>(count)).cutoff(count);
        assert(x.isFinite().horizontal_and() && "[Error]: Division overflow");
        return x;
    }

    template<Vector V>
    auto VectorExpr<ExprID::Reciprocal, V>::calc(size_t index) const -> CoDiff<T> {
        return reciprocal(Base::getExpr().calc(index));
    }

    template<Vector V>
    void VectorExpr<ExprID::Reciprocal, V>::reverse(const Vector auto& grad) const noexcept {
        static_assert(isReverseDiff());
        reverse(Base::getExpr().values(), grad);
    }

    template<Vector V>
    void VectorExpr<ExprID::Reciprocal, V>::reverse(const Vector auto& y, const Vector auto& grad) const noexcept {
        static_assert(isReverseDiff());
        Base::getExpr().reverse(hadamard(-square(y.values()), grad));
    }

    template<Vector V>
    decltype(auto) VectorExpr<ExprID::Reciprocal, V>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return reciprocal(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    [[nodiscard, gnu::always_inline]] inline auto reciprocal(V&& v) noexcept requires(!DeviceObj<V>) {
        return VectorExpr<ExprID::Reciprocal, V&&>(std::forward<V>(v));
    }
}
