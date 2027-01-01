/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/VectorExpr.h"

namespace Physica {
    template<Vector V, Scalar U>
    class VectorExpr<ExprID::Pow, V, U>
            : public BinaryVectorExpr<ExprID::Pow, V, U> {
        using This = VectorExpr<ExprID::Pow, V, U>;
        using Base = BinaryVectorExpr<ExprID::Pow, V, U>;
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
        [[nodiscard]] static CoDiff<T> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs, size_t count) noexcept;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t i) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
    };

    template<Vector V, Scalar U>
    auto VectorExpr<ExprID::Pow, V, U>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept -> CoDiff<T> {
        return pow(*lhs, rhs);
    }

    template<Vector V, Scalar U>
    template<int Size>
    auto VectorExpr<ExprID::Pow, V, U>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept -> SIMD<T, Size> {
        return pow(lhs.template load<Size>(), SIMD<T, Size>(rhs));
    }

    template<Vector V, Scalar U>
    template<int Size>
    auto VectorExpr<ExprID::Pow, V, U>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs, size_t count) noexcept -> SIMD<T, Size> {
        return pow(lhs.template load<Size>(count), SIMD<T, Size>(rhs));
    }

    template<Vector V, Scalar U>
    auto VectorExpr<ExprID::Pow, V, U>::calc(size_t i) const -> CoDiff<T> {
        return pow(Base::getLHS().calc(i), Base::getRHS());
    }

    template<Vector V, Scalar U>
    void VectorExpr<ExprID::Pow, V, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& expr = Base::getLHS();
        const auto& n = Base::getRHS();
        const auto factor = n.value() * pow(expr.values(), n.value() - Tv(1));
        if constexpr (Scalar<decltype(grad)>) {
            expr.reverse(factor * grad.value());
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(pow(expr.values(), n.value()), ln(expr.values())).sum() * grad.value());
        }
        else {
            static_assert(Vector<decltype(grad)>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad.values()));
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(hadamard(pow(expr.values(), n.value()), ln(expr.values())), grad.values()).sum());
        }
    }

    template<Vector V, Scalar U>
    decltype(auto) VectorExpr<ExprID::Pow, V, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return pow(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
        else
            return std::forward<Self>(self);
    }

    template<Vector V, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto pow(V&& v, U&& x) noexcept requires(!DeviceObj<V>) {
        return VectorExpr<ExprID::Pow, V&&, U&&>(std::forward<V>(v), std::forward<U>(x));
    }
}
