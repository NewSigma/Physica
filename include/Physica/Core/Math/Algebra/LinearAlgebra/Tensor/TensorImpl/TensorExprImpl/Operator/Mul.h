/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.h"

namespace Physica {
    template<Tensor X, Scalar U>
    class TensorExpr<ExprID::Mul, X, U>
            : public BinaryTensorExpr<ExprID::Mul, X, U> {
        using This = TensorExpr<ExprID::Mul, X, U>;
        using Base = BinaryTensorExpr<ExprID::Mul, X, U>;
    public:
        using typename Base::IndexType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
    public:
        using Base::Base;
        TensorExpr(const This&) = default;
        TensorExpr(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        [[nodiscard]] auto operator*(Scalar auto x) const noexcept;
        [[nodiscard]] auto operator-(this auto&&) noexcept;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(const IndexType& indices) const;
        void reverse(const Tensor auto& grad) const noexcept;
        using Base::reverse;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X, Scalar U>
    auto TensorExpr<ExprID::Mul, X, U>::operator*(Scalar auto x) const noexcept {
        return getLHS() * (getRHS() * x);
    }

    template<Tensor X, Scalar U>
    auto TensorExpr<ExprID::Mul, X, U>::operator-(this auto&& self) noexcept {
        using Self = decltype(self);
        return std::forward<Self>(self).getLHS() * (-std::forward<Self>(self).getRHS());
    }

    template<Tensor X, Scalar U>
    auto TensorExpr<ExprID::Mul, X, U>::calc(const IndexType& indices) const -> CoDiff<T> {
        return getLHS().calc(indices) * getRHS();
    }

    template<Tensor X, Scalar U>
    void TensorExpr<ExprID::Mul, X, U>::reverse(const Tensor auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Diffable<X>)
            lhs.reverse(grad * rhs.value());
        if constexpr (Diffable<U>)
            rhs.reverse(hadamard(lhs.values(), grad).sum());
    }

    template<Tensor X1, Tensor X2>
    class TensorExpr<ExprID::Mul, X1, X2>
            : public BinaryTensorExpr<ExprID::Mul, X1, X2> {
        static_assert(canonicalized<X1, X2>());
        using Base = BinaryTensorExpr<ExprID::Mul, X1, X2>;
    public:
        using typename Base::IndexType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
    public:
        using Base::Base;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(const IndexType& indices) const;
        void reverse(const Tensor auto& grad) const noexcept;
        using Base::reverse;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X1, Tensor X2>
    auto TensorExpr<ExprID::Mul, X1, X2>::calc(const IndexType& indices) const -> CoDiff<T> {
        return getLHS().calc(indices) * getRHS().calc(indices);
    }

    template<Tensor X1, Tensor X2>
    void TensorExpr<ExprID::Mul, X1, X2>::reverse(const Tensor auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = Base::getLHS();
        const auto& rhs = Base::getRHS();
        if constexpr (Diffable<X1>)
            lhs.reverse(hadamard(rhs.values(), grad));
        if constexpr (Diffable<X2>)
            rhs.reverse(hadamard(lhs.values(), grad));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator*(X&& x, U&& y) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Mul, X&&, U&&>(std::forward<X>(x), std::forward<U>(y));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator*(U&& y, X&& x) noexcept requires(!DeviceObj<X>) {
        return std::forward<X>(x) * std::forward<U>(y);
    }

    template<Tensor X, Tensor Y>
    [[nodiscard, gnu::always_inline]] inline auto hadamard(X&& x, Y&& y) noexcept requires(!DeviceObj<X> && !DeviceObj<Y>) {
        if constexpr (!canonicalized(x, y))
            return hadamard(std::forward<Y>(y), std::forward<X>(x));
        else
            return TensorExpr<ExprID::Mul, X&&, Y&&>(std::forward<X>(x), std::forward<Y>(y));
    }
}
