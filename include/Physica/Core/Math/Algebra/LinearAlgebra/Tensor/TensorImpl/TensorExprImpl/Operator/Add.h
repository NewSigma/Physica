/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.h"

namespace Physica {
    template<Tensor X1, Tensor X2>
    class TensorExpr<ExprID::Add, X1, X2>
            : public BinaryTensorExpr<ExprID::Add, X1, X2> {
        using This = TensorExpr<ExprID::Add, X1, X2>;
        static_assert(canonicalized<X1, X2>());
        using Base = BinaryTensorExpr<ExprID::Add, X1, X2>;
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
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(const IndexType& indices) const;
        void reverse(const Tensor auto& grad) const noexcept;
        using Base::reverse;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X1, Tensor X2>
    auto TensorExpr<ExprID::Add, X1, X2>::calc(const IndexType& indices) const -> CoDiff<T> {
        return getLHS().calc(indices) + getRHS().calc(indices);
    }

    template<Tensor X1, Tensor X2>
    void TensorExpr<ExprID::Add, X1, X2>::reverse(const Tensor auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = Base::getLHS();
        const auto& rhs = Base::getRHS();
        if constexpr (Diffable<X1>)
            lhs.reverse(grad);
        if constexpr (Diffable<X2>)
            rhs.reverse(grad);
    }

    template<Tensor X, Scalar U>
    class TensorExpr<ExprID::Add, X, U>
            : public BinaryTensorExpr<ExprID::Add, X, U> {
        using Base = BinaryTensorExpr<ExprID::Add, X, U>;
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
        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X, Scalar U>
    auto TensorExpr<ExprID::Add, X, U>::calc(const IndexType& indices) const -> CoDiff<T> {
        return getLHS().calc(indices) + getRHS();
    }

    template<Tensor X, Scalar U>
    void TensorExpr<ExprID::Add, X, U>::reverse(const Tensor auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        if constexpr (Diffable<X>)
            getLHS().reverse(grad);
        if constexpr (Diffable<U>)
            getRHS().reverse(grad.sum());
    }

    template<Tensor X, Scalar U>
    decltype(auto) TensorExpr<ExprID::Add, X, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }

    template<Tensor X, Tensor Y>
    [[nodiscard, gnu::always_inline]] inline auto operator+(X&& x, Y&& y) noexcept requires(!DeviceObj<X> && !DeviceObj<Y>) {
        if constexpr (!canonicalized(x, y))
            return std::forward<Y>(y) + std::forward<X>(x);
        else
            return TensorExpr<ExprID::Add, X&&, Y&&>(std::forward<X>(x), std::forward<Y>(y));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator+(X&& x, U&& u) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Add, X&&, U&&>(std::forward<X>(x), std::forward<U>(u));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator+(U&& u, X&& x) noexcept requires(!DeviceObj<X>) {
        return std::forward<X>(x) + std::forward<U>(u);
    }
}
