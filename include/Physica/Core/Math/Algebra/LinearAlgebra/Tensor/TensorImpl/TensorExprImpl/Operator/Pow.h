/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.h"

namespace Physica {
    template<Tensor X, Scalar U>
    class TensorExpr<ExprID::Pow, X, U>
            : public BinaryTensorExpr<ExprID::Pow, X, U> {
        using This = TensorExpr<ExprID::Pow, X, U>;
        using Base = BinaryTensorExpr<ExprID::Pow, X, U>;
    public:
        using typename Base::IndexType;
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        TensorExpr(const This&) = default;
        TensorExpr(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(const IndexType& indices) const;
        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X, Scalar U>
    auto TensorExpr<ExprID::Pow, X, U>::calc(const IndexType& indices) const -> CoDiff<T> {
        return pow(Base::getLHS().calc(indices), Base::getRHS());
    }

    template<Tensor X, Scalar U>
    void TensorExpr<ExprID::Pow, X, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getLHS();
        const auto& n = Base::getRHS();
        const auto factor = n.value() * pow_elem(expr.values(), n.value() - Tv(1));
        if constexpr (Scalar<Grad>) {
            expr.reverse(factor * grad);
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())).sum() * grad);
        }
        else {
            static_assert(Tensor<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())), grad).sum());
        }
    }

    template<Tensor X, Scalar U>
    decltype(auto) TensorExpr<ExprID::Pow, X, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            if constexpr (Diffable<U>)
                return pow_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
            else
                return pow_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS());
        }
        else
            return std::forward<Self>(self);
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto pow_elem(X&& x, U&& u) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Pow, X&&, U&&>(std::forward<X>(x), std::forward<U>(u));
    }
}
