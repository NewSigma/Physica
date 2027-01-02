/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.h"

namespace Physica {
    template<Tensor X>
    class TensorExpr<ExprID::Sqrt, X>
            : public UnaryTensorExpr<ExprID::Sqrt, X> {
        using This = TensorExpr<ExprID::Sqrt, X>;
        using Base = UnaryTensorExpr<ExprID::Sqrt, X>;
    public:
        using typename Base::IndexType;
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
        using Base::getExpr;
    };

    template<Tensor X>
    auto TensorExpr<ExprID::Sqrt, X>::calc(const IndexType& indices) const -> CoDiff<T> {
        return sqrt(Base::getExpr().calc(indices));
    }

    template<Tensor X>
    void TensorExpr<ExprID::Sqrt, X>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getExpr();
        const auto factor = divide_elem(Tv(0.5), sqrt_elem(expr.values()));
        if constexpr (Scalar<Grad>)
            expr.reverse(factor * grad);
        else {
            static_assert(Tensor<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
        }
    }

    template<Tensor X>
    decltype(auto) TensorExpr<ExprID::Sqrt, X>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return sqrt_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Tensor X>
    [[nodiscard, gnu::always_inline]] inline auto sqrt_elem(X&& x) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Sqrt, X&&>(std::forward<X>(x));
    }
}
