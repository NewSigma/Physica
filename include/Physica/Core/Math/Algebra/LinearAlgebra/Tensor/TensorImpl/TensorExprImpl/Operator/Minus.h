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
    class TensorExpr<ExprID::Minus, X>
            : public UnaryTensorExpr<ExprID::Minus, X> {
        using This = TensorExpr<ExprID::Minus, X>;
        using Base = UnaryTensorExpr<ExprID::Minus, X>;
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
    auto TensorExpr<ExprID::Minus, X>::calc(const IndexType& indices) const -> CoDiff<T> {
        return -Base::getExpr().calc(indices);
    }

    template<Tensor X>
    void TensorExpr<ExprID::Minus, X>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        Base::getExpr().reverse(-grad);
    }

    template<Tensor X>
    decltype(auto) TensorExpr<ExprID::Minus, X>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return -std::forward<Self>(self).getExpr().values();
        else
            return std::forward<Self>(self);
    }

    template<Tensor X>
    [[nodiscard, gnu::always_inline]] inline auto operator-(X&& x) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Minus, X&&>(std::forward<X>(x));
    }
}
