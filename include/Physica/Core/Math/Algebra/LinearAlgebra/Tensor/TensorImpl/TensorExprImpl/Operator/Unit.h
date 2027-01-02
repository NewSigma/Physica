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
    class TensorExpr<ExprID::Unit, X>
            : public UnaryTensorExpr<ExprID::Unit, X> {
        using This = TensorExpr<ExprID::Unit, X>;
        using Base = UnaryTensorExpr<ExprID::Unit, X>;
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
        [[nodiscard]] T calc(const IndexType& indices) const;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getExpr;
    };

    template<Tensor X>
    auto TensorExpr<ExprID::Unit, X>::calc(const IndexType& indices) const -> T {
        return unit(Base::getExpr().calc(indices));
    }

    template<Tensor X>
    decltype(auto) TensorExpr<ExprID::Unit, X>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return unit_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Tensor X>
    [[nodiscard, gnu::always_inline]] inline auto unit_elem(X&& x) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Unit, X&&>(std::forward<X>(x));
    }
}
