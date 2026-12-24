/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.h"

namespace Physica {
    template<Matrix M>
    class MatrixExpr<ExprID::Tanh, M>
            : public UnaryMatrixExpr<ExprID::Tanh, M> {
        using Base = UnaryMatrixExpr<ExprID::Tanh, M>;
    public:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const { return tanh(Base::getExpr().calc(row, col)); }

        void reverse(const Matrix auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] auto values(this auto&&) noexcept;
    };

    template<Matrix M>
    void MatrixExpr<ExprID::Tanh, M>::reverse(const Matrix auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& expr = Base::getExpr();
        expr.reverse(hadamard((Tv(1) - square_elem(tanh_elem(expr.values()))), grad));
    }

    template<Matrix M>
    auto MatrixExpr<ExprID::Tanh, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        return tanh_elem(std::forward<Self>(self).getExpr().values());
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] inline auto tanh_elem(M&& m) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::Tanh, M&&>(std::forward<M>(m));
    }
}
