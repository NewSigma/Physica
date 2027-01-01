/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.h"

namespace Physica {
    template<Matrix M>
    class MatrixExpr<ExprID::Tanh, M>
            : public UnaryMatrixExpr<ExprID::Tanh, M> {
        using This = MatrixExpr<ExprID::Tanh, M>;
        using Base = UnaryMatrixExpr<ExprID::Tanh, M>;
    public:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        MatrixExpr(const MatrixExpr&) = default;
        MatrixExpr(MatrixExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const;
        void reverse(const auto& grad) const noexcept;
        void reverse(const Matrix auto& y, const Matrix auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
    };

    template<Matrix M>
    auto MatrixExpr<ExprID::Tanh, M>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return tanh(Base::getExpr().calc(row, col));
    }

    template<Matrix M>
    void MatrixExpr<ExprID::Tanh, M>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getExpr();
        const auto factor = Tv(1) - square_elem(tanh_elem(expr.values()));
        if constexpr (Scalar<Grad>)
            expr.reverse(factor * grad);
        else {
            static_assert(Matrix<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
        }
    }

    template<Matrix M>
    void MatrixExpr<ExprID::Tanh, M>::reverse(const Matrix auto& y, const Matrix auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& expr = Base::getExpr();
        expr.reverse(hadamard(Tv(1) - square_elem(y), grad));
    }

    template<Matrix M>
    decltype(auto) MatrixExpr<ExprID::Tanh, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return tanh_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] inline auto tanh_elem(M&& m) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::Tanh, M&&>(std::forward<M>(m));
    }
}
