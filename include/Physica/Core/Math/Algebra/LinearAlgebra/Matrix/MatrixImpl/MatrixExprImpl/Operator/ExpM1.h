/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.h"

namespace Physica {
    template<Matrix M>
    class MatrixExpr<ExprID::ExpM1, M>
            : public UnaryMatrixExpr<ExprID::ExpM1, M> {
        using This = MatrixExpr<ExprID::ExpM1, M>;
        using Base = UnaryMatrixExpr<ExprID::ExpM1, M>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
        using typename Base::Trv;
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
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getExpr;
    };

    template<Matrix M>
    auto MatrixExpr<ExprID::ExpM1, M>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return expm1(getExpr().calc(row, col));
    }

    template<Matrix M>
    void MatrixExpr<ExprID::ExpM1, M>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getExpr();
        if constexpr (Scalar<Grad>)
            expr.reverse(exp_elem(expr.values()) * grad);
        else {
            static_assert(Matrix<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(exp_elem(expr.values()), grad));
        }
    }

    template<Matrix M>
    decltype(auto) MatrixExpr<ExprID::ExpM1, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return expm1_elem(std::forward<decltype(self)>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] inline auto expm1_elem(M&& m) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::ExpM1, M&&>(std::forward<M>(m));
    }
}
