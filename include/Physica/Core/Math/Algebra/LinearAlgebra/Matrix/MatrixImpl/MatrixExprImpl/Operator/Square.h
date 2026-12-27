/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.h"

namespace Physica {
    template<Matrix M>
    class MatrixExpr<ExprID::Square, M>
            : public UnaryMatrixExpr<ExprID::Square, M> {
        using This = MatrixExpr<ExprID::Square, M>;
        using Base = UnaryMatrixExpr<ExprID::Square, M>;
    public:
        using Base::isReverseDiff;
    protected:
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
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
    };

    template<Matrix M>
    auto MatrixExpr<ExprID::Square, M>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return square(Base::getExpr().calc(row, col));
    }

    template<Matrix M>
    void MatrixExpr<ExprID::Square, M>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getExpr();
        if constexpr (Scalar<Grad>)
            expr.reverse(Tv(2) * expr.values() * grad);
        else {
            static_assert(Matrix<Grad>, "[Error]: Unexpected type");
            expr.reverse(Tv(2) * hadamard(expr.values(), grad));
        }
    }

    template<Matrix M>
    decltype(auto) MatrixExpr<ExprID::Square, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return square_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] inline auto square_elem(M&& m) noexcept requires(!DeviceObj<M>) {
        if constexpr (instanceof<M, GEVM> && !std::remove_cvref_t<M>::isDiffable())
            return square(std::forward<M>(m).getLHS()) * square(std::forward<M>(m).getRHS().flatten()).transpose();
        else
            return MatrixExpr<ExprID::Square, M&&>(std::forward<M>(m));
    }
}
