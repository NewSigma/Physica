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
    class MatrixExpr<ExprID::Abs, M>
            : public UnaryMatrixExpr<ExprID::Abs, M> {
        using This = MatrixExpr<ExprID::Abs, M>;
        using Base = UnaryMatrixExpr<ExprID::Abs, M>;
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
    auto MatrixExpr<ExprID::Abs, M>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return abs(Base::getExpr().calc(row, col));
    }

    template<Matrix M>
    void MatrixExpr<ExprID::Abs, M>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getExpr();
        const auto factor = [&]() {
            if constexpr (std::remove_cvref_t<decltype(expr.values())>::isComplex())
                return unit_elem(expr.values()).conjugate();
            else
                return unit_elem(expr.values());
        }();
        if constexpr (Scalar<Grad>)
            expr.reverse(factor * grad);
        else {
            static_assert(Matrix<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
        }
    }

    template<Matrix M>
    decltype(auto) MatrixExpr<ExprID::Abs, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return abs_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] inline auto abs_elem(M&& m) noexcept requires(!DeviceObj<M>) {
        if constexpr (instanceof<M, GEVM> && !std::remove_cvref_t<M>::isDiffable())
            return abs(std::forward<M>(m).getLHS()) * abs(std::forward<M>(m).getRHS().flatten()).transpose();
        else
            return MatrixExpr<ExprID::Abs, M&&>(std::forward<M>(m));
    }
}
