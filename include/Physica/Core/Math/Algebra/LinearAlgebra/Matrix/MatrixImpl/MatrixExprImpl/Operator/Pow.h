/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.h"

namespace Physica {
    template<Matrix M, Scalar U>
    class MatrixExpr<ExprID::Pow, M, U>
            : public BinaryMatrixExpr<ExprID::Pow, M, U> {
        using This = MatrixExpr<ExprID::Pow, M, U>;
        using Base = BinaryMatrixExpr<ExprID::Pow, M, U>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using typename Base::ScalarType;
        using Base::Base;
        MatrixExpr(const MatrixExpr&) = default;
        MatrixExpr(MatrixExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] CoDiff<ScalarType> calc(size_t row, size_t col) const;
        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Scalar U>
    auto MatrixExpr<ExprID::Pow, M, U>::calc(size_t row, size_t col) const -> CoDiff<ScalarType> {
        return pow(Base::getLHS().calc(row, col), Base::getRHS());
    }

    template<Matrix M, Scalar U>
    void MatrixExpr<ExprID::Pow, M, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getLHS();
        const auto& n = Base::getRHS();
        const auto factor = n.value() * pow_elem(expr.values(), n.value() - Tv(1));
        if constexpr (Scalar<Grad>) {
            expr.reverse(factor * grad);
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())).flatten().sum() * grad);
        }
        else {
            static_assert(Matrix<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())), grad).flatten().sum());
        }
    }

    template<Matrix M, Scalar U>
    decltype(auto) MatrixExpr<ExprID::Pow, M, U>::values(this auto&& self) noexcept {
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

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto pow_elem(M&& m, U&& x) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::Pow, M&&, U&&>(std::forward<M>(m), std::forward<U>(x));
    }
}
