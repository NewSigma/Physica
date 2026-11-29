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
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const;

        [[nodiscard]] auto values(this auto&&) noexcept;
        /* Getters */
        using Base::getExpr;
    };

    template<Matrix M>
    auto MatrixExpr<ExprID::ExpM1, M>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return expm1(getExpr().calc(row, col));
    }

    template<Matrix M>
    auto MatrixExpr<ExprID::ExpM1, M>::values(this auto&& self) noexcept {
        return expm1_elem(std::forward<decltype(self)>(self).getExpr().values());
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] inline auto expm1_elem(M&& m) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::ExpM1, M&&>(std::forward<M>(m));
    }
}
