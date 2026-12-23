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
        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const {
            return abs(Base::getExpr().calc(row, col));
        }

        [[nodiscard]] auto values(this auto&&) noexcept;
    };

    template<Matrix M>
    auto MatrixExpr<ExprID::Abs, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        return abs_elem(std::forward<Self>(self).getExpr().values());
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] inline auto abs_elem(M&& m) noexcept requires(!DeviceObj<M>) {
        if constexpr (instanceof<M, GEVM> && !std::remove_cvref_t<M>::isDiffable())
            return abs(std::forward<M>(m).getLHS()) * abs(std::forward<M>(m).getRHS().flatten()).transpose();
        else
            return MatrixExpr<ExprID::Abs, M&&>(std::forward<M>(m));
    }
}
