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
    class MatrixExpr<ExprID::Minus, M>
            : public UnaryMatrixExpr<ExprID::Minus, M> {
        using Base = UnaryMatrixExpr<ExprID::Minus, M>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign_add(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_add_base(Matrix auto&& target) const;
        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const { return -Base::getExpr().calc(row, col); }

        [[nodiscard]] auto values(this auto&&) noexcept;
    };

    template<Matrix M>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Minus, M>::assign_add(Matrix auto&& target) const {
        if constexpr (instanceof<M, GEMM>)
            Base::getExpr().template assign_scale_add<P>(target, -1);
        else
            assign_add_base<P>(target);
    }

    template<Matrix M>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Minus, M>::assign_add_base(Matrix auto&& target) const {
        Base::template assign_add<P>(target);
    }

    template<Matrix M>
    auto MatrixExpr<ExprID::Minus, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        return -std::forward<Self>(self).getExpr().values();
    }
}
