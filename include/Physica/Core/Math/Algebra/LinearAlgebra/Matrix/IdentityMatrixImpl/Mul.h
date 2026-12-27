/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../IdentityMatrix.h"

namespace Physica {
    template<Matrix M, Scalar U> requires(instanceof_tx<M, IdentityMatrix>)
    class MatrixExpr<ExprID::Mul, M, U>
            : public BinaryMatrixExpr<ExprID::Mul, M, U> {
        using Base = BinaryMatrixExpr<ExprID::Mul, M, U>;
        using This = MatrixExpr<ExprID::Mul, M, U>;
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
        using Base::operator*;
        [[nodiscard]] auto operator*(this const This& self, Scalar auto&& x) noexcept;
        [[nodiscard]] auto operator-(this auto&&) noexcept;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_add(Matrix auto&& target) const;

        [[nodiscard]] T calc(size_t row, size_t col) const;

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Scalar U> requires(instanceof_tx<M, IdentityMatrix>)
    auto MatrixExpr<ExprID::Mul, M, U>::operator*(this const This& self, Scalar auto&& x) noexcept {
        return self.getLHS() * (x * self.getRHS());
    }

    template<Matrix M, Scalar U> requires(instanceof_tx<M, IdentityMatrix>)
    auto MatrixExpr<ExprID::Mul, M, U>::operator-(this auto&& self) noexcept {
        using Self = decltype(self);
        return std::forward<Self>(self).getLHS() * (-std::forward<Self>(self).getRHS());
    }

    template<Matrix M, Scalar U> requires(instanceof_tx<M, IdentityMatrix>)
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign(Matrix auto&& target) const {
        target.assert_assign(*this);
        target.zeros();
        assign_add<P>(target);
    }

    template<Matrix M, Scalar U> requires(instanceof_tx<M, IdentityMatrix>)
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign_add(Matrix auto&& target) const {
        target.assert_assign(*this);
        target.diag() += getRHS();
    }

    template<Matrix M, Scalar U> requires(instanceof_tx<M, IdentityMatrix>)
    auto MatrixExpr<ExprID::Mul, M, U>::calc(size_t row, size_t col) const -> T {
        return row != col ? T(0) : getRHS();
    }

    template<Matrix M, Scalar U> requires(instanceof_tx<M, IdentityMatrix>)
    decltype(auto) MatrixExpr<ExprID::Mul, M, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() * std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }
}
