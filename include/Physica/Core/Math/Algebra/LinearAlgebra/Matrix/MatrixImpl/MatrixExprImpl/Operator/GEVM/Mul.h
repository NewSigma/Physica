/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../Mul.h"

namespace Physica {
    template<Matrix M, Scalar U> requires(instanceof<M, GEVM>)
    class MatrixExpr<ExprID::Mul, M, U> : public BinaryMatrixExpr<ExprID::Mul, M, U> {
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
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto& target) const;
        void assign_mkl(Matrix auto& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_base(Matrix auto& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_add(Matrix auto& target) const;

        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const;

        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Scalar U> requires(instanceof<M, GEVM>)
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign(Matrix auto& target) const {
        assign_base<P>(target);
    }

    template<Matrix M, Scalar U> requires(instanceof<M, GEVM>)
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign_base(Matrix auto& target) const {
        const auto& vec = getLHS().getLHS();
        const auto& mat = getLHS().getRHS();
        ((getRHS() * vec) * mat).template assign<P>(target);
    }

    template<Matrix M, Scalar U> requires(instanceof<M, GEVM>)
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign_add(Matrix auto& target) const {
        const auto& vec = getLHS().getLHS();
        const auto& mat = getLHS().getRHS();
        ((getRHS() * vec) * mat).template assign_add<P>(target);
    }

    template<Matrix M, Scalar U> requires(instanceof<M, GEVM>)
    auto MatrixExpr<ExprID::Mul, M, U>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return getLHS().calc(row, col) * getRHS();
    }

    template<Matrix M, Scalar U> requires(instanceof<M, GEVM>)
    void MatrixExpr<ExprID::Mul, M, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        if constexpr (Diffable<M>)
            getLHS().reverse(grad * getRHS().value());
        if constexpr (Diffable<U>) {
            if constexpr (Scalar<Grad>)
                getRHS().reverse(grad * getLHS().values().sum());
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                getRHS().reverse(hadamard(getLHS().values(), grad).sum());
            }
        }
    }

    template<Matrix M, Scalar U> requires(instanceof<M, GEVM>)
    decltype(auto) MatrixExpr<ExprID::Mul, M, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() * std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }
}
