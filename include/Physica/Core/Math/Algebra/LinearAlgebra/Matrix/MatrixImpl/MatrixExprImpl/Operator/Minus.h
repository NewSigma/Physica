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
        using This = MatrixExpr<ExprID::Minus, M>;
        using Base = UnaryMatrixExpr<ExprID::Minus, M>;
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
        void assign(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_add(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_add_base(Matrix auto&& target) const;

        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const;
        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isFastAssign() noexcept;
    private:
        template<class Expr, class Target>
        [[nodiscard]] __host__ __device__ consteval static bool handleGEMM() noexcept;
        /* Friends */
        friend class device_obj<MatrixExpr<ExprID::Minus, M>>;
    };

    template<Matrix M>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Minus, M>::assign(Matrix auto&& target) const {
        if constexpr (handleGEMM<M, decltype(target)>()) {
            target.assert_assign(*this);
            Base::getExpr().template assign_scale_add<P>(target, Tv(-1), Tv(0));
        }
        else
            Base::template assign<P>(target);
    }

    template<Matrix M>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Minus, M>::assign_add(Matrix auto&& target) const {
        if constexpr (handleGEMM<M, decltype(target)>())
            Base::getExpr().template assign_scale_add<P>(target, Tv(-1), Tv(1));
        else
            assign_add_base<P>(target);
    }

    template<Matrix M>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Minus, M>::assign_add_base(Matrix auto&& target) const {
        Base::template assign_add<P>(target);
    }

    template<Matrix M>
    auto MatrixExpr<ExprID::Minus, M>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return -Base::getExpr().calc(row, col);
    }

    template<Matrix M>
    void MatrixExpr<ExprID::Minus, M>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        Base::getExpr().reverse(-grad);
    }

    template<Matrix M>
    decltype(auto) MatrixExpr<ExprID::Minus, M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return -std::forward<Self>(self).getExpr().values();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    __host__ __device__ consteval bool MatrixExpr<ExprID::Minus, M>::isFastAssign() noexcept {
        using X = remove_device_obj_t<std::remove_cvref_t<M>>;
        return instanceof<X, GEMM> || instanceof<X, ChainedGEMM>;
    }

    template<Matrix M>
    template<class Expr, class Target>
    __host__ __device__ consteval bool MatrixExpr<ExprID::Minus, M>::handleGEMM() noexcept {
        using X = remove_device_obj_t<std::remove_cvref_t<Expr>>;
        if constexpr (instanceof<X, GEMM> || instanceof<X, ChainedGEMM>)
            return requires(Expr&& expr, Target&& target) { expr.assign_scale_add(target, Tv{}, Tv{}); };
        else
            return false;
    }
}
