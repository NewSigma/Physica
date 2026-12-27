/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.h"

namespace Physica {
    template<Matrix M, Scalar U>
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
        template<ExecutePolicy P = Sequential>
        void assign_add_base(Matrix auto&& target) const;

        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const;

        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] T trace() const { return getLHS().trace() * getRHS(); }
        [[nodiscard]] T sum() const { return getLHS().sum() * getRHS(); }

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    private:
        template<class Expr, class Target>
        [[nodiscard]] __host__ __device__ consteval static bool handleGEMM() noexcept;
        /* Friends */
        friend class device_obj<MatrixExpr<ExprID::Mul, M, U>>;
    };

    template<Matrix M, Scalar U>
    auto MatrixExpr<ExprID::Mul, M, U>::operator*(this const This& self, Scalar auto&& x) noexcept {
        return self.getLHS() * (self.getRHS() * x);
    }

    template<Matrix M, Scalar U>
    auto MatrixExpr<ExprID::Mul, M, U>::operator-(this auto&& self) noexcept {
        using Self = decltype(self);
        return std::forward<Self>(self).getLHS() * (-std::forward<Self>(self).getRHS());
    }

    template<Matrix M, Scalar U>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign(Matrix auto&& target) const {
        if constexpr (handleGEMM<M, decltype(target)>()) {
            target.assert_assign(*this);
            getLHS().template assign_scale_add<P>(target, getRHS(), Tv(0));
        }
        else if constexpr (MatrixMajor::isSameMajor<M, decltype(target)>())
            (getLHS().flatten() * getRHS()).template assign<P>(target.flatten());
        else
            Base::template assign<P>(target);
    }

    template<Matrix M, Scalar U>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign_add(Matrix auto&& target) const {
        if constexpr (handleGEMM<M, decltype(target)>())
            getLHS().template assign_scale_add<P>(target, getRHS(), Tv(1));
        else
            assign_add_base<P>(target);
    }

    template<Matrix M, Scalar U>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M, U>::assign_add_base(Matrix auto&& target) const {
        Base::template assign_add<P>(target);
    }

    template<Matrix M, Scalar U>
    auto MatrixExpr<ExprID::Mul, M, U>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return getLHS().calc(row, col) * getRHS();
    }

    template<Matrix M, Scalar U>
    void MatrixExpr<ExprID::Mul, M, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        if constexpr (Diffable<M>)
            getLHS().reverse(grad * getRHS().value());
        if constexpr (Diffable<U>) {
            using Grad = decltype(grad);
            if constexpr (Scalar<Grad>)
                getRHS().reverse(grad * getLHS().values().sum());
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                getRHS().reverse(hadamard(getLHS().values(), grad).sum());
            }
        }
    }

    template<Matrix M, Scalar U>
    decltype(auto) MatrixExpr<ExprID::Mul, M, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() * std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Scalar U>
    template<class Expr, class Target>
    __host__ __device__ consteval bool MatrixExpr<ExprID::Mul, M, U>::handleGEMM() noexcept {
        using X = remove_device_obj_t<std::remove_cvref_t<Expr>>;
        if constexpr (instanceof<X, GEMM> || instanceof<X, ChainedGEMM>)
            return requires(Expr&& expr, Target&& target) { expr.assign_scale_add(target, Tv{}, Tv{}); };
        else
            return false;
    }

    template<Matrix M1, Matrix M2>
    class MatrixExpr<ExprID::Mul, M1, M2>
            : public BinaryMatrixExpr<ExprID::Mul, M1, M2> {
        using This = MatrixExpr<ExprID::Mul, M1, M2>;
        static_assert(canonicalized<M1, M2>());
        using Base = BinaryMatrixExpr<ExprID::Mul, M1, M2>;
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
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto&& target) const;

        [[nodiscard]] CoDiff<T> calc(size_t row, size_t col) const;

        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M1, Matrix M2>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Mul, M1, M2>::assign(Matrix auto&& target) const {
        constexpr bool SameMajor1 = MatrixMajor::isSameMajor<M1, decltype(target)>();
        constexpr bool SameMajor2 = MatrixMajor::isSameMajor<M2, decltype(target)>();
        constexpr bool Broadcast = RowVector<M1> || RowVector<M2>;
        if constexpr (SameMajor1 && SameMajor2 && !Broadcast)
            hadamard(getLHS().flatten(), getRHS().flatten()).template assign<P>(target.flatten());
        else
            Base::template assign<P>(target);
    }

    template<Matrix M1, Matrix M2>
    auto MatrixExpr<ExprID::Mul, M1, M2>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return getLHS().calc(RowVector<M1> ? 0 : row, col) * getRHS().calc(RowVector<M2> ? 0 : row, col);
    }

    template<Matrix M1, Matrix M2>
    void MatrixExpr<ExprID::Mul, M1, M2>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Scalar<Grad>) {
            if constexpr (Diffable<M1>)
                lhs.reverse(rhs.values() * grad);
            if constexpr (Diffable<M2>)
                rhs.reverse(lhs.values() * grad);
        }
        else {
            static_assert(Matrix<Grad>);
            if constexpr (Diffable<M1>)
                lhs.reverse(hadamard(rhs.values(), grad));
            if constexpr (Diffable<M2>)
                rhs.reverse(hadamard(lhs.values(), grad));
        }
    }

    template<Matrix M1, Matrix M2>
    decltype(auto) MatrixExpr<ExprID::Mul, M1, M2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return hadamard(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator*(M&& m, U&& x) noexcept requires(!DeviceObj<M>) {
        using X = remove_device_obj_t<std::remove_cvref_t<M>>;
        if constexpr (instanceof_x<X, MatrixExpr>) {
            if constexpr (X::getExprID() == ExprID::Minus)
                return std::forward<M>(m).getExpr() * (-std::forward<U>(x));
            else
                return MatrixExpr<ExprID::Mul, M&&, U&&>(std::forward<M>(m), std::forward<U>(x));
        }
        else
            return MatrixExpr<ExprID::Mul, M&&, U&&>(std::forward<M>(m), std::forward<U>(x));
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator*(U&& x, M&& m) noexcept requires(!DeviceObj<M>) {
        return std::forward<M>(m) * std::forward<U>(x);
    }

    template<Matrix M1, Matrix M2>
    [[nodiscard, gnu::always_inline]] inline auto hadamard(M1&& m1, M2&& m2) noexcept requires(!DeviceObj<M1> && !DeviceObj<M2>) {
        if constexpr (!canonicalized(m1, m2))
            return hadamard(std::forward<M2>(m2), std::forward<M1>(m1));
        else
            return MatrixExpr<ExprID::Mul, M1&&, M2&&>(std::forward<M1>(m1), std::forward<M2>(m2));
    }
}

#include "GEVM/Mul.h"
