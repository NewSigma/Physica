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
    class MatrixExpr<ExprID::Add, M, U>
            : public BinaryMatrixExpr<ExprID::Add, M, U> {
        using This = MatrixExpr<ExprID::Add, M, U>;
        using Base = BinaryMatrixExpr<ExprID::Add, M, U>;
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

    template<Matrix M, Scalar U>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Add, M, U>::assign(Matrix auto&& target) const {
        if constexpr (std::remove_cvref_t<M>::isFastAssign()) {
            target.assert_assign(*this);
            getLHS().template assign<P>(target);
            (target.flatten() + getRHS()).template assign<P>(target.flatten());
        }
        else if constexpr (MatrixMajor::isSameMajor<M, decltype(target)>())
            (getLHS().flatten() + getRHS()).template assign<P>(target.flatten());
        else
            Base::template assign<P>(target);
    }

    template<Matrix M, Scalar U>
    auto MatrixExpr<ExprID::Add, M, U>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return getLHS().calc(row, col) + getRHS();
    }

    template<Matrix M, Scalar U>
    void MatrixExpr<ExprID::Add, M, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Diffable<M>)
            lhs.reverse(grad);
        if constexpr (Diffable<U>) {
            using Grad = decltype(grad);
            if constexpr (Scalar<Grad>)
                rhs.reverse(grad * Trv(lhs.getRow() * lhs.getCol()));
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                rhs.reverse(grad.sum());
            }
        }
    }

    template<Matrix M, Scalar U>
    decltype(auto) MatrixExpr<ExprID::Add, M, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Vector V>
    class MatrixExpr<ExprID::Add, M, V>
            : public BinaryMatrixExpr<ExprID::Add, M, V> {
        using This = MatrixExpr<ExprID::Add, M, V>;
        using Base = BinaryMatrixExpr<ExprID::Add, M, V>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
        using typename Base::Trv;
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

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Vector V>
    auto MatrixExpr<ExprID::Add, M, V>::calc(size_t row, size_t col) const -> CoDiff<T> {
        if constexpr (RowVector<M>)
            return getLHS().calc(0, col) + getRHS().calc(row);
        else
            return getLHS().calc(row, col) + getRHS().calc(row);
    }

    template<Matrix M, Vector V>
    void MatrixExpr<ExprID::Add, M, V>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        using Grad = decltype(grad);
        if constexpr (Diffable<M>) {
            if constexpr (Scalar<Grad>)
                lhs.reverse(grad);
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                if constexpr (RowVector<M>)
                    lhs.reverse(grad.sum_rows().transpose());
                else
                    lhs.reverse(grad);
            }
        }
        if constexpr (Diffable<V>) {
            if constexpr (Scalar<Grad>)
                rhs.reverse(grad * Trv(lhs.getCol()));
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                rhs.reverse(grad.sum_cols());
            }
        }
    }

    template<Matrix M, Vector V>
    decltype(auto) MatrixExpr<ExprID::Add, M, V>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M1, Matrix M2>
    class MatrixExpr<ExprID::Add, M1, M2>
            : public BinaryMatrixExpr<ExprID::Add, M1, M2> {
        static_assert(canonicalized<M1, M2>());
        using Base = BinaryMatrixExpr<ExprID::Add, M1, M2>;
        using This = MatrixExpr<ExprID::Add, M1, M2>;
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
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isFastAssign() noexcept;
    };

    template<Matrix M1, Matrix M2>
    template<ExecutePolicy P>
    void MatrixExpr<ExprID::Add, M1, M2>::assign(Matrix auto&& target) const {
        constexpr bool Broadcast = RowVector<M1> || RowVector<M2>;
        if constexpr (Broadcast) {
            Base::template assign<P>(target);
            return;
        }

        constexpr bool FastAssign1 = std::remove_cvref_t<M1>::isFastAssign();
        constexpr bool FastAssign2 = std::remove_cvref_t<M2>::isFastAssign();
        if constexpr (FastAssign1 && !FastAssign2) {
            target.assert_assign(*this);
            getRHS().template assign<P>(target);
            getLHS().template assign_add<P>(target);
        }
        else if constexpr (FastAssign2) {
            target.assert_assign(*this);
            getLHS().template assign<P>(target);
            getRHS().template assign_add<P>(target);
        }
        else {
            constexpr bool SameMajor1 = MatrixMajor::isSameMajor<M1, decltype(target)>();
            constexpr bool SameMajor2 = MatrixMajor::isSameMajor<M2, decltype(target)>();
            if constexpr (SameMajor1 && SameMajor2)
                (getLHS().flatten() + getRHS().flatten()).template assign<P>(target.flatten());
            else
                Base::template assign<P>(target);
        }
    }

    template<Matrix M1, Matrix M2>
    auto MatrixExpr<ExprID::Add, M1, M2>::calc(size_t row, size_t col) const -> CoDiff<T> {
        return getLHS().calc(RowVector<M1> ? 0 : row, col) + getRHS().calc(RowVector<M2> ? 0 : row, col);
    }

    template<Matrix M1, Matrix M2>
    void MatrixExpr<ExprID::Add, M1, M2>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Diffable<M1>)
            lhs.reverse(grad);
        if constexpr (Diffable<M2>)
            rhs.reverse(grad);
    }

    template<Matrix M1, Matrix M2>
    decltype(auto) MatrixExpr<ExprID::Add, M1, M2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M1, Matrix M2>
    __host__ __device__ consteval bool MatrixExpr<ExprID::Add, M1, M2>::isFastAssign() noexcept {
        return std::remove_cvref_t<M1>::isFastAssign() || std::remove_cvref_t<M2>::isFastAssign();
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator+(M&& m, U&& x) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::Add, M&&, U&&>(std::forward<M>(m), std::forward<U>(x));
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator+(U&& x, M&& m) noexcept requires(!DeviceObj<M>) {
        return std::forward<M>(m) + std::forward<U>(x);
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] inline auto operator+(M&& m, V&& x) noexcept requires(!DeviceObj<M> && !DeviceObj<V>) {
        return MatrixExpr<ExprID::Add, M&&, V&&>(std::forward<M>(m), std::forward<V>(x));
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] inline auto operator+(V&& x, M&& m) noexcept requires(!DeviceObj<M> && !DeviceObj<V>) {
        return std::forward<M>(m) + std::forward<V>(x);
    }

    template<Matrix M1, Matrix M2>
    [[nodiscard, gnu::always_inline]] inline auto operator+(M1&& m1, M2&& m2) noexcept requires(!DeviceObj<M1> && !DeviceObj<M2>) {
        if constexpr (!canonicalized(m1, m2))
            return std::forward<M2>(m2) + std::forward<M1>(m1);
        else
            return MatrixExpr<ExprID::Add, M1&&, M2&&>(std::forward<M1>(m1), std::forward<M2>(m2));
    }
}
