/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.h"

namespace Physica {
    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    class MatrixExpr<ExprID::Div, T, U>
            : public BinaryMatrixExpr<ExprID::Div, T, U> {
        using This = MatrixExpr<ExprID::Div, T, U>;
        using Base = BinaryMatrixExpr<ExprID::Div, T, U>;
    public:
        using typename Base::ScalarType;
    protected:
        using typename Base::Tv;
    public:
        MatrixExpr(T lhs, U rhs);
        MatrixExpr(const MatrixExpr&) = default;
        MatrixExpr(MatrixExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] CoDiff<ScalarType> calc(size_t row, size_t col) const;

        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    MatrixExpr<ExprID::Div, T, U>::MatrixExpr(T lhs, U rhs) : Base(std::forward<T>(lhs), std::forward<U>(rhs)) {
        if constexpr (Matrix<T>)
            assert(!Base::getRHS().isSubNormal() && "[Error]: Division overflow");
    }

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    auto MatrixExpr<ExprID::Div, T, U>::calc(size_t row, size_t col) const -> CoDiff<ScalarType> {
        if constexpr (Matrix<T>)
            return Base::getLHS().calc(row, col) / Base::getRHS();
        else
            return Base::getLHS() / Base::getRHS().calc(row, col);
    }

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    void MatrixExpr<ExprID::Div, T, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Matrix<T>) {
            if constexpr (Diffable<T>) {
                if constexpr (Scalar<Grad>)
                    lhs.reverse(grad / rhs.value());
                else {
                    static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                    lhs.reverse(divide_elem(grad, rhs.value()));
                }
            }
            if constexpr (Diffable<U>) {
                if constexpr (Scalar<Grad>)
                    rhs.reverse(-grad * lhs.values().sum() / square(rhs.value()));
                else
                    rhs.reverse(-hadamard(grad, lhs.values()).sum() / square(rhs.value()));
            }
        }
        else {
            if constexpr (Diffable<T>)
                lhs.reverse(divide_elem(grad, rhs.values()).sum());
            if constexpr (Diffable<U>)
                rhs.reverse(divide_elem(-grad * lhs.value(), square_elem(rhs.values())));
        }
    }

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    decltype(auto) MatrixExpr<ExprID::Div, T, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            if constexpr (Matrix<T>)
                return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
            else
                return divide_elem(std::forward<Self>(self).getLHS().value(), std::forward<Self>(self).getRHS().values());
        }
        else
            return std::forward<Self>(self);
    }

    template<class T, class U> requires(Vector<T> || Vector<U>)
    class MatrixExpr<ExprID::Div, T, U>
            : public BinaryMatrixExpr<ExprID::Div, T, U> {
        using This = MatrixExpr<ExprID::Div, T, U>;
        using Base = BinaryMatrixExpr<ExprID::Div, T, U>;
    public:
        using typename Base::ScalarType;
    protected:
        using typename Base::Tv;
    public:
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

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<class T, class U> requires(Vector<T> || Vector<U>)
    auto MatrixExpr<ExprID::Div, T, U>::calc(size_t row, size_t col) const -> CoDiff<ScalarType> {
        if constexpr (Matrix<T>)
            return Base::getLHS().calc(RowVector<T> ? 0 : row, col) / Base::getRHS().calc(row);
        else
            return Base::getLHS().calc(row) / Base::getRHS().calc(RowVector<U> ? 0 : row, col);
    }

    template<class T, class U> requires(Vector<T> || Vector<U>)
    void MatrixExpr<ExprID::Div, T, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Matrix<T>) {
            if constexpr (Diffable<T>) {
                if constexpr (RowVector<T>)
                    lhs.reverse(divide_elem(grad, rhs.values()).sum_rows().transpose());
                else
                    lhs.reverse(divide_elem(grad, rhs.values()));
            }
            if constexpr (Diffable<U>) {
                if constexpr (Scalar<Grad>)
                    rhs.reverse(divide(-grad * lhs.values().sum_cols(), square(rhs.values())));
                else {
                    static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                    rhs.reverse(divide(-hadamard(grad, lhs.values()).sum_cols(), square(rhs.values())));
                }
            }
        }
        else {
            if constexpr (Diffable<T>)
                lhs.reverse(divide_elem(grad, rhs.values()).sum_cols());
            if constexpr (Diffable<U>) {
                if constexpr (Scalar<Grad>) {
                    if constexpr (RowVector<U>)
                        rhs.reverse(divide_elem(-grad * lhs.values().sum(), square(rhs.values())));
                    else
                        rhs.reverse(divide_elem(-grad * divide_elem(lhs.values(), rhs.values()), rhs.values()));
                }
                else {
                    static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                    rhs.reverse(divide_elem(-hadamard(grad, divide_elem(lhs.values(), rhs.values())), rhs.values()));
                }
            }
        }
    }

    template<class T, class U> requires(Vector<T> || Vector<U>)
    decltype(auto) MatrixExpr<ExprID::Div, T, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M1, Matrix M2>
    class MatrixExpr<ExprID::Div, M1, M2>
            : public BinaryMatrixExpr<ExprID::Div, M1, M2> {
        using This = MatrixExpr<ExprID::Div, M1, M2>;
        using Base = BinaryMatrixExpr<ExprID::Div, M1, M2>;
    public:
        using typename Base::ScalarType;
    protected:
        using typename Base::Tv;
    public:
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

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M1, Matrix M2>
    auto MatrixExpr<ExprID::Div, M1, M2>::calc(size_t row, size_t col) const -> CoDiff<ScalarType> {
        const auto lhs = getLHS().calc(RowVector<M1> ? 0 : row, col);
        const auto rhs = getRHS().calc(RowVector<M2> ? 0 : row, col);
        assert(!rhs.isSubNormal() && "[Error]: Division overflow");
        return lhs / rhs;
    }

    template<Matrix M1, Matrix M2>
    void MatrixExpr<ExprID::Div, M1, M2>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Diffable<M1>)
            lhs.reverse(divide_elem(grad, rhs.values()));
        if constexpr (Diffable<M2>) {
            if constexpr (Scalar<Grad>)
                rhs.reverse(divide_elem(-grad * lhs.values(), square_elem(rhs.values())));
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                rhs.reverse(divide_elem(-hadamard(grad, lhs.values()), square_elem(rhs.values())));
            }
        }
    }

    template<Matrix M1, Matrix M2>
    decltype(auto) MatrixExpr<ExprID::Div, M1, M2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto divide_elem(M&& m, U&& x) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::Div, M&&, U&&>(std::forward<M>(m), std::forward<U>(x));
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto divide_elem(U&& x, M&& m) noexcept requires(!DeviceObj<M>) {
        return MatrixExpr<ExprID::Div, U&&, M&&>(std::forward<U>(x), std::forward<M>(m));
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] inline auto divide_elem(M&& m, V&& x) noexcept requires(!DeviceObj<M> && !DeviceObj<V>) {
        return MatrixExpr<ExprID::Div, M&&, V&&>(std::forward<M>(m), std::forward<V>(x));
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] inline auto divide_elem(V&& x, M&& m) noexcept requires(!DeviceObj<M> && !DeviceObj<V>) {
        return MatrixExpr<ExprID::Div, V&&, M&&>(std::forward<V>(x), std::forward<M>(m));
    }

    template<Matrix M1, Matrix M2>
    [[nodiscard, gnu::always_inline]] inline auto divide_elem(M1&& m1, M2&& m2) noexcept requires(!DeviceObj<M1> && !DeviceObj<M2>) {
        return MatrixExpr<ExprID::Div, M1&&, M2&&>(std::forward<M1>(m1), std::forward<M2>(m2));
    }
}
