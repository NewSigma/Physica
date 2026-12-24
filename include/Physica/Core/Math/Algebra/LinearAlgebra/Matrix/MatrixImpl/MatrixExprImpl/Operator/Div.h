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
        using Base = BinaryMatrixExpr<ExprID::Div, T, U>;
    public:
        using typename Base::ScalarType;
    protected:
        using typename Base::Tv;
    public:
        MatrixExpr(T lhs, U rhs) : Base(std::forward<T>(lhs), std::forward<U>(rhs)) {
            if constexpr (Matrix<T>)
                assert(!Base::getRHS().isSubNormal() && "[Error]: Division overflow");
        }
        /* Operations */
        [[nodiscard]] CoDiff<ScalarType> calc(size_t row, size_t col) const {
            if constexpr (Matrix<T>)
                return Base::getLHS().calc(row, col) / Base::getRHS();
            else
                return Base::getLHS() / Base::getRHS().calc(row, col);
        }

        [[nodiscard]] auto values(this auto&& self) noexcept;
    };

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    auto MatrixExpr<ExprID::Div, T, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Matrix<T>)
            return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
        else
            return divide_elem(std::forward<Self>(self).getLHS().value(), std::forward<Self>(self).getRHS().values());
    }

    template<class T, class U> requires(Vector<T> || Vector<U>)
    class MatrixExpr<ExprID::Div, T, U>
            : public BinaryMatrixExpr<ExprID::Div, T, U> {
        using Base = BinaryMatrixExpr<ExprID::Div, T, U>;
    public:
        using typename Base::ScalarType;
    protected:
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        [[nodiscard]] CoDiff<ScalarType> calc(size_t row, size_t col) const {
            if constexpr (Matrix<T>)
                return Base::getLHS().calc(row, col) / Base::getRHS().calc(row);
            else
                return Base::getLHS().calc(row) / Base::getRHS().calc(row, col);
        }

        [[nodiscard]] auto values(this auto&& self) noexcept;
    };

    template<class T, class U> requires(Vector<T> || Vector<U>)
    auto MatrixExpr<ExprID::Div, T, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
    }

    template<Matrix M1, Matrix M2>
    class MatrixExpr<ExprID::Div, M1, M2>
            : public BinaryMatrixExpr<ExprID::Div, M1, M2> {
        using Base = BinaryMatrixExpr<ExprID::Div, M1, M2>;
    public:
        using typename Base::ScalarType;
    protected:
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        [[nodiscard]] CoDiff<ScalarType> calc(size_t row, size_t col) const;

        void reverse(const Matrix auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] auto values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M1, Matrix M2>
    auto MatrixExpr<ExprID::Div, M1, M2>::calc(size_t row, size_t col) const -> CoDiff<ScalarType> {
        assert(!getRHS().calc(row, col).isSubNormal() && "[Error]: Division overflow");
        return getLHS().calc(row, col) / getRHS().calc(row, col);
    }

    template<Matrix M1, Matrix M2>
    void MatrixExpr<ExprID::Div, M1, M2>::reverse(const Matrix auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Diffable<M1>)
            lhs.reverse(divide_elem(grad, rhs.values()));
        if constexpr (Diffable<M2>)
            rhs.reverse(divide_elem(-hadamard(grad, lhs.values()), square_elem(rhs.values())));
    }

    template<Matrix M1, Matrix M2>
    auto MatrixExpr<ExprID::Div, M1, M2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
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
