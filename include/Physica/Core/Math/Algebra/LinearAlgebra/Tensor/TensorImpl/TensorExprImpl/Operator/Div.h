/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.h"

namespace Physica {
    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    class TensorExpr<ExprID::Div, X, U>
            : public BinaryTensorExpr<ExprID::Div, X, U> {
        using This = TensorExpr<ExprID::Div, X, U>;
        using Base = BinaryTensorExpr<ExprID::Div, X, U>;
    public:
        using typename Base::IndexType;
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        TensorExpr(X lhs, U rhs);
        TensorExpr(const TensorExpr&) = default;
        TensorExpr(TensorExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(const IndexType& indices) const;
        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    TensorExpr<ExprID::Div, X, U>::TensorExpr(X lhs, U rhs) : Base(std::forward<X>(lhs), std::forward<U>(rhs)) {
        if constexpr (Tensor<X>)
            assert(!Base::getRHS().isSubNormal() && "[Error]: Division overflow");
    }

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    auto TensorExpr<ExprID::Div, X, U>::calc(const IndexType& indices) const -> CoDiff<T> {
        if constexpr (Tensor<X>)
            return Base::getLHS().calc(indices) / Base::getRHS();
        else
            return Base::getLHS() / Base::getRHS().calc(indices);
    }

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    void TensorExpr<ExprID::Div, X, U>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Tensor<X>) {
            if constexpr (Diffable<X>) {
                if constexpr (Scalar<Grad>)
                    lhs.reverse(grad / rhs.value());
                else {
                    static_assert(Tensor<Grad>, "[Error]: Unexpected type");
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
            if constexpr (Diffable<X>)
                lhs.reverse(divide_elem(grad, rhs.values()).sum());
            if constexpr (Diffable<U>)
                rhs.reverse(divide_elem(-grad * lhs.value(), square_elem(rhs.values())));
        }
    }

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    decltype(auto) TensorExpr<ExprID::Div, X, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            if constexpr (Tensor<X>)
                return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
            else
                return divide_elem(std::forward<Self>(self).getLHS().value(), std::forward<Self>(self).getRHS().values());
        }
        else
            return std::forward<Self>(self);
    }

    template<Tensor X1, Tensor X2>
    class TensorExpr<ExprID::Div, X1, X2>
            : public BinaryTensorExpr<ExprID::Div, X1, X2> {
        using This = TensorExpr<ExprID::Div, X1, X2>;
        using Base = BinaryTensorExpr<ExprID::Div, X1, X2>;
    public:
        using typename Base::IndexType;
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        TensorExpr(const TensorExpr&) = default;
        TensorExpr(TensorExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(const IndexType& indices) const;
        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X1, Tensor X2>
    auto TensorExpr<ExprID::Div, X1, X2>::calc(const IndexType& indices) const -> CoDiff<T> {
        const auto lhs = Base::getLHS().calc(indices);
        const auto rhs = Base::getRHS().calc(indices);
        assert(!rhs.isSubNormal() && "[Error]: Division overflow");
        return lhs / rhs;
    }

    template<Tensor X1, Tensor X2>
    void TensorExpr<ExprID::Div, X1, X2>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Diffable<X1>)
            lhs.reverse(divide_elem(grad, rhs.values()));
        if constexpr (Diffable<X2>) {
            if constexpr (Scalar<Grad>)
                rhs.reverse(divide_elem(-grad * lhs.values(), square_elem(rhs.values())));
            else {
                static_assert(Tensor<Grad>, "[Error]: Unexpected type");
                rhs.reverse(divide_elem(-hadamard(grad, lhs.values()), square_elem(rhs.values())));
            }
        }
    }

    template<Tensor X1, Tensor X2>
    decltype(auto) TensorExpr<ExprID::Div, X1, X2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator/(X&& x, U&& u) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Div, X&&, U&&>(std::forward<X>(x), std::forward<U>(u));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto divide_elem(U&& u, X&& x) noexcept requires(!DeviceObj<X>) {
        return TensorExpr<ExprID::Div, U&&, X&&>(std::forward<U>(u), std::forward<X>(x));
    }

    template<Tensor X1, Tensor X2>
    [[nodiscard, gnu::always_inline]] inline auto divide_elem(X1&& x1, X2&& x2) noexcept requires(!DeviceObj<X1> && !DeviceObj<X2>) {
        return TensorExpr<ExprID::Div, X1&&, X2&&>(std::forward<X1>(x1), std::forward<X2>(x2));
    }
}
