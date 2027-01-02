/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.cuh"

namespace Physica {
    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    class device_obj<TensorExpr<ExprID::Div, X, U>>
            : public device_obj<BinaryTensorExpr<ExprID::Div, X, U>> {
        using This = device_obj<TensorExpr<ExprID::Div, X, U>>;
        using Base = device_obj<BinaryTensorExpr<ExprID::Div, X, U>>;
    public:
        using typename Base::IndexType;
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
        using Ref1 = std::conditional<Scalar<X>, X, add_device_obj_t<X>>::type;
        using Ref2 = std::conditional<Scalar<U>, U, add_device_obj_t<U>>::type;
    public:
        __host__ __device__ device_obj(Ref1 lhs, Ref2 rhs);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] __device__ T calc(const IndexType& indices) const;
        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    __host__ __device__ device_obj<TensorExpr<ExprID::Div, X, U>>::device_obj(Ref1 lhs, Ref2 rhs)
            : Base(std::forward<Ref1>(lhs), std::forward<Ref2>(rhs)) {
        if constexpr (Tensor<X>)
            assert(!Base::getRHS().isSubNormal() && "[Error]: Division overflow");
    }

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    __device__ auto device_obj<TensorExpr<ExprID::Div, X, U>>::calc(const IndexType& indices) const -> T {
        if constexpr (isReverseDiff()) {
            if constexpr (Tensor<X>)
                return Base::getLHS().values().calc(indices) / Base::getRHS().value();
            else
                return Base::getLHS().value() / Base::getRHS().values().calc(indices);
        }
        else {
            if constexpr (Tensor<X>)
                return Base::getLHS().calc(indices) / Base::getRHS();
            else
                return Base::getLHS() / Base::getRHS().calc(indices);
        }
    }

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    void device_obj<TensorExpr<ExprID::Div, X, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Tensor<X>) {
            if constexpr (ReverseDiff<X>) {
                if constexpr (Scalar<Grad>)
                    lhs.reverse(grad / rhs.value());
                else {
                    static_assert(Tensor<Grad>, "[Error]: Unexpected type");
                    lhs.reverse(divide_elem(grad, rhs.value()));
                }
            }
            if constexpr (ReverseDiff<U>) {
                if constexpr (Scalar<Grad>)
                    rhs.reverse(-grad * lhs.values().sum() / square(rhs.value()));
                else
                    rhs.reverse(-hadamard(grad, lhs.values()).sum() / square(rhs.value()));
            }
        }
        else {
            if constexpr (ReverseDiff<X>)
                lhs.reverse(divide_elem(grad, rhs.values()).sum());
            if constexpr (ReverseDiff<U>)
                rhs.reverse(divide_elem(-grad * lhs.value(), square_elem(rhs.values())));
        }
    }

    template<class X, class U> requires(Scalar<X> || Scalar<U>)
    __host__ __device__ decltype(auto) device_obj<TensorExpr<ExprID::Div, X, U>>::values(this auto&& self) noexcept {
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
    class device_obj<TensorExpr<ExprID::Div, X1, X2>>
            : public device_obj<BinaryTensorExpr<ExprID::Div, X1, X2>> {
        using This = device_obj<TensorExpr<ExprID::Div, X1, X2>>;
        using Base = device_obj<BinaryTensorExpr<ExprID::Div, X1, X2>>;
    public:
        using typename Base::IndexType;
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] __device__ T calc(const IndexType& indices) const;
        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X1, Tensor X2>
    __device__ auto device_obj<TensorExpr<ExprID::Div, X1, X2>>::calc(const IndexType& indices) const -> T {
        if constexpr (isReverseDiff())
            return Base::getLHS().values().calc(indices) / Base::getRHS().values().calc(indices);
        else {
            const auto lhs = Base::getLHS().calc(indices);
            const auto rhs = Base::getRHS().calc(indices);
            assert(!rhs.isSubNormal() && "[Error]: Division overflow");
            return lhs / rhs;
        }
    }

    template<Tensor X1, Tensor X2>
    void device_obj<TensorExpr<ExprID::Div, X1, X2>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (ReverseDiff<X1>)
            lhs.reverse(divide_elem(grad, rhs.values()));
        if constexpr (ReverseDiff<X2>) {
            if constexpr (Scalar<Grad>)
                rhs.reverse(divide_elem(-grad * lhs.values(), square_elem(rhs.values())));
            else {
                static_assert(Tensor<Grad>, "[Error]: Unexpected type");
                rhs.reverse(divide_elem(-hadamard(grad, lhs.values()), square_elem(rhs.values())));
            }
        }
    }

    template<Tensor X1, Tensor X2>
    __host__ __device__ decltype(auto) device_obj<TensorExpr<ExprID::Div, X1, X2>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator/(X&& x, U&& u) noexcept requires(DeviceObj<X>) {
        return device_obj<TensorExpr<ExprID::Div, remove_device_obj_t<X&&>, U&&>>(std::forward<X>(x), std::forward<U>(u));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto divide_elem(U&& u, X&& x) noexcept requires(DeviceObj<X>) {
        return device_obj<TensorExpr<ExprID::Div, U&&, remove_device_obj_t<X&&>>>(std::forward<U>(u), std::forward<X>(x));
    }

    template<Tensor X1, Tensor X2>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto divide_elem(X1&& x1, X2&& x2) noexcept requires(DeviceObj<X1> && DeviceObj<X2>) {
        return device_obj<TensorExpr<ExprID::Div, remove_device_obj_t<X1&&>, remove_device_obj_t<X2&&>>>(std::forward<X1>(x1), std::forward<X2>(x2));
    }
}
