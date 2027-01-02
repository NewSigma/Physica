/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.cuh"

namespace Physica {
    template<Tensor X1, Tensor X2>
    class device_obj<TensorExpr<ExprID::Add, X1, X2>>
            : public device_obj<BinaryTensorExpr<ExprID::Add, X1, X2>> {
        using This = device_obj<TensorExpr<ExprID::Add, X1, X2>>;
        using Base = device_obj<BinaryTensorExpr<ExprID::Add, X1, X2>>;
    public:
        using typename Base::IndexType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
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
        void reverse(const Tensor auto& grad) const noexcept;
        using Base::reverse;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X1, Tensor X2>
    __device__ auto device_obj<TensorExpr<ExprID::Add, X1, X2>>::calc(const IndexType& indices) const -> T {
        if constexpr (isReverseDiff())
            return Base::getLHS().values().calc(indices) + Base::getRHS().values().calc(indices);
        else
            return Base::getLHS().calc(indices) + Base::getRHS().calc(indices);
    }

    template<Tensor X1, Tensor X2>
    void device_obj<TensorExpr<ExprID::Add, X1, X2>>::reverse(const Tensor auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto& lhs = Base::getLHS();
        const auto& rhs = Base::getRHS();
        if constexpr (Diffable<X1>)
            lhs.reverse(grad);
        if constexpr (Diffable<X2>)
            rhs.reverse(grad);
    }

    template<Tensor X, Scalar U>
    class device_obj<TensorExpr<ExprID::Add, X, U>>
            : public device_obj<BinaryTensorExpr<ExprID::Add, X, U>> {
        using This = device_obj<TensorExpr<ExprID::Add, X, U>>;
        using Base = device_obj<BinaryTensorExpr<ExprID::Add, X, U>>;
    public:
        using typename Base::IndexType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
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
        void reverse(const Tensor auto& grad) const noexcept;
        using Base::reverse;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Tensor X, Scalar U>
    __device__ auto device_obj<TensorExpr<ExprID::Add, X, U>>::calc(const IndexType& indices) const -> T {
        if constexpr (isReverseDiff())
            return Base::getLHS().values().calc(indices) + Base::getRHS().value();
        else
            return Base::getLHS().calc(indices) + Base::getRHS();
    }

    template<Tensor X, Scalar U>
    void device_obj<TensorExpr<ExprID::Add, X, U>>::reverse(const Tensor auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        if constexpr (Diffable<X>)
            Base::getLHS().reverse(grad);
        if constexpr (Diffable<U>)
            Base::getRHS().reverse(grad.sum());
    }

    template<Tensor X, Scalar U>
    __host__ __device__ decltype(auto) device_obj<TensorExpr<ExprID::Add, X, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }

    template<Tensor X, Tensor Y>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(X&& x, Y&& y) noexcept requires(DeviceObj<X> && DeviceObj<Y>) {
        if constexpr (!canonicalized(x, y))
            return std::forward<Y>(y) + std::forward<X>(x);
        else
            return device_obj<TensorExpr<ExprID::Add, remove_device_obj_t<X&&>, remove_device_obj_t<Y&&>>>(std::forward<X>(x), std::forward<Y>(y));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(X&& x, U&& u) noexcept requires(DeviceObj<X>) {
        return device_obj<TensorExpr<ExprID::Add, remove_device_obj_t<X&&>, U&&>>(std::forward<X>(x), std::forward<U>(u));
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(U&& u, X&& x) noexcept requires(DeviceObj<X>) {
        return std::forward<X>(x) + std::forward<U>(u);
    }
}
