/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.cuh"

namespace Physica {
    template<Tensor X>
    class device_obj<TensorExpr<ExprID::Minus, X>>
            : public device_obj<UnaryTensorExpr<ExprID::Minus, X>> {
        using This = device_obj<TensorExpr<ExprID::Minus, X>>;
        using Base = device_obj<UnaryTensorExpr<ExprID::Minus, X>>;
    public:
        using typename Base::IndexType;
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
        using Base::getExpr;
    };

    template<Tensor X>
    __device__ auto device_obj<TensorExpr<ExprID::Minus, X>>::calc(const IndexType& indices) const -> T {
        if constexpr (isReverseDiff())
            return -Base::getExpr().values().calc(indices);
        else
            return -Base::getExpr().calc(indices);
    }

    template<Tensor X>
    void device_obj<TensorExpr<ExprID::Minus, X>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        Base::getExpr().reverse(-grad);
    }

    template<Tensor X>
    __host__ __device__ decltype(auto) device_obj<TensorExpr<ExprID::Minus, X>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return -std::forward<Self>(self).getExpr().values();
        else
            return std::forward<Self>(self);
    }

    template<Tensor X>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator-(X&& x) noexcept requires(DeviceObj<X>) {
        return device_obj<TensorExpr<ExprID::Minus, remove_device_obj_t<X&&>>>(std::forward<X>(x));
    }
}
