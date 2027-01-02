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
    class device_obj<TensorExpr<ExprID::Abs, X>>
            : public device_obj<UnaryTensorExpr<ExprID::Abs, X>> {
        using This = device_obj<TensorExpr<ExprID::Abs, X>>;
        using Base = device_obj<UnaryTensorExpr<ExprID::Abs, X>>;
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
    __device__ auto device_obj<TensorExpr<ExprID::Abs, X>>::calc(const IndexType& indices) const -> T {
        if constexpr (isReverseDiff())
            return abs(Base::getExpr().values().calc(indices));
        else
            return abs(Base::getExpr().calc(indices));
    }

    template<Tensor X>
    void device_obj<TensorExpr<ExprID::Abs, X>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getExpr();
        const auto values = expr.values();
        const auto unitVal = unit_elem(values);
        const auto conjugateUnit = [&]() -> decltype(auto) {
            if constexpr (std::remove_cvref_t<decltype(values)>::isComplex())
                return unitVal.conjugate();
            else
                return unitVal;
        }();
        const auto factor = conjugateUnit;
        if constexpr (Scalar<Grad>)
            expr.reverse(factor * grad);
        else {
            static_assert(Tensor<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
        }
    }

    template<Tensor X>
    __host__ __device__ decltype(auto) device_obj<TensorExpr<ExprID::Abs, X>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return abs_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Tensor X>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto abs_elem(X&& x) noexcept requires(DeviceObj<X>) {
        return device_obj<TensorExpr<ExprID::Abs, remove_device_obj_t<X&&>>>(std::forward<X>(x));
    }
}
