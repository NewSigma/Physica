/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/TensorImpl/TensorExpr.cuh"

namespace Physica {
    template<Tensor X, Scalar U>
    class device_obj<TensorExpr<ExprID::Pow, X, U>>
            : public device_obj<BinaryTensorExpr<ExprID::Pow, X, U>> {
        using This = device_obj<TensorExpr<ExprID::Pow, X, U>>;
        using Base = device_obj<BinaryTensorExpr<ExprID::Pow, X, U>>;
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

    template<Tensor X, Scalar U>
    __device__ auto device_obj<TensorExpr<ExprID::Pow, X, U>>::calc(const IndexType& indices) const -> T {
        if constexpr (isReverseDiff())
            return pow(Base::getLHS().values().calc(indices), Base::getRHS().value());
        else
            return pow(Base::getLHS().calc(indices), Base::getRHS());
    }

    template<Tensor X, Scalar U>
    void device_obj<TensorExpr<ExprID::Pow, X, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getLHS();
        const auto& n = Base::getRHS();
        const auto factor = n.value() * pow_elem(expr.values(), n.value() - Tv(1));
        if constexpr (Scalar<Grad>) {
            expr.reverse(factor * grad);
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())).sum() * grad);
        }
        else {
            static_assert(Tensor<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())), grad).sum());
        }
    }

    template<Tensor X, Scalar U>
    __host__ __device__ decltype(auto) device_obj<TensorExpr<ExprID::Pow, X, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            if constexpr (Diffable<U>)
                return pow_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
            else
                return pow_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS());
        }
        else
            return std::forward<Self>(self);
    }

    template<Tensor X, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto pow_elem(X&& x, U&& u) noexcept requires(DeviceObj<X>) {
        return device_obj<TensorExpr<ExprID::Pow, remove_device_obj_t<X&&>, U&&>>(std::forward<X>(x), std::forward<U>(u));
    }
}
