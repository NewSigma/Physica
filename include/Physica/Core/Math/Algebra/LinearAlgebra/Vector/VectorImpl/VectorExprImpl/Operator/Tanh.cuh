/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/VectorExpr.cuh"

namespace Physica {
    template<Vector V>
    class device_obj<VectorExpr<ExprID::Tanh, V>>
            : public device_obj<UnaryVectorExpr<ExprID::Tanh, V>> {
        using Base = device_obj<UnaryVectorExpr<ExprID::Tanh, V>>;
    public:
        using typename Base::T;
        using typename Base::Tv;
        using Base::isReverseDiff;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t index, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const Vector auto& grad) const noexcept;
        void reverse(const Vector auto& y, const Vector auto& grad) const noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
    };

    template<Vector V>
    __device__ auto device_obj<VectorExpr<ExprID::Tanh, V>>::calc(size_t index, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(index, block);
        else
            return tanh(Base::getExpr().calc(index, block));
    }

    template<Vector V>
    void device_obj<VectorExpr<ExprID::Tanh, V>>::reverse(const Vector auto& grad) const noexcept {
        static_assert(isReverseDiff());
        const auto& expr = Base::getExpr();
        expr.reverse(hadamard(Tv(1) - square(tanh(expr.values())), grad));
    }

    template<Vector V>
    void device_obj<VectorExpr<ExprID::Tanh, V>>::reverse(const Vector auto& y, const Vector auto& grad) const noexcept {
        static_assert(isReverseDiff());
        const auto& expr = Base::getExpr();
        expr.reverse(hadamard(Tv(1) - square(y.values()), grad));
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<VectorExpr<ExprID::Tanh, V>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return tanh(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto tanh(V&& v) noexcept requires(DeviceObj<V>) {
        return device_obj<VectorExpr<ExprID::Tanh, remove_device_obj_t<V&&>>>(std::forward<V>(v));
    }
}
