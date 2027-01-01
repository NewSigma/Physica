/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/VectorExpr.cuh"

namespace Physica {
    template<Vector V>
    class device_obj<VectorExpr<ExprID::Softmax, V>>
            : public device_obj<UnaryVectorExpr<ExprID::Softmax, V>> {
        using Base = device_obj<UnaryVectorExpr<ExprID::Softmax, V>>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        __host__ __device__ void assign(Vector auto&& v) const;

        using Base::calc;
        using Base::calc_value;
        [[nodiscard]] __device__ T calc(size_t i, instanceof_x<ThreadBlock> auto block) const;
        [[nodiscard]] __device__ Tv calc_value(size_t i, instanceof_x<ThreadBlock> auto block) const;
        [[nodiscard]] __device__ T calc(size_t i, T lnsumexp) const;
        [[nodiscard]] __device__ Tv calc_value(size_t i, Tv lnsumexp) const;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
    };

    template<Vector V>
    __device__ auto device_obj<VectorExpr<ExprID::Softmax, V>>::calc(size_t i, instanceof_x<ThreadBlock> auto block) const -> T {
        return Base::getExpr().softmax(i, block);
    }

    template<Vector V>
    __device__ auto device_obj<VectorExpr<ExprID::Softmax, V>>::calc_value(size_t i, instanceof_x<ThreadBlock> auto block) const -> Tv {
        return Base::calc_value(i, block);
    }

    template<Vector V>
    template<ExecutePolicy P>
    __host__ __device__ void device_obj<VectorExpr<ExprID::Softmax, V>>::assign(Vector auto&& v) const {
        if constexpr (IsHost())
            Base::assign(v);
        else {
            const auto& expr = Base::getExpr();
            const T factor = expr.lnSumExp();
            v = exp(expr - factor);
        }
    }

    template<Vector V>
    __device__ auto device_obj<VectorExpr<ExprID::Softmax, V>>::calc(size_t i, T lnsumexp) const -> T {
        return exp(Base::getExpr().calc(i) - lnsumexp);
    }

    template<Vector V>
    __device__ auto device_obj<VectorExpr<ExprID::Softmax, V>>::calc_value(size_t i, Tv lnsumexp) const -> Tv {
        return values().calc(i, lnsumexp);
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<VectorExpr<ExprID::Softmax, V>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return softmax(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto softmax(V&& v) noexcept requires(DeviceObj<V>) {
        return device_obj<VectorExpr<ExprID::Softmax, remove_device_obj_t<V&&>>>(std::forward<V>(v));
    }
}
