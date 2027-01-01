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
    class device_obj<VectorExpr<ExprID::ArcSinh, V>>
            : public device_obj<UnaryVectorExpr<ExprID::ArcSinh, V>> {
        using Base = device_obj<UnaryVectorExpr<ExprID::ArcSinh, V>>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t index, instanceof_x<ThreadBlock> auto block) const;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
    };

    template<Vector V>
    __device__ auto device_obj<VectorExpr<ExprID::ArcSinh, V>>::calc(size_t index, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (Base::isReverseDiff())
            return Base::calc_value(index, block);
        else
            return arcsinh(Base::getExpr().calc(index, block));
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<VectorExpr<ExprID::ArcSinh, V>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return arcsinh(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto arcsinh(V&& v) noexcept requires(DeviceObj<V>) {
        return device_obj<VectorExpr<ExprID::ArcSinh, remove_device_obj_t<V&&>>>(std::forward<V>(v));
    }
}
