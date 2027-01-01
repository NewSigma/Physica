/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/VectorExpr.cuh"

namespace Physica {
    template<Vector V, Scalar U>
    class device_obj<VectorExpr<ExprID::Pow, V, U>>
            : public device_obj<BinaryVectorExpr<ExprID::Pow, V, U>> {
        using Base = device_obj<BinaryVectorExpr<ExprID::Pow, V, U>>;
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
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
    };

    template<Vector V, Scalar U>
    __device__ auto device_obj<VectorExpr<ExprID::Pow, V, U>>::calc(size_t index, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(index, block);
        else
            return pow(Base::getLHS().calc(index, block), Base::getRHS());
    }

    template<Vector V, Scalar U>
    void device_obj<VectorExpr<ExprID::Pow, V, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        const auto& expr = Base::getLHS();
        const auto& n = Base::getRHS();
        const auto factor = n.value() * pow(expr.values(), n.value() - Tv(1));
        if constexpr (Scalar<decltype(grad)>) {
            expr.reverse(factor * grad.value());
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(pow(expr.values(), n.value()), ln(expr.values())).sum() * grad.value());
        }
        else {
            static_assert(Vector<decltype(grad)>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad.values()));
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(hadamard(pow(expr.values(), n.value()), ln(expr.values())), grad.values()).sum());
        }
    }

    template<Vector V, Scalar U>
    __host__ __device__ decltype(auto) device_obj<VectorExpr<ExprID::Pow, V, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return pow(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
        else
            return std::forward<Self>(self);
    }

    template<Vector V, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto pow(V&& v, U&& x) noexcept requires(DeviceObj<V>) {
        return device_obj<VectorExpr<ExprID::Pow, remove_device_obj_t<V&&>, U&&>>(std::forward<V>(v), std::forward<U>(x));
    }
}
