/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.cuh"

namespace Physica {
    template<Matrix M, Scalar U>
    class device_obj<MatrixExpr<ExprID::Pow, M, U>>
            : public device_obj<BinaryMatrixExpr<ExprID::Pow, M, U>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Pow, M, U>>;
    public:
        using typename Base::T;
        using typename Base::Tv;
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ ScalarType calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Scalar U>
    __device__ auto device_obj<MatrixExpr<ExprID::Pow, M, U>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> ScalarType {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return pow(Base::getLHS().calc(row, col, block), Base::getRHS());
    }

    template<Matrix M, Scalar U>
    void device_obj<MatrixExpr<ExprID::Pow, M, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getLHS();
        const auto& n = Base::getRHS();
        const auto factor = n.value() * pow_elem(expr.values(), n.value() - Tv(1));
        if constexpr (Scalar<Grad>) {
            expr.reverse(factor * grad);
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())).values().flatten().sum() * grad);
        }
        else {
            static_assert(Matrix<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
            if constexpr (ReverseDiff<U>)
                n.reverse(hadamard(hadamard(pow_elem(expr.values(), n.value()), ln_elem(expr.values())), grad).values().flatten().sum());
        }
    }

    template<Matrix M, Scalar U>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Pow, M, U>>::values(this auto&& self) noexcept {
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

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto pow_elem(M&& m, U&& x) noexcept requires(DeviceObj<M>) {
        return device_obj<MatrixExpr<ExprID::Pow, remove_device_obj_t<M&&>, U&&>>(std::forward<M>(m), std::forward<U>(x));
    }
}
