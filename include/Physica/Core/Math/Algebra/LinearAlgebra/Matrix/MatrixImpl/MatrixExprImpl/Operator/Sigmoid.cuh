/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.cuh"

namespace Physica {
    template<Matrix M>
    class device_obj<MatrixExpr<ExprID::Sigmoid, M>>
            : public device_obj<UnaryMatrixExpr<ExprID::Sigmoid, M>> {
        using Base = device_obj<UnaryMatrixExpr<ExprID::Sigmoid, M>>;
    public:
        using typename Base::T;
        using typename Base::Tv;
        using Base::isReverseDiff;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
    };

    template<Matrix M>
    __device__ auto device_obj<MatrixExpr<ExprID::Sigmoid, M>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return sigmoid(Base::getExpr().calc(row, col, block));
    }

    template<Matrix M>
    void device_obj<MatrixExpr<ExprID::Sigmoid, M>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& expr = Base::getExpr();
        const auto y = sigmoid_elem(expr.values());
        const auto factor = hadamard(y, Tv(1) - y);
        if constexpr (Scalar<Grad>)
            expr.reverse(factor * grad);
        else {
            static_assert(Matrix<Grad>, "[Error]: Unexpected type");
            expr.reverse(hadamard(factor, grad));
        }
    }

    template<Matrix M>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Sigmoid, M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return sigmoid_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto sigmoid_elem(M&& m) noexcept requires(DeviceObj<M>) {
        return device_obj<MatrixExpr<ExprID::Sigmoid, remove_device_obj_t<M&&>>>(std::forward<M>(m));
    }
}
