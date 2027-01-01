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
    class device_obj<MatrixExpr<ExprID::Ln1p, M>>
            : public device_obj<UnaryMatrixExpr<ExprID::Ln1p, M>> {
        using Base = device_obj<UnaryMatrixExpr<ExprID::Ln1p, M>>;
    public:
        using typename Base::T;
        using typename Base::Tv;
        using typename Base::Trv;
        using Base::isReverseDiff;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ auto row(this auto&&, size_t r) noexcept;
        [[nodiscard]] __host__ __device__ auto col(this auto&&, size_t c) noexcept;

        [[nodiscard]] __host__ __device__ T sum() const;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getExpr;
    };

    template<Matrix M>
    __device__ auto device_obj<MatrixExpr<ExprID::Ln1p, M>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return ln1p(Base::getExpr().calc(row, col, block));
    }

    template<Matrix M>
    void device_obj<MatrixExpr<ExprID::Ln1p, M>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        static_assert(Scalar<Grad> || Matrix<Grad>, "[Error]: Unexpected type");
        auto& expr = Base::getExpr();
        expr.reverse(divide_elem(grad, expr.values() + Trv(1)));
    }

    template<Matrix M>
    __host__ __device__ auto device_obj<MatrixExpr<ExprID::Ln1p, M>>::row(this auto&& self, size_t r) noexcept {
        using Self = decltype(self);
        return ln1p(std::forward<Self>(self).getExpr().row(r));
    }

    template<Matrix M>
    __host__ __device__ auto device_obj<MatrixExpr<ExprID::Ln1p, M>>::col(this auto&& self, size_t c) noexcept {
        using Self = decltype(self);
        return ln1p(std::forward<Self>(self).getExpr().col(c));
    }

    template<Matrix M>
    __host__ __device__ auto device_obj<MatrixExpr<ExprID::Ln1p, M>>::sum() const -> T {
        return values().flatten().sum();
    }

    template<Matrix M>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Ln1p, M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return ln1p_elem(std::forward<Self>(self).getExpr().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto ln1p_elem(M&& m) noexcept requires(DeviceObj<M>) {
        return device_obj<MatrixExpr<ExprID::Ln1p, remove_device_obj_t<M&&>>>(std::forward<M>(m));
    }
}
