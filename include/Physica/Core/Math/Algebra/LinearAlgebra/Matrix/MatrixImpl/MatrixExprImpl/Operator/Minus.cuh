/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.cuh"

namespace Physica {
    template<Matrix M>
    class device_obj<MatrixExpr<ExprID::Minus, M>>
            : public device_obj<UnaryMatrixExpr<ExprID::Minus, M>> {
        using Base = device_obj<UnaryMatrixExpr<ExprID::Minus, M>>;
        using host_obj = MatrixExpr<ExprID::Minus, M>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        using Base::assign;
        using Base::assign_add;
        __host__ __device__ void assign(Matrix auto& target) const;
        __host__ __device__ void assign_add(Matrix auto& target) const;
        __host__ __device__ void assign_add_base(Matrix auto& target) const;

        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
    };

    template<Matrix M>
    __host__ __device__ void device_obj<MatrixExpr<ExprID::Minus, M>>::assign(Matrix auto& target) const {
        if constexpr (host_obj::template handleGEMM<decltype(Base::getExpr()), decltype(target)>()) {
            target.assert_assign(*this);
            Base::getExpr().assign_scale_add(target, Tv(-1), Tv(0));
        }
        else
            Base::assign(target);
    }

    template<Matrix M>
    __host__ __device__ void device_obj<MatrixExpr<ExprID::Minus, M>>::assign_add(Matrix auto& target) const {
        if constexpr (host_obj::template handleGEMM<decltype(Base::getExpr()), decltype(target)>())
            Base::getExpr().assign_scale_add(target, Tv(-1), Tv(1));
        else
            Base::assign_add(target);
    }

    template<Matrix M>
    __host__ __device__ void device_obj<MatrixExpr<ExprID::Minus, M>>::assign_add_base(Matrix auto& target) const {
        Base::assign_add(target);
    }

    template<Matrix M>
    __device__ auto device_obj<MatrixExpr<ExprID::Minus, M>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return -Base::getExpr().calc(row, col, block);
    }

    template<Matrix M>
    void device_obj<MatrixExpr<ExprID::Minus, M>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        Base::getExpr().reverse(-grad);
    }

    template<Matrix M>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Minus, M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return -std::forward<Self>(self).getExpr().values();
        else
            return std::forward<Self>(self);
    }
}
