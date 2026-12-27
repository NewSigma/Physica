/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.cuh"

namespace Physica {
    template<Matrix M, Scalar U>
    class device_obj<MatrixExpr<ExprID::Add, M, U>>
            : public device_obj<BinaryMatrixExpr<ExprID::Add, M, U>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Add, M, U>>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Trv;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Scalar U>
    __device__ auto device_obj<MatrixExpr<ExprID::Add, M, U>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto) const -> T {
        return Base::getLHS().calc(row, col) + Base::getRHS();
    }

    template<Matrix M, Scalar U>
    void device_obj<MatrixExpr<ExprID::Add, M, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (ReverseDiff<M>)
            lhs.reverse(grad);
        if constexpr (ReverseDiff<U>) {
            if constexpr (Scalar<Grad>)
                rhs.reverse(grad * Trv(lhs.getRow() * lhs.getCol()));
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                rhs.reverse(grad.sum_cols().sum());
            }
        }
    }

    template<Matrix M, Scalar U>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Add, M, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Vector U>
    class device_obj<MatrixExpr<ExprID::Add, M, U>>
            : public device_obj<BinaryMatrixExpr<ExprID::Add, M, U>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Add, M, U>>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
        using typename Base::Trv;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        __host__ __device__ void assign(Matrix auto& target) const;

        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
    };

    template<Matrix M, Vector U>
    __host__ __device__ void device_obj<MatrixExpr<ExprID::Add, M, U>>::assign(Matrix auto& target) const {
        if constexpr (std::remove_cvref_t<M>::isFastAssign()) {
            Base::getLHS().assign(target);
            target += Base::getRHS();
        }
        else
            Base::assign(target);
    }

    template<Matrix M, Vector U>
    __device__ auto device_obj<MatrixExpr<ExprID::Add, M, U>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return Base::getLHS().calc(row, col, block) + Base::getRHS().calc(row, block);
    }

    template<Matrix M, Vector U>
    void device_obj<MatrixExpr<ExprID::Add, M, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        if constexpr (ReverseDiff<M>)
            Base::getLHS().reverse(grad);
        if constexpr (ReverseDiff<U>) {
            if constexpr (Scalar<Grad>)
                Base::getRHS().reverse(grad * Trv(Base::getLHS().getCol()));
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                Base::getRHS().reverse(grad.sum_cols());
            }
        }
    }

    template<Matrix M, Vector U>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Add, M, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M1, Matrix M2>
    class device_obj<MatrixExpr<ExprID::Add, M1, M2>>
            : public device_obj<BinaryMatrixExpr<ExprID::Add, M1, M2>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Add, M1, M2>>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M1, Matrix M2>
    __device__ auto device_obj<MatrixExpr<ExprID::Add, M1, M2>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return Base::getLHS().calc(row, col, block) + Base::getRHS().calc(row, col, block);
    }

    template<Matrix M1, Matrix M2>
    void device_obj<MatrixExpr<ExprID::Add, M1, M2>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        if constexpr (ReverseDiff<M1>)
            Base::getLHS().reverse(grad);
        if constexpr (ReverseDiff<M2>)
            Base::getRHS().reverse(grad);
    }

    template<Matrix M1, Matrix M2>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Add, M1, M2>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(M&& m, U&& x) noexcept requires(DeviceObj<M>) {
        return device_obj<MatrixExpr<ExprID::Add, remove_device_obj_t<M&&>, U&&>>(std::forward<M>(m), std::forward<U>(x));
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(U&& x, M&& m) noexcept requires(DeviceObj<M>) {
        return m + x;
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(M&& m, V&& x) noexcept requires(DeviceObj<M> && DeviceObj<V>) {
        return device_obj<MatrixExpr<ExprID::Add, remove_device_obj_t<M&&>, remove_device_obj_t<V&&>>>(std::forward<M>(m), std::forward<V>(x));
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(V&& x, M&& m) noexcept requires(DeviceObj<M> && DeviceObj<V>) {
        return m + x;
    }

    template<Matrix M1, Matrix M2>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator+(M1&& m1, M2&& m2) noexcept requires(DeviceObj<M1> && DeviceObj<M2>) {
        if constexpr (!canonicalized(m1, m2))
            return std::forward<M2>(m2) + std::forward<M1>(m1);
        else
            return device_obj<MatrixExpr<ExprID::Add, remove_device_obj_t<M1&&>, remove_device_obj_t<M2&&>>>(std::forward<M1>(m1), std::forward<M2>(m2));
    }
}
