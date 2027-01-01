/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.cuh"

namespace Physica {
    template<Matrix M, Scalar U>
    class device_obj<MatrixExpr<ExprID::Mul, M, U>>
            : public device_obj<BinaryMatrixExpr<ExprID::Mul, M, U>> {
        using host_obj = MatrixExpr<ExprID::Mul, M, U>;
        using Base = device_obj<BinaryMatrixExpr<ExprID::Mul, M, U>>;
        using This = device_obj<host_obj>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operators */
        using Base::operator*;
        [[nodiscard]] __host__ __device__ auto operator*(this const This& self, Scalar auto&& x) noexcept;
        [[nodiscard]] __host__ __device__ auto operator-(this auto&&) noexcept;
        /* Operations */
        using Base::assign;
        using Base::assign_add;
        __host__ __device__ void assign(Matrix auto& target) const;
        __host__ __device__ void assign_add(Matrix auto& target) const;
        __host__ __device__ void assign_add_base(Matrix auto& target) const;

        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Scalar U>
    __host__ __device__ auto device_obj<MatrixExpr<ExprID::Mul, M, U>>::operator*(this const This& self, Scalar auto&& x) noexcept {
        return self.getLHS() * (self.getRHS() * x);
    }

    template<Matrix M, Scalar U>
    __host__ __device__ auto device_obj<MatrixExpr<ExprID::Mul, M, U>>::operator-(this auto&& self) noexcept {
        using Self = decltype(self);
        return std::forward<Self>(self).getLHS() * (-std::forward<Self>(self).getRHS());
    }

    template<Matrix M, Scalar U>
    __host__ __device__ void device_obj<MatrixExpr<ExprID::Mul, M, U>>::assign(Matrix auto& target) const {
        if constexpr (host_obj::template handleGEMM<decltype(getLHS()), decltype(target)>()) {
            target.assert_assign(*this);
            getLHS().assign_scale_add(target, getRHS(), Tv(0));
        }
        else
            Base::assign(target);
    }

    template<Matrix M, Scalar U>
    __host__ __device__ void device_obj<MatrixExpr<ExprID::Mul, M, U>>::assign_add(Matrix auto& target) const {
        if constexpr (host_obj::template handleGEMM<decltype(getLHS()), decltype(target)>())
            getLHS().assign_scale_add(target, getRHS(), Tv(1));
        else
            Base::assign_add(target);
    }

    template<Matrix M, Scalar U>
    __host__ __device__ void device_obj<MatrixExpr<ExprID::Mul, M, U>>::assign_add_base(Matrix auto& target) const {
        Base::assign_add(target);
    }

    template<Matrix M, Scalar U>
    __device__ auto device_obj<MatrixExpr<ExprID::Mul, M, U>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col);
        else
            return getLHS().calc(row, col) * getRHS();
    }

    template<Matrix M, Scalar U>
    void device_obj<MatrixExpr<ExprID::Mul, M, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        if constexpr (ReverseDiff<M>)
            getLHS().reverse(grad * getRHS().value());
        if constexpr (ReverseDiff<U>) {
            if constexpr (Scalar<Grad>)
                getRHS().reverse(grad * getLHS().values().sum_cols().sum());
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                getRHS().reverse(hadamard(getLHS().values(), grad).sum_cols().sum());
            }
        }
    }

    template<Matrix M, Scalar U>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Mul, M, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() * std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Vector V>
    class device_obj<MatrixExpr<ExprID::Mul, M, V>>
            : public device_obj<BinaryMatrixExpr<ExprID::Mul, M, V>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Mul, M, V>>;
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
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Vector V>
    __device__ auto device_obj<MatrixExpr<ExprID::Mul, M, V>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return Base::getLHS().calc(row, col, block) * Base::getRHS().calc(row, block);
    }

    template<Matrix M, Vector V>
    void device_obj<MatrixExpr<ExprID::Mul, M, V>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (ReverseDiff<M>) {
            if constexpr (Scalar<Grad>)
                lhs.reverse(rhs.values() * grad);
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                lhs.reverse(hadamard(rhs.values(), grad));
            }
        }
        if constexpr (ReverseDiff<V>) {
            if constexpr (Scalar<Grad>)
                rhs.reverse(grad * lhs.values().sum_cols());
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                rhs.reverse(hadamard(lhs.values(), grad).sum_cols());
            }
        }
    }

    template<Matrix M, Vector V>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Mul, M, V>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() * std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M1, Matrix M2>
    class device_obj<MatrixExpr<ExprID::Mul, M1, M2>>
            : public device_obj<BinaryMatrixExpr<ExprID::Mul, M1, M2>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Mul, M1, M2>>;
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

        void reverse(const auto& grad) const noexcept;
        using Base::reverse;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M1, Matrix M2>
    __device__ auto device_obj<MatrixExpr<ExprID::Mul, M1, M2>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (isReverseDiff())
            return Base::calc_value(row, col, block);
        else
            return getLHS().calc(row, col, block) * getRHS().calc(row, col, block);
    }

    template<Matrix M1, Matrix M2>
    void device_obj<MatrixExpr<ExprID::Mul, M1, M2>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Scalar<decltype(grad)>) {
            if constexpr (Diffable<M1>)
                lhs.reverse(rhs.values() * grad);
            if constexpr (Diffable<M2>)
                rhs.reverse(lhs.values() * grad);
        }
        else {
            static_assert(Matrix<decltype(grad)>);
            if constexpr (Diffable<M1>)
                lhs.reverse(hadamard(rhs.values(), grad));
            if constexpr (Diffable<M2>)
                rhs.reverse(hadamard(lhs.values(), grad));
        }
    }

    template<Matrix M1, Matrix M2>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Mul, M1, M2>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return hadamard(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator*(M&& m, U&& x) noexcept requires(DeviceObj<M>) {
        using X = remove_device_obj_t<std::remove_cvref_t<M>>;
        if constexpr (instanceof_x<X, MatrixExpr>) {
            if constexpr (X::getExprID() == ExprID::Minus)
                return std::forward<M>(m).getExpr() * (-std::forward<U>(x));
            else
                return device_obj<MatrixExpr<ExprID::Mul, remove_device_obj_t<M&&>, U&&>>(std::forward<M>(m), std::forward<U>(x));
        }
        else
            return device_obj<MatrixExpr<ExprID::Mul, remove_device_obj_t<M&&>, U&&>>(std::forward<M>(m), std::forward<U>(x));
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto operator*(U&& x, M&& m) noexcept requires(DeviceObj<M>) {
        return m * x;
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto hadamard(M&& m, V&& x) noexcept requires(DeviceObj<M> && DeviceObj<V>) {
        return device_obj<MatrixExpr<ExprID::Mul, remove_device_obj_t<M&&>, remove_device_obj_t<V&&>>>(std::forward<M>(m), std::forward<V>(x));
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto hadamard(V&& x, M&& m) noexcept requires(DeviceObj<M> && DeviceObj<V>) {
        return hadamard(m, x);
    }

    template<Matrix M1, Matrix M2>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto hadamard(M1&& m1, M2&& m2) noexcept requires(DeviceObj<M1> && DeviceObj<M2>) {
        if constexpr (Internal::canonicalizable(m1) && Internal::canonicalizable(m2)) {
            if constexpr (!canonicalized(m1, m2))
                return hadamard(std::forward<M2>(m2), std::forward<M1>(m1));
            else
                return device_obj<MatrixExpr<ExprID::Mul, remove_device_obj_t<M1&&>, remove_device_obj_t<M2&&>>>(std::forward<M1>(m1), std::forward<M2>(m2));
        }
        else
            return device_obj<MatrixExpr<ExprID::Mul, remove_device_obj_t<M1&&>, remove_device_obj_t<M2&&>>>(std::forward<M1>(m1), std::forward<M2>(m2));
    }
}
