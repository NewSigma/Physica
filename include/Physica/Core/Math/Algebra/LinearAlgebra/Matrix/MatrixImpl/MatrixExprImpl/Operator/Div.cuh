/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixExpr.cuh"

namespace Physica {
    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    class device_obj<MatrixExpr<ExprID::Div, T, U>>
            : public device_obj<BinaryMatrixExpr<ExprID::Div, T, U>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Div, T, U>>;
    public:
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::Tv;
        using Ref1 = std::conditional<Scalar<T>, T, add_device_obj_t<T>>::type;
        using Ref2 = std::conditional<Scalar<U>, U, add_device_obj_t<U>>::type;
    public:
        device_obj(Ref1 lhs, Ref2 rhs);
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ ScalarType calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    device_obj<MatrixExpr<ExprID::Div, T, U>>::device_obj(Ref1 lhs, Ref2 rhs) : Base(std::forward<Ref1>(lhs), std::forward<Ref2>(rhs)) {
        if constexpr (Matrix<T>)
            assert(!Base::getRHS().isSubNormal() && "[Error]: Division overflow");
    }

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    __device__ auto device_obj<MatrixExpr<ExprID::Div, T, U>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto) const -> ScalarType {
        if constexpr (Matrix<T>)
            return Base::getLHS().calc(row, col) / Base::getRHS();
        else
            return Base::getLHS() / Base::getRHS().calc(row, col);
    }

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    void device_obj<MatrixExpr<ExprID::Div, T, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Matrix<T>) {
            if constexpr (ReverseDiff<T>) {
                if constexpr (Scalar<Grad>)
                    lhs.reverse(grad / rhs.value());
                else {
                    static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                    lhs.reverse(divide_elem(grad, rhs.value()));
                }
            }
            if constexpr (ReverseDiff<U>) {
                if constexpr (Scalar<Grad>)
                    rhs.reverse(-grad * lhs.values().sum_cols().sum() / square(rhs.value()));
                else
                    rhs.reverse(-hadamard(grad, lhs.values()).sum_cols().sum() / square(rhs.value()));
            }
        }
        else {
            if constexpr (ReverseDiff<T>)
                lhs.reverse(divide_elem(grad, rhs.values()).sum_cols().sum());
            if constexpr (ReverseDiff<U>)
                rhs.reverse(divide_elem(-grad * lhs.value(), square_elem(rhs.values())));
        }
    }

    template<class T, class U> requires(Scalar<T> || Scalar<U>)
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Div, T, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            if constexpr (Matrix<T>)
                return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
            else
                return divide_elem(std::forward<Self>(self).getLHS().value(), std::forward<Self>(self).getRHS().values());
        }
        else
            return std::forward<Self>(self);
    }

    template<class T, class U> requires(Vector<T> || Vector<U>)
    class device_obj<MatrixExpr<ExprID::Div, T, U>>
            : public device_obj<BinaryMatrixExpr<ExprID::Div, T, U>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Div, T, U>>;
    public:
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ ScalarType calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<class T, class U> requires(Vector<T> || Vector<U>)
    __device__ auto device_obj<MatrixExpr<ExprID::Div, T, U>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> ScalarType {
        if constexpr (Matrix<T>)
            return Base::getLHS().calc(row, col, block) / Base::getRHS().calc(row, block);
        else
            return Base::getLHS().calc(row, block) / Base::getRHS().calc(row, col, block);
    }

    template<class T, class U> requires(Vector<T> || Vector<U>)
    void device_obj<MatrixExpr<ExprID::Div, T, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (Matrix<T>) {
            if constexpr (ReverseDiff<T>)
                lhs.reverse(divide_elem(grad, rhs.values()));
            if constexpr (ReverseDiff<U>) {
                if constexpr (Scalar<Grad>)
                    rhs.reverse(divide(-grad * lhs.values().sum_cols(), square(rhs.values())));
                else {
                    static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                    rhs.reverse(divide(-hadamard(grad, lhs.values()).sum_cols(), square(rhs.values())));
                }
            }
        }
        else {
            if constexpr (ReverseDiff<T>)
                lhs.reverse(divide_elem(grad, rhs.values()).sum_cols());
            if constexpr (ReverseDiff<U>) {
                if constexpr (Scalar<Grad>)
                    rhs.reverse(divide_elem(-grad * divide_elem(lhs.values(), rhs.values()), rhs.values()));
                else {
                    static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                    rhs.reverse(divide_elem(-hadamard(grad, divide_elem(lhs.values(), rhs.values())), rhs.values()));
                }
            }
        }
    }

    template<class T, class U> requires(Vector<T> || Vector<U>)
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Div, T, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Matrix U>
    class device_obj<MatrixExpr<ExprID::Div, M, U>>
            : public device_obj<BinaryMatrixExpr<ExprID::Div, M, U>> {
        using Base = device_obj<BinaryMatrixExpr<ExprID::Div, M, U>>;
    public:
        using typename Base::ScalarType;
        using Base::isReverseDiff;
    protected:
        using typename Base::Tv;
    public:
        using Base::Base;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ ScalarType calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
    };

    template<Matrix M, Matrix U>
    __device__ auto device_obj<MatrixExpr<ExprID::Div, M, U>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> ScalarType {
        assert(!Base::getRHS().calc(row, col, block).isSubNormal() && "[Error]: Division overflow");
        return Base::getLHS().calc(row, col, block) / Base::getRHS().calc(row, col, block);
    }

    template<Matrix M, Matrix U>
    void device_obj<MatrixExpr<ExprID::Div, M, U>>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using Grad = decltype(grad);
        const auto& lhs = getLHS();
        const auto& rhs = getRHS();
        if constexpr (ReverseDiff<M>)
            lhs.reverse(divide_elem(grad, rhs.values()));
        if constexpr (ReverseDiff<U>) {
            if constexpr (Scalar<Grad>)
                rhs.reverse(divide_elem(-grad * lhs.values(), square_elem(rhs.values())));
            else {
                static_assert(Matrix<Grad>, "[Error]: Unexpected type");
                rhs.reverse(divide_elem(-hadamard(grad, lhs.values()), square_elem(rhs.values())));
            }
        }
    }

    template<Matrix M, Matrix U>
    __host__ __device__ decltype(auto) device_obj<MatrixExpr<ExprID::Div, M, U>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return divide_elem(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().values());
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto divide_elem(M&& m, U&& x) noexcept requires(DeviceObj<M>) {
        return device_obj<MatrixExpr<ExprID::Div, remove_device_obj_t<M&&>, U&&>>(std::forward<M>(m), std::forward<U>(x));
    }

    template<Matrix M, Scalar U>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto divide_elem(U&& x, M&& m) noexcept requires(DeviceObj<M>) {
        return device_obj<MatrixExpr<ExprID::Div, U&&, remove_device_obj_t<M&&>>>(std::forward<U>(x), std::forward<M>(m));
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto divide_elem(M&& m, V&& x) noexcept requires(DeviceObj<M> && DeviceObj<V>) {
        return device_obj<MatrixExpr<ExprID::Div, remove_device_obj_t<M&&>, remove_device_obj_t<V&&>>>(std::forward<M>(m), std::forward<V>(x));
    }

    template<Matrix M, Vector V>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto divide_elem(V&& x, M&& m) noexcept requires(DeviceObj<M> && DeviceObj<V>) {
        return device_obj<MatrixExpr<ExprID::Div, remove_device_obj_t<V&&>, remove_device_obj_t<M&&>>>(std::forward<V>(x), std::forward<M>(m));
    }

    template<Matrix M1, Matrix M2>
    [[nodiscard, gnu::always_inline]] __host__ __device__ inline auto divide_elem(M1&& m1, M2&& m2) noexcept requires(DeviceObj<M1> && DeviceObj<M2>) {
        return device_obj<MatrixExpr<ExprID::Div, remove_device_obj_t<M1&&>, remove_device_obj_t<M2&&>>>(std::forward<M1>(m1), std::forward<M2>(m2));
    }
}
