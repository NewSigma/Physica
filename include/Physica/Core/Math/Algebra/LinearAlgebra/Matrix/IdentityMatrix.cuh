/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "MatrixImpl/RValueMatrix.cuh"
#include "IdentityMatrix.h"

namespace Physica {
    template<Scalar T, size_t Order>
    class device_obj<IdentityMatrix<T, Order>> : public device_obj<RValueMatrix<IdentityMatrix<T, Order>>> {
        using host_obj = IdentityMatrix<T, Order>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using IndexType = host_obj::IndexType;
    protected:
        using typename Base::Tv;
    private:
        [[no_unique_address]] IndexType order;
    public:
        device_obj() = default;
        explicit device_obj(size_t order_);
        explicit device_obj(const Matrix auto& m);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        template<Vector V>
        [[nodiscard]] __host__ __device__ V&& operator*(V&& v) const noexcept;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto&& target) const;

        [[nodiscard]] __device__ T calc(size_t row, size_t col) const;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        [[nodiscard]] __host__ __device__ const This& transpose() const noexcept { return *this; }
        [[nodiscard]] __host__ __device__ const This& conjugate() const noexcept { return *this; }
        [[nodiscard]] __host__ __device__ const This& hermite() const noexcept { return *this; }
        __host__ __device__ void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept;
    };

    template<Scalar T, size_t Order>
    device_obj<IdentityMatrix<T, Order>>::device_obj(size_t order_) : order(order_) {
        assert((Order == Dynamic || Order == order_) && "[Error]: tparam and param is not consistent");
    }

    template<Scalar T, size_t Order>
    device_obj<IdentityMatrix<T, Order>>::device_obj(const Matrix auto& m) : device_obj(m.getOrder()) {}

    template<Scalar T, size_t Order>
    template<ExecutePolicy P>
    void device_obj<IdentityMatrix<T, Order>>::assign(Matrix auto&& target) const {
        target.zeros();
        auto setones = [target_ = asStruct(target)] __device__() mutable {
            auto& target = target_.getDerived();
            auto i = blockIdx.x * blockDim.x + threadIdx.x;
            if (i < target.getOrder())
                target[i, i] = T(1);
        };

        constexpr int WarpSize = CUDADevAttr::WarpSize;
        const int numBlock = (getOrder() + (WarpSize - 1)) / WarpSize;
        CUDAExecutor::launch<WarpSize>(setones, {numBlock, WarpSize});
    }

    template<Scalar T, size_t Order>
    template<Vector V>
    __host__ __device__ V&& device_obj<IdentityMatrix<T, Order>>::operator*(V&& v) const noexcept {
        static_assert(DeviceObj<V>);
        assert(getOrder() == v.getLength());
        return std::forward<V>(v);
    }

    template<Scalar T, size_t Order>
    __device__ T device_obj<IdentityMatrix<T, Order>>::calc(size_t row, size_t col) const {
        return T(row == col ? 1 : 0);
    }

    template<Scalar T, size_t Order>
    __device__ T device_obj<IdentityMatrix<T, Order>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto) const {
        return calc(row, col);
    }

    template<Scalar T, size_t Order>
    __host__ __device__ void device_obj<IdentityMatrix<T, Order>>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(order, obj.order);
    }

    template<Scalar T, size_t Order>
    __host__ __device__ constexpr size_t device_obj<IdentityMatrix<T, Order>>::getOrder() const noexcept {
        if constexpr (Order == Dynamic)
            return order;
        else
            return Order;
    }
}

namespace Physica {
    template<Scalar T, size_t Order>
    class Traits<device_obj<IdentityMatrix<T, Order>>> : public Traits<IdentityMatrix<T, Order>> {};
}

#include "IdentityMatrixImpl/Mul.h"
