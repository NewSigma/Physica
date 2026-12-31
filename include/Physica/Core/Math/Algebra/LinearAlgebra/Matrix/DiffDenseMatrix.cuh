/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "DenseMatrix.cuh"
#include "DiffDenseMatrix.h"

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order, int Major>
    class device_obj<DenseMatrix<Diff<T, Mode, Order>, Major>>
            : public device_obj<CompactMatrix<DenseMatrix<Diff<T, Mode, Order>, Major>>>
            , public std::conditional<Mode == DiffMode::Forward, CRCoro<device_obj<DenseMatrix<Diff<T, Mode, Order>, Major>>>, Empty>::type {
        static_assert(!T::isDiffable(), "[Error]: Nested Diff<> is not allowed");
        using host_obj = DenseMatrix<Diff<T, Mode, Order>, Major>;
        using This = device_obj<host_obj>;
        using Base = device_obj<CompactMatrix<host_obj>>;
    public:
        using ScalarType = Base::ScalarType;
        template<Scalar U>
        using rebind_scalar = device_obj<DenseMatrix<U, Major>>;
        using Base::isReverseDiff;
    private:
        using ValueMatrix = device_obj<DenseMatrix<T, Major>>;
        using GradType = ScalarType::GradType;
        using GradMatrix = std::conditional<Order == 1, ValueMatrix, device_obj<DenseMatrix<GradType, Major>>>::type;

        ValueMatrix v;
        GradMatrix g;
    public:
        device_obj() = default;
        device_obj(size_t row, size_t col);
        device_obj(size_t row, size_t col, T init);
        device_obj(ValueMatrix v_, GradMatrix g_);
        template<Vector V>
        explicit(isReverseDiff()) device_obj(const V& vec) requires(!ReverseDiff<V>);
        template<Matrix M>
        explicit(isReverseDiff()) device_obj(const M& mat) requires(!ReverseDiff<M>);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        using Base::operator=;
        using Base::operator[];
        /* Operations */
        using Base::resize;
        __host__ __device__ void resize(this auto&, size_t row, size_t col, auto&&... args);
        void reserve(this auto&, size_t size);
        [[nodiscard]] host_obj toHost() const;
        [[nodiscard]] host_obj toHostAsync() const;
        void toHost(host_obj& obj) const;
        void toHostAsync(host_obj& obj) const;

        template<RNG R>
        void random_uniform(this auto&);
        template<RNG R>
        void random_normal(this auto&);
        template<RNG R>
        void random_any(this auto&, auto& distribution);

        void zero_grad(this auto&);
        void zeros(this auto&) noexcept;
        void junk(this auto&);
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ auto data_handle(this auto&& self) noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return v.getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return v.getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return v.getOrder(); }
        [[nodiscard]] __host__ __device__ bool empty() const noexcept { return v.empty(); }

        [[nodiscard]] __host__ __device__ auto&& values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] __host__ __device__ auto&& grads(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] static This zeros(size_t order) { return zeros(order, order); }
        [[nodiscard]] static This zeros(size_t row, size_t col);
        template<RNG R>
        [[nodiscard]] static This random_uniform(size_t row, size_t col);
        template<RNG R>
        [[nodiscard]] static This random_normal(size_t row, size_t col);
        template<RNG R>
        [[nodiscard]] static This random_any(size_t row, size_t col, auto& distribution);
    };
}

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order, int Major>
    class Traits<device_obj<DenseMatrix<Diff<T, Mode, Order>, Major>>>
            : public Traits<DenseMatrix<Diff<T, Mode, Order>, Major>> {
    public:
        using ScalarType = device_obj<Diff<T, Mode, Order>>;
    };
}

#include "MatrixImpl/DiffDenseMatrixImpl.cuh"
