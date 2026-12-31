/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "DenseVector.cuh"
#include "DiffVector.h"

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order>
    class device_obj<DenseVector<Diff<T, Mode, Order>>>
            : public device_obj<CompactVector<DenseVector<Diff<T, Mode, Order>>>>
            , public std::conditional<Mode == DiffMode::Forward, CRCoro<device_obj<DenseVector<Diff<T, Mode, Order>>>>, Empty>::type {
        using host_obj = DenseVector<Diff<T, Mode, Order>>;
        using This = device_obj<host_obj>;
        using Base = device_obj<CompactVector<host_obj>>;
    public:
        using typename Base::ScalarType;
        template<Scalar U>
        using rebind_scalar = device_obj<DenseVector<U>>;
        using Base::isForwardDiff;
        using Base::isReverseDiff;
    private:
        using ValueVector = device_obj<VectorND<T>>;
        using GradType = ScalarType::GradType;
        using GradVector = std::conditional<Order == 1, ValueVector, device_obj<VectorND<GradType>>>::type;
        using initializer_list = std::initializer_list<T>;

        ValueVector v;
        GradVector g;
    public:
        device_obj() = default;
        explicit device_obj(size_t length);
        device_obj(size_t length, T init);
        device_obj(size_t length, ScalarType init) requires(isForwardDiff());
        template<Vector V>
        explicit(isReverseDiff()) device_obj(const V& v_) requires(!ReverseDiff<V>);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        using Base::operator=;
        using Base::operator[];
        /* Operations */
        void resize(this auto&, const Vector auto& x);
        void resize(this auto&, size_t size);

        [[nodiscard]] host_obj toHost() const;
        [[nodiscard]] host_obj toHostAsync() const;
        void toHost(host_obj& obj) const;
        void toHostAsync(host_obj& obj) const;
        using Base::toHost;
        using Base::toHostAsync;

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
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept { return v.getLength(); }
        [[nodiscard]] __host__ __device__ auto data_handle(this auto&&) noexcept;

        [[nodiscard]] __host__ __device__ auto&& values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] __host__ __device__ auto&& grads(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] static This zeros(size_t len);
        template<RNG R>
        [[nodiscard]] static This random_uniform(size_t len);
        template<RNG R>
        [[nodiscard]] static This random_normal(size_t len);
        template<RNG R>
        [[nodiscard]] static This random_any(size_t len, auto& distribution);
    };
}

namespace Physica {
    template<Scalar T, DiffMode Mode, int Order>
    class Traits<device_obj<DenseVector<Diff<T, Mode, Order>>>> : public Traits<DenseVector<Diff<T, Mode, Order>>> {
        static_assert(!Diffable<T>, "[Error]: Nested Diff<> is not allowed");
    };
}

#include "DiffVectorImpl/DiffVectorImpl.cuh"
