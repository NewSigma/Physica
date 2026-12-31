/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Utils/Container/ArrayND.cuh"
#include "TensorImpl/CompactTensor.cuh"
#include "DenseTensor.h"

namespace Physica {
    template<Scalar T, int... Dims>
    class device_obj<DenseTensor<T, Dims...>>
            : public device_obj<CompactTensor<DenseTensor<T, Dims...>>>
            , public CRCoro<device_obj<DenseTensor<T, Dims...>>> {
        static_assert(!Diffable<T>, "[Error]: Use diffable tensor instead");
        using host_obj = DenseTensor<T, Dims...>;
        using This = device_obj<host_obj>;
        using Base = device_obj<CompactTensor<host_obj>>;
        using Coro = CRCoro<This>;
        using Storage = device_obj<ArrayND<T, Dims...>>;
    public:
        using typename Base::IndexType;
        template<Scalar U>
        using rebind_scalar = device_obj<DenseTensor<U, Dims...>>;
    private:
        Storage storage;
    public:
        device_obj() = default;
        explicit device_obj(Storage storage) noexcept;
        __host__ __device__ device_obj(IndexType shape, auto&&... args);
        __host__ __device__ device_obj(std::integral auto... dims);
        device_obj(const Tensor auto& x);
        device_obj(const host_obj& obj);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        using Base::operator=;
        /* Operations */
        using Base::resize;
        __host__ __device__ void resize(this auto&, IndexType shape);
        void reserve(this auto&, size_t size);

        [[nodiscard]] host_obj toHost() const;
        [[nodiscard]] host_obj toHostAsync() const;
        void toHost(host_obj& obj) const;
        void toHostAsync(host_obj& obj) const;

        using Base::random_normal;
        using Base::random_uniform;
        void zeros(this auto&) noexcept;
        void junk(this auto&) noexcept;
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ auto data_handle(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ constexpr IndexType getShape() const noexcept;
        [[nodiscard]] __host__ __device__ auto&& asArray(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getSize() const noexcept;
        /* Static members */
        [[nodiscard]] static This zeros(IndexType shape);
        [[nodiscard]] static This zeros(std::integral auto... dims) requires(sizeof...(dims) > 0);
        template<RNG R>
        [[nodiscard]] static This random_uniform(IndexType shape);
        template<RNG R>
        [[nodiscard]] static This random_normal(IndexType shape);
        /* Friends */
        friend class DenseTensor<T, Dims...>;
    };

    template<Scalar T, int... Dims>
    auto DenseTensor<T, Dims...>::toDevice() const {
        return device_obj<This>(*this);
    }

    template<Scalar T, int... Dims>
    auto DenseTensor<T, Dims...>::toDeviceAsync() const {
        device_obj<This> result;
        toDeviceAsync(result);
        return device_obj<This>(std::move(result));
    }

    template<Scalar T, int... Dims>
    void DenseTensor<T, Dims...>::toDevice(device_obj<This>& obj) const {
        storage.toDevice(obj.storage);
    }

    template<Scalar T, int... Dims>
    void DenseTensor<T, Dims...>::toDeviceAsync(device_obj<This>& obj) const {
        storage.toDeviceAsync(obj.storage);
    }
}

namespace Physica {
    template<Scalar T, int... Dims>
    class Traits<device_obj<DenseTensor<T, Dims...>>> : public Traits<DenseTensor<T, Dims...>> {};
}

#include "TensorImpl/DenseTensorImpl.cuh"
