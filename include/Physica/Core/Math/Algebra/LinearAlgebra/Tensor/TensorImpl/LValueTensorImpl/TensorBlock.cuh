/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../LValueTensor.cuh"
#include "TensorBlock.h"

namespace Physica {
    template<class X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    class device_obj<TensorBlock<X>> : public device_obj<LValueTensor<TensorBlock<X>>> {
        using host_obj = TensorBlock<X>;
        using This = device_obj<host_obj>;
        using Base = device_obj<LValueTensor<host_obj>>;
        using Ref = add_device_obj_t<X>;
    public:
        using IndexType = std::remove_cvref_t<X>::IndexType;
    protected:
        using typename Base::T;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<X>>> tensor;
        IndexType from;
        IndexType shape;
    public:
        __host__ __device__ device_obj(Ref tensor, IndexType from, IndexType count);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        using Base::operator=;
        /* Operations */
        using Base::resize;
        __host__ __device__ void resize(IndexType size);
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] __host__ __device__ auto grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr IndexType getShape() const noexcept { return shape; }
        [[nodiscard]] __host__ __device__ auto data_ptr(this auto&&, const IndexType& index) noexcept;
    };

    template<class X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    __host__ __device__ device_obj<TensorBlock<X>>::device_obj(Ref tensor_, IndexType from_, IndexType count)
            : tensor(asStruct(tensor_))
            , from(std::move(from_))
            , shape(std::move(count)) {
        for (int i = 0; i < Base::NDim; ++i) {
            assert(from[i] < tensor_.dim(i));
            assert(from[i] + shape[i] <= tensor_.dim(i));
        }
    }

    template<class X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    __host__ __device__ void device_obj<TensorBlock<X>>::resize([[maybe_unused]] IndexType size) {
        assert(size == shape && "[Error]: Resize part of a grid is not allowed");
    }

    template<class X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    __host__ __device__ decltype(auto) device_obj<TensorBlock<X>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived()).values().block(self.from, self.shape);
        else
            return std::forward<Self>(self);
    }

    template<class X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    template<int GradOrder>
    __host__ __device__ auto device_obj<TensorBlock<X>>::grads(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived()).template grads<GradOrder>().block(self.from, self.shape);
    }

    template<class X> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isCompact())
    __host__ __device__ auto device_obj<TensorBlock<X>>::data_ptr(this auto&& self, const IndexType& index) noexcept {
        IndexType global{};
        for (int i = 0; i < Base::NDim; ++i)
            global[i] = self.from[i] + index[i];
        return self.tensor.getDerived().data_ptr(global);
    }
}
