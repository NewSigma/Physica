/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../CompactTensor.cuh"
#include "TensorBlock.h"

namespace Physica {
    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    class device_obj<TensorBlock<X>> : public device_obj<StridedTensor<TensorBlock<X>>> {
        using host_obj = TensorBlock<X>;
        using This = device_obj<host_obj>;
        using Base = device_obj<StridedTensor<host_obj>>;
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
        [[nodiscard]] __device__ T calc(const IndexType& index) const;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&& self) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] __host__ __device__ auto grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr IndexType getShape() const noexcept { return shape; }
        [[nodiscard]] __host__ __device__ auto getStrides() const noexcept;
        [[nodiscard]] __host__ __device__ auto data_handle(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static IndexType getStrideAtCompile() noexcept;
    };

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    __host__ __device__ device_obj<TensorBlock<X>>::device_obj(Ref tensor_, IndexType from_, IndexType count)
            : tensor(asStruct(tensor_))
            , from(std::move(from_))
            , shape(std::move(count)) {
        for (int i = 0; i < Base::NDim; ++i) {
            assert(from[i] < tensor_.dim(i));
            assert(from[i] + shape[i] <= tensor_.dim(i));
        }
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    __host__ __device__ void device_obj<TensorBlock<X>>::resize([[maybe_unused]] IndexType size) {
        assert(size == shape && "[Error]: Resize part of a grid is not allowed");
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    __device__ auto device_obj<TensorBlock<X>>::calc(const IndexType& index) const -> T {
        IndexType global{};
        for (int i = 0; i < Base::NDim; ++i)
            global[i] = from[i] + index[i];
        return tensor.getDerived().calc(global);
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    __host__ __device__ decltype(auto) device_obj<TensorBlock<X>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived()).values().block(self.from, self.shape);
        else
            return std::forward<Self>(self);
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    template<int GradOrder>
    __host__ __device__ auto device_obj<TensorBlock<X>>::grads(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived()).template grads<GradOrder>().block(self.from, self.shape);
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    __host__ __device__ auto device_obj<TensorBlock<X>>::getStrides() const noexcept {
        return tensor.getDerived().getStrides();
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    __host__ __device__ auto device_obj<TensorBlock<X>>::data_handle(this auto&& self) noexcept {
        return self.tensor.getDerived().data_ptr(self.from);
    }

    template<Tensor X> requires(std::remove_cvref_t<X>::isCompact())
    __host__ __device__ consteval auto device_obj<TensorBlock<X>>::getStrideAtCompile() noexcept -> IndexType {
        return std::remove_cvref_t<X>::getStrideAtCompile();
    }
}
