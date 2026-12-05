/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/CompactVector.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/StridedVector.cuh"
#include "../CompactTensor.cuh"
#include "TensorFiber.h"

namespace Physica {
    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    class device_obj<TensorFiber<X, Dim>> : public device_obj<Internal::TensorFiberBase<X, Dim>> {
        using host_obj = TensorFiber<X, Dim>;
        using This = device_obj<host_obj>;
        using Base = device_obj<Internal::TensorFiberBase<X, Dim>>;
        using Ref = add_device_obj_t<X>;
        using IndexType = std::remove_cvref_t<X>::IndexType;

        static_assert(Dim < std::remove_cvref_t<X>::ndim());
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<X>>> tensor;
        IndexType index;
    public:
        __host__ __device__ device_obj(Ref tensor, IndexVar auto... indices);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        using Base::operator=;
        /* Operations */
        __host__ __device__ void reverse(const auto& grad) const noexcept;

        using Base::resize;
        __host__ __device__ void resize([[maybe_unused]] size_t length);
        [[nodiscard]] __host__ __device__ auto values(this auto&& self) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] __host__ __device__ auto grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept { return tensor.getDerived().dim(Dim); }
        [[nodiscard]] __host__ __device__ constexpr size_t getStride() const noexcept;
        [[nodiscard]] __host__ __device__ auto data_handle(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getStrideAtCompile() noexcept;
    private:
        __host__ __device__ device_obj(Ref tensor, IndexType index);
        /* Friends */
        template<class> friend class device_obj;
    };

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ device_obj<TensorFiber<X, Dim>>::device_obj(Ref tensor_, IndexVar auto... indices) : tensor(asStruct(tensor_)) {
        size_t i = 0;
        ([&]() {
            if constexpr (std::integral<decltype(indices)>) {
                assert(indices < tensor_.dim(i));
                index[i] = indices;
            }
            i += 1;
        }(), ...);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ device_obj<TensorFiber<X, Dim>>::device_obj(Ref tensor_, IndexType index_)
            : tensor(asStruct(tensor_)), index(std::move(index_)) {}

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ void device_obj<TensorFiber<X, Dim>>::reverse(const auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const_cast<This&>(*this).grads() += grad;
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ void device_obj<TensorFiber<X, Dim>>::resize([[maybe_unused]] size_t length) {
        assert(length == getLength());
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ constexpr size_t device_obj<TensorFiber<X, Dim>>::getStride() const noexcept {
        return tensor.getDerived().getStride(Dim);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ auto device_obj<TensorFiber<X, Dim>>::values(this auto&& self) noexcept {
        auto&& v = propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived()).values();
        using V = remove_device_obj_t<decltype(v)>;
        return device_obj<TensorFiber<V, Dim>>(std::forward<decltype(v)>(v), self.index);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    template<int GradOrder>
    __host__ __device__ auto device_obj<TensorFiber<X, Dim>>::grads(this auto&& self) noexcept {
        auto&& g = propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived()).template grads<GradOrder>();
        using V = remove_device_obj_t<decltype(g)>;
        return device_obj<TensorFiber<V, Dim>>(std::forward<decltype(g)>(g), self.index);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ auto device_obj<TensorFiber<X, Dim>>::data_handle(this auto&& self) noexcept {
        auto idx = self.index;
        idx[Dim] = 0;
        return self.tensor.getDerived().data_ptr(idx);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isStrided())
    __host__ __device__ consteval size_t device_obj<TensorFiber<X, Dim>>::getStrideAtCompile() noexcept {
        return std::remove_cvref_t<X>::getStrideAtCompile()[Dim];
    }
}
