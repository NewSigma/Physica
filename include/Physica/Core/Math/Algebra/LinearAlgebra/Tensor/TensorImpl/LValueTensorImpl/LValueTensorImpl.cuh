/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../LValueTensor.cuh"
#include "Physica/Core/Utils/PlainStruct.h"

namespace Physica {
    template<class Derived>
    __host__ __device__ auto device_obj<LValueTensor<Derived>>::operator=(Scalar auto x) -> device_obj<Derived>& {
        if (IsHost()) {
            auto func = [t_ = asStruct(Base::getDerived()), x] __device__() mutable {
                auto& t = t_.getDerived();
                const size_t size = t.getSize();
                const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
                if (i < size) {
                    const auto indices = t.toIndexND(i);
                    t[indices] = x;
                }
            };
            CUDAExecutor::launch<CUDADevAttr::DefaultThreadsPerBlock>(func, Base::makeKernelConfig());
        }

        if constexpr (IsDevice()) {
            auto& t = Base::getDerived();
            const size_t size = t.getSize();
            for (size_t i = 0; i < size; ++i) {
                const auto indices = t.toIndexND(i);
                t[indices] = x;
            }
        }
        return Base::getDerived();
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::operator+=(Scalar auto x) {
        auto& t = Base::getDerived();
        (t + x).assign(t);
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::operator-=(Scalar auto x) {
        auto& t = Base::getDerived();
        (t - x).assign(t);
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::operator*=(Scalar auto x) {
        auto& t = Base::getDerived();
        (t * x).assign(t);
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::operator/=(Scalar auto x) {
        auto& t = Base::getDerived();
        (t / x).assign(t);
    }

    template<class Derived>
    __host__ __device__ device_obj<Derived>& device_obj<LValueTensor<Derived>>::operator=(const Tensor auto& x) {
        auto& target = Base::getDerived();
        target.resize(x);
        x.assign(target);
        return target;
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::operator+=(const Tensor auto& x) {
        Base::getDerived() = Base::getDerived() + x;
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::operator-=(const Tensor auto& x) {
        Base::getDerived() += x * Trv(-1);
    }

    template<class Derived>
    __device__ decltype(auto) device_obj<LValueTensor<Derived>>::operator[](this auto&& self, const IndexType& index) {
        return *self.data_ptr(index);
    }

    template<class Derived>
    __device__ decltype(auto) device_obj<LValueTensor<Derived>>::operator[](this auto&& self, std::integral auto... dims) {
        static_assert(sizeof...(dims) == Base::NDim, "[Error]: NDim is not consistent");
        return self[IndexType({static_cast<size_t>(dims)...})];
    }

    template<class Derived>
    __device__ void device_obj<LValueTensor<Derived>>::forND(std::invocable<T&, IndexType> auto fn) {
        auto& t = Base::getDerived();
        const size_t size = t.getSize();
        for (size_t i = 0; i < size; ++i) {
            const auto index = t.toIndexND(i);
            fn(t[index], index);
        }
    }

    template<class Derived>
    __device__ void device_obj<LValueTensor<Derived>>::forND(std::invocable<const T&, IndexType> auto fn) const {
        const auto& t = Base::getDerived();
        const size_t size = t.getSize();
        for (size_t i = 0; i < size; ++i) {
            const auto index = t.toIndexND(i);
            fn(t[index], index);
        }
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::zeros() noexcept {
        operator=(Trv(0));
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::reverse(const auto& grad) const noexcept {
        using U = std::remove_cvref_t<decltype(grad)>;
        static_assert(isReverseDiff());
        if constexpr (!T::isComplex() && U::ScalarType::isComplex()) {
            if constexpr (Scalar<U>)
                reverse(grad.real());
            else
                reverse(grad.reals());
        }
        else {
            auto& self = Base::getConstCastDerived();
            if constexpr (Scalar<U>)
                self.grads() += grad;
            else {
                static_assert(Tensor<U>, "[Error]: Unexpected type");
                assert(self.getShape() == grad.getShape() && "[Error]: Shape mismatch between two tensors");
                self.grads() += grad;
            }
        }
    }

    template<class Derived>
    __host__ __device__ void device_obj<LValueTensor<Derived>>::zero_grad() noexcept {
        Base::getDerived().grads().zeros();
    }

    template<class Derived>
    template<RNG R>
    void device_obj<LValueTensor<Derived>>::random_uniform() {
        Derived::template random_uniform<R>(Base::getDerived().getShape()).toDeviceAsync(Base::getDerived());
    }

    template<class Derived>
    template<RNG R>
    void device_obj<LValueTensor<Derived>>::random_normal() {
        Derived::template random_normal<R>(Base::getDerived().getShape()).toDeviceAsync(Base::getDerived());
    }

    template<class Derived>
    template<RNG R>
    void device_obj<LValueTensor<Derived>>::random_any(auto& distribution) {
        Derived::template random_any<R>(Base::getDerived().getShape(), distribution).toDeviceAsync(Base::getDerived());
    }

    template<class Derived>
    __device__ auto device_obj<LValueTensor<Derived>>::data_ptr(this auto&& self, const IndexType& index) noexcept {
        return self.getDerived().data_ptr(index);
    }

    template<class Derived>
    __device__ auto device_obj<LValueTensor<Derived>>::data_ptr(this auto&& self, std::integral auto... dims) noexcept {
        static_assert(sizeof...(dims) == Base::NDim, "[Error]: NDim is not consistent");
        return self.data_ptr(IndexType({static_cast<size_t>(dims)...}));
    }
}
