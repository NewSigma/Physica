/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueTensor.cuh"
#include "Physica/Core/Utils/PlainStruct.h"

namespace Physica {
    template<class Derived, Scalar ScalarT>
    __host__ __device__ bool device_obj<RValueTensor<Derived, ScalarT>>::operator==(this const auto& self, const Tensor auto& other) noexcept {
        if constexpr (self.isDiffable() && other.isDiffable())
            return self.values() == other.values() && self.grads() == other.grads();
        else {
            if (self.getShape() != other.getShape())
                return false;
            return self.flatten() == other.flatten();
        }
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueTensor<Derived, ScalarT>>::assign(this const auto& self, Tensor auto&& target) {
        target.assert_assign(self);
        if (IsHost()) {
            auto func = [source_ = asStruct(self), target_ = asStruct(target)] __device__() mutable {
                const auto& source = source_.getDerived();
                auto& target = target_.getDerived();
                const size_t size = source.getSize();
                const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
                if (i < size) {
                    const auto indices = source.toIndexND(i);
                    target[indices] = source.calc(indices);
                }
            };
            CUDAExecutor::launch<CUDADevAttr::DefaultThreadsPerBlock>(func, self.makeKernelConfig());
        }

        if constexpr (IsDevice()) {
            const size_t size = self.getSize();
            for (size_t i = 0; i < size; ++i) {
                const auto indices = self.toIndexND(i);
                target[indices] = self.calc(indices);
            }
        }
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueTensor<Derived, ScalarT>>::assert_assign(const Tensor auto& source) const noexcept {
        static_assert_assign(source);
        if constexpr (std::same_as<device_obj<Derived>, std::remove_cvref_t<decltype(source)>>)
            assert(this != &source && "[Error]: Self assign is likely a bug");
        assert(getShape() == source.getShape() && "[Error]: Shape mismatch between two tensors");
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr KernelConfig device_obj<RValueTensor<Derived, ScalarT>>::makeKernelConfig() const noexcept {
        const size_t size = getSize();
        const uint32_t numThread = std::min<uint32_t>(size, CUDADevAttr::DefaultThreadsPerBlock);
        const uint32_t numBlock = (size + numThread - 1) / numThread;
        return KernelConfig(numBlock, numThread);
    }

    template<class Derived, Scalar ScalarT>
    __device__ decltype(auto) device_obj<RValueTensor<Derived, ScalarT>>::calc(const IndexType& indices) const {
        return Base::getDerived().calc(indices);
    }

    template<class Derived, Scalar ScalarT>
    __device__ decltype(auto) device_obj<RValueTensor<Derived, ScalarT>>::calc(std::integral auto... dims) const {
        static_assert(sizeof...(dims) == NDim, "[Error]: NDim is not consistent");
        return calc(IndexType({static_cast<size_t>(dims)...}));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::toIndex1D(const IndexType& indices) const noexcept {
        return IndexType::toIndex1D(getShape(), indices);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::toIndexND(size_t index) const noexcept {
        return IndexType::toIndexND(getShape(), index);
    }

    template<class Derived, Scalar ScalarT>
    __device__ void device_obj<RValueTensor<Derived, ScalarT>>::forND(std::invocable<T, IndexType> auto fn) const {
        const size_t size = getSize();
        for (size_t i = 0; i < size; ++i) {
            const auto indices = toIndexND(i);
            fn(calc(indices), indices);
        }
    }

    template<class Derived, Scalar ScalarT>
    void device_obj<RValueTensor<Derived, ScalarT>>::reverse(const Tensor auto&, const Tensor auto& grad) const noexcept {
        static_assert(isReverseDiff());
        static_assert(!Diffable<decltype(grad)>, "[Error]: The gradient of reverse diff must be a plain value");
        Base::getDerived().reverse(grad);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::sum() const -> T {
        return Base::getDerived().flatten().sum();
    }

    template<class Derived, Scalar ScalarT>
    template<int Dim>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::sum(this auto&& self) {
        using Self = decltype(self);
        return device_obj<TensorSum<Derived, Dim>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::fiber(this auto&& self, IndexVar auto... indices) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        constexpr int Dim = host_obj::template calcFiberDim<decltype(indices)...>();
        return device_obj<TensorFiber<X, Dim>>(std::forward<Self>(self), indices...);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::slice(this auto&& self, IndexVar auto... indices) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        constexpr auto Dim = host_obj::template calcSliceDim<decltype(indices)...>();
        return device_obj<TensorSlice<X, Dim[0], Dim[1]>>(std::forward<Self>(self), indices...);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ decltype(auto) device_obj<RValueTensor<Derived, ScalarT>>::conjugate(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isComplex()) {
            using X = remove_device_obj<Self>::type;
            return device_obj<Conjugate<X>>(std::forward<Self>(self));
        }
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::flatten(this auto&& self) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        return device_obj<Flatten<X>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::block(this auto&& self, IndexVar auto... indices) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        static_assert(sizeof...(indices) == NDim, "[Error]: NDim is not consistent");
        constexpr IndexVarInfo<decltype(indices)...> info{};
        static_assert(info.getNumAnonymous() >= 3, "[Error]: Block requires at least 3 anonymous var");
        IndexType from{};
        IndexType count{};
        size_t i = 0;
        ([&]() {
            if constexpr (std::integral<decltype(indices)>) {
                from[i] = indices;
                count[i] = 1;
            }
            else {
                from[i] = 0;
                count[i] = self.dim(i);
            }
            i += 1;
        }(), ...);
        return device_obj<TensorBlock<X>>(std::forward<Self>(self), std::move(from), std::move(count));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::block(this auto&& self, IndexType from, IndexType count) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        return device_obj<TensorBlock<X>>(std::forward<Self>(self), std::move(from), std::move(count));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ void device_obj<RValueTensor<Derived, ScalarT>>::resize(this auto& self, const Tensor auto& x) {
        self.resize(x.getShape());
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::resize(this auto& self, std::integral auto... dims) {
        static_assert(sizeof...(dims) == NDim, "[Error]: NDim is not consistent");
        return self.resize(IndexType({static_cast<size_t>(dims)...}));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ decltype(auto) device_obj<RValueTensor<Derived, ScalarT>>::reals(this auto&& self) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        if constexpr (isComplex())
            return device_obj<RealTensor<X>>(std::forward<Self>(self));
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::imags(this auto&& self) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        return device_obj<ImagTensor<X>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::squaredNorms(this auto&& self) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        return device_obj<SquaredNormTensor<X>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::norms(this auto&& self) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        return device_obj<NormTensor<X>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ decltype(auto) device_obj<RValueTensor<Derived, ScalarT>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        if constexpr (isDiffable())
            return device_obj<ValueTensor<X>>(std::forward<Self>(self));
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    template<int GradOrder>
    __host__ __device__ auto device_obj<RValueTensor<Derived, ScalarT>>::grads(this auto&& self) noexcept {
        using Self = decltype(self);
        using X = remove_device_obj_t<Self>;
        return device_obj<GradTensor<X, GradOrder>>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr size_t device_obj<RValueTensor<Derived, ScalarT>>::dim(int index) const noexcept {
        return getShape()[index];
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr auto device_obj<RValueTensor<Derived, ScalarT>>::getShape() const noexcept -> IndexType {
        return Base::getDerived().getShape();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ constexpr size_t device_obj<RValueTensor<Derived, ScalarT>>::getSize() const noexcept {
        size_t size = dim(0);
        for (int i = 1; i < NDim; ++i)
            size *= dim(i);
        return size;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ bool device_obj<RValueTensor<Derived, ScalarT>>::empty() const noexcept {
        return getSize() == 0;
    }

    template<class Derived, Scalar ScalarT>
    __device__ bool device_obj<RValueTensor<Derived, ScalarT>>::isFinite() const noexcept {
        const size_t size = getSize();
        for (size_t i = 0; i < size; ++i)
            if (!calc(toIndexND(i)).isFinite())
                return false;
        return true;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isForwardDiff() noexcept {
        return ScalarType::isForwardDiff();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isReverseDiff() noexcept {
        return ScalarType::isReverseDiff();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isDiffable() noexcept {
        return Diffable<T>;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isComplex() noexcept {
        return ScalarType::isComplex();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isLValueTensor() noexcept {
        return Derived::isLValueTensor();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isStrided() noexcept {
        return Derived::isStrided();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isCompact() noexcept {
        return Derived::isCompact();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isSparse() noexcept {
        return Derived::isSparse();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool device_obj<RValueTensor<Derived, ScalarT>>::isStaticShape() noexcept {
        return Derived::isStaticShape();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval size_t device_obj<RValueTensor<Derived, ScalarT>>::getSizeAtCompile() noexcept {
        return Derived::getSizeAtCompile();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval auto device_obj<RValueTensor<Derived, ScalarT>>::getShapeAtCompile() noexcept -> IndexType {
        return Derived::getShapeAtCompile();
    }
    // Redeclare to expose it to derived classes
    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval void device_obj<RValueTensor<Derived, ScalarT>>::static_assert_assign(const Scalar auto& source) noexcept {
        Derived::static_assert_assign(source);
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval void device_obj<RValueTensor<Derived, ScalarT>>::static_assert_assign(const Tensor auto& source) noexcept {
        static_assert(getSizeAtCompile() != Dynamic || DeviceObj<decltype(source)>, "[Error]: Host object cannot be assigned to dynamic device object");
        Derived::static_assert_assign(source);
    }
}
