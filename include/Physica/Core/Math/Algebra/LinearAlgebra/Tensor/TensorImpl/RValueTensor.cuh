/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Parallel/Executor/CUDAExecutor.cuh"
#include "Physica/Core/Parallel/ThreadBlock.cuh"
#include "Physica/Core/Utils/CUDA/device_obj.h"
#include "RValueTensor.h"

namespace Physica {
    template<class Derived, Scalar ScalarT>
    class device_obj<RValueTensor<Derived, ScalarT>> : public CRTP<device_obj<RValueTensor<Derived, ScalarT>>> {
        static_assert(!is_device_obj<Derived>::value, "[Error]: Nested device_obj is not allowed");
        using host_obj = RValueTensor<Derived, ScalarT>;
        using This = device_obj<host_obj>;
        using Base = CRTP<This>;
    public:
        constexpr static int NDim = host_obj::NDim;
        using ScalarType = ScalarT;
        using IndexType = host_obj::IndexType;
    protected:
        using T = ScalarType;
        using Tr = T::RealType;
        using Tv = T::ValueType;
        using Trv = Tr::ValueType;
        using Tc = T::ComplexType;
        using Tcv = Tc::ValueType;
    public:
        ~device_obj() = default;
        /* Operators */
        [[nodiscard]] __host__ __device__ bool operator==(this const auto& self, const Tensor auto& other) noexcept;
        /* Operations */
        __host__ __device__ void assign(this const auto& self, Tensor auto&& target);
        __host__ __device__ void assert_assign(const Tensor auto& source) const noexcept;
        [[nodiscard]] __host__ __device__ constexpr KernelConfig makeKernelConfig() const noexcept;

        [[nodiscard]] __device__ decltype(auto) calc(const IndexType& indices) const;
        [[nodiscard]] __device__ decltype(auto) calc(std::integral auto... dims) const;
        [[nodiscard]] __host__ __device__ auto toIndex1D(const IndexType& indices) const noexcept;
        [[nodiscard]] __host__ __device__ auto toIndexND(size_t index) const noexcept;
        __device__ void forND(std::invocable<T, IndexType> auto fn) const;

        void reverse(const Tensor auto& y, const Tensor auto& grad) const noexcept;
        [[nodiscard]] __host__ __device__ T sum() const;
        template<int Dim>
        [[nodiscard]] __host__ __device__ auto sum(this auto&& self);

        [[nodiscard]] __host__ __device__ auto fiber(this auto&&, IndexVar auto...) noexcept;
        [[nodiscard]] __host__ __device__ auto slice(this auto&&, IndexVar auto...) noexcept;
        [[nodiscard]] __host__ __device__ auto block(this auto&&, IndexVar auto...) noexcept;
        [[nodiscard]] __host__ __device__ auto block(this auto&&, IndexType from, IndexType count) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ auto flatten(this auto&&) noexcept;

        __host__ __device__ void resize(this auto&, const Tensor auto& x);
        __host__ __device__ auto resize(this auto&, std::integral auto... dims);

        [[nodiscard]] __host__ __device__ decltype(auto) reals(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ auto imags(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ auto squaredNorms(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ auto norms(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] __host__ __device__ auto grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t dim(int index) const noexcept;
        [[nodiscard]] __host__ __device__ constexpr IndexType getShape() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getSize() const noexcept;
        [[nodiscard]] __host__ __device__ bool empty() const noexcept;
        [[nodiscard]] __device__ bool isFinite() const noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static int ndim() noexcept { return NDim; }
        [[nodiscard]] __host__ __device__ consteval static bool isForwardDiff() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isReverseDiff() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isDiffable() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isComplex() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isLValueTensor() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isStrided() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isCompact() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isSparse() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isStaticShape() noexcept;
        [[nodiscard]] __host__ __device__ consteval static auto getShapeAtCompile() noexcept -> IndexType;
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept;
        __host__ __device__ consteval static void static_assert_assign(const Scalar auto& source) noexcept;
        __host__ __device__ consteval static void static_assert_assign(const Tensor auto& source) noexcept;
    protected:
        device_obj() = default;
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
    };
}

namespace Physica {
    template<class T, Scalar S>
    class Traits<device_obj<RValueTensor<T, S>>> {
    public:
        using Derived = device_obj<T>;
    };
}

#include "RValueTensorImpl/RValueTensorImpl.cuh"
#include "RValueTensorImpl/Flatten.cuh"
#include "RValueTensorImpl/TensorFiber.cuh"
#include "RValueTensorImpl/TensorSlice.cuh"
#include "RValueTensorImpl/TensorBlock.cuh"
#include "RValueTensorImpl/Sum.cuh"
#include "RValueTensorImpl/Conjugate.cuh"
#include "RValueTensorImpl/TensorConvert.cuh"
#include "TensorExpr.cuh" // IWYU pragma: export
