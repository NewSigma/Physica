/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Utils/CRTP.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/Tensor.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/IndexVar/Index.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/IndexVar/IndexVar.h"

namespace Physica {
    template<class Derived> class LValueTensor;
    template<class> class Flatten;
    template<class> class Conjugate;
    template<class T> class RealTensor;
    template<class T> class ImagTensor;
    template<class T> class SquaredNormTensor;
    template<class T> class NormTensor;
    template<class T> class ValueTensor;
    template<class T, int GradOrder> class GradTensor;

    template<class, int> class TensorFiber;
    template<class, int, int> class TensorSlice;
    template<class> class TensorBlock;
    template<class, int> class TensorSum;

    template<class Derived, Scalar ScalarT>
    class RValueTensor : public CRTP<RValueTensor<Derived, ScalarT>> {
        static_assert(!DeviceObj<Derived>, "[Error]: device_obj<> must be outside RValueTensor<>");
        using This = RValueTensor<Derived, ScalarT>;
        using Base = CRTP<This>;
    public:
        constexpr static int NDim = Traits<Derived>::NDim;
        using ScalarType = ScalarT;
        using IndexType = Index<NDim>;
    protected:
        using T = ScalarType;
        using Tr = T::RealType;
        using Tv = T::ValueType;
        using Trv = Tr::ValueType;
        using Tc = T::ComplexType;
        using Tcv = Tc::ValueType;
    public:
        ~RValueTensor() = default;
        /* Operators */
        [[nodiscard]] bool operator==(this const auto& self, const Tensor auto& other) noexcept;
        /* Operations */
        void assign(Tensor auto&& target) const noexcept;
        void assert_assign(const Tensor auto& source) const noexcept;

        [[nodiscard]] decltype(auto) calc(IndexType indices) const;
        [[nodiscard]] decltype(auto) calc(std::integral auto... dims) const;
        [[nodiscard]] size_t toIndex1D(const IndexType& indices) const noexcept;
        [[nodiscard]] IndexType toIndexND(size_t index) const noexcept;
        void forND(std::invocable<T, IndexType> auto fn) const;

        void reverse(this const This&, const Tensor auto& grad) noexcept;
        void reverse(this const This&, const Tensor auto& y, const Tensor auto& grad) noexcept;
        [[nodiscard]] CoDiff<T> sum() const;
        template<int Dim>
        [[nodiscard]] auto sum(this auto&& self);

        [[nodiscard]] auto fiber(this auto&&, IndexVar auto...) noexcept;
        [[nodiscard]] auto slice(this auto&&, IndexVar auto...) noexcept;
        [[nodiscard]] auto block(this auto&&, IndexVar auto...) noexcept;
        [[nodiscard]] auto block(this auto&&, IndexType from, IndexType count) noexcept;
        [[nodiscard]] decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] auto flatten(this auto&&) noexcept;
        [[nodiscard]] auto ein(this auto&&, const std::same_as<Var> auto&... indices) noexcept;

        void resize(this auto&, const Tensor auto& x);
        auto resize(this auto&, std::integral auto... dims);

        [[nodiscard]] decltype(auto) reals(this auto&&) noexcept;
        [[nodiscard]] auto imags(this auto&&) noexcept;
        [[nodiscard]] auto squaredNorms(this auto&&) noexcept;
        [[nodiscard]] auto norms(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] auto grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t dim(int index) const noexcept;
        [[nodiscard]] constexpr IndexType getShape() const noexcept;
        [[nodiscard]] constexpr size_t getSize() const noexcept;
        [[nodiscard]] bool empty() const noexcept;
        [[nodiscard]] bool isFinite() const noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static int ndim() noexcept { return NDim; }
        [[nodiscard]] __host__ __device__ consteval static bool isStaticShape() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isForwardDiff() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isReverseDiff() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isDiffable() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isComplex() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isLValueTensor() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isStrided() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isCompact() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isSparse() noexcept;
        [[nodiscard]] __host__ __device__ consteval static auto getShapeAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept;
        __host__ __device__ consteval static void static_assert_assign(const Scalar auto& source) noexcept;
        __host__ __device__ consteval static void static_assert_assign(const Tensor auto& source) noexcept;
    protected:
        RValueTensor() = default;
        RValueTensor(const This&) = default;
        RValueTensor(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
    private:
        /* Static members */
        template<IndexVar... Ts>
        __host__ __device__ consteval static int calcFiberDim() noexcept;
        template<IndexVar... Ts>
        __host__ __device__ consteval static Array<int, 2> calcSliceDim() noexcept;
        /* Friends */
        friend class device_obj<This>;
    };
    /**
     * Use std::same_as<double> to avoid ambiguous overload with the uint64_t version
     */
    template<Tensor X1, Tensor X2>
    bool tensorNear(const X1& t1, const X2& t2, std::same_as<double> auto precision) noexcept {
        using T = Internal::BinaryScalarOpRtnTy<typename X1::ScalarType, typename X2::ScalarType>::Type;
        assert(t1.getShape() == t2.getShape());
        for (size_t i = 0; i < t1.getSize(); ++i) {
            const auto indices = t1.toIndexND(i);
            if (!scalarNear(T(t1.calc(indices)), T(t2.calc(indices)), precision))
                return false;
        }
        return true;
    }

    template<Tensor X1, Tensor X2>
    bool tensorNear(const X1& t1, const X2& t2, uint64_t ulp) noexcept {
        using T = Internal::BinaryScalarOpRtnTy<typename X1::ScalarType, typename X2::ScalarType>::Type;
        assert(t1.getShape() == t2.getShape());
        for (size_t i = 0; i < t1.getSize(); ++i) {
            const auto indices = t1.toIndexND(i);
            if (!scalarNear(T(t1.calc(indices)), T(t2.calc(indices)), ulp))
                return false;
        }
        return true;
    }
}

namespace Physica {
    template<class T, Scalar S>
    class Traits<RValueTensor<T, S>> {
    public:
        using Derived = T;
    };
}

#include "Physica/Core/Math/Algebra/LinearAlgebra/IndexVar/Ein.h"
#include "RValueTensorImpl/RValueTensorImpl.h"
#include "RValueTensorImpl/Conjugate.h"
#include "RValueTensorImpl/TensorConvert.h"
#include "TensorExpr.h"
