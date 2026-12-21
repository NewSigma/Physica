/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueTensor.h"
#include "TensorBlock.h"
#include "TensorFiber.h"
#include "TensorSlice.h"
#include "Physica/Core/Utils/Container/ArrayND.h"

namespace Physica {
    template<class Derived, Scalar ScalarT>
    bool RValueTensor<Derived, ScalarT>::operator==(this const auto& self, const Tensor auto& other) noexcept {
        if constexpr (self.isDiffable() && other.isDiffable())
            return self.values() == other.values() && self.grads() == other.grads();
        else {
            if (self.getShape() != other.getShape())
                return false;
            return self.flatten() == other.flatten();
        }
    }

    template<class Derived, Scalar ScalarT>
    void RValueTensor<Derived, ScalarT>::assign(Tensor auto&& target) const noexcept {
        target.assert_assign(Base::getDerived());
        if constexpr (!isDiffable() && target.isDiffable()) {
            Base::getDerived().assign(target.values());
            target.zero_grad();
        }
        else {
            const size_t size = Base::getDerived().getSize();
            for (size_t i = 0; i < size; ++i) {
                const auto indices = toIndexND(i);
                target[indices] = calc(indices);
            }
        }
    }

    template<class Derived, Scalar ScalarT>
    void RValueTensor<Derived, ScalarT>::assert_assign(const Tensor auto& source) const noexcept {
        static_assert_assign(source);
        if constexpr (std::is_same<Derived, std::remove_cvref_t<decltype(source)>>::value)
            assert(this != &source && "[Error]: Self assign is likely a bug");
        assert(getShape() == source.getShape() && "[Error]: Shape mismatch between two tensors");
    }

    template<class Derived, Scalar ScalarT>
    decltype(auto) RValueTensor<Derived, ScalarT>::calc(IndexType indices) const {
        return Base::getDerived().calc(indices);
    }

    template<class Derived, Scalar ScalarT>
    decltype(auto) RValueTensor<Derived, ScalarT>::calc(std::integral auto... dims) const {
        static_assert(sizeof...(dims) == NDim, "[Error]: NDim is not consistent");
        return calc(IndexType({static_cast<size_t>(dims)...}));
    }

    template<class Derived, Scalar ScalarT>
    size_t RValueTensor<Derived, ScalarT>::toIndex1D(const IndexType& indices) const noexcept {
        return IndexType::toIndex1D(getShape(), indices);
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::toIndexND(size_t index) const noexcept -> IndexType {
        return IndexType::toIndexND(getShape(), index);
    }

    template<class Derived, Scalar ScalarT>
    void RValueTensor<Derived, ScalarT>::forND(std::invocable<T, IndexType> auto fn) const {
        Physica::forND(getShape(), [this, fn](const IndexType& index) {
            fn(calc(index), index);
        });
    }

    template<class Derived, Scalar ScalarT>
    void RValueTensor<Derived, ScalarT>::reverse(this const This& self, const Tensor auto& grad) noexcept {
        static_assert(isReverseDiff());
        static_assert(!Diffable<decltype(grad)>, "[Error]: The gradient of reverse diff must be a plain value");
        const Derived& derived = self.getDerived();
        derived.grads().assert_assign(grad);
        derived.flatten().reverse(grad.flatten());
    }

    template<class Derived, Scalar ScalarT>
    void RValueTensor<Derived, ScalarT>::reverse(this const This& self, const Tensor auto&, const Tensor auto& grad) noexcept {
        static_assert(isReverseDiff());
        static_assert(!Diffable<decltype(grad)>, "[Error]: The gradient of reverse diff must be a plain value");
        self.getDerived().reverse(grad);
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::sum() const -> CoDiff<T> {
        const auto& x = Base::getDerived();
        if constexpr (isReverseDiff()) {
            auto& result = co_yield x.values().sum();
            x.reverse(result.grad());
        }
        else
            co_return x.flatten().sum();
    }

    template<class Derived, Scalar ScalarT>
    template<int Dim>
    auto RValueTensor<Derived, ScalarT>::sum(this auto&& self) {
        using Self = decltype(self);
        return TensorSum<Self, Dim>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::fiber(this auto&& self, IndexVar auto... indices) noexcept {
        using Self = decltype(self);
        constexpr int Dim = calcFiberDim<decltype(indices)...>();
        return TensorFiber<Self, Dim>(std::forward<Self>(self), indices...);
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::slice(this auto&& self, IndexVar auto... indices) noexcept {
        using Self = decltype(self);
        constexpr auto Dim = calcSliceDim<decltype(indices)...>();
        return TensorSlice<Self, Dim[0], Dim[1]>(std::forward<Self>(self), indices...);
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::block(this auto&& self, IndexVar auto... indices) noexcept {
        using Self = decltype(self);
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
        return TensorBlock<Self>(std::forward<Self>(self), std::move(from), std::move(count));
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::block(this auto&& self, IndexType from, IndexType count) noexcept {
        using Self = decltype(self);
        return TensorBlock<Self>(std::forward<Self>(self), std::move(from), std::move(count));
    }

    template<class Derived, Scalar ScalarT>
    decltype(auto) RValueTensor<Derived, ScalarT>::conjugate(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isComplex())
            return Conjugate<Self>(std::forward<Self>(self));
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::flatten(this auto&& self) noexcept {
        using Self = decltype(self);
        return Flatten<Self>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::ein(this auto&& self, const std::same_as<Var> auto&... indices) noexcept {
        static_assert(sizeof...(indices) == NDim, "[Error]: Number of indices must match tensor dimension");
        using Self = decltype(self);
        return Ein<Self>(std::forward<Self>(self), Array<const Var*, NDim>{(&indices)...});
    }

    template<class Derived, Scalar ScalarT>
    void RValueTensor<Derived, ScalarT>::resize(this auto& self, const Tensor auto& x) {
        self.resize(x.getShape());
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::resize(this auto& self, std::integral auto... dims) {
        static_assert(sizeof...(dims) == NDim, "[Error]: NDim is not consistent");
        return self.resize(IndexType({static_cast<size_t>(dims)...}));
    }

    template<class Derived, Scalar ScalarT>
    decltype(auto) RValueTensor<Derived, ScalarT>::reals(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isComplex())
            return RealTensor<Self>(std::forward<Self>(self));
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::imags(this auto&& self) noexcept {
        using Self = decltype(self);
        return ImagTensor<Self>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::squaredNorms(this auto&& self) noexcept {
        using Self = decltype(self);
        return SquaredNormTensor<Self>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    auto RValueTensor<Derived, ScalarT>::norms(this auto&& self) noexcept {
        using Self = decltype(self);
        return NormTensor<Self>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    decltype(auto) RValueTensor<Derived, ScalarT>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isDiffable())
            return ValueTensor<Self>(std::forward<Self>(self));
        else
            return std::forward<Self>(self);
    }

    template<class Derived, Scalar ScalarT>
    template<int GradOrder>
    auto RValueTensor<Derived, ScalarT>::grads(this auto&& self) noexcept {
        using Self = decltype(self);
        return GradTensor<Self, GradOrder>(std::forward<Self>(self));
    }

    template<class Derived, Scalar ScalarT>
    constexpr size_t RValueTensor<Derived, ScalarT>::dim(int index) const noexcept {
        return getShape()[index];
    }

    template<class Derived, Scalar ScalarT>
    constexpr auto RValueTensor<Derived, ScalarT>::getShape() const noexcept -> IndexType {
        return Base::getDerived().getShape();
    }

    template<class Derived, Scalar ScalarT>
    constexpr size_t RValueTensor<Derived, ScalarT>::getSize() const noexcept {
        size_t size = dim(0);
        for (int i = 1; i < NDim; ++i)
            size *= dim(i);
        return size;
    }

    template<class Derived, Scalar ScalarT>
    bool RValueTensor<Derived, ScalarT>::empty() const noexcept {
        return Base::getDerived().getSize() == 0;
    }

    template<class Derived, Scalar ScalarT>
    bool RValueTensor<Derived, ScalarT>::isFinite() const noexcept {
        for (size_t i = 0; i < getSize(); ++i)
            if (!calc(toIndexND(i)).isFinite())
                return false;
        return true;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isForwardDiff() noexcept {
        return ScalarType::isForwardDiff();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isReverseDiff() noexcept {
        return ScalarType::isReverseDiff();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isDiffable() noexcept {
        return Diffable<T>;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isComplex() noexcept {
        return ScalarType::isComplex();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isLValueTensor() noexcept {
        return false;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isStrided() noexcept {
        return false;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isCompact() noexcept {
        return false;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isSparse() noexcept {
        return requires { std::declval<Derived>().getNumNonZero(); };
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval bool RValueTensor<Derived, ScalarT>::isStaticShape() noexcept {
        return Derived::isStaticShape();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval size_t RValueTensor<Derived, ScalarT>::getSizeAtCompile() noexcept {
        return Dynamic;
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval auto RValueTensor<Derived, ScalarT>::getShapeAtCompile() noexcept {
        return Derived::getShapeAtCompile();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval void RValueTensor<Derived, ScalarT>::static_assert_assign(const Scalar auto& source) noexcept {
        using U = std::remove_cvref_t<decltype(source)>;
        T::template static_assert_assign<U>();
    }

    template<class Derived, Scalar ScalarT>
    __host__ __device__ consteval void RValueTensor<Derived, ScalarT>::static_assert_assign(const Tensor auto& source) noexcept {
        constexpr size_t S1 = Derived::getSizeAtCompile();
        constexpr size_t S2 = source.getSizeAtCompile();
        static_assert(S1 == S2 || S1 == Dynamic || S2 == Dynamic, "[Error]: Size mismatch between two tensors");

        using U = std::remove_cvref_t<decltype(source)>::ScalarType;
        T::template static_assert_assign<U>();
    }

    template<class Derived, Scalar ScalarT>
    template<IndexVar... Ts>
    __host__ __device__ consteval int RValueTensor<Derived, ScalarT>::calcFiberDim() noexcept {
        constexpr IndexVarInfo<Ts...> info{};
        static_assert(info.getNumAnonymous() == 1, "[Error]: Fiber requires 1 anonymous var");
        return std::ranges::distance(info.isAnonymous.begin(), std::ranges::find(info.isAnonymous, true));
    }

    template<class Derived, Scalar ScalarT>
    template<IndexVar... Ts>
    __host__ __device__ consteval Array<int, 2> RValueTensor<Derived, ScalarT>::calcSliceDim() noexcept {
        constexpr IndexVarInfo<Ts...> info{};
        static_assert(info.getNumAnonymous() == 2, "[Error]: Slice requires 2 anonymous var");
        Array<int, 2> result{};
        int count = 0;
        for (int i = 0; i < info.size() && count < 2; ++i) {
            if (info.isAnonymous[i])
                result[count++] = i;
        }
        return result;
    }
}

#include "Flatten.h"
#include "Sum.h"
