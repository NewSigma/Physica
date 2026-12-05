/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../LValueTensor.h"
#include "TensorBlock.h"
#include "TensorFiber.h"
#include "TensorSlice.h"

namespace Physica {
    template<class Derived>
    auto LValueTensor<Derived>::operator=(Scalar auto x) noexcept -> Derived& {
        Base::getDerived().flatten() = x;
        return Base::getDerived();
    }

    template<class Derived>
    void LValueTensor<Derived>::operator+=(Scalar auto x) noexcept {
        auto& t = Base::getDerived();
        (t + x).assign(t);
    }

    template<class Derived>
    void LValueTensor<Derived>::operator-=(Scalar auto x) noexcept {
        auto& t = Base::getDerived();
        (t - x).assign(t);
    }

    template<class Derived>
    void LValueTensor<Derived>::operator*=(Scalar auto x) noexcept {
        auto& t = Base::getDerived();
        (t * x).assign(t);
    }

    template<class Derived>
    void LValueTensor<Derived>::operator/=(Scalar auto x) noexcept {
        auto& t = Base::getDerived();
        (t / x).assign(t);
    }

    template<class Derived>
    Derived& LValueTensor<Derived>::operator=(const Tensor auto& other) {
        Derived& x = Base::getDerived();
        x.resize(other);
        other.assign(x);
        return x;
    }

    template<class Derived>
    void LValueTensor<Derived>::operator+=(const Tensor auto& x) {
        Base::getDerived() = Base::getDerived() + x;
    }

    template<class Derived>
    void LValueTensor<Derived>::operator-=(const Tensor auto& x) {
        Base::getDerived() = Base::getDerived() - x;
    }

    template<class Derived>
    decltype(auto) LValueTensor<Derived>::operator[](this auto&& self, const IndexType& index) {
        return *self.data_ptr(index);
    }

    template<class Derived>
    decltype(auto) LValueTensor<Derived>::operator[](this auto&& self, std::integral auto... dims) {
        static_assert(sizeof...(dims) == Base::NDim, "[Error]: NDim is not consistent");
        return self[IndexType({static_cast<size_t>(dims)...})];
    }

    template<class Derived>
    decltype(auto) LValueTensor<Derived>::operator[](this auto&& self, const std::same_as<Var> auto&... vars) {
        static_assert(sizeof...(vars) == Base::NDim, "[Error]: NDim is not consistent");
        return std::forward<decltype(self)>(self).ein(vars...);
    }

    template<class Derived>
    void LValueTensor<Derived>::forND(std::invocable<T&, IndexType> auto fn) {
        Physica::forND(Base::getShape(), [this, fn](const IndexType& index) {
            fn(operator[](index), index);
        });
    }

    template<class Derived>
    void LValueTensor<Derived>::forND(std::invocable<const T&, IndexType> auto fn) const {
        Physica::forND(Base::getShape(), [this, fn](const IndexType& index) {
            fn(operator[](index), index);
        });
    }

    template<class Derived>
    void LValueTensor<Derived>::reverse(const auto& grad) const noexcept {
        using U = std::remove_cvref_t<decltype(grad)>;
        static_assert(std::same_as<typename T::GradType, typename U::ScalarType>, "[Error]: Inconsistent ScalarType");
        static_assert(isReverseDiff());
        auto& self = Base::getConstCastDerived();
        if constexpr (Scalar<U>)
            self.grads() += grad;
        else {
            static_assert(Tensor<U>, "[Error]: Unexpected type");
            Base::assert_assign(grad);
            self.grads() += grad;
        }
    }

    template<class Derived>
    void LValueTensor<Derived>::zero_grad() noexcept {
        Base::getDerived().grads().zeros();
    }

    template<class Derived>
    void LValueTensor<Derived>::zeros() noexcept {
        Base::getDerived().flatten().zeros();
    }

    template<class Derived>
    void LValueTensor<Derived>::clamp_min(Tv minimum) {
        Base::getDerived().flatten().clamp_min(minimum);
    }

    template<class Derived>
    void LValueTensor<Derived>::clamp_max(Tv maximum) {
        Base::getDerived().flatten().clamp_max(maximum);
    }

    template<class Derived>
    template<RNG R>
    void LValueTensor<Derived>::random_uniform() {
        Base::getDerived().flatten().template random_uniform<R>();
    }

    template<class Derived>
    template<RNG R>
    void LValueTensor<Derived>::random_normal() {
        Base::getDerived().flatten().template random_normal<R>();
    }

    template<class Derived>
    template<RNG R>
    void LValueTensor<Derived>::random_any(auto& distribution) {
        Base::getDerived().flatten().template random_any<R>(distribution);
    }

    template<class Derived>
    auto LValueTensor<Derived>::data_ptr(this auto&& self, const IndexType& index) noexcept {
        return self.getDerived().data_ptr(index);
    }

    template<class Derived>
    auto LValueTensor<Derived>::data_ptr(this auto&& self, std::integral auto... dims) noexcept {
        static_assert(sizeof...(dims) == Base::NDim, "[Error]: NDim is not consistent");
        return self.data_ptr(IndexType({static_cast<size_t>(dims)...}));
    }

    template<class Derived>
    void operator*=(LValueTensor<Derived>& grid, typename Derived::ScalarType factor) {
        for (size_t i = 0; i < grid.getDimX(); ++i)
            for (size_t j = 0; j < grid.getDimY(); ++j)
                for (size_t k = 0; k < grid.getDimZ(); ++k)
                    grid(i, j, k) *= factor;
    }
}
