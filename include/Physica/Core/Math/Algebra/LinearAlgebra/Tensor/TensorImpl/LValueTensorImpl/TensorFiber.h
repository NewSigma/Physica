/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../LValueTensor.h"

namespace Physica {
    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isStrided())
    class TensorFiber<X, Dim> : public LValueVector<TensorFiber<X, Dim>> {
        using This = TensorFiber;
        using Base = LValueVector<TensorFiber<X, Dim>>;
        using IndexType = std::remove_cvref_t<X>::IndexType;

        static_assert(Dim < std::remove_cvref_t<X>::ndim());
    private:
        decay_rvalue_t<X> tensor;
        IndexType index;
    public:
        TensorFiber(X&& tensor, IndexVar auto... indices);
        TensorFiber(const This&) = default;
        TensorFiber(This&&) noexcept = default;
        ~TensorFiber() = default;
        /* Operators */
        using Base::operator=;
        /* Operations */
        using Base::resize;
        void resize(size_t length);
        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] auto grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getLength() const noexcept { return tensor.dim(Dim); }
        [[nodiscard]] auto data_ptr(this auto&& self, size_t i) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept { return std::remove_cvref_t<X>::getShapeAtCompile()[Dim]; }
    private:
        TensorFiber(X&& tensor, IndexType index);
        /* Friends */
        template<class, int> friend class TensorFiber;
    };

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isStrided())
    TensorFiber<X, Dim>::TensorFiber(X&& tensor_, IndexType index_) : tensor(std::forward<X>(tensor_)), index(std::move(index_)) {}

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isStrided())
    TensorFiber<X, Dim>::TensorFiber(X&& tensor, IndexVar auto... indices) : tensor(std::forward<X>(tensor)) {
        size_t i = 0;
        ([&]() {
            if constexpr (std::integral<decltype(indices)>) {
                assert(indices < tensor.dim(i));
                index[i] = indices;
            }
            i += 1;
        }(), ...);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isStrided())
    void TensorFiber<X, Dim>::resize([[maybe_unused]] size_t length) {
        assert(length == getLength());
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isStrided())
    decltype(auto) TensorFiber<X, Dim>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            auto&& v = propagate_rvalue_reference<decltype(self), X>(self.tensor).values();
            using X1 = decltype(v);
            return TensorFiber<X1, Dim>(std::forward<X1>(v), self.index);
        }
        else
            return std::forward<Self>(self);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isStrided())
    template<int GradOrder>
    auto TensorFiber<X, Dim>::grads(this auto&& self) noexcept {
        auto&& g = propagate_rvalue_reference<decltype(self), X>(self.tensor).template grads<GradOrder>();
        using X1 = decltype(g);
        return TensorFiber<X1, Dim>(std::forward<X1>(g), self.index);
    }

    template<Tensor X, int Dim> requires(std::remove_cvref_t<X>::isLValueTensor() && !std::remove_cvref_t<X>::isStrided())
    auto TensorFiber<X, Dim>::data_ptr(this auto&& self, size_t i) noexcept {
        auto idx = self.index;
        idx[Dim] = i;
        return self.tensor.data_ptr(idx);
    }
}
