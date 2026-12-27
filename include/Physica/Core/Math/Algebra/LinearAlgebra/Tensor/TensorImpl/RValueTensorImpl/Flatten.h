/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/RValueVector.h"
#include "../RValueTensor.h"

namespace Physica {
    template<Tensor T>
    class Flatten<T> : public RValueVector<Flatten<T>> {
        using This = Flatten;
        using Base = RValueVector<This>;

        decay_rvalue_t<T> tensor;
    public:
        Flatten(T&& tensor_) : tensor(std::forward<T>(tensor_)) {}
        Flatten(const This&) = default;
        Flatten(This&&) noexcept = default;
        ~Flatten() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] decltype(auto) calc(size_t index) const;
        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] auto grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getLength() const noexcept { return tensor.getSize(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept { return std::remove_cvref_t<T>::getSizeAtCompile(); }
    };

    template<Tensor T>
    decltype(auto) Flatten<T>::calc(size_t index) const {
        return tensor.calc(tensor.toIndexND(index));
    }

    template<Tensor T>
    decltype(auto) Flatten<T>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), T>(self.tensor).values().flatten();
        else
            return std::forward<Self>(self);
    }

    template<Tensor T>
    template<int GradOrder>
    auto Flatten<T>::grads(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), T>(self.tensor).template grads<GradOrder>().flatten();
    }
}
