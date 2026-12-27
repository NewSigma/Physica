/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueTensor.h"

namespace Physica {
    template<Tensor X>
    class Conjugate<X> : public RValueTensor<Conjugate<X>> {
        using This = Conjugate;
        using Base = RValueTensor<This>;
        using IndexType = typename std::remove_cvref_t<X>::IndexType;
    protected:
        using typename Base::T;
    private:
        decay_rvalue_t<X> tensor;
    public:
        explicit Conjugate(X&& tensor_) : tensor(std::forward<X>(tensor_)) {}
        Conjugate(const This&) = default;
        Conjugate(This&&) noexcept = default;
        ~Conjugate() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] decltype(auto) calc(const IndexType& index) const { return tensor.calc(index).conjugate(); }

        [[nodiscard]] decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] constexpr IndexType getShape() const noexcept { return tensor.getShape(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticShape() noexcept { return std::remove_cvref_t<X>::isStaticShape(); }
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept { return std::remove_cvref_t<X>::getSizeAtCompile(); }
        [[nodiscard]] __host__ __device__ consteval static auto getShapeAtCompile() noexcept -> IndexType { return std::remove_cvref_t<X>::getShapeAtCompile(); }
    };

    template<Tensor X>
    decltype(auto) Conjugate<X>::conjugate(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), X>(self.tensor);
    }

    template<Tensor X>
    decltype(auto) Conjugate<X>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), X>(self.tensor).values().conjugate();
        else
            return std::forward<Self>(self);
    }
}

namespace Physica {
    template<Tensor X>
    class Traits<Conjugate<X>> : public Traits<X> {
        static_assert(std::remove_cvref_t<X>::isComplex(), "[Error]: Unnecessary conjugate call on real tensor");
    };
}
