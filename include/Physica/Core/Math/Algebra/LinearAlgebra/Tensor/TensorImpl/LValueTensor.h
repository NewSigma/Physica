/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "RValueTensor.h"

namespace Physica {
    template<class Derived>
    class LValueTensor : public RValueTensor<Derived> {
        using This = LValueTensor<Derived>;
        using Base = RValueTensor<Derived>;
    public:
        using typename Base::IndexType;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        ~LValueTensor() = default;
        /* Operators */
        auto operator=(Scalar auto x) noexcept -> Derived&;
        void operator+=(Scalar auto x) noexcept;
        void operator-=(Scalar auto x) noexcept;
        void operator*=(Scalar auto x) noexcept;
        void operator/=(Scalar auto x) noexcept;

        auto operator=(const Tensor auto& other) -> Derived&;
        void operator+=(const Tensor auto& x);
        void operator-=(const Tensor auto& x);

        [[nodiscard]] decltype(auto) operator[](this auto&&, const IndexType& index);
        [[nodiscard]] decltype(auto) operator[](this auto&&, std::integral auto... dims);
        [[nodiscard]] decltype(auto) operator[](this auto&&, const std::same_as<Var> auto&... vars);
        /* Operations */
        [[nodiscard]] decltype(auto) calc(const IndexType& index) const { return operator[](index); }
        [[nodiscard]] decltype(auto) calc(std::integral auto... dims) const { return operator[](dims...); }

        void reverse(const auto& grad) const noexcept;

        void forND(std::invocable<T&, IndexType> auto fn);
        void forND(std::invocable<const T&, IndexType> auto fn) const;

        void zero_grad() noexcept;
        void zeros() noexcept;
        void clamp_min(Tv minimum);
        void clamp_max(Tv maximum);
        template<RNG R> void random_uniform();
        template<RNG R> void random_normal();
        template<RNG R> void random_any(auto& distribution);
        /* Getters */
        [[nodiscard]] auto data_ptr(this auto&&, const IndexType& index) noexcept;
        [[nodiscard]] auto data_ptr(this auto&&, std::integral auto... dims) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isLValueTensor() noexcept { return true; }
    protected:
        LValueTensor() = default;
        LValueTensor(const This&) = default;
        LValueTensor(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
    };
}

#include "LValueTensorImpl/LValueTensorImpl.h"
#include "LValueTensorImpl/Flatten.h"
