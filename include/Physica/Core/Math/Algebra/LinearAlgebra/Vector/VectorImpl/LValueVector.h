/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "RValueVector.h"
#include "LValueVectorImpl/LVectorBlock.h"

namespace Physica {
    /**
     * \class LValueVector is a base class for vectors whose elements you can take the address of.
     * Any vector classes can be assigned to an LValueVector.
     */
    template<class Derived>
    class LValueVector : public RValueVector<Derived> {
        using Base = RValueVector<Derived>;
        using This = LValueVector<Derived>;

        template<Vector> class View;
    public:
        using Base::isComplex;
        using Base::isForwardDiff;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tr;
        using typename Base::Trv;
        using typename Base::Tv;
    public:
        ~LValueVector() = default;
        /* Operators */
        constexpr auto operator=(Scalar auto x) noexcept -> Derived&;
        void operator+=(Scalar auto x) noexcept;
        void operator-=(Scalar auto x) noexcept;
        void operator*=(Scalar auto x) noexcept;
        void operator/=(Scalar auto x) noexcept;

        template<ExecutePolicy P = Sequential>
        constexpr auto operator=(const Vector auto& v) -> Derived&;
        void operator+=(const Vector auto& v);
        void operator-=(const Vector auto& v);

        auto operator=(std::ranges::range auto&& r) noexcept -> Derived& requires(!Vector<decltype(r)>);
        [[nodiscard]] constexpr decltype(auto) operator[](this auto&&, size_t index);
        [[nodiscard]] constexpr decltype(auto) operator[](this auto&&, const Var& var);
        /* Operations */
        [[nodiscard]] constexpr decltype(auto) calc(size_t index) const;
        void writePacket(Packet auto packet, size_t index) noexcept;
        void writePacket(Packet auto packet, size_t index, size_t count) noexcept;
        [[nodiscard]] constexpr auto view(this auto&&) noexcept;

        void toNextMean(size_t lastNumSample, const Vector auto& sample) noexcept;
        void toNextVariance(Derived& mean, size_t lastNumSample, const Vector auto& sample) noexcept;
        void reverse(const auto& grad) const noexcept;

        template<size_t Length = Dynamic>
        [[nodiscard]] auto head(this auto&&, size_t to = Length) noexcept;
        template<size_t Length = Dynamic>
        [[nodiscard]] auto tail(this auto&&, size_t from) noexcept;
        template<size_t Length = Dynamic>
        [[nodiscard]] auto segment(this auto&&, size_t from, size_t to) noexcept;

        void zeros() noexcept;
        void zero_grad() noexcept;
        void clamp_min(Tv minimum);
        void clamp_max(Tv maximum);
        void toUnit();
        void standardize();
        using Base::householder;
        Tr householder();
        template<RNG R> void random_uniform();
        template<RNG R> void random_normal();
        template<RNG R> void random_rademacher(this auto&);
        template<RNG R> void random_any(auto& distribution);
        /* Getters */
        [[nodiscard]] constexpr auto data_ptr(this auto&&, size_t index) noexcept;
        [[nodiscard]] auto& front(this auto&&) noexcept;
        [[nodiscard]] auto& back(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isLValueVector() noexcept { return true; }
    protected:
        LValueVector() = default;
        LValueVector(const This&) = default;
        LValueVector(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
    };
}

#include "LValueVectorImpl/LValueVectorImpl.h"
#include "LValueVectorImpl/View.h"
#include "LValueVectorImpl/VectorConvert/RealVector.h"
#include "LValueVectorImpl/VectorConvert/ImagVector.h"
#include "LValueVectorImpl/VectorConvert/ValueVector.h"
#include "LValueVectorImpl/VectorConvert/GradVector.h"
#include "LValueVectorImpl/Sincos.h"
