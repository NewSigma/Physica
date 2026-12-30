/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "LValueVector.h"
#include "RValueVector.cuh"

namespace Physica {
    template<class Derived>
    class device_obj<LValueVector<Derived>> : public device_obj<RValueVector<Derived>> {
        using This = device_obj<LValueVector<Derived>>;
        using Base = device_obj<RValueVector<Derived>>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
        using typename Base::Trv;
    public:
        ~device_obj() = default;
        /* Operators */
        __host__ __device__ auto operator=(Scalar auto x) -> device_obj<Derived>&;
        __host__ __device__ void operator+=(Scalar auto x);
        __host__ __device__ void operator-=(Scalar auto x);
        __host__ __device__ void operator*=(Scalar auto x);
        __host__ __device__ void operator/=(Scalar auto x);

        __host__ __device__ device_obj<Derived>& operator=(const Vector auto& v);
        __host__ __device__ void operator+=(const Vector auto& v);
        __host__ __device__ void operator-=(const Vector auto& v);

        [[nodiscard]] __device__ decltype(auto) operator[](this auto&&, size_t index);
        /* Operations */
        [[nodiscard]] __device__ T calc(size_t index) const;
        [[nodiscard]] __device__ T calc(size_t index, instanceof_x<ThreadBlock> auto) const;
        __device__ void writePacket(Packet auto packet, size_t index) noexcept;
        __device__ void writePacket(Packet auto packet, size_t index, size_t count) noexcept;

        __host__ __device__ void reverse(const auto& grad) const noexcept;

        template<size_t Length = Dynamic>
        [[nodiscard]] __host__ __device__ auto head(this auto&&, size_t to) noexcept;
        template<size_t Length = Dynamic>
        [[nodiscard]] __host__ __device__ auto tail(this auto&&, size_t from) noexcept;
        template<size_t Length = Dynamic>
        [[nodiscard]] __host__ __device__ auto segment(this auto&&, size_t from, size_t to) noexcept;
        template<int Major, size_t Row = Dynamic, size_t Col = Dynamic>
        [[nodiscard]] __host__ __device__ auto reshape(this auto&& self, size_t row, size_t col) noexcept;
        template<size_t Row = Dynamic, size_t Col = Dynamic>
        [[nodiscard]] __host__ __device__ auto reshape_row(this auto&& self, size_t row, size_t col) noexcept;
        template<size_t Row = Dynamic, size_t Col = Dynamic>
        [[nodiscard]] __host__ __device__ auto reshape_col(this auto&& self, size_t row, size_t col) noexcept;
        [[nodiscard]] __host__ __device__ auto reshape_like(this auto&& self, const Matrix auto& mat) noexcept;

        __host__ __device__ void zeros() noexcept;
        void zero_grad() noexcept;
        template<RNG R>
        void random_uniform();
        template<RNG R>
        void random_normal();
        template<RNG R>
        void random_any(auto& distribution);
        /* Getters */
        [[nodiscard]] __host__ __device__ auto data_ptr(this auto&&, size_t index) noexcept;
        [[nodiscard]] __host__ __device__ auto& front(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ auto& back(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isLValueVector() noexcept { return true; }
    protected:
        device_obj() = default;
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
    };
}

#include "LValueVectorImpl/LValueVectorImpl.cuh"
#include "LValueVectorImpl/VectorConvert/RealVector.cuh"
#include "LValueVectorImpl/VectorConvert/ImagVector.cuh"
#include "LValueVectorImpl/VectorConvert/ValueVector.cuh"
#include "LValueVectorImpl/VectorConvert/GradVector.cuh"
#include "LValueVectorImpl/LVectorBlock.cuh"
