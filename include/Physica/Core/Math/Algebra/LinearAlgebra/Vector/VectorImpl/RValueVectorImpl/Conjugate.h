/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueVector.h"

namespace Physica {
    template<Vector V>
    class Conjugate<V> : public RValueVector<Conjugate<V>> {
        using This = Conjugate;
        using Base = RValueVector<This>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        decay_rvalue_t<V> vec;
    public:
        explicit Conjugate(V&& vec_) : vec(std::forward<V>(vec_)) {}
        Conjugate(const This&) = default;
        Conjugate(This&&) noexcept = default;
        ~Conjugate() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Vector auto&& v) const noexcept;
        void assign_mkl(Vector auto& v) const noexcept;

        [[nodiscard]] T calc(size_t index) const { return vec.calc(index).conjugate(); }

        template<int Size>
        [[nodiscard]] SIMD<T, Size> packet(size_t index) const noexcept;
        template<int Size>
        [[nodiscard]] SIMD<T, Size> packet(size_t index, size_t count) const noexcept;

        [[nodiscard]] decltype(auto) transpose(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) hermite(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getLength() const noexcept { return vec.getLength(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept;
    };

    template<Vector V>
    template<ExecutePolicy P>
    void Conjugate<V>::assign(Vector auto&& v) const noexcept {
        Base::template assign_base<P>(v);
    }

    template<Vector V>
    template<int Size>
    auto Conjugate<V>::packet(size_t index) const noexcept -> SIMD<T, Size> {
        return vec.template packet<Size>(index).conjugate();
    }

    template<Vector V>
    template<int Size>
    auto Conjugate<V>::packet(size_t index, size_t count) const noexcept -> SIMD<T, Size> {
        return vec.template packet<Size>(index, count).conjugate();
    }

    template<Vector V>
    decltype(auto) Conjugate<V>::transpose(this auto&& self) noexcept {
        using Self = decltype(self);
        return propagate_rvalue_reference<Self, V>(self.vec).hermite();
    }

    template<Vector V>
    decltype(auto) Conjugate<V>::conjugate(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), V>(self.vec);
    }

    template<Vector V>
    decltype(auto) Conjugate<V>::hermite(this auto&& self) noexcept {
        using Self = decltype(self);
        return propagate_rvalue_reference<Self, V>(self.vec).transpose();
    }

    template<Vector V>
    decltype(auto) Conjugate<V>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<decltype(self)>(self).conjugate().values().conjugate();
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    __host__ __device__ consteval size_t Conjugate<V>::getSizeAtCompile() noexcept {
        return std::remove_cvref_t<V>::getSizeAtCompile();
    }
}

namespace Physica {
    template<Vector V>
    class Traits<Conjugate<V>> : public Traits<V> {
        static_assert(std::remove_cvref_t<V>::isComplex(), "[Error]: Unnecessary conjugate call on real vector");
    };
}

#ifdef PHYSICA_MKL
    #include "Conjugate_MKL.h"
#endif
