/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueMatrix.h"

namespace Physica {
    template<Matrix M>
    class Flatten<M> : public RValueVector<Flatten<M>> {
        using This = Flatten;
        using Base = RValueVector<Flatten<M>>;

        decay_rvalue_t<M> mat;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        Flatten(M&& mat_) : mat(std::forward<M>(mat_)) {}
        Flatten(const This&) = default;
        Flatten(This&&) noexcept = default;
        ~Flatten() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Vector auto&& v) const noexcept;
        template<ExecutePolicy P = Sequential>
        void assign_add(Vector auto&& v) const noexcept;

        [[nodiscard]] decltype(auto) calc(size_t index) const;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) grads(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getLength() const noexcept { return mat.getSize(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept;
    };

    template<Matrix M>
    template<ExecutePolicy P>
    void Flatten<M>::assign(Vector auto&& v) const noexcept {
        if constexpr (v.isCompact())
            mat.template assign<P>(v.reshape_like(mat));
        else
            Base::template assign<P>(v);
    }

    template<Matrix M>
    template<ExecutePolicy P>
    void Flatten<M>::assign_add(Vector auto&& v) const noexcept {
        if constexpr (v.isCompact())
            mat.template assign_add<P>(v.reshape_like(mat));
        else
            Base::template assign_add<P>(v);
    }

    template<Matrix M>
    decltype(auto) Flatten<M>::calc(size_t index) const {
        const size_t major = index / mat.getMaxMinor();
        const size_t minor = index % mat.getMaxMinor();
        const size_t row = mat.rowFromMajorMinor(major, minor);
        const size_t col = mat.colFromMajorMinor(major, minor);
        return mat.calc(row, col);
    }

    template<Matrix M>
    decltype(auto) Flatten<M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), M>(self.mat).values().flatten();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    decltype(auto) Flatten<M>::grads(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), M>(self.mat).grads().flatten();
    }

    template<Matrix M>
    __host__ __device__ consteval size_t Flatten<M>::getSizeAtCompile() noexcept {
        return std::remove_reference_t<M>::getSizeAtCompile();
    }
}

namespace Physica {
    template<Matrix M>
    class Traits<Flatten<M>> {
    public:
        using ScalarType = std::remove_reference_t<M>::ScalarType;
    };
}
