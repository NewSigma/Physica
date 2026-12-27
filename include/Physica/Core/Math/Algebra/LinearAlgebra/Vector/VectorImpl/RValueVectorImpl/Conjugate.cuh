/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueVector.cuh"

namespace Physica {
    template<Vector V>
    class device_obj<Conjugate<V>> : public device_obj<RValueVector<Conjugate<V>>> {
        using host_obj = Conjugate<V>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueVector<host_obj>>;
        using Ref = add_device_obj<V>::type;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<V>>> vec;
    public:
        __host__ __device__ explicit device_obj(Ref vec_) : vec(asStruct(vec_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t index, instanceof_x<ThreadBlock> auto block) const;

        [[nodiscard]] __host__ __device__ decltype(auto) transpose(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) hermite(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept { return conjugate().getLength(); }
    };

    template<Vector V>
    __device__ auto device_obj<Conjugate<V>>::calc(size_t index, instanceof_x<ThreadBlock> auto block) const -> T {
        return conjugate().calc(index, block).conjugate();
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<Conjugate<V>>::transpose(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).conjugate().hermite();
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<Conjugate<V>>::conjugate(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.vec.getDerived());
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<Conjugate<V>>::hermite(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).conjugate().transpose();
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<Conjugate<V>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<decltype(self)>(self).conjugate().values().conjugate();
        else
            return std::forward<Self>(self);
    }
}

namespace Physica {
    template<Vector V>
    class Traits<device_obj<Conjugate<V>>> : public Traits<Conjugate<V>> {
        static_assert(!is_device_obj<V>::value);
    };
}

#ifdef PHYSICA_MKL
    #include "Conjugate_MKL.h"
#endif
