/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueTensor.cuh"
#include "Physica/Core/Utils/PlainStruct.h"

namespace Physica {
    template<Tensor X>
    class device_obj<Conjugate<X>> : public device_obj<RValueTensor<Conjugate<X>>> {
        using host_obj = Conjugate<X>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueTensor<host_obj>>;
        using Ref = add_device_obj_t<X>;
    public:
        using typename Base::IndexType;
    protected:
        using typename Base::T;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<X>>> tensor;
    public:
        __host__ __device__ explicit device_obj(Ref tensor_) : tensor(asStruct(tensor_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ decltype(auto) calc(const IndexType& index) const { return tensor.getDerived().calc(index).conjugate(); }

        [[nodiscard]] __host__ __device__ decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr IndexType getShape() const noexcept { return tensor.getDerived().getShape(); }
    };

    template<Tensor X>
    __host__ __device__ decltype(auto) device_obj<Conjugate<X>>::conjugate(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived());
    }

    template<Tensor X>
    __host__ __device__ decltype(auto) device_obj<Conjugate<X>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), Ref>(self.tensor.getDerived()).values().conjugate();
        else
            return std::forward<Self>(self);
    }
}

namespace Physica {
    template<Tensor X>
    class Traits<device_obj<Conjugate<X>>> : public Traits<Conjugate<X>> {
        static_assert(!is_device_obj<X>::value);
    };
}
