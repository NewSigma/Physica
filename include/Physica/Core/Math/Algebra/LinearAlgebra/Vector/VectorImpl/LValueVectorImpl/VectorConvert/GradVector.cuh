/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/LValueVector.cuh"

namespace Physica {
    template<class V, int GradOrder> requires(std::remove_cvref_t<V>::isLValueVector())
    class device_obj<GradVector<V, GradOrder>> : public device_obj<LValueVector<GradVector<V, GradOrder>>> {
        using host_obj = GradVector<V, GradOrder>;
        using This = device_obj<host_obj>;
        using Base = device_obj<LValueVector<host_obj>>;
        using Ref = add_device_obj_t<V>;
    protected:
        using typename Base::T;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<V>>> v;
    public:
        __host__ __device__ explicit device_obj(Ref v_) : v(asStruct(v_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        using Base::operator=;
        /* Operations */
        using Base::resize;
        void resize([[maybe_unused]] size_t length) { assert(length == getLength()); }
        /* Getters */
        [[nodiscard]] __host__ __device__ auto data_ptr(this auto&& self, size_t index) noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept { return v.getDerived().getLength(); }
    };

    template<class V, int GradOrder> requires(std::remove_cvref_t<V>::isLValueVector())
    __host__ __device__ auto device_obj<GradVector<V, GradOrder>>::data_ptr(this auto&& self, size_t index) noexcept {
        assert(index < self.getLength() && "[Error]: Index out of range");
        return self.v.getDerived()[index].template grad_ptr<GradOrder>();
    }
}
