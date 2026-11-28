/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/LValueVector.h"

namespace Physica {
    template<class V, int GradOrder> requires(std::remove_cvref_t<V>::isLValueVector())
    class GradVector<V, GradOrder> : public LValueVector<GradVector<V, GradOrder>> {
        using This = GradVector<V, GradOrder>;
        using Base = LValueVector<This>;
        static_assert(std::remove_cvref_t<V>::isDiffable(), "[Error]: Redundant GradVector");
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        decay_rvalue_t<V> v;
    public:
        explicit GradVector(V&& v_) : v(std::forward<V>(v_)) {}
        GradVector(const This&) = default;
        GradVector(This&&) noexcept = default;
        ~GradVector() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        using Base::operator=;
        /* Operations */
        using Base::resize;
        void resize([[maybe_unused]] size_t length) { assert(length == getLength()); }
        /* Getters */
        [[nodiscard]] auto data_ptr(this auto&& self, size_t index) noexcept;
        [[nodiscard]] constexpr size_t getLength() const noexcept { return v.getLength(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept { return std::remove_cvref_t<V>::getSizeAtCompile(); }
    };

    template<class V, int GradOrder> requires(std::remove_cvref_t<V>::isLValueVector())
    auto GradVector<V, GradOrder>::data_ptr(this auto&& self, size_t index) noexcept {
        assert(index < self.getLength() && "[Error]: Index out of range");
        return self.v[index].template grad_ptr<GradOrder>();
    }
}
