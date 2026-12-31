/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "State/SpinState.h"
#include "ReprBasis.h"

namespace Physica {
    template<int Dim, int NumSite>
    class SpinRepr : public ReprBasis<SpinRepr<Dim, NumSite>> {
        using This = SpinRepr<Dim, NumSite>;
        using Base = ReprBasis<This>;
    public:
        using typename Base::StateType;
    public:
        SpinRepr() = default;
        SpinRepr(const This&) = default;
        SpinRepr(This&&) noexcept = default;
        ~SpinRepr() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        [[nodiscard]] StateType operator[](size_t index) const noexcept;
        [[nodiscard]] size_t operator[](StateType state) const noexcept;
        /* Operations */
        void swap([[maybe_unused]] This& __restrict obj) noexcept {}
        /* Getters */
        [[nodiscard]] constexpr static int getNumSpin() noexcept { return NumSite; }
        [[nodiscard]] constexpr static size_t getNumState() noexcept { return 1UZ << NumSite; }
    };

    template<int Dim, int NumSite>
    auto SpinRepr<Dim, NumSite>::operator[](size_t index) const noexcept -> StateType {
        assert(index < getNumState() && "[Error]: Index out of range");
        return StateType(index);
    }

    template<int Dim, int NumSite>
    size_t SpinRepr<Dim, NumSite>::operator[](StateType state) const noexcept {
        assert(state.getOccupyBits() < getNumState() && "[Error]: Index out of range");
        return state.getOccupyBits();
    }
}

namespace Physica {
    template<int Dim_, int NumSite>
    class Traits<SpinRepr<Dim_, NumSite>> {
    public:
        using StateType = SpinState<Dim_, NumSite>;
        constexpr static int Dim = Dim_;
        constexpr static bool IsTransInvariant = false;
    };
}
