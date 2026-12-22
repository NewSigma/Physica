/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include "Physica/Core/Macro.h"
#include "Physica/Core/Utils/Handle.h"

namespace Physica {
    class PHYSICA_API FFTW {
        using This = FFTW;
    public:
        using Plan = Handle<HandleType::FFTW_Plan>;
        enum Flag : int8_t {
            Measure,
            Estimate,
            Patient,
            Exhaustive,
        };
    private:
        Plan forwardPlan;
        Plan backwardPlan;
        Flag flag = Measure;
        bool isComplex = false;
        bool isSinglePrec = false;
    public:
        FFTW() noexcept = default;
        FFTW(std::span<const size_t> rSpaceSize, void* buffer, bool isComplex_, Flag flag_, bool isSinglePrec_) noexcept;
        FFTW(const This&) = delete;
        FFTW(This&& obj) noexcept;
        ~FFTW() noexcept;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&& obj) noexcept;
        /* Operations */
        void forward(void* buffer) const noexcept;
        void backward(void* buffer) const noexcept;
        void swap(This& obj) noexcept;
        /* Getters */
        [[nodiscard]] Plan getForwardPlan() const noexcept { return forwardPlan; }
        [[nodiscard]] Plan getBackwardPlan() const noexcept { return backwardPlan; }
        [[nodiscard]] Flag getFlag() const noexcept { return flag; }
        [[nodiscard]] bool empty() const noexcept;
        /* Static members */
        [[nodiscard]] static void* allocate(size_t size) noexcept;
        static void destroy(void* p) noexcept;
    private:
        void initializePlan(std::span<const int> rSpaceSize, void* buffer, bool isComplex_) noexcept;
    };
}
