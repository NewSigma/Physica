/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstdint>
#ifdef _MSC_VER
    #include <intrin.h>
    #include <immintrin.h>
    #include <xmmintrin.h>
#else
    #include <x86intrin.h>
#endif
#include "Physica/Core/Macro.h"
#include "Physica/Core/Utils/NoImpl.h"

namespace Physica {
    /**
     * This class provides static methods that read the fine-grain CPU
     * cycle counter and translate between cycle-level times and absolute
     * times.
     *
     * Warning:
     * It is rare that some operating system will not enable the users use rdstc instruction,
     * but they are likely to provide a interface for users to call.
     *
     * Questions:
     * 1.According to [1], we can force a program run in kernel to avoid interrupts, may be we can use of it?
     * 2.According to [1], we can make use of asm CPUID to get a preciser result.
     *
     * Reference:
     * [1] PAOLONI, G. How to benchmark code execution times on intel ia-32 and ia-64 instruction set
     * architectures. Intel Corporation, September 123 (2010).
     * [2] NanoLog; https://github.com/PlatformLab/NanoLog
     */
    class PHYSICA_API Cycler {
    public:
        /* Static Members */
        [[nodiscard, gnu::always_inline]] inline static uint64_t now() noexcept;
        [[nodiscard, gnu::always_inline]] inline static uint64_t tic() noexcept;
        [[nodiscard, gnu::always_inline]] inline static uint64_t toc() noexcept;

        [[nodiscard]] static double getCyclesPerSec() noexcept;

        [[nodiscard]] static uint64_t toNanoseconds(uint64_t cycles, double cyclesPerSec = getCyclesPerSec()) noexcept;
        [[nodiscard]] static uint64_t toMicroseconds(uint64_t cycles, double cyclesPerSec = getCyclesPerSec()) noexcept;
        [[nodiscard]] static uint64_t toMillisecond(uint64_t cycles, double cyclesPerSec = getCyclesPerSec()) noexcept;
        [[nodiscard]] static double toSeconds(uint64_t cycles, double cyclesPerSec = getCyclesPerSec()) noexcept;
        [[nodiscard]] static uint64_t fromNanoseconds(uint64_t ns, double cyclesPerSec = getCyclesPerSec()) noexcept;
        [[nodiscard]] static uint64_t fromSeconds(double seconds, double cyclesPerSec = getCyclesPerSec()) noexcept;
    private:
        Cycler() = default;
    };
    /**
     * Return the current value of the fine-grain CPU cycle counter
     *
     * Because of out of order execution, the result may be less  or more than several cycles.
     * Use tic() and toc() to avoid this problem.
     */
    inline uint64_t Cycler::now() noexcept {
        return __rdtsc();
    }
    /**
     * Start the timing, the instructions
     * before this function is all executed, Use this function and toc() in pair.
     *
     * This function is slower than now().
     */
    inline uint64_t Cycler::tic() noexcept {
        if constexpr (IsMSVC()) {
            _mm_lfence();
            return __rdtsc();
        }
        else {
        #ifdef __GNUC__
            uint32_t lo{};
            uint32_t hi{};
            __asm__ __volatile__ (
                    "cpuid\n\t"
                    "rdtsc\n\t"
                    : "=a" (lo), "=d" (hi)
                    :: "ebx", "ecx"
            );
            return ((static_cast<uint64_t>(hi) << 32U) | lo);
        #else
            noImpl();
        #endif
        }
    }
    /**
     * End the timing, the instructions
     * before this function is all executed, Use this function and tic() in pair.
     *
     * This function is slower than now().
     */
    inline uint64_t Cycler::toc() noexcept {
        if constexpr (IsMSVC()) {
            unsigned int aux{};
            const uint64_t cycles = __rdtscp(&aux);
            _mm_lfence();
            return cycles;
        }
        else {
        #ifdef __GNUC__
            uint32_t lo{};
            uint32_t hi{};
            __asm__ __volatile__ (
                    "rdtscp\n\t"
                    : "=a" (lo), "=d" (hi)
            );
            __asm__ __volatile__ (
                    "cpuid\n\t"
                    ::: "eax", "ebx", "ecx", "edx"
            );
            return ((static_cast<uint64_t>(hi) << 32U) | lo);
        #else
            noImpl();
        #endif
        }
    }
}
