/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include "Physica/Core/Macro.h"

namespace Physica {
    /**
     * Improvements:
     * 1. Emit assertion to help debugging
     * 2. __host__ __device__ make it available in kernel functions
     */
    [[noreturn, gnu::always_inline]] __host__ __device__ inline void unreachable([[maybe_unused]] const char* msg = nullptr) noexcept {
        assert(false && "[Error]: Trigger unreachable");
    #ifdef __CUDA_ARCH__
        __builtin_unreachable();
    #else
        if constexpr (IsHost()) {
        #if defined(_MSC_VER) && !defined(__clang__)
            __assume(false);
        #else
            __builtin_unreachable();
        #endif
        }
    #endif
    }

    [[gnu::always_inline, gnu::nodebug]] __host__ __device__ inline void assume(bool predicate) noexcept {
        assert(predicate && "[Error]: Bad assumption");
        [[assume(predicate)]];
    }

    [[nodiscard]] __host__ __device__ constexpr bool isAligned(const void* ptr, size_t alignment) noexcept {
        assert(std::has_single_bit(alignment) && "[Error]: Alignment must be a power of two");
    #if __has_builtin(__builtin_is_aligned)
        return __builtin_is_aligned(ptr, alignment);
    #else
        return (std::bit_cast<std::uintptr_t>(ptr) & (alignment - 1)) == 0;
    #endif
    }
    /**
     * Improvements:
     * 1. std::assume_aligned provides no check even in debug builds, emit an assertion to help debugging
     * 2. __host__ __device__ make it available in kernel functions
     */
    template<size_t Alignment, class T>
    [[nodiscard]] __host__ __device__ constexpr T* assume_aligned(T* ptr) {
        assert(isAligned(ptr, Alignment) && "[Error]: wrong assumption");
        return std::assume_aligned<Alignment>(ptr);
    }
    /**
     * TODO: use std::ckd_mul once we bump to CXX26
     */
    [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline size_t ckd_mul(size_t a, size_t b) noexcept {
        size_t result{};
        [[maybe_unused]] bool overflow = false;
    #if __has_builtin(__builtin_mul_overflow)
        overflow = __builtin_mul_overflow(a, b, &result);
    #else
        overflow = a != 0 && b > std::numeric_limits<size_t>::max() / a;
        result = a * b;
    #endif
        assert(!overflow && "[Error]: Size arithmetic overflow");
        return result;
    }

    template<class T>
    void memswap(T* a, T* b) noexcept {
        // FIXME: static_assert trivially_relocatable once we bump to CXX26
        assert(a != b && "[Error]: Self swap is likely a bug");
        alignas(T) std::array<std::byte, sizeof(T)> buffer;
        memcpy(buffer.data(), (void*)a, buffer.size());
        memcpy((void*)a, (void*)b, buffer.size());
        memcpy((void*)b, buffer.data(), buffer.size());
    }

    template<class T>
    void memswap(T* a, T* b, size_t count) noexcept {
        assert(a != b && "[Error]: Self swap is likely a bug");
        constexpr size_t Stride = std::max<size_t>(1, HostDevAttr::LineSizeL1D / sizeof(T));
        constexpr size_t Size = Stride * sizeof(T);
        alignas(std::max_align_t) std::array<std::byte, Size> buffer;
        size_t i = 0;
        for (; i + Stride < count; i += Stride) {
            memcpy(buffer.data(), (void*)(a + i), Size);
            memcpy((void*)(a + i), (void*)(b + i), Size);
            memcpy((void*)(b + i), buffer.data(), Size);
        }
        for (; i < count; ++i)
            memswap(a + i, b + i);
    }
}
