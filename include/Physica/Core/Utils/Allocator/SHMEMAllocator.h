/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstring>
#include "Physica/Core/Macro.h"
#include "Physica/Core/Parallel/DistributedImpl/SHMEM.h"
#include "Physica/Core/Utils/Builtin.h"

namespace Physica {
    template<class T, size_t Alignment = Dynamic>
    class SHMEMAllocator {
        using This = SHMEMAllocator<T, Alignment>;
        static_assert(HasSHMEM(), "[Error]: Cannot use SHMEMAllocator if SHMEM is not enabled");
    public:
        using value_type = T;
        constexpr static size_t Align = Alignment;
        constexpr static bool OverAlign = Alignment > alignof(std::max_align_t);
        constexpr static bool isPageLocked = false;
        template<class U>
        struct rebind {
            using other = SHMEMAllocator<U, Alignment>;
        };
    public:
        SHMEMAllocator() = default;
        SHMEMAllocator(const This&) = default;
        SHMEMAllocator(This&&) noexcept = default;
        ~SHMEMAllocator() = default;
        /* Operators */
        This& operator=(const This&) noexcept = default;
        This& operator=(This&&) noexcept = default;
        [[nodiscard]] constexpr bool operator==(const This&) const noexcept { return true; }
        /* Operations */
        [[nodiscard, gnu::returns_nonnull]] static T* allocate(size_t n) noexcept;
        static void deallocate(T* p, size_t n) noexcept;
        [[nodiscard, gnu::returns_nonnull]] static T* reallocate(T* p, size_t new_size, size_t old_size) noexcept;
    };

    template<class T, size_t Alignment>
    T* SHMEMAllocator<T, Alignment>::allocate(size_t n) noexcept {
        static_assert(Alignment == Dynamic || (std::has_single_bit(Alignment) && Alignment >= alignof(T)),
                      "[Error]: Requested alignment is weaker than the type requires");

        const size_t bytes = ckd_mul(n, sizeof(T));
        void* p{};
        if constexpr (OverAlign)
            p = SHMEM::allocate(bytes, Alignment);
        else
            p = SHMEM::allocate(bytes);
        assert(p != nullptr);
        if constexpr (OverAlign)
            return Physica::assume_aligned<Alignment, T>(static_cast<T*>(p));
        else
            return static_cast<T*>(p);
    }

    template<class T, size_t Alignment>
    void SHMEMAllocator<T, Alignment>::deallocate(T* p, size_t) noexcept {
        SHMEM::deallocate(p);
    }

    template<class T, size_t Alignment>
    T* SHMEMAllocator<T, Alignment>::reallocate(T* p, size_t new_size, size_t old_size) noexcept {
        assert(p != nullptr || old_size == 0);
        T* new_p = allocate(new_size);
        std::memcpy(static_cast<void*>(new_p), p, std::min(new_size, old_size) * sizeof(T));
        deallocate(p, old_size);
        return new_p;
    }
}
