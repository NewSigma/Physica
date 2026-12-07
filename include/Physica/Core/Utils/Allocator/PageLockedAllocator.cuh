/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2025 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "HostAllocator.h"

namespace Physica {
    template<class T>
    class PageLockedAllocator {
        using This = PageLockedAllocator<T>;
    public:
        using value_type = T;
        using pointer = T*;
        using size_type = size_t;
        using difference_type = std::ptrdiff_t;
        using propagate_on_container_move_assignment = std::false_type;
        template<class U>
        using rebind_alloc = PageLockedAllocator<U>;

        constexpr static size_t Align = 256; // CUDA default
        constexpr static bool isPageLocked = true;
    public:
        PageLockedAllocator() noexcept = default;
        PageLockedAllocator(const This&) noexcept = default;
        PageLockedAllocator(This&&) noexcept = default;
        ~PageLockedAllocator() = default;
        /* Operators */
        This& operator=(const This&) noexcept = default;
        This& operator=(This&&) noexcept = default;
        [[nodiscard]] __host__ __device__ constexpr bool operator==(const This&) const noexcept { return true; }
        /* Operations */
        [[nodiscard, gnu::returns_nonnull]] static pointer allocate(size_t n);
        static void deallocate(pointer p, size_t n) noexcept;
        [[nodiscard, gnu::returns_nonnull]] T* reallocate(T* p, size_t new_size, size_t old_size);
    };

    template<class T>
    auto PageLockedAllocator<T>::allocate(size_t n) -> pointer {
        pointer p{};
        check(cudaMallocHost(&p, n * sizeof(value_type)));
        return p;
    }

    template<class T>
    void PageLockedAllocator<T>::deallocate(pointer p, [[maybe_unused]] size_t n) noexcept {
        if (p != nullptr)
            cudaFreeHost(p);
    }

    template<class T>
    T* PageLockedAllocator<T>::reallocate(T* p, size_t new_size, [[maybe_unused]] size_t old_size) {
        assert(new_size > 0 && "[Error]: Reject bad pattern");
        assert(p != nullptr || old_size == 0);
        T* new_p = allocate(new_size);
        memcpy((void*)new_p, p, std::min(new_size, old_size) * sizeof(T));
        deallocate(p, old_size);
        return new_p;
    }
}
