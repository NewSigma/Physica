/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cassert>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <utility>
#include <limits>
#include "Physica/Core/Macro.h"
#include "Physica/Core/Utils/Builtin.h"
#include "Physica/Core/Utils/BuiltinNewDelete.h"

namespace Physica {
    namespace Internal {
        [[nodiscard]] PHYSICA_API void* reallocate_mimalloc(void* p, size_t new_size, size_t old_size, size_t align) noexcept;
    }
    /**
     * Default allocator in Physica
     */
    template<class T, size_t Alignment = Dynamic>
    class HostAllocator {
        using This = HostAllocator<T, Alignment>;
    public:
        using value_type = T;
        constexpr static size_t Align = Alignment;
        constexpr static bool OverAlign = Alignment > alignof(std::max_align_t);
        constexpr static bool isPageLocked = false;
        template<class U>
        struct rebind {
            using other = HostAllocator<U, Alignment>;
        };
    public:
        HostAllocator() = default;
        HostAllocator(const This&) = default;
        HostAllocator(This&&) noexcept = default;
        ~HostAllocator() = default;
        /* Operators */
        This& operator=(const This&) noexcept = default;
        This& operator=(This&&) noexcept = default;
        [[nodiscard]] constexpr bool operator==(const This&) const noexcept { return true; }
        /* Operations */
        [[nodiscard, gnu::returns_nonnull]] constexpr static T* allocate(size_t n) noexcept;
        constexpr static void deallocate(T* p, size_t n) noexcept;
        [[nodiscard, gnu::returns_nonnull]] constexpr static T* reallocate(T* p, size_t new_size, size_t old_size) noexcept;
    };

    template<class T, size_t Alignment>
    constexpr T* HostAllocator<T, Alignment>::allocate(size_t n) noexcept {
        if consteval {
            return std::allocator<T>().allocate(n);
        }
        else {
            size_t size = ckd_mul(n, sizeof(T));
            void* p{};
            if constexpr (OverAlign)
                p = BuiltinNewDelete<>::operator new(size, std::align_val_t(Alignment));
            else
                p = BuiltinNewDelete<>::operator new(size);
            assert(p != nullptr); // null return value is rare in reality
            return static_cast<T*>(p);
        }
    }

    template<class T, size_t Alignment>
    constexpr void HostAllocator<T, Alignment>::deallocate(T* p, size_t n) noexcept {
        if consteval {
            if (p != nullptr)
                std::allocator<T>().deallocate(p, n);
        }
        else {
            if constexpr (OverAlign)
                BuiltinNewDelete<>::operator delete(p, std::align_val_t(Alignment));
            else
                BuiltinNewDelete<>::operator delete(p);
        }
    }

    template<class T, size_t Alignment>
    constexpr T* HostAllocator<T, Alignment>::reallocate(T* p, size_t new_size, size_t old_size) noexcept {
        if constexpr (HasMimalloc())
            return static_cast<T*>(Internal::reallocate_mimalloc(p, ckd_mul(new_size, sizeof(T)), old_size * sizeof(T), OverAlign ? Alignment : 0));
        else {
            assert(new_size > 0 && "[Error]: Reject bad pattern");
            assert(p != nullptr || old_size == 0); // According to [1], the behavior is well defined now
            T* new_p = allocate(new_size);
            if consteval {
                for (size_t i = 0; i < std::min(new_size, old_size); ++i)
                    std::construct_at(new_p + i, std::move(p[i]));
            }
            else {
                memcpy((void*)new_p, p, std::min(new_size, old_size) * sizeof(T)); // No need for ckd_mul; allocate() will handle it
            }
            deallocate(p, old_size);
            return new_p;
        }
    }
}
