/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstddef>
#include <new>

namespace Physica {
    /**
     * Customize operator new/delete for types whose allocation is performance-critical, such as coroutine frames.
     *
     * The combination of __builtin_operator_new/delete with -fassume-sane-operator-new assumes that the return value of operator new is noalias,
     * which is important because the pointer does not alias with the handles of other coroutines.
     *
     * This pattern arises in nested coroutines, and the key point is that the combination can facilitate the HALO optimization.
     *
     * Note: Inlining causes the builtin semantics to be lost. Since we consider HALO to be more worthwhile than a function call,
     * we add noinline to the global operator new/delete replacements.
     */
    struct BuiltinNewDelete {
        [[nodiscard, gnu::always_inline]] static void* operator new(size_t size) noexcept;
        [[gnu::always_inline]] static void operator delete(void* p) noexcept;
        [[nodiscard, gnu::always_inline]] static void* operator new(size_t size, std::align_val_t align) noexcept;
        [[gnu::always_inline]] static void operator delete(void* p, std::align_val_t align) noexcept;
    };

    [[nodiscard, gnu::always_inline]] inline void* BuiltinNewDelete::operator new(size_t size) noexcept {
    #if __has_builtin(__builtin_operator_new)
        return __builtin_operator_new(size, std::nothrow);
    #else
        return ::operator new(size, std::nothrow);
    #endif
    }

    [[gnu::always_inline]] inline void BuiltinNewDelete::operator delete(void* p) noexcept {
    #if __has_builtin(__builtin_operator_delete)
        __builtin_operator_delete(p);
    #else
        ::operator delete(p);
    #endif
    }

    [[nodiscard, gnu::always_inline]] inline void* BuiltinNewDelete::operator new(size_t size, std::align_val_t align) noexcept {
    #if __has_builtin(__builtin_operator_new)
        return __builtin_operator_new(size, align, std::nothrow);
    #else
        return ::operator new(size, align, std::nothrow);
    #endif
    }

    [[gnu::always_inline]] inline void BuiltinNewDelete::operator delete(void* p, std::align_val_t align) noexcept {
    #if __has_builtin(__builtin_operator_delete)
        __builtin_operator_delete(p, align);
    #else
        ::operator delete(p, align);
    #endif
    }
}
