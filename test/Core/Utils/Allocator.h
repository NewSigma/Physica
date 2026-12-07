/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <concepts>
#include <cstddef>
#include <memory>
#include <tuple>

namespace Physica {
    template<class Alloc>
    concept Allocator = requires(Alloc alloc, std::size_t n) {
        { *alloc.allocate(n) } -> std::same_as<typename Alloc::value_type&>;
        { alloc.deallocate(alloc.allocate(n), n) };
    } && std::copy_constructible<Alloc> && std::equality_comparable<Alloc>;

    template<Allocator T>
    consteval void check_allocator() noexcept {
        std::ignore = std::allocator_traits<T>{};
    }
}
