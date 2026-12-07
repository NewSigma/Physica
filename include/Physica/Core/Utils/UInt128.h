/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#if !defined(__SIZEOF_INT128__) && defined(_MSC_VER)
    #include <__msvc_int128.hpp>
#endif

namespace Physica {
#ifdef __SIZEOF_INT128__
    using uint128_t = __uint128_t;
#elifdef _MSC_VER
    using uint128_t = std::_Unsigned128;
#else
    #error "[Error]: uint128_t unavailable"
#endif
}
