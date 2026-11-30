/*
 * PCG Random Number Generation for C++
 *
 * Copyright 2014-2022 Melissa O'Neill <oneill@pcg-random.org>,
 *                     and the PCG Project contributors.
 *
 * SPDX-License-Identifier: (Apache-2.0 OR MIT)
 *
 * Licensed under the Apache License, Version 2.0 (provided in
 * LICENSES/Apache-2.0.txt and at http://www.apache.org/licenses/LICENSE-2.0)
 * or under the MIT license (provided in LICENSES/MIT.txt and at
 * http://opensource.org/licenses/MIT), at your option. This file may not
 * be copied, modified, or distributed except according to those terms.
 *
 * Distributed on an "AS IS" BASIS, WITHOUT WARRANTY OF ANY KIND, either
 * express or implied.  See your chosen license for details.
 *
 * For additional information about the PCG random number generation scheme,
 * visit http://www.pcg-random.org/.
 */

/*
 * Modified from the PCG Random Number Generation for C++ Library
 *
 * SPDX-FileCopyrightText: 2025 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstddef>
#include "Physica/Core/Utils/NoImpl.h"
#include "OutputFn.h"

namespace Physica::Internal {
    /*
     * Each PCG generator is available in four variants, based on how it applies
     * the additive constant for its underlying LCG; the variations are:
     *
     *     single stream   - all instances use the same fixed constant, thus
     *                       the RNG always somewhere in same sequence
     *     mcg             - adds zero, resulting in a single stream and reduced
     *                       period
     *     specific stream - the constant can be changed at any time, selecting
     *                       a different random sequence
     *     unique stream   - the constant is based on the memory address of the
     *                       object, thus every RNG has its own unique sequence
     *
     * This variation is provided though mixin classes which define a function
     * value called increment() that returns the necessary additive constant.
     */
    template<typename itype>
    class unique_stream {
    public:
        using state_type = itype;
        constexpr static bool can_specify_stream = false;
    protected:
        constexpr static bool is_mcg = false;
    public:
        /* Getters */
        constexpr itype stream() const noexcept { return increment() >> 1; }
        constexpr itype increment() const noexcept { return itype(reinterpret_cast<uintptr_t>(this) | 1); }
        constexpr static size_t streams_pow2() noexcept {
            return (sizeof(itype) < sizeof(size_t) ? sizeof(itype) : sizeof(size_t)) * 8 - 1U;
        }
    protected:
        constexpr unique_stream() = default;
    };

    template<typename itype>
    class no_stream {
    public:
        using state_type = itype;
        constexpr static bool can_specify_stream = false;
    protected:
        constexpr static bool is_mcg = true;
    public:
        constexpr static itype increment() noexcept { return 0; }
        constexpr static size_t streams_pow2() noexcept { return 0U; }
    protected:
        constexpr no_stream() = default;
    };

    template<typename itype>
    class oneseq_stream {
    public:
        using state_type = itype;
        constexpr static bool can_specify_stream = false;
    protected:
        constexpr static bool is_mcg = false;
    public:
        constexpr static itype stream() noexcept { return increment() >> 1; }
        constexpr static itype increment() noexcept { return OutputFn<uint8_t, itype, DXSM>::increment(); }
        constexpr static size_t streams_pow2() noexcept { return 0U; }
    protected:
        constexpr oneseq_stream() = default;
    };

    template<typename itype>
    class specific_stream {
    public:
        using state_type = itype;
        using stream_state = itype;
        constexpr static bool can_specify_stream = true;
    protected:
        constexpr static bool is_mcg = false;

        itype inc_ = OutputFn<uint8_t, itype, DXSM>::increment();
    public:
        /* Operations */
        itype stream() noexcept { return inc_ >> 1; }
        /* Getters */
        constexpr itype increment() const noexcept { return inc_; }
        constexpr static size_t streams_pow2() noexcept { return (sizeof(itype) * 8) - 1U; }
        /* Setters */
        void set_stream(itype specific_seq) noexcept { inc_ = (specific_seq << 1) | 1; }
    protected:
        specific_stream() = default;
        specific_stream(itype specific_seq) noexcept : inc_(itype(specific_seq << 1) | itype(1U)) {}
    };
}
