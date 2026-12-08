/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <chrono>
#include <cstdint>
#include <ctime>
#include "Physica/Core/Utils/Cycler.h"

namespace Physica {
    /**
     * This class handle conversion between cycle at initialize and Unix time.
     */
    class PHYSICA_API LoggerTimer {
        using This = LoggerTimer;
    public:
        struct WallTime {
            std::time_t seconds;
            int64_t microseconds;
        };
    private:
        std::chrono::system_clock::time_point startTime;
        uint64_t startCycle;
    public:
        LoggerTimer();
        LoggerTimer(const This&) = default;
        LoggerTimer(This&&) noexcept = default;
        ~LoggerTimer() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        [[nodiscard]] WallTime now() const { return toTime(Cycler::now()); }
        [[nodiscard]] WallTime toTime(uint64_t cycle) const;
        /* Getters */
        [[nodiscard]] std::chrono::system_clock::time_point getStartTime() const noexcept { return startTime; }
        [[nodiscard]] uint64_t getStartCycle() const noexcept { return startCycle; }
    };
}
