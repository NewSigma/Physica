/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cassert>
#include <chrono>
#include "Physica/Logger/LoggerTimer.h"

using namespace Physica;

LoggerTimer::LoggerTimer() : startTime(std::chrono::system_clock::now()), startCycle(Cycler::now()) {}

auto LoggerTimer::toTime(uint64_t cycle) const -> WallTime {
    assert(cycle > startCycle);
    const auto delta = std::chrono::microseconds(Cycler::toMicroseconds(cycle - startCycle));
    const auto time = startTime + delta;
    const auto seconds = std::chrono::time_point_cast<std::chrono::seconds>(time);
    const auto microseconds = std::chrono::duration_cast<std::chrono::microseconds>(time - seconds).count();
    return {.seconds = std::chrono::system_clock::to_time_t(seconds), .microseconds = microseconds};
}
