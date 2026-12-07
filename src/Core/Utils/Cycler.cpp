/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cassert>
#include <chrono>
#include <cmath>
#include "Physica/Core/Utils/Cycler.h"

using namespace Physica;

namespace {
    /**
     * There is one tricky aspect, which is that we could get interrupted
     * between reading the clock and the cycle counter, in which case we
     * won't have corresponding readings. To handle this (unlikely) case,
     * compute the overall result repeatedly, and wait until we get two
     * successive calculations that are within 0.001% of each other (or in
     * other words, a drift of up to 10µs per second).
     *
     * Reference:
     * [1] NanoLog; https://github.com/PlatformLab/NanoLog
     */
    double makeCyclesPerSec() noexcept {
        using Clock = std::chrono::steady_clock;
        double oldCycles = 0;
        double result = 0;
        while (true) {
            oldCycles = result;
            const auto startTime = Clock::now();
            const uint64_t startCycles = Cycler::now();
            while (true) {
                const auto stopTime = Clock::now();
                const uint64_t stopCycles = Cycler::now();
                const auto micros = std::chrono::duration_cast<std::chrono::microseconds>(stopTime - startTime).count();
                if (micros > 10000) {
                    result = static_cast<double>(stopCycles - startCycles);
                    result = 1E6 * result / static_cast<double>(micros);
                    break;
                }
            }
            const double delta = result / 100000.0;
            if (((result - delta) < oldCycles) && (oldCycles < (result + delta)))
                break;
        }
        return result;
    }
}

double Cycler::getCyclesPerSec() noexcept {
    static const double localCyclesPerSec = makeCyclesPerSec();
    return localCyclesPerSec;
}

uint64_t Cycler::toNanoseconds(uint64_t cycles, double cyclesPerSec) noexcept {
    assert(cyclesPerSec > 0);
    if (cyclesPerSec == 0)
        cyclesPerSec = getCyclesPerSec();
    return std::llround(1e09 * static_cast<double>(cycles) / cyclesPerSec);
}

uint64_t Cycler::toMicroseconds(uint64_t cycles, double cyclesPerSec) noexcept {
    assert(cyclesPerSec > 0);
    return toNanoseconds(cycles, cyclesPerSec) / 1000;
}

uint64_t Cycler::toMillisecond(uint64_t cycles, double cyclesPerSec) noexcept {
    assert(cyclesPerSec > 0);
    return toNanoseconds(cycles, cyclesPerSec) / 1000000;
}

double Cycler::toSeconds(uint64_t cycles, double cyclesPerSec) noexcept {
    assert(cyclesPerSec > 0);
    if (cyclesPerSec == 0)
        cyclesPerSec = getCyclesPerSec();
    return static_cast<double>(cycles) / cyclesPerSec;
}

uint64_t Cycler::fromNanoseconds(uint64_t ns, double cyclesPerSec) noexcept {
    assert(cyclesPerSec > 0);
    if (cyclesPerSec == 0)
        cyclesPerSec = getCyclesPerSec();
    return std::llround(static_cast<double>(ns) * cyclesPerSec / 1e09);
}

uint64_t Cycler::fromSeconds(double seconds, double cyclesPerSec) noexcept {
    assert(cyclesPerSec > 0);
    if (cyclesPerSec == 0)
        cyclesPerSec = getCyclesPerSec();
    return std::llround(seconds * cyclesPerSec);
}
