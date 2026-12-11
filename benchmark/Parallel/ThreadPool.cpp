/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <chrono>
#include <cstdint>
#include <thread>
#include "Physica/Core/Parallel/Algorithm/Thread.h"
#include "Utils/Timer.h"
#include "Benchmark.h"

using namespace Physica;

namespace {
    enum class Mode : int8_t {
        Throughput,
        Latency,
    };

    constexpr auto Delta = std::chrono::milliseconds(1);

    template<Mode M>
    void bench_schedule(benchmark::State& state) {
        std::ignore = ThreadPool::getInstance();

        HostTimer timer;
        for (auto _ : state) {
            timer.tic();
            PHYSICA_BENCH(auto task = schedule<Thread>([]() noexcept {
                if constexpr (M == Mode::Throughput)
                    std::this_thread::sleep_for(Delta);
                else
                    benchmark::ClobberMemory();
            }));
            if constexpr (M == Mode::Latency) {
                state.SetIterationTime(timer.toc());
                task.wait();
            }
            else {
                task.wait();
                state.SetIterationTime(timer.toc());
            }
        }
        if constexpr (M == Mode::Throughput)
            state.SetItemsProcessed(state.iterations());
    }

    template<Mode M>
    void bench_parallel_for1(benchmark::State& state) {
        auto& pool = ThreadPool::getInstance();
        const size_t numLoop = pool.getNumThreads();

        HostTimer timer;
        for (auto _ : state) {
            timer.tic();
            PHYSICA_BENCH(auto task = parallel_for<Thread>([](size_t) noexcept {
                if constexpr (M == Mode::Throughput)
                    std::this_thread::sleep_for(Delta);
                else
                    benchmark::ClobberMemory();
            }, numLoop));
            if constexpr (M == Mode::Latency) {
                state.SetIterationTime(timer.toc());
                task.wait();
            }
            else {
                task.wait();
                state.SetIterationTime(timer.toc());
            }
        }
        if constexpr (M == Mode::Throughput)
            state.SetItemsProcessed(state.iterations() * static_cast<int64_t>(numLoop));
    }

    template<Mode M>
    void bench_parallel_for2(benchmark::State& state) {
        auto& pool = ThreadPool::getInstance();
        constexpr size_t numLoop = 1024;

        HostTimer timer;
        for (auto _ : state) {
            timer.tic();
            PHYSICA_BENCH(auto task = parallel_for<Thread>([](size_t) noexcept {
                if constexpr (M == Mode::Throughput)
                    std::this_thread::sleep_for(Delta);
                else
                    benchmark::ClobberMemory();
            }, numLoop, pool.getNumThreads()));
            if constexpr (M == Mode::Latency) {
                state.SetIterationTime(timer.toc());
                task.wait();
            }
            else {
                task.wait();
                state.SetIterationTime(timer.toc());
            }
        }
        if constexpr (M == Mode::Throughput)
            state.SetItemsProcessed(state.iterations() * static_cast<int64_t>(numLoop));
    }
}

BENCHMARK_TEMPLATE(bench_schedule, Mode::Latency)
    ->Name("Thread schecule latency")
    ->UseManualTime();
BENCHMARK_TEMPLATE(bench_schedule, Mode::Throughput)
    ->Name("Thread schecule throughput")
    ->UseManualTime();

BENCHMARK_TEMPLATE(bench_parallel_for1, Mode::Latency)
    ->Name("Thread parallel_for 1 latency")
    ->UseManualTime();
BENCHMARK_TEMPLATE(bench_parallel_for1, Mode::Throughput)
    ->Name("Thread parallel_for 1 throughput")
    ->UseManualTime();

BENCHMARK_TEMPLATE(bench_parallel_for2, Mode::Latency)
    ->Name("Thread parallel_for 2 latency")
    ->UseManualTime();
BENCHMARK_TEMPLATE(bench_parallel_for2, Mode::Throughput)
    ->Name("Thread parallel_for 2 throughput")
    ->UseManualTime();
