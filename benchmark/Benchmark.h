/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <array>
#include <concepts>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <benchmark/benchmark.h>
#include "Utils/Timer.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Utils/Builtin.h"
#include "Physica/Core/Utils/Empty.h"
#include "Physica/Core/Utils/MetaProgramming.h"

namespace Physica {
    size_t makeVectorSize(int64_t level, size_t sizeElem) noexcept;
    size_t makeMatrixSize(int64_t level, size_t sizeElem) noexcept;

    namespace Internal {
        template<class F>
        struct BackendEntry {
            using This = BackendEntry;
            F fn;
            std::string_view name;

            BackendEntry(F fn_, std::string_view name_) : fn(std::move(fn_)), name(name_) {}
            BackendEntry(const BackendEntry&) = default;
            BackendEntry(BackendEntry&&) noexcept = default;
            /* Operators */
            This& operator=(const This&) = delete;
            This& operator=(This&&) noexcept = delete;
        };

        constexpr auto toTuple(auto&& entry) {
            using Entry = std::remove_cvref_t<decltype(entry)>;
            if constexpr (instanceof<Entry, BackendEntry>)
                return std::make_tuple(std::forward<decltype(entry)>(entry));
            else
                return std::tuple<>{};
        }

        template<class Timer, size_t I = 0>
        [[nodiscard]] double time_at(size_t index, Timer& timer, const instanceof<std::tuple> auto& fns) {
            if constexpr (I == std::tuple_size_v<std::remove_cvref_t<decltype(fns)>>)
                unreachable("Backend index is out of range");
            else {
                switch (index) {
                case I:
                    timer.tic();
                    if constexpr (std::same_as<Timer, HostTimer>) {
                        benchmark::DoNotOptimize(std::get<I>(fns).fn());
                        benchmark::ClobberMemory();
                    }
                    else {
                        std::get<I>(fns).fn();
                    }
                    return timer.toc() * 1E9;
                default:
                    return time_at<Timer, I + 1>(index, timer, fns);
                }
            }
        }
    }

    template<bool Enabled = true>
    constexpr auto backend(std::invocable auto fn, std::string_view name) {
        if constexpr (Enabled)
            return Internal::BackendEntry<decltype(fn)>{fn, name};
        else
            return Empty{};
    }

    void rotate_backends(benchmark::State& state, Either<HostTimer, DeviceTimer> auto&& timer, auto&&... entries) {
        const auto fns = std::tuple_cat(Internal::toTuple(std::forward<decltype(entries)>(entries))...);
        using Tuple = std::remove_cvref_t<decltype(fns)>;
        constexpr size_t NumBackends = std::tuple_size_v<Tuple>;
        static_assert(2 <= NumBackends, "[Error]: rotate_backends needs at least two backends");
        DenseVector<float64, NumBackends> sums{};
        size_t rotation = 0;
        for (auto _ : state) {
            DenseVector<float64, NumBackends> ns{};
            for (size_t i = 0; i < NumBackends; ++i) {
                size_t index = (rotation + i) % NumBackends;
                ns[index] = Internal::time_at(index, timer, fns);
            }

            for (auto&& [sum, elem] : zip(sums, ns))
                sum += elem;
            rotation = (rotation + 1) % NumBackends;

            state.SetIterationTime(ns.sum().toMachine() * 1E-9);
        }

        const auto names = [&fns]<size_t... I>(std::index_sequence<I...>) {
            return std::array<std::string_view, NumBackends>{std::get<I>(fns).name...};
        }(std::make_index_sequence<NumBackends>{});

        const double inv = 1.0 / double(state.iterations());
        for (size_t j = 0; j < NumBackends; ++j) {
            constexpr size_t ReferenceIdx = 0;
            const std::string name(names[j]);
            state.counters[name + "_ns"] = benchmark::Counter((sums[j] * inv).toMachine());
            if (j != ReferenceIdx)
                state.counters[name + "_speedup"] = benchmark::Counter((sums[ReferenceIdx] / sums[j]).toMachine());
        }
    }
}

// Prevent the callee of interest from being inlined, facilitating subsequent analysis at the LLVM IR level.
#ifdef PHYSICA_EmitLLVM
    #define PHYSICA_BENCH(x) [[clang::noinline]] x
#else
    #define PHYSICA_BENCH(x) x
#endif
