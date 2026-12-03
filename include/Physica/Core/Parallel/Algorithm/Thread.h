/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <algorithm>
#include <utility>
#include "Physica/Core/Parallel/Parallel.h"
#include "Physica/Core/Parallel/Task/Task.h"
#include "Physica/Core/Parallel/Task/When.h"
#include "Physica/Core/Parallel/ThreadPool.h"

namespace Physica {
    template<ExecutePolicy P>
    [[nodiscard]] Task schedule(std::invocable<> auto fn) requires(P == Thread) {
        co_await ThreadPool::getInstance();
        fn();
    }

    template<ExecutePolicy P>
    [[nodiscard]] Task parallel_for(std::invocable<size_t> auto fn, size_t num_loop, size_t part) noexcept requires(P == Thread) {
        if (part == 0 || part > num_loop)
            part = std::min<size_t>(ThreadPool::getInstance().getNumThreads(), num_loop);
        assume(part > 0);

        const size_t maxLoopPerCore = (num_loop + part - 1) / part;
        auto tasks = Array<Task>::generate([fn, num_loop, maxLoopPerCore](int i) noexcept {
            using Range = std::pair<size_t, size_t>;
            const size_t from = i * maxLoopPerCore;
            const size_t to = std::min(from + maxLoopPerCore, num_loop);
            return [](auto fn, Range range) static noexcept -> Task {
                co_await toAwaiter(ThreadPool::getInstance()).implicit();
                for (size_t loop = range.first; loop < range.second; ++loop)
                    fn(loop);
            }(fn, std::make_pair(from, to));
        }, part);
        ThreadPool::getInstance().notify_one();
        co_await when_all(tasks);
    }

    template<ExecutePolicy P>
    [[nodiscard]] Task parallel_for(std::invocable<size_t> auto fn, size_t num_loop) noexcept requires(P == Thread) {
        return parallel_for<P>(std::move(fn), num_loop, 0);
    }
}
