/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Parallel/ThreadPool.h"
#include <algorithm>
#include <iostream>
#include <queue>
#include <thread>
#include <utility>
#include <xmmintrin.h>
#include <pmmintrin.h>
#ifdef __linux__
    #include <sched.h>
#endif
#ifdef _MSC_VER
    #include <intrin.h>
#endif
#ifdef PHYSICA_MKL
    #include <mkl_vml.h>
#endif
#ifdef PHYSICA_HDF5
    #include <H5Epublic.h>
#endif

using namespace Physica;

namespace {
    void setThreadEnv() noexcept {
        _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
        _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
    #ifdef PHYSICA_MKL
        vmlSetMode(VML_HA | VML_FTZDAZ_CURRENT | VML_ERRMODE_NOERR);
    #endif
    }

    class GlobalEnv {
    public:
        GlobalEnv() noexcept {
            setThreadEnv();
        #ifdef PHYSICA_HDF5
            H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
        #endif
        }
    };

    [[maybe_unused]] const GlobalEnv init{};

    [[nodiscard]] int getNumProcessor() noexcept {
    #ifdef __linux__
        cpu_set_t set;
        CPU_ZERO(&set);
        if (sched_getaffinity(0, sizeof(set), &set) == 0)
            return std::max(1, CPU_COUNT(&set));
        return get_nprocs();
    #else
        DWORD_PTR processMask = 0;
        DWORD_PTR systemMask = 0;
        if (GetProcessAffinityMask(GetCurrentProcess(), &processMask, &systemMask))
            return std::max(1, int(std::popcount(processMask)));
        SYSTEM_INFO sinfo;
        GetSystemInfo(&sinfo);
        return int(sinfo.dwNumberOfProcessors);
    #endif
    }

    void check(int numThreads) noexcept {
        assert(numThreads > 0 && "[Error]: numThreads must be positive");
        const int numProcessor = getNumProcessor();
        if (numThreads > numProcessor) [[unlikely]] {
            std::cerr << "Threads over-subscribe";
            std::abort();
        }
    }
    /**
     * Generate a sequence of random seed (using the PCG-XSH-RS scheme)
     *
     * Reference:
     * [1] Eigen; https://eigen.tuxfamily.org
     * [2] https://www.pcg-random.org/
     */
    uint32_t toNextState(uint64_t& state) noexcept {
        const uint64_t current = state;
        state = current * 6364136223846793005ULL + 0xda3e39cb94b95bdbULL;
        return static_cast<uint32_t>((current ^ (current >> 22U)) >> (22U + (current >> 61U)));
    }

    auto& getThreadInfo() noexcept {
        thread_local static struct ThreadInfo {
            int id = ThreadPool::MainThreadID;
            uint64_t randState = std::hash<std::thread::id>()(std::this_thread::get_id());
        } info{};
        return info;
    }
}

class ThreadPool::ThreadQueue {
    using This = ThreadQueue;
public:
    std::thread thread;
private:
    std::queue<Handle> queue;
    std::mutex mutex;
public:
    ThreadQueue() = default;
    ThreadQueue(const This&) = delete;
    ThreadQueue(This&&) noexcept = delete;
    /* Operators */
    This& operator=(const This&) = delete;
    This& operator=(This&&) noexcept = delete;
    /* Operations */
    void push(Handle handle) noexcept;
    [[nodiscard]] Handle pop() noexcept;
};

void ThreadPool::ThreadQueue::push(Handle handle) noexcept {
    std::scoped_lock locker(mutex);
    queue.push(handle);
}

auto ThreadPool::ThreadQueue::pop() noexcept -> Handle {
    Handle handle = nullptr;
    std::scoped_lock locker(mutex);
    if (!queue.empty()) {
        handle = queue.front();
        queue.pop();
    }
    return handle;
}

void ThreadPool::ImplicitScheduler::await_suspend(Handle handle) noexcept {
    assert(handle != nullptr);
    assert(!handle.done());
    int schedule_to{};
    auto& pool = getInstance();
    if (isMainThread()) {
        static int MainThreadCounter = 0;
        schedule_to = MainThreadCounter;
        MainThreadCounter = (MainThreadCounter + 1) % pool.getNumThreads();
    }
    else
        schedule_to = getThreadInfo().id;
    pool.queues[schedule_to].push(handle);
}

void ThreadPool::ImplicitScheduler::on_wait(Handle) noexcept {
    if (auto handle = getInstance().steal()) {
        ThreadPool::getInstance().cond.notify_one();
        handle.resume();
    }
    else
        std::this_thread::yield();
}

auto ThreadPool::Scheduler::implicit() noexcept -> Base {
    return {};
}

void ThreadPool::Scheduler::await_suspend(Handle handle) noexcept {
    Base::await_suspend(handle);
    getInstance().notify_one();
}

int ThreadPool::numThreadRequired = Dynamic;

ThreadPool::ThreadPool(int numThreads) : queues(numThreads) {
    check(numThreads);
    spawnWorkers();
}

ThreadPool::~ThreadPool() {
    waitExit();
}

auto ThreadPool::operator co_await() noexcept -> Scheduler {
    return Scheduler{};
}

void ThreadPool::notify_one() noexcept {
    cond.notify_one();
}

void ThreadPool::notify_all() noexcept {
    cond.notify_all();
}

auto ThreadPool::steal() noexcept -> Handle {
    const auto random = toNextState(getThreadInfo().randState);
    const int numThreads = getNumThreads();
    for (int i = 0; i < numThreads; ++i) {
        Handle handle = queues[(random + i) % numThreads].pop();
        if (handle)
            return handle;
    }
    return nullptr;
}

void ThreadPool::waitExit() {
    {
        std::scoped_lock locker(poolMutex);
        exit = true;
    }
    cond.notify_all();

    for (auto& queue : queues) {
        auto& thread = queue.thread;
        if (thread.joinable())
            thread.join();
    }
}

void ThreadPool::resize(int numThreads) {
    if (numThreads == getNumThreads())
        return;
    check(numThreads);
    waitExit();

    exit = false;
    queues = Array<ThreadQueue>(numThreads);
    spawnWorkers();
}

auto ThreadPool::getInstance() noexcept -> This& {
    static ThreadPool pool([]() {
        int num = ThreadPool::numThreadRequired;
        if (std::cmp_equal(num , Dynamic))
            num = std::max(1, getNumProcessor() * 3 / 4);
        return num;
    }());
    return pool;
}

int ThreadPool::getThreadID() noexcept {
    return getThreadInfo().id;
}

void ThreadPool::spin() noexcept {
#ifdef _MSC_VER
    _mm_pause();
#else
    __builtin_ia32_pause();
#endif
}

void ThreadPool::spawnWorkers() {
    const int numThread = getNumThreads();
    for (int i = 0; i < numThread; ++i)
        queues[i].thread = std::thread(&ThreadPool::workerMainLoop, this, i);
}

void ThreadPool::workerMainLoop(int thread_id) noexcept {
    setThreadEnv();
    getThreadInfo().id = thread_id;
    auto& queue = queues[thread_id];
    while (true) {
        Handle handle = queue.pop();
        if (!handle)
            handle = steal();

        if (handle) {
            assert(!handle.done() && "Data race");
            cond.notify_one();
            handle.resume();
        }
        else {
            std::unique_lock locker(poolMutex);
            if (exit)
                return;
            cond.wait(locker);
        }
    }
}
