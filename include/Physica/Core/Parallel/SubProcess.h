/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <functional>
#include "Physica/Core/Parallel/Future/ProcessFuture.h"

namespace Physica {
    class PHYSICA_API SubProcess {
        using This = SubProcess;
    public:
        using handle_t = Handle<HandleType::PID>;
    private:
        std::function<void()> task;
        handle_t pid;
        int nice_incr;
    public:
        SubProcess();
        SubProcess(std::function<void()> task_, int nice_incr_);
        SubProcess(const This&) = delete;
        SubProcess(This&& process) noexcept = default;
        ~SubProcess() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        ProcessFuture execute();
        void swap(This& __restrict process) noexcept;
        /* Getters */
        [[nodiscard]] handle_t getPid() const noexcept { return pid; }
    };
}
