/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Macro.h"
#include "Physica/Core/Utils/Handle.h"

namespace Physica {
    class PHYSICA_API ProcessFuture {
        using This = ProcessFuture;
    public:
        using handle_t = Handle<HandleType::PID>;
    private:
        handle_t pid;
        int error;
        bool finished;
        bool isValid;
    public:
        ProcessFuture();
        ProcessFuture(handle_t pid_);
        ProcessFuture(const This&) = default;
        ProcessFuture(This&&) noexcept = default;
        ~ProcessFuture() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        [[nodiscard]] int wait();
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] handle_t getPID() const noexcept { return pid; }
        [[nodiscard]] bool valid() const noexcept { return isValid; }
    };
}
