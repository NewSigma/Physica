/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <format>
#include <system_error>
#include "Physica/Core/Exception/SHMEMException.h"

using namespace Physica;

namespace {
    class Impl final : public std::error_category {
    public:
        Impl() = default;
        Impl(const Impl&) = delete;
        Impl(Impl&&) noexcept = delete;
        ~Impl() = default;
        /* Operators */
        Impl& operator=(const Impl&) = delete;
        Impl& operator=(Impl&&) noexcept = delete;
        /* Getters */
        [[nodiscard]] const char* name() const noexcept final { return "SHMEM"; }
        [[nodiscard]] std::string message(int code) const final { return std::format("error code: {}", code); }
    };
}

void Physica::check_shmem(int err) {
    constinit static const Impl instance;
    if (err != 0) [[unlikely]]
        throw std::system_error(err, instance);
}
