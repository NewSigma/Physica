/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstddef>
#include "Physica/Core/Macro.h"

namespace Physica::SHMEM {
    [[nodiscard]] PHYSICA_API bool initialized() noexcept;

    [[nodiscard]] PHYSICA_API void* allocate(size_t bytes) noexcept;
    [[nodiscard]] PHYSICA_API void* allocate(size_t bytes, size_t alignment) noexcept;
    PHYSICA_API void deallocate(void* p) noexcept;
}
