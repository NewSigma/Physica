/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Parallel/DistributedImpl/SHMEM.h"

namespace Physica::SHMEM {
    void init();
    void finalize() noexcept;
    [[nodiscard]] int getPE() noexcept;
    [[nodiscard]] int getNumPE() noexcept;
}
