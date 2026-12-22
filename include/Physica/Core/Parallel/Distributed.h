/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Macro.h"

namespace Physica {
    /**
     * Global resource for MPI and SHMEM
     */
    class PHYSICA_API Distributed final {
    public:
        Distributed(const Distributed&) = delete;
        Distributed(Distributed&&) noexcept = delete;
        ~Distributed();
        /* Operators */
        Distributed& operator=(const Distributed&) = delete;
        Distributed& operator=(Distributed&&) noexcept = delete;
        /* Static members */
        [[nodiscard]] static Distributed& getInstance() noexcept;
        [[nodiscard]] static int getNumRank() noexcept;
        [[nodiscard]] static int getRank() noexcept;
    private:
        Distributed() noexcept;
    };
}
