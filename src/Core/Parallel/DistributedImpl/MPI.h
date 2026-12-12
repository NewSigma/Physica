/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

namespace Physica::MPI {
    void init();
    void finalize() noexcept;
    [[nodiscard]] int getNumRank() noexcept;
    [[nodiscard]] int getRank() noexcept;
}
