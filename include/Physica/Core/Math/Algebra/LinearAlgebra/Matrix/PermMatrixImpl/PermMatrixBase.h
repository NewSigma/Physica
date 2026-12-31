/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <concepts>
#include <utility>
#include "Physica/Core/Utils/Container/Array.h"

namespace Physica {
    class PermMatrixBase {
        using This = PermMatrixBase;
    protected:
        Array<size_t> indices;
    public:
        PermMatrixBase() = default;
        PermMatrixBase(size_t order);
        PermMatrixBase(Array<size_t> indices_);
        PermMatrixBase(const This&) = default;
        PermMatrixBase(This&&) noexcept = default;
        ~PermMatrixBase() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        [[nodiscard]] This inv() const noexcept;
        [[nodiscard]] This transpose() const noexcept;
        [[nodiscard]] int parity() const noexcept;
        template<std::integral I>
        [[nodiscard]] Array<I> toLAPACK() const;

        void swap_row(size_t row1, size_t row2);
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] auto&& getIndices(this auto&& self) noexcept { return std::forward<decltype(self)>(self).indices; }
        [[nodiscard]] size_t getOrder() const noexcept;
        /* Static members */
        template<std::integral I>
        [[nodiscard]] static This fromLAPACK(const Array<I>& ipiv);
    };

    template<std::integral I>
    auto PermMatrixBase::toLAPACK() const -> Array<I> {
        const size_t length = indices.getLength();
        return Array<I>::generate([perm = *this, length](size_t i) mutable -> I {
            for (size_t j = i; j < length; ++j) {
                if (perm.getIndices()[j] == i) {
                    perm.swap_row(i, j);
                    return j + 1;
                }
            }
            unreachable();
        }, length);
    }
    /**
     * LAPACK is 1-based and ours is 0-based: ipiv[i] - 1 == indices[i]
     */
    template<std::integral I>
    auto PermMatrixBase::fromLAPACK(const Array<I>& ipiv) -> This {
        This perm(ipiv.getLength());
        for (size_t i = 0; i < ipiv.getLength(); ++i)
            perm.swap_row(i, ipiv[i] - 1);
        return perm.inv();
    }
}
