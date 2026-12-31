/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstddef>
#include <span>
#include "Physica/Core/Utils/Container/SymmArray.h"

namespace Physica {
    /**
     * \class MatrixChainAnalyser solves the cheapest parenthesization of a matrix chain.
     *
     * Reference:
     * [1] Thomas H. Cormen, Charles E. Leiserson, Ronald L. Rivest, Clifford Stein. 算法导论(第三版)[M]. 北京: 机械工业出版社, 2013:210-215
     */
    class MatrixChainAnalyser {
        using This = MatrixChainAnalyser;

        SymmArray<size_t> price;
        SymmArray<size_t> point;
    public:
        explicit MatrixChainAnalyser(std::span<const size_t> dims);
        MatrixChainAnalyser(const This&) = default;
        MatrixChainAnalyser(This&&) noexcept = default;
        ~MatrixChainAnalyser() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] size_t getLength() const noexcept { return price.getOrder(); }
        [[nodiscard]] size_t getPrice() const noexcept { return price[0, getLength() - 1]; }
        [[nodiscard]] size_t getPrice(size_t from, size_t to) const noexcept;
    private:
        void dynamicProgram(std::span<const size_t> dims);
        [[nodiscard]] static size_t deltaPrice(std::span<const size_t> dims, size_t from, size_t n, size_t to) noexcept;
        [[nodiscard]] static bool isCheaper(size_t new_p, size_t old_p, size_t n, size_t middle) noexcept;
    };
}
