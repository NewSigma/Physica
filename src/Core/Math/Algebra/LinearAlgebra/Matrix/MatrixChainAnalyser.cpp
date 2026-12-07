/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <cassert>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixProduct/ChainedGEMMImpl/MatrixChainAnalyser.h"

using namespace Physica;

MatrixChainAnalyser::MatrixChainAnalyser(std::span<const size_t> dims)
        : price(dims.size() - 1), point(dims.size() - 1) {
    assert(dims.size() >= 3 && "[Error]: A matrix chain requires at least two matrices");
    for (size_t i = 0; i < getLength(); ++i)
        price[i, i] = 0;
    dynamicProgram(dims);
}

auto MatrixChainAnalyser::operator=(This obj) noexcept -> This& {
    swap(obj);
    return *this;
}

void MatrixChainAnalyser::dynamicProgram(std::span<const size_t> dims) {
    const size_t length = getLength();
    for (size_t l = 1; l < length; ++l) { //(l + 1) is the length of sub-chain.
        const size_t m_max = length - l;
        for (size_t m = 0; m < m_max; ++m) { // m is the start index of each sub-chain.
            const size_t m_end = m + l; // End index of each sub-chain.
            const size_t middle = (m + m_end) / 2;
            size_t& price_m = price[m, m_end];
            size_t& point_m = point[m, m_end];
            // Cut (m ... m_end) into (m ... n) and (n + 1 ... m_end).
            size_t n = m;
            /* Handle n = m */ {
                price_m = deltaPrice(dims, m, n, m_end) + price[n + 1, m_end];
                point_m = n;
                ++n;
            }
            for (; n < m_end; ++n) {
                const size_t p = price[m, n] + deltaPrice(dims, m, n, m_end) + price[n + 1, m_end];
                if (isCheaper(p, price_m, n, middle)) {
                    price_m = p;
                    point_m = n;
                }
            }
        }
    }
}

void MatrixChainAnalyser::swap(This& __restrict obj) noexcept {
    assert(this != &obj && "[Error]: Self swap is likely a bug");
    price.swap(obj.price);
    point.swap(obj.point);
}

size_t MatrixChainAnalyser::getPrice(size_t from, size_t to) const noexcept {
    assert(from < to && "[Error]: Invalid cut");
    assert(to < getLength() && "[Error]: Invalid cut");
    return point[from, to];
}

size_t MatrixChainAnalyser::deltaPrice(std::span<const size_t> dims, size_t from, size_t n, size_t to) noexcept {
    return dims[from] * dims[n + 1] * dims[to + 1];
}

bool MatrixChainAnalyser::isCheaper(size_t new_p, size_t old_p, size_t n, size_t middle) noexcept {
    const bool flag1 = new_p < old_p;
    const bool flag2 = (new_p == old_p) && (n <= middle); // if price is equal, use bisection method to keep stability
    return flag1 || flag2;
}
