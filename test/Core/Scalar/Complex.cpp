/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Scalar/Complex.h"
#include "Physica/Core/Utils/Range.h"
#include "Test.h"

using namespace Physica;
using RandomSource = Random<>;

namespace {
    void simd() {
        /* Div */ {
            auto x = SIMD<float64, 2>::random_uniform<Random<>>();
            auto y = SIMD<cfloat64, 2>::random_uniform<Random<>>();
            auto z = (x / y) * y;
            // The round trip accumulates a few extra ULPs from the two complex operations.
            for (auto [x_elem, z_elem] : zip(x, z))
                expect<RandomSource>(scalarNear(x_elem, z_elem.real(), 4UZ));
        }
        /* Tanh */ {
            auto x = SIMD<cfloat64, 2>::random_uniform<Random<>>();
            auto y = tanh(x);
            for (auto [x_elem, y_elem] : zip(x, y))
                expect<RandomSource>(tanh(x_elem) == y_elem);
        }
    }
}

int main() {
    static_assert(std::formattable<Complex<float64>, char>);
    simd();
    expect(softplus(cfloat64(-1000, 0)).isZero()); // Test underflow
    return 0;
}
