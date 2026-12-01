/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Test.h"

using namespace Physica;
using RandomSource = Random<>;

namespace {
    void simplify() {
        syntax_only([]() {
            using T = float32;
            auto x = -(VectorND<T>() * T(2));
            static_assert(x.getExprID() == ExprID::Mul);
        });
    }

    void regression() {
        syntax_only([]() {
            std::ignore = VectorND<cfloat32>{} - VectorND<float32>(); // Test that we do not diagnostic this
        });
    }

    void mul() {
        // Regression: real vector * complex scalar
        using T = float32;
        using Tc = cfloat32;
        constexpr size_t N = 16;
        auto real = VectorND<T>::random_uniform<RandomSource>(N);
        const Tc factor = Tc(2, 3);
        const VectorND<Tc> result = real * factor;
        for (auto [r, v] : zip(real, result))
            expect<RandomSource>(v == r * factor);
    }

    void div() {
        // Regression: real vector / complex scalar and complex scalar / real vector
        using T = float32;
        using Tc = cfloat32;
        constexpr size_t N = 16;
        const VectorND<T> real = VectorND<T>::random_uniform<RandomSource>(N) + T(1); // Avoid division by zero
        const Tc factor = Tc(2, 3);
        const VectorND<Tc> quotient = real / factor;
        const VectorND<Tc> inverse = divide(factor, real);
        for (auto [r, q, inv] : zip(real, quotient, inverse)) {
            expect<RandomSource>(scalarNear(q, r / factor, 1E-6));
            expect<RandomSource>(scalarNear(inv, factor / r, 1E-6));
        }
    }
}

int main() {
    simplify();
    regression();
    mul();
    div();
    return 0;
}
