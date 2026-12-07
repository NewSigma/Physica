/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Calculus/Integrate/Integrate.h"
#include "Physica/Core/Math/Random/Random.h"
#include "Test.h"

using namespace Physica;
using T = float64;

int main() {
    {
        auto simpleFn = [](T x) static noexcept -> T {
            return MathConst<T>::pi / T(2) * x * sin(MathConst<T>::pi * x);
        };

        IntegrateRange<T, 1> range({-1}, {1});
        Integrate<IntegrateMethod::Rectangular, T, 1> rec(range, 0.01);
        expect(scalarNear(T(1), rec.solve(simpleFn), 1E-4));

        Integrate<IntegrateMethod::Ladder, T, 1> ladder(range, 0.01);
        expect(scalarNear(T(1), ladder.solve(simpleFn), 1E-4));

        Integrate<IntegrateMethod::Simpson, T, 1> simpson(range, 0.01);
        expect(scalarNear(T(1), simpson.solve(simpleFn), 1E-8));
    }
    {
        IntegrateRange<T, 1> range({1E-10}, {1});
        Integrate<IntegrateMethod::Tanh_Sinh, T, 1> tanh_sinh(range, 0.001, 3500);
        expect(scalarNear(T(23.025850929940456840), tanh_sinh.solve([](T x) -> T { return reciprocal(x); }), 1E-7));
    }
    {
        IntegrateRange<T, 2> range({0, 0}, {1, 1});
        Integrate<IntegrateMethod::MonteCarlo, T, 2> mc(range, 1000);

        const T answer = 1.317363136305819;
        using RandomSource = Random<MT19937, std::mt19937::default_seed>;
        {
            T result, deviation;
            result = mc.solve_e<RandomSource>(6, [](Vector2D<T> x) -> T {
                return reciprocal(sqrt(square(x[0]) + sin(x[1])));
            }, deviation);
            expect(answer.isFinite() && deviation.isFinite() && (abs(answer - result) < deviation));
        }
        /* Test the importance sampling overload */ {
            auto dist = [](auto&) -> T { return T(0.25); };
            T deviation;
            const T result = mc.solve_e<RandomSource>(
                    4,
                    [](Vector2D<T> x) -> T { return x[0]; },
                    [](Vector2D<T>) -> T { return T(1); },
                    dist,
                    deviation);
            expect(scalarNear(result, T(0.25), 1E-15));
            expect(deviation.isZero());
        }
    }
    return 0;
}
