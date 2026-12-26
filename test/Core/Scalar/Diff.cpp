/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Scalar/Diff.h"
#include "Physica/Core/Scalar/Complex.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using RandomSource = Random<>;

namespace {
    void forwardFunc() {
        {
            using dfloat = Diff<T, DiffMode::Forward, 1>;
            auto func = [](dfloat x, dfloat y) -> dfloat {
                return square(x - T(1.0)) + square(y - T(2.0));
            };
            const T x = 3;
            const T y = 4;
            const dfloat result = func(dfloat(x, 1), dfloat(y, 1));
            const T answer = (x + y - 3.0) * 2.0;
            expect(scalarNear(result.grad(), answer, 1E-15));
        }
        {
            using dfloat = Diff<T, DiffMode::Forward, 2>;
            dfloat x{3, 1};
            dfloat y = square(x);
            expect(scalarNear(y.template grad<2>(), float64(2), 1E-15));
        }
    }

    void forwardMath() {
        {
            using dfloat = Diff<T, DiffMode::Forward, 2>;
            auto sign = unit(dfloat(T(-3), T(7)));
            static_assert(!Diffable<decltype(sign)>, "Scalar is truncated into non-differentiable type");
            expect(sign == T(-1));
        }
        {
            using dfloat = Diff<T, DiffMode::Forward, 2>;
            auto sign = unit(dfloat(T(-3), T(7)));
            static_assert(!Diffable<decltype(sign)>, "Scalar is truncated into non-differentiable type");
            expect(sign == T(-1));
        }
        {
            using dfloat = Diff<T, DiffMode::Forward, 1>;
            auto result = T(3) / dfloat(T(2), T(4));
            expect(scalarNear(result.value(), T(1.5), 1E-15));
            expect(scalarNear(result.grad(), T(-3), 1E-15));
        }
        {
            using dfloat = Diff<T, DiffMode::Forward, 2>;
            dfloat x(3, 1);
            auto y = reciprocal(x);
            expect(scalarNear(y.grad().value(), -square(reciprocal(x.value())), 1E-15));
            expect(scalarNear(y.grad<2>(), pow(reciprocal(x.value()), T(3)) * T(2), 1E-15));

            y = sqrt(x);
            expect(scalarNear(y.grad().value(), reciprocal(T(2) * sqrt(x.value())), 1E-15));
            expect(scalarNear(y.grad<2>(), -reciprocal(T(4) * x.value() * sqrt(x.value())), 1E-15));

            y = expm1(x);
            expect(scalarNear(y.value(), expm1(x.value()), 1E-15));
            expect(scalarNear(y.grad().value(), exp(x.value()), 1E-15));
            expect(scalarNear(y.grad<2>(), exp(x.value()), 1E-15));
        }
    }

    void squaredNorm() {
        {
            using dfloat = Diff<T, DiffMode::Forward, 2>;
            const dfloat x(3, 1);
            const auto y = x.squaredNorm();
            expect(scalarNear(y.value(), T(9), 1E-15));
            expect(scalarNear(y.grad().value(), T(6), 1E-15));
            expect(scalarNear(y.grad<2>(), T(2), 1E-15));
        }
        {
            using dfloat = Diff<T, DiffMode::Forward, 3>;
            const dfloat x(2, {1, {0.5, 0.25}});
            const auto y = x.squaredNorm();
            expect(scalarNear(y.value(), T(4), 1E-15));
            expect(scalarNear(y.grad().value(), T(4), 1E-15));
            expect(scalarNear(y.grad<2>().value(), T(4), 1E-15));
            expect(scalarNear(y.grad<3>(), T(4), 1E-15));
        }
        {
            using Tc = Complex<T>;
            using cfloat = Diff<Tc, DiffMode::Forward, 2>;
            const cfloat x(Tc(1, 2), Tc(3, 4));
            const auto y = x.squaredNorm();
            expect(scalarNear(y.value(), Tc(5, 0), 1E-15));
            expect(scalarNear(y.grad().value(), Tc(22, 0), 1E-15));
            expect(scalarNear(y.grad<2>(), Tc(50, 0), 1E-15));
        }
    }

    void forwardMixedFMA() {
        using dfloat1 = Diff<T, DiffMode::Forward, 1>;
        using dfloat2 = Diff<T, DiffMode::Forward, 2>;
        const T x = 3;
        const T y = 4;
        const T z = 5;
        {
            const auto result = fma(dfloat1(x, T(1)), y, z);
            expect(scalarNear(result.value(), T(x * y + z), 1E-15));
            expect(scalarNear(result.grad(), T(y), 1E-15));
        }
        {
            const auto result = fma(x, dfloat1(y, T(2)), z);
            expect(scalarNear(result.value(), T(x * y + z), 1E-15));
            expect(scalarNear(result.grad(), T(x * 2), 1E-15));
        }
        {
            const auto result = fma(x, y, dfloat1(z, T(7)));
            expect(scalarNear(result.value(), T(x * y + z), 1E-15));
            expect(scalarNear(result.grad(), T(7), 1E-15));
        }
        {
            const auto result = fma(dfloat1(x, T(1)), dfloat1(y, T(2)), z);
            expect(scalarNear(result.value(), T(x * y + z), 1E-15));
            expect(scalarNear(result.grad(), T(y + x * 2), 1E-15));
        }
        {
            const dfloat2 a(x, dfloat1(T(3), T(2)));
            const auto result = fma(a, y, z);
            expect(scalarNear(result.value(), T(x * y + z), 1E-15));
            expect(scalarNear(result.grad().value(), T(3) * y, 1E-15));
            expect(scalarNear(result.grad<2>(), T(2) * y, 1E-15));
        }
    }

    void forwardSIMD() {
        Vector4D<T> value{1.5, -1.5, 0, 2};
        Vector4D<T> grad1{1, 1, 1, 0};
        Vector4D<T> grad2{0, 0, 0, 0};

        using dfloat = Diff<T, DiffMode::Forward, 2>;
        SIMD<dfloat, 4> packet{};
        packet.load({
            value.data(), {grad1.data(), grad2.data()}
        });
        /* Unit */ {
            auto signs = unit(packet);
            static_assert(!Diffable<decltype(signs)>, "Packet is truncated into non-differentiable type");
            for (int i = 0; i < 4; ++i)
                expect(signs[i] == unit(value[i]));
        }
        /* Unit */ {
            auto signs = unit(packet);
            static_assert(!Diffable<decltype(signs)>, "Packet is truncated into non-differentiable type");
            for (auto [s, v] : zip(signs, value))
                expect(s == unit(v));
        }
        {
            const auto result = fma(packet, packet, packet);
            for (auto [p, r] : zip(packet, result))
                expect(scalarNear(fma(p, p, p), r, 1E-15));
            // Mixed FMA
            const SIMD<T, 4> values{value[0], value[1], value[2], value[3]};
            const auto mixed = fma(packet, values, packet);
            for (auto [p, v, r] : zip(packet, values, mixed))
                expect(scalarNear(fma(p, v, p), r, 1E-15));
        }
        auto result = abs(packet);
        for (auto [p, r] : zip(packet, result))
            expect(scalarNear(abs(p), r, 1E-15));

        result = square(packet);
        for (auto [p, r] : zip(packet, result))
            expect(scalarNear(square(p), r, 1E-15));

        result = reciprocal(packet);
        for (auto [p, v, r] : zip(packet, value, result)) {
            if (v.isZero())
                continue;
            expect(scalarNear(reciprocal(p), r, 1E-15));
        }

        result = exp(packet);
        for (auto [p, r] : zip(packet, result))
            expect(scalarNear(exp(p), r, 1E-15));

        result = expm1(packet);
        for (auto [p, r] : zip(packet, result))
            expect(scalarNear(expm1(p), r, 1E-15));
    }

    void reverse() {
        using dfloat = Diff<float64, DiffMode::Reverse>;
        auto x = dfloat(2);
        /* Simple */ {
            const auto y = sin(x).reverse();
            expect(y == sin(x.value()));
            expect(x.grad() == cos(x.value()));
        }
        /* Test r-value 1 */ {
            x.zero_grad();
            const auto y = sin(sin(x)).reverse();
            expect(y.value() == sin(sin(x.value())));
            expect(x.grad() == cos(x.value()) * cos(sin(x.value())));
        }
        /* Test r-value 2 */ {
            auto func = [](const dfloat& x) {
                return sin(sin(x));
            };
            x.zero_grad();
            func(x).reverse();
            expect(x.grad() == cos(x.value()) * cos(sin(x.value())));
        }
        /* Test return value */ {
            auto func = [](dfloat& x, dfloat& y) {
                return square(x - T(1.0)) + square(y - T(2.0));
            };
            dfloat a(3);
            dfloat b(4);
            func(a, b).reverse();
            expect(scalarNear(a.grad(), (a.value() - 1.0) * 2.0, 1E-15));
            expect(scalarNear(b.grad(), (b.value() - 2.0) * 2.0, 1E-15));
        }
        /* Test expm1 */ {
            x.zero_grad();
            expm1(x).reverse();
            expect(scalarNear(x.grad(), exp(x.value()), 1E-15));
        }
        /* Test sigmoid */ {
            x.zero_grad();
            sigmoid(x).reverse();
            const auto s = sigmoid(x.value());
            expect(scalarNear(x.grad(), s * (T(1) - s), 1E-15));
        }
        /* Test sin and cos */ {
            x.zero_grad();
            const auto y = sin(x).reverse();
            expect(scalarNear(y.value(), sin(x.value()), 1E-15));
            expect(scalarNear(x.grad(), cos(x.value()), 1E-15));
            x.zero_grad();
            const auto z = cos(x).reverse();
            expect(scalarNear(z.value(), cos(x.value()), 1E-15));
            expect(scalarNear(x.grad(), -sin(x.value()), 1E-15));
        }
        /* sincos */ {
            x.zero_grad();
            dfloat s(0), c(0);
            {
                const auto _ = sincos(x, s, c);
                expect(scalarNear(s.value(), sin(x.value()), 1E-15));
                expect(scalarNear(c.value(), cos(x.value()), 1E-15));
                s.reverse(3);
                c.reverse(4);
            }
            expect(scalarNear(x.grad(), cos(x.value()) * T(3) - sin(x.value()) * T(4), 1E-15));
        }
    }

    void swap_reverse() {
        // Test that swapping re-register the promises
        using dfloat = Diff<T, DiffMode::Reverse>;
        dfloat x(2), y(3);
        auto a = square(x);
        auto b = square(y);
        
        a.swap(b);
        expect(a.value() == square(y.value()));
        expect(b.value() == square(x.value()));
        x.zero_grad();
        y.zero_grad();
        a.reverse_final(T(1));
        expect(x.grad().isZero());
        expect(y.grad() == T(2) * y.value());
        b.reverse_final(T(1));
        expect(x.grad() == T(2) * x.value());
    }

    void forwardReverseDiv() {
        // Regression test that we do not use reciprocal for operator/
        using dfloatF = Diff<T, DiffMode::Forward>;
        using dfloatR = Diff<T, DiffMode::Reverse>;
        const T x = T::random_uniform<RandomSource>();
        const T y = T::random_uniform<RandomSource>() + T(1);
        T answer = x / y;
        {
            const auto fwd = (dfloatF(x, T(1)) / dfloatF(y, T(0))).value();
            const auto rev = (dfloatR(x) / dfloatR(y)).reverse();
            expect(fwd == answer && rev == answer);
        }
        {
            const auto fwd = (dfloatF(x, T(1)) / y).value();
            const auto rev = (dfloatR(x) / y).reverse();
            expect(fwd == answer && rev == answer);
        }
        {
            const auto fwd = (x / dfloatF(y, T(1))).value();
            const auto rev = (x / dfloatR(y)).reverse();
            expect(fwd == answer && rev == answer);
        }
    }

    void compare() noexcept {
        using dfloat = Diff<float32, DiffMode::Forward>;
        auto xv = float32::random_uniform<RandomSource>();
        auto yv = float32::random_uniform<RandomSource>();
        auto x = dfloat(xv, float32::random_uniform<RandomSource>());
        auto y = dfloat(yv, float32::random_uniform<RandomSource>());
        expect<RandomSource>((x <=> y) == (xv <=> yv));
    }

    void discontinuous() {
        // Test that forward-reverse give consistent grads on discontinuous points
        using dfloatF = Diff<T, DiffMode::Forward, 1>;
        using dfloatR = Diff<T, DiffMode::Reverse, 1>;
        const auto check = [](auto func, T x) {
            const T forward = func(dfloatF(x, T(1))).grad();
            dfloatR reverse_in(x);
            {
                auto y = func(reverse_in);
                y.reverse();
            }
            expect(forward == reverse_in.grad());
        };
        check([](const auto& v) { return abs(v); }, T(0));
        check([](const auto& v) { return relu(v); }, T(0));
    }

    void inplace() noexcept {
        // Test that inplace operation such as operator+= works
        using dfloat = Diff<T, DiffMode::Reverse, 1>;
        constexpr double Prec = 1E-8;
        dfloat x(1);
        T sign = -1;
        T factor = 1;
        CoDiff<dfloat> result{};
        for (int i = 1; i <= 19; i += 2) {
            if (i > 1)
                factor *= T(i - 1) * T(i);
            const T term = pow(x.value(), T(i)) / factor;
            if (abs(term) < Prec)
                break;
            sign = -sign;
            result += T(sign / factor) * pow(x, T(i));
        }
        result.reverse_final();

        expect(scalarNear(result.value(), sin(x.value()), Prec));
        expect(scalarNear(x.grad(), cos(x.value()), Prec));
    }
}

static_assert(std::formattable<Diff<float64, DiffMode::Forward>, char>);
static_assert(std::formattable<DiffCoro<Diff<float64, DiffMode::Reverse>>, char>);

int main() {
    forwardFunc();
    forwardMath();
    squaredNorm();
    forwardMixedFMA();
    forwardSIMD();
    reverse();
    swap_reverse();
    forwardReverseDiv();
    compare();
    discontinuous();
    inplace();
    return 0;
}
