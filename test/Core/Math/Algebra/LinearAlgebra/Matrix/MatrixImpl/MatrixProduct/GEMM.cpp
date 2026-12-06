/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "Physica/Core/Scalar/Diff.h"
#include "Test.h"

using namespace Physica;
using RandomSource = Random<>;

namespace {
    void simple2D() {
        using M = DenseMatrix<float32, MatrixMajor::Col, 2, 2>;
        const M m1{{1, 2}, {2, 1}};
        const M m2{{3, 3}, {1, 5}};
        const M result = m1 * m2;
        const M answer{{9, 9}, {11, 7}};
        expect(matrixNear(result, answer, std::numeric_limits<float>::epsilon()));
    }

    void forward() {
        using T = float64;
        using dfloat = Diff<T, DiffMode::Forward>;
        auto a = MatrixND<dfloat>::random_uniform<RandomSource>(4, 4);
        auto b = MatrixND<dfloat>::random_uniform<RandomSource>(4, 4);
        a.grads().random_uniform<RandomSource>();
        b.grads().random_uniform<RandomSource>();
        auto c = MatrixND<dfloat>::junk(4, 4);
        c = a * b;
        expect<RandomSource>(matrixNear(c.values(), MatrixND<T>(a.values() * b.values()), 1E-13));
    }

    void reverse() {
        using T = float64;
        using M = DenseMatrix<Diff<T, DiffMode::Reverse, 1>>;
        const M a = M::random_uniform<RandomSource>(4, 4);
        const M b = M::random_uniform<RandomSource>(4, 4);
        const DenseMatrix<T> grad = DenseMatrix<T>::random_uniform<RandomSource>(4, 4);
        auto expr = a * b;
        expr.reverse(grad);
        expect<RandomSource>(matrixNear(a.grads(), grad * b.values().transpose(), 1E-14));
        expect<RandomSource>(matrixNear(b.grads(), a.values().transpose() * grad, 1E-14));
    }

    void simplify() {
        syntax_only([]() {
            using T = float32;
            using M = MatrixND<T>;
            const M a(2, 2), b(2, 2);

            using G1 = decltype(-a * b);
            static_assert(G1::getExprID() == ExprID::Mul, "(-A) * B should hoist the negation into a scalar Mul");
            static_assert(instanceof<Traits<G1>::LHS, GEMM>, "(-A) * B should keep a plain GEMM operand");

            using G2 = decltype(a * -b);
            static_assert(G2::getExprID() == ExprID::Mul, "A * (-B) should hoist the negation into a scalar Mul");
            static_assert(instanceof<Traits<G2>::LHS, GEMM>, "A * (-B) should keep a plain GEMM operand");

            using E = decltype((a * T(2)) * (b * T(3)));
            static_assert(E::getExprID() == ExprID::Mul, "Both operands scaled should combine into one Mul around a plain GEMM");
            static_assert(instanceof<Traits<E>::LHS, GEMM>);

            using E2 = decltype((-a) * (-b));
            static_assert(E2::getExprID() == ExprID::Mul, "Both operands negated should still produce one Mul around a plain GEMM");
            static_assert(instanceof<Traits<E2>::LHS, GEMM>);
        });
    }
}

int main() {
    simple2D();
    forward();
    reverse();
    simplify();
    return 0;
}
