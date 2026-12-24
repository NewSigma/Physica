/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "Physica/Core/Scalar/Diff.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using RandomSource = Random<>;

namespace {
    void simplify() {
        syntax_only([]() {
            using M = MatrixND<T>;
            const M a(2, 2), b(2, 2), c(2, 2), d(2, 2), e(2, 2);
            using E0 = decltype(a * b);
            static_assert(instanceof<E0, GEMM>, "a * b should remain a GEMM");
            using E1 = decltype((a * b) * c);
            static_assert(instanceof<E1, ChainedGEMM>, "GEMM * M should be folded");
            using E2 = decltype(a * (b * c));
            static_assert(instanceof<E2, ChainedGEMM>, "M * GEMM should be folded");
            using E3 = decltype((a * b) * (c * d));
            static_assert(instanceof<E3, ChainedGEMM>, "GEMM * GEMM should be folded");
            using E4 = decltype((a * b * c) * d);
            static_assert(instanceof<E4, ChainedGEMM>, "ChainedGEMM * M should be folded");
            using E5 = decltype(a * (b * c * d));
            static_assert(instanceof<E5, ChainedGEMM>, "M * ChainedGEMM should be folded");
            using E6 = decltype((a * b * c) * (d * e));
            static_assert(instanceof<E6, ChainedGEMM>, "ChainedGEMM * GEMM should be folded");
            using E7 = decltype((a * b) * (c * d * e));
            static_assert(instanceof<E7, ChainedGEMM>, "GEMM * ChainedGEMM should be folded");
        });
    }

    void simple() {
        const auto a0 = MatrixND<T>::random_uniform<RandomSource>(30, 35);
        const auto a1 = MatrixND<T>::random_uniform<RandomSource>(35, 15);
        const auto a2 = MatrixND<T>::random_uniform<RandomSource>(15, 5);
        const auto a3 = MatrixND<T>::random_uniform<RandomSource>(5, 10);
        const auto a4 = MatrixND<T>::random_uniform<RandomSource>(10, 20);
        const auto a5 = MatrixND<T>::random_uniform<RandomSource>(20, 25);

        auto expr = a0 * a1 * a2 * a3 * a4 * a5;
        const MatrixND<T> result = expr;
        static_assert(instanceof<decltype(expr), ChainedGEMM>);
        const MatrixND<T> mul12 = a1 * a2;
        const MatrixND<T> mul012 = a0 * mul12;
        const MatrixND<T> mul34 = a3 * a4;
        const MatrixND<T> mul345 = mul34 * a5;
        const MatrixND<T> answer = mul012 * mul345;
        expect<RandomSource>(matrixNear(result, answer, 1E-12));
    }

    void reverse() {
        using Mat = DenseMatrix<T>;
        using DMat = DenseMatrix<Diff<T, DiffMode::Reverse, 1>>;
        const DMat a = DMat::random_uniform<RandomSource>(4, 4);
        const Mat grad = Mat::random_uniform<RandomSource>(4, 4);

        auto expr = a * a * a;
        static_assert(instanceof<decltype(expr), ChainedGEMM>);
        expr.reverse(grad);

        const Mat v = a.values();
        const Mat vt = v.transpose();
        const Mat vt2 = vt * vt;
        const Mat expected = grad * vt2 + vt * grad * vt + vt2 * grad;
        expect<RandomSource>(matrixNear(a.grads(), expected, 1E-12));
    }
}

int main() {
    simplify();
    simple();
    reverse();
    return 0;
}
