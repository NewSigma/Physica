/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using RandomSource = Random<>;

namespace {
    void sum() {
        using M = DenseMatrix<Diff<T, DiffMode::Reverse, 1>>;
        M m = M::random_uniform<RandomSource>(4, 4);
        m.sum().reverse();

        auto v = m.flatten();
        for (size_t i = 0; i < v.getLength(); ++i)
            expect(v.calc(i).grad() == T(1));
    }
}

int main() {
    // Regression test that we do not forget sizes at compile
    using Mat3D = DenseMatrix<Diff<T, DiffMode::Reverse, 1>, MatrixMajor::Col, 3, 3>;
    static_assert(Mat3D::getRowAtCompile() == 3);
    static_assert(Mat3D::getColAtCompile() == 3);
    static_assert(Mat3D::getSizeAtCompile() == 9);

    sum();
    return 0;
}
