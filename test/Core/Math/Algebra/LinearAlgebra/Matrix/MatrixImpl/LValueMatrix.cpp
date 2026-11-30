/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseSymmMatrix.h"
#include "Test.h"

using namespace Physica;
using RandomSource = Random<>;

namespace {
    void assign() {
        using T = float64;
        const auto a = MatrixND<T>::random_uniform<RandomSource>(4, 4);
        /* Whole matrix */ {
            auto b = MatrixND<T>::junk(4, 4);
            b = a;
            expect(matrixNear(a, b, 1E-15));
        }
        /* Sub-matrix */ {
            auto b = MatrixND<T>::junk(4, 4);
            b.topLeftCorner(2) = a.topLeftCorner(2);
            expect(matrixNear(a.topLeftCorner(2), b.topLeftCorner(2), 1E-15));
        }
        /* Scalar */ {
            auto b = MatrixND<T>::junk(4, 4);
            b = T(2);
            for (auto elem : b.flatten())
                expect(elem == T(2));
        }
    }

    void diag() {
        // Test that diag() works for rectangular matrix
        using T = float32;
        using Matrix4x3 = DenseMatrix<T, MatrixMajor::Col, 4, 3>;
        auto compact = Matrix4x3::random_uniform<Random<>>(4, 3);
        auto corner = compact.topLeftCorner(3);
        expect(compact.diag().getLength() == 3);
        for (int i = 0; i < 3; ++i)
            expect(corner.diag()[i] == compact.diag()[i]);
    }

    void minorDiag() {
        // Test that 0 sub-diagonal is diagonal
        using T = float32;
        using Matrix4D = DenseMatrix<T, MatrixMajor::Col, 4, 4>;
        auto compact = Matrix4D::random_uniform<Random<>>(4, 4);
        auto corner = compact.topLeftCorner(3);
        for (int i = 0; i < 3; ++i)
            expect(corner.diag(0)[i] == compact.diag()[i]);
    }

    void view() {
        auto m = MatrixND<float32>::random_uniform<Random<>>(5, 6);
        static_assert(decltype(m.row(0))::isLValueVector());
        static_assert(decltype(m.col(0))::isLValueVector());
        static_assert(decltype(m.rows(1, 2))::isLValueMatrix());
        static_assert(decltype(m.topRows(2))::isLValueMatrix());
        static_assert(decltype(m.bottomRows(1))::isLValueMatrix());
        static_assert(decltype(m.cols(1, 2))::isLValueMatrix());
        static_assert(decltype(m.leftCols(2))::isLValueMatrix());
        static_assert(decltype(m.rightCols(1))::isLValueMatrix());
        static_assert(decltype(m.topLeftCorner(1, 2))::isLValueMatrix());
        static_assert(decltype(m.topLeftCorner(2))::isLValueMatrix());
        static_assert(decltype(m.topRightCorner(2, 1))::isLValueMatrix());
        static_assert(decltype(m.bottomLeftCorner(1, 2))::isLValueMatrix());
        static_assert(decltype(m.bottomRightCorner(1, 2))::isLValueMatrix());
        static_assert(decltype(m.bottomRightCorner(1))::isLValueMatrix());
        static_assert(decltype(m.block(1, 1, 1, 1))::isLValueMatrix());
    }
}

int main() {
    assign();
    diag();
    minorDiag();
    view();
    return 0;
}
