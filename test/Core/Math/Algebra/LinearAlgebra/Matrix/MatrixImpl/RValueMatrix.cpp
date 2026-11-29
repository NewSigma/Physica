/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/IdentityMatrix.h"
#include "Test.h"

using namespace Physica;

namespace {
    void diag() {
        // Test that diag() works for rectangular matrix
        using T = float32;
        using Matrix4x3 = DenseMatrix<T, MatrixMajor::Col, 4, 3>;
        auto compact = Matrix4x3::random_uniform<Random<>>(4, 3);
        auto corner = compact.topLeftCorner(3);
        expect(abs_elem(compact).diag().getLength() == 3);
        for (int i = 0; i < 3; ++i)
            expect(abs_elem(corner).diag().calc(i) == abs_elem(compact).diag().calc(i));
    }

    void minorDiag() {
        // Test that 0 sub-diagonal is diagonal
        using T = float32;
        using Matrix4D = DenseMatrix<T, MatrixMajor::Col, 4, 4>;
        auto compact = Matrix4D::random_uniform<Random<>>(4, 4);
        auto corner = compact.topLeftCorner(3);
        for (int i = 0; i < 3; ++i)
            expect(abs_elem(corner).diag(0).calc(i) == abs_elem(compact).diag().calc(i));
    }

    void argmin() {
        const auto x = MatrixND<float32>::random_uniform<Random<>>(4, 5);
        auto index = x.argmin();
        expect(x.min() == x[index[0], index[1]]);
    }

    void sumRowCol() {
        const auto x = MatrixND<float32>::random_uniform<Random<>>(4, 5);
        VectorND<float32> buffer = VectorND<float32>::junk(x.getRow());
        buffer = x.sum_cols();
        for (size_t i = 0; i < x.getRow(); ++i)
            expect(buffer[i] == x.row(i).sum());

        buffer = x.sum_rows();
        for (size_t i = 0; i < x.getCol(); ++i)
            expect(buffer[i] == x.col(i).sum());
    }

    void reverse() {
        // Different major
        using T = float64;
        using dfloat = Diff<T, DiffMode::Reverse, 1>;
        using M = DenseMatrix<dfloat, MatrixMajor::Col, 2, 3>;
        auto m = M::random_uniform<Random<>>(2, 3);
        DenseMatrix<T, MatrixMajor::Row, 2, 3> grad(2, 3);
        for (size_t r = 0; r < m.getRow(); ++r)
            for (size_t c = 0; c < m.getCol(); ++c)
                grad[r, c] = T(10 * r + c);

        static_cast<const RValueMatrix<M, dfloat>&>(m).reverse(grad);
        for (size_t r = 0; r < m.getRow(); ++r)
            for (size_t c = 0; c < m.getCol(); ++c)
                expect(m[r, c].grad() == grad[r, c]);
    }

    void trace() {
        // The gradient of a trace is the identity matrix
        using T = float64;
        using dfloat = Diff<T, DiffMode::Reverse, 1>;
        using M = DenseMatrix<dfloat, MatrixMajor::Col, 3, 3>;
        M m{1, 2, 3, 4, 5, 6, 7, 8, 9};

        const T result = m.trace().reverse();
        expect(scalarNear(result, m.values().trace(), 1E-15));
        expect(m.grads() == IdentityMatrix<T, 3>{});
    }
}

static_assert(std::same_as<decltype(MatrixND<float32>{}.transpose().transpose()), MatrixND<float32>&&>, "[Error]: transpose-transpose should yield it self");

int main() {
    diag();
    minorDiag();
    argmin();
    sumRowCol();
    reverse();
    trace();
    return 0;
}
