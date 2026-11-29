/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/BlockMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using MatrixType = MatrixND<T>;

int main() {
    Array<MatrixType> blocks(2);
    blocks[0] = MatrixType{
        {1, 2},
        {3, 4}
    };
    blocks[1] = MatrixType{
        {5, 6},
        {7, 8}
    };
    const BlockMatrix<MatrixType> mat(std::move(blocks));

    expect(mat.getOrder() == 4);
    expect(mat.calc(0, 0) == T(1));
    expect(mat.calc(0, 1) == T(3));
    expect(mat.calc(1, 1) == T(4));
    expect(mat.calc(0, 2) == T(0));
    expect(mat.calc(2, 2) == T(5));
    expect(mat.calc(2, 3) == T(7));
    return 0;
}
