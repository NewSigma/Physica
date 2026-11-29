/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2025 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixChain.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using MatrixType = DenseMatrix<T>;
using RandomSource = Random<MT19937, 10000>;

int main() {
    Array<MatrixType, 6> a{};
    a[0] = MatrixType::random_uniform<RandomSource>(30, 35);
    a[1] = MatrixType::random_uniform<RandomSource>(35, 15);
    a[2] = MatrixType::random_uniform<RandomSource>(15, 5);
    a[3] = MatrixType::random_uniform<RandomSource>(5, 10);
    a[4] = MatrixType::random_uniform<RandomSource>(10, 20);
    a[5] = MatrixType::random_uniform<RandomSource>(20, 25);
    /**
    * Reference:
    * [1] Thomas H. Cormen, Charles E. Leiserson, Ronald L. Rivest, Clifford Stein . 算法导论(第三版)[M]. 北京: 机械工业出版社, 2013:215
    */
    const MatrixType answer = (a[0] * (a[1] * a[2]).compute()).compute() * ((a[3] * a[4]).compute() * a[5]).compute();

    auto chain = MatrixChain<T>(6);
    for (int i = 0; i < 6; ++i)
        chain[i] = std::move(a[i]);
    chain.dynamicProgram();
    expect(chain.getPrice() == 15125);
    const auto result = chain.multiply();
    expect(matrixNear(result, answer, 1E-15));
    return 0;
}
