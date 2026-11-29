/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseHermiteMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/IdentityMatrix.h"
#include "Test.h"

using namespace Physica;
using T = cfloat64;
using MatrixType = DenseHermiteMatrix<T, 3>;

int main() {
    const MatrixType identity = MatrixType::identity(3);
    expect(identity == IdentityMatrix<float64, 3>{});
    return 0;
}
