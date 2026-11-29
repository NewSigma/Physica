/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.cuh"
#include "Test.h"

using namespace Physica;
using dfloat = Diff<float32, DiffMode::Forward>;

int main() {
    // A minimal test
    auto mat = device_obj<MatrixND<dfloat>>(2, 2, float32(0));
    const auto host = mat.toHost();
    expect(host.getOrder() == 2);
    return 0;
}
