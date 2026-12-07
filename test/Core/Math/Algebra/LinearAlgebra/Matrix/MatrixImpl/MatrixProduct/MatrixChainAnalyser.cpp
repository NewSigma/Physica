/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include <span>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixProduct/ChainedGEMMImpl/MatrixChainAnalyser.h"
#include "Test.h"

using namespace Physica;

int main() {
    const Array<size_t, 7> dims{30, 35, 15, 5, 10, 20, 25};
    const MatrixChainAnalyser chain{std::span<const size_t>(dims)};
    expect(chain.getLength() == 6);
    expect(chain.getPrice() == 15125);
    expect(chain.getPrice(0, 5) == 2);

    const Array<size_t, 3> dims2{2, 3, 4};
    const MatrixChainAnalyser chain2{std::span<const size_t>(dims2)};
    expect(chain2.getLength() == 2);
    expect(chain2.getPrice() == 24);
    expect(chain2.getPrice(0, 1) == 0);
    return 0;
}
