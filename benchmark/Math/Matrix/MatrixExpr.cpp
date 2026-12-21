/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiagMatrix.h"
#include "Benchmark.h"

using namespace Physica;
using T = float64;
using RandomSource = Random<MCG, std::mt19937::default_seed>;
constexpr size_t N = 64;

namespace {
    void kernel(benchmark::State& state) {
        // This expr is encountered in updating green functions; Test that the lowering is proper.
        RandomSource::getInstance().reseed();

        const auto green = MatrixND<T>::template random_uniform<RandomSource>(N);
        const auto mat = MatrixND<T>::template random_uniform<RandomSource>(N);
        auto diag = VectorND<T>::template random_uniform<RandomSource>(N);
        auto expr = green - mat * DiagMatrix<T>(std::move(diag)) * mat.transpose();
        MatrixND<T> buffer(N);
        for (auto _ : state) {
            PHYSICA_BENCH(expr.assign(buffer));
            benchmark::DoNotOptimize(buffer);
            benchmark::ClobberMemory();
        }
    }
}

BENCHMARK(kernel)->Name("MatrixExpr scale add");
