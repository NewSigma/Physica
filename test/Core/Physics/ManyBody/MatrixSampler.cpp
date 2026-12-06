/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Physics/ManyBody/GreenSampler/MatrixSampler.h"
#include "Test.h"

using namespace Physica;

namespace {
    void complex_instantiation() {
        syntax_only([]() {
            using T = cfloat64;
            MatrixSampler<T> sampler({}, {}, {}, {});
            sampler.sample({}, {});
            std::ignore = sampler.calcRawMean();
            std::ignore = sampler.calcMean();
            std::ignore = sampler.calcStructFactor();
            std::ignore = sampler.getObserves();
            std::ignore = sampler.getNumSiteX();
            std::ignore = sampler.getNumSiteY();
            std::ignore = sampler.getNumSite();
            std::ignore = sampler.getNumSample();
        });
    }

    void mean() {
        // Regression test that calcRawMean() uses all samples
        using T = float64;
        constexpr int NumSiteX = 2;
        constexpr int NumSiteY = 2;
        constexpr size_t NumSample = 3;
        const SquareLattice<2> lattice({NumSiteX, NumSiteY}, 1);
        const HubbardParams<T> params(1, 1, lattice, T(1), T(0), 2);
        MatrixSampler<T> sampler(params, lattice, NumSample, MatrixSampler<T>::Charge);

        const size_t numSite = sampler.getNumSite();
        for (size_t i = 0; i < NumSample; ++i) {
            MatrixND<T> greenU = MatrixND<T>::identity(numSite);
            MatrixND<T> greenD = MatrixND<T>::identity(numSite);
            greenU *= T(0.1 * double(i + 1));
            greenD *= T(0.2 * double(i + 1));
            sampler.sample({std::move(greenU), std::move(greenD)}, T(1));
        }

        const auto& observes = sampler.getObserves();
        MatrixND<T> answer = MatrixND<T>::zeros(NumSiteX, NumSiteY);
        for (size_t i = 0; i < NumSample; ++i)
            answer += observes.slice(i, var(), var());
        answer *= reciprocal(T(NumSample));

        const MatrixND<T> result = sampler.calcRawMean();
        for (size_t x = 0; x < result.getRow(); ++x)
            for (size_t y = 0; y < result.getCol(); ++y)
                expect(scalarNear(result[x, y], answer[x, y], 1E-12));
    }
}

int main() {
    complex_instantiation();
    mean();
    return 0;
}
