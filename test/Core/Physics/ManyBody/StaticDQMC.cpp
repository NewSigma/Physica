/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Physics/ManyBody/StaticDQMC.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixFunction/MatrixExp.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/DenseLU.h"
#include "Physica/Core/Physics/ManyBody/GreenSampler/ScalarSampler.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using RandomSource = Random<>;
constexpr int Dim = 1;

namespace {
    /**
     * The analytic infinite Matsubara sum
     */
    void infiniteSum() {
        constexpr int NumTerm = 10000000;
        for (const T x : {T(0.5), T(2), T(-3)}) {
            const T twoPi = T(2) * MathConst<T>::pi;
            T omega = MathConst<T>::pi;
            T sum = 0;
            for (int i = 0; i < NumTerm; ++i) {
                sum += T(2) * x / (square(omega) + square(x));
                omega += twoPi;
            }
            expect<RandomSource>(scalarNear(sum, tanh(x * T(0.5)) * T(0.5), 1E-7));
        }
    }

    void nonInteracting() {
        constexpr T HoppingT = 1;
        constexpr T RepelU = 0;
        constexpr T Beta = 4;
        constexpr int NumSite = 3;
        const T chemMu = T::random_uniform<RandomSource>() * 2 - 1;

        const SquareLattice<Dim> lattice({NumSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, chemMu, 1);
        StaticDQMC<T> dqmc(params);
        dqmc.step_random<RandomSource>();

        MatrixND<T> exponent = params.getHoppingMatrix() * -Beta;
        exponent.diag() += Beta * chemMu;
        const MatrixND<T> exponential = exp(exponent);
        const MatrixND<T> identity = MatrixND<T>::identity(NumSite);
        const MatrixND<T> expected = (identity + exponential).inv();
        for (int spin : {0, 1})
            expect<RandomSource>(matrixNear(dqmc.getGreens()[spin], expected, 1E-10));
    }

    void atomic() {
        constexpr T HoppingT = 0;
        constexpr T RepelU = 2;
        constexpr T Beta = 4;
        constexpr int NumSite = 3;
        const T chemMu = T::random_uniform<RandomSource>() * 2 - 1;

        const SquareLattice<Dim> lattice({NumSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, chemMu, 1);
        StaticDQMC<T> dqmc(params);
        dqmc.step_random<RandomSource>();

        const T betaMu = Beta * (chemMu - RepelU * T(0.5));
        const auto& field = dqmc.getAuxField();
        for (int spin : {0, 1}) {
            const T sign = spin == 0 ? T(1) : T(-1);
            const auto& green = dqmc.getGreens()[spin];
            for (int i = 0; i < NumSite; ++i) {
                const T expected = T(0.5) + tanh((field[i] * sign - betaMu) * T(0.5)) * T(0.5);
                for (int j = 0; j < NumSite; ++j)
                    expect<RandomSource>(scalarNear(green[i, j], i == j ? expected : T(0), 1E-12));
            }
        }
    }

    void half_filling() {
        constexpr T HoppingT = 1;
        constexpr T RepelU = 2;
        constexpr T Beta = 4;
        constexpr T ChemMu = RepelU * 0.5;
        constexpr int NumSite = 4;

        const SquareLattice<Dim> lattice({NumSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, ChemMu, 1);
        StaticDQMC<T> dqmc(params);
        dqmc.step_random<RandomSource>();
        dqmc.step_for<RandomSource>(8);

        ScalarSampler<T> sampler(params, 1);
        sampler.sample(dqmc.getGreens(), dqmc.getSign(), ScalarSampler<T>::Density);
        expect<RandomSource>(scalarNear(sampler.getObserves().mean() / sampler.getSigns().mean(), T(1), 1E-10));
    }
}

int main() {
    infiniteSum();
    nonInteracting();
    atomic();
    half_filling();
    return 0;
}
