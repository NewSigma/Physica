/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Physics/ManyBody/FreqDQMC.h"
#include "Physica/Core/Physics/ManyBody/GreenSampler/ScalarSampler.h"
#include "Physica/Core/Physics/MC/HamiltonMC.h"
#include "Physica/Core/Parallel/Algorithm/Thread.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using Tc = cfloat64;
using RandomSource = Random<PCG64DXSM, 566797295274468060>;
constexpr int Dim = 1;
constexpr T StepSize = 1E-3;
constexpr T Duration = 10;

namespace {
    void conserve() {
        constexpr T HoppingT = 1;
        constexpr T RepelU = MathConst<T>::pi;
        constexpr T Beta = MathConst<T>::e;
        const size_t numSite = Array<int, 2>{2, 3}.select<RandomSource>();
        const int freqDensity = Array<int, 2>{0, 1}.select<RandomSource>();
        const SquareLattice<Dim> lattice({numSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, RepelU * 0.5, 1);
        auto dqmc = FreqDQMC<Tc>(params, freqDensity, 2 * FreqDQMC<Tc>::calcFreqCutoff(Beta, freqDensity));
        dqmc.getHMC().setTimeStep(StepSize);
        dqmc.step_for<RandomSource>(1);
        dqmc.step_for<RandomSource, Thread>(1); // Regression test for the Thread executor warnings

        auto& engine = dqmc.getHMC().getRoot();
        using Kinetic = OpenModel<T, 1, 1>;
        auto kinetic = Kinetic(1, 1);
        engine.template initMomentum<Kinetic, RandomSource>();

        const T prevE = engine.calcClassicalInternalEnergy(dqmc);
        engine.nve_step_for(Duration, kinetic, dqmc);
        const T curE = engine.calcClassicalInternalEnergy(dqmc);

        expect<RandomSource>(scalarNear(prevE, curE, 2E-4)); // Energy conserves
    }

    void green() {
        // Regression test for green's function; verify we fo not mix non-diagonal terms into the equal-time green's function
        constexpr T HoppingT = 1;
        constexpr T RepelU = 2;
        constexpr T Beta = 4;
        constexpr T ChemMu = RepelU * 0.5;
        constexpr int NumSiteX = 2;
        constexpr int NumSiteY = 2;
        constexpr int FreqDensity = 1;
        constexpr int NumWarmup = 256;
        constexpr int NumSample = NumWarmup * 16;

        const SquareLattice<2> lattice({NumSiteX, NumSiteY}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, ChemMu, 1);
        auto verify = [&](int maxBoson) {
            auto dqmc = FreqDQMC<Tc>(params, FreqDensity, maxBoson);
            dqmc.step_random<RandomSource>();
            std::ignore = dqmc.warmup<RandomSource>(NumWarmup);

            ScalarSampler<T> density(params, NumSample), doubleOccupy(params, NumSample);
            for (int i = 0; i < NumSample; ++i) {
                dqmc.step<RandomSource>();
                density.sample(dqmc.getGreens(), dqmc.getSign(), ScalarSampler<T>::Density);
                doubleOccupy.sample(dqmc.getGreens(), dqmc.getSign(), ScalarSampler<T>::DoubleOccupy);
            }
            expect<RandomSource>(scalarNear(density.getObserves().mean() / density.getSigns().mean(), T(1), 1E-10));
        };
        verify(1);
        verify(2 * FreqDQMC<Tc>::calcFreqCutoff(Beta, FreqDensity));
    }

    void berry() {
        const SquareLattice<Dim> lattice({2}, 1);
        {
            constexpr T HoppingT = 0;
            constexpr T RepelU = 0;
            const T beta = T::random_uniform<RandomSource>() * 8;
            const T chemMu = 0;
            HubbardParams<T> params(HoppingT, RepelU, lattice, beta, chemMu, 1);
            auto dqmc = FreqDQMC<Tc>(params, 1, 2 * FreqDQMC<Tc>::calcFreqCutoff(beta, 1));
            dqmc.getHMC().setTimeStep(T(1));
            dqmc.step_random<RandomSource>();
            dqmc.step<RandomSource>();
            expect<RandomSource>(dqmc.calcBerry().isZero()); // Berry is trivially zero if t = U = \mu = 0

            dqmc.setChemMu(T::random_uniform<RandomSource>() * 8 - 4);
            dqmc.step_random<RandomSource>();
            dqmc.step<RandomSource>();
            expect<RandomSource>(scalarNear(dqmc.calcBerry(), T(0), 1E-14));
        }
        {
            constexpr T HoppingT = 1;
            constexpr T RepelU = 1;
            const T beta = 0;
            const T chemMu = T::random_uniform<RandomSource>() * 8 - 4;
            HubbardParams<T> params(HoppingT, RepelU, lattice, beta, RepelU * 0.5 + chemMu, 1);
            auto dqmc = FreqDQMC<Tc>(params, 1, 2 * FreqDQMC<Tc>::calcFreqCutoff(beta, 1));
            dqmc.getHMC().setTimeStep(T(1));
            dqmc.step_random<RandomSource>();
            dqmc.step<RandomSource>();
            expect<RandomSource>(dqmc.calcBerry().isZero()); // Berry is trivially zero if beta is zero
        }
    }

    void correction() {
        // Test that FreqDQMC = ActionMatrix + MatsubaraTail
        constexpr T HoppingT = 1;
        constexpr T RepelU = 4;
        constexpr T Beta = 4;
        constexpr int NumSite = 3;
        constexpr int MaxBoson = 3;
        constexpr double Prec = 1E-10;
        const SquareLattice<Dim> lattice({NumSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, RepelU * T(0.5), 1);

        auto dqmc = FreqDQMC<Tc>(params, 1, MaxBoson);
        dqmc.getHMC().setTimeStep(T(1E-3));
        dqmc.step_random<RandomSource>();
        dqmc.step<RandomSource>();

        ActionMatrix<Tc> action(params, dqmc.getNumFreq(), MaxBoson);
        action.getAuxField() = dqmc.getAuxField();
        FullSolver<Tc> solver(action);
        std::ignore = solver.compute(action);
        MatsubaraTail<T> tail(params, dqmc.getNumFreq(), MaxBoson);
        for (int spin = 0; spin < 2; ++spin) {
            MatrixND<T> ref = solver.calcFreqSector(spin).reals() + tail.calcGreen(dqmc.getAuxField(), spin);
            expect<RandomSource>(matrixNear(dqmc.getGreens()[spin], ref, Prec));
        }
    }
}

int main() {
    conserve();
    green();
    berry();
    correction();
    return 0;
}
