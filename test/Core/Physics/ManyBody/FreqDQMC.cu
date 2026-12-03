/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Physics/ManyBody/FreqDQMC.cuh"
#include "Physica/Core/Physics/MC/HamiltonMC.h"
#include "Test.h"

using namespace Physica;
using T = float32;
using Tc = cfloat32;
using RandomSource = Random<>;
constexpr int Dim = 1;
constexpr T StepSize = 1E-3;
constexpr T Duration = 1; // Smaller than host as it too slow

namespace {
    void hostDeviceCross() {
        constexpr T HoppingT = 1;
        constexpr T RepelU = MathConst<T>::pi;
        constexpr T Beta = MathConst<T>::e;
        const size_t numSite = Array<int, 2>{2, 3}.select<RandomSource>();
        const int freqDensity = Array<int, 2>{0, 1}.select<RandomSource>();

        const SquareLattice<Dim> lattice({numSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, RepelU * 0.5, 1);
        auto dqmcH = FreqDQMC<Tc>(params, freqDensity, 2 * ElasticDQMC<T>::calcFreqCutoff(Beta, freqDensity));
        auto dqmcD = device_obj<FreqDQMC<Tc>>(params, freqDensity, 2 * ElasticDQMC<T>::calcFreqCutoff(Beta, freqDensity));
        dqmcH.step_random<RandomSource>();

        VectorND<T> pos(dqmcH.getAuxField().getSize() * 2);
        pos.read(dqmcH.getAuxField().flatten());
        {
            auto potH = dqmcH.potentialV(pos);
            auto potD = dqmcD.potentialV(pos);
            expect<RandomSource>(scalarNear(potH, potD, 1E-5));
        }
        {
            VectorND<T> forceH, forceD;
            forceH.resize(pos);
            forceD.resize(pos);
            dqmcH.forceAsync(pos, forceH);
            dqmcD.forceAsync(pos, forceD);
            expect<RandomSource>(vectorNear(forceH, forceD, 1E-3));
        }
    }

    void conserve() {
        constexpr T HoppingT = 1;
        constexpr T RepelU = MathConst<T>::pi;
        constexpr T Beta = MathConst<T>::e;
        const size_t numSite = Array<int, 2>{2, 3}.select<RandomSource>();
        const int freqDensity = Array<int, 2>{0, 1}.select<RandomSource>();

        const SquareLattice<Dim> lattice({numSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, RepelU * 0.5, 1);
        auto dqmc = device_obj<FreqDQMC<Tc>>(params, freqDensity, 2 * ElasticDQMC<T>::calcFreqCutoff(Beta, freqDensity));
        dqmc.getHMC().setTimeStep(StepSize);
        dqmc.step_for<RandomSource>(1);

        auto& engine = dqmc.getHMC().getRoot();
        using Kinetic = OpenModel<T, 1, 1>;
        auto kinetic = Kinetic(1, 1);
        engine.template initMomentum<Kinetic, RandomSource>();

        const T prevE = engine.calcClassicalInternalEnergy(dqmc);
        engine.nve_step_for(Duration, kinetic, dqmc);
        const T curE = engine.calcClassicalInternalEnergy(dqmc);
        expect<RandomSource>(scalarNear(prevE, curE, 1E-4)); // Energy conserves
    }

    void elastic() {
        // ElasticDQMC is exact for the U = 0
        constexpr T HoppingT = 1;
        constexpr T RepelU = 0;
        constexpr T Beta = MathConst<T>::e;
        constexpr int NumSite = 3;
        constexpr int FreqDensity = 1;
        const T chemMu = T::random_uniform<RandomSource>() * 2 - 1;

        const SquareLattice<Dim> lattice({NumSite}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, chemMu, 1);
        auto dqmc = device_obj<FreqDQMC<Tc>>(params, FreqDensity, 2 * ElasticDQMC<T>::calcFreqCutoff(Beta, FreqDensity));
        dqmc.getHMC().setTimeStep(T(1));
        dqmc.step_random<RandomSource>();
        dqmc.step<RandomSource>();

        ElasticDQMC<T> exact(params, FreqDensity);
        exact.step_random<RandomSource>();
        for (int spin : {0, 1})
            expect<RandomSource>(matrixNear(dqmc.getGreens()[spin], exact.getGreens()[spin], 1E-3));
    }

    void berry() {
        const SquareLattice<2> lattice({2, 2}, 1);
        {
            constexpr T HoppingT = 0;
            constexpr T RepelU = 0;
            const T beta = T::random_uniform<RandomSource>() * 8;
            HubbardParams<T> params(HoppingT, RepelU, lattice, beta, RepelU * 0.5, 1);

            auto dqmc = device_obj<FreqDQMC<Tc>>(params, 1, 2 * ElasticDQMC<T>::calcFreqCutoff(beta, 1));
            dqmc.getHMC().setTimeStep(T(1));
            dqmc.step_random<RandomSource>();
            dqmc.step<RandomSource>();
            expect<RandomSource>(dqmc.calcBerry().isZero());

            params.setChemMu(T::random_uniform<RandomSource>() * 8 - 4);
            dqmc.step_random<RandomSource>();
            dqmc.step<RandomSource>();
            expect<RandomSource>(scalarNear(dqmc.calcBerry(), T(0), 1E-5));
        }
        {
            constexpr T HoppingT = 1;
            constexpr T RepelU = 1;
            const T beta = 0;
            const T chemMu = T::random_uniform<RandomSource>() * 8 - 4;
            HubbardParams<T> params(HoppingT, RepelU, lattice, beta, RepelU * 0.5 + chemMu, 1);
            auto dqmc = device_obj<FreqDQMC<Tc>>(params, 1, 2 * ElasticDQMC<T>::calcFreqCutoff(beta, 1));
            dqmc.getHMC().setTimeStep(T(1));
            dqmc.step_random<RandomSource>();
            dqmc.step<RandomSource>();
            expect<RandomSource>(dqmc.calcBerry().isZero()); // Berry is trivially zero if beta is zero
        }
    }
}

int main() {
    hostDeviceCross();
    conserve();
    elastic();
    berry();
    return 0;
}
