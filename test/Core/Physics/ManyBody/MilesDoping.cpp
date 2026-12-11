/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Random/Random.h"
#include "Physica/Core/Physics/ManyBody/DQMC.h"
#include "Physica/Core/Physics/ManyBody/StaticDQMC.h"
#include "Physica/Core/Physics/ManyBody/MilesDoping.h"
#include "Test.h"

using namespace Physica;
using T = float64;
using RandomSource = Random<>;
constexpr T HoppingT = 1;
constexpr T RepelU = 4;
constexpr T Beta = 2;
constexpr int Dim = 2;
constexpr int NumSiteX = 2;
constexpr int NumSiteY = 2;
constexpr int NumSplit = Beta.toMachine() * 8;

namespace {
    void halfFilling() {
        // Test that a random initial chemical potential converges to half filling
        constexpr int NumSweep = 10000;
        const T chemMu = RepelU * T(0.5) + T::random_uniform<RandomSource>() * T(2) - T(1);
        const SquareLattice<Dim> lattice({NumSiteX, NumSiteY}, 1);
        HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, chemMu, NumSplit);
        auto dqmc = StaticDQMC<T>(params);
        dqmc.step_random<RandomSource>();
        auto dopant = MilesDoping<T>(T(1), NumSweep);
        const auto [mu, rho] = dopant.template solve<RandomSource>(T(1), chemMu, dqmc);
        expect<RandomSource>(abs(mu - RepelU * T(0.5)) < T(0.02));
        expect<RandomSource>(abs(rho - T(1)) < T(0.02));
    }

    void complex() {
        // Test that MilesDoping works for complex numbers
        using Tc = cfloat64;
        constexpr int NumSweep = 200;
        const SquareLattice<Dim, BoundaryCond::TBC> lattice({NumSiteX, NumSiteY}, 1, {0.5, 0.5});
        HubbardParams<Tc> params(HoppingT, RepelU, lattice, Beta, RepelU * 0.5, NumSplit);
        auto dqmc = DQMC<Tc>(params);
        dqmc.step_random<RandomSource>();
        auto dopant = MilesDoping<Tc>(T(1), NumSweep);
        const auto [mu, rho] = dopant.template solve<RandomSource>(T(1), RepelU * T(0.5), dqmc);
        expect<RandomSource>(T(-1) <= mu - RepelU * T(0.5) && mu - RepelU * T(0.5) <= T(1));
        expect<RandomSource>(rho.isFinite());
    }

    void doping() {
        // Test that a fixed chemical potential converges to a random target density
        constexpr int NumSweep = 10000;
        constexpr T chemMu = RepelU * T(0.5) - T(1);
        const T target = T(0.6) + T::random_uniform<RandomSource>() * T(0.3);
        const SquareLattice<Dim> lattice({NumSiteX, NumSiteY}, 1);
        HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, chemMu, NumSplit);
        auto dqmc = StaticDQMC<T>(params);
        dqmc.step_random<RandomSource>();
        auto dopant = MilesDoping<T>(T(1), NumSweep);
        const auto [mu, rho] = dopant.template solve<RandomSource>(target, chemMu, dqmc);
        expect<RandomSource>(mu.isFinite());
        expect<RandomSource>(abs(rho - target) < T(0.02));
    }
}

int main() {
    halfFilling();
    complex();
    doping();
    return 0;
}
