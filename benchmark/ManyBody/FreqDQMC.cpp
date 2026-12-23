/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Random/Random.h"
#include "Physica/Core/Physics/ManyBody/FreqDQMC.h"
#include "Benchmark.h"

using namespace Physica;
using T = float64;
using Tc = cfloat64;
using RandomSource = Random<MCG, std::mt19937::default_seed>;
constexpr int Dim = 2;
constexpr T HoppingT = 1;
constexpr T RepelU = 4;
constexpr T Beta = 8;
constexpr int NumSiteX = 4;
constexpr int NumSiteY = 4;
constexpr int NumSplit = Beta.toMachine() * 8;
constexpr T StepSize = 1.9222690366043125; // Hardcoding it keeps the 1000-step warmup out of the state loop.

namespace {
    void kernel(benchmark::State& state) {
        RandomSource::getInstance().reseed();

        const SquareLattice<Dim> lattice({NumSiteX, NumSiteY}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, RepelU * 0.5, NumSplit);
        auto dqmc = FreqDQMC<Tc>(params, 2, 2 * FreqDQMC<Tc>::calcFreqCutoff(Beta, 2));
        dqmc.step_random<RandomSource>();
        dqmc.getHMC().setTimeStep(StepSize);
        for (auto _ : state) {
            PHYSICA_BENCH(dqmc.step<RandomSource>(););
            benchmark::DoNotOptimize(dqmc);
        }
    }

    void banded_beta(benchmark::State& state) {
        RandomSource::getInstance().reseed();

        constexpr int MaxBoson = 4;
        constexpr int FreqDensity = 2;
        const T beta = T(state.range(0));
        const SquareLattice<Dim> lattice({NumSiteX, NumSiteY}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, beta, RepelU * 0.5, NumSplit);
        const int numFreq = FreqDQMC<Tc>::calcFreqCutoff(beta, T(FreqDensity));
        if (1 >= MaxBoson || 2 * MaxBoson > numFreq)
            state.SkipWithError("[Error]: Benchmark must exercise the banded route");

        auto dqmc = FreqDQMC<Tc>(params, FreqDensity, MaxBoson);
        dqmc.step_random<RandomSource>();
        dqmc.getHMC().setTimeStep(StepSize);
        for (auto _ : state) {
            PHYSICA_BENCH(dqmc.step<RandomSource>(););
            benchmark::DoNotOptimize(dqmc);
        }
        state.SetComplexityN(state.range(0));
    }

    void banded_boson(benchmark::State& state) {
        RandomSource::getInstance().reseed();

        constexpr T FixedBeta = 4;
        constexpr int FreqDensity = 8;
        const int maxBoson = int(state.range(0));
        const SquareLattice<Dim> lattice({NumSiteX, NumSiteY}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, FixedBeta, RepelU * 0.5, NumSplit);
        const int numFreq = FreqDQMC<Tc>::calcFreqCutoff(FixedBeta, T(FreqDensity));
        if (1 >= maxBoson || 2 * maxBoson > numFreq)
            state.SkipWithError("[Error]: Benchmark must exercise the banded route");

        auto dqmc = FreqDQMC<Tc>(params, FreqDensity, maxBoson);
        dqmc.step_random<RandomSource>();
        dqmc.getHMC().setTimeStep(StepSize);
        for (auto _ : state) {
            PHYSICA_BENCH(dqmc.step<RandomSource>(););
            benchmark::DoNotOptimize(dqmc);
        }
        state.SetComplexityN(state.range(0));
    }

    void banded_site(benchmark::State& state) {
        RandomSource::getInstance().reseed();

        constexpr int MaxBoson = 4;
        constexpr int FreqDensity = 2;
        const auto length = size_t(state.range(0));
        const SquareLattice<Dim> lattice({length, length}, 1);
        const HubbardParams<T> params(HoppingT, RepelU, lattice, Beta, RepelU * 0.5, NumSplit);
        const int numFreq = FreqDQMC<Tc>::calcFreqCutoff(Beta, T(FreqDensity));
        if (1 >= MaxBoson || 2 * MaxBoson > numFreq)
            state.SkipWithError("[Error]: Benchmark must exercise the banded route");

        auto dqmc = FreqDQMC<Tc>(params, FreqDensity, MaxBoson);
        dqmc.step_random<RandomSource>();
        dqmc.getHMC().setTimeStep(StepSize);
        for (auto _ : state) {
            PHYSICA_BENCH(dqmc.step<RandomSource>(););
            benchmark::DoNotOptimize(dqmc);
        }
        state.SetComplexityN(params.getNumSite());
    }
}

BENCHMARK(kernel)->Name("FreqDQMC");
BENCHMARK(banded_beta)->Name("FreqDQMC banded beta")->Arg(8)->Arg(16)->Arg(32)->Arg(64)->Complexity(benchmark::oN);
BENCHMARK(banded_boson)->Name("FreqDQMC banded maxBoson")->Arg(2)->Arg(4)->Arg(8)->Arg(16)->Complexity(benchmark::oNSquared);
BENCHMARK(banded_site)->Name("FreqDQMC banded site")->Arg(3)->Arg(4)->Arg(5)->Arg(6)->Complexity(benchmark::oNCubed);
