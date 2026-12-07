/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Physics/MD/ForceModel/Q_TIP4P.h"
#include "Physica/Core/Physics/MD/ForceModel/Ewald/Ewald.h"
#include "Physica/Core/Physics/MD/KineticModel/FreeModel.h"
#include "Physica/Core/Physics/MD/RPMD.h"
#include "Physica/Core/Physics/MD/Thermostat/DoubleThermo.h"
#include "Physica/Core/Physics/SolidState/CrystalCell.h"
#include "Benchmark.h"

using namespace Physica;
using T = float64;
using KineticModel = FreeModel<T, 3, Physica::Dynamic, RPMDIntegrator::Exact>;
using ForceModel = Q_TIP4P<T, Ewald<T>>;
using ThermoType = DoubleThermo<KineticModel>;
using RandomSource = Random<MCG, std::mt19937::default_seed>;
constexpr size_t numReplica = 32;
constexpr size_t numContract = 8;
constexpr double temperatureT = PhyConst<AU>::kToTemperature(298);
constexpr double thermostatTime = PhyConst<AU>::secondToTime(100 * 1E-15);
constexpr double timeStep = PhyConst<AU>::secondToTime(1E-15) * 0.1;
constexpr double pair_cutoff = PhyConst<AU>::angstromToBohr(9);
constexpr double massMoleculeInSI = PhyConst<SI>::atomMass(1) * 2 + PhyConst<SI>::atomMass(8);

namespace {
    Vector3D<T> randomVector() {
        const T theta(T::random_uniform<RandomSource>() * MathConst<T>::pi);
        const T phi(T::random_uniform<RandomSource>() * MathConst<T>::pi * 2);
        Vector3D<T> result{cos(phi) * sin(theta), sin(phi) * sin(theta), cos(theta)};
        result *= T(ForceModel::equalR);
        return result;
    }

    MDCell<T> makeSystem(unsigned int cellSize) {
        using CrystalCellType = CrystalCell<T>;
        constexpr size_t MoleculePerCell = 4;
        constexpr size_t maxIndexH = MoleculePerCell * 2;
        constexpr size_t maxIndexO = MoleculePerCell * 3;
        constexpr size_t numAtom = MoleculePerCell * 3;

        T cellVolume = ((MoleculePerCell * massMoleculeInSI * 1000 / 0.997) * 1E-6) / (PhyConst<SI>::bohrRadius * PhyConst<SI>::bohrRadius * PhyConst<SI>::bohrRadius);
        const T latticeFactor(cbrt(cellVolume));
        CrystalCellType::LatticeMatrix lattice = CrystalCellType::LatticeMatrix::identity(3);
        lattice *= latticeFactor;

        CrystalCellType::PositionMatrix pos(numAtom, 3);
        for (size_t i = 0; i < MoleculePerCell; ++i) {
            auto posO = pos.row(i + maxIndexH);
            if (i == 0) {
                posO[0] = 0;
                posO[1] = 0;
                posO[2] = 0;
            }
            if (i == 1) {
                posO[0] = latticeFactor * 0.5;
                posO[1] = latticeFactor * 0.5;
                posO[2] = 0;
            }
            if (i == 2) {
                posO[0] = latticeFactor * 0.5;
                posO[1] = 0;
                posO[2] = latticeFactor * 0.5;
            }
            if (i == 3) {
                posO[0] = 0;
                posO[1] = latticeFactor * 0.5;
                posO[2] = latticeFactor * 0.5;
            }
            auto posH1 = pos.row(2 * i);
            auto posH2 = pos.row(2 * i + 1);
            posH1 = posO + randomVector();
            posH2 = posO + randomVector();
        }

        CrystalCellType::AtomicArray atomicNumbers(numAtom);
        for (size_t i = 0; i < maxIndexH; ++i)
            atomicNumbers[i] = 1;
        for (size_t i = maxIndexH; i < maxIndexO; ++i)
            atomicNumbers[i] = 8;

        CrystalCellType cell({std::move(lattice), std::move(pos), CrystalCellType::Type::Cartesian}, std::move(atomicNumbers));
        cell.toSuperCell(cellSize, cellSize, cellSize);
        return MDCell<T>(std::move(cell));
    }

    void bench(benchmark::State& state) {
        RandomSource::getInstance().reseed();

        auto cell = makeSystem(2);
        ForceModel::sortPosition(cell);
        ForceModel forceModel(cell, pair_cutoff, {});
        KineticModel kineticModel(temperatureT, numReplica);
        const ThermoType thermo(temperatureT, thermostatTime);
        RPMD<T> rpmd(std::move(cell), numReplica, numContract, temperatureT, timeStep);
        rpmd.initMomentum<KineticModel, RandomSource>();
        for (auto _ : state)
            PHYSICA_BENCH(rpmd.nve_step<Sequential>(kineticModel, forceModel));
    }
}

BENCHMARK(bench)->Name("Q_TIP4P");
