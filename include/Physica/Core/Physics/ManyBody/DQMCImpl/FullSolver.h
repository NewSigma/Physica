/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <utility>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/DenseLU.h"
#include "Physica/Core/Utils/Container/Array.h"
#include "Physica/Core/Parallel/Algorithm/Sequential.h"
#include "Physica/Core/Parallel/Algorithm/Thread.h"
#include "SolverCache.h"
#include "ActionMatrix.h"
#include "MatsubaraTail.h"

namespace Physica {
    template<Scalar T>
    class FullSolver {
        static_assert(T::isComplex(), "[Error]: Expect complex scalar");
        using This = FullSolver<T>;
        using Tr = T::RealType;
        constexpr static size_t NumSpin = 2;
    private:
        MatsubaraTail<Tr> tail;
        Array<MatrixND<Tr>, NumSpin> tailGreens;
        Array<MatrixND<T>, NumSpin> tailForces;

        SolverCache<T> cache;
        Array<DenseLU<T, true>, NumSpin> lus; // Pivoting is required for fp32 det/sign stability
    public:
        FullSolver() = default;
        explicit FullSolver(const ActionMatrix<T>& action_);
        FullSolver(const This&) = default;
        FullSolver(This&&) noexcept = default;
        ~FullSolver() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        [[nodiscard]] std::pair<Tr, T> compute(const ActionMatrix<T>& action_);
        [[nodiscard]] const DenseMatrix<T>& calcFreqSector(int spin);
        [[nodiscard]] auto calcForceSector(int spin);
        [[nodiscard]] Tr calcBerrySector(const ActionMatrix<T>& action_, int spin);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumFreq2() const noexcept { return lus[0].getOrder() / cache.numSite; }
    };

    template<Scalar T>
    FullSolver<T>::FullSolver(const ActionMatrix<T>& action_)
            : tail(StaticAction<Tr>(action_.getParams()), action_.getNumFreq(), action_.getMaxBoson())
            , tailGreens(NumSpin, action_.getNumSite())
            , tailForces(NumSpin, action_.getMaxBoson(), action_.getNumSite())
            , cache(action_)
            , lus(NumSpin, action_.getOrder()) {}

    template<Scalar T>
    auto FullSolver<T>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto FullSolver<T>::compute(const ActionMatrix<T>& action_) -> std::pair<Tr, T> {
        ActionMatrix<T> flipped = action_;
        flipped.flip();

        const auto& omegas = action_.getMatsubara().diag();
        Array<MatrixND<Tr>, NumSpin> lnDetStatic;
        for (size_t spin = 0; spin < NumSpin; ++spin)
            lnDetStatic[spin] = tail.calcLnDetStatic(action_.getAuxField(), int(spin), omegas);

        Vector2D<Tr> lnAbsDets;
        Vector2D<T> signs;
        parallel_for<P>([&](size_t spin) {
            const ActionMatrix<T>& spinAction = spin == 0 ? action_ : flipped;
            spinAction.assign(lus[spin].getMatrixLU());
            lus[spin].compute();
            lnAbsDets[spin] = (ln(abs(lus[spin].getMatrixLU().diag())) - lnDetStatic[spin].flatten()).sum();
            signs[spin] = lus[spin].sgndet();
        }, NumSpin).wait();
        cache.invalidate();

        Tr lnAbsDet = lnAbsDets.sum();
        const auto& auxField = action_.getAuxField();
        for (int spin : {0, 1}) {
            tailGreens[spin] = tail.calcGreen(auxField, spin);
            tailForces[spin] = tail.calcForce(auxField, spin);
            lnAbsDet += tail.calcLnDet(auxField, spin);
        }
        return {lnAbsDet, signs.prod()};
    }

    template<Scalar T>
    auto FullSolver<T>::calcFreqSector(int spin) -> const DenseMatrix<T>& {
        if (!cache.isFreqValid(spin)) {
            const MatrixND<T> inv = lus[spin].inv();
            const int numSite = cache.numSite;
            const int numFreq2 = getNumFreq2();
            auto& target = cache.getFreqSectors()[spin];
            target.zeros();
            for (int site1 = 0; site1 < numSite; ++site1)
                for (int site2 = 0; site2 < numSite; ++site2)
                    target[site1, site2] += inv.block(site1 * numFreq2, numFreq2, site2 * numFreq2, numFreq2).diag().sum();
            target.reals() += tailGreens[spin];
            cache.markFreqValid(spin);
        }
        return cache.getFreqSectors()[spin];
    }

    template<Scalar T>
    auto FullSolver<T>::calcForceSector(int spin) {
        auto& sectors = cache.getForceSectors();
        if (!cache.isForceValid(spin)) {
            const MatrixND<T> inv = lus[spin].inv();
            const int numSite = cache.numSite;
            const int numFreq2 = getNumFreq2();
            const int maxBoson = cache.maxBoson;
            for (int delta = 0; delta < maxBoson; ++delta) {
                auto target = sectors.fiber(size_t(spin), size_t(delta), var());
                target.zeros();
                for (int site = 0; site < numSite; ++site) {
                    const MatrixND<T> block = inv.block(site * numFreq2, numFreq2, site * numFreq2, numFreq2).transpose();
                    if (delta == 0)
                        target[site] = block.diag().sum().real();
                    else
                        target[site] = block.diag(delta).sum() + block.diag(-delta).conjugate().sum();
                }
            }

            const Tr factor = spin == 0 ? Tr(1) : Tr(-1);
            for (int delta = 0; delta < maxBoson; ++delta)
                sectors.fiber(size_t(spin), size_t(delta), var()) += tailForces[spin].row(delta) * factor;
            cache.markForceValid(spin);
        }
        return sectors.slice(size_t(spin), var(), var());
    }

    template<Scalar T>
    auto FullSolver<T>::calcBerrySector(const ActionMatrix<T>& action_, int spin) -> Tr {
        const MatrixND<T> inv = lus[spin].inv();
        const size_t numSite = cache.numSite;
        const size_t numFreq2 = getNumFreq2();
        const auto& omega = action_.getMatsubara().diag();
        Tr result = Tr(0);
        for (size_t site = 0; site < numSite; ++site) {
            const size_t offset = site * numFreq2;
            for (size_t freq = 0; freq < numFreq2; ++freq)
                result += omega[freq] * inv[offset + freq, offset + freq].imag();
        }
        return result;
    }

    template<Scalar T>
    void FullSolver<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        tail.swap(obj.tail);
        tailGreens.swap(obj.tailGreens);
        tailForces.swap(obj.tailForces);
        cache.swap(obj.cache);
        lus.swap(obj.lus);
    }
}
