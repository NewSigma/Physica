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

namespace Physica {
    template<Scalar T>
    class FullSolver {
        static_assert(T::isComplex(), "[Error]: Expect complex scalar");
        using This = FullSolver<T>;
        using Tr = T::RealType;
        constexpr static size_t NumSpin = 2;
    private:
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
        [[nodiscard]] auto calcForceSector(int spin, int freq);
        [[nodiscard]] Tr calcBerrySector(const ActionMatrix<T>& action_, int spin);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumFreq2() const noexcept { return lus[0].getOrder() / cache.numSite; }
    };

    template<Scalar T>
    FullSolver<T>::FullSolver(const ActionMatrix<T>& action_)
            : cache(action_)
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
        Vector2D<Tr> lnAbsDets;
        Vector2D<T> signs;
        parallel_for<P>([this, &action_, &flipped, &lnAbsDets, &signs](size_t spin) {
            const ActionMatrix<T>& spinAction = spin == 0 ? action_ : flipped;
            spinAction.assign(lus[spin].getMatrixLU());
            lus[spin].compute();
            lnAbsDets[spin] = lus[spin].lnAbsDet();
            signs[spin] = lus[spin].sgndet();
        }, NumSpin)
            .wait();
        cache.invalidate();
        return {lnAbsDets.sum(), signs.prod()};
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
            cache.markFreqValid(spin);
        }
        return cache.getFreqSectors()[spin];
    }

    template<Scalar T>
    auto FullSolver<T>::calcForceSector(int spin, int freq) {
        assert(0 <= freq && freq < cache.maxBoson && "[Error]: Invalid frequency");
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
            cache.markForceValid(spin);
        }
        return sectors.fiber(size_t(spin), size_t(freq), var());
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
        cache.swap(obj.cache);
        lus.swap(obj.lus);
    }
}
