/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <algorithm>
#include <utility>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixProduct/BatchedGEMM.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/DenseLU.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/DiffDenseTensor.h"
#include "Physica/Core/Utils/Container/ArrayND.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Parallel/Algorithm/Sequential.h"
#include "Physica/Core/Parallel/Algorithm/Thread.h"
#include "SolverCache.h"
#include "ActionMatrix.h"
#include "MatsubaraTail.h"

namespace Physica {
    template<Scalar T>
    class BandedSolver {
        static_assert(T::isComplex(), "[Error]: Expect complex scalar");
        using This = BandedSolver<T>;
        using Tr = T::RealType;
        using dfloat = Diff<T, DiffMode::Reverse, 1>;

        constexpr static size_t NumSpin = 2;
    private:
        MatsubaraTail<Tr> tail;
        Array<MatrixND<Tr>, NumSpin> tailGreens;
        Array<MatrixND<T>, NumSpin> tailForces;

        SolverCache<T> cache;
        size_t numUpper = 0;
        MatrixND<T> hopping;
        Array2D<DenseLU<T, true>> lus; // Pivoting is required for fp32 det/sign stability

        DenseTensor<dfloat, 5> band;
        DenseTensor<dfloat, 5> mult;
        Array<BatchedGEMM<T>, NumSpin> gemms;
        Array<bool, NumSpin> reversed;
    public:
        BandedSolver() = default;
        explicit BandedSolver(const ActionMatrix<T>& action);
        BandedSolver(const This&) = default;
        BandedSolver(This&&) noexcept = default;
        ~BandedSolver() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        [[nodiscard]] std::pair<Tr, T> compute(const ActionMatrix<T>& action);
        [[nodiscard]] const auto& calcFreqSector(int spin);
        [[nodiscard]] auto calcForceSector(int spin);
        [[nodiscard]] Tr calcBerrySector(const ActionMatrix<T>& action, int spin);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumFreq2() const noexcept { return band.getShape()[1]; }
    private:
        template<ExecutePolicy P>
        void assemble(const ActionMatrix<T>& action);
        [[nodiscard]] std::pair<Tr, T> factorize(int spin, int freq);
        void reverse(int spin);
        template<class A, class B, class C>
        void bgemm(BatchedGEMM<T>& gemm, const A& a, const B& b, C&& c, size_t batchSize, std::ptrdiff_t batchStrideA, std::ptrdiff_t batchStrideB, std::ptrdiff_t batchStrideC, T alpha, T beta);
    };

    template<Scalar T>
    BandedSolver<T>::BandedSolver(const ActionMatrix<T>& action)
            : tail(StaticAction<Tr>(action.getParams()), action.getNumFreq(), action.getMaxBoson())
            , tailGreens(NumSpin, action.getNumSite())
            , tailForces(NumSpin, action.getMaxBoson(), action.getNumSite())
            , cache(action)
            , numUpper(cache.maxBoson - 1)
            , hopping(action.getHoppingMatrix() * action.getBeta())
            , lus(NumSpin, action.getNumFreq() * 2, cache.numSite)
            , band(Index5D{NumSpin, size_t(action.getNumFreq() * 2), size_t(2 * cache.maxBoson - 1), size_t(cache.numSite), size_t(cache.numSite)}, T(0))
            , mult(Index5D{NumSpin, size_t(action.getNumFreq() * 2), numUpper == 0 ? size_t(1) : numUpper, size_t(cache.numSite), size_t(cache.numSite)}, T(0))
            , reversed(Array<bool, NumSpin>::zeros(NumSpin)) {
        assert(1 <= cache.maxBoson && cache.maxBoson <= action.getNumFreq() * 2 && "[Error]: Invalid band width");
    }

    template<Scalar T>
    auto BandedSolver<T>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }
    /**
     * TODO: Bunch-Kaufman (symmetric indefinite) factorization to pivot the band, not only the diagonal blocks.
     * Physica has no such factorization, so the band is eliminated with the diagonal blocks alone pivoted.
     */
    template<Scalar T>
    template<ExecutePolicy P>
    auto BandedSolver<T>::compute(const ActionMatrix<T>& action) -> std::pair<Tr, T> {
        band.grads().zeros();
        mult.grads().zeros();
        assemble<P>(action);

        const auto& matsubara = action.getMatsubara().diag();
        Array<MatrixND<Tr>, NumSpin> lnDetStatic;
        for (size_t spin = 0; spin < NumSpin; ++spin)
            lnDetStatic[spin] = tail.calcLnDetStatic(action.getAuxField(), int(spin), matsubara);

        Vector2D<Tr> lnAbsDets;
        Vector2D<T> signs;
        parallel_for<P>([&](size_t spin) {
            const size_t numFreq2 = getNumFreq2();
            const size_t maxBoson = cache.maxBoson;
            const size_t numSite = cache.numSite;
            Tr lnAbsDet = Tr(0);
            T sign = T(1);

            for (size_t freq = 0; freq < numFreq2; ++freq) {
                const auto [blockLnAbsDet, blockSign] = factorize(int(spin), int(freq));
                lnAbsDet += blockLnAbsDet - lnDetStatic[spin].row(freq).sum();
                sign *= blockSign;

                const size_t numShift = std::min(maxBoson - 1, numFreq2 - 1 - freq);
                if (numShift == 0)
                    continue;

                auto& lu = lus[spin, freq];
                MatrixND<T> buffer = lu.inv();
                auto& inv = lu.getMatrixLU();
                inv = std::move(buffer);
                const size_t blockSize = numSite * numSite;
                auto&& firstLower = band.slice(spin, freq + 1, numUpper - 1, var(), var()).values();
                auto&& firstMult = mult.slice(spin, freq, 0, var(), var()).values();
                bgemm(gemms[spin], firstLower, inv, firstMult, numShift, std::ptrdiff_t((2 * maxBoson - 2) * blockSize), 0, std::ptrdiff_t(blockSize), T(1), T(0));

                for (size_t rowDelta = 1; rowDelta <= numShift; ++rowDelta) {
                    const size_t row = freq + rowDelta;
                    auto&& multiplier = mult.slice(spin, freq, rowDelta - 1, var(), var()).values();
                    auto&& firstUpper = band.slice(spin, freq, numUpper + 1, var(), var()).values();
                    auto&& firstTarget = band.slice(spin, row, numUpper + 1 - rowDelta, var(), var()).values();
                    bgemm(gemms[spin], multiplier, firstUpper, firstTarget, numShift, 0, std::ptrdiff_t(blockSize), std::ptrdiff_t(blockSize), T(-1), T(1));
                }
            }
            lnAbsDets[spin] = lnAbsDet;
            signs[spin] = sign;
        }, NumSpin).wait();
        cache.invalidate();
        reversed.zeros();

        Tr lnAbsDet = lnAbsDets.sum();
        const auto& auxField = action.getAuxField();
        for (int spin : {0, 1}) {
            lnAbsDet += tail.calcLnDet(auxField, spin);
            tailGreens[spin] = tail.calcGreen(auxField, spin);
            tailForces[spin] = tail.calcForce(auxField, spin);
        }
        return {lnAbsDet, signs.prod()};
    }

    template<Scalar T>
    const auto& BandedSolver<T>::calcFreqSector(int spin) {
        if (!cache.isFreqValid(spin)) {
            reverse(spin);

            const size_t numFreq2 = getNumFreq2();
            auto& target = cache.getFreqSectors()[spin];
            target.zeros();
            for (size_t freq = 0; freq < numFreq2; ++freq)
                target += band.slice(spin, freq, numUpper, var(), var()).grads().transpose();
            target.reals() += tailGreens[spin];
            cache.markFreqValid(spin);
        }
        return cache.getFreqSectors()[spin];
    }

    template<Scalar T>
    auto BandedSolver<T>::calcForceSector(int spin) {
        auto& sectors = cache.getForceSectors();
        if (!cache.isForceValid(spin)) {
            reverse(spin);

            const size_t numFreq2 = getNumFreq2();
            const size_t maxBoson = cache.maxBoson;
            for (size_t delta = 0; delta < maxBoson; ++delta) {
                auto target = sectors.fiber(spin, delta, var());
                target.zeros();
                if (delta == 0) {
                    for (size_t row = 0; row < numFreq2; ++row)
                        target.reals() += band.slice(spin, row, numUpper, var(), var()).grads().diag().reals();
                }
                else {
                    for (size_t row = 0; row + delta < numFreq2; ++row)
                        target += band.slice(spin, row, numUpper + delta, var(), var()).grads().diag();
                    for (size_t row = delta; row < numFreq2; ++row)
                        target += band.slice(spin, row, numUpper - delta, var(), var()).grads().diag().conjugate();
                }
            }

            const Tr factor = spin == 0 ? 1 : -1;
            for (size_t delta = 0; delta < maxBoson; ++delta)
                sectors.fiber(spin, delta, var()) += tailForces[spin].row(delta) * factor;
            cache.markForceValid(spin);
        }
        return sectors.slice(size_t(spin), var(), var());
    }

    template<Scalar T>
    auto BandedSolver<T>::calcBerrySector(const ActionMatrix<T>& action, int spin) -> Tr {
        reverse(spin);

        const size_t numSite = cache.numSite;
        const size_t numFreq2 = getNumFreq2();
        const auto& omega = action.getMatsubara().diag();
        Tr result = Tr(0);
        for (size_t freq = 0; freq < numFreq2; ++freq) {
            auto&& invBlock = band.slice(spin, freq, numUpper, var(), var()).grads();
            Tr traceIm = Tr(0);
            for (size_t site = 0; site < numSite; ++site)
                traceIm += invBlock[site, site].imag();
            result += omega[freq] * traceIm;
        }
        return result;
    }

    template<Scalar T>
    void BandedSolver<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        tail.swap(obj.tail);
        tailGreens.swap(obj.tailGreens);
        tailForces.swap(obj.tailForces);
        cache.swap(obj.cache);
        std::swap(numUpper, obj.numUpper);
        hopping.swap(obj.hopping);
        lus.swap(obj.lus);
        band.swap(obj.band);
        mult.swap(obj.mult);
        gemms.swap(obj.gemms);
        reversed.swap(obj.reversed);
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void BandedSolver<T>::assemble(const ActionMatrix<T>& action) {
        const size_t numFreq2 = getNumFreq2();
        const auto& auxField = action.getAuxField();
        const Tr shift = action.getBeta() * fma(action.getRepelU(), Tr(-0.5), action.getChemMu());
        parallel_for<P>([this, &action, &auxField, numFreq2, shift](size_t spin) {
            const Tr factor = Tr(spin == 0 ? 1 : -1);
            for (size_t freq = 0; freq < numFreq2; ++freq) {
                auto block = band.slice(spin, freq, numUpper, var(), var()).values();
                block = hopping;
                block.diag().reals() += factor * auxField.row(0).reals() - shift;
                block.diag().imags() += action.getMatsubara().diag()[freq];
                for (size_t delta = 1; delta <= numUpper; ++delta) {
                    const size_t col = freq + delta;
                    if (col >= numFreq2)
                        break;
                    auto&& upper = band.slice(spin, freq, delta + numUpper, var(), var()).values();
                    upper.zeros();
                    upper.diag() = factor * auxField.row(delta).conjugate();
                    auto&& lower = band.slice(spin, col, numUpper - delta, var(), var()).values();
                    lower.zeros();
                    lower.diag() = factor * auxField.row(delta);
                }
            }
        }, NumSpin).wait();
    }

    template<Scalar T>
    auto BandedSolver<T>::factorize(int spin, int freq) -> std::pair<Tr, T> {
        auto& lu = lus[spin, freq];
        lu.compute(band.slice(spin, freq, numUpper, var(), var()).values());
        return {lu.lnAbsDet(), lu.sgndet()};
    }

    template<Scalar T>
    void BandedSolver<T>::reverse(int spin) {
        if (reversed[spin])
            return;
        const size_t numFreq2 = getNumFreq2();
        const size_t numSite = cache.numSite;
        MatrixND<T> accum(numSite);
        for (size_t freq = numFreq2; freq > 0;) {
            freq -= 1;

            auto&& diagGrad = band.slice(spin, freq, numUpper, var(), var()).grads();
            const size_t maxShift = std::min(numUpper, numFreq2 - 1 - freq);
            if (maxShift == 0) {
                diagGrad = lus[spin, freq].inv().transpose();
                continue;
            }

            const MatrixND<T>& inv = lus[spin, freq].getMatrixLU();
            accum.zeros();
            for (size_t rowDelta = maxShift; rowDelta > 0; --rowDelta) {
                const size_t row = freq + rowDelta;
                auto multiplier = mult.slice(spin, freq, rowDelta - 1, var(), var());
                for (size_t colDelta = maxShift; colDelta > 0; --colDelta) {
                    auto upper = band.slice(spin, freq, numUpper + colDelta, var(), var());
                    auto schurGrad = band.slice(spin, row, numUpper + colDelta - rowDelta, var(), var()).grads();
                    (multiplier * upper).reverse(-schurGrad);
                }
                auto&& lowerGrad = band.slice(spin, row, numUpper - rowDelta, var(), var()).grads();
                lowerGrad = multiplier.grads() * inv.transpose();
                accum += multiplier.values().transpose() * lowerGrad;
            }
            diagGrad = inv.transpose() - accum;
        }
        reversed[spin] = true;
    }

    template<Scalar T>
    template<class A, class B, class C>
    void BandedSolver<T>::bgemm(BatchedGEMM<T>& gemm, const A& a, const B& b, C&& c, size_t batchSize, std::ptrdiff_t batchStrideA, std::ptrdiff_t batchStrideB, std::ptrdiff_t batchStrideC, T alpha, T beta) {
        gemm.reshape(a, b, c);
        gemm.resize(batchSize);
        gemm.batch(0, a, b, c);
        gemm.compute(batchStrideA, batchStrideB, batchStrideC, alpha, beta);
    }
}
