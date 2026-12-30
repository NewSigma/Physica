/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "FullSolver.h"
#include "SolverCache.cuh"
#include "MatsubaraTail.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/DenseLU.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.cuh"
#include "Physica/Core/Utils/Container/Array.cuh"
#include "Physica/Core/Parallel/CUDAContext.cuh"
#include "ActionMatrix.cuh"

namespace Physica {
    template<Scalar T>
    class device_obj<FullSolver<T>> {
        using host_obj = FullSolver<T>;
        using This = device_obj<host_obj>;
        using Tr = T::RealType;
        constexpr static size_t NumSpin = 2;
    private:
        MatsubaraTail<Tr> tail;
        Array<device_obj<MatrixND<Tr>>, NumSpin> tailGreens;
        Array<device_obj<MatrixND<T>>, NumSpin> tailForces;

        device_obj<SolverCache<T>> cache;
        Array<device_obj<DenseLU<T, true>>, NumSpin> lus; // Pivoting is required for fp32 det/sign stability
        device_obj<MatrixND<T>> solBuffer;
    public:
        device_obj() = default;
        explicit device_obj(const device_obj<ActionMatrix<T>>& action_);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        [[nodiscard]] std::pair<Tr, T> compute(const device_obj<ActionMatrix<T>>& action_);
        [[nodiscard]] const auto& calcFreqSector(int spin);
        [[nodiscard]] auto calcForceSector(int spin);
        [[nodiscard]] Tr calcBerrySector(const device_obj<ActionMatrix<T>>& action_, int spin);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumFreq2() const noexcept { return lus[0].getOrder() / cache.numSite; }
    };

    template<Scalar T>
    device_obj<FullSolver<T>>::device_obj(const device_obj<ActionMatrix<T>>& action_)
            : tail(StaticAction<Tr>(action_.getHoppingMatrix().toHost(),
                                    action_.getBeta(),
                                    HubbardParams<Tr>::calcBetaMu(action_.getBeta(), action_.getRepelU(), action_.getChemMu())),
                   action_.getNumFreq(),
                   action_.getMaxBoson())
            , tailGreens(NumSpin, action_.getNumSite())
            , tailForces(NumSpin, action_.getMaxBoson(), action_.getNumSite())
            , cache(action_)
            , lus(NumSpin, action_.getOrder())
            , solBuffer(action_.getOrder()) {}

    template<Scalar T>
    auto device_obj<FullSolver<T>>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    auto device_obj<FullSolver<T>>::compute(const device_obj<ActionMatrix<T>>& action_) -> std::pair<Tr, T> {
        lus[0].compute(action_);
        auto flipped = action_;
        flipped.flip();
        lus[1].compute(flipped);
        CUDAExecutor::wait();

        const auto matsubara = action_.getMatsubara().diag().toHost();
        const MatrixND<T> auxH = action_.getAuxField().toHost();
        Array<MatrixND<Tr>, NumSpin> lnDetStatic;
        for (size_t spin = 0; spin < NumSpin; ++spin)
            lnDetStatic[spin] = tail.calcLnDetStatic(auxH, int(spin), matsubara);

        Tr lnAbsDet = Tr(0);
        T sign = T(1);
        for (size_t spin = 0; spin < NumSpin; ++spin) {
            const auto lnDetStatics = VectorND<Tr>(lnDetStatic[spin].flatten()).toDevice();
            lnAbsDet += (ln(abs(lus[spin].getMatrixLU().diag())) - lnDetStatics).sum();
            sign *= lus[spin].sgndet();
            tail.calcGreen(auxH, spin).toDevice(tailGreens[spin]);
            tail.calcForce(auxH, spin).toDevice(tailForces[spin]);
        }
        cache.invalidate();

        for (int spin : {0, 1})
            lnAbsDet += tail.calcLnDet(auxH, spin);
        return {lnAbsDet, sign};
    }

    template<Scalar T>
    const auto& device_obj<FullSolver<T>>::calcFreqSector(int spin) {
        if (!cache.isFreqValid(spin)) {
            const int n = cache.numSite;
            const int nf2 = getNumFreq2();
            solBuffer = lus[spin].inv();
            CUDAExecutor::launch([inv_ = asStruct(solBuffer),
                                  freq_ = asStruct(cache.getFreqSectors()[spin]),
                                  tailGreen_ = tailGreens[spin].data_handle(),
                                  n, nf2] __device__() mutable {
                const auto& inv = inv_.getDerived();
                auto& target = freq_.getDerived();
                const int tid = int(blockIdx.x * blockDim.x + threadIdx.x);
                const int stride = int(gridDim.x * blockDim.x);
                const int blockSize = n * n;
                for (int index = tid; index < blockSize; index += stride) {
                    const int row = index % n;
                    const int col = index / n;
                    T sum = 0;
                    for (int freq = 0; freq < nf2; ++freq)
                        sum += inv[row * nf2 + freq, col * nf2 + freq];
                    target[row, col] = sum + T(tailGreen_[index]);
                }
            }, KernelConfig(16, 256));
            cache.markFreqValid(spin);
        }
        return cache.getFreqSectors()[spin];
    }

    template<Scalar T>
    auto device_obj<FullSolver<T>>::calcForceSector(int spin) {
        if (!cache.isForceValid(spin)) {
            const int n = cache.numSite;
            const int nf2 = getNumFreq2();
            const int b = cache.maxBoson;
            auto sector = cache.getForceSectors().slice(size_t(spin), var(), var());
            solBuffer = lus[spin].inv();
            CUDAExecutor::launch([inv_ = asStruct(solBuffer),
                                  force_ = asStruct(sector),
                                  tailForce_ = asStruct(tailForces[spin]),
                                  n, nf2, b, factor = spin == 0 ? Tr(1) : Tr(-1)] __device__() mutable {
                auto invT = inv_.getDerived().transpose();
                auto& force = force_.getDerived();
                auto& tailForce = tailForce_.getDerived();
                const int tid = int(blockIdx.x * blockDim.x + threadIdx.x);
                const int stride = int(gridDim.x * blockDim.x);
                const int forceTasks = b * n;
                for (int task = tid; task < forceTasks; task += stride) {
                    const int delta = task / n;
                    const int site = task % n;
                    const auto block = invT.block(site * nf2, nf2, site * nf2, nf2);
                    T value = 0;
                    if (delta == 0)
                        value = block.diag().sum().real();
                    else
                        value = block.diag(delta).sum() + block.diag(-delta).conjugate().sum();
                    force[delta, site] = value + tailForce[delta, site] * factor;
                }
            }, KernelConfig(16, 256));
            cache.markForceValid(spin);
        }
        return cache.getForceSectors().slice(size_t(spin), var(), var());
    }

    template<Scalar T>
    auto device_obj<FullSolver<T>>::calcBerrySector(const device_obj<ActionMatrix<T>>& action_, int spin) -> Tr {
        solBuffer = lus[spin].inv();
        const int n = cache.numSite;
        const int nf2 = getNumFreq2();
        device_obj<VectorND<Tr>> trace(n);
        CUDAExecutor::launch([inv_ = asStruct(solBuffer),
                              omega_ = action_.getMatsubara().diag().data(),
                              trace_ = trace.data(),
                              n, nf2] __device__() mutable {
            const auto& inv = inv_.getDerived();
            const int site = int(threadIdx.x);
            if (site >= n)
                return;
            Tr sum = Tr(0);
            for (int freq = 0; freq < nf2; ++freq)
                sum += inv[site * nf2 + freq, site * nf2 + freq].imag() * omega_[freq];
            trace_[site] = sum;
        }, KernelConfig(1, n));
        return trace.toHost().sum();
    }

    template<Scalar T>
    void device_obj<FullSolver<T>>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        tail.swap(obj.tail);
        tailGreens.swap(obj.tailGreens);
        tailForces.swap(obj.tailForces);
        cache.swap(obj.cache);
        lus.swap(obj.lus);
        solBuffer.swap(obj.solBuffer);
    }
}
