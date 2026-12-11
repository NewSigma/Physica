/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "FullSolver.h"
#include "SolverCache.cuh"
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
        [[nodiscard]] const T* calcFreqSector(int spin);
        [[nodiscard]] const T* calcForceSector(int spin, int freq);
        [[nodiscard]] Tr calcBerrySector(const device_obj<ActionMatrix<T>>& action_, int spin);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumFreq2() const noexcept { return lus[0].getOrder() / cache.numSite; }
    };

    template<Scalar T>
    device_obj<FullSolver<T>>::device_obj(const device_obj<ActionMatrix<T>>& action_)
            : cache(action_)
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
        Tr lnAbsDet = Tr(0);
        T sign = T(1);
        for (int spin = 0; spin < int(NumSpin); ++spin) {
            lnAbsDet += lus[spin].lnAbsDet();
            sign *= lus[spin].sgndet();
        }
        cache.invalidate();
        return {lnAbsDet, sign};
    }

    template<Scalar T>
    auto device_obj<FullSolver<T>>::calcFreqSector(int spin) -> const T* {
        if (!cache.isFreqValid(spin)) {
            const int n = cache.numSite;
            const int nf2 = getNumFreq2();
            solBuffer = lus[spin].inv();
            CUDAExecutor::launch([inv_ = asStruct(solBuffer),
                                  freq_ = cache.getFreqSectors().slice(size_t(spin), var(), var()).data_handle(),
                                  n, nf2] __device__() mutable {
                const auto& inv = inv_.getDerived();
                const int tid = int(blockIdx.x * blockDim.x + threadIdx.x);
                const int stride = int(gridDim.x * blockDim.x);
                const int blockSize = n * n;
                for (int index = tid; index < blockSize; index += stride) {
                    const int row = index % n;
                    const int col = index / n;
                    T sum = 0;
                    for (int freq = 0; freq < nf2; ++freq)
                        sum += inv[row * nf2 + freq, col * nf2 + freq];
                    freq_[index] = sum;
                }
            },
                                 KernelConfig(16, 256));
            cache.markFreqValid(spin);
        }
        return cache.getFreqSectors().slice(size_t(spin), var(), var()).data_handle();
    }

    template<Scalar T>
    auto device_obj<FullSolver<T>>::calcForceSector(int spin, int freq) -> const T* {
        assert(0 <= freq && freq < cache.maxBoson && "[Error]: Invalid frequency");
        if (!cache.isForceValid(spin)) {
            const int n = cache.numSite;
            const int nf2 = getNumFreq2();
            const int b = cache.maxBoson;
            solBuffer = lus[spin].inv();
            CUDAExecutor::launch([inv_ = asStruct(solBuffer),
                                  force_ = cache.getForceSectors().slice(size_t(spin), var(), var()).data_handle(),
                                  n, nf2, b] __device__() mutable {
                auto invT = inv_.getDerived().transpose();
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
                    force_[size_t(delta) * n + site] = value;
                }
            },
                                 KernelConfig(16, 256));
            cache.markForceValid(spin);
        }
        return cache.getForceSectors().fiber(size_t(spin), size_t(freq), var()).data_handle();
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
        cache.swap(obj.cache);
        lus.swap(obj.lus);
        solBuffer.swap(obj.solBuffer);
    }
}
