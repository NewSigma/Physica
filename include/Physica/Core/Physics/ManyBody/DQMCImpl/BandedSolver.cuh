/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "BandedSolver.h"
#include "SolverCache.cuh"
#include "MatsubaraTail.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/DenseLU.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/DenseTensor.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/DiffDenseTensor.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixProduct/BatchedGEMM.cuh"
#include "Physica/Core/Utils/Container/Array.cuh"
#include "Physica/Core/Parallel/CUDAContext.cuh"
#include "ActionMatrix.cuh"

namespace Physica {
    template<Scalar T>
    class device_obj<BandedSolver<T>> {
        using host_obj = BandedSolver<T>;
        using This = device_obj<host_obj>;
        using Tr = T::RealType;

        constexpr static size_t NumSpin = 2;
        using dfloat = Diff<T, DiffMode::Reverse, 1>;
        using Band = DenseTensor<dfloat, 5>;
    private:
        MatsubaraTail<Tr> tail;
        Array<device_obj<MatrixND<Tr>>, NumSpin> tailGreens;
        Array<device_obj<MatrixND<T>>, NumSpin> tailForces;

        device_obj<SolverCache<T>> cache;
        int numUpper = 0;
        device_obj<Band> band;
        device_obj<Band> mult;
        Array<device_obj<BatchedGEMM<T>>, NumSpin> gemms;
        Array<bool, NumSpin> reversed;

        device_obj<MatrixND<T>> diagInv;
        device_obj<Tensor3D<T>> accum;
        device_obj<MatrixND<T>> identity;
        device_obj<MatrixND<T>> work;
        device_obj<Array<T>> fac;
        device_obj<MatrixND<T>> pivots;
        device_obj<Array<int>> swaps;
    public:
        device_obj() = default;
        explicit device_obj(const device_obj<ActionMatrix<T>>& action);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        [[nodiscard]] std::pair<Tr, T> compute(const device_obj<ActionMatrix<T>>& action);
        [[nodiscard]] const auto& calcFreqSector(int spin);
        [[nodiscard]] auto calcForceSector(int spin);
        [[nodiscard]] Tr calcBerrySector(const device_obj<ActionMatrix<T>>& action, int spin);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumFreq2() const noexcept { return band.getShape()[1]; }
    private:
        void assemble(const device_obj<ActionMatrix<T>>& action);
        void factorize(int freq);
        [[nodiscard]] std::pair<Tr, T> reduceDet(const Array<MatrixND<Tr>, NumSpin>& lnDetStatic);
        void reverse(int spin);
        void reduceAccum(Matrix auto&& target, size_t count) noexcept;
        template<class A, class B, class C>
        void bgemm(device_obj<BatchedGEMM<T>>& gemm, const A& a, const B& b, C&& c, size_t batchSize, std::ptrdiff_t batchStrideA, std::ptrdiff_t batchStrideB, std::ptrdiff_t batchStrideC, T alpha, T beta);
    };

    template<Scalar T>
    device_obj<BandedSolver<T>>::device_obj(const device_obj<ActionMatrix<T>>& action)
            : tail(StaticAction<Tr>(action.getHoppingMatrix().toHost(),
                                    action.getBeta(),
                                    HubbardParams<Tr>::calcBetaMu(action.getBeta(), action.getRepelU(), action.getChemMu())),
                   action.getNumFreq(),
                   action.getMaxBoson())
            , tailGreens(NumSpin, action.getNumSite())
            , tailForces(NumSpin, action.getMaxBoson(), action.getNumSite())
            , cache(action)
            , numUpper(cache.maxBoson - 1)
            , band(Index5D{NumSpin, size_t(action.getNumFreq() * 2), size_t(2 * cache.maxBoson - 1), size_t(cache.numSite), size_t(cache.numSite)})
            , mult(Index5D{NumSpin, size_t(action.getNumFreq() * 2), size_t(std::max(numUpper, 1)), size_t(cache.numSite), size_t(cache.numSite)})
            , reversed(Array<bool, NumSpin>::zeros(NumSpin))
            , diagInv(cache.numSite, NumSpin * action.getNumFreq() * 2 * cache.numSite)
            , accum(Index3D{size_t(std::max(numUpper, 1)), size_t(cache.numSite), size_t(cache.numSite)})
            , identity(device_obj<MatrixND<T>>::identity(cache.numSite))
            , work(cache.numSite, NumSpin * 2 * cache.numSite)
            , fac(NumSpin * cache.numSite)
            , pivots(cache.numSite, NumSpin * action.getNumFreq() * 2)
            , swaps(NumSpin * action.getNumFreq() * 2) {
        assert(1 <= cache.maxBoson && cache.maxBoson <= action.getNumFreq() * 2 && "[Error]: Invalid band width");
    }

    template<Scalar T>
    auto device_obj<BandedSolver<T>>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    auto device_obj<BandedSolver<T>>::compute(const device_obj<ActionMatrix<T>>& action) -> std::pair<Tr, T> {
        const int nf2 = getNumFreq2();
        const int n = cache.numSite;
        const int b = cache.maxBoson;
        const int stride = 2 * b - 1;

        band.grads().zeros();
        mult.grads().zeros();
        assemble(action);

        const size_t blockSize = n * n;
        for (int freq = 0; freq < nf2; ++freq) {
            factorize(freq);

            const int numShift = std::min(b - 1, nf2 - 1 - freq);
            if (numShift <= 0)
                continue;
            for (int spin = 0; spin < int(NumSpin); ++spin) {
                bgemm(gemms[spin],
                      band.values().slice(spin, freq + 1, numUpper - 1, var(), var()).transpose(),
                      diagInv.block(0, n, (spin * nf2 + freq) * n, n),
                      mult.values().slice(spin, freq, 0, var(), var()).transpose(),
                      numShift, std::ptrdiff_t((stride - 1) * blockSize), 0, std::ptrdiff_t(blockSize),
                      T(1), T(0));

                for (int rowDelta = 1; rowDelta <= numShift; ++rowDelta) {
                    bgemm(gemms[spin],
                          mult.values().slice(spin, freq, rowDelta - 1, var(), var()).transpose(),
                          band.values().slice(spin, freq, numUpper + 1, var(), var()).transpose(),
                          band.values().slice(spin, freq + rowDelta, numUpper + 1 - rowDelta, var(), var()).transpose(),
                          numShift, 0, std::ptrdiff_t(blockSize), std::ptrdiff_t(blockSize), T(-1), T(1));
                }
            }
        }
        CUDAExecutor::wait();
        cache.invalidate();
        reversed.zeros();

        const auto matsubara = action.getMatsubara().diag().toHost();
        const MatrixND<T> auxH = action.getAuxField().toHost();
        Array<MatrixND<Tr>, NumSpin> lnDetStatic;
        for (int spin : {0, 1}) {
            lnDetStatic[spin] = tail.calcLnDetStatic(auxH, spin, matsubara);
            tail.calcGreen(auxH, spin).toDevice(tailGreens[spin]);
            tail.calcForce(auxH, spin).toDevice(tailForces[spin]);
        }
        auto [lnAbsDet, sign] = reduceDet(lnDetStatic);
        for (int spin : {0, 1})
            lnAbsDet += tail.calcLnDet(auxH, spin);
        return {lnAbsDet, sign};
    }

    template<Scalar T>
    const auto& device_obj<BandedSolver<T>>::calcFreqSector(int spin) {
        if (!cache.isFreqValid(spin)) {
            reverse(spin);

            const int nf2 = getNumFreq2();
            const int n = cache.numSite;
            auto& sector = cache.getFreqSectors()[spin];
            CUDAExecutor::launch([grads_ = asStruct(band.grads()),
                                  sector_ = asStruct(sector),
                                  tailGreen_ = tailGreens[spin].data_handle(),
                                  nf2, n, numUpper = numUpper, spin] __device__() mutable {
                auto& grads = grads_.getDerived();
                auto& target = sector_.getDerived();
                for (int index = int(threadIdx.x); index < n * n; index += int(blockDim.x)) {
                    const int row = index / n;
                    const int col = index - row * n;
                    T sum = 0;
                    for (int freq = 0; freq < nf2; ++freq)
                        sum += grads[spin, freq, numUpper, row, col];
                    target[row, col] = sum + T(tailGreen_[size_t(col) * size_t(n) + size_t(row)]);
                }
            }, KernelConfig(1, 256));
            cache.markFreqValid(spin);
        }
        return cache.getFreqSectors()[spin];
    }

    template<Scalar T>
    auto device_obj<BandedSolver<T>>::calcForceSector(int spin) {
        if (!cache.isForceValid(spin)) {
            reverse(spin);

            const int nf2 = getNumFreq2();
            const int n = cache.numSite;
            const int b = cache.maxBoson;
            auto sector = cache.getForceSectors().slice(size_t(spin), var(), var());
            CUDAExecutor::launch([grads_ = asStruct(band.grads()),
                                  sector_ = asStruct(sector),
                                  tailForce_ = asStruct(tailForces[spin]),
                                  nf2, n, b, factor = spin == 0 ? Tr(1) : Tr(-1), numUpper = numUpper, spin] __device__() mutable {
                auto& grads = grads_.getDerived();
                auto& force = sector_.getDerived();
                auto& tailForce = tailForce_.getDerived();
                const int forceTasks = b * n;
                for (int task = int(threadIdx.x); task < forceTasks; task += int(blockDim.x)) {
                    const int delta = task / n;
                    const int site = task - delta * n;
                    T sum = 0;
                    for (int freq = 0; freq < nf2; ++freq) {
                        if (delta == 0)
                            sum += grads[spin, freq, numUpper, site, site].real();
                        else {
                            sum += grads[spin, freq, delta + numUpper, site, site];
                            const int row = freq + delta;
                            if (row < nf2)
                                sum += grads[spin, row, -delta + numUpper, site, site].conjugate();
                        }
                    }
                    force[delta, site] = sum + tailForce[delta, site] * factor;
                }
            }, KernelConfig(1, 256));
            cache.markForceValid(spin);
        }
        return cache.getForceSectors().slice(size_t(spin), var(), var());
    }

    template<Scalar T>
    auto device_obj<BandedSolver<T>>::calcBerrySector(const device_obj<ActionMatrix<T>>& action, int spin) -> Tr {
        reverse(spin);

        const int nf2 = getNumFreq2();
        const int n = cache.numSite;
        auto omega = action.getMatsubara().diag();
        device_obj<VectorND<Tr>> trace(n);
        CUDAExecutor::launch([grads_ = asStruct(band.grads()),
                              omega_ = asStruct(omega),
                              trace_ = asStruct(trace),
                              nf2, n, numUpper = numUpper, spin] __device__() mutable {
            const int site = int(threadIdx.x);
            if (site >= n)
                return;
            auto& grads = grads_.getDerived();
            const auto& omega = omega_.getDerived();
            Tr sum = Tr(0);
            for (int freq = 0; freq < nf2; ++freq)
                sum += grads[spin, freq, numUpper, site, site].imag() * omega[freq];
            trace_.getDerived()[site] = sum;
        }, KernelConfig(1, n));
        return trace.toHost().sum();
    }

    template<Scalar T>
    void device_obj<BandedSolver<T>>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        tail.swap(obj.tail);
        tailGreens.swap(obj.tailGreens);
        tailForces.swap(obj.tailForces);
        cache.swap(obj.cache);
        std::swap(numUpper, obj.numUpper);
        band.swap(obj.band);
        mult.swap(obj.mult);
        gemms.swap(obj.gemms);
        reversed.swap(obj.reversed);
        diagInv.swap(obj.diagInv);
        accum.swap(obj.accum);
        identity.swap(obj.identity);
        work.swap(obj.work);
        fac.swap(obj.fac);
        pivots.swap(obj.pivots);
        swaps.swap(obj.swaps);
    }

    template<Scalar T>
    void device_obj<BandedSolver<T>>::assemble(const device_obj<ActionMatrix<T>>& action) {
        const int nf2 = getNumFreq2();
        const int n = cache.numSite;
        const int b = cache.maxBoson;
        const int stride = 2 * b - 1;
        const Tr beta = action.getBeta();
        const Tr repelU = action.getRepelU();
        const Tr chemMu = action.getChemMu();
        const Tr shift = beta * fma(repelU, Tr(-0.5), chemMu);
        CUDAExecutor::launch([band_ = asStruct(band.values()),
                              aux_ = asStruct(action.getAuxField()),
                              hop_ = asStruct(action.getHoppingMatrix()),
                              omega_ = asStruct(action.getMatsubara().diag()),
                              nf2, n, b, stride, beta, shift] __device__() mutable {
            auto& band = band_.getDerived();
            const auto& aux = aux_.getDerived();
            const auto& hop = hop_.getDerived();
            const auto& omega = omega_.getDerived();
            const int blocksPerSpin = nf2 * stride;
            const int task = int(blockIdx.x);
            const int spin = task / blocksPerSpin;
            const int remainder = task - spin * blocksPerSpin;
            const int freq = remainder / stride;
            const int delta = remainder - freq * stride - (b - 1);
            for (int index = int(threadIdx.x); index < n * n; index += int(blockDim.x)) {
                const int site = index / n;
                const int other = index - site * n;
                T value = 0;
                if (delta == 0) {
                    value = hop[other, site] * beta;
                    if (other == site) {
                        const Tr field = (spin == 0 ? aux[0, other].real() : -aux[0, other].real()) - shift;
                        value += T(field, omega[freq]);
                    }
                }
                else if (other == site) {
                    const T auxElem = aux[delta > 0 ? delta : -delta, other];
                    if (delta > 0)
                        value = spin == 0 ? auxElem.conjugate() : -auxElem.conjugate();
                    else
                        value = spin == 0 ? auxElem : -auxElem;
                }
                band[spin, freq, delta + b - 1, site, other] = value;
            }
        }, KernelConfig(uint32_t(NumSpin) * uint32_t(nf2) * uint32_t(stride), 256));
        CUDAExecutor::wait();
    }

    template<Scalar T>
    void device_obj<BandedSolver<T>>::factorize(int freq) {
        const int nf2 = getNumFreq2();
        const int n = cache.numSite;
        const int b = cache.maxBoson;
        const int numThread = std::min(std::max(32 * ((2 * n * n + 31) / 32), 32), 512);
        CUDAExecutor::launch([band_ = asStruct(band.values()),
                              diagInv_ = asStruct(diagInv),
                              work_ = work.data(),
                              fac_ = fac.data(),
                              pivots_ = pivots.data(),
                              swaps_ = swaps.data(),
                              n, b, nf2, freq] __device__() mutable {
            auto& band = band_.getDerived();
            auto& inv = diagInv_.getDerived();
            const int spin = int(blockIdx.x);
            const int tid = int(threadIdx.x);
            const int nthr = int(blockDim.x);
            const size_t blockSize = n * n;
            const int width = 2 * n;
            __shared__ std::array<T, 4096> sharedWork;
            T* W = n * width <= 4096 ? sharedWork.data() : work_ + spin * blockSize * 2;
            T* fac = fac_ + spin * n;
            T* piv = pivots_ + spin * nf2 * n;
            const int invCol = (spin * nf2 + freq) * n;
            for (int index = tid; index < n * n; index += nthr) {
                const int row = index % n;
                const int col = index / n;
                W[row + col * n] = band[spin, freq, b - 1, col, row];
                W[row + (col + n) * n] = (row == col) ? T(1) : T(0);
            }
            if (tid == 0)
                swaps_[spin * nf2 + freq] = 0;
            __syncthreads();

            for (int k = 0; k < n; ++k) {
                int pivot = k;
                Tr best = abs(W[k + k * n]);
                for (int i = k + 1; i < n; ++i) {
                    const Tr cur = abs(W[i + k * n]);
                    if (best < cur) {
                        best = cur;
                        pivot = i;
                    }
                }
                __syncthreads();
                if (pivot != k) {
                    for (int col = tid; col < width; col += nthr) {
                        const T temp = W[k + col * n];
                        W[k + col * n] = W[pivot + col * n];
                        W[pivot + col * n] = temp;
                    }
                    if (tid == 0)
                        swaps_[spin * nf2 + freq] += 1;
                }
                __syncthreads();
                if (tid == 0)
                    piv[freq * n + k] = W[k + k * n];

                const T inv = T(1) / W[k + k * n];
                __syncthreads();
                for (int col = tid; col < width; col += nthr)
                    W[k + col * n] *= inv;
                for (int i = tid; i < n; i += nthr)
                    fac[i] = (i == k) ? T(0) : W[i + k * n];
                __syncthreads();

                for (int index = tid; index < n * width; index += nthr) {
                    const int col = index / n;
                    const int row = index - col * n;
                    if (row == k)
                        continue;
                    W[row + col * n] -= fac[row] * W[k + col * n];
                }
                __syncthreads();
            }
            for (int index = tid; index < n * n; index += nthr) {
                const int row = index % n;
                const int col = index / n;
                inv[row, invCol + col] = W[row + (col + n) * n];
            }
        }, KernelConfig(uint32_t(NumSpin), uint32_t(numThread)));
    }

    template<Scalar T>
    auto device_obj<BandedSolver<T>>::reduceDet(const Array<MatrixND<Tr>, NumSpin>& lnDetStatic) -> std::pair<Tr, T> {
        const int numFreq2 = getNumFreq2();
        const auto pivotsH = pivots.toHost();
        const auto swapsH = swaps.toHost();
        Tr lnDet = Tr(0);
        T sign = T(1);
        for (size_t spin = 0; spin < NumSpin; ++spin) {
            const auto spinPivots = pivotsH.cols(spin * numFreq2, numFreq2);
            lnDet += (ln_elem(abs_elem(spinPivots)) - lnDetStatic[spin].transpose()).sum();
            T spinSgn = T(1);
            for (size_t freq = 0; freq < size_t(numFreq2); ++freq) {
                spinSgn *= unit(spinPivots.col(freq)).prod();
                if ((swapsH[spin * numFreq2 + freq] % 2) == 1)
                    spinSgn *= T(-1);
            }
            sign *= spinSgn;
        }
        return {lnDet, sign};
    }

    template<Scalar T>
    void device_obj<BandedSolver<T>>::reverse(int spin) {
        if (reversed[spin])
            return;
        const int numFreq2 = getNumFreq2();
        const int maxBoson = cache.maxBoson;
        const int numSite = cache.numSite;
        const size_t blockSize = numSite * numSite;
        const int stride = 2 * maxBoson - 1;
        for (int freq = numFreq2 - 1; 0 <= freq; --freq) {
            const int numShift = std::min(numUpper, numFreq2 - 1 - freq);
            if (0 < numShift) {
                for (int rowDelta = numShift; 1 <= rowDelta; --rowDelta) {
                    const int row = freq + rowDelta;
                    bgemm(gemms[spin],
                          band.values().slice(spin, freq, numUpper + 1, var(), var()).transpose(),
                          band.grads().slice(spin, row, numUpper + 1 - rowDelta, var(), var()).transpose(),
                          accum.slice(0, var(), var()).transpose(),
                          numShift, std::ptrdiff_t(blockSize), std::ptrdiff_t(blockSize), std::ptrdiff_t(blockSize),
                          T(-1), T(0));
                    reduceAccum(mult.grads().slice(spin, freq, rowDelta - 1, var(), var()), numShift);
                }
                for (int rowDelta = numShift; 1 <= rowDelta; --rowDelta) {
                    const int row = freq + rowDelta;
                    bgemm(gemms[spin],
                          band.grads().slice(spin, row, numUpper + 1 - rowDelta, var(), var()).transpose(),
                          mult.values().slice(spin, freq, rowDelta - 1, var(), var()).transpose(),
                          band.grads().slice(spin, freq, numUpper + 1, var(), var()).transpose(),
                          numShift, std::ptrdiff_t(blockSize), 0, std::ptrdiff_t(blockSize), T(-1), T(1));
                }
                bgemm(gemms[spin],
                      diagInv.block(0, numSite, (spin * numFreq2 + freq) * numSite, numSite),
                      mult.grads().slice(spin, freq, 0, var(), var()).transpose(),
                      band.grads().slice(spin, freq + 1, numUpper - 1, var(), var()).transpose(),
                      numShift, 0, std::ptrdiff_t(blockSize), std::ptrdiff_t((stride - 1) * blockSize),
                      T(1), T(0));
                bgemm(gemms[spin],
                      band.grads().slice(spin, freq + 1, numUpper - 1, var(), var()).transpose(),
                      mult.values().slice(spin, freq, 0, var(), var()).transpose(),
                      accum.slice(0, var(), var()).transpose(),
                      numShift, std::ptrdiff_t((stride - 1) * blockSize), std::ptrdiff_t(blockSize),
                      std::ptrdiff_t(blockSize), T(-1), T(0));
                reduceAccum(band.grads().slice(spin, freq, numUpper, var(), var()), numShift);
            }
            bgemm(gemms[spin],
                  diagInv.block(0, numSite, (spin * numFreq2 + freq) * numSite, numSite),
                  identity,
                  band.grads().slice(spin, freq, numUpper, var(), var()).transpose(),
                  1, 0, 0, 0, T(1), T(1));
        }
        reversed[spin] = true;
    }

    template<Scalar T>
    void device_obj<BandedSolver<T>>::reduceAccum(Matrix auto&& target, size_t count) noexcept {
        const size_t numSite = cache.numSite;
        const Index3D from{0, 0, 0};
        const Index3D shape{count, numSite, numSite};
        accum.block(from, shape).template sum<0>().assign_add(target);
    }

    template<Scalar T>
    template<class A, class B, class C>
    void device_obj<BandedSolver<T>>::bgemm(device_obj<BatchedGEMM<T>>& gemm, const A& a, const B& b, C&& c, size_t batchSize, std::ptrdiff_t batchStrideA, std::ptrdiff_t batchStrideB, std::ptrdiff_t batchStrideC, T alpha, T beta) {
        gemm.reshape(a, b, c);
        gemm.resize(batchSize);
        gemm.batch(0, a, b, c);
        gemm.compute(batchStrideA, batchStrideB, batchStrideC, alpha, beta);
    }
}
