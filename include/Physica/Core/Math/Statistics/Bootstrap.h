/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cassert>
#include <utility>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Math/Random/Random.h"

namespace Physica {
    template<Scalar T>
    class Bootstrap {
        using This = Bootstrap<T>;

        size_t blockSize;
        size_t numResample;
    public:
        Bootstrap(size_t blockSize, size_t numResample);
        Bootstrap(const This&) = default;
        Bootstrap(This&&) noexcept = default;
        ~Bootstrap() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        template<RNG R>
        [[nodiscard]] auto ratio(const VectorND<T>& x, const VectorND<T>& y);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] size_t getBlockSize() const noexcept { return blockSize; }
        [[nodiscard]] size_t getNumResample() const noexcept { return numResample; }
    };

    template<Scalar T>
    Bootstrap<T>::Bootstrap(size_t blockSize_, size_t numResample_) : blockSize(blockSize_), numResample(numResample_) {
        assert(blockSize > 0 && "[Error]: Block size must be positive");
        assert(numResample > 1 && "[Error]: At least two resamples are required");
    }

    template<Scalar T>
    template<RNG R>
    auto Bootstrap<T>::ratio(const VectorND<T>& x, const VectorND<T>& y) {
        const size_t numSample = x.getLength();
        assert(numSample == y.getLength() && "[Error]: Sample number mismatch");
        assert(numSample > blockSize && "[Error]: Sample must be longer than a block");

        const size_t numStart = numSample - blockSize + 1;
        VectorND<T> blockSumX(numStart);
        VectorND<T> blockSumY(numStart);
        blockSumX[0] = x.segment(0, blockSize).sum();
        blockSumY[0] = y.segment(0, blockSize).sum();
        for (size_t start = 1; start < numStart; ++start) {
            blockSumX[start] = blockSumX[start - 1] - x[start - 1] + x[start + blockSize - 1];
            blockSumY[start] = blockSumY[start - 1] - y[start - 1] + y[start + blockSize - 1];
        }

        const size_t numBlock = (numSample + blockSize - 1) / blockSize;
        const auto indices = R::random_int(numResample * numBlock, 0, int(numStart - 1));
        const size_t tailsize = numSample - (numBlock - 1) * blockSize;
        const auto ratios = VectorND<T>::generate([&](size_t b) {
            T sumX = 0;
            T sumY = 0;
            for (size_t i = 0; i < numBlock; ++i) {
                const size_t start = indices[b * numBlock + i];
                const size_t length = i + 1 < numBlock ? blockSize : tailsize;
                if (length == blockSize) {
                    sumX += blockSumX[start];
                    sumY += blockSumY[start];
                }
                else {
                    sumX += x.segment(start, start + length).sum();
                    sumY += y.segment(start, start + length).sum();
                }
            }
            return sumX / sumY;
        }, numResample);
        return std::pair{x.sum() / y.sum(), ratios.deviation(ratios.mean())};
    }

    template<Scalar T>
    void Bootstrap<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(blockSize, obj.blockSize);
        std::swap(numResample, obj.numResample);
    }
}
