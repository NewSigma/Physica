/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <utility>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/DenseTensor.h"
#include "Physica/Core/Utils/Container/Array.h"
#include "ActionMatrix.h"

namespace Physica {
    template<Scalar T>
    class SolverCache {
        static_assert(T::isComplex(), "[Error]: Expect complex scalar");
    public:
        constexpr static size_t NumSpin = 2;
        int maxBoson = 1;
        int numSite = 0;
    private:
        Array<DenseMatrix<T>, NumSpin> freq;
        Tensor3D<T> force;
        Array<bool, NumSpin> freqValid = Array<bool, NumSpin>::zeros(NumSpin);
        Array<bool, NumSpin> forceValid = Array<bool, NumSpin>::zeros(NumSpin);
    public:
        SolverCache() = default;
        explicit SolverCache(const ActionMatrix<T>& action_);
        SolverCache(const SolverCache&) = default;
        SolverCache(SolverCache&&) noexcept = default;
        ~SolverCache() = default;
        /* Operators */
        SolverCache& operator=(const SolverCache&) = default;
        SolverCache& operator=(SolverCache&&) noexcept = default;
        /* Operations */
        void invalidate() noexcept;
        void swap(SolverCache& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] bool isFreqValid(int spin) const noexcept;
        [[nodiscard]] bool isForceValid(int spin) const noexcept;
        [[nodiscard]] auto&& getFreqSectors(this auto&& self) noexcept;
        [[nodiscard]] auto&& getForceSectors(this auto&& self) noexcept;
        /* Setters */
        void markFreqValid(int spin) noexcept;
        void markForceValid(int spin) noexcept;
    };

    template<Scalar T>
    SolverCache<T>::SolverCache(const ActionMatrix<T>& action_)
            : maxBoson(action_.getMaxBoson())
            , numSite(action_.getNumSite())
            , freq(NumSpin, size_t(numSite), size_t(numSite), T(0))
            , force(Index3D{NumSpin, size_t(maxBoson), size_t(numSite)}) {}

    template<Scalar T>
    void SolverCache<T>::invalidate() noexcept {
        freqValid.zeros();
        forceValid.zeros();
    }

    template<Scalar T>
    void SolverCache<T>::swap(SolverCache& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(maxBoson, obj.maxBoson);
        std::swap(numSite, obj.numSite);
        freq.swap(obj.freq);
        force.swap(obj.force);
        freqValid.swap(obj.freqValid);
        forceValid.swap(obj.forceValid);
    }

    template<Scalar T>
    bool SolverCache<T>::isFreqValid(int spin) const noexcept {
        return freqValid[spin];
    }

    template<Scalar T>
    bool SolverCache<T>::isForceValid(int spin) const noexcept {
        return forceValid[spin];
    }

    template<Scalar T>
    auto&& SolverCache<T>::getFreqSectors(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), decltype(self.freq)&&>(self.freq);
    }

    template<Scalar T>
    auto&& SolverCache<T>::getForceSectors(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), decltype(self.force)&&>(self.force);
    }

    template<Scalar T>
    void SolverCache<T>::markFreqValid(int spin) noexcept {
        freqValid[spin] = true;
    }

    template<Scalar T>
    void SolverCache<T>::markForceValid(int spin) noexcept {
        forceValid[spin] = true;
    }
}
