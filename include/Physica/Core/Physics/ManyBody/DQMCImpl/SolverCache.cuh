/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "SolverCache.h"
#include "ActionMatrix.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.cuh"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/DenseTensor.cuh"
#include "Physica/Core/Utils/Container/Array.cuh"

namespace Physica {
    template<Scalar T>
    class device_obj<SolverCache<T>> {
        using host_obj = SolverCache<T>;
        using This = device_obj<host_obj>;
    public:
        constexpr static size_t NumSpin = 2;
        int maxBoson = 1;
        int numSite = 0;
    private:
        Array<device_obj<DenseMatrix<T>>, NumSpin> freq;
        device_obj<Tensor3D<T>> force;
        Array<bool, NumSpin> freqValid = Array<bool, NumSpin>::zeros(NumSpin);
        Array<bool, NumSpin> forceValid = Array<bool, NumSpin>::zeros(NumSpin);
    public:
        device_obj() = default;
        explicit device_obj(const device_obj<ActionMatrix<T>>& action_);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        void invalidate() noexcept;
        void swap(This& __restrict obj) noexcept;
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
    device_obj<SolverCache<T>>::device_obj(const device_obj<ActionMatrix<T>>& action_)
            : maxBoson(action_.getMaxBoson())
            , numSite(action_.getNumSite())
            , freq(NumSpin, size_t(numSite), size_t(numSite))
            , force(Index3D{NumSpin, size_t(maxBoson), size_t(numSite)}) {}

    template<Scalar T>
    void device_obj<SolverCache<T>>::invalidate() noexcept {
        freqValid.zeros();
        forceValid.zeros();
    }

    template<Scalar T>
    void device_obj<SolverCache<T>>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(maxBoson, obj.maxBoson);
        std::swap(numSite, obj.numSite);
        freq.swap(obj.freq);
        force.swap(obj.force);
        freqValid.swap(obj.freqValid);
        forceValid.swap(obj.forceValid);
    }

    template<Scalar T>
    bool device_obj<SolverCache<T>>::isFreqValid(int spin) const noexcept {
        return freqValid[spin];
    }

    template<Scalar T>
    bool device_obj<SolverCache<T>>::isForceValid(int spin) const noexcept {
        return forceValid[spin];
    }

    template<Scalar T>
    auto&& device_obj<SolverCache<T>>::getFreqSectors(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), decltype(self.freq)&&>(self.freq);
    }

    template<Scalar T>
    auto&& device_obj<SolverCache<T>>::getForceSectors(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), decltype(self.force)&&>(self.force);
    }

    template<Scalar T>
    void device_obj<SolverCache<T>>::markFreqValid(int spin) noexcept {
        freqValid[spin] = true;
    }

    template<Scalar T>
    void device_obj<SolverCache<T>>::markForceValid(int spin) noexcept {
        forceValid[spin] = true;
    }
}
