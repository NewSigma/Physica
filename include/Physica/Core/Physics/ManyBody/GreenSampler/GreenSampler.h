/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Physics/ManyBody/DQMCImpl/HubbardParams.h"

namespace Physica {
    template<Scalar T>
    class GreenSampler {
        using This = GreenSampler<T>;
    protected:
        using Tr = T::RealType;
        using Tv = T::ValueType;
        using Trv = Tr::ValueType;

        const HubbardParams<T>& params;
    private:
        VectorND<T> rsigns;
        size_t cursor = 0;
    public:
        GreenSampler(const HubbardParams<T>& params, size_t numSample);
        GreenSampler(const This&) = delete;
        GreenSampler(This&&) noexcept = delete;
        ~GreenSampler() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] T calcSign() const noexcept;
        [[nodiscard]] T calcRSign() const noexcept;
        [[nodiscard]] T calcRSign(size_t from, size_t to) const noexcept;

        void reset() { cursor = 0; }
        /* Getters */
        [[nodiscard]] int getNumSite() const noexcept { return params.getNumSite(); }
        [[nodiscard]] auto getRepelU() const noexcept { return params.getRepelU(); }
        [[nodiscard]] auto getBeta() const noexcept { return params.getBeta(); }
        [[nodiscard]] const auto& getHoppingMatrix() const noexcept { return params.getHoppingMatrix(); }

        [[nodiscard]] const auto& getRSigns() const noexcept { return rsigns; }
        [[nodiscard]] size_t getNumSample() const noexcept { return rsigns.getLength(); }
        [[nodiscard]] size_t getCursor() const noexcept { return cursor; }
    protected:
        void sample(T rsign) noexcept;
        [[nodiscard]] T calcDensityCorr(const MatrixND<T>& green, int siteA, int siteB) const noexcept;
        [[nodiscard]] T calcDensityCorr(const MatrixND<T>& greenA, int siteA, const MatrixND<T>& greenB, int siteB) const noexcept;
        [[nodiscard]] T calcGradScore(T result) const noexcept;
    };

    template<Scalar T>
    GreenSampler<T>::GreenSampler(const HubbardParams<T>& params, size_t numSample)
            : params(params), rsigns(numSample) {
        assert(numSample > 0);
    }

    template<Scalar T>
    auto GreenSampler<T>::calcSign() const noexcept -> T {
        // DQMC returns relative sign, we do not care about it
        return abs(calcRSign());
    }

    template<Scalar T>
    auto GreenSampler<T>::calcRSign() const noexcept -> T {
        assert(cursor == 0 && "[Error]: Samples are not fully initialized!");
        auto rsign = rsigns.mean();
        assert(!rsign.isSubNormal());
        if constexpr (T::isDiffable())
            return calcGradScore(rsign);
        else
            return rsign;
    }

    template<Scalar T>
    auto GreenSampler<T>::calcRSign(size_t from, size_t to) const noexcept -> T {
        auto rsign = rsigns.segment(from, to).mean();
        assert(!rsign.isSubNormal());
        return rsign;
    }

    template<Scalar T>
    void GreenSampler<T>::sample(T rsign) noexcept {
        rsigns[cursor] = rsign;
        cursor = (cursor + 1) % getNumSample();
    }
    /**
     * Reference:
     * [1] Gubernatis J, Kawashima N, Werner P. Quantum Monte Carlo Methods: Algorithms for Lattice Models. Cambridge University Press; 2016:198
     */
    template<Scalar T>
    T GreenSampler<T>::calcDensityCorr(const MatrixND<T>& green, int siteA, int siteB) const noexcept {
        assert(siteA < getNumSite());
        assert(siteB < getNumSite());
        T rhoA = Trv(1) - green[siteA, siteA];
        if (siteA == siteB)
            return rhoA;

        T rhoB = Trv(1) - green[siteB, siteB];
        return rhoA * rhoB - green[siteA, siteB] * green[siteB, siteA];
    }

    template<Scalar T>
    T GreenSampler<T>::calcDensityCorr(const MatrixND<T>& greenA, int siteA, const MatrixND<T>& greenB, int siteB) const noexcept {
        assert(siteA < getNumSite());
        assert(siteB < getNumSite());
        return (Trv(1) - greenA[siteA, siteA]) * (Trv(1) - greenB[siteB, siteB]);
    }
    /**
     * Calculate grad using score-function approach
     */
    template<Scalar T>
    T GreenSampler<T>::calcGradScore(T result) const noexcept {
        if constexpr (T::isDiffable())
            return result / T(Tv(1), hadamard(rsigns.values(), rsigns.grads()).mean());
        else
            return result;
    }
}
