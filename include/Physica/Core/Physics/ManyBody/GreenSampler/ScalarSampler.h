/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "GreenSampler.h"
#include "Physica/Core/Physics/ManyBody/DQMCImpl/ImagKinetic.h"

namespace Physica {
    template<Scalar T>
    class ScalarSampler : public GreenSampler<T> {
        using This = ScalarSampler<T>;
        using Base = GreenSampler<T>;
        using GreenPair = ImagKinetic<T>::GreenPair;

        using typename Base::Trv;
    public:
        enum Observable : char {
            Density,
            Density2,
            DoubleOccupy,
            MagMoment,
            Kinetic,
            Potential,
            Internal,
        };
    private:
        VectorND<T> observes;
    public:
        ScalarSampler(const HubbardParams<T>& params, size_t numSample);
        ScalarSampler(const This&) = delete;
        ScalarSampler(This&&) noexcept = delete;
        ~ScalarSampler() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        void sample(T observe, T sign);
        void sample(const GreenPair& greens, T sign, Observable type);

        [[nodiscard]] T calcRawMean() const;
        [[nodiscard]] T calcMean() const;
        [[nodiscard]] T calcRawMean(size_t from, size_t to) const;
        [[nodiscard]] T calcMean(size_t from, size_t to) const;
        /* Getters */
        using Base::getNumSite;
        [[nodiscard]] const auto& getObserves() const noexcept { return observes; }
    private:
        [[nodiscard]] T calcObservable(const MatrixND<T>& greenU, const MatrixND<T>& greenD, Observable typeX) const noexcept;
    };

    template<Scalar T>
    ScalarSampler<T>::ScalarSampler(const HubbardParams<T>& params, size_t numSample)
            : Base(params, numSample)
            , observes(numSample) {}

    template<Scalar T>
    void ScalarSampler<T>::sample(T observe, T sign) {
        observes[Base::getCursor()] = observe * sign;
        Base::sample(sign);
    }

    template<Scalar T>
    void ScalarSampler<T>::sample(const GreenPair& greens, T sign, Observable type) {
        sample(calcObservable(greens[0], greens[1], type), sign);
    }

    template<Scalar T>
    T ScalarSampler<T>::calcRawMean() const {
        return observes.mean();
    }

    template<Scalar T>
    T ScalarSampler<T>::calcMean() const {
        return calcRawMean() / Base::calcSign();
    }

    template<Scalar T>
    T ScalarSampler<T>::calcRawMean(size_t from, size_t to) const {
        return observes.segment(from, to).mean();
    }

    template<Scalar T>
    T ScalarSampler<T>::calcMean(size_t from, size_t to) const {
        return calcRawMean(from, to) / Base::calcSign(from, to);
    }

    template<Scalar T>
    T ScalarSampler<T>::calcObservable(const MatrixND<T>& greenU, const MatrixND<T>& greenD, Observable typeX) const noexcept {
        switch (typeX) {
        case Density:
            return T(2) - greenU.diag().reals().mean() - greenD.diag().reals().mean();
        case Density2: {
            int numSite = getNumSite();
            T result = 0;
            for (int siteA = 0; siteA < numSite; ++siteA) {
                for (int siteB = 0; siteB < numSite; ++siteB) {
                    result += Base::calcDensityCorr(greenU, siteA, siteB);
                    result += Base::calcDensityCorr(greenD, siteA, siteB);
                }
            }
            result /= Trv(numSite * numSite);

            T rhoU = T(1) - greenU.diag().reals().mean();
            T rhoD = T(1) - greenD.diag().reals().mean();
            result += rhoU * rhoD * Trv(2);
            return result;
        }
        case DoubleOccupy:
            return (T(1) - greenU.diag().reals()) * (T(1) - greenD.diag().reals()) / T(getNumSite());
        case MagMoment:
            return calcObservable(greenU, greenD, Density) - calcObservable(greenU, greenD, DoubleOccupy) * Trv(2);
        case Kinetic: {
            const auto& hoppingT = Base::getHoppingMatrix();
            return -(hoppingT * (greenU + greenD)).trace().real() / T(getNumSite());
        }
        case Potential:
            return calcObservable(greenU, greenD, DoubleOccupy) * Base::getRepelU();
        case Internal:
            return calcObservable(greenU, greenD, Kinetic) + calcObservable(greenU, greenD, Potential);
        default:
            unreachable();
        }
    }
}
