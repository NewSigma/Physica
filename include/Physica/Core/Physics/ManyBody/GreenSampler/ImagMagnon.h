/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "GreenSampler.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Tensor/DenseTensor.h"

namespace Physica {
    template<Scalar T>
    class ImagMagnon : public GreenSampler<T> {
        using This = ImagMagnon<T>;
        using Base = GreenSampler<T>;
        using Trv = Base::Trv;
    private:
        DenseTensor<T, 3> observes;
        FFT<T> fft;
    public:
        ImagMagnon(const HubbardParams<T>& params, size_t numSample);
        ImagMagnon(const This&) = delete;
        ImagMagnon(This&&) noexcept = delete;
        ~ImagMagnon() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        void sample(const MatrixND<T>& aux, T sign);
        /* Getters */
        [[nodiscard]] const auto& getObserves() const noexcept { return observes; }
        [[nodiscard]] int getNumSite() const noexcept { return observes.dim(1); }
        [[nodiscard]] int getNumSplit() const noexcept { return fft.getRSpaceSize(); }
    };

    template<Scalar T>
    ImagMagnon<T>::ImagMagnon(const HubbardParams<T>& params, size_t numSample)
            : Base(params, numSample)
            , observes(numSample, size_t(params.getNumSite()), size_t(FFT<T>::rSizeToKSize(params.getNumSplit())))
            , fft(params.getNumSplit(), FFTW::Estimate) {}

    template<Scalar T>
    void ImagMagnon<T>::sample(const MatrixND<T>& aux, T sign) {
        for (size_t site = 0; site < aux.getRow(); ++site) {
            fft.transform(aux.row(site));
            const auto kSpace = fft.getKSpace().squaredNorms() * reciprocal(Trv(getNumSplit()));
            observes.fiber(Base::getCursor(), site, var()) = kSpace * sign;
        }
        Base::sample(sign);
    }
}
