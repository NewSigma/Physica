/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <memory>
#include <utility>
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/DenseLU.h"

namespace Physica {
    /**
     * GP - Gauss Process
     */
    template<Scalar T>
    class GPModel {
        using This = GPModel;
        using Tv = T::ValueType;
    public:
        class MeanFn {
        public:
            MeanFn() = default;
            MeanFn(const MeanFn&) = default;
            MeanFn(MeanFn&&) noexcept = default;
            virtual ~MeanFn() = default;
            /* Operators */
            MeanFn& operator=(const MeanFn&) = default;
            MeanFn& operator=(MeanFn&&) noexcept = default;
            [[nodiscard]] virtual Tv operator()(const VectorND<Tv>& x) const noexcept = 0;
        };
        using MeanFnPtr = std::unique_ptr<MeanFn>;

        class GaussKernel;
    private:
        GaussKernel kernel;
        MeanFnPtr meanFn;

        DenseLU<Tv, true> covarLU;
        VectorND<Tv> coeffs;
    public:
        GPModel(size_t numFeature, MeanFnPtr meanFn_ = nullptr);
        GPModel(const This&) = delete;
        GPModel(This&&) noexcept = default;
        ~GPModel() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        CoDiff<T> regression(const MatrixND<Tv>& sampleX, const VectorND<Tv>& sampleY, const auto& uncertainty);
        void step(auto& opt) noexcept { kernel.step(opt); }
        void zero_grad() noexcept { kernel.zero_grad(); }

        [[nodiscard]] Vector2D<Tv> predict(const VectorND<Tv>& x) const;
        void swap(This& obj) noexcept;
        /* Getters */
        [[nodiscard]] const auto& getKernel() const noexcept { return kernel; }
        [[nodiscard]] const auto& getMeanFn() const noexcept { return meanFn; }
        [[nodiscard]] const auto& getSampleX() const noexcept { return kernel.getSampleX(); }
        [[nodiscard]] size_t getNumFeature() const noexcept { return kernel.getNumFeature(); }
        [[nodiscard]] size_t getNumSamples() const noexcept { return kernel.getOrder(); }
        [[nodiscard]] const auto& getCovarLU() const noexcept { return covarLU; }
        /* Setters */
        void setMeanFn(MeanFnPtr meanFn_) noexcept { meanFn = std::move(meanFn_); }
    };

    template<Scalar T>
    GPModel<T>::GPModel(size_t numFeature, MeanFnPtr meanFn_) : kernel(numFeature), meanFn(std::move(meanFn_)) {
        assert(numFeature > 0);
    }
    /**
     * \returns marginal likelihood
     */
    template<Scalar T>
    CoDiff<T> GPModel<T>::regression(const MatrixND<Tv>& sampleX, const VectorND<Tv>& sampleY, const auto& uncertainty) {
        assert(sampleX.getRow() == getNumFeature());
        assert(sampleX.getCol() == sampleY.getLength());
        kernel.setSampleX(sampleX);
        covarLU.resize(getNumSamples());

        auto& covars = covarLU.getMatrixLU();
        const Tv var = kernel.getVar();
        assert(!var.isNegative());
        covars.flatten() = kernel.values().flatten();
        covars.diag() = var + uncertainty;
        covarLU.compute();

        VectorND<Tv> residual = sampleY;
        if (meanFn) {
            const VectorND<Tv> deltaY = VectorND<Tv>::generate([&](size_t i) {
                return (*meanFn)(sampleX.col(i));
            }, residual.getLength());
            residual -= deltaY;
        }
        coeffs = covarLU.inv() * residual;
        const Tv likelihood = Tv(-0.5) * (residual * coeffs + covarLU.lnAbsDet() + ln(Tv(2) * MathConst<Tv>::pi));
        if constexpr (T::isDiffable()) {
            const auto& l = co_yield likelihood;
            kernel.reverse(Tv(2) * l.grad() * reciprocal_elem(coeffs * coeffs.transpose() - MatrixND<Tv>(covarLU.inv())));
        }
        else
            co_return likelihood;
    }

    template<Scalar T>
    auto GPModel<T>::predict(const VectorND<Tv>& x) const -> Vector2D<Tv> {
        assert(x.getLength() == getNumFeature());
        const Tv priori = meanFn ? (*meanFn)(x) : Tv(0);
        if (getNumSamples() == 0) [[unlikely]]
            return {priori, Tv(1)};
        auto buffer = VectorND<Tv>::generate([&](size_t i) { return kernel.dot(x, i); }, getNumSamples());
        auto sol = VectorND<Tv>(covarLU.inv() * buffer);
        Tv mean = priori + buffer * coeffs;
        Tv devia = sqrt(std::max(kernel.getVar() - buffer * sol, Tv(0)));
        return {mean, devia};
    }

    template<Scalar T>
    void GPModel<T>::swap(This& obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        kernel.swap(obj.kernel);
        meanFn.swap(obj.meanFn);
        covarLU.swap(obj.covarLU);
        coeffs.swap(obj.coeffs);
    }

    template<Scalar T>
    class GPModel<T>::GaussKernel : public RValueMatrix<GaussKernel, T> {
        using This = GaussKernel;
        using Base = RValueMatrix<This, T>;

        MatrixND<Tv> sampleX;
        VectorND<T> alpha;
        T svar;
    public:
        explicit GaussKernel(size_t numFeature);
        GaussKernel(VectorND<Tv> alpha, Tv svar);
        GaussKernel(const This&) = default;
        GaussKernel(This&&) noexcept = default;
        ~GaussKernel() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t r, size_t c) const;
        [[nodiscard]] Tv calc_value(size_t r, size_t c) const;
        [[nodiscard]] Tv dot(const VectorND<Tv>& x, size_t i) const;

        void step(auto& opt) noexcept;
        void zero_grad() noexcept;

        [[nodiscard]] auto&& transpose(this auto&& self) noexcept { return std::forward<decltype(self)>(self); }
        /* Getters */
        [[nodiscard]] const auto& getSampleX() const noexcept { return sampleX; }
        [[nodiscard]] size_t getOrder() const noexcept { return sampleX.getCol(); }
        [[nodiscard]] size_t getNumFeature() const noexcept { return alpha.getLength(); }
        [[nodiscard]] const auto& getAlpha() const noexcept { return alpha; }
        [[nodiscard]] Tv getVar() const noexcept { return abs(svar.value()); }
        /* Setters */
        void setSampleX(const MatrixND<Tv>& sample) { sampleX = sample; }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static auto getMajor() noexcept { return MatrixMajor::BothMajor; }
    };

    template<Scalar T>
    GPModel<T>::GaussKernel::GaussKernel(size_t numFeature) : GaussKernel(VectorND<Tv>(numFeature, 1), 1) {}

    template<Scalar T>
    GPModel<T>::GaussKernel::GaussKernel(VectorND<Tv> alpha, Tv svar) : alpha(std::move(alpha)), svar(svar) {
        static_assert(Base::isStaticSquare());
    }

    template<Scalar T>
    CoDiff<T> GPModel<T>::GaussKernel::calc(size_t r, size_t c) const {
        return exp(-square(alpha * (sampleX.col(r) - sampleX.col(c)))) * abs(svar);
    }

    template<Scalar T>
    auto GPModel<T>::GaussKernel::calc_value(size_t r, size_t c) const -> Tv {
        return exp(-square(alpha.values() * (sampleX.col(r) - sampleX.col(c)))) * abs(svar.value());
    }

    template<Scalar T>
    auto GPModel<T>::GaussKernel::dot(const VectorND<Tv>& x, size_t i) const -> Tv {
        return exp(-square(alpha.values() * (x - sampleX.col(i)))) * abs(svar.value());
    }

    template<Scalar T>
    void GPModel<T>::GaussKernel::step(auto& opt) noexcept {
        opt.step(alpha, svar);
    }

    template<Scalar T>
    void GPModel<T>::GaussKernel::zero_grad() noexcept {
        alpha.zero_grad();
        svar.zero_grad();
    }
}
