/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Eigen/SymmEigenSolver.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiagMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DiffVector.h"
#include "Physica/Core/Utils/Container/Array.h"
#include "DQMCImpl/HubbardParams.h"
#include "DQMCImpl/ImagKinetic.h"

namespace Physica {
    template<Scalar T>
    class ElasticDQMC {
        using This = ElasticDQMC<T>;
        using Params = HubbardParams<T>;
        using GreenPair = ImagKinetic<T>::GreenPair;

        using Tr = T::RealType;
        using Tc = T::ComplexType;
        using Tv = T::ValueType;
        using Trv = Tr::ValueType;

        constexpr static bool isComplex = T::isComplex();
    private:
        Params params;
        VectorND<Trv> rSquareOmegas;
        VectorND<Trv> probs;
        Array<int> sites;
        GreenPair greens;
        T correction;

        MatrixND<T> actionR;
        SymmEigenSolver<T> eig;

        T lnAbsDet;
        uint64_t numTotal = 0;
        uint64_t numAccept = 0;
    public:
        ElasticDQMC() = delete;
        ElasticDQMC(Params params_, Trv freqDensity);
        ElasticDQMC(const This&) = default;
        ElasticDQMC(This&&) noexcept = default;
        ~ElasticDQMC() = default;
        /* Operators */
        This& operator=(This obj) noexcept { swap(obj); return *this; }
        /* Operations */
        template<RNG R>
        void step_random();

        template<RNG R>
        void step();
        template<RNG R>
        void step_for(int numStep);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] const auto& getParams() const noexcept { return params; }
        [[nodiscard]] int getNumSite() const noexcept { return params.getNumSite(); }
        [[nodiscard]] int getNumFreq() const noexcept { return rSquareOmegas.getLength(); }
        [[nodiscard]] int getNumSplit() const noexcept { return params.getNumSplit(); }
        [[nodiscard]] const auto& getAuxField() const noexcept { return actionR; }
        [[nodiscard]] const auto& getGreens() const noexcept { return greens; }
        [[nodiscard]] const auto& getLnAbsDet() const noexcept { return lnAbsDet; }
        [[nodiscard]] constexpr static Trv getSign() noexcept { return 1; }
        [[nodiscard]] constexpr static Trv getRSign() noexcept { return 1; }
        [[nodiscard]] uint64_t getNumTotal() const noexcept { return numTotal; }
        [[nodiscard]] uint64_t getNumAccept() const noexcept { return numAccept; }
        /* Setters */
        void setChemMu(Tr mu);
        /* Static members */
        [[nodiscard]] static int calcFreqCutoff(Trv beta, Trv freqDensity) noexcept;
        [[nodiscard]] static T calcLocalCorrection(T beta, T repelU, T chemMu, int numFreq) noexcept;
    private:
        template<RNG R>
        [[nodiscard]] T randAuxField();
        [[nodiscard]] T diagonalize();
        [[nodiscard]] T calcGreens();
    };

    template<Scalar T>
    ElasticDQMC<T>::ElasticDQMC(Params params_, Trv freqDensity)
            : params(std::move(params_))
            , rSquareOmegas(calcFreqCutoff(params.getBeta(), freqDensity))
            , probs(params.getNumSite())
            , sites(params.getNumSite())
            , greens(2, params.getNumSite())
            , correction(calcLocalCorrection(params.getBeta(), params.getRepelU(), params.getChemMu(), getNumFreq()))
            , actionR(params.getHoppingMatrix() * params.getBeta())
            , eig(params.getNumSite(), true) {
        assert(freqDensity.isPositive());
        for (size_t i = 0; i < rSquareOmegas.getLength(); ++i)
            rSquareOmegas[i] = T(2 * i + 1);
        rSquareOmegas *= MathConst<T>::pi;
        rSquareOmegas = reciprocal(square(rSquareOmegas));

        for (int i = 0; i < params.getNumSite(); ++i)
            sites[i] = i;
    }

    template<Scalar T>
    template<RNG R>
    void ElasticDQMC<T>::step_random() {
        for (int i = 0; i < getNumSite(); ++i)
            actionR[i, i] = randAuxField<R>();
        lnAbsDet = calcGreens();
    }

    template<Scalar T>
    template<RNG R>
    void ElasticDQMC<T>::step() {
        eig.setNeedEigenvectors(false);
        std::ranges::shuffle(sites, R::getInstance());
        probs.template random_uniform<R>();
        for (auto [prob, site] : zip(probs, sites)) {
            const T save = std::exchange(actionR[site, site], randAuxField<R>());

            const auto lnAbsDet1 = diagonalize();
            const bool accept = prob < exp(lnAbsDet1 - lnAbsDet);
            if (accept) {
                lnAbsDet = lnAbsDet1;
                numAccept += 1;
            }
            else
                actionR[site, site] = save;
            numTotal += 1;
        }
        eig.setNeedEigenvectors(true);
        lnAbsDet = calcGreens();
    }

    template<Scalar T>
    template<RNG R>
    void ElasticDQMC<T>::step_for(int numStep) {
        assert(numStep >= 0 && "[Error]: Invalid step num");
        for (int _ = 0; _ < numStep; ++_)
            step<R>();
    }

    template<Scalar T>
    void ElasticDQMC<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        params.swap(obj.params);
        rSquareOmegas.swap(obj.rSquareOmegas);
        greens.swap(obj.greens);
        correction.swap(obj.correction);

        actionR.swap(obj.actionR);
        eig.swap(obj.eig);
        sites.swap(obj.sites);
        probs.swap(obj.probs);

        lnAbsDet.swap(obj.lnAbsDet);
        std::swap(numTotal, obj.numTotal);
        std::swap(numAccept, obj.numAccept);
    }

    template<Scalar T>
    void ElasticDQMC<T>::setChemMu(Tr mu) {
        params.setChemMu(mu);
        correction = calcLocalCorrection(params.getBeta(), params.getRepelU(), mu, getNumFreq());
    }

    template<Scalar T>
    int ElasticDQMC<T>::calcFreqCutoff(Trv beta, Trv freqDensity) noexcept {
        int i = static_cast<int>((beta * freqDensity).toMachine() * 0.25);
        return std::max(i, 1) * 4; // Multiple of 4 so that SIMD works
    }
    /**
     * Simple correction on infinite summation
     *
     * Reference:
     * [1] Phys. Rev. B 110, 085132 (2024); https://doi.org/10.1103/PhysRevB.110.085132
     */
    template<Scalar T>
    T ElasticDQMC<T>::calcLocalCorrection(T beta, T repelU, T chemMu, int numFreq) noexcept {
        const T shift = chemMu - repelU * 0.5;
        if (shift.isSubNormal())
            return 0; // Zero limit

        const T c = beta * shift;
        if (c.isSubNormal())
            return 0;

        auto calcBetaFreq = [](int m) static noexcept {
            return Trv(2 * m + 1) * MathConst<T>::pi;
        };
        T omega1 = calcBetaFreq(numFreq);
        T omega2 = calcBetaFreq(numFreq + 1);

        auto calcPlusMinus = [=](T omega) noexcept {
            return Trv(-2) * (c / (square(c) + square(omega)));
        };
        return fma(T(5), calcPlusMinus(omega2), calcPlusMinus(omega1)) / Trv(12)
             + fma(arctan(omega2 / c), MathConst<T>::inv_pi, unit(shift) * -0.5);
    }

    template<Scalar T>
    template<RNG R>
    T ElasticDQMC<T>::randAuxField() {
        Tr betaU = params.getBeta() * params.getRepelU();
        Vector3D<Tr> shifts{-betaU, 0, betaU};
        const Tr shift = shifts[std::uniform_int_distribution<int>(0, 2)(R::getInstance())];
        return T::template random_normal<R>() * sqrt(betaU) + shift;
    }

    template<Scalar T>
    auto ElasticDQMC<T>::diagonalize() -> T {
        const Tr shift = params.getBeta() * fma(params.getRepelU(), Tr(-0.5), params.getChemMu());
        T lnAbsDet = 0;
        for (int _ = 0; _ < 2; ++_) {
            eig.compute(actionR);
            const auto eigenvalues = VectorND<Trv>(eig.getEigenvalues());
            lnAbsDet += ln1p_elem(square(eigenvalues - shift) * rSquareOmegas.transpose()).sum();
            actionR.diag() = -actionR.diag();
        }
        const Tr betaU = params.getBeta() * params.getRepelU();
        lnAbsDet -= softplus(lncosh(actionR.diag()) + fma(betaU, Trv(-0.5), MathConst<Trv>::ln2)).sum();
        return lnAbsDet;
    }

    template<Scalar T>
    auto ElasticDQMC<T>::calcGreens() -> T {
        const Tr shift = params.getBeta() * fma(params.getRepelU(), Tr(-0.5), params.getChemMu());
        using Tf = Diff<T, DiffMode::Reverse>;
        T lnAbsDet = 0;
        for (int spin : {0, 1}) {
            eig.compute(actionR);
            auto eigenvalues = VectorND<Tf>(eig.getEigenvalues());
            lnAbsDet += ln1p_elem(square(eigenvalues - shift) * rSquareOmegas.transpose()).sum().reverse();
            actionR.diag() = -actionR.diag();

            auto& green = greens[spin];
            MatrixND<T> temp = eig.getEigenvectors() * DiagMatrix<T>(eigenvalues.grads());
            green = temp * eig.getEigenvectors().transpose();
            green.diag() += Trv(0.5) + correction;
        }
        const Tr betaU = params.getBeta() * params.getRepelU();
        lnAbsDet -= softplus(lncosh(actionR.diag()) + fma(betaU, Trv(-0.5), MathConst<Trv>::ln2)).sum();
        return lnAbsDet;
    }
}
