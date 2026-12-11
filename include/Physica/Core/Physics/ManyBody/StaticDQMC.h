/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Eigen/SymmEigenSolver.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiagMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Parallel/Parallel.h"
#include "Physica/Core/Utils/Container/Array.h"
#include "DQMCImpl/HubbardParams.h"
#include "DQMCImpl/ImagKinetic.h"

namespace Physica {
    template<Scalar T>
    class StaticDQMC {
        using This = StaticDQMC<T>;
        using Params = HubbardParams<T>;
        using GreenPair = ImagKinetic<T>::GreenPair;

        using Tr = T::RealType;
        using Tc = T::ComplexType;
        using Tv = T::ValueType;
        using Trv = Tr::ValueType;

        constexpr static bool isComplex = T::isComplex();
    private:
        Params params;
        VectorND<Trv> probs;
        Array<int> sites;
        GreenPair greens;
        MatrixND<T> actionR;
        Array<SymmEigenSolver<T>, 2> eigs;

        T lnAbsDet;
        uint64_t numTotal = 0;
        uint64_t numAccept = 0;
    public:
        StaticDQMC() = delete;
        explicit StaticDQMC(Params params_);
        StaticDQMC(const This&) = default;
        StaticDQMC(This&&) noexcept = default;
        ~StaticDQMC() = default;
        /* Operators */
        This& operator=(This obj) noexcept { swap(obj); return *this; }
        /* Operations */
        template<RNG R>
        void step_random();

        template<RNG R, ExecutePolicy P = Sequential>
        void step();
        template<RNG R, ExecutePolicy P = Sequential>
        void step_for(int numStep);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] const auto& getParams() const noexcept { return params; }
        [[nodiscard]] int getNumSite() const noexcept { return params.getNumSite(); }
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
    private:
        template<RNG R>
        [[nodiscard]] T randAuxField();
        template<ExecutePolicy P>
        [[nodiscard]] T diagonalize();
        template<ExecutePolicy P>
        [[nodiscard]] T calcGreens();
    };

    template<Scalar T>
    StaticDQMC<T>::StaticDQMC(Params params_)
            : params(std::move(params_))
            , probs(params.getNumSite())
            , sites(params.getNumSite())
            , greens(2, params.getNumSite())
            , actionR(params.getHoppingMatrix() * params.getBeta())
            , eigs(2, params.getNumSite(), true) {
        for (int i = 0; i < params.getNumSite(); ++i)
            sites[i] = i;
    }

    template<Scalar T>
    template<RNG R>
    void StaticDQMC<T>::step_random() {
        for (int i = 0; i < getNumSite(); ++i)
            actionR[i, i] = randAuxField<R>();
        lnAbsDet = calcGreens<Sequential>();
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    void StaticDQMC<T>::step() {
        for (auto& eig : eigs)
            eig.setNeedEigenvectors(false);
        std::ranges::shuffle(sites, R::getInstance());
        probs.template random_uniform<R>();
        for (auto [prob, site] : zip(probs, sites)) {
            const T save = std::exchange(actionR[site, site], randAuxField<R>());

            const auto lnAbsDet1 = diagonalize<P>();
            const bool accept = prob < exp(lnAbsDet1 - lnAbsDet);
            if (accept) {
                lnAbsDet = lnAbsDet1;
                numAccept += 1;
            }
            else
                actionR[site, site] = save;
            numTotal += 1;
        }
        for (auto& eig : eigs)
            eig.setNeedEigenvectors(true);
        lnAbsDet = calcGreens<P>();
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    void StaticDQMC<T>::step_for(int numStep) {
        assert(numStep >= 0 && "[Error]: Invalid step num");
        for (int _ = 0; _ < numStep; ++_)
            step<R, P>();
    }

    template<Scalar T>
    void StaticDQMC<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        params.swap(obj.params);

        actionR.swap(obj.actionR);
        eigs.swap(obj.eigs);
        sites.swap(obj.sites);
        probs.swap(obj.probs);
        greens.swap(obj.greens);

        lnAbsDet.swap(obj.lnAbsDet);
        std::swap(numTotal, obj.numTotal);
        std::swap(numAccept, obj.numAccept);
    }

    template<Scalar T>
    void StaticDQMC<T>::setChemMu(Tr mu) {
        params.setChemMu(mu);
    }

    template<Scalar T>
    template<RNG R>
    T StaticDQMC<T>::randAuxField() {
        Tr betaU = params.getBeta() * params.getRepelU();
        Vector3D<Tr> shifts{-betaU, 0, betaU};
        const Tr shift = shifts[std::uniform_int_distribution<int>(0, 2)(R::getInstance())];
        return T::template random_normal<R>() * sqrt(betaU) + shift;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto StaticDQMC<T>::diagonalize() -> T {
        const Tr shift = params.getBeta() * fma(params.getRepelU(), Tr(-0.5), params.getChemMu());
        Vector2D<T> lnAbsDets;
        parallel_for<P>([this, &lnAbsDets, shift](size_t spin) {
            MatrixND<T> action = actionR;
            if (spin == 1)
                action.diag() = -action.diag();

            auto& eig = eigs[spin];
            eig.compute(action);
            const auto ev = VectorND<Trv>(eig.getEigenvalues());
            lnAbsDets[spin] = lncosh((ev - shift) * Trv(0.5)).sum();
        }, 2).wait();

        T lnAbsDet = lnAbsDets.sum();
        const Tr betaU = params.getBeta() * params.getRepelU();
        lnAbsDet -= softplus(lncosh(actionR.diag()) + fma(betaU, Trv(-0.5), MathConst<Trv>::ln2)).sum();
        return lnAbsDet;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto StaticDQMC<T>::calcGreens() -> T {
        const Tr shift = params.getBeta() * fma(params.getRepelU(), Tr(-0.5), params.getChemMu());
        Vector2D<T> lnAbsDets;
        parallel_for<P>([this, &lnAbsDets, shift](size_t spin) {
            MatrixND<T> action = actionR;
            if (spin == 1)
                action.diag() = -action.diag();

            auto& eig = eigs[spin];
            eig.compute(action);
            const auto ev = VectorND<Trv>(eig.getEigenvalues());
            lnAbsDets[spin] = lncosh((ev - shift) * Trv(0.5)).sum();

            VectorND<T> weights(ev.getLength());
            for (size_t k = 0; k < ev.getLength(); ++k)
                weights[k] = tanh((ev[k] - shift) * Trv(0.5)) * Trv(0.5); // Sum_m 2x / (omega_m^2 + x^2) = tanh(x / 2) / 2

            auto& green = greens[spin];
            MatrixND<T> temp = eig.getEigenvectors() * DiagMatrix<T>(weights);
            green = temp * eig.getEigenvectors().transpose();
            green.diag() += Trv(0.5);
        }, 2).wait();

        T lnAbsDet = lnAbsDets.sum();
        const Tr betaU = params.getBeta() * params.getRepelU();
        lnAbsDet -= softplus(lncosh(actionR.diag()) + fma(betaU, Trv(-0.5), MathConst<Trv>::ln2)).sum();
        return lnAbsDet;
    }
}
