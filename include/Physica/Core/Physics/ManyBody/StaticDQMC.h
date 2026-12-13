/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Parallel/Parallel.h"
#include "Physica/Core/Utils/Container/Array.h"
#include "DQMCImpl/HubbardParams.h"
#include "DQMCImpl/ImagKinetic.h"
#include "DQMCImpl/StaticAction.h"

namespace Physica {
    template<Scalar T>
    class StaticDQMC {
        using This = StaticDQMC<T>;
        using Params = HubbardParams<T>;
        using GreenPair = ImagKinetic<T>::GreenPair;

        using Tr = T::RealType;
        using Tc = T::ComplexType;
        using Tv = T::ValueType;

        constexpr static bool isComplex = T::isComplex();
    private:
        Params params;
        Array<StaticAction<T>, 2> actions;
        VectorND<Tr> auxField;
        VectorND<Tr> probs;
        Array<int> sites;
        GreenPair greens;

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
        [[nodiscard]] const auto& getAuxField() const noexcept { return auxField; }
        [[nodiscard]] const auto& getGreens() const noexcept { return greens; }
        [[nodiscard]] const auto& getLnAbsDet() const noexcept { return lnAbsDet; }
        [[nodiscard]] constexpr static Tr getSign() noexcept { return 1; }
        [[nodiscard]] constexpr static Tr getRSign() noexcept { return 1; }
        [[nodiscard]] uint64_t getNumTotal() const noexcept { return numTotal; }
        [[nodiscard]] uint64_t getNumAccept() const noexcept { return numAccept; }
        /* Setters */
        void setChemMu(Tr mu);
    private:
        template<RNG R>
        [[nodiscard]] Tr randAuxField();
        template<ExecutePolicy P>
        [[nodiscard]] T diagonalize();
        template<ExecutePolicy P>
        [[nodiscard]] T calcGreens();
    };

    template<Scalar T>
    StaticDQMC<T>::StaticDQMC(Params params_)
            : params(std::move(params_))
            , actions(2, params)
            , auxField(params.getNumSite(), Tr(0))
            , probs(params.getNumSite())
            , sites(params.getNumSite())
            , greens(2, params.getNumSite()) {
        for (int i = 0; i < params.getNumSite(); ++i)
            sites[i] = i;
    }

    template<Scalar T>
    template<RNG R>
    void StaticDQMC<T>::step_random() {
        for (auto& elem : auxField)
            elem = randAuxField<R>();
        lnAbsDet = calcGreens<Sequential>();
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    void StaticDQMC<T>::step() {
        std::ranges::shuffle(sites, R::getInstance());
        probs.template random_uniform<R>();
        for (auto [prob, site] : zip(probs, sites)) {
            const Tr save = std::exchange(auxField[site], randAuxField<R>());

            const auto lnAbsDet1 = diagonalize<P>();
            const bool accept = prob < exp(lnAbsDet1 - lnAbsDet);
            if (accept) {
                lnAbsDet = lnAbsDet1;
                numAccept += 1;
            }
            else
                auxField[site] = save;
            numTotal += 1;
        }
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

        actions.swap(obj.actions);
        auxField.swap(obj.auxField);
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
        for (auto& stat : actions)
            stat.setBetaMu(params.calcBetaMu());
    }

    template<Scalar T>
    template<RNG R>
    auto StaticDQMC<T>::randAuxField() -> Tr {
        Tr betaU = params.getBeta() * params.getRepelU();
        Vector3D<Tr> shifts{-betaU, 0, betaU};
        const Tr shift = shifts[std::uniform_int_distribution<int>(0, 2)(R::getInstance())];
        return Tr::template random_normal<R>() * sqrt(betaU) + shift;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto StaticDQMC<T>::diagonalize() -> T {
        Vector2D<T> lnAbsDets;
        parallel_for<P>([this, &lnAbsDets](size_t spin) {
            auto& stat = actions[spin];
            stat.compute(auxField, int(spin), false);
            lnAbsDets[spin] = stat.calcLnDet();
        }, 2).wait();

        T lnAbsDet = lnAbsDets.sum();
        const Tr betaU = params.getBeta() * params.getRepelU();
        lnAbsDet -= softplus(lncosh(auxField) + fma(betaU, Tr(-0.5), MathConst<Tr>::ln2)).sum();
        return lnAbsDet;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto StaticDQMC<T>::calcGreens() -> T {
        Vector2D<T> lnAbsDets;
        parallel_for<P>([this, &lnAbsDets](size_t spin) {
            auto& stat = actions[spin];
            stat.compute(auxField, int(spin), true);
            lnAbsDets[spin] = stat.calcLnDet();
            greens[spin] = stat.calcGreen();
        }, 2).wait();

        T lnAbsDet = lnAbsDets.sum();
        const Tr betaU = params.getBeta() * params.getRepelU();
        lnAbsDet -= softplus(lncosh(auxField) + fma(betaU, Tr(-0.5), MathConst<Tr>::ln2)).sum();
        return lnAbsDet;
    }
}
