/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include "Physica/Core/Scalar/Scalar.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "GreenSampler/ScalarSampler.h"

namespace Physica {
    /**
     * Reference:
     * [1] Phys. Rev. E 105, 045311 (2022); https://doi.org/10.1103/PhysRevE.105.045311
     */
    template<Scalar T>
    class MilesDoping {
        using This = MilesDoping<T>;
        using Tr = T::RealType;
        using Trv = Tr::ValueType;
    private:
        Tr kappa0;
        VectorND<Tr> mus;
    public:
        MilesDoping(Tr kappa0_, int numStep_);
        MilesDoping(const This&) = default;
        MilesDoping(This&&) noexcept = default;
        ~MilesDoping() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        template<RNG R>
        [[nodiscard]] std::pair<Tr, Tr> solve(Tr target, Tr mu, auto& dqmc, auto&&... args);

        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] const auto& getChemMus() const noexcept { return mus; }
        [[nodiscard]] size_t getNumSteps() const noexcept { return mus.getLength() - 1; }
    private:
        bool isSaneDensity(Tr rho) noexcept;
    };

    template<Scalar T>
    MilesDoping<T>::MilesDoping(Tr kappa0_, int numStep_)
            : kappa0(kappa0_)
            , mus(size_t(numStep_) + 1) {
        assert(kappa0.isPositive() && "[Error]: Initial compressibility must be positive");
        assert(numStep_ > 0 && "[Error]: At least one step is required");
    }

    template<Scalar T>
    auto MilesDoping<T>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    template<RNG R>
    auto MilesDoping<T>::solve(const Tr target, Tr mu, auto& dqmc, auto&&... args) -> std::pair<Tr, Tr> {
        assert(isSaneDensity(target) && "[Error]: Invalid density");
        const Tr factor = dqmc.getParams().getBeta() * Tr(dqmc.getNumSite());

        const size_t numStep = getNumSteps();
        ScalarSampler<T> rhoSampler(dqmc.getParams(), numStep);
        ScalarSampler<T> rho2Sampler(dqmc.getParams(), numStep);
        dqmc.setChemMu(mu);
        mus[0] = mu;
        for (size_t i = 0; i < numStep; ++i) {
            dqmc.template step<R>(std::forward<decltype(args)>(args)...);
            rhoSampler.sample(dqmc.getGreens(), dqmc.getSign(), ScalarSampler<T>::Density);
            rho2Sampler.sample(dqmc.getGreens(), dqmc.getSign(), ScalarSampler<T>::Density2);

            const size_t start = (i + 1) / 2;
            const auto seg = mus.segment(start, i + 1);
            const Tr mu_ave = seg.mean();
            const Tr mu_var = seg.variance();
            const Tr rho_ave = (rhoSampler.getObserves().segment(start, i + 1).mean() / rhoSampler.getSigns().segment(start, i + 1).mean()).real();
            const Tr rho2_ave = (rho2Sampler.getObserves().segment(start, i + 1).mean() / rho2Sampler.getSigns().segment(start, i + 1).mean()).real();
            const Tr rho_var = fma(-rho_ave, rho_ave, rho2_ave);

            const Tr kappaFluc = factor * rho_var;
            const Tr kappaMin = kappa0 / sqrt(Tr(i + 1));
            Tr kappaMax = Tr(std::numeric_limits<Trv>::max());
            if (!mu_var.isSubNormal()) {
                Tr kappa = sqrt(abs(rho_var / mu_var));
                if (kappa.isFinite())
                    kappaMax = kappa;
            }
            const Tr kappa = std::max(kappaMin, std::min(kappaMax, kappaFluc));
            if (isSaneDensity(rho_ave)) {
                mu = mu_ave + (target - rho_ave) / kappa;
                dqmc.setChemMu(mu);
            }
            mus[i + 1] = mu;
        }
        const size_t start = numStep / 2;
        const Tr mu_ave = mus.segment(start, numStep).mean();
        const Tr rho_ave = (rhoSampler.getObserves().segment(start, numStep).mean() / rhoSampler.getSigns().segment(start, numStep).mean()).real();
        return {mu_ave, rho_ave};
    }

    template<Scalar T>
    void MilesDoping<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(kappa0, obj.kappa0);
        mus.swap(obj.mus);
    }

    template<Scalar T>
    bool MilesDoping<T>::isSaneDensity(Tr rho) noexcept {
        return Tr(0) <= rho && rho <= Tr(2);
    }
}
