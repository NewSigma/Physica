/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Physics/MC/HamiltonMC.h"
#include "DQMCImpl/ActionMatrix.h"
#include "DQMCImpl/BandedSolver.h"
#include "DQMCImpl/FullSolver.h"
#include "DQMCImpl/MatsubaraTail.h"
#include "DQMCImpl/ImagKinetic.h"
#include <variant>

namespace Physica {
    template<Scalar T>
    class FreqDQMC {
        using This = FreqDQMC<T>;
        using Tr = T::RealType;
        using Trv = Tr::ValueType;

        using Cell = MDCell<Tr, 1>;
        using GreenPair = ImagKinetic<Tr>::GreenPair;
        using Solver = std::variant<BandedSolver<T>, FullSolver<T>>;
    public:
        constexpr static int DefaultNumWarmup = HamiltonMC<Tr>::DefaultNumWarmup;
    private:
        ActionMatrix<T> action;
        MatsubaraTail<Tr> corrector;
        Solver solver;
        HamiltonMC<Tr> hmc;
        VectorND<Tr> luPos;

        GreenPair greens;
        Trv lnWeight = Trv::nan();
        Trv sign = 1;
    public:
        FreqDQMC(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson);
        FreqDQMC(const This&) = default;
        FreqDQMC(This&&) noexcept = default;
        ~FreqDQMC() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        template<RNG R>
        void step_random();
        template<RNG R, ExecutePolicy P = Sequential>
        auto warmup(int numWarmup = DefaultNumWarmup);
        template<RNG R, ExecutePolicy P = Sequential>
        Trv step();
        template<RNG R, ExecutePolicy P = Sequential>
        void step_for(int numStep);
        template<RNG R, ExecutePolicy P = Sequential>
        Trv step_banded();
        template<RNG R, ExecutePolicy P = Sequential>
        Trv step_full();

        template<ExecutePolicy P = Sequential>
        [[nodiscard]] Trv potentialV(const Vector auto& pos);
        template<ExecutePolicy P = Sequential>
        [[nodiscard]] Trv potentialV(const Cell& cell);
        template<ExecutePolicy P = Sequential>
        void forceAsync(const Vector auto& pos, Vector auto& result);
        template<ExecutePolicy P = Sequential>
        void forceAsync(const Cell& cell, Vector auto& result);

        Tr calcBerry();
        /* Getters */
        [[nodiscard]] const auto& getParams() const noexcept { return action.getParams(); }
        [[nodiscard]] auto&& getAuxField(this auto&& self) noexcept { return self.action.getAuxField(); }
        [[nodiscard]] int getNumSite() const noexcept { return getParams().getNumSite(); }
        [[nodiscard]] int getNumFreq() const noexcept { return action.getNumFreq(); }
        [[nodiscard]] int getMaxBoson() const noexcept { return action.getMaxBoson(); }
        [[nodiscard]] auto&& getHMC(this auto&& self) noexcept { return self.hmc; }
        [[nodiscard]] const auto& getGreens() noexcept { return greens; }
        [[nodiscard]] Trv getSign() const noexcept { return sign; }
        /* Setters */
        void setChemMu(Tr mu);
        /* Static members */
        [[nodiscard]] consteval static bool isPeriodBoundary() noexcept { return false; }
        [[nodiscard]] static int calcFreqCutoff(Trv beta, Trv freqDensity) noexcept;
    private:
        template<ExecutePolicy P>
        void updateLU(const Vector auto& pos);
        template<ExecutePolicy P>
        auto calcGreen();
        /* Getters */
        [[nodiscard]] Trv getBetaU() const noexcept;
        /* Static members */
        [[nodiscard]] static ActionMatrix<T> makeAction(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson);
        [[nodiscard]] static Solver selectSolver(const ActionMatrix<T>& action);
        [[nodiscard]] static VectorND<Trv> makeDefaultMass(const Matrix auto& auxField);
        /* Friends */
        friend class device_obj<This>;
    };

    template<Scalar T>
    FreqDQMC<T>::FreqDQMC(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson)
            : action(makeAction(std::move(params_), freqDensity, maxBoson))
            , corrector(action.getParams(), action.getNumFreq(), action.getMaxBoson())
            , solver(selectSolver(action))
            , hmc(makeDefaultMass(getAuxField()))
            , greens(2, getNumSite()) {}

    template<Scalar T>
    template<RNG R>
    void FreqDQMC<T>::step_random() {
        action.template random_normal<R>();
        luPos.resize(0);

        VectorND<Tr> init(getAuxField().getSize() * 2);
        init.read(getAuxField());
        hmc.setInitPosition(std::move(init));
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto FreqDQMC<T>::warmup(int numWarmup) {
        return hmc.template warmup<R, P>(*this, numWarmup, [this]() {
            hmc.template step_radial<R>(*this);
        });
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto FreqDQMC<T>::step() -> Trv {
        Trv acceptR = hmc.template step<R, P>(*this);
        hmc.template step_radial<R>(*this);
        bool hasAuxField = !getBetaU().isSubNormal();
        if (hasAuxField) {
            getAuxField().read(hmc.getSample());
            updateLU<P>(hmc.getSample());
        }
        else {
            getAuxField().zeros();
            updateLU<P>(VectorND<Tr>(getAuxField().getSize() * 2, Tr(0)));
        }
        calcGreen<P>().wait();
        return acceptR;
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    void FreqDQMC<T>::step_for(int numStep) {
        for (int _ = 0; _ < numStep; ++_)
            step<R, P>();
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto FreqDQMC<T>::step_banded() -> Trv {
        if (!std::holds_alternative<BandedSolver<T>>(solver)) {
            solver.template emplace<BandedSolver<T>>(action);
            luPos.resize(0);
        }
        return step<R, P>();
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto FreqDQMC<T>::step_full() -> Trv {
        if (!std::holds_alternative<FullSolver<T>>(solver)) {
            solver.template emplace<FullSolver<T>>(action);
            luPos.resize(0);
        }
        return step<R, P>();
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto FreqDQMC<T>::potentialV(const Vector auto& pos) -> Trv {
        assert(pos.getLength() == getAuxField().getSize() * 2 && "[Error]: Real matrix contains 2x number of elements of complex matrix");
        getAuxField().read(pos);
        updateLU<P>(pos);

        bool noAuxField = getBetaU().isSubNormal();
        if (noAuxField)
            return -lnWeight;

        MatrixND<Tr> buffer = getAuxField().squaredNorms();
        buffer *= reciprocal(getBetaU());
        buffer.row(0) *= Trv(0.5);
        return buffer.sum() - lnWeight;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto FreqDQMC<T>::potentialV(const Cell& cell) -> Trv {
        return potentialV<P>(cell.getPos().flatten());
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void FreqDQMC<T>::forceAsync(const Vector auto& pos, Vector auto& result) {
        assert(result.getLength() == pos.getLength());
        assert(result.getLength() == getAuxField().getSize() * 2);
        getAuxField().read(pos);
        updateLU<P>(pos);

        const int numSite = getNumSite();
        auto spinFs = Array<MatrixND<T>, 2>::generate([this](size_t) {
            const auto& aux = getAuxField();
            return MatrixND<T>::zeros(aux.getRow(), aux.getCol());
        });

        auto task = parallel_for<P>([this, &spinFs, numSite](size_t spin) {
            const Trv factor = spin == 0 ? 1 : -1;
            auto& spinF = spinFs[spin];
            std::visit([&](auto& s) {
                for (int site = 0; site < numSite; ++site)
                    for (int freq = 0; freq < getMaxBoson(); ++freq)
                        spinF[freq, site] = s.calcForceSector(int(spin), freq)[site] * factor;
            }, solver);
        }, 2);

        MatrixND<T> force(getAuxField().getRow(), getAuxField().getCol());
        bool noAuxField = getBetaU().isSubNormal();
        if (noAuxField)
            force.zeros();
        else {
            force = -getAuxField() * (Trv(2) / getBetaU());
            force.row(0) *= Trv(0.5);
        }
        task.wait();

        for (int spin = 0; spin < 2; ++spin)
            force += spinFs[spin] + corrector.calcForce(getAuxField(), spin);
        result.read(force);
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void FreqDQMC<T>::forceAsync(const Cell& cell, Vector auto& result) {
        forceAsync<P>(cell.getPos().flatten(), result);
    }

    template<Scalar T>
    auto FreqDQMC<T>::calcBerry() -> Tr {
        VectorND<Tr> pos(getAuxField().getSize() * 2);
        pos.read(getAuxField());
        updateLU<Sequential>(pos);

        const int numSite = getNumSite();
        Tr result = 0;
        for (size_t spin = 0; spin < 2; ++spin)
            std::visit([&](auto& s) { result -= s.calcBerrySector(action, int(spin)); }, solver);
        const Tr background = reciprocal(Trv(1) + square(divide(getParams().calcBetaMu(), action.getMatsubara().diag().head(getNumFreq())))).sum() * (4 * numSite);
        return result - background;
    }

    template<Scalar T>
    void FreqDQMC<T>::setChemMu(Tr mu) {
        action.setChemMu(mu);
        luPos.resize(0);
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void FreqDQMC<T>::updateLU(const Vector auto& pos) {
        if (pos != luPos) {
            const auto [lnAbsDet, sgnDet] = std::visit([this](auto& s) { return s.template compute<P>(action); }, solver);
            lnWeight = Trv(lnAbsDet)
                     + corrector.calcLnDet(getAuxField(), 0)
                     + corrector.calcLnDet(getAuxField(), 1);
            sign = Trv(sgnDet.real());
            luPos = pos;
        }
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto FreqDQMC<T>::calcGreen() {
        for (int spin = 0; spin < 2; ++spin)
            greens[spin] = corrector.calcGreen(getAuxField(), spin);

        return parallel_for<P>([this](size_t spin) {
            std::visit([this, spin](auto& s) {
                greens[spin] += s.calcFreqSector(int(spin)).reals();
            }, solver);
        }, 2);
    }

    template<Scalar T>
    auto FreqDQMC<T>::getBetaU() const noexcept -> Trv {
        return getParams().getBeta() * getParams().getRepelU();
    }

    template<Scalar T>
    auto FreqDQMC<T>::makeAction(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson) -> ActionMatrix<T> {
        const int numFreq = calcFreqCutoff(params_.getBeta(), freqDensity);
        return ActionMatrix<T>(std::move(params_), numFreq, maxBoson);
    }

    template<Scalar T>
    int FreqDQMC<T>::calcFreqCutoff(Trv beta, Trv freqDensity) noexcept {
        int i = static_cast<int>((beta * freqDensity).toMachine() * 0.25);
        return std::max(i, 1) * 4; // Multiple of 4 so that SIMD works
    }

    template<Scalar T>
    auto FreqDQMC<T>::selectSolver(const ActionMatrix<T>& action) -> Solver {
        if (2 * action.getMaxBoson() <= action.getNumFreq()) // Based on benchmark
            return BandedSolver<T>(action);
        return FullSolver<T>(action);
    }

    template<Scalar T>
    auto FreqDQMC<T>::makeDefaultMass(const Matrix auto& auxField) -> VectorND<Trv> {
        constexpr int Major = auxField.getMajor();
        VectorND<Trv> result(auxField.getSize() * 2, 1);
        auto mat = result.template reshape<Major>(auxField.getRow(), auxField.getCol() * 2);
        if (mat.getRow() > 1)
            mat.bottomRows(1) *= Trv(2);
        return result;
    }

}
