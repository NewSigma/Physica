/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/DenseLU.h"
#include "Physica/Core/Physics/MC/HamiltonMC.h"
#include "DQMCImpl/ActionMatrix.h"
#include "DQMCImpl/ImagKinetic.h"

namespace Physica {
    template<Scalar T>
    class FreqDQMC {
        using This = FreqDQMC<T>;
        using Tr = T::RealType;
        using Tv = T::ValueType;
        using Trv = Tr::ValueType;

        using Cell = MDCell<Tr, 1>;
        using GreenPair = ImagKinetic<Tr>::GreenPair;
    private:
        Array<DenseLU<T, true>, 2> lu; // Pivoting is required for fp32 det/sign stability
        ActionMatrix<T> action;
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
        Trv step();
        template<RNG R, ExecutePolicy P = Sequential>
        void step_for(int numStep);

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
        [[nodiscard]] Trv getRSign() const noexcept { return getSign(); }
        /* Setters */
        void setChemMu(Tr mu);
        /* Static members */
        [[nodiscard]] consteval static bool isPeriodBoundary() noexcept { return false; }
        [[nodiscard]] static int calcFreqCutoff(Trv beta, Trv freqDensity) noexcept;
    private:
        template<ExecutePolicy P>
        void updateLU(const Vector auto& pos);
        [[nodiscard]] Vector2D<Trv> calcDet();
        template<ExecutePolicy P>
        auto calcGreen();
        /* Getters */
        [[nodiscard]] Trv getBetaU() const noexcept;
        /* Static members */
        [[nodiscard]] static ActionMatrix<T> makeAction(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson);
        [[nodiscard]] static VectorND<Trv> makeDefaultMass(const Matrix auto& auxField);
        /* Friends */
        friend class device_obj<This>;
    };

    template<Scalar T>
    FreqDQMC<T>::FreqDQMC(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson)
            : action(makeAction(std::move(params_), freqDensity, maxBoson))
            , hmc(makeDefaultMass(getAuxField()))
            , greens(2, getNumSite()) {
        size_t size = action.getOrder();
        for (auto& spinLU : lu)
            spinLU.resize(size);
    }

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

        auto [lnAD, sgnD] = calcDet();
        lnWeight = lnAD;
        sign = sgnD;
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
    template<ExecutePolicy P>
    auto FreqDQMC<T>::potentialV(const Vector auto& pos) -> Trv {
        assert(pos.getLength() == getAuxField().getSize() * 2 && "[Error]: Real matrix contains 2x number of elements of complex matrix");
        getAuxField().read(pos);
        updateLU<P>(pos);

        bool noAuxField = getBetaU().isSubNormal();
        if (noAuxField)
            return -calcDet()[0];

        MatrixND<Tr> buffer = getAuxField().squaredNorms();
        buffer *= reciprocal(getBetaU());
        buffer.row(0) *= Trv(0.5);
        return buffer.sum() - calcDet()[0];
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
        const int numFreq2 = getNumFreq() * 2;
        Array<MatrixND<T>, 2> invs;
        parallel_for<P>([this, &invs](size_t spin) {
            invs[spin].resize(lu[spin].getOrder());
            invs[spin] = lu[spin].inv();
        }, 2).wait();
        auto spinFs = Array<MatrixND<T>, 2>::generate([this](size_t) {
            const auto& aux = getAuxField();
            return MatrixND<T>::zeros(aux.getRow(), aux.getCol());
        });

        auto task = parallel_for<P>([this, &invs, &spinFs, numFreq2](size_t index) {
            const size_t spin = index % 2;
            const size_t site = index / 2;
            const Trv factor = spin == 0 ? 1 : -1;
            auto& spinF = spinFs[spin];
            const MatrixND<T> block = invs[spin].block(site * numFreq2, numFreq2, site * numFreq2, numFreq2).transpose();
            for (int freq = 0; freq < getMaxBoson(); ++freq) {
                if (freq == 0)
                    spinF[freq, site] = block.diag().sum().real() * factor;
                else
                    spinF[freq, site] = (block.diag(freq).sum() + block.diag(-freq).conjugate().sum()) * factor;
            }
        }, 2 * numSite);

        MatrixND<T> force(getAuxField().getRow(), getAuxField().getCol());
        bool noAuxField = getBetaU().isSubNormal();
        if (noAuxField)
            force.zeros();
        else {
            force = -getAuxField() * (Trv(2) / getBetaU());
            force.row(0) *= Trv(0.5);
        }
        task.wait();

        for (auto& spinF : spinFs)
            force += spinF;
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
        const int numFreq2 = 2 * getNumFreq();
        MatrixND<T> inv(numSite * numFreq2);
        VectorND<Tr> ptrace(numFreq2);
        Tr result = 0;
        for (auto& spinLU : lu) {
            inv = spinLU.inv();

            ptrace.zeros();
            for (int site = 0; site < numSite; ++site)
                ptrace += inv.block(site * numFreq2, numFreq2, site * numFreq2, numFreq2).diag().imags();
            result -= ptrace * action.getMatsubara().diag();
        }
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
            for (auto& spinLU : lu) {
                action.assign(spinLU.getMatrixLU());
                action.flip();
            }

            parallel_for<P>([this](size_t spin) {
                lu[spin].compute();
            }, 2).wait();
            luPos = pos;
        }
    }

    template<Scalar T>
    auto FreqDQMC<T>::calcDet() -> Vector2D<Trv> {
        Trv lnAD = 0, sgnD = 1;
        for (auto& spinLU : lu) {
            lnAD += spinLU.lnAbsDet();
            sgnD *= spinLU.sgndet().real();
        }
        return {lnAD, sgnD};
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto FreqDQMC<T>::calcGreen() {
        return parallel_for<P>([this](size_t spin) {
            const int numSite = getNumSite();
            const int numFreq2 = 2 * getNumFreq();
            auto& green = greens[spin];

            MatrixND<T> inv(lu[spin].getOrder());
            inv = lu[spin].inv();
            green.zeros();
            for (int site1 = 0; site1 < numSite; ++site1)
                for (int site2 = 0; site2 < numSite; ++site2)
                    green[site1, site2] = inv.block(site1 * numFreq2, numFreq2, site2 * numFreq2, numFreq2).diag().reals().sum();
            green.diag() += Trv(0.5);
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
    auto FreqDQMC<T>::makeDefaultMass(const Matrix auto& auxField) -> VectorND<Trv> {
        constexpr int Major = auxField.getMajor();
        VectorND<Trv> result(auxField.getSize() * 2, 1);
        auto mat = result.template reshape<Major>(auxField.getRow(), auxField.getCol() * 2);
        if (mat.getRow() > 1)
            mat.bottomRows(1) *= Trv(2);
        return result;
    }

}
