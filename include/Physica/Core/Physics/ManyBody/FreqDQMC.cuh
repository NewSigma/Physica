/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "FreqDQMC.h"
#include "DQMCImpl/ActionMatrix.cuh"
#include "DQMCImpl/BandedSolver.cuh"
#include "DQMCImpl/FullSolver.cuh"

namespace Physica {
    template<Scalar T>
    class device_obj<FreqDQMC<T>> {
        using host_obj = FreqDQMC<T>;
        using This = device_obj<host_obj>;
        using Tr = T::RealType;
        using Trv = Tr::ValueType;

        using Cell = MDCell<Tr, 1>;
        using Solver = std::variant<device_obj<BandedSolver<T>>, device_obj<FullSolver<T>>>;
        static_assert(T::Prec == Float32, "[Info]: Suggest FP32");
    public:
        constexpr static int DefaultNumWarmup = host_obj::DefaultNumWarmup;
    private:
        HubbardParams<Tr> params;
        device_obj<ActionMatrix<T>> action;
        MatsubaraTail<Tr> corrector;
        Solver solver;
        device_obj<MatrixND<T>> forceBuffer;
        HamiltonMC<Tr> hmc;
        VectorND<Tr> luPos;

        Array<device_obj<MatrixND<Tr>>, 2> greensD;
        Array<MatrixND<Tr>, 2> greensH;
        MatrixND<T> auxH;
        Trv lnWeight = Trv::nan();
        Trv sign = 1;
    public:
        device_obj(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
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
        [[nodiscard]] const auto& getParams() const noexcept { return params; }
        [[nodiscard]] auto&& getAuxField(this auto&& self) noexcept { return self.action.getAuxField(); }
        [[nodiscard]] int getNumSite() const noexcept { return action.getNumSite(); }
        [[nodiscard]] int getNumFreq() const noexcept { return action.getNumFreq(); }
        [[nodiscard]] int getMaxBoson() const noexcept { return action.getMaxBoson(); }
        [[nodiscard]] auto&& getHMC(this auto&& self) noexcept { return self.hmc; }
        [[nodiscard]] const auto& getGreens() noexcept { return greensH; }
        [[nodiscard]] Trv getSign() const noexcept { return Trv(sign); }
        [[nodiscard]] Trv getRepelU() const noexcept { return action.getRepelU(); }
        [[nodiscard]] Trv getBeta() const noexcept { return action.getBeta(); }
        /* Setters */
        void setChemMu(Tr mu);
        /* Static members */
        [[nodiscard]] consteval static bool isPeriodBoundary() noexcept { return host_obj::isPeriodBoundary(); }
    private:
        void updateLU(const Vector auto& pos);
        void calcGreen();
        /* Getters */
        [[nodiscard]] Trv getBetaU() const noexcept;
        /* Static members */
        [[nodiscard]] static Solver selectSolver(const device_obj<ActionMatrix<T>>& action);
    };

    template<Scalar T>
    device_obj<FreqDQMC<T>>::device_obj(HubbardParams<Tr> params_, Trv freqDensity, int maxBoson)
            : params(std::move(params_))
            , action(params, host_obj::calcFreqCutoff(params.getBeta(), freqDensity), maxBoson)
            , corrector(params, this->action.getNumFreq(), this->action.getMaxBoson())
            , solver(selectSolver(action))
            , hmc(host_obj::makeDefaultMass(getAuxField()))
            , greensD(2, params.getNumSite())
            , greensH(2, params.getNumSite())
            , auxH(maxBoson, params.getNumSite()) {
        forceBuffer.resize(getAuxField());
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto device_obj<FreqDQMC<T>>::warmup(int numWarmup) {
        return hmc.template warmup<R, P>(*this, numWarmup, [this]() {
            hmc.template step_radial<R>(*this);
        });
    }

    template<Scalar T>
    template<RNG R>
    void device_obj<FreqDQMC<T>>::step_random() {
        action.template random_normal<R>();
        luPos.resize(0);

        VectorND<Tr> init(getAuxField().getSize() * 2);
        init.read(getAuxField());
        CUDAExecutor::wait();
        hmc.setInitPosition(std::move(init));
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto device_obj<FreqDQMC<T>>::step() -> Trv {
        Trv acceptR = hmc.template step<R, P>(*this);
        hmc.template step_radial<R>(*this);
        bool hasAuxField = !getBetaU().isSubNormal();
        if (hasAuxField) {
            getAuxField().read(hmc.getSample());
            updateLU(hmc.getSample());
        }
        else {
            getAuxField().zeros();
            updateLU(VectorND<Tr>(getAuxField().getSize() * 2, Tr(0)));
        }
        calcGreen();
        return acceptR;
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    void device_obj<FreqDQMC<T>>::step_for(int numStep) {
        for (int _ = 0; _ < numStep; ++_)
            step<R, P>();
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto device_obj<FreqDQMC<T>>::step_banded() -> Trv {
        if (!std::holds_alternative<device_obj<BandedSolver<T>>>(solver)) {
            solver.template emplace<device_obj<BandedSolver<T>>>(action);
            luPos.resize(0);
        }
        return step<R, P>();
    }

    template<Scalar T>
    template<RNG R, ExecutePolicy P>
    auto device_obj<FreqDQMC<T>>::step_full() -> Trv {
        if (!std::holds_alternative<device_obj<FullSolver<T>>>(solver)) {
            solver.template emplace<device_obj<FullSolver<T>>>(action);
            luPos.resize(0);
        }
        return step<R, P>();
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto device_obj<FreqDQMC<T>>::potentialV(const Vector auto& pos) -> Trv {
        assert(pos.getLength() == getAuxField().getSize() * 2 && "[Error]: Real matrix contains 2x number of elements of complex matrix");
        getAuxField().read(pos);
        updateLU(pos);

        bool noAuxField = getBetaU().isSubNormal();
        if (noAuxField)
            return -lnWeight;

        MatrixND<T> buffer;
        buffer.resize(getAuxField());
        buffer.read(pos);

        MatrixND<Tr> sqnorms = buffer.squaredNorms();
        sqnorms *= reciprocal(getBetaU());
        sqnorms.row(0) *= Trv(0.5);
        return sqnorms.sum() - lnWeight;
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto device_obj<FreqDQMC<T>>::potentialV(const Cell& cell) -> Trv {
        return potentialV<P>(cell.getPos().flatten());
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void device_obj<FreqDQMC<T>>::forceAsync(const Vector auto& pos, Vector auto& result) {
        assert(result.getLength() == pos.getLength());
        assert(result.getLength() == getAuxField().getSize() * 2);
        getAuxField().read(pos);
        updateLU(pos);

        forceBuffer.zeros();
        const int numSite = getNumSite();
        const int numThread = std::min<int>(numSite, CUDADevAttr::DefaultThreadsPerBlock);
        for (int spin : {0, 1}) {
            const T* sector = std::visit([spin](auto& s) -> const T* { return s.calcForceSector(spin, 0); }, solver);
            CUDAExecutor::launch<CUDADevAttr::DefaultThreadsPerBlock>([spinF_ = asStruct(forceBuffer),
                                                                       sector_ = sector,
                                                                       factor = Trv(spin == 0 ? 1 : -1),
                                                                       numSite] __device__() mutable {
                auto& spinF = spinF_.getDerived();
                const int delta = int(blockIdx.x);
                for (int site = int(threadIdx.x); site < numSite; site += int(blockDim.x))
                    spinF[delta, site] += sector_[size_t(delta) * size_t(numSite) + site] * factor;
            }, KernelConfig(uint32_t(getMaxBoson()), numThread));
        }

        MatrixND<T> force(getAuxField().getRow(), getAuxField().getCol());
        bool noAuxField = getBetaU().isSubNormal();
        if (noAuxField)
            force.zeros();
        else {
            force.read(pos);
            force *= Trv(-2) / getBetaU();
            force.row(0) *= Trv(0.5);
        }
        force += forceBuffer.toHost();

        auxH.read(pos);
        for (int spin = 0; spin < 2; ++spin)
            force += corrector.calcForce(auxH, spin);
        result.read(force);
    }

    template<Scalar T>
    template<ExecutePolicy P>
    void device_obj<FreqDQMC<T>>::forceAsync(const Cell& cell, Vector auto& result) {
        forceAsync<P>(cell.getPos().flatten(), result);
    }

    template<Scalar T>
    auto device_obj<FreqDQMC<T>>::calcBerry() -> Tr {
        const int numSite = getNumSite();
        VectorND<Tr> pos(getAuxField().getSize() * 2);
        pos.read(getAuxField());
        updateLU(pos);

        Tr result = 0;
        for (int spin = 0; spin < 2; ++spin)
            std::visit([&](auto& s) { result -= s.calcBerrySector(action, spin); }, solver);
        const Tr background = reciprocal(Trv(1) + square(divide(params.calcBetaMu(), action.getMatsubara().diag().head(getNumFreq())))).sum() * (4 * numSite);
        return result - background;
    }

    template<Scalar T>
    void device_obj<FreqDQMC<T>>::setChemMu(Tr mu) {
        params.setChemMu(mu);
        action.setChemMu(mu);
        luPos.resize(0);
    }

    template<Scalar T>
    void device_obj<FreqDQMC<T>>::updateLU(const Vector auto& pos) {
        if (pos != luPos) {
            const auto [lnAbsDet, sgnDet] = std::visit([this](auto& s) { return s.compute(action); }, solver);
            auxH.read(pos);
            lnWeight = Trv(lnAbsDet) + corrector.calcLnDet(auxH, 0) + corrector.calcLnDet(auxH, 1);
            sign = Trv(sgnDet.real());
            luPos = pos;
        }
    }

    template<Scalar T>
    void device_obj<FreqDQMC<T>>::calcGreen() {
        const int numSite = getNumSite();
        const uint32_t numThread = std::min<uint32_t>(numSite, CUDADevAttr::WarpSize);
        const uint32_t numBlockX = (numSite + numThread - 1) / numThread;
        const uint32_t numBlockY = numSite;
        for (int spin : {0, 1}) {
            const T* sector = std::visit([spin](auto& s) -> const T* { return s.calcFreqSector(spin); }, solver);
            auto kernel = [sector_ = sector,
                           green_ = asStruct(greensD[spin]),
                           numSite] __device__() mutable {
                auto& green = green_.getDerived();
                const unsigned int row = blockIdx.x * blockDim.x + threadIdx.x;
                const unsigned int col = blockIdx.y;
                if (row >= unsigned(green.getRow()))
                    return;
                Tr elem = sector_[size_t(col) * size_t(numSite) + row].real();

                green[row, col] = elem;
            };
            CUDAExecutor::launch<CUDADevAttr::WarpSize>(kernel, KernelConfig({numBlockX, numBlockY}, numThread));
            greensD[spin].toHostAsync(greensH[spin]);
        }
        CUDAExecutor::wait();

        auxH.read(luPos);
        for (int spin : {0, 1})
            greensH[spin] += corrector.calcGreen(auxH, spin);
    }

    template<Scalar T>
    auto device_obj<FreqDQMC<T>>::selectSolver(const device_obj<ActionMatrix<T>>& action) -> Solver {
        if (2 * action.getMaxBoson() <= action.getNumFreq()) // Based on benchmark
            return device_obj<BandedSolver<T>>(action);
        return device_obj<FullSolver<T>>(action);
    }

    template<Scalar T>
    auto device_obj<FreqDQMC<T>>::getBetaU() const noexcept -> Trv {
        return getBeta() * getRepelU();
    }
}

namespace Physica {
    template<Scalar T>
    class Traits<device_obj<FreqDQMC<T>>> : public Traits<FreqDQMC<T>> {};
}
