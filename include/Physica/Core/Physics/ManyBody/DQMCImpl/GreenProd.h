/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "CyclicChainQDT.h"
#include "ImagKinetic.h"
#include "Physica/Core/Parallel/Parallel.h"

namespace Physica {
    template<Scalar T>
    class GreenProd {
        using This = GreenProd<T>;
        using GreenPair = ImagKinetic<T>::GreenPair;

        using Tr = T::RealType;
        using Trv = Tr::ValueType;
    private:
        MatrixND<T> expT;
        Array<CyclicChainQDT<T>, 2> chains;
        Array<DenseQR<T>, 2> qrs;
        Array<MatrixND<T>, 2> buffers;
        Vector2D<T> detQs;
    public:
        GreenProd() = delete;
        GreenProd(const HubbardParams<T>& params);
        GreenProd(const This&) = default;
        GreenProd(This&&) noexcept = default;
        ~GreenProd() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        void invalidate(int split);
        void invalidates(const MatrixND<Trv>& aux, Tr alpha);

        void single_flip(int site, int split, Vector2D<Tr> factors) noexcept;
        template<ExecutePolicy P = Sequential>
        auto calcGreens(GreenPair& greens, int split, Tr betaMu);
        [[nodiscard]] T calcSign() const noexcept;
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumSite() const noexcept { return qrs.front().getOrder(); }
        [[nodiscard]] int getNumSplit() const noexcept { return chains.front().getNumSplit(); }
    private:
        void calcGreen(const QDTDecomp<T>& qdt, MatrixND<T>& green, Tr betaMu, int spin);
    };

    template<Scalar T>
    GreenProd<T>::GreenProd(const HubbardParams<T>& params)
            : expT(params.getExpT())
            , chains(2, params.getNumSplit())
            , qrs(2, params.getNumSite(), params.getNumSite())
            , buffers(2, params.getNumSite())
            , detQs(2, T(1)) {}

    template<Scalar T>
    void GreenProd<T>::invalidate(int split) {
        for (auto& chain : chains)
            chain.invalidate(split);
    }

    template<Scalar T>
    void GreenProd<T>::invalidates(const MatrixND<Trv>& aux, Tr alpha) {
        for (auto& chain : chains)
            chain.invalidates();

        const int numSplit = getNumSplit();
        DiagMatrix<Tr> expU(getNumSite());
        for (int split = 0; split < numSplit; ++split) {
            expU.diag() = exp(alpha * aux.col(split));
            chains[0][split] = expT * expU;
            expU.diag() = exp(-alpha * aux.col(split));
            chains[1][split] = expT * expU;
        }
    }

    template<Scalar T>
    void GreenProd<T>::single_flip(int site, int split, Vector2D<Tr> factors) noexcept {
        chains[0].single_flip(site, split, factors[0], factors[1]);
        chains[1].single_flip(site, split, factors[1], factors[0]);
    }

    template<Scalar T>
    template<ExecutePolicy P>
    auto GreenProd<T>::calcGreens(GreenPair& greens, int split, Tr betaMu) {
        const int numSplit = getNumSplit();
        const int from = (split + 1) % numSplit;
        const int to = (numSplit + split) % numSplit;
        return parallel_for<P>([this, &greens, from, to, betaMu](int spin) {
            const auto& qdt = chains[spin].multiply(from, to);
            calcGreen(qdt, greens[spin], betaMu, spin);
        }, 2);
    }

    template<Scalar T>
    void GreenProd<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        chains.swap(obj.chains);
        qrs.swap(obj.qrs);
        buffers.swap(obj.buffers);
        detQs.swap(obj.detQs);
    }

    template<Scalar T>
    void GreenProd<T>::calcGreen(const QDTDecomp<T>& qdt, MatrixND<T>& green, Tr betaMu, int spin) {
        auto& buffer = buffers[spin];
        auto& qr = qrs[spin];
        buffer = qdt.getMatrixD() * qdt.getMatrixT();
        buffer *= exp(betaMu);
        qr.compute(qdt.getMatrixQ().hermite() + buffer);
        qr.getWorking().diag() += Tr(std::numeric_limits<T>::min()); // Handle potential underflow

        detQs[spin] = qdt.calcDetQ();
        green = qr.getMatrixR().inv() * qr.getMatrixQ().hermite() * qdt.getMatrixQ().hermite();
    }
    /**
     * Must be called after calcGreens() for the same configuration to reuse its QR decompositions.
     */
    template<Scalar T>
    auto GreenProd<T>::calcSign() const noexcept -> T {
        T result = T(1);
        for (int spin : {0, 1}) {
            const auto& qr = qrs[spin];
            result *= detQs[spin] * qr.calcDetQ() * unit(qr.getWorking().diag()).prod();
        }
        return result;
    }
}
