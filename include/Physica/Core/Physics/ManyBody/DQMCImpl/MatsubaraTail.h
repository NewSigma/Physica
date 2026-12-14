/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <utility>
#include "StaticAction.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiagMatrix.h"
#include "HubbardParams.h"

namespace Physica {
    /**
     * \class StaticDQMC yields the exact results; \class MatsubaraTail yields the finite-cutoff correction
     */
    template<Scalar T>
    class MatsubaraTail {
        using This = MatsubaraTail<T>;
        using Tr = T;
        using Trv = Tr::ValueType;
        using Tc = Tr::ComplexType;
    private:
        StaticAction<Tr> action;
        int numFreq = 0;
        int maxBoson = 0;
    public:
        MatsubaraTail(const HubbardParams<Tr>& params, int numFreq_, int maxBoson_);
        MatsubaraTail(const This&) = default;
        MatsubaraTail(This&&) noexcept = default;
        ~MatsubaraTail() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        [[nodiscard]] Trv calcLnDet(const MatrixND<Tc>& auxField, int spin);
        [[nodiscard]] auto calcGreen(const MatrixND<Tc>& auxField, int spin) -> MatrixND<Tr>;
        [[nodiscard]] auto calcForce(const MatrixND<Tc>& auxField, int spin) -> MatrixND<Tc>;
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumSite() const noexcept { return action.getNumSite(); }
    private:
        [[nodiscard]] Trv calcLnDetFinite() const;
        [[nodiscard]] auto calcGreenImpl() const -> MatrixND<Tr>;
    };

    template<Scalar T>
    MatsubaraTail<T>::MatsubaraTail(const HubbardParams<Tr>& params, int numFreq_, int maxBoson_)
            : action(params)
            , numFreq(numFreq_)
            , maxBoson(maxBoson_) {}

    template<Scalar T>
    auto MatsubaraTail<T>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcLnDet(const MatrixND<Tc>& auxField, int spin) -> Trv {
        action.compute(auxField.row(0).reals(), spin, true);
        return action.calcLnDet() - calcLnDetFinite();
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcGreen(const MatrixND<Tc>& auxField, int spin) -> MatrixND<Tr> {
        action.compute(auxField.row(0).reals(), spin, true);
        return calcGreenImpl();
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcForce(const MatrixND<Tc>& auxField, int spin) -> MatrixND<Tc> {
        action.compute(auxField.row(0).reals(), spin, true);

        const Trv factor = spin == 0 ? 1 : -1;
        auto force = MatrixND<Tc>::zeros(maxBoson, getNumSite());
        force.row(0).reals() += (calcGreenImpl().diag() - Trv(0.5)) * factor;
        return force;
    }

    template<Scalar T>
    void MatsubaraTail<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        action.swap(obj.action);
        std::swap(numFreq, obj.numFreq);
        std::swap(maxBoson, obj.maxBoson);
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcLnDetFinite() const -> Trv {
        const auto& eigs = action.getEigenvalues();
        constexpr Trv pi = MathConst<Trv>::pi;

        Trv result = 0;
        for (int i = 0; i < numFreq; ++i) {
            Trv factor = Trv(2 * i + 1) * pi;
            result += ln1p(square(eigs) / square(factor)).sum() + Trv(2 * getNumSite()) * ln(factor);
        }
        return result;
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcGreenImpl() const -> MatrixND<Tr> {
        const auto& eigs = action.getEigenvalues();
        const auto& vecs = action.getEigenvectors();
        constexpr Trv pi = MathConst<Trv>::pi;
        const int numSite = getNumSite();
        auto coeff = VectorND<Trv>::zeros(numSite);
        for (int i = 0; i < numFreq; ++i)
            coeff += reciprocal(square(eigs) + square(Trv(2 * i + 1) * pi));
        coeff = hadamard(coeff, eigs) * Trv(2);
        return action.calcGreen() - vecs * DiagMatrix<Tr>(std::move(coeff)) * vecs.transpose();
    }
}
