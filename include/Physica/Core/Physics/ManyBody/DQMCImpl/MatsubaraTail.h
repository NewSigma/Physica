/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <utility>
#include "StaticAction.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiagMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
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
        using dfloat = Diff<Trv, DiffMode::Reverse, 1>;
        using dcfloat = Diff<Tc, DiffMode::Reverse, 1>;
        using DiffMatrix = CoDiff<MatrixND<dfloat>>;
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
        [[nodiscard]] auto calcNonStaticCorrection(MatrixND<dcfloat>& auxField, int spin) -> DiffCoro<dfloat>;
        [[nodiscard]] auto calcVertex(const SymmEigenSolver<dfloat>& solver, MatrixND<dcfloat>& auxField, int bosonFreq) const -> DiffMatrix;
        [[nodiscard]] auto calcLindhard(const SymmEigenSolver<dfloat>& solver, int bosonFreq) const -> DiffMatrix;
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

        const Trv static_corr = action.calcLnDet() - calcLnDetFinite();
        MatrixND<dcfloat> diffAux(auxField);
        return static_corr + calcNonStaticCorrection(diffAux, spin).value();
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcGreen(const MatrixND<Tc>& auxField, int spin) -> MatrixND<Tr> {
        action.compute(auxField.row(0).reals(), spin, true);
        return calcGreenImpl();
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcForce(const MatrixND<Tc>& auxField, int spin) -> MatrixND<Tc> {
        action.compute(auxField.row(0).reals(), spin, true);

        auto diffAux = MatrixND<dcfloat>(auxField);
        calcNonStaticCorrection(diffAux, spin).reverse();
        MatrixND<Tc> force = diffAux.grads().conjugate();

        const Trv factor = spin == 0 ? 1 : -1;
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

    template<Scalar T>
    auto MatsubaraTail<T>::calcNonStaticCorrection(MatrixND<dcfloat>& auxField, int spin) -> DiffCoro<dfloat> {
        assert(spin == 0 || spin == 1);
        if (maxBoson <= 1) {
            std::ignore = co_yield Trv(0);
            co_return;
        }

        MatrixND<Trv> hoppingShifted = action.getHopping();
        hoppingShifted.diag() -= action.getBetaMu();

        const Trv factor = spin == 0 ? Trv(1) : Trv(-1);
        MatrixND<dfloat> solverInput(hoppingShifted);
        solverInput.values().diag() = factor * auxField.reals().row(0).values();
        {
            SymmEigenSolver<dfloat> solver(getNumSite());
            auto _ = solver.compute(solverInput);

            auto vertices = Array<DiffMatrix>::generate([&](size_t i) -> DiffMatrix {
                return calcVertex(solver, auxField, int(i) + 1);
            }, maxBoson - 1);

            auto lindhards = Array<DiffMatrix>::generate([&](size_t i) -> DiffMatrix {
                return calcLindhard(solver, int(i) + 1);
            }, maxBoson - 1);

            CoDiff<dfloat> correction{};
            for (const auto& [vertex, lindhard] : zip(vertices, lindhards))
                correction -= hadamard(vertex, lindhard).sum();
            auto& result = co_yield correction;
            correction.reverse(result.grad());
        }
        auxField.reals().row(0).reverse(factor * solverInput.grads().diag());
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcVertex(const SymmEigenSolver<dfloat>& solver, MatrixND<dcfloat>& auxField, int bosonFreq) const -> DiffMatrix {
        const auto& eigenvectors = solver.getEigenvectors();

        DiagMatrix<dcfloat> scatter(getNumSite());
        scatter.diag().values() = auxField.values().row(bosonFreq);

        auto transD = eigenvectors.transpose() * scatter * eigenvectors;
        auto vertex = transD.squaredNorms();
        auto& result = co_yield vertex;
        vertex.reverse(result.grads());

        auxField.row(bosonFreq).reverse(scatter.diag().grads());
    }

    template<Scalar T>
    auto MatsubaraTail<T>::calcLindhard(const SymmEigenSolver<dfloat>& solver, int bosonFreq) const -> DiffMatrix {
        const auto& eigenvalues = solver.getEigenvalues();
        const Trv omega = Trv(2 * bosonFreq) * MathConst<Trv>::pi;

        const auto term0 = tanh(Trv(0.5) * eigenvalues);
        const auto term1 = term0 - term0.transpose();
        const auto term2 = Trv(2) * (eigenvalues.transpose() - eigenvalues + Tc(Trv(0), omega));
        const auto exact = divide_elem(term1, term2);

        CoDiff<MatrixND<dcfloat>> finite = MatrixND<dcfloat>::zeros(exact.getOrder());
        for (int p = -numFreq; p + bosonFreq < numFreq; ++p) {
            const Trv omegaA = Trv(2 * p + 1) * MathConst<Trv>::pi;
            const Trv omegaB = omegaA + omega;
            finite += reciprocal_elem((eigenvalues + Tc(Trv(0), omegaA)) * (eigenvalues + Tc(Trv(0), omegaB)).transpose());
        }

        auto delta = exact - finite;
        auto& result = co_yield delta.reals();
        delta.reverse(result.grads());
    }
}
