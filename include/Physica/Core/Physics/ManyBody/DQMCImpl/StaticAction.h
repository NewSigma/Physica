/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <utility>
#include "Physica/Core/Math/Algebra/LinearAlgebra/Eigen/SymmEigenSolver.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiagMatrix.h"
#include "HubbardParams.h"

namespace Physica {
    /**
     * \class StaticAction: Infinite Matsubara sum of the static action
     */
    template<Scalar T>
    class StaticAction {
        using This = StaticAction<T>;
        using Tr = T;
    private:
        SymmEigenSolver<Tr> eig;
        MatrixND<Tr> hopping;
        MatrixND<Tr> action;
        Tr betaMu;
    public:
        StaticAction() = default;
        explicit StaticAction(const HubbardParams<Tr>& params);
        StaticAction(const This&) = default;
        StaticAction(This&&) noexcept = default;
        ~StaticAction() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        void compute(const Vector auto& aux, int spin);

        [[nodiscard]] Tr calcLnDet() const;
        [[nodiscard]] auto calcGreen() const -> MatrixND<Tr>;
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumSite() const noexcept { return hopping.getRow(); }
        [[nodiscard]] auto&& getEigenvalues(this auto&& self) noexcept { return self.eig.getEigenvalues(); }
        /* Setters */
        void setBetaMu(Tr betaMu_) noexcept { betaMu = betaMu_; }
    };

    template<Scalar T>
    StaticAction<T>::StaticAction(const HubbardParams<Tr>& params)
            : eig(params.getNumSite(), false)
            , hopping(params.getHoppingMatrix() * params.getBeta())
            , action(hopping)
            , betaMu(params.calcBetaMu()) {
        assert(hopping.diag().isZero() && "[Error]: Self-hopping is rejected");
    }

    template<Scalar T>
    auto StaticAction<T>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    void StaticAction<T>::compute(const Vector auto& aux, int spin) {
        assert(spin == 0 || spin == 1);
        assert(int(aux.getLength()) == getNumSite() && "[Error]: Number of auxiliary field mismatched");
        const Tr sigma = spin == 0 ? Tr(1) : Tr(-1);
        action.diag() = sigma * aux - betaMu;
        eig.compute(action);
    }

    template<Scalar T>
    auto StaticAction<T>::calcLnDet() const -> Tr {
        return lncosh(eig.getEigenvalues() * Tr(0.5)).sum();
    }

    template<Scalar T>
    auto StaticAction<T>::calcGreen() const -> MatrixND<Tr> {
        SymmEigenSolver<Tr> solver(action, true);
        const auto& eigs = solver.getEigenvalues();
        const auto& vecs = solver.getEigenvectors();
        const MatrixND<Tr> temp = vecs * DiagMatrix<Tr>(Tr(0.5) * tanh(eigs * Tr(0.5)));
        return temp * vecs.transpose() + IdentityMatrix<T>(getNumSite()) * Tr(0.5);
    }

    template<Scalar T>
    void StaticAction<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        eig.swap(obj.eig);
        hopping.swap(obj.hopping);
        action.swap(obj.action);
        std::swap(betaMu, obj.betaMu);
    }
}
