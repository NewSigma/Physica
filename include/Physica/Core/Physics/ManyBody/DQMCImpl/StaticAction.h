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
        SymmEigenSolver<Tr> solver;
        MatrixND<Tr> hopping;
        MatrixND<Tr> action;
        Tr betaMu;
    public:
        StaticAction() = default;
        explicit StaticAction(const HubbardParams<Tr>& params);
        StaticAction(const MatrixND<Tr>& hoppingMatrix, Tr beta, Tr betaMu);
        StaticAction(const This&) = default;
        StaticAction(This&&) noexcept = default;
        ~StaticAction() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        void compute(const Vector auto& aux, int spin, bool green);

        [[nodiscard]] Tr calcLnDet() const;
        [[nodiscard]] MatrixND<Tr> calcLnDet(const Vector auto& matsubara) const;
        [[nodiscard]] auto calcGreen() const -> MatrixND<Tr>;
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] int getNumSite() const noexcept { return hopping.getRow(); }
        [[nodiscard]] auto&& getEigenvalues(this auto&& self) noexcept { return self.solver.getEigenvalues(); }
        [[nodiscard]] auto&& getEigenvectors(this auto&& self) noexcept { return self.solver.getEigenvectors(); }
        [[nodiscard]] const MatrixND<Tr>& getHopping() const noexcept { return hopping; }
        [[nodiscard]] Tr getBetaMu() const noexcept { return betaMu; }
        /* Setters */
        void setBetaMu(Tr betaMu_) noexcept { betaMu = betaMu_; }
    };

    template<Scalar T>
    StaticAction<T>::StaticAction(const HubbardParams<Tr>& params)
            : StaticAction(params.getHoppingMatrix(), params.getBeta(), params.calcBetaMu()) {}

    template<Scalar T>
    StaticAction<T>::StaticAction(const MatrixND<Tr>& hoppingMatrix, Tr beta, Tr betaMu_)
            : solver(hoppingMatrix.getRow(), false)
            , hopping(hoppingMatrix * beta)
            , action(hopping)
            , betaMu(betaMu_) {
        assert(hopping.diag().isZero() && "[Error]: Self-hopping is rejected");
    }

    template<Scalar T>
    auto StaticAction<T>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    void StaticAction<T>::compute(const Vector auto& aux, int spin, bool green) {
        assert(spin == 0 || spin == 1);
        assert(int(aux.getLength()) == getNumSite() && "[Error]: Number of auxiliary field mismatched");
        const Tr sigma = spin == 0 ? Tr(1) : Tr(-1);
        action.diag() = sigma * aux - betaMu;
        solver.setNeedEigenvectors(green);
        solver.compute(action);
    }

    template<Scalar T>
    auto StaticAction<T>::calcLnDet() const -> Tr {
        return lncosh(solver.getEigenvalues() * Tr(0.5)).sum();
    }

    template<Scalar T>
    auto StaticAction<T>::calcLnDet(const Vector auto& matsubara) const -> MatrixND<Tr> {
        return ln_elem(square(matsubara) + square(solver.getEigenvalues()).transpose()) * Tr(0.5);
    }

    template<Scalar T>
    auto StaticAction<T>::calcGreen() const -> MatrixND<Tr> {
        const auto& eigs = solver.getEigenvalues();
        const auto& vecs = solver.getEigenvectors();
        return vecs * DiagMatrix<Tr>(Tr(0.5) * tanh(eigs * Tr(0.5))) * vecs.transpose() + IdentityMatrix<T>(getNumSite()) * Tr(0.5);
    }

    template<Scalar T>
    void StaticAction<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        solver.swap(obj.solver);
        hopping.swap(obj.hopping);
        action.swap(obj.action);
        std::swap(betaMu, obj.betaMu);
    }
}
