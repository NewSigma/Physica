/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "SymmEigenSolver.h"

namespace Physica {
    template<Scalar Tv, size_t Order>
    class SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order> {
        static_assert(!Tv::isDiffable(), "[Error]: Invalid tparam");
        using T = Diff<Tv, DiffMode::Forward, 1>;
        using This = SymmEigenSolver<T, Order>;

        using Tr = T::RealType;
        using Trv = Tr::ValueType;
        using Tc = T::ComplexType;
        using Tcv = Tc::ValueType;
    public:
        using EigenvalueVector = DenseVector<Tr, Order>;
        using EigenvectorMatrix = DenseMatrix<T, MatrixMajor::Col, Order, Order>;
    private:
        EigenvalueVector eigenvalues;
        EigenvectorMatrix eigenvectors;
        bool needEigenvectors = false;
    public:
        SymmEigenSolver() = default;
        explicit SymmEigenSolver(size_t size, bool needEigenvectors_);
        explicit SymmEigenSolver(const Matrix auto& source, bool needEigenvectors_);
        SymmEigenSolver(const This&) = default;
        SymmEigenSolver(This&&) noexcept = default;
        ~SymmEigenSolver() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        void compute(const Matrix auto& source);
        void compute_mkl(const Matrix auto& source);
        void compute_base(const Matrix auto& source);

        void sort();
        void sort(std::invocable<Tr, Tr> auto comp);
        void resize(size_t size);
        void resize(size_t size, bool needEigenvectors_);
        void swap(This& __restrict solver) noexcept;
        /* Getters */
        [[nodiscard]] auto&& getEigenvalues(this auto&& self) noexcept;
        [[nodiscard]] const auto& getEigenvectors() const noexcept;
        [[nodiscard]] bool getNeedEigenvectors() const noexcept;
        /* Setters */
        void setNeedEigenvectors(bool needEigenvectors_);
    private:
        void compute_impl(const SymmEigenSolver<Tv, Order>& solver, const Matrix auto& source);
    };

    template<Scalar Tv, size_t Order>
    SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::SymmEigenSolver(size_t size, bool needEigenvectors_) {
        resize(size, needEigenvectors_);
    }

    template<Scalar Tv, size_t Order>
    SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::SymmEigenSolver(const Matrix auto& source, bool needEigenvectors_)
            : SymmEigenSolver(source.getRow(), needEigenvectors_) {
        compute(source);
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::compute(const Matrix auto& source) {
        if constexpr (HasMKL() && !Diffable<T>)
            compute_mkl(source);
        else
            compute_base(source);
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::compute_mkl(const Matrix auto& source) {
        SymmEigenSolver<Tv, Order> solver(source.getRow(), true);
        solver.compute_mkl(source.values());
        compute_impl(solver, source);
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::compute_base(const Matrix auto& source) {
        SymmEigenSolver<Tv, Order> solver(source.getRow(), true);
        solver.compute_base(source.values());
        compute_impl(solver, source);
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::sort() {
        sort([](const Tr& a, const Tr& b) static noexcept { return a.value() < b.value(); });
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::sort(std::invocable<Tr, Tr> auto comp) {
        const size_t order = eigenvalues.getLength();
        for (size_t i = 0; i < order - 1; ++i) {
            size_t index_min = i;
            for (size_t j = i + 1; j < order; ++j) {
                if (comp(eigenvalues[j], eigenvalues[index_min]))
                    index_min = j;
            }

            const bool shouldSwap = i != index_min;
            if (!shouldSwap)
                continue;

            eigenvalues[i].swap(eigenvalues[index_min]);
            if (getNeedEigenvectors())
                eigenvectors.swap_col(i, index_min);
        }
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::resize(size_t size) {
        resize(size, getNeedEigenvectors());
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::resize(size_t size, bool needEigenvectors_) {
        assert((Order == Dynamic || Order == size) && "[Error]: size is not consistent");
        this->needEigenvectors = needEigenvectors_;
        eigenvalues.resize(size);
        if (needEigenvectors_)
            eigenvectors.resize(size, size);
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::swap(This& __restrict solver) noexcept {
        assert(this != &solver && "[Error]: Self swap is likely a bug");
        eigenvalues.swap(solver.eigenvalues);
        eigenvectors.swap(solver.eigenvectors);
        std::swap(needEigenvectors, solver.needEigenvectors);
    }

    template<Scalar Tv, size_t Order>
    auto&& SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::getEigenvalues(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).eigenvalues;
    }

    template<Scalar Tv, size_t Order>
    const auto& SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::getEigenvectors() const noexcept {
        assert(getNeedEigenvectors() && "[Error]: Eigenvectors are not ready");
        return eigenvectors;
    }

    template<Scalar Tv, size_t Order>
    bool SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::getNeedEigenvectors() const noexcept {
        return needEigenvectors;
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::setNeedEigenvectors(bool needEigenvectors_) {
        this->needEigenvectors = needEigenvectors_;
        if (needEigenvectors_)
            eigenvectors.resize(eigenvalues.getLength(), eigenvalues.getLength());
    }

    template<Scalar Tv, size_t Order>
    void SymmEigenSolver<Diff<Tv, DiffMode::Forward, 1>, Order>::compute_impl(const SymmEigenSolver<Tv, Order>& solver, const Matrix auto& source) {
        using GradMatrix = SymmEigenSolver<Tv, Order>::EigenvectorMatrix;
        const auto& basis = solver.getEigenvectors();
        auto transGrads = GradMatrix(basis.transpose() * source.grads() * basis);
        eigenvalues.values() = solver.getEigenvalues();
        eigenvalues.grads() = transGrads.diag();
        if (getNeedEigenvectors()) {
            const double threshold = std::sqrt(std::numeric_limits<Tv>::epsilon());
            const size_t size = eigenvalues.getLength();
            for (size_t i = 0; i < size; ++i) {
                for (size_t j = 0; j < size; ++j) {
                    const bool isDegenerate = scalarNear(eigenvalues.calc_value(i), eigenvalues.calc_value(j), threshold);
                    if (isDegenerate)
                        transGrads[i, j] = 0;
                    else
                        transGrads[i, j] /= (eigenvalues.calc_value(j) - eigenvalues.calc_value(i));
                }
            }
            eigenvectors.values() = basis;
            eigenvectors.grads() = basis * transGrads;
        }
    }
}
