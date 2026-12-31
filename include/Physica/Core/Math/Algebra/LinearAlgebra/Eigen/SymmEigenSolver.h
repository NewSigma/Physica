/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/Givens.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/Deflatable.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/MatrixDecomp/Tridiagonalization.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Physica/Core/Utils/CRCoro.h"
#include "Physica/Core/Utils/Empty.h"

namespace Physica {
    /**
     * A = XTX^{-1}
     * where X is matrix of eigenvectors
     *
     * References:
     * [1] Gene H. Golub, Charles F. Van Loan. Matrix computations 4th edition[M]. John Hopkins University Press, 2013
     */
    template<Scalar T, size_t Order = Dynamic>
    class SymmEigenSolver : public Deflatable {
        using This = SymmEigenSolver<T, Order>;
        constexpr static bool isComplex = T::isComplex();
        static_assert(!isComplex, "[Error]: Complex matrix is not supported");

        using Tr = T::RealType;
        using Tv = T::ValueType;
        using Trv = Tr::ValueType;
        using Tc = T::ComplexType;
        using Tcv = Tc::ValueType;
        using Handle = std::conditional_t<ReverseDiff<T>, CoDiff<void>, CRCoro<void>>;
        using MaybeNeedEigenvectors = std::conditional_t<ReverseDiff<T>, Empty, bool>;
    public:
        using EigenvalueVector = DenseVector<Tr, Order>;
        using EigenvectorMatrix = DenseMatrix<T, MatrixMajor::Col, Order, Order>;
        using WorkingMatrix = DenseMatrix<Tv, MatrixMajor::Col, Order, Order>; // Optimize: Use tridiagonal matrix is better
    private:
        EigenvalueVector eigenvalues;
        EigenvectorMatrix eigenvectors;
        [[no_unique_address]] MaybeNeedEigenvectors needEigenvectors = false;
    public:
        SymmEigenSolver() = default;
        SymmEigenSolver(size_t size) requires(ReverseDiff<T>);
        SymmEigenSolver(size_t size, bool needEigenvectors_) requires(!ReverseDiff<T>);
        SymmEigenSolver(const Matrix auto& source, bool needEigenvectors_) requires(!ReverseDiff<T>);
        SymmEigenSolver(const This&) = default;
        SymmEigenSolver(This&& solver) noexcept = default;
        ~SymmEigenSolver() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        auto compute(Matrix auto&& source);
        auto compute_mkl(Matrix auto&& source) -> Handle;
        auto compute_base(Matrix auto&& source) -> Handle;
        void zero_grads() noexcept;

        void sort();
        void sort(std::invocable<Tr, Tr> auto comp);
        void resize(size_t size);
        void resize(size_t size, bool needEigenvectors_);
        void swap(This& __restrict solver) noexcept;
        /* Getters */
        [[nodiscard]] auto&& getEigenvalues(this auto&& self) noexcept;
        [[nodiscard]] const EigenvectorMatrix& getEigenvectors() const noexcept;
        [[nodiscard]] bool getNeedEigenvectors() const noexcept;
        /* Setters */
        void setNeedEigenvectors(bool needEigenvectors_);
    private:
        void compute2D(WorkingMatrix& working, Trv scale);
        void stepQR(WorkingMatrix& working, size_t lower, size_t sub_order);
        void compute_mkl_impl(const Matrix auto& source);
        void compute_base_impl(const Matrix auto& source);
        void reverse(const Matrix auto& source);
    };

    template<Scalar T, size_t Order>
    SymmEigenSolver<T, Order>::SymmEigenSolver(size_t size) requires(ReverseDiff<T>) {
        resize(size);
    }

    template<Scalar T, size_t Order>
    SymmEigenSolver<T, Order>::SymmEigenSolver(size_t size, bool needEigenvectors_) requires(!ReverseDiff<T>) {
        resize(size, needEigenvectors_);
    }

    template<Scalar T, size_t Order>
    SymmEigenSolver<T, Order>::SymmEigenSolver(const Matrix auto& source, bool needEigenvectors_) requires(!ReverseDiff<T>)
            : SymmEigenSolver(source.getRow(), needEigenvectors_) {
        compute(source);
    }

    template<Scalar T, size_t Order>
    auto SymmEigenSolver<T, Order>::compute(Matrix auto&& source) {
        if constexpr (HasMKL() && !ForwardDiff<T>)
            return compute_mkl(std::forward<decltype(source)>(source));
        else
            return compute_base(std::forward<decltype(source)>(source));
    }

    template<Scalar T, size_t Order>
    auto SymmEigenSolver<T, Order>::compute_base(Matrix auto&& source) -> Handle {
        if constexpr (ReverseDiff<T>) {
            decltype(auto) source_ = decay_rvalue(std::forward<decltype(source)>(source));
            compute_base_impl(source_.values());
            zero_grads();
            co_await suspend_always{};
            reverse(source_);
        }
        else
            compute_base_impl(source.values());
        co_return;
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::zero_grads() noexcept {
        eigenvalues.zero_grad();
        eigenvectors.zero_grad();
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::sort() {
        sort([](const Tr& a, const Tr& b) static noexcept { return a < b; });
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::sort(std::invocable<Tr, Tr> auto comp) {
        const size_t order = eigenvalues.getLength();
        for (size_t i = 0; i < order - 1; ++i) {
            size_t index_min = i;
            for (size_t j = i + 1; j < order; ++j) {
                if (comp(eigenvalues[j].value(), eigenvalues[index_min].value()))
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

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::resize(size_t size) {
        resize(size, getNeedEigenvectors());
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::resize(size_t size, bool needEigenvectors_) {
        assert((Order == Dynamic || Order == size) && "[Error]: size is not consistent");
        this->needEigenvectors = needEigenvectors_;
        eigenvalues.resize(size);
        if (getNeedEigenvectors())
            eigenvectors.resize(size, size);
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::swap(This& __restrict solver) noexcept {
        assert(this != &solver && "[Error]: Self swap is likely a bug");
        eigenvalues.swap(solver.eigenvalues);
        eigenvectors.swap(solver.eigenvectors);
        std::swap(needEigenvectors, solver.needEigenvectors);
    }

    template<Scalar T, size_t Order>
    auto&& SymmEigenSolver<T, Order>::getEigenvalues(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).eigenvalues;
    }

    template<Scalar T, size_t Order>
    auto SymmEigenSolver<T, Order>::getEigenvectors() const noexcept -> const EigenvectorMatrix& {
        assert(getNeedEigenvectors() && "[Error]: Eigenvectors are not ready");
        return eigenvectors;
    }

    template<Scalar T, size_t Order>
    bool SymmEigenSolver<T, Order>::getNeedEigenvectors() const noexcept {
        if constexpr (ReverseDiff<T>)
            return true;
        else
            return needEigenvectors;
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::setNeedEigenvectors(bool needEigenvectors_) {
        if constexpr (!ReverseDiff<T>) {
            this->needEigenvectors = needEigenvectors_;
            if (needEigenvectors_)
                eigenvectors.resize(eigenvalues.getLength(), eigenvalues.getLength());
        }
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::compute2D(WorkingMatrix& working, Trv scale) {
        const bool eigvecs = getNeedEigenvectors();
        if (eigvecs)
            eigenvectors.values().toIdentity();
        Deflatable::triangulize2D(working, 0, eigenvectors.values(), eigvecs);
        working[0, 1] = working[1, 0] = Tv(0);
        eigenvalues.values() = working.diag() * scale;
    }
    /**
     * Use wilkinson shift
     */
    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::stepQR(WorkingMatrix& working, size_t lower, size_t sub_order) {
        Vector2D<Tv> buffer{};
        /* Init buffer */ {
            const auto subBlock = working.block(lower, sub_order, lower, sub_order);
            const Trv factor = (subBlock[sub_order - 2, sub_order - 2].real() - subBlock[sub_order - 1, sub_order - 1].real()) * Trv(0.5);
            const Trv factor2 = square(subBlock[sub_order - 1, sub_order - 2]);
            const Trv factor3 = sqrt(fma(factor, factor, factor2));
            const Tv shift = subBlock[sub_order - 1, sub_order - 1] - factor2 / (factor + (factor.isPositive() ? factor3 : -factor3));
            buffer[0] = subBlock[0, 0] - shift;
            buffer[1] = subBlock[1, 0];
        }

        for (size_t i = 0; i < sub_order - 1; ++i) {
            const bool isShiftStep = i == 0;
            const size_t blockStart = lower + i + isShiftStep - 1;
            const size_t blockSize = ((i == sub_order - 2) ? 3 : 4) - isShiftStep;
            auto subBlock = working.block(blockStart, blockSize, blockStart, blockSize);
            if (!isShiftStep) {
                buffer[0] = subBlock[1, 0];
                buffer[1] = subBlock[2, 0];
            }

            const size_t index = !isShiftStep;
            auto givens_vec = givens(buffer, 0, 1);
            applyGivens(givens_vec, subBlock, index, index + 1);
            givens_vec[1] = -givens_vec[1];
            applyGivens(subBlock, givens_vec, index, index + 1);

            const Tv mean = (subBlock[index, index + 1] + subBlock[index + 1, index]) * Tv(0.5);
            subBlock[index, index + 1] = subBlock[index + 1, index] = mean;

            if (getNeedEigenvectors())
                applyGivens(eigenvectors.values(), givens_vec, lower + i, lower + i + 1);
            if (!isShiftStep)
                subBlock[2, 0] = subBlock[0, 2] = Tv(0);
        }
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::compute_base_impl(const Matrix auto& source) {
        static_assert(!Diffable<decltype(source)>, "[Error]: Input matrix must be non-differentiable");
        assert(source.isSymm() && "[Error]: Bad symm matrix");
        assert(source.getRow() == eigenvalues.getLength() && "[Error]: Dimensions do not match");
        if (source.getRow() == 1) [[unlikely]] {
            eigenvalues.values()[0] = source.calc(0, 0);
            if (getNeedEigenvectors())
                eigenvectors.values()[0, 0] = Tv(1);
            return;
        }

        const Trv factor = abs_elem(source).max();
        if (factor.isSubNormal()) {
            eigenvalues.zeros();
            return;
        }
        // Referenced from eigen, to avoid under/overflow in householder.
        const Trv scale = factor.stripSignificand();
        WorkingMatrix normalized = source * reciprocal(scale);
        if (source.getRow() == 2) {
            compute2D(normalized, scale);
            return;
        }

        auto tridiagonal = Tridiagonalization<Tv, Order>(normalized);
        WorkingMatrix working = tridiagonal.getMatrixT();
        if (getNeedEigenvectors())
            eigenvectors.values() = tridiagonal.getMatrixQ();

        const size_t order = working.getRow();
        size_t upper = order - 1;
        size_t total_iter = 0;
        const size_t max_iter = Deflatable::MaxIterationPerCol * order;
        while (1 <= upper && upper < order) {
            const size_t lower = Deflatable::activeWindowDownDiag(working, upper);
            if (lower == upper) {
                upper -= 1;
            }
            else {
                const size_t sub_order = upper - lower + 1;
                stepQR(working, lower, sub_order);
                ++total_iter;
            }

            if (total_iter == max_iter)
                throw BadConvergenceException("Exceed max iteration of SymmEigenSolver");
        }
        eigenvalues.values() = working.diag() * scale;
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::reverse(const Matrix auto& source) {
        const size_t order = eigenvalues.getLength();
        const auto& eigs = eigenvalues.values();
        const auto& vecs = eigenvectors.values();
        const Tv tol = Tv(std::sqrt(std::numeric_limits<Tv>::epsilon())) * abs(eigs).max();
        const auto factors = WorkingMatrix::generate([&](size_t r, size_t c) noexcept {
            if (r == c)
                return Tv(0);
            const Tv delta = eigs[c] - eigs[r];
            return abs(delta) <= tol ? Tv(0) : reciprocal(delta);
        }, order, order);
        WorkingMatrix kernel = hadamard(factors, vecs.transpose() * eigenvectors.grads());
        kernel.diag() = eigenvalues.grads();
        source.reverse(vecs * kernel * vecs.transpose());
    }

    template<Scalar T, size_t Order>
    void swap(SymmEigenSolver<T, Order>& solver1, SymmEigenSolver<T, Order>& solver2) noexcept {
        solver1.swap(solver2);
    }
}

#ifdef PHYSICA_MKL
    #include "SymmEigenSolver_MKL.h"
#endif
