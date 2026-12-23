/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "SymmEigenSolver.h"
#include "Physica/Core/Exception/MKL/Lapack.h"

namespace Physica {
    template<Scalar T, size_t Order>
    auto SymmEigenSolver<T, Order>::compute_mkl(Matrix auto&& source) -> Handle {
        if constexpr (ReverseDiff<T>) {
            decltype(auto) source_ = decay_rvalue(std::forward<decltype(source)>(source));
            compute_mkl_impl(source_.values());
            zero_grads();
            co_await suspend_always{};
            reverse(source_);
        }
        else
            compute_mkl_impl(source);
        co_return;
    }

    template<Scalar T, size_t Order>
    void SymmEigenSolver<T, Order>::compute_mkl_impl(const Matrix auto& source) {
        static_assert(!Diffable<decltype(source)>, "[Error]: Input matrix must be non-differentiable");
        static_assert(Tv::Prec == Float32 || Tv::Prec == Float64);
        using Tm = decltype(std::declval<Tv>().toMKL());
        constexpr int Major = MatrixMajor::isColMatrix<decltype(source)>() ? MatrixMajor::Col : MatrixMajor::Row;
        constexpr int Layout = Major == MatrixMajor::Col ? LAPACK_COL_MAJOR : LAPACK_ROW_MAJOR;

        eigenvectors.values() = source;

        const int jobz = getNeedEigenvectors() ? 'V' : 'N';
        const size_t n = source.getRow();
        const size_t lda = n;
        auto* a = reinterpret_cast<Tm*>(eigenvectors.values().data());
        auto* w = reinterpret_cast<Tm*>(eigenvalues.values().data());
        if constexpr (Tv::Prec == Float32)
            check_lapack(LAPACKE_ssyevd_64(Layout, jobz, 'U', n, a, lda, w));
        else
            check_lapack(LAPACKE_dsyevd_64(Layout, jobz, 'U', n, a, lda, w));
    }
}
