/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <mkl_cblas.h>
#include "BatchedGEMM.h"

namespace Physica {
    template<Scalar T>
    void BatchedGEMM<T>::compute_mkl(T alpha_, T beta_) noexcept {
        using Tm = decltype(std::declval<T>().toMKL());
        const auto transA = operands[0].trans ? CblasTrans : CblasNoTrans;
        const auto transB = operands[1].trans ? CblasTrans : CblasNoTrans;
        const auto m = static_cast<MKL_INT64>(operands[0].row);
        const auto n = static_cast<MKL_INT64>(operands[1].col);
        const auto k = static_cast<MKL_INT64>(operands[0].col);
        const auto lda = static_cast<MKL_INT64>(operands[0].majorStride);
        const auto ldb = static_cast<MKL_INT64>(operands[1].majorStride);
        const auto ldc = static_cast<MKL_INT64>(operands[2].majorStride);
        const Tm alpha = alpha_.toMKL();
        const Tm beta = beta_.toMKL();
        const auto groupCount = static_cast<MKL_INT64>(1);
        const auto groupSize = static_cast<MKL_INT64>(getBatchSize());
        if constexpr (T::isComplex()) {
            if constexpr (T::Prec == Float32)
                cblas_cgemm_batch_64(CblasColMajor, &transA, &transB, &m, &n, &k, &alpha, (const void**)ptrs.data_ptr(0, 0), &lda, (const void**)ptrs.data_ptr(1, 0), &ldb, &beta, (void**)ptrs.data_ptr(2, 0), &ldc, groupCount, &groupSize);
            else {
                static_assert(T::Prec == Float64, "[Error]: Unknown ScalarType");
                cblas_zgemm_batch_64(CblasColMajor, &transA, &transB, &m, &n, &k, &alpha, (const void**)ptrs.data_ptr(0, 0), &lda, (const void**)ptrs.data_ptr(1, 0), &ldb, &beta, (void**)ptrs.data_ptr(2, 0), &ldc, groupCount, &groupSize);
            }
        }
        else {
            if constexpr (T::Prec == Float32)
                cblas_sgemm_batch_64(CblasColMajor, &transA, &transB, &m, &n, &k, &alpha, (const Tm**)ptrs.data_ptr(0, 0), &lda, (const Tm**)ptrs.data_ptr(1, 0), &ldb, &beta, (Tm**)ptrs.data_ptr(2, 0), &ldc, groupCount, &groupSize);
            else {
                static_assert(T::Prec == Float64, "[Error]: Unknown ScalarType");
                cblas_dgemm_batch_64(CblasColMajor, &transA, &transB, &m, &n, &k, &alpha, (const Tm**)ptrs.data_ptr(0, 0), &lda, (const Tm**)ptrs.data_ptr(1, 0), &ldb, &beta, (Tm**)ptrs.data_ptr(2, 0), &ldc, groupCount, &groupSize);
            }
        }
    }

    template<Scalar T>
    void BatchedGEMM<T>::compute_mkl(std::ptrdiff_t strideA, std::ptrdiff_t strideB, std::ptrdiff_t strideC, T alpha_, T beta_) noexcept {
        using Tm = decltype(std::declval<T>().toMKL());
        const auto transA = operands[0].trans ? CblasTrans : CblasNoTrans;
        const auto transB = operands[1].trans ? CblasTrans : CblasNoTrans;
        const auto m = static_cast<MKL_INT64>(operands[0].row);
        const auto n = static_cast<MKL_INT64>(operands[1].col);
        const auto k = static_cast<MKL_INT64>(operands[0].col);
        const auto lda = static_cast<MKL_INT64>(operands[0].majorStride);
        const auto ldb = static_cast<MKL_INT64>(operands[1].majorStride);
        const auto ldc = static_cast<MKL_INT64>(operands[2].majorStride);
        const auto strideA_ = static_cast<MKL_INT64>(operands[2].trans ? strideB : strideA);
        const auto strideB_ = static_cast<MKL_INT64>(operands[2].trans ? strideA : strideB);
        const auto strideC_ = static_cast<MKL_INT64>(strideC);
        const Tm alpha = alpha_.toMKL();
        const Tm beta = beta_.toMKL();
        const auto batchSize = static_cast<MKL_INT64>(getBatchSize());
        const auto* aData = reinterpret_cast<const Tm*>(ptrs[0, 0]);
        const auto* bData = reinterpret_cast<const Tm*>(ptrs[1, 0]);
        auto* cData = reinterpret_cast<Tm*>(ptrs[2, 0]);
        if constexpr (T::isComplex()) {
            if constexpr (T::Prec == Float32)
                cblas_cgemm_batch_strided_64(CblasColMajor, transA, transB, m, n, k, &alpha, aData, lda, strideA_, bData, ldb, strideB_, &beta, cData, ldc, strideC_, batchSize);
            else {
                static_assert(T::Prec == Float64, "[Error]: Unknown ScalarType");
                cblas_zgemm_batch_strided_64(CblasColMajor, transA, transB, m, n, k, &alpha, aData, lda, strideA_, bData, ldb, strideB_, &beta, cData, ldc, strideC_, batchSize);
            }
        }
        else {
            if constexpr (T::Prec == Float32)
                cblas_sgemm_batch_strided_64(CblasColMajor, transA, transB, m, n, k, alpha, aData, lda, strideA_, bData, ldb, strideB_, beta, cData, ldc, strideC_, batchSize);
            else {
                static_assert(T::Prec == Float64, "[Error]: Unknown ScalarType");
                cblas_dgemm_batch_strided_64(CblasColMajor, transA, transB, m, n, k, alpha, aData, lda, strideA_, bData, ldb, strideB_, beta, cData, ldc, strideC_, batchSize);
            }
        }
    }
}
