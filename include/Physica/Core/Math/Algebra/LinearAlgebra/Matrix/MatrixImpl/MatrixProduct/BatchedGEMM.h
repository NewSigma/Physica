/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstddef>
#include <type_traits>
#include <utility>
#include "Physica/Core/Utils/Container/Array2D.h"
#include "Physica/Core/Utils/NoImpl.h"

namespace Physica {
    template<Scalar T>
    class BatchedGEMM {
        using This = BatchedGEMM;

        struct Operand {
            size_t row = 0;
            size_t col = 0;
            size_t majorStride = 0;
            bool trans = false;

            [[nodiscard]] auto transpose() const noexcept -> Operand;
        };
        using Operands = Array<Operand, 3>;
    public:
        using PointerTable = Array2D<T*, MatrixMajor::Row, 3>;
    private:
        PointerTable ptrs;
        Operands operands{};
    public:
        BatchedGEMM() = default;
        BatchedGEMM(const Matrix auto& a, const Matrix auto& b, Matrix auto& c, size_t batchSize);
        BatchedGEMM(const Matrix auto& a, const Matrix auto& b, Matrix auto& c, PointerTable ptrs_);
        BatchedGEMM(const This&) = default;
        BatchedGEMM(This&&) noexcept = default;
        ~BatchedGEMM() = default;
        /* Operators */
        This& operator=(This obj) noexcept;
        /* Operations */
        void batch(size_t index, Array<T*, 3> handles) noexcept;
        void batch(size_t index, const Matrix auto& a, const Matrix auto& b, Matrix auto& c) noexcept;

        void compute(T alpha = T(1), T beta = T(0));
        void compute(std::ptrdiff_t strideA, std::ptrdiff_t strideB, std::ptrdiff_t strideC, T alpha = T(1), T beta = T(0));
        void compute_base(T alpha, T beta) noexcept;
        void compute_mkl(T alpha, T beta) noexcept;
        void compute_mkl(std::ptrdiff_t strideA, std::ptrdiff_t strideB, std::ptrdiff_t strideC, T alpha, T beta) noexcept;

        void reshape(const Matrix auto& a, const Matrix auto& b, Matrix auto& c);
        void resize(size_t batchSize);
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] const auto& getPointers() const noexcept { return ptrs; }
        [[nodiscard]] size_t getBatchSize() const noexcept { return ptrs.getCol(); }
    private:
        BatchedGEMM(const Operands& operands_, PointerTable ptrs_);

        [[nodiscard]] static auto makeOperand(const Matrix auto& m) -> Operand;
        [[nodiscard]] static auto makeOperands(const Matrix auto& a, const Matrix auto& b, Matrix auto& c) -> Operands;
        [[nodiscard]] bool isPackedStrided(std::ptrdiff_t strideA, std::ptrdiff_t strideB, std::ptrdiff_t strideC) const noexcept;
        /* Friends */
        friend class device_obj<This>;
    };

    template<Scalar T>
    BatchedGEMM<T>::BatchedGEMM(const Matrix auto& a, const Matrix auto& b, Matrix auto& c, size_t batchSize)
            : operands(makeOperands(a, b, c)) {
        resize(batchSize);
    }

    template<Scalar T>
    BatchedGEMM<T>::BatchedGEMM(const Matrix auto& a, const Matrix auto& b, Matrix auto& c, PointerTable ptrs_)
            : BatchedGEMM(a, b, c, ptrs_.getCol()) {
        for (size_t i = 0; i < ptrs_.getCol(); ++i)
            batch(i, {ptrs_[0, i], ptrs_[1, i], ptrs_[2, i]});
    }

    template<Scalar T>
    BatchedGEMM<T>::BatchedGEMM(const Operands& operands_, PointerTable ptrs_) : ptrs(std::move(ptrs_)), operands(operands_) {}

    template<Scalar T>
    auto BatchedGEMM<T>::operator=(This obj) noexcept -> This& {
        swap(obj);
        return *this;
    }

    template<Scalar T>
    void BatchedGEMM<T>::batch(size_t index, Array<T*, 3> handles) noexcept {
        ptrs[0, index] = handles[operands[2].trans ? 1 : 0];
        ptrs[1, index] = handles[operands[2].trans ? 0 : 1];
        ptrs[2, index] = handles[2];
    }

    template<Scalar T>
    void BatchedGEMM<T>::batch(size_t index, const Matrix auto& a, const Matrix auto& b, Matrix auto& c) noexcept {
        batch(index, {const_cast<T*>(a.data_handle()), const_cast<T*>(b.data_handle()), c.data_handle()});
    }

    template<Scalar T>
    void BatchedGEMM<T>::compute(T alpha, T beta) {
        if constexpr (HasMKL() && !T::isDiffable() && (T::Prec == Float32 || T::Prec == Float64))
            compute_mkl(alpha, beta);
        else
            compute_base(alpha, beta);
    }

    template<Scalar T>
    void BatchedGEMM<T>::compute_base(T, T) noexcept {
        noImpl("No host batched GEMM support");
    }

    template<Scalar T>
    void BatchedGEMM<T>::compute(std::ptrdiff_t strideA, std::ptrdiff_t strideB, std::ptrdiff_t strideC, T alpha, T beta) {
        const size_t batchSize = getBatchSize();
        assert(batchSize != 0 && "[Error]: Batch size must not be zero");
        if constexpr (HasMKL() && !T::isDiffable() && (T::Prec == Float32 || T::Prec == Float64)) {
            if (!isPackedStrided(strideA, strideB, strideC)) {
                // MKL does not support; fallback to pointer table
                T* const first = ptrs[0, 0];
                T* const second = ptrs[1, 0];
                T* const baseA = operands[2].trans ? second : first;
                T* const baseB = operands[2].trans ? first : second;
                T* const baseC = ptrs[2, 0];
                for (size_t index = 0; index < batchSize; ++index) {
                    const auto offset = std::ptrdiff_t(index);
                    batch(index, {baseA + offset * strideA, baseB + offset * strideB, baseC + offset * strideC});
                }
                compute_mkl(alpha, beta);
                return;
            }
            compute_mkl(strideA, strideB, strideC, alpha, beta);
        }
        else
            noImpl("No host strided batched GEMM support");
    }

    template<Scalar T>
    void BatchedGEMM<T>::reshape(const Matrix auto& a, const Matrix auto& b, Matrix auto& c) {
        operands = makeOperands(a, b, c);
    }

    template<Scalar T>
    void BatchedGEMM<T>::resize(size_t batchSize) {
        assert(batchSize != 0 && "[Error]: Batch size must not be zero");
        if (getBatchSize() != batchSize)
            ptrs.resize(3, batchSize);
    }

    template<Scalar T>
    void BatchedGEMM<T>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        std::swap(operands, obj.operands);
        ptrs.swap(obj.ptrs);
    }

    template<Scalar T>
    auto BatchedGEMM<T>::makeOperand(const Matrix auto& m) -> Operand {
        using Expr = std::remove_cvref_t<decltype(m)>;
        static_assert(Expr::isStrided(), "[Error]: The operands must be strided matrices");
        static_assert(Expr::getMinorStrideAtCompile() == 1, "[Error]: BLAS expects a contiguous minor direction");
        constexpr bool IsTranspose = instanceof<remove_device_obj_t<Expr>, Transpose>;
        auto&& storage = [&m]() -> decltype(auto) {
            if constexpr (IsTranspose)
                return m.transpose();
            else
                return m;
        }();
        Operand result{};
        result.row = m.getRow();
        result.col = m.getCol();
        result.majorStride = storage.getMajorStride();
        result.trans = MatrixMajor::isRowMatrix<decltype(storage)>() != IsTranspose;
        return result;
    }

    template<Scalar T>
    auto BatchedGEMM<T>::makeOperands(const Matrix auto& a, const Matrix auto& b, Matrix auto& c) -> Operands {
        c.assert_assign(a * b);
        const Operand opA = makeOperand(a);
        const Operand opB = makeOperand(b);
        const Operand opC = makeOperand(c);
        Operands result{};
        if (opC.trans) {
            result[0] = opB.transpose();
            result[1] = opA.transpose();
        }
        else {
            result[0] = opA;
            result[1] = opB;
        }
        result[2] = opC;
        return result;
    }

    template<Scalar T>
    auto BatchedGEMM<T>::isPackedStrided(std::ptrdiff_t strideA, std::ptrdiff_t strideB, std::ptrdiff_t strideC) const noexcept -> bool {
        const bool transposedProduct = operands[2].trans;
        const std::ptrdiff_t stridea = transposedProduct ? strideB : strideA;
        const std::ptrdiff_t strideb = transposedProduct ? strideA : strideB;
        const std::ptrdiff_t colsA = operands[0].trans ? operands[0].row : operands[0].col;
        const std::ptrdiff_t colsB = operands[1].trans ? operands[1].row : operands[1].col;
        const std::ptrdiff_t colsC = operands[2].trans ? operands[2].row : operands[2].col;
        return stridea >= std::ptrdiff_t(operands[0].majorStride * colsA)
            && strideb >= std::ptrdiff_t(operands[1].majorStride * colsB)
            && strideC >= std::ptrdiff_t(operands[2].majorStride * colsC);
    }

    template<Scalar T>
    auto BatchedGEMM<T>::Operand::transpose() const noexcept -> Operand {
        Operand result = *this;
        std::swap(result.row, result.col);
        result.trans = !result.trans;
        return result;
    }
}

#ifdef PHYSICA_MKL
    #include "BatchedGEMM_MKL.h"
#endif
