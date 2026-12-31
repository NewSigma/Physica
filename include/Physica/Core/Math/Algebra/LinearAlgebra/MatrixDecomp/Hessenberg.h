/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "HouseholderSequence.h"

namespace Physica {
    template<Scalar T, size_t Order> class HessenbergMatrixH;
    /**
     * Decomposite matrix A like A = QHQ^H
     *
     * References:
     * [1] Gene H. Golub, Charles F. Van Loan. Matrix computations 4th edition[M]. John Hopkins University Press, 2013
     * [2] Eigen; https://eigen.tuxfamily.org
     */
    template<Scalar T, size_t Order = Dynamic>
    class Hessenberg {
        constexpr static size_t NormVectorLength = Order == Dynamic ? Dynamic : (Order - 2);
        using RealType = T::RealType;
        using MatrixH = HessenbergMatrixH<T, Order>;
        using HouseholderNorm = DenseVector<T, NormVectorLength>;
        using This = Hessenberg<T, Order>;
    public:
        using WorkingMatrix = DenseMatrix<T, MatrixH::getMajor(), Order, Order>;
    protected:
        using Tr = T::RealType;
        using Trv = Tr::ValueType;
    private:
        WorkingMatrix working;
        HouseholderNorm normVector;
    public:
        Hessenberg(const Matrix auto& source);
        Hessenberg(const This&) = default;
        Hessenberg(This&&) noexcept = default;
        ~Hessenberg() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        void resize(size_t size);
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return working.getOrder(); }
        [[nodiscard]] MatrixH getMatrixH() const noexcept { return MatrixH(*this); }
        [[nodiscard]] HouseholderSequence<WorkingMatrix> getMatrixQ() const noexcept;
    private:
        void compute(const Matrix auto& source);
        friend class HessenbergMatrixH<T, Order>;
    };

    template<Scalar T, size_t Order>
    Hessenberg<T, Order>::Hessenberg(const Matrix auto& source) {
        resize(source.getRow());
        compute(source);
    }

    template<Scalar T, size_t Order>
    void Hessenberg<T, Order>::resize(size_t size) {
        assert(size >= 3 && "[Error]: Hessenberg decomposition with a size smaller than 3 does not perform any operations");
        working.resize(size, size);
        normVector.resize(size - 2);
    }

    template<Scalar T, size_t Order>
    void Hessenberg<T, Order>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        working.swap(obj.working);
        normVector.swap(obj.normVector);
    }

    template<Scalar T, size_t Order>
    auto Hessenberg<T, Order>::getMatrixQ() const noexcept -> HouseholderSequence<WorkingMatrix> {
        HouseholderSequence result(working);
        result.setSize(working.getRow() - 2);
        result.setShift(1);
        return result;
    }

    template<Scalar T, size_t Order>
    void Hessenberg<T, Order>::compute(const Matrix auto& source) {
        static_assert(Order > 2 || Order == Dynamic, "Unnecessary Hessenberg operation on matrixes whose rank is 1 or 2");
        assert(source.getRow() == source.getCol());
        assert(source.getRow() > 2);
        const size_t order = source.getRow();
        working = source;
        for (size_t i = 0; i < order - 2; ++i) {
            auto to_col = working.col(i);
            auto temp = to_col.tail(i + 1);

            T factor;
            if (temp[0].squaredNorm() <= RealType(std::numeric_limits<RealType>::min()))
                factor = Trv(1);
            else
                factor = unit(temp[0]);

            const RealType norm = temp.householder();
            normVector[i] = -norm * factor;

            if (!norm.isZero()) {
                auto target_right = working.rightCols(i + 1);
                applyHouseholder(target_right, temp);
                auto target_bottomRight = working.bottomRightCorner(i + 1);
                applyHouseholder(temp, target_bottomRight);
            }
        }
    }

    template<Scalar T, size_t Order>
    class HessenbergMatrixH : public RValueMatrix<HessenbergMatrixH<T, Order>> {
        using This = HessenbergMatrixH<T, Order>;
        using Base = RValueMatrix<This>;
        const Hessenberg<T, Order>& hess;
    public:
        HessenbergMatrixH(const Hessenberg<T, Order>& hess_) : hess(hess_) {}
        HessenbergMatrixH(const This&) = delete;
        HessenbergMatrixH(This&&) noexcept = delete;
        ~HessenbergMatrixH() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto& target) const;
        /* Getters */
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return hess.getOrder(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept { return Order; }
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept { return Order; }
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept { return MatrixMajor::Col; }
    };

    template<Scalar T, size_t Order>
    template<ExecutePolicy P>
    void HessenbergMatrixH<T, Order>::assign(Matrix auto& target) const {
        using RealType = T::RealType;
        const size_t order = getOrder();
        size_t i = 0;
        for (; i < order - 2; ++i) {
            auto fromCol = hess.working.col(i);
            auto toCol = target.col(i);
            auto copy = toCol.head(i + 1);
            copy = fromCol.head(i + 1);
            toCol[i + 1] = hess.normVector[i];
            auto zero = toCol.tail(i + 2);
            zero = RealType(0);
        }
        auto copy = target.rightCols(i);
        copy = hess.working.rightCols(i);
    }
}

namespace Physica {
    template<Scalar T, size_t Order>
    class Traits<HessenbergMatrixH<T, Order>> {
    public:
        using ScalarType = T;
    };
}
