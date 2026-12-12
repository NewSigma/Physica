/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/LValueMatrix.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/Givens.h"

namespace Physica {
    /**
     * Hold public part of deflatable algorithms. E.g. \class Schur and \class SymmEigenSolver
     */
    class Deflatable {
    protected:
        constexpr static size_t MaxIterationPerCol = 40; // Reference to Eigen

        static size_t activeWindowDownDiag(Matrix auto& mat, size_t upper);
        static size_t activeWindowUpDiag(Matrix auto& mat, size_t upper);

        template<Matrix M, Matrix U>
        static void triangulize2D(M& mat, size_t index, U& matrixU, bool computeMatrixU) noexcept;
    };
    /**
     * We should process columns whose index is less or equal than \param upper
     *
     * \returns We should process columns whose index is greater or equal to the returned index
     */
    size_t Deflatable::activeWindowDownDiag(Matrix auto& mat, size_t upper) {
        using Trv = std::remove_cvref_t<decltype(mat)>::ScalarType::RealType::ValueType;
        const Trv epsilon = std::numeric_limits<Trv>::epsilon();
        assert(upper < mat.getRow());
        size_t lower = upper;
        size_t lower_1 = upper - 1;
        for (; lower_1 < lower; --lower, --lower_1) { // Make use of overflow
            Trv temp = abs(mat[lower, lower].value()) + abs(mat[lower_1, lower_1].value());
            temp = std::max(temp, epsilon) * epsilon;
            if (abs(mat[lower, lower_1].value()) < temp) {
                mat[lower, lower_1] = 0;
                break;
            }
        }
        return lower;
    }

    size_t Deflatable::activeWindowUpDiag(Matrix auto& mat, size_t upper) {
        using Trv = std::remove_cvref_t<decltype(mat)>::ScalarType::RealType::ValueType;
        assert(upper < mat.getRow());
        size_t lower = upper;
        size_t lower_1 = upper - 1;
        for (; lower_1 < lower; --lower, --lower_1) { // Make use of overflow
            Trv temp = abs(mat[lower, lower].value()) + abs(mat[lower_1, lower_1].value());
            temp = std::max(abs(temp * Trv(std::numeric_limits<Trv>::epsilon())), Trv(std::numeric_limits<Trv>::min()));
            if (abs(mat[lower_1, lower]) < temp) {
                mat[lower_1, lower] = 0;
                break;
            }
        }
        return lower;
    }
    /**
     * Upper triangulize submatrix of \param mat, whose columns have index \param index and \param index + 1.
     */
    template<Matrix M, Matrix U>
    void Deflatable::triangulize2D(M& mat, size_t index, U& matrixU, bool computeMatrixU) noexcept {
        using T = typename std::remove_cvref_t<M>::ScalarType;
        static_assert(!T::isComplex(), "[Error]: Complex matrix is not supported");
        const size_t index_1 = index + 1;
        const T p = T(0.5) * (mat[index, index] - mat[index_1, index_1]);
        const T q = square(p) + mat[index, index_1] * mat[index_1, index];
        // A pair of complex eigenvalues cannot be eliminated by a real rotation
        if (q.isNegative())
            return;

        const T z = sqrt(q);
        Vector2D<T> target;
        target[0] = p + (p.isPositive() ? z : -z); // Select the root that ensure numerical stable
        target[1] = mat[index_1, index];
        auto givensVector = givens(target, 0, 1);
        auto block1 = mat.rightCols(index);
        applyGivens(givensVector, block1, index, index_1);
        auto block2 = mat.topRows(index_1 + 1);
        givensVector[1] = -givensVector[1];
        applyGivens(block2, givensVector, index, index_1);
        mat[index_1, index] = T(0);
        if (computeMatrixU)
            applyGivens(matrixU, givensVector, index, index_1);
    }
}
