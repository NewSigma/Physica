/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/Backend.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Eigen/ForwardSymmEigenSolver.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Eigen/SymmEigenSolver.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DiffDenseMatrix.h"
#include "Physica/Core/Math/Random/Random.h"
#include "Physica/Core/Scalar/Diff.h"
#include "Test.h"

using namespace Physica;
using RandomSource = Random<MT19937, std::mt19937::default_seed>;

namespace {
    template<Matrix M, Backend B>
    void eigenTestImpl(const M& mat, double precision) {
        using ScalarType = M::ScalarType;
        using VectorType = DenseVector<ScalarType, M::getRowAtCompile()>;
        using EigenvectorMatrix = SymmEigenSolver<ScalarType>::EigenvectorMatrix;

        auto solver = SymmEigenSolver<ScalarType>(mat.getRow(), true);
        if constexpr (B == Backend::MKL)
            solver.compute_mkl(mat);
        else
            solver.compute_base(mat);
        solver.sort();

        const size_t order = mat.getRow();
        EigenvectorMatrix eigenvectors = solver.getEigenvectors();
        for (size_t i = 0; i < order; ++i) {
            if (i != 0)
                expect(solver.getEigenvalues()[i - 1] <= solver.getEigenvalues()[i]);

            VectorType v1 = mat * eigenvectors.col(i);
            VectorType v2 = eigenvectors.col(i) * ScalarType(solver.getEigenvalues()[i]);
            expect(vectorNear(v1, v2, precision));
        }
    }

    void eigenTest(const Matrix auto& m, double prec) {
        using M = std::remove_cvref_t<decltype(m)>;
        eigenTestImpl<M, Backend::Base>(m, prec);

        if constexpr (HasMKL() && !Diffable<M>)
            eigenTestImpl<M, Backend::MKL>(m, prec);
    }

    void reverse() {
        using T = float64;
        using dfloat = Diff<T, DiffMode::Reverse, 1>;
        constexpr size_t N = 3;
        using Matrix3D = DenseMatrix<T, MatrixMajor::Col, N, N>;

        const Matrix3D data{
            {-0.590316, -2.195140, -2.374630},
            {-1.250060, -0.297493,  1.403490},
            { 0.517063, -0.956614, -0.920775},
        };
        auto input = DenseMatrix<dfloat, MatrixMajor::Col, N, N>(data + data.transpose());
        auto solver = SymmEigenSolver<dfloat, N>(N);
        {
            auto _ = solver.compute(input);
            solver.getEigenvalues().reverse(T(1));
        }
        expect(matrixNear(input.grads(), Matrix3D::identity(N), 1E-12));
    }
}

int main() {
    /* 2x2 is a separate branch */ {
        using MatrixType = DenseMatrix<float64, MatrixMajor::Col, 2, 2>;
        const MatrixType mat1{
            {2, 1},
            {1, 3},
        };
        eigenTest(mat1, 1E-15);

        const MatrixType mat2{
            {2, 0},
            {0, 1},
        };
        eigenTest(mat2, 1E-15);
    }
    {
        using MatrixType = DenseMatrix<float64, MatrixMajor::Col, 3, 3>;
        const MatrixType data{
            {-0.590316, -2.195140, -2.374630},
            {-1.250060, -0.297493,  1.403490},
            { 0.517063, -0.956614, -0.920775},
        };
        const MatrixType mat = data + data.transpose();
        eigenTest(mat, 1E-14);

        using T = Diff<float64, DiffMode::Forward, 1>;
        using DiffMatrix = DenseMatrix<T, MatrixMajor::Col, 3, 3>;
        const DiffMatrix mat1 = mat;
        eigenTest(mat1, 1E-14);
    }
    {
        using MatrixType = DenseSymmMatrix<float64>;
        const auto mat = MatrixType::random_uniform<RandomSource>(8);
        eigenTest(mat, 1E-12);
    }
    reverse();
}
