/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#include "Physica/Core/Math/Algebra/Canonicalization.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/DenseVector.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/DenseMatrix.h"
#include "Test.h"

using namespace Physica;

using Expr1 = decltype(VectorND<float64>() * float64(1));
using Expr2 = decltype(VectorND<float64>() + VectorND<float64>());
using Expr3 = decltype(VectorND<float32>() + VectorND<float32>());

namespace {
    template<class T1, class T2>
    consteval bool exclusive() noexcept {
        return canonicalized<T1, T2>() != canonicalized<T2, T1>();
    }

    template<class T1, class T2, class T3>
    consteval bool transitive() noexcept {
        return !(canonicalized<T1, T2>() && canonicalized<T2, T3>()) || canonicalized<T1, T3>();
    }
}

static_assert(Internal::type_order<VectorND<float64>, VectorND<float64>>() == 0);
static_assert(Internal::type_order<VectorND<float64>, VectorND<float32>>() != 0);
static_assert((Internal::type_order<int, long>() < 0) && (Internal::type_order<long, int>() > 0));
// Scalars with equal scores
static_assert(exclusive<float64, float32>());
// Vectors with equal scores
static_assert(exclusive<VectorND<float64>, VectorND<float32>>());
// Equal scores are broken by the type order
static_assert(canonicalized<VectorND<float64>, VectorND<float32>>() == (Internal::type_order<VectorND<float64>, VectorND<float32>>() > 0));
// Expression templates with equal scores
static_assert(exclusive<Expr1, Expr2>());
static_assert(exclusive<Expr2, Expr3>());
// Mixed concept scores are ordered by concept score
static_assert(canonicalized<VectorND<float64>, float64>());
static_assert(canonicalized<Expr1, VectorND<float64>>());
static_assert(transitive<float64, VectorND<float64>, VectorND<float32>>());
static_assert(transitive<VectorND<float32>, VectorND<float64>, Expr1>());
static_assert(transitive<VectorND<float64>, Expr2, Expr3>());

int main() {
    // Reordering operands must yield the same expression type
    const auto v64 = VectorND<float64>();
    const auto v32 = VectorND<float32>();
    static_assert(std::is_same_v<decltype(hadamard(v64, v32)), decltype(hadamard(v32, v64))>);
    static_assert(std::is_same_v<decltype(hadamard(v64, v64)), decltype(hadamard(v64, v64))>);

    syntax_only([]() {
        auto expr = VectorND<float64>() * float64(1);
        auto complex_vec = VectorND<cfloat64>();
        std::ignore = hadamard(expr, complex_vec);
    });

    syntax_only([]() {
        // Test that canonicalization of row vector are proper
        using Mat1x3 = DenseMatrix<float64, MatrixMajor::Col, 1, 3>;
        using Mat3x3 = DenseMatrix<float64, MatrixMajor::Col, 3, 3>;
        static_assert(canonicalized<Mat3x3, Mat1x3>() && !canonicalized<Mat1x3, Mat3x3>());
    });
    return 0;
}
