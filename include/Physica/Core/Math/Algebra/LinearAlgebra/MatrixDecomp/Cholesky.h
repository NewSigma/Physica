/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/Matrix.h"
#include "Physica/Core/Parallel/Parallel.h"

namespace Physica {
    /**
     * Decomposite a symmetrical, positive matrix A into LL^T.
     * If target matrix is a column matrix, return lower triangular matrix L, if row matrix, return upper triangular matrix L^T
     */
    template<Matrix M>
    class Cholesky : public RValueMatrix<Cholesky<M>> {
        using This = Cholesky;
        using Base = RValueMatrix<Cholesky<M>>;
        const M& source;
    public:
        explicit Cholesky(const M& source_);
        ~Cholesky() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto& target) const;
        /* Getters */
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return source.getOrder(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept;
    };

    template<Matrix M>
    Cholesky<M>::Cholesky(const M& source_) : source(source_) {
        assert(source.isSquare());
    }
    /**
     * Implemented the square method
     */
    template<Matrix M>
    template<ExecutePolicy P>
    void Cholesky<M>::assign(Matrix auto& target) const {
        using ScalarType = std::remove_cvref_t<decltype(target)>::ScalarType;
        const size_t order = source.getRow();
        /* Handle first vector */ {
            const auto diag = sqrt(source[0, 0]);
            target[0, 0] = diag;
            const ScalarType inv_diag = reciprocal(diag);
            for (size_t minor = 1; minor < order; ++minor)
                target.refFromMajorMinor(0, minor) = source.refFromMajorMinor(0, minor) * inv_diag;
        }
        /* Handle other vectors */ {
            for (size_t major = 1; major < order; ++major) {
                size_t minor = 0;
                for (; minor < major; ++minor)
                    target.refFromMajorMinor(major, minor) = ScalarType(0);

                ScalarType diag = source[major, major];
                /* major == minor */ {
                    for (size_t k = 0; k < major; ++k)
                        diag -= square(target.refFromMajorMinor(k, major));
                    diag = sqrt(diag);
                    target[major, major] = diag;
                    ++minor;
                }
                const ScalarType inv_diag = reciprocal(diag);

                for (; minor < order; ++minor) {
                    ScalarType temp = source.refFromMajorMinor(major, minor);
                    for (size_t k = 0; k < major; ++k)
                        temp -= target.refFromMajorMinor(k, major) * target.refFromMajorMinor(k, minor);
                    target.refFromMajorMinor(major, minor) = temp * inv_diag;
                }
            }
        }
    }

    template<Matrix M>
    __host__ __device__ consteval size_t Cholesky<M>::getRowAtCompile() noexcept {
        return std::remove_cvref_t<M>::getRowAtCompile();
    }

    template<Matrix M>
    __host__ __device__ consteval size_t Cholesky<M>::getColAtCompile() noexcept {
        return std::remove_cvref_t<M>::getColAtCompile();
    }

    template<Matrix M>
    __host__ __device__ consteval int Cholesky<M>::getMajor() noexcept {
        return M::getMajor();
    }
}

namespace Physica {
    template<Matrix M>
    class Traits<Cholesky<M>> {
    public:
        using ScalarType = M::ScalarType;
    };
}
