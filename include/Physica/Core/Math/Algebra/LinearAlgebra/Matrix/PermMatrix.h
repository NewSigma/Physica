/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "IdentityMatrix.h"
#include "MatrixImpl/RValueMatrix.h"
#include "PermMatrixImpl/PermMatrixBase.h"

namespace Physica {
    template<Scalar T>
    class PermMatrix : public RValueMatrix<PermMatrix<T>>, public PermMatrixBase {
        using This = PermMatrix;
        using Base = RValueMatrix<This>;
        static_assert(!T::isComplex() && !T::isDiffable(), "[Error]: Permutation matrix is real");

        using typename Base::Trv;
    public:
        PermMatrix() = default;
        PermMatrix(size_t order);
        PermMatrix(Array<size_t> indices_);
        explicit PermMatrix(const PermMatrixBase& base);
        PermMatrix(const This&) = default;
        PermMatrix(This&&) noexcept = default;
        ~PermMatrix() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        auto operator=(const instanceof_tx<IdentityMatrix> auto& identity) -> This&;
        /* Operations */
        [[nodiscard]] T calc(size_t row, size_t col) const;

        [[nodiscard]] T det() const;
        [[nodiscard]] constexpr static Trv lnAbsDet() noexcept { return Trv(0); }

        [[nodiscard]] This inv() const noexcept;
        [[nodiscard]] This transpose() const noexcept;

        void resize(this auto&, size_t order);
        /* Getters */
        using PermMatrixBase::getOrder;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept { return MatrixMajor::BothMajor; }
        template<std::integral I>
        [[nodiscard]] static This fromLAPACK(const Array<I>& ipiv);
    };

    template<Scalar T>
    PermMatrix<T>::PermMatrix(size_t order) : PermMatrixBase(order) {}

    template<Scalar T>
    PermMatrix<T>::PermMatrix(Array<size_t> indices_) : PermMatrixBase(std::move(indices_)) {}

    template<Scalar T>
    PermMatrix<T>::PermMatrix(const PermMatrixBase& base) : PermMatrixBase(base) {}

    template<Scalar T>
    auto PermMatrix<T>::operator=(const instanceof_tx<IdentityMatrix> auto& identity) -> This& {
        return *this = This(identity.getOrder());
    }

    template<Scalar T>
    T PermMatrix<T>::calc(size_t row, size_t col) const {
        return indices[row] == col ? T(1) : T(0);
    }

    template<Scalar T>
    T PermMatrix<T>::det() const {
        return T(parity() == 0 ? 1.0 : -1.0);
    }

    template<Scalar T>
    auto PermMatrix<T>::inv() const noexcept -> This {
        return This(PermMatrixBase::inv());
    }

    template<Scalar T>
    auto PermMatrix<T>::transpose() const noexcept -> This {
        return inv();
    }

    template<Scalar T>
    void PermMatrix<T>::resize(this auto& self, size_t order) {
        self = PermMatrix<T>(order);
    }

    template<Scalar T>
    template<std::integral I>
    auto PermMatrix<T>::fromLAPACK(const Array<I>& ipiv) -> This {
        return This(PermMatrixBase::fromLAPACK(ipiv));
    }
}

namespace Physica {
    template<Scalar T>
    class Traits<PermMatrix<T>> {
    public:
        using ScalarType = T;
    };
}

#include "PermMatrixImpl/GEMM.h"
