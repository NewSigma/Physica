/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/RValueMatrix.h"

namespace Physica {
    template<Scalar T>
    class HermiteToeplitzMatrix : public RValueMatrix<HermiteToeplitzMatrix<T>>{
        using This = HermiteToeplitzMatrix<T>;
        using Base = RValueMatrix<This>;
        // static_assert(T::isComplex(), "[Error]: Use SymmToeplitzMatrix instead"); // TODO: Add SymmToeplitzMatrix

        VectorND<T> firstCol;
    public:
        HermiteToeplitzMatrix() = default;
        explicit HermiteToeplitzMatrix(size_t size);
        explicit HermiteToeplitzMatrix(VectorND<T> firstCol_) noexcept;
        HermiteToeplitzMatrix(const This&) = default;
        HermiteToeplitzMatrix(This&&) noexcept = default;
        ~HermiteToeplitzMatrix() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        /* Operations */
        [[nodiscard]] T calc(size_t row, size_t col) const noexcept;

        [[nodiscard]] auto&& hermite(this auto&&) noexcept;
        void swap(This& obj) noexcept;
        /* Getters */
        [[nodiscard]] const auto& getFirstCol() const noexcept { return firstCol; }
        [[nodiscard]] size_t getOrder() const noexcept { return firstCol.getLength(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept { return MatrixMajor::BothMajor; }
    };

    template<Scalar T>
    HermiteToeplitzMatrix<T>::HermiteToeplitzMatrix(size_t size) : firstCol(size) {
        firstCol[0].imag() = 0;
    }

    template<Scalar T>
    HermiteToeplitzMatrix<T>::HermiteToeplitzMatrix(VectorND<T> firstCol_) noexcept : firstCol(std::move(firstCol_)) {
        assert(firstCol[0].imag().isZero() && "[Error]: Not a hermite matrix");
    }

    template<Scalar T>
    T HermiteToeplitzMatrix<T>::calc(size_t row, size_t col) const noexcept {
        bool flag = row >= col;
        size_t delta = flag ? row - col : col - row;
        T x = firstCol[delta];
        return flag ? x : x.conjugate();
    }

    template<Scalar T>
    auto&& HermiteToeplitzMatrix<T>::hermite(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self);
    }

    template<Scalar T>
    void HermiteToeplitzMatrix<T>::swap(This& obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        firstCol.swap(obj.firstCol);
    }
}

namespace Physica {
    template<Scalar T>
    class Traits<HermiteToeplitzMatrix<T>> {
    public:
        using ScalarType = T;
    };
}
