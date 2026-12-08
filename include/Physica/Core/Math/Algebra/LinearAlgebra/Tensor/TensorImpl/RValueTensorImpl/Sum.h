/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueTensor.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/RValueMatrix.h"

namespace Physica {
    template<class X, int Dim>
    class TensorSum : public std::conditional_t<std::remove_cvref_t<X>::NDim == 3, RValueMatrix<TensorSum<X, Dim>>, RValueTensor<TensorSum<X, Dim>>> {
        using This = TensorSum;
        using X1 = std::remove_cvref_t<X>;

        constexpr static int NDimIn = X1::NDim;
        constexpr static int NDimOut = NDimIn - 1;
        constexpr static int RowDim = (Dim == 0) ? 1 : 0;
        constexpr static int ColDim = (Dim <= 1) ? 2 : 1;
        constexpr static bool Degenerated = NDimOut == 2;
        using Base = std::conditional_t<Degenerated, RValueMatrix<This>, RValueTensor<This>>;
        using IndexIn = Index<NDimIn>;
        using IndexOut = Index<NDimOut>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        decay_rvalue_t<X> mat;
    public:
        explicit TensorSum(X&& mat_) noexcept;
        TensorSum(const This&) = default;
        TensorSum(This&&) noexcept = default;
        ~TensorSum() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] T calc(size_t row, size_t col) const requires(Degenerated);
        [[nodiscard]] T calc(const IndexOut& index) const;

        void reverse(const Matrix auto&) const noexcept requires(Degenerated);
        void reverse(const Tensor auto&) const noexcept requires(!Degenerated);
        /* Getters */
        [[nodiscard]] IndexOut getShape() const noexcept;
        [[nodiscard]] constexpr size_t getRow() const noexcept requires(Degenerated);
        [[nodiscard]] constexpr size_t getCol() const noexcept requires(Degenerated);
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept requires(Degenerated);
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept requires(Degenerated);
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept requires(Degenerated);
        [[nodiscard]] __host__ __device__ consteval static bool isStaticShape() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getSizeAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static IndexOut getShapeAtCompile() noexcept;
    private:
        template<class> friend class device_obj;
    };

    template<class X, int Dim>
    TensorSum<X, Dim>::TensorSum(X&& mat_) noexcept : mat(std::forward<X>(mat_)) {}

    template<class X, int Dim>
    auto TensorSum<X, Dim>::calc(size_t row, size_t col) const -> T requires(Degenerated) {
        IndexOut index = IndexOut::zeros(NDimOut);
        index[0] = row;
        index[1] = col;
        return calc(index);
    }

    template<class X, int Dim>
    auto TensorSum<X, Dim>::calc(const IndexOut& index) const -> T {
        IndexIn full = IndexIn::zeros(NDimIn);
        size_t j = 0;
        for (int i = 0; i < NDimIn; ++i)
            full[i] = (i == Dim) ? 0 : index[j++];
        T result = T(0);
        const size_t numReduced = mat.dim(Dim);
        for (size_t k = 0; k < numReduced; ++k) {
            full[Dim] = k;
            result += mat.calc(full);
        }
        return result;
    }

    template<class X, int Dim>
    void TensorSum<X, Dim>::reverse(const Matrix auto&) const noexcept requires(Degenerated) {
        noImpl();
    }

    template<class X, int Dim>
    void TensorSum<X, Dim>::reverse(const Tensor auto&) const noexcept requires(!Degenerated) {
        noImpl();
    }

    template<class X, int Dim>
    auto TensorSum<X, Dim>::getShape() const noexcept -> IndexOut {
        const auto shape = mat.getShape();
        IndexOut result = IndexOut::zeros(NDimOut);
        size_t j = 0;
        for (int i = 0; i < NDimIn; ++i) {
            if (i != Dim)
                result[j++] = shape[i];
        }
        return result;
    }

    template<class X, int Dim>
    constexpr auto TensorSum<X, Dim>::getRow() const noexcept -> size_t requires(Degenerated) {
        return mat.dim(RowDim);
    }

    template<class X, int Dim>
    constexpr auto TensorSum<X, Dim>::getCol() const noexcept -> size_t requires(Degenerated) {
        return mat.dim(ColDim);
    }

    template<class X, int Dim>
    __host__ __device__ consteval int TensorSum<X, Dim>::getMajor() noexcept requires(Degenerated) {
        return RowDim < ColDim ? MatrixMajor::Row : MatrixMajor::Col;
    }

    template<class X, int Dim>
    __host__ __device__ consteval auto TensorSum<X, Dim>::getRowAtCompile() noexcept -> size_t requires(Degenerated) {
        return X1::getShapeAtCompile()[RowDim];
    }

    template<class X, int Dim>
    __host__ __device__ consteval auto TensorSum<X, Dim>::getColAtCompile() noexcept -> size_t requires(Degenerated) {
        return X1::getShapeAtCompile()[ColDim];
    }

    template<class X, int Dim>
    __host__ __device__ consteval bool TensorSum<X, Dim>::isStaticShape() noexcept {
        constexpr auto shape = getShapeAtCompile();
        bool result = true;
        for (int i = 0; i < NDimOut; ++i)
            result &= (shape[i] != Dynamic);
        return result;
    }

    template<class X, int Dim>
    __host__ __device__ consteval auto TensorSum<X, Dim>::getSizeAtCompile() noexcept -> size_t {
        constexpr auto shape = getShapeAtCompile();
        size_t result = 1;
        for (int i = 0; i < NDimOut; ++i) {
            if (shape[i] == Dynamic)
                return Dynamic;
            result *= shape[i];
        }
        return result;
    }

    template<class X, int Dim>
    __host__ __device__ consteval auto TensorSum<X, Dim>::getShapeAtCompile() noexcept -> IndexOut {
        constexpr auto shape = X1::getShapeAtCompile();
        IndexOut result = IndexOut::zeros(NDimOut);
        size_t j = 0;
        for (int i = 0; i < NDimIn; ++i) {
            if (i != Dim)
                result[j++] = shape[i];
        }
        return result;
    }
}

namespace Physica {
    template<class X, int Dim>
    class Traits<TensorSum<X, Dim>> {
        using X1 = std::remove_cvref_t<X>;
    public:
        using ScalarType = X1::ScalarType;
        constexpr static int NDim = X1::NDim - 1;
    };
}
