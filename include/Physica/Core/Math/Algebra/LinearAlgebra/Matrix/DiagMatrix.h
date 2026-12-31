/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "MatrixImpl/RValueMatrix.h"

namespace Physica {
    template<Scalar T, size_t Order = Dynamic>
    class DiagMatrix : public RValueMatrix<DiagMatrix<T, Order>> {
        using This = DiagMatrix<T, Order>;
        using Base = RValueMatrix<This>;
        using VectorType = DenseVector<T, Order>;
    protected:
        using typename Base::Tr;
        using typename Base::Trv;
        using typename Base::Tv;
    private:
        VectorType diags;
    public:
        DiagMatrix() = default;
        explicit DiagMatrix(size_t order);
        explicit DiagMatrix(VectorType diags_) noexcept;
        DiagMatrix(const This&) = default;
        DiagMatrix(This&&) noexcept = default;
        ~DiagMatrix() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;

        using Base::operator*;
        void operator*=(const Scalar auto& x);
        [[nodiscard]] auto operator*(this auto&&, Vector auto&& v) noexcept;
        /* Operations */
        [[nodiscard]] T calc(size_t row, size_t col) const;
        [[nodiscard]] Tv calc_value(size_t row, size_t col) const;
        void reverse(const Matrix auto& grad) const noexcept;

        void resize(this auto&, size_t order);

        [[nodiscard]] Tr lnAbsDet() const;
        [[nodiscard]] T sgndet() const;

        [[nodiscard]] This inv() const;
        [[nodiscard]] auto&& transpose(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) hermite(this auto&&) noexcept;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        void swap(This& __restrict obj) noexcept;
        /* Getters */
        [[nodiscard]] auto&& diag(this auto&& self) noexcept;
        [[nodiscard]] constexpr size_t getOrder() const noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isFastAssign() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept { return MatrixMajor::BothMajor; }
        [[nodiscard]] static This identity(size_t order);
    };

    template<Scalar T, size_t Order>
    DiagMatrix<T, Order>::DiagMatrix(size_t order) : diags(order) {}

    template<Scalar T, size_t Order>
    DiagMatrix<T, Order>::DiagMatrix(VectorType diags_) noexcept : diags(std::move(diags_)) {}

    template<Scalar T, size_t Order>
    void DiagMatrix<T, Order>::operator*=(const Scalar auto& x) {
        diags *= x;
    }

    template<Scalar T, size_t Order>
    auto DiagMatrix<T, Order>::operator*(this auto&& self, Vector auto&& v) noexcept {
        assert(self.getOrder() == v.getLength());
        return hadamard(std::forward<decltype(self)>(self).diag(), std::forward<decltype(v)>(v));
    }

    template<Scalar T, size_t Order>
    T DiagMatrix<T, Order>::calc(size_t row, size_t col) const {
        return row == col ? diags[row] : T(0);
    }

    template<Scalar T, size_t Order>
    auto DiagMatrix<T, Order>::calc_value(size_t row, size_t col) const -> Tv {
        return calc(row, col).value();
    }

    template<Scalar T, size_t Order>
    void DiagMatrix<T, Order>::resize(this auto& self, size_t order) {
        self.diags.resize(order);
    }

    template<Scalar T, size_t Order>
    auto DiagMatrix<T, Order>::lnAbsDet() const -> Tr {
        return ln(abs(diags)).sum();
    }

    template<Scalar T, size_t Order>
    auto DiagMatrix<T, Order>::sgndet() const -> T {
        return unit(diags).prod();
    }

    template<Scalar T, size_t Order>
    auto DiagMatrix<T, Order>::inv() const -> This {
        return This(reciprocal(diags));
    }

    template<Scalar T, size_t Order>
    void DiagMatrix<T, Order>::reverse(const Matrix auto& grad) const noexcept {
        static_assert(T::isReverseDiff());
        static_assert(!Diffable<decltype(grad)>, "[Error]: The gradient of reverse diff must be a plain value");
        assert(grad.getOrder() == getOrder());
        diags.reverse(grad.diag());
    }

    template<Scalar T, size_t Order>
    auto&& DiagMatrix<T, Order>::transpose(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self);
    }

    template<Scalar T, size_t Order>
    decltype(auto) DiagMatrix<T, Order>::hermite(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).conjugate();
    }

    template<Scalar T, size_t Order>
    decltype(auto) DiagMatrix<T, Order>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (T::isDiffable())
            return DiagMatrix<Tv, Order>(std::forward<Self>(self).diag().values());
        else
            return std::forward<Self>(self);
    }

    template<Scalar T, size_t Order>
    void DiagMatrix<T, Order>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        diags.swap(obj.diags);
    }

    template<Scalar T, size_t Order>
    auto&& DiagMatrix<T, Order>::diag(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).diags;
    }

    template<Scalar T, size_t Order>
    constexpr size_t DiagMatrix<T, Order>::getOrder() const noexcept {
        if constexpr (Order == Dynamic)
            return diags.getLength();
        else
            return Order;
    }

    template<Scalar T, size_t Order>
    __host__ __device__ consteval size_t DiagMatrix<T, Order>::getRowAtCompile() noexcept {
        return Order;
    }

    template<Scalar T, size_t Order>
    __host__ __device__ consteval size_t DiagMatrix<T, Order>::getColAtCompile() noexcept {
        return Order;
    }

    template<Scalar T, size_t Order>
    auto DiagMatrix<T, Order>::identity(size_t order) -> This {
        return This(VectorType(order, 1));
    }
}

namespace Physica {
    template<Scalar T, size_t Order>
    class Traits<DiagMatrix<T, Order>> {
    public:
        using ScalarType = T;
    };
}

#include "DiagMatrixImpl/GEMM.h"
#include "DiagMatrixImpl/InverseGEMM.h"
