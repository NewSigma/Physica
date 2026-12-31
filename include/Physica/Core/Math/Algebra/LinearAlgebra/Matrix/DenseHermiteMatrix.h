/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2022-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstring>
#include "Physica/Core/Utils/Container/SymmArray.h"
#include "MatrixImpl/RValueMatrix.h"

namespace Physica {
    template<Scalar T, size_t Order> class DenseSymmMatrix;
    /**
     * \class DenseHermiteMatrix: Save the upper triangle part of hermite matrix
     */
    template<Scalar T, size_t Order = Dynamic>
    class DenseHermiteMatrix : public RValueMatrix<DenseHermiteMatrix<T, Order>> {
        using This = DenseHermiteMatrix<T, Order>;
        using Base = RValueMatrix<This>;
    protected:
        using typename Base::Tr;
    private:
        SymmArray<T, Order> storage;
    public:
        DenseHermiteMatrix() = default;
        DenseHermiteMatrix(size_t order);
        DenseHermiteMatrix(size_t order, const T& t);
        DenseHermiteMatrix(const Matrix auto& mat);
        DenseHermiteMatrix(const This&) = default;
        DenseHermiteMatrix(This&&) noexcept = default;
        ~DenseHermiteMatrix() = default;
        /* Operators */
        This& operator=(const This&) = default;
        This& operator=(This&&) noexcept = default;
        This& operator=(Tr value);
        [[nodiscard]] bool operator==(this const auto& self, const Matrix auto& other) noexcept;
        [[nodiscard]] decltype(auto) operator[](size_t row, size_t col);
        /* Operations */
        [[nodiscard]] T calc(size_t row, size_t col) const;

        [[nodiscard]] const This& hermite() const noexcept { return *this; }

        void resize(this auto&, size_t order, auto&&... args);
        void swap(This& __restrict m) noexcept;
        void zeros(this auto&) noexcept;

        template<RNG R>
        void random_uniform(this auto&);
        template<RNG R>
        void random_normal(this auto&);
        template<RNG R>
        void random_any(this auto&, auto& distribution);

        const H5Dataset<1> read(const H5Loc& loc, const char* name);
        H5Dataset<1> write(H5Loc& loc, const char* name) const;
        /* Getters */
        using Base::getDerived;
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return storage.getOrder(); }
        [[nodiscard]] auto&& asVector(this auto&& self) noexcept { return self.storage.asArray(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept { return MatrixMajor::BothMajor; }
        [[nodiscard]] static This identity(size_t order);
        template<RNG R>
        [[nodiscard]] static This random_uniform(size_t order);
        template<RNG R>
        [[nodiscard]] static This random_normal(size_t order);
        template<RNG R>
        [[nodiscard]] static This random_any(size_t order, auto& distribution);
    };

    template<Scalar T, size_t Order>
    DenseHermiteMatrix<T, Order>::DenseHermiteMatrix(size_t order) : storage(order) {}

    template<Scalar T, size_t Order>
    DenseHermiteMatrix<T, Order>::DenseHermiteMatrix(size_t order, const T& t) : storage(order, t) {}

    template<Scalar T, size_t Order>
    DenseHermiteMatrix<T, Order>::DenseHermiteMatrix(const Matrix auto& mat)
            : DenseHermiteMatrix(mat.getRow()) {
        assert(mat.getRow() == mat.getCol());
        size_t index = 0;
        for (size_t i = 0; i < mat.getRow(); ++i) {
            for (size_t j = i; j < mat.getRow(); ++j) {
                asVector()[index] = mat.calc(i, j);
                ++index;
            }
        }
    }

    template<Scalar T, size_t Order>
    auto DenseHermiteMatrix<T, Order>::operator=(Tr value) -> This& {
        asVector() = value;
        return *this;
    }

    template<Scalar T, size_t Order>
    bool DenseHermiteMatrix<T, Order>::operator==(this const auto& self, const Matrix auto& other) noexcept {
        if constexpr (Base::isDiffable() || !std::is_trivially_copyable_v<T>)
            return self.RValueMatrix<This, T>::operator==(other);
        else if constexpr (std::same_as<std::remove_cvref_t<decltype(other)>, This>) {
            if (self.getOrder() != other.getOrder())
                return false;
            const auto& lhs = self.asVector();
            const auto& rhs = other.asVector();
            return std::memcmp(lhs.data(), rhs.data(), lhs.getLength() * sizeof(T)) == 0;
        }
        else
            return self.RValueMatrix<This, T>::operator==(other);
    }

    template<Scalar T, size_t Order>
    decltype(auto) DenseHermiteMatrix<T, Order>::operator[](size_t row, size_t col) {
        assert(row <= col); // Optimize: possible to make use of this condition
        return storage[row, col];
    }

    template<Scalar T, size_t Order>
    T DenseHermiteMatrix<T, Order>::calc(size_t row, size_t col) const {
        T x = storage[row, col];
        return col >= row ? x : x.conjugate();
    }

    template<Scalar T, size_t Order>
    void DenseHermiteMatrix<T, Order>::zeros(this auto& self) noexcept {
        self.storage.zeros();
    }

    template<Scalar T, size_t Order>
    void DenseHermiteMatrix<T, Order>::resize(this auto& self, size_t order, auto&&... args) {
        self.storage.resize(order, std::forward<decltype(args)>(args)...);
    }

    template<Scalar T, size_t Order>
    void DenseHermiteMatrix<T, Order>::swap(DenseHermiteMatrix& __restrict m) noexcept {
        assert(this != &m && "[Error]: Self swap is likely a bug");
        storage.swap(m.storage);
    }

    template<Scalar T, size_t Order>
    template<RNG R>
    void DenseHermiteMatrix<T, Order>::random_uniform(this auto& self) {
        self.asVector().template random_uniform<R>();
        for (size_t i = 0; i < self.getOrder(); ++i)
            self[i, i].imag() = Tr(0);
    }

    template<Scalar T, size_t Order>
    template<RNG R>
    void DenseHermiteMatrix<T, Order>::random_normal(this auto& self) {
        self.asVector().template random_normal<R>();
        for (size_t i = 0; i < self.getOrder(); ++i)
            self[i, i].imag() = Tr(0);
    }

    template<Scalar T, size_t Order>
    template<RNG R>
    void DenseHermiteMatrix<T, Order>::random_any(this auto& self, auto& distribution) {
        self.asVector().template random_any<R>(distribution);
        for (size_t i = 0; i < self.getOrder(); ++i)
            self[i, i].imag() = Tr(0);
    }

    template<Scalar T, size_t Order>
    __host__ __device__ consteval size_t DenseHermiteMatrix<T, Order>::getRowAtCompile() noexcept {
        return Order;
    }

    template<Scalar T, size_t Order>
    __host__ __device__ consteval size_t DenseHermiteMatrix<T, Order>::getColAtCompile() noexcept {
        return Order;
    }

    template<Scalar T, size_t Order>
    auto DenseHermiteMatrix<T, Order>::identity(size_t order) -> This {
        This result(order);
        result.zeros();
        for (size_t i = 0; i < order; ++i)
            result[i, i] = T(1);
        return result;
    }

    template<Scalar T, size_t Order>
    template<RNG R>
    auto DenseHermiteMatrix<T, Order>::random_uniform(size_t order) -> This {
        This result(order);
        result.template random_uniform<R>();
        return result;
    }

    template<Scalar T, size_t Order>
    template<RNG R>
    auto DenseHermiteMatrix<T, Order>::random_normal(size_t order) -> This {
        This result(order);
        result.template random_normal<R>();
        return result;
    }

    template<Scalar T, size_t Order>
    template<RNG R>
    auto DenseHermiteMatrix<T, Order>::random_any(size_t order, auto& distribution) -> This {
        This result(order);
        result.template random_any<R>(distribution);
        return result;
    }
#ifdef PHYSICA_HDF5
    template<Scalar T, size_t Order>
    const H5Dataset<1> DenseHermiteMatrix<T, Order>::read(
            const H5Loc& loc, const char* name) {
        return asVector().read(loc, name);
    }

    template<Scalar T, size_t Order>
    H5Dataset<1> DenseHermiteMatrix<T, Order>::write(
            H5Loc& loc, const char* name) const {
        return asVector().write(loc, name);
    }
#endif

    template<Scalar T, size_t Order>
    void swap(DenseHermiteMatrix<T, Order>& m1, DenseHermiteMatrix<T, Order>& m2) noexcept {
        m1.swap(m2);
    }
}

namespace Physica {
    template<Scalar T, size_t Order>
    class Traits<DenseHermiteMatrix<T, Order>> {
        static_assert(T::isComplex(), "[Error]: Using a symmetric matrix is preferred for real numbers");
    public:
        using ScalarType = T;
    };
}
