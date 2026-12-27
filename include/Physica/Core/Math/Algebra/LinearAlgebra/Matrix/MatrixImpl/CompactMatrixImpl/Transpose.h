/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../CompactMatrix.h"

namespace Physica {
    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    class Transpose<M> : public CompactMatrix<Transpose<M>> {
        using This = Transpose;
        using Base = CompactMatrix<This>;
    public:
        using typename Base::T;
        using typename Base::Tv;
    private:
        decay_rvalue_t<M> mat;
    public:
        constexpr Transpose(M&& mat_) : mat(std::forward<M>(mat_)) {}
        Transpose(const This&) = default;
        Transpose(This&&) noexcept = default;
        ~Transpose() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto&& target) const;
        void assign_mkl(Matrix auto&& target) const;

        [[nodiscard]] constexpr auto&& transpose(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) hermite(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) flatten(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] auto grads(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getRow() const noexcept { return mat.getCol(); }
        [[nodiscard]] constexpr size_t getCol() const noexcept { return mat.getRow(); }
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return mat.getOrder(); }
        [[nodiscard]] constexpr auto data_handle(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSymm() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isStaticHermite() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isFastAssign() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept;
    };

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    template<ExecutePolicy P>
    void Transpose<M>::assign(Matrix auto&& target) const {
        constexpr bool LargeMatrix = Base::getSizeAtCompile() == Dynamic;
        constexpr bool UseMKL = HasMKL() && Internal::EnableLAPACK<M, decltype(target)>::value
                             && MatrixMajor::isSameMajor<M, decltype(target)>()
                             && target.getMinorStrideAtCompile() == 1;
        if constexpr (LargeMatrix && UseMKL) {
            if (Base::getSize() <= 16)
                Base::template assign<P>(target);
            else
                assign_mkl(target);
        }
        else
            Base::template assign<P>(target);
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    constexpr auto&& Transpose<M>::transpose(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), M>(self.mat);
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    decltype(auto) Transpose<M>::conjugate(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (T::isComplex())
            return propagate_rvalue_reference<Self, M>(self.mat).hermite();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    decltype(auto) Transpose<M>::hermite(this auto&& self) noexcept {
        using Self = decltype(self);
        return propagate_rvalue_reference<Self, M>(self.mat).conjugate();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    decltype(auto) Transpose<M>::flatten(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).transpose().flatten();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    decltype(auto) Transpose<M>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<decltype(self)>(self).transpose().values().transpose();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    template<int GradOrder>
    auto Transpose<M>::grads(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).transpose().template grads<GradOrder>().transpose();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    constexpr auto Transpose<M>::data_handle(this auto&& self) noexcept {
        return self.mat.data_handle();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    __host__ __device__ consteval size_t Transpose<M>::getRowAtCompile() noexcept {
        return std::remove_cvref_t<M>::getColAtCompile();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    __host__ __device__ consteval size_t Transpose<M>::getColAtCompile() noexcept {
        return std::remove_cvref_t<M>::getRowAtCompile();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    __host__ __device__ consteval int Transpose<M>::getMajor() noexcept {
        constexpr static int OtherMajor = MatrixMajor::isColMatrix<M>() ? MatrixMajor::Row : MatrixMajor::Col;
        return MatrixMajor::isBothMajor<M>() ? MatrixMajor::BothMajor : OtherMajor;
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    __host__ __device__ consteval bool Transpose<M>::isStaticSymm() noexcept {
        static_assert(!std::remove_cvref_t<M>::isStaticSymm(), "[Error]: Do not construct Transpose<> for a statically symmetric matrix");
        return false;
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    __host__ __device__ consteval bool Transpose<M>::isStaticHermite() noexcept {
        return std::remove_cvref_t<M>::isStaticHermite();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    __host__ __device__ consteval bool Transpose<M>::isStaticSquare() noexcept {
        return std::remove_cvref_t<M>::isStaticSquare();
    }

    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    __host__ __device__ consteval bool Transpose<M>::isFastAssign() noexcept {
        return std::remove_cvref_t<M>::isFastAssign();
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    class Transpose<V> : public CompactMatrix<Transpose<V>> {
        using This = Transpose;
        using Base = CompactMatrix<This>;
    public:
        using typename Base::T;
        using typename Base::Tv;
    private:
        decay_rvalue_t<V> vec;
    public:
        constexpr explicit Transpose(V&& vec_) : vec(std::forward<V>(vec_)) {}
        Transpose(const This&) = default;
        Transpose(This&&) noexcept = default;
        ~Transpose() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] constexpr auto&& transpose(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) hermite(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) flatten(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        template<int GradOrder = 1>
        [[nodiscard]] auto grads(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] constexpr static size_t getRow() noexcept { return 1; }
        [[nodiscard]] constexpr size_t getCol() const noexcept { return vec.getLength(); }
        [[nodiscard]] constexpr size_t getOrder() const noexcept;
        [[nodiscard]] constexpr auto data_handle(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept { return MatrixMajor::Row; }
    };

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    constexpr auto&& Transpose<V>::transpose(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), V>(self.vec);
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    decltype(auto) Transpose<V>::conjugate(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (T::isComplex())
            return propagate_rvalue_reference<Self, V>(self.vec).hermite();
        else
            return std::forward<Self>(self);
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    decltype(auto) Transpose<V>::hermite(this auto&& self) noexcept {
        using Self = decltype(self);
        return propagate_rvalue_reference<Self, V>(self.vec).conjugate();
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    decltype(auto) Transpose<V>::flatten(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).transpose();
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    decltype(auto) Transpose<V>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<decltype(self)>(self).transpose().values().transpose();
        else
            return std::forward<Self>(self);
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    template<int GradOrder>
    auto Transpose<V>::grads(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).transpose().template grads<GradOrder>().transpose();
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    constexpr size_t Transpose<V>::getOrder() const noexcept {
        assert(Base::isSquare() && "[Error]: getOrder() assumes square matrix");
        return 1;
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    constexpr auto Transpose<V>::data_handle(this auto&& self) noexcept {
        return self.vec.data_handle();
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    __host__ __device__ consteval size_t Transpose<V>::getRowAtCompile() noexcept {
        return 1;
    }

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    __host__ __device__ consteval size_t Transpose<V>::getColAtCompile() noexcept {
        return std::remove_cvref_t<V>::getSizeAtCompile();
    }
}

namespace Physica {
    template<Matrix M> requires(std::remove_cvref_t<M>::isCompact())
    class Traits<Transpose<M>> {
    public:
        using ScalarType = std::remove_cvref_t<M>::ScalarType;
    };

    template<Vector V> requires(std::remove_cvref_t<V>::isCompact())
    class Traits<Transpose<V>> {
    public:
        using ScalarType = std::remove_cvref_t<V>::ScalarType;
    };
}

#ifdef PHYSICA_MKL
    #include "Transpose_MKL.h"
#endif
