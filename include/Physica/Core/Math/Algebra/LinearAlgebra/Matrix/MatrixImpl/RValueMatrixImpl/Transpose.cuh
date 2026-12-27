/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueMatrix.cuh"

namespace Physica {
    template<class T>
    struct remove_transpose<device_obj<Transpose<T>>> {
        using Type = device_obj<T>;
    };

    template<Matrix M>
    class device_obj<Transpose<M>> : public device_obj<RValueMatrix<Transpose<M>>> {
        using host_obj = Transpose<M>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj<M>::type;

        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        using typename Base::T;
        using typename Base::Tv;
        using Base::isReverseDiff;
    public:
        __host__ __device__ device_obj(Ref mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::assign;
        void assign(Matrix auto&& target) const;

        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        void reverse(const Vector auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ auto&& transpose(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) hermite(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return transpose().getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return transpose().getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return transpose().getOrder(); }
    };

    template<Matrix M>
    void device_obj<Transpose<M>>::assign(Matrix auto&& target) const {
        using Target = std::remove_cvref_t<decltype(target)>;
        if constexpr (std::remove_cvref_t<M>::isFastAssign() && Target::isCompact())
            transpose().assign(target.transpose());
        else
            Base::assign(target);
    }

    template<Matrix M>
    __device__ auto device_obj<Transpose<M>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        return transpose().calc(col, row, block);
    }

    template<Matrix M>
    void device_obj<Transpose<M>>::reverse(const Vector auto& grad) const noexcept {
        static_assert(isReverseDiff());
        transpose().reverse(grad.transpose());
    }

    template<Matrix M>
    __host__ __device__ auto&& device_obj<Transpose<M>>::transpose(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.mat.getDerived());
    }

    template<Matrix M>
    __host__ __device__ decltype(auto) device_obj<Transpose<M>>::conjugate(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (T::isComplex())
            return std::forward<Self>(self).transpose().hermite();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M>
    __host__ __device__ decltype(auto) device_obj<Transpose<M>>::hermite(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).transpose().conjugate();
    }

    template<Matrix M>
    __host__ __device__ decltype(auto) device_obj<Transpose<M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<decltype(self)>(self).transpose().values();
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    class device_obj<Transpose<V>> : public device_obj<RValueMatrix<Transpose<V>>> {
        using host_obj = Transpose<V>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj<V>::type;

        PlainStruct<add_device_obj_t<std::remove_reference_t<V>>> vec;
    public:
        using typename Base::T;
        using typename Base::Tv;
        using Base::isReverseDiff;
    public:
        __host__ __device__ explicit device_obj(Ref vec_) : vec(asStruct(vec_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc([[maybe_unused]] size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        void reverse(const Vector auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ auto&& transpose(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) conjugate(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) hermite(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr static size_t getRow() noexcept { return 1; }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return vec.getDerived().getLength(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept;
    };

    template<Vector V>
    __device__ auto device_obj<Transpose<V>>::calc([[maybe_unused]] size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        assert(row == 0);
        return vec.getDerived().calc(col, block);
    }

    template<Vector V>
    void device_obj<Transpose<V>>::reverse(const Vector auto& grad) const noexcept {
        static_assert(isReverseDiff());
        vec.getDerived().reverse(grad);
    }

    template<Vector V>
    __host__ __device__ auto&& device_obj<Transpose<V>>::transpose(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.vec.getDerived());
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<Transpose<V>>::conjugate(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (T::isComplex())
            return std::forward<Self>(self).transpose().hermite();
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<Transpose<V>>::hermite(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).transpose().conjugate();
    }

    template<Vector V>
    __host__ __device__ decltype(auto) device_obj<Transpose<V>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<decltype(self)>(self).transpose().values();
        else
            return std::forward<Self>(self);
    }

    template<Vector V>
    __host__ __device__ constexpr size_t device_obj<Transpose<V>>::getOrder() const noexcept {
        assert(Base::isSquare() && "[Error]: getOrder() assumes square matrix");
        return 1;
    }
}

namespace Physica {
    template<Matrix M>
    class Traits<device_obj<Transpose<M>>> : public Traits<Transpose<M>> {};

    template<Vector V>
    class Traits<device_obj<Transpose<V>>> : public Traits<Transpose<V>> {};
}
