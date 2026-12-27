/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../../RValueMatrix.cuh"

namespace Physica {
    template<class M>
    class device_obj<RealMatrix<M>> : public device_obj<RValueMatrix<RealMatrix<M>>> {
        using host_obj = RealMatrix<M>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj_t<M>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        __host__ __device__ explicit device_obj(Ref mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const { return mat.getDerived().calc(row, col, block).real(); }

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return mat.getDerived().getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return mat.getDerived().getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return mat.getDerived().getOrder(); }
    };

    template<class M>
    __host__ __device__ decltype(auto) device_obj<RealMatrix<M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), Ref>(self.mat.getDerived()).values().reals();
        else
            return std::forward<Self>(self);
    }

    template<class M>
    class device_obj<ImagMatrix<M>> : public device_obj<RValueMatrix<ImagMatrix<M>>> {
        using host_obj = ImagMatrix<M>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj_t<M>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        __host__ __device__ explicit device_obj(Ref mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const { return mat.getDerived().calc(row, col, block).imag(); }

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return mat.getDerived().getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return mat.getDerived().getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return mat.getDerived().getOrder(); }
    };

    template<class M>
    __host__ __device__ decltype(auto) device_obj<ImagMatrix<M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), Ref>(self.mat.getDerived()).values().imags();
        else
            return std::forward<Self>(self);
    }

    template<class M>
    class device_obj<SquaredNormMatrix<M>> : public device_obj<RValueMatrix<SquaredNormMatrix<M>>> {
        using host_obj = SquaredNormMatrix<M>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj_t<M>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        __host__ __device__ explicit device_obj(Ref mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const { return mat.getDerived().calc(row, col, block).squaredNorm(); }

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return mat.getDerived().getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return mat.getDerived().getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return mat.getDerived().getOrder(); }
    };

    template<class M>
    __host__ __device__ decltype(auto) device_obj<SquaredNormMatrix<M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), Ref>(self.mat.getDerived()).values().squaredNorms();
        else
            return std::forward<Self>(self);
    }

    template<class M>
    class device_obj<NormMatrix<M>> : public device_obj<RValueMatrix<NormMatrix<M>>> {
        using host_obj = NormMatrix<M>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj_t<M>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        __host__ __device__ explicit device_obj(Ref mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const { return mat.getDerived().calc(row, col, block).norm(); }

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return mat.getDerived().getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return mat.getDerived().getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return mat.getDerived().getOrder(); }
    };

    template<class M>
    __host__ __device__ decltype(auto) device_obj<NormMatrix<M>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return propagate_rvalue_reference<decltype(self), Ref>(self.mat.getDerived()).values().norms();
        else
            return std::forward<Self>(self);
    }

    template<class M>
    class device_obj<ValueMatrix<M>> : public device_obj<RValueMatrix<ValueMatrix<M>>> {
        using host_obj = ValueMatrix<M>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj_t<M>;
    protected:
        using typename Base::T;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        __host__ __device__ explicit device_obj(Ref mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const { return mat.getDerived().calc(row, col, block).value(); }
        [[nodiscard]] __device__ T calc_value(size_t row, size_t col) const { return calc(row, col); }
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return mat.getDerived().getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return mat.getDerived().getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return mat.getDerived().getOrder(); }
    };

    template<class M, int GradOrder>
    class device_obj<GradMatrix<M, GradOrder>> : public device_obj<RValueMatrix<GradMatrix<M, GradOrder>>> {
        using host_obj = GradMatrix<M, GradOrder>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj_t<M>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        __host__ __device__ explicit device_obj(Ref mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const { return mat.getDerived().calc(row, col, block).template grad<GradOrder>(); }
        [[nodiscard]] __device__ Tv calc_value(size_t row, size_t col) const { return calc(row, col).value(); }
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept { return mat.getDerived().getRow(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept { return mat.getDerived().getCol(); }
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept { return mat.getDerived().getOrder(); }
    };
}

namespace Physica {
    template<class M>
    class Traits<device_obj<RealMatrix<M>>> : public Traits<RealMatrix<M>> {};

    template<class M>
    class Traits<device_obj<ImagMatrix<M>>> : public Traits<ImagMatrix<M>> {};

    template<class M>
    class Traits<device_obj<SquaredNormMatrix<M>>> : public Traits<SquaredNormMatrix<M>> {};

    template<class M>
    class Traits<device_obj<NormMatrix<M>>> : public Traits<NormMatrix<M>> {};

    template<class M>
    class Traits<device_obj<ValueMatrix<M>>> : public Traits<ValueMatrix<M>> {};

    template<class M, int GradOrder>
    class Traits<device_obj<GradMatrix<M, GradOrder>>> : public Traits<GradMatrix<M, GradOrder>> {};
}
