/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueMatrix.cuh"

namespace Physica {
    template<class M, bool ReduceCol>
    class device_obj<MatrixSum<M, ReduceCol>> : public device_obj<RValueVector<MatrixSum<M, ReduceCol>>> {
        using host_obj = MatrixSum<M, ReduceCol>;
        using This = device_obj<MatrixSum<M, ReduceCol>>;
        using Base = device_obj<RValueVector<host_obj>>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        PlainStruct<const device_obj<M>> mat;
    public:
        __host__ __device__ device_obj(const device_obj<M>& mat_) : mat(asStruct(mat_)) {}
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t index, instanceof_x<ThreadBlock> auto block) const;

        using Base::reverse;
        void reverse(const Vector auto& grad) const noexcept;

        [[nodiscard]] __host__ __device__ decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept;
        [[nodiscard]] __host__ __device__ const device_obj<M>& getExpr() const noexcept { return mat.getDerived(); }
    };

    template<class M, bool ReduceCol>
    __device__ auto device_obj<MatrixSum<M, ReduceCol>>::calc(size_t index, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (ReduceCol)
            return mat.getDerived().row(index).sum(block);
        else
            return mat.getDerived().col(index).sum(block);
    }

    template<class M, bool ReduceCol>
    void device_obj<MatrixSum<M, ReduceCol>>::reverse(const Vector auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        if constexpr (ReduceCol)
            mat.getDerived().reverse(grad);
        else
            mat.getDerived().transpose().reverse(grad);
    }

    template<class M, bool ReduceCol>
    __host__ __device__ decltype(auto) device_obj<MatrixSum<M, ReduceCol>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            using Value = decltype(self.getExpr().values())::host_obj;
            return device_obj<MatrixSum<Value, ReduceCol>>(self.getExpr().values());
        }
        else
            return std::forward<Self>(self);
    }

    template<class M, bool ReduceCol>
    __host__ __device__ constexpr size_t device_obj<MatrixSum<M, ReduceCol>>::getLength() const noexcept {
        if constexpr (ReduceCol)
            return mat.getDerived().getRow();
        else
            return mat.getDerived().getCol();
    }
}

namespace Physica {
    template<Matrix M, bool ReduceCol>
    class Traits<device_obj<MatrixSum<M, ReduceCol>>> : public Traits<MatrixSum<M, ReduceCol>> {};
}
