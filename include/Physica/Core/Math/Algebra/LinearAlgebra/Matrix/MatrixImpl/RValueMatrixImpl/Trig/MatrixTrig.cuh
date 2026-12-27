/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2025-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueMatrixImpl.cuh"
#include "MatrixTrig.h"

namespace Physica {
    template<Matrix M, bool Upper, bool Unit>
    class device_obj<MatrixTrig<M, Upper, Unit>> : public device_obj<RValueMatrix<MatrixTrig<M, Upper, Unit>>> {
        using host_obj = MatrixTrig<M, Upper, Unit>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueMatrix<host_obj>>;
        using Ref = add_device_obj<M>::type;
    protected:
        using typename Base::T;
        using typename Base::Tr;
        using typename Base::Tv;
        using typename Base::Trv;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<M>>> mat;
    public:
        __host__ __device__ device_obj(Ref mat);
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        using Base::calc;
        [[nodiscard]] __device__ T calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const;

        [[nodiscard]] auto lnAbsDet() const;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] __host__ __device__ auto&& getExpr(this auto&& self) noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getRow() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getCol() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getOrder() const noexcept;
    };

    template<Matrix M, bool Upper, bool Unit>
    __host__ __device__ device_obj<MatrixTrig<M, Upper, Unit>>::device_obj(Ref mat) : mat(asStruct(mat)) {}

    template<Matrix M, bool Upper, bool Unit>
    __device__ auto device_obj<MatrixTrig<M, Upper, Unit>>::calc(size_t row, size_t col, instanceof_x<ThreadBlock> auto block) const -> T {
        if constexpr (Upper) {
            if (row > col)
                return Trv(0);
        }
        else {
            if (row < col)
                return Trv(0);
        }

        if constexpr (Unit)
            if (row == col)
                return Trv(1);
        return getExpr().calc(row, col, block);
    }

    template<Matrix M, bool Upper, bool Unit>
    auto device_obj<MatrixTrig<M, Upper, Unit>>::lnAbsDet() const {
        if constexpr (Unit)
            return Trv(0);
        else {
            assert(!Base::diag().prod().isZero() && "[Error]: Singular matrix");
            return ln(abs(Base::diag())).sum();
        }
    }

    template<Matrix M, bool Upper, bool Unit>
    decltype(auto) device_obj<MatrixTrig<M, Upper, Unit>>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            using Value = decltype(std::forward<decltype(self)>(self).getExpr().values())::host_obj;
            return device_obj<MatrixTrig<Value, Upper, Unit>>(std::forward<decltype(self)>(self).getExpr().values());
        }
        else
            return std::forward<Self>(self);
    }

    template<Matrix M, bool Upper, bool Unit>
    __host__ __device__ auto&& device_obj<MatrixTrig<M, Upper, Unit>>::getExpr(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.mat.getDerived());
    }

    template<Matrix M, bool Upper, bool Unit>
    __host__ __device__ constexpr size_t device_obj<MatrixTrig<M, Upper, Unit>>::getRow() const noexcept {
        if constexpr (Upper)
            return std::min(getExpr().getRow(), getExpr().getCol());
        else
            return getExpr().getRow();
    }

    template<Matrix M, bool Upper, bool Unit>
    __host__ __device__ constexpr size_t device_obj<MatrixTrig<M, Upper, Unit>>::getCol() const noexcept {
        if constexpr (Upper)
            return getExpr().getCol();
        else
            return std::min(getExpr().getRow(), getExpr().getCol());
    }

    template<Matrix M, bool Upper, bool Unit>
    __host__ __device__ constexpr size_t device_obj<MatrixTrig<M, Upper, Unit>>::getOrder() const noexcept {
        if constexpr (Upper)
            return getExpr().getCol();
        else
            return getExpr().getRow();
    }
}

namespace Physica {
    template<Matrix M, bool Upper, bool Unit>
    class Traits<device_obj<MatrixTrig<M, Upper, Unit>>> : public Traits<MatrixTrig<M, Upper, Unit>> {};
}

#include "GEMM.cuh"
#include "Inverse.cuh"
#include "InvGEMV.cuh"
#include "InvGEMM.cuh"
