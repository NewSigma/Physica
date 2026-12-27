/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <concepts>
#include <cstddef>
#include "Physica/Core/Utils/Container/Array.h"
#include "../PermMatrix.h"
#include "../MatrixImpl/MatrixProduct/GEMM.h"

namespace Physica {
    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    class GEMM<M1, M2> : public RValueMatrix<GEMM<M1, M2>> {
        using This = GEMM;
        using Base = RValueMatrix<This>;
        constexpr static bool PermLHS = instanceof_tx<M1, PermMatrix>;
        static_assert(PermLHS ? std::remove_cvref_t<M2>::isLValueMatrix()
                              : std::remove_cvref_t<M1>::isLValueMatrix(),
                      "[Error]: The non-permutation operand must be an LValueMatrix");
    protected:
        using typename Base::T;
    private:
        decay_rvalue_t<M1> lhs;
        decay_rvalue_t<M2> rhs;
    public:
        GEMM(M1&& lhs_, M2&& rhs_);
        GEMM(const This&) = default;
        GEMM(This&&) noexcept = default;
        ~GEMM() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_inplace() const;

        [[nodiscard]] T calc(size_t row, size_t col) const;

        void reverse(const Matrix auto& grad) const noexcept;

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
        /* Getters */
        [[nodiscard]] auto&& getLHS(this auto&&) noexcept;
        [[nodiscard]] auto&& getRHS(this auto&&) noexcept;
        [[nodiscard]] constexpr size_t getRow() const noexcept { return lhs.getRow(); }
        [[nodiscard]] constexpr size_t getCol() const noexcept { return rhs.getCol(); }
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return lhs.getOrder(); }
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept;
    private:
        static void permute(const Array<size_t>& indices, std::invocable<size_t, size_t> auto swapper) noexcept;
    };

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    GEMM<M1, M2>::GEMM(M1&& lhs_, M2&& rhs_) : lhs(std::forward<M1>(lhs_)), rhs(std::forward<M2>(rhs_)) {
        assert(getLHS().getCol() == getRHS().getRow() && "[Error]: Dimensions do not match");
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    template<ExecutePolicy P>
    void GEMM<M1, M2>::assign(Matrix auto&& target) const {
        target.assert_assign(*this);
        if constexpr (PermLHS) {
            getRHS().assign(target);
            permute(getLHS().getIndices(), [&](size_t i, size_t j) { target.swap_row(i, j); });
        }
        else {
            getLHS().assign(target);
            permute(getRHS().inv().getIndices(), [&](size_t i, size_t j) { target.swap_col(i, j); });
        }
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    template<ExecutePolicy P>
    void GEMM<M1, M2>::assign_inplace() const {
        if constexpr (PermLHS)
            permute(getLHS().getIndices(), [this](size_t i, size_t j) noexcept { getRHS().swap_row(i, j); });
        else
            permute(getRHS().inv().getIndices(), [this](size_t i, size_t j) noexcept { getLHS().swap_col(i, j); });
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    auto GEMM<M1, M2>::calc(size_t row, size_t col) const -> T {
        if constexpr (PermLHS)
            return getRHS().calc(getLHS().getIndices()[row], col);
        else
            return getLHS().calc(row, getRHS().inv().getIndices()[col]);
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    void GEMM<M1, M2>::reverse(const Matrix auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        if constexpr (PermLHS)
            getRHS().reverse(getLHS().inv() * grad);
        else
            getLHS().reverse(grad * getRHS().inv());
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    decltype(auto) GEMM<M1, M2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() * std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    auto&& GEMM<M1, M2>::getLHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), M1>(self.lhs);
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    auto&& GEMM<M1, M2>::getRHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), M2>(self.rhs);
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    __host__ __device__ consteval bool GEMM<M1, M2>::isStaticSquare() noexcept {
        using LHS = std::remove_cvref_t<M1>;
        using RHS = std::remove_cvref_t<M2>;
        return Base::isStaticSquare() || (LHS::isStaticSquare() && RHS::isStaticSquare());
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    __host__ __device__ consteval size_t GEMM<M1, M2>::getRowAtCompile() noexcept {
        return std::remove_cvref_t<M1>::getRowAtCompile();
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    __host__ __device__ consteval size_t GEMM<M1, M2>::getColAtCompile() noexcept {
        return std::remove_cvref_t<M2>::getColAtCompile();
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    __host__ __device__ consteval int GEMM<M1, M2>::getMajor() noexcept {
        if constexpr (PermLHS)
            return std::remove_cvref_t<M2>::getMajor();
        else
            return std::remove_cvref_t<M1>::getMajor();
    }

    template<Matrix M1, Matrix M2> requires(instanceof_tx<M1, PermMatrix> || instanceof_tx<M2, PermMatrix>)
    void GEMM<M1, M2>::permute(const Array<size_t>& indices, std::invocable<size_t, size_t> auto swapper) noexcept {
        Array<size_t> loop(indices);
        const size_t order = loop.getLength();
        for (size_t start = 0; start < order; ++start) {
            bool visited = loop[start] == order;
            if (visited)
                continue;

            size_t current = start;
            while (true) {
                const size_t next = std::exchange(loop[current], order);
                if (next == start)
                    break;
                swapper(current, next);
                current = next;
            }
        }
    }
}
