/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <array>
#include <cassert>
#include <cstddef>
#include <tuple>
#include <type_traits>
#include <utility>
#include "Physica/Core/Utils/NoImpl.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/MatrixProduct/GEMM.h"
#include "ChainedGEMMImpl/MatrixChainAnalyser.h"

namespace Physica {
    template<Scalar T, int Major, size_t Row, size_t Col, class Allocator>
    class DenseMatrix;

    template<Matrix... Ms>
    class ChainedGEMM final : public RValueMatrix<ChainedGEMM<Ms...>> {
        static_assert(sizeof...(Ms) >= 3, "[Error]: A chain requires at least 3 matrices");
        using This = ChainedGEMM<Ms...>;
        using Base = RValueMatrix<This>;
        constexpr static size_t NumOperands = sizeof...(Ms);
    protected:
        using typename Base::T;
        using typename Base::Tv;
    private:
        template<class U>
        using MatrixType = DenseMatrix<U, MatrixMajor::Col, Dynamic, Dynamic, HostAllocator<U>>;
        using MatrixArray = Array<MatrixType<Tv>, NumOperands>;

        std::tuple<decay_rvalue_t<Ms>...> operands;
    public:
        ChainedGEMM(Ms&&... mats);
        ChainedGEMM(const This&) = default;
        ChainedGEMM(This&&) noexcept = default;
        ~ChainedGEMM() = default;
        /* Operators */
        using Base::operator*;
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        [[nodiscard]] auto operator*(this auto&&, Vector auto&& v) noexcept;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_base(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_add(Matrix auto&& target) const;
        template<ExecutePolicy P = Sequential>
        void assign_scale_add(Matrix auto&& target, Tv alpha, Tv beta) const;

        [[nodiscard]] T calc(size_t row, size_t col) const;

        using Base::reverse;
        void reverse(const Matrix auto& grad) const noexcept;
        [[nodiscard]] MatrixChainAnalyser makeAnalyser() const;
        /* Getters */
        [[nodiscard]] constexpr size_t getRow() const noexcept { return get<0>().getRow(); }
        [[nodiscard]] constexpr size_t getCol() const noexcept { return get<NumOperands - 1>().getCol(); }
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return getRow(); }

        template<size_t I>
        [[nodiscard]] constexpr decltype(auto) get(this auto&& self) noexcept;
        [[nodiscard]] auto asTuple(this auto&& self) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ consteval static bool isFastAssign() noexcept { return true; }
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept;
    private:
        [[nodiscard]] auto multiply() const -> MatrixType<Tv>;
        [[nodiscard]] auto multiply(const MatrixChainAnalyser& solver, const MatrixArray& leaves, size_t from, size_t to) const -> MatrixType<Tv>;
        void reverseImpl(const MatrixChainAnalyser& solver, const MatrixArray& leaves, size_t from, size_t to, const MatrixType<Tv>& grad) const noexcept;
        template<size_t I = 0>
        void reverseOp(size_t index, const MatrixType<Tv>& grad) const noexcept;

        template<size_t I = 0>
        void check() const noexcept;
        template<size_t... Is>
        void fillDims(Array<size_t, NumOperands + 1>& dims, std::index_sequence<Is...>) const noexcept;
        /* Getters */
        [[nodiscard]] auto getDims() const noexcept;
        [[nodiscard]] auto materialize() const noexcept;
    };

    template<Matrix... Ms>
    ChainedGEMM<Ms...>::ChainedGEMM(Ms&&... mats) : operands(std::forward<Ms>(mats)...) {
        check();
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::operator*(this auto&& self, Vector auto&& v) noexcept {
        using Self = decltype(self);
        assert(self.getCol() == v.getLength());
        return std::apply([&](auto&&... ops) {
            return (std::forward<decltype(ops)>(ops) * ... * std::forward<decltype(v)>(v));
        }, std::forward<Self>(self).asTuple());
    }

    template<Matrix... Ms>
    template<ExecutePolicy P>
    void ChainedGEMM<Ms...>::assign(Matrix auto&& target) const {
        target.assert_assign(*this);
        multiply().assign(target);
    }

    template<Matrix... Ms>
    template<ExecutePolicy P>
    void ChainedGEMM<Ms...>::assign_base(Matrix auto&& target) const {
        assign<P>(std::forward<decltype(target)>(target));
    }

    template<Matrix... Ms>
    template<ExecutePolicy P>
    void ChainedGEMM<Ms...>::assign_add(Matrix auto&& target) const {
        target.assert_assign(*this);
        multiply().assign_add(target);
    }

    template<Matrix... Ms>
    template<ExecutePolicy P>
    void ChainedGEMM<Ms...>::assign_scale_add(Matrix auto&& target, Tv alpha, Tv beta) const {
        target.assert_assign(*this);
        const auto solver = makeAnalyser();
        const auto leaves = materialize();
        const size_t cut = solver.getPrice(0, NumOperands - 1);
        const auto lhs = multiply(solver, leaves, 0, cut);
        const auto rhs = multiply(solver, leaves, cut + 1, NumOperands - 1);
        (lhs * rhs).template assign_scale_add<P>(std::forward<decltype(target)>(target), alpha, beta);
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::calc(size_t row, size_t col) const -> T {
        assert(row < getRow() && "[Error]: Index out of range");
        assert(col < getCol() && "[Error]: Index out of range");
        return multiply()[row, col];
    }

    template<Matrix... Ms>
    void ChainedGEMM<Ms...>::reverse(const Matrix auto& grad) const noexcept {
        static_assert(Base::isReverseDiff());
        const auto solver = makeAnalyser();
        const auto leaves = materialize();
        reverseImpl(solver, leaves, 0, NumOperands - 1, MatrixType<Tv>(grad));
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::makeAnalyser() const -> MatrixChainAnalyser {
        return MatrixChainAnalyser(getDims());
    }

    template<Matrix... Ms>
    template<size_t I>
    constexpr decltype(auto) ChainedGEMM<Ms...>::get(this auto&& self) noexcept {
        return std::get<I>(std::forward<decltype(self)>(self).operands);
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::asTuple(this auto&& self) noexcept {
        return std::apply([](auto&&... ops) {
            return std::forward_as_tuple(std::forward<decltype(ops)>(ops)...);
        }, std::forward<decltype(self)>(self).operands);
    }

    template<Matrix... Ms>
    __host__ __device__ consteval size_t ChainedGEMM<Ms...>::getRowAtCompile() noexcept {
        return std::remove_cvref_t<std::tuple_element_t<0, std::tuple<Ms...>>>::getRowAtCompile();
    }

    template<Matrix... Ms>
    __host__ __device__ consteval size_t ChainedGEMM<Ms...>::getColAtCompile() noexcept {
        return std::remove_cvref_t<std::tuple_element_t<sizeof...(Ms) - 1, std::tuple<Ms...>>>::getColAtCompile();
    }

    template<Matrix... Ms>
    __host__ __device__ consteval int ChainedGEMM<Ms...>::getMajor() noexcept {
        return MatrixMajor::BothMajor;
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::multiply() const -> MatrixType<Tv> {
        return multiply(makeAnalyser(), materialize(), 0, NumOperands - 1);
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::multiply(const MatrixChainAnalyser& solver,
                                      const MatrixArray& leaves,
                                      size_t from,
                                      size_t to) const -> MatrixType<Tv> {
        if (from == to)
            return leaves[from];
        const size_t cut = solver.getPrice(from, to);
        return multiply(solver, leaves, from, cut) * multiply(solver, leaves, cut + 1, to);
    }

    template<Matrix... Ms>
    void ChainedGEMM<Ms...>::reverseImpl(const MatrixChainAnalyser& solver,
                                         const MatrixArray& leaves,
                                         size_t from,
                                         size_t to,
                                         const MatrixType<Tv>& grad) const noexcept {
        if (from == to) {
            reverseOp(from, grad);
            return;
        }
        const size_t cut = solver.getPrice(from, to);
        reverseImpl(solver, leaves, cut + 1, to, multiply(solver, leaves, from, cut).transpose() * grad);
        reverseImpl(solver, leaves, from, cut, grad * multiply(solver, leaves, cut + 1, to).transpose());
    }

    template<Matrix... Ms>
    template<size_t I>
    void ChainedGEMM<Ms...>::reverseOp(size_t index, const MatrixType<Tv>& grad) const noexcept {
        assert(index < NumOperands && "[Error]: Invalid operand index");
        if (index == I) {
            if constexpr (ReverseDiff<decltype(get<I>())>) {
                using Op = std::remove_cvref_t<decltype(get<I>())>;
                if constexpr (!Op::isComplex() && T::isComplex())
                    get<I>().reverse(grad.reals());
                else
                    get<I>().reverse(grad);
            }
        }
        else if constexpr (I + 1 < NumOperands)
            reverseOp<I + 1>(index, grad);
        else
            assert(false && "[Error]: Invalid operand index");
    }

    template<Matrix... Ms>
    template<size_t I>
    void ChainedGEMM<Ms...>::check() const noexcept {
        assert(get<I>().getRow() > 0 && "[Error]: Empty matrix in a chain");
        assert(get<I>().getCol() > 0 && "[Error]: Empty matrix in a chain");
        if constexpr (I + 1 < NumOperands) {
            assert(get<I>().getCol() == get<I + 1>().getRow() && "[Error]: Dimensions do not match in a chain");
            check<I + 1>();
        }
    }
    /**
     * FIXME: It's a member function because of GCC 14 ICE; Prefer a lambda when appropriate.
     */
    template<Matrix... Ms>
    template<size_t... Is>
    void ChainedGEMM<Ms...>::fillDims(Array<size_t, NumOperands + 1>& dims, std::index_sequence<Is...>) const noexcept {
        ((dims[Is + 1] = get<Is>().getCol()), ...);
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::getDims() const noexcept {
        Array<size_t, NumOperands + 1> dims{};
        dims[0] = get<0>().getRow();
        fillDims(dims, std::make_index_sequence<NumOperands>{});
        return dims;
    }

    template<Matrix... Ms>
    auto ChainedGEMM<Ms...>::materialize() const noexcept {
        return std::apply([](const auto&... ops) {
            return MatrixArray{MatrixType<Tv>(ops.values())...};
        }, operands);
    }
}

namespace Physica {
    template<Matrix... Ms>
    class Traits<ChainedGEMM<Ms...>> {
    public:
        using ScalarType = Internal::ManyScalarOpRtnTy<typename std::remove_cvref_t<Ms>::ScalarType...>::Type;
    };
}
