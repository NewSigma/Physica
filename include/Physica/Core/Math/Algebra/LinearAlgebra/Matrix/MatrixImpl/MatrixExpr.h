/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/ExprID.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/ExprTraits.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/Matrix/MatrixImpl/RValueMatrix.h"

namespace Physica {
    template<ExprID ID, Matrix M>
    class UnaryMatrixExpr : public RValueMatrix<MatrixExpr<ID, M>> {
        using Derived = MatrixExpr<ID, M>;
        using This = UnaryMatrixExpr<ID, M>;
        using Base = RValueMatrix<Derived>;
    public:
        using Base::isReverseDiff;
    private:
        decay_rvalue_t<M> expr;
    public:
        UnaryMatrixExpr(M expr_) noexcept : expr(std::forward<M>(expr_)) {}
        UnaryMatrixExpr(const This&) = default;
        UnaryMatrixExpr(This&&) noexcept requires(isReverseDiff()) = default;
        ~UnaryMatrixExpr() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] decltype(auto) transpose(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) hermite(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getRow() const noexcept { return getExpr().getRow(); }
        [[nodiscard]] constexpr size_t getCol() const noexcept { return getExpr().getCol(); }
        [[nodiscard]] constexpr size_t getOrder() const noexcept { return getExpr().getOrder(); }
        [[nodiscard]] constexpr auto&& getExpr(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept { return std::remove_cvref_t<M>::getRowAtCompile(); }
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept { return std::remove_cvref_t<M>::getColAtCompile(); }
        [[nodiscard]] __host__ __device__ consteval static bool isStaticSquare() noexcept { return std::remove_cvref_t<M>::isStaticSquare(); }
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept;
    };

    template<ExprID ID, Matrix M>
    decltype(auto) UnaryMatrixExpr<ID, M>::transpose(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (std::remove_cvref_t<M>::isStaticSymm())
            return std::forward<Self>(self);
        else {
            using X = Base; // FIXME: clang 22 rejects valid
            [[maybe_unused]] auto x = sizeof(X);
            return std::forward<Self>(self).X::transpose();
        }
    }

    template<ExprID ID, Matrix M>
    decltype(auto) UnaryMatrixExpr<ID, M>::hermite(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (std::remove_cvref_t<M>::isStaticHermite())
            return std::forward<Self>(self);
        else {
            using X = Base; // FIXME: clang 22 rejects valid
            [[maybe_unused]] auto x = sizeof(X);
            return std::forward<Self>(self).X::hermite();
        }
    }

    template<ExprID ID, Matrix M>
    constexpr auto&& UnaryMatrixExpr<ID, M>::getExpr(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), M>(self.expr);
    }

    template<ExprID ID, Matrix M>
    __host__ __device__ consteval int UnaryMatrixExpr<ID, M>::getMajor() noexcept {
        return std::remove_cvref_t<M>::getMajor();
    }

    template<ExprID ID, class LHS, class RHS>
    class BinaryMatrixExpr : public RValueMatrix<MatrixExpr<ID, LHS, RHS>> {
        static_assert(Matrix<LHS> || Matrix<RHS>, "[Error]: Either types should be Matrix");

        using Derived = MatrixExpr<ID, LHS, RHS>;
        using This = BinaryMatrixExpr<ID, LHS, RHS>;
        using Base = RValueMatrix<Derived>;
        constexpr static bool Boardcast = RowVector<LHS> || RowVector<RHS>;
    public:
        using Base::isReverseDiff;
        using Base::getRowAtCompile;
    private:
        decay_rvalue_t<LHS> lhs;
        decay_rvalue_t<RHS> rhs;
    public:
        BinaryMatrixExpr(LHS lhs_, RHS rhs_) noexcept;
        BinaryMatrixExpr(const This&) = default;
        BinaryMatrixExpr(This&&) noexcept requires(isReverseDiff()) = default;
        ~BinaryMatrixExpr() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;

        using Base::operator*;
        [[nodiscard]] auto operator*(this auto&&, Vector auto&& v) noexcept;
        /* Operations */
        [[nodiscard]] decltype(auto) transpose(this auto&&) noexcept;
        [[nodiscard]] decltype(auto) hermite(this auto&&) noexcept;
        /* Getters */
        [[nodiscard]] constexpr size_t getRow() const noexcept;
        [[nodiscard]] constexpr size_t getCol() const noexcept;
        [[nodiscard]] constexpr size_t getOrder() const noexcept;
        [[nodiscard]] constexpr auto&& getLHS(this auto&&) noexcept;
        [[nodiscard]] constexpr auto&& getRHS(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
        [[nodiscard]] consteval static bool isStaticSymm() noexcept;
        [[nodiscard]] consteval static bool isStaticHermite() noexcept;
        [[nodiscard]] consteval static bool isStaticSquare() noexcept;
        [[nodiscard]] __host__ __device__ consteval static bool isFastAssign() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getRowAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static size_t getColAtCompile() noexcept;
        [[nodiscard]] __host__ __device__ consteval static int getMajor() noexcept;
    };

    template<ExprID ID, class LHS, class RHS>
    BinaryMatrixExpr<ID, LHS, RHS>::BinaryMatrixExpr(LHS lhs_, RHS rhs_) noexcept : lhs(std::forward<LHS>(lhs_)), rhs(std::forward<RHS>(rhs_)) {
        if constexpr (Boardcast) {
            if constexpr (Matrix<LHS> && Matrix<RHS>)
                assert(getLHS().getCol() == getRHS().getCol());
        }
        else {
            if constexpr (Matrix<LHS> && Matrix<RHS>) {
                assert(getLHS().getRow() == getRHS().getRow());
                assert(getLHS().getCol() == getRHS().getCol());
            }
            else if constexpr (Vector<LHS>)
                assert(getLHS().getLength() == getRHS().getRow());
            else if constexpr (Vector<RHS>)
                assert(getLHS().getRow() == getRHS().getLength());
        }
    }

    template<ExprID ID, class LHS, class RHS>
    auto BinaryMatrixExpr<ID, LHS, RHS>::operator*(this auto&& self, Vector auto&& v) noexcept {
        using V = decltype(v);
        if constexpr (ID == ExprID::Mul && Scalar<RHS>)
            return self.getLHS() * (self.getRHS() * std::forward<V>(v));
        else {
            using Self = decltype(self);
            return GEMV<Self, V>(std::forward<Self>(self), std::forward<V>(v));
        }
    }

    template<ExprID ID, class LHS, class RHS>
    decltype(auto) BinaryMatrixExpr<ID, LHS, RHS>::transpose(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isStaticSymm())
            return std::forward<Self>(self);
        else {
            using X = Base; // FIXME: clang 22 rejects valid
            [[maybe_unused]] auto x = sizeof(X);
            return std::forward<Self>(self).X::transpose();
        }
    }

    template<ExprID ID, class LHS, class RHS>
    decltype(auto) BinaryMatrixExpr<ID, LHS, RHS>::hermite(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (isStaticHermite())
            return std::forward<Self>(self);
        else {
            using X = Base; // FIXME: clang 22 rejects valid
            [[maybe_unused]] auto x = sizeof(X);
            return std::forward<Self>(self).X::hermite();
        }
    }

    template<ExprID ID, class LHS, class RHS>
    constexpr size_t BinaryMatrixExpr<ID, LHS, RHS>::getRow() const noexcept {
        if constexpr (RowVector<LHS>) {
            if constexpr (Scalar<RHS>)
                return getLHS().getRow();
            else if constexpr (Vector<RHS>)
                return getRHS().getLength();
            else
                return getRHS().getRow();
        }
        else if constexpr (RowVector<RHS>) {
            if constexpr (Scalar<LHS>)
                return getRHS().getRow();
            else if constexpr (Vector<LHS>)
                return getLHS().getLength();
            else
                return getLHS().getRow();
        }
        else {
            if constexpr (Matrix<LHS>)
                return getLHS().getRow();
            else
                return getRHS().getRow();
        }
    }

    template<ExprID ID, class LHS, class RHS>
    constexpr size_t BinaryMatrixExpr<ID, LHS, RHS>::getCol() const noexcept {
        if constexpr (Matrix<LHS>)
            return getLHS().getCol();
        else
            return getRHS().getCol();
    }

    template<ExprID ID, class LHS, class RHS>
    constexpr size_t BinaryMatrixExpr<ID, LHS, RHS>::getOrder() const noexcept {
        if constexpr (Boardcast) {
            if constexpr (RowVector<LHS>)
                return getLHS().getCol();
            else
                return getRHS().getCol();
        }
        else {
            if constexpr (Matrix<LHS>)
                return getLHS().getOrder();
            else
                return getRHS().getOrder();
        }
    }

    template<ExprID ID, class LHS, class RHS>
    constexpr auto&& BinaryMatrixExpr<ID, LHS, RHS>::getLHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), LHS>(self.lhs);
    }

    template<ExprID ID, class LHS, class RHS>
    constexpr auto&& BinaryMatrixExpr<ID, LHS, RHS>::getRHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), RHS>(self.rhs);
    }

    template<ExprID ID, class LHS, class RHS>
    consteval bool BinaryMatrixExpr<ID, LHS, RHS>::isStaticSymm() noexcept {
        using LHS1 = std::remove_cvref_t<LHS>;
        using RHS1 = std::remove_cvref_t<RHS>;
        if constexpr (Matrix<LHS> && Matrix<RHS>)
            return LHS1::isStaticSymm() && RHS1::isStaticSymm();
        else if constexpr (Vector<LHS> || Vector<RHS>)
            return false;
        else if constexpr (Scalar<LHS>)
            return RHS1::isStaticSymm();
        else {
            static_assert(Scalar<RHS>, "[Error]: Unexpected type");
            return LHS1::isStaticSymm();
        }
    }

    template<ExprID ID, class LHS, class RHS>
    consteval bool BinaryMatrixExpr<ID, LHS, RHS>::isStaticHermite() noexcept {
        using LHS1 = std::remove_cvref_t<LHS>;
        using RHS1 = std::remove_cvref_t<RHS>;
        if constexpr (Matrix<LHS> && Matrix<RHS>)
            return LHS1::isStaticHermite() && RHS1::isStaticHermite();
        else if constexpr (Vector<LHS> || Vector<RHS>)
            return false;
        else if constexpr (Scalar<LHS>)
            return RHS1::isStaticHermite() && !LHS1::isComplex();
        else {
            static_assert(Scalar<RHS>, "[Error]: Unexpected type");
            return LHS1::isStaticHermite() && !RHS1::isComplex();
        }
    }

    template<ExprID ID, class LHS, class RHS>
    consteval bool BinaryMatrixExpr<ID, LHS, RHS>::isStaticSquare() noexcept {
        using LHS1 = std::remove_cvref_t<LHS>;
        using RHS1 = std::remove_cvref_t<RHS>;
        if constexpr (Scalar<LHS> || Vector<LHS>)
            return RHS1::isStaticSquare();
        else if constexpr (Scalar<RHS> || Vector<RHS>)
            return LHS1::isStaticSquare();
        else
            return LHS1::isStaticSquare() || RHS1::isStaticSquare();
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ consteval bool BinaryMatrixExpr<ID, LHS, RHS>::isFastAssign() noexcept {
        if constexpr (Scalar<LHS>)
            return std::remove_cvref_t<RHS>::isFastAssign();
        if constexpr (Scalar<RHS>)
            return std::remove_cvref_t<LHS>::isFastAssign();
        else
            return false;
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ consteval size_t BinaryMatrixExpr<ID, LHS, RHS>::getRowAtCompile() noexcept {
        if constexpr (RowVector<LHS>) {
            if constexpr (Scalar<RHS>)
                return std::remove_cvref_t<LHS>::getRowAtCompile();
            else if constexpr (Vector<RHS>)
                return std::remove_cvref_t<RHS>::getSizeAtCompile();
            else
                return std::remove_cvref_t<RHS>::getRowAtCompile();
        }
        else if constexpr (RowVector<RHS>) {
            if constexpr (Scalar<LHS>)
                return std::remove_cvref_t<RHS>::getRowAtCompile();
            else if constexpr (Vector<LHS>)
                return std::remove_cvref_t<LHS>::getSizeAtCompile();
            else
                return std::remove_cvref_t<LHS>::getRowAtCompile();
        }
        else {
            if constexpr (Scalar<LHS> || Vector<LHS>)
                return std::remove_cvref_t<RHS>::getRowAtCompile();
            else if constexpr (Scalar<RHS> || Vector<RHS>)
                return std::remove_cvref_t<LHS>::getRowAtCompile();
            else
                return std::max(std::remove_cvref_t<LHS>::getRowAtCompile(), std::remove_cvref_t<RHS>::getRowAtCompile());
        }
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ consteval size_t BinaryMatrixExpr<ID, LHS, RHS>::getColAtCompile() noexcept {
        using LHS1 = std::remove_cvref_t<LHS>;
        using RHS1 = std::remove_cvref_t<RHS>;
        if constexpr (Scalar<LHS> || Vector<LHS>)
            return RHS1::getColAtCompile();
        else if constexpr (Scalar<RHS> || Vector<RHS>)
            return LHS1::getColAtCompile();
        else
            return std::max(LHS1::getColAtCompile(), RHS1::getColAtCompile());
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ consteval int BinaryMatrixExpr<ID, LHS, RHS>::getMajor() noexcept {
        if constexpr (Scalar<LHS> || Vector<LHS>)
            return std::remove_cvref_t<RHS>::getMajor();
        else if constexpr (Scalar<RHS> || Vector<RHS>)
            return std::remove_cvref_t<LHS>::getMajor();
        else {
            constexpr static bool SameMajor = MatrixMajor::isSameMajor<LHS, RHS>();
            return SameMajor ? std::remove_cvref_t<LHS>::getMajor() : MatrixMajor::BothMajor;
        }
    }
}

namespace Physica {
    template<ExprID ID_, Matrix LHS_, Matrix RHS_>
    class Traits<MatrixExpr<ID_, LHS_, RHS_>> {
    public:
        constexpr static ExprID ID = ID_;
        using LHS = LHS_;
        using RHS = RHS_;
    private:
        using LHS1 = std::remove_cvref_t<LHS>;
        using RHS1 = std::remove_cvref_t<RHS>;
        using T1 = LHS1::ScalarType;
        using T2 = RHS1::ScalarType;
        using T = Internal::BinaryScalarOpRtnTy<T1, T2>::Type;
    public:
        using ScalarType = Internal::UnaryScalarOpRtnTy<ID, T>::Type;
    };

    template<ExprID ID, Matrix LHS_, Vector RHS_>
    class Traits<MatrixExpr<ID, LHS_, RHS_>> {
    public:
        using LHS = LHS_;
        using RHS = RHS_;
    private:
        using LHS1 = std::remove_cvref_t<LHS>;
        using RHS1 = std::remove_cvref_t<RHS>;
    public:
        using ScalarType = Internal::BinaryScalarOpRtnTy<typename LHS1::ScalarType, typename RHS1::ScalarType>::Type;
    };

    template<ExprID ID, Vector LHS, Matrix RHS>
    class Traits<MatrixExpr<ID, LHS, RHS>> : public Traits<MatrixExpr<ID, RHS, LHS>> {};

    template<ExprID ID, Matrix LHS_, Scalar RHS_>
    class Traits<MatrixExpr<ID, LHS_, RHS_>> {
    public:
        using LHS = LHS_;
        using RHS = RHS_;
    private:
        using LHS1 = std::remove_cvref_t<LHS>;
        using RHS1 = std::remove_cvref_t<RHS>;
    public:
        using ScalarType = Internal::BinaryScalarOpRtnTy<typename LHS1::ScalarType, RHS1>::Type;
    };

    template<ExprID ID, Scalar LHS, Matrix RHS>
    class Traits<MatrixExpr<ID, LHS, RHS>> : public Traits<MatrixExpr<ID, RHS, LHS>> {};
}

#include "MatrixExprImpl/Operator/Minus.h"
#include "MatrixExprImpl/Operator/Add.h"
#include "MatrixExprImpl/Operator/Sub.h"
#include "MatrixExprImpl/Operator/Mul.h"
#include "MatrixExprImpl/Operator/Div.h"
#include "MatrixExprImpl/Operator/Reciprocal.h"
#include "MatrixExprImpl/Operator/Sqrt.h"
#include "MatrixExprImpl/Operator/Cbrt.h"
#include "MatrixExprImpl/Operator/Relu.h"
#include "MatrixExprImpl/Operator/Abs.h"
#include "MatrixExprImpl/Operator/Unit.h"
#include "MatrixExprImpl/Operator/Square.h"
#include "MatrixExprImpl/Operator/Ln.h"
#include "MatrixExprImpl/Operator/Ln1p.h"
#include "MatrixExprImpl/Operator/Exp.h"
#include "MatrixExprImpl/Operator/ExpM1.h"
#include "MatrixExprImpl/Operator/Pow.h"
#include "MatrixExprImpl/Operator/Sin.h"
#include "MatrixExprImpl/Operator/Cos.h"
#include "MatrixExprImpl/Operator/Tan.h"
#include "MatrixExprImpl/Operator/Sinh.h"
#include "MatrixExprImpl/Operator/Cosh.h"
#include "MatrixExprImpl/Operator/Tanh.h"
#include "MatrixExprImpl/Operator/Sech.h"
#include "MatrixExprImpl/Operator/ArcSin.h"
#include "MatrixExprImpl/Operator/ArcCos.h"
#include "MatrixExprImpl/Operator/ArcTan.h"
#include "MatrixExprImpl/Operator/ArcSinh.h"
#include "MatrixExprImpl/Operator/ArcTanh.h"
#include "MatrixExprImpl/Operator/LnCosh.h"
#include "MatrixExprImpl/Operator/Sigmoid.h"
#include "MatrixExprImpl/Operator/Softplus.h"

#include "MatrixExprImpl/Operator/MatrixProduct/GEMV.h"
