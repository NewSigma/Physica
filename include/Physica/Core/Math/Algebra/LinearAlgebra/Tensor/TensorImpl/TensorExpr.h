/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/ExprID.h"
#include "Physica/Core/Math/Algebra/LinearAlgebra/ExprTraits.h"
#include "RValueTensor.h"

namespace Physica {
    template<ExprID ID, Tensor X>
    class UnaryTensorExpr : public RValueTensor<TensorExpr<ID, X>> {
        using This = UnaryTensorExpr<ID, X>;
        using Base = RValueTensor<TensorExpr<ID, X>>;
    public:
        using Base::isReverseDiff;
        using typename Base::IndexType;
    private:
        decay_rvalue_t<X> expr;
    public:
        explicit UnaryTensorExpr(X expr_) noexcept : expr(std::forward<X>(expr_)) {}
        UnaryTensorExpr(const This&) = default;
        UnaryTensorExpr(This&&) noexcept = default;
        ~UnaryTensorExpr() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Getters */
        [[nodiscard]] constexpr auto&& getExpr(this auto&&) noexcept;
        [[nodiscard]] constexpr decltype(auto) getShape() const noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
        [[nodiscard]] __host__ __device__ consteval static bool isStaticShape() noexcept;
        [[nodiscard]] __host__ __device__ consteval static IndexType getShapeAtCompile() noexcept;
    };

    template<ExprID ID, Tensor X>
    constexpr decltype(auto) UnaryTensorExpr<ID, X>::getShape() const noexcept {
        return getExpr().getShape();
    }

    template<ExprID ID, Tensor X>
    constexpr auto&& UnaryTensorExpr<ID, X>::getExpr(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), X>(self.expr);
    }

    template<ExprID ID, Tensor X>
    __host__ __device__ consteval bool UnaryTensorExpr<ID, X>::isStaticShape() noexcept {
        return std::remove_cvref_t<X>::isStaticShape();
    }

    template<ExprID ID, Tensor X>
    __host__ __device__ consteval auto UnaryTensorExpr<ID, X>::getShapeAtCompile() noexcept -> IndexType {
        return std::remove_cvref_t<X>::getShapeAtCompile();
    }

    template<ExprID ID, class LHS, class RHS>
    class BinaryTensorExpr : public RValueTensor<TensorExpr<ID, LHS, RHS>> {
        static_assert(Tensor<LHS> || Tensor<RHS>, "[Error]: Either type should be Tensor");

        using This = BinaryTensorExpr<ID, LHS, RHS>;
        using Base = RValueTensor<TensorExpr<ID, LHS, RHS>>;
    public:
        using Base::isReverseDiff;
    private:
        decay_rvalue_t<LHS> lhs;
        decay_rvalue_t<RHS> rhs;
    public:
        BinaryTensorExpr(LHS&& lhs_, RHS&& rhs_) noexcept;
        BinaryTensorExpr(const This&) = default;
        BinaryTensorExpr(This&&) noexcept = default;
        ~BinaryTensorExpr() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] constexpr decltype(auto) getShape() const noexcept;
        [[nodiscard]] auto&& getLHS(this auto&&) noexcept;
        [[nodiscard]] auto&& getRHS(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
        [[nodiscard]] __host__ __device__ consteval static bool isStaticShape() noexcept;
        [[nodiscard]] __host__ __device__ consteval static auto getShapeAtCompile() noexcept -> typename BinaryTensorExpr<ID, LHS, RHS>::IndexType;
    };

    template<ExprID ID, class LHS, class RHS>
    BinaryTensorExpr<ID, LHS, RHS>::BinaryTensorExpr(LHS&& lhs_, RHS&& rhs_) noexcept : lhs(std::forward<LHS>(lhs_)), rhs(std::forward<RHS>(rhs_)) {
        if constexpr (Tensor<LHS> && Tensor<RHS>)
            assert(lhs.getShape() == rhs.getShape());
    }

    template<ExprID ID, class LHS, class RHS>
    constexpr decltype(auto) BinaryTensorExpr<ID, LHS, RHS>::getShape() const noexcept {
        if constexpr (Tensor<LHS>)
            return getLHS().getShape();
        else
            return getRHS().getShape();
    }

    template<ExprID ID, class LHS, class RHS>
    auto&& BinaryTensorExpr<ID, LHS, RHS>::getLHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), LHS>(self.lhs);
    }

    template<ExprID ID, class LHS, class RHS>
    auto&& BinaryTensorExpr<ID, LHS, RHS>::getRHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), RHS>(self.rhs);
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ consteval bool BinaryTensorExpr<ID, LHS, RHS>::isStaticShape() noexcept {
        if constexpr (Tensor<LHS>)
            return std::remove_cvref_t<LHS>::isStaticShape();
        else
            return std::remove_cvref_t<RHS>::isStaticShape();
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ consteval auto BinaryTensorExpr<ID, LHS, RHS>::getShapeAtCompile() noexcept -> typename BinaryTensorExpr<ID, LHS, RHS>::IndexType {
        if constexpr (Tensor<LHS>)
            return std::remove_cvref_t<LHS>::getShapeAtCompile();
        else
            return std::remove_cvref_t<RHS>::getShapeAtCompile();
    }
}

namespace Physica {
    template<ExprID ID, Tensor LHS, Tensor RHS>
    class Traits<TensorExpr<ID, LHS, RHS>> {
        constexpr static int NDim1 = Traits<LHS>::NDim;
        constexpr static int NDim2 = Traits<RHS>::NDim;

        using T1 = std::remove_cvref_t<LHS>::ScalarType;
        using T2 = std::remove_cvref_t<RHS>::ScalarType;
        using T = Internal::BinaryScalarOpRtnTy<T1, T2>::Type;
        static_assert(NDim1 == Dynamic || NDim2 == Dynamic || (NDim1 == NDim2), "[Error]: Tensor dimensions do not match");
    public:
        using ScalarType = Internal::UnaryScalarOpRtnTy<ID, T>::Type;
        constexpr static int NDim = NDim1 > NDim2 ? NDim1 : NDim2;
    };

    template<ExprID ID, Tensor LHS, Scalar RHS>
    class Traits<TensorExpr<ID, LHS, RHS>> {
    public:
        using ScalarType = Internal::BinaryScalarOpRtnTy<typename std::remove_cvref_t<LHS>::ScalarType, std::remove_cvref_t<RHS>>::Type;
        constexpr static int NDim = Traits<LHS>::NDim;
    };

    template<ExprID ID, Scalar LHS, Tensor RHS>
    class Traits<TensorExpr<ID, LHS, RHS>> : public Traits<TensorExpr<ID, RHS, LHS>> {};
}

#include "TensorExprImpl/Operator/Add.h"
#include "TensorExprImpl/Operator/Sub.h"
#include "TensorExprImpl/Operator/Mul.h"
#include "TensorExprImpl/Operator/Div.h"
#include "TensorExprImpl/Operator/Minus.h"
#include "TensorExprImpl/Operator/Reciprocal.h"
#include "TensorExprImpl/Operator/Sqrt.h"
#include "TensorExprImpl/Operator/Cbrt.h"
#include "TensorExprImpl/Operator/Relu.h"
#include "TensorExprImpl/Operator/Abs.h"
#include "TensorExprImpl/Operator/Unit.h"
#include "TensorExprImpl/Operator/Square.h"
#include "TensorExprImpl/Operator/Ln.h"
#include "TensorExprImpl/Operator/Ln1p.h"
#include "TensorExprImpl/Operator/Exp.h"
#include "TensorExprImpl/Operator/ExpM1.h"
#include "TensorExprImpl/Operator/Pow.h"
#include "TensorExprImpl/Operator/Sin.h"
#include "TensorExprImpl/Operator/Cos.h"
#include "TensorExprImpl/Operator/Tan.h"
#include "TensorExprImpl/Operator/Sec.h"
#include "TensorExprImpl/Operator/Sinh.h"
#include "TensorExprImpl/Operator/Cosh.h"
#include "TensorExprImpl/Operator/Tanh.h"
#include "TensorExprImpl/Operator/Sech.h"
#include "TensorExprImpl/Operator/ArcSin.h"
#include "TensorExprImpl/Operator/ArcCos.h"
#include "TensorExprImpl/Operator/ArcTan.h"
#include "TensorExprImpl/Operator/ArcSinh.h"
#include "TensorExprImpl/Operator/ArcTanh.h"
#include "TensorExprImpl/Operator/LnCosh.h"
#include "TensorExprImpl/Operator/Sigmoid.h"
#include "TensorExprImpl/Operator/Softplus.h"
