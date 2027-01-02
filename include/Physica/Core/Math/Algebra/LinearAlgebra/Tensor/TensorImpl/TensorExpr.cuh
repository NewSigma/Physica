/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Utils/PlainStruct.h"
#include "TensorExpr.h"

namespace Physica {
    template<ExprID ID, Tensor X>
    class device_obj<UnaryTensorExpr<ID, X>> : public device_obj<RValueTensor<TensorExpr<ID, X>>> {
        using host_obj = UnaryTensorExpr<ID, X>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueTensor<TensorExpr<ID, X>>>;

        using Ref = add_device_obj_t<X>;
    public:
        using typename Base::IndexType;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<X>>> expr;
    public:
        __host__ __device__ device_obj(Ref expr_) noexcept;
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Getters */
        [[nodiscard]] __host__ __device__ auto&& getExpr(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ constexpr IndexType getShape() const noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
    };

    template<ExprID ID, Tensor X>
    __host__ __device__ device_obj<UnaryTensorExpr<ID, X>>::device_obj(Ref expr_) noexcept : expr(asStruct(expr_)) {}

    template<ExprID ID, Tensor X>
    __host__ __device__ constexpr auto device_obj<UnaryTensorExpr<ID, X>>::getShape() const noexcept -> IndexType {
        return getExpr().getShape();
    }

    template<ExprID ID, Tensor X>
    __host__ __device__ auto&& device_obj<UnaryTensorExpr<ID, X>>::getExpr(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.expr.getDerived());
    }

    template<ExprID ID, class LHS, class RHS>
    class device_obj<BinaryTensorExpr<ID, LHS, RHS>> : public device_obj<RValueTensor<TensorExpr<ID, LHS, RHS>>> {
        static_assert(Tensor<LHS> || Tensor<RHS>, "[Error]: Either type should be Tensor");

        using host_obj = BinaryTensorExpr<ID, LHS, RHS>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueTensor<TensorExpr<ID, LHS, RHS>>>;

        using LHS1 = std::remove_reference_t<LHS>;
        using RHS1 = std::remove_reference_t<RHS>;
        using LHS2 = std::conditional<Scalar<LHS>, LHS1, add_device_obj_t<LHS1>>::type;
        using RHS2 = std::conditional<Scalar<RHS>, RHS1, add_device_obj_t<RHS1>>::type;
        using Ref1 = std::conditional<Scalar<LHS>, LHS, add_device_obj_t<LHS>>::type;
        using Ref2 = std::conditional<Scalar<RHS>, RHS, add_device_obj_t<RHS>>::type;
    public:
        using typename Base::IndexType;
    private:
        PlainStruct<LHS2> lhs;
        PlainStruct<RHS2> rhs;
    public:
        __host__ __device__ device_obj(Ref1 lhs_, Ref2 rhs_) noexcept;
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Operations */
        [[nodiscard]] __host__ __device__ constexpr IndexType getShape() const noexcept;
        [[nodiscard]] __host__ __device__ auto&& getLHS(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ auto&& getRHS(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
    };

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ device_obj<BinaryTensorExpr<ID, LHS, RHS>>::device_obj(Ref1 lhs_, Ref2 rhs_) noexcept
            : lhs(asStruct(lhs_)), rhs(asStruct(rhs_)) {
        if constexpr (Tensor<LHS> && Tensor<RHS>)
            assert(getLHS().getShape() == getRHS().getShape());
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ constexpr auto device_obj<BinaryTensorExpr<ID, LHS, RHS>>::getShape() const noexcept -> IndexType {
        if constexpr (Tensor<LHS>)
            return getLHS().getShape();
        else
            return getRHS().getShape();
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ auto&& device_obj<BinaryTensorExpr<ID, LHS, RHS>>::getLHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref1>(self.lhs.getDerived());
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ auto&& device_obj<BinaryTensorExpr<ID, LHS, RHS>>::getRHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref2>(self.rhs.getDerived());
    }
}

namespace Physica {
    template<ExprID ID, class Expr1, class Expr2>
    class Traits<device_obj<TensorExpr<ID, Expr1, Expr2>>> : public Traits<TensorExpr<ID, Expr1, Expr2>> {};
}

#include "TensorExprImpl/Operator/Add.cuh"
#include "TensorExprImpl/Operator/Sub.h"
#include "TensorExprImpl/Operator/Mul.cuh"
#include "TensorExprImpl/Operator/Div.cuh"
#include "TensorExprImpl/Operator/Minus.cuh"
#include "TensorExprImpl/Operator/Reciprocal.cuh"
#include "TensorExprImpl/Operator/Sqrt.cuh"
#include "TensorExprImpl/Operator/Cbrt.cuh"
#include "TensorExprImpl/Operator/Relu.cuh"
#include "TensorExprImpl/Operator/Abs.cuh"
#include "TensorExprImpl/Operator/Unit.cuh"
#include "TensorExprImpl/Operator/Square.cuh"
#include "TensorExprImpl/Operator/Ln.cuh"
#include "TensorExprImpl/Operator/Ln1p.cuh"
#include "TensorExprImpl/Operator/Exp.cuh"
#include "TensorExprImpl/Operator/ExpM1.cuh"
#include "TensorExprImpl/Operator/Pow.cuh"
#include "TensorExprImpl/Operator/Sin.cuh"
#include "TensorExprImpl/Operator/Cos.cuh"
#include "TensorExprImpl/Operator/Tan.cuh"
#include "TensorExprImpl/Operator/Sec.cuh"
#include "TensorExprImpl/Operator/Sinh.cuh"
#include "TensorExprImpl/Operator/Cosh.cuh"
#include "TensorExprImpl/Operator/Tanh.cuh"
#include "TensorExprImpl/Operator/Sech.cuh"
#include "TensorExprImpl/Operator/ArcSin.cuh"
#include "TensorExprImpl/Operator/ArcCos.cuh"
#include "TensorExprImpl/Operator/ArcTan.cuh"
#include "TensorExprImpl/Operator/ArcSinh.cuh"
#include "TensorExprImpl/Operator/ArcTanh.cuh"
#include "TensorExprImpl/Operator/LnCosh.cuh"
#include "TensorExprImpl/Operator/Sigmoid.cuh"
#include "TensorExprImpl/Operator/Softplus.cuh"
