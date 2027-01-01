/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2023-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Utils/PlainStruct.h"
#include "VectorExpr.h"

namespace Physica {
    template<ExprID ID, Vector V>
    class device_obj<UnaryVectorExpr<ID, V>> : public device_obj<RValueVector<VectorExpr<ID, V>>> {
        using host_obj = UnaryVectorExpr<ID, V>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueVector<VectorExpr<ID, V>>>;
    protected:
        using Ref = add_device_obj<V>::type;
    private:
        PlainStruct<add_device_obj_t<std::remove_reference_t<V>>> expr;
    public:
        __host__ __device__ device_obj(Ref expr_) noexcept;
        device_obj(const This&) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept { return getExpr().getLength(); }
        [[nodiscard]] __host__ __device__ constexpr auto&& getExpr(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
    };

    template<ExprID ID, Vector V>
    __host__ __device__ device_obj<UnaryVectorExpr<ID, V>>::device_obj(Ref expr_) noexcept : expr(asStruct(expr_)) {}

    template<ExprID ID, Vector V>
    __host__ __device__ constexpr auto&& device_obj<UnaryVectorExpr<ID, V>>::getExpr(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref>(self.expr.getDerived());
    }

    template<ExprID ID, class LHS, class RHS>
    class device_obj<BinaryVectorExpr<ID, LHS, RHS>> : public device_obj<RValueVector<VectorExpr<ID, LHS, RHS>>> {
        static_assert(Vector<LHS> || Vector<RHS>, "[Error]: Either type should be Vector");

        using host_obj = BinaryVectorExpr<ID, LHS, RHS>;
        using This = device_obj<host_obj>;
        using Base = device_obj<RValueVector<VectorExpr<ID, LHS, RHS>>>;
    protected:
        using LHS1 = std::remove_reference_t<LHS>;
        using RHS1 = std::remove_reference_t<RHS>;
        using LHS2 = std::conditional<Scalar<LHS>, LHS1, add_device_obj_t<LHS1>>::type;
        using RHS2 = std::conditional<Scalar<RHS>, RHS1, add_device_obj_t<RHS1>>::type;
        using Ref1 = std::conditional<Scalar<LHS>, LHS, add_device_obj_t<LHS>>::type;
        using Ref2 = std::conditional<Scalar<RHS>, RHS, add_device_obj_t<RHS>>::type;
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
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr auto&& getLHS(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ constexpr auto&& getRHS(this auto&&) noexcept;
        /* Static members */
        [[nodiscard]] __host__ __device__ constexpr static ExprID getExprID() noexcept { return ID; }
    };

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ device_obj<BinaryVectorExpr<ID, LHS, RHS>>::device_obj(Ref1 lhs_, Ref2 rhs_) noexcept : lhs(asStruct(lhs_)), rhs(asStruct(rhs_)) {
        if constexpr (Vector<LHS> && Vector<RHS>) {
            constexpr size_t Size1 = std::remove_cvref_t<LHS>::getSizeAtCompile();
            constexpr size_t Size2 = std::remove_cvref_t<RHS>::getSizeAtCompile();
            static_assert(Size1 == Size2 || Size1 == Dynamic || Size2 == Dynamic);
            assert(getLHS().getLength() == getRHS().getLength());
        }
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ constexpr size_t device_obj<BinaryVectorExpr<ID, LHS, RHS>>::getLength() const noexcept {
        if constexpr (Vector<LHS>)
            return getLHS().getLength();
        else
            return getRHS().getLength();
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ constexpr auto&& device_obj<BinaryVectorExpr<ID, LHS, RHS>>::getLHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref1>(self.lhs.getDerived());
    }

    template<ExprID ID, class LHS, class RHS>
    __host__ __device__ constexpr auto&& device_obj<BinaryVectorExpr<ID, LHS, RHS>>::getRHS(this auto&& self) noexcept {
        return propagate_rvalue_reference<decltype(self), Ref2>(self.rhs.getDerived());
    }
}

namespace Physica {
    template<ExprID ID, class Expr1, class Expr2>
    class Traits<device_obj<VectorExpr<ID, Expr1, Expr2>>> : public Traits<VectorExpr<ID, Expr1, Expr2>> {};
}

#include "VectorExprImpl/Operator/Add.cuh"
#include "VectorExprImpl/Operator/Mul.cuh"
#include "VectorExprImpl/Operator/Div.cuh"
#include "VectorExprImpl/Operator/Minus.cuh"
#include "VectorExprImpl/Operator/Reciprocal.cuh"
#include "VectorExprImpl/Operator/Sqrt.cuh"
#include "VectorExprImpl/Operator/Cbrt.cuh"
#include "VectorExprImpl/Operator/Relu.cuh"
#include "VectorExprImpl/Operator/Abs.cuh"
#include "VectorExprImpl/Operator/Unit.cuh"
#include "VectorExprImpl/Operator/Square.cuh"
#include "VectorExprImpl/Operator/Ln.cuh"
#include "VectorExprImpl/Operator/Ln1p.cuh"
#include "VectorExprImpl/Operator/Exp.cuh"
#include "VectorExprImpl/Operator/ExpM1.cuh"
#include "VectorExprImpl/Operator/Pow.cuh"
#include "VectorExprImpl/Operator/Sin.cuh"
#include "VectorExprImpl/Operator/Cos.cuh"
#include "VectorExprImpl/Operator/Tan.cuh"
#include "VectorExprImpl/Operator/Sec.cuh"
#include "VectorExprImpl/Operator/Sinh.cuh"
#include "VectorExprImpl/Operator/Cosh.cuh"
#include "VectorExprImpl/Operator/Tanh.cuh"
#include "VectorExprImpl/Operator/Sech.cuh"
#include "VectorExprImpl/Operator/ArcSin.cuh"
#include "VectorExprImpl/Operator/ArcCos.cuh"
#include "VectorExprImpl/Operator/ArcTan.cuh"
#include "VectorExprImpl/Operator/ArcSinh.cuh"
#include "VectorExprImpl/Operator/ArcTanh.cuh"
#include "VectorExprImpl/Operator/LnCosh.cuh"
#include "VectorExprImpl/Operator/Softmax.cuh"
#include "VectorExprImpl/Operator/Sigmoid.cuh"
#include "VectorExprImpl/Operator/Softplus.cuh"
