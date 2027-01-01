/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2027 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

namespace Physica {
    /**
     * \class ExprID is used in implementation of expression template and auto differential.
     */
    enum class ExprID : char {
        Minus,
        Add,
        Sub,
        Mul,
        Div,
        MulAdd,
        Sum,
        Reciprocal,
        Sqrt,
        Cbrt,
        Abs,
        Relu,
        Unit,
        Square,
        Ln,
        Ln1p,
        Exp,
        ExpM1,
        Pow,
        Sin,
        Cos,
        Tan,
        Sec,
        ArcSin,
        ArcCos,
        ArcTan,
        Cosh,
        Sinh,
        Tanh,
        Sech,
        ArcSinh,
        ArcTanh,
        LnCosh,
        Softmax,
        Sigmoid,
        Softplus,
    };
}
