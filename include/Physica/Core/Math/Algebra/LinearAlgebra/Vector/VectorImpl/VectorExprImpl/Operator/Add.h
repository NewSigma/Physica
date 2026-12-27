/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/VectorExpr.h"

namespace Physica {
    template<Vector V, Scalar U>
    class VectorExpr<ExprID::Add, V, U>
            : public BinaryVectorExpr<ExprID::Add, V, U> {
        using This = VectorExpr<ExprID::Add, V, U>;
        using Base = BinaryVectorExpr<ExprID::Add, V, U>;
    public:
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        using Base::Base;
        VectorExpr(const VectorExpr&) = default;
        VectorExpr(VectorExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        [[nodiscard]] static CoDiff<T> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs, size_t count) noexcept;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t index) const;

        using Base::reverse;
        void reverse(const Vector auto& grad) const noexcept;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
        [[nodiscard]] __host__ __device__ consteval static bool lowerToFMA() noexcept;
    };

    template<Vector V, Scalar U>
    auto VectorExpr<ExprID::Add, V, U>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept -> CoDiff<T> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(lhs.getRHS())>)
                return fma(*lhs.getLHS(), lhs.getRHS(), rhs);
            else
                return fma(*lhs.getLHS(), *lhs.getRHS(), rhs);
        }
        else
            return *lhs + rhs;
    }

    template<Vector V, Scalar U>
    template<int Size>
    auto VectorExpr<ExprID::Add, V, U>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept -> SIMD<T, Size> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(lhs.getRHS())>)
                return fma(lhs.getLHS().template load<Size>(), SIMD<T, Size>(lhs.getRHS()), SIMD<T, Size>(rhs));
            else
                return fma(lhs.getLHS().template load<Size>(), lhs.getRHS().template load<Size>(), SIMD<T, Size>(rhs));
        }
        else
            return lhs.template load<Size>() + SIMD<T, Size>(rhs);
    }

    template<Vector V, Scalar U>
    template<int Size>
    auto VectorExpr<ExprID::Add, V, U>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs, size_t count) noexcept -> SIMD<T, Size> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(lhs.getRHS())>)
                return fma(lhs.getLHS().template load<Size>(count), SIMD<T, Size>(lhs.getRHS()), SIMD<T, Size>(rhs, count));
            else
                return fma(lhs.getLHS().template load<Size>(count), lhs.getRHS().template load<Size>(count), SIMD<T, Size>(rhs, count));
        }
        else
            return lhs.template load<Size>(count) + SIMD<T, Size>(rhs, count);
    }

    template<Vector V, Scalar U>
    auto VectorExpr<ExprID::Add, V, U>::calc(size_t index) const -> CoDiff<T> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(getLHS().getRHS())>)
                return fma(getLHS().getLHS().calc(index), getLHS().getRHS(), getRHS());
            else
                return fma(getLHS().getLHS().calc(index), getLHS().getRHS().calc(index), getRHS());
        }
        else
            return getLHS().calc(index) + getRHS();
    }

    template<Vector V, Scalar U>
    void VectorExpr<ExprID::Add, V, U>::reverse(const Vector auto& grad) const noexcept {
        static_assert(isReverseDiff());
        const auto& g = grad.values();
        if constexpr (ReverseDiff<V>)
            Base::getLHS().reverse(g);
        if constexpr (ReverseDiff<U>)
            Base::getRHS().reverse(g.sum());
    }

    template<Vector V, Scalar U>
    decltype(auto) VectorExpr<ExprID::Add, V, U>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().value();
        else
            return std::forward<Self>(self);
    }

    template<Vector V, Scalar U>
    consteval bool VectorExpr<ExprID::Add, V, U>::lowerToFMA() noexcept {
        if constexpr (instanceof_x<V, VectorExpr>) {
            using V1 = std::remove_cvref_t<V>;
            using T1 = V1::ScalarType;
            using T2 = std::remove_cvref_t<U>;
            return (V1::getExprID() == ExprID::Mul) && std::same_as<T1, T2>;
        }
        return false;
    }

    template<Vector V1, Vector V2>
    class VectorExpr<ExprID::Add, V1, V2>
            : public BinaryVectorExpr<ExprID::Add, V1, V2> {
        using This = VectorExpr<ExprID::Add, V1, V2>;
        static_assert(canonicalized<V1, V2>());
        using Base = BinaryVectorExpr<ExprID::Add, V1, V2>;
    public:
        using Base::isComplex;
        using Base::isReverseDiff;
    protected:
        using typename Base::T;
        using typename Base::Tc;
        using typename Base::Tv;
    public:
        using Base::Base;
        VectorExpr(const VectorExpr&) = default;
        VectorExpr(VectorExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        [[nodiscard]] static CoDiff<T> operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs, size_t count) noexcept;
        /* Operations */
        template<ExecutePolicy P = Sequential>
        void assign(Vector auto&& v) const;
        void assign_mkl(Vector auto& v) const noexcept;

        [[nodiscard]] CoDiff<T> calc(size_t index) const;

        void reverse(const auto& grad) const noexcept;

        [[nodiscard]] decltype(auto) values(this auto&&) noexcept;
        /* Getters */
        using Base::getLHS;
        using Base::getRHS;
        [[nodiscard]] __host__ __device__ consteval static bool lowerToFMA() noexcept;
    };

    template<Vector V1, Vector V2>
    auto VectorExpr<ExprID::Add, V1, V2>::operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept -> CoDiff<T> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(lhs.getRHS())>)
                return fma(*lhs.getLHS(), lhs.getRHS(), *rhs);
            else
                return fma(*lhs.getLHS(), *lhs.getRHS(), *rhs);
        }
        else
            return *lhs + *rhs;
    }

    template<Vector V1, Vector V2>
    template<int Size>
    auto VectorExpr<ExprID::Add, V1, V2>::operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept -> SIMD<T, Size> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(lhs.getRHS())>)
                return fma(lhs.getLHS().template load<Size>(), SIMD<T, Size>(lhs.getRHS()), rhs.template load<Size>());
            else
                return fma(lhs.getLHS().template load<Size>(), lhs.getRHS().template load<Size>(), rhs.template load<Size>());
        }
        else
            return lhs.template load<Size>() + rhs.template load<Size>();
    }

    template<Vector V1, Vector V2>
    template<int Size>
    auto VectorExpr<ExprID::Add, V1, V2>::operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs, size_t count) noexcept -> SIMD<T, Size> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(lhs.getRHS())>)
                return fma(lhs.getLHS().template load<Size>(count), SIMD<T, Size>(lhs.getRHS()), rhs.template load<Size>(count));
            else
                return fma(lhs.getLHS().template load<Size>(count), lhs.getRHS().template load<Size>(count), rhs.template load<Size>(count));
        }
        else
            return lhs.template load<Size>(count) + rhs.template load<Size>(count);
    }

    template<Vector V1, Vector V2>
    template<ExecutePolicy P>
    void VectorExpr<ExprID::Add, V1, V2>::assign(Vector auto&& v) const {
        if constexpr (std::remove_cvref_t<V1>::isFastAssign()) {
            getLHS().template assign<P>(v);
            v += getRHS();
        }
        else if constexpr (std::remove_cvref_t<V2>::isFastAssign()) {
            getRHS().template assign<P>(v);
            v += getLHS();
        }
        else {
            using V = std::remove_cvref_t<decltype(v)>;
            constexpr size_t Size = std::max(Base::getSizeAtCompile(), V::getSizeAtCompile());
            constexpr size_t Critical = 256;
            constexpr bool isCompact = std::remove_cvref_t<V1>::isCompact() && std::remove_cvref_t<V2>::isCompact() && V::isCompact();
            constexpr bool UseMKL1 = Internal::EnableLAPACK<V1, V>::value;
            constexpr bool UseMKL2 = Internal::EnableLAPACK<V2, V>::value;
            constexpr bool UseMKL3 = Size == Dynamic || Size > Critical;
            constexpr bool UseMKL = HasMKL() && isCompact && UseMKL1 && UseMKL2 && UseMKL3 && (T::Prec != Float64);
            if constexpr (UseMKL) {
                if (Base::getLength() > Critical)
                    assign_mkl(v);
                else
                    Base::template assign_base<P>(v);
            }
            else
                Base::template assign_base<P>(v);
        }
    }

    template<Vector V1, Vector V2>
    auto VectorExpr<ExprID::Add, V1, V2>::calc(size_t index) const -> CoDiff<T> {
        if constexpr (lowerToFMA()) {
            if constexpr (Scalar<decltype(getLHS().getRHS())>)
                return fma(getLHS().getLHS().calc(index), getLHS().getRHS(), getRHS().calc(index));
            else
                return fma(getLHS().getLHS().calc(index), getLHS().getRHS().calc(index), getRHS().calc(index));
        }
        else
            return getLHS().calc(index) + getRHS().calc(index);
    }

    template<Vector V1, Vector V2>
    void VectorExpr<ExprID::Add, V1, V2>::reverse(const auto& grad) const noexcept {
        static_assert(isReverseDiff());
        using U = decltype(grad);
        if constexpr (Scalar<U>) {
            if constexpr (ReverseDiff<V1>)
                Base::getLHS().reverse(grad);
            if constexpr (ReverseDiff<V2>)
                Base::getRHS().reverse(grad);
        }
        else {
            static_assert(Vector<U>);
            const auto& g = grad.values();
            assert(g.getLength() == Base::getLength());
            if constexpr (ReverseDiff<V1>)
                Base::getLHS().reverse(g);
            if constexpr (ReverseDiff<V2>)
                Base::getRHS().reverse(g);
        }
    }

    template<Vector V1, Vector V2>
    decltype(auto) VectorExpr<ExprID::Add, V1, V2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return std::forward<Self>(self).getLHS().values() + std::forward<Self>(self).getRHS().values();
        else
            return std::forward<Self>(self);
    }

    template<Vector V1, Vector V2>
    consteval bool VectorExpr<ExprID::Add, V1, V2>::lowerToFMA() noexcept {
        if constexpr (instanceof_x<V1, VectorExpr>) {
            using T1 = std::remove_cvref_t<V1>::ScalarType;
            using T2 = std::remove_cvref_t<V2>::ScalarType;
            return (std::remove_cvref_t<V1>::getExprID() == ExprID::Mul) && std::same_as<T1, T2>;
        }
        return false;
    }

    template<Vector V, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator+(V&& v, U&& x) noexcept requires(!DeviceObj<V>) {
        return VectorExpr<ExprID::Add, V&&, U&&>(std::forward<V>(v), std::forward<U>(x));
    }

    template<Scalar U, Vector V>
    [[nodiscard, gnu::always_inline]] inline auto operator+(U&& x, V&& v) noexcept requires(!DeviceObj<V>) {
        return std::forward<V>(v) + std::forward<U>(x);
    }

    template<Vector V1, Vector V2>
    [[nodiscard, gnu::always_inline]] inline auto operator+(V1&& v1, V2&& v2) noexcept requires(!DeviceObj<V1> && !DeviceObj<V2>) {
        if constexpr (!canonicalized(v1, v2))
            return std::forward<V2>(v2) + std::forward<V1>(v1);
        else
            return VectorExpr<ExprID::Add, V1&&, V2&&>(std::forward<V1>(v1), std::forward<V2>(v2));
    }
}

#ifdef PHYSICA_MKL
    #include "MKL/Add.h"
#endif
