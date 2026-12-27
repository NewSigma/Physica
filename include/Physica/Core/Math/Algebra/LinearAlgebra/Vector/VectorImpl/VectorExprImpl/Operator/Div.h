/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Math/Algebra/LinearAlgebra/Vector/VectorImpl/VectorExpr.h"

namespace Physica {
    template<class U, class V>
    class VectorExpr<ExprID::Div, U, V>
            : public BinaryVectorExpr<ExprID::Div, U, V> {
        using This = VectorExpr<ExprID::Div, U, V>;
        static_assert(Scalar<U> || Scalar<V>, "[Error]: Either type should be Scalar");

        using Base = BinaryVectorExpr<ExprID::Div, U, V>;
    protected:
        using typename Base::T;
        using typename Base::Tv;
    public:
        VectorExpr(U lhs, V rhs);
        VectorExpr(const VectorExpr&) = default;
        VectorExpr(VectorExpr&&) noexcept = default;
        /* Operators */
        This& operator=(const This&) = delete;
        This& operator=(This&&) noexcept = delete;
        [[nodiscard]] static CoDiff<T> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept;
        [[nodiscard]] static CoDiff<T> operator()(const Scalar auto& lhs, std::random_access_iterator auto rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs, size_t count) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(const Scalar auto& lhs, std::random_access_iterator auto rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(const Scalar auto& lhs, std::random_access_iterator auto rhs, size_t count) noexcept;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t s) const;

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
    };

    template<class U, class V>
    VectorExpr<ExprID::Div, U, V>::VectorExpr(U lhs, V rhs) : Base(std::forward<U>(lhs), std::forward<V>(rhs)) {
        if constexpr (Vector<U>)
            assert(!Base::getRHS().isSubNormal() && "[Error]: Division overflow");
    }

    template<class U, class V>
    auto VectorExpr<ExprID::Div, U, V>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept -> CoDiff<T> {
        return *lhs / rhs;
    }

    template<class U, class V>
    auto VectorExpr<ExprID::Div, U, V>::operator()(const Scalar auto& lhs, std::random_access_iterator auto rhs) noexcept -> CoDiff<T> {
        assert(!(*rhs).isSubNormal() && "[Error]: Division overflow");
        return lhs / (*rhs);
    }

    template<class U, class V>
    template<int Size>
    auto VectorExpr<ExprID::Div, U, V>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs) noexcept -> SIMD<T, Size> {
        return lhs.template load<Size>() / SIMD<T, Size>(rhs);
    }

    template<class U, class V>
    template<int Size>
    auto VectorExpr<ExprID::Div, U, V>::operator()(std::random_access_iterator auto lhs, const Scalar auto& rhs, size_t count) noexcept -> SIMD<T, Size> {
        return lhs.template load<Size>(count) / SIMD<T, Size>(rhs);
    }

    template<class U, class V>
    template<int Size>
    auto VectorExpr<ExprID::Div, U, V>::operator()(const Scalar auto& lhs, std::random_access_iterator auto rhs) noexcept -> SIMD<T, Size> {
        auto div = rhs.template load<Size>();
        assert(!div.isSubNormal().horizontal_or() && "[Error]: Division overflow");
        return SIMD<T, Size>(lhs) / div;
    }

    template<class U, class V>
    template<int Size>
    auto VectorExpr<ExprID::Div, U, V>::operator()(const Scalar auto& lhs, std::random_access_iterator auto rhs, size_t count) noexcept -> SIMD<T, Size> {
        auto div = rhs.template load<Size>(count);
        for (size_t i = 0; i < count; ++i)
            assert(!div[i].isSubNormal() && "[Error]: Division overflow");
        return (SIMD<T, Size>(lhs) / div).cutoff(count);
    }

    template<class U, class V>
    auto VectorExpr<ExprID::Div, U, V>::calc(size_t s) const -> CoDiff<T> {
        if constexpr (Vector<U>)
            return Base::getLHS().calc(s) / Base::getRHS();
        else
            return Base::getLHS() / Base::getRHS().calc(s);
    }

    template<class U, class V>
    decltype(auto) VectorExpr<ExprID::Div, U, V>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable()) {
            if constexpr (Vector<U>)
                return std::forward<Self>(self).getLHS().values() / std::forward<Self>(self).getRHS().value();
            else
                return std::forward<Self>(self).getLHS().value() / std::forward<Self>(self).getRHS().values();
        }
        else
            return std::forward<Self>(self);
    }

    template<Vector V1, Vector V2>
    class VectorExpr<ExprID::Div, V1, V2>
            : public BinaryVectorExpr<ExprID::Div, V1, V2> {
        using This = VectorExpr<ExprID::Div, V1, V2>;
        using Base = BinaryVectorExpr<ExprID::Div, V1, V2>;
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
        [[nodiscard]] static CoDiff<T> operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept;
        template<int Size>
        [[nodiscard]] static SIMD<T, Size> operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs, size_t count) noexcept;
        /* Operations */
        [[nodiscard]] CoDiff<T> calc(size_t s) const;

        [[nodiscard]] decltype(auto) values(this auto&& self) noexcept;
    };

    template<Vector V1, Vector V2>
    auto VectorExpr<ExprID::Div, V1, V2>::operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept -> CoDiff<T> {
        assert(!(*rhs).isSubNormal() && "[Error]: Division overflow");
        return *lhs / *rhs;
    }

    template<Vector V1, Vector V2>
    template<int Size>
    auto VectorExpr<ExprID::Div, V1, V2>::operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs) noexcept -> SIMD<T, Size> {
        auto div = rhs.template load<Size>();
        assert(!div.value().isSubNormal().horizontal_or() && "[Error]: Division overflow");
        return lhs.template load<Size>() / div;
    }

    template<Vector V1, Vector V2>
    template<int Size>
    auto VectorExpr<ExprID::Div, V1, V2>::operator()(std::random_access_iterator auto lhs, std::random_access_iterator auto rhs, size_t count) noexcept -> SIMD<T, Size> {
        const auto pack1 = lhs.template load<Size>(count);
        const auto pack2 = rhs.template load<Size>(count);
        for (size_t i = 0; i < count; ++i)
            assert(!pack2[i].isSubNormal() && "[Error]: Division overflow");
        return (pack1 / pack2).cutoff(count);
    }

    template<Vector V1, Vector V2>
    auto VectorExpr<ExprID::Div, V1, V2>::calc(size_t s) const -> CoDiff<T> {
        assert(!Base::getRHS().calc(s).isSubNormal() && "[Error]: Division overflow");
        return Base::getLHS().calc(s) / Base::getRHS().calc(s);
    }

    template<Vector V1, Vector V2>
    decltype(auto) VectorExpr<ExprID::Div, V1, V2>::values(this auto&& self) noexcept {
        using Self = decltype(self);
        if constexpr (Base::isDiffable())
            return divide(std::forward<Self>(self).getLHS().values(), std::forward<Self>(self).getRHS().value());
        else
            return std::forward<Self>(self);
    }

    template<Vector V, Scalar U>
    [[nodiscard, gnu::always_inline]] inline auto operator/(V&& v, U&& x) noexcept requires(!DeviceObj<V>) {
        return VectorExpr<ExprID::Div, V&&, U&&>(std::forward<V>(v), std::forward<U>(x));
    }

    template<Scalar U, Vector V>
    [[nodiscard, gnu::always_inline]] inline auto divide(U&& x, V&& v) noexcept requires(!DeviceObj<V>) {
        return VectorExpr<ExprID::Div, U&&, V&&>(std::forward<U>(x), std::forward<V>(v));
    }

    template<Vector V1, Vector V2>
    [[nodiscard, gnu::always_inline]] inline auto divide(V1&& v1, V2&& v2) noexcept requires(!DeviceObj<V1> && !DeviceObj<V2>) {
        return VectorExpr<ExprID::Div, V1&&, V2&&>(std::forward<V1>(v1), std::forward<V2>(v2));
    }
}
