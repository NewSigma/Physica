/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2024-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "Physica/Core/Scalar/Diff.h"

namespace Physica {
    template<Packet T>
    [[nodiscard]] CoDiff<T> fma(T&& a, T&& b, T&& c) noexcept requires(ReverseDiff<T>) {
        decltype(auto) a_ = decay_rvalue(std::forward<T>(a));
        decltype(auto) b_ = decay_rvalue(std::forward<T>(b));
        decltype(auto) c_ = decay_rvalue(std::forward<T>(c));
        auto& y = co_yield fma(a_.value(), b_.value(), c_.value());
        auto& grad = y.grad();
        a_.reverse(b_.value(), grad);
        b_.reverse(a_.value(), grad);
        c_.reverse(grad);
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> abs(T&& x) noexcept requires(ReverseDiff<T>) {
        using Grad = std::remove_cvref_t<T>::GradType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield abs(x_.value());
        x_.reverse(Grad(unit(x_.value()).conjugate()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> square(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType::ScalarType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield square(x_.value());
        x_.reverse(Tv(2) * x_.value(), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> reciprocal(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield reciprocal(x_.value());
        x_.reverse(-square(y.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> relu(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield relu(x_.value());
        x_.reverse(relu(unit(x_.value())), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> sqrt(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType::ScalarType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield sqrt(x_.value());
        x_.reverse(reciprocal(y.value()) * Tv(0.5), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> cbrt(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType::ScalarType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield cbrt(x_.value());
        const auto x2_3 = y.value() / x_.value();
        x_.reverse(x2_3 * Tv(1.0 / 3), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> ln(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield ln(x_.value());
        x_.reverse(y.grad() / x_.value());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> ln1p(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType::ScalarType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield ln1p(x_.value());
        x_.reverse(y.grad() / (x_.value() + Tv(1)));
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> exp(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield exp(x_.value());
        x_.reverse(y.value(), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> expm1(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield expm1(x_.value());
        x_.reverse(exp(x_.value()), y.grad());
    }

    template<Packet T, Scalar U>
    [[nodiscard]] CoDiff<T> pow(T&& x, U&& a) noexcept requires(ReverseDiff<T> && !Diffable<U>) {
        using Tv = std::remove_cvref_t<T>::ValueType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        decltype(auto) a_ = decay_rvalue(std::forward<U>(a));
        const Tv temp(a_);
        auto& y = co_yield pow(x_.value(), temp);
        x_.reverse(y.value() * temp / x_.value(), y.grad());
    }

    template<Packet T, Packet U>
    [[nodiscard]] CoDiff<T> pow(T&& x, U&& n) noexcept requires(ReverseDiff<T> && ReverseDiff<U>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        decltype(auto) n_ = decay_rvalue(std::forward<U>(n));
        auto& y = co_yield pow(x_.value(), n_.value());
        const auto& g = y.grad();
        x_.reverse(y.value() * n_.value() / x_.value(), g);
        n_.reverse(y.value() * ln(x_.value()), g);
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> cos(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield cos(x_.value());
        x_.reverse(-sin(x_.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> sin(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield sin(x_.value());
        x_.reverse(cos(x_.value()), y.grad());
    }

    template<Packet T, Packet U>
    [[nodiscard]] CoDiff<void> sincos(T&& x, U&& sin_result, U&& cos_result) noexcept requires(ReverseDiff<T> && ReverseDiff<U>) {
        using U1 = std::remove_cvref_t<U>;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        const auto [s, c] = sincos(x_.value());
        decltype(auto) sin_ = decay_rvalue(std::forward<U>(sin_result));
        decltype(auto) cos_ = decay_rvalue(std::forward<U>(cos_result));
        sin_ = U1(s);
        cos_ = U1(c);
        co_await suspend_always{};
        x_.reverse(fma(c, sin_.grad(), -s * cos_.grad()));
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> tan(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield tan(x_.value());
        x_.reverse(square(sec(x_.value())), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> sec(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield sec(x_.value());
        x_.reverse(sec(x_.value()) * tan(x_.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> cosh(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield cosh(x_.value());
        x_.reverse(sinh(x_.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> sinh(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield sinh(x_.value());
        x_.reverse(cosh(x_.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> tanh(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType::ScalarType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield tanh(x_.value());
        x_.reverse(Tv(1) - square(y.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> sech(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield sech(x_.value());
        x_.reverse(-y.value() * tanh(x_.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> arcsin(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield arcsin(x_.value());
        x_.reverse(reciprocal(sqrt(Tv(1) - square(x_.value()))), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> arccos(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield arccos(x_.value());
        x_.reverse(-reciprocal(sqrt(Tv(1) - square(x_.value()))), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> arctan(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield arctan(x_.value());
        x_.reverse(reciprocal(Tv(1) + square(x_.value())), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> arcsinh(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield arcsinh(x_.value());
        x_.reverse(reciprocal(sqrt(square(x_.value()) + Tv(1))), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> arctanh(T&& x) noexcept requires(ReverseDiff<T>) {
        using Tv = std::remove_cvref_t<T>::ValueType;
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield arctanh(x_.value());
        x_.reverse(reciprocal(Tv(1) - square(x_.value())), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> lncosh(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield lncosh(x_.value());
        x_.reverse(tanh(x_.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> sigmoid(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield sigmoid(x_.value());
        x_.reverse(y.value() - square(y.value()), y.grad());
    }

    template<Packet T>
    [[nodiscard]] CoDiff<T> softplus(T&& x) noexcept requires(ReverseDiff<T>) {
        decltype(auto) x_ = decay_rvalue(std::forward<T>(x));
        auto& y = co_yield softplus(x_.value());
        x_.reverse(sigmoid(x_.value()), y.grad());
    }
}
