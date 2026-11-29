/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../RValueVector.h"

namespace Physica {
    /**
     * Vector views are intended for loop-invariant code motion. We do this because compilers struggle to prove noalias and to align with the sprit of C++20 ranges.
     */
    template<class Derived, Scalar ScalarT>
    template<Vector V>
    class RValueVector<Derived, ScalarT>::View : public std::ranges::view_base {
        static_assert(!std::is_reference_v<V>);
        using This = View;

        class Iterator;

        V* vec;
    public:
        [[gnu::always_inline]] constexpr inline View(V& vec) noexcept : vec(&vec) {}
        constexpr View(const This&) = default;
        constexpr View(This&&) noexcept = default;
        constexpr ~View() = default;
        /* Operators */
        constexpr This& operator=(const This&) = default;
        constexpr This& operator=(This&&) noexcept = default;
        /* Operations */
        [[nodiscard, gnu::always_inline]] constexpr inline auto begin(this auto&&) noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline auto end(this auto&&) noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline size_t size() const noexcept { return vec->getLength(); }
    };

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::begin(this auto&& self) noexcept {
        return Iterator(self.vec, 0);
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::end(this auto&& self) noexcept {
        return Iterator(self.vec, self.size());
    }
}

namespace Physica {
    template<class Derived, Scalar ScalarT>
    template<Vector V>
    class RValueVector<Derived, ScalarT>::View<V>::Iterator {
        using This = Iterator;
    public:
        using iterator_concept = std::random_access_iterator_tag;
        using difference_type = std::ptrdiff_t;
        using value_type = V::ScalarType;
        using reference = const value_type;
        using const_reference = const value_type;
    private:
        V* vec;
        difference_type index{};
    public:
        constexpr Iterator() = default;
        [[gnu::always_inline]] constexpr inline Iterator(V* vec, difference_type index) noexcept;
        constexpr Iterator(const This&) = default;
        constexpr Iterator(This&&) noexcept = default;
        constexpr ~Iterator() = default;
        /* Operators */
        constexpr This& operator=(const This&) = default;
        constexpr This& operator=(This&&) noexcept = default;
        [[gnu::always_inline]] constexpr inline This& operator++() noexcept;
        [[gnu::always_inline]] constexpr inline This& operator--() noexcept;
        [[gnu::always_inline]] constexpr inline This& operator+=(difference_type n) noexcept;
        [[gnu::always_inline]] constexpr inline This& operator-=(difference_type n) noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline This operator++(int) noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline This operator--(int) noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline reference operator*() const noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline reference operator[](difference_type n) const noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline bool operator==(const This& other) const noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline auto operator<=>(const This& other) const noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline This operator+(difference_type n) const noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline This operator-(difference_type n) const noexcept;
        [[nodiscard, gnu::always_inline]] constexpr inline difference_type operator-(const This& other) const noexcept;
        /* Operations */
        template<int Size>
        [[nodiscard, gnu::always_inline]] inline SIMD<value_type, Size> load() const noexcept;
        template<int Size>
        [[nodiscard, gnu::always_inline]] inline SIMD<value_type, Size> load(size_t count) const noexcept;
        /* Friends */
        [[gnu::always_inline]] friend constexpr inline This operator+(difference_type n, const This& ite) noexcept { return ite + n; }
    };

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr RValueVector<Derived, ScalarT>::View<V>::Iterator::Iterator(V* vec, difference_type index) noexcept : vec(vec), index(index) {}

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator++() noexcept -> This& {
        index += 1;
        return *this;
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator--() noexcept -> This& {
        index -= 1;
        return *this;
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator+=(difference_type n) noexcept -> This& {
        index += n;
        return *this;
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator-=(difference_type n) noexcept -> This& {
        index -= n;
        return *this;
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator++(int) noexcept -> This {
        return std::exchange(*this, This(vec, index + 1));
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator--(int) noexcept -> This {
        return std::exchange(*this, This(vec, index - 1));
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator*() const noexcept -> reference {
        return vec->calc(index);
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator[](difference_type n) const noexcept -> reference {
        return vec->calc(index + n);
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr bool RValueVector<Derived, ScalarT>::View<V>::Iterator::operator==(const This& other) const noexcept {
        return index == other.index;
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator<=>(const This& other) const noexcept {
        return index <=> other.index;
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator+(difference_type n) const noexcept -> This {
        return This(vec, index + n);
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator-(difference_type n) const noexcept -> This {
        return This(vec, index - n);
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    constexpr auto RValueVector<Derived, ScalarT>::View<V>::Iterator::operator-(const This& other) const noexcept -> difference_type {
        return index - other.index;
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    template<int Size>
    auto RValueVector<Derived, ScalarT>::View<V>::Iterator::load() const noexcept -> SIMD<value_type, Size> {
        assert(static_cast<size_t>(index) + Size <= vec->getLength());
        return vec->template packet<Size>(index);
    }

    template<class Derived, Scalar ScalarT>
    template<Vector V>
    template<int Size>
    auto RValueVector<Derived, ScalarT>::View<V>::Iterator::load(size_t count) const noexcept -> SIMD<value_type, Size> {
        assert(index + count <= vec->getLength());
        assert(0 < count && count < Size && "[Error]: Invalid size for partial operation");
        return vec->template packet<Size>(index, count);
    }
}
