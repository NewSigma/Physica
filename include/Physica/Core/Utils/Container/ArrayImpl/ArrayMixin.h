/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cassert>
#include <cstddef>
#include <memory>
#include <type_traits>
#include "Physica/CRTP.h"

namespace Physica {
    /**
     * Public parts among specializations of \class Array.
     */
    template<class Derived, class Allocator>
    class ArrayMixin : public CRTP<ArrayMixin<Derived, Allocator>> {
        using This = ArrayMixin<Derived, Allocator>;
        using Base = CRTP<This>;
        using AllocatorTraits = std::allocator_traits<Allocator>;

        template<class> class Iterator;
    public:
        using allocator_type = Allocator;
        using value_type = AllocatorTraits::value_type;
        using pointer = AllocatorTraits::pointer;
        using const_pointer = AllocatorTraits::const_pointer;
        using lvalue_reference = AllocatorTraits::lvalue_reference;
        using const_lvalue_reference = AllocatorTraits::const_lvalue_reference;
        using rvalue_reference = AllocatorTraits::rvalue_reference;
        using size_type = std::size_t;
        using reference = lvalue_reference;
        using const_reference = const_lvalue_reference;

        static_assert(std::is_same_v<value_type, typename Traits<Derived>::value_type>, "[Error]: Declaration is not self consistent");

        constexpr static int32_t Poison = 0xAA;
    public:
        ~ArrayMixin() = default;
        /* Operators */
        [[nodiscard]] __host__ __device__ constexpr auto& operator[](this auto&&, size_t index) noexcept;
        [[nodiscard]] __host__ __device__ bool operator==(this const This& lhs, const This& rhs);
        [[nodiscard]] __host__ __device__ bool operator!=(this const This& lhs, const This& rhs) = default;
        /* Operations */
        [[nodiscard]] __host__ __device__ constexpr auto begin(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ constexpr auto end(this auto&&) noexcept;

        template<class R>
        auto& select(this auto&&) noexcept;

    #ifdef PHYSICA_HDF5
        void read(this auto&, const auto& loc, const char* name);
        void write(this const auto&, auto& loc, const char* name);
    #endif
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr auto size() const noexcept { return Base::getDerived().size(); }
        [[nodiscard]] __host__ __device__ constexpr auto getLength() const noexcept { return Base::getDerived().getLength(); }
        [[nodiscard]] __host__ __device__ constexpr auto getCapacity() const noexcept { return Base::getDerived().getCapacity(); }
        [[nodiscard]] __host__ __device__ bool empty() const noexcept { return getLength() == 0; }
        [[nodiscard]] __host__ __device__ bool full() const noexcept { return getLength() == getCapacity(); }
        [[nodiscard]] __host__ __device__ auto* data(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ auto* data_ptr(this auto&&, size_t index) noexcept;
        [[nodiscard]] __host__ __device__ constexpr auto& front(this auto&&) noexcept;
        [[nodiscard]] __host__ __device__ constexpr auto& back(this auto&&) noexcept;
        /* Static members */
        template<class... Args>
        [[nodiscard]] __host__ __device__ consteval static bool isTrivialDefaultConstruct() noexcept;
    protected:
        ArrayMixin() = default;
        ArrayMixin(const ArrayMixin&) = default;
        ArrayMixin(ArrayMixin&&) noexcept = default;
        /* Operators */
        ArrayMixin& operator=(const ArrayMixin&) = default;
        ArrayMixin& operator=(ArrayMixin&&) noexcept = default;
    };

    template<class Derived, class Allocator>
    template<class Container>
    class ArrayMixin<Derived, Allocator>::Iterator {
        using This = Iterator<Container>;
        using Elem = Traits<std::remove_const_t<Container>>::value_type;
        constexpr static bool isConst = std::is_const<Container>::value;
    public:
        using iterator_category = std::contiguous_iterator_tag;
        using value_type = std::conditional<isConst, const Elem, Elem>::type;
        using difference_type = std::ptrdiff_t;
        using pointer = std::add_pointer<value_type>::type;
        using reference = std::add_lvalue_reference<value_type>::type;
    private:
        pointer p;
    public:
        constexpr Iterator() = default;
        [[gnu::always_inline]] __host__ __device__ constexpr inline explicit Iterator(pointer p) noexcept;
        constexpr Iterator(const This&) noexcept = default;
        constexpr Iterator(This&&) noexcept = default;
        constexpr ~Iterator() = default;
        /* Operators */
        constexpr This& operator=(const This&) = default;
        constexpr This& operator=(This&&) noexcept = default;
        [[gnu::always_inline]] __host__ __device__ constexpr inline This& operator++() noexcept;
        [[gnu::always_inline]] __host__ __device__ constexpr inline This& operator--() noexcept;
        [[gnu::always_inline]] __host__ __device__ constexpr inline This& operator+=(difference_type n) noexcept;
        [[gnu::always_inline]] __host__ __device__ constexpr inline This& operator-=(difference_type n) noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline This operator++(int) noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline This operator--(int) noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline reference operator*() const noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline pointer operator->() const noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline reference operator[](difference_type n) const noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline bool operator==(const This& other) const noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline auto operator<=>(const This& other) const noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline This operator+(difference_type n) const noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline This operator-(difference_type n) const noexcept;
        [[nodiscard, gnu::always_inline]] __host__ __device__ constexpr inline difference_type operator-(const This& other) const noexcept;
        /* Friends */
        [[gnu::always_inline]] __host__ __device__ friend constexpr inline This operator+(difference_type n, const This& ite) noexcept { return ite + n; }
    };
}

namespace Physica {
    template<class T, class Allocator>
    class Traits<ArrayMixin<T, Allocator>> {
    public:
        using Derived = T;
    };
}

#include "ArrayMixinImpl.h"
