/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2020-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <algorithm>
#include <cassert>
#include <cstring>
#include <memory>
#include <type_traits>
#ifdef PHYSICA_CUDA
    #include <thrust/swap.h>
#endif
#include "Physica/Core/Parallel/Algorithm/Sequential.h"
#include "../Array.h"

namespace Physica {
    //////////////////////////////////////////Array<T, Length, Allocator>//////////////////////////////////////////
    template<class T, size_t Length, class Allocator>
    __host__ __device__ constexpr Array<T, Length, Allocator>::Array([[maybe_unused]] size_t length, auto&&... args) noexcept(std::is_nothrow_constructible<T, decltype(args)...>::value) {
        assert(length == Length);
        if constexpr (!Base::template isTrivialDefaultConstruct<decltype(args)...>()) {
            for (size_t i = 0; i < Length; ++i)
                arr[i] = T(std::forward<decltype(args)>(args)...);
        }
    }

    template<class T, size_t Length, class Allocator>
    __host__ __device__ constexpr Array<T, Length, Allocator>::Array(std::initializer_list<T> list) {
        assert(list.size() == Length);
        for (size_t i = 0; i < Length; ++i)
            arr[i] = std::data(list)[i];
    }

    template<class T, size_t Length, class Allocator>
    constexpr Array<T, Length, Allocator>::Array(std::ranges::contiguous_range auto&& range) {
        static_assert(std::same_as<std::ranges::range_value_t<decltype(range)>, T>, "[Error]: Element type do not match");
        assert(std::ranges::distance(range) == Length && "[Error]: Length do not match");
        const T* p = std::ranges::data(range);
        if constexpr (std::is_trivially_copyable<T>::value) {
            if consteval {
                for (size_t i = 0; i < Length; ++i)
                    arr[i] = p[i];
            }
            else {
                std::memcpy(arr.data(), p, Length * sizeof(T));
            }
        }
        else {
            for (size_t i = 0; i < Length; ++i)
                arr[i] = p[i];
        }
    }

    template<class T, size_t Length, class Allocator>
    template<size_t I>
    constexpr auto&& Array<T, Length, Allocator>::get(this auto&& self) noexcept {
        return std::forward<decltype(self)>(self).arr[I];
    }
    /**
     * Initializing new elements will not work. A fixed array is assumed to be initialized upon construction.
     */
    template<class T, size_t Length, class Allocator>
    __host__ __device__ void Array<T, Length, Allocator>::resize([[maybe_unused]] size_t length, auto&&...) noexcept {
        assert(length == Length);
    }

    template<class T, size_t Length, class Allocator>
    __host__ __device__ void Array<T, Length, Allocator>::zeros() noexcept {
        static_assert(std::is_trivially_copyable<T>::value, "[Error]: zeros() does not apply to non-trivial type");
        memset(data(), 0, Length * sizeof(T));
    }

    template<class T, size_t Length, class Allocator>
    __host__ __device__ void Array<T, Length, Allocator>::junk() noexcept {
        static_assert(std::is_trivially_copyable<T>::value, "[Error]: junk() does not apply to non-trivial type");
        memset(static_cast<void*>(data()), Base::Poison, Length * sizeof(T));
    }

    template<class T, size_t Length, class Allocator>
    __host__ __device__ void Array<T, Length, Allocator>::swap(This& __restrict obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        #ifdef __CUDA_ARCH__
            thrust::swap(arr, obj.arr);
        #else
            arr.swap(obj.arr);
        #endif
    }
    /**
     * Helper function that communicates with C libraries.
     */
    template<class T, size_t Length, class Allocator>
    __host__ __device__ auto Array<T, Length, Allocator>::read(const T* __restrict p) noexcept -> This {
        static_assert(std::is_trivially_copyable<T>::value, "[Error]: C type must be trivial");
        assert(p != nullptr);
        This result(Length);
        std::memcpy(result.data(), p, Length * sizeof(T));
        return result;
    }
    /**
     * A syntactic sugar for unifying dynamic Array API
     */
    template<class T, size_t Length, class Allocator>
    __host__ __device__ auto Array<T, Length, Allocator>::read([[maybe_unused]] size_t length, const T* __restrict p) noexcept -> This {
        assert(length == Length && "[Error]: Length do not match");
        return read(p);
    }

    template<class T, size_t Length, class Allocator>
    __host__ __device__ auto Array<T, Length, Allocator>::zeros(size_t length) -> This {
        This result(length);
        result.zeros();
        return result;
    }

    template<class T, size_t Length, class Allocator>
    __host__ __device__ auto Array<T, Length, Allocator>::junk(size_t length) -> This {
        This result(length);
        result.junk();
        return result;
    }

    template<class T, size_t Length, class Allocator>
    template<ExecutePolicy P>
    auto Array<T, Length, Allocator>::generate(std::invocable<size_t> auto fn) -> This {
        This result{};
        parallel_for<P>([&result, fn = std::move(fn)](size_t i) mutable {
            result[i] = fn(i);
        }, Length).wait();
        return result;
    }
    ///////////////////////////////////////Array<T, Dynamic, Allocator>//////////////////////////////////////////
    template<class T, class Allocator>
    constexpr Array<T, Dynamic, Allocator>::Array(size_t length_, auto&&... args) noexcept(std::is_nothrow_constructible<T, decltype(args)...>::value)
            : length(length_), capacity(length_), alloc() {
        assert(capacity > 0);
        arr = alloc.allocate(capacity);
        if consteval {
            for (size_t i = 0; i < length_; ++i)
                std::allocator_traits<Allocator>::construct(alloc, arr + i, std::forward<decltype(args)>(args)...);
        }
        else {
            if constexpr (!Base::template isTrivialDefaultConstruct<decltype(args)...>()) {
                for (size_t i = 0; i < length_; ++i)
                    std::allocator_traits<Allocator>::construct(alloc, arr + i, std::forward<decltype(args)>(args)...);
            }
        }
    }

    template<class T, class Allocator>
    constexpr Array<T, Dynamic, Allocator>::Array(std::initializer_list<T> list) noexcept : Array(list.size()) {
        for (size_t i = 0; i < length; ++i)
            std::allocator_traits<Allocator>::construct(alloc, arr + i, std::move(*(std::data(list) + i)));
    }

    template<class T, class Allocator>
    constexpr Array<T, Dynamic, Allocator>::Array(std::ranges::contiguous_range auto&& range)
            : length(std::ranges::distance(range))
            , capacity(length) {
        static_assert(std::same_as<std::ranges::range_value_t<decltype(range)>, T>, "[Error]: Element type do not match");
        arr = alloc.allocate(capacity);
        const T* p = std::ranges::data(range);
        if constexpr (std::is_trivially_copyable<T>::value) {
            if consteval {
                for (size_t i = 0; i < length; ++i)
                    std::allocator_traits<Allocator>::construct(alloc, arr + i, p[i]);
            }
            else {
                std::memcpy(arr, p, length * sizeof(T));
            }
        }
        else {
            for (size_t i = 0; i < length; ++i)
                std::allocator_traits<Allocator>::construct(alloc, arr + i, p[i]);
        }
    }

    template<class T, class Allocator>
    constexpr Array<T, Dynamic, Allocator>::Array(const This& obj) noexcept(std::is_nothrow_copy_constructible<T>::value)
            : length(obj.length), capacity(length), alloc() {
        arr = alloc.allocate(length);
        if constexpr (std::is_trivially_copyable<T>::value) {
            if consteval {
                for (size_t i = 0; i < length; ++i)
                    std::allocator_traits<Allocator>::construct(alloc, arr + i, obj[i]);
            }
            else {
                memcpy(arr, obj.arr, length * sizeof(T));
            }
        }
        else
            for (size_t i = 0; i < length; ++i)
                std::allocator_traits<Allocator>::construct(alloc, arr + i, obj[i]);
    }

    template<class T, class Allocator>
    constexpr Array<T, Dynamic, Allocator>::Array(This&& obj) noexcept
            : arr(obj.arr), length(obj.length), capacity(obj.capacity), alloc(std::move(obj.alloc)) {
        obj.arr = nullptr;
        obj.length = 0;
        obj.capacity = 0;
    }

    template<class T, class Allocator>
    constexpr Array<T, Dynamic, Allocator>::~Array() {
        if constexpr (!std::is_trivially_destructible<T>::value)
            if (arr != nullptr)
                for (size_t i = 0; i < length; ++i)
                    std::allocator_traits<Allocator>::destroy(alloc, arr + i);
        alloc.deallocate(arr, capacity);
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::grow(auto&&... args) noexcept {
        assert(length < getCapacity() && "[Error]: You must make sure capacity is enough before calling grow()");
        std::allocator_traits<Allocator>::construct(alloc, arr + length++, std::forward<decltype(args)>(args)...);
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::append(auto&&... args) noexcept {
        if (capacity == 0) [[unlikely]]
            reserve(8);
        else if (length == capacity) [[unlikely]]
            doubleSpace();
        grow(std::forward<decltype(args)>(args)...);
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::push_back(auto&& value) noexcept {
        append(std::forward<decltype(value)>(value));
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::pop_back() noexcept {
        assert(length != 0);
        if constexpr (!std::is_trivially_destructible<T>::value)
            std::allocator_traits<Allocator>::destroy(alloc, arr + length - 1);
        length -= 1;
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::insert(size_t index, auto&&... args) noexcept {
        assert(capacity != 0 && "[Error]: Cannot insert to empty array");
        assert(index <= length);
        if (length == capacity)
            doubleSpace();
        memmove(arr + index + 1, arr + index, (length - index) * sizeof(T));
        std::allocator_traits<Allocator>::construct(alloc, arr + index, std::forward<decltype(args)>(args)...);
        length += 1;
    }
    /**
     * resize() is inlined, if there is no need to resize, we avoid the overhead of slow resizeImpl() call
     */
    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::resize(size_t size, auto&&... args) noexcept {
        if (length != size)
            resizeImpl(size, std::forward<decltype(args)>(args)...);
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::reserve(size_t size) noexcept {
        if (size > getCapacity())
            adjust(size);
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::squeeze() noexcept {
        if (length == 0)
            *this = Array();
        else
            adjust(length);
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::clear() noexcept {
        for (size_t i = 0; i < length; ++i)
            std::allocator_traits<Allocator>::destroy(alloc, arr + i);
        length = 0;
    }

    template<class T, class Allocator>
    T* Array<T, Dynamic, Allocator>::release() noexcept {
        T* p = arr;
        arr = nullptr;
        length = capacity = 0;
        return p;
    }

    template<class T, class Allocator>
    constexpr void Array<T, Dynamic, Allocator>::zeros() noexcept {
        static_assert(std::is_trivially_copyable<T>::value, "[Error]: zeros() does not apply to non-trivial type");
        if consteval {
            std::fill_n(arr, length, T{});
        }
        else {
            std::memset(arr, 0, length * sizeof(T));
        }
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::junk() noexcept {
        static_assert(std::is_trivially_copyable<T>::value, "[Error]: junk() does not apply to non-trivial type");
        memset(static_cast<void*>(data()), Base::Poison, length * sizeof(T));
    }

    template<class T, class Allocator>
    constexpr auto Array<T, Dynamic, Allocator>::zeros(size_t length) -> This {
        This result(length);
        result.zeros();
        return result;
    }

    template<class T, class Allocator>
    auto Array<T, Dynamic, Allocator>::junk(size_t length) -> This {
        This result(length);
        result.junk();
        return result;
    }
    /**
     * Helper function that communicates with C libraries.
     */
    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::read(const T* __restrict p) noexcept {
        static_assert(std::is_trivially_copyable<T>::value);
        assert(p != nullptr);
        memcpy(arr, p, length * sizeof(T));
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::swap(This& obj) noexcept {
        assert(this != &obj && "[Error]: Self swap is likely a bug");
        memswap(this, &obj);
    }

    template<class T, class Allocator>
    __host__ __device__ constexpr auto* Array<T, Dynamic, Allocator>::data(this auto&& self) noexcept {
        assert(self.arr != nullptr && "[Error]: We assume data() is nonnull");
        constexpr size_t Align = Allocator::Align;
        if constexpr (Align == Dynamic)
            return self.arr;
        else if (std::is_constant_evaluated()) {
            // Under constant evaluation the allocation comes from constexpr new, whose alignment may be weaker
            // than the allocator promise. libc++ evaluates the builtin, which clang then rejects.
            return self.arr;
        }
        else
            return Physica::assume_aligned<Align, T>(self.arr);
    }

    template<class T, class Allocator>
    auto Array<T, Dynamic, Allocator>::read(size_t length, const T* __restrict p) noexcept -> This {
        This result{};
        result.arr = result.get_allocator().allocate(length);
        result.length = result.capacity = length;
        result.read(p);
        return result;
    }
    /**
     * Prettier, parallizable and works for non-default-constructable elements
     *
     * TODO: return a async value
     */
    template<class T, class Allocator>
    template<ExecutePolicy P>
    auto Array<T, Dynamic, Allocator>::generate(std::invocable<size_t> auto fn, size_t length) -> This {
        This result{};
        result.arr = result.get_allocator().allocate(length);
        result.length = length;
        result.capacity = length;
        parallel_for<P>([arr = result.arr, fn = std::move(fn)](size_t i) mutable {
            std::construct_at(arr + i, fn(i));
        }, length).wait();
        return result;
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::adjust(size_t size) {
        assert(size >= length && "[Error]: adjust() cannot destroy elements");
        arr = alloc.reallocate(arr, size, capacity);
        capacity = size;
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::resizeImpl(size_t size, auto&&... args) noexcept {
        reserve(size);
        if (length > size) {
            if constexpr (!std::is_trivially_copyable<T>::value)
                for (size_t i = size; i < length; ++i)
                    (arr + i)->~T();
        }
        else {
            if constexpr (!Base::template isTrivialDefaultConstruct<decltype(args)...>()) {
                for (size_t i = length; i < size; ++i)
                    std::allocator_traits<Allocator>::construct(alloc, arr + i, std::forward<decltype(args)>(args)...);
            }
        }
        length = size;
    }

    template<class T, class Allocator>
    void Array<T, Dynamic, Allocator>::doubleSpace() noexcept {
        assert(capacity != 0 && "[Error]: Cannot double empty array");
        [[assume(arr != nullptr)]]; // LLVM loses nonnull information after inlining(GH61966)
        constexpr size_t MinDeltaSpace = 1024;
        adjust((capacity * 2) + ((MinDeltaSpace + sizeof(T) - 1) / sizeof(T)));
    }
}
