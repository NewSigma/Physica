/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2021-2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include <cstdlib>
#include <memory>
#include <type_traits>
#include "Physica/Core/Parallel/CUDAContext.cuh"
#include "Physica/Core/Exception/CUDA/CUDA.cuh"
#include "HostAllocator.h"

namespace Physica {
    namespace Internal {
        template<class T, bool IsClass>
        struct DeviceAllocatedType {
            using Type = T;
        };

        template<class T>
        struct DeviceAllocatedType<T, true> {
            using Type = T::device_obj_type;
        };
    }

    template<class T>
    class DeviceAllocator {
        using This = DeviceAllocator<T>;
    public:
        using value_type = Internal::DeviceAllocatedType<T, std::is_class<T>::value>::Type;
        using pointer = value_type*;
        constexpr static size_t Align = 256; // CUDA default
        constexpr static bool isPageLocked = false;
    private:
        constexpr static bool IsTrivialC = std::is_trivially_constructible<value_type>::value;
        constexpr static bool IsTrivialD = std::is_trivially_destructible<value_type>::value;
        constexpr static bool IsTrivialCP = std::is_trivially_copyable<value_type>::value;
        static_assert((IsTrivialC && IsTrivialD) || IsTrivialCP, "[Error]: Must either be able to construct an object on device or copy it to device");
    public:
        DeviceAllocator() = default;
        DeviceAllocator(const This&) = default;
        DeviceAllocator(This&&) noexcept = default;
        ~DeviceAllocator() = default;
        /* Operators */
        This& operator=(const This&) noexcept = default;
        This& operator=(This&&) noexcept = default;
        [[nodiscard]] __host__ __device__ constexpr bool operator==(const This&) const noexcept { return true; }
        /* Operations */
        [[nodiscard, gnu::returns_nonnull]] __host__ __device__ pointer allocate(size_t n);
        __host__ __device__ void deallocate(pointer p, size_t n) noexcept;
        template<class... Args>
        __host__ __device__ static void construct(pointer p, Args&&... args);
        __host__ __device__ static void destroy(pointer p);
    };

    template<class T>
    __host__ __device__ auto DeviceAllocator<T>::allocate(size_t n) -> pointer {
        size_t size = n * sizeof(value_type);
        void* p{};
        if constexpr (IsDevice())
            p = ::operator new(size);
        else {
            if constexpr (CUDADevAttr::MemoryPoolsSupported)
                check(cudaMallocAsync(&p, size, CUDAContext::getInstance()));
            else
                check(cudaMalloc(&p, size));
        }
        assert(p != nullptr && "[Error]: Expect exception instead of nullptr");
        return reinterpret_cast<pointer>(p);
    }

    template<class T>
    __host__ __device__ void DeviceAllocator<T>::deallocate(pointer p, [[maybe_unused]] size_t n) noexcept {
        if constexpr (IsDevice())
            ::operator delete(p);
        else {
            // No unnecessary cuda api call to make profiler output cleaner
            if (p != nullptr) {
                if constexpr (CUDADevAttr::MemoryPoolsSupported)
                    cudaFreeAsync(p, CUDAContext::getInstance());
                else
                    cudaFree(p);
            }
        }
    }

    template<class T>
    template<class... Args>
    __host__ __device__ void DeviceAllocator<T>::construct(pointer p, Args&&... args) {
        if constexpr (IsDevice())
            ::new (static_cast<void*>(p)) value_type(std::forward<Args>(args)...);
        else if constexpr (sizeof...(args) != 0 || !IsTrivialC) {
            value_type temp(std::forward<Args>(args)...);
            check(cudaMemcpyAsync(p, &temp, sizeof(value_type), cudaMemcpyHostToDevice, CUDAContext::getInstance()));
            CUDAContext::getInstance().wait();
        }
    }

    template<class T>
    __host__ __device__ void DeviceAllocator<T>::destroy(pointer p) {
        if constexpr (IsDevice())
            p->~value_type();
        else if constexpr (!IsTrivialD) {
            value_type temp{};
            cudaMemcpyAsync(&temp, p, sizeof(value_type), cudaMemcpyDeviceToHost, CUDAContext::getInstance());
            CUDAContext::getInstance().wait();
        }
    }
}
