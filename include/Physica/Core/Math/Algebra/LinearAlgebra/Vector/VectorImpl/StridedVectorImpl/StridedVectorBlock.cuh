/*
 * This file is part of Physica.
 *
 * SPDX-FileCopyrightText: 2026 Weibo He
 * SPDX-License-Identifier: MPL-2.0
 */
#pragma once

#include "../StridedVector.cuh"
#include "Physica/Core/Utils/PlainStruct.h"

namespace Physica {
    template<Vector V, size_t Length>
    class device_obj<StridedVectorBlock<V, Length>> : public device_obj<StridedVector<StridedVectorBlock<V, Length>>> {
        using host_obj = StridedVectorBlock<V, Length>;
        using This = device_obj<host_obj>;
        using Base = device_obj<StridedVector<host_obj>>;
        using Ref = add_device_obj<V>::type;
    private:
        Physica::PlainStruct<add_device_obj_t<std::remove_reference_t<V>>> vec;
        size_t from;
        size_t to;
    public:
        __host__ __device__ device_obj(Ref vec_, size_t from, size_t to);
        __host__ __device__ device_obj(Ref vec_, size_t from);
        device_obj(const This& block) = default;
        device_obj(This&&) noexcept = default;
        ~device_obj() = default;
        /* Operators */
        using Base::operator=;
        This& operator=(const This& obj);
        This& operator=(This&& obj) noexcept;
        /* Operations */
        using Base::resize;
        __host__ __device__ void resize([[maybe_unused]] size_t length) { assert(length == getLength()); }
        /* Getters */
        [[nodiscard]] __host__ __device__ constexpr size_t getLength() const noexcept;
        [[nodiscard]] __host__ __device__ constexpr size_t getStride() const noexcept;
        [[nodiscard]] __host__ __device__ auto data_handle(this auto&&) noexcept;
    };

    template<Vector V, size_t Length>
    __host__ __device__ device_obj<StridedVectorBlock<V, Length>>::device_obj(Ref vec_, size_t from, size_t to)
            : vec(asStruct(vec_)), from(from), to(to) {
        assert(from < to);
        assert(to <= vec.getDerived().getLength());
        assert(Length == Dynamic || Length == getLength());
    }

    template<Vector V, size_t Length>
    __host__ __device__ device_obj<StridedVectorBlock<V, Length>>::device_obj(Ref vec_, size_t from)
            : device_obj(vec_, from, vec_.getLength()) {}

    template<Vector V, size_t Length>
    auto device_obj<StridedVectorBlock<V, Length>>::operator=(const This& obj) -> This& {
        Base::template operator=<This>(obj);
        return *this;
    }

    template<Vector V, size_t Length>
    auto device_obj<StridedVectorBlock<V, Length>>::operator=(This&& obj) noexcept -> This& {
        Base::template operator=<This>(std::move(obj));
        return *this;
    }

    template<Vector V, size_t Length>
    __host__ __device__ constexpr size_t device_obj<StridedVectorBlock<V, Length>>::getLength() const noexcept {
        if constexpr (Length == Dynamic)
            return to - from;
        else
            return Length;
    }

    template<Vector V, size_t Length>
    __host__ __device__ constexpr size_t device_obj<StridedVectorBlock<V, Length>>::getStride() const noexcept {
        return vec.getDerived().getStride();
    }

    template<Vector V, size_t Length>
    __host__ __device__ auto device_obj<StridedVectorBlock<V, Length>>::data_handle(this auto&& self) noexcept {
        return self.vec.getDerived().data_handle() + self.from * self.vec.getDerived().getStride();
    }
}

namespace Physica {
    template<Vector V, size_t Length>
    class Traits<device_obj<StridedVectorBlock<V, Length>>> : public Traits<StridedVectorBlock<V, Length>> {};
}
